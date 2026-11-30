/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The steady isothermal pellet with the full dusty-gas model
// (test/fixtures/pellet_reference.h) and the error of the effectiveness
// models of Reaction against it.
//
// Self-checks of the reference:
//  - first-order A -> B, equal D_ij, no Knudsen resistance: eta against the
//    closed-form shape function of each shape, to 1e-4, and the observed
//    grid order (2) that the Richardson step assumes;
//  - mass closure: the surface flux equals the integral of the source;
//  - a linear reversible A <-> B with an inert and equal D_ij: the thiele
//    mode's eta (the generalised modulus is exact for linear kinetics).
//
// The error map (docs/reactions.md, "Accuracy of the effectiveness models"):
// four reaction sets, five pore radii, three pressures, up to four surface
// compositions, five Thiele moduli, three transport variants and three
// shapes. The modes: thiele, thiele with the Bosanquet diffusivity,
// dusty_gas (RK4 with M = 4, 8, 16, 32 steps), and three test-side variants
// built on DustyGasKeyDiffusivity: the path frozen at the surface slopes, the
// stoichiometric line with the DGM D_eff(C_A), and (set iv) one flux ratio
// for the whole solid from the surface net production rates.
//  - PelletReference.Subset (fast): 24 points; convergence and closure.
//  - PelletReference.Asymptotes (fast) and PelletReferenceMap.Asymptotes
//    (slow, every radius, pressure, composition and transport): dusty_gas
//    against the reference where the reduction is exact (AsymptoteTolerance).
//  - PelletReferenceMap.FullGrid (slow): every point; writes
//    Results/pellet_reference/{grid.csv, summary.md}; asserts convergence,
//    closure and the slab asymptote.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/pellet_reference.h"
#include "adsim/equations/binary_diffusion_model.h"
#include "adsim/equations/dusty_gas.h"
#include "adsim/math/constants.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/reaction.h"

namespace adsim {
namespace {

using Shape = ParticleGeometry::Shape;
using test::PelletOptions;
using test::PelletProblem;
using test::PelletSolution;
using test::PelletTransport;
using test::SolvePellet;

constexpr double kRg = constants::kIdealGasConstant;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

int ShapeIndex(Shape s) { return s == Shape::Sphere ? 2 : s == Shape::Cylinder ? 1 : 0; }
const char* ShapeName(Shape s) { return s == Shape::Sphere ? "sphere" : s == Shape::Cylinder ? "cylinder" : "slab"; }
const char* TransportName(PelletTransport t) {
  return t == PelletTransport::Full ? "full" : t == PelletTransport::Isobaric ? "isobaric" : "B0=0";
}

// ---- gas data ---------------------------------------------------------------------

struct Species {
  std::string name;
  double M;                 // [kg/mol]
  double eps_k, sigma;      // Lennard-Jones [K], [Angstrom]
};

Species Real(const std::string& name) {
  const auto& cd = Components::GetComponentData(name);
  return {name, GetMolarMass(name), cd.eps, cd.sigma};
}

// Chapman-Enskog with the Neufeld collision integral (the engine's
// BinaryDiffusionCoefficientModel) [m2/s].
double ChapmanEnskog(const Species& a, const Species& b, double T, double P) {
  const double eps = std::sqrt(a.eps_k * b.eps_k), sigma = 0.5 * (a.sigma + b.sigma);
  const double Mab = 2.0 / (1.0 / (a.M * 1e3) + 1.0 / (b.M * 1e3));
  const double Ts = T / eps;
  const double omega = 1.06036 / std::pow(Ts, 0.15610) + 0.193 / std::exp(0.47635 * Ts) +
                       1.03587 / std::exp(1.52996 * Ts) + 1.76474 / std::exp(3.89411 * Ts);
  return 2.6635246e-7 * std::pow(T, 1.5) / (P * 1e-5 * std::sqrt(Mab) * sigma * sigma * omega);
}

// Pore transport of a gas at (T, P): D_ij from Chapman-Enskog, or one D for
// every pair when `equal_D` > 0.
struct Pores {
  std::vector<std::string> names;
  std::vector<double> M, D;
  PoreTransport t;
  Pores(const std::vector<Species>& sp, double T, double P, double pore_radius, double equal_D = 0.0) {
    const size_t n = sp.size();
    for (const auto& s : sp) {
      names.push_back(s.name);
      M.push_back(s.M);
    }
    D.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j)
        if (i != j) D[i * n + j] = equal_D > 0.0 ? equal_D : ChapmanEnskog(sp[i], sp[j], T, P);
    t.porosity_over_tortuosity = 0.5 / 3.0;
    t.pore_radius = pore_radius;
    t.viscosity = 2.0e-5;
    t.pressure = P;
    t.components = &names;
    t.D = D.data();
    t.molar_mass = M.data();
  }
  Pores(const Pores&) = delete;
  int Index(const std::string& c) const {
    return static_cast<int>(std::find(names.begin(), names.end(), c) - names.begin());
  }
};

ExpressionParam& PreExp(Reaction& rx) {
  if (auto* p = dynamic_cast<PowerLawRate*>(rx.rate_.get())) return p->pre_exp_factor_;
  if (auto* p = dynamic_cast<ReversiblePowerLawRate*>(rx.rate_.get())) return p->pre_exp_factor_;
  return dynamic_cast<LhhwRate&>(*rx.rate_).pre_exp_factor_;
}

// ---- the reaction sets ---------------------------------------------------------------

enum class Set { I, II, III, IV };
const char* SetName(Set s) {
  switch (s) {
    case Set::I: return "i";
    case Set::II: return "ii";
    case Set::III: return "iii";
    default: return "iv";
  }
}

enum class Composition { Stoichiometric, Dilute, HalfConverted, NearEquilibrium };
const char* CompositionName(Composition c) {
  switch (c) {
    case Composition::Stoichiometric: return "stoichiometric";
    case Composition::Dilute: return "key 1%";
    case Composition::HalfConverted: return "half converted";
    default: return "95% to equilibrium";
  }
}

// One solid: its gas, its reactions (rate constants at lambda = 1) and the
// temperature of the set.
struct Solid {
  Set set;
  double T = 0.0;
  std::vector<Species> species;
  std::vector<std::unique_ptr<Reaction>> reactions;
  std::vector<double> base;  // pre-exponential factors at lambda = 1

  void Scale(double lambda) {
    for (size_t r = 0; r < reactions.size(); ++r) PreExp(*reactions[r]) = base[r] * lambda;
  }
  std::vector<Reaction*> Pointers() {
    std::vector<Reaction*> out;
    for (auto& r : reactions) out.push_back(r.get());
    return out;
  }
  bool Reversible() const { return set == Set::III || set == Set::IV; }
};

std::unique_ptr<Reaction> PowerLaw(const std::string& name, const std::map<std::string, double>& nu,
                                   const std::map<std::string, double>& order, const std::string& key,
                                   RateBasis basis) {
  auto rx = std::make_unique<Reaction>(name, 1);
  rx->nu_ = nu;
  rx->rate_ = CreateReactionRate(ReactionRateType::PowerLaw, rx->nu_);
  rx->basis_ = basis;
  rx->effectiveness_.key_component_ = key;
  auto& rate = dynamic_cast<PowerLawRate&>(*rx->rate_);
  for (const auto& [c, v] : nu) rate.order_[c] = 0.0;
  for (const auto& [c, n] : order) rate.order_[c] = n;
  return rx;
}

const std::string BUT = "Butane", IBUT = "Isobutane", CH4 = "Methane", H2O = "Water", CO = "CarbonMonoxide",
                  H2 = "Hydrogen", CO2 = "CarbonDioxide", N2 = "Nitrogen";

// Methanation CO2 + 4 H2 = CH4 + 2 H2O: K(T) [bar^-2] from dH = -165 kJ/mol,
// dS = -172 J/(mol K) (constant).
constexpr double kMethanationA_K = 1.0326e-9;  // exp(-172 / R)
constexpr double kMethanationE_K = -165.0e3;
double MethanationK(double T) { return kMethanationA_K * std::exp(-kMethanationE_K / (kRg * T)); }
// Xu and Froment (1989): K1 [bar^2], K2 [-].
double XuFromentK1(double T) { return std::exp(30.114 - 26830.0 / T); }
double XuFromentK2(double T) { return std::exp(-4.036 + 4400.0 / T); }

std::unique_ptr<Solid> MakeSolid(Set set) {
  auto s = std::make_unique<Solid>();
  s->set = set;
  switch (set) {
    case Set::I:
      // Butane -> isobutane, first order (concentration basis), equal molar masses.
      s->T = 500.0;
      s->species = {Real(BUT), Real(IBUT)};
      s->reactions.push_back(PowerLaw("A to B", {{BUT, -1.0}, {IBUT, 1.0}}, {{BUT, 1.0}}, BUT, RateBasis::Concentration));
      s->base = {1e-3};
      break;
    case Set::II: {
      // A -> 3 B, first order, M_B / M_A = 1/8 (Lennard-Jones of methane and hydrogen).
      s->T = 600.0;
      Species a = Real(CH4), b = Real(H2);
      a.name = "A";
      a.M = 0.016;
      b.name = "B";
      b.M = 0.002;
      s->species = {a, b};
      s->reactions.push_back(PowerLaw("A to 3B", {{"A", -1.0}, {"B", 3.0}}, {{"A", 1.0}}, "A", RateBasis::Concentration));
      s->base = {1e-3};
      break;
    }
    case Set::III: {
      // CO2 + 4 H2 = CH4 + 2 H2O, reversible power law (bar), first order in CO2 and H2.
      s->T = 600.0;
      s->species = {Real(CO2), Real(H2), Real(CH4), Real(H2O)};
      auto rx = std::make_unique<Reaction>("Sabatier", 1);
      rx->nu_ = {{CO2, -1.0}, {H2, -4.0}, {CH4, 1.0}, {H2O, 2.0}};
      rx->rate_ = CreateReactionRate(ReactionRateType::ReversiblePowerLaw, rx->nu_);
      rx->basis_ = RateBasis::PartialPressure;
      rx->effectiveness_.key_component_ = CO2;
      auto& rate = dynamic_cast<ReversiblePowerLawRate&>(*rx->rate_);
      rate.order_[CO2] = 1.0;
      rate.order_[H2] = 1.0;
      rate.order_[CH4] = 0.0;
      rate.order_[H2O] = 0.0;
      rate.equilibrium_pre_exp_factor_ = kMethanationA_K;
      rate.equilibrium_energy_ = kMethanationE_K;
      s->reactions.push_back(std::move(rx));
      s->base = {1e-3};
      break;
    }
    case Set::IV: {
      // Xu and Froment (1989): SMR, WGS and global reforming, LHHW with one
      // squared four-term denominator (as test_reaction_startup.cpp).
      s->T = 800.0;
      s->species = {Real(CH4), Real(H2O), Real(CO), Real(H2), Real(CO2)};
      const double h = 1000.0 / 3600.0;
      const double A_K1 = std::exp(30.114), E_K1 = 26830.0 * kRg;
      const double A_K2 = std::exp(-4.036), E_K2 = -4400.0 * kRg;
      struct Rate {
        const char* name;
        std::map<std::string, double> nu;
        std::string key;
        double A, E, A_K, E_K;
        std::map<std::string, double> order;
      };
      const std::vector<Rate> rates = {
          {"SMR", {{CH4, -1}, {H2O, -1}, {CO, 1}, {H2, 3}}, CH4, 4.225e15 * h, 240.1e3, A_K1, E_K1,
           {{CH4, 1}, {H2O, 1}, {H2, -2.5}, {CO, 0}}},
          {"WGS", {{CO, -1}, {H2O, -1}, {CO2, 1}, {H2, 1}}, CO, 1.955e6 * h, 67.13e3, A_K2, E_K2,
           {{CO, 1}, {H2O, 1}, {H2, -1}, {CO2, 0}}},
          {"Global", {{CH4, -1}, {H2O, -2}, {CO2, 1}, {H2, 4}}, CH4, 1.020e15 * h, 243.9e3, A_K1 * A_K2, E_K1 + E_K2,
           {{CH4, 1}, {H2O, 2}, {H2, -3.5}, {CO2, 0}}},
      };
      struct Term { double A, E; std::map<std::string, double> exponent; };
      const std::vector<Term> terms = {{8.23e-5, -70.65e3, {{CO, 1}}},
                                       {6.12e-9, -82.90e3, {{H2, 1}}},
                                       {6.65e-4, -38.28e3, {{CH4, 1}}},
                                       {1.77e5, 88.68e3, {{H2O, 1}, {H2, -1}}}};
      for (const auto& r : rates) {
        auto rx = std::make_unique<Reaction>(r.name, 1);
        rx->nu_ = r.nu;
        rx->rate_ = CreateReactionRate(ReactionRateType::Lhhw, rx->nu_);
        rx->basis_ = RateBasis::PartialPressure;
        rx->effectiveness_.key_component_ = r.key;
        auto& rate = dynamic_cast<LhhwRate&>(*rx->rate_);
        rate.activation_energy_ = r.E;
        rate.order_.clear();
        for (const auto& [c, n] : r.order) rate.order_[c] = n;
        rate.reversible_ = true;
        rate.equilibrium_pre_exp_factor_ = r.A_K;
        rate.equilibrium_energy_ = r.E_K;
        rate.denominators_.assign(1, LhhwDenominator{});
        rate.denominators_[0].exponent_ = 2.0;
        for (const auto& t : terms) {
          LhhwAdsorptionTerm term;
          term.pre_exp_factor_ = t.A;
          term.energy_ = t.E;
          for (const auto& [c, e] : t.exponent) term.exponent_[c] = e;
          rate.denominators_[0].adsorption_.push_back(std::move(term));
        }
        s->base.push_back(r.A);
        s->reactions.push_back(std::move(rx));
      }
      break;
    }
  }
  s->Scale(1.0);
  return s;
}

// Mole fractions from moles.
std::map<std::string, double> Normalise(std::map<std::string, double> n) {
  double total = 0.0;
  for (const auto& [c, v] : n) total += v;
  for (auto& [c, v] : n) v /= total;
  return n;
}

// Methanation from y = (0.2 CO2, 0.8 H2) at extent x per mole of feed.
std::map<std::string, double> MethanationState(double x) {
  return Normalise({{CO2, 0.2 - x}, {H2, 0.8 - 4 * x}, {CH4, x}, {H2O, 2 * x}});
}
double MethanationEquilibriumExtent(double T, double P) {
  const double pbar = P * 1e-5, K = MethanationK(T);
  auto f = [&](double x) {
    auto y = MethanationState(x);
    return std::log(y[CH4]) + 2 * std::log(y[H2O]) - std::log(y[CO2]) - 4 * std::log(y[H2]) - 2 * std::log(pbar) -
           std::log(K);
  };
  double lo = 1e-12, hi = 0.2 * (1.0 - 1e-12);
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo + hi);
    (f(mid) < 0.0 ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

// Reforming from the feed (0.49 CH4, 0.49 H2O, 0.02 H2) at extents x1 (SMR)
// and x2 (WGS) per mole of feed.
std::map<std::string, double> ReformingState(double x1, double x2) {
  return Normalise({{CH4, 0.49 - x1}, {H2O, 0.49 - x1 - x2}, {CO, x1 - x2}, {H2, 0.02 + 3 * x1 + x2}, {CO2, x2}});
}
std::pair<double, double> ReformingEquilibrium(double T, double P) {
  const double pbar = P * 1e-5;
  auto residual = [&](double x1, double x2, double& f1, double& f2) {
    auto y = ReformingState(x1, x2);
    f1 = std::log(y[CO]) + 3 * std::log(y[H2]) + 2 * std::log(pbar) - std::log(y[CH4]) - std::log(y[H2O]) -
         std::log(XuFromentK1(T));
    f2 = std::log(y[CO2]) + std::log(y[H2]) - std::log(y[CO]) - std::log(y[H2O]) - std::log(XuFromentK2(T));
  };
  double x1 = 0.2, x2 = 0.05;
  for (int it = 0; it < 200; ++it) {
    double f1, f2;
    residual(x1, x2, f1, f2);
    if (std::abs(f1) + std::abs(f2) < 1e-13) break;
    const double h = 1e-9;
    double a1, a2, b1, b2;
    residual(x1 + h, x2, a1, a2);
    residual(x1, x2 + h, b1, b2);
    const double j11 = (a1 - f1) / h, j21 = (a2 - f2) / h, j12 = (b1 - f1) / h, j22 = (b2 - f2) / h;
    const double det = j11 * j22 - j12 * j21;
    const double d1 = -(f1 * j22 - f2 * j12) / det, d2 = -(j11 * f2 - j21 * f1) / det;
    double s = 1.0;
    for (int k = 0; k < 60; ++k) {
      bool ok = true;
      for (const auto& [c, v] : ReformingState(x1 + s * d1, x2 + s * d2)) ok = ok && v > 0.0;
      if (ok) break;
      s *= 0.5;
    }
    x1 += s * d1;
    x2 += s * d2;
  }
  return {x1, x2};
}

std::map<std::string, double> SurfaceComposition(Set set, Composition c, double T, double P) {
  switch (set) {
    case Set::I:
      if (c == Composition::Stoichiometric) return {{BUT, 1.0}, {IBUT, 0.0}};
      if (c == Composition::Dilute) return {{BUT, 0.01}, {IBUT, 0.99}};
      return {{BUT, 0.5}, {IBUT, 0.5}};
    case Set::II:
      if (c == Composition::Stoichiometric) return {{"A", 1.0}, {"B", 0.0}};
      if (c == Composition::Dilute) return {{"A", 0.01}, {"B", 0.99}};
      return {{"A", 0.25}, {"B", 0.75}};
    case Set::III:
      if (c == Composition::Stoichiometric) return MethanationState(0.0);
      if (c == Composition::Dilute) return {{CO2, 0.01}, {H2, 0.99}, {CH4, 0.0}, {H2O, 0.0}};
      if (c == Composition::HalfConverted) return MethanationState(0.1);
      return MethanationState(0.95 * MethanationEquilibriumExtent(T, P));
    default:
      if (c == Composition::Stoichiometric) return ReformingState(0.0, 0.0);
      if (c == Composition::Dilute) return {{CH4, 0.01}, {H2O, 0.97}, {CO, 0.0}, {H2, 0.02}, {CO2, 0.0}};
      if (c == Composition::HalfConverted) return ReformingState(0.245, 0.0);
      {
        const auto [x1, x2] = ReformingEquilibrium(T, P);
        return ReformingState(0.95 * x1, 0.95 * x2);
      }
  }
}

// ---- the path integrals of the test-side variants --------------------------------------

// The generalised modulus over a path from the surface partial pressures
// p_s: dp_i/dp_A = slope_i(p), integral of D_eff,A(p) R_A(p) dC_A, ending
// where R_A changes sign or a component runs out. Classical RK4 with
// `steps` steps over the range `range` of p_A [Pa], at most 4 ranges; the
// end is located by bisection on the step length. Returns eta (NaN when the
// modulus cannot be formed). R_A(p) is the consumption of A per particle
// volume [mol/(m3 s)]; slope and D_eff return false on a refused state.
struct PathFunctions {
  std::function<bool(const double* p, double* slope, double& D_eff)> transport;
  std::function<double(const double* p)> consumption;  // R_A [mol/(m3 s)]
};

double PathEta(const PathFunctions& f, const std::vector<double>& ps, double T, double range, Shape shape,
               double L, int steps = 400) {
  const int n = static_cast<int>(ps.size());
  const double RT = kRg * T;
  const double RAs = f.consumption(ps.data());
  if (!(RAs != 0.0) || !std::isfinite(RAs) || !(range > 0.0)) return kNaN;
  const double dir = RAs > 0.0 ? 1.0 : -1.0;
  const double sgn = -dir;  // dp_A / dt
  const double h = range / steps;
  using X = std::vector<double>;
  // X = p_0..p_{n-1}, I.
  auto deriv = [&](const X& x, X& dx) {
    std::vector<double> slope(n);
    double D = 0.0;
    if (!f.transport(x.data(), slope.data(), D) || !(D > 0.0)) return false;
    const double R = f.consumption(x.data());
    for (int i = 0; i < n; ++i) dx[i] = sgn * slope[i];
    dx[n] = D * R * dir / RT;
    return true;
  };
  auto rk4 = [&](const X& x, double hs, X& out) {
    X k1(n + 1), k2(n + 1), k3(n + 1), k4(n + 1), t(n + 1);
    if (!deriv(x, k1)) return false;
    for (int i = 0; i <= n; ++i) t[i] = x[i] + 0.5 * hs * k1[i];
    if (!deriv(t, k2)) return false;
    for (int i = 0; i <= n; ++i) t[i] = x[i] + 0.5 * hs * k2[i];
    if (!deriv(t, k3)) return false;
    for (int i = 0; i <= n; ++i) t[i] = x[i] + hs * k3[i];
    if (!deriv(t, k4)) return false;
    out.resize(n + 1);
    for (int i = 0; i <= n; ++i) out[i] = x[i] + hs / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return true;
  };
  auto past_end = [&](const X& x) {
    for (int i = 0; i < n; ++i)
      if (ps[i] > 0.0 && x[i] <= 0.0) return true;
    return !(dir * f.consumption(x.data()) > 0.0);
  };
  X x(ps);
  x.push_back(0.0);
  X x1;
  bool ended = false;
  for (int k = 0; k < 4 * steps && !ended; ++k) {
    bool ok = rk4(x, h, x1);
    if (ok && !past_end(x1)) {
      x = x1;
      continue;
    }
    // The end inside this step: bisection on the step length.
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 60; ++it) {
      const double mid = 0.5 * (lo + hi);
      X xm;
      if (rk4(x, mid * h, xm) && !past_end(xm)) lo = mid;
      else hi = mid;
    }
    X xe;
    if (lo > 0.0 && rk4(x, lo * h, xe)) x = xe;
    ended = true;
  }
  const double I = x[n];
  if (!(I > 0.0) || !std::isfinite(I)) return kNaN;
  // R_A per particle volume; I is integral D R_A dC_A.
  const double phi = L * std::abs(RAs) / std::sqrt(2.0 * I);
  return ShapeEffectiveness(shape, phi);
}

// The range of p_A along a straight line with slopes `slope` until a
// component runs out (in the direction `dir` of consumption).
double LineRange(const std::vector<double>& ps, const std::vector<double>& slope, int kA, double dir) {
  double range = std::numeric_limits<double>::infinity();
  const int n = static_cast<int>(ps.size());
  for (int i = 0; i < n; ++i) {
    // p_i = ps_i + slope_i (p_A - p_A,s), p_A - p_A,s = -dir t.
    const double rate = -dir * slope[i];
    if (rate < 0.0 && ps[i] > 0.0) range = std::min(range, ps[i] / -rate);
  }
  return std::isfinite(range) ? range : ps[kA];
}

// ---- one point of the map -------------------------------------------------------------

struct PointSpec {
  Set set;
  Shape shape;
  double pore_nm;
  double P_bar;
  Composition composition;
  double phi;
  PelletTransport transport;
};

constexpr int kSteps[4] = {4, 8, 16, 32};

struct ReactionResult {
  std::string name;
  double eta_ref = kNaN;
  double eta_thiele = kNaN, eta_bosanquet = kNaN;
  double eta_dgm[4] = {kNaN, kNaN, kNaN, kNaN};  // M = 4, 8, 16, 32
  double eta_frozen = kNaN, eta_line = kNaN;
  double eta_one_ratio = kNaN, eta_one_ratio_co = kNaN;  // set iv
  double eta_ref_alone = kNaN;  // set iv: the reference with this reaction alone on the solid
};

struct PointResult {
  PointSpec spec;
  bool converged = false;
  std::string message;
  double lambda = kNaN;
  double closure = kNaN, richardson = kNaN, flux_eta_error = kNaN;
  int cells = 0;
  double co_ratio = kNaN;  // set iv: net CO production / net CH4 consumption at the surface
  std::vector<ReactionResult> reactions;
};

double Rel(double eta, double ref) { return eta / ref - 1.0; }

constexpr double kRadius = 1.5e-3;   // pellet radius or half-thickness [m]
constexpr double kDensity = 1500.0;  // rho_p [kg/m3]

// The rate scale lambda that gives the first reaction the dusty-gas modulus
// phi (full model, 64 steps): phi is proportional to sqrt(lambda).
double LambdaFor(Solid& solid, const Pores& pores, const ReactionState& s, Shape shape, double phi) {
  solid.Scale(1.0);
  PoreTransport t = pores.t;
  t.viscous_flow = true;
  const ParticleGeometry g{shape, kRadius / (ShapeIndex(shape) + 1)};
  const auto path = solid.reactions[0]->DustyGasModulus(s, g, kDensity, t, 64);
  if (!(path.phi > 0.0)) return kNaN;
  return (phi / path.phi) * (phi / path.phi);
}

PointResult Evaluate(const PointSpec& spec, const PelletOptions& opt = {}) {
  PointResult out;
  out.spec = spec;
  auto solid = MakeSolid(spec.set);
  const double T = solid->T, P = spec.P_bar * 1e5;
  Pores pores(solid->species, T, P, spec.pore_nm * 1e-9);
  const auto y = SurfaceComposition(spec.set, spec.composition, T, P);
  ReactionState s;
  s.T = T;
  s.P = P;
  s.y = &y;
  const double lambda = LambdaFor(*solid, pores, s, spec.shape, spec.phi);
  out.lambda = lambda;
  if (!std::isfinite(lambda)) {
    out.message = "no modulus at the surface";
    return out;
  }
  solid->Scale(lambda);

  // The reference.
  PelletProblem pb;
  pb.reactions = solid->Pointers();
  pb.pores = pores.t;
  pb.transport = spec.transport;
  pb.shape = spec.shape;
  pb.radius = kRadius;
  pb.particle_density = kDensity;
  pb.surface = s;
  const PelletSolution ref = SolvePellet(pb, opt);
  out.converged = ref.converged;
  out.message = ref.message;
  out.closure = ref.closure_error;
  out.richardson = ref.richardson_difference;
  out.cells = ref.cells;
  if (ref.converged && solid->reactions.size() == 1)
    out.flux_eta_error = std::abs(ref.surface_flux_eta / ref.eta_fine[0] - 1.0);

  const int n = static_cast<int>(pores.names.size());
  std::vector<double> ps(n);
  for (int i = 0; i < n; ++i) {
    const auto it = y.find(pores.names[i]);
    ps[i] = (it == y.end() ? 0.0 : it->second) * P;
  }
  const ParticleGeometry geom{spec.shape, kRadius / (ShapeIndex(spec.shape) + 1)};
  const double f = pores.t.porosity_over_tortuosity;
  const bool modes = spec.transport != PelletTransport::FinePore;
  PoreTransport t = pores.t;
  t.viscous_flow = spec.transport == PelletTransport::Full;

  for (size_t r = 0; r < solid->reactions.size(); ++r) {
    Reaction& rx = *solid->reactions[r];
    ReactionResult rr;
    rr.name = rx.name_;
    if (ref.converged) rr.eta_ref = ref.eta[r];
    if (modes) {
      const std::string key = rx.KeyReactant();
      const int kA = pores.Index(key);
      // Wilke D_m,A at the surface; Bosanquet with D_K,A.
      std::vector<double> yj, Dj;
      for (int j = 0; j < n; ++j)
        if (j != kA) {
          yj.push_back(ps[j] / P);
          Dj.push_back(pores.D[kA * n + j]);
        }
      const double Dm = WilkeMixtureDiffusivity(yj.data(), Dj.data(), yj.size());
      const double DK = dusty_gas::KnudsenDiffusivity(pores.t.pore_radius, T, pores.M[kA]);
      rx.effectiveness_.mode_ = EffectivenessMode::Thiele;
      rr.eta_thiele = rx.Effectiveness(s, geom, kDensity, f * Dm);
      rr.eta_bosanquet = rx.Effectiveness(s, geom, kDensity, f / (1.0 / DK + 1.0 / Dm));
      rx.effectiveness_.mode_ = EffectivenessMode::DustyGas;
      for (int m = 0; m < 4; ++m) {
        const auto path = rx.DustyGasModulus(s, geom, kDensity, t, kSteps[m]);
        rr.eta_dgm[m] = path.ok ? path.eta : kNaN;
      }
      // Test-side variants (each reaction alone).
      std::vector<double> alpha(n, 0.0);
      for (const auto& [c, v] : rx.nu_) alpha[pores.Index(c)] = v / rx.nu_.at(key);
      const double scale = std::abs(rx.nu_.at(key)) * kDensity;
      std::map<std::string, double> yp = y;
      ReactionState st = s;
      st.y = &yp;
      auto consumption = [&](const double* p) {
        double Pp = 0.0;
        for (int i = 0; i < n; ++i) Pp += std::max(p[i], 0.0);
        if (!(Pp > 0.0)) return 0.0;
        for (int i = 0; i < n; ++i) yp[pores.names[i]] = std::max(p[i], 0.0) / Pp;
        st.P = Pp;
        return scale * rx.IntrinsicRate(st);
      };
      const double RAs = consumption(ps.data());
      const double dir = RAs > 0.0 ? 1.0 : -1.0;
      std::vector<double> slope_s(n);
      const double Ds = DustyGasKeyDiffusivity(t, ps.data(), T, alpha.data(), kA, slope_s.data());
      if (Ds > 0.0 && RAs != 0.0) {
        for (const auto* slopes : {&slope_s, &alpha}) {
          const std::vector<double> sl = *slopes;
          PathFunctions pf;
          pf.consumption = consumption;
          pf.transport = [&, sl](const double* p, double* slope, double& D) {
            std::vector<double> q(p, p + n);
            for (double& v : q) v = std::max(v, 0.0);
            D = DustyGasKeyDiffusivity(t, q.data(), T, alpha.data(), kA);
            for (int i = 0; i < n; ++i) slope[i] = sl[i];
            return D > 0.0 && std::isfinite(D);
          };
          const double eta = PathEta(pf, ps, T, LineRange(ps, sl, kA, dir), spec.shape, geom.length);
          (slopes == &slope_s ? rr.eta_frozen : rr.eta_line) = eta;
        }
      }
    }
    // Set iv: the reference with this reaction alone (the coupling's share
    // of the error of the modes, which treat each reaction alone).
    if (modes && spec.set == Set::IV && std::isfinite(rr.eta_ref)) {
      PelletProblem alone = pb;
      alone.reactions = {&rx};
      const PelletSolution a = SolvePellet(alone, opt);
      if (a.converged) rr.eta_ref_alone = a.eta[0];
    }
    out.reactions.push_back(rr);
  }

  // Set iv: one flux ratio for the whole solid from the surface net
  // production rates, with CH4 (and, to show the singularity, CO) as the key.
  if (modes && spec.set == Set::IV) {
    std::map<std::string, double> yp = y;
    ReactionState st = s;
    st.y = &yp;
    auto net = [&](const double* p, std::vector<double>& w) {
      double Pp = 0.0;
      for (int i = 0; i < n; ++i) Pp += std::max(p[i], 0.0);
      w.assign(n, 0.0);
      if (!(Pp > 0.0)) return;
      for (int i = 0; i < n; ++i) yp[pores.names[i]] = std::max(p[i], 0.0) / Pp;
      st.P = Pp;
      for (auto& rx : solid->reactions) {
        const double rate = rx->IntrinsicRate(st);
        for (const auto& [c, v] : rx->nu_) w[pores.Index(c)] += kDensity * v * rate;
      }
    };
    std::vector<double> w_s;
    net(ps.data(), w_s);
    out.co_ratio = w_s[pores.Index(CO)] / -w_s[pores.Index(CH4)];
    for (const std::string& key : {CH4, CO}) {
      const int kA = pores.Index(key);
      std::vector<double> alpha(n);
      for (int i = 0; i < n; ++i) alpha[i] = w_s[i] / w_s[kA];
      PathFunctions pf;
      pf.consumption = [&, kA](const double* p) {
        std::vector<double> w;
        net(p, w);
        return -w[kA];
      };
      pf.transport = [&, alpha, kA](const double* p, double* slope, double& D) {
        std::vector<double> q(p, p + n);
        for (double& v : q) v = std::max(v, 0.0);
        D = DustyGasKeyDiffusivity(t, q.data(), T, alpha.data(), kA, slope);
        return D > 0.0 && std::isfinite(D);
      };
      // The range: the stoichiometric line of the ratio.
      const double RA = pf.consumption(ps.data());
      const double eta = std::isfinite(RA) && RA != 0.0
                             ? PathEta(pf, ps, T, LineRange(ps, alpha, kA, RA > 0.0 ? 1.0 : -1.0), spec.shape,
                                       geom.length)
                             : kNaN;
      for (auto& rr : out.reactions) (key == CH4 ? rr.eta_one_ratio : rr.eta_one_ratio_co) = eta;
    }
  }
  return out;
}

// ---- self-checks -----------------------------------------------------------------------

// First-order A -> B with equal D_ij (butane/isobutane, equal molar masses)
// and an inert. A and B have the same Knudsen diffusivity and N_B = -N_A, so
// there is no pressure gradient and the inert does not move: N_A = -D_eff
// grad C_A with the Bosanquet D_eff = (eps/tau) / (1/D_K,A + 1/D) exactly, in
// every transport variant. The closed form is eta_shape(L sqrt(k_v /
// D_eff)). (Removing the Knudsen term altogether is not possible: the DGM
// without it is singular in the total flux.)
struct FirstOrderCase {
  std::vector<Species> sp{Real(BUT), Real(IBUT), Real(N2)};
  double T = 500.0, P = 2e5, D = 2e-5, k = 1e-3;
  std::map<std::string, double> y{{BUT, 0.3}, {IBUT, 0.1}, {N2, 0.6}};
  Pores pores{sp, T, P, 1e-6, D};
  std::unique_ptr<Reaction> rx = PowerLaw("A to B", {{BUT, -1.0}, {IBUT, 1.0}}, {{BUT, 1.0}}, BUT, RateBasis::Concentration);
  ReactionState s;
  FirstOrderCase() {
    s.T = T;
    s.P = P;
    s.y = &y;
  }
  double Deff() const {
    const double DK = dusty_gas::KnudsenDiffusivity(pores.t.pore_radius, T, pores.M[0]);
    return pores.t.porosity_over_tortuosity / (1.0 / DK + 1.0 / D);
  }
  // The closed form: eta_shape(L sqrt(k_v / D_eff)), k_v = rho k.
  double Exact(Shape shape, double k_scaled) const {
    const double L = kRadius / (ShapeIndex(shape) + 1);
    return ShapeEffectiveness(shape, L * std::sqrt(kDensity * k_scaled / Deff()));
  }
  // The rate constant that gives the modulus phi.
  double KFor(Shape shape, double phi) const {
    const double L = kRadius / (ShapeIndex(shape) + 1);
    return phi * phi * Deff() / (L * L * kDensity);
  }
  PelletProblem Problem(Shape shape, PelletTransport transport) {
    PelletProblem pb;
    pb.reactions = {rx.get()};
    pb.pores = pores.t;
    pb.transport = transport;
    pb.shape = shape;
    pb.radius = kRadius;
    pb.particle_density = kDensity;
    pb.surface = s;
    return pb;
  }
};

TEST(PelletReference, FirstOrderMatchesTheClosedFormForEveryShape) {
  FirstOrderCase c;
  for (PelletTransport tr : {PelletTransport::Full, PelletTransport::Isobaric, PelletTransport::FinePore}) {
    for (Shape shape : {Shape::Sphere, Shape::Cylinder, Shape::Slab}) {
      for (double phi : {0.1, 1.0, 3.0, 10.0, 30.0}) {
        const double k = c.KFor(shape, phi);
        PreExp(*c.rx) = k;
        const auto sol = SolvePellet(c.Problem(shape, tr));
        ASSERT_TRUE(sol.converged) << sol.message;
        const double exact = c.Exact(shape, k);
        EXPECT_NEAR(sol.eta[0] / exact, 1.0, 1e-4)
            << ShapeName(shape) << " phi " << phi << " " << TransportName(tr) << " eta " << sol.eta[0] << " exact " << exact;
        EXPECT_LT(sol.closure_error, 1e-6);
        // Second order: the error of the 2n grid is about a quarter of the n grid's.
        const double e1 = sol.eta_coarse[0] - exact, e2 = sol.eta_fine[0] - exact;
        if (std::abs(e1) > 1e-8 * exact) EXPECT_NEAR(e1 / e2, 4.0, 0.5) << ShapeName(shape) << " phi " << phi;
      }
    }
  }
}

TEST(PelletReference, MassClosure) {
  // A -> 3 B with a light B in fine pores: the pressure inside rises.
  for (PelletTransport tr : {PelletTransport::Full, PelletTransport::Isobaric, PelletTransport::FinePore}) {
    const auto res = Evaluate({Set::II, Shape::Sphere, 5.0, 1.0, Composition::Stoichiometric, 3.0, tr});
    ASSERT_TRUE(res.converged) << res.message;
    EXPECT_LT(res.closure, 1e-6) << TransportName(tr);
    EXPECT_LT(res.flux_eta_error, 1e-6) << TransportName(tr);
  }
  // Three reactions on one solid.
  const auto res = Evaluate({Set::IV, Shape::Sphere, 20.0, 5.0, Composition::HalfConverted, 3.0, PelletTransport::Full});
  ASSERT_TRUE(res.converged) << res.message;
  EXPECT_LT(res.closure, 1e-6);
}

TEST(PelletReference, LinearReversibleIsTheThieleMode) {
  // A <-> B with an inert and equal D_ij (FirstOrderCase): the generalised
  // modulus is exact for linear kinetics.
  FirstOrderCase c;
  Reaction rx("A to B", 1);
  rx.nu_ = {{BUT, -1.0}, {IBUT, 1.0}};
  rx.rate_ = CreateReactionRate(ReactionRateType::ReversiblePowerLaw, rx.nu_);
  rx.basis_ = RateBasis::Concentration;
  rx.effectiveness_.mode_ = EffectivenessMode::Thiele;
  rx.effectiveness_.key_component_ = BUT;
  auto& rev = dynamic_cast<ReversiblePowerLawRate&>(*rx.rate_);
  rev.order_[BUT] = 1.0;
  rev.order_[IBUT] = 0.0;
  rev.equilibrium_pre_exp_factor_ = 0.8;
  for (PelletTransport tr : {PelletTransport::Full, PelletTransport::Isobaric, PelletTransport::FinePore}) {
    for (Shape shape : {Shape::Sphere, Shape::Cylinder, Shape::Slab}) {
      for (double phi : {0.3, 3.0, 30.0}) {
        rev.pre_exp_factor_ = c.KFor(shape, phi);
        PelletProblem pb = c.Problem(shape, tr);
        pb.reactions = {&rx};
        const auto sol = SolvePellet(pb);
        ASSERT_TRUE(sol.converged) << sol.message;
        const double eta_t =
            rx.Effectiveness(c.s, ParticleGeometry{shape, kRadius / (ShapeIndex(shape) + 1)}, kDensity, c.Deff());
        EXPECT_NEAR(sol.eta[0] / eta_t, 1.0, 1e-4) << ShapeName(shape) << " phi " << phi;
      }
    }
  }
}

// ---- the map -----------------------------------------------------------------------------

// The limits where the dusty-gas reduction of one reaction is exact, and the
// tolerance there (sets i-iii, full and isobaric transport). The
// generalised-modulus interpolation error goes to zero as phi^2 at small phi
// and as 1/phi at large phi in spheres and cylinders (their shape functions
// carry the curvature correction of a first-order rate); in a slab it
// vanishes at large phi. At phi = 0.1 and 30 it is up to 2e-3 in curved
// pellets (set ii, stoichiometric): reported in docs/reactions.md, not
// asserted. 0 = not asserted.
double AsymptoteTolerance(const PointSpec& s) {
  if (s.set == Set::IV || s.transport == PelletTransport::FinePore) return 0.0;
  if (s.phi <= 0.01) return 1e-4;
  if (s.phi >= 100.0) return 1e-3;
  if (s.shape == Shape::Slab && s.phi >= 30.0) return 1e-5;
  return 0.0;
}

void CheckPoint(const PointResult& r) {
  const std::string where = std::string(SetName(r.spec.set)) + " " + ShapeName(r.spec.shape) + " r_p " +
                            std::to_string(r.spec.pore_nm) + " nm, " + std::to_string(r.spec.P_bar) + " bar, " +
                            CompositionName(r.spec.composition) + ", phi " + std::to_string(r.spec.phi) + ", " +
                            TransportName(r.spec.transport);
  ASSERT_TRUE(r.converged) << where << ": " << r.message;
  EXPECT_LT(r.closure, 1e-6) << where;
  if (const double tol = AsymptoteTolerance(r.spec); tol > 0.0) {
    const auto& rr = r.reactions[0];
    EXPECT_NEAR(Rel(rr.eta_dgm[2], rr.eta_ref), 0.0, tol) << where << ": eta_ref " << rr.eta_ref << " dusty_gas "
                                                          << rr.eta_dgm[2];
  }
}

// The asymptotes phi = 0.01 and 100 for sets i-iii in every shape.
std::vector<PointSpec> AsymptotePoints(bool full) {
  std::vector<PointSpec> out;
  const std::vector<double> radii = full ? std::vector<double>{2.0, 5.0, 20.0, 100.0, 1000.0} : std::vector<double>{20.0};
  const std::vector<double> pressures = full ? std::vector<double>{1.0, 5.0, 30.0} : std::vector<double>{30.0};
  const std::vector<PelletTransport> transports =
      full ? std::vector<PelletTransport>{PelletTransport::Full, PelletTransport::Isobaric}
           : std::vector<PelletTransport>{PelletTransport::Full};
  for (Set set : {Set::I, Set::II, Set::III}) {
    std::vector<Composition> comps{Composition::Stoichiometric};
    if (full) {
      comps = {Composition::Stoichiometric, Composition::Dilute, Composition::HalfConverted};
      if (set == Set::III) comps.push_back(Composition::NearEquilibrium);
    }
    for (Shape sh : {Shape::Sphere, Shape::Cylinder, Shape::Slab})
      for (double r : radii)
        for (double P : pressures)
          for (Composition c : comps)
            for (PelletTransport tr : transports)
              for (double phi : {0.01, 100.0}) out.push_back({set, sh, r, P, c, phi, tr});
  }
  return out;
}

std::vector<PointSpec> FastSubset() {
  std::vector<PointSpec> out;
  for (Shape sh : {Shape::Sphere, Shape::Cylinder, Shape::Slab})
    for (double phi : {0.1, 30.0}) out.push_back({Set::I, sh, 20.0, 5.0, Composition::Stoichiometric, phi, PelletTransport::Full});
  for (PelletTransport tr : {PelletTransport::Full, PelletTransport::Isobaric})
    for (double phi : {0.1, 30.0}) out.push_back({Set::II, Shape::Sphere, 5.0, 1.0, Composition::Stoichiometric, phi, tr});
  for (Shape sh : {Shape::Sphere, Shape::Slab})
    for (Composition c : {Composition::Stoichiometric, Composition::NearEquilibrium})
      for (double phi : {0.1, 30.0}) out.push_back({Set::III, sh, 20.0, 5.0, c, phi, PelletTransport::Full});
  for (Composition c : {Composition::Stoichiometric, Composition::NearEquilibrium})
    for (double phi : {0.1, 3.0, 30.0}) out.push_back({Set::IV, Shape::Sphere, 20.0, 5.0, c, phi, PelletTransport::Full});
  return out;
}

std::vector<PointSpec> FullGrid() {
  std::vector<PointSpec> out;
  for (Set set : {Set::I, Set::II, Set::III, Set::IV}) {
    std::vector<Shape> shapes{Shape::Sphere};
    if (set == Set::I || set == Set::III) shapes = {Shape::Sphere, Shape::Cylinder, Shape::Slab};
    std::vector<Composition> comps{Composition::Stoichiometric, Composition::Dilute, Composition::HalfConverted};
    if (set == Set::III || set == Set::IV) comps.push_back(Composition::NearEquilibrium);
    for (Shape sh : shapes)
      for (double r : {2.0, 5.0, 20.0, 100.0, 1000.0})
        for (double P : {1.0, 5.0, 30.0})
          for (Composition c : comps)
            for (PelletTransport tr : {PelletTransport::Full, PelletTransport::Isobaric, PelletTransport::FinePore})
              for (double phi : {0.1, 1.0, 3.0, 10.0, 30.0}) out.push_back({set, sh, r, P, c, phi, tr});
  }
  return out;
}

std::vector<PointResult> EvaluateAll(const std::vector<PointSpec>& specs) {
  std::vector<PointResult> out(specs.size());
  std::atomic<size_t> next{0};
  const unsigned workers = std::max(1u, std::min(8u, std::thread::hardware_concurrency()));
  std::vector<std::thread> pool;
  for (unsigned w = 0; w < workers; ++w)
    pool.emplace_back([&] {
      for (size_t i = next++; i < specs.size(); i = next++) out[i] = Evaluate(specs[i]);
    });
  for (auto& t : pool) t.join();
  return out;
}

TEST(PelletReference, Subset) {
  for (const auto& r : EvaluateAll(FastSubset())) CheckPoint(r);
}

TEST(PelletReference, Asymptotes) {
  for (const auto& r : EvaluateAll(AsymptotePoints(false))) CheckPoint(r);
}

// ---- outputs -----------------------------------------------------------------------------

std::string Num(double v) {
  if (!std::isfinite(v)) return "";
  std::ostringstream os;
  os << std::setprecision(8) << v;
  return os.str();
}

void WriteCsv(const std::vector<PointResult>& rs, const std::filesystem::path& file) {
  std::ofstream os(file);
  os << "set,shape,pore_nm,P_bar,composition,phi,transport,lambda,converged,message,cells,richardson,closure,"
        "co_ratio,reaction,eta_ref,eta_thiele,eta_bosanquet,eta_dgm4,eta_dgm8,eta_dgm16,eta_dgm32,eta_frozen,"
        "eta_line,eta_one_ratio,eta_one_ratio_co,eta_ref_alone\n";
  for (const auto& r : rs)
    for (const auto& rr : r.reactions)
      os << SetName(r.spec.set) << ',' << ShapeName(r.spec.shape) << ',' << r.spec.pore_nm << ',' << r.spec.P_bar << ','
         << CompositionName(r.spec.composition) << ',' << r.spec.phi << ',' << TransportName(r.spec.transport) << ','
         << Num(r.lambda) << ',' << r.converged << ",\"" << r.message << "\"," << r.cells << ',' << Num(r.richardson)
         << ',' << Num(r.closure) << ',' << Num(r.co_ratio) << ',' << rr.name << ',' << Num(rr.eta_ref) << ','
         << Num(rr.eta_thiele) << ',' << Num(rr.eta_bosanquet) << ',' << Num(rr.eta_dgm[0]) << ','
         << Num(rr.eta_dgm[1]) << ',' << Num(rr.eta_dgm[2]) << ',' << Num(rr.eta_dgm[3]) << ','
         << Num(rr.eta_frozen) << ',' << Num(rr.eta_line) << ',' << Num(rr.eta_one_ratio) << ','
         << Num(rr.eta_one_ratio_co) << ',' << Num(rr.eta_ref_alone) << '\n';
}

struct Stats {
  std::vector<double> e;
  void Add(double v) {
    if (std::isfinite(v)) e.push_back(std::abs(v));
  }
  std::string Max() const { return e.empty() ? "–" : Pct(*std::max_element(e.begin(), e.end())); }
  std::string Median() const {
    if (e.empty()) return "–";
    std::vector<double> c = e;
    std::nth_element(c.begin(), c.begin() + c.size() / 2, c.end());
    return Pct(c[c.size() / 2]);
  }
  static std::string Pct(double v) {
    std::ostringstream os;
    if (v < 1e-4) {
      os << std::scientific << std::setprecision(0) << v * 100 << " %";
    } else {
      os << std::fixed << std::setprecision(v < 0.01 ? 3 : v < 0.1 ? 2 : 1) << v * 100 << " %";
    }
    return os.str();
  }
};

std::string Summary(const std::vector<PointResult>& rs) {
  std::ostringstream os;
  const char* regimes[3] = {"phi <= 1", "1 < phi < 10", "phi >= 10"};
  auto regime = [](double phi) { return phi <= 1.0 ? 0 : phi >= 10.0 ? 2 : 1; };
  struct Mode { const char* name; std::function<double(const ReactionResult&)> eta; };
  const std::vector<Mode> modes = {
      {"thiele", [](const ReactionResult& r) { return r.eta_thiele; }},
      {"thiele + Bosanquet", [](const ReactionResult& r) { return r.eta_bosanquet; }},
      {"dusty_gas (M = 16)", [](const ReactionResult& r) { return r.eta_dgm[2]; }},
      {"frozen surface path", [](const ReactionResult& r) { return r.eta_frozen; }},
      {"stoichiometric line, DGM D_eff", [](const ReactionResult& r) { return r.eta_line; }},
      {"one ratio (key CH4)", [](const ReactionResult& r) { return r.eta_one_ratio; }},
      {"one ratio (key CO)", [](const ReactionResult& r) { return r.eta_one_ratio_co; }},
      {"reference, the reaction alone", [](const ReactionResult& r) { return r.eta_ref_alone; }},
  };
  size_t total = 0, failed = 0;
  for (const auto& r : rs) {
    ++total;
    if (!r.converged) ++failed;
  }
  os << "Points: " << total << ", reference failures: " << failed << "\n\n";
  for (const auto& r : rs)
    if (!r.converged)
      os << "- failed: " << SetName(r.spec.set) << " " << ShapeName(r.spec.shape) << " " << r.spec.pore_nm << " nm "
         << r.spec.P_bar << " bar " << CompositionName(r.spec.composition) << " phi " << r.spec.phi << " "
         << TransportName(r.spec.transport) << ": " << r.message << "\n";
  for (Set set : {Set::I, Set::II, Set::III, Set::IV}) {
    std::vector<std::string> names;
    for (const auto& r : rs)
      if (r.spec.set == set && names.empty())
        for (const auto& rr : r.reactions) names.push_back(rr.name);
    for (size_t q = 0; q < names.size(); ++q) {
      os << "\n### Set " << SetName(set) << ": " << names[q]
         << " (|eta / eta_ref - 1|, max / median, full and isobaric transport)\n\n";
      os << "| Mode | " << regimes[0] << " | " << regimes[1] << " | " << regimes[2] << " |\n|---|---|---|---|\n";
      // A reaction whose rate changes sign inside the pellet can have eta_ref
      // <= 0 (the global reforming reaction once the shift makes CO2): no
      // relative error there; counted below.
      auto usable = [&](const PointResult& r) {
        return r.spec.set == set && r.converged && r.spec.transport != PelletTransport::FinePore &&
               r.reactions[q].eta_ref > 0.0;
      };
      for (const auto& m : modes) {
        Stats st[3];
        for (const auto& r : rs)
          if (usable(r)) st[regime(r.spec.phi)].Add(Rel(m.eta(r.reactions[q]), r.reactions[q].eta_ref));
        if (st[0].e.empty() && st[1].e.empty() && st[2].e.empty()) continue;
        os << "| " << m.name;
        for (int g = 0; g < 3; ++g) os << " | " << st[g].Max() << " / " << st[g].Median();
        os << " |\n";
      }
      size_t reversed = 0, undefined = 0;
      for (const auto& r : rs)
        if (r.spec.set == set && r.converged && r.spec.transport != PelletTransport::FinePore) {
          if (!std::isfinite(r.reactions[q].eta_ref)) ++undefined;
          else if (!(r.reactions[q].eta_ref > 0.0)) ++reversed;
        }
      if (reversed || undefined)
        os << "\nNot in the table: " << reversed << " points with eta_ref <= 0, " << undefined
           << " with no rate at the surface.\n";
      // The RK4 steps.
      os << "\nRK4 steps (max / median over all phi): ";
      for (int m = 0; m < 4; ++m) {
        Stats st;
        for (const auto& r : rs)
          if (usable(r)) st.Add(Rel(r.reactions[q].eta_dgm[m], r.reactions[q].eta_ref));
        os << "M = " << kSteps[m] << ": " << st.Max() << " / " << st.Median() << (m < 3 ? "; " : "\n");
      }
      if (set == Set::IV) {
        Stats st[3];
        for (const auto& r : rs)
          if (usable(r) && r.reactions[q].eta_ref_alone > 0.0)
            st[regime(r.spec.phi)].Add(Rel(r.reactions[q].eta_dgm[2], r.reactions[q].eta_ref_alone));
        os << "dusty_gas (M = 16) against the reference with the reaction alone:";
        for (int g = 0; g < 3; ++g) os << " " << regimes[g] << " " << st[g].Max() << " / " << st[g].Median() << ";";
        os << "\n";
      }
      // The RK4 step error alone: eta_M against eta_32.
      os << "RK4 step error |eta_M / eta_32 - 1| (max / median): ";
      for (int m = 0; m < 3; ++m) {
        Stats st;
        for (const auto& r : rs)
          if (r.spec.set == set && r.converged && r.spec.transport != PelletTransport::FinePore)
            st.Add(Rel(r.reactions[q].eta_dgm[m], r.reactions[q].eta_dgm[3]));
        os << "M = " << kSteps[m] << ": " << st.Max() << " / " << st.Median() << (m < 2 ? "; " : "\n");
      }
      // B0 = 0 against the full model (reference against reference).
      Stats b0;
      for (const auto& a : rs)
        if (a.spec.set == set && a.spec.transport == PelletTransport::FinePore && a.converged)
          for (const auto& b : rs)
            if (b.converged && b.spec.transport == PelletTransport::Full && b.spec.set == a.spec.set &&
                b.spec.shape == a.spec.shape && b.spec.pore_nm == a.spec.pore_nm && b.spec.P_bar == a.spec.P_bar &&
                b.spec.composition == a.spec.composition && b.spec.phi == a.spec.phi)
              b0.Add(Rel(a.reactions[q].eta_ref, b.reactions[q].eta_ref));
      os << "Reference with B0 = 0 against the full model: " << b0.Max() << " / " << b0.Median() << "\n";
      Stats iso;
      for (const auto& a : rs)
        if (a.spec.set == set && a.spec.transport == PelletTransport::Isobaric && a.converged)
          for (const auto& b : rs)
            if (b.converged && b.spec.transport == PelletTransport::Full && b.spec.set == a.spec.set &&
                b.spec.shape == a.spec.shape && b.spec.pore_nm == a.spec.pore_nm && b.spec.P_bar == a.spec.P_bar &&
                b.spec.composition == a.spec.composition && b.spec.phi == a.spec.phi)
              iso.Add(Rel(a.reactions[q].eta_ref, b.reactions[q].eta_ref));
      os << "Isobaric reference against the full model: " << iso.Max() << " / " << iso.Median() << "\n";
    }
  }
  return os.str();
}

TEST(PelletReferenceMap, Asymptotes) {
  for (const auto& r : EvaluateAll(AsymptotePoints(true))) CheckPoint(r);
}

TEST(PelletReferenceMap, FullGrid) {
  const auto rs = EvaluateAll(FullGrid());
  const std::filesystem::path dir = std::filesystem::current_path() / "Results" / "pellet_reference";
  std::filesystem::create_directories(dir);
  WriteCsv(rs, dir / "grid.csv");
  const std::string summary = Summary(rs);
  std::ofstream(dir / "summary.md") << summary;
  std::cout << summary;
  for (const auto& r : rs) CheckPoint(r);
}

}  // namespace
}  // namespace adsim
