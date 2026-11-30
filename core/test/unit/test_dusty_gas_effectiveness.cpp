/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The dusty-gas effectiveness factor (Reaction::DustyGasModulus) and the
// particle shapes of the Thiele and dusty-gas modes (ShapeEffectiveness):
//  - the shape functions against their closed forms for a first-order rate,
//    continuous across the branch switches, finite at very large moduli;
//  - closed forms of the flux-ratio reduction: equimolar with equal D_ij,
//    non-equimolar with equal D_ij, one component with Knudsen and viscous
//    flow;
//  - the trace limit against the Thiele mode with the Bosanquet diffusivity
//    (binary) and with Blanc's law (three components);
//  - the RK4 path: step-doubling error, smoothness in the surface state;
//  - the isobaric limit.

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/dusty_gas.h"
#include "adsim/math/constants.h"
#include "adsim/objects/reaction.h"

namespace adsim {
namespace {

using Shape = ParticleGeometry::Shape;
constexpr double R = constants::kIdealGasConstant;

const std::string BUT = "Butane", IBUT = "Isobutane", N2 = "Nitrogen", C2H4 = "Ethylene", CH4 = "Methane",
                  H2O = "Water", CO = "CarbonMonoxide", H2 = "Hydrogen", AR = "Argon";

// I1(x) / I0(x) from the power series in long double (an independent
// reference for the cylinder; std::cyl_bessel_i is not in every library).
double BesselRatio(double x) {
  long double q = 0.25L * x * x, t0 = 1.0L, t1 = 0.5L * x, s0 = 1.0L, s1 = 0.5L * x;
  for (int k = 1; k < 2000; ++k) {
    t0 *= q / (static_cast<long double>(k) * k);
    t1 *= q / (static_cast<long double>(k) * (k + 1));
    s0 += t0;
    s1 += t1;
    if (t0 < 1e-25L * s0 && t1 < 1e-25L * s1) break;
  }
  return static_cast<double>(s1 / s0);
}

// A first-order irreversible A -> products on the concentration basis,
// r = k C_A [mol/(kg s)].
Reaction FirstOrder(const std::map<std::string, double>& nu, const std::string& key, double k,
                    EffectivenessMode mode) {
  Reaction rx("R", 1);
  rx.nu_ = nu;
  rx.rate_ = CreateReactionRate(ReactionRateType::PowerLaw, rx.nu_);
  rx.basis_ = RateBasis::Concentration;
  rx.effectiveness_.mode_ = mode;
  rx.effectiveness_.key_component_ = key;
  dynamic_cast<PowerLawRate&>(*rx.rate_).pre_exp_factor_ = k;
  // First order in the key reactant only.
  for (const auto& [c, v] : nu)
    dynamic_cast<PowerLawRate&>(*rx.rate_).order_[c] = c == key ? 1.0 : 0.0;
  return rx;
}

// Pore transport over `components` with every D_ij from `D` (symmetric
// lookup) and the molar masses `M`.
struct Pores {
  std::vector<std::string> components;
  std::vector<double> D, M;
  PoreTransport t;
  Pores(std::vector<std::string> c, const std::map<std::pair<std::string, std::string>, double>& d,
        std::vector<double> m, double P)
      : components(std::move(c)), M(std::move(m)) {
    const size_t n = components.size();
    D.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j) {
        if (i == j) continue;
        auto it = d.find({components[i], components[j]});
        if (it == d.end()) it = d.find({components[j], components[i]});
        D[i * n + j] = it->second;
      }
    t.porosity_over_tortuosity = 0.1;
    t.pore_radius = 1e-8;
    t.viscosity = 2.5e-5;
    t.pressure = P;
    t.components = &components;
    t.D = D.data();
    t.molar_mass = M.data();
  }
  // Every pair the same D.
  static std::map<std::pair<std::string, std::string>, double> Equal(const std::vector<std::string>& c, double D) {
    std::map<std::pair<std::string, std::string>, double> out;
    for (size_t i = 0; i < c.size(); ++i)
      for (size_t j = i + 1; j < c.size(); ++j) out[{c[i], c[j]}] = D;
    return out;
  }
};

// ---- shapes ---------------------------------------------------------------------

TEST(DustyGasEffectiveness, ShapeFunctionsMatchTheFirstOrderClosedForms) {
  Reaction rx = FirstOrder({{BUT, -1.0}, {IBUT, 1.0}}, BUT, 2e-3, EffectivenessMode::Thiele);
  std::map<std::string, double> y{{N2, 0.8}, {BUT, 0.15}, {IBUT, 0.05}};
  ReactionState s;
  s.T = 500.0;
  s.P = 2e5;
  s.y = &y;
  const double k = 2e-3, rho = 1200.0, D = 1e-6;
  const double kv = rho * k;  // first-order rate constant per particle volume [1/s]
  for (double size : {1e-5, 1e-4, 1e-3, 5e-3, 2e-2, 0.2}) {
    // Slab of half-thickness l: eta = tanh(l sqrt(kv/D)) / (l sqrt(kv/D)).
    const double phi_slab = size * std::sqrt(kv / D);
    EXPECT_NEAR(rx.Effectiveness(s, ParticleGeometry{Shape::Slab, size}, rho, D), std::tanh(phi_slab) / phi_slab,
                1e-10)
        << size;
    // Infinite cylinder of radius R: eta = 2 I1(R m) / (R m I0(R m)), m = sqrt(kv/D).
    const double Rm = size * std::sqrt(kv / D);
    const double expected = Rm < 1e-6 ? 1.0 : 2.0 * BesselRatio(Rm) / Rm;
    EXPECT_NEAR(rx.Effectiveness(s, ParticleGeometry{Shape::Cylinder, 0.5 * size}, rho, D), expected, 1e-10)
        << size;
    // The sphere through both overloads gives the same doubles.
    EXPECT_EQ(rx.Effectiveness(s, ParticleGeometry{Shape::Sphere, size / 3.0}, rho, D),
              rx.Effectiveness(s, size, rho, D));
  }
}

TEST(DustyGasEffectiveness, ShapeFunctionsAreContinuousAndFinite) {
  for (Shape shape : {Shape::Sphere, Shape::Cylinder, Shape::Slab}) {
    SCOPED_TRACE(static_cast<int>(shape));
    // Limits.
    EXPECT_EQ(ShapeEffectiveness(shape, 0.0), 1.0);
    EXPECT_EQ(ShapeEffectiveness(shape, std::numeric_limits<double>::quiet_NaN()), 1.0);
    // Branch switches: the series near 0, the cylinder's series/asymptotic
    // switch at 2 phi = 30, the large-phi forms.
    for (double phi : {1e-3, 15.0, 20.0, 40.0 / 3.0}) {
      const double a = ShapeEffectiveness(shape, phi * (1.0 - 1e-12));
      const double b = ShapeEffectiveness(shape, phi * (1.0 + 1e-12));
      EXPECT_NEAR(a, b, 1e-11 * a) << phi;
    }
    // Monotone decreasing and -> 1/phi, finite where 2 phi > 700.
    double prev = 1.0;
    for (double phi = 0.01; phi < 2e3; phi *= 1.3) {
      const double eta = ShapeEffectiveness(shape, phi);
      ASSERT_TRUE(std::isfinite(eta)) << phi;
      EXPECT_LT(eta, prev) << phi;
      prev = eta;
    }
    for (double phi : {351.0, 400.0, 1e4, 1e8}) {
      const double eta = ShapeEffectiveness(shape, phi);
      ASSERT_TRUE(std::isfinite(eta));
      EXPECT_NEAR(eta * phi, 1.0, 1.0 / phi) << phi;
    }
  }
  // Small-phi limits: 1 - 0.6 phi^2, 1 - phi^2/2, 1 - phi^2/3.
  const double phi = 1e-2;
  EXPECT_NEAR(ShapeEffectiveness(Shape::Sphere, phi), 1.0 - 0.6 * phi * phi, 1e-7);
  EXPECT_NEAR(ShapeEffectiveness(Shape::Cylinder, phi), 1.0 - 0.5 * phi * phi, 1e-7);
  EXPECT_NEAR(ShapeEffectiveness(Shape::Slab, phi), 1.0 - phi * phi / 3.0, 1e-7);
  // The cylinder's two branches against the long-double series.
  for (double x : {29.0, 31.0, 60.0, 200.0}) {
    const double p = 0.5 * x;
    EXPECT_NEAR(ShapeEffectiveness(Shape::Cylinder, p), BesselRatio(x) / p, 1e-14) << x;
  }
}

// ---- closed forms -------------------------------------------------------------

TEST(DustyGasEffectiveness, EquimolarWithEqualDiffusivitiesIsTheThieleMode) {
  // A -> B with equal molar masses (no Knudsen imbalance, so no viscous
  // flux) and every D_ij equal: D_eff,A = (eps/tau) D.
  const double k = 2e-3, rho = 1200.0, D = 2e-5, P = 2e5, T = 500.0;
  std::map<std::string, double> y{{N2, 0.7}, {BUT, 0.2}, {IBUT, 0.1}};
  ReactionState s;
  s.T = T;
  s.P = P;
  s.y = &y;
  Pores pores({N2, BUT, IBUT}, Pores::Equal({N2, BUT, IBUT}, D), {0.028, 0.058, 0.058}, P);
  pores.t.pore_radius = 1e3;  // D_K >> D: no Knudsen resistance
  Reaction thiele = FirstOrder({{BUT, -1.0}, {IBUT, 1.0}}, BUT, k, EffectivenessMode::Thiele);
  Reaction dgm = FirstOrder({{BUT, -1.0}, {IBUT, 1.0}}, BUT, k, EffectivenessMode::DustyGas);
  for (bool viscous : {true, false}) {
    pores.t.viscous_flow = viscous;
    for (Shape shape : {Shape::Sphere, Shape::Cylinder, Shape::Slab}) {
      for (double L : {1e-5, 3e-4, 1e-3, 5e-3}) {
        const ParticleGeometry g{shape, L};
        const double eta_t = thiele.Effectiveness(s, g, rho, 0.1 * D);
        const auto path = dgm.DustyGasModulus(s, g, rho, pores.t);
        ASSERT_TRUE(path.ok);
        EXPECT_TRUE(path.ended);
        EXPECT_NEAR(path.eta, eta_t, 1e-9 * eta_t) << L;
        EXPECT_EQ(dgm.Effectiveness(s, g, rho, 0.0, &pores.t), path.eta);
      }
    }
  }
}

TEST(DustyGasEffectiveness, NonEquimolarWithEqualDiffusivities) {
  // A -> 2 B, sum alpha = 1 - 2 = -1: D_eff,A = D / (1 - y_A sum alpha)
  // = D / (1 + y_A) at constant pressure (isobaric, no Knudsen).
  const double k = 2e-3, rho = 1200.0, D = 2e-5, P = 1e5, T = 600.0;
  std::map<std::string, double> y{{N2, 0.5}, {BUT, 0.4}, {C2H4, 0.1}};
  ReactionState s;
  s.T = T;
  s.P = P;
  s.y = &y;
  Pores pores({N2, BUT, C2H4}, Pores::Equal({N2, BUT, C2H4}, D), {0.028, 0.058, 0.028}, P);
  pores.t.pore_radius = 1e3;
  pores.t.viscous_flow = false;
  const double f = pores.t.porosity_over_tortuosity;

  // The local diffusivity along the path.
  const std::array<double, 3> alpha{0.0, 1.0, -2.0};
  for (double yA : {0.0, 0.1, 0.4, 0.9}) {
    const std::array<double, 3> p{(1.0 - yA) * 0.5 * P, yA * P, (1.0 - yA) * 0.5 * P};
    std::array<double, 3> slope{};
    const double D_eff = DustyGasKeyDiffusivity(pores.t, p.data(), T, alpha.data(), 1, slope.data());
    EXPECT_NEAR(D_eff, f * D / (1.0 + yA), 1e-9 * D_eff) << yA;
    EXPECT_NEAR(slope[0] + slope[1] + slope[2], 0.0, 1e-9);  // isobaric
  }

  // The integral: integral_0^Cs D/(1 + C/Ct) rho k C dC = rho k D Ct^2 (x - ln(1 + x)), x = Cs/Ct.
  Reaction dgm = FirstOrder({{BUT, -1.0}, {C2H4, 2.0}}, BUT, k, EffectivenessMode::DustyGas);
  const double Ct = P / (R * T), Cs = 0.4 * Ct, x = Cs / Ct;
  const double integral = rho * k * f * D * Ct * Ct * (x - std::log1p(x));
  for (double L : {1e-4, 1e-3, 3e-3}) {
    const auto path = dgm.DustyGasModulus(s, ParticleGeometry{Shape::Sphere, L}, rho, pores.t);
    ASSERT_TRUE(path.ok && path.ended);
    EXPECT_NEAR(path.C_end, 0.0, 1e-9 * Cs);
    EXPECT_NEAR(path.integral, integral, 1e-7 * integral);
    const double phi = L * rho * k * Cs / std::sqrt(2.0 * integral);
    EXPECT_NEAR(path.phi, phi, 1e-7 * phi);
    EXPECT_NEAR(path.eta, ShapeEffectiveness(Shape::Sphere, phi), 1e-8);
  }
}

TEST(DustyGasEffectiveness, SingleComponentKnudsenAndViscousFlow) {
  // One gas: D_eff = D_K + B0 P / mu (effective values).
  std::vector<std::string> comps{CH4};
  const std::array<double, 1> M{0.016}, alpha{1.0};
  PoreTransport t;
  t.porosity_over_tortuosity = 0.12;
  t.pore_radius = 5e-8;
  t.viscosity = 1.2e-5;
  t.permeability = 3e-17;
  t.components = &comps;
  t.molar_mass = M.data();
  const double T = 450.0;
  for (double P : {1e4, 1e5, 2e6}) {
    t.pressure = P;
    const std::array<double, 1> p{P};
    const double DK = 0.12 * dusty_gas::KnudsenDiffusivity(5e-8, T, 0.016);
    EXPECT_NEAR(DustyGasKeyDiffusivity(t, p.data(), T, alpha.data(), 0), DK + 3e-17 * P / 1.2e-5, 1e-12 * DK) << P;
  }
  // The derived permeability (eps/tau) r^2 / 8.
  t.permeability = 0.0;
  const std::array<double, 1> p{1e5};
  const double DK = 0.12 * dusty_gas::KnudsenDiffusivity(5e-8, T, 0.016);
  EXPECT_NEAR(DustyGasKeyDiffusivity(t, p.data(), T, alpha.data(), 0), DK + 0.12 * 5e-8 * 5e-8 / 8.0 * 1e5 / 1.2e-5,
              1e-12 * DK);
  // Isobaric: one gas at uniform pressure has no flux (H_A = 0, the guard).
  t.viscous_flow = false;
  EXPECT_EQ(DustyGasKeyDiffusivity(t, p.data(), T, alpha.data(), 0), 0.0);
}

// ---- trace limit ------------------------------------------------------------------

TEST(DustyGasEffectiveness, TraceLimitIsTheThieleModeWithBosanquet) {
  // y_A -> 0 in a binary A + B with A -> 2 B: Wilke and Blanc agree on the
  // mixture diffusivity D_AB, and the dusty-gas D_eff,A tends to the
  // Bosanquet mean (eps/tau) / (1/D_K,A + 1/D_AB).
  const double k = 2e-3, rho = 1200.0, D_AB = 1.5e-5, P = 1e5, T = 600.0, yA = 1e-7;
  std::map<std::string, double> y{{BUT, yA}, {C2H4, 1.0 - yA}};
  ReactionState s;
  s.T = T;
  s.P = P;
  s.y = &y;
  Pores pores({BUT, C2H4}, {{{BUT, C2H4}, D_AB}}, {0.0581222, 0.0280532}, P);
  const double f = pores.t.porosity_over_tortuosity;
  const double DK = dusty_gas::KnudsenDiffusivity(pores.t.pore_radius, T, pores.M[0]);
  const double D_bos = f / (1.0 / DK + 1.0 / D_AB);
  Reaction thiele = FirstOrder({{BUT, -1.0}, {C2H4, 2.0}}, BUT, k, EffectivenessMode::Thiele);
  Reaction dgm = FirstOrder({{BUT, -1.0}, {C2H4, 2.0}}, BUT, k, EffectivenessMode::DustyGas);
  for (bool viscous : {true, false}) {
    pores.t.viscous_flow = viscous;
    for (double L : {1e-4, 1e-3, 5e-3}) {
      const ParticleGeometry g{Shape::Sphere, L};
      const double eta_t = thiele.Effectiveness(s, g, rho, D_bos);
      const double eta_d = dgm.Effectiveness(s, g, rho, 0.0, &pores.t);
      EXPECT_LT(eta_t, 0.99);
      EXPECT_NEAR(eta_d, eta_t, 1e-6 * eta_t) << L << " viscous " << viscous;
    }
  }

  // Three components: the mixture diffusivity of the trace is Blanc's law,
  // 1 / D_A,m = sum_j y_j / D_Aj (not the Wilke D_m of the Thiele mode's
  // cell, which floors the partner fractions).
  std::map<std::string, double> y3{{BUT, yA}, {C2H4, 0.6 - yA}, {AR, 0.4}};
  s.y = &y3;
  Pores p3({BUT, C2H4, AR}, {{{BUT, C2H4}, 1.5e-5}, {{BUT, AR}, 2.4e-5}, {{C2H4, AR}, 3e-5}},
           {0.0581222, 0.0280532, 0.039948}, P);
  const double D_blanc = 1.0 / ((0.6 - yA) / 1.5e-5 + 0.4 / 2.4e-5);
  const double D_eff = f / (1.0 / DK + 1.0 / D_blanc);
  for (double L : {1e-4, 1e-3, 5e-3}) {
    const ParticleGeometry g{Shape::Sphere, L};
    const double eta_t = thiele.Effectiveness(s, g, rho, D_eff);
    EXPECT_NEAR(dgm.Effectiveness(s, g, rho, 0.0, &p3.t), eta_t, 1e-6 * eta_t) << L;
  }
}

// ---- the path ---------------------------------------------------------------------

// Steam reforming CH4 + H2O -> CO + 3 H2 (power law, first order in each
// reactant) with unequal D_ij, full dusty-gas model.
struct Reforming {
  Reaction rx = FirstOrder({{CH4, -1.0}, {H2O, -1.0}, {CO, 1.0}, {H2, 3.0}}, CH4, 2e-3, EffectivenessMode::DustyGas);
  std::map<std::string, double> y{{CH4, 0.2}, {H2O, 0.6}, {CO, 0.05}, {H2, 0.15}};
  ReactionState s;
  Pores pores{{CH4, H2O, CO, H2},
              {{{CH4, H2O}, 3e-5}, {{CH4, CO}, 2e-5}, {{CH4, H2}, 7e-5}, {{H2O, CO}, 2.5e-5}, {{H2O, H2}, 8e-5},
               {{CO, H2}, 7e-5}},
              {0.016043, 0.018015, 0.02801, 0.002016},
              1e5};
  Reforming() {
    dynamic_cast<PowerLawRate&>(*rx.rate_).order_[H2O] = 1.0;
    s.T = 800.0;
    s.P = 1e5;
    s.y = &y;
  }
};

TEST(DustyGasEffectiveness, PathStepDoublingError) {
  Reforming f;
  for (bool viscous : {true, false}) {
    f.pores.t.viscous_flow = viscous;
    for (double L : {1e-4, 3e-4, 1e-3}) {
      const ParticleGeometry g{Shape::Sphere, L};
      const auto a = f.rx.DustyGasModulus(f.s, g, 1000.0, f.pores.t, 16);
      const auto b = f.rx.DustyGasModulus(f.s, g, 1000.0, f.pores.t, 32);
      ASSERT_TRUE(a.ok && b.ok && a.ended && b.ended);
      EXPECT_GT(a.phi, 0.1);
      EXPECT_LT(std::abs(a.integral - b.integral), 1e-3 * b.integral) << L;
      EXPECT_LT(std::abs(a.eta - b.eta), 1e-3 * b.eta) << L;
    }
  }
}

TEST(DustyGasEffectiveness, EtaIsSmoothInTheSurfaceState) {
  // Finite-difference derivatives of eta along a line of surface states
  // change smoothly (no jumps from the fixed steps or the end location).
  Reforming f;
  const ParticleGeometry g{Shape::Sphere, 3e-4};
  const int n = 41;
  const double dy = 1e-5;
  std::vector<double> eta(n);
  for (int i = 0; i < n; ++i) {
    f.y[CH4] = 0.2 + i * dy;
    f.y[H2O] = 0.6 - i * dy;
    eta[i] = f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &f.pores.t);
  }
  std::vector<double> d(n - 1);
  double d_max = 0.0;
  for (int i = 0; i + 1 < n; ++i) {
    d[i] = (eta[i + 1] - eta[i]) / dy;
    d_max = std::max(d_max, std::abs(d[i]));
  }
  ASSERT_GT(d_max, 0.0);
  for (int i = 0; i + 2 < n; ++i) EXPECT_LT(std::abs(d[i + 1] - d[i]), 1e-3 * d_max) << i;
}

TEST(DustyGasEffectiveness, IsobaricLimit) {
  Reforming f;
  // B0 < 0 (viscous_flow off): sum_i dp_i/dp_A = 0, the path keeps P.
  f.pores.t.viscous_flow = false;
  const std::array<double, 4> p{0.2e5, 0.6e5, 0.05e5, 0.15e5};
  const std::array<double, 4> alpha{1.0, 1.0, -1.0, -3.0};
  std::array<double, 4> slope{};
  ASSERT_GT(DustyGasKeyDiffusivity(f.pores.t, p.data(), 800.0, alpha.data(), 0, slope.data()), 0.0);
  EXPECT_NEAR(slope[0] + slope[1] + slope[2] + slope[3], 0.0, 1e-12);
  // The full form keeps a pressure gradient: sum slope = G / H_A != 0.
  f.pores.t.viscous_flow = true;
  ASSERT_GT(DustyGasKeyDiffusivity(f.pores.t, p.data(), 800.0, alpha.data(), 0, slope.data()), 0.0);
  EXPECT_GT(std::abs(slope[0] + slope[1] + slope[2] + slope[3]), 1e-3);

  const ParticleGeometry g{Shape::Sphere, 3e-4};
  f.pores.t.viscous_flow = false;
  const double eta_iso = f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &f.pores.t);
  f.pores.t.viscous_flow = true;
  const double eta_full = f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &f.pores.t);
  EXPECT_GT(std::abs(eta_full - eta_iso), 1e-4 * eta_iso);  // the viscous flux matters at B0 = r^2/8
  f.pores.t.permeability = 1e30;
  EXPECT_NEAR(f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &f.pores.t), eta_iso, 1e-9 * eta_iso);
}

TEST(DustyGasEffectiveness, GuardsAndEdgeCases) {
  Reforming f;
  const ParticleGeometry g{Shape::Sphere, 3e-4};
  // Without pores or a pore radius: eta = 1.
  EXPECT_EQ(f.rx.Effectiveness(f.s, g, 1000.0, 0.0, nullptr), 1.0);
  PoreTransport none = f.pores.t;
  none.pore_radius = 0.0;
  EXPECT_EQ(f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &none), 1.0);
  // A zero rate at the surface (no methane): eta = 1.
  f.y[CH4] = 0.0;
  EXPECT_EQ(f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &f.pores.t), 1.0);
  f.y[CH4] = 0.2;
  // The end concentration goes to the warm-start slot.
  double warm = std::numeric_limits<double>::quiet_NaN();
  const auto path = f.rx.DustyGasModulus(f.s, g, 1000.0, f.pores.t, 16, &warm);
  EXPECT_EQ(warm, path.C_end);
  // Constant mode is still the user value.
  f.rx.effectiveness_.mode_ = EffectivenessMode::Constant;
  f.rx.effectiveness_.effectiveness_ = 0.4;
  EXPECT_EQ(f.rx.Effectiveness(f.s, g, 1000.0, 0.0, &f.pores.t), 0.4);
}

TEST(DustyGasEffectiveness, ReversibleRateEndsAtEquilibrium) {
  // A <-> B (equal masses, equal D): the dusty-gas path ends at the
  // equilibrium concentration on the line, as the Thiele mode's root.
  Reaction rx("A to B", 1);
  rx.nu_ = {{BUT, -1.0}, {IBUT, 1.0}};
  rx.rate_ = CreateReactionRate(ReactionRateType::ReversiblePowerLaw, rx.nu_);
  rx.basis_ = RateBasis::Concentration;
  rx.effectiveness_.mode_ = EffectivenessMode::Thiele;
  rx.effectiveness_.key_component_ = BUT;
  auto& rev = dynamic_cast<ReversiblePowerLawRate&>(*rx.rate_);
  rev.pre_exp_factor_ = 2e-3;
  rev.equilibrium_pre_exp_factor_ = 0.5;
  std::map<std::string, double> y{{N2, 0.8}, {BUT, 0.15}, {IBUT, 0.05}};
  ReactionState s;
  s.T = 500.0;
  s.P = 2e5;
  s.y = &y;
  Pores pores({N2, BUT, IBUT}, Pores::Equal({N2, BUT, IBUT}, 2e-5), {0.028, 0.058, 0.058}, 2e5);
  pores.t.pore_radius = 1e3;
  const ParticleGeometry g{Shape::Sphere, 3e-4};
  double warm_t = std::numeric_limits<double>::quiet_NaN();
  const double eta_t = rx.Effectiveness(s, g, 1200.0, 0.1 * 2e-5, nullptr, &warm_t);
  rx.effectiveness_.mode_ = EffectivenessMode::DustyGas;
  const auto path = rx.DustyGasModulus(s, g, 1200.0, pores.t);
  ASSERT_TRUE(path.ok && path.ended);
  EXPECT_NEAR(path.C_end, warm_t, 1e-9 * warm_t);
  EXPECT_NEAR(path.eta, eta_t, 1e-9 * eta_t);
  // Backwards at the surface: A is the product, the same eta as Thiele.
  std::map<std::string, double> y_back{{N2, 0.8}, {BUT, 0.02}, {IBUT, 0.18}};
  s.y = &y_back;
  rx.effectiveness_.mode_ = EffectivenessMode::Thiele;
  const double eta_tb = rx.Effectiveness(s, g, 1200.0, 0.1 * 2e-5);
  rx.effectiveness_.mode_ = EffectivenessMode::DustyGas;
  EXPECT_NEAR(rx.Effectiveness(s, g, 1200.0, 0.0, &pores.t), eta_tb, 1e-9 * eta_tb);
}

}  // namespace
}  // namespace adsim
