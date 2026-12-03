/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/objects/reaction.h"

#include <algorithm>
#include <functional>
#include <cmath>
#include <set>
#include <sstream>
#include <limits>
#include <stdexcept>

#include <array>
#include <atomic>
#include <iostream>
#include "adsim/equations/dusty_gas.h"
#include "adsim/math/constants.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/reactor.h"

namespace adsim {

  const char* HeatOfReactionModeString(HeatOfReactionMode m) {
    return m == HeatOfReactionMode::Constant ? "constant" : "kirchhoff";
  }

  const char* EffectivenessModeString(EffectivenessMode m) {
    switch (m) {
      case EffectivenessMode::Thiele: return "thiele";
      case EffectivenessMode::DustyGas: return "dusty_gas";
      default: return "constant";
    }
  }

  const char* ExternalFilmString(ExternalFilm f) {
    return f == ExternalFilm::Correlation ? "correlation" : "none";
  }

  // ---- Reaction ----------------------------------------------------------------

  bool Reaction::ActiveIn(std::size_t step_id) const {
    if (step_scope_ == StepScope::All) return true;
    return std::find(steps_.begin(), steps_.end(), step_id) != steps_.end();
  }

  void Reaction::SetStoichiometry(const std::map<std::string, double>& nu) {
    nu_.clear();
    for (const auto& [c, v] : nu)
      if (v != 0.0) nu_[c] = v;
    if (rate_) rate_->SeedComponents(nu_);
  }

  void Reaction::SetRateType(ReactionRateType type) {
    auto next = CreateReactionRate(type, nu_);
    if (rate_) {
      // LHHW denominators and their adsorption terms are structural: carry
      // their counts over so their leaves exist in the new layout before the
      // values are copied.
      auto* old_lhhw = dynamic_cast<LhhwRate*>(rate_.get());
      auto* new_lhhw = dynamic_cast<LhhwRate*>(next.get());
      if (old_lhhw && new_lhhw) {
        new_lhhw->denominators_.resize(old_lhhw->denominators_.size());
        for (size_t k = 0; k < old_lhhw->denominators_.size(); ++k)
          new_lhhw->denominators_[k].adsorption_.resize(old_lhhw->denominators_[k].adsorption_.size());
        new_lhhw->reversible_ = old_lhhw->reversible_;
      }
      // Orders are per component: make sure the new rate has every order key
      // of the old one before copying.
      std::map<std::string, ExpressionParam>* old_orders = nullptr;
      std::map<std::string, ExpressionParam>* new_orders = nullptr;
      auto orders_of = [](IReactionRate* r) -> std::map<std::string, ExpressionParam>* {
        if (auto* p = dynamic_cast<PowerLawRate*>(r)) return &p->order_;
        if (auto* p = dynamic_cast<ReversiblePowerLawRate*>(r)) return &p->order_;
        if (auto* p = dynamic_cast<LhhwRate*>(r)) return &p->order_;
        return nullptr;
      };
      old_orders = orders_of(rate_.get());
      new_orders = orders_of(next.get());
      if (old_orders && new_orders)
        for (const auto& [c, n] : *old_orders) new_orders->try_emplace(c, 0.0);
      if (old_lhhw && new_lhhw)
        for (size_t k = 0; k < old_lhhw->denominators_.size(); ++k)
          for (size_t j = 0; j < old_lhhw->denominators_[k].adsorption_.size(); ++j)
            for (const auto& [c, e] : old_lhhw->denominators_[k].adsorption_[j].exponent_)
              new_lhhw->denominators_[k].adsorption_[j].exponent_.try_emplace(c, 0.0);

      auto old_fields = ReactionRateFields(rate_.get());
      for (auto& [leaf, param] : ReactionRateFields(next.get())) {
        for (auto& [old_leaf, old_param] : old_fields) {
          if (old_leaf != leaf) continue;
          *param = old_param->Get();
          param->SetExpr(old_param->GetExpr());
          break;
        }
      }
    }
    rate_ = std::move(next);
  }

  std::vector<std::string> Reaction::Components() const {
    std::set<std::string> out;
    for (const auto& [c, v] : nu_) out.insert(c);
    if (rate_) {
      for (auto& [leaf, param] : ReactionRateFields(rate_.get())) {
        (void)param;
        // Per-species leaves end in "[Species]".
        if (leaf.empty() || leaf.back() != ']') continue;
        const size_t open = leaf.rfind('[');
        if (open == std::string::npos) continue;
        const std::string head = leaf.substr(0, open);
        if (head.size() >= 5 && (head.compare(head.size() - 5, 5, "order") == 0 ||
                                 (head.size() >= 8 && head.compare(head.size() - 8, 8, "exponent") == 0)))
          out.insert(leaf.substr(open + 1, leaf.size() - open - 2));
      }
      if (const auto* e = dynamic_cast<const ExpressionRate*>(rate_.get())) {
        for (const auto& c : e->AdsorbedNames()) out.insert(AdsorbedKey(c));
        // Gas components the formula reads without a stoichiometric entry.
        for (const auto& c : e->GasNames()) out.insert(c);
      }
    }
    return {out.begin(), out.end()};
  }

  bool Reaction::UsesSpecies(const std::string& key) const {
    auto it = nu_.find(key);
    if (it != nu_.end() && it->second != 0.0) return true;
    return rate_ && rate_->UsesComponent(key);
  }

  bool Reaction::UsesComponent(const std::string& component) const {
    return UsesSpecies(component) || UsesSpecies(AdsorbedKey(component));
  }

  bool Reaction::RemoveComponent(const std::string& component) {
    if (UsesComponent(component)) return false;
    for (const std::string& key : {component, AdsorbedKey(component)}) {
      nu_.erase(key);
      if (rate_) rate_->RemoveComponent(key);
    }
    return true;
  }

  bool Reaction::IsActive(const std::vector<std::string>& components) const {
    for (const auto& key : Components()) {
      if (!UsesSpecies(key)) continue;
      const std::string c = SplitSpeciesKey(key).first;
      if (std::find(components.begin(), components.end(), c) == components.end()) return false;
    }
    return true;
  }

  bool Reaction::HasReactant() const {
    return std::any_of(nu_.begin(), nu_.end(), [](const auto& e) { return e.second < 0.0; });
  }

  bool Reaction::HasProduct() const {
    return std::any_of(nu_.begin(), nu_.end(), [](const auto& e) { return e.second > 0.0; });
  }

  bool Reaction::HasAdsorbedSpecies() const { return !AdsorbedComponents().empty(); }

  std::vector<std::string> Reaction::AdsorbedComponents() const {
    // The stoichiometry's adsorbed species and those a rate law's per-species
    // entries use. An expression's q_<C> / theta_<C> names do not count: they
    // read a species some reaction of the solid must have (ReactionChecks).
    std::set<std::string> out;
    for (const auto& [key, v] : nu_)
      if (IsAdsorbedKey(key)) out.insert(SplitSpeciesKey(key).first);
    if (rate_ && rate_->GetType() != ReactionRateType::Expression)
      for (const auto& key : Components())
        if (IsAdsorbedKey(key) && rate_->UsesComponent(key)) out.insert(SplitSpeciesKey(key).first);
    return {out.begin(), out.end()};
  }

  ElementBalance Reaction::CheckElements(double tolerance) const {
    ElementBalance out;
    std::map<std::string, double> sums;
    for (const auto& [key, v] : nu_) {
      const std::string c = SplitSpeciesKey(key).first;
      const auto* formula = Components::GetElementFormula(c);
      if (!formula) {
        if (std::find(out.unknown.begin(), out.unknown.end(), c) == out.unknown.end()) out.unknown.push_back(c);
        continue;
      }
      for (const auto& [element, atoms] : *formula) sums[element] += v * atoms;
    }
    if (!out.unknown.empty()) return out;
    out.checked = true;
    for (const auto& [element, sum] : sums)
      if (std::abs(sum) > tolerance) out.imbalance[element] = sum;
    return out;
  }

  double Reaction::IntrinsicRate(const ReactionState& state) {
    return rate_ ? rate_->Rate(state, basis_, nu_) : 0.0;
  }

  std::string Reaction::KeyReactant() const {
    auto it = nu_.find(effectiveness_.key_component_);
    if (it != nu_.end() && it->second < 0.0) return it->first;
    for (const auto& [c, v] : nu_)
      if (v < 0.0) return c;
    return {};
  }

  namespace {
    // 8-point Gauss-Legendre nodes and weights on [-1, 1].
    constexpr double kGaussNodes[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
                                       -0.1834346424956498, 0.1834346424956498,  0.5255324099163290,
                                       0.7966664774136267,  0.9602898564975363};
    constexpr double kGaussWeights[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
                                         0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
                                         0.2223810344533745, 0.1012285362903763};

    // eta of a sphere from its generalised modulus phi:
    // (1/phi) (1/tanh(3 phi) - 1/(3 phi)), with its series near 0.
    double SphereEffectiveness(double phi) {
      if (!(phi > 0.0)) return 1.0;
      if (phi < 1e-3) return 1.0 - 0.6 * phi * phi;
      const double x = 3.0 * phi;
      if (x > 40.0) return (1.0 - 1.0 / x) / phi;  // coth(x) = 1 to double precision
      return (1.0 / std::tanh(x) - 1.0 / x) / phi;
    }
  }  // namespace

  double Reaction::ThieleEffectiveness(const ReactionState& surface, const ParticleGeometry& geometry,
                                       double particle_density, double effective_diffusivity, double* warm_start) {
    const std::string key = KeyReactant();
    if (key.empty() || !rate_ || !surface.y) return 1.0;
    if (!(geometry.length > 0.0) || !(particle_density > 0.0) || !(effective_diffusivity > 0.0)) return 1.0;
    const double nu_A = nu_.at(key);
    const double T = std::max(surface.T, constants::kMinDenomTemperature);
    const double C_total = surface.eos && surface.eos->liquid ? surface.eos->liquid_eos.Concentration(surface.P, T)
                                                              : surface.P / (constants::kIdealGasConstant * T);
    if (!(C_total > 0.0) || !std::isfinite(C_total)) return 1.0;

    // The gas inside the particle: the surface composition, with the
    // stoichiometry's components moving with A.
    std::map<std::string, double> y_line = *surface.y;
    struct Line { double* y; double C_s; double ratio; };
    std::vector<Line> line;
    line.reserve(nu_.size());
    double C_A_s = 0.0;
    for (const auto& [c, v] : nu_) {
      auto it = y_line.find(c);
      const double y_s = it == y_line.end() ? 0.0 : it->second;
      const double C_s = std::max(y_s, 0.0) * C_total;
      line.push_back({&y_line[c], C_s, v / nu_A});
      if (c == key) C_A_s = C_s;
    }
    ReactionState state = surface;
    state.y = &y_line;
    auto rate_at = [&](double C_A) {
      for (const auto& l : line) *l.y = std::max(l.C_s + l.ratio * (C_A - C_A_s), 0.0) / C_total;
      return rate_->Rate(state, basis_, nu_);
    };

    const double r_s = rate_at(C_A_s);
    if (!(r_s != 0.0) || !std::isfinite(r_s)) return 1.0;
    const double dir = r_s > 0.0 ? 1.0 : -1.0;

    // Where every concentration on the line is >= 0.
    double lo = 0.0, hi = std::numeric_limits<double>::infinity();
    for (const auto& l : line) {
      if (l.ratio > 0.0) lo = std::max(lo, C_A_s - l.C_s / l.ratio);
      else if (l.ratio < 0.0) hi = std::min(hi, C_A_s - l.C_s / l.ratio);
    }
    // a: the surface side (rate of the surface's sign); b: the far bound.
    double a = C_A_s;
    double b = dir > 0.0 ? lo : hi;
    if (!std::isfinite(b)) return 1.0;
    double fa = r_s;
    double fb = rate_at(b);
    double C_eq = b;
    if (fb * dir < 0.0) {
      // The rate changes sign on [b, a]: the equilibrium concentration,
      // warm-started from the previous root of this cell when it lies inside.
      if (warm_start && std::isfinite(*warm_start) && (*warm_start - a) * (*warm_start - b) < 0.0) {
        const double fw = rate_at(*warm_start);
        if (fw * dir > 0.0) { a = *warm_start; fa = fw; }
        else if (fw * dir < 0.0) { b = *warm_start; fb = fw; }
        else { a = b = *warm_start; }
      }
      // Illinois regula falsi.
      int side = 0;
      const double tol = 1e-13 * std::max(std::abs(C_A_s), std::abs(b)) + 1e-300;
      for (int it = 0; it < 100 && std::abs(a - b) > tol; ++it) {
        const double c = (a * fb - b * fa) / (fb - fa);
        if (!std::isfinite(c)) break;
        const double fc = rate_at(c);
        if (fc == 0.0) { a = b = c; break; }
        if (fc * dir > 0.0) {
          a = c; fa = fc;
          if (side == 1) fb *= 0.5;
          side = 1;
        } else {
          b = c; fb = fc;
          if (side == -1) fa *= 0.5;
          side = -1;
        }
      }
      C_eq = 0.5 * (a + b);
      if (warm_start) *warm_start = C_eq;
    }

    // integral_{C_eq}^{C_A,s} R_A dC (> 0 either way round).
    const double scale = std::abs(nu_A) * particle_density;
    const double half = 0.5 * (C_A_s - C_eq);
    const double mid = 0.5 * (C_A_s + C_eq);
    double integral = 0.0;
    for (int k = 0; k < 8; ++k) integral += kGaussWeights[k] * rate_at(mid + half * kGaussNodes[k]);
    integral *= half * scale;
    if (!(integral > 0.0) || !std::isfinite(integral)) return 1.0;
    const double phi = geometry.length * scale * std::abs(r_s) / std::sqrt(2.0 * effective_diffusivity * integral);
    return ShapeEffectiveness(geometry.shape, phi);
  }

  double Reaction::FilmLimitedRate(const ReactionState& bulk, double film_conductance, double bulk_density,
                                   const std::function<double(const ReactionState&)>& eta, double* warm_start) {
    const std::string key = KeyReactant();
    auto no_film = [&]() { return eta(bulk) * IntrinsicRate(bulk); };
    if (key.empty() || !rate_ || !bulk.y) return no_film();
    if (!(film_conductance > 0.0) || !std::isfinite(film_conductance) || !(bulk_density > 0.0)) return no_film();
    const double nu_A = nu_.at(key);
    const double T = std::max(bulk.T, constants::kMinDenomTemperature);
    const double C_total = bulk.P / (constants::kIdealGasConstant * T);
    if (!(C_total > 0.0) || !std::isfinite(C_total)) return no_film();

    // The surface gas: the bulk composition, with the stoichiometry's gas
    // components moving with A.
    std::map<std::string, double> y_line = *bulk.y;
    struct Line { double* y; double C_b; double ratio; };
    std::vector<Line> line;
    line.reserve(nu_.size());
    double C_A_b = 0.0;
    for (const auto& [c, v] : nu_) {
      if (IsAdsorbedKey(c)) continue;
      auto it = y_line.find(c);
      const double y_b = it == y_line.end() ? 0.0 : it->second;
      const double C_b = std::max(y_b, 0.0) * C_total;
      line.push_back({&y_line[c], C_b, v / nu_A});
      if (c == key) C_A_b = C_b;
    }
    ReactionState state = bulk;
    state.y = &y_line;
    // The observed rate per kg at surface concentration C_A of A.
    auto rate_at = [&](double C_A) {
      for (const auto& l : line) *l.y = std::max(l.C_b + l.ratio * (C_A - C_A_b), 0.0) / C_total;
      const double e = eta(state);
      return e * rate_->Rate(state, basis_, nu_);
    };
    // Film supply minus consumption of A per bed volume: 0 at the surface.
    const double sink = nu_A * bulk_density;  // < 0
    auto f = [&](double C_A, double R) { return film_conductance * (C_A_b - C_A) + sink * R; };
    // The rate that the film carries at surface concentration C_A.
    auto film_rate = [&](double C_A) { return film_conductance * (C_A_b - C_A) / -sink; };

    const double R_b = rate_at(C_A_b);
    if (!(R_b != 0.0) || !std::isfinite(R_b)) return R_b;
    const double f_b = f(C_A_b, R_b);

    // Where every concentration on the line is >= 0.
    double lo = 0.0, hi = std::numeric_limits<double>::infinity();
    for (const auto& l : line) {
      if (l.ratio > 0.0) lo = std::max(lo, C_A_b - l.C_b / l.ratio);
      else if (l.ratio < 0.0) hi = std::min(hi, C_A_b - l.C_b / l.ratio);
    }
    // The far end of the bracket: the surface concentration if the rate kept
    // its bulk value (f there is sink (R(C*) - R_b), of the other sign for a
    // rate that falls towards equilibrium), else the end of the line.
    double a = C_A_b, fa = f_b;
    double b = std::clamp(C_A_b - sink * R_b / film_conductance, lo, hi);
    double Rb_far = rate_at(b);
    double fb = f(b, Rb_far);
    if (fb * fa > 0.0) {
      const double end = R_b > 0.0 ? lo : hi;
      if (!std::isfinite(end)) return R_b;
      b = end;
      Rb_far = rate_at(b);
      fb = f(b, Rb_far);
      // The film cannot carry the rate even with A used up at the surface.
      if (fb * fa > 0.0) return film_rate(b);
    }
    if (fb == 0.0) return Rb_far;

    // Warm start: the last C_A,s / C_A,b of this cell, when inside.
    if (warm_start && std::isfinite(*warm_start) && C_A_b > 0.0) {
      const double w = *warm_start * C_A_b;
      if ((w - a) * (w - b) < 0.0) {
        const double fw = f(w, rate_at(w));
        if (fw == 0.0) { *warm_start = w / C_A_b; return film_rate(w); }
        if (fw * fa > 0.0) { a = w; fa = fw; } else { b = w; fb = fw; }
      }
    }
    // Illinois regula falsi.
    int side = 0;
    const double tol = 1e-13 * std::max(std::abs(C_A_b), std::abs(b)) + 1e-300;
    double C_s = 0.5 * (a + b);
    for (int it = 0; it < 100 && std::abs(a - b) > tol; ++it) {
      const double c = (a * fb - b * fa) / (fb - fa);
      if (!std::isfinite(c)) break;
      const double fc = f(c, rate_at(c));
      if (fc == 0.0) { a = b = c; break; }
      if (fc * fa > 0.0) {
        a = c; fa = fc;
        if (side == 1) fb *= 0.5;
        side = 1;
      } else {
        b = c; fb = fc;
        if (side == -1) fa *= 0.5;
        side = -1;
      }
    }
    C_s = 0.5 * (a + b);
    if (warm_start && C_A_b > 0.0) *warm_start = C_s / C_A_b;
    // The better-conditioned form of the same rate: the rate at the surface
    // while the film draws A down by less than half (the film flux would
    // lose digits to the difference C_A,b - C_A,s), the film flux beyond
    // (the rate would lose them as C_A,s -> 0).
    if (std::abs(C_A_b - C_s) < std::abs(C_s)) return rate_at(C_s);
    return film_rate(C_s);
  }

  namespace {
    // eta of an infinite cylinder: I1(2 phi) / (phi I0(2 phi)). The modified
    // Bessel functions are summed here (std::cyl_bessel_i is not in every
    // standard library): their power series (all terms positive) up to
    // x = 2 phi = 30, and above it the ratio of their asymptotic series
    // I_nu(x) ~ e^x / sqrt(2 pi x) sum_k (-1)^k a_k(nu) / x^k, whose common
    // factor e^x cancels, so nothing overflows at any phi.
    double CylinderEffectiveness(double phi) {
      if (!(phi > 0.0)) return 1.0;
      if (phi < 1e-3) return 1.0 - 0.5 * phi * phi + phi * phi * phi * phi / 3.0;
      const double x = 2.0 * phi;
      double ratio;  // I1(x) / I0(x)
      if (x <= 30.0) {
        const double q = 0.25 * x * x;
        double t0 = 1.0, t1 = 0.5 * x, s0 = 1.0, s1 = 0.5 * x;
        for (int k = 1; k < 200; ++k) {
          t0 *= q / (static_cast<double>(k) * k);
          t1 *= q / (static_cast<double>(k) * (k + 1));
          s0 += t0;
          s1 += t1;
          if (t0 < 1e-17 * s0 && t1 < 1e-17 * s1) break;
        }
        ratio = s1 / s0;
      } else {
        // a_k(nu) = prod_{j=1..k} (4 nu^2 - (2j - 1)^2) / (k! 8^k).
        double a0 = 1.0, a1 = 1.0, s0 = 1.0, s1 = 1.0, xk = 1.0;
        for (int k = 1; k <= 20; ++k) {
          const double odd = (2.0 * k - 1.0) * (2.0 * k - 1.0);
          a0 *= (0.0 - odd) / (8.0 * k);
          a1 *= (4.0 - odd) / (8.0 * k);
          xk *= -x;
          s0 += a0 / xk;
          s1 += a1 / xk;
        }
        ratio = s1 / s0;
      }
      return ratio / phi;
    }

    // eta of a slab: tanh(phi) / phi, with its series near 0.
    double SlabEffectiveness(double phi) {
      if (!(phi > 0.0)) return 1.0;
      if (phi < 1e-3) return 1.0 - phi * phi / 3.0 + 2.0 * phi * phi * phi * phi / 15.0;
      if (phi > 20.0) return 1.0 / phi;  // tanh = 1 to double precision
      return std::tanh(phi) / phi;
    }
  }  // namespace

  double ShapeEffectiveness(ParticleGeometry::Shape shape, double phi) {
    switch (shape) {
      case ParticleGeometry::Shape::Cylinder: return CylinderEffectiveness(phi);
      case ParticleGeometry::Shape::Slab: return SlabEffectiveness(phi);
      default: return SphereEffectiveness(phi);
    }
  }

  double Reaction::Effectiveness(const ReactionState& surface, double particle_radius, double particle_density,
                                 double effective_diffusivity, double* warm_start) {
    // L = R / 3 as the sphere formula wrote it, so the doubles are the same.
    return Effectiveness(surface, ParticleGeometry{ParticleGeometry::Shape::Sphere, particle_radius / 3.0},
                         particle_density, effective_diffusivity, nullptr, warm_start);
  }

  double Reaction::Effectiveness(const ReactionState& surface, const ParticleGeometry& geometry,
                                 double particle_density, double effective_diffusivity, const PoreTransport* pores,
                                 double* warm_start) {
    switch (effectiveness_.mode_) {
      case EffectivenessMode::Thiele:
        return ThieleEffectiveness(surface, geometry, particle_density, effective_diffusivity, warm_start);
      case EffectivenessMode::DustyGas:
        if (!pores) return 1.0;
        return DustyGasModulus(surface, geometry, particle_density, *pores, 16, warm_start).eta;
      default:
        return effectiveness_.effectiveness_.Get();
    }
  }

  namespace {
    constexpr int kMaxGas = dusty_gas::detail::kMaxComponents;

    // The effective transport of one particle state at a fixed temperature:
    // Knudsen diffusivities and B0 once, D_ij scaled with the local pressure.
    class DustyGasEvaluator {
    public:
      DustyGasEvaluator(const PoreTransport& pores, double T) : pores_(pores), T_(T) {
        if (!pores.components) return;
        n_ = static_cast<int>(pores.components->size());
        if (n_ < 1 || n_ > kMaxGas || !pores.molar_mass || (n_ > 1 && !pores.D)) return;
        f_ = pores.porosity_over_tortuosity;
        const double r = pores.pore_radius;
        if (!(f_ > 0.0) || !std::isfinite(f_) || !(r > 0.0) || !std::isfinite(r) || !(T > 0.0)) return;
        for (int i = 0; i < n_; ++i) {
          if (!(pores.molar_mass[i] > 0.0)) return;
          DK_[i] = f_ * dusty_gas::KnudsenDiffusivity(r, T, pores.molar_mass[i]);
        }
        if (pores.viscous_flow) {
          B0_ = pores.permeability > 0.0 ? pores.permeability : f_ * r * r / 8.0;
          if (!std::isfinite(B0_)) return;
        } else {
          B0_ = -1.0;  // the kernel's isobaric limit
        }
        ok_ = true;
      }

      bool Ok() const { return ok_; }
      int Size() const { return n_; }

      // D_eff,A = 1 / H_A and dp_i/dp_A; NaN when refused, 0 when H_A <= 0.
      double Evaluate(const double* p, const double* alpha, int key, double* slope) const {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        if (!ok_) return nan;
        double P = 0.0;
        for (int i = 0; i < n_; ++i) P += std::max(p[i], 0.0);
        if (!(P > 0.0) || !std::isfinite(P)) return nan;
        std::array<double, kMaxGas> y{}, H{};
        std::array<double, kMaxGas * kMaxGas> D{};
        for (int i = 0; i < n_; ++i) y[i] = std::max(p[i], 0.0) / P;
        const double scale = pores_.pressure > 0.0 ? f_ * pores_.pressure / P : f_;
        for (int i = 0; i < n_; ++i)
          for (int j = 0; j < n_; ++j)
            if (i != j) D[i * n_ + j] = scale * pores_.D[i * n_ + j];
        dusty_gas::Mixture m{n_, y.data(), P, T_, pores_.viscosity, D.data(), DK_.data(), B0_};
        double G = 0.0;
        try {
          dusty_gas::FluxRatioCoefficients(m, alpha, H.data(), &G);
        } catch (const std::invalid_argument&) {
          return nan;
        }
        const double HA = H[key];
        if (std::isnan(HA)) return nan;
        if (!(HA > 0.0)) return 0.0;
        if (slope)
          for (int i = 0; i < n_; ++i) slope[i] = H[i] / HA;
        return 1.0 / HA;
      }

    private:
      const PoreTransport& pores_;
      double T_ = 0.0;
      int n_ = 0;
      double f_ = 0.0;
      double B0_ = -1.0;
      std::array<double, kMaxGas> DK_{};
      bool ok_ = false;
    };

    // One warning per process for the H_A <= 0 guard (not reachable for a
    // physical state: H_A = 1 / D_eff,A).
    void WarnDustyGasGuardOnce(const std::string& reaction) {
      static std::atomic<bool> warned{false};
      if (!warned.exchange(true))
        std::cerr << "Warning: the dusty-gas effectiveness of reaction '" << reaction
                  << "' met a state with H_A <= 0 (or a state the dusty-gas kernel refuses); eta = 1 there."
                     " Reported once.\n";
    }

    // Cubic Hermite basis on [0, 1]: value at s from end values y0, y1 and
    // end slopes m0, m1 (per unit s).
    double Hermite(double s, double y0, double y1, double m0, double m1) {
      const double s2 = s * s, s3 = s2 * s;
      return (2.0 * s3 - 3.0 * s2 + 1.0) * y0 + (s3 - 2.0 * s2 + s) * m0 + (-2.0 * s3 + 3.0 * s2) * y1 +
             (s3 - s2) * m1;
    }

    // The root in (0, 1] of g with g(0) > 0 >= g(1): Illinois regula falsi
    // (a secant that keeps the bracket).
    template <class G>
    double FindEnd(G&& g, double g0, double g1) {
      if (g1 == 0.0) return 1.0;
      double a = 0.0, b = 1.0, fa = g0, fb = g1;
      int side = 0;
      for (int it = 0; it < 100 && b - a > 1e-14; ++it) {
        const double c = (a * fb - b * fa) / (fb - fa);
        if (!std::isfinite(c)) break;
        const double fc = g(c);
        if (fc == 0.0) return c;
        if (fc > 0.0) {
          a = c; fa = fc;
          if (side == 1) fb *= 0.5;
          side = 1;
        } else {
          b = c; fb = fc;
          if (side == -1) fa *= 0.5;
          side = -1;
        }
      }
      return 0.5 * (a + b);
    }
  }  // namespace

  double DustyGasKeyDiffusivity(const PoreTransport& pores, const double* p, double T, const double* alpha,
                                int key, double* slope) {
    DustyGasEvaluator ev(pores, T);
    if (!ev.Ok() || key < 0 || key >= ev.Size()) return std::numeric_limits<double>::quiet_NaN();
    return ev.Evaluate(p, alpha, key, slope);
  }

  DustyGasPath Reaction::DustyGasModulus(const ReactionState& surface, const ParticleGeometry& geometry,
                                         double particle_density, const PoreTransport& pores, int steps,
                                         double* warm_start) {
    DustyGasPath out;
    const std::string key = KeyReactant();
    if (key.empty() || !rate_ || !surface.y || !pores.components) return out;
    if (!(geometry.length > 0.0) || !(particle_density > 0.0) || steps < 1) return out;
    const auto& comps = *pores.components;
    const int n = static_cast<int>(comps.size());
    if (n < 1 || n > kMaxGas) return out;
    auto index_of = [&](const std::string& c) {
      const auto it = std::find(comps.begin(), comps.end(), c);
      return it == comps.end() ? -1 : static_cast<int>(it - comps.begin());
    };
    const int kA = index_of(key);
    if (kA < 0) return out;
    const double nu_A = nu_.at(key);
    // alpha_j = nu_j / nu_A: the flux of j per flux of A in a steady particle.
    std::array<double, kMaxGas> alpha{};
    for (const auto& [c, v] : nu_) {
      const int i = index_of(c);
      if (i < 0) return out;  // an adsorbed species or a component outside the table
      alpha[i] = v / nu_A;
    }
    const double T = std::max(surface.T, constants::kMinDenomTemperature);
    const double RT = constants::kIdealGasConstant * T;
    const DustyGasEvaluator ev(pores, T);
    if (!ev.Ok()) return out;

    // The rate at partial pressures p: y_i = p_i / P with P = sum p_i.
    std::map<std::string, double> y_path = *surface.y;
    std::array<double*, kMaxGas> slot{};
    for (int i = 0; i < n; ++i) slot[i] = &y_path[comps[i]];
    ReactionState state = surface;
    state.y = &y_path;
    auto rate_at = [&](const double* p) {
      double P = 0.0;
      for (int i = 0; i < n; ++i) P += std::max(p[i], 0.0);
      if (!(P > 0.0)) return 0.0;
      for (int i = 0; i < n; ++i) *slot[i] = std::max(p[i], 0.0) / P;
      state.P = P;
      return rate_->Rate(state, basis_, nu_);
    };

    // The state: p_0 .. p_{n-1}, then the integral I. The march variable is
    // t = |p_A - p_A,s| [Pa].
    using X = std::array<double, kMaxGas + 1>;
    const int nI = n;  // index of I
    X x0{};
    for (int i = 0; i < n; ++i) {
      const auto it = surface.y->find(comps[i]);
      x0[i] = it == surface.y->end() ? 0.0 : std::max(it->second, 0.0) * surface.P;
    }
    const double r_s = rate_at(x0.data());
    out.ok = true;
    if (!(r_s != 0.0) || !std::isfinite(r_s)) return out;
    const double dir = r_s > 0.0 ? 1.0 : -1.0;
    const double sgn = -dir;  // dp_A / dt

    // The march's step: the stoichiometric line's range of p_A, split in `steps`.
    const double pA_s = x0[kA];
    double lo = 0.0, hi = std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
      if (alpha[i] > 0.0) lo = std::max(lo, pA_s - x0[i] / alpha[i]);
      else if (alpha[i] < 0.0) hi = std::min(hi, pA_s - x0[i] / alpha[i]);
    }
    const double far = dir > 0.0 ? lo : hi;
    if (!std::isfinite(far)) return out;
    const double h = std::abs(far - pA_s) / steps;
    if (!(h > 0.0) || !std::isfinite(h)) return out;

    std::array<double, kMaxGas> slope{};
    // dX/dt and the rate; false on the guard.
    auto deriv = [&](const X& x, X& dx, double& r) {
      const double D_eff = ev.Evaluate(x.data(), alpha.data(), kA, slope.data());
      if (!(D_eff > 0.0) || !std::isfinite(D_eff)) return false;
      r = rate_at(x.data());
      for (int i = 0; i < n; ++i) dx[i] = sgn * slope[i];
      dx[nI] = D_eff * r * dir / RT;
      return true;
    };
    auto guard = [&] {
      WarnDustyGasGuardOnce(name_);
      out.ok = false;
      out.guard = true;
      out.eta = 1.0;
      return out;
    };

    X d0{}, k2{}, k3{}, k4{}, d1{}, xs{}, x1{};
    double r0 = 0.0, r1 = 0.0, rk = 0.0;
    if (!deriv(x0, d0, r0)) return guard();
    double integral = 0.0, pA_end = pA_s;
    bool ended = false;
    for (int k = 0; k < 2 * steps && !ended; ++k) {
      for (int i = 0; i <= nI; ++i) xs[i] = x0[i] + 0.5 * h * d0[i];
      if (!deriv(xs, k2, rk)) return guard();
      for (int i = 0; i <= nI; ++i) xs[i] = x0[i] + 0.5 * h * k2[i];
      if (!deriv(xs, k3, rk)) return guard();
      for (int i = 0; i <= nI; ++i) xs[i] = x0[i] + h * k3[i];
      if (!deriv(xs, k4, rk)) return guard();
      for (int i = 0; i <= nI; ++i) x1[i] = x0[i] + h / 6.0 * (d0[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
      if (!deriv(x1, d1, r1)) return guard();
      ++out.steps;

      // End events inside the step, on its cubic Hermite interpolant.
      double s_end = 2.0;
      for (int i = 0; i < n; ++i) {
        if (!(x0[i] > 0.0) || x1[i] > 0.0) continue;  // a component running out
        const double m0 = h * d0[i], m1 = h * d1[i];
        const double s = FindEnd([&](double s) { return Hermite(s, x0[i], x1[i], m0, m1); }, x0[i], x1[i]);
        s_end = std::min(s_end, s);
      }
      if (!(dir * r1 > 0.0)) {  // the rate changes sign (equilibrium)
        X xh{};
        const double s = FindEnd(
            [&](double s) {
              for (int i = 0; i < n; ++i) xh[i] = Hermite(s, x0[i], x1[i], h * d0[i], h * d1[i]);
              return dir * rate_at(xh.data());
            },
            dir * r0, dir * r1);
        s_end = std::min(s_end, s);
      }
      if (s_end <= 1.0) {
        // The last step again, truncated at the end: the integral with RK4
        // accuracy over [0, s_end h] (the Hermite interpolant of a step that
        // overshoots the equilibrium is too coarse near it).
        const double hs = s_end * h;
        for (int i = 0; i <= nI; ++i) xs[i] = x0[i] + 0.5 * hs * d0[i];
        if (!deriv(xs, k2, rk)) return guard();
        for (int i = 0; i <= nI; ++i) xs[i] = x0[i] + 0.5 * hs * k2[i];
        if (!deriv(xs, k3, rk)) return guard();
        for (int i = 0; i <= nI; ++i) xs[i] = x0[i] + hs * k3[i];
        if (!deriv(xs, k4, rk)) return guard();
        integral = x0[nI] + hs / 6.0 * (d0[nI] + 2.0 * k2[nI] + 2.0 * k3[nI] + k4[nI]);
        pA_end = x0[kA] + sgn * hs;
        ended = true;
      } else {
        x0 = x1;
        d0 = d1;
        r0 = r1;
        integral = x0[nI];
        pA_end = x0[kA];
      }
    }
    out.ended = ended;
    out.C_end = pA_end / RT;
    if (warm_start) *warm_start = out.C_end;
    const double scale = std::abs(nu_A) * particle_density;
    out.integral = integral * scale;
    if (!(integral > 0.0) || !std::isfinite(integral)) return out;
    out.phi = geometry.length * scale * std::abs(r_s) / std::sqrt(2.0 * scale * integral);
    out.eta = ShapeEffectiveness(geometry.shape, out.phi);
    return out;
  }

  bool Reaction::RateReadsLoading() const {
    if (const auto* e = dynamic_cast<const ExpressionRate*>(rate_.get()))
      return e->UsesFreeCoverage() || !e->AdsorbedNames().empty();
    return false;
  }

  double Reaction::DeltaHeatCapacity(const std::map<std::string, double>& molar_cp,
                                     const std::map<std::string, double>& adsorbed_cp) const {
    double dcp = 0.0;
    for (const auto& [key, v] : nu_) {
      const auto [c, phase] = SplitSpeciesKey(key);
      const auto& table = phase == Phase::Adsorbed ? adsorbed_cp : molar_cp;
      auto it = table.find(c);
      if (it != table.end()) dcp += v * it->second;
    }
    return dcp;
  }

  double Reaction::HeatOfReaction(double T, const std::map<std::string, double>& molar_cp,
                                  const std::map<std::string, double>& adsorbed_cp) const {
    const double h_ref = heat_of_reaction_.Get();
    if (heat_mode_ == HeatOfReactionMode::Constant) return h_ref;
    return h_ref + DeltaHeatCapacity(molar_cp, adsorbed_cp) * (T - heat_reference_temperature_.Get());
  }

  double Reaction::HeatOfReaction(double T, const Fluid& fluid) const {
    const double h_ref = heat_of_reaction_.Get();
    if (heat_mode_ == HeatOfReactionMode::Constant) return h_ref;
    // Kirchhoff with the fluid heat capacities of the energy balance (on a
    // liquid, the solvent's for every component):
    // dH_r(T) = dH_ref + sum_i nu_i integral_{T_ref}^{T} Cp_i dT, exact for the
    // ideal-gas polynomials (Fluid::MolarEnthalpyChange) and dCp (T - T_ref)
    // for held values. An adsorbed species takes its adsorbed-phase heat
    // capacity: the gas polynomial (GAS_PHASE) or the constant Cpa.
    const double T_ref = heat_reference_temperature_.Get();
    double dh = h_ref;
    for (const auto& [key, v] : nu_) {
      const auto [c, phase] = SplitSpeciesKey(key);
      if (phase == Phase::Adsorbed) {
        if (fluid.AdsorbedPhaseHeatCapacityPolynomial(c)) {
          if (fluid.heat_capacity_.count(c) && fluid.molar_mass_.count(c)) dh += v * fluid.MolarEnthalpyChange(c, T_ref, T);
        } else if (fluid.adsorbed_heat_capacity_.count(c)) {
          dh += v * fluid.AdsorbedPhaseHeatCapacity(c, T) * (T - T_ref);
        }
        continue;
      }
      if (fluid.heat_capacity_.count(c) && fluid.molar_mass_.count(c)) dh += v * fluid.FluidMolarEnthalpyChange(c, T_ref, T);
    }
    return dh;
  }

  void Reaction::EvaluateExpressions(const EvalContext& ctx, const std::vector<std::string>& adsorbed) {
    heat_of_reaction_.Evaluate(ctx);
    heat_reference_temperature_.Evaluate(ctx);
    effectiveness_.EvaluateExpressions(ctx);
    if (!rate_) return;
    if (rate_->GetType() == ReactionRateType::Expression && !ctx.audit) {
      // Outside a run there is no gas state: bind the per-component names of
      // the stoichiometry, and the gas names the formula uses (a run binds
      // every component of the gas, so a rate may read one that takes no part
      // in the reaction), to an equimolar placeholder at ctx's T and P (and
      // the adsorbed species of the solid to an empty surface) so the formula
      // parses; its value there is not meaningful. A gas name that is not a
      // component of the deck is a deck error (ReactionChecks).
      std::vector<ComponentStateValue> comps;
      std::vector<std::string> gas;
      for (const auto& [key, v] : nu_)
        if (!IsAdsorbedKey(key)) gas.push_back(key);
      for (const auto& c : static_cast<const ExpressionRate*>(rate_.get())->GasNames())
        if (std::find(gas.begin(), gas.end(), c) == gas.end()) gas.push_back(c);
      const double n = gas.empty() ? 1.0 : static_cast<double>(gas.size());
      const double c_total = ctx.P / (constants::kIdealGasConstant * std::max(ctx.T, 1e-6));
      for (const auto& c : gas) comps.push_back({c, ctx.P / n, c_total / n, 1.0 / n});
      auto add_adsorbed = [&](const std::string& c) {
        for (auto& e : comps)
          if (e.name == c) { e.has_loading = true; return; }
        ComponentStateValue e{c};
        e.has_loading = true;
        comps.push_back(e);
      };
      for (const auto& c : adsorbed) add_adsorbed(c);
      for (const auto& [key, v] : nu_)
        if (IsAdsorbedKey(key)) add_adsorbed(SplitSpeciesKey(key).first);
      EvalContext local = ctx;
      local.components = &comps;
      local.theta_free = 1.0;
      rate_->EvaluateExpressions(local);
      return;
    }
    rate_->EvaluateExpressions(ctx);
  }

  // ---- ReactionSource ------------------------------------------------------------

  ReactionID ReactionSource::Add(const std::string& name, const std::map<std::string, double>& nu,
                                 ReactionRateType type) {
    Reaction r(name, ++next_id_);
    r.SetStoichiometry(nu);
    r.rate_ = CreateReactionRate(type, r.nu_);
    reactions_.push_back(std::move(r));
    return next_id_;
  }

  bool ReactionSource::Remove(ReactionID id) {
    auto it = std::find_if(reactions_.begin(), reactions_.end(), [id](const Reaction& r) { return r.id_ == id; });
    if (it == reactions_.end()) return false;
    reactions_.erase(it);
    return true;
  }

  Reaction* ReactionSource::Find(ReactionID id) {
    for (auto& r : reactions_)
      if (r.id_ == id) return &r;
    return nullptr;
  }

  const Reaction* ReactionSource::Find(ReactionID id) const {
    return const_cast<ReactionSource*>(this)->Find(id);
  }

  Reaction& ReactionSource::Get(ReactionID id) {
    if (Reaction* r = Find(id)) return *r;
    throw std::out_of_range("no reaction with ID " + std::to_string(id));
  }

  const Reaction& ReactionSource::Get(ReactionID id) const {
    return const_cast<ReactionSource*>(this)->Get(id);
  }

  std::vector<std::string> ReactionSource::ReactionsUsing(const std::string& component) const {
    std::vector<std::string> out;
    for (const auto& r : reactions_)
      if (r.UsesComponent(component)) out.push_back(r.name_);
    return out;
  }

  void ReactionSource::RemoveComponent(const std::string& component) {
    for (auto& r : reactions_) r.RemoveComponent(component);
    SyncReferenceCapacities();
  }

  std::vector<std::string> ReactionSource::AdsorbedComponents() const {
    std::set<std::string> out;
    for (const auto& r : reactions_)
      for (const auto& c : r.AdsorbedComponents()) out.insert(c);
    return {out.begin(), out.end()};
  }

  bool ReactionSource::NamesAdsorbed(const std::string& component) const {
    for (const auto& r : reactions_) {
      const auto names = r.AdsorbedComponents();
      if (std::find(names.begin(), names.end(), component) != names.end()) return true;
    }
    return false;
  }

  void ReactionSource::SyncReferenceCapacities() {
    const auto named = AdsorbedComponents();
    for (const auto& c : named) reference_capacity_.try_emplace(c, kDefaultReferenceCapacity);
    for (auto it = reference_capacity_.begin(); it != reference_capacity_.end();) {
      if (std::find(named.begin(), named.end(), it->first) == named.end()) it = reference_capacity_.erase(it);
      else ++it;
    }
  }

  double ReactionSource::ReferenceCapacity(const std::string& component) const {
    auto it = reference_capacity_.find(component);
    return it == reference_capacity_.end() ? std::numeric_limits<double>::quiet_NaN() : it->second.Get();
  }

  void ReactionSource::Initialise(const Fluid& /*fluid*/) {
    for (auto& r : reactions_)
      if (r.rate_) r.rate_->SeedComponents(r.nu_);
    SyncReferenceCapacities();
  }

  void ReactionSource::EvaluateExpressions(const EvalContext& ctx) {
    std::vector<std::string> adsorbed;
    for (auto& [c, q_ref] : reference_capacity_) {
      q_ref.Evaluate(ctx);
      adsorbed.push_back(c);
    }
    for (auto& r : reactions_) r.EvaluateExpressions(ctx, adsorbed);
  }

  // ---- checks ----------------------------------------------------------------------

  bool ReactionChecks(const AdsorbentDirectory& dir, const Bed& bed, const Fluid& fluid, std::string& err) {
    std::set<AdsorbentID> used;
    for (const auto& layer : bed.layers_.layers_)
      for (const auto& [id, frac] : layer.composition_)
        if (dir.Contains(id)) used.insert(id);

    bool ok = true;
    auto fail = [&](const std::string& msg) {
      err += "Error: " + msg + "\n";
      ok = false;
    };
    const auto& comps = fluid.components_;
    auto in_fluid = [&](const std::string& c) { return std::find(comps.begin(), comps.end(), c) != comps.end(); };

    for (AdsorbentID id : used) {
      const Adsorbent& ads = dir.Get(id);
      {
        // 0 = not set; a negative or non-finite radius is an error (unused if no reaction is Thiele).
        const double r_pore = ads.pore_structure_.pore_radius_.Get();
        if (!(std::isfinite(r_pore) && r_pore >= 0.0))
          fail("the pore radius of " + ads.name_ + " must be finite and not negative (0 = not set).");
        const double b0 = ads.pore_structure_.permeability_.Get();
        if (!(std::isfinite(b0) && b0 >= 0.0))
          fail("the permeability of " + ads.name_ + " must be finite and not negative (0 = derived).");
      }
      for (const auto& r : ads.reaction_source_.reactions_) {
        const std::string who = "reaction '" + r.name_ + "' (on " + ads.name_ + ")";
        if (!r.rate_) {
          fail(who + " has no rate law.");
          continue;
        }
        for (const auto& key : r.Components()) {
          const auto [c, phase] = SplitSpeciesKey(key);
          if ((r.UsesSpecies(key) || (phase == Phase::Adsorbed && r.nu_.count(key))) && !in_fluid(c))
            fail(who + " uses " + key + ", which is not a component of the deck. Add the component or remove the reaction.");
        }
        const auto adsorbed = r.AdsorbedComponents();
        const EffectivenessMode mode = r.effectiveness_.mode_;
        const bool diffusion = mode == EffectivenessMode::Thiele || mode == EffectivenessMode::DustyGas;
        const char* mode_name = mode == EffectivenessMode::DustyGas ? "dusty-gas" : "Thiele";
        if (!adsorbed.empty() && diffusion)
          fail(who + " has an adsorbed species, so its effectiveness must be constant (the " + mode_name +
               " modulus has no meaning for an adsorbed reactant).");
        else if (diffusion && r.RateReadsLoading())
          fail(who + ": the rate reads the loading (q_<C>, theta_<C> or theta_free), so its effectiveness must be"
                     " constant (the " + mode_name + " modulus has no meaning for an adsorbed reactant).");
        // The coverages the rate reads: the adsorbed species of the kinds, the
        // theta_<C> names (and every capacity for theta_free) of an expression.
        std::set<std::string> covered(adsorbed.begin(), adsorbed.end());
        if (const auto* e = dynamic_cast<const ExpressionRate*>(r.rate_.get())) {
          for (const auto& c : e->AdsorbedNames()) {
            if (!ads.reaction_source_.reference_capacity_.count(c))
              fail(who + ": the rate expression names q_" + c + " or theta_" + c + ", but no reaction of " +
                   ads.name_ + " has the adsorbed species " + AdsorbedKey(c) + ".");
          }
          if (e->UsesFreeCoverage())
            for (const auto& [c, q_ref] : ads.reaction_source_.reference_capacity_) covered.insert(c);
        }
        for (const auto& c : covered) {
          const double q_ref = ads.reaction_source_.ReferenceCapacity(c);
          if (!(std::isfinite(q_ref) && q_ref > 0.0))
            fail(who + ": the reference capacity of " + AdsorbedKey(c) + " on " + ads.name_ +
                 " must be finite and greater than 0 (adsorbent[" + std::to_string(id) + "].reference_capacity[" +
                 c + "]).");
        }
        if (!r.HasReactant()) fail(who + " has no reactant (no negative stoichiometric coefficient).");
        if (!r.HasProduct()) fail(who + " has no product (no positive stoichiometric coefficient).");
        const ElementBalance eb = r.CheckElements();
        if (eb.checked && !eb.imbalance.empty()) {
          std::ostringstream ss;
          ss << who << " does not balance the elements:";
          for (const auto& [element, sum] : eb.imbalance) ss << " " << element << " " << (sum > 0 ? "+" : "") << sum;
          ss << " (sum of nu times atoms per molecule).";
          fail(ss.str());
        }
        const bool reversible = r.rate_->GetType() == ReactionRateType::ReversiblePowerLaw ||
            (r.rate_->GetType() == ReactionRateType::Lhhw && static_cast<const LhhwRate*>(r.rate_.get())->reversible_);
        for (auto& [leaf, param] : ReactionRateFields(r.rate_.get())) {
          const bool pre_exp = leaf.size() >= 14 && leaf.compare(leaf.size() - 14, 14, "pre_exp_factor") == 0;
          if (!pre_exp) continue;
          const double v = param->Get();
          if (leaf == "equilibrium_pre_exp_factor") {
            if (reversible && !(std::isfinite(v) && v > 0.0))
              fail(who + ": the equilibrium pre-exponential factor must be finite and greater than 0.");
          } else if (!(std::isfinite(v) && v >= 0.0)) {
            fail(who + ": the pre-exponential factor " + leaf + " must be finite and not negative.");
          }
        }
        if (diffusion) {
          const auto& key = r.effectiveness_.key_component_;
          auto it = r.nu_.find(key);
          if (key.empty() || it == r.nu_.end() || !(it->second < 0.0))
            fail(who + ": the " + mode_name +
                 " effectiveness model needs a key reactant (a component with a negative coefficient).");
        }
        if (r.effectiveness_.external_film_ == ExternalFilm::Correlation) {
          if (fluid.IsLiquid())
            fail(who + ": the external film is for a gas; a liquid deck has no reaction film model (set"
                       " external_film to none).");
          if (!adsorbed.empty() || r.RateReadsLoading())
            fail(who + ": the external film needs a rate of the gas only (no adsorbed species, no q_<C>,"
                       " theta_<C> or theta_free).");
        }
        if (mode == EffectivenessMode::DustyGas) {
          const double r_pore = ads.pore_structure_.pore_radius_.Get();
          if (!(std::isfinite(r_pore) && r_pore > 0.0))
            fail(who + ": the dusty-gas effectiveness needs the pore radius of " + ads.name_ +
                 " (adsorbent[" + std::to_string(id) + "].pore_structure.pore_radius > 0).");
          const double tau = ads.pore_structure_.tortuosity_.Get();
          if (!(std::isfinite(tau) && tau > 0.0))
            fail(who + ": the dusty-gas effectiveness needs a finite tortuosity greater than 0 on " + ads.name_ +
                 " (adsorbent[" + std::to_string(id) + "].pore_structure.tortuosity).");
          // Every gas component takes part in the dusty-gas fluxes.
          for (const auto& c : comps) {
            if (!(fluid.ComponentMolarMass(c) > 0.0))
              fail(who + ": the dusty-gas effectiveness needs the molar mass of " + c + ".");
            if (!Components::componentData.count(c))
              fail(who + ": the dusty-gas effectiveness needs the Lennard-Jones parameters of " + c +
                   " for its binary diffusivities; the component has none.");
          }
        }
      }
    }
    return ok;
  }

}  // namespace adsim
