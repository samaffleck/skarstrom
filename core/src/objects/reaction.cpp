/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/objects/reaction.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <limits>
#include <stdexcept>

#include "adsim/math/constants.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/reactor.h"

namespace adsim {

  const char* HeatOfReactionModeString(HeatOfReactionMode m) {
    return m == HeatOfReactionMode::Constant ? "constant" : "kirchhoff";
  }

  const char* EffectivenessModeString(EffectivenessMode m) {
    return m == EffectivenessMode::Thiele ? "thiele" : "constant";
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

  double Reaction::Effectiveness(const ReactionState& surface, double particle_radius, double particle_density,
                                 double effective_diffusivity, double* warm_start) {
    if (effectiveness_.mode_ != EffectivenessMode::Thiele) return effectiveness_.effectiveness_.Get();
    const std::string key = KeyReactant();
    if (key.empty() || !rate_ || !surface.y) return 1.0;
    if (!(particle_radius > 0.0) || !(particle_density > 0.0) || !(effective_diffusivity > 0.0)) return 1.0;
    const double nu_A = nu_.at(key);
    const double T = std::max(surface.T, constants::kMinDenomTemperature);
    const double C_total = surface.P / (constants::kIdealGasConstant * T);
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
    const double phi = (particle_radius / 3.0) * scale * std::abs(r_s) / std::sqrt(2.0 * effective_diffusivity * integral);
    return SphereEffectiveness(phi);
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
    // Kirchhoff with the gas heat capacities of the energy balance:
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
      if (fluid.heat_capacity_.count(c) && fluid.molar_mass_.count(c)) dh += v * fluid.MolarEnthalpyChange(c, T_ref, T);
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
      const double c_total = ctx.P / (8.31446261815324 * std::max(ctx.T, 1e-6));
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
        if (!adsorbed.empty() && r.effectiveness_.mode_ == EffectivenessMode::Thiele)
          fail(who + " has an adsorbed species, so its effectiveness must be constant (the Thiele modulus has no"
                     " meaning for an adsorbed reactant).");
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
        if (r.effectiveness_.mode_ == EffectivenessMode::Thiele) {
          const auto& key = r.effectiveness_.key_component_;
          auto it = r.nu_.find(key);
          if (key.empty() || it == r.nu_.end() || !(it->second < 0.0))
            fail(who + ": the Thiele effectiveness model needs a key reactant (a component with a negative coefficient).");
        }
      }
    }
    return ok;
  }

}  // namespace adsim
