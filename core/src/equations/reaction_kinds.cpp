/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/equations/reaction_kinds.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

#include <cereal/types/polymorphic.hpp>

#include "adsim/math/constants.h"

namespace adsim {

  const char* ReactionRateKindString(ReactionRateType t) {
    switch (t) {
      case ReactionRateType::PowerLaw: return "power_law";
      case ReactionRateType::ReversiblePowerLaw: return "reversible_power_law";
      case ReactionRateType::Lhhw: return "lhhw";
      case ReactionRateType::Expression: return "expression";
    }
    return "unknown";
  }

  bool ReactionRateKindFromString(const std::string& kind, ReactionRateType& out) {
    for (auto t : kAllReactionRateKinds) {
      if (kind == ReactionRateKindString(t)) {
        out = t;
        return true;
      }
    }
    return false;
  }

  const char* RateBasisString(RateBasis b) {
    return b == RateBasis::Concentration ? "concentration" : "partial_pressure";
  }

  double Activity(RateBasis basis, double y, double T, double P, const FluidEquationOfState* eos) {
    if (basis == RateBasis::Concentration) {
      const double Tc = std::max(T, constants::kMinDenomTemperature);
      if (eos && eos->liquid) return eos->liquid_eos.ConcentrationOf(P, Tc, y);  // [mol/m3]
      return y * P / (constants::kIdealGasConstant * Tc);  // [mol/m3]
    }
    return y * P * 1e-5;  // [bar]
  }

  double ActivityFloorMoleFraction(RateBasis basis, double T, double P, const FluidEquationOfState* eos) {
    const double floor = basis == RateBasis::Concentration ? kMinActivityConcentration : kMinActivityBar;
    const double per_unit = Activity(basis, 1.0, T, P, eos);
    return per_unit > 0.0 ? floor / per_unit : 0.0;
  }

  namespace {

    double MoleFraction(const ReactionState& s, const std::string& c) {
      if (!s.y) return 0.0;
      auto it = s.y->find(c);
      return it == s.y->end() ? 0.0 : it->second;
    }

    bool IsAdsorbed(const std::string& key) { return !key.empty() && key.back() == '*'; }

    // The coverage theta_C of the adsorbed species key "C*" (0 when absent).
    double Coverage(const ReactionState& s, const std::string& key) {
      if (!s.theta) return 0.0;
      auto it = s.theta->find(key.substr(0, key.size() - 1));
      return it == s.theta->end() ? 0.0 : it->second;
    }

    // a^e with the clipping of the file comment: the activity is clipped at 0,
    // and floored at `floor` when e < 0. e == 0 gives exactly 1.
    double PowerFloor(double a, double e, double floor) {
      if (e == 0.0) return 1.0;
      double base = std::max(a, 0.0);
      if (e < 0.0) base = std::max(base, floor);
      return std::pow(base, e);
    }

    double Power(double a, double e, RateBasis basis) {
      return PowerFloor(a, e, basis == RateBasis::Concentration ? kMinActivityConcentration : kMinActivityBar);
    }

    // a_key^e for a species key: the gas activity on the basis, or the
    // coverage of an adsorbed species (floored at kMinCoverage).
    double SpeciesPower(const ReactionState& s, RateBasis basis, const std::string& key, double e) {
      if (IsAdsorbed(key)) return PowerFloor(Coverage(s, key), e, kMinCoverage);
      return Power(Activity(basis, MoleFraction(s, key), s.T, s.P, s.eos), e, basis);
    }

    // prod_i a_i^e_i over the entries of `exponents` (cached values).
    double Monomial(const ReactionState& s, RateBasis basis,
                    const std::map<std::string, ExpressionParam>& exponents) {
      double prod = 1.0;
      for (const auto& [c, e] : exponents) prod *= SpeciesPower(s, basis, c, e.Get());
      return prod;
    }

    // prod_i a_i^(n_i + nu_i) over the union of the order and stoichiometry keys.
    double ReverseMonomial(const ReactionState& s, RateBasis basis,
                           const std::map<std::string, ExpressionParam>& order,
                           const std::map<std::string, double>& nu) {
      std::set<std::string> keys;
      for (const auto& [c, n] : order) keys.insert(c);
      for (const auto& [c, v] : nu) keys.insert(c);
      double prod = 1.0;
      for (const auto& c : keys) {
        double e = 0.0;
        if (auto it = order.find(c); it != order.end()) e += it->second.Get();
        if (auto it = nu.find(c); it != nu.end()) e += it->second;
        prod *= SpeciesPower(s, basis, c, e);
      }
      return prod;
    }

    double Arrhenius(double A, double E, double T) {
      const double Tc = std::max(T, constants::kMinDenomTemperature);
      return A * std::exp(-E / (constants::kIdealGasConstant * Tc));
    }

    void SeedOrders(std::map<std::string, ExpressionParam>& order, const std::map<std::string, double>& nu) {
      for (const auto& [c, v] : nu) order.try_emplace(c, v < 0.0 ? -v : 0.0);
    }

    bool AnyNonzero(const std::map<std::string, ExpressionParam>& m, const std::string& c) {
      auto it = m.find(c);
      return it != m.end() && it->second.Get() != 0.0;
    }

    double Value(const std::map<std::string, ExpressionParam>& m, const std::string& c) {
      auto it = m.find(c);
      return it == m.end() ? 0.0 : it->second.Get();
    }

    // n_c + nu_c, the component's exponent in the reverse monomial.
    double ReverseExponent(const std::map<std::string, ExpressionParam>& order,
                           const std::map<std::string, double>& nu, const std::string& c) {
      auto it = nu.find(c);
      return Value(order, c) + (it == nu.end() ? 0.0 : it->second);
    }

    // m = min(m, e) over nonzero exponents e.
    void Fold(double e, double& m) {
      if (e != 0.0 && e < m) m = e;
    }

    void EvaluateMap(std::map<std::string, ExpressionParam>& m, const EvalContext& ctx) {
      for (auto& [c, p] : m) p.Evaluate(ctx);
    }

  }  // namespace

  // ---- power law -------------------------------------------------------------

  double PowerLawRate::Rate(const ReactionState& s, RateBasis basis, const std::map<std::string, double>&) {
    return Arrhenius(pre_exp_factor_.Get(), activation_energy_.Get(), s.T) * Monomial(s, basis, order_);
  }
  double IReactionRate::MinExponent(const std::string&, const std::map<std::string, double>&) const {
    return std::numeric_limits<double>::infinity();
  }

  double PowerLawRate::MinExponent(const std::string& c, const std::map<std::string, double>&) const {
    double m = std::numeric_limits<double>::infinity();
    Fold(Value(order_, c), m);
    return m;
  }
  void PowerLawRate::SeedComponents(const std::map<std::string, double>& nu) { SeedOrders(order_, nu); }
  bool PowerLawRate::UsesComponent(const std::string& c) const { return AnyNonzero(order_, c); }
  void PowerLawRate::RemoveComponent(const std::string& c) { order_.erase(c); }
  void PowerLawRate::EvaluateExpressions(const EvalContext& ctx) {
    pre_exp_factor_.Evaluate(ctx);
    activation_energy_.Evaluate(ctx);
    EvaluateMap(order_, ctx);
  }

  // ---- reversible power law --------------------------------------------------

  double ReversiblePowerLawRate::Rate(const ReactionState& s, RateBasis basis,
                                      const std::map<std::string, double>& nu) {
    const double k = Arrhenius(pre_exp_factor_.Get(), activation_energy_.Get(), s.T);
    const double K = Arrhenius(equilibrium_pre_exp_factor_.Get(), equilibrium_energy_.Get(), s.T);
    return k * (Monomial(s, basis, order_) - ReverseMonomial(s, basis, order_, nu) / K);
  }
  double ReversiblePowerLawRate::MinExponent(const std::string& c, const std::map<std::string, double>& nu) const {
    double m = std::numeric_limits<double>::infinity();
    Fold(Value(order_, c), m);
    Fold(ReverseExponent(order_, nu, c), m);
    return m;
  }
  void ReversiblePowerLawRate::SeedComponents(const std::map<std::string, double>& nu) { SeedOrders(order_, nu); }
  bool ReversiblePowerLawRate::UsesComponent(const std::string& c) const { return AnyNonzero(order_, c); }
  void ReversiblePowerLawRate::RemoveComponent(const std::string& c) { order_.erase(c); }
  void ReversiblePowerLawRate::EvaluateExpressions(const EvalContext& ctx) {
    pre_exp_factor_.Evaluate(ctx);
    activation_energy_.Evaluate(ctx);
    EvaluateMap(order_, ctx);
    equilibrium_pre_exp_factor_.Evaluate(ctx);
    equilibrium_energy_.Evaluate(ctx);
  }

  // ---- LHHW ------------------------------------------------------------------

  double LhhwRate::Denominator(const ReactionState& s, RateBasis basis, std::size_t k) const {
    double den = 1.0;
    if (k >= denominators_.size()) return den;
    for (const auto& term : denominators_[k].adsorption_)
      den += Arrhenius(term.pre_exp_factor_.Get(), term.energy_.Get(), s.T) * Monomial(s, basis, term.exponent_);
    return den;
  }

  double LhhwRate::Rate(const ReactionState& s, RateBasis basis, const std::map<std::string, double>& nu) {
    const double k = Arrhenius(pre_exp_factor_.Get(), activation_energy_.Get(), s.T);
    double driving = Monomial(s, basis, order_);
    if (reversible_) {
      const double K = Arrhenius(equilibrium_pre_exp_factor_.Get(), equilibrium_energy_.Get(), s.T);
      driving -= ReverseMonomial(s, basis, order_, nu) / K;
    }
    // 1 * DEN_1^m_1 is exactly DEN_1^m_1, so one denominator gives the same
    // bits as the single-denominator formula k driving / DEN^m.
    double den = 1.0;
    for (std::size_t d = 0; d < denominators_.size(); ++d)
      den *= std::pow(Denominator(s, basis, d), denominators_[d].exponent_.Get());
    return k * driving / den;
  }
  double LhhwRate::MinExponent(const std::string& c, const std::map<std::string, double>& nu) const {
    double m = std::numeric_limits<double>::infinity();
    Fold(Value(order_, c), m);
    if (reversible_) Fold(ReverseExponent(order_, nu, c), m);
    for (const auto& den : denominators_)
      for (const auto& term : den.adsorption_) Fold(Value(term.exponent_, c), m);
    return m;
  }
  void LhhwRate::SeedComponents(const std::map<std::string, double>& nu) { SeedOrders(order_, nu); }
  bool LhhwRate::UsesComponent(const std::string& c) const {
    if (AnyNonzero(order_, c)) return true;
    for (const auto& den : denominators_)
      for (const auto& term : den.adsorption_)
        if (AnyNonzero(term.exponent_, c)) return true;
    return false;
  }
  void LhhwRate::RemoveComponent(const std::string& c) {
    order_.erase(c);
    for (auto& den : denominators_)
      for (auto& term : den.adsorption_) term.exponent_.erase(c);
  }
  void LhhwRate::EvaluateExpressions(const EvalContext& ctx) {
    pre_exp_factor_.Evaluate(ctx);
    activation_energy_.Evaluate(ctx);
    EvaluateMap(order_, ctx);
    equilibrium_pre_exp_factor_.Evaluate(ctx);
    equilibrium_energy_.Evaluate(ctx);
    for (auto& den : denominators_) {
      den.exponent_.Evaluate(ctx);
      for (auto& term : den.adsorption_) {
        term.pre_exp_factor_.Evaluate(ctx);
        term.energy_.Evaluate(ctx);
        EvaluateMap(term.exponent_, ctx);
      }
    }
  }

  // ---- expression ------------------------------------------------------------

  double ExpressionRate::Rate(const ReactionState& s, RateBasis, const std::map<std::string, double>& nu) {
    const double Tc = std::max(s.T, constants::kMinDenomTemperature);
    const double c_total = s.eos && s.eos->liquid ? s.eos->liquid_eos.Concentration(s.P, Tc)
                                                  : s.P / (constants::kIdealGasConstant * Tc);
    std::vector<ComponentStateValue> comps;
    auto find = [&](const std::string& name) -> ComponentStateValue* {
      for (auto& e : comps)
        if (e.name == name) return &e;
      return nullptr;
    };
    auto add = [&](const std::string& name, double y) {
      if (find(name)) return;
      comps.push_back({name, y * s.P, y * c_total, y});
    };
    if (s.y)
      for (const auto& [c, y] : *s.y) add(c, y);
    for (const auto& [c, v] : nu) add(IsAdsorbed(c) ? c.substr(0, c.size() - 1) : c, 0.0);
    // The adsorbed species of the solid: q_<C> and theta_<C>.
    if (s.theta) {
      for (const auto& [c, th] : *s.theta) {
        add(c, 0.0);
        ComponentStateValue* e = find(c);
        e->has_loading = true;
        e->theta = th;
        if (s.q)
          if (auto it = s.q->find(c); it != s.q->end()) e->q = it->second;
      }
    }
    EvalContext ctx;
    ctx.registry = s.registry;
    ctx.T = s.T;
    ctx.P = s.P;
    ctx.c = c_total;
    ctx.theta_free = s.theta_free;
    ctx.components = &comps;
    expression_.Evaluate(ctx);
    return expression_.Get();
  }

  double ExpressionRate::MinExponent(const std::string& c, const std::map<std::string, double>&) const {
    return UsesComponent(c) ? 1.0 : std::numeric_limits<double>::infinity();
  }

  namespace {
    // The identifiers of an expression text, in order.
    std::vector<std::string> Identifiers(const std::string& e) {
      std::vector<std::string> out;
      auto start = [](char ch) { return std::isalpha(static_cast<unsigned char>(ch)) || ch == '_'; };
      auto ident = [](char ch) { return std::isalnum(static_cast<unsigned char>(ch)) || ch == '_'; };
      for (size_t i = 0; i < e.size();) {
        if (start(e[i]) && (i == 0 || !(ident(e[i - 1]) || e[i - 1] == '.'))) {
          size_t j = i;
          while (j < e.size() && ident(e[j])) ++j;
          out.push_back(e.substr(i, j - i));
          i = j;
        } else {
          ++i;
        }
      }
      return out;
    }
  }  // namespace

  bool ExpressionRate::UsesFreeCoverage() const {
    for (const auto& id : Identifiers(expression_.GetExpr()))
      if (id == "theta_free") return true;
    return false;
  }

  std::vector<std::string> ExpressionRate::AdsorbedNames() const {
    std::set<std::string> out;
    for (const auto& id : Identifiers(expression_.GetExpr())) {
      if (id == "theta_free") continue;
      for (const std::string prefix : {"q_", "theta_"}) {
        if (id.size() > prefix.size() && id.compare(0, prefix.size(), prefix) == 0 &&
            std::isupper(static_cast<unsigned char>(id[prefix.size()])))
          out.insert(id.substr(prefix.size()));
      }
    }
    return {out.begin(), out.end()};
  }

  std::vector<std::string> ExpressionRate::GasNames() const {
    std::set<std::string> out;
    for (const auto& id : Identifiers(expression_.GetExpr())) {
      for (const std::string prefix : {"p_", "c_", "y_"}) {
        if (id.size() > prefix.size() && id.compare(0, prefix.size(), prefix) == 0 &&
            std::isupper(static_cast<unsigned char>(id[prefix.size()])))
          out.insert(id.substr(prefix.size()));
      }
    }
    return {out.begin(), out.end()};
  }

  bool ExpressionRate::UsesComponent(const std::string& key) const {
    const std::string& e = expression_.GetExpr();
    const bool adsorbed = IsAdsorbed(key);
    const std::string c = adsorbed ? key.substr(0, key.size() - 1) : key;
    const std::vector<const char*> gas{"p_", "c_", "y_"};
    const std::vector<const char*> ads{"q_", "theta_"};
    for (const char* prefix : adsorbed ? ads : gas) {
      const std::string name = prefix + c;
      for (size_t pos = e.find(name); pos != std::string::npos; pos = e.find(name, pos + 1)) {
        auto ident = [](char ch) { return std::isalnum(static_cast<unsigned char>(ch)) || ch == '_'; };
        const bool start_ok = pos == 0 || !ident(e[pos - 1]);
        const size_t end = pos + name.size();
        const bool end_ok = end >= e.size() || !ident(e[end]);
        if (start_ok && end_ok) return true;
      }
    }
    return false;
  }

  // ---- factory and fields ----------------------------------------------------

  std::unique_ptr<IReactionRate> CreateReactionRate(ReactionRateType type, const std::map<std::string, double>& nu) {
    std::unique_ptr<IReactionRate> r;
    switch (type) {
      case ReactionRateType::PowerLaw: r = std::make_unique<PowerLawRate>(); break;
      case ReactionRateType::ReversiblePowerLaw: r = std::make_unique<ReversiblePowerLawRate>(); break;
      case ReactionRateType::Lhhw: r = std::make_unique<LhhwRate>(); break;
      case ReactionRateType::Expression: r = std::make_unique<ExpressionRate>(); break;
    }
    if (r) r->SeedComponents(nu);
    return r;
  }

  std::vector<std::pair<std::string, ExpressionParam*>> ReactionRateFields(IReactionRate* rate) {
    std::vector<std::pair<std::string, ExpressionParam*>> out;
    if (!rate) return out;
    auto orders = [&](std::map<std::string, ExpressionParam>& m, const std::string& head) {
      for (auto& [c, p] : m) out.emplace_back(head + "[" + c + "]", &p);
    };
    switch (rate->GetType()) {
      case ReactionRateType::PowerLaw:
        if (auto* r = dynamic_cast<PowerLawRate*>(rate)) {
          out.emplace_back("pre_exp_factor", &r->pre_exp_factor_);
          out.emplace_back("activation_energy", &r->activation_energy_);
          orders(r->order_, "order");
        }
        break;
      case ReactionRateType::ReversiblePowerLaw:
        if (auto* r = dynamic_cast<ReversiblePowerLawRate*>(rate)) {
          out.emplace_back("pre_exp_factor", &r->pre_exp_factor_);
          out.emplace_back("activation_energy", &r->activation_energy_);
          orders(r->order_, "order");
          out.emplace_back("equilibrium_pre_exp_factor", &r->equilibrium_pre_exp_factor_);
          out.emplace_back("equilibrium_energy", &r->equilibrium_energy_);
        }
        break;
      case ReactionRateType::Lhhw:
        if (auto* r = dynamic_cast<LhhwRate*>(rate)) {
          out.emplace_back("pre_exp_factor", &r->pre_exp_factor_);
          out.emplace_back("activation_energy", &r->activation_energy_);
          orders(r->order_, "order");
          out.emplace_back("equilibrium_pre_exp_factor", &r->equilibrium_pre_exp_factor_);
          out.emplace_back("equilibrium_energy", &r->equilibrium_energy_);
          for (size_t k = 0; k < r->denominators_.size(); ++k) {
            const std::string dhead = "denominator[" + std::to_string(k + 1) + "].";
            auto& den = r->denominators_[k];
            out.emplace_back(dhead + "exponent", &den.exponent_);
            for (size_t j = 0; j < den.adsorption_.size(); ++j) {
              const std::string head = dhead + "adsorption[" + std::to_string(j + 1) + "].";
              auto& term = den.adsorption_[j];
              out.emplace_back(head + "pre_exp_factor", &term.pre_exp_factor_);
              out.emplace_back(head + "energy", &term.energy_);
              orders(term.exponent_, head + "exponent");
            }
          }
        }
        break;
      case ReactionRateType::Expression:
        if (auto* r = dynamic_cast<ExpressionRate*>(rate)) out.emplace_back("expression", &r->expression_);
        break;
    }
    return out;
  }

}  // namespace adsim

CEREAL_REGISTER_TYPE(adsim::PowerLawRate)
CEREAL_REGISTER_TYPE(adsim::ReversiblePowerLawRate)
CEREAL_REGISTER_TYPE(adsim::LhhwRate)
CEREAL_REGISTER_TYPE(adsim::ExpressionRate)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IReactionRate, adsim::PowerLawRate)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IReactionRate, adsim::ReversiblePowerLawRate)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IReactionRate, adsim::LhhwRate)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IReactionRate, adsim::ExpressionRate)
