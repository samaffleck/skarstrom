/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/objects/degradation.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>

#include "adsim/math/constants.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/reactor.h"

namespace adsim {

  namespace {

    const std::map<std::string, double> kNoStoichiometry{};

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

    // The formula of an expression rate with the state names bound: the gas
    // names of every component of the state (and of `extra`, at 0), q_<C>
    // for the loadings, and a. theta_<C> and theta_free are not bound.
    double EvaluateExpressionRate(ExpressionRate& rate, const EvalContext& base, const ReactionState* s, double a,
                                  const std::vector<std::string>& extra_gas, const std::vector<std::string>& extra_q) {
      const double T = s ? s->T : base.T;
      const double P = s ? s->P : base.P;
      const double Tc = std::max(T, constants::kMinDenomTemperature);
      const double c_total = s && s->eos && s->eos->liquid ? s->eos->liquid_eos.Concentration(P, Tc)
                                                           : P / (constants::kIdealGasConstant * Tc);
      std::vector<ComponentStateValue> comps;
      auto find = [&](const std::string& name) -> ComponentStateValue* {
        for (auto& e : comps)
          if (e.name == name) return &e;
        return nullptr;
      };
      auto add = [&](const std::string& name, double y) {
        if (find(name)) return;
        comps.push_back({name, y * P, y * c_total, y});
      };
      if (s && s->y)
        for (const auto& [c, y] : *s->y) add(c, y);
      for (const auto& c : extra_gas) add(c, 0.0);
      auto add_q = [&](const std::string& c, double q) {
        add(c, 0.0);
        ComponentStateValue* e = find(c);
        e->has_loading = true;
        e->q = q;
      };
      if (s && s->q)
        for (const auto& [c, q] : *s->q) add_q(c, q);
      for (const auto& c : extra_q)
        if (!find(c) || !find(c)->has_loading) add_q(c, 0.0);
      EvalContext ctx = base;
      ctx.audit = nullptr;
      ctx.T = T;
      ctx.P = P;
      ctx.c = c_total;
      if (s && s->registry) ctx.registry = s->registry;
      ctx.components = &comps;
      ctx.activity = &a;
      ctx.bind_coverage = false;
      rate.expression_.Evaluate(ctx);
      return rate.expression_.Get();
    }

  }  // namespace

  // ---- mechanism ---------------------------------------------------------------

  DegradationMechanism::DegradationMechanism() : rate_(CreateReactionRate(ReactionRateType::PowerLaw)) {}

  bool DegradationMechanism::ReadsActivity() const {
    const auto* e = dynamic_cast<const ExpressionRate*>(rate_.get());
    if (!e) return false;
    for (const auto& id : Identifiers(e->expression_.GetExpr()))
      if (id == "a") return true;
    return false;
  }

  double DegradationMechanism::BaseRate(const ReactionState& state, double a) const {
    if (!rate_) return 0.0;
    if (auto* e = dynamic_cast<ExpressionRate*>(rate_.get())) {
      EvalContext ctx;
      ctx.registry = state.registry;
      return EvaluateExpressionRate(*e, ctx, &state, a, {}, {});
    }
    // No stoichiometry: only the orders (and LHHW terms) the user entered.
    return rate_->Rate(state, basis_, kNoStoichiometry);
  }

  double DegradationMechanism::Rate(const ReactionState& state, double a) const {
    const double r = BaseRate(state, a);
    const double n = activity_order_.Get();
    if (n == 0.0) return r;
    const double base = std::max(a, 0.0);
    return n == 1.0 ? r * base : r * std::pow(base, n);
  }

  void DegradationMechanism::EvaluateExpressions(const EvalContext& ctx) {
    activity_order_.Evaluate(ctx);
    if (!rate_) return;
    if (auto* e = dynamic_cast<ExpressionRate*>(rate_.get()); e && !ctx.audit) {
      // Outside a run: the names the formula uses at a placeholder state
      // (an equimolar gas of them at ctx's T and P, no loading, a = 1).
      const auto gas = e->GasNames();
      const auto ads = e->AdsorbedNames();
      std::map<std::string, double> y;
      const double n = gas.empty() ? 1.0 : static_cast<double>(gas.size());
      for (const auto& c : gas) y[c] = 1.0 / n;
      ReactionState s;
      s.T = ctx.T;
      s.P = ctx.P;
      s.y = &y;
      s.registry = ctx.registry;
      EvaluateExpressionRate(*e, ctx, &s, 1.0, {}, ads);
      return;
    }
    rate_->EvaluateExpressions(ctx);
  }

  // ---- block ---------------------------------------------------------------------

  DegradationMechanism& Degradation::Add(const std::string& name, const std::string& target, ReactionRateType type) {
    std::size_t next = 0;
    for (const auto& m : mechanisms_) next = std::max(next, m.id_);
    DegradationMechanism m;
    m.id_ = next + 1;
    m.name_ = name;
    m.target_ = target;
    m.rate_ = CreateReactionRate(type);
    if (auto* lhhw = dynamic_cast<LhhwRate*>(m.rate_.get())) lhhw->reversible_ = false;
    mechanisms_.push_back(std::move(m));
    return mechanisms_.back();
  }

  bool Degradation::Remove(std::size_t id) {
    auto it = std::find_if(mechanisms_.begin(), mechanisms_.end(), [id](const auto& m) { return m.id_ == id; });
    if (it == mechanisms_.end()) return false;
    mechanisms_.erase(it);
    return true;
  }

  DegradationMechanism* Degradation::Find(std::size_t id) {
    for (auto& m : mechanisms_)
      if (m.id_ == id) return &m;
    return nullptr;
  }

  const DegradationMechanism* Degradation::Find(std::size_t id) const {
    for (const auto& m : mechanisms_)
      if (m.id_ == id) return &m;
    return nullptr;
  }

  std::vector<std::string> Degradation::Targets() const {
    std::set<std::string> out;
    for (const auto& m : mechanisms_) out.insert(m.target_);
    for (const auto& [t, a] : initial_activity_) out.insert(t);
    return {out.begin(), out.end()};
  }

  double Degradation::InitialActivity(const std::string& target) const {
    auto it = initial_activity_.find(target);
    return it == initial_activity_.end() ? 1.0 : it->second.Get();
  }

  double Degradation::Rate(const std::string& target, const ReactionState& state, double a) const {
    double sum = 0.0;
    for (const auto& m : mechanisms_)
      if (m.target_ == target) sum += m.Rate(state, a);
    return sum;
  }

  void Degradation::EvaluateExpressions(const EvalContext& ctx) {
    for (auto& [t, a] : initial_activity_) a.Evaluate(ctx);
    for (auto& m : mechanisms_) m.EvaluateExpressions(ctx);
  }

  // ---- constant-state activity ------------------------------------------------------

  double ActivityAtConstantState(const Degradation& degradation, const std::string& target,
                                 const ReactionState& state, double a0, double t) {
    std::vector<const DegradationMechanism*> ms;
    for (const auto& m : degradation.mechanisms_)
      if (m.target_ == target) ms.push_back(&m);
    if (ms.empty() || !(t > 0.0)) return a0;

    bool closed = true;
    const double n = ms.front()->activity_order_.Get();
    for (const auto* m : ms)
      if (m->ReadsActivity() || m->activity_order_.Get() != n) closed = false;

    if (closed) {
      double K = 0.0;
      for (const auto* m : ms) K += m->BaseRate(state, a0);
      if (n == 1.0) return a0 * std::exp(-K * t);
      const double m1 = 1.0 - n;
      const double base = std::pow(std::max(a0, 0.0), m1) - m1 * K * t;
      if (n < 1.0) return base > 0.0 ? std::pow(base, 1.0 / m1) : 0.0;
      // n > 1: base >= a0^(1-n) > 0 for K >= 0.
      return base > 0.0 ? std::pow(base, 1.0 / m1) : 0.0;
    }

    constexpr int kSteps = 2000;
    const double h = t / kSteps;
    auto f = [&](double a) { return -degradation.Rate(target, state, std::max(a, 0.0)); };
    double a = a0;
    for (int i = 0; i < kSteps; ++i) {
      const double k1 = f(a);
      const double k2 = f(a + 0.5 * h * k1);
      const double k3 = f(a + 0.5 * h * k2);
      const double k4 = f(a + h * k3);
      a = std::max(a + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0);
    }
    return a;
  }

  // ---- checks ---------------------------------------------------------------------

  bool DegradationChecks(const AdsorbentDirectory& dir, const Bed& bed, const Fluid& fluid, std::string& err) {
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
    auto valid_target = [&](const std::string& t) { return t == kDegradationAllComponents || in_fluid(t); };
    // A warning does not fail the check: it is appended to `err` for the caller to report.
    auto warn = [&](const std::string& msg) { err += "Warning: " + msg + "\n"; };
    auto number = [](double v) {
      std::ostringstream ss;
      ss << v;
      return ss.str();
    };

    for (AdsorbentID id : used) {
      const Adsorbent& ads = dir.Get(id);
      const Degradation& deg = ads.degradation_;
      for (const auto& [target, a] : deg.initial_activity_) {
        const std::string who = "the initial activity of " + target + " on " + ads.name_;
        if (!valid_target(target))
          fail(who + ": " + target + " is not a component of the deck (use \"*\" for the whole adsorbent).");
        if (!a.LastError().empty())
          fail(who + " ('" + a.GetExpr() + "') cannot be evaluated: " + a.LastError());
        else if (!(a.Get() > 0.0 && a.Get() <= 1.0))
          fail(who + " must be in (0, 1] (it is " + number(a.Get()) + ").");
      }
      for (const auto& m : deg.mechanisms_) {
        const std::string who = "degradation mechanism '" + m.name_ + "' (on " + ads.name_ + ")";
        if (!valid_target(m.target_))
          fail(who + " targets " + m.target_ + ", which is not a component of the deck (use \"*\" for the whole"
                     " adsorbent).");
        const double n_a = m.activity_order_.Get();
        if (!m.activity_order_.LastError().empty())
          fail(who + ": the activity order cannot be evaluated: " + m.activity_order_.LastError());
        else if (!(std::isfinite(n_a) && n_a >= 0.0))
          fail(who + ": the activity order must be finite and not negative (it is " + number(n_a) + ").");
        if (!m.rate_) {
          fail(who + " has no rate law.");
          continue;
        }
        // The pre-exponential factor, activation energy and orders of the kinds.
        auto check_arrhenius = [&](const ExpressionParam& A, const ExpressionParam& E,
                                   const std::map<std::string, ExpressionParam>& orders) {
          if (!A.LastError().empty())
            fail(who + ": the pre-exponential factor cannot be evaluated: " + A.LastError());
          else if (!(std::isfinite(A.Get()) && A.Get() >= 0.0))
            fail(who + ": the pre-exponential factor must be finite and not negative.");
          if (!E.LastError().empty())
            fail(who + ": the activation energy cannot be evaluated: " + E.LastError());
          else if (!std::isfinite(E.Get()))
            fail(who + ": the activation energy must be finite.");
          for (const auto& [c, n] : orders) {
            if (!c.empty() && c.back() == '*')
              fail(who + " has an order for the adsorbed species " + c +
                   "; a degradation rate reads the gas only (use an expression with q_<C> for a loading).");
            else if (n.Get() != 0.0 && !in_fluid(c)) {
              if (n.Get() < 0.0)
                fail(who + " has a negative order for " + c + ", which is not a component of the deck. Add the"
                           " component or remove the order.");
              else
                // Not an error: a gas that is not in the deck has a partial pressure of 0, so the rate is 0 and
                // the activity stays 1 (a library adsorbent can carry an oxygen order into a deck without oxygen).
                warn(who + " has an order for " + c + ", which is not a component of the deck. The mechanism is"
                           " inactive in this deck (the rate is 0 and the activity stays 1). Add the component to"
                           " activate it.");
            }
          }
        };
        switch (m.rate_->GetType()) {
          case ReactionRateType::PowerLaw: {
            const auto* r = static_cast<const PowerLawRate*>(m.rate_.get());
            check_arrhenius(r->pre_exp_factor_, r->activation_energy_, r->order_);
            break;
          }
          case ReactionRateType::Lhhw: {
            const auto* r = static_cast<const LhhwRate*>(m.rate_.get());
            if (r->reversible_) fail(who + ": an lhhw degradation rate must be irreversible.");
            check_arrhenius(r->pre_exp_factor_, r->activation_energy_, r->order_);
            for (const auto& den : r->denominators_)
              for (const auto& term : den.adsorption_) check_arrhenius(term.pre_exp_factor_, term.energy_, term.exponent_);
            break;
          }
          case ReactionRateType::Expression: {
            const auto* r = static_cast<const ExpressionRate*>(m.rate_.get());
            if (!r->expression_.LastError().empty())
              fail(who + ": the rate expression '" + r->expression_.GetExpr() +
                   "' cannot be evaluated: " + r->expression_.LastError());
            for (const auto& c : r->GasNames())
              if (!in_fluid(c))
                fail(who + ": the rate expression names " + c + ", which is not a component of the deck.");
            for (const auto& c : r->AdsorbedNames())
              if (!in_fluid(c))
                fail(who + ": the rate expression names q_" + c + ", but " + c + " is not a component of the deck.");
            if (m.ReadsActivity() && n_a != 0.0)
              fail(who + ": the rate expression names the activity a, so the activity order must be 0 (it is " +
                   number(n_a) + ").");
            break;
          }
          default:
            fail(who + ": the rate kind " + ReactionRateKindString(m.rate_->GetType()) +
                 " cannot describe degradation (use power_law, lhhw or expression).");
        }
      }
    }
    return ok;
  }

}  // namespace adsim
