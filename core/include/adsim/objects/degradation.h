/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Sorbent degradation (ageing) of one adsorbent.
//
// An adsorbent may carry a Degradation block: a list of mechanisms, each a
// rate law that lowers an ACTIVITY a in [0, 1] (fresh = 1) of a TARGET. The
// target is the whole adsorbent (kDegradationAllComponents, "*") or one
// component. The activity scales the equilibrium loading of the target:
// component i sees the capacity factor
//
//   f_i = a_* a_i                     (an absent activity counts as 1),
//
// applied per cell to q*_i after the isotherm (AdsorptionSource). Every
// isotherm kind is linear in its capacity parameters, so the factor is exact
// for each kind; under IAST it scales each pure isotherm (loading and
// spreading pressure) before the solve.
//
// The activity is not a DAE unknown: a run holds it constant. It comes from
// the adsorbent's initial activity (Degradation::initial_activity_) or, per
// cell, from a CycleState (CycleState::activity).
//
// Rate of one mechanism [1/s] (a decrease of the activity):
//
//   da/dt = -r(T, p, q) a^n_a,
//
// with r a reused reaction rate law (equations/reaction_kinds.h) with no
// stoichiometry, evaluated at the cell's solid temperature, the bulk gas
// composition and pressure, and the loadings of the cell on this adsorbent:
//   power_law   r = A exp(-E / (R T)) prod_i a_i^n_i   (a_i on the basis)
//   lhhw        the irreversible LHHW form (inhibition terms)
//   expression  a formula of T, P, c, p_<C>, c_<C>, y_<C>, q_<C> (the loading
//               of C on this adsorbent) and a (the activity of the target);
//               theta_<C> and theta_free are not bound.
// Mechanisms with the same target add. A formula that names `a` itself must
// have n_a = 0 (DegradationChecks).

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <cereal/access.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include "adsim/equations/reaction_kinds.h"
#include "adsim/math/expression_param.h"

namespace adsim {

  class AdsorbentDirectory;
  class Bed;
  class Fluid;

  // The target that means every component of the adsorbent.
  inline constexpr const char* kDegradationAllComponents = "*";

  class DegradationMechanism {
  public:
    DegradationMechanism();
    DegradationMechanism(DegradationMechanism&&) = default;
    DegradationMechanism& operator=(DegradationMechanism&&) = default;
    DegradationMechanism(const DegradationMechanism&) = delete;
    DegradationMechanism& operator=(const DegradationMechanism&) = delete;

    std::size_t id_ = 0;
    std::string name_ = "Mechanism";
    // kDegradationAllComponents or a component name.
    std::string target_ = kDegradationAllComponents;
    RateBasis basis_ = RateBasis::PartialPressure;
    // power_law (default), lhhw (irreversible) or expression; the rate is in
    // [1/s] (A in 1/(s activity^n)).
    std::unique_ptr<IReactionRate> rate_;
    ExpressionParam activity_order_{1.0};  // n_a [-]

    // r(T, p, q) [1/s]: the rate law alone, without a^n_a. `a` is bound for
    // an expression rate.
    double BaseRate(const ReactionState& state, double a) const;
    // r(T, p, q) a^n_a [1/s] (a clipped at 0; n_a = 0 gives r).
    double Rate(const ReactionState& state, double a) const;
    // True when the rate law is an expression that names `a`.
    bool ReadsActivity() const;

    // Outside a run: binds the names the formula uses to a placeholder state
    // at ctx's T and P (a = 1), so the expression parses (Reaction does the same).
    void EvaluateExpressions(const EvalContext& ctx);
    void CompileForRun(const UserVariableRegistry* registry) {
      if (rate_) rate_->CompileForRun(registry);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/) {
      ar(cereal::make_nvp("ID", id_),
         cereal::make_nvp("Name", name_),
         cereal::make_nvp("Target", target_),
         cereal::make_nvp("Basis", basis_),
         cereal::make_nvp("Activity_Order", activity_order_),
         cereal::make_nvp("Rate", rate_));
    }
  };

  class Degradation {
  public:
    Degradation() = default;
    Degradation(Degradation&&) = default;
    Degradation& operator=(Degradation&&) = default;
    Degradation(const Degradation&) = delete;
    Degradation& operator=(const Degradation&) = delete;

    std::vector<DegradationMechanism> mechanisms_{};
    // Activity of a target at the start of a run without a per-cell state
    // [-], in (0, 1]; an absent target is fresh (1).
    std::map<std::string, ExpressionParam> initial_activity_{};

    // A new mechanism with a fresh ID (1, 2, ...) and a rate of `type`
    // (power_law, lhhw or expression). Returns it.
    DegradationMechanism& Add(const std::string& name, const std::string& target = kDegradationAllComponents,
                              ReactionRateType type = ReactionRateType::PowerLaw);
    // False when there is no mechanism `id`.
    bool Remove(std::size_t id);
    DegradationMechanism* Find(std::size_t id);
    const DegradationMechanism* Find(std::size_t id) const;

    // The targets of the mechanisms and of the initial activities, sorted,
    // each once.
    std::vector<std::string> Targets() const;
    // No mechanism and no initial activity: the block is not written.
    bool Empty() const { return mechanisms_.empty() && initial_activity_.empty(); }
    // The cached initial activity of `target` (1 when absent).
    double InitialActivity(const std::string& target) const;
    // Sum of the rates [1/s] of the mechanisms of `target` at activity a.
    double Rate(const std::string& target, const ReactionState& state, double a) const;

    void EvaluateExpressions(const EvalContext& ctx);
    void CompileForRun(const UserVariableRegistry* registry) {
      for (auto& m : mechanisms_) m.CompileForRun(registry);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/) {
      ar(cereal::make_nvp("Initial_Activity", initial_activity_),
         cereal::make_nvp("Mechanisms", mechanisms_));
    }
  };

  // The activity of `target` after a time t [s] at the constant state
  // `state`, from a0. When every mechanism of the target has the same
  // activity order n and none reads `a`, the closed form with
  // K = sum of the mechanisms' r(state):
  //   n = 1:  a = a0 exp(-K t)
  //   n != 1: a = (a0^(1-n) - (1 - n) K t)^(1/(1-n)), clipped at 0 (n < 1
  //           reaches 0 in a finite time).
  // Otherwise da/dt = -sum_m r_m(state, a) a^n_m by classical RK4 (2000 steps),
  // clipped at 0. A target without a mechanism keeps a0.
  double ActivityAtConstantState(const Degradation& degradation, const std::string& target,
                                 const ReactionState& state, double a0, double t);

  // Errors (appended to err as "Error: ...\n" lines) for the degradation
  // blocks of the solids a layer uses: a mechanism without a rate law, a
  // rate kind other than power_law, irreversible lhhw or expression, a
  // non-finite or negative pre-exponential factor, a non-finite activation
  // energy, a target that is not in the fluid, an order component that is an
  // adsorbed species key, a negative or non-finite activity order, an
  // initial activity outside (0, 1] or of an unknown target, an expression
  // that does not evaluate, and an expression that names `a` with a nonzero
  // activity order. Expressions must already be evaluated. False on an error.
  // An order (power_law, lhhw) on a gas that is not in the fluid is a warning,
  // not an error: the gas has a partial pressure of 0, so the mechanism is
  // inactive in the deck (rate 0, activity stays 1). The warning is appended to
  // `err` ("Warning: ...") and the check passes.
  bool DegradationChecks(const AdsorbentDirectory& dir, const Bed& bed, const Fluid& fluid, std::string& err);

}  // namespace adsim

CEREAL_CLASS_VERSION(adsim::DegradationMechanism, 0);
CEREAL_CLASS_VERSION(adsim::Degradation, 0);
