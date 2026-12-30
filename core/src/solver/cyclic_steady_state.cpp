/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/cyclic_steady_state.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>

#include <Eigen/Dense>

#include "adsim/solver/cycle.h"
#include "adsim/solver/newton_krylov.h"
#include "adsim/solver/log.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/objects/reactor.h"


namespace adsim {

  bool CyclicSteadyState::IsAtCSS(const EquationLog& logger, int cycle_index) {
    return CheckCSS(logger, cycle_index).converged;
  }

  int CyclicSteadyState::CyclesToLog() const {
    if (method_ == CSSMethod::NONE) return 0;
    const int k = std::max(1, consecutive_cycles_);
    // The state change of every cycle in the window (the stopping test of
    // End-of-cycle state, a diagnostic of the others) differences the cycle
    // against the previous one, so the window of k tests spans k + 1 cycles.
    return k + 1;
  }

  CSSResult CyclicSteadyState::CheckCycle(const EquationLog& logger, int cycle_index) {
    switch (method_) {
      case CSSMethod::NONE:
        return {false, 0.0, 0.0, "None"};
      case CSSMethod::MOLAR_PROFILE:
        return CheckProfileResult(logger, cycle_index);
      case CSSMethod::MASS_BALANCE_TOTAL:
        return CheckMassBalanceTotalResult(logger, cycle_index);
      case CSSMethod::MASS_BALANCE_COMPONENT:
        return CheckMassBalanceComponentResult(logger, cycle_index);
      case CSSMethod::END_OF_CYCLE_STATE:
        return CheckStateResult(logger, cycle_index);
    }
    return {false, 0.0, 0.0, "Unknown"};
  }

  bool CyclicSteadyState::StateCyclePasses(double state_change, double state_tolerance) {
    if (!(state_tolerance > 0.0)) return false;
    return state_change >= 0.0 && state_change <= state_tolerance;
  }

  bool CyclicSteadyState::IsDeprecated(CSSMethod method) {
    return method == CSSMethod::MOLAR_PROFILE || method == CSSMethod::MASS_BALANCE_TOTAL ||
           method == CSSMethod::MASS_BALANCE_COMPONENT;
  }

  std::string CyclicSteadyState::DeprecationWarning(CSSMethod method) {
    const char* why = nullptr;
    switch (method) {
      case CSSMethod::MOLAR_PROFILE:
        why = "the CSS method Molar profile is deprecated: it compares only the total gas concentration at the "
              "end of the first step, so it does not see the loadings, the gas composition or the solid and wall "
              "temperatures, and it can stop while they still move.";
        break;
      case CSSMethod::MASS_BALANCE_TOTAL:
      case CSSMethod::MASS_BALANCE_COMPONENT:
        why = "the CSS method Mass balance is deprecated: it stops on the cycle mole balance alone, which "
              "passes by accident when the bed's inventory change crosses zero, and can stop many cycles before "
              "the cyclic steady state.";
        break;
      default:
        return {};
    }
    return std::string("Warning: ") + why +
           " Use End-of-cycle state (css.method end_of_cycle_state), which stops when the end-of-cycle bed state "
           "changes by at most css.state_tolerance.";
  }

  bool CyclicSteadyState::StateChangeRising(double change, double previous, double state_tolerance) {
    if (!std::isfinite(change) || !std::isfinite(previous) || change < 0.0 || previous < 0.0) return false;
    const double tol = std::isfinite(state_tolerance) ? std::max(0.0, state_tolerance) : 0.0;
    const double floor = std::max(kRisingFloor, kRisingFloorFraction * tol);
    return change > floor && change > kRisingRatio * previous;
  }

  bool CyclicSteadyState::NegligibleThroughput(double component_moles_in, double total_moles_in) {
    return component_moles_in < std::max(kNegligibleThroughputAbsolute,
                                         kNegligibleThroughputFraction * total_moles_in);
  }

  bool CyclicSteadyState::NegligibleThroughput(double component_moles_in, double total_moles_in,
                                               double trace_floor) {
    if (!(trace_floor > 0.0) || !std::isfinite(trace_floor))
      return NegligibleThroughput(component_moles_in, total_moles_in);
    // Never above the two-argument rule: a component tested before stays tested.
    const double relative = std::min(kNegligibleThroughputFraction * total_moles_in, trace_floor);
    return component_moles_in < std::max(kNegligibleThroughputAbsolute, relative);
  }

  int CyclicSteadyState::TrailingPasses(int cycle_index, int required,
                                        const std::function<bool(int)>& passes) {
    int count = 0;
    for (int c = cycle_index; c >= 0 && count < required; --c) {
      if (!passes(c)) break;
      ++count;
    }
    return count;
  }

  CSSResult CyclicSteadyState::CheckCSS(const EquationLog& logger, int cycle_index,
                                        const JumpPredicate& started_from_jump) {
    CSSResult result = CheckCycle(logger, cycle_index);
    if (method_ == CSSMethod::NONE) return result;

    // The diagnostic reads the log only; it does not enter the rule below.
    const CSSDistanceEstimate d = EstimateDistance(logger, cycle_index, started_from_jump);
    result.distance_estimated = d.estimated;
    result.convergence_rate = d.rate;
    result.distance = d.distance;
    result.distance_ratio = d.ratio;
    result.distance_note = d.note;

    const int required = std::max(1, consecutive_cycles_);
    result.required_cycles = required;

    // Count the consecutive passes ending at this cycle. The single-cycle test is
    // a pure function of the log, so the earlier cycles of the window are simply
    // re-evaluated; a cycle no longer in the log fails.
    //
    // With End-of-cycle state, a cycle of the window whose state change rose
    // on the cycle before it does not count either (StateChangeRising): the
    // state is moving away again, not settling. The oldest cycle of the
    // window is not compared with the cycle before the window, so the check
    // reads no more cycles than CyclesToLog() keeps.
    std::map<int, CSSResult> checked{{cycle_index, result}};
    auto check = [&](int c) -> const CSSResult& {
      auto it = checked.find(c);
      if (it == checked.end()) it = checked.emplace(c, CheckCycle(logger, c)).first;
      return it->second;
    };
    const bool state_test = method_ == CSSMethod::END_OF_CYCLE_STATE;
    const int oldest_in_window = cycle_index - required + 1;
    result.passing_cycles = TrailingPasses(cycle_index, required, [&](int c) {
      const CSSResult& r = check(c);
      if (!r.converged) return false;
      if (state_test && c > oldest_in_window &&
          StateChangeRising(r.state_change, check(c - 1).state_change,
                            static_cast<double>(state_tolerance_)))
        return false;
      return true;
    });

    // No method may declare convergence before min_cycles_ cycles have run.
    result.converged = result.passing_cycles >= required && cycle_index >= min_cycles_ - 1;
    return result;
  }

  CSSDistanceEstimate CyclicSteadyState::EstimateDistance(const std::vector<double>& changes,
                                                          double tolerance) {
    CSSDistanceEstimate out;
    const int n = static_cast<int>(changes.size());
    auto usable = [](double v) { return std::isfinite(v) && v > 0.0; };
    // Longest trailing run of strictly decreasing positive changes, capped.
    int len = 0;
    if (n > 0 && usable(changes[n - 1])) {
      len = 1;
      for (int i = n - 2; i >= 0 && len < kDistanceMaxChanges; --i) {
        if (!usable(changes[i]) || !(changes[i] > changes[i + 1])) break;
        ++len;
      }
    }
    out.changes_used = len;
    if (len < kDistanceMinChanges) {
      out.note = n < kDistanceMinChanges ? "history too short" : "not a monotone decay";
      return out;
    }
    const double first = changes[n - len];
    const double last = changes[n - 1];
    double rho = std::pow(last / first, 1.0 / static_cast<double>(len - 1));
    rho = std::clamp(rho, 0.0, kDistanceMaxRate);
    out.estimated = true;
    out.rate = rho;
    out.distance = last * rho / (1.0 - rho);
    if (tolerance > 0.0) out.ratio = out.distance / tolerance;
    return out;
  }

  CSSDistanceEstimate CyclicSteadyState::EstimateDistance(const EquationLog& logger, int cycle_index,
                                                          const JumpPredicate& started_from_jump) const {
    // Collect the changes back from cycle_index, newest first, while they are
    // logged and on the natural trajectory.
    std::vector<double> newest_first;
    bool hit_jump = false;
    for (int c = cycle_index; c >= 1 && static_cast<int>(newest_first.size()) < kDistanceMaxChanges; --c) {
      if (started_from_jump && started_from_jump(c)) { hit_jump = true; break; }
      const double change = EndOfCycleStateChange(logger, c);
      if (change < 0.0) break;  // not in the log
      newest_first.push_back(change);
    }
    std::vector<double> changes(newest_first.rbegin(), newest_first.rend());
    const double tolerance = state_tolerance_ > 0.0 ? static_cast<double>(state_tolerance_) : 0.0;
    CSSDistanceEstimate out = EstimateDistance(changes, tolerance);
    if (!out.estimated && hit_jump && static_cast<int>(changes.size()) < kDistanceMinChanges)
      out.note = "too few cycles since the last acceleration jump";
    return out;
  }

  double CyclicSteadyState::EndOfCycleStateChange(const EquationLog& logger, int cycle_index) {
    if (cycle_index < 1) return -1.0;
    const int last_step = static_cast<int>(logger.sys_data.step_list_.size()) - 1;
    if (last_step < 0) return -1.0;
    const Log& curr = logger.GetLog(cycle_index, last_step);
    const Log& prev = logger.GetLog(cycle_index - 1, last_step);
    if (curr.step_data.times.empty() || prev.step_data.times.empty()) return -1.0;

    // Last logged row (the end of the step) of one variable, or nullptr.
    auto last_row = [](const VariableData* v) -> const std::vector<double>* {
      return (v && !v->values.empty()) ? &v->values.back() : nullptr;
    };
    auto bulk = [&](const Log& log, VariableType type) -> const VariableData* {
      auto it = log.variables.find(type);
      return it == log.variables.end() ? nullptr : &it->second;
    };
    auto component = [&](const Log& log, ComponentVariableType type,
                         const std::string& name) -> const VariableData* {
      auto c = log.component_variables.find(name);
      if (c == log.component_variables.end()) return nullptr;
      auto it = c->second.find(type);
      return it == c->second.end() ? nullptr : &it->second;
    };
    // RMS over the finite cells of a row, and of the difference of two rows.
    auto rms = [](const std::vector<double>& x) {
      double s = 0.0; size_t n = 0;
      for (double v : x) if (std::isfinite(v)) { s += v * v; ++n; }
      return n ? std::sqrt(s / static_cast<double>(n)) : 0.0;
    };
    auto rms_diff = [](const std::vector<double>& a, const std::vector<double>& b) {
      double s = 0.0; size_t n = 0;
      const size_t m = std::min(a.size(), b.size());
      for (size_t i = 0; i < m; ++i) {
        const double d = a[i] - b[i];
        if (std::isfinite(d)) { s += d * d; ++n; }
      }
      return n ? std::sqrt(s / static_cast<double>(n)) : 0.0;
    };

    double change = 0.0;
    auto add = [&](const std::vector<double>* a, const std::vector<double>* b, double scale) {
      if (!a || !b || a->size() != b->size()) return;
      if (!(scale > 1e-300)) return;  // an all-zero field (e.g. no loading) cannot drift
      change = std::max(change, rms_diff(*a, *b) / scale);
    };

    for (VariableType type : {VariableType::TEMPERATURE, VariableType::SOLID_TEMPERATURE,
                              VariableType::WALL_TEMPERATURE}) {
      const auto* a = last_row(bulk(curr, type));
      const auto* b = last_row(bulk(prev, type));
      if (a) add(a, b, rms(*a));
    }

    // The wall liquid film (logged only when a component condenses on the
    // wall). Its scale is floored at the unknown's absolute tolerance
    // (1e-6 mol/m2, Equations::wall_liquid_film): a dry wall holds only
    // round-off, which must not read as an O(1) change.
    {
      constexpr double kFilmAbsTol = 1e-6;  // [mol/m2]
      const auto* a = last_row(bulk(curr, VariableType::WALL_LIQUID_FILM));
      const auto* b = last_row(bulk(prev, VariableType::WALL_LIQUID_FILM));
      if (a) add(a, b, std::max(rms(*a), kFilmAbsTol));
    }

    // The liquid hold-up on the solid (logged only when a component
    // condenses on the solid), floored likewise at its absolute tolerance
    // (1e-6 mol/m3, Equations::liquid_holdup): a dry bed holds only round-off.
    {
      constexpr double kHoldupAbsTol = 1e-6;  // [mol/m3]
      const auto* a = last_row(bulk(curr, VariableType::LIQUID_HOLDUP));
      const auto* b = last_row(bulk(prev, VariableType::LIQUID_HOLDUP));
      if (a) add(a, b, std::max(rms(*a), kHoldupAbsTol));
    }

    const auto& components = logger.sys_data.components_;
    std::vector<double> total_loading;
    for (const auto& name : components) {
      const auto* q = last_row(component(curr, ComponentVariableType::ADSORBED_CONCENTRATION, name));
      if (!q) continue;
      if (total_loading.empty()) total_loading.assign(q->size(), 0.0);
      for (size_t i = 0; i < q->size() && i < total_loading.size(); ++i) total_loading[i] += (*q)[i];
    }
    // The scale is floored at the integrator's absolute tolerance on the
    // loading unknowns (1e-8 mol/kg, set in Equations::Initialise): a loading
    // below it is not resolved, and an inert packing (no isotherm) holds only
    // round-off (1e-26 to 1e-22 mol/kg, of either sign), which divided by its own RMS
    // read as an O(1) change and kept the state test from ever passing.
    constexpr double kLoadingAbsTol = 1e-8;  // [mol/kg]
    const double loading_scale = std::max(rms(total_loading), kLoadingAbsTol);
    // A liquid deck measures each trace component against its own scale:
    // its reference mole fraction x_ref and loading q*(x_ref)
    // (Equations::ScaleTraceTolerances). With weight 1 and the total loading,
    // a 1 ng/L solute (x ~ 1e-17) would never move the norm. A gas deck has
    // no references and keeps 1 and the total loading.
    const auto& x_refs = logger.sys_data.reference_mole_fraction;
    const auto& q_refs = logger.sys_data.reference_loading;
    auto reference = [](const std::unordered_map<std::string, double>& refs, const std::string& name,
                        double fallback) {
      auto it = refs.find(name);
      return it == refs.end() ? fallback : it->second;
    };
    for (const auto& name : components) {
      const double q_scale = reference(q_refs, name, loading_scale);
      add(last_row(component(curr, ComponentVariableType::ADSORBED_CONCENTRATION, name)),
          last_row(component(prev, ComponentVariableType::ADSORBED_CONCENTRATION, name)), q_scale);
      add(last_row(component(curr, ComponentVariableType::MOLE_FRACTION, name)),
          last_row(component(prev, ComponentVariableType::MOLE_FRACTION, name)), reference(x_refs, name, 1.0));
      // The slow-site loading of a dual-rate LDF component: a state of its
      // own, which can still drift while the total loading looks settled.
      // Not logged (no-op) for decks without one.
      add(last_row(component(curr, ComponentVariableType::SLOW_ADSORBED_CONCENTRATION, name)),
          last_row(component(prev, ComponentVariableType::SLOW_ADSORBED_CONCENTRATION, name)), q_scale);
    }
    // A deck with a step that ends on a pressure: the step lengths too.
    const double durations = StepDurationChange(logger, cycle_index);
    if (durations > 0.0) change = std::max(change, durations);
    return change;
  }

  double CyclicSteadyState::StepDurationChange(const EquationLog& logger, int cycle_index) {
    if (cycle_index < 1) return -1.0;
    // Recorded by the solvers only on a deck with an end condition.
    const auto& measured = logger.sys_data.measured_cycle_time;
    if (measured.find(cycle_index) == measured.end() || measured.find(cycle_index - 1) == measured.end())
      return -1.0;
    const int steps = static_cast<int>(logger.sys_data.step_list_.size());
    const auto& sim_log = logger.GetSimulationLog();
    const auto curr_cycle = sim_log.find(cycle_index);
    const auto prev_cycle = sim_log.find(cycle_index - 1);
    if (curr_cycle == sim_log.end() || prev_cycle == sim_log.end()) return -1.0;
    auto duration = [](const std::map<int, Log>& cycle_log, int step) {
      const auto it = cycle_log.find(step);
      if (it == cycle_log.end() || it->second.step_data.times.empty()) return -1.0;
      const auto& t = it->second.step_data.times;
      return t.back() - t.front();
    };
    double change = 0.0;
    for (int s = 0; s < steps; ++s) {
      const double d = duration(curr_cycle->second, s);
      const double d_prev = duration(prev_cycle->second, s);
      if (d < 0.0 || d_prev < 0.0) return -1.0;
      if (!(d_prev > 0.0)) continue;
      change = std::max(change, std::abs(d - d_prev) / d_prev);
    }
    return change;
  }

  void CyclicSteadyState::AddDiagnostics(const EquationLog& logger, int cycle_index, CSSResult& result) {
    const double change = EndOfCycleStateChange(logger, cycle_index);
    result.state_change = change >= 0.0 ? change : std::numeric_limits<double>::quiet_NaN();
    const double durations = StepDurationChange(logger, cycle_index);
    if (durations >= 0.0) result.duration_change = durations;
    if (method_ != CSSMethod::MASS_BALANCE_COMPONENT) {  // that method fills it as its own measure
      result.untested_components.clear();
      result.balance_error = ComponentBalanceError(logger, cycle_index, &result.untested_components);
    }
  }

  CSSResult CyclicSteadyState::CheckStateResult(const EquationLog& logger, int cycle_index) {
    CSSResult result;
    result.method_name = "End-of-cycle state";
    result.tolerance = state_tolerance_;
    result.state_tolerance = state_tolerance_;
    AddDiagnostics(logger, cycle_index, result);
    result.error = result.state_change;
    result.converged = StateCyclePasses(result.state_change, result.state_tolerance);
    return result;
  }

  CSSResult CyclicSteadyState::CheckProfileResult(const EquationLog& logger, int cycle_index) {
    CSSResult result;
    result.method_name = "Molar Profile";

    // This method differences consecutive cycles. (The minimum-cycles floor is
    // applied by CheckCSS.)
    result.tolerance = molar_absolute_tolerance;
    if (cycle_index < 1)
      return result;

    auto curr_molar_conc_data = logger.GetVariable(cycle_index, 0, VariableType::MOLAR_CONCENTRATION);
    auto prev_molar_conc_data = logger.GetVariable(cycle_index - 1, 0, VariableType::MOLAR_CONCENTRATION);

    const auto& curr_molar_conc_timeseries = curr_molar_conc_data.values;
    const auto& prev_molar_conc_timeseries = prev_molar_conc_data.values;

    if (curr_molar_conc_timeseries.empty() || prev_molar_conc_timeseries.empty())
      return result;

    const auto& curr_molar_conc_profile = curr_molar_conc_timeseries.back();
    const auto& prev_molar_conc_profile = prev_molar_conc_timeseries.back();

    if (curr_molar_conc_profile.size() != prev_molar_conc_profile.size())
      return result;

    Eigen::VectorXd curr_profile = Eigen::Map<const Eigen::VectorXd>(curr_molar_conc_profile.data(), curr_molar_conc_profile.size());
    Eigen::VectorXd prev_profile = Eigen::Map<const Eigen::VectorXd>(prev_molar_conc_profile.data(), prev_molar_conc_profile.size());

    result.error = (curr_profile - prev_profile).norm();
    result.tolerance = molar_absolute_tolerance + molar_relative_tolerance * curr_profile.norm();
    result.converged = (result.error <= result.tolerance);
    // A deck with a step that ends on a pressure: the step lengths must
    // settle too, to the state tolerance (or the molar relative tolerance
    // when the state test is off).
    const double durations = StepDurationChange(logger, cycle_index);
    if (durations >= 0.0) {
      result.duration_change = durations;
      const double tol = state_tolerance_ > 0.0 ? static_cast<double>(state_tolerance_)
                                                : static_cast<double>(molar_relative_tolerance);
      result.converged = result.converged && durations <= tol;
    }
    AddDiagnostics(logger, cycle_index, result);
    return result;
  }

  CSSResult CyclicSteadyState::CheckMassBalanceTotalResult(const EquationLog& logger, int cycle_index) {
    CSSResult result;
    result.method_name = "Mass Balance (Total)";
    result.tolerance = mass_balance_tolerance_;

    const auto& step_indices = logger.sys_data.step_index_set_;

    double total_moles_in = 0.0;
    double total_moles_out = 0.0;
    double generated = 0.0;

    for (int step_index : step_indices) {
      double bottom = GetTotalMolesIn(logger, cycle_index, step_index, BoundaryLocation::BOTTOM);
      double top = GetTotalMolesIn(logger, cycle_index, step_index, BoundaryLocation::TOP);

      if (bottom > 0.0) total_moles_in += bottom;
      else total_moles_out += std::abs(bottom);

      if (top > 0.0) total_moles_in += top;
      else total_moles_out += std::abs(top);

      // Net moles the reactions made in the bed over the step (0 without).
      for (const auto& component : logger.sys_data.components_)
        generated += logger.ReactionGeneration(cycle_index, step_index, component);
    }

    AddDiagnostics(logger, cycle_index, result);
    if (total_moles_in < 1e-30) return result;

    // At cyclic steady state, in + generated = out.
    result.error = std::abs(total_moles_in + generated - total_moles_out) / total_moles_in;
    result.converged = (result.error <= result.tolerance);
    return result;
  }

  CSSResult CyclicSteadyState::CheckMassBalanceComponentResult(const EquationLog& logger, int cycle_index) {
    CSSResult result;
    result.method_name = "Mass Balance (Component)";
    result.tolerance = mass_balance_tolerance_;
    AddDiagnostics(logger, cycle_index, result);
    result.balance_error = ComponentBalanceError(logger, cycle_index, &result.untested_components);
    // A cycle that fed nothing has no balance to test (error 0, not converged).
    if (std::isfinite(result.balance_error)) {
      result.error = result.balance_error;
      result.converged = (result.error <= result.tolerance);
    }
    return result;
  }

  double CyclicSteadyState::ComponentBalanceError(const EquationLog& logger, int cycle_index,
                                                  std::vector<std::string>* untested) {
    const auto& components = logger.sys_data.components_;
    const auto& step_indices = logger.sys_data.step_index_set_;

    struct Balance {
      double in = 0.0, out = 0.0;
      double generated = 0.0;  // by the reactions (0 without)
    };
    std::vector<Balance> balances(components.size());
    double total_moles_in = 0.0;  // all components: what the cycle was fed

    for (size_t i = 0; i < components.size(); ++i) {
      const auto& component = components[i];
      Balance& b = balances[i];

      for (int step_index : step_indices) {
        double bottom = GetTotalComponentMolesIn(logger, cycle_index, step_index, BoundaryLocation::BOTTOM, component);
        double top = GetTotalComponentMolesIn(logger, cycle_index, step_index, BoundaryLocation::TOP, component);

        if (bottom > 0.0) b.in += bottom;
        else b.out += std::abs(bottom);

        if (top > 0.0) b.in += top;
        else b.out += std::abs(top);

        b.generated += logger.ReactionGeneration(cycle_index, step_index, component);
      }
      total_moles_in += b.in;
    }

    const auto& x_refs = logger.sys_data.reference_mole_fraction;
    double max_error = 0.0;
    for (size_t i = 0; i < components.size(); ++i) {
      const Balance& b = balances[i];
      // A component that is never fed (trace species, inert, product-only) has
      // no meaningful relative error; skip it rather than abandoning the whole
      // check, which would leave result.converged false for every cycle. Its
      // inflow need not be exactly zero: under IAST an absent component takes
      // round-off loadings, and the relative error of round-off is O(1).
      // The scale is what the cycle supplied of the component: its inflow plus
      // what the reactions made (CycleMassBalanceError, kpi_history.h). A
      // product that enters only as a trace is measured against its
      // production, not against the trace; a reactant against its inflow.
      // A trace component of a liquid deck (one with a reference mole
      // fraction) is measured against its own scale, by the floor of the
      // run-health cycle balance (TraceBalanceFloor), so a 1 ng/L solute
      // is tested. A gas deck has no references: the rule is unchanged.
      const double supplied = b.in + std::max(b.generated, 0.0);
      const auto x_ref = x_refs.find(components[i]);
      const bool negligible = x_ref == x_refs.end()
          ? NegligibleThroughput(supplied, total_moles_in)
          : NegligibleThroughput(supplied, total_moles_in, TraceBalanceFloor(x_ref->second, total_moles_in));
      if (negligible) {
        if (untested) untested->push_back(components[i]);
        continue;
      }

      double comp_error = std::abs(b.in + b.generated - b.out) / supplied;
      max_error = std::max(max_error, comp_error);
    }

    if (!(total_moles_in > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return max_error;
  }

  namespace {
    // Which fields an acceleration is allowed to move. We extrapolate the SLOW
    // differential fields -- adsorbed loadings, solid and wall temperature, gas
    // composition -- but deliberately leave the total gas concentration and the
    // fluid temperature untouched, and skip the algebraic fields (pressure,
    // velocity) entirely.
    //
    // The gas concentration and fluid temperature set the pressure through the
    // equation of state (p = c R T), and the pressure and velocity are solved
    // *algebraically*. Re-seeding via IDACalcIC(IDA_YA_YDP_INIT) recomputes the
    // algebraic fields from the (fixed) differential ones; if the extrapolation
    // has perturbed c or the fluid temperature, that consistency solve cannot
    // reconcile them with the momentum balance and the run aborts. Those two
    // fields are also FAST -- they re-equilibrate to the re-seeded slow state
    // within the first step of the next cycle -- so leaving them out costs almost
    // nothing while keeping the seed integrable. The slow fields carry the
    // cycle-to-cycle memory that actually governs the approach to CSS.
    bool IsExtrapolable(const Equations& state, const Equation* eq) {
      return eq->GetEquationType() == EquationType::Differential
          && eq != &state.concentration
          && eq != &state.fluid_temperature;
    }

    // The floor of a moved field's squared RMS scale: 1e-30, or for the wall
    // liquid film and the liquid hold-up the square of its absolute
    // tolerance, so that a dry wall or bed (round-off only) cannot dominate
    // the scaled fit.
    double FieldScaleFloorSq(const Equations& state, const Equation* eq) {
      if (eq == &state.wall_liquid_film || eq == &state.liquid_holdup) return eq->abstol * eq->abstol;
      return 1e-30;
    }

    // The scales of the state test's norm (CyclicSteadyState::EndOfCycleStateChange)
    // for the composition fields: the mole fractions are absolute (scale 1)
    // and the loadings share one scale, the RMS total loading over the cells
    // that carry a loading, floored at the loadings' absolute tolerance
    // (1e-8 mol/kg). On a liquid deck a trace component's mole fraction and
    // loading are scaled by its reference values instead.
    //
    // Scaling each of these fields by its own RMS instead is wrong for a
    // component that is absent at the end of the cycle (N2 after the
    // evacuation of a CO2 VSA cycle: y ~ 1e-11, q ~ 1e-14 mol/kg, of either
    // sign). Its round-off then weighs as much as the bed's real change, and
    // a fit in that norm fits the round-off (issue #466).
    struct StateNormScales {
      std::set<const Equation*> mole_fractions, loadings;
      std::map<const Equation*, double> reference;  // trace components (liquid decks)
      double loading = 1e-8;
      // The scale of eq in the state test's norm, or a negative value when
      // the field is not a mole fraction or a loading.
      double Of(const Equation* eq) const {
        if (auto ref = reference.find(eq); ref != reference.end()) return ref->second;
        if (mole_fractions.count(eq)) return 1.0;
        if (loadings.count(eq)) return loading;
        return -1.0;
      }
    };

    StateNormScales ComputeStateNormScales(const Equations& state) {
      StateNormScales scales;
      const std::vector<bool>* void_mask = &state.domain_vectors.is_void_cell;

      std::set<const Equation*> total_loading_fields;
      for (const auto& [component, eq] : state.mole_fraction) scales.mole_fractions.insert(&eq);
      for (const auto& [ads, comp_map] : state.ads_concentration)
        for (const auto& [component, eq] : comp_map) { scales.loadings.insert(&eq); total_loading_fields.insert(&eq); }
      for (const auto& [ads, comp_map] : state.ads_concentration_slow)
        for (const auto& [component, eq] : comp_map) scales.loadings.insert(&eq);

      // Liquid decks: a trace component's fields are scaled by its reference
      // mole fraction and loading, as in the state test (EndOfCycleStateChange).
      // Empty on a gas deck.
      for (const auto& [component, eq] : state.mole_fraction) {
        auto it = state.trace_reference_mole_fraction.find(component);
        if (it != state.trace_reference_mole_fraction.end()) scales.reference[&eq] = it->second;
      }
      for (const auto* fields : { &state.ads_concentration, &state.ads_concentration_slow })
        for (const auto& [ads, comp_map] : *fields)
          for (const auto& [component, eq] : comp_map) {
            auto it = state.trace_reference_loading.find(component);
            if (it != state.trace_reference_loading.end()) scales.reference[&eq] = it->second;
          }

      // The loading scale of the state test: the RMS total loading over the
      // cells that carry a loading, floored at the loadings' absolute
      // tolerance (1e-8 mol/kg).
      // The fields are added in GetEquations() order, not in the order of the
      // set: that is the order of their addresses, which differs from run to
      // run, and with three or more loadings the order sets the last bit of
      // the sum (issue #584).
      std::map<size_t, double> total_loading;
      for (const Equation* eq : state.GetEquations()) {
        if (!total_loading_fields.count(eq)) continue;
        for (size_t c = 0; c < eq->var.size(); ++c)
          if (eq->IsActiveAt(c, void_mask) && eq->GetIDValue(c) != 0.0) total_loading[c] += eq->var[c];
      }
      double loading_sq = 0.0;
      for (const auto& [c, q] : total_loading) loading_sq += q * q;
      scales.loading = std::max(
          total_loading.empty() ? 0.0 : std::sqrt(loading_sq / static_cast<double>(total_loading.size())), 1e-8);
      return scales;
    }

    // Mole fractions must remain a valid composition after a jump: renormalise
    // them to sum to one in every cell, or the species balance seeds an
    // impossible gas mixture. (Negative values are clipped where the jump is
    // applied.)
    void RenormaliseMoleFractions(Equations& state) {
      if (state.mole_fraction.empty()) return;
      const size_t n_cells = state.mole_fraction.begin()->second.var.size();
      for (size_t c = 0; c < n_cells; ++c) {
        double sum = 0.0;
        for (auto& [component, eq] : state.mole_fraction) sum += eq.var[c];
        if (sum > 1e-30) {
          for (auto& [component, eq] : state.mole_fraction) eq.var[c] /= sum;
        }
      }
    }

    // AccelerationNote::skipped when the stopping rule is counting quiet cycles.
    const char* const kStoppingRuleCounting = "the CSS test passed on this cycle: no jump while the stopping rule counts";

    std::string FormatNumber(double x, int digits = 3) {
      std::ostringstream ss;
      ss << std::setprecision(digits) << x;
      return ss.str();
    }
  }

  bool CSSAccelerator::Accelerate(Equations& state, int cycle_index, AccelerationNote* note,
                                               bool allow_jump) {
    switch (method_) {
      case AccelerationMethod::AITKEN: return AccelerateAitken(state, cycle_index, note, allow_jump);
      case AccelerationMethod::ANDERSON: return AccelerateAnderson(state, cycle_index, note, allow_jump);
      case AccelerationMethod::NEWTON:
      case AccelerationMethod::NEWTON_KRYLOV: return AccelerateNewtonKrylov(state, cycle_index, note, allow_jump);
      case AccelerationMethod::NONE: break;
    }
    return false;
  }

  bool CSSAccelerator::AccelerateAitken(Equations& state, int cycle_index, AccelerationNote* note,
                                                     bool allow_jump) {
    // A cycle index that does not advance means a new run has started; drop the
    // history collected for the previous one.
    if (cycle_index <= last_cycle_index_) history_.clear();
    last_cycle_index_ = cycle_index;

    // Skip the initial transient: the extrapolation assumes near-geometric decay
    // of the slowest error mode, which only holds once the start-up front has
    // washed through.
    if (cycle_index < 2) return false;

    const std::vector<Equation*>& equations = state.GetEquations();

    // The fields the extrapolation moves (see IsExtrapolable).
    auto extrapolable = [&](const Equation* eq) { return IsExtrapolable(state, eq); };

    // Snapshot the current (natural) end-of-cycle state -- one profile per
    // extrapolable equation, in GetEquations() order (an empty placeholder keeps
    // the indexing aligned for the skipped fields).
    std::vector<std::vector<double>> snapshot;
    snapshot.reserve(equations.size());
    for (const Equation* eq : equations) {
      if (extrapolable(eq)) {
        snapshot.push_back(eq->var);
      } else {
        snapshot.emplace_back();  // placeholder to keep indices aligned
      }
    }
    history_.push_back(std::move(snapshot));

    // Need three successive natural end-of-cycle states before extrapolating.
    if (history_.size() < 3) return false;

    // The stopping rule is counting quiet cycles: a jump now would only make
    // the next cycle's change fail it. Slide the window instead, so the next
    // full window is again three successive natural states.
    if (!allow_jump) {
      history_.erase(history_.begin());
      if (note) note->skipped = kStoppingRuleCounting;
      return false;
    }

    const auto& s0 = history_[0];
    const auto& s1 = history_[1];
    const auto& s2 = history_[2];

    // Aitken Delta^2 extrapolation of the extrapolable differential fields toward
    // the fixed point of the cycle-to-cycle map (the scalar-weighted vector form of
    // the Graves-Morris vector-epsilon method).
    // REF: https://psecommunity.org/wp-content/plugins/wpor/includes/file/2408/LAPSE-2024.1530-1v2.pdf
    //
    // All moved fields share a SINGLE coefficient mu, i.e. each is advanced by the
    // same multiple of its own natural cycle-to-cycle step r2 = x2 - x1. This is
    // essential: the natural step is a self-consistent direction (it is an actual
    // segment of the cycle trajectory), so scaling it keeps the moved fields in
    // mutual balance -- the loading stays consistent with the composition and solid
    // temperature it was coupled to. Giving each field its own coefficient (or
    // moving the loading alone) breaks that balance and seeds a stiff, often
    // non-integrable state.
    //
    // mu is computed from magnitude-scaled inner products so that no single field
    // (temperature ~ 300 vs a mole fraction ~ 0.2) dominates the fit:
    //     mu = sum_f w_f (r2_f . d_f) / sum_f w_f (d_f . d_f),   w_f = 1 / scale_f^2
    // with scale_f the field's scale in the state test's norm (StateNormScales:
    // 1 for a mole fraction, the RMS total loading for a loading) or, for the
    // temperatures, the RMS magnitude of field f. Applied per field as
    // x*_f = x2_f - mu r2_f, this is exact for a single coupled geometric mode.
    const StateNormScales norm_scales = ComputeStateNormScales(state);
    double num = 0.0, den = 0.0;
    double scaled_r1_sq = 0.0, scaled_r2_sq = 0.0, scaled_r1r2 = 0.0;
    for (size_t i = 0; i < equations.size(); ++i) {
      if (!extrapolable(equations[i])) continue;
      const auto& x0 = s0[i]; const auto& x1 = s1[i]; const auto& x2 = s2[i];
      if (x0.size() != x1.size() || x1.size() != x2.size() || x2.empty()) continue;

      double mag_sq = 0.0, r1_sq = 0.0, r2_sq = 0.0, r1r2 = 0.0, r2d = 0.0, dd = 0.0;
      for (size_t c = 0; c < x2.size(); ++c) {
        const double r1 = x1[c] - x0[c];
        const double r2 = x2[c] - x1[c];
        const double d  = r2 - r1;
        mag_sq += x2[c] * x2[c];
        r1_sq  += r1 * r1;
        r2_sq  += r2 * r2;
        r1r2   += r1 * r2;
        r2d    += r2 * d;
        dd     += d * d;
      }
      const double norm_scale = norm_scales.Of(equations[i]);
      const double scale_sq = norm_scale > 0.0
          ? norm_scale * norm_scale
          : std::max(mag_sq / static_cast<double>(x2.size()), FieldScaleFloorSq(state, equations[i]));
      const double w = 1.0 / scale_sq;
      num += w * r2d;
      den += w * dd;
      scaled_r1_sq += w * r1_sq;
      scaled_r2_sq += w * r2_sq;
      scaled_r1r2  += w * r1r2;
    }

    // Every full window is consumed whether or not it is used, so the next
    // window is three fresh cycles. (s0, s1, s2 refer into history_: clear it
    // only on the way out.)
    auto skip = [&](const std::string& reason) {
      history_.clear();
      if (note) note->skipped = reason;
      return false;
    };
    auto fmt = [](double x, int digits = 3) { return FormatNumber(x, digits); };

    if (scaled_r2_sq < 1e-300) return skip("the state no longer changes");
    if (den < 1e-300) return skip("no curvature to fit");

    // The scaled step must be shrinking, or the sequence is not contracting
    // toward a fixed point and there is nothing to extrapolate to.
    const double step_ratio = std::sqrt(scaled_r2_sq / scaled_r1_sq);
    if (!(step_ratio < 1.0)) {
      return skip("steps not shrinking: step ratio " + fmt(step_ratio));
    }

    double mu = num / den;

    // The decay rate a single geometric mode would have, from the projection of
    // the second step on the first: rate = (r1 . r2) / (r1 . r1). It lies below
    // the step ratio, so below 1. For one mode of rate rho, r2 = rho r1 and
    // mu = rho / (rho - 1): negative for monotone decay (0 < rho < 1), when the
    // jump continues along the steps, and positive only for an oscillating mode
    // (rho < 0). A coefficient of the other sign means the three samples are not
    // one geometric mode -- typically a front that drifts by the same amount
    // every cycle, where d = r2 - r1 is mostly noise -- and a jump would move
    // the state BACK along its own trajectory (undoing natural progress). Skip.
    const double rate = scaled_r1r2 / scaled_r1_sq;
    if (note) {
      note->fit = "mu = " + fmt(mu) + ", step ratio " + fmt(step_ratio, 4)
                + ", single-mode rate " + fmt(rate, 4);
    }
    //
    // A positive mu belongs to an oscillating mode, rho < 0, for which
    // mu = rho / (rho - 1) lies in (0, 1/2) while |rho| < 1. A positive mu of 1
    // or more has no contracting single mode behind it, so it is skipped too,
    // never limited: the limit below applies to negative mu only. (With the
    // weighted inner product used throughout, mu >= 1/2 is the same as
    // |r2| >= |r1|, so after the step-ratio test this guard only catches
    // rounding; it states the rule rather than relying on that identity.)
    if ((rate > 0.0) != (mu < 0.0) || mu >= 1.0) {
      return skip("steps do not follow one geometric mode: mu = " + fmt(mu)
                  + ", single-mode rate " + fmt(rate));
    }

    // Limit the jump. |mu| grows without bound as the rate approaches 1
    // (|mu| = 5 at a rate of 0.83, 20 at 0.95, 28 at 0.965, 140 at 0.993).
    // Such slow modes are where acceleration matters most, so the jump is
    // SHORTENED to kMaxStepMultiple natural steps rather than dropped (an
    // earlier version skipped every window with |mu| > 5, which stopped
    // acceleration altogether once the run settled on its slow mode). Along a
    // contracting mode of rate rho, a jump of m < |mu| steps multiplies the
    // remaining error by 1 - m (1 - rho) / rho, which is between 0 and 1: it
    // undershoots, and never jumps past the fixed point. The limit bounds what
    // the jump does to a faster mode of rate rho_f still in the samples
    // (multiplied by 1 - m (1 - rho_f) / rho_f). 20 was chosen on measured
    // decks: up to 20 the KPIs at the CSS stop stayed within the plain run's
    // stopping error; at 50 one deck (Perez 2019 F, 10 cells) stopped 1.6x
    // further from its CSS than the plain run.
    if (!std::isfinite(mu)) return skip("no curvature to fit");
    if (mu < -kMaxStepMultiple) {
      if (note) note->fit += " (jump limited to mu = " + fmt(-kMaxStepMultiple) + ")";
      mu = -kMaxStepMultiple;
    }

    // Apply x*_f = x2_f - mu r2_f per field, then PROJECT back onto the physical
    // manifold: a jump can still nudge a loading negative or a mole fraction out
    // of [0, 1], and IDA cannot integrate such a seed. All extrapolated fields
    // here (temperatures, mole fractions, loadings) are non-negative.
    for (size_t i = 0; i < equations.size(); ++i) {
      if (!extrapolable(equations[i])) continue;
      const auto& x1 = s1[i]; const auto& x2 = s2[i];
      std::vector<double>& var = equations[i]->var;
      for (size_t c = 0; c < var.size(); ++c) {
        const double r2 = x2[c] - x1[c];
        var[c] = std::max(x2[c] - mu * r2, 0.0);
      }
    }

    RenormaliseMoleFractions(state);

    // Restart: the three samples are consumed, so the next triple is collected
    // fresh from the (post-jump) trajectory. This keeps the geometric-mode fit
    // clean and spaces the jumps ~3 cycles apart, letting the bed relax between
    // them.
    history_.clear();

    return true;
  }

  void CSSAccelerator::ResetHistories() {
    history_.clear();
    pairs_.clear();
    previous_end_.clear();
    previous_jumped_ = false;
    newton_records_.clear();
    newton_previous_end_.clear();
    newton_previous_jumped_ = false;
    newton_cooldown_ = 0;
    newton_settled_residual_ = -1.0;
    newton_tight_ = false;
  }

  void CSSAccelerator::ResetRun() {
    ResetHistories();
    last_cycle_index_ = -1;
  }

  bool CSSAccelerator::AccelerateAnderson(Equations& state, int cycle_index, AccelerationNote* note,
                                                       bool allow_jump) {
    // A cycle index that does not advance means a new run has started.
    if (cycle_index <= last_cycle_index_) {
      pairs_.clear();
      previous_end_.clear();
      previous_jumped_ = false;
    }
    last_cycle_index_ = cycle_index;
    return AndersonStep(state, cycle_index, note, allow_jump);
  }

  bool CSSAccelerator::AndersonStep(Equations& state, int cycle_index, AccelerationNote* note,
                                                 bool allow_jump) {
    const std::vector<Equation*>& equations = state.GetEquations();

    // The natural end state of this cycle, the slow fields flattened in
    // GetEquations() order, and each field's range in the flat vector.
    struct Range { size_t eq, begin, end; };
    std::vector<Range> ranges;
    std::vector<double> end_state;
    for (size_t i = 0; i < equations.size(); ++i) {
      if (!IsExtrapolable(state, equations[i])) continue;
      const auto& var = equations[i]->var;
      ranges.push_back({i, end_state.size(), end_state.size() + var.size()});
      end_state.insert(end_state.end(), var.begin(), var.end());
    }

    // A pair (x, G(x)) needs this cycle's start state x exactly: the previous
    // cycle's natural end state, when no jump came between. Skip the start-up
    // transient (cycles 0 and 1) as Aitken does: the cycle map is far from
    // linear there.
    const bool layout_changed = !previous_end_.empty() && previous_end_.size() != end_state.size();
    if (layout_changed) pairs_.clear();
    const bool new_pair = cycle_index >= 2 && !previous_jumped_ && !layout_changed && !previous_end_.empty();
    if (new_pair) {
      pairs_.push_back({previous_end_, end_state});
      if (pairs_.size() > static_cast<size_t>(kAndersonDepth) + 1) pairs_.erase(pairs_.begin());
    }
    previous_end_ = end_state;
    previous_jumped_ = false;

    // A jump starts from the newest pair's end state, which must be the state
    // the solver holds now, and needs at least one earlier pair.
    if (!new_pair || pairs_.size() < 2) return false;
    if (!allow_jump) {
      if (note) note->skipped = kStoppingRuleCounting;
      return false;
    }

    auto skip = [&](const std::string& reason) {
      if (note) note->skipped = reason;
      return false;
    };

    // Field-scaled norm, as in Aitken: the mole fractions and loadings as in
    // the state test (StateNormScales), the other fields weighted by 1 / RMS
    // magnitude, so a temperature (~300) does not outweigh a mole fraction.
    const StateNormScales norm_scales = ComputeStateNormScales(state);
    std::vector<double> weight(end_state.size());
    for (const Range& r : ranges) {
      double mag_sq = 0.0;
      for (size_t k = r.begin; k < r.end; ++k) mag_sq += end_state[k] * end_state[k];
      const size_t n = r.end - r.begin;
      const double norm_scale = norm_scales.Of(equations[r.eq]);
      const double scale = norm_scale > 0.0
          ? norm_scale
          : std::sqrt(std::max(n > 0 ? mag_sq / static_cast<double>(n) : 0.0,
                               FieldScaleFloorSq(state, equations[r.eq])));
      for (size_t k = r.begin; k < r.end; ++k) weight[k] = 1.0 / scale;
    }

    const AndersonPair& newest = pairs_.back();
    const Eigen::Index n_rows = static_cast<Eigen::Index>(end_state.size());
    Eigen::VectorXd f_n(n_rows);
    for (Eigen::Index k = 0; k < n_rows; ++k) f_n[k] = weight[k] * (newest.g[k] - newest.x[k]);
    const double residual = f_n.norm();
    // Below 1e-12 RMS (relative to each field's magnitude) the steps are
    // rounding: there is nothing left to fit.
    if (!(residual > 1e-12 * std::sqrt(static_cast<double>(n_rows))))
      return skip("the state no longer changes");

    // Columns: differences of the newest residual (and end state) with each
    // earlier pair's, newest first, so a rank-deficient fit drops the oldest.
    const int n_cols = static_cast<int>(pairs_.size()) - 1;
    Eigen::MatrixXd dF(n_rows, n_cols);
    for (int j = 0; j < n_cols; ++j) {
      const AndersonPair& older = pairs_[pairs_.size() - 2 - j];
      for (Eigen::Index k = 0; k < n_rows; ++k)
        dF(k, j) = weight[k] * ((newest.g[k] - newest.x[k]) - (older.g[k] - older.x[k]));
    }

    // Least squares by column-pivoted QR. Columns that are (nearly) linear
    // combinations of others carry no new information: drop the oldest until
    // the fit has full rank.
    int used = n_cols;
    Eigen::VectorXd gamma;
    while (used > 0) {
      Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(dF.leftCols(used));
      qr.setThreshold(1e-10);
      if (qr.rank() == used) {
        gamma = qr.solve(f_n);
        break;
      }
      --used;
    }
    if (used == 0 || !gamma.allFinite()) return skip("no independent steps to combine");

    const double fit_residual = (f_n - dF.leftCols(used) * gamma).norm();
    const double ratio = fit_residual / residual;

    // The jump from the newest end state: -sum_j gamma_j (g_n - g_j), and its
    // size in natural steps (the newest step g_n - x_n, in the same norm).
    std::vector<double> jump(end_state.size(), 0.0);
    for (int j = 0; j < used; ++j) {
      const AndersonPair& older = pairs_[pairs_.size() - 2 - j];
      for (size_t k = 0; k < jump.size(); ++k) jump[k] -= gamma[j] * (newest.g[k] - older.g[k]);
    }
    double jump_norm = 0.0;
    for (size_t k = 0; k < jump.size(); ++k) jump_norm += weight[k] * weight[k] * jump[k] * jump[k];
    jump_norm = std::sqrt(jump_norm);
    double multiple = jump_norm / residual;

    if (note) {
      note->fit = "Anderson depth " + std::to_string(used) + ", residual ratio " + FormatNumber(ratio, 4)
                + ", jump " + FormatNumber(multiple) + " natural steps";
    }
    if (!(ratio < kAndersonMaxResidualRatio)) {
      return skip("the fit does not reduce the residual: ratio " + FormatNumber(ratio));
    }
    if (!(jump_norm > 0.0) || !std::isfinite(jump_norm)) return skip("no jump to make");

    // Shorten, never drop, a jump longer than kMaxStepMultiple natural steps
    // (as for Aitken: it then closes part of the gap along the same direction).
    double factor = 1.0;
    if (multiple > kMaxStepMultiple) {
      factor = kMaxStepMultiple / multiple;
      if (note) note->fit += " (limited to " + FormatNumber(kMaxStepMultiple) + ")";
    }

    // Apply from the newest end state (the state the solver holds), clip at
    // zero and renormalise the mole fractions, as for Aitken.
    for (const Range& r : ranges) {
      std::vector<double>& var = equations[r.eq]->var;
      for (size_t k = r.begin; k < r.end; ++k)
        var[k - r.begin] = std::max(newest.g[k] + factor * jump[k], 0.0);
    }
    RenormaliseMoleFractions(state);

    previous_jumped_ = true;
    return true;
  }


  namespace {
    // The Newton-Krylov unknowns: the differential, active entries of every
    // differential field (not only the extrapolable ones: see the header),
    // field by field in GetEquations() order.
    struct NewtonLayout {
      std::vector<NewtonUnknown> unknowns;
      // Each field's range of unknowns, and its weight (1 / scale).
      struct Field { size_t begin = 0, end = 0; double weight = 1.0; bool mole_fraction = false; };
      std::vector<Field> fields;
      // The mole-fraction unknowns of each cell (for the projection).
      std::map<size_t, std::vector<size_t>> mole_fraction_cells;
      std::vector<double> weights;  // per unknown
    };

    NewtonLayout BuildNewtonLayout(const Equations& state) {
      NewtonLayout layout;
      const std::vector<Equation*>& equations = state.GetEquations();
      const std::vector<bool>* void_mask = &state.domain_vectors.is_void_cell;
      const StateNormScales scales = ComputeStateNormScales(state);

      for (size_t k = 0; k < equations.size(); ++k) {
        const Equation* eq = equations[k];
        if (eq->GetEquationType() != EquationType::Differential) continue;
        NewtonLayout::Field field;
        field.begin = layout.unknowns.size();
        field.mole_fraction = scales.mole_fractions.count(eq) > 0;
        double sq = 0.0;
        for (size_t c = 0; c < eq->var.size(); ++c) {
          if (!eq->IsActiveAt(c, void_mask) || eq->GetIDValue(c) == 0.0) continue;
          if (field.mole_fraction) layout.mole_fraction_cells[c].push_back(layout.unknowns.size());
          layout.unknowns.push_back({k, c});
          sq += eq->var[c] * eq->var[c];
        }
        field.end = layout.unknowns.size();
        if (field.end == field.begin) continue;
        if (const double scale = scales.Of(eq); scale > 0.0) {
          field.weight = 1.0 / scale;
        } else {
          const double rms = std::sqrt(sq / static_cast<double>(field.end - field.begin));
          const bool condensate = eq == &state.wall_liquid_film || eq == &state.liquid_holdup;
          field.weight = 1.0 / std::max(rms, condensate ? eq->abstol : 1e-12);
        }
        layout.fields.push_back(field);
      }
      layout.weights.assign(layout.unknowns.size(), 1.0);
      for (const auto& f : layout.fields)
        for (size_t i = f.begin; i < f.end; ++i) layout.weights[i] = f.weight;
      return layout;
    }

    // The state test's norm of a scaled vector: the largest field RMS.
    double FieldMaxRms(const NewtonLayout& layout, const std::vector<double>& scaled) {
      double worst = 0.0;
      for (const auto& f : layout.fields) {
        double sq = 0.0;
        for (size_t i = f.begin; i < f.end; ++i) sq += scaled[i] * scaled[i];
        worst = std::max(worst, std::sqrt(sq / static_cast<double>(f.end - f.begin)));
      }
      return worst;
    }

    // Keep an iterate physical, as a jump is: clip at zero and renormalise
    // the mole fractions of each cell to sum to one.
    void ProjectNewtonIterate(const NewtonLayout& layout, std::vector<double>& x) {
      // The values of a log, after the unknowns, keep their sign.
      for (size_t i = 0; i < layout.unknowns.size() && i < x.size(); ++i) x[i] = std::max(x[i], 0.0);
      for (const auto& [cell, indices] : layout.mole_fraction_cells) {
        double sum = 0.0;
        for (size_t i : indices) sum += x[i];
        if (sum > 1e-30)
          for (size_t i : indices) x[i] /= sum;
      }
    }

    std::string FormatList(const std::vector<double>& v) {
      std::string out;
      for (size_t i = 0; i < v.size(); ++i) out += (i ? ", " : "") + FormatNumber(v[i], 2);
      return out;
    }
    std::string FormatList(const std::vector<int>& v) {
      std::string out;
      for (size_t i = 0; i < v.size(); ++i) out += (i ? ", " : "") + std::to_string(v[i]);
      return out;
    }
  }

  void CSSAccelerator::UndoLogs(Equations& state) {
    for (auto& [id, log] : replaced_logs_) state.Run().Endpoint(id) = std::move(log);
    replaced_logs_.clear();
  }

  bool CSSAccelerator::AccelerateNewtonKrylov(Equations& state, int cycle_index, AccelerationNote* note,
                                                           bool allow_jump) {
    // A cycle index that does not advance means a new run has started.
    if (cycle_index <= last_cycle_index_) ResetHistories();
    last_cycle_index_ = cycle_index;

    // Without a cycle map (a run not started through Simulation): Anderson.
    if (!cycle_map_) return AndersonStep(state, cycle_index, note, allow_jump);

    const NewtonLayout layout = BuildNewtonLayout(state);
    const size_t n = layout.unknowns.size();
    const std::vector<Equation*>& equations = state.GetEquations();
    std::vector<double> x_end(n);
    for (size_t i = 0; i < n; ++i) x_end[i] = equations[layout.unknowns[i].equation]->var[layout.unknowns[i].cell];

    // The natural cycle-to-cycle change, when this cycle started from the
    // previous cycle's natural end.
    double natural_change = -1.0;
    if (!newton_previous_jumped_ && newton_previous_end_.size() == n && n > 0) {
      std::vector<double> d(n);
      for (size_t i = 0; i < n; ++i) d[i] = layout.weights[i] * (x_end[i] - newton_previous_end_[i]);
      natural_change = FieldMaxRms(layout, d);
    }
    newton_previous_end_ = x_end;
    newton_previous_jumped_ = false;

    const double reltol = cycle_map_->RelativeTolerance();
    const double factor = newton_tight_ && newton_reltol_factor_ > 0.0 ? newton_reltol_factor_ : 1.0;
    const double eval_reltol = reltol * factor;
    // The stopping tolerance follows the scratch cycles' tolerance: a solve
    // that had to tighten them is on a deck with a slow mode, where the
    // distance left at a residual r is about r / (1 - mu).
    const double tolerance =
        newton_tolerance_ > 0.0 ? newton_tolerance_ : kNewtonDefaultToleranceFactor * eval_reltol;

    // No solve while the stopping rule is counting quiet cycles (see Accelerate).
    bool attempt = allow_jump && n > 0 && cycle_index >= newton_first_cycle_ && newton_cooldown_ == 0;
    // The first solve waits for the natural change to fall to
    // newton_start_change_: further out the map is too nonlinear for the
    // Newton steps to pay for their Krylov cycles.
    if (attempt && newton_records_.empty() && newton_start_change_ > 0.0
        && method_ == AccelerationMethod::NEWTON_KRYLOV)
      attempt = natural_change >= 0.0 && natural_change <= newton_start_change_;
    if (attempt && newton_settled_residual_ >= 0.0) {
      // After a converged solve: plain cycles, unless the natural change
      // shows the state moving again (measured against the live cycles'
      // own noise, which a tightened solve may have gone below).
      const double floor = std::max({newton_settled_residual_, tolerance, kNewtonDefaultToleranceFactor * reltol});
      attempt = natural_change >= 0.0 && natural_change > kNewtonRetryFactor * floor;
    }
    if (!attempt) {
      if (newton_cooldown_ > 0) {
        // The fallback after a solve that did not converge: Anderson cycles.
        --newton_cooldown_;
        const bool jumped = AndersonStep(state, cycle_index, note, allow_jump);
        if (jumped) newton_previous_jumped_ = true;
        return jumped;
      }
      AndersonStep(state, cycle_index, nullptr, false);  // keep its pairs current
      return false;
    }
    AndersonStep(state, cycle_index, nullptr, false);

    const std::string name = AccelerationMethodList[static_cast<int>(method_)];
    NewtonKrylovRecord record;
    record.cycle = cycle_index;
    CycleMapEvaluator& evaluator = *cycle_map_;
    if (!evaluator.Begin(state, layout.unknowns)) {
      record.outcome = "the cycle map could not start";
      newton_records_[cycle_index] = record;
      newton_cooldown_ = kNewtonCooldownCycles;
      if (note) note->skipped = name + ": " + record.outcome;
      return false;
    }

    evaluator.SetEvaluationTolerance(eval_reltol);
    FixedPointNewtonOptions options;
    options.tolerance = tolerance;
    options.fd_relative_step = std::sqrt(std::max(eval_reltol, 1e-16));
    options.max_newton_iterations = kNewtonMaxIterations;
    options.max_krylov = kNewtonMaxKrylov;
    options.max_map_evaluations = newton_max_cycles_;
    options.nonnegative = true;

    const bool assembled = method_ == AccelerationMethod::NEWTON && evaluator.BeginJacobian();
    // With the whole Jacobian, the parts of the previous cycle's log that the
    // cycle reads are unknowns too. Each signal is a field of the norm.
    NewtonLayout solve = layout;
    if (assembled) {
      options.max_newton_iterations = kNewtonMaxDirectIterations;
      size_t group = std::numeric_limits<size_t>::max();
      for (const LogUnknown& u : evaluator.LogUnknowns()) {
        if (u.group != group) {
          NewtonLayout::Field field;
          field.begin = x_end.size();
          field.weight = 1.0 / u.scale;
          solve.fields.push_back(field);
          group = u.group;
        }
        x_end.push_back(u.value);
        solve.weights.push_back(1.0 / u.scale);
        solve.fields.back().end = x_end.size();
      }
    }
    const auto norm = [&solve](const std::vector<double>& f) { return FieldMaxRms(solve, f); };
    const auto project = [&solve](std::vector<double>& x) { ProjectNewtonIterate(solve, x); };
    const FixedPointNewtonResult result =
        assembled ? SolveFixedPointNewtonDirect(
                        [&evaluator](const std::vector<double>& x, std::vector<double>& gx, Eigen::MatrixXd* j) {
                          return j ? evaluator.EvaluateWithJacobian(x, gx, *j) : evaluator.Evaluate(x, gx);
                        },
                        x_end, solve.weights, norm, project, options)
                  : SolveFixedPointNewtonKrylov(
                        [&evaluator](const std::vector<double>& x, std::vector<double>& gx) {
                          return evaluator.Evaluate(x, gx);
                        },
                        x_end, solve.weights, norm, project, options);

    record.newton_iterations = result.newton_iterations;
    record.cycles = result.map_evaluations;
    record.jacobians = result.jacobian_evaluations;
    record.residuals = result.residual_history;
    record.krylov_vectors = result.krylov_vectors;
    record.floquet_multiplier = result.dominant_multiplier;
    record.converged = result.converged;
    record.outcome = result.outcome;

    if (result.converged) {
      newton_settled_residual_ = result.residual;
    } else {
      // Also after a solve the cycle cap ended: on Nguyen 2023 X the next
      // solve at the deck's reltol stopped at |F| = 6e-6 and its end state
      // moved by 10 eps in 50 plain cycles; tightened, by 0.5 eps.
      newton_cooldown_ = kNewtonCooldownCycles;
      newton_tight_ = true;
    }

    // Jump to G of the best iterate when the solve improved on the start.
    const bool jump = result.newton_iterations > 0 && result.gx.size() == x_end.size()
                   && result.residual < result.initial_residual;
    record.jumped = jump;
    newton_records_[cycle_index] = record;

    std::string summary = name + ": |F| " + FormatNumber(result.initial_residual) + " -> "
                        + FormatNumber(result.residual) + " in " + std::to_string(result.newton_iterations)
                        + " Newton step(s) ("
                        + (assembled ? std::to_string(result.jacobian_evaluations) + " assembled Jacobian(s)"
                                     : "Krylov vectors " + FormatList(result.krylov_vectors))
                        + "), "
                        + std::to_string(result.map_evaluations) + " extra cycles at reltol "
                        + FormatNumber(eval_reltol, 2);
    if (std::isfinite(result.dominant_multiplier))
      summary += ", dominant Floquet multiplier " + FormatNumber(result.dominant_multiplier, 4);
    summary += " (" + result.outcome + ")";
    evaluator.Log("  " + summary);
    if (result.residual_history.size() > 1)
      evaluator.Log("  " + name + " residuals: " + FormatList(result.residual_history));
    if (note) {
      note->fit = summary;
      if (!jump) note->skipped = name + ": " + result.outcome;
    }
    if (!jump) return false;

    for (size_t i = 0; i < n; ++i)
      equations[layout.unknowns[i].equation]->var[layout.unknowns[i].cell] = result.gx[i];
    replaced_logs_.clear();
    if (x_end.size() > n) {
      const std::vector<double> values(result.gx.begin() + static_cast<std::ptrdiff_t>(n), result.gx.end());
      for (auto& [id, log] : evaluator.Logs(values)) {
        EndpointState& live = state.Run().Endpoint(id);
        replaced_logs_[id] = std::exchange(live, std::move(log));
      }
    }
    newton_previous_jumped_ = true;
    previous_jumped_ = true;  // Anderson: the next cycle gives no pair
    return true;
  }

} // end adsim namespace
