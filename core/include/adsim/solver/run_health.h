/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Run-health checks: cheap tests after every cycle of a run for symptoms of a
// run that completes but should not be trusted (a model or numerics error, a
// grid or tolerance the deck cannot carry). They never stop a run or change
// its status or results; they add structured warnings
// (RunResult::health_warnings, RunResult::healthy) and the solver logs each
// once at the end of the run (LogLevel::LOW).
//
//  * MOLE_FRACTION_SUM: the largest |sum_i y_i - 1| over the cycle's logged
//    times and the column's cells (packed and void cells; the logged total
//    mole fraction). Every component balance is solved for its own mole
//    fraction, so nothing forces the sum to 1: it drifts when a scheme or a
//    source does not conserve the gas composition.
//  * MASS_BALANCE_STUCK: the cycle mole balance of a component
//    (CycleMassBalanceError, kpi_history.h; the quadrature balance, else the
//    trapezoid one) is large and has stopped falling while the end-of-cycle
//    state change (CyclicSteadyState::EndOfCycleStateChange) is already
//    small. The balance compares the moles through the endpoints with the
//    change of the column inventory, so a conservative run closes it on every
//    cycle up to the integration error; one that stays open as the run
//    settles is a model error, not slow convergence. The rule, at cycle k:
//    the state change at k is at most kStuckStateChange, and over the
//    kStuckWindow cycles ending at k every |balance| exceeds kStuckBalance
//    and the balance fell by less than (1 - kStuckRate) per cycle:
//    (|e_k| / |e_(k-W+1)|)^(1 / (W - 1)) >= kStuckRate. Needs the KPI
//    quadratures (IDASettings::kpi_quadratures_, on by default): without
//    them the column inventory is not recorded and the check is skipped.
//  * STEP_RETRIES: the integrator rejected too many attempts in a cycle:
//    (error-test failures + nonlinear convergence failures + the solver's own
//    step recoveries, IntegrationStats::recovered_steps) / accepted internal
//    steps above kStepRetryRatio, over a cycle of at least kStepRetryMinSteps
//    accepted steps.
//  * REACTION_STIFF: the integrator's step collapsed at a reacting cell. In
//    one cycle step, kReactionStiffMinSteps accepted steps shorter than
//    kReactionStiffStep had their largest weighted local error in a cell
//    that carries a reaction, or the step failed while that held for its
//    last step. The warning names the reaction and the component whose
//    near-zero mole fraction drives it: of the components the cell's
//    reactions raise to a power below 1 (IReactionRate::MinExponent: an
//    unbounded derivative at zero, or an unbounded rate below 0), the one
//    with the smallest mole fraction, else the participant with the smallest
//    mole fraction; and of the reactions that involve it, the one with the
//    largest rate in that cell, named as the count crosses the threshold
//    (the mole fraction quoted is the component's smallest over the cells
//    that carry the reaction at that moment). Typical cause: a reaction
//    that relaxes far faster than the flow, started from a bed without its
//    products. The value is the number of such steps in the cycle step; it
//    is counted in the step and reported at once, also when the run then
//    fails (unlike the checks above, which run as each cycle completes).
//  * SUPERSATURATION: a component's partial pressure passed its saturation
//    pressure, which the model does not handle: there is no condensation, the
//    gas keeps the supersaturated mole fraction, no latent heat is released,
//    and the GAB / GAB-Young / cubic-Langmuir kinds continue past their range.
//    The measure is the relative saturation S = y_i P / p_sat,i(T), the
//    largest over the cycle's logged times, the column's cells (packed and
//    void) and the components with a saturation curve
//    (SaturationPressure, isotherm.h) that are below their critical
//    temperature at T (above T_c nothing condenses). It is taken twice: at
//    the gas temperature (the gas itself is supersaturated) and at the wall
//    temperature (the cold-wall measure: in the axial model every cell
//    touches the wall, and vapour condenses on a wall below its dew point
//    even when the bulk gas is not saturated). The warning fires when either
//    passes kSupersaturation; its value is the gas measure when the gas itself
//    is supersaturated, else the wall measure, and its message names the measure, the component, the cell (and its height), the step
//    and the time.
//    A component whose condensation is modelled (condensation.holdup or
//    condensation.wall_film on for it) is not judged on these two measures:
//    the condensation model removes the excess at a finite rate, so its gas
//    is above saturation wherever liquid forms. It is judged instead on the
//    gas measure at the end of each step (the last logged time), against
//    kSupersaturationCondensing: the gas still above saturation then means
//    the condensation rate does not keep up. The reported per-cycle measures
//    supersaturation_gas and supersaturation_wall still cover every
//    component.
//  * LIQUID_HOLDUP: the liquid hold-up on the solid (condensation.holdup)
//    grew past what the model can carry: it does not drain, does not reduce
//    the gas void and does not block adsorption. Two measures over the
//    cycle's logged times and the packed cells: (a) L / L_max, with L_max
//    the condensation.holdup.max_holdup leaf or, at 0 (auto), the pore
//    volume the adsorbed phase does not fill, (1 - eb) ep rho_L,sat(T) -
//    rho_b q of the condensing component, floored at 0; and (b) the liquid
//    volume fraction of the bed's void, L / rho_L,sat(T) / et. T is the solid
//    temperature. The warning fires when (a) passes kLiquidHoldupRatio or
//    (b) passes kLiquidVolumeFraction; its value is the measure that passed,
//    (a) first, and its message names the measure, the component, the cell,
//    the step and the time. Only for a deck with the hold-up on.
//  * ENERGY_BALANCE: the cycle energy balance of the column, bed plus wall
//    (CycleEnergyBalance, kpi_history.h: the enthalpy through the endpoints,
//    the heat exchanged and the heats of adsorption and condensation against
//    the change of the energy stored in the gas, solid, adsorbed phase, wall
//    and liquid), is large and has stopped falling while the end-of-cycle
//    state change is already small: the stuck rule of MASS_BALANCE_STUCK with
//    kEnergyBalance in place of kStuckBalance. The energy balances are solved
//    in temperature form (rho Cp u dT/dz), not as a conservative enthalpy
//    balance, so the closure measures how far the discretised balances are
//    from conserving energy: a coarse grid or a steep front opens it, and an
//    energy source the closure does not see (a model error) keeps it open.
//    Needs the KPI quadratures; skipped in an isothermal run and for a deck
//    with reactions (NaN).
//  * END_PRESSURE_NOT_REACHED: a step that ends on a pressure
//    (StepEndCondition) ran to its maximum time (the step time) without its
//    watched pressure reaching the end pressure. The step's length is then
//    the maximum time, not the result the deck asks for, and the cycle time,
//    the KPIs and the CSS follow from that cap. The solver reports it as the
//    step ends (OnEndPressureMissed); unlike the checks above it is not a
//    measure against a threshold: its value is the watched pressure at the
//    step's end and its threshold the end pressure [Pa]. The warning keeps
//    the last cycle that missed (and counts the cycles), so a target missed
//    only while the run starts up names an early cycle.
//
// No check depends on how many cycles of series and profiles the log keeps
// (settings.max_cycles_to_keep).
//
// Each code gives at most one warning per run, at the cycle where its value
// was largest. The thresholds come from the engine's own decks (every example
// deck and paper case is silent with margin); docs/run-health.md lists the
// measured distribution. Each warning has a switch, settings.warn_<code in
// lower case> (warning_settings.h); a switched-off check is not reported and
// does not make the run unhealthy.

#include <limits>
#include <string>
#include <vector>

namespace adsim {

  class UserData;
  class Equations;
  class EquationLog;
  struct BoundaryLog;
  struct IntegrationStats;

  enum class RunHealthCheck {
    MoleFractionSum,
    MassBalanceStuck,
    StepRetries,
    ReactionStiff,
    Supersaturation,
    LiquidHoldup,
    EnergyBalance,
    EndPressureNotReached
  };

  // The codes, in RunHealthCheck order.
  inline constexpr const char* kRunHealthCodeList[] = {
    "MOLE_FRACTION_SUM",
    "MASS_BALANCE_STUCK",
    "STEP_RETRIES",
    "REACTION_STIFF",
    "SUPERSATURATION",
    "LIQUID_HOLDUP",
    "ENERGY_BALANCE",
    "END_PRESSURE_NOT_REACHED"
  };
  const char* RunHealthCode(RunHealthCheck check);

  // Relative saturation of a component, partial_pressure / p_sat(T) [-]
  // (SaturationPressure, isotherm.h). NaN when the component cannot condense
  // at T: no saturation curve in the component table, or T at or above its
  // critical temperature. Used by SUPERSATURATION and by the start-of-run
  // check SupersaturationWarnings (deck_warnings.h).
  double RelativeSaturation(const std::string& component, double partial_pressure, double T);

  // Thresholds (see the header comment and docs/run-health.md).
  struct RunHealthThresholds {
    static constexpr double kMoleFractionSum = 1e-3;      // max |sum y - 1| [-]
    static constexpr int kStuckWindow = 5;                // cycles
    static constexpr double kStuckBalance = 2e-3;         // |cycle mole balance| [mol/mol]
    static constexpr double kStuckStateChange = 1e-3;     // end-of-cycle state change [-]
    static constexpr double kStuckRate = 0.9;             // per-cycle ratio of |balance|
    static constexpr double kStepRetryRatio = 0.25;        // rejected attempts per accepted step
    static constexpr long kStepRetryMinSteps = 50;        // accepted steps in the cycle
    static constexpr double kReactionStiffStep = 1e-4;    // accepted step size [s]
    static constexpr long kReactionStiffMinSteps = 100;   // such steps in one cycle step
    static constexpr double kSupersaturation = 1.0;       // relative saturation y P / p_sat [-]
    // Relative saturation in the gas at the end of a step [-], for a component
    // whose condensation is modelled (hold-up or wall film on): the model
    // brings the gas back to saturation, so more than this at the end of a
    // step means the condensation rate does not keep up.
    static constexpr double kSupersaturationCondensing = 1.05;
    static constexpr double kLiquidHoldupRatio = 1.0;     // L / L_max [-]
    // Liquid volume fraction of the bed's void, L / rho_L / et [-]. A stated
    // threshold, to be tuned against measured in-bed condensation.
    static constexpr double kLiquidVolumeFraction = 0.01;
    // |cycle energy balance| [-] (CycleEnergyBalance, kpi_history.h), with the
    // stuck rule of MASS_BALANCE_STUCK (kStuckWindow, kStuckStateChange,
    // kStuckRate). The shipped decks give at most 1.3e-3 once their state has
    // settled (Vysyaraju 2024; docs/run-health.md); an inert bed with a 50 K
    // inlet step gives 1e-2 on 40 cells.
    static constexpr double kEnergyBalance = 1e-2;
  };

  struct RunHealthWarning {
    RunHealthCheck check = RunHealthCheck::MoleFractionSum;
    std::string code;                 // kRunHealthCodeList entry
    double value = 0.0;               // the measure (see the header comment)
    double threshold = 0.0;           // the threshold it passed
    int cycle = -1;                   // 0-based cycle; -1 for the run as a whole
    int step = -1;                    // 0-based step index; -1 when not one step
    std::string step_name;
    std::string component;            // MASS_BALANCE_STUCK: the component; REACTION_STIFF: the near-zero one;
                                      // SUPERSATURATION: the supersaturated one;
                                      // LIQUID_HOLDUP: the condensing one
    std::string reaction;             // REACTION_STIFF: the reaction's name
    std::vector<std::string> suspects;  // what to look at first
    std::string hint;                 // what to try
    std::string message;              // one line for the log ("Warning: ...")
  };

  // The measures of one completed cycle (kept for every cycle of the run).
  struct RunHealthCycle {
    int cycle = 0;
    double mole_fraction_sum_error = std::numeric_limits<double>::quiet_NaN();  // max |sum y - 1|
    int mole_fraction_sum_step = -1;
    double state_change = std::numeric_limits<double>::quiet_NaN();  // NaN: not available
    // Per component (RunHealthReport::components order): the cycle mole
    // balance (quadrature, else trapezoid); NaN when not available.
    std::vector<double> mass_balance_error;
    long steps = 0;                   // accepted internal steps
    long rejected = 0;                // error-test + convergence failures + recoveries
    // SUPERSATURATION: the largest relative saturation y P / p_sat at the gas
    // and at the wall temperature; NaN when no component can condense.
    double supersaturation_gas = std::numeric_limits<double>::quiet_NaN();
    double supersaturation_wall = std::numeric_limits<double>::quiet_NaN();
    // SUPERSATURATION for the components whose condensation is modelled
    // (condensation.holdup or condensation.wall_film on): the largest relative
    // saturation at the gas temperature at the last logged time of a step;
    // NaN when no such component can condense.
    double supersaturation_step_end = std::numeric_limits<double>::quiet_NaN();
    // LIQUID_HOLDUP: the largest L / L_max and the largest liquid volume
    // fraction L / rho_L,sat / et over the packed cells; NaN without a hold-up.
    double liquid_holdup_ratio = std::numeric_limits<double>::quiet_NaN();
    double liquid_volume_fraction = std::numeric_limits<double>::quiet_NaN();
    // ENERGY_BALANCE: the cycle energy balance of the column (quadrature
    // endpoint enthalpy); NaN when not available (no quadratures, an
    // isothermal run, a deck with reactions).
    double energy_balance_error = std::numeric_limits<double>::quiet_NaN();
  };

  struct RunHealthReport {
    std::vector<std::string> components;
    std::vector<RunHealthCycle> cycles;
    std::vector<RunHealthWarning> warnings;
    bool Healthy() const { return warnings.empty(); }
  };

  // Collects the measures cycle by cycle and turns them into warnings. The
  // solvers own one per run.
  class RunHealthMonitor {
  public:
    // Starts a run of `data` (clears everything).
    void Begin(const UserData& data);
    // After a cycle completes (before the CSS check stops the run), with the
    // integrator counters at the cycle's start and end (their recovered_steps
    // is the run statistics' count, so the warning and the stats agree).
    void OnCycle(const UserData& data, const Equations& equations, const EquationLog& eq_log,
                 const BoundaryLog& b_log, int cycle, const IntegrationStats& at_start,
                 const IntegrationStats& at_end);
    // At the start of every cycle step (resets the REACTION_STIFF count).
    void OnStepStart();
    // After an accepted step shorter than kReactionStiffStep, or a step that
    // failed (failed = true), in a run with reactions: the cell and the
    // mole-fraction component (empty for another variable) of the largest
    // weighted local error of that step (SolverData::LargestLocalErrorLocation),
    // the step size h [s] and the time t [s] within the cycle step.
    void OnShortStep(const UserData& data, const Equations& equations, int cycle, int step, double t,
                     double h, int cell, const std::string& component, bool failed);
    // After a step that ends on a pressure (StepEndCondition) reached its
    // maximum time without crossing its end pressure: `pressure` is the
    // watched pressure at the step's end [Pa], `direction` the crossing the
    // step waited for (+1 rising, -1 falling). END_PRESSURE_NOT_REACHED.
    void OnEndPressureMissed(const UserData& data, int cycle, int step, double pressure, int direction);
    const RunHealthReport& Report() const { return report_; }

  private:
    void Offer(RunHealthWarning w);
    RunHealthReport report_;
    long short_steps_ = 0;          // REACTION_STIFF count in the current cycle step
    bool reaction_named_ = false;   // REACTION_STIFF offered in the current cycle step
    int end_pressure_misses_ = 0;   // END_PRESSURE_NOT_REACHED: step ends that missed, over the run
  };

} // namespace adsim
