/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Lifetime runs: the sorbent's activity (objects/degradation.h) advanced over
// the plant life, many cycles at a time, with the degrading adsorbents
// replaced on a rule.
//
//   adsim::Simulation sim = adsim::Simulation::FromFile("deck.json");
//   adsim::LifetimeResult life = adsim::RunLifetime(sim);
//   for (const auto& e : life.epochs) ...     // activity, CSS KPIs, loss
//   life.yearly.product_kg["CarbonDioxide"];  // per year of operation
//   life.kpis["productivity_life"];
//
// The activity is not a DAE unknown: each run holds it constant. The driver
// alternates between a cyclic steady state (CSS) at a fixed activity and an
// EPOCH of many cycles over which the activity moves:
//
//   * Solve the CSS at the current activity a_j (warm, from the last state).
//     Simulation::Degradation gives each cell's loss L_j over one cycle.
//   * Per cell and mechanism m of order n_m, C_jm = L_jm / a_j^n_m. Over dN
//     cycles at that CSS, da_j/dN = -sum_m C_jm a_j^n_m: integrated exactly
//     for one order (a <- a exp(-C dN) for n = 1, the closed form otherwise),
//     by RK4 when the orders differ. An expression that names `a` has no
//     separable order: its loss is held constant over the epoch (n = 0).
//     When a target's mechanisms have different orders, a cell's loss is
//     split between them by their bed-mean shares (the quadratures give the
//     per-mechanism loss only as a bed mean).
//   * dN is the largest number of cycles for which no cell's activity moves
//     by more than LifetimeSettings::max_activity_change (delta), the epoch
//     lasts at most max_epoch_years of operation, and it ends on a
//     replacement time and on the horizon.
//   * Heun (the default): advance with C(start), solve the CSS at the
//     predicted activity, advance again with (C(start) + C(end)) / 2. The
//     difference between the two predictions is the error estimate; an epoch
//     whose estimate exceeds delta / 10 is rejected and dN halved. Explicit:
//     advance with C(start) only.
//   * The CSS at the epoch's end activity starts the next epoch.
//
// Time is operating time: t = N t_cycle / (operating seconds per year), with
// cost.operating_days_per_year x 86400 s per year; the cycle time comes from
// each CSS (pressure-ended steps can change it), averaged over the epoch.
// The horizon is cost.plant_life_years.
//
// Replacement (one rule for every degrading adsorbent of the bed; an
// adsorbent without mechanisms is never replaced):
//   interval   every cost.adsorbent_replacement_years;
//   threshold  when the solid-mass-weighted bed-mean activity of any target
//              falls below LifetimeSettings::capacity_threshold (the epoch is
//              shortened to end at the predicted crossing);
//   none       never.
// A replacement resets the replaced adsorbents' activities to the fresh fill
// (the activities of the first CSS: the deck's initial activities) and
// re-solves the CSS warm from the last state. With the interval rule every
// life equals the first (to the CSS tolerance), so later lives are copied
// from the first (LifetimeOptions::reuse_lives) instead of simulated.
//
// The lifetime totals integrate each epoch's per-cycle product and energy by
// the trapezoid between its start and end CSS. The Simulation keeps the
// results of the last CSS solve.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "adsim/objects/user_data.h"  // LifetimeSettings
#include "adsim/simulation.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/emissions.h"
#include "adsim/solver/kpi_history.h"  // KPIRecord

namespace adsim {

  // Activity per adsorbent ID, target ("*" or a component) and absolute cell
  // (the layout of CycleState::activity).
  using ActivityProfile = std::map<std::size_t, std::map<std::string, std::vector<double>>>;

  const char* LifetimeReplacementRuleName(LifetimeReplacementRule rule);  // "interval", "threshold", "none"
  const char* LifetimeIntegratorName(LifetimeIntegrator integrator);      // "explicit", "heun"

  // What one cycle at a CSS produced, for the lifetime totals.
  struct LifetimeCycleTotals {
    double cycle_time = 0.0;                      // [s]
    std::map<std::string, double> product_kg;     // per tracked component: net product per cycle [kg]
    std::map<std::string, double> electrical_J;   // per tracked component: compressor and pump work per cycle [J]
    std::map<std::string, double> thermal_J;      // per tracked component: heat supplied per cycle [J]
    std::map<std::string, double> cooling_J;      // per tracked component: heat removed per cycle [J]
  };

  struct LifetimeEpoch {
    int life = 0;                  // 0-based fill of the sorbent
    double t_start_years = 0.0;    // operating years
    double t_end_years = 0.0;
    std::int64_t cycle_start = 0;  // operating cycles before the epoch
    std::int64_t cycles = 0;       // dN
    double cycle_time = 0.0;       // [s] at the start CSS
    bool replacement_before = false;  // the sorbent was replaced at t_start_years
    bool copied = false;           // copied from the first life (interval rule)
    ActivityProfile activity;      // at the epoch start
    ActivityProfile activity_end;  // at the epoch end (before any replacement)
    // Solid-mass-weighted bed-mean activity by "<adsorbent label>/<target>"
    // at the start and the end.
    std::map<std::string, double> mean_activity;
    std::map<std::string, double> mean_activity_end;
    std::vector<KPIRecord> kpis;   // the CSS KPIs at the start
    DegradationCycleResult loss;   // per cycle, at the start CSS
    LifetimeCycleTotals start;     // per cycle at the start CSS
    LifetimeCycleTotals end;       // per cycle at the end CSS
    // Integrator diagnostics: the error estimate (Heun; 0 explicit), the
    // rejected tries, the CSS solves and their cycles, and the wall time.
    double error_estimate = 0.0;
    int rejections = 0;
    int css_solves = 0;
    int css_cycles = 0;
    bool css_reached = true;       // every solve of the epoch reached the CSS
    double wall_time_s = 0.0;
  };

  struct LifetimeReplacement {
    double t_years = 0.0;
    int life = 0;  // the fill that was taken out (0-based)
    // The bed-mean activity per "<adsorbent label>/<target>" of the fill
    // taken out, and their minimum.
    std::map<std::string, double> mean_activity;
    double min_mean_activity = std::numeric_limits<double>::quiet_NaN();
    bool copied = false;
  };

  // Per year of operation (year k covers [k-1, k); the last may be partial).
  // An epoch that crosses a year boundary is split pro rata to time.
  struct LifetimeYearly {
    std::vector<int> years;  // 1, 2, ...
    std::vector<double> operating_years;                         // the operating time in each year (< 1 in a partial last year)
    std::map<std::string, std::vector<double>> product_kg;      // per tracked component
    std::map<std::string, std::vector<double>> electrical_J;    // per tracked component
    std::map<std::string, std::vector<double>> thermal_J;       // per tracked component
    std::map<std::string, std::vector<double>> cooling_J;       // per tracked component: heat removed
    std::vector<int> replacements;
    // Time-weighted bed-mean activity per "<adsorbent label>/<target>".
    std::map<std::string, std::vector<double>> mean_activity;

    // ---- Lifetime cost (CostEstimator::CalculateLifetimeCostBasis), per
    // tracked component, for the whole plant (vessel_count x train_count).
    // C_y = annual_fixed x operating_years_y + electricity of electrical_J_y
    //       + fill_cost x replacements_y                                [£]
    // m_y = product_kg_y x units                                         [kg]
    // cost_per_kg_cumulative[y]              = sum_{k<=y} C_k d_k / sum_{k<=y} m_k d_k,
    //                                          d_k = (1 + cost.discount_rate)^-k
    // cost_per_kg_cumulative_undiscounted[y] = sum_{k<=y} C_k / sum_{k<=y} m_k
    // The ratios are NaN while the cumulative product is not positive.
    std::map<std::string, std::vector<double>> cost;                                  // C_y [£]
    std::map<std::string, std::vector<double>> cost_per_kg_cumulative;                // [£/kg]
    std::map<std::string, std::vector<double>> cost_per_kg_cumulative_undiscounted;   // [£/kg]

    // ---- Net CO2 removal (solver/emissions.h, ComputeLifetimeEmissions), per
    // tracked component (defined for CarbonDioxide only), for the whole plant.
    // m_net,y = m_y (1 - f_ts) - f_el E_el,y - f_th E_th,y - f_c E_c,y
    //           - sum_A f_A M_A,y                                         [kg]
    // The first fill and the construction term are a year-0 emission
    // (LifetimeResult::emissions.year0_kg), not in net_removal_kg.
    // ncrc_cumulative[y]              = sum_{k<=y} C_k d_k / (sum_{k<=y} m_net,k d_k - year0)
    // ncrc_cumulative_undiscounted[y] = sum_{k<=y} C_k / (sum_{k<=y} m_net,k - year0)
    // NaN while the cumulative net removal is not positive, and every column
    // NaN when the net removal is undefined (LifetimeResult::emissions).
    std::map<std::string, std::vector<double>> net_removal_kg;                // m_net,y [kg]
    std::map<std::string, std::vector<double>> ncrc_cumulative;               // [£/kg]
    std::map<std::string, std::vector<double>> ncrc_cumulative_undiscounted;  // [£/kg]
  };

  struct LifetimeResult {
    RunStatus status = RunStatus::NotRun;
    std::string message;
    LifetimeSettings settings;            // as run (after the options' overrides)
    double horizon_years = 0.0;           // cost.plant_life_years
    double interval_years = 0.0;          // cost.adsorbent_replacement_years (interval rule)
    double operating_seconds_per_year = 0.0;
    // The degrading adsorbents' targets: "<adsorbent label>/<target>", and
    // each label's adsorbent ID and target.
    std::vector<std::string> targets;
    std::map<std::string, std::pair<std::size_t, std::string>> target_keys;
    std::vector<std::string> components;  // the tracked components
    std::vector<LifetimeEpoch> epochs;
    std::vector<LifetimeReplacement> replacements;
    LifetimeYearly yearly;
    // Lifetime totals (ratios of totals over the horizon), NaN when undefined:
    //   productivity_life     [kg/(kg s)]  product / (adsorbent mass x operating time)
    //   energy_per_kg_life    [J/kg]       electrical energy / product
    //   thermal_per_kg_life   [J/kg]       heat supplied / product
    //   product_kg            [kg]         product over the horizon
    //   for the first tracked component, and as "<component>.<name>" for each;
    //   sorbent_used_kg       [kg]         the first fill plus the degrading adsorbents of each replacement
    //   replacements          [-]
    //   mean_capacity_at_replacement [-]   mean over the replacements of the fill's lowest bed-mean activity
    //   operating_years, cycles             the horizon in operating years and cycles
    //   cost_per_kg_life               [£/kg]  discounted levelised cost: sum_y C_y d_y / sum_y m_y d_y
    //   cost_per_kg_life_undiscounted  [£/kg]  sum_y C_y / sum_y m_y
    //   (the last values of the yearly cumulative series; per component as
    //   "<component>.<name>", NaN when the plant makes no product). With no
    //   degradation and constant production both equal the static LCOC
    //   (CostEstimator::CalculateCost).
    //   net_removed_kg_life            [kg]    sum over the years (year 0 included) of m_net,y
    //   net_removal_efficiency_life    [-]     net_removed_kg_life / product over the horizon
    //   ncrc_life                      [£/kg]  sum_y C_y d_y / sum_y m_net,y d_y (year 0 undiscounted)
    //   ncrc_life_undiscounted         [£/kg]  sum_y C_y / sum_y m_net,y
    //   (solver/emissions.h; NaN when the net removal is undefined, and the
    //   NCRC values NaN when the net removal is not positive).
    std::map<std::string, double> kpis;
    // The emission factors the net removal lacks, why it is undefined, the
    // excluded boundary terms and the year-0 emission.
    LifetimeEmissions emissions;
    // Cost of the run.
    int lives_simulated = 0;
    int lives_copied = 0;
    int css_solves = 0;
    int css_cycles = 0;       // cycles integrated by every CSS solve
    int rejected_epochs = 0;
    double wall_time_s = 0.0;
    // Solves that stopped at the deck's number of cycles before the CSS, and
    // the run-health warnings of the solves (once per check).
    std::vector<std::string> notes;
    // The first CSS solve (the fresh sorbent: the first epoch's start, whose
    // KPIs are epochs[0].kpis): its operating limits (Simulation::
    // OperatingLimits of its last cycle), its run-health warnings and whether
    // it reached the CSS. An optimiser holds a lifetime candidate to its
    // operating limits with these. Empty until that solve finishes.
    OperatingLimitsReport first_solve_limits;
    std::vector<RunHealthWarning> first_solve_health;
    bool first_solve_css = false;

    bool Ok() const { return status == RunStatus::Completed; }
  };

  struct LifetimeProgress {
    double t_years = 0.0;
    double horizon_years = 0.0;
    int epochs = 0;
    int css_solves = 0;
    double fraction = 0.0;
  };

  struct LifetimeOptions {
    // Overrides of the deck's LifetimeSettings (unset: the deck's).
    std::optional<LifetimeReplacementRule> replacement_rule;
    std::optional<LifetimeIntegrator> integrator;
    // > 0: every epoch has this many cycles (shorter only to end on a
    // replacement or the horizon), with no activity-change limit and no
    // rejection. 1 is the coupled model with a one-cycle lag.
    std::int64_t fixed_cycles = 0;
    // Interval rule: copy the first life instead of simulating the others.
    bool reuse_lives = true;
    // The most epochs before the run fails (a guard against a stall).
    int max_epochs = 100000;
    // Solver messages up to this level go to on_message.
    LogLevel log_level = LogLevel::LOW;
    SolverMessageCallback on_message;
    // Called after every epoch; return false to cancel.
    std::function<bool(const LifetimeProgress&)> progress;
  };

  // A lifetime run in cooperative chunks (as Simulation::Start / Advance /
  // Stop), for hosts that must yield. The Simulation must outlive it and
  // must not run anything else meanwhile.
  class Lifetime {
  public:
    explicit Lifetime(Simulation& sim, LifetimeOptions options = {});
    ~Lifetime();
    Lifetime(const Lifetime&) = delete;
    Lifetime& operator=(const Lifetime&) = delete;

    // False (and a Failed result) when the deck does not evaluate or has no
    // horizon.
    bool Start();
    // Integrates for up to about max_time_ms of wall clock (a CSS solve that
    // is in progress yields at its chunk boundaries). Returns the status:
    // Running until the horizon, then Completed (or Failed / Cancelled).
    RunStatus Advance(int max_time_ms);
    void Stop();
    bool IsRunning() const;
    double ProgressPercent() const;
    const LifetimeResult& Result() const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

  // The blocking run: Start, then Advance until it ends.
  LifetimeResult RunLifetime(Simulation& sim, const LifetimeOptions& options = {});

  // The yearly cost columns of `yearly` (cost, cost_per_kg_cumulative and
  // cost_per_kg_cumulative_undiscounted, per component) from its product,
  // electrical energy, operating time and replacements, on the cost basis of
  // CostEstimator::CalculateLifetimeCostBasis. Year y is discounted by
  // (1 + discount_rate)^-y.
  void ComputeLifetimeCost(LifetimeYearly& yearly, const std::vector<std::string>& components,
                           const CostEstimator::LifetimeCostBasis& basis, double discount_rate);

  // The activity of one cell after dN cycles from a0 with the per-cycle
  // coefficients C_m and activity orders n_m (da/dN = -sum_m C_m a^n_m,
  // clipped at 0): the closed form when every order is equal, RK4 otherwise.
  double AdvanceActivity(double a0, const std::vector<double>& C, const std::vector<double>& n, double dN);

}  // namespace adsim
