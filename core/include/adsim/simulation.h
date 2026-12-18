/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Simulation: a thin facade over one deck and its solver.
//
//   adsim::Simulation sim = adsim::Simulation::FromFile("deck.json");
//   sim.SetParameter("cycle.number_of_cycles", 5);
//   sim.SetParameter("step[Feed].time", 120.0);          // alias or ID path
//   adsim::RunResult r = sim.Run();
//   for (const auto& k : sim.KPIs()) ...                    // per cycle, per component
//   adsim::TimeSeries y = sim.Series("mole_fraction", "CarbonDioxide",
//                                    adsim::SeriesLocation::Top);
//
// Load or build a deck, set parameters through the ParameterRegistry, run, then
// read typed results. Two ways to run:
//
//   * Run(): blocking, with the full CoupledSolver (what the tests, the desktop
//     app and the Python package use). An optional progress callback is told
//     after every step and can cancel; a cheap cancel poll runs after every
//     internal solver step.
//   * Start() / Advance(ms) / Stop(): cooperative chunks with
//     CoupledSolverChuncked, for hosts that must yield (the browser worker).
//
// Results come from whichever solver ran last. They stay valid until the next
// Load*, Run or Start. The deck lives on the heap, so a Simulation can be
// moved while the solver holds a reference to the deck.

#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/kpi_history.h"  // KPIRecord
#include "adsim/solver/log.h"
#include "adsim/solver/operating_limits.h"
#include "adsim/solver/run_health.h"
#include "adsim/solver/run_layout.h"
#include "adsim/solver/model.h"
#include "adsim/objects/wall_design.h"

namespace adsim {

  enum class RunStatus {
    NotRun,      // nothing has run yet (or the deck was reloaded)
    Running,     // a chunked run is in progress
    Completed,   // every configured cycle ran without reaching CSS
    ReachedCSS,  // stopped early at cyclic steady state
    Failed,      // checks, initialisation or integration failed (see message)
    Cancelled    // a progress callback, a cancel poll or Stop() ended the run
  };

  const char* RunStatusName(RunStatus status);

  struct RunProgress {
    int cycle = 0;         // 0-based cycle that just finished a step
    int step = 0;          // 0-based step that just finished
    int total_cycles = 0;  // configured number of cycles (an upper bound: CSS may stop earlier)
    int total_steps = 0;   // steps per cycle
    double fraction = 0.0; // completed steps / (total_cycles * total_steps)
  };

  // Return false to cancel the run.
  using RunProgressCallback = std::function<bool(const RunProgress&)>;
  // Polled after every internal integrator step; return true to cancel. Must
  // be cheap.
  using CancelPoll = std::function<bool()>;

  struct RunOptions {
    // Overrides the deck's number of cycles for this run. The deck keeps its
    // own value: a run never writes the deck.
    std::optional<int> cycles;
    // Overrides the deck's CSS minimum number of cycles (css.min_cycles) for
    // this run. A warm start subtracts the cycles behind its state from it.
    std::optional<int> min_cycles;
    // Overrides the deck's relative tolerance (settings.reltol) for this run.
    std::optional<double> reltol;
    RunProgressCallback progress;
    CancelPoll cancel;
    // Solver messages up to this level are kept (Simulation::Messages) and
    // passed to on_message.
    LogLevel log_level = LogLevel::LOW;
    SolverMessageCallback on_message;
    // Called after every accepted internal step with (time, step size, error
    // norm, cycle, step) -- for diagnostics (bench_solver --trace).
    SolverMetricsCallback on_step;
    // Start this run from a state (cycle_state.h) instead of the deck's
    // initial conditions; overrides SetInitialState for this run only. The
    // state is adapted to the deck first (PrepareCycleState: remapped onto
    // other cells per layer, histories stretched onto changed step times);
    // a state that does not fit fails the run with the reason. Must outlive
    // the Run call. nullptr: the warm-start state if set, else the initial
    // conditions.
    const CycleState* initial_state = nullptr;
    // Collect the wall-clock profile of a blocking run (solver_profile.h;
    // Simulation::LastProfile). Off: every timer is a no-op. It does not
    // change the results.
    bool profile = false;
  };

  struct SolverMessage {
    LogLevel level = LogLevel::LOW;
    std::string text;
  };

  struct RunResult {
    RunStatus status = RunStatus::NotRun;
    std::string message;       // failure / completion text
    int return_code = 0;       // CoupledSolver::IntegrateCycle's return value (blocking runs)
    bool css_reached = false;
    int css_cycle = -1;        // 0-based cycle at which CSS was reached, or -1
    int cycles_run = 0;        // cycles that completed
    double wall_time_s = 0.0;
    IntegrationStats stats{};  // IDA counters (blocking runs)
    // Run-health checks (run_health.h): false when any fired. They never change
    // the status or the results; the warnings say what to look at.
    bool healthy = true;
    std::vector<RunHealthWarning> health_warnings;

    bool Ok() const { return status == RunStatus::Completed || status == RunStatus::ReachedCSS; }
  };

  // Cyclic-steady-state check for one cycle (the deck's CSS method).
  struct CSSRecord {
    int cycle = 0;
    bool converged = false;
    double error = 0.0;
    double tolerance = 0.0;
    std::string method;
    // error / tolerance: the method's own measure (the state change for
    // End-of-cycle state, the balance for the mass-balance methods, the
    // profile change for Molar Profile). The end-of-cycle state change,
    // recorded for every method, and its tolerance (End-of-cycle state only;
    // 0 for the others), and the consecutive passing cycles ending here out of
    // the number required (CSSResult).
    double state_change = 0.0;
    double state_tolerance = 0.0;
    int passing_cycles = 0;
    int required_cycles = 1;
    // Diagnostic for every method: the per-component cycle mole balance error
    // (CSSResult::balance_error; NaN when the cycle fed nothing).
    double balance_error = std::numeric_limits<double>::quiet_NaN();
    // Diagnostic (never part of the stopping rule): the estimated remaining
    // distance to the cyclic steady state, in the norm of state_change, its
    // ratio to state_tolerance and the convergence rate it came from
    // (CyclicSteadyState::EstimateDistance). NaN when not estimated; then
    // distance_note says why.
    bool distance_estimated = false;
    double convergence_rate = std::numeric_limits<double>::quiet_NaN();
    double distance = std::numeric_limits<double>::quiet_NaN();
    double distance_ratio = std::numeric_limits<double>::quiet_NaN();
    std::string distance_note;
    // Newton-Krylov acceleration only (settings.acceleration_method
    // newton_krylov): the solve made after this cycle
    // (AccelerateCyclicSteadyState::NewtonRecords). -1
    // iterations: no solve. Residuals are in the state test's norm, the start
    // first; newton_cycles are the extra cycles it ran.
    int newton_iterations = -1;
    int newton_cycles = 0;
    std::vector<double> newton_residuals;
    std::vector<int> newton_krylov_vectors;
    double floquet_multiplier = std::numeric_limits<double>::quiet_NaN();
    std::string newton_outcome;
  };

  struct TimeSeries {
    std::string variable;
    std::string component;  // empty for a bulk variable
    std::string adsorbent;  // the adsorbent's label for a per-adsorbent series, else empty
    std::string reaction;   // the reaction's name for a reaction series, else empty
    std::string unit;
    std::vector<double> time;    // [s]
    std::vector<double> values;
  };

  // Axial profiles of one variable over one step: values is row-major
  // [time][point], with rows == time.size() and cols == z.size(). A cell
  // variable has one point per bed cell, at its centre (the ghost cells that
  // carry the boundary conditions are left out); a face variable (velocity,
  // volumetric and molar flow rate, approach to fluidisation) one per face,
  // from the bottom of the column (z = 0) to the top (z = L).
  struct AxialProfile {
    std::string variable;
    std::string component;
    std::string adsorbent;  // the adsorbent's label for a per-adsorbent profile, else empty
    std::string reaction;   // the reaction's name for a reaction profile, else empty
    std::string unit;
    int cycle = 0;
    int step = 0;
    bool faces = false;          // true: z are face positions, false: cell centres
    std::vector<double> z;       // [m] from the bottom of the column
    std::vector<double> time;    // [s], absolute solver time
    std::vector<double> values;
    size_t rows = 0;
    size_t cols = 0;
  };

  // One endpoint logged by the BoundaryLog (a flow stream, or a pressure
  // boundary named "<step> Pressure Boundary Top|Bottom").
  struct StreamInfo {
    int step = 0;              // step index
    std::string step_name;
    std::string name;          // the BoundaryLog name StreamSeries takes
    size_t endpoint_id = 0;    // the endpoint's stable ID ("endpoint[<id>]" paths)
    BoundaryLocation location = BoundaryLocation::BOTTOM;
  };

  enum class SeriesLocation { Top, Bottom, Position };

  // Names accepted by Series / Profile (snake_case of the log variables, e.g.
  // "pressure", "temperature", "velocity", "mole_fraction",
  // "adsorbed_concentration") and by StreamSeries ("temperature",
  // "molar_flow_rate", "compressor_power", "pressure", "mole_fraction",
  // "molar_flow").
  std::vector<std::string> BulkVariableNames();
  std::vector<std::string> ComponentVariableNames();
  std::vector<std::string> StreamVariableNames();
  std::vector<std::string> StreamComponentVariableNames();
  // The component variables Series / Profile also give per adsorbent (their
  // `adsorbent` argument): "adsorbed_concentration",
  // "equilibrium_adsorbed_concentration", "mass_transfer_coefficient",
  // "slow_adsorbed_concentration". The aggregate (no adsorbent) is the
  // mass-weighted sum over the solids of each cell; a per-adsorbent series is
  // one solid's own value [per kg of it], 0 in the cells without it.
  std::vector<std::string> PerAdsorbentVariableNames();
  // The variables Series / Profile give per reaction (their `reaction`
  // argument): "reaction_rate", eta r of one reaction on one solid
  // [mol/(kg of that solid s)], 0 in the cells without the solid. The
  // reactions' total effect is "reaction_heat" (bulk) and "reaction_source"
  // (per component), which take no reaction.
  std::vector<std::string> ReactionVariableNames();

  // The variables Series / Profile give per degraded adsorbent and target
  // (objects/degradation.h): "degradation_rate", the rate at which the
  // activity of one target falls, sum_m r_m(T, p, q) a^n_m [1/s] at the
  // activity the run held, evaluated at the logged rows from the logged solid
  // temperature, pressure, gas composition and the adsorbent's loadings; 0 in
  // the cells without the adsorbent. Its `component` argument is the target
  // ("*" for the whole adsorbent, or a component; empty when the adsorbent
  // has one target) and `adsorbent` the solid (empty when one solid degrades).
  std::vector<std::string> DegradationVariableNames();

  // What one cycle consumed of the activity of each degradation target
  // (Simulation::Degradation). The loss of a cell is the integral over the
  // cycle of its target's rate with the activity frozen at the value the run
  // held (the KPI quadratures, integrated by IDAS at the integrator's
  // accuracy): da_j = integral of sum_m r_m(T_j, p_j, q_j) a_j^n_m dt. Each
  // step's quadratures start at zero, so the split by step is exact. Cell
  // vectors are indexed by absolute cell index (as CycleState::activity),
  // ghost and void cells and cells without the adsorbent hold 0.
  struct DegradationCycleResult {
    int cycle = -1;  // 0-based
    struct Target {
      std::size_t adsorbent = 0;            // AdsorbentID
      std::string adsorbent_label;          // its series label (SeriesAdsorbent::label)
      std::string target;                   // "*" or a component
      bool valid = false;                   // every step of the cycle has its integrals
      std::vector<double> activity;         // [-] per cell: the activity the run held
      std::vector<double> solid_mass;       // [kg] per cell: the adsorbent's solid mass
      std::vector<double> loss_per_cell;    // [-] per cell: activity lost over the cycle
      std::vector<std::vector<double>> loss_by_step;  // [step][cell]
      std::vector<double> mean_loss_by_step;          // [step]: solid-mass-weighted bed mean
      // Solid-mass-weighted bed mean of each mechanism's loss, by mechanism
      // name (" #<id>" added when two mechanisms of the adsorbent share one).
      std::map<std::string, double> loss_by_mechanism;
      double mean_loss = 0.0;               // [-] solid-mass-weighted bed mean over the cycle
      // The largest logged rate (degradation_rate) of the cycle [1/s], its
      // cell (absolute index), step and time from the cycle start [s]; -1
      // and NaN when nothing was logged.
      double peak_rate = std::numeric_limits<double>::quiet_NaN();
      int peak_cell = -1;
      int peak_step = -1;
      double peak_time = std::numeric_limits<double>::quiet_NaN();
    };
    std::vector<Target> targets;  // by adsorbent ID, then target name
  };

  // One reaction on one solid whose rate the last run logged.
  struct SeriesReaction {
    size_t id = 0;               // the reaction's ID (reaction[ID] paths)
    std::string name;            // the reaction's name: the `reaction` argument of Series / Profile
    size_t adsorbent_id = 0;     // the solid that carries it
    std::string adsorbent;       // that solid's series label (SeriesAdsorbent::label)
    std::string variable_name;   // the log name, "<reaction> Rate (<adsorbent>)"
  };

  // One adsorbent of the last run's bed, as the per-adsorbent series name it.
  struct SeriesAdsorbent {
    size_t id = 0;       // the adsorbent's deck ID
    std::string label;   // its name (" #<id>" added when two share a name): the
                         // `adsorbent` argument of Series / Profile and the
                         // bracket in the log names, "<component> Adsorbed
                         // Concentration (<label>)"
    bool logged = false; // per-adsorbent series are in the log (the bed has a
                         // mixed layer); otherwise they are read off the aggregate
  };

  // Loads a deck from JSON text in either root shape ("simulation", written by
  // SaveToString, or cereal's default "value0", written by SaveToJson). Throws
  // and leaves `data` unchanged on failure.
  void LoadFromJsonText(UserData& data, const std::string& json);

  class Simulation {
  public:
    Simulation();
    ~Simulation();
    Simulation(Simulation&&) noexcept;
    Simulation& operator=(Simulation&&) noexcept;
    Simulation(const Simulation&) = delete;
    Simulation& operator=(const Simulation&) = delete;

    static Simulation FromFile(const std::string& path);
    static Simulation FromJson(const std::string& json);

    // ---- deck -------------------------------------------------------------
    void Load(const std::string& path);
    void LoadJson(const std::string& json);
    // Replaces the deck (e.g. one built in code or from the web document).
    // The results of the previous run stay readable until the next run.
    // Throws std::logic_error during a chunked run.
    void SetData(UserData&& data);
    // Writes the deck as cereal JSON (the "value0" file format). After a run,
    // and while the deck is unchanged since that run, the file holds what the
    // run wrote into its copy of the deck (see SaveText).
    void Save(const std::string& path);
    // The deck as cereal JSON text (the "simulation" string format), as Save.
    std::string ToJson();
    // The bytes Save writes (the "value0" file format), without counting a
    // save (SimulationInfo::sim_version). After a run, while the deck is
    // unchanged since the run compiled it, this is the run's copy of the deck
    // (its endpoint summaries, resolved step times, evaluated run-time
    // expressions and Initialise fix-ups) with the deck's SimulationInfo: the
    // bytes a save after a run gave when the run wrote the deck itself.
    // Otherwise it is the deck.
    std::string SaveText() const;

    UserData& Data() { return *data_; }
    const UserData& Data() const { return *data_; }

    // Re-evaluates every expression and runs the deck checks. Returns false
    // with the reason in `error` when the deck cannot run.
    bool Check(std::string& error);

    // ---- parameters ---------------------------------------------------------
    // The registry for the current deck (rebuilt lazily after structural
    // changes made through this class; call RefreshParameters after editing
    // Data() structurally).
    ParameterRegistry& Parameters();
    void RefreshParameters();
    double GetParameter(std::string_view path);
    std::string GetParameterText(std::string_view path);
    // Numeric set; re-evaluates expressions so dependent values follow.
    void SetParameter(std::string_view path, double value);
    // Text set: an expression ("2*feed_flow", "5 [bar]"), a number, or text
    // for a String parameter. Throws std::invalid_argument when an expression
    // does not evaluate.
    void SetParameterText(std::string_view path, const std::string& text);

    // ---- run ----------------------------------------------------------------
    RunResult Run(const RunOptions& options = {});
    // Asks a blocking Run on another thread to stop after the current internal
    // step (thread-safe).
    void RequestStop();

    // Chunked run. Start() returns false (and sets the result to Failed) when
    // the deck fails its checks or the start state does not fit the deck.
    // `initial_state` starts this run from a state, as RunOptions::initial_state
    // does for a blocking run (it overrides SetInitialState for this run only;
    // nullptr: the warm-start state if set, else the initial conditions). The
    // state is adapted to the deck first (PrepareState; the note goes to the
    // messages at LogLevel::LOW) and is copied, so it need not outlive the
    // call; it may be FinalState().
    bool Start(LogLevel log_level = LogLevel::HIGH, SolverMessageCallback on_message = {},
               const CycleState* initial_state = nullptr);
    // Integrates for up to max_time_ms of wall clock. Returns the run status.
    RunStatus Advance(int max_time_ms);
    void Stop();
    bool IsRunning() const;
    double ProgressPercent() const;

    // ---- cycle state (cycle_state.h) ---------------------------------------
    // The state at the end of the last completed run (Run, RunCycle or a
    // chunked run that finished or reached CSS): the DAE vector, the endpoint
    // histories and the buffer-tank summaries, enough to restart from it.
    // Kept for the session only; it is never saved in the deck. Cleared by the
    // next run, Load* and a failed or cancelled run.
    bool HasFinalState() const { return final_state_ != nullptr; }
    // Throws std::logic_error when there is none.
    const CycleState& FinalState() const;

    // Warm start: every later run (Run, RunCycle without a state, Start)
    // starts from `state` instead of the deck's initial conditions, until
    // ClearInitialState or Load*. The deck's CSS minimum number of cycles
    // counts the cycles behind the state (CycleState::cycles), so a run from a
    // state at CSS can stop as soon as the consecutive-cycles rule holds.
    // Throws std::invalid_argument with the reason when the state does not fit
    // the deck (CheckState); the layout is checked again when the run starts.
    void SetInitialState(CycleState state);
    void ClearInitialState() { initial_state_.reset(); }
    bool HasInitialState() const { return initial_state_ != nullptr; }
    const CycleState& InitialState() const;
    // Why `state` cannot start a run of this deck, or an empty string. Checks
    // the components, layers and void regions, and the step and endpoint
    // structure. Other cell counts and step times are fine: a run adapts the
    // state (PrepareState).
    std::string CheckState(const CycleState& state);
    // The state as a run would start from it: remapped onto this deck's cells
    // per layer and with its histories stretched onto the deck's step times
    // (PrepareCycleState in cycle_state.h). `note`, when given, says what was
    // done. Throws std::invalid_argument when the state does not fit.
    CycleState PrepareState(const CycleState& state, std::string* note = nullptr);
    // The state transferred onto this deck's cells per layer (RemapCycleState
    // in cycle_state.h: a conservative per-layer remap that keeps every
    // component's inventory in every layer). Runs started from a state on
    // another grid do this themselves. Throws std::invalid_argument when the
    // state does not fit the deck.
    CycleState RemapState(const CycleState& state);

    // Runs exactly one cycle, from `from`, without changing the deck's number
    // of cycles; FinalState() is then the cycle map applied to `from`. Without
    // a state: from the last run's final state if there is one, else from the
    // warm-start state if set, else from the initial conditions -- so repeated
    // RunCycle() calls step the cycle map; options.initial_state, when set,
    // comes first. options.cycles is ignored.
    RunResult RunCycle(const RunOptions& options = {});
    RunResult RunCycle(const CycleState& from, const RunOptions& options = {});

    const RunResult& LastResult() const { return result_; }
    const std::vector<SolverMessage>& Messages() const { return messages_; }
    // The solver of the last run: the chunked one when it was chunked, the
    // blocking one otherwise (else nullptr). For diagnostics such as the
    // Jacobian statistics bench_solver prints.
    CoupledSolverChuncked* ChunkedSolver() { return chunked_.get(); }
    CoupledSolver* BlockingSolver() { return solver_.get(); }
    // Wall-clock profile of the last blocking run (RunOptions::profile); all
    // zero when it was off or there was no blocking run.
    SolverProfile LastProfile() const;

    // ---- results --------------------------------------------------------------
    bool HasResults() const;
    // The layout of the last run (run_layout.h): its cells and domain vectors
    // (cell geometry, the per-cell packing, the void cells). It is the run's
    // own layout, kept by the run's solver, so it does not follow edits to the
    // deck (or SetData) made after the run. Empty (RunLayout::Empty) before
    // the first run, after Load* or a new run's reset, and for a run that
    // stopped before its layout was built. Valid until the next run or Load*.
    RunLayout RunModel() const;
    // The equations of the last run (read-only): its full layout and the
    // state the run ended at. The run's solver owns them; the deck (Data())
    // holds no equations. nullptr before the first run and after Load* or a
    // new run's reset. Valid until the next run or Load*. For tests and
    // diagnostics; RunModel() and the logs are the stable results.
    const Equations* RunEquations() const;
    // The State of the last run (solver/state.h): the endpoint histories and
    // summaries (State::endpoints, by endpoint ID; Step::LoggedEndpoints),
    // the ramp start values, the degradation activities and the IAST and
    // reaction warm starts, as the run left them. The run's solver owns it;
    // the deck and the model hold none of these. nullptr before the first
    // run and after Load* or a new run's reset. Valid until the next run or
    // Load*.
    const State* LastRunState() const;
    // The model the last run integrated (solver/model.h): the evaluated copy
    // of the deck that Run / Start compiled, with what the run wrote into it.
    // nullptr before the first run and after Load* or a new run's reset.
    std::shared_ptr<const Model> LastModel() const { return model_; }
    // The Newton-Krylov solves of the last run, by cycle (the run's CSS
    // accelerator, CSSAccelerator::NewtonRecords); empty without a run.
    const std::map<int, NewtonKrylovRecord>& NewtonKrylovRecords() const;
    const EquationLog& Log() const;
    const BoundaryLog& Boundaries() const;
    // Logged cycle indices (0-based, ascending; old cycles are evicted beyond
    // settings.max_cycles_to_keep, or beyond the cycles the CSS check reads if
    // that is more: CyclicSteadyState::CyclesToLog).
    std::vector<int> Cycles() const;
    int LastCycle() const;  // -1 when nothing is logged
    std::vector<std::string> Components() const;
    std::vector<std::string> StepNames() const;
    std::vector<StreamInfo> Streams() const;
    // Centres of the bed cells [m] from the bottom of the column (no ghost
    // cells): the z of a cell variable's Profile.
    std::vector<double> Positions() const;
    // Cell-face positions [m], from 0 (bottom) to the column length (top):
    // the z of a face variable's Profile.
    std::vector<double> FacePositions() const;

    // KPIs of every tracked component at every cycle of the run (cycle-major),
    // not only the logged ones: a cycle still in the log is computed from it,
    // an evicted one comes from the record the solver made when the cycle
    // completed (KPIHistory, with the run's KPI configuration).
    std::vector<KPIRecord> KPIs() const;
    // KPIs of every tracked component at one cycle (-1 = the last logged one).
    // Throws std::out_of_range for a cycle that is neither logged nor recorded.
    std::vector<KPIRecord> KPIs(int cycle) const;
    // The cycles KPIs() covers: every completed cycle plus the logged ones
    // (ascending; a run stopped mid-cycle logs that cycle without completing it).
    std::vector<int> KPICycles() const;
    // The KPIs the solver recorded at the end of each completed cycle.
    const KPIHistory& KPIHistoryRecords() const;
    // The pressure each step of one cycle ended at (step_end_pressure.h), one
    // record per step in cycle order (-1 = the last logged cycle). Like
    // KPIs(cycle): a logged cycle is computed from the log, an evicted one
    // comes from the record made when it completed. Throws std::out_of_range
    // for a cycle that is neither logged nor recorded; empty without results.
    std::vector<StepEndPressure> StepEndPressures(int cycle = -1) const;
    // The deck's CSS check evaluated at every logged cycle. The consecutive-
    // cycles rule only sees logged cycles, so the earliest logged cycles can
    // show fewer passing cycles than the run counted.
    std::vector<CSSRecord> CSSHistory();
    // Pressure, wall temperature and fluidisation extremes of one cycle (-1 =
    // last) with the warnings where it leaves the wall design or lifts the bed
    // (operating_limits.h). Empty (cycle -1) without results.
    OperatingLimitsReport OperatingLimits(int cycle = -1) const;
    // The run-health measures of every completed cycle of the last run and its
    // warnings (run_health.h). Empty without a run.
    const RunHealthReport& RunHealth() const;
    // The wall's minimum thickness for its pressure design (wall_design.h).
    // Evaluates the deck's expressions first.
    WallDesignResult WallDesign();

    // Time series of a log variable at one point of the bed over one cycle
    // (-1 = last), concatenated across its steps, with time measured from the
    // start of that cycle. `component` is required for component variables and
    // must be empty for bulk ones. z [m] (from the bottom of the column) is
    // used with SeriesLocation::Position. Top and Bottom are the physical
    // boundary values (bed_series.h): for pressure, temperature and mole
    // fraction the endpoint's logged value where the step has an endpoint at
    // that end (at an inlet, the feed composition and temperature or the set
    // pressure; at an outlet, the bed-end face value; the same as
    // StreamSeries), otherwise, and for every other variable, the face value.
    // `adsorbent` (a label of SeriesAdsorbents(), or a deck ID as text) gives
    // that adsorbent's own series of a PerAdsorbentVariableNames() variable;
    // empty gives the aggregate. `reaction` (a reaction's name or its ID as
    // text, SeriesReactions()) is required for a ReactionVariableNames()
    // variable and refused for the others; `adsorbent` then picks the solid
    // when the reaction is on more than one. A reaction rate has no
    // boundary value: Top and Bottom give the last and first packed cell.
    TimeSeries Series(const std::string& variable, const std::string& component = {},
                      SeriesLocation where = SeriesLocation::Top, double z = 0.0, int cycle = -1,
                      const std::string& adsorbent = {}, const std::string& reaction = {}) const;
    // Axial profiles of a log variable over one step of one cycle (-1 = last).
    AxialProfile Profile(const std::string& variable, const std::string& component = {},
                         int cycle = -1, int step = 0, const std::string& adsorbent = {},
                         const std::string& reaction = {}) const;
    // Sorbent degradation per cycle (DegradationCycleResult) of one logged
    // cycle (-1 = the last). Empty targets for a deck without degradation
    // mechanisms (or a run without the KPI quadratures). Read from the step
    // integrals the solver keeps for the logged cycles, so it is cheap; the
    // peak comes from the logged rows. Throws like Series for a cycle that
    // is not logged.
    DegradationCycleResult Degradation(int cycle = -1) const;
    // The same for every logged cycle (ascending).
    std::vector<DegradationCycleResult> DegradationCycles() const;

    // The reactions whose rates the last run logged (empty without results
    // or without reactions).
    std::vector<SeriesReaction> SeriesReactions() const;
    // The adsorbents of the last run's bed with their series labels (empty
    // without results).
    std::vector<SeriesAdsorbent> SeriesAdsorbents() const;
    // A boundary-stream log variable over one step of one cycle (-1 = last).
    // Time is measured from the start of the step.
    TimeSeries StreamSeries(int step, const std::string& stream, const std::string& variable,
                            const std::string& component = {}, int cycle = -1) const;
    // The same, addressing the endpoint by its stable ID (StreamInfo::endpoint_id).
    TimeSeries EndpointSeries(size_t endpoint_id, const std::string& variable,
                              const std::string& component = {}, int cycle = -1) const;

    // Writes the equation log as CSV files into `directory`.
    void SaveLogs(const std::string& directory) const;

  private:
    void ResetResults();
    // The deck the last run integrated (its model's copy), else the deck.
    // Results that depend on the run's state read it.
    const UserData& RunDeck() const { return model_ ? model_->Deck() : *data_; }
    // Compiles the deck for a run (model_) and records its fingerprint.
    void CompileModel();
    // Calls `write` with the deck a save writes (see SaveText).
    void WriteDeckToSave(const std::function<void(const UserData&)>& write) const;
    // Run from `start` (nullptr: initial conditions).
    RunResult RunFrom(const RunOptions& options, const CycleState* start);
    int ResolveCycle(int cycle) const;
    // The adsorbent ID named by `adsorbent` (a label of SeriesAdsorbents() or
    // a deck ID); throws std::invalid_argument when it names none.
    size_t ResolveAdsorbent(const std::string& adsorbent) const;
    // The logged reaction named by `reaction` (name or ID) on `adsorbent`
    // (optional when only one solid carries it); throws std::invalid_argument.
    SeriesReaction ResolveReaction(const std::string& reaction, const std::string& adsorbent) const;
    // The degraded adsorbent and target named by `adsorbent` and `target`
    // (either may be empty when it is unambiguous); throws std::invalid_argument.
    std::pair<std::size_t, std::string> ResolveDegradationTarget(const std::string& adsorbent,
                                                                 const std::string& target) const;
    // degradation_rate of (adsorbent, target) at the logged rows of one step:
    // one value per cell of each row [1/s]; empty when the step is not logged.
    VariableLogEntry DegradationRateEntry(int cycle, int step, std::size_t adsorbent, const std::string& target) const;

    std::unique_ptr<UserData> data_;
    // The model the last (or running) run integrates: compiled from data_ by
    // Run / Start. Results read it; data_ is never written by a run.
    std::shared_ptr<const Model> model_;
    // The deck's saved content (all but SimulationInfo) when model_ was
    // compiled: a save writes the run's copy only while the deck still has it.
    std::string model_fingerprint_;
    std::unique_ptr<ParameterRegistry> registry_;
    std::unique_ptr<CoupledSolver> solver_;
    std::unique_ptr<CoupledSolverChuncked> chunked_;
    RunResult result_;
    std::vector<SolverMessage> messages_;
    LogLevel chunked_log_level_ = LogLevel::HIGH;
    SolverMessageCallback chunked_on_message_;
    std::unique_ptr<CycleState> final_state_;
    // The (prepared) state the chunked run started from, and its cycles.
    std::unique_ptr<CycleState> chunked_start_;
    int chunked_start_cycles_ = 0;
    std::unique_ptr<CycleState> initial_state_;
  };

}  // namespace adsim
