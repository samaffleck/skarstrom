/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once 

// STL includes
#include <atomic>
#include <functional>
#include <optional>
#include <set>
#include <string>
#include <chrono>

// adsim includes
#include "adsim/objects/user_data.h"
#include "adsim/solver/run_context.h"
#include "adsim/solver/log.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/run_health.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/model.h"

// SUNDIALS includes
#include <ida/ida.h>
#include <nvector/nvector_serial.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_band.h>
#include <sunlinsol/sunlinsol_band.h>
#include <sunnonlinsol/sunnonlinsol_newton.h>


namespace adsim {

  enum class LogLevel {
    LOW,      // Essential: init, cycle start, CSS, failures, completion, statistics
    MEDIUM,   // Detailed: per-step progress, CSS convergence metrics, acceleration
    HIGH      // Diagnostic: IDA step counts, per-step wall-clock time
  };

  static const char* LogLevelList[] = { "Low", "Medium", "High" };

  // Callback for solver messages: (level, message)
  using SolverMessageCallback = std::function<void(LogLevel, const std::string&)>;

  struct IntegrationStats {
    long int num_steps = 0;
    long int num_res_evals = 0;
    long int num_nonlin_iters = 0;
    long int num_err_test_fails = 0;
    long int num_conv_fails = 0;
    long int num_lin_res_evals = 0; // residual evals spent building the DQ Jacobian
    long int num_jac_evals = 0;
    long int num_lin_setups = 0;
    // Recoverable IDA failures (error-test, convergence, residual or linear
    // solver failures, too much work) that the engine's step retry absorbed:
    // one per retry, so a step retried twice counts 2. Not an IDA counter.
    long int recovered_steps = 0;
  };

  enum class SolverStatus {
    NOT_STARTED,      // Solver hasn't been started yet
    IN_PROGRESS,      // Solver is running (chunk completed, more work to do)
    COMPLETED,        // All cycles completed successfully
    FAILED,           // Solver encountered an error
    AT_CSS
  };

  class ChunkStatus {
  public:
    bool IsActive() const { return active; }
    bool IsStepInitialised() const { return step_initialised; }
    double GetStartTime() const { return step_start_time; }
    double GetEndTime() const { return step_end_time; }
    SolverStatus GetStatus() const { return status; }
    const std::string& GetMessage() const { return message; }

    std::string GetFlagMessage() const noexcept { 
      switch(ida_flag) {
        case IDA_SUCCESS:
          return "Solver completed successfully. ";
        case IDA_TSTOP_RETURN:
          return "Solver reached stop time. ";
        case IDA_ROOT_RETURN:
          return "Solver found a root. ";
        case IDA_WARNING:
          return "Solver warning. ";
        case IDA_TOO_MUCH_WORK:
          return "Solver failed: too much work (exceeded maximum number of steps). ";
        case IDA_TOO_MUCH_ACC:
          return "Solver failed: too much accuracy requested. ";
        case IDA_ERR_FAIL:
          return "Solver failed: error test failure. ";
        case IDA_CONV_FAIL:
          return "Solver failed: convergence test failure (may indicate initial condition calculation failure). ";
        case IDA_LINIT_FAIL:
          return "Solver failed: linear solver initialization failure (may occur during initial condition calculation). ";
        case IDA_LSETUP_FAIL:
          return "Solver failed: linear solver setup failure (may occur during initial condition calculation). ";
        case IDA_LSOLVE_FAIL:
          return "Solver failed: linear solver solve failure (may occur during initial condition calculation). ";
        case IDA_RES_FAIL:
          return "Solver failed: residual function failure (may occur during initial condition calculation). ";
        case IDA_REP_RES_ERR:
          return "Solver failed: repeated residual function errors. ";
        case IDA_RTFUNC_FAIL:
          return "Solver failed: rootfinding function failure. ";
        case IDA_CONSTR_FAIL:
          return "Solver failed: constraint violation (may indicate initial condition calculation failure). ";
        case IDA_FIRST_RES_FAIL:
          return "Solver failed: residual function failed at first call (may indicate initial condition calculation failure). ";
        case IDA_LINESEARCH_FAIL:
          return "Solver failed: line search failure (may indicate initial condition calculation failure). ";
        case IDA_NO_RECOVERY:
          return "Solver failed: no recovery possible (may occur during initial condition calculation). ";
        case IDA_NLS_INIT_FAIL:
          return "Solver failed: nonlinear solver initialization failure. ";
        case IDA_NLS_SETUP_FAIL:
          return "Solver failed: nonlinear solver setup failure. ";
        case IDA_NLS_FAIL:
          return "Solver failed: nonlinear solver failure. ";
        case IDA_MEM_NULL:
          return "Solver failed: memory is NULL. ";
        case IDA_MEM_FAIL:
          return "Solver failed: memory allocation failure. ";
        case IDA_ILL_INPUT:
          return "Solver failed: illegal input (may occur during initial condition calculation with bad icopt, tout1, or id). ";
        case IDA_NO_MALLOC:
          return "Solver failed: memory not allocated. ";
        case IDA_BAD_EWT:
          return "Solver failed: bad error weight vector (may occur during initial condition calculation). ";
        case IDA_BAD_K:
          return "Solver failed: bad value of k. ";
        case IDA_BAD_T:
          return "Solver failed: bad value of t. ";
        case IDA_BAD_DKY:
          return "Solver failed: bad derivative vector. ";
        case IDA_VECTOROP_ERR:
          return "Solver failed: vector operation error. ";
        case IDA_CONTEXT_ERR:
          return "Solver failed: context error. ";
        case IDA_UNRECOGNIZED_ERROR:
          return "Solver failed: unrecognized error. ";
        default:
          return "Solver failed. ";
      }
    }

    void Activate() {
      status = SolverStatus::IN_PROGRESS;
      cycle_index = 0;
      step_index = 0;
      active = true;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
      ida_flag = IDA_SUCCESS;
    }

    void StepInitialised(double t_start, double t_final) { 
      step_initialised = true; 
      step_start_time = t_start;
      step_end_time = t_final;
    }

    void Failed(const std::string& message_, int flag) {
      status = SolverStatus::FAILED;
      message = message_;
      cycle_index = 0;
      step_index = 0;
      active = false;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
      ida_flag = flag;
    }

    void Interupt() {
      status = SolverStatus::NOT_STARTED;
      message = "Solver interupted. ";
      cycle_index = 0;
      step_index = 0;
      active = false;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
    }

    void Completed(const std::string& message_, int flag) {
      status = SolverStatus::COMPLETED;
      message = message_;
      cycle_index = 0;
      step_index = 0;
      active = false;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
      ida_flag = flag;
    }

    void ReachedCSS(int at_cycle, int flag) {
      status = SolverStatus::AT_CSS;
      message = "Cyclic steady state reached at cycle " + std::to_string(at_cycle + 1);
      cycle_index = 0;
      step_index = 0;
      active = false;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
      ida_flag = flag;
    }

    void CycleComplete() {
      cycle_index++;
      step_index = 0;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
    }

    void StepComplete() {
      step_index++;
      step_initialised = false;
      step_start_time = 0.0;
      step_end_time = 0.0;
    }
    
    int GetCycleIndex() const { return cycle_index; }
    int GetStepIndex() const { return step_index; }

  private:
    std::string message; 
    double step_start_time = 0.0;
    double step_end_time = 0.0;
    int cycle_index = 0;
    int step_index = 0; 
    int ida_flag = 0;
    bool active = false;
    bool step_initialised = false;
    SolverStatus status = SolverStatus::NOT_STARTED;
  };

  class SolverData {
  public:
    SolverData();
    ~SolverData();
    // Owns raw SUNDIALS handles; copying would double-free them.
    SolverData(const SolverData&) = delete;
    SolverData& operator=(const SolverData&) = delete;

    // (Re)allocates the integrator. Safe to call repeatedly: anything left from
    // a previous Initialise is released first.
    // `equations` are the run's equations (UserData::Initialise built them);
    // the caller owns them (CoupledSolver), and they must outlive the run.
    int Initialise(UserData& user_data, Equations& equations, std::string& error_message);
    int Reinitialise(UserData& user_data, Equations& equations);
    // The RunContext of `user_data` and `equations` that this integrator
    // passes to IDA as its user data (every residual, Jacobian, root and
    // quadrature callback receives it). Created on the first call, re-bound
    // when `user_data` or `equations` is another object; its address does not
    // change while this SolverData lives. Initialise binds it. Its RunState is
    // State().
    RunContext& BindRunContext(UserData& user_data, Equations& equations);
    // The run state of this integrator (run_state.h): the step start time,
    // the residual time and error, the profile and the Jacobian builder. It
    // lives as long as this SolverData; every RunContext it binds refers to it.
    RunState& State() { return run_state_; }
    const RunState& State() const { return run_state_; }
    // Validate a CSS-acceleration re-seed (the current values of `equations`,
    // the run's equations) in a throwaway integrator, then commit it to the
    // live integrator only if it re-initialises and integrates cleanly for
    // probe_dt seconds. The throwaway integrator evaluates the same equations
    // (they cannot be copied), and their values are restored from the live
    // integrator afterwards. Returns true if committed (state re-seeded),
    // false if rejected (the live integrator is left untouched and
    // `equations` are restored from it). Precondition: the live integrator is
    // at the cycle boundary and has NOT been re-initialised. On commit,
    // `equations` hold IDA's consistent IC (from IDACalcIC). If the live
    // re-initialisation itself fails, the integrator is restarted from
    // the pre-reseed state and false is returned. If `reason` is given it
    // receives why a re-seed was rejected (empty on commit).
    bool ValidateAndCommitReseed(UserData& user_data, Equations& equations, double probe_dt,
                                 std::string* reason = nullptr);
    // Test hook: make the next ValidateAndCommitReseed treat its live IDACalcIC
    // as failed (after the scratch validation passed), to exercise the commit
    // path's fallback. Cleared after one use; never set in production.
    void FailNextReseedCommitForTesting() { fail_next_reseed_commit_for_testing_ = true; }
    double GetTime() const;
    int SetStopTime(double t_final);
    int OneStep(double t_final, double& t_curr);
    // Sets IDA's initial step size hin [s]. IDA only reads hin on the first
    // internal step after IDAInit/IDAReInit (nst == 0); later it is ignored.
    int SetInitStep(double h);

    // How PrepareStepRetry set up a retry after a recoverable IDA failure.
    struct StepRetry {
      bool retry = false;     // false: re-entering IDASolve cannot change the outcome
      bool restarted = false; // true: re-initialised at the current point with hin = h
      bool consistent_ic = false; // true: the restart also recomputed a consistent IC
      double h = 0.0;         // step size the retry attempts first [s] (0 = IDA's estimate)
    };
    // Prepares the integrator to retry after IDASolve returned the recoverable
    // failure `flag`. Before the first accepted step (nst == 0) IDA restarts
    // from hin, so the integrator is re-initialised at the (unchanged) current
    // point with hin = half the failed step, clamped to min_step; no retry is
    // offered once a step-size failure already sits at the min_step floor.
    // After an accepted step IDA ignores hin: re-entering IDASolve continues
    // from IDA's own (already reduced) step with a fresh failure budget, so
    // nothing is changed. A step-size failure that has reached the floor there
    // instead restarts the integrator from a consistent initial condition at
    // the last accepted point (RestartFromConsistentIC), with hin = init_step,
    // which discards a history that cannot cross a discontinuity.
    // Every offered retry (retry == true) counts one recovered step in
    // GetStatistics().recovered_steps.
    StepRetry PrepareStepRetry(int flag, double min_step);

    // SUNDIALS error messages. The constructor replaces the context's default
    // error handler (which prints to stderr) with one that hands each message
    // to the sink, formatted "<function>: <message>", and keeps the latest one.
    // The solvers point the sink at their log (LogLevel::HIGH) and quote the
    // latest message when they report a recovered or failed step.
    void SetMessageSink(std::function<void(const std::string&)> sink) { message_sink_ = std::move(sink); }
    // The latest SUNDIALS message since the last call (empty if none); clears it.
    std::string TakeLastMessage();
    // Step size IDA used for its first step since the last IDAInit/IDAReInit.
    double GetActualInitStep() const;
    // Notifies the custom Jacobian (if any) that a new cycle step begins.
    void OnStepStart(int cycle_index) { if (custom_jacobian_) jacobian_.OnStepStart(cycle_index); }
    // Starts a new cycle step at the current point (the end of the previous
    // step, whose boundary conditions have just been replaced): restarts IDA
    // with fresh history and hin = init_step (RestartFromConsistentIC), so the
    // first step of every cycle step starts small instead of inheriting the
    // previous step's step size. Without it, a step whose forcing is a short
    // pulse at its start (a valve or a connected stream replaying a fast
    // blowdown) could be stepped over in one step: the boundary condition's
    // algebraic jump is out of the error test (IDASettings::suppress_alg_),
    // the implicit step samples the forcing only at its end, where the pulse
    // has died away, and so whether the step resolved the pulse hung on the
    // length of the previous step's last, tstop-clipped, step. If the
    // consistent IC fails, IDA restarts from the unchanged end-of-step point
    // instead (still with fresh history and hin). Does nothing before the
    // first accepted step since the last (re)initialisation. Returns true if
    // the integrator was restarted.
    bool RestartForNewStep();

    // ---- A step that ends on a pressure (StepEndCondition) ----
    // Arms IDA's root finder for the step's end condition (the bed-end face
    // pressure minus the target, crossing in the condition's direction), or
    // disarms it when the step has no active condition. A deck without end
    // conditions never calls the root finder. Call after RestartForNewStep:
    // `equations` then hold the step's start, from which AUTO picks the
    // direction. Returns +1 (rising), -1 (falling) or 0 (no condition).
    int ArmEndCondition(const Step& step, UserData& user_data, Equations& equations);
    // After OneStep returned IDA_ROOT_RETURN at t_root (y_ / yp_ hold the
    // interpolated state there): re-initialises IDA at t_root, so GetTime(),
    // the quadratures and the next step all start from the crossing, and
    // disarms the root finder. Returns false if the re-initialisation fails.
    bool StopAtRoot(double t_root);
    // The bed-end face pressure [Pa] of a state: the mean of the ghost and
    // the end cell, as the endpoint logs record it.
    static double BedEndPressure(const Equations& state, BoundaryLocation location);
    // The pressure [Pa] of the packed cell at a bed end (the end cell of
    // DomainVectors::bed_cell_indices: no ghost, no void cell), as the
    // step-end pressures (step_end_pressure.h) measure the bed.
    static double EndCellPressure(const Equations& state, BoundaryLocation location);
    // The pressure a step's end condition watches: BedEndPressure at its
    // FACE point, EndCellPressure at its END_CELL point.
    static double WatchedPressure(const Equations& state, const StepEndCondition& end);
    // Loads IDA's current state into `equations`, with all derived fields
    // updated.
    void Unpack(UserData& user_data, Equations& equations);
    // Loads IDA's interpolated state at time t (which must lie within the last
    // accepted step) into `equations`, with all derived fields updated.
    bool UnpackInterpolated(UserData& user_data, Equations& equations, double t);
    IntegrationStats GetStatistics() const;

    // Convergence monitoring (valid after at least one accepted step).
    double GetLastStep() const;   // size of the last internal step [s]
    double GetErrorNorm() const;  // WRMS norm of IDA's estimated local error
    // Which state entry dominates IDA's weighted local error estimate (the
    // variable limiting the step size), as "<name> @ cell <i>".
    std::string DescribeLargestLocalError(const Equations& state) const;
    // The cell and the mole-fraction component (empty for any other
    // variable) of that entry; false when not available (no accepted step
    // yet, or IDA's internal Jacobian, whose layout is not kept).
    bool LargestLocalErrorLocation(int& cell, std::string& component) const;
    long int GetNumSteps() const; // cumulative internal steps taken
    const BandedJacobian& GetJacobian() const { return jacobian_; }
    // True when a band audit found a coupling outside the probed matrix band
    // (IDASettings::band_from_probe_) and the band is not yet the full reach.
    bool BandNeedsWidening() const;
    // Rebuilds the band matrix and linear solver at the full 2 neq reach and
    // restarts the integrator from the current point (RestartFromConsistentIC).
    bool WidenBand(UserData& user_data, Equations& equations);
    bool BandWidened() const { return band_widened_; }
    sunindextype BandUpper() const { return band_mu_; }
    sunindextype BandLower() const { return band_ml_; }

    // Observer of every IDAReInit, for the forward-sensitivity prototype
    // (cycle_sensitivity.h): Before runs ahead of IDAReInit (IDA's history,
    // and so the sensitivities at t, are still available), After right
    // after it (where IDASensReInit must go, ahead of the IDACalcIC that
    // follows a step switch). A non-zero return from After fails the
    // re-initialisation. Null (the default) leaves every run untouched.
    struct ReInitObserver {
      virtual ~ReInitObserver() = default;
      virtual void BeforeReInit(void* ida_mem, double t) = 0;
      virtual int AfterReInit(void* ida_mem, double t) = 0;
    };
    void SetReInitObserver(ReInitObserver* observer) { reinit_observer_ = observer; }
    // Re-initialises IDA at its current (last accepted) point with fresh
    // history: algebraic derivatives zeroed, then IDACalcIC (IDA_YA_YDP_INIT)
    // and IDAGetConsistentIC into y_ / yp_ and the state. Returns false (the
    // integrator is then unusable) if any of these fail.
    bool RestartFromConsistentIC();
    // ---- KPI quadratures (kpi_quadrature.h) ----
    // True when the integrator carries the KPI quadrature states
    // (IDASettings::kpi_quadratures_).
    bool QuadraturesActive() const { return yQ_ != nullptr; }
    const KpiQuadratureLayout& QuadratureLayout() const { return quad_layout_; }
    // Starts the integrals of a new cycle step from zero at the current point.
    // Call right after RestartForNewStep.
    void BeginQuadratureStep();
    // The integrals since the last BeginQuadratureStep, at IDA's current time,
    // into `out` (resized to the layout). False when the quadratures are off.
    bool StepQuadratures(std::vector<double>& out) const;

    // Raw integrator handles, for the same prototype only.
    // The run's relative tolerance in place of settings.reltol (empty: the
    // deck's). Set before Initialise (RunOverrides::reltol); a run never
    // writes the deck's value.
    void SetRelativeTolerance(std::optional<double> reltol) { reltol_override_ = reltol; }
    double RelativeTolerance(const IDASettings& settings) const {
      return reltol_override_ ? *reltol_override_ : static_cast<double>(settings.reltol);
    }

    void* IdaMemory() const { return ida_mem_; }
    N_Vector StateVector() const { return y_; }
    N_Vector DerivativeVector() const { return yp_; }
    N_Vector IdVector() const { return id_; }
    N_Vector AbsTolVector() const { return abstol_vec_; }

  private:
    // The root finder is armed for a step's end condition.
    bool end_condition_armed_ = false;
    // StopAtRoot re-initialised IDA (nst = 0) at a step's end: the next
    // RestartForNewStep must still restart from a consistent IC.
    bool restart_after_root_ = false;

    // Releases the IDA memory, N_Vectors, band matrix and linear solver and
    // nulls every handle. Idempotent. Does not touch the SUNContext.
    void Free();
    // Restores hin to the configured initial step (0 = IDA's own estimate).
    // Called before every IDAReInit so a retry's reduced hin cannot leak into a
    // later re-initialisation.
    void ResetInitStep(const IDASettings& settings);
    // The configured initial step (0 = IDA's own estimate).
    double GetInitStepSetting() const;
    // IDAReInit at time t from y_ / yp_, first adding IDA's counters (which
    // IDAReInit zeroes) to stats_carry_ so GetStatistics stays cumulative.
    int ReInit(double t);
    // IDA's own counters since the last IDAInit / IDAReInit.
    IntegrationStats IdaCounters() const;
    // KPI quadratures: integrals since the last IDAQuadInit / IDAQuadReInit
    // at time t (zero before the first step since then).
    void CurrentQuadratures(double t, std::vector<double>& out) const;

    // Owns the SUNContext. Declared first so it is destroyed last: every
    // SUNDIALS object below (including those held by jacobian_) is created
    // against it and must be released while it is still alive.
    struct ContextOwner {
      SUNContext ctx = nullptr;
      ContextOwner() { SUNContext_Create(SUN_COMM_NULL, &ctx); }
      ~ContextOwner() { if (ctx) SUNContext_Free(&ctx); }
      ContextOwner(const ContextOwner&) = delete;
      ContextOwner& operator=(const ContextOwner&) = delete;
    };
    ContextOwner context_;
    SUNContext sunctx_ = context_.ctx;  // non-owning alias
    void* ida_mem_ = nullptr;
    N_Vector y_ = nullptr;
    N_Vector yp_ = nullptr;
    N_Vector id_ = nullptr;
    N_Vector abstol_vec_ = nullptr;
    N_Vector ewt_ = nullptr;   // scratch: error weights (for GetErrorNorm)
    N_Vector ele_ = nullptr;   // scratch: estimated local errors
    N_Vector y_interp_ = nullptr;   // scratch: interpolated state for fill-in logging
    N_Vector yp_interp_ = nullptr;
    SUNMatrix A_ = nullptr;
    SUNLinearSolver LS_ = nullptr;
    BandedJacobian jacobian_;
    // The run state (State()); run_state_.jacobian points to jacobian_ while
    // a custom Jacobian is installed (Initialise, Free).
    RunState run_state_;
    // IDA's user data (BindRunContext).
    std::optional<RunContext> run_context_;
    // Half-bandwidths of A_ and the full 2 neq reach (see Initialise / WidenBand).
    sunindextype band_mu_ = 0;
    sunindextype band_ml_ = 0;
    sunindextype band_reach_ = 0;
    bool band_widened_ = false;
    bool custom_jacobian_ = false;
    bool fail_next_reseed_commit_for_testing_ = false;
    // IDA's counters accumulated over the re-initialisations of this run.
    IntegrationStats stats_carry_{};
    long int recovered_steps_ = 0;   // retries offered by PrepareStepRetry this run
    std::function<void(const std::string&)> message_sink_;
    std::string last_message_;
    static void OnSundialsError(int line, const char* func, const char* file, const char* msg,
                                SUNErrCode code, void* data, SUNContext ctx);
    ReInitObserver* reinit_observer_ = nullptr;
    // KPI quadratures. IDAReInit restarts IDAS's quadrature history too, so
    // ReInit folds the integrals reached so far into quad_carry_ and restarts
    // them from zero (IDAQuadReInit); a step's integrals are quad_carry_ plus
    // IDAS's current ones.
    N_Vector yQ_ = nullptr;
    mutable N_Vector yQ_tmp_ = nullptr;
    KpiQuadratureLayout quad_layout_{};
    std::vector<double> quad_carry_;
    std::optional<double> reltol_override_;

  };

  // Callback: (cycle_index, step_index, total_cycles, total_steps)
  using SolverProgressCallback = std::function<void(int, int, int, int)>;

  // Per-step convergence metrics: (sim_time, dt, error_norm, cycle_index, step_index)
  using SolverMetricsCallback = std::function<void(double, double, double, int, int)>;

  class CoupledSolver {
  public:
    explicit CoupledSolver(UserData& data);
    int IntegrateCycle(Cycle& cycle, bool verbose = false);
    void PrintStatistics() const;
    IntegrationStats GetStatistics() const { return solver_data_.GetStatistics(); }
    const BandedJacobian& GetJacobian() const { return solver_data_.GetJacobian(); }
    const SolverData& GetSolverData() const { return solver_data_; }
    std::string DescribeLargestLocalError() const { return solver_data_.DescribeLargestLocalError(equations_); }
    // The equations of the run (UserData::Initialise builds them at the start
    // of every IntegrateCycle): after a run, its layout and its final state.
    // The deck does not hold them.
    const Equations& GetEquations() const { return equations_; }
    // The run state of the integrator (run_state.h), e.g. the residual error
    // that the failure log did not take.
    const RunState& GetRunState() const { return solver_data_.State(); }
    // Wall-clock profile of the most recent IntegrateCycle (solver_profile.h);
    // all zero unless profiling is on (SetProfiling).
    const SolverProfile& GetProfile() const { return solver_data_.State().profile; }
    // Collects the wall-clock profile in the next IntegrateCycle calls (off by
    // default; RunOptions::profile).
    void SetProfiling(bool on) { solver_data_.State().profile.enabled = on; }

    void SetProgressCallback(SolverProgressCallback cb) { progress_callback_ = std::move(cb); }
    void SetMessageCallback(SolverMessageCallback cb) { message_callback_ = std::move(cb); }
    void SetMetricsCallback(SolverMetricsCallback cb) { metrics_callback_ = std::move(cb); }
    void SetLogLevel(LogLevel level) { log_level_ = level; }

    void RequestStop() { stop_requested_ = true; }
    bool IsStopRequested() const { return stop_requested_; }

    // Starts the next IntegrateCycle from `state` (a CycleState taken at a
    // cycle boundary) instead of the deck's initial conditions: its DAE vector
    // replaces the initial conditions before IDA's consistent-IC solve, and its
    // endpoint histories and buffer-tank summaries replace the ones a run
    // starts without. A state that does not fit the deck fails the run with the
    // reason (CycleStateIncompatibility / CycleStateLayoutMismatch). nullptr
    // (the default) starts from the initial conditions. The pointee must
    // outlive the IntegrateCycle call.
    void SetInitialState(const CycleState* state) { initial_state_ = state; }

    // CSS outcome of the most recent IntegrateCycle call: the 0-based cycle index
    // at which cyclic steady state was reached (the run stops there, so it may be
    // before number_of_cycles_ - 1), or -1 if the run did not reach CSS.
    int GetCSSCycleIndex() const { return css_cycle_index_; }
    bool ReachedCSS() const { return css_cycle_index_ >= 0; }

    // Overrides of deck values for the next IntegrateCycle (RunOverrides,
    // solver/model.h): the number of cycles, the CSS minimum number of cycles
    // and the relative tolerance. The deck is not written.
    void SetOverrides(const RunOverrides& overrides) { overrides_ = overrides; }
    const RunOverrides& GetOverrides() const { return overrides_; }

    // The run's CSS accelerator. IntegrateCycle copies the deck's
    // acceleration settings into it and forgets the previous run's data; a
    // cycle map set here (Newton-Krylov) is kept. After the run it holds the
    // run's Newton-Krylov records.
    CSSAccelerator& Accelerator() { return accelerator_; }
    const CSSAccelerator& Accelerator() const { return accelerator_; }

    void SaveLogs(const std::string& directory = "Results") const { equation_log_.SaveToFile(directory); }
    const EquationLog& GetLog() const { return equation_log_; }
    const BoundaryLog& GetBoundaryLog() const { return boundary_log_; }
    // KPIs of every completed cycle of the run (the logs keep only the last
    // max_cycles_to_keep cycles; this keeps every cycle's KPIs).
    const KPIHistory& GetKPIHistory() const { return kpi_history_; }
    const CSSHistory& GetCSSHistory() const { return css_history_; }
    // Run-health measures and warnings of the most recent run (run_health.h).
    const RunHealthReport& GetRunHealth() const { return run_health_.Report(); }
    // Cycles that started from a state moved by CSS acceleration (a committed
    // re-seed) in the most recent run. The CSS distance diagnostic leaves them
    // out of its window (CyclicSteadyState::EstimateDistance).
    const std::set<int>& GetJumpCycles() const { return jump_cycles_; }
    EquationLog ExtractLog() { return std::move(equation_log_); }
    BoundaryLog ExtractBoundaryLog() { return std::move(boundary_log_); }

  private:
    bool Initialise(Step& first_step, std::string& error_message);
    int IntegrateStep(Step& step, bool verbose = false, int cycle_index = 0, int step_index = 0);
    void Log(Step& step, double t_curr, int step_index, int cycle_index);
    void LogMessage(LogLevel level, const std::string& msg);

    UserData& user_data_;
    // The run's equations (RunContext::Eq). Not moved or copied while the
    // solver lives: they hold pointers into themselves.
    Equations equations_;
    SolverData solver_data_;
    EquationLog equation_log_;
    BoundaryLog boundary_log_;
    KPIHistory kpi_history_;
    CSSHistory css_history_;  // the CSS check of every cycle (the log keeps only the last few)
    RunHealthMonitor run_health_;
    std::set<int> jump_cycles_;
    std::set<std::string> css_untested_logged_;  // components already reported as untested by the CSS balance
    SolverProgressCallback progress_callback_;
    SolverMessageCallback message_callback_;
    SolverMetricsCallback metrics_callback_;
    LogLevel log_level_ = LogLevel::LOW;
    std::atomic<bool> stop_requested_{false};
    int css_cycle_index_ = -1;
    const CycleState* initial_state_ = nullptr;
    double cycle_start_time_ = 0.0;  // solver time at the start of the running cycle [s]
    RunOverrides overrides_;
    CSSAccelerator accelerator_;
  };

  class CoupledSolverChuncked {
  public:
    explicit CoupledSolverChuncked(UserData& data);
    void Integrate(int max_time_ms);
    void Stop();
    void Start();

    void SetMessageCallback(SolverMessageCallback cb) { message_callback_ = std::move(cb); }
    void SetLogLevel(LogLevel level) { log_level_ = level; }

    // Starts the next Start() from `state` instead of the deck's initial
    // conditions, as CoupledSolver::SetInitialState does for a blocking run:
    // its DAE vector, endpoint histories and buffer-tank summaries are applied
    // in Start(), and a state that does not fit the deck fails Start with the
    // reason. The CSS minimum number of cycles counts the cycles behind the
    // state (CycleState::cycles) for this run. nullptr (the default) starts
    // from the initial conditions. The pointee must outlive the Start call.
    void SetInitialState(const CycleState* state) { initial_state_ = state; }

    // As CoupledSolver::SetOverrides and CoupledSolver::Accelerator.
    void SetOverrides(const RunOverrides& overrides) { overrides_ = overrides; }
    const RunOverrides& GetOverrides() const { return overrides_; }
    CSSAccelerator& Accelerator() { return accelerator_; }
    const CSSAccelerator& Accelerator() const { return accelerator_; }

    bool IsActive() const { return status_.IsActive(); }
    ChunkStatus GetStatus() const { return status_; }
    double GetProgressPercent() const;

    void SaveLogs(const std::string& directory = "Results") const { equation_log_.SaveToFile(directory); }
    const EquationLog& GetLog() const { return equation_log_; }
    const BoundaryLog& GetBoundaryLog() const { return boundary_log_; }
    // KPIs of every completed cycle of the run (the logs keep only the last
    // max_cycles_to_keep cycles; this keeps every cycle's KPIs).
    const KPIHistory& GetKPIHistory() const { return kpi_history_; }
    const CSSHistory& GetCSSHistory() const { return css_history_; }
    // Cumulative integrator counters of the run so far, the same ones a blocking
    // run reports in RunResult::stats (CoupledSolver::GetStatistics), including
    // recovered_steps. Valid while the run is active and after it ends.
    IntegrationStats GetStatistics() const { return solver_data_.GetStatistics(); }
    // The run state of the integrator (run_state.h).
    const RunState& GetRunState() const { return solver_data_.State(); }
    // The equations of the run (built in Start): after a run, its layout and
    // its final state. The deck does not hold them.
    const Equations& GetEquations() const { return equations_; }
    // Run-health measures and warnings of the most recent run (run_health.h).
    const RunHealthReport& GetRunHealth() const { return run_health_.Report(); }
    // Cycles that started from a state moved by CSS acceleration (a committed
    // re-seed) in the most recent run. The CSS distance diagnostic leaves them
    // out of its window (CyclicSteadyState::EstimateDistance).
    const std::set<int>& GetJumpCycles() const { return jump_cycles_; }
    EquationLog ExtractLog() { return std::move(equation_log_); }
    BoundaryLog ExtractBoundaryLog() { return std::move(boundary_log_); }

  private:
    // bool Initialise(Step& first_step, std::string& error_message);
    void Log(Step& step, double t_curr, int step_index, int cycle_index);
    void ProcessStep(int max_time_ms);
    bool InitialiseStep();
    void LogMessage(LogLevel level, const std::string& msg);
    // Emit the end-of-run wall-clock line plus IDA statistics (mirrors the
    // non-chunked CoupledSolver). Called once when the run reaches CSS, finishes,
    // or fails.
    void LogRunSummary(bool success);

    UserData& user_data_;
    // The run's equations (RunContext::Eq). Not moved or copied while the
    // solver lives: they hold pointers into themselves.
    Equations equations_;
    SolverData solver_data_;
    EquationLog equation_log_;
    BoundaryLog boundary_log_;
    KPIHistory kpi_history_;
    CSSHistory css_history_;  // the CSS check of every cycle (the log keeps only the last few)
    RunHealthMonitor run_health_;
    IntegrationStats cycle_stats_start_{};
    std::set<int> jump_cycles_;
    std::set<std::string> css_untested_logged_;  // components already reported as untested by the CSS balance
    ChunkStatus status_;

    SolverMessageCallback message_callback_;
    LogLevel log_level_ = LogLevel::LOW;

    // Timing state for HIGH-level diagnostics. A step spans multiple chunks, so
    // the start markers are captured once (in InitialiseStep) and read back when
    // the step completes (in ProcessStep). run_wall_start_ times the whole run.
    std::chrono::steady_clock::time_point run_wall_start_{};
    std::chrono::steady_clock::time_point step_wall_start_{};
    long int ida_steps_before_step_ = 0;
    // Column inventory at the start of the current step (step mole balance).
    std::vector<double> step_inventory_start_;
    ColumnEnergy step_energy_start_;  // ... and its stored energy (step energy balance)
    const CycleState* initial_state_ = nullptr;
    double cycle_start_time_ = 0.0;  // solver time at the start of the running cycle [s]
    int end_direction_ = 0;          // the running step's end condition (ArmEndCondition)
    // CycleState::cycles of the state the active run started from (0: cold).
    int start_cycles_ = 0;
    bool warm_ = false;
    RunOverrides overrides_;
    CSSAccelerator accelerator_;
  };

} // end adsim namespace
