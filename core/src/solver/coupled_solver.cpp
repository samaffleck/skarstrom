/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/log.h"
#include "adsim/solver/ida_settings.h"
#include "adsim/solver/deck_warnings.h"
#include "adsim/solver/operating_limits.h"
#include "adsim/solver/kpi_quadrature.h"
#include <idas/idas.h>
#include <chrono>
#include <optional>
#include <sstream>
#include <iomanip>

namespace adsim {

  namespace {
    // Half-bandwidth that covers every residual coupling in the cell-major
    // banded layout (neq unknowns per cell). Cross-variable couplings reach
    // one cell (|i - j| < 2 neq). The WENO / van Leer face stencils reach two
    // cells, and their interior faces are rescaled over the components
    // (RescaleInteriorMoleFractionFaces), so a mole-fraction
    // residual also reads the other mole fractions two cells away: that adds
    // at most (number of components - 1) to 2 neq.
    sunindextype BandReach(const UserData& user_data, const Equations& equations) {
      const auto neq = static_cast<sunindextype>(equations.GetEquations().size());
      const auto n_comp = static_cast<sunindextype>(user_data.fluid.components_.size());
      const bool high_order = user_data.settings.advection_scheme_ != AdvectionScheme::Upwind;
      return 2 * neq + ((high_order && n_comp > 1) ? n_comp - 1 : 0);
    }

    // One line describing a CSS check for the solver log, e.g.
    // "End-of-cycle state, error 8.9e-03 / 2.0e-05, balance 3.4e-03, 0 of 3 cycles, ...".
    std::string DescribeCSSDistance(const CSSResult& r);
    std::string DescribeCSSResult(const CSSResult& r) {
      std::ostringstream ss;
      ss << r.method_name << std::scientific << std::setprecision(2)
         << ", error " << r.error << " / " << r.tolerance;
      if (r.state_tolerance > 0.0 && r.error != r.state_change)
        ss << ", state change " << r.state_change << " / " << r.state_tolerance;
      else if (!(r.state_tolerance > 0.0) && std::isfinite(r.state_change))
        ss << ", state change " << r.state_change;
      if (std::isfinite(r.balance_error) && r.error != r.balance_error)
        ss << ", balance " << r.balance_error;
      ss << ", " << r.passing_cycles << " of " << r.required_cycles
         << (r.required_cycles == 1 ? " cycle" : " cycles");
      ss << ", " << DescribeCSSDistance(r);
      return ss.str();
    }

    // The remaining-distance diagnostic, e.g. "est. distance to CSS 3.10e-04
    // (15.5 x tolerance, rate 0.95)" or "est. distance to CSS: not estimated
    // (not a monotone decay)".
    std::string DescribeCSSDistance(const CSSResult& r) {
      std::ostringstream ss;
      if (!r.distance_estimated) {
        ss << "est. distance to CSS: not estimated (" << r.distance_note << ")";
        return ss.str();
      }
      ss << "est. distance to CSS " << std::scientific << std::setprecision(2) << r.distance;
      ss << std::defaultfloat << std::setprecision(3) << " (";
      if (std::isfinite(r.distance_ratio)) ss << r.distance_ratio << " x tolerance, ";
      ss << "rate " << r.convergence_rate << ")";
      return ss.str();
    }

    // Once per run for each component: the per-component balance did not test
    // it, because its throughput is negligible (CyclicSteadyState::NegligibleThroughput).
    template <class Log>
    void LogUntestedComponents(const CSSResult& r, std::set<std::string>& logged, Log log) {
      for (const auto& component : r.untested_components) {
        if (!logged.insert(component).second) continue;
        log(LogLevel::LOW, "CSS: component " + component + ": negligible throughput, mass balance not tested");
      }
    }

    // At the CSS stop: a warning when the estimated remaining distance is more
    // than CyclicSteadyState::kDistanceWarningRatio state tolerances. The stop
    // rule bounds the last cycle-to-cycle change, not the distance still to go,
    // so a slowly converging deck can stop well short of its CSS.
    template <class Log>
    void WarnIfFarFromCSS(const CSSResult& r, Log log) {
      if (!r.distance_estimated || !(r.distance_ratio > CyclicSteadyState::kDistanceWarningRatio)) return;
      std::ostringstream ss;
      ss << std::setprecision(3) << "Warning: the run stopped at CSS about " << r.distance_ratio
         << " state tolerances from the cyclic steady state (estimated from the convergence rate "
         << r.convergence_rate << "). The approach is slow; a smaller css.state_tolerance stops closer to it.";
      log(LogLevel::LOW, ss.str());
    }

    // The CSS accelerator's report for one cycle: the fit of a full window at
    // HIGH, and a rejected window as "CSS acceleration skipped (reason)" at
    // MEDIUM, like a rejected re-seed.
    template <class Log>
    void LogAccelerationNote(const AccelerationNote& note, Log log) {
      if (!note.fit.empty()) log(LogLevel::HIGH, "  CSS acceleration fit: " + note.fit);
      if (!note.skipped.empty()) log(LogLevel::MEDIUM, "  CSS acceleration skipped (" + note.skipped + ")");
    }

    // Without a tight max-step cap IDA can take steps much longer than the
    // logging resolution. KPIs and the conservation checks integrate the logged
    // boundary flows, so when an accepted step (t_prev, t_curr] is longer than
    // `interval`, log evenly spaced points inside it from IDA's interpolating
    // polynomial (accurate to the integrator's order). log_at(t) records the
    // state already loaded into the run's equations.
    template <class LogAt>
    void LogFillInPoints(SolverData& solver_data, UserData& user_data, Equations& equations, double t_prev,
                         double t_curr, double interval, LogAt log_at) {
      if (!(interval > 0.0) || t_curr - t_prev <= interval) return;
      const int n_extra = static_cast<int>(std::ceil((t_curr - t_prev) / interval)) - 1;
      for (int k = 1; k <= n_extra; ++k) {
        const double t = t_prev + (t_curr - t_prev) * k / (n_extra + 1);
        if (solver_data.UnpackInterpolated(user_data, equations, t)) log_at(t);
      }
    }

    // Logging resolution of a cycle step: at least max_log_points_per_step_
    // points (the CSV output resolution), whatever IDA's step size.
    double LogInterval(const Step& step, const IDASettings& settings) {
      return settings.max_log_points_per_step_ > 0
                 ? step.step_time_ / settings.max_log_points_per_step_ : 0.0;
    }

    // The step's end-condition line, e.g. "  Step "Blowdown" reached its end
    // pressure (falling to 10000 Pa at the bottom) after 41.2 s." or "...
    // did not reach its end pressure (...); it ended at its maximum time of 60 s."
    std::string DescribeEndCondition(const Step& step, bool reached, double duration, int direction) {
      const StepEndCondition& end = step.end_condition_;
      std::ostringstream ss;
      ss << "  Step \"" << step.step_name_ << "\" " << (reached ? "reached" : "did not reach")
         << " its end pressure (" << (direction > 0 ? "rising" : "falling") << " to " << end.pressure_.Get()
         << " Pa at the " << (end.location_ == BoundaryLocation::TOP ? "top" : "bottom")
         << (end.point_ == EndPressurePoint::END_CELL ? " end cell" : "") << ")";
      if (reached) ss << " after " << duration << " s.";
      else ss << "; it ended at its maximum time of " << step.step_time_.Get() << " s.";
      return ss.str();
    }

    // " Residual evaluation threw: <what>." when UpdateResiduals caught an
    // exception since the last call (it then returns an IDA error code), else
    // empty. Consumes the stored message.
    std::string ResidualErrorSuffix(RunState& run) {
      const std::string what = run.TakeResidualError();
      return what.empty() ? std::string{} : " Residual evaluation threw: " + what + ".";
    }
  }

  namespace {
    // REACTION_STIFF (run_health.h): after an accepted step, or at a failed
    // one, in a run with reactions: a step shorter than the threshold goes to
    // the monitor with the location of its largest weighted local error.
    // Returns true when a failed step produced the warning (the caller logs
    // it, as a failed run does not log the run-health summary).
    bool CheckReactionStep(RunHealthMonitor& health, const SolverData& solver, const UserData& data,
                           const Equations& equations, int cycle, int step, double t, bool failed) {
      if (!equations.HasReactions()) return false;
      const double h = std::abs(solver.GetLastStep());
      if (!(h < RunHealthThresholds::kReactionStiffStep)) return false;
      int cell = -1;
      std::string component;
      if (!solver.LargestLocalErrorLocation(cell, component)) return false;
      health.OnShortStep(data, equations, cycle, step, t, h, cell, component, failed);
      if (!failed) return false;
      for (const auto& w : health.Report().warnings)
        if (w.check == RunHealthCheck::ReactionStiff) return true;
      return false;
    }
    // IDAS quadrature right-hand side: the KPI integrands at IDA's corrected
    // solution (kpi_quadrature.h). It loads (t, y, y') into the state as
    // logging does; the residual reloads the state on every call, so the
    // solution path is unchanged. It never fails the run: an integrand that
    // cannot be evaluated is NaN, which marks the step's quadrature KPIs
    // undefined (error control is off by default, so NaN quadratures do not
    // reach IDA's step control).
    int KpiQuadratureRhs(sunrealtype t, N_Vector y, N_Vector yp, N_Vector rhs_q, void* user_data) {
      auto& context = *static_cast<RunContext*>(user_data);
      auto* udata = &context.Data();
      sunrealtype* q = N_VGetArrayPointer(rhs_q);
      const sunindextype n = N_VGetLength(rhs_q);
      try {
        auto& state = context.Eq();
        state.UnpackBanded(N_VGetArrayPointer(y), N_VGetArrayPointer(yp));
        state.UpdateIndependentEquations(context);
        state.UpdateDiagnosticEquations(context);
        // The layout from the deck (the degradation block, when the deck has
        // mechanisms, follows the endpoint blocks).
        const KpiQuadratureLayout layout = KpiQuadratureLayout::ForSize(*udata, state, static_cast<int>(n));
        if (layout.Size() != n) throw std::runtime_error("KPI quadrature layout mismatch");
        EvaluateKpiQuadratureIntegrands(*udata, state, t - context.State().step_start_time, layout, q);
      } catch (...) {
        std::fill(q, q + n, std::numeric_limits<double>::quiet_NaN());
      }
      return 0;
    }

    // Writes the step's quadrature integrals into its endpoints' stream logs
    // (before BoundaryLog::LogEndOfStep copies them) and returns the step's
    // mole balance. The state must hold the step's end (its last Log).
    StepBalance FinishStepQuadratures(SolverData& solver_data, UserData& user_data, const Equations& equations,
                                      Step& step,
                                      std::vector<double> inventory_start, ColumnEnergy energy_start,
                                      bool step_ok) {
      StepBalance balance;
      if (!solver_data.QuadraturesActive()) return balance;
      std::vector<double> q;
      const bool ok = step_ok && solver_data.StepQuadratures(q);
      balance.inventory_start = std::move(inventory_start);
      balance.inventory_end = ColumnInventory(user_data, equations);
      DistributeKpiQuadratures(step, solver_data.QuadratureLayout(), user_data.fluid.components_, q, ok, balance);
      RecordStepEnergy(user_data, equations, step, std::move(energy_start), balance);
      return balance;
    }

    // The step-balance diagnostic line (HIGH): for a step with one open end,
    // the inventory-difference cross-check of that end's flow.
    std::string DescribeStepBalance(const Step& step, const StepBalance& b) {
      std::ostringstream ss;
      ss << std::scientific << std::setprecision(3) << "  Step \"" << step.step_name_ << "\" mole balance";
      if (b.open_ends == 1) ss << " (one open end)";
      ss << ": moles in " << b.TotalEndpointNetIn() << " mol, inventory change " << b.TotalInventoryChange()
         << " mol, discrepancy " << b.EndpointDiscrepancy() << " mol (" << b.RelativeEndpointDiscrepancy()
         << " relative); face flux discrepancy " << b.FaceDiscrepancy() << " mol.";
      return ss.str();
    }
  }

  namespace {
    // The CSS settings a run checks with: the deck's, with the run's
    // override of the minimum number of cycles (RunOverrides::min_cycles).
    CyclicSteadyState RunCSS(const CyclicSteadyState& deck, const RunOverrides& overrides) {
      CyclicSteadyState css = deck;
      if (overrides.min_cycles) css.min_cycles_ = *overrides.min_cycles;
      return css;
    }
  }

  CoupledSolver::CoupledSolver(UserData& data) : user_data_(data), accelerator_(data.settings.acc_css) {}

  void CoupledSolver::LogMessage(LogLevel level, const std::string& msg) {
    if (message_callback_ && level <= log_level_) {
      message_callback_(level, msg);
    }
  }

  /*
    Initialising should only be done once at the start of the simulation
  */
  bool CoupledSolver::Initialise(Step& first_step, std::string& error_message) {
    auto& state = equations_;
    
    // Initialise member variables 
    user_data_.Initialise(equations_);
    equation_log_.Initialise(user_data_, equations_);
    equation_log_.message_sink_ = [this](const std::string& msg) { LogMessage(LogLevel::LOW, msg); };
    solver_data_.SetMessageSink([this](const std::string& msg) { LogMessage(LogLevel::HIGH, "  IDA: " + msg); });
    boundary_log_.Initialise(user_data_);
    kpi_history_.Clear();
    css_history_.Clear();
    css_untested_logged_.clear();
    run_health_.Begin(user_data_);
    jump_cycles_.clear();
    
    // Set current step for initial conditions
    state.SetCurrentStep(&first_step);
    solver_data_.State().step_start_time = 0.0;
    first_step.Initialise(state);

    // Warm start: replace the initial conditions with the given state, then
    // set the first step's boundary conditions up again so anything they take
    // from the bed state (a pressure ramp's start) sees the restored state.
    if (initial_state_) {
      const std::string mismatch = CycleStateLayoutMismatch(*initial_state_, equations_);
      if (!mismatch.empty()) {
        error_message += "the initial state does not fit the deck: " + mismatch;
        return false;
      }
      ApplyCycleStateDAE(*initial_state_, user_data_, equations_);
      first_step.Initialise(state);
    }

    int flag = solver_data_.Initialise(user_data_, equations_, error_message);
    if (flag != IDA_SUCCESS) {
      return false;
    }

    return true;
  }

  int CoupledSolver::IntegrateStep(Step& step, bool verbose, int cycle_index, int step_index) {
    step.Initialise(equations_);
    equations_.domain_vectors.PopulateEnergySources(step.energy_sources_, user_data_.bed);

    // Get current time from IDA (to continue from where previous step ended)
    double t_start =  solver_data_.GetTime();
    
    // Set step start time for boundary conditions (they expect time relative to step start)
    solver_data_.State().step_start_time = t_start;
    
    // Calculate final time for this step (current time + step duration)
    double t_final = t_start + step.step_time_;
    int flag = solver_data_.SetStopTime(t_final);
    solver_data_.OnStepStart(cycle_index);
    run_health_.OnStepStart();
    // Fresh IDA history for the new boundary conditions (see
    // SolverData::RestartForNewStep).
    solver_data_.RestartForNewStep();
    solver_data_.BeginQuadratureStep();
    // A step that ends on a pressure: IDA's root finder watches it.
    const int end_direction = solver_data_.ArmEndCondition(step, user_data_, equations_);
    bool ended_on_pressure = false;
    if (step_index == 0) cycle_start_time_ = t_start;

    double t_curr = t_start;
    
    auto& profile = solver_data_.State().profile;
    ++profile.cycle_steps;

    // Log initial state
    {
      ProfileTimer log_timer(profile.enabled, profile.log_ns);
      RunContext& context = solver_data_.BindRunContext(user_data_, equations_);
      equations_.UpdateIndependentEquations(context);
      equations_.UpdateDiagnosticEquations(context);
      equation_log_.LogState(equations_, t_curr, step_index, cycle_index);
      double t_relative = t_curr - solver_data_.State().step_start_time;
      step.LogOutletConditions(equations_, t_relative);
    }
    // Column inventory at the step start, for the step's mole balance.
    std::vector<double> inventory_start;
    ColumnEnergy energy_start;
    if (solver_data_.QuadraturesActive()) {
      inventory_start = ColumnInventory(user_data_, equations_);
      energy_start = ColumnStoredEnergy(user_data_, equations_);
    }
  
    if (verbose) {
      std::cout << "Solving Step: " << step.step_name_ << " (from t=" << t_start << " to t=" << t_final << ", step time: 0 to " << step.step_time_ << ")" << std::endl;
    }

    const long int max_iters = user_data_.settings.max_iters_per_step;
    long int iter_count = 0;

    // Retry state. When IDA exhausts its own internal step-shrink budget and
    // returns a recoverable failure, rather than aborting the whole run we
    // re-attempt the step a few times (see SolverData::PrepareStepRetry: before
    // the first accepted step this restarts at half the failed step; afterwards
    // IDA continues from its own reduced step with a fresh failure budget).
    // Consecutive failures are counted; a successful step resets it.
    constexpr int kMaxStepRetries = 4;
    const double min_step = user_data_.settings.min_step.Get();
    int retry_count = 0;

    // Profiling: error-test failures in the first kBoundaryWindow accepted steps
    // after the BC switch, and steps throttled by max_step.
    const double max_step = user_data_.settings.max_step.Get();
    long accepted_in_step = 0;
    long etf_at_step_start = profile.enabled ? solver_data_.GetStatistics().num_err_test_fails : 0;
    bool boundary_window_open = profile.enabled;
    auto close_boundary_window = [&]() {
      if (!boundary_window_open) return;
      profile.boundary_err_test_fails +=
          solver_data_.GetStatistics().num_err_test_fails - etf_at_step_start;
      boundary_window_open = false;
    };

    const double log_interval = LogInterval(step, user_data_.settings);
    equation_log_.min_row_interval_ = user_data_.settings.thin_log_ ? log_interval : 0.0;

    while (true) {
      const double t_prev = t_curr;
      // A band audit found a coupling outside the probed matrix band: widen it
      // to the full reach and restart from the current point (rare; the probe
      // at the initial state covers every example deck).
      if (solver_data_.BandNeedsWidening()) {
        if (!solver_data_.WidenBand(user_data_, equations_)) {
          flag = IDA_LSETUP_FAIL;
          break;
        }
        LogMessage(LogLevel::MEDIUM,
                   "  Step \"" + step.step_name_ + "\": Jacobian coupling outside the probed band at t="
                   + std::to_string(t_curr) + "; widened the band to the full reach.");
      }
      // flag = IDASolve(ida_mem_, t_final, &t_curr, y_, yp_, IDA_ONE_STEP);
      {
        ProfileTimer step_timer(profile.enabled, profile.one_step_ns);
        flag = solver_data_.OneStep(t_final, t_curr);
      }

      if (flag < 0) {
        // Recoverable failures where a retry may be worth attempting (as opposed
        // to fatal input/memory errors, which will not improve with a smaller
        // step and should abort immediately).
        const bool recoverable =
            (flag == IDA_ERR_FAIL      // repeated error-test failures
             || flag == IDA_CONV_FAIL  // repeated nonlinear convergence failures
             || flag == IDA_REP_RES_ERR // repeated recoverable residual errors
             || flag == IDA_LSETUP_FAIL // linear solver setup failure
             || flag == IDA_LSOLVE_FAIL // linear solver solve failure
             || flag == IDA_TOO_MUCH_WORK);

        // IDA's own message for this failure (its error handler sent it to
        // the log at HIGH); quoted in the recovered or failed step's line.
        // Taken before PrepareStepRetry, whose restart may raise its own.
        const std::string ida_message = solver_data_.TakeLastMessage();

        SolverData::StepRetry retry;
        if (recoverable && retry_count < kMaxStepRetries)
          retry = solver_data_.PrepareStepRetry(flag, min_step);

        if (retry.retry) {
          ++retry_count;
          std::ostringstream ss;
          ss << "  Step \"" << step.step_name_ << "\" recovered step: IDA failure (code " << flag
             << ") at t=" << t_curr << "; retry " << retry_count << "/" << kMaxStepRetries
             << (retry.consistent_ic ? " restarting from a consistent initial condition"
                 : retry.restarted ? " restarting at step " : " continuing from IDA's step ");
          if (!retry.consistent_ic) ss << retry.h << "s";
          ss << ".";
          if (!ida_message.empty()) ss << " IDA: " << ida_message;
          LogMessage(LogLevel::MEDIUM, ss.str());
          continue;
        }

        // Either a fatal (non-recoverable) code, the retry budget is exhausted,
        // or a retry could not change anything: fail with a specific message
        // instead of aborting silently.
        if (CheckReactionStep(run_health_, solver_data_, user_data_, equations_, cycle_index, step_index,
                              t_curr - solver_data_.State().step_start_time, true)) {
          for (const auto& w : run_health_.Report().warnings)
            if (w.check == RunHealthCheck::ReactionStiff) LogMessage(LogLevel::LOW, w.message);
        }
        if (recoverable) {
          std::ostringstream ss;
          ss << "  Step \"" << step.step_name_ << "\" failed to converge after "
             << retry_count << " retr" << (retry_count == 1 ? "y" : "ies")
             << " (last IDA code " << flag << ", min step " << min_step << "s) at t="
             << t_curr << ".";
          if (!ida_message.empty()) ss << " IDA: " << ida_message;
          LogMessage(LogLevel::LOW, ss.str());
        } else if (!ida_message.empty()) {
          LogMessage(LogLevel::LOW, "  Step \"" + step.step_name_ + "\" IDA: " + ida_message);
        }
        break;
      }

      // Accepted step: reset the consecutive-failure counter.
      retry_count = 0;
      CheckReactionStep(run_health_, solver_data_, user_data_, equations_, cycle_index, step_index,
                        t_curr - solver_data_.State().step_start_time, false);

      if (profile.enabled) {
        if (max_step > 0.0 && std::abs(solver_data_.GetLastStep()) >= max_step * (1.0 - 1e-9))
          ++profile.steps_at_max_step;
        if (++accepted_in_step >= SolverProfile::kBoundaryWindow) close_boundary_window();
      }

      if (verbose) {
        LogTime(t_curr);
      }

      // Log state if logging is enabled
      {
        ProfileTimer log_timer(profile.enabled, profile.log_ns);
        LogFillInPoints(solver_data_, user_data_, equations_, t_prev, t_curr, log_interval, [&](double t) {
          equation_log_.LogState(equations_, t, step_index, cycle_index);
          step.LogOutletConditions(equations_, t - solver_data_.State().step_start_time);
        });
      }
      Log(step, t_curr, step_index, cycle_index);

      // The end condition fired: the step ends at the crossing.
      if (flag == IDA_ROOT_RETURN && end_direction != 0) {
        if (!solver_data_.StopAtRoot(t_curr)) {
          LogMessage(LogLevel::LOW, "  Step \"" + step.step_name_ + "\" could not stop at its end pressure at t="
                     + std::to_string(t_curr) + ".");
          flag = IDA_NO_RECOVERY;
          break;
        }
        ended_on_pressure = true;
        break;
      }

      // Stream per-step convergence metrics (time step + local error norm) so a
      // GUI monitor can track solver progress and see where it slows down.
      if (metrics_callback_) {
        metrics_callback_(t_curr, solver_data_.GetLastStep(), solver_data_.GetErrorNorm(),
                          cycle_index, step_index);
      }

      // Stop conditions
      if (flag == IDA_TSTOP_RETURN || t_curr >= t_final) {
        break;
      }

      if (stop_requested_.load()) {
        flag = 99;
        break;
      }

      if (max_iters > 0 && ++iter_count >= max_iters) {
        if (CheckReactionStep(run_health_, solver_data_, user_data_, equations_, cycle_index, step_index,
                              t_curr - solver_data_.State().step_start_time, true)) {
          for (const auto& w : run_health_.Report().warnings)
            if (w.check == RunHealthCheck::ReactionStiff) LogMessage(LogLevel::LOW, w.message);
        }
        LogMessage(LogLevel::LOW,
                   "  Step \"" + step.step_name_ + "\" exceeded max OneStep iterations ("
                   + std::to_string(max_iters) + "); aborting.");
        flag = IDA_TOO_MUCH_WORK;
        break;
      }

      // Handle rootfinding events
      if (flag == IDA_ROOT_RETURN) {
        continue;
      }
    }

    close_boundary_window();
    if (end_direction != 0 && flag >= 0 && flag != 99) {
      LogMessage(LogLevel::MEDIUM, DescribeEndCondition(step, ended_on_pressure, t_curr - t_start, end_direction));
      // The step ran to its maximum time (equations_ hold its end, Log).
      if (!ended_on_pressure)
        run_health_.OnEndPressureMissed(user_data_, cycle_index, step_index,
                                        SolverData::WatchedPressure(equations_, step.end_condition_),
                                        end_direction);
    }

    {
      ProfileTimer log_timer(profile.enabled, profile.log_ns);
      const bool step_ok = flag >= 0 && flag != 99;
      StepBalance balance = FinishStepQuadratures(solver_data_, user_data_, equations_, step,
                                                  std::move(inventory_start), std::move(energy_start), step_ok);
      boundary_log_.LogEndOfStep(step, cycle_index, step_index);
      if (balance.valid) {
        LogMessage(LogLevel::HIGH, DescribeStepBalance(step, balance));
        boundary_log_.LogStepBalance(cycle_index, step_index, std::move(balance));
      }
    }

    // Snapshot the just-finished step's outlet aggregates so any downstream
    // BufferTankSource consumer (later this cycle or any future cycle) reads
    // the most recent run's averages.
    step.UpdateCycleSummary(cycle_index);

    return flag;
  }

  void CoupledSolver::Log(Step& step, double t_curr, int step_index, int cycle_index) {
    ProfileTimer log_timer(solver_data_.State().profile.enabled, solver_data_.State().profile.log_ns);
    solver_data_.Unpack(user_data_, equations_);
    equation_log_.LogState(equations_, t_curr, step_index, cycle_index);
    double t_relative = t_curr - solver_data_.State().step_start_time;
    step.LogOutletConditions(equations_, t_relative);
  }

  int CoupledSolver::IntegrateCycle(Cycle& cycle, bool verbose) {
    auto wall_start = std::chrono::steady_clock::now();
    solver_data_.State().profile.Reset();
    css_cycle_index_ = -1;

    solver_data_.State().TakeResidualError(); // drop any message from a previous run
    // The run's overrides of deck values (RunOverrides) and its CSS
    // accelerator, which starts afresh from the deck's settings.
    solver_data_.SetRelativeTolerance(overrides_.reltol);
    accelerator_.BeginRun(user_data_.settings.acc_css);
    std::string error_message;
    bool checks_successful = user_data_.PerformChecks(error_message);
    if (!checks_successful) {
      LogMessage(LogLevel::LOW, "Checks failed: " + error_message);
      return -1;
    }

    // Invalidate the buffer-tank cycle summaries (which are also serialised
    // with the deck) so cycle 1 always uses the first-cycle assumption. Must
    // precede Initialise: the IDA consistent-IC solve already evaluates the
    // first step's inlet flows.
    for (auto& step : cycle.step_list_)
      step.ClearCycleSummary();

    // Warm start (SetInitialState): the state's endpoint histories and
    // summaries stand in for the ones a fresh run starts without. Restored
    // here, before the consistent-IC solve reads the first step's inlets, and
    // again after the clear below.
    if (initial_state_) {
      const std::string why = CycleStateIncompatibility(*initial_state_, user_data_);
      if (!why.empty()) {
        LogMessage(LogLevel::LOW, "Initialisation failed: the initial state does not fit the deck: " + why);
        return -1;
      }
      ApplyCycleStateHistories(*initial_state_, user_data_);
    }

    Step& first_step = cycle.step_list_[0];
    bool init_successful = Initialise(first_step, error_message);
    if (!init_successful) {
      LogMessage(LogLevel::LOW, "Initialisation failed: " + error_message);
      return -1;
    }

    // Clear stream_data_ for every step so connected boundary streams don't
    // read stale data from a previous simulation's last cycle.
    for (auto& step : cycle.step_list_)
      step.ClearOutletConditions();
    if (initial_state_) ApplyCycleStateHistories(*initial_state_, user_data_);

    // Bind every consumer's BufferTankSource.summary_ pointer to the matching
    // source endpoint summary. Must happen after PerformChecks (which already
    // calls this) but is repeated here because the solver can be re-entered
    // without a fresh PerformChecks call.
    cycle.ResolveBufferTankSources();

    int sys_size = equations_.GetSystemSize();
    int total_steps = static_cast<int>(cycle.step_list_.size());
    int total_cycles = overrides_.cycles.value_or(cycle.number_of_cycles_);

    {
      std::ostringstream ss;
      ss << "Solver initialised (system size: " << sys_size
         << ", steps per cycle: " << total_steps
         << ", max cycles: " << total_cycles << ")";
      LogMessage(LogLevel::LOW, ss.str());
    }
    // Advisory, once per run: a constant pressure boundary far from the
    // pressure its step starts at (see deck_warnings.h).
    const auto& warn = user_data_.settings.warnings_;
    if (warn.pressure_step_change)
      for (const auto& w : BoundaryPressureStepChangeWarnings(cycle, user_data_.ic.pressure.Get()))
        LogMessage(LogLevel::LOW, w);
    if (warn.wall_thickness)
      for (const auto& w : WallDesignWarnings(user_data_.bed))
        LogMessage(LogLevel::LOW, w);
    for (const auto& w : MixingRuleWarnings(user_data_.adsorbent_directory, user_data_.fluid))
      LogMessage(LogLevel::LOW, w);
    // A deprecated CSS method, once per run.
    if (const std::string w = CyclicSteadyState::DeprecationWarning(user_data_.settings.css.method_); !w.empty())
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : LayerCompositionWarnings(user_data_.adsorbent_directory, user_data_.bed))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : MassTransferWarnings(user_data_.adsorbent_directory, user_data_.bed)) LogMessage(LogLevel::LOW, w);
    for (const auto& w : StructuredLayerWarnings(user_data_.adsorbent_directory, user_data_.bed, &cycle))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : FilmCorrelationWarnings(user_data_.bed))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : NaturalConvectionWarnings(user_data_.bed))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : ReactionWarnings(user_data_.adsorbent_directory, user_data_.bed))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : HeatOfAdsorptionWarnings(user_data_.adsorbent_directory, user_data_.bed, user_data_.fluid,
                                                  user_data_.ic.temperature.Get(), user_data_.ic.pressure.Get()))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : ViscousMacroporeWarnings(user_data_.adsorbent_directory, user_data_.bed, user_data_.fluid,
                                                      user_data_.ic, cycle))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : LiquidCorrelationWarnings(user_data_.bed, user_data_.fluid))
      LogMessage(LogLevel::LOW, w);
    for (const auto& w : LiquidClosedHeatingWarnings(cycle, user_data_.bed, user_data_.fluid,
                                                     user_data_.adsorbent_directory, user_data_.ic))
      LogMessage(LogLevel::LOW, w);
    if (warn.supersaturation)
      for (const auto& w : SupersaturationWarnings(cycle, user_data_.bed, user_data_.fluid, user_data_.ic))
        LogMessage(LogLevel::LOW, w);

    stop_requested_ = false;

    int flag = IDA_SUCCESS;
    int cycle_index = 0;
    for (int i = 1; i <= total_cycles; i++) {
      if (stop_requested_) return 99; // Interrupted by user

      cycle_index = i - 1; // Convert to 0-based index

      LogMessage(LogLevel::LOW, "Cycle " + std::to_string(i) + " of " + std::to_string(total_cycles));
      const IntegrationStats cycle_stats_start = solver_data_.GetStatistics();

      int step_index = 0;
      for (auto& step : cycle.step_list_) {
        if (stop_requested_) return 99; // Interrupted by user
        // Clear logs for each step (streams will initialize on first use if needed)
        step.ClearOutletConditions();

        LogMessage(LogLevel::MEDIUM, "  Step " + std::to_string(step_index + 1)
                   + "/" + std::to_string(total_steps) + ": \"" + step.step_name_ + "\"");

        auto step_wall_start = std::chrono::steady_clock::now();
        auto ida_steps_before = solver_data_.GetStatistics().num_steps;

        flag = IntegrateStep(step, verbose, cycle_index, step_index);

        if (flag == 99) return 99; // Interrupted by user

        if (flag < 0) {
          // Build human-readable failure message
          ChunkStatus temp_status;
          temp_status.Failed("", flag);
          std::string ida_msg = temp_status.GetFlagMessage();
          LogMessage(LogLevel::LOW, "  Step \"" + step.step_name_ + "\" failed: " + ida_msg
                     + " Largest local error: " + solver_data_.DescribeLargestLocalError(equations_) + "."
                     + ResidualErrorSuffix(solver_data_.State()));
          break;
        }

        // HIGH: per-step timing and IDA step count
        auto step_wall_end = std::chrono::steady_clock::now();
        double step_wall_secs = std::chrono::duration<double>(step_wall_end - step_wall_start).count();
        auto ida_steps_after = solver_data_.GetStatistics().num_steps;

        {
          std::ostringstream ss;
          ss << "  Step \"" << step.step_name_ << "\" completed ("
             << std::fixed << std::setprecision(3) << step_wall_secs << " s, "
             << (ida_steps_after - ida_steps_before) << " IDA steps)";
          LogMessage(LogLevel::HIGH, ss.str());
        }

        if (progress_callback_) {
          progress_callback_(cycle_index, step_index,
                             total_cycles, total_steps);
        }

        step_index++;
      }

      if (flag < 0) {
        break; // Stop if a step failed
      }

      // The cycle is complete: keep its KPIs before the log evicts it.
      if (cycle.HasEndConditions())
        equation_log_.sys_data.measured_cycle_time[cycle_index] = solver_data_.GetTime() - cycle_start_time_;
      kpi_history_.Record(user_data_.kpi_config, cycle.step_list_, equation_log_, boundary_log_, cycle_index,
                          &user_data_);
      run_health_.OnCycle(user_data_, equations_, equation_log_, boundary_log_, cycle_index, cycle_stats_start,
                          solver_data_.GetStatistics());

      std::optional<ProfileTimer> css_timer;  // CSS check + acceleration
      css_timer.emplace(solver_data_.State().profile.enabled, solver_data_.State().profile.css_ns);

      CyclicSteadyState css = RunCSS(user_data_.settings.css, overrides_);
      CSSResult css_result = css.CheckCSS(equation_log_, cycle_index,
                                          [this](int c) { return jump_cycles_.count(c) > 0; });
      css_history_.Record(cycle_index, css_result);
      LogUntestedComponents(css_result, css_untested_logged_,
                            [this](LogLevel level, const std::string& msg) { LogMessage(level, msg); });

      if (css_result.converged) {
        LogMessage(LogLevel::LOW, "CSS reached at cycle " + std::to_string(i)
                   + " (" + DescribeCSSResult(css_result) + ")");
        WarnIfFarFromCSS(css_result, [this](LogLevel level, const std::string& msg) { LogMessage(level, msg); });
        css_cycle_index_ = cycle_index;
        break;
      } else if (css.method_ != CSSMethod::NONE) {
        LogMessage(LogLevel::MEDIUM, "  CSS check: not converged (" + DescribeCSSResult(css_result) + ")");
      }

      auto& state = equations_;
      AccelerationNote acc_note;
      // No jump while the stopping rule counts quiet cycles (see Accelerate).
      bool accelerated = accelerator_.Accelerate(state, cycle_index, &acc_note, css_result.passing_cycles == 0);
      LogAccelerationNote(acc_note, [this](LogLevel level, const std::string& msg) { LogMessage(level, msg); });
      if (accelerated) {
        // Set up the first step's boundary conditions so the re-seed is validated
        // and committed under the context the next cycle will actually run in.
        // That includes the step start time: IDA sits at the cycle boundary, which
        // is where the next cycle's first step starts, so time-varying boundary
        // values must be evaluated at t_rel = 0 during the probe and the live
        // IDACalcIC (not relative to the start of the previous cycle's last step).
        Step& first_step = cycle.step_list_[0];
        solver_data_.State().step_start_time = solver_data_.GetTime();
        first_step.Initialise(state);
        state.domain_vectors.PopulateEnergySources(first_step.energy_sources_, user_data_.bed);

        // Validate the extrapolated state in a throwaway integrator before
        // touching the live one. Only if it re-initialises and integrates cleanly
        // is the main integrator re-seeded; otherwise the extrapolation is
        // discarded and the run continues, uninterrupted, from the unaccelerated
        // state. This makes acceleration strictly an optimisation: a re-seed that
        // IDA cannot integrate (which does happen at some cycle-step boundaries)
        // costs a little work but never fails the run.
        const double probe_dt = std::min(2.0, 0.1 * first_step.step_time_);
        std::string why;
        if (solver_data_.ValidateAndCommitReseed(user_data_, equations_, probe_dt, &why)) {
          jump_cycles_.insert(cycle_index + 1);
          LogMessage(LogLevel::MEDIUM, "  CSS acceleration applied");
        } else {
          LogMessage(LogLevel::MEDIUM, "  CSS acceleration skipped (" + why + ")");
        }
      }
    }

    // Wall time
    auto wall_end = std::chrono::steady_clock::now();
    double wall_secs = std::chrono::duration<double>(wall_end - wall_start).count();

    if (flag >= 0) {
      std::ostringstream ss;
      ss << "Solver completed (" << cycle_index + 1 << " cycle"
         << (cycle_index > 0 ? "s" : "") << ", "
         << std::fixed << std::setprecision(2) << wall_secs << " s)";
      LogMessage(LogLevel::LOW, ss.str());
      // Advisory, once per run: the last cycle against the wall design and
      // fluidisation (see operating_limits.h).
      for (const auto& w : CheckOperatingLimits(user_data_, equation_log_).warnings)
        LogMessage(LogLevel::LOW, w.message);
      // Run health (run_health.h): the warnings of every cycle, once.
      for (const auto& w : run_health_.Report().warnings)
        LogMessage(LogLevel::LOW, w.message);
    } else {
      std::ostringstream ss;
      ss << "Solver failed after " << std::fixed << std::setprecision(2) << wall_secs << " s";
      LogMessage(LogLevel::LOW, ss.str());
    }

    return flag;
  }

  CoupledSolverChuncked::CoupledSolverChuncked(UserData& data) : user_data_(data), accelerator_(data.settings.acc_css) {}

  void CoupledSolverChuncked::LogMessage(LogLevel level, const std::string& msg) {
    if (message_callback_ && level <= log_level_) {
      message_callback_(level, msg);
    }
  }

  void CoupledSolverChuncked::LogRunSummary(bool success) {
    double wall_secs = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - run_wall_start_).count();

    if (success) {
      std::ostringstream ss;
      ss << "Solver completed (" << std::fixed << std::setprecision(2)
         << wall_secs << " s)";
      LogMessage(LogLevel::LOW, ss.str());
      for (const auto& w : CheckOperatingLimits(user_data_, equation_log_).warnings)
        LogMessage(LogLevel::LOW, w.message);
      for (const auto& w : run_health_.Report().warnings)
        LogMessage(LogLevel::LOW, w.message);
    } else {
      std::ostringstream ss;
      ss << "Solver failed after " << std::fixed << std::setprecision(2)
         << wall_secs << " s";
      LogMessage(LogLevel::LOW, ss.str());
    }
  }

  void CoupledSolverChuncked::Stop() {
    status_.Interupt();
  }

  void CoupledSolverChuncked::Start() {
    auto& cycle = user_data_.cycle;
    auto& state = equations_;

    if (!status_.IsActive()) { // Solver has not started
      solver_data_.State().TakeResidualError(); // drop any message from a previous run
      // The run's overrides and its CSS accelerator (as IntegrateCycle).
      solver_data_.SetRelativeTolerance(overrides_.reltol);
      accelerator_.BeginRun(user_data_.settings.acc_css);
      std::string error_message;
      bool checks_successful = user_data_.PerformChecks(error_message);
      if (!checks_successful) {
        LogMessage(LogLevel::LOW, "Checks failed: " + error_message);
        status_.Failed("User data checks failed! " + error_message, IDA_ILL_INPUT);
        return;
      }

      // Warm start (SetInitialState): refused before anything is set up when
      // the state does not fit the deck (as CoupledSolver::IntegrateCycle).
      warm_ = initial_state_ != nullptr;
      start_cycles_ = warm_ ? initial_state_->cycles : 0;
      if (warm_) {
        const std::string why = CycleStateIncompatibility(*initial_state_, user_data_);
        if (!why.empty()) {
          const std::string text = "the initial state does not fit the deck: " + why;
          LogMessage(LogLevel::LOW, "Initialisation failed: " + text);
          status_.Failed("Initialisation failed! " + text, IDA_ILL_INPUT);
          return;
        }
      }

      // Initialise member variables
      user_data_.Initialise(equations_);
      equation_log_.Initialise(user_data_, equations_);
      equation_log_.message_sink_ = [this](const std::string& msg) { LogMessage(LogLevel::LOW, msg); };
      solver_data_.SetMessageSink([this](const std::string& msg) { LogMessage(LogLevel::HIGH, "  IDA: " + msg); });
      boundary_log_.Initialise(user_data_);
      kpi_history_.Clear();
      css_history_.Clear();
      css_untested_logged_.clear();
      run_health_.Begin(user_data_);
      jump_cycles_.clear();

      // Clear stream_data_ for every step so connected boundary streams don't
      // read stale data from a previous simulation's last cycle, and invalidate
      // the buffer-tank cycle summaries (which are also serialised with the
      // deck) so cycle 1 always uses the first-cycle assumption.
      for (auto& step : cycle.step_list_) {
        step.ClearOutletConditions();
        step.ClearCycleSummary();
      }
      // A warm start's endpoint histories and summaries stand in for the ones
      // a fresh run starts without; restored before the consistent-IC solve
      // reads the first step's inlets.
      if (warm_) ApplyCycleStateHistories(*initial_state_, user_data_);

      // Set current step for initial conditions
      Step& first_step = cycle.step_list_[0];
      state.SetCurrentStep(&first_step);
      solver_data_.State().step_start_time = 0.0;
      first_step.Initialise(state);

      // Warm start: replace the initial conditions with the state, then set
      // the first step's boundary conditions up again so anything they take
      // from the bed state (a pressure ramp's start) sees the restored state.
      if (warm_) {
        const std::string mismatch = CycleStateLayoutMismatch(*initial_state_, equations_);
        if (!mismatch.empty()) {
          const std::string text = "the initial state does not fit the deck: " + mismatch;
          LogMessage(LogLevel::LOW, "Initialisation failed: " + text);
          status_.Failed("Initialisation failed! " + text, IDA_ILL_INPUT);
          return;
        }
        ApplyCycleStateDAE(*initial_state_, user_data_, equations_);
        first_step.Initialise(state);
      }

      int flag = solver_data_.Initialise(user_data_, equations_, error_message);
      if (flag != IDA_SUCCESS) {
        LogMessage(LogLevel::LOW, "Initialisation failed: " + error_message);
        status_.Failed("Initialisation failed! " + error_message, flag);
        return;
      }

      cycle_stats_start_ = solver_data_.GetStatistics();
      // Set activate to true
      status_.Activate();
      run_wall_start_ = std::chrono::steady_clock::now();

      {
        std::ostringstream ss;
        ss << "Solver initialised (system size: " << state.GetSystemSize()
           << ", steps per cycle: " << cycle.step_list_.size()
           << ", max cycles: " << overrides_.cycles.value_or(cycle.number_of_cycles_) << ")";
        LogMessage(LogLevel::LOW, ss.str());
      }
      const auto& warn = user_data_.settings.warnings_;
      if (warn.pressure_step_change)
        for (const auto& w : BoundaryPressureStepChangeWarnings(cycle, user_data_.ic.pressure.Get()))
          LogMessage(LogLevel::LOW, w);
      if (warn.wall_thickness)
        for (const auto& w : WallDesignWarnings(user_data_.bed))
          LogMessage(LogLevel::LOW, w);
      for (const auto& w : MixingRuleWarnings(user_data_.adsorbent_directory, user_data_.fluid))
        LogMessage(LogLevel::LOW, w);
      // A deprecated CSS method, once per run.
      if (const std::string w = CyclicSteadyState::DeprecationWarning(user_data_.settings.css.method_); !w.empty())
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : LayerCompositionWarnings(user_data_.adsorbent_directory, user_data_.bed))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : MassTransferWarnings(user_data_.adsorbent_directory, user_data_.bed)) LogMessage(LogLevel::LOW, w);
      for (const auto& w : StructuredLayerWarnings(user_data_.adsorbent_directory, user_data_.bed, &cycle))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : FilmCorrelationWarnings(user_data_.bed))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : NaturalConvectionWarnings(user_data_.bed))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : ReactionWarnings(user_data_.adsorbent_directory, user_data_.bed))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : HeatOfAdsorptionWarnings(user_data_.adsorbent_directory, user_data_.bed, user_data_.fluid,
                                                    user_data_.ic.temperature.Get(), user_data_.ic.pressure.Get()))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : ViscousMacroporeWarnings(user_data_.adsorbent_directory, user_data_.bed, user_data_.fluid,
                                                        user_data_.ic, cycle))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : LiquidCorrelationWarnings(user_data_.bed, user_data_.fluid))
        LogMessage(LogLevel::LOW, w);
      for (const auto& w : LiquidClosedHeatingWarnings(cycle, user_data_.bed, user_data_.fluid,
                                                       user_data_.adsorbent_directory, user_data_.ic))
        LogMessage(LogLevel::LOW, w);
      if (warn.supersaturation)
        for (const auto& w : SupersaturationWarnings(cycle, user_data_.bed, user_data_.fluid, user_data_.ic))
          LogMessage(LogLevel::LOW, w);
    }
  }

  void CoupledSolverChuncked::Integrate(int max_time_ms) {    
    if (!status_.IsActive()) {
      status_.Failed("Solver is not initialised!", IDA_ILL_INPUT);
      return;
    }

    auto& cycle = user_data_.cycle;    
    auto& step_list = cycle.step_list_;
    int total_cycles = overrides_.cycles.value_or(cycle.number_of_cycles_);
    int total_steps = int(step_list.size());

    // Process steps until time limit is reached or simulation completes
    while (status_.GetCycleIndex() < total_cycles) {
      
      // Process step
      ProcessStep(max_time_ms);

      // Check if we've completed all steps in current cycle
      if (status_.GetStepIndex() >= total_steps) {

        // The cycle is complete: keep its KPIs before the log evicts it.
        if (cycle.HasEndConditions())
          equation_log_.sys_data.measured_cycle_time[status_.GetCycleIndex()] =
              solver_data_.GetTime() - cycle_start_time_;
        kpi_history_.Record(user_data_.kpi_config, step_list, equation_log_, boundary_log_,
                            status_.GetCycleIndex(), &user_data_);
        const IntegrationStats cycle_stats_end = solver_data_.GetStatistics();
        run_health_.OnCycle(user_data_, equations_, equation_log_, boundary_log_, status_.GetCycleIndex(),
                            cycle_stats_start_, cycle_stats_end);
        cycle_stats_start_ = cycle_stats_end;

        // Check for cyclic steady state before moving to next cycle. A warm
        // start continues the cycles behind its state: the minimum number of
        // cycles counts them (on the run's copy of the CSS settings, so the
        // deck is unchanged), unless the run overrides the minimum.
        CyclicSteadyState css = RunCSS(user_data_.settings.css, overrides_);
        if (warm_ && !overrides_.min_cycles) css.min_cycles_ = std::max(1, css.min_cycles_ - start_cycles_);
        const CSSResult css_result = css.CheckCSS(equation_log_, status_.GetCycleIndex(),
                                                  [this](int c) { return jump_cycles_.count(c) > 0; });
        css_history_.Record(status_.GetCycleIndex(), css_result);
        LogUntestedComponents(css_result, css_untested_logged_,
                              [this](LogLevel level, const std::string& msg) { LogMessage(level, msg); });
        if (css_result.converged) {
          LogMessage(LogLevel::LOW, "CSS reached at cycle "
                     + std::to_string(status_.GetCycleIndex() + 1)
                     + " (" + DescribeCSSResult(css_result) + ")");
          WarnIfFarFromCSS(css_result, [this](LogLevel level, const std::string& msg) { LogMessage(level, msg); });
          LogRunSummary(true);
          status_.ReachedCSS(status_.GetCycleIndex(), IDA_SUCCESS);
          return;
        } else if (css.method_ != CSSMethod::NONE) {
          LogMessage(LogLevel::MEDIUM, "  CSS check: not converged (" + DescribeCSSResult(css_result) + ")");
        }

        AccelerationNote acc_note;
        bool accelerated = accelerator_.Accelerate(equations_, status_.GetCycleIndex(), &acc_note,
                                              css_result.passing_cycles == 0);
        LogAccelerationNote(acc_note, [this](LogLevel level, const std::string& msg) { LogMessage(level, msg); });
        if (accelerated) {
          // Set up the first step's BC context, then validate the extrapolated
          // state in a throwaway integrator; only commit it to the live solver if
          // it integrates cleanly (see CoupledSolver::IntegrateCycle). This keeps
          // acceleration from ever aborting a run. The step start time is the
          // cycle boundary IDA sits at, so time-varying boundary values are
          // evaluated at t_rel = 0 during the probe and the live IDACalcIC.
          Step& first_step = cycle.step_list_[0];
          solver_data_.State().step_start_time = solver_data_.GetTime();
          first_step.Initialise(equations_);
          equations_.domain_vectors.PopulateEnergySources(first_step.energy_sources_, user_data_.bed);
          const double probe_dt = std::min(2.0, 0.1 * first_step.step_time_);
          std::string why;
          if (solver_data_.ValidateAndCommitReseed(user_data_, equations_, probe_dt, &why)) {
            jump_cycles_.insert(status_.GetCycleIndex() + 1);
            LogMessage(LogLevel::MEDIUM, "  CSS acceleration applied");
          } else {
            LogMessage(LogLevel::MEDIUM, "  CSS acceleration skipped (" + why + ")");
          }
        }

        status_.CycleComplete();

        if (status_.GetCycleIndex() >= total_cycles) {
          LogRunSummary(true);
          status_.Completed("Simulation completed successfully.", IDA_SUCCESS);
          return;
        }
      }

      return; // return after each process

    } // end while loop

    // All cycles completed
    LogRunSummary(true);
    status_.Completed("Simulation completed successfully.", IDA_SUCCESS);

  }

  void CoupledSolverChuncked::ProcessStep(int max_time_ms) {
    auto& state = equations_;
    auto& cycle = user_data_.cycle;
    auto& step_list = cycle.step_list_;
    int cycle_index = status_.GetCycleIndex();
    int step_index = status_.GetStepIndex();
    int total_steps = int(step_list.size());

    if (status_.GetStepIndex() >= total_steps) return;
    
    Step& step = step_list[step_index];
    
    // Initialize step if needed
    if (!status_.IsStepInitialised()) {
      if (!InitialiseStep()) {
        return;
      }
    }
    
    // Get target time for this step
    double t_final = status_.GetEndTime();
    double t_start = status_.GetStartTime();
    double t_curr = solver_data_.GetTime();
    
    // Start timer for this chunk
    auto start_time = std::chrono::steady_clock::now();
    auto max_duration = std::chrono::milliseconds(max_time_ms);
    
    // Retry state (mirrors CoupledSolver::IntegrateStep): on a recoverable IDA
    // failure, retry the step a few times (SolverData::PrepareStepRetry) before
    // giving up with a specific error.
    constexpr int kMaxStepRetries = 4;
    const double min_step = user_data_.settings.min_step.Get();
    int retry_count = 0;

    auto complete_step = [&]() {
      // HIGH: per-step wall-clock and IDA step count (step spans many chunks).
      double step_wall_secs = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - step_wall_start_).count();
      long int ida_steps = solver_data_.GetStatistics().num_steps - ida_steps_before_step_;
      std::ostringstream ss;
      ss << "  Step \"" << step.step_name_ << "\" completed ("
         << std::fixed << std::setprecision(3) << step_wall_secs << " s, "
         << ida_steps << " IDA steps)";
      LogMessage(LogLevel::HIGH, ss.str());

      status_.StepComplete();
      StepBalance balance = FinishStepQuadratures(solver_data_, user_data_, equations_, step,
                                                  std::move(step_inventory_start_),
                                                  std::move(step_energy_start_), true);
      step_inventory_start_.clear();
      step_energy_start_ = ColumnEnergy{};
      boundary_log_.LogEndOfStep(step, cycle_index, step_index);
      if (balance.valid) {
        LogMessage(LogLevel::HIGH, DescribeStepBalance(step, balance));
        boundary_log_.LogStepBalance(cycle_index, step_index, std::move(balance));
      }

      // Snapshot the just-finished step's outlet aggregates for any
      // downstream BufferTankSource consumer (mirrors
      // CoupledSolver::IntegrateStep). cycle_index / step_index were read
      // before StepComplete(), so they still name the step that finished.
      step.UpdateCycleSummary(cycle_index);
    };

    // Defensive: a zero-length step (rejected by Cycle::PerformChecks) would never
    // enter the loop below, so it would never complete and every chunk would
    // return IN_PROGRESS forever. Complete it immediately instead.
    if (t_curr >= t_final) {
      complete_step();
      return;
    }

    const double log_interval = LogInterval(step, user_data_.settings);
    equation_log_.min_row_interval_ = user_data_.settings.thin_log_ ? log_interval : 0.0;

    // Integrate step with time limit
    while (t_curr < t_final) {
      const double t_prev = t_curr;

      // Exit condition
      auto elapsed = std::chrono::steady_clock::now() - start_time;
      if (elapsed >= max_duration) {
        return;
      }

      // Take one step
      int flag = solver_data_.OneStep(t_final, t_curr);

      if (flag < 0) {
        const bool recoverable =
            (flag == IDA_ERR_FAIL || flag == IDA_CONV_FAIL
             || flag == IDA_REP_RES_ERR || flag == IDA_LSETUP_FAIL
             || flag == IDA_LSOLVE_FAIL || flag == IDA_TOO_MUCH_WORK);

        const std::string ida_message = solver_data_.TakeLastMessage();
        if (recoverable && retry_count < kMaxStepRetries
            && solver_data_.PrepareStepRetry(flag, min_step).retry) {
          ++retry_count;
          std::ostringstream ss;
          ss << "  Step \"" << step.step_name_ << "\" recovered step: IDA failure (code " << flag
             << ") at t=" << t_curr << "; retry " << retry_count << "/" << kMaxStepRetries << ".";
          if (!ida_message.empty()) ss << " IDA: " << ida_message;
          LogMessage(LogLevel::MEDIUM, ss.str());
          continue;
        }

        if (CheckReactionStep(run_health_, solver_data_, user_data_, equations_, cycle_index, step_index,
                              t_curr - solver_data_.State().step_start_time, true)) {
          for (const auto& w : run_health_.Report().warnings)
            if (w.check == RunHealthCheck::ReactionStiff) LogMessage(LogLevel::LOW, w.message);
        }
        ChunkStatus temp_status;
        temp_status.Failed("", flag);
        const std::string residual_error = ResidualErrorSuffix(solver_data_.State());
        LogMessage(LogLevel::LOW, "  Step \"" + step.step_name_ + "\" failed: "
                   + temp_status.GetFlagMessage() + " Largest local error: "
                   + solver_data_.DescribeLargestLocalError(equations_) + "."
                   + residual_error + (ida_message.empty() ? "" : " IDA: " + ida_message));
        status_.Failed(
            (recoverable
                ? ("IDASolve failed to converge after " + std::to_string(retry_count)
                   + (retry_count == 1 ? " retry" : " retries")
                   + " (last code " + std::to_string(flag) + ")")
                : ("IDASolve failed with code: " + std::to_string(flag)))
            + residual_error,
            flag);
        LogRunSummary(false);
        return;
      }

      // Accepted step: reset the consecutive-failure counter.
      retry_count = 0;
      CheckReactionStep(run_health_, solver_data_, user_data_, equations_, cycle_index, step_index,
                        t_curr - solver_data_.State().step_start_time, false);

      LogFillInPoints(solver_data_, user_data_, equations_, t_prev, t_curr, log_interval, [&](double t) {
        equation_log_.LogState(equations_, t, status_.GetStepIndex(), cycle_index);
        step.LogOutletConditions(equations_, t - solver_data_.State().step_start_time);
      });
      Log(step, t_curr, status_.GetStepIndex(), cycle_index);

      // The end condition fired: the step ends at the crossing.
      if (flag == IDA_ROOT_RETURN && end_direction_ != 0) {
        if (!solver_data_.StopAtRoot(t_curr)) {
          LogMessage(LogLevel::LOW, "  Step \"" + step.step_name_ + "\" could not stop at its end pressure at t="
                     + std::to_string(t_curr) + ".");
          status_.Failed("IDAReInit failed at the step's end pressure", IDA_NO_RECOVERY);
          LogRunSummary(false);
          return;
        }
        LogMessage(LogLevel::MEDIUM, DescribeEndCondition(step, true, t_curr - t_start, end_direction_));
        complete_step();
        break;
      }

      // Check if step completed
      if (flag == IDA_TSTOP_RETURN || t_curr >= t_final) {
        if (end_direction_ != 0) {
          LogMessage(LogLevel::MEDIUM, DescribeEndCondition(step, false, t_curr - t_start, end_direction_));
          run_health_.OnEndPressureMissed(user_data_, cycle_index, status_.GetStepIndex(),
                                          SolverData::WatchedPressure(equations_, step.end_condition_),
                                          end_direction_);
        }
        complete_step();
        break;
      }
      
      // Handle rootfinding events
      if (flag == IDA_ROOT_RETURN) {
        continue;
      }
    }
    
    return;
  }

  bool CoupledSolverChuncked::InitialiseStep() {
    auto& state = equations_;
    auto& cycle = user_data_.cycle;
    auto& step_list = cycle.step_list_;
    int cycle_index = status_.GetCycleIndex();
    int step_index = status_.GetStepIndex();
    int total_steps = int(step_list.size());
    Step& step = step_list[step_index];

    // A new cycle begins when we initialise its first step.
    if (step_index == 0) {
      LogMessage(LogLevel::LOW, "Cycle " + std::to_string(cycle_index + 1)
                 + " of " + std::to_string(overrides_.cycles.value_or(user_data_.cycle.number_of_cycles_)));
    }
    LogMessage(LogLevel::MEDIUM, "  Step " + std::to_string(step_index + 1)
               + "/" + std::to_string(total_steps) + ": \"" + step.step_name_ + "\"");

    // Capture markers for the HIGH per-step timing line (read at step completion).
    step_wall_start_ = std::chrono::steady_clock::now();
    ida_steps_before_step_ = solver_data_.GetStatistics().num_steps;

    step.Initialise(state);
    state.domain_vectors.PopulateEnergySources(step.energy_sources_, user_data_.bed);

    // Get current time from IDA
    double t_start = solver_data_.GetTime();

    // Set for boundary conditions to calculate offset
    solver_data_.State().step_start_time = t_start;

    // Set the final integration time
    double t_final = t_start + step.step_time_;
    int flag = solver_data_.SetStopTime(t_final);

    if (flag != IDA_SUCCESS) {
      LogMessage(LogLevel::LOW, "  Step \"" + step.step_name_
                 + "\" failed: IDASetStopTime code " + std::to_string(flag));
      status_.Failed("IDASetStopTime failed with code: " + std::to_string(flag), flag);
      LogRunSummary(false);
      return false;
    }
    solver_data_.OnStepStart(cycle_index);
    run_health_.OnStepStart();
    // Fresh IDA history for the new boundary conditions (see
    // SolverData::RestartForNewStep).
    solver_data_.RestartForNewStep();
    solver_data_.BeginQuadratureStep();
    end_direction_ = solver_data_.ArmEndCondition(step, user_data_, equations_);
    if (step_index == 0) cycle_start_time_ = t_start;

    // Clear logs for this step ??
    step.ClearOutletConditions();

    // Log initial state
    Log(step, t_start, step_index, cycle_index);
    step_inventory_start_.clear();
    step_energy_start_ = ColumnEnergy{};
    if (solver_data_.QuadraturesActive()) {
      step_inventory_start_ = ColumnInventory(user_data_, equations_);
      step_energy_start_ = ColumnStoredEnergy(user_data_, equations_);
    }
    
    status_.StepInitialised(t_start, t_final);
    return true;
  }

  double CoupledSolverChuncked::GetProgressPercent() const {
    SolverStatus solver_status = status_.GetStatus();
    if (solver_status == SolverStatus::COMPLETED || solver_status == SolverStatus::AT_CSS) {
      return 100.0;
    } 
    
    if (!status_.IsActive()) {
      return 0.0;
    }
    
    double current_time = solver_data_.GetTime();
    
    auto& cycle = user_data_.cycle;
    double total_time = cycle.GetTotalSimulationTime();

    if (total_time <= 0.0) {
      return 0.0;
    }

    double progress_percent = (current_time / total_time) * 100.0;    
    return progress_percent;
  }

  void CoupledSolverChuncked::Log(Step& step, double t_curr, int step_index, int cycle_index) {
    solver_data_.Unpack(user_data_, equations_);
    equation_log_.LogState(equations_, t_curr, step_index, cycle_index);
    double t_relative = t_curr - solver_data_.State().step_start_time;
    step.LogOutletConditions(equations_, t_relative);
  }

  SolverData::SolverData() {
    // Route SUNDIALS errors to the engine log instead of stderr. SUNDIALS calls
    // every handler on the context's stack, so the default one (which writes to
    // stderr through the SUNDIALS logger) is removed first.
    if (sunctx_) {
      SUNContext_ClearErrHandlers(sunctx_);
      SUNContext_PushErrHandler(sunctx_, &SolverData::OnSundialsError, this);
    }
  }

  void SolverData::OnSundialsError(int /*line*/, const char* func, const char* /*file*/, const char* msg,
                                   SUNErrCode code, void* data, SUNContext /*ctx*/) {
    auto* self = static_cast<SolverData*>(data);
    if (!self) return;
    std::string text = func ? std::string(func) + ": " : std::string();
    text += msg ? msg : SUNGetErrMsg(code);
    while (!text.empty() && (text.back() == '\n' || text.back() == ' ')) text.pop_back();
    self->last_message_ = text;
    if (self->message_sink_) self->message_sink_(text);
  }

  std::string SolverData::TakeLastMessage() {
    std::string m;
    m.swap(last_message_);
    return m;
  }

  SolverData::~SolverData() {
    Free();
    // The SUNContext is released afterwards by context_'s destructor, once
    // jacobian_ has also freed its vectors.
  }

  void SolverData::Free() {
    // The run state must not keep a pointer to the Jacobian of a freed integrator.
    run_state_.jacobian = nullptr;
    end_condition_armed_ = false;
    restart_after_root_ = false;
    if (ida_mem_) {
      IDAFree(&ida_mem_);
      ida_mem_ = nullptr;
    }
    if (LS_) {
      SUNLinSolFree(LS_);
      LS_ = nullptr;
    }
    if (A_) {
      SUNMatDestroy(A_);
      A_ = nullptr;
    }
    if (y_) {
      N_VDestroy_Serial(y_);
      y_ = nullptr;
    }
    if (yp_) {
      N_VDestroy_Serial(yp_);
      yp_ = nullptr;
    }
    if (id_) {
      N_VDestroy_Serial(id_);
      id_ = nullptr;
    }
    if (abstol_vec_) {
      N_VDestroy_Serial(abstol_vec_);
      abstol_vec_ = nullptr;
    }
    if (ewt_) {
      N_VDestroy_Serial(ewt_);
      ewt_ = nullptr;
    }
    if (ele_) {
      N_VDestroy_Serial(ele_);
      ele_ = nullptr;
    }
    for (N_Vector* v : { &y_interp_, &yp_interp_, &yQ_, &yQ_tmp_ }) {
      if (*v) {
        N_VDestroy_Serial(*v);
        *v = nullptr;
      }
    }
    quad_carry_.clear();
    quad_layout_ = KpiQuadratureLayout{};
  }

  RunContext& SolverData::BindRunContext(UserData& user_data, Equations& equations) {
    if (!run_context_ || &run_context_->Data() != &user_data || &run_context_->Eq() != &equations)
      run_context_.emplace(user_data, equations, run_state_);
    return *run_context_;
  }

  int SolverData::Initialise(UserData& user_data, Equations& equations, std::string& error_message) {
    // Release the previous run's integrator: IntegrateCycle re-initialises the
    // same SolverData on every call (e.g. once per optimiser evaluation).
    Free();
    stats_carry_ = IntegrationStats{};
    recovered_steps_ = 0;
    last_message_.clear();

    auto& state = equations;
    auto& settings = user_data.settings;

    int sys_size = state.GetSystemSize(); 
    if (sys_size <= 0) {
      error_message += ("Invalid system size: " + std::to_string(sys_size));
      // `false` here would be 0 == IDA_SUCCESS, so callers testing
      // `flag != IDA_SUCCESS` would proceed with nothing allocated.
      return IDA_ILL_INPUT;
    }

    y_ = N_VNew_Serial(sys_size, sunctx_);
    yp_ = N_VNew_Serial(sys_size, sunctx_);
    id_ = N_VNew_Serial(sys_size, sunctx_);
    abstol_vec_ = N_VNew_Serial(sys_size, sunctx_);
    ewt_ = N_VNew_Serial(sys_size, sunctx_); // scratch for convergence metrics
    ele_ = N_VNew_Serial(sys_size, sunctx_);
    y_interp_ = N_VNew_Serial(sys_size, sunctx_);
    yp_interp_ = N_VNew_Serial(sys_size, sunctx_);
    
    // Pack initial conditions
    sunrealtype* y_data = N_VGetArrayPointer(y_);
    sunrealtype* yp_data = N_VGetArrayPointer(yp_);
    sunrealtype* id_data = N_VGetArrayPointer(id_);
    sunrealtype* abstol_data = N_VGetArrayPointer(abstol_vec_);
    
    state.PackBanded(y_data, yp_data);
    state.SetIDBanded(id_data);
    state.SetToleranceVectorBanded(abstol_data);
    
    // Create and configure IDA
    ida_mem_ = IDACreate(sunctx_);
    if (!ida_mem_) {
      error_message += ("Failed to create IDA memory");
      return IDA_MEM_NULL;
    }

    int retval = IDAInit(ida_mem_, UpdateResiduals, 0.0, y_, yp_);
    if (retval != IDA_SUCCESS) {
      error_message += ("IDAInit failed with code: " + std::to_string(retval));
      return retval;
    }

    RunContext& context = BindRunContext(user_data, equations);
    retval = IDASetUserData(ida_mem_, &context);
    if (retval != IDA_SUCCESS) {
      error_message += ("IDASetUserData failed with code: " + std::to_string(retval));
      return retval;
    }

    retval = IDASVtolerances(ida_mem_, RelativeTolerance(settings), abstol_vec_);
    if (retval != IDA_SUCCESS) {
      error_message += ("IDASVtolerances failed with code: " + std::to_string(retval));
      return retval;
    }

    retval = IDASetId(ida_mem_, id_);
    if (retval != IDA_SUCCESS) {
      error_message += ("IDASetId failed with code: " + std::to_string(retval));
      return retval;
    }

    // The banded layout is cell-major. BandReach covers every coupling of
    // every scheme (pinned by JacobianBand.* in test_jacobian_band.cpp) and is
    // the reach the band audits scan. The matrix itself is sized from the
    // reach a DQ probe measures at the initial state (about 12 / 16 instead of
    // 20 / 20 at neq = 10); a coupling later found outside it widens the band
    // to the full reach (WidenBand, called from the one-step loop).
    const sunindextype reach = BandReach(user_data, equations);
    sunindextype mu = reach; // Upper bandwidth
    sunindextype ml = reach; // Lower bandwidth
    if (settings.band_from_probe_) {
      sunindextype mu_p = 0, ml_p = 0;
      if (BandedJacobian::ProbeBandwidth(state, context, sunctx_, y_, yp_, abstol_vec_, reach, mu_p, ml_p)
          && mu_p > 0 && ml_p > 0) {
        mu = SUNMIN(reach, mu_p);
        ml = SUNMIN(reach, ml_p);
        if (settings.band_probe_shrink_for_testing_ > 0) {
          mu = SUNMAX(1, mu - settings.band_probe_shrink_for_testing_);
          ml = SUNMAX(1, ml - settings.band_probe_shrink_for_testing_);
        }
      }
    }
    band_mu_ = mu;
    band_ml_ = ml;
    band_reach_ = reach;
    band_widened_ = false;
    
    A_ = SUNBandMatrix(sys_size, mu, ml, sunctx_);
    if (!A_) {
      error_message += ("Failed to create banded matrix");
      return IDA_ILL_INPUT;
    }
    
    LS_ = SUNLinSol_Band(y_, A_, sunctx_);
    if (!LS_) {
      error_message += ("Failed to create banded linear solver");
      return IDA_ILL_INPUT;
    }

    retval = IDASetLinearSolver(ida_mem_, LS_, A_);
    if (retval != IDA_SUCCESS) {
      error_message += ("IDASetLinearSolver failed with code: " + std::to_string(retval));
      return retval;
    }

    custom_jacobian_ = settings.jacobian_mode_ != JacobianMode::IdaInternal;
    run_state_.jacobian = nullptr;
    if (custom_jacobian_) {
      jacobian_.Initialise(ida_mem_, state, sunctx_, mu, ml, settings.jacobian_mode_,
                           settings.record_jacobian_pattern_, reach, reach);
      jacobian_.SetLearnOnceForTesting(settings.jacobian_learn_once_for_testing_);
      jacobian_.SetReactionIncrement(user_data.model_options_.reaction_increment);
      jacobian_.SetEvaluationObserver(user_data.model_options_.jacobian_observer);
      run_state_.jacobian = &jacobian_;
      retval = IDASetJacFn(ida_mem_, BandedJacobianFn);
      if (retval != IDA_SUCCESS) {
        error_message += ("IDASetJacFn failed with code: " + std::to_string(retval));
        return retval;
      }
    }

    // Apply IDA settings
    retval = ApplyIDASettings(ida_mem_, settings);
    if (retval != IDA_SUCCESS) {
      error_message += ("Applying the solver settings failed with code: " + std::to_string(retval)
                        + ". Please check the solver settings (e.g. the maximum BDF order must be 1-5).");
      return retval;
    }

    // KPI quadratures (kpi_quadrature.h). Optional extras: if IDAS cannot set
    // them up, the run goes on without them.
    if (settings.kpi_quadratures_) {
      quad_layout_ = KpiQuadratureLayout::For(user_data, equations);
      const int nq = quad_layout_.Size();
      if (nq > 0) {
        yQ_ = N_VNew_Serial(nq, sunctx_);
        yQ_tmp_ = N_VNew_Serial(nq, sunctx_);
        bool ok = yQ_ && yQ_tmp_;
        if (ok) {
          N_VConst(0.0, yQ_);
          ok = IDAQuadInit(ida_mem_, KpiQuadratureRhs, yQ_) == IDA_SUCCESS;
        }
        if (ok) ok = IDASetQuadErrCon(ida_mem_, settings.quadrature_error_control_ ? SUNTRUE : SUNFALSE) == IDA_SUCCESS;
        if (ok && settings.quadrature_error_control_)
          ok = IDAQuadSStolerances(ida_mem_, RelativeTolerance(settings), settings.quadrature_abstol_) == IDA_SUCCESS;
        if (!ok) {
          // IDAFree releases the quadrature memory with the rest; just stop
          // using it. IDAS integrates quadratures only after IDAQuadInit
          // succeeded, and IDASetQuadErrCon(false) leaves them out of the
          // error test, so a half set-up is harmless.
          if (ida_mem_) IDASetQuadErrCon(ida_mem_, SUNFALSE);
          for (N_Vector* v : { &yQ_, &yQ_tmp_ }) {
            if (*v) { N_VDestroy_Serial(*v); *v = nullptr; }
          }
        } else {
          quad_carry_.assign(nq, 0.0);
        }
      }
    }

    // Compute consistent initial conditions
    retval = IDACalcIC(ida_mem_, IDA_YA_YDP_INIT, 1e-9);
    if (retval != IDA_SUCCESS) {
      ChunkStatus temp;
      temp.Failed("", retval);
      error_message += "Initial condition calculation failed. " + temp.GetFlagMessage()
                    + "Please check that your initial conditions are consistent with "
                    + "the boundary conditions of the first step."
                    + ResidualErrorSuffix(run_state_);
      return retval;
    }

    // IDACalcIC leaves the corrected values in IDA's history array, not in
    // y_ / yp_ (which still hold the initial guess). Fetch them (only possible
    // before the first IDASolve) so y_ / yp_ and the state logged at t = 0 are
    // the consistent initial condition IDA actually integrates from.
    retval = IDAGetConsistentIC(ida_mem_, y_, yp_);
    if (retval != IDA_SUCCESS) {
      error_message += ("IDAGetConsistentIC failed with code: " + std::to_string(retval));
      return retval;
    }
    state.UnpackBanded(y_data, yp_data);

    return IDA_SUCCESS;
  }

  double SolverData::GetTime() const {
    double time = 0.0;
    int flag = IDAGetCurrentTime(ida_mem_, &time);
    return time;
  }

  int SolverData::SetStopTime(double t_final) {
    int flag = IDASetStopTime(ida_mem_, t_final);
    return flag;  
  }

  int SolverData::OneStep(double t_final, double& t_curr) {
    int flag = IDASolve(ida_mem_, t_final, &t_curr, y_, yp_, IDA_ONE_STEP);
    return flag;
  }

  int SolverData::SetInitStep(double h) {
    if (!ida_mem_ || h <= 0.0) return IDA_ILL_INPUT;
    return IDASetInitStep(ida_mem_, h);
  }

  void SolverData::ResetInitStep(const IDASettings& settings) {
    if (!ida_mem_) return;
    const double h0 = settings.init_step.Get();
    IDASetInitStep(ida_mem_, h0 > 0.0 ? h0 : 0.0);
  }

  double SolverData::GetActualInitStep() const {
    double h0 = 0.0;
    if (ida_mem_) IDAGetActualInitStep(ida_mem_, &h0);
    return h0;
  }

  SolverData::StepRetry SolverData::PrepareStepRetry(int flag, double min_step) {
    StepRetry r;
    if (!ida_mem_) return r;

    // The step IDA attempted last (and failed with): IDA has already shrunk it
    // through its own error-test / convergence-failure handling.
    double h_cur = 0.0;
    IDAGetCurrentStep(ida_mem_, &h_cur);
    h_cur = std::abs(h_cur);
    const double floor = (min_step > 0.0 ? min_step : 0.0);
    const bool at_floor = !(h_cur > floor * (1.0 + 1e-6));

    if (GetNumSteps() == 0) {
      // Before the first accepted step IDA restarts from hin on every IDASolve
      // call, and re-entering without a re-init would also re-scale its
      // already-scaled phi[1] (the predicted derivative). Restart cleanly at the
      // current point (y_/yp_ hold the initial values IDA returned) with hin
      // set to half the failed step.
      if (at_floor) return r;
      r.h = std::max(0.5 * h_cur, floor);
      IDASetInitStep(ida_mem_, r.h);
      if (ReInit(GetTime()) != IDA_SUCCESS) return StepRetry{};
      r.retry = true;
      r.restarted = true;
      ++recovered_steps_;
      return r;
    }

    // After an accepted step IDA ignores hin, but resets its per-step failure
    // counters on every IDASolve call: re-entering continues from its reduced
    // step with a fresh error-test / convergence-failure budget. That cannot
    // help once a step-size failure has driven the step to the min_step floor.
    const bool step_size_failure =
        (flag == IDA_ERR_FAIL || flag == IDA_CONV_FAIL || flag == IDA_REP_RES_ERR);
    if (step_size_failure && at_floor) {
      // A step-size collapse with history is usually a discontinuity that IDA's
      // multistep history cannot absorb, typically a boundary-condition switch
      // at a cycle-step boundary right after a short step (see
      // RestartFromConsistentIC). Restart once from the last accepted point;
      // if it collapses again before an accepted step, the nst == 0 branch
      // above refuses the retry.
      if (!RestartFromConsistentIC()) return r;
      r.retry = true;
      r.restarted = true;
      r.consistent_ic = true;
      r.h = GetInitStepSetting();
      ++recovered_steps_;
      return r;
    }
    r.retry = true;
    r.h = h_cur;
    ++recovered_steps_;
    return r;
  }

  double SolverData::GetInitStepSetting() const {
    void* ud = nullptr;
    if (!ida_mem_ || IDAGetUserData(ida_mem_, &ud) != IDA_SUCCESS || !ud) return 0.0;
    const double h0 = static_cast<RunContext*>(ud)->Data().settings.init_step.Get();
    return h0 > 0.0 ? h0 : 0.0;
  }

  bool SolverData::RestartFromConsistentIC() {
    // Every cycle step now starts here (RestartForNewStep). Before that, steps
    // ran back to back without re-initialising IDA, so a cycle-step
    // boundary that switches a boundary condition (e.g. a flow inlet to a
    // pressure outlet) made the algebraic ghost-cell values jump. IDA can
    // only absorb that jump with a step whose local error estimate, which
    // scales like h / h_prev times the jump, passes the error test. The first
    // step across therefore has to be a tiny fraction of the last step before
    // the boundary (~1e-8 for a 2 bar ghost-pressure jump at reltol 1e-8), and
    // the step after it smaller still, because the history then reads the
    // jump as an algebraic derivative of order jump / h. When
    // the last step before the boundary is a short remainder clipped by tstop,
    // the required step falls below min_step and the run fails at |h| = hmin.
    //
    // Restart from the last accepted point (which already satisfies the new
    // boundary conditions or lies just before the jump) with fresh history:
    // IDACalcIC makes the algebraic variables and differential derivatives
    // consistent. Algebraic derivatives are not part of the residual, so
    // IDACalcIC leaves them as given; zero them, because the values left from
    // the failed history (~1e17 Pa/s for a ghost pressure) would otherwise
    // put that jump straight back into the first predictor.
    void* ud = nullptr;
    if (!ida_mem_ || IDAGetUserData(ida_mem_, &ud) != IDA_SUCCESS || !ud) return false;
    UserData& user_data = static_cast<RunContext*>(ud)->Data();
    Equations& equations = static_cast<RunContext*>(ud)->Eq();

    const double t = GetTime();
    const sunrealtype* id = N_VGetArrayPointer(id_);
    sunrealtype* yp = N_VGetArrayPointer(yp_);
    const sunindextype n = N_VGetLength(yp_);
    for (sunindextype i = 0; i < n; ++i) {
      if (id[i] == 0.0) yp[i] = 0.0;
    }

    ResetInitStep(user_data.settings);
    int flag = ReInit(t);
    if (flag == IDA_SUCCESS) flag = IDACalcIC(ida_mem_, IDA_YA_YDP_INIT, t + 1e-8);
    if (flag == IDA_SUCCESS) flag = IDAGetConsistentIC(ida_mem_, y_, yp_);
    if (flag != IDA_SUCCESS) {
      // The run fails with the original IDA error; a residual exception thrown
      // during this attempt is not its cause.
      run_state_.TakeResidualError();
      return false;
    }
    equations.UnpackBanded(N_VGetArrayPointer(y_), N_VGetArrayPointer(yp_));
    return true;
  }

  bool SolverData::RestartForNewStep() {
    if (!ida_mem_ || (GetNumSteps() == 0 && !restart_after_root_)) return false;
    restart_after_root_ = false;
    void* ud = nullptr;
    if (IDAGetUserData(ida_mem_, &ud) != IDA_SUCCESS || !ud) return false;
    UserData& user_data = static_cast<RunContext*>(ud)->Data();
    Equations& equations = static_cast<RunContext*>(ud)->Eq();

    // The end-of-step point, to fall back on if the consistent IC fails
    // (RestartFromConsistentIC has re-initialised IDA by then).
    N_Vector y_end = N_VClone(y_);
    N_Vector yp_end = N_VClone(yp_);
    N_VScale(1.0, y_, y_end);
    N_VScale(1.0, yp_, yp_end);
    const double t = GetTime();

    const bool consistent = RestartFromConsistentIC();
    if (!consistent) {
      N_VScale(1.0, y_end, y_);
      N_VScale(1.0, yp_end, yp_);
      const sunrealtype* id = N_VGetArrayPointer(id_);
      sunrealtype* yp = N_VGetArrayPointer(yp_);
      const sunindextype n = N_VGetLength(yp_);
      for (sunindextype i = 0; i < n; ++i) {
        if (id[i] == 0.0) yp[i] = 0.0;
      }
      ResetInitStep(user_data.settings);
      ReInit(t);
      equations.UnpackBanded(N_VGetArrayPointer(y_), N_VGetArrayPointer(yp_));
    }
    N_VDestroy(y_end);
    N_VDestroy(yp_end);
    return true;
  }

  namespace {
    // IDA root function of a step's end condition: g = p_end - p_target, with
    // p_end the bed-end face pressure of the state at (t, y).
    int EndPressureRootFn(sunrealtype /*t*/, N_Vector y, N_Vector yp, sunrealtype* g, void* ud) {
      Equations* equations = ud ? &static_cast<RunContext*>(ud)->Eq() : nullptr;
      const Step* step = equations ? equations->CurrentStep() : nullptr;
      if (!step) return -1;
      Equations& state = *equations;
      state.UnpackBanded(N_VGetArrayPointer(y), N_VGetArrayPointer(yp));
      const StepEndCondition& end = step->end_condition_;
      g[0] = SolverData::WatchedPressure(state, end) - end.pressure_.Get();
      return std::isfinite(g[0]) ? 0 : 1;
    }
  }  // namespace

  double SolverData::BedEndPressure(const Equations& state, BoundaryLocation location) {
    const auto& P = state.pressure.var;
    const size_t n = P.size();
    if (n < 2) return n == 1 ? P[0] : std::numeric_limits<double>::quiet_NaN();
    return location == BoundaryLocation::TOP ? 0.5 * (P[n - 1] + P[n - 2]) : 0.5 * (P[0] + P[1]);
  }

  double SolverData::EndCellPressure(const Equations& state, BoundaryLocation location) {
    const auto& P = state.pressure.var;
    const size_t n = P.size();
    if (n < 3) return n == 0 ? std::numeric_limits<double>::quiet_NaN() : P[n / 2];
    // The packed end cell, as the step-end pressures take it (no ghost, no
    // void cell); without the index list, the cell next to the ghost.
    const auto& packed = state.domain_vectors.bed_cell_indices;
    int idx = location == BoundaryLocation::TOP ? static_cast<int>(n) - 2 : 1;
    if (!packed.empty()) idx = location == BoundaryLocation::TOP ? packed.back() : packed.front();
    if (idx < 0 || static_cast<size_t>(idx) >= n) return std::numeric_limits<double>::quiet_NaN();
    return P[static_cast<size_t>(idx)];
  }

  double SolverData::WatchedPressure(const Equations& state, const StepEndCondition& end) {
    return end.point_ == EndPressurePoint::END_CELL ? EndCellPressure(state, end.location_)
                                                    : BedEndPressure(state, end.location_);
  }

  int SolverData::ArmEndCondition(const Step& step, UserData& user_data, Equations& equations) {
    if (!ida_mem_) return 0;
    const StepEndCondition& end = step.end_condition_;
    if (!end.Active()) {
      if (end_condition_armed_) {
        IDARootInit(ida_mem_, 0, nullptr);
        end_condition_armed_ = false;
      }
      return 0;
    }
    int direction = 0;
    switch (end.direction_) {
      case EndPressureDirection::RISING: direction = 1; break;
      case EndPressureDirection::FALLING: direction = -1; break;
      case EndPressureDirection::AUTO:
        direction = WatchedPressure(equations, end) < end.pressure_.Get() ? 1 : -1;
        break;
    }
    if (IDARootInit(ida_mem_, 1, EndPressureRootFn) != IDA_SUCCESS) return 0;
    IDASetRootDirection(ida_mem_, &direction);
    IDASetNoInactiveRootWarn(ida_mem_);
    end_condition_armed_ = true;
    return direction;
  }

  bool SolverData::StopAtRoot(double t_root) {
    if (!ida_mem_) return false;
    if (end_condition_armed_) {
      IDARootInit(ida_mem_, 0, nullptr);
      end_condition_armed_ = false;
    }
    if (ReInit(t_root) != IDA_SUCCESS) return false;
    restart_after_root_ = true;
    return true;
  }

  bool SolverData::BandNeedsWidening() const {
    return custom_jacobian_ && A_ && jacobian_.NumOutOfBand() > 0
        && (band_mu_ < band_reach_ || band_ml_ < band_reach_);
  }

  bool SolverData::WidenBand(UserData& user_data, Equations& equations) {
    if (!ida_mem_ || !A_ || !LS_) return false;
    const sunindextype n = N_VGetLength(y_);
    SUNMatrix A = SUNBandMatrix(n, band_reach_, band_reach_, sunctx_);
    SUNLinearSolver LS = A ? SUNLinSol_Band(y_, A, sunctx_) : nullptr;
    if (!A || !LS) {
      if (LS) SUNLinSolFree(LS);
      if (A) SUNMatDestroy(A);
      return false;
    }
    // IDASetLinearSolver releases IDA's interface to the old solver; the
    // objects themselves are ours to free. The next IDASolve after the
    // IDAReInit below runs IDA's initial setup again, which initialises the
    // new linear solver and forces a fresh Jacobian.
    if (IDASetLinearSolver(ida_mem_, LS, A) != IDA_SUCCESS) {
      SUNLinSolFree(LS);
      SUNMatDestroy(A);
      return false;
    }
    SUNLinSolFree(LS_);
    SUNMatDestroy(A_);
    LS_ = LS;
    A_ = A;
    band_mu_ = band_reach_;
    band_ml_ = band_reach_;
    band_widened_ = true;
    jacobian_.ResizeBand(band_reach_, band_reach_);
    if (IDASetJacFn(ida_mem_, BandedJacobianFn) != IDA_SUCCESS) return false;
    (void)user_data;
    return RestartFromConsistentIC();
  }

  int SolverData::Reinitialise(UserData& user_data, Equations& equations) {
    double t_curr = GetTime();

    // Save current solver state in case reinitialisation fails
    N_Vector y_backup = N_VClone(y_);
    N_Vector yp_backup = N_VClone(yp_);
    N_VScale(1.0, y_, y_backup);
    N_VScale(1.0, yp_, yp_backup);

    // Pack accelerated state
    sunrealtype* y_data = N_VGetArrayPointer(y_);
    sunrealtype* yp_data = N_VGetArrayPointer(yp_);
    equations.PackBanded(y_data, yp_data);

    ResetInitStep(user_data.settings);
    int flag = ReInit(t_curr);
    if (flag == IDA_SUCCESS) {
      flag = IDACalcIC(ida_mem_, IDA_YA_YDP_INIT, t_curr + 1e-8);
    }

    if (flag != IDA_SUCCESS) {
      // The run carries on from the restored state; don't let a residual
      // exception from the abandoned re-seed be blamed for a later failure.
      run_state_.TakeResidualError();
      // Restore original solver state
      N_VScale(1.0, y_backup, y_);
      N_VScale(1.0, yp_backup, yp_);
      ReInit(t_curr);
      // Restore state vectors
      equations.UnpackBanded(N_VGetArrayPointer(y_), N_VGetArrayPointer(yp_));
    }

    N_VDestroy(y_backup);
    N_VDestroy(yp_backup);
    return IDA_SUCCESS;
  }

  bool SolverData::ValidateAndCommitReseed(UserData& user_data, Equations& equations, double probe_dt,
                                           std::string* reason) {
    // Precondition: `equations` hold the extrapolated (accelerated) state and
    // the first step's BC context is set; the live integrator (ida_mem_, y_, yp_)
    // is still at the cycle boundary and has NOT been re-initialised.
    auto& state = equations;
    auto& settings = user_data.settings;
    const double t0 = GetTime();
    const int sys_size = state.GetSystemSize();
    const sunindextype bw = BandReach(user_data, equations);

    // Buffer the extrapolated state so it can be re-applied after validation
    // (residual evaluations during the scratch solve overwrite equations).
    N_Vector y_acc = N_VClone(y_);
    N_Vector yp_acc = N_VClone(yp_);
    state.PackBanded(N_VGetArrayPointer(y_acc), N_VGetArrayPointer(yp_acc));

    // Working copies for the throwaway integrator.
    N_Vector ys = N_VClone(y_acc);
    N_Vector yps = N_VClone(yp_acc);
    N_VScale(1.0, y_acc, ys);
    N_VScale(1.0, yp_acc, yps);

    void* scratch = IDACreate(sunctx_);
    SUNMatrix As = nullptr;
    SUNLinearSolver LSs = nullptr;
    bool ok = (scratch != nullptr);
    if (ok) ok = (IDAInit(scratch, UpdateResiduals, t0, ys, yps) == IDA_SUCCESS);
    if (ok) {
      IDASetUserData(scratch, &BindRunContext(user_data, equations));
      IDASVtolerances(scratch, RelativeTolerance(settings), abstol_vec_);
      IDASetId(scratch, id_);
      As = SUNBandMatrix(sys_size, bw, bw, sunctx_);
      LSs = As ? SUNLinSol_Band(ys, As, sunctx_) : nullptr;
      ok = (As && LSs);
      if (ok) {
        IDASetLinearSolver(scratch, LSs, As);
        ok = (ApplyIDASettings(scratch, settings) == IDA_SUCCESS)
          && (IDACalcIC(scratch, IDA_YA_YDP_INIT, t0 + 1e-8) == IDA_SUCCESS);
      }
    }
    if (ok) {
      // March a short interval: a non-integrable re-seed trips the error test
      // repeatedly down to h = hmin within the first few internal steps.
      const double target = t0 + probe_dt;
      IDASetStopTime(scratch, target);
      double tc = t0;
      for (int i = 0; i < 100; ++i) {
        int f = IDASolve(scratch, target, &tc, ys, yps, IDA_ONE_STEP);
        if (f < 0) { ok = false; break; }
        if (f == IDA_TSTOP_RETURN || tc >= target) break;
      }
    }

    if (scratch) IDAFree(&scratch);
    if (LSs) SUNLinSolFree(LSs);
    if (As) SUNMatDestroy(As);
    N_VDestroy(ys);
    N_VDestroy(yps);

    std::string why = ok ? "" : "re-seed not integrable";
    if (ok) {
      // Commit: re-seed the live integrator with the (validated) extrapolated
      // state. The same IDACalcIC succeeded on the scratch copy, so it should
      // succeed here too, but check: IDAReInit has already discarded the live
      // history, so on failure fall back to the pre-reseed state below.
      N_Vector y_pre = N_VClone(y_);
      N_Vector yp_pre = N_VClone(yp_);
      N_VScale(1.0, y_, y_pre);
      N_VScale(1.0, yp_, yp_pre);

      N_VScale(1.0, y_acc, y_);
      N_VScale(1.0, yp_acc, yp_);
      ResetInitStep(settings);
      int flag = ReInit(t0);
      if (flag != IDA_SUCCESS) {
        why = "live IDAReInit failed with code " + std::to_string(flag);
      } else {
        flag = IDACalcIC(ida_mem_, IDA_YA_YDP_INIT, t0 + 1e-8);
        if (fail_next_reseed_commit_for_testing_) flag = IDA_NO_RECOVERY;
        if (flag != IDA_SUCCESS) {
          why = "live IDACalcIC failed with code " + std::to_string(flag);
        } else {
          // The corrected IC lives in IDA's history array, not y_ / yp_: fetch it
          // so the state (and the first logged row of the accelerated cycle) is
          // the one IDA integrates from, not the uncorrected extrapolation.
          flag = IDAGetConsistentIC(ida_mem_, y_, yp_);
          if (flag != IDA_SUCCESS) {
            why = "IDAGetConsistentIC failed with code " + std::to_string(flag);
          }
        }
      }
      fail_next_reseed_commit_for_testing_ = false;

      if (flag == IDA_SUCCESS) {
        restart_after_root_ = false;  // the re-seed is a consistent start already
        state.UnpackBanded(N_VGetArrayPointer(y_), N_VGetArrayPointer(yp_));
      } else {
        // The live integrator is half re-initialised. Restart it from the
        // pre-reseed state (its multistep history is gone, so it restarts at
        // order 1) and continue the un-accelerated trajectory.
        ok = false;
        N_VScale(1.0, y_pre, y_);
        N_VScale(1.0, yp_pre, yp_);
        ResetInitStep(settings);
        flag = ReInit(t0);
        if (flag != IDA_SUCCESS) {
          why += "; restoring the pre-reseed state failed with code " + std::to_string(flag);
        }
      }
      N_VDestroy(y_pre);
      N_VDestroy(yp_pre);
    }
    if (!ok) {
      // Reject: the live integrator holds the good pre-acceleration state (with
      // its continuous history, unless a failed commit forced a restart from it).
      // Restore equations from it and carry on as if no acceleration had
      // been attempted.
      state.UnpackBanded(N_VGetArrayPointer(y_), N_VGetArrayPointer(yp_));
      run_state_.TakeResidualError(); // a scratch-solve residual exception is not the run's failure
    }
    if (reason) *reason = why;

    N_VDestroy(y_acc);
    N_VDestroy(yp_acc);
    return ok;
  }


  void SolverData::Unpack(UserData& user_data, Equations& equations) {
    sunrealtype* y_data = N_VGetArrayPointer(y_);
    sunrealtype* yp_data = N_VGetArrayPointer(yp_);
    equations.UnpackBanded(y_data, yp_data);
    RunContext& context = BindRunContext(user_data, equations);
    equations.UpdateIndependentEquations(context);
    equations.UpdateDiagnosticEquations(context);
  }

  bool SolverData::UnpackInterpolated(UserData& user_data, Equations& equations, double t) {
    if (!ida_mem_ || !y_interp_ || !yp_interp_) return false;
    if (IDAGetDky(ida_mem_, t, 0, y_interp_) != IDA_SUCCESS) return false;
    if (IDAGetDky(ida_mem_, t, 1, yp_interp_) != IDA_SUCCESS) return false;
    equations.UnpackBanded(N_VGetArrayPointer(y_interp_), N_VGetArrayPointer(yp_interp_));
    RunContext& context = BindRunContext(user_data, equations);
    equations.UpdateIndependentEquations(context);
    equations.UpdateDiagnosticEquations(context);
    return true;
  }

  IntegrationStats SolverData::IdaCounters() const {
    IntegrationStats stats;
    if (ida_mem_) {
      IDAGetNumSteps(ida_mem_, &stats.num_steps);
      IDAGetNumResEvals(ida_mem_, &stats.num_res_evals);
      IDAGetNumNonlinSolvIters(ida_mem_, &stats.num_nonlin_iters);
      IDAGetNumErrTestFails(ida_mem_, &stats.num_err_test_fails);
      IDAGetNumNonlinSolvConvFails(ida_mem_, &stats.num_conv_fails);
      IDAGetNumLinResEvals(ida_mem_, &stats.num_lin_res_evals);
      IDAGetNumJacEvals(ida_mem_, &stats.num_jac_evals);
      IDAGetNumLinSolvSetups(ida_mem_, &stats.num_lin_setups);
    }
    return stats;
  }

  IntegrationStats SolverData::GetStatistics() const {
    IntegrationStats stats = IdaCounters();
    stats.num_steps += stats_carry_.num_steps;
    stats.num_res_evals += stats_carry_.num_res_evals;
    stats.num_nonlin_iters += stats_carry_.num_nonlin_iters;
    stats.num_err_test_fails += stats_carry_.num_err_test_fails;
    stats.num_conv_fails += stats_carry_.num_conv_fails;
    stats.num_lin_res_evals += stats_carry_.num_lin_res_evals;
    stats.num_jac_evals += stats_carry_.num_jac_evals;
    stats.num_lin_setups += stats_carry_.num_lin_setups;
    if (ida_mem_ && custom_jacobian_) stats.num_lin_res_evals += jacobian_.NumResidualEvals();
    stats.recovered_steps = recovered_steps_;
    return stats;
  }

  int SolverData::ReInit(double t) {
    const IntegrationStats c = IdaCounters();
    stats_carry_.num_steps += c.num_steps;
    stats_carry_.num_res_evals += c.num_res_evals;
    stats_carry_.num_nonlin_iters += c.num_nonlin_iters;
    stats_carry_.num_err_test_fails += c.num_err_test_fails;
    stats_carry_.num_conv_fails += c.num_conv_fails;
    stats_carry_.num_lin_res_evals += c.num_lin_res_evals;
    stats_carry_.num_jac_evals += c.num_jac_evals;
    stats_carry_.num_lin_setups += c.num_lin_setups;
    // KPI quadratures: keep what was integrated up to t, then restart IDAS's
    // quadrature history from zero along with the solution's.
    if (yQ_) {
      std::vector<double> current;
      CurrentQuadratures(t, current);
      for (size_t i = 0; i < quad_carry_.size() && i < current.size(); ++i) quad_carry_[i] += current[i];
    }
    if (reinit_observer_) reinit_observer_->BeforeReInit(ida_mem_, t);
    int flag = IDAReInit(ida_mem_, t, y_, yp_);
    if (flag == IDA_SUCCESS && yQ_) {
      N_VConst(0.0, yQ_);
      flag = IDAQuadReInit(ida_mem_, yQ_);
    }
    if (flag == IDA_SUCCESS && reinit_observer_) flag = reinit_observer_->AfterReInit(ida_mem_, t);
    return flag;
  }

  void SolverData::CurrentQuadratures(double t, std::vector<double>& out) const {
    out.assign(quad_carry_.size(), 0.0);
    if (!yQ_ || !ida_mem_ || out.empty()) return;
    long int nst = 0;
    IDAGetNumSteps(ida_mem_, &nst);
    if (nst == 0) return;  // no step since IDAQuadInit / IDAQuadReInit: still zero
    if (IDAGetQuadDky(ida_mem_, t, 0, yQ_tmp_) != IDA_SUCCESS) {
      std::fill(out.begin(), out.end(), std::numeric_limits<double>::quiet_NaN());
      return;
    }
    const sunrealtype* q = N_VGetArrayPointer(yQ_tmp_);
    for (size_t i = 0; i < out.size(); ++i) out[i] = q[i];
  }

  void SolverData::BeginQuadratureStep() {
    if (!yQ_) return;
    // Usually RestartForNewStep has just re-initialised IDAS (current = 0);
    // otherwise subtract what is there.
    CurrentQuadratures(GetTime(), quad_carry_);
    for (double& v : quad_carry_) v = -v;
  }

  bool SolverData::StepQuadratures(std::vector<double>& out) const {
    if (!yQ_) return false;
    CurrentQuadratures(GetTime(), out);
    for (size_t i = 0; i < out.size() && i < quad_carry_.size(); ++i) out[i] += quad_carry_[i];
    return true;
  }

  double SolverData::GetLastStep() const {
    double h = 0.0;
    if (ida_mem_) IDAGetLastStep(ida_mem_, &h);
    return h;
  }

  // WRMS norm of IDA's estimated local error, weighted by the error weights
  // ewt = 1/(reltol*|y| + abstol). This is the quantity IDA drives below 1 in
  // its error test, so it is the natural per-step "error" for a convergence
  // monitor: when it approaches 1, the step size is throttled back.
  double SolverData::GetErrorNorm() const {
    if (!ida_mem_ || !ewt_ || !ele_) return 0.0;
    if (IDAGetErrWeights(ida_mem_, ewt_) != IDA_SUCCESS) return 0.0;
    if (IDAGetEstLocalErrors(ida_mem_, ele_) != IDA_SUCCESS) return 0.0;
    return N_VWrmsNorm(ele_, ewt_);
  }

  std::string SolverData::DescribeLargestLocalError(const Equations& state) const {
    if (!ida_mem_ || !ewt_ || !ele_) return "?";
    if (IDAGetErrWeights(ida_mem_, ewt_) != IDA_SUCCESS) return "?";
    if (IDAGetEstLocalErrors(ida_mem_, ele_) != IDA_SUCCESS) return "?";
    const sunrealtype* e = N_VGetArrayPointer(ele_);
    const sunrealtype* w = N_VGetArrayPointer(ewt_);
    const sunindextype n = N_VGetLength(ele_);
    sunindextype worst = 0;
    double worst_value = -1.0;
    for (sunindextype i = 0; i < n; ++i) {
      const double v = std::abs(e[i] * w[i]);
      if (v > worst_value) { worst_value = v; worst = i; }
    }
    return state.DescribeBandedIndex(static_cast<size_t>(worst));
  }

  bool SolverData::LargestLocalErrorLocation(int& cell, std::string& component) const {
    if (!ida_mem_ || !ewt_ || !ele_ || !custom_jacobian_) return false;
    if (IDAGetErrWeights(ida_mem_, ewt_) != IDA_SUCCESS) return false;
    if (IDAGetEstLocalErrors(ida_mem_, ele_) != IDA_SUCCESS) return false;
    const sunrealtype* e = N_VGetArrayPointer(ele_);
    const sunrealtype* w = N_VGetArrayPointer(ewt_);
    const sunindextype n = std::min<sunindextype>(N_VGetLength(ele_), jacobian_.Size());
    sunindextype worst = -1;
    double worst_value = -1.0;
    for (sunindextype i = 0; i < n; ++i) {
      const double v = std::abs(e[i] * w[i]);
      if (v > worst_value) { worst_value = v; worst = i; }
    }
    if (worst < 0) return false;
    cell = jacobian_.CellOf(worst);
    component = jacobian_.ComponentOf(jacobian_.VariableOf(worst));
    return true;
  }

  long int SolverData::GetNumSteps() const {
    long int n = 0;
    if (ida_mem_) IDAGetNumSteps(ida_mem_, &n);
    return n;
  }

  void CoupledSolver::PrintStatistics() const {
    auto stats = solver_data_.GetStatistics();
    std::cout << "Statistics:" << std::endl;
    std::cout << "  Number of steps: " << stats.num_steps << std::endl;
    std::cout << "  Number of residual evals: " << stats.num_res_evals << std::endl;
    std::cout << "  Number of nonlinear iterations: " << stats.num_nonlin_iters << std::endl;
    std::cout << "  Number of error test failures: " << stats.num_err_test_fails << std::endl;
    std::cout << "  Number of convergence failures: " << stats.num_conv_fails << std::endl;
    std::cout << "  Number of Jacobian evals: " << stats.num_jac_evals << std::endl;
    std::cout << "  Number of linear solver setups: " << stats.num_lin_setups << std::endl;
    std::cout << "  Number of Jacobian (DQ) residual evals: " << stats.num_lin_res_evals << std::endl;
    std::cout << "  Number of recovered steps: " << stats.recovered_steps << std::endl;
  }

} // end adsim namespace
