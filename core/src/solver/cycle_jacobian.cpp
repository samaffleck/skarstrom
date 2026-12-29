/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/cycle_jacobian.h"

#include "adsim/objects/user_data.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/cycle.h"
#include "adsim/solver/jacobian.h"

#include <idas/idas.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_band.h>
#include <sunmatrix/sunmatrix_band.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <optional>

namespace adsim {

  namespace {

    using Clock = std::chrono::steady_clock;
    double Seconds(Clock::time_point since) {
      return std::chrono::duration<double>(Clock::now() - since).count();
    }

    // One row for each state entry, one column for each direction. By rows, so
    // that an elimination step is one long vector operation over all columns.
    using Rows = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

    // S on an accepted point.
    struct SensitivityPoint {
      double t = 0.0;
      Rows s;
    };

    // The derivative at t[0] of the polynomial through the points t[0..k]
    // (variable-step BDF of order k): y'(t[0]) = sum_i weights[i] y(t[i]).
    std::vector<double> BdfWeights(const std::vector<double>& t) {
      const size_t k = t.size() - 1;
      std::vector<double> a(k + 1, 0.0);
      for (size_t i = 1; i <= k; ++i) {
        a[0] += 1.0 / (t[0] - t[i]);
        double w = 1.0 / (t[i] - t[0]);
        for (size_t m = 1; m <= k; ++m)
          if (m != i) w *= (t[0] - t[m]) / (t[i] - t[m]);
        a[i] = w;
      }
      return a;
    }

    // Solves A X = B for all columns of B in place, with the factors of
    // SUNDlsMat_bandGBTRF (its substitution, SUNDlsMat_bandGBTRS, by rows).
    void BandSolveRows(sunrealtype** a, sunindextype n, sunindextype smu, sunindextype ml,
                       const std::vector<sunindextype>& pivots, Rows& b) {
      const Eigen::Index columns = b.cols();
      const auto axpy = [columns](double f, const double* x, double* y) {
        for (Eigen::Index c = 0; c < columns; ++c) y[c] += f * x[c];
      };
      for (sunindextype k = 0; k < n - 1; ++k) {
        const sunindextype l = pivots[static_cast<size_t>(k)];
        if (l != k) b.row(l).swap(b.row(k));
        const sunrealtype* diag = a[k] + smu;
        const sunindextype last = std::min(n - 1, k + ml);
        for (sunindextype i = k + 1; i <= last; ++i)
          if (diag[i - k] != 0.0) axpy(diag[i - k], b.row(k).data(), b.row(i).data());
      }
      for (sunindextype k = n - 1; k >= 0; --k) {
        const sunrealtype* diag = a[k] + smu;
        b.row(k) /= diag[0];
        for (sunindextype i = std::max<sunindextype>(0, k - smu); i < k; ++i)
          if (diag[i - k] != 0.0) axpy(-diag[i - k], b.row(k).data(), b.row(i).data());
      }
    }

    // Why the deck is outside the scope (empty: inside).
    std::string OutOfScope(UserData& data) {
      Cycle& cycle = data.cycle;
      if (cycle.step_list_.empty()) return "the cycle has no steps";
      if (!GetConnectedEndpoints(cycle.step_list_).empty()) return "connected streams are not supported";
      if (cycle.HasEndConditions()) return "steps that end on a pressure are not supported";
      for (Step& step : cycle.step_list_) {
        for (IBoundaryCondition* bc : {step.bottom_boundary_condition_.get(), step.top_boundary_condition_.get()}) {
          if (auto* flow = dynamic_cast<FlowBoundaryCondition*>(bc)) {
            for (const auto& stream : flow->streams_)
              if (stream && stream->buffer_tank_.IsActive()) return "buffer tanks are not supported";
          } else if (auto* pressure = dynamic_cast<PressureBoundaryCondition*>(bc)) {
            if (pressure->buffer_tank_.IsActive()) return "buffer tanks are not supported";
          }
        }
      }
      return {};
    }

  }  // namespace

  struct CycleJacobian::Impl {
    explicit Impl(UserData& d, const CycleJacobianOptions& o) : data(d), options(o) {}
    ~Impl() {
      for (N_Vector v : {residual, tmp1, tmp2, tmp3})
        if (v) N_VDestroy(v);
      if (iteration) SUNMatDestroy(iteration);
      if (doubled) SUNMatDestroy(doubled);
    }

    UserData& data;
    CycleJacobianOptions options;
    Equations state;
    SolverData solver;  // after `state`: released first
    std::vector<size_t> differential;
    CycleJacobianStats stats;

    // The linearisation: an own coloured builder, so that the integrator's
    // (its audit counts, and with them its steps) is left alone.
    std::unique_ptr<BandedJacobian> builder;
    sunindextype mu = -1, ml = -1;
    SUNMatrix iteration = nullptr;  // F_y + a_0 F_y'
    SUNMatrix doubled = nullptr;    // F_y + 2 a_0 F_y'
    N_Vector residual = nullptr, tmp1 = nullptr, tmp2 = nullptr, tmp3 = nullptr;
    std::vector<sunindextype> pivots;

    // y and y' of the last good cycle boundary. A cycle that fails leaves the
    // integrator somewhere inside it, from where the consistent-IC solve of
    // the next evaluation may not converge.
    std::vector<double> good_y, good_yp;
    void KeepBoundary() {
      const sunindextype n = N_VGetLength(Y());
      good_y.assign(N_VGetArrayPointer(Y()), N_VGetArrayPointer(Y()) + n);
      good_yp.assign(N_VGetArrayPointer(Yp()), N_VGetArrayPointer(Yp()) + n);
    }
    void RestoreBoundary() {
      std::copy(good_y.begin(), good_y.end(), N_VGetArrayPointer(Y()));
      std::copy(good_yp.begin(), good_yp.end(), N_VGetArrayPointer(Yp()));
    }

    std::deque<SensitivityPoint> history;  // newest first
    int skipped = 0;                       // accepted steps since the last sensitivity step

    N_Vector Y() const { return solver.StateVector(); }
    N_Vector Yp() const { return solver.DerivativeVector(); }

    std::string Initialise();
    void PrepareBuilder();
    std::string AdvanceSensitivity(double t, bool last);
    std::string RunCycle(bool with_jacobian);
  };

  std::string CycleJacobian::Impl::Initialise() {
    std::string why = OutOfScope(data);
    if (!why.empty()) return why;
    std::string error;
    if (!data.PerformChecks(error)) return "checks failed: " + error;
    // As CoupledSolver::Initialise, into equations of this object.
    data.Initialise(state);
    Step& first = data.cycle.step_list_[0];
    state.SetCurrentStep(&first);
    first.Initialise(state);
    if (options.reltol > 0.0) solver.SetRelativeTolerance(options.reltol);
    if (solver.Initialise(data, state, error) != IDA_SUCCESS) return "initialisation failed: " + error;
    for (auto& step : data.cycle.step_list_) step.ClearOutletConditions(state.Run());

    const sunrealtype* id = N_VGetArrayPointer(solver.IdVector());
    const sunindextype n = N_VGetLength(Y());
    for (sunindextype i = 0; i < n; ++i)
      if (id[i] == 1.0) differential.push_back(static_cast<size_t>(i));
    residual = N_VClone(Y());
    tmp1 = N_VClone(Y());
    tmp2 = N_VClone(Y());
    tmp3 = N_VClone(Y());
    pivots.resize(static_cast<size_t>(n));
    KeepBoundary();
    return {};
  }

  // (Re)builds the coloured builder and the matrices for the band of the
  // integrator's matrix (it can widen during a run).
  void CycleJacobian::Impl::PrepareBuilder() {
    if (builder && mu == solver.BandUpper() && ml == solver.BandLower()) return;
    mu = solver.BandUpper();
    ml = solver.BandLower();
    const sunindextype n = N_VGetLength(Y());
    if (iteration) SUNMatDestroy(iteration);
    if (doubled) SUNMatDestroy(doubled);
    iteration = SUNBandMatrix(n, mu, ml, Y()->sunctx);
    doubled = SUNBandMatrix(n, mu, ml, Y()->sunctx);
    builder = std::make_unique<BandedJacobian>();
    builder->Initialise(solver.IdaMemory(), state, Y()->sunctx, mu, ml, JacobianMode::Coloured, false);
    builder->SetReactionIncrement(data.model_options_.reaction_increment);
  }

  // Takes S to the accepted point t (or leaves it, options.stride).
  std::string CycleJacobian::Impl::AdvanceSensitivity(double t, bool last) {
    ++stats.steps;
    if (++skipped < std::max(1, options.stride) && !last) return {};
    if (!(t > history.front().t)) return {};
    skipped = 0;
    ++stats.sensitivity_steps;

    // The formula: its order and weights.
    int ida_order = 1;
    IDAGetLastOrder(solver.IdaMemory(), &ida_order);
    const int order = std::clamp(std::min(options.max_order, ida_order), 1, static_cast<int>(history.size()));
    std::vector<double> times{t};
    for (int i = 0; i < order; ++i) times.push_back(history[static_cast<size_t>(i)].t);
    const std::vector<double> a = BdfWeights(times);

    // F_y + a_0 F_y', and F_y' from a second evaluation at 2 a_0: the
    // difference of the two is a_0 F_y', and both quotients share the
    // residual and the increments in y.
    const auto assembly_start = Clock::now();
    PrepareBuilder();
    RunContext& context = solver.BindRunContext(data, state);
    SUNMatZero(iteration);
    SUNMatZero(doubled);
    if (UpdateResiduals(t, Y(), Yp(), residual, &context) != 0
        || builder->Evaluate(t, a[0], Y(), Yp(), residual, iteration, context, tmp1, tmp2, tmp3) != 0
        || builder->Evaluate(t, 2.0 * a[0], Y(), Yp(), residual, doubled, context, tmp1, tmp2, tmp3) != 0) {
      const std::string w = solver.State().TakeResidualError();
      return "the linearisation failed at t=" + std::to_string(t) + (w.empty() ? "" : ": " + w);
    }
    stats.assembly_s += Seconds(assembly_start);

    const auto algebra_start = Clock::now();
    const sunindextype n = N_VGetLength(Y());
    const Eigen::Index nd = static_cast<Eigen::Index>(differential.size());
    // The oldest point's storage is reused once the history is full.
    Rows s;
    if (static_cast<int>(history.size()) >= std::max(1, options.max_order) + 1) {
      s = std::move(history.back().s);
      history.pop_back();
    }
    s.setZero(n, nd);
    Eigen::RowVectorXd combined(nd);
    for (const size_t column : differential) {
      const sunindextype j = static_cast<sunindextype>(column);
      combined.setZero();
      for (int i = 1; i <= order; ++i)
        combined += (a[static_cast<size_t>(i)] / a[0]) * history[static_cast<size_t>(i - 1)].s.row(j);
      const sunrealtype* c1 = SUNBandMatrix_Column(iteration, j);
      const sunrealtype* c2 = SUNBandMatrix_Column(doubled, j);
      const sunindextype end = std::min(n - 1, j + ml);
      for (sunindextype i = std::max<sunindextype>(0, j - mu); i <= end; ++i) {
        const double m = SM_COLUMN_ELEMENT_B(c2, i, j) - SM_COLUMN_ELEMENT_B(c1, i, j);
        if (m != 0.0) s.row(i) -= m * combined;
      }
    }
    const sunindextype smu = SM_SUBAND_B(iteration);
    if (SUNDlsMat_bandGBTRF(SM_COLS_B(iteration), n, mu, ml, smu, pivots.data()) != 0)
      return "singular iteration matrix at t=" + std::to_string(t);
    BandSolveRows(SM_COLS_B(iteration), n, smu, ml, pivots, s);
    history.push_front({t, std::move(s)});
    stats.linear_algebra_s += Seconds(algebra_start);
    return {};
  }

  // One cycle from the integrator's current point, as CoupledSolver::
  // IntegrateStep runs its steps (without logging). Empty on success.
  std::string CycleJacobian::Impl::RunCycle(bool with_jacobian) {
    const long max_iters = data.settings.max_iters_per_step;
    const double min_step = data.settings.min_step.Get();
    constexpr int kMaxStepRetries = 4;
    for (auto& step : data.cycle.step_list_) {
      step.Initialise(state);
      state.domain_vectors.PopulateEnergySources(step.energy_sources_, data.bed);
      const double t_start = solver.GetTime();
      solver.State().step_start_time = t_start;
      const double t_final = t_start + step.step_time_;
      if (solver.SetStopTime(t_final) != IDA_SUCCESS) return "IDASetStopTime failed";
      solver.OnStepStart(0);
      solver.RestartForNewStep();
      if (with_jacobian) {
        // A new first-order start: only the newest point, whose differential
        // rows are continuous across the switch.
        history.resize(1);
        history.front().t = t_start;
        skipped = 0;
      }
      double t = t_start;
      long iters = 0;
      int retries = 0;
      while (true) {
        if (solver.BandNeedsWidening() && !solver.WidenBand(data, state)) return "band widening failed";
        const int flag = solver.OneStep(t_final, t);
        if (flag < 0) {
          if (retries < kMaxStepRetries && solver.PrepareStepRetry(flag, min_step).retry) {
            ++retries;
            continue;
          }
          const std::string w = solver.State().TakeResidualError();
          return "step \"" + step.step_name_ + "\" failed at t=" + std::to_string(t) + " with IDA code "
                 + std::to_string(flag) + (w.empty() ? "" : " (" + w + ")");
        }
        retries = 0;
        const bool last = flag == IDA_TSTOP_RETURN || t >= t_final;
        if (with_jacobian) {
          std::string why = AdvanceSensitivity(t, last);
          if (!why.empty()) return why;
        }
        if (last) break;
        if (max_iters > 0 && ++iters >= max_iters) return "too many internal steps";
      }
      solver.Unpack(data, state);  // the next step's set-up reads the end state
    }
    return {};
  }

  CycleJacobian::CycleJacobian(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
  CycleJacobian::~CycleJacobian() = default;

  std::unique_ptr<CycleJacobian> CycleJacobian::Create(UserData& data, const CycleJacobianOptions& options,
                                                       std::string& error) {
    auto impl = std::make_unique<Impl>(data, options);
    error = impl->Initialise();
    if (!error.empty()) return nullptr;
    return std::unique_ptr<CycleJacobian>(new CycleJacobian(std::move(impl)));
  }

  const std::vector<size_t>& CycleJacobian::DifferentialIndex() const { return impl_->differential; }
  const CycleJacobianStats& CycleJacobian::Stats() const { return impl_->stats; }

  std::vector<double> CycleJacobian::Current() const {
    const sunrealtype* y = N_VGetArrayPointer(impl_->Y());
    std::vector<double> x;
    x.reserve(Size());
    for (const size_t i : impl_->differential) x.push_back(y[i]);
    return x;
  }

  bool CycleJacobian::SetState(const std::vector<double>& y, const std::vector<double>& yp) {
    const size_t n = static_cast<size_t>(N_VGetLength(impl_->Y()));
    if (y.size() != n || yp.size() != n) return false;
    std::copy(y.begin(), y.end(), N_VGetArrayPointer(impl_->Y()));
    std::copy(yp.begin(), yp.end(), N_VGetArrayPointer(impl_->Yp()));
    impl_->KeepBoundary();
    return true;
  }

  bool CycleJacobian::SetRelativeTolerance(double reltol) {
    const double value = reltol > 0.0 ? reltol : static_cast<double>(impl_->data.settings.reltol);
    impl_->solver.SetRelativeTolerance(value);
    return IDASVtolerances(impl_->solver.IdaMemory(), value, impl_->solver.AbsTolVector()) == IDA_SUCCESS;
  }

  bool CycleJacobian::Evaluate(const std::vector<double>& x, std::vector<double>& gx, Eigen::MatrixXd* jacobian,
                               std::string& error) {
    Impl& s = *impl_;
    if (x.size() != Size()) {
      error = "wrong number of unknowns";
      return false;
    }
    const auto start = Clock::now();
    // The start of the cycle: the unknowns replaced, the first step's boundary
    // conditions set up for them (as a warm start does), then made consistent.
    s.solver.State().step_start_time = s.solver.GetTime();
    sunrealtype* y = N_VGetArrayPointer(s.Y());
    for (size_t k = 0; k < x.size(); ++k) y[s.differential[k]] = x[k];
    s.state.UnpackBanded(y, N_VGetArrayPointer(s.Yp()));
    s.data.cycle.step_list_[0].Initialise(s.state);
    if (!s.solver.RestartFromConsistentIC()) {
      const std::string w = s.solver.State().TakeResidualError();
      error = "the consistent initial condition failed" + (w.empty() ? std::string{} : ": " + w);
      s.RestoreBoundary();
      return false;
    }
    if (jacobian) {
      const Eigen::Index nd = static_cast<Eigen::Index>(x.size());
      s.history.clear();
      s.history.push_front({s.solver.GetTime(), Rows::Zero(N_VGetLength(s.Y()), nd)});
      for (Eigen::Index k = 0; k < nd; ++k)
        s.history.front().s(static_cast<Eigen::Index>(s.differential[static_cast<size_t>(k)]), k) = 1.0;
    }
    error = s.RunCycle(jacobian != nullptr);
    ++s.stats.cycles;
    if (!error.empty()) {
      s.RestoreBoundary();
      return false;
    }
    s.KeepBoundary();
    gx = Current();
    if (jacobian) {
      ++s.stats.jacobians;
      const Rows& last = s.history.front().s;
      jacobian->resize(last.cols(), last.cols());
      for (Eigen::Index k = 0; k < last.cols(); ++k)
        jacobian->row(k) = last.row(static_cast<Eigen::Index>(s.differential[static_cast<size_t>(k)]));
      s.stats.jacobian_s += Seconds(start);
    } else {
      s.stats.plain_s += Seconds(start);
    }
    return true;
  }

}  // namespace adsim
