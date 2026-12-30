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
#include "adsim/boundary_conditions/outlet_conditions.h"
#include "adsim/solver/cycle.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/jacobian.h"

#include <idas/idas.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_band.h>
#include <sunmatrix/sunmatrix_band.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <deque>
#include <map>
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

    // ---- links between steps ------------------------------------------------
    // A connected stream replays the log of its partner endpoint, and a buffer
    // tank delivers the averages of its source endpoint's log. The numbers of
    // a log that another step can read are its signals:
    //   a replayed log: flow, temperature, pressure, end-cell pressure and the
    //                   mole fractions, each a function of the step time;
    //   a tank:         total moles, temperature and the mole fractions.
    // A sample of a log also has the component flows, after the mole fractions
    // (the tank's averages integrate them).
    constexpr int kFlow = 0, kTemperature = 1, kPressure = 2, kEndCellPressure = 3, kFirstFraction = 4;
    constexpr int kTankFirstFraction = 2;

    // Where the log of the previous cycle is an unknown of the solve, the
    // unknowns are the values at a few nodes of its projection on the lines
    // between them (Projection); the log keeps its shape around these lines.
    // Values of the log at the nodes would do in principle, but a single
    // logged flow has a noise of 1e-4 of the largest from cycle to cycle. The
    // nodes are points of the log, taken where the line through the nodes so
    // far is furthest from it: up to kMaxNodes, or until none is further than
    // kNodeTolerance of the log's range; at least kMinNodes.
    constexpr size_t kMinNodes = 6, kMaxNodes = 16;
    constexpr double kNodeTolerance = 0.01;

    // Cells at each bed end whose entries a logged sample can depend on.
    constexpr size_t kEndCells = 3;

    // Relative increment of the difference quotients in the signals and the
    // samples, and the accepted steps between two probes (BeginCarried).
    constexpr double kSignalIncrement = 1e-6;
    constexpr long kProbeStride = 5;

    // An endpoint whose log another step reads.
    struct Source {
      size_t endpoint = 0;
      int step = 0;
      bool top = false;
      bool averaged = false;  // a buffer tank reads its averages
      // d(sample)/d(columns) of this cycle's log, on the sensitivity points.
      std::vector<double> times;
      std::vector<Rows> samples;
      Rows averages;  // d(tank signals)/d(columns)
    };

    // A step that reads a source.
    struct Link {
      int step = 0;
      size_t source = 0;
      bool tank = false;
      bool previous_cycle = false;  // the source logs later in the cycle than this step reads
    };

    // One signal of a source that is read in the next cycle: an unknown of
    // the cycle map, by its values at `nodes` (one, constant, for a tank).
    struct Carried {
      size_t source = 0;
      bool tank = false;
      int signal = 0;
      std::vector<double> nodes;  // [s] step time
      Eigen::Index offset = 0;    // its first column
      double scale = 1.0;
    };

    // The weights of the two nodes around time t (constant beyond the ends).
    struct NodeWeights {
      size_t i = 0;
      double w0 = 1.0, w1 = 0.0;
    };
    NodeWeights WeightsAt(const std::vector<double>& nodes, double t) {
      if (nodes.size() < 2 || t <= nodes.front()) return {};
      if (t >= nodes.back()) return {nodes.size() - 1, 1.0, 0.0};
      const size_t i = static_cast<size_t>(std::upper_bound(nodes.begin(), nodes.end(), t) - nodes.begin()) - 1;
      const double f = (t - nodes[i]) / (nodes[i + 1] - nodes[i]);
      return {i, 1.0 - f, f};
    }

    std::vector<double> SelectNodes(const std::vector<double>& t, const std::vector<double>& v) {
      const auto [low, high] = std::minmax_element(v.begin(), v.end());
      const double range = std::max(*high - *low, 1e-300);
      std::vector<size_t> nodes{0, t.size() - 1};
      while (nodes.size() < std::min(kMaxNodes, t.size())) {
        // A distance in time as well, small, so that a flat log is split evenly.
        double worst = -1.0;
        size_t at = 0;
        double worst_value = 0.0;
        for (size_t k = 0; k + 1 < nodes.size(); ++k) {
          const size_t a = nodes[k], b = nodes[k + 1];
          for (size_t i = a + 1; i < b; ++i) {
            const double f = t[b] > t[a] ? (t[i] - t[a]) / (t[b] - t[a]) : 0.0;
            const double value = std::abs(v[i] - (v[a] + f * (v[b] - v[a]))) / range;
            const double spread = std::min(t[i] - t[a], t[b] - t[i]) / std::max(t.back() - t.front(), 1e-300);
            const double distance = value + kNodeTolerance * spread;
            if (distance > worst) {
              worst = distance;
              worst_value = value;
              at = i;
            }
          }
        }
        if (worst < 0.0 || (nodes.size() >= kMinNodes && worst_value < kNodeTolerance)) break;
        nodes.insert(std::upper_bound(nodes.begin(), nodes.end(), at), at);
      }
      std::vector<double> times;
      for (const size_t i : nodes)
        if (times.empty() || t[i] > times.back()) times.push_back(t[i]);
      return times;
    }

    // The least-squares fit of a log by the lines between nodes: v = matrix h,
    // where h are its values at `times` (its own points and the nodes), with
    // trapezoidal weights.
    struct Projection {
      std::vector<double> times;
      Eigen::MatrixXd matrix;  // nodes x times
    };
    Projection Project(const std::vector<double>& nodes, const std::vector<double>& log_times) {
      Projection p;
      p.times = log_times;
      p.times.insert(p.times.end(), nodes.begin(), nodes.end());
      std::sort(p.times.begin(), p.times.end());
      p.times.erase(std::unique(p.times.begin(), p.times.end()), p.times.end());
      const Eigen::Index n = static_cast<Eigen::Index>(nodes.size());
      const Eigen::Index m = static_cast<Eigen::Index>(p.times.size());
      Eigen::MatrixXd hats = Eigen::MatrixXd::Zero(n, m), weighted(n, m);
      for (Eigen::Index i = 0; i < m; ++i) {
        const size_t k = static_cast<size_t>(i);
        const NodeWeights w = WeightsAt(nodes, p.times[k]);
        hats(static_cast<Eigen::Index>(w.i), i) = w.w0;
        if (w.w1 != 0.0) hats(static_cast<Eigen::Index>(w.i) + 1, i) = w.w1;
        const double dt = 0.5 * ((i > 0 ? p.times[k] - p.times[k - 1] : 0.0) + (i + 1 < m ? p.times[k + 1] - p.times[k] : 0.0));
        weighted.col(i) = dt * hats.col(i);
      }
      // Scaled to a unit diagonal: the first nodes are close together.
      const Eigen::MatrixXd mass = weighted * hats.transpose();
      const Eigen::VectorXd d = mass.diagonal().cwiseMax(1e-300).cwiseSqrt().cwiseInverse();
      const Eigen::MatrixXd scaled = d.asDiagonal() * mass * d.asDiagonal();
      p.matrix = d.asDiagonal() * scaled.ldlt().solve(d.asDiagonal() * weighted);
      return p;
    }

    // Why the deck is outside the scope (empty: inside).
    std::string OutOfScope(UserData& data) {
      Cycle& cycle = data.cycle;
      if (cycle.step_list_.empty()) return "the cycle has no steps";
      if (cycle.HasEndConditions()) return "steps that end on a pressure are not supported";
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
      for (const Source& s : sources) good_logs[s.endpoint] = solver.State().Endpoint(s.endpoint);
    }
    void RestoreBoundary() {
      std::copy(good_y.begin(), good_y.end(), N_VGetArrayPointer(Y()));
      std::copy(good_yp.begin(), good_yp.end(), N_VGetArrayPointer(Yp()));
      for (const auto& [id, log] : good_logs) solver.State().Endpoint(id) = log;
    }

    // The links between steps, and the parts of the previous cycle's logs that
    // are unknowns.
    std::vector<std::string> components;
    std::vector<Source> sources;
    std::vector<Link> links;
    std::vector<Carried> carried;
    size_t carried_size = 0;
    std::map<size_t, EndpointState> good_logs;  // of the last good cycle boundary, as good_y
    int step_index = 0;
    bool probing = false;
    std::vector<std::vector<char>> probed;  // links x signals: the residual reads it
    // d(ramp start pressure)/d(columns) of the running step's endpoints.
    std::vector<std::pair<size_t, Eigen::RowVectorXd>> ramps;
    // The entries of the banded state vector at the bed ends, paired bottom
    // and top (-1: none), and the pressure entries of the two cells at each end.
    std::vector<std::pair<Eigen::Index, Eigen::Index>> end_entries;
    std::array<Eigen::Index, 2> bottom_pressure{-1, -1}, top_pressure{-1, -1};

    Eigen::Index Columns() const { return static_cast<Eigen::Index>(differential.size() + carried_size); }
    Step& CurrentStep() { return data.cycle.step_list_[static_cast<size_t>(step_index)]; }
    int TankSignals() const { return kTankFirstFraction + static_cast<int>(components.size()); }
    int LogSignals() const { return kFirstFraction + static_cast<int>(components.size()); }
    int SampleSize() const { return LogSignals() + static_cast<int>(components.size()); }
    bool HasSources(int step) const {
      return std::any_of(sources.begin(), sources.end(), [step](const Source& s) { return s.step == step; });
    }
    std::string BuildLinks();
    void BuildEndEntries();
    std::vector<double>& LogSeries(StreamData& log, int signal) const;
    double& TankValue(CycleEndpointSummary& averages, int signal) const;
    double SignalScale(size_t source, bool tank, int signal);
    std::string BeginCarried();
    std::vector<double> CarriedValues();
    void SetCarriedValues(const double* values);

    // A number the residual reads besides y and y', and its derivative.
    struct Forcing {
      std::vector<double>* series = nullptr;  // moved as a whole, or
      double* value = nullptr;
      double delta = 0.0;
      Eigen::RowVectorXd derivative;
    };
    std::vector<Forcing> Forcings(double t_step);
    std::vector<std::vector<double>> SampleSources(double t, N_Vector y, N_Vector yp);
    std::string ProbeLinks(double t);
    void StartStepSensitivity();
    void FinishStepSensitivity();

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
    components = data.fluid.components_;
    why = BuildLinks();
    if (!why.empty()) return why;
    BuildEndEntries();
    KeepBoundary();
    return {};
  }

  // The endpoints that steps read from each other: the partner of each
  // connected endpoint and the source of each buffer tank.
  std::string CycleJacobian::Impl::BuildLinks() {
    const auto add = [&](int step, size_t id, bool tank) -> std::string {
      if (id == 0) return {};
      size_t s = 0;
      while (s < sources.size() && sources[s].endpoint != id) ++s;
      if (s == sources.size()) {
        Source source;
        source.endpoint = id;
        source.step = -1;
        for (size_t k = 0; k < data.cycle.step_list_.size(); ++k)
          for (const auto& ep : data.cycle.step_list_[k].LoggedEndpoints(state.Run()))
            if ((ep.stream ? ep.stream->endpoint_id_ : ep.pressure->endpoint_id_) == id) {
              source.step = static_cast<int>(k);
              source.top = ep.location == BoundaryLocation::TOP;
            }
        if (source.step < 0) return "a connected endpoint is not in the cycle";
        sources.push_back(std::move(source));
      }
      if (sources[s].step == step) return "a step that reads its own log is not supported";
      sources[s].averaged = sources[s].averaged || tank;
      for (const Link& l : links)
        if (l.step == step && l.source == s && l.tank == tank) return {};
      links.push_back({step, s, tank, sources[s].step > step});
      return {};
    };
    for (size_t k = 0; k < data.cycle.step_list_.size(); ++k) {
      for (const auto& ep : data.cycle.step_list_[k].LoggedEndpoints(state.Run())) {
        const Connection& connection = ep.stream ? ep.stream->connection_ : ep.pressure->connection_;
        const BufferTankSource& tank = ep.stream ? ep.stream->buffer_tank_ : ep.pressure->buffer_tank_;
        std::string why;
        if (connection.IsConnected()) why = add(static_cast<int>(k), connection.PartnerEndpointId(), false);
        if (why.empty() && tank.IsActive()) why = add(static_cast<int>(k), tank.source_endpoint_id_, true);
        if (!why.empty()) return why;
      }
    }
    return {};
  }

  void CycleJacobian::Impl::BuildEndEntries() {
    const CycleState layout = CaptureCycleState(data, state, 0);
    const size_t cells = state.pressure.var.size();
    for (const CycleStateField& f : layout.fields) {
      std::map<size_t, Eigen::Index> bottom, top;  // by distance from the end
      const size_t last = f.face ? cells - 2 : cells - 1;
      for (size_t k = 0; k < f.index.size(); ++k) {
        const Eigen::Index entry = static_cast<Eigen::Index>(f.index[k]);
        if (f.cell[k] < kEndCells) bottom[f.cell[k]] = entry;
        else if (f.cell[k] <= last && last - f.cell[k] < kEndCells) top[last - f.cell[k]] = entry;
      }
      for (size_t d = 0; d < kEndCells; ++d) {
        const auto b = bottom.find(d), t = top.find(d);
        const Eigen::Index bi = b == bottom.end() ? -1 : b->second, ti = t == top.end() ? -1 : t->second;
        if (bi >= 0 || ti >= 0) end_entries.emplace_back(bi, ti);
        if (d < 2 && f.name == state.pressure.name) {
          bottom_pressure[d] = bi;
          top_pressure[d] = ti;
        }
      }
    }
  }

  std::vector<double>& CycleJacobian::Impl::LogSeries(StreamData& log, int signal) const {
    switch (signal) {
      case kFlow: return log.molar_flow_;
      case kTemperature: return log.temperature_boundary_;
      case kPressure: return log.pressure_boundary_;
      case kEndCellPressure: return log.end_cell_pressure_;
      default: break;
    }
    const size_t c = static_cast<size_t>(signal - kFirstFraction);
    return c < components.size() ? log.mole_fraction_boundary_[components[c]]
                                 : log.component_molar_flow_[components[c - components.size()]];
  }

  double& CycleJacobian::Impl::TankValue(CycleEndpointSummary& averages, int signal) const {
    if (signal == 0) return averages.total_moles;
    if (signal == 1) return averages.avg_temperature;
    return averages.avg_mole_fraction[components[static_cast<size_t>(signal - kTankFirstFraction)]];
  }

  // The size of a signal: 1 for a mole fraction, else its largest value.
  double CycleJacobian::Impl::SignalScale(size_t source, bool tank, int signal) {
    if (signal >= (tank ? kTankFirstFraction : kFirstFraction)) return 1.0;
    EndpointState& e = solver.State().Endpoint(sources[source].endpoint);
    double scale = 1e-12;
    if (tank) scale = std::max(scale, std::abs(TankValue(e.summary, signal)));
    else
      for (const double v : LogSeries(e.history, signal)) scale = std::max(scale, std::abs(v));
    return scale;
  }

  // Makes unknowns of the signals that cross the cycle boundary. One cycle
  // finds those that the residual reads (a connected outlet, say, replays
  // the flow of its partner, and its composition only when that reverses).
  std::string CycleJacobian::Impl::BeginCarried() {
    carried.clear();
    carried_size = 0;
    if (std::none_of(links.begin(), links.end(), [](const Link& l) { return l.previous_cycle; })) return {};
    for (const Link& l : links) {
      if (!l.previous_cycle) continue;
      const EndpointState& e = solver.State().Endpoint(sources[l.source].endpoint);
      if (l.tank ? !e.summary.is_valid : e.history.time_series_.size() < 2)
        return "a connected endpoint has no log of the previous cycle yet";
    }
    probed.assign(links.size(), std::vector<char>(static_cast<size_t>(LogSignals()), 0));
    probing = true;
    solver.State().step_start_time = solver.GetTime();
    state.UnpackBanded(N_VGetArrayPointer(Y()), N_VGetArrayPointer(Yp()));
    data.cycle.step_list_[0].Initialise(state);
    std::string why = solver.RestartFromConsistentIC() ? RunCycle(false) : "the consistent initial condition failed";
    probing = false;
    ++stats.cycles;
    RestoreBoundary();
    if (!why.empty()) return why;
    for (size_t k = 0; k < links.size(); ++k) {
      const Link& l = links[k];
      if (!l.previous_cycle) continue;
      for (int signal = 0; signal < (l.tank ? TankSignals() : LogSignals()); ++signal) {
        if (!probed[k][static_cast<size_t>(signal)]) continue;
        const bool known = std::any_of(carried.begin(), carried.end(), [&](const Carried& c) {
          return c.source == l.source && c.tank == l.tank && c.signal == signal;
        });
        if (known) continue;
        Carried c;
        c.source = l.source;
        c.tank = l.tank;
        c.signal = signal;
        StreamData& log = solver.State().Endpoint(sources[l.source].endpoint).history;
        c.nodes = l.tank ? std::vector<double>{0.0} : SelectNodes(log.time_series_, LogSeries(log, signal));
        c.offset = Columns();
        c.scale = SignalScale(l.source, l.tank, signal);
        carried_size += c.nodes.size();
        carried.push_back(std::move(c));
      }
    }
    return {};
  }

  std::vector<double> CycleJacobian::Impl::CarriedValues() {
    std::vector<double> values;
    values.reserve(carried_size);
    for (const Carried& c : carried) {
      EndpointState& e = solver.State().Endpoint(sources[c.source].endpoint);
      if (c.tank) {
        values.push_back(TankValue(e.summary, c.signal));
        continue;
      }
      const Projection p = Project(c.nodes, e.history.time_series_);
      const std::vector<double>& series = LogSeries(e.history, c.signal);
      Eigen::VectorXd h(static_cast<Eigen::Index>(p.times.size()));
      for (size_t i = 0; i < p.times.size(); ++i)
        h(static_cast<Eigen::Index>(i)) = InterpolateTimeSeries(e.history.time_series_, series, p.times[i]);
      const Eigen::VectorXd v = p.matrix * h;
      values.insert(values.end(), v.data(), v.data() + v.size());
    }
    return values;
  }

  // Moves the logs so that their projections take `values`. The change is
  // linear between nodes, so each log keeps its own points and shape.
  void CycleJacobian::Impl::SetCarriedValues(const double* values) {
    const std::vector<double> now = CarriedValues();
    size_t k = 0;
    for (const Carried& c : carried) {
      EndpointState& e = solver.State().Endpoint(sources[c.source].endpoint);
      if (c.tank) {
        TankValue(e.summary, c.signal) = values[k++];
        continue;
      }
      std::vector<double>& series = LogSeries(e.history, c.signal);
      for (size_t i = 0; i < series.size(); ++i) {
        const NodeWeights w = WeightsAt(c.nodes, e.history.time_series_[i]);
        series[i] += w.w0 * (values[k + w.i] - now[k + w.i]);
        if (w.w1 != 0.0) series[i] += w.w1 * (values[k + w.i + 1] - now[k + w.i + 1]);
      }
      k += c.nodes.size();
    }
  }

  // The signals the running step reads at step time t_step, with their
  // derivatives, and the start pressures of its ramps.
  std::vector<CycleJacobian::Impl::Forcing> CycleJacobian::Impl::Forcings(double t_step) {
    std::vector<Forcing> out;
    for (const Link& l : links) {
      if (l.step != step_index) continue;
      Source& source = sources[l.source];
      EndpointState& e = solver.State().Endpoint(source.endpoint);
      for (int signal = 0; signal < (l.tank ? TankSignals() : LogSignals()); ++signal) {
        Eigen::RowVectorXd du;
        if (l.previous_cycle) {
          const auto c = std::find_if(carried.begin(), carried.end(), [&](const Carried& x) {
            return x.source == l.source && x.tank == l.tank && x.signal == signal;
          });
          if (c == carried.end()) continue;
          const NodeWeights w = WeightsAt(c->nodes, t_step);
          du = Eigen::RowVectorXd::Zero(Columns());
          du(c->offset + static_cast<Eigen::Index>(w.i)) = w.w0;
          if (w.w1 != 0.0) du(c->offset + static_cast<Eigen::Index>(w.i) + 1) = w.w1;
        } else if (l.tank) {
          if (source.averages.rows() == 0) continue;
          du = source.averages.row(signal);
        } else {
          if (source.times.empty()) continue;
          const NodeWeights w = WeightsAt(source.times, t_step);
          du = w.w0 * source.samples[w.i].row(signal);
          if (w.w1 != 0.0) du += w.w1 * source.samples[w.i + 1].row(signal);
        }
        Forcing f;
        if (l.tank) f.value = &TankValue(e.summary, signal);
        else f.series = &LogSeries(e.history, signal);
        f.delta = kSignalIncrement * SignalScale(l.source, l.tank, signal);
        f.derivative = std::move(du);
        out.push_back(std::move(f));
      }
    }
    for (const auto& [id, derivative] : ramps) {
      double& start = solver.State().step_values[id].start_value;
      Forcing f;
      f.value = &start;
      f.delta = kSignalIncrement * std::max(std::abs(start), 1.0);
      f.derivative = derivative;
      out.push_back(std::move(f));
    }
    return out;
  }

  // The sample that the log would take at (t, y, y') of each source of the
  // running step, in the order of `sources`.
  std::vector<std::vector<double>> CycleJacobian::Impl::SampleSources(double t, N_Vector y, N_Vector yp) {
    state.UnpackBanded(N_VGetArrayPointer(y), N_VGetArrayPointer(yp));
    RunContext& context = solver.BindRunContext(data, state);
    state.UpdateIndependentEquations(context);
    state.UpdateDiagnosticEquations(context);
    Step& step = CurrentStep();
    std::vector<EndpointSample> all;
    step.SampleEndpoints(state, t - solver.State().step_start_time, all);
    const auto logged = step.LoggedEndpoints(solver.State());
    std::vector<std::vector<double>> out;
    for (const Source& s : sources) {
      if (s.step != step_index) continue;
      for (size_t k = 0; k < logged.size() && k < all.size(); ++k) {
        if ((logged[k].stream ? logged[k].stream->endpoint_id_ : logged[k].pressure->endpoint_id_) != s.endpoint)
          continue;
        const EndpointSample& e = all[k];
        std::vector<double> v{e.molar_flow, e.temperature, e.pressure, e.end_cell_pressure};
        for (const auto& c : components) v.push_back(e.mole_fraction.at(c));
        for (const auto& c : components) v.push_back(e.component_molar_flow.at(c));
        out.push_back(std::move(v));
      }
    }
    return out;
  }

  // Marks the signals of the previous cycle that change the residual here.
  std::string CycleJacobian::Impl::ProbeLinks(double t) {
    RunContext& context = solver.BindRunContext(data, state);
    if (UpdateResiduals(t, Y(), Yp(), residual, &context) != 0) return "the residual failed at t=" + std::to_string(t);
    const sunindextype n = N_VGetLength(Y());
    for (size_t k = 0; k < links.size(); ++k) {
      const Link& l = links[k];
      if (l.step != step_index || !l.previous_cycle) continue;
      EndpointState& e = solver.State().Endpoint(sources[l.source].endpoint);
      for (int signal = 0; signal < (l.tank ? TankSignals() : LogSignals()); ++signal) {
        char& reads = probed[k][static_cast<size_t>(signal)];
        if (reads) continue;
        const double delta = kSignalIncrement * SignalScale(l.source, l.tank, signal);
        const EndpointState keep = e;
        if (l.tank) TankValue(e.summary, signal) += delta;
        else
          for (double& v : LogSeries(e.history, signal)) v += delta;
        const int flag = UpdateResiduals(t, Y(), Yp(), tmp1, &context);
        e = keep;
        if (flag != 0) continue;
        const sunrealtype* a = N_VGetArrayPointer(residual);
        const sunrealtype* b = N_VGetArrayPointer(tmp1);
        reads = !std::equal(a, a + n, b);
      }
    }
    return {};
  }

  // At a step start: the sources' logs start again, and the ramps start from
  // the bed-end pressure (PressureBoundaryCondition::Initialise), whose
  // sensitivity is that of the end of the last step.
  void CycleJacobian::Impl::StartStepSensitivity() {
    for (Source& s : sources) {
      if (s.step != step_index) continue;
      s.times.clear();
      s.samples.clear();
      s.averages.resize(0, 0);
    }
    ramps.clear();
    if (step_index == 0) return;  // from the state the last cycle left, not from the unknowns
    const Rows& s = history.front().s;
    for (const auto& ep : CurrentStep().LoggedEndpoints(solver.State())) {
      const size_t id = ep.stream ? ep.stream->endpoint_id_ : ep.pressure->endpoint_id_;
      if (!solver.State().Ramp(id)) continue;
      const auto& entries = ep.location == BoundaryLocation::TOP ? top_pressure : bottom_pressure;
      if (entries[0] < 0 || entries[1] < 0) continue;
      ramps.emplace_back(id, 0.5 * (s.row(entries[0]) + s.row(entries[1])));
    }
  }

  // At a step end: the averages of the sources that a tank reads
  // (ComputeSummary), and their derivatives.
  void CycleJacobian::Impl::FinishStepSensitivity() {
    for (Source& s : sources) {
      if (s.step != step_index || !s.averaged || s.times.empty()) continue;
      StreamData& log = solver.State().Endpoint(s.endpoint).history;
      const size_t nc = components.size();
      const auto value = [&](int signal, double t) {
        return InterpolateTimeSeries(log.time_series_, LogSeries(log, signal), t);
      };
      // Integrals over the step, by trapezoids on the sensitivity points.
      Eigen::RowVectorXd d_total = Eigen::RowVectorXd::Zero(Columns()), d_weighted = d_total, d_gross = d_total;
      std::vector<Eigen::RowVectorXd> d_component(nc, d_total);
      double total = 0.0, gross = 0.0, weighted = 0.0;
      std::vector<double> component(nc, 0.0);
      const size_t m = s.times.size();
      for (size_t i = 0; i < m; ++i) {
        const double before = i == 0 ? 2.0 * s.times[0] : s.times[i] - s.times[i - 1];
        const double after = i + 1 < m ? s.times[i + 1] - s.times[i] : 0.0;
        const double w = 0.5 * (before + after);
        const double flow = value(kFlow, s.times[i]), temperature = value(kTemperature, s.times[i]);
        const double sign = flow < 0.0 ? -1.0 : 1.0;
        const Rows& d = s.samples[i];
        total += w * flow;
        gross += w * std::abs(flow);
        weighted += w * temperature * std::abs(flow);
        d_total += w * d.row(kFlow);
        d_gross += w * sign * d.row(kFlow);
        d_weighted += w * (std::abs(flow) * d.row(kTemperature) + temperature * sign * d.row(kFlow));
        for (size_t c = 0; c < nc; ++c) {
          const int signal = LogSignals() + static_cast<int>(c);
          component[c] += w * value(signal, s.times[i]);
          d_component[c] += w * d.row(signal);
        }
      }
      s.averages.setZero(TankSignals(), Columns());
      s.averages.row(0) = d_total;
      if (gross > 1e-30) s.averages.row(1) = (d_weighted - (weighted / gross) * d_gross) / gross;
      if (std::abs(total) > 1e-30) {
        // y_c = N_c / N, clipped at zero and normalised.
        double sum = 0.0;
        Eigen::RowVectorXd d_sum = Eigen::RowVectorXd::Zero(Columns());
        for (size_t c = 0; c < nc; ++c) {
          if (component[c] / total < 0.0) continue;
          sum += component[c];
          d_sum += d_component[c];
        }
        for (size_t c = 0; c < nc && sum != 0.0; ++c)
          if (component[c] / total >= 0.0)
            s.averages.row(kTankFirstFraction + static_cast<Eigen::Index>(c)) =
                (d_component[c] - (component[c] / sum) * d_sum) / sum;
      }
    }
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
    // What the step reads besides its own state: F_u du/d(columns), and the
    // direct effect on the samples of its own sources.
    const bool samples = HasSources(step_index);
    const double t_step = t - solver.State().step_start_time;
    std::vector<Forcing> forcings = Forcings(t_step);
    std::vector<std::vector<double>> base;
    if (samples) base = SampleSources(t, Y(), Yp());
    std::vector<Rows> sampled(base.size(), Rows::Zero(SampleSize(), Columns()));
    std::vector<Eigen::VectorXd> forced(forcings.size());
    for (size_t k = 0; k < forcings.size(); ++k) {
      Forcing& f = forcings[k];
      if (f.derivative.isZero(0.0)) continue;
      const std::vector<double> keep = f.series ? *f.series : std::vector<double>{*f.value};
      if (f.series)
        for (double& v : *f.series) v += f.delta;
      else *f.value += f.delta;
      const int flag = UpdateResiduals(t, Y(), Yp(), tmp1, &context);
      if (flag == 0 && samples) {
        const auto moved = SampleSources(t, Y(), Yp());
        for (size_t p = 0; p < base.size(); ++p)
          for (int i = 0; i < SampleSize(); ++i) {
            const double d = (moved[p][static_cast<size_t>(i)] - base[p][static_cast<size_t>(i)]) / f.delta;
            if (d != 0.0) sampled[p].row(i) += d * f.derivative;
          }
      }
      if (f.series) *f.series = keep;
      else *f.value = keep[0];
      if (flag != 0) {
        solver.State().TakeResidualError();
        continue;  // outside what the residual accepts: this part of the derivative is left out
      }
      const Eigen::Index size = static_cast<Eigen::Index>(N_VGetLength(Y()));
      forced[k] = (Eigen::Map<const Eigen::VectorXd>(N_VGetArrayPointer(tmp1), size)
                   - Eigen::Map<const Eigen::VectorXd>(N_VGetArrayPointer(residual), size)) / f.delta;
    }
    stats.assembly_s += Seconds(assembly_start);

    const auto algebra_start = Clock::now();
    const sunindextype n = N_VGetLength(Y());
    const Eigen::Index nd = Columns();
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
    for (size_t k = 0; k < forcings.size(); ++k)
      for (Eigen::Index i = 0; i < forced[k].size(); ++i)
        if (forced[k](i) != 0.0) s.row(i) -= forced[k](i) * forcings[k].derivative;
    const sunindextype smu = SM_SUBAND_B(iteration);
    if (SUNDlsMat_bandGBTRF(SM_COLS_B(iteration), n, mu, ml, smu, pivots.data()) != 0)
      return "singular iteration matrix at t=" + std::to_string(t);
    BandSolveRows(SM_COLS_B(iteration), n, smu, ml, pivots, s);
    history.push_front({t, std::move(s)});
    stats.linear_algebra_s += Seconds(algebra_start);
    if (!samples) return {};

    // The samples follow the entries at their bed end. An entry at each end is
    // moved at once: a sample reads one end only.
    const auto sample_start = Clock::now();
    const Rows& now = history.front().s;
    std::vector<const Source*> here;
    for (const Source& source : sources)
      if (source.step == step_index) here.push_back(&source);
    for (const auto& [bottom, top] : end_entries) {
      N_VScale(1.0, Y(), tmp1);
      sunrealtype* y = N_VGetArrayPointer(tmp1);
      double step_bottom = 0.0, step_top = 0.0;
      const auto move = [y](Eigen::Index entry, double& increment) {
        if (entry < 0) return;
        increment = kSignalIncrement * std::max(std::abs(y[entry]), 1e-2);
        y[entry] += increment;
      };
      move(bottom, step_bottom);
      move(top, step_top);
      const auto moved = SampleSources(t, tmp1, Yp());
      for (size_t p = 0; p < here.size(); ++p) {
        const Eigen::Index entry = here[p]->top ? top : bottom;
        const double increment = here[p]->top ? step_top : step_bottom;
        if (entry < 0) continue;
        for (int i = 0; i < SampleSize(); ++i) {
          const double d = (moved[p][static_cast<size_t>(i)] - base[p][static_cast<size_t>(i)]) / increment;
          if (d != 0.0) sampled[p].row(i) += d * now.row(entry);
        }
      }
    }
    size_t p = 0;
    for (Source& source : sources) {
      if (source.step != step_index) continue;
      source.times.push_back(t_step);
      source.samples.push_back(std::move(sampled[p++]));
    }
    stats.assembly_s += Seconds(sample_start);
    return {};
  }

  // One cycle from the integrator's current point, as CoupledSolver::
  // IntegrateStep runs its steps. Only the endpoints that another step reads
  // are logged. Empty on success.
  std::string CycleJacobian::Impl::RunCycle(bool with_jacobian) {
    const long max_iters = data.settings.max_iters_per_step;
    const double min_step = data.settings.min_step.Get();
    constexpr int kMaxStepRetries = 4;
    step_index = -1;
    for (auto& step : data.cycle.step_list_) {
      ++step_index;
      const bool logs = HasSources(step_index);
      const double log_interval = data.settings.max_log_points_per_step_ > 0
                                      ? step.step_time_ / data.settings.max_log_points_per_step_ : 0.0;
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
        StartStepSensitivity();
      }
      const auto log = [&](double at) { step.LogOutletConditions(state, at - t_start); };
      if (logs) {
        solver.Unpack(data, state);
        log(t_start);
      }
      double t = t_start;
      long iters = 0;
      int retries = 0;
      while (true) {
        if (solver.BandNeedsWidening() && !solver.WidenBand(data, state)) return "band widening failed";
        const double t_previous = t;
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
        if (logs) {
          if (log_interval > 0.0 && t - t_previous > log_interval) {
            const int extra = static_cast<int>(std::ceil((t - t_previous) / log_interval)) - 1;
            for (int k = 1; k <= extra; ++k) {
              const double at = t_previous + (t - t_previous) * k / (extra + 1);
              if (solver.UnpackInterpolated(data, state, at)) log(at);
            }
          }
          solver.Unpack(data, state);
          log(t);
        }
        if (probing && (last || iters % kProbeStride == 0)) {
          std::string why = ProbeLinks(t);
          if (!why.empty()) return why;
        }
        if (with_jacobian) {
          std::string why = AdvanceSensitivity(t, last);
          if (!why.empty()) return why;
        }
        if (last) break;
        ++iters;
        if (max_iters > 0 && iters >= max_iters) return "too many internal steps";
      }
      if (logs) step.UpdateCycleSummary(solver.State(), 0);
      if (with_jacobian) FinishStepSensitivity();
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
    for (const double v : impl_->CarriedValues()) x.push_back(v);
    return x;
  }

  size_t CycleJacobian::Size() const { return impl_->differential.size() + impl_->carried_size; }

  std::vector<LogUnknown> CycleJacobian::LogUnknowns() const {
    std::vector<LogUnknown> out;
    out.reserve(impl_->carried_size);
    const std::vector<double> values = impl_->CarriedValues();
    for (size_t g = 0; g < impl_->carried.size(); ++g) {
      const Carried& c = impl_->carried[g];
      const std::vector<double>& t = c.nodes;
      const size_t n = t.size();
      for (size_t k = 0; k < n; ++k) {
        // A node counts in a mean square by the time it stands for, so that
        // the mean over the group is a mean over the step time.
        double share = 1.0;
        if (n > 1 && t.back() > t.front())
          share = 0.5 * (t[std::min(k + 1, n - 1)] - t[k == 0 ? 0 : k - 1]) / (t.back() - t.front());
        out.push_back({values[out.size()], c.scale / std::sqrt(std::max(share * static_cast<double>(n), 1e-4)), g});
      }
    }
    return out;
  }

  bool CycleJacobian::SetState(const CycleState& start, std::string& error) {
    Impl& s = *impl_;
    const size_t n = static_cast<size_t>(N_VGetLength(s.Y()));
    if (start.y.size() != n || start.yp.size() != n) {
      error = "the state does not fit the deck";
      return false;
    }
    std::copy(start.y.begin(), start.y.end(), N_VGetArrayPointer(s.Y()));
    std::copy(start.yp.begin(), start.yp.end(), N_VGetArrayPointer(s.Yp()));
    for (const CycleStateEndpoint& e : start.endpoints) {
      EndpointState& target = s.solver.State().Endpoint(e.endpoint_id);
      target.history = e.history;
      target.summary = e.summary;
    }
    s.KeepBoundary();
    error = s.BeginCarried();
    return error.empty();
  }

  bool CycleJacobian::BeginLogUnknowns(std::string& error) {
    impl_->KeepBoundary();
    error = impl_->BeginCarried();
    return error.empty();
  }

  void CycleJacobian::CopyLogs(const std::vector<double>& values, std::map<size_t, EndpointState>& logs) {
    Impl& s = *impl_;
    if (s.carried.empty() || values.size() != s.carried_size) return;
    s.SetCarriedValues(values.data());
    for (const Carried& c : s.carried) {
      const size_t id = s.sources[c.source].endpoint;
      logs[id] = s.solver.State().Endpoint(id);
    }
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
    const size_t n_state = s.differential.size();
    for (size_t k = 0; k < n_state; ++k) y[s.differential[k]] = x[k];
    s.SetCarriedValues(x.data() + n_state);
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
      for (Eigen::Index k = 0; k < static_cast<Eigen::Index>(n_state); ++k)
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
      for (Eigen::Index k = 0; k < static_cast<Eigen::Index>(n_state); ++k)
        jacobian->row(k) = last.row(static_cast<Eigen::Index>(s.differential[static_cast<size_t>(k)]));
      for (const Carried& c : s.carried) {
        const Source& source = s.sources[c.source];
        if (c.tank) {
          jacobian->row(c.offset) = source.averages.row(c.signal);
          continue;
        }
        const Projection p = Project(c.nodes, s.solver.State().Endpoint(source.endpoint).history.time_series_);
        Eigen::MatrixXd dh(static_cast<Eigen::Index>(p.times.size()), last.cols());
        for (size_t i = 0; i < p.times.size(); ++i) {
          const NodeWeights w = WeightsAt(source.times, p.times[i]);
          auto row = dh.row(static_cast<Eigen::Index>(i));
          row = w.w0 * source.samples[w.i].row(c.signal);
          if (w.w1 != 0.0) row += w.w1 * source.samples[w.i + 1].row(c.signal);
        }
        jacobian->middleRows(c.offset, static_cast<Eigen::Index>(c.nodes.size())) = p.matrix * dh;
      }
      s.stats.jacobian_s += Seconds(start);
    } else {
      s.stats.plain_s += Seconds(start);
    }
    return true;
  }

}  // namespace adsim
