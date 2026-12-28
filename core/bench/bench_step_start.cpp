// Step-start profiler: where IDA's steps go after a cycle-step switch.
//
// Every cycle step restarts IDA (SolverData::RestartForNewStep), and a large
// share of a cycle's integrator steps falls in the first second after that.
// This tool brings each deck to cyclic steady state, then runs two more cycles
// from that state for each requested variant and reports the last one: steps,
// failures, wall time, and the distance of the final state and of the KPIs
// from a reference run at a tight relative tolerance. The first of the two
// cycles is the "previous cycle" of the variants that reuse its step sizes.
//
// Usage:
//   bench_step_start [--settle N] [--repeat N] [--ref-reltol R] [--trace DIR]
//                    [--variant SPEC]... deck.json [deck.json ...]
//
//   --settle N      at most N cycles to reach CSS (default: the deck's own)
//   --repeat N      timed runs per variant; the median wall time is reported
//   --ref-reltol R  relative tolerance of the reference run (default 1e-8;
//                   0 skips the reference and the errors)
//   --trace DIR     also write DIR/<deck>__<variant>.csv: one row per step
//                   ATTEMPT of the last cycle (see kTraceHeader), rejected
//                   attempts included
//
// SPEC is "plain" or options joined with '+':
//   h=H          settings.init_step = H [s]; 0 is IDA's own estimate
//   hstep=F      first step of each cycle step = F x its duration
//   prev=F       first step = F x the step size at which the same cycle step's
//                start-up ramp ended in the previous cycle
//   fx=R         IDASettings::step_growth_threshold_: the step grows when
//                IDA's error estimate allows a ratio >= R (IDA: 2)
//   etamax=R     largest growth per step (IDASetEtaMax; IDA: 2)
//   dcj=D        IDASettings::delta_cj_lsetup_
//   set:PATH=V   any numeric registry parameter, e.g. set:layer[1].cells=160
//   lead=N       cycles before the measured one (default 1; use more after a
//                change of the grid)
//
// Everything here hangs on hooks the solver already has: IDA's nonlinear
// solver interface, SolverData::ReInitObserver and the step callback. The
// library carries no instrumentation, so a normal run pays nothing for it.

#include "adsim/simulation.h"

#include <idas/idas.h>
#include <sunnonlinsol/sunnonlinsol_newton.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

  struct Variant {
    std::string name = "plain";
    double init_step = kNaN;
    double step_fraction = 0.0;
    double previous_fraction = 0.0;
    double growth_threshold = 0.0;
    double eta_max = 0.0;
    double dcj = -1.0;
    int lead_cycles = 1;
    std::vector<std::pair<std::string, double>> parameters;
  };

  Variant ParseVariant(const std::string& spec) {
    Variant v;
    v.name = spec;
    if (spec == "plain") return v;
    size_t begin = 0;
    while (begin <= spec.size()) {
      const size_t end = std::min(spec.find('+', begin), spec.size());
      const std::string item = spec.substr(begin, end - begin);
      begin = end + 1;
      const size_t eq = item.rfind('=');
      if (eq == std::string::npos) throw std::invalid_argument("bad --variant item: " + item);
      const std::string key = item.substr(0, eq);
      const double value = std::stod(item.substr(eq + 1));
      if (key == "h") v.init_step = value;
      else if (key == "hstep") v.step_fraction = value;
      else if (key == "prev") v.previous_fraction = value;
      else if (key == "fx") v.growth_threshold = value;
      else if (key == "etamax") v.eta_max = value;
      else if (key == "dcj") v.dcj = value;
      else if (key == "lead") v.lead_cycles = std::max(1, static_cast<int>(value));
      else if (key.rfind("set:", 0) == 0) v.parameters.emplace_back(key.substr(4), value);
      else throw std::invalid_argument("unknown --variant item: " + item);
    }
    return v;
  }

  const char* const kTraceHeader =
      // t: end of the attempted step, from the start of the cycle step.
      // result: A accepted, E failed the error test, C Newton did not converge.
      // norm: WRMS norm of the predictor-corrector difference over the entries
      // of the error test (the test itself scales it by an order-dependent
      // constant). unknown, component, cell: its largest entry, or for C the
      // largest entry of the last Newton update. stale: 1 when Newton failed
      // with an old Jacobian first. u_left, u_right: velocities of the faces of
      // that cell. reversed: faces whose velocity changed sign since the last
      // accepted step, so that the attempt spans their upwind switch.
      "step,step_name,t,h,order,result,norm,unknown,component,cell,newton_iters,stale,u_left,u_right,reversed\n";

  struct Attempt {
    int cycle = 0, step = 0;
    double t = 0.0, h = 0.0;
    int order = 0;
    char result = 'A';
    double norm = 0.0;
    std::string unknown, component;
    int cell = -1;
    long iterations = 0;
    int stale = 0;
    double u_left = kNaN, u_right = kNaN;
    int reversed = 0;
  };

  // Counts of the steps of one cycle step by the time they end at.
  struct StartCounts {
    long total = 0, first_ms = 0, first_s = 0;
  };

  // Attached to one run: sets the first step size after each restart and, when
  // tracing, records every step attempt.
  class StepStartHook : public adsim::SolverData::ReInitObserver {
  public:
    StepStartHook(const Variant& variant, adsim::CoupledSolver& solver, const std::vector<double>& step_times, bool trace)
        : variant_(variant), solver_(solver), step_times_(step_times), trace_(trace), ramp_end_(step_times.size(), 0.0) {
      // The solver object of the run is ours and not const; the accessor is.
      auto& data = const_cast<adsim::SolverData&>(solver.GetSolverData());
      data.SetReInitObserver(this);
      void* ida = data.IdaMemory();
      if (variant_.eta_max > 0.0) IDASetEtaMax(ida, variant_.eta_max);
    }
    ~StepStartHook() override {
      if (nls_) SUNNonlinSolFree(nls_);
      if (active_ == this) active_ = nullptr;
    }
    StepStartHook(const StepStartHook&) = delete;
    StepStartHook& operator=(const StepStartHook&) = delete;

    void BeforeReInit(void* ida, double) override { CloseAttempt(ida); }

    int AfterReInit(void* ida, double t) override {
      last_etf_ = 0;
      if (trace_ && !nls_) AttachNewton(ida);
      const adsim::State& state = solver_.GetRunState();
      // Only the restart at the start of a cycle step: a restart inside it (a
      // retry, a widened band) keeps the step size that the solver chose.
      if (state.step < 0 || t != state.step_start_time || t == started_at_) return IDA_SUCCESS;
      started_at_ = t;
      const size_t s = static_cast<size_t>(state.step);
      double h = 0.0;
      if (variant_.step_fraction > 0.0) h = variant_.step_fraction * step_times_[s];
      if (variant_.previous_fraction > 0.0) h = variant_.previous_fraction * ramp_end_[s];
      return h > 0.0 ? IDASetInitStep(ida, h) : IDA_SUCCESS;
    }

    void OnStep(double t, double dt, int cycle, int step) {
      const size_t s = static_cast<size_t>(step);
      const double t_rel = t - solver_.GetRunState().step_start_time;
      if (cycle != cycle_ || step != step_) {
        cycle_ = cycle;
        step_ = step;
        if (step == 0) counts.assign(step_times_.size(), StartCounts{});
        accepted_ = 0;
        ramping_ = cycle == 0;
      }
      ++counts[s].total;
      if (t_rel <= 1e-3) ++counts[s].first_ms;
      if (t_rel <= 1.0) ++counts[s].first_s;
      // The start-up ramp of the first cycle (which starts at init_step) ends
      // at the first step that does not double the one before. IDA takes the
      // first two steps at the same size.
      if (ramping_ && ++accepted_ > 2 && dt < 1.9 * last_dt_) {
        ramp_end_[s] = last_dt_;
        ramping_ = false;
      }
      last_dt_ = dt;
      if (trace_) {
        const auto& u = solver_.GetEquations().velocity.var;
        accepted_velocity_.assign(u.begin(), u.end());
      }
    }

    void Finish() { CloseAttempt(const_cast<adsim::SolverData&>(solver_.GetSolverData()).IdaMemory()); }

    std::vector<StartCounts> counts;
    std::vector<Attempt> attempts;

  private:
    void AttachNewton(void* ida) {
      const N_Vector y = solver_.GetSolverData().StateVector();
      nls_ = SUNNonlinSol_Newton(y, y->sunctx);
      nls_->ops->solve = &StepStartHook::Solve;
      active_ = this;
      IDASetNonlinearSolver(ida, nls_);
      // Attaching a solver resets the iteration limit.
      IDASetMaxNonlinIters(ida, max_nonlin_iters);
    }

    // IDA counts an error-test failure only after the nonlinear solve returned,
    // so the outcome of an attempt is known when the next one starts.
    void CloseAttempt(void* ida) {
      if (!open_) return;
      long etf = 0;
      IDAGetNumErrTestFails(ida, &etf);
      if (etf > last_etf_ && attempts.back().result == 'A') attempts.back().result = 'E';
      last_etf_ = etf;
      open_ = false;
    }

    static int Solve(SUNNonlinearSolver nls, N_Vector y0, N_Vector ycor, N_Vector w, sunrealtype tol,
                     sunbooleantype setup, void* mem) {
      StepStartHook& self = *active_;
      self.CloseAttempt(mem);
      const int flag = SUNNonlinSolSolve_Newton(nls, y0, ycor, w, tol, setup, mem);
      const auto* newton = static_cast<SUNNonlinearSolverContent_Newton>(nls->content);
      Attempt a;
      const adsim::State& state = self.solver_.GetRunState();
      a.cycle = self.running_cycle;
      a.step = state.step;
      double t = 0.0;
      IDAGetCurrentTime(mem, &t);
      a.t = t - state.step_start_time;
      IDAGetCurrentStep(mem, &a.h);
      IDAGetCurrentOrder(mem, &a.order);
      a.result = flag == SUN_SUCCESS ? 'A' : 'C';
      a.iterations = newton->niters;
      a.stale = newton->nconvfails - (flag == SUN_SUCCESS ? 0 : 1) > 0 ? 1 : 0;
      self.Locate(flag == SUN_SUCCESS ? ycor : newton->delta, w, a);
      self.attempts.push_back(std::move(a));
      self.open_ = true;
      return flag;
    }

    void Locate(N_Vector v, N_Vector w, Attempt& a) const {
      const adsim::SolverData& data = solver_.GetSolverData();
      const sunrealtype* e = N_VGetArrayPointer(v);
      const sunrealtype* ew = N_VGetArrayPointer(w);
      const sunrealtype* id = N_VGetArrayPointer(data.IdVector());
      const sunindextype n = N_VGetLength(v);
      sunindextype worst = 0;
      double largest = -1.0, sum = 0.0;
      for (sunindextype i = 0; i < n; ++i) {
        if (a.result == 'A' && suppress_alg && id[i] == 0.0) continue;
        const double x = std::abs(e[i] * ew[i]);
        sum += x * x;
        if (x > largest) { largest = x; worst = i; }
      }
      a.norm = std::sqrt(sum / static_cast<double>(n));
      const adsim::Equations& eq = solver_.GetEquations();
      const std::string where = eq.DescribeBandedIndex(static_cast<size_t>(worst));
      a.unknown = where.substr(0, where.find(" @ "));
      const adsim::BandedJacobian& jacobian = data.GetJacobian();
      a.cell = jacobian.CellOf(worst);
      a.component = jacobian.ComponentOf(jacobian.VariableOf(worst));
      const auto& u = eq.velocity.var;
      const int faces = static_cast<int>(u.size());
      if (a.cell >= 1 && a.cell - 1 < faces) a.u_left = u[a.cell - 1];
      if (a.cell >= 0 && a.cell < faces) a.u_right = u[a.cell];
      for (int f = 0; f < faces && f < static_cast<int>(accepted_velocity_.size()); ++f)
        if (u[f] * accepted_velocity_[f] < 0.0 && std::abs(u[f] - accepted_velocity_[f]) > 1e-9) ++a.reversed;
    }

    const Variant& variant_;
    adsim::CoupledSolver& solver_;
    std::vector<double> step_times_;
    bool trace_;
    std::vector<double> ramp_end_;
    double started_at_ = -1.0;
    int cycle_ = -1, step_ = -1;
    long accepted_ = 0;
    bool ramping_ = false;
    double last_dt_ = 0.0;
    std::vector<double> accepted_velocity_;
    SUNNonlinearSolver nls_ = nullptr;
    long last_etf_ = 0;
    bool open_ = false;
    static StepStartHook* active_;  // the function table has no user pointer

  public:
    int max_nonlin_iters = 15;
    bool suppress_alg = true;
    int running_cycle = 0;  // the running cycle (1-based), from the solver's log messages
  };

  StepStartHook* StepStartHook::active_ = nullptr;

  struct Measurement {
    bool ok = false;
    std::string message;
    adsim::IntegrationStats stats;  // of the measured cycle
    double wall_s = 0.0;            // of the measured cycle
    std::vector<StartCounts> counts;
    std::vector<Attempt> attempts;
    adsim::CycleState state;
    std::vector<adsim::KPIRecord> kpis;
    std::vector<std::string> step_names;
  };

  Measurement Run(const std::string& deck, const adsim::CycleState& start, const Variant& v, double reltol, bool trace) {
    using Clock = std::chrono::steady_clock;
    Measurement m;
    adsim::Simulation sim = adsim::Simulation::FromFile(deck);
    for (const auto& [path, value] : v.parameters) sim.SetParameter(path, value);
    adsim::UserData& data = sim.Data();
    data.settings.acc_css.method_ = adsim::AccelerationMethod::NONE;
    if (!std::isnan(v.init_step)) data.settings.init_step = v.init_step;
    data.settings.step_growth_threshold_ = v.growth_threshold;
    if (v.dcj >= 0.0) data.settings.delta_cj_lsetup_ = v.dcj;
    std::vector<double> step_times;
    for (const auto& step : data.cycle.step_list_) {
      step_times.push_back(step.step_time_.Get());
      m.step_names.push_back(step.step_name_);
    }

    std::unique_ptr<StepStartHook> hook;
    const int cycles = v.lead_cycles + 1;
    adsim::IntegrationStats before;
    Clock::time_point t0{}, t1{};
    adsim::RunOptions run;
    run.cycles = cycles;
    run.min_cycles = 1000000;  // never stop at CSS: every variant runs the same cycles
    run.initial_state = &start;
    if (reltol > 0.0) run.reltol = reltol;
    run.on_message = [&](adsim::LogLevel, const std::string& text) {
      if (text.rfind("Solver initialised", 0) == 0) {
        hook = std::make_unique<StepStartHook>(v, *sim.BlockingSolver(), step_times, trace);
        hook->max_nonlin_iters = data.settings.max_nonlin_iters;
        hook->suppress_alg = data.settings.suppress_alg_;
      } else if (hook && text.rfind("Cycle ", 0) == 0) {
        ++hook->running_cycle;
        if (hook->running_cycle == cycles) {
          before = sim.BlockingSolver()->GetStatistics();
          t0 = Clock::now();
        }
      } else if (text.rfind("Solver completed", 0) == 0) {
        t1 = Clock::now();
      }
    };
    run.on_step = [&](double t, double dt, double, int cycle, int step) {
      if (hook) hook->OnStep(t, dt, cycle, step);
    };
    const adsim::RunResult result = sim.Run(run);
    m.ok = result.Ok();
    m.message = result.message;
    if (!m.ok || !hook) return m;
    hook->Finish();
    const adsim::IntegrationStats& after = result.stats;
    m.stats.num_steps = after.num_steps - before.num_steps;
    m.stats.num_res_evals = after.num_res_evals - before.num_res_evals;
    m.stats.num_nonlin_iters = after.num_nonlin_iters - before.num_nonlin_iters;
    m.stats.num_err_test_fails = after.num_err_test_fails - before.num_err_test_fails;
    m.stats.num_conv_fails = after.num_conv_fails - before.num_conv_fails;
    m.stats.num_jac_evals = after.num_jac_evals - before.num_jac_evals;
    m.stats.num_lin_setups = after.num_lin_setups - before.num_lin_setups;
    m.stats.recovered_steps = after.recovered_steps - before.recovered_steps;
    m.wall_s = std::chrono::duration<double>(t1 - t0).count();
    m.counts = hook->counts;
    for (auto& a : hook->attempts)
      if (a.cycle == cycles) m.attempts.push_back(std::move(a));
    m.state = sim.FinalState();
    m.kpis = sim.KPIs(cycles - 1);
    return m;
  }

  // Largest difference of the differential unknowns at the end of the cycle,
  // each relative to the largest value of its field in the reference.
  double StateError(const adsim::CycleState& a, const adsim::CycleState& ref, std::string& where) {
    if (a.y.size() != ref.y.size()) return kNaN;
    double worst = 0.0;
    for (const auto& field : ref.fields) {
      if (!field.differential) continue;
      double scale = 0.0, diff = 0.0;
      for (size_t i : field.index) {
        scale = std::max(scale, std::abs(ref.y[i]));
        diff = std::max(diff, std::abs(a.y[i] - ref.y[i]));
      }
      if (scale > 1e-6 && diff / scale > worst) { worst = diff / scale; where = field.name; }
    }
    return worst;
  }

  double KpiError(const std::vector<adsim::KPIRecord>& a, const std::vector<adsim::KPIRecord>& ref) {
    double worst = kNaN;
    for (size_t i = 0; i < a.size() && i < ref.size(); ++i) {
      if (!a[i].valid || !ref[i].valid) continue;
      for (double d : {a[i].purity - ref[i].purity, a[i].recovery - ref[i].recovery})
        if (std::isfinite(d)) worst = std::isnan(worst) ? std::abs(d) : std::max(worst, std::abs(d));
    }
    return worst;
  }

  std::string FileSafe(std::string s) {
    for (char& c : s)
      if (!std::isalnum(static_cast<unsigned char>(c)) && c != '.' && c != '=' && c != '-' && c != '_') c = '_';
    return s;
  }

  void WriteTrace(const std::string& path, const Measurement& m) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    std::fputs(kTraceHeader, f);
    for (const Attempt& a : m.attempts)
      std::fprintf(f, "%d,%s,%.12g,%.6g,%d,%c,%.4g,%s,%s,%d,%ld,%d,%.4g,%.4g,%d\n", a.step,
                   FileSafe(m.step_names[a.step]).c_str(), a.t, a.h, a.order, a.result, a.norm, FileSafe(a.unknown).c_str(),
                   a.component.c_str(), a.cell, a.iterations, a.stale, a.u_left, a.u_right, a.reversed);
    std::fclose(f);
  }

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> decks;
  std::vector<Variant> variants;
  std::string trace_dir;
  int settle = 0, repeat = 1;
  double ref_reltol = 1e-8;
  try {
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      const bool has_value = i + 1 < argc;
      if (arg == "--settle" && has_value) settle = std::atoi(argv[++i]);
      else if (arg == "--repeat" && has_value) repeat = std::max(1, std::atoi(argv[++i]));
      else if (arg == "--ref-reltol" && has_value) ref_reltol = std::atof(argv[++i]);
      else if (arg == "--trace" && has_value) trace_dir = argv[++i];
      else if (arg == "--variant" && has_value) variants.push_back(ParseVariant(argv[++i]));
      else if (arg.rfind("--", 0) == 0) throw std::invalid_argument("unknown option " + arg);
      else decks.push_back(arg);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 2;
  }
  if (decks.empty()) {
    std::fprintf(stderr, "usage: %s [--settle N] [--repeat N] [--ref-reltol R] [--trace DIR] [--variant SPEC]... deck.json ...\n", argv[0]);
    return 2;
  }
  if (variants.empty()) variants.push_back(Variant{});
  if (!trace_dir.empty()) std::filesystem::create_directories(trace_dir);

  int failures = 0;
  for (const auto& deck : decks) {
    const std::string name = std::filesystem::path(deck).stem().string();
    adsim::Simulation sim = adsim::Simulation::FromFile(deck);
    adsim::RunOptions to_css;
    if (settle > 0) to_css.cycles = settle;
    const adsim::RunResult settled = sim.Run(to_css);
    if (!settled.Ok()) {
      std::printf("%s FAILED to settle: %s\n", name.c_str(), settled.message.c_str());
      ++failures;
      continue;
    }
    const adsim::CycleState start = sim.FinalState();
    std::printf("%s: %s, %.1f s\n", name.c_str(), settled.message.c_str(), settled.wall_time_s);
    Measurement ref;
    if (ref_reltol > 0.0) ref = Run(deck, start, Variant{}, ref_reltol, false);

    for (const Variant& v : variants) {
      std::vector<double> walls;
      Measurement m;
      for (int r = 0; r < repeat; ++r) {
        m = Run(deck, start, v, 0.0, false);
        if (!m.ok) break;
        walls.push_back(m.wall_s);
      }
      if (!m.ok) {
        std::printf("  %-34s FAILED: %s\n", v.name.c_str(), m.message.c_str());
        ++failures;
        continue;
      }
      std::sort(walls.begin(), walls.end());
      std::string where = "-";
      const double state_error = ref.ok ? StateError(m.state, ref.state, where) : kNaN;
      const double kpi_error = ref.ok ? KpiError(m.kpis, ref.kpis) : kNaN;
      long first_ms = 0, first_s = 0;
      for (const auto& c : m.counts) { first_ms += c.first_ms; first_s += c.first_s; }
      const auto& s = m.stats;
      std::printf("  %-34s steps=%6ld (1ms %5ld, 1s %5ld) etf=%4ld ncf=%4ld nni=%6ld setups=%5ld retries=%ld wall=%.3fs "
                  "| state err %.1e (%s) KPI err %.1e | steps in 1ms/1s/all:",
                  v.name.c_str(), s.num_steps, first_ms, first_s, s.num_err_test_fails, s.num_conv_fails,
                  s.num_nonlin_iters, s.num_lin_setups, s.recovered_steps, walls[walls.size() / 2],
                  state_error, where.c_str(), kpi_error);
      for (size_t i = 0; i < m.counts.size(); ++i)
        std::printf(" %s %ld/%ld/%ld", FileSafe(m.step_names[i]).c_str(), m.counts[i].first_ms, m.counts[i].first_s, m.counts[i].total);
      std::printf("\n");
      if (!trace_dir.empty()) {
        const Measurement traced = Run(deck, start, v, 0.0, true);
        if (traced.stats.num_steps != s.num_steps || traced.state.y != m.state.y)
          std::printf("    WARNING: tracing changed the run\n");
        WriteTrace((std::filesystem::path(trace_dir) / (name + "__" + FileSafe(v.name) + ".csv")).string(), traced);
      }
      std::fflush(stdout);
    }
  }
  return failures == 0 ? 0 : 1;
}
