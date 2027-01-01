/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/optimisation_driver.h"
#include "adsim/solver/lifetime.h"
#include "adsim/solver/pareto.h"
#include "adsim/solver/state_cache.h"
#include "optimisation_detail.h"
#include "../objects/view_json.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <system_error>
#include <thread>

namespace adsim {

  using namespace optimisation_detail;

  namespace {

    using Clock = std::chrono::steady_clock;

    double Seconds(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

    // The KPI types a term references that kRunKPIs does not cover (a
    // reaction KPI): they are filled for every tracked component too.
    std::vector<KPIType> ExtraTypes(const OptimizationCostFunction& cost) {
      std::vector<KPIType> out;
      auto add = [&](KPIType t) {
        if (IsStepKPIType(t) || IsLifetimeKPIType(t)) return;
        if (std::find(std::begin(kRunKPIs), std::end(kRunKPIs), t) != std::end(kRunKPIs)) return;
        if (std::find(out.begin(), out.end(), t) == out.end()) out.push_back(t);
      };
      for (const auto& [id, term] : cost.GetObjectives()) {
        (void)id;
        add(term.type);
      }
      for (const auto& [id, term] : cost.GetConstraints()) {
        (void)id;
        add(term.type);
      }
      return out;
    }

    // The components an evaluation reports: every tracked component of the
    // deck, then the referenced components and steps not among them.
    std::vector<std::string> ReportedComponents(const UserData& data, const OptimizationCostFunction& cost) {
      std::vector<std::string> out;
      for (const auto& c : data.kpi_config.per_component)
        if (c.tracked && std::find(out.begin(), out.end(), c.product_component) == out.end())
          out.push_back(c.product_component);
      for (const std::string& c : cost.GetReferencedComponents())
        if (std::find(out.begin(), out.end(), c) == out.end()) out.push_back(c);
      return out;
    }

    // The per-cycle KPIs of one component from the records of a cycle.
    void FillRunKPIs(std::unordered_map<KPIType, double>& values, const std::vector<KPIRecord>& records,
                     const std::string& component, const std::vector<KPIType>& extra) {
      for (KPIType t : kRunKPIs) values[t] = kNaN;
      for (KPIType t : extra) values[t] = kNaN;
      for (const auto& k : records) {
        if (k.component != component) continue;
        for (KPIType t : kRunKPIs) values[t] = KPIValue(k, t);
        for (KPIType t : extra) values[t] = KPIValue(k, t);
        break;
      }
    }

    // One candidate in progress: an ordinary chunked run (warm-started from
    // the cache when there is one), or a lifetime run.
    struct Candidate {
      enum class Stage { Ordinary, Lifetime, Done };
      enum class Purpose { Search, Again, Cold };

      Purpose purpose = Purpose::Search;
      OptimizationEvaluation ev;
      std::vector<double> u;  // the search coordinates (the cache key)
      CycleStateCache* cache = nullptr;
      bool lifetime = false;  // the candidate is evaluated by a lifetime run
      Stage stage = Stage::Done;
      std::unique_ptr<Simulation> sim;
      std::unique_ptr<Lifetime> life;
      CachedRunInfo info;
      double failed_time = 0.0;  // the wall time of a failed warm-started run
      double seconds = 0.0;      // the time spent on the candidate (GlobalSearch::Tell)
      // A candidate of a batch: its start was looked up in the cache before
      // the batch (`start`, null: cold), and its final state is cached after
      // the batch (cache_final), so it reads and writes nothing shared.
      bool batched = false;
      const CycleState* start = nullptr;
      double start_distance = kNaN;
      bool cache_final = false;
    };

    // The threads of a batch: settings.threads, one where threads cannot be
    // started (a WebAssembly build without them).
    int BatchThreads(int threads, size_t jobs) {
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__)
      (void)threads;
      (void)jobs;
      return 1;
#else
      return static_cast<int>(std::min<size_t>(static_cast<size_t>(std::max(1, threads)), jobs));
#endif
    }

  }  // namespace

  // ---- the run -------------------------------------------------------------------

  struct OptimisationRun::Impl {
    enum class Phase { Seeds, Search, Again, Confirm, Done };

    std::string deck;
    std::vector<OptimizationVariable> variables;
    OptimizationCostFunction cost;
    SimulationOptimizerSettings settings;
    OptimisationMethod method = OptimisationMethod::MAXLIPO;

    RunStatus status = RunStatus::NotRun;
    std::string message;
    bool lifetime = false;
    int budget = 1;
    std::vector<double> lower, upper;  // search coordinates
    std::vector<KPIType> extra;        // referenced KPI types beyond kRunKPIs
    std::unique_ptr<CycleStateCache> cache;

    Phase phase = Phase::Done;
    std::unique_ptr<GlobalSearch> search;
    std::unique_ptr<ParetoSearch> pareto;
    std::vector<ParetoPoint> points;
    size_t seed_next = 0;
    std::vector<std::vector<double>> seed_u;
    std::vector<double> seed_cost;
    int keep = -1;  // lifetime: the evaluation whose LifetimeResult is kept
    std::vector<double> u_best;
    size_t confirm_next = 0;  // PARETO: the next front point to re-run cold
    std::optional<Candidate> current;
    bool cancelled = false;

    // A batch in progress (settings.parallel_batches): candidates that do not
    // depend on each other's results, run on worker threads (or one after
    // another on the calling thread) and recorded together, in order.
    struct Batch {
      struct Job {
        Candidate c;
        std::vector<double> x;
        int index = -1;
      };
      std::vector<Job> jobs;
      std::vector<std::thread> pool;
      std::atomic<size_t> next{0};
      std::atomic<bool> stop{false};
      std::mutex mutex;
      std::condition_variable cv;
      size_t finished = 0;      // guarded by mutex
      size_t inline_next = 0;   // no workers: the job the calling thread runs
      bool inline_begun = false;
    };
    std::unique_ptr<Batch> batch;

    ~Impl() { JoinBatch(true); }

    SimulationOptimizationResult result;
    SimulationParetoResult front;

    std::vector<OptimizationEvaluation>& Evaluations() {
      return method == OptimisationMethod::PARETO ? front.evaluations : result.evaluations;
    }

    // ---- one candidate ---------------------------------------------------------

    // x: the candidate's values; u: its search coordinates (the cache key).
    void Begin(Candidate& c, const std::vector<double>& x, const std::vector<double>& u, int index,
               CycleStateCache* with_cache, bool as_lifetime) {
      const auto t0 = Clock::now();
      c.u = u;
      c.cache = with_cache;
      c.lifetime = as_lifetime;
      c.ev.index = index;
      c.ev.x = x;
      c.ev.assigned.assign(settings.assign.size(), kNaN);
      c.sim = std::make_unique<Simulation>();
      try {
        SetUpCandidate(*c.sim, deck, variables, c.ev.x, settings);
        for (size_t i = 0; i < settings.assign.size(); ++i)
          c.ev.assigned[i] = c.sim->GetParameter(settings.assign[i].first);
      } catch (const std::exception& e) {
        c.ev.status = RunStatus::Failed;
        c.ev.message = e.what();
        c.stage = Candidate::Stage::Done;
        c.seconds += Seconds(t0);
        return;
      }
      if (as_lifetime) StartLifetime(c);
      else StartOrdinary(c);
      c.seconds += Seconds(t0);
    }

    void Note(Candidate& c, const std::string& text) {
      if (!c.info.note.empty()) c.info.note += "; ";
      c.info.note += text;
    }

    // As RunWithStateCache: the nearest cached state, unless it does not fit
    // the deck (skipped with a note).
    void StartOrdinary(Candidate& c) {
      c.stage = Candidate::Stage::Ordinary;
      c.info = CachedRunInfo{};
      c.failed_time = 0.0;
      Simulation& sim = *c.sim;
      if (settings.cycles > 0) sim.Data().cycle.number_of_cycles_ = std::max(1, settings.cycles);
      const CycleState* start = nullptr;
      double distance = kNaN;
      if (c.batched) {
        start = c.start;
        distance = c.start_distance;
      } else if (c.cache && !c.cache->Empty()) {
        start = c.cache->Nearest(c.u, &distance);
      }
      if (start) {
        std::string reason;
        try {
          reason = sim.CheckState(*start);
        } catch (const std::exception& e) {
          reason = e.what();
        }
        if (!reason.empty()) {
          Note(c, "warm start skipped, the cached state does not fit the deck: " + reason);
          c.info.skipped = true;
          start = nullptr;
        }
      }
      if (start) {
        c.info.warm = true;
        c.info.distance = distance;
        c.info.start_cycles = start->cycles;
      }
      // Start copies the state: the cache may change before the run ends.
      if (!sim.Start(LogLevel::LOW, {}, start)) RetryOrFinish(c);
    }

    // The ordinary run stopped (or did not start): a failed warm-started run
    // is repeated cold once, else the run is done.
    void RetryOrFinish(Candidate& c) {
      Simulation& sim = *c.sim;
      if (sim.LastResult().status == RunStatus::Failed && c.info.warm) {
        Note(c, "the warm-started run failed (" + sim.LastResult().message +
                    "); repeated from the initial conditions");
        c.info.retried_cold = true;
        c.info.warm = false;
        c.info.distance = kNaN;
        c.info.start_cycles = 0;
        c.failed_time += sim.LastResult().wall_time_s;
        if (sim.Start(LogLevel::LOW, {}, nullptr)) return;
      }
      FinishOrdinary(c);
    }

    void FinishOrdinary(Candidate& c) {
      Simulation& sim = *c.sim;
      RunResult r = sim.LastResult();
      r.wall_time_s += c.failed_time;
      // Only a cyclic steady state is cached (state_cache.h).
      if (c.cache && r.Ok() && r.css_reached && sim.HasFinalState()) {
        if (c.batched) {
          c.cache_final = true;  // CacheBatched, after the batch
        } else {
          try {
            c.cache->Add(c.u, sim.FinalState());
            c.info.cached = true;
          } catch (const std::exception& e) {
            Note(c, std::string("the final state was not cached: ") + e.what());
          }
        }
      }
      OptimizationEvaluation& ev = c.ev;
      ev.warm = c.info.warm;
      ev.distance = c.info.distance;
      ev.note = c.info.note;
      ev.health_warnings = r.health_warnings;
      if (r.Ok()) ev.measures = MeasureLimits(sim.OperatingLimits(-1), r.healthy, r.css_reached);

      ev.status = r.status;
      ev.message = r.message;
      ev.css_reached = r.css_reached;
      ev.cycles_run = r.cycles_run;
      ev.wall_time_s = r.wall_time_s;
      ev.accepted = r.Ok() && (!settings.require_css || r.css_reached);
      if (r.Ok() && settings.require_css && !r.css_reached)
        ev.message = "did not reach cyclic steady state in " + std::to_string(r.cycles_run) + " cycles";
      c.stage = Candidate::Stage::Done;
      if (!ev.accepted) return;

      const std::vector<KPIRecord> records = sim.KPIs(-1);
      std::vector<StepEndPressure> step_pressures;
      for (const std::string& component : ReportedComponents(sim.Data(), cost)) {
        auto& values = ev.kpis[component];
        if (IsStepReference(component)) {
          for (KPIType t : kStepKPIs) values[t] = kNaN;
          if (step_pressures.empty()) step_pressures = sim.StepEndPressures(-1);
          const int s = ResolveStepReference(sim.Data().cycle.step_list_, component);
          if (s >= 0 && static_cast<size_t>(s) < step_pressures.size())
            for (KPIType t : kStepKPIs) values[t] = StepKPIValue(step_pressures[static_cast<size_t>(s)], t);
          continue;
        }
        FillRunKPIs(values, records, component, extra);
      }
      Score(ev);
    }

    void StartLifetime(Candidate& c) {
      c.stage = Candidate::Stage::Lifetime;
      Simulation& sim = *c.sim;
      if (settings.cycles > 0) sim.Data().cycle.number_of_cycles_ = settings.cycles;
      c.life = std::make_unique<Lifetime>(sim, settings.lifetime);
      if (!c.life->Start()) FinishLifetime(c);
    }

    void FinishLifetime(Candidate& c) {
      auto result = std::make_shared<LifetimeResult>(c.life->Result());
      c.life.reset();
      c.stage = Candidate::Stage::Done;
      OptimizationEvaluation& ev = c.ev;
      const LifetimeResult& r = *result;
      ev.status = r.status;
      ev.message = r.message;
      ev.css_reached = !r.epochs.empty();
      for (const auto& e : r.epochs) ev.css_reached = ev.css_reached && e.css_reached;
      ev.cycles_run = r.css_cycles;
      ev.wall_time_s = r.wall_time_s;
      ev.lifetime = result;
      // The operating limits, run health and CSS of the first CSS solve (the
      // fresh sorbent), as the per-cycle KPIs are the first epoch's.
      if (r.first_solve_limits.cycle >= 0) {
        ev.health_warnings = r.first_solve_health;
        ev.measures = MeasureLimits(r.first_solve_limits, r.first_solve_health.empty(), r.first_solve_css);
      }
      ev.accepted = r.Ok() && (!settings.require_css || ev.css_reached);
      if (r.Ok() && settings.require_css && !ev.css_reached)
        ev.message = "a CSS solve of the lifetime run did not reach cyclic steady state";
      if (!ev.accepted) return;

      const std::vector<KPIRecord> no_records;
      const std::vector<KPIRecord>& records = r.epochs.empty() ? no_records : r.epochs.front().kpis;
      for (const std::string& component : ReportedComponents(c.sim->Data(), cost)) {
        auto& values = ev.kpis[component];
        FillRunKPIs(values, records, component, extra);
        for (KPIType t : kLifetimeKPIs) {
          const auto it = r.kpis.find(LifetimeResultKey(component, t));
          values[t] = it == r.kpis.end() ? kNaN : it->second;
        }
      }
      Score(ev);
    }

    void Score(OptimizationEvaluation& ev) const {
      ev.cost = cost.ComputeCost(ev.kpis, &ev.measures);
      ev.objectives = cost.ObjectiveValues(ev.kpis);
      ev.violation = cost.Violation(ev.kpis, &ev.measures);
      ev.feasible = ev.accepted && ev.violation == 0.0;
    }

    // Advances the candidate for up to `ms`; true when it is done.
    bool AdvanceCandidate(Candidate& c, int ms) {
      const auto t0 = Clock::now();
      if (c.stage == Candidate::Stage::Ordinary) {
        if (c.sim->Advance(ms) != RunStatus::Running) RetryOrFinish(c);
      } else if (c.stage == Candidate::Stage::Lifetime) {
        if (c.life->Advance(ms) != RunStatus::Running) FinishLifetime(c);
      }
      c.seconds += Seconds(t0);
      return c.stage == Candidate::Stage::Done;
    }

    // Stops the candidate in progress: it ends as Cancelled.
    void Cancel(Candidate& c) {
      if (c.stage == Candidate::Stage::Done) return;  // it ended before it ran
      if (c.stage == Candidate::Stage::Ordinary) {
        c.sim->Stop();
        FinishOrdinary(c);
      } else if (c.stage == Candidate::Stage::Lifetime) {
        c.life->Stop();
        FinishLifetime(c);
      }
      c.ev.status = RunStatus::Cancelled;
      c.ev.accepted = false;
      c.ev.feasible = false;
      c.ev.cost = kOptimisationPenaltyCost;
      if (c.ev.message.empty()) c.ev.message = "optimisation cancelled";
    }

    // ---- the search ------------------------------------------------------------

    void Emit(const OptimizationEvaluation& ev) const {
      if (settings.on_evaluation) settings.on_evaluation(ev);
    }

    // Starts the next candidate, or moves to the next phase. False when there
    // is nothing more to run.
    bool Next() {
      for (;;) {
        switch (phase) {
          case Phase::Seeds: {
            if (seed_next < settings.seed_points.size()) {
              const auto& p = settings.seed_points[seed_next];
              std::vector<double> u(p.size());
              for (size_t i = 0; i < p.size(); ++i) u[i] = ToSearch(variables[i], p[i]);
              BeginSearchCandidate(u);
              return true;
            }
            EndSeeds();
            continue;
          }
          case Phase::Search: {
            if (!cancelled) {
              if (method == OptimisationMethod::PARETO) {
                std::vector<double> u;
                if (pareto->Next(points, u)) {
                  BeginSearchCandidate(u);
                  return true;
                }
              } else if (search && !search->Done()) {
                BeginSearchCandidate(search->Ask());
                return true;
              }
            }
            EndSearch();
            continue;
          }
          case Phase::Again: {
            OptimizationEvaluation& best = result.evaluations[static_cast<size_t>(result.best_index)];
            current.emplace();
            current->purpose = Candidate::Purpose::Again;
            Begin(*current, best.x, u_best, best.index, nullptr, true);
            return true;
          }
          case Phase::Confirm: {
            if (method == OptimisationMethod::PARETO) {
              if (cancelled || confirm_next >= front.front.size()) {
                phase = Phase::Done;
                continue;
              }
              const auto& ev = front.evaluations[static_cast<size_t>(front.front[confirm_next])];
              std::vector<double> u(ev.x.size());
              for (size_t k = 0; k < u.size(); ++k) u[k] = ToSearch(variables[k], ev.x[k]);
              current.emplace();
              current->purpose = Candidate::Purpose::Cold;
              Begin(*current, ev.x, u, -1, nullptr, false);
              ++confirm_next;
              return true;
            }
            current.emplace();
            current->purpose = Candidate::Purpose::Cold;
            Begin(*current, result.x, u_best, -1, nullptr, false);
            return true;
          }
          case Phase::Done: return false;
        }
      }
    }

    // The seed points are evaluated: the search starts from them.
    void EndSeeds() {
      const int left = budget - static_cast<int>(seed_u.size());
      if (left > 0 && !cancelled) search = std::make_unique<GlobalSearch>(lower, upper, left, seed_u, seed_cost);
      phase = Phase::Search;
    }

    // ---- batches (settings.parallel_batches) ------------------------------------

    // Starts a batch when the next candidates do not depend on each other's
    // results; false when the next candidate is to be run on its own (Next).
    bool StartBatch() {
      if (!settings.parallel_batches || lifetime || cancelled) return false;
      struct Spec {
        Candidate::Purpose purpose;
        std::vector<double> u;
      };
      std::vector<Spec> specs;
      if (phase == Phase::Seeds) {
        if (seed_next >= settings.seed_points.size()) {
          EndSeeds();
        } else {
          for (size_t k = seed_next; k < settings.seed_points.size(); ++k) {
            const auto& p = settings.seed_points[k];
            std::vector<double> u(p.size());
            for (size_t i = 0; i < p.size(); ++i) u[i] = ToSearch(variables[i], p[i]);
            specs.push_back({Candidate::Purpose::Search, std::move(u)});
          }
        }
      }
      if (specs.empty() && phase == Phase::Search) {
        if (method == OptimisationMethod::PARETO) {
          // The seed points and the Latin hypercube start: ParetoSearch::Next
          // returns them whatever the results so far.
          const int seeds = static_cast<int>(settings.seed_points.size());
          const int fixed = std::min(budget, seeds + std::max(0, std::min(settings.n_init_samples, budget - seeds)));
          std::vector<ParetoPoint> done = points;
          std::vector<double> u;
          while (static_cast<int>(done.size()) < fixed && pareto->Next(done, u)) {
            specs.push_back({Candidate::Purpose::Search, u});
            done.emplace_back();
          }
        } else if (search && !search->Done()) {
          const int n = search->IndependentPoints();
          if (n > 1)
            for (auto& u : search->AskBatch(n)) specs.push_back({Candidate::Purpose::Search, std::move(u)});
        }
      }
      if (specs.empty() && phase == Phase::Confirm && method == OptimisationMethod::PARETO) {
        for (; confirm_next < front.front.size(); ++confirm_next) {
          const auto& ev = front.evaluations[static_cast<size_t>(front.front[confirm_next])];
          std::vector<double> u(ev.x.size());
          for (size_t k = 0; k < u.size(); ++k) u[k] = ToSearch(variables[k], ev.x[k]);
          specs.push_back({Candidate::Purpose::Cold, std::move(u)});
        }
      }
      if (specs.empty()) return false;

      batch = std::make_unique<Batch>();
      const int base = static_cast<int>(Evaluations().size());
      batch->jobs.resize(specs.size());
      for (size_t i = 0; i < specs.size(); ++i) {
        Batch::Job& job = batch->jobs[i];
        Candidate& c = job.c;
        c.purpose = specs[i].purpose;
        c.batched = true;
        c.u = std::move(specs[i].u);
        job.x = c.purpose == Candidate::Purpose::Cold
                    ? front.evaluations[static_cast<size_t>(front.front[confirm_next - specs.size() + i])].x
                    : Values(variables, c.u);
        job.index = c.purpose == Candidate::Purpose::Search ? base + static_cast<int>(i) : -1;
        c.cache = c.purpose == Candidate::Purpose::Search ? cache.get() : nullptr;
        // The snapshot: every start is looked up before the batch runs, and
        // nothing is cached until it has ended.
        if (c.cache && !c.cache->Empty()) c.start = c.cache->Nearest(c.u, &c.start_distance);
      }
      const int threads = BatchThreads(settings.threads, batch->jobs.size());
      if (threads > 1) {
        try {
          for (int t = 0; t < threads; ++t) batch->pool.emplace_back([this] { Work(); });
        } catch (const std::system_error&) {
          // Fewer threads (none: the calling thread runs the batch).
        }
      }
      return true;
    }

    // Begins job i of the batch.
    void BeginJob(Batch::Job& job) {
      Candidate& c = job.c;
      const std::vector<double> u = c.u;
      Begin(c, job.x, u, job.index, c.cache, false);
    }

    // A worker thread: runs jobs until none is left or the batch is stopped.
    // Every job it takes is begun, so the jobs begun are always the first ones.
    void Work() {
      Batch& b = *batch;
      while (!b.stop) {
        const size_t i = b.next++;
        if (i >= b.jobs.size()) break;
        Batch::Job& job = b.jobs[i];
        BeginJob(job);
        while (job.c.stage != Candidate::Stage::Done) {
          if (b.stop) {
            Cancel(job.c);
            break;
          }
          AdvanceCandidate(job.c, 100);
        }
        if (!job.c.cache_final) job.c.sim.reset();
        {
          std::lock_guard<std::mutex> lock(b.mutex);
          ++b.finished;
        }
        b.cv.notify_all();
      }
    }

    // Advances the batch until the deadline; true when it has ended (and is
    // recorded).
    bool AdvanceBatch(Clock::time_point deadline) {
      Batch& b = *batch;
      if (!b.pool.empty()) {
        std::unique_lock<std::mutex> lock(b.mutex);
        if (!b.cv.wait_until(lock, deadline, [&] { return b.finished >= b.jobs.size(); })) return false;
        lock.unlock();
        FinishBatch();
        return true;
      }
      // No workers: the calling thread runs the jobs one after another.
      while (b.inline_next < b.jobs.size()) {
        Batch::Job& job = b.jobs[b.inline_next];
        if (!b.inline_begun) {
          BeginJob(job);
          b.inline_begun = true;
        }
        const auto left = std::chrono::duration_cast<std::chrono::milliseconds>(deadline - Clock::now()).count();
        if (job.c.stage == Candidate::Stage::Done ||
            AdvanceCandidate(job.c, static_cast<int>(std::max<long long>(1, left)))) {
          if (!job.c.cache_final) job.c.sim.reset();
          ++b.inline_next;
          b.inline_begun = false;
        }
        if (Clock::now() >= deadline) break;
      }
      if (b.inline_next < b.jobs.size()) return false;
      FinishBatch();
      return true;
    }

    // Stops the batch: the jobs in progress end as Cancelled, the jobs not
    // begun are dropped, and the rest are recorded.
    void StopBatch() {
      if (!batch) return;
      Batch& b = *batch;
      if (b.pool.empty() && b.inline_begun && b.inline_next < b.jobs.size()) {
        Cancel(b.jobs[b.inline_next].c);
        ++b.inline_next;
        b.inline_begun = false;
      }
      b.stop = true;
      FinishBatch();
    }

    // Waits for the workers (stop: tell them to cancel their jobs first).
    void JoinBatch(bool stop = false) {
      if (!batch) return;
      if (stop) batch->stop = true;
      for (auto& t : batch->pool)
        if (t.joinable()) t.join();
    }

    // Records the jobs begun, in order: each final state is cached first, so
    // the next batch (or candidate) sees the cache that one thread gives.
    void FinishBatch() {
      JoinBatch();
      std::unique_ptr<Batch> b = std::move(batch);
      const size_t begun = b->pool.empty() ? b->inline_next : std::min(b->next.load(), b->jobs.size());
      for (size_t i = 0; i < begun; ++i) {
        Candidate& c = b->jobs[i].c;
        if (c.cache_final && c.sim) {
          try {
            c.cache->Add(c.u, c.sim->FinalState());
            c.info.cached = true;
          } catch (const std::exception& e) {
            Note(c, std::string("the final state was not cached: ") + e.what());
            c.ev.note = c.info.note;
          }
        }
        c.sim.reset();
        Record(c);
      }
    }

    void BeginSearchCandidate(const std::vector<double>& u) {
      current.emplace();
      current->purpose = Candidate::Purpose::Search;
      Begin(*current, Values(variables, u), u, static_cast<int>(Evaluations().size()), cache.get(), lifetime);
    }

    // A finished candidate.
    void Record(Candidate& c) {
      OptimizationEvaluation& ev = c.ev;
      if (ev.status == RunStatus::Cancelled) cancelled = true;
      switch (c.purpose) {
        case Candidate::Purpose::Search: {
          Emit(ev);
          if (method == OptimisationMethod::PARETO) {
            ParetoPoint p;
            p.ok = ev.accepted && !ev.objectives.empty();
            for (size_t k = 0; k < front.objectives.size() && p.ok; ++k) {
              const double v = k < ev.objectives.size() ? ev.objectives[k] : kNaN;
              if (!std::isfinite(v)) p.ok = false;
              p.f.push_back(front.objectives[k].direction == ObjectiveDirection::MAXIMIZE ? -v : v);
            }
            p.violation = std::isfinite(ev.violation) ? ev.violation : 0.0;
            if (p.ok && !std::isfinite(ev.violation)) p.ok = false;
            p.x = c.u;
            points.push_back(std::move(p));
            front.evaluations.push_back(std::move(ev));
            return;
          }
          if (ev.lifetime) {
            if (keep < 0 || ev.cost < result.evaluations[static_cast<size_t>(keep)].cost) {
              if (keep >= 0) result.evaluations[static_cast<size_t>(keep)].lifetime.reset();
              keep = ev.index;
            } else {
              ev.lifetime.reset();
            }
          }
          const double y = ev.cost;
          result.evaluations.push_back(std::move(ev));
          if (phase == Phase::Seeds) {
            seed_u.push_back(c.u);
            seed_cost.push_back(y);
            ++seed_next;
          } else if (search) {
            search->Tell(y, c.seconds);
          }
          return;
        }
        case Candidate::Purpose::Again: {
          OptimizationEvaluation& best = result.evaluations[static_cast<size_t>(result.best_index)];
          if (ev.status != RunStatus::Cancelled) best.lifetime = ev.lifetime;
          result.lifetime = best.lifetime;
          phase = Phase::Done;
          return;
        }
        case Candidate::Purpose::Cold: {
          if (method == OptimisationMethod::PARETO) {
            Emit(ev);
            front.cold.push_back(std::move(ev));
            return;
          }
          result.cold = std::move(ev);
          result.rerun_cold = true;
          result.cost = result.cold.cost;
          Emit(result.cold);
          phase = Phase::Done;
          return;
        }
      }
    }

    void EndSearch() {
      if (method == OptimisationMethod::PARETO) {
        std::vector<size_t> nd = NonDominated(points);
        std::stable_sort(nd.begin(), nd.end(), [&](size_t a, size_t b) { return points[a].f[0] < points[b].f[0]; });
        front.front.clear();
        for (size_t i : nd) front.front.push_back(static_cast<int>(i));
        front.cancelled = cancelled;
        if (lifetime) {
          // Keep the front points' lifetime runs only; no cold re-runs.
          std::vector<bool> on_front(front.evaluations.size(), false);
          for (int i : front.front) on_front[static_cast<size_t>(i)] = true;
          for (size_t i = 0; i < front.evaluations.size(); ++i)
            if (!on_front[i]) front.evaluations[i].lifetime.reset();
          phase = Phase::Done;
          return;
        }
        if (settings.rerun_front_cold && !cancelled) {
          front.rerun_cold = true;
          confirm_next = 0;
          phase = Phase::Confirm;
          return;
        }
        phase = Phase::Done;
        return;
      }

      auto& evs = result.evaluations;
      if (settings.seed_points.empty()) {
        if (search && search->Calls() > 0) {
          u_best = search->BestX();
          result.x = Values(variables, u_best);
          result.search_cost = search->BestCost();
          for (const auto& ev : evs) {
            if (ev.x == result.x) {
              result.best_index = ev.index;
              break;
            }
          }
        }
      } else if (!evs.empty()) {
        // The best evaluation (the first of equal ones): dlib may return a
        // seed point through a log transform, so it is matched by cost.
        for (const auto& ev : evs)
          if (result.best_index < 0 || ev.cost < evs[static_cast<size_t>(result.best_index)].cost)
            result.best_index = ev.index;
        const OptimizationEvaluation& best = evs[static_cast<size_t>(result.best_index)];
        result.x = best.x;
        result.search_cost = best.cost;
        u_best.resize(variables.size());
        for (size_t i = 0; i < variables.size(); ++i) u_best[i] = ToSearch(variables[i], result.x[i]);
      }
      result.cost = result.search_cost;
      phase = Phase::Done;
      if (result.best_index < 0) return;

      if (lifetime) {
        // No cold re-run: every candidate's lifetime run started cold. The
        // optimum's LifetimeResult is the kept one; should the search report
        // another evaluation of equal cost, its run is repeated.
        OptimizationEvaluation& best = evs[static_cast<size_t>(result.best_index)];
        if (!best.lifetime && best.accepted && !cancelled) {
          phase = Phase::Again;
          return;
        }
        result.lifetime = best.lifetime;
        return;
      }
      if (settings.rerun_cold && !cancelled) phase = Phase::Confirm;
    }

    void Finish() {
      result.cancelled = cancelled;
      front.cancelled = cancelled;
      status = cancelled ? RunStatus::Cancelled : RunStatus::Completed;
      message = cancelled ? "optimisation cancelled" : "optimisation finished";
    }
  };

  OptimisationRun::OptimisationRun(std::string deck_json, std::vector<OptimizationVariable> variables,
                                   OptimizationCostFunction cost, SimulationOptimizerSettings settings,
                                   OptimisationMethod method)
      : impl_(std::make_unique<Impl>()) {
    impl_->deck = std::move(deck_json);
    impl_->variables = std::move(variables);
    impl_->cost = std::move(cost);
    impl_->settings = std::move(settings);
    impl_->method = method;
  }

  OptimisationRun::OptimisationRun(std::string deck_json, OptimisationProblem problem)
      : OptimisationRun(std::move(deck_json), std::move(problem.variables), std::move(problem.cost),
                        std::move(problem.settings), problem.method) {}

  OptimisationRun::~OptimisationRun() = default;

  bool OptimisationRun::Start() {
    Impl& m = *impl_;
    if (m.status == RunStatus::Running) throw std::logic_error("the optimisation is already running");
    try {
      CheckOptimization(m.deck, m.variables, m.cost, m.settings);
      if (m.method == OptimisationMethod::PARETO && m.cost.GetObjectives().size() < 2)
        throw std::invalid_argument("a multi-objective search needs two or more objectives");
    } catch (const std::exception& e) {
      m.status = RunStatus::Failed;
      m.message = e.what();
      return false;
    }
    m.result = SimulationOptimizationResult{};
    m.front = SimulationParetoResult{};
    m.front.objectives = m.cost.OrderedObjectives();
    m.lifetime = IsLifetimeOptimization(m.cost);
    m.extra = ExtraTypes(m.cost);
    m.budget = std::max(1, m.settings.n_init_samples + m.settings.n_iterations);
    m.lower.clear();
    m.upper.clear();
    for (const auto& v : m.variables) {
      m.lower.push_back(ToSearch(v, v.lower));
      m.upper.push_back(ToSearch(v, v.upper));
    }
    // Lifetime candidates start cold (the lifetime driver warm-starts its
    // own CSS solves).
    m.cache.reset();
    if (m.settings.warm_start && !m.lifetime)
      m.cache = std::make_unique<CycleStateCache>(m.lower, m.upper, m.settings.cache_capacity);
    m.search.reset();
    m.pareto.reset();
    m.points.clear();
    m.seed_next = 0;
    m.seed_u.clear();
    m.seed_cost.clear();
    m.keep = -1;
    m.u_best.clear();
    m.confirm_next = 0;
    m.current.reset();
    m.cancelled = false;
    if (m.method == OptimisationMethod::PARETO) {
      ParetoSearchSettings ps;
      ps.n_init_samples = m.settings.n_init_samples;
      ps.evaluations = m.budget;
      ps.random_seed = m.settings.random_seed;
      m.pareto = std::make_unique<ParetoSearch>(m.lower, m.upper, nullptr, ps);
      for (const auto& p : m.settings.seed_points) {
        std::vector<double> u(p.size());
        for (size_t i = 0; i < p.size(); ++i) u[i] = std::clamp(ToSearch(m.variables[i], p[i]), m.lower[i], m.upper[i]);
        m.pareto->AddSeedPoint(std::move(u));
      }
      m.phase = Impl::Phase::Search;
    } else if (m.settings.seed_points.empty()) {
      m.search = std::make_unique<GlobalSearch>(m.lower, m.upper, m.budget);
      m.phase = Impl::Phase::Search;
    } else {
      m.phase = Impl::Phase::Seeds;
    }
    m.status = RunStatus::Running;
    m.message.clear();
    return true;
  }

  RunStatus OptimisationRun::Advance(int max_time_ms) {
    Impl& m = *impl_;
    if (m.status != RunStatus::Running) return m.status;
    const auto deadline = Clock::now() + std::chrono::milliseconds(std::max(0, max_time_ms));
    do {
      if (m.settings.cancel && m.settings.cancel()) {
        Stop();
        break;
      }
      if (m.batch) {
        if (m.AdvanceBatch(deadline)) continue;
        break;
      }
      if (!m.current) {
        if (m.StartBatch()) continue;
        if (!m.Next()) {
          m.Finish();
          break;
        }
      }
      Candidate& c = *m.current;
      const auto left = std::chrono::duration_cast<std::chrono::milliseconds>(deadline - Clock::now()).count();
      if (c.stage == Candidate::Stage::Done || m.AdvanceCandidate(c, static_cast<int>(std::max<long long>(1, left)))) {
        Candidate done = std::move(c);
        m.current.reset();
        m.Record(done);
      }
    } while (Clock::now() < deadline);
    return m.status;
  }

  void OptimisationRun::Stop() {
    Impl& m = *impl_;
    if (m.status != RunStatus::Running) return;
    m.cancelled = true;
    m.StopBatch();
    if (m.current) {
      Candidate c = std::move(*m.current);
      m.current.reset();
      m.Cancel(c);
      m.Record(c);
    }
    // The search ends with what it has; no confirmation runs.
    if (m.phase == Impl::Phase::Seeds || m.phase == Impl::Phase::Search) m.EndSearch();
    if (m.method == OptimisationMethod::MAXLIPO && m.result.best_index >= 0 && m.lifetime && !m.result.lifetime)
      m.result.lifetime = m.result.evaluations[static_cast<size_t>(m.result.best_index)].lifetime;
    m.phase = Impl::Phase::Done;
    m.Finish();
  }

  bool OptimisationRun::IsRunning() const { return impl_->status == RunStatus::Running; }
  RunStatus OptimisationRun::Status() const { return impl_->status; }
  const std::string& OptimisationRun::Message() const { return impl_->message; }
  int OptimisationRun::Budget() const { return impl_->budget; }
  OptimisationMethod OptimisationRun::Method() const { return impl_->method; }
  const std::vector<OptimizationVariable>& OptimisationRun::Variables() const { return impl_->variables; }
  const OptimizationCostFunction& OptimisationRun::Cost() const { return impl_->cost; }
  const SimulationOptimizerSettings& OptimisationRun::Settings() const { return impl_->settings; }

  double OptimisationRun::ProgressPercent() const {
    const Impl& m = *impl_;
    if (m.status == RunStatus::Completed) return 100.0;
    if (m.status != RunStatus::Running) return 0.0;
    const bool pareto = m.method == OptimisationMethod::PARETO;
    double total = m.budget;
    if (!m.lifetime) {
      if (pareto && m.settings.rerun_front_cold) total += static_cast<double>(m.front.front.size());
      if (!pareto && m.settings.rerun_cold) total += 1.0;
    }
    const double done = static_cast<double>(pareto ? m.front.evaluations.size() + m.front.cold.size()
                                                   : m.result.evaluations.size() + (m.result.rerun_cold ? 1 : 0));
    return std::min(99.0, 100.0 * done / std::max(1.0, total));
  }

  const std::vector<OptimizationEvaluation>& OptimisationRun::Evaluations() const {
    return impl_->method == OptimisationMethod::PARETO ? impl_->front.evaluations : impl_->result.evaluations;
  }

  const SimulationOptimizationResult& OptimisationRun::Result() const { return impl_->result; }
  const SimulationParetoResult& OptimisationRun::FrontResult() const { return impl_->front; }

  // ---- the blocking calls ----------------------------------------------------------

  namespace {

    // Start, Advance until the end. The settings' cancel poll is asked
    // between chunks (OptimisationRun::Advance).
    void Drive(OptimisationRun& run) {
      if (!run.Start()) throw std::invalid_argument(run.Message());
      while (run.Advance(200) == RunStatus::Running) {
      }
    }

  }  // namespace

  SimulationOptimizationResult OptimizeSimulation(const std::string& deck_json,
                                                  const std::vector<OptimizationVariable>& variables,
                                                  const OptimizationCostFunction& cost,
                                                  const SimulationOptimizerSettings& settings) {
    OptimisationRun run(deck_json, variables, cost, settings, OptimisationMethod::MAXLIPO);
    Drive(run);
    return run.Result();
  }

  SimulationParetoResult OptimizeSimulationFront(const std::string& deck_json,
                                                 const std::vector<OptimizationVariable>& variables,
                                                 const OptimizationCostFunction& cost,
                                                 const SimulationOptimizerSettings& settings) {
    OptimisationRun run(deck_json, variables, cost, settings, OptimisationMethod::PARETO);
    Drive(run);
    return run.FrontResult();
  }

  // ---- the problem as JSON -----------------------------------------------------------

  namespace {

    using rapidjson::Value;

    [[noreturn]] void Bad(const std::string& where, const std::string& what) {
      throw std::invalid_argument("optimisation problem: " + where + ": " + what);
    }

    const Value* Member(const Value& o, const char* key) {
      const auto it = o.FindMember(key);
      return it == o.MemberEnd() || it->value.IsNull() ? nullptr : &it->value;
    }

    double Number(const Value& o, const char* key, const std::string& where, std::optional<double> fallback = {}) {
      const Value* v = Member(o, key);
      if (!v) {
        if (fallback) return *fallback;
        Bad(where, std::string("'") + key + "' is missing");
      }
      if (!v->IsNumber()) Bad(where, std::string("'") + key + "' is not a number");
      return v->GetDouble();
    }

    std::string Text(const Value& o, const char* key, const std::string& where,
                     std::optional<std::string> fallback = {}) {
      const Value* v = Member(o, key);
      if (!v) {
        if (fallback) return *fallback;
        Bad(where, std::string("'") + key + "' is missing");
      }
      if (!v->IsString()) Bad(where, std::string("'") + key + "' is not text");
      return std::string(v->GetString(), v->GetStringLength());
    }

    bool Flag(const Value& o, const char* key, const std::string& where, bool fallback) {
      const Value* v = Member(o, key);
      if (!v) return fallback;
      if (!v->IsBool()) Bad(where, std::string("'") + key + "' is not true or false");
      return v->GetBool();
    }

    int Integer(const Value& o, const char* key, const std::string& where, int fallback) {
      const Value* v = Member(o, key);
      if (!v) return fallback;
      if (!v->IsInt()) Bad(where, std::string("'") + key + "' is not an integer");
      return v->GetInt();
    }

    const Value& List(const Value& o, const char* key, const std::string& where, bool required) {
      static const Value kEmpty(rapidjson::kArrayType);
      const Value* v = Member(o, key);
      if (!v) {
        if (required) Bad(where, std::string("'") + key + "' is missing");
        return kEmpty;
      }
      if (!v->IsArray()) Bad(where, std::string("'") + key + "' is not a list");
      return *v;
    }

    // A text map {path: text or number}: deck settings or assignments.
    std::vector<std::pair<std::string, std::string>> TextMap(const Value& o, const char* key, const std::string& where) {
      std::vector<std::pair<std::string, std::string>> out;
      const Value* v = Member(o, key);
      if (!v) return out;
      if (!v->IsObject()) Bad(where, std::string("'") + key + "' is not an object {path: value}");
      for (auto it = v->MemberBegin(); it != v->MemberEnd(); ++it) {
        const std::string path(it->name.GetString(), it->name.GetStringLength());
        if (it->value.IsString()) {
          out.emplace_back(path, std::string(it->value.GetString(), it->value.GetStringLength()));
        } else if (it->value.IsNumber()) {
          rapidjson::StringBuffer b;
          rapidjson::Writer<rapidjson::StringBuffer> w(b);
          it->value.Accept(w);
          out.emplace_back(path, std::string(b.GetString(), b.GetSize()));
        } else if (it->value.IsBool()) {
          out.emplace_back(path, it->value.GetBool() ? "1" : "0");
        } else {
          Bad(where + "." + key, "'" + path + "' is not text or a number");
        }
      }
      return out;
    }

    KPIType Metric(const Value& o, const std::string& where) {
      try {
        return KPITypeFromKey(Text(o, "metric", where));
      } catch (const std::invalid_argument& e) {
        Bad(where, e.what());
      }
    }

  }  // namespace

  OptimisationProblem ParseOptimisationProblem(const std::string& json) {
    rapidjson::Document doc;
    doc.Parse(json.c_str(), json.size());
    if (doc.HasParseError() || !doc.IsObject()) throw std::invalid_argument("optimisation problem: not a JSON object");
    OptimisationProblem p;

    const Value& vars = List(doc, "variables", "problem", true);
    for (rapidjson::SizeType i = 0; i < vars.Size(); ++i) {
      const std::string where = "variables[" + std::to_string(i) + "]";
      const Value& v = vars[i];
      if (!v.IsObject()) Bad(where, "not an object");
      OptimizationVariable var;
      var.path = Text(v, "path", where);
      var.lower = Number(v, "lower", where);
      var.upper = Number(v, "upper", where);
      const std::string scale = Text(v, "scale", where, std::string("linear"));
      if (scale != "linear" && scale != "log") Bad(where, "'scale' is 'linear' or 'log', not '" + scale + "'");
      var.log_scale = scale == "log";
      p.variables.push_back(std::move(var));
    }

    const Value& objs = List(doc, "objectives", "problem", true);
    for (rapidjson::SizeType i = 0; i < objs.Size(); ++i) {
      const std::string where = "objectives[" + std::to_string(i) + "]";
      const Value& o = objs[i];
      if (!o.IsObject()) Bad(where, "not an object");
      const std::string dir = Text(o, "direction", where, std::string("max"));
      if (dir != "min" && dir != "max") Bad(where, "'direction' is 'min' or 'max', not '" + dir + "'");
      p.cost.AddObjective(Text(o, "component", where), Metric(o, where), Number(o, "weight", where, 1.0),
                          dir == "min" ? ObjectiveDirection::MINIMIZE : ObjectiveDirection::MAXIMIZE);
    }

    const Value& cons = List(doc, "constraints", "problem", false);
    for (rapidjson::SizeType i = 0; i < cons.Size(); ++i) {
      const std::string where = "constraints[" + std::to_string(i) + "]";
      const Value& c = cons[i];
      if (!c.IsObject()) Bad(where, "not an object");
      const std::string sense = Text(c, "sense", where);
      if (sense != ">=" && sense != "<=") Bad(where, "'sense' is '>=' or '<=', not '" + sense + "'");
      p.cost.AddConstraint(Text(c, "component", where), Metric(c, where), Number(c, "target", where),
                           Number(c, "penalty", where, 1.0),
                           sense == ">=" ? ConstraintSense::GREATER_OR_EQUAL : ConstraintSense::LESS_OR_EQUAL);
    }

    const Value& limits = List(doc, "limits", "problem", false);
    for (rapidjson::SizeType i = 0; i < limits.Size(); ++i) {
      const std::string where = "limits[" + std::to_string(i) + "]";
      const Value& l = limits[i];
      if (!l.IsObject()) Bad(where, "not an object");
      OptimisationLimit kind{};
      try {
        kind = OptimisationLimitFromKey(Text(l, "kind", where));
      } catch (const std::invalid_argument& e) {
        Bad(where, e.what());
      }
      const double target = kind == OptimisationLimit::HEALTHY_CSS ? Number(l, "target", where, 1.0)
                                                                   : Number(l, "target", where);
      p.cost.AddLimit(kind, target, Number(l, "penalty", where, 1.0));
    }

    SimulationOptimizerSettings& st = p.settings;
    if (const Value* o = Member(doc, "options")) {
      const std::string where = "options";
      if (!o->IsObject()) Bad(where, "not an object");
      const std::string method = Text(*o, "method", where, std::string("maxlipo"));
      if (method == "maxlipo") p.method = OptimisationMethod::MAXLIPO;
      else if (method == "pareto") p.method = OptimisationMethod::PARETO;
      else Bad(where, "'method' is 'maxlipo' or 'pareto', not '" + method + "'");
      const int total = Integer(*o, "evaluations", where, st.n_init_samples + st.n_iterations);
      st.n_init_samples = std::max(1, std::min(Integer(*o, "init_samples", where, 5), total));
      st.n_iterations = std::max(0, total - st.n_init_samples);
      if (const Value* seed = Member(*o, "seed")) {
        if (!seed->IsUint64()) Bad(where, "'seed' is not a non-negative integer");
        st.random_seed = seed->GetUint64();
      }
      st.warm_start = Flag(*o, "warm_start", where, st.warm_start);
      st.rerun_cold = Flag(*o, "rerun_cold", where, st.rerun_cold);
      st.rerun_front_cold = Flag(*o, "rerun_front_cold", where, st.rerun_front_cold);
      st.parallel_batches = Flag(*o, "parallel_batches", where, st.parallel_batches);
      st.threads = Integer(*o, "threads", where, st.threads);
      if (st.threads < 1) Bad(where, "'threads' must be at least 1");
      st.require_css = Flag(*o, "require_css", where, st.require_css);
      st.cycles = Integer(*o, "cycles", where, 0);
      const int capacity = Integer(*o, "cache_capacity", where, static_cast<int>(st.cache_capacity));
      if (capacity < 1) Bad(where, "'cache_capacity' must be at least 1");
      st.cache_capacity = static_cast<size_t>(capacity);
      st.settings = TextMap(*o, "settings", where);
      st.assign = TextMap(*o, "assign", where);
      const Value& seeds = List(*o, "seed_points", where, false);
      for (rapidjson::SizeType k = 0; k < seeds.Size(); ++k) {
        const std::string w = where + ".seed_points[" + std::to_string(k) + "]";
        if (!seeds[k].IsArray()) Bad(w, "not a list of numbers");
        std::vector<double> point;
        for (const auto& x : seeds[k].GetArray()) {
          if (!x.IsNumber()) Bad(w, "not a list of numbers");
          point.push_back(x.GetDouble());
        }
        st.seed_points.push_back(std::move(point));
      }
      if (const Value* life = Member(*o, "lifetime")) {
        const std::string w = where + ".lifetime";
        if (!life->IsObject()) Bad(w, "not an object");
        if (Member(*life, "replacement")) {
          const std::string r = Text(*life, "replacement", w);
          if (r == "interval") st.lifetime.replacement_rule = LifetimeReplacementRule::Interval;
          else if (r == "threshold") st.lifetime.replacement_rule = LifetimeReplacementRule::Threshold;
          else if (r == "none") st.lifetime.replacement_rule = LifetimeReplacementRule::None;
          else Bad(w, "'replacement' is 'interval', 'threshold' or 'none', not '" + r + "'");
        }
        if (Member(*life, "integrator")) {
          const std::string r = Text(*life, "integrator", w);
          if (r == "explicit") st.lifetime.integrator = LifetimeIntegrator::Explicit;
          else if (r == "heun") st.lifetime.integrator = LifetimeIntegrator::Heun;
          else Bad(w, "'integrator' is 'explicit' or 'heun', not '" + r + "'");
        }
        if (const Value* f = Member(*life, "fixed_cycles")) {
          if (!f->IsInt64()) Bad(w, "'fixed_cycles' is not an integer");
          st.lifetime.fixed_cycles = f->GetInt64();
        }
        st.lifetime.reuse_lives = Flag(*life, "reuse_lives", w, st.lifetime.reuse_lives);
        st.lifetime.max_epochs = Integer(*life, "max_epochs", w, st.lifetime.max_epochs);
      }
    }
    return p;
  }

  // ---- progress and result as JSON ---------------------------------------------------

  namespace {

    using namespace view_json;

    Value Row(const OptimizationEvaluation& e, const OptimisationRun& run, Allocator& a) {
      Value r(rapidjson::kObjectType);
      SetInt(r, "index", e.index, a);
      Value x(rapidjson::kObjectType);
      const auto& vars = run.Variables();
      for (size_t i = 0; i < vars.size() && i < e.x.size(); ++i) Set(x, vars[i].path, Num(e.x[i]), a);
      Set(r, "x", std::move(x), a);
      Value assigned(rapidjson::kObjectType);
      const auto& assign = run.Settings().assign;
      for (size_t i = 0; i < assign.size() && i < e.assigned.size(); ++i)
        Set(assigned, assign[i].first, Num(e.assigned[i]), a);
      Set(r, "assigned", std::move(assigned), a);
      Set(r, "cost", Num(e.cost), a);
      Set(r, "feasible", e.feasible, a);
      Set(r, "accepted", e.accepted, a);
      Set(r, "status", RunStatusName(e.status), a);
      Set(r, "message", e.message, a);
      Set(r, "warm", e.warm, a);
      Set(r, "distance", Num(e.distance), a);
      Set(r, "note", e.note, a);
      Set(r, "css_reached", e.css_reached, a);
      SetInt(r, "cycles_run", e.cycles_run, a);
      Set(r, "wall_time_s", Num(e.wall_time_s), a);
      // The KPIs, per component in the order of the deck's KPI configuration
      // and then the referenced steps; per KPI in enum order.
      Value kpis(rapidjson::kObjectType);
      std::vector<std::string> names;
      for (const auto& [component, values] : e.kpis) {
        (void)values;
        names.push_back(component);
      }
      std::sort(names.begin(), names.end(), [](const std::string& l, const std::string& r2) {
        return IsStepReference(l) != IsStepReference(r2) ? IsStepReference(r2) : l < r2;
      });
      for (const std::string& component : names) {
        const auto& values = e.kpis.at(component);
        std::vector<KPIType> types;
        for (const auto& [t, v] : values) {
          (void)v;
          types.push_back(t);
        }
        std::sort(types.begin(), types.end());
        Value c(rapidjson::kObjectType);
        for (KPIType t : types) Set(c, KPITypeKey(t), Num(values.at(t)), a);
        Set(kpis, component, std::move(c), a);
      }
      Set(r, "kpis", std::move(kpis), a);
      Value objectives(rapidjson::kArrayType);
      for (double v : e.objectives) objectives.PushBack(Num(v), a);
      Set(r, "objectives", std::move(objectives), a);
      Set(r, "violation", Num(e.violation), a);
      Value limits(rapidjson::kObjectType);
      Set(limits, "fluidisation", Num(e.measures.fluidisation), a);
      Set(limits, "min_pressure", Num(e.measures.min_pressure), a);
      Set(limits, "pressure_drop", Num(e.measures.pressure_drop_per_metre), a);
      Set(limits, "dew_point", Num(e.measures.dew_point), a);
      Set(limits, "water_ppmv", Num(e.measures.water_ppmv), a);
      auto verdict = [&](double v) {
        Value b;
        if (!std::isnan(v)) b.SetBool(v > 0.0);
        return b;
      };
      Set(limits, "healthy", verdict(e.measures.healthy), a);
      Set(limits, "css", verdict(e.measures.css), a);
      Set(r, "limits", std::move(limits), a);
      Set(r, "healthy", verdict(e.measures.healthy), a);
      Value health(rapidjson::kArrayType);
      for (const auto& w : e.health_warnings) {
        Value h(rapidjson::kObjectType);
        Set(h, "code", w.code, a);
        Set(h, "value", Num(w.value), a);
        Set(h, "threshold", Num(w.threshold), a);
        SetInt(h, "cycle", w.cycle, a);
        SetInt(h, "step", w.step, a);
        Set(h, "suspects", StrList(w.suspects, a), a);
        Set(h, "hint", w.hint, a);
        health.PushBack(h, a);
      }
      Set(r, "run_health", std::move(health), a);
      if (e.lifetime) {
        Value life(rapidjson::kObjectType);
        for (const auto& [k, v] : e.lifetime->kpis) Set(life, k, Num(v), a);
        Set(r, "life_kpis", std::move(life), a);
      } else {
        SetNull(r, "life_kpis", a);
      }
      return r;
    }

  }  // namespace

  std::string OptimisationEvaluationJson(const OptimizationEvaluation& evaluation, const OptimisationRun& run) {
    Document doc;
    Allocator& a = doc.GetAllocator();
    return Write(Row(evaluation, run, a), false);
  }

  std::string OptimisationResultJson(const OptimisationRun& run) {
    Document doc;
    Allocator& a = doc.GetAllocator();
    Value out(rapidjson::kObjectType);
    Set(out, "status", RunStatusName(run.Status()), a);
    Set(out, "message", run.Message(), a);
    const bool pareto = run.Method() == OptimisationMethod::PARETO;
    Set(out, "method", kOptimisationMethodList[pareto ? 1 : 0], a);
    Value rows(rapidjson::kArrayType);
    for (const auto& e : run.Evaluations()) rows.PushBack(Row(e, run, a), a);
    if (pareto) {
      const SimulationParetoResult& r = run.FrontResult();
      Set(out, "cancelled", r.cancelled, a);
      Value objectives(rapidjson::kArrayType);
      for (const auto& o : r.objectives)
        objectives.PushBack(Str(std::string(o.direction == ObjectiveDirection::MAXIMIZE ? "max " : "min ") +
                                    o.product_component + "." + KPITypeKey(o.type),
                                a),
                            a);
      Set(out, "objectives", std::move(objectives), a);
      Value front(rapidjson::kArrayType);
      for (int i : r.front) front.PushBack(i, a);
      Set(out, "front", std::move(front), a);
      Set(out, "rerun_cold", r.rerun_cold, a);
      Value cold(rapidjson::kArrayType);
      for (const auto& e : r.cold) cold.PushBack(Row(e, run, a), a);
      Set(out, "cold", std::move(cold), a);
    } else {
      const SimulationOptimizationResult& r = run.Result();
      Set(out, "cancelled", r.cancelled, a);
      Value x(rapidjson::kObjectType);
      const auto& vars = run.Variables();
      for (size_t i = 0; i < vars.size() && i < r.x.size(); ++i) Set(x, vars[i].path, Num(r.x[i]), a);
      Set(out, "x", std::move(x), a);
      Set(out, "cost", Num(r.best_index >= 0 ? r.cost : kNaN), a);
      Set(out, "search_cost", Num(r.best_index >= 0 ? r.search_cost : kNaN), a);
      SetInt(out, "best_index", r.best_index, a);
      Set(out, "rerun_cold", r.rerun_cold, a);
      if (r.rerun_cold) Set(out, "cold", Row(r.cold, run, a), a);
      else SetNull(out, "cold", a);
    }
    Set(out, "evaluations", std::move(rows), a);
    return Write(out, false);
  }

}  // namespace adsim
