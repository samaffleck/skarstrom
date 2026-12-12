/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The optimisation of a deck as a run in cooperative chunks.
//
// OptimisationRun is the one implementation of the deck optimiser:
// OptimizeSimulation and OptimizeSimulationFront (optimisation.h) are
// Start, Advance until the end, Result. A host that must yield between
// chunks (a browser worker) calls Advance itself, as with Simulation::Start /
// Advance / Stop and the lifetime driver (lifetime.h):
//
//   OptimisationRun run(deck_json, problem);       // or variables, cost, settings
//   if (!run.Start()) ... run.Message() ...         // the set-up checks failed
//   size_t shown = 0;
//   while (run.Advance(100) == RunStatus::Running) {
//     for (; shown < run.Evaluations().size(); ++shown) show(run.Evaluations()[shown]);
//   }
//   const SimulationOptimizationResult& r = run.Result();   // or FrontResult()
//
// Each candidate is one chunked Simulation run (or a chunked lifetime run with
// lifetime objectives), so a chunk ends within about max_time_ms whatever
// the candidate. The search itself is ask/tell (GlobalSearch for one
// objective, ParetoSearch for a front), so the candidates, their warm starts
// and the result are those of the blocking calls, evaluation for evaluation.
//
// The problem can be given as JSON (ParseOptimisationProblem; its fields are
// in OptimisationProblemManifest, manifests.h), and the progress and the
// result written as JSON (OptimisationEvaluationJson, OptimisationResultJson),
// so every front end runs the same objectives, constraints, operating limits
// and warm starts.

#include <memory>
#include <string>
#include <vector>

#include "adsim/simulation.h"
#include "adsim/solver/optimisation.h"

namespace adsim {

  enum class OptimisationMethod {
    MAXLIPO,  // one scalar cost: GlobalSearch (OptimizeSimulation)
    PARETO    // the non-dominated set of two or more objectives (OptimizeSimulationFront)
  };

  inline constexpr std::string_view kOptimisationMethodList[] = {"maxlipo", "pareto"};

  // An optimisation problem: what OptimizeSimulation / OptimizeSimulationFront
  // take, and the method.
  struct OptimisationProblem {
    std::vector<OptimizationVariable> variables;
    OptimizationCostFunction cost;  // objectives, constraints and operating limits
    SimulationOptimizerSettings settings;
    OptimisationMethod method = OptimisationMethod::MAXLIPO;
  };

  // Reads a problem from JSON:
  //
  //   {
  //     "variables":   [{"path": "step[Feed].time", "lower": 60, "upper": 150, "scale": "linear"}],
  //     "objectives":  [{"component": "CarbonDioxide", "metric": "recovery", "direction": "max", "weight": 1}],
  //     "constraints": [{"component": "CarbonDioxide", "metric": "purity", "sense": ">=", "target": 0.9,
  //                      "penalty": 10}],
  //     "limits":      [{"kind": "fluidisation", "target": 1, "penalty": 10}],
  //     "options":     {"method": "maxlipo", "evaluations": 35, "init_samples": 5, "seed": 1,
  //                     "warm_start": true, "rerun_cold": true, ...}
  //   }
  //
  // A metric is a KPI key (KPITypeFromKey: "purity", "cost_per_kg_life",
  // "life:cost_per_kg_life", "end_pressure_bottom" for a step "step[...]").
  // Every field, its default and its unit are in OptimisationProblemManifest
  // (manifests.h). Throws std::invalid_argument naming the field. The deck is
  // not read: CheckOptimization (or OptimisationRun::Start) checks the
  // problem against it.
  OptimisationProblem ParseOptimisationProblem(const std::string& json);

  class OptimisationRun {
  public:
    OptimisationRun(std::string deck_json, std::vector<OptimizationVariable> variables, OptimizationCostFunction cost,
                    SimulationOptimizerSettings settings, OptimisationMethod method = OptimisationMethod::MAXLIPO);
    OptimisationRun(std::string deck_json, OptimisationProblem problem);
    ~OptimisationRun();
    OptimisationRun(const OptimisationRun&) = delete;
    OptimisationRun& operator=(const OptimisationRun&) = delete;

    // Checks the set-up (CheckOptimization; PARETO also needs two or more
    // objectives). False, with the reason in Message() and a Failed status,
    // when it does not pass.
    bool Start();
    // Evaluates candidates for up to about max_time_ms of wall clock (at
    // least one chunk of the current candidate), then returns the status:
    // Running until the search and the cold confirmation are done, then
    // Completed (or Cancelled after Stop or settings.cancel). The settings'
    // on_evaluation is called after every evaluation and cold re-run.
    // With settings.parallel_batches, a batch runs on worker threads while
    // Advance waits for it (up to max_time_ms, then it returns Running); its
    // evaluations are recorded, and on_evaluation called, on the calling
    // thread when the whole batch has ended, in evaluation order.
    RunStatus Advance(int max_time_ms);
    // Stops the run: the candidate in progress (every begun candidate of a
    // batch) ends as Cancelled, the candidates of a batch not yet begun are
    // dropped, and the result holds the evaluations so far (no cold
    // confirmation). Destroying a run stops its batch's threads too.
    void Stop();
    bool IsRunning() const;
    RunStatus Status() const;
    const std::string& Message() const;
    // Finished evaluations (and cold re-runs) over the budget plus the cold
    // confirmation runs, in percent.
    double ProgressPercent() const;
    // The search's evaluation budget (n_init_samples + n_iterations).
    int Budget() const;
    OptimisationMethod Method() const;
    const std::vector<OptimizationVariable>& Variables() const;
    const OptimizationCostFunction& Cost() const;
    const SimulationOptimizerSettings& Settings() const;

    // The evaluations so far, in order (index 0, 1, ...).
    const std::vector<OptimizationEvaluation>& Evaluations() const;
    // MAXLIPO: the result (complete once the run has ended).
    const SimulationOptimizationResult& Result() const;
    // PARETO: the result (complete once the run has ended).
    const SimulationParetoResult& FrontResult() const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

  // One evaluation as a JSON object (a progress row): index, x (the values by
  // variable path), assigned, cost, feasible, accepted, status, message,
  // warm, distance, note, css_reached, cycles_run, wall_time_s, kpis
  // ({component: {key: value}}), objectives, violation, limits (the
  // measures: fluidisation, min_pressure, pressure_drop, healthy, css),
  // healthy, run_health ([{code, value, threshold, cycle, step, suspects,
  // hint}]) and life_kpis (a lifetime run's LifetimeResult::kpis, or null).
  // Undefined numbers are null.
  std::string OptimisationEvaluationJson(const OptimizationEvaluation& evaluation, const OptimisationRun& run);

  // The result of an ended run as JSON: status, message, method, cancelled,
  // evaluations (the rows), and for MAXLIPO x, cost, search_cost,
  // best_index, rerun_cold and cold (a row or null); for PARETO front (the
  // evaluation indices of the non-dominated set, ordered by the first
  // objective), objectives (labels "<direction> <component>.<key>") and cold
  // (the front's cold re-runs).
  std::string OptimisationResultJson(const OptimisationRun& run);

}  // namespace adsim
