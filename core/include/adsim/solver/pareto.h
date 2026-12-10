/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Multi-objective search for expensive black-box functions (ParEGO-style).
//
// Each objective evaluation costs one simulation to cyclic steady state, so
// the method must find a front with tens of evaluations, not thousands. It
// reuses the single-objective search of GlobalOptimizer (dlib's MaxLIPO with a
// trust region, adsim/solver/optimisation.h) on a different scalarisation
// each iteration:
//
//   1. the seed points are evaluated, then a Latin hypercube over the box;
//   2. each iteration draws a weight vector w uniformly from the simplex,
//      normalises every objective from the ideal point to the nadir of the
//      current front (so the scores resolve the front even where dominated
//      points span a much wider range), and
//      scores each evaluated point by the augmented Chebyshev function
//          g = max_k w_k f_k + rho * sum_k w_k f_k        (rho = 0.05),
//      which reaches non-convex parts of a front that a weighted sum cannot;
//   3. dlib's search is given every evaluated point with its score and
//      proposes the next point (alternately a trust-region step on the best
//      score and a MaxLIPO upper-bound step); that point is evaluated.
//
// Constraints use a feasibility rule: an infeasible point scores worse than
// every feasible one, and among infeasible points the smaller violation is
// better. A failed evaluation scores worst of all. Knowles (2006), ParEGO: a
// hybrid algorithm with on-line landscape approximation for expensive
// multiobjective optimization problems, IEEE TEC 10(1), 50-66.
//
// Deterministic for a given function, box, settings and random seed.

#include <cstdint>
#include <functional>
#include <limits>
#include <vector>

namespace adsim {

  // One evaluated point of a ParetoSearch.
  struct ParetoPoint {
    std::vector<double> x;        // in the search box
    std::vector<double> f;        // the objectives, all minimised
    double violation = 0.0;       // summed constraint violation (>= 0; 0: feasible)
    bool ok = false;              // the evaluation succeeded and every f is finite
    bool Feasible() const { return ok && violation <= 0.0; }
  };

  struct ParetoSearchSettings {
    // Points of the space-filling start (after the seed points).
    int n_init_samples = 5;
    // Total evaluations, seed points included.
    int evaluations = 35;
    std::uint64_t random_seed = 1;
    double rho = 0.05;  // the augmentation of the Chebyshev scalarisation
  };

  // True when a dominates b (every objective <= and one <); minimised objectives.
  bool Dominates(const std::vector<double>& a, const std::vector<double>& b);

  // The indices of the feasible points that no other feasible point
  // dominates, in the order of `points`; of points with equal objectives only
  // the first is kept.
  std::vector<size_t> NonDominated(const std::vector<ParetoPoint>& points);

  // The hypervolume that a set of two-objective points dominates up to the
  // reference point (minimised objectives; points not below the reference in
  // both objectives add nothing).
  double Hypervolume2D(std::vector<std::vector<double>> front, const std::vector<double>& reference);

  class ParetoSearch {
  public:
    // evaluate(x) fills f, violation and ok of a ParetoPoint (x is set by
    // the search). Throws std::invalid_argument for bounds that differ in
    // size or are not finite with lower < upper, or a seed point outside them.
    ParetoSearch(std::vector<double> lower, std::vector<double> upper,
                 std::function<ParetoPoint(const std::vector<double>&)> evaluate = {},
                 ParetoSearchSettings settings = {});

    // A point evaluated before the search (in the order given).
    void AddSeedPoint(std::vector<double> x);

    // Runs the whole budget; returns every evaluation in order. stop() (when
    // given) is asked before each evaluation; true ends the search early.
    std::vector<ParetoPoint> Run(const std::function<bool()>& stop = {});

    // Ask/tell, for a caller that evaluates each point itself: the next point
    // to evaluate after `done` (every evaluation so far, in order, each with
    // its x), or false when the budget is spent. Run is this in a loop, so
    // the same evaluations give the same points. `evaluate` is not called.
    bool Next(const std::vector<ParetoPoint>& done, std::vector<double>& x);

  private:
    std::vector<double> NextPoint(const std::vector<ParetoPoint>& done, int iteration);
    // The Latin hypercube of the space-filling start (after the seed points).
    const std::vector<std::vector<double>>& StartDesign();

    std::vector<double> lower_, upper_;
    std::function<ParetoPoint(const std::vector<double>&)> evaluate_;
    ParetoSearchSettings settings_;
    std::vector<std::vector<double>> seeds_;
    std::vector<std::vector<double>> design_;
    bool design_ready_ = false;
  };

}  // namespace adsim
