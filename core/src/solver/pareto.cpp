/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/pareto.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>
#include <string>

#include <dlib/global_optimization.h>

namespace adsim {

  namespace {

    // A uniform number in [0, 1) from the generator's raw output, so the
    // sequence is the same with every standard library.
    double Uniform(std::mt19937_64& rng) { return static_cast<double>(rng() >> 11) * 0x1.0p-53; }

  }  // namespace

  bool Dominates(const std::vector<double>& a, const std::vector<double>& b) {
    bool better = false;
    for (size_t k = 0; k < a.size(); ++k) {
      if (a[k] > b[k]) return false;
      if (a[k] < b[k]) better = true;
    }
    return better;
  }

  std::vector<size_t> NonDominated(const std::vector<ParetoPoint>& points) {
    std::vector<size_t> out;
    for (size_t i = 0; i < points.size(); ++i) {
      if (!points[i].Feasible()) continue;
      bool keep = true;
      for (size_t j = 0; j < points.size() && keep; ++j) {
        if (j == i || !points[j].Feasible()) continue;
        if (Dominates(points[j].f, points[i].f)) keep = false;
        if (j < i && points[j].f == points[i].f) keep = false;
      }
      if (keep) out.push_back(i);
    }
    return out;
  }

  double Hypervolume2D(std::vector<std::vector<double>> front, const std::vector<double>& reference) {
    front.erase(std::remove_if(front.begin(), front.end(),
                               [&](const std::vector<double>& p) {
                                 return !(p[0] < reference[0] && p[1] < reference[1]);
                               }),
                front.end());
    std::sort(front.begin(), front.end());
    double volume = 0.0;
    double ceiling = reference[1];
    for (const auto& p : front) {
      if (p[1] >= ceiling) continue;  // dominated by an earlier point
      volume += (reference[0] - p[0]) * (ceiling - p[1]);
      ceiling = p[1];
    }
    return volume;
  }

  ParetoSearch::ParetoSearch(std::vector<double> lower, std::vector<double> upper,
                             std::function<ParetoPoint(const std::vector<double>&)> evaluate,
                             ParetoSearchSettings settings)
      : lower_(std::move(lower)), upper_(std::move(upper)), evaluate_(std::move(evaluate)), settings_(settings) {
    if (lower_.size() != upper_.size() || lower_.empty())
      throw std::invalid_argument("ParetoSearch: lower and upper bounds differ in size or are empty");
    for (size_t i = 0; i < lower_.size(); ++i)
      if (!std::isfinite(lower_[i]) || !std::isfinite(upper_[i]) || !(lower_[i] < upper_[i]))
        throw std::invalid_argument("ParetoSearch: bounds must be finite with lower < upper");
  }

  void ParetoSearch::AddSeedPoint(std::vector<double> x) {
    if (x.size() != lower_.size())
      throw std::invalid_argument("ParetoSearch: a seed point has " + std::to_string(x.size()) +
                                  " values, the box has " + std::to_string(lower_.size()));
    for (size_t i = 0; i < x.size(); ++i)
      if (!(x[i] >= lower_[i] && x[i] <= upper_[i]))
        throw std::invalid_argument("ParetoSearch: a seed point is outside the bounds");
    seeds_.push_back(std::move(x));
    design_ready_ = false;
  }

  std::vector<ParetoPoint> ParetoSearch::Run(const std::function<bool()>& stop) {
    std::vector<ParetoPoint> done;
    std::vector<double> x;
    while (Next(done, x)) {
      if (stop && stop()) break;
      ParetoPoint p = evaluate_(x);
      p.x = x;
      done.push_back(std::move(p));
    }
    return done;
  }

  const std::vector<std::vector<double>>& ParetoSearch::StartDesign() {
    if (design_ready_) return design_;
    design_ready_ = true;
    design_.clear();
    // A Latin hypercube over the box.
    const int budget = std::max(0, settings_.evaluations);
    std::mt19937_64 rng(settings_.random_seed);
    const size_t dims = lower_.size();
    const int n = std::max(0, std::min(settings_.n_init_samples, budget - static_cast<int>(seeds_.size())));
    std::vector<std::vector<size_t>> strata(dims);
    for (size_t d = 0; d < dims; ++d) {
      strata[d].resize(static_cast<size_t>(n));
      for (int i = 0; i < n; ++i) strata[d][static_cast<size_t>(i)] = static_cast<size_t>(i);
      for (int i = n - 1; i > 0; --i)
        std::swap(strata[d][static_cast<size_t>(i)], strata[d][rng() % static_cast<std::uint64_t>(i + 1)]);
    }
    for (int i = 0; i < n; ++i) {
      std::vector<double> x(dims);
      for (size_t d = 0; d < dims; ++d) {
        const double u = (static_cast<double>(strata[d][static_cast<size_t>(i)]) + Uniform(rng)) / n;
        x[d] = lower_[d] + u * (upper_[d] - lower_[d]);
      }
      design_.push_back(std::move(x));
    }
    return design_;
  }

  bool ParetoSearch::Next(const std::vector<ParetoPoint>& done, std::vector<double>& x) {
    const int budget = std::max(0, settings_.evaluations);
    if (static_cast<int>(done.size()) >= budget) return false;
    size_t k = done.size();
    if (k < seeds_.size()) {
      x = seeds_[k];
      return true;
    }
    k -= seeds_.size();
    const auto& design = StartDesign();
    if (k < design.size()) {
      x = design[k];
      return true;
    }
    x = NextPoint(done, static_cast<int>(k - design.size()));
    return true;
  }

  std::vector<double> ParetoSearch::NextPoint(const std::vector<ParetoPoint>& done, int iteration) {
    const size_t dims = lower_.size();
    size_t m = 0;
    for (const auto& p : done)
      if (p.ok) m = std::max(m, p.f.size());

    // This iteration's weights, uniform on the simplex.
    std::mt19937_64 rng(settings_.random_seed * 0x9E3779B97F4A7C15ULL + static_cast<std::uint64_t>(iteration) + 1);
    std::vector<double> w(m);
    double total = 0.0;
    for (auto& v : w) {
      v = -std::log(1.0 - Uniform(rng));
      total += v;
    }
    for (auto& v : w) v = total > 0.0 ? v / total : 1.0 / static_cast<double>(m);

    // Each objective is normalised from the ideal point to the nadir of the
    // current front (the non-dominated feasible points; Knowles normalises by
    // the range of all points), so the scores
    // resolve the front even when dominated points span a much larger
    // range; points beyond the nadir score above 1. Where the front does not
    // span an objective (one point), the range over every successful point
    // is used.
    std::vector<double> lo(m, std::numeric_limits<double>::infinity());
    std::vector<double> hi(m, -std::numeric_limits<double>::infinity());
    std::vector<double> all_hi(m, -std::numeric_limits<double>::infinity());
    double max_violation = 0.0;
    for (const auto& p : done) {
      if (!p.ok) continue;
      for (size_t k = 0; k < m; ++k) {
        lo[k] = std::min(lo[k], p.f[k]);
        all_hi[k] = std::max(all_hi[k], p.f[k]);
      }
      max_violation = std::max(max_violation, p.violation);
    }
    const std::vector<size_t> front = NonDominated(done);
    if (!front.empty()) {  // the ideal point of the feasible points
      std::fill(lo.begin(), lo.end(), std::numeric_limits<double>::infinity());
      for (const auto& p : done)
        if (p.Feasible())
          for (size_t k = 0; k < m; ++k) lo[k] = std::min(lo[k], p.f[k]);
    }
    for (size_t i : front)
      for (size_t k = 0; k < m; ++k) hi[k] = std::max(hi[k], done[i].f[k]);
    for (size_t k = 0; k < m; ++k)
      if (!(hi[k] > lo[k])) hi[k] = all_hi[k];

    const double rho = settings_.rho;
    std::vector<dlib::function_evaluation> evals;
    for (const auto& p : done) {
      double g = 4.0 + rho;  // a failed evaluation: the worst score
      if (p.ok && p.violation > 0.0) {
        g = 2.0 + rho + (max_violation > 0.0 ? p.violation / max_violation : 0.0);
      } else if (p.ok) {
        double worst = 0.0, sum = 0.0;
        for (size_t k = 0; k < m; ++k) {
          const double range = hi[k] - lo[k];
          const double fk = range > 0.0 ? (p.f[k] - lo[k]) / range : 0.0;
          worst = std::max(worst, w[k] * fk);
          sum += w[k] * fk;
        }
        g = worst + rho * sum;
      }
      dlib::matrix<double, 0, 1> x(static_cast<long>(dims));
      for (size_t d = 0; d < dims; ++d) x(static_cast<long>(d)) = p.x[d];
      evals.emplace_back(x, -g);  // dlib maximises
    }

    dlib::matrix<double, 0, 1> lower(static_cast<long>(dims)), upper(static_cast<long>(dims));
    for (size_t d = 0; d < dims; ++d) {
      lower(static_cast<long>(d)) = lower_[d];
      upper(static_cast<long>(d)) = upper_[d];
    }
    dlib::global_function_search search({dlib::function_spec(lower, upper)}, {evals});
    search.set_seed(static_cast<time_t>(settings_.random_seed + static_cast<std::uint64_t>(iteration)));
    // A fresh search starts with a trust-region step on the best score. To
    // alternate as one long search does, every second iteration keeps that
    // request open and takes the next one, a MaxLIPO upper-bound step.
    dlib::function_evaluation_request first = search.get_next_x();
    dlib::matrix<double, 0, 1> next = first.x();
    if (iteration % 2 == 1) {
      dlib::function_evaluation_request second = search.get_next_x();
      next = second.x();
    }
    std::vector<double> x(dims);
    for (size_t d = 0; d < dims; ++d)
      x[d] = std::min(upper_[d], std::max(lower_[d], next(static_cast<long>(d))));
    return x;
  }

}  // namespace adsim
