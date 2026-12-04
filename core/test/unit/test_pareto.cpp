// test_pareto.cpp
//
// ParetoSearch (adsim/solver/pareto.h) on functions whose front is known:
//
//  * Schaffer's problem f = (x^2, (x - 2)^2): the front is x in [0, 2]; the
//    search must put most of its non-dominated points there and cover the
//    front's hypervolume;
//  * ZDT2 (two variables): a non-convex front f2 = 1 - f1^2 at x2 = 0, whose
//    interior a weighted sum of the objectives cannot reach;
//  * a constraint (x >= 1): no infeasible point is on the front;
//  * seed points are evaluated first; the search is deterministic;
//  * Dominates, NonDominated and Hypervolume2D.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/solver/pareto.h"

namespace adsim {

namespace {

ParetoPoint Schaffer(const std::vector<double>& x) {
  ParetoPoint p;
  p.f = {x[0] * x[0], (x[0] - 2.0) * (x[0] - 2.0)};
  p.ok = true;
  return p;
}

ParetoPoint ZDT2(const std::vector<double>& x) {
  const double g = 1.0 + 9.0 * x[1];
  ParetoPoint p;
  p.f = {x[0], g * (1.0 - (x[0] / g) * (x[0] / g))};
  p.ok = true;
  return p;
}

std::vector<std::vector<double>> Objectives(const std::vector<ParetoPoint>& points, const std::vector<size_t>& idx) {
  std::vector<std::vector<double>> out;
  for (size_t i : idx) out.push_back(points[i].f);
  return out;
}

}  // namespace

TEST(Pareto, DominanceFrontAndHypervolume) {
  EXPECT_TRUE(Dominates({1, 1}, {1, 2}));
  EXPECT_FALSE(Dominates({1, 2}, {1, 2}));
  EXPECT_FALSE(Dominates({0, 3}, {1, 2}));

  std::vector<ParetoPoint> pts(5);
  pts[0].f = {1, 3};
  pts[1].f = {2, 2};
  pts[2].f = {3, 3};  // dominated by 1
  pts[3].f = {0.5, 4};
  pts[3].violation = 0.1;  // infeasible
  pts[4].f = {2, 2};       // a repeat of 1
  for (auto& p : pts) p.ok = true;
  EXPECT_EQ(NonDominated(pts), (std::vector<size_t>{0, 1}));

  // Two boxes: [1,4]x[3,4] and [2,4]x[2,3].
  EXPECT_DOUBLE_EQ(Hypervolume2D({{1, 3}, {2, 2}, {5, 0}}, {4, 4}), 3.0 + 2.0);
  EXPECT_DOUBLE_EQ(Hypervolume2D({}, {4, 4}), 0.0);
}

TEST(Pareto, FindsTheConvexFrontOfSchaffersProblem) {
  ParetoSearchSettings s;
  s.evaluations = 25;
  s.n_init_samples = 5;
  ParetoSearch search({-5.0}, {5.0}, Schaffer, s);
  const std::vector<ParetoPoint> points = search.Run();
  ASSERT_EQ(points.size(), 25u);
  const std::vector<size_t> front = NonDominated(points);
  int on_front = 0;
  for (size_t i : front)
    if (points[i].x[0] >= -0.05 && points[i].x[0] <= 2.05) ++on_front;
  EXPECT_GE(on_front, 8) << front.size() << " non-dominated points";
  // The exact front's hypervolume to (4, 4): f2 = (sqrt(f1) - 2)^2, f1 in [0, 4].
  double exact = 0.0;
  const int n = 4000;
  for (int i = 0; i < n; ++i) {
    const double f1 = 4.0 * (i + 0.5) / n;
    exact += 4.0 / n * (4.0 - std::pow(std::sqrt(f1) - 2.0, 2));
  }
  const double found = Hypervolume2D(Objectives(points, front), {4.0, 4.0});
  EXPECT_GT(found, 0.9 * exact) << found << " of " << exact;

  // Deterministic.
  ParetoSearch again({-5.0}, {5.0}, Schaffer, s);
  const std::vector<ParetoPoint> repeat = again.Run();
  for (size_t i = 0; i < points.size(); ++i) EXPECT_EQ(points[i].x, repeat[i].x);
}

TEST(Pareto, ReachesTheInteriorOfANonConvexFront) {
  ParetoSearchSettings s;
  s.evaluations = 40;
  s.n_init_samples = 8;
  ParetoSearch search({0.0, 0.0}, {1.0, 1.0}, ZDT2, s);
  const std::vector<ParetoPoint> points = search.Run();
  const std::vector<size_t> front = NonDominated(points);
  // Points near the true front, inside its non-convex part: a weighted sum
  // of the objectives only ever finds the two ends (f1 = 0 or 1).
  int interior = 0;
  for (size_t i : front) {
    const double f1 = points[i].f[0], f2 = points[i].f[1];
    if (f1 > 0.15 && f1 < 0.85 && f2 < 1.0 - f1 * f1 + 0.1) ++interior;
  }
  EXPECT_GE(interior, 6) << front.size() << " non-dominated points";  // 10 when written
}

TEST(Pareto, ConstraintsAndSeedPoints) {
  // f = (x, (x - 2)^2) with x >= 1: the feasible front is x in [1, 2].
  auto f = [](const std::vector<double>& x) {
    ParetoPoint p;
    p.f = {x[0], (x[0] - 2.0) * (x[0] - 2.0)};
    p.violation = std::max(0.0, 1.0 - x[0]);
    p.ok = true;
    return p;
  };
  ParetoSearchSettings s;
  s.evaluations = 20;
  s.n_init_samples = 4;
  ParetoSearch search({-3.0}, {3.0}, f, s);
  search.AddSeedPoint({1.5});
  search.AddSeedPoint({-2.0});
  EXPECT_THROW(search.AddSeedPoint({4.0}), std::invalid_argument);
  EXPECT_THROW(search.AddSeedPoint({0.0, 1.0}), std::invalid_argument);
  const std::vector<ParetoPoint> points = search.Run();
  ASSERT_EQ(points.size(), 20u);
  EXPECT_EQ(points[0].x, std::vector<double>{1.5});
  EXPECT_EQ(points[1].x, std::vector<double>{-2.0});
  const std::vector<size_t> front = NonDominated(points);
  // Only feasible points are on the front; most lie on the true front x in
  // [1, 2] (a point just above 2 is non-dominated until one just below it is
  // evaluated).
  int on_true_front = 0;
  for (size_t i : front) {
    EXPECT_GE(points[i].x[0], 1.0);
    if (points[i].x[0] <= 2.0) ++on_true_front;
  }
  EXPECT_GE(on_true_front, 3) << front.size() << " non-dominated points";

  // A failed evaluation is never on the front; stop() ends the search.
  int calls = 0;
  auto failing = [&](const std::vector<double>& x) {
    ParetoPoint p = Schaffer(x);
    p.ok = ++calls % 3 != 0;
    return p;
  };
  ParetoSearch flaky({-5.0}, {5.0}, failing, s);
  const std::vector<ParetoPoint> got = flaky.Run([&] { return calls >= 12; });
  EXPECT_EQ(got.size(), 12u);
  for (size_t i : NonDominated(got)) EXPECT_TRUE(got[i].ok);
}

}  // namespace adsim
