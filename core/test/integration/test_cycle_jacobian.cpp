/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The assembled cycle Jacobian (adsim/solver/cycle_jacobian.h) and the Newton
// method on the cyclic steady state that uses it (NewtonJacobian::Assembled),
// a prototype. All in the fast tier, on Haghpanah 2013 Sec. 6.1 with 10 cells:
// a four-step VSA cycle, so the sensitivities cross four step switches with
// flow reversals, which IDAS's own cannot (test_cycle_sensitivity.cpp).

#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"
#include "adsim/solver/cycle_jacobian.h"
#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/newton_krylov.h"

namespace adsim {

  namespace {

    using Vec = std::vector<double>;

    constexpr const char* kDeck = "../examples/decks/Haghpanah2013_Sec61.json";
    constexpr int kCells = 10;

    double Rms(const Vec& v) {
      double s = 0.0;
      for (double x : v) s += x * x;
      return v.empty() ? 0.0 : std::sqrt(s / static_cast<double>(v.size()));
    }

    Simulation CoarseSec61() {
      Simulation sim = Simulation::FromFile(kDeck);
      for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = kCells;
      return sim;
    }

  }  // namespace

  // The direct solver on a map whose steady state is known: a strongly coupled
  // slow linear part (multipliers up to 0.99) plus a mild nonlinearity.
  TEST(CycleJacobian, DirectNewtonFindsAKnownFixedPoint) {
    const int n = 6;
    Vec exact(n);
    for (int i = 0; i < n; ++i) exact[i] = 0.5 + 0.1 * i;
    int with_jacobian = 0;
    const auto map = [&](const Vec& x, Vec& g, Eigen::MatrixXd* j) {
      g.assign(n, 0.0);
      if (j) {
        ++with_jacobian;
        *j = Eigen::MatrixXd::Zero(n, n);
      }
      for (int i = 0; i < n; ++i) {
        const double mu = 0.99 - 0.15 * i, d = x[i] - exact[i];
        g[i] = exact[i] + mu * d - 0.2 * d * d;
        if (j) (*j)(i, i) = mu - 0.4 * d;
        if (i > 0) {
          g[i] += 0.3 * (x[i - 1] - exact[i - 1]);
          if (j) (*j)(i, i - 1) = 0.3;
        }
      }
      return true;
    };
    FixedPointNewtonOptions options;
    options.tolerance = 1e-10;
    options.max_newton_iterations = 30;
    Vec x0(n);
    for (int i = 0; i < n; ++i) x0[i] = 1.05 * exact[i];
    const FixedPointNewtonResult r = SolveFixedPointNewtonDirect(map, x0, Vec(n, 1.0), Rms, {}, options);
    ASSERT_TRUE(r.converged) << r.outcome;
    // An error e leaves a residual of at least about (1 - 0.99) e.
    for (int i = 0; i < n; ++i) EXPECT_NEAR(r.x[i], exact[i], 1e-7);
    EXPECT_EQ(r.jacobian_evaluations, with_jacobian);
    EXPECT_LT(r.jacobian_evaluations, r.map_evaluations);  // a Jacobian serves several steps
    EXPECT_NEAR(r.dominant_multiplier, 0.99, 0.05);
  }

  // J v against a centred difference of the cycle, across the step switches.
  // The direction is a uniform relative change of the state: smooth, so the
  // difference itself is reliable.
  TEST(CycleJacobian, MatchesCentredDifferenceAcrossStepSwitches) {
    UserData data;
    LoadFromJson(data, kDeck);
    for (auto& layer : data.bed.layers_.layers_) layer.domain_.n_cells = kCells;
    CycleJacobianOptions options;
    options.reltol = 1e-8;
    std::string error;
    const std::unique_ptr<CycleJacobian> cycle = CycleJacobian::Create(data, options, error);
    ASSERT_NE(cycle, nullptr) << error;
    Vec x = cycle->Current(), g;
    for (int c = 0; c < 3; ++c) {
      ASSERT_TRUE(cycle->Evaluate(x, g, nullptr, error)) << error;
      x = g;
    }
    Eigen::MatrixXd j;
    Vec g_with;
    ASSERT_TRUE(cycle->Evaluate(x, g_with, &j, error)) << error;
    ASSERT_TRUE(cycle->Evaluate(x, g, nullptr, error)) << error;
    const size_t n = x.size();
    ASSERT_EQ(static_cast<size_t>(j.rows()), n);
    // Carrying the sensitivities leaves the cycle as it is.
    for (size_t i = 0; i < n; ++i) EXPECT_NEAR(g_with[i], g[i], 1e-5 * (std::abs(g[i]) + 1e-3));

    const double h = 1e-4;
    Vec v(n), up = x, down = x, g_up, g_down;
    for (size_t i = 0; i < n; ++i) {
      v[i] = std::abs(x[i]) + 1e-3;
      up[i] += h * v[i];
      down[i] -= h * v[i];
    }
    ASSERT_TRUE(cycle->Evaluate(up, g_up, nullptr, error)) << error;
    ASSERT_TRUE(cycle->Evaluate(down, g_down, nullptr, error)) << error;
    const Eigen::VectorXd jv = j * Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(n));
    Vec difference(n), reference(n);
    for (size_t i = 0; i < n; ++i) {
      const double scale = std::abs(x[i]) + 1e-3;
      reference[i] = (g_up[i] - g_down[i]) / (2.0 * h) / scale;
      difference[i] = jv[static_cast<Eigen::Index>(i)] / scale - reference[i];
    }
    const double relative = Rms(difference) / Rms(reference);
    RecordProperty("relative_error", std::to_string(relative));
    EXPECT_LT(relative, 1e-2);
  }

  TEST(CycleJacobian, RefusesConnectedDecks) {
    UserData data;
    LoadFromJson(data, "../examples/decks/FiveStepProductPurge.json");
    std::string error;
    EXPECT_EQ(CycleJacobian::Create(data, {}, error), nullptr);
    EXPECT_NE(error.find("connected streams"), std::string::npos) << error;
  }

  // The run stops after few cycles, at a state that plain cycles then keep:
  // the fixed point of the engine's own cycle, whatever the Jacobian's error.
  TEST(CycleJacobian, NewtonRunEndsAtTheCyclicSteadyState) {
    Simulation sim = CoarseSec61();
    auto& acceleration = sim.Data().settings.acc_css;
    acceleration.method_ = AccelerationMethod::NEWTON_KRYLOV;
    acceleration.newton_jacobian_ = NewtonJacobian::Assembled;
    const RunResult result = sim.Run({.cycles = 200});
    ASSERT_EQ(result.status, RunStatus::ReachedCSS) << result.message;
    EXPECT_LT(result.cycles_run, 30);  // a plain run needs several hundred
    int jacobians = 0;
    for (const auto& [cycle, record] : sim.NewtonKrylovRecords()) {
      jacobians += record.jacobians;
      EXPECT_TRUE(record.krylov_vectors.empty());
    }
    EXPECT_GT(jacobians, 0);

    Simulation plain = CoarseSec61();
    plain.Data().settings.css.method_ = CSSMethod::NONE;
    plain.Data().settings.acc_css.method_ = AccelerationMethod::NONE;
    plain.SetInitialState(sim.FinalState());
    ASSERT_TRUE(plain.Run({.cycles = 25}).Ok());
    const auto last = [](Simulation& s) {
      KPIRecord best;
      best.cycle = -1;
      for (const auto& k : s.KPIs())
        if (k.valid && k.cycle > best.cycle) best = k;
      return best;
    };
    const KPIRecord a = last(sim), b = last(plain);
    ASSERT_GE(a.cycle, 0);
    ASSERT_GE(b.cycle, 0);
    EXPECT_NEAR(a.purity, b.purity, 2e-4);
    EXPECT_NEAR(a.recovery, b.recovery, 2e-4);
  }

  // A deck outside the scope of cycle_jacobian.h still runs, on finite
  // differences.
  TEST(CycleJacobian, NewtonFallsBackToFiniteDifferences) {
    Simulation sim = Simulation::FromFile("../examples/decks/Perez2019_D1.json");
    for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 10;
    auto& acceleration = sim.Data().settings.acc_css;
    acceleration.method_ = AccelerationMethod::NEWTON_KRYLOV;
    acceleration.newton_jacobian_ = NewtonJacobian::Assembled;
    acceleration.newton_max_cycles_ = 12;
    const RunResult result = sim.Run({.cycles = 6});
    ASSERT_TRUE(result.Ok()) << result.message;
    ASSERT_FALSE(sim.NewtonKrylovRecords().empty());
    EXPECT_EQ(sim.NewtonKrylovRecords().begin()->second.jacobians, 0);
    EXPECT_FALSE(sim.NewtonKrylovRecords().begin()->second.krylov_vectors.empty());
  }

}  // namespace adsim
