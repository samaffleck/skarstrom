/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The assembled cycle Jacobian (adsim/solver/cycle_jacobian.h) and the Newton
// method on the cyclic steady state that uses it (AccelerationMethod::NEWTON).
// All in the fast tier, on decks with 10 cells: Haghpanah 2013 Sec. 6.1, a
// four-step VSA cycle, so the sensitivities cross four step switches with flow
// reversals, which IDAS's own cannot (test_cycle_sensitivity.cpp); cycles with
// connected streams; and one with a buffer tank.

#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/cycle_jacobian.h"
#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/newton_krylov.h"
#include "../fixtures/atomic_write.h"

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

    Simulation Coarse(const char* deck) {
      Simulation sim = Simulation::FromFile(deck);
      for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = kCells;
      return sim;
    }
    Simulation CoarseSec61() { return Coarse(kDeck); }

    // Vysyaraju 2024 with its connected pair (PED, step 3, to PER, step 5)
    // replaced by a buffer tank that the product of ADS (step 2) fills: PER
    // takes 5 % of it in the same cycle, and the inlet valve of PRES (step 1)
    // its temperature and composition in the next one.
    Simulation BufferTankDeck() {
      Simulation sim = Coarse("../examples/decks/Vysyaraju2024_PSA_exp1.json");
      test::RemoveAllLines(sim.Data());  // a stream takes its gas from a source or from a tank
      auto& steps = sim.Data().cycle.step_list_;
      const auto stream = [](std::shared_ptr<IBoundaryCondition>& bc) {
        return dynamic_cast<FlowBoundaryCondition&>(*bc).streams_.at(0).get();
      };
      IBoundaryStream* donor = stream(steps.at(2).top_boundary_condition_);
      IBoundaryStream* receiver = stream(steps.at(4).top_boundary_condition_);
      donor->connection_.Disconnect();
      receiver->connection_.Disconnect();
      auto level = std::make_unique<ConstantBoundaryValue>();
      level->constant_value_ = 3e5;
      dynamic_cast<ValveBoundaryStream&>(*donor).boundary_value_ = std::move(level);
      const std::string source = steps.at(1).step_name_;
      receiver->buffer_tank_.Activate(source, kPressureBoundaryEndpointName);
      receiver->buffer_tank_.percentage_ = 5.0;
      stream(steps.at(0).bottom_boundary_condition_)->buffer_tank_.Activate(source, kPressureBoundaryEndpointName);
      return sim;
    }

    KPIRecord LastKPI(Simulation& s) {
      KPIRecord best;
      best.cycle = -1;
      for (const auto& k : s.KPIs())
        if (k.valid && k.cycle > best.cycle) best = k;
      return best;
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

  // A deck where a step reads another step's log from the previous cycle: the
  // values of that log are unknowns too. J v against a centred difference, for
  // a uniform relative change of the bed state and for one of each signal of
  // the log, on the rows of the state. Every cycle starts from the same state,
  // since a cycle also leaves the shape of the log behind.
  void CheckLinkedDeck(Simulation& sim, double state_error, double log_error) {
    sim.Data().settings.css.method_ = CSSMethod::NONE;
    sim.Data().settings.acc_css.method_ = AccelerationMethod::NONE;
    ASSERT_TRUE(sim.Run({.cycles = 5, .reltol = 1e-8}).Ok());
    const CycleState start = sim.FinalState();
    Simulation copy = Simulation::FromJson(sim.ToJson());
    CycleJacobianOptions options;
    options.reltol = 1e-8;
    std::string error;
    const std::unique_ptr<CycleJacobian> cycle = CycleJacobian::Create(copy.Data(), options, error);
    ASSERT_NE(cycle, nullptr) << error;
    ASSERT_TRUE(cycle->SetState(start, error)) << error;
    const std::vector<LogUnknown> logs = cycle->LogUnknowns();
    ASSERT_FALSE(logs.empty());
    const Vec x = cycle->Current();
    const size_t n = x.size(), n_state = cycle->DifferentialIndex().size();
    ASSERT_EQ(n, n_state + logs.size());
    Eigen::MatrixXd j;
    Vec g;
    ASSERT_TRUE(cycle->Evaluate(x, g, &j, error)) << error;
    ASSERT_EQ(static_cast<size_t>(j.rows()), n);

    const auto evaluate = [&](const Vec& at, Vec& out) {
      return cycle->SetState(start, error) && cycle->Evaluate(at, out, nullptr, error);
    };
    const auto check = [&](const Vec& v, double h, double limit, const std::string& what) {
      Vec up = x, down = x, g_up, g_down;
      for (size_t i = 0; i < n; ++i) {
        up[i] += h * v[i];
        down[i] -= h * v[i];
      }
      ASSERT_TRUE(evaluate(up, g_up)) << error;
      ASSERT_TRUE(evaluate(down, g_down)) << error;
      const Eigen::VectorXd jv = j * Eigen::Map<const Eigen::VectorXd>(v.data(), static_cast<Eigen::Index>(n));
      Vec difference(n_state), reference(n_state);
      for (size_t i = 0; i < n_state; ++i) {
        const double scale = std::abs(x[i]) + 1e-3;
        reference[i] = (g_up[i] - g_down[i]) / (2.0 * h) / scale;
        difference[i] = jv[static_cast<Eigen::Index>(i)] / scale - reference[i];
      }
      EXPECT_GT(Rms(reference), 1e-3) << what;
      EXPECT_LT(Rms(difference) / Rms(reference), limit) << what;
    };
    Vec v(n, 0.0);
    for (size_t i = 0; i < n_state; ++i) v[i] = std::abs(x[i]) + 1e-3;
    // The step is well above the noise of the plain cycles: on Vysyaraju 2024
    // the difference to J v is 1e-2 at a step of 1e-4, and 2e-4 at 1e-3.
    check(v, 1e-3, state_error, "the bed state");
    for (size_t group = 0; group <= logs.back().group; ++group) {
      v.assign(n, 0.0);
      double size = 0.0;
      for (size_t k = 0; k < logs.size(); ++k)
        if (logs[k].group == group) size = size > 0.0 ? std::min(size, logs[k].scale) : logs[k].scale;
      for (size_t k = 0; k < logs.size(); ++k)
        if (logs[k].group == group) v[n_state + k] = size;
      check(v, 1e-3, log_error, "log signal " + std::to_string(group));
    }
  }

  // A pressure equalisation: the donor's valve reads the pressure that the
  // receiver had in the previous cycle, and the receiver takes the donor's gas.
  TEST(CycleJacobian, FollowsAConnectedValve) {
    Simulation sim = Coarse("../examples/decks/Vysyaraju2024_PSA_exp1.json");
    // The log: up to 8e-3 with a sensitivity step at each fourth accepted step (the
    // default), 6e-4 at each second.
    CheckLinkedDeck(sim, 5e-3, 2e-2);
  }

  // Two pairs of connected streams that replay each other's flow.
  TEST(CycleJacobian, FollowsConnectedFlows) {
    Simulation sim = Coarse("../examples/decks/FiveStepProductPurge.json");
    CheckLinkedDeck(sim, 5e-3, 5e-2);
  }

  // A tank read in the same cycle and in the next one.
  TEST(CycleJacobian, FollowsABufferTank) {
    Simulation sim = BufferTankDeck();
    CheckLinkedDeck(sim, 5e-3, 1e-2);
  }

  // The run stops after few cycles, at a state that plain cycles then keep:
  // the fixed point of the engine's own cycle, whatever the Jacobian's error.
  TEST(CycleJacobian, NewtonRunEndsAtTheCyclicSteadyState) {
    Simulation sim = CoarseSec61();
    auto& acceleration = sim.Data().settings.acc_css;
    acceleration.method_ = AccelerationMethod::NEWTON;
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
    const KPIRecord a = LastKPI(sim), b = LastKPI(plain);
    ASSERT_GE(a.cycle, 0);
    ASSERT_GE(b.cycle, 0);
    EXPECT_NEAR(a.purity, b.purity, 2e-4);
    EXPECT_NEAR(a.recovery, b.recovery, 2e-4);
  }

  // A connected deck: the jump moves the log that the feed step replays, and
  // the plain cycles that follow keep the state. A plain run needs 259 cycles.
  TEST(CycleJacobian, NewtonRunOfAConnectedDeck) {
    Simulation sim = Coarse("../examples/decks/Nguyen2023_Exp_X.json");
    sim.Data().settings.acc_css.method_ = AccelerationMethod::NEWTON;
    const RunResult result = sim.Run({.cycles = 200});
    ASSERT_EQ(result.status, RunStatus::ReachedCSS) << result.message;
    EXPECT_LT(result.cycles_run, 30);
    ASSERT_FALSE(sim.NewtonKrylovRecords().empty());
    const NewtonKrylovRecord& last = sim.NewtonKrylovRecords().rbegin()->second;
    EXPECT_TRUE(last.converged) << last.outcome;
    EXPECT_GT(last.jacobians, 0);

    Simulation plain = Coarse("../examples/decks/Nguyen2023_Exp_X.json");
    plain.Data().settings.css.method_ = CSSMethod::NONE;
    plain.Data().settings.acc_css.method_ = AccelerationMethod::NONE;
    plain.SetInitialState(sim.FinalState());
    ASSERT_TRUE(plain.Run({.cycles = 25}).Ok());
    const KPIRecord a = LastKPI(sim), b = LastKPI(plain);
    ASSERT_GE(a.cycle, 0);
    ASSERT_GE(b.cycle, 0);
    EXPECT_NEAR(a.purity, b.purity, 2e-4);
    EXPECT_NEAR(a.recovery, b.recovery, 2e-4);
  }

  // A buffer tank read in the next cycle: the jump moves its averages. The
  // plain run from the end state stays there.
  TEST(CycleJacobian, NewtonRunOfABufferTankDeck) {
    Simulation sim = BufferTankDeck();
    sim.Data().settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    sim.Data().settings.acc_css.method_ = AccelerationMethod::NEWTON;
    const RunResult result = sim.Run({.cycles = 200});
    ASSERT_EQ(result.status, RunStatus::ReachedCSS) << result.message;
    ASSERT_FALSE(sim.NewtonKrylovRecords().empty());
    const NewtonKrylovRecord& last = sim.NewtonKrylovRecords().rbegin()->second;
    EXPECT_TRUE(last.converged) << last.outcome;
    EXPECT_GT(last.jacobians, 0);

    Simulation plain = BufferTankDeck();
    plain.Data().settings.css.method_ = CSSMethod::NONE;
    plain.Data().settings.acc_css.method_ = AccelerationMethod::NONE;
    plain.SetInitialState(sim.FinalState());
    ASSERT_TRUE(plain.Run({.cycles = 25}).Ok());
    const CycleState a = sim.FinalState(), b = plain.FinalState();
    ASSERT_EQ(a.y.size(), b.y.size());
    for (const CycleStateField& f : b.fields) {
      double largest = 0.0, change = 0.0;
      for (const size_t i : f.index) {
        largest = std::max(largest, std::abs(b.y[i]));
        change = std::max(change, std::abs(a.y[i] - b.y[i]));
      }
      if (f.name.find("Velocity") == std::string::npos) {
        EXPECT_LT(change, 2e-3 * largest + 1e-12) << f.name;
      }
    }
  }

  // The name in the deck file, and its number: appended, never renumbered.
  TEST(CycleJacobian, SelectableByName) {
    Simulation sim = CoarseSec61();
    sim.SetParameterText("settings.acceleration_method", "newton");
    EXPECT_EQ(sim.Data().settings.acc_css.method_, AccelerationMethod::NEWTON);
    EXPECT_EQ(static_cast<int>(AccelerationMethod::NEWTON), 4);
    const Simulation back = Simulation::FromJson(sim.ToJson());
    EXPECT_EQ(back.Data().settings.acc_css.method_, AccelerationMethod::NEWTON);
  }

  // A deck outside the scope of cycle_jacobian.h (a step that ends on a
  // pressure) is refused, and its run uses finite differences.
  TEST(CycleJacobian, NewtonFallsBackToFiniteDifferences) {
    Simulation sim = CoarseSec61();
    StepEndCondition& end = sim.Data().cycle.step_list_.at(2).end_condition_;
    end.enabled_ = true;
    end.pressure_ = 1.0e4;
    end.location_ = BoundaryLocation::BOTTOM;
    {
      Simulation copy = Simulation::FromJson(sim.ToJson());
      std::string error;
      EXPECT_EQ(CycleJacobian::Create(copy.Data(), {}, error), nullptr);
      EXPECT_NE(error.find("end on a pressure"), std::string::npos) << error;
    }
    auto& acceleration = sim.Data().settings.acc_css;
    acceleration.method_ = AccelerationMethod::NEWTON;
    acceleration.newton_max_cycles_ = 12;
    const RunResult result = sim.Run({.cycles = 6});
    ASSERT_TRUE(result.Ok()) << result.message;
    ASSERT_FALSE(sim.NewtonKrylovRecords().empty());
    EXPECT_EQ(sim.NewtonKrylovRecords().begin()->second.jacobians, 0);
    EXPECT_FALSE(sim.NewtonKrylovRecords().begin()->second.krylov_vectors.empty());
  }

}  // namespace adsim
