// IDASettings::step_growth_threshold_ (opt-in; docs/numerics.md, "The start of
// a cycle step"): IDA keeps its step size until it can double it. A lower
// threshold takes fewer steps at the same tolerances; it may move results only
// within them, and leaving it unset must not change a run at all.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "adsim/simulation.h"

#include <gtest/gtest.h>

namespace adsim {

  namespace {
    struct Outcome {
      long steps = 0;
      CycleState state;
      std::vector<KPIRecord> kpis;
    };

    Outcome RunWithThreshold(double threshold) {
      Simulation sim = Simulation::FromFile("../examples/decks/Haghpanah2013_Fig5Benchmark.json");
      sim.Data().settings.step_growth_threshold_ = threshold;
      RunOptions run;
      run.cycles = 5;
      const RunResult result = sim.Run(run);
      EXPECT_TRUE(result.Ok()) << result.message;
      return {result.stats.num_steps, sim.FinalState(), sim.KPIs(4)};
    }
  }

  TEST(StepGrowthThreshold, UnsetIsTheIntegratorDefault) {
    const Outcome unset = RunWithThreshold(0.0);
    const Outcome two = RunWithThreshold(2.0);  // SUNDIALS' own value
    EXPECT_EQ(unset.steps, two.steps);
    EXPECT_EQ(unset.state.y, two.state.y);
  }

  TEST(StepGrowthThreshold, LowerThresholdTakesFewerStepsToTheSameResult) {
    const Outcome plain = RunWithThreshold(0.0);
    const Outcome eager = RunWithThreshold(1.2);
    // Measured: about 25 % fewer.
    EXPECT_LT(eager.steps, 0.85 * plain.steps);

    ASSERT_EQ(plain.state.y.size(), eager.state.y.size());
    for (const auto& field : plain.state.fields) {
      if (!field.differential) continue;
      double scale = 0.0, difference = 0.0;
      for (size_t i : field.index) {
        scale = std::max(scale, std::abs(plain.state.y[i]));
        difference = std::max(difference, std::abs(plain.state.y[i] - eager.state.y[i]));
      }
      // Ten times the deck's relative tolerance, 1e-6.
      EXPECT_LE(difference, 1e-5 * scale + 1e-8) << field.name;
    }
    ASSERT_EQ(plain.kpis.size(), eager.kpis.size());
    ASSERT_FALSE(plain.kpis.empty());
    for (size_t i = 0; i < plain.kpis.size(); ++i) {
      ASSERT_EQ(plain.kpis[i].valid, eager.kpis[i].valid);
      if (!plain.kpis[i].valid) continue;
      EXPECT_NEAR(plain.kpis[i].purity, eager.kpis[i].purity, 1e-5);
      EXPECT_NEAR(plain.kpis[i].recovery, eager.kpis[i].recovery, 1e-5);
    }
  }

}  // namespace adsim
