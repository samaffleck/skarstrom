// IDASettings::step_growth_threshold_ (opt-in; docs/numerics.md, "The start of
// a cycle step"): IDA keeps its step size until it can double it. A lower
// threshold takes fewer steps at the same tolerances; it may move results only
// within them, and leaving it unset must not change a run at all.

#include <algorithm>
#include <cmath>
#include <map>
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

    Outcome RunWithThreshold(double threshold, double reltol = 0.0) {
      Simulation sim = Simulation::FromFile("../examples/decks/Haghpanah2013_Fig5Benchmark.json");
      sim.Data().settings.step_growth_threshold_ = threshold;
      if (reltol > 0.0) sim.SetParameter("settings.reltol", reltol);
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

    // Compared with a run at a relative tolerance 100 times tighter. A component
    // field is scaled by the largest value of its quantity over the components:
    // the mole fractions share one error (they add up to 1), and the bed holds
    // only traces of nitrogen at the end of the cycle.
    const Outcome reference = RunWithThreshold(0.0, 1e-8);
    ASSERT_EQ(reference.state.y.size(), eager.state.y.size());
    const auto quantity = [](const std::string& name) {
      for (const char* q : {"Mole Fraction", "Adsorbed Concentration"})
        if (name.find(q) != std::string::npos) return std::string(q);
      return name;
    };
    std::map<std::string, double> scale;
    for (const auto& field : reference.state.fields)
      for (size_t i : field.index) {
        double& s = scale[quantity(field.name)];
        s = std::max(s, std::abs(reference.state.y[i]));
      }
    for (const auto& field : reference.state.fields) {
      if (!field.differential) continue;
      double error = 0.0;
      for (size_t i : field.index)
        error = std::max(error, std::abs(reference.state.y[i] - eager.state.y[i]));
      // Ten times the deck's relative tolerance, 1e-6. Measured: at most 1.5e-6.
      EXPECT_LE(error, 1e-5 * scale[quantity(field.name)]) << field.name;
    }
    ASSERT_EQ(reference.kpis.size(), eager.kpis.size());
    ASSERT_FALSE(reference.kpis.empty());
    for (size_t i = 0; i < reference.kpis.size(); ++i) {
      ASSERT_EQ(reference.kpis[i].valid, eager.kpis[i].valid);
      if (!reference.kpis[i].valid) continue;
      EXPECT_NEAR(reference.kpis[i].purity, eager.kpis[i].purity, 1e-5);
      EXPECT_NEAR(reference.kpis[i].recovery, eager.kpis[i].recovery, 1e-5);
    }
  }

}  // namespace adsim
