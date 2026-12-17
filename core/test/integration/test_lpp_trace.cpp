// test_lpp_trace.cpp
//
// An inert trace in a light-product pressurisation deck does not grow.
// In Nguyen2023_Exp_VII the Feed 1 top holds the vent and the light-product
// draw, and the draw takes about twice what the bed supplies there; the vent
// back-feeds the rest. When the back-fed gas was a copy of the bed-end gas,
// the pressurisation put back about twice what left the top, and a component
// present only at round-off (water, added to the deck) grew about 1.9 times
// per cycle, to a mole fraction of 6e-5 at the top by cycle 20 and 0.95 by
// cycle 36. The vents carry N2 and the outlet node mixes the back-fed gas
// (FlowBoundaryCondition::Mixing), so the copy is gone: the water stays below
// the deck's relative tolerance (3e-8 at cycle 20; 1.3e-7 at cycle 60, a
// slow linear creep from the solver noise around zero, which the logged
// composition clips at 0, against 0.94 by cycle 44 before).
//
// Slow tier (ADSIM_SLOW_TESTS): 20 cycles of the shipped deck.

#include <algorithm>
#include <cstdio>
#include <string>

#include "adsim/simulation.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/objects/deck_edit.h"

#include <gtest/gtest.h>
#include "../fixtures/run_logs.h"

namespace adsim {

  TEST(LppTrace, InertTraceDoesNotGrowInNguyen2023ExpVII) {
    Simulation sim = Simulation::FromFile("../examples/decks/Nguyen2023_Exp_VII.json");
    std::string err;
    ASSERT_TRUE(AddComponentToDeck(sim.Data(), "Water", err)) << err;
    sim.Data().settings.css.method_ = CSSMethod::NONE;

    double y_max = 0.0;  // water at the top of the bed, as the LPP stream logs it
    double y_min = 0.0;
    RunOptions run;
    run.cycles = 20;
    run.on_message = [](LogLevel, const std::string&) {};
    run.progress = [&](const RunProgress& p) {
      if (p.step != 0) return true;
      // The logs are in the run's State; the deck gives the structure (the
      // run's copy has the same endpoint IDs).
      const State* run_state = sim.LastRunState();
      if (!run_state) return true;
      State structure;
      for (auto& e : sim.Data().cycle.step_list_[0].LoggedEndpoints(structure)) {
        if (!e.stream || !e.stream->connection_.IsConnected()) continue;
        const StreamData& log = RunLog(*run_state, e.stream->endpoint_id_);
        const auto it = log.mole_fraction_boundary_.find("Water");
        if (it != log.mole_fraction_boundary_.end())
          for (double y : it->second) { y_max = std::max(y_max, y); y_min = std::min(y_min, y); }
      }
      return true;
    };
    const RunResult result = sim.Run(run);
    ASSERT_TRUE(result.Ok()) << result.message;
    std::printf("[lpp trace] %d cycles: logged water at the LPP stream, max %.3e, min %.3e\n", run.cycles, y_max, y_min);
    // Below the integrator's relative tolerance: the trace is solver noise.
    const double reltol = sim.Data().settings.reltol.Get();
    EXPECT_LE(y_max, reltol) << "the water trace grew to " << y_max;
  }

} // namespace adsim
