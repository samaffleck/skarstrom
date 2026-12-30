// test_set_flow_connection.cpp
//
// A connection between two set-flow streams (a light-reflux draw at the top of
// Feed, connected to the light-reflux inlet of Purge). Neither end gets its
// flow from a pressure, so the outlet sets the flow of the pair from the deck
// and the inlet replays it (BoundaryStream::SetsConnectedFlow).
//
// Both ends used to replay the other end's log. After the first cycle nothing
// read the deck's flow: a run that started from an earlier cycle state kept
// the old flow and reported CSS with the old KPIs. A cold run kept the moles
// of a velocity or volume flow at the bed pressure and temperature of the
// first cycle.
//
//  * after a change of the flow, a warm start reaches the CSS of a cold run,
//    for both orders of the two steps, for a molar flow and for a velocity;
//  * a velocity flow follows the bed-end gas at CSS;
//  * a pressure cap on the inlet does not reduce the draw;
//  * the same with the warm-started optimiser's state cache and with
//    Newton-Krylov acceleration.
//
// Deck: 10 cells, two 20 s steps (fast tier).

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/optimisation.h"
#include "cycle_state_decks.h"

namespace adsim {

namespace {

using namespace test_decks;

enum class Kind { Molar, Velocity };

constexpr double kDraw = 0.02;     // the draw's flow in the base deck: [mol/s] or [m/s]
constexpr double kInlet = 0.005;   // the inlet's own flow, which only the first cycle may use

struct PairDeck {
  bool inlet_first = false;  // Purge (the receiver) before Feed (the donor)
  Kind kind = Kind::Molar;
  const char* label = "";
};

const std::vector<PairDeck> kDecks = {
    {false, Kind::Molar, "molar flow, donor first"},
    {true, Kind::Molar, "molar flow, receiver first"},
    {false, Kind::Velocity, "velocity, donor first"},
    {true, Kind::Velocity, "velocity, receiver first"},
};

std::unique_ptr<IFlowBoundaryValue> Flow(Kind kind, double value) {
  std::unique_ptr<IFlowBoundaryValue> flow;
  if (kind == Kind::Molar) flow = std::make_unique<MolarFlowBoundaryValue>();
  else flow = std::make_unique<VelocityBoundaryValue>();
  flow->profile_ = Constant(value);
  return flow;
}

size_t EndpointId(Simulation& sim, const std::string& name) {
  for (const auto& h : sim.Data().cycle.Endpoints())
    if (h.log_name == name) return h.id;
  throw std::runtime_error("no endpoint named " + name);
}

std::string DrawPath(Simulation& sim, Kind kind) {
  return "endpoint[" + std::to_string(EndpointId(sim, "Reflux draw")) + "]."
         + (kind == Kind::Molar ? "molar_flow" : "velocity");
}

// The buffer-tank deck with its tank replaced by a connection: Feed's top is
// a vent valve and the set-flow "Reflux draw"; Purge's top is the set-flow
// "Reflux in".
Simulation Make(const PairDeck& deck, double draw) {
  UserData data = BufferTankDeck();
  Step& feed = data.cycle.GetStep("Feed");
  Step& purge = data.cycle.GetStep("Purge");

  auto vent = std::make_unique<ValveBoundaryStream>();
  vent->name_ = "Vent";
  vent->valve_.cv_ = 20.0;
  vent->mole_fraction["Oxygen"] = 0.21;
  vent->mole_fraction["Nitrogen"] = 0.79;
  auto draw_stream = std::make_unique<BoundaryStream>();
  draw_stream->name_ = "Reflux draw";
  draw_stream->boundary_flow_ = Flow(deck.kind, kDraw);
  auto top = std::make_shared<FlowBoundaryCondition>();
  top->direction_ = BoundaryDirection::OUTLET;
  top->location_ = BoundaryLocation::TOP;
  top->streams_.push_back(std::move(vent));
  top->streams_.push_back(std::move(draw_stream));
  feed.top_boundary_condition_ = top;

  auto in = std::make_unique<BoundaryStream>();
  in->name_ = "Reflux in";
  in->boundary_flow_ = Flow(deck.kind, kInlet);
  in->mole_fraction["Oxygen"] = 0.21;
  in->mole_fraction["Nitrogen"] = 0.79;
  in->temperature_ = 298.0;
  purge.top_boundary_condition_ = FlowInlet(BoundaryLocation::TOP, std::move(in));

  if (!deck.inlet_first) std::swap(data.cycle.step_list_[0], data.cycle.step_list_[1]);
  data.cycle.EnsureIds();
  data.cycle.number_of_cycles_ = 200;
  auto& css = data.settings.css;
  css.method_ = CSSMethod::END_OF_CYCLE_STATE;
  css.min_cycles_ = 5;
  css.consecutive_cycles_ = 3;
  // Tighter than the defaults (2e-5, reltol 1e-6): two runs that stop on
  // different sides of the CSS then agree well within the bounds below, and
  // the approach is long enough for a Newton-Krylov solve.
  css.state_tolerance_ = 1e-6;
  data.settings.reltol = 1e-8;

  Simulation sim;
  sim.SetData(std::move(data));
  build::Connect(sim.Data(), EndpointId(sim, "Reflux draw"), EndpointId(sim, "Reflux in"));
  build::SetKPI(sim.Data(), "Oxygen", {EndpointId(sim, "Feed In")}, {EndpointId(sim, "Vent")});
  // The edit under test: the way a study or an optimiser changes the flow.
  sim.SetParameter(DrawPath(sim, deck.kind), draw);
  return sim;
}

// Moles through an endpoint in its last run: > 0 into the bed.
double MolesIn(const Simulation& sim, size_t endpoint) {
  for (const auto& e : sim.FinalState().endpoints)
    if (e.endpoint_id == endpoint) {
      const auto& h = e.history;
      double n = 0.0;
      for (size_t k = 1; k < h.time_series_.size(); ++k)
        n += 0.5 * (h.molar_flow_[k] + h.molar_flow_[k - 1]) * (h.time_series_[k] - h.time_series_[k - 1]);
      return h.location_ == BoundaryLocation::TOP ? -n : n;
    }
  throw std::runtime_error("no history of the endpoint");
}

// The largest difference of two end states, field by field, relative to the
// field's RMS value.
double StateDifference(const CycleState& a, const CycleState& b) {
  double worst = 0.0;
  for (const auto& f : b.fields) {
    if (!f.differential) continue;
    double ss = 0.0;
    for (size_t g : f.index) ss += b.y[g] * b.y[g];
    const double scale = std::max(std::sqrt(ss / f.index.size()), 1e-8);
    for (size_t g : f.index) worst = std::max(worst, std::abs(a.y[g] - b.y[g]) / scale);
  }
  return worst;
}

// The warm run ends at the CSS of the cold run: the same moles through the
// connection, the same bed and the same KPIs.
void ExpectSameCss(Simulation& warm, Simulation& cold, const std::string& label) {
  const double drawn = -MolesIn(cold, EndpointId(cold, "Reflux draw"));
  const double drawn_warm = -MolesIn(warm, EndpointId(warm, "Reflux draw"));
  const double difference = StateDifference(warm.FinalState(), cold.FinalState());
  const KPIRecord kc = cold.KPIs(-1).at(0), kw = warm.KPIs(-1).at(0);
  std::cout << "[ set-flow pair ] " << label << ": drawn " << drawn << " mol cold, " << drawn_warm
            << " mol warm; cycles " << cold.LastResult().cycles_run << " / " << warm.LastResult().cycles_run
            << "; O2 recovery " << kc.recovery << " / " << kw.recovery << "; end-state difference " << difference << "\n";
  EXPECT_NEAR(drawn_warm, drawn, 1e-4 * drawn) << label;
  EXPECT_NEAR(MolesIn(warm, EndpointId(warm, "Reflux in")), drawn, 1e-3 * drawn) << label;
  EXPECT_LT(difference, 1e-3) << label;
  EXPECT_NEAR(kw.purity, kc.purity, 1e-4) << label;
  EXPECT_NEAR(kw.recovery, kc.recovery, 1e-4) << label;
}

}  // namespace

TEST(SetFlowConnection, WarmStartAfterAFlowChangeReachesTheColdCss) {
  for (const PairDeck& deck : kDecks) {
    SCOPED_TRACE(deck.label);
    Simulation base = Make(deck, kDraw);
    ASSERT_EQ(base.Run().status, RunStatus::ReachedCSS) << base.LastResult().message;
    const CycleState x = base.FinalState();

    Simulation cold = Make(deck, 1.2 * kDraw);
    ASSERT_EQ(cold.Run().status, RunStatus::ReachedCSS) << cold.LastResult().message;
    Simulation warm = Make(deck, 1.2 * kDraw);
    ASSERT_EQ(warm.Run({.initial_state = &x}).status, RunStatus::ReachedCSS) << warm.LastResult().message;

    // The edit moves the moles drawn and the recovery by far more than the
    // tolerances below allow (the bed state itself moves little).
    const double before = -MolesIn(base, EndpointId(base, "Reflux draw"));
    const double after = -MolesIn(cold, EndpointId(cold, "Reflux draw"));
    EXPECT_NEAR(after, 1.2 * before, 0.01 * before);
    EXPECT_GT(std::abs(cold.KPIs(-1).at(0).recovery - base.KPIs(-1).at(0).recovery), 0.01);
    if (deck.kind == Kind::Molar) {
      EXPECT_NEAR(after, 1.2 * kDraw * 20.0, 1e-6);
    }
    ExpectSameCss(warm, cold, deck.label);
  }
}

// A set velocity is a velocity in every cycle: the draw's moles follow the
// gas at the bed end. A bed that starts 40 K hotter draws fewer moles in the
// first cycles, and must still reach the same CSS. (The solid is light, so
// the bed cools within the run; the wall exchanges no heat with it.)
TEST(SetFlowConnection, AVelocityFollowsTheBedEndGasAtCss) {
  for (const PairDeck& deck : kDecks) {
    if (deck.kind != Kind::Velocity) continue;
    SCOPED_TRACE(deck.label);
    auto make = [&deck] {
      Simulation sim = Make(deck, kDraw);
      sim.Data().adsorbent_directory.Get(sim.Data().adsorbent_directory.GetAll().begin()->first).heat_capacity_ = 20.0;
      return sim;
    };
    Simulation plain = make();
    ASSERT_EQ(plain.Run().status, RunStatus::ReachedCSS) << plain.LastResult().message;
    Simulation hot = make();
    hot.Data().ic.temperature = 338.0;
    ASSERT_EQ(hot.Run().status, RunStatus::ReachedCSS) << hot.LastResult().message;
    ExpectSameCss(hot, plain, std::string(deck.label) + ", hot start");
  }
}

// A replay option of the inlet acts on the inlet only. The draw keeps its flow
// in every cycle (it used to replay the capped flow from the second cycle on).
TEST(SetFlowConnection, ACapOnTheInletDoesNotReduceTheDraw) {
  for (const PairDeck& deck : {kDecks[0], kDecks[1]}) {
    SCOPED_TRACE(deck.label);
    Simulation sim = Make(deck, kDraw);
    sim.SetParameter("endpoint[" + std::to_string(EndpointId(sim, "Reflux in")) + "].connection.max_pressure",
                     101325.0 + 50.0);
    sim.Data().cycle.number_of_cycles_ = 4;
    ASSERT_TRUE(sim.Run().Ok()) << sim.LastResult().message;
    const double drawn = -MolesIn(sim, EndpointId(sim, "Reflux draw"));
    const double received = MolesIn(sim, EndpointId(sim, "Reflux in"));
    std::cout << "[ set-flow pair ] " << deck.label << ", capped inlet: drawn " << drawn << " mol, received " << received
              << " mol\n";
    EXPECT_NEAR(drawn, kDraw * 20.0, 1e-6);
    EXPECT_LT(received, 0.95 * drawn);
  }
}

// The state cache of the warm-started optimiser and studies: the second
// candidate differs in the flow only and starts from the first one's CSS.
TEST(SetFlowConnection, WarmStartedOptimiserSeesTheFlowOfEachCandidate) {
  const PairDeck& deck = kDecks[0];
  Simulation sim = Make(deck, kDraw);
  const std::string json = sim.ToJson();
  const std::vector<OptimizationVariable> vars = {{DrawPath(sim, deck.kind), 0.5 * kDraw, 1.5 * kDraw}};
  OptimizationCostFunction cost;
  cost.AddObjective("Oxygen", KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  auto run = [&](bool warm) {
    SimulationOptimizerSettings s;
    s.seed_points = {{kDraw}, {1.2 * kDraw}};
    s.n_init_samples = 2;
    s.n_iterations = 0;
    s.warm_start = warm;
    s.rerun_cold = false;
    s.require_css = true;
    return OptimizeSimulation(json, vars, cost, s);
  };
  const SimulationOptimizationResult warm = run(true), cold = run(false);
  ASSERT_EQ(warm.evaluations.size(), 2u);
  ASSERT_EQ(cold.evaluations.size(), 2u);
  for (size_t i = 0; i < 2; ++i) {
    ASSERT_TRUE(warm.evaluations[i].accepted) << warm.evaluations[i].message;
    ASSERT_TRUE(cold.evaluations[i].accepted) << cold.evaluations[i].message;
  }
  EXPECT_TRUE(warm.evaluations[1].warm) << warm.evaluations[1].note;
  std::cout << "[ set-flow pair ] optimiser: cost " << cold.evaluations[0].cost << " -> " << cold.evaluations[1].cost
            << " cold, " << warm.evaluations[1].cost << " warm\n";
  EXPECT_GT(std::abs(cold.evaluations[1].cost - cold.evaluations[0].cost), 5e-3);
  EXPECT_NEAR(warm.evaluations[1].cost, cold.evaluations[1].cost, 1e-4);
}

// Newton-Krylov holds the endpoint logs during a solve and reads the deck's
// flow in its scratch cycles, so it must solve for the new flow.
TEST(SetFlowConnection, NewtonKrylovReachesTheColdCssAfterAFlowChange) {
  for (const PairDeck& deck : {kDecks[0], kDecks[3]}) {
    SCOPED_TRACE(deck.label);
    Simulation base = Make(deck, kDraw);
    ASSERT_EQ(base.Run().status, RunStatus::ReachedCSS) << base.LastResult().message;
    const CycleState x = base.FinalState();
    Simulation cold = Make(deck, 1.2 * kDraw);
    ASSERT_EQ(cold.Run().status, RunStatus::ReachedCSS) << cold.LastResult().message;

    Simulation newton = Make(deck, 1.2 * kDraw);
    newton.Data().settings.acc_css.method_ = AccelerationMethod::NEWTON_KRYLOV;
    ASSERT_EQ(newton.Run({.initial_state = &x}).status, RunStatus::ReachedCSS) << newton.LastResult().message;
    EXPECT_FALSE(newton.NewtonKrylovRecords().empty()) << "no Newton-Krylov solve ran";
    ExpectSameCss(newton, cold, std::string(deck.label) + ", Newton-Krylov");
  }
}

}  // namespace adsim
