/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// test_run_state.cpp
//
// The values a run writes are in the solver's State (solver/state.h), not on
// the deck objects of the run's model:
//
//  * the endpoint histories and summaries (State::endpoints), which the
//    connected streams (Connection::PartnerHistory) and the buffer tanks
//    (BufferTankSource::Summary) read by endpoint ID;
//  * the ramp start values (State::step_values);
//  * the IAST warm starts (State::iast_psi) and the per-cell degradation
//    activities of a warm start (State::activity).
//
// After a run the model's deck still holds the summaries it was loaded with
// (a pass-through), and a save after the run writes the run's summaries
// (the save shim in simulation.cpp). Two runs from one CycleState give the
// same doubles.

#include <algorithm>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/isotherm.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/simulation.h"
#include "adsim/solver/state.h"
#include "cycle_state_decks.h"

namespace adsim {
namespace {

  const std::filesystem::path kDecks = std::filesystem::path("..") / "examples" / "decks";

  void Coarsen(UserData& data, int max_cells) {
    for (auto& layer : data.bed.layers_.layers_) layer.domain_.n_cells = std::min(layer.domain_.n_cells, max_cells);
  }

  RunOptions Quiet(int cycles) {
    RunOptions options;
    options.cycles = cycles;
    options.on_message = [](LogLevel, const std::string&) {};
    return options;
  }

  Simulation Load(const std::string& name, int max_cells = 10) {
    Simulation sim = Simulation::FromFile((kDecks / (name + ".json")).string());
    Coarsen(sim.Data(), max_cells);
    return sim;
  }

  // Streb 2021 A1 with its extended Sips replaced by the pure Sips isotherms
  // under the IAST mixing rule.
  Simulation StrebIast() {
    Simulation sim = Load("Streb2021_A1");
    bool switched = false;
    for (auto& [id, ads_const] : sim.Data().adsorbent_directory.GetAll()) {
      AdsorptionSource& src = sim.Data().adsorbent_directory.Get(id).adsorption_source_;
      for (const auto& [component, type] : src.IsothermMap()) {
        const auto* extended = dynamic_cast<const ExtendedSips2Isotherm*>(src.FindIsotherm(component));
        if (!extended) continue;
        auto pure = std::make_unique<Sips2Isotherm>();
        pure->params_ = extended->params_;
        std::vector<std::string> components;
        for (const auto& [c, p] : extended->params_) components.push_back(c);
        std::sort(components.begin(), components.end());
        src.AddIsotherm(components, std::move(pure));
        src.mixing_rule_ = MixingRule::IAST;
        switched = true;
        break;
      }
    }
    EXPECT_TRUE(switched) << "Streb2021_A1 no longer has an extended Sips isotherm";
    return sim;
  }

  bool SameSummary(const CycleEndpointSummary& a, const CycleEndpointSummary& b) {
    return a.is_valid == b.is_valid && a.total_moles == b.total_moles && a.avg_temperature == b.avg_temperature &&
           a.avg_mole_fraction == b.avg_mole_fraction && a.source_cycle_index == b.source_cycle_index;
  }

  // What the run left on the model's deck and in its State, for a run of
  // `sim` that completed.
  struct Checked {
    int endpoints = 0, connected = 0, tanks = 0, ramps = 0;
  };

  Checked ExpectRunDataInTheState(Simulation& sim) {
    Checked out;
    const State* run = sim.LastRunState();
    if (!run) {
      ADD_FAILURE() << "no run state";
      return out;
    }
    UserData& copy = sim.LastModel()->RunDeck();
    UserData& deck = sim.Data();
    for (const auto& h : copy.cycle.Endpoints()) {
      ++out.endpoints;
      // The run's log and summary are in the State.
      const EndpointState* e = run->FindEndpoint(h.id);
      if (!e) {
        ADD_FAILURE() << h.log_name << ": no entry in the State";
        continue;
      }
      EXPECT_FALSE(e->history.time_series_.empty()) << h.log_name << ": no log in the State";
      EXPECT_TRUE(e->summary.is_valid) << h.log_name << ": no summary in the State";
      // The model's deck keeps the loaded summary (the deck's, untouched).
      const auto mine = deck.cycle.FindEndpoint(h.id);
      if (!mine) {
        ADD_FAILURE() << h.log_name << ": not in the deck";
        continue;
      }
      const CycleEndpointSummary& loaded = mine->stream ? mine->stream->cycle_summary_ : mine->pressure->cycle_summary_;
      const CycleEndpointSummary& kept = h.stream ? h.stream->cycle_summary_ : h.pressure->cycle_summary_;
      EXPECT_TRUE(SameSummary(kept, loaded)) << h.log_name << ": the run wrote the model's summary";

      const Connection& conn = h.stream ? h.stream->connection_ : h.pressure->connection_;
      if (conn.IsConnected()) {
        ++out.connected;
        const StreamData* partner = conn.PartnerHistory(*run);
        EXPECT_TRUE(partner && !partner->time_series_.empty()) << h.log_name << ": no partner log in the State";
      }
      const BufferTankSource& tank = h.stream ? h.stream->buffer_tank_ : h.pressure->buffer_tank_;
      if (tank.IsActive()) {
        ++out.tanks;
        EXPECT_TRUE(tank.IsReady(*run)) << h.log_name << ": the tank's source has no summary in the State";
      }
      const IBoundaryValue* profile = nullptr;
      if (h.pressure) profile = h.pressure->pressure_.get();
      if (const auto* valve = dynamic_cast<const ValveBoundaryStream*>(h.stream)) profile = valve->boundary_value_.get();
      if (profile && !dynamic_cast<const ConstantBoundaryValue*>(profile)) {
        ++out.ramps;
        EXPECT_NE(run->Ramp(h.id), nullptr) << h.log_name << ": no ramp start in the State";
      }
    }
    return out;
  }

}  // namespace

// Connections: Perez 2019 with light-product pressurisation.
TEST(RunState, ConnectionsReplayThePartnersLogFromTheState) {
  Simulation sim = Load("Perez2019_CaseStudy_Base_LPP");
  ASSERT_TRUE(sim.Run(Quiet(2)).Ok());
  const Checked c = ExpectRunDataInTheState(sim);
  EXPECT_GT(c.endpoints, 0);
  EXPECT_GT(c.connected, 0) << "the deck has no connections";
}

// Pressure ramps and saved summaries: Arora 2021 PSA.
TEST(RunState, RampsReadTheState) {
  Simulation sim = Load("Arora2021_LiLSX_PSA");
  ASSERT_TRUE(sim.Run(Quiet(2)).Ok());
  const Checked c = ExpectRunDataInTheState(sim);
  EXPECT_GT(c.ramps, 0) << "the deck has no pressure ramp";

  // A save after the run writes the run's summaries (valid), while the
  // model's deck keeps the loaded ones; a second save gives the same bytes.
  const std::string saved = sim.SaveText();
  EXPECT_NE(saved.find("\"Is_Valid\": true"), std::string::npos);
  EXPECT_EQ(sim.SaveText(), saved);
  ExpectRunDataInTheState(sim);
}

// The buffer-tank deck of the warm-start tests.
TEST(RunState, BufferTankDeckSummariesAreInTheState) {
  Simulation sim;
  sim.SetData(test_decks::BufferTankDeck());
  ASSERT_TRUE(sim.Run(Quiet(2)).Ok());
  const Checked c = ExpectRunDataInTheState(sim);
  EXPECT_GT(c.tanks, 0) << "the deck has no buffer tank";
}

// IAST: the warm start of every cell's solve is in the State.
TEST(RunState, IastWarmStartIsInTheState) {
  Simulation sim = StrebIast();
  ASSERT_TRUE(sim.Run(Quiet(1)).Ok());
  ExpectRunDataInTheState(sim);
  const State* run = sim.LastRunState();
  ASSERT_NE(run, nullptr);
  ASSERT_FALSE(run->iast_psi.empty());
  bool solved = false;
  for (const auto& [id, psi] : run->iast_psi)
    for (double v : psi) solved = solved || v != 0.0;
  EXPECT_TRUE(solved) << "no IAST solve left a warm start";
}

// Degradation: a warm start puts the state's per-cell activities into the
// run's State (the adsorbents keep their initial activities only).
TEST(RunState, WarmStartActivitiesAreInTheState) {
  Simulation sim = Load("Illustrative_DAC_TVSA_Degradation");
  // An aged sorbent: the state then carries its activities.
  bool aged = false;
  for (const auto& [id, ads] : sim.Data().adsorbent_directory.GetAll()) {
    if (ads.degradation_.mechanisms_.empty()) continue;
    std::string err;
    aged = SetDegradationInitialActivity(sim.Data(), id, kDegradationAllComponents, 0.9, err) || aged;
  }
  ASSERT_TRUE(aged) << "the deck has no degradation mechanism";
  ASSERT_TRUE(sim.Run(Quiet(1)).Ok());
  ASSERT_TRUE(sim.HasFinalState());
  const CycleState x = sim.FinalState();
  ASSERT_FALSE(x.activity.empty()) << "the deck has no degradation activity";
  // A cold run holds no per-cell activities.
  ASSERT_NE(sim.LastRunState(), nullptr);
  EXPECT_TRUE(sim.LastRunState()->activity.empty());

  RunOptions warm = Quiet(1);
  warm.initial_state = &x;
  ASSERT_TRUE(sim.Run(warm).Ok());
  const State* run = sim.LastRunState();
  ASSERT_NE(run, nullptr);
  for (const auto& [id, targets] : x.activity) {
    const auto it = run->activity.find(id);
    ASSERT_NE(it, run->activity.end()) << "adsorbent " << id;
    for (const auto& [target, values] : targets) {
      const auto t = it->second.find(target);
      ASSERT_NE(t, it->second.end()) << target;
      EXPECT_EQ(t->second, values) << target;
    }
  }
}

// Two runs from one CycleState (ApplyCycleState, then the run) give the
// same doubles: the state the second run starts from does not depend on
// what an earlier run left anywhere.
TEST(RunState, TwoRunsFromOneCycleStateAgree) {
  auto make = []() {
    Simulation sim;
    sim.SetData(test_decks::BufferTankDeck());
    return sim;
  };
  Simulation first = make();
  ASSERT_TRUE(first.Run(Quiet(2)).Ok());
  const CycleState x = first.FinalState();
  ASSERT_TRUE(x.HasHistory());

  auto from = [&](Simulation& sim) {
    RunOptions warm = Quiet(1);
    warm.initial_state = &x;
    EXPECT_TRUE(sim.Run(warm).Ok());
    return sim.FinalState();
  };
  Simulation a = make();
  Simulation b = make();
  const CycleState ga = from(a);
  const CycleState gb = from(b);
  const CycleState ga2 = from(a);  // the same simulation again

  for (const CycleState* g : {&gb, &ga2}) {
    EXPECT_EQ(ga.y, g->y);
    EXPECT_EQ(ga.yp, g->yp);
    ASSERT_EQ(ga.endpoints.size(), g->endpoints.size());
    for (size_t k = 0; k < ga.endpoints.size(); ++k) {
      const auto& p = ga.endpoints[k];
      const auto& q = g->endpoints[k];
      EXPECT_EQ(p.endpoint_id, q.endpoint_id);
      EXPECT_EQ(p.history.time_series_, q.history.time_series_) << p.name;
      EXPECT_EQ(p.history.molar_flow_, q.history.molar_flow_) << p.name;
      EXPECT_EQ(p.history.temperature_boundary_, q.history.temperature_boundary_) << p.name;
      EXPECT_TRUE(SameSummary(p.summary, q.summary)) << p.name;
    }
  }
  // The deck of every simulation is untouched by its runs.
  EXPECT_EQ(a.Data().cycle.step_list_.size(), first.Data().cycle.step_list_.size());
}

}  // namespace adsim
