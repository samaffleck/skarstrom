// test_model_compile.cpp
//
// A run integrates a compiled copy of the deck (adsim::Model), not the deck.
//
//   - UserData::Clone is exact: the copy saves to the same bytes for every
//     example deck, runs to the same doubles, and its connections and
//     buffer-tank sources point into the copy.
//   - Model::Compile does not change its (const) argument.
//   - Simulation::Run does not change the deck (Data()): not on a deck with
//     expressions and user variables, interacting-step connections, a buffer
//     tank, a CSS accelerator, or the IAST mixing rule.
//   - The run overrides (RunOptions::cycles, min_cycles, reltol) are not
//     written into the deck, and an override gives the doubles of the same
//     value set in the deck.
//
// Fast tier: every run is one to three cycles on coarse grids.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <cereal/archives/json.hpp>
#include <gtest/gtest.h>

#include "adsim/equations/isotherm.h"
#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/model.h"
#include "cycle_state_decks.h"

namespace adsim {
namespace {

  const std::filesystem::path kDecks = std::filesystem::path("..") / "examples" / "decks";

  // The cereal JSON of a deck (no save counter bump).
  std::string Snapshot(const UserData& data) {
    std::ostringstream oss;
    {
      cereal::JSONOutputArchive ar(oss);
      ar(data);
    }
    return oss.str();
  }

  std::string FirstDifference(const std::string& a, const std::string& b) {
    if (a == b) return "";
    size_t i = 0;
    while (i < a.size() && i < b.size() && a[i] == b[i]) ++i;
    const size_t from = i < 120 ? 0 : i - 120;
    return "byte " + std::to_string(i) + ":\n  " + a.substr(from, 240) + "\nvs\n  " + b.substr(from, 240);
  }

  std::vector<std::string> DeckNames() {
    std::vector<std::string> names;
    for (const auto& e : std::filesystem::directory_iterator(kDecks))
      if (e.path().extension() == ".json") names.push_back(e.path().stem().string());
    std::sort(names.begin(), names.end());
    return names;
  }

  void Coarsen(UserData& data, int max_cells) {
    for (auto& layer : data.bed.layers_.layers_) layer.domain_.n_cells = std::min(layer.domain_.n_cells, max_cells);
  }

  RunOptions Quiet(int cycles) {
    RunOptions options;
    options.cycles = cycles;
    options.on_message = [](LogLevel, const std::string&) {};
    return options;
  }

  // Every endpoint's StreamData and summary of a deck, and every connection
  // and buffer tank.
  struct Links {
    std::set<const void*> stream_data, summaries;
    std::vector<const Connection*> connections;
    std::vector<const BufferTankSource*> tanks;
  };

  Links CollectLinks(const UserData& data) {
    Links out;
    for (const auto& step : data.cycle.step_list_) {
      for (const IBoundaryCondition* bc : {step.top_boundary_condition_.get(), step.bottom_boundary_condition_.get()}) {
        if (const auto* fbc = dynamic_cast<const FlowBoundaryCondition*>(bc)) {
          for (const auto& stream : fbc->streams_) {
            if (!stream) continue;
            out.stream_data.insert(&stream->stream_data_);
            out.summaries.insert(&stream->cycle_summary_);
            out.connections.push_back(&stream->connection_);
            out.tanks.push_back(&stream->buffer_tank_);
          }
        } else if (const auto* pbc = dynamic_cast<const PressureBoundaryCondition*>(bc)) {
          out.stream_data.insert(&pbc->stream_data_);
          out.summaries.insert(&pbc->cycle_summary_);
          out.connections.push_back(&pbc->connection_);
          out.tanks.push_back(&pbc->buffer_tank_);
        }
      }
    }
    return out;
  }

  // The connections and buffer tanks of `copy` point into `copy`, never into
  // `original`; returns how many links were checked.
  int ExpectLinksIntoCopy(const UserData& original, const UserData& copy) {
    const Links a = CollectLinks(original);
    const Links b = CollectLinks(copy);
    int checked = 0;
    for (const Connection* c : b.connections) {
      if (!c->stream_) continue;
      ++checked;
      EXPECT_TRUE(b.stream_data.count(c->stream_)) << "a connection of the copy points outside the copy";
      EXPECT_FALSE(a.stream_data.count(c->stream_)) << "a connection of the copy points into the original";
    }
    for (const BufferTankSource* t : b.tanks) {
      if (!t->summary_) continue;
      ++checked;
      EXPECT_TRUE(b.summaries.count(t->summary_)) << "a buffer tank of the copy reads a summary outside the copy";
      EXPECT_FALSE(a.summaries.count(t->summary_)) << "a buffer tank of the copy reads the original's summary";
    }
    return checked;
  }

  // ---- the decks of the "run leaves the deck unchanged" tests ---------------

  // The buffer-tank PSA deck (a purge drawn from the feed vent), with the
  // Aitken accelerator and a feed time given by a user variable.
  Simulation BufferTankWithExpressions() {
    UserData data = test_decks::BufferTankDeck();
    data.settings.acc_css.method_ = AccelerationMethod::AITKEN;
    UserVariable t_feed;
    t_feed.name = "t_feed";
    t_feed.value_expr = "4 * 5 [s]";
    t_feed.unit_category = UnitCategory::Time;
    data.variable_registry.Add(t_feed);
    Simulation sim;
    sim.SetData(std::move(data));
    sim.SetParameterText("step[Feed].time", "t_feed");
    return sim;
  }

  // Perez 2019 with light-product pressurisation: user variables, step times
  // as fractions of the cycle and interacting-step connections.
  Simulation PerezLpp() {
    Simulation sim = Simulation::FromFile((kDecks / "Perez2019_CaseStudy_Base_LPP.json").string());
    Coarsen(sim.Data(), 10);
    return sim;
  }

  // Streb 2021 A1 with its extended Sips replaced by the pure Sips isotherms
  // under the IAST mixing rule (the IAST warm start lives on the adsorbent).
  Simulation StrebIast() {
    Simulation sim = Simulation::FromFile((kDecks / "Streb2021_A1.json").string());
    UserData& data = sim.Data();
    Coarsen(data, 10);
    bool switched = false;
    for (auto& [id, ads_const] : data.adsorbent_directory.GetAll()) {
      Adsorbent& ads = data.adsorbent_directory.Get(id);
      AdsorptionSource& src = ads.adsorption_source_;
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

}  // namespace

// ---- UserData::Clone --------------------------------------------------------

TEST(ModelCompile, CloneSavesToTheSameBytesForEveryExampleDeck) {
  const auto names = DeckNames();
  ASSERT_GT(names.size(), 10u);
  for (const auto& name : names) {
    Simulation sim = Simulation::FromFile((kDecks / (name + ".json")).string());
    const UserData copy = sim.Data().Clone();
    EXPECT_EQ(FirstDifference(Snapshot(copy), Snapshot(sim.Data())), "") << name;
  }
}

TEST(ModelCompile, ClonePointsItsConnectionsAndBufferTanksIntoTheCopy) {
  {
    Simulation sim = Simulation::FromFile((kDecks / "FiveStepProductPurge.json").string());
    const UserData copy = sim.Data().Clone();
    EXPECT_GT(ExpectLinksIntoCopy(sim.Data(), copy), 0) << "FiveStepProductPurge has no connections";
  }
  {
    UserData data = test_decks::BufferTankDeck();
    data.cycle.ResolveBufferTankSources();
    const UserData copy = data.Clone();
    EXPECT_GT(ExpectLinksIntoCopy(data, copy), 0) << "the buffer-tank deck has no bound buffer tank";
  }
}

TEST(ModelCompile, CloneRunsToTheSameDoubles) {
  UserData original = test_decks::BufferTankDeck();
  original.cycle.number_of_cycles_ = 2;
  original.settings.max_step = 2.0;  // a non-serialised field travels too
  original.settings.acc_css.newton_first_cycle_ = 7;
  UserData copy = original.Clone();
  EXPECT_EQ(copy.settings.acc_css.newton_first_cycle_, 7);

  auto run = [](UserData& data) {
    std::string err;
    EXPECT_TRUE(data.EvaluateAllExpressions(err)) << err;
    CoupledSolver solver(data);
    EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    const Equations& eq = solver.GetEquations();
    std::vector<double> y(static_cast<size_t>(eq.GetSystemSize())), yp(y.size());
    eq.PackBanded(y.data(), yp.data());
    y.insert(y.end(), yp.begin(), yp.end());
    return y;
  };
  const std::vector<double> a = run(original);
  const std::vector<double> b = run(copy);
  ASSERT_FALSE(a.empty());
  EXPECT_EQ(a, b);
}

// ---- Model::Compile ---------------------------------------------------------

TEST(ModelCompile, CompileDoesNotChangeItsArgument) {
  Simulation sim = BufferTankWithExpressions();
  const UserData& deck = sim.Data();
  const std::string before = Snapshot(deck);
  const std::shared_ptr<const Model> model = Model::Compile(deck);
  EXPECT_EQ(FirstDifference(Snapshot(deck), before), "");
  ASSERT_TRUE(model->Checked()) << model->CheckError();
  EXPECT_NE(&model->Deck(), &deck);
  EXPECT_EQ(model->NumberOfCells(), deck.bed.GetNumberOfCells());
  ASSERT_EQ(model->Layers().size(), deck.bed.layers_.layers_.size());
  EXPECT_EQ(model->Layers().front().start, 1);
  // The copy is evaluated: the feed time is the variable's value.
  const auto& steps = model->Deck().cycle.step_list_;
  const auto feed = std::find_if(steps.begin(), steps.end(), [](const Step& s) { return s.step_name_ == "Feed"; });
  ASSERT_NE(feed, steps.end());
  EXPECT_DOUBLE_EQ(feed->step_time_.Get(), 20.0);
  // Its connections and buffer tanks are its own.
  ExpectLinksIntoCopy(deck, model->Deck());
}

TEST(ModelCompile, CompileTakesTheGivenOptions) {
  UserData deck = test_decks::BufferTankDeck();
  ModelOptions options;
  options.reaction_increment = false;
  const auto model = Model::Compile(deck, options);
  EXPECT_FALSE(model->Options().reaction_increment);
  EXPECT_TRUE(deck.model_options_.reaction_increment);
  EXPECT_TRUE(Model::Compile(deck)->Options().reaction_increment);
}

TEST(ModelCompile, CompileReportsAnExpressionThatDoesNotEvaluate) {
  UserData deck = test_decks::BufferTankDeck();
  UserVariable bad;  // a user variable that does not resolve fails the evaluation
  bad.name = "bad";
  bad.value_expr = "no_such_variable * 2";
  deck.variable_registry.Add(bad);
  EXPECT_THROW(Model::Compile(deck), std::invalid_argument);
  Simulation sim;
  sim.SetData(std::move(deck));
  const RunResult r = sim.Run(Quiet(1));
  EXPECT_EQ(r.status, RunStatus::Failed);
  EXPECT_NE(r.message.find("Expression evaluation failed"), std::string::npos) << r.message;
}

// ---- Simulation::Run does not write the deck --------------------------------

class RunLeavesTheDeck : public ::testing::TestWithParam<int> {};

TEST_P(RunLeavesTheDeck, Unchanged) {
  Simulation sim = GetParam() == 0 ? BufferTankWithExpressions() : GetParam() == 1 ? PerezLpp() : StrebIast();
  const int cycles_in_deck = sim.Data().cycle.number_of_cycles_;
  const std::string before = Snapshot(sim.Data());
  const RunResult r = sim.Run(Quiet(GetParam() == 0 ? 3 : 1));
  ASSERT_TRUE(r.Ok()) << r.message;
  ASSERT_NE(sim.LastModel(), nullptr);
  EXPECT_EQ(FirstDifference(Snapshot(sim.Data()), before), "") << "the run wrote the deck";
  EXPECT_EQ(sim.Data().cycle.number_of_cycles_, cycles_in_deck);
  // The run's own copy carries what the run wrote (its endpoint summaries).
  EXPECT_NE(Snapshot(sim.LastModel()->Deck()), before);
  // Results that read the run's state are there.
  EXPECT_FALSE(sim.KPIs().empty() && sim.Cycles().empty());
  if (GetParam() == 0) {
    // The accelerator's data is the solver's: the deck keeps its settings.
    EXPECT_EQ(sim.Data().settings.acc_css.method_, AccelerationMethod::AITKEN);
  }
}

INSTANTIATE_TEST_SUITE_P(Decks, RunLeavesTheDeck, ::testing::Values(0, 1, 2),
                         [](const ::testing::TestParamInfo<int>& info) {
                           return std::string(info.param == 0 ? "BufferTankAitkenExpressions"
                                              : info.param == 1 ? "PerezLppConnections" : "StrebIast");
                         });

TEST(ModelCompile, ChunkedRunLeavesTheDeckUnchanged) {
  Simulation sim = BufferTankWithExpressions();
  sim.Data().cycle.number_of_cycles_ = 2;
  const std::string before = Snapshot(sim.Data());
  ASSERT_TRUE(sim.Start(LogLevel::LOW, [](LogLevel, const std::string&) {}));
  while (sim.Advance(1000) == RunStatus::Running) {
  }
  EXPECT_TRUE(sim.LastResult().Ok()) << sim.LastResult().message;
  EXPECT_EQ(FirstDifference(Snapshot(sim.Data()), before), "");
}

// ---- the save after a run (SaveText) ----------------------------------------
//
// Data() is untouched by a run, while the save after it still gives the bytes
// a run and a save gave when the run wrote the deck: the stored run-save
// baselines (test/fixtures/run_save_baseline, test_deck_run_save_baseline.cpp)
// hold their hash. Arora 2021 PSA has endpoint summaries and gains the
// adsorbed heat capacities (Initialise's fix-up) in the run; Perez 2019 LPP
// has summaries and resolves its fraction-mode step times.

namespace {
  std::string BaselineHash(const std::string& deck) {
    std::ifstream in(std::filesystem::path("test") / "fixtures" / "run_save_baseline" / (deck + ".json"));
    std::stringstream ss;
    ss << in.rdbuf();
    const std::string text = ss.str();
    const auto at = text.find("\"fnv1a64\": \"");
    return at == std::string::npos ? std::string() : text.substr(at + 12, 16);
  }

  std::string Fnv1a64(const std::string& s) {
    std::uint64_t h = 1469598103934665603ull;
    for (unsigned char c : s) {
      h ^= c;
      h *= 1099511628211ull;
    }
    char buf[17];
    std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(h));
    return buf;
  }
}

class SaveAfterRun : public ::testing::TestWithParam<std::string> {};

TEST_P(SaveAfterRun, DeckUntouchedAndSaveGivesTheRunSaveBytes) {
  const std::string deck = GetParam();
  Simulation sim = Simulation::FromFile((kDecks / (deck + ".json")).string());
  Coarsen(sim.Data(), 10);  // as test_deck_run_save_baseline.cpp's Shorten
  sim.Data().cycle.number_of_cycles_ = 1;
  const std::string before = Snapshot(sim.Data());
  EXPECT_EQ(sim.SaveText(), before) << "without a run, the save is the deck";

  ASSERT_TRUE(sim.Run(Quiet(1)).Ok());
  EXPECT_EQ(FirstDifference(Snapshot(sim.Data()), before), "") << "the run wrote the deck";
  const std::string after = sim.SaveText();
  EXPECT_NE(after, before) << "the save after the run lacks what the run wrote";
  EXPECT_NE(after.find("\"Is_Valid\": true"), std::string::npos);
#if defined(__linux__) && defined(__x86_64__)
  EXPECT_EQ(Fnv1a64(after), BaselineHash(deck)) << "the save after a run differs from the run-save baseline";
#endif

  // An edit after the run: the deck is saved, not the run's copy.
  sim.SetParameter("css.min_cycles", 7);
  EXPECT_EQ(FirstDifference(sim.SaveText(), Snapshot(sim.Data())), "");
  // Save and ToJson count the save; SaveText does not.
  const auto version = sim.Data().info.sim_version;
  (void)sim.ToJson();
  EXPECT_EQ(sim.Data().info.sim_version, version + 1);
  (void)sim.SaveText();
  EXPECT_EQ(sim.Data().info.sim_version, version + 1);
}

INSTANTIATE_TEST_SUITE_P(Decks, SaveAfterRun,
                         ::testing::Values(std::string("Arora2021_LiLSX_PSA"),
                                           std::string("Perez2019_CaseStudy_Base_LPP")));

TEST(ModelCompile, SaveAfterRunKeepsTheDecksInfo) {
  Simulation sim = test_decks::BufferTankSimulation();
  ASSERT_TRUE(sim.Run(Quiet(1)).Ok());
  sim.Data().info.title = "renamed after the run";  // info is not part of the check
  const std::string text = sim.SaveText();
  EXPECT_NE(text.find("renamed after the run"), std::string::npos);
  EXPECT_NE(text.find("\"Is_Valid\": true"), std::string::npos) << "the run's summaries are saved";
  EXPECT_EQ(sim.LastModel()->Deck().info.title, "");
}

// ---- run overrides -------------------------------------------------------------

namespace {
  std::vector<double> FinalY(Simulation& sim, const RunOptions& options) {
    const RunResult r = sim.Run(options);
    EXPECT_TRUE(r.Ok()) << r.message;
    return sim.HasFinalState() ? sim.FinalState().y : std::vector<double>{};
  }
}

TEST(ModelCompile, RelativeToleranceOverrideIsTheDecksValue) {
  Simulation in_deck = test_decks::BufferTankSimulation();
  in_deck.Data().settings.reltol = 1e-7;
  const std::vector<double> a = FinalY(in_deck, Quiet(1));

  Simulation overridden = test_decks::BufferTankSimulation();
  RunOptions options = Quiet(1);
  options.reltol = 1e-7;
  const std::vector<double> b = FinalY(overridden, options);
  ASSERT_FALSE(a.empty());
  EXPECT_EQ(a, b);
  EXPECT_EQ(static_cast<double>(overridden.Data().settings.reltol), 1e-6) << "the override was written into the deck";

  // And it is an override: without it the run differs.
  Simulation plain = test_decks::BufferTankSimulation();
  EXPECT_NE(FinalY(plain, Quiet(1)), a);
}

TEST(ModelCompile, MinimumCyclesOverrideIsTheDecksValue) {
  auto make = [](int min_cycles) {
    Simulation sim = test_decks::BufferTankSimulation();
    UserData& d = sim.Data();
    d.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    d.settings.css.state_tolerance_ = 1.0;  // every cycle passes: the minimum decides
    d.settings.css.consecutive_cycles_ = 1;
    d.settings.css.min_cycles_ = min_cycles;
    return sim;
  };
  Simulation in_deck = make(2);
  const RunResult a = in_deck.Run(Quiet(5));
  Simulation overridden = make(4);
  RunOptions options = Quiet(5);
  options.min_cycles = 2;
  const RunResult b = overridden.Run(options);
  ASSERT_TRUE(a.css_reached && b.css_reached) << a.message << " / " << b.message;
  EXPECT_EQ(a.css_cycle, b.css_cycle);
  EXPECT_EQ(overridden.Data().settings.css.min_cycles_, 4);
}

}  // namespace adsim
