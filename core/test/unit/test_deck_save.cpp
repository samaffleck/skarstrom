// test_deck_save.cpp
//
// Every save writes deck file format version 2 (SaveDeck, deck_io.h):
//   * SaveDeck, SaveToString, SaveToJson, Simulation::Save, ToJson and
//     SaveText write the same bytes;
//   * a save does not modify the deck, and two saves give the same bytes
//     (there is no save counter);
//   * a version 1 deck loads as before and saves as version 2;
//   * what a save writes reads back (decks that only a save through version 2
//     exercises: an adsorbent price, which a fresh deck leaves unset, a
//     degradation mechanism with LHHW adsorption terms in two denominators,
//     and surface diffusion).

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

namespace fs = std::filesystem;

const fs::path kDecks = fs::current_path() / ".." / "examples" / "decks";

// The file's text with LF line ends: the savers write in text mode, so a
// Windows file has CRLF.
std::string ReadText(const fs::path& p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  std::string text = ss.str();
  text.erase(std::remove(text.begin(), text.end(), '\r'), text.end());
  return text;
}

bool IsVersion2(const std::string& text) {
  return text.find("\"format\": \"skarstrom-deck\"") != std::string::npos &&
         text.find("\"format_version\": " + std::to_string(kDeckFormatVersion)) != std::string::npos;
}

// The text, its load and a second save are the same bytes.
void ExpectReadsBack(const std::string& text) {
  ASSERT_TRUE(IsVersion2(text));
  UserData read;
  ASSERT_NO_THROW(LoadDeck(read, text));
  EXPECT_EQ(SaveDeck(read), text);
}

}  // namespace

TEST(DeckSave, EverySavePathWritesTheSameVersion2Bytes) {
  const fs::path file = kDecks / "Perez2019_D1.json";
  Simulation sim = Simulation::FromFile(file.string());
  const std::string text = SaveDeck(sim.Data());
  ASSERT_TRUE(IsVersion2(text));
  EXPECT_EQ(sim.SaveText(), text);
  EXPECT_EQ(sim.ToJson(), text);
  std::string s;
  SaveToString(sim.Data(), s);
  EXPECT_EQ(s, text);
  EXPECT_EQ(SaveDeckV2(sim.Data()), text);  // the former name

  const fs::path dir = fs::temp_directory_path() / "adsim_deck_save";
  fs::create_directories(dir);
  SaveToJson(sim.Data(), (dir / "a.json").string());
  sim.Save((dir / "b.json").string());
  EXPECT_EQ(ReadText(dir / "a.json"), text);
  EXPECT_EQ(ReadText(dir / "b.json"), text);
  // A file that cannot be written throws.
  EXPECT_THROW(SaveToJson(sim.Data(), (dir / "missing" / "c.json").string()), std::runtime_error);
  EXPECT_THROW(sim.Save((dir / "missing" / "c.json").string()), std::runtime_error);
  std::error_code ec;
  fs::remove_all(dir, ec);
}

TEST(DeckSave, ASaveDoesNotModifyTheDeckAndHasNoCounter) {
  UserData d;
  LoadFromJson(d, (kDecks / "Perez2019_D1.json").string());
  const std::string before = test::V1DeckText(d);  // every member
  const std::string first = SaveDeck(d);
  std::string second;
  SaveToString(d, second);
  EXPECT_EQ(test::V1DeckText(d), before) << "the save changed the deck";
  EXPECT_EQ(second, first) << "two saves differ";
  EXPECT_EQ(first.find("\"Version\""), std::string::npos);
  EXPECT_EQ(first.find("sim_version"), std::string::npos);
}

// The save counter of a version 1 file is read and dropped: decks that
// differ only in it load to the same deck.
TEST(DeckSave, TheVersion1SaveCounterIsDropped) {
  const std::string v1 = ReadText(kDecks / "Perez2019_D1.json");
  const std::string field = "\"Version\": 3";
  const auto at = v1.find(field);
  ASSERT_NE(at, std::string::npos);
  std::string other = v1;
  other.replace(at, field.size(), "\"Version\": 41");
  UserData a, b;
  LoadDeck(a, v1);
  LoadDeck(b, other);
  EXPECT_EQ(SaveDeck(a), SaveDeck(b));
  EXPECT_EQ(test::V1DeckText(a), test::V1DeckText(b));
}

TEST(DeckSave, EveryExampleDeckSavesAndReadsBack) {
  size_t decks = 0;
  for (const auto& e : fs::directory_iterator(kDecks)) {
    if (e.path().extension() != ".json") continue;
    SCOPED_TRACE(e.path().filename().string());
    ++decks;
    Simulation sim = Simulation::FromFile(e.path().string());
    // The first save already reads back to its own bytes: the version 1 import
    // and the version 2 load make the same fix-ups.
    ExpectReadsBack(sim.SaveText());
    // The same without the evaluation Simulation::Load adds.
    UserData raw;
    ASSERT_NO_THROW(LoadDeck(raw, ReadText(e.path())));
    ExpectReadsBack(SaveDeck(raw));
  }
  EXPECT_GE(decks, 60u);
}

// What a version 1 archive can hold that a version 2 file cannot: each is
// brought to one form by the import, so the first save reads back to its own
// bytes.
TEST(DeckSave, AVersion1ImportMakesTheFixUpsOfAVersion2Load) {
  UserData d;
  LoadDeck(d, ReadText(kDecks / "Illustrative_DAC_Breakthrough.json"));
  const std::string component = d.fluid.components_.at(0);
  const AdsorbentID used = d.bed.layers_.layers_.at(0).composition_.begin()->first;

  // Heat capacities and the adsorbent's entries of a component left out, and
  // entries of a component the fluid does not hold.
  d.fluid.adsorbed_heat_capacity_.clear();
  d.fluid.gas_heat_capacity_.erase(component);
  auto& source = d.adsorbent_directory.Get(used).adsorption_source_;
  source.RemoveComponent(component);
  source.heat_of_adsorption_["Argon"] = 1.0e4;
  // A user variable whose formula is a plain number (its value out of date).
  build::AddVariable(d, "plain", "time", "60.0", "");
  d.variable_registry.Find("plain")->value = 1.0;

  UserData read;
  DeckLoadReport report;
  ASSERT_NO_THROW(LoadDeck(read, test::V1DeckText(d), &report));
  EXPECT_EQ(report.source_format_version, 1);
  EXPECT_EQ(report.notes.size(), 2u);  // values added, entries removed
  EXPECT_EQ(read.fluid.adsorbed_heat_capacity_.size(), read.fluid.components_.size());
  EXPECT_EQ(read.fluid.gas_heat_capacity_.count(component), 1u);
  const auto& fixed = read.adsorbent_directory.Get(used).adsorption_source_;
  EXPECT_EQ(fixed.heat_of_adsorption_.count("Argon"), 0u);
  EXPECT_EQ(fixed.heat_of_adsorption_.count(component), 1u);
  EXPECT_EQ(fixed.mass_transfer_models_.count(component), 1u);
  EXPECT_EQ(read.variable_registry.Find("plain")->value, 60.0);
  EXPECT_TRUE(read.variable_registry.Find("plain")->value_expr.empty());
  ExpectReadsBack(SaveDeck(read));
}

// The connections are saved in the order of their pair ids, which a version 2
// file does not hold: a load of either format numbers them 1..N in the order
// their first endpoint appears.
TEST(DeckSave, AVersion1ImportNumbersTheConnectionPairsInOrder) {
  UserData d;
  build::AddComponent(d, "Nitrogen");
  std::vector<size_t> ends;
  for (const char* name : {"A", "B", "C", "D"}) {
    const size_t step = build::AddStep(d, name);
    build::SetFlowBoundary(d, step, "top", "inlet");
    ends.push_back(build::AddValveStream(d, step, "top", "Link", "constant"));
  }
  // The later steps first: they get the lower pair id.
  build::Connect(d, ends[2], ends[3]);
  build::Connect(d, ends[0], ends[1]);
  d.EvaluateAllExpressions();
  UserData read;
  ASSERT_NO_THROW(LoadDeck(read, test::V1DeckText(d)));
  ASSERT_EQ(GetConnectedEndpoints(read.cycle.step_list_).size(), 2u);
  ExpectReadsBack(SaveDeck(read));
}

// A fresh deck leaves an adsorbent's price unset (NaN): the reader must still
// find its place in a file that sets it.
TEST(DeckSave, AnAdsorbentPriceReadsBack) {
  UserData d;
  build::AddComponent(d, "CarbonDioxide");
  const AdsorbentID a = build::AddAdsorbent(d, "13X");
  const AdsorbentID b = build::AddAdsorbent(d, "Unpriced");
  d.cost_estimator.adsorbent_cost_per_kg[a] = 4.0e5;
  d.EvaluateAllExpressions();
  const std::string text = SaveDeck(d);
  ASSERT_NE(text.find("\"cost_per_kg\": \"4e+05\""), std::string::npos) << text;
  UserData read;
  ASSERT_NO_THROW(LoadDeck(read, text));
  EXPECT_EQ(read.cost_estimator.adsorbent_cost_per_kg.at(a), 4.0e5);
  const auto it = read.cost_estimator.adsorbent_cost_per_kg.find(b);
  EXPECT_TRUE(it == read.cost_estimator.adsorbent_cost_per_kg.end() || std::isnan(it->second));
  EXPECT_EQ(SaveDeck(read), text);
}

// A degradation mechanism of the LHHW kind with an adsorption term in each
// of two denominators.
TEST(DeckSave, DegradationLhhwTermsReadBack) {
  UserData d;
  for (const char* c : {"CarbonDioxide", "Nitrogen", "Oxygen"}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  const std::size_t lhhw = build::AddDegradationMechanism(d, ads, "Site", "*", "lhhw");
  build::SetDegradationOrders(d, ads, lhhw, {{"Oxygen", 0.5}});
  std::string err;
  size_t k = 0, j = 0;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(d, ads, lhhw, 1, j, err)) << err;
  ASSERT_TRUE(AddDegradationDenominator(d, ads, lhhw, k, err)) << err;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(d, ads, lhhw, k, j, err)) << err;
  d.EvaluateAllExpressions();
  const std::string text = SaveDeck(d);
  ExpectReadsBack(text);
}

// Surface diffusion in parallel with the macropore term: the switch and its
// two values.
TEST(DeckSave, SurfaceDiffusionReadsBack) {
  UserData d;
  build::AddComponent(d, "CarbonDioxide");
  const AdsorbentID a = build::AddAdsorbent(d, "AC");
  build::SetIsotherm(d, a, "henry", {"CarbonDioxide"});
  build::SetRateModel(d, a, "CarbonDioxide", "ldf", "macropore");
  const std::string head = "adsorbent[AC].kinetics[CarbonDioxide].";
  {
    ParameterRegistry reg(d);
    reg.Get(head + "resistances.surface").SetText("true");
  }
  {
    ParameterRegistry reg(d);
    reg.Get(head + "surface_diffusivity").SetText("2e-9 [m2/s]");
    reg.Get(head + "surface_activation_energy").SetText("15 [kJ/mol]");
  }
  d.EvaluateAllExpressions();
  const std::string text = SaveDeck(d);
  ExpectReadsBack(text);
  UserData read;
  LoadDeck(read, text);
  ParameterRegistry reg(read);
  EXPECT_EQ(reg.Get(head + "resistances.surface").GetValue(), 1.0);
  EXPECT_DOUBLE_EQ(reg.Get(head + "surface_diffusivity").GetValue(), 2e-9);
  EXPECT_EQ(reg.Get(head + "surface_diffusivity").GetText(), ParameterRegistry(d).Get(head + "surface_diffusivity").GetText());
  EXPECT_DOUBLE_EQ(reg.Get(head + "surface_activation_energy").GetValue(), 1.5e4);
}

}  // namespace adsim
