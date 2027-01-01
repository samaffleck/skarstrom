/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Reading deck file format version 2 (LoadDeck, ReadDeckFileV2) and the
// format detection in front of it.
//
// Round trip, on every example deck and every cycle template: load version 1,
// write version 2, load it with LoadDeck. The deck read back must equal the
// version 1 deck (both loads make the same fix-ups): the same registry
// entries with the same text and the same value, the same structure (the
// deck view), the same bytes when written again, and, on a few
// short decks, bit-identical run results. Then every class of error gives its
// message and the JSON pointer of the value at fault, and the migration
// fixtures (test/deck_formats/vN) read as their committed expectations.
//
// Run with ADSIM_UPDATE_DECK_FORMAT_FIXTURES=1 (from core/) to rewrite the
// fixtures' expectations.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/stringbuffer.h>
#include <cereal/external/rapidjson/writer.h>

#include "adsim/equations/mass_transfer_model.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
namespace fs = std::filesystem;

const fs::path kExamples = fs::current_path() / ".." / "examples" / "decks";
const fs::path kCycles = fs::current_path() / ".." / "data" / "cycles";
const fs::path kFixtures = fs::current_path() / "test" / "deck_formats";

std::string ReadText(const fs::path& p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::vector<fs::path> JsonFiles(const fs::path& dir) {
  std::vector<fs::path> out;
  for (const auto& e : fs::directory_iterator(dir))
    if (e.path().extension() == ".json") out.push_back(e.path());
  std::sort(out.begin(), out.end());
  return out;
}

// A version 1 archive (the string root), as earlier engines saved.
std::string SaveV1(UserData& d) { return test::V1DeckText(d, "simulation"); }

bool PlainNumber(const std::string& text) {
  const char* begin = text.c_str();
  char* end = nullptr;
  std::strtod(begin, &end);
  if (end == begin) return false;
  while (*end == ' ') ++end;
  return *end == '\0';
}

// The registries of `a` and `b` list the same entries with the same values;
// a formula or a quantity keeps its text (a plain number may change its text
// to the shortest form of the same double).
void ExpectSameRegistry(UserData& a, UserData& b) {
  ParameterRegistry ra(a), rb(b);
  ASSERT_EQ(ra.Size(), rb.Size());
  for (size_t i = 0; i < ra.Size(); ++i) {
    const Parameter& x = ra.All()[i];
    const Parameter& y = rb.All()[i];
    ASSERT_EQ(x.Path(), y.Path());
    ASSERT_EQ(x.Info().kind, y.Info().kind) << x.Path();
    if (x.Info().kind == ParameterKind::String) {
      EXPECT_EQ(x.GetText(), y.GetText()) << x.Path();
      continue;
    }
    const double u = x.GetValue(), v = y.GetValue();
    EXPECT_TRUE(u == v || (std::isnan(u) && std::isnan(v))) << x.Path() << ": " << u << " read back as " << v;
    if (x.Info().kind == ParameterKind::Expression && !PlainNumber(x.GetText()))
      EXPECT_EQ(x.GetText(), y.GetText()) << x.Path();
  }
}

// The first place where two deck views differ, "" when they are the same. A
// number text compares by its double ("8e+03" is "8000"): version 2 writes
// the shortest text of each number.
std::string FirstDifference(const rj::Value& a, const rj::Value& b, const std::string& at) {
  if (a.IsString() && b.IsString()) {
    const std::string x = a.GetString(), y = b.GetString();
    if (x == y) return {};
    if (PlainNumber(x) && PlainNumber(y) && std::strtod(x.c_str(), nullptr) == std::strtod(y.c_str(), nullptr)) return {};
    return at + ": \"" + x + "\" / \"" + y + "\"";
  }
  if (a.GetType() != b.GetType()) return at + ": the types differ";
  if (a.IsObject()) {
    if (a.MemberCount() != b.MemberCount()) return at + ": the keys differ";
    for (auto it = a.MemberBegin(); it != a.MemberEnd(); ++it) {
      const auto m = b.FindMember(it->name);
      if (m == b.MemberEnd()) return at + "/" + it->name.GetString() + ": missing";
      const std::string d = FirstDifference(it->value, m->value, at + "/" + it->name.GetString());
      if (!d.empty()) return d;
    }
    return {};
  }
  if (a.IsArray()) {
    if (a.Size() != b.Size()) return at + ": the lengths differ";
    for (rj::SizeType i = 0; i < a.Size(); ++i) {
      const std::string d = FirstDifference(a[i], b[i], at + "/" + std::to_string(i));
      if (!d.empty()) return d;
    }
    return {};
  }
  return a == b ? std::string() : at + ": the values differ";
}

std::string ViewDifference(UserData& a, UserData& b) {
  rj::Document x, y;
  x.Parse<rj::kParseFullPrecisionFlag>(DeckView(a).c_str());
  y.Parse<rj::kParseFullPrecisionFlag>(DeckView(b).c_str());
  return FirstDifference(x, y, "");
}

// Every check of the round trip of the version 1 deck text `v1`.
void CheckRoundTrip(const std::string& name, const std::string& v1) {
  SCOPED_TRACE(name);
  UserData raw;
  LoadDeck(raw, v1);
  const std::string text = SaveDeckV2(raw);

  UserData read;
  DeckLoadReport report;
  ASSERT_NO_THROW(LoadDeck(read, text, &report));
  EXPECT_EQ(report.source_format_version, kDeckFormatVersion);
  EXPECT_TRUE(report.notes.empty()) << report.notes.front();

  UserData ref;
  LoadDeck(ref, v1);
  ExpectSameRegistry(ref, read);
  // The structure: components, adsorbents, layers, steps, endpoints,
  // connections, KPI endpoints, reactions, degradation and datasets, with
  // their ids, names and kinds.
  EXPECT_EQ(ViewDifference(ref, read), "");
  EXPECT_EQ(ref.fluid.components_, read.fluid.components_);
  EXPECT_EQ(ref.exp_data_.GetAllData().size(), read.exp_data_.GetAllData().size());
  for (size_t i = 0; i < ref.exp_data_.GetAllData().size() && i < read.exp_data_.GetAllData().size(); ++i) {
    const XYData& a = ref.exp_data_.GetAllData()[i];
    const XYData& b = read.exp_data_.GetAllData()[i];
    EXPECT_EQ(a.name, b.name);
    EXPECT_EQ(a.x, b.x);
    EXPECT_EQ(a.y, b.y);
    EXPECT_EQ(a.observable.kind, b.observable.kind);
    EXPECT_EQ(a.observable.uncertainty, b.observable.uncertainty);
  }
  EXPECT_EQ(ref.sensitivity_study.inputs.size(), read.sensitivity_study.inputs.size());
  EXPECT_EQ(ref.sensitivity_study.outputs, read.sensitivity_study.outputs);
  EXPECT_EQ(ref.sensitivity_study.policy.settings, read.sensitivity_study.policy.settings);

  // The file reads back to its own bytes.
  EXPECT_EQ(SaveDeckV2(read), text);
}

TEST(DeckFormatV2Reader, EveryExampleDeckRoundTrips) {
  const auto decks = JsonFiles(kExamples);
  ASSERT_GE(decks.size(), 30u);
  for (const auto& path : decks) CheckRoundTrip(path.stem().string(), ReadText(path));
  for (const auto& path : JsonFiles(kFixtures / "v1")) CheckRoundTrip("v1 " + path.stem().string(), ReadText(path));
}

// A cycle template (data/cycles) is a cycle archive: it is put in a deck with
// its components, then the deck goes round.
TEST(DeckFormatV2Reader, EveryCycleTemplateRoundTrips) {
  const auto templates = JsonFiles(kCycles);
  ASSERT_GE(templates.size(), 3u);
  for (const auto& path : templates) {
    SCOPED_TRACE(path.filename().string());
    UserData d;
    LoadCycleFromJSON(path.string(), d.cycle);
    std::vector<std::string> components;
    for (auto& h : d.cycle.Endpoints()) {
      const ExpressionMap& y = h.stream ? h.stream->mole_fraction : h.pressure->mole_fraction_;
      for (const auto& [c, v] : y)
        if (std::find(components.begin(), components.end(), c) == components.end()) components.push_back(c);
    }
    std::sort(components.begin(), components.end());
    for (const auto& c : components) build::AddComponent(d, c);
    d.EvaluateAllExpressions();
    CheckRoundTrip(path.stem().string(), SaveV1(d));
  }
}

// The deck of the writer's reaction and degradation test: every reaction rate
// kind, LHHW denominators and terms, a Thiele effectiveness, every
// degradation kind with orders and an initial activity, variables.
std::string ReactionDeck() {
  UserData d;
  for (const char* c : {"Methane", "Water", "CarbonMonoxide", "Hydrogen", "CarbonDioxide", "Oxygen"})
    build::AddComponent(d, c);
  const AdsorbentID cat = build::AddAdsorbent(d, "Ni catalyst");
  const std::map<std::string, double> smr{{"Methane", -1}, {"Water", -1}, {"CarbonMonoxide", 1}, {"Hydrogen", 3}};
  const std::map<std::string, double> wgs{{"CarbonMonoxide", -1}, {"Water", -1}, {"CarbonDioxide", 1}, {"Hydrogen", 1}};
  build::AddReaction(d, cat, "power", smr, "power_law");
  const ReactionID rev = build::AddReaction(d, cat, "reversible", wgs, "reversible_power_law");
  build::SetReactionBasis(d, cat, rev, "concentration");
  const ReactionID lhhw = build::AddReaction(d, cat, "lhhw", smr, "lhhw");
  build::AddAdsorptionTerm(d, cat, lhhw);
  build::AddDenominator(d, cat, lhhw);
  build::AddAdsorptionTerm(d, cat, lhhw, 2);
  build::SetEffectiveness(d, cat, lhhw, "thiele", "Methane");
  build::AddReaction(d, cat, "expression", wgs, "expression");
  const AdsorbentID amine = build::AddAdsorbent(d, "Amine");
  const std::size_t power = build::AddDegradationMechanism(d, amine, "Oxidative", "CarbonDioxide", "power_law");
  build::SetDegradationOrders(d, amine, power, {{"Oxygen", 1.0}});
  build::AddDegradationMechanism(d, amine, "Site", "*", "lhhw");
  build::AddDegradationMechanism(d, amine, "Formula", "Methane", "expression");
  build::SetInitialActivity(d, amine, "*", 0.95);
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{cat, 0.5}, {amine, 0.5}});
  const size_t step = build::AddStep(d, "Feed");
  build::SetPressureBoundary(d, step, "bottom", "inlet", "constant");
  build::AddVariable(d, "k_ref", "inverse_time", "", "");
  build::AddVariable(d, "k_half", "inverse_time", "k_ref / 2", "");
  d.EvaluateAllExpressions();
  return SaveV1(d);
}

TEST(DeckFormatV2Reader, ReactionsAndDegradationRoundTrip) { CheckRoundTrip("reactions", ReactionDeck()); }

// A liquid deck with a user component (no example deck has one).
TEST(DeckFormatV2Reader, UserComponentRoundTrips) {
  UserData d;
  ParameterRegistry(d).Get("fluid.phase").SetText("liquid");
  build::AddComponent(d, "Water");
  build::DefineUserComponent(d, "PFOA", 0.41407, "C8HF15O2", 0.0, 4.9e-10);
  build::DefineUserComponent(d, "Solute2", 0.2, "", 1.5e-4, 0.0);
  const AdsorbentID gac = build::AddAdsorbent(d, "GAC");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{gac, 1.0}});
  const size_t step = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, step, "bottom", "inlet");
  build::AddStream(d, step, "bottom", "Feed", "volumetric_flow", "constant");
  build::SetPressureBoundary(d, step, "top", "outlet", "constant");
  d.EvaluateAllExpressions();
  CheckRoundTrip("user component", SaveV1(d));
}

// Surface diffusion (no example deck has it on): the switch and its leaves,
// at values other than the defaults, on the fast site of every macropore
// term and on the slow site of a dual-rate model.
TEST(DeckFormatV2Reader, SurfaceDiffusionRoundTrips) {
  UserData d;
  LoadDeck(d, ReadText(kExamples / "Illustrative_Diluted_Bed.json"));
  int switched = 0;
  std::string err;
  for (auto& [id, ads] : d.adsorbent_directory.GetAll())
    for (auto& [c, m] : ads.adsorption_source_.mass_transfer_models_) {
      const auto* g = m ? dynamic_cast<const MassTransferCoefficientSeriesResistance*>(m->mtc_model_.get()) : nullptr;
      if (!g || !g->Enabled("macropore")) continue;
      ASSERT_TRUE(SetMassTransferResistance(d, id, c, MassTransferSite::Fast, "surface", true, err)) << err;
      ASSERT_TRUE(SetCapacityFactorMode(d, id, c, MassTransferSite::Fast, CapacityFactorMode::SLOPE, err)) << err;
      ++switched;
    }
  ASSERT_GT(switched, 0);
  // A dual-rate model with surface diffusion on both sites.
  build::AddComponent(d, "Methane");
  const AdsorbentID ac = build::AddAdsorbent(d, "AC");
  build::SetIsotherm(d, ac, "henry", {"Methane"});
  build::SetRateModel(d, ac, "Methane", "dual_rate_ldf", "macropore");
  for (MassTransferSite site : {MassTransferSite::Fast, MassTransferSite::Slow}) {
    ASSERT_TRUE(SetMassTransferResistance(d, ac, "Methane", site, "macropore", true, err)) << err;
    ASSERT_TRUE(SetMassTransferResistance(d, ac, "Methane", site, "surface", true, err)) << err;
    ASSERT_TRUE(SetCapacityFactorMode(d, ac, "Methane", site, CapacityFactorMode::SLOPE, err)) << err;
  }
  ParameterRegistry reg(d);
  int leaves = 0;
  double next = 2e-9;
  for (auto& p : reg.All()) {
    const std::string& path = p.Path();
    if (path.find("surface_diffusivity") != std::string::npos) p.SetValue(next), next *= 1.5, ++leaves;
    else if (path.find("surface_activation_energy") != std::string::npos) p.SetValue(1.5e4), ++leaves;
  }
  EXPECT_GE(leaves, 2 * (switched + 2));
  d.EvaluateAllExpressions();
  const std::string v1 = SaveV1(d);
  CheckRoundTrip("surface diffusion", v1);

  // The values themselves come back from the version 2 text.
  UserData read;
  LoadDeck(read, SaveDeckV2(d));
  read.EvaluateAllExpressions();
  ParameterRegistry back(read);
  int found = 0;
  for (const auto& p : reg.All())
    if (p.Path().find("surface") != std::string::npos) {
      const Parameter* q = back.Find(p.Path());
      ASSERT_NE(q, nullptr) << p.Path();
      EXPECT_EQ(q->GetValue(), p.GetValue()) << p.Path();
      ++found;
    }
  EXPECT_GE(found, leaves);
}

// Ids that are not 1..N and an order that is not the id order are kept, and
// the counters are the largest ids.
TEST(DeckFormatV2Reader, IdsAreKeptAndCountersDerived) {
  UserData d;
  build::AddComponent(d, "Nitrogen");
  const AdsorbentID a1 = build::AddAdsorbent(d, "A");
  const AdsorbentID a2 = build::AddAdsorbent(d, "B");
  d.RemoveAdsorbent(a1);
  const size_t l1 = build::AddLayer(d, "L1");
  const size_t l2 = build::AddLayer(d, "L2");
  const size_t l3 = build::AddLayer(d, "L3");
  build::SetLayerComposition(d, l3, {{a2, 1.0}});
  build::SetLayerComposition(d, l2, {{a2, 1.0}});
  d.bed.layers_.Remove(l1);
  d.bed.layers_.Swap(l2, l3);  // l3 below l2
  const size_t s1 = build::AddStep(d, "One");
  const size_t s2 = build::AddStep(d, "Two");
  build::SetPressureBoundary(d, s2, "bottom", "inlet", "constant");
  build::SetPressureBoundary(d, s1, "top", "outlet", "linear");
  d.EvaluateAllExpressions();
  const std::string text = SaveDeckV2(d);
  UserData read;
  LoadDeck(read, text);
  EXPECT_EQ(SaveDeckV2(read), text);
  ASSERT_EQ(read.bed.layers_.layers_.size(), 2u);
  EXPECT_EQ(read.bed.layers_.layers_[0].id_, l3);
  EXPECT_EQ(read.bed.layers_.layers_[1].id_, l2);
  EXPECT_TRUE(read.adsorbent_directory.Contains(a2));
  EXPECT_FALSE(read.adsorbent_directory.Contains(a1));
  // A new object gets the largest id + 1.
  EXPECT_EQ(build::AddAdsorbent(read, "C"), a2 + 1);
  EXPECT_EQ(build::AddLayer(read, "L4"), l3 + 1);
}

// ---- run results ------------------------------------------------------------------

// A short run of the version 1 deck and of its version 2 text give the same
// numbers, bit for bit.
void CheckSameRun(const std::string& deck, int cells) {
  SCOPED_TRACE(deck);
  const std::string v1 = ReadText(kFixtures / "v1" / (deck + ".json"));
  auto shorten = [&](UserData& d) {
    ParameterRegistry reg(d);
    for (auto& p : reg.All())
      if (p.Path().size() > 6 && p.Path().compare(p.Path().size() - 6, 6, ".cells") == 0) p.SetValue(cells);
    reg.Get("css.min_cycles").SetValue(1);
    d.EvaluateAllExpressions();
  };
  UserData a;
  LoadDeck(a, v1);
  UserData b;
  LoadDeck(b, SaveDeckV2(a));
  shorten(a);
  shorten(b);
  Simulation sa, sb;
  sa.SetData(std::move(a));
  sb.SetData(std::move(b));
  RunOptions options;
  options.cycles = 2;
  const RunResult ra = sa.Run(options);
  const RunResult rb = sb.Run(options);
  ASSERT_EQ(ra.status, rb.status) << ra.message << " / " << rb.message;
  ASSERT_NE(ra.status, RunStatus::Failed) << ra.message;
  EXPECT_GE(ra.cycles_run, 1);
  ASSERT_TRUE(sa.HasFinalState() && sb.HasFinalState());
  EXPECT_EQ(sa.FinalState().y, sb.FinalState().y);
  EXPECT_EQ(sa.FinalState().yp, sb.FinalState().yp);
  const auto ka = sa.KPIs(), kb = sb.KPIs();
  ASSERT_EQ(ka.size(), kb.size());
  auto same = [](double x, double y) { return x == y || (std::isnan(x) && std::isnan(y)); };
  for (size_t i = 0; i < ka.size(); ++i) {
    EXPECT_TRUE(same(ka[i].purity, kb[i].purity)) << i;
    EXPECT_TRUE(same(ka[i].recovery, kb[i].recovery)) << i;
    EXPECT_TRUE(same(ka[i].productivity_mass, kb[i].productivity_mass)) << i;
    EXPECT_TRUE(same(ka[i].energy_consumption, kb[i].energy_consumption)) << i;
  }
}

TEST(DeckFormatV2Reader, ShortRunsAreBitIdentical) {
  CheckSameRun("Perez2019_D1", 10);              // connections, valves, KPIs
  CheckSameRun("Arora2021_LiLSX_PSA", 10);       // the fix-ups: adsorbed heat capacities
  CheckSameRun("Illustrative_Diluted_Bed", 10);  // a diluted bed, measured data
  CheckSameRun("Illustrative_DAC_TVSA_Degradation", 10);  // degradation, heating medium
}

// The load time of the largest version 1 fixture, version 1 against version 2
// (printed; the version 2 load must not be slower by more than a few times).
TEST(DeckFormatV2Reader, LoadTimeOfTheLargestDeck) {
  fs::path largest;
  for (const auto& p : JsonFiles(kFixtures / "v1"))
    if (largest.empty() || fs::file_size(p) > fs::file_size(largest)) largest = p;
  const std::string v1 = ReadText(largest);
  UserData d;
  LoadDeck(d, v1);
  const std::string v2 = SaveDeckV2(d);
  auto time = [](const std::string& text) {
    const int n = 10;
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < n; ++i) {
      UserData x;
      LoadDeck(x, text);
    }
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / n;
  };
  time(v2);  // warm up
  const double t1 = time(v1), t2 = time(v2);
  std::printf("[ timing ] %s: version 1 %.2f ms (%zu bytes), version 2 %.2f ms (%zu bytes)\n",
              largest.stem().string().c_str(), t1, v1.size(), t2, v2.size());
  EXPECT_LT(t2, 20.0 * t1 + 50.0);
}

// ---- detection and errors -------------------------------------------------------------

std::string Perez() {
  UserData d;
  LoadDeck(d, ReadText(kExamples / "Perez2019_D1.json"));
  return SaveDeckV2(d);
}

std::string Edit(const std::string& text, const std::function<void(rj::Document&)>& edit) {
  rj::Document doc;
  doc.Parse<rj::kParseFullPrecisionFlag>(text.c_str());
  edit(doc);
  rj::StringBuffer out;
  rj::Writer<rj::StringBuffer> w(out);
  doc.Accept(w);
  return out.GetString();
}

// The error of loading `text`: its pointer and message. The deck it was
// loaded into is unchanged.
struct Failure {
  std::string pointer, message;
};
Failure Load(const std::string& text) {
  UserData d;
  LoadDeck(d, ReadText(kExamples / "Perez2019_D1.json"));
  const std::string before = SaveV1(d);
  Failure f;
  try {
    LoadDeck(d, text);
    f.message = "(loaded)";
  } catch (const DeckLoadError& e) {
    f.pointer = e.Pointer();
    f.message = e.what();
  } catch (const std::exception& e) {
    f.pointer = "(not a DeckLoadError)";
    f.message = e.what();
  }
  EXPECT_EQ(SaveV1(d), before) << "a failed load changed the deck";
  return f;
}

bool Has(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }

TEST(DeckFormatV2Reader, DetectsTheFormat) {
  const std::string v1 = ReadText(kFixtures / "v1" / "Perez2019_D1.json");
  DeckLoadReport report;
  UserData d;
  LoadDeck(d, v1, &report);
  EXPECT_EQ(report.source_format_version, 1);
  EXPECT_TRUE(report.notes.empty());
  // The string root of SaveToString.
  std::string string_root = SaveV1(d);
  UserData e;
  LoadDeck(e, string_root, &report);
  EXPECT_EQ(report.source_format_version, 1);
  EXPECT_EQ(SaveV1(e), string_root);
  // Version 2.
  LoadDeck(e, Perez(), &report);
  EXPECT_EQ(report.source_format_version, kDeckFormatVersion);
  // LoadDeckFlexible and LoadFromString read both.
  UserData f;
  LoadDeckFlexible(f, Perez());
  EXPECT_EQ(SaveDeckV2(f), Perez());
}

TEST(DeckFormatV2Reader, RefusesWhatIsNotADeck) {
  for (const char* text : {"", "   ", "not json", "[1, 2]", "{}", "{\"value0\": {}, \"extra\": 1}", "{\"title\": \"x\"}"}) {
    SCOPED_TRACE(text);
    const Failure f = Load(text);
    EXPECT_TRUE(Has(f.message, "not a Skarstrom deck")) << f.message;
    EXPECT_EQ(f.pointer, "");
  }
  const Failure f = Load("{\"format\": \"something-else\", \"format_version\": 2}");
  EXPECT_TRUE(Has(f.message, "not a Skarstrom deck")) << f.message;
  EXPECT_EQ(f.pointer, "/format");
}

TEST(DeckFormatV2Reader, RefusesANewerFormat) {
  const Failure f = Load(Edit(Perez(), [](rj::Document& d) { d["format_version"].SetInt(kDeckFormatVersion + 1); }));
  EXPECT_EQ(f.message, "this deck was saved by a newer Skarstrom (format " + std::to_string(kDeckFormatVersion + 1) +
                           "); this engine reads formats up to " + std::to_string(kDeckFormatVersion));
  EXPECT_EQ(f.pointer, "/format_version");
}

TEST(DeckFormatV2Reader, RefusesAnUnknownKey) {
  Failure f = Load(Edit(Perez(), [](rj::Document& d) {
    d["layers"][0].AddMember("bed_void_fractio", "0.4", d.GetAllocator());
  }));
  EXPECT_EQ(f.pointer, "/layers/0/bed_void_fractio");
  EXPECT_TRUE(Has(f.message, "unknown key \"bed_void_fractio\"")) << f.message;
  EXPECT_TRUE(Has(f.message, "did you mean \"bed_void_fraction\"")) << f.message;
  // At the root.
  f = Load(Edit(Perez(), [](rj::Document& d) { d.AddMember("setings", rj::Value(rj::kObjectType), d.GetAllocator()); }));
  EXPECT_EQ(f.pointer, "/setings");
  EXPECT_TRUE(Has(f.message, "did you mean \"settings\"")) << f.message;
  // A value of an inactive variant: the step fraction in time mode.
  f = Load(Edit(Perez(), [](rj::Document& d) {
    d["cycle"]["steps"][0].AddMember("fraction", "0.5", d.GetAllocator());
  }));
  EXPECT_EQ(f.pointer, "/cycle/steps/0/fraction");
  EXPECT_TRUE(Has(f.message, "unknown key")) << f.message;
}

// In a dataset and its observable.
TEST(DeckFormatV2Reader, RefusesAnUnknownKeyInADataset) {
  UserData d;
  LoadDeck(d, ReadText(kExamples / "Illustrative_Diluted_Bed.json"));
  const std::string text = SaveDeckV2(d);
  Failure f = Load(Edit(text, [](rj::Document& doc) {
    doc["experimental_data"][0]["observable"].AddMember("wieght", 2.0, doc.GetAllocator());
  }));
  EXPECT_EQ(f.pointer, "/experimental_data/0/observable/wieght");
  EXPECT_TRUE(Has(f.message, "did you mean \"weight\"")) << f.message;
  f = Load(Edit(text, [](rj::Document& doc) { doc["experimental_data"][0]["y"].PopBack(); }));
  EXPECT_EQ(f.pointer, "/experimental_data/0/y");
  EXPECT_TRUE(Has(f.message, "different lengths")) << f.message;
}

TEST(DeckFormatV2Reader, RefusesAnUnknownKind) {
  Failure f = Load(Edit(Perez(), [](rj::Document& d) { d["layers"][0]["dispersion"]["kind"].SetString("bogus"); }));
  EXPECT_EQ(f.pointer, "/layers/0/dispersion/kind");
  EXPECT_TRUE(Has(f.message, "bogus") && Has(f.message, "ruthven")) << f.message;
  f = Load(Edit(Perez(), [](rj::Document& d) { d["cycle"]["steps"][0]["bottom"]["kind"].SetString("open"); }));
  EXPECT_EQ(f.pointer, "/cycle/steps/0/bottom/kind");
  EXPECT_TRUE(Has(f.message, "unknown bed end kind 'open'")) << f.message;
  // A choice.
  f = Load(Edit(Perez(), [](rj::Document& d) { d["layers"][0]["momentum_model"].SetString("darcy"); }));
  EXPECT_EQ(f.pointer, "/layers/0/momentum_model");
  EXPECT_TRUE(Has(f.message, "unknown choice 'darcy'") && Has(f.message, "kozeny_carman")) << f.message;
}

TEST(DeckFormatV2Reader, RefusesABadReference) {
  Failure f = Load(Edit(Perez(), [](rj::Document& d) { d["cycle"]["connections"][0]["endpoints"][1].SetInt(999); }));
  EXPECT_EQ(f.pointer, "/cycle/connections/0/endpoints/1");
  EXPECT_TRUE(Has(f.message, "no endpoint with id 999")) << f.message;
  f = Load(Edit(Perez(), [](rj::Document& d) {
    auto& m = d["layers"][0]["mass_fraction"];
    m.AddMember("7", "0", d.GetAllocator());
  }));
  EXPECT_EQ(f.pointer, "/layers/0/mass_fraction/7");
  EXPECT_TRUE(Has(f.message, "no adsorbent with id 7")) << f.message;
  f = Load(Edit(Perez(), [](rj::Document& d) {
    d["initial"]["y"].AddMember("Argon", "0", d.GetAllocator());
  }));
  EXPECT_EQ(f.pointer, "/initial/y/Argon");
  EXPECT_TRUE(Has(f.message, "not a component")) << f.message;
  f = Load(Edit(Perez(), [](rj::Document& d) { d["layers"][0]["id"].SetInt(0); }));
  EXPECT_EQ(f.pointer, "/layers/0/id");
  f = Load(Edit(Perez(), [](rj::Document& d) {
    d["cycle"]["steps"][1]["id"].SetInt(d["cycle"]["steps"][0]["id"].GetInt());
  }));
  EXPECT_EQ(f.pointer, "/cycle/steps/1/id");
  EXPECT_TRUE(Has(f.message, "a second step with id")) << f.message;
}

TEST(DeckFormatV2Reader, RefusesABadValue) {
  // An expression that does not evaluate.
  Failure f = Load(Edit(Perez(), [](rj::Document& d) { d["cycle"]["steps"][0]["time"].SetString("t_missing * 2"); }));
  EXPECT_EQ(f.pointer, "/cycle/steps/0/time");
  EXPECT_TRUE(Has(f.message, "'t_missing * 2'")) << f.message;
  // A quantity of the wrong dimension.
  f = Load(Edit(Perez(), [](rj::Document& d) { d["cycle"]["steps"][0]["time"].SetString("2 [bar]"); }));
  EXPECT_EQ(f.pointer, "/cycle/steps/0/time");
  // The wrong JSON type.
  f = Load(Edit(Perez(), [](rj::Document& d) { d["layers"][0]["cells"].SetString("80"); }));
  EXPECT_EQ(f.pointer, "/layers/0/cells");
  EXPECT_TRUE(Has(f.message, "expected an integer")) << f.message;
  f = Load(Edit(Perez(), [](rj::Document& d) { d["layers"][0]["length"].SetDouble(0.3); }));
  EXPECT_EQ(f.pointer, "/layers/0/length");
  EXPECT_TRUE(Has(f.message, "expected a text value")) << f.message;
}

// A value left out keeps the builder's default; the deck still reads.
TEST(DeckFormatV2Reader, ALeftOutValueKeepsItsDefault) {
  const std::string text = Edit(Perez(), [](rj::Document& d) { d["layers"][0].RemoveMember("particle_diameter"); });
  UserData d;
  ASSERT_NO_THROW(LoadDeck(d, text));
  ParameterRegistry reg(d);
  EXPECT_TRUE(std::isfinite(reg.Get("layer[1].particle_diameter").GetValue()));
}

// A formula of a user variable and a quantity with a unit read back as typed.
TEST(DeckFormatV2Reader, ExpressionsReadBackAsTyped) {
  UserData d;
  LoadDeck(d, ReadText(kExamples / "Perez2019_D1.json"));
  build::AddVariable(d, "t_feed", "time", "", "feed time");
  build::AddVariable(d, "t_half", "time", "t_feed / 2", "");
  ParameterRegistry reg(d);
  reg.Get("variable[t_feed]").SetValue(55.0);
  reg.Get("step[1].time").SetText("t_half");
  reg.Get("initial.temperature").SetText("25 [degC]");
  d.EvaluateAllExpressions();
  UserData read;
  LoadDeck(read, SaveDeckV2(d));
  ParameterRegistry r(read);
  EXPECT_EQ(r.Get("step[1].time").GetText(), "t_half");
  EXPECT_EQ(r.Get("step[1].time").GetValue(), 27.5);
  EXPECT_EQ(r.Get("initial.temperature").GetText(), "25 [degC]");
  EXPECT_EQ(r.Get("initial.temperature").GetValue(), 298.15);
  EXPECT_EQ(read.variable_registry.Find("t_half")->value_expr, "t_feed / 2");
  EXPECT_EQ(read.variable_registry.Find("t_feed")->description, "feed time");
}

// ---- migrations ---------------------------------------------------------------------

TEST(DeckFormatV2Reader, TheMigrationChainEndsAtTheCurrentFormat) {
  EXPECT_EQ(kDeckFormatVersion, kDeckFormatVersion2 + static_cast<int>(DeckMigrations().size()));
}

// The scheme of a deck text after a load, and the load's notes.
AdvectionScheme SchemeOf(const std::string& text, std::vector<std::string>* notes = nullptr) {
  UserData d;
  DeckLoadReport report;
  LoadDeck(d, text, &report);
  if (notes) *notes = report.notes;
  return d.settings.advection_scheme_;
}

// The default advection scheme is WENOScaled from format 3. A format 2
// document that leaves the scheme out was a WENO run and stays one; a stored
// scheme is never changed.
TEST(DeckFormatV2Reader, ALeftOutAdvectionSchemeKeepsTheDefaultOfItsFormat) {
  EXPECT_EQ(UserData{}.settings.advection_scheme_, AdvectionScheme::WENOScaled);
  std::vector<std::string> notes;

  // Format 3: the default of this engine, and nothing to report.
  EXPECT_EQ(SchemeOf(Edit(Perez(), [](rj::Document& d) { d["settings"].RemoveMember("advection_scheme"); }), &notes),
            AdvectionScheme::WENOScaled);
  EXPECT_TRUE(notes.empty());

  // Format 2, with the scheme or the whole section left out.
  const std::string no_scheme = Edit(Perez(), [](rj::Document& d) {
    d["format_version"].SetInt(2);
    d["settings"].RemoveMember("advection_scheme");
  });
  const std::string no_settings = Edit(Perez(), [](rj::Document& d) {
    d["format_version"].SetInt(2);
    d.RemoveMember("settings");
  });
  for (const auto& text : {no_scheme, no_settings}) {
    EXPECT_EQ(SchemeOf(text, &notes), AdvectionScheme::WENO);
    ASSERT_EQ(notes.size(), 1u);
    EXPECT_TRUE(Has(notes[0], "settings.advection_scheme")) << notes[0];
    // The save is the current format and stores the scheme.
    UserData d;
    LoadDeck(d, text);
    EXPECT_EQ(SchemeOf(SaveDeck(d), &notes), AdvectionScheme::WENO);
    EXPECT_TRUE(notes.empty());
  }

  // Format 2 with a stored scheme.
  EXPECT_EQ(SchemeOf(Edit(Perez(),
                          [](rj::Document& d) {
                            d["format_version"].SetInt(2);
                            d["settings"]["advection_scheme"].SetString("upwind");
                          }),
                     &notes),
            AdvectionScheme::Upwind);
  EXPECT_TRUE(notes.empty());

  // The migration leaves the gas conductivity alone: stored or left out, a
  // format 2 file reads as before, and the save is format 3 with both keys.
  const std::string constant = Edit(Perez(), [](rj::Document& d) {
    d["format_version"].SetInt(2);
    d["fluid"]["thermal_conductivity_mode"].SetString("constant");
    d["fluid"]["thermal_conductivity"].SetString("0.05");
  });
  const std::string left_out = Edit(Perez(), [](rj::Document& d) {
    d["format_version"].SetInt(2);
    d["fluid"].RemoveMember("thermal_conductivity_mode");
    d["fluid"].RemoveMember("thermal_conductivity");
  });
  for (const auto& text : {constant, left_out}) {
    const bool stored = text == constant;
    UserData d, saved;
    LoadDeck(d, text);
    const std::string save = SaveDeck(d);
    EXPECT_TRUE(Has(save, "\"thermal_conductivity_mode\""));
    LoadDeck(saved, save);
    for (UserData* data : {&d, &saved}) {
      EXPECT_EQ(data->fluid.thermal_conductivity_mode_,
                stored ? GasThermalConductivityMode::CONSTANT : UserData{}.fluid.thermal_conductivity_mode_);
      EXPECT_DOUBLE_EQ(ParameterRegistry(*data).Find("fluid.thermal_conductivity")->GetValue(), stored ? 0.05 : 0.025);
    }
  }
}

// Format 6 has no capacity-factor modes "none" (K = 1) and "fixed" (K a
// number). A format 5 document with one of them, or with a gas-side term and no
// mode, takes the slope, on the fast and the slow site, and the load warns; the
// other modes and a lumped coefficient do not change.
TEST(DeckFormatV2Reader, AUnitOrFixedCapacityFactorBecomesTheSlope) {
  UserData d;
  build::AddComponent(d, "Methane");
  build::AddComponent(d, "Nitrogen");
  const AdsorbentID a = build::AddAdsorbent(d, "AC");
  build::SetIsotherm(d, a, "henry", {"Methane", "Nitrogen"});
  build::SetRateModel(d, a, "Methane", "dual_rate_ldf", "macropore");
  build::SetRateModel(d, a, "Nitrogen", "ldf", "constant");
  const std::string current = SaveDeck(d);

  struct Sites {
    CapacityFactorMode fast, slow;
    std::vector<std::string> warnings;
  };
  // `text` loaded; a format 5 edit of the Methane coefficient first, if any.
  auto load = [&current](const std::function<void(rj::Value&, rj::Document&)>& edit) {
    const std::string text = !edit ? current : Edit(current, [&](rj::Document& doc) {
      doc["format_version"].SetInt(5);
      edit(doc["adsorbents"][0]["kinetics"]["Methane"]["coefficient"], doc);
    });
    UserData back;
    DeckLoadReport report;
    LoadDeck(back, text, &report);
    EXPECT_EQ(back.load_warnings_, report.warnings);
    auto& models = back.adsorbent_directory.GetAll().begin()->second.adsorption_source_.mass_transfer_models_;
    const auto& fast = dynamic_cast<MassTransferCoefficientSeriesResistance&>(*models.at("Methane")->mtc_model_);
    const auto& slow = dynamic_cast<MassTransferCoefficientSeriesResistance&>(*models.at("Methane")->SlowCoefficientModel());
    const auto& lumped = dynamic_cast<MassTransferCoefficientSeriesResistance&>(*models.at("Nitrogen")->mtc_model_);
    EXPECT_EQ(lumped.PresetTag(), "constant");
    EXPECT_EQ(lumped.CapacityMode(), CapacityFactorMode::SLOPE);
    return Sites{fast.CapacityMode(), slow.CapacityMode(), report.warnings};
  };

  // The current format: the default is the slope.
  Sites s = load(nullptr);
  EXPECT_EQ(s.fast, CapacityFactorMode::SLOPE);
  EXPECT_EQ(s.slow, CapacityFactorMode::SLOPE);
  EXPECT_TRUE(s.warnings.empty());

  // Format 5 with stored modes: slope and secant stay.
  s = load([](rj::Value& c, rj::Document&) { c["slow_capacity_factor_mode"].SetString("secant"); });
  EXPECT_EQ(s.fast, CapacityFactorMode::SLOPE);
  EXPECT_EQ(s.slow, CapacityFactorMode::SECANT);
  EXPECT_TRUE(s.warnings.empty());

  // none on the fast site and no mode on the slow one.
  s = load([](rj::Value& c, rj::Document&) {
    c["capacity_factor_mode"].SetString("none");
    for (const char* k : {"slow_capacity_factor_mode", "concentration_floor", "slow_concentration_floor"}) c.RemoveMember(k);
  });
  EXPECT_EQ(s.fast, CapacityFactorMode::SLOPE);
  EXPECT_EQ(s.slow, CapacityFactorMode::SLOPE);
  ASSERT_EQ(s.warnings.size(), 1u);
  EXPECT_TRUE(Has(s.warnings[0], "the capacity factor K of AC Methane, AC Methane (slow site) was 1 or a fixed value"))
      << s.warnings[0];

  // fixed with its value.
  s = load([](rj::Value& c, rj::Document& doc) {
    c["capacity_factor_mode"].SetString("fixed");
    c.AddMember("capacity_factor", "25", doc.GetAllocator());
    c.RemoveMember("concentration_floor");
  });
  EXPECT_EQ(s.fast, CapacityFactorMode::SLOPE);
  ASSERT_EQ(s.warnings.size(), 1u);
  EXPECT_TRUE(Has(s.warnings[0], "K of AC Methane was")) << s.warnings[0];

  // The current format refuses the old names.
  for (const char* old : {"none", "fixed"}) {
    const Failure f = Load(Edit(current, [old](rj::Document& doc) {
      doc["adsorbents"][0]["kinetics"]["Methane"]["coefficient"]["capacity_factor_mode"].SetString(rj::StringRef(old));
    }));
    EXPECT_TRUE(Has(f.pointer, "capacity_factor_mode")) << f.pointer << ": " << f.message;
  }
}

// The registry of a deck, one line per entry: path, text and value.
std::string Dump(UserData& d) {
  ParameterRegistry reg(d);
  std::string out;
  for (const auto& p : reg.All()) {
    out += p.Path() + "\t" + (p.Info().kind == ParameterKind::String ? std::string() : p.GetText());
    if (p.Info().kind == ParameterKind::String) {
      out += p.GetText();
    } else {
      char buf[40];
      std::snprintf(buf, sizeof(buf), "\t%.17g", p.GetValue());
      out += buf;
    }
    out += "\n";
  }
  return out;
}

// Each frozen fixture test/deck_formats/v<N>/<name>.json (a deck of format
// N) loads through the migration chain and gives the committed registry
// values (<name>.expected.txt). The version 1 fixtures are example decks as they
// were before the conversion to the current format. A new format adds its migration, keeps the
// older fixtures and adds its own.
TEST(DeckFormatV2Reader, FrozenFixturesReadAsExpected) {
  const bool update = std::getenv("ADSIM_UPDATE_DECK_FORMAT_FIXTURES") != nullptr;
  if (update) {
    // The fixtures of the current format, from the bundled decks.
    const fs::path dir = kFixtures / ("v" + std::to_string(kDeckFormatVersion));
    fs::create_directories(dir);
    UserData perez;
    LoadDeck(perez, ReadText(kExamples / "Perez2019_D1.json"));
    std::ofstream(dir / "Perez2019_D1.json", std::ios::binary) << SaveDeckV2(perez);
    UserData rx;
    LoadDeck(rx, ReactionDeck());
    std::ofstream(dir / "reactions.json", std::ios::binary) << SaveDeckV2(rx);
    // Lines and a named pressure boundary (version 4).
    UserData lines;
    LoadDeck(lines, ReadText(kExamples / "Perez2019_A.json"));
    std::string err;
    for (const auto& h : lines.cycle.Endpoints())
      if (h.pressure) SetPressureBoundaryName(lines, h.id, "Bed end", err);
    std::ofstream(dir / "lines.json", std::ios::binary) << SaveDeckV2(lines);
    // Tank inlets, one with a heater (version 5).
    UserData heater;
    LoadDeck(heater, ReadText(kExamples / "Yanez2020_H2_PSA_8bar.json"));
    for (const auto& h : heater.cycle.Endpoints())
      if (h.stream && h.stream->buffer_tank_.IsActive()) h.stream->buffer_tank_.heater_ = true;
    std::ofstream(dir / "tank_heater.json", std::ios::binary) << SaveDeckV2(heater);
    // A tapered bed (version 7).
    UserData tapered;
    LoadDeck(tapered, ReadText(kExamples / "Perez2019_A.json"));
    build::SetBedShape(tapered, "tapered");
    ParameterRegistry reg(tapered);
    reg.Get("bed.bottom_diameter").SetText("0.04");
    reg.Get("bed.top_diameter").SetText("2.5 [cm]");
    std::ofstream(dir / "tapered.json", std::ios::binary) << SaveDeckV2(tapered);
    // Radial annulus beds in both orientations (version 8).
    for (const char* direction : {"inward", "outward"}) {
      UserData annulus;
      LoadDeck(annulus, ReadText(kExamples / "Perez2019_A.json"));
      build::SetBedShape(annulus, "radial_annulus");
      ParameterRegistry values(annulus);
      values.Get("bed.inner_radius").SetText("25 [cm]");
      values.Get("bed.height").SetText("0.5");
      values.Get("bed.flow_direction").SetText(direction);
      std::ofstream(dir / ("radial_annulus_" + std::string(direction) + ".json"), std::ios::binary) << SaveDeckV2(annulus);
    }
  }
  size_t fixtures = 0;
  for (int n = 1; n <= kDeckFormatVersion; ++n) {
    const fs::path dir = kFixtures / ("v" + std::to_string(n));
    if (!fs::exists(dir)) continue;
    for (const auto& path : JsonFiles(dir)) {
      SCOPED_TRACE(path.string());
      ++fixtures;
      UserData d;
      DeckLoadReport report;
      std::string text = ReadText(path);
      text.erase(std::remove(text.begin(), text.end(), '\r'), text.end());
      ASSERT_NO_THROW(LoadDeck(d, text, &report));
      EXPECT_EQ(report.source_format_version, n);
      d.EvaluateAllExpressions();
      fs::path expected = path;
      expected.replace_extension(".expected.txt");
      const std::string dump = Dump(d);
      if (update) std::ofstream(expected, std::ios::binary) << dump;
      std::string committed = ReadText(expected);
      committed.erase(std::remove(committed.begin(), committed.end(), '\r'), committed.end());
      EXPECT_TRUE(committed == dump) << expected << " differs; run with ADSIM_UPDATE_DECK_FORMAT_FIXTURES=1 from core/ "
                                                    "only if the change is intended";
    }
  }
  EXPECT_GE(fixtures, 2u);
}

}  // namespace
}  // namespace adsim
