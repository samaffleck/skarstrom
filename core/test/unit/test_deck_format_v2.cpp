/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The version 2 deck file writer (objects/deck_format_v2.h) on every example
// deck: the document validates against DeckFileSchema(); every registry entry
// is written once, at its place, and nothing else is in the file; a second
// write gives the same bytes; the structure (components, adsorbents, layers,
// steps, endpoints, connections, KPI endpoints, reactions, degradation,
// datasets) is all there.
//
// Reading a version 2 deck comes later, so a minimal reader stands in for it
// here: the deck is loaded again, its numbers and texts are replaced by
// others, and each registry entry is set back from the document at the place
// the writer gave it. The registry must then read the same as the original.
//
// The committed docs/schema/deck-v8.json must equal DeckFileSchema(); run the
// tests with ADSIM_UPDATE_DECK_SCHEMA=1 to rewrite it.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/schema.h>
#include <cereal/external/rapidjson/stringbuffer.h>

#include "adsim/equations/mass_transfer_model.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
namespace fs = std::filesystem;

const fs::path kExamples = fs::current_path() / ".." / "examples" / "decks";
const fs::path kV1Fixtures = fs::current_path() / "test" / "deck_formats" / "v1";
const fs::path kCommittedSchema = fs::current_path() / ".." / "docs" / "schema" / "deck-v8.json";

std::string ReadText(const fs::path& p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::vector<fs::path> ExampleDecks() {
  std::vector<fs::path> out;
  for (const auto& e : fs::directory_iterator(kExamples))
    if (e.path().extension() == ".json") out.push_back(e.path());
  std::sort(out.begin(), out.end());
  return out;
}

// The value at a JSON pointer, or nullptr.
const rj::Value* At(const rj::Value& root, const std::string& pointer) {
  const rj::Value* v = &root;
  size_t i = 0;
  while (i < pointer.size()) {
    if (pointer[i] != '/') return nullptr;
    const size_t end = pointer.find('/', i + 1);
    std::string token = pointer.substr(i + 1, end == std::string::npos ? std::string::npos : end - i - 1);
    std::string key;
    for (size_t k = 0; k < token.size(); ++k) {
      if (token[k] == '~' && k + 1 < token.size()) {
        key += token[k + 1] == '1' ? '/' : '~';
        ++k;
      } else {
        key += token[k];
      }
    }
    if (v->IsObject()) {
      const auto m = v->FindMember(key.c_str());
      if (m == v->MemberEnd()) return nullptr;
      v = &m->value;
    } else if (v->IsArray()) {
      const size_t n = static_cast<size_t>(std::stoul(key));
      if (n >= v->Size()) return nullptr;
      v = &(*v)[static_cast<rj::SizeType>(n)];
    } else {
      return nullptr;
    }
    i = end == std::string::npos ? pointer.size() : end;
  }
  return v;
}

std::string Escape(const std::string& key) {
  std::string out;
  for (char c : key) out += c == '~' ? "~0" : c == '/' ? "~1" : std::string(1, c);
  return out;
}

// The pointer of every leaf (a scalar, or an array of scalars) of `v`.
void Leaves(const rj::Value& v, const std::string& pointer, std::vector<std::string>& out) {
  if (v.IsObject()) {
    for (auto it = v.MemberBegin(); it != v.MemberEnd(); ++it)
      Leaves(it->value, pointer + "/" + Escape(it->name.GetString()), out);
    return;
  }
  if (v.IsArray()) {
    bool scalars = true;
    for (const auto& e : v.GetArray()) scalars = scalars && !e.IsObject() && !e.IsArray();
    if (scalars) {
      out.push_back(pointer);
      return;
    }
    for (rj::SizeType i = 0; i < v.Size(); ++i) Leaves(v[i], pointer + "/" + std::to_string(i), out);
    return;
  }
  out.push_back(pointer);
}

// The registry text a document value sets back (the reader's job).
std::string TextOf(const rj::Value& v) {
  if (v.IsString()) return v.GetString();
  if (v.IsBool()) return v.GetBool() ? "true" : "false";
  if (v.IsInt64()) return std::to_string(v.GetInt64());
  return "?";
}

bool PlainNumber(const std::string& text, double& v) {
  const char* begin = text.c_str();
  char* end = nullptr;
  v = std::strtod(begin, &end);
  if (end == begin) return false;
  while (*end == ' ') ++end;
  return *end == '\0';
}

class DeckFormatV2 : public ::testing::Test {
protected:
  static void SetUpTestSuite() {
    rj::Document schema_doc;
    schema_doc.Parse(DeckFileSchema().c_str());
    ASSERT_FALSE(schema_doc.HasParseError());
    schema_ = new rj::SchemaDocument(schema_doc);
  }
  static void TearDownTestSuite() {
    delete schema_;
    schema_ = nullptr;
  }

  static std::string Validate(const rj::Document& doc) {
    rj::SchemaValidator validator(*schema_);
    if (doc.Accept(validator)) return {};
    rj::StringBuffer where, at;
    validator.GetInvalidSchemaPointer().StringifyUriFragment(where);
    validator.GetInvalidDocumentPointer().StringifyUriFragment(at);
    return std::string("schema ") + where.GetString() + " (" + validator.GetInvalidSchemaKeyword() + ") at " +
           at.GetString();
  }

  // Every check of a deck; `name` for the messages. `deck` is the v1 text the
  // minimal reader loads again.
  static void CheckDeck(const std::string& name, const std::string& deck) {
    SCOPED_TRACE(name);
    UserData d;
    LoadDeckFlexible(d, deck);
    // The deck is not modified by a write (beyond what a registry walk does).
    ParameterRegistry before_reg(d);
    const std::string v1_before = test::V1DeckText(d, "simulation");
    const DeckFileV2 file = WriteDeckFileV2(d);
    const std::string v1_after = test::V1DeckText(d, "simulation");
    EXPECT_EQ(v1_before, v1_after) << "the write changed the deck";

    // Same bytes from a second write and from a second load.
    EXPECT_EQ(file.text, SaveDeckV2(d));
    {
      UserData again;
      LoadDeckFlexible(again, deck);
      EXPECT_EQ(file.text, SaveDeckV2(again));
    }

    rj::Document doc;
    doc.Parse(file.text.c_str());
    ASSERT_FALSE(doc.HasParseError()) << "not JSON";
    EXPECT_EQ(Validate(doc), "");
    EXPECT_STREQ(doc["format"].GetString(), kDeckFormatName);
    EXPECT_EQ(doc["format_version"].GetInt(), kDeckFormatVersion);

    // Every registry entry once: written, unset (NaN) or omitted (the core
    // values of a layer whose pellets have no core).
    ParameterRegistry reg(d);
    std::map<std::string, const DeckFilePlacement*> placed;
    for (const auto& p : file.placements) EXPECT_TRUE(placed.emplace(p.path, &p).second) << "twice: " << p.path;
    std::set<std::string> unset(file.unset.begin(), file.unset.end());
    const std::set<std::string> omitted(file.omitted.begin(), file.omitted.end());
    for (const auto& path : omitted) EXPECT_NE(path.find("].core_"), std::string::npos) << path;
    for (const auto& p : reg.All()) {
      const int places = static_cast<int>(placed.count(p.Path()) + unset.count(p.Path()) + omitted.count(p.Path()));
      EXPECT_EQ(places, 1) << p.Path();
      if (unset.count(p.Path())) EXPECT_TRUE(std::isnan(p.GetValue())) << "not unset: " << p.Path();
    }
    EXPECT_EQ(placed.size() + unset.size() + omitted.size(), reg.Size());

    // Each placement holds the entry's value; a number keeps its double and
    // any other text is kept as written.
    for (const auto& p : reg.All()) {
      const auto it = placed.find(p.Path());
      if (it == placed.end()) continue;
      const rj::Value* v = At(doc, it->second->pointer);
      ASSERT_NE(v, nullptr) << p.Path() << " at " << it->second->pointer;
      if (it->second->formula) continue;
      const ParameterInfo& info = p.Info();
      switch (info.kind) {
        case ParameterKind::Expression:
        case ParameterKind::Real: {
          ASSERT_TRUE(v->IsString()) << p.Path();
          double x = 0.0;
          const std::string text = p.GetText();
          if (info.kind == ParameterKind::Real || PlainNumber(text, x)) {
            double got = 0.0;
            ASSERT_TRUE(PlainNumber(v->GetString(), got)) << p.Path() << ": " << v->GetString();
            EXPECT_EQ(got, p.GetValue()) << p.Path();
          } else {
            EXPECT_EQ(std::string(v->GetString()), text) << p.Path();
          }
          break;
        }
        case ParameterKind::Integer:
          if (info.choices.empty()) {
            ASSERT_TRUE(v->IsInt64()) << p.Path();
            EXPECT_EQ(v->GetInt64(), std::llround(p.GetValue())) << p.Path();
          } else {
            ASSERT_TRUE(v->IsString()) << p.Path();
            EXPECT_EQ(std::string(v->GetString()), info.choices.at(static_cast<size_t>(std::llround(p.GetValue()))))
                << p.Path();
          }
          break;
        case ParameterKind::Boolean:
          ASSERT_TRUE(v->IsBool()) << p.Path();
          EXPECT_EQ(v->GetBool(), p.GetValue() != 0.0) << p.Path();
          break;
        case ParameterKind::String:
          ASSERT_TRUE(v->IsString()) << p.Path();
          EXPECT_EQ(std::string(v->GetString()), p.GetText()) << p.Path();
          break;
      }
    }

    // Nothing else: every leaf of the document is a placement or structure.
    std::vector<std::string> leaves;
    Leaves(doc, "", leaves);
    std::set<std::string> known;
    for (const auto& p : file.placements) EXPECT_TRUE(known.insert(p.pointer).second) << "two entries at " << p.pointer;
    for (const auto& s : file.structure) EXPECT_TRUE(known.insert(s).second) << "two values at " << s;
    for (const auto& leaf : leaves) EXPECT_TRUE(known.count(leaf)) << "unaccounted for: " << leaf;
    EXPECT_EQ(leaves.size(), known.size());
    // Structure is ids, names, kinds and the other values the registry does
    // not list, never a registry value under another name.
    static const std::set<std::string> structural = {
        "$schema", "format", "format_version", "id", "name", "kind", "line", "direction", "components", "category",
        "description", "effectiveness_mode", "key_component", "step_scope", "steps", "target", "material",
        "source_endpoint", "endpoints", "feed", "product", "recycle", "path", "distribution", "lower", "upper",
        "mode", "mean", "sd", "outputs", "text", "x_label", "y_label", "x", "y", "variable", "component",
        "location", "z", "cycle", "cycle_offset", "x_unit", "x_scale", "y_unit", "weight", "uncertainty"};
    for (const auto& s : file.structure) {
      const std::string key = s.substr(s.rfind('/') + 1);
      const bool position = !key.empty() && std::all_of(key.begin(), key.end(), [](unsigned char ch) { return std::isdigit(ch) != 0; });
      EXPECT_TRUE(structural.count(key) || position) << "structure under an unknown key: " << s;
    }

    CheckStructure(d, doc);
    ReadBack(deck, file, doc, reg);
  }

  // The deck's structure is in the document.
  static void CheckStructure(UserData& d, const rj::Document& doc) {
    const auto& comps = doc["fluid"]["components"];
    ASSERT_EQ(comps.Size(), d.fluid.components_.size());
    for (rj::SizeType i = 0; i < comps.Size(); ++i) EXPECT_EQ(comps[i].GetString(), d.fluid.components_[i]);

    std::vector<AdsorbentID> ids;
    for (const auto& [id, ads] : d.adsorbent_directory.GetAll()) ids.push_back(id);
    std::sort(ids.begin(), ids.end());
    const auto& ads = doc["adsorbents"];
    ASSERT_EQ(ads.Size(), ids.size());
    for (rj::SizeType i = 0; i < ads.Size(); ++i) {
      const auto& a = d.adsorbent_directory.Get(ids[i]);
      EXPECT_EQ(ads[i]["id"].GetUint64(), ids[i]);
      EXPECT_EQ(ads[i]["name"].GetString(), a.name_);
      for (const auto& [c, type] : a.adsorption_source_.IsothermMap()) {
        ASSERT_TRUE(ads[i]["isotherm"].HasMember(c.c_str())) << c;
        EXPECT_EQ(ads[i]["isotherm"][c.c_str()]["kind"].GetString(), IsothermKind(type).tag);
      }
      const auto& rx = a.reaction_source_.reactions_;
      EXPECT_EQ(rx.empty(), !ads[i].HasMember("reactions"));
      for (size_t r = 0; r < rx.size(); ++r) EXPECT_EQ(ads[i]["reactions"][static_cast<rj::SizeType>(r)]["id"].GetUint64(), rx[r].id_);
      const auto& mech = a.degradation_.mechanisms_;
      EXPECT_EQ(a.degradation_.Empty(), !ads[i].HasMember("degradation"));
      for (size_t m = 0; m < mech.size(); ++m)
        EXPECT_EQ(ads[i]["degradation"]["mechanisms"][static_cast<rj::SizeType>(m)]["id"].GetUint64(), mech[m].id_);
    }

    const auto& layers = doc["layers"];
    ASSERT_EQ(layers.Size(), d.bed.layers_.layers_.size());
    for (rj::SizeType i = 0; i < layers.Size(); ++i) {
      const auto& l = d.bed.layers_.layers_[i];
      EXPECT_EQ(layers[i]["id"].GetUint64(), l.id_);
      EXPECT_EQ(layers[i]["name"].GetString(), l.name_);
      EXPECT_EQ(layers[i]["kind"].GetString(), build::LayerKinds().at(static_cast<size_t>(l.kind_)));
      for (const auto& [a, f] : l.composition_)
        EXPECT_TRUE(layers[i]["mass_fraction"].HasMember(std::to_string(a).c_str())) << "layer " << l.id_;
    }

    const auto& steps = doc["cycle"]["steps"];
    ASSERT_EQ(steps.Size(), d.cycle.step_list_.size());
    std::set<uint64_t> endpoints;
    for (rj::SizeType i = 0; i < steps.Size(); ++i) {
      EXPECT_EQ(steps[i]["id"].GetUint64(), d.cycle.step_list_[i].id_);
      EXPECT_EQ(steps[i]["name"].GetString(), d.cycle.step_list_[i].step_name_);
      for (const char* where : {"bottom", "top"}) {
        const auto& e = steps[i][where];
        if (e.HasMember("id")) endpoints.insert(e["id"].GetUint64());
        if (e.HasMember("streams"))
          for (const auto& s : e["streams"].GetArray()) endpoints.insert(s["id"].GetUint64());
      }
    }
    size_t connected = 0;
    for (auto& h : d.cycle.Endpoints()) {
      EXPECT_TRUE(endpoints.count(h.id)) << "endpoint " << h.id;
      const Connection* c = h.stream ? &h.stream->connection_ : (h.pressure ? &h.pressure->connection_ : nullptr);
      if (c && c->IsConnected()) ++connected;
    }
    EXPECT_EQ(endpoints.size(), d.cycle.Endpoints().size());
    const size_t pairs = doc["cycle"].HasMember("connections") ? doc["cycle"]["connections"].Size() : 0;
    EXPECT_EQ(2 * pairs, connected);

    for (const auto& cfg : d.kpi_config.per_component) {
      const auto& k = doc["kpi"]["components"][cfg.product_component.c_str()];
      auto count = [&](std::vector<KPIEndpointRef> refs) {
        size_t n = 0;
        for (auto& r : refs) n += r.Resolve(d.cycle.step_list_) ? 1 : 0;
        return n;
      };
      EXPECT_EQ(k["feed"].Size(), count(cfg.feed_endpoints));
      EXPECT_EQ(k["product"].Size(), count(cfg.product_endpoints));
      EXPECT_EQ(k["recycle"].Size(), count(cfg.recycle_endpoints));
    }

    const auto& data = d.exp_data_.GetAllData();
    EXPECT_EQ(data.empty(), !doc.HasMember("experimental_data"));
    for (size_t i = 0; i < data.size(); ++i) {
      const auto& set = doc["experimental_data"][static_cast<rj::SizeType>(i)];
      EXPECT_EQ(set["name"].GetString(), data[i].name);
      ASSERT_EQ(set["x"].Size(), data[i].x.size());
      ASSERT_EQ(set["y"].Size(), data[i].y.size());
      for (size_t k = 0; k < data[i].x.size(); ++k) {
        EXPECT_EQ(set["x"][static_cast<rj::SizeType>(k)].GetDouble(), data[i].x[k]);
        EXPECT_EQ(set["y"][static_cast<rj::SizeType>(k)].GetDouble(), data[i].y[k]);
      }
    }
  }

  // The minimal reader: a fresh copy with other numbers and texts gets every
  // registry entry back from the document.
  static void ReadBack(const std::string& deck, const DeckFileV2& file, const rj::Document& doc,
                       ParameterRegistry& original) {
    UserData copy;
    LoadDeckFlexible(copy, deck);
    ParameterRegistry reg(copy);
    double next = 7.123456789e5;
    int strings = 0;
    std::set<std::string> unset(file.unset.begin(), file.unset.end());
    unset.insert(file.omitted.begin(), file.omitted.end());
    for (auto& p : reg.All()) {
      if (unset.count(p.Path())) continue;  // stays unset or without a core
      switch (p.Info().kind) {
        case ParameterKind::Real:
        case ParameterKind::Expression: p.SetValue(next); next += 1.0; break;
        case ParameterKind::String: p.SetText("marked " + std::to_string(++strings)); break;
        default: break;  // switches and choices can change what is listed
      }
    }
    // The layout of the copy is the layout of the original.
    const DeckFileV2 layout = WriteDeckFileV2(copy);
    ASSERT_EQ(layout.placements.size(), file.placements.size());
    for (size_t i = 0; i < layout.placements.size(); ++i) {
      ASSERT_EQ(layout.placements[i].path, file.placements[i].path);
      ASSERT_EQ(layout.placements[i].pointer, file.placements[i].pointer);
    }
    reg.Refresh();
    for (const auto& pl : layout.placements) {
      if (pl.formula) continue;
      const rj::Value* v = At(doc, pl.pointer);
      ASSERT_NE(v, nullptr) << pl.pointer;
      reg.Get(pl.path).SetText(TextOf(*v));
    }
    // Absent means unset.
    for (const auto& path : file.unset) reg.Get(path).SetValue(std::nan(""));
    copy.EvaluateAllExpressions();
    reg.Refresh();
    original.Refresh();
    ASSERT_EQ(reg.Size(), original.Size());
    for (size_t i = 0; i < reg.Size(); ++i) {
      const Parameter& a = original.All()[i];
      const Parameter& b = reg.All()[i];
      ASSERT_EQ(a.Path(), b.Path());
      if (a.Info().kind == ParameterKind::String) {
        EXPECT_EQ(a.GetText(), b.GetText()) << a.Path();
        continue;
      }
      const double x = a.GetValue(), y = b.GetValue();
      EXPECT_TRUE(x == y || (std::isnan(x) && std::isnan(y))) << a.Path() << ": " << x << " read back as " << y;
      double ignored = 0.0;
      if (a.Info().kind == ParameterKind::Expression && !PlainNumber(a.GetText(), ignored))
        EXPECT_EQ(a.GetText(), b.GetText()) << a.Path();
    }
    // What was read back writes the same file: no number changes its text.
    EXPECT_EQ(SaveDeckV2(copy), file.text);
  }

  static rj::SchemaDocument* schema_;
};

rj::SchemaDocument* DeckFormatV2::schema_ = nullptr;

TEST_F(DeckFormatV2, EveryExampleDeckIsWrittenCompletelyAndValidates) {
  const auto decks = ExampleDecks();
  ASSERT_GE(decks.size(), 30u);
  for (const auto& path : decks) CheckDeck(path.stem().string(), ReadText(path));
  // The version 1 fixtures have no sources and sinks: each stream has its own
  // temperature, composition and pressure.
  for (const char* name : {"Perez2019_D1", "Arora2021_LiLSX_PSA", "Illustrative_Diluted_Bed", "Illustrative_DAC_TVSA_Degradation"})
    CheckDeck(std::string("v1 ") + name, ReadText(kV1Fixtures / (std::string(name) + ".json")));
}

// No example deck has every reaction rate kind, a degradation block of every
// kind or a dusty-gas reaction: the deck of RegistryCoverage's reaction and
// degradation tests, through the same checks.
TEST_F(DeckFormatV2, ReactionsAndDegradationAreWrittenCompletely) {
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
  CheckDeck("reactions", test::V1DeckText(d, "simulation"));
}

// No example deck uses the stagnant pore-flux closure: an example deck with
// it (and a floor) on every molecular macropore term, through the same checks.
TEST_F(DeckFormatV2, PoreFluxClosureIsWrittenCompletely) {
  UserData d;
  LoadDeckFlexible(d, ReadText(kExamples / "Illustrative_Diluted_Bed.json"));
  int set = 0;
  for (auto& [id, ads] : d.adsorbent_directory.GetAll())
    for (auto& [c, m] : ads.adsorption_source_.mass_transfer_models_) {
      auto* g = m ? dynamic_cast<MassTransferCoefficientSeriesResistance*>(m->mtc_model_.get()) : nullptr;
      if (!g || !g->MolecularDiffusion()) continue;
      g->SetClosure(PoreFluxClosure::STAGNANT);
      g->stagnant_fraction_floor_ = 0.02;
      ++set;
    }
  ASSERT_GT(set, 0);
  std::string deck;
  SaveToString(d, deck);
  CheckDeck("stagnant closure", deck);
  const DeckFileV2 file = WriteDeckFileV2(d);
  bool closure = false, floor = false;
  for (const auto& p : file.placements) {
    if (p.path.find(".pore_flux_closure") != std::string::npos) {
      closure = true;
      EXPECT_NE(p.pointer.find("/coefficient/pore_flux_closure"), std::string::npos) << p.pointer;
    }
    if (p.path.find(".stagnant_fraction_floor") != std::string::npos) {
      floor = true;
      EXPECT_NE(p.pointer.find("/coefficient/stagnant_fraction_floor"), std::string::npos) << p.pointer;
    }
  }
  EXPECT_TRUE(closure);
  EXPECT_TRUE(floor);
}

// No example deck has surface diffusion on: an example deck with the switch
// and its leaves set on every macropore term, through the same checks.
TEST_F(DeckFormatV2, SurfaceDiffusionIsWrittenCompletely) {
  UserData d;
  LoadDeckFlexible(d, ReadText(kExamples / "Illustrative_Diluted_Bed.json"));
  int switched = 0;
  for (auto& [id, ads] : d.adsorbent_directory.GetAll())
    for (auto& [c, m] : ads.adsorption_source_.mass_transfer_models_) {
      const auto* g = m ? dynamic_cast<const MassTransferCoefficientSeriesResistance*>(m->mtc_model_.get()) : nullptr;
      if (!g || !g->Enabled("macropore")) continue;
      std::string err;
      ASSERT_TRUE(SetMassTransferResistance(d, id, c, MassTransferSite::Fast, "surface", true, err)) << err;
      ASSERT_TRUE(SetCapacityFactorMode(d, id, c, MassTransferSite::Fast, CapacityFactorMode::SLOPE, err)) << err;
      ++switched;
    }
  ASSERT_GT(switched, 0);
  std::string deck;
  SaveToString(d, deck);
  CheckDeck("surface", deck);
  const DeckFileV2 file = WriteDeckFileV2(d);
  bool placed = false;
  for (const auto& p : file.placements)
    if (p.path.find(".surface_diffusivity") != std::string::npos) {
      placed = true;
      EXPECT_NE(p.pointer.find("/coefficient/surface_diffusivity"), std::string::npos) << p.pointer;
    }
  EXPECT_TRUE(placed);
}

// The places the documentation names.
TEST_F(DeckFormatV2, RegistryPathsLandWhereTheLayoutSays) {
  UserData d;
  LoadDeckFlexible(d, ReadText(kExamples / "Perez2019_D1.json"));
  const DeckFileV2 file = WriteDeckFileV2(d);
  std::map<std::string, std::string> at;
  for (const auto& p : file.placements) at[p.path] = p.pointer;
  EXPECT_EQ(at["info.title"], "/info/title");
  EXPECT_EQ(at["settings.reltol"], "/settings/reltol");
  EXPECT_EQ(at["layer[1].bed_void_fraction"], "/layers/0/bed_void_fraction");
  EXPECT_EQ(at["layer[1].mass_fraction[1]"], "/layers/0/mass_fraction/1");
  EXPECT_EQ(at["layer[1].heat_dispersion_coefficient"], "/layers/0/heat_dispersion/heat_dispersion_coefficient");
  EXPECT_EQ(at["adsorbent[1].isotherm[CarbonDioxide].b1"], "/adsorbents/0/isotherm/CarbonDioxide/b1");
  EXPECT_EQ(at["adsorbent[1].kinetics[CarbonDioxide].tortuosity"],
            "/adsorbents/0/kinetics/CarbonDioxide/coefficient/tortuosity");
  EXPECT_EQ(at["adsorbent[1].kinetics[CarbonDioxide].resistances.film"],
            "/adsorbents/0/kinetics/CarbonDioxide/coefficient/resistances/film");
  EXPECT_EQ(at["bed.diameter"], "/bed/shape/diameter");
  EXPECT_EQ(at["bed.particle_htc"], "/bed/particle_heat_transfer/particle_htc");
  EXPECT_EQ(at["wall.fixed_temperature"], "/wall/boundary/fixed_temperature");
  EXPECT_EQ(at["step[1].time"], "/cycle/steps/0/time");
  EXPECT_EQ(at["endpoint[1].velocity"], "/cycle/steps/0/bottom/streams/0/flow/velocity");
  EXPECT_EQ(at["line[1].y[CarbonDioxide]"], "/cycle/lines/0/y/CarbonDioxide");
  EXPECT_EQ(at["endpoint[2].valve.cv"], "/cycle/steps/0/top/streams/0/valve/cv");
  EXPECT_EQ(at["kpi[CarbonDioxide].tracked"], "/kpi/components/CarbonDioxide/tracked");
  EXPECT_EQ(at["cost.compressor[1].rated_power"], "/cost/compressor/0/rated_power");
  {
    // A stream without a source has its own composition.
    test::RemoveAllLines(d);
    const DeckFileV2 own = WriteDeckFileV2(d);
    const auto y = std::find_if(own.placements.begin(), own.placements.end(),
                                [](const auto& p) { return p.path == "endpoint[1].y[CarbonDioxide]"; });
    ASSERT_NE(y, own.placements.end());
    EXPECT_EQ(y->pointer, "/cycle/steps/0/bottom/streams/0/y/CarbonDioxide");
  }
  // A pressure ramp nests in its profile object.
  bool ramp = false;
  for (const auto& [path, pointer] : at)
    if (path.find(".pressure_exponential_end") != std::string::npos) {
      ramp = true;
      EXPECT_EQ(pointer.substr(pointer.size() - 13), "/pressure/end") << path;
    }
  EXPECT_TRUE(ramp);

  rj::Document doc;
  doc.Parse(file.text.c_str());
  ASSERT_FALSE(doc.HasParseError());
  // Numbers are the shortest text of the same double, fixed notation on a tie.
  EXPECT_STREQ(doc["wall"]["density"].GetString(), "7800");
  EXPECT_STREQ(doc["fluid"]["viscosity"].GetString(), "1.8e-05");
  EXPECT_STREQ(doc["cycle"]["steps"][0]["bottom"]["streams"][0]["kind"].GetString(), "flow");
  EXPECT_STREQ(doc["adsorbents"][0]["isotherm"]["CarbonDioxide"]["kind"].GetString(), "extended_dual_site_langmuir_c");
}

// A formula and a quantity with a unit are written exactly as typed.
TEST_F(DeckFormatV2, ExpressionsAreWrittenAsTyped) {
  UserData d;
  LoadDeckFlexible(d, ReadText(kExamples / "Perez2019_D1.json"));
  build::AddVariable(d, "t_feed", "time", "", "feed time");
  ParameterRegistry reg(d);
  reg.Get("step[1].time").SetText("t_feed / 2");
  reg.Get("initial.temperature").SetText("25 [degC]");
  reg.Get("wall.density").SetValue(8000.0);
  d.EvaluateAllExpressions();
  rj::Document doc;
  const std::string text = SaveDeckV2(d);
  doc.Parse(text.c_str());
  ASSERT_FALSE(doc.HasParseError());
  EXPECT_STREQ(doc["cycle"]["steps"][0]["time"].GetString(), "t_feed / 2");
  EXPECT_STREQ(doc["initial"]["temperature"].GetString(), "25 [degC]");
  EXPECT_STREQ(doc["wall"]["density"].GetString(), "8000");  // FormatScalar would give 8e+03
  EXPECT_STREQ(doc["variables"][0]["name"].GetString(), "t_feed");
  EXPECT_STREQ(doc["variables"][0]["category"].GetString(), "time");
  EXPECT_EQ(Validate(doc), "");
}

// An isotherm on the fugacity basis is a per-component choice of its adsorbent.
TEST_F(DeckFormatV2, IsothermPressureBasisIsWritten) {
  UserData d;
  LoadDeckFlexible(d, ReadText(kExamples / "Perez2019_D1.json"));
  ParameterRegistry reg(d);
  reg.Get("adsorbent[1].isotherm_pressure_basis[CarbonDioxide]").SetText("fugacity");
  const DeckFileV2 file = WriteDeckFileV2(d);
  std::map<std::string, std::string> at;
  for (const auto& p : file.placements) at[p.path] = p.pointer;
  EXPECT_EQ(at["adsorbent[1].isotherm_pressure_basis[CarbonDioxide]"],
            "/adsorbents/0/isotherm_pressure_basis/CarbonDioxide");
  rj::Document doc;
  doc.Parse(file.text.c_str());
  ASSERT_FALSE(doc.HasParseError());
  EXPECT_STREQ(doc["adsorbents"][0]["isotherm_pressure_basis"]["CarbonDioxide"].GetString(), "fugacity");
  EXPECT_EQ(Validate(doc), "");
}

// The replay options of a connected stream and the pressure cap of a buffer
// tank sit in the stream's connection and buffer_tank objects.
TEST_F(DeckFormatV2, InflowCapsAreWrittenInTheirStream) {
  int connections = 0, tanks = 0;
  for (const auto& path : ExampleDecks()) {
    UserData d;
    LoadDeckFlexible(d, ReadText(path));
    const DeckFileV2 file = WriteDeckFileV2(d);
    for (const auto& p : file.placements) {
      auto ends_with = [&](const std::string& a, const std::string& b) {
        return a.size() >= b.size() && a.compare(a.size() - b.size(), b.size(), b) == 0;
      };
      for (const char* field : {".connection.max_pressure", ".connection.non_negative"})
        if (ends_with(p.path, field)) {
          ++connections;
          std::string tail = field;
          std::replace(tail.begin(), tail.end(), '.', '/');
          EXPECT_TRUE(ends_with(p.pointer, tail)) << path.filename() << " " << p.path << " -> " << p.pointer;
          EXPECT_NE(p.pointer.find("/streams/"), std::string::npos) << p.pointer;
        }
      if (ends_with(p.path, ".buffer_tank.max_pressure")) {
        ++tanks;
        EXPECT_TRUE(ends_with(p.pointer, "/buffer_tank/max_pressure")) << p.path << " -> " << p.pointer;
      }
    }
  }
  EXPECT_GT(connections, 0);
  // No example deck has a set-flow inlet on a buffer tank; the schema's probe
  // deck has one.
  (void)tanks;
  rj::Document schema;
  schema.Parse(DeckFileSchema().c_str());
  ASSERT_FALSE(schema.HasParseError());
  const auto& defs = schema["definitions"];
  EXPECT_TRUE(defs["Stream.buffer_tank"]["properties"].HasMember("max_pressure"));
  EXPECT_TRUE(defs["Stream.connection"]["properties"].HasMember("max_pressure"));
  EXPECT_TRUE(defs["Stream.connection"]["properties"].HasMember("non_negative"));
}

// An inlet stream of every kind can draw from a buffer tank; the saved deck
// must validate.
TEST_F(DeckFormatV2, BufferTankOnEveryStreamKindValidates) {
  UserData d;
  for (const char* c : {"Hydrogen", "Nitrogen"}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Zeolite");
  build::SetIsotherm(d, ads, "dual_site_langmuir_p", {"Nitrogen"});
  build::SetBedShape(d, "cylinder");
  build::SetLayerComposition(d, build::AddLayer(d, "Bed"), {{ads, 1.0}});
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "top", "outlet");
  const size_t product = build::AddValveStream(d, feed, "top", "Product", "constant");
  const size_t fill = build::AddStep(d, "Fill");
  build::SetFlowBoundary(d, fill, "top", "inlet");
  const size_t inlets[] = {build::AddStream(d, fill, "top", "Flow", "molar_flow", "constant"),
                           build::AddValveStream(d, fill, "top", "Valve", "constant"),
                           build::AddPumpStream(d, fill, "top", "Pump", "constant", "adiabatic", "constant")};
  for (const size_t inlet : inlets) build::SetBufferTank(d, inlet, product);
  const std::string text = SaveDeckV2(d);
  rj::Document doc;
  doc.Parse(text.c_str());
  ASSERT_FALSE(doc.HasParseError());
  EXPECT_EQ(Validate(doc), "");
  const auto& streams = doc["cycle"]["steps"][1]["top"]["streams"];
  ASSERT_EQ(streams.Size(), 3u);
  for (const auto& s : streams.GetArray()) EXPECT_TRUE(s.HasMember("buffer_tank")) << s["name"].GetString();
}

// The schema's kind unions list every kind of every family.
TEST_F(DeckFormatV2, SchemaHasEveryKind) {
  rj::Document schema;
  schema.Parse(DeckFileSchema().c_str());
  ASSERT_FALSE(schema.HasParseError());
  const auto& defs = schema["definitions"];
  auto tags = [&](const char* def) {
    std::set<std::string> out;
    for (const auto& t : defs[def]["properties"]["kind"]["enum"].GetArray()) out.insert(t.GetString());
    return out;
  };
  const std::pair<const char*, ModelFamily> families[] = {
      {"RateModel", ModelFamily::RateModel},       {"RateCoefficient", ModelFamily::RateCoefficient},
      {"Dispersion", ModelFamily::Dispersion},     {"HeatDispersion", ModelFamily::HeatDispersion},
      {"InternalHeatTransfer", ModelFamily::InternalHeatTransfer},
      {"ExternalHeatTransfer", ModelFamily::ExternalHeatTransfer},
      {"ParticleHeatTransfer", ModelFamily::ParticleHeatTransfer},
      {"Flow", ModelFamily::Flow},                 {"PumpEnergy", ModelFamily::PumpEnergy},
      {"PumpEfficiency", ModelFamily::PumpEfficiency}, {"PumpPower", ModelFamily::PumpPower},
      {"Stream", ModelFamily::Stream},             {"End", ModelFamily::Boundary}};
  for (const auto& [def, family] : families) {
    ASSERT_TRUE(defs.HasMember(def)) << def;
    const auto t = tags(def);
    for (const auto& k : KindDescriptors(family)) EXPECT_TRUE(t.count(k.tag)) << def << ": " << k.tag;
  }
  for (const auto& k : build::IsothermKinds()) EXPECT_TRUE(tags("Isotherm").count(k)) << k;
  for (const auto& k : build::WallBoundaryKinds()) EXPECT_TRUE(tags("WallBoundary").count(k)) << k;
  for (const auto& k : build::BedShapeKinds()) EXPECT_TRUE(tags("BedShape").count(k)) << k;
  for (const auto& k : build::ReactionRateKinds()) EXPECT_TRUE(tags("ReactionRate").count(k)) << k;
  // A ramp is a profile object; a constant is the value itself.
  EXPECT_FALSE(tags("Profile").count("constant"));
  EXPECT_EQ(DeckFileSchema(), DeckFileSchema());
}

TEST(DeckFormatV2Schema, CommittedCopyIsCurrent) {
  const std::string schema = DeckFileSchema();
  if (std::getenv("ADSIM_UPDATE_DECK_SCHEMA")) {
    fs::create_directories(kCommittedSchema.parent_path());
    std::ofstream(kCommittedSchema, std::ios::binary) << schema;
  }
  ASSERT_TRUE(fs::exists(kCommittedSchema)) << kCommittedSchema;
  // A Windows checkout may turn the line ends into CRLF.
  std::string committed = ReadText(kCommittedSchema);
  committed.erase(std::remove(committed.begin(), committed.end(), '\r'), committed.end());
  size_t line = 1, at = 0;
  while (at < committed.size() && at < schema.size() && committed[at] == schema[at]) line += committed[at++] == '\n';
  EXPECT_TRUE(committed == schema)
      << "docs/schema/deck-v8.json differs from DeckFileSchema() from line " << line
      << "; run this test with ADSIM_UPDATE_DECK_SCHEMA=1 from core/ to rewrite it, and commit it";
}

}  // namespace
}  // namespace adsim
