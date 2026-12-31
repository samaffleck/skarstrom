/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The deck view (objects/deck_view.h) and the display manifests
// (objects/manifests.h): every example deck's view validates against the
// engine's schema, lists every registry entry exactly once, and setting every
// value back by path gives the same deck; the manifests agree with the
// registry, the KPI list, the warning settings and the example decks.

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <cereal/archives/json.hpp>
#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/schema.h>
#include <cereal/external/rapidjson/stringbuffer.h>
#include <cereal/external/rapidjson/writer.h>
#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/unit_parser.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/manifests.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/operating_limits.h"
#include "adsim/solver/run_health.h"
#include "adsim/solver/sensitivity.h"

namespace adsim {
namespace {

namespace fs = std::filesystem;

const fs::path kExamplesRoot = fs::current_path() / ".." / "examples";
const fs::path kDecks = kExamplesRoot / "decks";

std::vector<fs::path> ExampleDecks() {
  std::vector<fs::path> decks;
  for (const auto& e : fs::directory_iterator(kDecks))
    if (e.path().extension() == ".json") decks.push_back(e.path());
  std::sort(decks.begin(), decks.end());
  return decks;
}

std::string Snapshot(UserData& data) {
  std::ostringstream oss;
  {
    cereal::JSONOutputArchive ar(oss);
    ar(data);
  }
  return oss.str();
}

void Parse(rapidjson::Document& doc, const std::string& text) {
  doc.Parse(text.c_str());
  ASSERT_FALSE(doc.HasParseError()) << "offset " << doc.GetErrorOffset();
}

std::string Write(const rapidjson::Value& v) {
  rapidjson::StringBuffer b;
  rapidjson::Writer<rapidjson::StringBuffer> w(b);
  v.Accept(w);
  return b.GetString();
}

// The first lines where two snapshots differ, with the line before each.
std::string LineDiff(const std::string& a, const std::string& b) {
  std::istringstream sa(a), sb(b);
  std::string la, lb, prev, out;
  int shown = 0;
  while (shown < 8) {
    const bool ga = static_cast<bool>(std::getline(sa, la));
    const bool gb = static_cast<bool>(std::getline(sb, lb));
    if (!ga && !gb) break;
    if (la != lb) {
      out += "  after: " + prev + "\n  - " + la + "\n  + " + lb + "\n";
      ++shown;
    }
    prev = la;
  }
  return out;
}

// Every value object of the view (an object with "path" and "kind").
void CollectValues(const rapidjson::Value& v, std::vector<const rapidjson::Value*>& out) {
  if (v.IsObject()) {
    if (v.HasMember("path") && v.HasMember("kind") && v.HasMember("unit")) {
      out.push_back(&v);
      return;
    }
    for (auto it = v.MemberBegin(); it != v.MemberEnd(); ++it) CollectValues(it->value, out);
  } else if (v.IsArray()) {
    for (const auto& e : v.GetArray()) CollectValues(e, out);
  }
}

class DeckViewTest : public ::testing::Test {
protected:
  static void SetUpTestSuite() {
    rapidjson::Document schema_doc;
    schema_doc.Parse(DeckViewSchema().c_str());
    ASSERT_FALSE(schema_doc.HasParseError());
    schema_ = new rapidjson::SchemaDocument(schema_doc);
  }
  static void TearDownTestSuite() {
    delete schema_;
    schema_ = nullptr;
  }

  // Validation errors of `view` against the schema ("" when valid).
  static std::string Validate(const rapidjson::Document& view) {
    rapidjson::SchemaValidator validator(*schema_);
    if (view.Accept(validator)) return {};
    rapidjson::StringBuffer where, keyword;
    validator.GetInvalidSchemaPointer().StringifyUriFragment(where);
    validator.GetInvalidDocumentPointer().StringifyUriFragment(keyword);
    return std::string("schema ") + where.GetString() + " (" + validator.GetInvalidSchemaKeyword() + ") at " +
           keyword.GetString();
  }

  static rapidjson::SchemaDocument* schema_;
};

rapidjson::SchemaDocument* DeckViewTest::schema_ = nullptr;

TEST_F(DeckViewTest, EmptyDeckViewValidates) {
  UserData data;
  rapidjson::Document view;
  Parse(view, DeckView(data));
  EXPECT_EQ(Validate(view), "");
  EXPECT_EQ(view["view_version"].GetInt(), kDeckViewVersion);
}

// Every value of every example deck: its unit_category is a key of the unit
// manifest (and the unit parses into it unless custom), its unit_display is
// the manifest's display form, every choice has a label, and every layer
// value has a group.
TEST_F(DeckViewTest, ValuesCarryUnitCategoriesChoiceLabelsAndLayerGroups) {
  rapidjson::Document units;
  Parse(units, UnitManifest());
  std::set<std::string> keys;
  for (const auto& c : units["categories"].GetArray()) keys.insert(c["key"].GetString());
  std::map<std::string, int> custom;
  std::set<std::string> groups;
  for (const auto& deck : ExampleDecks()) {
    SCOPED_TRACE(deck.filename().string());
    UserData data;
    ASSERT_NO_THROW(LoadFromJson(data, deck.string()));
    data.EvaluateAllExpressions();
    rapidjson::Document view;
    Parse(view, DeckView(data));
    std::vector<const rapidjson::Value*> values;
    CollectValues(view, values);
    for (const auto* v : values) {
      const std::string path = (*v)["path"].GetString(), unit = (*v)["unit"].GetString();
      const std::string category = (*v)["unit_category"].GetString();
      if (unit.empty()) {
        EXPECT_EQ(category, "") << path;
      } else {
        EXPECT_TRUE(keys.count(category)) << path << ": " << unit << " -> " << category;
        if (category == "custom") ++custom[unit];
        else EXPECT_TRUE(CheckUnit(unit, category).ok) << path << ": " << unit;
      }
      EXPECT_EQ((*v)["unit_display"].GetString(), UnitDisplay(unit)) << path;
      for (const auto& c : (*v)["choices"].GetArray())
        EXPECT_FALSE(std::string(c["label"].GetString()).empty()) << path << " " << c["name"].GetString();
    }
    for (const auto& layer : view["layers"].GetArray()) {
      for (const auto& v : layer["values"].GetArray()) {
        ASSERT_TRUE(v.HasMember("group")) << v["path"].GetString();
        groups.insert(v["group"].GetString());
      }
      for (const auto& c : layer["composition"].GetArray())
        if (c["mass_fraction"].IsObject()) EXPECT_STREQ(c["mass_fraction"]["group"].GetString(), "composition");
    }
  }
  // Only units no category describes stay custom: a polynomial's 1/Pa^n or
  // W/Pa^n, a fitted rate law's own exponent, a currency, a void resistance.
  for (const auto& [unit, n] : custom)
    EXPECT_TRUE(unit.find("Pa^") != std::string::npos || unit.find("lambda") != std::string::npos ||
                unit.find("bar^") != std::string::npos || unit == "GBP" || unit == "Pa.s/m" || unit == "W/Pa")
        << unit << " (" << n << " values)";
  for (const char* g : {"geometry", "momentum", "film", "dispersion", "heat_dispersion", "internal_heat_transfer",
                        "external_heat_transfer"})
    EXPECT_TRUE(groups.count(g)) << g;
}

TEST(Manifests, ChoiceLabels) {
  EXPECT_EQ(ChoiceLabel("layer[3].momentum_model", "ergun"), FindKind(ModelFamily::Momentum, "ergun")->label);
  EXPECT_EQ(ChoiceLabel("layer[1].film_correlation", "wakao_funazkri"), "Wakao-Funazkri");
  EXPECT_EQ(ChoiceLabel("bed.thermal_equilibrium_mode", "ltne"), "Local thermal non-equilibrium (LTNE)");
  EXPECT_EQ(ChoiceLabel("adsorbent[1].mixing_rule", "iast"), "IAST");
  EXPECT_EQ(ChoiceLabel("adsorbent[1].mixing_rule", "none"), "None");
  EXPECT_EQ(ChoiceLabel("adsorbent[2].kinetics[CarbonDioxide].capacity_factor_mode", "secant"),
            FindKind(ModelFamily::RateCoefficient, "series_resistance")->capacity_modes[1].label);
  EXPECT_EQ(ChoiceLabel("fluid.gas_heat_capacity_mode", "constant"), "Constant");
  EXPECT_EQ(ChoiceLabel("kpi.reaction.key_reactant", "CarbonDioxide"), "CarbonDioxide");
  EXPECT_EQ(ChoiceLabel("energy_balance.energy_balance_mode", "non_isothermal"), "Non-isothermal");
}

// Every parameter symbol is the docs' own: it occurs in the doc file the
// generator took it from (scripts/docs/gen_parameter_symbols.py), and the
// manifest and the registry carry it.
TEST(Manifests, ParameterSymbolsComeFromTheDocs) {
  const auto sources = ParameterSymbolSources();
  EXPECT_GT(sources.size(), 100u);
  std::map<std::string, std::string> docs;
  for (const auto& s : sources) {
    SCOPED_TRACE(s.family + "." + s.kind + "." + s.parameter);
    if (!docs.count(s.doc)) {
      std::ifstream in(kExamplesRoot.parent_path() / "docs" / s.doc);
      ASSERT_TRUE(in) << s.doc;
      std::stringstream ss;
      ss << in.rdbuf();
      docs[s.doc] = ss.str();
    }
    EXPECT_FALSE(s.symbol.empty());
    EXPECT_NE(docs[s.doc].find(s.symbol), std::string::npos) << s.symbol << " not in " << s.doc;
    EXPECT_EQ(ParameterSymbol(s.family, s.kind, s.parameter), s.symbol);
  }
  EXPECT_EQ(ParameterSymbol("isotherm", "sips", "q_sat"), "q_{sat}");
  EXPECT_EQ(ParameterSymbol("isotherm", "toth_2", "dH0"), "\\Delta H_0");
  EXPECT_EQ(ParameterSymbol("isotherm", "sips", "no_such"), "");
  EXPECT_EQ(KindParameterSymbol(IsothermKind(IsothermType::SIPS), "b"), "b");
  EXPECT_EQ(KindParameterSymbol(*FindKind(ModelFamily::InternalHeatTransfer, "leva"), "leva_eta1"), "\\eta_1");
  rapidjson::Document m;
  Parse(m, ModelKindManifest());
  bool seen = false;
  for (const auto& k : m["isotherm"].GetArray())
    if (std::string(k["tag"].GetString()) == "sips")
      for (const auto& p : k["parameters"].GetArray())
        if (std::string(p["name"].GetString()) == "q_sat") seen = std::string(p["symbol"].GetString()) == "q_{sat}";
  EXPECT_TRUE(seen);
  // The registry entry of a live isotherm parameter carries it too.
  UserData data;
  ASSERT_NO_THROW(LoadFromJson(data, (kDecks / "Perez2019_A.json").string()));
  ParameterRegistry registry(data);
  int with_symbol = 0;
  for (const auto& p : registry.All())
    if (!p.Info().symbol.empty()) ++with_symbol;
  EXPECT_GT(with_symbol, 0);
}

TEST(Manifests, IsothermKindsCarryTheirFlags) {
  rapidjson::Document m;
  Parse(m, ModelKindManifest());
  const auto& iso = m["isotherm"];
  ASSERT_EQ(iso.Size(), IsothermKindDescriptors().size());
  for (rapidjson::SizeType i = 0; i < iso.Size(); ++i) {
    const auto& d = IsothermKindDescriptors()[i];
    EXPECT_EQ(iso[i]["tag"].GetString(), d.tag);
    EXPECT_EQ(iso[i]["label"].GetString(), d.label);
    EXPECT_EQ(iso[i]["competitive"].GetBool(), d.competitive);
    EXPECT_EQ(iso[i]["iast"].GetBool(), d.iast != IastFamily::None);
    EXPECT_EQ(iso[i]["parameters"].Size(), d.parameters.size());
    if (d.has_pair) EXPECT_STREQ(iso[i]["paired"].GetString(), IsothermKindString(d.pair));
    else EXPECT_TRUE(iso[i]["paired"].IsNull());
  }
}

TEST_F(DeckViewTest, ShowsTheStoredSensitivityStudy) {
  UserData data;
  rapidjson::Document empty;
  Parse(empty, DeckView(data));
  EXPECT_EQ(empty["sensitivity"]["inputs"].Size(), 0u);
  EXPECT_EQ(empty["sensitivity"]["outputs"].Size(), 0u);
  EXPECT_EQ(empty["sensitivity"]["settings"].Size(), 0u);

  data.sensitivity_study.inputs = {sensitivity::Uniform("step[1].time", 50.0, 70.0),
                                   sensitivity::Triangular("layer[1].bed_void_fraction", 0.38, 0.4, 0.43),
                                   sensitivity::Normal("wall.thickness", 0.004, 0.0005, 0.0)};
  data.sensitivity_study.outputs = {"CarbonDioxide.purity", "CarbonDioxide.recovery"};
  data.sensitivity_study.policy.settings = {{"css.state_tolerance", "5e-6"}};
  rapidjson::Document view;
  Parse(view, DeckView(data));
  EXPECT_EQ(Validate(view), "");
  const auto& s = view["sensitivity"];
  EXPECT_GT(s["values"].Size(), 0u);
  ASSERT_EQ(s["inputs"].Size(), 3u);
  EXPECT_STREQ(s["inputs"][0]["path"].GetString(), "step[1].time");
  EXPECT_STREQ(s["inputs"][0]["distribution"].GetString(), "uniform");
  EXPECT_DOUBLE_EQ(s["inputs"][0]["lower"].GetDouble(), 50.0);
  EXPECT_DOUBLE_EQ(s["inputs"][0]["upper"].GetDouble(), 70.0);
  EXPECT_TRUE(s["inputs"][0]["mode"].IsNull());
  EXPECT_STREQ(s["inputs"][1]["distribution"].GetString(), "triangular");
  EXPECT_DOUBLE_EQ(s["inputs"][1]["mode"].GetDouble(), 0.4);
  EXPECT_STREQ(s["inputs"][2]["distribution"].GetString(), "normal");
  EXPECT_DOUBLE_EQ(s["inputs"][2]["mean"].GetDouble(), 0.004);
  EXPECT_DOUBLE_EQ(s["inputs"][2]["sd"].GetDouble(), 0.0005);
  EXPECT_DOUBLE_EQ(s["inputs"][2]["lower"].GetDouble(), 0.0);
  EXPECT_TRUE(s["inputs"][2]["upper"].IsNull());
  ASSERT_EQ(s["outputs"].Size(), 2u);
  EXPECT_STREQ(s["outputs"][1].GetString(), "CarbonDioxide.recovery");
  ASSERT_EQ(s["settings"].Size(), 1u);
  EXPECT_STREQ(s["settings"][0]["path"].GetString(), "css.state_tolerance");
  EXPECT_STREQ(s["settings"][0]["text"].GetString(), "5e-6");
}

TEST_F(DeckViewTest, SchemaEnumeratesTheBuilderKinds) {
  rapidjson::Document schema;
  Parse(schema, DeckViewSchema());
  const auto& iso = schema["definitions"]["AdsorbentComponent"]["properties"]["isotherm"]["enum"];
  std::set<std::string> kinds;
  for (const auto& k : iso.GetArray()) kinds.insert(k.GetString());
  for (const auto& k : build::IsothermKinds()) EXPECT_TRUE(kinds.count(k)) << k;
  const auto& shape = schema["definitions"]["Bed"]["properties"]["shape"]["enum"];
  EXPECT_EQ(shape.Size(), build::BedShapeKinds().size());
}

// Every example deck: the view validates, lists every registry entry exactly
// once (nothing under "other"), shows enumerated values with their choice
// names, and setting every value back by path leaves the deck unchanged.
TEST_F(DeckViewTest, ExampleDecksValidateAndRoundTrip) {
  const auto decks = ExampleDecks();
  ASSERT_GE(decks.size(), 30u);
  for (const auto& deck : decks) {
    SCOPED_TRACE(deck.filename().string());
    // One loaded deck throughout: connection pair ids are numbered at load.
    UserData data;
    ASSERT_NO_THROW(LoadFromJson(data, deck.string()));
    data.EvaluateAllExpressions();
    const std::string before = Snapshot(data);
    rapidjson::Document view;
    Parse(view, DeckView(data));
    EXPECT_EQ(Validate(view), "");
    EXPECT_EQ(view["other"]["values"].Size(), 0u) << Write(view["other"]);
    // The cost estimate and the study settings have their nodes; each KPI
    // entry claims its tracked flag.
    EXPECT_GT(view["cost"]["values"].Size(), 0u);
    EXPECT_GT(view["sensitivity"]["values"].Size(), 0u);
    for (const auto& k : view["kpis"].GetArray()) EXPECT_EQ(k["values"].Size(), 1u) << Write(k);

    std::vector<const rapidjson::Value*> values;
    CollectValues(view, values);
    ParameterRegistry registry(data);
    std::map<std::string, int> seen;
    for (const auto* v : values) ++seen[(*v)["path"].GetString()];
    EXPECT_EQ(values.size(), registry.Size());
    for (const auto& p : registry.All()) EXPECT_EQ(seen[p.Path()], 1) << p.Path();

    for (const auto* v : values) {
      const auto& value = *v;
      const std::string path = value["path"].GetString();
      if (value["choices"].Size() > 0) {
        EXPECT_TRUE(value["choice"].IsString()) << path;
      }
      Parameter* p = registry.Find(path);
      ASSERT_NE(p, nullptr) << path;
      const std::string kind = value["kind"].GetString();
      if (kind == "expression" || kind == "string") {
        p->SetText(value["text"].GetString());
      } else if (kind == "boolean") {
        p->SetValue(value["value"].GetBool() ? 1.0 : 0.0);
      } else if (value["value"].IsNumber()) {
        p->SetValue(value["value"].GetDouble());
      }
    }
    data.EvaluateAllExpressions();
    const std::string after = Snapshot(data);
    EXPECT_TRUE(after == before) << LineDiff(before, after);
  }
}

TEST_F(DeckViewTest, ViewNodesClaimTheirOwnValues) {
  UserData data;
  ASSERT_NO_THROW(LoadFromJson(data, (kDecks / "Perez2019_A.json").string()));
  data.EvaluateAllExpressions();
  rapidjson::Document view;
  Parse(view, DeckView(data));
  ASSERT_GT(view["steps"].Size(), 0u);
  for (const auto& step : view["steps"].GetArray()) {
    const std::string sp = "step[" + std::to_string(step["id"].GetInt()) + "].";
    for (const auto& v : step["values"].GetArray())
      EXPECT_EQ(std::string(v["path"].GetString()).rfind(sp, 0), 0u) << v["path"].GetString();
    for (const char* end : {"bottom", "top"})
      for (const auto& s : step[end]["streams"].GetArray()) {
        const std::string ep = "endpoint[" + std::to_string(s["endpoint"].GetInt()) + "].";
        for (const auto& v : s["values"].GetArray())
          EXPECT_EQ(std::string(v["path"].GetString()).rfind(ep, 0), 0u) << v["path"].GetString();
      }
  }
  // Enumerated layer values carry their names.
  bool found = false;
  for (const auto& v : view["layers"][0]["values"].GetArray()) {
    if (std::string(v["key"].GetString()) != "momentum_model") continue;
    found = true;
    EXPECT_TRUE(v["choice"].IsString());
    EXPECT_GT(v["choices"].Size(), 1u);
  }
  EXPECT_TRUE(found);
}

// A stream's view type is its tag in the stream kind table, the tag that
// set_stream_kind takes, and an end's kind is its tag in the boundary kind
// table (set_boundary_kind). A front end can then show them with the kind lists
// and need not translate (the view once said "stream" for "flow").
TEST_F(DeckViewTest, StreamTypesAndEndKindsAreKindTags) {
  const auto& tags = KindTags(ModelFamily::Stream);
  const auto& end_tags = KindTags(ModelFamily::Boundary);
  rapidjson::Document schema;
  Parse(schema, DeckViewSchema());
  std::vector<std::string> schema_end_kinds;
  for (const auto& t : schema["definitions"]["End"]["properties"]["kind"]["enum"].GetArray())
    schema_end_kinds.push_back(t.GetString());
  EXPECT_EQ(schema_end_kinds, end_tags);
  std::vector<std::string> schema_types;
  for (const auto& t : schema["definitions"]["Stream"]["properties"]["type"]["enum"].GetArray())
    schema_types.push_back(t.GetString());
  std::vector<std::string> expected(tags.begin(), tags.end());
  expected.push_back("unsupported");
  EXPECT_EQ(schema_types, expected);

  std::set<std::string> seen;
  for (const auto& deck : ExampleDecks()) {
    UserData data;
    ASSERT_NO_THROW(LoadFromJson(data, deck.string())) << deck;
    rapidjson::Document view;
    Parse(view, DeckView(data));
    for (const auto& step : view["steps"].GetArray())
      for (const char* end : {"bottom", "top"}) {
        const std::string end_kind = step[end]["kind"].GetString();
        EXPECT_NE(std::find(end_tags.begin(), end_tags.end(), end_kind), end_tags.end()) << deck << ": " << end_kind;
        for (const auto& st : step[end]["streams"].GetArray()) {
          const std::string type = st["type"].GetString();
          EXPECT_NE(std::find(tags.begin(), tags.end(), type), tags.end()) << deck << ": " << type;
          seen.insert(type);
        }
      }
  }
  EXPECT_TRUE(seen.count("flow")) << "no example deck has a set-flow stream";
}

// The connection node of the stream with this endpoint id.
const rapidjson::Value& ConnectionNode(const rapidjson::Document& view, size_t endpoint) {
  static const rapidjson::Value kNone;
  for (const auto& step : view["steps"].GetArray())
    for (const char* end : {"bottom", "top"})
      for (const auto& st : step[end]["streams"].GetArray())
        if (st["endpoint"].GetUint64() == endpoint) return st["connection"];
  return kNone;
}

// "sets", "replays", "null", or "missing" when the field is not there.
std::string FlowRole(const rapidjson::Document& view, size_t endpoint) {
  const auto& c = ConnectionNode(view, endpoint);
  if (!c.IsObject() || !c.HasMember("flow_role")) return "missing";
  return c["flow_role"].IsNull() ? "null" : c["flow_role"].GetString();
}

// The view says which stream of a set-flow pair sets the flow, and agrees with
// the solver's SetsConnectedFlow once the checks before a run have copied the
// directions to the streams. The view itself needs no check and no run: it is
// taken right after the build, a load and an edit of a direction.
TEST_F(DeckViewTest, ConnectionsSayWhichSetFlowStreamSetsTheFlow) {
  struct Case { const char* first; const char* second; const char* first_role; const char* second_role; };
  // The first stream has the lower endpoint id.
  const Case cases[] = {{"outlet", "inlet", "sets", "replays"},
                        {"inlet", "outlet", "replays", "sets"},
                        {"outlet", "outlet", "sets", "replays"},
                        {"inlet", "inlet", "sets", "replays"}};
  const auto file = fs::temp_directory_path() / "skarstrom_deck_view_flow_role.json";
  for (const Case& c : cases) {
    SCOPED_TRACE(std::string(c.first) + " / " + c.second);
    UserData data;
    size_t ids[2];
    const char* directions[2] = {c.first, c.second};
    for (int i = 0; i < 2; ++i) {
      const size_t step = build::AddStep(data, "Step " + std::to_string(i));
      build::SetFlowBoundary(data, step, "top", directions[i]);
      ids[i] = build::AddStream(data, step, "top", "Stream " + std::to_string(i), "molar_flow", "constant");
    }
    ASSERT_LT(ids[0], ids[1]);
    build::Connect(data, ids[0], ids[1]);

    auto expect_roles = [&](UserData& d, const char* first, const char* second, const char* when) {
      SCOPED_TRACE(when);
      rapidjson::Document view;
      Parse(view, DeckView(d));
      EXPECT_EQ(Validate(view), "");
      EXPECT_EQ(FlowRole(view, ids[0]), first);
      EXPECT_EQ(FlowRole(view, ids[1]), second);
      // The solver's answer, with the directions as the checks before a run set them.
      for (auto& h : d.cycle.Endpoints()) {
        std::string error;
        h.boundary->PerformChecks(error, d.fluid);
      }
      for (auto& h : d.cycle.Endpoints()) {
        const auto* s = dynamic_cast<BoundaryStream*>(h.stream);
        ASSERT_NE(s, nullptr);
        EXPECT_EQ(s->SetsConnectedFlow(), FlowRole(view, h.id) == "sets") << "endpoint " << h.id;
      }
    };
    expect_roles(data, c.first_role, c.second_role, "built");

    SaveToJson(data, file.string());
    UserData loaded;
    LoadFromJson(loaded, file.string());
    expect_roles(loaded, c.first_role, c.second_role, "loaded");

    // Turn the first stream's boundary round, with no check before the view.
    for (auto& h : loaded.cycle.Endpoints())
      if (h.id == ids[0])
        h.boundary->direction_ = h.boundary->direction_ == BoundaryDirection::INLET ? BoundaryDirection::OUTLET
                                                                                    : BoundaryDirection::INLET;
    const bool first_is_outlet = std::string(c.first) == "inlet";
    const bool second_is_outlet = std::string(c.second) == "outlet";
    const bool first_sets = first_is_outlet || !second_is_outlet;
    expect_roles(loaded, first_sets ? "sets" : "replays", first_sets ? "replays" : "sets", "direction edited");
  }
  fs::remove(file);
}

// With any other partner a pressure sets the flow: no role on either end.
TEST_F(DeckViewTest, AConnectionWithAPressureDrivenEndHasNoFlowRole) {
  for (const std::string& partner : {std::string("valve"), std::string("pump"), std::string("pressure")}) {
    SCOPED_TRACE(partner);
    UserData data;
    const size_t donor = build::AddStep(data, "Donor");
    build::SetFlowBoundary(data, donor, "top", "outlet");
    const size_t draw = build::AddStream(data, donor, "top", "Draw", "molar_flow", "constant");
    const size_t receiver = build::AddStep(data, "Receiver");
    size_t other = 0;
    if (partner == "pressure") {
      other = build::SetPressureBoundary(data, receiver, "top", "inlet", "constant");
    } else {
      build::SetFlowBoundary(data, receiver, "top", "inlet");
      other = partner == "valve" ? build::AddValveStream(data, receiver, "top", "In", "constant")
                                 : build::AddPumpStream(data, receiver, "top", "In", "constant", "isothermal", "constant");
    }
    build::Connect(data, draw, other);
    rapidjson::Document view;
    Parse(view, DeckView(data));
    EXPECT_EQ(Validate(view), "");
    EXPECT_EQ(ConnectionNode(view, draw)["partner_endpoint"].GetUint64(), other);
    EXPECT_EQ(FlowRole(view, draw), "null");
    if (partner != "pressure") EXPECT_EQ(FlowRole(view, other), "null");
  }
}

// Lines and connections in one deck: the set-flow pair keeps its roles, the
// free endpoint shows its line, and a connected end that is put on a line loses
// its connection (the two exclude each other).
TEST_F(DeckViewTest, ASetFlowPairKeepsItsRolesInADeckWithLines) {
  UserData data;
  const size_t receiver = build::AddStep(data, "Purge");
  build::SetFlowBoundary(data, receiver, "top", "inlet");
  const size_t in = build::AddStream(data, receiver, "top", "In", "molar_flow", "constant");
  build::SetFlowBoundary(data, receiver, "bottom", "outlet");
  const size_t vent = build::AddValveStream(data, receiver, "bottom", "Vent", "constant");
  const size_t donor = build::AddStep(data, "Feed");
  build::SetFlowBoundary(data, donor, "top", "outlet");
  const size_t draw = build::AddStream(data, donor, "top", "Draw", "molar_flow", "constant");
  build::Connect(data, in, draw);
  const size_t line = build::AddLine(data, "sink", "Vent header");
  build::SetLine(data, vent, line);

  auto expect_pair = [&](UserData& d, const char* when) {
    SCOPED_TRACE(when);
    rapidjson::Document view;
    Parse(view, DeckView(d));
    EXPECT_EQ(Validate(view), "");
    ASSERT_EQ(view["lines"].Size(), 1u);
    ASSERT_EQ(view["lines"][0]["endpoints"].Size(), 1u);
    EXPECT_EQ(view["lines"][0]["endpoints"][0].GetUint64(), vent);
    EXPECT_EQ(FlowRole(view, draw), "sets");
    EXPECT_EQ(FlowRole(view, in), "replays");
    EXPECT_TRUE(ConnectionNode(view, vent).IsNull());
  };
  expect_pair(data, "built");
  const auto file = fs::temp_directory_path() / "skarstrom_deck_view_flow_role_lines.json";
  SaveToJson(data, file.string());
  UserData loaded;
  LoadFromJson(loaded, file.string());
  fs::remove(file);
  expect_pair(loaded, "loaded");

  std::string error;
  ASSERT_TRUE(SetEndpointLine(data, draw, line, error)) << error;
  rapidjson::Document view;
  Parse(view, DeckView(data));
  EXPECT_EQ(Validate(view), "");
  EXPECT_TRUE(ConnectionNode(view, draw).IsNull());
  EXPECT_TRUE(ConnectionNode(view, in).IsNull());
}

// ---- manifests ------------------------------------------------------------------

TEST(Manifests, KpisFollowTheEngineKpiList) {
  const auto& names = sensitivity::KPINames();
  std::vector<std::string> scalars;
  for (const auto& k : KpiDefinitions()) {
    EXPECT_FALSE(k.label.empty()) << k.key;
    EXPECT_FALSE(k.description.empty()) << k.key;
    EXPECT_TRUE(CheckUnit(k.unit).ok) << k.key << " unit " << k.unit;
    if (!k.per_step && !k.diagnostic && !k.reaction && !k.lifetime) scalars.push_back(k.key);
    EXPECT_FALSE(k.reaction && k.diagnostic) << k.key;
  }
  // The reaction KPIs a study can watch follow the scalars.
  for (const char* r : {"conversion", "selectivity", "reaction_yield", "space_time_yield", "peak_temperature"}) {
    scalars.emplace_back(r);
  }
  EXPECT_EQ(scalars, names);
  // Reported KPIs first, then the diagnostics.
  const auto& defs = KpiDefinitions();
  bool seen_diagnostic = false;
  for (const auto& k : defs) {
    if (k.diagnostic) seen_diagnostic = true;
    else EXPECT_FALSE(seen_diagnostic) << k.key << " follows a diagnostic";
  }
  EXPECT_TRUE(seen_diagnostic);
  rapidjson::Document doc;
  Parse(doc, KpiManifest());
  EXPECT_EQ(doc.Size(), KpiDefinitions().size());
  for (const auto& v : doc.GetArray()) EXPECT_TRUE(v["better"].IsString()) << v["key"].GetString();
}

TEST(Manifests, KpisSayWhichDirectionIsBetter) {
  std::map<std::string, std::string> better;
  for (const auto& k : KpiDefinitions()) {
    EXPECT_TRUE(k.better == "higher" || k.better == "lower" || k.better == "none") << k.key << ": " << k.better;
    better[k.key] = k.better;
  }
  EXPECT_EQ(better.at("purity"), "higher");
  EXPECT_EQ(better.at("recovery"), "higher");
  EXPECT_EQ(better.at("productivity_mass"), "higher");
  EXPECT_EQ(better.at("energy_consumption"), "lower");
  EXPECT_EQ(better.at("electrical_energy"), "lower");
  EXPECT_EQ(better.at("carbon_use_rate"), "lower");
  EXPECT_EQ(better.at("peak_temperature_position"), "none");
  EXPECT_EQ(better.at("mass_balance_error"), "none");
  // Every reported scalar a study can watch has a direction, and each
  // trapezoid twin has the direction of its KPI.
  for (const auto& name : sensitivity::KPINames()) EXPECT_NE(better.at(name), "none") << name;
  for (const auto& [key, dir] : better)
    if (key.rfind("trapezoid_", 0) == 0) EXPECT_EQ(dir, better.at(key.substr(10))) << key;
}

TEST(Manifests, WarningsMatchTheSettingsAndOperatingLimits) {
  std::set<std::string> keys, settings;
  for (const auto& w : WarningDefinitions()) {
    EXPECT_TRUE(keys.insert(w.key).second) << w.key;
    EXPECT_TRUE(w.phase == "start" || w.phase == "end") << w.key;
    EXPECT_FALSE(w.message.empty()) << w.key;
    if (!w.setting.empty()) {
      settings.insert(w.setting);
      EXPECT_EQ(w.setting, "settings.warn_" + w.key);
    }
  }
  for (const char* limit : kOperatingLimitList) EXPECT_TRUE(keys.count(limit)) << limit;
  // Every run-health code has its entry, keyed by the code in lower case.
  for (const char* code : kRunHealthCodeList) {
    const auto it = std::find_if(WarningDefinitions().begin(), WarningDefinitions().end(),
                                 [&](const WarningDefinition& w) { return w.code == code; });
    ASSERT_NE(it, WarningDefinitions().end()) << code;
    std::string key = code;
    for (auto& ch : key) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    EXPECT_EQ(it->key, key);
    EXPECT_FALSE(it->setting.empty()) << code;
  }
  // Every warning switch of the registry has its manifest entry, and back.
  std::set<std::string> registry_switches;
  for (const auto* f : StaticFieldsInSection("settings")) {
    const std::string path = std::string("settings.") + f->key;
    if (path.rfind("settings.warn_", 0) == 0) registry_switches.insert(path);
  }
  EXPECT_EQ(settings, registry_switches);
  rapidjson::Document doc;
  Parse(doc, WarningManifest());
  EXPECT_EQ(doc.Size(), WarningDefinitions().size());
}

TEST(Manifests, SuggestedUnitsParseIntoTheirCategory) {
  rapidjson::Document doc;
  Parse(doc, UnitManifest());
  ASSERT_TRUE(doc["categories"].IsArray());
  // The user-variable categories, in the builder's order, then the others.
  std::vector<std::string> variable_categories;
  std::set<std::string> keys;
  for (const auto& c : doc["categories"].GetArray()) {
    EXPECT_TRUE(keys.insert(c["key"].GetString()).second) << c["key"].GetString();
    if (c["variable_category"].GetBool()) variable_categories.emplace_back(c["key"].GetString());
    else EXPECT_EQ(variable_categories.size(), build::VariableCategoryKinds().size()) << c["key"].GetString();
  }
  EXPECT_EQ(variable_categories, build::VariableCategoryKinds());
  for (const char* k : {"inverse_pressure", "henry_coefficient", "molar_volume", "ldf2_rate_constant",
                        "molar_heat_capacity", "power", "productivity_mass", "productivity_volume"})
    EXPECT_TRUE(keys.count(k)) << k;
  size_t units = 0;
  for (const auto& c : doc["categories"].GetArray()) {
    const std::string key = c["key"].GetString();
    EXPECT_TRUE(c["si_display"].IsString()) << key;
    for (const auto& u : c["units"].GetArray()) {
      ++units;
      const std::string symbol = u["symbol"].GetString();
      const UnitCheck check = CheckUnit(symbol, key);
      EXPECT_TRUE(check.ok) << key << ": " << symbol << " " << check.message;
      EXPECT_TRUE(u["factor"].IsNumber()) << symbol;
      // The display form parses to the same unit.
      const std::string display = u["display"].GetString();
      const UnitCheck shown = CheckUnit(display, key);
      EXPECT_TRUE(shown.ok) << key << ": " << display << " " << shown.message;
      EXPECT_DOUBLE_EQ(shown.factor, check.factor) << display;
      EXPECT_DOUBLE_EQ(shown.offset, check.offset) << display;
    }
    // The SI unit of the category is a suggested unit too.
    const std::string si = c["si_unit"].GetString();
    if (!si.empty()) EXPECT_TRUE(CheckUnit(si, key).ok) << key << " SI unit " << si;
  }
  EXPECT_GT(units, 60u);
  for (const auto& o : doc["overrides"].GetArray()) EXPECT_TRUE(CheckUnit(o["symbol"].GetString()).ok);
}

TEST(Manifests, UnitDisplayForms) {
  EXPECT_EQ(UnitDisplay("m3/s"), "m\xC2\xB3/s");
  EXPECT_EQ(UnitDisplay("W/(m2-K)"), "W/(m\xC2\xB2\xC2\xB7K)");
  EXPECT_EQ(UnitDisplay("W/m2-K"), "W/(m\xC2\xB2\xC2\xB7K)");  // the parser's denominator
  EXPECT_EQ(UnitDisplay("J/kg-K"), "J/(kg\xC2\xB7K)");
  EXPECT_EQ(UnitDisplay("Pa.s/m"), "Pa\xC2\xB7s/m");
  EXPECT_EQ(UnitDisplay("mol/(kg-s-bar^1)"), "mol/(kg\xC2\xB7s\xC2\xB7" "bar\xC2\xB9)");
  EXPECT_EQ(UnitDisplay("Pa.s"), "Pa\xC2\xB7s");
  EXPECT_EQ(UnitDisplay("s^-1"), "s\xE2\x81\xBB\xC2\xB9");
  EXPECT_EQ(UnitDisplay("degC"), "\xC2\xB0" "C");
  EXPECT_EQ(UnitDisplay("um"), "\xC2\xB5m");
  EXPECT_EQ(UnitDisplay("ug/L"), "\xC2\xB5g/L");
  EXPECT_EQ(UnitDisplay("1/Pa"), "1/Pa");
  EXPECT_EQ(UnitDisplay("kg/(mol-s)"), "kg/(mol\xC2\xB7s)");
  EXPECT_EQ(UnitDisplay("-"), "-");
  EXPECT_EQ(UnitDisplay(""), "");
  EXPECT_EQ(UnitDisplay("mol/mol"), "mol/mol");
  EXPECT_EQ(UnitDisplay("Nm3/h"), "Nm\xC2\xB3/h");
}

TEST(Manifests, EveryModelKindParameterUnitHasACategory) {
  // The units of the model-kind parameters (isotherms, rate models, pumps...)
  // and of the KPIs each parse into a named category of the unit manifest;
  // only the pump polynomials' 1/Pa^n and W/Pa^n (n > 1) are custom. A
  // profile parameter's "@" is the unit of the profiled quantity.
  rapidjson::Document doc;
  Parse(doc, UnitManifest());
  std::set<std::string> keys;
  for (const auto& c : doc["categories"].GetArray()) keys.insert(c["key"].GetString());
  std::set<std::string> custom;
  auto check = [&](const std::string& unit, const std::string& where) {
    const UnitCheck c = CheckUnit(unit);
    ASSERT_TRUE(c.ok) << where << ": " << unit << " " << c.message;
    EXPECT_TRUE(keys.count(c.category)) << where << ": " << unit << " -> " << c.category;
    if (c.category == "custom") custom.insert(unit);
  };
  for (ModelFamily family : AllModelFamilies())
    for (const KindDescriptor& k : KindDescriptors(family))
      for (const KindParameter& p : k.parameters)
        if (p.unit != "@") check(p.unit, k.tag + "." + p.name);
  for (const auto& k : KpiDefinitions()) check(k.unit, k.key);
  EXPECT_EQ(custom, (std::set<std::string>{"1/Pa^2", "1/Pa^3", "1/Pa^4", "1/Pa^5", "W/Pa^2", "W/Pa^3", "W/Pa^4",
                                            "W/Pa^5"}));
  EXPECT_EQ(CheckUnit("1/bar").category, "inverse_pressure");
  EXPECT_EQ(CheckUnit("m3/mol").category, "molar_volume");
  EXPECT_EQ(CheckUnit("kW").category, "power");
  EXPECT_TRUE(CheckUnit("kg/(kg-h)", "productivity_mass").ok);
  EXPECT_FALSE(CheckUnit("kg/(m3-h)", "productivity_mass").ok);
  EXPECT_TRUE(CheckUnit("mmol/(g-bar)", "henry_coefficient").ok);
}

TEST(Manifests, CheckUnitAcceptsWhatTheDecksUseAndRejectsNonsense) {
  // Every unit an example deck writes in a value ("2 [min]", "120 s").
  std::set<std::string> units;
  const std::regex bracket(R"(\[([^\]]+)\]\s*$)");
  for (const auto& deck : ExampleDecks()) {
    UserData data;
    ASSERT_NO_THROW(LoadFromJson(data, deck.string()));
    ParameterRegistry registry(data);
    for (const auto& p : registry.All()) {
      if (p.Info().kind != ParameterKind::Expression) continue;
      const std::string text = p.GetText();
      std::smatch m;
      double number = 0.0;
      std::string unit;
      if (std::regex_search(text, m, bracket)) units.insert(m[1].str());
      else if (SplitQuantity(text, number, unit)) units.insert(unit);
    }
  }
  for (const auto& u : units) EXPECT_TRUE(CheckUnit(u).ok) << u << ": " << CheckUnit(u).message;

  const UnitCheck kpa = CheckUnit("kPa", "pressure");
  EXPECT_TRUE(kpa.ok);
  EXPECT_EQ(kpa.category, "pressure");
  EXPECT_DOUBLE_EQ(kpa.factor, 1000.0);
  const UnitCheck degc = CheckUnit("degC");
  EXPECT_TRUE(degc.ok);
  EXPECT_DOUBLE_EQ(degc.offset, 273.15);
  EXPECT_TRUE(CheckUnit("%", "dimensionless").ok);

  const UnitCheck nonsense = CheckUnit("blargs/fortnightly");
  EXPECT_FALSE(nonsense.ok);
  EXPECT_FALSE(nonsense.message.empty());
  const UnitCheck wrong = CheckUnit("bar", "time");
  EXPECT_FALSE(wrong.ok);
  EXPECT_NE(wrong.message.find("pressure"), std::string::npos) << wrong.message;
}

TEST(Manifests, ExampleDeckManifestListsEveryDeck) {
  const std::string text = ExampleDeckManifest((kExamplesRoot / "example_decks.json").string(), kDecks.string());
  rapidjson::Document doc;
  Parse(doc, text);
  EXPECT_EQ(doc.Size(), ExampleDecks().size());
  for (const auto& d : doc.GetArray()) {
    EXPECT_FALSE(std::string(d["family"].GetString()).empty());
    EXPECT_FALSE(std::string(d["application"].GetString()).empty());
    EXPECT_FALSE(std::string(d["title"].GetString()).empty());
    EXPECT_FALSE(std::string(d["summary"].GetString()).empty()) << d["file"].GetString();
    EXPECT_TRUE(d["hidden"].IsBool());
    EXPECT_TRUE(d["variant_of"].IsString());
    // The title and description come from the deck, in each file version.
    const std::string file = d["file"].GetString();
    if (file == "Schell2013_20bar_40s.json") {  // version 4
      EXPECT_EQ(std::string(d["title"].GetString()), "H2 purification PSA (Schell, 2013)");
      EXPECT_NE(std::string(d["description"].GetString()).find("AP3-60"), std::string::npos);
    }
  }
}

// A front end lists the main deck in place of its variants, so a variant must
// name a listed deck of its own application.
TEST(Manifests, ExampleDeckVariantsNameAListedMainDeck) {
  namespace fs = std::filesystem;
  const fs::path dir = fs::temp_directory_path() / "adsim_example_variants";
  fs::remove_all(dir);
  fs::create_directories(dir / "decks");
  for (const char* name : {"Main", "Other"}) std::ofstream(dir / "decks" / (std::string(name) + ".json")) << "{}";
  const auto manifest = [&](const std::string& main_extra, const std::string& other_application,
                            const std::string& variant_of) {
    std::ofstream(dir / "m.json") << R"({"decks": [{"file": "Other.json", "family": "F", "application": ")"
                                  << other_application << R"(", "variant_of": ")" << variant_of
                                  << R"("}, {"file": "Main.json", "family": "F", "application": "A")" << main_extra
                                  << "}]}";
    return ExampleDeckManifest((dir / "m.json").string(), (dir / "decks").string());
  };
  rapidjson::Document doc;
  Parse(doc, manifest("", "A", "Main"));
  EXPECT_STREQ(doc[0]["variant_of"].GetString(), "Main");
  EXPECT_STREQ(doc[1]["variant_of"].GetString(), "");
  EXPECT_THROW(manifest("", "B", "Main"), std::runtime_error);     // another application
  EXPECT_THROW(manifest("", "A", "Missing"), std::runtime_error);  // no such deck
  EXPECT_THROW(manifest("", "A", "Other"), std::runtime_error);    // itself
  EXPECT_THROW(manifest(R"(, "hidden": true)", "A", "Main"), std::runtime_error);
  fs::remove_all(dir);
}

TEST(Manifests, ComponentsHaveFormulaAndMolarMass) {
  rapidjson::Document root;
  Parse(root, ComponentManifest());
  EXPECT_FALSE(std::string(root["cp_reference"].GetString()).empty());
  const auto& doc = root["components"];
  EXPECT_EQ(doc.Size(), Components::componentNames.size());
  for (const auto& c : doc.GetArray()) {
    const std::string name = c["name"].GetString();
    // A component with a Cp polynomial names its species; a held one has none.
    EXPECT_EQ(std::string(c["cp_species"].GetString()).empty(), !c["ideal_gas_heat_capacity"].GetBool()) << name;
    EXPECT_TRUE(c["molar_mass"].IsNumber()) << name;
    EXPECT_FALSE(std::string(c["cas"].GetString()).empty()) << name;
  }
  const ComponentInfo co2 = DescribeComponent("CarbonDioxide");
  EXPECT_EQ(co2.formula, "CO2");
  EXPECT_EQ(co2.cas, "124-38-9");
  EXPECT_NEAR(co2.molar_mass, 0.04401, 1e-4);
  EXPECT_TRUE(co2.ideal_gas_heat_capacity);
}

// A layer's view lists the geometry its inputs give (LayerGeometrySummary)
// as read-only {key, label, unit, value} entries; a packed layer has the
// void fraction, hydraulic diameter, a_v and dp / 2. The particle diameter stays in a structured
// layer's values: the registry lists it (its path is kept for sweeps), and
// the view lists every registry entry once.
TEST_F(DeckViewTest, StructuredLayerViewCarriesDerivedGeometry) {
  for (const std::string kind : {"packed", "monolith", "laminate"}) {
    SCOPED_TRACE(kind);
    UserData data;
    ASSERT_NO_THROW(LoadFromJson(data, (kDecks / "Perez2019_A.json").string()));
    auto& layer = data.bed.layers_.layers_.front();
    build::SetLayerKind(data, layer.id_, kind);
    data.EvaluateAllExpressions();
    rapidjson::Document view;
    Parse(view, DeckView(data));
    EXPECT_EQ(Validate(view), "");
    EXPECT_EQ(view["other"]["values"].Size(), 0u);
    const auto& lv = view["layers"][0];
    ASSERT_TRUE(lv.HasMember("derived"));
    std::map<std::string, const rapidjson::Value*> derived;
    for (const auto& e : lv["derived"].GetArray()) {
      EXPECT_TRUE(CheckUnit(e["unit"].GetString()).ok) << e["key"].GetString();
      EXPECT_FALSE(std::string(e["label"].GetString()).empty());
      derived[e["key"].GetString()] = &e;
    }
    bool has_dp = false;
    for (const auto& v : lv["values"].GetArray()) has_dp = has_dp || std::string(v["key"].GetString()) == "particle_diameter";
    EXPECT_TRUE(has_dp);
    const LayerGeometry g = LayerGeometrySummary(layer, data.bed.GetArea());
    if (kind == "packed") {
      const double eb = layer.eb_.Get(), dp = layer.particle_diameter_.Get();
      const std::vector<std::pair<std::string, double>> packed = {
          {"open_frontal_area", eb}, {"hydraulic_diameter", g.hydraulic_diameter},
          {"specific_surface", 6.0 * (1.0 - eb) / dp}, {"diffusion_length", 0.5 * dp}};
      EXPECT_EQ(derived.size(), packed.size());
      for (const auto& [key, value] : packed) {
        ASSERT_TRUE(derived.count(key)) << key;
        EXPECT_NEAR((*derived[key])["value"].GetDouble(), value, 1e-12 * std::max(1.0, std::abs(value))) << key;
      }
      // 4 eb / a_v.
      EXPECT_NEAR(g.hydraulic_diameter, 4.0 * eb / (6.0 * (1.0 - eb) / dp), 1e-15);
      continue;
    }
    const std::vector<std::pair<std::string, double>> expected = {
        {"open_frontal_area", g.open_fraction},       {"hydraulic_diameter", g.hydraulic_diameter},
        {"specific_surface", g.specific_surface_area}, {"diffusion_length", g.diffusion_length},
        {"washcoat_fraction", g.washcoat_fraction}};
    for (const auto& [key, value] : expected) {
      ASSERT_TRUE(derived.count(key)) << key;
      ASSERT_TRUE((*derived[key])["value"].IsNumber()) << key;
      EXPECT_DOUBLE_EQ((*derived[key])["value"].GetDouble(), value) << key;
    }
    EXPECT_GT(g.hydraulic_diameter, 0.0);
    if (kind == "monolith") {
      ASSERT_TRUE(derived.count("channel_count"));
      EXPECT_DOUBLE_EQ((*derived["channel_count"])["value"].GetDouble(), g.channel_count);
      EXPECT_EQ(derived.size(), 6u);
    } else {
      EXPECT_FALSE(derived.count("channel_count"));
      EXPECT_EQ(derived.size(), 5u);
    }
  }
}

// The model-kind manifest's layer_kinds: on every kind of the per-layer
// closure families and of momentum (packed only: a structured layer does not
// use it), and on no other, each a LayerKinds tag. The film correlations are
// packed only too.
TEST(Manifests, LayerClosureKindsListTheirLayerKinds) {
  rapidjson::Document m;
  Parse(m, ModelKindManifest());
  const auto& layer_kinds = build::LayerKinds();
  for (ModelFamily family : AllModelFamilies()) {
    const auto& kinds = m[ModelFamilyName(family)];
    for (const auto& k : kinds.GetArray()) {
      SCOPED_TRACE(std::string(ModelFamilyName(family)) + "." + k["tag"].GetString());
      EXPECT_EQ(k.HasMember("layer_kinds"), LayerClosureFamily(family) || family == ModelFamily::Momentum);
      if (!k.HasMember("layer_kinds")) continue;
      if (family == ModelFamily::Momentum) EXPECT_EQ(Write(k["layer_kinds"]), "[\"packed\"]");
      EXPECT_GT(k["layer_kinds"].Size(), 0u);
      for (const auto& lk : k["layer_kinds"].GetArray())
        EXPECT_NE(std::find(layer_kinds.begin(), layer_kinds.end(), lk.GetString()), layer_kinds.end())
            << lk.GetString();
    }
  }
  const auto& films = m["film_correlation"];
  ASSERT_EQ(films.Size(), FilmCorrelationKinds().size());
  for (rapidjson::SizeType i = 0; i < films.Size(); ++i) {
    EXPECT_EQ(films[i]["tag"].GetString(), FilmCorrelationKinds()[i]);
    EXPECT_NE(std::string(films[i]["label"].GetString()), FilmCorrelationKinds()[i]);
    EXPECT_EQ(Write(films[i]["layer_kinds"]), "[\"packed\"]");
  }
}

// layer_kinds is what the deck checks accept: for every closure kind and
// layer kind, Bed::PerformChecks passes exactly when the manifest lists the
// layer kind. The other closures of the layer are constant (any layer).
TEST(Manifests, LayerKindsMatchTheDeckChecks) {
  using Setter = void (*)(UserData&, size_t, const std::string&);
  const std::vector<std::pair<ModelFamily, Setter>> families = {
      {ModelFamily::Dispersion, &build::SetDispersion},
      {ModelFamily::HeatDispersion, &build::SetHeatDispersion},
      {ModelFamily::InternalHeatTransfer, &build::SetInternalHeatTransfer},
      {ModelFamily::ExternalHeatTransfer, &build::SetExternalHeatTransfer}};
  for (ModelFamily family : AllModelFamilies())
    EXPECT_EQ(LayerClosureFamily(family),
              std::any_of(families.begin(), families.end(), [&](const auto& f) { return f.first == family; }))
        << ModelFamilyName(family);
  int pairs = 0;
  for (const std::string& layer_kind : build::LayerKinds()) {
    for (const auto& [family, set] : families) {
      for (const KindDescriptor& k : KindDescriptors(family)) {
        SCOPED_TRACE(layer_kind + " / " + ModelFamilyName(family) + "." + k.tag);
        UserData data;
        ASSERT_NO_THROW(LoadFromJson(data, (kDecks / "Perez2019_A.json").string()));
        const size_t id = data.bed.layers_.layers_.front().id_;
        build::SetLayerKind(data, id, layer_kind);
        for (const auto& [f, s] : families) s(data, id, "constant");
        data.EvaluateAllExpressions();
        std::string baseline;
        ASSERT_TRUE(data.bed.PerformChecks(data.adsorbent_directory, baseline)) << baseline;
        set(data, id, k.tag);
        data.EvaluateAllExpressions();
        std::string err;
        const bool accepted = data.bed.PerformChecks(data.adsorbent_directory, err);
        EXPECT_EQ(accepted, KindAcceptsLayer(family, k.tag, layer_kind)) << err;
        ++pairs;
      }
    }
  }
  EXPECT_GE(pairs, 3 * 12);
}

}  // namespace
}  // namespace adsim
