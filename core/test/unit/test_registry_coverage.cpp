/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Every editable value of every example deck has a parameter-registry path.
//
// Method: save the deck, give every registry parameter a value it cannot
// already have (a unique number, the other boolean, the next enum choice, a
// marked string), save again, and compare the two saves leaf by leaf. A leaf
// that did not change is not reachable through the registry. The leaves that
// are not editable values (IDs, versions, names and other structure, run
// results) or that are set through the structural edits of deck_edit.h are
// listed below with the reason; any other unchanged leaf fails the test.

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include <cereal/external/rapidjson/document.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
namespace fs = std::filesystem;

const fs::path kExamples = fs::current_path() / ".." / "examples" / "decks";

std::string ReadText(const fs::path& p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::string Save(UserData& d) {
  std::string out;
  out = adsim::test::V1DeckText(d, "simulation");
  return out;
}

// A leaf's generic path: object keys as they are, array positions as [], and
// the "value" of a {"key", "value"} map entry as [*].
void CollectUnchanged(const rj::Value& a, const rj::Value& b, const std::string& path, std::set<std::string>& out) {
  if (a.IsObject() && b.IsObject()) {
    // An ExpressionParam is one leaf (its value and its text).
    if (a.HasMember("Value") && a.HasMember("Expression")) {
      if (a["Value"] == b["Value"] && a["Expression"] == b["Expression"]) out.insert(path);
      return;
    }
    for (auto it = a.MemberBegin(); it != a.MemberEnd(); ++it) {
      const auto bm = b.FindMember(it->name);
      if (bm == b.MemberEnd()) continue;
      CollectUnchanged(it->value, bm->value, path + "/" + it->name.GetString(), out);
    }
    return;
  }
  if (a.IsArray() && b.IsArray()) {
    const rj::SizeType n = std::min(a.Size(), b.Size());
    for (rj::SizeType i = 0; i < n; ++i) {
      const bool entry = a[i].IsObject() && a[i].HasMember("key") && a[i].HasMember("value");
      if (entry) {
        // The entry's key stays in the path, so the passes are intersected per
        // entry; Generic() turns it into [*] for the exceptions and the report.
        const rj::Value& key = a[i]["key"];
        const std::string k = key.IsString() ? key.GetString()
                              : key.IsInt64() ? std::to_string(key.GetInt64())
                              : key.IsUint64() ? std::to_string(key.GetUint64())
                                               : std::string("?");
        CollectUnchanged(a[i]["value"], b[i]["value"], path + "[" + k + "]", out);
      } else {
        CollectUnchanged(a[i], b[i], path + "[]", out);
      }
    }
    return;
  }
  if (a == b) out.insert(path);
}

// Give every parameter a value it does not have yet.
// Every listed value set to a new one. Switches (Booleans) are flipped after
// the rest, the ones that are off first, so a cascade that keeps one of a set
// on (the mass-transfer resistances) does not refuse turning the others off;
// a refused flip is left as it is. flip_switches = false leaves them alone.
void MarkEverything(ParameterRegistry& reg, bool flip_switches = true) {
  std::vector<std::pair<Parameter*, bool>> switches;
  double next = 7.123456789e5;
  int string_n = 0;
  for (auto& p : reg.All()) {
    const auto& info = p.Info();
    switch (info.kind) {
      case ParameterKind::Real:
      case ParameterKind::Expression:
        p.SetValue(next);
        next += 1.0;
        break;
      case ParameterKind::Boolean:
        switches.emplace_back(&p, p.GetValue() != 0.0);
        break;
      case ParameterKind::Integer: {
        const double v = p.GetValue();
        if (!info.choices.empty()) {
          if (info.choices.size() > 1)
            p.SetValue(static_cast<double>((static_cast<long long>(v) + 1) % static_cast<long long>(info.choices.size())));
        } else {
          p.SetValue(v + 1.0);
        }
        break;
      }
      case ParameterKind::String:
        p.SetText("marked " + std::to_string(++string_n));
        break;
    }
  }
  if (!flip_switches) return;
  for (bool was_on : {false, true})
    for (auto& [p, on] : switches) {
      if (on != was_on) continue;
      try {
        p->SetValue(on ? 0.0 : 1.0);
      } catch (const std::invalid_argument&) {
      }
    }
}

// Leaves that are not values the registry should set, with the reason.
struct Exception {
  const char* pattern;  // a regex over the generic path
  const char* reason;
};

const std::vector<Exception>& Exceptions() {
  static const std::vector<Exception> e = {
      // Bookkeeping.
      {R"(.*/cereal_class_version$)", "archive version"},
      {R"(.*/polymorphic_(id|name)$)", "archive type marker"},
      {R"(.*/ptr_wrapper/(valid|id)$)", "archive pointer marker"},
      {R"(.*/DisplayUnitIndex$)", "display unit of a value (front-end preference)"},
      {R"(.*/(ID|Step_ID|Endpoint_ID|Pair_ID|Next_ID|Next_Layer_ID|Next_Reaction_ID|Layer_ID|Adsorbent_ID|Reaction_ID|Source_Step_ID|Source_Endpoint_ID)$)",
       "object ID"},
      {R"(^/simulation/System_Information/Version$)", "save counter"},
      // Structure, edited through deck_edit.h / deck_builder.h.
      {R"(.*/(Name|Stream_Name|Step_Name|Layer_Name)$)", "name (UserData::RenameStep / RenameStream, or the object's name)"},
      {R"(^/simulation/Fluid/Components\[\]$)", "component list (AddComponentToDeck / RemoveComponentFromDeck)"},
      {R"(.*/Boundary_Condition_(Location|Direction)$)", "which end and which way (SetBoundaryConditionKind, build::Set*Boundary)"},
      {R"(.*/Connection_Type$)", "connection state (ConnectEndpoints / DisconnectPair)"},
      {R"(.*/Use_Pump$)", "pump on or off (SetPumpKind)"},
      {R"(.*/Buffer_Tank_Source/(Active|Source_Step_Name|Source_Endpoint_Name)$)", "buffer tank source (build::SetBufferTank)"},
      {R"(.*/Isotherm_Map\[\*\]$)", "which isotherm a component uses (SetIsothermKind)"},
      {R"(^/simulation/Bed/Layers/Layers\[\]/Kind$)", "packed, monolith or laminate (build::SetLayerKind)"},
      {R"(^/simulation/Bed/Shape/index$)", "bed shape (build::SetBedShape)"},
      {R"(^/simulation/Bed/Wall/Material$)", "wall material, which sets its properties (build::SetWallMaterial)"},
      {R"(^/simulation/KPI_Config/Per_Component\[\]/(Product_Component|(Feed|Product|Recycle)_Endpoints\[\]/(Endpoint|Location|Step))$)",
       "KPI endpoints (build::SetKPI)"},
      {R"(.*/Reactions\[\]/Effectiveness/(Mode|Key_Component)$)", "effectiveness model and key reactant (build::SetEffectiveness)"},
      {R"(.*/Reactions\[\]/Stoichiometry\[\]/Component$)", "which components react (build::SetReactionStoichiometry)"},
      {R"(.*/Reactions\[\]/(Step_Scope|Steps\[\])$)", "the steps a reaction runs in (SetReactionStepScope, SetReactionStepActive)"},
      {R"(.*/Degradation/Mechanisms\[\]/Target$)", "what a degradation mechanism lowers (SetDegradationTarget)"},
      {R"(.*/Degradation/Mechanisms\[\]/Rate/ptr_wrapper/data/(Reversible|Equilibrium_Pre_Exponential_Factor|Equilibrium_Energy)$)",
       "a degradation lhhw rate is irreversible: no equilibrium constant (DegradationChecks)"},
      {R"(.*/Reactions\[\]/Stoichiometry\[\]/Phase$)", "phase of a stoichiometry entry: only the gas phase exists"},
      {R"(^/simulation/Experimental_Data/.*)", "measured data series (sim.experimental_data: add, load_csv)"},
      {R"(^/simulation/Variable_Registry/Variables\[\]/(Description|UnitCategory)$)",
       "a global variable's note and unit category, chosen when it is added (build add_variable)"},
      {R"(^/simulation/Variable_Registry/Variables\[\]/ValueExpr$)",
       "a global variable's formula text: variable[name] set to a string; this test sets numbers, which leave it empty"},
      // Values of a variant the deck does not use: the registry lists a
      // field while it takes part in the model, and the structural edit that
      // activates it makes it listed.
      {R"(^/simulation/Bed/Layers/Layers\[\]/Structured_Geometry/.*)", "structured-layer geometry of a packed layer (listed for monoliths and laminates)"},
      {R"(^/simulation/Bed/Layers/Layers\[\]/(Bed_Void_Fraction|Momentum_Model|Film_Correlation|Particle_Shape)$)", "packed-bed fields of a structured layer (listed for packed layers)"},
      {R"(^/simulation/Cycle/Step_List\[\]/Step_Fraction$)", "step fraction in absolute step-time mode (listed in fraction mode)"},
      {R"(^/simulation/Cycle/Total_Cycle_Time$)", "total cycle time in absolute step-time mode (listed in fraction mode)"},
      {R"(^/simulation/Cycle/Step_List\[\]/Step_Time$)", "step time in fraction step-time mode (listed in absolute mode)"},
      // A pump's pressure setpoint (Setpoint) is a pressure profile too (AddPressureProfile).
      {R"(.*/(Boundary_Pressure|Setpoint)/ptr_wrapper/data/Start_Value$)", "start of a pressure ramp: the bed pressure when the step starts, set at run time"},
      {R"(.*/(Boundary_Pressure|Setpoint)/ptr_wrapper/data/(Ramp_Time|Step_Time)$)", "pressure ramp time while the ramp lasts the step (listed once <kind>_use_step_time is off)"},
      {R"(.*/Pump/ptr_wrapper/data/(Suction_Pressure|Discharge_Pressure|value0/.*)$)", "pump of an endpoint whose pump is off (listed once SetPumpKind turns it on)"},
      {R"(.*/Reactions\[\]/Effectiveness/(Effectiveness|Tortuosity|Viscous_Flow)$)", "the effectiveness value of the mode not in use (eta for constant, tortuosity for Thiele, viscous flow for dusty-gas)"},
      {R"(.*/Pore_Structure/(Tortuosity|Permeability)$)", "dusty-gas pore values of a solid with no dusty-gas reaction (listed once one uses the mode)"},
      {R"(.*/Buffer_Tank_Source/Percentage$)", "share drawn by an inactive buffer tank (listed once the tank is set)"},
      {R"(^/simulation/Cycle/Step_List\[\]/Heating_Medium/Temperature$)",
       "constant medium temperature while a ramp replaces it (listed for a constant medium, as for an inlet)"},
      {R"(^/simulation/Cycle/Step_List\[\]/Heating_Medium/Temperature_Profile/ptr_wrapper/data/Use_Step_Time$)",
       "whether a medium temperature ramp lasts the step: set by the builder's profile time; not yet a registry path (issue #491)"},
      // Legacy.
      {R"(.*/(Boundary_Pressure|Setpoint)/ptr_wrapper/data/Proportional_Gain$)", "unused field kept for the archive layout of the exponential profile"},
      {R"(^/simulation/Bed/Layers/Layers\[\]/Layer_Equations/Thermal_Equilibrium_Mode$)", "moved to the bed (bed.thermal_equilibrium_mode); discarded on load"},
      // Run results and caches.
      {R"(.*/Cycle_Endpoint_Summary/.*)", "result of the last run (buffer tank source data)"},
  };
  return e;
}

bool Excepted(const std::string& path) {
  for (const auto& e : Exceptions())
    if (std::regex_match(path, std::regex(e.pattern))) return true;
  return false;
}

// The generic paths of `d`'s leaves that no registry parameter reaches and
// no exception explains.
std::set<std::string> Uncovered(UserData& d) {
  const std::string deck = Save(d);
  // A value is covered when a pass changes it. The first pass marks the deck
  // as it is. The parameters of a switched-off mass-transfer resistance and
  // of another capacity-factor mode are listed once their switch or mode is
  // on, so two more passes start from every resistance switched on (through
  // the cascades), with the slope and the fixed mode, and with every pump
  // stream's pressure setpoint on. Each pass compares a
  // reloaded copy with itself (the deck's maps are unordered).
  std::set<std::string> unchanged;
  for (int pass = 0; pass < 3; ++pass) {
    UserData copy;
    LoadDeckFlexible(copy, deck);
    const std::string before = Save(copy);
    if (pass > 0) {
      const CapacityFactorMode mode = pass == 1 ? CapacityFactorMode::SLOPE : CapacityFactorMode::FIXED;
      for (auto& [id, ads] : copy.adsorbent_directory.GetAll())
        for (auto& [c, m] : ads.adsorption_source_.mass_transfer_models_)
          for (MassTransferSite site : {MassTransferSite::Fast, MassTransferSite::Slow}) {
            if (site == MassTransferSite::Slow && !m->SlowCoefficientModel()) continue;
            std::string err;
            for (const char* t : {"film", "macropore", "molecular", "knudsen", "surface", "micropore", "lumped"})
              SetMassTransferResistance(copy, id, c, site, t, true, err);
            SetCapacityFactorMode(copy, id, c, site, mode, err);
          }
      // A pump stream's setpoint and band are listed once the setpoint is on.
      for (auto& step : copy.cycle.step_list_)
        for (auto* bc : {step.bottom_boundary_condition_.get(), step.top_boundary_condition_.get()})
          if (auto* f = dynamic_cast<FlowBoundaryCondition*>(bc))
            for (auto& st : f->streams_)
              if (auto* p = dynamic_cast<PumpBoundaryStream*>(st.get())) p->use_setpoint_ = true;
    }
    ParameterRegistry reg(copy);
    MarkEverything(reg, pass == 0);
    const std::string after = Save(copy);
    rj::Document a, b;
    a.Parse(before.c_str());
    b.Parse(after.c_str());
    if (a.HasParseError() || b.HasParseError()) return {"(parse error)"};
    std::set<std::string> here;
    CollectUnchanged(a, b, "", here);
    if (pass == 0) {
      unchanged = here;
    } else {
      std::set<std::string> both;
      for (const auto& path : unchanged)
        if (here.count(path)) both.insert(path);
      unchanged = both;
    }
  }
  // A leaf is uncovered only when it is unchanged in every pass, so the passes
  // are intersected on concrete paths (one map entry, e.g. one component's
  // capacity-factor mode, can be unchanged in one pass and another entry in the
  // next); the generic path ([*] for every map entry) is for the report.
  // The rate model of a reaction-only loading (Inert isotherm, a reaction of
  // the solid names the adsorbed species) is ignored: the registry lists none
  // of its values, as the deck view shows none (docs/reactions.md).
  std::vector<std::string> ignored;
  for (const auto& [id, ads] : d.adsorbent_directory.GetAll()) {
    const auto& src = ads.adsorption_source_;
    for (const auto& [c, m] : src.mass_transfer_models_) {
      const auto iso = src.IsothermMap().find(c);
      if (iso != src.IsothermMap().end() && iso->second == IsothermType::INERT && ads.reaction_source_.NamesAdsorbed(c))
        ignored.push_back("/Adsorbents[" + std::to_string(id) + "]/Adsorption_Source/Mass_Transfer_Models[" + c + "]/");
    }
  }
  std::set<std::string> out;
  for (const auto& path : unchanged) {
    if (std::any_of(ignored.begin(), ignored.end(),
                    [&](const std::string& prefix) { return path.find(prefix) != std::string::npos; }))
      continue;
    const std::string generic = std::regex_replace(path, std::regex(R"(\[[^\]]+\])"), "[*]");
    if (!Excepted(generic)) out.insert(generic);
  }
  return out;
}

}  // namespace

// The example decks have no reactions: a deck with one reaction of every
// rate kind (an LHHW one with two denominators and adsorption terms, a reversible one, a
// rate expression), every effectiveness mode and both bases.
TEST(RegistryCoverage, EveryReactionValueHasAPath) {
  UserData d;
  for (const char* c : {"Methane", "Water", "CarbonMonoxide", "Hydrogen", "CarbonDioxide"}) build::AddComponent(d, c);
  const AdsorbentID cat = build::AddAdsorbent(d, "Ni catalyst");
  const std::map<std::string, double> smr{{"Methane", -1}, {"Water", -1}, {"CarbonMonoxide", 1}, {"Hydrogen", 3}};
  const std::map<std::string, double> wgs{{"CarbonMonoxide", -1}, {"Water", -1}, {"CarbonDioxide", 1}, {"Hydrogen", 1}};
  build::AddReaction(d, cat, "power", smr, "power_law");
  const ReactionID rev = build::AddReaction(d, cat, "reversible", wgs, "reversible_power_law");
  build::SetReactionBasis(d, cat, rev, "concentration");
  const ReactionID lhhw = build::AddReaction(d, cat, "lhhw", smr, "lhhw");
  build::AddAdsorptionTerm(d, cat, lhhw);
  EXPECT_EQ(build::AddDenominator(d, cat, lhhw), 2u);
  build::AddAdsorptionTerm(d, cat, lhhw, 2);
  build::SetEffectiveness(d, cat, lhhw, "thiele", "Methane");
  build::AddReaction(d, cat, "expression", wgs, "expression");
  // A second solid with a dusty-gas reaction (its pore values and viscous flow).
  const AdsorbentID dgm = build::AddAdsorbent(d, "Dusty catalyst");
  const ReactionID dusty = build::AddReaction(d, dgm, "dusty", smr, "power_law");
  build::SetEffectiveness(d, dgm, dusty, "dusty_gas", "Methane");
  const std::set<std::string> missing = Uncovered(d);
  std::string report;
  for (const auto& p : missing) report += "  " + p + "\n";
  EXPECT_TRUE(missing.empty()) << missing.size() << " reaction leaves have no registry path:\n" << report;
}

// No example deck has a degradation block: one with a mechanism of every
// degradation rate kind (a power law with an expression A and an order, an
// LHHW one with two denominators and adsorption terms, a rate expression),
// both bases and initial activities of the whole adsorbent and a component.
TEST(RegistryCoverage, EveryDegradationValueHasAPath) {
  UserData d;
  for (const char* c : {"CarbonDioxide", "Nitrogen", "Oxygen"}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  const std::size_t power = build::AddDegradationMechanism(d, ads, "Oxidative", "CarbonDioxide", "power_law");
  // Water is not in the deck: a library mechanism may name a gas the deck lacks.
  build::SetDegradationOrders(d, ads, power, {{"Oxygen", 1.0}, {"Water", 1.0}});
  auto& deg = d.adsorbent_directory.Get(ads).degradation_;
  dynamic_cast<PowerLawRate&>(*deg.Find(power)->rate_).pre_exp_factor_.SetExpr("1364.97 / (0.21 * 1.01325)");
  const std::size_t lhhw = build::AddDegradationMechanism(d, ads, "Site", "*", "lhhw");
  build::SetDegradationOrders(d, ads, lhhw, {{"Oxygen", 0.5}});
  std::string err;
  size_t k = 0, j = 0;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(d, ads, lhhw, 1, j, err)) << err;
  ASSERT_TRUE(AddDegradationDenominator(d, ads, lhhw, k, err)) << err;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(d, ads, lhhw, k, j, err)) << err;
  const std::size_t expr = build::AddDegradationMechanism(d, ads, "Formula", "Nitrogen", "expression");
  deg.Find(expr)->basis_ = RateBasis::Concentration;
  build::SetInitialActivity(d, ads, "*", 0.95);
  build::SetInitialActivity(d, ads, "CarbonDioxide", 0.9);
  const std::set<std::string> missing = Uncovered(d);
  std::string report;
  for (const auto& p : missing) report += "  " + p + "\n";
  EXPECT_TRUE(missing.empty()) << missing.size() << " degradation leaves have no registry path:\n" << report;
}

TEST(RegistryCoverage, EveryEditableValueOfEveryExampleDeckHasAPath) {
  std::map<std::string, std::set<std::string>> missing;  // generic path -> decks
  size_t decks = 0;
  for (const auto& entry : fs::directory_iterator(kExamples)) {
    if (entry.path().extension() != ".json") continue;
    ++decks;
    const std::string name = entry.path().stem().string();
    UserData d;
    ASSERT_NO_THROW(LoadDeckFlexible(d, ReadText(entry.path()))) << name;
    for (const auto& path : Uncovered(d)) missing[path].insert(name);
  }
  ASSERT_GE(decks, 30u);
  std::string report;
  for (const auto& [path, where] : missing) {
    report += "  " + path + "  (" + std::to_string(where.size()) + " decks, e.g. " + *where.begin() + ")\n";
  }
  EXPECT_TRUE(missing.empty()) << missing.size() << " deck leaves have no registry path:\n" << report;
}

}  // namespace adsim
