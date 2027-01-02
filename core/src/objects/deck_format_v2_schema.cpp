/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The JSON Schema of the version 2 deck file (DeckFileSchema, deck_io.h).
//
// Nothing in it is a second list of names:
//   * every kind object is a union with one branch per tag, its parameters
//     from the engine's kind descriptors (model_kinds.h, the isotherm kinds)
//     or from the layout table (bed shapes, wall boundaries);
//   * every other object's keys are those the writer produces for a few
//     probe decks the builder makes here (every layer kind, every boundary,
//     stream, pump and profile, reactions and degradation of every rate kind,
//     variables, KPIs, data, ...), with the registry's kind, choices, label
//     and unit of each value.
// A key that only some deck shapes write and no probe has is missing from the
// schema; the tests validate every example deck against it.

#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "adsim/equations/isotherm_kinds.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "deck_format_v2_internal.h"
#include "view_json.h"

namespace adsim::deck_v2 {

  namespace {

    using Shape = SchemaCollector::Shape;
    using view_json::Allocator;
    using view_json::Value;

    struct Prop {
      bool child = false;
      bool array = false;      // child: an array of child_def items
      std::string child_def;
      LeafSchema leaf;
    };

    struct PropSet {
      std::vector<std::string> order;
      std::map<std::string, Prop> props;
      void Leaf(const std::string& key, const LeafSchema& s) {
        auto it = props.find(key);
        if (it == props.end()) {
          order.push_back(key);
          Prop p;
          p.leaf = s;
          props.emplace(key, p);
          return;
        }
        Prop& p = it->second;
        if (p.child) {
          // A profiled value is a constant in one deck and a ramp in another.
          if (s.type == LeafSchema::Type::Profiled) {
            p = Prop{};
            p.leaf = s;
          }
          return;
        }
        if (p.leaf.type == LeafSchema::Type::Profiled) return;
        if (s.type == LeafSchema::Type::Profiled) {
          p.leaf = s;
          return;
        }
        // A choice list that differs between decks (component names) is not
        // a fixed list.
        if (p.leaf.type == LeafSchema::Type::Choice && s.type == LeafSchema::Type::Choice && p.leaf.choices != s.choices)
          p.leaf.type = LeafSchema::Type::String;
        if (p.leaf.description.empty()) p.leaf.description = s.description;
      }
      void Child(const std::string& key, const std::string& def) {
        auto it = props.find(key);
        if (it != props.end()) {
          if (!it->second.child && it->second.leaf.type == LeafSchema::Type::Profiled) return;
          if (it->second.child) return;
        }
        if (it == props.end()) order.push_back(key);
        Prop p;
        p.child = true;
        p.array = def.rfind("[]", 0) == 0;
        p.child_def = p.array ? def.substr(2) : def;
        props[key] = p;
      }
    };

    struct Def {
      Shape shape = Shape::Object;
      std::map<std::string, PropSet> by_tag;  // "" for an object without a kind
      std::vector<std::string> tags;          // in first-seen order
    };

    class Collector : public SchemaCollector {
    public:
      std::map<std::string, Def> defs;

      void Object(const std::string& def, Shape shape, const std::string& tag) override {
        Def& d = defs[def];
        d.shape = shape;
        if (std::find(d.tags.begin(), d.tags.end(), tag) == d.tags.end()) d.tags.push_back(tag);
        d.by_tag[tag];
      }
      void Leaf(const std::string& def, const std::string& tag, const std::string& key, const LeafSchema& leaf) override {
        if (key == "kind" && FindKindSlot(def)) return;  // the union's own key
        defs[def].by_tag[tag].Leaf(key, leaf);
      }
      void Child(const std::string& def, const std::string& tag, const std::string& key,
                 const std::string& child_def) override {
        defs[def].by_tag[tag].Child(key, child_def);
      }
    };

    // ---- probe decks ----------------------------------------------------------------

    // Every model, boundary, stream, pump, profile and section, so the writer
    // produces every key it can.
    UserData ProbeEverything() {
      namespace b = build;
      UserData d;
      for (const char* c : {"Methane", "Water", "CarbonMonoxide", "Hydrogen", "CarbonDioxide", "Nitrogen"})
        b::AddComponent(d, c);
      // Adsorbents: a coupled isotherm with a desorption branch, a dual-rate
      // model with every resistance switched on, a library of rate kinds.
      const AdsorbentID ads = b::AddAdsorbent(d, "Sorbent");
      b::SetIsotherm(d, ads, "extended_dual_site_langmuir_c", {"CarbonDioxide", "Nitrogen"});
      b::SetMixingRule(d, ads, "none");
      b::SetRateModel(d, ads, "CarbonDioxide", "dual_rate_ldf", "series_resistance");
      b::SetRateModel(d, ads, "Nitrogen", "ldf", "series_resistance");
      {
        const auto& kind = IsothermKind(d.adsorbent_directory.Get(ads).adsorption_source_.IsothermMap().at("CarbonDioxide"));
        if (!kind.parameters.empty())
          b::SetDesorptionParameters(d, ads, "CarbonDioxide", {kind.parameters.front().name});
      }
      std::string err;
      for (MassTransferSite site : {MassTransferSite::Fast, MassTransferSite::Slow}) {
        for (const char* t : {"film", "macropore", "molecular", "knudsen", "surface", "micropore", "lumped"})
          SetMassTransferResistance(d, ads, "CarbonDioxide", site, t, true, err);
      }
      // The stagnant pore-flux closure on both sites (its floor is a key).
      {
        IMassTransferModel& rate = *d.adsorbent_directory.Get(ads).adsorption_source_.mass_transfer_models_.at("CarbonDioxide");
        if (auto* g = dynamic_cast<MassTransferCoefficientSeriesResistance*>(rate.mtc_model_.get()))
          g->SetClosure(PoreFluxClosure::STAGNANT);
        if (auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(&rate))
          if (auto* g = dynamic_cast<MassTransferCoefficientSeriesResistance*>(dual->slow_mtc_model_.get()))
            g->SetClosure(PoreFluxClosure::STAGNANT);
      }
      // Reactions of every rate kind (an LHHW one with two denominators).
      const AdsorbentID cat = b::AddAdsorbent(d, "Catalyst");
      const std::map<std::string, double> smr{{"Methane", -1}, {"Water", -1}, {"CarbonMonoxide", 1}, {"Hydrogen", 3}};
      const std::map<std::string, double> wgs{{"CarbonMonoxide", -1}, {"Water", -1}, {"CarbonDioxide", 1}, {"Hydrogen", 1}};
      b::AddReaction(d, cat, "power", smr, "power_law");
      const ReactionID rev = b::AddReaction(d, cat, "reversible", wgs, "reversible_power_law");
      b::SetReactionBasis(d, cat, rev, "concentration");
      const ReactionID lhhw = b::AddReaction(d, cat, "lhhw", smr, "lhhw");
      b::AddAdsorptionTerm(d, cat, lhhw);
      b::AddDenominator(d, cat, lhhw);
      b::AddAdsorptionTerm(d, cat, lhhw, 2);
      b::SetEffectiveness(d, cat, lhhw, "thiele", "Methane");
      b::AddReaction(d, cat, "expression", wgs, "expression");
      const AdsorbentID dgm = b::AddAdsorbent(d, "Dusty catalyst");
      const ReactionID dusty = b::AddReaction(d, dgm, "dusty", smr, "power_law");
      b::SetEffectiveness(d, dgm, dusty, "dusty_gas", "Methane");
      // Degradation of every rate kind, with initial activities.
      const std::size_t power = b::AddDegradationMechanism(d, ads, "Oxidative", "CarbonDioxide", "power_law");
      b::SetDegradationOrders(d, ads, power, {{"Water", 1.0}});
      b::AddDegradationMechanism(d, ads, "Site", "*", "lhhw");
      b::AddDegradationMechanism(d, ads, "Formula", "Nitrogen", "expression");
      b::SetInitialActivity(d, ads, "*", 0.95);
      b::SetInitialActivity(d, ads, "CarbonDioxide", 0.9);

      // Column: one layer of each kind, a fixed wall temperature, thermal
      // non-equilibrium.
      b::SetBedShape(d, "cylinder");
      b::SetWallBoundary(d, "fixed");
      b::SetThermalEquilibrium(d, "ltne");
      b::SetParticleHeatTransfer(d, "film");
      const size_t packed = b::AddLayer(d, "Packed");
      b::SetLayerComposition(d, packed, {{ads, 0.7}, {cat, 0.3}});
      b::SetExternalHeatTransfer(d, packed, "holman");
      const size_t monolith = b::AddLayer(d, "Monolith");
      b::SetLayerComposition(d, monolith, {{cat, 1.0}});
      b::SetLayerKind(d, monolith, "monolith");
      const size_t laminate = b::AddLayer(d, "Laminate");
      b::SetLayerComposition(d, laminate, {{dgm, 1.0}});
      b::SetLayerKind(d, laminate, "laminate");
      b::SetInternalHeatTransfer(d, laminate, "leva");

      // Steps: a pressure boundary with a ramp, a temperature ramp, a pump and
      // a buffer tank; flow, valve and pump streams (one with a pressure
      // setpoint) in and out; a closed end.
      const size_t feed = b::AddStep(d, "Feed");
      const size_t feed_in = b::SetPressureBoundary(d, feed, "bottom", "inlet", "linear");
      b::SetTemperatureProfile(d, feed_in, "linear");
      b::SetPump(d, feed_in, "compressor", "adiabatic", "constant");
      b::SetFlowBoundary(d, feed, "top", "outlet");
      const size_t product = b::AddValveStream(d, feed, "top", "Product", "exponential");
      const size_t vent = b::AddStream(d, feed, "top", "Vent", "velocity", "linear");
      b::SetPump(d, vent, "vacuum_pump", "isothermal", "vacuum_pump");
      const size_t evacuation = b::AddPumpStream(d, feed, "top", "Evacuation", "polynomial", "isothermal", "polynomial");
      // The pump stream's pressure setpoint, as a ramp.
      b::SetPumpSetpoint(d, evacuation, "exponential");
      b::SetEnergySource(d, feed, packed, true);
      b::SetHeatingMedium(d, feed, true, "linear");

      const size_t purge = b::AddStep(d, "Purge");
      b::SetFlowBoundary(d, purge, "top", "inlet");
      const size_t purge_in = b::AddStream(d, purge, "top", "Purge in", "volumetric_flow", "constant");
      const size_t blower = b::AddPumpStream(d, purge, "top", "Blower", "constant", "adiabatic", "constant");
      const size_t backfill = b::AddValveStream(d, purge, "top", "Backfill", "constant");
      // Every kind of stream can draw from a buffer tank, not only a set flow.
      b::SetBufferTank(d, blower, vent);
      b::SetBufferTank(d, backfill, vent);
      b::SetClosed(d, purge, "bottom");
      b::Connect(d, product, purge_in);

      const size_t press = b::AddStep(d, "Pressurisation");
      const size_t press_in = b::SetPressureBoundary(d, press, "top", "inlet", "double_exponential");
      b::SetBufferTank(d, press_in, product);
      b::SetFlowBoundary(d, press, "bottom", "inlet");
      const size_t molar = b::AddStream(d, press, "bottom", "Molar", "molar_flow", "exponential");
      b::SetBufferTank(d, molar, vent);
      const size_t mass = b::AddStream(d, press, "bottom", "Mass", "mass_flow", "log_linear");
      b::SetHeatingMedium(d, press, true, "constant");

      // Lines: one on each kind of endpoint (a pressure boundary, a set flow, a
      // valve and a pump), and a named pressure boundary.
      const size_t header = b::AddLine(d, "source", "Header"), exhaust = b::AddLine(d, "sink", "Exhaust");
      b::SetLine(d, feed_in, header);
      b::SetLine(d, mass, header);
      b::SetLine(d, b::AddValveStream(d, press, "bottom", "Header valve", "linear"), header);
      b::SetLine(d, vent, exhaust);
      b::SetLine(d, evacuation, exhaust);
      SetPressureBoundaryName(d, feed_in, "Feed end", err);

      // KPIs, variables, a sensitivity study, emission factors and data.
      b::SetKPI(d, "CarbonDioxide", {feed_in}, {product}, {purge_in});
      b::SetReactionKPI(d, "Methane", {"Hydrogen"});
      b::AddVariable(d, "t_feed", "time", "", "feed time");
      b::AddVariable(d, "t_purge", "time", "t_feed / 2", "");
      d.sensitivity_study.inputs.push_back({"step[1].time", sensitivity::Distribution::Normal, 1.0, 100.0,
                                            sensitivity::kNaN, 50.0, 5.0});
      d.sensitivity_study.outputs.push_back("CarbonDioxide.purity");
      d.sensitivity_study.policy.settings.emplace_back("css.min_cycles", "3");
      d.emissions.electricity = 0.2;
      d.emissions.adsorbent[ads] = 1.0;
      d.kpi_config.plant = {1.0, 1.0, 1.0, 1.0};  // kpi.plant.*, absent when unset
      d.cost_estimator.adsorbent_cost_per_kg[ads] = 10.0;
      XYData xy;
      xy.name = "breakthrough";
      xy.x = {0.0, 1.0};
      xy.y = {0.0, 0.5};
      xy.observable.kind = ObservableKind::Component;
      xy.observable.variable = "mole_fraction";
      xy.observable.component = "CarbonDioxide";
      xy.observable.uncertainty = {0.01, 0.01};
      d.exp_data_.AddData(xy);
      // A reaction that runs in listed steps only, and a reference capacity
      // of an adsorbed species.
      SetReactionStepActive(d, cat, rev, feed, true, err);
      SetReactionStepActive(d, cat, rev, purge, false, err);
      d.adsorbent_directory.Get(cat).reaction_source_.reference_capacity_["CarbonDioxide"] = 1.0;
      d.EvaluateAllExpressions();
      return d;
    }

    // The other shapes: a square column in fraction step-time mode with
    // other components (so a choice of component names is not taken for a
    // fixed list), a rectangular one, a tapered one and a
    // radial annulus.
    UserData ProbeFractions(const char* shape) {
      namespace b = build;
      UserData d;
      for (const char* c : {"Oxygen", "Argon"}) b::AddComponent(d, c);
      const AdsorbentID ads = b::AddAdsorbent(d, "Sieve");
      b::SetIsotherm(d, ads, "dual_site_langmuir_p", {"Oxygen"});
      b::SetMixingRule(d, ads, "iast");
      b::SetBedShape(d, shape);
      const size_t layer = b::AddLayer(d, "Layer");
      b::SetLayerComposition(d, layer, {{ads, 1.0}});
      const size_t s = b::AddStep(d, "Step");
      b::SetPressureBoundary(d, s, "bottom", "outlet", "constant");
      ParameterRegistry reg(d);
      reg.Get("cycle.step_time_mode").SetText("fraction");
      b::SetReactionKPI(d, "Oxygen", {"Argon"});
      d.EvaluateAllExpressions();
      return d;
    }

    // ---- emission ---------------------------------------------------------------------

    const char* kValueRef = "#/definitions/Value";

    Value Ref(const std::string& def, Allocator& a) {
      Value v(rapidjson::kObjectType);
      view_json::Set(v, "$ref", "#/definitions/" + def, a);
      return v;
    }

    std::string DefName(const std::string& def) {
      // "Step.medium" stays readable; '/' and '~' never occur.
      return def;
    }

    Value LeafJson(const LeafSchema& s, Allocator& a) {
      using T = LeafSchema::Type;
      Value v(rapidjson::kObjectType);
      auto type = [&](const char* t) { view_json::Set(v, "type", t, a); };
      auto items = [&](Value item) {
        type("array");
        view_json::Set(v, "items", std::move(item), a);
      };
      switch (s.type) {
        case T::Value: view_json::Set(v, "$ref", kValueRef, a); break;
        case T::Profiled: {
          Value one(rapidjson::kArrayType);
          one.PushBack(Ref("Value", a), a);
          one.PushBack(Ref("Profile", a), a);
          view_json::Set(v, "oneOf", std::move(one), a);
          break;
        }
        case T::Integer: type("integer"); break;
        case T::Id: view_json::Set(v, "$ref", "#/definitions/Id", a); break;
        case T::IdList: items(Ref("Id", a)); break;
        case T::Boolean: type("boolean"); break;
        case T::String: type("string"); break;
        case T::Choice:
          if (s.choices.empty()) type("string");
          else view_json::Set(v, "enum", view_json::StrList(s.choices, a), a);
          break;
        case T::StringList: {
          Value item(rapidjson::kObjectType);
          view_json::Set(item, "type", "string", a);
          items(std::move(item));
          break;
        }
        case T::NumberList: {
          Value item(rapidjson::kObjectType);
          view_json::Set(item, "type", "number", a);
          items(std::move(item));
          break;
        }
        case T::Number: type("number"); break;
        case T::Const: {
          Value e(rapidjson::kArrayType);
          const std::string& c = s.choices.at(0);
          const bool digits = !c.empty() && std::all_of(c.begin(), c.end(), [](char x) { return x >= '0' && x <= '9'; });
          if (digits) e.PushBack(Value(static_cast<int64_t>(std::stoll(c))), a);
          else e.PushBack(view_json::Str(c, a), a);
          view_json::Set(v, "enum", std::move(e), a);
          break;
        }
      }
      if (!s.description.empty()) view_json::Set(v, "description", s.description, a);
      return v;
    }

    Value PropJson(const Prop& p, Allocator& a) {
      if (!p.child) return LeafJson(p.leaf, a);
      if (!p.array) return Ref(DefName(p.child_def), a);
      Value v(rapidjson::kObjectType);
      view_json::Set(v, "type", "array", a);
      view_json::Set(v, "items", Ref(DefName(p.child_def), a), a);
      return v;
    }

    Value Properties(const PropSet& set, Allocator& a) {
      Value props(rapidjson::kObjectType);
      for (const auto& key : set.order) view_json::Set(props, key, PropJson(set.props.at(key), a), a);
      return props;
    }

    // Keys that every object of a definition has.
    std::vector<std::string> Required(const PropSet& set) {
      std::vector<std::string> out;
      for (const char* k : {"id", "name"}) {
        auto it = set.props.find(k);
        if (it == set.props.end() || it->second.child) continue;
        if (std::string(k) == "id" && it->second.leaf.type == LeafSchema::Type::Id) out.push_back(k);
      }
      return out;
    }

    // A kind union: one branch per tag of the slot.
    Value KindUnion(const KindSlot& slot, const Def* observed, Allocator& a) {
      Value branches(rapidjson::kArrayType);
      for (const std::string& tag : SlotTags(slot)) {
        PropSet set;
        // The descriptor's parameters (or the table's), then what the
        // writer produced for this tag.
        const KindDescriptor* desc = nullptr;
        if (slot.source == KindSource::Family) desc = FindKind(slot.family, tag);
        if (slot.source == KindSource::Isotherm)
          for (const auto& k : IsothermKindDescriptors())
            if (k.tag == tag) desc = &k;
        for (const std::string& name : SlotParameters(slot, tag)) {
          LeafSchema s;
          s.type = slot.family == ModelFamily::Flow && slot.source == KindSource::Family ? LeafSchema::Type::Profiled
                                                                                        : LeafSchema::Type::Value;
          if (desc) {
            const std::string base = name.rfind(kSlowSitePrefix, 0) == 0 && !desc->Find(name)
                                         ? name.substr(std::string(kSlowSitePrefix).size())
                                         : name;
            if (const KindParameter* p = desc->Find(base)) {
              s.description = (base != name ? "slow site: " : "") + p->Label();
              if (!p->unit.empty() && p->unit != "-" && p->unit != kProfileQuantityUnit) s.description += " [" + p->unit + "]";
            }
          }
          set.Leaf(name, s);
          if (slot.family == ModelFamily::Profile && slot.source == KindSource::Family && name == "time")
            set.Leaf("use_step_time", {LeafSchema::Type::Boolean, {},
                                       "a pressure ramp lasts the step (false: it lasts time)"});
        }
        if (observed) {
          auto it = observed->by_tag.find(tag);
          if (it != observed->by_tag.end())
            for (const auto& key : it->second.order) {
              const Prop& p = it->second.props.at(key);
              if (p.child) set.Child(key, (p.array ? "[]" : "") + p.child_def);
              else set.Leaf(key, p.leaf);
            }
        }
        Value branch(rapidjson::kObjectType);
        view_json::Set(branch, "type", "object", a);
        Value props(rapidjson::kObjectType);
        Value kind(rapidjson::kObjectType);
        view_json::Set(kind, "enum", view_json::StrList({tag}, a), a);
        view_json::Set(props, "kind", std::move(kind), a);
        for (const auto& key : set.order) view_json::Set(props, key, PropJson(set.props.at(key), a), a);
        view_json::Set(branch, "properties", std::move(props), a);
        std::vector<std::string> required{"kind"};
        for (const auto& r : Required(set)) required.push_back(r);
        view_json::Set(branch, "required", view_json::StrList(required, a), a);
        view_json::Set(branch, "additionalProperties", false, a);
        branches.PushBack(branch, a);
      }
      Value v(rapidjson::kObjectType);
      view_json::Set(v, "description", slot.description, a);
      view_json::Set(v, "type", "object", a);
      Value req(rapidjson::kArrayType);
      req.PushBack(view_json::Str("kind", a), a);
      view_json::Set(v, "required", std::move(req), a);
      Value kind_prop(rapidjson::kObjectType);
      view_json::Set(kind_prop, "enum", view_json::StrList(SlotTags(slot), a), a);
      Value props(rapidjson::kObjectType);
      view_json::Set(props, "kind", std::move(kind_prop), a);
      view_json::Set(v, "properties", std::move(props), a);
      view_json::Set(v, "oneOf", std::move(branches), a);
      return v;
    }

    std::string SectionDescription(const std::string& def) {
      for (const auto& s : Sections())
        if (def == s.def) return s.description;
      return {};
    }

  }  // namespace

  std::string Schema() {
    Collector collector;
    {
      UserData p = ProbeEverything();
      Write(p, &collector);
    }
    for (const char* shape : {"square", "rectangle", "tapered", "radial_annulus"}) {
      UserData p = ProbeFractions(shape);
      Write(p, &collector);
    }

    view_json::Document doc;
    Allocator& a = doc.GetAllocator();
    Value root(rapidjson::kObjectType);
    view_json::Set(root, "$schema", "http://json-schema.org/draft-04/schema#", a);
    view_json::Set(root, "id", kDeckFormatSchemaUrl, a);
    view_json::Set(root, "title", "Skarstrom deck, format version " + std::to_string(kDeckFormatVersion), a);
    view_json::Set(root, "description",
                   "A Skarstrom simulation deck. Values are text as the user wrote them (a number, a formula of user "
                   "variables, either with a [unit]); counts are integers and choices their names. Keys are "
                   "parameter-registry leaf names; a model object is {\"kind\": <tag>, <parameter>: <value>}.",
                   a);
    view_json::Set(root, "type", "object", a);
    const Def& deck = collector.defs.at("Deck");
    const PropSet& top = deck.by_tag.at("");
    view_json::Set(root, "required",
                   view_json::StrList({"format", "format_version", "fluid", "bed", "wall", "layers", "initial", "cycle"}, a),
                   a);
    view_json::Set(root, "additionalProperties", false, a);
    view_json::Set(root, "properties", Properties(top, a), a);

    Value defs(rapidjson::kObjectType);
    {
      Value v(rapidjson::kObjectType);
      view_json::Set(v, "description",
                     "A value as the user wrote it: a number, a formula of user variables, or either with a trailing "
                     "[unit] (\"2 [min]\", \"25 [degC]\"). Without a unit it is in SI units. A JSON number is read as "
                     "that number.",
                     a);
      Value types(rapidjson::kArrayType);
      types.PushBack(view_json::Str("string", a), a);
      types.PushBack(view_json::Str("number", a), a);
      view_json::Set(v, "type", std::move(types), a);
      view_json::Set(defs, "Value", std::move(v), a);
    }
    {
      Value v(rapidjson::kObjectType);
      view_json::Set(v, "description", "An object id: references are by id, never by name or position.", a);
      view_json::Set(v, "type", "integer", a);
      view_json::Set(v, "minimum", Value(1), a);
      view_json::Set(defs, "Id", std::move(v), a);
    }
    // Every definition, sorted by name: the kind unions, then the rest.
    std::set<std::string> names;
    for (const auto& s : KindSlots()) names.insert(s.def);
    for (const auto& [name, d] : collector.defs)
      if (name != "Deck") names.insert(name);
    for (const std::string& name : names) {
      const auto it = collector.defs.find(name);
      const Def* d = it != collector.defs.end() ? &it->second : nullptr;
      if (const KindSlot* slot = FindKindSlot(name)) {
        view_json::Set(defs, DefName(name), KindUnion(*slot, d, a), a);
        continue;
      }
      Value v(rapidjson::kObjectType);
      const std::string description = SectionDescription(name);
      if (!description.empty()) view_json::Set(v, "description", description, a);
      view_json::Set(v, "type", "object", a);
      const PropSet& set = d->by_tag.count("") ? d->by_tag.at("") : d->by_tag.begin()->second;
      if (d->shape == Shape::Map) {
        // Keys are component names or object ids.
        const auto entry = set.props.find("*");
        if (entry != set.props.end()) view_json::Set(v, "additionalProperties", PropJson(entry->second, a), a);
      } else {
        view_json::Set(v, "properties", Properties(set, a), a);
        const auto required = Required(set);
        if (!required.empty()) view_json::Set(v, "required", view_json::StrList(required, a), a);
        view_json::Set(v, "additionalProperties", false, a);
      }
      view_json::Set(defs, DefName(name), std::move(v), a);
    }
    view_json::Set(root, "definitions", std::move(defs), a);
    return view_json::Write(root, true) + "\n";
  }

}  // namespace adsim::deck_v2

namespace adsim {

  std::string DeckFileSchema() { return deck_v2::Schema(); }

}  // namespace adsim
