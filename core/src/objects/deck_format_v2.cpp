/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The version 2 deck file writer (deck_format_v2.h).
//
// Each object of the document claims the registry entries under its path
// prefix ("layer[1].", "endpoint[5].", "settings.", ...), as the deck view
// does, and writes each one at the key its leaf names (the path less the
// prefix). A leaf with dots or brackets nests ("pump.efficiency" -> "pump",
// "efficiency"); a few rules of the layout table first move a leaf into the
// model object it belongs to (a profile parameter into its profile, a
// closure parameter into its closure). Structure the registry does not list
// (ids, names, kinds, endpoint references, data series) is written from the
// deck directly.

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <map>
#include <optional>
#include <stdexcept>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <vector>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "deck_format_v2_internal.h"

namespace adsim::deck_v2 {

  // ---- serialisation ------------------------------------------------------------

  std::string ShortestNumber(double v) {
    char buf[64];
    const auto r = std::to_chars(buf, buf + sizeof(buf), v);
    return std::string(buf, r.ptr);
  }

  std::string EscapePointerToken(std::string_view token) {
    std::string out;
    out.reserve(token.size());
    for (char c : token) {
      if (c == '~') out += "~0";
      else if (c == '/') out += "~1";
      else out += c;
    }
    return out;
  }

  namespace {

    void WriteString(std::string_view s, std::string& out) {
      out += '"';
      for (unsigned char c : s) {
        switch (c) {
          case '"': out += "\\\""; break;
          case '\\': out += "\\\\"; break;
          case '\n': out += "\\n"; break;
          case '\r': out += "\\r"; break;
          case '\t': out += "\\t"; break;
          case '\b': out += "\\b"; break;
          case '\f': out += "\\f"; break;
          default:
            if (c < 0x20) {
              static const char* hex = "0123456789abcdef";
              out += "\\u00";
              out += hex[c >> 4];
              out += hex[c & 0xF];
            } else {
              out += static_cast<char>(c);
            }
        }
      }
      out += '"';
    }

    bool Scalar(const Node& n) { return n.type != Node::Type::Object && n.type != Node::Type::Array; }

    void WriteNode(const Node& n, int indent, std::string& out) {
      const std::string pad(static_cast<size_t>(indent) + 2, ' ');
      switch (n.type) {
        case Node::Type::Object:
          if (n.members.empty()) {
            out += "{}";
            return;
          }
          out += "{\n";
          for (size_t i = 0; i < n.members.size(); ++i) {
            out += pad;
            WriteString(n.members[i].first, out);
            out += ": ";
            WriteNode(*n.members[i].second, indent + 2, out);
            out += i + 1 < n.members.size() ? ",\n" : "\n";
          }
          out.append(static_cast<size_t>(indent), ' ');
          out += '}';
          return;
        case Node::Type::Array: {
          if (n.items.empty()) {
            out += "[]";
            return;
          }
          const bool flat = std::all_of(n.items.begin(), n.items.end(), [](const auto& i) { return Scalar(*i); });
          if (flat) {
            out += '[';
            for (size_t i = 0; i < n.items.size(); ++i) {
              if (i) out += ", ";
              WriteNode(*n.items[i], indent, out);
            }
            out += ']';
            return;
          }
          out += "[\n";
          for (size_t i = 0; i < n.items.size(); ++i) {
            out += pad;
            WriteNode(*n.items[i], indent + 2, out);
            out += i + 1 < n.items.size() ? ",\n" : "\n";
          }
          out.append(static_cast<size_t>(indent), ' ');
          out += ']';
          return;
        }
        case Node::Type::String:
          WriteString(n.text, out);
          return;
        case Node::Type::Number:
        case Node::Type::Integer:
        case Node::Type::Boolean:
          out += n.text;
          return;
      }
    }

  }  // namespace

  std::string Serialise(const Node& root) {
    std::string out;
    WriteNode(root, 0, out);
    out += '\n';
    return out;
  }

  // ---- the layout table ---------------------------------------------------------

  const std::vector<Section>& Sections() {
    static const std::vector<Section> s = {
        {"info", "info.", "Info", false, "Title, description and author."},
        {"variables", "variable[", "Variable", true,
         "User variables: a number or a formula of other variables, usable in every expression."},
        {"fluid", "fluid.", "Fluid", false, "Components (in order), phase, equation of state and fluid properties."},
        {"condensation", "condensation.", "Condensation", false, "Condensation on the wall and on the solid."},
        {"adsorbents", "adsorbent[", "Adsorbent", true,
         "Adsorbents: solid properties, per-component isotherm, kinetics and heat of adsorption, reactions and "
         "degradation."},
        {"bed", "bed.", "Bed", false, "Column shape, ambient, thermal model and the void regions at its ends."},
        {"wall", "wall.", "Wall", false, "Column wall: material, properties, design and its outer boundary."},
        {"layers", "layer[", "Layer", true, "Layers from the bottom (feed end) up."},
        {"initial", "initial.", "Initial", false, "Initial conditions."},
        {"cycle", "cycle.", "Cycle", false, "The cycle: its lines (named sources and sinks), its steps, their bed ends and the connections between them."},
        {"energy_balance", "energy_balance.", "EnergyBalance", false, "Isothermal or non-isothermal operation."},
        {"settings", "settings.", "Settings", false, "Integrator, logging and run-warning settings."},
        {"css", "css.", "Css", false, "Cyclic steady state detection."},
        {"kpi", "kpi", "Kpi", false, "Key performance indicators: tracked components and their endpoints."},
        {"cost", "cost.", "Cost", false, "Cost estimate."},
        {"emissions", "emissions.", "Emissions", false, "Emission factors (absent: none set)."},
        {"lifetime", "lifetime.", "Lifetime", false, "Lifetime (sorbent degradation) runs."},
        {"sensitivity", "sensitivity.", "Sensitivity", false, "The stored sensitivity study."},
        {"experimental_data", "", "Dataset", true, "Measured data series and what each one measures."},
    };
    return s;
  }

  bool PositionalCollection(std::string_view name) {
    return name == "compressor" || name == "vacuum_pump" || name == "denominator" || name == "adsorption";
  }

  const std::vector<std::pair<std::string, std::vector<std::string>>>& BedShapeParameters() {
    static const std::vector<std::pair<std::string, std::vector<std::string>>> p = {
        {"cylinder", {"diameter"}}, {"square", {"width"}}, {"rectangle", {"width", "length"}},
        {"tapered", {"bottom_diameter", "top_diameter"}},
        {"radial_annulus", {"inner_radius", "height", "flow_direction"}}};
    return p;
  }

  const std::vector<std::pair<std::string, std::vector<std::string>>>& WallBoundaryParameters() {
    static const std::vector<std::pair<std::string, std::vector<std::string>>> p = {
        {"zero_flux", {}}, {"fixed", {"fixed_temperature"}}};
    return p;
  }

  const std::vector<KindSlot>& KindSlots() {
    using F = ModelFamily;
    static const std::vector<KindSlot> s = {
        {"Isotherm", KindSource::Isotherm, F::RateModel, "An isotherm (one per component)."},
        {"RateModel", KindSource::Family, F::RateModel, "A component's mass-transfer rate model."},
        {"RateCoefficient", KindSource::Family, F::RateCoefficient,
         "The mass-transfer coefficient model of a rate model (legacy kinds as loaded from older decks); "
         "slow_<name> are the slow site's values of a dual-rate model."},
        {"Dispersion", KindSource::Family, F::Dispersion, "Axial dispersion correlation."},
        {"HeatDispersion", KindSource::Family, F::HeatDispersion, "Axial heat dispersion correlation."},
        {"InternalHeatTransfer", KindSource::Family, F::InternalHeatTransfer, "Bed-to-wall heat transfer."},
        {"ExternalHeatTransfer", KindSource::Family, F::ExternalHeatTransfer, "Wall-to-ambient heat transfer."},
        {"ParticleHeatTransfer", KindSource::Family, F::ParticleHeatTransfer,
         "Gas-to-particle heat transfer (thermal non-equilibrium)."},
        {"Profile", KindSource::Family, F::Profile,
         "A ramp of a profiled value. A pressure ramp starts from the bed pressure (no start) and lasts the step "
         "unless use_step_time is false."},
        {"Flow", KindSource::Family, F::Flow, "The flow of a flow stream: the key named by the kind is the flow."},
        {"Pump", KindSource::Family, F::Pump, "A pump or compressor on an endpoint."},
        {"PumpEnergy", KindSource::Family, F::PumpEnergy, "Compression work model of a pump."},
        {"PumpEfficiency", KindSource::Family, F::PumpEfficiency, "Efficiency model of a pump."},
        {"PumpPower", KindSource::Family, F::PumpPower, "Shaft power of a pump stream."},
        {"BedShape", KindSource::BedShape, F::RateModel, "Cross-section of the column."},
        {"WallBoundary", KindSource::WallBoundary, F::RateModel, "Temperature boundary on the wall's outer face."},
        {"ReactionRate", KindSource::ReactionRate, F::RateModel, "Rate law of a reaction."},
        {"DegradationRate", KindSource::DegradationRate, F::RateModel, "Rate law of a degradation mechanism."},
        {"End", KindSource::End, F::Boundary,
         "A bed end during a step: closed, a pressure boundary (an endpoint) or flow streams."},
        {"Stream", KindSource::Stream, F::Stream, "A stream through a bed end (an endpoint)."},
    };
    return s;
  }

  const KindSlot* FindKindSlot(std::string_view def) {
    for (const auto& s : KindSlots())
      if (def == s.def) return &s;
    return nullptr;
  }

  std::vector<std::string> SlotTags(const KindSlot& slot) {
    switch (slot.source) {
      case KindSource::Family: {
        std::vector<std::string> t = KindTags(slot.family);
        // A constant profile is written as the value itself; a pump object
        // is a pump in use.
        if (slot.family == ModelFamily::Profile || slot.family == ModelFamily::Pump) t.erase(t.begin());
        return t;
      }
      case KindSource::Isotherm: return build::IsothermKinds();
      case KindSource::ReactionRate: return build::ReactionRateKinds();
      case KindSource::DegradationRate: return build::DegradationRateKinds();
      case KindSource::BedShape: return build::BedShapeKinds();
      case KindSource::WallBoundary: return build::WallBoundaryKinds();
      case KindSource::End: return KindTags(ModelFamily::Boundary);
      case KindSource::Stream: return KindTags(ModelFamily::Stream);
    }
    return {};
  }

  std::vector<std::string> SlotParameters(const KindSlot& slot, const std::string& tag) {
    std::vector<std::string> out;
    auto from = [&](const auto& table) {
      for (const auto& [t, names] : table)
        if (t == tag) out = names;
    };
    switch (slot.source) {
      case KindSource::Family:
        if (const KindDescriptor* k = FindKind(slot.family, tag)) {
          for (const auto& p : k->parameters) out.push_back(p.name);
          if (slot.family == ModelFamily::RateCoefficient)
            for (const auto& p : k->parameters) out.push_back(SlowSiteParameter(p).name);
        }
        break;
      case KindSource::Isotherm:
        for (const auto& k : IsothermKindDescriptors())
          if (k.tag == tag)
            for (const auto& p : k.parameters) out.push_back(p.name);
        break;
      case KindSource::BedShape: from(BedShapeParameters()); break;
      case KindSource::WallBoundary: from(WallBoundaryParameters()); break;
      default: break;
    }
    return out;
  }

  // ---- the writer -------------------------------------------------------------------

  namespace {

    using Shape = SchemaCollector::Shape;

    std::string KindName(const std::vector<std::string>& kinds, int i) {
      return i >= 0 && i < static_cast<int>(kinds.size()) ? kinds[static_cast<size_t>(i)] : std::string("unknown");
    }
    std::string FamilyTag(ModelFamily family, std::size_t index) {
      const KindDescriptor* k = KindAt(family, index);
      return k ? k->tag : std::string("unknown");
    }

    // The registry's entries, each handed to the first object that claims it.
    class Pool {
    public:
      explicit Pool(const ParameterRegistry& registry) {
        for (const auto& p : registry.All()) entries_.push_back(&p);
        used_.assign(entries_.size(), false);
      }
      std::vector<const Parameter*> Claim(std::string_view prefix) {
        std::vector<const Parameter*> out;
        for (size_t i = 0; i < entries_.size(); ++i) {
          if (used_[i]) continue;
          const std::string& path = entries_[i]->Path();
          if (path.compare(0, prefix.size(), prefix) == 0) {
            used_[i] = true;
            out.push_back(entries_[i]);
          }
        }
        return out;
      }
      std::vector<const Parameter*> Unclaimed() const {
        std::vector<const Parameter*> out;
        for (size_t i = 0; i < entries_.size(); ++i)
          if (!used_[i]) out.push_back(entries_[i]);
        return out;
      }

    private:
      std::vector<const Parameter*> entries_;
      std::vector<bool> used_;
    };

    // A position in the document being built.
    struct Cursor {
      Node* node = nullptr;
      std::string pointer;
      std::string def;
      std::string tag;
      Shape shape = Shape::Object;
    };

    // A leaf routed into a model object: when the leaf starts with `prefix`
    // and the rest is one of `names` (any rest with `any`), the rest is
    // written under `tokens` (keys or array positions, from the owner).
    struct Rule {
      std::string prefix;
      std::vector<std::string> names;
      std::vector<std::string> tokens;
      bool any = false;
      bool Matches(std::string_view leaf) const {
        if (leaf.compare(0, prefix.size(), prefix) != 0) return false;
        const std::string_view tail = leaf.substr(prefix.size());
        return any || std::find(names.begin(), names.end(), tail) != names.end();
      }
    };

    struct Segment {
      std::string text;
      bool bracket = false;
    };

    std::vector<Segment> SplitLeaf(std::string_view leaf) {
      std::vector<Segment> out;
      size_t i = 0;
      while (i < leaf.size()) {
        if (leaf[i] == '.') {
          ++i;
          continue;
        }
        if (leaf[i] == '[') {
          const size_t close = leaf.find(']', i);
          if (close == std::string_view::npos) throw std::logic_error("deck file v2: unbalanced bracket in '" +
                                                                      std::string(leaf) + "'");
          out.push_back({std::string(leaf.substr(i + 1, close - i - 1)), true});
          i = close + 1;
          continue;
        }
        size_t j = i;
        while (j < leaf.size() && leaf[j] != '.' && leaf[j] != '[') ++j;
        out.push_back({std::string(leaf.substr(i, j - i)), false});
        i = j;
      }
      return out;
    }

    bool PlainNumber(const std::string& text, double& v) {
      const size_t b = text.find_first_not_of(" \t");
      if (b == std::string::npos) return false;
      const char* begin = text.c_str() + b;
      char* end = nullptr;
      v = std::strtod(begin, &end);
      if (end == begin) return false;
      while (*end == ' ' || *end == '\t') ++end;
      return *end == '\0';
    }

    LeafSchema Describe(const ParameterInfo& info, bool map_entry) {
      LeafSchema s;
      switch (info.kind) {
        case ParameterKind::Real:
        case ParameterKind::Expression: s.type = LeafSchema::Type::Value; break;
        case ParameterKind::Integer:
          if (info.choices.empty()) {
            s.type = LeafSchema::Type::Integer;
          } else {
            s.type = LeafSchema::Type::Choice;
            s.choices = info.choices;
          }
          break;
        case ParameterKind::Boolean: s.type = LeafSchema::Type::Boolean; break;
        case ParameterKind::String: s.type = LeafSchema::Type::String; break;
      }
      if (!map_entry) {
        s.description = info.name;
        if (!info.unit.empty() && info.unit != "-") s.description += " [" + info.unit + "]";
      }
      return s;
    }

    class Writer {
    public:
      Writer(UserData& data, SchemaCollector* collector, bool place_unset)
          : d_(data), registry_(data), pool_(registry_), collector_(collector), place_unset_(place_unset) {}

      DeckFileV2 Build() {
        root_.type = Node::Type::Object;
        Cursor root{&root_, "", "Deck", "", Shape::Object};
        if (collector_) collector_->Object("Deck", Shape::Object, "");
        Struct(root, "$schema", Node::Make(Node::Type::String, kDeckFormatSchemaUrl),
               {LeafSchema::Type::String, {}, "URL of the JSON Schema of this format version."});
        Struct(root, "format", Node::Make(Node::Type::String, kDeckFormatName),
               {LeafSchema::Type::Const, {kDeckFormatName}, "Identifies a Skarstrom deck file."});
        Struct(root, "format_version", Node::Make(Node::Type::Integer, std::to_string(kDeckFormatVersion)),
               {LeafSchema::Type::Const, {std::to_string(kDeckFormatVersion)}, "Format version of this file."});
        for (const Section& s : Sections()) {
          const std::string key = s.key;
          Cursor c = s.array ? Array(root, key, s.def) : Object(root, key, s.def);
          if (key == "variables") Variables(c);
          else if (key == "fluid") Fluid(c);
          else if (key == "adsorbents") Adsorbents(c);
          else if (key == "bed") Bed(c);
          else if (key == "wall") Wall(c);
          else if (key == "layers") Layers(c);
          else if (key == "cycle") CycleSection(c);
          else if (key == "kpi") Kpi(c);
          else if (key == "sensitivity") Sensitivity(c);
          else if (key == "experimental_data") Datasets(c);
          else Claim(c, s.registry_prefix, {});
        }
        const auto left = pool_.Unclaimed();
        if (!left.empty()) {
          std::string list;
          for (size_t i = 0; i < left.size() && i < 5; ++i) list += (i ? ", " : "") + left[i]->Path();
          throw std::logic_error("deck file v2: " + std::to_string(left.size()) +
                                 " registry entries have no place in the layout (" + list + ")");
        }
        // A section with nothing in it (no emission factor set, no variables)
        // is left out.
        auto& m = root_.members;
        m.erase(std::remove_if(m.begin(), m.end(),
                               [](const auto& kv) {
                                 const Node& n = *kv.second;
                                 return (n.type == Node::Type::Object && n.members.empty()) ||
                                        (n.type == Node::Type::Array && n.items.empty());
                               }),
                m.end());
        // Drop the bookkeeping of what was removed.
        auto kept = [&](const std::string& pointer) {
          const size_t end = pointer.find('/', 1);
          const std::string key = pointer.substr(1, end == std::string::npos ? std::string::npos : end - 1);
          return root_.Find(key) != nullptr;
        };
        out_.structure.erase(
            std::remove_if(out_.structure.begin(), out_.structure.end(), [&](const auto& p) { return !kept(p); }),
            out_.structure.end());
        out_.text = Serialise(root_);
        return std::move(out_);
      }

    private:
      UserData& d_;
      ParameterRegistry registry_;
      Pool pool_;
      SchemaCollector* collector_;
      bool place_unset_;
      // Entries a save leaves out although they have a value (see Layers).
      std::set<std::string> omitted_;
      Node root_;
      DeckFileV2 out_;

      // ---- tree edits ------------------------------------------------------------

      static std::string ChildDef(const Cursor& parent, const std::string& key) {
        return parent.shape == Shape::Object ? parent.def + "." + key : parent.def + ".*";
      }

      Node* Add(Cursor& parent, const std::string& key, Node value) {
        auto owned = std::make_unique<Node>(std::move(value));
        Node* raw = owned.get();
        if (parent.node->type == Node::Type::Array) {
          parent.node->items.push_back(std::move(owned));
        } else {
          if (parent.node->Find(key))
            throw std::logic_error("deck file v2: two values for " + parent.pointer + "/" + key);
          parent.node->members.emplace_back(key, std::move(owned));
        }
        return raw;
      }

      std::string ChildPointer(const Cursor& parent, const std::string& key) const {
        if (parent.node->type == Node::Type::Array) return parent.pointer + "/" + std::to_string(parent.node->items.size());
        return parent.pointer + "/" + EscapePointerToken(key);
      }

      // Every object and array created, by pointer, so a later leaf finds its
      // definition and tag.
      std::map<std::string, Cursor> cursors_;
      Cursor Keep(Cursor c) {
        cursors_[c.pointer] = c;
        return c;
      }

      // An object (or map) under `key`: the existing one, or a new one.
      Cursor Object(Cursor& parent, const std::string& key, const std::string& def = "", const std::string& tag = "",
                    Shape shape = Shape::Object) {
        if (parent.node->type == Node::Type::Object && parent.node->Find(key))
          return cursors_.at(parent.pointer + "/" + EscapePointerToken(key));
        const std::string d = def.empty() ? ChildDef(parent, key) : def;
        Cursor c;
        c.pointer = ChildPointer(parent, key);
        c.node = Add(parent, key, Node::Make(Node::Type::Object));
        c.def = d;
        c.tag = tag;
        c.shape = shape;
        Keep(c);
        if (collector_) {
          collector_->Object(d, shape, tag);
          collector_->Child(parent.def, parent.tag, parent.shape == Shape::Object ? key : "*", d);
        }
        if (!tag.empty()) Struct(c, "kind", Node::Make(Node::Type::String, tag), {LeafSchema::Type::Choice, {}, ""});
        return c;
      }
      Cursor Map(Cursor& parent, const std::string& key) { return Object(parent, key, "", "", Shape::Map); }
      Cursor Array(Cursor& parent, const std::string& key, const std::string& def = "") {
        if (parent.node->Find(key)) return cursors_.at(parent.pointer + "/" + EscapePointerToken(key));
        const std::string d = def.empty() ? ChildDef(parent, key) : def;
        Cursor c;
        c.pointer = ChildPointer(parent, key);
        c.node = Add(parent, key, Node::Make(Node::Type::Array));
        // An array's definition is that of its items.
        c.def = d;
        c.shape = Shape::Array;
        Keep(c);
        if (collector_) collector_->Child(parent.def, parent.tag, parent.shape == Shape::Object ? key : "*", "[]" + d);
        return c;
      }
      // A new object appended to an array.
      Cursor Push(Cursor& array, const std::string& tag = "") {
        Cursor c;
        c.pointer = ChildPointer(array, "");
        c.node = Add(array, "", Node::Make(Node::Type::Object));
        c.def = array.def;
        c.tag = tag;
        Keep(c);
        if (collector_) collector_->Object(c.def, Shape::Object, tag);
        if (!tag.empty()) Struct(c, "kind", Node::Make(Node::Type::String, tag), {LeafSchema::Type::Choice, {}, ""});
        return c;
      }
      // The child at `token` (a key, or a position of an array): the existing
      // one, or a new object.
      Cursor Descend(Cursor& parent, const std::string& token) {
        if (parent.node->type == Node::Type::Array) {
          const auto it = cursors_.find(parent.pointer + "/" + token);
          if (it == cursors_.end()) throw std::logic_error("deck file v2: no item " + token + " in " + parent.pointer);
          return it->second;
        }
        return Object(parent, token);
      }

      void Struct(Cursor& c, const std::string& key, Node value, const LeafSchema& schema) {
        const std::string pointer = ChildPointer(c, key);
        Add(c, key, std::move(value));
        out_.structure.push_back(pointer);
        if (collector_) collector_->Leaf(c.def, c.tag, c.shape == Shape::Object ? key : "*", schema);
      }
      void StructString(Cursor& c, const std::string& key, const std::string& s, LeafSchema::Type t = LeafSchema::Type::String,
                        std::vector<std::string> choices = {}, std::string description = {}) {
        Struct(c, key, Node::Make(Node::Type::String, s), {t, std::move(choices), std::move(description)});
      }
      void StructInt(Cursor& c, const std::string& key, long long v, LeafSchema::Type t = LeafSchema::Type::Integer,
                     std::string description = {}) {
        Struct(c, key, Node::Make(Node::Type::Integer, std::to_string(v)), {t, {}, std::move(description)});
      }
      void StructNumber(Cursor& c, const std::string& key, double v, std::string description = {}) {
        if (!std::isfinite(v)) return;
        Struct(c, key, Node::Make(Node::Type::Number, ShortestNumber(v)), {LeafSchema::Type::Number, {}, std::move(description)});
      }
      void StructBool(Cursor& c, const std::string& key, bool v, std::string description = {}) {
        Struct(c, key, Node::Make(Node::Type::Boolean, v ? "true" : "false"), {LeafSchema::Type::Boolean, {}, std::move(description)});
      }
      template <class T>
      void StructList(Cursor& c, const std::string& key, const std::vector<T>& items, LeafSchema::Type t,
                      std::string description = {}) {
        Node n = Node::Make(Node::Type::Array);
        for (const auto& x : items) {
          if constexpr (std::is_same_v<T, std::string>) {
            n.items.push_back(std::make_unique<Node>(Node::Make(Node::Type::String, x)));
          } else if constexpr (std::is_floating_point_v<T>) {
            n.items.push_back(std::make_unique<Node>(Node::Make(Node::Type::Number, ShortestNumber(x))));
          } else {
            n.items.push_back(std::make_unique<Node>(Node::Make(Node::Type::Integer, std::to_string(x))));
          }
        }
        Struct(c, key, std::move(n), {t, {}, std::move(description)});
      }
      // The schema learns that `key` of this object is a profiled value, even
      // when this deck writes it as a constant.
      void Profiled(const Cursor& c, const std::string& key) {
        if (collector_) collector_->Leaf(c.def, c.tag, key, {LeafSchema::Type::Profiled, {}, ""});
      }

      // ---- registry entries -------------------------------------------------------

      // The JSON value of a registry entry; nullopt for an unset (NaN) value.
      std::optional<Node> Render(const Parameter& p) const {
        const ParameterInfo& info = p.Info();
        switch (info.kind) {
          case ParameterKind::Expression: {
            const std::string text = p.GetText();
            double v = 0.0;
            if (PlainNumber(text, v)) {
              if (std::isnan(v)) return std::nullopt;
              if (std::isfinite(v)) return Node::Make(Node::Type::String, ShortestNumber(v));
              return Node::Make(Node::Type::String, text);
            }
            if (text.find_first_not_of(" \t") == std::string::npos) {
              const double x = p.GetValue();
              if (std::isnan(x)) return std::nullopt;
              return Node::Make(Node::Type::String, ShortestNumber(x));
            }
            return Node::Make(Node::Type::String, text);
          }
          case ParameterKind::Real: {
            const double v = p.GetValue();
            if (std::isnan(v)) return std::nullopt;
            return Node::Make(Node::Type::String, ShortestNumber(v));
          }
          case ParameterKind::Integer: {
            const long long n = std::llround(p.GetValue());
            if (!info.choices.empty() && n >= 0 && n < static_cast<long long>(info.choices.size()))
              return Node::Make(Node::Type::String, info.choices[static_cast<size_t>(n)]);
            return Node::Make(Node::Type::Integer, std::to_string(n));
          }
          case ParameterKind::Boolean:
            return Node::Make(Node::Type::Boolean, p.GetValue() != 0.0 ? "true" : "false");
          case ParameterKind::String:
            return Node::Make(Node::Type::String, p.GetText());
        }
        return std::nullopt;
      }

      // Writes `p` (leaf `leaf` below `owner`) at its place.
      void Place(Cursor owner, const Parameter& p, std::string_view leaf, const std::vector<Rule>& rules) {
        std::optional<Node> value = Render(p);
        if (omitted_.count(p.Path()) && !place_unset_ && !collector_) {
          out_.omitted.push_back(p.Path());
          return;
        }
        if (!value) {
          out_.unset.push_back(p.Path());
          if (!place_unset_) return;
          value = Node::Make(Node::Type::String, "");
        }
        std::string rest(leaf);
        Cursor cur = owner;
        for (const Rule& r : rules) {
          if (!r.Matches(rest)) continue;
          for (const auto& t : r.tokens) cur = Descend(cur, t);
          rest = rest.substr(r.prefix.size());
          break;
        }
        const std::vector<Segment> segs = SplitLeaf(rest);
        if (segs.empty()) throw std::logic_error("deck file v2: empty leaf for " + p.Path());
        for (size_t i = 0; i < segs.size(); ++i) {
          const Segment& s = segs[i];
          const bool last = i + 1 == segs.size();
          const bool next_bracket = !last && segs[i + 1].bracket;
          if (cur.node->type == Node::Type::Array) {
            // A 1-based position of a list.
            if (!s.bracket) throw std::logic_error("deck file v2: list " + cur.pointer + " needs a position in " + p.Path());
            const size_t index = static_cast<size_t>(std::stoul(s.text));
            if (index == 0) throw std::logic_error("deck file v2: position 0 in " + p.Path());
            while (cur.node->items.size() < index) Push(cur);
            if (last) throw std::logic_error("deck file v2: list item " + p.Path() + " is not an object");
            cur = cursors_.at(cur.pointer + "/" + std::to_string(index - 1));
            continue;
          }
          if (last) {
            Leaf(cur, s.text, p, std::move(*value));
            return;
          }
          if (next_bracket && !s.bracket && PositionalCollection(s.text)) cur = Array(cur, s.text);
          else if (next_bracket) cur = Map(cur, s.text);
          else cur = Descend(cur, s.text);
        }
      }

      void Leaf(Cursor& c, const std::string& key, const Parameter& p, Node value, bool formula = false) {
        const std::string pointer = ChildPointer(c, key);
        Add(c, key, std::move(value));
        out_.placements.push_back({p.Path(), pointer, formula});
        if (collector_) {
          const bool entry = c.shape != Shape::Object;
          collector_->Leaf(c.def, c.tag, entry ? "*" : key, Describe(p.Info(), entry));
        }
      }

      static bool Plain(std::string_view leaf) { return leaf.find_first_of(".[") == std::string_view::npos; }
      static bool Routed(std::string_view leaf, const std::vector<Rule>& rules) {
        return std::any_of(rules.begin(), rules.end(), [&](const Rule& r) { return r.Matches(leaf); });
      }

      // The entries under `prefix`, written below `owner`. `plain_first`:
      // only the plain leaves now (no dot, no bracket, no rule); the rest is
      // returned for a later Finish, so structure can go in between.
      std::vector<const Parameter*> Claim(Cursor owner, const std::string& prefix, const std::vector<Rule>& rules,
                                          bool plain_first = false) {
        std::vector<const Parameter*> later;
        for (const Parameter* p : pool_.Claim(prefix)) {
          const std::string_view leaf = std::string_view(p->Path()).substr(prefix.size());
          if (plain_first && (!Plain(leaf) || Routed(leaf, rules))) {
            later.push_back(p);
            continue;
          }
          Place(owner, *p, leaf, rules);
        }
        return later;
      }
      void Finish(Cursor owner, const std::string& prefix, const std::vector<const Parameter*>& later,
                  const std::vector<Rule>& rules) {
        for (const Parameter* p : later) Place(owner, *p, std::string_view(p->Path()).substr(prefix.size()), rules);
      }

      // The leaves `names` (after `prefix`) belong to the object at `tokens`.
      static Rule SlotRule(const std::string& prefix, std::vector<std::string> names, std::vector<std::string> tokens) {
        return Rule{prefix, std::move(names), std::move(tokens), false};
      }
      // Every leaf after `prefix` belongs to the object at `tokens`.
      static Rule PrefixRule(const std::string& prefix, std::vector<std::string> tokens) {
        return Rule{prefix, {}, std::move(tokens), true};
      }

      // ---- sections -----------------------------------------------------------------

      void Variables(Cursor& list) {
        for (const auto& var : d_.variable_registry.GetAll()) {
          Cursor v = Push(list);
          StructString(v, "name", var.name, LeafSchema::Type::String, {}, "Name used in expressions.");
          StructString(v, "category", build::VariableCategoryKind(var.unit_category), LeafSchema::Type::Choice,
                       build::VariableCategoryKinds(), "Unit category.");
          const std::string path = "variable[" + var.name + "]";
          for (const Parameter* p : pool_.Claim(path)) {
            if (p->Path() != path) continue;
            if (!var.value_expr.empty()) {
              Leaf(v, "value", *p, Node::Make(Node::Type::String, var.value_expr), true);
            } else if (auto value = Render(*p)) {
              Leaf(v, "value", *p, std::move(*value));
            } else {
              out_.unset.push_back(p->Path());
            }
          }
          if (!var.description.empty()) StructString(v, "description", var.description, LeafSchema::Type::String, {}, "Note.");
        }
      }

      void Fluid(Cursor& c) {
        StructList(c, "components", d_.fluid.components_, LeafSchema::Type::StringList,
                   "Components in order: CoolProp names, or user components (user_component).");
        Claim(c, "fluid.", {});
      }

      void Adsorbents(Cursor& list) {
        std::vector<AdsorbentID> ids;
        for (const auto& [id, ads] : d_.adsorbent_directory.GetAll()) ids.push_back(id);
        std::sort(ids.begin(), ids.end());
        for (AdsorbentID id : ids) {
          auto& ads = d_.adsorbent_directory.Get(id);
          auto& src = ads.adsorption_source_;
          const std::string ap = "adsorbent[" + std::to_string(id) + "].";
          Cursor a = Push(list);
          StructInt(a, "id", static_cast<long long>(id), LeafSchema::Type::Id, "Adsorbent id (layer compositions name it).");
          StructString(a, "name", ads.name_);

          std::vector<Rule> rules;
          std::vector<const Parameter*> later;
          {
            // Which components have rate-model entries (a reaction-only
            // loading has none).
            std::vector<std::string> rated;
            for (const auto& c : d_.fluid.components_)
              for (const auto& p : registry_.All())
                if (p.Path().rfind(ap + "kinetics[" + c + "].", 0) == 0) {
                  rated.push_back(c);
                  break;
                }
            later = Claim(a, ap, {}, true);  // the solid's own values (no rules apply to plain leaves)

            Cursor iso = Map(a, "isotherm");
            for (const auto& c : d_.fluid.components_) {
              const auto it = src.IsothermMap().find(c);
              if (it == src.IsothermMap().end()) continue;
              Object(iso, c, "Isotherm", IsothermKind(it->second).tag);
            }
            if (!rated.empty()) {
              Cursor kin = Map(a, "kinetics");
              for (const auto& c : rated) {
                const auto mt = src.mass_transfer_models_.find(c);
                if (mt == src.mass_transfer_models_.end() || !mt->second) continue;
                IMassTransferModel* m = mt->second.get();
                const std::string rate_tag = FamilyTag(ModelFamily::RateModel, static_cast<size_t>(m->GetModelType()));
                Cursor rate = Object(kin, c, "RateModel", rate_tag);
                std::vector<std::string> rate_names;
                if (const KindDescriptor* k = FindKind(ModelFamily::RateModel, rate_tag))
                  for (const auto& p : k->parameters) rate_names.push_back(p.name);
                rules.push_back(SlotRule("kinetics[" + c + "].", rate_names, {"kinetics", c}));
                if (m->mtc_model_) {
                  Object(rate, "coefficient", "RateCoefficient",
                         FamilyTag(ModelFamily::RateCoefficient, static_cast<size_t>(m->mtc_model_->GetModelType())));
                  rules.push_back(PrefixRule("kinetics[" + c + "].", {"kinetics", c, "coefficient"}));
                }
              }
            }
            if (!ads.reaction_source_.reactions_.empty()) {
              Cursor rx = Array(a, "reactions", "Reaction");
              size_t i = 0;
              for (auto& r : ads.reaction_source_.reactions_) {
                Cursor rv = Push(rx);
                StructInt(rv, "id", static_cast<long long>(r.id_), LeafSchema::Type::Id, "Reaction id.");
                StructString(rv, "name", r.name_);
                StructString(rv, "effectiveness_mode", KindName(build::EffectivenessKinds(), static_cast<int>(r.effectiveness_.mode_)),
                             LeafSchema::Type::Choice, build::EffectivenessKinds(), "Effectiveness factor model.");
                if (!r.effectiveness_.key_component_.empty())
                  StructString(rv, "key_component", r.effectiveness_.key_component_, LeafSchema::Type::String, {},
                               "Key reactant of the effectiveness factor.");
                StructString(rv, "step_scope", r.step_scope_ == StepScope::Listed ? "listed" : "all", LeafSchema::Type::Choice,
                             {"all", "listed"}, "The steps the reaction runs in: all, or those listed in steps.");
                if (r.step_scope_ == StepScope::Listed) {
                  std::vector<long long> steps;
                  for (std::size_t s : r.steps_) steps.push_back(static_cast<long long>(s));
                  StructList(rv, "steps", steps, LeafSchema::Type::IdList, "Step ids.");
                }
                if (r.rate_) Object(rv, "rate", "ReactionRate", ReactionRateKindString(r.rate_->GetType()));
                rules.push_back(PrefixRule("reaction[" + std::to_string(r.id_) + "].", {"reactions", std::to_string(i)}));
                ++i;
              }
            }
            if (!ads.degradation_.Empty()) {
              Cursor deg = Object(a, "degradation");
              Cursor mech = Array(deg, "mechanisms", "DegradationMechanism");
              size_t i = 0;
              for (auto& m : ads.degradation_.mechanisms_) {
                Cursor mv = Push(mech);
                StructInt(mv, "id", static_cast<long long>(m.id_), LeafSchema::Type::Id, "Mechanism id.");
                StructString(mv, "name", m.name_);
                StructString(mv, "target", m.target_, LeafSchema::Type::String, {},
                             "What the mechanism lowers: a component's capacity, or * for the whole adsorbent.");
                if (m.rate_) Object(mv, "rate", "DegradationRate", ReactionRateKindString(m.rate_->GetType()));
                rules.push_back(PrefixRule("degradation[" + std::to_string(m.id_) + "].",
                                           {"degradation", "mechanisms", std::to_string(i)}));
                ++i;
              }
            }
          }
          Finish(a, ap, later, rules);
        }
      }

      void Bed(Cursor& c) {
        auto& bed = d_.bed;
        std::vector<Rule> rules;
        const std::string shape = KindName(build::BedShapeKinds(), static_cast<int>(bed.shape_.index()));
        rules.push_back(SlotRule("", SlotParameters(*FindKindSlot("BedShape"), shape), {"shape"}));
        auto* h = bed.equations_.particle_heat_transfer_model_.get();
        const std::string particle =
            h ? FamilyTag(ModelFamily::ParticleHeatTransfer, static_cast<size_t>(h->GetModelType())) : std::string();
        if (h) rules.push_back(SlotRule("", SlotParameters(*FindKindSlot("ParticleHeatTransfer"), particle),
                                        {"particle_heat_transfer"}));
        auto later = Claim(c, "bed.", rules, true);
        Object(c, "shape", "BedShape", shape);
        if (h) Object(c, "particle_heat_transfer", "ParticleHeatTransfer", particle);
        Finish(c, "bed.", later, rules);
      }

      void Wall(Cursor& c) {
        auto& bed = d_.bed;
        StructString(c, "material", KindName(build::WallMaterialKinds(), static_cast<int>(bed.wall_.material)),
                     LeafSchema::Type::Choice, build::WallMaterialKinds(),
                     "Wall material (sets the wall's properties; custom: the values given here).");
        std::vector<Rule> rules;
        // The wall values themselves; the boundary's are held back.
        std::vector<std::string> boundary_names;
        for (const auto& [t, names] : WallBoundaryParameters())
          boundary_names.insert(boundary_names.end(), names.begin(), names.end());
        std::vector<const Parameter*> later;
        for (const Parameter* p : pool_.Claim("wall.")) {
          const std::string leaf = p->Path().substr(5);
          if (std::find(boundary_names.begin(), boundary_names.end(), leaf) != boundary_names.end()) later.push_back(p);
          else Place(c, *p, leaf, {});
        }
        auto* wb = bed.equations_.wall_temperature_boundary_condition_.get();
        const std::string tag = wb ? KindName(build::WallBoundaryKinds(), static_cast<int>(wb->GetModelType()))
                                   : std::string("zero_flux");
        Object(c, "boundary", "WallBoundary", tag);
        rules.push_back(SlotRule("", SlotParameters(*FindKindSlot("WallBoundary"), tag), {"boundary"}));
        Finish(c, "wall.", later, rules);
      }

      void Layers(Cursor& list) {
        for (auto& layer : d_.bed.layers_.layers_) {
          const std::string lp = "layer[" + std::to_string(layer.id_) + "].";
          Cursor l = Push(list);
          StructInt(l, "id", static_cast<long long>(layer.id_), LeafSchema::Type::Id, "Layer id.");
          StructString(l, "name", layer.name_);
          StructString(l, "kind", KindName(build::LayerKinds(), static_cast<int>(layer.kind_)), LeafSchema::Type::Choice,
                       build::LayerKinds(), "Packed particles or a structured (monolith, laminate) layer.");
          // Pellets without a core: the core's values are left out, so that
          // the file is the one written before they existed.
          if (!layer.core_radius_ratio_.HasExpression() && layer.core_radius_ratio_.Get() == 0.0)
            for (const char* leaf : {"core_radius_ratio", "core_density", "core_heat_capacity"}) omitted_.insert(lp + leaf);
          std::vector<Rule> rules;
          std::vector<std::tuple<std::string, std::string, std::string>> slots;  // key, definition, tag
          auto& le = layer.equations_;
          auto slot = [&](const char* key, const char* def, ModelFamily f, auto* model) {
            if (!model) return;
            const std::string tag = FamilyTag(f, static_cast<size_t>(model->GetModelType()));
            rules.push_back(SlotRule("", SlotParameters(*FindKindSlot(def), tag), {key}));
            slots.emplace_back(key, def, tag);
          };
          slot("dispersion", "Dispersion", ModelFamily::Dispersion, le.dispersion_model_.get());
          slot("heat_dispersion", "HeatDispersion", ModelFamily::HeatDispersion, le.heat_dispersion_model_.get());
          slot("internal_heat_transfer", "InternalHeatTransfer", ModelFamily::InternalHeatTransfer,
               le.internal_heat_transfer_model_.get());
          slot("external_heat_transfer", "ExternalHeatTransfer", ModelFamily::ExternalHeatTransfer,
               le.external_heat_transfer_model_.get());
          auto later = Claim(l, lp, rules, true);
          for (const auto& [key, def, tag] : slots) Object(l, key, def, tag);
          Finish(l, lp, later, rules);
        }
      }

      void CycleSection(Cursor& c) {
        Claim(c, "cycle.", {});
        Lines(c);
        Cursor steps = Array(c, "steps", "Step");
        for (auto& st : d_.cycle.step_list_) Step(steps, st);
        Connections(c);
      }

      void Lines(Cursor& cycle) {
        if (d_.cycle.lines_.empty()) return;
        Cursor lines = Array(cycle, "lines", "Line");
        for (const auto& line : d_.cycle.lines_) {
          Cursor l = Push(lines);
          StructInt(l, "id", static_cast<long long>(line.id_), LeafSchema::Type::Id, "Line id.");
          StructString(l, "name", line.name_);
          StructString(l, "kind", LineKindName(line.kind_), LeafSchema::Type::Choice, {"source", "sink"},
                       "A source feeds inlets; a sink takes outlets (its temperature and composition are those of a "
                       "backflow).");
          Claim(l, "line[" + std::to_string(line.id_) + "].", {});
        }
      }

      // The endpoint's line, which gives its outside pressure, temperature and
      // composition: those keys are then absent.
      void LineRef(Cursor& endpoint, size_t line) {
        if (!d_.cycle.FindLine(line)) return;
        StructInt(endpoint, "line", static_cast<long long>(line), LeafSchema::Type::Id,
                  "The line (cycle.lines) that gives this endpoint its outside pressure, temperature and composition; "
                  "the endpoint does not have those keys then.");
      }

      void Step(Cursor& list, adsim::Step& st) {
        const std::string sp = "step[" + std::to_string(st.id_) + "].";
        Cursor s = Push(list);
        StructInt(s, "id", static_cast<long long>(st.id_), LeafSchema::Type::Id, "Step id.");
        StructString(s, "name", st.step_name_);
        std::vector<Rule> rules;
        auto* medium_profile = st.heating_medium_.temperature_profile_.get();
        const bool ramp = medium_profile && medium_profile->GetType() != BoundaryValueType::CONSTANT;
        std::string medium_tag;
        if (ramp) {
          medium_tag = FamilyTag(ModelFamily::Profile, static_cast<size_t>(medium_profile->GetType()));
          rules.push_back(PrefixRule("medium.temperature_" + medium_tag + "_", {"medium", "temperature"}));
        }
        auto later = Claim(s, sp, rules, true);
        End(s, "bottom", st.bottom_boundary_condition_.get());
        End(s, "top", st.top_boundary_condition_.get());
        Cursor medium = Object(s, "medium");
        ProfileObject(medium, "temperature", st.heating_medium_.temperature_profile_.get());
        Finish(s, sp, later, rules);
      }

      // The tag of a ramp, or "" for a constant (or absent) profile.
      static std::string RampTag(IBoundaryValue* profile) {
        if (!profile || profile->GetType() == BoundaryValueType::CONSTANT) return {};
        return FamilyTag(ModelFamily::Profile, static_cast<size_t>(profile->GetType()));
      }
      // The rule of a profiled value `head` (registry leaves <head>_<tag>_<name>),
      // written at `tokens` + head below the endpoint's object.
      static void ProfileRule(const std::string& head, IBoundaryValue* profile, std::vector<Rule>& rules,
                              std::vector<std::string> tokens = {}) {
        const std::string tag = RampTag(profile);
        if (tag.empty()) return;
        tokens.push_back(head);
        rules.push_back(PrefixRule(head + "_" + tag + "_", tokens));
      }
      // The ramp's object (none for a constant); the schema learns `head` is profiled.
      void ProfileObject(Cursor& owner, const std::string& head, IBoundaryValue* profile) {
        Profiled(owner, head);
        const std::string tag = RampTag(profile);
        if (!tag.empty()) Object(owner, head, "Profile", tag);
      }

      void Pump(Cursor& owner, IPump* pump, std::vector<Rule>& rules) {
        if (!pump || !pump->use_pump_) return;
        Cursor q = Object(owner, "pump", "Pump", FamilyTag(ModelFamily::Pump, static_cast<size_t>(pump->GetType()) + 1));
        if (pump->energy_eq_)
          Object(q, "energy", "PumpEnergy", FamilyTag(ModelFamily::PumpEnergy, static_cast<size_t>(pump->energy_eq_->GetType())));
        if (pump->efficiency_model_) {
          const std::string tag = FamilyTag(ModelFamily::PumpEfficiency, static_cast<size_t>(pump->efficiency_model_->GetType()));
          Object(q, "efficiency_model", "PumpEfficiency", tag);
          rules.push_back(SlotRule("pump.", SlotParameters(*FindKindSlot("PumpEfficiency"), tag), {"pump", "efficiency_model"}));
        }
      }

      void Tank(Cursor& owner, const BufferTankSource& t) {
        if (!t.IsActive() || t.source_endpoint_id_ == 0) return;
        Cursor b = Object(owner, "buffer_tank");
        StructInt(b, "source_endpoint", static_cast<long long>(t.source_endpoint_id_), LeafSchema::Type::Id,
                  "The endpoint whose moles of the previous cycle feed this inlet.");
      }

      static const char* DirectionName(BoundaryDirection d) { return d == BoundaryDirection::INLET ? "inlet" : "outlet"; }

      void End(Cursor& step, const char* where, IBoundaryCondition* bc) {
        auto* pressure = dynamic_cast<PressureBoundaryCondition*>(bc);
        auto* flow = dynamic_cast<FlowBoundaryCondition*>(bc);
        const std::string tag = pressure || flow ? FamilyTag(ModelFamily::Boundary, static_cast<size_t>(bc->GetType()))
                                                 : std::string("closed");
        Cursor e = Object(step, where, "End", tag);
        if (!pressure && !flow) return;
        StructString(e, "direction", DirectionName(bc->direction_), LeafSchema::Type::Choice, {"inlet", "outlet"},
                     "Inlet or outlet (an outlet's temperature and composition apply when the flow reverses).");
        if (pressure) {
          const std::string ep = "endpoint[" + std::to_string(pressure->endpoint_id_) + "].";
          StructInt(e, "id", static_cast<long long>(pressure->endpoint_id_), LeafSchema::Type::Id, "Endpoint id.");
          if (!pressure->name_.empty())
            StructString(e, "name", pressure->name_, LeafSchema::Type::String, {}, "The user's name of the boundary (a label).");
          LineRef(e, pressure->line_id_);
          std::vector<Rule> rules;
          ProfileRule("pressure", pressure->pressure_.get(), rules);
          ProfileRule("temperature", pressure->temperature_profile_.get(), rules);
          auto later = Claim(e, ep, rules, true);
          ProfileObject(e, "pressure", pressure->pressure_.get());
          ProfileObject(e, "temperature", pressure->temperature_profile_.get());
          Pump(e, pressure->pump_.get(), rules);
          Tank(e, pressure->buffer_tank_);
          Finish(e, ep, later, rules);
          return;
        }
        Cursor streams = Array(e, "streams", "Stream");
        for (auto& st : flow->streams_) {
          if (!st) continue;
          const std::string ep = "endpoint[" + std::to_string(st->endpoint_id_) + "].";
          const std::string kind = FamilyTag(ModelFamily::Stream, static_cast<size_t>(st->GetType()));
          Cursor s = Push(streams, kind);
          StructInt(s, "id", static_cast<long long>(st->endpoint_id_), LeafSchema::Type::Id, "Endpoint id.");
          StructString(s, "name", st->name_);
          LineRef(s, st->line_id_);
          std::vector<Rule> rules;
          ProfileRule("temperature", st->temperature_profile_.get(), rules);
          auto* bs = dynamic_cast<BoundaryStream*>(st.get());
          auto* vs = dynamic_cast<ValveBoundaryStream*>(st.get());
          auto* ps = dynamic_cast<PumpBoundaryStream*>(st.get());
          std::string flow_tag, power_tag;
          if (bs && bs->boundary_flow_) {
            flow_tag = FamilyTag(ModelFamily::Flow, static_cast<size_t>(bs->boundary_flow_->GetType()));
            ProfileRule(flow_tag, bs->boundary_flow_->profile_.get(), rules, {"flow"});
            rules.push_back(SlotRule("", {flow_tag}, {"flow"}));
          }
          if (vs) ProfileRule("pressure", vs->boundary_value_.get(), rules);
          // A pump stream's pressure setpoint, listed while it is on.
          IBoundaryValue* setpoint = ps && ps->use_setpoint_ ? ps->setpoint_.get() : nullptr;
          if (setpoint) ProfileRule("pressure", setpoint, rules);
          if (ps && ps->power_) {
            power_tag = FamilyTag(ModelFamily::PumpPower, static_cast<size_t>(ps->power_->GetType()));
            rules.push_back(SlotRule("", SlotParameters(*FindKindSlot("PumpPower"), power_tag), {"power"}));
          }
          auto later = Claim(s, ep, rules, true);
          ProfileObject(s, "temperature", st->temperature_profile_.get());
          if (!flow_tag.empty()) {
            Cursor f = Object(s, "flow", "Flow", flow_tag);
            ProfileObject(f, flow_tag, bs->boundary_flow_->profile_.get());
          }
          if (vs) ProfileObject(s, "pressure", vs->boundary_value_.get());
          if (setpoint) ProfileObject(s, "pressure", setpoint);
          if (!power_tag.empty()) Object(s, "power", "PumpPower", power_tag);
          if (bs) Pump(s, bs->pump_.get(), rules);
          if (ps) Pump(s, ps->pump_.get(), rules);
          Tank(s, st->buffer_tank_);
          Finish(s, ep, later, rules);
        }
      }

      void Connections(Cursor& cycle) {
        std::map<size_t, std::vector<size_t>> by_pair;
        for (auto& h : d_.cycle.Endpoints()) {
          const Connection* c = h.stream ? &h.stream->connection_ : (h.pressure ? &h.pressure->connection_ : nullptr);
          if (c && c->IsConnected()) by_pair[c->GetID()].push_back(h.id);
        }
        std::vector<std::vector<size_t>> pairs;
        for (auto& [id, eps] : by_pair)
          if (eps.size() == 2) pairs.push_back(eps);
        if (pairs.empty()) return;
        Cursor list = Array(cycle, "connections", "Connection");
        for (const auto& eps : pairs) {
          Cursor c = Push(list);
          std::vector<long long> ids(eps.begin(), eps.end());
          StructList(c, "endpoints", ids, LeafSchema::Type::IdList, "The two connected endpoints.");
        }
      }

      void Kpi(Cursor& c) {
        Claim(c, "kpi.", {});
        if (d_.kpi_config.per_component.empty()) return;
        Cursor comps = Map(c, "components");
        for (const auto& cfg : d_.kpi_config.per_component) {
          Cursor k = Object(comps, cfg.product_component, "KpiComponent");
          auto ids = [&](const std::vector<KPIEndpointRef>& refs) {
            std::vector<long long> out;
            for (KPIEndpointRef r : refs)
              if (r.Resolve(d_.cycle.step_list_)) out.push_back(static_cast<long long>(r.endpoint_id));
            return out;
          };
          Claim(k, "kpi[" + cfg.product_component + "].", {});
          StructList(k, "feed", ids(cfg.feed_endpoints), LeafSchema::Type::IdList, "Feed endpoints.");
          StructList(k, "product", ids(cfg.product_endpoints), LeafSchema::Type::IdList, "Product endpoints.");
          StructList(k, "recycle", ids(cfg.recycle_endpoints), LeafSchema::Type::IdList, "Recycle endpoints.");
        }
      }

      void Sensitivity(Cursor& c) {
        Claim(c, "sensitivity.", {});
        const sensitivity::Study& study = d_.sensitivity_study;
        if (!study.inputs.empty()) {
          Cursor inputs = Array(c, "inputs", "SensitivityInput");
          for (const auto& in : study.inputs) {
            Cursor v = Push(inputs);
            StructString(v, "path", in.path, LeafSchema::Type::String, {}, "Registry path of the input.");
            StructString(v, "distribution", sensitivity::DistributionName(in.distribution), LeafSchema::Type::Choice,
                         {"uniform", "triangular", "normal"}, "Distribution of the input.");
            StructNumber(v, "lower", in.lower);
            StructNumber(v, "upper", in.upper);
            StructNumber(v, "mode", in.mode);
            StructNumber(v, "mean", in.mean);
            StructNumber(v, "sd", in.sd);
          }
        }
        if (!study.outputs.empty())
          StructList(c, "outputs", study.outputs, LeafSchema::Type::StringList, "Component.kpi names.");
        if (!study.policy.settings.empty()) {
          Cursor settings = Array(c, "settings", "SensitivitySetting");
          for (const auto& [path, text] : study.policy.settings) {
            Cursor v = Push(settings);
            StructString(v, "path", path, LeafSchema::Type::String, {}, "Registry path.");
            StructString(v, "text", text, LeafSchema::Type::String, {}, "Text set before each run's sample values.");
          }
        }
      }

      void Datasets(Cursor& list) {
        for (const XYData& xy : d_.exp_data_.GetAllData()) {
          const ObservableBinding& b = xy.observable;
          Cursor v = Push(list);
          StructString(v, "name", xy.name);
          StructString(v, "x_label", xy.x_label);
          StructString(v, "y_label", xy.y_label);
          Cursor o = Object(v, "observable", "Observable");
          StructString(o, "kind", ObservableKindTags()[static_cast<size_t>(b.kind)], LeafSchema::Type::Choice,
                       ObservableKindTags(), "What the dataset measures (none: not bound).");
          StructString(o, "variable", b.variable, LeafSchema::Type::String, {}, "Series name (bulk, component) or KPI name.");
          StructString(o, "component", b.component);
          StructString(o, "location", ObservableLocationTags()[static_cast<size_t>(b.location)], LeafSchema::Type::Choice,
                       ObservableLocationTags());
          StructNumber(o, "z", b.z, "Position from the bottom with location position [m].");
          StructInt(o, "cycle", b.cycle, LeafSchema::Type::Integer, "0-based cycle; -1: the last logged.");
          StructInt(o, "cycle_offset", b.cycle_offset, LeafSchema::Type::Integer, "KPI: solver cycle = x + cycle_offset.");
          StructString(o, "x_unit", b.x_unit);
          StructNumber(o, "x_scale", b.x_scale, "Seconds per x unit.");
          StructString(o, "y_unit", b.y_unit, LeafSchema::Type::String, {}, "Unit of y; empty: the observable's SI unit.");
          StructNumber(o, "weight", b.weight, "Weight in a multi-dataset objective.");
          if (!b.uncertainty.empty())
            StructList(o, "uncertainty", b.uncertainty, LeafSchema::Type::NumberList, "Standard deviation per point.");
          StructList(v, "x", xy.x, LeafSchema::Type::NumberList);
          StructList(v, "y", xy.y, LeafSchema::Type::NumberList);
        }
      }
    };

  }  // namespace

  DeckFileV2 Write(UserData& data, SchemaCollector* collector, bool place_unset) {
    data.cycle.EnsureIds();
    data.cycle.ResolveBufferTankReferences();
    Writer w(data, collector, place_unset);
    return w.Build();
  }

}  // namespace adsim::deck_v2

namespace adsim {

  DeckFileV2 WriteDeckFileV2(UserData& data) { return deck_v2::Write(data, nullptr); }

  std::string SaveDeck(UserData& data) { return deck_v2::Write(data, nullptr).text; }

}  // namespace adsim
