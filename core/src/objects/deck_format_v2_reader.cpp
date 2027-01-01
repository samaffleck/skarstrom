/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The version 2 deck file reader (deck_format_v2.h, ReadDeckFileV2) and the
// migration chain.
//
// The reader is the writer run backwards. It builds the structure the
// document describes (ids, names, kinds and the keys of the component- and
// id-keyed maps) with the deck builder, asks the writer where that structure
// puts every registry entry (WriteDeckFileV2's placements: the one layout
// table, in deck_format_v2.cpp), and sets each entry from the value at its
// JSON pointer through the parameter registry. Every key of the document must
// then be one of the writer's placements or structural values.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <cereal/external/rapidjson/document.h>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/math/expression_param.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/sensitivity_study.h"
#include "deck_format_v2_internal.h"

namespace adsim {

  namespace {

    // 2 -> 3: the default advection scheme changed from WENO to WENOScaled. A
    // format 2 document that leaves the scheme out was a WENO run: say so. (A
    // `settings` that is not an object is the reader's error.)
    void KeepWenoOfFormat2(CEREAL_RAPIDJSON_NAMESPACE::Document& doc, DeckLoadReport& report) {
      namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
      auto& alloc = doc.GetAllocator();
      if (!doc.HasMember("settings")) doc.AddMember("settings", rj::Value(rj::kObjectType), alloc);
      rj::Value& settings = doc["settings"];
      if (!settings.IsObject() || settings.HasMember("advection_scheme")) return;
      settings.AddMember("advection_scheme", "weno", alloc);
      report.notes.push_back("Set settings.advection_scheme to weno, the default of deck format 2, which the file "
                             "leaves out.");
    }

    // 3 -> 4: version 4 adds optional keys only (cycle.lines, an endpoint's
    // "line", a pressure end's "name"), so the document does not change.
    // 4 -> 5: the same (the "heater" of a "buffer_tank").
    // 6 -> 7: the same (the bed shape kind "tapered").
    // 7 -> 8: the same (the bed shape kind "radial_annulus").
    void NoChange(CEREAL_RAPIDJSON_NAMESPACE::Document&, DeckLoadReport&) {}

    // 5 -> 6: the capacity-factor modes "none" (K = 1) and "fixed" (K a number)
    // are gone, and the default mode is "slope". A gas-side term with one of
    // them (or with no mode: none was the default of version 5) takes the slope
    // form, which changes the results: a warning of the report.
    void SlopeCapacityOfFormat5(CEREAL_RAPIDJSON_NAMESPACE::Document& doc, DeckLoadReport& report) {
      namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
      auto& alloc = doc.GetAllocator();
      // The member of an object that is itself an object, else null. (Another
      // type is the reader's error.)
      auto object = [](rj::Value& v, const std::string& key) -> rj::Value* {
        const auto it = v.FindMember(key.c_str());
        return it != v.MemberEnd() && it->value.IsObject() ? &it->value : nullptr;
      };
      auto on = [](const rj::Value* resistances, const char* tag) {
        if (!resistances) return false;
        const auto it = resistances->FindMember(tag);
        return it != resistances->MemberEnd() && it->value.IsBool() && it->value.GetBool();
      };
      const auto adsorbents = doc.FindMember("adsorbents");
      if (adsorbents == doc.MemberEnd() || !adsorbents->value.IsArray()) return;
      std::vector<std::string> changed;
      for (auto& a : adsorbents->value.GetArray()) {
        rj::Value* kinetics = a.IsObject() ? object(a, "kinetics") : nullptr;
        if (!kinetics) continue;
        for (auto& k : kinetics->GetObject()) {
          rj::Value* coefficient = k.value.IsObject() ? object(k.value, "coefficient") : nullptr;
          if (!coefficient) continue;
          for (const std::string pre : {"", "slow_"}) {
            const std::string key = pre + "capacity_factor_mode";
            const rj::Value* resistances = object(*coefficient, pre + "resistances");
            const bool gas_side = on(resistances, "film") || on(resistances, "macropore");
            const auto mode = coefficient->FindMember(key.c_str());
            const bool given = mode != coefficient->MemberEnd();
            if (given && !mode->value.IsString()) continue;
            const std::string text = given ? mode->value.GetString() : "none";
            if (text != "none" && text != "fixed") continue;
            coefficient->RemoveMember(key.c_str());
            coefficient->RemoveMember((pre + "capacity_factor").c_str());
            if (!gas_side) continue;
            coefficient->AddMember(rj::Value(key.c_str(), alloc), rj::Value("slope"), alloc);
            const auto name = a.FindMember("name");
            changed.push_back((name != a.MemberEnd() && name->value.IsString() ? name->value.GetString() + std::string(" ")
                                                                               : std::string()) +
                              k.name.GetString() + (pre.empty() ? "" : " (slow site)"));
          }
        }
      }
      if (!changed.empty()) report.warnings.push_back(deck_v2::CapacityReplacedWarning(changed));
    }

  }  // namespace

  const std::vector<DeckMigration>& DeckMigrations() {
    // chain[i] upgrades format i + 2 to i + 3.
    static const std::vector<DeckMigration> chain = {KeepWenoOfFormat2, NoChange, NoChange, SlopeCapacityOfFormat5, NoChange, NoChange};
    return chain;
  }

}  // namespace adsim

namespace adsim::deck_v2 {

  namespace {

    namespace rj = CEREAL_RAPIDJSON_NAMESPACE;

    // ---- JSON helpers ------------------------------------------------------------

    std::string Join(const std::string& pointer, const std::string& key) {
      return pointer + "/" + EscapePointerToken(key);
    }
    std::string Join(const std::string& pointer, size_t index) { return pointer + "/" + std::to_string(index); }

    const char* TypeName(const rj::Value& v) {
      if (v.IsObject()) return "an object";
      if (v.IsArray()) return "an array";
      if (v.IsString()) return "a string";
      if (v.IsBool()) return "true or false";
      if (v.IsNull()) return "null";
      return "a number";
    }

    [[noreturn]] void Fail(const std::string& pointer, const std::string& what) {
      throw DeckLoadError(pointer, "deck file " + (pointer.empty() ? std::string("/") : pointer) + ": " + what);
    }

    // The value at a JSON pointer, or nullptr.
    const rj::Value* At(const rj::Value& root, const std::string& pointer) {
      const rj::Value* v = &root;
      size_t i = 0;
      while (i < pointer.size()) {
        if (pointer[i] != '/') return nullptr;
        const size_t end = pointer.find('/', i + 1);
        const std::string token = pointer.substr(i + 1, end == std::string::npos ? std::string::npos : end - i - 1);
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
          const auto m = v->FindMember(rj::Value(key.c_str(), static_cast<rj::SizeType>(key.size())));
          if (m == v->MemberEnd()) return nullptr;
          v = &m->value;
        } else if (v->IsArray()) {
          char* stop = nullptr;
          const unsigned long n = std::strtoul(key.c_str(), &stop, 10);
          if (key.empty() || *stop != '\0' || n >= v->Size()) return nullptr;
          v = &(*v)[static_cast<rj::SizeType>(n)];
        } else {
          return nullptr;
        }
        i = end == std::string::npos ? pointer.size() : end;
      }
      return v;
    }

    const rj::Value* Member(const rj::Value& obj, const char* key) {
      if (!obj.IsObject()) return nullptr;
      const auto m = obj.FindMember(key);
      return m == obj.MemberEnd() ? nullptr : &m->value;
    }

    const rj::Value& Expect(const rj::Value& v, bool ok, const char* what, const std::string& pointer) {
      if (!ok) Fail(pointer, std::string("expected ") + what + ", found " + TypeName(v));
      return v;
    }
    const rj::Value& ExpectObject(const rj::Value& v, const std::string& pointer) {
      return Expect(v, v.IsObject(), "an object", pointer);
    }
    const rj::Value& ExpectArray(const rj::Value& v, const std::string& pointer) {
      return Expect(v, v.IsArray(), "an array", pointer);
    }

    // The member `key` of object `obj` (at `pointer`): its text; `fallback` when
    // absent and not required.
    std::string Text(const rj::Value& obj, const char* key, const std::string& pointer, bool required = true,
                     const std::string& fallback = {}) {
      const rj::Value* v = Member(obj, key);
      if (!v) {
        if (required) Fail(pointer, std::string("\"") + key + "\" is required");
        return fallback;
      }
      if (!v->IsString()) Fail(Join(pointer, key), std::string("expected a string, found ") + TypeName(*v));
      return std::string(v->GetString(), v->GetStringLength());
    }

    // An object id (an integer >= 1).
    size_t IdOf(const rj::Value& v, const std::string& pointer) {
      if (!v.IsUint64() || v.GetUint64() == 0) Fail(pointer, std::string("expected an id (an integer of 1 or more), found ") +
                                                                 (v.IsNumber() ? "a number below 1" : TypeName(v)));
      return static_cast<size_t>(v.GetUint64());
    }
    size_t Id(const rj::Value& obj, const char* key, const std::string& pointer) {
      const rj::Value* v = Member(obj, key);
      if (!v) Fail(pointer, std::string("\"") + key + "\" is required");
      return IdOf(*v, Join(pointer, key));
    }
    std::vector<size_t> IdList(const rj::Value& obj, const char* key, const std::string& pointer) {
      std::vector<size_t> out;
      const rj::Value* v = Member(obj, key);
      if (!v) return out;
      const std::string p = Join(pointer, key);
      ExpectArray(*v, p);
      for (rj::SizeType i = 0; i < v->Size(); ++i) out.push_back(IdOf((*v)[i], Join(p, i)));
      return out;
    }
    double Number(const rj::Value& obj, const char* key, const std::string& pointer, double fallback) {
      const rj::Value* v = Member(obj, key);
      if (!v) return fallback;
      if (!v->IsNumber()) Fail(Join(pointer, key), std::string("expected a number, found ") + TypeName(*v));
      return v->GetDouble();
    }
    std::vector<double> NumberList(const rj::Value& obj, const char* key, const std::string& pointer) {
      std::vector<double> out;
      const rj::Value* v = Member(obj, key);
      if (!v) return out;
      const std::string p = Join(pointer, key);
      ExpectArray(*v, p);
      out.reserve(v->Size());
      for (rj::SizeType i = 0; i < v->Size(); ++i) {
        if (!(*v)[i].IsNumber()) Fail(Join(p, i), std::string("expected a number, found ") + TypeName((*v)[i]));
        out.push_back((*v)[i].GetDouble());
      }
      return out;
    }
    std::vector<std::string> StringList(const rj::Value& obj, const char* key, const std::string& pointer) {
      std::vector<std::string> out;
      const rj::Value* v = Member(obj, key);
      if (!v) return out;
      const std::string p = Join(pointer, key);
      ExpectArray(*v, p);
      for (rj::SizeType i = 0; i < v->Size(); ++i) {
        if (!(*v)[i].IsString()) Fail(Join(p, i), std::string("expected a string, found ") + TypeName((*v)[i]));
        out.emplace_back((*v)[i].GetString(), (*v)[i].GetStringLength());
      }
      return out;
    }
    // The keys of the object `key` of `obj` (empty when absent).
    std::vector<std::string> Keys(const rj::Value& obj, const char* key, const std::string& pointer) {
      std::vector<std::string> out;
      const rj::Value* v = Member(obj, key);
      if (!v) return out;
      ExpectObject(*v, Join(pointer, key));
      for (auto it = v->MemberBegin(); it != v->MemberEnd(); ++it)
        out.emplace_back(it->name.GetString(), it->name.GetStringLength());
      return out;
    }
    // The "kind" of the object `key` of `obj`, `constant` when the value is
    // not an object (a profiled value written as its text), "" when absent.
    std::string ProfileKind(const rj::Value& obj, const char* key, const std::string& pointer) {
      const rj::Value* v = Member(obj, key);
      if (!v) return "";
      if (!v->IsObject()) return "constant";
      return Text(*v, "kind", Join(pointer, key));
    }

    // A plain number (the whole text), for the values the builder needs
    // before the registry sets them.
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

    // Runs a builder call; its error becomes a load error at `pointer`.
    template <class F>
    auto Guard(const std::string& pointer, F&& f) -> decltype(f()) {
      try {
        return f();
      } catch (const DeckLoadError&) {
        throw;
      } catch (const std::exception& e) {
        Fail(pointer, e.what());
      }
    }

    // Leaves exactly `keys` in a component-keyed map: missing keys get a
    // default value (the registry sets it), the others are erased.
    template <class M>
    void KeepKeys(M& map, const std::vector<std::string>& keys) {
      const std::set<std::string> want(keys.begin(), keys.end());
      for (auto it = map.begin(); it != map.end();) {
        if (!want.count(it->first)) it = map.erase(it);
        else ++it;
      }
      for (const auto& k : keys) map.try_emplace(k);
    }

    size_t Index(const std::vector<std::string>& tags, const std::string& tag, const char* what,
                 const std::string& pointer) {
      const auto it = std::find(tags.begin(), tags.end(), tag);
      if (it != tags.end()) return static_cast<size_t>(it - tags.begin());
      std::string valid;
      for (const auto& t : tags) valid += (valid.empty() ? "" : ", ") + t;
      Fail(pointer, "unknown " + std::string(what) + " kind '" + tag + "'; one of: " + valid);
    }

    // Levenshtein distance, for the "did you mean" of an unknown key.
    size_t Distance(const std::string& a, const std::string& b) {
      std::vector<size_t> row(b.size() + 1);
      for (size_t j = 0; j <= b.size(); ++j) row[j] = j;
      for (size_t i = 1; i <= a.size(); ++i) {
        size_t diag = row[0];
        row[0] = i;
        for (size_t j = 1; j <= b.size(); ++j) {
          const size_t up = row[j];
          row[j] = std::min({row[j] + 1, row[j - 1] + 1, diag + (a[i - 1] == b[j - 1] ? 0 : 1)});
          diag = up;
        }
      }
      return row[b.size()];
    }

    // ---- the reader ---------------------------------------------------------------

    class Reader {
    public:
      Reader(const rj::Value& doc, UserData& d, DeckLoadReport& report) : doc_(doc), d_(d), report_(report) {}

      void Run() {
        CheckRoot();
        Build();
        Settle();
        SetValues();
        Evaluate(CheckKeys());
      }

    private:
      const rj::Value& doc_;
      UserData& d_;
      DeckLoadReport& report_;

      struct Deferred {
        std::string pointer;
        size_t endpoint = 0;
        size_t source = 0;
      };
      std::vector<Deferred> tanks_;
      std::vector<Deferred> line_refs_;  // source: the line
      struct Scope {
        std::string pointer;
        AdsorbentID adsorbent = 0;
        ReactionID reaction = 0;
        std::vector<size_t> steps;
      };
      std::vector<Scope> scopes_;
      std::set<size_t> endpoint_ids_;
      std::set<size_t> step_ids_;
      std::set<size_t> layer_ids_;

      // ---- the document's sections -------------------------------------------------

      const rj::Value* Sec(const char* key, bool array = false) const {
        const rj::Value* v = Member(doc_, key);
        if (!v) return nullptr;
        if (array) ExpectArray(*v, std::string("/") + key);
        else ExpectObject(*v, std::string("/") + key);
        return v;
      }

      void CheckRoot() {
        ExpectObject(doc_, "");
        std::set<std::string> known = {"$schema", "format", "format_version"};
        for (const Section& s : Sections()) known.insert(s.key);
        for (auto it = doc_.MemberBegin(); it != doc_.MemberEnd(); ++it) {
          const std::string key(it->name.GetString(), it->name.GetStringLength());
          if (!known.count(key)) Fail(Join("", key), "unknown key \"" + key + "\"" + Suggest(key, known));
        }
        for (const Section& s : Sections())
          if (Member(doc_, s.key)) Sec(s.key, s.array);
      }

      // Refuses a key of `obj` that is not in `keys`.
      static void OnlyKeys(const rj::Value& obj, const std::set<std::string>& keys, const std::string& pointer) {
        for (auto it = obj.MemberBegin(); it != obj.MemberEnd(); ++it) {
          const std::string key(it->name.GetString(), it->name.GetStringLength());
          if (!keys.count(key))
            Fail(Join(pointer, key), "unknown key \"" + key + "\" (neither a parameter nor structure of this object)" +
                                         Suggest(key, keys));
        }
      }

      static std::string Suggest(const std::string& key, const std::set<std::string>& candidates) {
        std::string best;
        size_t best_d = 3;
        for (const auto& c : candidates) {
          const size_t dist = Distance(key, c);
          if (dist < best_d) {
            best_d = dist;
            best = c;
          }
        }
        return best.empty() ? std::string() : "; did you mean \"" + best + "\"?";
      }

      // ---- 1. structure --------------------------------------------------------------

      void Build() {
        ReadFluid();
        ReadVariables();
        ReadAdsorbents();
        ReadBed();
        ReadLayers();
        ReadInitial();
        ReadLines();
        ReadCycle();
        ReadConnections();
        ReadTanks();
        ReadLineRefs();
        ReadScopes();
        ReadKpi();
        ReadCost();
        ReadSensitivity();
        ReadDatasets();
      }

      bool IsComponent(const std::string& c) const {
        const auto& comps = d_.fluid.components_;
        return std::find(comps.begin(), comps.end(), c) != comps.end();
      }
      void CheckComponents(const std::vector<std::string>& keys, const std::string& pointer) const {
        for (const auto& k : keys)
          if (!IsComponent(k)) Fail(Join(pointer, k), "'" + k + "' is not a component of this deck (fluid.components)");
      }

      void ReadFluid() {
        const rj::Value* f = Sec("fluid");
        if (!f) return;
        // The phase first: user components need a liquid.
        if (const rj::Value* phase = Member(*f, "phase")) {
          if (!phase->IsString()) Fail("/fluid/phase", std::string("expected a string, found ") + TypeName(*phase));
          ParameterRegistry reg(d_);
          Guard("/fluid/phase", [&] { reg.Get("fluid.phase").SetText(phase->GetString()); });
        }
        const rj::Value* user = Member(*f, "user_component");
        if (user) ExpectObject(*user, "/fluid/user_component");
        const auto comps = StringList(*f, "components", "/fluid");
        for (size_t i = 0; i < comps.size(); ++i) {
          const std::string& c = comps[i];
          const std::string p = Join("/fluid/components", i);
          if (user && Member(*user, c.c_str())) {
            const std::string up = Join("/fluid/user_component", c);
            const rj::Value& u = ExpectObject(*Member(*user, c.c_str()), up);
            auto number = [&](const char* map, double fallback) {
              const rj::Value* m = Member(*f, map);
              const rj::Value* v = m ? Member(*m, c.c_str()) : nullptr;
              double x = 0.0;
              return v && v->IsString() && PlainNumber(v->GetString(), x) ? x : fallback;
            };
            double mm = 0.1;
            if (const rj::Value* m = Member(u, "molar_mass"); m && m->IsString()) PlainNumber(m->GetString(), mm);
            if (!(mm > 0.0)) mm = 0.1;  // set by the registry below
            double volume = number("solute_molar_volume", 0.0), diffusivity = number("solute_diffusivity", 0.0);
            if (!(volume > 0.0) && !(diffusivity > 0.0)) volume = 1e-4;  // set by the registry below
            Guard(p, [&] {
              build::DefineUserComponent(d_, c, mm, Text(u, "formula", up, false), volume, diffusivity);
            });
          } else {
            Guard(p, [&] { build::AddComponent(d_, c); });
          }
        }
        if (user)
          for (const auto& k : Keys(*f, "user_component", "/fluid"))
            if (std::find(comps.begin(), comps.end(), k) == comps.end())
              Fail(Join("/fluid/user_component", k), "'" + k + "' is not in fluid.components");
        // The component-keyed values that not every component has: exactly the
        // file's keys.
        auto keep = [&](const char* key, auto& map) {
          const auto keys = Keys(*f, key, "/fluid");
          CheckComponents(keys, Join("/fluid", key));
          KeepKeys(map, keys);
        };
        keep("adsorbed_heat_capacity", d_.fluid.adsorbed_heat_capacity_);
        keep("gas_heat_capacity", d_.fluid.gas_heat_capacity_);
        keep("solute_molar_volume", d_.fluid.solute_molar_volume_);
        keep("solute_diffusivity", d_.fluid.solute_diffusivity_);
        keep("component_abstol", d_.fluid.component_abstol_);
      }

      void ReadVariables() {
        const rj::Value* list = Sec("variables", true);
        if (!list) return;
        for (rj::SizeType i = 0; i < list->Size(); ++i) {
          const std::string p = Join("/variables", i);
          const rj::Value& v = ExpectObject((*list)[i], p);
          const std::string name = Text(v, "name", p);
          if (d_.variable_registry.Find(name)) Fail(Join(p, "name"), "a second variable named '" + name + "'");
          // A value that is not a plain number is the variable's formula.
          const std::string value = Text(v, "value", p, false);
          double x = 0.0;
          const std::string formula = value.empty() || PlainNumber(value, x) ? std::string() : value;
          Guard(p, [&] {
            build::AddVariable(d_, name, Text(v, "category", p, false, "dimensionless"), formula,
                               Text(v, "description", p, false));
          });
        }
      }

      void ReadAdsorbents() {
        const rj::Value* list = Sec("adsorbents", true);
        if (!list) return;
        for (rj::SizeType i = 0; i < list->Size(); ++i) ReadAdsorbent(ExpectObject((*list)[i], Join("/adsorbents", i)), Join("/adsorbents", i));
      }

      void ReadAdsorbent(const rj::Value& a, const std::string& p) {
        const AdsorbentID id = Id(a, "id", p);
        if (d_.adsorbent_directory.Contains(id)) Fail(Join(p, "id"), "a second adsorbent with id " + std::to_string(id));
        d_.adsorbent_directory.AddWithId(id, adsim::Adsorbent(Text(a, "name", p)));
        adsim::Adsorbent& ads = d_.adsorbent_directory.Get(id);
        AdsorptionSource& src = ads.adsorption_source_;

        // Isotherms: the components of one kind share one isotherm object.
        std::vector<std::pair<std::string, std::vector<std::string>>> kinds;  // kind -> components, file order
        const std::string ip = Join(p, "isotherm");
        for (const auto& c : Keys(a, "isotherm", p)) {
          if (!IsComponent(c)) Fail(Join(ip, c), "'" + c + "' is not a component of this deck (fluid.components)");
          const std::string kind = Text(ExpectObject(*At(a, "/isotherm/" + EscapePointerToken(c)), Join(ip, c)), "kind", Join(ip, c));
          auto it = std::find_if(kinds.begin(), kinds.end(), [&](const auto& k) { return k.first == kind; });
          if (it == kinds.end()) kinds.push_back({kind, {c}});
          else it->second.push_back(c);
        }
        for (const auto& [kind, comps] : kinds)
          Guard(Join(Join(ip, comps.front()), "kind"), [&] { build::SetIsotherm(d_, id, kind, comps); });

        // Rate models.
        const std::string kp = Join(p, "kinetics");
        for (const auto& c : Keys(a, "kinetics", p)) {
          const std::string cp = Join(kp, c);
          if (!IsComponent(c)) Fail(cp, "'" + c + "' is not a component of this deck (fluid.components)");
          const rj::Value& k = ExpectObject(*At(a, "/kinetics/" + EscapePointerToken(c)), cp);
          const rj::Value* coefficient = Member(k, "coefficient");
          const std::string coef = coefficient ? Text(ExpectObject(*coefficient, Join(cp, "coefficient")), "kind",
                                                      Join(cp, "coefficient"))
                                               : std::string("constant");
          Guard(cp, [&] { build::SetRateModel(d_, id, c, Text(k, "kind", cp), coef); });
          if (!coefficient) src.mass_transfer_models_.at(c)->mtc_model_.reset();
        }

        // The component-keyed values.
        {
          const auto heats = Keys(a, "heat_of_adsorption", p);
          CheckComponents(heats, Join(p, "heat_of_adsorption"));
          KeepKeys(src.heat_of_adsorption_, heats);
          const auto modes = Keys(a, "heat_of_adsorption_mode", p);
          CheckComponents(modes, Join(p, "heat_of_adsorption_mode"));
          KeepKeys(src.heat_of_adsorption_mode_, modes);
          const auto bases = Keys(a, "isotherm_pressure_basis", p);
          CheckComponents(bases, Join(p, "isotherm_pressure_basis"));
          KeepKeys(src.isotherm_pressure_basis_, bases);
        }
        for (const auto& c : Keys(a, "desorption", p)) {
          const std::string dp = Join(Join(p, "desorption"), c);
          if (!IsComponent(c)) Fail(dp, "'" + c + "' is not a component of this deck (fluid.components)");
          const auto names = Keys(*Member(a, "desorption"), c.c_str(), Join(p, "desorption"));
          Guard(dp, [&] { build::SetDesorptionParameters(d_, id, c, names); });
        }

        if (const rj::Value* rx = Member(a, "reactions")) ReadReactions(id, ExpectArray(*rx, Join(p, "reactions")), Join(p, "reactions"));
        {
          const auto refs = Keys(a, "reference_capacity", p);
          CheckComponents(refs, Join(p, "reference_capacity"));
          KeepKeys(ads.reaction_source_.reference_capacity_, refs);
        }
        if (const rj::Value* deg = Member(a, "degradation"))
          ReadDegradation(id, ExpectObject(*deg, Join(p, "degradation")), Join(p, "degradation"));
      }

      void ReadReactions(AdsorbentID ads_id, const rj::Value& list, const std::string& p) {
        ReactionSource& source = d_.adsorbent_directory.Get(ads_id).reaction_source_;
        // Created in id order, so the counter ends at the largest id; then put
        // in the file's order.
        std::vector<std::pair<size_t, rj::SizeType>> order;
        std::set<size_t> seen;
        for (rj::SizeType i = 0; i < list.Size(); ++i) {
          const std::string rp = Join(p, i);
          const size_t rid = Id(ExpectObject(list[i], rp), "id", rp);
          if (!seen.insert(rid).second) Fail(Join(rp, "id"), "a second reaction with id " + std::to_string(rid));
          order.emplace_back(rid, i);
        }
        std::sort(order.begin(), order.end());
        for (const auto& [rid, i] : order) {
          const std::string rp = Join(p, i);
          const rj::Value& r = list[i];
          std::map<std::string, double> nu;
          if (const rj::Value* rate = Member(r, "nu")) {
            ExpectObject(*rate, Join(rp, "nu"));
            for (auto it = rate->MemberBegin(); it != rate->MemberEnd(); ++it) {
              double x = 1.0;
              if (it->value.IsString()) PlainNumber(it->value.GetString(), x);
              nu[it->name.GetString()] = x == 0.0 ? 1.0 : x;  // exact zeros would be dropped; the registry sets it
            }
          }
          const rj::Value* rate = Member(r, "rate");
          const std::string kind = rate ? Text(ExpectObject(*rate, Join(rp, "rate")), "kind", Join(rp, "rate"))
                                        : std::string("power_law");
          while (source.NextId() + 1 < rid) source.Remove(source.Add("", {}));
          const ReactionID made = Guard(rp, [&] { return build::AddReaction(d_, ads_id, Text(r, "name", rp), nu, kind); });
          source.Find(made)->id_ = rid;
          const std::string mode = Text(r, "effectiveness_mode", rp, false, "constant");
          if (mode != "constant")
            Guard(Join(rp, "effectiveness_mode"),
                  [&] { build::SetEffectiveness(d_, ads_id, rid, mode, Text(r, "key_component", rp, false)); });
          else if (Member(r, "key_component"))
            source.Find(rid)->effectiveness_.key_component_ = Text(r, "key_component", rp);
          if (rate && kind == "lhhw") {
            if (const rj::Value* dens = Member(*rate, "denominator")) {
              const std::string dp = Join(Join(rp, "rate"), "denominator");
              ExpectArray(*dens, dp);
              auto* l = dynamic_cast<LhhwRate*>(source.Find(rid)->rate_.get());
              while (l && l->denominators_.size() < dens->Size()) build::AddDenominator(d_, ads_id, rid);
              for (rj::SizeType k = 0; k < dens->Size(); ++k) {
                const rj::Value* terms = Member((*dens)[k], "adsorption");
                if (!terms) continue;
                ExpectArray(*terms, Join(Join(dp, k), "adsorption"));
                while (l && l->denominators_[k].adsorption_.size() < terms->Size())
                  build::AddAdsorptionTerm(d_, ads_id, rid, k + 1);
              }
            }
          }
          const std::string scope = Text(r, "step_scope", rp, false, "all");
          if (scope == "listed") scopes_.push_back({Join(rp, "steps"), ads_id, rid, IdList(r, "steps", rp)});
          else if (scope != "all") Fail(Join(rp, "step_scope"), "unknown step scope '" + scope + "'; one of: all, listed");
        }
        while (source.NextId() < order.back().first) source.Remove(source.Add("", {}));
        // The file's order.
        std::vector<Reaction> sorted;
        for (rj::SizeType i = 0; i < list.Size(); ++i)
          for (auto& r : source.reactions_)
            if (r.id_ == IdOf(list[i]["id"], "")) sorted.push_back(std::move(r));
        source.reactions_ = std::move(sorted);
      }

      void ReadDegradation(AdsorbentID ads_id, const rj::Value& deg, const std::string& p) {
        adsim::Degradation& block = d_.adsorbent_directory.Get(ads_id).degradation_;
        if (const rj::Value* list = Member(deg, "mechanisms")) {
          const std::string mp = Join(p, "mechanisms");
          ExpectArray(*list, mp);
          std::set<size_t> seen;
          for (rj::SizeType i = 0; i < list->Size(); ++i) {
            const std::string ip = Join(mp, i);
            const rj::Value& m = ExpectObject((*list)[i], ip);
            const size_t mid = Id(m, "id", ip);
            if (!seen.insert(mid).second) Fail(Join(ip, "id"), "a second mechanism with id " + std::to_string(mid));
            const rj::Value* rate = Member(m, "rate");
            const std::string kind = rate ? Text(ExpectObject(*rate, Join(ip, "rate")), "kind", Join(ip, "rate"))
                                          : std::string("power_law");
            const size_t made = Guard(ip, [&] {
              return build::AddDegradationMechanism(d_, ads_id, Text(m, "name", ip), Text(m, "target", ip, false, "*"), kind);
            });
            // Ids are kept; a later mechanism's fresh id may equal a file id
            // given earlier, so the ids are set once all exist.
            (void)made;
            if (rate) {
              const auto orders = Keys(*rate, "order", Join(ip, "rate"));
              std::map<std::string, double> o;
              for (const auto& c : orders) o[c] = 1.0;
              const size_t at = block.mechanisms_.back().id_;
              Guard(Join(Join(ip, "rate"), "order"), [&] { build::SetDegradationOrders(d_, ads_id, at, o); });
              // An LHHW rate: its denominators and their adsorption terms, as
              // for a reaction.
              if (kind == "lhhw") {
                if (const rj::Value* dens = Member(*rate, "denominator")) {
                  const std::string dp = Join(Join(ip, "rate"), "denominator");
                  ExpectArray(*dens, dp);
                  auto* l = dynamic_cast<LhhwRate*>(block.mechanisms_.back().rate_.get());
                  std::string err;
                  size_t added = 0;
                  while (l && l->denominators_.size() < dens->Size())
                    if (!AddDegradationDenominator(d_, ads_id, at, added, err)) Fail(dp, err);
                  for (rj::SizeType k = 0; k < dens->Size(); ++k) {
                    const rj::Value* terms = Member((*dens)[k], "adsorption");
                    if (!terms) continue;
                    ExpectArray(*terms, Join(Join(dp, k), "adsorption"));
                    while (l && l->denominators_[k].adsorption_.size() < terms->Size())
                      if (!AddDegradationAdsorptionTerm(d_, ads_id, at, k + 1, added, err))
                        Fail(Join(Join(dp, k), "adsorption"), err);
                  }
                }
              }
            }
          }
          for (rj::SizeType i = 0; i < list->Size(); ++i) block.mechanisms_[i].id_ = Id((*list)[i], "id", Join(mp, i));
        }
        const auto targets = Keys(deg, "initial_activity", p);
        for (const auto& t : targets)
          Guard(Join(Join(p, "initial_activity"), t), [&] { build::SetInitialActivity(d_, ads_id, t, 1.0); });
        KeepKeys(block.initial_activity_, targets);
      }

      void ReadBed() {
        if (const rj::Value* bed = Sec("bed")) {
          if (const rj::Value* shape = Member(*bed, "shape"))
            Guard("/bed/shape/kind", [&] {
              build::SetBedShape(d_, Text(ExpectObject(*shape, "/bed/shape"), "kind", "/bed/shape"));
            });
        }
        if (const rj::Value* wall = Sec("wall")) {
          if (Member(*wall, "material"))
            Guard("/wall/material", [&] { build::SetWallMaterial(d_, Text(*wall, "material", "/wall")); });
          if (const rj::Value* b = Member(*wall, "boundary"))
            Guard("/wall/boundary/kind", [&] {
              build::SetWallBoundary(d_, Text(ExpectObject(*b, "/wall/boundary"), "kind", "/wall/boundary"));
            });
        }
      }

      void ReadLayers() {
        const rj::Value* list = Sec("layers", true);
        if (list) {
          // Created in id order, so the counter ends at the largest id; then
          // put in the file's (bottom-to-top) order.
          std::vector<std::pair<size_t, rj::SizeType>> order;
          for (rj::SizeType i = 0; i < list->Size(); ++i) {
            const std::string p = Join("/layers", i);
            const size_t lid = Id(ExpectObject((*list)[i], p), "id", p);
            if (!layer_ids_.insert(lid).second) Fail(Join(p, "id"), "a second layer with id " + std::to_string(lid));
            order.emplace_back(lid, i);
          }
          std::sort(order.begin(), order.end());
          for (const auto& [lid, i] : order) {
            const std::string p = Join("/layers", i);
            const rj::Value& l = (*list)[i];
            if (lid > 1) d_.bed.layers_.EnsureNextIdAtLeast(lid - 1);
            const size_t made = build::AddLayer(d_, Text(l, "name", p));
            if (made != lid) Fail(Join(p, "id"), "layer id " + std::to_string(lid) + " could not be kept");
            std::vector<std::pair<AdsorbentID, double>> composition;
            for (const auto& k : Keys(l, "mass_fraction", p)) {
              const std::string kp = Join(Join(p, "mass_fraction"), k);
              char* stop = nullptr;
              const unsigned long long a = std::strtoull(k.c_str(), &stop, 10);
              if (k.empty() || *stop != '\0' || a == 0) Fail(kp, "a mass fraction is keyed by an adsorbent id, not '" + k + "'");
              if (!d_.adsorbent_directory.Contains(a)) Fail(kp, "no adsorbent with id " + k);
              composition.emplace_back(static_cast<AdsorbentID>(a), 0.0);
            }
            build::SetLayerComposition(d_, lid, composition);
            Guard(Join(p, "kind"), [&] { build::SetLayerKind(d_, lid, Text(l, "kind", p, false, "packed")); });
            auto closure = [&](const char* key, auto set) {
              const rj::Value* c = Member(l, key);
              if (!c) return;
              const std::string cp = Join(p, key);
              const std::string kind = Text(ExpectObject(*c, cp), "kind", cp);
              Guard(Join(cp, "kind"), [&] { set(d_, lid, kind); });
            };
            closure("dispersion", build::SetDispersion);
            closure("heat_dispersion", build::SetHeatDispersion);
            closure("internal_heat_transfer", build::SetInternalHeatTransfer);
            closure("external_heat_transfer", build::SetExternalHeatTransfer);
          }
          std::vector<MixedAdsorbentLayer> sorted;
          for (rj::SizeType i = 0; i < list->Size(); ++i)
            for (auto& layer : d_.bed.layers_.layers_)
              if (layer.id_ == IdOf((*list)[i]["id"], "")) sorted.push_back(std::move(layer));
          d_.bed.layers_.layers_ = std::move(sorted);
        }
        // After the layers: a structured layer installs its own particle model.
        if (const rj::Value* bed = Sec("bed"))
          if (const rj::Value* h = Member(*bed, "particle_heat_transfer"))
            Guard("/bed/particle_heat_transfer/kind", [&] {
              build::SetParticleHeatTransfer(
                  d_, Text(ExpectObject(*h, "/bed/particle_heat_transfer"), "kind", "/bed/particle_heat_transfer"));
            });
      }

      void ReadInitial() {
        const rj::Value* ic = Sec("initial");
        if (!ic || !Member(*ic, "y")) return;
        const auto keys = Keys(*ic, "y", "/initial");
        CheckComponents(keys, "/initial/y");
        KeepKeys(d_.ic.mole_fraction, keys);
      }

      // ---- the cycle ---------------------------------------------------------------

      size_t TakeEndpointId(const rj::Value& e, const std::string& p) {
        const size_t id = Id(e, "id", p);
        if (!endpoint_ids_.insert(id).second) Fail(Join(p, "id"), "a second endpoint with id " + std::to_string(id));
        return id;
      }

      // Gives the endpoint just made (`made`) the file's id.
      void Renumber(size_t made, size_t id) {
        if (made == id) return;
        auto h = d_.cycle.FindEndpoint(made);
        if (h->stream) h->stream->endpoint_id_ = id;
        else h->pressure->endpoint_id_ = id;
      }

      // An endpoint's ramps, pump and buffer tank, its composition keys.
      void EndpointDetails(const rj::Value& e, const std::string& p, size_t id, ExpressionMap& y, bool pump_allowed) {
        const std::string temperature = ProfileKind(e, "temperature", p);
        if (!temperature.empty() && temperature != "constant")
          Guard(Join(p, "temperature"), [&] { build::SetTemperatureProfile(d_, id, temperature); });
        if (const rj::Value* pump = Member(e, "pump"); pump && pump_allowed) {
          const std::string pp = Join(p, "pump");
          ExpectObject(*pump, pp);
          const rj::Value* energy = Member(*pump, "energy");
          const rj::Value* efficiency = Member(*pump, "efficiency_model");
          const std::string energy_kind =
              energy ? Text(ExpectObject(*energy, Join(pp, "energy")), "kind", Join(pp, "energy")) : build::PumpEnergyKinds().front();
          const std::string efficiency_kind =
              efficiency ? Text(ExpectObject(*efficiency, Join(pp, "efficiency_model")), "kind", Join(pp, "efficiency_model"))
                         : build::PumpEfficiencyKinds().front();
          Guard(pp, [&] { build::SetPump(d_, id, Text(*pump, "kind", pp), energy_kind, efficiency_kind); });
        }
        if (const rj::Value* tank = Member(e, "buffer_tank")) {
          const std::string tp = Join(p, "buffer_tank");
          tanks_.push_back({Join(tp, "source_endpoint"), id, Id(ExpectObject(*tank, tp), "source_endpoint", tp)});
        }
        if (Member(e, "y")) {
          const auto keys = Keys(e, "y", p);
          CheckComponents(keys, Join(p, "y"));
          KeepKeys(y, keys);
        }
        if (Member(e, "line")) {
          line_refs_.push_back({p, id, Id(e, "line", p)});
          const rj::Value* t = Member(e, "temperature");
          for (const char* key : {"y", "temperature"})
            if (Member(e, key) && (std::string(key) == "y" || !t->IsObject()))
              Fail(Join(p, key), std::string("the endpoint has a \"line\", which gives its ") +
                                     (std::string(key) == "y" ? "composition" : "temperature") + "; remove one of the two");
        }
      }

      void ReadLines() {
        const rj::Value* cycle = Sec("cycle");
        const rj::Value* list = cycle ? Member(*cycle, "lines") : nullptr;
        if (!list) return;
        ExpectArray(*list, "/cycle/lines");
        std::set<size_t> ids;
        for (rj::SizeType i = 0; i < list->Size(); ++i) {
          const std::string p = Join("/cycle/lines", i);
          const rj::Value& l = ExpectObject((*list)[i], p);
          const size_t id = Id(l, "id", p);
          if (!ids.insert(id).second) Fail(Join(p, "id"), "a second line with id " + std::to_string(id));
          const std::string kind = Text(l, "kind", p), name = Text(l, "name", p);
          Index({"source", "sink"}, kind, "line", Join(p, "kind"));
          const size_t made = Guard(Join(p, "name"), [&] { return build::AddLine(d_, kind, name); });
          Line& line = *d_.cycle.FindLine(made);
          line.id_ = id;
          if (Member(l, "y")) {
            const auto keys = Keys(l, "y", p);
            CheckComponents(keys, Join(p, "y"));
            KeepKeys(line.mole_fraction_, keys);
          }
        }
      }

      // After the connections and buffer tanks, which a line excludes.
      void ReadLineRefs() {
        for (const auto& r : line_refs_) {
          const std::string p = Join(r.pointer, "line");
          if (!d_.cycle.FindLine(r.source)) Fail(p, "no line with id " + std::to_string(r.source));
          Guard(p, [&] { build::SetLine(d_, r.endpoint, r.source); });
        }
      }

      void ReadCycle() {
        const rj::Value* cycle = Sec("cycle");
        if (!cycle) return;
        const rj::Value* list = Member(*cycle, "steps");
        if (!list) return;
        ExpectArray(*list, "/cycle/steps");
        for (rj::SizeType i = 0; i < list->Size(); ++i) {
          const std::string p = Join("/cycle/steps", i);
          const rj::Value& s = ExpectObject((*list)[i], p);
          const size_t sid = Id(s, "id", p);
          if (!step_ids_.insert(sid).second) Fail(Join(p, "id"), "a second step with id " + std::to_string(sid));
          const size_t made = Guard(Join(p, "name"), [&] { return build::AddStep(d_, Text(s, "name", p)); });
          d_.cycle.FindStepById(made)->id_ = sid;
          ReadEnd(s, "bottom", sid, p);
          ReadEnd(s, "top", sid, p);
          Step& step = *d_.cycle.FindStepById(sid);
          if (const rj::Value* medium = Member(s, "medium")) {
            const std::string mp = Join(p, "medium");
            ExpectObject(*medium, mp);
            const std::string kind = ProfileKind(*medium, "temperature", mp);
            if (!kind.empty() && kind != "constant") {
              const auto type = static_cast<BoundaryValueType>(Index(build::ProfileKinds(), kind, "profile", Join(Join(mp, "temperature"), "kind")));
              const bool enabled = step.heating_medium_.enabled_;
              step.heating_medium_.enabled_ = true;  // the registry sets the switch below
              std::string err;
              if (!SetHeatingMediumProfileKind(d_, sid, type, err)) Fail(Join(mp, "temperature"), err);
              step.heating_medium_.enabled_ = enabled;
            }
          }
          for (const auto& k : Keys(s, "energy", p)) {
            const std::string kp = Join(Join(p, "energy"), k);
            char* stop = nullptr;
            const unsigned long long lid = std::strtoull(k.c_str(), &stop, 10);
            if (k.empty() || *stop != '\0' || !layer_ids_.count(lid))
              Fail(kp, "an energy source is keyed by a layer id; no layer with id " + k);
            build::SetEnergySource(d_, sid, lid, false);
          }
        }
      }

      void ReadEnd(const rj::Value& s, const char* where, size_t sid, const std::string& sp) {
        const rj::Value* end = Member(s, where);
        if (!end) return;  // closed
        const std::string p = Join(sp, where);
        ExpectObject(*end, p);
        const std::string kind = Text(*end, "kind", p);
        Index(KindTags(ModelFamily::Boundary), kind, "bed end", Join(p, "kind"));
        if (kind == "closed") return;
        const std::string direction = Text(*end, "direction", p);
        if (kind == "pressure") {
          const size_t id = TakeEndpointId(*end, p);
          const std::string profile = ProfileKind(*end, "pressure", p);
          const size_t made = Guard(p, [&] {
            return build::SetPressureBoundary(d_, sid, where, direction, profile.empty() ? "constant" : profile);
          });
          Renumber(made, id);
          auto* bc = d_.cycle.FindEndpoint(id)->pressure;
          bc->name_ = Text(*end, "name", p, false);
          EndpointDetails(*end, p, id, bc->mole_fraction_, true);
          return;
        }
        Guard(p, [&] { build::SetFlowBoundary(d_, sid, where, direction); });
        const rj::Value* list = Member(*end, "streams");
        if (!list) return;
        const std::string lp = Join(p, "streams");
        ExpectArray(*list, lp);
        for (rj::SizeType i = 0; i < list->Size(); ++i) {
          const std::string q = Join(lp, i);
          const rj::Value& st = ExpectObject((*list)[i], q);
          const std::string type = Text(st, "kind", q);
          Index(KindTags(ModelFamily::Stream), type, "stream", Join(q, "kind"));
          const size_t id = TakeEndpointId(st, q);
          const std::string name = Text(st, "name", q, false);
          size_t made = 0;
          bool pump_allowed = true;
          if (type == "flow") {
            const rj::Value* flow = Member(st, "flow");
            if (!flow) Fail(q, "\"flow\" is required for a flow stream");
            const std::string fp = Join(q, "flow");
            const std::string flow_kind = Text(ExpectObject(*flow, fp), "kind", fp);
            const std::string profile = ProfileKind(*flow, flow_kind.c_str(), fp);
            made = Guard(q, [&] {
              return build::AddStream(d_, sid, where, name, flow_kind, profile.empty() ? "constant" : profile);
            });
          } else if (type == "valve") {
            const std::string profile = ProfileKind(st, "pressure", q);
            made = Guard(q, [&] { return build::AddValveStream(d_, sid, where, name, profile.empty() ? "constant" : profile); });
            pump_allowed = false;
          } else {
            const rj::Value* power = Member(st, "power");
            const std::string power_kind =
                power ? Text(ExpectObject(*power, Join(q, "power")), "kind", Join(q, "power")) : std::string("constant");
            const rj::Value* pump = Member(st, "pump");
            auto sub = [&](const char* key, const std::vector<std::string>& kinds) {
              const rj::Value* v = pump ? Member(*pump, key) : nullptr;
              return v ? Text(ExpectObject(*v, Join(Join(q, "pump"), key)), "kind", Join(Join(q, "pump"), key)) : kinds.front();
            };
            const std::string energy = sub("energy", build::PumpEnergyKinds());
            const std::string efficiency = sub("efficiency_model", build::PumpEfficiencyKinds());
            made = Guard(q, [&] { return build::AddPumpStream(d_, sid, where, name, power_kind, energy, efficiency); });
            // A pump stream's pressure setpoint: written as the stream's `pressure` while it is on.
            const std::string setpoint = ProfileKind(st, "pressure", q);
            if (!setpoint.empty())
              Guard(Join(q, "pressure"), [&] { build::SetPumpSetpoint(d_, made, setpoint); });
          }
          Renumber(made, id);
          EndpointDetails(st, q, id, d_.cycle.FindEndpoint(id)->stream->mole_fraction, pump_allowed);
        }
      }

      void ReadConnections() {
        const rj::Value* cycle = Sec("cycle");
        const rj::Value* list = cycle ? Member(*cycle, "connections") : nullptr;
        if (!list) return;
        ExpectArray(*list, "/cycle/connections");
        for (rj::SizeType i = 0; i < list->Size(); ++i) {
          const std::string p = Join("/cycle/connections", i);
          const auto ids = IdList(ExpectObject((*list)[i], p), "endpoints", p);
          if (ids.size() != 2) Fail(Join(p, "endpoints"), "a connection names exactly two endpoints");
          for (size_t k = 0; k < 2; ++k)
            if (!endpoint_ids_.count(ids[k])) Fail(Join(Join(p, "endpoints"), k), "no endpoint with id " + std::to_string(ids[k]));
          Guard(Join(p, "endpoints"), [&] { build::Connect(d_, ids[0], ids[1]); });
        }
      }

      void ReadTanks() {
        for (const auto& t : tanks_) {
          if (!endpoint_ids_.count(t.source)) Fail(t.pointer, "no endpoint with id " + std::to_string(t.source));
          Guard(t.pointer, [&] { build::SetBufferTank(d_, t.endpoint, t.source); });
        }
      }

      void ReadScopes() {
        for (const auto& s : scopes_) {
          for (size_t k = 0; k < s.steps.size(); ++k)
            if (!step_ids_.count(s.steps[k])) Fail(Join(s.pointer, k), "no step with id " + std::to_string(s.steps[k]));
          Reaction* r = d_.adsorbent_directory.Get(s.adsorbent).reaction_source_.Find(s.reaction);
          r->step_scope_ = StepScope::Listed;
          r->steps_ = s.steps;
        }
      }

      void ReadKpi() {
        const rj::Value* kpi = Sec("kpi");
        if (!kpi || !Member(*kpi, "components")) return;
        const std::string cp = "/kpi/components";
        for (const auto& c : Keys(*kpi, "components", "/kpi")) {
          const std::string p = Join(cp, c);
          if (!IsComponent(c)) Fail(p, "'" + c + "' is not a component of this deck (fluid.components)");
          const rj::Value& k = ExpectObject(*At(*kpi, "/components/" + EscapePointerToken(c)), p);
          const auto feed = IdList(k, "feed", p), product = IdList(k, "product", p), recycle = IdList(k, "recycle", p);
          for (const auto* list : {&feed, &product, &recycle})
            for (size_t id : *list)
              if (!endpoint_ids_.count(id)) Fail(p, "no endpoint with id " + std::to_string(id));
          Guard(p, [&] { build::SetKPI(d_, c, feed, product, recycle); });
        }
      }

      void ReadCost() {
        const rj::Value* cost = Sec("cost");
        if (!cost) return;
        auto units = [&](const char* key, auto& bank) {
          const rj::Value* v = Member(*cost, key);
          if (v) ExpectArray(*v, Join("/cost", key));
          bank.units.resize(v ? v->Size() : 0);
        };
        units("compressor", d_.cost_estimator.compressors_);
        units("vacuum_pump", d_.cost_estimator.vacuum_pumps_);
      }

      void ReadSensitivity() {
        const rj::Value* s = Sec("sensitivity");
        if (!s) return;
        sensitivity::Study& study = d_.sensitivity_study;
        if (const rj::Value* inputs = Member(*s, "inputs")) {
          ExpectArray(*inputs, "/sensitivity/inputs");
          for (rj::SizeType i = 0; i < inputs->Size(); ++i) {
            const std::string p = Join("/sensitivity/inputs", i);
            const rj::Value& v = ExpectObject((*inputs)[i], p);
            sensitivity::Input in;
            in.path = Text(v, "path", p);
            in.distribution = Guard(Join(p, "distribution"), [&] {
              return sensitivity::DistributionFromName(Text(v, "distribution", p, false, "uniform"));
            });
            const double nan = std::numeric_limits<double>::quiet_NaN();
            in.lower = Number(v, "lower", p, nan);
            in.upper = Number(v, "upper", p, nan);
            in.mode = Number(v, "mode", p, nan);
            in.mean = Number(v, "mean", p, nan);
            in.sd = Number(v, "sd", p, nan);
            study.inputs.push_back(std::move(in));
          }
        }
        study.outputs = StringList(*s, "outputs", "/sensitivity");
        if (const rj::Value* settings = Member(*s, "settings")) {
          ExpectArray(*settings, "/sensitivity/settings");
          for (rj::SizeType i = 0; i < settings->Size(); ++i) {
            const std::string p = Join("/sensitivity/settings", i);
            const rj::Value& v = ExpectObject((*settings)[i], p);
            study.policy.settings.emplace_back(Text(v, "path", p), Text(v, "text", p));
          }
        }
      }

      void ReadDatasets() {
        const rj::Value* list = Sec("experimental_data", true);
        if (!list) return;
        std::set<std::string> names;
        for (rj::SizeType i = 0; i < list->Size(); ++i) {
          const std::string p = Join("/experimental_data", i);
          const rj::Value& v = ExpectObject((*list)[i], p);
          OnlyKeys(v, {"name", "x_label", "y_label", "observable", "x", "y"}, p);
          XYData xy;
          xy.name = Text(v, "name", p);
          if (!names.insert(xy.name).second) Fail(Join(p, "name"), "a second dataset named '" + xy.name + "'");
          xy.x_label = Text(v, "x_label", p, false);
          xy.y_label = Text(v, "y_label", p, false);
          xy.x = NumberList(v, "x", p);
          xy.y = NumberList(v, "y", p);
          if (xy.x.size() != xy.y.size()) Fail(Join(p, "y"), "x and y have different lengths");
          if (const rj::Value* o = Member(v, "observable")) {
            const std::string op = Join(p, "observable");
            ExpectObject(*o, op);
            OnlyKeys(*o, {"kind", "variable", "component", "location", "z", "cycle", "cycle_offset", "x_unit", "x_scale",
                          "y_unit", "weight", "uncertainty"}, op);
            ObservableBinding& b = xy.observable;
            b.kind = static_cast<ObservableKind>(
                Index(ObservableKindTags(), Text(*o, "kind", op, false, "none"), "observable", Join(op, "kind")));
            b.variable = Text(*o, "variable", op, false);
            b.component = Text(*o, "component", op, false);
            b.location = static_cast<ObservableLocation>(
                Index(ObservableLocationTags(), Text(*o, "location", op, false, "top"), "location", Join(op, "location")));
            b.z = Number(*o, "z", op, b.z);
            b.cycle = static_cast<int>(Number(*o, "cycle", op, b.cycle));
            b.cycle_offset = static_cast<int>(Number(*o, "cycle_offset", op, b.cycle_offset));
            b.x_unit = Text(*o, "x_unit", op, false, b.x_unit);
            b.x_scale = Number(*o, "x_scale", op, b.x_scale);
            b.y_unit = Text(*o, "y_unit", op, false);
            b.weight = Number(*o, "weight", op, b.weight);
            b.uncertainty = NumberList(*o, "uncertainty", op);
          }
          d_.exp_data_.GetAllData().push_back(std::move(xy));
        }
      }

      // ---- 2. values -------------------------------------------------------------------

      // The registry value of a choice, a count or a switch.
      static double Decode(const rj::Value& v, const Parameter& p, const std::string& pointer) {
        const ParameterInfo& info = p.Info();
        if (info.kind == ParameterKind::Boolean) {
          if (!v.IsBool()) Fail(pointer, std::string("expected true or false, found ") + TypeName(v));
          return v.GetBool() ? 1.0 : 0.0;
        }
        if (info.choices.empty()) {
          if (!v.IsInt64()) Fail(pointer, std::string("expected an integer, found ") + TypeName(v));
          return static_cast<double>(v.GetInt64());
        }
        if (!v.IsString()) Fail(pointer, std::string("expected one of the names of ") + info.path + ", found " + TypeName(v));
        const std::string name(v.GetString(), v.GetStringLength());
        for (size_t i = 0; i < info.choices.size(); ++i)
          if (info.choices[i] == name) return static_cast<double>(i);
        for (const auto& [alias, value] : info.choice_aliases)
          if (alias == name) return static_cast<double>(value);
        std::string valid;
        for (const auto& c : info.choices) valid += (valid.empty() ? "" : ", ") + c;
        Fail(pointer, "unknown choice '" + name + "' for " + info.path + "; one of: " + valid);
      }

      static bool Switch(const Parameter& p) {
        const ParameterKind k = p.Info().kind;
        return k == ParameterKind::Integer || k == ParameterKind::Boolean;
      }

      // The writer's layout of the deck as built so far, without the measured
      // data (no registry entry is in a dataset, and its numbers are most of
      // the text of a large deck). Unset (NaN) entries get their place too: a
      // file can set a value that the deck built so far leaves unset (the
      // price of an adsorbent).
      DeckFileV2 Layout() {
        std::vector<XYData> data;
        std::swap(data, d_.exp_data_.GetAllData());
        try {
          DeckFileV2 layout = deck_v2::Write(d_, nullptr, /*place_unset=*/true);
          std::swap(data, d_.exp_data_.GetAllData());
          return layout;
        } catch (...) {
          std::swap(data, d_.exp_data_.GetAllData());
          throw;
        }
      }

      // The choices and switches first: they decide which other entries exist.
      // Repeated until a pass changes nothing (a switch can list another).
      void Settle() {
        for (int pass = 0; pass < 32; ++pass) {
          const DeckFileV2 layout = Layout();
          ParameterRegistry reg(d_);
          bool changed = false;
          for (const auto& pl : layout.placements) {
            if (pl.formula) continue;
            Parameter* p = reg.Find(pl.path);
            if (!p || !Switch(*p)) continue;
            const rj::Value* v = At(doc_, pl.pointer);
            if (!v) continue;
            const double want = Decode(*v, *p, pl.pointer);
            if (p->GetValue() == want) continue;
            Guard(pl.pointer, [&] { p->SetValue(want); });
            if (p->GetValue() != want)
              Fail(pl.pointer, "the deck does not accept this value of " + pl.path + " here");
            reg.Refresh();  // the switch may have replaced the objects other entries point into
            changed = true;
          }
          if (!changed) return;
        }
        Fail("", "the choices of this deck do not settle (each pass changes another)");
      }

      void SetValues() {
        const DeckFileV2 layout = Layout();
        ParameterRegistry reg(d_);
        for (const auto& pl : layout.placements) {
          if (pl.formula) continue;
          const rj::Value* v = At(doc_, pl.pointer);
          if (!v) continue;  // left out: the default
          Parameter& p = reg.Get(pl.path);
          if (Switch(p)) continue;  // settled
          if (!v->IsString()) Fail(pl.pointer, std::string("expected a text value, found ") + TypeName(*v));
          const std::string text(v->GetString(), v->GetStringLength());
          Guard(pl.pointer, [&] { p.SetText(text); });
        }
      }

      // ---- 3. every key is known -----------------------------------------------------------

      // The measured data are checked where they are read (ReadDatasets).
      DeckFileV2 CheckKeys() {
        DeckFileV2 layout = Layout();
        std::unordered_set<std::string> leaves, containers;
        auto add = [&](const std::string& pointer) {
          leaves.insert(pointer);
          for (size_t at = pointer.rfind('/'); at != std::string::npos && at > 0; at = pointer.rfind('/', at - 1))
            containers.insert(pointer.substr(0, at));
        };
        for (const auto& pl : layout.placements) add(pl.pointer);
        for (const auto& s : layout.structure) add(s);
        // Every object and array the writer writes, empty ones too (an
        // adsorbent without isotherms still has "isotherm": {}).
        {
          rj::Document written;
          written.Parse(layout.text.c_str(), layout.text.size());
          std::function<void(const rj::Value&, const std::string&)> objects = [&](const rj::Value& v, const std::string& p) {
            if (v.IsObject()) {
              containers.insert(p);
              for (auto it = v.MemberBegin(); it != v.MemberEnd(); ++it)
                objects(it->value, Join(p, std::string(it->name.GetString(), it->name.GetStringLength())));
            } else if (v.IsArray() && !leaves.count(p)) {
              containers.insert(p);
              for (rj::SizeType i = 0; i < v.Size(); ++i) objects(v[i], Join(p, i));
            }
          };
          objects(written, "");
        }
        // The keys a writer would write under `parent`, for a suggestion.
        auto siblings = [&](const std::string& parent) {
          std::set<std::string> out;
          for (const auto* set : {&leaves, &containers})
            for (const auto& q : *set)
              if (q.size() > parent.size() + 1 && q.compare(0, parent.size() + 1, parent + "/") == 0) {
                const std::string rest = q.substr(parent.size() + 1);
                out.insert(rest.substr(0, rest.find('/')));
              }
          return out;
        };
        std::function<void(const rj::Value&, const std::string&)> walk = [&](const rj::Value& v, const std::string& p) {
          if (leaves.count(p) || p == "/experimental_data") return;
          if (!p.empty() && !containers.count(p)) {
            const std::string parent = p.substr(0, p.rfind('/'));
            const std::string key = p.substr(p.rfind('/') + 1);
            const bool position = !key.empty() && std::all_of(key.begin(), key.end(), [](unsigned char c) { return std::isdigit(c) != 0; });
            if (position && At(doc_, parent) && At(doc_, parent)->IsArray())
              Fail(p, "this item has no place in the deck (the list has more items than the deck's structure)");
            Fail(p, "unknown key \"" + key + "\" (neither a parameter nor structure of this object)" +
                        Suggest(key, siblings(parent)));
          }
          if (v.IsObject()) {
            for (auto it = v.MemberBegin(); it != v.MemberEnd(); ++it)
              walk(it->value, Join(p, std::string(it->name.GetString(), it->name.GetStringLength())));
          } else if (v.IsArray()) {
            for (rj::SizeType i = 0; i < v.Size(); ++i) walk(v[i], Join(p, i));
          } else if (!p.empty()) {
            Fail(p, std::string("expected an object here, found ") + TypeName(v));
          }
        };
        walk(doc_, "");
        return layout;
      }

      // ---- 4. expressions ----------------------------------------------------------------------

      void Evaluate(const DeckFileV2& layout) {
        std::string err;
        if (!d_.EvaluateAllExpressions(err)) Fail("/variables", "the user variables do not evaluate: " + err);
        ParameterRegistry reg(d_);
        for (const auto& pl : layout.placements) {
          const Parameter* p = reg.Find(pl.path);
          const ExpressionParam* e = p ? p->ExpressionPointer() : nullptr;
          if (!e || e->LastError().empty() || e->UsesStateVariables()) continue;
          Fail(pl.pointer, "'" + e->GetExpr() + "' does not evaluate: " + e->LastError());
        }
      }
    };

  }  // namespace

}  // namespace adsim::deck_v2

namespace adsim {

  void ReadDeckFileV2(UserData& data, const CEREAL_RAPIDJSON_NAMESPACE::Value& document, DeckLoadReport& report) {
    UserData loaded;
    deck_v2::Reader(document, loaded, report).Run();
    deck_v2::FinishLoad(loaded, report);
    loaded.load_generation_ = data.load_generation_ + 1;
    data = std::move(loaded);
  }

}  // namespace adsim
