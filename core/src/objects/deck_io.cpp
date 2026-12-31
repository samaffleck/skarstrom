/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/deck_io.h"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <cereal/archives/json.hpp>
#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/error/en.h>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/objects/component_migration.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/fluid.h"
#include "adsim/parameters/parameter_registry.h"
#include "deck_format_v2_internal.h"

namespace adsim {

namespace {

namespace rj = CEREAL_RAPIDJSON_NAMESPACE;

[[noreturn]] void NotADeck(const std::string& why) { throw DeckLoadError("", "not a Skarstrom deck: " + why); }

// Version 1: the cereal archive under `root`, then the fix-ups of every load
// (deck_v2::FinishLoad).
void LoadV1(UserData& data, const std::string& input, const char* root, DeckLoadReport& report) {
  std::string json = input;
  // Which renamed components the text names, for the report.
  std::vector<std::string> renamed;
  for (const auto& [old_name, new_name] : Components::renamedComponents)
    if (json.find("\"" + old_name + "\"") != std::string::npos) renamed.push_back(old_name + " -> " + new_name);
  if (MigrateRenamedComponents(json) && !renamed.empty()) {
    std::string list;
    for (const auto& r : renamed) list += (list.empty() ? "" : ", ") + r;
    report.notes.push_back("Renamed components of an earlier engine: " + list + ".");
  }
  const bool string_root = std::string(root) == "simulation";
  UserData loaded;
  LoadUserDataTransactional(loaded, [&](UserData& fresh) {
    std::istringstream iss(json);
    cereal::JSONInputArchive ar(iss);
    if (string_root) ar(cereal::make_nvp("simulation", fresh));
    else ar(fresh);
  });
  // Coefficients whose K = 1 or fixed K the archive's loader made the slope.
  std::vector<std::string> replaced;
  for (auto& [id, ads] : loaded.adsorbent_directory.GetAll())
    for (auto& [component, model] : ads.adsorption_source_.mass_transfer_models_) {
      if (!model) continue;
      auto check = [&](IMassTransferCoefficientModel* m, const char* site) {
        auto* g = dynamic_cast<MassTransferCoefficientSeriesResistance*>(m);
        if (!g || !g->capacity_replaced_) return;
        g->capacity_replaced_ = false;
        replaced.push_back(ads.name_ + " " + component + site);
      };
      check(model->mtc_model_.get(), "");
      check(model->SlowCoefficientModel(), " (slow site)");
    }
  std::sort(replaced.begin(), replaced.end());
  if (!replaced.empty()) report.warnings.push_back(deck_v2::CapacityReplacedWarning(replaced));
  deck_v2::FinishLoad(loaded, report);
  loaded.load_generation_ = data.load_generation_ + 1;
  data = std::move(loaded);
}

// The whole text is one number.
bool IsPlainNumber(const std::string& text) {
  const char* begin = text.c_str();
  char* end = nullptr;
  std::strtod(begin, &end);
  if (end == begin) return false;
  while (*end == ' ' || *end == '\t') ++end;
  return *end == '\0';
}

// Every connected endpoint has one partner, and at least one of the two is a
// stream (what EnsureIds keeps; it disconnects any other).
bool ConnectionsArePairs(UserData& data) {
  struct Ends { int count = 0; bool stream = false; };
  std::map<size_t, Ends> pairs;
  for (const auto& h : data.cycle.Endpoints()) {
    const Connection& c = h.stream ? h.stream->connection_ : h.pressure->connection_;
    if (!c.IsConnected()) continue;
    Ends& e = pairs[c.GetID()];
    ++e.count;
    e.stream = e.stream || h.stream;
  }
  return std::all_of(pairs.begin(), pairs.end(), [](const auto& p) { return p.second.count == 2 && p.second.stream; });
}

std::string Joined(const std::vector<std::string>& items) {
  std::string out;
  for (const auto& i : items) out += (out.empty() ? "" : ", ") + i;
  return out;
}

}  // namespace

void deck_v2::FinishLoad(UserData& data, DeckLoadReport& report) {
  if (ConnectionsArePairs(data)) EnsureIds(data);
  data.kpi_config.ResolveIds(data.cycle.step_list_);
  for (auto& var : data.variable_registry.GetAll()) {
    if (!IsPlainNumber(var.value_expr)) continue;
    var.value = std::strtod(var.value_expr.c_str(), nullptr);
    var.value_expr.clear();
  }

  std::set<std::string> paths;
  {
    ParameterRegistry before(data);
    for (const auto& p : before.All()) paths.insert(p.Path());
  }
  ApplyDeckFixUps(data);
  data.EvaluateAllExpressions();
  std::vector<std::string> added;
  ParameterRegistry after(data);
  for (const auto& p : after.All())
    if (!paths.erase(p.Path())) added.push_back(p.Path() + " = " + p.GetText());
  if (!added.empty())
    report.notes.push_back("Added the values a run needs that the file leaves out (ApplyDeckFixUps): " + Joined(added) + ".");
  if (!paths.empty())
    report.notes.push_back("Removed the entries of components the fluid does not hold (ApplyDeckFixUps): " +
                           Joined(std::vector<std::string>(paths.begin(), paths.end())) + ".");
}

std::string deck_v2::CapacityReplacedWarning(const std::vector<std::string>& coefficients) {
  return "Warning: this deck is from an earlier version, in which the capacity factor K of " + Joined(coefficients) +
         " was 1 or a fixed value. This version does not have these options: K is now eps_p + rho_p dq*/dc (the "
         "slope), and the results are different.";
}

void LoadDeck(UserData& data, const std::string& text, DeckLoadReport* report) {
  DeckLoadReport local;
  DeckLoadReport& r = report ? *report : local;
  r = DeckLoadReport{};
  if (text.find_first_not_of(" \t\r\n") == std::string::npos) NotADeck("the text is empty");

  rj::Document doc;
  doc.Parse<rj::kParseFullPrecisionFlag | rj::kParseNanAndInfFlag>(text.c_str(), text.size());
  if (doc.HasParseError())
    NotADeck(std::string("the text is not JSON (") + rj::GetParseError_En(doc.GetParseError()) + " at offset " +
             std::to_string(doc.GetErrorOffset()) + ")");
  if (!doc.IsObject()) NotADeck("the document is not a JSON object");

  if (const auto f = doc.FindMember("format"); f != doc.MemberEnd()) {
    if (!f->value.IsString() || std::string(f->value.GetString()) != kDeckFormatName)
      throw DeckLoadError("/format", std::string("not a Skarstrom deck: \"format\" is not \"") + kDeckFormatName + "\"");
    const auto v = doc.FindMember("format_version");
    if (v == doc.MemberEnd() || !v->value.IsInt())
      throw DeckLoadError("/format_version", "deck file /format_version: an integer format version is required");
    const int version = v->value.GetInt();
    if (version > kDeckFormatVersion)
      throw DeckLoadError("/format_version", "this deck was saved by a newer Skarstrom (format " +
                                                 std::to_string(version) + "); this engine reads formats up to " +
                                                 std::to_string(kDeckFormatVersion));
    if (version < kDeckFormatVersion2)
      throw DeckLoadError("/format_version", "deck file /format_version: format " + std::to_string(version) +
                                                 " has no \"format\" key; version 1 decks are cereal archives");
    r.source_format_version = version;
    // The migration chain: format n -> n + 1 until the current one.
    const auto& chain = DeckMigrations();
    for (int n = version; n < kDeckFormatVersion; ++n) {
      chain.at(static_cast<size_t>(n - kDeckFormatVersion2))(doc, r);
      doc["format_version"].SetInt(n + 1);
    }
    ReadDeckFileV2(data, doc, r);
    data.load_warnings_ = r.warnings;
    return;
  }

  // Version 1: a root object with exactly one key, "value0" or "simulation".
  if (doc.MemberCount() == 1) {
    const std::string root = doc.MemberBegin()->name.GetString();
    if (root == "value0" || root == "simulation") {
      r.source_format_version = 1;
      LoadV1(data, text, root == "value0" ? "value0" : "simulation", r);
      data.load_warnings_ = r.warnings;
      return;
    }
  }
  NotADeck("the document has neither a \"format\" key (version 2) nor a single \"value0\" or \"simulation\" root "
           "(version 1)");
}

void LoadDeckFlexible(UserData& data, const std::string& input) { LoadDeck(data, input); }

}  // namespace adsim
