/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/deck_io.h"

#include <sstream>
#include <stdexcept>

#include <cereal/archives/json.hpp>
#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/error/en.h>

#include "adsim/objects/component_migration.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/fluid.h"

namespace adsim {

namespace {

namespace rj = CEREAL_RAPIDJSON_NAMESPACE;

[[noreturn]] void NotADeck(const std::string& why) { throw DeckLoadError("", "not a Skarstrom deck: " + why); }

// Version 1: the cereal archive under `root`, read as before.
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
  LoadUserDataTransactional(data, [&](UserData& loaded) {
    std::istringstream iss(json);
    cereal::JSONInputArchive ar(iss);
    if (string_root) ar(cereal::make_nvp("simulation", loaded));
    else ar(loaded);
  });
}

}  // namespace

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
    return;
  }

  // Version 1: a root object with exactly one key, "value0" or "simulation".
  if (doc.MemberCount() == 1) {
    const std::string root = doc.MemberBegin()->name.GetString();
    if (root == "value0" || root == "simulation") {
      r.source_format_version = 1;
      LoadV1(data, text, root == "value0" ? "value0" : "simulation", r);
      return;
    }
  }
  NotADeck("the document has neither a \"format\" key (version 2) nor a single \"value0\" or \"simulation\" root "
           "(version 1)");
}

void LoadDeckFlexible(UserData& data, const std::string& input) { LoadDeck(data, input); }

}  // namespace adsim
