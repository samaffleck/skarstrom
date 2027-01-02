/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Deck file format version 2: the writer, its layout, the reader and the
// migration chain.
//
// A version 2 deck is a plain JSON document keyed on the parameter registry
// (parameters/parameter_registry.h) instead of the C++ members cereal writes
// (format version 1, the default save; objects/deck_io.h):
//
//   * The root has "format": "skarstrom-deck" and "format_version": 2.
//   * Every registry entry is written once, at a place fixed by its path: the
//     registry family picks the section ("layer[1]." -> the element of
//     "layers" whose "id" is 1, "settings." -> "settings", ...) and the rest
//     of the path picks the key inside it ("pump.efficiency" -> "pump" then
//     "efficiency", "y[Nitrogen]" -> "y" then "Nitrogen"). A bracket key is a
//     JSON object key, except the 1-based positions of a few lists (cost
//     units, LHHW denominators and their adsorption terms), which are arrays.
//   * A model object is {"kind": "<tag>", <parameter>: <value>, ...}. The tag
//     is the builder's kind name (objects/model_kinds.h, deck_builder.h) and
//     the parameter keys are the registry leaf names. A profiled value
//     (a pressure, temperature or flow) is its text when it is constant and
//     {"kind": "<profile>", <parameter>: ...} when it is a ramp.
//   * Values are text: an expression exactly as written (a formula of user
//     variables, a quantity with a [unit]), or a plain number in the shortest
//     form that gives the same double. Counts are JSON integers, choices their
//     names, switches true / false. Unset values (NaN cost and emission
//     entries) are not written.
//   * Only the values the registry lists are written (the active values of
//     each variant); no display units, run results, caches, save counter or id
//     counters. Measured data are inline number arrays.
//
// DeckFileSchema() (deck_io.h) is the format's JSON Schema, and
// docs/deck-file-format.md describes the layout.
//
// Reading (ReadDeckFileV2, through LoadDeck in deck_io.h) is the writer run
// backwards: the structure is built with the deck builder from the ids, names,
// kinds and keys of the document; the writer's layout of that structure then
// gives the JSON pointer of every registry entry, and each value is set from
// its pointer. A key that is neither a registry entry nor structure is an
// error, so a misspelt key never drops a value silently.

#include <string>
#include <vector>

#include <cereal/external/rapidjson/document.h>

namespace adsim {

  class UserData;
  struct DeckLoadReport;

  inline constexpr int kDeckFormatVersion2 = 2;
  inline constexpr const char* kDeckFormatName = "skarstrom-deck";
  // The schema of the current format (kDeckFormatVersion), named in `$schema`.
  inline constexpr const char* kDeckFormatSchemaUrl = "https://samaffleck.github.io/skarstrom/schema/deck-v8.json";

  // Where one registry entry is written in a version 2 document.
  struct DeckFilePlacement {
    std::string path;     // registry path
    std::string pointer;  // JSON pointer (RFC 6901) of its value in the document
    // The value at `pointer` is a user variable's formula, which the registry
    // entry (the variable's number) is computed from; it is not set back
    // through the registry.
    bool formula = false;
  };

  struct DeckFileV2 {
    std::string text;                           // the document
    std::vector<DeckFilePlacement> placements;  // registry order
    std::vector<std::string> unset;             // registry paths not written: unset (NaN) values
    // Registry paths not written although they have a value: the core inputs of
    // a layer whose pellets have no core (core_radius_ratio the number 0).
    std::vector<std::string> omitted;
    // JSON pointers of the structural values: ids, names, kinds, components,
    // endpoint references, connections, data series and the other values the
    // registry does not list.
    std::vector<std::string> structure;
  };

  // The deck as a version 2 document, with the place of every registry entry.
  // Missing step and endpoint ids are assigned and buffer-tank sources are
  // resolved first, as the registry does; the deck is otherwise not modified.
  // Throws std::logic_error when a registry entry has no place in the layout
  // (a registry family the format does not know yet).
  DeckFileV2 WriteDeckFileV2(UserData& data);

  // ---- reading ---------------------------------------------------------------------

  // Reads a parsed document of the current format (format_version ==
  // kDeckFormatVersion; older versions go through DeckMigrations first, as
  // LoadDeck does) into `data`, which is replaced only on success. The
  // steps:
  //   1. the structure, with the deck builder: components, user variables,
  //      adsorbents (isotherms, rate models, reactions, degradation), the bed
  //      and wall, layers, steps with their ends and streams (endpoint ids,
  //      kinds, profiles, pumps), connections, buffer tanks, KPI endpoints,
  //      cost units, the sensitivity study and the datasets. Ids are kept.
  //   2. the choices and switches (which can change what the registry lists),
  //      repeated until the layout no longer changes; then every other value,
  //      each through ParameterRegistry::SetText at its registry path.
  //   3. every key of the document must be a registry entry or structure.
  //   4. the expressions are evaluated: one that fails is an error naming its
  //      place and text.
  //   5. the id counters are the largest ids; ApplyDeckFixUps is applied (its
  //      changes are listed in the report's notes).
  // A value the document leaves out keeps the builder's default. Throws
  // DeckLoadError (deck_io.h) with the JSON pointer of the value at fault.
  void ReadDeckFileV2(UserData& data, const CEREAL_RAPIDJSON_NAMESPACE::Value& document, DeckLoadReport& report);

  // ---- migrations ------------------------------------------------------------------

  // Upgrades a parsed document of format `n` to format `n + 1` in place, and
  // says in `report.notes` what changed that a user can see.
  using DeckMigration = void (*)(CEREAL_RAPIDJSON_NAMESPACE::Document& document, DeckLoadReport& report);
  // DeckMigrations()[i] upgrades format i + 2 to i + 3, so the current format
  // is 2 + DeckMigrations().size() (kDeckFormatVersion):
  //   2 -> 3: a left-out settings.advection_scheme becomes "weno", the default
  //           of format 2 (format 3 defaults to "weno_scaled");
  //   3 -> 4: none; format 4 adds optional keys only (cycle.lines, an
  //           endpoint's "line", the "name" of a pressure end);
  //   4 -> 5: none; format 5 adds an optional key only (the "heater" of an
  //           inlet's "buffer_tank", off when it is left out);
  //   5 -> 6: a capacity-factor mode "none" or "fixed", and a left-out one of
  //           a gas-side term, becomes "slope", with a warning (the results
  //           change);
  //   6 -> 7: none; format 7 adds a bed shape kind only ("tapered");
  //   7 -> 8: none; format 8 adds a bed shape kind only ("radial_annulus").
  // Every change of the schema increases the version and adds a
  // migration, an additive one too (that migration does nothing), so a reader
  // can refuse every version above its own.
  const std::vector<DeckMigration>& DeckMigrations();

}  // namespace adsim
