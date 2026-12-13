/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Deck file format version 2 (in preparation): the writer and its layout.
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

#include <string>
#include <vector>

namespace adsim {

  class UserData;

  inline constexpr int kDeckFormatVersion2 = 2;
  inline constexpr const char* kDeckFormatName = "skarstrom-deck";
  inline constexpr const char* kDeckFormatV2SchemaUrl = "https://samaffleck.github.io/skarstrom/schema/deck-v2.json";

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

}  // namespace adsim
