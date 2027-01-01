/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Deck I/O from JSON text: every supported deck format through one entry
// point (LoadDeck).
//
// Formats:
//   * version 2 ("format": "skarstrom-deck", "format_version": 2): a plain
//     JSON document keyed on the parameter registry (objects/deck_format_v2.h,
//     docs/deck-file-format.md). A file of an older version 2+ format is
//     brought to the current one by the migration chain (DeckMigrations) first.
//   * version 1: the cereal archive of adsim::UserData, with either root name
//     ("simulation" or cereal's default "value0"). Earlier engines wrote it;
//     this engine reads it (import only) and writes no version 1 deck.
// A front end can hand over whatever bytes the user opened without parsing
// them. Every save (SaveDeck, SaveToJson, SaveToString, Simulation::Save,
// Simulation::ToJson, Simulation::SaveText) writes version 2.

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "adsim/objects/user_data.h"

namespace adsim {

// A save does not modify the deck (it only assigns missing step and endpoint
// ids, as the registry does), and two saves of one deck give the same bytes.
// There is no save counter. A load of a version 2 file followed by a save
// gives the file back byte for byte when the file is in the engine's own
// layout (what a save writes).

// The deck file format version this engine reads (and SaveDeck writes). A
// file of a higher version is refused; a lower version 2+ file is migrated.
// Version 3 has the layout of version 2; only the default of a left-out
// settings.advection_scheme differs (deck_format_v2.h, DeckMigrations).
// Version 4 adds the lines (cycle.lines, an endpoint's "line") and the name of
// a pressure boundary; a version 3 file is a version 4 file without them.
// Version 5 adds the heater of a buffer-tank inlet (buffer_tank.heater); a
// version 4 file is a version 5 file with every heater off.
// Version 6 has no capacity-factor modes "none" (K = 1) and "fixed": a version 5
// file with one of them loads with "slope" and a report warning.
// Version 7 adds the bed shape "tapered"; the layout of every other deck is
// that of version 6. Version 8 adds the bed shape "radial_annulus" in the same way.
inline constexpr int kDeckFormatVersion = 8;

// What a load read and what it changed.
struct DeckLoadReport {
  // 1 for a cereal archive (version 1), else the file's format_version
  // (before any migration).
  int source_format_version = 0;
  // Changes a user can see, one sentence each: a migration step, a renamed
  // component, a value the load added or removed (ApplyDeckFixUps). Empty when
  // the deck is exactly what the file says.
  std::vector<std::string> notes;
  // Changes that change the results of the deck, one sentence each. LoadDeck
  // keeps them in UserData::load_warnings_, and each run logs them at its start.
  std::vector<std::string> warnings;
};

// A deck file that cannot be read. `Pointer()` is the JSON pointer (RFC 6901)
// of the value at fault ("/layers/0/length"; "" for the whole document); the
// message names it too.
class DeckLoadError : public std::invalid_argument {
public:
  DeckLoadError(std::string pointer, const std::string& message)
      : std::invalid_argument(message), pointer_(std::move(pointer)) {}
  const std::string& Pointer() const { return pointer_; }

private:
  std::string pointer_;
};

// Load any supported deck text into `data`:
//   * version 2 (or an older 2+ version, migrated): built with the deck
//     builder and every value set through the parameter registry
//     (deck_format_v2.h, ReadDeckFileV2);
//   * version 1: the cereal archive (component renames, the legacy KPI
//     upgrade).
// Both end with the same fix-ups, so a version 1 import and a load of its
// version 2 save give the same deck, and that save reads back to its own
// bytes: missing object ids assigned and connection pairs numbered in order,
// KPI endpoint ids resolved, a user variable whose formula is a plain number
// turned into that value, ApplyDeckFixUps, and the expressions evaluated.
// Strong guarantee: on any error `data` is unchanged. On success the deck is
// replaced as a whole (options that are not saved, such as model_options_,
// start at their defaults, as for LoadFromString) and load_generation_ is
// advanced. `report` (optional) says which format was read and what the load
// changed.
//
// Errors (std::invalid_argument; DeckLoadError for a version 2 document):
//   * empty text, or text that is not a deck: "not a Skarstrom deck: ...";
//   * a newer format: "this deck was saved by a newer Skarstrom (format N);
//     this engine reads formats up to M";
//   * a version 2 document that does not read: "deck file <pointer>: ...",
//     e.g. an unknown key, an unknown kind, a reference to an id that does not
//     exist, a value of the wrong type, an expression that does not evaluate;
//   * a version 1 archive that cereal cannot read: cereal's exception.
void LoadDeck(UserData& data, const std::string& text, DeckLoadReport* report = nullptr);

// LoadDeck without a report (the former entry point; it now reads version 2
// too, and, like LoadDeck, replaces `data` only on success).
void LoadDeckFlexible(UserData& data, const std::string& json);

// ---- saving ---------------------------------------------------------------------
//
// Every save writes version 2: a plain JSON document keyed on the parameter
// registry, every value as the user wrote it, at a place fixed by its
// registry path. Its layout is described in objects/deck_format_v2.h and
// docs/deck-file-format.md. LoadDeck reads it. The file holds the input of the
// deck only: no run results (endpoint cycle summaries), no save counter.

// The deck as a version 2 document (two-space indent, a final newline). Two
// saves of the same deck give the same bytes. Missing step and endpoint ids
// are assigned first (Cycle::EnsureIds), as the registry does; the deck is
// otherwise not modified (the argument is not const only because the
// registry walk takes a mutable deck). Throws std::logic_error when a
// registry entry has no place in the layout.
std::string SaveDeck(UserData& data);

// The former name of SaveDeck (the explicit version 2 writer before every
// save wrote version 2).
inline std::string SaveDeckV2(UserData& data) { return SaveDeck(data); }

// JSON Schema (draft 4) of the document that SaveDeck writes. Its kind unions come from
// the engine's kind descriptors and its keys from the parameter registry, so
// a new kind or parameter is in the schema without an edit. The repository
// keeps a copy in docs/schema/deck-v8.json (deck-v2.json to deck-v7.json are the
// frozen schemas of versions 2 to 7).
std::string DeckFileSchema();

}  // namespace adsim
