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
//   * version 1: the cereal archive of adsim::UserData, with either root name:
//       "simulation" - written by adsim::SaveToString (front ends that save
//                      decks through a string, e.g. a browser download);
//       "value0"     - cereal's default root, written by adsim::SaveToJson
//                      (the bundled examples/decks/*.json and anything saved
//                      to a file).
// A front end can hand over whatever bytes the user opened without parsing
// them. Every save still writes version 1; SaveDeckV2 writes version 2.

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "adsim/objects/user_data.h"

namespace adsim {

// A load followed by a save writes the deck that was loaded: the same
// connection pair ids and the same map order, however many decks the process
// has loaded. The only difference is System_Information.Version (UserData::
// info.sim_version), a save counter that SaveToString and SaveToJson advance
// on every save. A client that checks "the saved deck is the deck" masks that
// one field (or saves with cereal directly, as the deck round-trip tests do).

// The deck file format version this engine reads (and SaveDeckV2 writes). A
// file of a higher version is refused; a lower version 2+ file is migrated.
inline constexpr int kDeckFormatVersion = 2;

// What a load read and what it changed.
struct DeckLoadReport {
  // 1 for a cereal archive (version 1), else the file's format_version
  // (before any migration).
  int source_format_version = 0;
  // Changes a user can see, one sentence each: a migration step, a renamed
  // component, a value the load added or removed (ApplyDeckFixUps on a
  // version 2 file). Empty when the deck is exactly what the file says.
  std::vector<std::string> notes;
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
//     builder, every value set through the parameter registry, then the
//     expressions evaluated and ApplyDeckFixUps applied (deck_format_v2.h,
//     ReadDeckFileV2);
//   * version 1: the cereal archive, read exactly as before (component
//     renames, the legacy KPI upgrade, endpoint id resolution).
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

// ---- deck file format version 2 -------------------------------------------------
//
// Version 1 above (the cereal archive) stays the format every save writes.
// Version 2 is a plain JSON document keyed on the parameter registry: every
// value as the user wrote it, at a place fixed by its registry path. Its
// layout is described in objects/deck_format_v2.h and docs/deck-file-format.md.
// LoadDeck reads it.

// The deck as a version 2 document (two-space indent, a final newline). Two
// writes of the same deck give the same bytes. Missing step and endpoint ids
// are assigned first (Cycle::EnsureIds), as the registry does; the deck is
// otherwise not modified. Throws std::logic_error when a registry entry has
// no place in the layout.
std::string SaveDeckV2(UserData& data);

// JSON Schema (draft 4) of the version 2 document. Its kind unions come from
// the engine's kind descriptors and its keys from the parameter registry, so
// a new kind or parameter is in the schema without an edit. The repository
// keeps a copy in docs/schema/deck-v2.json.
std::string DeckFileSchema();

}  // namespace adsim
