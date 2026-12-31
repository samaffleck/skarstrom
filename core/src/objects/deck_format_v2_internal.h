/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Internals of the version 2 deck file (deck_format_v2.h): the document tree,
// the layout table shared by the writer and the schema generator, and the
// hooks the schema generator uses to learn the shape of each object. Not
// installed.

#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/model_kinds.h"

namespace adsim::deck_v2 {

  // ---- the document tree --------------------------------------------------------

  // A JSON value whose object members keep their insertion order. Numbers and
  // integers keep the exact text they are written with.
  struct Node {
    enum class Type { Object, Array, String, Number, Integer, Boolean };
    Type type = Type::Object;
    std::string text;  // String: the string; Number, Integer: the number text; Boolean: true / false
    std::vector<std::pair<std::string, std::unique_ptr<Node>>> members;
    std::vector<std::unique_ptr<Node>> items;

    Node* Find(std::string_view key) const {
      for (const auto& [k, v] : members)
        if (k == key) return v.get();
      return nullptr;
    }
    static Node Make(Type t, std::string text = {}) {
      Node n;
      n.type = t;
      n.text = std::move(text);
      return n;
    }
  };

  // Two-space indent; an array of scalars on one line.
  std::string Serialise(const Node& root);
  // "a/b" -> "a~1b", "~" -> "~0" (RFC 6901).
  std::string EscapePointerToken(std::string_view token);
  // The shortest text that reads back as the same double, fixed notation
  // preferred on a tie ("8000", "1e+06", "0.0328").
  std::string ShortestNumber(double v);

  // ---- the layout table -----------------------------------------------------------

  // The schema definition of an object (the writer names each object it
  // creates; the schema generator collects their keys).
  //
  // Sections: one per registry family. A family with an id or a name in
  // brackets is an array of objects that carry it.
  struct Section {
    const char* key;              // key in the document
    const char* registry_prefix;  // registry family ("settings.", "layer[", ...); "" for none
    const char* def;              // schema definition of the section object (or of each array element)
    bool array;                   // an array of objects with "id" (or "name")
    const char* description;
  };
  // In document order.
  const std::vector<Section>& Sections();

  // Collections whose bracket key is a 1-based position: arrays in the document.
  bool PositionalCollection(std::string_view name);

  // Where a kind object's tag list and parameters come from.
  enum class KindSource { Family, Isotherm, ReactionRate, DegradationRate, BedShape, WallBoundary, End, Stream };

  // A model object (a "kind" object): its schema definition, the source of its
  // tags and the parameters of each tag where the engine describes them.
  struct KindSlot {
    const char* def;
    KindSource source;
    ModelFamily family;  // KindSource::Family
    const char* description;
  };
  const std::vector<KindSlot>& KindSlots();
  const KindSlot* FindKindSlot(std::string_view def);
  // Tags of a slot, in stored order.
  std::vector<std::string> SlotTags(const KindSlot& slot);
  // The registry leaf names a tag writes, where the engine describes them
  // (descriptors, and the bed-shape and wall-boundary rows of this table).
  std::vector<std::string> SlotParameters(const KindSlot& slot, const std::string& tag);

  // The bed-shape and wall-boundary parameters (registry leaves "bed.<name>",
  // "wall.<name>"), by tag.
  const std::vector<std::pair<std::string, std::vector<std::string>>>& BedShapeParameters();
  const std::vector<std::pair<std::string, std::vector<std::string>>>& WallBoundaryParameters();

  // ---- schema hooks ------------------------------------------------------------------

  // What a key of an object holds, as the schema generator writes it.
  struct LeafSchema {
    enum class Type {
      Value,         // registry Expression or Real: text (or a number)
      Profiled,      // a Value, or a profile object
      Integer,       // a count or an id
      Id,            // an object id (>= 1)
      IdList,        // array of ids
      Boolean,
      String,
      Choice,        // one of `choices`
      StringList,
      NumberList,
      Number,
      Const,         // exactly `choices[0]`
    };
    Type type = Type::Value;
    std::vector<std::string> choices;
    std::string description;
  };

  // Receives the shape of every object the writer creates. `def` names the
  // object's definition, `tag` its kind (kind objects), `shape` whether it is
  // a plain object, a map (keys are names or ids) or an array.
  class SchemaCollector {
  public:
    enum class Shape { Object, Map, Array };
    virtual ~SchemaCollector() = default;
    virtual void Object(const std::string& def, Shape shape, const std::string& tag) = 0;
    // `key` "*" for the entries of a map or the items of an array.
    virtual void Leaf(const std::string& def, const std::string& tag, const std::string& key,
                      const LeafSchema& leaf) = 0;
    virtual void Child(const std::string& def, const std::string& tag, const std::string& key,
                       const std::string& child_def) = 0;
  };

  // The writer, reporting the shape of each object to `collector` (may be null).
  // `place_unset`: an unset (NaN) entry gets its place too, with an empty
  // text as its value, and is listed in both `placements` and `unset`. The
  // reader's layout uses it, so that a file can set a value the deck it builds
  // leaves unset (an adsorbent's price); a save never does.
  DeckFileV2 Write(UserData& data, SchemaCollector* collector, bool place_unset = false);
  // DeckFileSchema().
  std::string Schema();

  // ---- the end of a load ---------------------------------------------------------

  // What every load does to the deck it has read, whatever the format, so that
  // a version 1 import and a version 2 load of its save give the same deck:
  //   * the object ids: missing step, endpoint and layer ids are assigned and
  //     the connection pairs are numbered 1..N in the order their first
  //     endpoint appears (EnsureIds). A deck with a connection that is not a
  //     pair keeps its ids: PerformChecks reports the connection;
  //   * the KPI endpoint references are resolved to endpoint ids;
  //   * a user variable whose formula is a plain number becomes that value;
  //   * ApplyDeckFixUps, with the entries it adds or removes in the report;
  //   * every expression is evaluated. One that fails keeps its last value (the
  //     version 2 reader has refused it before this).
  // A fix-up that only one format needs belongs in its reader; any other
  // belongs here.
  void FinishLoad(UserData& data, DeckLoadReport& report);

  // The load warning for the rate coefficients (named "<adsorbent>
  // <component>") whose K of 1, or fixed K, became the slope form.
  std::string CapacityReplacedWarning(const std::vector<std::string>& coefficients);

}  // namespace adsim::deck_v2
