/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Every structural delete, rename, move and kind switch of
// adsim/objects/deck_edit.h (and the addition of a solid to a layer),
// applied to every bundled example deck: the edited deck saves (format
// version 2), the save loads again, and the reloaded deck saves to the same
// bytes. A cascade that leaves the name or id of a removed object in a section
// that the writer emits and the reader checks fails here.
//
// Each edit starts from a fresh load of the deck's own save, so one edit does
// not hide the effect of another. No run: the test takes a few seconds.

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <functional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/user_data.h"

namespace adsim {
namespace {

const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";

std::vector<std::filesystem::path> ExampleDecks() {
  std::vector<std::filesystem::path> out;
  for (const auto& e : std::filesystem::directory_iterator(kExamples))
    if (e.path().extension() == ".json") out.push_back(e.path());
  std::sort(out.begin(), out.end());
  return out;
}

std::string ReadFile(const std::filesystem::path& p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// One structural edit. It returns false when the deck does not support it
// (for example, the engine refuses it); the round trip is then not checked.
struct Edit {
  std::string label;
  std::function<bool(UserData&)> apply;
};

FlowBoundaryCondition* FlowEnd(Step& s, BoundaryLocation side) {
  return dynamic_cast<FlowBoundaryCondition*>(side == BoundaryLocation::TOP ? s.top_boundary_condition_.get()
                                                                            : s.bottom_boundary_condition_.get());
}

IBoundaryCondition* End(Step& s, BoundaryLocation side) {
  return side == BoundaryLocation::TOP ? s.top_boundary_condition_.get() : s.bottom_boundary_condition_.get();
}

// Remove every reaction that names `component`, then the component.
bool RemoveComponentAndItsReactions(UserData& d, const std::string& component) {
  std::string err;
  if (RemoveComponentFromDeck(d, component, err)) return true;
  for (auto& [id, ads] : d.adsorbent_directory.GetAll()) {
    std::vector<ReactionID> ids;
    for (const auto& r : ads.reaction_source_.reactions_) ids.push_back(r.id_);
    for (ReactionID r : ids)
      if (!RemoveReaction(d, id, r, err)) return false;
  }
  return RemoveComponentFromDeck(d, component, err);
}

// Take the solid out of every blend, then remove it.
bool RemoveAdsorbentAndItsBlends(UserData& d, AdsorbentID id) {
  std::string err;
  if (RemoveAdsorbentFromDeck(d, id, err)) return true;
  for (auto& layer : d.bed.layers_.layers_)
    if (layer.composition_.count(id) && layer.composition_.size() > 1 && !RemoveSolidFromLayer(d, layer, id, err))
      return false;
  return RemoveAdsorbentFromDeck(d, id, err);
}

// The edits that `d` supports, named by the ids and names of `d`.
std::vector<Edit> EditsOf(UserData& d) {
  std::vector<Edit> edits;
  auto add = [&](std::string label, std::function<bool(UserData&)> f) {
    edits.push_back({std::move(label), std::move(f)});
  };

  // Components.
  for (size_t i = 0; i < d.fluid.components_.size(); ++i) {
    const std::string c = d.fluid.components_[i];
    add("remove component " + c, [c](UserData& x) { return RemoveComponentAndItsReactions(x, c); });
    if (i + 1 == d.fluid.components_.size() && i != 0)  // one move: the last component goes first
      add("move component " + c + " first", [c](UserData& x) {
        std::string err;
        return MoveComponent(x, c, 0, err);
      });
  }

  // Adsorbents, their reactions and degradation.
  for (const auto& [id, ads] : d.adsorbent_directory.GetAll()) {
    const AdsorbentID a = id;
    const std::string an = std::to_string(a);
    add("remove adsorbent " + an, [a](UserData& x) { return RemoveAdsorbentAndItsBlends(x, a); });
    for (const auto& r : ads.reaction_source_.reactions_) {
      const ReactionID rid = r.id_;
      const std::string rn = an + "/" + std::to_string(rid);
      add("remove reaction " + rn, [a, rid](UserData& x) {
        std::string err;
        return RemoveReaction(x, a, rid, err);
      });
      add("rename reaction " + rn, [a, rid](UserData& x) {
        std::string err;
        return RenameReaction(x, a, rid, "Renamed reaction", err);
      });
    }
    for (size_t m = 0; m < ads.degradation_.mechanisms_.size(); ++m) {
      const std::string mn = an + "/" + std::to_string(m);
      add("remove degradation mechanism " + mn, [a, m](UserData& x) {
        std::string err;
        return RemoveDegradationMechanism(x, a, m, err);
      });
      add("rename degradation mechanism " + mn, [a, m](UserData& x) {
        std::string err;
        return RenameDegradationMechanism(x, a, m, "Renamed mechanism", err);
      });
    }
    for (const auto& [target, activity] : ads.degradation_.initial_activity_) {
      const std::string t = target;
      add("remove initial activity " + an + "/" + t, [a, t](UserData& x) {
        std::string err;
        return RemoveDegradationInitialActivity(x, a, t, err);
      });
    }
  }

  // Layers and their blends.
  for (const auto& layer : d.bed.layers_.layers_) {
    const LayerID lid = layer.id_;
    const std::string ln = std::to_string(lid);
    add("remove layer " + ln, [lid](UserData& x) {
      std::string err;
      return RemoveLayer(x, lid, err);
    });
    if (lid == d.bed.layers_.layers_.back().id_)  // one move: the last layer
      add("move layer " + ln, [lid](UserData& x) {
        std::string err;
        return MoveLayer(x, lid, -1, err) || MoveLayer(x, lid, 1, err);
      });
    for (const auto& [solid, ads] : d.adsorbent_directory.GetAll()) {
      if (layer.composition_.count(solid)) continue;
      const AdsorbentID a = solid;  // the first solid that the layer does not hold
      add("add solid " + std::to_string(a) + " to layer " + ln, [lid, a](UserData& x) {
        std::string err;
        for (auto& l : x.bed.layers_.layers_)
          if (l.id_ == lid) return AddSolidToLayer(x, l, a, 0.5, err);
        return false;
      });
      break;
    }
    if (layer.composition_.size() > 1)
      for (const auto& [solid, fraction] : layer.composition_) {
        const AdsorbentID a = solid;
        add("remove solid " + std::to_string(a) + " from layer " + ln, [lid, a](UserData& x) {
          std::string err;
          for (auto& l : x.bed.layers_.layers_)
            if (l.id_ == lid) return RemoveSolidFromLayer(x, l, a, err);
          return false;
        });
      }
  }

  // Steps, their ends and their streams. A kind switch is checked once for
  // each (old kind, new kind) pair of the deck: the switch drops and makes
  // endpoints the same way on each step.
  std::set<std::pair<int, int>> end_switches, stream_switches;
  for (auto& step : d.cycle.step_list_) {
    const size_t sid = step.id_;
    const std::string sn = std::to_string(sid);
    add("remove step " + sn, [sid](UserData& x) {
      std::string err;
      return RemoveStep(x, sid, err);
    });
    add("move step " + sn, [sid](UserData& x) {
      std::string err;
      return MoveStep(x, sid, -1, err) || MoveStep(x, sid, 1, err);
    });
    for (BoundaryLocation side : {BoundaryLocation::BOTTOM, BoundaryLocation::TOP}) {
      const std::string en = sn + (side == BoundaryLocation::TOP ? " top" : " bottom");
      IBoundaryCondition* bc = End(step, side);
      for (BoundaryType kind : {BoundaryType::PRESSURE, BoundaryType::FLOW, BoundaryType::CLOSED}) {
        if (!bc || bc->GetType() == kind) continue;
        if (!end_switches.emplace(static_cast<int>(bc->GetType()), static_cast<int>(kind)).second) continue;
        add("switch end " + en + " to kind " + std::to_string(static_cast<int>(kind)), [sid, side, kind](UserData& x) {
          std::string err;
          return SetBoundaryConditionKind(x, sid, side, kind, err);
        });
      }
      if (FlowBoundaryCondition* fbc = FlowEnd(step, side)) {
        for (size_t i = 0; i < fbc->streams_.size(); ++i) {
          add("remove stream " + en + "/" + std::to_string(i), [sid, side, i](UserData& x) {
            std::string err;
            return RemoveStream(x, sid, side, i, err);
          });
          for (BoundaryStreamType kind :
               {BoundaryStreamType::NONE, BoundaryStreamType::VALVE, BoundaryStreamType::PUMP}) {
            if (!fbc->streams_[i] || fbc->streams_[i]->GetType() == kind) continue;
            if (!stream_switches.emplace(static_cast<int>(fbc->streams_[i]->GetType()), static_cast<int>(kind)).second)
              continue;
            add("switch stream " + en + "/" + std::to_string(i) + " to kind " +
                    std::to_string(static_cast<int>(kind)),
                [sid, side, i, kind](UserData& x) {
                  std::string err;
                  return SetStreamKind(x, sid, side, i, kind, err);
                });
          }
        }
      }
    }
  }

  // Connections.
  std::vector<size_t> pairs;
  for (const auto& h : d.cycle.Endpoints()) {
    const Connection& c = h.stream ? h.stream->connection_ : h.pressure->connection_;
    if (c.IsConnected() && std::find(pairs.begin(), pairs.end(), c.GetID()) == pairs.end()) pairs.push_back(c.GetID());
  }
  for (size_t pid : pairs)
    add("disconnect pair " + std::to_string(pid), [pid](UserData& x) {
      for (const auto& h : x.cycle.Endpoints()) {
        Connection& c = h.stream ? h.stream->connection_ : h.pressure->connection_;
        if (c.IsConnected() && c.GetID() == pid) {
          DisconnectPair(x, c);
          return true;
        }
      }
      return false;
    });

  // Experimental datasets (independent of each other: the first one).
  if (!d.exp_data_.GetAllData().empty())
    add("remove dataset 0", [](UserData& x) {
      std::string err;
      return RemoveExperimentalData(x, 0, err);
    });

  return edits;
}

// A copy of `d` for one edit. UserData::Clone is a cereal round trip, so the
// test checks once for each deck that the clone saves to the deck's bytes;
// if not, each edit starts from a load of `base`.
UserData Fresh(const UserData& d, const std::string& base, bool clone) {
  if (clone) return d.Clone();
  UserData x;
  LoadDeck(x, base);
  return x;
}

TEST(DeckEditRoundTrip, EveryEditOfEveryExampleSavesAndLoads) {
  const auto decks = ExampleDecks();
  ASSERT_FALSE(decks.empty()) << "no example decks in " << kExamples;
  // Decks of one family often share their structure (the same components,
  // solids, layers, steps, streams, connections and KPI configuration) and
  // differ only in values. The edits of such a deck are the same, so each
  // structure is checked once. This keeps the test at a few seconds.
  std::set<std::string> structures;
  size_t checked = 0;
  for (const auto& path : decks) {
    const std::string deck = path.stem().string();
    UserData original;
    ASSERT_NO_THROW(LoadDeckFlexible(original, ReadFile(path))) << deck;
    // The base is the save of a version 2 load (a version 1 import can fill
    // defaults that a version 2 load fills only on the next load).
    UserData probe;
    ASSERT_NO_THROW(LoadDeck(probe, SaveDeck(original))) << deck;
    const std::string base = SaveDeck(probe);
    {
      UserData again;
      LoadDeck(again, base);
      ASSERT_EQ(SaveDeck(again), base) << deck << ": the unedited deck does not round-trip";
    }
    const std::vector<Edit> edits = EditsOf(probe);
    std::string structure;
    for (const Edit& e : edits) structure += e.label + "\n";
    for (const auto& c : probe.kpi_config.per_component)
      structure += c.product_component + (c.tracked ? " tracked\n" : "\n");
    if (!structures.insert(structure).second) continue;
    UserData copy = probe.Clone();
    const bool clone = SaveDeck(copy) == base;
    for (const Edit& edit : edits) {
      SCOPED_TRACE(deck + ": " + edit.label);
      UserData d = Fresh(probe, base, clone);
      if (!edit.apply(d)) continue;
      std::string saved;
      ASSERT_NO_THROW(saved = SaveDeck(d));
      UserData back;
      try {
        LoadDeck(back, saved);
      } catch (const std::exception& e) {
        ADD_FAILURE() << "the save does not load: " << e.what();
        continue;
      }
      EXPECT_EQ(SaveDeck(back), saved) << "the reloaded deck saves to other bytes";
      ++checked;
    }
  }
  EXPECT_GT(structures.size(), 1u);
  EXPECT_GT(checked, structures.size());
}

}  // namespace
}  // namespace adsim
