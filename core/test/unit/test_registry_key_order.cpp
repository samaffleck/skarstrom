/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The parameter registry (and thus deck_view() and sim.parameters()) lists
// component-keyed values in the fluid's component order. The maps behind
// them are unordered, so their iteration order depends on the insertion
// history and the bucket count; the registry order must not.

#include <algorithm>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_view.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"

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

// Re-insert the entries of `map` in the reverse of their iteration order,
// into a different bucket count.
template <class Map>
void Reshuffle(Map& map) {
  std::vector<std::pair<typename Map::key_type, typename Map::mapped_type>> entries;
  for (auto& [key, value] : map) entries.emplace_back(key, std::move(value));
  map.clear();
  map.rehash(entries.size() * 5 + 11);
  for (auto it = entries.rbegin(); it != entries.rend(); ++it) map.emplace(std::move(it->first), std::move(it->second));
}

// Every component-keyed map the registry walks.
void ReshuffleComponentMaps(UserData& data) {
  Reshuffle(data.ic.mole_fraction);
  for (const auto& h : data.cycle.Endpoints()) Reshuffle(h.stream ? h.stream->mole_fraction : h.pressure->mole_fraction_);
  for (auto& [id, ads_const] : data.adsorbent_directory.GetAll()) {
    auto& source = const_cast<Adsorbent&>(ads_const).adsorption_source_;
    Reshuffle(source.heat_of_adsorption_);
    Reshuffle(source.heat_of_adsorption_mode_);
    Reshuffle(source.mass_transfer_models_);
  }
}

std::vector<std::string> Paths(UserData& data) {
  std::vector<std::string> out;
  ParameterRegistry reg(data);
  for (const auto& p : reg.All()) out.push_back(p.Path());
  return out;
}

}  // namespace

TEST(RegistryKeyOrder, ComponentKeyedValuesFollowTheComponentOrder) {
  const auto decks = ExampleDecks();
  ASSERT_GT(decks.size(), 10u);
  for (const auto& deck : decks) {
    SCOPED_TRACE(deck.filename().string());
    UserData data;
    LoadFromJson(data, deck.string());
    const std::vector<std::string> before = Paths(data);
    const std::string view_before = DeckView(data);

    // The initial mole fractions are listed in component order.
    std::vector<std::string> initial_y;
    for (const auto& path : before)
      if (path.rfind("initial.y[", 0) == 0) initial_y.push_back(path.substr(10, path.size() - 11));
    std::vector<std::string> expected;
    for (const auto& c : data.fluid.components_)
      if (std::find(initial_y.begin(), initial_y.end(), c) != initial_y.end()) expected.push_back(c);
    EXPECT_EQ(initial_y, expected);

    ReshuffleComponentMaps(data);
    EXPECT_EQ(Paths(data), before) << "the registry order follows the maps' iteration order";
    EXPECT_EQ(DeckView(data) == view_before, true) << "the deck view follows the maps' iteration order";
  }
}

}  // namespace adsim
