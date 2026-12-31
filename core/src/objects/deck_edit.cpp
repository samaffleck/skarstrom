/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/deck_edit.h"

#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <map>
#include <set>
#include <optional>
#include <fstream>
#include <sstream>
#include <unordered_map>

#include <cereal/archives/json.hpp>

#include "adsim/equations/isotherm_kinds.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/adsorbent_library.h"
#include "adsim/objects/component_migration.h"
#include "adsim/objects/deck_builder.h"

namespace adsim {

bool IsAvailableComponent(const std::string& name) {
  for (const auto& c : Components::componentNames)
    if (c == name) return true;
  return false;
}

bool IsAvailableComponent(const Fluid& fluid, const std::string& name) {
  return IsAvailableComponent(name) || fluid.IsUserComponent(name);
}

void ReconcileMoleFractions(UserData& data, const std::string& component, bool add) {
  auto touch = [&](ExpressionMap& mf) {
    if (add) {
      if (!mf.count(component)) mf[component] = 0.0;
    } else {
      mf.erase(component);
    }
  };
  touch(data.ic.mole_fraction);
  for (auto& line : data.cycle.lines_) touch(line.mole_fraction_);
  for (auto& step : data.cycle.step_list_) {
    for (IBoundaryCondition* bc : {step.top_boundary_condition_.get(), step.bottom_boundary_condition_.get()}) {
      if (!bc) continue;
      if (auto* p = dynamic_cast<PressureBoundaryCondition*>(bc)) {
        touch(p->mole_fraction_);
      } else if (auto* f = dynamic_cast<FlowBoundaryCondition*>(bc)) {
        for (auto& s : f->streams_)
          if (s) touch(s->mole_fraction);
      }
    }
  }
}

bool AddComponentToDeck(UserData& data, const std::string& name, std::string& err) {
  if (!name.empty() && name.back() == '*') {
    err = "'" + name + "' is not a component name: a trailing '*' marks an adsorbed species";
    return false;
  }
  if (!IsAvailableComponent(data.fluid, name)) {
    err = "Unknown component: " + name;
    return false;
  }
  // An existing component: change nothing, so a load -> add -> save round
  // trip writes the deck it read (no default fills on other components).
  const auto& components = data.fluid.components_;
  if (std::find(components.begin(), components.end(), name) != components.end()) return true;
  data.fluid.AddComponent(name);
  ReconcileMoleFractions(data, name, true);
  // Seed the adsorbed and gas heat capacities with the component's ideal-gas
  // Cp0 at 25 degC (Fluid::DefaultGasHeatCapacity); the user can change them.
  // Seeding here makes the entries editable before the first run (a front end
  // lists the map's entries, so a component without one had no field). A
  // component without an adsorbed value at run time (a deck that predates the
  // entry) still gets 0 in Fluid::Initialise and FillDeckGaps.
  data.fluid.adsorbed_heat_capacity_.emplace(name, Fluid::DefaultGasHeatCapacity(name));
  data.fluid.gas_heat_capacity_.emplace(name, Fluid::DefaultGasHeatCapacity(name));
  // Initialise is idempotent: existing components keep their models while the
  // new one gets a full, editable default set.
  for (auto& [id, ads_const] : data.adsorbent_directory.GetAll()) {
    auto& ads = const_cast<Adsorbent&>(ads_const);
    ads.adsorption_source_.Initialise(data.fluid);
  }
  return true;
}

std::string ComponentInUseByReactions(const UserData& data, const std::string& name) {
  std::vector<AdsorbentID> ids;
  for (const auto& [id, ads] : data.adsorbent_directory.GetAll()) ids.push_back(id);
  std::sort(ids.begin(), ids.end());
  std::string where;
  size_t count = 0;
  for (AdsorbentID id : ids) {
    const Adsorbent& ads = data.adsorbent_directory.Get(id);
    const auto names = ads.reaction_source_.ReactionsUsing(name);
    if (names.empty()) continue;
    if (!where.empty()) where += "; ";
    for (size_t i = 0; i < names.size(); ++i) where += (i ? ", " : "") + names[i];
    where += " (on " + ads.name_ + ")";
    count += names.size();
  }
  if (count == 0) return "";
  return name + " is used by " + (count == 1 ? "reaction " : "reactions ") + where + "; remove " +
         (count == 1 ? "it" : "them") + " first";
}

bool RemoveComponentFromDeck(UserData& data, const std::string& name, std::string& err) {
  const std::string in_use = ComponentInUseByReactions(data, name);
  if (!in_use.empty()) {
    err = in_use;
    return false;
  }
  for (auto& [id, ads_const] : data.adsorbent_directory.GetAll()) {
    auto& ads = const_cast<Adsorbent&>(ads_const);
    ads.reaction_source_.RemoveComponent(name);
    // Degradation: a mechanism that targets the component goes; its orders,
    // LHHW exponents and initial activity are erased.
    auto& deg = ads.degradation_;
    deg.mechanisms_.erase(std::remove_if(deg.mechanisms_.begin(), deg.mechanisms_.end(),
                                         [&](const DegradationMechanism& m) { return m.target_ == name; }),
                          deg.mechanisms_.end());
    for (auto& m : deg.mechanisms_)
      if (m.rate_) m.rate_->RemoveComponent(name);
    deg.initial_activity_.erase(name);
  }
  data.fluid.RemoveComponent(name);
  data.bed.RemoveComponent(name, data.adsorbent_directory);  // strips it from every adsorbent
  ReconcileMoleFractions(data, name, false);
  data.fluid.adsorbed_heat_capacity_.erase(name);
  data.fluid.gas_heat_capacity_.erase(name);
  // The KPI entry of the component and its place in the reaction KPIs go: the
  // deck file keys both by component name, and a load refuses a name that is
  // not in fluid.components.
  SyncKpiConfigToComponents(data);
  return true;
}

bool MoveComponent(UserData& data, const std::string& name, std::size_t new_index, std::string& err) {
  auto& components = data.fluid.components_;
  const auto it = std::find(components.begin(), components.end(), name);
  if (it == components.end()) {
    err = "No component " + name + " in the deck";
    return false;
  }
  if (new_index >= components.size()) {
    err = "Cannot move " + name + " to position " + std::to_string(new_index) + ": the deck has " +
          std::to_string(components.size()) + (components.size() == 1 ? " component" : " components") +
          " (positions 0 to " + std::to_string(components.size() - 1) + ")";
    return false;
  }
  const std::size_t old_index = static_cast<std::size_t>(it - components.begin());
  if (old_index == new_index) return true;
  std::vector<std::string> order = components;
  if (old_index < new_index)
    std::rotate(order.begin() + old_index, order.begin() + old_index + 1, order.begin() + new_index + 1);
  else
    std::rotate(order.begin() + new_index, order.begin() + old_index, order.begin() + old_index + 1);
  if (data.fluid.IsLiquid() && data.fluid.IsUserComponent(order.front())) {
    err = "The user component " + order.front() + " cannot be the solvent (the first component) of the liquid: "
          "a user component has no liquid data";
    return false;
  }
  components = std::move(order);
  // The other stores are keyed by name; only the KPI configuration follows
  // the component order (one entry per component, in the list's order).
  data.kpi_config.SyncToComponents(components);
  return true;
}

bool SetSolvent(UserData& data, const std::string& name, std::string& err) {
  if (!data.fluid.IsLiquid()) {
    err = "A gas deck has no solvent: set fluid.phase = liquid first (to reorder the components of a gas, "
          "move a component)";
    return false;
  }
  return MoveComponent(data, name, 0, err);
}

namespace {

// The user-component checks of the deck after a definition or an edit.
bool CheckUserComponent(const Fluid& fluid, std::string& err) {
  std::string msg;
  if (fluid.UserComponentChecks(msg) && fluid.LiquidChecks(msg)) return true;
  while (!msg.empty() && msg.back() == ' ') msg.pop_back();
  err = msg;
  return false;
}

}  // namespace

bool DefineUserComponent(UserData& data, const UserComponentDefinition& def, std::string& err) {
  Fluid& fluid = data.fluid;
  if (!fluid.IsLiquid()) {
    err = "User components are for a liquid fluid only: set fluid.phase = liquid first";
    return false;
  }
  if (fluid.components_.empty()) {
    err = "Add the solvent (the first component of a liquid, e.g. Water) before a user component";
    return false;
  }
  const std::string why = UserComponentNameError(def.name);
  if (!why.empty()) {
    err = "Invalid user component name: " + why;
    return false;
  }
  const std::string table = TableComponentCollision(def.name);
  if (!table.empty()) {
    err = "The user component name " + def.name + " is the name, formula or an alias of the table component " +
          table + "; add " + table + " instead or use another name";
    return false;
  }
  for (const auto& c : fluid.components_) {
    std::string a = c, b = def.name;
    for (auto& ch : a) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    for (auto& ch : b) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (a == b) {
      err = "The deck already has the component " + c;
      return false;
    }
  }
  if (!(def.molar_mass > 0.0) || !std::isfinite(def.molar_mass)) {
    err = "The molar mass of the user component " + def.name + " must be positive [kg/mol]";
    return false;
  }
  if (!(def.molar_volume >= 0.0) || !(def.diffusivity >= 0.0)) {
    err = "The molar volume and diffusivity of the user component " + def.name + " must not be negative";
    return false;
  }
  if (!(def.molar_volume > 0.0) && !(def.diffusivity > 0.0)) {
    err = "The user component " + def.name + " needs its molar volume at the normal boiling point (for the "
          "Wilke-Chang diffusivity) or a constant diffusivity";
    return false;
  }
  UserComponent u;
  u.name = def.name;
  u.molar_mass = def.molar_mass;
  u.formula = def.formula;
  fluid.user_components_.push_back(std::move(u));
  if (!AddComponentToDeck(data, def.name, err)) {
    fluid.user_components_.pop_back();
    return false;
  }
  fluid.solute_molar_volume_[def.name] = def.molar_volume;
  fluid.solute_diffusivity_[def.name] = def.diffusivity;
  return true;
}

bool EditUserComponent(UserData& data, const std::string& name, const UserComponentEdit& fields, std::string& err) {
  Fluid& fluid = data.fluid;
  UserComponent* u = fluid.FindUserComponent(name);
  if (!u) {
    err = "No user component " + name;
    return false;
  }
  // Apply to a copy of the fluid first, so a refused edit changes nothing.
  Fluid trial = fluid;
  UserComponent* t = trial.FindUserComponent(name);
  if (fields.molar_mass) t->molar_mass = *fields.molar_mass;
  if (fields.formula) t->formula = *fields.formula;
  if (fields.molar_volume) trial.solute_molar_volume_[name] = *fields.molar_volume;
  if (fields.diffusivity) trial.solute_diffusivity_[name] = *fields.diffusivity;
  if (!CheckUserComponent(trial, err)) return false;
  fluid = std::move(trial);
  return true;
}

void RemoveComponentFromDeck(UserData& data, const std::string& name) {
  std::string err;
  [[maybe_unused]] const bool removed = RemoveComponentFromDeck(data, name, err);
  assert(removed && "RemoveComponentFromDeck: a reaction uses the component; use the checked form");
}

void SeedLayerComposition(UserData& data, MixedAdsorbentLayer& layer) {
  const auto& dir = data.adsorbent_directory.GetAll();
  if (dir.empty() || !layer.composition_.empty()) return;
  AdsorbentID lowest = dir.begin()->first;
  for (const auto& [id, a] : dir) lowest = std::min(lowest, id);
  layer.AddAdsorbent(lowest, 1.0);
  // A solid in a layer has an isotherm, a rate model and a heat of adsorption
  // for each component (a load fills them the same way).
  data.adsorbent_directory.Get(lowest).adsorption_source_.Initialise(data.fluid);
}

namespace {

// Scale every fraction except `keep`'s so they sum to `target` (in proportion;
// equal shares when they are all 0).
void RescaleOthers(MixedAdsorbentLayer& layer, AdsorbentID keep, double target) {
  double others = 0.0;
  size_t n = 0;
  for (const auto& [id, w] : layer.composition_)
    if (id != keep) { others += w.Get(); ++n; }
  if (n == 0) return;
  for (auto& [id, w] : layer.composition_) {
    if (id == keep) continue;
    w = others > 0.0 ? w.Get() * (target / others) : target / static_cast<double>(n);
  }
}

bool ValidFraction(double w, bool allow_zero, std::string& err) {
  if (w <= 1.0 && (allow_zero ? w >= 0.0 : w > 0.0)) return true;
  std::ostringstream ss;
  ss << "a mass fraction must be " << (allow_zero ? "between 0 and 1" : "above 0 and at most 1") << ", not " << w;
  err = ss.str();
  return false;
}

// The refusal of the rescaling edits for a layer whose fractions include a
// formula (deck_edit.h).
bool RefuseFormulaBlend(const MixedAdsorbentLayer& layer, std::string& err) {
  if (!layer.HasCompositionExpression()) return false;
  std::string terms;
  for (const auto& [id, w] : layer.composition_) terms += (terms.empty() ? "" : ", ") + w.GetExpr();
  err = "the mass fractions of layer \"" + layer.name_ + "\" include expressions (" + terms +
        "), which cannot be rescaled; set each fraction directly, or make them numbers first";
  return true;
}

}  // namespace

bool AddSolidToLayer(UserData& data, MixedAdsorbentLayer& layer, AdsorbentID id, double mass_fraction,
                     std::string& err) {
  if (!data.adsorbent_directory.Contains(id)) {
    err = "no adsorbent with id " + std::to_string(id);
    return false;
  }
  if (layer.composition_.count(id)) return SetLayerMassFraction(data, layer, id, mass_fraction, err);
  if (!layer.composition_.empty()) {
    if (RefuseFormulaBlend(layer, err)) return false;
    if (!ValidFraction(mass_fraction, false, err)) return false;
  }
  // As SeedLayerComposition: the solid gets its per-component models.
  data.adsorbent_directory.Get(id).adsorption_source_.Initialise(data.fluid);
  if (layer.composition_.empty()) {
    layer.composition_[id] = 1.0;
    return true;
  }
  layer.composition_[id] = mass_fraction;
  RescaleOthers(layer, id, 1.0 - mass_fraction);
  return true;
}

bool SetLayerMassFraction(UserData& data, MixedAdsorbentLayer& layer, AdsorbentID id, double mass_fraction,
                          std::string& err) {
  (void)data;
  auto it = layer.composition_.find(id);
  if (it == layer.composition_.end()) {
    err = "layer \"" + layer.name_ + "\" does not hold adsorbent id " + std::to_string(id);
    return false;
  }
  if (RefuseFormulaBlend(layer, err)) return false;
  if (!ValidFraction(mass_fraction, true, err)) return false;
  if (layer.composition_.size() == 1 && mass_fraction != 1.0) {
    err = "the only solid of layer \"" + layer.name_ + "\" has mass fraction 1; add another solid first";
    return false;
  }
  it->second = mass_fraction;
  RescaleOthers(layer, id, 1.0 - mass_fraction);
  return true;
}

bool RemoveSolidFromLayer(UserData& data, MixedAdsorbentLayer& layer, AdsorbentID id, std::string& err) {
  (void)data;
  if (!layer.composition_.count(id)) {
    err = "layer \"" + layer.name_ + "\" does not hold adsorbent id " + std::to_string(id);
    return false;
  }
  if (layer.composition_.size() == 1) {
    err = "it is the only solid of layer \"" + layer.name_ + "\"; add another solid first";
    return false;
  }
  if (RefuseFormulaBlend(layer, err)) return false;
  layer.composition_.erase(id);
  RescaleOthers(layer, id, 1.0);
  return true;
}

void SeedEmptyLayerCompositions(UserData& data) {
  for (auto& layer : data.bed.layers_.layers_)
    if (layer.composition_.empty()) SeedLayerComposition(data, layer);
}

AdsorbentID AddAdsorbentToDeck(UserData& data, const std::string& name) {
  const AdsorbentID id = data.adsorbent_directory.Add(name);
  data.adsorbent_directory.Get(id).adsorption_source_.Initialise(data.fluid);
  SeedEmptyLayerCompositions(data);
  return id;
}

bool LoadAdsorbentFromString(const std::string& input, Adsorbent& out, std::string& err) {
  try {
    std::string json = input;
    MigrateRenamedComponents(json);
    std::istringstream iss(json);
    cereal::JSONInputArchive archive(iss);
    archive(out);
    return true;
  } catch (const std::exception& e) {
    err = std::string("failed to parse adsorbent: ") + e.what();
    return false;
  }
}

bool AddAdsorbentFromJson(UserData& data, const std::string& label, const std::string& json,
                          AdsorbentID& id, std::string& err) {
  id = data.adsorbent_directory.Add(label);
  auto& ads = data.adsorbent_directory.Get(id);
  if (!LoadAdsorbentFromString(json, ads, err)) {
    data.adsorbent_directory.Remove(id);
    return false;
  }
  ads.adsorption_source_.Initialise(data.fluid);
  ads.reaction_source_.Initialise(data.fluid);
  SeedEmptyLayerCompositions(data);
  return true;
}

bool AddLibraryAdsorbent(UserData& data, const std::string& library_dir, const std::string& key,
                         AdsorbentID& id, std::string& err) {
  namespace fs = std::filesystem;
  try {
    const AdsorbentLibrary lib = LoadAdsorbentLibraryFile((fs::path(library_dir) / "library.json").string());
    const AdsorbentLibraryEntry* e = lib.Resolve(key);
    if (!e) {
      err = "no adsorbent or material '" + key + "' in the library";
      return false;
    }
    std::ifstream in(fs::path(library_dir) / e->file, std::ios::binary);
    if (!in) {
      err = "cannot open " + (fs::path(library_dir) / e->file).string();
      return false;
    }
    std::ostringstream ss;
    ss << in.rdbuf();
    return AddAdsorbentFromJson(data, e->label, ss.str(), id, err);
  } catch (const std::exception& ex) {
    err = ex.what();
    return false;
  }
}

std::string AdsorbentInUseByMixtures(const UserData& data, AdsorbentID id) {
  if (!data.adsorbent_directory.Contains(id)) return "";
  std::string where;
  size_t count = 0;
  for (const auto& layer : data.bed.layers_.layers_) {
    auto it = layer.composition_.find(id);
    if (it == layer.composition_.end() || layer.composition_.size() < 2) continue;
    std::ostringstream frac;
    if (it->second.HasExpression()) frac << it->second.GetExpr() << " = ";
    frac << it->second.Get();
    where += (count ? "; " : "") + ("\"" + layer.name_ + "\" (mass fraction " + frac.str() + ")");
    ++count;
  }
  if (count == 0) return "";
  return data.adsorbent_directory.Get(id).name_ + " is part of the blend of " +
         (count == 1 ? "layer " : "layers ") + where + "; remove it from the " +
         (count == 1 ? "layer's composition" : "layers' compositions") + " first";
}

bool RemoveAdsorbentFromDeck(UserData& data, AdsorbentID id, std::string& err) {
  const std::string in_use = AdsorbentInUseByMixtures(data, id);
  if (!in_use.empty()) {
    err = in_use;
    return false;
  }
  data.RemoveAdsorbent(id);
  SeedEmptyLayerCompositions(data);
  return true;
}

void RemoveAdsorbentFromDeck(UserData& data, AdsorbentID id) {
  std::string err;
  [[maybe_unused]] const bool removed = RemoveAdsorbentFromDeck(data, id, err);
  assert(removed && "RemoveAdsorbentFromDeck: the solid is part of a blend; use the checked form");
}

void DisconnectPair(UserData& data, Connection& conn) {
  if (!conn.IsConnected()) return;
  const size_t pid = conn.GetID();
  ForEachEndpoint(data, [&](ConnectionEndpoint e) {
    if (e.conn && e.conn->IsConnected() && e.conn->GetID() == pid) e.conn->Disconnect();
  });
}

void DisconnectBoundary(UserData& data, IBoundaryCondition* bc) {
  if (!bc) return;
  if (auto* pbc = dynamic_cast<PressureBoundaryCondition*>(bc)) {
    DisconnectPair(data, pbc->connection_);
  } else if (auto* fbc = dynamic_cast<FlowBoundaryCondition*>(bc)) {
    for (auto& s : fbc->streams_)
      if (s) DisconnectPair(data, s->connection_);
  }
}


// ---- connections, identity and repair ------------------------------------------------

namespace {

Connection& ConnectionOf(const Cycle::EndpointHandle& h) {
  return h.stream ? h.stream->connection_ : h.pressure->connection_;
}

BufferTankSource& TankOf(const Cycle::EndpointHandle& h) {
  return h.stream ? h.stream->buffer_tank_ : h.pressure->buffer_tank_;
}

// `h` refers to no line; it keeps the values the line gave it.
void DropLine(UserData& data, const Cycle::EndpointHandle& h) {
  if (h.LineId() == 0) return;
  data.cycle.ApplyLines();
  h.LineId() = 0;
}

// Point `h`'s connection at `partner`'s stream data under pair id `id`.
void LinkTo(const Cycle::EndpointHandle& h, const Cycle::EndpointHandle& partner, size_t id) {
  if (partner.stream) ConnectionOf(h).MakeConnection(id, *partner.stream);
  else ConnectionOf(h).MakeConnection(id, *partner.pressure);
}

// Re-link every connection from its pair id (RepairConnections); with
// `renumber`, the surviving pairs get ids 1..N in order of appearance.
size_t RelinkConnections(UserData& data, bool renumber) {
  data.cycle.EnsureIds();
  std::vector<Cycle::EndpointHandle> eps = data.cycle.Endpoints();
  std::vector<size_t> order;                         // pair ids by first appearance
  std::map<size_t, std::vector<size_t>> groups;      // pair id -> endpoint indices
  for (size_t i = 0; i < eps.size(); ++i) {
    const Connection& c = ConnectionOf(eps[i]);
    if (!c.IsConnected()) continue;
    auto& g = groups[c.GetID()];
    if (g.empty()) order.push_back(c.GetID());
    g.push_back(i);
  }
  size_t disconnected = 0, next = 0;
  for (size_t id : order) {
    const auto& g = groups[id];
    const bool pair = g.size() == 2 && (eps[g[0]].stream || eps[g[1]].stream);
    if (!pair) {
      for (size_t i : g) ConnectionOf(eps[i]).Disconnect();
      disconnected += g.size();
      continue;
    }
    const size_t new_id = renumber ? ++next : id;
    LinkTo(eps[g[0]], eps[g[1]], new_id);
    LinkTo(eps[g[1]], eps[g[0]], new_id);
  }
  return disconnected;
}

// Steps, endpoints and layers get IDs (no pair-id renumbering).
void EnsureObjectIds(UserData& data) {
  data.cycle.EnsureIds();
  auto& layers = data.bed.layers_;
  LayerID next = 0;
  for (const auto& l : layers.layers_) next = std::max(next, l.id_);
  std::vector<LayerID> seen;
  for (auto& l : layers.layers_) {
    if (l.id_ == 0 || std::find(seen.begin(), seen.end(), l.id_) != seen.end()) l.id_ = ++next;
    seen.push_back(l.id_);
  }
  layers.EnsureNextIdAtLeast(next);
}

std::shared_ptr<IBoundaryCondition>& EndOf(Step& step, BoundaryLocation side) {
  return side == BoundaryLocation::TOP ? step.top_boundary_condition_ : step.bottom_boundary_condition_;
}

const char* SideName(BoundaryLocation side) { return side == BoundaryLocation::TOP ? "top" : "bottom"; }

Step* StepOrError(UserData& data, size_t step_id, std::string& err) {
  Step* s = data.cycle.FindStepById(step_id);
  if (!s) err = "no step with ID " + std::to_string(step_id);
  return s;
}

MixedAdsorbentLayer* LayerOrError(UserData& data, LayerID id, std::string& err) {
  for (auto& l : data.bed.layers_.layers_)
    if (l.id_ == id) return &l;
  err = "no layer with ID " + std::to_string(id);
  return nullptr;
}

Adsorbent* AdsorbentOrError(UserData& data, AdsorbentID id, std::string& err) {
  if (data.adsorbent_directory.Contains(id)) return &data.adsorbent_directory.Get(id);
  err = "no adsorbent with ID " + std::to_string(id);
  return nullptr;
}

bool HasComponent(const UserData& data, const std::string& c, std::string& err) {
  const auto& comps = data.fluid.components_;
  if (std::find(comps.begin(), comps.end(), c) != comps.end()) return true;
  err = "'" + c + "' is not a component of this deck";
  return false;
}

FlowBoundaryCondition* FlowEndOrError(UserData& data, size_t step_id, BoundaryLocation side, std::string& err) {
  Step* step = StepOrError(data, step_id, err);
  if (!step) return nullptr;
  auto* fbc = dynamic_cast<FlowBoundaryCondition*>(EndOf(*step, side).get());
  if (!fbc) err = std::string("the ") + SideName(side) + " of step '" + step->step_name_ + "' is not a flow boundary";
  return fbc;
}

std::optional<Cycle::EndpointHandle> EndpointOrError(UserData& data, size_t endpoint_id, std::string& err) {
  data.cycle.EnsureIds();
  auto h = data.cycle.FindEndpoint(endpoint_id);
  if (!h) err = "no stream or pressure boundary with endpoint ID " + std::to_string(endpoint_id);
  return h;
}

// After an endpoint, a stream or a whole end was removed or replaced: new
// IDs, no KPI reference or buffer tank left pointing at nothing.
void AfterEndpointsRemoved(UserData& data) {
  data.cycle.EnsureIds();
  data.kpi_config.Prune(data.cycle.step_list_);
  PruneBufferTanks(data);
}

// The value `y` carries for an endpoint end: the map and the inlet
// temperature (and its profile) of a pressure boundary or a stream.
struct InletState {
  ExpressionMap y;
  ExpressionParam temperature{293.0};
  std::unique_ptr<IBoundaryValue> temperature_profile;
  size_t line = 0;
  bool set = false;
};

}  // namespace

bool ConnectEndpoints(UserData& data, size_t endpoint_a, size_t endpoint_b, std::string& err) {
  auto a = EndpointOrError(data, endpoint_a, err);
  if (!a) return false;
  auto b = EndpointOrError(data, endpoint_b, err);
  if (!b) return false;
  if (endpoint_a == endpoint_b) {
    err = "an endpoint cannot be connected to itself";
    return false;
  }
  if (a->pressure && b->pressure) {
    err = "two pressure boundaries cannot be connected; one end must be a stream";
    return false;
  }
  for (const auto* h : {&*a, &*b}) {
    if (ConnectionOf(*h).IsConnected()) {
      err = "endpoint " + std::to_string(h->id) + " ('" + h->log_name + "') is already connected";
      return false;
    }
    if (TankOf(*h).IsActive()) {
      err = "endpoint " + std::to_string(h->id) + " ('" + h->log_name + "') draws from a buffer tank";
      return false;
    }
    // A connection replays its partner over the same step time; a step that
    // ends on a pressure has no fixed time (Cycle::PerformChecks refuses it).
    if (h->step && h->step->end_condition_.Active()) {
      err = "endpoint " + std::to_string(h->id) + " ('" + h->log_name + "') belongs to step '" +
            h->step->step_name_ + "', which ends on a pressure; such a step cannot be connected";
      return false;
    }
  }
  size_t id = 0;
  for (const auto& h : data.cycle.Endpoints()) id = std::max(id, ConnectionOf(h).GetID());
  // The connection replaces the ends' lines: each keeps the values it had.
  for (const auto* h : {&*a, &*b}) DropLine(data, *h);
  ++id;
  LinkTo(*a, *b, id);
  LinkTo(*b, *a, id);
  return true;
}

void EnsureIds(UserData& data) {
  EnsureObjectIds(data);
  RelinkConnections(data, true);
}

size_t RepairConnections(UserData& data) { return RelinkConnections(data, false); }

size_t PruneBufferTanks(UserData& data) {
  data.cycle.ResolveBufferTankReferences();  // also EnsureIds; stores IDs for name-only sources
  const auto eps = data.cycle.Endpoints();
  size_t n = 0;
  for (const auto& h : eps) {
    BufferTankSource& tank = TankOf(h);
    if (!tank.IsActive()) continue;
    const bool exists = tank.source_endpoint_id_ != 0 &&
                        std::any_of(eps.begin(), eps.end(), [&](const auto& e) { return e.id == tank.source_endpoint_id_; });
    if (exists) continue;
    tank.Deactivate();
    ++n;
  }
  return n;
}

// ---- lines -----------------------------------------------------------------------------

namespace {

Line* LineOrError(UserData& data, size_t line_id, std::string& err) {
  data.cycle.EnsureIds();
  Line* line = data.cycle.FindLine(line_id);
  if (!line) err = "no line with ID " + std::to_string(line_id);
  return line;
}

std::vector<std::string> LineNames(const UserData& data, size_t except = 0) {
  std::vector<std::string> out;
  for (const auto& l : data.cycle.lines_)
    if (l.id_ != except) out.push_back(l.name_);
  return out;
}

LineKind KindFor(const Cycle::EndpointHandle& h) {
  return h.boundary->direction_ == BoundaryDirection::INLET ? LineKind::SOURCE : LineKind::SINK;
}

// The value a profile settles at (a constant's value, a ramp's end).
const ExpressionParam* FinalValue(IBoundaryValue* profile) {
  if (!profile) return nullptr;
  for (const auto& [name, param] : ModelFields(profile))
    if (name == "value" || name == "end") return param;
  return nullptr;
}

const ExpressionParam& FinalTemperature(const Cycle::EndpointHandle& h) {
  IBoundaryValue* ramp = h.stream ? h.stream->temperature_profile_.get() : h.pressure->temperature_profile_.get();
  if (ramp && ramp->GetType() != BoundaryValueType::CONSTANT)
    if (const ExpressionParam* end = FinalValue(ramp)) return *end;
  return h.stream ? h.stream->temperature_ : h.pressure->temperature_;
}

// The pressure outside the bed that the endpoint holds: the suction or
// discharge pressure of its pump, a valve's pressure, or the pressure a
// boundary without a pump holds the bed end at. Null for a set flow.
const ExpressionParam* OutsidePressure(const Cycle::EndpointHandle& h) {
  IPump* pump = h.pressure ? h.pressure->pump_.get() : nullptr;
  if (auto* s = dynamic_cast<BoundaryStream*>(h.stream)) pump = s->pump_.get();
  if (auto* s = dynamic_cast<PumpBoundaryStream*>(h.stream)) pump = s->pump_.get();
  if (pump && pump->use_pump_) {
    const char* side = KindFor(h) == LineKind::SOURCE ? "suction_pressure" : "discharge_pressure";
    for (const auto& [name, param] : ModelFields(pump))
      if (name == side) return param;
  }
  if (auto* valve = dynamic_cast<ValveBoundaryStream*>(h.stream)) return FinalValue(valve->boundary_value_.get());
  return h.pressure ? FinalValue(h.pressure->pressure_.get()) : nullptr;
}

// The same text, or two numbers of the same value ("1e5" and "100000").
bool SameEntry(const ExpressionParam& a, const ExpressionParam& b) {
  if (a.GetExpr() == b.GetExpr()) return true;
  auto number = [](const std::string& text, double& out) {
    char* end = nullptr;
    out = std::strtod(text.c_str(), &end);
    return end != text.c_str() && *end == '\0';
  };
  double x = 0.0, y = 0.0;
  return number(a.GetExpr(), x) && number(b.GetExpr(), y) && x == y;
}

bool SameEntries(const ExpressionMap& a, const ExpressionMap& b) {
  if (a.size() != b.size()) return false;
  for (const auto& [component, value] : a) {
    const auto it = b.find(component);
    if (it == b.end() || !SameEntry(it->second, value)) return false;
  }
  return true;
}

// "Stream 3", the name a new stream gets.
bool IsDefaultStreamName(const std::string& name) {
  const std::string head = "Stream ";
  return name.compare(0, head.size(), head) == 0 && name.size() > head.size() &&
         name.find_first_not_of("0123456789", head.size()) == std::string::npos;
}

}  // namespace

size_t AddLine(UserData& data, LineKind kind, const std::string& name) {
  data.cycle.EnsureIds();
  const std::vector<std::string> taken = LineNames(data);
  Line line;
  line.kind_ = kind;
  std::string base = name;
  for (size_t n = 1; base.empty(); ++n) {
    const std::string candidate = (kind == LineKind::SOURCE ? "Source " : "Sink ") + std::to_string(n);
    if (std::find(taken.begin(), taken.end(), candidate) == taken.end()) base = candidate;
  }
  line.name_ = UniqueName(taken, base);
  SeedMoleFractions(data, line.mole_fraction_);
  data.cycle.lines_.push_back(std::move(line));
  data.cycle.EnsureIds();
  return data.cycle.lines_.back().id_;
}

bool RemoveLine(UserData& data, size_t line_id, std::string& err) {
  if (!LineOrError(data, line_id, err)) return false;
  for (const auto& h : data.cycle.Endpoints())
    if (h.LineId() == line_id) DropLine(data, h);
  auto& lines = data.cycle.lines_;
  lines.erase(std::remove_if(lines.begin(), lines.end(), [&](const Line& l) { return l.id_ == line_id; }), lines.end());
  return true;
}

bool RenameLine(UserData& data, size_t line_id, const std::string& name, std::string& err) {
  Line* line = LineOrError(data, line_id, err);
  if (!line) return false;
  if (name.empty()) {
    err = "a line needs a name";
    return false;
  }
  const auto taken = LineNames(data, line_id);
  if (std::find(taken.begin(), taken.end(), name) != taken.end()) {
    err = "the cycle already has a line named '" + name + "'";
    return false;
  }
  line->name_ = name;
  return true;
}

bool SetEndpointLine(UserData& data, size_t endpoint_id, size_t line_id, std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  if (line_id == 0) {
    DropLine(data, *h);
    return true;
  }
  const Line* line = LineOrError(data, line_id, err);
  if (!line) return false;
  if (line->kind_ != KindFor(*h)) {
    err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') is an " +
          (KindFor(*h) == LineKind::SOURCE ? "inlet; it needs a source" : "outlet; it needs a sink") + ", and '" +
          line->name_ + "' is a " + LineKindName(line->kind_);
    return false;
  }
  DisconnectPair(data, ConnectionOf(*h));
  TankOf(*h).Deactivate();
  h->LineId() = line_id;
  data.cycle.ApplyLines();
  return true;
}

size_t PruneLines(UserData& data) {
  data.cycle.ApplyLines();
  size_t n = 0;
  for (const auto& h : data.cycle.Endpoints()) {
    if (h.LineId() == 0) continue;
    const Line* line = data.cycle.FindLine(h.LineId());
    if (line && line->kind_ == KindFor(h) && !ConnectionOf(h).IsConnected() && !TankOf(h).IsActive()) continue;
    h.LineId() = 0;
    ++n;
  }
  return n;
}

size_t MakeLinesFromDeck(UserData& data) {
  data.cycle.EnsureIds();
  size_t made = 0;
  std::set<size_t> unnamed;  // the new lines that no stream has named yet
  // The endpoints that name a pressure first, so that a set flow of the same
  // gas joins their line.
  const auto endpoints = data.cycle.Endpoints();
  for (const bool with_pressure : {true, false}) {
    for (const auto& h : endpoints) {
      const ExpressionParam* pressure = OutsidePressure(h);
      if ((pressure != nullptr) != with_pressure || h.LineId() != 0) continue;
      if (ConnectionOf(h).IsConnected() || TankOf(h).IsActive()) continue;
      const LineKind kind = KindFor(h);
      const ExpressionParam& temperature = FinalTemperature(h);
      const ExpressionMap& y = h.stream ? h.stream->mole_fraction : h.pressure->mole_fraction_;
      size_t id = 0;
      for (const Line& l : data.cycle.lines_) {
        if (l.kind_ != kind || !SameEntry(l.temperature_, temperature) || !SameEntries(l.mole_fraction_, y)) continue;
        if (pressure && !SameEntry(l.pressure_, *pressure)) continue;
        id = l.id_;
        break;
      }
      std::string name = h.stream ? h.stream->name_ : h.pressure->name_;
      if (IsDefaultStreamName(name)) name.clear();
      if (id == 0) {
        id = AddLine(data, kind, name);
        if (name.empty()) unnamed.insert(id);
        Line& line = *data.cycle.FindLine(id);
        line.temperature_ = temperature;
        line.mole_fraction_ = y;
        // A set flow names no pressure: take the one at the other end of its
        // bed, else the initial pressure of the bed.
        if (!pressure) {
          const Step& s = *h.step;
          IBoundaryCondition* other = s.top_boundary_condition_.get() == h.boundary ? s.bottom_boundary_condition_.get()
                                                                                    : s.top_boundary_condition_.get();
          if (auto* p = dynamic_cast<PressureBoundaryCondition*>(other)) pressure = FinalValue(p->pressure_.get());
        }
        line.pressure_ = pressure ? *pressure : data.ic.pressure;
        ++made;
      } else if (!name.empty() && unnamed.erase(id)) {
        data.cycle.FindLine(id)->name_ = UniqueName(LineNames(data, id), name);
      }
      h.LineId() = id;
    }
  }
  data.cycle.ApplyLines();
  return made;
}

bool SetPressureBoundaryName(UserData& data, size_t endpoint_id, const std::string& name, std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  if (!h->pressure) {
    err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') is not a pressure boundary";
    return false;
  }
  h->pressure->name_ = name;
  return true;
}

void SyncKpiConfigToComponents(UserData& data) { data.kpi_config.SyncToComponents(data.fluid.components_); }

void PruneKpiConfig(UserData& data) {
  data.cycle.EnsureIds();
  data.kpi_config.Prune(data.cycle.step_list_);
}

void FillDeckGaps(UserData& data) {
  const auto& comps = data.fluid.components_;
  ReconcileMoleFractionMap(data.ic.mole_fraction, comps);
  for (auto& line : data.cycle.lines_) ReconcileMoleFractionMap(line.mole_fraction_, comps);
  for (const auto& h : data.cycle.Endpoints())
    ReconcileMoleFractionMap(h.stream ? h.stream->mole_fraction : h.pressure->mole_fraction_, comps);
  for (const auto& c : comps) {
    data.fluid.adsorbed_heat_capacity_.emplace(c, 0.0);
    data.fluid.gas_heat_capacity_.emplace(c, Fluid::DefaultGasHeatCapacity(c));
  }
  for (auto& [id, ads_const] : data.adsorbent_directory.GetAll()) {
    auto& ads = const_cast<Adsorbent&>(ads_const);
    ads.adsorption_source_.Initialise(data.fluid);
    ads.reaction_source_.Initialise(data.fluid);
  }
  SeedEmptyLayerCompositions(data);
  SyncKpiConfigToComponents(data);
  EnsureObjectIds(data);
  RepairConnections(data);
}

// ---- layers ---------------------------------------------------------------------------------

std::string UniqueName(const std::vector<std::string>& taken, const std::string& base) {
  auto used = [&](const std::string& n) { return std::find(taken.begin(), taken.end(), n) != taken.end(); };
  if (!used(base)) return base;
  for (int n = 2;; ++n) {
    const std::string candidate = base + " " + std::to_string(n);
    if (!used(candidate)) return candidate;
  }
}

LayerID AddLayer(UserData& data, const std::string& name) {
  EnsureObjectIds(data);
  auto& layers = data.bed.layers_;
  std::vector<std::string> taken;
  for (const auto& l : layers.layers_) taken.push_back(l.name_);
  std::string base = name;
  if (base.empty()) {
    // "Layer N", the next free number from the new layer count.
    for (size_t n = layers.layers_.size() + 1;; ++n) {
      base = "Layer " + std::to_string(n);
      if (std::find(taken.begin(), taken.end(), base) == taken.end()) break;
    }
  }
  const LayerID id = layers.Add(UniqueName(taken, base));
  SeedLayerComposition(data, layers.Get(id));
  return id;
}

bool RemoveLayer(UserData& data, LayerID id, std::string& err) {
  if (!LayerOrError(data, id, err)) return false;
  data.bed.layers_.Remove(id);
  for (auto& step : data.cycle.step_list_) step.energy_sources_.erase(id);
  return true;
}

bool MoveLayer(UserData& data, LayerID id, int offset, std::string& err) {
  if (!LayerOrError(data, id, err)) return false;
  if (offset != 1 && offset != -1) {
    err = "a layer moves one place at a time (offset +1 or -1)";
    return false;
  }
  auto& v = data.bed.layers_.layers_;
  const auto it = std::find_if(v.begin(), v.end(), [id](const auto& l) { return l.id_ == id; });
  const auto i = static_cast<std::ptrdiff_t>(it - v.begin());
  const auto j = i + offset;
  if (j < 0 || j >= static_cast<std::ptrdiff_t>(v.size())) {
    err = "layer \"" + it->name_ + "\" is already at the " + (offset > 0 ? "product" : "feed") + " end of the bed";
    return false;
  }
  std::swap(v[static_cast<size_t>(i)], v[static_cast<size_t>(j)]);
  return true;
}

// ---- steps ------------------------------------------------------------------------------------

void SeedMoleFractions(const UserData& data, ExpressionMap& y) {
  const auto& comps = data.fluid.components_;
  ReconcileMoleFractionMap(y, comps);
  double sum = 0.0;
  for (const auto& [c, v] : y) sum += v.Get();
  if (sum == 0.0 && !comps.empty()) y[comps.front()] = 1.0;
}

namespace {

void SeedEndpointsOf(const UserData& data, Step& step) {
  for (IBoundaryCondition* bc : {step.bottom_boundary_condition_.get(), step.top_boundary_condition_.get()}) {
    if (auto* p = dynamic_cast<PressureBoundaryCondition*>(bc)) {
      SeedMoleFractions(data, p->mole_fraction_);
    } else if (auto* f = dynamic_cast<FlowBoundaryCondition*>(bc)) {
      for (auto& s : f->streams_)
        if (s) SeedMoleFractions(data, s->mole_fraction);
    }
  }
}

}  // namespace

size_t AddStep(UserData& data, const std::string& name) {
  auto& steps = data.cycle.step_list_;
  std::vector<std::string> taken;
  for (const auto& s : steps) taken.push_back(s.step_name_);
  std::string base = name;
  if (base.empty()) {
    for (size_t n = steps.size() + 1;; ++n) {
      base = "Step " + std::to_string(n);
      if (std::find(taken.begin(), taken.end(), base) == taken.end()) break;
    }
  }
  Step step;  // a flow inlet with "Stream 1" at the bottom, a constant-pressure outlet at the top
  step.step_name_ = UniqueName(taken, base);
  SeedEndpointsOf(data, step);
  steps.push_back(std::move(step));
  data.cycle.EnsureIds();
  return steps.back().id_;
}

namespace {
template <class F>
void ForEachReaction(UserData& data, F&& f) {
  for (auto& [id, ads_const] : data.adsorbent_directory.GetAll())
    for (auto& r : const_cast<Adsorbent&>(ads_const).reaction_source_.reactions_) f(r);
}
}  // namespace

bool RemoveStep(UserData& data, size_t step_id, std::string& err) {
  const int index = data.cycle.StepIndexById(step_id);
  if (index < 0) {
    err = "no step with ID " + std::to_string(step_id);
    return false;
  }
  data.RemoveStep(static_cast<size_t>(index));
  ForEachReaction(data, [&](Reaction& r) {
    r.steps_.erase(std::remove(r.steps_.begin(), r.steps_.end(), step_id), r.steps_.end());
  });
  AfterEndpointsRemoved(data);
  return true;
}

bool DuplicateStep(UserData& data, size_t step_id, size_t& new_step_id, std::string& err) {
  const int index = data.cycle.StepIndexById(step_id);
  if (index < 0) {
    err = "no step with ID " + std::to_string(step_id);
    return false;
  }
  const size_t at = data.DuplicateStep(static_cast<size_t>(index));
  data.cycle.EnsureIds();
  new_step_id = data.cycle.step_list_[at].id_;
  ForEachReaction(data, [&](Reaction& r) {
    if (std::find(r.steps_.begin(), r.steps_.end(), step_id) != r.steps_.end()) r.steps_.push_back(new_step_id);
  });
  return true;
}

bool MoveStep(UserData& data, size_t step_id, int offset, std::string& err) {
  const int index = data.cycle.StepIndexById(step_id);
  if (index < 0) {
    err = "no step with ID " + std::to_string(step_id);
    return false;
  }
  if (offset != 1 && offset != -1) {
    err = "a step moves one place at a time (offset +1 or -1)";
    return false;
  }
  const int to = index + offset;
  if (to < 0 || to >= static_cast<int>(data.cycle.step_list_.size())) {
    err = "step '" + data.cycle.step_list_[static_cast<size_t>(index)].step_name_ + "' is already the " +
          (offset > 0 ? "last" : "first") + " step";
    return false;
  }
  data.SwapSteps(static_cast<size_t>(index), static_cast<size_t>(to));
  // Connection pair ids follow the order of first appearance (the order a
  // load gives them), so a save after the move loads to the same deck.
  RelinkConnections(data, true);
  return true;
}

// ---- streams ------------------------------------------------------------------------------------

namespace {

std::unique_ptr<IBoundaryStream> MakeStream(BoundaryStreamType kind, BoundaryDirection direction) {
  std::unique_ptr<IBoundaryStream> s = CreateStream(kind);
  if (!s) return s;
  s->SetDirection(direction);
  if (auto* b = dynamic_cast<BoundaryStream*>(s.get())) EnsurePumpMatchesDirection(b->pump_, direction);
  if (auto* p = dynamic_cast<PumpBoundaryStream*>(s.get())) {
    if (EnsurePumpMatchesDirection(p->pump_, direction)) p->pump_->use_pump_ = true;
  }
  return s;
}

}  // namespace

bool AddStream(UserData& data, size_t step_id, BoundaryLocation side, BoundaryStreamType kind, size_t& endpoint_id,
               std::string& err) {
  FlowBoundaryCondition* fbc = FlowEndOrError(data, step_id, side, err);
  if (!fbc) return false;
  auto stream = MakeStream(kind, fbc->direction_);
  if (!stream) {
    err = "unknown stream kind " + std::to_string(static_cast<int>(kind));
    return false;
  }
  std::vector<std::string> taken;
  for (const auto& s : fbc->streams_)
    if (s) taken.push_back(s->name_);
  std::string base;
  for (size_t n = fbc->streams_.size() + 1;; ++n) {
    base = "Stream " + std::to_string(n);
    if (std::find(taken.begin(), taken.end(), base) == taken.end()) break;
  }
  stream->name_ = base;
  SeedMoleFractions(data, stream->mole_fraction);
  IBoundaryStream* raw = stream.get();
  fbc->streams_.push_back(std::move(stream));
  data.cycle.EnsureIds();
  endpoint_id = raw->endpoint_id_;
  return true;
}

bool RemoveStream(UserData& data, size_t step_id, BoundaryLocation side, size_t index, std::string& err) {
  FlowBoundaryCondition* fbc = FlowEndOrError(data, step_id, side, err);
  if (!fbc) return false;
  if (index >= fbc->streams_.size()) {
    err = std::string("the ") + SideName(side) + " of step ID " + std::to_string(step_id) + " has no stream " +
          std::to_string(index);
    return false;
  }
  data.cycle.RemoveStream(*fbc, index);
  AfterEndpointsRemoved(data);
  return true;
}

// ---- kind switches -------------------------------------------------------------------------------

namespace {

// Replace a model held in a unique_ptr by `fresh`, carrying over the shared
// parameters (both bound through ModelFields).
template <class Ptr, class New>
void SwitchModel(Ptr& slot, New fresh, ModelFamily family, std::size_t old_kind, std::size_t new_kind) {
  const KindDescriptor* from = KindAt(family, old_kind);
  const KindDescriptor* to = KindAt(family, new_kind);
  if (slot && fresh && from && to) CarryOverParameters(*from, ModelFields(slot.get()), *to, ModelFields(fresh.get()));
  slot = std::move(fresh);
}

bool BadKind(std::string& err, const char* family, int value) {
  err = std::string("unknown ") + family + " kind " + std::to_string(value);
  return false;
}

// The rate-coefficient descriptor as the given rate model reads it (the LDF2
// rate constant has another unit).
KindDescriptor CoefficientKind(MassTransferCoefficientType kind, MassTransferModelType rate) {
  KindDescriptor d = *KindAt(ModelFamily::RateCoefficient, static_cast<std::size_t>(kind));
  if (rate == MassTransferModelType::LDF2)
    for (auto& p : d.parameters) p = Ldf2RateConstant(p);
  return d;
}

}  // namespace

bool SetIsothermKind(UserData& data, AdsorbentID adsorbent, const std::string& component, IsothermType kind,
                     std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, adsorbent, err);
  if (!ads || !HasComponent(data, component, err)) return false;
  if (static_cast<std::size_t>(kind) >= IsothermKindDescriptors().size() || !IsSupportedIsothermKind(kind))
    return BadKind(err, "isotherm", static_cast<int>(kind));
  auto& src = ads->adsorption_source_;
  auto it = src.IsothermMap().find(component);
  if (it != src.IsothermMap().end() && it->second == kind) return true;

  // The component's current parameters, kept by value: the old isotherm drops
  // the component when it switches.
  std::vector<std::pair<std::string, ExpressionParam>> saved;
  IsothermType old_kind = IsothermType::INERT;
  if (it != src.IsothermMap().end()) {
    old_kind = it->second;
    for (const auto& [name, p] : IsothermFields(src.GetIsotherm(component).get(), component))
      saved.emplace_back(name, *p);
  }
  src.AssignIsotherm({component}, kind);

  ModelFieldList from;
  for (auto& [name, p] : saved) from.emplace_back(name, &p);
  CarryOverParameters(IsothermKind(old_kind), from, IsothermKind(kind),
                      IsothermFields(src.GetIsotherm(component).get(), component));
  return true;
}

namespace {

// Applies a coefficient preset to one site's coefficient model, as a kind
// switch did before the generic model: the parameters the new preset shows
// (under its kind's names) take its defaults, except those the old preset
// shared with it (same name and unit, the rate model's unit for k); the
// parameters it does not show keep their stored values. `fresh` is the new
// preset's model with its defaults. series_resistance (custom) keeps a generic
// site as it is (switches, mode and values), except that the lumped k takes
// its default when the rate model changes order (its unit changes).
void ApplyCoefficientPreset(std::unique_ptr<IMassTransferCoefficientModel>& site,
                            std::unique_ptr<IMassTransferCoefficientModel> fresh, MassTransferModelType old_rate,
                            MassTransferCoefficientType coefficient_kind, MassTransferModelType rate_kind) {
  using T = MassTransferCoefficientType;
  const bool ldf2_old = old_rate == MassTransferModelType::LDF2, ldf2_new = rate_kind == MassTransferModelType::LDF2;
  auto* g_new = dynamic_cast<MassTransferCoefficientSeriesResistance*>(fresh.get());
  if (coefficient_kind == T::SERIES_RESISTANCE && site) {
    if (auto* g_old = dynamic_cast<MassTransferCoefficientSeriesResistance*>(site.get())) {
      if (ldf2_old != ldf2_new && g_new) g_old->k_ = g_new->k_;
      return;
    }
  }
  if (site && g_new) {
    if (auto* g_old = dynamic_cast<MassTransferCoefficientSeriesResistance*>(site.get())) {
      // Hidden parameters: the stored values. Shown ones and those the preset
      // fixes: the preset's.
      std::vector<const ExpressionParam*> fixed;
      for (const auto& [name, p] : PresetFields(fresh.get(), coefficient_kind)) fixed.push_back(p);
      if (coefficient_kind == T::CONSTANT) fixed.push_back(&g_new->activation_energy_);
      if (coefficient_kind == T::HAYNES_1973) {
        fixed.push_back(&g_new->film_resistance_factor_);
        fixed.push_back(&g_new->molecular_diffusion_coefficient_);
      }
      const ModelFieldList from_all = ResistanceFields(g_old);
      const ModelFieldList to_all = ResistanceFields(g_new);
      for (std::size_t i = 0; i < to_all.size() && i < from_all.size(); ++i)
        if (std::find(fixed.begin(), fixed.end(), to_all[i].second) == fixed.end()) *to_all[i].second = *from_all[i].second;
    }
  }
  if (site) {
    const T old_preset = CoefficientPreset(site.get());
    const KindDescriptor from = CoefficientKind(old_preset, old_rate);
    const KindDescriptor to = CoefficientKind(coefficient_kind, rate_kind);
    CarryOverParameters(from, PresetFields(site.get(), old_preset), to, PresetFields(fresh.get(), coefficient_kind));
  }
  site = std::move(fresh);
}

MassTransferCoefficientSeriesResistance* ResistanceSite(UserData& data, AdsorbentID adsorbent,
                                                        const std::string& component, MassTransferSite site,
                                                        std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, adsorbent, err);
  if (!ads || !HasComponent(data, component, err)) return nullptr;
  auto& models = ads->adsorption_source_.mass_transfer_models_;
  auto it = models.find(component);
  if (it == models.end() || !it->second) {
    err = "component '" + component + "' has no mass-transfer model";
    return nullptr;
  }
  IMassTransferModel& rate = *it->second;
  std::unique_ptr<IMassTransferCoefficientModel>* slot = &rate.mtc_model_;
  if (site == MassTransferSite::Slow) {
    auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(&rate);
    if (!dual) {
      err = "the mass-transfer model of '" + component + "' has no slow site (only dual_rate_ldf has one)";
      return nullptr;
    }
    slot = &dual->slow_mtc_model_;
  }
  if (!*slot) *slot = CreateMassTransferCoefficientModel(MassTransferCoefficientType::CONSTANT);
  *slot = ToResistances(std::move(*slot));
  auto* g = dynamic_cast<MassTransferCoefficientSeriesResistance*>(slot->get());
  if (!g) err = "the coefficient model of '" + component + "' is not a resistance model";
  return g;
}

}  // namespace

bool SetMassTransferKind(UserData& data, AdsorbentID adsorbent, const std::string& component,
                         MassTransferModelType rate_kind, MassTransferCoefficientType coefficient_kind,
                         std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, adsorbent, err);
  if (!ads || !HasComponent(data, component, err)) return false;
  if (!KindAt(ModelFamily::RateModel, static_cast<std::size_t>(rate_kind)))
    return BadKind(err, "rate model", static_cast<int>(rate_kind));
  if (!KindAt(ModelFamily::RateCoefficient, static_cast<std::size_t>(coefficient_kind)))
    return BadKind(err, "rate coefficient", static_cast<int>(coefficient_kind));
  auto& slot = ads->adsorption_source_.mass_transfer_models_[component];
  if (!slot) slot = std::make_unique<LinearDrivingForce>();
  const MassTransferModelType old_rate = slot->GetModelType();
  std::unique_ptr<IMassTransferCoefficientModel> old_coeff = std::move(slot->mtc_model_);
  std::unique_ptr<IMassTransferCoefficientModel> old_slow;
  if (auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(slot.get())) old_slow = std::move(dual->slow_mtc_model_);
  if (old_rate != rate_kind) slot = CreateMassTransferModel(rate_kind);
  auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(slot.get());

  if (old_coeff && CoefficientPreset(old_coeff.get()) == coefficient_kind && old_rate == rate_kind) {
    slot->mtc_model_ = std::move(old_coeff);
    if (dual) dual->slow_mtc_model_ = std::move(old_slow);
    if (dual) dual->SyncSlowSite();
    return true;
  }
  // The coefficient kind is a preset of the generic model (mass_transfer_model.h).
  slot->mtc_model_ = std::move(old_coeff);
  ApplyCoefficientPreset(slot->mtc_model_, CreateMassTransferCoefficientModel(coefficient_kind), old_rate,
                         coefficient_kind, rate_kind);
  // A dual-rate model's slow site takes the preset too: a new dual-rate model
  // starts with the slow site a copy of the fast one (so it behaves as the LDF
  // until split or the slow coefficient changes); an existing one keeps the
  // slow-site values the old and new presets share, the rest from the fast
  // site. After that the two sites' switches are independent.
  if (dual) {
    dual->slow_mtc_model_.reset();
    if (old_rate == rate_kind && old_slow) {
      dual->SyncSlowSite();  // a copy of the new fast site
      auto fresh = std::move(dual->slow_mtc_model_);
      dual->slow_mtc_model_ = std::move(old_slow);
      ApplyCoefficientPreset(dual->slow_mtc_model_, std::move(fresh), old_rate, coefficient_kind, rate_kind);
    } else {
      dual->SyncSlowSite();
    }
  }
  return true;
}

bool SetMassTransferResistance(UserData& data, AdsorbentID adsorbent, const std::string& component,
                               MassTransferSite site, const std::string& tag, bool on, std::string& err) {
  MassTransferCoefficientSeriesResistance* g = ResistanceSite(data, adsorbent, component, site, err);
  return g && g->SetResistance(tag, on, err);
}

bool SetCapacityFactorMode(UserData& data, AdsorbentID adsorbent, const std::string& component, MassTransferSite site,
                           CapacityFactorMode mode, std::string& err) {
  MassTransferCoefficientSeriesResistance* g = ResistanceSite(data, adsorbent, component, site, err);
  if (!g) return false;
  if (static_cast<int>(mode) < 0 || mode > CapacityFactorMode::SECANT)
    return BadKind(err, "capacity-factor mode", static_cast<int>(mode));
  g->SetCapacityMode(mode);
  return true;
}

bool SetDispersionKind(UserData& data, LayerID layer, AxialDispersionType kind, std::string& err) {
  MixedAdsorbentLayer* l = LayerOrError(data, layer, err);
  if (!l) return false;
  auto fresh = CreateAxialDispersionModel(kind);
  if (!fresh) return BadKind(err, "dispersion", static_cast<int>(kind));
  auto& slot = l->equations_.dispersion_model_;
  if (slot && slot->GetModelType() == kind) return true;
  SwitchModel(slot, std::move(fresh), ModelFamily::Dispersion,
              slot ? static_cast<std::size_t>(slot->GetModelType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

bool SetParticleShape(UserData& data, LayerID layer, const std::string& shape, std::string& err) {
  MixedAdsorbentLayer* l = LayerOrError(data, layer, err);
  if (!l) return false;
  const auto& tags = ParticleShapeKinds();
  for (std::size_t i = 0; i < tags.size(); ++i) {
    if (tags[i] != shape) continue;
    l->particle_shape_ = static_cast<ParticleShape>(static_cast<int>(i));
    return true;
  }
  std::string valid;
  for (const auto& t : tags) valid += (valid.empty() ? "" : ", ") + t;
  err = "unknown particle shape '" + shape + "'; one of: " + valid;
  return false;
}

bool SetHeatDispersionKind(UserData& data, LayerID layer, AxialHeatDispersionType kind, std::string& err) {
  MixedAdsorbentLayer* l = LayerOrError(data, layer, err);
  if (!l) return false;
  auto fresh = CreateAxialHeatDispersionModel(kind);
  if (!fresh) return BadKind(err, "heat dispersion", static_cast<int>(kind));
  auto& slot = l->equations_.heat_dispersion_model_;
  if (slot && slot->GetModelType() == kind) return true;
  SwitchModel(slot, std::move(fresh), ModelFamily::HeatDispersion,
              slot ? static_cast<std::size_t>(slot->GetModelType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

bool SetInternalHeatTransferKind(UserData& data, LayerID layer, InternalHeatTransferType kind, std::string& err) {
  MixedAdsorbentLayer* l = LayerOrError(data, layer, err);
  if (!l) return false;
  auto fresh = CreateInternalHeatTransferModel(kind);
  if (!fresh) return BadKind(err, "internal heat transfer", static_cast<int>(kind));
  auto& slot = l->equations_.internal_heat_transfer_model_;
  if (slot && slot->GetModelType() == kind) return true;
  SwitchModel(slot, std::move(fresh), ModelFamily::InternalHeatTransfer,
              slot ? static_cast<std::size_t>(slot->GetModelType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

bool SetExternalHeatTransferKind(UserData& data, LayerID layer, ExternalHeatTransferType kind, std::string& err) {
  MixedAdsorbentLayer* l = LayerOrError(data, layer, err);
  if (!l) return false;
  auto fresh = CreateExternalHeatTransferModel(kind);
  if (!fresh) return BadKind(err, "external heat transfer", static_cast<int>(kind));
  auto& slot = l->equations_.external_heat_transfer_model_;
  if (slot && slot->GetModelType() == kind) return true;
  SwitchModel(slot, std::move(fresh), ModelFamily::ExternalHeatTransfer,
              slot ? static_cast<std::size_t>(slot->GetModelType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

bool SetParticleHeatTransferKind(UserData& data, ParticleHeatTransferType kind, std::string& err) {
  auto fresh = CreateParticleHeatTransferModel(kind);
  if (!fresh) return BadKind(err, "particle heat transfer", static_cast<int>(kind));
  auto& slot = data.bed.equations_.particle_heat_transfer_model_;
  if (slot && slot->GetModelType() == kind) return true;
  SwitchModel(slot, std::move(fresh), ModelFamily::ParticleHeatTransfer,
              slot ? static_cast<std::size_t>(slot->GetModelType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

namespace {

// The inlet state of an end (a pressure boundary, or the first stream of a
// flow boundary), moved out of it.
InletState TakeInlet(IBoundaryCondition* bc) {
  InletState s;
  if (auto* p = dynamic_cast<PressureBoundaryCondition*>(bc)) {
    s.y = p->mole_fraction_;
    s.temperature = p->temperature_;
    s.temperature_profile = std::move(p->temperature_profile_);
    s.line = p->line_id_;
    s.set = true;
  } else if (auto* f = dynamic_cast<FlowBoundaryCondition*>(bc)) {
    if (!f->streams_.empty() && f->streams_.front()) {
      auto& st = *f->streams_.front();
      s.y = st.mole_fraction;
      s.temperature = st.temperature_;
      s.temperature_profile = std::move(st.temperature_profile_);
      s.line = st.line_id_;
      s.set = true;
    }
  }
  return s;
}

}  // namespace

bool SetBoundaryConditionKind(UserData& data, size_t step_id, BoundaryLocation side, BoundaryType kind,
                              std::string& err) {
  Step* step = StepOrError(data, step_id, err);
  if (!step) return false;
  std::shared_ptr<IBoundaryCondition> fresh = CreateBoundaryCondition(kind);
  if (!fresh) return BadKind(err, "boundary", static_cast<int>(kind));
  auto& slot = EndOf(*step, side);
  if (slot && slot->GetType() == kind) return true;

  const BoundaryDirection direction = slot ? slot->direction_ : BoundaryDirection::OUTLET;
  if (slot) DisconnectBoundary(data, slot.get());
  InletState inlet = TakeInlet(slot.get());
  fresh->location_ = side;
  if (kind != BoundaryType::CLOSED) fresh->direction_ = direction;
  if (auto* p = dynamic_cast<PressureBoundaryCondition*>(fresh.get())) {
    if (inlet.set) {
      p->mole_fraction_ = std::move(inlet.y);
      p->temperature_ = inlet.temperature;
      p->temperature_profile_ = std::move(inlet.temperature_profile);
      p->line_id_ = inlet.line;
    }
    SeedMoleFractions(data, p->mole_fraction_);
  } else if (auto* f = dynamic_cast<FlowBoundaryCondition*>(fresh.get())) {
    auto stream = MakeStream(BoundaryStreamType::NONE, f->direction_);
    stream->name_ = "Stream 1";
    if (inlet.set) {
      stream->mole_fraction = std::move(inlet.y);
      stream->temperature_ = inlet.temperature;
      stream->temperature_profile_ = std::move(inlet.temperature_profile);
      stream->line_id_ = inlet.line;
    }
    SeedMoleFractions(data, stream->mole_fraction);
    f->streams_.push_back(std::move(stream));
  }
  slot = std::move(fresh);
  AfterEndpointsRemoved(data);
  return true;
}

bool SetStreamKind(UserData& data, size_t step_id, BoundaryLocation side, size_t index, BoundaryStreamType kind,
                   std::string& err) {
  FlowBoundaryCondition* fbc = FlowEndOrError(data, step_id, side, err);
  if (!fbc) return false;
  if (index >= fbc->streams_.size() || !fbc->streams_[index]) {
    err = std::string("the ") + SideName(side) + " of step ID " + std::to_string(step_id) + " has no stream " +
          std::to_string(index);
    return false;
  }
  auto& slot = fbc->streams_[index];
  if (slot->GetType() == kind) return true;
  auto fresh = MakeStream(kind, fbc->direction_);
  if (!fresh) return BadKind(err, "stream", static_cast<int>(kind));
  fresh->name_ = slot->name_;
  fresh->temperature_ = slot->temperature_;
  fresh->temperature_profile_ = std::move(slot->temperature_profile_);
  fresh->mole_fraction = slot->mole_fraction;
  fresh->buffer_tank_ = slot->buffer_tank_;
  fresh->line_id_ = slot->line_id_;
  // The tank's pressure cap acts on a set-flow inlet only: a valve or pump
  // sets its own flow.
  if (kind != BoundaryStreamType::NONE) fresh->buffer_tank_.max_pressure_ = 0.0;
  // The pump moves between a set-flow stream and a pump stream.
  std::unique_ptr<IPump>* old_pump = nullptr;
  if (auto* b = dynamic_cast<BoundaryStream*>(slot.get())) old_pump = &b->pump_;
  if (auto* p = dynamic_cast<PumpBoundaryStream*>(slot.get())) old_pump = &p->pump_;
  if (old_pump && *old_pump) {
    if (auto* b = dynamic_cast<BoundaryStream*>(fresh.get())) b->pump_ = std::move(*old_pump);
    if (auto* p = dynamic_cast<PumpBoundaryStream*>(fresh.get())) {
      p->pump_ = std::move(*old_pump);
      p->pump_->use_pump_ = true;  // a pump stream is driven by its pump
    }
  }
  data.cycle.ReplaceStream(slot, std::move(fresh));  // keeps the endpoint ID, drops the connection
  AfterEndpointsRemoved(data);
  return true;
}

namespace {

// Carry a profile's parameters to a fresh profile: by name and unit, a
// constant's value <-> a ramp's end, and use_step_time between ramps.
// `values_too` false keeps only the parameters that are not the profiled
// quantity (the flow kind changed, so its values mean something else).
void CarryProfile(IBoundaryValue* from, IBoundaryValue* to, bool values_too) {
  if (!from || !to) return;
  const KindDescriptor* fk = KindAt(ModelFamily::Profile, static_cast<std::size_t>(from->GetType()));
  const KindDescriptor* tk = KindAt(ModelFamily::Profile, static_cast<std::size_t>(to->GetType()));
  if (!fk || !tk) return;
  ModelFieldList f = ModelFields(from), t = ModelFields(to);
  auto rename = [](ModelFieldList& l, const char* a, const char* b) {
    for (auto& [n, p] : l)
      if (n == a) n = b;
  };
  // A constant's value is the value a ramp settles at: its end.
  if (from->GetType() == BoundaryValueType::CONSTANT) rename(f, "value", "end");
  if (to->GetType() == BoundaryValueType::CONSTANT) rename(t, "value", "end");
  KindDescriptor fd = *fk, td = *tk;
  for (auto* d : {&fd, &td})
    for (auto& p : d->parameters) {
      if (p.name == "value") p.name = "end";
      if (!values_too && p.unit == kProfileQuantityUnit) p.name = "#" + p.name;  // never matches
    }
  CarryOverParameters(fd, f, td, t);
  auto use_step_time = [](IBoundaryValue* v) -> bool* {
    if (auto* x = dynamic_cast<LinearBoundaryValue*>(v)) return &x->use_step_time_;
    if (auto* x = dynamic_cast<ExponentialBoundaryValue*>(v)) return &x->use_step_time_;
    if (auto* x = dynamic_cast<LogLinearBoundaryValue*>(v)) return &x->use_step_time_;
    return nullptr;
  };
  if (bool* a = use_step_time(from))
    if (bool* b = use_step_time(to)) *b = *a;
}

}  // namespace

bool SetFlowKind(UserData& data, size_t endpoint_id, FlowType kind, std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  auto* s = dynamic_cast<BoundaryStream*>(h->stream);
  if (!s) {
    err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') is not a set-flow stream";
    return false;
  }
  auto fresh = CreateFlowBoundaryValue(kind);
  if (!fresh) return BadKind(err, "flow", static_cast<int>(kind));
  if (s->boundary_flow_ && s->boundary_flow_->GetType() == kind) return true;
  IBoundaryValue* old_profile = s->boundary_flow_ ? s->boundary_flow_->profile_.get() : nullptr;
  if (old_profile && old_profile->GetType() != BoundaryValueType::CONSTANT) {
    auto ramp = CreateBoundaryValue(old_profile->GetType());
    CarryProfile(old_profile, ramp.get(), false);
    fresh->profile_ = std::move(ramp);
  }
  s->boundary_flow_ = std::move(fresh);
  return true;
}

bool SetProfileKind(UserData& data, size_t endpoint_id, ProfileTarget target, BoundaryValueType kind,
                    std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  if (!KindAt(ModelFamily::Profile, static_cast<std::size_t>(kind))) return BadKind(err, "profile", static_cast<int>(kind));
  auto refuse = [&](const char* what) {
    err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') has no " + what;
    return false;
  };
  if (target == ProfileTarget::Temperature) {
    ExpressionParam& constant = h->stream ? h->stream->temperature_ : h->pressure->temperature_;
    auto& slot = h->stream ? h->stream->temperature_profile_ : h->pressure->temperature_profile_;
    if (InletTemperatureProfileType(slot.get()) == kind) return true;
    if (kind == BoundaryValueType::CONSTANT) {
      slot.reset();  // the constant is the endpoint's temperature
      return true;
    }
    const Step& step = *h->step;
    auto fresh = CreateInletTemperatureProfile(kind, constant.Get(), step.step_time_.Get());
    if (!fresh) fresh = CreateBoundaryValue(kind);
    if (slot) CarryProfile(slot.get(), fresh.get(), true);
    slot = std::move(fresh);
    return true;
  }
  std::unique_ptr<IBoundaryValue>* slot = nullptr;
  if (target == ProfileTarget::Pressure) {
    if (h->pressure) slot = &h->pressure->pressure_;
    else if (auto* v = dynamic_cast<ValveBoundaryStream*>(h->stream)) slot = &v->boundary_value_;
    else if (auto* p = dynamic_cast<PumpBoundaryStream*>(h->stream)) slot = &p->setpoint_;
    else return refuse("pressure profile (it is not a pressure boundary, a valve stream or a pump stream)");
  } else {
    auto* s = dynamic_cast<BoundaryStream*>(h->stream);
    if (!s || !s->boundary_flow_) return refuse("flow profile (it is not a set-flow stream)");
    slot = &s->boundary_flow_->profile_;
  }
  if (*slot && (*slot)->GetType() == kind) return true;
  auto fresh = CreateBoundaryValue(kind);
  CarryProfile(slot->get(), fresh.get(), true);
  *slot = std::move(fresh);
  return true;
}

bool SetHeatingMediumProfileKind(UserData& data, size_t step_id, BoundaryValueType kind, std::string& err) {
  Step* step = StepOrError(data, step_id, err);
  if (!step) return false;
  if (!KindAt(ModelFamily::Profile, static_cast<std::size_t>(kind))) return BadKind(err, "profile", static_cast<int>(kind));
  HeatingMedium& m = step->heating_medium_;
  if (!m.enabled_) {
    err = "step " + std::to_string(step_id) + " ('" + step->step_name_ + "') has no heating medium (it is not enabled)";
    return false;
  }
  if (InletTemperatureProfileType(m.temperature_profile_.get()) == kind) return true;
  if (kind == BoundaryValueType::CONSTANT) {
    m.temperature_profile_.reset();  // the constant is the medium's temperature
    return true;
  }
  auto fresh = CreateInletTemperatureProfile(kind, m.temperature_.Get(), step->step_time_.Get());
  if (!fresh) fresh = CreateBoundaryValue(kind);
  if (m.temperature_profile_) CarryProfile(m.temperature_profile_.get(), fresh.get(), true);
  m.temperature_profile_ = std::move(fresh);
  return true;
}

namespace {

// The pump slot of an endpoint, or nullptr with err.
std::unique_ptr<IPump>* PumpSlot(const Cycle::EndpointHandle& h, size_t endpoint_id, std::string& err) {
  if (h.pressure) return &h.pressure->pump_;
  if (auto* b = dynamic_cast<BoundaryStream*>(h.stream)) return &b->pump_;
  if (auto* p = dynamic_cast<PumpBoundaryStream*>(h.stream)) return &p->pump_;
  err = "endpoint " + std::to_string(endpoint_id) + " ('" + h.log_name + "') is a valve stream, which has no pump";
  return nullptr;
}

}  // namespace

bool SetPumpKind(UserData& data, size_t endpoint_id, std::size_t pump_kind, std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  if (!KindAt(ModelFamily::Pump, pump_kind)) return BadKind(err, "pump", static_cast<int>(pump_kind));
  std::unique_ptr<IPump>* slot = PumpSlot(*h, endpoint_id, err);
  if (!slot) return false;
  const bool pump_stream = dynamic_cast<PumpBoundaryStream*>(h->stream) != nullptr;
  if (pump_kind == 0) {
    if (pump_stream) {
      err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name +
            "') is a pump-driven stream, which always has a pump";
      return false;
    }
    if (*slot) (*slot)->use_pump_ = false;
    return true;
  }
  const auto type = static_cast<PumpType>(pump_kind - 1);
  if (*slot && (*slot)->GetType() == type) {
    (*slot)->use_pump_ = true;
    return true;
  }
  auto fresh = CreatePump(type);
  if (*slot) {
    IPump& old = **slot;
    fresh->poly_index_ = old.poly_index_;
    fresh->energy_eq_ = std::move(old.energy_eq_);
    fresh->efficiency_model_ = std::move(old.efficiency_model_);
    CarryOverParameters(*KindAt(ModelFamily::Pump, static_cast<std::size_t>(old.GetType()) + 1), ModelFields(&old),
                        *KindAt(ModelFamily::Pump, pump_kind), ModelFields(fresh.get()));
  }
  if (!fresh->energy_eq_) fresh->energy_eq_ = CreateCompressorEnergyModel(CompressorEnergyType::ISOTHERMAL);
  if (!fresh->efficiency_model_) fresh->efficiency_model_ = CreatePumpEfficiencyModel(PumpEfficiencyType::CONSTANT);
  fresh->use_pump_ = true;
  *slot = std::move(fresh);
  return true;
}

bool SetPumpEfficiencyKind(UserData& data, size_t endpoint_id, PumpEfficiencyType kind, std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  std::unique_ptr<IPump>* slot = PumpSlot(*h, endpoint_id, err);
  if (!slot) return false;
  if (!*slot) {
    err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') has no pump; set one first";
    return false;
  }
  auto fresh = CreatePumpEfficiencyModel(kind);
  if (!fresh) return BadKind(err, "pump efficiency", static_cast<int>(kind));
  auto& eff = (*slot)->efficiency_model_;
  if (eff && eff->GetType() == kind) return true;
  SwitchModel(eff, std::move(fresh), ModelFamily::PumpEfficiency,
              eff ? static_cast<std::size_t>(eff->GetType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

bool SetPumpPowerKind(UserData& data, size_t endpoint_id, PumpPowerType kind, std::string& err) {
  auto h = EndpointOrError(data, endpoint_id, err);
  if (!h) return false;
  auto* p = dynamic_cast<PumpBoundaryStream*>(h->stream);
  if (!p) {
    err = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') is not a pump-driven stream";
    return false;
  }
  auto fresh = CreatePumpPowerModel(kind);
  if (!fresh) return BadKind(err, "pump power", static_cast<int>(kind));
  if (p->power_ && p->power_->GetType() == kind) return true;
  SwitchModel(p->power_, std::move(fresh), ModelFamily::PumpPower,
              p->power_ ? static_cast<std::size_t>(p->power_->GetType()) : 0, static_cast<std::size_t>(kind));
  return true;
}

// ---- reactions -------------------------------------------------------------------------

namespace {

Reaction* ReactionOrError(UserData& data, AdsorbentID solid, ReactionID reaction, std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, solid, err);
  if (!ads) return nullptr;
  Reaction* r = ads->reaction_source_.Find(reaction);
  if (!r) err = "no reaction with ID " + std::to_string(reaction) + " on adsorbent '" + ads->name_ + "'";
  return r;
}

LhhwRate* LhhwOrError(Reaction& r, std::string& err) {
  auto* l = dynamic_cast<LhhwRate*>(r.rate_.get());
  if (!l) err = "reaction '" + r.name_ + "' does not use the lhhw rate kind";
  return l;
}

bool HasDenominator(const Reaction& r, const LhhwRate& l, size_t k, std::string& err) {
  if (k >= 1 && k <= l.denominators_.size()) return true;
  err = "reaction '" + r.name_ + "' has no denominator " + std::to_string(k) + " (it has " +
        std::to_string(l.denominators_.size()) + ")";
  return false;
}

// The per-component orders of a rate (none for the expression kind).
std::map<std::string, ExpressionParam>* RateOrders(IReactionRate* rate) {
  if (auto* p = dynamic_cast<PowerLawRate*>(rate)) return &p->order_;
  if (auto* p = dynamic_cast<ReversiblePowerLawRate*>(rate)) return &p->order_;
  if (auto* p = dynamic_cast<LhhwRate*>(rate)) return &p->order_;
  return nullptr;
}

std::vector<std::string> ReactionNames(const Adsorbent& ads, ReactionID except = 0) {
  std::vector<std::string> out;
  for (const auto& r : ads.reaction_source_.reactions_)
    if (r.id_ != except) out.push_back(r.name_);  // IDs start at 1: 0 excepts none
  return out;
}

// Runs a builder call whose input the cascade has already checked; a throw is
// reported in err, never propagated (the builder checks before it changes
// anything).
template <class Fn>
bool RunBuilder(std::string& err, Fn fn) {
  try {
    fn();
    return true;
  } catch (const std::exception& e) {
    err = e.what();
    return false;
  }
}

}  // namespace

bool AddReaction(UserData& data, AdsorbentID solid, const std::string& name, ReactionRateType kind,
                 ReactionID& reaction_id, std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, solid, err);
  if (!ads) return false;
  if (static_cast<std::size_t>(kind) >= kAllReactionRateKinds.size())
    return BadKind(err, "reaction rate", static_cast<int>(kind));
  const std::string base =
      name.empty() ? "Reaction " + std::to_string(ads->reaction_source_.reactions_.size() + 1) : name;
  const std::string unique = UniqueName(ReactionNames(*ads), base);
  return RunBuilder(err, [&] { reaction_id = build::AddReaction(data, solid, unique, {}, ReactionRateKindString(kind)); });
}

bool RemoveReaction(UserData& data, AdsorbentID solid, ReactionID reaction, std::string& err) {
  if (!ReactionOrError(data, solid, reaction, err)) return false;
  return RunBuilder(err, [&] { build::RemoveReaction(data, solid, reaction); });
}

bool SetReactionStepScope(UserData& data, AdsorbentID solid, ReactionID reaction, StepScope scope,
                          std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  if (scope != StepScope::All && scope != StepScope::Listed)
    return BadKind(err, "reaction step scope", static_cast<int>(scope));
  if (scope == StepScope::All) {
    r->steps_.clear();
  } else if (r->step_scope_ == StepScope::All) {
    // All -> Listed lists every step, so the run does not change.
    r->steps_.clear();
    for (const auto& step : data.cycle.step_list_) r->steps_.push_back(step.id_);
  }
  r->step_scope_ = scope;
  return true;
}

bool SetReactionStepActive(UserData& data, AdsorbentID solid, ReactionID reaction, size_t step_id, bool active,
                           std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  if (data.cycle.StepIndexById(step_id) < 0) {
    err = "no step with ID " + std::to_string(step_id);
    return false;
  }
  // From All the list starts as every step, so only the one step changes.
  if (r->step_scope_ == StepScope::All) {
    r->steps_.clear();
    for (const auto& step : data.cycle.step_list_) r->steps_.push_back(step.id_);
    r->step_scope_ = StepScope::Listed;
  }
  auto it = std::find(r->steps_.begin(), r->steps_.end(), step_id);
  if (active && it == r->steps_.end()) r->steps_.push_back(step_id);
  if (!active && it != r->steps_.end()) r->steps_.erase(it);
  return true;
}

bool RenameReaction(UserData& data, AdsorbentID solid, ReactionID reaction, const std::string& name,
                    std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  if (name.empty()) {
    err = "a reaction needs a name";
    return false;
  }
  if (name == r->name_) return true;
  const Adsorbent& ads = data.adsorbent_directory.Get(solid);
  const auto taken = ReactionNames(ads, reaction);
  if (std::find(taken.begin(), taken.end(), name) != taken.end()) {
    err = "adsorbent '" + ads.name_ + "' already has a reaction named '" + name + "'";
    return false;
  }
  r->name_ = name;
  return true;
}

bool SetReactionKind(UserData& data, AdsorbentID solid, ReactionID reaction, ReactionRateType kind,
                     std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  if (static_cast<std::size_t>(kind) >= kAllReactionRateKinds.size())
    return BadKind(err, "reaction rate", static_cast<int>(kind));
  if (r->rate_ && r->rate_->GetType() == kind) return true;
  return RunBuilder(err, [&] {
    build::SetReactionKind(data, solid, reaction, ReactionRateKindString(kind));
    data.adsorbent_directory.Get(solid).reaction_source_.SyncReferenceCapacities();
  });
}

bool SetStoichiometricCoefficient(UserData& data, AdsorbentID solid, ReactionID reaction,
                                  const std::string& component, double coefficient, std::string& err, Phase phase) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r || !HasComponent(data, component, err)) return false;
  if (phase != Phase::Gas && phase != Phase::Adsorbed) return BadKind(err, "phase", static_cast<int>(phase));
  const std::string key = SpeciesKey(component, phase);
  if (!std::isfinite(coefficient)) {
    err = "the coefficient of " + key + " is not finite";
    return false;
  }
  if (phase == Phase::Adsorbed && coefficient != 0.0 && r->effectiveness_.mode_ != EffectivenessMode::Constant) {
    err = "reaction '" + r->name_ + "' uses the " +
          (r->effectiveness_.mode_ == EffectivenessMode::DustyGas ? "dusty-gas" : "Thiele") +
          " effectiveness, which has no meaning for an adsorbed species; set its effectiveness to constant first";
    return false;
  }
  std::map<std::string, double> nu = r->nu_;
  auto it = nu.find(key);
  const bool had = it != nu.end();
  if (coefficient == 0.0 ? !had : (had && it->second == coefficient)) return true;
  auto* orders = RateOrders(r->rate_.get());
  if (coefficient == 0.0) {
    nu.erase(key);
  } else {
    // A new entry takes the default order, not a stale one the rate kept.
    if (!had && orders) orders->erase(key);
    nu[key] = coefficient;
  }
  // Not build::SetReactionStoichiometry: it checks every entry, and an
  // imported solid may keep entries of components the deck lacks.
  r->SetStoichiometry(nu);
  if (coefficient == 0.0 && orders) orders->erase(key);
  if (r->effectiveness_.key_component_ == key && !(coefficient < 0.0)) r->effectiveness_.key_component_.clear();
  // Seed (or prune) the reference capacities of the solid's adsorbed species.
  data.adsorbent_directory.Get(solid).reaction_source_.SyncReferenceCapacities();
  return true;
}

bool SetReactionBasis(UserData& data, AdsorbentID solid, ReactionID reaction, RateBasis basis, std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  if (static_cast<std::size_t>(basis) >= build::ReactionBasisKinds().size())
    return BadKind(err, "reaction basis", static_cast<int>(basis));
  r->basis_ = basis;
  return true;
}

bool SetReactionEffectiveness(UserData& data, AdsorbentID solid, ReactionID reaction, EffectivenessMode mode,
                              const std::string& key_component, std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  if (static_cast<std::size_t>(mode) >= build::EffectivenessKinds().size())
    return BadKind(err, "effectiveness", static_cast<int>(mode));
  const bool diffusion = mode == EffectivenessMode::Thiele || mode == EffectivenessMode::DustyGas;
  const std::string modulus = mode == EffectivenessMode::DustyGas ? "dusty-gas" : "Thiele";
  if (diffusion && r->HasAdsorbedSpecies()) {
    err = "reaction '" + r->name_ + "' has an adsorbed species, so it takes a constant effectiveness only"
          " (the " + modulus + " modulus has no meaning for an adsorbed reactant)";
    return false;
  }
  if (diffusion && r->RateReadsLoading()) {
    err = "the rate of reaction '" + r->name_ + "' reads the loading (q_<C>, theta_<C> or theta_free), so it takes"
          " a constant effectiveness only (the " + modulus + " modulus has no meaning for an adsorbed reactant)";
    return false;
  }
  if (diffusion && !key_component.empty()) {
    auto it = r->nu_.find(key_component);
    if (it == r->nu_.end() || !(it->second < 0.0)) {
      err = "the " + modulus + " effectiveness needs a key reactant of reaction '" + r->name_ + "'; '" +
            key_component + "' is not one";
      return false;
    }
  }
  // The first switch to dusty-gas seeds a mean pore radius of 10 nm on a
  // solid that has none (the mode needs one).
  if (mode == EffectivenessMode::DustyGas) {
    auto& radius = data.adsorbent_directory.Get(solid).pore_structure_.pore_radius_;
    if (!radius.HasExpression() && radius.Get() == 0.0) radius = ExpressionParam{kDefaultDustyGasPoreRadius};
  }
  r->effectiveness_.mode_ = mode;
  r->effectiveness_.key_component_ = diffusion ? key_component : std::string{};
  return true;
}

bool AddReactionDenominator(UserData& data, AdsorbentID solid, ReactionID reaction, size_t& k, std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r || !LhhwOrError(*r, err)) return false;
  return RunBuilder(err, [&] { k = build::AddDenominator(data, solid, reaction); });
}

bool RemoveReactionDenominator(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k, std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  LhhwRate* l = LhhwOrError(*r, err);
  if (!l || !HasDenominator(*r, *l, k, err)) return false;
  if (l->denominators_.size() == 1) {
    err = "reaction '" + r->name_ + "' keeps at least one denominator (set its exponent to 0 or remove its terms)";
    return false;
  }
  return RunBuilder(err, [&] { build::RemoveDenominator(data, solid, reaction, k); });
}

bool AddReactionAdsorptionTerm(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k, size_t& j,
                               std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  LhhwRate* l = LhhwOrError(*r, err);
  if (!l || !HasDenominator(*r, *l, k, err)) return false;
  return RunBuilder(err, [&] { j = build::AddAdsorptionTerm(data, solid, reaction, k); });
}

bool RemoveReactionAdsorptionTerm(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k, size_t j,
                                  std::string& err) {
  Reaction* r = ReactionOrError(data, solid, reaction, err);
  if (!r) return false;
  LhhwRate* l = LhhwOrError(*r, err);
  if (!l || !HasDenominator(*r, *l, k, err)) return false;
  const size_t terms = l->denominators_[k - 1].adsorption_.size();
  if (j < 1 || j > terms) {
    err = "denominator " + std::to_string(k) + " of reaction '" + r->name_ + "' has no adsorption term " +
          std::to_string(j) + " (it has " + std::to_string(terms) + ")";
    return false;
  }
  return RunBuilder(err, [&] { build::RemoveAdsorptionTerm(data, solid, reaction, j, k); });
}

// ---- sorbent degradation ----------------------------------------------------------

namespace {

DegradationMechanism* MechanismOrError(UserData& data, AdsorbentID solid, std::size_t mechanism, std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, solid, err);
  if (!ads) return nullptr;
  DegradationMechanism* m = ads->degradation_.Find(mechanism);
  if (!m)
    err = "no degradation mechanism with ID " + std::to_string(mechanism) + " on adsorbent '" + ads->name_ + "'";
  return m;
}

// "*" or a component of the deck the adsorbent has an isotherm entry for.
bool ValidDegradationTarget(const UserData& data, const Adsorbent& ads, const std::string& target, std::string& err) {
  if (target == kDegradationAllComponents) return true;
  if (!HasComponent(data, target, err)) {
    err += " (a degradation target is \"*\" for the whole adsorbent or a component)";
    return false;
  }
  if (!ads.adsorption_source_.IsothermMap().count(target)) {
    err = "adsorbent '" + ads.name_ + "' has no isotherm for " + target + ", so it cannot be a degradation target";
    return false;
  }
  return true;
}

bool DegradationKindOk(ReactionRateType kind, std::string& err) {
  if (kind == ReactionRateType::PowerLaw || kind == ReactionRateType::Lhhw || kind == ReactionRateType::Expression)
    return true;
  if (static_cast<std::size_t>(kind) < kAllReactionRateKinds.size())
    err = std::string("the rate kind ") + ReactionRateKindString(kind) +
          " cannot describe degradation; one of: power_law, lhhw, expression";
  else
    BadKind(err, "degradation rate", static_cast<int>(kind));
  return false;
}

// A rate of `kind` for a mechanism: an lhhw rate is irreversible.
std::unique_ptr<IReactionRate> DegradationRate(ReactionRateType kind) {
  auto rate = CreateReactionRate(kind);
  if (auto* l = dynamic_cast<LhhwRate*>(rate.get())) l->reversible_ = false;
  return rate;
}

std::vector<std::string> MechanismNames(const Adsorbent& ads, std::size_t except = 0) {
  std::vector<std::string> out;
  for (const auto& m : ads.degradation_.mechanisms_)
    if (m.id_ != except) out.push_back(m.name_);  // IDs start at 1: 0 excepts none
  return out;
}

LhhwRate* MechanismLhhwOrError(DegradationMechanism& m, std::string& err) {
  auto* l = dynamic_cast<LhhwRate*>(m.rate_.get());
  if (!l) err = "degradation mechanism '" + m.name_ + "' does not use the lhhw rate kind";
  return l;
}

bool MechanismHasDenominator(const DegradationMechanism& m, const LhhwRate& l, size_t k, std::string& err) {
  if (k >= 1 && k <= l.denominators_.size()) return true;
  err = "degradation mechanism '" + m.name_ + "' has no denominator " + std::to_string(k) + " (it has " +
        std::to_string(l.denominators_.size()) + ")";
  return false;
}

}  // namespace

bool AddDegradationMechanism(UserData& data, AdsorbentID solid, const std::string& name, const std::string& target,
                             ReactionRateType kind, std::size_t& mechanism_id, std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, solid, err);
  if (!ads || !ValidDegradationTarget(data, *ads, target, err) || !DegradationKindOk(kind, err)) return false;
  const std::string base =
      name.empty() ? "Mechanism " + std::to_string(ads->degradation_.mechanisms_.size() + 1) : name;
  // Degradation::Add makes an lhhw rate irreversible.
  mechanism_id = ads->degradation_.Add(UniqueName(MechanismNames(*ads), base), target, kind).id_;
  return true;
}

bool RemoveDegradationMechanism(UserData& data, AdsorbentID solid, std::size_t mechanism, std::string& err) {
  if (!MechanismOrError(data, solid, mechanism, err)) return false;
  data.adsorbent_directory.Get(solid).degradation_.Remove(mechanism);
  return true;
}

bool RenameDegradationMechanism(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& name,
                                std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  if (!m) return false;
  if (name.empty()) {
    err = "a degradation mechanism needs a name";
    return false;
  }
  if (name == m->name_) return true;
  const Adsorbent& ads = data.adsorbent_directory.Get(solid);
  const auto taken = MechanismNames(ads, mechanism);
  if (std::find(taken.begin(), taken.end(), name) != taken.end()) {
    err = "adsorbent '" + ads.name_ + "' already has a degradation mechanism named '" + name + "'";
    return false;
  }
  m->name_ = name;
  return true;
}

bool SetDegradationRateKind(UserData& data, AdsorbentID solid, std::size_t mechanism, ReactionRateType kind,
                            std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  if (!m || !DegradationKindOk(kind, err)) return false;
  if (m->rate_ && m->rate_->GetType() == kind) return true;
  auto next = DegradationRate(kind);
  if (m->rate_) {
    // As Reaction::SetRateType: the LHHW structure and the order keys first,
    // so the shared leaves exist in the new layout, then the values.
    auto* old_lhhw = dynamic_cast<LhhwRate*>(m->rate_.get());
    auto* new_lhhw = dynamic_cast<LhhwRate*>(next.get());
    if (old_lhhw && new_lhhw) new_lhhw->denominators_ = std::move(old_lhhw->denominators_);
    auto* old_orders = RateOrders(m->rate_.get());
    auto* new_orders = RateOrders(next.get());
    if (old_orders && new_orders)
      for (const auto& [c, n] : *old_orders) new_orders->try_emplace(c, 0.0);
    auto old_fields = ReactionRateFields(m->rate_.get());
    for (auto& [leaf, param] : ReactionRateFields(next.get()))
      for (auto& [old_leaf, old_param] : old_fields)
        if (old_leaf == leaf) {
          *param = old_param->Get();
          param->SetExpr(old_param->GetExpr());
          break;
        }
  }
  m->rate_ = std::move(next);
  return true;
}

bool SetDegradationTarget(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& target,
                          std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  if (!m || !ValidDegradationTarget(data, data.adsorbent_directory.Get(solid), target, err)) return false;
  m->target_ = target;
  return true;
}

bool SetDegradationOrder(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& component,
                         double order, std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  if (!m) return false;
  // A gas the deck does not have is accepted (a library mechanism may name
  // one; the deck checks report it and the rate is then 0). An adsorbed
  // species is not: a degradation rate reads the gas only.
  if (component.empty() || component.back() == '*') {
    err = "a degradation order names a gas component, not '" + component + "'";
    return false;
  }
  auto* orders = RateOrders(m->rate_.get());
  if (!orders) {
    err = "degradation mechanism '" + m->name_ + "' uses an expression rate, which has no orders";
    return false;
  }
  if (!std::isfinite(order)) {
    err = "the order of " + component + " is not finite";
    return false;
  }
  (*orders)[component] = ExpressionParam{order};
  return true;
}

bool RemoveDegradationOrder(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& component,
                            std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  if (!m) return false;
  if (auto* orders = RateOrders(m->rate_.get())) orders->erase(component);
  return true;
}

bool AddDegradationDenominator(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t& k,
                               std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  LhhwRate* l = m ? MechanismLhhwOrError(*m, err) : nullptr;
  if (!l) return false;
  l->denominators_.emplace_back();
  k = l->denominators_.size();
  return true;
}

bool RemoveDegradationDenominator(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t k,
                                  std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  LhhwRate* l = m ? MechanismLhhwOrError(*m, err) : nullptr;
  if (!l || !MechanismHasDenominator(*m, *l, k, err)) return false;
  if (l->denominators_.size() == 1) {
    err = "degradation mechanism '" + m->name_ +
          "' keeps at least one denominator (set its exponent to 0 or remove its terms)";
    return false;
  }
  l->denominators_.erase(l->denominators_.begin() + static_cast<std::ptrdiff_t>(k - 1));
  return true;
}

bool AddDegradationAdsorptionTerm(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t k, size_t& j,
                                  std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  LhhwRate* l = m ? MechanismLhhwOrError(*m, err) : nullptr;
  if (!l || !MechanismHasDenominator(*m, *l, k, err)) return false;
  LhhwAdsorptionTerm term;
  for (const auto& c : data.fluid.components_) term.exponent_.emplace(c, 0.0);
  auto& terms = l->denominators_[k - 1].adsorption_;
  terms.push_back(std::move(term));
  j = terms.size();
  return true;
}

bool RemoveDegradationAdsorptionTerm(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t k, size_t j,
                                     std::string& err) {
  DegradationMechanism* m = MechanismOrError(data, solid, mechanism, err);
  LhhwRate* l = m ? MechanismLhhwOrError(*m, err) : nullptr;
  if (!l || !MechanismHasDenominator(*m, *l, k, err)) return false;
  auto& terms = l->denominators_[k - 1].adsorption_;
  if (j < 1 || j > terms.size()) {
    err = "denominator " + std::to_string(k) + " of degradation mechanism '" + m->name_ +
          "' has no adsorption term " + std::to_string(j) + " (it has " + std::to_string(terms.size()) + ")";
    return false;
  }
  terms.erase(terms.begin() + static_cast<std::ptrdiff_t>(j - 1));
  return true;
}

bool SetDegradationInitialActivity(UserData& data, AdsorbentID solid, const std::string& target, double activity,
                                   std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, solid, err);
  if (!ads || !ValidDegradationTarget(data, *ads, target, err)) return false;
  if (!(activity > 0.0 && activity <= 1.0)) {
    err = "an initial activity must be in (0, 1]";
    return false;
  }
  ads->degradation_.initial_activity_[target] = ExpressionParam{activity};
  return true;
}

bool RemoveDegradationInitialActivity(UserData& data, AdsorbentID solid, const std::string& target,
                                      std::string& err) {
  Adsorbent* ads = AdsorbentOrError(data, solid, err);
  if (!ads) return false;
  ads->degradation_.initial_activity_.erase(target);
  return true;
}

// ---- experimental datasets ------------------------------------------------------

bool AddExperimentalData(UserData& data, XYData dataset, size_t& index, std::string& err) {
  if (dataset.x.size() != dataset.y.size()) {
    err = "x and y differ in length";
    return false;
  }
  if (dataset.x.empty()) {
    err = "no data points";
    return false;
  }
  if (!NormaliseObservableBinding(dataset.observable, dataset, data.fluid.components_, err)) return false;
  auto& all = data.exp_data_.GetAllData();
  all.push_back(std::move(dataset));
  index = all.size() - 1;
  return true;
}

bool SetExperimentalDataBinding(UserData& data, size_t index, ObservableBinding binding, std::string& err) {
  auto& all = data.exp_data_.GetAllData();
  if (index >= all.size()) {
    err = "no experimental dataset " + std::to_string(index) + " (the deck has " + std::to_string(all.size()) + ")";
    return false;
  }
  if (!NormaliseObservableBinding(binding, all[index], data.fluid.components_, err)) return false;
  all[index].observable = std::move(binding);
  return true;
}

bool RemoveExperimentalData(UserData& data, size_t index, std::string& err) {
  if (!data.exp_data_.DeleteDataByIndex(index)) {
    err = "no experimental dataset " + std::to_string(index) + " (the deck has " +
          std::to_string(data.exp_data_.size()) + ")";
    return false;
  }
  return true;
}

}  // namespace adsim

