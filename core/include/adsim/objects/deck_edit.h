/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Structural deck edits that keep a UserData consistent.
//
// The model classes expose low-level operations (Fluid::AddComponent,
// AdsorbentDirectory::Add, ...) that each touch one object. A front end (or a
// script) editing a deck also needs the small cascades that keep the rest of
// the deck in step: a new component needs a mole fraction in every map and
// default physics on every adsorbent; a removed adsorbent must not leave an
// empty layer; disconnecting an endpoint must also disconnect its partner.
// These helpers are those cascades. They never evaluate expressions or run the
// deck checks: call UserData::EvaluateAllExpressions and PerformChecks after a
// batch of edits.
//
// Together with the parameter registry (values, by path) they are the whole
// editing API of a deck: a front end that changes structure only through
// these functions never builds model objects itself. Functions that can be
// refused return false with a message in `err` and leave the deck unchanged.
// Objects are addressed by their stable IDs: steps by Step::id_, endpoints
// (flow streams and pressure boundaries) by endpoint_id_, layers by LayerID.

#include <cstddef>
#include <string>
#include <vector>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/objects/compressor.h"
#include <optional>

#include "adsim/objects/model_kinds.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/reaction.h"
#include "adsim/objects/user_data.h"

namespace adsim {

// ---- components ---------------------------------------------------------------

// True if `name` is a fluid component the engine knows (Components::componentNames).
bool IsAvailableComponent(const std::string& name);
// As above, or a user component that `fluid` defines (Fluid::user_components_).
bool IsAvailableComponent(const Fluid& fluid, const std::string& name);

// Add (add=true) or erase `component` in every mole-fraction map of the deck:
// the initial conditions and each step's pressure boundaries and flow streams.
// An added entry is 0.
void ReconcileMoleFractions(UserData& data, const std::string& component, bool add);

// Add a component to the fluid, seed a 0 mole fraction everywhere, a 0
// adsorbed-phase heat capacity and default physics on every adsorbent (Inert
// isotherm, LDF rate model with a constant coefficient, 0 heat of adsorption;
// existing components are untouched).
// False + err for an unknown component name. Adding an existing component is a
// no-op that returns true: the deck is not changed (a saved deck stays byte
// for byte the same).
bool AddComponentToDeck(UserData& data, const std::string& name, std::string& err);

// Remove a component from the fluid, from every adsorbent, from every
// mole-fraction map and from the adsorbed-phase heat capacities. A deck may
// end up with no components (it then fails the deck checks until one is added).
// Refused (false + err, nothing changed) when a reaction of any solid uses the
// component (a nonzero coefficient, order or LHHW adsorption exponent; see
// Reaction::UsesComponent), e.g. "Water is used by reactions SMR, WGS (on Ni
// catalyst); remove them first". Exact-zero entries of the component are
// dropped from the reactions. The KPI configuration drops it too: its entry in
// KPIConfig::per_component goes, a removed key reactant clears the reaction
// KPIs and a removed product leaves their product list. The
// degradation blocks drop it too: a mechanism that targets it is removed, its
// orders, LHHW exponents and initial activity are erased.
bool RemoveComponentFromDeck(UserData& data, const std::string& name, std::string& err);

// As above for a deck whose reactions do not use the component (asserted;
// in a release build a refused removal leaves the deck unchanged).
void RemoveComponentFromDeck(UserData& data, const std::string& name);

// The refusal message of RemoveComponentFromDeck, or "" when no reaction
// uses `name`.
std::string ComponentInUseByReactions(const UserData& data, const std::string& name);

// Move the component `name` to position `new_index` (0-based) of the
// component list; the components between move up or down one place. Each
// other per-component store of the deck is keyed by the component's name
// (mole fractions, isotherm and rate-model parameters, heats of adsorption,
// heat capacities, the liquid data of the fluid, user components, reaction
// coefficients, condensation, KPI references), so it keeps its values; the
// KPI configuration, which follows the component order, is reordered. On a
// liquid deck the first component is the solvent, whose liquid data the run takes
// (Fluid::SolventLiquidProperties, the association factor); the
// fluid's liquid overrides (fluid.liquid_molar_volume and the others; 0 =
// from the solvent) are kept as they are. Refused (false + err,
// nothing changed) for an unknown component, `new_index` past the last
// component, or a move that makes a user component the solvent. Moving a
// component to its own position is a no-op that returns true.
bool MoveComponent(UserData& data, const std::string& name, std::size_t new_index, std::string& err);

// Make `name` the solvent of a liquid deck: MoveComponent(data, name, 0).
// Refused on a gas deck (which has no solvent) and as MoveComponent.
bool SetSolvent(UserData& data, const std::string& name, std::string& err);

// ---- user components (liquid decks; Fluid::user_components_) -------------------

// What defines a user component. molar_volume is V_A at the normal boiling
// point [m3/mol] (fluid.solute_molar_volume) and diffusivity a constant
// diffusivity in the solvent [m2/s] (fluid.solute_diffusivity); at least one
// of the two must be positive.
struct UserComponentDefinition {
  std::string name;
  double molar_mass = 0.0;    // [kg/mol]
  std::string formula;        // optional, display only
  double molar_volume = 0.0;  // [m3/mol]; 0 = not given
  double diffusivity = 0.0;   // [m2/s]; 0 = Wilke-Chang from molar_volume
};

// Define a user component on a liquid deck and add it (AddComponentToDeck: a
// 0 mole fraction in every map, default physics on every adsorbent). Refused
// (false + err, nothing changed) on a gas deck, on a deck without a solvent
// (the first component), for an invalid name (UserComponentNameError), a
// name that is a table component, a formula or an alias of one
// (TableComponentCollision) or a component of the deck, a molar mass <= 0,
// or neither V_A nor a diffusivity.
bool DefineUserComponent(UserData& data, const UserComponentDefinition& definition, std::string& err);

// The fields EditUserComponent changes; an empty field keeps its value.
struct UserComponentEdit {
  std::optional<double> molar_mass;     // [kg/mol]
  std::optional<std::string> formula;
  std::optional<double> molar_volume;   // [m3/mol]
  std::optional<double> diffusivity;    // [m2/s]
};

// Change a user component's molar mass, formula, V_A or diffusivity. Refused
// (false + err, nothing changed) for an unknown user component or when the
// result fails the deck checks of a user component. There is no rename.
bool EditUserComponent(UserData& data, const std::string& name, const UserComponentEdit& fields, std::string& err);

// A user component is removed with RemoveComponentFromDeck, which deletes
// its definition too (and is refused while a reaction uses it).

// ---- layers and adsorbents -----------------------------------------------------

// Give an empty layer the lowest-id adsorbent of the directory at mass
// fraction 1.0 (no-op when the directory is empty or the layer already holds
// a solid). The solid gets default physics for each component that it has
// none for (AdsorptionSource::Initialise, as on a load).
void SeedLayerComposition(UserData& data, MixedAdsorbentLayer& layer);

// Blend edits. Each leaves the layer's mass fractions summing to 1, so a
// front end that edits blends only through them never builds a deck the
// composition check (CheckLayerComposition) refuses. The other solids are
// rescaled in proportion to their fractions (equal shares when they are all
// 0). False + err, with nothing changed, for an unknown solid or a fraction
// outside the stated range.
//
// A layer whose fractions include a formula (for example "x" and "1 - x" over
// a deck variable) is refused by all three with nothing changed: rescaling
// cannot keep a formula's meaning, and rescaling only the numbers would not
// keep the sum at 1 for every value of the variable. Edit such fractions
// directly (the registry path layer[ID].mass_fraction[ID], or
// MixedAdsorbentLayer::composition_) or make them numbers first.

// Add solid `id` to the layer at `mass_fraction` (0 < w <= 1), scaling the
// others by (1 - w). The first solid of an empty layer gets 1. A solid the
// layer already holds is set as by SetLayerMassFraction. An added solid gets
// default physics for each component that it has none for
// (AdsorptionSource::Initialise, as on a load).
bool AddSolidToLayer(UserData& data, MixedAdsorbentLayer& layer, AdsorbentID id, double mass_fraction,
                     std::string& err);

// Set the mass fraction of a solid the layer holds (0 <= w <= 1) and rescale
// the others to 1 - w. A layer whose only solid this is accepts only 1.
bool SetLayerMassFraction(UserData& data, MixedAdsorbentLayer& layer, AdsorbentID id, double mass_fraction,
                          std::string& err);

// Take a solid out of the layer and rescale the rest to sum to 1. Refused for
// the layer's only solid (a layer needs one: add another first).
bool RemoveSolidFromLayer(UserData& data, MixedAdsorbentLayer& layer, AdsorbentID id, std::string& err);

// SeedLayerComposition for every layer whose composition is empty.
void SeedEmptyLayerCompositions(UserData& data);

// Add a new adsorbent with default physics for every component of the fluid,
// and assign it to any layer that has no adsorbent yet. Returns its id.
AdsorbentID AddAdsorbentToDeck(UserData& data, const std::string& name = "New Adsorbent");

// Deserialise a single-adsorbent JSON blob (the format of
// data/adsorbents/<key>.json, written by SaveAdsorbentToJSON) into `out`.
// False + err on a parse failure; never throws.
bool LoadAdsorbentFromString(const std::string& json, Adsorbent& out, std::string& err);

// Add an adsorbent from a single-adsorbent JSON blob. Components of the deck
// that the blob does not cover get default physics; parameters for components
// the deck's fluid lacks are kept but unused. Its reactions are kept too; one
// that uses a component the deck lacks is inactive and reported by the deck
// checks (ReactionChecks) once a layer uses the solid. On success `id` is the new
// adsorbent; on failure nothing is added and err says why.
bool AddAdsorbentFromJson(UserData& data, const std::string& label, const std::string& json,
                          AdsorbentID& id, std::string& err);

// Add an entry of the curated adsorbent library (data/adsorbents/library.json
// in `library_dir`) by its key, or a material's recommended entry by the
// material id (e.g. "zeolite-13x") or the alias of a removed entry. The
// adsorbent takes the name stored in the entry's file.
bool AddLibraryAdsorbent(UserData& data, const std::string& library_dir, const std::string& key,
                         AdsorbentID& id, std::string& err);

// Remove an adsorbent from the directory and every layer, then re-seed any
// layer left empty with another adsorbent (if one remains). Its reactions go
// with it.
// Refused (false + err, nothing changed) while the solid is part of a blend,
// i.e. a layer whose composition also holds another solid, e.g. "Zeolite 13X
// is part of the blend of layer \"Bottom\" (mass fraction 0.7); remove it
// from the layer's composition first". Taking one solid out of a blend
// changes what the layer is (and its fractions would no longer sum to 1), so
// the user decides the new composition; the engine never renormalises. A
// layer that holds only this solid has no blend to change: it is re-seeded.
bool RemoveAdsorbentFromDeck(UserData& data, AdsorbentID id, std::string& err);

// As above for a solid that no blend uses (asserted; in a release build a
// refused removal leaves the deck unchanged).
void RemoveAdsorbentFromDeck(UserData& data, AdsorbentID id);

// The refusal message of RemoveAdsorbentFromDeck, or "" when no blend uses
// the solid (or the id is unknown).
std::string AdsorbentInUseByMixtures(const UserData& data, AdsorbentID id);

// ---- connections ----------------------------------------------------------------

// Visit every connectable endpoint (each flow stream and each pressure
// boundary) of every step.
template <class Fn>
void ForEachEndpoint(UserData& data, Fn fn) {
  for (auto& step : data.cycle.step_list_) {
    for (auto* bc : {step.top_boundary_condition_.get(), step.bottom_boundary_condition_.get()}) {
      if (auto* pbc = dynamic_cast<PressureBoundaryCondition*>(bc)) {
        fn(MakeEndpoint(step, *pbc));
      } else if (auto* fbc = dynamic_cast<FlowBoundaryCondition*>(bc)) {
        for (auto& s : fbc->streams_)
          if (s) fn(MakeEndpoint(step, *s));
      }
    }
  }
}

// Disconnect `conn` together with its partner (every endpoint sharing the same
// non-zero pair id). No-op if not connected.
void DisconnectPair(UserData& data, Connection& conn);

// Disconnect every connection carried by a boundary (a pressure boundary, or
// each stream of a flow boundary) together with its partners. Call before
// replacing or erasing a boundary so no partner keeps a dangling pair.
void DisconnectBoundary(UserData& data, IBoundaryCondition* bc);

// Connect two endpoints (one supplies the other: a light-product
// pressurisation, a purge from another step's product) under a pair id no
// other connection of the deck uses. Refused when either is already connected,
// has a buffer tank or belongs to a step that ends on a pressure
// (StepEndCondition), when both are pressure boundaries, or when they are the
// same endpoint.
bool ConnectEndpoints(UserData& data, size_t endpoint_a, size_t endpoint_b, std::string& err);

// ---- lines (named sources and sinks) --------------------------------------------------
// A line (boundary_conditions/line.h) gives the endpoints that refer to it one
// outside pressure, temperature and composition, set at line[<id>].* in the
// parameter registry. A source feeds inlets, a sink takes outlets. An endpoint
// with a line has no connection and no buffer tank.

// Add a line at the end of the cycle's list: 1 bar, 293 K, the first component
// pure. The name is made unique; an empty one gives "Source 1", "Sink 1", ...
// Returns its ID.
size_t AddLine(UserData& data, LineKind kind, const std::string& name = "");
// Remove a line. Its endpoints keep the values it gave them.
bool RemoveLine(UserData& data, size_t line_id, std::string& err);
// Refused for an empty name and for the name of another line.
bool RenameLine(UserData& data, size_t line_id, const std::string& name, std::string& err);
// Refer an endpoint to a line, or to none (`line_id` 0: it keeps the values
// the line gave it). A connection is disconnected with its partner and a
// buffer tank deactivated. Refused for a source on an outlet and a sink on an
// inlet. ConnectEndpoints and build::SetBufferTank drop the line in turn.
bool SetEndpointLine(UserData& data, size_t endpoint_id, size_t line_id, std::string& err);
// Drop every line reference that Cycle::PerformChecks refuses (the line is
// gone or of the wrong direction, or the endpoint has a connection or a buffer
// tank). Returns how many. Call after a change of an end's direction.
size_t PruneLines(UserData& data);
// Give a deck without lines its lines: the endpoints of one direction with the
// same outside pressure, temperature and composition (the same number or the
// same expression text) share one. An
// endpoint with a connection, a buffer tank or a line stays as it is. The
// outside pressure is a valve's pressure (the end of its ramp), the suction or
// discharge pressure of a pump, or the pressure of a boundary without a pump;
// a set flow has none and joins the first line with its gas. A line takes the
// name of its first stream that has one of its own (not "Stream 1"). The results
// of the deck do not change. Returns how many lines were added.
size_t MakeLinesFromDeck(UserData& data);

// The user's name of a pressure boundary ("" : none). A label only: logs, KPIs
// and references keep using the endpoint's id and automatic name.
bool SetPressureBoundaryName(UserData& data, size_t endpoint_id, const std::string& name, std::string& err);

// ---- identity and repair ------------------------------------------------------------

// Stable IDs by first appearance: every step and endpoint whose ID is 0 or
// repeated gets the next free one (Cycle::EnsureIds), likewise every layer
// (and the layer counter is kept ahead of them), and the connection pair ids
// are renumbered 1..N in the order their first endpoint appears (steps in
// order, bottom before top, streams in order). Two decks with the same
// structure therefore carry the same IDs. Idempotent.
void EnsureIds(UserData& data);

// Re-link every connection from its pair id: a pair id held by exactly two
// endpoints (not both pressure boundaries) is reconnected to point at each
// other's stream data; any other connected endpoint (its partner is gone, or
// three share the id) is disconnected. Returns how many endpoints were
// disconnected. Call after editing step_list_ by hand.
size_t RepairConnections(UserData& data);

// Deactivate every buffer tank whose source endpoint no longer exists (a
// removed step or stream). Returns how many were deactivated. The step and
// stream removals here call it.
size_t PruneBufferTanks(UserData& data);

// ---- KPI configuration ------------------------------------------------------------

// One KPI entry per fluid component, in fluid order (new ones untracked);
// entries of removed components are dropped, and the reaction KPIs forget
// them (KPIConfig::SyncToComponents).
void SyncKpiConfigToComponents(UserData& data);
// Drop KPI endpoint references that no longer name an endpoint of the cycle
// (KPIConfig::Prune).
void PruneKpiConfig(UserData& data);

// ---- filling gaps --------------------------------------------------------------------

// Everything run-time initialisation (UserData::Initialise: Fluid::Initialise,
// Bed::Initialise, AdsorptionSource::Initialise) would otherwise fill in, done
// on the deck itself so an editor sees every entry: a mole fraction per
// component in the initial conditions and every endpoint (missing entries 0,
// entries of removed components dropped), an adsorbed-phase and a constant
// gas heat capacity per component, default physics for every component on
// every adsorbent, a composition for every empty layer, a KPI entry per
// component, stable IDs and repaired connections. A deck edited only through
// the cascades below already has all of this. Idempotent.
void FillDeckGaps(UserData& data);

// ---- layers ----------------------------------------------------------------------------

// A unique name from `base`: `base` itself if no other name in `taken` equals
// it, otherwise "<base> 2", "<base> 3", ...
std::string UniqueName(const std::vector<std::string>& taken, const std::string& base);

// Append a layer (MixedAdsorbentLayer defaults) at the product end. An empty
// `name` gives "Layer N" (N = the new layer count); a taken name is made
// unique (UniqueName). Its composition is seeded (SeedLayerComposition).
// Returns its LayerID.
LayerID AddLayer(UserData& data, const std::string& name = "");

// Remove a layer and everything that refers to it: the energy sources of
// every step on that layer. A deck may end up with no layers (it then fails
// the deck checks until one is added).
bool RemoveLayer(UserData& data, LayerID id, std::string& err);

// Move a layer one place towards the product end (offset +1) or the feed end
// (-1). Refused at the end of the bed or for another offset.
bool MoveLayer(UserData& data, LayerID id, int offset, std::string& err);

// ---- steps -------------------------------------------------------------------------------

// Append a step. An empty `name` gives "Step N"; a taken name is made unique.
// Its ends are the engine's default step: a flow inlet at the bottom with one
// velocity stream "Stream 1", a constant-pressure outlet at the top. Every
// mole-fraction map of the new step has an entry per component summing to 1
// (the first component 1, the rest 0; SeedMoleFractions). Returns its step ID.
size_t AddStep(UserData& data, const std::string& name = "");

// Remove a step: its connections are disconnected together with their
// partners, its KPI references dropped, buffer tanks on other steps that
// drew from it deactivated, and its ID dropped from every reaction's step
// scope (a Listed scope may end up empty; DeckWarnings reports that).
bool RemoveStep(UserData& data, size_t step_id, std::string& err);

// Copy a step (UserData::DuplicateStep: inserted after it, named
// "<name> (copy)", fully disconnected, no KPI roles); `new_step_id` is the
// copy's ID. The copy is added to every reaction scope that lists the
// original.
bool DuplicateStep(UserData& data, size_t step_id, size_t& new_step_id, std::string& err);

// Move a step one place later (+1) or earlier (-1) in the cycle; KPI
// references follow it and reaction scopes are unchanged (they hold step IDs).
// Connection pair IDs are renumbered by first appearance (as EnsureIds), the
// order that a load gives them.
bool MoveStep(UserData& data, size_t step_id, int offset, std::string& err);

// ---- streams --------------------------------------------------------------------------------

// Give `y` an entry for every fluid component (and drop others). When the
// entries then sum to 0 (a new map) the first component is set to 1, so the
// map sums to 1.
void SeedMoleFractions(const UserData& data, ExpressionMap& y);

// Add a stream of `kind` (a set flow, a valve or a pump) to the flow boundary
// on `side` of a step. Its name is "Stream N" made unique on that boundary,
// it takes the boundary's direction, a pump that matches it (a compressor on
// an inlet, a vacuum pump on an outlet) and seeded mole fractions.
// `endpoint_id` is the new stream's endpoint ID. Refused when that end is not
// a flow boundary.
bool AddStream(UserData& data, size_t step_id, BoundaryLocation side, BoundaryStreamType kind, size_t& endpoint_id,
               std::string& err);

// Remove stream `index` of the flow boundary on `side` of a step, with its
// connection (and the partner's), the KPI references to it and the buffer
// tanks that drew from it.
bool RemoveStream(UserData& data, size_t step_id, BoundaryLocation side, size_t index, std::string& err);

// ---- kind switches -------------------------------------------------------------------------
//
// Each replaces a model by one of another kind and keeps every parameter the
// two kinds share: the same name and unit in their descriptors
// (model_kinds.h, CarryOverParameters); the others take the new kind's
// defaults. Switching to the kind already in place changes nothing.

// The isotherm of one component (the other components of its old isotherm
// keep it). Parameters with the same name and unit carry over, so switching to
// the paired kind (PairedIsothermKind) keeps every one.
bool SetIsothermKind(UserData& data, AdsorbentID adsorbent, const std::string& component, IsothermType kind,
                     std::string& err);

// The rate model of one component and its coefficient model (an LDF model is
// created when the component has none). The coefficient kind is a preset of
// the generic resistance model (mass_transfer_model.h): it sets the switches,
// the capacity-factor mode and the parameters the preset shows, which take the
// kind's defaults unless the old preset shared them (same name and unit); the
// parameters it does not show keep their stored values. series_resistance
// (custom) keeps the current switches, mode and values. The rate constant
// keeps its value only while the rate model keeps its order (its unit is 1/s
// for LDF, kg/(mol s) for LDF2). A dual-rate model's slow site takes the same
// preset: a new dual-rate model starts with it a copy of the fast site's, an
// existing one keeps the slow-site parameters the old and new presets share.
bool SetMassTransferKind(UserData& data, AdsorbentID adsorbent, const std::string& component,
                         MassTransferModelType rate_kind, MassTransferCoefficientType coefficient_kind,
                         std::string& err);

// The site of a dual-rate model a resistance edit applies to (single-site
// models have the fast site only).
enum class MassTransferSite { Fast, Slow };

// Switches one resistance ("film", "macropore", "molecular", "knudsen",
// "surface", "micropore", "lumped") of a component's coefficient model on or
// off, on the fast or the slow site. Refused (false, err set): switching the
// last of film, macropore, micropore and lumped off, molecular, knudsen or
// surface on without macropore, and the last of molecular and knudsen off
// while macropore is on. Switching macropore on with neither molecular nor
// knudsen on also switches molecular on; switching macropore off also
// switches molecular, knudsen and surface off. Parameter
// values are kept, so switching a term off and on again restores them. Each
// dual-rate site has its own switches.
bool SetMassTransferResistance(UserData& data, AdsorbentID adsorbent, const std::string& component,
                               MassTransferSite site, const std::string& tag, bool on, std::string& err);

// The capacity-factor mode of a component's coefficient model (fast or slow
// site); the fixed mode with capacity_factor <= 0 sets it to 1.
bool SetCapacityFactorMode(UserData& data, AdsorbentID adsorbent, const std::string& component, MassTransferSite site,
                           CapacityFactorMode mode, std::string& err);

// The transport models of a layer and the bed's gas-solid heat transfer.
bool SetDispersionKind(UserData& data, LayerID layer, AxialDispersionType kind, std::string& err);
bool SetHeatDispersionKind(UserData& data, LayerID layer, AxialHeatDispersionType kind, std::string& err);
bool SetInternalHeatTransferKind(UserData& data, LayerID layer, InternalHeatTransferType kind, std::string& err);
bool SetExternalHeatTransferKind(UserData& data, LayerID layer, ExternalHeatTransferType kind, std::string& err);
// The packed particle shape of a layer by its tag (ParticleShapeKinds:
// "sphere", "cylinder"). Only the LDF diffusion geometry changes; the
// particle diameter is kept (for a cylinder it is the extrudate diameter).
// Stored, unused, on a structured layer. Refuses an unknown layer or tag.
bool SetParticleShape(UserData& data, LayerID layer, const std::string& shape, std::string& err);
bool SetParticleHeatTransferKind(UserData& data, ParticleHeatTransferType kind, std::string& err);

// The boundary on `side` of a step (a pressure, flow or closed end). The old
// end's connections are disconnected (with their partners), KPI references
// and buffer tanks that pointed at its endpoints dropped. The direction is
// kept (a closed end becomes an outlet). A new pressure end gets a constant
// pressure profile; a new flow end one set-flow stream "Stream 1". The inlet
// temperature and composition carry over between a pressure end and the
// first stream of a flow end.
bool SetBoundaryConditionKind(UserData& data, size_t step_id, BoundaryLocation side, BoundaryType kind,
                              std::string& err);

// The device of stream `index` on `side` of a step: a set flow, a valve or a
// pump. The stream keeps its endpoint ID, name, inlet temperature (and its
// profile), composition and buffer tank, and its pump moves between a set-flow
// stream and a pump stream; its connection is dropped (with the partner's).
bool SetStreamKind(UserData& data, size_t step_id, BoundaryLocation side, size_t index, BoundaryStreamType kind,
                   std::string& err);

// The flow quantity of a set-flow stream. Its profile keeps its kind and the
// parameters that are not a flow (ramp time, factor, rates, weight); the flow
// values take the new kind's defaults, as their unit changed.
bool SetFlowKind(UserData& data, size_t endpoint_id, FlowType kind, std::string& err);

// Which profile of an endpoint SetProfileKind changes.
enum class ProfileTarget {
  Pressure,     // a pressure boundary's pressure, a valve stream's back pressure, or a pump stream's setpoint
  Flow,         // a set-flow stream's flow
  Temperature,  // the inlet temperature of a stream or pressure boundary
};

// The time profile of one value of an endpoint. Parameters carry over by name
// and unit; a constant's value and a ramp's end value carry over to each
// other (both are the value the profile settles at), and whether a ramp lasts
// the step time is kept. A constant inlet temperature has no profile object:
// the endpoint's temperature is the constant, and a new ramp starts and ends
// there over the step time (CreateInletTemperatureProfile).
bool SetProfileKind(UserData& data, size_t endpoint_id, ProfileTarget target, BoundaryValueType kind,
                    std::string& err);

// The profile of a step's heating-medium temperature (Step::heating_medium_).
// It behaves as SetProfileKind does for an inlet temperature: a constant medium
// has no profile object (the medium's temperature is the constant), a new ramp
// starts and ends at the current medium temperature over the step time, and
// switching between ramps carries the parameters over by name and unit. Refused
// (deck unchanged) for an unknown step ID, a step whose medium is not enabled,
// or an unknown kind. A separate function, as a medium belongs to a step and
// has no endpoint ID.
bool SetHeatingMediumProfileKind(UserData& data, size_t step_id, BoundaryValueType kind, std::string& err);

// The pump of a set-flow stream or pressure boundary: "none" (kind index 0;
// switches the pump off and keeps it) or a PumpType (index type + 1). The
// polytropic index, energy model and efficiency model carry over. A pump
// stream always has a pump (refused for none); a valve stream has none.
bool SetPumpKind(UserData& data, size_t endpoint_id, std::size_t pump_kind, std::string& err);
bool SetPumpEfficiencyKind(UserData& data, size_t endpoint_id, PumpEfficiencyType kind, std::string& err);
// The shaft-power model of a pump stream.
bool SetPumpPowerKind(UserData& data, size_t endpoint_id, PumpPowerType kind, std::string& err);

// ---- reactions (objects/reaction.h) ---------------------------------------------
//
// The structure of the reactions on a solid: which reactions exist, their
// names, stoichiometry, rate kind, activity basis, effectiveness model and
// the LHHW denominators and adsorption terms. Every value (rate constants,
// orders, exponents, heats of reaction, eta) is set through the parameter
// registry (adsorbent[ID].reaction[ID].*). Each cascade takes simple
// arguments (IDs, a name, one coefficient, a kind enum), so a front end can
// expose each as one operation; the stoichiometry is edited one entry at a
// time. A reaction is addressed by its solid (an adsorbent ID) and its stable
// ReactionID. All of them are refused (false + err, deck unchanged) for an
// unknown solid or reaction.
//
// The reaction KPIs (KPIConfig::reaction) name components, not reactions, so
// these edits leave them as they are; removing a component cleans them
// (RemoveComponentFromDeck).

// Add a reaction to solid `solid` with an empty stoichiometry, a rate of
// `kind` at its defaults, the partial-pressure basis and a constant
// effectiveness of 1. An empty `name` gives "Reaction N" (N = the solid's new
// reaction count); a name another reaction of the solid has is made unique
// (UniqueName). `reaction_id` is the new reaction's ID. A new lhhw rate has
// one denominator with no terms. Refused for an unknown kind.
bool AddReaction(UserData& data, AdsorbentID solid, const std::string& name, ReactionRateType kind,
                 ReactionID& reaction_id, std::string& err);

// The steps a reaction runs in (StepScope). `All` clears the step list.
// `Listed` keeps the current list; from All it lists every step, so the run
// does not change until steps are unlisted. Refused for an unknown scope.
bool SetReactionStepScope(UserData& data, AdsorbentID solid, ReactionID reaction, StepScope scope,
                          std::string& err);

// Make a reaction run (`active`) or not run in the step with ID `step_id`.
// The scope becomes Listed (from All, the list starts as every step). Refused
// for an unknown step. Adding a listed step or removing an unlisted one
// changes nothing.
bool SetReactionStepActive(UserData& data, AdsorbentID solid, ReactionID reaction, size_t step_id, bool active,
                           std::string& err);

// Remove a reaction from its solid (the other reactions keep their IDs).
bool RemoveReaction(UserData& data, AdsorbentID solid, ReactionID reaction, std::string& err);

// Rename a reaction. Refused for an empty name or one another reaction of the
// same solid has (the registry alias adsorbent[A].reaction[name] must name
// one reaction). Renaming to the current name changes nothing.
bool RenameReaction(UserData& data, AdsorbentID solid, ReactionID reaction, const std::string& name,
                    std::string& err);

// A new rate law of `kind`; parameters the two layouts share
// (ReactionRateFields: the Arrhenius constants, the orders, the LHHW
// denominators and terms between two lhhw rates) keep their values
// (Reaction::SetRateType). Switching to the kind in place changes nothing.
bool SetReactionKind(UserData& data, AdsorbentID solid, ReactionID reaction, ReactionRateType kind,
                     std::string& err);

// One stoichiometric coefficient (< 0 reactant, > 0 product). A component the
// reaction did not have gets the default order (-coefficient for a reactant,
// 0 for a product); a changed coefficient keeps the order the rate has.
// Coefficient 0 removes the entry together with its order (the LHHW
// adsorption exponents of the component stay: they are values of the
// denominator terms). When the entry was the key reactant of the Thiele
// effectiveness and is no longer a reactant, the key is cleared (the first
// reactant is then used, Reaction::KeyReactant). Refused for a component not
// in the deck's fluid or a coefficient that is not finite.
// `phase` Adsorbed sets the entry of the species adsorbed on the solid
// (species key "<component>*"; the order and the capacity go under it): the
// first reaction of the solid that names it seeds the solid's reference
// capacity (ReactionSource::reference_capacity_, 1 mol/kg), and the capacity
// is removed when no reaction names it any more. Refused for an adsorbed
// entry on a reaction with the Thiele or dusty-gas effectiveness.
bool SetStoichiometricCoefficient(UserData& data, AdsorbentID solid, ReactionID reaction,
                                  const std::string& component, double coefficient, std::string& err,
                                  Phase phase = Phase::Gas);

// The activity the rate law is written in. Refused for an unknown basis.
bool SetReactionBasis(UserData& data, AdsorbentID solid, ReactionID reaction, RateBasis basis, std::string& err);

// The effectiveness model: constant (eta through the registry; the key is
// cleared), or Thiele or dusty-gas with its key reactant. An empty key uses
// the first reactant (Reaction::KeyReactant). Refused for an unknown mode or,
// for Thiele and dusty-gas, a key component that is not a reactant of the
// reaction, a reaction with an adsorbed species (Reaction::HasAdsorbedSpecies)
// or a rate that reads the loading (Reaction::RateReadsLoading). Dusty-gas
// gives the solid a pore radius of kDefaultDustyGasPoreRadius (10 nm) when it
// has none (0); its other values go through the registry.
bool SetReactionEffectiveness(UserData& data, AdsorbentID solid, ReactionID reaction, EffectivenessMode mode,
                              const std::string& key_component, std::string& err);

// LHHW structure (refused when the reaction's rate is not lhhw). Denominators
// and terms are numbered from 1, as in the registry paths
// (rate.denominator[k].adsorption[j].*).
// A new denominator (one more kind of site): exponent 1 and no terms
// (DEN = 1). `k` is its index.
bool AddReactionDenominator(UserData& data, AdsorbentID solid, ReactionID reaction, size_t& k, std::string& err);
// Remove denominator k; the later ones move down. Refused for the last one
// (set its exponent to 0 or remove its terms instead).
bool RemoveReactionDenominator(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k, std::string& err);
// A new adsorption term of denominator k with an exponent entry (0) for every
// component of the deck and of the reaction. `j` is its index in the
// denominator.
bool AddReactionAdsorptionTerm(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k, size_t& j,
                               std::string& err);
// Remove term j of denominator k; the later terms move down.
bool RemoveReactionAdsorptionTerm(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k, size_t j,
                                  std::string& err);

// ---- sorbent degradation (objects/degradation.h) ---------------------------------
//
// The structure of an adsorbent's degradation block: which mechanisms exist,
// their names, targets, rate kinds, the components their rate law has an order
// for, the LHHW denominators and adsorption terms, and which targets have an
// initial activity. Every value (pre-exponential factor, activation energy,
// orders, activity order, basis, initial activities) is set through the
// parameter registry (adsorbent[A].degradation[M].*,
// adsorbent[A].degradation.initial_activity[T]). A mechanism is addressed by
// its adsorbent and its stable ID (DegradationMechanism::id_). All of them
// are refused (false + err, deck unchanged) for an unknown adsorbent or
// mechanism.
//
// A target is "*" (kDegradationAllComponents, the whole adsorbent) or a
// component of the deck that the adsorbent has an isotherm entry for. The
// rate kinds are power_law, lhhw (irreversible) and expression: the
// reversible power law cannot describe degradation and is refused.
//
// RemoveComponentFromDeck removes a component from every degradation block: a
// mechanism that targets it is removed, its orders and LHHW exponents and its
// initial activity are erased. An expression rate that names it is kept (the
// deck checks report it).

// Add a mechanism to adsorbent `solid` with a rate of `kind` at its defaults
// (A = 1, E = 0, no orders; an lhhw rate is irreversible with one empty
// denominator; an expression rate is 0), the partial-pressure basis and an
// activity order of 1. An empty `name` gives "Mechanism N" (N = the new
// mechanism count); a name another mechanism of the adsorbent has is made
// unique (UniqueName). `mechanism_id` is the new mechanism's ID. Refused for
// a bad target or kind.
bool AddDegradationMechanism(UserData& data, AdsorbentID solid, const std::string& name, const std::string& target,
                             ReactionRateType kind, std::size_t& mechanism_id, std::string& err);

// Remove a mechanism (the other mechanisms keep their IDs). The initial
// activities stay.
bool RemoveDegradationMechanism(UserData& data, AdsorbentID solid, std::size_t mechanism, std::string& err);

// Rename a mechanism. Refused for an empty name or one another mechanism of
// the same adsorbent has (the registry alias adsorbent[A].degradation[name]
// must name one mechanism). Renaming to the current name changes nothing.
bool RenameDegradationMechanism(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& name,
                                std::string& err);

// A new rate law of `kind` (power_law, lhhw or expression); the parameters
// the two layouts share (the Arrhenius constants, the orders, the LHHW
// denominators and terms between two lhhw rates) keep their values. Switching
// to the kind in place changes nothing.
bool SetDegradationRateKind(UserData& data, AdsorbentID solid, std::size_t mechanism, ReactionRateType kind,
                            std::string& err);

// The target of a mechanism: "*" or a component the adsorbent has an
// isotherm entry for.
bool SetDegradationTarget(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& target,
                          std::string& err);

// Give the mechanism's rate law an order for the gas `component`, or set the
// order it has. A gas the deck does not have is accepted (a library mechanism
// may name one; the deck checks report it). Refused for an adsorbed species
// ("<C>*"), an expression rate (it has no orders) and an order that is not
// finite. RemoveDegradationOrder
// erases the entry (removing an absent entry changes nothing).
bool SetDegradationOrder(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& component,
                         double order, std::string& err);
bool RemoveDegradationOrder(UserData& data, AdsorbentID solid, std::size_t mechanism, const std::string& component,
                            std::string& err);

// LHHW structure of a mechanism (refused when its rate is not lhhw), numbered
// from 1 as in the registry paths (rate.denominator[k].adsorption[j].*), as
// for reactions (AddReactionDenominator ...). A new term has an exponent
// entry (0) for every component of the deck.
bool AddDegradationDenominator(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t& k,
                               std::string& err);
bool RemoveDegradationDenominator(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t k,
                                  std::string& err);
bool AddDegradationAdsorptionTerm(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t k, size_t& j,
                                  std::string& err);
bool RemoveDegradationAdsorptionTerm(UserData& data, AdsorbentID solid, std::size_t mechanism, size_t k, size_t j,
                                     std::string& err);

// The initial activity of `target` ("*" or a component the adsorbent has an
// isotherm entry for): adds the entry or sets the one there. Refused for an
// activity outside (0, 1]. RemoveDegradationInitialActivity erases the entry
// (the target is then fresh, a = 1; removing an absent entry changes nothing).
bool SetDegradationInitialActivity(UserData& data, AdsorbentID solid, const std::string& target, double activity,
                                   std::string& err);
bool RemoveDegradationInitialActivity(UserData& data, AdsorbentID solid, const std::string& target,
                                      std::string& err);

// ---- experimental datasets ------------------------------------------------------

// Store a dataset (adsim/solver/experimental_data.h): x and y of equal,
// nonzero length, and its observable binding, checked and normalised with
// NormaliseObservableBinding (an unbound binding is fine). Returns the new
// dataset's index. False + err otherwise.
bool AddExperimentalData(UserData& data, XYData dataset, size_t& index, std::string& err);

// Replace the observable binding of dataset `index` (unbinding included: pass
// a default ObservableBinding). The points, name and labels are unchanged.
// False + err for a bad index or a binding NormaliseObservableBinding refuses.
bool SetExperimentalDataBinding(UserData& data, size_t index, ObservableBinding binding, std::string& err);

// Delete dataset `index`. False + err for a bad index.
bool RemoveExperimentalData(UserData& data, size_t index, std::string& err);

}  // namespace adsim
