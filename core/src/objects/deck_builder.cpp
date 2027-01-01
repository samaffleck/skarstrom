/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/deck_builder.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/equations/wall_temperature_boundary_condition.h"
#include "adsim/objects/compressor.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/wall.h"

namespace adsim::build {

namespace {

// Index of `kind` in `kinds`, or std::invalid_argument naming the valid kinds.
size_t KindIndex(const std::vector<std::string>& kinds, const std::string& kind, const char* family) {
  auto it = std::find(kinds.begin(), kinds.end(), kind);
  if (it != kinds.end()) return static_cast<size_t>(it - kinds.begin());
  std::string valid;
  for (const auto& k : kinds) valid += (valid.empty() ? "" : ", ") + k;
  throw std::invalid_argument("unknown " + std::string(family) + " kind '" + kind + "'; one of: " + valid);
}

template <class E>
E KindEnum(const std::vector<std::string>& kinds, const std::string& kind, const char* family) {
  return static_cast<E>(KindIndex(kinds, kind, family));
}

BoundaryLocation Location(const std::string& s) {
  if (s == "bottom") return BoundaryLocation::BOTTOM;
  if (s == "top") return BoundaryLocation::TOP;
  throw std::invalid_argument("unknown location '" + s + "'; one of: bottom, top");
}

BoundaryDirection Direction(const std::string& s) {
  if (s == "inlet") return BoundaryDirection::INLET;
  if (s == "outlet") return BoundaryDirection::OUTLET;
  throw std::invalid_argument("unknown direction '" + s + "'; one of: inlet, outlet");
}

Adsorbent& GetAdsorbent(UserData& data, AdsorbentID id) {
  if (!data.adsorbent_directory.Contains(id))
    throw std::invalid_argument("no adsorbent with ID " + std::to_string(id));
  return data.adsorbent_directory.Get(id);
}

MixedAdsorbentLayer& GetLayer(UserData& data, size_t id) {
  for (auto& layer : data.bed.layers_.layers_)
    if (layer.id_ == id) return layer;
  throw std::invalid_argument("no layer with ID " + std::to_string(id));
}

Step& GetStep(UserData& data, size_t id) {
  for (auto& step : data.cycle.step_list_)
    if (step.id_ == id) return step;
  throw std::invalid_argument("no step with ID " + std::to_string(id));
}

void CheckComponent(const UserData& data, const std::string& component) {
  const auto& c = data.fluid.components_;
  if (std::find(c.begin(), c.end(), component) == c.end())
    throw std::invalid_argument("'" + component + "' is not a component of this deck");
}

std::unique_ptr<IBoundaryValue> MakeProfile(const std::string& kind) {
  switch (KindIndex(ProfileKinds(), kind, "profile")) {
    case 0: return std::make_unique<ConstantBoundaryValue>();
    case 1: return std::make_unique<LinearBoundaryValue>();
    case 2: return std::make_unique<ExponentialBoundaryValue>();
    case 3: return std::make_unique<LogLinearBoundaryValue>();
    default: return std::make_unique<DoubleExponentialBoundaryValue>();
  }
}

std::unique_ptr<IFlowBoundaryValue> MakeFlow(const std::string& kind, std::unique_ptr<IBoundaryValue> profile) {
  auto set = [&](auto flow) -> std::unique_ptr<IFlowBoundaryValue> {
    flow->profile_ = std::move(profile);
    return flow;
  };
  switch (KindIndex(FlowKinds(), kind, "flow")) {
    case 0: return set(std::make_unique<VelocityBoundaryValue>());
    case 1: return set(std::make_unique<VolumetricFlowBoundaryValue>());
    case 2: return set(std::make_unique<MolarFlowBoundaryValue>());
    default: return set(std::make_unique<MassFlowBoundaryValue>());
  }
}

// Replace one end of a step, dropping any connection the old boundary held.
void ReplaceEnd(UserData& data, Step& step, BoundaryLocation location, std::shared_ptr<IBoundaryCondition> bc) {
  bc->location_ = location;
  auto& slot = location == BoundaryLocation::TOP ? step.top_boundary_condition_ : step.bottom_boundary_condition_;
  if (slot) DisconnectBoundary(data, slot.get());
  slot = std::move(bc);
  // KPI refs to the endpoints just removed would otherwise stay in the deck,
  // pointing at nothing.
  data.cycle.EnsureIds();
  data.kpi_config.Prune(data.cycle.step_list_);
}

std::shared_ptr<IBoundaryCondition>& EndOf(Step& step, BoundaryLocation location) {
  return location == BoundaryLocation::TOP ? step.top_boundary_condition_ : step.bottom_boundary_condition_;
}

void SeedZeroMoleFractions(const UserData& data, ExpressionMap& y) {
  for (const auto& c : data.fluid.components_) y.emplace(c, 0.0);
}

FlowBoundaryCondition& FlowEnd(UserData& data, size_t step_id, const std::string& location) {
  Step& step = GetStep(data, step_id);
  auto* fbc = dynamic_cast<FlowBoundaryCondition*>(EndOf(step, Location(location)).get());
  if (!fbc)
    throw std::invalid_argument("the " + location + " of step '" + step.step_name_ +
                                "' is not a flow boundary; make it one first (SetFlowBoundary)");
  return *fbc;
}

size_t AddStreamTo(UserData& data, FlowBoundaryCondition& fbc, std::unique_ptr<IBoundaryStream> stream,
                   const std::string& name) {
  stream->name_ = name;
  stream->SetDirection(fbc.direction_);
  SeedZeroMoleFractions(data, stream->mole_fraction);
  IBoundaryStream* raw = stream.get();
  fbc.streams_.push_back(std::move(stream));
  data.cycle.EnsureIds();
  return raw->endpoint_id_;
}

Cycle::EndpointHandle FindEndpoint(UserData& data, size_t endpoint) {
  auto h = data.cycle.FindEndpoint(endpoint);
  if (!h) throw std::invalid_argument("no stream or pressure boundary with endpoint ID " + std::to_string(endpoint));
  return *h;
}

}  // namespace

// ---- kind names -------------------------------------------------------------------
// The model families' lists are their descriptors' tags (objects/model_kinds.h).

std::vector<std::string> IsothermKinds() {
  std::vector<std::string> out;
  for (auto t : AllIsothermTypes())
    if (IsSupportedIsothermKind(t)) out.push_back(IsothermKind(t).tag);
  return out;
}

const std::vector<std::string>& RateModelKinds() { return KindTags(ModelFamily::RateModel); }
const std::vector<std::string>& RateCoefficientKinds() {
  static const std::vector<std::string> k = [] {
    std::vector<std::string> out;
    for (const auto& d : KindDescriptors(ModelFamily::RateCoefficient))
      if (!d.legacy) out.push_back(d.tag);
    return out;
  }();
  return k;
}
const std::vector<std::string>& RateCoefficientPresets() {
  static const std::vector<std::string> k = [] {
    std::vector<std::string> out;
    for (const auto& p : ResistanceKind().presets) out.push_back(p.tag);
    return out;
  }();
  return k;
}
const std::vector<std::string>& MixingRuleKinds() {
  static const std::vector<std::string> k{"none", "iast"};
  return k;
}
const std::vector<std::string>& MomentumKinds() { return KindTags(ModelFamily::Momentum); }
const std::vector<std::string>& FilmCorrelationKinds() { return adsim::FilmCorrelationKinds(); }
const std::vector<std::string>& LayerKinds() {
  static const std::vector<std::string> k{"packed", "monolith", "laminate"};
  return k;
}
const std::vector<std::string>& ChannelShapeKinds() {
  static const std::vector<std::string> k{"square", "circular"};
  return k;
}
const std::vector<std::string>& DispersionKinds() { return KindTags(ModelFamily::Dispersion); }
// Offered kinds only: yagi_kunii (legacy) still loads and SetHeatDispersion
// still accepts it, but it is not listed.
const std::vector<std::string>& HeatDispersionKinds() {
  static const std::vector<std::string> k = [] {
    std::vector<std::string> out;
    for (const auto& d : KindDescriptors(ModelFamily::HeatDispersion))
      if (!d.legacy) out.push_back(d.tag);
    return out;
  }();
  return k;
}
const std::vector<std::string>& InternalHeatTransferKinds() { return KindTags(ModelFamily::InternalHeatTransfer); }
// Offered kinds only: holman (legacy) still loads and SetExternalHeatTransfer
// still accepts it, but it is not listed.
const std::vector<std::string>& ExternalHeatTransferKinds() {
  static const std::vector<std::string> k = [] {
    std::vector<std::string> out;
    for (const auto& d : KindDescriptors(ModelFamily::ExternalHeatTransfer))
      if (!d.legacy) out.push_back(d.tag);
    return out;
  }();
  return k;
}
const std::vector<std::string>& ParticleHeatTransferKinds() { return KindTags(ModelFamily::ParticleHeatTransfer); }
const std::vector<std::string>& ThermalEquilibriumKinds() {
  static const std::vector<std::string> k{"lte", "ltne"};
  return k;
}
const std::vector<std::string>& BedShapeKinds() {
  static const std::vector<std::string> k{"cylinder", "square", "rectangle", "tapered", "radial_annulus"};
  return k;
}
const std::vector<std::string>& WallMaterialKinds() {
  static const std::vector<std::string> k{"custom",           "ss316l",         "ss304",       "ss304l",
                                          "carbon_steel_a106", "carbon_steel_a53", "hastelloy_c276",
                                          "inconel_625",       "aluminium_6061",  "titanium_gr2"};
  return k;
}
const std::vector<std::string>& WallBoundaryKinds() {
  static const std::vector<std::string> k{"zero_flux", "fixed"};
  return k;
}
const std::vector<std::string>& ProfileKinds() { return KindTags(ModelFamily::Profile); }
const std::vector<std::string>& FlowKinds() { return KindTags(ModelFamily::Flow); }
const std::vector<std::string>& PumpKinds() { return KindTags(ModelFamily::Pump); }
const std::vector<std::string>& PumpEnergyKinds() { return KindTags(ModelFamily::PumpEnergy); }
const std::vector<std::string>& PumpEfficiencyKinds() { return KindTags(ModelFamily::PumpEfficiency); }
const std::vector<std::string>& PumpPowerKinds() { return KindTags(ModelFamily::PumpPower); }
const std::vector<std::string>& ValveLawKinds() {
  static const std::vector<std::string> k{"linear", "liquid_isa"};  // ValveLaw order
  return k;
}

namespace {
// UnitCategory values are not contiguous (Custom = 8 sits in the middle).
const std::vector<std::pair<std::string, UnitCategory>>& VariableCategories() {
  using U = UnitCategory;
  static const std::vector<std::pair<std::string, UnitCategory>> k{
      {"dimensionless", U::Dimensionless},
      {"time", U::Time},
      {"length", U::Length},
      {"temperature", U::Temperature},
      {"pressure", U::Pressure},
      {"energy", U::Energy},
      {"specific_molar_energy", U::SpecificMolarEnergy},
      {"inverse_time", U::InverseTime},
      {"velocity", U::Velocity},
      {"volumetric_flow_rate", U::VolumetricFlowRate},
      {"molar_flow_rate", U::MolarFlowRate},
      {"mass_flow_rate", U::MassFlowRate},
      {"mole_fraction", U::MoleFraction},
      {"viscosity", U::Viscosity},
      {"density", U::Density},
      {"molar_concentration", U::MolarConcentration},
      {"heat_capacity", U::HeatCapacity},
      {"molar_mass", U::MolarMass},
      {"thermal_conductivity", U::ThermalConductivity},
      {"heat_transfer_coefficient", U::HeatTransferCoefficient},
      {"pressure_gradient", U::PressureGradient},
      {"adsorbed_concentration", U::AdsorbedConcentration},
      {"mass", U::Mass},
      {"volume", U::Volume},
      {"molar_amount", U::MolarAmount},
      {"area", U::Area},
      {"diffusivity", U::Diffusivity},
      {"specific_energy", U::SpecificEnergy},
      {"mass_concentration", U::MassConcentration},
      {"custom", U::Custom},
  };
  return k;
}
}  // namespace

const std::vector<std::string>& VariableCategoryKinds() {
  static const std::vector<std::string> k = [] {
    std::vector<std::string> out;
    for (const auto& [name, category] : VariableCategories()) out.push_back(name);
    return out;
  }();
  return k;
}

std::string VariableCategoryKind(UnitCategory category) {
  for (const auto& [name, c] : VariableCategories())
    if (c == category) return name;
  return "custom";
}

// ---- components and adsorbents --------------------------------------------------------

void AddComponent(UserData& data, const std::string& name) {
  std::string err;
  if (!AddComponentToDeck(data, name, err)) throw std::invalid_argument(err);
  data.kpi_config.SyncToComponents(data.fluid.components_);
}

void DefineUserComponent(UserData& data, const std::string& name, double molar_mass, const std::string& formula,
                         double molar_volume, double diffusivity) {
  std::string err;
  if (!adsim::DefineUserComponent(data, {name, molar_mass, formula, molar_volume, diffusivity}, err))
    throw std::invalid_argument(err);
  data.kpi_config.SyncToComponents(data.fluid.components_);
}

AdsorbentID AddAdsorbent(UserData& data, const std::string& name) {
  // No layer is seeded here: a layer gets its adsorbents from SetLayerComposition.
  const AdsorbentID id = data.adsorbent_directory.Add(name);
  data.adsorbent_directory.Get(id).adsorption_source_.Initialise(data.fluid);
  return id;
}

void SetIsotherm(UserData& data, AdsorbentID adsorbent, const std::string& kind,
                 const std::vector<std::string>& components) {
  IsothermType type{};
  if (!KindFromString(kind, type) || !IsSupportedIsothermKind(type))
    KindIndex(IsothermKinds(), kind, "isotherm");  // throws with the list
  if (components.empty()) throw std::invalid_argument("SetIsotherm needs at least one component");
  for (const auto& c : components) CheckComponent(data, c);
  GetAdsorbent(data, adsorbent).adsorption_source_.AssignIsotherm(components, type);
}

void SetMixingRule(UserData& data, AdsorbentID adsorbent, const std::string& kind) {
  GetAdsorbent(data, adsorbent).adsorption_source_.mixing_rule_ =
      KindEnum<MixingRule>(MixingRuleKinds(), kind, "mixing rule");
}

void SetDesorptionParameters(UserData& data, AdsorbentID adsorbent, const std::string& component,
                             const std::vector<std::string>& names) {
  AdsorptionSource& source = GetAdsorbent(data, adsorbent).adsorption_source_;
  if (names.empty()) {
    source.desorption_params_.erase(component);
    return;
  }
  IIsotherm* iso = source.FindIsotherm(component);
  if (!iso) throw std::invalid_argument("adsorbent " + std::to_string(adsorbent) + " has no isotherm for " + component);
  const auto fields = IsothermFields(iso, component);
  std::map<std::string, ExpressionParam> next;
  const auto& old = source.desorption_params_[component];
  for (const auto& name : names) {
    auto f = std::find_if(fields.begin(), fields.end(), [&](const auto& x) { return x.first == name; });
    if (f == fields.end()) {
      std::string valid;
      for (const auto& x : fields) valid += (valid.empty() ? "" : ", ") + x.first;
      throw std::invalid_argument("the " + std::string(IsothermKindString(iso->GetIsothermType())) +
                                  " isotherm has no parameter '" + name + "'; one of: " + valid);
    }
    auto o = old.find(name);
    if (o != old.end()) next.emplace(name, o->second);
    else next.emplace(name, *f->second);  // value and expression text
  }
  source.desorption_params_[component] = std::move(next);
}

void SetIsothermBranch(UserData& data, size_t step, const std::string& branch) {
  Step& s = GetStep(data, step);
  if (branch == "adsorption") s.isotherm_branch_ = IsothermBranch::Adsorption;
  else if (branch == "desorption") s.isotherm_branch_ = IsothermBranch::Desorption;
  else throw std::invalid_argument("unknown isotherm branch '" + branch + "'; one of: adsorption, desorption");
}

namespace {
// A coefficient kind tag (series_resistance) or a preset tag (a former kind).
MassTransferCoefficientType CoefficientKindOrPreset(const std::string& tag) {
  const auto& tags = KindTags(ModelFamily::RateCoefficient);
  const auto it = std::find(tags.begin(), tags.end(), tag);
  if (it != tags.end()) return static_cast<MassTransferCoefficientType>(it - tags.begin());
  std::string valid;
  for (const auto& k : RateCoefficientKinds()) valid += (valid.empty() ? "" : ", ") + k;
  for (const auto& k : RateCoefficientPresets()) valid += ", " + k;
  throw std::invalid_argument("unknown rate coefficient kind '" + tag + "'; one of: " + valid);
}
}  // namespace

void SetRateModel(UserData& data, AdsorbentID adsorbent, const std::string& component, const std::string& model,
                  const std::string& coefficient) {
  CheckComponent(data, component);
  auto m = CreateMassTransferModel(KindEnum<MassTransferModelType>(RateModelKinds(), model, "rate model"));
  m->mtc_model_ = CreateMassTransferCoefficientModel(
      CoefficientKindOrPreset(coefficient));
  // A dual-rate model's slow site: the same coefficient kind, a copy of the
  // fast site's values until set (registry leaves slow_<name>).
  if (auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(m.get())) {
    dual->slow_mtc_model_.reset();
    dual->SyncSlowSite();
  }
  GetAdsorbent(data, adsorbent).adsorption_source_.mass_transfer_models_[component] = std::move(m);
}

// ---- reactions ---------------------------------------------------------------------------

namespace {
Reaction& GetReaction(UserData& data, AdsorbentID solid, ReactionID reaction) {
  Adsorbent& ads = GetAdsorbent(data, solid);
  Reaction* r = ads.reaction_source_.Find(reaction);
  if (!r)
    throw std::invalid_argument("no reaction with ID " + std::to_string(reaction) + " on adsorbent '" +
                                ads.name_ + "'");
  return *r;
}

ReactionRateType RateKind(const std::string& kind) {
  ReactionRateType t{};
  if (!ReactionRateKindFromString(kind, t)) KindIndex(ReactionRateKinds(), kind, "reaction rate");  // throws
  return t;
}

// Species keys: "<C>" (gas) or "<C>*" (adsorbed on the solid); C must be a
// component of the deck.
void CheckStoichiometry(const UserData& data, const std::map<std::string, double>& nu) {
  for (const auto& [key, v] : nu) {
    CheckComponent(data, SplitSpeciesKey(key).first);
    if (!std::isfinite(v)) throw std::invalid_argument("the coefficient of " + key + " is not finite");
  }
}

LhhwRate& Lhhw(Reaction& r) {
  auto* l = dynamic_cast<LhhwRate*>(r.rate_.get());
  if (!l) throw std::invalid_argument("reaction '" + r.name_ + "' does not use the lhhw rate kind");
  return *l;
}

LhhwDenominator& Denominator(const Reaction& r, LhhwRate& l, size_t k) {
  if (k < 1 || k > l.denominators_.size())
    throw std::invalid_argument("reaction '" + r.name_ + "' has no denominator " + std::to_string(k));
  return l.denominators_[k - 1];
}
}  // namespace

std::vector<std::string> ReactionRateKinds() {
  std::vector<std::string> out;
  for (auto t : kAllReactionRateKinds) out.emplace_back(ReactionRateKindString(t));
  return out;
}
const std::vector<std::string>& ReactionBasisKinds() {
  static const std::vector<std::string> k{"partial_pressure", "concentration"};
  return k;
}
const std::vector<std::string>& EffectivenessKinds() {
  static const std::vector<std::string> k{"constant", "thiele", "dusty_gas"};
  return k;
}

ReactionID AddReaction(UserData& data, AdsorbentID solid, const std::string& name,
                       const std::map<std::string, double>& nu, const std::string& kind) {
  Adsorbent& ads = GetAdsorbent(data, solid);
  const ReactionRateType type = RateKind(kind);
  CheckStoichiometry(data, nu);
  const ReactionID id = ads.reaction_source_.Add(name, nu, type);
  ads.reaction_source_.SyncReferenceCapacities();
  return id;
}

void SetReactionKind(UserData& data, AdsorbentID solid, ReactionID reaction, const std::string& kind) {
  const ReactionRateType type = RateKind(kind);
  GetReaction(data, solid, reaction).SetRateType(type);
  GetAdsorbent(data, solid).reaction_source_.SyncReferenceCapacities();
}

void SetReactionStoichiometry(UserData& data, AdsorbentID solid, ReactionID reaction,
                              const std::map<std::string, double>& nu) {
  Reaction& r = GetReaction(data, solid, reaction);
  CheckStoichiometry(data, nu);
  if (r.effectiveness_.mode_ != EffectivenessMode::Constant)
    for (const auto& [key, v] : nu)
      if (IsAdsorbedKey(key) && v != 0.0)
        throw std::invalid_argument(
            "reaction '" + r.name_ + "' uses the " +
            (r.effectiveness_.mode_ == EffectivenessMode::DustyGas ? "dusty-gas" : "Thiele") +
            " effectiveness, which has no meaning for an adsorbed species; set its effectiveness to constant first");
  r.SetStoichiometry(nu);
  GetAdsorbent(data, solid).reaction_source_.SyncReferenceCapacities();
}

void SetReactionBasis(UserData& data, AdsorbentID solid, ReactionID reaction, const std::string& basis) {
  GetReaction(data, solid, reaction).basis_ = KindEnum<RateBasis>(ReactionBasisKinds(), basis, "reaction basis");
}

void SetEffectiveness(UserData& data, AdsorbentID solid, ReactionID reaction, const std::string& mode,
                      const std::string& key_component) {
  Reaction& r = GetReaction(data, solid, reaction);
  const auto m = KindEnum<EffectivenessMode>(EffectivenessKinds(), mode, "effectiveness");
  std::string err;
  if (m != EffectivenessMode::Constant && (r.HasAdsorbedSpecies() || r.RateReadsLoading())) {
    SetReactionEffectiveness(data, solid, reaction, m, key_component, err);  // refused, with the reason
    throw std::invalid_argument(err);
  }
  if (m != EffectivenessMode::Constant) {
    auto it = r.nu_.find(key_component);
    if (it == r.nu_.end() || !(it->second < 0.0))
      throw std::invalid_argument("the " + std::string(m == EffectivenessMode::DustyGas ? "dusty-gas" : "Thiele") +
                                  " effectiveness needs a key reactant of reaction '" + r.name_ + "'; '" +
                                  key_component + "' is not one");
  }
  // The adsorbed-species and loading refusals and the pore-radius seed are
  // the edit cascade's (SetReactionEffectiveness).
  if (!SetReactionEffectiveness(data, solid, reaction, m, key_component, err)) throw std::invalid_argument(err);
}

size_t AddDenominator(UserData& data, AdsorbentID solid, ReactionID reaction) {
  LhhwRate& l = Lhhw(GetReaction(data, solid, reaction));
  l.denominators_.emplace_back();
  return l.denominators_.size();
}

void RemoveDenominator(UserData& data, AdsorbentID solid, ReactionID reaction, size_t k) {
  Reaction& r = GetReaction(data, solid, reaction);
  LhhwRate& l = Lhhw(r);
  Denominator(r, l, k);  // throws when absent
  if (l.denominators_.size() == 1)
    throw std::invalid_argument("reaction '" + r.name_ + "' keeps at least one denominator");
  l.denominators_.erase(l.denominators_.begin() + static_cast<std::ptrdiff_t>(k - 1));
}

size_t AddAdsorptionTerm(UserData& data, AdsorbentID solid, ReactionID reaction, size_t denominator) {
  Reaction& r = GetReaction(data, solid, reaction);
  LhhwDenominator& den = Denominator(r, Lhhw(r), denominator);
  LhhwAdsorptionTerm term;
  // An exponent entry (0) for every component of the deck, so each can be set
  // through the registry (denominator[k].adsorption[j].exponent[C]); zeros do
  // not count as use.
  for (const auto& c : data.fluid.components_) term.exponent_.emplace(c, 0.0);
  for (const auto& [c, v] : r.nu_) term.exponent_.emplace(c, 0.0);
  den.adsorption_.push_back(std::move(term));
  return den.adsorption_.size();
}

void RemoveAdsorptionTerm(UserData& data, AdsorbentID solid, ReactionID reaction, size_t j, size_t denominator) {
  Reaction& r = GetReaction(data, solid, reaction);
  LhhwDenominator& den = Denominator(r, Lhhw(r), denominator);
  if (j < 1 || j > den.adsorption_.size())
    throw std::invalid_argument("reaction '" + r.name_ + "' has no adsorption term " + std::to_string(j) +
                                " in denominator " + std::to_string(denominator));
  den.adsorption_.erase(den.adsorption_.begin() + static_cast<std::ptrdiff_t>(j - 1));
}

void RemoveReaction(UserData& data, AdsorbentID solid, ReactionID reaction) {
  GetReaction(data, solid, reaction);  // throws when absent
  auto& source = GetAdsorbent(data, solid).reaction_source_;
  source.Remove(reaction);
  source.SyncReferenceCapacities();
}

// ---- sorbent degradation -------------------------------------------------------------

namespace {
ReactionRateType DegradationKind(const std::string& kind) {
  KindIndex(DegradationRateKinds(), kind, "degradation rate");  // throws for another kind
  ReactionRateType t{};
  ReactionRateKindFromString(kind, t);
  return t;
}

void Check(bool ok, const std::string& err) {
  if (!ok) throw std::invalid_argument(err);
}
}  // namespace

const std::vector<std::string>& DegradationRateKinds() {
  static const std::vector<std::string> k{"power_law", "lhhw", "expression"};
  return k;
}

std::size_t AddDegradationMechanism(UserData& data, AdsorbentID adsorbent, const std::string& name,
                                    const std::string& target, const std::string& kind) {
  const ReactionRateType t = DegradationKind(kind);
  std::size_t id = 0;
  std::string err;
  Check(adsim::AddDegradationMechanism(data, adsorbent, name, target, t, id, err), err);
  return id;
}

void SetDegradationKind(UserData& data, AdsorbentID adsorbent, std::size_t mechanism, const std::string& kind) {
  const ReactionRateType t = DegradationKind(kind);
  std::string err;
  Check(adsim::SetDegradationRateKind(data, adsorbent, mechanism, t, err), err);
}

void SetDegradationTarget(UserData& data, AdsorbentID adsorbent, std::size_t mechanism, const std::string& target) {
  std::string err;
  Check(adsim::SetDegradationTarget(data, adsorbent, mechanism, target, err), err);
}

void SetDegradationOrders(UserData& data, AdsorbentID adsorbent, std::size_t mechanism,
                          const std::map<std::string, double>& orders) {
  std::string err;
  // Check every entry before changing anything.
  for (const auto& [c, n] : orders) {
    if (c.empty() || c.back() == '*')
      throw std::invalid_argument("a degradation order names a gas component, not '" + c + "'");
    if (!std::isfinite(n)) throw std::invalid_argument("the order of " + c + " is not finite");
  }
  Adsorbent& ads = GetAdsorbent(data, adsorbent);
  DegradationMechanism* m = ads.degradation_.Find(mechanism);
  if (!m)
    throw std::invalid_argument("no degradation mechanism with ID " + std::to_string(mechanism) + " on adsorbent '" +
                                ads.name_ + "'");
  if (m->rate_ && m->rate_->GetType() == ReactionRateType::Expression && !orders.empty())
    throw std::invalid_argument("degradation mechanism '" + m->name_ +
                                "' uses an expression rate, which has no orders");
  std::vector<std::string> old;
  for (auto& [leaf, param] : ReactionRateFields(m->rate_.get()))
    if (leaf.rfind("order[", 0) == 0) old.push_back(leaf.substr(6, leaf.size() - 7));
  for (const auto& c : old) Check(adsim::RemoveDegradationOrder(data, adsorbent, mechanism, c, err), err);
  for (const auto& [c, n] : orders) Check(adsim::SetDegradationOrder(data, adsorbent, mechanism, c, n, err), err);
}

void SetInitialActivity(UserData& data, AdsorbentID adsorbent, const std::string& target, double activity) {
  std::string err;
  Check(adsim::SetDegradationInitialActivity(data, adsorbent, target, activity, err), err);
}

void RemoveDegradationMechanism(UserData& data, AdsorbentID adsorbent, std::size_t mechanism) {
  std::string err;
  Check(adsim::RemoveDegradationMechanism(data, adsorbent, mechanism, err), err);
}

// ---- column -------------------------------------------------------------------------------

void SetBedShape(UserData& data, const std::string& kind) {
  switch (KindIndex(BedShapeKinds(), kind, "bed shape")) {
    case 0: data.bed.shape_ = CylinderBed{}; break;
    case 1: data.bed.shape_ = SquareBed{}; break;
    case 2: data.bed.shape_ = RectangularBed{}; break;
    case 3: data.bed.shape_ = TaperedBed{}; break;
    default: data.bed.shape_ = RadialAnnulusBed{}; break;
  }
}

void SetWallMaterial(UserData& data, const std::string& kind) {
  data.bed.wall_.ApplyMaterial(KindEnum<WallMaterial>(WallMaterialKinds(), kind, "wall material"));
}

void SetWallBoundary(UserData& data, const std::string& kind) {
  data.bed.equations_.wall_temperature_boundary_condition_ = CreateWallTemperatureBoundaryCondition(
      KindEnum<WallTemperatureBoundaryConditionType>(WallBoundaryKinds(), kind, "wall boundary"));
}

void SetThermalEquilibrium(UserData& data, const std::string& kind) {
  data.bed.equations_.thermal_equilibrium_mode_ =
      KindEnum<ThermalEquilibriumMode>(ThermalEquilibriumKinds(), kind, "thermal equilibrium");
}

void SetParticleHeatTransfer(UserData& data, const std::string& kind) {
  data.bed.equations_.particle_heat_transfer_model_ = CreateParticleHeatTransferModel(
      KindEnum<ParticleHeatTransferType>(ParticleHeatTransferKinds(), kind, "particle heat transfer"));
}

size_t AddLayer(UserData& data, const std::string& name) {
  const LayerID id = data.bed.layers_.Add(name);
  data.bed.layers_.Get(id).composition_.clear();
  return id;
}

void SetLayerComposition(UserData& data, size_t layer,
                         const std::vector<std::pair<AdsorbentID, double>>& composition) {
  auto& l = GetLayer(data, layer);
  for (const auto& [id, fraction] : composition) {
    (void)fraction;
    GetAdsorbent(data, id);  // throws for an unknown ID
  }
  l.composition_.clear();
  for (const auto& [id, fraction] : composition) l.composition_[id] = fraction;
}

void SetMomentum(UserData& data, size_t layer, const std::string& kind) {
  GetLayer(data, layer).momentum_model_ = KindEnum<MomentumModel>(MomentumKinds(), kind, "momentum");
}

void SetFilmCorrelation(UserData& data, size_t layer, const std::string& kind) {
  GetLayer(data, layer).film_correlation_ =
      KindEnum<FilmCorrelation>(FilmCorrelationKinds(), kind, "film correlation");
}

void SetLayerKind(UserData& data, size_t layer, const std::string& kind) {
  auto& l = GetLayer(data, layer);
  const LayerKind before = l.kind_;
  l.kind_ = KindEnum<LayerKind>(LayerKinds(), kind, "layer kind");
  if (l.kind_ == before) return;
  auto& bed_eqs = data.bed.equations_;
  auto particle_type = [&]() -> int {
    return bed_eqs.particle_heat_transfer_model_ ? static_cast<int>(bed_eqs.particle_heat_transfer_model_->GetModelType()) : -1;
  };
  if (l.IsStructured() && before == LayerKind::Packed) {
    // Channel closures: Taylor-Aris dispersion and the film gas-solid model.
    l.equations_.dispersion_model_ = std::make_unique<DispersionModelTaylorAris>();
    // Channel heat conduction, and a constant wall coefficient in place of a
    // packed-bed correlation (Dixon, Leva, ...); a constant one keeps its value.
    l.equations_.heat_dispersion_model_ = std::make_unique<HeatDispersionModelChannel>();
    if (!dynamic_cast<ConstantInternalHeatTransferModel*>(l.equations_.internal_heat_transfer_model_.get()))
      l.equations_.internal_heat_transfer_model_ = std::make_unique<ConstantInternalHeatTransferModel>();
    if (particle_type() != static_cast<int>(ParticleHeatTransferType::FILM))
      bed_eqs.particle_heat_transfer_model_ = CreateParticleHeatTransferModel(ParticleHeatTransferType::FILM);
  } else if (!l.IsStructured()) {
    // Back to a packed bed: the packed defaults (a new layer's dispersion
    // model; the constant gas-solid model once no structured layer remains).
    if (dynamic_cast<DispersionModelTaylorAris*>(l.equations_.dispersion_model_.get()))
      l.equations_.dispersion_model_ = std::make_unique<DispersionModelConstant>();
    if (dynamic_cast<HeatDispersionModelChannel*>(l.equations_.heat_dispersion_model_.get()))
      l.equations_.heat_dispersion_model_ = std::make_unique<HeatDispersionModelConstant>();
    bool any_structured = false;
    for (const auto& other : data.bed.layers_.layers_) any_structured = any_structured || other.IsStructured();
    if (!any_structured && particle_type() == static_cast<int>(ParticleHeatTransferType::FILM))
      bed_eqs.particle_heat_transfer_model_ = CreateParticleHeatTransferModel(ParticleHeatTransferType::CONSTANT);
  }
}

void SetChannelShape(UserData& data, size_t layer, const std::string& shape) {
  GetLayer(data, layer).structured_.channel_shape_ = KindEnum<ChannelShape>(ChannelShapeKinds(), shape, "channel shape");
}

void SetDispersion(UserData& data, size_t layer, const std::string& kind) {
  GetLayer(data, layer).equations_.dispersion_model_ =
      CreateAxialDispersionModel(KindEnum<AxialDispersionType>(DispersionKinds(), kind, "dispersion"));
}

void SetHeatDispersion(UserData& data, size_t layer, const std::string& kind) {
  GetLayer(data, layer).equations_.heat_dispersion_model_ = CreateAxialHeatDispersionModel(
      KindEnum<AxialHeatDispersionType>(KindTags(ModelFamily::HeatDispersion), kind, "heat dispersion"));
}

void SetInternalHeatTransfer(UserData& data, size_t layer, const std::string& kind) {
  GetLayer(data, layer).equations_.internal_heat_transfer_model_ = CreateInternalHeatTransferModel(
      KindEnum<InternalHeatTransferType>(InternalHeatTransferKinds(), kind, "internal heat transfer"));
}

void SetExternalHeatTransfer(UserData& data, size_t layer, const std::string& kind) {
  GetLayer(data, layer).equations_.external_heat_transfer_model_ = CreateExternalHeatTransferModel(
      KindEnum<ExternalHeatTransferType>(KindTags(ModelFamily::ExternalHeatTransfer), kind, "external heat transfer"));
}

// ---- cycle ----------------------------------------------------------------------------------

size_t AddStep(UserData& data, const std::string& name) {
  for (const auto& s : data.cycle.step_list_)
    if (s.step_name_ == name) throw std::invalid_argument("the cycle already has a step named '" + name + "'");
  Step step;  // comes with a default pressure top and a one-stream bottom: replace both
  step.step_name_ = name;
  for (auto location : {BoundaryLocation::BOTTOM, BoundaryLocation::TOP}) {
    auto closed = std::make_shared<ClosedBoundaryCondition>();
    closed->location_ = location;
    EndOf(step, location) = std::move(closed);
  }
  data.cycle.step_list_.push_back(std::move(step));
  data.cycle.EnsureIds();
  return data.cycle.step_list_.back().id_;
}

void SetClosed(UserData& data, size_t step, const std::string& location) {
  Step& s = GetStep(data, step);
  ReplaceEnd(data, s, Location(location), std::make_shared<ClosedBoundaryCondition>());
}

size_t SetPressureBoundary(UserData& data, size_t step, const std::string& location, const std::string& direction,
                           const std::string& profile) {
  Step& s = GetStep(data, step);
  auto bc = std::make_shared<PressureBoundaryCondition>();
  bc->direction_ = Direction(direction);
  bc->pressure_ = MakeProfile(profile);
  SeedZeroMoleFractions(data, bc->mole_fraction_);
  PressureBoundaryCondition* raw = bc.get();
  ReplaceEnd(data, s, Location(location), std::move(bc));
  data.cycle.EnsureIds();
  return raw->endpoint_id_;
}

void SetFlowBoundary(UserData& data, size_t step, const std::string& location, const std::string& direction) {
  Step& s = GetStep(data, step);
  auto bc = std::make_shared<FlowBoundaryCondition>();
  bc->direction_ = Direction(direction);
  ReplaceEnd(data, s, Location(location), std::move(bc));
}

size_t AddStream(UserData& data, size_t step, const std::string& location, const std::string& name,
                 const std::string& flow, const std::string& profile) {
  auto& fbc = FlowEnd(data, step, location);
  auto stream = std::make_unique<BoundaryStream>();
  stream->boundary_flow_ = MakeFlow(flow, MakeProfile(profile));
  return AddStreamTo(data, fbc, std::move(stream), name);
}

size_t AddValveStream(UserData& data, size_t step, const std::string& location, const std::string& name,
                      const std::string& profile) {
  auto& fbc = FlowEnd(data, step, location);
  auto stream = std::make_unique<ValveBoundaryStream>();
  stream->boundary_value_ = MakeProfile(profile);
  return AddStreamTo(data, fbc, std::move(stream), name);
}

void SetValveLaw(UserData& data, size_t endpoint, const std::string& law) {
  auto h = FindEndpoint(data, endpoint);
  auto* valve = dynamic_cast<ValveBoundaryStream*>(h.stream);
  if (!valve)
    throw std::invalid_argument("endpoint " + std::to_string(endpoint) + " ('" + h.log_name +
                                "') is not a valve stream");
  valve->valve_.law_ = static_cast<ValveLaw>(KindIndex(ValveLawKinds(), law, "valve law"));
}

void SetTemperatureProfile(UserData& data, size_t endpoint, const std::string& profile) {
  auto h = FindEndpoint(data, endpoint);
  std::unique_ptr<IBoundaryValue> value;
  if (KindIndex(ProfileKinds(), profile, "profile") != 0) value = MakeProfile(profile);
  if (h.stream) h.stream->temperature_profile_ = std::move(value);
  else h.pressure->temperature_profile_ = std::move(value);
}

size_t AddPumpStream(UserData& data, size_t step, const std::string& location, const std::string& name,
                     const std::string& power, const std::string& energy, const std::string& efficiency) {
  auto& fbc = FlowEnd(data, step, location);
  auto stream = std::make_unique<PumpBoundaryStream>();
  stream->power_ = CreatePumpPowerModel(KindEnum<PumpPowerType>(PumpPowerKinds(), power, "pump power"));
  auto pump = CreatePump(fbc.direction_ == BoundaryDirection::INLET ? PumpType::COMPRESSOR : PumpType::VACUUM_PUMP);
  pump->use_pump_ = true;
  pump->energy_eq_ = CreateCompressorEnergyModel(KindEnum<CompressorEnergyType>(PumpEnergyKinds(), energy, "pump energy"));
  pump->efficiency_model_ =
      CreatePumpEfficiencyModel(KindEnum<PumpEfficiencyType>(PumpEfficiencyKinds(), efficiency, "pump efficiency"));
  stream->pump_ = std::move(pump);
  return AddStreamTo(data, fbc, std::move(stream), name);
}

void SetPumpSetpoint(UserData& data, size_t endpoint, const std::string& profile) {
  auto h = FindEndpoint(data, endpoint);
  auto* p = dynamic_cast<PumpBoundaryStream*>(h.stream);
  if (!p)
    throw std::invalid_argument("endpoint " + std::to_string(endpoint) + " ('" + h.log_name +
                                "') is not a pump-driven stream");
  if (profile == "none") {
    p->use_setpoint_ = false;
    return;
  }
  const auto kind = static_cast<BoundaryValueType>(KindIndex(ProfileKinds(), profile, "profile"));
  p->use_setpoint_ = true;
  std::string err;
  if (!SetProfileKind(data, endpoint, ProfileTarget::Pressure, kind, err)) throw std::invalid_argument(err);
}

void SetBufferTank(UserData& data, size_t endpoint, size_t source) {
  auto h = FindEndpoint(data, endpoint);
  BufferTankSource& tank = h.stream ? h.stream->buffer_tank_ : h.pressure->buffer_tank_;
  const Connection& connection = h.stream ? h.stream->connection_ : h.pressure->connection_;
  if (source == 0) {
    tank.Deactivate();
    return;
  }
  if (h.boundary->direction_ != BoundaryDirection::INLET)
    throw std::invalid_argument("endpoint " + std::to_string(endpoint) + " ('" + h.log_name +
                                "') is an outlet; only an inlet can draw from a buffer tank");
  if (connection.IsConnected())
    throw std::invalid_argument("endpoint " + std::to_string(endpoint) + " ('" + h.log_name +
                                "') is connected to another endpoint; it cannot also have a buffer tank");
  auto src = FindEndpoint(data, source);
  if (source == endpoint) throw std::invalid_argument("an endpoint cannot be its own buffer-tank source");
  std::string err;
  SetEndpointLine(data, endpoint, 0, err);  // the tank replaces the line
  tank.Activate(src.step->step_name_, src.summary_name);
  tank.source_step_id_ = src.step->id_;
  tank.source_endpoint_id_ = src.id;
}

size_t AddLine(UserData& data, const std::string& kind, const std::string& name) {
  static const std::vector<std::string> kinds = {"source", "sink"};
  for (const auto& l : data.cycle.lines_)
    if (l.name_ == name) throw std::invalid_argument("the cycle already has a line named '" + name + "'");
  const size_t id = adsim::AddLine(data, static_cast<LineKind>(KindIndex(kinds, kind, "line")), name);
  for (auto& [component, y] : data.cycle.FindLine(id)->mole_fraction_) y = 0.0;
  return id;
}

void SetLine(UserData& data, size_t endpoint, size_t line) {
  auto h = FindEndpoint(data, endpoint);
  const std::string who = "endpoint " + std::to_string(endpoint) + " ('" + h.log_name + "') ";
  if (line != 0 && (h.stream ? h.stream->connection_ : h.pressure->connection_).IsConnected())
    throw std::invalid_argument(who + "is connected to another endpoint; it cannot also have a line");
  if (line != 0 && (h.stream ? h.stream->buffer_tank_ : h.pressure->buffer_tank_).IsActive())
    throw std::invalid_argument(who + "draws from a buffer tank; it cannot also have a line");
  std::string err;
  if (!SetEndpointLine(data, endpoint, line, err)) throw std::invalid_argument(err);
}

void SetPump(UserData& data, size_t endpoint, const std::string& kind, const std::string& energy,
             const std::string& efficiency) {
  auto h = FindEndpoint(data, endpoint);
  std::unique_ptr<IPump>* slot = nullptr;
  if (h.pressure) {
    slot = &h.pressure->pump_;
  } else if (auto* s = dynamic_cast<BoundaryStream*>(h.stream)) {
    slot = &s->pump_;
  } else if (auto* p = dynamic_cast<PumpBoundaryStream*>(h.stream)) {
    if (KindIndex(PumpKinds(), kind, "pump") == 0)
      throw std::invalid_argument("endpoint " + std::to_string(endpoint) + " ('" + h.log_name +
                                  "') is a pump-driven stream, which always has a pump");
    slot = &p->pump_;
  } else {
    throw std::invalid_argument("endpoint " + std::to_string(endpoint) + " ('" + h.log_name +
                                "') is a valve stream, which has no pump");
  }
  const size_t k = KindIndex(PumpKinds(), kind, "pump");
  if (k == 0) {
    if (*slot) (*slot)->use_pump_ = false;
    return;
  }
  auto pump = CreatePump(static_cast<PumpType>(k - 1));
  pump->use_pump_ = true;
  pump->energy_eq_ = CreateCompressorEnergyModel(KindEnum<CompressorEnergyType>(PumpEnergyKinds(), energy, "pump energy"));
  pump->efficiency_model_ =
      CreatePumpEfficiencyModel(KindEnum<PumpEfficiencyType>(PumpEfficiencyKinds(), efficiency, "pump efficiency"));
  *slot = std::move(pump);
}

void Connect(UserData& data, size_t endpoint_a, size_t endpoint_b) {
  // Under a pair id no other connection uses (ConnectEndpoints).
  std::string err;
  if (!ConnectEndpoints(data, endpoint_a, endpoint_b, err))
    throw std::invalid_argument("cannot connect endpoints " + std::to_string(endpoint_a) + " and " +
                                std::to_string(endpoint_b) + ": " + err);
}

void SetEnergySource(UserData& data, size_t step, size_t layer, bool enabled) {
  GetLayer(data, layer);
  GetStep(data, step).energy_sources_[layer].enabled_ = enabled;
}

void SetHeatingMedium(UserData& data, size_t step, bool enabled, const std::string& profile) {
  const auto kind = static_cast<BoundaryValueType>(KindIndex(ProfileKinds(), profile, "profile"));
  Step& s = GetStep(data, step);
  s.heating_medium_.enabled_ = enabled;
  if (!enabled) return;
  std::string err;
  if (!SetHeatingMediumProfileKind(data, s.id_, kind, err)) throw std::invalid_argument(err);
}

void SetKPI(UserData& data, const std::string& component, const std::vector<size_t>& feed_endpoints,
            const std::vector<size_t>& product_endpoints, const std::vector<size_t>& recycle_endpoints) {
  CheckComponent(data, component);
  data.kpi_config.SyncToComponents(data.fluid.components_);
  ComponentKPIConfig* kpi = data.kpi_config.FindByComponent(component);
  if (!kpi) throw std::invalid_argument("no KPI entry for '" + component + "'");
  auto refs = [&](const std::vector<size_t>& ids) {
    std::vector<KPIEndpointRef> out;
    for (size_t id : ids) {
      KPIEndpointRef ref;
      ref.endpoint_id = id;
      if (!ref.Resolve(data.cycle.step_list_))
        throw std::invalid_argument("no stream or pressure boundary with endpoint ID " + std::to_string(id));
      out.push_back(ref);
    }
    return out;
  };
  kpi->tracked = true;
  kpi->feed_endpoints = refs(feed_endpoints);
  kpi->product_endpoints = refs(product_endpoints);
  kpi->recycle_endpoints = refs(recycle_endpoints);
}

void SetReactionKPI(UserData& data, const std::string& key_reactant, const std::vector<std::string>& products,
                    const std::string& basis) {
  ReactionKPIConfig rx;
  if (basis == "catalyst_mass") rx.basis = SpaceTimeYieldBasis::CATALYST_MASS;
  else if (basis == "bed_volume") rx.basis = SpaceTimeYieldBasis::BED_VOLUME;
  else throw std::invalid_argument("unknown space-time yield basis '" + basis + "' (catalyst_mass, bed_volume)");
  if (!key_reactant.empty()) {
    CheckComponent(data, key_reactant);
    rx.key_reactant = key_reactant;
  } else if (!products.empty()) {
    throw std::invalid_argument("reaction KPI products need a key reactant");
  }
  for (const auto& p : products) {
    CheckComponent(data, p);
    if (p == key_reactant) throw std::invalid_argument("'" + p + "' is the key reactant; it cannot be a product too");
    rx.SetProduct(p, true);
  }
  data.kpi_config.SyncToComponents(data.fluid.components_);
  data.kpi_config.reaction = std::move(rx);
}

// ---- user variables -----------------------------------------------------------------

void AddVariable(UserData& data, const std::string& name, const std::string& category,
                 const std::string& formula, const std::string& description) {
  const bool identifier = !name.empty() && (std::isalpha(static_cast<unsigned char>(name[0])) || name[0] == '_') &&
                          std::all_of(name.begin(), name.end(), [](char c) {
                            return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
                          });
  if (!identifier) throw std::invalid_argument("a variable name is letters, digits and _ ('" + name + "')");
  if (UserVariableRegistry::IsReservedName(name))
    throw std::invalid_argument("'" + name + "' is a built-in name (T, P, y, R, PI...); choose another");
  UserVariable var;
  var.name = name;
  var.unit_category = VariableCategories()[KindIndex(VariableCategoryKinds(), category, "variable category")].second;
  var.value_expr = formula;
  var.description = description;
  if (const UserVariable* old = data.variable_registry.Find(name)) var.value = old->value;
  data.variable_registry.Add(std::move(var));
}

}  // namespace adsim::build
