/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/equations/equation.h"
#include "adsim/objects/user_data.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/solver/state.h"

#include <algorithm>
#include <limits>


namespace adsim {

  namespace {
    // Transport properties some selected closure model reads during the
    // residual (see transport_properties.h), closed over their dependencies:
    // Sh reads Sc and Re, Sc reads Dm.
    unsigned TransportPropertiesRead(const Bed& bed, const AdsorbentDirectory& dir) {
      unsigned reads = kNoTransportProperties;
      const auto& particle = bed.equations_.particle_heat_transfer_model_;
      if (bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL && particle)
        reads |= particle->ReadsTransportProperties();
      for (const auto& layer : bed.layers_.layers_) {
        const auto& eq = layer.equations_;
        if (eq.dispersion_model_) reads |= eq.dispersion_model_->ReadsTransportProperties();
        if (eq.heat_dispersion_model_) reads |= eq.heat_dispersion_model_->ReadsTransportProperties();
        if (eq.internal_heat_transfer_model_) reads |= eq.internal_heat_transfer_model_->ReadsTransportProperties();
        if (eq.external_heat_transfer_model_) reads |= eq.external_heat_transfer_model_->ReadsTransportProperties();
        for (const auto& [ads_id, fraction] : layer.composition_) {
          for (const auto& [component, model] : dir.Get(ads_id).adsorption_source_.mass_transfer_models_)
            if (model && model->mtc_model_) reads |= model->mtc_model_->ReadsTransportProperties();
        }
      }
      // The Thiele effectiveness of a reaction reads the key reactant's Dm.
      for (const auto& layer : bed.layers_.layers_)
        for (const auto& [ads_id, fraction] : layer.composition_)
          if (dir.Contains(ads_id))
            for (const auto& r : dir.Get(ads_id).reaction_source_.reactions_)
              if (r.effectiveness_.mode_ == EffectivenessMode::Thiele) reads |= kMolecularDiffusion;
      // The external film of a reaction reads the key reactant's Dm and the
      // film Sherwood number.
      for (const auto& layer : bed.layers_.layers_)
        for (const auto& [ads_id, fraction] : layer.composition_)
          if (dir.Contains(ads_id))
            for (const auto& r : dir.Get(ads_id).reaction_source_.reactions_)
              if (r.effectiveness_.external_film_ == ExternalFilm::Correlation)
                reads |= kMolecularDiffusion | kSherwoodNumber;
      if (reads & kSherwoodNumber) reads |= kSchmidtNumber | kReynoldsNumber;
      if (reads & kSchmidtNumber) reads |= kMolecularDiffusion;
      return reads;
    }

    // True when `component` uses the Inert isotherm on adsorbent `ads_id`.
    bool InertIsothermPair(const AdsorbentDirectory& dir, AdsorbentID ads_id, const std::string& component) {
      if (!dir.Contains(ads_id)) return false;
      const auto& map = dir.Get(ads_id).adsorption_source_.IsothermMap();
      auto it = map.find(component);
      return it != map.end() && it->second == IsothermType::INERT;
    }

    // True when a reaction of adsorbent `ads_id` names the adsorbed species
    // of `component` (objects/reaction.h).
    bool ReactionNamesAdsorbed(const AdsorbentDirectory& dir, AdsorbentID ads_id, const std::string& component) {
      return dir.Contains(ads_id) && dir.Get(ads_id).reaction_source_.NamesAdsorbed(component);
    }

    // True when the loading of `component` on `ads_id` has no unknown: an
    // Inert isotherm and no reaction that names the adsorbed species (else
    // it is a reaction-only loading, an unknown with no transfer flux).
    bool InertPair(const AdsorbentDirectory& dir, AdsorbentID ads_id, const std::string& component) {
      return InertIsothermPair(dir, ads_id, component) && !ReactionNamesAdsorbed(dir, ads_id, component);
    }

    // True when some solid of some layer has a reaction.
    bool BedHasPerComponentDispersion(const Bed& bed) {
      for (const auto& layer : bed.layers_.layers_) {
        const auto& m = layer.equations_.dispersion_model_;
        if (m && m->PerComponent()) return true;
      }
      return false;
    }

    bool BedHasReactions(const Bed& bed, const AdsorbentDirectory& dir) {
      for (const auto& layer : bed.layers_.layers_)
        for (const auto& [ads_id, fraction] : layer.composition_)
          if (dir.Contains(ads_id) && !dir.Get(ads_id).reaction_source_.Empty()) return true;
      return false;
    }
  } // namespace

  // IndependentEquation implementations
  void IndependentEquation::Resize(size_t n_cells) {
    if (cell_type == CellType::CellFace) 
      n_cells--;
    var.resize(n_cells);
  }

  void IndependentEquation::Update(RunContext& context) {
    update_func(context);
  }

  size_t IndependentEquation::Size() const {
    return var.size();
  }

  // Equation implementations
  void Equation::SetInitialConditions(double x) {
    for (size_t i = 0; i < var.size(); i++) {
      var[i] = x;
      ddt_var[i] = 0.0;
      res_var[i] = 0.0;
    }
  }

  void Equation::SetSmoothInitialConditions(double x_inlet, double x_outlet) {
    for (size_t i = 0; i < var.size(); i++) {
      double xi = static_cast<double>(i) / (var.size() - 1);
      var[i] = x_inlet + (x_outlet - x_inlet) * xi;
      ddt_var[i] = 0.0;
      res_var[i] = 0.0;
    }
  }

  void Equation::Resize(size_t n_cells) {
    if (cell_type == CellType::CellFace)
      n_cells--;

    var.resize(n_cells);
    ddt_var.resize(n_cells);
    res_var.resize(n_cells);
  }

  bool Equation::IsActiveAt(size_t cell_idx, const std::vector<bool>* is_void_mask) const {
    if (cell_idx >= var.size()) return false;
    if (domain == EquationDomain::PorousMediaOnly
        && is_void_mask
        && cell_idx < is_void_mask->size()
        && (*is_void_mask)[cell_idx]) {
      return false;
    }
    if (active_mask
        && cell_idx < active_mask->size()
        && !(*active_mask)[cell_idx]) {
      return false;
    }
    return true;
  }

  void Equation::SetID(size_t& start_index, sunrealtype* id) {
    double x = 1.0;  // 1.0 = differential equation
    if (equation_type == EquationType::Algebraic) x = 0.0;  // 0.0 = algebraic constraint

    size_t N = Size();
    size_t end_idx = start_index + N;
    
    id[start_index] = 0.0; // Ghost cell
    for (size_t i = start_index + 1; i < end_idx - 1; i++) {
      id[i] = x;
    }
    id[end_idx - 1] = 0.0; // Ghost cell
    
    start_index += N;
  }

  double Equation::GetIDValue(size_t cell_idx) const {
    // Ghost cells (first and last) always have ID = 0.0
    size_t N = Size();
    if (cell_idx == 0 || cell_idx == N - 1) {
      return 0.0;
    }
    
    // Interior cells: differential = 1.0, algebraic = 0.0
    if (equation_type == EquationType::Algebraic) {
      return 0.0;
    }
    return 1.0;
  }

  void Equation::Pack(size_t& start_index, sunrealtype* y_data, sunrealtype* yp_data) const {
    size_t N = Size();
    for (size_t i = 0; i < N; i++) {
      y_data[start_index + i] = var[i];
      yp_data[start_index + i] = ddt_var[i];
    }
    start_index += N;
  }
  
  void Equation::PackResiduals(size_t& start_index, sunrealtype* res_data) const {
    size_t N = Size();
    for (size_t i = 0; i < N; i++) {
      res_data[start_index + i] = res_var[i];
    }
    start_index += N;
  }

  void Equation::Unpack(size_t& start_index, const sunrealtype* y_data, const sunrealtype* yp_data) {
    size_t N = Size();
    for (size_t i = 0; i < N; i++) {
      var[i] = y_data[start_index + i];
      ddt_var[i] = yp_data[start_index + i];
    }
    start_index += N;
  }
  
  RunContext::RunContext(UserData& data, Equations& equations)
    : data_(&data), equations_(&equations), state_(&equations.Run()) {}

  RunContext::RunContext(UserData& data, Equations& equations, adsim::State& state)
    : data_(&data), equations_(&equations), state_(&state) {
    equations.BindState(&state);
  }

  void Equations::BindState(State* state) {
    if (!state) {
      bound_state_ = nullptr;
      return;
    }
    State* current = bound_state_ ? bound_state_ : own_state_.get();
    if (current && current != state) state->AdoptRunData(std::move(*current));
    bound_state_ = state;
    own_state_.reset();
  }

  State& Equations::OwnState() const {
    if (!own_state_) own_state_ = std::make_shared<State>();
    return *own_state_;
  }

  void Equations::Initialise(const Fluid& fluid, const Bed& bed, const AdsorbentDirectory& dir) {
    equation_of_state = fluid.EquationOfStateForRun(cubic_override_ ? &*cubic_override_ : nullptr);
    // A real gas: C depends on the composition as well as on P and T, and
    // the balances carry its time derivative (dC/dt / C), so C is a
    // differential unknown with the pressure-explicit EOS residual, and the
    // pressure is algebraic (it appears in no time derivative but the energy
    // balance's pressure work).
    if (equation_of_state.real_gas) derived_concentration_ = false;
    domain_vectors.Initialise(bed, dir, fluid);
    equations_.clear();
    independent_equations_.clear();
    banded_slots_.clear();

    // Build the set of adsorbents present in the bed and their per-cell presence
    // masks. A per-adsorbent loading equation is active only in the cells of the
    // layers whose composition contains that adsorbent, plus the adjacent ghost
    // cell when that adsorbent occupies the first/last bed cell (matching the
    // ghost-mirroring residual in UpdateAdsorbedConcentration). For a
    // single-adsorbent bed this reproduces the legacy active-cell set exactly,
    // so the packed state vector is byte-for-byte unchanged.
    adsorbent_ids_.clear();
    adsorbent_cell_mask_.clear();
    {
      const int N = bed.GetNumberOfCells();
      for (const auto& layer : bed.layers_.layers_) {
        for (const auto& [ads_id, frac] : layer.composition_) {
          auto& mask = adsorbent_cell_mask_[ads_id];
          if (mask.empty()) mask.assign(N, false);
          for (int i = layer.domain_.start_index; i <= layer.domain_.end_index; ++i) {
            if (i >= 0 && i < N) mask[i] = true;
          }
        }
      }
      const int first_bed = bed.GetFirstBedCellIndex();
      const int last_bed = bed.GetLastBedCellIndex();
      for (auto& [ads_id, mask] : adsorbent_cell_mask_) {
        if (first_bed >= 0 && first_bed < N && mask[first_bed]) mask[0] = true;
        if (last_bed >= 0 && last_bed < N && mask[last_bed]) mask[N - 1] = true;
        adsorbent_ids_.push_back(ads_id);
      }
      std::sort(adsorbent_ids_.begin(), adsorbent_ids_.end());
    }

    const auto thermal_mode = bed.equations_.thermal_equilibrium_mode_;

    // Set solid_temperature equation type based on thermal mode
    if (thermal_mode == ThermalEquilibriumMode::LOCAL) {
      solid_temperature.SetEquationType(EquationType::Algebraic);
    } else {
      solid_temperature.SetEquationType(EquationType::Differential);
    }

    // Solid temperature only has physical meaning inside the packed bed.
    solid_temperature.SetDomain(EquationDomain::PorousMediaOnly);

    pressure.SetEquationType(pressure_differential_ && !equation_of_state.real_gas ? EquationType::Differential
                                                                                     : EquationType::Algebraic);

    // Isothermal runs drop the three temperature unknowns from the DAE: they
    // are not registered, so they are never packed, unpacked, given residuals
    // or Jacobian columns, and HoldIsothermalTemperature keeps their values at
    // T_iso (which is what every residual, isotherm and log reads).
    isothermal_ = bed.equations_.IsIsothermal();
    isothermal_temperature_ = 0.0;

    // Reduced unknowns (IDASettings): in LTE the solid temperature is the
    // algebraic constraint Ts = Tf, so it can be a copy of Tf instead of an
    // unknown; the gas concentration is C = P / (R T) in every cell (its time
    // derivative appears in no residual), so it can be derived from P and T.
    // Unregistered fields keep their storage and are refreshed from the
    // unpacked state by SyncDerivedFields.
    solid_temperature_aliased_ = alias_lte_solid_temperature_ && !isothermal_
                                 && thermal_mode == ThermalEquilibriumMode::LOCAL;

    // Registration order matters!
    if (!derived_concentration_) equations_.emplace_back(&concentration);
    equations_.emplace_back(&pressure);
    if (!isothermal_) {
      equations_.emplace_back(&fluid_temperature);
      if (!solid_temperature_aliased_) equations_.emplace_back(&solid_temperature);
      equations_.emplace_back(&wall_temperature);
    }
    equations_.emplace_back(&velocity);

    mole_fraction.clear();
    for (const auto& component : fluid.components_) {
      auto [it, inserted] = mole_fraction.emplace(
        std::piecewise_construct,
        std::forward_as_tuple(component),
        std::forward_as_tuple(
          component + " Mole Fraction",
          CellType::CellCentre,
          EquationType::Differential, 
          ADSIM_EQUATION_UPDATE(UpdateMoleFraction)(component),
          1e-8
        )
      );
      equations_.emplace_back(&it->second);
    }
    mole_fraction_ordered_.clear();
    for (const auto& component : fluid.components_) mole_fraction_ordered_.push_back(&mole_fraction.at(component));
    components_ordered_ = fluid.components_;
    real_gas_fields = RealGasFields{};

    ads_concentration.clear();
    inert_loadings_.clear();
    for (AdsorbentID ads_id : adsorbent_ids_) {
      const std::vector<bool>* mask = GetAdsorbentMask(ads_id);
      auto& comp_map = ads_concentration[ads_id];
      for (const auto& component : fluid.components_) {
        auto [it, inserted] = comp_map.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(
            component + " Adsorbed Concentration",
            CellType::CellCentre,
            EquationType::Differential,
            ADSIM_EQUATION_UPDATE(UpdateAdsorbedConcentration)(ads_id, component),
            1e-8
          )
        );
        it->second.SetDomain(EquationDomain::PorousMediaOnly);
        it->second.SetActiveMask(mask);
        // An inert pair has no loading to solve for: q = 0 throughout.
        if (InertPair(dir, ads_id, component)) inert_loadings_.push_back(&it->second);
        else equations_.emplace_back(&it->second);
      }
    }

    // Slow-site loadings of the dual-rate LDF components (only those whose
    // fast-site fraction is below 1), after every total loading: a deck
    // without one keeps its layout exactly.
    ads_concentration_slow.clear();
    fast_site_fraction_.clear();
    for (AdsorbentID ads_id : adsorbent_ids_) {
      if (!dir.Contains(ads_id)) continue;
      const auto& models = dir.Get(ads_id).adsorption_source_.mass_transfer_models_;
      const std::vector<bool>* mask = GetAdsorbentMask(ads_id);
      for (const auto& component : fluid.components_) {
        auto m = models.find(component);
        if (m == models.end() || !m->second || !m->second->HasSlowSite()) continue;
        if (InertIsothermPair(dir, ads_id, component)) continue;
        auto& comp_map = ads_concentration_slow[ads_id];
        auto [it, inserted] = comp_map.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(
            component + " Slow Adsorbed Concentration",
            CellType::CellCentre,
            EquationType::Differential,
            ADSIM_EQUATION_UPDATE(UpdateSlowAdsorbedConcentration)(ads_id, component),
            1e-8
          )
        );
        it->second.SetDomain(EquationDomain::PorousMediaOnly);
        it->second.SetActiveMask(mask);
        equations_.emplace_back(&it->second);
        fast_site_fraction_[ads_id][component] = m->second->FastSiteFraction();
      }
    }

    // The wall liquid film, after every other DAE field (a deck without it
    // keeps its layout exactly). Only the first condensing component: a deck
    // check allows one (Fluid::WallFilmChecks).
    wall_film_component_.clear();
    for (const auto& component : fluid.wall_film_.components) {
      if (std::find(fluid.components_.begin(), fluid.components_.end(), component) == fluid.components_.end())
        continue;
      wall_film_component_ = component;
      break;
    }
    if (HasWallFilm()) equations_.emplace_back(&wall_liquid_film);

    // The liquid hold-up on the solid, after the wall film (a deck without it
    // keeps its layout exactly). Only the first condensing component: a deck
    // check allows one (Fluid::HoldupChecks). Packed cells only.
    liquid_holdup_component_.clear();
    for (const auto& component : fluid.holdup_.components) {
      if (std::find(fluid.components_.begin(), fluid.components_.end(), component) == fluid.components_.end())
        continue;
      liquid_holdup_component_ = component;
      break;
    }
    liquid_holdup.SetDomain(EquationDomain::PorousMediaOnly);
    if (HasLiquidHoldup()) equations_.emplace_back(&liquid_holdup);

    molar_concentration.clear();
    for (const auto& component : fluid.components_) {
      auto [it, inserted] = molar_concentration.emplace(
        std::piecewise_construct,
        std::forward_as_tuple(component),
        std::forward_as_tuple(
          component + " Molar Concentration", 
          CellType::CellCentre, 
          ADSIM_EQUATION_UPDATE(UpdateMolarConcentration)(component)
        )
      );
      independent_equations_.emplace_back(&it->second);
    }

    molecular_diffusion.clear();
    for (const auto& component : fluid.components_) {
      auto [it, inserted] = molecular_diffusion.emplace(
        std::piecewise_construct,
        std::forward_as_tuple(component),
        std::forward_as_tuple(
          component + " Molecular Diffusion Coefficient",
          CellType::CellCentre,
          ADSIM_EQUATION_UPDATE(UpdateMolecularDiffusionCoefficient)(component)
        )
      );
      independent_equations_.emplace_back(&it->second);
    }

    independent_equations_.emplace_back(&total_mole_fraction);
    independent_equations_.emplace_back(&fluid_density);
    independent_equations_.emplace_back(&viscosity);
    independent_equations_.emplace_back(&heat_capacity);
    independent_equations_.emplace_back(&reynolds_number);
    independent_equations_.emplace_back(&schmidt_number);
    independent_equations_.emplace_back(&sherwood_number);
    independent_equations_.emplace_back(&fluid_thermal_conductivity);
    independent_equations_.emplace_back(&axial_thermal_conductivity);
    independent_equations_.emplace_back(&internal_heat_transfer_coefficient);
    independent_equations_.emplace_back(&external_heat_transfer_coefficient);
    if (thermal_mode == ThermalEquilibriumMode::NON_LOCAL) {
      independent_equations_.emplace_back(&particle_heat_transfer_coefficient);
    }
    independent_equations_.emplace_back(&molar_mass);
    independent_equations_.emplace_back(&volumetric_flow_rate);
    independent_equations_.emplace_back(&molar_flow_rate);
    independent_equations_.emplace_back(&approach_to_fluidisation);
    independent_equations_.emplace_back(&pressure_gradient);
    independent_equations_.emplace_back(&axial_dispersion_coefficient);

    // Per-component dispersion: D_ax,i after the shared coefficient (a layer
    // with one coefficient copies it), then the face drift sums, which read
    // every D_ax,i and every mole fraction.
    component_axial_dispersion.clear();
    per_component_dispersion_ = BedHasPerComponentDispersion(bed);
    if (per_component_dispersion_) {
      for (const auto& component : fluid.components_) {
        auto [it, inserted] = component_axial_dispersion.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(
            component + " Axial Dispersion Coefficient",
            CellType::CellCentre,
            ADSIM_EQUATION_UPDATE(UpdateComponentAxialDispersion)(component)
          )
        );
        independent_equations_.emplace_back(&it->second);
      }
      independent_equations_.emplace_back(&dispersion_drift);
    }

    mass_transfer_coefficient.clear();
    for (AdsorbentID ads_id : adsorbent_ids_) {
      auto& comp_map = mass_transfer_coefficient[ads_id];
      for (const auto& component : fluid.components_) {
        auto [it, inserted] = comp_map.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(
            component + " Mass Transfer Coefficient",
            CellType::CellCentre,
            ADSIM_EQUATION_UPDATE(UpdateMassTransferCoefficient)(ads_id, component)
          )
        );
        independent_equations_.emplace_back(&it->second);
      }
    }

    slow_mass_transfer_coefficient.clear();
    for (const auto& [ads_id, slow_map] : ads_concentration_slow) {
      auto& comp_map = slow_mass_transfer_coefficient[ads_id];
      for (const auto& component : fluid.components_) {
        if (slow_map.find(component) == slow_map.end()) continue;
        auto [it, inserted] = comp_map.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(
            component + " Slow Mass Transfer Coefficient",
            CellType::CellCentre,
            ADSIM_EQUATION_UPDATE(UpdateSlowMassTransferCoefficient)(ads_id, component)
          )
        );
        independent_equations_.emplace_back(&it->second);
      }
    }

    eq_ads_concentration.clear();
    for (AdsorbentID ads_id : adsorbent_ids_) {
      auto& comp_map = eq_ads_concentration[ads_id];
      for (const auto& component : fluid.components_) {
        auto [it, inserted] = comp_map.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(
            component + " Equilibrium Adsorbed Concentration",
            CellType::CellCentre,
            ADSIM_EQUATION_UPDATE(UpdateEquilibriumAdsorbedConcentration)(ads_id, component)
          )
        );
        independent_equations_.emplace_back(&it->second);
      }
    }

    // Reactions: registered only for a deck with some, after the fields they
    // read (state, Dm), before the logging-only sources.
    component_reaction_source.clear();
    reaction_fields.clear();
    reaction_loading_fields.clear();
    reaction_total_source.clear();
    has_reactions_ = BedHasReactions(bed, dir);
    if (has_reactions_) {
      for (const auto& component : fluid.components_) {
        component_reaction_source.emplace(
          std::piecewise_construct,
          std::forward_as_tuple(component),
          std::forward_as_tuple(component + " Reaction Source", CellType::CellCentre, NoUpdate()));
      }
      for (AdsorbentID ads_id : adsorbent_ids_) {
        if (!dir.Contains(ads_id)) continue;
        const Adsorbent& ads = dir.Get(ads_id);
        for (const auto& r : ads.reaction_source_.reactions_) {
          const std::string label = r.name_ + " Rate (" + ads.name_ + ")";
          reaction_fields.push_back(std::make_unique<ReactionField>(ReactionField{
            ads_id, r.id_, r.name_,
            IndependentEquation(label, CellType::CellCentre, NoUpdate()),
            IndependentEquation(r.name_ + " Extent Rate (" + ads.name_ + ")", CellType::CellCentre, NoUpdate())}));
        }
        // The loadings the reactions of this solid change (adsorbed species).
        for (const auto& component : fluid.components_) {
          if (!ads.reaction_source_.NamesAdsorbed(component)) continue;
          reaction_loading_fields.push_back(std::make_unique<ReactionLoadingField>(ReactionLoadingField{
            ads_id, component, InertIsothermPair(dir, ads_id, component),
            IndependentEquation(component + " Reaction Loading Source (" + ads.name_ + ")", CellType::CellCentre,
                                NoUpdate()),
            {}}));
        }
      }
      independent_equations_.emplace_back(&reaction_heat);
    }

    component_mass_source.clear();
    for (const auto& component : fluid.components_) {
      auto [it, inserted] = component_mass_source.emplace(
        std::piecewise_construct,
        std::forward_as_tuple(component),
        std::forward_as_tuple(
          component + " Component Mass Source",
          CellType::CellCentre,
          ADSIM_EQUATION_UPDATE(UpdateComponentMassSource)(component)
        )
      );
      independent_equations_.emplace_back(&it->second);
    }

    component_energy_source.clear();
    for (const auto& component : fluid.components_) {
      auto [it, inserted] = component_energy_source.emplace(
        std::piecewise_construct,
        std::forward_as_tuple(component),
        std::forward_as_tuple(
          component + " Component Energy Source",
          CellType::CellCentre,
          ADSIM_EQUATION_UPDATE(UpdateComponentEnergySource)(component)
        )
      );
      independent_equations_.emplace_back(&it->second);
    }

    // The totals sum the per-component sources, so register them after those.
    independent_equations_.emplace_back(&mass_source);
    independent_equations_.emplace_back(&energy_source);

    mole_fraction_face.clear();
    for (const auto& component : fluid.components_) {
      auto [it, inserted] = mole_fraction_face.emplace(
        std::piecewise_construct,
        std::forward_as_tuple(component),
        std::forward_as_tuple(
          component + " Mole Fraction Face",
          CellType::CellFace,
          ADSIM_EQUATION_UPDATE(UpdateMoleFractionFace)(component)
        )
      );
      independent_equations_.emplace_back(&it->second);
    }

    // Logging-only fields: no residual reads them, so they are skipped on
    // residual evaluations and computed only when the state is logged. Ordered
    // so each reads fields already updated in the same pass (pressure gradient
    // before approach to fluidisation, component sources before their totals).
    // Transport properties no selected model reads are only needed for the
    // log. Dm before Sc before Sh: each reads the one before.
    unsigned transport_reads = TransportPropertiesRead(bed, dir);
    // The film's k_w reads the gas conductivity and the condensing
    // component's diffusivity (the Lewis number).
    if (HasWallFilm()) transport_reads |= kMolecularDiffusion | kGasThermalConductivity;
    // The hold-up's k_c = f_c Sh D / l reads the film Sherwood number (and so
    // Sc and Re) and the condensing component's diffusivity.
    if (HasLiquidHoldup())
      transport_reads |= kSherwoodNumber | kSchmidtNumber | kReynoldsNumber | kMolecularDiffusion;
    diagnostic_equations_.clear();
    if (!(transport_reads & kMolecularDiffusion))
      for (const auto& component : fluid.components_)
        diagnostic_equations_.push_back(&molecular_diffusion.at(component));
    if (!(transport_reads & kReynoldsNumber)) diagnostic_equations_.push_back(&reynolds_number);
    if (!(transport_reads & kSchmidtNumber)) diagnostic_equations_.push_back(&schmidt_number);
    if (!(transport_reads & kSherwoodNumber)) diagnostic_equations_.push_back(&sherwood_number);
    if (!(transport_reads & kGasThermalConductivity)) diagnostic_equations_.push_back(&fluid_thermal_conductivity);

    diagnostic_equations_.push_back(&volumetric_flow_rate);
    diagnostic_equations_.push_back(&molar_flow_rate);
    for (const auto& component : fluid.components_)
      diagnostic_equations_.push_back(&component_mass_source.at(component));
    diagnostic_equations_.push_back(&mass_source);
    for (const auto& component : fluid.components_)
      diagnostic_equations_.push_back(&component_energy_source.at(component));
    diagnostic_equations_.push_back(&energy_source);
    diagnostic_equations_.push_back(&pressure_gradient);
    diagnostic_equations_.push_back(&approach_to_fluidisation);
    diagnostic_equations_.push_back(&total_mole_fraction);

    residual_independent_equations_.clear();
    for (auto* eq : independent_equations_) {
      if (std::find(diagnostic_equations_.begin(), diagnostic_equations_.end(), eq) == diagnostic_equations_.end())
        residual_independent_equations_.push_back(eq);
    }

    // Cache the adsorbed-phase terms consumed by pressure and energy residuals.
    // Iterate the maps in the same order as the old per-residual construction:
    // summation order is observable in floating-point results.
    adsorbent_slot_.clear();
    loading_rate_terms_.clear();
    energy_terms_.clear();
    loading_rate_terms_.reserve(ads_concentration.size());
    energy_terms_.reserve(ads_concentration.size());
    for (const auto& [ads_id, comp_map] : ads_concentration) {
      const size_t slot = loading_rate_terms_.size();
      adsorbent_slot_.emplace(ads_id, slot);
      auto& rates = loading_rate_terms_.emplace_back();
      auto& terms = energy_terms_.emplace_back();
      rates.reserve(comp_map.size());
      terms.reserve(comp_map.size());
      const auto& dH = domain_vectors.dH_ads.at(ads_id);
      for (const auto& [component, qi] : comp_map) {
        // q = dq/dt = 0 for an inert pair: it adds nothing to any sum.
        if (IsInertLoading(ads_id, component)) continue;
        rates.push_back(&qi.ddt_var);
        const NasaPolynomial* poly = fluid.AdsorbedPhaseHeatCapacityPolynomial(component);
        const double Cpa = poly ? 0.0 : fluid.AdsorbedPhaseHeatCapacity(component, 0.0);
        // The heat of adsorption multiplies the transfer flux J only: a pair
        // a reaction changes takes J = dq/dt - R, so the reaction's own
        // heat (entered on the adsorbed basis) is not charged a second time.
        const ReactionLoadingField* rl = FindReactionLoading(ads_id, component);
        terms.push_back({ Cpa, &qi.var, rl ? &rl->transfer_rate : &qi.ddt_var, &dH.at(component), poly, &component });
      }
    }
  }

  void Equation::Update(RunContext& context) {
    update_func(context);
  }

  size_t Equation::Size() const { 
    return var.size(); 
  }

  void Equations::UpdateDifferentialEquations(RunContext& context) {
    for (const auto& eq : equations_) {
      eq->Update(context);
    }
  }

  void Equations::Resize(size_t n_cells) {
    banded_slots_.clear();
    for (const auto& eq : equations_) {
      eq->Resize(n_cells);
    }
    if (isothermal_) {
      // Not registered (see Initialise) but still read by the residuals,
      // isotherms and logs, so they need their storage.
      fluid_temperature.Resize(n_cells);
      solid_temperature.Resize(n_cells);
      wall_temperature.Resize(n_cells);
    }
    // Not registered without a film, but read by the logs and the inventory.
    if (!HasWallFilm()) wall_liquid_film.Resize(n_cells);
    if (!HasLiquidHoldup()) liquid_holdup.Resize(n_cells);
    for (auto* eq : inert_loadings_) eq->Resize(n_cells);
    if (has_reactions_) {
      for (auto& [component, eq] : component_reaction_source) eq.Resize(n_cells);
      auto& warm = Run().reactions;
      warm.assign(reaction_fields.size(), ReactionWarmStart{});
      for (std::size_t r = 0; r < reaction_fields.size(); ++r) {
        auto& f = reaction_fields[r];
        f->rate.Resize(n_cells);
        f->extent_rate.Resize(n_cells);
        warm[r].equilibrium_guess.assign(n_cells, std::numeric_limits<double>::quiet_NaN());
        warm[r].film_guess.assign(n_cells, std::numeric_limits<double>::quiet_NaN());
      }
      reaction_total_source.assign(n_cells, 0.0);
      for (auto& f : reaction_loading_fields) {
        f->source.Resize(n_cells);
        f->transfer_rate.assign(n_cells, 0.0);
      }
    }
    if (solid_temperature_aliased_) solid_temperature.Resize(n_cells);
    if (derived_concentration_) concentration.Resize(n_cells);
    if (equation_of_state.real_gas) {
      auto& f = real_gas_fields;
      const size_t n_faces = n_cells > 0 ? n_cells - 1 : 0;
      f.face_concentration.assign(n_faces, 0.0);
      for (auto* v : {&f.T_beta, &f.Z}) v->assign(n_cells, 1.0);
      for (auto* v : {&f.cp_R, &f.h_R, &f.P_eos, &f.dPdT, &f.dPdC}) v->assign(n_cells, 0.0);
      f.dPdy.assign(mole_fraction_ordered_.size(), std::vector<double>(n_cells, 0.0));
      f.Z_bar.assign(mole_fraction_ordered_.size(), std::vector<double>(n_cells, 1.0));
      f.h_bar_R.assign(mole_fraction_ordered_.size(), std::vector<double>(n_cells, 0.0));
    }
    if (per_component_dispersion_) {
      const size_t n_faces = n_cells > 0 ? n_cells - 1 : 0;
      dispersion_face_mole_sum.assign(n_faces, 1.0);
      dispersion_closure_flux.assign(component_axial_dispersion.size(), vec(n_faces, 0.0));
    }

    for (const auto& eq : independent_equations_) {
      eq->Resize(n_cells);
    }
  }

  void Equations::HoldIsothermalTemperature(double T) {
    if (!isothermal_) return;
    isothermal_temperature_ = T;
    fluid_temperature.SetInitialConditions(T);
    solid_temperature.SetInitialConditions(T);
    wall_temperature.SetInitialConditions(T);
    // Keep the gas concentration consistent with the equation of state at the
    // isothermal temperature (it may differ from the IC temperature).
    for (size_t i = 0; i < concentration.var.size() && i < pressure.var.size(); ++i)
      concentration.var[i] = equation_of_state.liquid ? equation_of_state.Concentration(pressure.var[i], T)
                                                      : pressure.var[i] / (R * T);
    RefreshRealGasConcentration();
  }

  double Equations::FaceConcentration(size_t face, double P_face, double T_face) const {
    if (equation_of_state.liquid) return equation_of_state.Concentration(P_face, T_face);
    if (!equation_of_state.real_gas) return P_face / (R * T_face);
    std::array<double, CubicEOS::kMaxComponents> y{}, y_b{};
    const size_t n = mole_fraction_ordered_.size();
    const size_t N = pressure.var.size();
    const size_t a = std::min(face, N - 1), b = std::min(face + 1, N - 1);
    CellMoleFractions(a, y.data());
    CellMoleFractions(b, y_b.data());
    for (size_t k = 0; k < n; ++k) y[k] = 0.5 * (y[k] + y_b[k]);
    return equation_of_state.Concentration(P_face, T_face, y.data());
  }

  void Equations::RefreshRealGasConcentration() {
    if (!equation_of_state.real_gas) return;
    std::array<double, CubicEOS::kMaxComponents> y{};
    const auto& P = pressure.var;
    const auto& T = fluid_temperature.var;
    auto& C = concentration.var;
    const size_t n = std::min(C.size(), std::min(P.size(), T.size()));
    for (size_t i = 0; i < n; ++i) {
      CellMoleFractions(i, y.data());
      C[i] = equation_of_state.Concentration(P[i], T[i], y.data());
    }
  }

  int Equations::GetSystemSize() const {
    const auto* void_mask = &domain_vectors.is_void_cell;
    int size = 0;
    for (const auto& eq : equations_) {
      const size_t N = eq->Size();
      for (size_t i = 0; i < N; ++i) {
        if (eq->IsActiveAt(i, void_mask)) size++;
      }
    }
    return size;
  }

  void Equations::ScaleTraceTolerances(RunContext& context) {
    trace_reference_mole_fraction.clear();
    trace_reference_loading.clear();
    UserData* udata = &context.Data();
    if (!udata->fluid.IsLiquid()) return;
    const Fluid& fluid = udata->fluid;
    const std::string& solvent = fluid.Solvent();
    const double s = udata->settings.trace_tolerance_factor.Get();
    auto clamp = [](double v) { return std::min(kTraceToleranceCap, std::max(kTraceToleranceFloor, v)); };

    // x_ref of each component and the temperature it is fed at: the initial
    // state, then every inlet of every step.
    struct Ref { double x = 0.0; double T = 0.0; };
    std::unordered_map<std::string, Ref> ref;
    auto take = [&](const ExpressionMap& y, double T) {
      for (const auto& [c, v] : y) {
        const double x = v.Get();
        Ref& r = ref[c];
        if (std::isfinite(x) && x > r.x) r = {x, T};
      }
    };
    InitialConditions& ic = udata->ic;
    take(ic.mole_fraction, ic.temperature.Get());
    for (const auto& step : udata->cycle.step_list_) {
      for (const IBoundaryCondition* bc : {step.top_boundary_condition_.get(), step.bottom_boundary_condition_.get()}) {
        if (const auto* p = dynamic_cast<const PressureBoundaryCondition*>(bc)) {
          if (p->direction_ == BoundaryDirection::INLET) take(p->mole_fraction_, p->temperature_.Get());
        } else if (const auto* f = dynamic_cast<const FlowBoundaryCondition*>(bc)) {
          if (f->direction_ != BoundaryDirection::INLET) continue;
          for (const auto& stream : f->streams_)
            if (stream) take(stream->mole_fraction, stream->temperature_.Get());
        }
      }
    }

    const auto mode = udata->bed.equations_.thermal_equilibrium_mode_;
    for (const auto& c : fluid.components_) {
      auto mf = mole_fraction.find(c);
      if (mf == mole_fraction.end()) continue;
      const Ref r = ref.count(c) ? ref.at(c) : Ref{};
      const double user = fluid.ComponentAbsoluteTolerance(c);
      if (user > 0.0) mf->second.abstol = user;
      else if (r.x > 0.0 && s > 0.0) mf->second.abstol = clamp(s * r.x);
      if (r.x > 0.0 && (user > 0.0 || s > 0.0)) trace_reference_mole_fraction[c] = r.x;
      if (!(r.x > 0.0) || c == solvent || ads_concentration.empty()) continue;
      if (!(user > 0.0) && !(s > 0.0)) continue;

      // q*(x_ref): the component alone at x_ref in the solvent.
      InitialConditions probe = ic;
      for (auto& [k, v] : probe.mole_fraction) v = 0.0;
      probe.mole_fraction[c] = r.x;
      probe.mole_fraction[solvent] = 1.0 - r.x;
      probe.temperature = r.T;
      SetInitialConditions(probe, mode);
      HoldIsothermalTemperature(udata->bed.equations_.GetIsothermalTemperature(r.T));
      UpdateIndependentEquations(context);
      UpdateDiagnosticEquations(context);
      for (auto& [ads_id, comp_map] : ads_concentration) {
        auto q_eq = comp_map.find(c);
        if (q_eq == comp_map.end() || IsInertLoading(ads_id, c)) continue;
        const auto& q_star = eq_ads_concentration.at(ads_id).at(c).var;
        const std::vector<bool>* mask = GetAdsorbentMask(ads_id);
        double q = 0.0;
        for (size_t i = 0; i < q_star.size(); ++i)
          if ((!mask || (i < mask->size() && (*mask)[i])) && std::isfinite(q_star[i])) q = std::max(q, q_star[i]);
        if (!(q > 0.0)) continue;
        const double atol_q = user > 0.0 ? user * q / r.x : clamp(s * q);
        q_eq->second.abstol = atol_q;
        double& q_ref = trace_reference_loading[c];
        q_ref = std::max(q_ref, q);
        auto slow = ads_concentration_slow.find(ads_id);
        if (slow != ads_concentration_slow.end()) {
          auto it = slow->second.find(c);
          if (it != slow->second.end()) it->second.abstol = atol_q;
        }
      }
    }
  }

  void Equations::SetInitialConditions(InitialConditions& ic, ThermalEquilibriumMode mode) {
    double C_0 = equation_of_state.liquid ? equation_of_state.Concentration(ic.pressure, ic.temperature)
                                          : ic.pressure / (R * ic.temperature);

    concentration.SetInitialConditions(C_0);
    pressure.SetInitialConditions(ic.pressure);
    fluid_temperature.SetInitialConditions(ic.temperature);
    solid_temperature.SetInitialConditions(ic.temperature);
    wall_temperature.SetInitialConditions(ic.wall_temperature);
    velocity.SetInitialConditions(ic.velocity);
    wall_liquid_film.SetInitialConditions(HasWallFilm() ? ic.wall_liquid_film.Get() : 0.0);
    // The hold-up starts at initial.liquid_holdup in packed cells, 0 in void
    // cells (it is not an unknown there) and mirrored in the ghost cells.
    liquid_holdup.SetInitialConditions(HasLiquidHoldup() ? ic.liquid_holdup.Get() : 0.0);
    {
      auto& L = liquid_holdup.var;
      const auto& is_void = domain_vectors.is_void_cell;
      for (size_t i = 0; i < L.size() && i < is_void.size(); ++i)
        if (is_void[i]) L[i] = 0.0;
      const size_t N = L.size();
      if (N >= 3) {
        size_t first = 1, last = N - 2;
        while (first < N - 1 && first < is_void.size() && is_void[first]) ++first;
        while (last > 0 && last < is_void.size() && is_void[last]) --last;
        if (first < N) L[0] = L[first];
        if (last < N) L[N - 1] = L[last];
      }
    }
    
    for (auto& [component, eq] : mole_fraction){
      double yi_0 = 0.0;
      if (ic.mole_fraction.find(component) != ic.mole_fraction.end()) {
        yi_0 = ic.mole_fraction.at(component).Get();
      }
      eq.SetInitialConditions(yi_0);
    }
    // A real gas: C_0 = C^EOS(P_0, T_0, y_0).
    RefreshRealGasConcentration();
    
    // Initialize adsorbed concentration from initial conditions, per adsorbent.
    // Note: Will be updated to equilibrium value after isotherm calculation.
    for (auto& [ads_id, comp_map] : ads_concentration) {
      for (auto& [component, eq] : comp_map) {
        double qi_0 = 0.0;
        if (ic.adsorbed_concentration.find(component) != ic.adsorbed_concentration.end()) {
          qi_0 = ic.adsorbed_concentration.at(component);
        }
        eq.SetInitialConditions(qi_0);
      }
    }
    ZeroInertLoadings();
    // The slow site holds (1 - phi) of the initial loading.
    for (auto& [ads_id, comp_map] : ads_concentration_slow) {
      for (auto& [component, eq] : comp_map) {
        double qi_0 = 0.0;
        if (ic.adsorbed_concentration.find(component) != ic.adsorbed_concentration.end()) {
          qi_0 = ic.adsorbed_concentration.at(component);
        }
        eq.SetInitialConditions((1.0 - FastSiteFraction(ads_id, component)) * qi_0);
      }
    }
  }

  bool Equations::IsInertLoading(AdsorbentID id, const Component& component) const {
    auto a = ads_concentration.find(id);
    if (a == ads_concentration.end()) return false;
    auto c = a->second.find(component);
    if (c == a->second.end()) return false;
    return std::find(inert_loadings_.begin(), inert_loadings_.end(), &c->second) != inert_loadings_.end();
  }

  const Equations::ReactionLoadingField* Equations::FindReactionLoading(AdsorbentID id,
                                                                       const Component& component) const {
    for (const auto& f : reaction_loading_fields)
      if (f->adsorbent == id && f->component == component) return f.get();
    return nullptr;
  }

  void Equations::ZeroInertLoadings() {
    for (auto* eq : inert_loadings_) eq->SetInitialConditions(0.0);
  }

  double Equations::FastSiteFraction(AdsorbentID id, const Component& component) const {
    auto a = fast_site_fraction_.find(id);
    if (a == fast_site_fraction_.end()) return 1.0;
    auto c = a->second.find(component);
    return c == a->second.end() ? 1.0 : c->second;
  }

  void Equations::SetAdsorbedPhaseInitialConditions() {
    // Initialize each adsorbent's loading to its own equilibrium value (from its
    // own isotherm). Each adsorbent starts in equilibrium with the gas-phase IC.
    for (auto& [ads_id, comp_map] : ads_concentration) {
      for (auto& [component, ads_eq] : comp_map) {
        auto& qi_eq = ads_eq.var;
        const auto& qi_sat_eq = eq_ads_concentration.at(ads_id).at(component).var;
        for (size_t i = 0; i < qi_eq.size(); ++i) {
          qi_eq[i] = qi_sat_eq[i];
          ads_eq.ddt_var[i] = 0.0;  // Initial time derivative is zero
        }
      }
    }
    ZeroInertLoadings();
    // Each site in equilibrium with its share of q*.
    for (auto& [ads_id, comp_map] : ads_concentration_slow) {
      for (auto& [component, slow_eq] : comp_map) {
        const double share = 1.0 - FastSiteFraction(ads_id, component);
        const auto& qi_sat_eq = eq_ads_concentration.at(ads_id).at(component).var;
        for (size_t i = 0; i < slow_eq.var.size(); ++i) {
          slow_eq.var[i] = share * qi_sat_eq[i];
          slow_eq.ddt_var[i] = 0.0;
        }
      }
    }
  }
  
  void Equations::SetID(sunrealtype* id) {
    assert(id);
    size_t start_index = 0;
    for (const auto& eq : equations_) {
      eq->SetID(start_index, id);
    }
  }

  void Equations::Pack(sunrealtype* y_data, sunrealtype* yp_data) const {
    assert(y_data);
    assert(yp_data);

    size_t start_index = 0;
    for (const auto& eq : equations_) {
      eq->Pack(start_index, y_data, yp_data);
    }
  }
  
  void Equations::PackResiduals(sunrealtype* res_data) const {
    assert(res_data);
    size_t start_index = 0;
    for (const auto& eq : equations_) {
      eq->PackResiduals(start_index, res_data);
    }
  }
  
  void Equations::Unpack(const sunrealtype* y_data, const sunrealtype* yp_data) {
    assert(y_data);
    assert(yp_data);

    size_t start_index = 0;
    for (const auto& eq : equations_) {
      eq->Unpack(start_index, y_data, yp_data);
    }
    SyncDerivedFields();
  }

  void Equations::SyncDerivedFields() {
    if (solid_temperature_aliased_) {
      solid_temperature.var = fluid_temperature.var;
      solid_temperature.ddt_var = fluid_temperature.ddt_var;
    }
    if (derived_concentration_) {
      // Same expression (and temperature floor) as the former residual
      // C - P / (R T); dC/dt by the chain rule, for anything that logs it.
      const auto& P = pressure.var;
      const auto& dP = pressure.ddt_var;
      const auto& T = fluid_temperature.var;
      const auto& dT = fluid_temperature.ddt_var;
      auto& C = concentration.var;
      auto& dC = concentration.ddt_var;
      const size_t n = std::min(C.size(), std::min(P.size(), T.size()));
      if (equation_of_state.liquid) {
        // C = 1 / v(T, P); dC/dt = C (d ln C / dP dP/dt + d ln C / dT dT/dt).
        const WeaklyCompressibleLiquidEOS& eos = equation_of_state.liquid_eos;
        for (size_t i = 0; i < n; ++i) {
          C[i] = eos.Concentration(P[i], T[i]);
          dC[i] = C[i] * (eos.ApplyDlnCdP(dP[i], P[i], T[i]) - eos.ApplyMinusDlnCdT(dT[i], T[i], P[i]));
        }
        return;
      }
      for (size_t i = 0; i < n; ++i) {
        const double Tc = detail::DenomFloor(T[i], constants::kMinDenomTemperature);
        const double inv_RT = 1.0 / (R * Tc);
        C[i] = P[i] * inv_RT;
        dC[i] = (dP[i] - P[i] * dT[i] / Tc) * inv_RT;
      }
    }
  }

  void Equations::SetIDBanded(sunrealtype* id) {
    assert(id);
    const auto* void_mask = &domain_vectors.is_void_cell;

    size_t max_size = 0;
    for (const auto& eq : equations_) {
      max_size = std::max(max_size, eq->Size());
    }

    size_t global_index = 0;
    for (size_t cell_idx = 0; cell_idx < max_size; ++cell_idx) {
      for (const auto& eq : equations_) {
        if (!eq->IsActiveAt(cell_idx, void_mask)) continue;
        id[global_index] = eq->GetIDValue(cell_idx);
        global_index++;
      }
    }
  }

  const std::vector<Equations::BandedSlot>& Equations::BandedSlots() const {
    if (!banded_slots_.empty()) return banded_slots_;

    const auto* void_mask = &domain_vectors.is_void_cell;
    size_t max_size = 0;
    for (const auto& eq : equations_) {
      max_size = std::max(max_size, eq->Size());
    }

    for (size_t cell_idx = 0; cell_idx < max_size; ++cell_idx) {
      for (const auto& eq : equations_) {
        if (!eq->IsActiveAt(cell_idx, void_mask)) continue;
        banded_slots_.push_back({ &eq->var[cell_idx], &eq->ddt_var[cell_idx], &eq->res_var[cell_idx], eq, cell_idx });
      }
    }
    return banded_slots_;
  }

  std::string Equations::DescribeBandedIndex(size_t g) const {
    const auto& slots = BandedSlots();
    if (g >= slots.size()) return "?";
    return slots[g].eq->name + " @ cell " + std::to_string(slots[g].cell);
  }

  void Equations::PackBanded(sunrealtype* y_data, sunrealtype* yp_data) const {
    assert(y_data);
    assert(yp_data);
    const auto& slots = BandedSlots();
    for (size_t g = 0; g < slots.size(); ++g) {
      y_data[g] = *slots[g].var;
      yp_data[g] = *slots[g].ddt_var;
    }
  }

  void Equations::PackResidualsBanded(sunrealtype* res_data) const {
    assert(res_data);
    const auto& slots = BandedSlots();
    for (size_t g = 0; g < slots.size(); ++g) {
      res_data[g] = *slots[g].res_var;
    }
  }

  void Equations::UnpackBanded(const sunrealtype* y_data, const sunrealtype* yp_data) {
    assert(y_data);
    assert(yp_data);
    const auto& slots = BandedSlots();
    for (size_t g = 0; g < slots.size(); ++g) {
      *slots[g].var = y_data[g];
      *slots[g].ddt_var = yp_data[g];
    }
    SyncDerivedFields();
  }
  
  void Equations::UpdateIndependentEquations(RunContext& context) {
    if (equation_of_state.real_gas) UpdateRealGasFields(context);
    for (const auto& eq : residual_independent_equations_) {
      eq->Update(context);
    }
  }

  void Equations::UpdateDiagnosticEquations(RunContext& context) {
    for (const auto& eq : diagnostic_equations_) {
      eq->Update(context);
    }
  }

  void Equations::UpdateBoundaryConditions(RunContext& context, double time) {
    assert(current_step_);
    if (!current_step_) return;  // assert is compiled out in Release; don't deref
    auto& state = context.Eq();
    current_step_->bottom_boundary_condition_->Apply(state, time);
    current_step_->top_boundary_condition_->Apply(state, time);
  }

  void Equations::SetToleranceVector(sunrealtype* abstol_data) const {
    size_t idx = 0;
    for (const auto& eq : equations_) {
      for (size_t i = 0; i < eq->Size(); i++) {
        abstol_data[idx++] = eq->abstol;
      }
    }
  }

  void Equations::SetToleranceVectorBanded(sunrealtype* abstol_data) const {
    const auto* void_mask = &domain_vectors.is_void_cell;

    size_t max_size = 0;
    for (const auto& eq : equations_) {
      max_size = std::max(max_size, eq->Size());
    }

    size_t global_index = 0;
    for (size_t cell_idx = 0; cell_idx < max_size; ++cell_idx) {
      for (const auto& eq : equations_) {
        if (!eq->IsActiveAt(cell_idx, void_mask)) continue;
        abstol_data[global_index++] = eq->abstol;
      }
    }
  }

} // End adsim namespace
