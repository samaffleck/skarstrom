/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <vector>
#include <functional>
#include <unordered_map>
#include <string>
#include <optional>
#include <memory>

// SUNDIALS includes
#include <ida/ida.h>

// AdSim includes
#include "adsim/solver/initial_conditions.h"
#include "adsim/math/constants.h"
#include "adsim/equations/equation_of_state.h"
#include "adsim/equations/adsorbent_equations.h"
#include "adsim/solver/run_context.h"
#include "adsim/objects/domain.h"
#include "adsim/objects/reactor_equations.h"
#include "adsim/objects/fluid.h"


namespace adsim {

  const double R = adsim::constants::kIdealGasConstant;

  enum class EquationType {
    Differential,
    Algebraic
  };

  enum class CellType {
    CellCentre,
    CellFace
  };

  enum class EquationDomain {
    AllCells,         // packed at every cell including voids (default)
    PorousMediaOnly,  // packed only where adsorbent is present; skipped at void cells
  };

  // Forward decleration
  class UserData;
  class Step;
  class State;

  // Fills Equations::real_gas_fields from the current state (a cubic EOS
  // only; adsorbent_equations.cpp). Called first by
  // Equations::UpdateIndependentEquations.
  void UpdateRealGasFields(RunContext& context);

  using vec = std::vector<double>;
  // The update of one equation or field: evaluates it (its residual, or its
  // values for an independent field) for the run that `context` refers to.
  using update_fun = std::function<void(RunContext& context)>;

  // The one way to turn an equation update function into an update_fun.
  // Every equation and field of Equations is registered through
  // ADSIM_EQUATION_UPDATE, so each update function is named in one place:
  //
  //   Equation pressure{ ..., ADSIM_EQUATION_UPDATE(UpdatePressure)(), ... };
  //   ADSIM_EQUATION_UPDATE(UpdateMoleFraction)(component)
  //
  // The macro takes the function's name, not a pointer, so that the call is
  // resolved in the generic lambda below; the arguments after the context are
  // bound by value (EquationUpdate::operator()).
#define ADSIM_EQUATION_UPDATE(fn) \
  ::adsim::EquationUpdate{[](::adsim::RunContext& context, const auto&... args) { fn(context, args...); }}

  // ADSIM_EQUATION_UPDATE's binder: call it with the arguments that follow
  // the context to get the update_fun.
  template <typename F>
  struct EquationUpdate {
    F call;
    template <typename... Args>
    update_fun operator()(Args... args) const {
      return [call = call, args...](RunContext& context) { call(context, args...); };
    }
  };
  template <typename F>
  EquationUpdate(F) -> EquationUpdate<F>;

  // The update of a field that nothing updates (its values are written by
  // another update, or it is only a placeholder).
  inline update_fun NoUpdate() {
    return [](RunContext&) {};
  }

  class IndependentEquation {
  public:
    IndependentEquation(
      std::string name_,
      CellType cell_type_,
      update_fun update_func_
    ) : name(name_), cell_type(cell_type_), update_func(update_func_) {}

    std::string name;
    vec var;  // Vector of values
    
    void Resize(size_t n_cells);
    void Update(RunContext& context);
    size_t Size() const;

  private:
    CellType cell_type;
    update_fun update_func;
  };

  class Equation {
  public:
    Equation(
      std::string name_, 
      CellType cell_type_, 
      EquationType equation_type_,
      update_fun update_func_, 
      double abstol_ = 1e-3
    ) : name(name_), cell_type(cell_type_), equation_type(equation_type_), abstol(abstol_), update_func(update_func_) {}

    std::string name;
    double abstol;  // Absolute tolerance for this equation type
    vec var;      // Vector
    vec ddt_var;  // Time derivative of vector
    vec res_var;  // Residual vector

    void SetInitialConditions(double x);
    void SetSmoothInitialConditions(double x_inlet, double x_outlet);
    void Resize(size_t n_cells);
    void SetID(size_t& start_index, sunrealtype* id);
    double GetIDValue(size_t cell_idx) const; // Returns ID value (0.0 or 1.0) for a specific cell
    void Pack(size_t& start_index, sunrealtype* y_data, sunrealtype* yp_data) const;
    void PackResiduals(size_t& start_index, sunrealtype* res_data) const;
    void Unpack(size_t& start_index, const sunrealtype* y_data, const sunrealtype* yp_data);
    void Update(RunContext& context);
    void SetEquationType(EquationType type) { equation_type = type; }
    EquationType GetEquationType() const { return equation_type; }
    void SetDomain(EquationDomain d) { domain = d; }
    EquationDomain GetDomain() const { return domain; }
    // Optional per-equation active-cell mask. When set, this equation only
    // contributes a state-vector entry where (*active_mask)[cell] is true (in
    // addition to the PorousMediaOnly void rule). Used to restrict a
    // per-adsorbent loading equation to the cells of the layers that contain
    // that adsorbent. The pointee must outlive the equation (owned by Equations).
    void SetActiveMask(const std::vector<bool>* m) { active_mask = m; }
    // Returns true if this equation contributes a state-vector entry at cell_idx.
    // PorousMediaOnly equations are inactive at cells flagged by is_void_mask;
    // equations with an active_mask are inactive where the mask is false.
    bool IsActiveAt(size_t cell_idx, const std::vector<bool>* is_void_mask) const;
    size_t Size() const;

  private:
    CellType cell_type;
    EquationType equation_type;
    EquationDomain domain = EquationDomain::AllCells;
    const std::vector<bool>* active_mask = nullptr;
    update_fun update_func;

  };

  using ComponentEquation = std::unordered_map<Component, Equation>;
  using ComponentIndependentEquation = std::unordered_map<Component, IndependentEquation>;
  // Per-adsorbent nesting: AdsorbentID -> (component -> equation). Adsorbed-phase
  // quantities (loading, equilibrium loading, mass-transfer coefficient) are kept
  // separate per adsorbent so each adsorbent retains its own isotherm and kinetics.
  using AdsorbentComponentEquation = std::unordered_map<AdsorbentID, ComponentEquation>;
  using AdsorbentComponentIndependentEquation = std::unordered_map<AdsorbentID, ComponentIndependentEquation>;

  struct AdsorbentEnergyTerm {
    double heat_capacity;  // adsorbed-phase Cpa [J/(mol.K)] when it is a fixed number
    const vec* loading;
    const vec* loading_rate;
    const vec* heat_of_adsorption;
    // The ideal-gas polynomial of a GAS_PHASE Cpa (Fluid::
    // AdsorbedPhaseHeatCapacityPolynomial), or null for a fixed heat_capacity.
    const NasaPolynomial* heat_capacity_polynomial = nullptr;
    // The component (a key of the loading map), for the fluid-phase heat
    // capacity the INTERNAL_ENERGY heat of adsorption reads.
    const std::string* component = nullptr;
    // Cpa at the adsorbed-phase temperature T [J/(mol.K)].
    double HeatCapacity(double T) const {
      return heat_capacity_polynomial ? Fluid::EvalIdealGasHeatCapacity(*heat_capacity_polynomial, T) : heat_capacity;
    }
  };

  class Equations {
  public:    
    // The EOS of the run (Fluid::EquationOfStateForRun), set by Initialise:
    // the ideal gas, a cubic (fluid.equation_of_state), or the liquid of a
    // deck with fluid.phase = liquid.
    FluidEquationOfState equation_of_state{};
    bool IsLiquid() const { return equation_of_state.liquid; }
    // A cubic EOS: the gas concentration is then a DAE unknown (differential)
    // with the pressure-explicit EOS residual, and the pressure is algebraic.
    bool IsRealGas() const { return equation_of_state.real_gas; }
    // The real-gas quantities of the current state (UpdateRealGasFields, at
    // the start of UpdateIndependentEquations); empty for an ideal gas or a
    // liquid.
    RealGasFields real_gas_fields{};
    // Testing only (ModelOptions::cubic_constants_for_testing): the constants
    // of the cubic the next Initialise builds, in place of the deck's. Null:
    // the deck's equation of state.
    void SetCubicOverrideForTesting(const CubicConstants* constants) {
      cubic_override_ = constants ? std::optional<CubicConstants>(*constants) : std::nullopt;
    }
    // The mole-fraction fields in the order of the fluid's components (the
    // order of the cubic's component indices); set by Initialise.
    const std::vector<const Equation*>& MoleFractionsInFluidOrder() const { return mole_fraction_ordered_; }
    // The mole fractions of cell i in the fluid's order, into y[0..n).
    void CellMoleFractions(size_t i, double* y) const {
      for (size_t k = 0; k < mole_fraction_ordered_.size(); ++k) y[k] = mole_fraction_ordered_[k]->var[i];
    }
    // The gas concentration at the face between cells `face` and `face + 1`
    // at the face state (P_face, T_face) [mol/m3]: the liquid's C(P, T),
    // P / (R T) for an ideal gas, or the cubic's vapour root with the
    // normalised mean composition of the two cells (the face rule of the
    // balances), so that a velocity or volumetric flow at a bed end is at
    // actual conditions.
    double FaceConcentration(size_t face, double P_face, double T_face) const;
    // The fluid's components in order (the cubic's component indices).
    const std::vector<std::string>& ComponentsInFluidOrder() const { return components_ordered_; }
    // y[k] = y_of(component k) in the fluid's order.
    template <class F>
    void MoleFractionsInFluidOrder(F&& y_of, double* y) const {
      for (size_t k = 0; k < components_ordered_.size(); ++k) y[k] = y_of(components_ordered_[k]);
    }
    // A real gas: the pump's suction composition, y_of(component) in the
    // fluid's order (IPump::SetSuctionComposition). No-op otherwise.
    template <class Pump, class F>
    void SetPumpSuction(Pump& pump, F&& y_of) const {
      if (!equation_of_state.real_gas) return;
      std::array<double, CubicEOS::kMaxComponents> y{};
      MoleFractionsInFluidOrder(y_of, y.data());
      pump.SetSuctionComposition(y.data(), components_ordered_.size());
    }
    // A real gas: C = C^EOS(P, T, y) in every cell (the initial state, an
    // isothermal temperature). No-op otherwise.
    void RefreshRealGasConcentration();

    // Must be called before Initialise (UserData::Initialise does, from the
    // IDASettings flags of the same name). See IDASettings.
    void SetReducedUnknowns(bool alias_lte_solid_temperature, bool derived_concentration) {
      alias_lte_solid_temperature_ = alias_lte_solid_temperature;
      derived_concentration_ = derived_concentration;
    }
    // Must be called before Initialise. See IDASettings::pressure_differential_.
    void SetPressureDifferential(bool on) { pressure_differential_ = on; }
    // Valve streams read the bed-side pressure of their flow law at the end
    // cell instead of the bed-end face (IDASettings::valve_bed_pressure_).
    void SetValveAtEndCell(bool on) { valve_at_end_cell_ = on; }
    bool ValveAtEndCell() const { return valve_at_end_cell_; }
    // True when Ts is not a DAE unknown but a copy of Tf (LTE, non-isothermal,
    // flag on) / when C is not a DAE unknown but P / (R T) (flag on).
    bool SolidTemperatureAliased() const { return solid_temperature_aliased_; }
    bool ConcentrationDerived() const { return derived_concentration_; }
    void Initialise(const Fluid& fluid, const Bed& bed, const AdsorbentDirectory& dir);
    void UpdateDifferentialEquations(RunContext& context);
    // Fields the residual depends on (called on every residual evaluation).
    void UpdateIndependentEquations(RunContext& context);
    // Logging-only fields (flow rates, source totals, pressure gradient, ...);
    // nothing in the residual reads them. Call after UpdateIndependentEquations.
    void UpdateDiagnosticEquations(RunContext& context);
    void UpdateBoundaryConditions(RunContext& context, double time);
    void SetCurrentStep(Step* step) { current_step_ = step; }
    const Step* CurrentStep() const { return current_step_; }
    // The run's State (solver/state.h): the endpoint histories and summaries,
    // the ramp start values, the degradation activities and the IAST and
    // reaction warm starts. The solver binds its own (BindState) before it
    // builds the run; equations that are not bound (tests, tools that
    // initialise a deck on their own) use a State of their own, created on
    // first use. The State is not part of these equations: a const
    // Equations& still reaches it to log an endpoint.
    State& Run() const { return bound_state_ ? *bound_state_ : OwnState(); }
    // Binds the equations to `state`, which takes the run data of the State
    // they used until now (State::AdoptRunData): equations initialised on
    // their own and then handed to an integrator keep what the
    // initialisation wrote (the IAST and reaction warm starts).
    void BindState(State* state);
    void Resize(size_t n_cells);
    int GetSystemSize() const;
    void SetInitialConditions(InitialConditions& ic, ThermalEquilibriumMode mode);
    // Liquid decks only (a gas deck keeps the scalar 1e-8 of every mole
    // fraction and loading): the absolute tolerance of each component's mole
    // fraction, s x_ref, and of its loadings, s q*(x_ref), between
    // kTraceToleranceFloor and kTraceToleranceCap. x_ref is the largest
    // inlet or initial mole fraction of the component in the deck, q* the
    // isotherm of each solid with the component alone at x_ref in the solvent
    // at the temperature where x_ref is fed, and s the setting
    // settings.trace_tolerance_factor. A component with x_ref = 0 (fed
    // nowhere) keeps the cap. fluid.component_abstol[c] > 0 replaces s x_ref
    // (and the loading's, s q*, by component_abstol q* / x_ref). Evaluates
    // the isotherms at probe states, so call it before the initial
    // conditions are set (UserData::Initialise).
    void ScaleTraceTolerances(RunContext& context);
    // The references ScaleTraceTolerances scaled each component by: x_ref of
    // each component whose mole-fraction tolerance it set, and q*(x_ref), the
    // largest over the solids, of each whose loading tolerance it set. Empty
    // on a gas deck and where it scaled nothing (s = 0, no override). The CSS
    // state test and the Newton-Krylov weights measure a component's change
    // against these (EquationLog SystemData, cyclic_steady_state.cpp).
    std::unordered_map<std::string, double> trace_reference_mole_fraction;
    std::unordered_map<std::string, double> trace_reference_loading;
    static constexpr double kTraceToleranceCap = 1e-8;
    static constexpr double kTraceToleranceFloor = 1e-30;
    // Isothermal runs (ReactorEquations::energy_balance_mode_ == ISOTHERMAL):
    // Initialise leaves the fluid / solid / wall temperature equations out of
    // the DAE, and this pins their values to T (time derivative 0) for the
    // whole run. Call after SetInitialConditions. No-op when not isothermal.
    void HoldIsothermalTemperature(double T);
    bool IsIsothermal() const { return isothermal_; }
    // The isothermal temperature, or nullopt for a non-isothermal run.
    std::optional<double> IsothermalTemperature() const {
      return isothermal_ ? std::optional<double>(isothermal_temperature_) : std::nullopt;
    }
    void SetAdsorbedPhaseInitialConditions();
    // The fast-site fraction phi of a dual-rate pair with a slow site (1 for
    // any other pair), as fixed when the layout was built.
    double FastSiteFraction(AdsorbentID id, const Component& component) const;
    bool HasSlowSites() const { return !ads_concentration_slow.empty(); }
    void SetID(sunrealtype* id);
    void Pack(sunrealtype* y_data, sunrealtype* yp_data) const;
    void PackResiduals(sunrealtype* res_data) const;
    void Unpack(const sunrealtype* y_data, const sunrealtype* yp_data);
    void SetIDBanded(sunrealtype* id);
    void PackBanded(sunrealtype* y_data, sunrealtype* yp_data) const;
    void PackResidualsBanded(sunrealtype* res_data) const;
    void UnpackBanded(const sunrealtype* y_data, const sunrealtype* yp_data);
    void SetToleranceVector(sunrealtype* abstol_data) const;
    void SetToleranceVectorBanded(sunrealtype* abstol_data) const;
    // "<equation name> @ cell <i>" for entry g of the banded state vector.
    std::string DescribeBandedIndex(size_t g) const;
    const std::vector<Equation*>& GetEquations() const { return equations_; }
    const std::vector<IndependentEquation*>& GetIndependentEquations() const { return independent_equations_; }
    // Adsorbents that appear in at least one layer composition, in ascending ID
    // order (deterministic for banded layout / logging). Populated in Initialise().
    const std::vector<AdsorbentID>& GetAdsorbentIDs() const { return adsorbent_ids_; }
    const std::vector<const vec*>& GetLoadingRateTerms(AdsorbentID id) const {
      return loading_rate_terms_.at(adsorbent_slot_.at(id));
    }
    const std::vector<AdsorbentEnergyTerm>& GetEnergyTerms(AdsorbentID id) const {
      return energy_terms_.at(adsorbent_slot_.at(id));
    }
    // True when some solid of some layer has a reaction (objects/reaction.h):
    // UpdateReactions then fills the reaction fields below before the
    // balances read them. False for every other deck, whose balances skip the
    // reaction terms on this one check (nothing is registered for them).
    bool HasReactions() const { return has_reactions_; }
    // True when some layer's dispersion model gives each component its own
    // coefficient (IDispersionModel::PerComponent): component_axial_dispersion
    // and dispersion_drift are then registered, and the component balance
    // takes the drift-corrected dispersive flux. False for every other deck,
    // whose balances keep the one-coefficient flux (nothing is registered).
    bool PerComponentDispersion() const { return per_component_dispersion_; }
    // True when a component condenses on the wall (Fluid::wall_film_):
    // wall_liquid_film is then a DAE unknown and the wall, pressure and
    // component balances take the film's terms. False for every other deck.
    bool HasWallFilm() const { return !wall_film_component_.empty(); }
    // The condensing component (empty without a film).
    const std::string& WallFilmComponent() const { return wall_film_component_; }
    // True when a component condenses on the solid as an immobile liquid
    // hold-up (Fluid::holdup_): liquid_holdup is then a DAE unknown and the
    // energy, pressure and component balances take its terms. False for
    // every other deck.
    bool HasLiquidHoldup() const { return !liquid_holdup_component_.empty(); }
    // The condensing component (empty without a hold-up).
    const std::string& LiquidHoldupComponent() const { return liquid_holdup_component_; }
    // True when the loading of `component` on adsorbent `id` is not a DAE
    // unknown: its isotherm is Inert and no reaction of the solid names the
    // adsorbed species, so q = 0 and dq/dt = 0 for the whole run (the field
    // keeps its storage, filled with zeros, for the logs, the KPIs and the
    // per-adsorbent series).
    bool IsInertLoading(AdsorbentID id, const Component& component) const;
    // One (solid, component) pair whose adsorbed species a reaction of the
    // solid names (only when HasReactions()). Filled by UpdateReactions:
    //   source         R_k,C = sum_r nu_r,C* eta_k,r r_k,r [mol/(kg s)], the
    //                  reaction source of the loading balance
    //                  dq/dt = J + R; logged as "<C> Reaction Loading
    //                  Source (<solid>)"
    //   transfer_rate  J = dq/dt - R [mol/(kg s)] (0 for a reaction-only
    //                  pair), the loading rate the heat of adsorption
    //                  multiplies (AdsorbentEnergyTerm::loading_rate) and the
    //                  logged component mass and energy sources read
    // A reaction-only pair has an Inert isotherm: its loading is a DAE
    // unknown with J = 0 (its mass-transfer model is ignored).
    struct ReactionLoadingField {
      AdsorbentID adsorbent;
      Component component;
      bool reaction_only;
      IndependentEquation source;
      vec transfer_rate;
    };
    std::vector<std::unique_ptr<ReactionLoadingField>> reaction_loading_fields;
    // The pair's field, or null when no reaction of the solid names C*.
    const ReactionLoadingField* FindReactionLoading(AdsorbentID id, const Component& component) const;
    // Per-adsorbent active-cell mask (true where the adsorbent is present),
    // or nullptr if the adsorbent is unknown. Stable after Initialise().
    const std::vector<bool>* GetAdsorbentMask(AdsorbentID id) const {
      auto it = adsorbent_cell_mask_.find(id);
      return it == adsorbent_cell_mask_.end() ? nullptr : &it->second;
    }
            
    // Coupled Differential Algebraic Equations
    Equation concentration{ "Concentration", CellType::CellCentre, EquationType::Differential, ADSIM_EQUATION_UPDATE(UpdateConcentration)(), 1e-8 };
    Equation pressure{ "Pressure", CellType::CellCentre, EquationType::Algebraic, ADSIM_EQUATION_UPDATE(UpdatePressure)(), 1e-6 };
    Equation fluid_temperature{ "Fluid Temperature", CellType::CellCentre, EquationType::Differential, ADSIM_EQUATION_UPDATE(UpdateTemperature)(), 1e-4 };
    Equation solid_temperature{ "Solid Temperature", CellType::CellCentre, EquationType::Differential, ADSIM_EQUATION_UPDATE(UpdateSolidTemperature)(), 1e-4 };
    Equation wall_temperature{ "Wall Temperature", CellType::CellCentre, EquationType::Differential, ADSIM_EQUATION_UPDATE(UpdateWallTemperature)(), 1e-4 };
    // Liquid film on the inner wall L_w [mol/m2 of wall] (equations/wall_film.h).
    // Registered only when a component condenses on the wall (HasWallFilm),
    // after every other field, so a deck without it keeps its layout exactly.
    Equation wall_liquid_film{ "Wall Liquid Film", CellType::CellCentre, EquationType::Differential, ADSIM_EQUATION_UPDATE(UpdateWallLiquidFilm)(), 1e-6 };
    // Liquid hold-up on the solid L [mol/m3 of bed] (equations/wall_film.h,
    // UpdateLiquidHoldup). Registered only when a component condenses on the
    // solid (HasLiquidHoldup), after the wall film, so a deck without it
    // keeps its layout exactly. Packed (porous) cells only: 0 in void cells.
    Equation liquid_holdup{ "Liquid Holdup", CellType::CellCentre, EquationType::Differential, ADSIM_EQUATION_UPDATE(UpdateLiquidHoldup)(), 1e-6 };
    Equation velocity{ "Velocity", CellType::CellFace, EquationType::Algebraic, ADSIM_EQUATION_UPDATE(UpdateVelocity)(), 1e-6 };
    ComponentEquation mole_fraction;
    AdsorbentComponentEquation ads_concentration; // Actual adsorbed conc (rate equation), per adsorbent
    // Slow-site loading q2 of the dual-rate LDF components (rate equation), per
    // adsorbent: only the (adsorbent, component) pairs whose model has a slow
    // site (IMassTransferModel::HasSlowSite); empty for every other deck. The
    // total loading stays in ads_concentration.
    AdsorbentComponentEquation ads_concentration_slow;

    // Independent equations - not used in solver
    IndependentEquation total_mole_fraction{ "Total Mole Fraction", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateTotalMoleFraction)() };
    IndependentEquation fluid_density{ "Fluid Density", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateFluidDensity)() };
    IndependentEquation viscosity{ "Viscosity", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateViscosity)() };
    IndependentEquation heat_capacity{ "Heat Capacity", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateHeatCapacity)() };
    IndependentEquation sherwood_number{ "Sherwood Number", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateSherwoodNumber)() };
    IndependentEquation reynolds_number{ "Reynolds Number", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateReynoldsNumber)() };
    IndependentEquation schmidt_number{ "Schmidt Number", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateSchmidtNumber)() };
    IndependentEquation fluid_thermal_conductivity{ "Fluid Thermal Conductivity", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateFluidThermalConductivity)() };
    IndependentEquation axial_thermal_conductivity{ "Axial Thermal Conductivity", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateAxialThermalConductivity)() };
    IndependentEquation internal_heat_transfer_coefficient{ "Internal Heat Transfer Coefficient", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateInternalHeatTransferCoefficient)() };
    IndependentEquation external_heat_transfer_coefficient{ "External Heat Transfer Coefficient", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateExternalHeatTransferCoefficient)() };
    IndependentEquation particle_heat_transfer_coefficient{ "Particle Heat Transfer Coefficient", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateParticleHeatTransferCoefficient)() };
    IndependentEquation molar_mass{ "Molar Mass", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateMolarMass)() };
    IndependentEquation volumetric_flow_rate{ "Volumetric Flow Rate", CellType::CellFace, ADSIM_EQUATION_UPDATE(UpdateVolumetricFlowRate)() };
    IndependentEquation molar_flow_rate{ "Molar Flow Rate", CellType::CellFace, ADSIM_EQUATION_UPDATE(UpdateMolarFlowRate)() };
    IndependentEquation mass_source{ "Mass Source", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateMassSource)() };
    IndependentEquation energy_source{ "Energy Source", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateEnergySource)() };
    IndependentEquation approach_to_fluidisation{ "Approach To Fluidisation", CellType::CellFace, ADSIM_EQUATION_UPDATE(UpdateApproachToFluidisation)() };
    IndependentEquation pressure_gradient{ "Pressure Gradient", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdatePressureGradient)() };
    IndependentEquation axial_dispersion_coefficient{ "Axial Dispersion Coefficient", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateAxialDispersionCoefficient)() };
    ComponentIndependentEquation molar_concentration;
    // Per-component axial dispersion D_ax,i [m2/s] (only when
    // PerComponentDispersion(); a layer with one coefficient copies it to
    // every component).
    ComponentIndependentEquation component_axial_dispersion;
    // Per interior face f (between cells f and f + 1), only when
    // PerComponentDispersion(): the drift sum S_f = sum_j k_j,f (y_j,f+1 - y_j,f),
    // with k_j,f the face value of eb D_ax,j (DispersionFaceCoefficient), and
    // the sum over the components of the mean face mole fraction. The
    // component balance subtracts y_i,f S_f / sum (UpdateMoleFraction).
    IndependentEquation dispersion_drift{ "Dispersion Drift", CellType::CellFace, ADSIM_EQUATION_UPDATE(UpdateDispersionDrift)() };
    vec dispersion_face_mole_sum;
    // Per component (the fluid's order), per interior face, only when
    // PerComponentDispersion() and the Maxwell-Stefan closure is set
    // (SetDispersionClosureForTesting): the dispersive face flux in the form
    // k (y_b - y_a) that UpdateMoleFraction reads. Filled by
    // UpdateDispersionDrift.
    std::vector<vec> dispersion_closure_flux;
    AdsorbentComponentIndependentEquation mass_transfer_coefficient; // per adsorbent
    AdsorbentComponentIndependentEquation slow_mass_transfer_coefficient; // slow-site k2, same pairs as ads_concentration_slow
    ComponentIndependentEquation molecular_diffusion;
    AdsorbentComponentIndependentEquation eq_ads_concentration; // Equilibrium adsorbed conc (from isotherm), per adsorbent
    ComponentIndependentEquation component_mass_source;
    ComponentIndependentEquation component_energy_source;
    ComponentIndependentEquation mole_fraction_face;
    
    // Domain vector
    DomainVectors domain_vectors;
    // Heterogeneous reactions (only when HasReactions(); otherwise empty and
    // never registered). Filled together by UpdateReactions, once per
    // residual evaluation before the balances:
    //   reaction_heat              Q_rxn = sum_k rho_b,k sum_r (-dH_r) eta r [W/m3 bed]
    //                              (0 in an isothermal run)
    //   component_reaction_source  S_i = sum_k rho_b,k sum_r nu_r,i eta r [mol/(m3 bed s)]
    //   reaction_total_source      S_tot = sum_i S_i [mol/(m3 bed s)] (not logged)
    //   reaction_fields            per (solid, reaction): eta r [mol/(kg s)] and
    //                              rho_b,k eta r [mol/(m3 bed s)], 0 where the solid is absent
    // Interior non-void cells only; ghost and void cells hold 0.
    IndependentEquation reaction_heat{ "Reaction Heat", CellType::CellCentre, ADSIM_EQUATION_UPDATE(UpdateReactions)() };
    ComponentIndependentEquation component_reaction_source;
    vec reaction_total_source;
    struct ReactionField {
      AdsorbentID adsorbent;
      std::size_t reaction;  // ReactionID
      std::string reaction_name;
      IndependentEquation rate;         // eta r [mol/(kg s)]
      IndependentEquation extent_rate;  // rho_b,k eta r [mol/(m3 s)]
      // The warm starts of the reaction solves are run data:
      // State::reactions (same index as reaction_fields).
    };
    std::vector<std::unique_ptr<ReactionField>> reaction_fields;


  private:
    std::vector<Equation*> equations_;
    // All independent fields in registration order (what gets logged), split
    // into the residual-required ones and the logging-only diagnostics.
    std::vector<IndependentEquation*> independent_equations_;
    std::vector<IndependentEquation*> residual_independent_equations_;
    std::vector<IndependentEquation*> diagnostic_equations_;
    // Adsorbents present in the bed (ascending ID) and their per-cell presence
    // masks. Built once in Initialise(); pointers into adsorbent_cell_mask_ are
    // handed to the per-adsorbent loading equations via SetActiveMask().
    std::vector<AdsorbentID> adsorbent_ids_;
    std::unordered_map<AdsorbentID, std::vector<bool>> adsorbent_cell_mask_;
    // phi of the pairs in ads_concentration_slow (see FastSiteFraction).
    std::unordered_map<AdsorbentID, std::unordered_map<Component, double>> fast_site_fraction_;
    // Stable pointer tables for residual loops. They point to vector objects,
    // whose storage can resize without invalidating the table.
    std::unordered_map<AdsorbentID, size_t> adsorbent_slot_;
    std::vector<std::vector<const vec*>> loading_rate_terms_;
    std::vector<std::vector<AdsorbentEnergyTerm>> energy_terms_;
    Step* current_step_ = nullptr;
    State* bound_state_ = nullptr;
    mutable std::shared_ptr<State> own_state_;
    State& OwnState() const;  // created on first use
    bool has_reactions_ = false;
    bool per_component_dispersion_ = false;
    std::string wall_film_component_;
    std::string liquid_holdup_component_;
    // Loading equations of the inert (adsorbent, component) pairs: kept out
    // of equations_, held at zero (see IsInertLoading).
    std::vector<Equation*> inert_loadings_;
    void ZeroInertLoadings();
    // Isothermal run: temperature equations not registered in equations_.
    bool isothermal_ = false;
    double isothermal_temperature_ = 0.0;
    // Reduced unknowns (see SetReducedUnknowns). solid_temperature_aliased_ is
    // the effective value: the flag, and LTE, and not isothermal.
    bool alias_lte_solid_temperature_ = true;
    bool derived_concentration_ = true;
    bool solid_temperature_aliased_ = false;
    bool pressure_differential_ = true;
    bool valve_at_end_cell_ = false;
    std::optional<CubicConstants> cubic_override_{};
    std::vector<const Equation*> mole_fraction_ordered_{};
    std::vector<std::string> components_ordered_{};
    // Fills the unregistered fields from the unpacked state: Ts (and dTs/dt)
    // from Tf when aliased, C (and dC/dt) from P and T when derived.
    void SyncDerivedFields();

    // Banded state layout (cell-major, active entries only), resolved once so
    // the per-residual pack/unpack is a straight copy. Built on first use;
    // cleared whenever Initialise/Resize can change the layout.
    struct BandedSlot { double* var; double* ddt_var; const double* res_var; const Equation* eq; size_t cell; };
    mutable std::vector<BandedSlot> banded_slots_;
    const std::vector<BandedSlot>& BandedSlots() const;

  };

} // end adsim namespace
