/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// KPIs of every cycle of a run.
//
// The equation and boundary logs keep only the last settings.max_cycles_to_keep
// cycles (their spatial profiles are large), so KPIs computed from them on
// demand cover only those cycles. The solvers therefore evaluate the KPIs of
// every tracked component when a cycle completes and keep the few numbers in a
// KPIHistory, which is never evicted: a run's KPI history spans all its cycles.
// A KPIRecord is a few dozen doubles per tracked component, so a 2000-cycle run
// holds well under 1 MB. The CSS check of every cycle is kept the same way
// (CSSHistory, cyclic_steady_state.h).

#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <vector>

#include "adsim/solver/kpi_config.h"
#include "adsim/solver/step_end_pressure.h"

namespace adsim {

  class EquationLog;
  class UserData;
  struct BoundaryLog;

  // KPIs of one tracked component at one cycle. A KPI that is not defined for
  // the run (no product drawn, zero denominator) is NaN, and so is every KPI
  // when the component's KPI configuration is incomplete (`valid` false: no
  // feed or no product endpoint).
  //
  // The time integrals behind the reported KPIs (endpoint moles in and out,
  // pump and compressor energy) are the KPI quadratures, integrated by IDAS
  // alongside the solution (kpi_quadrature.h, KPIIntegration::QUADRATURE);
  // an endpoint without them (quadratures turned off) falls back to the
  // trapezoid over its logged samples. The trapezoid values are kept beside
  // them (trapezoid_*). Per-bed-volume KPIs divide by the packed bed's
  // volume (PackedBedVolume: no ghost or void end cells).
  struct KPIRecord {
    int cycle = 0;
    std::string component;
    bool valid = false;
    double purity = std::numeric_limits<double>::quiet_NaN();               // [mol/mol]
    double recovery = std::numeric_limits<double>::quiet_NaN();             // [mol/mol]
    double productivity_mass = std::numeric_limits<double>::quiet_NaN();    // [kg/(kg s)]
    double productivity_volume = std::numeric_limits<double>::quiet_NaN();  // [kg/(m3 s)]
    // Specific electrical energy (compressor and vacuum-pump work per kg of
    // net product). `energy_consumption` is the original name, kept for
    // compatibility; `electrical_energy` holds the same value.
    double energy_consumption = std::numeric_limits<double>::quiet_NaN();   // [J/kg]
    double production_rate = std::numeric_limits<double>::quiet_NaN();      // [mol/s]
    double electrical_energy = std::numeric_limits<double>::quiet_NaN();    // [J/kg], = energy_consumption
    // Specific thermal energy: heat supplied to the bed over the cycle (step
    // energy sources; a heating medium when there is one) per kg of net
    // product. Defined and undefined as the electrical energy.
    double thermal_energy = std::numeric_limits<double>::quiet_NaN();       // [J/kg]
    // Specific cooling duty: heat removed over the cycle per kg of net product,
    // as a positive magnitude. Reported for information, not part of the
    // thermal energy.
    double cooling_duty = std::numeric_limits<double>::quiet_NaN();         // [J/kg]
    // Each step's share of thermal_energy and cooling_duty, in the deck's step
    // order (they sum to the cycle values); empty when `valid` is false.
    std::vector<double> step_thermal_energy;                                // [J/kg]
    std::vector<double> step_cooling_duty;                                  // [J/kg]

    // The same KPIs from the trapezoid over the logged endpoint samples
    // (KPIIntegration::TRAPEZOID) instead of the quadratures: the reported
    // KPIs before the quadratures became the default, kept for comparison.
    // Equal to the KPIs above when the quadratures were off.
    double trapezoid_purity = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_recovery = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_productivity_mass = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_productivity_volume = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_energy_consumption = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_production_rate = std::numeric_limits<double>::quiet_NaN();

    // ---- Breakthrough KPIs (liquid decks; NaN on a gas deck) ----------------
    // bed_volumes_treated: the liquid fed over the cycle in bed volumes,
    // BV = V_feed / V_bed, with V_feed = int n_in v(T, P) dt over the KPI feed
    // endpoints (the inflow, at each logged sample's temperature and
    // pressure, from the liquid EOS) and V_bed the packed bed's volume
    // (PackedBedVolume). The quadrature value scales each feed endpoint's
    // trapezoid volume to its quadrature moles in (the flow-weighted mean
    // molar volume of the samples times the quadrature moles); the trapezoid
    // value is the trapezoid itself.
    // bv10, bv50: the bed volumes fed, counted from the start of the cycle,
    // when the component's outlet c_i / c_i,feed (= x_out / x_feed: the
    // liquid's C does not depend on composition) first reaches 0.1 and 0.5 at
    // a KPI product endpoint. A crossing, not an integral: linear
    // interpolation between the logged samples, so its precision follows the
    // log interval. x_feed is the component's share of the moles fed through
    // the feed endpoints. NaN when not reached in the cycle.
    // carbon_use_rate: m_solid / (BV_x V_bed) [kg/m3], the adsorbent spent
    // per volume of liquid treated to the breakthrough fraction x
    // (KPIConfig::breakthrough_fraction, default 0.1); m_solid the sum over
    // the layers of rho_b V. NaN when BV_x is not reached.
    double bed_volumes_treated = std::numeric_limits<double>::quiet_NaN();            // [-]
    double trapezoid_bed_volumes_treated = std::numeric_limits<double>::quiet_NaN();  // [-]
    double bv10 = std::numeric_limits<double>::quiet_NaN();                           // [-]
    double bv50 = std::numeric_limits<double>::quiet_NaN();                           // [-]
    double carbon_use_rate = std::numeric_limits<double>::quiet_NaN();                // [kg/m3]

    // ---- Drying KPIs (solver/kpi_drying.h) ----------------------------------
    // The water in the gas that leaves through the component's product
    // endpoints. NaN without water in the fluid and on a liquid deck. Each dew
    // point is at the line pressure (the bed-end pressure of the endpoint)
    // and, with the suffix _atm, at 1 atm. Below 0.01 degC it is the frost
    // point, or the dew point over supercooled water
    // (KPIConfig::dew_point_curve), and never below KPIConfig::dew_point_floor.
    //   product_water_ppmv  water of the mixed product over the cycle: moles of
    //                       water over all moles                      [ppmv]
    //   product_dew_point   dew point of that mixed gas; the line pressure is
    //                       the flow-weighted mean                       [K]
    //   dew_point_mean      time average of the outlet dew point over the
    //                       product steps: what the average of a hygrometer
    //                       record gives. Far below product_dew_point when
    //                       the water leaves in a short peak              [K]
    //   dew_point_max       the highest outlet dew point over those steps [K]
    double product_water_ppmv = std::numeric_limits<double>::quiet_NaN();
    double product_dew_point = std::numeric_limits<double>::quiet_NaN();
    double product_dew_point_atm = std::numeric_limits<double>::quiet_NaN();
    double dew_point_mean = std::numeric_limits<double>::quiet_NaN();
    double dew_point_mean_atm = std::numeric_limits<double>::quiet_NaN();
    double dew_point_max = std::numeric_limits<double>::quiet_NaN();
    double dew_point_max_atm = std::numeric_limits<double>::quiet_NaN();

    // ---- Net CO2 removal (solver/emissions.h, the deck's emission factors) --
    // Defined only for the CarbonDioxide product when every emission factor
    // the process uses is set; NaN otherwise, with the unset factors in
    // emissions_missing. The unset boundary terms (counted as 0) are in
    // emissions_excluded.
    //   net_removal_efficiency  m_net / m over the cycle                 [-]
    //   net_removal_rate        m_net per second of cycle, one column    [kg/s]
    //   ncrc                    net CO2 removal cost: the LCOC with m_net
    //                           in place of m (NaN when m_net <= 0)      [currency/kg]
    double net_removal_efficiency = std::numeric_limits<double>::quiet_NaN();  // [-]
    double net_removal_rate = std::numeric_limits<double>::quiet_NaN();        // [kg/s]
    double ncrc = std::numeric_limits<double>::quiet_NaN();                    // [currency/kg]
    std::vector<std::string> emissions_missing;
    std::vector<std::string> emissions_excluded;

    // ---- Plant size (solver/plant_size.h) -----------------------------------
    // The plant that treats KPIConfig::plant.feed_flow with trains of the
    // simulated column. `plant_kpis` is true on a valid record when the
    // inputs are set; otherwise it is false and every field is NaN.
    //   plant_trains            plant feed over the mean feed of one train [-]
    //   plant_trains_installed  plant_trains rounded up                    [-]
    //   plant_vessel_diameter   inner diameter of each vessel              [m]
    //   plant_vessels           installed trains times the beds per train  [-]
    //   plant_bed_volume, plant_adsorbent_mass, plant_inert_mass
    //                           of all the installed vessels          [m3, kg]
    //   plant_footprint         cross-section of all the vessels          [m2]
    bool plant_kpis = false;
    double plant_trains = std::numeric_limits<double>::quiet_NaN();
    double plant_trains_installed = std::numeric_limits<double>::quiet_NaN();
    double plant_vessel_diameter = std::numeric_limits<double>::quiet_NaN();
    double plant_vessels = std::numeric_limits<double>::quiet_NaN();
    double plant_bed_volume = std::numeric_limits<double>::quiet_NaN();
    double plant_adsorbent_mass = std::numeric_limits<double>::quiet_NaN();
    double plant_inert_mass = std::numeric_limits<double>::quiet_NaN();
    double plant_footprint = std::numeric_limits<double>::quiet_NaN();

    // Cycle mole balance of the component [-]: (moles that entered through
    // every endpoint of every step, net, minus the change of the column's gas
    // and adsorbed inventory over the cycle) over the moles that entered,
    // with the endpoint flows from the quadratures (mass_balance_error) or the
    // trapezoid. Zero for exact conservation; NaN without the quadratures
    // (the inventory is recorded with them).
    double mass_balance_error = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_mass_balance_error = std::numeric_limits<double>::quiet_NaN();

    // Cycle energy balance of the column, bed plus wall (CycleEnergyBalance):
    // (net enthalpy in through the endpoints + heat exchanged + conversions
    // inside the column - change of stored energy) over the energy scale [-],
    // with the endpoint enthalpy from the quadratures (energy_balance_error)
    // or from the trapezoid over the logged samples. Not per component: the
    // same on every record of the cycle. Zero for an exactly conservative
    // integration; NaN without the quadratures, in an isothermal run and for a
    // deck with reactions. The terms [J], from the quadratures: enthalpy that
    // entered and left through the endpoints (relative to
    // kEnergyReferenceTemperature, kpi_quadrature.h), the heat into the column
    // (energy sources, heating medium, surroundings, wall ends), the
    // conversion terms (heats of adsorption and condensation released, with
    // the sensible enthalpy the moles carry between the phases) and the change
    // of the stored energy over the cycle.
    double energy_balance_error = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_energy_balance_error = std::numeric_limits<double>::quiet_NaN();
    double energy_in = std::numeric_limits<double>::quiet_NaN();             // [J]
    double energy_out = std::numeric_limits<double>::quiet_NaN();            // [J]
    double heat_exchanged = std::numeric_limits<double>::quiet_NaN();        // [J]
    double energy_conversion = std::numeric_limits<double>::quiet_NaN();     // [J]
    double energy_stored_change = std::numeric_limits<double>::quiet_NaN();  // [J]

    // Uncounted inflow diagnostic: moles of the component that entered the
    // bed over the cycle (gross inflow) through external endpoints that are
    // neither feed nor recycle endpoints of it, e.g. a vent valve that
    // backflows. Connected endpoints (pressure equalisation, every
    // Connection) are not counted: their gas is internal and leaves again
    // elsewhere. `uncounted_inflow_fraction` is that amount over the counted
    // feed (NaN when the feed is not a positive number). Changes no other KPI.
    double uncounted_inflow = std::numeric_limits<double>::quiet_NaN();           // [mol per cycle]
    double uncounted_inflow_fraction = std::numeric_limits<double>::quiet_NaN();  // [mol/mol]

    // ---- Reaction KPIs (KPIConfig::reaction) ------------------------------
    // Set on the records of the key reactant A and of each product P when
    // the deck has reactions and a key reactant is configured; otherwise
    // `reaction_kpis` is false and every field below is NaN (empty unit).
    // The key reactant and the products get a record even when their
    // separation KPIs are not tracked (`valid` then says whether those are
    // configured). From the moles G each component's reactions made in the
    // bed over the cycle (EquationLog::ReactionGeneration) and the moles of A
    // fed, F_A,in (A's KPI feed endpoints, or, when it has none, every
    // endpoint's inflow of A):
    //   conversion        X_A = -G_A / F_A,in           (A's record)
    //   selectivity       S_P = G_P / (-G_A)            (P's record)
    //   reaction_yield    Y_P = G_P / F_A,in            (P's record)
    //   space_time_yield  G_P M_P / (t_cycle m_cat), or / (t_cycle V_bed) with
    //                     the bed-volume basis           (P's record)
    // Plain molar ratios, with no stoichiometric normalisation.
    bool reaction_kpis = false;
    double reaction_generation = std::numeric_limits<double>::quiet_NaN();  // G [mol per cycle]
    double conversion = std::numeric_limits<double>::quiet_NaN();           // [mol/mol]
    double selectivity = std::numeric_limits<double>::quiet_NaN();          // [mol/mol]
    double reaction_yield = std::numeric_limits<double>::quiet_NaN();       // [mol/mol]
    double space_time_yield = std::numeric_limits<double>::quiet_NaN();     // [kg/(kg s)] or [kg/(m3 s)]
    std::string space_time_yield_unit;  // "kg/(kg s)" or "kg/(m3 s)" (the basis); empty without
    // Highest bed temperature over the cycle (the solid temperature in an
    // LTNE run), with the centre of its cell [m from the bottom] and the time
    // from the start of the cycle [s]. The same on every reaction record of
    // the cycle.
    double peak_temperature = std::numeric_limits<double>::quiet_NaN();           // [K]
    double peak_temperature_position = std::numeric_limits<double>::quiet_NaN();  // [m]
    double peak_temperature_time = std::numeric_limits<double>::quiet_NaN();      // [s]
  };

  // One per-cycle KPI of a KPIRecord that can be named from outside the
  // engine: a sensitivity or optimiser output ("Component.kpi") and the
  // observable of an experimental dataset. `unit` is its SI unit as the unit
  // parser reads it. The space-time yield is in kg/(kg*s) on the catalyst
  // mass basis (the default) and in kg/(m3*s) on the bed-volume basis; a
  // record gives its basis in `space_time_yield_unit`.
  struct KPIField {
    const char* name;
    double KPIRecord::*field;
    const char* unit;
  };

  // Every named KPI, in a fixed order. sensitivity::KPINames() and the KPI
  // observables of experimental data are derived from this one list.
  const std::vector<KPIField>& KPIFields();

  // The entry named `name`, or nullptr.
  const KPIField* FindKPIField(std::string_view name);

  // Highest bed temperature of one logged cycle: the fluid temperature (the
  // solid temperature in an LTNE run) over the packed cells and every logged
  // point of every step. NaN fields when the cycle is not logged.
  struct PeakTemperature {
    double temperature = std::numeric_limits<double>::quiet_NaN();  // [K]
    double position = std::numeric_limits<double>::quiet_NaN();     // [m] cell centre, from the bottom
    double time = std::numeric_limits<double>::quiet_NaN();         // [s] from the start of the cycle
  };
  PeakTemperature CyclePeakTemperature(const EquationLog& eq_log, int cycle);

  enum class KPIIntegration;
  class KPIParams;

  // The breakthrough KPIs of one component at one logged cycle (the KPIRecord
  // fields of the same names; see there). All NaN on a gas deck or when the
  // component's KPI configuration is incomplete.
  struct BreakthroughKPIs {
    double bed_volumes_treated = std::numeric_limits<double>::quiet_NaN();
    double trapezoid_bed_volumes_treated = std::numeric_limits<double>::quiet_NaN();
    double bv10 = std::numeric_limits<double>::quiet_NaN();
    double bv50 = std::numeric_limits<double>::quiet_NaN();
    double bv_breakthrough = std::numeric_limits<double>::quiet_NaN();  // at `breakthrough_fraction`
    double carbon_use_rate = std::numeric_limits<double>::quiet_NaN();
  };
  BreakthroughKPIs ComputeBreakthroughKPIs(const KPIParams& params, double breakthrough_fraction);
  // Cycle mole balance of one component at one logged cycle [-]
  // (KPIRecord::mass_balance_error): the net moles that entered through every
  // endpoint of every step, plus the moles the reactions made in the bed
  // (EquationLog::ReactionGeneration; 0 without reactions), minus the change
  // of the column inventory over the cycle, over the moles supplied: those
  // that entered plus those the reactions made (a reactant's net generation
  // is negative and adds nothing). NaN when the cycle's step balances
  // (recorded with the KPI quadratures) or a stream log are missing, or when
  // the moles supplied are at or below CycleBalanceFloor (round-off).
  // `integration` picks the endpoint integrals (kpis.h: QUADRATURE, which
  // falls back to the trapezoid per endpoint, or TRAPEZOID).
  double CycleMassBalanceError(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                               const std::string& component, KPIIntegration integration);
  // The moles supplied [mol] at or below which a component's cycle balance
  // is round-off, and CycleMassBalanceError gives NaN:
  //  * kCycleBalanceInventoryFloor of the column inventory at the start of
  //    the cycle (all components, gas and adsorbed). This is the rule of a
  //    gas deck, and of a liquid deck with trace scaling off.
  //  * On a liquid deck, a component with a reference mole fraction x_ref
  //    (SystemData::reference_mole_fraction, Equations::ScaleTraceTolerances)
  //    uses kCycleBalanceTraceFloor * x_ref * the moles of all components
  //    that entered over the cycle, if that is smaller: a trace solute is
  //    checked against its own scale, not the solvent's.
  inline constexpr double kCycleBalanceInventoryFloor = 1e-12;
  inline constexpr double kCycleBalanceTraceFloor = 1e-6;
  double CycleBalanceFloor(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                           const std::string& component, double inventory);
  // The trace part of that floor on plain numbers: kCycleBalanceTraceFloor *
  // x_ref * total_entered [mol], where total_entered is the moles of all
  // components that entered over the cycle. NaN when x_ref is not a positive
  // finite number (no trace reference). The per-component CSS balance
  // (CyclicSteadyState::NegligibleThroughput) uses the same rule.
  double TraceBalanceFloor(double reference_mole_fraction, double total_entered);
  // With the default integration (the quadratures).
  double CycleMassBalanceError(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                               const std::string& component);

  // Cycle energy balance of one logged cycle (KPIRecord::energy_balance_error).
  // The control volume is the bed plus the wall. Over the cycle's steps, from
  // the step balances (StepBalance, kpi_quadrature.h):
  //   in, out     endpoint enthalpy, sum_c n_c (h_c(T) - h_c(T_ref)) entering
  //               and leaving, at the stream-side temperature
  //   heat        energy sources + heating medium (jacket and internal
  //               exchanger) + surroundings + conduction through the wall ends
  //   conversion  heat of adsorption and of condensation released (the
  //               energy balances' own source terms) plus the sensible
  //               enthalpy the transferred moles carry from the gas to the
  //               adsorbed phase or the liquid
  //   stored      ColumnEnergy at the end of the last step minus that at the
  //               start of the first
  //   error = (in - out + heat + conversion - stored) / scale,
  //   scale = gross endpoint enthalpy + gross heat (each heat and conversion
  //           term's cell magnitudes) + |stored|
  // NaN when a step balance or its energy terms are missing (no
  // quadratures, a failed step), in an isothermal run, for a deck with
  // reactions, and when the scale is round-off (below 1e-12 of the stored
  // energy's magnitude). `integration` picks the endpoint enthalpy (the
  // quadratures, or the trapezoid over the logged samples); the heat and
  // conversion terms are quadratures in both.
  struct CycleEnergyBalance {
    double error = std::numeric_limits<double>::quiet_NaN();
    double energy_in = std::numeric_limits<double>::quiet_NaN();             // [J]
    double energy_out = std::numeric_limits<double>::quiet_NaN();            // [J]
    double heat_exchanged = std::numeric_limits<double>::quiet_NaN();        // [J]
    double conversion = std::numeric_limits<double>::quiet_NaN();            // [J]
    double stored_change = std::numeric_limits<double>::quiet_NaN();         // [J]
    double scale = std::numeric_limits<double>::quiet_NaN();                 // [J]
    // The parts of heat_exchanged and conversion [J].
    double heater = std::numeric_limits<double>::quiet_NaN();
    double medium = std::numeric_limits<double>::quiet_NaN();     // jacket + internal exchanger
    double ambient = std::numeric_limits<double>::quiet_NaN();
    double wall_ends = std::numeric_limits<double>::quiet_NaN();
    double adsorption = std::numeric_limits<double>::quiet_NaN();  // heat of adsorption + its transfer term
    double latent = std::numeric_limits<double>::quiet_NaN();      // heat of condensation + its transfer term
    double latent_heat = std::numeric_limits<double>::quiet_NaN(); // the heat of condensation alone
  };
  CycleEnergyBalance ComputeCycleEnergyBalance(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                                               KPIIntegration integration);

  // KPIs of every tracked component of `config` at one logged cycle, computed
  // from the logs, plus the records of the reaction KPIs' key reactant and
  // products (KPIRecord::reaction_kpis). The endpoint references are re-bound by ID against `steps`
  // first (on a copy), so a step or stream renamed since they were resolved
  // still counts. Empty when no component is tracked.
  std::vector<KPIRecord> ComputeCycleKPIs(const KPIConfig& config, const std::vector<Step>& steps,
                                          const EquationLog& eq_log, const BoundaryLog& b_log,
                                          int cycle);

  // The KPIs of each completed cycle, recorded when the cycle completed,
  // with the pressure each step ended at (StepEndPressure).
  class KPIHistory {
  public:
    void Clear() {
      records_.clear();
      step_pressures_.clear();
    }
    // Compute and keep the KPIs and step-end pressures of `cycle` (replaces
    // an earlier record of it).
    // With `data`, the records also carry the net CO2 removal KPIs of its
    // emission factors (solver/emissions.h, ApplyNetRemovalKPIs) and the
    // plant-size KPIs (solver/plant_size.h, ApplyPlantSizeKPIs).
    void Record(const KPIConfig& config, const std::vector<Step>& steps,
                const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                const UserData* data = nullptr);

    bool HasStepPressures(int cycle) const { return step_pressures_.find(cycle) != step_pressures_.end(); }
    // The step-end pressures of one cycle (empty when it was not recorded).
    const std::vector<StepEndPressure>& StepPressures(int cycle) const;

    bool Has(int cycle) const { return records_.find(cycle) != records_.end(); }
    // The records of one cycle (empty when it was not recorded).
    const std::vector<KPIRecord>& Cycle(int cycle) const;
    // Recorded cycle indices, ascending.
    std::vector<int> Cycles() const;
    const std::map<int, std::vector<KPIRecord>>& Records() const { return records_; }

  private:
    std::map<int, std::vector<KPIRecord>> records_;
    std::map<int, std::vector<StepEndPressure>> step_pressures_;
  };

}  // namespace adsim
