/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/manifests.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "adsim/equations/isotherm_kinds.h"
#include "adsim/objects/component_properties.h"
#include "adsim/math/unit_parser.h"
#include "adsim/math/user_variables.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/porous_media.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"
#include "adsim/solver/log.h"
#include "adsim/solver/operating_limits.h"
#include "adsim/solver/optimisation_driver.h"
#include "adsim/solver/warning_settings.h"
#include "view_json.h"

namespace adsim {

  using namespace view_json;

  // ---- KPIs --------------------------------------------------------------------

  namespace {

    // The better direction of each KPI that has one (KpiDefinition::better);
    // the others are "none". A trapezoid_ diagnostic takes its twin's.
    const std::map<std::string, std::string>& KpiBetter() {
      static const std::map<std::string, std::string> better = {
        {"purity", "higher"},
        {"recovery", "higher"},
        {"productivity_mass", "higher"},
        {"productivity_volume", "higher"},
        {"production_rate", "higher"},
        {"energy_consumption", "lower"},
        {"electrical_energy", "lower"},
        {"thermal_energy", "lower"},
        {"cooling_duty", "lower"},
        {"step_thermal_energy", "lower"},
        {"step_cooling_duty", "lower"},
        {"bed_volumes_treated", "higher"},
        {"bv10", "higher"},
        {"bv50", "higher"},
        {"carbon_use_rate", "lower"},
        {"conversion", "higher"},
        {"selectivity", "higher"},
        {"reaction_yield", "higher"},
        {"space_time_yield", "higher"},
        {"peak_temperature", "lower"},
        {"product_water_ppmv", "lower"},
        {"product_dew_point", "lower"},
        {"product_dew_point_atm", "lower"},
        {"dew_point_mean", "lower"},
        {"dew_point_mean_atm", "lower"},
        {"dew_point_max", "lower"},
        {"dew_point_max_atm", "lower"},
        {"plant_trains", "lower"},
        {"plant_trains_installed", "lower"},
        {"plant_vessel_diameter", "lower"},
        {"plant_vessels", "lower"},
        {"plant_bed_volume", "lower"},
        {"plant_adsorbent_mass", "lower"},
        {"plant_inert_mass", "lower"},
        {"plant_footprint", "lower"},
        {"cost_per_kg_life", "lower"},
        {"cost_per_kg_life_undiscounted", "lower"},
        {"net_removal_efficiency", "higher"},
        {"net_removal_rate", "higher"},
        {"ncrc", "lower"},
        {"net_removed_kg_life", "higher"},
        {"net_removal_efficiency_life", "higher"},
        {"ncrc_life", "lower"},
        {"ncrc_life_undiscounted", "lower"},
        {"productivity_life", "higher"},
        {"energy_per_kg_life", "lower"},
        {"thermal_per_kg_life", "lower"},
        {"product_kg", "higher"},
        {"sorbent_used_kg", "lower"},
      };
      return better;
    }

  }  // namespace

  const std::vector<KpiDefinition>& KpiDefinitions() {
    static const std::vector<KpiDefinition> kpis = [] {
      std::vector<KpiDefinition> kpis = {
        {"purity", "Purity", "purity", "mol/mol", "purity",
         "Mole fraction of the component in the net product, averaged over the cycle."},
        {"recovery", "Recovery", "recovery", "mol/mol", "recovery",
         "Moles of the component leaving in the net product per mole fed, over the cycle."},
        {"productivity_mass", "Productivity (per adsorbent mass)", "productivity", "kg/(kg s)", "productivity",
         "Mass of the component in the net product per second per kilogram of adsorbent."},
        {"productivity_volume", "Productivity (per bed volume)", "productivity", "kg/(m3 s)", "productivity",
         "Mass of the component in the net product per second per cubic metre of packed bed (no ghost or void end "
         "cells)."},
        {"energy_consumption", "Specific energy", "energy", "J/kg", "energy",
         "Compressor and vacuum-pump work per kilogram of net product (the original name of the electrical energy, "
         "which holds the same value).",
         false},
        {"production_rate", "Production rate", "production", "mol/s", "productivity",
         "Moles of the component in the net product per second of cycle."},
        {"electrical_energy", "Electrical energy", "electrical energy", "J/kg", "energy",
         "Compressor and vacuum-pump work per kilogram of net product."},
        {"thermal_energy", "Thermal energy", "thermal energy", "J/kg", "thermal",
         "Heat supplied to the bed over the cycle (energy sources, heating medium) per kilogram of net product."},
        {"cooling_duty", "Cooling duty", "cooling duty", "J/kg", "thermal",
         "Heat removed from the bed over the cycle per kilogram of net product, as a positive magnitude; for "
         "information, not part of the thermal energy."},
        {"step_thermal_energy", "Thermal energy by step", "step thermal energy", "J/kg", "thermal",
         "Each step's share of the thermal energy, in the deck's step order.", true, true},
        {"step_cooling_duty", "Cooling duty by step", "step cooling duty", "J/kg", "thermal",
         "Each step's share of the cooling duty, in the deck's step order.", true, true},
        // Breakthrough KPIs of a liquid deck (NaN on a gas deck).
        {"bed_volumes_treated", "Bed volumes treated", "bed volumes treated", "-", "liquid",
         "Liquid fed over the cycle in volumes of the packed bed (liquid decks; NaN on a gas deck)."},
        {"bv10", "Bed volumes to 10 % breakthrough", "BV10", "-", "liquid",
         "Bed volumes fed from the start of the cycle when the outlet c/c_feed of the component first reaches 0.1, "
         "interpolated between logged samples; NaN when not reached."},
        {"bv50", "Bed volumes to 50 % breakthrough", "BV50", "-", "liquid",
         "Bed volumes fed from the start of the cycle when the outlet c/c_feed of the component first reaches 0.5, "
         "interpolated between logged samples; NaN when not reached."},
        {"carbon_use_rate", "Carbon use rate", "carbon use rate", "kg/m3", "liquid",
         "Adsorbent mass per volume of liquid treated to the breakthrough fraction (kpi.breakthrough_fraction); NaN "
         "when it is not reached."},
        // Net CO2 removal (solver/emissions.h): the CarbonDioxide record only.
        {"net_removal_efficiency", "Net removal efficiency", "net removal eff.", "-", "emissions",
         "CO2 captured over the cycle less the emissions it causes (electricity, heat, cooling, transport and "
         "storage, sorbent replacement and construction pro rata, from the deck's emissions.* factors), per kg "
         "captured. NaN for another component or when a factor the process uses is unset."},
        {"net_removal_rate", "Net removal rate", "net removal rate", "kg/s", "emissions",
         "Net CO2 removed per second of cycle by one column (the captured CO2 less the emissions it causes). NaN "
         "when the net removal efficiency is."},
        {"ncrc", "Net CO2 removal cost", "NCRC", "1/kg", "emissions",
         "The levelised cost of the cost estimate (annualised CAPEX and annual OPEX) per kg of net CO2 removed, "
         "in the deck's currency per kg. NaN when the net removal is undefined or not positive."},
        // Drying KPIs (solver/kpi_drying.h; NaN without water in the product gas).
        {"product_water_ppmv", "Product water content", "product water", "ppmv", "drying",
         "Moles of water per million moles of the gas that leaves through the product endpoints, mixed over "
         "the cycle (ppmv). NaN without water in the fluid."},
        {"product_dew_point", "Product dew point", "product dew point", "K", "drying",
         "Dew point of the mixed product gas at the line pressure (the flow-weighted mean bed-end pressure of "
         "the product endpoints). Below 0.01 degC it is the frost point, or the dew point over supercooled "
         "water (the dew point curve of the KPI settings)."},
        {"product_dew_point_atm", "Product dew point (1 atm)", "product dew point (1 atm)", "K", "drying",
         "Dew point of the mixed product gas at 1 atm. Below 0.01 degC it is the frost point, or the dew point "
         "over supercooled water (the dew point curve of the KPI settings)."},
        {"dew_point_mean", "Mean dew point", "mean dew point", "K", "drying",
         "Time average of the outlet dew point over the product steps, at the line pressure: the average of a "
         "hygrometer record, not the dew point of the mixed product. Below 0.01 degC it is the frost point, or "
         "the dew point over supercooled water (the dew point curve of the KPI settings)."},
        {"dew_point_mean_atm", "Mean dew point (1 atm)", "mean dew point (1 atm)", "K", "drying",
         "Time average of the outlet dew point over the product steps, at 1 atm. Below 0.01 degC it is the "
         "frost point, or the dew point over supercooled water (the dew point curve of the KPI settings)."},
        {"dew_point_max", "Maximum dew point", "max dew point", "K", "drying",
         "Highest outlet dew point over the product steps, at the line pressure. Below 0.01 degC it is the "
         "frost point, or the dew point over supercooled water (the dew point curve of the KPI settings)."},
        {"dew_point_max_atm", "Maximum dew point (1 atm)", "max dew point (1 atm)", "K", "drying",
         "Highest outlet dew point over the product steps, at 1 atm. Below 0.01 degC it is the frost point, or "
         "the dew point over supercooled water (the dew point curve of the KPI settings)."},
        // Plant size (solver/plant_size.h; NaN without the kpi.plant.* inputs).
        {"plant_trains", "Plant trains", "plant trains", "-", "plant",
         "Plant feed (kpi.plant.feed_flow) over the mean feed of one train at the simulated velocity: a real "
         "number, for optimisation. NaN without the kpi.plant.* inputs."},
        {"plant_trains_installed", "Plant trains (installed)", "installed trains", "-", "plant",
         "The plant trains rounded up to a whole number."},
        {"plant_vessel_diameter", "Plant vessel diameter", "vessel diameter", "m", "plant",
         "Inner diameter of each vessel: the largest that kpi.plant.max_diameter and "
         "kpi.plant.min_length_to_diameter permit at the simulated bed length."},
        {"plant_vessels", "Plant vessels", "vessels", "-", "plant",
         "Installed trains times the beds per train."},
        {"plant_bed_volume", "Plant bed volume", "plant bed volume", "m3", "plant",
         "Packed bed volume of all the installed vessels."},
        {"plant_adsorbent_mass", "Plant adsorbent mass", "plant adsorbent", "kg", "plant",
         "Mass of the solids that adsorb or react, in all the installed vessels."},
        {"plant_inert_mass", "Plant inert mass", "plant inert", "kg", "plant",
         "Mass of the solids with only Inert isotherms and no reactions, in all the installed vessels."},
        {"plant_footprint", "Plant footprint", "footprint", "m2", "plant",
         "Inner cross-section of all the installed vessels, without walls or the space between them."},
        // Reaction KPIs (KPIConfig::reaction): only on the key reactant's and the products' records.
        {"conversion", "Conversion", "conversion", "mol/mol", "reaction",
         "Moles of the key reactant the reactions consumed per mole of it fed, over the cycle (key reactant's "
         "record).", true, false, false, true},
        {"selectivity", "Selectivity", "selectivity", "mol/mol", "reaction",
         "Moles of the product the reactions made per mole of key reactant they consumed, over the cycle; no "
         "stoichiometric normalisation.", true, false, false, true},
        {"reaction_yield", "Yield", "yield", "mol/mol", "reaction",
         "Moles of the product the reactions made per mole of key reactant fed, over the cycle; no stoichiometric "
         "normalisation.", true, false, false, true},
        {"space_time_yield", "Space-time yield", "space-time yield", "kg/(kg s)", "reaction",
         "Mass of the product the reactions made per second of cycle per kilogram of catalyst (the solids that "
         "carry the reactions), or per cubic metre of bed (kg/(m3 s), space_time_yield_unit) with the bed-volume "
         "basis.", true, false, false, true},
        {"peak_temperature", "Peak temperature", "peak T", "K", "reaction",
         "Highest bed temperature over the cycle (the solid temperature in an LTNE run).", true, false, false, true},
        {"peak_temperature_position", "Peak temperature position", "peak T position", "m", "reaction",
         "Centre of the cell of the peak temperature, from the bottom of the column.", true, false, false, true},
        {"peak_temperature_time", "Peak temperature time", "peak T time", "s", "reaction",
         "Time of the peak temperature from the start of the cycle.", true, false, false, true},
        {"reaction_generation", "Reaction generation", "generated", "mol", "reaction",
         "Moles of the component the reactions made in the bed over the cycle (negative when consumed).", true,
         false, false, true},
        // Lifetime KPIs (LifetimeResult::kpis): defined only after a lifetime run.
        {"cost_per_kg_life", "Lifetime cost per kg", "lifetime cost", "1/kg", "cost",
         "Discounted levelised cost over the lifetime run: the yearly plant cost (annualised CAPEX, fixed OPEX, "
         "electricity and the sorbent fills bought that year) and product, each discounted at cost.discount_rate, "
         "summed over the plant life, cost over product, in the deck's currency per kg. NaN without a lifetime run or product.",
         true, false, false, false, true},
        {"cost_per_kg_life_undiscounted", "Lifetime cost per kg (undiscounted)", "lifetime cost (undisc.)",
         "1/kg", "cost",
         "Total plant cost over total product of the lifetime run, not discounted (the cumulative-average cost "
         "at the end of the plant life), in the deck's currency per kg. NaN without a lifetime run or product.",
         true, false, false, false, true},
        {"net_removed_kg_life", "Lifetime net removal", "net removed", "kg", "emissions",
         "CO2 captured over the lifetime run less the emissions it causes, year by year, with the first sorbent "
         "fill and the construction term at year 0, for the whole plant. NaN without a lifetime run or when a "
         "factor the process uses is unset; negative when the plant emits more than it captures.",
         true, false, false, false, true},
        {"net_removal_efficiency_life", "Lifetime net removal efficiency", "net removal eff. (life)", "-",
         "emissions", "Lifetime net removal over the CO2 captured over the lifetime run.", true, false, false,
         false, true},
        {"ncrc_life", "Lifetime net CO2 removal cost", "NCRC (life)", "1/kg", "emissions",
         "Discounted lifetime cost over the discounted net removal (year 0 undiscounted), in the deck's currency "
         "per kg. NaN when the net removal is undefined or not positive.", true, false, false, false, true},
        {"ncrc_life_undiscounted", "Lifetime net CO2 removal cost (undiscounted)", "NCRC (life, undisc.)", "1/kg",
         "emissions", "Total plant cost over the total net removal of the lifetime run, not discounted. NaN when "
         "the net removal is undefined or not positive.", true, false, false, false, true},
        {"productivity_life", "Lifetime productivity", "productivity (life)", "kg/(kg s)", "productivity",
         "Product of the component over the lifetime run per kilogram of adsorbent (the column's solids) per "
         "second of operation. NaN without a lifetime run.", true, false, false, false, true},
        {"energy_per_kg_life", "Lifetime electrical energy", "electrical energy (life)", "J/kg", "energy",
         "Compressor and vacuum-pump work over the lifetime run per kilogram of product. NaN without a lifetime "
         "run or product.", true, false, false, false, true},
        {"thermal_per_kg_life", "Lifetime thermal energy", "thermal energy (life)", "J/kg", "thermal",
         "Heat supplied over the lifetime run per kilogram of product. NaN without a lifetime run or product.",
         true, false, false, false, true},
        {"product_kg", "Lifetime product", "product (life)", "kg", "productivity",
         "Mass of the component in the net product of one column over the lifetime run. NaN without a lifetime "
         "run.", true, false, false, false, true},
        {"sorbent_used_kg", "Lifetime sorbent used", "sorbent used (life)", "kg", "cost",
         "Adsorbent of one column over the lifetime run: the first fill plus the degrading adsorbents of each "
         "replacement. The same for every component. NaN without a lifetime run.", true, false, false, false, true},
        // Diagnostics: the same KPIs from the trapezoid over the logged samples, and the cycle mole balance.
        {"trapezoid_purity", "Purity (trapezoid)", "purity (trap.)", "mol/mol", "purity",
         "Purity from the trapezoid over the logged endpoint samples instead of the KPI quadratures (the reported "
         "basis); equal to purity when the quadratures were off.", false, false, true},
        {"trapezoid_recovery", "Recovery (trapezoid)", "recovery (trap.)", "mol/mol", "recovery",
         "Recovery from the trapezoid over the logged endpoint samples.", false, false, true},
        {"trapezoid_productivity_mass", "Productivity per adsorbent mass (trapezoid)", "productivity mass (trap.)",
         "kg/(kg s)", "productivity", "Productivity per kilogram of adsorbent from the trapezoid over the logged "
         "samples.", false, false, true},
        {"trapezoid_productivity_volume", "Productivity per bed volume (trapezoid)", "productivity volume (trap.)",
         "kg/(m3 s)", "productivity", "Productivity per cubic metre of packed bed from the trapezoid over the logged "
         "samples.", false, false, true},
        {"trapezoid_energy_consumption", "Specific energy (trapezoid)", "energy (trap.)", "J/kg", "energy",
         "Compressor and vacuum-pump work per kilogram of net product from the trapezoid over the logged samples.",
         false, false, true},
        {"trapezoid_production_rate", "Production rate (trapezoid)", "production rate (trap.)", "mol/s",
         "productivity", "Production rate from the trapezoid over the logged samples.", false, false, true},
        {"mass_balance_error", "Mole balance error", "mass balance error", "mol/mol", "balance",
         "Cycle mole balance of the component as a fraction of the moles that entered (zero for exact conservation), "
         "with the endpoint flows from the KPI quadratures; NaN without the quadratures.", false, false, true},
        {"trapezoid_mass_balance_error", "Mole balance error (trapezoid)", "mass balance error (trap.)", "mol/mol",
         "balance", "Cycle mole balance error with the endpoint flows from the trapezoid over the logged samples.",
         false, false, true},
        {"energy_balance_error", "Energy balance error", "energy balance error", "J/J", "balance",
         "Cycle energy balance of the column, bed plus wall: (enthalpy in - enthalpy out through the endpoints + "
         "heat exchanged + heats of adsorption and condensation - change of stored energy) over the gross energy "
         "moved, with the endpoint enthalpy from the KPI quadratures. The same on every record of the cycle; NaN "
         "without the quadratures, in an isothermal run and with reactions.", false, false, true},
        {"trapezoid_energy_balance_error", "Energy balance error (trapezoid)", "energy balance error (trap.)", "J/J",
         "balance", "Cycle energy balance error with the endpoint enthalpy from the trapezoid over the logged "
         "samples.", false, false, true},
        {"energy_in", "Enthalpy in", "enthalpy in", "J", "balance",
         "Enthalpy that entered the column through the endpoints over the cycle, relative to 298.15 K.", false,
         false, true},
        {"energy_out", "Enthalpy out", "enthalpy out", "J", "balance",
         "Enthalpy that left the column through the endpoints over the cycle, relative to 298.15 K.", false, false,
         true},
        {"heat_exchanged", "Heat exchanged", "heat exchanged", "J", "balance",
         "Heat into the column over the cycle: energy sources, heating medium, surroundings and wall ends "
         "(negative when it lost heat).", false, false, true},
        {"energy_conversion", "Energy conversion", "conversion", "J", "balance",
         "Heats of adsorption and condensation released in the column over the cycle, with the sensible enthalpy "
         "the moles carry between the phases.", false, false, true},
        {"energy_stored_change", "Stored energy change", "stored energy change", "J", "balance",
         "Change of the energy stored in the gas, solid, adsorbed phase, wall and liquid over the cycle.", false,
         false, true},
        {"uncounted_inflow", "Uncounted inflow", "uncounted inflow", "mol", "balance",
         "Moles of the component that entered the bed in the cycle through unconnected endpoints that are neither "
         "feed nor recycle endpoints of it (gross inflow, e.g. a vent that backflows).", false, false, true},
        {"uncounted_inflow_fraction", "Uncounted inflow fraction", "uncounted inflow fraction", "mol/mol", "balance",
         "Uncounted inflow over the counted feed of the component.", false, false, true},
        // Diagnostic twin of bed_volumes_treated (liquid decks).
        {"trapezoid_bed_volumes_treated", "Bed volumes treated (trapezoid)", "bed volumes treated (trap.)", "-",
         "liquid", "Bed volumes treated from the trapezoid over the logged samples.", false, false, true},
      };
      for (auto& k : kpis) {
        const std::string twin = k.key.rfind("trapezoid_", 0) == 0 ? k.key.substr(10) : k.key;
        if (auto it = KpiBetter().find(twin); it != KpiBetter().end()) k.better = it->second;
      }
      return kpis;
    }();
    return kpis;
  }

  std::string KpiManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    Value list(rapidjson::kArrayType);
    for (const auto& k : KpiDefinitions()) {
      Value v(rapidjson::kObjectType);
      Set(v, "key", k.key, a);
      Set(v, "label", k.label, a);
      Set(v, "short_label", k.short_label, a);
      Set(v, "unit", k.unit, a);
      Set(v, "family", k.family, a);
      Set(v, "description", k.description, a);
      Set(v, "display", k.display, a);
      Set(v, "per_step", k.per_step, a);
      Set(v, "diagnostic", k.diagnostic, a);
      Set(v, "reaction", k.reaction, a);
      Set(v, "lifetime", k.lifetime, a);
      Set(v, "better", k.better, a);
      list.PushBack(v, a);
    }
    return Write(list, options.pretty);
  }

  // ---- units -------------------------------------------------------------------

  namespace {

    // UnitCategory values by their snake_case name, in the builder's order.
    const std::vector<std::pair<std::string, UnitCategory>>& Categories() {
      static const std::vector<std::pair<std::string, UnitCategory>> out = [] {
        std::map<std::string, UnitCategory> by_name;
        for (int i = 0; i <= static_cast<int>(UnitCategory::MassConcentration); ++i) {
          const auto c = static_cast<UnitCategory>(i);
          by_name.emplace(build::VariableCategoryKind(c), c);
        }
        std::vector<std::pair<std::string, UnitCategory>> v;
        for (const auto& name : build::VariableCategoryKinds())
          if (auto it = by_name.find(name); it != by_name.end()) v.emplace_back(name, it->second);
        return v;
      }();
      return out;
    }

    // Display units a front end offers for each category, most common first.
    // Only the symbols are listed: factor, offset and category come from the
    // unit parser (a test checks each parses into its category). Any other
    // unit the parser accepts can be typed; check it with CheckUnit.
    const std::map<std::string, std::vector<std::string>>& SuggestedUnits() {
      static const std::map<std::string, std::vector<std::string>> units = {
        {"dimensionless", {"-"}},
        {"time", {"s", "ms", "min", "h", "day"}},
        {"length", {"m", "cm", "mm", "um", "nm", "in", "ft"}},
        {"temperature", {"K", "degC", "degF"}},
        {"pressure", {"Pa", "kPa", "MPa", "bar", "mbar", "atm", "psi", "Torr", "mmHg"}},
        {"energy", {"J", "kJ", "MJ", "kWh"}},
        {"specific_molar_energy", {"J/mol", "kJ/mol", "kcal/mol"}},
        {"inverse_time", {"1/s", "1/min", "1/h"}},
        {"velocity", {"m/s", "cm/s", "m/min", "m/h"}},
        {"volumetric_flow_rate", {"m3/s", "m3/h", "L/s", "L/min", "cm3/s", "ccm", "mL/min"}},
        {"molar_flow_rate", {"mol/s", "mmol/s", "mol/min", "kmol/h", "SCCM", "SCFM", "Nm3/h"}},
        {"mass_flow_rate", {"kg/s", "kg/h", "g/s", "g/min"}},
        {"mole_fraction", {"mol/mol", "%", "ppm"}},
        {"viscosity", {"Pa.s", "mPa.s", "cP"}},
        {"density", {"kg/m3", "g/cm3", "g/L"}},
        {"mass_concentration", {"kg/m3", "g/L", "mg/L", "ug/L", "ng/L"}},
        {"molar_concentration", {"mol/m3", "mol/L", "mmol/L"}},
        {"heat_capacity", {"J/(kg-K)", "kJ/(kg-K)"}},
        {"molar_mass", {"kg/mol", "g/mol"}},
        {"thermal_conductivity", {"W/(m-K)"}},
        {"heat_transfer_coefficient", {"W/(m2-K)", "kW/(m2-K)"}},
        {"pressure_gradient", {"Pa/m", "kPa/m", "bar/m"}},
        {"adsorbed_concentration", {"mol/kg", "mmol/g"}},
        {"mass", {"kg", "g", "mg"}},
        {"volume", {"m3", "L", "cm3", "mL"}},
        {"molar_amount", {"mol", "mmol", "kmol"}},
        {"area", {"m2", "cm2", "mm2"}},
        {"diffusivity", {"m2/s", "cm2/s"}},
        {"specific_energy", {"J/kg", "kJ/kg", "MJ/kg", "kWh/kg"}},
        {"custom", {}},
      };
      return units;
    }

    // Unit categories of the manifest that are not user-variable categories
    // (UnitCategory): the units of isotherm and rate parameters, power and
    // the productivity KPIs. Each is known by its dimension; a unit of that
    // dimension the parser places in no UnitCategory (Custom) is in it.
    // productivity_mass has the dimension of inverse_time: CheckUnit gives
    // inverse_time for its units, and accepts them for either key.
    struct ExtraCategory {
      std::string key;
      std::string name;
      std::string si_unit;
      Dimension dimension;
      std::vector<std::string> units;  // suggested display units, the SI unit first
    };

    const std::vector<ExtraCategory>& ExtraCategories() {
      static const std::vector<ExtraCategory> extra = {
        {"inverse_pressure", "Inverse pressure", "1/Pa", {1, -1, 2, 0, 0}, {"1/Pa", "1/kPa", "1/bar", "1/atm"}},
        {"henry_coefficient", "Henry coefficient", "mol/(kg-Pa)", {1, -2, 2, 0, 1},
         {"mol/(kg-Pa)", "mol/(kg-kPa)", "mol/(kg-bar)", "mmol/(g-bar)"}},
        {"molar_volume", "Molar volume", "m3/mol", {3, 0, 0, 0, -1}, {"m3/mol", "L/mol", "cm3/mol"}},
        {"ldf2_rate_constant", "LDF2 rate constant", kLdf2RateConstantUnit, {0, 1, -1, 0, -1},
         {kLdf2RateConstantUnit, "g/(mol-s)"}},
        {"molar_heat_capacity", "Molar heat capacity", "J/(mol-K)", {2, 1, -2, -1, -1},
         {"J/(mol-K)", "kJ/(mol-K)"}},
        {"power", "Power", "W", {2, 1, -3, 0, 0}, {"W", "kW", "MW"}},
        {"productivity_mass", "Productivity (per adsorbent mass)", "kg/(kg-s)", {0, 0, -1, 0, 0},
         {"kg/(kg-s)", "kg/(kg-h)", "kg/(kg-day)"}},
        {"productivity_volume", "Productivity (per bed volume)", "kg/(m3-s)", {-3, 1, -1, 0, 0},
         {"kg/(m3-s)", "kg/(m3-h)", "kg/(m3-day)", "kg/(L-h)"}},
        // Units of registry values (the deck view's unit_category).
        {"inverse_temperature", "Inverse temperature", "1/K", {0, 0, 0, -1, 0}, {"1/K"}},
        {"inverse_length", "Inverse length", "1/m", {-1, 0, 0, 0, 0}, {"1/m", "1/cm", "1/mm"}},
        {"inverse_area", "Inverse area", "1/m2", {-2, 0, 0, 0, 0}, {"1/m2", "1/cm2", "1/in2"}},
        // Cost per mass (the lifetime cost KPIs): money is a scale, not a
        // dimension, so the unit is 1/kg in the deck's currency.
        {"specific_cost", "Cost per mass", "1/kg", {0, -1, 0, 0, 0}, {"1/kg"}},
        // Emissions per energy (the emission factors emissions.electricity,
        // heat and cooling, stored in kg/kWh).
        {"emission_factor", "Emissions per energy", "kg/J", {-2, 0, 2, 0, 0}, {"kg/J", "kg/kWh", "kg/MWh", "g/kWh"}},
        {"surface_concentration", "Surface concentration", "mol/m2", {-2, 0, 0, 0, 1}, {"mol/m2", "umol/m2"}},
        {"adsorption_rate", "Adsorption rate", "mol/(kg-s)", {0, -1, -1, 0, 1},
         {"mol/(kg-s)", "mmol/(g-s)", "mol/(kg-min)", "mol/(kg-h)"}},
      };
      return extra;
    }

    const ExtraCategory* FindExtraCategory(const std::string& key) {
      for (const auto& c : ExtraCategories())
        if (c.key == key) return &c;
      return nullptr;
    }

    bool Interchangeable(const std::string& a, const std::string& b) {
      auto dimensionless = [](const std::string& c) { return c == "dimensionless" || c == "mole_fraction"; };
      auto mass_per_volume = [](const std::string& c) { return c == "density" || c == "mass_concentration"; };
      return a == b || (dimensionless(a) && dimensionless(b)) || (mass_per_volume(a) && mass_per_volume(b));
    }

  }  // namespace

  std::string UnitDisplay(const std::string& text) {
    static const char* const kSuperscript[] = {"\xE2\x81\xB0", "\xC2\xB9", "\xC2\xB2", "\xC2\xB3", "\xE2\x81\xB4",
                                               "\xE2\x81\xB5", "\xE2\x81\xB6", "\xE2\x81\xB7", "\xE2\x81\xB8",
                                               "\xE2\x81\xB9"};
    static const std::string kMinusSup = "\xE2\x81\xBB", kDot = "\xC2\xB7", kMicro = "\xC2\xB5", kDeg = "\xC2\xB0";
    if (text.empty() || text == "-") return text;
    auto letter = [](char ch) { return std::isalpha(static_cast<unsigned char>(ch)) != 0; };
    auto digit = [](char ch) { return std::isdigit(static_cast<unsigned char>(ch)) != 0; };
    // The parser reads everything after a '/' up to the next '/' as the
    // denominator (W/m2-K = W/(m2 K)); a denominator that is a product gets
    // its parentheses, so the display reads the same way.
    std::string t;
    {
      std::size_t start = 0;
      for (bool first = true;; first = false) {
        const std::size_t slash = text.find('/', start);
        std::string segment = text.substr(start, slash == std::string::npos ? std::string::npos : slash - start);
        bool product = false;
        for (std::size_t j = 1; j + 1 < segment.size() && segment.front() != '('; ++j) {
          const char ch = segment[j];
          if ((ch == '-' || ch == '.' || ch == '*' || ch == ' ') && segment[j - 1] != '^' && segment[j - 1] != '*' &&
              segment[j + 1] != '*' && (letter(segment[j + 1]) || segment[j + 1] == '('))
            product = true;
        }
        t += first ? segment : "/" + (product ? "(" + segment + ")" : segment);
        if (slash == std::string::npos) break;
        start = slash + 1;
      }
    }
    std::string out;
    // Whether the last thing written ends an operand (a symbol, an exponent,
    // a closing parenthesis), so a following separator is a product.
    bool after_operand = false;
    for (std::size_t i = 0; i < t.size();) {
      const char ch = t[i];
      // degC / degF -> the degree sign.
      if (t.compare(i, 3, "deg") == 0 && i + 3 < t.size() && (t[i + 3] == 'C' || t[i + 3] == 'F') &&
          (i + 4 == t.size() || !letter(t[i + 4])) && (i == 0 || !letter(t[i - 1]))) {
        out += kDeg;
        out += t[i + 3];
        i += 4;
        after_operand = true;
        continue;
      }
      // The micro prefix u (um, ug, uL, umol, us) at the start of a symbol.
      if (ch == 'u' && (i == 0 || !letter(t[i - 1])) && i + 1 < t.size() && letter(t[i + 1])) {
        out += kMicro;
        ++i;
        continue;
      }
      // An exponent: ^n, ^-n, **n, or digits right after a symbol.
      std::size_t j = i;
      bool exponent = false;
      if (ch == '^') { j = i + 1; exponent = true; }
      else if (t.compare(i, 2, "**") == 0) { j = i + 2; exponent = true; }
      else if (digit(ch) && after_operand && i > 0 && letter(t[i - 1])) exponent = true;
      if (exponent) {
        std::string sup;
        if (j < t.size() && t[j] == '-') { sup += kMinusSup; ++j; }
        std::size_t k = j;
        while (k < t.size() && digit(t[k])) sup += kSuperscript[t[k++] - '0'];
        if (k > j) {
          out += sup;
          i = k;
          after_operand = true;
          continue;
        }
      }
      // A product separator between two operands.
      if ((ch == '-' || ch == '.' || ch == '*' || ch == ' ') && after_operand && i + 1 < t.size() &&
          (letter(t[i + 1]) || t[i + 1] == '(')) {
        out += kDot;
        ++i;
        after_operand = false;
        continue;
      }
      out += ch;
      after_operand = letter(ch) || ch == ')' || ch == '%';
      ++i;
    }
    return out;
  }

  std::vector<std::string> UnitCategoryKeys() {
    std::vector<std::string> keys;
    for (const auto& [name, category] : Categories()) keys.push_back(name);
    for (const auto& e : ExtraCategories()) keys.push_back(e.key);
    keys.emplace_back();
    return keys;
  }

  UnitCheck CheckUnit(const std::string& text, const std::string& expected_category) {
    UnitCheck out;
    UnitInfo info;
    std::string why;
    if (!ParseUnitExpression(text, info, &why)) {
      out.message = "unknown unit '" + text + "': " + why;
      return out;
    }
    out.factor = info.factor;
    out.offset = info.offset;
    out.dimension = DimensionName(info.dimension);
    const UnitCategory category = UnitCategoryOf(text, info.dimension);
    out.category = build::VariableCategoryKind(category);
    if (category == UnitCategory::Custom)
      for (const auto& c : ExtraCategories())
        if (c.dimension == info.dimension) {
          out.category = c.key;
          break;
        }
    const ExtraCategory* extra = FindExtraCategory(expected_category);
    const bool matches = extra ? extra->dimension == info.dimension : Interchangeable(out.category, expected_category);
    if (!expected_category.empty() && expected_category != "custom" && !matches) {
      out.message = "'" + text + "' is a unit of " + out.dimension + " (" + out.category + "), not " + expected_category;
      return out;
    }
    out.ok = true;
    return out;
  }

  std::string UnitManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    Value root(rapidjson::kObjectType);

    auto unit_entry = [&](const std::string& symbol) {
      const UnitCheck c = CheckUnit(symbol);
      Value u(rapidjson::kObjectType);
      Set(u, "symbol", symbol, a);
      Set(u, "display", UnitDisplay(symbol), a);
      Set(u, "category", c.category, a);
      Set(u, "dimension", c.dimension, a);
      Set(u, "factor", Num(c.factor), a);
      Set(u, "offset", Num(c.offset), a);
      return u;
    };

    Value categories(rapidjson::kArrayType);
    for (const auto& [name, category] : Categories()) {
      Value c(rapidjson::kObjectType);
      Set(c, "key", name, a);
      Set(c, "name", UnitCategoryName(category), a);
      const std::string si = category == UnitCategory::Custom ? "" : UnitCategorySymbol(category);
      Set(c, "si_unit", si, a);
      Set(c, "si_display", UnitDisplay(si), a);
      Set(c, "variable_category", true, a);
      Value units(rapidjson::kArrayType);
      if (auto it = SuggestedUnits().find(name); it != SuggestedUnits().end())
        for (const auto& symbol : it->second) units.PushBack(unit_entry(symbol), a);
      Set(c, "units", std::move(units), a);
      categories.PushBack(c, a);
    }
    // The categories of parameter and KPI units that are not user-variable
    // categories (variable_category false).
    for (const auto& e : ExtraCategories()) {
      Value c(rapidjson::kObjectType);
      Set(c, "key", e.key, a);
      Set(c, "name", e.name, a);
      Set(c, "si_unit", e.si_unit, a);
      Set(c, "si_display", UnitDisplay(e.si_unit), a);
      Set(c, "variable_category", false, a);
      Value units(rapidjson::kArrayType);
      for (const auto& symbol : e.units) units.PushBack(unit_entry(symbol), a);
      Set(c, "units", std::move(units), a);
      categories.PushBack(c, a);
    }
    Set(root, "categories", std::move(categories), a);

    Value overrides(rapidjson::kArrayType);
    for (const auto& symbol : UnitOverrideSymbols()) overrides.PushBack(unit_entry(symbol), a);
    Set(root, "overrides", std::move(overrides), a);

    Set(root, "syntax",
        StrList({
            "Any unit symbol of the LLNL units library with an SI prefix (kPa, mbar, um, min, h, atm, psi, degC, "
            "kWh), read strictly: a misspelt symbol is an error.",
            "Only units of length, mass, time, temperature and amount of substance (and their products).",
            "C, F and A are degC, degF and the angstrom; ccm, SCCM, SCFM and Nm3 are gas-flow units at 0 degC and "
            "1 atm.",
            "Exponents: m2, m^2, m**2, m\xC2\xB2, s^-1.",
            "Multiplication: '*', '.', '\xC2\xB7', '-' or a space. Division: everything after a '/' up to the next "
            "'/' is in the denominator (W/m2-K = W/(m2 K)); parentheses group.",
            "'-', '1' and '' are dimensionless; '%' is 0.01 and 'ppm' 1e-6.",
            "A temperature unit with an offset (degC, degF) is absolute only on its own; inside a compound unit it "
            "is a temperature difference.",
            "In a value, a unit follows the number ('2 min') or ends an expression in brackets ('2*t_feed [min]').",
        }, a), a);
    return Write(root, options.pretty);
  }

  // ---- warnings ------------------------------------------------------------------

  const std::vector<WarningDefinition>& WarningDefinitions() {
    static const std::vector<WarningDefinition> warnings = [] {
      const WarningSettings defaults{};
      std::vector<WarningDefinition> w = {
        // Run start (deck_warnings.h), switchable.
        {"pressure_step_change", "Pressure step change at a step start", "start",
         "settings.warn_pressure_step_change", defaults.pressure_step_change,
         "step \"{step}\" ({end}) starts with a step change in boundary pressure: its constant {pressure} against "
         "{expected}. The solver has to resolve an instantaneous pressure change there; a linear or exponential ramp "
         "to {pressure} avoids it."},
        {"wall_thickness", "Wall thinner than its pressure design", "start", "settings.warn_wall_thickness",
         defaults.wall_thickness,
         "the wall is {thickness} mm thick, thinner than the {required} mm {code} requires for its design. Use "
         "Calculate in the wall design, or a thicker wall."},
        // Run start, always reported.
        {"mixing_rule", "IAST with a competitive isotherm", "start", "", true,
         "adsorbent '{adsorbent}' uses the IAST mixing rule with the competitive isotherm '{isotherm}' for "
         "{components}. IAST takes every isotherm in its pure-component limit, so that kind's own competition term "
         "is not applied."},
        {"css_method_deprecated", "Deprecated CSS method", "start", "", true,
         "the CSS method {method} is deprecated: it can stop long before the cyclic steady state. Use "
         "End-of-cycle state (css.method end_of_cycle_state)."},
        {"layer_composition", "Solid at mass fraction 0", "start", "", true,
         "adsorbent {adsorbent} has mass fraction 0 in layer {layer}, so it takes no part in the run."},
        {"film_correlation", "Single-sphere film correlation in a bed", "start", "", true,
         "layer '{layer}' uses the Ranz-Marshall film correlation, which is for a single sphere, not a packed bed: "
         "in a bed it under-predicts the particle heat and mass transfer coefficients at moderate Reynolds number."},
        {"structured_layer", "Structured layer heat transfer", "start", "", true,
         "the bed has a structured layer and uses local thermal equilibrium (LTE); LTNE is recommended. Or: layer "
         "'{layer}': the bed-to-wall heat transfer coefficient is 0, so the column wall exchanges no heat with it."},
        {"reaction", "Reaction not applied as written", "start", "", true,
         "solid '{solid}' has reactions but no layer uses it; or reaction '{reaction}' has a nonzero heat of "
         "reaction in an isothermal run; or its element balance cannot be checked."},
        // End of a run, over the last logged cycle (operating_limits.h), switchable.
        {"design_pressure", "Pressure above the design pressure", "end", "settings.warn_design_pressure",
         defaults.design_pressure,
         "the pressure reaches {value} in step {step}, above the wall's design pressure of {limit}."},
        {"vacuum", "Vacuum without vacuum service", "end", "settings.warn_vacuum", defaults.vacuum,
         "the pressure falls to {value} in step {step}, below atmospheric, but the wall is not designed for vacuum "
         "service (external pressure)."},
        {"design_temperature", "Wall above its design temperature", "end", "settings.warn_design_temperature",
         defaults.design_temperature,
         "the wall temperature reaches {value} in step {step}, above the wall's design temperature of {limit}."},
        {"fluidisation", "Approach to fluidisation above 1", "end", "settings.warn_fluidisation",
         defaults.fluidisation,
         "the approach to fluidisation reaches {value} in step {step}: the upward pressure drop exceeds the weight "
         "of the bed, which would lift unless it is held down."},
        {"channel_reynolds", "Channel flow no longer laminar", "end", "settings.warn_channel_reynolds",
         defaults.channel_reynolds,
         "the channel Reynolds number of a structured layer reaches {value} in step {step}, above {limit}: the "
         "flow is no longer laminar."},
        {"outlet_backflow", "Backflow into the bed through an outlet", "end", "settings.warn_outlet_backflow",
         defaults.outlet_backflow,
         "gas flows back into the bed through the outlet {endpoint} in step {step} of cycle {cycle}: {moles} mol "
         "in, {value} of the cycle feed (more than {limit}). It carries the bed-end gas, not the stream's, and is "
         "not counted as feed. Turn on the valve's check valve (endpoint[ID].valve.check_valve) to stop it."},
        {"connection_pressure", "Connection against the pressure", "end", "settings.warn_connection_pressure",
         defaults.connection_pressure,
         "in step {step} of cycle {cycle}, gas flows through the connection of {endpoint} from the lower to the "
         "higher pressure ({value} of the cycle feed, more than {limit}). A connected endpoint replays its "
         "partner's run and does not stop this on its own."},
        {"pump_stall", "Pump stream stalled", "end", "settings.warn_pump_stall", defaults.pump_stall,
         "the pump stream {endpoint} in step {step} of cycle {cycle} moves no gas for {value} of the step (more "
         "than {limit}): its power at the bed-end pressure is zero or negative."},
        // Run health, checked after every cycle, reported at the end (run_health.h), switchable.
        {"mole_fraction_sum", "Mole fractions do not sum to 1", "end", "settings.warn_mole_fraction_sum",
         defaults.mole_fraction_sum,
         "the gas mole fractions sum to 1 +/- {value} in step {step} of cycle {cycle} (more than {limit}): the "
         "composition is not conserved.",
         "MOLE_FRACTION_SUM"},
        {"mass_balance_stuck", "Cycle mole balance stays open", "end", "settings.warn_mass_balance_stuck",
         defaults.mass_balance_stuck,
         "the cycle mole balance of {component} stays at {value} in cycle {cycle} (above {limit}, no longer "
         "falling) while the end-of-cycle state has settled: moles are gained or lost.",
         "MASS_BALANCE_STUCK"},
        {"step_retries", "Many rejected integrator steps", "end", "settings.warn_step_retries",
         defaults.step_retries,
         "the integrator rejected {value} attempts per accepted step in cycle {cycle} (more than {limit}).",
         "STEP_RETRIES"},
        {"reaction_stiff", "Step collapse at a reacting cell", "end", "settings.warn_reaction_stiff",
         defaults.reaction_stiff,
         "the integrator's step collapsed at a reacting cell in step {step} of cycle {cycle}: {value} steps shorter "
         "than 1e-4 s (at least {limit}), with near-zero {component}. Start the bed nearer the reaction's state "
         "(docs/reactions.md, \"Start-up of fast reactions\").",
         "REACTION_STIFF"},
        {"supersaturation", "Gas above its saturation pressure", "end", "settings.warn_supersaturation",
         defaults.supersaturation,
         "{component} is supersaturated in step {step} of cycle {cycle}: its partial pressure reaches {value} times "
         "its saturation pressure (more than {limit}), in the gas or at the wall temperature. Condensation is not "
         "modelled. The same switch warns at the start of a run about supersaturated inlets and initial gas.",
         "SUPERSATURATION"},
        {"liquid_holdup", "Liquid hold-up past the model's range", "end", "settings.warn_liquid_holdup",
         defaults.liquid_holdup,
         "the liquid {component} hold-up on the solid reaches {value} (more than {limit}) in step {step} of cycle "
         "{cycle}: either L / L_max, or the liquid volume fraction of the bed's void. The hold-up does not drain, "
         "take gas volume or block adsorption.",
         "LIQUID_HOLDUP"},
        {"energy_balance", "Cycle energy balance stays open", "end", "settings.warn_energy_balance",
         defaults.energy_balance,
         "the cycle energy balance of the column stays at {value} in cycle {cycle} (above {limit}, no longer "
         "falling) while the end-of-cycle state has settled: energy is gained or lost. A coarse grid opens it "
         "(the energy balances are in temperature form); one that does not fall with more cells is a model error.",
         "ENERGY_BALANCE"},
        {"end_pressure_not_reached", "Step did not reach its end pressure", "end",
         "settings.warn_end_pressure_not_reached", defaults.end_pressure_not_reached,
         "step {step} ran to its maximum time in cycle {cycle} without its watched pressure reaching the end "
         "pressure {limit} Pa (it ended at {value} Pa): its length, the cycle time and the KPIs follow from the "
         "cap, not from the end pressure.",
         "END_PRESSURE_NOT_REACHED"},
      };
      return w;
    }();
    return warnings;
  }

  std::string ModelKindManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    Value out(rapidjson::kObjectType);
    auto parameters = [&](const KindDescriptor& k) {
      Value ps(rapidjson::kArrayType);
      for (const KindParameter& p : k.parameters) {
        Value pv(rapidjson::kObjectType);
        Set(pv, "name", p.name, a);
        Set(pv, "unit", p.unit, a);
        Set(pv, "default", Num(p.default_value), a);
        Set(pv, "lower", Num(p.lower), a);
        Set(pv, "upper", Num(p.upper), a);
        Set(pv, "tunable", p.tunable, a);
        Set(pv, "label", p.Label(), a);
        Set(pv, "symbol", KindParameterSymbol(k, p.name), a);
        ps.PushBack(pv, a);
      }
      return ps;
    };
    auto fragments = [&](const ResistanceDescriptor::Latex& l) {
      Value f(rapidjson::kObjectType);
      Set(f, "term", l.term, a);
      Set(f, "where", l.where, a);
      Set(f, "where_isothermal", l.where_isothermal, a);
      Set(f, "parent_term", l.parent_term, a);
      return f;
    };
    for (ModelFamily family : AllModelFamilies()) {
      Value kinds(rapidjson::kArrayType);
      for (const KindDescriptor& k : KindDescriptors(family)) {
        Value v(rapidjson::kObjectType);
        Set(v, "tag", k.tag, a);
        Set(v, "label", k.label, a);
        Set(v, "legacy", k.legacy, a);
        Set(v, "parameters", parameters(k), a);
        if (LayerClosureFamily(family)) Set(v, "layer_kinds", StrList(k.layer_kinds, a), a);
        // A structured layer does not use the momentum kind (laminar channel
        // flow); the deck checks accept any.
        else if (family == ModelFamily::Momentum) Set(v, "layer_kinds", StrList({"packed"}, a), a);
        if (!k.resistances.empty()) {
          Value rs(rapidjson::kArrayType);
          for (const ResistanceDescriptor& r : k.resistances) {
            Value rv(rapidjson::kObjectType);
            Set(rv, "tag", r.tag, a);
            Set(rv, "label", r.label, a);
            if (r.parent.empty()) SetNull(rv, "parent", a);
            else Set(rv, "parent", r.parent, a);
            Set(rv, "scaled_by_capacity", r.scaled_by_capacity, a);
            Set(rv, "needs_child", r.needs_child, a);
            Set(rv, "parameters", StrList(r.parameters, a), a);
            Value fr(rapidjson::kObjectType);
            Set(fr, "sphere", fragments(r.sphere), a);
            Set(fr, "slab", fragments(r.slab), a);
            Set(fr, "cylinder", fragments(r.cylinder), a);
            Set(rv, "fragments", std::move(fr), a);
            Set(rv, "source", r.source, a);
            rs.PushBack(rv, a);
          }
          Set(v, "resistances", std::move(rs), a);
          Value ms(rapidjson::kArrayType);
          for (const CapacityModeDescriptor& m : k.capacity_modes) {
            Value mv(rapidjson::kObjectType);
            Set(mv, "tag", m.tag, a);
            Set(mv, "label", m.label, a);
            Set(mv, "latex", m.latex, a);
            ms.PushBack(mv, a);
          }
          Set(v, "capacity_modes", std::move(ms), a);
          Value cs(rapidjson::kArrayType);
          for (const PoreFluxClosureDescriptor& c : k.pore_flux_closures) {
            Value cv(rapidjson::kObjectType);
            Set(cv, "tag", c.tag, a);
            Set(cv, "label", c.label, a);
            Set(cv, "latex", c.latex, a);
            Set(cv, "parameters", StrList(c.parameters, a), a);
            cs.PushBack(cv, a);
          }
          Set(v, "pore_flux_closures", std::move(cs), a);
          Value pr(rapidjson::kArrayType);
          for (const PresetDescriptor& p : k.presets) {
            Value pv(rapidjson::kObjectType);
            Set(pv, "tag", p.tag, a);
            Set(pv, "on", StrList(p.on, a), a);
            const auto m = static_cast<std::size_t>(p.capacity_mode);
            Set(pv, "capacity_mode", m < k.capacity_modes.size() ? k.capacity_modes[m].tag : std::string(), a);
            Value vals(rapidjson::kObjectType);
            for (const auto& [name, x] : p.values) Set(vals, name, Num(x), a);
            Set(pv, "values", std::move(vals), a);
            pr.PushBack(pv, a);
          }
          Set(v, "presets", std::move(pr), a);
        }
        kinds.PushBack(v, a);
      }
      Set(out, ModelFamilyName(family), std::move(kinds), a);
    }
    // The packed particle shapes (ParticleShape), in the families' form.
    Value shapes(rapidjson::kArrayType);
    for (std::size_t i = 0; i < ParticleShapeKinds().size(); ++i) {
      Value v(rapidjson::kObjectType);
      Set(v, "tag", ParticleShapeKinds()[i], a);
      Set(v, "label", std::string(ParticleShapeList[i]), a);
      Set(v, "legacy", false, a);
      Set(v, "parameters", Value(rapidjson::kArrayType), a);
      shapes.PushBack(v, a);
    }
    Set(out, "particle_shape", std::move(shapes), a);
    // The packed film correlations (FilmCorrelation, layer[L].film_correlation)
    // in the same form. A structured layer uses its channel film coefficients
    // instead.
    Value films(rapidjson::kArrayType);
    for (std::size_t i = 0; i < FilmCorrelationKinds().size(); ++i) {
      Value v(rapidjson::kObjectType);
      Set(v, "tag", FilmCorrelationKinds()[i], a);
      Set(v, "label", FilmCorrelationLabels()[i], a);
      Set(v, "legacy", false, a);
      Set(v, "parameters", Value(rapidjson::kArrayType), a);
      Set(v, "layer_kinds", StrList({"packed"}, a), a);
      films.PushBack(v, a);
    }
    Set(out, "film_correlation", std::move(films), a);
    // The isotherm kinds (IsothermKindDescriptors, in enum order), with the
    // flags a front end needs to offer them: competitive (a mixture form),
    // water_coupled, fittable (the isotherm fitter offers it), iast (a pure
    // isotherm IAST can mix) and paired (its competitive / pure pair).
    Value isotherms(rapidjson::kArrayType);
    for (const IsothermKindDescriptor& k : IsothermKindDescriptors()) {
      Value v(rapidjson::kObjectType);
      Set(v, "tag", k.tag, a);
      Set(v, "label", k.label, a);
      Set(v, "legacy", k.legacy, a);
      Set(v, "parameters", parameters(k), a);
      Set(v, "competitive", k.competitive, a);
      Set(v, "water_coupled", k.water_coupled, a);
      Set(v, "fittable", k.fittable, a);
      Set(v, "iast", k.iast != IastFamily::None, a);
      if (k.has_pair) Set(v, "paired", std::string(IsothermKindString(k.pair)), a);
      else SetNull(v, "paired", a);
      isotherms.PushBack(v, a);
    }
    Set(out, "isotherm", std::move(isotherms), a);
    return Write(out, options.pretty);
  }

  // ---- choice labels ---------------------------------------------------------------

  const std::vector<std::string>& FilmCorrelationLabels() {
    static const std::vector<std::string> labels = [] {
      const std::map<std::string, std::string> by_tag = {{"wakao_funazkri", "Wakao-Funazkri"},
                                                         {"gunn", "Gunn"},
                                                         {"ranz_marshall", "Ranz-Marshall"},
                                                         {"wilson_geankoplis", "Wilson-Geankoplis"}};
      std::vector<std::string> out;
      for (const auto& tag : FilmCorrelationKinds()) {
        const auto it = by_tag.find(tag);
        out.push_back(it != by_tag.end() ? it->second : tag);
      }
      return out;
    }();
    return labels;
  }

  std::string ChoiceLabel(const std::string& path, const std::string& choice) {
    // The path's last key, without indices: "layer[3].momentum_model" ->
    // "momentum_model", "adsorbent[1].kinetics[CO2].capacity_factor_mode" ->
    // "capacity_factor_mode".
    std::string key = path.substr(path.rfind('.') == std::string::npos ? 0 : path.rfind('.') + 1);
    key = key.substr(0, key.find('['));
    auto from = [&](const std::vector<std::string>& tags, auto label_of) -> std::string {
      for (std::size_t i = 0; i < tags.size(); ++i)
        if (tags[i] == choice) return label_of(i);
      return {};
    };
    std::string label;
    if (key == "momentum_model") {
      const auto& kinds = KindDescriptors(ModelFamily::Momentum);
      for (const auto& k : kinds)
        if (k.tag == choice) label = k.label;
    } else if (key == "film_correlation") {
      label = from(FilmCorrelationKinds(), [](std::size_t i) { return FilmCorrelationLabels()[i]; });
    } else if (key == "particle_shape") {
      label = from(ParticleShapeKinds(), [](std::size_t i) { return std::string(ParticleShapeList[i]); });
    } else if (key == "capacity_factor_mode" || key == "slow_capacity_factor_mode") {
      if (const KindDescriptor* k = FindKind(ModelFamily::RateCoefficient, "series_resistance"))
        for (const auto& m : k->capacity_modes)
          if (m.tag == choice) label = m.label;
    } else if (key == "pore_flux_closure" || key == "slow_pore_flux_closure") {
      if (const KindDescriptor* k = FindKind(ModelFamily::RateCoefficient, "series_resistance"))
        for (const auto& c : k->pore_flux_closures)
          if (c.tag == choice) label = c.label;
    } else {
      // Choices whose name does not read as a label.
      static const std::map<std::string, std::map<std::string, std::string>> fixed = {
        {"advection_scheme",
         {{"upwind", "Upwind (first order)"}, {"weno", "WENO (third order)"}, {"van_leer", "Van Leer (limited)"},
          {"weno_scaled", "WENO, scaled epsilon"}}},
        {"valve_bed_pressure", {{"face", "Bed-end face"}, {"end_cell", "End cell"}}},
        {"acceleration_method", {{"newton_krylov", "Newton-Krylov"}, {"newton", "Newton (whole Jacobian)"}}},
        {"method",
         {{"none", "None"}, {"end_of_cycle_state", "End-of-cycle state"},
          {"molar_profile", "Molar profile (deprecated)"},
          {"mass_balance_total", "Mass balance (total, deprecated)"},
          {"mass_balance_component", "Mass balance (per-component, deprecated)"}}},
        {"step_time_mode", {{"fraction", "Fraction of the cycle"}}},
        {"mixing_rule", {{"iast", "IAST"}}},
        {"heat_of_adsorption_mode", {{"isotherm", "From the isotherm"}}},
        {"design_code", {{"asme_viii_1", "ASME VIII Div. 1"}, {"asme_b31_3", "ASME B31.3"}}},
        {"thermal_equilibrium_mode",
         {{"lte", "Local thermal equilibrium (LTE)"}, {"ltne", "Local thermal non-equilibrium (LTNE)"}}},
        {"heat_of_adsorption_convention", {{"isosteric_rt", "Isosteric, -dU (+RT)"}}},
        {"gas_heat_capacity_mode", {{"ideal_gas", "Ideal gas Cp(T)"}}},
        {"equation_of_state",
         {{"peng_robinson", "Peng-Robinson"}, {"soave_redlich_kwong", "Soave-Redlich-Kwong"}}},
        {"law", {{"liquid_isa", "Liquid (ISA)"}}},
        {"energy_balance_mode", {{"non_isothermal", "Non-isothermal"}}},
      };
      if (auto f = fixed.find(key); f != fixed.end())
        if (auto c = f->second.find(choice); c != f->second.end()) label = c->second;
    }
    if (!label.empty()) return label;
    // The name itself: underscores as spaces, a capital first letter
    // ("non_isothermal" -> "Non isothermal"; a component name stays as it is).
    label = choice;
    std::replace(label.begin(), label.end(), '_', ' ');
    if (!label.empty()) label[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(label[0])));
    return label;
  }

  std::string WarningManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    Value list(rapidjson::kArrayType);
    for (const auto& w : WarningDefinitions()) {
      Value v(rapidjson::kObjectType);
      Set(v, "key", w.key, a);
      Set(v, "label", w.label, a);
      Set(v, "phase", w.phase, a);
      if (w.setting.empty()) SetNull(v, "setting", a);
      else Set(v, "setting", w.setting, a);
      Set(v, "default_on", w.default_on, a);
      Set(v, "message", w.message, a);
      if (w.code.empty()) SetNull(v, "code", a);
      else Set(v, "code", w.code, a);
      list.PushBack(v, a);
    }
    return Write(list, options.pretty);
  }

  // ---- example decks -------------------------------------------------------------

  namespace {

    std::string ReadFile(const std::filesystem::path& path) {
      std::ifstream in(path, std::ios::binary);
      if (!in) throw std::runtime_error("cannot read " + path.string());
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }

    std::string MemberString(const Value& o, const char* key) {
      if (!o.IsObject()) return {};
      auto it = o.FindMember(key);
      return it != o.MemberEnd() && it->value.IsString() ? std::string(it->value.GetString()) : std::string{};
    }

  }  // namespace

  std::string ExampleDeckManifest(const std::string& manifest_path, const std::string& decks_dir,
                                  const ManifestOptions& options) {
    namespace fs = std::filesystem;
    Document manifest;
    const std::string text = ReadFile(manifest_path);
    manifest.Parse(text.c_str());
    if (manifest.HasParseError() || !manifest.IsObject() || !manifest.HasMember("decks") ||
        !manifest["decks"].IsArray())
      throw std::runtime_error("example deck manifest " + manifest_path + ": expected an object with a \"decks\" array");

    std::set<std::string> on_disk;
    for (const auto& entry : fs::directory_iterator(decks_dir))
      if (entry.is_regular_file() && entry.path().extension() == ".json") on_disk.insert(entry.path().filename().string());

    Document out;
    auto& a = out.GetAllocator();
    Value list(rapidjson::kArrayType);
    std::set<std::string> listed;
    struct Variant { std::string file, main, application; };
    std::vector<Variant> variants;
    std::map<std::string, std::string> application_of_main;  // the decks a front end lists
    for (const auto& d : manifest["decks"].GetArray()) {
      const std::string file = MemberString(d, "file");
      if (file.empty()) throw std::runtime_error("example deck manifest: an entry has no \"file\"");
      if (!listed.insert(file).second) throw std::runtime_error("example deck manifest: " + file + " is listed twice");
      if (!on_disk.count(file)) throw std::runtime_error("example deck manifest: " + file + " is not in " + decks_dir);
      const std::string family = MemberString(d, "family");
      if (family.empty()) throw std::runtime_error("example deck manifest: " + file + " has no \"family\"");
      const std::string application = MemberString(d, "application");
      if (application.empty()) throw std::runtime_error("example deck manifest: " + file + " has no \"application\"");

      // Title and description from the deck itself.
      Document deck;
      const std::string deck_text = ReadFile(fs::path(decks_dir) / file);
      deck.Parse(deck_text.c_str());
      std::string title, description;
      if (!deck.HasParseError() && deck.IsObject()) {
        for (const char* root : {"value0", "simulation"}) {
          auto r = deck.FindMember(root);
          if (r == deck.MemberEnd() || !r->value.IsObject()) continue;
          auto info = r->value.FindMember("System_Information");
          if (info == r->value.MemberEnd()) continue;
          title = MemberString(info->value, "Title");
          description = MemberString(info->value, "Description");
        }
        // Deck file format version 2.
        if (auto info = deck.FindMember("info"); info != deck.MemberEnd() && info->value.IsObject()) {
          title = MemberString(info->value, "title");
          description = MemberString(info->value, "description");
        }
      }

      Value v(rapidjson::kObjectType);
      Set(v, "file", file, a);
      Set(v, "name", fs::path(file).stem().string(), a);
      Set(v, "title", title.empty() ? fs::path(file).stem().string() : title, a);
      Set(v, "family", family, a);
      const std::string family_key = MemberString(d, "family_key");
      Set(v, "family_key", family_key.empty() ? family : family_key, a);
      Set(v, "application", application, a);
      const auto hidden = d.FindMember("hidden");
      Set(v, "hidden", hidden != d.MemberEnd() && hidden->value.IsBool() && hidden->value.GetBool(), a);
      const std::string variant_of = MemberString(d, "variant_of");
      Set(v, "variant_of", variant_of, a);
      if (!variant_of.empty()) variants.push_back({file, variant_of + ".json", application});
      else if (!v["hidden"].GetBool()) application_of_main[file] = application;
      Set(v, "summary", MemberString(d, "summary"), a);
      Set(v, "description", description, a);
      list.PushBack(v, a);
    }
    for (const auto& file : on_disk)
      if (!listed.count(file))
        throw std::runtime_error("example deck manifest: " + file + " in " + decks_dir + " is not listed in " +
                                 manifest_path);
    // A front end lists the main deck in place of its variants, so it must be a
    // listed deck of the same group.
    for (const auto& [file, main, application] : variants) {
      const auto it = application_of_main.find(main);
      if (it == application_of_main.end())
        throw std::runtime_error("example deck manifest: " + file + " is a variant of " + main +
                                 ", which is not a listed deck (missing, hidden or a variant itself)");
      if (it->second != application)
        throw std::runtime_error("example deck manifest: " + file + " has the application \"" + application +
                                 "\", but " + main + " has \"" + it->second + "\"");
    }
    return Write(list, options.pretty);
  }

  // ---- components ----------------------------------------------------------------

  ComponentInfo DescribeComponent(const std::string& name) {
    ComponentInfo info;
    info.name = name;
    if (const ComponentProperties* p = FindComponentProperties(name)) {
      info.formula = std::string(p->formula);
      info.cas = std::string(p->cas);
      std::stringstream ss{std::string(p->aliases)};
      for (std::string item; std::getline(ss, item, ',');) {
        item.erase(0, item.find_first_not_of(' '));
        item.erase(item.find_last_not_of(' ') + 1);
        if (!item.empty() && item != name) info.aliases.push_back(item);
      }
      info.molar_mass = p->molar_mass;
    }
    if (const NasaPolynomial* p = Fluid::IdealGasCoeffs(name)) {
      info.ideal_gas_heat_capacity = true;
      info.cp_species = std::string(p->species);
      info.cp_source = std::string(p->source);
    }
    return info;
  }

  ComponentInfo DescribeComponent(const std::string& name, const Fluid& fluid) {
    ComponentInfo info = DescribeComponent(name);
    if (const UserComponent* u = fluid.FindUserComponent(name)) {
      info.formula = u->formula;
      info.molar_mass = fluid.ComponentMolarMass(name);
      info.user_defined = true;
    }
    return info;
  }

  std::string ComponentManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    Value list(rapidjson::kArrayType);
    for (const auto& name : Components::componentNames) {
      const ComponentInfo c = DescribeComponent(name);
      Value v(rapidjson::kObjectType);
      Set(v, "name", c.name, a);
      Set(v, "formula", c.formula, a);
      Set(v, "molar_mass", Num(c.molar_mass > 0 ? c.molar_mass : std::numeric_limits<double>::quiet_NaN()), a);
      Set(v, "cas", c.cas, a);
      Set(v, "properties_source", kComponentPropertiesSource, a);
      Set(v, "coolprop_name", c.name, a);
      Set(v, "aliases", StrList(c.aliases, a), a);
      Set(v, "ideal_gas_heat_capacity", c.ideal_gas_heat_capacity, a);
      Set(v, "heat_capacity_held", false, a);  // always false; kept for one release
      Set(v, "cp_species", c.cp_species, a);
      Set(v, "cp_source", c.cp_source, a);
      list.PushBack(v, a);
    }
    Value out(rapidjson::kObjectType);
    Set(out, "cp_reference", std::string(kIdealGasHeatCapacityReference), a);
    out.AddMember("components", list, a);
    return Write(out, options.pretty);
  }

  std::string SeriesManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    Value list(rapidjson::kArrayType);
    // BulkVariableNames() / ComponentVariableNames() follow the enum order of
    // VariableTypeList / ComponentVariableTypeList (static_asserts in
    // simulation.cpp), so entry i names enum value i.
    const auto bulk = BulkVariableNames();
    for (size_t i = 0; i < bulk.size(); ++i) {
      const auto t = static_cast<VariableType>(i);
      const std::string label = VariableTypeList[i];
      Value v(rapidjson::kObjectType);
      Set(v, "key", bulk[i], a);
      Set(v, "label", label, a);
      Set(v, "name", label, a);
      std::string unit = GetVariableUnits(t);
      if (unit.size() >= 2 && unit.front() == '[' && unit.back() == ']') unit = unit.substr(1, unit.size() - 2);
      Set(v, "unit", unit, a);
      Set(v, "kind", "bulk", a);
      Set(v, "porous_only", IsPorousOnlyVariable(t), a);
      Set(v, "per_adsorbent", false, a);
      Set(v, "adsorbent_name", "", a);
      list.PushBack(v, a);
    }
    const auto comp = ComponentVariableNames();
    for (size_t i = 0; i < comp.size(); ++i) {
      const auto t = static_cast<ComponentVariableType>(i);
      const std::string label = ComponentVariableTypeList[i];
      Value v(rapidjson::kObjectType);
      Set(v, "key", comp[i], a);
      Set(v, "label", label, a);
      Set(v, "name", "{component} " + label, a);
      std::string unit = GetComponentVariableUnits(t);
      if (unit.size() >= 2 && unit.front() == '[' && unit.back() == ']') unit = unit.substr(1, unit.size() - 2);
      Set(v, "unit", unit, a);
      Set(v, "kind", "component", a);
      Set(v, "porous_only", IsPorousOnlyComponentVariable(t), a);
      Set(v, "per_adsorbent", IsPerAdsorbentVariable(t), a);
      Set(v, "adsorbent_name",
          IsPerAdsorbentVariable(t) ? PerAdsorbentVariableName("{component}", t, "{adsorbent}") : std::string(), a);
      list.PushBack(v, a);
    }
    // The rate of each reaction on each solid (logged only for a deck with
    // reactions; EquationLog::GetReactionRate).
    Value reactions(rapidjson::kArrayType);
    {
      Value v(rapidjson::kObjectType);
      Set(v, "key", "reaction_rate", a);
      Set(v, "label", "Rate", a);
      Set(v, "name", ReactionRateVariableName("{reaction}", "{adsorbent}"), a);
      std::string unit = kReactionRateUnits;
      unit = unit.substr(1, unit.size() - 2);
      Set(v, "unit", unit, a);
      Set(v, "kind", "reaction", a);
      Set(v, "argument", "reaction", a);  // Series / Profile take reaction= (and adsorbent= to pick the solid)
      Set(v, "porous_only", true, a);
      Set(v, "description",
          "effectiveness factor times the intrinsic rate of one reaction, per kg of the solid that carries it, "
          "in moles of reaction extent; 0 in the cells without that solid",
          a);
      reactions.PushBack(v, a);
    }
    Value out(rapidjson::kObjectType);
    out.AddMember("variables", list, a);
    out.AddMember("reaction_variables", reactions, a);
    // The rate of each degradation target of each degraded solid (evaluated
    // at the logged rows; Simulation::Series / Profile with the target as the
    // component).
    Value degradation(rapidjson::kArrayType);
    {
      Value v(rapidjson::kObjectType);
      Set(v, "key", "degradation_rate", a);
      Set(v, "label", "Degradation Rate", a);
      Set(v, "name", "{target} Degradation Rate ({adsorbent})", a);
      Set(v, "unit", "1/s", a);
      Set(v, "kind", "degradation", a);
      Set(v, "argument", "target", a);  // the component argument: "*" or a component
      Set(v, "porous_only", true, a);
      Set(v, "description",
          "rate at which the activity of one degradation target falls, sum over its mechanisms of r(T, p, q) a^n "
          "at the activity the run held; 0 in the cells without that solid",
          a);
      degradation.PushBack(v, a);
    }
    out.AddMember("degradation_variables", degradation, a);
    Set(out, "reactions_logged_when", "some solid of some layer has a reaction (reaction_heat, reaction_source and "
        "the reaction_variables)", a);
    Set(out, "degradation_logged_when", "some solid of the bed has degradation mechanisms (the "
        "degradation_variables, evaluated at the logged rows)", a);
    Set(out, "per_adsorbent_logged_when",
        "some layer of the bed holds more than one solid; otherwise each cell's series is that of its one "
        "solid and the per-adsorbent series are read off it",
        a);
    return Write(out, options.pretty);
  }

  // ---- optimisation problems -------------------------------------------------------

  namespace {

    // A field's default: none (null), a text, a number or a flag.
    struct FieldDefault {
      enum class Kind { None, Text, Number, Flag } kind = Kind::None;
      std::string text;
      double number = 0.0;
      bool flag = false;
      Value ToValue(Allocator& a) const {
        switch (kind) {
          case Kind::Text: return Str(text, a);
          case Kind::Number: return Value(number);
          case Kind::Flag: return Value(flag);
          case Kind::None: break;
        }
        return Value();
      }
    };
    FieldDefault NoDefault() { return {}; }
    FieldDefault Def(const char* t) { return {FieldDefault::Kind::Text, t, 0.0, false}; }
    FieldDefault Def(double n) { return {FieldDefault::Kind::Number, "", n, false}; }
    FieldDefault FlagDefault(bool b) { return {FieldDefault::Kind::Flag, "", 0.0, b}; }

    struct ProblemField {
      const char* key;
      const char* type;
      bool required;
      FieldDefault fallback;
      std::vector<std::string> choices;
      const char* unit;
      const char* description;
    };

    Value FieldList(const std::vector<ProblemField>& fields, Allocator& a) {
      Value list(rapidjson::kArrayType);
      for (const auto& f : fields) {
        Value v(rapidjson::kObjectType);
        Set(v, "key", f.key, a);
        Set(v, "type", f.type, a);
        Set(v, "required", f.required, a);
        Set(v, "default", f.fallback.ToValue(a), a);
        if (f.choices.empty()) SetNull(v, "choices", a);
        else Set(v, "choices", StrList(f.choices, a), a);
        Set(v, "unit", f.unit, a);
        Set(v, "description", f.description, a);
        list.PushBack(v, a);
      }
      return list;
    }

    Value Section(bool list, bool required, const char* description, std::vector<ProblemField> fields, Allocator& a) {
      Value s(rapidjson::kObjectType);
      Set(s, "list", list, a);
      Set(s, "required", required, a);
      Set(s, "description", description, a);
      Set(s, "fields", FieldList(fields, a), a);
      return s;
    }

    FieldDefault Int(long long n) { return Def(static_cast<double>(n)); }

  }  // namespace

  std::string OptimisationProblemManifest(const ManifestOptions& options) {
    Document doc;
    auto& a = doc.GetAllocator();
    const SimulationOptimizerSettings d;
    Value out(rapidjson::kObjectType);
    Value sections(rapidjson::kObjectType);

    Set(sections, "variables",
        Section(true, true, "The decision variables: registry paths (or call-level names) with their bounds.",
                {{"path", "string", true, NoDefault(), {}, "",
                  "A tunable registry path (step[Feed].time, variable[t_feed]) or a call-level name that the "
                  "assignments use."},
                 {"lower", "number", true, NoDefault(), {}, "SI unit of the parameter", "The lower bound."},
                 {"upper", "number", true, NoDefault(), {}, "SI unit of the parameter", "The upper bound (> lower)."},
                 {"scale", "string", false, Def("linear"), {"linear", "log"}, "",
                  "log searches the logarithm of the value (bounds > 0)."}},
                a),
        a);
    Set(sections, "objectives",
        Section(true, true,
                "The objective terms. One scalar cost (+weight x value to minimise, -weight x value to "
                "maximise), or one objective each for the pareto method (the weight is not used).",
                {{"component", "string", true, NoDefault(), {}, "",
                  "A component the deck's KPI configuration tracks (CoolProp name), or step[<ID or name>] for a "
                  "step metric."},
                 {"metric", "string", true, NoDefault(), {}, "",
                  "A key of `metrics` (a lifetime one also as life:<key>)."},
                 {"direction", "string", false, Def("max"), {"max", "min"}, "", "Maximise or minimise."},
                 {"weight", "number", false, Def(1.0), {}, "", "The term's weight in the scalar cost."}},
                a),
        a);
    Set(sections, "constraints",
        Section(true, false,
                "Soft constraints on metrics: penalty x violation is added to the cost (the violation in the "
                "metric's unit); for the pareto method, a feasibility rule (the violation relative to the target).",
                {{"component", "string", true, NoDefault(), {}, "", "As for an objective."},
                 {"metric", "string", true, NoDefault(), {}, "", "A key of `metrics`."},
                 {"sense", "string", true, NoDefault(), {">=", "<="}, "", "Keep the metric at or above / at or below the target."},
                 {"target", "number", true, NoDefault(), {}, "SI unit of the metric", "The bound."},
                 {"penalty", "number", false, Def(1.0), {}, "", "The penalty coefficient on the violation."}},
                a),
        a);
    Set(sections, "limits",
        Section(true, false,
                "Operating limits (a key of `limits`): penalty x violation is added to the cost; the pressure "
                "limits and water_ppmv count the violation as a fraction of the target.",
                {{"kind", "string", true, NoDefault(), {"fluidisation", "min_pressure", "pressure_drop", "healthy_css", "dew_point", "water_ppmv"},
                  "", "The limit."},
                 {"target", "number", false, NoDefault(), {}, "the limit's unit",
                  "The bound (required except for healthy_css, which keeps its measure >= 1)."},
                 {"penalty", "number", false, Def(1.0), {}, "", "The penalty coefficient on the violation."}},
                a),
        a);
    Set(sections, "options",
        Section(false, false, "How the search runs.",
                {{"method", "string", false, Def("maxlipo"), {"maxlipo", "pareto"}, "", "A key of `methods`."},
                 {"evaluations", "integer", false, Int(d.n_init_samples + d.n_iterations), {}, "",
                  "Runs of the search (seed points included), not counting the cold confirmation."},
                 {"init_samples", "integer", false, Int(d.n_init_samples), {}, "",
                  "Of which spread over the box first (at least 1, at most evaluations)."},
                 {"seed", "integer", false, Int(static_cast<long long>(d.random_seed)), {}, "",
                  "The random seed of the pareto method's weights and start design (the maxlipo search is "
                  "deterministic and has none)."},
                 {"warm_start", "boolean", false, FlagDefault(d.warm_start), {}, "",
                  "Start each candidate from the cyclic steady state of the nearest candidate so far (scaled by "
                  "the bounds); a failed warm-started run is repeated cold once."},
                 {"rerun_cold", "boolean", false, FlagDefault(d.rerun_cold), {}, "",
                  "maxlipo: re-run the optimum from the deck's initial conditions and report that cost (the cold "
                  "confirmation); search_cost keeps the search's value."},
                 {"rerun_front_cold", "boolean", false, FlagDefault(d.rerun_front_cold), {}, "",
                  "pareto: re-run every front point from the deck's initial conditions."},
                 {"parallel_batches", "boolean", false, FlagDefault(d.parallel_batches), {}, "",
                  "Run the candidates that do not depend on each other's results (seed points, the search's "
                  "start, the pareto start design and front re-runs) as batches on `threads` threads; each "
                  "batch warm-starts from the cache as it was when it began, so any thread count gives the same "
                  "result. Off: one candidate at a time, as before."},
                 {"threads", "integer", false, Int(d.threads), {}, "",
                  "Threads of a batch (at least 1; read only with parallel_batches)."},
                 {"require_css", "boolean", false, FlagDefault(d.require_css), {}, "",
                  "A candidate that stops at the cycle limit without reaching CSS gets the penalty cost."},
                 {"cycles", "integer", false, Int(d.cycles), {}, "", "The cycle limit of every run (0: the deck's)."},
                 {"cache_capacity", "integer", false, Int(static_cast<long long>(d.cache_capacity)), {}, "",
                  "The most cyclic steady states the warm-start cache keeps."},
                 {"settings", "object", false, NoDefault(), {}, "",
                  "{path: value}: registry values written into the deck before every run (text in deck syntax or "
                  "numbers)."},
                 {"assign", "object", false, NoDefault(), {}, "",
                  "{path: expression}: dependent values of every candidate, written after its variables."},
                 {"seed_points", "list", false, NoDefault(), {}, "",
                  "Points evaluated first ([[value per variable], ...], in the variables' units); they count "
                  "towards evaluations."},
                 {"lifetime", "object", false, NoDefault(), {}, "",
                  "With a lifetime metric: {replacement (interval, threshold, none), integrator (explicit, heun), "
                  "fixed_cycles, reuse_lives, max_epochs} for every candidate's lifetime run."}},
                a),
        a);
    Set(out, "sections", std::move(sections), a);

    Value metrics(rapidjson::kArrayType);
    for (size_t i = 0; i < std::size(kKPITypeList); ++i) {
      const auto t = static_cast<KPIType>(i);
      if (t == KPIType::LCOC) continue;  // needs cost data a run does not use
      Value m(rapidjson::kObjectType);
      Set(m, "key", KPITypeKey(t), a);
      Set(m, "label", std::string(kKPITypeList[i]), a);
      std::string unit = GetKPITypeUnits(t);
      if (unit.size() >= 2 && unit.front() == '[' && unit.back() == ']') unit = unit.substr(1, unit.size() - 2);
      if (unit == "-") unit = "";
      Set(m, "unit", unit, a);
      Set(m, "kind", IsLifetimeKPIType(t) ? "lifetime" : IsStepKPIType(t) ? "step" : "cycle", a);
      const bool co2 = t == KPIType::NET_REMOVAL_EFFICIENCY || t == KPIType::NET_REMOVAL_RATE || t == KPIType::NCRC ||
                       t == KPIType::NET_REMOVED_KG_LIFE || t == KPIType::NET_REMOVAL_EFFICIENCY_LIFE ||
                       t == KPIType::NCRC_LIFE || t == KPIType::NCRC_LIFE_UNDISCOUNTED;
      Set(m, "co2_only", co2, a);
      // Which way is better (as the KPI manifest's `better`).
      std::string better = "none";
      for (const auto& k : KpiDefinitions())
        if (k.key == KPITypeKey(t)) better = k.better;
      Set(m, "better", better, a);
      metrics.PushBack(m, a);
    }
    Set(out, "metrics", std::move(metrics), a);

    struct LimitInfo {
      const char* key;
      const char* sense;
      const char* unit;
      bool relative;
      const char* description;
    };
    const LimitInfo limit_info[] = {
        {"fluidisation", "<=", "", false, "The largest approach to fluidisation over the steps of the last cycle."},
        {"min_pressure", ">=", "Pa", true, "The lowest bed pressure over the steps of the last cycle."},
        {"pressure_drop", "<=", "Pa/m", true,
         "The largest bed pressure drop per metre over the logged times of the steps of the last cycle "
         "(StepOperatingSummary::max_pressure_drop_per_metre)."},
        {"healthy_css", ">=", "", false,
         "1 when the run-health checks passed and the run reached its cyclic steady state, else 0; kept >= 1."},
        {"dew_point", "<=", "K", false,
         "The highest dew or frost point of the product gas over the product steps of the last cycle, at the line "
         "pressure (StepOperatingSummary::max_product_dew_point)."},
        {"water_ppmv", "<=", "ppmv", true,
         "The highest water content of the product gas over the product steps of the last cycle, in ppmv "
         "(StepOperatingSummary::max_product_water_ppmv)."}};
    static_assert(std::size(limit_info) == std::size(kOptimisationLimitList));
    Value limits(rapidjson::kArrayType);
    for (const auto& l : limit_info) {
      Value v(rapidjson::kObjectType);
      Set(v, "key", l.key, a);
      Set(v, "sense", l.sense, a);
      Set(v, "unit", l.unit, a);
      Set(v, "relative", l.relative, a);
      Set(v, "description", l.description, a);
      limits.PushBack(v, a);
    }
    Set(out, "limits", std::move(limits), a);

    Value methods(rapidjson::kArrayType);
    {
      Value m(rapidjson::kObjectType);
      Set(m, "key", "maxlipo", a);
      Set(m, "description",
          "One scalar cost: dlib's MaxLIPO with a trust region, then a cold confirmation of the optimum.", a);
      methods.PushBack(m, a);
      Value p(rapidjson::kObjectType);
      Set(p, "key", "pareto", a);
      Set(p, "description",
          "The non-dominated set of two or more objectives: ParEGO-style random Chebyshev scalarisations on "
          "the same search; constraints and limits are a feasibility rule.",
          a);
      methods.PushBack(p, a);
    }
    Set(out, "methods", std::move(methods), a);
    Set(out, "row_fields",
        StrList({"index", "x", "assigned", "cost", "feasible", "accepted", "status", "message", "warm", "distance",
                 "note", "css_reached", "cycles_run", "wall_time_s", "kpis", "objectives", "violation", "limits",
                 "healthy", "run_health", "life_kpis"},
                a),
        a);
    return Write(out, options.pretty);
  }

}  // namespace adsim
