/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Life-cycle emissions and net CO2 removal.
//
// A capture plant removes CO2 only net of the emissions it causes: the
// electricity of its compressors and vacuum pumps, the heat it is given, its
// cooling, the sorbent it buys and the plant itself. The deck's optional
// "Emissions" block holds one emission factor for each (EmissionFactors).
//
// Data rules:
//   * Every factor is optional and unset (NaN) by default. Unset is not 0:
//     an explicit 0 is data (for example a dedicated renewable supply). The
//     engine ships no default values.
//   * A net metric is defined only when every factor the process uses is
//     set: nonzero electrical energy needs `electricity`, nonzero heat
//     supplied needs `heat`, nonzero cooling duty needs `cooling`, and every
//     priced adsorbent (a positive cost.adsorbent[A].cost_per_kg and mass in
//     the bed) needs its `adsorbent[A]` factor. Otherwise the net KPIs are
//     undefined (NaN) and the result names the missing factors.
//   * The boundary terms `construction` and `transport_storage` count 0 when
//     unset, and the result lists them as excluded.
//   * Net removal counts only when the KPI product component is
//     CarbonDioxide (1 kg captured = 1 kg CO2e removed). Any other component
//     has undefined net KPIs.
//
// Per cycle (ComputeCycleNetRemoval), over one cycle with m the captured CO2
// and E_el, E_th, E_c the electrical, thermal and cooling energies:
//   e_proc = f_el E_el + f_th E_th + f_c E_c + f_ts m
//   e_sorb = sum_A f_A M_A / cost.adsorbent_replacement_years, pro rata per cycle
//   e_cons = construction / cost.plant_life_years, pro rata per cycle
//   m_net  = m - e_proc - e_sorb - e_cons
//   net_removal_efficiency = m_net / m                      [-]
//   net_removal_rate       = m_net / cycle time              [kg/s, one column]
//   ncrc                   = LCOC / net_removal_efficiency    [currency/kg]
//                          = (annualised CAPEX + annual OPEX) / annual m_net
// The year has cost.operating_days_per_year x 86400 s of operation; the plant
// has cost.vessel_count x cost.train_count columns (the construction term is
// for the whole plant).
//
// Over a lifetime run (solver/lifetime.h, ComputeLifetimeEmissions), per plant
// year y = 1..N from the run's yearly product and energy:
//   m_net,y = m_y (1 - f_ts) - f_el E_el,y - f_th E_th,y - f_c E_c,y - sum_A f_A M_A,y
// with M_A,y the mass of adsorbent A bought in year y: each replacement of
// the adsorbents the run replaces in the year it occurs, and the static rule
// (one fill every cost.adsorbent_replacement_years, pro rata to the operating
// time) for the others. The first fill and the construction term are a year-0
// emission m_net,0 = -(sum_A f_A M_A + construction), undiscounted (as the
// lifetime cost holds the first fill in the CAPEX, whose annuity has a present
// value equal to it at year 0).
//
// Factor units: the energy factors are per kWh (kg CO2e/kWh of electricity,
// of heat delivered, of cooling duty), the adsorbent factor per kg of
// adsorbent, the transport and storage factor per kg of CO2 captured, and the
// construction term an absolute mass (kg CO2e).

#include <cstddef>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include <cereal/cereal.hpp>
#include <cereal/types/map.hpp>

namespace adsim {

  class UserData;
  struct KPIRecord;
  struct LifetimeYearly;

  // The component whose capture counts as removal.
  inline constexpr const char* kNetRemovalComponent = "CarbonDioxide";

  // The deck's emission factors (the optional "Emissions" block; registry
  // paths emissions.*). NaN is unset.
  class EmissionFactors {
  public:
    static constexpr double kUnset = std::numeric_limits<double>::quiet_NaN();
    double electricity = kUnset;        // [kg CO2e/kWh] electrical energy (compressors, vacuum pumps)
    double heat = kUnset;               // [kg CO2e/kWh] heat delivered to the process (thermal energy)
    double cooling = kUnset;            // [kg CO2e/kWh] cooling duty
    std::map<std::size_t, double> adsorbent;  // [kg CO2e/kg] per adsorbent ID, per kg bought
    double construction = kUnset;       // [kg CO2e] the plant, once (boundary term)
    double transport_storage = kUnset;  // [kg CO2e/kg CO2] transport and storage of the CO2 captured (boundary term)

    static bool IsSet(double v) { return v == v; }  // not NaN
    // The factor of adsorbent `id`, NaN when unset.
    double Adsorbent(std::size_t id) const {
      const auto it = adsorbent.find(id);
      return it == adsorbent.end() ? kUnset : it->second;
    }
    // True when any factor is set (the block is then written).
    bool AnySet() const {
      if (IsSet(electricity) || IsSet(heat) || IsSet(cooling) || IsSet(construction) || IsSet(transport_storage))
        return true;
      for (const auto& [id, v] : adsorbent)
        if (IsSet(v)) return true;
      return false;
    }

    // A text archive (the deck) holds only the factors that are set; a
    // binary archive holds every field.
    template <class Archive>
    void save(Archive& ar) const {
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(electricity, heat, cooling, construction, transport_storage, adsorbent);
      } else {
        auto put = [&](const char* name, double v) {
          if (IsSet(v)) ar(cereal::make_nvp(name, v));
        };
        put("Electricity", electricity);
        put("Heat", heat);
        put("Cooling", cooling);
        std::map<std::size_t, double> set;
        for (const auto& [id, v] : adsorbent)
          if (IsSet(v)) set[id] = v;
        if (!set.empty()) ar(cereal::make_nvp("Adsorbent", set));
        put("Construction", construction);
        put("Transport_Storage", transport_storage);
      }
    }

    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void load(Archive& ar) {
      *this = EmissionFactors{};
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(electricity, heat, cooling, construction, transport_storage, adsorbent);
      } else {
        for (const char* next = ar.getNodeName(); next; next = ar.getNodeName()) {
          const std::string name = next;
          if (name == "Electricity") ar(cereal::make_nvp("Electricity", electricity));
          else if (name == "Heat") ar(cereal::make_nvp("Heat", heat));
          else if (name == "Cooling") ar(cereal::make_nvp("Cooling", cooling));
          else if (name == "Adsorbent") ar(cereal::make_nvp("Adsorbent", adsorbent));
          else if (name == "Construction") ar(cereal::make_nvp("Construction", construction));
          else if (name == "Transport_Storage") ar(cereal::make_nvp("Transport_Storage", transport_storage));
          else throw cereal::Exception("Emissions: unknown entry '" + name + "'");
        }
      }
    }
  };

  // The factor names a result reports: "electricity", "heat", "cooling",
  // "adsorbent[<ID>]", "construction", "transport_storage" (the registry
  // leaves of emissions.*).

  // One cycle's net removal for one KPI record (per column).
  struct CycleNetRemoval {
    bool defined = false;
    // Why the net KPIs are undefined ("" when defined).
    std::string reason;
    std::vector<std::string> missing;   // required factors that are unset
    std::vector<std::string> excluded;  // boundary terms that are unset (counted as 0)
    double captured_kg = std::numeric_limits<double>::quiet_NaN();      // m over the cycle [kg]
    double process_kg = std::numeric_limits<double>::quiet_NaN();       // e_proc [kg CO2e]
    double sorbent_kg = std::numeric_limits<double>::quiet_NaN();       // e_sorb [kg CO2e]
    double construction_kg = std::numeric_limits<double>::quiet_NaN();  // e_cons [kg CO2e]
    double net_kg = std::numeric_limits<double>::quiet_NaN();           // m_net [kg]
    double efficiency = std::numeric_limits<double>::quiet_NaN();       // m_net / m [-]
    double rate = std::numeric_limits<double>::quiet_NaN();             // m_net / cycle time [kg/s]
    double ncrc = std::numeric_limits<double>::quiet_NaN();             // [currency/kg]
  };

  // The adsorbent mass of one column per adsorbent ID [kg] (each layer's
  // volume x the adsorbent's bulk density in it).
  std::map<std::size_t, double> AdsorbentMasses(const UserData& data);

  // The net removal of the cycle of `record` (a KPI record of `data`'s run),
  // with `adsorbent_mass` the column's adsorbent mass [kg] the record's
  // productivity_mass is per (EquationLog::sys_data.adsorbent_mass) and
  // `cycle_time` [s].
  CycleNetRemoval ComputeCycleNetRemoval(const UserData& data, const KPIRecord& record, double adsorbent_mass,
                                         double cycle_time);

  // Writes net_removal_efficiency, net_removal_rate and ncrc (and the missing
  // and excluded factors) into each record.
  void ApplyNetRemovalKPIs(std::vector<KPIRecord>& records, const UserData& data, double adsorbent_mass,
                           double cycle_time);

  // ---- lifetime ----------------------------------------------------------------

  // The emission inputs of a lifetime run for the whole plant.
  struct LifetimeEmissionBasis {
    EmissionFactors factors;
    int units = 1;  // columns: product per column x units = plant product
    // Embodied emissions [kg CO2e] of one plant fill of the adsorbents the
    // run replaces (charged at each replacement), the static charge of the
    // others per operating year [kg CO2e/year], and the year-0 term (the
    // first fill of every adsorbent plus the construction term).
    double fill_replaced_kg = 0.0;
    double static_per_year_kg = 0.0;
    double year0_kg = 0.0;
    // Priced adsorbents without a factor, and the excluded boundary terms.
    std::vector<std::string> missing_adsorbents;
    std::vector<std::string> excluded;
  };

  // The basis from the deck, with `replaced` the adsorbents the run replaces.
  LifetimeEmissionBasis CalculateLifetimeEmissionBasis(const UserData& data,
                                                       const std::vector<std::size_t>& replaced);

  // The net removal of a lifetime run.
  struct LifetimeEmissions {
    // Per component: missing factors (empty when the net KPIs are defined)
    // and why they are undefined ("" when defined).
    std::map<std::string, std::vector<std::string>> missing;
    std::map<std::string, std::string> reason;
    std::vector<std::string> excluded;
    double year0_kg = 0.0;  // the year-0 emission (first fill + construction) [kg CO2e]
  };

  // Fills the yearly emission columns of `yearly` (net_removal_kg,
  // ncrc_cumulative, ncrc_cumulative_undiscounted per component; NaN when
  // undefined) from its product, energies and replacements and the yearly
  // cost, and returns the missing factors. Year y is discounted by
  // (1 + discount_rate)^-y, year 0 not at all.
  LifetimeEmissions ComputeLifetimeEmissions(LifetimeYearly& yearly, const std::vector<std::string>& components,
                                             const LifetimeEmissionBasis& basis, double discount_rate);

}  // namespace adsim
