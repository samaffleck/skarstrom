/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/emissions.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "adsim/objects/user_data.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/lifetime.h"

namespace adsim {

  namespace {

    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    constexpr double kJoulesPerKWh = 3.6e6;

    double Finite(double v) { return std::isfinite(v) ? v : 0.0; }

    std::string AdsorbentName(std::size_t id) { return "adsorbent[" + std::to_string(id) + "]"; }

    std::string Join(const std::vector<std::string>& v) {
      std::string s;
      for (const auto& x : v) s += (s.empty() ? "" : ", ") + x;
      return s;
    }

    // The boundary terms that are unset.
    std::vector<std::string> Excluded(const EmissionFactors& f) {
      std::vector<std::string> out;
      if (!EmissionFactors::IsSet(f.construction)) out.push_back("construction");
      if (!EmissionFactors::IsSet(f.transport_storage)) out.push_back("transport_storage");
      return out;
    }

    // Priced adsorbents (a positive price and mass in the bed) without a factor.
    std::vector<std::string> MissingAdsorbents(const UserData& data, const std::map<std::size_t, double>& masses) {
      std::vector<std::string> out;
      for (const auto& [id, mass] : masses) {
        if (!(mass > 0.0)) continue;
        const auto it = data.cost_estimator.adsorbent_cost_per_kg.find(id);
        const bool priced = it != data.cost_estimator.adsorbent_cost_per_kg.end() && it->second > 0.0;
        if (priced && !EmissionFactors::IsSet(data.emissions.Adsorbent(id))) out.push_back(AdsorbentName(id));
      }
      return out;
    }

    // The process factors a process with these energies needs and lacks.
    std::vector<std::string> MissingProcess(const EmissionFactors& f, double electrical, double thermal,
                                            double cooling) {
      std::vector<std::string> out;
      if (electrical > 0.0 && !EmissionFactors::IsSet(f.electricity)) out.push_back("electricity");
      if (thermal > 0.0 && !EmissionFactors::IsSet(f.heat)) out.push_back("heat");
      if (cooling > 0.0 && !EmissionFactors::IsSet(f.cooling)) out.push_back("cooling");
      return out;
    }

    // Embodied emissions of one column's fill of the adsorbents in `ids`
    // (all when null) that have a factor [kg CO2e].
    double FillEmissions(const EmissionFactors& f, const std::map<std::size_t, double>& masses,
                         const std::vector<std::size_t>* ids = nullptr) {
      double e = 0.0;
      for (const auto& [id, mass] : masses) {
        if (ids && std::find(ids->begin(), ids->end(), id) == ids->end()) continue;
        const double fa = f.Adsorbent(id);
        if (EmissionFactors::IsSet(fa)) e += fa * mass;
      }
      return e;
    }

    double SetOrZero(double v) { return EmissionFactors::IsSet(v) ? v : 0.0; }

  }  // namespace

  std::map<std::size_t, double> AdsorbentMasses(const UserData& data) {
    std::map<std::size_t, double> out;
    const auto& layers = data.bed.layers_.layers_;
    for (size_t i = 0; i < layers.size(); ++i) {
      const auto& layer = layers[i];
      const double volume = layer.domain_.length * data.bed.GetLayerMeanArea(i);  // [m3 bed]
      for (const auto& [id, bulk_density] : layer.GetAdsorbentBulkDensities(data.adsorbent_directory))
        out[id] += volume * bulk_density;
    }
    return out;
  }

  CycleNetRemoval ComputeCycleNetRemoval(const UserData& data, const KPIRecord& record, double adsorbent_mass,
                                         double cycle_time) {
    CycleNetRemoval out;
    const EmissionFactors& f = data.emissions;
    const CostEstimator& ce = data.cost_estimator;
    out.excluded = Excluded(f);
    if (record.component != kNetRemovalComponent) {
      out.reason = "net removal counts only the CarbonDioxide product";
      return out;
    }
    if (!record.valid) {
      out.reason = "the KPI configuration of " + record.component + " is incomplete";
      return out;
    }
    const double m_rate = record.productivity_mass * adsorbent_mass;  // [kg/s]
    if (!(m_rate > 0.0) || !std::isfinite(m_rate) || !(cycle_time > 0.0)) {
      out.reason = "no CO2 product";
      return out;
    }
    const double e_el = Finite(record.energy_consumption);  // [J/kg]
    const double e_th = Finite(record.thermal_energy);
    const double e_c = Finite(record.cooling_duty);
    const std::map<std::size_t, double> masses = AdsorbentMasses(data);
    out.missing = MissingProcess(f, e_el, e_th, e_c);
    for (auto& a : MissingAdsorbents(data, masses)) out.missing.push_back(std::move(a));
    if (!out.missing.empty()) {
      out.reason = "unset emission factor(s): " + Join(out.missing);
      return out;
    }

    const double seconds_per_year = static_cast<double>(ce.operating_days_per_year) * 86400.0;
    const double units = static_cast<double>(std::max(1, ce.vessel_count * ce.train_count));
    const double annual_kg = m_rate * seconds_per_year;  // one column [kg/year]
    // Per kg captured.
    const double process = (SetOrZero(f.electricity) * e_el + SetOrZero(f.heat) * e_th +
                            SetOrZero(f.cooling) * e_c) / kJoulesPerKWh +
                           SetOrZero(f.transport_storage);
    const double sorbent_year =
        ce.adsorbent_replacement_years > 0.0 ? FillEmissions(f, masses) / ce.adsorbent_replacement_years : 0.0;
    const double construction_year =
        ce.plant_life_years > 0.0 ? SetOrZero(f.construction) / ce.plant_life_years : 0.0;
    const double sorbent = annual_kg > 0.0 ? sorbent_year / annual_kg : kNaN;
    const double construction = annual_kg > 0.0 ? construction_year / (annual_kg * units) : kNaN;
    const double efficiency = 1.0 - process - sorbent - construction;
    if (!std::isfinite(efficiency)) {
      out.reason = "no CO2 product";
      return out;
    }

    out.defined = true;
    out.captured_kg = m_rate * cycle_time;
    out.process_kg = process * out.captured_kg;
    out.sorbent_kg = sorbent * out.captured_kg;
    out.construction_kg = construction * out.captured_kg;
    out.net_kg = efficiency * out.captured_kg;
    out.efficiency = efficiency;
    out.rate = efficiency * m_rate;
    // NCRC: today's LCOC with m_net in place of m, undefined when there is no
    // net removal.
    bool lcoc_ok = false;
    const double lcoc = ce.CalculateCostFromRates(data.bed, data.adsorbent_directory, m_rate, e_el, &lcoc_ok);
    out.ncrc = lcoc_ok && efficiency > 0.0 ? lcoc / efficiency : kNaN;
    return out;
  }

  void ApplyNetRemovalKPIs(std::vector<KPIRecord>& records, const UserData& data, double adsorbent_mass,
                           double cycle_time) {
    for (auto& r : records) {
      const CycleNetRemoval n = ComputeCycleNetRemoval(data, r, adsorbent_mass, cycle_time);
      r.net_removal_efficiency = n.efficiency;
      r.net_removal_rate = n.rate;
      r.ncrc = n.ncrc;
      r.emissions_missing = n.missing;
      r.emissions_excluded = n.excluded;
    }
  }

  // ---- lifetime ----------------------------------------------------------------

  LifetimeEmissionBasis CalculateLifetimeEmissionBasis(const UserData& data,
                                                       const std::vector<std::size_t>& replaced) {
    LifetimeEmissionBasis b;
    const CostEstimator& ce = data.cost_estimator;
    b.factors = data.emissions;
    b.units = std::max(1, ce.vessel_count * ce.train_count);
    const std::map<std::size_t, double> masses = AdsorbentMasses(data);
    const double fill_all = FillEmissions(b.factors, masses);
    const double fill_replaced = FillEmissions(b.factors, masses, &replaced);
    b.fill_replaced_kg = fill_replaced * b.units;
    b.static_per_year_kg =
        ce.adsorbent_replacement_years > 0.0 ? (fill_all - fill_replaced) / ce.adsorbent_replacement_years * b.units
                                             : 0.0;
    b.year0_kg = fill_all * b.units + SetOrZero(b.factors.construction);
    b.missing_adsorbents = MissingAdsorbents(data, masses);
    b.excluded = Excluded(b.factors);
    return b;
  }

  LifetimeEmissions ComputeLifetimeEmissions(LifetimeYearly& y, const std::vector<std::string>& components,
                                             const LifetimeEmissionBasis& basis, double discount_rate) {
    LifetimeEmissions out;
    out.excluded = basis.excluded;
    out.year0_kg = basis.year0_kg;
    const EmissionFactors& f = basis.factors;
    const std::size_t years = y.years.size();
    const double units = static_cast<double>(basis.units);
    auto at = [](const std::map<std::string, std::vector<double>>& m, const std::string& c, std::size_t k) {
      const auto it = m.find(c);
      return it != m.end() && k < it->second.size() ? it->second[k] : 0.0;
    };
    for (const auto& c : components) {
      auto& net = y.net_removal_kg[c];
      auto& cum = y.ncrc_cumulative[c];
      auto& cum_u = y.ncrc_cumulative_undiscounted[c];
      net.assign(years, kNaN);
      cum.assign(years, kNaN);
      cum_u.assign(years, kNaN);
      if (c != kNetRemovalComponent) {
        out.reason[c] = "net removal counts only the CarbonDioxide product";
        continue;
      }
      double el = 0.0, th = 0.0, co = 0.0;
      for (std::size_t k = 0; k < years; ++k) {
        el += at(y.electrical_J, c, k);
        th += at(y.thermal_J, c, k);
        co += at(y.cooling_J, c, k);
      }
      std::vector<std::string> missing = MissingProcess(f, el, th, co);
      for (const auto& a : basis.missing_adsorbents) missing.push_back(a);
      if (!missing.empty()) {
        out.reason[c] = "unset emission factor(s): " + Join(missing);
        out.missing[c] = std::move(missing);
        continue;
      }
      out.missing[c] = {};
      const double f_ts = SetOrZero(f.transport_storage);
      const double per_J = 1.0 / kJoulesPerKWh;
      // Year 0 (not discounted): the first fill and the construction term.
      double sn = -basis.year0_kg, snd = -basis.year0_kg;
      double sc = 0.0, scd = 0.0;
      const auto cost_it = y.cost.find(c);
      for (std::size_t k = 0; k < years; ++k) {
        const double op = k < y.operating_years.size() ? y.operating_years[k] : 0.0;
        const double rep = k < y.replacements.size() ? static_cast<double>(y.replacements[k]) : 0.0;
        const double m = at(y.product_kg, c, k) * units;
        const double energy = (SetOrZero(f.electricity) * at(y.electrical_J, c, k) +
                               SetOrZero(f.heat) * at(y.thermal_J, c, k) +
                               SetOrZero(f.cooling) * at(y.cooling_J, c, k)) * per_J * units;
        const double sorbent = basis.fill_replaced_kg * rep + basis.static_per_year_kg * op;
        const double m_net = m * (1.0 - f_ts) - energy - sorbent;
        const double C = cost_it != y.cost.end() && k < cost_it->second.size() ? cost_it->second[k] : kNaN;
        const double df = std::pow(1.0 + discount_rate, -static_cast<double>(y.years[k]));
        net[k] = m_net;
        sn += m_net;
        snd += m_net * df;
        sc += C;
        scd += C * df;
        if (sn > 0.0 && std::isfinite(sc)) cum_u[k] = sc / sn;
        if (snd > 0.0 && std::isfinite(scd)) cum[k] = scd / snd;
      }
    }
    return out;
  }

}  // namespace adsim
