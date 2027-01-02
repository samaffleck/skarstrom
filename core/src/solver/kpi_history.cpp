/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/kpi_history.h"

#include <algorithm>
#include <cmath>
#include <set>

#include "adsim/objects/user_data.h"
#include "adsim/solver/bed_series.h"
#include "adsim/solver/emissions.h"
#include "adsim/solver/kpi_drying.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/log.h"
#include "adsim/solver/plant_size.h"

namespace adsim {

  const std::vector<KPIField>& KPIFields() {
    static const std::vector<KPIField> fields = {
        {"purity", &KPIRecord::purity, "mol/mol"},
        {"recovery", &KPIRecord::recovery, "mol/mol"},
        {"productivity_mass", &KPIRecord::productivity_mass, "kg/(kg*s)"},
        {"productivity_volume", &KPIRecord::productivity_volume, "kg/(m3*s)"},
        {"energy_consumption", &KPIRecord::energy_consumption, "J/kg"},
        {"production_rate", &KPIRecord::production_rate, "mol/s"},
        {"electrical_energy", &KPIRecord::electrical_energy, "J/kg"},
        {"thermal_energy", &KPIRecord::thermal_energy, "J/kg"},
        {"cooling_duty", &KPIRecord::cooling_duty, "J/kg"},
        // Liquid breakthrough KPIs (NaN on a gas deck).
        {"bed_volumes_treated", &KPIRecord::bed_volumes_treated, "-"},
        {"bv10", &KPIRecord::bv10, "-"},
        {"bv50", &KPIRecord::bv50, "-"},
        {"carbon_use_rate", &KPIRecord::carbon_use_rate, "kg/m3"},
        // Net CO2 removal (NaN without the emission factors the process uses).
        {"net_removal_efficiency", &KPIRecord::net_removal_efficiency, "-"},
        {"net_removal_rate", &KPIRecord::net_removal_rate, "kg/s"},
        {"ncrc", &KPIRecord::ncrc, "1/kg"},
        // Drying KPIs (NaN without water in the product gas).
        {"product_water_ppmv", &KPIRecord::product_water_ppmv, "ppmv"},
        {"product_dew_point", &KPIRecord::product_dew_point, "K"},
        {"product_dew_point_atm", &KPIRecord::product_dew_point_atm, "K"},
        {"dew_point_mean", &KPIRecord::dew_point_mean, "K"},
        {"dew_point_mean_atm", &KPIRecord::dew_point_mean_atm, "K"},
        {"dew_point_max", &KPIRecord::dew_point_max, "K"},
        {"dew_point_max_atm", &KPIRecord::dew_point_max_atm, "K"},
        // Plant size (NaN without the plant inputs).
        {"plant_trains", &KPIRecord::plant_trains, "-"},
        {"plant_trains_installed", &KPIRecord::plant_trains_installed, "-"},
        {"plant_vessel_diameter", &KPIRecord::plant_vessel_diameter, "m"},
        {"plant_vessels", &KPIRecord::plant_vessels, "-"},
        {"plant_bed_volume", &KPIRecord::plant_bed_volume, "m3"},
        {"plant_adsorbent_mass", &KPIRecord::plant_adsorbent_mass, "kg"},
        {"plant_inert_mass", &KPIRecord::plant_inert_mass, "kg"},
        {"plant_footprint", &KPIRecord::plant_footprint, "m2"},
        // Reaction KPIs (NaN without a reaction KPI configuration).
        {"conversion", &KPIRecord::conversion, "mol/mol"},
        {"selectivity", &KPIRecord::selectivity, "mol/mol"},
        {"reaction_yield", &KPIRecord::reaction_yield, "mol/mol"},
        {"space_time_yield", &KPIRecord::space_time_yield, "kg/(kg*s)"},  // or kg/(m3*s): the basis
        {"peak_temperature", &KPIRecord::peak_temperature, "K"},
    };
    return fields;
  }

  const KPIField* FindKPIField(std::string_view name) {
    for (const auto& f : KPIFields())
      if (name == f.name) return &f;
    return nullptr;
  }

  namespace {
    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

    // Moles of `component` that entered the bed over the cycle through every
    // endpoint of every step (the inflow only), from the KPI quadratures.
    double AllEndpointInflow(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                             const std::string& component) {
      const auto& steps = eq_log.sys_data.step_list_;
      double entered = 0.0;
      for (int s = 0; s < static_cast<int>(steps.size()); ++s) {
        const auto names = b_log.stream_names.find(steps[s]);
        if (names == b_log.stream_names.end()) continue;
        for (const auto& name : names->second) {
          const StreamData* d = b_log.GetStreamData(cycle, s, name);
          if (!d) return kNaN;
          KPIEndpointRef ref;
          ref.step_index = s;
          ref.endpoint_name = name;
          ref.location = d->location_;
          entered += std::max(EndpointComponentMolesIn(b_log, cycle, ref, component), 0.0);
        }
      }
      return entered;
    }

    // Mass [kg] of the solids that carry the logged reactions.
    double CatalystMass(const EquationLog& eq_log) {
      const DomainVectors& domain = eq_log.GetDomain();
      std::set<AdsorbentID> catalysts;
      for (const auto& r : eq_log.Reactions()) catalysts.insert(r.adsorbent);
      double mass = 0.0;
      for (size_t i = 0; i < domain.cell_adsorbents.size() && i < domain.volume.size(); ++i)
        for (const auto& ca : domain.cell_adsorbents[i])
          if (catalysts.count(ca.id)) mass += ca.bulk_density * domain.volume[i];
      return mass;
    }

    // Every logged endpoint of the cycle that is not connected to another
    // endpoint (a Connection or pressure-equalisation partner).
    std::vector<KPIEndpointRef> ExternalEndpoints(const std::vector<Step>& steps, const BoundaryLog& b_log,
                                                  int cycle) {
      std::vector<KPIEndpointRef> out;
      for (int s = 0; s < static_cast<int>(steps.size()); ++s) {
        auto add = [&](const std::string& name, BoundaryLocation location, bool connected) {
          if (connected || !b_log.GetStreamData(cycle, s, name)) return;
          KPIEndpointRef ref;
          ref.step_index = s;
          ref.endpoint_name = name;
          ref.location = location;
          out.push_back(std::move(ref));
        };
        for (const IBoundaryCondition* bc : {steps[s].bottom_boundary_condition_.get(),
                                             steps[s].top_boundary_condition_.get()}) {
          if (!bc) continue;
          if (auto* flow = dynamic_cast<const FlowBoundaryCondition*>(bc)) {
            for (const auto& stream : flow->streams_)
              if (stream) add(stream->name_, bc->location_, stream->connection_.IsConnected());
          } else if (auto* pressure = dynamic_cast<const PressureBoundaryCondition*>(bc)) {
            add(Step::PressureEndpointName(steps[s].step_name_, bc->location_), bc->location_,
                pressure->connection_.IsConnected());
          }
        }
      }
      return out;
    }

    double RatioOrNaN(double num, double den) {
      bool ok = true;
      const double r = KPIRatio(num, den, ok);
      return ok ? r : kNaN;
    }
  }  // namespace

  namespace {
    // Trapezoid of the samples (t, q) from t[0] to `t_end` (to the last
    // sample when t_end is past it), with q linear between samples.
    double PartialTrapezoid(const std::vector<double>& t, const std::vector<double>& q, double t_end) {
      double sum = 0.0;
      for (size_t j = 1; j < t.size() && j < q.size(); ++j) {
        if (t[j] <= t_end) {
          sum += 0.5 * (q[j] + q[j - 1]) * (t[j] - t[j - 1]);
          continue;
        }
        if (t_end > t[j - 1]) {
          const double dt = t[j] - t[j - 1];
          const double q_end = dt > 0.0 ? q[j - 1] + (q[j] - q[j - 1]) * (t_end - t[j - 1]) / dt : q[j - 1];
          sum += 0.5 * (q[j - 1] + q_end) * (t_end - t[j - 1]);
        }
        break;
      }
      return sum;
    }
  }  // namespace

  BreakthroughKPIs ComputeBreakthroughKPIs(const KPIParams& params, double breakthrough_fraction) {
    BreakthroughKPIs out;
    const EquationLog& eq_log = params.eq_log_;
    const BoundaryLog& b_log = params.b_log_;
    const FluidEquationOfState& eos = eq_log.GetEquationOfState();
    if (!eos.liquid || !params.Check()) return out;
    const double V_bed = PackedBedVolume(eq_log.GetDomain());
    if (!(V_bed > 0.0) || !std::isfinite(V_bed)) return out;
    const int cycle = params.cycle_index_;
    const std::string& component = params.product_comp_;

    // The component's share of the moles fed (x_feed).
    double fed = 0.0, fed_component = 0.0;
    for (const auto& ep : params.feed_endpoints) {
      fed += EndpointMolesIn(b_log, cycle, ep, params.integration_);
      fed_component += EndpointComponentMolesIn(b_log, cycle, ep, component, params.integration_);
    }
    const double x_feed = fed > 0.0 ? fed_component / fed : kNaN;

    // The crossings, for 0.1, 0.5 and the breakthrough fraction.
    const double fractions[3] = {0.1, 0.5, breakthrough_fraction};
    double crossing[3] = {kNaN, kNaN, kNaN};

    double volume = 0.0, volume_trapezoid = 0.0;  // [m3] fed before the current step
    const int n_steps = static_cast<int>(eq_log.sys_data.step_list_.size());
    for (int s = 0; s < n_steps; ++s) {
      // The volumetric inflow of each feed endpoint of the step at its
      // samples, and the scale from its trapezoid to its quadrature.
      struct Feed {
        const StreamData* d;
        std::vector<double> q;  // [m3/s]
        double scale;
      };
      std::vector<Feed> feeds;
      double step_volume = 0.0, step_volume_trapezoid = 0.0;
      for (const auto& ep : params.feed_endpoints) {
        if (ep.step_index != s) continue;
        const StreamData* d = b_log.GetStreamData(cycle, s, ep.endpoint_name);
        if (!d) continue;
        const auto& t = d->time_series_;
        if (d->molar_flow_.size() != t.size() || d->temperature_boundary_.size() != t.size() ||
            d->pressure_boundary_.size() != t.size())
          return out;
        const double sign = ep.location == BoundaryLocation::BOTTOM ? 1.0 : -1.0;
        Feed f{d, std::vector<double>(t.size()), 1.0};
        std::vector<double> n_in(t.size());
        for (size_t j = 0; j < t.size(); ++j) {
          n_in[j] = std::max(sign * d->molar_flow_[j], 0.0);
          f.q[j] = n_in[j] / eos.Concentration(d->pressure_boundary_[j], d->temperature_boundary_[j]);
        }
        const double v_trap = IntegrateVariableInTime(f.q, t);
        if (params.integration_ == KPIIntegration::QUADRATURE && d->integrals_.valid) {
          const double n_trap = IntegrateVariableInTime(n_in, t);
          if (n_trap > 0.0) f.scale = d->integrals_.moles_in / n_trap;
        }
        step_volume += f.scale * v_trap;
        step_volume_trapezoid += v_trap;
        feeds.push_back(std::move(f));
      }

      // The first crossing of each fraction in this step, at the product
      // endpoints (the earliest over them).
      if (std::isfinite(x_feed) && x_feed > 0.0) {
        double t_cross[3] = {kNaN, kNaN, kNaN};
        for (const auto& ep : params.product_endpoints) {
          if (ep.step_index != s) continue;
          const StreamData* d = b_log.GetStreamData(cycle, s, ep.endpoint_name);
          if (!d) continue;
          const auto it = d->mole_fraction_boundary_.find(component);
          if (it == d->mole_fraction_boundary_.end()) continue;
          const auto& t = d->time_series_;
          const auto& x = it->second;
          for (int k = 0; k < 3; ++k) {
            if (std::isfinite(crossing[k])) continue;
            const double f = fractions[k];
            for (size_t j = 0; j < t.size() && j < x.size(); ++j) {
              const double r = x[j] / x_feed;
              if (!(r >= f)) continue;
              double tc = t[j];
              if (j > 0) {
                const double r0 = x[j - 1] / x_feed;
                if (r0 < f && r > r0) tc = t[j - 1] + (f - r0) / (r - r0) * (t[j] - t[j - 1]);
              }
              if (!(tc >= t_cross[k])) t_cross[k] = tc;  // also takes the first (NaN)
              break;
            }
          }
        }
        for (int k = 0; k < 3; ++k) {
          if (std::isfinite(crossing[k]) || !std::isfinite(t_cross[k])) continue;
          double v = volume;
          for (const auto& f : feeds) v += f.scale * PartialTrapezoid(f.d->time_series_, f.q, t_cross[k]);
          crossing[k] = v / V_bed;
        }
      }
      volume += step_volume;
      volume_trapezoid += step_volume_trapezoid;
    }

    out.bed_volumes_treated = volume / V_bed;
    out.trapezoid_bed_volumes_treated = volume_trapezoid / V_bed;
    out.bv10 = crossing[0];
    out.bv50 = crossing[1];
    out.bv_breakthrough = crossing[2];
    const double m_solid = eq_log.sys_data.adsorbent_mass;
    out.carbon_use_rate = RatioOrNaN(m_solid, out.bv_breakthrough * V_bed);
    return out;
  }

  PeakTemperature CyclePeakTemperature(const EquationLog& eq_log, int cycle) {
    PeakTemperature peak;
    const auto& sim_log = eq_log.GetSimulationLog();
    const auto it = sim_log.find(cycle);
    if (it == sim_log.end()) return peak;
    const DomainVectors& domain = eq_log.GetDomain();
    const std::vector<double> centres = CellCentrePositions(domain);
    const VariableType type = eq_log.NonLocal() ? VariableType::SOLID_TEMPERATURE : VariableType::TEMPERATURE;
    // The packed cells; every interior cell when the domain lists none.
    std::vector<size_t> cells;
    for (int i : domain.bed_cell_indices)
      if (i > 0) cells.push_back(static_cast<size_t>(i));
    if (cells.empty())
      for (size_t i = 1; i <= centres.size(); ++i) cells.push_back(i);
    double cycle_start = kNaN;
    for (const auto& [step, log] : it->second) {
      const VariableLogEntry e = eq_log.GetVariable(cycle, step, type);
      if (e.times.empty()) continue;
      if (!std::isfinite(cycle_start)) cycle_start = e.times.front();
      for (size_t t = 0; t < e.values.size() && t < e.times.size(); ++t) {
        const auto& row = e.values[t];
        for (size_t i : cells) {
          // Row index i is cell i (ghost cell 0 first); its centre is centres[i - 1].
          if (i >= row.size() || i - 1 >= centres.size()) continue;
          if (!std::isfinite(row[i])) continue;
          if (!(row[i] <= peak.temperature)) {  // also takes the first (NaN) comparison
            peak.temperature = row[i];
            peak.position = centres[i - 1];
            peak.time = e.times[t] - cycle_start;
          }
        }
      }
    }
    return peak;
  }

  double CycleBalanceFloor(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                           const std::string& component, double inventory) {
    // The column inventory sets the round-off of every component's balance
    // on a gas deck, and of a liquid deck's solvent.
    const double inventory_floor = kCycleBalanceInventoryFloor * inventory;
    const auto& refs = eq_log.sys_data.reference_mole_fraction;
    const auto r = refs.find(component);
    if (r == refs.end() || !(r->second > 0.0) || !std::isfinite(r->second)) return inventory_floor;
    // A trace component of a liquid deck (one with a reference mole fraction
    // x_ref) is measured against its own scale: the moles it would supply
    // at x_ref in all that entered over the cycle. A 1 ng/L solute
    // (x_ref ~ 4e-17) is far below the inventory floor, but its integrals
    // are solved to its own scale (Equations::ScaleTraceTolerances).
    double total_entered = 0.0;
    const int n_steps = static_cast<int>(eq_log.sys_data.step_list_.size());
    for (int s = 0; s < n_steps; ++s) {
      const StepBalance* b = b_log.GetStepBalance(cycle, s);
      if (!b) continue;
      for (double v : b->endpoint_in)
        if (std::isfinite(v)) total_entered += std::max(v, 0.0);
    }
    const double trace_floor = TraceBalanceFloor(r->second, total_entered);
    // Never above the inventory floor: a component checked before stays checked.
    return trace_floor > 0.0 ? std::min(inventory_floor, trace_floor) : inventory_floor;
  }

  double TraceBalanceFloor(double reference_mole_fraction, double total_entered) {
    if (!(reference_mole_fraction > 0.0) || !std::isfinite(reference_mole_fraction))
      return std::numeric_limits<double>::quiet_NaN();
    return kCycleBalanceTraceFloor * reference_mole_fraction * total_entered;
  }

  double CycleMassBalanceError(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                               const std::string& component, KPIIntegration integration) {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto& steps = eq_log.sys_data.step_list_;
    const int n_steps = static_cast<int>(steps.size());
    if (n_steps == 0) return nan;
    const StepBalance* first = b_log.GetStepBalance(cycle, 0);
    const StepBalance* last = b_log.GetStepBalance(cycle, n_steps - 1);
    if (!first || !last) return nan;
    const auto& comps = first->components;
    const auto it = std::find(comps.begin(), comps.end(), component);
    if (it == comps.end()) return nan;
    const size_t c = static_cast<size_t>(it - comps.begin());
    if (c >= first->inventory_start.size() || c >= last->inventory_end.size()) return nan;
    const double accumulation = last->inventory_end[c] - first->inventory_start[c];

    double net_in = 0.0, entered = 0.0;
    double generated = 0.0;  // by the reactions (0 without)
    for (int s = 0; s < n_steps; ++s) {
      generated += eq_log.ReactionGeneration(cycle, s, component);
      const auto names = b_log.stream_names.find(steps[s]);
      if (names == b_log.stream_names.end()) continue;
      for (const auto& name : names->second) {
        const StreamData* d = b_log.GetStreamData(cycle, s, name);
        if (!d) return nan;
        KPIEndpointRef ref;
        ref.step_index = s;
        ref.endpoint_name = name;
        ref.location = d->location_;
        const double n = EndpointComponentMolesIn(b_log, cycle, ref, component, integration);
        net_in += n;
        entered += std::max(n, 0.0);
      }
    }
    // The scale is what the cycle supplied: the moles that entered plus
    // those the reactions made. A product that enters only as a trace (a
    // 1 ppm seed) is measured against its production, not against the trace,
    // which would blow up the reaction quadrature's round-off a thousandfold.
    // A reactant's scale stays its inflow. A component that (to round-off)
    // was neither fed nor made has no balance: its round-off over its
    // round-off is meaningless.
    const double supplied = entered + std::max(generated, 0.0);
    double inventory = 0.0;
    for (double v : first->inventory_start) inventory += std::abs(v);
    const double round_off = CycleBalanceFloor(eq_log, b_log, cycle, component, inventory);
    if (!std::isfinite(net_in) || !std::isfinite(generated) || !(supplied > round_off)) return nan;
    return (net_in + generated - accumulation) / supplied;
  }

  double CycleMassBalanceError(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                               const std::string& component) {
    return CycleMassBalanceError(eq_log, b_log, cycle, component, KPIIntegration::QUADRATURE);
  }

  CycleEnergyBalance ComputeCycleEnergyBalance(const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                                               KPIIntegration integration) {
    CycleEnergyBalance out;
    const int n_steps = static_cast<int>(eq_log.sys_data.step_list_.size());
    if (n_steps == 0 || !eq_log.Reactions().empty()) return out;
    using L = KpiQuadratureLayout;
    double in = 0.0, outflow = 0.0, gross = 0.0;
    double heater = 0.0, medium = 0.0, ambient = 0.0, wall_ends = 0.0, adsorption = 0.0, latent = 0.0,
           latent_heat = 0.0, gross_heat = 0.0;
    const StepBalance* first = nullptr;
    const StepBalance* last = nullptr;
    for (int s = 0; s < n_steps; ++s) {
      const StepBalance* b = b_log.GetStepBalance(cycle, s);
      if (!b || !b->EnergyValid()) return out;
      if (s == 0) first = b;
      last = b;
      if (integration == KPIIntegration::TRAPEZOID) {
        if (!b->trapezoid_enthalpy_valid) return out;
        in += b->trapezoid_enthalpy_in;
        outflow += b->trapezoid_enthalpy_out;
        gross += b->trapezoid_enthalpy_abs;
      } else {
        in += b->enthalpy_in;
        outflow += b->enthalpy_out;
        gross += b->enthalpy_abs;
      }
      const auto& c = b->column;
      heater += c[L::kHeater];
      medium += c[L::kJacket] + c[L::kExchanger];
      ambient += c[L::kAmbient];
      wall_ends += c[L::kWallEnds];
      adsorption += c[L::kAdsorptionHeat] + c[L::kAdsorptionTransfer];
      latent += c[L::kLatentHeat] + c[L::kLatentTransfer];
      latent_heat += c[L::kLatentHeat];
      gross_heat += c[L::kHeaterAbs] + c[L::kExchangerAbs] + c[L::kJacketAbs] + c[L::kAmbientAbs]
                  + c[L::kWallEndsAbs] + c[L::kAdsorptionHeatAbs] + c[L::kLatentHeatAbs];
    }
    const double stored = last->energy_end.Total() - first->energy_start.Total();
    const double heat = heater + medium + ambient + wall_ends;
    const double conversion = adsorption + latent;
    const double scale = gross + gross_heat + std::abs(stored);
    out.energy_in = in;
    out.energy_out = outflow;
    out.heat_exchanged = heat;
    out.conversion = conversion;
    out.stored_change = stored;
    out.scale = scale;
    out.heater = heater;
    out.medium = medium;
    out.ambient = ambient;
    out.wall_ends = wall_ends;
    out.adsorption = adsorption;
    out.latent = latent;
    out.latent_heat = latent_heat;
    const double residual = in - outflow + heat + conversion - stored;
    if (!std::isfinite(residual) || !(scale > 1e-12 * first->energy_start.Magnitude())) return out;
    out.error = residual / scale;
    return out;
  }

  std::vector<KPIRecord> ComputeCycleKPIs(const KPIConfig& config_in, const std::vector<Step>& steps,
                                          const EquationLog& eq_log, const BoundaryLog& b_log,
                                          int cycle) {
    std::vector<KPIRecord> out;
    KPIConfig config = config_in;
    config.ResolveIds(steps);
    // Reaction KPIs: only for a deck with reactions and a key reactant.
    const ReactionKPIConfig& rx = config.reaction;
    const bool reactive = rx.IsSet() && !eq_log.Reactions().empty();
    double g_key = kNaN, f_key = kNaN, sty_denominator = kNaN;
    PeakTemperature peak;
    if (reactive) {
      g_key = 0.0;
      for (int s = 0; s < static_cast<int>(eq_log.sys_data.step_list_.size()); ++s)
        g_key += eq_log.ReactionGeneration(cycle, s, rx.key_reactant);
      // F_A,in: the key reactant's KPI feed endpoints, else every endpoint's inflow of it.
      const ComponentKPIConfig* key_cfg = config.FindByComponent(rx.key_reactant);
      if (key_cfg && key_cfg->HasAnyFeed()) {
        f_key = 0.0;
        for (const auto& ep : key_cfg->feed_endpoints)
          f_key += EndpointComponentMolesIn(b_log, cycle, ep, rx.key_reactant);
      } else {
        f_key = AllEndpointInflow(eq_log, b_log, cycle, rx.key_reactant);
      }
      const double extent = rx.basis == SpaceTimeYieldBasis::BED_VOLUME ? PackedBedVolume(eq_log.GetDomain()) : CatalystMass(eq_log);
      sty_denominator = eq_log.sys_data.CycleTime(cycle) * extent;
      peak = CyclePeakTemperature(eq_log, cycle);
    }

    const std::vector<KPIEndpointRef> external = ExternalEndpoints(steps, b_log, cycle);
    // The cycle energy balance: one per cycle, on every record.
    const CycleEnergyBalance energy = ComputeCycleEnergyBalance(eq_log, b_log, cycle, KPIIntegration::QUADRATURE);
    const CycleEnergyBalance energy_trapezoid =
        ComputeCycleEnergyBalance(eq_log, b_log, cycle, KPIIntegration::TRAPEZOID);

    for (const auto& cfg : config.per_component) {
      const bool is_key = reactive && cfg.product_component == rx.key_reactant;
      const bool is_product = reactive && rx.IsProduct(cfg.product_component);
      if (!cfg.tracked && !is_key && !is_product) continue;
      KPIParams p(eq_log, b_log);
      p.cycle_index_ = cycle;
      p.product_comp_ = cfg.product_component;
      p.feed_endpoints = cfg.feed_endpoints;
      p.product_endpoints = cfg.product_endpoints;
      p.recycle_endpoints = cfg.recycle_endpoints;
      KPIRecord r;
      r.cycle = cycle;
      r.component = cfg.product_component;
      r.valid = p.Check();
      if (r.valid) {
        constexpr double nan = std::numeric_limits<double>::quiet_NaN();
        bool ok = true;
        auto value = [&](double v) { return (ok && std::isfinite(v)) ? v : nan; };
        double v = CalculatePurity(p, &ok);                     r.purity = value(v);
        v = CalculateRecovery(p, &ok);                          r.recovery = value(v);
        v = CalculateProductivityMass(p, &ok);                  r.productivity_mass = value(v);
        v = CalculateProductivityVolume(p, &ok);                r.productivity_volume = value(v);
        v = CalculateSpecificEnergyConsumption(p, &ok);         r.energy_consumption = value(v);
        v = CalculateProductionRate(p, &ok);                    r.production_rate = value(v);
        r.electrical_energy = r.energy_consumption;
        v = CalculateSpecificThermalEnergy(p, &ok);             r.thermal_energy = value(v);
        v = CalculateSpecificCoolingDuty(p, &ok);               r.cooling_duty = value(v);
        // Per step: the step's heat over the same net product mass.
        ok = true;
        const double mass = NetProductMass(p, ok);
        const int n_steps = static_cast<int>(eq_log.sys_data.step_list_.size());
        for (int s = 0; s < n_steps; ++s) {
          const StepThermalDuty d = CalculateStepThermalDuty(p, s);
          bool ok_h = ok, ok_c = ok;
          const double h = KPIRatio(d.heating, mass, ok_h);
          const double c = KPIRatio(d.cooling, mass, ok_c);
          r.step_thermal_energy.push_back(ok_h ? h : nan);
          r.step_cooling_duty.push_back(ok_c ? c : nan);
        }

        // Uncounted inflow: gross inflow through unconnected endpoints that are
        // not feed or recycle.
        r.uncounted_inflow = CalculateComponentMolesUncountedInflow(p, external);
        r.uncounted_inflow_fraction = RatioOrNaN(r.uncounted_inflow, CalculateComponentMolesInFeed(p));

        // The same KPIs from the trapezoid over the logged samples.
        p.integration_ = KPIIntegration::TRAPEZOID;
        ok = true;
        v = CalculatePurity(p, &ok);                    r.trapezoid_purity = value(v);
        v = CalculateRecovery(p, &ok);                  r.trapezoid_recovery = value(v);
        v = CalculateProductivityMass(p, &ok);          r.trapezoid_productivity_mass = value(v);
        v = CalculateProductivityVolume(p, &ok);        r.trapezoid_productivity_volume = value(v);
        v = CalculateSpecificEnergyConsumption(p, &ok); r.trapezoid_energy_consumption = value(v);
        v = CalculateProductionRate(p, &ok);            r.trapezoid_production_rate = value(v);

        // Breakthrough KPIs (liquid decks; NaN on a gas deck).
        p.integration_ = KPIIntegration::QUADRATURE;
        const BreakthroughKPIs bt = ComputeBreakthroughKPIs(p, config.breakthrough_fraction);
        r.bed_volumes_treated = bt.bed_volumes_treated;
        r.trapezoid_bed_volumes_treated = bt.trapezoid_bed_volumes_treated;
        r.bv10 = bt.bv10;
        r.bv50 = bt.bv50;
        r.carbon_use_rate = bt.carbon_use_rate;

        const DryingKPIs dry = ComputeDryingKPIs(p, config.dew_point_curve, config.dew_point_floor);
        r.product_water_ppmv = dry.product_water_ppmv;
        r.product_dew_point = dry.product_dew_point;
        r.product_dew_point_atm = dry.product_dew_point_atm;
        r.dew_point_mean = dry.dew_point_mean;
        r.dew_point_mean_atm = dry.dew_point_mean_atm;
        r.dew_point_max = dry.dew_point_max;
        r.dew_point_max_atm = dry.dew_point_max_atm;
      }
      r.mass_balance_error =
          CycleMassBalanceError(eq_log, b_log, cycle, cfg.product_component, KPIIntegration::QUADRATURE);
      r.trapezoid_mass_balance_error =
          CycleMassBalanceError(eq_log, b_log, cycle, cfg.product_component, KPIIntegration::TRAPEZOID);
      r.energy_balance_error = energy.error;
      r.trapezoid_energy_balance_error = energy_trapezoid.error;
      r.energy_in = energy.energy_in;
      r.energy_out = energy.energy_out;
      r.heat_exchanged = energy.heat_exchanged;
      r.energy_conversion = energy.conversion;
      r.energy_stored_change = energy.stored_change;
      if (is_key || is_product) {
        r.reaction_kpis = true;
        double g = 0.0;
        for (int s = 0; s < static_cast<int>(eq_log.sys_data.step_list_.size()); ++s)
          g += eq_log.ReactionGeneration(cycle, s, cfg.product_component);
        r.reaction_generation = g;
        if (is_key) r.conversion = RatioOrNaN(-g_key, f_key);
        if (is_product) {
          r.selectivity = RatioOrNaN(g, -g_key);
          r.reaction_yield = RatioOrNaN(g, f_key);
          const auto& mr = eq_log.sys_data.molar_mass;
          const auto m = mr.find(cfg.product_component);
          if (m != mr.end()) r.space_time_yield = RatioOrNaN(g * m->second, sty_denominator);
          r.space_time_yield_unit = rx.basis == SpaceTimeYieldBasis::BED_VOLUME ? "kg/(m3 s)" : "kg/(kg s)";
        }
        r.peak_temperature = peak.temperature;
        r.peak_temperature_position = peak.position;
        r.peak_temperature_time = peak.time;
      }
      out.push_back(std::move(r));
    }
    return out;
  }

  void KPIHistory::Record(const KPIConfig& config, const std::vector<Step>& steps,
                          const EquationLog& eq_log, const BoundaryLog& b_log, int cycle,
                          const UserData* data) {
    records_[cycle] = ComputeCycleKPIs(config, steps, eq_log, b_log, cycle);
    if (data) {
      ApplyNetRemovalKPIs(records_[cycle], *data, eq_log.sys_data.adsorbent_mass, eq_log.sys_data.CycleTime(cycle));
      ApplyPlantSizeKPIs(records_[cycle], *data, eq_log, b_log, cycle);
    }
    step_pressures_[cycle] = ComputeStepEndPressures(steps, eq_log, b_log, cycle);
  }

  const std::vector<StepEndPressure>& KPIHistory::StepPressures(int cycle) const {
    static const std::vector<StepEndPressure> kEmpty;
    const auto it = step_pressures_.find(cycle);
    return it == step_pressures_.end() ? kEmpty : it->second;
  }

  const std::vector<KPIRecord>& KPIHistory::Cycle(int cycle) const {
    static const std::vector<KPIRecord> kEmpty;
    const auto it = records_.find(cycle);
    return it == records_.end() ? kEmpty : it->second;
  }

  std::vector<int> KPIHistory::Cycles() const {
    std::vector<int> out;
    out.reserve(records_.size());
    for (const auto& [c, rows] : records_) {
      (void)rows;
      out.push_back(c);
    }
    return out;
  }

}  // namespace adsim
