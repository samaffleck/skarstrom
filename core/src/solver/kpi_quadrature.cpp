/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/state.h"

#include <algorithm>
#include <cmath>

#include "adsim/math/constants.h"
#include "adsim/objects/component_properties.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"
#include "adsim/solver/run_layout.h"
#include "adsim/boundary_conditions/step.h"

namespace adsim {

  DegradationQuadratureLayout DegradationQuadratureLayout::For(const Simulation& sim) {
    const RunLayout run = sim.RunModel();
    return For(sim.Data().adsorbent_directory, run.Domain(), run.NumberOfCells());
  }

  DegradationQuadratureLayout DegradationQuadratureLayout::For(const AdsorbentDirectory& adsorbents,
                                                               const DomainVectors& domain, int n_cells) {
    DegradationQuadratureLayout layout;
    const auto& all = adsorbents.GetAll();
    // Adsorbents with mechanisms, by ID (GetAll is unordered).
    std::vector<std::size_t> ids;
    for (const auto& [id, ads] : all)
      if (!ads.degradation_.mechanisms_.empty()) ids.push_back(id);
    if (ids.empty()) return layout;
    std::sort(ids.begin(), ids.end());
    const auto& cells = domain.cell_adsorbents;
    layout.n_cells = n_cells;
    int offset = 0;
    std::vector<std::size_t> packed;
    for (std::size_t id : ids) {
      bool present = false;
      for (const auto& cell : cells)
        for (const auto& ca : cell)
          if (ca.id == id) present = true;
      if (!present) continue;
      packed.push_back(id);
      std::vector<std::string> targets;
      for (const auto& m : all.at(id).degradation_.mechanisms_) targets.push_back(m.target_);
      std::sort(targets.begin(), targets.end());
      targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
      for (const auto& t : targets) {
        layout.targets.push_back({id, t, offset});
        offset += layout.n_cells;
      }
    }
    for (std::size_t id : packed) {
      const auto& mechanisms = all.at(id).degradation_.mechanisms_;
      for (std::size_t k = 0; k < mechanisms.size(); ++k)
        layout.mechanisms.push_back({id, mechanisms[k].id_, k, mechanisms[k].name_, mechanisms[k].target_, offset++});
    }
    if (layout.targets.empty()) layout = DegradationQuadratureLayout{};
    return layout;
  }

  namespace {
    std::vector<double> CellMasses(const DomainVectors& dv, int N, std::size_t adsorbent) {
      std::vector<double> mass(std::max(N, 0), 0.0);
      for (int n = 1; n < N - 1; ++n) {
        if (n >= static_cast<int>(dv.cell_adsorbents.size()) || dv.IsVoidCell(n)) continue;
        for (const auto& ca : dv.cell_adsorbents[n])
          if (ca.id == adsorbent) mass[n] += dv.volume[n] * ca.bulk_density;
      }
      return mass;
    }
  }  // namespace

  std::vector<double> DegradationCellMasses(const RunLayout& run, std::size_t adsorbent) {
    return CellMasses(run.Domain(), run.NumberOfCells(), adsorbent);
  }

  KpiQuadratureLayout KpiQuadratureLayout::For(const UserData& user_data, const Equations& equations) {
    KpiQuadratureLayout layout;
    layout.n_components = static_cast<int>(user_data.fluid.components_.size());
    for (const auto& step : user_data.cycle.step_list_) {
      // Counted on a State of its own: the count does not read the logs.
      State counting;
      const int n = static_cast<int>(const_cast<Step&>(step).LoggedEndpoints(counting).size());
      layout.max_endpoints = std::max(layout.max_endpoints, n);
    }
    layout.degradation = DegradationQuadratureLayout::For(user_data.adsorbent_directory, equations.domain_vectors,
                                                          static_cast<int>(equations.pressure.var.size()));
    return layout;
  }

  KpiQuadratureLayout KpiQuadratureLayout::ForSize(int n_components, int size) {
    KpiQuadratureLayout layout;
    layout.n_components = n_components;
    layout.max_endpoints = std::max(0, (size - 2 * n_components - kColumnTerms) / layout.BlockSize());
    return layout;
  }

  KpiQuadratureLayout KpiQuadratureLayout::ForSize(const UserData& user_data, const Equations& equations, int size) {
    KpiQuadratureLayout layout;
    layout.n_components = static_cast<int>(user_data.fluid.components_.size());
    // Without a mechanism (every deck that does not age) the block is empty
    // and nothing is allocated.
    bool any = false;
    for (const auto& [id, ads] : user_data.adsorbent_directory.GetAll())
      if (!ads.degradation_.mechanisms_.empty()) any = true;
    if (any)
      layout.degradation = DegradationQuadratureLayout::For(user_data.adsorbent_directory, equations.domain_vectors,
                                                            static_cast<int>(equations.pressure.var.size()));
    layout.max_endpoints = std::max(
        0, (size - 2 * layout.n_components - kColumnTerms - layout.degradation.Size()) / layout.BlockSize());
    return layout;
  }

  namespace {
    // Sensible enthalpy of the saturated liquid from T_ref to T [J/mol]: the
    // integral of C_p,L (5-point Gauss-Legendre, exact for its polynomial
    // forms to degree 9).
    double LiquidEnthalpy(const LiquidProperties& liquid, double T) {
      static constexpr double x[5] = {0.0, -0.5384693101056831, 0.5384693101056831, -0.9061798459386640,
                                      0.9061798459386640};
      static constexpr double w[5] = {0.5688888888888889, 0.4786286704993665, 0.4786286704993665,
                                      0.2369268850561891, 0.2369268850561891};
      const double a = kEnergyReferenceTemperature, half = 0.5 * (T - a), mid = 0.5 * (T + a);
      double sum = 0.0;
      for (int k = 0; k < 5; ++k) sum += w[k] * LiquidHeatCapacity(liquid, mid + half * x[k]);
      return half * sum;
    }

    // Latent heat of `curve` at T [J/mol], as the energy balances take it: 0 at
    // or above T_c, without a curve, or where it is not finite.
    double LatentHeat(const ComponentProperties* curve, double T) {
      const double heat = curve && T < curve->T_critical ? LatentHeatOfVaporisation(*curve, T) : 0.0;
      return std::isfinite(heat) ? heat : 0.0;
    }

    // A real gas: h_bar_c^R of each component (the fluid's order) at an
    // endpoint state (P, T), with the composition of its component flows.
    // Empty without a cubic (or a vapour root, or a flow).
    std::vector<double> EndpointResidualEnthalpies(const Equations& equations, double P, double T,
                                                   const std::unordered_map<std::string, double>& flows) {
      const FluidEquationOfState& eos = equations.equation_of_state;
      if (!eos.real_gas) return {};
      double total = 0.0;
      for (const auto& [c, n] : flows) total += n;
      if (total == 0.0) return {};
      std::vector<double> out(eos.components.size(), 0.0);
      const bool ok = eos.PartialResidualEnthalpies(P, T, [&](const std::string& c) {
        auto it = flows.find(c);
        return it == flows.end() ? 0.0 : it->second / total;
      }, out.data());
      if (!ok) return {};
      return out;
    }

    // Sensible enthalpy of the adsorbed phase from T_ref to T [J/mol]: the
    // integral of Cpa (Fluid::AdsorbedPhaseHeatCapacity).
    double AdsorbedEnthalpy(const Fluid& fluid, const std::string& component, double T) {
      if (const NasaPolynomial* p = fluid.AdsorbedPhaseHeatCapacityPolynomial(component))
        return Fluid::EvalIdealGasEnthalpy(*p, T) - Fluid::EvalIdealGasEnthalpy(*p, kEnergyReferenceTemperature);
      return fluid.AdsorbedPhaseHeatCapacity(component, T) * (T - kEnergyReferenceTemperature);
    }

    // Wall volume of cell i over its bed volume: (d_o^2 - d_i^2) / d_i^2,
    // with the wall balance's floored annulus, so the wall balance's terms
    // times V_w are the bed balance's terms (4 h_i V / d_i (T - T_w)). With a
    // varying area both carry the cell's wall factor.
    double WallVolumeRatio(const DomainVectors& dv, int i) {
      const double den = detail::DenomFloor(dv.de[i] * dv.de[i] - dv.di[i] * dv.di[i], constants::kMinDenomWallArea);
      return dv.WithWallFactor(den / (dv.di[i] * dv.di[i]), i);
    }

    // The column block's integrands at the current state (see ColumnTerm).
    void EvaluateColumnIntegrands(UserData& user_data, Equations& equations, double t_relative,
                                  const KpiQuadratureLayout& layout,
                                  double* out) {
      auto& state = equations;
      if (state.IsIsothermal()) return;
      const auto& dv = state.domain_vectors;
      const auto& fluid = user_data.fluid;
      const auto& T = state.fluid_temperature.var;
      const bool ltne = user_data.bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL;
      const auto& Ts = ltne ? state.solid_temperature.var : T;
      const auto& Tw = state.wall_temperature.var;
      const auto& ho = state.external_heat_transfer_coefficient.var;
      const int N = static_cast<int>(T.size());
      if (N < 3) return;
      auto add = [&](int term, double v) {
        out[layout.Column(term)] += v;
        out[layout.Column(term + 1)] += std::abs(v);
      };

      const Step* step = state.CurrentStep();
      const HeatingMedium* medium = step ? step->ActiveHeatingMedium() : nullptr;
      const double T_outer = medium ? medium->Temperature(t_relative) : user_data.bed.ambient_temperature_.Get();
      const double ua = medium ? medium->ExchangerConductance() : 0.0;
      const double T_m = medium ? T_outer : 0.0;

      // Condensation (or nothing).
      const std::string* holdup_component = state.HasLiquidHoldup() ? &state.LiquidHoldupComponent() : nullptr;
      const LiquidProperties* holdup_liquid = holdup_component ? FindLiquidProperties(*holdup_component) : nullptr;
      const ComponentProperties* holdup_curve = holdup_component ? FindComponentProperties(*holdup_component) : nullptr;
      const std::string* film_component = state.HasWallFilm() ? &state.WallFilmComponent() : nullptr;
      const LiquidProperties* film_liquid = film_component ? FindLiquidProperties(*film_component) : nullptr;
      const ComponentProperties* film_curve = film_component ? FindComponentProperties(*film_component) : nullptr;

      for (int i = 1; i < N - 1; ++i) {
        const double V = dv.volume[i];
        const bool is_void = dv.IsVoidCell(i);
        // Energy sources (UpdateTemperature / UpdateFluidTemperature: Qe dV).
        add(KpiQuadratureLayout::kHeater, dv.energy_source_power[i] * V);
        // Internal exchanger, bed cells (the wall_gas_share split under LTNE).
        if (ua > 0.0 && !is_void) {
          const double dT = ltne ? dv.wall_gas_share[i] * (T_m - T[i]) + (1.0 - dv.wall_gas_share[i]) * (T_m - Ts[i]) : T_m - T[i];
          add(KpiQuadratureLayout::kExchanger, ua * V * dT);
        }
        // Outer face of the wall (UpdateWallTemperature's flux_o times V_w).
        const double den = detail::DenomFloor(dv.de[i] * dv.de[i] - dv.di[i] * dv.di[i], constants::kMinDenomWallArea);
        const double Vw = V * WallVolumeRatio(dv, i);
        const double outer = Vw * 4 * dv.de[i] * ho[i] * (T_outer - Tw[i]) / den;
        add(medium ? KpiQuadratureLayout::kJacket : KpiQuadratureLayout::kAmbient, outer);

        // Heat of adsorption, the model's own source (the logged component
        // energy source: sum_k heat rho_b,k J), and the sensible enthalpy the
        // transferred moles carry: they leave the gas at its temperature and
        // join the adsorbed phase at the solid temperature.
        double heat = 0.0, transfer = 0.0;
        for (const auto& c : fluid.components_) {
          const auto se = state.component_energy_source.find(c);
          const auto sm = state.component_mass_source.find(c);
          if (se != state.component_energy_source.end() && i < static_cast<int>(se->second.var.size()))
            heat += se->second.var[i];
          if (sm != state.component_mass_source.end() && i < static_cast<int>(sm->second.var.size())) {
            const double rate = sm->second.var[i];
            if (rate != 0.0)
              transfer += rate * (AdsorbedEnthalpy(fluid, c, Ts[i])
                                  - fluid.FluidMolarEnthalpyChange(c, kEnergyReferenceTemperature, T[i]));
            // A real gas: the moles leave the gas with h_bar_c = h^ig + h_bar_c^R.
            if (rate != 0.0 && state.IsRealGas()) {
              const auto at = std::find(fluid.components_.begin(), fluid.components_.end(), c);
              transfer -= rate * state.real_gas_fields.h_bar_R[static_cast<size_t>(at - fluid.components_.begin())][i];
            }
          }
        }
        add(KpiQuadratureLayout::kAdsorptionHeat, heat * V);
        out[layout.Column(KpiQuadratureLayout::kAdsorptionTransfer)] += transfer * V;

        // Condensation on the solid: UpdateTemperature (LTE, Dh_v(T) dL/dt) or
        // UpdateSolidTemperature (LTNE, [Dh_v(Ts) + int_Ts^T Cp_v] dL/dt).
        double latent = 0.0, latent_transfer = 0.0;
        if (holdup_liquid && !is_void) {
          const double dL = state.liquid_holdup.ddt_var[i];
          double h = LatentHeat(holdup_curve, Ts[i]);
          if (ltne) h += fluid.MolarEnthalpyChange(*holdup_component, Ts[i], T[i]);
          latent += h * dL * V;
          latent_transfer += dL * V * (LiquidEnthalpy(*holdup_liquid, Ts[i])
                                       - fluid.MolarEnthalpyChange(*holdup_component, kEnergyReferenceTemperature, T[i]));
        }
        // Condensation on the wall: [Dh_v(T_w) + int_Tw^T Cp_v] dL_w/dt over
        // the inner wall area A_w = 4 V / d_i.
        if (film_liquid) {
          const double Aw = dv.WithWallFactor(4.0 * V / dv.di[i], i);
          const double dL = state.wall_liquid_film.ddt_var[i];
          const double h = LatentHeat(film_curve, Tw[i]) + fluid.MolarEnthalpyChange(*film_component, Tw[i], T[i]);
          latent += Aw * h * dL;
          latent_transfer += Aw * dL * (LiquidEnthalpy(*film_liquid, Tw[i])
                                        - fluid.MolarEnthalpyChange(*film_component, kEnergyReferenceTemperature, T[i]));
        }
        add(KpiQuadratureLayout::kLatentHeat, latent);
        out[layout.Column(KpiQuadratureLayout::kLatentTransfer)] += latent_transfer;
      }

      // Conduction into the wall through its end faces (the wall balance's
      // ghost-cell flux at cells 1 and N - 2: zero for the zero-flux end
      // condition, the flux to the held temperature for the fixed one).
      const auto& kw = dv.kw;
      const auto& dx = dv.cell_width;
      const int a = 1, b = N - 2;
      const double end_a = dv.volume[a] * WallVolumeRatio(dv, a) * kw[a] * (Tw[0] - Tw[a]) / (dx[a] * dx[a]);
      const double end_b = dv.volume[b] * WallVolumeRatio(dv, b) * kw[b] * (Tw[N - 1] - Tw[b]) / (dx[b] * dx[b]);
      const double ends = dv.uniform_area ? end_a + end_b
                                          : dv.wall_ratio_bottom[a] * end_a + dv.wall_ratio_top[b] * end_b;
      add(KpiQuadratureLayout::kWallEnds, ends);
    }
  }

  namespace {
    // The degradation block's integrands at the current state
    // (DegradationQuadratureLayout): per (adsorbent, target) and cell the sum
    // of the target's mechanism rates at the activity the run holds, per
    // mechanism the solid-mass-weighted bed mean of its rate.
    void EvaluateDegradationIntegrands(const UserData& user_data, const Equations& equations,
                                       const DegradationQuadratureLayout& layout,
                                       double* out) {
      if (layout.Empty()) return;
      const auto& state = equations;
      const auto& dv = state.domain_vectors;
      const auto& fluid = user_data.fluid;
      const bool ltne = user_data.bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL;
      const auto& Ts = ltne && !state.solid_temperature.var.empty() ? state.solid_temperature.var
                                                                    : state.fluid_temperature.var;
      const auto& P = state.pressure.var;
      const int N = std::min<int>(layout.n_cells, static_cast<int>(P.size()));

      static thread_local std::map<std::string, double> y, q;
      static thread_local std::vector<std::pair<double*, const std::vector<double>*>> y_slots, q_slots;
      y_slots.clear();
      y.clear();
      for (const auto& c : fluid.components_) {
        const auto it = state.mole_fraction.find(c);
        if (it == state.mole_fraction.end()) continue;
        y_slots.emplace_back(&y[c], &it->second.var);
      }

      std::size_t prev_ads = static_cast<std::size_t>(-1);
      const Adsorbent* ads = nullptr;
      std::vector<double> mass;
      double total_mass = 0.0;
      // One pass per adsorbent: the mechanism blocks of that adsorbent follow
      // its targets' blocks in the same loop over cells.
      for (std::size_t ti = 0; ti < layout.targets.size(); ++ti) {
        const auto& tb = layout.targets[ti];
        if (tb.adsorbent == prev_ads) continue;  // done with this adsorbent's targets below
        prev_ads = tb.adsorbent;
        ads = &user_data.adsorbent_directory.Get(tb.adsorbent);
        const AdsorptionSource& src = ads->adsorption_source_;
        const Degradation& deg = ads->degradation_;
        mass = CellMasses(equations.domain_vectors, static_cast<int>(equations.pressure.var.size()), tb.adsorbent);
        total_mass = 0.0;
        for (double m : mass) total_mass += m;

        q_slots.clear();
        q.clear();
        const auto loads = state.ads_concentration.find(tb.adsorbent);
        if (loads != state.ads_concentration.end())
          for (const auto& [c, eq] : loads->second) q_slots.emplace_back(&q[c], &eq.var);

        ReactionState rs;
        rs.y = &y;
        rs.q = &q;
        rs.eos = &state.equation_of_state;
        rs.registry = &user_data.variable_registry;
        for (int n = 1; n < N - 1; ++n) {
          if (!(mass[n] > 0.0)) continue;
          rs.T = Ts[n];
          rs.P = P[n];
          for (auto& [slot, v] : y_slots) *slot = (*v)[n];
          for (auto& [slot, v] : q_slots) *slot = n < static_cast<int>(v->size()) ? (*v)[n] : 0.0;
          // Each target of this adsorbent, then each mechanism.
          for (std::size_t tj = ti; tj < layout.targets.size() && layout.targets[tj].adsorbent == tb.adsorbent; ++tj) {
            const auto& t = layout.targets[tj];
            out[t.offset + n] = 0.0;
          }
          for (const auto& mb : layout.mechanisms) {
            if (mb.adsorbent != tb.adsorbent) continue;
            const DegradationMechanism& m = deg.mechanisms_[mb.mechanism_index];
            const double r = m.Rate(rs, src.Activity(state.Run(), tb.adsorbent, m.target_, n));
            for (std::size_t tj = ti; tj < layout.targets.size() && layout.targets[tj].adsorbent == tb.adsorbent; ++tj)
              if (layout.targets[tj].target == m.target_) out[layout.targets[tj].offset + n] += r;
            if (total_mass > 0.0) out[mb.offset] += mass[n] / total_mass * r;
          }
        }
      }
    }
  }

  double InletHeaterDuty(const Fluid& fluid, const Equations& equations, const EndpointSample& sample,
                         BoundaryLocation location) {
    const double T_in = sample.heater_inlet_temperature, T_out = sample.heater_outlet_temperature;
    if (!(T_in > 0.0)) return 0.0;
    const double sign = location == BoundaryLocation::BOTTOM ? 1.0 : -1.0;
    if (!(sign * sample.molar_flow > 0.0)) return 0.0;
    const auto h_in = EndpointResidualEnthalpies(equations, sample.pressure, T_in, sample.component_molar_flow);
    const auto h_out = EndpointResidualEnthalpies(equations, sample.pressure, T_out, sample.component_molar_flow);
    const bool residual = !h_in.empty() && !h_out.empty();
    double duty = 0.0;
    for (size_t c = 0; c < fluid.components_.size(); ++c) {
      const auto it = sample.component_molar_flow.find(fluid.components_[c]);
      if (it == sample.component_molar_flow.end()) continue;
      double dh = fluid.FluidMolarEnthalpyChange(fluid.components_[c], T_in, T_out);
      if (residual) dh += h_out[c] - h_in[c];
      duty += sign * it->second * dh;
    }
    return duty;
  }

  void EvaluateKpiQuadratureIntegrands(UserData& user_data, Equations& equations, double t_relative,
                                       const KpiQuadratureLayout& layout, double* out) {
    const int size = layout.Size();
    std::fill(out, out + size, 0.0);
    auto& state = equations;
    const auto& components = user_data.fluid.components_;
    const int nc = layout.n_components;

    // Species flux through the two bed faces as the species balance sees it:
    // the face molar flow times the face mole fraction (the convective flux
    // alone; no dispersion crosses a bed face).
    const auto& n_face = state.molar_flow_rate.var;
    if (!n_face.empty()) {
      const size_t top = n_face.size() - 1;
      for (int c = 0; c < nc; ++c) {
        const auto it = state.mole_fraction_face.find(components[c]);
        if (it == state.mole_fraction_face.end() || it->second.var.size() != n_face.size()) continue;
        const auto& y_face = it->second.var;
        out[layout.Face(0, c)] = n_face[0] * y_face[0];
        out[layout.Face(1, c)] = -n_face[top] * y_face[top];
      }
    }

    // The energy closure's heat and conversion terms.
    EvaluateColumnIntegrands(user_data, equations, t_relative, layout, out);
    // Sorbent degradation (an empty block without mechanisms).
    if (!layout.degradation.Empty())
      EvaluateDegradationIntegrands(user_data, equations, layout.degradation, out + layout.DegradationStart());

    // Endpoints of the current step, as the stream log samples them.
    // CurrentStep is the step the residual applies (Equations only hands out
    // a const pointer; sampling evaluates its flow laws, as logging does).
    Step* step = const_cast<Step*>(state.CurrentStep());
    if (!step) return;
    static thread_local std::vector<EndpointSample> samples;
    samples.clear();
    step->SampleEndpoints(state, t_relative, samples);
    static thread_local std::vector<Step::LoggedEndpoint> endpoints;
    endpoints = step->LoggedEndpoints(state.Run());
    const int n_ep = std::min<int>(static_cast<int>(samples.size()), layout.max_endpoints);
    for (int k = 0; k < n_ep; ++k) {
      const EndpointSample& s = samples[k];
      const double sign = (endpoints[k].location == BoundaryLocation::BOTTOM) ? 1.0 : -1.0;
      double* b = out + layout.Block(k);
      const double entering = sign * s.molar_flow;
      b[KpiQuadratureLayout::In()] = std::max(entering, 0.0);
      b[KpiQuadratureLayout::Out()] = std::max(-entering, 0.0);
      for (int c = 0; c < nc; ++c) {
        const auto it = s.component_molar_flow.find(components[c]);
        const double e = (it == s.component_molar_flow.end()) ? 0.0 : sign * it->second;
        b[layout.ComponentIn(c)] = std::max(e, 0.0);
        b[layout.ComponentOut(c)] = std::max(-e, 0.0);
      }
      b[layout.Energy()] = s.power;
      b[layout.AbsMoles()] = std::abs(s.molar_flow);
      b[layout.TemperatureMoles()] = s.temperature * std::abs(s.molar_flow);
      // Enthalpy the endpoint carries, sum_c n_c (h_c(T) - h_c(T_ref)) at the
      // stream-side temperature, with the energy balance's C_p (a real gas
      // adds h_bar_c^R at the endpoint's T, P and composition).
      const std::vector<double> h_R = EndpointResidualEnthalpies(equations, s.pressure, s.temperature,
                                                                 s.component_molar_flow);
      for (int c = 0; c < nc; ++c) {
        const auto it = s.component_molar_flow.find(components[c]);
        if (it == s.component_molar_flow.end()) continue;
        const double e = sign * it->second;
        if (e == 0.0) continue;
        double h = user_data.fluid.FluidMolarEnthalpyChange(components[c], kEnergyReferenceTemperature, s.temperature);
        if (!h_R.empty()) h += h_R[c];
        b[layout.EnthalpyIn()] += std::max(e, 0.0) * h;
        b[layout.EnthalpyOut()] += std::max(-e, 0.0) * h;
        b[layout.EnthalpyAbs()] += std::abs(e * h);
      }
      const double heater = InletHeaterDuty(user_data.fluid, equations, s, endpoints[k].location);
      b[layout.HeaterIn()] = std::max(heater, 0.0);
      b[layout.HeaterOut()] = std::max(-heater, 0.0);
    }
  }

  std::vector<double> ColumnInventory(const UserData& user_data, const Equations& equations) {
    const auto& state = equations;
    const auto& components = user_data.fluid.components_;
    const auto& dv = state.domain_vectors;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    const double R = constants::kIdealGasConstant;
    std::vector<double> inventory(components.size(), 0.0);
    const int N = static_cast<int>(P.size());
    for (size_t c = 0; c < components.size(); ++c) {
      const auto y_it = state.mole_fraction.find(components[c]);
      if (y_it == state.mole_fraction.end()) continue;
      const auto& y = y_it->second.var;
      const std::vector<double>* film =
          state.HasWallFilm() && state.WallFilmComponent() == components[c] ? &state.wall_liquid_film.var : nullptr;
      const std::vector<double>* holdup = state.HasLiquidHoldup() && state.LiquidHoldupComponent() == components[c]
                                              ? &state.liquid_holdup.var : nullptr;
      double total = 0.0;
      for (int n = 1; n < N - 1; ++n) {  // interior cells; 0 and N-1 are ghosts
        double amount = state.IsLiquid()    ? dv.et[n] * state.equation_of_state.ConcentrationOf(P[n], T[n], y[n])
                        : state.IsRealGas() ? dv.et[n] * y[n] * state.concentration.var[n]  // the real c_i = y_i C
                                            : dv.et[n] * y[n] * P[n] / (R * T[n]);
        if (n < static_cast<int>(dv.cell_adsorbents.size())) {
          for (const auto& ca : dv.cell_adsorbents[n]) {
            const auto ads = state.ads_concentration.find(ca.id);
            if (ads == state.ads_concentration.end()) continue;
            const auto q = ads->second.find(components[c]);
            if (q == ads->second.end()) continue;
            amount += ca.bulk_density * q->second.var[n];
          }
        }
        // The wall liquid film of the condensing component: A_w L_w, with
        // A_w = 4 V / d_i the inner wall area of the cell.
        if (film && n < static_cast<int>(film->size())) amount += dv.WithWallFactor(4.0 * (*film)[n] / dv.di[n], n);
        // The liquid hold-up on the solid, already per bed volume (0 in void cells).
        if (holdup && n < static_cast<int>(holdup->size()) && !dv.IsVoidCell(n)) amount += (*holdup)[n];
        total += dv.volume[n] * amount;
      }
      inventory[c] = total;
    }
    return inventory;
  }

  double ColumnEnergy::Magnitude() const {
    return std::abs(gas) + std::abs(solid) + std::abs(adsorbed) + std::abs(wall) + std::abs(holdup) + std::abs(film);
  }

  ColumnEnergy ColumnStoredEnergy(const UserData& user_data, const Equations& equations) {
    ColumnEnergy e;
    const auto& state = equations;
    if (state.IsIsothermal() || state.HasReactions()) return e;
    const auto& fluid = user_data.fluid;
    const auto& components = fluid.components_;
    const auto& dv = state.domain_vectors;
    const auto& P = state.pressure.var;
    const auto& T = state.fluid_temperature.var;
    const bool ltne = user_data.bed.equations_.thermal_equilibrium_mode_ == ThermalEquilibriumMode::NON_LOCAL;
    const auto& Ts = ltne ? state.solid_temperature.var : T;
    const auto& Tw = state.wall_temperature.var;
    const double R = constants::kIdealGasConstant;
    const double Tref = kEnergyReferenceTemperature;
    const int N = static_cast<int>(P.size());

    std::vector<const std::vector<double>*> y(components.size(), nullptr);
    for (size_t c = 0; c < components.size(); ++c) {
      const auto it = state.mole_fraction.find(components[c]);
      if (it != state.mole_fraction.end()) y[c] = &it->second.var;
    }
    const LiquidProperties* holdup_liquid =
        state.HasLiquidHoldup() ? FindLiquidProperties(state.LiquidHoldupComponent()) : nullptr;
    const LiquidProperties* film_liquid = state.HasWallFilm() ? FindLiquidProperties(state.WallFilmComponent()) : nullptr;

    for (int n = 1; n < N - 1; ++n) {  // interior cells; 0 and N-1 are ghosts
      const double V = dv.volume[n];
      double h_gas = 0.0;
      for (size_t c = 0; c < components.size(); ++c) {
        if (!y[c]) continue;
        h_gas += (*y[c])[n] * fluid.FluidMolarEnthalpyChange(components[c], Tref, T[n]);
      }
      if (state.IsLiquid()) {
        // A liquid: u = h - P v with the exact enthalpy of the weakly
        // compressible EOS, v = v0 [1 + aP (T - T0) - bT (P - P0)]:
        //   (dh/dP)_T = v - T (dv/dT)_P = v0 [1 - aP T0 - bT (P - P0)],
        //   h = int C_p dT + v0 [(1 - aP T0)(P - P0) - bT (P - P0)^2 / 2],
        // so dh - v dP = C_p dT - aP v0 T dP: the temperature-form balance
        // with its aP T pressure work (ApplyPressureWork) conserves C u
        // exactly, not only to first order in aP (T - T0) and bT (P - P0).
        const WeaklyCompressibleLiquidEOS& eos = state.equation_of_state.liquid_eos;
        const double C = eos.Concentration(P[n], T[n]);
        const double dP = P[n] - eos.P0;
        const double h_pressure = eos.v0 * ((1.0 - eos.aP * eos.T0) * dP - 0.5 * eos.bT * dP * dP);
        e.gas += V * dv.et[n] * (C * (h_gas + h_pressure) - P[n]);
      } else if (state.IsRealGas()) {
        // A real gas: U_g = C h~ - P with h~ = h^ig + h^R, the residual
        // enthalpy of the cell's state (RealGasFields) and the unknown C.
        const double C = state.concentration.var[n];
        e.gas += V * dv.et[n] * (C * (h_gas + state.real_gas_fields.h_R[n]) - P[n]);
      } else {
        e.gas += V * dv.et[n] * (P[n] / (R * T[n]) * h_gas - P[n]);
      }
      if (!dv.IsVoidCell(n)) {
        e.solid += V * dv.bulk_density[n] * dv.Cps[n] * (Ts[n] - Tref);
        if (n < static_cast<int>(dv.cell_adsorbents.size())) {
          for (const auto& ca : dv.cell_adsorbents[n]) {
            const auto ads = state.ads_concentration.find(ca.id);
            if (ads == state.ads_concentration.end()) continue;
            for (const auto& c : components) {
              const auto q = ads->second.find(c);
              if (q == ads->second.end()) continue;
              e.adsorbed += V * ca.bulk_density * q->second.var[n] * AdsorbedEnthalpy(fluid, c, Ts[n]);
            }
          }
        }
        if (holdup_liquid) e.holdup += V * state.liquid_holdup.var[n] * LiquidEnthalpy(*holdup_liquid, Ts[n]);
      }
      e.wall += V * WallVolumeRatio(dv, n) * dv.rho_w[n] * dv.Cpw[n] * (Tw[n] - Tref);
      if (film_liquid) e.film += dv.WithWallFactor(4.0 * V / dv.di[n], n) * state.wall_liquid_film.var[n] * LiquidEnthalpy(*film_liquid, Tw[n]);
    }
    e.valid = std::isfinite(e.Total());
    return e;
  }

  namespace {
    double Sum(const std::vector<double>& v) {
      double s = 0.0;
      for (double x : v) s += x;
      return s;
    }
  }

  double StepBalance::TotalInventoryChange() const { return Sum(inventory_end) - Sum(inventory_start); }
  double StepBalance::TotalEndpointNetIn() const { return Sum(endpoint_in) - Sum(endpoint_out); }
  double StepBalance::TotalFaceNetIn() const { return Sum(face_in_bottom) + Sum(face_in_top); }
  double StepBalance::TotalThroughput() const { return Sum(endpoint_in) + Sum(endpoint_out); }

  double StepBalance::RelativeEndpointDiscrepancy() const {
    const double scale = std::max(std::abs(TotalInventoryChange()), TotalThroughput());
    return scale > 0.0 ? EndpointDiscrepancy() / scale : 0.0;
  }

  void DistributeKpiQuadratures(Step& step, State& run, const KpiQuadratureLayout& layout,
                                const std::vector<std::string>& components,
                                const std::vector<double>& q, bool valid, StepBalance& balance) {
    const int nc = layout.n_components;
    balance.components = components;
    balance.face_in_bottom.assign(nc, 0.0);
    balance.face_in_top.assign(nc, 0.0);
    balance.endpoint_in.assign(nc, 0.0);
    balance.endpoint_out.assign(nc, 0.0);
    balance.open_ends = step.NumberOfOpenEnds();
    balance.enthalpy_in = balance.enthalpy_out = balance.enthalpy_abs = 0.0;
    valid = valid && static_cast<int>(q.size()) == layout.Size();
    const auto endpoints = step.LoggedEndpoints(run);
    for (int k = 0; k < static_cast<int>(endpoints.size()); ++k) {
      EndpointIntegrals ints;
      if (valid && k < layout.max_endpoints) {
        const double* b = q.data() + layout.Block(k);
        ints.valid = true;
        ints.moles_in = b[KpiQuadratureLayout::In()];
        ints.moles_out = b[KpiQuadratureLayout::Out()];
        for (int c = 0; c < nc; ++c) {
          ints.component_in[components[c]] = b[layout.ComponentIn(c)];
          ints.component_out[components[c]] = b[layout.ComponentOut(c)];
          balance.endpoint_in[c] += b[layout.ComponentIn(c)];
          balance.endpoint_out[c] += b[layout.ComponentOut(c)];
        }
        ints.energy = b[layout.Energy()];
        ints.abs_axial_moles = b[layout.AbsMoles()];
        ints.temperature_weighted_moles = b[layout.TemperatureMoles()];
        ints.heater_heat_in = b[layout.HeaterIn()];
        ints.heater_heat_out = b[layout.HeaterOut()];
        balance.enthalpy_in += b[layout.EnthalpyIn()];
        balance.enthalpy_out += b[layout.EnthalpyOut()];
        balance.enthalpy_abs += b[layout.EnthalpyAbs()];
      }
      endpoints[k].data->integrals_ = std::move(ints);
    }
    balance.column.clear();
    if (valid) {
      for (int c = 0; c < nc; ++c) {
        balance.face_in_bottom[c] = q[layout.Face(0, c)];
        balance.face_in_top[c] = q[layout.Face(1, c)];
      }
      balance.column.assign(q.begin() + layout.Column(0), q.begin() + layout.Column(KpiQuadratureLayout::kColumnTerms));
      balance.degradation.assign(q.begin() + layout.DegradationStart(), q.begin() + layout.Size());
    }
    balance.valid = valid && balance.inventory_start.size() == static_cast<size_t>(nc)
                    && balance.inventory_end.size() == static_cast<size_t>(nc);
  }

  void RecordStepEnergy(const UserData& user_data, const Equations& equations, Step& step, ColumnEnergy energy_start,
                        StepBalance& balance) {
    balance.energy_start = std::move(energy_start);
    balance.energy_end = ColumnStoredEnergy(user_data, equations);
    // The trapezoid over each logged endpoint's samples of
    // sum_c n_c (h_c(T) - h_c(T_ref)), entering and leaving.
    const auto& fluid = user_data.fluid;
    double in = 0.0, out = 0.0, gross = 0.0;
    bool ok = true;
    for (const auto& ep : step.LoggedEndpoints(equations.Run())) {
      const StreamData& d = *ep.data;
      const auto& t = d.time_series_;
      if (d.temperature_boundary_.size() != t.size()) { ok = false; break; }
      const double sign = ep.location == BoundaryLocation::BOTTOM ? 1.0 : -1.0;
      for (const auto& c : fluid.components_) {
        const auto it = d.component_molar_flow_.find(c);
        if (it == d.component_molar_flow_.end()) continue;
        const auto& n = it->second;
        if (n.size() != t.size()) { ok = false; break; }
        auto rates = [&](size_t j, double& r_in, double& r_out, double& r_abs) {
          const double e = sign * n[j];
          double h = fluid.FluidMolarEnthalpyChange(c, kEnergyReferenceTemperature, d.temperature_boundary_[j]);
          if (equations.IsRealGas() && j < d.pressure_boundary_.size()) {
            std::unordered_map<std::string, double> flows;
            for (const auto& [k, series] : d.component_molar_flow_)
              if (j < series.size()) flows[k] = series[j];
            const auto h_R =
              EndpointResidualEnthalpies(equations, d.pressure_boundary_[j], d.temperature_boundary_[j], flows);
            const auto at = std::find(fluid.components_.begin(), fluid.components_.end(), c);
            if (!h_R.empty()) h += h_R[static_cast<size_t>(at - fluid.components_.begin())];
          }
          r_in = std::max(e, 0.0) * h;
          r_out = std::max(-e, 0.0) * h;
          r_abs = std::abs(e * h);
        };
        for (size_t j = 1; j < t.size(); ++j) {
          double a_in, a_out, a_abs, b_in, b_out, b_abs;
          rates(j - 1, a_in, a_out, a_abs);
          rates(j, b_in, b_out, b_abs);
          const double dt = t[j] - t[j - 1];
          in += 0.5 * dt * (a_in + b_in);
          out += 0.5 * dt * (a_out + b_out);
          gross += 0.5 * dt * (a_abs + b_abs);
        }
      }
      if (!ok) break;
    }
    balance.trapezoid_enthalpy_valid = ok && std::isfinite(in) && std::isfinite(out);
    balance.trapezoid_enthalpy_in = in;
    balance.trapezoid_enthalpy_out = out;
    balance.trapezoid_enthalpy_abs = gross;
  }

}  // namespace adsim
