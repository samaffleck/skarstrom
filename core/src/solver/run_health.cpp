/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/run_health.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/component_properties.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/objects/reaction.h"
#include "adsim/objects/user_data.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/log.h"

#include <cmath>
#include <iomanip>
#include <sstream>

namespace adsim {

  namespace {

    using T = RunHealthThresholds;

    std::string Num(double v, int precision = 3) {
      std::ostringstream ss;
      ss << std::setprecision(precision) << v;
      return ss.str();
    }

    std::string SchemeName(AdvectionScheme s) {
      switch (s) {
        case AdvectionScheme::Upwind: return "upwind";
        case AdvectionScheme::WENO:   return "weno";
        case AdvectionScheme::VanLeer: return "van_leer";
        case AdvectionScheme::WENOScaled: return "weno_scaled";
      }
      return "?";
    }

    std::string StepName(const UserData& data, int step) {
      const auto& steps = data.cycle.step_list_;
      return (step >= 0 && step < static_cast<int>(steps.size())) ? steps[step].step_name_ : std::string{};
    }

    int TotalCells(const UserData& data) {
      int n = 0;
      for (const auto& layer : data.bed.layers_.layers_) n += layer.domain_.n_cells;
      return n;
    }

    bool Enabled(const WarningSettings& on, RunHealthCheck check) {
      switch (check) {
        case RunHealthCheck::MoleFractionSum:  return on.mole_fraction_sum;
        case RunHealthCheck::MassBalanceStuck: return on.mass_balance_stuck;
        case RunHealthCheck::StepRetries:      return on.step_retries;
        case RunHealthCheck::ReactionStiff:    return on.reaction_stiff;
        case RunHealthCheck::Supersaturation:  return on.supersaturation;
        case RunHealthCheck::LiquidHoldup:     return on.liquid_holdup;
        case RunHealthCheck::EnergyBalance:    return on.energy_balance;
        case RunHealthCheck::EndPressureNotReached: return on.end_pressure_not_reached;
      }
      return true;
    }

    // Largest |sum y - 1| of one logged cycle over the column's cells (packed
    // and void, no ghosts) and the step it is in.
    void MoleFractionSum(const EquationLog& log, int cycle, RunHealthCycle& out) {
      const auto& sim_log = log.GetSimulationLog();
      const auto it = sim_log.find(cycle);
      if (it == sim_log.end()) return;
      const auto& dom = log.GetDomain();
      std::vector<int> cells = dom.bed_cell_indices;
      if (dom.bottom_void_cell_index > 0) cells.push_back(dom.bottom_void_cell_index);
      if (dom.top_void_cell_index > 0) cells.push_back(dom.top_void_cell_index);
      double worst = std::numeric_limits<double>::quiet_NaN();
      for (const auto& [step, entry] : it->second) {
        const auto v = entry.variables.find(VariableType::TOTAL_MOLE_FRACTION);
        if (v == entry.variables.end()) continue;
        for (const auto& row : v->second.values)
          for (int i : cells) {
            if (i < 0 || i >= static_cast<int>(row.size())) continue;
            const double e = std::abs(row[i] - 1.0);
            if (!std::isfinite(e)) continue;
            if (std::isnan(worst) || e > worst) { worst = e; out.mole_fraction_sum_step = step; }
          }
      }
      out.mole_fraction_sum_error = worst;
    }

    // The saturation curve of a component (null when it has none).
    const ComponentProperties* SaturationCurve(const std::string& component) {
      const ComponentProperties* c = FindComponentProperties(component);
      return c && c->p_sat.valid ? c : nullptr;
    }

    // p / p_sat(T) on a curve; NaN at or above T_c (nothing condenses) and for
    // a temperature that is not positive. Below 0.75 T_triple the curve is
    // held at its value there, as SaturationPressure does.
    double RelativeSaturationOn(const ComponentProperties& curve, double p, double T) {
      if (!(T > 0.0) || T >= curve.T_critical) return std::numeric_limits<double>::quiet_NaN();
      const double p_sat = curve.p_sat.Evaluate(std::max(T, 0.75 * curve.T_triple));
      return p_sat > 0.0 ? p / p_sat : std::numeric_limits<double>::quiet_NaN();
    }

    // SUPERSATURATION: the largest relative saturation of one cycle at the
    // gas temperature (wall = false) or at the wall temperature, and where.
    struct SaturationPeak {
      double value = std::numeric_limits<double>::quiet_NaN();
      std::string component;
      int step = -1;
      int cell = -1;
      double time = 0.0;        // [s] since the step start
      double temperature = 0.0; // [K] the temperature p_sat was taken at
      double partial_pressure = 0.0;  // [Pa]
    };

    // Condensation is modelled for a component when the liquid hold-up on the
    // solid or the wall film is on for it (Fluid::holdup_, Fluid::wall_film_).
    bool CondensationModelled(const Fluid& fluid, const std::string& component) {
      return fluid.holdup_.Enabled(component) || fluid.wall_film_.Enabled(component);
    }

    // The SUPERSATURATION measures of one logged cycle. gas and wall take
    // every condensable component (the reported measures); warn_gas and
    // warn_wall only those whose condensation is not modelled (the ones the
    // warning judges at kSupersaturation); step_end the gas measure of the
    // components whose condensation is modelled, at the last logged time of
    // each step (judged at kSupersaturationCondensing).
    struct SaturationPeaks {
      SaturationPeak gas, wall, warn_gas, warn_wall, step_end;
    };

    void Supersaturation(const UserData& data, const EquationLog& log, int cycle, SaturationPeaks& out) {
      // A liquid fluid is not a vapour: no saturation test.
      if (data.fluid.IsLiquid()) return;
      struct Condensable { std::string name; const ComponentProperties* curve; bool modelled; };
      std::vector<Condensable> comps;
      for (const auto& c : data.fluid.components_)
        if (const auto* curve = SaturationCurve(c)) comps.push_back({c, curve, CondensationModelled(data.fluid, c)});
      if (comps.empty()) return;
      const auto& sim_log = log.GetSimulationLog();
      const auto it = sim_log.find(cycle);
      if (it == sim_log.end()) return;
      const auto& dom = log.GetDomain();
      std::vector<int> cells = dom.bed_cell_indices;
      if (dom.bottom_void_cell_index > 0) cells.push_back(dom.bottom_void_cell_index);
      if (dom.top_void_cell_index > 0) cells.push_back(dom.top_void_cell_index);
      auto offer = [](SaturationPeak& peak, double S, const std::string& c, int step, int cell, double t, double T,
                      double p) {
        if (!std::isfinite(S) || (!std::isnan(peak.value) && S <= peak.value)) return;
        peak = {S, c, step, cell, t, T, p};
      };
      for (const auto& [step, entry] : it->second) {
        const auto P = entry.variables.find(VariableType::PRESSURE);
        const auto Tg = entry.variables.find(VariableType::TEMPERATURE);
        const auto Tw = entry.variables.find(VariableType::WALL_TEMPERATURE);
        if (P == entry.variables.end() || Tg == entry.variables.end()) continue;
        const bool has_wall = Tw != entry.variables.end();
        const auto& times = entry.step_data.times;
        for (const auto& c : comps) {
          const auto ci = entry.component_variables.find(c.name);
          if (ci == entry.component_variables.end()) continue;
          const auto yi = ci->second.find(ComponentVariableType::MOLE_FRACTION);
          if (yi == ci->second.end()) continue;
          const auto& Y = yi->second.values;
          const size_t rows = std::min({Y.size(), P->second.values.size(), Tg->second.values.size()});
          for (size_t r = 0; r < rows; ++r) {
            const auto& y = Y[r];
            const auto& p = P->second.values[r];
            const auto& T = Tg->second.values[r];
            const std::vector<double>* T_wall =
                has_wall && r < Tw->second.values.size() ? &Tw->second.values[r] : nullptr;
            const double t = r < times.size() ? times[r] - times.front() : 0.0;  // since the step start
            for (int i : cells) {
              if (i < 0 || i >= static_cast<int>(y.size()) || i >= static_cast<int>(p.size())
                  || i >= static_cast<int>(T.size()))
                continue;
              const double pi = std::max(y[i], 0.0) * p[i];
              const double S_gas = RelativeSaturationOn(*c.curve, pi, T[i]);
              offer(out.gas, S_gas, c.name, step, i, t, T[i], pi);
              if (c.modelled) {
                if (r + 1 == rows) offer(out.step_end, S_gas, c.name, step, i, t, T[i], pi);
              } else {
                offer(out.warn_gas, S_gas, c.name, step, i, t, T[i], pi);
              }
              if (T_wall && i < static_cast<int>(T_wall->size())) {
                const double S_wall = RelativeSaturationOn(*c.curve, pi, (*T_wall)[i]);
                offer(out.wall, S_wall, c.name, step, i, t, (*T_wall)[i], pi);
                if (!c.modelled) offer(out.warn_wall, S_wall, c.name, step, i, t, (*T_wall)[i], pi);
              }
            }
          }
        }
      }
    }

    // SUPERSATURATION with a cubic EOS: the gas past the vapour branch of the
    // cubic. The balances keep the vapour root (CubicEOS: the largest real
    // root, never the minimum-Gibbs one), so a cell whose liquid root has the
    // lower Gibbs energy holds a metastable vapour (value: g_vapour -
    // g_liquid = (G_vap - G_liq) / (n R T) > 0), and one with no vapour root
    // has left the mechanically stable branch (value: +inf).
    struct RealGasPhasePeak {
      double value = std::numeric_limits<double>::quiet_NaN();
      int step = -1;
      int cell = -1;
      double time = 0.0;         // [s] since the step start
      double temperature = 0.0;  // [K]
      double pressure = 0.0;     // [Pa]
    };

    void RealGasPhase(const EquationLog& log, int cycle, RealGasPhasePeak& out) {
      const FluidEquationOfState& eos = log.GetEquationOfState();
      if (!eos.real_gas) return;
      const auto& sim_log = log.GetSimulationLog();
      const auto it = sim_log.find(cycle);
      if (it == sim_log.end()) return;
      const auto& dom = log.GetDomain();
      std::vector<int> cells = dom.bed_cell_indices;
      if (dom.bottom_void_cell_index > 0) cells.push_back(dom.bottom_void_cell_index);
      if (dom.top_void_cell_index > 0) cells.push_back(dom.top_void_cell_index);
      const size_t nc = eos.components.size();
      for (const auto& [step, entry] : it->second) {
        const auto P = entry.variables.find(VariableType::PRESSURE);
        const auto Tg = entry.variables.find(VariableType::TEMPERATURE);
        if (P == entry.variables.end() || Tg == entry.variables.end()) continue;
        std::vector<const std::vector<Var1D>*> Y(nc, nullptr);
        bool complete = true;
        for (size_t k = 0; k < nc; ++k) {
          const auto ci = entry.component_variables.find(eos.components[k]);
          if (ci == entry.component_variables.end()) { complete = false; break; }
          const auto yi = ci->second.find(ComponentVariableType::MOLE_FRACTION);
          if (yi == ci->second.end()) { complete = false; break; }
          Y[k] = &yi->second.values;
        }
        if (!complete) continue;
        const auto& times = entry.step_data.times;
        const size_t rows = std::min(P->second.values.size(), Tg->second.values.size());
        std::array<double, CubicEOS::kMaxComponents> y{}, y_hat{};
        for (size_t r = 0; r < rows; ++r) {
          const auto& p = P->second.values[r];
          const auto& T = Tg->second.values[r];
          const double t = r < times.size() ? times[r] - times.front() : 0.0;
          for (int i : cells) {
            if (i < 0 || i >= static_cast<int>(p.size()) || i >= static_cast<int>(T.size()) || !(T[i] > 0.0)
                || !(p[i] > 0.0))
              continue;
            bool row_ok = true;
            for (size_t k = 0; k < nc; ++k) {
              if (r >= Y[k]->size() || i >= static_cast<int>((*Y[k])[r].size())) { row_ok = false; break; }
              y[k] = (*Y[k])[r][i];
            }
            if (!row_ok) continue;
            NormaliseMoleFractions(y.data(), nc, y_hat.data());
            const CubicPhaseCheck pc = eos.cubic.MetastableVapourCheck(T[i], p[i], eos.cubic.Mix(T[i], y_hat.data()));
            double v = std::numeric_limits<double>::quiet_NaN();
            if (std::isnan(pc.Z_vapour)) v = std::numeric_limits<double>::infinity();
            else if (pc.metastable) v = pc.g_vapour - pc.g_liquid;
            if (std::isnan(v) || (!std::isnan(out.value) && v <= out.value)) continue;
            out = {v, step, i, t, T[i], p[i]};
          }
        }
      }
    }

    // LIQUID_HOLDUP: the largest value of one measure over one cycle, and where.
    struct HoldupPeak {
      double value = std::numeric_limits<double>::quiet_NaN();
      int step = -1;
      int cell = -1;
      double time = 0.0;     // [s] since the step start
      double holdup = 0.0;   // L [mol/m3]
      double limit = 0.0;    // L_max [mol/m3] for (a); rho_L,sat et [mol/m3] for (b)
    };

    // The two LIQUID_HOLDUP measures of one logged cycle (see the header
    // comment), over the packed cells. Nothing without a hold-up.
    void LiquidHoldup(const UserData& data, const EquationLog& log, int cycle, HoldupPeak& ratio,
                      HoldupPeak& volume) {
      const auto& holdup = data.fluid.holdup_;
      if (!holdup.Any()) return;
      const std::string& c = holdup.components.front();
      const LiquidProperties* liquid = FindLiquidProperties(c);
      if (!liquid) return;
      const auto& sim_log = log.GetSimulationLog();
      const auto it = sim_log.find(cycle);
      if (it == sim_log.end()) return;
      const auto& dv = log.GetDomain();  // the run's layout (fixed for the run)
      const std::vector<int>& cells = log.GetDomain().bed_cell_indices;
      const double max_holdup = holdup.max_holdup.Get();
      // Below the hold-up's absolute tolerance the bed is dry (round-off only).
      constexpr double kDry = 1e-6;  // [mol/m3]
      auto offer = [](HoldupPeak& peak, double v, int step, int cell, double t, double L, double limit) {
        if (!std::isfinite(v) || (!std::isnan(peak.value) && v <= peak.value)) return;
        peak = {v, step, cell, t, L, limit};
      };
      for (const auto& [step, entry] : it->second) {
        const auto Lv = entry.variables.find(VariableType::LIQUID_HOLDUP);
        if (Lv == entry.variables.end()) continue;
        auto Tv = entry.variables.find(VariableType::SOLID_TEMPERATURE);
        if (Tv == entry.variables.end()) Tv = entry.variables.find(VariableType::TEMPERATURE);
        if (Tv == entry.variables.end()) continue;
        const std::vector<Var1D>* Q = nullptr;
        if (const auto ci = entry.component_variables.find(c); ci != entry.component_variables.end())
          if (const auto qi = ci->second.find(ComponentVariableType::ADSORBED_CONCENTRATION); qi != ci->second.end())
            Q = &qi->second.values;
        const auto& times = entry.step_data.times;
        const size_t rows = std::min(Lv->second.values.size(), Tv->second.values.size());
        for (size_t r = 0; r < rows; ++r) {
          const auto& L = Lv->second.values[r];
          const auto& T = Tv->second.values[r];
          const Var1D* q = Q && r < Q->size() ? &(*Q)[r] : nullptr;
          const double t = r < times.size() ? times[r] - times.front() : 0.0;
          for (int i : cells) {
            if (i < 0 || i >= static_cast<int>(L.size()) || i >= static_cast<int>(T.size())) continue;
            if (!(L[i] > kDry)) continue;
            const double rho_L = LiquidMolarDensitySat(*liquid, T[i]);
            double limit = max_holdup;
            if (!(limit > 0.0)) {
              // Auto: the pore volume the adsorbed phase does not fill.
              const double qi = q && i < static_cast<int>(q->size()) ? std::max((*q)[i], 0.0) : 0.0;
              limit = std::max((1.0 - dv.eb[i]) * dv.ep[i] * rho_L - dv.adsorbent_bulk_density[i] * qi, 0.0);
            }
            offer(ratio, L[i] / std::max(limit, kDry), step, i, t, L[i], limit);
            if (rho_L > 0.0 && dv.et[i] > 0.0)
              offer(volume, L[i] / rho_L / dv.et[i], step, i, t, L[i], rho_L * dv.et[i]);
          }
        }
      }
    }

    // Height of the centre of cell i above the column's bottom face [m]
    // (ghost cells have no width in the sum).
    double CellHeight(const Equations& equations, int i) {
      const auto& dx = equations.domain_vectors.cell_width;
      if (i <= 0 || i >= static_cast<int>(dx.size())) return std::numeric_limits<double>::quiet_NaN();
      double z = 0.0;
      for (int j = 1; j < i; ++j) z += dx[j];
      return z + 0.5 * dx[i];
    }

    // REACTION_STIFF: which reaction and component of `cell` to name (see the
    // header comment). False when no reaction is active in the cell.
    struct ReactionSuspect {
      std::string reaction, solid, component;
      double y = 0.0;          // the component's smallest mole fraction over the reaction's cells
      int cell = -1;           // where
      double exponent = 0.0;   // its smallest power in the reaction's rate
    };
    bool SuspectReaction(const UserData& data, const Equations& state, int cell, const std::string& error_component,
                         ReactionSuspect& out) {
      if (cell < 0 || cell >= static_cast<int>(state.domain_vectors.cell_adsorbents.size())) return false;
      const auto& here = state.domain_vectors.cell_adsorbents[cell];
      struct Candidate { const Reaction* r; AdsorbentID solid_id; std::string solid; double extent; std::string c; double y, m; };
      std::vector<Candidate> all;
      for (const auto& field : state.reaction_fields) {
        bool present = false;
        for (const auto& ca : here)
          if (ca.id == field->adsorbent) { present = true; break; }
        if (!present) continue;
        const Adsorbent& ads = data.adsorbent_directory.Get(field->adsorbent);
        const Reaction* r = ads.reaction_source_.Find(field->reaction);
        if (!r || !r->rate_) continue;
        const auto& ext = field->extent_rate.var;
        const double extent = cell < static_cast<int>(ext.size()) ? std::abs(ext[cell]) : 0.0;
        for (const auto& c : data.fluid.components_) {
          const double m = r->rate_->MinExponent(c, r->nu_);
          if (!std::isfinite(m) && r->nu_.count(c) == 0) continue;
          auto it = state.mole_fraction.find(c);
          if (it == state.mole_fraction.end() || cell >= static_cast<int>(it->second.var.size())) continue;
          all.push_back({r, field->adsorbent, ads.name_, extent, c, it->second.var[cell], m});
        }
      }
      if (all.empty()) return false;
      // The component: the error's own if a power below 1 involves it, else
      // the smallest mole fraction among the powers below 1, else among all.
      auto pick_component = [&](auto keep) -> std::string {
        const Candidate* best = nullptr;
        for (const auto& k : all)
          if (keep(k) && (!best || k.y < best->y)) best = &k;
        return best ? best->c : std::string{};
      };
      std::string c;
      for (const auto& k : all)
        if (k.c == error_component && k.m < 1.0) c = k.c;
      if (c.empty()) c = pick_component([](const Candidate& k) { return k.m < 1.0; });
      if (c.empty()) c = pick_component([](const Candidate&) { return true; });
      // The reaction: of those involving c, the largest rate in the cell.
      const Candidate* best = nullptr;
      for (const auto& k : all)
        if (k.c == c && (!best || k.extent > best->extent)) best = &k;
      out.reaction = best->r->name_;
      out.solid = best->solid;
      out.component = c;
      out.exponent = best->m;
      // Where it is nearest zero: the smallest mole fraction over the cells
      // that carry the reaction (the front ahead of the largest error).
      out.y = best->y;
      out.cell = cell;
      const AdsorbentID solid_id = best->solid_id;
      const auto& y = state.mole_fraction.at(c).var;
      const auto& cells = state.domain_vectors.cell_adsorbents;
      for (int n = 0; n < static_cast<int>(std::min(y.size(), cells.size())); ++n) {
        bool present = false;
        for (const auto& ca : cells[n])
          if (ca.id == solid_id) { present = true; break; }
        if (present && y[n] < out.y) { out.y = y[n]; out.cell = n; }
      }
      out.y = std::max(out.y, 0.0);  // an iterate can sit a round-off below 0
      return true;
    }

  } // namespace

  const char* RunHealthCode(RunHealthCheck check) {
    return kRunHealthCodeList[static_cast<int>(check)];
  }

  double RelativeSaturation(const std::string& component, double partial_pressure, double T) {
    const ComponentProperties* curve = SaturationCurve(component);
    return curve ? RelativeSaturationOn(*curve, partial_pressure, T) : std::numeric_limits<double>::quiet_NaN();
  }

  void RunHealthMonitor::Begin(const UserData& data) {
    report_ = {};
    end_pressure_misses_ = 0;
    report_.components = data.fluid.components_;
  }

  void RunHealthMonitor::Offer(RunHealthWarning w) {
    w.code = RunHealthCode(w.check);
    for (auto& existing : report_.warnings) {
      if (existing.check != w.check) continue;
      // Ranked by value / threshold: the same order as the value for every
      // check with one threshold, and one scale for LIQUID_HOLDUP's two.
      const auto rank = [](const RunHealthWarning& x) { return x.threshold > 0.0 ? x.value / x.threshold : x.value; };
      if (rank(w) > rank(existing)) existing = std::move(w);
      return;
    }
    report_.warnings.push_back(std::move(w));
  }

  void RunHealthMonitor::OnCycle(const UserData& data, const Equations& equations, const EquationLog& eq_log, const BoundaryLog& b_log,
                                 int cycle, const IntegrationStats& at_start, const IntegrationStats& at_end) {
    RunHealthCycle m;
    m.cycle = cycle;
    MoleFractionSum(eq_log, cycle, m);
    const double change = CyclicSteadyState::EndOfCycleStateChange(eq_log, cycle);
    m.state_change = change >= 0.0 ? change : std::numeric_limits<double>::quiet_NaN();
    for (const auto& c : report_.components) {
      // The reported KPIs' balance: the quadratures, each endpoint falling
      // back to the trapezoid when it has none (KPIIntegration::QUADRATURE).
      m.mass_balance_error.push_back(CycleMassBalanceError(eq_log, b_log, cycle, c));
    }
    SaturationPeaks sat;
    RealGasPhasePeak real_gas_phase;
    if (Enabled(data.settings.warnings_, RunHealthCheck::Supersaturation)) {
      Supersaturation(data, eq_log, cycle, sat);
      RealGasPhase(eq_log, cycle, real_gas_phase);
    }
    m.supersaturation_gas = sat.gas.value;
    m.supersaturation_wall = sat.wall.value;
    m.supersaturation_step_end = sat.step_end.value;
    HoldupPeak holdup_ratio, holdup_volume;
    if (Enabled(data.settings.warnings_, RunHealthCheck::LiquidHoldup))
      LiquidHoldup(data, eq_log, cycle, holdup_ratio, holdup_volume);
    m.liquid_holdup_ratio = holdup_ratio.value;
    m.liquid_volume_fraction = holdup_volume.value;
    m.energy_balance_error = ComputeCycleEnergyBalance(eq_log, b_log, cycle, KPIIntegration::QUADRATURE).error;
    m.steps = at_end.num_steps - at_start.num_steps;
    m.rejected = (at_end.num_err_test_fails - at_start.num_err_test_fails)
               + (at_end.num_conv_fails - at_start.num_conv_fails)
               + (at_end.recovered_steps - at_start.recovered_steps);
    report_.cycles.push_back(m);

    const WarningSettings& on = data.settings.warnings_;

    // (a) Sum of the mole fractions.
    if (Enabled(on, RunHealthCheck::MoleFractionSum) && m.mole_fraction_sum_error > T::kMoleFractionSum) {
      RunHealthWarning w;
      w.check = RunHealthCheck::MoleFractionSum;
      w.value = m.mole_fraction_sum_error;
      w.threshold = T::kMoleFractionSum;
      w.cycle = cycle;
      w.step = m.mole_fraction_sum_step;
      w.step_name = StepName(data, w.step);
      const std::string scheme = SchemeName(data.settings.advection_scheme_);
      w.suspects = { "advection scheme (settings.advection_scheme = " + scheme + ")",
                     "grid (" + std::to_string(TotalCells(data)) + " cells)",
                     "step \"" + w.step_name + "\" and its outlet" };
      w.hint = "Re-run with settings.advection_scheme = " + std::string(scheme == "upwind" ? "weno" : "upwind")
               + " and with more cells to compare; a sum that moves with them is numerical, one that does not is "
                 "in the model.";
      w.message = "Warning: the gas mole fractions sum to 1 +/- " + Num(w.value) + " in step \"" + w.step_name
                  + "\" of cycle " + std::to_string(cycle + 1) + " (more than " + Num(w.threshold)
                  + "): the composition is not conserved. " + w.hint;
      Offer(std::move(w));
    }

    // (b) A cycle mole balance that stays open while the state has settled.
    const int W = T::kStuckWindow;
    const int n = static_cast<int>(report_.cycles.size());
    if (Enabled(on, RunHealthCheck::MassBalanceStuck) && n >= W && m.state_change <= T::kStuckStateChange) {
      for (size_t c = 0; c < report_.components.size(); ++c) {
        bool stuck = true;
        for (int k = n - W; k < n && stuck; ++k) {
          const auto& row = report_.cycles[k].mass_balance_error;
          stuck = c < row.size() && std::abs(row[c]) > T::kStuckBalance;
        }
        if (!stuck) continue;
        const double first = std::abs(report_.cycles[n - W].mass_balance_error[c]);
        const double last = std::abs(m.mass_balance_error[c]);
        const double rate = std::pow(last / first, 1.0 / (W - 1));
        if (!(rate >= T::kStuckRate)) continue;
        RunHealthWarning w;
        w.check = RunHealthCheck::MassBalanceStuck;
        w.value = last;
        w.threshold = T::kStuckBalance;
        w.cycle = cycle;
        w.component = report_.components[c];
        w.suspects = { "advection scheme (settings.advection_scheme = "
                           + SchemeName(data.settings.advection_scheme_) + ")",
                       "boundary streams and connections that move " + w.component,
                       "reactions or sources of " + w.component };
        w.hint = "A balance that does not close as the run settles is a model or numerics error, not slow CSS: "
                 "check every endpoint that carries " + w.component + ", then re-run with "
                 "settings.advection_scheme = upwind and more cells to compare.";
        w.message = "Warning: the cycle mole balance of " + w.component + " stays at " + Num(m.mass_balance_error[c])
                    + " in cycle " + std::to_string(cycle + 1) + " (above " + Num(w.threshold) + " for "
                    + std::to_string(W) + " cycles, falling by less than "
                    + Num(100.0 * (1.0 - T::kStuckRate), 2) + " % per cycle) while the end-of-cycle state changes by "
                    + Num(m.state_change) + ": moles are gained or lost. " + w.hint;
        Offer(std::move(w));
      }
    }

    // (b2) A cycle energy balance that stays open while the state has settled.
    if (Enabled(on, RunHealthCheck::EnergyBalance) && n >= W && m.state_change <= T::kStuckStateChange) {
      bool stuck = true;
      for (int k = n - W; k < n && stuck; ++k)
        stuck = std::abs(report_.cycles[k].energy_balance_error) > T::kEnergyBalance;
      const double first = std::abs(report_.cycles[n - W].energy_balance_error);
      const double last = std::abs(m.energy_balance_error);
      const double rate = stuck ? std::pow(last / first, 1.0 / (W - 1)) : 0.0;
      if (stuck && rate >= T::kStuckRate) {
        RunHealthWarning w;
        w.check = RunHealthCheck::EnergyBalance;
        w.value = last;
        w.threshold = T::kEnergyBalance;
        w.cycle = cycle;
        w.suspects = { "grid (" + std::to_string(TotalCells(data)) + " cells) and steep temperature fronts",
                       "heat sources outside the closure (energy sources, media, walls, condensation)",
                       "advection scheme (settings.advection_scheme = "
                           + SchemeName(data.settings.advection_scheme_) + ")" };
        w.hint = "The energy balances are solved in temperature form, so a coarse grid opens the cycle energy "
                 "balance: re-run with more cells; a balance that does not fall with the grid is a model error.";
        w.message = "Warning: the cycle energy balance stays at " + Num(m.energy_balance_error) + " in cycle "
                    + std::to_string(cycle + 1) + " (above " + Num(w.threshold) + " for " + std::to_string(W)
                    + " cycles, falling by less than " + Num(100.0 * (1.0 - T::kStuckRate), 2)
                    + " % per cycle) while the end-of-cycle state changes by " + Num(m.state_change)
                    + ": energy is gained or lost. " + w.hint;
        Offer(std::move(w));
      }
    }

    // (c) Rejected integrator attempts.
    if (Enabled(on, RunHealthCheck::StepRetries) && m.steps >= T::kStepRetryMinSteps) {
      const double ratio = static_cast<double>(m.rejected) / static_cast<double>(m.steps);
      if (ratio > T::kStepRetryRatio) {
        RunHealthWarning w;
        w.check = RunHealthCheck::StepRetries;
        w.value = ratio;
        w.threshold = T::kStepRetryRatio;
        w.cycle = cycle;
        w.suspects = { "solver tolerances (settings.reltol, settings.abstol)",
                       "abrupt boundary conditions (constant pressure steps, valve or flow switches)",
                       "grid (" + std::to_string(TotalCells(data)) + " cells)" };
        w.hint = "Check the tolerances first (settings.reltol 1e-6 is the default), then smooth abrupt boundary "
                 "values with a ramp; run at log level high to see where the integrator fails.";
        // WENO and van Leer are unstable on the steep front of a fast reaction (docs/numerics.md).
        if (data.settings.advection_scheme_ == AdvectionScheme::WENO
            || data.settings.advection_scheme_ == AdvectionScheme::VanLeer)
          w.hint += " With a fast reaction, try settings.advection_scheme = weno_scaled.";
        w.message = "Warning: the integrator rejected " + std::to_string(m.rejected) + " attempts for "
                    + std::to_string(m.steps) + " accepted steps in cycle " + std::to_string(cycle + 1) + " ("
                    + Num(ratio) + " per step, more than " + Num(w.threshold) + "). " + w.hint;
        Offer(std::move(w));
      }
    }

    // (d) A component whose condensation is not modelled above its saturation
    // pressure, in the gas or at the wall.
    const SaturationPeak& sat_gas = sat.warn_gas;
    const SaturationPeak& sat_wall = sat.warn_wall;
    const bool gas_over = sat_gas.value > T::kSupersaturation;
    const bool wall_over = sat_wall.value > T::kSupersaturation;
    if (gas_over || wall_over) {
      // The gas measure when the gas itself is supersaturated, else the wall one.
      const bool at_wall = !gas_over;
      const SaturationPeak& peak = at_wall ? sat_wall : sat_gas;
      RunHealthWarning w;
      w.check = RunHealthCheck::Supersaturation;
      w.value = peak.value;
      w.threshold = T::kSupersaturation;
      w.cycle = cycle;
      w.step = peak.step;
      w.step_name = StepName(data, w.step);
      w.component = peak.component;
      const double z = CellHeight(equations, peak.cell);
      const std::string where = "cell " + std::to_string(peak.cell)
                                + (std::isfinite(z) ? " (z = " + Num(z) + " m)" : std::string{});
      w.suspects = { "the " + w.component + " content and temperature of the feed and of initial.y",
                     std::string(at_wall ? "the wall temperature (" + Num(peak.temperature) + " K at " + where
                                               + "): a cold wall, jacket or ambient"
                                         : "the gas temperature (" + Num(peak.temperature) + " K at " + where
                                               + ") and pressure in step \"" + w.step_name + "\""),
                     "the model's range: condensation of " + w.component
                         + " is not modelled (condensation.holdup and condensation.wall_film are off for it)" };
      w.hint = "The run continues past the model's range: no liquid forms, the gas keeps the supersaturated "
               "mole fraction, no heat of condensation is released and the isotherm is extrapolated, so results "
               "after this point are not physical. Lower the " + w.component + " content of the feed, raise the "
               "temperature" + std::string(at_wall ? " of the wall (jacket, ambient or insulation)" : "")
               + ", lower the pressure, or turn on condensation of " + w.component
               + " (condensation.holdup or condensation.wall_film); see docs/run-health.md.";
      std::ostringstream msg;
      msg << "Warning: " << w.component << " is supersaturated " << (at_wall ? "at the wall temperature" : "in the gas")
          << ": its partial pressure reaches " << Num(w.value) << " times its saturation pressure ("
          << Num(peak.partial_pressure) << " Pa at " << Num(peak.temperature, 5) << " K) in " << where
          << ", step \"" << w.step_name << "\" of cycle " << cycle + 1 << ", t = " << Num(peak.time, 4) << " s";
      if (at_wall) msg << " (in the gas: " << Num(sat_gas.value) << ")";
      else if (std::isfinite(sat_wall.value)) msg << " (at the wall temperature: " << Num(sat_wall.value) << ")";
      msg << ". " << w.hint;
      w.message = msg.str();
      Offer(std::move(w));
    }

    // (d') A component whose condensation is modelled, still supersaturated in
    // the gas at the end of a step: the condensation rate does not bring the
    // gas back to saturation.
    if (sat.step_end.value > T::kSupersaturationCondensing) {
      const SaturationPeak& peak = sat.step_end;
      RunHealthWarning w;
      w.check = RunHealthCheck::Supersaturation;
      w.value = peak.value;
      w.threshold = T::kSupersaturationCondensing;
      w.cycle = cycle;
      w.step = peak.step;
      w.step_name = StepName(data, w.step);
      w.component = peak.component;
      const double z = CellHeight(equations, peak.cell);
      const std::string where = "cell " + std::to_string(peak.cell)
                                + (std::isfinite(z) ? " (z = " + Num(z) + " m)" : std::string{});
      w.suspects = { "the condensation rate (condensation.holdup.rate_multiplier, "
                     "condensation.wall_film.rate_multiplier)",
                     "the " + w.component + " content of the feed against the condensation rate in step \""
                         + w.step_name + "\"",
                     "the grid: a front sharper than the cells" };
      w.hint = "Condensation of " + w.component + " is modelled, but the gas is still supersaturated at the end "
               "of the step: the condensation rate does not keep up, and the gas carries vapour that should be "
               "liquid. Raise the rate multiplier of the condensation model, refine the grid, or check that the "
               "feed is not far above saturation; see docs/run-health.md.";
      std::ostringstream msg;
      msg << "Warning: " << w.component << " is still supersaturated in the gas at the end of step \""
          << w.step_name << "\" of cycle " << cycle + 1 << ": its partial pressure is " << Num(w.value)
          << " times its saturation pressure (" << Num(peak.partial_pressure) << " Pa at "
          << Num(peak.temperature, 5) << " K) in " << where << ", more than " << Num(w.threshold)
          << " although its condensation is modelled. " << w.hint;
      w.message = msg.str();
      Offer(std::move(w));
    }

    // (d'') A cubic EOS: the gas past its vapour branch (a metastable vapour,
    // or no vapour root).
    if (real_gas_phase.value > 0.0) {
      const RealGasPhasePeak& peak = real_gas_phase;
      const bool no_root = std::isinf(peak.value);
      RunHealthWarning w;
      w.check = RunHealthCheck::Supersaturation;
      w.value = peak.value;
      w.threshold = 0.0;
      w.cycle = cycle;
      w.step = peak.step;
      w.step_name = StepName(data, w.step);
      const double z = CellHeight(equations, peak.cell);
      const std::string where = "cell " + std::to_string(peak.cell)
                                + (std::isfinite(z) ? " (z = " + Num(z) + " m)" : std::string{});
      w.suspects = { "the pressure and temperature of step \"" + w.step_name + "\" (" + Num(peak.pressure)
                         + " Pa, " + Num(peak.temperature) + " K at " + where + ")",
                     "the content of the condensable components of the feed and of initial.y",
                     "the model's range: the equation of state keeps the vapour root, and no liquid phase is "
                     "modelled" };
      w.hint = no_root
        ? "The cubic equation of state has no vapour root at this state: the gas has left the mechanically stable "
          "(dP/dv < 0) vapour branch, so results after this point are not physical. Lower the pressure or raise "
          "the temperature; see docs/run-health.md."
        : "The gas is a metastable vapour of the cubic equation of state: at this state its liquid root has the "
          "lower Gibbs energy, so the mixture would condense. The balances keep the vapour root, so results after "
          "this point are not physical. Lower the pressure, raise the temperature, or lower the content of the "
          "condensable components; see docs/run-health.md.";
      std::ostringstream msg;
      msg << "Warning: the gas " << (no_root ? "has no vapour root of the equation of state"
                                             : "is a metastable vapour of the equation of state (G_vap - G_liq = "
                                                 + Num(peak.value) + " R T per mole)")
          << " in " << where << ", step \"" << w.step_name << "\" of cycle " << cycle + 1
          << ", t = " << Num(peak.time, 4) << " s. " << w.hint;
      w.message = msg.str();
      Offer(std::move(w));
    }

    // (e) The liquid hold-up on the solid past what the model can carry.
    const bool ratio_over = holdup_ratio.value > T::kLiquidHoldupRatio;
    const bool volume_over = holdup_volume.value > T::kLiquidVolumeFraction;
    if (ratio_over || volume_over) {
      // (a) first: the ratio to L_max when it passed, else the volume fraction.
      const HoldupPeak& peak = ratio_over ? holdup_ratio : holdup_volume;
      RunHealthWarning w;
      w.check = RunHealthCheck::LiquidHoldup;
      w.value = peak.value;
      w.threshold = ratio_over ? T::kLiquidHoldupRatio : T::kLiquidVolumeFraction;
      w.cycle = cycle;
      w.step = peak.step;
      w.step_name = StepName(data, w.step);
      w.component = data.fluid.holdup_.components.front();
      const double z = CellHeight(equations, peak.cell);
      const std::string where = "cell " + std::to_string(peak.cell)
                                + (std::isfinite(z) ? " (z = " + Num(z) + " m)" : std::string{});
      const bool auto_max = !(data.fluid.holdup_.max_holdup.Get() > 0.0);
      w.suspects = { "the " + w.component + " content and temperature of the feed and of initial.y",
                     "a cold bed, jacket or ambient in step \"" + w.step_name + "\" (" + where + ")",
                     std::string(ratio_over ? (auto_max ? "condensation.holdup.max_holdup (0 = auto: the free pore volume)"
                                                        : "condensation.holdup.max_holdup")
                                            : "the model's range: the liquid takes no gas volume"),
                     "the model's range: the liquid hold-up does not drain or block adsorption" };
      w.hint = "The liquid hold-up is larger than the model can carry: it does not drain, does not take gas "
               "volume and does not block adsorption, so results after this point are not physical. Lower the "
               + w.component + " content of the feed or raise the bed temperature; see docs/run-health.md.";
      std::ostringstream msg;
      msg << "Warning: the liquid " << w.component << " hold-up on the solid ";
      if (ratio_over)
        msg << "reaches " << Num(w.value) << " times its maximum (L = " << Num(peak.holdup) << " mol/m3, L_max = "
            << Num(peak.limit) << " mol/m3" << (auto_max ? ", auto" : "") << ")";
      else
        msg << "fills " << Num(100.0 * w.value) << " % of the bed's void (L = " << Num(peak.holdup)
            << " mol/m3, more than " << Num(100.0 * w.threshold) << " %)";
      msg << " in " << where << ", step \"" << w.step_name << "\" of cycle " << cycle + 1 << ", t = "
          << Num(peak.time, 4) << " s. " << w.hint;
      w.message = msg.str();
      Offer(std::move(w));
    }
  }

  void RunHealthMonitor::OnEndPressureMissed(const UserData& data, int cycle, int step, double pressure,
                                             int direction) {
    if (!Enabled(data.settings.warnings_, RunHealthCheck::EndPressureNotReached)) return;
    const auto& steps = data.cycle.step_list_;
    if (step < 0 || step >= static_cast<int>(steps.size())) return;
    const Step& s = steps[static_cast<size_t>(step)];
    const StepEndCondition& end = s.end_condition_;
    ++end_pressure_misses_;

    RunHealthWarning w;
    w.check = RunHealthCheck::EndPressureNotReached;
    w.code = RunHealthCode(w.check);
    w.value = pressure;
    w.threshold = end.pressure_.Get();
    w.cycle = cycle;
    w.step = step;
    w.step_name = s.step_name_;
    const std::string where = std::string(end.location_ == BoundaryLocation::TOP ? "top" : "bottom")
                            + (end.point_ == EndPressurePoint::END_CELL ? " end cell" : " face");
    const std::string path = "step[" + std::to_string(s.id_) + "]";
    w.suspects = { "the step's maximum time (" + path + ".time = " + Num(s.step_time_.Get()) + " s)",
                   "the end pressure (" + path + ".end_condition.pressure = " + Num(w.threshold) + " Pa) and its "
                       "direction (" + std::string(direction > 0 ? "rising" : "falling") + ")",
                   "the step's boundary conditions at the " + where };
    w.hint = "Raise the step's maximum time, or set an end pressure the step can reach: its length, the cycle "
             "time and the KPIs now follow from the cap, not from the end pressure.";
    w.message = "Warning: step \"" + w.step_name + "\" did not reach its end pressure (" +
                (direction > 0 ? "rising" : "falling") + " to " + Num(w.threshold) + " Pa at the " + where +
                ") in cycle " + std::to_string(cycle + 1) + ": it ended at its maximum time of " +
                Num(s.step_time_.Get()) + " s at " + Num(pressure) + " Pa (" + std::to_string(end_pressure_misses_) +
                " step end" + (end_pressure_misses_ == 1 ? "" : "s") + " in the run missed). " + w.hint;
    // One warning per run: the last miss, with the count so far.
    for (auto& existing : report_.warnings) {
      if (existing.check != w.check) continue;
      existing = std::move(w);
      return;
    }
    report_.warnings.push_back(std::move(w));
  }

  void RunHealthMonitor::OnStepStart() {
    short_steps_ = 0;
    reaction_named_ = false;
  }

  void RunHealthMonitor::OnShortStep(const UserData& data, const Equations& equations, int cycle, int step, double t, double h, int cell,
                                     const std::string& component, bool failed) {
    if (!Enabled(data.settings.warnings_, RunHealthCheck::ReactionStiff)) return;
    if (!(std::abs(h) < T::kReactionStiffStep)) return;
    ReactionSuspect suspect;
    if (!SuspectReaction(data, equations, cell, component, suspect)) return;
    if (!failed) ++short_steps_;
    if (reaction_named_) {
      // Named at the threshold (the suspect as the collapse sets in); later
      // short steps of the same cycle step only raise its count.
      for (auto& w : report_.warnings)
        if (w.check == RunHealthCheck::ReactionStiff && w.cycle == cycle && w.step == step)
          w.value = std::max(w.value, static_cast<double>(short_steps_));
      return;
    }
    if (!failed && short_steps_ < T::kReactionStiffMinSteps) return;
    reaction_named_ = true;

    RunHealthWarning w;
    w.check = RunHealthCheck::ReactionStiff;
    w.value = static_cast<double>(short_steps_);
    w.threshold = static_cast<double>(T::kReactionStiffMinSteps);
    w.cycle = cycle;
    w.step = step;
    w.step_name = StepName(data, step);
    w.component = suspect.component;
    w.reaction = suspect.reaction;
    const std::string power = suspect.exponent < 0.0 ? "a negative power (" + Num(suspect.exponent) + ")"
                            : suspect.exponent < 1.0 ? "a power below 1 (" + Num(suspect.exponent) + ")"
                                                     : "power " + Num(suspect.exponent);
    w.suspects = { "reaction \"" + suspect.reaction + "\" on \"" + suspect.solid + "\" (its rate raises "
                       + suspect.component + " to " + power + ")",
                   "the mole fraction of " + suspect.component + " in the reacting cells (down to "
                       + Num(suspect.y) + ", cell " + std::to_string(suspect.cell) + ")",
                   "the initial gas composition (initial.y) and step \"" + w.step_name + "\"" };
    w.hint = "A reaction that relaxes much faster than the flow holds the step at its own time scale, typically "
             "where the gas holds almost no " + suspect.component + " yet. Start the bed with some "
             + suspect.component + " in initial.y (or at the gas-phase equilibrium of the feed), add a trace to "
               "the feed, or check the rate constants and orders of \"" + suspect.reaction
             + "\"; see docs/reactions.md, \"Start-up of fast reactions\".";
    std::ostringstream msg;
    msg << "Warning: the integrator's step collapsed at a reacting cell in step \"" << w.step_name << "\" of cycle "
        << cycle + 1 << " (" << short_steps_ << " steps shorter than " << Num(T::kReactionStiffStep) << " s by t = "
        << Num(t, 4) << " s" << (failed ? ", then the step failed" : "") << "): reaction \"" << suspect.reaction
        << "\" with " << suspect.component << " down to y = " << Num(suspect.y) << " in the reacting cells. "
        << w.hint;
    w.message = msg.str();
    Offer(std::move(w));
  }

} // namespace adsim
