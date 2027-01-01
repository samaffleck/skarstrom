/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/operating_limits.h"
#include "adsim/solver/state.h"
#include "adsim/objects/user_data.h"
#include "adsim/objects/wall_design.h"
#include "adsim/solver/log.h"
#include "adsim/solver/bed_series.h"
#include "adsim/solver/kpi_drying.h"
#include "adsim/boundary_conditions/boundary_conditions.h"

#include <algorithm>
#include <map>

#include <cmath>
#include <iomanip>
#include <sstream>

namespace adsim {

  namespace {

    // Below these margins a limit is not counted as passed. Logged values
    // carry solver noise around a boundary value, and decks often take 1 bar
    // as atmospheric (1.3 kPa below kAtmosphericPressure).
    constexpr double kPressureMargin = 0.02 * kAtmosphericPressure;  // [Pa], 2 kPa
    constexpr double kTemperatureMargin = 0.01;    // [K]

    std::string Num(double v, int precision = 3) {
      std::ostringstream ss;
      ss << std::setprecision(precision) << v;
      return ss.str();
    }

    std::string BarGauge(double pascal_gauge) { return Num(pascal_gauge / 1e5) + " bar(g)"; }
    std::string BarAbs(double pascal) { return Num(pascal / 1e5) + " bar(a)"; }
    std::string Celsius(double kelvin) { return Num(kelvin - 273.15, 4) + " °C"; }

    std::string InStep(const StepOperatingSummary& s, int cycle) {
      return "in step \"" + s.step_name + "\" of cycle " + std::to_string(cycle + 1);
    }

    // Gross moles that entered the bed through an endpoint over its last
    // logged step: its KPI quadrature (EndpointIntegrals::moles_in) when
    // integrated, else the trapezoid of the inflowing part of its logged
    // molar flow.
    double MolesIn(const StreamData& data) {
      if (data.integrals_.valid) return data.integrals_.moles_in;
      const auto& t = data.time_series_;
      const auto& n = data.molar_flow_;
      // Positive along the bed axis is into the bed at the bottom.
      const double into = data.location_ == BoundaryLocation::BOTTOM ? 1.0 : -1.0;
      double moles = 0.0;
      for (size_t k = 1; k < t.size() && k < n.size(); ++k)
        moles += 0.5 * (std::max(into * n[k - 1], 0.0) + std::max(into * n[k], 0.0)) * (t[k] - t[k - 1]);
      return moles;
    }

    // One endpoint that leads outside the cycle (no connection to another
    // step): a flow stream or a pressure boundary.
    struct ExternalEndpoint {
      int step = 0;
      std::string name;             // display name
      size_t endpoint_id = 0;
      BoundaryDirection direction = BoundaryDirection::OUTLET;
      bool valve = false;           // a valve stream (it can take a check valve)
      bool check_valve = false;
      const StreamData* data = nullptr;
    };

    // The log of an endpoint in `run`; an empty log when there is none.
    const StreamData* LogOf(const State* run, size_t endpoint_id) {
      static const StreamData kEmpty;
      const StreamData* d = run ? run->History(endpoint_id) : nullptr;
      return d ? d : &kEmpty;
    }

    std::vector<ExternalEndpoint> ExternalEndpoints(const UserData& data, const State* run) {
      std::vector<ExternalEndpoint> out;
      const auto& steps = data.cycle.step_list_;
      for (int k = 0; k < static_cast<int>(steps.size()); ++k) {
        for (const auto* bc : {steps[k].bottom_boundary_condition_.get(), steps[k].top_boundary_condition_.get()}) {
          if (!bc) continue;
          const char* end = bc->location_ == BoundaryLocation::TOP ? "top" : "bottom";
          if (const auto* p = dynamic_cast<const PressureBoundaryCondition*>(bc)) {
            if (p->connection_.IsConnected()) continue;
            out.push_back({k, std::string("pressure boundary at the ") + end, p->endpoint_id_, p->direction_,
                           false, false, LogOf(run, p->endpoint_id_)});
          } else if (const auto* f = dynamic_cast<const FlowBoundaryCondition*>(bc)) {
            for (const auto& st : f->streams_) {
              if (!st || st->connection_.IsConnected()) continue;
              const auto* v = dynamic_cast<const ValveBoundaryStream*>(st.get());
              out.push_back({k, "stream \"" + st->name_ + "\" (" + end + ")", st->endpoint_id_, f->direction_,
                             v != nullptr, v != nullptr && v->check_valve_, LogOf(run, st->endpoint_id_)});
            }
          }
        }
      }
      return out;
    }

    // One endpoint connected to another step's endpoint.
    struct ConnectedEndpoint {
      int step = 0;
      std::string name;             // display name
      size_t endpoint_id = 0;
      size_t pair_id = 0;
      bool pump = false;            // a pump stream: it raises the pressure by design
      const PressureBoundaryCondition* pressure = nullptr;  // set for a pressure boundary
      const StreamData* data = nullptr;     // its own log
      const StreamData* partner = nullptr;  // the partner's log
    };

    std::vector<ConnectedEndpoint> ConnectedEndpoints(const UserData& data, const State* run) {
      std::vector<ConnectedEndpoint> out;
      const auto& steps = data.cycle.step_list_;
      for (int k = 0; k < static_cast<int>(steps.size()); ++k) {
        for (const auto* bc : {steps[k].bottom_boundary_condition_.get(), steps[k].top_boundary_condition_.get()}) {
          if (!bc) continue;
          const char* end = bc->location_ == BoundaryLocation::TOP ? "top" : "bottom";
          if (const auto* p = dynamic_cast<const PressureBoundaryCondition*>(bc)) {
            if (!p->connection_.IsConnected() || !p->connection_.HasPartner()) continue;
            out.push_back({k, std::string("pressure boundary at the ") + end, p->endpoint_id_, p->connection_.GetID(),
                           false, p, LogOf(run, p->endpoint_id_), LogOf(run, p->connection_.PartnerEndpointId())});
          } else if (const auto* f = dynamic_cast<const FlowBoundaryCondition*>(bc)) {
            for (const auto& st : f->streams_) {
              if (!st || !st->connection_.IsConnected() || !st->connection_.HasPartner()) continue;
              out.push_back({k, "stream \"" + st->name_ + "\" (" + end + ")", st->endpoint_id_,
                             st->connection_.GetID(), dynamic_cast<const PumpBoundaryStream*>(st.get()) != nullptr,
                             nullptr, LogOf(run, st->endpoint_id_), LogOf(run, st->connection_.PartnerEndpointId())});
            }
          }
        }
      }
      return out;
    }

    // Gross moles that entered the bed through an endpoint over its last
    // logged step while its bed-end pressure was above the partner's logged
    // pressure at the same instant by more than kConnectionPressureMargin
    // (trapezoid of the logged samples).
    double MolesInWhileHigher(const StreamData& own, const StreamData& partner) {
      const auto& t = own.time_series_;
      if (partner.time_series_.empty() || own.pressure_boundary_.size() != t.size()) return 0.0;
      auto f = [&](size_t k) {
        const double in = -own.GetOutflow(t[k]);
        const bool higher = own.pressure_boundary_[k] > partner.GetPressure(t[k]) + kConnectionPressureMargin;
        return (higher && in > 0.0) ? in : 0.0;
      };
      double moles = 0.0;
      for (size_t k = 1; k < t.size(); ++k) moles += 0.5 * (f(k - 1) + f(k)) * (t[k] - t[k - 1]);
      return moles;
    }

  } // namespace

  OperatingLimitsReport CheckOperatingLimits(const UserData& data, const EquationLog& log, int cycle,
                                             const State* run) {
    OperatingLimitsReport report;
    const auto& sim_log = log.GetSimulationLog();
    if (sim_log.empty()) return report;
    const auto cycle_it = cycle < 0 ? std::prev(sim_log.end()) : sim_log.find(cycle);
    if (cycle_it == sim_log.end()) return report;
    report.cycle = cycle_it->first;

    const auto& dom = log.GetDomain();
    const auto& bed_cells = dom.bed_cell_indices;
    // The cells with a wall: in a radial annulus the outermost one only.
    const std::vector<int> wall_cells = dom.shell_cell >= 0 ? std::vector<int>{dom.shell_cell} : bed_cells;
    // The column's cells: packed and void, no ghosts.
    std::vector<int> column_cells = bed_cells;
    if (dom.bottom_void_cell_index > 0) column_cells.push_back(dom.bottom_void_cell_index);
    if (dom.top_void_cell_index > 0) column_cells.push_back(dom.top_void_cell_index);
    // Faces between two packed cells (face n lies between cells n and n + 1).
    // A structured layer (monolith, laminate) is a fixed solid that cannot be
    // lifted, so faces touching its cells are not checked for fluidisation.
    std::vector<bool> structured_cell;
    for (const auto& layer : data.bed.layers_.layers_) {
      if (!layer.IsStructured()) continue;
      const int last = layer.domain_.end_index;
      if (last >= static_cast<int>(structured_cell.size())) structured_cell.resize(last + 1, false);
      for (int i = std::max(layer.domain_.start_index, 0); i <= last; ++i) structured_cell[i] = true;
    }
    auto is_structured = [&](int i) {
      return i >= 0 && i < static_cast<int>(structured_cell.size()) && structured_cell[i];
    };
    std::vector<int> structured_cells;
    for (int i = 0; i < static_cast<int>(structured_cell.size()); ++i)
      if (structured_cell[i]) structured_cells.push_back(i);
    std::vector<int> bed_faces;
    for (size_t k = 0; k + 1 < bed_cells.size(); ++k)
      if (bed_cells[k + 1] == bed_cells[k] + 1 && !is_structured(bed_cells[k]) && !is_structured(bed_cells[k + 1]))
        bed_faces.push_back(bed_cells[k]);
    const double z0 = (dom.bed_face_index_begin < static_cast<int>(dom.positions.size()))
                          ? dom.positions[dom.bed_face_index_begin] : 0.0;

    struct Inherited {
      bool max_pressure = false, min_pressure = false, max_wall_temperature = false, max_approach = false,
           max_channel_reynolds = false;
    };
    std::vector<Inherited> inherited;

    const auto& steps = data.cycle.step_list_;
    for (const auto& [step_index, entry] : cycle_it->second) {
      StepOperatingSummary s;
      s.step = step_index;
      if (step_index >= 0 && step_index < static_cast<int>(steps.size()))
        s.step_name = steps[step_index].step_name_;
      const auto& times = entry.step_data.times;

      auto rows = [&](VariableType type) -> const std::vector<Var1D>* {
        const auto it = entry.variables.find(type);
        return it == entry.variables.end() ? nullptr : &it->second.values;
      };
      auto scan = [](const std::vector<Var1D>* r, const std::vector<int>& idx, auto&& visit) {
        if (!r) return;
        for (size_t t = 0; t < r->size(); ++t)
          for (int i : idx)
            if (i >= 0 && i < static_cast<int>((*r)[t].size())) visit(t, i, (*r)[t][i]);
      };

      // A step's first row is the state its predecessor ended in, so an
      // extreme reached only there is inherited: the step before reports it.
      Inherited from_start;
      // Keeps the extreme (the larger value when `larger`) and whether it is
      // reached only in the first row.
      auto track = [](double& extreme, bool& at_start, double v, size_t t, bool larger) {
        const bool beyond = std::isnan(extreme) || (larger ? v > extreme : v < extreme);
        if (beyond) { extreme = v; at_start = t == 0; }
        else if (t > 0 && std::abs(v - extreme) <= 1e-9 * std::max(std::abs(extreme), 1.0)) at_start = false;
      };
      scan(rows(VariableType::PRESSURE), column_cells, [&](size_t t, int, double p) {
        if (!std::isfinite(p)) return;
        track(s.max_pressure, from_start.max_pressure, p, t, true);
        track(s.min_pressure, from_start.min_pressure, p, t, false);
      });
      scan(rows(VariableType::WALL_TEMPERATURE), wall_cells, [&](size_t t, int, double T) {
        if (std::isfinite(T)) track(s.max_wall_temperature, from_start.max_wall_temperature, T, t, true);
      });
      scan(rows(VariableType::APPROACH_TO_FLUIDISATION), bed_faces, [&](size_t t, int n, double a) {
        if (!std::isfinite(a)) return;
        const double before = s.max_approach_to_fluidisation;
        track(s.max_approach_to_fluidisation, from_start.max_approach, a, t, true);
        if (s.max_approach_to_fluidisation != before) {
          s.fluidisation_position = n < static_cast<int>(dom.positions.size()) ? dom.positions[n] - z0 : 0.0;
          s.fluidisation_time = (t < times.size() && !times.empty()) ? times[t] - times.front() : 0.0;
        }
      });
      // The pressure drop per metre between the end cells of the column, as
      // the pressure profile gives it (bed_series.h: cell centres, without
      // the two ghost cells at index 0 and N-1 of a logged row).
      if (const auto* r = rows(VariableType::PRESSURE)) {
        const std::vector<double> centres = CellCentrePositions(dom);
        const size_t cols = centres.size();
        const double length = cols >= 2 ? centres[cols - 1] - centres[0] : 0.0;
        if (length > 0.0) {
          for (const auto& row : *r) {
            if (row.size() <= cols) continue;
            const double dp = std::abs(row[cols] - row[1]) / length;
            if (std::isfinite(dp) && !(dp <= s.max_pressure_drop_per_metre)) s.max_pressure_drop_per_metre = dp;
          }
        }
      }
      bool re_at_start = false;
      scan(rows(VariableType::REYNOLDS_NUMBER), structured_cells, [&](size_t t, int, double re) {
        if (std::isfinite(re)) track(s.max_channel_reynolds, re_at_start, re, t, true);
      });
      from_start.max_channel_reynolds = re_at_start;
      // A step logged at one instant only has nothing to inherit.
      if (times.size() <= 1) from_start = {};
      inherited.push_back(from_start);
      report.steps.push_back(std::move(s));
    }

    // The wettest product gas of each step, from the endpoints' own logs (the
    // last cycle the run integrated).
    if (run && cycle_it == std::prev(sim_log.end()) && !data.fluid.IsLiquid()) {
      for (const auto& c : data.kpi_config.per_component) {
        if (!c.tracked || c.product_component == "Water") continue;
        for (KPIEndpointRef ep : c.product_endpoints) {
          if (!ep.Resolve(steps)) continue;
          const auto s = std::find_if(report.steps.begin(), report.steps.end(),
                                      [&](const StepOperatingSummary& x) { return x.step == ep.step_index; });
          if (s == report.steps.end()) continue;
          const EndpointDryness e =
              ComputeEndpointDryness(*LogOf(run, ep.endpoint_id), ep.location, data.kpi_config.dew_point_curve,
                                     data.kpi_config.dew_point_floor);
          if (!(e.max_dew_point <= s->max_product_dew_point) && std::isfinite(e.max_dew_point))
            s->max_product_dew_point = e.max_dew_point;
          if (!(e.max_ppmv <= s->max_product_water_ppmv) && std::isfinite(e.max_ppmv))
            s->max_product_water_ppmv = e.max_ppmv;
        }
      }
    }

    // A warning switched off in the deck's settings is not reported.
    const WarningSettings& on = data.settings.warnings_;
    auto enabled = [&](OperatingLimit limit) {
      switch (limit) {
        case OperatingLimit::DesignPressure:    return on.design_pressure;
        case OperatingLimit::Vacuum:            return on.vacuum;
        case OperatingLimit::DesignTemperature: return on.design_temperature;
        case OperatingLimit::Fluidisation:      return on.fluidisation;
        case OperatingLimit::ChannelReynolds:   return on.channel_reynolds;
        case OperatingLimit::OutletBackflow:    return on.outlet_backflow;
        case OperatingLimit::ConnectionPressure: return on.connection_pressure;
        case OperatingLimit::PumpStall:         return on.pump_stall;
      }
      return true;
    };
    auto warn = [&](OperatingLimit limit, const StepOperatingSummary& s, double value, double limit_value,
                    std::string message) {
      if (!enabled(limit)) return;
      report.warnings.push_back({ limit, s.step, value, limit_value, "Warning: " + std::move(message) });
    };

    const auto& wall = data.bed.wall_;
    report.design_checked = wall.DesignInUse();
    if (report.design_checked) {
      const double P_design = wall.design_pressure_.Get();
      const double T_design = wall.design_temperature_.Get();
      for (size_t k = 0; k < report.steps.size(); ++k) {
        const auto& s = report.steps[k];
        const double p_gauge = s.max_pressure - kAtmosphericPressure;
        if (!inherited[k].max_pressure && std::isfinite(p_gauge)
            && p_gauge > std::max(P_design, 0.0) + kPressureMargin) {
          warn(OperatingLimit::DesignPressure, s, p_gauge, std::max(P_design, 0.0),
               "the pressure reaches " + BarGauge(p_gauge) + " " + InStep(s, report.cycle)
               + ", above the wall's design pressure of " + BarGauge(std::max(P_design, 0.0))
               + ". Raise the design pressure and recalculate the wall thickness, or lower the operating pressure.");
        }
        if (!wall.vacuum_service_ && !inherited[k].min_pressure && std::isfinite(s.min_pressure)
            && s.min_pressure < kAtmosphericPressure - kPressureMargin) {
          warn(OperatingLimit::Vacuum, s, s.min_pressure, kAtmosphericPressure,
               "the pressure falls to " + BarAbs(s.min_pressure) + " " + InStep(s, report.cycle)
               + ", below atmospheric, but the wall is not designed for vacuum service (external pressure).");
        }
        if (!inherited[k].max_wall_temperature && std::isfinite(s.max_wall_temperature)
            && s.max_wall_temperature > T_design + kTemperatureMargin) {
          warn(OperatingLimit::DesignTemperature, s, s.max_wall_temperature, T_design,
               "the wall temperature reaches " + Celsius(s.max_wall_temperature) + " " + InStep(s, report.cycle)
               + ", above the wall's design temperature of " + Celsius(T_design)
               + " (the allowable stress falls with temperature).");
        }
      }
    }

    for (size_t k = 0; k < report.steps.size(); ++k) {
      const auto& s = report.steps[k];
      if (!inherited[k].max_approach && std::isfinite(s.max_approach_to_fluidisation)
          && s.max_approach_to_fluidisation > 1.0) {
        std::ostringstream where;
        where << " (" << Num(s.fluidisation_position) << " m from the bottom of the bed, "
              << Num(s.fluidisation_time) << " s into the step)";
        warn(OperatingLimit::Fluidisation, s, s.max_approach_to_fluidisation, 1.0,
             "the approach to fluidisation reaches " + Num(s.max_approach_to_fluidisation) + " "
             + InStep(s, report.cycle) + where.str()
             + ": the upward pressure drop exceeds the weight of the bed, which would lift unless it is held down.");
      }
    }
    for (size_t k = 0; k < report.steps.size(); ++k) {
      const auto& s = report.steps[k];
      if (!inherited[k].max_channel_reynolds && std::isfinite(s.max_channel_reynolds)
          && s.max_channel_reynolds > kLaminarChannelReynolds) {
        warn(OperatingLimit::ChannelReynolds, s, s.max_channel_reynolds, kLaminarChannelReynolds,
             "the channel Reynolds number of a structured layer reaches " + Num(s.max_channel_reynolds) + " "
             + InStep(s, report.cycle) + ", above " + Num(kLaminarChannelReynolds)
             + ": the flow is no longer laminar, so the channel pressure drop, film coefficients and dispersion"
               " are underestimated.");
      }
    }

    // Backflow into the bed through an outlet that leads outside the cycle.
    // It reads the endpoints' own logs, which hold the last cycle the run
    // integrated, so it is checked only for the last logged cycle.
    // Connected endpoints (pressure equalisation, light-product
    // pressurisation) carry flow both ways by design and are not checked.
    if (cycle_it == std::prev(sim_log.end()) && enabled(OperatingLimit::OutletBackflow)) {
      const auto endpoints = ExternalEndpoints(data, run);
      double feed = 0.0;
      for (const auto& e : endpoints)
        if (e.direction == BoundaryDirection::INLET) feed += MolesIn(*e.data);
      for (const auto& e : endpoints) {
        if (e.direction != BoundaryDirection::OUTLET || !(feed > 0.0)) continue;
        const double moles_in = MolesIn(*e.data);
        const double fraction = moles_in / feed;
        if (!std::isfinite(fraction) || fraction <= kOutletBackflowFraction) continue;
        auto summary = std::find_if(report.steps.begin(), report.steps.end(),
                                    [&](const StepOperatingSummary& s) { return s.step == e.step; });
        if (summary == report.steps.end()) continue;
        std::string message = "gas flows back into the bed through the outlet " + e.name + " (endpoint["
            + std::to_string(e.endpoint_id) + "]) " + InStep(*summary, report.cycle) + ": " + Num(moles_in)
            + " mol in, " + Num(100.0 * fraction) + " % of the cycle feed of " + Num(feed)
            + " mol. The gas that flows back in carries the bed-end composition and temperature, not the"
              " stream's, and the KPIs do not count it as feed.";
        if (e.valve && !e.check_valve)
          message += " Turn on the valve's check valve (endpoint[" + std::to_string(e.endpoint_id)
                     + "].valve.check_valve) to stop the backflow.";
        else if (!e.valve)
          message += " Use a valve stream with a check valve, or a boundary pressure that stays below the bed's.";
        report.warnings.push_back({ OperatingLimit::OutletBackflow, e.step, fraction, kOutletBackflowFraction,
                                    "Warning: " + std::move(message) });
      }
    }

    // Connections: gas from the lower to the higher pressure. Read from the
    // endpoints' own logs, so only for the last logged cycle.
    if (cycle_it == std::prev(sim_log.end()) && enabled(OperatingLimit::ConnectionPressure)) {
      const auto connected = ConnectedEndpoints(data, run);
      std::map<size_t, std::vector<const ConnectedEndpoint*>> by_pair;
      for (const auto& e : connected) by_pair[e.pair_id].push_back(&e);
      auto partner_of = [&](const ConnectedEndpoint& e) -> std::string {
        for (const auto* o : by_pair[e.pair_id])
          if (o != &e) {
            const auto& steps = data.cycle.step_list_;
            const std::string step = o->step < static_cast<int>(steps.size()) ? steps[o->step].step_name_ : "?";
            return "the " + o->name + " of step \"" + step + "\" (endpoint[" + std::to_string(o->endpoint_id) + "])";
          }
        return "its partner";
      };
      auto summary_of = [&](int step) {
        return std::find_if(report.steps.begin(), report.steps.end(),
                            [&](const StepOperatingSummary& s) { return s.step == step; });
      };
      double feed = 0.0;
      for (const auto& e : ExternalEndpoints(data, run))
        if (e.direction == BoundaryDirection::INLET) feed += MolesIn(*e.data);

      for (const auto& e : connected) {
        auto summary = summary_of(e.step);
        if (summary == report.steps.end()) continue;
        bool pump_pair = e.pump;
        for (const auto* o : by_pair[e.pair_id]) pump_pair = pump_pair || o->pump;

        // Gas into this bed while it is the higher.
        if (!pump_pair && feed > 0.0) {
          const double moles = MolesInWhileHigher(*e.data, *e.partner);
          const double fraction = moles / feed;
          if (std::isfinite(fraction) && fraction > kConnectionReverseFlowFraction) {
            report.warnings.push_back({ OperatingLimit::ConnectionPressure, e.step, fraction,
                kConnectionReverseFlowFraction,
                "Warning: gas flows through the connection from the lower to the higher pressure into the "
                + e.name + " (endpoint[" + std::to_string(e.endpoint_id) + "]) " + InStep(*summary, report.cycle)
                + ", from " + partner_of(e) + ": " + Num(moles) + " mol, " + Num(100.0 * fraction)
                + " % of the cycle feed of " + Num(feed) + " mol, while this bed is above the other."
                  " A connected endpoint replays its partner's run and does not stop this on its own;"
                  " check the step pressures and the connection's endpoint kinds." });
          }
        }
      }
    }
    // Pump streams whose power is zero or negative for part of their step.
    // Read from the endpoints' own logs, so only for the last logged cycle.
    if (cycle_it == std::prev(sim_log.end()) && enabled(OperatingLimit::PumpStall)) {
      const auto& steps = data.cycle.step_list_;
      for (int k = 0; k < static_cast<int>(steps.size()); ++k) {
        auto summary = std::find_if(report.steps.begin(), report.steps.end(),
                                    [&](const StepOperatingSummary& s) { return s.step == k; });
        if (summary == report.steps.end()) continue;
        for (const auto* bc : {steps[k].bottom_boundary_condition_.get(), steps[k].top_boundary_condition_.get()}) {
          const auto* f = dynamic_cast<const FlowBoundaryCondition*>(bc);
          if (!f) continue;
          const char* end = bc->location_ == BoundaryLocation::TOP ? "top" : "bottom";
          for (const auto& st : f->streams_) {
            if (!dynamic_cast<const PumpBoundaryStream*>(st.get())) continue;
            const StreamData& d = *LogOf(run, st->endpoint_id_);
            const auto& t = d.time_series_;
            const auto& W = d.electrical_power_;
            if (t.size() < 2 || W.size() != t.size()) continue;
            const double duration = t.back() - t.front();
            if (!(duration > 0.0)) continue;
            // An interval counts as stalled when the power is <= 0 at both of
            // its logged ends.
            double stalled = 0.0, first = -1.0, last = -1.0;
            for (size_t i = 1; i < t.size(); ++i) {
              if (W[i - 1] > 0.0 || W[i] > 0.0) continue;
              stalled += t[i] - t[i - 1];
              if (first < 0.0) first = t[i - 1] - t.front();
              last = t[i] - t.front();
            }
            const double fraction = stalled / duration;
            if (!(fraction > kPumpStallFraction)) continue;
            report.warnings.push_back({ OperatingLimit::PumpStall, k, fraction, kPumpStallFraction,
                "Warning: the pump stream \"" + st->name_ + "\" (" + end + ", endpoint["
                + std::to_string(st->endpoint_id_) + "]) " + InStep(*summary, report.cycle)
                + " moves no gas for " + Num(stalled) + " s of the " + Num(duration) + " s step ("
                + Num(100.0 * fraction) + " %, between " + Num(first) + " and " + Num(last)
                + " s into the step): its power at the bed-end pressure is zero or negative there."
                  " A power that unloads at the discharge pressure, W_max (1 - P/p_atm), is zero while the bed"
                  " end is above p_atm; raise its reference pressure, or give the pump a speed"
                  " (endpoint[N].pump.speed) and a constant power." });
          }
        }
      }
    }
    return report;
  }

} // namespace adsim
