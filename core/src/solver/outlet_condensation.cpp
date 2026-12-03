/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/outlet_condensation.h"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/objects/component_properties.h"
#include "adsim/objects/compressor.h"
#include "adsim/simulation.h"

namespace adsim {

  namespace {

    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

    // The lowest temperature the saturation curve is evaluated at
    // (SaturationPressure clamps there too).
    double CurveFloor(const ComponentProperties& c) { return 0.75 * c.T_triple; }

    double DewPointOn(const ComponentProperties& c, double partial_pressure) {
      if (!(partial_pressure > 0.0)) return kNaN;
      const double T_lo = CurveFloor(c);
      const double T_hi = c.T_critical;
      const double p_lo = c.p_sat.Evaluate(T_lo);
      const double p_hi = c.p_sat.Evaluate(T_hi);
      if (!(p_hi > 0.0) || partial_pressure >= p_hi) return kNaN;
      if (partial_pressure <= p_lo) return T_lo;
      // p_sat is monotonic on [T_lo, T_c]: bisection to well below the
      // curve's own accuracy.
      double a = T_lo, b = T_hi;
      for (int k = 0; k < 100 && b - a > 1e-9; ++k) {
        const double m = 0.5 * (a + b);
        (c.p_sat.Evaluate(m) < partial_pressure ? a : b) = m;
      }
      return 0.5 * (a + b);
    }

    const ComponentProperties& Curve(const std::string& component) {
      const ComponentProperties* c = FindComponentProperties(component);
      if (!c || !c->p_sat.valid)
        throw std::invalid_argument("component '" + component + "' has no saturation curve: it cannot condense");
      return *c;
    }

    // The discharge pressure of the vacuum pump in use on one endpoint, or
    // NaN when it has none.
    double VacuumPumpDischarge(const IPump* pump) {
      if (!pump || !pump->use_pump_ || pump->GetType() != PumpType::VACUUM_PUMP) return kNaN;
      return static_cast<double>(static_cast<const VacuumPump*>(pump)->discharge_pressure_);
    }

    double VacuumPumpDischarge(const Cycle::EndpointHandle& h) {
      if (h.pressure) return VacuumPumpDischarge(h.pressure->pump_.get());
      if (const auto* s = dynamic_cast<const BoundaryStream*>(h.stream)) return VacuumPumpDischarge(s->pump_.get());
      if (const auto* s = dynamic_cast<const PumpBoundaryStream*>(h.stream)) return VacuumPumpDischarge(s->pump_.get());
      return kNaN;
    }

  }  // namespace

  double DewPoint(const std::string& component, double partial_pressure) {
    const ComponentProperties* c = FindComponentProperties(component);
    if (!c || !c->p_sat.valid) return kNaN;
    return DewPointOn(*c, partial_pressure);
  }

  OutletCondensationResult CondenseOutletStream(const std::string& component, const std::vector<double>& time,
                                                const std::vector<double>& line_pressure,
                                                const std::map<std::string, std::vector<double>>& out_flows,
                                                double pressure, double temperature) {
    if (!(pressure > 0.0)) throw std::invalid_argument("the knock-out pressure must be positive");
    if (!(temperature > 0.0)) throw std::invalid_argument("the knock-out temperature must be positive");
    const auto it_c = out_flows.find(component);
    if (it_c == out_flows.end())
      throw std::invalid_argument("component '" + component + "' is not in the stream");
    const ComponentProperties& curve = Curve(component);
    const size_t n = time.size();
    if (line_pressure.size() != n)
      throw std::invalid_argument("the line pressure and the time have different lengths");
    for (const auto& [name, f] : out_flows)
      if (f.size() != n) throw std::invalid_argument("the flow of '" + name + "' and the time have different lengths");

    OutletCondensationResult r;
    r.component = component;
    r.pressure = pressure;
    r.temperature = temperature;

    // The largest vapour mole fraction the knock-out gas holds; >= 1: nothing
    // condenses (the vapour is above its saturation pressure, or above T_c).
    double y_sat = 1.0;
    if (temperature < curve.T_critical)
      y_sat = curve.p_sat.Evaluate(std::max(temperature, CurveFloor(curve))) / pressure;

    r.time = time;
    r.dew_point_line.assign(n, kNaN);
    r.dew_point_knockout.assign(n, kNaN);
    r.condensation_rate.assign(n, 0.0);
    std::map<std::string, std::vector<double>> gas_rate;  // per point, out of the knock-out [mol/s]
    std::vector<double> vapour_rate(n, 0.0);

    for (const auto& [name, f] : out_flows) gas_rate[name].assign(n, 0.0);
    for (size_t k = 0; k < n; ++k) {
      // The total flow sets the direction: a point where the gas goes into
      // the bed is a backflow and counts as zero, even when a trace of one
      // component points out (it would read as a pure vapour). Out of the
      // bed, a component whose own flow is negative (solver noise) counts
      // as zero.
      double net = 0.0;
      for (const auto& [name, f] : out_flows) net += f[k];
      if (!(net > 0.0)) continue;
      double total = 0.0;
      for (const auto& [name, f] : out_flows) {
        const double v = std::max(f[k], 0.0);
        gas_rate[name][k] = v;
        total += v;
      }
      const double n_c = gas_rate[component][k];
      vapour_rate[k] = n_c;
      if (!(total > 0.0) || !(n_c > 0.0)) continue;
      const double y_c = n_c / total;
      r.dew_point_line[k] = DewPointOn(curve, y_c * line_pressure[k]);
      r.dew_point_knockout[k] = DewPointOn(curve, y_c * pressure);
      if (y_sat < 1.0) {
        const double n_c_gas = y_sat / (1.0 - y_sat) * (total - n_c);
        const double liquid = std::max(0.0, n_c - n_c_gas);
        r.condensation_rate[k] = liquid;
        gas_rate[component][k] = n_c - liquid;
      }
    }

    auto integrate = [&](const std::vector<double>& v) {
      double s = 0.0;
      for (size_t k = 1; k < n; ++k) s += 0.5 * (v[k] + v[k - 1]) * (time[k] - time[k - 1]);
      return s;
    };
    r.vapour_out = integrate(vapour_rate);
    r.condensed = integrate(r.condensation_rate);
    if (r.vapour_out > 0.0) r.fraction_condensed = r.condensed / r.vapour_out;
    for (const auto& [name, v] : gas_rate) r.gas_out[name] = integrate(v);
    auto peak = [](const std::vector<double>& v) {
      double m = kNaN;
      for (double x : v)
        if (std::isfinite(x) && !(x <= m)) m = x;
      return m;
    };
    r.max_dew_point_line = peak(r.dew_point_line);
    r.max_dew_point_knockout = peak(r.dew_point_knockout);
    return r;
  }

  OutletCondensationResult OutletCondensation(const Simulation& sim, int step, const std::string& stream,
                                              const std::string& component, double pressure, double temperature,
                                              int cycle) {
    if (!sim.HasResults()) throw std::out_of_range("no results: run the simulation first");
    const int c = cycle < 0 ? sim.LastCycle() : cycle;

    // The endpoint: its bed end gives the sign of the flow out of the bed.
    std::optional<StreamInfo> info;
    for (const StreamInfo& s : sim.Streams())
      if (s.step == step && s.name == stream) info = s;
    if (!info)
      throw std::out_of_range("no stream '" + stream + "' on step " + std::to_string(step));
    const double out_sign = info->location == BoundaryLocation::BOTTOM ? -1.0 : 1.0;

    std::string source = "given";
    if (std::isnan(pressure)) {
      source = "default";
      pressure = kKnockoutDefaultPressure;
      // Endpoints() only reads; it is non-const because its handles are mutable.
      for (const auto& h : const_cast<Cycle&>(sim.Data().cycle).Endpoints()) {
        if (h.id != info->endpoint_id || h.log_name != stream) continue;
        const double p = VacuumPumpDischarge(h);
        if (p > 0.0) {
          pressure = p;
          source = "vacuum pump discharge";
        }
      }
    }

    const TimeSeries p_line = sim.StreamSeries(step, stream, "pressure", {}, c);
    std::map<std::string, std::vector<double>> flows;
    for (const std::string& name : sim.Components()) {
      TimeSeries f = sim.StreamSeries(step, stream, "molar_flow", name, c);
      if (f.time.size() != p_line.time.size())
        throw std::out_of_range("the molar flow of '" + name + "' and the pressure of stream '" + stream +
                                "' have different lengths");
      for (double& v : f.values) v *= out_sign;
      flows[name] = std::move(f.values);
    }
    OutletCondensationResult r =
        CondenseOutletStream(component, p_line.time, p_line.values, flows, pressure, temperature);
    r.cycle = c;
    r.step = step;
    r.stream = stream;
    r.pressure_source = source;
    return r;
  }

}  // namespace adsim
