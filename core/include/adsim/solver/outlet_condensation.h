/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Condensation in the line after the column: the dew point of the gas that
// leaves the bed through one endpoint, and the vapour that a knock-out drum
// at a set pressure and temperature takes out of it.
//
// In a humid VSA or TVSA cycle the water-rich gas drawn from the bed at
// vacuum is compressed back to atmospheric pressure by the vacuum pump and
// cooled. It is far below its dew point in the bed and far above it after the
// pump: the water condenses downstream, not in the column. The in-bed models
// (the liquid hold-up on the solid and the wall film) do not see this.
//
// This is a post-processing calculation on the logged stream of one step: it
// changes nothing in the run, and the gas the bed sees is unchanged. At each
// logged point the gas leaving the bed (the per-component molar flows out of
// the bed; a point whose total flow goes into the bed, a backflow, counts as
// zero) is flashed at the
// knock-out pressure P and temperature T. Only the condensing component c
// forms a liquid; the other gases do not dissolve in it. With
//   y_sat = p_sat,c(T) / P,
// the gas leaving the knock-out holds at most
//   n_c,gas = y_sat / (1 - y_sat) * sum_{i != c} n_i
// of the component, and the rest condenses:
//   n_c,liquid = max(0, n_c - n_c,gas).
// When p_sat,c(T) >= P (or T is at or above the critical temperature) nothing
// condenses. The rates are integrated over the step with the trapezoidal
// rule. The dew point of the gas is the temperature at which p_sat,c equals
// its partial pressure y_c P: once at the line pressure (the bed-end
// pressure, before any pump) and once at the knock-out pressure.

#include <limits>
#include <map>
#include <string>
#include <vector>

namespace adsim {

  class Simulation;

  // The default knock-out temperature [K], and the default knock-out
  // pressure [Pa] for an endpoint without a vacuum pump in use.
  inline constexpr double kKnockoutDefaultTemperature = 298.15;
  inline constexpr double kKnockoutDefaultPressure = 101325.0;

  // Dew point [K] of a component at its partial pressure [Pa]: the
  // temperature at which its saturation pressure (SaturationPressure) equals
  // the partial pressure. NaN for a component without a saturation curve, a
  // partial pressure that is not positive, and a partial pressure at or above
  // the critical pressure. Below 0.75 T_triple, where the curve is clamped,
  // the result is 0.75 T_triple.
  double DewPoint(const std::string& component, double partial_pressure);

  struct OutletCondensationResult {
    std::string component;   // the condensing component
    int cycle = -1;
    int step = -1;
    std::string stream;      // the BoundaryLog name of the endpoint
    double pressure = std::numeric_limits<double>::quiet_NaN();     // knock-out pressure [Pa]
    double temperature = std::numeric_limits<double>::quiet_NaN();  // knock-out temperature [K]
    // Where the knock-out pressure comes from: "given", "vacuum pump
    // discharge" (the endpoint's vacuum pump, when one is in use) or
    // "default" (kKnockoutDefaultPressure).
    std::string pressure_source;

    // Totals over the step [mol]. vapour_out is the component that left the
    // bed through the endpoint; condensed the part the knock-out removes.
    double vapour_out = 0.0;
    double condensed = 0.0;
    // condensed / vapour_out [-]; NaN when no vapour left the bed.
    double fraction_condensed = std::numeric_limits<double>::quiet_NaN();
    // The gas that leaves the knock-out, per component [mol] (every
    // component, the condensing one with its condensed part removed).
    std::map<std::string, double> gas_out;

    // The highest dew point over the step [K], at the line pressure and at
    // the knock-out pressure (NaN when the component never left the bed).
    double max_dew_point_line = std::numeric_limits<double>::quiet_NaN();
    double max_dew_point_knockout = std::numeric_limits<double>::quiet_NaN();

    // Per logged point: time since the step start [s], the dew points [K]
    // (NaN while no gas leaves the bed) and the condensation rate [mol/s].
    std::vector<double> time;
    std::vector<double> dew_point_line;
    std::vector<double> dew_point_knockout;
    std::vector<double> condensation_rate;
  };

  // The flash on given series (all of the same length as `time`):
  // `out_flows` the molar flow of each component out of the bed [mol/s]
  // (a point whose total is not positive, a backflow, counts as zero, and so
  // does a negative component flow at the other points) and `line_pressure` the
  // pressure of the gas at the endpoint [Pa]. Throws std::invalid_argument
  // when `component` is not in `out_flows`, when it has no saturation curve,
  // when the lengths differ, or when pressure or temperature is not positive.
  OutletCondensationResult CondenseOutletStream(const std::string& component, const std::vector<double>& time,
                                                const std::vector<double>& line_pressure,
                                                const std::map<std::string, std::vector<double>>& out_flows,
                                                double pressure, double temperature);

  // The same on the logged stream `stream` of step `step` (a name of
  // Simulation::Streams()) at one cycle (-1 = the last logged one) of the
  // last run: the out-of-bed flows are the logged per-component molar flows
  // with the sign that leaves the bed at that end, the line pressure the
  // logged endpoint pressure. A NaN `pressure` takes the discharge pressure
  // of the endpoint's vacuum pump when one is in use, else
  // kKnockoutDefaultPressure. Throws std::out_of_range when the stream or the
  // cycle has no log data, std::invalid_argument as CondenseOutletStream.
  OutletCondensationResult OutletCondensation(const Simulation& sim, int step, const std::string& stream,
                                              const std::string& component,
                                              double pressure = std::numeric_limits<double>::quiet_NaN(),
                                              double temperature = kKnockoutDefaultTemperature, int cycle = -1);

}  // namespace adsim
