/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Drying KPIs: the water content and the dew point of the product gas, from
// the endpoint logs and the KPI quadratures (objects/humidity.h has the
// conversions). Results only: the solver does not read them.
//
// Pressure basis. A dew point needs a pressure:
//   line  the pressure at the bed end of the endpoint at the same instant
//         (StreamData::pressure_boundary_; a pressure boundary's set value).
//         Upstream of a valve stream's valve.
//   atm   1 atm (constants::kStandardAtmosphere): the gas expanded to 1 atm,
//         as an atmospheric hygrometer reads it. Names end in _atm.
//
// Curve. Below the triple point the KPIs are frost points (over ice), or dew
// points over supercooled water with DewPointCurve::LIQUID (kpi_config.h).
//
// Floor. Almost dry gas has a dew point far below any hygrometer's range, set
// by the solver tolerances, and a mole fraction of 0 (or a round-off below it)
// has none. The KPIs count such a gas at the floor
// (KPIConfig::dew_point_floor), so that the time average does not depend on
// the noise. The time series have no floor.

#include <limits>
#include <string>
#include <vector>

#include "adsim/objects/humidity.h"
#include "adsim/solver/kpi_config.h"

namespace adsim {

  class StreamData;
  class KPIParams;

  enum class DewPointPressure { LINE, ATMOSPHERE };

  // The curve of objects/humidity.h for a setting.
  humidity::SaturationCurve SaturationCurveOf(DewPointCurve curve);

  // Dew or frost point [K] of a gas with the mole fraction y of water at P
  // [Pa], not below `floor` (nor below the lowest temperature of the curve).
  // y outside [0, 1] is moved to the limit. NaN for a y or P that is not
  // finite, P <= 0, or a partial pressure above the critical pressure.
  double DewPointWithFloor(double y, double P, DewPointCurve curve, double floor);

  // The water content [ppmv] and the dew or frost point [K] of one logged
  // endpoint at each of its logged times, from the logged mole fraction of
  // water. Empty when the log has no water. The ppmv is 1e6 y as logged; the
  // dew point is NaN where y has none (y <= 0, or below the curve).
  std::vector<double> WaterPpmvSeries(const StreamData& data);
  std::vector<double> DewPointSeries(const StreamData& data, DewPointCurve curve, DewPointPressure basis);

  // Extremes and time integral of the dew point of one endpoint over its
  // logged step. Times at which gas enters the bed through the endpoint do
  // not count: that is not product gas. NaN and a duration of 0 without water
  // or without a time that counts.
  struct EndpointDryness {
    double max_ppmv = std::numeric_limits<double>::quiet_NaN();           // [ppmv]
    double max_dew_point = std::numeric_limits<double>::quiet_NaN();      // [K] line pressure
    double max_dew_point_atm = std::numeric_limits<double>::quiet_NaN();  // [K] 1 atm
    double dew_point_time = 0.0;      // [K s] trapezoid of the dew point over the logged times
    double dew_point_time_atm = 0.0;  // [K s]
    double duration = 0.0;            // [s] of those integrals
  };
  EndpointDryness ComputeEndpointDryness(const StreamData& data, BoundaryLocation location, DewPointCurve curve,
                                         double floor);

  // The drying KPIs of the gas that leaves through the product endpoints of
  // one component at one logged cycle (the KPIRecord fields of the same names;
  // see there). All NaN without water in the fluid, on a liquid deck and when
  // the component's KPI configuration is incomplete.
  struct DryingKPIs {
    double product_water_ppmv = std::numeric_limits<double>::quiet_NaN();
    double product_dew_point = std::numeric_limits<double>::quiet_NaN();
    double product_dew_point_atm = std::numeric_limits<double>::quiet_NaN();
    double dew_point_mean = std::numeric_limits<double>::quiet_NaN();
    double dew_point_mean_atm = std::numeric_limits<double>::quiet_NaN();
    double dew_point_max = std::numeric_limits<double>::quiet_NaN();
    double dew_point_max_atm = std::numeric_limits<double>::quiet_NaN();
  };
  DryingKPIs ComputeDryingKPIs(const KPIParams& params, DewPointCurve curve, double floor);

}  // namespace adsim
