/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/kpi_drying.h"

#include <algorithm>
#include <cmath>

#include "adsim/math/constants.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/log.h"

namespace adsim {

  namespace {
    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    const std::string kWater = "Water";

    // The logged mole fraction of water, or nullptr when the endpoint has none
    // (or when its log is not complete).
    const std::vector<double>* WaterFraction(const StreamData& data) {
      const auto it = data.mole_fraction_boundary_.find(kWater);
      if (it == data.mole_fraction_boundary_.end() || it->second.size() != data.time_series_.size()) return nullptr;
      return &it->second;
    }

    // The larger value; a NaN does not count.
    void TakeMax(double& extreme, double v) {
      if (std::isfinite(v) && !(v <= extreme)) extreme = v;
    }
  }  // namespace

  humidity::SaturationCurve SaturationCurveOf(DewPointCurve curve) {
    return curve == DewPointCurve::LIQUID ? humidity::SaturationCurve::LIQUID : humidity::SaturationCurve::AUTOMATIC;
  }

  double DewPointWithFloor(double y, double P, DewPointCurve curve, double floor) {
    if (!std::isfinite(y) || !std::isfinite(P) || !(P > 0.0)) return kNaN;
    const humidity::SaturationCurve c = SaturationCurveOf(curve);
    const double lowest = curve == DewPointCurve::LIQUID ? humidity::kLiquidMinTemperature : humidity::kIceMinTemperature;
    const double T_floor = std::max(floor, lowest);
    y = std::clamp(y, 0.0, 1.0);
    if (y * P <= humidity::SaturationPressure(lowest, c)) return T_floor;
    const double T = humidity::DewOrFrostPoint(y, P, c);
    return std::isfinite(T) ? std::max(T, T_floor) : kNaN;
  }

  std::vector<double> WaterPpmvSeries(const StreamData& data) {
    std::vector<double> out;
    const std::vector<double>* y = WaterFraction(data);
    if (!y) return out;
    out.reserve(y->size());
    for (double v : *y) out.push_back(1e6 * v);
    return out;
  }

  std::vector<double> DewPointSeries(const StreamData& data, DewPointCurve curve, DewPointPressure basis) {
    std::vector<double> out;
    const std::vector<double>* y = WaterFraction(data);
    const auto& P = data.pressure_boundary_;
    if (!y || (basis == DewPointPressure::LINE && P.size() != y->size())) return out;
    const humidity::SaturationCurve c = SaturationCurveOf(curve);
    out.reserve(y->size());
    for (size_t j = 0; j < y->size(); ++j)
      out.push_back(humidity::DewOrFrostPoint(
          (*y)[j], basis == DewPointPressure::LINE ? P[j] : constants::kStandardAtmosphere, c));
    return out;
  }

  EndpointDryness ComputeEndpointDryness(const StreamData& data, BoundaryLocation location, DewPointCurve curve,
                                         double floor) {
    EndpointDryness out;
    const std::vector<double>* y = WaterFraction(data);
    const auto& t = data.time_series_;
    const auto& P = data.pressure_boundary_;
    const auto& n = data.molar_flow_;
    if (!y || P.size() != t.size() || n.size() != t.size()) return out;
    // Molar flow is positive along the bed axis: into the bed at the bottom.
    const double into = location == BoundaryLocation::BOTTOM ? 1.0 : -1.0;
    double line_before = kNaN, atm_before = kNaN;  // at the sample before; NaN when it does not count
    for (size_t j = 0; j < t.size(); ++j) {
      double line = kNaN, atm = kNaN;
      if (!(into * n[j] > 0.0)) {
        line = DewPointWithFloor((*y)[j], P[j], curve, floor);
        atm = DewPointWithFloor((*y)[j], constants::kStandardAtmosphere, curve, floor);
      }
      if (std::isfinite(line) && std::isfinite(atm)) {
        TakeMax(out.max_ppmv, 1e6 * std::max((*y)[j], 0.0));
        TakeMax(out.max_dew_point, line);
        TakeMax(out.max_dew_point_atm, atm);
        if (j > 0 && std::isfinite(line_before) && std::isfinite(atm_before)) {
          const double dt = t[j] - t[j - 1];
          out.dew_point_time += 0.5 * (line_before + line) * dt;
          out.dew_point_time_atm += 0.5 * (atm_before + atm) * dt;
          out.duration += dt;
        }
      }
      line_before = line;
      atm_before = atm;
    }
    return out;
  }

  DryingKPIs ComputeDryingKPIs(const KPIParams& params, DewPointCurve curve, double floor) {
    DryingKPIs out;
    const BoundaryLog& b_log = params.b_log_;
    if (params.eq_log_.GetEquationOfState().liquid || !params.Check()) return out;

    double moles = 0.0, water = 0.0;                 // [mol] that left, net
    double weight = 0.0, pressure = 0.0;             // flow-weighted mean line pressure
    double integral = 0.0, integral_atm = 0.0, duration = 0.0;
    bool any = false;
    for (const auto& ep : params.product_endpoints) {
      const StreamData* d = b_log.GetStreamData(params.cycle_index_, ep.step_index, ep.endpoint_name);
      if (!d || !WaterFraction(*d)) continue;
      any = true;
      moles -= EndpointMolesIn(b_log, params.cycle_index_, ep, params.integration_);
      water -= EndpointComponentMolesIn(b_log, params.cycle_index_, ep, kWater, params.integration_);

      const auto& t = d->time_series_;
      const auto& P = d->pressure_boundary_;
      const auto& n = d->molar_flow_;
      if (P.size() == t.size() && n.size() == t.size()) {
        const double out_sign = ep.location == BoundaryLocation::BOTTOM ? -1.0 : 1.0;
        for (size_t j = 1; j < t.size(); ++j) {
          const double a = std::max(out_sign * n[j - 1], 0.0), b = std::max(out_sign * n[j], 0.0);
          weight += 0.5 * (a + b) * (t[j] - t[j - 1]);
          pressure += 0.5 * (a * P[j - 1] + b * P[j]) * (t[j] - t[j - 1]);
        }
      }

      const EndpointDryness e = ComputeEndpointDryness(*d, ep.location, curve, floor);
      integral += e.dew_point_time;
      integral_atm += e.dew_point_time_atm;
      duration += e.duration;
      TakeMax(out.dew_point_max, e.max_dew_point);
      TakeMax(out.dew_point_max_atm, e.max_dew_point_atm);
    }
    if (!any) return out;
    if (duration > 0.0) {
      out.dew_point_mean = integral / duration;
      out.dew_point_mean_atm = integral_atm / duration;
    }
    bool ok = true;
    // Dry to round-off is 0 ppmv, not a small negative number.
    const double y = std::max(KPIRatio(water, moles, ok), 0.0);
    if (!ok) return out;
    out.product_water_ppmv = 1e6 * y;
    out.product_dew_point_atm = DewPointWithFloor(y, constants::kStandardAtmosphere, curve, floor);
    if (weight > 0.0) out.product_dew_point = DewPointWithFloor(y, pressure / weight, curve, floor);
    return out;
  }

}  // namespace adsim
