/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// A pump stream's pressure setpoint: a control valve in front of the pump
// holds the bed-end pressure at a pressure profile while the pump can keep
// up, and the pump runs at its full (speed-limited) flow while it cannot.

#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/simulation.h"
#include "adsim/solver/step_end_pressure.h"

namespace adsim {
namespace {

// The Perez 2019 VSA column of test_pump_ultimate_pressure.cpp: coarse (20
// cells), one cycle, with the evacuation drawn through the bottom by a
// constant-power vacuum pump. Without a setpoint the pump takes the bed far
// below 2 kPa in the 300 s step; the blowdown leaves it at about 7.7 kPa.
struct Column {
  Simulation sim;
  int evac_index = 0;  // the evacuation's index in the cycle
  size_t pump = 0;     // endpoint ID
  std::string Leaf(const std::string& name) const { return "endpoint[" + std::to_string(pump) + "]." + name; }
};

void Build(Column& c) {
  c.sim.Load("test/fixtures/legacy/Perez2019_A_feed_loaded.json");
  UserData& d = c.sim.Data();
  size_t evacuation = 0;
  const auto& steps = d.cycle.step_list_;
  for (size_t s = 0; s < steps.size(); ++s)
    if (steps[s].step_name_ == "Evacuation") {
      evacuation = steps[s].id_;
      c.evac_index = static_cast<int>(s);
    }
  build::SetFlowBoundary(d, evacuation, "bottom", "outlet");
  c.pump = build::AddPumpStream(d, evacuation, "bottom", "Vacuum pump", "constant", "isothermal", "vacuum_pump");
  c.sim.RefreshParameters();
  const std::vector<std::pair<std::string, std::string>> values = {
      {"layer[1].cells", "20"},
      {"css.method", "0"},
      {"step[Evacuation].time", "300"},
      {"step[Evacuation].bottom[Vacuum pump].power", "100"},
      {"step[Evacuation].bottom[Vacuum pump].pump.eta_max", "0.7"},
      {"step[Evacuation].bottom[Vacuum pump].pump.discharge_pressure", "1e5"},
  };
  for (const auto& [path, text] : values) c.sim.SetParameterText(path, text);
}

// Turns the setpoint on, as a constant.
void SetSetpoint(Column& c, double p_set) {
  c.sim.SetParameterText(c.Leaf("use_setpoint"), "true");
  c.sim.RefreshParameters();
  c.sim.SetParameterText(c.Leaf("pressure"), std::to_string(p_set));
}

// Runs one cycle; returns the evacuation's end pressure at the pumped end.
double RunColumn(Column& c) {
  std::string error;
  EXPECT_TRUE(c.sim.Check(error)) << error;
  RunOptions options;
  options.cycles = 1;
  const RunResult r = c.sim.Run(options);
  EXPECT_TRUE(r.Ok()) << r.message;
  const std::vector<StepEndPressure> ends = c.sim.StepEndPressures(-1);
  EXPECT_EQ(ends.size(), 4u);
  return static_cast<size_t>(c.evac_index) < ends.size() ? ends[static_cast<size_t>(c.evac_index)].bottom
                                                          : std::nan("");
}

// The pumped-end pressure over the evacuation (time, pressure).
std::vector<std::pair<double, double>> EvacuationPressures(Column& c) {
  const std::vector<StepEndPressure> ends = c.sim.StepEndPressures(-1);
  const size_t e = static_cast<size_t>(c.evac_index);
  std::vector<std::pair<double, double>> out;
  if (e == 0 || e >= ends.size()) return out;
  const double t0 = ends[e - 1].time, t1 = ends[e].time;
  const TimeSeries s = c.sim.Series("pressure", {}, SeriesLocation::Bottom, 0.0, -1);
  for (size_t i = 0; i < s.time.size(); ++i)
    if (s.time[i] > t0 && s.time[i] <= t1) out.emplace_back(s.time[i] - t0, s.values[i]);
  return out;
}

// The pump's work over the evacuation of the last cycle [J]: its logged
// power, integrated.
double PumpEnergy(const Column& c) {
  const TimeSeries W = c.sim.EndpointSeries(c.pump, "compressor_power");
  if (W.time.size() < 2) return std::nan("");
  double energy = 0.0;
  for (size_t i = 1; i < W.time.size(); ++i)
    energy += 0.5 * (W.values[i] + W.values[i - 1]) * (W.time[i] - W.time[i - 1]);
  return energy;
}

}  // namespace

// The valve opening is 0 at the setpoint and on the far side of it, 1 a band
// or more on the pump's side, and C1 in between; the default band is 1 % of
// the setpoint, at least 100 Pa.
TEST(PumpSetpoint, WeightIsASmoothProportionalBand) {
  EXPECT_DOUBLE_EQ(PumpSetpointBand(1e5, 0.0), 1e3);
  EXPECT_DOUBLE_EQ(PumpSetpointBand(5e3, 0.0), kPumpSetpointMinBand);
  EXPECT_DOUBLE_EQ(PumpSetpointBand(1e5, 250.0), 250.0);

  const double p_set = 1e4, band = 200.0;
  // Vacuum pump (outlet): open above the setpoint.
  EXPECT_EQ(PumpSetpointWeight(p_set, p_set, band, true), 0.0);
  EXPECT_EQ(PumpSetpointWeight(p_set - 50.0, p_set, band, true), 0.0);
  EXPECT_EQ(PumpSetpointWeight(p_set + band, p_set, band, true), 1.0);
  EXPECT_DOUBLE_EQ(PumpSetpointWeight(p_set + 0.5 * band, p_set, band, true), 0.5);
  // Compressor (inlet): open below the setpoint.
  EXPECT_EQ(PumpSetpointWeight(p_set, p_set, band, false), 0.0);
  EXPECT_EQ(PumpSetpointWeight(p_set + 50.0, p_set, band, false), 0.0);
  EXPECT_EQ(PumpSetpointWeight(p_set - band, p_set, band, false), 1.0);

  // Value and slope continuous at the band's ends; non-decreasing.
  const double h = 1e-4;
  for (double P : {p_set, p_set + band}) {
    const double below = PumpSetpointWeight(P - h, p_set, band, true);
    const double at = PumpSetpointWeight(P, p_set, band, true);
    const double above = PumpSetpointWeight(P + h, p_set, band, true);
    EXPECT_NEAR((at - below) / h, (above - at) / h, 1e-6) << "P = " << P;
  }
  double last = 0.0;
  for (double P = p_set - band; P < p_set + 2 * band; P += 1.0) {
    const double w = PumpSetpointWeight(P, p_set, band, true);
    EXPECT_GE(w, last);
    last = w;
  }
}

// The setpoint is off on a new pump stream and on a deck saved before it
// existed. Turning it on lists the profile and the band; the profile takes
// the pressure-profile kinds; a bad value fails the checks; it saves and loads.
TEST(PumpSetpoint, IsAnOptionalEndpointProfile) {
  Column c;
  Build(c);
  ASSERT_NE(c.sim.Parameters().Find(c.Leaf("use_setpoint")), nullptr);
  EXPECT_EQ(c.sim.GetParameter(c.Leaf("use_setpoint")), 0.0);
  EXPECT_EQ(c.sim.Parameters().Find(c.Leaf("pressure")), nullptr);
  EXPECT_EQ(c.sim.Parameters().Find(c.Leaf("proportional_band")), nullptr);

  SetSetpoint(c, 4e3);
  ASSERT_NE(c.sim.Parameters().Find(c.Leaf("pressure")), nullptr);
  ASSERT_NE(c.sim.Parameters().Find("step[Evacuation].bottom[Vacuum pump].proportional_band"), nullptr);
  EXPECT_EQ(c.sim.GetParameter(c.Leaf("pressure")), 4e3);
  EXPECT_EQ(c.sim.GetParameter(c.Leaf("proportional_band")), 0.0);

  // A ramp: the constant carries over to its end.
  std::string err;
  ASSERT_TRUE(SetProfileKind(c.sim.Data(), c.pump, ProfileTarget::Pressure, BoundaryValueType::EXPONENTIAL, err))
      << err;
  c.sim.RefreshParameters();
  EXPECT_EQ(c.sim.Parameters().Find(c.Leaf("pressure")), nullptr);
  ASSERT_NE(c.sim.Parameters().Find(c.Leaf("pressure_exponential_end")), nullptr);
  EXPECT_EQ(c.sim.GetParameter(c.Leaf("pressure_exponential_end")), 4e3);

  // Saved and loaded.
  c.sim.SetParameterText(c.Leaf("proportional_band"), "250");
  Simulation copy;
  copy.LoadJson(c.sim.ToJson());
  EXPECT_EQ(copy.GetParameter(c.Leaf("use_setpoint")), 1.0);
  EXPECT_EQ(copy.GetParameter(c.Leaf("pressure_exponential_end")), 4e3);
  EXPECT_EQ(copy.GetParameter(c.Leaf("proportional_band")), 250.0);

  // Bad values.
  c.sim.SetParameterText(c.Leaf("proportional_band"), "-1");
  EXPECT_FALSE(c.sim.Check(err));
  EXPECT_NE(err.find("proportional band"), std::string::npos) << err;
  c.sim.SetParameterText(c.Leaf("proportional_band"), "0");
  c.sim.SetParameterText(c.Leaf("pressure_exponential_end"), "0");
  err.clear();
  EXPECT_FALSE(c.sim.Check(err));
  EXPECT_NE(err.find("setpoint"), std::string::npos) << err;
}

// A pump with ample capacity draws the bed down to the setpoint and holds it
// inside the proportional band, where without a setpoint it goes far below.
TEST(PumpSetpoint, HoldsTheSetpoint) {
  const double p_set = 4e3;  // below the blowdown's end (~7.7 kPa)
  Column free;
  Build(free);
  const double p_free = RunColumn(free);
  EXPECT_LT(p_free, 0.5 * p_set);

  Column held;
  Build(held);
  SetSetpoint(held, p_set);
  const double p_end = RunColumn(held);
  const double band = PumpSetpointBand(p_set, 0.0);
  EXPECT_GE(p_end, p_set);
  EXPECT_LE(p_end, p_set + band);
  // Never below the setpoint, and settled by the last fifth of the step.
  const auto series = EvacuationPressures(held);
  ASSERT_FALSE(series.empty());
  for (const auto& [t, P] : series) {
    EXPECT_GE(P, p_set * (1.0 - 1e-6)) << "t = " << t;
    if (t >= 0.8 * 300.0) EXPECT_LE(P, p_set + band) << "t = " << t;
  }
  // The pump uses less energy once the valve throttles it.
  EXPECT_LT(PumpEnergy(held), PumpEnergy(free));
}

// A pump too small to reach the setpoint in the step runs at its full flow:
// the bed follows the same path as with no setpoint.
TEST(PumpSetpoint, ASlowPumpRunsAtItsSpeed) {
  const char* speed = "2e-5";  // m3/s: leaves the bed well above 4 kPa after 300 s
  Column free;
  Build(free);
  free.sim.SetParameterText("step[Evacuation].bottom[Vacuum pump].pump.speed", speed);
  const double p_free = RunColumn(free);

  const double p_set = 4e3;
  Column held;
  Build(held);
  held.sim.SetParameterText("step[Evacuation].bottom[Vacuum pump].pump.speed", speed);
  SetSetpoint(held, p_set);
  const double p_end = RunColumn(held);
  ASSERT_GT(p_free, p_set + PumpSetpointBand(p_set, 0.0));
  EXPECT_NEAR(p_end, p_free, 1e-6 * p_free);
}

}  // namespace adsim
