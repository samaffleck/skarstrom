/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The pumping speed of a vacuum pump stream (endpoint[N].pump.speed): the
// smooth minimum of the power-driven flow and the speed, the registry leaf,
// and the opening of a constant-power pump on a bed at about its discharge
// pressure, where the power alone drives a near-unbounded flow (issue #250).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

// The Perez 2019 deck as it was before the paper replication moved it to the
// rig's 298 K, N2-saturated start and measured adsorption pressure
// (2026-12-05): test/fixtures/legacy/Perez2019_A_feed_loaded.json, held at
// 293 K as this test was measured. It checks the pump, not the paper.
const std::filesystem::path kLegacyDeck =
  std::filesystem::current_path() / "test" / "fixtures" / "legacy" / "Perez2019_A_feed_loaded.json";
const std::string kPump = "step[Blowdown].top[Vacuum pump]";

// The Perez 2019 VSA column, coarse (20 cells), with the blowdown drawn
// through the top by a constant-power vacuum pump that discharges at 1 bar.
// The blowdown opens on the bed at the end of the feed, at about 1 bar: a
// pressure ratio of about 1.
struct Column {
  Simulation sim;
  int blowdown = 0;  // index in the cycle
  size_t pump = 0;   // endpoint ID
};

void Build(Column& c, const std::string& speed) {
  c.sim.Load(kLegacyDeck.string());
  c.sim.SetParameter("bed.ambient_temperature", 293.0);
  c.sim.SetParameter("wall.fixed_temperature", 293.0);
  UserData& d = c.sim.Data();
  const auto& steps = d.cycle.step_list_;
  size_t blowdown_id = 0;
  for (size_t s = 0; s < steps.size(); ++s)
    if (steps[s].step_name_ == "Blowdown") {
      blowdown_id = steps[s].id_;
      c.blowdown = static_cast<int>(s);
    }
  build::SetFlowBoundary(d, blowdown_id, "top", "outlet");
  c.pump = build::AddPumpStream(d, blowdown_id, "top", "Vacuum pump", "constant", "isothermal", "vacuum_pump");
  c.sim.RefreshParameters();
  const std::vector<std::pair<std::string, std::string>> values = {
      {"layer[1].cells", "20"},
      {"css.method", "0"},
      {kPump + ".power", "10"},
      {kPump + ".pump.eta_max", "0.8"},
      {kPump + ".pump.discharge_pressure", "1e5"},
      {kPump + ".pump.speed", speed},
  };
  for (const auto& [path, text] : values) c.sim.SetParameterText(path, text);
}

struct PumpRun {
  double peak_flow = 0.0;   // largest |molar flow| through the pump [mol/s]
  double peak_ratio = 0.0;  // largest |molar flow| R T / (P S) (speed runs)
  double max_power = 0.0;   // largest logged power [W]
  double moles = 0.0;       // moles drawn in the blowdown
  double end_pressure = 0.0;
};

PumpRun RunColumn(Column& c, double speed) {
  std::string error;
  EXPECT_TRUE(c.sim.Check(error)) << error;
  RunOptions options;
  options.cycles = 1;
  const RunResult r = c.sim.Run(options);
  EXPECT_TRUE(r.Ok()) << r.message;

  PumpRun out;
  const TimeSeries n = c.sim.EndpointSeries(c.pump, "molar_flow_rate");
  const TimeSeries T = c.sim.EndpointSeries(c.pump, "temperature");
  const TimeSeries P = c.sim.EndpointSeries(c.pump, "pressure");
  const TimeSeries W = c.sim.EndpointSeries(c.pump, "compressor_power");
  EXPECT_GT(n.time.size(), 2u);
  EXPECT_EQ(n.time.size(), P.time.size());
  for (size_t i = 0; i < n.time.size(); ++i) {
    out.peak_flow = std::max(out.peak_flow, std::abs(n.values[i]));
    if (speed > 0.0)
      out.peak_ratio = std::max(out.peak_ratio,
                                std::abs(n.values[i]) * constants::kIdealGasConstant * T.values[i] / (P.values[i] * speed));
    out.max_power = std::max(out.max_power, W.values[i]);
    if (i > 0) out.moles += 0.5 * (std::abs(n.values[i]) + std::abs(n.values[i - 1])) * (n.time[i] - n.time[i - 1]);
  }
  out.end_pressure = P.values.back();
  return out;
}

}  // namespace

// Off (S <= 0) returns the power-driven flow; otherwise exactly the minimum
// away from the crossover, never above either argument, non-decreasing, and
// C1 where the blend meets the two branches.
TEST(PumpSpeed, SmoothMinimum) {
  EXPECT_EQ(SpeedLimitedFlow(3.0, 0.0), 3.0);
  EXPECT_EQ(SpeedLimitedFlow(3.0, -1.0), 3.0);
  const double S = 2e-4;
  EXPECT_EQ(SpeedLimitedFlow(10 * S, S), S);
  EXPECT_EQ(SpeedLimitedFlow(0.5 * S, S), 0.5 * S);
  EXPECT_EQ(SpeedLimitedFlow(0.0, S), 0.0);

  const double d = kPumpSpeedBlend * S;
  double last = -1.0;
  for (double q = 0.0; q < 2 * S; q += S / 1000) {
    const double m = SpeedLimitedFlow(q, S);
    EXPECT_LE(m, std::min(q, S) * (1 + 1e-12));
    EXPECT_GE(m, std::min(q, S) - 0.25 * d * (1 + 1e-12));
    EXPECT_GE(m, last);
    last = m;
  }
  const double h = 1e-6 * d;
  for (double q : {S - d, S + d}) {
    const double below = SpeedLimitedFlow(q - h, S), at = SpeedLimitedFlow(q, S), above = SpeedLimitedFlow(q + h, S);
    EXPECT_NEAR(below, at, 2 * h);
    EXPECT_NEAR(above, at, 2 * h);
    EXPECT_NEAR((at - below) / h, (above - at) / h, 1e-4) << "q - S = " << q - S;
  }
}

// The leaf is listed on a vacuum pump stream, defaults to 0 (off), survives
// a save and a load, and a negative value fails the checks.
TEST(PumpSpeed, IsARegistryLeafThatDefaultsToOff) {
  Column c;
  Build(c, "0");
  const std::string path = "endpoint[" + std::to_string(c.pump) + "].pump.speed";
  ASSERT_NE(c.sim.Parameters().Find(path), nullptr);
  ASSERT_NE(c.sim.Parameters().Find(kPump + ".pump.speed"), nullptr);
  EXPECT_EQ(c.sim.GetParameter(path), 0.0);

  c.sim.SetParameterText(path, "2e-4");
  Simulation copy;
  copy.LoadJson(c.sim.ToJson());
  EXPECT_EQ(copy.GetParameter(path), 2e-4);

  c.sim.SetParameterText(path, "-1");
  std::string error;
  EXPECT_FALSE(c.sim.Check(error));
  EXPECT_NE(error.find("speed"), std::string::npos) << error;
}

// Opened on the bed at about 1 bar, the constant-power pump draws the capped
// flow of the regularised head factor; with a speed the flow stays within
// S P / (R T), the logged power stays within the set power, and the pump
// still empties the bed to a similar pressure.
TEST(PumpSpeed, LimitsTheOpeningFlowOfAConstantPowerPump) {
  Column free;
  Build(free, "0");
  const PumpRun f = RunColumn(free, 0.0);

  const double S = 2e-4;
  Column limited;
  Build(limited, std::to_string(S));
  const PumpRun s = RunColumn(limited, S);

  std::printf("[PUMPSPEED] peak flow free %.4g limited %.4g mol/s; peak ratio %.4f; max power %.4g W; moles %.4g / %.4g; end P %.4g / %.4g Pa\n",
              f.peak_flow, s.peak_flow, s.peak_ratio, s.max_power, f.moles, s.moles, f.end_pressure, s.end_pressure);
  EXPECT_LE(s.peak_ratio, 1.0 + 1e-6);
  EXPECT_GT(s.peak_ratio, 0.9);  // the speed is reached
  EXPECT_GT(f.peak_flow, 10 * s.peak_flow) << "free " << f.peak_flow << " limited " << s.peak_flow;
  EXPECT_LE(s.max_power, 10.0 * (1 + 1e-9));
  EXPECT_GT(s.moles, 0.5 * f.moles);
  EXPECT_LT(s.end_pressure, 0.5e5);
}

}  // namespace adsim
