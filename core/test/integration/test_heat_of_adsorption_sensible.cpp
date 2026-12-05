// The isosteric_rt_sensible heat-of-adsorption convention (Ward & Pini 2022,
// Eq. A4): heat per mole adsorbed -dU + R T + (Cpg_m - Cpa) T, with Cpg_m the
// molar heat capacity of the local gas mixture.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>

#include "adsim/simulation.h"

namespace adsim {

namespace {

const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";

// The Ward 2022 100 ccm breakthrough (CO2 into helium), short and coarse.
Simulation ShortWard(int convention) {
  Simulation sim = Simulation::FromFile((kExamples / "Ward2022_Q100ccm.json").string());
  for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 20;
  sim.SetParameter("step[1].time", 1500.0);
  sim.SetParameter("fluid.heat_of_adsorption_convention", convention);
  return sim;
}

constexpr int kIsostericRt = 2;
constexpr int kIsostericRtSensible = 3;
// [K] Measured 2.8e-3 K: the integration error between two step sequences.
// The term itself lowers the peak rise at z = L/4 by 2.3 K (13.8 to 11.5 K).
constexpr double kEqualCpTolerance = 0.02;

TimeSeries Temperature(const Simulation& sim) { return sim.Series("temperature", "", SeriesLocation::Top); }

// s at time t, linear between its samples.
double At(const TimeSeries& s, double t) {
  const auto it = std::lower_bound(s.time.begin(), s.time.end(), t);
  if (it == s.time.begin()) return s.values.front();
  if (it == s.time.end()) return s.values.back();
  const size_t i = static_cast<size_t>(it - s.time.begin());
  const double w = (t - s.time[i - 1]) / (s.time[i] - s.time[i - 1]);
  return s.values[i - 1] + w * (s.values[i] - s.values[i - 1]);
}

}  // namespace

// Gas and adsorbed phase with one molar heat capacity: the extra term is zero
// (to rounding: the gas's molar heat capacity is rebuilt from its mass-specific
// value), so the run is the isosteric_rt run. The rounding is enough for the
// adaptive time stepper to take different steps (1119 and 1156 samples), so
// the outlet temperatures are compared at the isosteric_rt sample times, with
// the other run interpolated: they agree to the integration error, about 1 %
// of the effect of the term with the deck's own heat capacities.
TEST(HeatOfAdsorptionSensible, EqualHeatCapacitiesGiveIsostericRt) {
  auto equal_cp = [](Simulation& sim) {
    const double cpa = sim.GetParameter("fluid.adsorbed_heat_capacity[CarbonDioxide]");
    sim.SetParameter("fluid.gas_heat_capacity[CarbonDioxide]", cpa);
    sim.SetParameter("fluid.gas_heat_capacity[Helium]", cpa);
  };
  Simulation rt = ShortWard(kIsostericRt);
  Simulation sensible = ShortWard(kIsostericRtSensible);
  equal_cp(rt);
  equal_cp(sensible);
  ASSERT_TRUE(rt.Run().Ok());
  ASSERT_TRUE(sensible.Run().Ok());
  const TimeSeries a = Temperature(rt), b = Temperature(sensible);
  ASSERT_GT(a.values.size(), 100u);
  ASSERT_GT(b.values.size(), 100u);
  double worst = 0.0;
  for (size_t i = 0; i < a.time.size(); ++i) worst = std::max(worst, std::abs(a.values[i] - At(b, a.time[i])));
  std::printf("  max |T_rt - T_sensible| = %.3e K\n", worst);
  EXPECT_LT(worst, kEqualCpTolerance);
}

// CO2 adsorbing from helium: the gas's molar heat capacity is far below the
// adsorbed CO2's, so the term is negative and the bed heats less.
TEST(HeatOfAdsorptionSensible, LightCarrierLowersTheTemperatureRise) {
  Simulation rt = ShortWard(kIsostericRt);
  Simulation sensible = ShortWard(kIsostericRtSensible);
  ASSERT_TRUE(rt.Run().Ok());
  ASSERT_TRUE(sensible.Run().Ok());
  const auto& layer = rt.Data().bed.layers_.layers_.front();
  const double z = 0.25 * layer.domain_.length;
  const auto peak = [z](const Simulation& sim) {
    const auto v = sim.Series("temperature", "", SeriesLocation::Position, z).values;
    return *std::max_element(v.begin(), v.end());
  };
  const double rise_rt = peak(rt) - 293.0, rise_sensible = peak(sensible) - 293.0;
  std::printf("  peak rise at z = L/4: isosteric_rt %.3f K, isosteric_rt_sensible %.3f K\n", rise_rt, rise_sensible);
  EXPECT_GT(rise_rt, 1.0);
  EXPECT_LT(rise_sensible, rise_rt);
  EXPECT_GT(rise_sensible, 0.5 * rise_rt);
}

}  // namespace adsim
