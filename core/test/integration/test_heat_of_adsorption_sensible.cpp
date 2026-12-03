// The isosteric_rt_sensible heat-of-adsorption convention (Ward & Pini 2022,
// Eq. A4): heat per mole adsorbed -dU + R T + (Cpg_m - Cpa) T, with Cpg_m the
// molar heat capacity of the local gas mixture.

#include <gtest/gtest.h>

#include <algorithm>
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

std::vector<double> Temperature(const Simulation& sim) {
  return sim.Series("temperature", "", SeriesLocation::Top).values;
}

}  // namespace

// Gas and adsorbed phase with one molar heat capacity: the extra term is zero
// (to rounding: the gas's molar heat capacity is rebuilt from its mass-specific
// value), so the run is the isosteric_rt run to within 1e-8 K.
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
  const auto a = Temperature(rt), b = Temperature(sensible);
  ASSERT_FALSE(a.empty());
  ASSERT_EQ(a.size(), b.size());
  for (size_t i = 0; i < a.size(); ++i) ASSERT_NEAR(a[i], b[i], 1e-8) << "sample " << i;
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
  EXPECT_GT(rise_rt, 1.0);
  EXPECT_LT(rise_sensible, rise_rt);
  EXPECT_GT(rise_sensible, 0.5 * rise_rt);
}

}  // namespace adsim
