/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Runs of a bed whose cross-section varies along it (Bed::area_profile_).
//
//  1. A profile that returns the area of the bed's own shape sends the run
//     through the residuals of a varying area (VaryingArea, every ratio 1.0
//     read at run time). The run must be bit for bit that of the shape, which
//     takes the residuals without ratios (UniformArea). This holds the two
//     instantiations of each residual to one formula.
//  2. A steady flow through an annulus crossed radially, against the closed
//     form of Darcy's law for an ideal gas.
//  3. Cycles through beds of a varying area keep the moles of each component
//     and the energy: the balances of the example decks close as they do for a
//     constant area.
//  4. A CycleState moved to another grid keeps the inventories.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <map>
#include <memory>
#include <numbers>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/step_end_pressure.h"
#include "cycle_state_decks.h"

namespace adsim {
namespace {

using namespace test_decks;
constexpr double kPi = std::numbers::pi;
constexpr double kRgas = 8.31446261815324;

double BedLength(const Bed& bed) { return bed.GetLayerStart(bed.layers_.layers_.size()); }

// An annulus crossed outwards, with the mean area of the bed's shape: the area
// grows linearly, by a factor of 3 over the bed.
void MakeRadial(Bed& bed) {
  const double L = BedLength(bed), mean = bed.GetArea();
  bed.area_profile_ = [L, mean](double z) { return mean * (0.5 + z / L); };
}

Simulation Load(const char* deck, int cells) {
  Simulation sim = Simulation::FromFile((std::filesystem::path("../examples/decks") / (std::string(deck) + ".json")).string());
  for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = std::min(layer.domain_.n_cells, cells);
  sim.Data().settings.css.method_ = CSSMethod::NONE;
  return sim;
}

RunResult RunCycles(Simulation& sim, int cycles) {
  RunOptions options;
  options.cycles = cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  return sim.Run(options);
}

// ---------------------------------------------------------------------------
// 1. A constant area through the residuals of a varying one
// ---------------------------------------------------------------------------

// Where the compiler fuses a multiply and an add, the factor 1.0 changes which
// operations it fuses, and the two instantiations differ in the last bits
// (UniformArea exists for that reason). The results are then only close.
#if defined(__FP_FAST_FMA) || defined(__FMA__) || defined(__aarch64__) || defined(_M_ARM64)
constexpr bool kExact = false;
#else
constexpr bool kExact = true;
#endif

class ConstantProfile : public ::testing::TestWithParam<const char*> {};

// Local thermal non-equilibrium: separate gas and solid temperatures.
void SeparateTemperatures(Simulation& sim) {
  auto& equations = sim.Data().bed.equations_;
  equations.thermal_equilibrium_mode_ = ThermalEquilibriumMode::NON_LOCAL;
  auto exchange = std::make_unique<ConstantParticleHeatTransferModel>();
  exchange->heat_transfer_coefficient_ = 5.0e3;  // [W/(m3 K)]
  equations.particle_heat_transfer_model_ = std::move(exchange);
}

void ExpectTheRunOfTheShape(const char* deck, bool ltne) {
  Simulation plain = Load(deck, 10), hooked = Load(deck, 10);
  if (ltne)
    for (Simulation* sim : {&plain, &hooked}) SeparateTemperatures(*sim);
  const double area = hooked.Data().bed.GetArea();
  hooked.Data().bed.area_profile_ = [area](double) { return area; };
  const RunResult a = RunCycles(plain, 1), b = RunCycles(hooked, 1);
  ASSERT_TRUE(a.Ok()) << a.message;
  ASSERT_TRUE(b.Ok()) << b.message;
  ASSERT_TRUE(plain.Log().GetDomain().uniform_area);
  ASSERT_FALSE(hooked.Log().GetDomain().uniform_area);

  const CycleState &x = plain.FinalState(), &y = hooked.FinalState();
  ASSERT_EQ(x.y.size(), y.y.size());
  const auto ka = plain.KPIs(0), kb = hooked.KPIs(0);
  ASSERT_EQ(ka.size(), kb.size());
  if (!kExact) {
    for (size_t i = 0; i < ka.size(); ++i)
      if (ka[i].valid && std::isfinite(ka[i].recovery)) EXPECT_NEAR(ka[i].recovery, kb[i].recovery, 1e-3);
    return;
  }
  auto same = [](const std::vector<double>& p, const std::vector<double>& q) {
    return p.size() == q.size() && std::memcmp(p.data(), q.data(), p.size() * sizeof(double)) == 0;
  };
  EXPECT_TRUE(same(x.y, y.y));
  EXPECT_TRUE(same(x.yp, y.yp));
  auto bits = [](double v, double w) { return std::memcmp(&v, &w, sizeof v) == 0; };
  for (size_t i = 0; i < ka.size(); ++i) {
    EXPECT_TRUE(bits(ka[i].purity, kb[i].purity)) << ka[i].component;
    EXPECT_TRUE(bits(ka[i].recovery, kb[i].recovery)) << ka[i].component;
    EXPECT_TRUE(bits(ka[i].productivity_mass, kb[i].productivity_mass)) << ka[i].component;
    EXPECT_TRUE(bits(ka[i].energy_consumption, kb[i].energy_consumption)) << ka[i].component;
    EXPECT_TRUE(bits(ka[i].thermal_energy, kb[i].thermal_energy)) << ka[i].component;
  }
  // Every logged pressure and temperature, sample for sample.
  for (int s = 0; s < static_cast<int>(plain.Data().cycle.step_list_.size()); ++s)
    for (auto v : {VariableType::PRESSURE, VariableType::TEMPERATURE, VariableType::WALL_TEMPERATURE}) {
      const auto p = plain.Log().GetVariable(0, s, v), q = hooked.Log().GetVariable(0, s, v);
      ASSERT_EQ(p.values.size(), q.values.size()) << "step " << s;
      for (size_t t = 0; t < p.values.size(); ++t) ASSERT_TRUE(same(p.values[t], q.values[t])) << "step " << s;
    }
}

TEST_P(ConstantProfile, RunsBitForBitAsTheShape) { ExpectTheRunOfTheShape(GetParam(), false); }

TEST(ConstantProfileLtne, RunsBitForBitAsTheShape) { ExpectTheRunOfTheShape("Illustrative_TSA_13X", true); }

INSTANTIATE_TEST_SUITE_P(Decks, ConstantProfile,
                         ::testing::Values("Perez2019_A", "Haghpanah2013_Fig5Benchmark", "Schell2013_20bar_40s",
                                           "Illustrative_TSA_13X", "Illustrative_Humid_DAC_TVSA_Holdup",
                                           "Illustrative_Humid_DAC_TVSA_Wall_Film",
                                           "Nguyen2023_Exp_VII", "Casas2012_Fig4_50_50_15bar_25C"),
                         [](const auto& info) { return std::string(info.param); });

// ---------------------------------------------------------------------------
// 2. Steady radial flow
// ---------------------------------------------------------------------------

class RadialFlow : public UserDataTest {};

// Nitrogen, isothermal and not adsorbed, outwards through an annulus from r1
// to r2 = 3 r1. Darcy's law with u = n R T / (P 2 pi r H) integrates to
//   P(r)^2 = P2^2 + 2 R T (mu / K) n / (2 pi H) ln(r2 / r).
TEST_F(RadialFlow, SteadyPressureProfileIsTheLogarithmicLaw) {
  constexpr double r1 = 0.1, L = 0.2, H = 0.05, n = 0.5, P2 = 1e5, T = 298.0, mu = 1.8e-5, dp = 2e-4, eb = 0.4;
  AddComponents({"Nitrogen", "Oxygen"});
  auto [layer_id, ads_id] = AddLayer("Inert");
  auto& layer = GetLayer(layer_id);
  layer.domain_.length = L;
  layer.domain_.n_cells = 30;
  layer.particle_diameter_ = dp;
  layer.eb_ = eb;
  layer.momentum_model_ = MomentumModel::KarmenCozeny;
  auto& ads = GetAdsorbent(ads_id);
  ads.solid_density_ = 1000.0;
  ads.heat_capacity_ = 900.0;
  ads.ep_ = 0.0;
  AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
  AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
  data.fluid.viscosity_mode_ = ViscosityMode::CONSTANT;
  data.fluid.viscosity_ = mu;
  data.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
  data.bed.area_profile_ = [=](double z) { return 2.0 * kPi * (r1 + z) * H; };
  AddInitialConditions(P2, T, T, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
  AddStep("Feed", 200.0);
  std::vector<std::unique_ptr<IBoundaryStream>> streams;
  auto inlet = std::make_unique<BoundaryStream>();
  inlet->name_ = "Feed inlet";
  auto flow = std::make_unique<MolarFlowBoundaryValue>();
  static_cast<ConstantBoundaryValue*>(flow->profile_.get())->constant_value_ = n;
  inlet->boundary_flow_ = std::move(flow);
  inlet->mole_fraction["Nitrogen"] = 1.0;
  inlet->mole_fraction["Oxygen"] = 0.0;
  inlet->temperature_ = T;
  streams.push_back(std::move(inlet));
  AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
  AddPressureOutletBC(CreateConstantBoundaryValue(P2), BoundaryLocation::TOP, "Feed", {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
  ConfigureCycle(1);
  data.settings.reltol = 1e-9;

  std::string error;
  ASSERT_TRUE(data.PerformChecks(error)) << error;
  CoupledSolver solver{data};
  ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
  const auto& log = solver.GetLog();
  const DomainVectors& dv = log.GetDomain();
  const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values.back();
  const auto u = log.GetVariable(0, 0, VariableType::VELOCITY).values.back();
  const auto Re = log.GetVariable(0, 0, VariableType::REYNOLDS_NUMBER).values.back();
  const auto rho = log.GetVariable(0, 0, VariableType::FLUID_DENSITY).values.back();

  const double K = eb * eb * eb * dp * dp / (180.0 * (1.0 - eb) * (1.0 - eb));
  const double r2 = r1 + L;
  double worst = 0.0, drop = 0.0;
  for (int i : dv.bed_cell_indices) {
    const double r = r1 + (i - 0.5) * L / 30;
    const double exact = std::sqrt(P2 * P2 + 2.0 * kRgas * T * mu / K * n / (2.0 * kPi * H) * std::log(r2 / r));
    drop = std::max(drop, exact - P2);
    worst = std::max(worst, std::abs(P[i] - exact));
    // The same molar flow crosses every face, and the Reynolds number is on
    // the flow over the cell's own area.
    EXPECT_NEAR(Re[i], rho[i] * u[i] * dv.face_area[i] / dv.area[i] * dp / mu, 1e-9 * Re[i]);
  }
  std::printf("[radial flow] pressure drop %.4e Pa, largest error %.3e Pa\n", drop, worst);
  ASSERT_GT(drop, 1e4);
  EXPECT_LT(worst, 2e-3 * drop);
}

// ---------------------------------------------------------------------------
// 3. Conservation over cycles
// ---------------------------------------------------------------------------

struct Balance { double moles = 0.0, energy = 0.0, steps = 0.0; };

// The worst component balance, the energy balance and the worst component
// balance of a step (face moles in minus the change of the inventory).
Balance Balances(Simulation& sim, int cycles) {
  const RunResult r = RunCycles(sim, cycles);
  EXPECT_TRUE(r.Ok()) << r.message;
  Balance b;
  if (!r.Ok()) return b;
  const int last = sim.LastCycle();
  for (const auto& c : sim.Data().fluid.components_) {
    const double e = CycleMassBalanceError(sim.Log(), sim.Boundaries(), last, c);
    if (std::isfinite(e)) b.moles = std::max(b.moles, std::abs(e));
  }
  b.energy = std::abs(ComputeCycleEnergyBalance(sim.Log(), sim.Boundaries(), last, KPIIntegration::QUADRATURE).error);
  for (int s = 0; s < static_cast<int>(sim.Data().cycle.step_list_.size()); ++s) {
    const StepBalance* sb = sim.Boundaries().GetStepBalance(last, s);
    if (!sb || !sb->valid) { ADD_FAILURE() << "no balance of step " << s; continue; }
    double scale = 0.0;
    for (size_t c = 0; c < sb->components.size(); ++c) scale += std::abs(sb->inventory_start[c]);
    for (size_t c = 0; c < sb->components.size(); ++c)
      b.steps = std::max(b.steps, std::abs(sb->FaceNetIn(c) - sb->InventoryChange(c)) / scale);
  }
  return b;
}

class RadialConservation : public ::testing::TestWithParam<const char*> {};

void ExpectTheBalancesClose(const char* deck, bool ltne) {
  Simulation plain = Load(deck, 15), radial = Load(deck, 15);
  if (ltne)
    for (Simulation* sim : {&plain, &radial}) SeparateTemperatures(*sim);
  MakeRadial(radial.Data().bed);
  const Balance p = Balances(plain, 2), r = Balances(radial, 2);
  std::printf("[%s] constant | radial: moles %.2e | %.2e, energy %.2e | %.2e, step moles %.2e | %.2e\n", deck,
              p.moles, r.moles, p.energy, r.energy, p.steps, r.steps);
  // The moles close to the integrator's tolerance. The energy balance is not
  // in conservative form, so it closes to the grid's error (docs,
  // energy-balance.md), which must be no larger than for a constant area.
  // Measured: moles at most 3.6e-7 (Nguyen 2023: 8e-6 against 1.0e-5), a step
  // at most 7e-7, energy 0.25 to 1.03 times that of the constant area.
  EXPECT_LT(r.moles, std::max(2e-6, 2.0 * p.moles));
  EXPECT_LT(r.steps, 5e-6);
  EXPECT_LT(r.energy, 1.5 * p.energy);
}

TEST_P(RadialConservation, MolesAndEnergyCloseAsForAConstantArea) { ExpectTheBalancesClose(GetParam(), false); }

TEST(RadialConservationLtne, MolesAndEnergyCloseAsForAConstantArea) {
  ExpectTheBalancesClose("Illustrative_TSA_13X", true);
}

INSTANTIATE_TEST_SUITE_P(Decks, RadialConservation,
                         ::testing::Values("Perez2019_A", "Haghpanah2013_Fig5Benchmark", "Schell2013_20bar_40s",
                                           "Illustrative_TSA_13X", "Illustrative_Humid_DAC_TVSA_Holdup",
                                           "Illustrative_Humid_DAC_TVSA_Wall_Film", "Nguyen2023_Exp_VII",
                                           "Casas2012_Fig4_50_50_15bar_25C"),
                         [](const auto& info) { return std::string(info.param); });

// ---------------------------------------------------------------------------
// 4. Another grid
// ---------------------------------------------------------------------------

// Moles in the gas and moles per solid density on each adsorbent, of each
// component in each layer, weighted by the cell volumes.
std::map<std::string, double> Inventory(const CycleState& s, const Bed& bed) {
  std::vector<double> volume(s.fields.empty() ? 0 : 2 + 64, 0.0);
  std::vector<int> layer_of(volume.size(), -1);
  size_t cell = 1 + (s.bottom_void ? 1 : 0);
  for (size_t l = 0; l < s.layers.size(); ++l) {
    const double z0 = bed.GetLayerStart(l), dz = bed.layers_.layers_[l].domain_.length.Get() / s.layers[l].cells;
    for (int k = 0; k < s.layers[l].cells; ++k, ++cell) {
      volume[cell] = dz * bed.GetMeanArea(z0 + k * dz, z0 + (k + 1) * dz);
      layer_of[cell] = static_cast<int>(l);
    }
  }
  auto values = [&](const CycleStateField* f) {
    std::map<size_t, double> m;
    if (f) for (size_t k = 0; k < f->index.size(); ++k) m[f->cell[k]] = s.y[f->index[k]];
    return m;
  };
  const auto P = values(s.FindField("Pressure")), T = values(s.FindField("Fluid Temperature"));
  std::map<std::string, double> out;
  for (const auto& comp : s.components)
    for (const auto& [c, y] : values(s.FindField("Mole Fraction", comp)))
      if (layer_of[c] >= 0) out["gas " + comp + std::to_string(layer_of[c])] += P.at(c) * y / (kRgas * T.at(c)) * volume[c];
  for (const auto& f : s.fields) {
    if (f.adsorbent == 0) continue;
    for (size_t k = 0; k < f.index.size(); ++k)
      if (const int l = layer_of[f.cell[k]]; l >= 0)
        out["solid " + std::to_string(f.adsorbent) + f.component + std::to_string(l)] += s.y[f.index[k]] * volume[f.cell[k]];
  }
  return out;
}

TEST(VaryingAreaRemap, KeepsTheInventoryOfEveryLayer) {
  auto make = [](int a, int b) {
    Simulation sim = TwoLayerSimulation(a, b);
    MakeRadial(sim.Data().bed);
    return sim;
  };
  Simulation source = make(12, 8);
  ASSERT_TRUE(RunCycles(source, 2).Ok());
  const CycleState& x = source.FinalState();
  const auto before = Inventory(x, source.Data().bed);
  ASSERT_EQ(before.size(), 10u);  // 2 components: gas in 2 layers, A in both, B in the top one
  for (const auto& [a, b] : {std::pair{6, 4}, std::pair{8, 12}, std::pair{24, 16}}) {
    SCOPED_TRACE(std::to_string(a) + " + " + std::to_string(b) + " cells");
    Simulation target = make(a, b);
    const auto after = Inventory(target.RemapState(x), target.Data().bed);
    ASSERT_EQ(after.size(), before.size());
    for (const auto& [key, moles] : before) EXPECT_NEAR(after.at(key), moles, 1e-12 * std::abs(moles)) << key;
  }
}

}  // namespace
}  // namespace adsim
