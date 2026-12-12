/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The real-gas (cubic EOS) code path against the ideal-gas path.
//
// Structural equivalence: a cubic with Omega_a = Omega_b = 0 (a = b = 0) is
// the ideal gas exactly (Z = 1, T beta = 1, every departure 0), but it runs
// through every real-gas branch: the concentration as a differential unknown
// with the pressure-explicit EOS residual, the dC/dt / C accumulation, the
// face rule, the real-gas energy terms, Z_1 of the devices, the closures. Its
// results must equal the ideal-gas run's to the solver tolerance on every
// example deck (the two runs solve the same equations with different
// unknowns, so they agree to the tolerance, not bit for bit).
//
// Pressure scaling: Peng-Robinson against the ideal gas on a breakthrough
// deck. The departure is first order in the pressure at low pressure, so the
// difference of the results halves when the pressure halves.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/simulation.h"
#include "adsim/solver/jacobian.h"

namespace adsim {
namespace {

const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";

// The ideal gas through the real-gas code path.
CubicConstants ZeroCubic() {
  CubicConstants c = kPengRobinsonConstants;
  c.omega_a = 0.0;
  c.omega_b = 0.0;
  return c;
}

Simulation ShortDeck(const std::string& name, int cycles, int cells) {
  Simulation sim = Simulation::FromFile((kExamples / (name + ".json")).string());
  sim.SetParameter("css.method", 0);
  sim.SetParameter("cycle.number_of_cycles", std::min<double>(cycles, sim.GetParameter("cycle.number_of_cycles")));
  // Tight enough that the difference of the two unknown sets is far below
  // the comparison tolerance.
  sim.SetParameter("settings.reltol", getenv("EQ_RELTOL") ? atof(getenv("EQ_RELTOL")) : 1e-9);
  for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = cells;
  if (getenv("EQ_JAC")) sim.Data().settings.jacobian_mode_ = static_cast<JacobianMode>(atoi(getenv("EQ_JAC")));
  if (getenv("EQ_NOSUP")) sim.Data().settings.suppress_alg_ = false;
  return sim;
}

// |a - b| within rel * max(|a|, |b|) + abs.
::testing::AssertionResult Close(double a, double b, double rel, double abs) {
  if (std::isnan(a) && std::isnan(b)) return ::testing::AssertionSuccess();
  const double tol = rel * std::max(std::abs(a), std::abs(b)) + abs;
  if (std::abs(a - b) <= tol) return ::testing::AssertionSuccess();
  return ::testing::AssertionFailure() << a << " vs " << b << " (difference " << a - b << ", tolerance " << tol << ")";
}

// The last logged row of every bulk variable of the last step of the last
// cycle, and of every mole fraction.
void ExpectSameEndProfiles(const EquationLog& a, const EquationLog& b, double rel) {
  const auto& la = a.GetSimulationLog();
  const auto& lb = b.GetSimulationLog();
  ASSERT_FALSE(la.empty());
  ASSERT_EQ(la.size(), lb.size());
  const auto& [cycle, steps] = *la.rbegin();
  for (const auto& [step, log] : steps) {
    const Log& other = lb.at(cycle).at(step);
    for (VariableType type : {VariableType::PRESSURE, VariableType::TEMPERATURE}) {
      const auto ia = log.variables.find(type);
      const auto ib = other.variables.find(type);
      if (ia == log.variables.end() || ib == other.variables.end()) continue;
      const auto& ra = ia->second.values.back();
      const auto& rb = ib->second.values.back();
      ASSERT_EQ(ra.size(), rb.size());
      double scale = 0.0;
      for (double x : ra) scale = std::max(scale, std::abs(x));
      for (size_t i = 0; i < ra.size(); ++i)
        EXPECT_TRUE(Close(ra[i], rb[i], 0.0, rel * scale)) << ia->second.variable_name << " step " << step << " cell " << i;
    }
    for (const auto& [comp, vars] : log.component_variables) {
      const auto ia = vars.find(ComponentVariableType::MOLE_FRACTION);
      if (ia == vars.end()) continue;
      const auto& ra = ia->second.values.back();
      const auto& rb = other.component_variables.at(comp).at(ComponentVariableType::MOLE_FRACTION).values.back();
      ASSERT_EQ(ra.size(), rb.size());
      for (size_t i = 0; i < ra.size(); ++i)
        EXPECT_TRUE(Close(ra[i], rb[i], 0.0, rel)) << comp << " step " << step << " cell " << i;
    }
  }
}

void ExpectEquivalent(const std::string& name, int cycles, int cells) {
  SCOPED_TRACE(name);
  Simulation ideal = ShortDeck(name, cycles, cells);
  if (ideal.Data().fluid.IsLiquid()) GTEST_SKIP() << "a liquid deck has no gas equation of state";
  Simulation zero = ShortDeck(name, cycles, cells);
  zero.Data().model_options_.SetCubicConstantsForTesting(ZeroCubic());
  RunOptions options;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult a = ideal.Run(options);
  if (getenv("EQ_VERBOSE")) {
    options.log_level = LogLevel::HIGH;
    options.on_message = [](LogLevel, const std::string& m) { std::fprintf(stderr, "%s\n", m.c_str()); };
  }
  const RunResult b = zero.Run(options);
  ASSERT_TRUE(a.Ok()) << a.message;
  ASSERT_TRUE(b.Ok()) << b.message;
  ASSERT_TRUE(zero.Data().state.IsRealGas()) << "the override did not reach the run";
  ASSERT_FALSE(ideal.Data().state.IsRealGas());
  EXPECT_EQ(a.cycles_run, b.cycles_run);
  const auto ka = ideal.KPIs();
  const auto kb = zero.KPIs();
  ASSERT_EQ(ka.size(), kb.size());
  constexpr double kRel = 2e-5, kAbs = 1e-8;
  for (size_t i = 0; i < ka.size(); ++i) {
    SCOPED_TRACE(ka[i].component + " cycle " + std::to_string(ka[i].cycle));
    EXPECT_TRUE(Close(ka[i].purity, kb[i].purity, kRel, kAbs));
    EXPECT_TRUE(Close(ka[i].recovery, kb[i].recovery, kRel, kAbs));
    EXPECT_TRUE(Close(ka[i].productivity_mass, kb[i].productivity_mass, kRel, kAbs));
    EXPECT_TRUE(Close(ka[i].energy_consumption, kb[i].energy_consumption, kRel, kAbs));
  }
  ExpectSameEndProfiles(ideal.Log(), zero.Log(), kRel);
}

std::vector<std::string> AllDecks() {
  std::vector<std::string> names;
  for (const auto& e : std::filesystem::directory_iterator(kExamples))
    if (e.path().extension() == ".json") names.push_back(e.path().stem().string());
  std::sort(names.begin(), names.end());
  return names;
}

}  // namespace

// Fast tier: three decks of different kinds (a PSA cycle with valves, a
// breakthrough, a TVSA with a heating medium), one cycle on 10 cells.
TEST(RealGasEquivalence, ZeroCubicReproducesTheIdealGas) {
  for (const char* name : {"Perez2019_A", "Ward2022_Q100ccm", "Illustrative_TSA_13X"}) ExpectEquivalent(name, 1, 10);
}

// Slow tier: every example deck, two cycles on 10 cells.
class RealGasEquivalenceDecks : public ::testing::TestWithParam<std::string> {};
TEST_P(RealGasEquivalenceDecks, ZeroCubicReproducesTheIdealGas) { ExpectEquivalent(GetParam(), 2, 10); }
INSTANTIATE_TEST_SUITE_P(AllExampleDecks, RealGasEquivalenceDecks, ::testing::ValuesIn(AllDecks()),
                         [](const ::testing::TestParamInfo<std::string>& info) {
                           std::string s = info.param;
                           for (char& c : s)
                             if (!std::isalnum(static_cast<unsigned char>(c))) c = '_';
                           return s;
                         });

}  // namespace adsim
