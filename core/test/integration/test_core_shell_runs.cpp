/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Runs with core-shell pellets (MixedAdsorbentLayer::core_radius_ratio_):
//  - without a core, the run is bitwise that of a deck that never had the
//    inputs, whatever the core density and heat capacity;
//  - a core-shell pellet gives the breakthrough of a plain pellet whose inputs
//    are converted to the whole pellet by hand;
//  - the balances close on a cycle at cyclic steady state, and a Newton-Krylov
//    run, whose cycles are run on an in-memory copy of the deck, gives the
//    same state;
//  - the approach to fluidisation uses the density of the whole pellet.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/math/constants.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";
constexpr double kKappa = 0.6, kCoreDensity = 3500.0, kCoreCp = 880.0;

Simulation Deck(const std::string& name, int cells, int cycles) {
  Simulation sim = Simulation::FromFile((kExamples / (name + ".json")).string());
  sim.SetParameter("css.method", 0);
  sim.SetParameter("cycle.number_of_cycles", cycles);
  for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = cells;
  return sim;
}

void SetCore(Simulation& sim, double kappa) {
  for (auto& layer : sim.Data().bed.layers_.layers_) {
    layer.core_radius_ratio_ = kappa;
    layer.core_density_ = kCoreDensity;
    layer.core_heat_capacity_ = kCoreCp;
  }
}

RunResult RunQuiet(Simulation& sim) {
  RunOptions options;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult r = sim.Run(options);
  EXPECT_TRUE(r.Ok()) << r.message;
  return r;
}

bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

TEST(CoreShellRuns, ZeroRatioIsBitwiseThePlainPellet) {
  // Secant macropore, film with macropore in a mixed layer, a
  // constant coefficient, and a temperature swing.
  for (const char* name : {"Perez2019_A", "Illustrative_Diluted_Bed", "Arora2021_LiLSX_PSA", "Illustrative_TSA_13X"}) {
    SCOPED_TRACE(name);
    Simulation plain = Deck(name, 10, 2), zero = Deck(name, 10, 2);
    SetCore(zero, 0.0);
    const RunResult a = RunQuiet(plain), b = RunQuiet(zero);
    EXPECT_EQ(a.stats.num_steps, b.stats.num_steps);
    EXPECT_EQ(a.stats.num_res_evals, b.stats.num_res_evals);
    EXPECT_TRUE(SameBits(plain.FinalState().y, zero.FinalState().y));
    EXPECT_TRUE(SameBits(plain.FinalState().yp, zero.FinalState().yp));
  }
}

// The plain pellet with the same behaviour: every property per whole pellet.
// With phi = kappa^3 and w the mass fraction of the shell, the loadings scale
// by w and the void fractions by 1 - phi, so the capacity factor K scales by
// 1 - phi. The factor cancels in the macropore term, whose constant goes from
// 15 to F through the tortuosity (and D_s), and is that of the film term.
void Convert(Simulation& sim, double kappa) {
  const double phi = kappa * kappa * kappa;
  const double f = ShellLdfFactor(kappa) / 15.0;
  for (auto& p : sim.Parameters().All()) {
    const std::string path = p.Path();
    auto ends = [&](const std::string& leaf) {
      return path.size() > leaf.size() && path.compare(path.size() - leaf.size(), leaf.size(), leaf) == 0;
    };
    if (path.rfind("adsorbent[1].", 0) != 0) continue;
    if (ends("void_fraction")) p.SetValue((1.0 - phi) * p.GetValue());
    if (ends(".tortuosity")) p.SetValue(p.GetValue() / f);
    if (ends(".surface_diffusivity")) p.SetValue(p.GetValue() * f);
  }
  const double rho_s = sim.GetParameter("adsorbent[1].solid_density");
  const double cp_s = sim.GetParameter("adsorbent[1].heat_capacity");
  const double rho = (1.0 - phi) * rho_s + phi * kCoreDensity;
  const double w = (1.0 - phi) * rho_s / rho;
  sim.SetParameter("adsorbent[1].solid_density", rho);
  sim.SetParameter("adsorbent[1].heat_capacity", w * cp_s + (1.0 - w) * kCoreCp);
  for (auto& p : sim.Parameters().All())
    for (const char* site : {".m1", ".m2"}) {
      const std::string path = p.Path();
      if (path.rfind("adsorbent[1].isotherm[", 0) == 0 && path.compare(path.size() - 3, 3, site) == 0)
        p.SetValue(w * p.GetValue());
    }
}

TEST(CoreShellRuns, EqualsAPlainPelletWithConvertedInputs) {
  // Every path of the coefficient: the secant macropore form, and the series
  // form with film and surface diffusion.
  for (bool series : {false, true}) {
    SCOPED_TRACE(series ? "film, macropore and surface" : "macropore, secant");
    auto build = [&] {
      Simulation sim = Deck("Perez2019_A", 20, 1);
      sim.SetParameter("adsorbent[1].particle_void_fraction", 0.35);
      sim.SetParameter("settings.reltol", 1e-7);
      // Slow enough that the pellet, not the bed, shapes the front.
      sim.SetParameter("layer[1].particle_diameter", 3e-3);
      if (series)
        for (const char* c : {"CarbonDioxide", "Nitrogen"}) {
          const std::string k = std::string("adsorbent[1].kinetics[") + c + "].";
          sim.SetParameter(k + "resistances.film", 1);
          sim.SetParameter(k + "resistances.surface", 1);
          sim.SetParameter(k + "surface_diffusivity", 2e-10);
        }
      return sim;
    };
    Simulation core = build(), converted = build(), plain = build();
    SetCore(core, kKappa);
    Convert(converted, kKappa);
    RunQuiet(core);
    RunQuiet(converted);
    RunQuiet(plain);
    double core_gap = 0.0, plain_gap = 0.0;
    for (const char* variable : {"mole_fraction", "temperature"}) {
      const std::string component = std::string(variable) == "mole_fraction" ? "CarbonDioxide" : "";
      for (int step = 0; step < 2; ++step) {
        const auto a = core.Profile(variable, component, -1, step);
        const auto b = converted.Profile(variable, component, -1, step);
        const auto c = plain.Profile(variable, component, -1, step);
        ASSERT_EQ(a.z.size(), b.z.size());
        ASSERT_FALSE(a.values.empty());
        // The end of the step: the logged instants differ between the runs.
        const size_t nz = a.z.size();
        auto end = [nz](const auto& profile, size_t i) { return profile.values[profile.values.size() - nz + i]; };
        for (size_t i = 0; i < nz; ++i) {
          const double unit = component.empty() ? 1e-2 : 1.0;  // 100 K and a mole fraction of 1 count the same
          core_gap = std::max(core_gap, unit * std::abs(end(a, i) - end(b, i)));
          plain_gap = std::max(plain_gap, unit * std::abs(end(a, i) - end(c, i)));
        }
      }
    }
    EXPECT_LT(core_gap, 2e-5);
    EXPECT_GT(plain_gap, 1e-2);  // GUARD: the core matters in this run
  }
}

// In the slow tier: two runs to cyclic steady state.
TEST(CoreShellRuns, BalancesCloseAtCssAndNewtonKrylovAgrees) {
  struct Outcome { RunResult run; KPIRecord kpi; };
  auto run = [](AccelerationMethod method) {
    Simulation sim = Simulation::FromFile((kExamples / "Haghpanah2013_Fig5Benchmark.json").string());
    for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 15;
    SetCore(sim, kKappa);
    sim.Data().settings.acc_css.method_ = method;
    Outcome out;
    out.run = RunQuiet(sim);
    for (const auto& k : sim.KPIs(-1))
      if (k.component == "CarbonDioxide") out.kpi = k;
    return out;
  };
  const Outcome plain = run(AccelerationMethod::NONE), newton = run(AccelerationMethod::NEWTON_KRYLOV);
  for (const Outcome* o : {&plain, &newton}) {
    EXPECT_TRUE(o->run.css_reached);
    EXPECT_LT(std::abs(o->kpi.mass_balance_error), 1e-3);
    EXPECT_LT(std::abs(o->kpi.energy_balance_error), 1e-3);
  }
  EXPECT_NEAR(newton.kpi.purity, plain.kpi.purity, 1e-4);
  EXPECT_NEAR(newton.kpi.recovery, plain.kpi.recovery, 1e-4);
  // GUARD: a copy of the deck without the core has another steady state, and
  // the steps of the method then do not bring the run to its own.
  EXPECT_LT(newton.run.css_cycle, plain.run.css_cycle / 2);
}

// The same gas flow: the core does not change the outside of the pellets.
TEST(CoreShellRuns, FluidisationUsesTheWholePellet) {
  auto run = [](double kappa) {
    Simulation sim = Deck("Perez2019_A", 10, 1);
    SetCore(sim, kappa);
    RunQuiet(sim);
    const auto& d = sim.Log().GetDomain();
    const auto& log = sim.Log().GetSimulationLog().begin()->second.begin()->second;
    const size_t i = 5;
    struct { double density, ratio; } out;
    out.density = d.bulk_density[i];
    const double approach = log.variables.at(VariableType::APPROACH_TO_FLUIDISATION).values.back()[i];
    const double gradient = log.variables.at(VariableType::PRESSURE_GRADIENT).values.back()[i];
    const double rho_g = log.variables.at(VariableType::FLUID_DENSITY).values.back()[i];
    out.ratio = approach / (-gradient / ((out.density - rho_g) * constants::kGravity));
    return out;
  };
  const auto plain = run(0.0), core = run(kKappa);
  EXPECT_NEAR(plain.ratio, 1.0, 1e-9);
  EXPECT_NEAR(core.ratio, 1.0, 1e-9);
  const double phi = kKappa * kKappa * kKappa;
  Simulation sim = Deck("Perez2019_A", 10, 1);
  const double solid = 1.0 - sim.GetParameter("layer[1].bed_void_fraction");
  EXPECT_NEAR(core.density, (1.0 - phi) * plain.density + phi * solid * kCoreDensity, 1e-9 * core.density);
}

}  // namespace
}  // namespace adsim
