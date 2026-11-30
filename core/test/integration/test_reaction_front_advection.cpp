/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// A steep first-order reaction front under the three advection schemes
// (GitHub issue #348).
//
// The deck is the smallest one found that shows the problem: an isothermal
// packed bed of 30 cells, a fast irreversible A -> B (butane -> isobutane,
// Damkohler number 30 over the bed, so A falls by a factor of about 3 per
// cell), 4500 ppm A and a 1 ppm trace of the product in the feed and the
// initial gas, reltol 1e-7, no axial dispersion and one 60 s feed step. A
// reverse-flow catalytic combustor (Fernandez2015_RFR_Dry) stalled with "too
// much work" under WENO and van Leer for the same reason.
//
// What happens: upwind of the front's shoulder the reactant decays
// exponentially and the product levels off. The limited reconstructions
// (WENO's nonlinear weights, the van Leer limiter) are built component by
// component, so the two get different weights at the same face, and the face
// values no longer keep the reaction invariant y_A + y_B. The product carries
// a train of ripples (1e-5 and more, a thousand times its absolute tolerance)
// that travels with the flow and overshoots y_A,in + y_B,in by up to 2.5e-4
// (about 5 % of the feed: measured +2.5e-4 van Leer, +2.2e-4 WENO, +1e-10
// Upwind); with little
// numerical dissipation and no axial dispersion nothing damps it, and IDA
// resolves it with steps of about dz / (4 u). The reactant, which has the
// sink, stays smooth. Physical dispersion (1e-4 m2/s) removes the ripples.
//
// Measured (Linux, release build), steps over the 60 s step:
//   Upwind 197; van Leer 10191 before the limiter smoothing of #348 and 8483
//   after it; WENO 12994. With a 10 % feed: Upwind 317, van Leer 5187,
//   WENO 3921.
// This test pins the behaviour that must not regress: every scheme completes,
// Upwind stays cheap and has no overshoot. The step counts of WENO and van
// Leer, and their product overshoot, are printed, not asserted: they are the
// open part of #348, tracked in #356 (a more dissipative reconstruction).
// The whole test runs in about 1.5 s.

#include <algorithm>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

constexpr double kFeedA = 4.5e-3;  // reactant in the feed
constexpr double kTraceB = 1e-6;   // product in the feed and the initial gas

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

struct FrontRun {
  RunResult run;
  double max_product = 0.0;  // largest cell value of y_B over the logged step
};

FrontRun RunFront(AdvectionScheme scheme) {
  Simulation sim;
  UserData& d = sim.Data();
  for (const char* c : {"Nitrogen", "Butane", "Isobutane"}) build::AddComponent(d, c);
  const AdsorbentID cat = build::AddAdsorbent(d, "Catalyst");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{cat, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  build::AddStream(d, feed, "bottom", "Feed inlet", "velocity", "constant");
  build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  const ReactionID rxn = build::AddReaction(d, cat, "R1", {{"Butane", -1}, {"Isobutane", 1}}, "power_law");
  build::SetReactionBasis(d, cat, rxn, "concentration");
  sim.RefreshParameters();

  // Da = rho_b k L / u = 30.
  const double u = 0.1, L = 0.2, rho_s = 1000.0, eb = 0.4, Da = 30.0;
  const double k = Da * u / ((1.0 - eb) * rho_s * L);
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.05"},
      {"adsorbent[Catalyst].solid_density", Num(rho_s)},
      {"adsorbent[Catalyst].heat_capacity", "900"},
      {"adsorbent[Catalyst].particle_void_fraction", "0.4"},
      {"layer[Bed].length", Num(L)},
      {"layer[Bed].cells", "30"},
      {"layer[Bed].bed_void_fraction", Num(eb)},
      {"layer[Bed].particle_diameter", "2e-2"},  // a ~0.2 Pa drop: u and C nearly uniform
      {"layer[Bed].dispersion_coefficient", "0"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", "400"},
      {"initial.y[Nitrogen]", Num(1.0 - kTraceB)},
      {"initial.y[Isobutane]", Num(kTraceB)},
      {"step[Feed].time", "60"},
      {"step[Feed].bottom[Feed inlet].velocity", Num(u)},
      {"step[Feed].bottom[Feed inlet].temperature", "400"},
      {"step[Feed].bottom[Feed inlet].y[Butane]", Num(kFeedA)},
      {"step[Feed].bottom[Feed inlet].y[Isobutane]", Num(kTraceB)},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", Num(1.0 - kFeedA - kTraceB)},
      {"step[Feed].top.pressure", "1e5"},
      {"adsorbent[Catalyst].reaction[R1].rate.pre_exp_factor", Num(k)},
  };
  for (const auto& [path, text] : values) sim.SetParameterText(path, text);
  d.settings.advection_scheme_ = scheme;
  d.settings.reltol = 1e-7;
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;

  RunOptions options;
  options.cycles = 1;
  options.on_message = [](LogLevel, const std::string&) {};
  FrontRun out;
  out.run = sim.Run(options);
  const auto logged = sim.Log().GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Isobutane");
  for (const auto& row : logged.values)
    for (size_t i = 1; i + 1 < row.size(); ++i) out.max_product = std::max(out.max_product, row[i]);  // bed cells
  return out;
}

const char* Name(AdvectionScheme s) {
  switch (s) {
    case AdvectionScheme::Upwind: return "Upwind";
    case AdvectionScheme::WENO: return "WENO";
    case AdvectionScheme::VanLeer: return "van Leer";
  }
  return "?";
}

}  // namespace

TEST(ReactionFrontAdvection, SteepFirstOrderFrontRunsUnderEveryScheme) {
  // The product can never exceed what the feed brings in: y_A,in + y_B,in.
  const double product_max = kFeedA + kTraceB;
  for (auto scheme : {AdvectionScheme::Upwind, AdvectionScheme::VanLeer, AdvectionScheme::WENO}) {
    SCOPED_TRACE(Name(scheme));
    const FrontRun r = RunFront(scheme);
    std::printf("[reaction front] %-8s steps %6ld, Newton convergence failures %4ld, error test failures %4ld, "
                "max y_B - (y_A,in + y_B,in) = %+.2e, %.2f s\n",
                Name(scheme), r.run.stats.num_steps, r.run.stats.num_conv_fails, r.run.stats.num_err_test_fails,
                r.max_product - product_max, r.run.wall_time_s);
    ASSERT_TRUE(r.run.Ok()) << r.run.message;
    if (scheme == AdvectionScheme::Upwind) {
      // Measured 197 steps, no failures. The bound leaves room for platform
      // differences; a regression of the kind seen under the high-order
      // schemes costs thousands of steps.
      EXPECT_LT(r.run.stats.num_steps, 500);
      EXPECT_EQ(r.run.stats.num_conv_fails, 0);
      // Upwind is monotone: no product overshoot beyond the solver tolerance
      // (abstol 1e-8 plus reltol 1e-7 of y; measured below +1e-10).
      EXPECT_LT(r.max_product - product_max, 1e-8);
    }
  }
}

}  // namespace adsim
