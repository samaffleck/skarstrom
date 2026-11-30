/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// A steep first-order reaction front under the advection schemes (GitHub
// issues #348 and #356), and a step front for the overshoot of WENOScaled.
//
// The reaction deck is the smallest one found that shows the problem: an
// isothermal packed bed of 30 cells, a fast irreversible A -> B (butane ->
// isobutane, Damkohler number 30 over the bed, so A falls by a factor of about
// 3 per cell), 4500 ppm A and a 1 ppm trace of the product in the feed and the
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
// (about 5 % of the feed); with little numerical dissipation and no axial
// dispersion nothing damps it, and IDA resolves it with steps of about
// dz / (4 u). The reactant, which has the sink, stays smooth. Physical
// dispersion (1e-4 m2/s) removes the ripples, and so does WENOScaled, whose
// epsilon relative to the profile's scale keeps the dissipative linear
// weights where a profile is nearly flat.
//
// Upwind and WENOScaled are asserted. WENO and van Leer are measured, not
// asserted: they are the reason WENOScaled exists, and their numbers are
// printed for comparison. The whole file runs in about 3 s.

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

constexpr double kTraceB = 1e-6;  // product in the feed and the initial gas

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

struct FrontOptions {
  AdvectionScheme scheme = AdvectionScheme::Upwind;
  double feed_a = 4.5e-3;  // reactant in the feed
  double initial_a = 0.0;  // reactant in the initial gas
  double damkohler = 30.0;  // rho_b k L / u; 0: no reaction (a step front)
  int cells = 30;
};

struct FrontRun {
  RunResult run;
  double max_a = 0.0, min_a = 1.0;  // extremes of the bed cells' y_A over the logged step
  double max_b = 0.0;               // largest bed-cell y_B
  double max_sum = 0.0;             // largest bed-cell y_A + y_B
  double max_sum_late = 0.0;        // the same over the second half of the step (start-up front gone)
};

FrontRun RunFront(const FrontOptions& f) {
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

  const double u = 0.1, L = 0.2, rho_s = 1000.0, eb = 0.4;
  const double k = f.damkohler * u / ((1.0 - eb) * rho_s * L);
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.05"},
      {"adsorbent[Catalyst].solid_density", Num(rho_s)},
      {"adsorbent[Catalyst].heat_capacity", "900"},
      {"adsorbent[Catalyst].particle_void_fraction", "0.4"},
      {"layer[Bed].length", Num(L)},
      {"layer[Bed].cells", Num(f.cells)},
      {"layer[Bed].bed_void_fraction", Num(eb)},
      {"layer[Bed].particle_diameter", "2e-2"},  // a ~0.2 Pa drop: u and C nearly uniform
      {"layer[Bed].dispersion_coefficient", "0"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", "400"},
      {"initial.y[Nitrogen]", Num(1.0 - f.initial_a - kTraceB)},
      {"initial.y[Butane]", Num(f.initial_a)},
      {"initial.y[Isobutane]", Num(kTraceB)},
      {"step[Feed].time", "60"},
      {"step[Feed].bottom[Feed inlet].velocity", Num(u)},
      {"step[Feed].bottom[Feed inlet].temperature", "400"},
      {"step[Feed].bottom[Feed inlet].y[Butane]", Num(f.feed_a)},
      {"step[Feed].bottom[Feed inlet].y[Isobutane]", Num(kTraceB)},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", Num(1.0 - f.feed_a - kTraceB)},
      {"step[Feed].top.pressure", "1e5"},
      {"adsorbent[Catalyst].reaction[R1].rate.pre_exp_factor", Num(k)},
  };
  for (const auto& [path, text] : values) sim.SetParameterText(path, text);
  d.settings.advection_scheme_ = f.scheme;
  d.settings.reltol = 1e-7;
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;

  RunOptions options;
  options.cycles = 1;
  options.on_message = [](LogLevel, const std::string&) {};
  FrontRun out;
  out.run = sim.Run(options);
  const auto la = sim.Log().GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Butane");
  const auto lb = sim.Log().GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Isobutane");
  const auto& a = la.values;
  const auto& b = lb.values;
  for (size_t r = 0; r < a.size() && r < b.size(); ++r) {
    const bool late = r < la.times.size() && la.times[r] - la.times.front() >= 30.0;
    for (size_t i = 1; i + 1 < a[r].size(); ++i) {  // bed cells (not the ghosts)
      out.max_a = std::max(out.max_a, a[r][i]);
      out.min_a = std::min(out.min_a, a[r][i]);
      out.max_b = std::max(out.max_b, b[r][i]);
      out.max_sum = std::max(out.max_sum, a[r][i] + b[r][i]);
      if (late) out.max_sum_late = std::max(out.max_sum_late, a[r][i] + b[r][i]);
    }
  }
  return out;
}

const char* Name(AdvectionScheme s) {
  switch (s) {
    case AdvectionScheme::Upwind: return "Upwind";
    case AdvectionScheme::WENO: return "WENO";
    case AdvectionScheme::VanLeer: return "van Leer";
    case AdvectionScheme::WENOScaled: return "WENOScaled";
  }
  return "?";
}

constexpr AdvectionScheme kAllSchemes[] = {AdvectionScheme::Upwind, AdvectionScheme::WENOScaled,
                                           AdvectionScheme::VanLeer, AdvectionScheme::WENO};

}  // namespace

TEST(ReactionFrontAdvection, SteepFirstOrderFrontRunsUnderEveryScheme) {
  for (double feed_a : {4.5e-3, 0.1}) {
    // The product can never exceed what the feed brings in: y_A,in + y_B,in.
    const double invariant = feed_a + kTraceB;
    long upwind_steps = 0;
    for (auto scheme : kAllSchemes) {
      SCOPED_TRACE(std::string(Name(scheme)) + ", feed " + Num(feed_a));
      const FrontRun r = RunFront({.scheme = scheme, .feed_a = feed_a});
      std::printf("[reaction front] feed %-6g %-10s steps %6ld, Newton convergence failures %4ld, "
                  "error test failures %4ld, max (y_A + y_B) - invariant = %+.2e (t >= 30 s: %+.2e), %.2f s\n",
                  feed_a, Name(scheme), r.run.stats.num_steps, r.run.stats.num_conv_fails,
                  r.run.stats.num_err_test_fails, r.max_sum - invariant, r.max_sum_late - invariant,
                  r.run.wall_time_s);
      ASSERT_TRUE(r.run.Ok()) << r.run.message;
      if (scheme == AdvectionScheme::Upwind) {
        upwind_steps = r.run.stats.num_steps;
        // Measured 197 (4500 ppm) and 317 (10 %) steps, no failures.
        EXPECT_LT(r.run.stats.num_steps, 500);
        EXPECT_EQ(r.run.stats.num_conv_fails, 0);
        // Upwind is monotone: the invariant holds to the integration error
        // of the start-up front, which scales with the feed: measured
        // +2.7e-10 (4500 ppm) and +4.1e-9 (10 %) on Linux, +1.9e-7 (10 %) on
        // Windows, against a high-order overshoot of 15 % of the feed.
        EXPECT_LT(r.max_sum - invariant, 1e-8 + 1e-5 * feed_a);
      }
      if (scheme == AdvectionScheme::WENOScaled) {
        // The acceptance target of #356: within a small factor of Upwind.
        // Measured 436 steps (2.2 x Upwind) at 4500 ppm and 662 (2.1 x) at
        // 10 %, no Newton failures; WENO took 12994 and 3921, van Leer 8483
        // and 5385.
        EXPECT_LT(r.run.stats.num_steps, 3 * upwind_steps);
        EXPECT_EQ(r.run.stats.num_conv_fails, 0);
        // The reaction invariant once the start-up front (the step of y_A +
        // y_B from the initial gas to the feed, which every high-order scheme
        // overshoots by up to 15 %) has left: measured +1.5e-5 (0.3 % of the
        // feed) and +2.3e-4 (0.2 %). The weights are per component, so the
        // invariant is not kept exactly; one set of weights shared by the
        // components keeps it to 1e-9, but needs the face bound removed to
        // run fast (with it, ~1000 Newton failures on Fernandez2015_RFR_Dry,
        // without it -1e-3 negative cells and a 25 % CH4 overshoot).
        EXPECT_LT(r.max_sum_late - invariant, 0.01 * feed_a);
      }
    }
  }
}

TEST(ReactionFrontAdvection, StepFrontOvershoot) {
  for (auto scheme : kAllSchemes) {
    const FrontRun r = RunFront({.scheme = scheme, .feed_a = 0.5, .initial_a = 0.2, .damkohler = 0.0});
    std::printf("[step front] %-10s steps %6ld, max y_A - 0.5 = %+.3e, 0.2 - min y_A = %+.3e\n", Name(scheme),
                r.run.stats.num_steps, r.max_a - 0.5, 0.2 - r.min_a);
    ASSERT_TRUE(r.run.Ok()) << r.run.message;
    if (scheme == AdvectionScheme::Upwind) {
      EXPECT_LT(r.max_a - 0.5, 1e-6);  // monotone; measured 2.8e-8
      EXPECT_LT(0.2 - r.min_a, 1e-6);
    }
    if (scheme == AdvectionScheme::WENOScaled) {
      // A 0.2 -> 0.5 step is not steep relative to its scale (s = 0.5), so
      // once it has spread over a few cells the weights are near linear and
      // the linear scheme's overshoot shows. Measured +1.57e-2 (5 % of the
      // jump) and an undershoot of 2.6e-3; WENO 2.4e-7 and 4.5e-8, van Leer
      // 1.5e-7 and 0. The bound is the price of the dissipation that damps
      // the reaction-front ripples (docs/numerics.md).
      EXPECT_LT(r.max_a - 0.5, 0.025);
      EXPECT_LT(0.2 - r.min_a, 0.005);
    }
  }
}

}  // namespace adsim
