/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// A run with the gas-to-catalyst film of a reaction (ExternalFilm::Correlation):
// in every cell the logged rate of a first-order A -> B is the series
// resistance C_A / (1 / k + rho_b / (k_f a_v)), with k_f = Sh D_A / d_p from
// the cell's film Sherwood number; with the film off (the default) it is
// k C_A. The film lowers the conversion.
//
// Fast tier: 30 cells, one 10 s step, two cycles.

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

const std::string N2 = "Nitrogen", BUT = "Butane", IBUT = "Isobutane";

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

constexpr double kT = 400.0, kRhoS = 1000.0, kEb = 0.4, kDp = 2e-2, kU = 0.1, kL = 0.2;
// Da = rho_b k L / u = 4: the film (k_f a_v about 4 1/s here) is as slow as the rate.
constexpr double kK = 4.0 * kU / ((1.0 - kEb) * kRhoS * kL);  // [m3/(kg s)]

struct FilmRun {
  Simulation sim;
  double conversion = 0.0;
};

void BuildAndRun(FilmRun& r, bool film) {
  UserData& d = r.sim.Data();
  for (const auto& c : {N2, BUT, IBUT}) build::AddComponent(d, c);
  const AdsorbentID cat = build::AddAdsorbent(d, "Catalyst");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{cat, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  const size_t feed_in = build::AddStream(d, feed, "bottom", "Feed inlet", "velocity", "constant");
  const size_t outlet = build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  const ReactionID rx = build::AddReaction(d, cat, "R1", {{BUT, -1}, {IBUT, 1}}, "power_law");
  build::SetReactionBasis(d, cat, rx, "concentration");
  build::SetKPI(d, BUT, {feed_in}, {outlet});
  build::SetReactionKPI(d, BUT, {IBUT});
  r.sim.RefreshParameters();

  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.05"},
      {"adsorbent[Catalyst].solid_density", Num(kRhoS)},
      {"adsorbent[Catalyst].heat_capacity", "900"},
      {"adsorbent[Catalyst].particle_void_fraction", "0.4"},
      {"layer[Bed].length", Num(kL)},
      {"layer[Bed].cells", "30"},
      {"layer[Bed].bed_void_fraction", Num(kEb)},
      {"layer[Bed].particle_diameter", Num(kDp)},
      {"initial.pressure", "1e5"},
      {"initial.temperature", Num(kT)},
      {"initial.y[Nitrogen]", "1"},
      {"step[Feed].time", "10"},
      {"step[Feed].bottom[Feed inlet].velocity", Num(kU)},
      {"step[Feed].bottom[Feed inlet].temperature", Num(kT)},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", "0.9"},
      {"step[Feed].bottom[Feed inlet].y[Butane]", "0.1"},
      {"step[Feed].top.pressure", "1e5"},
      {"adsorbent[Catalyst].reaction[R1].rate.pre_exp_factor", Num(kK)},
      {"adsorbent[Catalyst].reaction[R1].heat_of_reaction", "0"},
      {"adsorbent[Catalyst].reaction[R1].heat_mode", "constant"},
      {"adsorbent[Catalyst].reaction[R1].external_film", film ? "correlation" : "none"},
  };
  for (const auto& [path, text] : values) r.sim.SetParameterText(path, text);
  d.settings.advection_scheme_ = AdvectionScheme::Upwind;
  d.settings.css.method_ = CSSMethod::NONE;
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;

  RunOptions options;
  options.cycles = 2;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult run = r.sim.Run(options);
  ASSERT_TRUE(run.Ok()) << run.message;
  for (const auto& k : r.sim.KPIs(1))
    if (k.component == BUT) r.conversion = k.conversion;
}

// The rate field of the last evaluated state against the closed form.
void ExpectSeriesRate(FilmRun& r, bool film) {
  const auto& st = *r.sim.RunEquations();
  ASSERT_EQ(st.reaction_fields.size(), 1u);
  const auto& rate = st.reaction_fields[0]->rate.var;
  const auto& y = st.mole_fraction.at(BUT).var;
  const auto& P = st.pressure.var;
  const auto& T = st.fluid_temperature.var;
  const auto& Sh = st.sherwood_number.var;
  const auto& D = st.molecular_diffusion.at(BUT).var;
  const auto& dv = st.domain_vectors;
  int checked = 0;
  for (int n = 1; n + 1 < static_cast<int>(rate.size()); ++n) {
    if (dv.IsVoidCell(n)) continue;
    const double C = y[n] * P[n] / (constants::kIdealGasConstant * T[n]);
    if (!(C > 1e-6)) continue;
    double want = kK * C;
    if (film) {
      const double kfa = Sh[n] * D[n] / dv.dp[n] * dv.av[n];
      ASSERT_GT(kfa, 0.0);
      want = C / (1.0 / kK + dv.bulk_density[n] / kfa);
    }
    EXPECT_NEAR(rate[n], want, 1e-9 * want) << "cell " << n;
    ++checked;
  }
  EXPECT_GT(checked, 20);
}

TEST(ReactionExternalFilmRun, RateIsTheSeriesResistanceInEveryCell) {
  FilmRun off, on;
  BuildAndRun(off, false);
  BuildAndRun(on, true);
  ExpectSeriesRate(off, false);
  ExpectSeriesRate(on, true);
  // The film is a resistance in series: the conversion falls, here by a
  // useful margin (k_f a_v is comparable with rho_b k).
  EXPECT_GT(off.conversion, 0.9);
  EXPECT_LT(on.conversion, off.conversion - 0.05);
  EXPECT_GT(on.conversion, 0.5);
}

}  // namespace
}  // namespace adsim
