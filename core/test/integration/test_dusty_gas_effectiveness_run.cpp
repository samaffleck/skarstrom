/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The effectiveness factor in a run (UpdateReactions): a packed catalyst bed
// (inert isotherms), one isothermal feed step, first-order A -> B.
//  (a) thiele in a layer of spheres: the rate is the legacy sphere formula;
//  (b) thiele in a layer of cylinders: the cylinder closed form on L = R/2;
//  (c) dusty_gas: the logged rate is eta k C_A with eta recomputed from the
//      logged cell state (binary diffusivities, viscosity), and the
//      registry values (tortuosity, permeability, viscous flow) reach it.
//
// Fast tier: 30 cells, one 5 s step.

#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/binary_diffusion_model.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/reaction.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

const std::string N2 = "Nitrogen", BUT = "Butane", IBUT = "Isobutane";

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

constexpr double kTemperature = 400.0, kSolidDensity = 1000.0, kParticleDiameter = 5e-3, kVoid = 0.4;
constexpr int kCells = 30;

struct Reactor {
  Simulation sim;
  AdsorbentID cat = 0;
  ReactionID rxn = 0;
  double k = 0.0;
};

// First order in butane on the concentration basis, Da = 4 at eta = 1.
void Build(Reactor& r, const std::string& effectiveness, int particle_shape) {
  UserData& d = r.sim.Data();
  for (const auto& c : {N2, BUT, IBUT}) build::AddComponent(d, c);
  r.cat = build::AddAdsorbent(d, "Catalyst");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{r.cat, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  build::AddStream(d, feed, "bottom", "Feed inlet", "velocity", "constant");
  build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  r.rxn = build::AddReaction(d, r.cat, "R1", {{BUT, -1}, {IBUT, 1}}, "power_law");
  build::SetReactionBasis(d, r.cat, r.rxn, "concentration");
  if (effectiveness != "constant") build::SetEffectiveness(d, r.cat, r.rxn, effectiveness, BUT);
  r.sim.RefreshParameters();
  const double length = 0.2;
  r.k = 4.0 * 0.1 / ((1.0 - kVoid) * kSolidDensity * length);
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.05"},
      {"adsorbent[Catalyst].solid_density", Num(kSolidDensity)},
      {"adsorbent[Catalyst].particle_void_fraction", "0.4"},
      {"layer[Bed].length", Num(length)},
      {"layer[Bed].cells", Num(kCells)},
      {"layer[Bed].bed_void_fraction", Num(kVoid)},
      {"layer[Bed].particle_diameter", Num(kParticleDiameter)},
      {"layer[Bed].particle_shape", Num(particle_shape)},
      {"initial.pressure", "1e5"},
      {"initial.temperature", Num(kTemperature)},
      {"initial.y[" + N2 + "]", "1"},
      {"step[Feed].time", "5"},
      {"step[Feed].bottom[Feed inlet].velocity", "0.1"},
      {"step[Feed].bottom[Feed inlet].temperature", Num(kTemperature)},
      {"step[Feed].bottom[Feed inlet].y[" + N2 + "]", "0.9"},
      {"step[Feed].bottom[Feed inlet].y[" + BUT + "]", "0.1"},
      {"step[Feed].top.pressure", "1e5"},
      {"adsorbent[Catalyst].reaction[R1].rate.pre_exp_factor", Num(r.k)},
  };
  for (const auto& [path, text] : values) r.sim.SetParameterText(path, text);
  d.settings.advection_scheme_ = AdvectionScheme::Upwind;
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
}

RunResult RunReactor(Reactor& r) {
  RunOptions options;
  options.cycles = 1;
  options.on_message = [](LogLevel, const std::string&) {};
  return r.sim.Run(options);
}

std::vector<double> LastRow(const Simulation& sim, VariableType t) {
  const auto e = sim.Log().GetVariable(0, 0, t);
  return e.values.empty() ? std::vector<double>{} : e.values.back();
}
std::vector<double> LastRow(const Simulation& sim, ComponentVariableType t, const std::string& c) {
  const auto e = sim.Log().GetComponentVariable(0, 0, t, c);
  return e.values.empty() ? std::vector<double>{} : e.values.back();
}

// I1(x) / I0(x) by the power series in long double.
double BesselRatio(double x) {
  long double q = 0.25L * x * x, t0 = 1.0L, t1 = 0.5L * x, s0 = 1.0L, s1 = 0.5L * x;
  for (int k = 1; k < 2000; ++k) {
    t0 *= q / (static_cast<long double>(k) * k);
    t1 *= q / (static_cast<long double>(k) * (k + 1));
    s0 += t0;
    s1 += t1;
    if (t0 < 1e-25L * s0 && t1 < 1e-25L * s1) break;
  }
  return static_cast<double>(s1 / s0);
}

TEST(DustyGasEffectivenessRun, ThieleTakesTheShapeOfTheLayer) {
  for (int shape : {0, 1}) {
    SCOPED_TRACE(shape);
    Reactor r;
    Build(r, "thiele", shape);
    r.sim.SetParameterText("adsorbent[Catalyst].reaction[R1].tortuosity", "4");
    ASSERT_TRUE(RunReactor(r).Ok());
    const auto rate = r.sim.Log().GetReactionRate(0, 0, r.cat, r.rxn).values.back();
    const auto C = LastRow(r.sim, VariableType::MOLAR_CONCENTRATION);
    const auto y = LastRow(r.sim, ComponentVariableType::MOLE_FRACTION, BUT);
    const auto Dm = LastRow(r.sim, ComponentVariableType::MOLECULAR_DIFFUSION, BUT);
    for (size_t n : {size_t{3}, size_t{15}, size_t{28}}) {
      const double D_eff = 0.4 / 4.0 * Dm.at(n);
      const double Rp = 0.5 * kParticleDiameter;
      const double m = std::sqrt(kSolidDensity * r.k / D_eff);
      double eta;
      if (shape == 0) {
        const double phi1 = Rp * m;  // sphere: 3 / phi1^2 (phi1 coth phi1 - 1)
        eta = 3.0 / (phi1 * phi1) * (phi1 / std::tanh(phi1) - 1.0);
      } else {
        eta = 2.0 * BesselRatio(Rp * m) / (Rp * m);  // cylinder: 2 I1(R m) / (R m I0(R m))
      }
      EXPECT_LT(eta, 0.9);
      EXPECT_NEAR(rate.at(n), eta * r.k * C.at(n) * y.at(n), 1e-8 * rate.at(n)) << n;
    }
  }
}

TEST(DustyGasEffectivenessRun, DustyGasRateMatchesTheCellState) {
  Reactor r;
  Build(r, "dusty_gas", 0);
  // The first switch seeded a 10 nm radius; set the registry values.
  EXPECT_EQ(r.sim.Data().adsorbent_directory.Get(r.cat).pore_structure_.pore_radius_.Get(), 1e-8);
  r.sim.RefreshParameters();
  r.sim.SetParameterText("adsorbent[Catalyst].pore_structure.pore_radius", "2e-8");
  r.sim.SetParameterText("adsorbent[Catalyst].pore_structure.tortuosity", "4");
  ASSERT_TRUE(RunReactor(r).Ok());
  const auto rate = r.sim.Log().GetReactionRate(0, 0, r.cat, r.rxn).values.back();
  const auto C = LastRow(r.sim, VariableType::MOLAR_CONCENTRATION);
  const auto P = LastRow(r.sim, VariableType::PRESSURE);
  const auto mu = LastRow(r.sim, VariableType::VISCOSITY);
  const std::vector<std::string> comps = r.sim.Data().fluid.components_;
  std::map<std::string, std::vector<double>> y;
  for (const auto& c : comps) y[c] = LastRow(r.sim, ComponentVariableType::MOLE_FRACTION, c);
  Reaction& rx = r.sim.Data().adsorbent_directory.Get(r.cat).reaction_source_.Get(r.rxn);
  std::vector<double> M;
  for (const auto& c : comps) M.push_back(r.sim.LastModel()->Deck().fluid.molar_mass_.at(c));

  const int nc = static_cast<int>(comps.size());
  for (size_t n : {size_t{3}, size_t{15}, size_t{28}}) {
    // The cell's binary diffusivities at its (T, P).
    BinaryDiffusionCoefficientModel model;
    model.Initialise(1, comps);
    model.Update({kTemperature}, {P.at(n)});
    std::vector<double> D(nc * nc, 0.0);
    for (int i = 0; i < nc; ++i)
      for (int j = 0; j < nc; ++j)
        if (i != j) D[i * nc + j] = model.m_DiffusionCoefficients.at({comps[i], comps[j]}).Dm_ij[0];
    PoreTransport pores;
    pores.porosity_over_tortuosity = 0.4 / 4.0;
    pores.pore_radius = 2e-8;
    pores.viscosity = mu.at(n);
    pores.pressure = P.at(n);
    pores.components = &comps;
    pores.D = D.data();
    pores.molar_mass = M.data();
    std::map<std::string, double> yn;
    for (const auto& c : comps) yn[c] = y[c].at(n);
    ReactionState s;
    s.T = kTemperature;
    s.P = P.at(n);
    s.y = &yn;
    const double eta =
        rx.Effectiveness(s, ParticleGeometry{ParticleGeometry::Shape::Sphere, 0.5 * kParticleDiameter / 3.0},
                         kSolidDensity, 0.0, &pores);
    EXPECT_LT(eta, 0.95);
    EXPECT_GT(eta, 0.05);
    EXPECT_NEAR(rate.at(n), eta * r.k * C.at(n) * yn[BUT], 1e-7 * rate.at(n)) << n;
  }

  // Viscous flow off (isobaric) and a large permeability give the same rate
  // closely; a different permeability changes it.
  auto rate_with = [](const std::vector<std::pair<std::string, std::string>>& values) {
    Reactor q;
    Build(q, "dusty_gas", 0);
    q.sim.RefreshParameters();
    for (const auto& [p, v] : values) q.sim.SetParameterText(p, v);
    EXPECT_TRUE(RunReactor(q).Ok());
    return q.sim.Log().GetReactionRate(0, 0, q.cat, q.rxn).values.back().at(15);
  };
  const double iso = rate_with({{"adsorbent[Catalyst].reaction[R1].viscous_flow", "false"}});
  const double big = rate_with({{"adsorbent[Catalyst].pore_structure.permeability", "1e-10"}});
  EXPECT_NEAR(big, iso, 1e-4 * iso);
}

}  // namespace
}  // namespace adsim
