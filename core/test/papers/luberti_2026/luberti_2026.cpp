/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Luberti & Wright (2026), "Purification of krypton from an air separation
// unit krypton-xenon concentrate by pressure swing adsorption", Adsorption 33
// (2027) 3, doi:10.1007/s10450-026-00728-6 (CC BY 4.0). See README.md in this
// folder for the provenance of every value, the model-form audit and the
// attribution runs.
//
// A model-to-model comparison: the paper is a simulation study (gPROMS). Its
// 2-bed, 6-step modified Skarstrom cycle (Fig. 3) is laid out on one bed:
//
//   1 AD  40 s  feed 0.0654 mol/s (93 % Kr, 7 % Xe, 303 K) at the bottom; the
//               top holds P_AD through the product valve and gives the purge
//               draw to step 4 (the other bed's PU, connected)
//   2 DPE 10 s  top valve, connected to step 5 (PPE); bottom closed
//   3 BD  10 s  bottom to 1 bar; top closed
//   4 PU  40 s  top: purge of P/F x 0.0654 mol/s of product (connected to the
//               AD draw); bottom at 1 bar
//   5 PPE 10 s  top valve, connected to step 2; bottom closed
//   6 PR  10 s  top: counter-current product pressurisation to P_AD from the
//               product buffer tank (fed by the AD product valve); bottom closed
//
// The decks are built from kind names (deck_builder.h) and the registry.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

#include "../../fixtures/atomic_write.h"
#include "../../fixtures/validation_metrics.h"

namespace adsim {
namespace {

const std::string KR = "Krypton", XE = "Xenon";
constexpr const char* kPaper = "luberti_2026";

constexpr double kR = constants::kIdealGasConstant;  // [J/(mol K)]
constexpr double kT = 303.0;                          // feed, initial and wall temperature [K] (Table 3, Sect. 2)
constexpr double kFeed = 0.0654;                      // molar feed flow [mol/s] (Table 3)
constexpr double kYKr = 0.93;                         // feed Kr mole fraction (Table 3)
constexpr double kPBD = 1.0e5;                        // blowdown and purge pressure [Pa] (Table 3)
constexpr double kVoid = 0.37;                        // bed void fraction (Table 2)
constexpr double kDp = 2.0e-3;                        // particle diameter [m] (Table 2)
constexpr double kMKr = 0.083798;                     // Kr molar mass [kg/mol]

// Step times (Fig. 3 caption): t_AD = t_PU = 40 s, t_BD = t_PR = t_DPE = t_PPE = 10 s.
constexpr double kTAD = 40.0, kTShort = 10.0;

enum class Sorbent { ActivatedCarbon, Zeolite13X };

// Table 2: physical properties and extended-Langmuir parameters. b0 [bar^-1],
// (-dH) [J/mol].
struct SorbentData {
  const char* name;
  double rho_s;  // particle density [kg/m3]
  double cp;     // [J/(kg K)]
  double qs;     // saturation capacity, the same for Kr and Xe [mol/kg]
  double b0_kr, b0_xe;
  double dh_kr, dh_xe;
};
const SorbentData kAC = {"SorboNorit B3", 730.0, 900.0, 6.335, 2.546e-5, 1.690e-5, 22000.0, 28000.0};
const SorbentData k13X = {"Koestrolith 13X-K2", 1080.0, 920.0, 11.344, 2.694e-6, 2.352e-6, 25000.0, 32000.0};

// Table 3: bed and transport parameters at each adsorption pressure.
struct PressureLevel {
  double p_ad;  // [bar]
  double L, D;  // [m]
  double dz;    // axial mass dispersion [m2/s]
  double kz;    // axial thermal dispersion [W/(m K)]
  double hw;    // wall heat transfer coefficient [W/(m2 K)]
};
const PressureLevel kP3 = {3.0, 0.246, 0.082, 4.5e-4, 0.33, 21.6};
const PressureLevel kP6 = {6.0, 0.348, 0.058, 3.6e-4, 0.60, 41.7};
const PressureLevel kP9 = {9.0, 0.432, 0.048, 3.3e-4, 0.86, 60.3};

struct Case {
  Sorbent sorbent = Sorbent::Zeolite13X;
  PressureLevel level = kP9;
  double pf = 0.47;              // purge-to-feed ratio (molar)
  bool isothermal = false;       // Runs 25-26
  int cells = 50;
  double k_ldf = 50.0;           // equilibrium theory: a fast LDF [1/s]
  double cv_pe = 0.5;            // equalisation valve [mol/(s bar)] (assumption)
  double cv_product = 2.0;       // product (back-pressure) valve [mol/(s bar)] (assumption)
  int max_cycles = 200;
};

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

void Set(Simulation& sim, const std::vector<std::pair<std::string, std::string>>& values) {
  for (const auto& [path, text] : values) {
    try {
      sim.SetParameterText(path, text);
    } catch (const std::exception& e) {
      ADD_FAILURE() << "parameter " << path << " = " << text << ": " << e.what();
    }
  }
}

const SorbentData& Data(Sorbent s) { return s == Sorbent::ActivatedCarbon ? kAC : k13X; }

struct Deck {
  Simulation sim;
  size_t ad = 0, dpe = 0, bd = 0, pu = 0, ppe = 0, pr = 0;
  size_t feed_ep = 0, product_ep = 0, draw_ep = 0, purge_ep = 0, pr_ep = 0, bd_ep = 0, pu_out_ep = 0;
};

void BuildDeck(Deck& deck, const Case& c) {
  Simulation& sim = deck.sim;
  UserData& d = sim.Data();
  const SorbentData& s = Data(c.sorbent);
  const PressureLevel& lv = c.level;
  const double p_ad = lv.p_ad * 1e5;

  build::AddComponent(d, KR);
  build::AddComponent(d, XE);
  const AdsorbentID ads = build::AddAdsorbent(d, s.name);
  build::SetIsotherm(d, ads, "extended_single_site_langmuir_p", {KR, XE});
  for (const auto& comp : {KR, XE}) build::SetRateModel(d, ads, comp, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");

  // 1 AD: feed in at the bottom; product valve and purge draw at the top.
  deck.ad = build::AddStep(d, "AD");
  build::SetFlowBoundary(d, deck.ad, "bottom", "inlet");
  deck.feed_ep = build::AddStream(d, deck.ad, "bottom", "Feed", "molar_flow", "constant");
  build::SetFlowBoundary(d, deck.ad, "top", "outlet");
  deck.product_ep = build::AddValveStream(d, deck.ad, "top", "Product", "constant");
  deck.draw_ep = build::AddStream(d, deck.ad, "top", "Purge draw", "molar_flow", "constant");

  // 2 DPE: top valve to the other bed (step 5).
  deck.dpe = build::AddStep(d, "DPE");
  build::SetFlowBoundary(d, deck.dpe, "top", "outlet");
  const size_t dpe_ep = build::AddValveStream(d, deck.dpe, "top", "Equalisation out", "constant");

  // 3 BD: counter-current blowdown to 1 bar.
  deck.bd = build::AddStep(d, "BD");
  deck.bd_ep = build::SetPressureBoundary(d, deck.bd, "bottom", "outlet", "exponential");

  // 4 PU: product purge at the top, offgas at 1 bar at the bottom.
  deck.pu = build::AddStep(d, "PU");
  build::SetFlowBoundary(d, deck.pu, "top", "inlet");
  deck.purge_ep = build::AddStream(d, deck.pu, "top", "Purge", "molar_flow", "constant");
  deck.pu_out_ep = build::SetPressureBoundary(d, deck.pu, "bottom", "outlet", "constant");

  // 5 PPE: top valve from the other bed (step 2).
  deck.ppe = build::AddStep(d, "PPE");
  build::SetFlowBoundary(d, deck.ppe, "top", "inlet");
  const size_t ppe_ep = build::AddValveStream(d, deck.ppe, "top", "Equalisation in", "constant");

  // 6 PR: counter-current product pressurisation from the buffer tank.
  deck.pr = build::AddStep(d, "PR");
  deck.pr_ep = build::SetPressureBoundary(d, deck.pr, "top", "inlet", "exponential");

  build::Connect(d, deck.draw_ep, deck.purge_ep);
  build::Connect(d, dpe_ep, ppe_ep);
  build::SetBufferTank(d, deck.pr_ep, deck.product_ep);

  // Eq. 2: Kr recovery = (product at the top during AD - purge - PR) / feed.
  build::SetKPI(d, KR, {deck.feed_ep}, {deck.product_ep, deck.draw_ep}, {deck.purge_ep, deck.pr_ep});
  // Eq. 4 by complement: the offgas (BD and PU bottoms) as Xe product.
  build::SetKPI(d, XE, {deck.feed_ep}, {deck.bd_ep, deck.pu_out_ep});
  sim.RefreshParameters();

  if (std::getenv("LUBERTI_DUMP_PARAMS")) {
    for (const auto& p : sim.Parameters().All()) std::cout << p.path << " = " << sim.GetParameterText(p.path) << "\n";
  }

  const std::string a = "adsorbent[1].";
  const double b_kr = s.b0_kr * 1e-5, b_xe = s.b0_xe * 1e-5;  // bar^-1 -> Pa^-1
  std::vector<std::pair<std::string, std::string>> v = {
      {"bed.diameter", Num(lv.D)},
      {"bed.ambient_temperature", Num(kT)},
      {a + "solid_density", Num(s.rho_s)},
      {a + "heat_capacity", Num(s.cp)},
      {a + "particle_void_fraction", "0"},
      {a + "isotherm[" + KR + "].m1", Num(s.qs)},
      {a + "isotherm[" + KR + "].b1", Num(b_kr)},
      {a + "isotherm[" + KR + "].q1", Num(s.dh_kr)},
      {a + "isotherm[" + XE + "].m1", Num(s.qs)},
      {a + "isotherm[" + XE + "].b1", Num(b_xe)},
      {a + "isotherm[" + XE + "].q1", Num(s.dh_xe)},
      {a + "heat_of_adsorption[" + KR + "]", Num(s.dh_kr)},
      {a + "heat_of_adsorption[" + XE + "]", Num(s.dh_xe)},
      {a + "kinetics[" + KR + "].k", Num(c.k_ldf)},
      {a + "kinetics[" + XE + "].k", Num(c.k_ldf)},
      {"layer[1].length", Num(lv.L)},
      {"layer[1].cells", Num(c.cells)},
      {"layer[1].bed_void_fraction", Num(kVoid)},
      {"layer[1].particle_diameter", Num(kDp)},
      {"layer[1].dispersion_coefficient", Num(lv.dz)},
      {"layer[1].thermal_conductivity", Num(lv.kz)},
      {"layer[1].internal_htc", Num(lv.hw)},
      // The paper's wall is at T_w = 303 K: a large outer coefficient holds it there.
      {"layer[1].external_htc", "1e4"},
      {"initial.pressure", Num(p_ad)},
      {"initial.temperature", Num(kT)},
      {"initial.wall_temperature", Num(kT)},
      {"initial.y[" + KR + "]", "1"},
      {"initial.y[" + XE + "]", "0"},
      {"step[AD].time", Num(kTAD)},
      {"step[DPE].time", Num(kTShort)},
      {"step[BD].time", Num(kTShort)},
      {"step[PU].time", Num(kTAD)},
      {"step[PPE].time", Num(kTShort)},
      {"step[PR].time", Num(kTShort)},
      {"step[AD].bottom[Feed].molar_flow", Num(kFeed)},
      {"step[AD].bottom[Feed].temperature", Num(kT)},
      {"step[AD].bottom[Feed].y[" + KR + "]", Num(kYKr)},
      {"step[AD].bottom[Feed].y[" + XE + "]", Num(1.0 - kYKr)},
      {"step[AD].top[Product].pressure", Num(p_ad)},
      {"step[AD].top[Product].cv", Num(c.cv_product)},
      {"step[AD].top[Purge draw].molar_flow", Num(c.pf * kFeed)},
      {"step[PU].top[Purge].molar_flow", Num(c.pf * kFeed)},
      {"step[PU].top[Purge].temperature", Num(kT)},
      {"step[PU].top[Purge].y[" + KR + "]", "1"},
      {"step[PU].top[Purge].y[" + XE + "]", "0"},
      {"step[PU].bottom.pressure", Num(kPBD)},
      {"step[BD].bottom.pressure", Num(kPBD)},
      {"step[DPE].top[Equalisation out].pressure", Num(0.5 * (p_ad + kPBD))},
      {"step[DPE].top[Equalisation out].cv", Num(c.cv_pe)},
      {"step[PPE].top[Equalisation in].pressure", Num(0.5 * (p_ad + kPBD))},
      {"step[PPE].top[Equalisation in].cv", Num(c.cv_pe)},
      {"step[PPE].top[Equalisation in].temperature", Num(kT)},
      {"step[PPE].top[Equalisation in].y[" + KR + "]", "1"},
      {"step[PPE].top[Equalisation in].y[" + XE + "]", "0"},
      {"step[PR].top.pressure", Num(p_ad)},
      {"step[PR].top.temperature", Num(kT)},
      {"step[PR].top.y[" + KR + "]", "1"},
      {"step[PR].top.y[" + XE + "]", "0"},
      {"settings.max_cycles_to_keep", "1"},
  };
  Set(sim, v);
  if (c.isothermal) d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
  d.cycle.number_of_cycles_ = c.max_cycles;
}

struct Outcome {
  bool ok = false;
  std::string message;
  int cycles = 0;
  bool css = false;
  double purity = NAN, recovery = NAN, productivity = NAN, offgas_purity = NAN;  // [%], [%], [mol/(kg h)], [%]
};

Outcome RunCase(const Case& c, const std::string& save_as = "") {
  Deck deck;
  BuildDeck(deck, c);
  RunOptions options;
  options.cycles = c.max_cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult r = deck.sim.Run(options);
  Outcome o;
  o.ok = r.Ok();
  o.message = r.message;
  o.cycles = r.cycles_run;
  o.css = r.css_reached;
  if (!o.ok) return o;
  for (const auto& k : deck.sim.KPIs(-1)) {
    if (k.component == KR) {
      o.purity = 100.0 * k.purity;
      o.recovery = 100.0 * k.recovery;
      o.productivity = k.productivity_mass / kMKr * 3600.0;
    } else if (k.component == XE) {
      o.offgas_purity = 100.0 * (1.0 - k.purity);
    }
  }
  if (!save_as.empty()) test::SaveDeckAtomically(deck.sim.Data(), save_as);
  return o;
}

}  // namespace

class Luberti2026Test : public ::testing::Test {};

TEST_F(Luberti2026Test, Run21_Zeolite13X_9bar) {
  Case c;
  const Outcome o = RunCase(c);
  ASSERT_TRUE(o.ok) << o.message;
  std::cout << "[Luberti] Run 21: cycles " << o.cycles << " css " << o.css << " purity " << o.purity << " recovery "
            << o.recovery << " productivity " << o.productivity << " offgas " << o.offgas_purity << "\n";
}

}  // namespace adsim
