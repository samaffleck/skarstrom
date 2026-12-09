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

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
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
  double purge_scale = 1.0;      // probe only: purge molar flow = pf * purge_scale * feed
  bool isothermal = false;       // Runs 25-26
  int cells = 50;
  double k_ldf_kr = 50.0;        // equilibrium theory: a fast LDF [1/s]
  double k_ldf_xe = 50.0;
  // Equalisation: true (default) = valves connected top to top; the beds
  // meet where the gas balance puts them, and the gas is conserved at CSS,
  // as in the paper (Sect. 2: mass balance errors 0.001-0.01 %). false =
  // probe only: each bed follows an exponential pressure ramp to the
  // paper's (P_AD + P_BD) / 2 (Fig. 8a), the receiving bed takes the
  // donor's gas through a buffer tank. This does NOT conserve the gas.
  bool pe_valves = true;
  // Equalisation valve [mol/(s bar)] (assumption; the paper gives no valve
  // model). The beds equalise within the 10 s step for C_v >= 0.25, and
  // C_v 0.25-2 change the KPIs by < 0.01 points (13X, 9 bar).
  double cv_pe = 0.5;
  double cv_product = 2.0;       // product (back-pressure) valve [mol/(s bar)] (assumption)
  int max_cycles = 300;
  // css.min_cycles (0: the deck default, 5). The paper needs 30-40 cycles.
  // Isothermal Run 26 starts near a plateau: its state change dips below
  // the CSS tolerance at cycles 4-6 (recovery 57.0 %), then rises as the Xe
  // front moves in, and the recovery drifts to 50.8 %. The CSS check does
  // not count a cycle whose state change rose (StateChangeRising), so the
  // run stops at cycle 23 with 50.80 %. Before that check the suite set 40
  // here; without it, the run stopped at cycle 6 with 57.03 %.
  int min_cycles = 0;
  int acceleration = 2;          // settings.acceleration_method: 0 none, 1 Aitken, 2 Anderson, 3 Newton-Krylov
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
  // Both adsorbents of the paper are in the deck (adsorbent[1] AC, adsorbent[2]
  // 13X); the layer composition selects the one of the case.
  const AdsorbentID ads_ac = build::AddAdsorbent(d, kAC.name);
  const AdsorbentID ads_13x = build::AddAdsorbent(d, k13X.name);
  for (const AdsorbentID id : {ads_ac, ads_13x}) {
    build::SetIsotherm(d, id, "extended_single_site_langmuir_p", {KR, XE});
    for (const auto& comp : {KR, XE}) build::SetRateModel(d, id, comp, "ldf", "constant");
  }
  const AdsorbentID ads = c.sorbent == Sorbent::ActivatedCarbon ? ads_ac : ads_13x;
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

  // 2 DPE: top to the other bed (step 5).
  deck.dpe = build::AddStep(d, "DPE");
  size_t dpe_ep = 0;
  if (c.pe_valves) {
    build::SetFlowBoundary(d, deck.dpe, "top", "outlet");
    dpe_ep = build::AddValveStream(d, deck.dpe, "top", "Equalisation out", "constant");
  } else {
    dpe_ep = build::SetPressureBoundary(d, deck.dpe, "top", "outlet", "exponential");
  }

  // 3 BD: counter-current blowdown to 1 bar.
  deck.bd = build::AddStep(d, "BD");
  deck.bd_ep = build::SetPressureBoundary(d, deck.bd, "bottom", "outlet", "exponential");

  // 4 PU: product purge at the top, offgas at 1 bar at the bottom.
  deck.pu = build::AddStep(d, "PU");
  build::SetFlowBoundary(d, deck.pu, "top", "inlet");
  deck.purge_ep = build::AddStream(d, deck.pu, "top", "Purge", "molar_flow", "constant");
  deck.pu_out_ep = build::SetPressureBoundary(d, deck.pu, "bottom", "outlet", "constant");

  // 5 PPE: top from the other bed (step 2).
  deck.ppe = build::AddStep(d, "PPE");
  size_t ppe_ep = 0;
  if (c.pe_valves) {
    build::SetFlowBoundary(d, deck.ppe, "top", "inlet");
    ppe_ep = build::AddValveStream(d, deck.ppe, "top", "Equalisation in", "constant");
  } else {
    ppe_ep = build::SetPressureBoundary(d, deck.ppe, "top", "inlet", "exponential");
  }

  // 6 PR: counter-current product pressurisation from the buffer tank.
  deck.pr = build::AddStep(d, "PR");
  deck.pr_ep = build::SetPressureBoundary(d, deck.pr, "top", "inlet", "exponential");

  build::Connect(d, deck.draw_ep, deck.purge_ep);
  if (c.pe_valves)
    build::Connect(d, dpe_ep, ppe_ep);
  else
    build::SetBufferTank(d, ppe_ep, dpe_ep);
  build::SetBufferTank(d, deck.pr_ep, deck.product_ep);

  // Eq. 2: Kr recovery = (product at the top during AD - purge - PR) / feed.
  build::SetKPI(d, KR, {deck.feed_ep}, {deck.product_ep, deck.draw_ep}, {deck.purge_ep, deck.pr_ep});
  // Eq. 4 by complement: the offgas (BD and PU bottoms) as Xe product.
  build::SetKPI(d, XE, {deck.feed_ep}, {deck.bd_ep, deck.pu_out_ep});
  sim.RefreshParameters();

  if (std::getenv("LUBERTI_DUMP_PARAMS")) {
    for (const auto& p : sim.Parameters().All()) std::cout << p.Path() << " = " << sim.GetParameterText(p.Path()) << "\n";
  }

  (void)s;
  // User variables: the operating values a user changes (P/F, pressures, step
  // times, valve coefficients) and every value used in more than one place.
  // The deck's fields refer to them by name.
  struct Var {
    const char* name;
    const char* category;
    std::string value;  // SI; empty when `formula` defines it
    const char* formula;
    const char* description;
  };
  const std::vector<Var> vars = {
      {"feed_flow", "molar_flow_rate", Num(kFeed), "", "Feed molar flow (Table 3)"},
      {"purge_to_feed", "dimensionless", Num(c.pf * c.purge_scale), "",
       "P/F: purge molar flow / feed molar flow (Sect. 4.1; Tables 4-6)"},
      {"purge_flow", "molar_flow_rate", "", "purge_to_feed * feed_flow", "Purge molar flow, drawn in AD, fed in PU"},
      {"y_kr_feed", "mole_fraction", Num(kYKr), "", "Kr mole fraction of the feed (Table 3)"},
      {"T_feed", "temperature", Num(kT), "", "Feed, purge and pressurisation gas temperature (Table 3)"},
      {"T_wall", "temperature", Num(kT), "", "Wall temperature T_w (assumption: the feed temperature)"},
      {"p_ad", "pressure", Num(p_ad), "", "Adsorption pressure P_AD (Table 3)"},
      {"p_bd", "pressure", Num(kPBD), "", "Blowdown and purge pressure P_BD (Table 3)"},
      {"p_eq", "pressure", "", "(p_ad + p_bd) / 2",
       "Paper's equalisation pressure (Sect. 4.2); first-cycle guess of the equalisation valves"},
      {"cv_pe", "custom", Num(c.cv_pe), "", "Equalisation valve coefficient [mol/(s bar)], DPE and PPE (assumption)"},
      {"cv_product", "custom", Num(c.cv_product), "", "Product back-pressure valve coefficient [mol/(s bar)] (assumption)"},
      {"t_ad", "time", Num(kTAD), "", "Adsorption and purge step time (Fig. 3)"},
      {"t_short", "time", Num(kTShort), "", "DPE, BD, PPE and PR step time (Fig. 3)"},
      {"k_ldf_kr", "inverse_time", Num(c.k_ldf_kr), "", "Kr LDF coefficient (50 1/s stands in for equilibrium theory)"},
      {"k_ldf_xe", "inverse_time", Num(c.k_ldf_xe), "", "Xe LDF coefficient (50 1/s stands in for equilibrium theory)"},
      {"qs_ac", "adsorbed_concentration", Num(kAC.qs), "", "AC saturation capacity, Kr and Xe (Table 2)"},
      {"qs_13x", "adsorbed_concentration", Num(k13X.qs), "", "13X saturation capacity, Kr and Xe (Table 2)"},
      {"dH_kr_ac", "specific_molar_energy", Num(kAC.dh_kr), "", "-dH Kr on AC (Table 2)"},
      {"dH_xe_ac", "specific_molar_energy", Num(kAC.dh_xe), "", "-dH Xe on AC (Table 2)"},
      {"dH_kr_13x", "specific_molar_energy", Num(k13X.dh_kr), "", "-dH Kr on 13X (Table 2)"},
      {"dH_xe_13x", "specific_molar_energy", Num(k13X.dh_xe), "", "-dH Xe on 13X (Table 2)"},
  };
  for (const Var& var : vars) build::AddVariable(d, var.name, var.category, var.formula, var.description);
  sim.RefreshParameters();
  std::vector<std::pair<std::string, std::string>> v;
  for (const Var& var : vars)
    if (!var.value.empty()) v.emplace_back(std::string("variable[") + var.name + "]", var.value);

  // Adsorbents (Table 2): b_0 in bar^-1 -> Pa^-1.
  struct AdsVals {
    const SorbentData* data;
    const char* qs;
    const char* dh_kr;
    const char* dh_xe;
  };
  const AdsVals ads_vals[] = {{&kAC, "qs_ac", "dH_kr_ac", "dH_xe_ac"}, {&k13X, "qs_13x", "dH_kr_13x", "dH_xe_13x"}};
  for (int i = 0; i < 2; ++i) {
    const AdsVals& av = ads_vals[i];
    const std::string a = "adsorbent[" + std::to_string(i + 1) + "].";
    v.insert(v.end(), {
                          {a + "solid_density", Num(av.data->rho_s)},
                          {a + "heat_capacity", Num(av.data->cp)},
                          {a + "particle_void_fraction", "0"},
                          {a + "isotherm[" + KR + "].m1", av.qs},
                          {a + "isotherm[" + KR + "].b1", Num(av.data->b0_kr * 1e-5)},
                          {a + "isotherm[" + KR + "].q1", av.dh_kr},
                          {a + "isotherm[" + XE + "].m1", av.qs},
                          {a + "isotherm[" + XE + "].b1", Num(av.data->b0_xe * 1e-5)},
                          {a + "isotherm[" + XE + "].q1", av.dh_xe},
                          {a + "heat_of_adsorption[" + KR + "]", av.dh_kr},
                          {a + "heat_of_adsorption[" + XE + "]", av.dh_xe},
                          {a + "kinetics[" + KR + "].k", "k_ldf_kr"},
                          {a + "kinetics[" + XE + "].k", "k_ldf_xe"},
                      });
  }
  v.insert(v.end(), {
      {"bed.diameter", Num(lv.D)},
      {"bed.ambient_temperature", "T_wall"},
      {"layer[1].length", Num(lv.L)},
      {"layer[1].cells", Num(c.cells)},
      {"layer[1].bed_void_fraction", Num(kVoid)},
      {"layer[1].particle_diameter", Num(kDp)},
      {"layer[1].dispersion_coefficient", Num(lv.dz)},
      {"layer[1].heat_dispersion_coefficient", Num(lv.kz)},
      {"layer[1].internal_htc", Num(lv.hw)},
      // The paper's wall is at T_w = 303 K: a large outer coefficient holds it there.
      {"layer[1].external_htc", "1e4"},
      {"initial.pressure", "p_ad"},
      {"initial.temperature", "T_feed"},
      {"initial.wall_temperature", "T_wall"},
      {"initial.y[" + KR + "]", "1"},
      {"initial.y[" + XE + "]", "0"},
      {"step[AD].time", "t_ad"},
      {"step[DPE].time", "t_short"},
      {"step[BD].time", "t_short"},
      {"step[PU].time", "t_ad"},
      {"step[PPE].time", "t_short"},
      {"step[PR].time", "t_short"},
      {"step[AD].bottom[Feed].molar_flow", "feed_flow"},
      {"step[AD].bottom[Feed].temperature", "T_feed"},
      {"step[AD].bottom[Feed].y[" + KR + "]", "y_kr_feed"},
      {"step[AD].bottom[Feed].y[" + XE + "]", "1 - y_kr_feed"},
      {"step[AD].top[Product].pressure", "p_ad"},
      {"step[AD].top[Product].valve.cv", "cv_product"},
      {"step[AD].top[Purge draw].molar_flow", "purge_flow"},
      {"step[PU].top[Purge].molar_flow", "purge_flow"},
      {"step[PU].top[Purge].temperature", "T_feed"},
      {"step[PU].top[Purge].y[" + KR + "]", "1"},
      {"step[PU].top[Purge].y[" + XE + "]", "0"},
      {"step[PU].bottom.pressure", "p_bd"},
      {"step[BD].bottom.pressure_exponential_end", "p_bd"},
      {"step[PR].top.pressure_exponential_end", "p_ad"},
      {"step[PR].top.temperature", "T_feed"},
      {"step[PR].top.y[" + KR + "]", "1"},
      {"step[PR].top.y[" + XE + "]", "0"},
      // LUBERTI_PE_CSV keeps every cycle so their step-end pressures can be read.
      {"settings.max_cycles_to_keep", std::getenv("LUBERTI_PE_CSV") ? Num(c.max_cycles) : "1"},
      {"css.method", std::getenv("LUBERTI_CSS_METHOD") ? std::getenv("LUBERTI_CSS_METHOD") : "3"},  // per-component mass balance + state change
      {"settings.acceleration_method", Num(c.acceleration)},
  });
  if (c.min_cycles > 0) v.emplace_back("css.min_cycles", std::to_string(c.min_cycles));
  if (c.pe_valves) {
    v.insert(v.end(), {{"step[DPE].top[Equalisation out].pressure", "p_eq"},
                       {"step[DPE].top[Equalisation out].valve.cv", "cv_pe"},
                       {"step[PPE].top[Equalisation in].pressure", "p_eq"},
                       {"step[PPE].top[Equalisation in].valve.cv", "cv_pe"},
                       {"step[PPE].top[Equalisation in].temperature", "T_feed"},
                       {"step[PPE].top[Equalisation in].y[" + KR + "]", "1"},
                       {"step[PPE].top[Equalisation in].y[" + XE + "]", "0"}});
  } else {
    v.insert(v.end(), {{"step[DPE].top.pressure_exponential_end", "p_eq"},
                       {"step[PPE].top.pressure_exponential_end", "p_eq"},
                       {"step[PPE].top.temperature", "T_feed"},
                       {"step[PPE].top.y[" + KR + "]", "1"},
                       {"step[PPE].top.y[" + XE + "]", "0"}});
  }
  // Probe: the first-cycle guess of the partner pressure at the DPE valve [bar]
  // (default p_eq). DPE runs before PPE, so only DPE uses a guess.
  if (const char* g = std::getenv("LUBERTI_PE_GUESS"))
    if (c.pe_valves) v.emplace_back("step[DPE].top[Equalisation out].pressure", Num(std::atof(g) * 1e5));
  if (const char* g = std::getenv("LUBERTI_PPE_GUESS"))
    if (c.pe_valves) v.emplace_back("step[PPE].top[Equalisation in].pressure", Num(std::atof(g) * 1e5));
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
  if (const char* csv = std::getenv("LUBERTI_PE_CSV")) {
    // Per cycle: the top-end pressure at the end of DPE and of PPE [bar].
    std::ofstream out(csv);
    out << "cycle,dpe_top_end_bar,ppe_top_end_bar,css_cycle\n";
    for (int cyc = 0; cyc < o.cycles; ++cyc) {
      double dpe = NAN, ppe = NAN;
      for (const auto& e : deck.sim.StepEndPressures(cyc)) {
        if (e.step_name == "DPE") dpe = e.top / 1e5;
        if (e.step_name == "PPE") ppe = e.top / 1e5;
      }
      out << cyc + 1 << "," << std::setprecision(10) << dpe << "," << ppe << "," << (o.css ? o.cycles : -1) << "\n";
    }
  }
  if (const char* ser = std::getenv("LUBERTI_PE_SERIES")) {
    // Every logged cycle, through DPE and PPE (time from the step start [s]): the
    // top face pressure (what the valve reads), the top cell pressure, the
    // bed-mean pressure [bar] and the valve flow out of the bed [mol/s].
    std::ofstream out(ser);
    out << "cycle,step,t_s,p_face_bar,p_top_cell_bar,p_bed_mean_bar,outflow_mol_s\n";
    const auto names = deck.sim.StepNames();
    for (int cyc = 0; cyc < o.cycles; ++cyc) {
      const TimeSeries top = deck.sim.Series("pressure", {}, SeriesLocation::Top, 0.0, cyc);
      const double t0 = deck.sim.Profile("pressure", {}, cyc, 0).time.front();
      for (int st = 0; st < static_cast<int>(names.size()); ++st) {
        if (names[st] != "DPE" && names[st] != "PPE") continue;
        const std::string stream = names[st] == "DPE" ? "Equalisation out" : "Equalisation in";
        const TimeSeries flow = deck.sim.StreamSeries(st, stream, "molar_flow_rate", {}, cyc);
        const AxialProfile P = deck.sim.Profile("pressure", {}, cyc, st);
        const double a = P.time.front() - t0;
        auto interp = [](const std::vector<double>& x, const std::vector<double>& y, double t) -> double {
          if (x.empty()) return NAN;
          if (t <= x.front()) return y.front();
          for (size_t i = 1; i < x.size(); ++i)
            if (t <= x[i]) return x[i] > x[i - 1] ? y[i - 1] + (y[i] - y[i - 1]) * (t - x[i - 1]) / (x[i] - x[i - 1]) : y[i];
          return y.back();
        };
        for (size_t r = 0; r < P.rows; ++r) {
          const double t = P.time[r] - t0;
          double mean = 0.0;
          for (size_t j = 0; j < P.cols; ++j) mean += P.values[r * P.cols + j];
          mean /= P.cols;
          // The face at the step start: the first logged point of this step, not the last of the step before.
          std::vector<double> ft, fv;
          for (size_t i = 0; i < top.time.size(); ++i)
            if (top.time[i] >= a - 1e-9) ft.push_back(top.time[i]), fv.push_back(top.values[i]);
          double face = NAN;
          if (r == 0) {
            size_t k = 0;
            while (k + 1 < ft.size() && ft[k + 1] <= a + 1e-9) ++k;
            face = fv.empty() ? NAN : fv[k];
          } else {
            face = interp(ft, fv, t);
          }
          out << cyc + 1 << "," << names[st] << "," << std::setprecision(8) << t - a << "," << face / 1e5 << ","
              << P.values[r * P.cols + P.cols - 1] / 1e5 << "," << mean / 1e5 << ","
              << interp(flow.time, flow.values, t - a) << "\n";
        }
      }
    }
  }
  if (const char* tab = std::getenv("LUBERTI_STEP_TABLE")) {
    // First and last cycle, every step: pressures at the step's first and last logged instant [bar].
    std::ofstream out(tab);
    out << "cycle,step,when,p_top_face_bar,p_top_cell_bar,p_bottom_face_bar,p_bottom_cell_bar,p_bed_mean_bar\n";
    const auto names = deck.sim.StepNames();
    for (int cyc : {0, o.cycles - 1}) {
      const TimeSeries top = deck.sim.Series("pressure", {}, SeriesLocation::Top, 0.0, cyc);
      const TimeSeries bot = deck.sim.Series("pressure", {}, SeriesLocation::Bottom, 0.0, cyc);
      const double t0 = deck.sim.Profile("pressure", {}, cyc, 0).time.front();
      for (int st = 0; st < static_cast<int>(names.size()); ++st) {
        const AxialProfile P = deck.sim.Profile("pressure", {}, cyc, st);
        const double a = P.time.front() - t0, b = P.time.back() - t0;
        auto at = [&](const TimeSeries& s, bool first) -> double {
          // First: the first logged point at the step start (after the previous step's last point).
          double v = NAN;
          for (size_t i = 0; i < s.time.size(); ++i) {
            if (first && s.time[i] >= a - 1e-9) {
              size_t k = i;
              while (k + 1 < s.time.size() && s.time[k + 1] <= a + 1e-9) ++k;
              return s.values[k];
            }
            // Last: the step's own point at its end (the next step's first point shares that time).
            if (!first && s.time[i] >= b - 1e-9) return s.values[i];
            v = s.values[i];
          }
          return v;
        };
        for (int w = 0; w < 2; ++w) {
          const size_t r = w == 0 ? 0 : P.rows - 1;
          double mean = 0.0;
          for (size_t j = 0; j < P.cols; ++j) mean += P.values[r * P.cols + j];
          mean /= P.cols;
          out << cyc + 1 << "," << names[st] << "," << (w == 0 ? "start" : "end") << "," << std::setprecision(6)
              << at(top, w == 0) / 1e5 << "," << P.values[r * P.cols + P.cols - 1] / 1e5 << "," << at(bot, w == 0) / 1e5
              << "," << P.values[r * P.cols] / 1e5 << "," << mean / 1e5 << "\n";
        }
      }
    }
  }
  if (const char* avg = std::getenv("LUBERTI_STEP_AVG")) {
    // Last cycle, per step: the time-averaged top pressure and bed-average pressure [bar].
    std::ofstream out(avg);
    out << "step,name,duration_s,top_avg_bar,bed_avg_bar,top_end_bar\n";
    const auto names = deck.sim.StepNames();
    const TimeSeries top = deck.sim.Series("pressure", {}, SeriesLocation::Top, 0.0, -1);
    const double t0 = deck.sim.Profile("pressure", {}, -1, 0).time.front();
    const auto ends = deck.sim.StepEndPressures(-1);
    for (int st = 0; st < static_cast<int>(names.size()); ++st) {
      const AxialProfile P = deck.sim.Profile("pressure", {}, -1, st);
      const double a = P.time.front() - t0, b = P.time.back() - t0;
      double bed = 0.0;
      for (size_t r = 1; r < P.rows; ++r) {
        double m0 = 0, m1 = 0;
        for (size_t j = 0; j < P.cols; ++j) m0 += P.values[(r - 1) * P.cols + j], m1 += P.values[r * P.cols + j];
        bed += 0.5 * (m0 + m1) / P.cols * (P.time[r] - P.time[r - 1]);
      }
      double tp = 0.0;
      for (size_t i = 1; i < top.time.size(); ++i) {
        const double lo = std::max(a, top.time[i - 1]), hi = std::min(b, top.time[i]);
        if (hi > lo && top.time[i] > top.time[i - 1]) tp += 0.5 * (top.values[i] + top.values[i - 1]) * (hi - lo);
      }
      out << st + 1 << "," << names[st] << "," << (b - a) << "," << std::setprecision(10) << tp / (b - a) / 1e5 << ","
          << bed / (b - a) / 1e5 << "," << ends[st].top / 1e5 << "\n";
    }
  }
  if (std::getenv("LUBERTI_VERBOSE")) {
    Simulation& sim = deck.sim;
    const auto css = sim.CSSHistory();
    if (std::getenv("LUBERTI_TRACE")) {  // per cycle: Kr recovery and the CSS record
      for (int cyc = 0; cyc < o.cycles; ++cyc)
        for (const auto& k : sim.KPIs(cyc))
          if (k.component == KR) {
            std::cout << "  trace cycle " << cyc << ": recovery " << 100 * k.recovery;
            if (cyc < static_cast<int>(css.size()))
              std::cout << " css error " << css[cyc].error << " state " << css[cyc].state_change << " passing "
                        << css[cyc].passing_cycles;
            std::cout << "\n";
          }
    }
    if (!css.empty())
      std::cout << "  CSS last: error " << css.back().error << " tol " << css.back().tolerance << " state "
                << css.back().state_change << " / " << css.back().state_tolerance << "\n";
    for (const auto& k : sim.KPIs())
      if (k.component == KR && (k.cycle % 20 == 19 || k.cycle < 3))
        std::cout << "  cycle " << k.cycle + 1 << ": purity " << 100.0 * k.purity << " recovery " << 100.0 * k.recovery
                  << "\n";
    auto integral = [](const TimeSeries& ts) {
      double sum = 0.0;
      for (size_t i = 1; i < ts.time.size() && i < ts.values.size(); ++i)
        sum += 0.5 * (ts.values[i] + ts.values[i - 1]) * (ts.time[i] - ts.time[i - 1]);
      return sum;
    };
    for (const auto& st : sim.Streams()) {
      std::cout << "  moles " << st.step_name << " / " << st.name << ": total "
                << integral(sim.EndpointSeries(st.endpoint_id, "molar_flow_rate")) << " Kr "
                << integral(sim.EndpointSeries(st.endpoint_id, "molar_flow", KR)) << " Xe "
                << integral(sim.EndpointSeries(st.endpoint_id, "molar_flow", XE)) << "\n";
    }
    {
      const AxialProfile y = sim.Profile("mole_fraction", KR, -1, 0);
      const AxialProfile q = sim.Profile("adsorbed_concentration", KR, -1, 0);
      const AxialProfile T = sim.Profile("temperature", {}, -1, 0);
      const double L = y.z.back() + 0.5 * (y.z[1] - y.z[0]);
      std::cout << "  end of AD (z/L: y_Kr, q_Kr, T):";
      for (double f : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0}) {
        size_t j = std::min(y.cols - 1, static_cast<size_t>(f * L / (L / y.cols)));
        const size_t r = y.rows - 1;
        std::cout << " " << f << ": " << y.values[r * y.cols + j] << ", " << q.values[(q.rows - 1) * q.cols + j]
                  << ", " << T.values[(T.rows - 1) * T.cols + j] << ";";
      }
      std::cout << "\n";
    }
    for (const auto& e : sim.StepEndPressures())
      std::cout << "  " << e.step_name << " ends: bottom " << e.bottom / 1e5 << " top " << e.top / 1e5 << " bar\n";
    const int nsteps = static_cast<int>(sim.StepNames().size());
    for (int st = 0; st < nsteps; ++st) {
      const AxialProfile T = sim.Profile("temperature", {}, -1, st);
      double tmin = 1e9, tmax = -1e9, first = 0, last = 0;
      for (size_t r = 0; r < T.rows; ++r) {
        double m = 0;
        for (size_t j = 0; j < T.cols; ++j) m += T.values[r * T.cols + j];
        m /= T.cols;
        if (r == 0) first = m;
        last = m;
        tmin = std::min(tmin, m);
        tmax = std::max(tmax, m);
      }
      std::cout << "  " << sim.StepNames()[st] << ": bed-mean T " << first << " -> " << last << " (min " << tmin
                << ", max " << tmax << ")\n";
    }
  }
  if (!save_as.empty()) {
    test::SaveDeckAtomically(deck.sim.Data(), save_as);
    if (std::getenv("LUBERTI_VERBOSE")) {  // check that the saved deck reloads and runs
      Simulation again = Simulation::FromFile(save_as);
      RunOptions opts;  // the deck's own cycle count and CSS settings
      opts.on_message = [](LogLevel, const std::string&) {};
      const RunResult r = again.Run(opts);
      for (const auto& rec : again.KPIs(-1))
        if (rec.component == KR)
          std::cout << "  reloaded deck: cycles " << r.cycles_run << " css " << r.css_reached << " Kr purity "
                    << 100 * rec.purity << " recovery " << 100 * rec.recovery << "\n";
    }
  }
  return o;
}

}  // namespace

// One run of Tables 4-6 at the paper's own P/F.
struct PaperRun {
  int number;
  Sorbent sorbent;
  const PressureLevel* level;
  double pf;
  bool isothermal = false;
  bool mass_transfer = false;  // Runs 27-28: LDF from the paper's effective macropore diffusivities
  // Regression bounds (measured error rounded up; README "Step 5"): purity,
  // recovery and offgas purity in percentage points, productivity relative.
  double tol_purity = 1e9, tol_recovery = 1e9, tol_productivity = 1e9, tol_offgas = 1e9;
};

std::string RunName(int n) {
  char buf[8];
  std::snprintf(buf, sizeof(buf), "Run%02d", n);
  return buf;
}

// The effective macropore diffusivities of Sect. 4.3 (at 9 bar) as an LDF
// coefficient 15 D_e / r_p^2 (Glueckauf), r_p = 1 mm.
constexpr double kDeKr = 9.4e-8, kDeXe = 9.3e-8;  // [m2/s]

class Luberti2026Test : public ::testing::TestWithParam<PaperRun> {};

TEST_P(Luberti2026Test, Run) {
  const PaperRun& pr = GetParam();
  Case c;
  c.sorbent = pr.sorbent;
  c.level = *pr.level;
  c.pf = pr.pf;
  c.isothermal = pr.isothermal;
  if (pr.mass_transfer) {
    const double rp = 0.5 * kDp;
    c.k_ldf_kr = 15.0 * kDeKr / (rp * rp);
    c.k_ldf_xe = 15.0 * kDeXe / (rp * rp);
  }
  const Outcome o = RunCase(c);
  ASSERT_TRUE(o.ok) << o.message;
  EXPECT_TRUE(o.css) << "no cyclic steady state in " << o.cycles << " cycles";
  std::cout << "[Luberti] " << RunName(pr.number) << ": cycles " << o.cycles << " purity " << o.purity
            << " recovery " << o.recovery << " productivity " << o.productivity << " offgas " << o.offgas_purity
            << std::endl;

  using namespace validation;
  const std::string id = RunName(pr.number);
  CaseReport report(kPaper, id);
  report.CheckAbs("Kr purity", o.purity, Reference(kPaper, id, "Kr_purity"), pr.tol_purity);
  report.CheckAbs("Kr recovery", o.recovery, Reference(kPaper, id, "Kr_recovery"), pr.tol_recovery);
  report.CheckRel("Bed productivity", o.productivity, Reference(kPaper, id, "productivity"), pr.tol_productivity);
  report.CheckAbs("Kr purity in the offgas", o.offgas_purity, Reference(kPaper, id, "offgas_Kr_purity"), pr.tol_offgas);
}

// The deck keeps the paper's operating values as user variables: one change of
// P/F, a pressure or a valve coefficient reaches every field that uses it.
TEST(Luberti2026Deck, VariablesDriveTheirFields) {
  Deck deck;
  Case c;
  BuildDeck(deck, c);
  Simulation& sim = deck.sim;
  sim.SetParameter("variable[purge_to_feed]", 0.6);
  sim.SetParameter("variable[cv_pe]", 0.8);
  sim.SetParameter("variable[p_ad]", 6e5);
  EXPECT_NEAR(sim.GetParameter("step[AD].top[Purge draw].molar_flow"), 0.6 * kFeed, 1e-12);
  EXPECT_NEAR(sim.GetParameter("step[PU].top[Purge].molar_flow"), 0.6 * kFeed, 1e-12);
  EXPECT_DOUBLE_EQ(sim.GetParameter("step[DPE].top[Equalisation out].valve.cv"), 0.8);
  EXPECT_DOUBLE_EQ(sim.GetParameter("step[PPE].top[Equalisation in].valve.cv"), 0.8);
  EXPECT_DOUBLE_EQ(sim.GetParameter("step[AD].top[Product].pressure"), 6e5);
  EXPECT_DOUBLE_EQ(sim.GetParameter("step[PR].top.pressure_exponential_end"), 6e5);
  EXPECT_DOUBLE_EQ(sim.GetParameter("step[DPE].top[Equalisation out].pressure"), 3.5e5);  // p_eq
  // Both adsorbents are in the deck; the layer uses the case's one (13X).
  EXPECT_DOUBLE_EQ(sim.GetParameter("adsorbent[1].isotherm[" + KR + "].m1"), kAC.qs);
  EXPECT_DOUBLE_EQ(sim.GetParameter("adsorbent[2].isotherm[" + XE + "].m1"), k13X.qs);
  EXPECT_DOUBLE_EQ(sim.GetParameter("adsorbent[2].heat_of_adsorption[" + KR + "]"),
                   sim.GetParameter("adsorbent[2].isotherm[" + KR + "].q1"));
}

const Sorbent AC = Sorbent::ActivatedCarbon, Z13X = Sorbent::Zeolite13X;

// Tables 4-6 (P/F as printed). Bounds (purity, recovery, productivity,
// offgas): the measured error of the default deck (in the comment, same
// order) rounded up with a small margin; README "Step 5".
const PaperRun kRuns[] = {
    {1, AC, &kP3, 0.73, false, false, 0.10, 3.3, 0.17, 0.7},  // 0.078 / 2.90 / 0.148 / 0.33
    {2, AC, &kP3, 0.75, false, false, 0.09, 3.5, 0.20, 0.7},  // 0.060 / 3.18 / 0.181 / 0.32
    {3, AC, &kP3, 0.78, false, false, 0.05, 3.3, 0.23, 0.6},  // 0.027 / 2.95 / 0.208 / 0.29
    {4, AC, &kP3, 0.81, false, false, 0.03, 3.4, 0.30, 0.6},  // 0.009 / 3.01 / 0.275 / 0.25
    {5, AC, &kP6, 0.64, false, false, 0.12, 6.1, 0.24, 1.0},  // 0.097 / 5.79 / 0.221 / 0.64
    {6, AC, &kP6, 0.66, false, false, 0.09, 5.6, 0.24, 0.9},  // 0.069 / 5.29 / 0.222 / 0.56
    {7, AC, &kP6, 0.68, false, false, 0.05, 5.5, 0.26, 0.8},  // 0.030 / 5.18 / 0.239 / 0.47
    {8, AC, &kP6, 0.70, false, false, 0.03, 5.6, 0.28, 0.8},  // 0.010 / 5.27 / 0.264 / 0.47
    {9, AC, &kP9, 0.62, false, false, 0.12, 9.6, 0.32, 1.4},  // 0.100 / 9.27 / 0.296 / 1.07
    {10, AC, &kP9, 0.64, false, false, 0.09, 8.8, 0.32, 1.2},  // 0.070 / 8.47 / 0.299 / 0.90
    {11, AC, &kP9, 0.66, false, false, 0.05, 8.8, 0.34, 1.3},  // 0.030 / 8.46 / 0.323 / 0.91
    {12, AC, &kP9, 0.68, false, false, 0.03, 8.9, 0.37, 1.2},  // 0.010 / 8.55 / 0.354 / 0.81
    {13, Z13X, &kP3, 0.57, false, false, 0.29, 1.8, 0.06, 0.7},  // 0.262 / 1.47 / 0.045 / 0.38
    {14, Z13X, &kP3, 0.60, false, false, 0.04, 3.0, 0.10, 0.7},  // 0.016 / 2.64 / 0.083 / 0.39
    {15, Z13X, &kP3, 0.63, false, false, 0.04, 3.1, 0.12, 0.7},  // 0.015 / 2.70 / 0.096 / 0.34
    {16, Z13X, &kP3, 0.66, false, false, 0.03, 2.9, 0.12, 0.6},  // 0.008 / 2.56 / 0.104 / 0.28
    {17, Z13X, &kP6, 0.49, false, false, 0.03, 6.4, 0.18, 1.4},  // 0.002 / 6.07 / 0.162 / 1.05
    {18, Z13X, &kP6, 0.51, false, false, 0.08, 6.7, 0.20, 1.3},  // 0.053 / 6.31 / 0.177 / 0.93
    {19, Z13X, &kP6, 0.53, false, false, 0.05, 6.0, 0.19, 1.2},  // 0.028 / 5.63 / 0.170 / 0.82
    {20, Z13X, &kP6, 0.55, false, false, 0.03, 5.9, 0.20, 1.0},  // 0.010 / 5.52 / 0.178 / 0.69
    {21, Z13X, &kP9, 0.47, false, false, 0.08, 10.8, 0.26, 2.1},  // 0.060 / 10.50 / 0.235 / 1.71
    {22, Z13X, &kP9, 0.49, false, false, 0.09, 10.9, 0.27, 2.0},  // 0.066 / 10.58 / 0.249 / 1.61
    {23, Z13X, &kP9, 0.51, false, false, 0.05, 10.8, 0.28, 1.8},  // 0.030 / 10.41 / 0.260 / 1.49
    {24, Z13X, &kP9, 0.53, false, false, 0.03, 9.9, 0.28, 1.6},  // 0.010 / 9.51 / 0.257 / 1.26
    {25, Z13X, &kP9, 0.11, true, false, 0.12, 26.0, 0.34, 13.3},  // 0.100 / 25.67 / 0.323 / 12.93
    {26, Z13X, &kP9, 0.14, true, false, 0.03, 26.6, 0.36, 11.8},  // 0.010 / 26.20 / 0.342 / 11.43
    {27, Z13X, &kP9, 0.52, false, true, 0.08, 7.5, 0.22, 1.3},  // 0.053 / 7.13 / 0.199 / 0.93
    {28, Z13X, &kP9, 0.60, false, true, 0.03, 7.6, 0.29, 1.1},  // 0.010 / 7.29 / 0.266 / 0.78
};

INSTANTIATE_TEST_SUITE_P(Tables, Luberti2026Test, ::testing::ValuesIn(kRuns),
                         [](const ::testing::TestParamInfo<PaperRun>& info) { return RunName(info.param.number); });

}  // namespace adsim

namespace adsim {
// Probe runs for the attribution (not part of the suite): one case per
// P/F in LUBERTI_PF (comma separated), sorbent LUBERTI_SORBENT (ac|13x),
// pressure LUBERTI_P (3|6|9). Run with --gtest_also_run_disabled_tests.
TEST(Luberti2026Probe, DISABLED_Probe) {
  Case c;
  const char* sorb = std::getenv("LUBERTI_SORBENT");
  if (sorb && std::string(sorb) == "ac") c.sorbent = Sorbent::ActivatedCarbon;
  const char* p = std::getenv("LUBERTI_P");
  if (p) c.level = std::string(p) == "3" ? kP3 : std::string(p) == "6" ? kP6 : kP9;
  if (std::getenv("LUBERTI_ISOTHERMAL")) c.isothermal = true;
  if (std::getenv("LUBERTI_IMPOSED_PE")) c.pe_valves = false;
  if (const char* v = std::getenv("LUBERTI_CV_PE")) c.cv_pe = std::atof(v);
  if (const char* k = std::getenv("LUBERTI_K")) c.k_ldf_kr = c.k_ldf_xe = std::atof(k);
  if (const char* n = std::getenv("LUBERTI_CELLS")) c.cells = std::atoi(n);
  if (const char* a = std::getenv("LUBERTI_ACCEL")) c.acceleration = std::atoi(a);
  // Volumetric P/F at the actual pressures: purge molar = P/F x feed x P_BD / P_AD.
  if (std::getenv("LUBERTI_VOLUMETRIC_PF")) c.purge_scale = kPBD / (c.level.p_ad * 1e5);
  if (const char* m = std::getenv("LUBERTI_MAX_CYCLES")) c.max_cycles = std::atoi(m);
  if (const char* m = std::getenv("LUBERTI_MIN_CYCLES")) c.min_cycles = std::atoi(m);
  std::string list = std::getenv("LUBERTI_PF") ? std::getenv("LUBERTI_PF") : "0.47";
  size_t pos = 0;
  while (pos < list.size()) {
    size_t next = list.find(',', pos);
    if (next == std::string::npos) next = list.size();
    c.pf = std::atof(list.substr(pos, next - pos).c_str());
    // LUBERTI_SAVE=<path>: save the deck (after the run) for the CLI or Python.
    const char* save = std::getenv("LUBERTI_SAVE");
    const Outcome o = RunCase(c, save ? save : "");
    std::cout << "[probe] sorbent " << (c.sorbent == Sorbent::ActivatedCarbon ? "AC" : "13X") << " P " << c.level.p_ad
              << " PF " << c.pf << ": ok " << o.ok << " cycles " << o.cycles << " css " << o.css << " purity "
              << o.purity << " recovery " << o.recovery << " productivity " << o.productivity << " offgas "
              << o.offgas_purity << std::endl;
    pos = next + 1;
  }
}
}  // namespace adsim
