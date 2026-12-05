/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Fernandez, Marin, Diez, Ordonez (2015), coal mine ventilation air methane
// combustion in a catalytic reverse flow reactor: influence of emission
// humidity. Fuel Processing Technology 133, 202-209,
// doi:10.1016/j.fuproc.2015.02.005. See README.md in this folder for the
// provenance of every value, the model-form audit and the attribution runs.
//
//   LightOff_Dry       the isothermal fixed bed of ground catalyst (Sect. 2.2,
//                      Fig. 2a): methane conversion against temperature with
//                      the printed kinetics (Eq. 1). The steady catalytic-bed
//                      example deck.
//   RFR_Dry_Profiles   the bench-scale reverse flow reactor (Sect. 2.3) at the
//                      four dry operating points of Figs. 3-4: the axial
//                      temperature profile at mid half-cycle at cyclic steady
//                      state against the five thermocouples. Fig. 4b is the
//                      reverse-flow example deck.
//   RFR_Wet_Fig6b      5400 ppm CH4, 37000 ppm H2O, t_sw = 300 s: the profiles
//                      at the beginning, middle and end of a half-cycle
//                      (Fig. 6b), with the water-inhibited LHHW rate.
//   RFR_Stability_Dry  the fourteen dry experiments of the stability map
//                      (Fig. 7a): ignited (stable) or extinguished, as a count
//                      of experiments classified correctly. One test per map
//                      point (Fernandez2015StabilityDryPoint) and one
//                      aggregate test (Fernandez2015StabilityDry).
//
// The decks are built from kind names (deck_builder.h) and the registry.

#include <gtest/gtest.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../../fixtures/atomic_write.h"
#include "../../fixtures/validation_metrics.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

const std::string CH4 = "Methane", O2 = "Oxygen", N2 = "Nitrogen", CO2 = "CarbonDioxide", H2O = "Water";
constexpr const char* kPaper = "fernandez_2015";
constexpr const char* kData = "data/fernandez_2015/";

constexpr double kR = constants::kIdealGasConstant;  // [J/(mol K)]
constexpr double kC2K = 273.15;
constexpr double kPatm = 101325.0;  // [Pa]
constexpr double kTraceCO2 = 1e-6;  // initial CO2 in the bed [-]

// ---- paper values (README.md, provenance table) ------------------------------

// Eq. 1 with the fitted constants of Sect. 3.2, converted from Pa to bar
// (the engine's partial-pressure basis): -r = k_w p_CH4 / (1 + K_H2O p_H2O),
//   k_w   = 2.44 exp(-80000 / RT) mol/(kg_cat s Pa)  ->  2.44e5 mol/(kg_cat s bar)
//   K_H2O = 8.07e-9 exp(67600 / RT) 1/Pa              ->  8.07e-4 1/bar, E = -67600 J/mol
constexpr double kRatePre = 2.44 * 1e5, kRateE = 80000.0;
constexpr double kWaterPre = 8.07e-9 * 1e5, kWaterE = -67600.0;
// Heat of reaction of CH4 + 2 O2 -> CO2 + 2 H2O(g) at 298.15 K (not printed
// in the paper; standard enthalpies of formation, NIST-JANAF): -802.3 kJ/mol.
constexpr double kHeatOfReaction = -802.3e3;

// Monolith (Sect. 2.1): BASF FP-CPO-5M, 390 cpsi, channel 1.02 mm, washcoat
// 81 um, solid density 2300 kg/m3, Cp 900 J/(kg K), k 0.8 W/(m K), internal
// porosity 12 %.
constexpr double kCellDensity = 390.0 / (0.0254 * 0.0254);  // [1/m2] = 6.045e5
const double kPitch = 1.0 / std::sqrt(kCellDensity);        // [m] = 1.286e-3
constexpr double kChannel = 1.02e-3;                        // open width a [m]
constexpr double kWashcoat = 8.1e-5;                        // [m]
const double kWall = kPitch - kChannel - 2.0 * kWashcoat;   // cordierite wall [m] = 1.042e-4
constexpr double kSolidDensity = 2300.0, kSolidCp = 900.0, kSolidK = 0.8, kSolidPorosity = 0.12;

// Bench RFR (Sect. 2.3): 0.05 m ID; inert 0.125 m, catalyst 0.15 m, inert
// 0.125 m; 0.15 m/s (n.t.p.: 0 C, 1 atm) feed at 20 C; pre-heated to 400 C.
constexpr double kDiameter = 0.05, kInertLength = 0.125, kCatalystLength = 0.15;
constexpr double kBedLength = 2.0 * kInertLength + kCatalystLength;  // 0.4 m
constexpr double kNtpVelocity = 0.15;                                // [m/s]
constexpr double kFeedT = 20.0 + kC2K, kPreheatT = 400.0 + kC2K;
// Thermocouple positions, measured from a bed end (Sect. 3.4 and Figs. 3-6).
const std::vector<double> kThermocouples = {0.050, 0.116, 0.200, 0.284, 0.350};

double FeedMolarFlow() {
  const double area = constants::kPI / 4.0 * kDiameter * kDiameter;
  return kPatm * kNtpVelocity * area / (kR * kC2K);  // [mol/s] = 0.01314
}

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.10g", v);
  return buf;
}

// Air (O2 0.21, N2 0.79, 1 ppm CO2) with y_ch4 methane and y_h2o water. The
// CO2 trace keeps the product off exactly zero where the feed meets the
// catalyst (docs/reactions.md, "Start-up of fast reactions"); it takes no
// part in the rate.
std::map<std::string, double> Feed(double y_ch4, double y_h2o) {
  const double air = 1.0 - y_ch4 - y_h2o - kTraceCO2;
  return {{CH4, y_ch4}, {H2O, y_h2o}, {O2, 0.21 * air}, {N2, 0.79 * air}, {CO2, kTraceCO2}};
}

// The inert isotherm over every component, as `skarstrom.to_script` writes
// it (AddAdsorbent's default inert isotherm holds the parameter entry of the
// first component only), so the decks round-trip through the script.
void SetInert(UserData& d, AdsorbentID ads) { build::SetIsotherm(d, ads, "inert", {N2, O2, CH4, CO2, H2O}); }

// ---- deck pieces --------------------------------------------------------------

void Set(Simulation& sim, const std::vector<std::pair<std::string, std::string>>& values) {
  for (const auto& [path, text] : values) {
    try {
      sim.SetParameterText(path, text);
    } catch (const std::exception& e) {
      ADD_FAILURE() << "parameter " << path << " = " << text << ": " << e.what();
    }
  }
}

// The catalyst: Eq. 1 as an irreversible LHHW rate, first order in CH4,
// zero order in O2, one denominator term K_H2O p_H2O.
AdsorbentID AddCatalyst(Simulation& sim, const std::string& name, const std::string& effectiveness) {
  UserData& d = sim.Data();
  const AdsorbentID cat = build::AddAdsorbent(d, name);
  SetInert(d, cat);
  const ReactionID rx =
      build::AddReaction(d, cat, "Combustion", {{CH4, -1.0}, {O2, -2.0}, {CO2, 1.0}, {H2O, 2.0}}, "lhhw");
  build::SetReactionBasis(d, cat, rx, "partial_pressure");
  build::AddAdsorptionTerm(d, cat, rx, 1);
  if (effectiveness == "thiele") build::SetEffectiveness(d, cat, rx, "thiele", CH4);
  sim.RefreshParameters();
  const std::string a = "adsorbent[" + name + "].", r = a + "reaction[Combustion].";
  Set(sim, {
               {a + "solid_density", Num(kSolidDensity)},
               {a + "heat_capacity", Num(kSolidCp)},
               {a + "thermal_conductivity", Num(kSolidK)},
               {a + "particle_void_fraction", Num(kSolidPorosity)},
               {r + "rate.reversible", "0"},
               {r + "rate.pre_exp_factor", Num(kRatePre)},
               {r + "rate.activation_energy", Num(kRateE)},
               {r + "rate.order[" + O2 + "]", "0"},
               {r + "rate.denominator[1].adsorption[1].pre_exp_factor", Num(kWaterPre)},
               {r + "rate.denominator[1].adsorption[1].energy", Num(kWaterE)},
               {r + "rate.denominator[1].adsorption[1].exponent[" + H2O + "]", "1"},
               {r + "heat_of_reaction", Num(kHeatOfReaction)},
               {r + "heat_mode", "kirchhoff"},
           });
  return cat;
}

void AddComponents(UserData& d) {
  for (const auto& c : {N2, O2, CH4, CO2, H2O}) build::AddComponent(d, c);
}

// ---- (a) isothermal light-off -------------------------------------------------
//
// Sect. 2.2: a 9 mm ID fixed bed of ground monolith (100-250 um) diluted with
// ground glass (355-710 um), at WHSV 0.98 (Fig. 2a) or 1.22 (Fig. 2b)
// m3(n.t.p.)/(kg_cat min). The paper prints neither the catalyst mass nor the
// dilution; in an isothermal plug-flow bed the conversion depends only on
// W/F0 (Eq. 2), so the deck takes a 50 mm bed of 10 % catalyst by mass in
// glass (assumptions, README) and sets the flow from the WHSV.
constexpr double kLightOffD = 9e-3, kLightOffL = 0.05, kLightOffEb = 0.4, kLightOffDp = 355e-6;
constexpr double kLightOffCatalystFraction = 0.10;  // mass fraction of catalyst in the bed
constexpr double kGlassDensity = 2500.0, kGlassCp = 840.0, kGlassK = 1.0;

struct LightOff {
  Simulation sim;
  double W = 0.0;   // catalyst mass [kg]
  double F0 = 0.0;  // feed [mol/s]
};

void BuildLightOff(LightOff& lo, double T, double y_ch4, double y_h2o, double whsv) {
  Simulation& sim = lo.sim;
  UserData& d = sim.Data();
  AddComponents(d);
  const AdsorbentID cat = AddCatalyst(sim, "Pd monolith (ground)", "constant");
  const AdsorbentID glass = build::AddAdsorbent(d, "Glass");
  SetInert(d, glass);
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "Catalyst bed");
  build::SetLayerComposition(d, layer, {{cat, kLightOffCatalystFraction}, {glass, 1.0 - kLightOffCatalystFraction}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "ruthven");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  const size_t in = build::AddStream(d, feed, "bottom", "Feed inlet", "molar_flow", "constant");
  const size_t out = build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  build::SetKPI(d, CH4, {in}, {out});
  build::SetReactionKPI(d, CH4, {CO2});
  sim.RefreshParameters();

  // Mixture particle density 1 / sum(w_k / rho_k) (porous_media.h).
  const double rho_mix =
      1.0 / (kLightOffCatalystFraction / kSolidDensity + (1.0 - kLightOffCatalystFraction) / kGlassDensity);
  const double area = constants::kPI / 4.0 * kLightOffD * kLightOffD;
  lo.W = kLightOffCatalystFraction * (1.0 - kLightOffEb) * rho_mix * area * kLightOffL;
  lo.F0 = whsv / 60.0 * lo.W * kPatm / (kR * kC2K);
  std::vector<std::pair<std::string, std::string>> v = {
      {"bed.diameter", Num(kLightOffD)},
      {"adsorbent[Glass].solid_density", Num(kGlassDensity)},
      {"adsorbent[Glass].heat_capacity", Num(kGlassCp)},
      {"adsorbent[Glass].thermal_conductivity", Num(kGlassK)},
      {"adsorbent[Glass].particle_void_fraction", "0"},
      {"layer[Catalyst bed].length", Num(kLightOffL)},
      {"layer[Catalyst bed].cells", "20"},
      {"layer[Catalyst bed].bed_void_fraction", Num(kLightOffEb)},
      {"layer[Catalyst bed].particle_diameter", Num(kLightOffDp)},
      {"initial.pressure", Num(kPatm)},
      {"initial.temperature", Num(T)},
      // Air with a trace of CO2 (1 ppm): a product that starts at exactly
      // zero holds the integrator at the reaction's time scale
      // (docs/reactions.md, "Start-up of fast reactions").
      {"initial.y[" + N2 + "]", Num(0.79 - kTraceCO2)},
      {"initial.y[" + O2 + "]", "0.21"},
      {"initial.y[" + CO2 + "]", Num(kTraceCO2)},
      {"step[Feed].time", "5"},
      {"step[Feed].bottom[Feed inlet].molar_flow", Num(lo.F0)},
      {"step[Feed].bottom[Feed inlet].temperature", Num(T)},
      {"step[Feed].top.pressure", Num(kPatm)},
  };
  for (const auto& [c, y] : Feed(y_ch4, y_h2o)) v.push_back({"step[Feed].bottom[Feed inlet].y[" + c + "]", Num(y)});
  Set(sim, v);
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
}

// Plug-flow conversion of Eq. 1 (Eq. 2 inverted) at temperature T with a
// constant water partial pressure (the feed's; the product water ignored).
double PlugFlowConversion(double T, double y_h2o, double W, double F0) {
  const double k = kRatePre * std::exp(-kRateE / (kR * T));    // [mol/(kg s bar)]
  const double K = kWaterPre * std::exp(-kWaterE / (kR * T));  // [1/bar]
  const double p = kPatm / 1e5;                                // [bar]
  return 1.0 - std::exp(-k * p / (1.0 + K * y_h2o * p) * W / F0);
}

RunResult RunSim(Simulation& sim, int cycles) {
  RunOptions options;
  options.cycles = cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  return sim.Run(options);
}

int LastCycle(const Simulation& sim) {
  const auto& log = sim.Log().GetSimulationLog();
  return log.empty() ? -1 : log.rbegin()->first;
}

// ---- (b)-(d) the bench reverse flow reactor ---------------------------------

struct RfrCase {
  std::string name;
  double t_sw;   // switching time = duration of each half-cycle [s]
  double y_ch4;  // feed methane mole fraction
  double y_h2o;  // feed water mole fraction
};

struct RfrOptions {
  int cells_per_25mm = 4;                  // cells per 25 mm (0.125 m -> 5 x)
  // WENOScaled: grid-converged within about 7 K of peak at 64 cells; Upwind
  // (the earlier decks) is 70 K low there (README, "Numerics").
  AdvectionScheme advection = AdvectionScheme::WENOScaled;
  std::string effectiveness = "constant";  // "constant" (eta = 1) or "thiele"
  double tortuosity = 3.0;                 // of the Thiele model
  int max_cycles = 60;
  bool css = true;
  bool ltne = true;
  // Attribution only: the gas-to-washcoat film resistance in series with
  // Eq. 1, as an `expression` rate (the engine evaluates a rate at the bulk
  // gas composition; README, model-form audit).
  bool film = false;
  double heat_of_reaction = kHeatOfReaction;
  double wall_htc = 30.0;          // bed-to-tube h_i [W/(m2 K)] through the glass wool; 0: no tube
  double wall_thickness = 2e-3;    // tube wall [m]
  double axial_conductivity = -1;  // >= 0: a constant heat-dispersion model [W/(m K)] instead of channel conduction
};

// Eq. 1 with a film resistance in series, per kg of monolith solid:
//   r = c_CH4 / (1 / k' + rho_b / (k_g a_v)),  k' = k_w R T / (1 + K_H2O p_H2O),
//   k_g = Sh D_m / D_h, Sh = 2.976 (square channel, fully developed, constant
//   wall temperature), D_m = 2.1e-5 (T / 298 K)^1.75 (101325 / P) m2/s
//   (CH4 in air; the T^1.75 of Fuller et al.).
std::string FilmRateExpression() {
  const double a = kChannel, p = kPitch;
  const double ofa = a * a / (p * p), av = 4.0 * a / (p * p);
  const double rho_b = (1.0 - ofa) * kSolidDensity;
  const double c_film = rho_b / (2.976 / a * av);  // rho_b / (k_g a_v) = c_film / D_m
  std::ostringstream e;
  e.precision(10);
  e << "(p_Methane / (8.314462618 * T)) / ((1 + 8.07e-9 * exp(67600 / (8.314462618 * T)) * p_Water) / "
    << "(2.44 * exp(-80000 / (8.314462618 * T)) * 8.314462618 * T) + " << c_film
    << " / (2.1e-5 * (T / 298) ^ 1.75 * (101325 / P)))";
  return e.str();
}

// Up to 8 h of operation and at least 60 cycles: the experiments ran to a
// pseudo-steady state or to extinction (Sect. 2.3).
int CyclesFor(double t_sw) { return std::max(60, static_cast<int>(std::ceil(8.0 * 3600.0 / (2.0 * t_sw)))); }

struct Rfr {
  Simulation sim;
  RfrCase c;
  RfrOptions o;
  int n_cells = 0;
};

void BuildRfr(Rfr& r, const RfrCase& c, const RfrOptions& o) {
  r.c = c;
  r.o = o;
  Simulation& sim = r.sim;
  UserData& d = sim.Data();
  AddComponents(d);
  const AdsorbentID cat = AddCatalyst(sim, "Pd monolith", o.effectiveness);
  if (o.film) {
    build::SetReactionKind(d, cat, 1, "expression");
    sim.RefreshParameters();
    Set(sim, {{"adsorbent[Pd monolith].reaction[Combustion].rate.expression", FilmRateExpression()}});
  }
  Set(sim, {{"adsorbent[Pd monolith].reaction[Combustion].heat_of_reaction", Num(o.heat_of_reaction)}});
  if (o.effectiveness == "thiele")
    Set(sim, {{"adsorbent[Pd monolith].reaction[Combustion].tortuosity", Num(o.tortuosity)}});
  const AdsorbentID inert = build::AddAdsorbent(d, "Inert monolith");
  SetInert(d, inert);
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, o.ltne ? "ltne" : "lte");
  if (o.ltne) build::SetParticleHeatTransfer(d, "film");

  const std::vector<std::pair<std::string, AdsorbentID>> layers = {
      {"Inert inlet", inert}, {"Catalyst", cat}, {"Inert outlet", inert}};
  for (const auto& [name, ads] : layers) {
    const size_t id = build::AddLayer(d, name);
    build::SetLayerComposition(d, id, {{ads, 1.0}});
    build::SetLayerKind(d, id, "monolith");
    build::SetChannelShape(d, id, "square");
    build::SetDispersion(d, id, "taylor_aris");
    build::SetHeatDispersion(d, id, o.axial_conductivity >= 0 ? "constant" : "channel");
    build::SetInternalHeatTransfer(d, id, "constant");
    build::SetExternalHeatTransfer(d, id, "constant");
  }

  // Forward: feed at the bottom (z = 0), outlet at the top; Reverse: the other way.
  const size_t fwd = build::AddStep(d, "Forward");
  build::SetFlowBoundary(d, fwd, "bottom", "inlet");
  const size_t fwd_in = build::AddStream(d, fwd, "bottom", "Feed", "molar_flow", "constant");
  const size_t fwd_out = build::SetPressureBoundary(d, fwd, "top", "outlet", "constant");
  const size_t rev = build::AddStep(d, "Reverse");
  build::SetFlowBoundary(d, rev, "top", "inlet");
  const size_t rev_in = build::AddStream(d, rev, "top", "Feed", "molar_flow", "constant");
  const size_t rev_out = build::SetPressureBoundary(d, rev, "bottom", "outlet", "constant");
  build::SetKPI(d, CH4, {fwd_in, rev_in}, {fwd_out, rev_out});
  build::SetReactionKPI(d, CH4, {CO2});
  sim.RefreshParameters();

  const int n_inert = 5 * o.cells_per_25mm, n_cat = 6 * o.cells_per_25mm;
  r.n_cells = 2 * n_inert + n_cat;
  std::vector<std::pair<std::string, std::string>> v = {
      {"bed.diameter", Num(kDiameter)},
      {"wall.thickness", Num(o.wall_thickness)},
      {"adsorbent[Inert monolith].solid_density", Num(kSolidDensity)},
      {"adsorbent[Inert monolith].heat_capacity", Num(kSolidCp)},
      {"adsorbent[Inert monolith].thermal_conductivity", Num(kSolidK)},
      {"adsorbent[Inert monolith].particle_void_fraction", Num(kSolidPorosity)},
      {"initial.pressure", Num(kPatm)},
      {"initial.temperature", Num(kPreheatT)},
      {"initial.wall_temperature", Num(kPreheatT)},
      // Air with a trace of CO2 (1 ppm): a product that starts at exactly
      // zero holds the integrator at the reaction's time scale
      // (docs/reactions.md, "Start-up of fast reactions").
      {"initial.y[" + N2 + "]", Num(0.79 - kTraceCO2)},
      {"initial.y[" + O2 + "]", "0.21"},
      {"initial.y[" + CO2 + "]", Num(kTraceCO2)},
      {"settings.max_cycles_to_keep", "1"},
  };
  for (const auto& [name, ads] : layers) {
    const bool is_cat = ads == cat;
    const std::string l = "layer[" + name + "].";
    v.push_back({l + "length", Num(is_cat ? kCatalystLength : kInertLength)});
    v.push_back({l + "cells", Num(is_cat ? n_cat : n_inert)});
    v.push_back({l + "cell_density", Num(kCellDensity)});
    // The inert monolith: the same channel, its wall without a washcoat
    // (assumption, README).
    v.push_back({l + "wall_thickness", Num(is_cat ? kWall : kWall + 2.0 * kWashcoat)});
    v.push_back({l + "washcoat_thickness", Num(is_cat ? kWashcoat : 0.0)});
    // The steel tube: coupled to the bed through the glass wool (h_i,
    // assumption), insulated outside (h_o = 0), as the oven compensates the
    // heat loss through the tube (Sect. 2.3). Its axial conduction and heat
    // capacity are the reason for it (README, attribution).
    v.push_back({l + "internal_htc", Num(o.wall_htc)});
    v.push_back({l + "external_htc", "0"});
    if (o.axial_conductivity >= 0) v.push_back({l + "heat_dispersion_coefficient", Num(o.axial_conductivity)});
    // Thiele: a sphere with the washcoat's volume-to-surface ratio R/3 = t_wc.
    v.push_back({l + "particle_diameter", Num(6.0 * kWashcoat)});
  }
  for (const auto& step : {"Forward", "Reverse"}) {
    const std::string s = std::string("step[") + step + "].";
    const std::string in = std::string(step) == "Forward" ? "bottom" : "top";
    const std::string out = std::string(step) == "Forward" ? "top" : "bottom";
    v.push_back({s + "time", Num(c.t_sw)});
    v.push_back({s + in + "[Feed].molar_flow", Num(FeedMolarFlow())});
    v.push_back({s + in + "[Feed].temperature", Num(kFeedT)});
    v.push_back({s + out + ".pressure", Num(kPatm)});
    for (const auto& [comp, y] : Feed(c.y_ch4, c.y_h2o)) v.push_back({s + in + "[Feed].y[" + comp + "]", Num(y)});
  }
  Set(sim, v);
  // reltol 1e-7: chosen when the cycle balance of the 1 ppm CO2 seed was
  // still divided by the seed alone (at 1e-6 it tripped MASS_BALANCE_STUCK).
  // Kept: the decks are validated at it (README, "Run health").
  Set(sim, {{"settings.reltol", "1e-7"}});
  // WENO and van Leer stall ("too much work") on the steep reaction front;
  // Upwind runs but its numerical dispersion is not grid-converged at 64
  // cells (README, "Numerics").
  d.settings.advection_scheme_ = o.advection;
  d.cycle.number_of_cycles_ = o.max_cycles;
  // The per-component balance with the state test, which also watches the
  // gas, solid and wall temperatures (docs/cyclic-steady-state.md).
  d.settings.css.method_ = o.css ? CSSMethod::MASS_BALANCE_COMPONENT : CSSMethod::NONE;
}

// Cell-centre positions of the logged bed cells (the log's ghost cells
// dropped) and the gas or solid temperature row at time t of step `step` of
// the last logged cycle, linearly interpolated in time.
struct Profile {
  std::vector<double> z, T;
};

Profile TemperatureProfile(const Simulation& sim, int n_cells, int step, double t, VariableType type) {
  Profile p;
  const int c = LastCycle(sim);
  auto e = sim.Log().GetVariable(c, step, type);
  // Under LTE the one temperature is the gas temperature.
  if (e.values.empty() && type == VariableType::SOLID_TEMPERATURE)
    e = sim.Log().GetVariable(c, step, VariableType::TEMPERATURE);
  if (e.values.empty()) return p;
  const int n_total = static_cast<int>(e.values.front().size());
  const int offset = n_total == n_cells + 2 ? 1 : 0;
  // The log's times are the run's clock: t is measured from the step start.
  t += e.times.front();
  size_t k = 0;
  while (k + 1 < e.times.size() && e.times[k + 1] < t) ++k;
  const size_t k1 = std::min(k + 1, e.times.size() - 1);
  const double w = k1 == k ? 0.0 : std::clamp((t - e.times[k]) / (e.times[k1] - e.times[k]), 0.0, 1.0);
  const double dz = kBedLength / n_cells;
  for (int i = 0; i < n_cells; ++i) {
    p.z.push_back((i + 0.5) * dz);
    p.T.push_back((1.0 - w) * e.values[k][offset + i] + w * e.values[k1][offset + i]);
  }
  return p;
}

double At(const Profile& p, double z) {
  validation::Series s;
  s.t = p.z;
  s.y = p.T;
  return validation::Interp(s, z);
}

// RMSE [K] of the model at the thermocouples against the data (x = z [m],
// y = T [C]).
double ProfileRmse(const Profile& p, const validation::Series& exp) {
  double ss = 0.0;
  for (size_t i = 0; i < exp.t.size(); ++i) {
    const double sim_c = At(p, exp.t[i]) - kC2K;
    ss += (sim_c - exp.y[i]) * (sim_c - exp.y[i]);
  }
  return exp.t.empty() ? std::nan("") : std::sqrt(ss / exp.t.size());
}

// The profile as a plot series: x = z [m], y = T [C].
validation::Series ProfileCelsius(const Profile& p) {
  validation::Series s;
  s.t = p.z;
  for (double T : p.T) s.y.push_back(T - kC2K);
  return s;
}

// Highest solid temperature of the last logged cycle [K].
double PeakSolidTemperature(const Simulation& sim) {
  double peak = 0.0;
  const int c = LastCycle(sim);
  for (int step = 0; step < 2; ++step) {
    const auto e = sim.Log().GetVariable(c, step, VariableType::SOLID_TEMPERATURE);
    for (const auto& row : e.values)
      for (double v : row) peak = std::max(peak, v);
  }
  return peak;
}

// Cycle-averaged CH4 conversion of the last cycle (the KPI record).
double CycleConversion(const Simulation& sim) {
  const auto& kpis = sim.KPIs();
  for (auto it = kpis.rbegin(); it != kpis.rend(); ++it)
    if (it->component == CH4) return it->conversion;
  return std::nan("");
}

// Saves the deck as a bundled example (examples/decks/<name>.json), as the
// UserDataTest fixture does: the run must be free of run-health warnings.
void SaveAsExample(Simulation& sim, const RunResult& res, const std::string& name) {
  for (const auto& w : res.health_warnings)
    ADD_FAILURE() << name << ": run-health warning " << w.code << " (value " << w.value << ", threshold " << w.threshold
                  << "): " << w.message;
  const std::filesystem::path dir = std::filesystem::current_path() / "../examples/decks";
  std::filesystem::create_directories(dir);
  test::SaveDeckAtomically(sim.Data(), dir / (name + ".json"));
}

// Validation tolerances = measured error rounded up (regression bounds,
// README "Validation"). Light-off: RMSE of the conversion [-] at the digitised
// points; profiles: thermocouple RMSE [K]; stability: misclassified count.
struct LightOffBound {
  double vs_exp, vs_eq1;
};
const std::map<std::string, LightOffBound> kLightOffTol = {
    {"Fig2a_dry", {0.16, 0.007}},       // measured 0.1499, 0.00574
    {"Fig2b_w3000", {0.023, 0.0011}},   // measured 0.0201, 0.00087
    {"Fig2b_w8000", {0.010, 0.0011}},   // measured 0.0088, 0.00085
    {"Fig2b_w23000", {0.036, 0.0003}},  // measured 0.0332, 0.00022
};
const std::map<std::string, double> kProfileTol = {
    {"Fig3a_tsw600_y5400", 37.0},   // measured 33.8 K
    {"Fig3b_tsw100_y3600", 118.0},  // measured 108.9 K
    {"Fig4a_tsw300_y3600", 35.0},   // measured 31.6 K
    {"Fig4b_tsw300_y4500", 70.0},   // measured 64.1 K
};
constexpr double kWetTol = 160.0;      // measured 148.4 K (14 points)
constexpr double kStabilityTol = 3.0;  // measured 3 of 14 misclassified

class Fernandez2015Test : public ::testing::Test {};

}  // namespace

// ---- (a) -------------------------------------------------------------------

TEST_F(Fernandez2015Test, LightOff) {
  // Fig. 2a: no water, WHSV 0.98, 1000-5000 ppm (the curves overlap: first
  // order); the digitised series (black squares) is run at 1000 ppm.
  // Fig. 2b: 1000 ppm CH4, WHSV 1.22, the water series that could be
  // digitised (README, data provenance). Eq. 1 was fitted to Fig. 2b.
  struct Series {
    std::string label, file;
    double y_h2o, whsv;
  };
  const std::vector<Series> series = {
      {"Fig2a_dry", "fig2a_lightoff_conversion.csv", 0.0, 0.98},
      {"Fig2b_w3000", "fig2b_lightoff_conversion_w=3000ppm.csv", 3000e-6, 1.22},
      {"Fig2b_w8000", "fig2b_lightoff_conversion_w=8000ppm.csv", 8000e-6, 1.22},
      {"Fig2b_w23000", "fig2b_lightoff_conversion_w=23000ppm.csv", 23000e-6, 1.22},
  };
  const double y_ch4 = 1000e-6;
  validation::CaseReport report(kPaper, "LightOff");
  validation::Panel& dry_panel = report.AddPanel("Fig. 2a: dry feed, WHSV 0.98", "Temperature [°C]", "CH₄ conversion [-]");
  validation::Panel wet_panel{"Fig. 2b: wet feed, WHSV 1.22", "Temperature [°C]", "CH₄ conversion [-]", {}, "Eq. 1 (plug flow)"};
  dry_panel.reference_name = wet_panel.reference_name;
  for (const auto& s : series) {
    const auto exp = validation::LoadSeriesCsv(std::string(kData) + s.file);
    ASSERT_FALSE(exp.t.empty()) << s.file;
    validation::Series sim_x, pf_x;
    for (size_t i = 0; i < exp.t.size(); ++i) {
      const double T = exp.t[i] + kC2K;
      LightOff lo;
      BuildLightOff(lo, T, y_ch4, s.y_h2o, s.whsv);
      const RunResult res = RunSim(lo.sim, 1);
      ASSERT_TRUE(res.Ok()) << res.message;
      for (const auto& w : res.health_warnings) ADD_FAILURE() << s.label << ": run-health warning " << w.code;
      const double X = CycleConversion(lo.sim);
      sim_x.t.push_back(exp.t[i]);
      sim_x.y.push_back(X);
      pf_x.t.push_back(exp.t[i]);
      pf_x.y.push_back(PlugFlowConversion(T, s.y_h2o, lo.W, lo.F0));
      std::printf("[fernandez_2015] %s T = %.1f C: X exp %.4f, engine %.4f, plug flow Eq. 1 %.4f\n", s.label.c_str(),
                  exp.t[i], exp.y[i], X, pf_x.y.back());
    }
    const auto& tol = kLightOffTol.at(s.label);
    report.CheckCurve(s.label + ": CH4 conversion vs experiment", sim_x, exp, tol.vs_exp, "-", "Fig. 2 (digitised)",
                      1.0);
    report.CheckCurve(s.label + ": CH4 conversion vs Eq. 1 plug flow", sim_x, pf_x, tol.vs_eq1, "-",
                      "Eq. 1, Sect. 3.2 constants", 1.0);
    const std::string label =
        s.y_h2o > 0.0 ? "H₂O " + std::to_string(static_cast<int>(std::lround(s.y_h2o * 1e6))) + " ppm" : "Dry";
    validation::Panel& panel = s.y_h2o > 0.0 ? wet_panel : dry_panel;
    panel.Simulated(label, sim_x).Measured(label, exp).ReferenceCurve(label, pf_x);
  }
  validation::Panel& wet = report.AddPanel(wet_panel.title, wet_panel.x_label, wet_panel.y_label);
  wet.series = wet_panel.series;
  wet.reference_name = wet_panel.reference_name;
  // Deck shipped dry at 450 C (the middle of the light-off curve), WHSV 0.98.
  {
    LightOff lo;
    BuildLightOff(lo, 450.0 + kC2K, y_ch4, 0.0, 0.98);
    lo.sim.Data().info.title = "Fernandez 2015 - methane light-off on a Pd monolith catalyst";
    lo.sim.Data().info.description =
        "Isothermal fixed bed of ground Pd/cordierite monolith diluted in glass: 1000 ppm CH4 in air at 450 C, "
        "WHSV 0.98 m3(n.t.p.)/(kg min), the LHHW rate of Fernandez et al., Fuel Process. Technol. 133 (2015) 202 "
        "(Eq. 1). A steady catalytic bed.";
    const RunResult res = RunSim(lo.sim, 1);
    ASSERT_TRUE(res.Ok()) << res.message;
    SaveAsExample(lo.sim, res, "Fernandez2015_LightOff");
  }
  report.Write();
}

// ---- (b) -------------------------------------------------------------------

TEST_F(Fernandez2015Test, RFR_Dry_Profiles) {
  const std::vector<std::pair<RfrCase, std::string>> cases = {
      {{"Fig3a_tsw600_y5400", 600.0, 5400e-6, 0.0}, "fig3a_profile_tsw=600s_y=5400ppm_dry.csv"},
      {{"Fig3b_tsw100_y3600", 100.0, 3600e-6, 0.0}, "fig3b_profile_tsw=100s_y=3600ppm_dry.csv"},
      {{"Fig4a_tsw300_y3600", 300.0, 3600e-6, 0.0}, "fig4a_profile_tsw=300s_y=3600ppm_dry.csv"},
      {{"Fig4b_tsw300_y4500", 300.0, 4500e-6, 0.0}, "fig4b_profile_tsw=300s_y=4500ppm_dry.csv"},
  };
  for (const auto& [c, file] : cases) {
    validation::CaseReport report(kPaper, "RFR_Dry_" + c.name);
    Rfr r;
    RfrOptions o;
    o.max_cycles = CyclesFor(c.t_sw);
    BuildRfr(r, c, o);
    const RunResult res = RunSim(r.sim, r.o.max_cycles);
    ASSERT_TRUE(res.Ok()) << c.name << ": " << res.message;
    for (const auto& w : res.health_warnings)
      ADD_FAILURE() << c.name << ": run-health warning " << w.code << " (value " << w.value << ", threshold "
                    << w.threshold << "): " << w.message;
    const auto exp = validation::LoadSeriesCsv(std::string(kData) + file);
    // Mid half-cycle, flow from z = 0 to z = L (the Forward step).
    const Profile gas = TemperatureProfile(r.sim, r.n_cells, 0, 0.5 * c.t_sw, VariableType::TEMPERATURE);
    const Profile solid = TemperatureProfile(r.sim, r.n_cells, 0, 0.5 * c.t_sw, VariableType::SOLID_TEMPERATURE);
    const double rmse = ProfileRmse(solid, exp);
    std::printf(
        "[fernandez_2015] %s: cycles %d, CSS %d, conversion %.4f, peak Ts %.1f C, RMSE solid %.1f K, gas %.1f K\n",
        c.name.c_str(), res.cycles_run, res.css_reached ? 1 : 0, CycleConversion(r.sim),
        PeakSolidTemperature(r.sim) - kC2K, rmse, ProfileRmse(gas, exp));
    for (size_t i = 0; i < exp.t.size(); ++i)
      std::printf("    z = %.3f: exp %.1f C, solid %.1f C, gas %.1f C\n", exp.t[i], exp.y[i],
                  At(solid, exp.t[i]) - kC2K, At(gas, exp.t[i]) - kC2K);
    report.CheckError("thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle)", rmse, "rmse",
                      kProfileTol.at(c.name), "K", "Figs. 3-4 (digitised)", "");
    report.AddPanel("Bed temperature at mid half-cycle", "Axial position [m]", "Temperature [°C]")
        .Simulated("Solid", ProfileCelsius(solid))
        .Measured("Solid", exp)
        .Simulated("Gas", ProfileCelsius(gas));
    report.Write();
    // Deck shipped: Fig. 4b, the middle of the dry operating range.
    if (c.name == "Fig4b_tsw300_y4500") {
      r.sim.Data().info.title = "Fernandez 2015 - reverse-flow monolith reactor, lean methane (dry)";
      r.sim.Data().info.description =
          "Bench reverse-flow reactor of Pd/cordierite monolith between two inert monoliths (Fernandez et al., "
          "Fuel Process. Technol. 133 (2015) 202, Sect. 2.3, Fig. 4b): 4500 ppm CH4 in air, switching time 300 s, "
          "the LHHW rate of Eq. 1, LTNE, square channels. Two steps, Forward and Reverse, to cyclic steady state.";
      SaveAsExample(r.sim, res, "Fernandez2015_RFR_Dry");
    }
  }
}

// ---- (c) -------------------------------------------------------------------

TEST_F(Fernandez2015Test, RFR_Wet_Fig6b) {
  validation::CaseReport report(kPaper, "RFR_Wet_Fig6b");
  const RfrCase c{"Fig6b_tsw300_y5400_w37000", 300.0, 5400e-6, 37000e-6};
  Rfr r;
  RfrOptions o;
  o.max_cycles = CyclesFor(c.t_sw);
  BuildRfr(r, c, o);
  // SUPERSATURATION is off for this case: the paper's feed, 37000 ppm H2O at
  // 20 C, is itself above saturation (p_sat 2.34 kPa against 3.75 kPa), and the
  // cold inlet end of the bed reaches a relative saturation of 1.05 (README,
  // "Run health"). Every other check stays on.
  Set(r.sim, {{"settings.warn_supersaturation", "false"}});
  const RunResult res = RunSim(r.sim, r.o.max_cycles);
  ASSERT_TRUE(res.Ok()) << res.message;
  for (const auto& w : res.health_warnings)
    ADD_FAILURE() << c.name << ": run-health warning " << w.code << " (value " << w.value << ", threshold "
                  << w.threshold << ")";
  std::printf("[fernandez_2015] %s: cycles %d, CSS %d, conversion %.4f, peak Ts %.1f C\n", c.name.c_str(),
              res.cycles_run, res.css_reached ? 1 : 0, CycleConversion(r.sim), PeakSolidTemperature(r.sim) - kC2K);
  // Fig. 6b: gas flow from left to right; beginning, middle and end of the
  // half-cycle (the Forward step at t = 0, t_sw / 2, t_sw).
  const std::vector<std::pair<std::string, double>> stages = {{"begin", 0.0}, {"middle", 0.5}, {"end", 1.0}};
  double ss = 0.0;
  size_t n = 0;
  validation::Panel& panel = report.AddPanel("Solid temperature in the half-cycle", "Axial position [m]", "Temperature [°C]");
  for (const auto& [stage, f] : stages) {
    const auto exp =
        validation::LoadSeriesCsv(std::string(kData) + "fig6b_profile_" + stage + "_tsw=300s_y=5400ppm_w=37000ppm.csv");
    const Profile solid = TemperatureProfile(r.sim, r.n_cells, 0, f * c.t_sw, VariableType::SOLID_TEMPERATURE);
    const std::string label = std::string(1, static_cast<char>(std::toupper(stage[0]))) + stage.substr(1);
    panel.Simulated(label, ProfileCelsius(solid)).Measured(label, exp);
    for (size_t i = 0; i < exp.t.size(); ++i) {
      const double d = At(solid, exp.t[i]) - kC2K - exp.y[i];
      ss += d * d;
      ++n;
      std::printf("    %s z = %.3f: exp %.1f C, solid %.1f C\n", stage.c_str(), exp.t[i], exp.y[i],
                  At(solid, exp.t[i]) - kC2K);
    }
  }
  const double rmse = std::sqrt(ss / n);
  std::printf("[fernandez_2015] %s: RMSE %.1f K over %zu points\n", c.name.c_str(), rmse, n);
  report.CheckError("thermocouple RMSE vs experiment (Fig. 6b, three stages)", rmse, "rmse", kWetTol, "K",
                    "Fig. 6b (digitised)", "");
  report.Write();
}

// ---- (d) -------------------------------------------------------------------

// The map is split into one test per point (a run is up to ~1 h with
// weno_scaled on 64 cells, the whole map ~35 min), so that ctest runs the
// points in parallel and none comes near the per-test limit. Each point writes
// its result to <validation dir>/fernandez_2015__map_<t_sw>s_<ppm>ppm.point;
// the aggregate test reads the fourteen files and keeps the classification
// check and the validation report of the earlier single test. CMake registers
// the points as a fixture the aggregate requires (core/test/CMakeLists.txt).

struct MapPoint {
  double t_sw, ppm;
};
const std::vector<MapPoint> kMapPoints = {{50, 1800},  {100, 1800}, {100, 2700}, {100, 3600}, {100, 4500},
                                          {200, 3600}, {200, 4500}, {300, 2700}, {300, 3800}, {300, 4500},
                                          {300, 5400}, {600, 3600}, {600, 4500}, {600, 5400}};

std::filesystem::path MapPointFile(const MapPoint& p) {
  char name[96];
  std::snprintf(name, sizeof name, "fernandez_2015__map_%.0fs_%.0fppm.point", p.t_sw, p.ppm);
  return validation::OutputDirectory() / name;
}

// The experiment's classification of a map point (data file, 1 = stable).
bool ExperimentStable(const MapPoint& p, bool* found) {
  std::ifstream in(validation::ResolveRepoPath(std::string(kData) + "fig7a_stability_dry.csv"));
  std::string line;
  std::getline(in, line);  // header
  while (std::getline(in, line)) {
    const auto f = validation::SplitCsvLine(line);
    if (f.size() < 3) continue;
    if (std::stod(f[0]) == p.t_sw && std::stod(f[1]) == p.ppm) {
      *found = true;
      return std::stoi(f[2]) == 1;
    }
  }
  *found = false;
  return false;
}

class Fernandez2015StabilityDryPoint : public ::testing::TestWithParam<MapPoint> {};

TEST_P(Fernandez2015StabilityDryPoint, Run) {
  const MapPoint p = GetParam();
  bool found = false;
  const bool stable_exp = ExperimentStable(p, &found);
  ASSERT_TRUE(found) << "map point missing from fig7a_stability_dry.csv";
  Rfr r;
  RfrOptions o;
  o.max_cycles = CyclesFor(p.t_sw);
  BuildRfr(r, {"map", p.t_sw, p.ppm * 1e-6, 0.0}, o);
  const RunResult res = RunSim(r.sim, r.o.max_cycles);
  ASSERT_TRUE(res.Ok()) << res.message;
  const double X = CycleConversion(r.sim);
  const double peak = PeakSolidTemperature(r.sim) - kC2K;
  const bool stable_sim = X > 0.5;
  std::printf(
      "[fernandez_2015] map t_sw %.0f s, %.0f ppm: exp %s, model %s (X %.3f, peak Ts %.1f C, cycles %d, CSS %d)\n",
      p.t_sw, p.ppm, stable_exp ? "stable" : "extinction", stable_sim ? "stable" : "extinction", X, peak,
      res.cycles_run, res.css_reached ? 1 : 0);
  std::filesystem::create_directories(validation::OutputDirectory());
  std::ofstream out(MapPointFile(p));
  out << (stable_sim ? 1 : 0) << "\n";
  ASSERT_TRUE(out.good()) << "cannot write " << MapPointFile(p);
}

INSTANTIATE_TEST_SUITE_P(Map, Fernandez2015StabilityDryPoint, ::testing::ValuesIn(kMapPoints),
                         [](const ::testing::TestParamInfo<MapPoint>& i) {
                           return "t" + std::to_string(static_cast<int>(i.param.t_sw)) + "_ppm" +
                                  std::to_string(static_cast<int>(i.param.ppm));
                         });

// The classification of the whole map and the validation report. Cheap: it
// reads the files of the fourteen point tests (ctest fixture
// Fernandez2015StabilityDry runs them first).
TEST(Fernandez2015StabilityDry, Classification) {
  validation::CaseReport report(kPaper, "RFR_Stability_Dry");
  int correct = 0, total = 0;
  std::map<double, double> lowest_stable;  // t_sw -> the model's lowest stable feed [ppm]
  for (const MapPoint& p : kMapPoints) {
    bool found = false;
    const bool stable_exp = ExperimentStable(p, &found);
    ASSERT_TRUE(found) << "map point missing from fig7a_stability_dry.csv";
    std::ifstream in(MapPointFile(p));
    int s = -1;
    in >> s;
    ASSERT_TRUE(s == 0 || s == 1) << "no result for t_sw " << p.t_sw << " s, " << p.ppm
                                  << " ppm (" << MapPointFile(p) << "): run the point tests first "
                                     "(ctest -R Fernandez2015StabilityDry)";
    const bool stable_sim = s == 1;
    ++total;
    if (stable_sim == stable_exp) ++correct;
    if (stable_sim && (!lowest_stable.count(p.t_sw) || p.ppm < lowest_stable[p.t_sw])) lowest_stable[p.t_sw] = p.ppm;
  }
  // Sect. 3.3 states the lowest stable feed at 600 s and at 100 s; the model's
  // is the lowest map point it keeps ignited (recorded, not asserted).
  for (const double t_sw : {600.0, 100.0}) {
    const std::string q = "lowest_stable_feed_tsw" + std::to_string(static_cast<int>(t_sw));
    report.Info("lowest stable CH4 feed vs experiment (Sect. 3.3) at t_sw = " + std::to_string(static_cast<int>(t_sw)) +
                    " s (map points)",
                lowest_stable.count(t_sw) ? lowest_stable[t_sw] : std::nan(""),
                validation::Reference(kPaper, "RFR_Stability_Dry", q), "abs_error",
                "lowest of the Fig. 7a feed levels the model keeps ignited");
  }
  report.CheckError(
      "ignition/extinction vs experiment: experiments misclassified (Fig. 7a, of " + std::to_string(total) + ")",
      total - correct, "count", kStabilityTol, "-", "Fig. 7a (digitised)", "");
  report.Write();
}

}  // namespace adsim
