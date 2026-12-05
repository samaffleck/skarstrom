/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Dolat, Wright, Bahrami Gharamaleki, Merkouri, Duyar, Short (2025), kinetic
// modelling of the CO2 capture and utilisation on NiRu-Ca/Al dual function
// material via parameter estimation. Comput. Chem. Eng.,
// doi:10.1016/j.compchemeng.2025.109537. See README.md in this folder for the
// provenance of every value, the model-form audit, the decisions on the
// paper's text-versus-code differences and the attribution runs.
//
// The paper's model is a set of coverage balances on the DFM solid: every
// isotherm is inert and the loadings change through reactions with adsorbed
// species only (docs/reactions.md, "Adsorbed species"). The rate laws change
// from step to step, which the per-step reaction scope gives:
//
//   Adsorption      CO2 uptake (Eq. 7), CO2/H2O exchange (Eq. 7), H2O uptake (Eq. 8)
//   Purge           Temkin desorption (Eq. 10, the script's form), exchange, H2O uptake
//   Hydrogenation   H2-assisted decomposition (Eq. 12), H2O adsorption/desorption
//                   (Eq. 13), gas-phase Sabatier, Lunde-Kester form (Eq. 11)
//
// The paper fits each stage on its own, from the start states of its scripts.
// The cases do the same, and one more case runs the chained cycle:
//
//   Adsorption_380C        the 380 C CO2 breakthrough from the script's start
//                          state (theta_H2O = 0.5) against the authors' data.
//   Hydrogenation_<T>C     purge then hydrogenation at 220, 300 and 380 C from
//                          the script's purge start (theta_CO2 = 1, 12.2 % CO2
//                          in the gas): the start-of-hydrogenation coverage
//                          against Table 3 (code-to-code) and the CH4, H2O and
//                          CO2 outlet against the authors' data.
//   ChainedCycle           adsorption, purge and hydrogenation chained, from a
//                          clean bed to the periodic state, at 220, 300 and
//                          380 C (recorded, not asserted). The 380 C deck is
//                          the bundled example Dolat2025_DFM_Cycle.
//
// The simulated outlet passes through the paper's second-order analyser
// filter (Eq. 16, as the scripts implement it) before every comparison with
// the raw analyser data. The decks are built from kind names (deck_builder.h)
// and the registry.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "../../fixtures/atomic_write.h"
#include "../../fixtures/validation_metrics.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/simulation.h"
#include "adsim/solver/cycle_state.h"

namespace adsim {
namespace {

const std::string N2 = "Nitrogen", CO2 = "CarbonDioxide", H2 = "Hydrogen", CH4 = "Methane", H2O = "Water";
constexpr const char* kPaper = "dolat_2025";
constexpr const char* kData = "data/dolat_2025/";
const std::string kSolid = "NiRu-Ca/Al DFM";

constexpr double kC2K = 273.15;
constexpr double kPatm = 101325.0;  // [Pa]
constexpr double kRgas = 8.314462618;  // [J/(mol K)]

// ---- paper values (README.md, provenance table) ------------------------------

// Table 1: 2.0 g DFM over 1.0 cm of a 22.16 mm ID tube, voidage 0.35.
constexpr double kMass = 2.0e-3, kLength = 0.01, kDiameter = 0.02216, kVoidage = 0.35;
const double kArea = constants::kPI / 4.0 * kDiameter * kDiameter;  // [m2]
// Particle density with no particle porosity (the paper's gas is in the bed
// voids only, Eq. 3): rho_s = W / (A L (1 - eps)) = 797.8 kg/m3, so that
// rho_b = (1 - eps) rho_s = W / (A L) = 518.6 kg/m3.
const double kSolidDensity = kMass / (kArea * kLength * (1.0 - kVoidage));
// Table 1: D = 0.16 cm2/s, the dispersive flux D dC/dz per bed area (Eq. 3,
// scripts). The engine's flux is eps D_ax C dy/dz: D_ax = D / eps.
constexpr double kDax = 0.16e-4 / kVoidage;  // [m2/s]
// Table 1: 202 mL/min at 293 K and 1 atm; the superficial velocity at 293 K.
const double kU293 = 202e-6 / 60.0 / kArea;  // [m/s] = 8.729e-3
constexpr double kParticle = 1e-3;          // Sect. 2.1, 1 mm spheres

// Table 1 and the scripts: the step times [s] and feeds.
constexpr double kTimeAdsorption = 1200.0, kTimePurge = 900.0, kTimeHydrogenation = 1800.0;
constexpr double kFeedCO2 = 0.122, kFeedH2 = 0.10;

// Kinetics (Table 2 and the scripts), converted to SI: a constant in
// cm3/(g s) times 1e-3 is in m3/(kg s), and mmol/(g s) = mol/(kg s);
// E in J/mmol = kJ/mol.
struct Kinetics {
  double k1 = 60e-3;                 // [m3/(kg s)]
  double k2 = 12e-3, k3 = 20e-3;     // scripts (Table 2: 20e-3, 1e-3); README decision 1
  double k4 = 0.012, E4 = 34e3, alpha = 0.5;
  bool temkin_script_form = true;    // README decision 2
  double k5 = 43.96e3, E5 = 65e3, n = 0.14;  // README decision 3 (Sect. 4.3: 58.5e3)
  double k6 = 38e-3, E6 = 14e3;
  double k7 = 144e-3, E7 = 10e3, k8 = 0.003;
};

// Table 3: the measured CO2 capacity Omega [mmol/g = mol/kg] at 220, 300 and
// 380 C, and the coverage at the start of hydrogenation (the paper's purge
// model). Omega(T) in the deck is the quadratic through the three points.
const std::vector<double> kTableT = {493.15, 573.15, 653.15};
const std::vector<double> kTableOmega = {0.665, 0.550, 0.448};

// Analyser filter (Eq. 16), as the scripts: rising tau 182.9 s, zeta 0.76;
// falling tau 222.4 s, zeta 0.78 (Fig. 4b: 229.4 s, 0.80; README decision 4).
struct Filter {
  double tau_rise = 182.9, zeta_rise = 0.76, tau_fall = 222.4, zeta_fall = 0.78;
  bool on = true;
};

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.10g", v);
  return buf;
}

// The quadratic through Table 3, as a deck formula of T_bed.
std::string OmegaFormula() {
  const auto& t = kTableT;
  const auto& w = kTableOmega;
  std::string f;
  for (int i = 0; i < 3; ++i) {
    const int a = (i + 1) % 3, b = (i + 2) % 3;
    const double den = (t[i] - t[a]) * (t[i] - t[b]);
    if (i) f += " + ";
    f += Num(w[i] / den) + " * (T_bed - " + Num(t[a]) + ") * (T_bed - " + Num(t[b]) + ")";
  }
  return f;
}

double Omega(double T) {
  double v = 0.0;
  for (int i = 0; i < 3; ++i) {
    const int a = (i + 1) % 3, b = (i + 2) % 3;
    v += kTableOmega[i] * (T - kTableT[a]) * (T - kTableT[b]) / ((kTableT[i] - kTableT[a]) * (kTableT[i] - kTableT[b]));
  }
  return v;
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

// ---- the deck ------------------------------------------------------------------

enum Stage { kAdsorption = 0, kPurge = 1, kHydrogenation = 2 };
const char* kStageName[] = {"Adsorption", "Purge", "Hydrogenation"};

struct DeckOptions {
  double T = 653.15;                        // [K]
  std::vector<Stage> stages = {kAdsorption, kPurge, kHydrogenation};
  Kinetics kin;
  int cells = 20;
  double dax = kDax;
  double step_time_scale = 1.0;             // the probe run for the start state
  double hydrogenation_time = kTimeHydrogenation;
  std::string advection = "";               // "" keeps the engine default; "upwind"
  std::map<std::string, double> y_initial = {{N2, 1.0}};
};

struct Deck {
  Simulation sim;
  DeckOptions o;
  AdsorbentID solid = 0;
  std::map<Stage, size_t> step_id;    // stage -> step ID
  std::map<Stage, int> step_index;    // stage -> position in the cycle
  std::vector<std::string> reactions; // the reactions in this deck
  std::map<std::string, ReactionID> rxid;
};

struct Rxn {
  std::string name;
  std::map<std::string, double> nu;
  std::string expression;
  std::vector<Stage> stages;
};

std::vector<Rxn> Reactions(const Kinetics& k) {
  const std::string CO2s = CO2 + "*", H2Os = H2O + "*";
  // Eq. 11 with the scripts' Lunde-Kester equilibrium constant [atm^-2] and
  // their regularisation of |Delta|^n for |Delta| <= 1e-6 atm^5. Partial
  // pressures in atm.
  const std::string pc = "(p_CarbonDioxide / 101325)", ph = "(p_Hydrogen / 101325)", pm = "(p_Methane / 101325)",
                    pw = "(p_Water / 101325)";
  const std::string keq = "exp(0.5032 * (56000 / T^2 + 34633 / T - 16.4 * ln(T) + 0.00557 * T) + 33.165)";
  const std::string delta = "(" + pc + " * " + ph + "^4 - " + pm + " * " + pw + "^2 / " + keq + ")";
  const std::string sabatier = "k5 * exp(-E5 / (R * T)) * (abs(" + delta +
                               ") <= 1e-6 ? (268851.797358742 - 124307820284.15 * abs(" + delta + ")) * " +
                               delta + " : sign(" + delta + ") * abs(" + delta + ")^n_LK)";
  const std::string temkin = k.temkin_script_form
                                 ? "k4 * exp(-E4 / (R * T) * (1 - alpha * theta_CarbonDioxide)) * theta_CarbonDioxide"
                                 : "k4 * exp(-E4 / (R * T)) * exp(1 - alpha * theta_CarbonDioxide) * theta_CarbonDioxide";
  return {
      {"CO2 uptake", {{CO2, -1}, {CO2s, 1}}, "k1 * c_CarbonDioxide * theta_free", {kAdsorption}},
      {"CO2-H2O exchange",
       {{CO2, -1}, {H2Os, -1}, {CO2s, 1}, {H2O, 1}},
       "k2 * c_CarbonDioxide * theta_Water",
       {kAdsorption, kPurge}},
      {"H2O uptake", {{H2O, -1}, {H2Os, 1}}, "k3 * c_Water * theta_free", {kAdsorption, kPurge}},
      {"Carbonate desorption", {{CO2s, -1}, {CO2, 1}}, temkin, {kPurge}},
      {"H2-assisted decomposition",
       {{CO2s, -1}, {CO2, 1}},
       "k6 * exp(-E6 / (R * T)) * theta_CarbonDioxide * c_Hydrogen",
       {kHydrogenation}},
      {"H2O adsorption",
       {{H2O, -1}, {H2Os, 1}},
       "k7 * exp(-E7 / (R * T)) * c_Water * theta_free - k8 * theta_Water",
       {kHydrogenation}},
      {"Sabatier", {{CO2, -1}, {H2, -4}, {CH4, 1}, {H2O, 2}}, sabatier, {kHydrogenation}},
  };
}

void AddVariables(UserData& d, const DeckOptions& o) {
  const Kinetics& k = o.kin;
  using build::AddVariable;
  AddVariable(d, "T_bed", "temperature", Num(o.T), "Bed and feed temperature, isothermal (Table 1)");
  AddVariable(d, "u_293", "velocity", Num(kU293), "Superficial velocity of 202 mL/min at 293 K, 1 atm (Table 1)");
  AddVariable(d, "omega", "adsorbed_concentration", OmegaFormula(),
              "CO2 capacity Omega(T): the quadratic through Table 3 (0.665, 0.550, 0.448 mmol/g at 220, 300, 380 C)");
  AddVariable(d, "k1", "custom", Num(k.k1), "CO2 uptake, Eq. 7 [m3/(kg s)] (Table 2: 60 cm3/(g s))");
  AddVariable(d, "k2", "custom", Num(k.k2), "CO2-H2O exchange, Eq. 7 [m3/(kg s)] (script: 12 cm3/(g s))");
  AddVariable(d, "k3", "custom", Num(k.k3), "H2O uptake, Eq. 8 [m3/(kg s)] (script: 20 cm3/(g s))");
  AddVariable(d, "k4", "custom", Num(k.k4), "Carbonate desorption, Eq. 10 [mol/(kg s)] (Table 2)");
  AddVariable(d, "E4", "specific_molar_energy", Num(k.E4), "Carbonate desorption energy, Eq. 10 (Table 2)");
  AddVariable(d, "alpha", "dimensionless", Num(k.alpha), "Temkin coverage factor, Eq. 10 (Table 2)");
  AddVariable(d, "k5", "custom", Num(k.k5), "Sabatier, Eq. 11 [mol/(kg s atm^(5 n))] (Table 2)");
  AddVariable(d, "E5", "specific_molar_energy", Num(k.E5), "Sabatier activation energy, Eq. 11 (Table 2)");
  AddVariable(d, "n_LK", "dimensionless", Num(k.n), "Lunde-Kester exponent, Eq. 11 (Table 2)");
  AddVariable(d, "k6", "custom", Num(k.k6), "H2-assisted decomposition, Eq. 12 [m3/(kg s)] (Table 2)");
  AddVariable(d, "E6", "specific_molar_energy", Num(k.E6), "H2-assisted decomposition energy, Eq. 12 (Table 2)");
  AddVariable(d, "k7", "custom", Num(k.k7), "H2O adsorption, Eq. 13 [m3/(kg s)] (Table 2)");
  AddVariable(d, "E7", "specific_molar_energy", Num(k.E7), "H2O adsorption energy, Eq. 13 (Table 2)");
  AddVariable(d, "k8", "custom", Num(k.k8), "H2O desorption, Eq. 13 [mol/(kg s)] (Table 2)");
}

void BuildDeck(Deck& deck, const DeckOptions& o) {
  deck.o = o;
  Simulation& sim = deck.sim;
  UserData& d = sim.Data();
  for (const auto& c : {N2, CO2, H2, CH4, H2O}) build::AddComponent(d, c);
  AddVariables(d, o);
  deck.solid = build::AddAdsorbent(d, kSolid);
  build::SetIsotherm(d, deck.solid, "inert", {N2, CO2, H2, CH4, H2O});
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "DFM bed");
  build::SetLayerComposition(d, layer, {{deck.solid, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");

  std::vector<size_t> inlets, outlets;
  for (size_t i = 0; i < o.stages.size(); ++i) {
    const Stage s = o.stages[i];
    const size_t id = build::AddStep(d, kStageName[s]);
    build::SetFlowBoundary(d, id, "bottom", "inlet");
    inlets.push_back(build::AddStream(d, id, "bottom", "Feed", "velocity", "constant"));
    outlets.push_back(build::SetPressureBoundary(d, id, "top", "outlet", "constant"));
    deck.step_id[s] = id;
    deck.step_index[s] = static_cast<int>(i);
  }
  for (const auto& r : Reactions(o.kin)) {
    std::vector<size_t> ids;
    for (Stage s : r.stages)
      if (deck.step_id.count(s)) ids.push_back(deck.step_id[s]);
    if (ids.empty()) continue;  // not in this deck's steps
    const ReactionID rx = build::AddReaction(d, deck.solid, r.name, r.nu, "expression");
    deck.reactions.push_back(r.name);
    deck.rxid[r.name] = rx;
    std::string err;
    if (ids.size() < o.stages.size()) {
      if (!SetReactionStepScope(d, deck.solid, rx, StepScope::Listed, err)) ADD_FAILURE() << err;
      for (const auto& [s, id] : deck.step_id)
        if (std::find(ids.begin(), ids.end(), id) == ids.end())
          if (!SetReactionStepActive(d, deck.solid, rx, id, false, err)) ADD_FAILURE() << err;
    }
  }
  // Reaction KPIs: the CO2 fed in adsorption against what leaves the bed.
  if (deck.step_id.count(kAdsorption)) {
    build::SetKPI(d, CO2, {inlets[deck.step_index[kAdsorption]]}, outlets);
    if (deck.step_id.count(kHydrogenation)) build::SetReactionKPI(d, CO2, {CH4});
  }
  sim.RefreshParameters();

  const std::string a = "adsorbent[" + kSolid + "].";
  std::vector<std::pair<std::string, std::string>> v = {
      {"bed.diameter", Num(kDiameter)},
      {a + "solid_density", Num(kSolidDensity)},
      // Unused (isothermal, no pressure-drop effect): not stated in the paper.
      {a + "heat_capacity", "900"},
      {a + "thermal_conductivity", "0.5"},
      {a + "particle_void_fraction", "0"},
      {a + "reference_capacity[" + CO2 + "]", "omega"},
      // The scripts use Omega for the H2O sites as well.
      {a + "reference_capacity[" + H2O + "]", "omega"},
      {"layer[DFM bed].length", Num(kLength)},
      {"layer[DFM bed].cells", Num(o.cells)},
      {"layer[DFM bed].bed_void_fraction", Num(kVoidage)},
      {"layer[DFM bed].particle_diameter", Num(kParticle)},
      {"layer[DFM bed].dispersion_coefficient", Num(o.dax)},
      {"initial.pressure", Num(kPatm)},
      {"initial.temperature", "T_bed"},
      {"settings.max_cycles_to_keep", "1"},
  };
  for (const auto& c : {N2, CO2, H2, CH4, H2O}) {
    auto it = o.y_initial.find(c);
    v.push_back({"initial.y[" + c + "]", Num(it == o.y_initial.end() ? 0.0 : it->second)});
  }
  for (const auto& r : Reactions(o.kin)) {
    if (std::find(deck.reactions.begin(), deck.reactions.end(), r.name) == deck.reactions.end()) continue;
    v.push_back({a + "reaction[" + r.name + "].rate.expression", r.expression});
    v.push_back({a + "reaction[" + r.name + "].heat_of_reaction", "0"});
    v.push_back({a + "reaction[" + r.name + "].heat_mode", "constant"});
  }
  for (const Stage s : o.stages) {
    const std::string p = std::string("step[") + kStageName[s] + "].";
    const double t = s == kAdsorption ? kTimeAdsorption : s == kPurge ? kTimePurge : o.hydrogenation_time;
    v.push_back({p + "time", Num(t * o.step_time_scale)});
    v.push_back({p + "bottom[Feed].velocity", "u_293 * T_bed / 293"});
    v.push_back({p + "bottom[Feed].temperature", "T_bed"});
    v.push_back({p + "top.pressure", Num(kPatm)});
    const double y_co2 = s == kAdsorption ? kFeedCO2 : 0.0, y_h2 = s == kHydrogenation ? kFeedH2 : 0.0;
    v.push_back({p + "bottom[Feed].y[" + N2 + "]", Num(1.0 - y_co2 - y_h2)});
    v.push_back({p + "bottom[Feed].y[" + CO2 + "]", Num(y_co2)});
    v.push_back({p + "bottom[Feed].y[" + H2 + "]", Num(y_h2)});
    v.push_back({p + "bottom[Feed].y[" + CH4 + "]", "0"});
    v.push_back({p + "bottom[Feed].y[" + H2O + "]", "0"});
  }
  Set(sim, v);
  // Heats of reaction are left at 0 and unused: the paper is isothermal and
  // prints none.
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
  if (o.advection == "upwind") d.settings.advection_scheme_ = AdvectionScheme::Upwind;
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
}

RunResult RunSim(Simulation& sim, int cycles, const CycleState* start = nullptr) {
  RunOptions options;
  options.cycles = cycles;
  options.initial_state = start;
  options.on_message = [](LogLevel, const std::string&) {};
  return sim.Run(options);
}

// The scripts start each stage from a set coverage, which the deck's initial
// conditions cannot give (a loading starts in equilibrium with the initial
// gas: zero for a reaction-only loading). A short probe run of the same deck
// gives a state with the deck's layout; its loadings are then set to
// theta * Omega and its gas to the initial gas.
CycleState StartState(const DeckOptions& o, const std::map<std::string, double>& theta) {
  DeckOptions probe = o;
  probe.step_time_scale = 1e-3;
  Deck p;
  BuildDeck(p, probe);
  const RunResult res = RunSim(p.sim, 1);
  EXPECT_TRUE(res.Ok()) << "probe run: " << res.message;
  CycleState s = p.sim.FinalState();
  for (const auto& [comp, th] : theta) {
    const CycleStateField* f = s.FindField("Adsorbed Concentration", comp, p.solid);
    if (!f) {
      ADD_FAILURE() << "no adsorbed-concentration field for " << comp << "; fields:";
      for (const auto& g : s.fields) ADD_FAILURE() << "  " << g.name << " [" << g.component << "]";
      continue;
    }
    for (size_t i : f->index) s.y[i] = th * Omega(o.T);
  }
  for (const auto& comp : {N2, CO2, H2, CH4, H2O}) {
    const CycleStateField* f = s.FindField("Mole Fraction", comp);
    if (!f) continue;
    auto it = o.y_initial.find(comp);
    for (size_t i : f->index) s.y[i] = it == o.y_initial.end() ? 0.0 : it->second;
  }
  for (double& v : s.yp) v = 0.0;
  s.cycles = 0;
  return s;
}

// ---- results --------------------------------------------------------------------

// Outlet mole fraction of `comp` in one step of the last logged cycle, time
// from the start of the step.
validation::Series Outlet(const Simulation& sim, int step, const std::string& comp) {
  const auto& logs = sim.Log().GetSimulationLog();
  const int cycle = logs.empty() ? 0 : logs.rbegin()->first;
  const auto e = sim.Log().GetComponentFaceVariable(cycle, step, ComponentVariableType::MOLE_FRACTION, comp);
  validation::Series s;
  for (size_t i = 0; i < e.times.size() && i < e.values.size(); ++i) {
    if (e.values[i].empty()) continue;
    s.t.push_back(e.times[i] - e.times.front());
    s.y.push_back(e.values[i].back());
  }
  return validation::MakeStrictlyIncreasing(s);
}

// Bed-mean coverage of `comp` at the start (front) or end of one step.
double MeanCoverage(const Simulation& sim, int step, const std::string& comp, bool at_end, double T) {
  const auto& logs = sim.Log().GetSimulationLog();
  const int cycle = logs.empty() ? 0 : logs.rbegin()->first;
  const auto e = sim.Log().GetComponentVariable(cycle, step, ComponentVariableType::ADSORBED_CONCENTRATION, comp);
  if (e.values.empty()) return std::nan("");
  const auto& row = at_end ? e.values.back() : e.values.front();
  const int n = static_cast<int>(row.size());
  // The log has one ghost cell at each end.
  const int lo = n > 2 ? 1 : 0, hi = n > 2 ? n - 1 : n;
  double sum = 0.0;
  for (int i = lo; i < hi; ++i) sum += row[i];
  return sum / (hi - lo) / Omega(T);
}

// The analyser response (Eq. 16) exactly as the scripts implement it:
// explicit Euler on a uniform grid of step dt from the model's value at t = 0,
// the rising constants while the filtered signal does not fall (the first
// step compares with the last, still-zero entry, as numpy's index -1 does),
// the falling constants once it falls.
validation::Series AnalyserFilter(const validation::Series& model, double t_end, double dt, const Filter& f) {
  const int nt = static_cast<int>(std::lround(t_end / dt)) + 1;
  validation::Series out;
  std::vector<double> cm(nt, 0.0), cdot(nt, 0.0), x(nt);
  for (int i = 0; i < nt; ++i) x[i] = validation::Interp(model, i * dt);
  cm[0] = x[0];
  for (int i = 1; i < nt; ++i) {
    const double prev2 = i >= 2 ? cm[i - 2] : cm[nt - 1];
    const bool rising = cm[i - 1] >= prev2;
    const double tau = rising ? f.tau_rise : f.tau_fall, zeta = rising ? f.zeta_rise : f.zeta_fall;
    const double acc = (x[i] - cm[i - 1] - 2.0 * zeta * tau * cdot[i - 1]) / (tau * tau);
    cdot[i] = cdot[i - 1] + acc * dt;
    cm[i] = cm[i - 1] + cdot[i] * dt;
  }
  for (int i = 0; i < nt; ++i) {
    out.t.push_back(i * dt);
    out.y.push_back(f.on ? cm[i] : x[i]);
  }
  return out;
}

validation::Series Clip(const validation::Series& s, double t_end) {
  validation::Series out;
  for (size_t i = 0; i < s.t.size(); ++i)
    if (s.t[i] <= t_end + 1e-9) {
      out.t.push_back(s.t[i]);
      out.y.push_back(s.y[i]);
    }
  return out;
}

// Trapezoidal integral of a series over [0, t_end].
double Integral(const validation::Series& s, double t_end) {
  double sum = 0.0;
  for (size_t i = 1; i < s.t.size() && s.t[i - 1] < t_end; ++i) {
    const double t1 = std::min(s.t[i], t_end);
    const double y1 = s.t[i] <= t_end ? s.y[i] : validation::Interp(s, t_end);
    sum += 0.5 * (s.y[i - 1] + y1) * (t1 - s.t[i - 1]);
  }
  return sum;
}

// CH4 yield (Eq. 2) [mmol/g = mol/kg]: the molar flow (202 mL/min at 293 K,
// 1 atm) times the integral of the outlet CH4 mole fraction, per DFM mass.
double Yield(const validation::Series& y, double t_end) {
  const double F = kPatm * 202e-6 / 60.0 / (kRgas * 293.0);  // [mol/s]
  return F * Integral(y, t_end) / kMass;
}

std::string TempLabel(double T) { return std::to_string(static_cast<int>(std::lround(T - kC2K))) + "C"; }

void SaveAsExample(Simulation& sim, const RunResult& res, const std::string& name) {
  for (const auto& w : res.health_warnings)
    ADD_FAILURE() << name << ": run-health warning " << w.code << " (value " << w.value << ", threshold " << w.threshold
                  << "): " << w.message;
  const std::filesystem::path dir = std::filesystem::current_path() / "../examples/decks";
  std::filesystem::create_directories(dir);
  test::SaveDeckAtomically(sim.Data(), dir / (name + ".json"));
}

void ExpectHealthy(const RunResult& res, const std::string& label) {
  for (const auto& w : res.health_warnings)
    ADD_FAILURE() << label << ": run-health warning " << w.code << " (value " << w.value << ", threshold "
                  << w.threshold << "): " << w.message;
}

// ---- the stage runs -------------------------------------------------------------

struct AdsorptionResult {
  validation::Series raw, filtered;
  double theta_co2_end = 0.0, theta_h2o_end = 0.0;
};

AdsorptionResult RunAdsorption(const DeckOptions& base, const Filter& filter) {
  DeckOptions o = base;
  o.stages = {kAdsorption};
  o.y_initial = {{N2, 1.0}};
  // Adsorption_PE.py: theta_H2O = 0.5, theta_CO2 = 0 at the start.
  const CycleState start = StartState(o, {{CO2, 0.0}, {H2O, 0.5}});
  Deck deck;
  BuildDeck(deck, o);
  const RunResult res = RunSim(deck.sim, 1, &start);
  EXPECT_TRUE(res.Ok()) << res.message;
  ExpectHealthy(res, "adsorption");
  AdsorptionResult r;
  r.raw = Outlet(deck.sim, 0, CO2);
  // The script's grid: 1200 s in 3000 steps.
  r.filtered = AnalyserFilter(r.raw, kTimeAdsorption, kTimeAdsorption / 3000.0, filter);
  r.theta_co2_end = MeanCoverage(deck.sim, 0, CO2, true, o.T);
  r.theta_h2o_end = MeanCoverage(deck.sim, 0, H2O, true, o.T);
  return r;
}

struct HydrogenationResult {
  std::map<std::string, validation::Series> raw, filtered;
  double theta_start = 0.0;  // bed-mean theta_CO2 at the start of hydrogenation
  double theta_end = 0.0;
  bool ok = false;
};

// Purge then hydrogenation, from the start of Purge_Hydrogenation_PE.py:
// 12.2 % CO2 in the bed gas, theta_CO2 = 1, theta_H2O = 0.
HydrogenationResult RunPurgeHydrogenation(const DeckOptions& base, const Filter& filter) {
  DeckOptions o = base;
  o.stages = {kPurge, kHydrogenation};
  o.y_initial = {{N2, 1.0 - kFeedCO2}, {CO2, kFeedCO2}};
  const CycleState start = StartState(o, {{CO2, 1.0}, {H2O, 0.0}});
  Deck deck;
  BuildDeck(deck, o);
  const RunResult res = RunSim(deck.sim, 1, &start);
  EXPECT_TRUE(res.Ok()) << res.message;
  ExpectHealthy(res, "purge-hydrogenation " + TempLabel(o.T));
  HydrogenationResult r;
  r.ok = res.Ok();
  const int h = deck.step_index[kHydrogenation];
  for (const auto& c : {CH4, H2O, CO2}) {
    r.raw[c] = Outlet(deck.sim, h, c);
    // The script's grid: 1800 s in 5000 steps.
    r.filtered[c] = AnalyserFilter(r.raw[c], o.hydrogenation_time, kTimeHydrogenation / 5000.0, filter);
  }
  r.theta_start = MeanCoverage(deck.sim, h, CO2, false, o.T);
  r.theta_end = MeanCoverage(deck.sim, h, CO2, true, o.T);
  return r;
}

double Nrmse(const validation::Series& sim, const validation::Series& exp, double t_end) {
  const auto e = Clip(exp, t_end);
  return validation::CurveRMSE(sim, e) / validation::MaxValue(e);
}

const std::map<std::string, std::string> kTag = {{CH4, "CH4"}, {H2O, "H2O"}, {CO2, "CO2"}};

validation::Series HydData(const std::string& label, const std::string& comp) {
  return Clip(validation::LoadSeriesCsv(std::string(kData) + "hydrogenation_" + label + "_mole_fraction_" +
                                        kTag.at(comp) + ".csv"),
              kTimeHydrogenation);
}

// The errors of one purge-hydrogenation run against the data.
struct HydErrors {
  double theta = 0, ch4 = 0, h2o = 0, co2 = 0, yield_sim = 0, yield_exp = 0;
  double YieldError() const { return std::abs(yield_sim - yield_exp) / yield_exp; }
};

HydErrors Score(const HydrogenationResult& r, const std::string& label) {
  HydErrors e;
  e.theta = r.theta_start;
  e.ch4 = Nrmse(r.filtered.at(CH4), HydData(label, CH4), kTimeHydrogenation);
  e.h2o = Nrmse(r.filtered.at(H2O), HydData(label, H2O), kTimeHydrogenation);
  e.co2 = Nrmse(r.filtered.at(CO2), HydData(label, CO2), kTimeHydrogenation);
  e.yield_sim = Yield(r.filtered.at(CH4), kTimeHydrogenation);
  e.yield_exp = Yield(HydData(label, CH4), kTimeHydrogenation);
  return e;
}

// The filtered outlet, for plots and code-to-code checks: written next to the
// validation summary (git-ignored).
void DumpCurves(const HydrogenationResult& r, const std::string& name) {
  const auto path = validation::OutputDirectory() / ("dolat_2025__" + name + ".csv");
  std::filesystem::create_directories(path.parent_path());
  std::FILE* f = std::fopen(path.string().c_str(), "w");
  if (!f) return;
  std::fprintf(f, "t,CH4,H2O,CO2\n");
  const auto& t = r.filtered.at(CH4).t;
  for (size_t i = 0; i < t.size(); i += 5)
    std::fprintf(f, "%g,%.6g,%.6g,%.6g\n", t[i], r.filtered.at(CH4).y[i], r.filtered.at(H2O).y[i],
                 r.filtered.at(CO2).y[i]);
  std::fclose(f);
}

// Validation tolerances = measured error rounded up (regression bounds,
// README "Errors").
struct HydBound {
  double theta, ch4, h2o, co2, yield;
};
const std::map<std::string, HydBound> kHydTol = {
    // theta vs Table 3 [-]; NRMSE CH4, H2O, CO2 [-]; CH4 yield [rel]
    {"220C", {0.015, 0.12, 0.19, 5.2, 0.12}},   // measured 0.0131, 0.1103, 0.1767, 5.010, 0.1073
    {"300C", {0.07, 0.095, 0.19, 2.4, 0.11}},   // measured 0.0632, 0.0882, 0.1783, 2.282, 0.0983
    {"380C", {0.085, 0.10, 0.12, 0.45, 0.10}},  // measured 0.0766, 0.0937, 0.1073, 0.4152, 0.0887
};
constexpr double kAdsNrmseTol = 0.03;   // measured 0.0273
constexpr double kAdsFrontTol = 0.055;  // measured 0.0508
constexpr double kPurgeOdeTol = 1e-5;   // measured 1.8e-6 (380 C)

// The script's purge (Purge_Hydrogenation_PE.py) leaves theta_CO2 uniform:
// its only CO2 rate is the desorption, a function of theta alone, so the
// coverage follows d(theta)/dt = -(k4 / Omega) exp(-(E4/RT)(1 - alpha theta))
// theta from 1. Classical RK4, 0.05 s steps, for the code-to-code check.
double PurgeOdeTheta(double T, const Kinetics& k) {
  const double om = Omega(T);
  auto f = [&](double th) { return -k.k4 / om * std::exp(-k.E4 / (kRgas * T) * (1.0 - k.alpha * th)) * th; };
  double th = 1.0;
  const double h = 0.05;
  for (int i = 0; i < static_cast<int>(kTimePurge / h); ++i) {
    const double a = f(th), b = f(th + 0.5 * h * a), c = f(th + 0.5 * h * b), d = f(th + h * c);
    th += h / 6.0 * (a + 2 * b + 2 * c + d);
  }
  return th;
}

class Dolat2025Test : public ::testing::Test {};

}  // namespace

// ---- adsorption -------------------------------------------------------------------

TEST_F(Dolat2025Test, Adsorption_380C) {
  validation::CaseReport report(kPaper, "Adsorption_380C");
  const auto exp = validation::LoadSeriesCsv(std::string(kData) + "adsorption_380C_mole_fraction_CO2_delagged.csv");
  ASSERT_FALSE(exp.t.empty());
  DeckOptions o;
  o.T = 653.15;
  const AdsorptionResult r = RunAdsorption(o, Filter{});
  const double nrmse = validation::CurveRMSE(r.filtered, exp) / kFeedCO2;
  const double nrmse_raw = validation::CurveRMSE(r.raw, exp) / kFeedCO2;
  std::printf("[dolat_2025] adsorption 380 C: NRMSE filtered %.4f, unfiltered %.4f; t_1/2 sim %.1f s (raw %.1f), "
              "exp %.1f s; theta_CO2 end %.4f, theta_H2O end %.4f\n",
              nrmse, nrmse_raw, validation::CrossingTime(r.filtered, 0.5 * kFeedCO2),
              validation::CrossingTime(r.raw, 0.5 * kFeedCO2), validation::CrossingTime(exp, 0.5 * kFeedCO2),
              r.theta_co2_end, r.theta_h2o_end);
  report.CheckCurve("outlet CO2 vs experiment (filtered, Eq. 16)", r.filtered, exp, kAdsNrmseTol, "-",
                    "Zenodo 10.5281/zenodo.15678772, Adsorption_Data_delagged.xlsx", kFeedCO2,
                    "NRMSE over the feed mole fraction 0.122");
  report.AddPanel("Outlet CO₂ in adsorption, 380 °C", "Time [s]", "CO₂ mole fraction [-]")
    .Simulated("Simulated (filtered, Eq. 16)", r.filtered)
    .Measured("Measured", exp);
  report.CheckCrossingTime("CO2 front time y = y_feed/2 vs experiment (filtered)", r.filtered, exp, 0.5 * kFeedCO2,
                           kAdsFrontTol, "Zenodo 10.5281/zenodo.15678772, Adsorption_Data_delagged.xlsx");
  report.Info("outlet CO2 NRMSE vs experiment without the analyser filter", nrmse_raw,
              validation::RefValue{0.0, "-", "Adsorption_Data_delagged.xlsx", ""}, "abs_error",
              "the data are delagged; the script filters the model all the same (README, decision 5)");

  // Table 2 values of k2 and k3 (README, decision 1).
  {
    DeckOptions t2 = o;
    t2.kin.k2 = 20e-3;
    t2.kin.k3 = 1e-3;
    const AdsorptionResult r2 = RunAdsorption(t2, Filter{});
    const double e2 = validation::CurveRMSE(r2.filtered, exp) / kFeedCO2;
    std::printf("[dolat_2025] adsorption 380 C, Table 2 k2 = 20, k3 = 1.0: NRMSE filtered %.4f, t_1/2 %.1f s\n", e2,
                validation::CrossingTime(r2.filtered, 0.5 * kFeedCO2));
    report.Info("outlet CO2 NRMSE vs experiment with Table 2 k2 = 20, k3 = 1.0 cm3/(g s)", e2,
                validation::RefValue{0.0, "-", "Table 2", ""}, "abs_error", "README, decision 1");
  }
  report.Write();
}

// ---- purge and hydrogenation -----------------------------------------------------

TEST_F(Dolat2025Test, Hydrogenation) {
  for (const double T : kTableT) {
    const std::string label = TempLabel(T);
    validation::CaseReport report(kPaper, "Hydrogenation_" + label);
    DeckOptions o;
    o.T = T;
    const HydrogenationResult r = RunPurgeHydrogenation(o, Filter{});
    ASSERT_TRUE(r.ok);
    DumpCurves(r, "Hydrogenation_" + label);
    const auto& tol = kHydTol.at(label);
    report.CheckAbs("theta_CO2 at the start of hydrogenation vs paper model (Table 3)", r.theta_start,
                    validation::Reference(kPaper, "Hydrogenation_" + label, "theta_CO2_start"), tol.theta);
    std::printf("[dolat_2025] %s: theta_CO2 start %.4f, end %.4f\n", label.c_str(), r.theta_start, r.theta_end);
    const double ode = PurgeOdeTheta(T, o.kin);
    report.CheckError("theta_CO2 at the start of hydrogenation vs paper model equation (script purge, RK4)",
                      std::abs(r.theta_start - ode), "abs_error", kPurgeOdeTol, "-",
                      "Purge_Hydrogenation_PE.py, Table 2 constants",
                      "code-to-code: the purge coverage is uniform and follows a local ODE", r.theta_start, ode);
    const std::map<std::string, double> bounds = {{CH4, tol.ch4}, {H2O, tol.h2o}, {CO2, tol.co2}};
    const std::map<std::string, std::string> tag = {{CH4, "CH4"}, {H2O, "H2O"}, {CO2, "CO2"}};
    const std::map<std::string, std::string> pretty = {{CH4, "CH₄"}, {H2O, "H₂O"}, {CO2, "CO₂"}};
    validation::Panel& panel = report.AddPanel("Outlet gas in hydrogenation, " + label.substr(0, 3) + " °C", "Time [s]",
                                               "Mole fraction [-]");
    for (const auto& c : {CH4, H2O, CO2}) {
      const std::string file = "hydrogenation_" + label + "_mole_fraction_" + tag.at(c) + ".csv";
      const auto exp = Clip(validation::LoadSeriesCsv(std::string(kData) + file), kTimeHydrogenation);
      ASSERT_FALSE(exp.t.empty()) << file;
      const double peak = validation::MaxValue(exp);
      const double e = validation::CurveRMSE(r.filtered.at(c), exp) / peak;
      std::printf("[dolat_2025] %s %s: NRMSE %.4f (peak exp %.5f, sim %.5f; unfiltered NRMSE %.4f)\n", label.c_str(),
                  tag.at(c).c_str(), e, peak, validation::MaxValue(r.filtered.at(c)),
                  validation::CurveRMSE(r.raw.at(c), exp) / peak);
      panel.Simulated("Simulated " + pretty.at(c), Clip(r.filtered.at(c), kTimeHydrogenation))
        .Measured("Measured " + pretty.at(c), exp);
      report.CheckCurve("outlet " + tag.at(c) + " vs experiment (filtered, Eq. 16)", r.filtered.at(c), exp,
                        bounds.at(c), "-", "Zenodo 10.5281/zenodo.15678772, " + tag.at(c) + "-" + label.substr(0, 3) +
                                               ".xlsx",
                        peak, "NRMSE over the measured peak, 0-1800 s");
      if (c == CH4) {
        const double y_sim = Yield(r.filtered.at(c), kTimeHydrogenation);
        const double y_exp = Yield(exp, kTimeHydrogenation);
        std::printf("[dolat_2025] %s CH4 yield 0-1800 s: sim %.4f mmol/g, exp %.4f mmol/g\n", label.c_str(), y_sim,
                    y_exp);
        report.CheckError("CH4 yield 0-1800 s (Eq. 2) vs the yield integrated from the data", std::abs(y_sim - y_exp) / y_exp,
                          "rel_error", tol.yield, "-", "Eq. 2 over the CH4 data", "mmol/g; filtered model",
                          y_sim, y_exp);
      }
    }
    report.Write();
  }
}

// ---- the chained cycle -----------------------------------------------------------

// The periodic state is reached in five cycles. Adsorption saturates the bed
// (theta_CO2 = 1) every cycle, so the purge and the hydrogenation repeat the
// per-stage runs; the case runs at 380 C only, which ships the deck
// (README, decision 6).
TEST_F(Dolat2025Test, ChainedCycle) {
  for (const double T : {kTableT[2]}) {
    const std::string label = TempLabel(T);
    validation::CaseReport report(kPaper, "ChainedCycle_" + label);
    Deck deck;
    DeckOptions o;
    o.T = T;
    BuildDeck(deck, o);
    UserData& d = deck.sim.Data();
    d.settings.css.method_ = CSSMethod::MASS_BALANCE_COMPONENT;
    d.cycle.number_of_cycles_ = 30;
    const RunResult res = RunSim(deck.sim, 30);
    ASSERT_TRUE(res.Ok()) << res.message;
    ExpectHealthy(res, "chained cycle " + label);
    const int h = deck.step_index[kHydrogenation];
    const double theta = MeanCoverage(deck.sim, h, CO2, false, T);
    std::printf("[dolat_2025] chained %s: cycles %d, CSS %d (cycle %d), theta_CO2 at hydrogenation start %.4f, "
                "theta_H2O %.4f\n",
                label.c_str(), res.cycles_run, res.css_reached ? 1 : 0, res.css_cycle, theta,
                MeanCoverage(deck.sim, h, H2O, false, T));
    report.Info("theta_CO2 at the start of hydrogenation, chained cycle, vs paper model (Table 3)", theta,
                validation::Reference(kPaper, "Hydrogenation_" + label, "theta_CO2_start"), "abs_error",
                "the paper's stages are not chained (README, decision 6)");
    const std::map<std::string, std::string> tag = {{CH4, "CH4"}, {H2O, "H2O"}, {CO2, "CO2"}};
    for (const auto& c : {CH4, H2O, CO2}) {
      const auto exp = Clip(validation::LoadSeriesCsv(std::string(kData) + "hydrogenation_" + label +
                                                     "_mole_fraction_" + tag.at(c) + ".csv"),
                            kTimeHydrogenation);
      const auto filtered = AnalyserFilter(Outlet(deck.sim, h, c), kTimeHydrogenation, 0.36, Filter{});
      const double e = validation::CurveRMSE(filtered, exp) / validation::MaxValue(exp);
      std::printf("[dolat_2025] chained %s %s: NRMSE %.4f\n", label.c_str(), tag.at(c).c_str(), e);
      report.Info("outlet " + tag.at(c) + " NRMSE vs experiment, chained cycle (filtered)", e,
                  validation::RefValue{0.0, "-", "Zenodo 10.5281/zenodo.15678772", ""}, "abs_error",
                  "periodic state of the chained cycle");
      if (c == CH4)
        std::printf("[dolat_2025] chained %s CH4 yield: sim %.4f, exp %.4f mmol/g\n", label.c_str(),
                    Yield(filtered, kTimeHydrogenation), Yield(exp, kTimeHydrogenation));
    }
    report.Write();
    if (label == "380C") {
      d.info.title = "Dolat 2025 - CO2 capture and methanation on a NiRu-Ca/Al dual function material";
      d.info.description =
          "Cyclic CO2 capture and methanation on 2.0 g of 15Ni-1Ru-10CaO/Al2O3 DFM at 380 C, 1 atm, isothermal "
          "(Dolat et al., Comput. Chem. Eng. 2025, doi:10.1016/j.compchemeng.2025.109537): adsorption of 12.2 % "
          "CO2/N2 for 1200 s, N2 purge for 900 s, hydrogenation in 10 % H2/N2 for 1800 s. The paper's coverage "
          "kinetics as reactions with adsorbed species on a solid with inert isotherms, switched by step "
          "(the per-step reaction scope); Omega(T) from Table 3 through the variable T_bed.";
      SaveAsExample(deck.sim, res, "Dolat2025_DFM_Cycle");
    }
  }
}

// ---- attribution (README, "Attribution") ----------------------------------------
//
// One factor at a time against the cases above; recorded, not asserted. About
// 12 minutes, so it does not run with the paper suite: run it with
//   AdsorptionSimulatorTests --gtest_filter=Dolat2025Test.DISABLED_Attribution --gtest_also_run_disabled_tests

TEST_F(Dolat2025Test, DISABLED_Attribution) {
  validation::CaseReport report(kPaper, "Attribution");
  struct Variant {
    std::string name;
    std::function<void(DeckOptions&, Filter&)> apply;
  };
  const std::vector<Variant> variants = {
      {"baseline", [](DeckOptions&, Filter&) {}},
      {"paper grid: 5 nodes (4 cells), upwind",
       [](DeckOptions& o, Filter&) {
         o.cells = 4;
         o.advection = "upwind";
       }},
      {"fine grid: 40 cells", [](DeckOptions& o, Filter&) { o.cells = 40; }},
      {"falling filter of Fig. 4b (229.4 s, 0.80)",
       [](DeckOptions&, Filter& f) {
         f.tau_fall = 229.4;
         f.zeta_fall = 0.80;
       }},
      {"no analyser filter", [](DeckOptions&, Filter& f) { f.on = false; }},
      {"purge rate as printed (Eq. 10)", [](DeckOptions& o, Filter&) { o.kin.temkin_script_form = false; }},
      {"k5 of Sect. 4.3 (58.5e3)", [](DeckOptions& o, Filter&) { o.kin.k5 = 58.5e3; }},
      {"dispersion D_ax = D (not D / eps)", [](DeckOptions& o, Filter&) { o.dax = 0.16e-4; }},
  };
  for (const double T : {kTableT[0], kTableT[2]}) {
    const std::string label = TempLabel(T);
    for (const auto& v : variants) {
      DeckOptions o;
      o.T = T;
      Filter f;
      v.apply(o, f);
      const HydErrors e = Score(RunPurgeHydrogenation(o, f), label);
      std::printf("[dolat_2025] attribution %s | %-42s | theta %.4f | NRMSE CH4 %.4f H2O %.4f CO2 %.4f | "
                  "yield %.4f (exp %.4f, err %.3f)\n",
                  label.c_str(), v.name.c_str(), e.theta, e.ch4, e.h2o, e.co2, e.yield_sim, e.yield_exp,
                  e.YieldError());
      const validation::RefValue none{0.0, "-", "attribution run", ""};
      report.Info(label + " " + v.name + ": CH4 NRMSE", e.ch4, none, "abs_error", "one-factor run");
      report.Info(label + " " + v.name + ": CO2 NRMSE", e.co2, none, "abs_error", "one-factor run");
    }
  }
  // The adsorption breakthrough on the paper's grid.
  {
    const auto exp = validation::LoadSeriesCsv(std::string(kData) + "adsorption_380C_mole_fraction_CO2_delagged.csv");
    for (const int cells : {4, 20, 40}) {
      DeckOptions o;
      o.cells = cells;
      if (cells == 4) o.advection = "upwind";
      const AdsorptionResult r = RunAdsorption(o, Filter{});
      const double e = validation::CurveRMSE(r.filtered, exp) / kFeedCO2;
      std::printf("[dolat_2025] attribution adsorption 380C | %d cells | NRMSE %.4f | t_1/2 %.1f s\n", cells, e,
                  validation::CrossingTime(r.filtered, 0.5 * kFeedCO2));
    }
  }
  report.Write();
}

}  // namespace adsim
