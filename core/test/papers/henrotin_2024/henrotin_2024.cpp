/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Henrotin, Heymans, Duprez, Mouchaham, Serre, Wong, Robinson, Mulrooney,
// Casaban, De Weireld (2024), Lab-scale pilot for CO2 capture vacuum pressure
// swing adsorption: MIL-160(Al) vs zeolite 13X. Carbon Capture Science &
// Technology 12, 100224, doi:10.1016/j.ccst.2024.100224. See README.md in this
// folder for the provenance of every value, the model-form audit, the
// assumptions and the attribution runs.
//
// The decks are built by examples/henrotin_2024.py (`--save-decks`), which is
// their complete description; this suite loads them as shipped:
//
//   Isotherms_<ads>        IAST over the authors' fits (SI Table S1) against
//                          the IAST numbers of Table 3 and Section 3.1 (code
//                          to code). The CO2 isotherm of the 13X decks is our
//                          refit, so the 13X case puts the Table S1 fit back
//                          for this check, and compares the refit with the
//                          measured points of Fig. 4 (digitised).
//   Breakthrough_<ads>     1 Nm3/h of CO2/N2 into a clean column
//                          (Section 3.1): the Eq. 7 loading against the
//                          measured one; the outlet CO2 and the two
//                          thermocouples against Fig. 5 (digitised,
//                          core/data/henrotin_2024/).
//   13X_Exp3, 13X_Exp23,   the 3-bed 6-step dual-reflux VPSA cycle (Fig. 2)
//   MIL160_Exp3, _Exp27,   at the five experiments of Table 4: purity and
//   MIL160_Exp36           recovery against the pilot. Exp23 and Exp27 are the
//                          shipped decks; the others set the experiment's user
//                          variables (SI Tables S2, S3) on the deck of the
//                          same adsorbent. Exp23 and Exp27 also compare one
//                          cycle with Figs. S4 and S5 (digitised): the column
//                          pressure and the two thermocouples.
//
// The decks carry values that the source does not give, fitted to the pilot's own
// measurements (README "Calibration"): the CO2 isotherm of 13X, the heat transfer and the
// heat capacity (Figs. 4 and 5), the CO2 rate coefficients, the vacuum pump speed and the
// two dead volumes (purity and recovery of 16 cycle runs).

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "../../fixtures/user_data_test.h"
#include "../../fixtures/validation_metrics.h"
#include "adsim/equations/iast.h"
#include "adsim/simulation.h"

namespace adsim {

namespace {

const std::string kPaper = "henrotin_2024";
const std::string CO2 = "CarbonDioxide";
const std::string N2 = "Nitrogen";
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNm3h = 1.0 / 0.0224141 / 3600.0;  // mol/s per Nm3/h (0 C, 1 atm)
constexpr double kFrontLevel = 0.075;               // the outlet y_CO2 of the front time

std::string DeckPath(const std::string& name) {
  return (std::filesystem::current_path() / ".." / "examples" / "decks" / (name + ".json")).string();
}

validation::RefValue Ref(const std::string& case_name, const std::string& quantity) {
  return validation::Reference(kPaper, case_name, quantity);
}

// Records a comparison: asserted against `tol`, or recorded only when tol is kInf.
void Check(validation::CaseReport& report, const std::string& quantity, double sim,
           const validation::RefValue& ref, double tol, bool relative, const std::string& note = "") {
  if (std::isinf(tol)) {
    report.Info(quantity, sim, ref, relative ? "rel_error" : "abs_error", note);
  } else if (relative) {
    report.CheckRel(quantity, sim, ref, tol, note);
  } else {
    report.CheckAbs(quantity, sim, ref, tol, note);
  }
}

void ExpectHealthy(const RunResult& res, const std::string& label) {
  for (const auto& w : res.health_warnings)
    ADD_FAILURE() << label << ": run-health warning " << w.code << " (value " << w.value << ", threshold "
                  << w.threshold << "): " << w.message;
}

// The series position [m] of a point z above the bottom of the packing. A void region is a
// cell of the column's diameter, so the positions start at the bottom of the feed-end void.
double BedZ(Simulation& sim, double z) {
  if (sim.GetParameter("bed.bottom_void.enabled") == 0.0) return z;
  const double d = sim.GetParameter("bed.diameter");
  return z + sim.GetParameter("bed.bottom_void.volume") / (0.25 * M_PI * d * d);
}

validation::Series ToSeries(const TimeSeries& ts) {
  validation::Series s;
  s.t = ts.time;
  s.y = ts.values;
  return s;
}

// ---- isotherms -------------------------------------------------------------------------------

struct IsothermCase {
  std::string deck;      // the breakthrough deck holds the adsorbent
  double T_bt, P_bt, y_bt;  // Section 3.1: the conditions of the authors' IAST loading
  // Tolerances (relative), set from the measured differences.
  double tol_bt, tol_wc, tol_s01, tol_s2;
};

const std::map<std::string, IsothermCase> kIsotherms = {
  // measured: 0.0016, 0.0008, 0.0012, 0.0033 (the Table S1 fit)
  {"13X", {"Henrotin2024_13X_Breakthrough", 273.15 + 28.4, 1.39e5, 0.15, 0.003, 0.002, 0.003, 0.005}},
  // measured: 0.0001, 0.0354, 0.0027, 0.0032. The working capacity is 3.5 % below
  // Table 3 although the selectivities agree (README "Isotherms").
  {"MIL160", {"Henrotin2024_MIL160_Breakthrough", 273.15 + 25.1, 1.38e5, 0.154, 0.002, 0.04, 0.004, 0.005}},
};

// The CO2 fit of SI Table S1 for zeolite 13X (b0 in 1/bar): the 13X decks hold our refit.
void SetTableS1Zeolite13X(Simulation& sim) {
  const std::string iso = "adsorbent[1].isotherm[" + CO2 + "].";
  sim.SetParameter(iso + "m1", 2.53);
  sim.SetParameter(iso + "b1", 1.84e-7 * 1e-5);
  sim.SetParameter(iso + "q1", 42.45e3);
  sim.SetParameter(iso + "m2", 1.71);
  sim.SetParameter(iso + "b2", 1.89e-8 * 1e-5);
  sim.SetParameter(iso + "q2", 56.64e3);
}

// The refit against Fig. 4: temperature [C], RMSE bound [mmol/g].
struct IsothermPoints {
  int T;
  double tol;
};
// measured: 0.028, 0.129, 0.113 (the Table S1 fit: 0.055, 0.128, 0.040)
const std::vector<IsothermPoints> kZeolite13XPoints = {{20, 0.04}, {30, 0.15}, {40, 0.135}};

// ---- breakthroughs ---------------------------------------------------------------------------

struct BreakthroughCase {
  std::string deck;
  double mass;          // kg of adsorbent in the column, Table 2
  double y_feed;        // CO2 in the feed, Section 3.1
  double tol_loading;   // abs, mmol/g
  // Against Fig. 5 (digitised): outlet y_CO2 NRMSE (/ feed), front time (y = 7.5 %, rel),
  // thermocouple RMSE [K] at 5 cm and at 25 cm.
  double tol_nrmse, tol_front, tol_T_bottom, tol_T_top;
};

const std::map<std::string, BreakthroughCase> kBreakthroughs = {
  // measured (0.27.1.dev0): 2.637 against 2.61 +/- 0.24 (+0.027); Fig. 5: NRMSE 0.028, front
  // 646 s against 638 s (+0.014), thermocouple RMSE 3.46 K (5 cm), 5.87 K (25 cm)
  {"13X", {"Henrotin2024_13X_Breakthrough", 0.8002, 0.150, 0.06, 0.045, 0.03, 4.5, 7.0}},
  // measured (0.27.1.dev0): 1.429 against 1.41 +/- 0.27 (+0.019); Fig. 5: NRMSE 0.066, front
  // 192 s against 174 s (+0.102), thermocouple RMSE 1.93 K (5 cm), 1.31 K (25 cm)
  {"MIL160", {"Henrotin2024_MIL160_Breakthrough", 0.446, 0.154, 0.06, 0.085, 0.125, 2.75, 2.0}},
};

// The outlet CO2 at which Eq. 7 stops: the paper stops at the CO2 of the feed; the simulated
// outlet only approaches it, so the integral stops at 99 % of the feed.
constexpr double kEndFraction = 0.99;

// ---- cycles ----------------------------------------------------------------------------------

struct Experiment {
  std::string deck;
  // SI Tables S2 / S3: t_ads, t_LR, t_co [s], Q_LR [Nm3/h], p_co [Pa].
  double t_ads, t_LR, t_co, Q_LR, p_co;
  // Regression bounds (purity, recovery: percentage points; energy: relative).
  double tol_purity, tol_recovery, tol_energy;
  // The measured cycle of SI Fig. S4 or S5 (digitised; core/data/henrotin_2024/<trace>_*.csv),
  // or empty. Regression bounds: the column pressure in counter-current evacuation and light
  // reflux (RMSE, bar), the thermocouples at 5 and 25 cm (RMSE, K).
  std::string trace = {};
  double tol_P = 0.0, tol_T_bottom = 0.0, tol_T_top = 0.0;
};

// Regression bounds: the measured errors (0.27.1.dev0) plus a margin. The decks carry the
// fitted values of README "Calibration". These five runs are training runs of the calibration;
// examples/henrotin_2024.py --doe checks the 54 held-out runs. The three MIL-160(Al) runs are
// worse than with the earlier two-value fit, the set of 70 runs is better (README "Metrics").
const std::map<std::string, Experiment> kExperiments = {
  // measured: purity 91.58 (-2.92), recovery 57.94 (-6.56), energy 568.4 kWh/t (+0.076)
  {"13X_Exp3", {"Henrotin2024_13X_Exp23", 147, 100, 26, 0.22, 0.6e5, 4.25, 8.0, 0.11}},
  // measured: purity 83.34 (+3.64), recovery 86.39 (+1.39), energy 280.1 kWh/t (-0.179);
  // Fig. S4: pressure RMSE 0.079 bar, thermocouple RMSE 3.81 K (5 cm), 3.57 K (25 cm)
  {"13X_Exp23", {"Henrotin2024_13X_Exp23", 128, 40, 24, 0.3, 0.6e5, 5.0, 2.75, 0.215, "13X_Exp23", 0.1, 5.0, 4.5}},
  // measured: purity 90.35 (-5.65), recovery 81.64 (-7.06), energy 369.9 kWh/t (+0.185)
  {"MIL160_Exp3", {"Henrotin2024_MIL160_Exp27", 160, 100, 20, 0.2, 0.5e5, 7.0, 8.5, 0.22}},
  // measured: purity 82.42 (-7.58), recovery 87.70 (-5.00), energy 322.4 kWh/t (-0.123);
  // Fig. S5: pressure RMSE 0.086 bar, thermocouple RMSE 7.03 K (5 cm), 5.35 K (25 cm)
  {"MIL160_Exp27", {"Henrotin2024_MIL160_Exp27", 130, 75, 20, 0.15, 0.6e5, 9.0, 6.25, 0.155, "MIL160_Exp27", 0.105, 8.25, 6.5}},
  // measured: purity 72.01 (-3.29), recovery 86.40 (-8.90), energy 309.8 kWh/t (-0.053)
  {"MIL160_Exp36", {"Henrotin2024_MIL160_Exp27", 100, 40, 20, 0.3, 0.6e5, 4.5, 10.25, 0.085}},
};

}  // namespace

class Henrotin2024Test : public UserDataTest {
protected:
  void RunIsotherms(const std::string& ads) {
    const IsothermCase& ic = kIsotherms.at(ads);
    Simulation sim = Simulation::FromFile(DeckPath(ic.deck));
    validation::CaseReport report(kPaper, "Isotherms_" + ads);
    if (ads == "13X") {
      CompareRefit(report, sim);
      SetTableS1Zeolite13X(sim);
    }
    const auto& all = sim.Data().adsorbent_directory.GetAll();
    ASSERT_EQ(all.size(), 1u);
    auto& source = all.begin()->second.adsorption_source_;
    ASSERT_EQ(source.mixing_rule_, MixingRule::IAST);
    const std::vector<IIsotherm*> isos = {source.FindIsotherm(CO2), source.FindIsotherm(N2)};
    ASSERT_NE(isos[0], nullptr);
    ASSERT_NE(isos[1], nullptr);
    const std::vector<std::string> comps = {CO2, N2};
    auto iast = [&](double T, double P, double y) {
      std::vector<double> q;
      const IastResult r = EvalIastMixture(isos, comps, T, P, {y, 1.0 - y}, q);
      EXPECT_TRUE(r.converged);
      return q;
    };

    const auto bt = iast(ic.T_bt, ic.P_bt, ic.y_bt);
    Check(report, "IAST CO2 loading at the breakthrough conditions", bt[0],
          Ref("Isotherms_" + ads, "IAST_CO2_loading_breakthrough"), ic.tol_bt, true);
    // Table 3: 15/85 CO2/N2 at 20 C, between 0.1 and 2 bar.
    const double T = 293.15;
    const auto lo = iast(T, 0.1e5, 0.15);
    const auto hi = iast(T, 2.0e5, 0.15);
    const auto selectivity = [](const std::vector<double>& q) { return (q[0] / q[1]) / (0.15 / 0.85); };
    Check(report, "competitive working capacity 0.1-2 bar", hi[0] - lo[0],
          Ref("Isotherms_" + ads, "competitive_working_capacity"), ic.tol_wc, true);
    Check(report, "IAST selectivity at 0.1 bar", selectivity(lo), Ref("Isotherms_" + ads, "IAST_selectivity_0.1bar"),
          ic.tol_s01, true);
    Check(report, "IAST selectivity at 2 bar", selectivity(hi), Ref("Isotherms_" + ads, "IAST_selectivity_2bar"),
          ic.tol_s2, true);
  }

  // The CO2 isotherm of the 13X decks (our refit) against the measured points of Fig. 4.
  static void CompareRefit(validation::CaseReport& report, Simulation& sim) {
    auto& source = sim.Data().adsorbent_directory.GetAll().begin()->second.adsorption_source_;
    const std::vector<IIsotherm*> isos = {source.FindIsotherm(CO2)};
    ASSERT_NE(isos[0], nullptr);
    auto& panel = report.AddPanel("CO2 isotherms on zeolite 13X (our refit)", "Pressure [bar]", "Loading [mmol/g]");
    for (const auto& pts : kZeolite13XPoints) {
      const std::string label = std::to_string(pts.T) + " °C";
      validation::Series exp =
          validation::LoadSeriesCsv("data/henrotin_2024/13X_CO2_isotherm_" + std::to_string(pts.T) + "C.csv");
      for (double& p : exp.t) p *= 1e-5;  // Pa -> bar
      validation::Series sim_q;
      for (int i = 0; i <= 100; ++i) {
        std::vector<double> q;
        const double p = 0.01 * i;
        // A pure component: IAST gives its own isotherm.
        EXPECT_TRUE(EvalIastMixture(isos, {CO2}, pts.T + 273.15, std::max(p, 1e-6) * 1e5, {1.0}, q).converged);
        sim_q.t.push_back(p);
        sim_q.y.push_back(q[0]);
      }
      report.CheckCurve("CO2 isotherm at " + label + " (our refit)", sim_q, exp, pts.tol, "mmol/g",
                        "Fig. 4, digitised");
      panel.Simulated(label, sim_q).Measured(label, exp);
    }
  }

  void RunBreakthrough(const std::string& ads) {
    const BreakthroughCase& bc = kBreakthroughs.at(ads);
    const std::string name = "Breakthrough_" + ads;
    Simulation sim = Simulation::FromFile(DeckPath(bc.deck));
    const RunResult res = sim.Run();
    ASSERT_TRUE(res.Ok()) << res.message;
    ExpectHealthy(res, name);

    const validation::Series y = ToSeries(sim.Series("mole_fraction", CO2, SeriesLocation::Top));
    ASSERT_GT(y.t.size(), 2u);
    // Eq. 7: q = sum Q_feed (y_feed - y_out) dt / m_ads, until the outlet reaches the feed.
    const double t_end = validation::CrossingTime(y, kEndFraction * bc.y_feed);
    ASSERT_TRUE(std::isfinite(t_end)) << name << ": the outlet never reaches " << kEndFraction << " of the feed";
    double integral = 0.0;
    for (size_t i = 1; i < y.t.size() && y.t[i - 1] < t_end; ++i) {
      const double t1 = std::min(y.t[i], t_end);
      const double y1 = y.t[i] <= t_end ? y.y[i] : validation::Interp(y, t_end);
      integral += 0.5 * ((bc.y_feed - y.y[i - 1]) + (bc.y_feed - y1)) * (t1 - y.t[i - 1]);
    }
    const double loading = kNm3h * integral / bc.mass;  // mol/kg = mmol/g
    const double t_front = validation::CrossingTime(y, kFrontLevel);
    double t_max = 0.0;
    for (double z : {0.05, 0.25})  // the immersion-sleeve thermocouples (Section 2.1)
      t_max = std::max(t_max, validation::MaxValue(ToSeries(sim.Series("temperature", {}, SeriesLocation::Position, BedZ(sim, z)))));
    std::printf("\n[KPI] Henrotin 2024 %s | Eq. 7 loading %.4f mmol/g (to t = %.0f s) | front (y = 7.5 %%) %.1f s | "
                "peak T %.2f C\n\n", name.c_str(), loading, t_end, t_front, t_max - 273.15);

    validation::CaseReport report(kPaper, name);
    Check(report, "CO2 loading (Eq. 7)", loading, Ref(name, "CO2_loading"), bc.tol_loading, false,
          "integrated until the outlet reaches 99 % of the feed CO2");
    // The paper's breakthrough time is the first rise of the outlet CO2 (Fig. 5).
    Check(report, "breakthrough time", validation::CrossingTime(y, 0.05 * bc.y_feed), Ref(name, "breakthrough_time"),
          kInf, true, "simulated: outlet y_CO2 at 5 % of the feed; the paper does not define its level");
    Check(report, "peak temperature", t_max - 273.15, Ref(name, "max_temperature"), kInf, false,
          "simulated: the larger peak at 5 and 25 cm; the paper's thermocouple position is not stated");

    // Fig. 5, digitised (core/data/henrotin_2024/README.md).
    const std::string dir = "data/henrotin_2024/" + ads + "_";
    const std::string src = std::string("Fig. 5 (") + (ads == "13X" ? "a, c" : "b, d") + "), digitised";
    const validation::Series y_exp = validation::LoadSeriesCsv(dir + "y_CO2.csv");
    report.CheckCurve("outlet y_CO2", y, y_exp, bc.tol_nrmse, "-", src, bc.y_feed);
    report.CheckCrossingTime("CO2 front time (y_CO2 = 7.5 %)", y, y_exp, kFrontLevel, bc.tol_front, src);
    const validation::Series T_bottom = ToSeries(sim.Series("temperature", {}, SeriesLocation::Position, BedZ(sim, 0.05)));
    const validation::Series T_top = ToSeries(sim.Series("temperature", {}, SeriesLocation::Position, BedZ(sim, 0.25)));
    const validation::Series T_bottom_exp = validation::LoadSeriesCsv(dir + "T_bottom.csv");
    const validation::Series T_top_exp = validation::LoadSeriesCsv(dir + "T_top.csv");
    report.CheckCurve("thermocouple T at 5 cm", T_bottom, T_bottom_exp, bc.tol_T_bottom, "K", src);
    report.CheckCurve("thermocouple T at 25 cm", T_top, T_top_exp, bc.tol_T_top, "K", src);
    report.AddPanel("Outlet CO2", "Time [s]", "Mole fraction [-]").Simulated("CO₂", y).Measured("CO₂", y_exp);
    report.AddPanel("Thermocouples", "Time [s]", "Temperature [K]")
      .Simulated("5 cm", T_bottom).Measured("5 cm", T_bottom_exp)
      .Simulated("25 cm", T_top).Measured("25 cm", T_top_exp);
  }

  void RunExperiment(const std::string& name) {
    const Experiment& e = kExperiments.at(name);
    Simulation sim = Simulation::FromFile(DeckPath(e.deck));
    sim.SetParameter("variable[t_ads]", e.t_ads);
    sim.SetParameter("variable[t_LR]", e.t_LR);
    sim.SetParameter("variable[t_co]", e.t_co);
    sim.SetParameter("variable[Q_LR]", e.Q_LR);
    sim.SetParameter("variable[p_co]", e.p_co);
    const RunResult res = sim.Run();
    ASSERT_TRUE(res.Ok()) << res.message;
    EXPECT_TRUE(res.css_reached) << name << ": no CSS in " << res.cycles_run << " cycles";
    ExpectHealthy(res, name);

    const std::vector<KPIRecord> kpis = sim.KPIs(sim.LastCycle());  // KPIs() lists every cycle
    const auto it = std::find_if(kpis.begin(), kpis.end(), [](const KPIRecord& k) { return k.component == CO2; });
    ASSERT_NE(it, kpis.end());
    ASSERT_TRUE(it->valid);
    const double purity = 100.0 * it->purity;
    const double recovery = 100.0 * it->recovery;
    const double energy = it->energy_consumption / 3600.0;              // J/kg -> kWh/t
    const double productivity = it->productivity_volume * 86400.0 / 1000.0;  // kg/(m3 s) -> t/(m3 day)
    std::printf("\n[KPI] Henrotin 2024 %s | cycles %d (CSS %s) | purity %.3f %% | recovery %.3f %% | "
                "energy %.1f kWh/t | productivity %.3f t/(m3 day)\n\n",
                name.c_str(), res.cycles_run, res.css_reached ? "yes" : "no", purity, recovery, energy, productivity);

    validation::CaseReport report(kPaper, name);
    Check(report, "CO2 purity", purity, Ref(name, "CO2_purity"), e.tol_purity, false);
    Check(report, "CO2 recovery", recovery, Ref(name, "CO2_recovery"), e.tol_recovery, false);
    Check(report, "specific energy", energy, Ref(name, "specific_energy"), e.tol_energy, true,
          "simulated: the deck's compressors and vacuum pumps (Eq. 6 form, gamma = 1.4)");
    Check(report, "productivity", productivity, Ref(name, "productivity"), kInf, true,
          "simulated: per column volume (1.157 L); the paper's V_ads is not stated");
    if (!e.trace.empty()) CompareTrace(report, sim, e);
  }

  // One cycle against SI Fig. S4 or S5. Time 0 of the figure is the start of adsorption, as
  // the first step of the deck.
  static validation::Series LastCycle(const TimeSeries& ts, double scale = 1.0) {
    validation::Series s = ToSeries(ts);
    const double t0 = s.t.empty() ? 0.0 : s.t.front();
    for (double& t : s.t) t -= t0;
    for (double& v : s.y) v *= scale;
    return s;
  }

  void CompareTrace(validation::CaseReport& report, Simulation& sim, const Experiment& e) {
    const std::string dir = "data/henrotin_2024/" + e.trace + "_";
    const std::string src = std::string(e.trace.rfind("13X", 0) == 0 ? "SI Fig. S4" : "SI Fig. S5") + ", digitised";
    const validation::Series P = LastCycle(sim.Series("pressure", {}, SeriesLocation::Bottom), 1e-5);
    validation::Series P_exp = validation::LoadSeriesCsv(dir + "P.csv");
    for (double& v : P_exp.y) v *= 1e-5;
    // Counter-current evacuation and light reflux: from the end of co-current evacuation
    // (t_ads + t_LR + t_co) to the end of light reflux (2 t_ads + t_LR).
    validation::Series P_low;
    for (size_t i = 0; i < P_exp.t.size(); ++i) {
      if (P_exp.t[i] >= e.t_ads + e.t_LR + e.t_co && P_exp.t[i] <= 2.0 * e.t_ads + e.t_LR) {
        P_low.t.push_back(P_exp.t[i]);
        P_low.y.push_back(P_exp.y[i]);
      }
    }
    report.CheckCurve("column pressure in evacuation and light reflux", P, P_low, e.tol_P, "bar", src,
                      0.0, "the simulated pressure at the bottom of the bed");
    const validation::Series T_bottom = LastCycle(sim.Series("temperature", {}, SeriesLocation::Position, BedZ(sim, 0.05)));
    const validation::Series T_top = LastCycle(sim.Series("temperature", {}, SeriesLocation::Position, BedZ(sim, 0.25)));
    const validation::Series T_bottom_exp = validation::LoadSeriesCsv(dir + "T_bottom.csv");
    const validation::Series T_top_exp = validation::LoadSeriesCsv(dir + "T_top.csv");
    report.CheckCurve("thermocouple T at 5 cm over the cycle", T_bottom, T_bottom_exp, e.tol_T_bottom, "K", src);
    report.CheckCurve("thermocouple T at 25 cm over the cycle", T_top, T_top_exp, e.tol_T_top, "K", src);
    report.AddPanel("Column pressure over one cycle", "Time [s]", "Pressure [bar]")
      .Simulated("bottom of the bed", P).Measured("column", P_exp);
    report.AddPanel("Thermocouples over one cycle", "Time [s]", "Temperature [K]")
      .Simulated("5 cm", T_bottom).Measured("5 cm", T_bottom_exp)
      .Simulated("25 cm", T_top).Measured("25 cm", T_top_exp);
  }
};

TEST_F(Henrotin2024Test, Isotherms_13X) { RunIsotherms("13X"); }
TEST_F(Henrotin2024Test, Isotherms_MIL160) { RunIsotherms("MIL160"); }
TEST_F(Henrotin2024Test, Breakthrough_13X) { RunBreakthrough("13X"); }
TEST_F(Henrotin2024Test, Breakthrough_MIL160) { RunBreakthrough("MIL160"); }
TEST_F(Henrotin2024Test, Cycle_13X_Exp3) { RunExperiment("13X_Exp3"); }
TEST_F(Henrotin2024Test, Cycle_13X_Exp23) { RunExperiment("13X_Exp23"); }
TEST_F(Henrotin2024Test, Cycle_MIL160_Exp3) { RunExperiment("MIL160_Exp3"); }
TEST_F(Henrotin2024Test, Cycle_MIL160_Exp27) { RunExperiment("MIL160_Exp27"); }
TEST_F(Henrotin2024Test, Cycle_MIL160_Exp36) { RunExperiment("MIL160_Exp36"); }

}  // namespace adsim
