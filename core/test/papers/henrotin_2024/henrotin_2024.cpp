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
//   Isotherms_<ads>        IAST over the authors' fits (SI Table S1), as the
//                          blob of each deck holds them, against the IAST
//                          numbers of Table 3 and Section 3.1 (code to code).
//   Breakthrough_<ads>     1 Nm3/h of 15/85 CO2/N2 into a clean column
//                          (Section 3.1): the Eq. 7 loading against the
//                          measured one; the front time and the peak
//                          temperature are recorded, not asserted.
//   13X_Exp3, 13X_Exp23,   the 3-bed 6-step dual-reflux VPSA cycle (Fig. 2)
//   MIL160_Exp3, _Exp27,   at the five experiments of Table 4: purity and
//   MIL160_Exp36           recovery against the pilot. Exp23 and Exp27 are the
//                          shipped decks; the others set the experiment's user
//                          variables (SI Tables S2, S3) on the deck of the
//                          same adsorbent.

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
constexpr double kFeedCO2 = 0.15;                   // Section 2.2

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
  // measured (0.22.1): 0.0016, 0.0005, 0.0012, 0.0033
  {"13X", {"Henrotin2024_13X_Breakthrough", 273.15 + 28.4, 1.39e5, 0.15, 0.003, 0.002, 0.003, 0.005}},
  // measured (0.22.1): 0.0001, 0.0355, 0.0027, 0.0034. The working capacity is 3.5 % below
  // Table 3 although the selectivities agree (README "Isotherms").
  {"MIL160", {"Henrotin2024_MIL160_Breakthrough", 273.15 + 25.1, 1.38e5, 0.154, 0.002, 0.04, 0.004, 0.005}},
};

// ---- breakthroughs ---------------------------------------------------------------------------

struct BreakthroughCase {
  std::string deck;
  double mass;          // kg of adsorbent in the column, Table 2
  double tol_loading;   // abs, mmol/g
};

const std::map<std::string, BreakthroughCase> kBreakthroughs = {
  // measured (0.22.1): 2.598 against 2.61 +/- 0.24 (-0.012)
  {"13X", {"Henrotin2024_13X_Breakthrough", 0.8002, 0.05}},
  // measured (0.22.1): 1.284 against 1.41 +/- 0.27 (-0.126)
  {"MIL160", {"Henrotin2024_MIL160_Breakthrough", 0.446, 0.15}},
};

// The outlet CO2 at which Eq. 7 stops: the paper stops at the feed's 15 %; the simulated
// outlet only approaches it, so the integral stops at 99 % of the feed.
constexpr double kEndFraction = 0.99;

// ---- cycles ----------------------------------------------------------------------------------

struct Experiment {
  std::string deck;
  // SI Tables S2 / S3: t_ads, t_LR, t_co [s], Q_LR [Nm3/h], p_co [Pa].
  double t_ads, t_LR, t_co, Q_LR, p_co;
  // Regression bounds (purity, recovery: percentage points; energy: relative).
  double tol_purity, tol_recovery, tol_energy;
};

// Regression bounds: the measured errors (0.22.1) plus a margin. They are not agreement: the
// simulated recovery is 5-35 points above the pilot in every run, and the energy 18-48 % below
// (README "Metrics" and "Attribution").
const std::map<std::string, Experiment> kExperiments = {
  // measured: purity 89.39 (-5.11), recovery 99.73 (+35.23), energy 277.6 kWh/t (-0.475)
  {"13X_Exp3", {"Henrotin2024_13X_Exp23", 147, 100, 26, 0.22, 0.6e5, 6.0, 36.5, 0.50}},
  // measured: purity 84.70 (+5.00), recovery 99.47 (+14.47), energy 226.9 kWh/t (-0.335)
  {"13X_Exp23", {"Henrotin2024_13X_Exp23", 128, 40, 24, 0.3, 0.6e5, 6.0, 15.5, 0.36}},
  // measured: purity 96.33 (+0.33), recovery 99.84 (+11.14), energy 254.9 kWh/t (-0.184)
  {"MIL160_Exp3", {"Henrotin2024_MIL160_Exp27", 160, 100, 20, 0.2, 0.5e5, 1.5, 12.0, 0.21}},
  // measured: purity 88.13 (-1.87), recovery 99.92 (+7.22), energy 217.1 kWh/t (-0.410)
  {"MIL160_Exp27", {"Henrotin2024_MIL160_Exp27", 130, 75, 20, 0.15, 0.6e5, 3.0, 8.0, 0.44}},
  // measured: purity 81.18 (+5.88), recovery 100.00 (+4.70), energy 234.1 kWh/t (-0.284)
  {"MIL160_Exp36", {"Henrotin2024_MIL160_Exp27", 100, 40, 20, 0.3, 0.6e5, 7.0, 5.5, 0.31}},
};

}  // namespace

class Henrotin2024Test : public UserDataTest {
protected:
  void RunIsotherms(const std::string& ads) {
    const IsothermCase& ic = kIsotherms.at(ads);
    Simulation sim = Simulation::FromFile(DeckPath(ic.deck));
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

    validation::CaseReport report(kPaper, "Isotherms_" + ads);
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
    const double t_end = validation::CrossingTime(y, kEndFraction * kFeedCO2);
    ASSERT_TRUE(std::isfinite(t_end)) << name << ": the outlet never reaches " << kEndFraction << " of the feed";
    double integral = 0.0;
    for (size_t i = 1; i < y.t.size() && y.t[i - 1] < t_end; ++i) {
      const double t1 = std::min(y.t[i], t_end);
      const double y1 = y.t[i] <= t_end ? y.y[i] : validation::Interp(y, t_end);
      integral += 0.5 * ((kFeedCO2 - y.y[i - 1]) + (kFeedCO2 - y1)) * (t1 - y.t[i - 1]);
    }
    const double loading = kNm3h * integral / bc.mass;  // mol/kg = mmol/g
    const double t_front = validation::CrossingTime(y, 0.5 * kFeedCO2);
    double t_max = 0.0;
    for (double z : {0.05, 0.25})  // the immersion-sleeve thermocouples (Section 2.1)
      t_max = std::max(t_max, validation::MaxValue(ToSeries(sim.Series("temperature", {}, SeriesLocation::Position, z))));
    std::printf("\n[KPI] Henrotin 2024 %s | Eq. 7 loading %.4f mmol/g (to t = %.0f s) | front (y = 7.5 %%) %.1f s | "
                "peak T %.2f C\n\n", name.c_str(), loading, t_end, t_front, t_max - 273.15);

    validation::CaseReport report(kPaper, name);
    Check(report, "CO2 loading (Eq. 7)", loading, Ref(name, "CO2_loading"), bc.tol_loading, false,
          "integrated until the outlet reaches 99 % of the feed CO2");
    Check(report, "breakthrough time", t_front, Ref(name, "breakthrough_time"), kInf, true,
          "simulated: outlet y_CO2 = 7.5 % (half the feed); the paper does not define its level");
    Check(report, "peak temperature", t_max - 273.15, Ref(name, "max_temperature"), kInf, false,
          "simulated: the larger peak at 5 and 25 cm; the paper's thermocouple position is not stated");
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
