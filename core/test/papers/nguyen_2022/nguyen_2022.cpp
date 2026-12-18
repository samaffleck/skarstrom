// STL includes
#define _USE_MATH_DEFINES
#include <cmath>
#include <algorithm>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// AdSim includes
#include "../../../src/pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/equations/isotherm.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/equations/heat_transfer_model.h"

// GTest includes
#include <gtest/gtest.h>

#include "nguyen_2022.h"
#include "../../fixtures/validation_metrics.h"

namespace adsim {

  // ==========================================================================
  //  Nguyen, Lin, Shimizu & Rajendran (2022), "Separation of CO2 and N2 on a
  //  hydrophobic metal organic framework CALF-20", Chem. Eng. J. 442, 136263,
  //  doi:10.1016/j.cej.2022.136263.
  //  The six dynamic column breakthrough experiments of Fig. 4 (CO2/He,
  //  50 cm3/min) and Fig. 5 (CO2/N2, 100 cm3/min), each saved as an example
  //  deck. Every case is a prediction with the paper's parameters (Table 2,
  //  Table 3) and the conditions of the thesis's Table A2.1; nothing is fitted.
  //  Source of record: thesis Chapter 2 and the open SI (README).
  //  Compared with
  //    * the measured markers, re-digitised from the 300 dpi figures
  //      (core/data/nguyen_2022/Fig{4,5}/): outlet y_CO2 (NRMSE / feed y_CO2 and
  //      the front time at half the feed fraction), the thermocouple 1.82 cm
  //      from the outlet (RMSE and peak) and, in Fig. 5, the outlet y_N2 (RMSE);
  //    * the paper's own model curves (core/data/nguyen_2022/paper_model/),
  //      code to code: the y_CO2 NRMSE, the front time and the thermocouple
  //      (RMSE and peak) ("vs paper model");
  //    * the CO2 loading of each run's mass balance (thesis Table A2.1 = SI
  //      Table S1), against the isotherm at the feed conditions.
  //  README "Validation" has the results, the attribution and the open items.
  // ==========================================================================
  namespace {

    constexpr double kNotUsed = std::numeric_limits<double>::infinity();

    struct NguyenTolerances {
      double nrmse_co2, t50, t_rmse, t_peak, rmse_n2, model_nrmse, model_t50, model_t_rmse, model_t_peak, q_co2;
    };

    struct NguyenEntry {
      NguyenCase c;
      NguyenTolerances tol;
      std::string description;
    };

    const std::vector<NguyenEntry>& NguyenCases() {
      static const std::vector<NguyenEntry> cases = {
        // Tolerances: the measured error x 1.1, rounded up to two significant
        // figures, with floors of 0.002 (front times, loadings) and 0.2 K (peak
        // temperatures). The measured errors are in the
        // comment above each case, in the order of NguyenTolerances: y_CO2 NRMSE,
        // front, thermocouple RMSE [K], peak [K], y_N2 RMSE; then vs the paper's
        // model: y_CO2 NRMSE, front, thermocouple RMSE [K], peak [K]; then the
        // loading at the feed (README "Validation").
        // measured: 0.2391, 0.06032, 5.872, 3.673, -, 0.1038, 0.02236, 1.717, 1.784, 0.02207
        { { "Fig4_100pct", "Fig4", 100, 50, 22.4, 0.97, 7100.0, "Nguyen2022_Fig4_100pct", 2.945 },
          { 0.27, 0.067, 6.5, 4.1, kNotUsed, 0.12, 0.025, 1.9, 2.0, 0.025 },
          "pure CO2 (balance He)" },
        // measured: 0.09828, 0.04124, 3.838, 0.7071, -, 0.02259, 0.008153, 1.24, 0.1816, 0.02404
        { { "Fig4_70pct", "Fig4", 70, 50, 22.3, 0.97, 7100.0, "Nguyen2022_Fig4", 2.744 },
          { 0.11, 0.046, 4.3, 0.78, kNotUsed, 0.025, 0.009, 1.4, 0.2, 0.027 },
          "70 % CO2 in He" },
        // measured: 0.1733, 0.1263, 4.535, 0.6675, -, 0.04117, 0.02359, 1.053, 0.1014, 0.05235
        { { "Fig4_50pct", "Fig4", 50, 50, 22.4, 0.97, 7100.0, "Nguyen2022_Fig4_50pct", 2.510 },
          { 0.2, 0.14, 5.0, 0.74, kNotUsed, 0.046, 0.026, 1.2, 0.2, 0.058 },
          "50 % CO2 in He" },
        // measured: 0.09873, 0.04469, 3.857, 3.739, 0.09065, 0.1035, 0.02847, 5.699, 3.835, 0.01184
        { { "Fig5_30pct", "Fig5", 30, 100, 21.8, 0.98, 11800.0, "Nguyen2022_Fig5_30pct", 2.392 },
          { 0.11, 0.05, 4.3, 4.2, 0.1, 0.12, 0.032, 6.3, 4.3, 0.014 },
          "30 % CO2 in N2" },
        // measured: 0.1699, 0.08573, 2.033, 2.655, 0.04119, 0.09085, 0.01262, 3.476, 2.72, 0.02408
        { { "Fig5_15pct", "Fig5", 15, 100, 20.3, 0.97, 11800.0, "Nguyen2022_Fig5", 2.101 },
          { 0.19, 0.095, 2.3, 3.0, 0.046, 0.1, 0.014, 3.9, 3.0, 0.027 },
          "15 % CO2 in N2" },
        // measured: 0.08342, 0.08063, 1.127, 0.4269, 0.02627, 0.1387, 0.0245, 0.7191, 1.029, 0.01382
        { { "Fig5_5pct", "Fig5", 5, 100, 23.4, 0.97, 11800.0, "Nguyen2022_Fig5_5pct", 1.514 },
          { 0.092, 0.089, 1.3, 0.47, 0.029, 0.16, 0.027, 0.8, 1.2, 0.016 },
          "5 % CO2 in N2" },
      };
      return cases;
    }

    const NguyenEntry& NguyenEntryFor(const std::string& name) {
      for (const auto& e : NguyenCases())
        if (e.c.name == name) return e;
      throw std::invalid_argument("no Nguyen 2022 case " + name);
    }

    std::string Pct(int p) { return std::to_string(p) + "%"; }
  }

  class Nguyen2022Test : public Nguyen2022Fixture {
  public:
    void Run(const std::string& name) {
      const NguyenEntry& e = NguyenEntryFor(name);
      const NguyenCase& c = e.c;
      const std::string fig_label = c.fig == "Fig4" ? "Fig. 4" : "Fig. 5";
      data.info.title = "Nguyen 2022 - " + fig_label + ", " + e.description;
      data.info.description =
        "CO2 breakthrough on CALF-20 (Nguyen et al. 2022, " + fig_label + "): " + e.description + " fed at " +
        std::to_string(static_cast<int>(c.flow_ccm)) + " cm3/min into a column full of helium. The measured outlet "
        "composition and the thermocouple 1.82 cm from the outlet, re-digitised from the paper's figure, are bound to "
        "the deck (Experimental Data).";
      data.info.author = "Sam Affleck";
      SetUpNguyen2022(c);

      // Every measured curve of the figure is embedded; the case's own curves are
      // bound to what they measure.
      SaveExperimentalData("data/nguyen_2022/" + c.fig);
      for (auto& xy : data.exp_data_.GetAllData()) {
        ObservableBinding b;
        if (xy.name == "Y_CO2_" + Pct(c.percent)) {
          b.kind = ObservableKind::Component; b.variable = "mole_fraction"; b.component = "CarbonDioxide";
        } else if (xy.name == "Y_N2_" + Pct(c.percent)) {
          b.kind = ObservableKind::Component; b.variable = "mole_fraction"; b.component = "Nitrogen";
        } else if (xy.name == "T_CO2_" + Pct(c.percent)) {
          b.kind = ObservableKind::Bulk; b.variable = "temperature";
          b.location = ObservableLocation::Position; b.z = ThermocoupleZ();
        } else {
          continue;  // another feed of the same figure
        }
        xy.observable = b;
      }

      CoupledSolver solver{data};
      std::string error{};
      EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
      EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
      EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Moles are not conserved.";
      EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";
      SaveResultsAsExample(c.deck, solver);

      using namespace validation;
      CaseReport report("nguyen_2022", c.name);
      const double y = c.percent / 100.0;
      const std::string dir = "data/nguyen_2022/" + c.fig + "/";
      const std::string model_dir = "data/nguyen_2022/paper_model/" + c.fig + "/";
      const std::string src = fig_label + " (measured markers, re-digitised)";
      const std::string model_src = fig_label + " (paper's model curve, digitised)";
      const Series co2 = FaceMoleFraction(solver, "CarbonDioxide", 0, 0);

      report.CheckCurve("outlet y_CO2", co2, LoadSeriesCsv(dir + "Y_CO2_" + Pct(c.percent) + ".csv"), e.tol.nrmse_co2, "-", src, y);
      report.CheckCrossingTime("CO2 front time (y_CO2 = y_feed/2)", co2, LoadSeriesCsv(dir + "Y_CO2_" + Pct(c.percent) + ".csv"),
                               0.5 * y, e.tol.t50, src);
      const Series T = CellVariableAt(solver, VariableType::TEMPERATURE, ThermocoupleZ(), BedLength(), 30);
      report.CheckCurve("thermocouple T (1.82 cm from the outlet)", T, LoadSeriesCsv(dir + "T_CO2_" + Pct(c.percent) + ".csv"),
                        e.tol.t_rmse, "K", src);
      const Series T_meas = LoadSeriesCsv(dir + "T_CO2_" + Pct(c.percent) + ".csv");
      const Series T_model = LoadSeriesCsv(model_dir + "T_CO2_" + Pct(c.percent) + ".csv");
      const auto peak = [](const Series& s) { return *std::max_element(s.y.begin(), s.y.end()); };
      report.CheckAbs("thermocouple peak T", peak(T), RefValue{ peak(T_meas), "K", src, "highest digitised marker" },
                      e.tol.t_peak);
      if (c.fig == "Fig5")
        report.CheckCurve("outlet y_N2", FaceMoleFraction(solver, "Nitrogen", 0, 0),
                          LoadSeriesCsv(dir + "Y_N2_" + Pct(c.percent) + ".csv"), e.tol.rmse_n2, "-", src);

      report.CheckCurve("outlet y_CO2 vs paper model", co2, LoadSeriesCsv(model_dir + "Y_CO2_" + Pct(c.percent) + ".csv"),
                        e.tol.model_nrmse, "-", model_src, y);
      report.CheckCrossingTime("CO2 front time (y_CO2 = y_feed/2) vs paper model", co2,
                               LoadSeriesCsv(model_dir + "Y_CO2_" + Pct(c.percent) + ".csv"), 0.5 * y, e.tol.model_t50, model_src);

      report.CheckCurve("thermocouple T vs paper model", T, T_model, e.tol.model_t_rmse, "K", model_src);
      report.CheckAbs("thermocouple peak T vs paper model", peak(T), RefValue{ peak(T_model), "K", model_src, "" },
                      e.tol.model_t_peak);

      // Equilibrium CO2 loading at the feed (Table 3, Eq. 20) against the loading
      // that the run's mass balance gives (thesis Table A2.1 = SI Table S1).
      {
        const double R = 8.314462618, Tf = c.temperature_c + 273.15, cf = c.pressure_bar * 1e5 / (R * Tf);
        const double yc = y, yn = c.fig == "Fig5" ? 1.0 - y : 0.0;
        const double b_c = 5.519e-7 * std::exp(35.06e3 / (R * Tf)), d_c = 5.187e-8 * std::exp(28.95e3 / (R * Tf));
        const double b_n = 8.139e-7 * std::exp(17.96e3 / (R * Tf));
        const double q_iso = 2.387 * b_c * yc * cf / (1 + (b_c * yc + b_n * yn) * cf) +
                             3.271 * d_c * yc * cf / (1 + (d_c * yc + b_n * yn) * cf);
        report.CheckRel("CO2 loading at the feed (isotherm)", q_iso,
                        RefValue{ c.q_co2, "mol/kg", "thesis Table A2.1 (SI Table S1)", "measured by the run's mass balance" },
                        e.tol.q_co2);
      }

      Panel& y_panel = report.AddPanel("Outlet mole fraction", "Time [s]", "Mole fraction [-]");
      y_panel.Simulated("CO₂", co2)
        .Measured("CO₂", LoadSeriesCsv(dir + "Y_CO2_" + Pct(c.percent) + ".csv"))
        .PaperModel("CO₂", LoadSeriesCsv(model_dir + "Y_CO2_" + Pct(c.percent) + ".csv"));
      if (c.fig == "Fig5")
        y_panel.Simulated("N₂", FaceMoleFraction(solver, "Nitrogen", 0, 0))
          .Measured("N₂", LoadSeriesCsv(dir + "Y_N2_" + Pct(c.percent) + ".csv"));
      report.AddPanel("Thermocouple 1.82 cm from the outlet", "Time [s]", "Temperature [K]")
        .Simulated("T", T).Measured("T", T_meas).PaperModel("T", T_model);
    }
  };

  TEST_F(Nguyen2022Test, Fig4_100pct) { Run("Fig4_100pct"); }
  TEST_F(Nguyen2022Test, Fig4_70pct) { Run("Fig4_70pct"); }
  TEST_F(Nguyen2022Test, Fig4_50pct) { Run("Fig4_50pct"); }
  TEST_F(Nguyen2022Test, Fig5_30pct) { Run("Fig5_30pct"); }
  TEST_F(Nguyen2022Test, Fig5_15pct) { Run("Fig5_15pct"); }
  TEST_F(Nguyen2022Test, Fig5_5pct) { Run("Fig5_5pct"); }

} // namespace adsim
