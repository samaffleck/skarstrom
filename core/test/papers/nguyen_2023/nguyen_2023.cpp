// STL includes
#define _USE_MATH_DEFINES
#include <cmath>
#include <filesystem>

// AdSim includes
#include "../../../src/pch.h"
#include "adsim/solver/optimisation.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpis.h"
#include "adsim/math/constants.h"
#include "adsim/equations/isotherm.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/objects/compressor.h"
#include "adsim/equations/heat_transfer_model.h"

// GTest includes
#include <gtest/gtest.h>

#include "nguyen_2023.h"
#include "../../fixtures/validation_metrics.h"
#include <limits>
#include <map>

namespace adsim {

  // ==========================================================================
  //  Quantitative comparison with Table 2 of Nguyen, Shimizu & Rajendran,
  //  Chem. Eng. J. 452 (2023) 139550, doi:10.1016/j.cej.2022.139550:
  //    * experimental CO2 purity / recovery / productivity (validation), and
  //    * the paper's own detailed-model purity / recovery / productivity
  //      (code-to-code check).
  //  Productivity follows Sect. 2.3: mol CO2 recovered in the evacuation step
  //  per m3 of ADSORBENT per second; the adsorbent volume is m_ads / rho_p
  //  (= (1 - eps) A L of the deck). Energy (Table 2 "En") is not compared: the
  //  deck uses pressure boundary conditions, not a vacuum-pump model.
  //  Tolerances (abs. percentage points for Pu/Re, relative for Pr) are set from
  //  the measured error, rounded up; see kNguyen2023Tol below.
  // ==========================================================================
  namespace {
    struct Nguyen2023Tol {
      double pu_exp, re_exp, pr_exp, pu_model, re_model, pr_model;
      double p_rmse;  // [bar], pressure history vs SI Fig. S<n> (c); NaN = no figure (Exp. X)
    };
    constexpr double kNoFigure = std::numeric_limits<double>::quiet_NaN();  // the SI has no Fig. for Exp. X
    // Reset 2026-12 from the errors of the decks with the molar feed, the
    // check-valved vents and the gas held in the bed voids only (README
    // "Validation"). Each bound is the measured error plus 15 %, at least plus
    // 0.1 pp (purity, recovery), 0.005 (relative productivity) or 0.01 bar
    // (pressure RMSE), rounded up to two significant figures.
    const std::map<std::string, Nguyen2023Tol> kNguyen2023Tol = {
      // measured: 1.652 pp, 2.776 pp, 0.07126 rel | 0.6517 pp, 0.4245 pp, 0.04178 rel | P 0.1399 bar
      { "ExperimentI", { 1.9, 3.2, 0.082, 0.76, 0.53, 0.049, 0.17 } },
      // measured: 1.199 pp, 1.384 pp, 0.1049 rel | 0.2988 pp, 0.7842 pp, 0.1381 rel | P 0.2436 bar
      { "ExperimentII", { 1.4, 1.6, 0.13, 0.4, 0.91, 0.16, 0.29 } },
      // measured: 0.812 pp, 2.53 pp, 0.09827 rel | 0.912 pp, 0.9303 pp, 0.1513 rel | P 0.2862 bar
      { "ExperimentIII", { 0.94, 3, 0.12, 1.1, 1.1, 0.18, 0.33 } },
      // measured: 2.113 pp, 2.62 pp, 0.08545 rel | 1.113 pp, 0.8195 pp, 0.1586 rel | P 0.3418 bar
      { "ExperimentIV", { 2.5, 3.1, 0.099, 1.3, 0.95, 0.19, 0.4 } },
      // measured: 3.713 pp, 2.398 pp, 0.06857 rel | 0.913 pp, 1.198 pp, 0.1532 rel | P 0.37 bar
      { "ExperimentV", { 4.3, 2.8, 0.079, 1.1, 1.4, 0.18, 0.43 } },
      // measured: 0.7502 pp, 5.716 pp, 0.0775 rel | 0.2502 pp, 4.016 pp, 0.01161 rel | P 0.4334 bar
      { "ExperimentVI", { 0.87, 6.6, 0.09, 0.36, 4.7, 0.017, 0.5 } },
      // measured: 0.583 pp, 2.897 pp, 0.08107 rel | 1.783 pp, 3.197 pp, 0.08107 rel | P 0.1469 bar
      { "ExperimentVII", { 0.69, 3.4, 0.094, 2.1, 3.7, 0.094, 0.17 } },
      // measured: 2.335 pp, 4.102 pp, 0.128 rel | 3.235 pp, 2.002 pp, 0.0735 rel | P 0.2387 bar
      { "ExperimentVIII", { 2.7, 4.8, 0.15, 3.8, 2.4, 0.085, 0.28 } },
      // measured: 0.127 pp, 4.459 pp, 0.05625 rel | 2.757 pp, 3.359 pp, 0.0192 rel | P 0.1454 bar
      { "ExperimentIX", { 0.23, 5.2, 0.065, 3.2, 3.9, 0.025, 0.17 } },
      // measured: 1.577 pp, 3.846 pp, 0.028 rel | 1.577 pp, 2.646 pp, 0.1215 rel | P -
      { "ExperimentX", { 1.9, 4.5, 0.033, 1.9, 3.1, 0.14, kNoFigure } },
    };

    // Feed molar flow [mol/s]. Table 2 gives the interstitial feed velocity; the
    // rig meters the feed with a mass-flow controller (SI Figs. S1-S9 (d): the
    // adsorption flow is constant through the step, also while the column
    // pressure falls in the LPP donor step). The deck therefore feeds the moles
    // of that velocity at 1 bar and the feed temperature, eps = 0.4, A = pi/4 Di^2,
    // as a molar flow. Before this change the feed was the velocity itself, so its
    // moles fell with the column pressure.
    double FeedMolarFlow(double interstitial_vel, double temperature) {
      const double area = M_PI / 4.0 * 0.021 * 0.021;
      return 1.0e5 * interstitial_vel * 0.4 * area / (8.314462618 * temperature);
    }

    // SI Fig. S<n> (c): the measured column pressure over one cycle at CSS (Exp. I-IX;
    // the SI has no figure for Exp. X). core/data/nguyen_2023/README.md.
    const std::map<std::string, int> kPressureFigure = {
      { "I", 1 }, { "II", 2 }, { "III", 3 }, { "IV", 4 }, { "V", 5 },
      { "VI", 6 }, { "VII", 7 }, { "VIII", 8 }, { "IX", 9 } };

    std::string RomanOf(const std::string& experiment_name) {
      return experiment_name.substr(experiment_name.rfind('_') + 1);
    }

    std::string PressureDataDir(const std::string& experiment_name) {
      return "data/nguyen_2023/Exp_" + RomanOf(experiment_name);
    }

    // Bind the digitised pressure history to the deck (the top-end pressure of the
    // last logged cycle, in bar).
    void BindPressureData(UserData& data) {
      for (auto& xy : data.exp_data_.GetAllData()) {
        ObservableBinding b;
        b.kind = ObservableKind::Bulk;
        b.variable = "pressure";
        b.location = ObservableLocation::Top;
        b.y_unit = "bar";
        xy.observable = b;
      }
    }

    // The top-end (face) pressure over one cycle [bar], with the time from the
    // start of that cycle [s].
    validation::Series CyclePressure(const CoupledSolver& solver, int cycle, int n_steps) {
      validation::Series s;
      double t0 = std::numeric_limits<double>::quiet_NaN();
      for (int k = 0; k < n_steps; ++k) {
        const auto e = solver.GetLog().GetFaceVariable(cycle, k, VariableType::PRESSURE);
        for (size_t i = 0; i < e.times.size() && i < e.values.size(); ++i) {
          if (e.values[i].empty()) continue;
          if (std::isnan(t0)) t0 = e.times[i];
          s.t.push_back(e.times[i] - t0);
          s.y.push_back(e.values[i].back() / 1.0e5);
        }
      }
      return validation::MakeStrictlyIncreasing(s);
    }

    void ValidateNguyen2023(const std::string& experiment_name, const UserData& data,
                            const KPIParams& kpi, double purity, double recovery,
                            const CoupledSolver& solver, int cycle, int n_steps) {
      using namespace validation;
      // "Nguyen2023_Exp_VII" -> "ExperimentVII"
      const std::string id = "Experiment" + experiment_name.substr(experiment_name.rfind('_') + 1);
      const auto& tol = kNguyen2023Tol.at(id);
      const auto& log = kpi.eq_log_;
      const double t_cycle = log.sys_data.total_cycle_time;
      const double V_ads = 36.0e-3 / 570.0;  // m_ads / rho_p (Table 1)
      const double pr = CalculateComponentMolesInProduct(kpi) / (V_ads * t_cycle);

      CaseReport report("nguyen_2023", id);
      report.CheckAbs("CO2 purity vs experiment", purity, Reference("nguyen_2023", id, "CO2_purity_exp"), tol.pu_exp);
      report.CheckAbs("CO2 recovery vs experiment", recovery, Reference("nguyen_2023", id, "CO2_recovery_exp"), tol.re_exp);
      report.CheckRel("CO2 productivity vs experiment", pr, Reference("nguyen_2023", id, "CO2_productivity_exp"), tol.pr_exp);
      report.CheckAbs("CO2 purity vs paper model", purity, Reference("nguyen_2023", id, "CO2_purity_model"), tol.pu_model);
      report.CheckAbs("CO2 recovery vs paper model", recovery, Reference("nguyen_2023", id, "CO2_recovery_model"), tol.re_model);
      report.CheckRel("CO2 productivity vs paper model", pr, Reference("nguyen_2023", id, "CO2_productivity_model"), tol.pr_model);
      if (id == "ExperimentVII") {
        report.Info("CO2 purity vs repeat experiment VII.b", purity,
                    Reference("nguyen_2023", id, "CO2_purity_exp_b"), "abs_error", "repeat run of VII");
        report.Info("CO2 recovery vs repeat experiment VII.b", recovery,
                    Reference("nguyen_2023", id, "CO2_recovery_exp_b"), "abs_error", "repeat run of VII");
      }
      // Pressure history vs SI Fig. S<n> (c). The deck's step times are those of
      // the earlier deck (from Table 2, not re-checked here: the main text was not
      // read), so the RMSE includes their timing offsets (README).
      const auto fig = kPressureFigure.find(RomanOf(experiment_name));
      if (fig != kPressureFigure.end()) {
        const std::string n = std::to_string(fig->second);
        const Series measured = LoadSeriesCsv(PressureDataDir(experiment_name) + "/pressure_FigS" + n + "c.csv");
        const Series sim = CyclePressure(solver, cycle, n_steps);
        report.CheckCurve("column pressure over the CSS cycle", sim, measured, tol.p_rmse, "bar",
                          "SI Fig. S" + n + "(c) (measured markers, digitised)");
        report.AddPanel("Column pressure over the CSS cycle (SI Fig. S" + n + "c)", "Time [s]", "Pressure [bar]")
          .Simulated("P (top)", sim).Measured("P", measured);
      }
      (void)data;
    }

  } // namespace

  // Helper function to set up and run Nguyen 2023 experiment cycle
  void RunNguyen2023Experiment(
    Nguyen2023Test& test_fixture,
    const std::string& experiment_name, 
    const std::string& title,
    const std::string& description,
    double feed_time,
    double interstitial_feed_vel,
    double bd_pressure
  ) {
    test_fixture.data.info.title = title;
    test_fixture.data.info.description = description;
    test_fixture.data.info.author = "Sam Affleck";
    
    const std::string CO2 = "CarbonDioxide";
    const std::string N2 = "Nitrogen";
    
    test_fixture.SetUpNguyen2023(0.0);  // gas in the bed voids only (SI Table S2)

    // Cycle times
    // Paper terminates blowdown with a pressure trigger at P_I, using an exponential
    // decay P = P_H * exp(-lambda_BD * t) with lambda_BD = 0.153 /s (Table 1). The
    // trigger duration therefore depends on P_I: t = ln(P_H / P_I) / lambda_BD, rather
    // than a fixed 25 s. Match that so the blowdown is P_I-dependent like the paper's.
    const double lambda_bd = 0.153;                                  // [1/s], Table 1
    const double P_high = 1.0e5;                                     // [Pa]
    const double blowdown_time = std::log(P_high / bd_pressure) / lambda_bd; // [s]
    const double evac_time = 70; // [s]
    const double press_time = 29; // [s]

    const std::string feed = "Feed";
    const std::string blowdown = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press = "Pressurisation";

    test_fixture.AddStep(feed, feed_time);
    test_fixture.AddStep(blowdown, blowdown_time);
    test_fixture.AddStep(evacuation, evac_time);
    test_fixture.AddStep(press, press_time);

    // Feed temperature: not stated in the paper or SI text; 293 K assumed (same
    // as the assumed ambient / initial temperature, see nguyen_2023.h).
    const double feed_temp = 293;
    const double ambient_pressure = 1.0e5;
    const double evac_pressure = 0.031e5;
    const std::unordered_map<std::string, double> inlet_mf = {
      {CO2, 0.15 },
      {N2, 0.85 }
    };

    // FEED STEP
    Step& step_feed = test_fixture.data.cycle.GetStep(feed);
    auto feed_inlet_stream = test_fixture.CreateNoValveInletStream(
      test_fixture.CreateMolarFlowBC(FeedMolarFlow(interstitial_feed_vel, feed_temp)),
      inlet_mf,
      feed_temp
    );
    feed_inlet_stream->name_ = "Feed inlet";
    
    auto feed_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed_flow_bc->direction_ = BoundaryDirection::INLET;
    feed_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed_flow_bc->streams_.push_back(std::move(feed_inlet_stream));
    step_feed.bottom_boundary_condition_ = std::move(feed_flow_bc);

    auto feed_pressure_out = std::make_unique<PressureBoundaryCondition>();
    feed_pressure_out->direction_ = BoundaryDirection::OUTLET;
    feed_pressure_out->location_ = BoundaryLocation::TOP;
    feed_pressure_out->pressure_ = test_fixture.CreateConstantBoundaryValue(ambient_pressure);
    feed_pressure_out->mole_fraction_[CO2] = 0.0;
    feed_pressure_out->mole_fraction_[N2] = 1.0;
    step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

    // PRESSURISATION
    auto rep_stream = test_fixture.CreatePressureInletBoundary(
      test_fixture.CreateLinearBoundaryValue(evac_pressure, ambient_pressure, press_time),
      inlet_mf,
      feed_temp
    );
    rep_stream->location_ = BoundaryLocation::BOTTOM;
    rep_stream->direction_ = BoundaryDirection::INLET;

    // BLOWDOWN
    Step& step_blowdown = test_fixture.data.cycle.GetStep(blowdown);
    auto blowdown_pressure = std::make_unique<PressureBoundaryCondition>();
    blowdown_pressure->direction_ = BoundaryDirection::OUTLET;
    blowdown_pressure->location_ = BoundaryLocation::TOP;
    blowdown_pressure->pressure_ = test_fixture.CreateExponentialBoundaryValue(bd_pressure, blowdown_time);
    blowdown_pressure->mole_fraction_[CO2] = 0.0;
    blowdown_pressure->mole_fraction_[N2] = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(blowdown_pressure);
    
    auto blowdown_closed = std::make_unique<ClosedBoundaryCondition>();
    blowdown_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(blowdown_closed);

    // EVACUATION
    Step& step_evac = test_fixture.data.cycle.GetStep(evacuation);
    auto evac_closed_top = std::make_unique<ClosedBoundaryCondition>();
    evac_closed_top->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed_top);
    
    auto evac_pressure_bc = std::make_unique<PressureBoundaryCondition>();
    evac_pressure_bc->direction_ = BoundaryDirection::OUTLET;
    evac_pressure_bc->location_ = BoundaryLocation::BOTTOM;
    evac_pressure_bc->pressure_ = test_fixture.CreateExponentialBoundaryValue(evac_pressure, evac_time);
    evac_pressure_bc->mole_fraction_[CO2] = 0.0;
    evac_pressure_bc->mole_fraction_[N2] = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure_bc);
    
    // PRESSURISATION
    Step& step_press = test_fixture.data.cycle.GetStep(press);
    step_press.bottom_boundary_condition_ = std::move(rep_stream);

    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::TOP;
    step_press.top_boundary_condition_ = std::move(press_closed);

    // CONFIGURE CYCLE
    // Run to cyclic steady state (paper's mass-balance criterion), minimum 5 cycles.
    test_fixture.ConfigureCycle(250); // hard cap on cycle count
    test_fixture.data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    test_fixture.data.settings.css.min_cycles_ = 5;

    // KPI: Feed(0)@Bottom, Product: Evacuation(2)@Bottom, Product component: CO2(0)
    test_fixture.ConfigureKPI(0, {0, 3}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {2}, {BoundaryLocation::BOTTOM});

    test_fixture.data.settings.max_step = 2.0;

    CoupledSolver solver{test_fixture.data};

    std::string error{};
    EXPECT_TRUE(test_fixture.data.PerformChecks(error)) << "System checks failed: " << error;

    bool verbose = false;
    int retval = solver.IntegrateCycle(test_fixture.data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";

    EXPECT_TRUE(test_fixture.IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(test_fixture.IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(test_fixture.IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    // --- CO2 purity/recovery at cyclic steady state (vs Nguyen 2023 Table 2) ---
    // Basic four-step cycle: Feed(0), Blowdown(1), Evacuation(2), Pressurisation(3).
    // CO2 product leaves at the BOTTOM during Evacuation; CO2 is fed at the BOTTOM
    // during both Feed and Pressurisation. Evaluate at the last (CSS) cycle.
    {
      const EquationLog& eq_log = solver.GetLog();
      const BoundaryLog& b_log = solver.GetBoundaryLog();
      const auto& cyc = eq_log.sys_data.cycle_index_set_;
      int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
      KPIParams kpi(eq_log, b_log);
      kpi.product_comp_ = "CarbonDioxide";
      kpi.cycle_index_ = last_cycle;
      kpi.feed_endpoints = KpiEndpointsForFaces(test_fixture.data.cycle,
        { { 0, BoundaryLocation::BOTTOM }, { 3, BoundaryLocation::BOTTOM } });
      kpi.product_endpoints = KpiEndpointsForFaces(test_fixture.data.cycle,
        { { 2, BoundaryLocation::BOTTOM } });
      double purity = CalculatePurity(kpi) * 100.0;
      double recovery = CalculateRecovery(kpi) * 100.0;
      std::cout << "\n[KPI] " << title << " | cycles run = " << (last_cycle + 1)
                << " | CO2 purity = " << purity << " % | CO2 recovery = " << recovery << " %\n" << std::endl;
      ValidateNguyen2023(experiment_name, test_fixture.data, kpi, purity, recovery, solver, last_cycle,
                         static_cast<int>(test_fixture.data.cycle.step_list_.size()));
    }

    // The digitised pressure history (SI Fig. S<n> (c)) goes with the deck.
    if (kPressureFigure.count(RomanOf(experiment_name))) {
      test_fixture.SaveExperimentalData(PressureDataDir(experiment_name));
      BindPressureData(test_fixture.data);
    }
    test_fixture.SaveResultsAsExample(experiment_name, solver);
  }

  // Helper function to set up and run Nguyen 2023 4 step LPP
  void RunNguyen2023LPP(
    Nguyen2023Test& test_fixture,
    const std::string& experiment_name, 
    const std::string& title,
    const std::string& description,
    double feed_time,
    double interstitial_feed_vel,
    double bd_p,
    double evac_p
  ) {
    test_fixture.data.info.title = title;
    test_fixture.data.info.description = description;
    test_fixture.data.info.author = "Sam Affleck";
    
    const std::string CO2 = "CarbonDioxide";
    const std::string N2 = "Nitrogen";
    
    test_fixture.SetUpNguyen2023(0.0);  // gas in the bed voids only (SI Table S2)

    const double press_time = 50; // [s]
    const double feed1_time = press_time; // [s]
    const double feed2_time = feed_time - feed1_time; // [s]
    const double blowdown_time = 60; // [s]
    const double evac_time = 40; // [s]

    const std::string feed1 = "Feed 1";
    const std::string feed2 = "Feed 2";
    const std::string blowdown = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press = "Pressurisation";

    test_fixture.AddStep(feed1, feed1_time);
    test_fixture.AddStep(feed2, feed2_time);
    test_fixture.AddStep(blowdown, blowdown_time);
    test_fixture.AddStep(evacuation, evac_time);
    test_fixture.AddStep(press, press_time);

    // FEED1 STEP
    const double feed_temp = 293;
    const double ambient_pressure = 1.0e5;
    const double ambient_valve_cv = 10.0;
    const std::unordered_map<std::string, double> inlet_mf = {
      {CO2, 0.15 },
      {N2, 0.85 }
    };

    // Step 1: Feed 1
    Step& step_feed1 = test_fixture.data.cycle.GetStep(feed1);
    auto feed1_inlet_stream = test_fixture.CreateNoValveInletStream(
      test_fixture.CreateMolarFlowBC(FeedMolarFlow(interstitial_feed_vel, feed_temp)),
      inlet_mf,
      feed_temp
    );
    feed1_inlet_stream->name_ = "Feed 1 inlet";
    
    auto feed1_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed1_flow_bc->direction_ = BoundaryDirection::INLET;
    feed1_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed1_flow_bc->streams_.push_back(std::move(feed1_inlet_stream));
    step_feed1.bottom_boundary_condition_ = std::move(feed1_flow_bc);
    
    auto feed1_ambient_stream = test_fixture.CreateValveOutletStream(
      test_fixture.CreateConstantBoundaryValue(ambient_pressure),
      ambient_valve_cv
    );
    feed1_ambient_stream->name_ = "Feed 1 ambient Stream";
    // The vent only lets gas out (check valve). Without it the vent back-fed
    // ambient N2 into the top of the column whenever the light-product draw took
    // more gas than the feed pushed through: at CSS of Exp. VII it supplied
    // 5.9 mmol of the 11.9 mmol LPP gas per cycle, gas that the rig cannot give
    // (its column pressure falls in the LPP donor step instead, SI Figs. S7-S9 (c)).
    // That N2 kept the top of the bed clean and was the main cause of the
    // 6-8 pp recovery excess of Exp. VI-X (README "LPP over-recovery").
    feed1_ambient_stream->check_valve_ = true;
    feed1_ambient_stream->mole_fraction[CO2] = 0.0;
    feed1_ambient_stream->mole_fraction[N2] = 1.0;
    
    auto feed1_LPP_stream = test_fixture.CreateNoValveOutletStream(
      test_fixture.CreateVelocityBC(0.0)
    );
    feed1_LPP_stream->name_ = "LPP Stream";

    // FEED 2 STEP
    Step& step_feed2 = test_fixture.data.cycle.GetStep(feed2);
    auto feed2_inlet_stream = test_fixture.CreateNoValveInletStream(
      test_fixture.CreateMolarFlowBC(FeedMolarFlow(interstitial_feed_vel, feed_temp)),
      inlet_mf,
      feed_temp
    );
    feed2_inlet_stream->name_ = "Feed 2 inlet";
    
    auto feed2_flow_bc_in = std::make_unique<FlowBoundaryCondition>();
    feed2_flow_bc_in->direction_ = BoundaryDirection::INLET;
    feed2_flow_bc_in->location_ = BoundaryLocation::BOTTOM;
    feed2_flow_bc_in->streams_.push_back(std::move(feed2_inlet_stream));
    step_feed2.bottom_boundary_condition_ = std::move(feed2_flow_bc_in);

    auto feed2_ambient_stream = test_fixture.CreateValveOutletStream(
      test_fixture.CreateConstantBoundaryValue(ambient_pressure),
      ambient_valve_cv
    );
    feed2_ambient_stream->name_ = "Feed 2 ambient Stream";
    feed2_ambient_stream->check_valve_ = true;  // vent: outflow only, as Feed 1's
    feed2_ambient_stream->mole_fraction[CO2] = 0.0;
    feed2_ambient_stream->mole_fraction[N2] = 1.0;
    
    auto feed2_flow_bc_out = std::make_unique<FlowBoundaryCondition>();
    feed2_flow_bc_out->direction_ = BoundaryDirection::OUTLET;
    feed2_flow_bc_out->location_ = BoundaryLocation::TOP;
    feed2_flow_bc_out->streams_.push_back(std::move(feed2_ambient_stream));
    step_feed2.top_boundary_condition_ = std::move(feed2_flow_bc_out);

    // ==== PRESSURISATION ====
    auto rep_stream = test_fixture.CreatePressureInletBoundary(
      test_fixture.CreateLinearBoundaryValue(evac_p, ambient_pressure, press_time),
      { 
        { CO2, 0.0 },
        { N2, 1.0 } 
      },
      293.0
    );
    rep_stream->location_ = BoundaryLocation::TOP;
    rep_stream->direction_ = BoundaryDirection::INLET;

    // Light-product pressurisation: the pressurisation step (receiver, top inlet,
    // linear ramp from P_L to 1 bar) is connected to the "LPP Stream" of Feed 1
    // (donor, top outlet). The engine replays the receiver's logged molar flow as
    // the donor's draw and gives the receiver the donor's logged top composition
    // and temperature (docs/connecting-beds.md); at CSS the moles balance. The
    // donor draw comes from the column alone, because the vent has a check valve.
    auto endA = MakeEndpoint(test_fixture.data.cycle.GetStep(press), *rep_stream);
    auto endB = MakeEndpoint(test_fixture.data.cycle.GetStep(feed1), *feed1_LPP_stream);
    MakeMutualConnection(endA, endB);

    auto feed1_flow_bc_out = std::make_unique<FlowBoundaryCondition>();
    feed1_flow_bc_out->direction_ = BoundaryDirection::OUTLET;
    feed1_flow_bc_out->location_ = BoundaryLocation::TOP;
    feed1_flow_bc_out->streams_.push_back(std::move(feed1_ambient_stream));
    feed1_flow_bc_out->streams_.push_back(std::move(feed1_LPP_stream));
    step_feed1.top_boundary_condition_ = std::move(feed1_flow_bc_out);

    // BLOWDOWN
    Step& step_blowdown = test_fixture.data.cycle.GetStep(blowdown);
    auto blowdown_pressure = std::make_unique<PressureBoundaryCondition>();
    blowdown_pressure->direction_ = BoundaryDirection::OUTLET;
    blowdown_pressure->location_ = BoundaryLocation::TOP;
    blowdown_pressure->pressure_ = test_fixture.CreateExponentialBoundaryValue(bd_p, blowdown_time);
    blowdown_pressure->mole_fraction_[CO2] = 0.0;
    blowdown_pressure->mole_fraction_[N2] = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(blowdown_pressure);
    
    auto blowdown_closed = std::make_unique<ClosedBoundaryCondition>();
    blowdown_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(blowdown_closed);

    // EVACUATION
    Step& step_evac = test_fixture.data.cycle.GetStep(evacuation);
    auto evac_closed_top = std::make_unique<ClosedBoundaryCondition>();
    evac_closed_top->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed_top);
    
    auto evac_pressure = std::make_unique<PressureBoundaryCondition>();
    evac_pressure->direction_ = BoundaryDirection::OUTLET;
    evac_pressure->location_ = BoundaryLocation::BOTTOM;
    evac_pressure->pressure_ = test_fixture.CreateExponentialBoundaryValue(evac_p, evac_time);
    evac_pressure->mole_fraction_[CO2] = 0.0;
    evac_pressure->mole_fraction_[N2] = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure);
    
    // PRESSURISATION
    Step& step_press = test_fixture.data.cycle.GetStep(press);
    step_press.top_boundary_condition_ = std::move(rep_stream);

    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::BOTTOM;
    step_press.bottom_boundary_condition_ = std::move(press_closed);

    // CONFIGURE CYCLE
    // Run to cyclic steady state (paper's mass-balance criterion), minimum 5 cycles.
    // From the feed-loaded start the CSS rule stops after 73 (VI), 183 (VII),
    // 216 (VIII), 351 (IX) and 422 (X) cycles with WENO on 80 cells; the cap is
    // about 30 % above that. With the vents that back-fed ambient N2 (before
    // 2026-12), IX and X needed 1166 and 1558 cycles (README.md).
    const std::map<std::string, int> kCap = {
      { "VI", 95 }, { "VII", 240 }, { "VIII", 280 }, { "IX", 460 }, { "X", 550 } };
    test_fixture.ConfigureCycle(kCap.at(experiment_name.substr(experiment_name.rfind('_') + 1)));
    test_fixture.data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    test_fixture.data.settings.css.min_cycles_ = 5;

    // KPI: CO2 fed in Feed1(0), Feed2(1) @ bottom; product = Evacuation(3) @ bottom. The
    // light-product pressurisation stream is N2-rich gas moving within the cycle, not CO2
    // product, so it is not a KPI endpoint.
    test_fixture.ConfigureKPI(0, {0, 1}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {3}, {BoundaryLocation::BOTTOM});

    test_fixture.data.settings.max_step = 2.0;

    CoupledSolver solver{test_fixture.data};

    std::string error{};
    EXPECT_TRUE(test_fixture.data.PerformChecks(error)) << "System checks failed: " << error;

    bool verbose = false;
    int retval = solver.IntegrateCycle(test_fixture.data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";

    EXPECT_TRUE(test_fixture.IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(test_fixture.IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(test_fixture.IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    // --- CO2 purity/recovery at cyclic steady state (vs Nguyen 2023 Table 2) ---
    // LPP cycle: Feed1(0), Feed2(1), Blowdown(2), Evacuation(3), Pressurisation(4).
    // CO2 product leaves at the BOTTOM during Evacuation; CO2 is fed at the BOTTOM
    // during both feed steps. LPP repressurisation uses light product, not feed.
    {
      const EquationLog& eq_log = solver.GetLog();
      const BoundaryLog& b_log = solver.GetBoundaryLog();
      const auto& cyc = eq_log.sys_data.cycle_index_set_;
      int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
      KPIParams kpi(eq_log, b_log);
      kpi.product_comp_ = "CarbonDioxide";
      kpi.cycle_index_ = last_cycle;
      kpi.feed_endpoints = KpiEndpointsForFaces(test_fixture.data.cycle,
        { { 0, BoundaryLocation::BOTTOM }, { 1, BoundaryLocation::BOTTOM } });
      kpi.product_endpoints = KpiEndpointsForFaces(test_fixture.data.cycle,
        { { 3, BoundaryLocation::BOTTOM } });
      // Validation KPIs follow the papers: purity of the evacuation product, recovery
      // = CO2 in that product / CO2 fed in the feed steps (the deck's KPI config is the same).
      double purity = CalculatePurity(kpi) * 100.0;
      double recovery = CalculateRecovery(kpi) * 100.0;
      std::cout << "\n[KPI] " << title << " | cycles run = " << (last_cycle + 1)
                << " | CO2 purity = " << purity << " % | CO2 recovery = " << recovery << " %\n" << std::endl;
      ValidateNguyen2023(experiment_name, test_fixture.data, kpi, purity, recovery, solver, last_cycle,
                         static_cast<int>(test_fixture.data.cycle.step_list_.size()));
    }

    // The digitised pressure history (SI Fig. S<n> (c)) goes with the deck.
    if (kPressureFigure.count(RomanOf(experiment_name))) {
      test_fixture.SaveExperimentalData(PressureDataDir(experiment_name));
      BindPressureData(test_fixture.data);
    }
    test_fixture.SaveResultsAsExample(experiment_name, solver);
  }
  TEST_F(Nguyen2023Test, ExperimentI) {
    RunNguyen2023Experiment(*this,
      "Nguyen2023_Exp_I",
      "Nguyen 2023 - Experiment I.",
      "Basic four-step cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment I in the paper.",
      176,    // feed_time [s]
      0.093,  // interstitial_feed_vel
      0.119e5 // bd_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentII) {
    RunNguyen2023Experiment(*this,
      "Nguyen2023_Exp_II",
      "Nguyen 2023 - Experiment II.",
      "Basic four-step cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment II in the paper.",
      174,    // feed_time [s]
      0.065,  // interstitial_feed_vel
      0.148e5 // bd_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentIII) {
    RunNguyen2023Experiment(*this,
      "Nguyen2023_Exp_III",
      "Nguyen 2023 - Experiment III.",
      "Basic four-step cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment III in the paper.",
      174,    // feed_time [s]
      0.058,  // interstitial_feed_vel
      0.189e5 // bd_pressure [Pa]
    );
  }
  
  TEST_F(Nguyen2023Test, ExperimentIV) {
    RunNguyen2023Experiment(*this,
      "Nguyen2023_Exp_IV",
      "Nguyen 2023 - Experiment IV.",
      "Basic four-step cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment IV in the paper.",
      174,    // feed_time [s]
      0.055,  // interstitial_feed_vel
      0.233e5 // bd_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentV) {
    RunNguyen2023Experiment(*this,
      "Nguyen2023_Exp_V",
      "Nguyen 2023 - Experiment V.",
      "Basic four-step cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment V in the paper.",
      174,    // feed_time [s]
      0.046,  // interstitial_feed_vel
      0.263e5 // bd_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentVI) {
    RunNguyen2023LPP(*this,
      "Nguyen2023_Exp_VI",
      "Nguyen 2023 - Experiment VI.",
      "Four-step LPP cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment VI in the paper.",
      193,    // feed_time [s]
      0.041,  // interstitial_feed_vel
      0.063e5, // bd_pressure [Pa]
      0.031e5 // evac_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentVII) {
    RunNguyen2023LPP(*this,
      "Nguyen2023_Exp_VII",
      "Nguyen 2023 - Experiment VII.",
      "Four-step LPP cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment VII in the paper.",
      157,    // feed_time [s]
      0.024,  // interstitial_feed_vel
      0.046e5, // bd_pressure [Pa]
      0.031e5 // evac_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentVIII) {
    RunNguyen2023LPP(*this,
      "Nguyen2023_Exp_VIII",
      "Nguyen 2023 - Experiment VIII.",
      "Four-step LPP cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment VIII in the paper.",
      162,    // feed_time [s]
      0.023,  // interstitial_feed_vel
      0.060e5, // bd_pressure [Pa]
      0.034e5 // evac_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentIX) {
    RunNguyen2023LPP(*this,
      "Nguyen2023_Exp_IX",
      "Nguyen 2023 - Experiment IX.",
      "Four-step LPP cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment IX in the paper.",
      156,    // feed_time [s]
      0.021,  // interstitial_feed_vel
      0.066e5, // bd_pressure [Pa]
      0.031e5 // evac_pressure [Pa]
    );
  }

  TEST_F(Nguyen2023Test, ExperimentX) {
    RunNguyen2023LPP(*this,
      "Nguyen2023_Exp_X",
      "Nguyen 2023 - Experiment X.",
      "Four-step LPP cycle for a binary CO2/N2 VPSA cycle using CALF-20 taken from https://doi.org/10.1016/j.cej.2022.139550. This configuration corresponds to experiment X in the paper.",
      156,    // feed_time [s]
      0.022,  // interstitial_feed_vel
      0.080e5, // bd_pressure [Pa]
      0.031e5 // evac_pressure [Pa]
    );
  }

} // namespace adsim
