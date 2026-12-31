// STL includes
#define _USE_MATH_DEFINES
#include <cctype>
#include <cmath>
#include <filesystem>
#include <cstdlib>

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

// Paper-specific fixture + setup (Perez et al. 2019)
#include "perez_2019.h"
#include "../../fixtures/validation_metrics.h"
#include <limits>
#include <map>

namespace adsim {

  // ==========================================================================
  //  Quantitative comparison with Table 3 of Estupinan Perez, Sarkar &
  //  Rajendran, Sep. Purif. Technol. 224 (2019) 553-563,
  //  doi:10.1016/j.seppur.2019.05.039: CO2 purity / recovery at CSS against
  //  the experiment (validation) and the paper's own model (code-to-code).
  //  Absolute error in percentage points; tolerances from the measured error,
  //  rounded up (kPerezTol).
  // ==========================================================================
  namespace {
    struct PerezTol { double pu_exp, re_exp, pu_model, re_model; };
    const std::map<std::string, PerezTol> kPerezTol = {
      // Decks on the paper's model forms (WP10 audit, 2026-10-31): two-term
      // evacuation exponential, wall ends at T_a, Blake-Kozeny / Ergun,
      // capacity-factor LDF. Measured at the CSS of the state-test rule, with WENO on 80 cells (grid-converged; README.md "Grid" has the upwind
      // 30-cell errors these bounds were set from before). Gas held in the bed
      // voids only, as in SI Eqs. S1, S2, S6 (README.md "Gas holdup").
      // Re-measured 2026-12-05 from the rig's N2-saturated start with the
      // measured adsorption pressures (95.3 kPa 4-step, 98.6 kPa LPP; README
      // "Cycle profiles"; before: feed-loaded at 100 kPa, 2026-12-02 at 298 K);
      // bounds = the larger of measured x 1.1 and measured + 0.1 pp, rounded up
      // (headroom for platform differences at CSS).
      { "ConfigA", { 0.42, 1.1, 0.19, 0.47 } },  // measured 0.320, 0.935, 0.080, 0.365 pp
      { "ConfigB", { 0.75, 0.58, 1.8, 3.1 } },  // measured 0.647, 0.473, 1.547, 2.773 pp
      { "ConfigC1", { 0.16, 3.6, 5.2, 7.6 } },  // measured 0.054, 3.222, 4.646, 6.822 pp
      { "ConfigD1", { 3.1, 2.8, 2.0, 2.1 } },  // measured 2.793, 2.520, 1.793, 1.820 pp
      { "ConfigE", { 0.8, 1.3, 2.9, 2.0 } },  // measured 0.695, 1.177, 2.595, 1.777 pp
      { "ConfigF", { 0.35, 0.66, 2.2, 1.8 } },  // measured 0.242, 0.554, 1.958, 1.554 pp
    };

    // Evacuation-profile split (weight of the slow term) used by the decks: 0.5.
    // For the attribution study (README.md "Attribution runs after the holdup
    // change") the environment variable ADSIM_PEREZ_EVAC_WEIGHT overrides it for
    // one run; such a run prints an [ATTRIB] line and neither asserts the
    // tolerances below nor re-saves a deck. Unset, nothing changes.
    constexpr double kDefaultEvacuationWeight = 0.5;
    double EvacuationWeight() {
      if (const char* v = std::getenv("ADSIM_PEREZ_EVAC_WEIGHT")) return std::atof(v);
      return kDefaultEvacuationWeight;
    }
    bool EvacuationWeightOverridden() {
      return std::getenv("ADSIM_PEREZ_EVAC_WEIGHT") != nullptr;
    }

    // The paper-protocol re-run (ReportPaperProtocol) prints and asserts
    // nothing, and costs a second run of the deck from its start. It runs
    // only with ADSIM_PEREZ_PAPER_PROTOCOL set (README.md "Paper protocol").
    bool PaperProtocolRequested() {
      return std::getenv("ADSIM_PEREZ_PAPER_PROTOCOL") != nullptr;
    }

    // One line per run for scripts/perez_attribution.py: split, case, CSS cycle
    // count, purity / recovery (%), mass productivity [kg CO2/(kg ads h)] and the
    // specific energy [MJ/kg CO2] (nan where the deck has no pump or compressor).
    void PrintAttribution(const std::string& id, const KPIParams& kpi, int cycles, double purity,
                          double recovery) {
      if (!EvacuationWeightOverridden()) return;
      bool pd = true, ed = true;
      const double prod = CalculateProductivityMass(kpi, &pd) * 3600.0;
      const double energy = CalculateSpecificEnergyConsumption(kpi, &ed) * 1e-6;
      std::cout << "[ATTRIB] split=" << EvacuationWeight() << " case=" << id << " cycles=" << cycles
                << " purity=" << purity << " recovery=" << recovery << " productivity="
                << (pd ? prod : std::nan("")) << " energy=" << (ed ? energy : std::nan(""))
                << std::endl;
    }

    // ---- Cycle profiles against the measured symbols of Figs. 6 (C1) and 7 (D1)
    // (core/data/perez_2019/README.md). The decks start, as the experiments did,
    // from a bed full of N2, so the whole purity and thermocouple histories are
    // compared.
    struct PerezProfileSpec {
      std::string fig;               // "Fig. 6" or "Fig. 7"
      std::string dir;               // e.g. "data/perez_2019/C1/fig6"
      std::vector<int> cycle_order;  // the deck's steps in the order of Fig. 6c / 7c
      std::vector<int> feed_steps;   // adsorption (product end), in order
      int blowdown_step;             // product end
      int evacuation_step;           // feed end
      // Regression bounds (measured error rounded up): pressure RMSE [kPa],
      // outlet y_CO2 NRMSE of adsorption + blowdown and of evacuation (by the
      // feed y), outlet-flow NRMSE (by the feed flow), thermocouple RMSE [K].
      double tol_p, tol_y_ab, tol_y_ev, tol_flow, tol_T;
    };

    validation::Series Shifted(validation::Series s, double offset) {
      if (s.t.empty()) return s;
      const double t0 = s.t.front();
      for (double& t : s.t) t = t - t0 + offset;
      return s;
    }

    void Append(validation::Series& a, const validation::Series& b) {
      for (size_t i = 0; i < b.t.size(); ++i) {
        if (!a.t.empty() && b.t[i] <= a.t.back()) continue;
        a.t.push_back(b.t[i]);
        a.y.push_back(b.y[i]);
      }
    }

    // Outlet molar flow [mol/s] of one face as L/min at 1 bar and 25 C (the
    // paper prints "LPM" without a reference state; an assumption).
    validation::Series OutletFlowLpm(const CoupledSolver& solver, int cycle, int step, bool top) {
      validation::Series s = validation::FaceVariable(solver, VariableType::MOLAR_FLOW_RATE, cycle, step, top);
      const double lpm_per_mol_s = 8.314462618 * 298.15 / 1e5 * 1000.0 * 60.0;
      for (double& v : s.y) v = std::abs(v) * lpm_per_mol_s;
      return s;
    }

    // The thermocouple traces of Figs. 6b / 7b cover the whole run. They are
    // taken from the log after each step (CoupledSolver's progress callback),
    // so the log keeps only the last cycle. Keeping every cycle in the log
    // instead (max_cycles_to_keep 1000) took 12 GB for D1 and 6 GB for C1.
    struct ThermocoupleTraces {
      std::vector<std::pair<std::string, double>> probes{{"T1", 0.08}, {"T2", 0.15}, {"T3", 0.27}};  // name, z [m]
      std::vector<validation::Series> T{3};  // [K], over the whole run

      void Attach(CoupledSolver& solver, const UserData& data) {
        solver.SetProgressCallback([this, &solver, &data](int cycle, int step, int, int) {
          const auto& layer = data.bed.layers_.layers_.front();
          for (size_t i = 0; i < probes.size(); ++i)
            Append(T[i], validation::CellVariableAt(solver, VariableType::TEMPERATURE, probes[i].second,
                                                    layer.domain_.length, layer.domain_.n_cells, cycle, step));
        });
      }
    };

    void RecordPerezProfiles(const CoupledSolver& solver, const UserData& data, validation::CaseReport& report,
                             const PerezProfileSpec& spec, const ThermocoupleTraces& thermocouples) {
      using namespace validation;
      const EquationLog& log = solver.GetLog();
      const auto& cycles = log.sys_data.cycle_index_set_;
      if (cycles.empty()) return;
      const int last = *cycles.rbegin();
      const auto& layer = data.bed.layers_.layers_.front();
      const double L = layer.domain_.length;
      const int n = layer.domain_.n_cells;
      const double y_feed = 0.15;
      const std::string src = spec.fig + " (measured symbols, digitised)";

      // (a) CO2 purity of the evacuation product per cycle (KPI history).
      Series purity;
      for (const auto& [c, recs] : solver.GetKPIHistory().Records())
        for (const auto& r : recs)
          if (r.component == "CarbonDioxide" && std::isfinite(r.purity)) {
            purity.t.push_back(c + 1.0);
            purity.y.push_back(100.0 * r.purity);
          }
      report.AddPanel(spec.fig + "a: CO₂ purity by cycle", "Cycle", "Purity [%]")
          .Simulated("Purity", purity)
          .Measured("Purity", LoadSeriesCsv(spec.dir + "a_CO2_purity_vs_cycle.csv"));

      // (b) The thermocouples over the whole run (recorded after each step).
      Panel tc_panel{spec.fig + "b: thermocouples", "Time [s]", "Temperature [°C]", {}, {}};
      double ss = 0.0;
      size_t npts = 0;
      for (size_t i = 0; i < thermocouples.probes.size(); ++i) {
        const auto& [name, z] = thermocouples.probes[i];
        Series T = thermocouples.T[i];
        for (double& v : T.y) v -= 273.15;
        const Series exp = LoadSeriesCsv(spec.dir + "b_temperature_" + name + ".csv");
        size_t k = 0;
        const double rmse = CurveRMSE(T, exp, &k);
        if (k > 0 && std::isfinite(rmse)) { ss += rmse * rmse * k; npts += k; }
        const std::string label = name + ", z = " + std::to_string(static_cast<int>(std::lround(z * 100))) + " cm";
        tc_panel.Simulated(label, T).Measured(label, exp);
      }
      report.CheckError("thermocouples T1-T3 vs experiment (pooled)", npts ? std::sqrt(ss / npts) : std::nan(""),
                        "rmse", spec.tol_T, "K", src,
                        "RMSE pooled over " + std::to_string(npts) +
                            " points over the whole run, both from a bed full of N2");
      Panel& tc = report.AddPanel(tc_panel.title, tc_panel.x_label, tc_panel.y_label);
      tc.series = tc_panel.series;

      // (c) Pressure over one cycle at CSS, mid-column, in the figure's step order.
      Series p;
      double offset = 0.0;
      for (int st : spec.cycle_order) {
        const Series part = Shifted(CellVariableAt(solver, VariableType::PRESSURE, 0.5 * L, L, n, last, st), offset);
        if (part.t.empty()) continue;
        Append(p, part);
        offset = part.t.back();
      }
      for (double& v : p.y) v *= 1e-3;
      const Series p_exp = LoadSeriesCsv(spec.dir + "c_pressure.csv");
      report.CheckCurve("pressure over one cycle vs experiment", p, p_exp, spec.tol_p, "kPa", src, 0.0,
                        "column pressure at mid-length; the transducer position is not printed");
      report.AddPanel(spec.fig + "c: pressure over one cycle (CSS)", "Time in cycle [s]", "Pressure [kPa]")
          .Simulated("Pressure", p).Measured("Pressure", p_exp);

      // (d)-(f) Outlet flow and CO2 mole fraction of the adsorption, blowdown
      // and evacuation steps, time from the start of each step.
      Series y_ads, f_ads;
      double off = 0.0;
      for (int st : spec.feed_steps) {
        const Series ys = Shifted(FaceMoleFraction(solver, "CarbonDioxide", last, st, true), off);
        const Series fs = Shifted(OutletFlowLpm(solver, last, st, true), off);
        Append(y_ads, ys);
        Append(f_ads, fs);
        if (!ys.t.empty()) off = ys.t.back();
      }
      const Series y_bd = Shifted(FaceMoleFraction(solver, "CarbonDioxide", last, spec.blowdown_step, true), 0.0);
      const Series f_bd = Shifted(OutletFlowLpm(solver, last, spec.blowdown_step, true), 0.0);
      const Series y_ev = Shifted(FaceMoleFraction(solver, "CarbonDioxide", last, spec.evacuation_step, false), 0.0);
      const Series f_ev = Shifted(OutletFlowLpm(solver, last, spec.evacuation_step, false), 0.0);
      const char* tags[] = {"d_adsorption", "e_blowdown", "f_evacuation"};
      const Series* ys[] = {&y_ads, &y_bd, &y_ev};
      const Series* fs[] = {&f_ads, &f_bd, &f_ev};
      const char* names[] = {"Adsorption", "Blowdown", "Evacuation"};
      Panel flow_panel{spec.fig + "d-f: outlet flow", "Time from step start [s]", "Flow [L/min, 1 bar, 25 °C]", {}, {}};
      Panel y_ab{spec.fig + "d-e: outlet CO₂, adsorption and blowdown", "Time from step start [s]", "Mole fraction [-]", {}, {}};
      Panel y_e{spec.fig + "f: outlet CO₂, evacuation", "Time from step start [s]", "Mole fraction [-]", {}, {}};
      const double feed_lpm = f_ads.empty() ? 1.0 : MaxValue(LoadSeriesCsv(spec.dir + "d_adsorption_outlet_flow.csv"));
      for (int i = 0; i < 3; ++i) {
        const Series y_exp = LoadSeriesCsv(spec.dir + tags[i] + "_outlet_y_CO2.csv");
        const Series f_exp = LoadSeriesCsv(spec.dir + tags[i] + "_outlet_flow.csv");
        const std::string q = std::string(names[i]);
        std::string lower = q;
        lower[0] = static_cast<char>(std::tolower(lower[0]));
        report.CheckCurve("outlet y_CO2, " + lower + " vs experiment", *ys[i], y_exp, i == 2 ? spec.tol_y_ev : spec.tol_y_ab,
                          "-", src, y_feed);
        report.CheckCurve("outlet flow, " + lower + " vs experiment", *fs[i], f_exp, spec.tol_flow, "L/min", src, feed_lpm,
                          "flow at 1 bar and 25 C (the paper's reference state is not printed); normalised by the measured "
                          "adsorption-outlet maximum");
        flow_panel.Simulated(q, *fs[i]).Measured(q, f_exp);
        (i == 2 ? y_e : y_ab).Simulated(q, *ys[i]).Measured(q, y_exp);
      }
      for (const Panel* pp : {&flow_panel, &y_ab, &y_e}) {
        Panel& out = report.AddPanel(pp->title, pp->x_label, pp->y_label);
        out.series = pp->series;
      }
    }

    // Bounds = measured error x 1.1, rounded up (2026-11-30): pressure RMSE,
    // y_CO2 NRMSE adsorption/blowdown (the larger), evacuation, flow NRMSE (the
    // largest of the three steps), pooled thermocouple RMSE.
    // C1 measured (2026-12-05: N2-saturated start, 95.3 kPa adsorption, 298 K
    //   ambient): 2.45 kPa; 0.081 / 0.396; 0.062; 0.038 / 0.904 / 0.091; 7.08 K.
    // D1 measured (98.6 kPa): 5.96 kPa; 0.090 / 0.111; 0.167; 0.244 / 0.731 /
    //   0.107; 5.06 K.
    // The thermocouple RMSE now covers the start-up from N2 (README "Cycle
    // profiles"): the simulated CO2 front reaches the thermocouples later than
    // the rig's (C1 T1 peak at 1540 s against 1332 s, D1 at 5566 s against
    // 2708 s), with a C1 peak of 62 C against 38 C.
    const PerezProfileSpec kPerezC1Profiles{"Fig. 6", "data/perez_2019/C1/fig6", {3, 0, 1, 2}, {0}, 1, 2,
                                            2.7, 0.44, 0.068, 1.0, 7.8};
    const PerezProfileSpec kPerezD1Profiles{"Fig. 7", "data/perez_2019/D1/fig7", {0, 1, 2, 3, 4}, {0, 1}, 2, 3,
                                            6.6, 0.13, 0.19, 0.81, 5.6};

    void ValidatePerez(const std::string& id, double purity, double recovery,
                       const CoupledSolver* solver = nullptr, const UserData* data = nullptr,
                       const PerezProfileSpec* profiles = nullptr,
                       const ThermocoupleTraces* thermocouples = nullptr) {
      if (EvacuationWeightOverridden()) return;
      using namespace validation;
      const auto& tol = kPerezTol.at(id);
      CaseReport report("perez_2019", id);
      if (solver && data && profiles && thermocouples)
        RecordPerezProfiles(*solver, *data, report, *profiles, *thermocouples);
      report.CheckAbs("CO2 purity vs experiment", purity, Reference("perez_2019", id, "CO2_purity_exp"), tol.pu_exp);
      report.CheckAbs("CO2 recovery vs experiment", recovery, Reference("perez_2019", id, "CO2_recovery_exp"), tol.re_exp);
      report.CheckAbs("CO2 purity vs paper model", purity, Reference("perez_2019", id, "CO2_purity_model"), tol.pu_model);
      report.CheckAbs("CO2 recovery vs paper model", recovery, Reference("perez_2019", id, "CO2_recovery_model"), tol.re_model);
      if (id == "ConfigC1" || id == "ConfigD1") {
        const std::string rep = id == "ConfigC1" ? "C2" : "D2";
        report.Info("CO2 purity vs repeat experiment " + rep, purity,
                    Reference("perez_2019", id, "CO2_purity_exp_" + rep), "abs_error", "repeat run");
        report.Info("CO2 recovery vs repeat experiment " + rep, recovery,
                    Reference("perez_2019", id, "CO2_recovery_exp_" + rep), "abs_error", "repeat run");
      }
    }

    // The paper's stopping protocol (Sect. 3): each species' balance within 1 %
    // over 5 consecutive cycles, with no test of the bed state, from the same
    // N2-saturated start. Report only: it re-runs the LPP deck under that rule and
    // prints the stop cycle and the KPIs next to the CSS result and Table 3 (no
    // assertion; see README.md "Paper protocol"). Run after the deck is saved:
    // it changes the deck's CSS settings.
    void ReportPaperProtocol(UserData& data, const std::string& id, double pu_css, double re_css,
                             int css_cycles) {
      data.settings.css.method_ = CSSMethod::MASS_BALANCE_COMPONENT;
      data.settings.css.mass_balance_tolerance_ = 0.01;
      data.settings.css.consecutive_cycles_ = 5;
      data.settings.css.state_tolerance_ = 0.0;  // the balance method is balance-only (no state test)
      CoupledSolver solver{data};
      if (solver.IntegrateCycle(data.cycle, false) < 0) {
        std::cout << "\n[paper protocol] Perez 2019 " << id << ": run did not complete\n" << std::endl;
        return;
      }
      const EquationLog& eq_log = solver.GetLog();
      const auto& cyc = eq_log.sys_data.cycle_index_set_;
      const int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
      KPIParams kpi(eq_log, solver.GetBoundaryLog());
      kpi.product_comp_ = "CarbonDioxide";
      kpi.cycle_index_ = last_cycle;
      kpi.feed_endpoints = KpiEndpointsForFaces(data.cycle,
        { { 0, BoundaryLocation::BOTTOM }, { 1, BoundaryLocation::BOTTOM } });
      kpi.product_endpoints = KpiEndpointsForFaces(data.cycle, { { 3, BoundaryLocation::BOTTOM } });
      const double purity = CalculatePurity(kpi) * 100.0;
      const double recovery = CalculateRecovery(kpi) * 100.0;
      using validation::Reference;
      std::cout << "\n[paper protocol] Perez 2019 " << id << " | stop after " << (last_cycle + 1)
                << " cycles: CO2 purity " << purity << " %, recovery " << recovery << " % | CSS ("
                << css_cycles << " cycles): " << pu_css << " %, " << re_css << " % | paper model "
                << Reference("perez_2019", id, "CO2_purity_model").value << " %, "
                << Reference("perez_2019", id, "CO2_recovery_model").value << " % | experiment "
                << Reference("perez_2019", id, "CO2_purity_exp").value << " %, "
                << Reference("perez_2019", id, "CO2_recovery_exp").value << " %\n" << std::endl;
    }
  } // namespace

  // Sect. 4.3: the evacuation pressure follows a two-term exponential decay,
  // P = P_L + (P_H1 - P_L) e^(-0.019 t) + (P_H2 - P_L) e^(-0.101 t) (Table 1),
  // fitted to the rig's pressure history. The split P_H1 / P_H2 is not printed:
  // an equal split (weight 0.5, kDefaultEvacuationWeight) is used, see README.md "Attribution runs".
  static std::unique_ptr<IBoundaryValue> PaperEvacuationProfile(double evac_pressure) {
    auto bv = std::make_unique<DoubleExponentialBoundaryValue>();
    bv->end_value_ = evac_pressure;
    bv->rate_1_ = 0.019;
    bv->rate_2_ = 0.101;
    bv->weight_ = EvacuationWeight();
    return bv;
  }

  // ---- Basic 4-step VSA cycle (Perez 2019 Table 3, experiments A/B/C) ----
  void Perez2019Test::RunPerez4Step(const std::string& save_name, const std::string& title,
      double feed_time, double interstitial_feed_vel, double bd_pressure, double evac_pressure,
      double blowdown_time, double evac_time, double press_time,
      double target_purity, double target_recovery) {
    data.info.title = title;
    data.info.description = title + " - Perez et al. (2019) basic four-step VSA cycle, CO2/N2 on 13X.";
    data.info.author = "Sam Affleck";

    const std::string CO2 = "CarbonDioxide";
    const std::string N2 = "Nitrogen";
    SetUpPerez2019(kAdsorptionPressure4Step);

    const std::string feed = "Feed";
    const std::string blowdown = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press = "Pressurisation";
    AddStep(feed, feed_time);
    AddStep(blowdown, blowdown_time);
    AddStep(evacuation, evac_time);
    AddStep(press, press_time);

    const double feed_vel = interstitial_feed_vel * 0.41;
    const double feed_temp = 298;
    const double ambient_pressure = kAdsorptionPressure4Step;
    const std::unordered_map<std::string, double> inlet_mf = { {CO2, 0.15}, {N2, 0.85} };

    // FEED
    Step& step_feed = data.cycle.GetStep(feed);
    auto feed_inlet_stream = CreateNoValveInletStream(CreateVelocityBC(feed_vel), inlet_mf, feed_temp);
    feed_inlet_stream->name_ = "Feed inlet";
    auto feed_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed_flow_bc->direction_ = BoundaryDirection::INLET;
    feed_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed_flow_bc->streams_.push_back(std::move(feed_inlet_stream));
    step_feed.bottom_boundary_condition_ = std::move(feed_flow_bc);
    auto feed_pressure_out = std::make_unique<PressureBoundaryCondition>();
    feed_pressure_out->direction_ = BoundaryDirection::OUTLET;
    feed_pressure_out->location_ = BoundaryLocation::TOP;
    feed_pressure_out->pressure_ = CreateConstantBoundaryValue(ambient_pressure);
    feed_pressure_out->mole_fraction_[CO2] = 0.0;
    feed_pressure_out->mole_fraction_[N2] = 1.0;
    step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

    // PRESSURISATION (feed gas, bottom)
    auto rep_stream = CreatePressureInletBoundary(
      CreateLinearBoundaryValue(evac_pressure, ambient_pressure, press_time), inlet_mf, feed_temp);
    rep_stream->location_ = BoundaryLocation::BOTTOM;
    rep_stream->direction_ = BoundaryDirection::INLET;

    // BLOWDOWN (co-current, top)
    Step& step_blowdown = data.cycle.GetStep(blowdown);
    auto blowdown_pressure = std::make_unique<PressureBoundaryCondition>();
    blowdown_pressure->direction_ = BoundaryDirection::OUTLET;
    blowdown_pressure->location_ = BoundaryLocation::TOP;
    blowdown_pressure->pressure_ = CreateExponentialBoundaryValue(bd_pressure, blowdown_time);
    blowdown_pressure->mole_fraction_[CO2] = 0.0;
    blowdown_pressure->mole_fraction_[N2] = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(blowdown_pressure);
    auto blowdown_closed = std::make_unique<ClosedBoundaryCondition>();
    blowdown_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(blowdown_closed);

    // EVACUATION (counter-current, bottom = CO2 product)
    Step& step_evac = data.cycle.GetStep(evacuation);
    auto evac_closed_top = std::make_unique<ClosedBoundaryCondition>();
    evac_closed_top->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed_top);
    auto evac_pressure_bc = std::make_unique<PressureBoundaryCondition>();
    evac_pressure_bc->direction_ = BoundaryDirection::OUTLET;
    evac_pressure_bc->location_ = BoundaryLocation::BOTTOM;
    evac_pressure_bc->pressure_ = PaperEvacuationProfile(evac_pressure);
    evac_pressure_bc->mole_fraction_[CO2] = 0.0;
    evac_pressure_bc->mole_fraction_[N2] = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure_bc);

    // PRESSURISATION assignment
    Step& step_press = data.cycle.GetStep(press);
    step_press.bottom_boundary_condition_ = std::move(rep_stream);
    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::TOP;
    step_press.top_boundary_condition_ = std::move(press_closed);

    // Run to CSS, min 5 cycles
    ConfigureCycle(250);
    data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    data.settings.css.min_cycles_ = 5;
    ConfigureKPI(0, {0, 3}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {2}, {BoundaryLocation::BOTTOM});
    data.settings.max_step = 2.0;

    CoupledSolver solver{data};
    std::string error{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
    EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Moles not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    const EquationLog& eq_log = solver.GetLog();
    const BoundaryLog& b_log = solver.GetBoundaryLog();
    const auto& cyc = eq_log.sys_data.cycle_index_set_;
    int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
    KPIParams kpi(eq_log, b_log);
    kpi.product_comp_ = "CarbonDioxide";
    kpi.cycle_index_ = last_cycle;
    kpi.feed_endpoints = KpiEndpointsForFaces(data.cycle,
      { { 0, BoundaryLocation::BOTTOM }, { 3, BoundaryLocation::BOTTOM } });
    kpi.product_endpoints = KpiEndpointsForFaces(data.cycle,
      { { 2, BoundaryLocation::BOTTOM } });
    double purity = CalculatePurity(kpi) * 100.0;
    double recovery = CalculateRecovery(kpi) * 100.0;
    std::cout << "\n[KPI] Perez 2019 " << title << " | cycles run = " << (last_cycle + 1)
              << " | CO2 purity = " << purity << " % (paper " << target_purity << ") | CO2 recovery = "
              << recovery << " % (paper " << target_recovery << ")\n" << std::endl;
    ValidatePerez("Config" + save_name.substr(save_name.rfind('_') + 1), purity, recovery);
    PrintAttribution("Config" + save_name.substr(save_name.rfind('_') + 1), kpi, last_cycle + 1, purity, recovery);

    if (!EvacuationWeightOverridden()) {
      SaveResultsAsExample(save_name, solver);
    }
  }

  // ---- 4-step LPP cycle (Perez 2019 Table 3, experiments D/E/F) ----
  void Perez2019Test::RunPerezLPP(const std::string& save_name, const std::string& title,
      double feed_time, double interstitial_feed_vel, double bd_pressure, double evac_pressure,
      double blowdown_time, double evac_time, double press_time,
      double target_purity, double target_recovery) {
    data.info.title = title;
    data.info.description = title + " - Perez et al. (2019) four-step VSA cycle with light-product pressurisation, CO2/N2 on 13X.";
    data.info.author = "Sam Affleck";

    const std::string CO2 = "CarbonDioxide";
    const std::string N2 = "Nitrogen";
    SetUpPerez2019(kAdsorptionPressureLpp);

    const double feed1_time = press_time;                 // ADS during the other column's LPP
    const double feed2_time = feed_time - press_time;     // remainder of the adsorption step
    const std::string feed1 = "Feed 1";
    const std::string feed2 = "Feed 2";
    const std::string blowdown = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press = "Pressurisation";
    AddStep(feed1, feed1_time);
    AddStep(feed2, feed2_time);
    AddStep(blowdown, blowdown_time);
    AddStep(evacuation, evac_time);
    AddStep(press, press_time);

    const double feed_vel = interstitial_feed_vel * 0.41;
    const double feed_temp = 298;
    const double ambient_pressure = kAdsorptionPressureLpp;
    const double ambient_valve_cv = 10.0;
    const std::unordered_map<std::string, double> inlet_mf = { {CO2, 0.15}, {N2, 0.85} };

    // FEED 1 (dual outlet: ambient vent + recycled LPP stream)
    Step& step_feed1 = data.cycle.GetStep(feed1);
    auto feed1_inlet_stream = CreateNoValveInletStream(CreateVelocityBC(feed_vel), inlet_mf, feed_temp);
    feed1_inlet_stream->name_ = "Feed 1 inlet";
    auto feed1_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed1_flow_bc->direction_ = BoundaryDirection::INLET;
    feed1_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed1_flow_bc->streams_.push_back(std::move(feed1_inlet_stream));
    step_feed1.bottom_boundary_condition_ = std::move(feed1_flow_bc);
    auto feed1_ambient_stream = CreateValveOutletStream(CreateConstantBoundaryValue(ambient_pressure), ambient_valve_cv);
    feed1_ambient_stream->name_ = "Feed 1 ambient Stream";
    // The vents back-feed N2 (the feed's inert): the light-product draw takes
    // more gas than the bed supplies at the top, and the vent makes up the
    // rest (FlowBoundaryCondition::Mixing).
    feed1_ambient_stream->mole_fraction[CO2] = 0.0;
    feed1_ambient_stream->mole_fraction[N2] = 1.0;
    auto feed1_LPP_stream = CreateNoValveOutletStream(CreateVelocityBC(0.0));
    feed1_LPP_stream->name_ = "LPP Stream";

    // FEED 2 (single ambient outlet)
    Step& step_feed2 = data.cycle.GetStep(feed2);
    auto feed2_inlet_stream = CreateNoValveInletStream(CreateVelocityBC(feed_vel), inlet_mf, feed_temp);
    feed2_inlet_stream->name_ = "Feed 2 inlet";
    auto feed2_flow_bc_in = std::make_unique<FlowBoundaryCondition>();
    feed2_flow_bc_in->direction_ = BoundaryDirection::INLET;
    feed2_flow_bc_in->location_ = BoundaryLocation::BOTTOM;
    feed2_flow_bc_in->streams_.push_back(std::move(feed2_inlet_stream));
    step_feed2.bottom_boundary_condition_ = std::move(feed2_flow_bc_in);
    auto feed2_ambient_stream = CreateValveOutletStream(CreateConstantBoundaryValue(ambient_pressure), ambient_valve_cv);
    feed2_ambient_stream->name_ = "Feed 2 ambient Stream";
    feed2_ambient_stream->mole_fraction[CO2] = 0.0;
    feed2_ambient_stream->mole_fraction[N2] = 1.0;
    auto feed2_flow_bc_out = std::make_unique<FlowBoundaryCondition>();
    feed2_flow_bc_out->direction_ = BoundaryDirection::OUTLET;
    feed2_flow_bc_out->location_ = BoundaryLocation::TOP;
    feed2_flow_bc_out->streams_.push_back(std::move(feed2_ambient_stream));
    step_feed2.top_boundary_condition_ = std::move(feed2_flow_bc_out);

    // PRESSURISATION (light product, top), connected to the Feed1 LPP stream
    auto rep_stream = CreatePressureInletBoundary(
      CreateLinearBoundaryValue(evac_pressure, ambient_pressure, press_time), { {CO2, 0.0}, {N2, 1.0} }, feed_temp);
    rep_stream->location_ = BoundaryLocation::TOP;
    rep_stream->direction_ = BoundaryDirection::INLET;
    auto endA = MakeEndpoint(data.cycle.GetStep(press), *rep_stream);
    auto endB = MakeEndpoint(data.cycle.GetStep(feed1), *feed1_LPP_stream);
    MakeMutualConnection(endA, endB);
    auto feed1_flow_bc_out = std::make_unique<FlowBoundaryCondition>();
    feed1_flow_bc_out->direction_ = BoundaryDirection::OUTLET;
    feed1_flow_bc_out->location_ = BoundaryLocation::TOP;
    feed1_flow_bc_out->streams_.push_back(std::move(feed1_ambient_stream));
    feed1_flow_bc_out->streams_.push_back(std::move(feed1_LPP_stream));
    step_feed1.top_boundary_condition_ = std::move(feed1_flow_bc_out);

    // BLOWDOWN (co-current, top)
    Step& step_blowdown = data.cycle.GetStep(blowdown);
    auto blowdown_pressure = std::make_unique<PressureBoundaryCondition>();
    blowdown_pressure->direction_ = BoundaryDirection::OUTLET;
    blowdown_pressure->location_ = BoundaryLocation::TOP;
    blowdown_pressure->pressure_ = CreateExponentialBoundaryValue(bd_pressure, blowdown_time);
    blowdown_pressure->mole_fraction_[CO2] = 0.0;
    blowdown_pressure->mole_fraction_[N2] = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(blowdown_pressure);
    auto blowdown_closed = std::make_unique<ClosedBoundaryCondition>();
    blowdown_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(blowdown_closed);

    // EVACUATION (counter-current, bottom = CO2 product)
    Step& step_evac = data.cycle.GetStep(evacuation);
    auto evac_closed_top = std::make_unique<ClosedBoundaryCondition>();
    evac_closed_top->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed_top);
    auto evac_pressure_bc = std::make_unique<PressureBoundaryCondition>();
    evac_pressure_bc->direction_ = BoundaryDirection::OUTLET;
    evac_pressure_bc->location_ = BoundaryLocation::BOTTOM;
    evac_pressure_bc->pressure_ = PaperEvacuationProfile(evac_pressure);
    evac_pressure_bc->mole_fraction_[CO2] = 0.0;
    evac_pressure_bc->mole_fraction_[N2] = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure_bc);

    // PRESSURISATION assignment
    Step& step_press = data.cycle.GetStep(press);
    step_press.top_boundary_condition_ = std::move(rep_stream);
    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::BOTTOM;
    step_press.bottom_boundary_condition_ = std::move(press_closed);

    // Run to CSS, min 5 cycles. The CO2 inventory of these light-product
    // pressurisation cycles settles slowly: from the N2-saturated start the CSS
    // rule stops after 461 (E) and 1015 (F) cycles with WENO on 80 cells (from a
    // feed-loaded bed, the decks' start until 2026-12-05: 207 and 517, at the
    // same CSS); the cap is about 30 % above.
    ConfigureCycle(save_name == "Perez2019_F" ? 1320 : 600);
    data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    data.settings.css.min_cycles_ = 5;
    // KPI: CO2 fed in Feed1(0), Feed2(1) @ bottom; product = Evacuation(3) @ bottom. The
    // light-product pressurisation stream is N2-rich gas moving within the cycle, not
    // CO2 product, so it is not a KPI endpoint (as in ConfigD1).
    ConfigureKPI(0, {0, 1}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {3}, {BoundaryLocation::BOTTOM});
    data.settings.max_step = 2.0;

    CoupledSolver solver{data};
    std::string error{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
    EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Moles not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    const EquationLog& eq_log = solver.GetLog();
    const BoundaryLog& b_log = solver.GetBoundaryLog();
    const auto& cyc = eq_log.sys_data.cycle_index_set_;
    int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
    KPIParams kpi(eq_log, b_log);
    kpi.product_comp_ = "CarbonDioxide";
    kpi.cycle_index_ = last_cycle;
    kpi.feed_endpoints = KpiEndpointsForFaces(data.cycle,
      { { 0, BoundaryLocation::BOTTOM }, { 1, BoundaryLocation::BOTTOM } });
    kpi.product_endpoints = KpiEndpointsForFaces(data.cycle,
      { { 3, BoundaryLocation::BOTTOM } });
    // Validation KPIs follow the papers: purity of the evacuation product, recovery
    // = CO2 in that product / CO2 fed in the feed steps (the deck's KPI config is the same).
    double purity = CalculatePurity(kpi) * 100.0;
    double recovery = CalculateRecovery(kpi) * 100.0;
    std::cout << "\n[KPI] Perez 2019 " << title << " | cycles run = " << (last_cycle + 1)
              << " | CO2 purity = " << purity << " % (paper " << target_purity << ") | CO2 recovery = "
              << recovery << " % (paper " << target_recovery << ")\n" << std::endl;
    ValidatePerez("Config" + save_name.substr(save_name.rfind('_') + 1), purity, recovery);
    PrintAttribution("Config" + save_name.substr(save_name.rfind('_') + 1), kpi, last_cycle + 1, purity, recovery);

    if (!EvacuationWeightOverridden()) {
      SaveResultsAsExample(save_name, solver);
    }
    if (!EvacuationWeightOverridden() && PaperProtocolRequested()) {
      ReportPaperProtocol(data, "Config" + save_name.substr(save_name.rfind('_') + 1), purity, recovery,
                          last_cycle + 1);
    }
  }

  TEST_F(Perez2019Test, ConfigD1_ConnectedBC) {
    const std::string CO2 = "CarbonDioxide";
    const std::string N2  = "Nitrogen";

    SetUpPerez2019();
    // The engine's default pressure drop, not the deck's: the fast feed into a
    // bed pressurised to 101325 Pa behind a vent valve at 1 bar asks the top
    // face of an Ergun layer for a surge of several m/s at the feed switch
    // (regression test ErgunValveSurgeTest), which kept this test on
    // Kozeny-Carman until FlowBoundaryCondition solved the face explicitly.
    data.bed.layers_.layers_.front().momentum_model_ = MomentumModel::Ergun;

    const double press_time    = 150.0;
    const double feed1_time    = press_time;
    const double feed2_time    = 117.0;
    const double blowdown_time = 21.0;
    const double evac_time     = 167.0;

    const std::string feed1      = "Feed 1";
    const std::string feed2      = "Feed 2";
    const std::string blowdown   = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press      = "Pressurisation";

    AddStep(feed1, feed1_time);
    AddStep(feed2, feed2_time);
    AddStep(blowdown, blowdown_time);
    AddStep(evacuation, evac_time);
    AddStep(press, press_time);

    const double feed_vel        = 0.2;
    const double feed_temp       = 298.0;
    const double ambient_pressure = 1.0e5;
    const double ambient_valve_cv = 10.0;
    const std::unordered_map<std::string, double> inlet_mf = { {CO2, 0.15}, {N2, 0.85} };

    // Feed 1 – bottom inlet
    Step& step_feed1 = data.cycle.GetStep(feed1);
    auto feed1_inlet = CreateNoValveInletStream(CreateVelocityBC(feed_vel), inlet_mf, feed_temp);
    feed1_inlet->name_ = "Feed 1 inlet";
    auto feed1_in_bc = std::make_unique<FlowBoundaryCondition>();
    feed1_in_bc->direction_ = BoundaryDirection::INLET;
    feed1_in_bc->location_  = BoundaryLocation::BOTTOM;
    feed1_in_bc->streams_.push_back(std::move(feed1_inlet));
    step_feed1.bottom_boundary_condition_ = std::move(feed1_in_bc);

    // Feed 1 – top outlets (ambient + LPP connected stream)
    auto feed1_ambient = CreateValveOutletStream(CreateConstantBoundaryValue(ambient_pressure), ambient_valve_cv);
    feed1_ambient->name_ = "Feed 1 ambient Stream";

    auto feed1_lpp = CreateNoValveOutletStream(CreateVelocityBC(0.0));
    feed1_lpp->name_ = "LPP Stream";

    // Feed 2
    Step& step_feed2 = data.cycle.GetStep(feed2);
    auto feed2_inlet = CreateNoValveInletStream(CreateVelocityBC(feed_vel), inlet_mf, feed_temp);
    feed2_inlet->name_ = "Feed 2 inlet";
    auto feed2_in_bc = std::make_unique<FlowBoundaryCondition>();
    feed2_in_bc->direction_ = BoundaryDirection::INLET;
    feed2_in_bc->location_  = BoundaryLocation::BOTTOM;
    feed2_in_bc->streams_.push_back(std::move(feed2_inlet));
    step_feed2.bottom_boundary_condition_ = std::move(feed2_in_bc);

    auto feed2_ambient = CreateValveOutletStream(CreateConstantBoundaryValue(ambient_pressure), ambient_valve_cv);
    feed2_ambient->name_ = "Feed 2 ambient Stream";
    auto feed2_out_bc = std::make_unique<FlowBoundaryCondition>();
    feed2_out_bc->direction_ = BoundaryDirection::OUTLET;
    feed2_out_bc->location_  = BoundaryLocation::TOP;
    feed2_out_bc->streams_.push_back(std::move(feed2_ambient));
    step_feed2.top_boundary_condition_ = std::move(feed2_out_bc);

    // Pressurisation top inlet – pressure BC connected to LPP stream
    auto rep_stream = CreatePressureInletBoundary(
        CreateLinearBoundaryValue(0.03e5, 101325.0, press_time),
        { {CO2, 0.0}, {N2, 1.0} },
        298.0
    );
    rep_stream->location_  = BoundaryLocation::TOP;
    rep_stream->direction_ = BoundaryDirection::INLET;

    // Wire up the connection
    auto endA = MakeEndpoint(data.cycle.GetStep(press), *rep_stream);
    auto endB = MakeEndpoint(data.cycle.GetStep(feed1), *feed1_lpp);
    MakeMutualConnection(endA, endB);

    // Commit Feed 1 top outlets (ambient + LPP)
    auto feed1_out_bc = std::make_unique<FlowBoundaryCondition>();
    feed1_out_bc->direction_ = BoundaryDirection::OUTLET;
    feed1_out_bc->location_  = BoundaryLocation::TOP;
    feed1_out_bc->streams_.push_back(std::move(feed1_ambient));
    feed1_out_bc->streams_.push_back(std::move(feed1_lpp));
    step_feed1.top_boundary_condition_ = std::move(feed1_out_bc);

    // Blowdown
    Step& step_blowdown = data.cycle.GetStep(blowdown);
    auto bd_pressure = std::make_unique<PressureBoundaryCondition>();
    bd_pressure->direction_ = BoundaryDirection::OUTLET;
    bd_pressure->location_  = BoundaryLocation::TOP;
    bd_pressure->pressure_  = CreateExponentialBoundaryValue(0.072e5, blowdown_time);
    bd_pressure->mole_fraction_[CO2] = 0.0;
    bd_pressure->mole_fraction_[N2]  = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(bd_pressure);
    auto bd_closed = std::make_unique<ClosedBoundaryCondition>();
    bd_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(bd_closed);

    // Evacuation
    Step& step_evac = data.cycle.GetStep(evacuation);
    auto evac_closed = std::make_unique<ClosedBoundaryCondition>();
    evac_closed->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed);
    auto evac_pressure = std::make_unique<PressureBoundaryCondition>();
    evac_pressure->direction_ = BoundaryDirection::OUTLET;
    evac_pressure->location_  = BoundaryLocation::BOTTOM;
    evac_pressure->pressure_  = PaperEvacuationProfile(0.03e5);
    evac_pressure->mole_fraction_[CO2] = 0.0;
    evac_pressure->mole_fraction_[N2]  = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure);

    // Pressurisation
    Step& step_press = data.cycle.GetStep(press);
    step_press.top_boundary_condition_ = std::move(rep_stream);
    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::BOTTOM;
    step_press.bottom_boundary_condition_ = std::move(press_closed);

    ConfigureCycle(5);
    ConfigureKPI(0, {0, 1}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {3}, {BoundaryLocation::BOTTOM});
    data.settings.max_step = 2.0;

    CoupledSolver solver{data};
    std::string error{};
    ASSERT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
    int retval = solver.IntegrateCycle(data.cycle, false);
    ASSERT_GE(retval, 0) << "Solver did not complete";

    // ---- validate connected-stream consistency on the last cycle ----
    const auto& b_log = solver.GetBoundaryLog();
    const int last_cycle = data.cycle.number_of_cycles_ - 1;

    // Step indices (insertion order)
    constexpr int feed1_idx = 0;
    constexpr int press_idx = 4;

    // Names under which the two sides are logged.
    // Flow streams  : stream->name_
    // Pressure BCs  : "<step_name> Pressure Boundary <Top|Bottom>"
    const std::string lpp_name      = "LPP Stream";
    const std::string press_bc_name = press + " Pressure Boundary Top";

    // Helper: normalise a time vector so it starts at 0
    auto normalize = [](std::vector<double> t) {
      if (!t.empty()) {
        double t0 = t.front();
        for (auto& v : t) v -= t0;
      }
      return t;
    };

    // Helper: linear interpolation
    auto interp = [](const std::vector<double>& xp,
                     const std::vector<double>& yp,
                     double x) -> double {
      if (x <= xp.front()) return yp.front();
      if (x >= xp.back())  return yp.back();
      auto it = std::lower_bound(xp.begin(), xp.end(), x);
      size_t i = std::distance(xp.begin(), it);
      double alpha = (x - xp[i-1]) / (xp[i] - xp[i-1]);
      return yp[i-1] + alpha * (yp[i] - yp[i-1]);
    };

    // ---- CO2 mole fraction ----
    auto lpp_mf   = b_log.GetComponentVariableData(last_cycle, feed1_idx, lpp_name,
                        BoundaryComponentVariableType::MOLE_FRACTION, CO2);
    auto press_mf = b_log.GetComponentVariableData(last_cycle, press_idx, press_bc_name,
                        BoundaryComponentVariableType::MOLE_FRACTION, CO2);

    ASSERT_FALSE(lpp_mf.variable_timeseries.empty())   << "LPP stream CO2 mole fraction not logged";
    ASSERT_FALSE(press_mf.variable_timeseries.empty()) << "Pressurisation BC CO2 mole fraction not logged";

    {
      auto t_lpp   = normalize(lpp_mf.time);
      auto t_press = normalize(press_mf.time);

      // Sanity: the LPP stream should carry some N2-rich gas (y_CO2 < 0.15)
      double mean_lpp_co2 = 0.0;
      for (double v : lpp_mf.variable_timeseries) mean_lpp_co2 += v;
      mean_lpp_co2 /= static_cast<double>(lpp_mf.variable_timeseries.size());
      EXPECT_LT(mean_lpp_co2, 0.15) << "LPP stream should be N2-enriched (light product)";

      // The pressurisation inlet must receive the same composition as the LPP outlet.
      size_t n_compared = 0;
      for (size_t i = 0; i < t_lpp.size(); ++i) {
        // t=0 is logged before the step is advanced, and the first instants of
        // a step are the integrator's start-up, where the two logs sample the
        // sharp start-of-step transient of the light product on different time
        // grids (the connection carries the previous cycle's series): compare
        // from 1 s into the step.
        if (t_lpp[i] <= 1.0) continue;
        double y_lpp   = lpp_mf.variable_timeseries[i];
        double y_press = interp(t_press, press_mf.variable_timeseries, t_lpp[i]);
        EXPECT_NEAR(y_lpp, y_press, 5e-3)
            << "CO2 mole fraction mismatch at step-local t=" << t_lpp[i]
            << "s  (LPP=" << y_lpp << ", Pressurisation BC=" << y_press << ")";
        n_compared++;
      }
      EXPECT_GT(n_compared, static_cast<size_t>(0)) << "No t>0 samples were compared for mole fraction";
    }

    // ---- Fluid temperature ----
    auto lpp_temp   = b_log.GetVariableData(last_cycle, feed1_idx, lpp_name,
                          BoundaryVariableType::TEMPERATURE);
    auto press_temp = b_log.GetVariableData(last_cycle, press_idx, press_bc_name,
                          BoundaryVariableType::TEMPERATURE);

    ASSERT_FALSE(lpp_temp.variable_timeseries.empty())   << "LPP stream temperature not logged";
    ASSERT_FALSE(press_temp.variable_timeseries.empty()) << "Pressurisation BC temperature not logged";

    {
      auto t_lpp   = normalize(lpp_temp.time);
      auto t_press = normalize(press_temp.time);

      size_t n_compared = 0;
      for (size_t i = 0; i < t_lpp.size(); ++i) {
        if (t_lpp[i] <= 1.0) continue;  // see the mole-fraction loop
        double T_lpp   = lpp_temp.variable_timeseries[i];
        double T_press = interp(t_press, press_temp.variable_timeseries, t_lpp[i]);
        EXPECT_NEAR(T_lpp, T_press, 1.0)
            << "Temperature mismatch at step-local t=" << t_lpp[i]
            << "s  (LPP=" << T_lpp << "K, Pressurisation BC=" << T_press << "K)";
        n_compared++;
      }
      EXPECT_GT(n_compared, static_cast<size_t>(0)) << "No t>0 samples were compared for temperature";
    }
  }

  TEST_F(Perez2019Test, ConfigD1) {
    data.info.title = "Perez 2019 - Configuration D1";
    data.info.description = "Four-step vacuum swing adsorption cycle with light-product pressurisation (LPP) for CO2/N2 separation based on Perez et al. 2019, configuration D1. "
                            "This cycle features feed splitting with two separate feed steps, allowing for product stream recycling. "
                            "The cycle uses 13X zeolite adsorbent and includes inter-step connections where the low-pressure product stream "
                            "from the first feed step is recycled and used for bed pressurisation, improving process efficiency. "
                            "The cycle consists of two feed steps, blowdown, evacuation, and pressurisation steps. "
                            "Feed 1 has dual outlets allowing product stream splitting, while Feed 2 operates with a single outlet. "
                            "The simulation demonstrates a more complex PSA cycle configuration with stream connections between steps.";
    data.info.author = "Sam Affleck";
    
    const std::string CO2 = "CarbonDioxide";
    const std::string N2 = "Nitrogen";
    const std::string z13X = "13X";
    
    SetUpPerez2019(kAdsorptionPressureLpp);

    // Cycle
    const double press_time = 27.5; // [s]
    const double feed1_time = press_time; // [s]
    const double feed2_time = 117; // [s]
    const double blowdown_time = 21; // [s]
    const double evac_time = 167; // [s]

    const std::string feed1 = "Feed 1";
    const std::string feed2 = "Feed 2";
    const std::string blowdown = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press = "Pressurisation";

    AddStep(feed1, feed1_time);
    AddStep(feed2, feed2_time);
    AddStep(blowdown, blowdown_time);
    AddStep(evacuation, evac_time);
    AddStep(press, press_time);

    // FEED1 STEP
    const double interstitial_feed_vel = 0.08;
    const double feed_vel = interstitial_feed_vel * 0.41;
    const double feed_temp = 298;
    const double ambient_pressure = kAdsorptionPressureLpp;
    const double ambient_valve_cv = 10.0;
    const std::unordered_map<std::string, double> inlet_mf = {
      {CO2, 0.15 },
      {N2, 0.85 }
    };

    // Step 1: Feed 1
    Step& step_feed1 = data.cycle.GetStep(feed1);
    auto feed1_inlet_stream = CreateNoValveInletStream(
      CreateVelocityBC(feed_vel),
      inlet_mf,
      feed_temp
    );
    feed1_inlet_stream->name_ = "Feed 1 inlet";
    
    auto feed1_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed1_flow_bc->direction_ = BoundaryDirection::INLET;
    feed1_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed1_flow_bc->streams_.push_back(std::move(feed1_inlet_stream));
    step_feed1.bottom_boundary_condition_ = std::move(feed1_flow_bc);
    
    auto feed1_ambient_stream = CreateValveOutletStream(
      CreateConstantBoundaryValue(ambient_pressure),
      ambient_valve_cv
    );
    feed1_ambient_stream->name_ = "Feed 1 ambient Stream";
    // The vents back-feed N2 (the feed's inert): the light-product draw takes
    // more gas than the bed supplies at the top, and the vent makes up the
    // rest (FlowBoundaryCondition::Mixing).
    feed1_ambient_stream->mole_fraction[CO2] = 0.0;
    feed1_ambient_stream->mole_fraction[N2] = 1.0;
    
    auto feed1_LPP_stream = CreateNoValveOutletStream(
      CreateVelocityBC(0.0)
    );
    feed1_LPP_stream->name_ = "LPP Stream";

    // FEED 2 STEP
    Step& step_feed2 = data.cycle.GetStep(feed2);
    auto feed2_inlet_stream = CreateNoValveInletStream(
      CreateVelocityBC(feed_vel),
      inlet_mf,
      feed_temp
    );
    feed2_inlet_stream->name_ = "Feed 2 inlet";
    
    auto feed2_flow_bc_in = std::make_unique<FlowBoundaryCondition>();
    feed2_flow_bc_in->direction_ = BoundaryDirection::INLET;
    feed2_flow_bc_in->location_ = BoundaryLocation::BOTTOM;
    feed2_flow_bc_in->streams_.push_back(std::move(feed2_inlet_stream));
    step_feed2.bottom_boundary_condition_ = std::move(feed2_flow_bc_in);

    auto feed2_ambient_stream = CreateValveOutletStream(
      CreateConstantBoundaryValue(ambient_pressure),
      ambient_valve_cv
    );
    feed2_ambient_stream->name_ = "Feed 2 ambient Stream";
    feed2_ambient_stream->mole_fraction[CO2] = 0.0;
    feed2_ambient_stream->mole_fraction[N2] = 1.0;
    
    auto feed2_flow_bc_out = std::make_unique<FlowBoundaryCondition>();
    feed2_flow_bc_out->direction_ = BoundaryDirection::OUTLET;
    feed2_flow_bc_out->location_ = BoundaryLocation::TOP;
    feed2_flow_bc_out->streams_.push_back(std::move(feed2_ambient_stream));
    step_feed2.top_boundary_condition_ = std::move(feed2_flow_bc_out);

    // ==== PRESSURISATION ====
    auto rep_stream = CreatePressureInletBoundary(
      CreateLinearBoundaryValue(0.03e5, ambient_pressure, press_time),
      { 
        { CO2, 0.0 },
        { N2, 1.0 } 
      },
      298.0
    );
    rep_stream->location_ = BoundaryLocation::TOP;
    rep_stream->direction_ = BoundaryDirection::INLET;

    // Make connecting streams interact
    // TODO: Need to check how connections work in new architecture
    auto endA = MakeEndpoint(data.cycle.GetStep(press), *rep_stream);
    auto endB = MakeEndpoint(data.cycle.GetStep(feed1), *feed1_LPP_stream);
    MakeMutualConnection(endA, endB);

    auto feed1_flow_bc_out = std::make_unique<FlowBoundaryCondition>();
    feed1_flow_bc_out->direction_ = BoundaryDirection::OUTLET;
    feed1_flow_bc_out->location_ = BoundaryLocation::TOP;
    feed1_flow_bc_out->streams_.push_back(std::move(feed1_ambient_stream));
    feed1_flow_bc_out->streams_.push_back(std::move(feed1_LPP_stream));
    step_feed1.top_boundary_condition_ = std::move(feed1_flow_bc_out);

    // BLOWDOWN
    Step& step_blowdown = data.cycle.GetStep(blowdown);
    auto blowdown_pressure = std::make_unique<PressureBoundaryCondition>();
    blowdown_pressure->direction_ = BoundaryDirection::OUTLET;
    blowdown_pressure->location_ = BoundaryLocation::TOP;
    blowdown_pressure->pressure_ = CreateExponentialBoundaryValue(0.072e5, blowdown_time);
    blowdown_pressure->mole_fraction_[CO2] = 0.0;
    blowdown_pressure->mole_fraction_[N2] = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(blowdown_pressure);
    
    auto blowdown_closed = std::make_unique<ClosedBoundaryCondition>();
    blowdown_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(blowdown_closed);

    // EVACUATION
    Step& step_evac = data.cycle.GetStep(evacuation);
    auto evac_closed_top = std::make_unique<ClosedBoundaryCondition>();
    evac_closed_top->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed_top);
    
    auto evac_pressure = std::make_unique<PressureBoundaryCondition>();
    evac_pressure->direction_ = BoundaryDirection::OUTLET;
    evac_pressure->location_ = BoundaryLocation::BOTTOM;
    evac_pressure->pressure_ = PaperEvacuationProfile(0.03e5);
    evac_pressure->mole_fraction_[CO2] = 0.0;
    evac_pressure->mole_fraction_[N2] = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure);
    
    // PRESSURISATION
    Step& step_press = data.cycle.GetStep(press);
    step_press.top_boundary_condition_ = std::move(rep_stream);
    
    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::BOTTOM;
    step_press.bottom_boundary_condition_ = std::move(press_closed);

    // CONFIGURE CYCLE — run to cyclic steady state (Perez 2019: <1% component mass-balance
    // error for 5 consecutive cycles). Minimum 5 cycles, cap 260: from the N2-saturated
    // start with WENO on 80 cells the CSS rule stops after 196 cycles (94 from a
    // feed-loaded bed).
    ConfigureCycle(260);
    data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    data.settings.css.min_cycles_ = 5;

    // KPI: Feed1(0),Feed2(1)@Bottom, Product: Evacuation(3)@Bottom, Product component: CO2(0)
    ConfigureKPI(0, {0, 1}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {3}, {BoundaryLocation::BOTTOM});

    data.settings.max_step = 2.0;

    // The thermocouple histories of the figure, over the whole run.
    CoupledSolver solver{data};
    ThermocoupleTraces thermocouples;
    thermocouples.Attach(solver, data);

    std::string error{};
    std::string msg{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;

    bool verbose = false;
    int retval = solver.IntegrateCycle(data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";
    
    // solver.PrintStatistics();

    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    double css_purity = 0.0, css_recovery = 0.0;
    int css_cycles = 0;
    // --- CO2 purity/recovery at CSS vs Perez (2019) Table 3, Exp D1 (Model 96.1% / 86.8%) ---
    // LPP cycle: Feed1(0), Feed2(1), Blowdown(2), Evacuation(3), Pressurisation(4).
    // CO2 product leaves at BOTTOM during Evacuation; CO2 fed at BOTTOM during both feed
    // steps; LPP pressurisation (step 4, top) re-uses light product (internal, not product).
    {
      const EquationLog& eq_log = solver.GetLog();
      const BoundaryLog& b_log = solver.GetBoundaryLog();
      const auto& cyc = eq_log.sys_data.cycle_index_set_;
      int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
      KPIParams kpi(eq_log, b_log);
      kpi.product_comp_ = "CarbonDioxide";
      kpi.cycle_index_ = last_cycle;
      kpi.feed_endpoints = KpiEndpointsForFaces(data.cycle,
        { { 0, BoundaryLocation::BOTTOM }, { 1, BoundaryLocation::BOTTOM } });
      kpi.product_endpoints = KpiEndpointsForFaces(data.cycle,
        { { 3, BoundaryLocation::BOTTOM } });
      // Validation KPIs follow the papers: purity of the evacuation product, recovery
      // = CO2 in that product / CO2 fed in the feed steps. (Folding the light-product
      // pressurisation stream into the product, as the deck's KPI config does,
      // makes the product-total moles nearly cancel and the purity meaningless.)
      double purity = CalculatePurity(kpi) * 100.0;
      double recovery = CalculateRecovery(kpi) * 100.0;
      std::cout << "\n[KPI] Perez 2019 ConfigD1 | cycles run = " << (last_cycle + 1)
                << " | CO2 purity = " << purity << " % (paper 96.1) | CO2 recovery = "
                << recovery << " % (paper 86.8)\n" << std::endl;
      // Fig. 7c starts at the LPP donor part of the feed: Feed1(0), Feed2(1), Blowdown(2), Evacuation(3), Pressurisation(4).
      ValidatePerez("ConfigD1", purity, recovery, &solver, &data, &kPerezD1Profiles, &thermocouples);
      PrintAttribution("ConfigD1", kpi, last_cycle + 1, purity, recovery);
      css_purity = purity; css_recovery = recovery; css_cycles = last_cycle + 1;
    }

    if (!EvacuationWeightOverridden()) {
      SaveResultsAsExample("Perez2019_D1", solver);
    }
    if (!EvacuationWeightOverridden() && PaperProtocolRequested()) {
      ReportPaperProtocol(data, "ConfigD1", css_purity, css_recovery, css_cycles);
    }
  }

  TEST_F(Perez2019Test, ConfigC1) {
    data.info.title = "Perez 2019 - Configuration C1";
    data.info.description = "Four-step pressure swing adsorption cycle for CO2/N2 separation based on Perez et al. 2019, configuration C1. "
                            "This is a standard PSA cycle configuration using 13X zeolite adsorbent. The cycle consists of feed, blowdown, "
                            "evacuation, and pressurisation steps. During the feed step, a CO2/N2 mixture enters at the bottom of the bed "
                            "and exits at the top. The blowdown step reduces pressure at the top outlet, followed by evacuation at the bottom "
                            "to achieve deep vacuum conditions. Pressurisation occurs at the bottom inlet using the feed gas composition. "
                            "This configuration represents a typical four-step PSA process for gas separation applications.";
    data.info.author = "Sam Affleck";
    
    const std::string CO2 = "CarbonDioxide";
    const std::string N2 = "Nitrogen";
    const std::string z13X = "13X";
    
    SetUpPerez2019(kAdsorptionPressure4Step);

    // Cycle
    const double feed_time = 114; // [s]
    const double blowdown_time = 19; // [s]
    const double evac_time = 57; // [s]
    const double press_time = 30; // [s]

    const std::string feed = "Feed";
    const std::string blowdown = "Blowdown";
    const std::string evacuation = "Evacuation";
    const std::string press = "Pressurisation";

    AddStep(feed, feed_time);
    AddStep(blowdown, blowdown_time);
    AddStep(evacuation, evac_time);
    AddStep(press, press_time);

    const double interstitial_feed_vel = 0.078;
    const double feed_vel = interstitial_feed_vel * 0.41;
    const double feed_temp = 298;
    const double ambient_pressure = kAdsorptionPressure4Step;
    const double bd_pressure = 0.107e5;
    const double evac_pressure = 0.032e5;
    const std::unordered_map<std::string, double> inlet_mf = {
      {CO2, 0.15 },
      {N2, 0.85 }
    };

    // FEED STEP
    Step& step_feed = data.cycle.GetStep(feed);
    auto feed_inlet_stream = CreateNoValveInletStream(
      CreateVelocityBC(feed_vel),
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
    feed_pressure_out->pressure_ = CreateConstantBoundaryValue(ambient_pressure);
    feed_pressure_out->mole_fraction_[CO2] = 0.0;
    feed_pressure_out->mole_fraction_[N2] = 1.0;
    step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

    // PRESSURISATION
    auto rep_stream = CreatePressureInletBoundary(
      CreateLinearBoundaryValue(evac_pressure, ambient_pressure, press_time),
      inlet_mf,
      feed_temp
    );
    rep_stream->location_ = BoundaryLocation::BOTTOM;
    rep_stream->direction_ = BoundaryDirection::INLET;

    // BLOWDOWN
    Step& step_blowdown = data.cycle.GetStep(blowdown);
    auto blowdown_pressure = std::make_unique<PressureBoundaryCondition>();
    blowdown_pressure->direction_ = BoundaryDirection::OUTLET;
    blowdown_pressure->location_ = BoundaryLocation::TOP;
    blowdown_pressure->pressure_ = CreateExponentialBoundaryValue(bd_pressure, blowdown_time);
    blowdown_pressure->mole_fraction_[CO2] = 0.0;
    blowdown_pressure->mole_fraction_[N2] = 1.0;
    step_blowdown.top_boundary_condition_ = std::move(blowdown_pressure);
    
    auto blowdown_closed = std::make_unique<ClosedBoundaryCondition>();
    blowdown_closed->location_ = BoundaryLocation::BOTTOM;
    step_blowdown.bottom_boundary_condition_ = std::move(blowdown_closed);

    // EVACUATION
    Step& step_evac = data.cycle.GetStep(evacuation);
    auto evac_closed_top = std::make_unique<ClosedBoundaryCondition>();
    evac_closed_top->location_ = BoundaryLocation::TOP;
    step_evac.top_boundary_condition_ = std::move(evac_closed_top);
    
    auto evac_pressure_bc = std::make_unique<PressureBoundaryCondition>();
    evac_pressure_bc->direction_ = BoundaryDirection::OUTLET;
    evac_pressure_bc->location_ = BoundaryLocation::BOTTOM;
    evac_pressure_bc->pressure_ = PaperEvacuationProfile(evac_pressure);
    evac_pressure_bc->mole_fraction_[CO2] = 0.0;
    evac_pressure_bc->mole_fraction_[N2] = 1.0;
    step_evac.bottom_boundary_condition_ = std::move(evac_pressure_bc);
    
    // PRESSURISATION
    Step& step_press = data.cycle.GetStep(press);
    step_press.bottom_boundary_condition_ = std::move(rep_stream);
    
    auto press_closed = std::make_unique<ClosedBoundaryCondition>();
    press_closed->location_ = BoundaryLocation::TOP;
    step_press.top_boundary_condition_ = std::move(press_closed);

    // CONFIGURE CYCLE — run to cyclic steady state (Perez 2019: <1% component mass-balance
    // error for 5 consecutive cycles, ~80-150 cycles to CSS). Minimum 5 cycles, cap 250.
    ConfigureCycle(250);
    data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
    data.settings.css.min_cycles_ = 5;

    // KPI: Feed(0)@Bottom, Product: Evacuation(2)@Bottom, Product component: CO2(0)
    ConfigureKPI(0, {0, 3}, {BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM}, {2}, {BoundaryLocation::BOTTOM});

    data.settings.max_step = 2.0;

    // The thermocouple histories of the figure, over the whole run.
    CoupledSolver solver{data};
    ThermocoupleTraces thermocouples;
    thermocouples.Attach(solver, data);

    std::string error{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;

    bool verbose = false;
    int retval = solver.IntegrateCycle(data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";

    // solver.PrintStatistics();

    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    // --- CO2 purity/recovery at CSS vs Perez (2019) Table 3, Exp C1 (Model 83.4% / 68.2%) ---
    // Basic 4-step cycle: Feed(0), Blowdown(1), Evacuation(2), Pressurisation(3).
    // CO2 product leaves at the BOTTOM during Evacuation; CO2 is fed at the BOTTOM during
    // both Feed and (feed-)Pressurisation. Evaluated at the last (CSS) cycle.
    {
      const EquationLog& eq_log = solver.GetLog();
      const BoundaryLog& b_log = solver.GetBoundaryLog();
      const auto& cyc = eq_log.sys_data.cycle_index_set_;
      int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
      KPIParams kpi(eq_log, b_log);
      kpi.product_comp_ = "CarbonDioxide";
      kpi.cycle_index_ = last_cycle;
      kpi.feed_endpoints = KpiEndpointsForFaces(data.cycle,
        { { 0, BoundaryLocation::BOTTOM }, { 3, BoundaryLocation::BOTTOM } });
      kpi.product_endpoints = KpiEndpointsForFaces(data.cycle,
        { { 2, BoundaryLocation::BOTTOM } });
      double purity = CalculatePurity(kpi) * 100.0;
      double recovery = CalculateRecovery(kpi) * 100.0;
      std::cout << "\n[KPI] Perez 2019 ConfigC1 | cycles run = " << (last_cycle + 1)
                << " | CO2 purity = " << purity << " % (paper 83.4) | CO2 recovery = "
                << recovery << " % (paper 68.2)\n" << std::endl;
      // Fig. 6c starts at the pressurisation: Pressurisation(3), Feed(0), Blowdown(1), Evacuation(2).
      ValidatePerez("ConfigC1", purity, recovery, &solver, &data, &kPerezC1Profiles, &thermocouples);
      PrintAttribution("ConfigC1", kpi, last_cycle + 1, purity, recovery);
    }

    if (!EvacuationWeightOverridden()) {
      SaveResultsAsExample("Perez2019_C1", solver);
    }
  }

  // Remaining Table 3 experiments via the shared runners.
  // 4-step: A, B (C is ConfigC1 above). LPP: E, F (D is ConfigD1 above).
  TEST_F(Perez2019Test, ConfigA) {
    RunPerez4Step("Perez2019_A", "Config A", 99, 0.207, 0.060e5, 0.032e5, 19, 57, 30, 99.3, 60.0);
  }
  TEST_F(Perez2019Test, ConfigB) {
    RunPerez4Step("Perez2019_B", "Config B", 99, 0.146, 0.072e5, 0.032e5, 19, 57, 30, 95.2, 64.1);
  }
  TEST_F(Perez2019Test, ConfigE) {
    RunPerezLPP("Perez2019_E", "Config E", 140, 0.059, 0.091e5, 0.031e5, 21, 167, 27.5, 90.4, 91.1);
  }
  TEST_F(Perez2019Test, ConfigF) {
    RunPerezLPP("Perez2019_F", "Config F", 117, 0.061, 0.134e5, 0.032e5, 21, 167, 27.5, 79.9, 94.6);
  }

} // namespace adsim
