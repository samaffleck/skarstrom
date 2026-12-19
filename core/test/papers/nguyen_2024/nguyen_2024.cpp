// ============================================================================
//  Nguyen, Shimizu & Rajendran (2025) - humid post-combustion CO2 capture by
//  VSA on CALF-20, Adsorption 31:45, doi:10.1007/s10450-025-00600-z.
//  The dry cases A0 (Case 1) and B0 (Case 2) of Table 1.
//
//  The paper is experimental (no model of its own). It uses the rig, the
//  columns and the CALF-20 of Nguyen et al. (2023), so the decks are the
//  Nguyen2023_Exp_VII deck (four-step LPP cycle, single-bed emulation, the
//  light-product connection and the N2 vents unchanged) at this paper's
//  conditions: P_H 0.96 bar, 22 C, and each case's t_ads, feed velocity, P_I
//  and P_L. Since 2026-12 the decks carry the three fixes of the Nguyen 2023
//  re-validation: check-valved vents, a molar feed and gas in the bed voids
//  only. See README.md (provenance table, model-form audit, attribution).
// ============================================================================

#define _USE_MATH_DEFINES
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>

#include "../../../src/pch.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpis.h"

#include <gtest/gtest.h>

#include "../nguyen_2023/nguyen_2023.h"
#include "../../fixtures/validation_metrics.h"

namespace adsim {

  class Nguyen2024Test : public Nguyen2023Test {};

  // A fresh fixture for each attribution run (the runs share one TEST_F).
  struct Nguyen2024Runner : Nguyen2024Test {
    Nguyen2024Runner() { SetUp(); }
    void TestBody() override {}
  };

  namespace {

    // Step times read from the measured CSS pressure history (SI Fig. A.2 (b)
    // for A0, Fig. A.7 (b) for B0; core/data/nguyen_2024/README.md "Step times
    // read from the figures"). Attribution only: the shipped decks keep the
    // VII deck's step times until the main text gives the schedule.
    struct FigureSchedule {
      double donor;     // [s] Feed 1 (LPP donor): start of the dip to the step down to the feed plateau
      double blowdown;  // [s] end of the feed plateau to P_I
      double evac;      // [s] P_I to the pressure minimum
      double press;     // [s] pressure minimum to P_H (0.96 bar); recorded, the runs use `donor`
      double idle;      // [s] P_H to the start of the next dip (column closed)
    };

    // Operating point of a Table 1 case.
    struct Nguyen2024Case {
      std::string id;         // "CaseA0"
      std::string label;      // example deck name
      std::string title;
      std::string description;
      double t_ads;           // [s] total adsorption time (Feed 1 + Feed 2)
      double v_interstitial;  // [m/s] feed velocity, read as interstitial
      double P_I;             // [Pa] end of blowdown
      double P_L;             // [Pa] end of evacuation
      int max_cycles;         // CSS cap
      std::string data_dir;   // digitised pressure history (core/data/nguyen_2024/)
      std::string figure;     // its SI figure
      FigureSchedule fig;     // step times read from that figure (attribution only)
    };

    // One-factor changes for the attribution runs (README "Attribution").
    struct Nguyen2024Variant {
      bool paper_decay = false;      // (1) F = exp(alpha t_step) from SI Table A.1
      bool measured_column = false;  // (2) L = 0.267 m, eps that holds 36.0 g
      bool si_properties = false;    // (3) D_m and mu of SI Table A.1
      bool blake_kozeny = false;     // (4) Blake-Kozeny (150) pressure drop
      bool idle_only = false;        // (5) deck steps + a closed idle step to the measured cycle time
      bool figure_schedule = false;  // (6) every step time from the SI figure, with the idle step
      bool pre_fix = false;          // (0) the deck before 2026-12: velocity feed, vents without
                                     //     a check valve, gas in the particle pores (eps_p 0.35)
      std::string Name() const {
        if (paper_decay) return "paper decay rates";
        if (measured_column) return "measured column";
        if (si_properties) return "SI D_m and mu";
        if (blake_kozeny) return "Blake-Kozeny";
        if (idle_only) return "idle step";
        if (figure_schedule) return "figure schedule";
        if (pre_fix) return "pre-2026-12 deck";
        return "deck";
      }
    };

    struct Nguyen2024Result {
      double purity = 0, recovery = 0, productivity = 0;  // %, %, mol/(m3 s)
      int cycles = 0;
      bool css = false;
      double wall_s = 0;
      double cycle_time = 0;   // [s]
      validation::Series pressure;  // top-end pressure over the last cycle [bar]
    };

    constexpr double kPH = 0.96e5;     // [Pa] Table 1 caption / p. 5: P_H = 0.96 bar
    constexpr double kT = 295.15;      // [K] Table 1 caption: 22 C
    constexpr double kMads = 36.0e-3;  // [kg] SI Table A.1
    constexpr double kRhoP = 570.0;    // [kg/m3] SI Table A.1
    constexpr double kEb = 0.4;        // bed voidage of the VII deck (SetUpNguyen2023)

    // Feed molar flow [mol/s]. Table 1 gives a feed velocity, read as interstitial
    // (README "Feed velocity"); the rig meters the feed with a mass-flow controller
    // (Nguyen 2023 SI Figs. S1-S9 (d), same rig). The deck feeds the moles of that
    // velocity at the feed conditions of this paper, P_H = 0.96 bar and 22 C,
    // n = P_H v eps A / (R T), as a molar flow.
    double FeedMolarFlow(double interstitial_vel, double eb, double diameter) {
      const double area = M_PI / 4.0 * diameter * diameter;
      return kPH * interstitial_vel * eb * area / (8.314462618 * kT);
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

    // Builds the Nguyen2023_Exp_VII deck structure (RunNguyen2023LPP in
    // ../nguyen_2023/nguyen_2023.cpp) at this paper's conditions, runs it to CSS
    // and returns the KPIs of the last cycle. Saves the deck when `label` is set.
    Nguyen2024Result RunNguyen2024(Nguyen2024Test& t, const Nguyen2024Case& c, const Nguyen2024Variant& v,
                                   bool save) {
      const std::string CO2 = "CarbonDioxide";
      const std::string N2 = "Nitrogen";
      t.data.info.title = c.title;
      t.data.info.description = c.description;
      t.data.info.author = "Sam Affleck";

      // Gas in the bed voids only (Nguyen 2023 SI Table S2, the same model and rig);
      // the pre-2026-12 deck held gas in the particle pores too (eps_p = 0.35).
      t.SetUpNguyen2023(v.pre_fix ? 0.35 : 0.0);

      // This paper's temperature (22 C) for the initial bed and wall and the
      // surroundings; P_H for the initial pressure. Feed-loaded start as VII.
      t.AddInitialConditions(kPH, kT, kT, { { CO2, 0.15 }, { N2, 0.85 } });
      t.data.bed.ambient_temperature_ = kT;

      auto& layer = t.data.bed.layers_.layers_.front();
      double eb = layer.eb_;
      if (v.measured_column) {
        // SI Table A.1: L = 0.267 m. The voidage that holds 36.0 g at
        // rho_p = 570 kg/m3: eps = 1 - m / (rho_p A L) = 0.3170.
        const double Di = std::get<CylinderBed>(t.data.bed.shape_).diameter;
        const double area = 0.25 * M_PI * Di * Di;
        layer.domain_.length = 0.267;
        eb = 1.0 - kMads / (kRhoP * area * 0.267);
        layer.eb_ = eb;
      }
      if (v.si_properties) {
        // SI Table A.1: D_m 1.496e-5 m2/s (printed unit "m s-2"), mu 1.812e-5 Pa s.
        // The dispersion uses each component's mixture-averaged D_m,i (the
        // Ruthven model has no D_m input); the macropore resistance takes the
        // table's value.
        std::vector<AdsorbentID> ids;
        for (const auto& [id, a] : t.data.adsorbent_directory.GetAll()) ids.push_back(id);
        for (AdsorbentID id : ids)
          for (auto& [comp, model] : t.data.adsorbent_directory.Get(id).adsorption_source_.mass_transfer_models_)
            if (auto* ldf = dynamic_cast<LinearDrivingForce*>(model.get()))
              if (auto* sr = dynamic_cast<MassTransferCoefficientSeriesResistance*>(ldf->mtc_model_.get()))
                sr->molecular_diffusion_coefficient_ = 1.496e-5;
        t.data.fluid.viscosity_mode_ = ViscosityMode::CONSTANT;
        t.data.fluid.viscosity_ = 1.812e-5;
      }
      if (v.blake_kozeny) layer.momentum_model_ = MomentumModel::BlakeKozeny;

      // [s] VII deck (the paper ends blowdown, evacuation and pressurisation on
      // pressure triggers; the main text gives the schedule).
      double press_time = 50;
      double feed1_time = press_time;
      double blowdown_time = 60;
      double evac_time = 40;
      double idle_time = 0;
      if (v.figure_schedule) {
        // The LPP donor (Feed 1) and receiver (Pressurisation) steps run at the same
        // time on the rig's two columns, and the engine connects them only if their
        // times are equal: both take the donor time of the figure. The receiver's
        // rise from the pressure minimum to P_H (c.fig.press) is longer by 2 s (A0)
        // and shorter by 8 s (B0); the difference goes to the idle step.
        press_time = c.fig.donor;
        feed1_time = c.fig.donor;
        blowdown_time = c.fig.blowdown;
        evac_time = c.fig.evac;
      }
      const double feed2_time = c.t_ads - feed1_time;
      if (v.figure_schedule || v.idle_only)
        idle_time = c.fig.donor + (c.t_ads - c.fig.donor) + c.fig.blowdown + c.fig.evac + c.fig.press + c.fig.idle -
                    (feed1_time + feed2_time + blowdown_time + evac_time + press_time);

      const std::string feed1 = "Feed 1", feed2 = "Feed 2", blowdown = "Blowdown", evacuation = "Evacuation",
                        press = "Pressurisation", idle = "Idle";
      t.AddStep(feed1, feed1_time);
      t.AddStep(feed2, feed2_time);
      t.AddStep(blowdown, blowdown_time);
      t.AddStep(evacuation, evac_time);
      t.AddStep(press, press_time);
      if (idle_time > 0) t.AddStep(idle, idle_time);

      const double feed_vel = c.v_interstitial * eb;  // superficial (pre-2026-12 velocity feed)
      const double feed_molar = FeedMolarFlow(c.v_interstitial, eb, std::get<CylinderBed>(t.data.bed.shape_).diameter);
      auto feed_bc = [&]() {
        return v.pre_fix ? t.CreateVelocityBC(feed_vel) : t.CreateMolarFlowBC(feed_molar);
      };
      const double ambient_valve_cv = 10.0;
      const std::unordered_map<std::string, double> inlet_mf = { { CO2, 0.15 }, { N2, 0.85 } };

      // Feed 1: feed in at the bottom; the top splits into the raffinate vent
      // and the light-product draw that pressurises the other column.
      Step& step_feed1 = t.data.cycle.GetStep(feed1);
      auto feed1_inlet = t.CreateNoValveInletStream(feed_bc(), inlet_mf, kT);
      feed1_inlet->name_ = "Feed 1 inlet";
      auto feed1_in = std::make_unique<FlowBoundaryCondition>();
      feed1_in->direction_ = BoundaryDirection::INLET;
      feed1_in->location_ = BoundaryLocation::BOTTOM;
      feed1_in->streams_.push_back(std::move(feed1_inlet));
      step_feed1.bottom_boundary_condition_ = std::move(feed1_in);

      auto feed1_vent = t.CreateValveOutletStream(t.CreateConstantBoundaryValue(kPH), ambient_valve_cv);
      feed1_vent->name_ = "Feed 1 ambient Stream";
      feed1_vent->mole_fraction[CO2] = 0.0;  // ambient gas (N2); never enters with the check valve
      feed1_vent->mole_fraction[N2] = 1.0;
      // Check valve: the vent only lets gas out. Without it the LPP draw pulled
      // ambient N2 in through the vent (Nguyen 2023 README "LPP over-recovery").
      feed1_vent->check_valve_ = !v.pre_fix;
      auto feed1_lpp = t.CreateNoValveOutletStream(t.CreateVelocityBC(0.0));
      feed1_lpp->name_ = "LPP Stream";

      // Feed 2: feed in, raffinate out through the vent.
      Step& step_feed2 = t.data.cycle.GetStep(feed2);
      auto feed2_inlet = t.CreateNoValveInletStream(feed_bc(), inlet_mf, kT);
      feed2_inlet->name_ = "Feed 2 inlet";
      auto feed2_in = std::make_unique<FlowBoundaryCondition>();
      feed2_in->direction_ = BoundaryDirection::INLET;
      feed2_in->location_ = BoundaryLocation::BOTTOM;
      feed2_in->streams_.push_back(std::move(feed2_inlet));
      step_feed2.bottom_boundary_condition_ = std::move(feed2_in);
      auto feed2_vent = t.CreateValveOutletStream(t.CreateConstantBoundaryValue(kPH), ambient_valve_cv);
      feed2_vent->name_ = "Feed 2 ambient Stream";
      feed2_vent->mole_fraction[CO2] = 0.0;
      feed2_vent->mole_fraction[N2] = 1.0;
      feed2_vent->check_valve_ = !v.pre_fix;  // outflow only, as Feed 1's
      auto feed2_out = std::make_unique<FlowBoundaryCondition>();
      feed2_out->direction_ = BoundaryDirection::OUTLET;
      feed2_out->location_ = BoundaryLocation::TOP;
      feed2_out->streams_.push_back(std::move(feed2_vent));
      step_feed2.top_boundary_condition_ = std::move(feed2_out);

      // Pressurisation by light product: P_L -> P_H at the top, connected to
      // the Feed 1 light-product draw.
      auto rep = t.CreatePressureInletBoundary(t.CreateLinearBoundaryValue(c.P_L, kPH, press_time),
                                               { { CO2, 0.0 }, { N2, 1.0 } }, kT);
      rep->location_ = BoundaryLocation::TOP;
      rep->direction_ = BoundaryDirection::INLET;
      auto endA = MakeEndpoint(t.data.cycle.GetStep(press), *rep);
      auto endB = MakeEndpoint(t.data.cycle.GetStep(feed1), *feed1_lpp);
      // An explicit pair id: the generated one is process-wide, so the saved deck
      // would depend on which tests ran before in the same process.
      MakeMutualConnection(endA, endB, 1);

      auto feed1_out = std::make_unique<FlowBoundaryCondition>();
      feed1_out->direction_ = BoundaryDirection::OUTLET;
      feed1_out->location_ = BoundaryLocation::TOP;
      feed1_out->streams_.push_back(std::move(feed1_vent));
      feed1_out->streams_.push_back(std::move(feed1_lpp));
      step_feed1.top_boundary_condition_ = std::move(feed1_out);

      // Blowdown: co-current (top) to P_I; bottom closed.
      Step& step_bd = t.data.cycle.GetStep(blowdown);
      auto bd = std::make_unique<PressureBoundaryCondition>();
      bd->direction_ = BoundaryDirection::OUTLET;
      bd->location_ = BoundaryLocation::TOP;
      auto bd_p = t.CreateExponentialBoundaryValue(c.P_I, blowdown_time);
      // SI Table A.1 alpha_BD = 0.153 1/s: F = exp(alpha t_step) = 9.7e3 over 60 s
      // (deck: F = 100, i.e. 0.077 1/s).
      if (v.paper_decay) bd_p->factor_ = std::exp(0.153 * blowdown_time);
      bd->pressure_ = std::move(bd_p);
      bd->mole_fraction_[CO2] = 0.0;
      bd->mole_fraction_[N2] = 1.0;
      step_bd.top_boundary_condition_ = std::move(bd);
      auto bd_closed = std::make_unique<ClosedBoundaryCondition>();
      bd_closed->location_ = BoundaryLocation::BOTTOM;
      step_bd.bottom_boundary_condition_ = std::move(bd_closed);

      // Evacuation: counter-current (bottom) to P_L; top closed.
      Step& step_ev = t.data.cycle.GetStep(evacuation);
      auto ev_closed = std::make_unique<ClosedBoundaryCondition>();
      ev_closed->location_ = BoundaryLocation::TOP;
      step_ev.top_boundary_condition_ = std::move(ev_closed);
      auto ev = std::make_unique<PressureBoundaryCondition>();
      ev->direction_ = BoundaryDirection::OUTLET;
      ev->location_ = BoundaryLocation::BOTTOM;
      auto ev_p = t.CreateExponentialBoundaryValue(c.P_L, evac_time);
      // SI Table A.1 alpha_EVAC = 0.075 1/s: F = exp(3) = 20.1 over 40 s
      // (deck: F = 100, i.e. 0.115 1/s).
      if (v.paper_decay) ev_p->factor_ = std::exp(0.075 * evac_time);
      ev->pressure_ = std::move(ev_p);
      ev->mole_fraction_[CO2] = 0.0;
      ev->mole_fraction_[N2] = 1.0;
      step_ev.bottom_boundary_condition_ = std::move(ev);

      Step& step_press = t.data.cycle.GetStep(press);
      step_press.top_boundary_condition_ = std::move(rep);
      auto press_closed = std::make_unique<ClosedBoundaryCondition>();
      press_closed->location_ = BoundaryLocation::BOTTOM;
      step_press.bottom_boundary_condition_ = std::move(press_closed);

      // Idle (attribution runs (5), (6) only): both ends closed while the partner
      // column of the rig runs its feed and evacuation (SI Figs. A.2 (b), A.7 (b):
      // the column holds near 1.0 bar).
      if (idle_time > 0) {
        Step& step_idle = t.data.cycle.GetStep(idle);
        auto idle_top = std::make_unique<ClosedBoundaryCondition>();
        idle_top->location_ = BoundaryLocation::TOP;
        step_idle.top_boundary_condition_ = std::move(idle_top);
        auto idle_bot = std::make_unique<ClosedBoundaryCondition>();
        idle_bot->location_ = BoundaryLocation::BOTTOM;
        step_idle.bottom_boundary_condition_ = std::move(idle_bot);
      }

      t.ConfigureCycle(c.max_cycles);
      t.data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
      t.data.settings.css.min_cycles_ = 5;
      // KPI as Eqs. 2-4: CO2 fed in Feed 1 and Feed 2 (bottom); product =
      // evacuation (bottom).
      t.ConfigureKPI(0, { 0, 1 }, { BoundaryLocation::BOTTOM, BoundaryLocation::BOTTOM }, { 3 },
                     { BoundaryLocation::BOTTOM });
      t.data.settings.max_step = 2.0;

      CoupledSolver solver{ t.data };
      std::string error{};
      EXPECT_TRUE(t.data.PerformChecks(error)) << "System checks failed: " << error;

      const auto t0 = std::chrono::steady_clock::now();
      int retval = solver.IntegrateCycle(t.data.cycle, false);
      Nguyen2024Result r;
      r.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      EXPECT_GE(retval, 0) << "Solver did not complete";
      EXPECT_TRUE(t.IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
      EXPECT_TRUE(t.IsMolesConserved(solver.GetLog())) << "Moles are not conserved.";
      EXPECT_TRUE(t.IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

      const EquationLog& eq_log = solver.GetLog();
      const auto& cyc = eq_log.sys_data.cycle_index_set_;
      const int last_cycle = cyc.empty() ? 0 : *cyc.rbegin();
      KPIParams kpi(eq_log, solver.GetBoundaryLog());
      kpi.product_comp_ = CO2;
      kpi.cycle_index_ = last_cycle;
      kpi.feed_endpoints = KpiEndpointsForFaces(t.data.cycle,
        { { 0, BoundaryLocation::BOTTOM }, { 1, BoundaryLocation::BOTTOM } });
      kpi.product_endpoints = KpiEndpointsForFaces(t.data.cycle, { { 3, BoundaryLocation::BOTTOM } });
      r.purity = CalculatePurity(kpi) * 100.0;
      r.recovery = CalculateRecovery(kpi) * 100.0;
      // Eq. 4: mol CO2 in the evacuation product per m3 of adsorbent
      // (m_ads / rho_p = 63.2 cm3) per cycle time.
      const double V_ads = kMads / kRhoP;
      r.productivity = CalculateComponentMolesInProduct(kpi) / (V_ads * eq_log.sys_data.total_cycle_time);
      r.cycles = last_cycle + 1;
      r.css = r.cycles < c.max_cycles;
      r.cycle_time = eq_log.sys_data.total_cycle_time;
      r.pressure = CyclePressure(solver, last_cycle, static_cast<int>(t.data.cycle.step_list_.size()));
      std::cout << "\n[KPI] " << c.label << " (" << v.Name() << ") | cycles run = " << r.cycles
                << " | purity = " << r.purity << " % | recovery = " << r.recovery
                << " % | productivity = " << r.productivity << " mol/(m3 s) | wall = " << r.wall_s << " s\n"
                << std::endl;
      if (save) {
        // The digitised pressure history (SI Fig. A.2 (b) or A.7 (b)) goes with the deck.
        t.SaveExperimentalData(c.data_dir);
        BindPressureData(t.data);
        t.SaveResultsAsExample(c.label, solver);
      }
      return r;
    }

    // Table 1 (p. 6), dry rows. Caps about 30 % above the measured CSS stop.
    // Figure schedules: core/data/nguyen_2024/README.md "Step times read from the figures".
    const Nguyen2024Case kA0{
      "CaseA0", "Nguyen2024_A0", "Nguyen 2024 - Case 1, dry (A0).",
      "Four-step LPP CO2/N2 VSA cycle on CALF-20, dry feed, case study 1 (A0) of Table 1 of "
      "https://doi.org/10.1007/s10450-025-00600-z, built from the Nguyen2023_Exp_VII deck at P_H = 0.96 bar and 22 C.",
      180, 0.081, 0.119e5, 0.032e5, 50,  // CSS after 38 cycles
      "data/nguyen_2024/Case_A0", "SI Fig. A.2 (b)",
      { 15.0, 24.8, 58.8, 17.0, 237.0 } };
    const Nguyen2024Case kB0{
      "CaseB0", "Nguyen2024_B0", "Nguyen 2024 - Case 2, dry (B0).",
      "Four-step LPP CO2/N2 VSA cycle on CALF-20, dry feed, case study 2 (B0) of Table 1 of "
      "https://doi.org/10.1007/s10450-025-00600-z, built from the Nguyen2023_Exp_VII deck at P_H = 0.96 bar and 22 C.",
      157, 0.024, 0.046e5, 0.031e5, 250,  // CSS after 189 cycles
      "data/nguyen_2024/Case_B0", "SI Fig. A.7 (b)",
      { 71.8, 75.1, 13.0, 63.7, 199.1 } };

    // Tolerances (README "Validation"): the measured error plus 15 %, at least
    // plus 0.1 pp (purity, recovery), 0.005 (relative productivity) or 0.01 bar
    // (pressure RMSE), rounded up to two significant figures.
    struct Nguyen2024Tol {
      double purity, recovery, productivity, p_rmse;
    };

    void Validate(const Nguyen2024Case& c, const Nguyen2024Result& r, const Nguyen2024Tol& tol,
                  const std::string& productivity_note) {
      using namespace validation;
      CaseReport report("nguyen_2024", c.id);
      report.CheckAbs("CO2 purity vs experiment", r.purity, Reference("nguyen_2024", c.id, "CO2_purity_exp"),
                      tol.purity);
      report.CheckAbs("CO2 recovery vs experiment", r.recovery, Reference("nguyen_2024", c.id, "CO2_recovery_exp"),
                      tol.recovery, "recovery excess: README \"Reading the agreement\"");
      report.CheckRel("CO2 productivity vs experiment", r.productivity,
                      Reference("nguyen_2024", c.id, "CO2_productivity_exp"), tol.productivity, productivity_note);
      // Pressure history vs the SI figure. The deck's cycle (step times of the VII
      // deck) is shorter than the measured one, which holds the column closed near
      // 1 bar while the partner column runs (README "Cycle schedule"); the RMSE is
      // over the measured points inside the simulated cycle.
      const Series measured = LoadSeriesCsv(c.data_dir + "/" +
                                            (c.id == "CaseA0" ? "pressure_FigA2b.csv" : "pressure_FigA7b.csv"));
      report.CheckCurve("column pressure over the CSS cycle vs experiment", r.pressure, measured, tol.p_rmse, "bar",
                        c.figure + " (P1 trace, digitised)");
      report.AddPanel("Column pressure over the CSS cycle (" + c.figure + ")", "Time [s]", "Pressure [bar]")
        .Simulated("P (top)", r.pressure).Measured("P1", measured);
    }

  }  // namespace

  TEST_F(Nguyen2024Test, CaseA0) {
    const auto r = RunNguyen2024(*this, kA0, {}, true);
    // measured (2026-12): 3.019 pp, 10.36 pp, 0.1961 rel | P 0.3278 bar
    Validate(kA0, r, { 3.5, 12, 0.23, 0.38 },
             "the printed value does not follow from the cycle time (README \"Productivity basis\")");
  }

  TEST_F(Nguyen2024Test, CaseB0) {
    const auto r = RunNguyen2024(*this, kB0, {}, true);
    // measured (2026-12): 1.203 pp, 7.707 pp, 0.02191 rel | P 0.2325 bar
    Validate(kB0, r, { 1.4, 8.9, 0.027, 0.27 }, "");
  }

  // Attribution runs (README "Attribution"): one change at a time, both cases.
  // Not part of the suite (16 runs to CSS, about 30 min); run with
  //   AdsorptionSimulatorTests --gtest_also_run_disabled_tests --gtest_filter='Nguyen2024Test.DISABLED_*'
  // from core/. Prints the KPIs; asserts nothing and saves no deck.
  TEST_F(Nguyen2024Test, DISABLED_Attribution) {
    std::vector<Nguyen2024Variant> variants(8);
    variants[1].pre_fix = true;
    variants[2].paper_decay = true;
    variants[3].measured_column = true;
    variants[4].si_properties = true;
    variants[5].blake_kozeny = true;
    variants[6].idle_only = true;
    variants[7].figure_schedule = true;
    std::cout << "\n| Case | Variant | Purity [%] | Recovery [%] | Productivity [mol/(m3 s)] | Cycles | Cycle [s] | "
                 "P RMSE [bar] |\n|---|---|---|---|---|---|---|---|\n";
    std::vector<std::string> rows;
    for (const auto* c : { &kA0, &kB0 }) {
      for (const auto& v : variants) {
        Nguyen2024Case cc = *c;
        cc.max_cycles = 2000;
        Nguyen2024Runner fresh;
        const auto r = RunNguyen2024(fresh, cc, v, false);
        const auto measured = validation::LoadSeriesCsv(
          c->data_dir + "/" + (c->id == "CaseA0" ? "pressure_FigA2b.csv" : "pressure_FigA7b.csv"));
        const double rmse = validation::CurveRMSE(r.pressure, measured);
        char buf[320];
        std::snprintf(buf, sizeof buf, "| %s | %s | %.2f | %.2f | %.4f | %d | %.1f | %.3f |", c->id.c_str(),
                      v.Name().c_str(), r.purity, r.recovery, r.productivity, r.cycles, r.cycle_time, rmse);
        rows.push_back(buf);
        std::cout << buf << std::endl;
      }
    }
    std::cout << "\n";
    for (const auto& row : rows) std::cout << row << "\n";
  }

}  // namespace adsim
