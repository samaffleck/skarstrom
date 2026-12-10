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

// Paper fixture (Ward et al. 2022) — see README.md in this folder.
#include "../../fixtures/user_data_test.h"
#include "../../fixtures/validation_metrics.h"
#include <limits>

namespace adsim {

  namespace {
    // Validation tolerances = measured error x 1.1, rounded up (front times at
    // least 0.2 %). Measured 2026-12-03 with the paper's values and model forms, Eq. A4's
    // sensible-heat term (isosteric_rt_sensible) and Table 1's printed D_m
    // (nothing fitted). Two references (README "Two references"): the measured
    // circles of Fig. 2 ("_exp") and the paper's model lines.
    struct WardTol {
      double y, T, t50, flow;                  // vs the paper's model lines
      double y_exp, T_exp, t50_exp, flow_exp;  // vs the measured circles
    };
    // Q50ccm measured: model y 0.1911, T 0.478 K, front 0.01934, flow 0.1876 | experiment y 0.384, T 0.653 K, front 0.04722, flow 0.2604
    constexpr WardTol kTol50{0.22, 0.53, 0.022, 0.21, 0.43, 0.72, 0.052, 0.29};
    // Q100ccm measured: model y 0.1126, T 0.346 K, front 0.01428, flow 0.1135 | experiment y 0.3489, T 0.988 K, front 0.04969, flow 0.1909
    constexpr WardTol kTol100{0.13, 0.39, 0.016, 0.13, 0.39, 1.1, 0.055, 0.21};
    // Q200ccm measured: model y 0.05844, T 0.414 K, front 0.006865, flow 0.08729 | experiment y 0.2396, T 1 K, front 0.05931, flow 0.1005
    constexpr WardTol kTol200{0.065, 0.46, 0.0076, 0.097, 0.27, 1.2, 0.066, 0.12};
    // The measured fronts are pinned to about +-20 s (50 ccm) and +-40 s
    // (100, 200 ccm) by the circles on either side of them (data README).

    // The paper's model forms (WP10 audit, see README.md "Provenance"): its
    // dispersion coefficient is Eq. 4, D_L = 0.7 D_m + v_F r_p with the
    // constant D_m of Table 1 and the interstitial feed velocity, multiplied
    // by 4 (Sect. 3.2, "an optimal match to the experimental outlet
    // composition profiles"). Given as a constant per flow rate. The factor 4
    // was fitted by the authors to their outlet curves (their fit, not ours).

    // The paper's values (owner decision 2026-11-30: the paper's published
    // values, nothing fitted; the 2026-11 calibration had been fitted to the
    // paper's model lines, README.md "Calibration"). One assumption remains:
    constexpr double kAmbient = 293.0;          // **assumption**: T_a and the wall-end temperature [K].
                                                // Table 1 prints T_a = 291.4 K, but the paper's model lines
                                                // of Fig. 2 end at 292.9-293.0 K, which needs T_a = T_F
                                                // (README "293 K"); with 291.4 K the fronts are ~7 % late.
    constexpr double kSite2Capacity = 6.04;     // q_s,2 [mol/kg], Table 2
    constexpr double kDispersionFactor = 4.0;   // multiplies Eq. 4, Sect. 3.2
    constexpr double kHin50 = 77.5, kHin100 = 57.9, kHin200 = 45.2;  // h_in [W/(m2 K)], Table 6

    // D_m of CO2 in helium as Table 1 prints it, 0.605e-5 m2/s. This is about a
    // tenth of the binary diffusivity at 293 K and 1 bar (Chapman-Enskog:
    // 5.86e-5 m2/s), but it is the value the paper's simulations used: with it
    // the decks reproduce the paper's model lines to 0.35-0.5 K, with
    // 6.05e-5 only to 1.4-2.1 K (README "D_m"; owner decision 2026-12-03).
    constexpr double kDm = 0.605e-5;  // [m2/s]

    // The paper's LDF coefficient, Eqs. 6-7 with the constants of Table 1:
    // 1/k = r_p/(3 k_f) + tau_p r_p^2/(15 eps_p D_m), k_f = Sh D_m/(2 r_p),
    // Sh = 2 + 1.1 Sc^(1/3) Re^0.6, Re = 2 r_p u_s rho/mu, Sc = mu/(rho D_m),
    // rho = the CO2 density at p_F, T_F. Gives 4.93 / 5.26 / 5.64 1/s.
    // The decks store both values to 4 significant figures (kPaperLdf,
    // kPaperAxialConductivity), so that examples/ward_2022.py can give the same
    // numbers to the last bit; PaperValuesMatchTheirFormulas checks them.
    double PaperLdfFormula(double flow_ccm) {
      const double R = 8.314462618, rp = 1.5e-3, Di = 0.0189, Dm = kDm, mu = 1.72e-5;
      const double tau_p = 3.0, eps_p = 0.59, rho = 1e5 * 0.044 / (R * 293.0);
      const double us = flow_ccm * 1.666666666666667e-8 / (constants::kPI / 4.0 * Di * Di);
      const double Re = 2.0 * rp * us * rho / mu, Sc = mu / (rho * Dm);
      const double kf = (2.0 + 1.1 * std::cbrt(Sc) * std::pow(Re, 0.6)) * Dm / (2.0 * rp);
      return 1.0 / (rp / (3.0 * kf) + tau_p * rp * rp / (15.0 * eps_p * Dm));
    }

    // The paper's axial thermal conductivity, Eqs. 8-10 (Krupiczka plus
    // 0.75 k_g Pr Re) with its constant gas conductivity k_g = 9.38e-3 x 1.7307
    // W/(m K) (Table 1), eps = 0.456, k_s = 0.63, C_p,g = 840, mu = 1.72e-5.
    // Gives 0.0936 / 0.1038 / 0.1240 W/(m K).
    double PaperAxialConductivityFormula(double flow_ccm) {
      const double R = 8.314462618, rp = 1.5e-3, Di = 0.0189, eps = 0.456, mu = 1.72e-5;
      const double kg = 9.38e-3 * 1.730735, ks = 0.63, Cpg = 840.0, rho = 1e5 * 0.044 / (R * 293.0);
      const double us = flow_ccm * 1.666666666666667e-8 / (constants::kPI / 4.0 * Di * Di);
      const double Re = 2.0 * rp * us * rho / mu;
      const double n = 0.28 - 0.757 * std::log10(eps) - 0.057 * std::log10(ks / kg);
      return kg * std::pow(ks / kg, n) + 0.75 * kg * (Cpg * mu / kg) * Re;
    }
    double PaperLdf(int flow_ccm) { return flow_ccm == 50 ? 4.930 : flow_ccm == 100 ? 5.257 : 5.635; }  // [1/s]
    double PaperAxialConductivity(int flow_ccm) {                                                       // [W/(m K)]
      return flow_ccm == 50 ? 0.09363 : flow_ccm == 100 ? 0.1038 : 0.1240;
    }

    // The particle density rho_b / (1 - eps) of Table 1 (the decks used 799
    // before the calibration).
    constexpr double kParticleDensity = 435.0 / 0.544;  // [kg/m3], Table 1: rho_b = 435, eps = 0.456

    double PaperDispersion(double flow_ccm) {
      const double Dm = kDm, rp = 1.5e-3, Di = 0.0189, eb = 0.456;
      const double Q = flow_ccm * 1.666666666666667e-8;
      const double vF = Q / (constants::kPI / 4.0 * Di * Di) / eb;
      return kDispersionFactor * (0.7 * Dm + vF * rp);
    }

    // Table 1: one constant heat capacity, 840 J/(kg-K), for the CO2/He gas
    // (and the adsorbed phase). Given to each component per kilogram, converted
    // with its own molar mass [kg/mol]: the engine mixes molar C_p by mole
    // fraction and divides by the mixture molar mass, so every mixture then has
    // exactly 840 J/(kg-K), as in the paper (He: 3.36 J/(mol-K), CO2: 36.97).
    void SetGasHeatCapacity(UserData& data) {
      data.fluid.gas_heat_capacity_mode_ = GasHeatCapacityMode::CONSTANT;
      data.fluid.gas_heat_capacity_["CarbonDioxide"] = 840.0 * 44.0098e-3;
      data.fluid.gas_heat_capacity_["Helium"] = 840.0 * 4.002602e-3;
    }
    // Heat released per mole adsorbed in the paper's energy balance (Eq. A4):
    // -dU_1 + R T with the site-1 internal energy of Table 2, at T_F = 293 K.
    constexpr double kPaperHeat = 29980.0 + 8.314462618 * 293.0;  // the MTC_Invariance check only
    // -dU_1 of Table 2: with the ISOSTERIC_RT_SENSIBLE convention the engine
    // releases -dU + R T + (Cp_gas - Cp_ads) T at the local state, as Eq. A4 does.
    constexpr double kPaperInternalEnergy = 29980.0;

    // What each digitised dataset measures (experimental_data.h), so the
    // saved decks can be compared with a run without further description.
    void BindWardData(ExperimentalData& exp) {
      for (auto& xy : exp.GetAllData()) {
        ObservableBinding b;
        if (xy.name.rfind("outlet_CO2_mole_fraction", 0) == 0) {
          b.kind = ObservableKind::Component;
          b.variable = "mole_fraction";
          b.component = "CarbonDioxide";
        } else if (xy.name.rfind("outlet_volumetric_flowrate", 0) == 0) {
          b.kind = ObservableKind::Bulk;
          b.variable = "volumetric_flow_rate";
        } else if (xy.name.rfind("temperature[K]_z=0.0715[m]", 0) == 0) {
          b.kind = ObservableKind::Bulk;
          b.variable = "temperature";
          b.location = ObservableLocation::Position;
          b.z = 0.0715;  // the thermocouple
        } else {
          ADD_FAILURE() << "unbound Ward dataset " << xy.name;
          continue;
        }
        xy.observable = b;
      }
    }
  }

  class Ward2022Test : public UserDataTest {
  public:
    // Quantitative comparison with Ward & Pini (2022), Adsorption 28:161-183,
    // doi:10.1007/s10450-022-00361-z, Fig. 2 (adsorption column, data of their
    // ref. [5]). Fig. 2 shows the measurements as open circles and the paper's
    // fitted 1D model as solid lines; both are digitised (core/data/ward_2022).
    // Outlet CO2 mole fraction (feed is pure CO2, so the RMSE is already
    // normalised), the thermocouple at z = 0.0715 m and the outlet volumetric
    // flow (at outlet conditions; normalised by the feed flow). The paper's
    // 95 % credibility intervals (Table 10) are recorded for context only. The
    // indicators follow Table 9: t_br is the time y_out reaches 0.5 and dT_ads
    // is the thermocouple maximum less the feed temperature.
    void ValidateWard(const CoupledSolver& solver, const std::string& case_name, int flow_ccm, const WardTol& tol) {
      using namespace validation;
      CaseReport report("ward_2022", case_name);
      const std::string q = std::to_string(flow_ccm);
      const std::string dir = "data/ward_2022/Qin=" + q + "/";               // measurements
      const std::string model_dir = "data/ward_2022/paper_model/Qin=" + q + "/";  // the paper's model lines
      const std::string model_src = "Fig. 2, paper's model (solid lines), digitised";
      const std::string exp_src = "Fig. 2, measurements (open circles), digitised";
      const double q_feed = flow_ccm * 1e-6 / 60.0;  // [m3/s]
      const Series y_sim = FaceMoleFraction(solver, "CarbonDioxide", 0, 0);
      const Series T_sim = CellVariableAt(solver, VariableType::TEMPERATURE, 0.0715, 0.286, 60);
      const Series f_sim = FaceVariable(solver, VariableType::VOLUMETRIC_FLOW_RATE, 0, 0, true);
      const Series y_mod = LoadSeriesCsv(model_dir + "outlet_CO2_mole_fraction[-]_Qin=" + q + "[ccm].csv");
      const Series T_mod = LoadSeriesCsv(model_dir + "temperature[K]_z=0.0715[m]_Qin=" + q + "[ccm].csv");
      const Series f_mod = LoadSeriesCsv(model_dir + "outlet_volumetric_flowrate_Qin=" + q + "[ccm].csv");
      const Series y_exp = LoadSeriesCsv(dir + "outlet_CO2_mole_fraction[-]_Qin=" + q + "[ccm].csv");
      const Series T_exp = LoadSeriesCsv(dir + "temperature[K]_z=0.0715[m]_Qin=" + q + "[ccm].csv");
      const Series f_exp = LoadSeriesCsv(dir + "outlet_volumetric_flowrate_Qin=" + q + "[ccm].csv");

      report.CheckCurve("outlet y_CO2 vs experiment", y_sim, y_exp, tol.y_exp, "-", exp_src, 1.0);
      report.CheckCrossingTime("CO2 front time (y_CO2 = 0.5) vs experiment", y_sim, y_exp, 0.5, tol.t50_exp, exp_src);
      report.CheckCurve("thermocouple T at z = 0.0715 m vs experiment", T_sim, T_exp, tol.T_exp, "K", exp_src);
      report.CheckCurve("outlet volumetric flow vs experiment", f_sim, f_exp, tol.flow_exp, "m3/s", exp_src, q_feed);

      report.CheckCurve("outlet y_CO2 vs paper model", y_sim, y_mod, tol.y, "-", model_src, 1.0);
      report.CheckCrossingTime("CO2 front time (y_CO2 = 0.5) vs paper model", y_sim, y_mod, 0.5, tol.t50, model_src);
      report.CheckCurve("thermocouple T at z = 0.0715 m vs paper model", T_sim, T_mod, tol.T, "K", model_src);
      report.CheckCurve("outlet volumetric flow vs paper model", f_sim, f_mod, tol.flow, "m3/s", model_src, q_feed);

      auto ccm = [](Series s) { for (double& v : s.y) v *= 60.0e6; return s; };  // m3/s -> cm3/min
      report.AddPanel("Outlet CO₂ mole fraction", "Time [s]", "Mole fraction [-]")
        .Simulated("CO₂", y_sim).PaperModel("CO₂", y_mod).Measured("CO₂", y_exp);
      report.AddPanel("Thermocouple at z = 7.15 cm", "Time [s]", "Temperature [K]")
        .Simulated("T", T_sim).PaperModel("T", T_mod).Measured("T", T_exp);
      report.AddPanel("Outlet flow", "Time [s]", "Flow at outlet conditions [cm³/min]")
        .Simulated("Flow", ccm(f_sim)).PaperModel("Flow", ccm(f_mod)).Measured("Flow", ccm(f_exp));

      auto ci_note = [](double v, double lo, double hi) {
        return std::string(v >= lo && v <= hi ? "inside" : "outside") + " the paper's 95% CI [" +
               JsonNumber(lo) + ", " + JsonNumber(hi) + "]";
      };
      const RefValue t_lo = Reference("ward_2022", case_name, "breakthrough_time_CI_low");
      const RefValue t_hi = Reference("ward_2022", case_name, "breakthrough_time_CI_high");
      RefValue t_mid = t_lo; t_mid.value = 0.5 * (t_lo.value + t_hi.value);
      const double t_br = CrossingTime(y_sim, 0.5);
      report.Info("breakthrough time (y_CO2,out = 0.5)", t_br, t_mid, "abs_error",
                  "reference = CI midpoint; simulated value " + ci_note(t_br, t_lo.value, t_hi.value) +
                  "; t_br = the time y_CO2,out reaches 0.5 (Table 9)");
      const RefValue d_lo = Reference("ward_2022", case_name, "temperature_rise_CI_low");
      const RefValue d_hi = Reference("ward_2022", case_name, "temperature_rise_CI_high");
      RefValue d_mid = d_lo; d_mid.value = 0.5 * (d_lo.value + d_hi.value);
      // Table 9: dT_ads = max_t T_tc(t) - T_F, against the FEED temperature
      // (293 K, Table 1), not the initial bed temperature (T_a = 291.4 K).
      const double T_F = Reference("ward_2022", "conditions", "feed_temperature").value;
      const double dT = T_sim.empty() ? 0.0 : MaxValue(T_sim) - T_F;
      report.Info("temperature rise at z = 0.0715 m", dT, d_mid, "abs_error",
                  "reference = CI midpoint; simulated value " + ci_note(dT, d_lo.value, d_hi.value) +
                  "; simulated = max T at the thermocouple minus T_F (Table 9)");
    }
  };

  TEST_F(Ward2022Test, Q100ccm) {
    data.info.title = "Ward 2022 - 100 ccm Flow Rate";
    data.info.description = "CO2 breakthrough curve test based on Ward et al. 2022 for activated carbon in a lab-scale test rig. "
                            "This is a binary CO2/He breakthrough simulation where the bed is initially saturated with helium and then fed with pure CO2. "
                            "The adsorbent uses the paper's dual-site Langmuir isotherm and its linear driving force coefficient (Eqs. 6-7). "
                            "The simulation includes coupled heat and mass transfer effects with wall heat transfer. "
                            "The measured outlet composition, thermocouple and outlet flow of Fig. 2 are included as experimental data. "
                            "Every value is the paper's own (nothing is fitted to the data); the ambient and wall-end temperature is 293 K, an assumption (Table 1 prints 291.4 K). "
                            "This configuration tests the medium flow rate condition (100 ccm/min) of three flow rates studied.";
    data.info.author = "Sam Affleck";
    
    AddComponents({ "CarbonDioxide", "Helium" }); // CO2/He experiment (Sect. 2)

    const double Di = 0.0189;

    auto [layer_id, ads_id] = AddLayer("Activated Carbon");
    auto& AC = GetLayer(layer_id);
    AC.domain_.length = 0.286;
    std::get<CylinderBed>(data.bed.shape_).diameter = Di;
    AC.particle_diameter_ = 0.003;
    AC.eb_ = 0.456;
    AC.domain_.n_cells = 60;
    AC.momentum_model_ = MomentumModel::BlakeKozeny; // Eq. A3

    auto& AC_ads = GetAdsorbent(ads_id);
    AC_ads.solid_density_ = kParticleDensity;
    AC_ads.heat_capacity_ = 1040;
    AC_ads.thermal_conductivity_ = 0.63;
    AC_ads.ep_ = 0.0; // 0.59

    // Aluminium column: pure aluminium's properties, not a preset alloy, so a Custom material.
    data.bed.wall_.ApplyMaterial(WallMaterial::Custom);
    data.bed.wall_.heat_capacity_ = 902;
    data.bed.wall_.density_ = 2700;
    data.bed.wall_.thermal_conductivity_ = 205;
    data.bed.wall_.thickness_ = 3.25e-3;
    data.bed.ambient_temperature_ = kAmbient; // assumption (see kAmbient); Table 1: T_a = 291.4 K
    // Table 4, "tight thermal contact": the wall ends are held at T_a.
    auto wall_bc = std::make_unique<WallTemperatureBoundaryConditionFixed>();
    wall_bc->temperature_ = kAmbient;
    data.bed.equations_.wall_temperature_boundary_condition_ = std::move(wall_bc);
    data.fluid.adsorbed_heat_capacity_["CarbonDioxide"] = 36.96;
    SetGasHeatCapacity(data);

    auto dsl_co2 = std::make_unique<DualSiteLangmuirIsotherm_Concentration>("CarbonDioxide");
    dsl_co2->params_["CarbonDioxide"].m1 = 0.418;
    dsl_co2->params_["CarbonDioxide"].b1 = 2.05e-6;
    dsl_co2->params_["CarbonDioxide"].q1 = 29980;
    dsl_co2->params_["CarbonDioxide"].m2 = kSite2Capacity;
    dsl_co2->params_["CarbonDioxide"].b2 = 3.32e-6;
    dsl_co2->params_["CarbonDioxide"].q2 = 20367;
    AddIsotherm({ "CarbonDioxide" }, ads_id, std::move(dsl_co2));

    AddLinearDrivingForceModel(ads_id, "CarbonDioxide", PaperLdf(100)); // Eqs. 6-7
    AddLinearDrivingForceModel(ads_id, "Helium", 0.0);

    data.fluid.heat_of_adsorption_convention_ = HeatOfAdsorptionConvention::ISOSTERIC_RT_SENSIBLE; // Eq. A4
    SetHOA(ads_id, "CarbonDioxide", kPaperInternalEnergy);
    SetHOA(ads_id, "Helium", 0.0);

    auto& layer = GetLayer(layer_id);
    auto disp = std::make_unique<DispersionModelConstant>();
    disp->dispersion_coefficient_ = PaperDispersion(100);
    layer.equations_.dispersion_model_ = std::move(disp);
    auto heat_disp = std::make_unique<HeatDispersionModelConstant>();
    heat_disp->dispersion_coefficient_ = PaperAxialConductivity(100); // Eqs. 8-10
    layer.equations_.heat_dispersion_model_ = std::move(heat_disp);

    AddConstantInternalHeatTransferCoefficientModel(kHin100, layer_id);
    auto ihtc = std::make_unique<ExternalHeatTransferModel_Holman>();
    ihtc->c = 0.027;
    ihtc->m = 0.8;
    ihtc->n = 1.0/3.0;
    ihtc->external_velocity = 0.5;
    layer.equations_.external_heat_transfer_model_ = std::move(ihtc);

    AddInitialConditions(  // bed and wall start at Table 1's T_a (the thermocouple's first reading)
      1.0e5, 291.4, 291.4,
      {
        {"CarbonDioxide", 0.0 },
        {"Helium", 1.0 }
      }
    );

    AddStep("Feed", 3000.0);

    const double volumetric_flowrate_ccm = 100;
    const double volumetric_flowrate_m3_s = volumetric_flowrate_ccm * 1.666666666666667e-8;

    Step& step_feed = data.cycle.GetStep("Feed");
    auto feed_inlet_stream = CreateNoValveInletStream(
      CreateVolumeFlowBC(volumetric_flowrate_m3_s),
      {
        {"CarbonDioxide", 1.0 },
        {"Helium", 0.0 }
      },
      293.0
    );
    feed_inlet_stream->name_ = "CO2 Inlet";
    
    auto feed_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed_flow_bc->direction_ = BoundaryDirection::INLET;
    feed_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed_flow_bc->streams_.push_back(std::move(feed_inlet_stream));
    step_feed.bottom_boundary_condition_ = std::move(feed_flow_bc);

    auto feed_pressure_out = std::make_unique<PressureBoundaryCondition>();
    feed_pressure_out->direction_ = BoundaryDirection::OUTLET;
    feed_pressure_out->location_ = BoundaryLocation::TOP;
    feed_pressure_out->pressure_ = CreateConstantBoundaryValue(1e5);
    feed_pressure_out->mole_fraction_["CarbonDioxide"] = 0.0;
    feed_pressure_out->mole_fraction_["Helium"] = 1.0;
    step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;  // the deck has no CSS check

    SaveExperimentalData("data/ward_2022/Qin=100");
    BindWardData(data.exp_data_);

    CoupledSolver solver{data};

    std::string error{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
    
    bool verbose = false;
    int retval = solver.IntegrateCycle(data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";
    
    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";


    SaveResultsAsExample("Ward2022_Q100ccm", solver);

    ValidateWard(solver, "Q100ccm", 100, kTol100);
  }

  TEST_F(Ward2022Test, Q50ccm) {
    data.info.title = "Ward 2022 - 50 ccm Flow Rate";
    data.info.description = "CO2 breakthrough curve test based on Ward et al. 2022 for activated carbon in a lab-scale test rig. "
                            "This is a binary CO2/He breakthrough simulation where the bed is initially saturated with helium and then fed with pure CO2. "
                            "The adsorbent uses the paper's dual-site Langmuir isotherm and its linear driving force coefficient (Eqs. 6-7). "
                            "The simulation includes coupled heat and mass transfer effects with wall heat transfer. "
                            "The measured outlet composition, thermocouple and outlet flow of Fig. 2 are included as experimental data. "
                            "Every value is the paper's own (nothing is fitted to the data); the ambient and wall-end temperature is 293 K, an assumption (Table 1 prints 291.4 K). "
                            "This configuration tests the low flow rate condition (50 ccm/min) of three flow rates studied.";
    data.info.author = "Sam Affleck";
    
    AddComponents({ "CarbonDioxide", "Helium" }); // CO2/He experiment (Sect. 2)

    const double Di = 0.0189;

    auto [layer_id, ads_id] = AddLayer("Activated Carbon");
    auto& AC = GetLayer(layer_id);
    AC.domain_.length = 0.286;
    std::get<CylinderBed>(data.bed.shape_).diameter = Di;
    AC.particle_diameter_ = 0.003;
    AC.eb_ = 0.456;
    AC.domain_.n_cells = 60;
    AC.momentum_model_ = MomentumModel::BlakeKozeny; // Eq. A3

    auto& AC_ads = GetAdsorbent(ads_id);
    AC_ads.solid_density_ = kParticleDensity;
    AC_ads.heat_capacity_ = 1040;
    AC_ads.thermal_conductivity_ = 0.63;
    AC_ads.ep_ = 0.0;

    // Aluminium column: pure aluminium's properties, not a preset alloy, so a Custom material.
    data.bed.wall_.ApplyMaterial(WallMaterial::Custom);
    data.bed.wall_.heat_capacity_ = 902;
    data.bed.wall_.density_ = 2700;
    data.bed.wall_.thermal_conductivity_ = 205;
    data.bed.wall_.thickness_ = 3.25e-3;
    data.bed.ambient_temperature_ = kAmbient; // assumption (see kAmbient); Table 1: T_a = 291.4 K
    // Table 4, "tight thermal contact": the wall ends are held at T_a.
    auto wall_bc = std::make_unique<WallTemperatureBoundaryConditionFixed>();
    wall_bc->temperature_ = kAmbient;
    data.bed.equations_.wall_temperature_boundary_condition_ = std::move(wall_bc);
    data.fluid.adsorbed_heat_capacity_["CarbonDioxide"] = 36.96;
    SetGasHeatCapacity(data);

    auto dsl_co2 = std::make_unique<DualSiteLangmuirIsotherm_Concentration>("CarbonDioxide");
    dsl_co2->params_["CarbonDioxide"].m1 = 0.418;
    dsl_co2->params_["CarbonDioxide"].b1 = 2.05e-6;
    dsl_co2->params_["CarbonDioxide"].q1 = 29980;
    dsl_co2->params_["CarbonDioxide"].m2 = kSite2Capacity;
    dsl_co2->params_["CarbonDioxide"].b2 = 3.32e-6;
    dsl_co2->params_["CarbonDioxide"].q2 = 20367;
    AddIsotherm({ "CarbonDioxide" }, ads_id, std::move(dsl_co2));

    AddLinearDrivingForceModel(ads_id, "CarbonDioxide", PaperLdf(50)); // Eqs. 6-7
    AddLinearDrivingForceModel(ads_id, "Helium", 0.0);

    data.fluid.heat_of_adsorption_convention_ = HeatOfAdsorptionConvention::ISOSTERIC_RT_SENSIBLE; // Eq. A4
    SetHOA(ads_id, "CarbonDioxide", kPaperInternalEnergy);
    SetHOA(ads_id, "Helium", 0.0);

    auto& layer = GetLayer(layer_id);
    auto disp = std::make_unique<DispersionModelConstant>();
    disp->dispersion_coefficient_ = PaperDispersion(50);
    layer.equations_.dispersion_model_ = std::move(disp);
    auto heat_disp = std::make_unique<HeatDispersionModelConstant>();
    heat_disp->dispersion_coefficient_ = PaperAxialConductivity(50); // Eqs. 8-10
    layer.equations_.heat_dispersion_model_ = std::move(heat_disp);

    AddConstantInternalHeatTransferCoefficientModel(kHin50, layer_id);
    auto ihtc = std::make_unique<ExternalHeatTransferModel_Holman>();
    ihtc->c = 0.027;
    ihtc->m = 0.8;
    ihtc->n = 1.0/3.0;
    ihtc->external_velocity = 0.5;
    layer.equations_.external_heat_transfer_model_ = std::move(ihtc);

    AddInitialConditions(  // bed and wall start at Table 1's T_a (the thermocouple's first reading)
      1.0e5, 291.4, 291.4,
      {
        {"CarbonDioxide", 0.0 },
        {"Helium", 1.0 }
      }
    );

    AddStep("Feed", 3000.0);

    const double volumetric_flowrate_ccm = 50;
    const double volumetric_flowrate_m3_s = volumetric_flowrate_ccm * 1.666666666666667e-8;
    
    Step& step_feed = data.cycle.GetStep("Feed");
    auto feed_inlet_stream = CreateNoValveInletStream(
      CreateVolumeFlowBC(volumetric_flowrate_m3_s),
      {
        {"CarbonDioxide", 1.0 },
        {"Helium", 0.0 }
      },
      293.0
    );
    feed_inlet_stream->name_ = "CO2 Inlet";
    
    auto feed_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed_flow_bc->direction_ = BoundaryDirection::INLET;
    feed_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed_flow_bc->streams_.push_back(std::move(feed_inlet_stream));
    step_feed.bottom_boundary_condition_ = std::move(feed_flow_bc);

    auto feed_pressure_out = std::make_unique<PressureBoundaryCondition>();
    feed_pressure_out->direction_ = BoundaryDirection::OUTLET;
    feed_pressure_out->location_ = BoundaryLocation::TOP;
    feed_pressure_out->pressure_ = CreateConstantBoundaryValue(1e5);
    feed_pressure_out->mole_fraction_["CarbonDioxide"] = 0.0;
    feed_pressure_out->mole_fraction_["Helium"] = 1.0;
    step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;  // the deck has no CSS check

    SaveExperimentalData("data/ward_2022/Qin=50");
    BindWardData(data.exp_data_);

    CoupledSolver solver{data};

    std::string error{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
    
    bool verbose = false;
    int retval = solver.IntegrateCycle(data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";

    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    // solver.PrintStatistics();
    SaveResultsAsExample("Ward2022_Q50ccm", solver);

    ValidateWard(solver, "Q50ccm", 50, kTol50);
  }

  TEST_F(Ward2022Test, Q200ccm) {
    data.info.title = "Ward 2022 - 200 ccm Flow Rate";
    data.info.description = "CO2 breakthrough curve test based on Ward et al. 2022 for activated carbon in a lab-scale test rig. "
                            "This is a binary CO2/He breakthrough simulation where the bed is initially saturated with helium and then fed with pure CO2. "
                            "The adsorbent uses the paper's dual-site Langmuir isotherm and its linear driving force coefficient (Eqs. 6-7). "
                            "The simulation includes coupled heat and mass transfer effects with wall heat transfer. "
                            "The measured outlet composition, thermocouple and outlet flow of Fig. 2 are included as experimental data. "
                            "Every value is the paper's own (nothing is fitted to the data); the ambient and wall-end temperature is 293 K, an assumption (Table 1 prints 291.4 K). "
                            "This configuration tests the high flow rate condition (200 ccm/min) of three flow rates studied.";
    data.info.author = "Sam Affleck";
    
    // Start with Q100 setup
    AddComponents({ "CarbonDioxide", "Helium" }); // CO2/He experiment (Sect. 2)

    const double Di = 0.0189;

    auto [layer_id, ads_id] = AddLayer("Activated Carbon");
    auto& AC = GetLayer(layer_id);
    AC.domain_.length = 0.286;
    std::get<CylinderBed>(data.bed.shape_).diameter = Di;
    AC.particle_diameter_ = 0.003;
    AC.eb_ = 0.456;
    AC.domain_.n_cells = 60;
    AC.momentum_model_ = MomentumModel::BlakeKozeny; // Eq. A3

    auto& AC_ads = GetAdsorbent(ads_id);
    AC_ads.solid_density_ = kParticleDensity;
    AC_ads.heat_capacity_ = 1040;
    AC_ads.thermal_conductivity_ = 0.63;
    AC_ads.ep_ = 0.0;

    // Aluminium column: pure aluminium's properties, not a preset alloy, so a Custom material.
    data.bed.wall_.ApplyMaterial(WallMaterial::Custom);
    data.bed.wall_.heat_capacity_ = 902;
    data.bed.wall_.density_ = 2700;
    data.bed.wall_.thermal_conductivity_ = 205;
    data.bed.wall_.thickness_ = 3.25e-3;
    data.bed.ambient_temperature_ = kAmbient; // assumption (see kAmbient); Table 1: T_a = 291.4 K
    // Table 4, "tight thermal contact": the wall ends are held at T_a.
    auto wall_bc = std::make_unique<WallTemperatureBoundaryConditionFixed>();
    wall_bc->temperature_ = kAmbient;
    data.bed.equations_.wall_temperature_boundary_condition_ = std::move(wall_bc);
    data.fluid.adsorbed_heat_capacity_["CarbonDioxide"] = 36.96;
    SetGasHeatCapacity(data);

    auto dsl_co2 = std::make_unique<DualSiteLangmuirIsotherm_Concentration>("CarbonDioxide");
    dsl_co2->params_["CarbonDioxide"].m1 = 0.418;
    dsl_co2->params_["CarbonDioxide"].b1 = 2.05e-6;
    dsl_co2->params_["CarbonDioxide"].q1 = 29980;
    dsl_co2->params_["CarbonDioxide"].m2 = kSite2Capacity;
    dsl_co2->params_["CarbonDioxide"].b2 = 3.32e-6;
    dsl_co2->params_["CarbonDioxide"].q2 = 20367;
    AddIsotherm({ "CarbonDioxide" }, ads_id, std::move(dsl_co2));

    AddLinearDrivingForceModel(ads_id, "CarbonDioxide", PaperLdf(200)); // Eqs. 6-7
    AddLinearDrivingForceModel(ads_id, "Helium", 0.0);

    data.fluid.heat_of_adsorption_convention_ = HeatOfAdsorptionConvention::ISOSTERIC_RT_SENSIBLE; // Eq. A4
    SetHOA(ads_id, "CarbonDioxide", kPaperInternalEnergy);
    SetHOA(ads_id, "Helium", 0.0);

    auto& layer = GetLayer(layer_id);
    auto disp = std::make_unique<DispersionModelConstant>();
    disp->dispersion_coefficient_ = PaperDispersion(200);
    layer.equations_.dispersion_model_ = std::move(disp);
    auto heat_disp = std::make_unique<HeatDispersionModelConstant>();
    heat_disp->dispersion_coefficient_ = PaperAxialConductivity(200); // Eqs. 8-10
    layer.equations_.heat_dispersion_model_ = std::move(heat_disp);

    AddConstantInternalHeatTransferCoefficientModel(kHin200, layer_id);
    auto ihtc = std::make_unique<ExternalHeatTransferModel_Holman>();
    ihtc->c = 0.027;
    ihtc->m = 0.8;
    ihtc->n = 1.0/3.0;
    ihtc->external_velocity = 0.5;
    layer.equations_.external_heat_transfer_model_ = std::move(ihtc);

    AddInitialConditions(  // bed and wall start at Table 1's T_a (the thermocouple's first reading)
      1.0e5, 291.4, 291.4,
      {
        {"CarbonDioxide", 0.0 },
        {"Helium", 1.0 }
      }
    );

    AddStep("Feed", 3000.0);

    const double volumetric_flowrate_ccm = 200;
    const double volumetric_flowrate_m3_s = volumetric_flowrate_ccm * 1.666666666666667e-8;
    
    Step& step_feed = data.cycle.GetStep("Feed");
    auto feed_inlet_stream = CreateNoValveInletStream(
      CreateVolumeFlowBC(volumetric_flowrate_m3_s),
      {
        {"CarbonDioxide", 1.0 },
        {"Helium", 0.0 }
      },
      293.0
    );
    feed_inlet_stream->name_ = "CO2 Inlet";
    
    auto feed_flow_bc = std::make_unique<FlowBoundaryCondition>();
    feed_flow_bc->direction_ = BoundaryDirection::INLET;
    feed_flow_bc->location_ = BoundaryLocation::BOTTOM;
    feed_flow_bc->streams_.push_back(std::move(feed_inlet_stream));
    step_feed.bottom_boundary_condition_ = std::move(feed_flow_bc);

    auto feed_pressure_out = std::make_unique<PressureBoundaryCondition>();
    feed_pressure_out->direction_ = BoundaryDirection::OUTLET;
    feed_pressure_out->location_ = BoundaryLocation::TOP;
    feed_pressure_out->pressure_ = CreateConstantBoundaryValue(1e5);
    feed_pressure_out->mole_fraction_["CarbonDioxide"] = 0.0;
    feed_pressure_out->mole_fraction_["Helium"] = 1.0;
    step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;  // the deck has no CSS check

    SaveExperimentalData("data/ward_2022/Qin=200");
    BindWardData(data.exp_data_);

    CoupledSolver solver{data};

    std::string error{};
    EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;
    
    bool verbose = false;
    int retval = solver.IntegrateCycle(data.cycle, verbose);
    EXPECT_GE(retval, 0) << "Solver did not complete";

    EXPECT_TRUE(IsMassConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsMolesConserved(solver.GetLog())) << "Mass is not conserved.";
    EXPECT_TRUE(IsComponentMolesConserved(solver.GetLog())) << "Component moles not conserved.";

    // solver.PrintStatistics();
    SaveResultsAsExample("Ward2022_Q200ccm", solver);

    ValidateWard(solver, "Q200ccm", 200, kTol200);
  }

  // Reproduces a suspected bug: the total CO2 accumulated in the bed should be
  // independent of the mass transfer coefficient (given sufficient simulation time
  // for both cases to reach equilibrium).  A left-shift in the breakthrough curve
  // when MTC is reduced suggests the equilibrium loading is being affected by the
  // MTC, which is physically incorrect.
  TEST(Ward2022PaperValues, PaperValuesMatchTheirFormulas) {
    for (int q : {50, 100, 200}) {
      EXPECT_NEAR(PaperLdf(q), PaperLdfFormula(q), 5e-4 * PaperLdfFormula(q)) << q << " ccm";
      EXPECT_NEAR(PaperAxialConductivity(q), PaperAxialConductivityFormula(q), 5e-4 * PaperAxialConductivityFormula(q))
          << q << " ccm";
    }
  }

  TEST_F(Ward2022Test, MTC_Invariance) {
    // Helper that configures the Ward 2022 Q=80 ccm setup on 'data' with a
    // given CO2 mass transfer coefficient, runs the solver, and returns the
    // total moles of CO2 accumulated (gas + solid) during the feed step.
    auto RunAndGetCO2Accumulated = [&](double co2_mtc, double step_time = 3000.0) -> double {
      // Reset fixture data to a clean state
      data = UserData{};
      SetUp();

      AddComponents({ "CarbonDioxide", "Helium" }); // CO2/He experiment (Sect. 2)

      const double Di = 0.0189;
      auto [layer_id, ads_id] = AddLayer("Activated Carbon");
      auto& AC = GetLayer(layer_id);
      AC.domain_.length = 0.286;
      std::get<CylinderBed>(data.bed.shape_).diameter = Di;
      AC.particle_diameter_ = 0.003;
      AC.eb_ = 0.456;
      AC.domain_.n_cells = 60;

      auto& AC_ads = GetAdsorbent(ads_id);
      AC_ads.solid_density_ = 799;
      AC_ads.heat_capacity_ = 1040;
      AC_ads.thermal_conductivity_ = 0.63;
      AC_ads.ep_ = 0.0;

      // Aluminium column: pure aluminium's properties, not a preset alloy, so a Custom material.
    data.bed.wall_.ApplyMaterial(WallMaterial::Custom);
    data.bed.wall_.heat_capacity_ = 902;
      data.bed.wall_.density_ = 2700;
      data.bed.wall_.thermal_conductivity_ = 205;
      data.bed.wall_.thickness_ = 3.25e-3;
      data.bed.ambient_temperature_ = 293;

      auto dsl_co2 = std::make_unique<DualSiteLangmuirIsotherm_Concentration>("CarbonDioxide");
      dsl_co2->params_["CarbonDioxide"].m1 = 0.418;
      dsl_co2->params_["CarbonDioxide"].b1 = 2.05e-6;
      dsl_co2->params_["CarbonDioxide"].q1 = 29980;
      dsl_co2->params_["CarbonDioxide"].m2 = 6.04;
      dsl_co2->params_["CarbonDioxide"].b2 = 3.32e-6;
      dsl_co2->params_["CarbonDioxide"].q2 = 20367;
      AddIsotherm({ "CarbonDioxide" }, ads_id, std::move(dsl_co2));

      AddLinearDrivingForceModel(ads_id, "CarbonDioxide", co2_mtc);
      AddLinearDrivingForceModel(ads_id, "Helium", 0.0);

      AddInitialConditions(
        1.0e5, 293.0, 293.0,
        {
          {"CarbonDioxide", 0.0 },
          {"Helium", 1.0 }
        }
      );

      AddStep("Feed", step_time);

      const double volumetric_flowrate_m3_s = 80.0 * 1.666666666666667e-8;

      Step& step_feed = data.cycle.GetStep("Feed");
      auto feed_inlet_stream = CreateNoValveInletStream(
        CreateVolumeFlowBC(volumetric_flowrate_m3_s),
        { {"CarbonDioxide", 1.0}, {"Helium", 0.0} },
        293.0
      );
      feed_inlet_stream->name_ = "CO2 Inlet";

      auto feed_flow_bc = std::make_unique<FlowBoundaryCondition>();
      feed_flow_bc->direction_ = BoundaryDirection::INLET;
      feed_flow_bc->location_ = BoundaryLocation::BOTTOM;
      feed_flow_bc->streams_.push_back(std::move(feed_inlet_stream));
      step_feed.bottom_boundary_condition_ = std::move(feed_flow_bc);

      auto feed_pressure_out = std::make_unique<PressureBoundaryCondition>();
      feed_pressure_out->direction_ = BoundaryDirection::OUTLET;
      feed_pressure_out->location_ = BoundaryLocation::TOP;
      feed_pressure_out->pressure_ = CreateConstantBoundaryValue(1e5);
      feed_pressure_out->mole_fraction_["CarbonDioxide"] = 0.0;
      feed_pressure_out->mole_fraction_["Helium"] = 1.0;
      step_feed.top_boundary_condition_ = std::move(feed_pressure_out);

      ConfigureCycle(1);
      data.settings.css.method_ = CSSMethod::NONE;  // the deck has no CSS check

      CoupledSolver solver{data};
      std::string error{};
      EXPECT_TRUE(data.PerformChecks(error)) << "System checks failed: " << error;

      int retval = solver.IntegrateCycle(data.cycle, false);
      EXPECT_GE(retval, 0) << "Solver did not complete (MTC=" << co2_mtc << ")";

      const auto& log = solver.GetLog();
      double gas   = CalculateComponentAccumulation_Volume(log, 0, 0, ComponentVariableType::COMPONENT_MOLAR_CONCENTRATION, "CarbonDioxide");
      double solid = CalculateComponentAccumulation_Mass(log, 0, 0, ComponentVariableType::ADSORBED_CONCENTRATION, "CarbonDioxide");
      double total = gas + solid;

      std::cout << "[MTC=" << co2_mtc << "] CO2 accumulated:"
                << "  gas="   << gas
                << "  solid=" << solid
                << "  total=" << total << "\n";

      return total;
    };

    double co2_high_mtc = RunAndGetCO2Accumulated(0.1, 3000.0);
    // Use much longer time for low MTC to allow solid to reach equilibrium.
    // For k=0.001, time constant = 1000 s, so 20000 s = 20 time constants.
    double co2_low_mtc  = RunAndGetCO2Accumulated(0.001, 20000.0);

    // At t=3000 s both cases have been running for hundreds of kinetic half-lives
    // (t_half = ln2/k = 69 s for k=0.01), so both beds should be at the same
    // equilibrium loading.  Any significant difference indicates a solver bug.
    double tolerance = 0.01 * std::max(std::abs(co2_high_mtc), std::abs(co2_low_mtc)); // 1 % relative
    EXPECT_NEAR(co2_high_mtc, co2_low_mtc, tolerance)
      << "Total CO2 accumulated differs between MTC=0.1 (" << co2_high_mtc
      << " mol) and MTC=0.01 (" << co2_low_mtc << " mol)."
      << " Difference = " << std::abs(co2_high_mtc - co2_low_mtc) << " mol.";
  }

} // namespace adsim
