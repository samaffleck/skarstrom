/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Liquid columns with a valve, a pump and the breakthrough KPIs:
//
//   * ValveColumnReachesTheIsaAndErgunPressures: water fed at a set
//     volumetric flow (its power logged by a liquid pump) leaves through a
//     liquid (ISA) valve to a fixed pressure. At steady state the outlet flow
//     is the inlet flow, the bed-side pressure of the valve is the downstream
//     pressure plus the ISA pressure drop of that flow (the law inverted),
//     each face drop is Ergun's, and the logged pump power is Q dp / eta.
//   * BreakthroughKpisOfAHenryColumn: a Henry breakthrough at a set
//     volumetric flow Q. The bed volumes treated are Q t / V_bed; the 50 %
//     breakthrough is at the stoichiometric bed volumes, eps_b + rho_b K (the
//     engine's voidage and bulk density); BV10 < BV50; the carbon use rate is
//     m_solid / (BV_x V_bed) at the breakthrough fraction; a run too short
//     to break through gives NaN; the gas deck gives NaN.

#include <cmath>
#include <string>

#include "../src/pch.h"
#include "adsim/solver/parameterisation.h"
#include "adsim/solver/calibration.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpis.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/objects/compressor.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/objects/valve.h"

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"

namespace adsim {

  class LiquidValvePumpKpiTest : public UserDataTest {
  protected:
    static constexpr const char* kWater = "Water";
    static constexpr const char* kSolute = "Methanol";
    static constexpr double kT = 298.15;      // [K]
    static constexpr double kLength = 0.2;    // [m]
    static constexpr double kDiameter = 0.05; // [m]
    static constexpr double kVoid = 0.4;
    static constexpr double kHenry = 1.0e-3;  // [m3/kg]: q = k c on a liquid
    static constexpr double kSolidDensity = 1000.0;  // [kg/m3]
    static constexpr double kQ = 3.0e-6;      // [m3/s] set volumetric feed

    // The column: water (and methanol, Henry) in an Ergun bed.
    void BuildColumn(FluidPhase phase = FluidPhase::LIQUID) {
      AddComponents({ kWater, kSolute });
      data.fluid.phase_ = phase;
      data.fluid.liquid_molar_volume_ = 1.8068e-5;
      data.fluid.liquid_expansivity_ = 2.57e-4;
      data.fluid.liquid_compressibility_ = 4.52e-10;

      auto [layer_id, ads_id] = AddLayer("Bed");
      auto& layer = GetLayer(layer_id);
      layer.momentum_model_ = MomentumModel::Ergun;
      layer.domain_.n_cells = 20;
      layer.domain_.length = kLength;
      layer.eb_ = kVoid;
      layer.particle_diameter_ = 1.0e-3;
      std::get<CylinderBed>(data.bed.shape_).diameter = kDiameter;

      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = kSolidDensity;
      ads.heat_capacity_ = 800.0;
      ads.thermal_conductivity_ = 0.5;
      ads.ep_ = 0.0;
      AddIsotherm({ kWater }, ads_id, std::make_unique<InertIsotherm>(kWater));
      auto henry = std::make_unique<HenryIsotherm>(kSolute);
      henry->params_[kSolute].k = kHenry;
      henry->params_[kSolute].Q = 0.0;
      AddIsotherm({ kSolute }, ads_id, std::move(henry));
      AddLinearDrivingForceModel(ads_id, kWater, 1.0);
      AddLinearDrivingForceModel(ads_id, kSolute, 1.0);
      SetHOA(ads_id, kWater, 0.0);
      SetHOA(ads_id, kSolute, 0.0);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      ConfigureCycle(1);
      data.settings.css.method_ = CSSMethod::NONE;
    }

    std::unique_ptr<BoundaryStream> Feed(double x_solute) {
      return CreateNoValveInletStream(CreateVolumeFlowBC(kQ), { {kWater, 1.0 - x_solute}, {kSolute, x_solute} }, kT);
    }
  };

  TEST_F(LiquidValvePumpKpiTest, ValveColumnReachesTheIsaAndErgunPressures) {
    constexpr double kPdown = 1.2e5;    // [Pa] after the valve
    constexpr double kPsuction = 1.0e5; // [Pa] the pump's source
    constexpr double kEta = 0.7;
    constexpr double kCv = 0.02;        // [US gpm/psi^0.5]
    BuildColumn();
    AddInitialConditions(kPdown + 2.0e4, kT, kT, { {kWater, 1.0}, {kSolute, 0.0} });
    AddStep("Feed", 100.0);

    auto feed = Feed(0.0);
    feed->name_ = "Feed in";
    auto pump = std::make_unique<LiquidPump>();
    pump->use_pump_ = true;
    pump->suction_pressure_ = kPsuction;
    static_cast<ConstantPumpEfficiencyModel*>(pump->efficiency_model_.get())->efficiency_ = kEta;
    feed->pump_ = std::move(pump);
    std::vector<std::unique_ptr<IBoundaryStream>> in;
    in.push_back(std::move(feed));
    AddFlowBC(std::move(in), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");

    auto valve = CreateValveOutletStream(CreateConstantBoundaryValue(kPdown), kCv);
    valve->name_ = "Valve out";
    valve->valve_.law_ = ValveLaw::LIQUID_ISA;
    std::vector<std::unique_ptr<IBoundaryStream>> out;
    out.push_back(std::move(valve));
    AddFlowBC(std::move(out), BoundaryLocation::TOP, BoundaryDirection::OUTLET, "Feed");

    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "the liquid valve column did not complete";
    const Equations& eq = solver.GetEquations();

    const BoundaryLog& b_log = solver.GetBoundaryLog();
    const StreamData* d_in = b_log.GetStreamData(0, 0, "Feed in");
    const StreamData* d_out = b_log.GetStreamData(0, 0, "Valve out");
    ASSERT_NE(d_in, nullptr);
    ASSERT_NE(d_out, nullptr);
    ASSERT_FALSE(d_out->molar_flow_.empty());

    // Steady state: what enters leaves (both logged with the velocity sign).
    const double n_in = d_in->molar_flow_.back();
    const double n_out = d_out->molar_flow_.back();
    EXPECT_GT(n_in, 0.0);
    EXPECT_NEAR(n_out / n_in, 1.0, 1e-6);

    // The bed-side pressure of the valve: P_down plus the ISA drop of that
    // flow, the law inverted, dp = (Q sqrt(SG p_u) / (N cv))^2.
    const auto eos = data.fluid.LiquidEquationOfState();
    const double P_valve = d_out->pressure_boundary_.back();
    const double T_valve = d_out->temperature_boundary_.back();
    const double C = eos.Concentration(P_valve, T_valve);
    const double sg = C * GetMolarMass(kWater) / Valve::kIsaReferenceDensity;
    const double q_out = n_out / C;
    const double dp_isa = std::pow(q_out * std::sqrt(sg * Valve::kIsaPressureUnit) / (Valve::kIsaFlowUnit * kCv), 2);
    std::cout << "[LiquidValve] valve dp " << P_valve - kPdown << " Pa (ISA inverted " << dp_isa << " Pa)"
              << std::endl;
    EXPECT_GT(dp_isa, 1e3);
    EXPECT_NEAR((P_valve - kPdown) / dp_isa, 1.0, 1e-4);

    // Ergun on each interior face at the feed velocity.
    const auto& log = solver.GetLog();
    const auto P_log = log.GetVariable(0, 0, VariableType::PRESSURE);
    const auto u_log = log.GetFaceVariable(0, 0, VariableType::VELOCITY);
    const auto& P = P_log.values.back();
    const auto& u = u_log.values.back();
    const auto& dv = eq.domain_vectors;
    const double area = M_PI * kDiameter * kDiameter / 4.0;
    const double u_feed = kQ / area;
    const double mu = LiquidViscosity(*FindLiquidProperties(kWater), kT);
    const size_t N = P.size();
    double worst = 0.0, ergun_total = 0.0;
    for (size_t f = 1; f + 2 < N; ++f) {
      EXPECT_NEAR(u[f] / u_feed, 1.0, 1e-5) << "face " << f;
      const double dx = 0.5 * (dv.cell_width[f] + dv.cell_width[f + 1]);
      const double rho = eos.Concentration(0.5 * (P[f] + P[f + 1]), kT) * GetMolarMass(kWater);
      const double ergun = dx * (mu * u_feed / dv.permeability[f] + dv.inertial_coefficient[f] * rho * u_feed * u_feed);
      worst = std::max(worst, std::abs((P[f] - P[f + 1]) / ergun - 1.0));
      ergun_total += ergun;
    }
    std::cout << "[LiquidValve] Ergun drop " << ergun_total << " Pa, max face error " << worst << std::endl;
    EXPECT_GT(ergun_total, 10.0);
    EXPECT_LT(worst, 1e-5);

    // The pump's logged power: W = n v(T_in, P_suction) (P_bed - P_suction) / eta.
    const double P_feed = d_in->pressure_boundary_.back();
    const double W = n_in * eos.MolarVolume(kPsuction, kT) * (P_feed - kPsuction) / kEta;
    EXPECT_NEAR(d_in->electrical_power_.back() / W, 1.0, 1e-10);
    EXPECT_GT(P_feed, P_valve);
  }

  // A Henry breakthrough at the set volumetric flow, the KPIs of methanol
  // tracked from the feed (bottom) to the outlet (top).
  class LiquidBreakthroughKpiTest : public LiquidValvePumpKpiTest {
  protected:
    static constexpr double kPout = 1.0e5;
    static constexpr double kFeedX = 0.01;
    // The stoichiometric bed volumes: the void plus the Henry capacity,
    // eps_b + rho_b K (rho_b = (1 - eps_b) rho_s: no particle pores).
    static constexpr double kRhoB = (1.0 - kVoid) * kSolidDensity;
    static constexpr double kBvStoich = kVoid + kRhoB * kHenry;

    void Build(double step_time, FluidPhase phase = FluidPhase::LIQUID) {
      BuildColumn(phase);
      AddInitialConditions(kPout, kT, kT, { {kWater, 1.0}, {kSolute, 0.0} });
      AddStep("Feed", step_time);
      std::vector<std::unique_ptr<IBoundaryStream>> in;
      in.push_back(Feed(kFeedX));
      AddFlowBC(std::move(in), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kPout), BoundaryLocation::TOP, "Feed",
                          { {kWater, 1.0}, {kSolute, 0.0} });
      ConfigureKPI(1, {0}, {BoundaryLocation::BOTTOM}, {0}, {BoundaryLocation::TOP});
    }

    KPIRecord Run(CoupledSolver& solver, const KPIConfig& config) {
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      const auto records = ComputeCycleKPIs(config, data.cycle.step_list_, solver.GetLog(), solver.GetBoundaryLog(), 0);
      EXPECT_EQ(records.size(), 1u);
      return records.empty() ? KPIRecord{} : records.front();
    }

    // The volume fed in bed volumes over a step of `time` at kQ.
    double BedVolumesFed(double time) const { return kQ * time / (M_PI * kDiameter * kDiameter / 4.0 * kLength); }
  };

  TEST_F(LiquidBreakthroughKpiTest, BreakthroughKpisOfAHenryColumn) {
    const double step = 3.0 * kBvStoich / BedVolumesFed(1.0);  // three stoichiometric fronts
    Build(step);
    CoupledSolver solver{data};
    const KPIRecord r = Run(solver, data.kpi_config);
    ASSERT_TRUE(r.valid);
    const double V_bed = PackedBedVolume(solver.GetLog().GetDomain());
    EXPECT_NEAR(V_bed / (M_PI * kDiameter * kDiameter / 4.0 * kLength), 1.0, 1e-12);

    // The volume fed: Q t (the inflow is converted at the face state the
    // logged sample reads, so only the inlet's temperature departure from
    // the bed end's enters, at the expansivity's scale).
    const double bv = BedVolumesFed(step);
    std::cout << "[LiquidKPIs] BV " << r.bed_volumes_treated << " (Q t / V_bed " << bv << "), trapezoid "
              << r.trapezoid_bed_volumes_treated << ", BV10 " << r.bv10 << ", BV50 " << r.bv50 << " (stoichiometric "
              << kBvStoich << "), CUR " << r.carbon_use_rate << " kg/m3" << std::endl;
    EXPECT_NEAR(r.bed_volumes_treated / bv, 1.0, 1e-7);
    EXPECT_NEAR(r.trapezoid_bed_volumes_treated / bv, 1.0, 1e-7);

    // The 50 % front at the stoichiometric bed volumes. Dispersion and the
    // LDF spread the front, not its centre.
    EXPECT_NEAR(r.bv50 / kBvStoich, 1.0, 0.05);
    EXPECT_LT(r.bv10, r.bv50);
    EXPECT_GT(r.bv10, 0.0);

    // The carbon use rate at the default fraction (0.1), then at 0.5.
    const double m_solid = kRhoB * V_bed;
    EXPECT_NEAR(r.carbon_use_rate / (m_solid / (r.bv10 * V_bed)), 1.0, 1e-9);
    KPIConfig half = data.kpi_config;
    half.breakthrough_fraction = 0.5;
    const auto r_half = ComputeCycleKPIs(half, data.cycle.step_list_, solver.GetLog(), solver.GetBoundaryLog(), 0);
    ASSERT_EQ(r_half.size(), 1u);
    EXPECT_NEAR(r_half[0].carbon_use_rate / (m_solid / (r.bv50 * V_bed)), 1.0, 1e-9);
    // Purity and recovery stay defined on a liquid deck.
    EXPECT_TRUE(std::isfinite(r.purity));
    EXPECT_TRUE(std::isfinite(r.recovery));
  }

  // ComputeKPIRMSE reads the breakthrough KPIs (they used to fall through the
  // switch as 0): the RMSE against the record's own value is zero, against a
  // shifted value it is the shift, and at another breakthrough fraction the
  // carbon use rate follows it.
  TEST_F(LiquidBreakthroughKpiTest, ComputeKPIRMSEReadsTheBreakthroughKpis) {
    Build(3.0 * kBvStoich / BedVolumesFed(1.0));
    CoupledSolver solver{data};
    const KPIRecord r = Run(solver, data.kpi_config);
    ASSERT_TRUE(r.valid);
    const auto* cfg = data.kpi_config.FirstTracked();
    ASSERT_NE(cfg, nullptr);
    const auto rmse = [&](KPIVariableType type, double value, double fraction) {
      XYData exp;
      exp.x = {0.0};
      exp.y = {value};
      return ComputeKPIRMSE(solver.GetLog(), solver.GetBoundaryLog(), exp, 0, type, cfg->product_component,
                            cfg->feed_endpoints, cfg->product_endpoints, cfg->recycle_endpoints, fraction);
    };
    const double f = data.kpi_config.breakthrough_fraction;
    EXPECT_NEAR(rmse(KPIVariableType::BED_VOLUMES_TREATED, r.bed_volumes_treated, f), 0.0, 1e-9);
    EXPECT_NEAR(rmse(KPIVariableType::BV10, r.bv10, f), 0.0, 1e-9);
    EXPECT_NEAR(rmse(KPIVariableType::BV50, r.bv50, f), 0.0, 1e-9);
    EXPECT_NEAR(rmse(KPIVariableType::CARBON_USE_RATE, r.carbon_use_rate, f), 0.0, 1e-9 * r.carbon_use_rate);
    EXPECT_NEAR(rmse(KPIVariableType::BV50, r.bv50 + 0.25, f), 0.25, 1e-9);
    // The carbon use rate at fraction 0.5 is the BV50 one.
    const double cur50 = r.carbon_use_rate * r.bv10 / r.bv50;
    EXPECT_NEAR(rmse(KPIVariableType::CARBON_USE_RATE, cur50, 0.5), 0.0, 1e-9 * cur50);
  }

  // A dataset bound to a liquid breakthrough KPI: the binding is accepted (the
  // KPIs are in the binding table), the simulated counterpart is the record's
  // value, and one calibration evaluation gives |model - data| as the RMSE.
  TEST_F(LiquidBreakthroughKpiTest, BreakthroughKpiDatasetsBindAndCalibrate) {
    Build(3.0 * kBvStoich / BedVolumesFed(1.0));
    CoupledSolver solver{data};
    const KPIRecord r = Run(solver, data.kpi_config);
    ASSERT_TRUE(r.valid);
    ASSERT_TRUE(std::isfinite(r.bv50));

    const struct { const char* name; double value; const char* unit; } kpis[] = {
      {"bed_volumes_treated", r.bed_volumes_treated, "-"},
      {"bv10", r.bv10, "-"},
      {"bv50", r.bv50, "-"},
      {"carbon_use_rate", r.carbon_use_rate, "kg/m3"},
    };
    for (const auto& k : kpis) {
      ObservableBinding b;
      b.kind = ObservableKind::Kpi;
      b.variable = k.name;
      b.component = kSolute;
      b.cycle_offset = -1;  // x is the 1-based cycle number
      XYData xy;
      xy.name = k.name;
      xy.x = {1.0};
      xy.y = {k.value + 0.25};
      std::string err;
      ASSERT_TRUE(NormaliseObservableBinding(b, xy, data.fluid.components_, err)) << k.name << ": " << err;
      EXPECT_EQ(ObservableSIUnit(b), k.unit);
      xy.observable = b;
      const SimulatedCounterpart s = SimulatedSeries(xy, solver.GetLog(), {r}, BedBoundarySources{});
      ASSERT_EQ(s.y.size(), 1u) << k.name;
      EXPECT_NEAR(s.y[0], k.value, 1e-12 * std::abs(k.value)) << k.name;
    }

    // One calibration evaluation: the BV50 dataset is 0.25 above the model.
    ObservableBinding b;
    b.kind = ObservableKind::Kpi;
    b.variable = "bv50";
    b.component = kSolute;
    b.cycle_offset = -1;
    XYData xy;
    xy.name = "BV50";
    xy.x = {1.0};
    xy.y = {r.bv50 + 0.25};
    std::string err;
    ASSERT_TRUE(NormaliseObservableBinding(b, xy, data.fluid.components_, err)) << err;
    xy.observable = b;
    data.exp_data_.GetAllData().push_back(xy);
    namespace cal = calibration;
    cal::Case c = cal::Case::FromData(data, {cal::Dataset("BV50")});
    cal::Problem problem({c}, {cal::Shared("layer[1].bed_void_fraction", 0.3, 0.5)});
    const cal::Evaluation e = cal::Evaluate(problem, {kVoid});
    ASSERT_TRUE(e.ok) << e.message;
    ASSERT_EQ(problem.Datasets().size(), 1u);
    EXPECT_TRUE(std::isfinite(e.objective));
    const SimulatedCounterpart s = SimulatedSeries(xy, solver.GetLog(), {r}, BedBoundarySources{});
    const DatasetComparison cmp = CompareWithSimulation(xy, s);
    EXPECT_EQ(cmp.points, 1u);
    EXPECT_NEAR(cmp.rmse, 0.25, 1e-9);
  }

  // Too short to reach 50 %: BV50 and the rate at 0.5 are NaN, BV is not.
  TEST_F(LiquidBreakthroughKpiTest, NotReachedIsNaN) {
    const double step = 0.4 * kBvStoich / BedVolumesFed(1.0);
    Build(step);
    data.kpi_config.breakthrough_fraction = 0.5;
    CoupledSolver solver{data};
    const KPIRecord r = Run(solver, data.kpi_config);
    EXPECT_NEAR(r.bed_volumes_treated / BedVolumesFed(step), 1.0, 1e-7);
    EXPECT_TRUE(std::isnan(r.bv50));
    EXPECT_TRUE(std::isnan(r.carbon_use_rate));
  }

  // A gas deck: the breakthrough KPIs are NaN, the others are computed.
  TEST_F(LiquidBreakthroughKpiTest, GasDecksGiveNaN) {
    Build(20.0, FluidPhase::GAS);
    CoupledSolver solver{data};
    const KPIRecord r = Run(solver, data.kpi_config);
    EXPECT_TRUE(r.valid);
    EXPECT_TRUE(std::isfinite(r.purity));
    EXPECT_TRUE(std::isnan(r.bed_volumes_treated));
    EXPECT_TRUE(std::isnan(r.trapezoid_bed_volumes_treated));
    EXPECT_TRUE(std::isnan(r.bv10));
    EXPECT_TRUE(std::isnan(r.bv50));
    EXPECT_TRUE(std::isnan(r.carbon_use_rate));
  }

} // namespace adsim
