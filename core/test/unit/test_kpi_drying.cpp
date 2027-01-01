/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// test_kpi_drying.cpp
//
// The drying KPIs (solver/kpi_drying.h): product water content and dew point,
// against closed-form cases on hand-made endpoint logs (no solve), and on a
// short run whose outlet gas is known (a bed without adsorption, full of the
// feed gas). Also the dew point limits of the optimiser and the note for a
// condensation model below 0 degC.

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/objects/humidity.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/deck_warnings.h"
#include "adsim/solver/kpi_drying.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/operating_limits.h"
#include "adsim/solver/optimisation.h"
#include "adsim/solver/state.h"

namespace adsim {
namespace {

  constexpr double kAtm = 101325.0;
  const std::string kH2O = "Water";
  const std::string kN2 = "Nitrogen";

  // One logged step: a feed at the bottom and a product at the top with the
  // water fraction y, outflow n and pressure P at the times t.
  struct Rig {
    State run;
    Step step;
    EquationLog eq_log;
    BoundaryLog b_log;
    KPIConfig config;
    std::vector<Step> steps;

    void AddStream(IBoundaryCondition& bc, const std::string& name, const std::vector<double>& t,
                   const std::vector<double>& n, const std::vector<double>& P, const std::vector<double>& y) {
      static size_t next_id = 1000;
      auto s = std::make_unique<BoundaryStream>();
      s->name_ = name;
      s->endpoint_id_ = next_id++;
      StreamData& log = run.Endpoint(s->endpoint_id_).history;
      log.time_series_ = t;
      log.molar_flow_ = n;
      log.pressure_boundary_ = P;
      if (!y.empty()) log.mole_fraction_boundary_[kH2O] = y;
      for (size_t j = 0; j < t.size(); ++j) {
        const double yj = y.empty() ? 0.0 : y[j];
        if (!y.empty()) log.component_molar_flow_[kH2O].push_back(n[j] * yj);
        log.component_molar_flow_[kN2].push_back(n[j] * (1.0 - yj));
      }
      static_cast<FlowBoundaryCondition&>(bc).streams_.push_back(std::move(s));
    }

    // The quadrature integrals of the product endpoint, as the solver gives them.
    // (The trapezoid fallback averages two samples at one time, so it does not
    // hold for a jump.)
    void SetProductMoles(double total, double water) {
      const size_t id = static_cast<FlowBoundaryCondition&>(*step.top_boundary_condition_).streams_[0]->endpoint_id_;
      EndpointIntegrals& q = run.Endpoint(id).history.integrals_;
      q.valid = true;
      q.moles_out = total;
      q.component_out[kH2O] = water;
      q.component_out[kN2] = total - water;
      b_log.LogEndOfStep(step, run, 0, 0);
    }

    KPIRecord Compute() {
      const auto r = ComputeCycleKPIs(config, steps, eq_log, b_log, 0);
      EXPECT_EQ(r.size(), 1u);
      return r.at(0);
    }
  };

  std::shared_ptr<Rig> MakeRig(const std::vector<double>& t, const std::vector<double>& n,
                               const std::vector<double>& P, const std::vector<double>& y) {
    auto rig = std::make_shared<Rig>();
    auto top = std::make_unique<FlowBoundaryCondition>();
    top->location_ = BoundaryLocation::TOP;
    rig->AddStream(*top, "Product", t, n, P, y);
    rig->step.top_boundary_condition_ = std::move(top);
    auto bottom = std::make_unique<FlowBoundaryCondition>();
    bottom->location_ = BoundaryLocation::BOTTOM;
    rig->AddStream(*bottom, "Feed", t, std::vector<double>(t.size(), 2.0), P, std::vector<double>(t.size(), 0.01));
    rig->step.bottom_boundary_condition_ = std::move(bottom);

    rig->eq_log.sys_data.molar_mass[kN2] = 0.028;
    rig->eq_log.sys_data.total_cycle_time = 10.0;
    rig->b_log.sys_data.step_list_.push_back("Step");
    rig->b_log.LogEndOfStep(rig->step, rig->run, 0, 0);

    rig->config.SyncToComponents({kN2, kH2O});
    ComponentKPIConfig* c = rig->config.FindByComponent(kN2);
    c->tracked = true;
    c->SetFeed(0, "Feed", BoundaryLocation::BOTTOM, true);
    c->SetProduct(0, "Product", BoundaryLocation::TOP, true);
    rig->steps.push_back(rig->step);
    return rig;
  }

}  // namespace

// A constant outlet: every KPI is the value of that one gas.
TEST(KpiDrying, ConstantOutlet) {
  const double P = 7e5;
  const double y = humidity::MoleFractionFromFrostPoint(233.15, P);  // -40 degC frost point at the line pressure
  const KPIRecord r = MakeRig({0, 1, 4}, {1, 1, 1}, {P, P, P}, {y, y, y})->Compute();
  EXPECT_NEAR(r.product_water_ppmv, 1e6 * y, 1e-9 * 1e6 * y);
  for (double v : {r.product_dew_point, r.dew_point_mean, r.dew_point_max}) EXPECT_NEAR(v, 233.15, 1e-6);
  const double atm = humidity::FrostPoint(y, kAtm);
  EXPECT_LT(atm, 233.15 - 10.0);  // the expanded gas is drier
  for (double v : {r.product_dew_point_atm, r.dew_point_mean_atm, r.dew_point_max_atm}) EXPECT_NEAR(v, atm, 1e-6);
}

// A step change: 3 s dry at -60 degC, then 1 s wet at -20 degC. The time
// average is -50 degC, the maximum -20 degC, and the mixed product is the
// flow-weighted mean water content, whose dew point is well above the average.
TEST(KpiDrying, StepChange) {
  const double dry = humidity::MoleFractionFromFrostPoint(213.15, kAtm);
  const double wet = humidity::MoleFractionFromFrostPoint(253.15, kAtm);
  auto rig = MakeRig({0, 3, 3, 4}, {1, 1, 1, 1}, {kAtm, kAtm, kAtm, kAtm}, {dry, dry, wet, wet});
  rig->SetProductMoles(4.0, 3 * dry + wet);
  const KPIRecord r = rig->Compute();
  EXPECT_NEAR(r.dew_point_mean, 0.75 * 213.15 + 0.25 * 253.15, 1e-6);
  EXPECT_NEAR(r.dew_point_max, 253.15, 1e-6);
  const double mixed = 0.75 * dry + 0.25 * wet;
  EXPECT_NEAR(r.product_water_ppmv, 1e6 * mixed, 1e-6);
  EXPECT_NEAR(r.product_dew_point, humidity::FrostPoint(mixed, kAtm), 1e-6);
  EXPECT_GT(r.product_dew_point, r.dew_point_mean + 10.0);
  // The line pressure is 1 atm here.
  EXPECT_NEAR(r.dew_point_mean_atm, r.dew_point_mean, 1e-9);
}

// The mixed product counts moles, the time average counts time: double the
// flow in the wet second. Its pressure is the flow-weighted mean.
TEST(KpiDrying, FlowAndPressureWeights) {
  const double a = 1e-5, b = 1e-4, P1 = 2e5, P2 = 5e5;
  auto rig = MakeRig({0, 3, 3, 4}, {1, 1, 2, 2}, {P1, P1, P2, P2}, {a, a, b, b});
  rig->SetProductMoles(5.0, 3 * a + 2 * b);
  const KPIRecord r = rig->Compute();
  const double y = (3 * a + 2 * b) / 5;
  EXPECT_NEAR(r.product_water_ppmv, 1e6 * y, 1e-7);
  EXPECT_NEAR(r.product_dew_point, humidity::FrostPoint(y, (3 * P1 + 2 * P2) / 5), 1e-6);
  EXPECT_NEAR(r.dew_point_mean, 0.75 * humidity::FrostPoint(a, P1) + 0.25 * humidity::FrostPoint(b, P2), 1e-6);
}

// The quadrature integrals give the mixed product when they are there.
TEST(KpiDrying, MixedProductFromTheQuadratures) {
  auto rig = MakeRig({0, 1}, {1, 1}, {kAtm, kAtm}, {1e-4, 1e-4});
  rig->SetProductMoles(2.0, 1e-4);
  EXPECT_NEAR(rig->Compute().product_water_ppmv, 50.0, 1e-9);
}

// Supercooled water below 0 degC on request; no difference above it.
TEST(KpiDrying, FrostAndLiquidCurves) {
  const double cold = humidity::MoleFractionFromDewPoint(233.15, kAtm), warm = humidity::MoleFractionFromDewPoint(283.15, kAtm);
  auto rig = MakeRig({0, 1}, {1, 1}, {kAtm, kAtm}, {cold, cold});
  EXPECT_NEAR(rig->Compute().dew_point_max, humidity::FrostPoint(cold, kAtm), 1e-6);
  rig->config.dew_point_curve = DewPointCurve::LIQUID;
  const KPIRecord r = rig->Compute();
  for (double v : {r.product_dew_point, r.dew_point_mean, r.dew_point_max}) EXPECT_NEAR(v, 233.15, 1e-6);
  EXPECT_GT(humidity::FrostPoint(cold, kAtm), 233.15 + 3.0);
  for (auto curve : {DewPointCurve::FROST, DewPointCurve::LIQUID}) {
    auto w = MakeRig({0, 1}, {1, 1}, {kAtm, kAtm}, {warm, warm});
    w->config.dew_point_curve = curve;
    EXPECT_NEAR(w->Compute().dew_point_max, 283.15, 1e-6);
  }
}

// Dry gas counts at the floor: a mole fraction of 0, round-off below it, and a
// dew point under it, as a hygrometer that stops there. The series keep the
// true value, and have none for a mole fraction that is not positive.
TEST(KpiDrying, FloorForDryGas) {
  const double wet = humidity::MoleFractionFromFrostPoint(253.15, kAtm);
  auto rig = MakeRig({0, 1, 2, 2, 4}, {1, 1, 1, 1, 1}, {kAtm, kAtm, kAtm, kAtm, kAtm}, {0.0, -1e-15, 1e-12, wet, wet});
  rig->config.dew_point_floor = 193.15;  // -80 degC
  const KPIRecord r = rig->Compute();
  EXPECT_NEAR(r.dew_point_mean, 0.5 * (193.15 + 253.15), 1e-6);
  EXPECT_NEAR(r.dew_point_max, 253.15, 1e-6);

  const auto ppmv = rig->b_log.GetVariableData(0, 0, "Product", BoundaryVariableType::WATER_PPMV);
  const auto dew = rig->b_log.GetVariableData(0, 0, "Product", BoundaryVariableType::DEW_POINT);
  ASSERT_EQ(dew.variable_timeseries.size(), 5u);
  EXPECT_EQ(dew.units, "[K]");
  EXPECT_TRUE(std::isnan(dew.variable_timeseries[0]) && std::isnan(dew.variable_timeseries[1]));
  EXPECT_LT(dew.variable_timeseries[2], 193.15);
  EXPECT_NEAR(dew.variable_timeseries[4], 253.15, 1e-6);
  EXPECT_DOUBLE_EQ(ppmv.variable_timeseries[4], 1e6 * wet);

  // An all-dry product is at the floor, not undefined: an optimiser must be
  // able to score it. The floor is not below the curve's lowest temperature.
  auto dry = MakeRig({0, 1}, {1, 1}, {kAtm, kAtm}, {0.0, 0.0});
  const KPIRecord d = dry->Compute();
  EXPECT_EQ(d.product_water_ppmv, 0.0);
  for (double v : {d.product_dew_point, d.dew_point_mean, d.dew_point_max}) EXPECT_EQ(v, KPIConfig::kDefaultDewPointFloor);
  EXPECT_EQ(DewPointWithFloor(0.0, kAtm, DewPointCurve::LIQUID, 100.0), humidity::kLiquidMinTemperature);
}

// Gas that flows back into the bed is not product gas.
TEST(KpiDrying, BackflowDoesNotCount) {
  const double y = 1e-4, wet = 1e-2;
  const KPIRecord r =
      MakeRig({0, 1, 1, 2}, {-1, -1, 1, 1}, {kAtm, kAtm, kAtm, kAtm}, {wet, wet, y, y})->Compute();
  EXPECT_NEAR(r.dew_point_max, humidity::FrostPoint(y, kAtm), 1e-6);
  EXPECT_NEAR(r.dew_point_mean, humidity::FrostPoint(y, kAtm), 1e-6);
}

// No water in the product gas log: every drying KPI is NaN, and so are the
// series (one value per logged time); the other KPIs are not touched.
TEST(KpiDrying, UndefinedWithoutWater) {
  auto rig = MakeRig({0, 1}, {1, 1}, {kAtm, kAtm}, {});
  const KPIRecord r = rig->Compute();
  for (double v : {r.product_water_ppmv, r.product_dew_point, r.product_dew_point_atm, r.dew_point_mean,
                   r.dew_point_mean_atm, r.dew_point_max, r.dew_point_max_atm})
    EXPECT_TRUE(std::isnan(v));
  EXPECT_NEAR(r.purity, 1.0, 1e-12);
  const auto dew = rig->b_log.GetVariableData(0, 0, "Product", BoundaryVariableType::DEW_POINT_ATM);
  ASSERT_EQ(dew.variable_timeseries.size(), dew.time.size());
  for (double v : dew.variable_timeseries) EXPECT_TRUE(std::isnan(v));
}

// The dew point limit counts the excess in K, the water limit as a fraction of
// its target; both hold at the target, and an undefined measure is penalised.
TEST(KpiDrying, OptimiserLimitsAndConstraints) {
  OptimizationCostFunction cost;
  cost.AddObjective(kN2, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  cost.AddLimit(OptimisationLimitFromKey("dew_point"), 233.15, 2.0);
  cost.AddLimit(OptimisationLimitFromKey("water_ppmv"), 100.0, 3.0);
  cost.AddConstraint(kN2, KPITypeFromKey("dew_point_mean"), 223.15, 5.0, ConstraintSense::LESS_OR_EQUAL);
  PerComponentKPIValues kpis;
  kpis[kN2][KPIType::RECOVERY] = 0.9;
  kpis[kN2][KPIType::DEW_POINT_MEAN] = 220.0;  // holds

  OperatingLimitsReport report;
  StepOperatingSummary a, b;  // b has no product endpoint: NaN
  a.max_product_dew_point = 236.15;
  a.max_product_water_ppmv = 150.0;
  report.steps = {a, b};
  LimitMeasures m = MeasureLimits(report, true, true);
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis, &m), -0.9 + 2.0 * (236.15 - 233.15) + 3.0 * 0.5);
  EXPECT_DOUBLE_EQ(cost.Violation(kpis, &m), (236.15 - 233.15) + 0.5);

  m.dew_point = 233.15;
  m.water_ppmv = 100.0;
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis, &m), -0.9);
  kpis[kN2][KPIType::DEW_POINT_MEAN] = 224.15;
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis, &m), -0.9 + 5.0);

  m.dew_point = std::numeric_limits<double>::quiet_NaN();
  EXPECT_EQ(cost.ComputeCost(kpis, &m), kOptimisationPenaltyCost);
}

// ---- a run ---------------------------------------------------------------------

// Humid nitrogen through a bed that adsorbs nothing and starts full of the
// feed gas: the outlet gas is the feed gas at all times.
class KpiDryingRun : public UserDataTest {
protected:
  static constexpr double kY = 2e-4;
  LayerID layer_{};

  void Deck(double T) {
    AddComponents({kN2, kH2O});
    AddInitialConditions(kAtm, T, T, {{kN2, 1.0 - kY}, {kH2O, kY}});
    layer_ = AddLayer("Inert").first;
    GetLayer(layer_).domain_.n_cells = 10;
    AddConstantInternalHeatTransferCoefficientModel(0.0, layer_);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_);
    AddStep("Feed", 20.0);
    std::vector<std::unique_ptr<IBoundaryStream>> streams;
    streams.push_back(CreateNoValveInletStream(CreateVelocityBC(0.05), {{kN2, 1.0 - kY}, {kH2O, kY}}, T));
    AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
    AddPressureOutletBC(CreateConstantBoundaryValue(kAtm), BoundaryLocation::TOP, "Feed");
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;
    ConfigureKPI(0, {0}, {BoundaryLocation::BOTTOM}, {0}, {BoundaryLocation::TOP});
  }

  std::vector<std::string> Run(CoupledSolver& solver) {
    std::string error;
    EXPECT_TRUE(data.PerformChecks(error)) << error;
    std::vector<std::string> messages;
    solver.SetLogLevel(LogLevel::LOW);
    solver.SetMessageCallback([&messages](LogLevel, const std::string& msg) { messages.push_back(msg); });
    EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    return messages;
  }

  static int Notes(const std::vector<std::string>& messages) {
    int n = 0;
    for (const auto& m : messages) n += m.find("supercooled water, not ice") != std::string::npos;
    return n;
  }
};

TEST_F(KpiDryingRun, OutletIsTheFeedGas) {
  Deck(298.0);
  CoupledSolver solver{data};
  const auto messages = Run(solver);
  const double frost = humidity::FrostPoint(kY, kAtm);
  const auto& records = solver.GetKPIHistory().Cycle(0);
  ASSERT_EQ(records.size(), 1u);
  const KPIRecord& r = records[0];
  EXPECT_NEAR(r.product_water_ppmv, 200.0, 0.01);
  for (double v : {r.product_dew_point, r.product_dew_point_atm, r.dew_point_mean, r.dew_point_mean_atm,
                   r.dew_point_max, r.dew_point_max_atm})
    EXPECT_NEAR(v, frost, 0.01);

  const auto report = CheckOperatingLimits(data, solver.GetLog(), -1, &solver.GetRunState());
  ASSERT_EQ(report.steps.size(), 1u);
  EXPECT_NEAR(report.steps[0].max_product_dew_point, frost, 0.01);
  EXPECT_NEAR(report.steps[0].max_product_water_ppmv, 200.0, 0.01);
  EXPECT_EQ(Notes(messages), 0);  // no condensation model
}

// The note: a condensation model for water and a gas below 0 degC, both.
TEST_F(KpiDryingRun, NoteForCondensationBelowFreezing) {
  Deck(263.15);
  data.fluid.wall_film_.SetEnabled(kH2O, true);
  CoupledSolver solver{data};
  EXPECT_EQ(Notes(Run(solver)), 1);
  const auto notes = SubZeroCondensationNotes(data.fluid, solver.GetLog());
  ASSERT_EQ(notes.size(), 1u);
  EXPECT_NE(notes[0].find("-10.0 degC in step \"Feed\""), std::string::npos) << notes[0];
  data.fluid.wall_film_.SetEnabled(kH2O, false);
  EXPECT_TRUE(SubZeroCondensationNotes(data.fluid, solver.GetLog()).empty());
}

TEST_F(KpiDryingRun, NoNoteAboveFreezing) {
  Deck(298.0);
  data.fluid.wall_film_.SetEnabled(kH2O, true);
  CoupledSolver solver{data};
  EXPECT_EQ(Notes(Run(solver)), 0);
}

}  // namespace adsim
