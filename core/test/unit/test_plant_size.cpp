/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// test_plant_size.cpp
//
// The plant-size KPIs (solver/plant_size.h): the scaling against closed-form
// numbers and a published plant, and the KPIs of a short run of a bed with an
// inert layer against the deck's own geometry. Also the deck keys, which are
// absent when unset, and the optimiser terms.

#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/optimisation.h"
#include "adsim/solver/plant_size.h"

namespace adsim {
namespace {

  constexpr double kPi = 3.14159265358979323846;
  const std::string kCO2 = "CarbonDioxide";
  const std::string kN2 = "Nitrogen";

  // A column of 0.01 m2 and 2 m that takes 0.5 mol/s on average.
  PlantSizeColumn Column() {
    PlantSizeColumn c;
    c.feed_rate = 0.5;
    c.area = 0.01;
    c.length = 2.0;
    c.bed_volume = 0.02;
    c.adsorbent_mass = 12.0;
    c.inert_mass = 3.0;
    return c;
  }

  PlantSizeConfig Config(double feed, double diameter) {
    PlantSizeConfig c;
    c.feed_flow = feed;
    c.max_diameter = diameter;
    return c;
  }

}  // namespace

// A vessel of 2 m has 100 pi times the area of the column, so one bed takes
// 50 pi mol/s and a train of two takes 100 pi.
TEST(PlantSize, ClosedForm) {
  PlantSizeConfig c = Config(1000.0, 2.0);
  c.beds_per_train = 2;
  const PlantSize p = ComputePlantSize(c, Column());
  EXPECT_NEAR(p.trains, 1000.0 / (100.0 * kPi), 1e-12);  // 3.18
  EXPECT_EQ(p.trains_installed, 4.0);
  EXPECT_EQ(p.vessels, 8.0);
  EXPECT_EQ(p.vessel_diameter, 2.0);
  EXPECT_NEAR(p.bed_volume, 8.0 * kPi * 2.0, 1e-10);  // 8 vessels of pi m2 by 2 m
  EXPECT_NEAR(p.footprint, 8.0 * kPi, 1e-11);
  EXPECT_NEAR(p.adsorbent_mass, 8.0 * 100.0 * kPi * 12.0, 1e-7);
  EXPECT_NEAR(p.inert_mass, 8.0 * 100.0 * kPi * 3.0, 1e-7);
}

// The smaller of the two diameters applies, and either limit is enough.
TEST(PlantSize, LengthToDiameterLimit) {
  PlantSizeConfig c = Config(1000.0, 2.0);
  c.min_length_to_diameter = 4.0;  // D <= 0.5 m
  EXPECT_DOUBLE_EQ(ComputePlantSize(c, Column()).vessel_diameter, 0.5);
  c.min_length_to_diameter = 0.5;  // D <= 4 m
  EXPECT_DOUBLE_EQ(ComputePlantSize(c, Column()).vessel_diameter, 2.0);
  c.max_diameter = PlantSizeConfig::kUnset;
  EXPECT_DOUBLE_EQ(ComputePlantSize(c, Column()).vessel_diameter, 4.0);
}

TEST(PlantSize, BedsPerTrainAndRounding) {
  // Exactly three trains of one bed: round-off does not add a fourth.
  PlantSizeConfig c = Config(3.0 * 50.0 * kPi, 2.0);
  EXPECT_EQ(ComputePlantSize(c, Column()).trains_installed, 3.0);
  c.feed_flow *= 1.001;
  EXPECT_EQ(ComputePlantSize(c, Column()).trains_installed, 4.0);
  // Unset: the caller's default. Set: a whole number.
  EXPECT_EQ(ComputePlantSize(c, Column(), 5).vessels, 5.0);
  c.beds_per_train = 3.2;
  EXPECT_EQ(ComputePlantSize(c, Column(), 5).vessels, 6.0);
}

TEST(PlantSize, UndefinedWithoutUsableInputs) {
  auto undefined = [](const PlantSizeConfig& c, const PlantSizeColumn& col) {
    const PlantSize p = ComputePlantSize(c, col, 1);
    for (double v : {p.trains, p.trains_installed, p.vessel_diameter, p.vessels, p.bed_volume, p.adsorbent_mass,
                     p.inert_mass, p.footprint})
      if (!std::isnan(v)) return false;
    return true;
  };
  EXPECT_FALSE(PlantSizeConfig{}.IsSet());
  EXPECT_TRUE(undefined({}, Column()));
  EXPECT_FALSE(Config(1000.0, PlantSizeConfig::kUnset).IsSet());
  EXPECT_FALSE(Config(PlantSizeConfig::kUnset, 2.0).IsSet());
  EXPECT_TRUE(undefined(Config(0.0, 2.0), Column()));
  EXPECT_TRUE(undefined(Config(1000.0, 0.0), Column()));
  PlantSizeConfig c = Config(1000.0, 2.0);
  c.min_length_to_diameter = -1.0;
  EXPECT_TRUE(undefined(c, Column()));
  c = Config(1000.0, 2.0);
  c.beds_per_train = 0.0;
  EXPECT_TRUE(undefined(c, Column()));
  PlantSizeColumn col = Column();
  col.feed_rate = 0.0;
  EXPECT_TRUE(undefined(Config(1000.0, 2.0), col));
  col = Column();
  col.area = PlantSizeConfig::kUnset;  // a radial annulus
  EXPECT_TRUE(undefined(Config(1000.0, 2.0), col));
}

// Liao, Wright and Li (2025), doi:10.69997/sct.147467, Table 2: one flue gas
// stream treated by four designs with a bed length over diameter of 3. Case 1:
// 188 trains of 4 columns, 12 602 m3 of adsorbent (pellet volume). The paper
// does not print the flow of the flue gas, so the trains of case 1 cannot be
// calculated from its inputs alone: cases 2 and 4, for the same gas, give the
// plant feed here. Each train always has one column on feed (idle time fills
// the schedule), so a column's mean feed is a quarter of its flow in the feed
// step, taken at the printed maximum feed pressure. The bed void fraction
// 0.37 is that of the design basis the paper cites (Subraveti et al. 2021,
// doi:10.1016/j.seppur.2020.117832); it cancels in the trains.
TEST(PlantSize, PublishedVsaPlant) {
  constexpr double kVoid = 0.37;
  auto design = [&](double velocity, double length, double pressure_bar) {
    PlantSizeColumn c;
    c.area = 1.0;
    c.length = length;
    c.bed_volume = length;
    c.feed_rate = kVoid * velocity * pressure_bar * 1e5 / (8.314 * 313.15) / 4.0;
    return c;
  };
  PlantSizeConfig config;
  config.min_length_to_diameter = 3.0;
  config.beds_per_train = 4;
  auto feed_of = [&](const PlantSizeColumn& c, double trains) {
    config.feed_flow = 1.0;
    return trains / ComputePlantSize(config, c).trains;
  };
  const PlantSizeColumn case1 = design(0.48, 6.73, 1.16);

  // The feed of 188 trains gives back the printed vessels and volume.
  config.feed_flow = feed_of(case1, 188.0);
  const PlantSize p = ComputePlantSize(config, case1);
  EXPECT_EQ(p.trains_installed, 188.0);
  EXPECT_EQ(p.vessels, 752.0);
  EXPECT_NEAR(p.vessel_diameter, 6.73 / 3.0, 1e-12);
  EXPECT_NEAR(p.bed_volume * (1.0 - kVoid), 12602.0, 0.002 * 12602.0);

  // The plant feed from another design predicts the trains of case 1. The
  // velocities are printed to two digits (1 %).
  for (const auto& [other, trains] : {std::pair{design(0.50, 6.01, 1.15), 231.0}, {design(0.50, 5.51, 1.17), 274.0}}) {
    config.feed_flow = feed_of(other, trains);
    EXPECT_NEAR(ComputePlantSize(config, case1).trains, 188.0, 0.03 * 188.0);
  }
}

// ---- a run ---------------------------------------------------------------------

// A feed step and a closed step; an adsorbent layer over an inert layer.
class PlantSizeRun : public UserDataTest {
protected:
  static constexpr double kPressure = 101325.0;
  static constexpr double kT = 298.0;
  static constexpr double kVelocity = 0.05;
  AdsorbentID active_{}, inert_{};

  void SetUp() override {
    UserDataTest::SetUp();
    AddComponents({kCO2, kN2});
    AddInitialConditions(kPressure, kT, kT, {{kCO2, 0.15}, {kN2, 0.85}});
    for (auto [name, id] : {std::pair{"Inert", &inert_}, {"Active", &active_}}) {
      const auto [layer, ads] = AddLayer(name);
      *id = ads;
      GetLayer(layer).domain_.n_cells = 8;
      GetLayer(layer).particle_diameter_ = 0.01;  // a pressure drop of a few Pa
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer);
    }
    data.bed.layers_.layers_[0].domain_.length = 0.1;
    data.bed.layers_.layers_[1].domain_.length = 0.3;
    GetAdsorbent(inert_).solid_density_ = 2500.0;
    AddIsotherm({kCO2}, active_, std::make_unique<LangmuirIsotherm>(kCO2));
    AddLinearDrivingForceModel(active_, kCO2, 0.1);
    AddStep("Feed", 20.0);
    std::vector<std::unique_ptr<IBoundaryStream>> streams;
    streams.push_back(CreateNoValveInletStream(CreateVelocityBC(kVelocity), {{kCO2, 0.15}, {kN2, 0.85}}, kT));
    AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
    AddPressureOutletBC(CreateConstantBoundaryValue(kPressure), BoundaryLocation::TOP, "Feed");
    AddStep("Idle", 5.0);
    AddClosedBC(BoundaryLocation::BOTTOM, "Idle");
    AddClosedBC(BoundaryLocation::TOP, "Idle");
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;
    ConfigureKPI(1, {0}, {BoundaryLocation::BOTTOM}, {0}, {BoundaryLocation::TOP});
  }

  KPIRecord Run() {
    std::string error;
    EXPECT_TRUE(data.PerformChecks(error)) << error;
    CoupledSolver solver{data};
    solver.SetLogLevel(LogLevel::LOW);
    EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    const auto& records = solver.GetKPIHistory().Cycle(0);
    EXPECT_EQ(records.size(), 1u);
    return records.at(0);
  }
};

TEST_F(PlantSizeRun, KpisOfARun) {
  const KPIRecord before = Run();
  EXPECT_FALSE(before.plant_kpis);
  EXPECT_TRUE(std::isnan(before.plant_trains));

  data.kpi_config.plant = Config(500.0, 1.5);
  data.cost_estimator.vessel_count = 3;  // the default of the beds per train
  const KPIRecord r = Run();
  // The inputs change no other result.
  EXPECT_EQ(r.purity, before.purity);
  EXPECT_EQ(r.recovery, before.recovery);
  EXPECT_EQ(r.production_rate, before.production_rate);

  ASSERT_TRUE(r.plant_kpis);
  const double vessel_area = kPi * 1.5 * 1.5 / 4.0;
  // The pressure drop is negligible, so the feed gas is at the outlet pressure.
  const double flux = kVelocity * kPressure / (8.314462618 * kT) * 20.0 / 25.0;  // [mol/(m2 s)]
  const double trains = 500.0 / (3.0 * flux * vessel_area);
  EXPECT_NEAR(r.plant_trains, trains, 2e-3 * trains);
  EXPECT_EQ(r.plant_trains_installed, std::ceil(trains));
  EXPECT_EQ(r.plant_vessels, 3.0 * std::ceil(trains));
  EXPECT_EQ(r.plant_vessel_diameter, 1.5);
  const double area = r.plant_vessels * vessel_area;
  EXPECT_NEAR(r.plant_footprint, area, 1e-9 * area);
  EXPECT_NEAR(r.plant_bed_volume, 0.4 * area, 1e-9 * area);
  const double inert = 0.1 * area * (1.0 - 0.37) * 2500.0;
  EXPECT_NEAR(r.plant_inert_mass, inert, 1e-9 * inert);
  const double active = 0.3 * area * data.bed.layers_.layers_[1].GetBulkDensity(data.adsorbent_directory);
  EXPECT_NEAR(r.plant_adsorbent_mass, active, 1e-9 * active);

  data.kpi_config.plant.beds_per_train = 1;
  EXPECT_NEAR(Run().plant_trains, 3.0 * r.plant_trains, 1e-9 * r.plant_trains);
}

// Unset keys are not in the deck file; set keys come back from it.
TEST_F(PlantSizeRun, DeckKeysAreOptional) {
  EXPECT_EQ(SaveDeck(data).find("\"plant\""), std::string::npos);
  ParameterRegistry registry(data);
  EXPECT_TRUE(std::isnan(registry.Get("kpi.plant.feed_flow").GetValue()));
  registry.Get("kpi.plant.feed_flow").SetText("2 kmol/s");
  registry.Get("kpi.plant.max_diameter").SetValue(3.5);
  EXPECT_THROW(registry.Get("kpi.plant.max_diameter").SetText("3 s"), std::invalid_argument);
  const std::string text = SaveDeck(data);
  EXPECT_NE(text.find("\"plant\""), std::string::npos);
  EXPECT_EQ(text.find("beds_per_train"), std::string::npos);
  UserData loaded;
  LoadFromString(loaded, text);
  EXPECT_DOUBLE_EQ(loaded.kpi_config.plant.feed_flow, 2000.0);
  EXPECT_EQ(loaded.kpi_config.plant.max_diameter, 3.5);
  EXPECT_TRUE(std::isnan(loaded.kpi_config.plant.min_length_to_diameter));
  EXPECT_TRUE(std::isnan(loaded.kpi_config.plant.beds_per_train));
  // A load fills in the defaults that the fixture leaves out: compare from there.
  const std::string filled = SaveDeck(loaded);
  UserData again;
  LoadFromString(again, filled);
  EXPECT_EQ(SaveDeck(again), filled);
}

// The real number of trains as an objective and as a limit.
TEST(PlantSize, OptimiserTerms) {
  OptimizationCostFunction cost;
  cost.AddObjective(kN2, KPITypeFromKey("plant_trains"), 1.0, ObjectiveDirection::MINIMIZE);
  cost.AddConstraint(kN2, KPITypeFromKey("plant_vessel_diameter"), 3.0, 5.0, ConstraintSense::LESS_OR_EQUAL);
  PerComponentKPIValues kpis;
  kpis[kN2][KPIType::PLANT_TRAINS] = 7.3;
  kpis[kN2][KPIType::PLANT_VESSEL_DIAMETER] = 2.5;
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis), 7.3);
  kpis[kN2][KPIType::PLANT_VESSEL_DIAMETER] = 3.5;
  EXPECT_GT(cost.ComputeCost(kpis), 7.3);
  kpis[kN2][KPIType::PLANT_TRAINS] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_EQ(cost.ComputeCost(kpis), kOptimisationPenaltyCost);
}

}  // namespace adsim
