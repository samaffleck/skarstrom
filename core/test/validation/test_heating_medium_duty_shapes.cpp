/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The logged jacket duty of a column that is not round. The wall balance
// exchanges heat with the medium over the outer area 4 d_o V / d_i^2, which is
// pi d_o dx for a cylinder only; the logged duty took pi d_o dx for every
// shape, and was 21 % low for a square column. In a closed bed with insulated
// wall ends the medium is the only source of heat, so the first law gives
//
//     medium_heat_in - medium_heat_out = dU_bed + dU_wall
//
// with the wall volume V (d_o^2 - d_i^2) / d_i^2 of the wall balance. The
// cycle energy balance, which takes the medium's heat from its own quadrature,
// must give the same duty.

#include "validation_helpers.h"

#include "adsim/solver/kpi_history.h"

namespace adsim {

  using namespace adsim::validation;

  class HeatingMediumDutyShapes : public UserDataTest {
  protected:
    static constexpr double kT0 = 300.0;

    void CheckTheFirstLaw(const BedShape& shape) {
      AddComponents({"Nitrogen", "Oxygen"});
      auto [layer_id, ads_id] = AddLayer("Inert Packing");
      auto& layer = GetLayer(layer_id);
      layer.domain_.length = 0.3;
      layer.domain_.n_cells = 15;
      layer.eb_ = 0.4;
      layer.particle_diameter_ = 0.002;
      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = 1000.0;
      ads.heat_capacity_ = 900.0;
      ads.thermal_conductivity_ = 0.0;
      ads.ep_ = 0.0;
      data.bed.shape_ = shape;
      data.bed.wall_.thickness_ = 0.003;
      data.bed.wall_.density_ = 7900.0;
      data.bed.wall_.heat_capacity_ = 500.0;
      data.bed.equations_.wall_temperature_boundary_condition_ =
          CreateWallTemperatureBoundaryCondition(WallTemperatureBoundaryConditionType::ZERO_FLUX);
      AddConstantInternalHeatTransferCoefficientModel(80.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(1e5, kT0, kT0, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
      AddStep("Heat", 200.0);
      AddClosedBC(BoundaryLocation::BOTTOM, "Heat");
      AddClosedBC(BoundaryLocation::TOP, "Heat");
      auto& medium = data.cycle.GetStep("Heat").heating_medium_;
      medium.enabled_ = true;
      medium.heat_transfer_coefficient_ = 300.0;
      medium.temperature_ = 360.0;
      ConfigureCycle(1);
      data.settings.reltol = 1e-8;
      // The duty is the trapezoid over the logged samples.
      data.settings.max_step = 0.5;

      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      CoupledSolver solver{data};
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      const auto& log = solver.GetLog();
      const auto& dom = log.GetDomain();

      const auto Tw = log.GetVariable(0, 0, VariableType::WALL_TEMPERATURE);
      double dU = ClosedBedInternalEnergyChange(log, 0, 0, MixtureMolarCv(data.fluid, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}}));
      for (int i : dom.bed_cell_indices) {
        const double di = dom.di[i], d_o = di + 2 * 0.003;
        dU += dom.volume[i] * (d_o * d_o - di * di) / (di * di) * 7900.0 * 500.0 * (Tw.values.back()[i] - Tw.values.front()[i]);
      }
      const StepHeatDuty& duty = log.GetLog(0, 0).heat_duty;
      const double net = duty.medium_heat_in - duty.medium_heat_out;
      ASSERT_GT(dU, 1000.0);
      EXPECT_NEAR(net, dU, 1e-3 * dU);

      const CycleEnergyBalance balance = ComputeCycleEnergyBalance(log, solver.GetBoundaryLog(), 0, KPIIntegration::QUADRATURE);
      EXPECT_NEAR(net, balance.medium, 1e-3 * dU);
      std::printf("[medium duty] logged %.4f J, first law %.4f J, quadrature %.4f J\n", net, dU, balance.medium);
    }
  };

  TEST_F(HeatingMediumDutyShapes, Cylinder) {
    CylinderBed shape;
    shape.diameter = 0.04;
    CheckTheFirstLaw(shape);
  }

  TEST_F(HeatingMediumDutyShapes, SquareColumn) {
    SquareBed shape;
    shape.width = 0.04;
    CheckTheFirstLaw(shape);
  }

  TEST_F(HeatingMediumDutyShapes, RectangularColumn) {
    RectangularBed shape;
    shape.width = 0.03;
    shape.length = 0.08;
    CheckTheFirstLaw(shape);
  }

}  // namespace adsim
