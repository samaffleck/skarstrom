/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The Jacobian's reaction-column floor on a liquid deck (fluid.phase =
// liquid). A rate with a negative power floors the activity at
// kMinActivityConcentration; the residual reads the liquid concentration
// x C = x / v, so the floor's mole fraction is kMin v, not the gas kMin R T / P
// (about 1400 times larger at 1 bar and 298 K). The banded Jacobian's relative
// increment of such a column must use the same floor as the residual.

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "../src/pch.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/reaction.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/jacobian.h"

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"

namespace adsim {

  class LiquidJacobianFloorTest : public UserDataTest {};

  TEST_F(LiquidJacobianFloorTest, NegativePowerFloorIsTheLiquidConcentrationFloor) {
    constexpr double kT = 298.15, kP = 1.0e5, kV0 = 1.8068e-5;
    const std::string water = "Water", solute = "Butane", product = "Isobutane";
    AddComponents({water, solute, product});
    data.fluid.phase_ = FluidPhase::LIQUID;
    data.fluid.liquid_molar_volume_ = kV0;
    data.fluid.liquid_expansivity_ = 2.57e-4;
    data.fluid.liquid_compressibility_ = 4.52e-10;

    auto [layer_id, ads_id] = AddLayer("Bed");
    auto& layer = GetLayer(layer_id);
    layer.domain_.n_cells = 10;
    layer.domain_.length = 0.1;
    layer.eb_ = 0.4;
    layer.particle_diameter_ = 1.0e-3;
    std::get<CylinderBed>(data.bed.shape_).diameter = 0.05;
    auto& ads = GetAdsorbent(ads_id);
    ads.solid_density_ = 1000.0;
    ads.heat_capacity_ = 800.0;
    ads.ep_ = 0.0;
    for (const auto& c : {water, solute, product}) {
      AddIsotherm({c}, ads_id, std::make_unique<InertIsotherm>(c));
      AddLinearDrivingForceModel(ads_id, c, 1.0);
      SetHOA(ads_id, c, 0.0);
    }
    AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);

    // A slow isomerisation with the product at power -1 (an inhibition): a
    // negative power, so the product's columns carry an activity floor.
    Reaction r;
    r.name_ = "Inhibited";
    r.SetRateType(ReactionRateType::PowerLaw);
    r.SetStoichiometry({{solute, -1.0}, {product, 1.0}});
    r.basis_ = RateBasis::Concentration;
    auto* rate = dynamic_cast<PowerLawRate*>(r.rate_.get());
    ASSERT_NE(rate, nullptr);
    rate->pre_exp_factor_ = 1e-12;
    rate->order_[solute] = 1.0;
    rate->order_[product] = -1.0;
    ads.reaction_source_.reactions_.push_back(std::move(r));

    AddInitialConditions(kP, kT, kT, {{water, 0.998}, {solute, 0.001}, {product, 0.001}});
    AddStep("Hold", 10.0);
    AddClosedBC(BoundaryLocation::TOP, "Hold");
    AddClosedBC(BoundaryLocation::BOTTOM, "Hold");
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;

    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "the liquid run did not complete";

    const BandedJacobian& jac = solver.GetJacobian();
    ASSERT_GT(jac.NumReactionColumns(), 0) << "no reaction column was marked";
    // The closed bed stays at (kP, kT): v = v0 to round-off.
    const double liquid_floor = kMinActivityConcentration * kV0;
    const double gas_floor = kMinActivityConcentration * constants::kIdealGasConstant * kT / kP;
    int floored = 0;
    for (sunindextype j = 0; j < jac.Size(); ++j) {
      const double f = jac.ReactionFloorOf(j);
      if (f == 0.0) continue;
      ++floored;
      EXPECT_EQ(jac.ComponentOf(jac.VariableOf(j)), product) << "only the negative power has a floor";
      EXPECT_NEAR(f, liquid_floor, 1e-6 * liquid_floor) << "column " << j;
      EXPECT_LT(f, 1e-2 * gas_floor) << "column " << j << " uses the gas law";
    }
    EXPECT_GT(floored, 0) << "no column has a floor";
  }

}  // namespace adsim
