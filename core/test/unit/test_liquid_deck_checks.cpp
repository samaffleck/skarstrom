/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The deck checks of a liquid fluid (UserData::LiquidChecks): each isotherm
// kind that reads the partial pressure or the vapour state is refused with
// its name, and the same deck as a gas is not; a valve takes the liquid law
// and a pump is a liquid pump (the gas laws are refused, and a stream driven
// by a pump power stays refused);
// the gas-correlation warning (LiquidCorrelationWarnings) fires only on a
// liquid deck with a correlation.

#include <gtest/gtest.h>

#include "../src/pch.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/solver/deck_warnings.h"
#include "adsim/objects/reaction.h"
#include "adsim/equations/reaction_kinds.h"

#include "../fixtures/user_data_test.h"

namespace adsim {

  class LiquidDeckChecksTest : public UserDataTest {
  protected:
    static constexpr const char* kWater = "Water";
    static constexpr const char* kSolute = "Methanol";
    AdsorbentID ads_id_ = 0;
    LayerID layer_id_ = 0;

    void BuildLiquidDeck() {
      AddComponents({ kWater, kSolute });
      data.fluid.phase_ = FluidPhase::LIQUID;
      auto [layer_id, ads_id] = AddLayer("Bed");
      layer_id_ = layer_id;
      ads_id_ = ads_id;
      AddIsotherm({ kWater }, ads_id, std::make_unique<InertIsotherm>(kWater));
      AddIsotherm({ kSolute }, ads_id, std::make_unique<HenryIsotherm>(kSolute));
      AddLinearDrivingForceModel(ads_id, kWater, 0.1);
      AddLinearDrivingForceModel(ads_id, kSolute, 0.1);
      SetHOA(ads_id, kWater, 0.0);
      SetHOA(ads_id, kSolute, 0.0);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(1e5, 298.15, 298.15, { {kWater, 1.0}, {kSolute, 0.0} });
      AddStep("Feed", 10.0);
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(1e-3), { {kWater, 0.99}, {kSolute, 0.01} }, 298.15));
      AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(1e5), BoundaryLocation::TOP, "Feed");
    }

    AdsorptionSource& Source() { return GetAdsorbent(ads_id_).adsorption_source_; }
  };

  TEST_F(LiquidDeckChecksTest, ALiquidBreakthroughDeckPassesTheChecks) {
    BuildLiquidDeck();
    std::string error;
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
  }

  TEST_F(LiquidDeckChecksTest, EachPartialPressureIsothermKindIsRefusedWithItsName) {
    BuildLiquidDeck();
    int refused = 0;
    for (int k = 0; k <= static_cast<int>(IsothermType::CUBIC_LANGMUIR); ++k) {
      const auto type = static_cast<IsothermType>(k);
      Source().SetIsothermType(kSolute, type);
      data.fluid.phase_ = FluidPhase::LIQUID;
      std::string error;
      const bool ok = data.LiquidChecks(error);
      EXPECT_EQ(ok, IsothermKindAllowedForLiquid(type)) << IsothermKindString(type) << ": " << error;
      if (!ok) {
        ++refused;
        EXPECT_NE(error.find(IsothermKindString(type)), std::string::npos) << error;
      }
      // The same deck as a gas: no liquid error.
      data.fluid.phase_ = FluidPhase::GAS;
      error.clear();
      EXPECT_TRUE(data.LiquidChecks(error)) << IsothermKindString(type) << ": " << error;
    }
    // The P and vapour-state kinds of the design.
    for (IsothermType type : {IsothermType::SINGLE_SITE_LANGMUIR_P, IsothermType::DUAL_SITE_LANGMUIR_P,
                              IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_P, IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_P,
                              IsothermType::GAB, IsothermType::GAB_YOUNG, IsothermType::TOTH_WADST,
                              IsothermType::TOTH_HUMID, IsothermType::CUBIC_LANGMUIR, IsothermType::FREUNDLICH,
                              IsothermType::ANTI_LANGMUIR})
      EXPECT_FALSE(IsothermKindAllowedForLiquid(type)) << IsothermKindString(type);
    for (IsothermType type : {IsothermType::HENRY, IsothermType::SINGLE_SITE_LANGMUIR_C,
                              IsothermType::DUAL_SITE_LANGMUIR_C, IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_C,
                              IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_C, IsothermType::SIPS, IsothermType::SIPS_2,
                              IsothermType::TOTH, IsothermType::TOTH_2, IsothermType::REDLICH_PETERSON})
      EXPECT_TRUE(IsothermKindAllowedForLiquid(type)) << IsothermKindString(type);
    EXPECT_GE(refused, 14);
  }

  TEST_F(LiquidDeckChecksTest, IsostericRtIsRefusedOnALiquid) {
    BuildLiquidDeck();
    data.fluid.heat_of_adsorption_convention_ = HeatOfAdsorptionConvention::ISOSTERIC_RT;
    std::string error;
    EXPECT_FALSE(data.PerformChecks(error));
    EXPECT_NE(error.find("isosteric_rt"), std::string::npos) << error;
    data.fluid.phase_ = FluidPhase::GAS;
    error.clear();
    EXPECT_TRUE(data.fluid.PerformChecks(error)) << error;
  }

  TEST_F(LiquidDeckChecksTest, IsothermHeatsAreRefusedAndIastIsAccepted) {
    BuildLiquidDeck();
    Source().mixing_rule_ = MixingRule::IAST;
    std::string error;
    EXPECT_TRUE(data.LiquidChecks(error)) << error;  // IAST on the concentration basis
    Source().mixing_rule_ = MixingRule::None;
    Source().heat_of_adsorption_mode_[kSolute] = HeatOfAdsorptionMode::Isotherm;
    error.clear();
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("heat of adsorption"), std::string::npos) << error;
  }

  TEST_F(LiquidDeckChecksTest, CapacityFactorMassTransferIsAccepted) {
    BuildLiquidDeck();
    AddLinearDrivingForceModel_MacroporeCapacity(ads_id_, kSolute, 3.0, 0.35);
    std::string error;
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
  }

  TEST_F(LiquidDeckChecksTest, ReactionsNeedTheConcentrationBasis) {
    BuildLiquidDeck();
    Reaction r;
    r.name_ = "Hydrolysis";
    r.SetRateType(ReactionRateType::PowerLaw);
    r.SetStoichiometry({{kSolute, -1.0}, {kWater, 1.0}});
    r.basis_ = RateBasis::PartialPressure;
    GetAdsorbent(ads_id_).reaction_source_.reactions_.push_back(std::move(r));
    std::string error;
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("partial-pressure basis"), std::string::npos) << error;
    auto& rx = GetAdsorbent(ads_id_).reaction_source_.reactions_.back();
    rx.basis_ = RateBasis::Concentration;
    error.clear();
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
    rx.effectiveness_.mode_ = EffectivenessMode::DustyGas;
    error.clear();
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("dusty-gas"), std::string::npos) << error;
  }

  // The concentration activity of a liquid is x C, from the run's EOS.
  TEST(LiquidReactionActivity, ConcentrationBasisUsesTheLiquidEos) {
    FluidEquationOfState eos;
    eos.liquid = true;
    const double T = 310.0, P = 2e5, x = 0.02;
    EXPECT_DOUBLE_EQ(Activity(RateBasis::Concentration, x, T, P, &eos), eos.liquid_eos.ConcentrationOf(P, T, x));
    EXPECT_DOUBLE_EQ(Activity(RateBasis::Concentration, x, T, P),
                     x * P / (constants::kIdealGasConstant * T));
    EXPECT_NEAR(ActivityFloorMoleFraction(RateBasis::Concentration, T, P, &eos),
                kMinActivityConcentration * eos.liquid_eos.MolarVolume(P, T), 1e-18);
  }

  TEST_F(LiquidDeckChecksTest, ClosedHeatingWarningFiresOnlyForAClosedHeatedLiquidStep) {
    BuildLiquidDeck();
    data.fluid.liquid_expansivity_ = 2.57e-4;
    data.fluid.liquid_compressibility_ = 4.52e-10;
    AddStep("Hold", 60.0);
    AddClosedBC(BoundaryLocation::TOP, "Hold");
    AddClosedBC(BoundaryLocation::BOTTOM, "Hold");
    // Closed but not heated: no warning.
    EXPECT_TRUE(LiquidClosedHeatingWarnings(data.cycle, data.bed, data.fluid, data.adsorbent_directory, data.ic).empty());
    // A heating medium 2 K above the start.
    Step& hold = data.cycle.GetStep("Hold");
    hold.heating_medium_.enabled_ = true;
    hold.heating_medium_.temperature_ = 300.15;
    const auto w = LiquidClosedHeatingWarnings(data.cycle, data.bed, data.fluid, data.adsorbent_directory, data.ic);
    ASSERT_EQ(w.size(), 1u);
    EXPECT_NE(w[0].find("'Hold'"), std::string::npos) << w[0];
    EXPECT_NE(w[0].find("5.69 bar per kelvin"), std::string::npos) << w[0];  // 2.57e-4 / 4.52e-10 Pa/K
    EXPECT_NE(w[0].find("11.4 bar"), std::string::npos) << w[0];
    // The feed step (open ends) never warns, and a gas deck never does.
    data.fluid.phase_ = FluidPhase::GAS;
    EXPECT_TRUE(LiquidClosedHeatingWarnings(data.cycle, data.bed, data.fluid, data.adsorbent_directory, data.ic).empty());
    data.fluid.phase_ = FluidPhase::LIQUID;
    // An exothermic heat of adsorption heats a closed step too.
    hold.heating_medium_.enabled_ = false;
    SetHOA(ads_id_, kSolute, 2.0e4);
    const auto w2 = LiquidClosedHeatingWarnings(data.cycle, data.bed, data.fluid, data.adsorbent_directory, data.ic);
    ASSERT_EQ(w2.size(), 1u);
    EXPECT_NE(w2[0].find("heat of adsorption of Methanol"), std::string::npos) << w2[0];
  }

  TEST_F(LiquidDeckChecksTest, KnudsenMassTransferIsRefused) {
    BuildLiquidDeck();
    AddLinearDrivingForceModel_MacroporeKnudsen(ads_id_, kSolute, 1e-9, 3.0, 0.35);
    std::string error;
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("Knudsen"), std::string::npos) << error;
  }

  // A valve stream on a liquid deck takes the liquid law: the linear (gas)
  // law is refused, liquid_isa accepted. On a gas deck the reverse.
  TEST_F(LiquidDeckChecksTest, ValvesNeedTheLiquidLawOnALiquid) {
    BuildLiquidDeck();
    AddStep("Vent", 10.0);
    std::vector<std::unique_ptr<IBoundaryStream>> streams;
    streams.push_back(CreateValveOutletStream(CreateConstantBoundaryValue(1e5), 1.0));
    auto* valve = static_cast<ValveBoundaryStream*>(streams.back().get());
    AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::OUTLET, "Vent");
    AddClosedBC(BoundaryLocation::BOTTOM, "Vent");
    std::string error;
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("liquid_isa"), std::string::npos) << error;

    valve->valve_.law_ = ValveLaw::LIQUID_ISA;
    error.clear();
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
    EXPECT_TRUE(valve->PerformChecks(error, data.fluid)) << error;

    // The liquid law on a gas deck is refused by the stream's checks.
    data.fluid.phase_ = FluidPhase::GAS;
    error.clear();
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
    EXPECT_FALSE(valve->PerformChecks(error, data.fluid));
    EXPECT_NE(error.find("liquid_isa"), std::string::npos) << error;
    valve->valve_.law_ = ValveLaw::LINEAR;
    error.clear();
    EXPECT_TRUE(valve->PerformChecks(error, data.fluid)) << error;
  }

  // A set-flow stream may log a liquid pump's power; a compressor or a
  // vacuum pump is refused. On a gas deck the liquid pump is refused.
  TEST_F(LiquidDeckChecksTest, SetFlowStreamsTakeALiquidPump) {
    BuildLiquidDeck();
    auto* fbc = dynamic_cast<FlowBoundaryCondition*>(data.cycle.step_list_[0].bottom_boundary_condition_.get());
    ASSERT_NE(fbc, nullptr);
    auto* feed = dynamic_cast<BoundaryStream*>(fbc->streams_[0].get());
    ASSERT_NE(feed, nullptr);
    for (PumpType gas : {PumpType::COMPRESSOR, PumpType::VACUUM_PUMP}) {
      feed->pump_ = CreatePump(gas);
      feed->pump_->use_pump_ = true;
      std::string error;
      EXPECT_FALSE(data.LiquidChecks(error));
      EXPECT_NE(error.find("liquid_pump"), std::string::npos) << error;
      feed->pump_->use_pump_ = false;  // off: no check
      error.clear();
      EXPECT_TRUE(data.LiquidChecks(error)) << error;
    }
    feed->pump_ = CreatePump(PumpType::LIQUID_PUMP);
    feed->pump_->use_pump_ = true;
    std::string error;
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
    EXPECT_TRUE(feed->PerformChecks(error, data.fluid)) << error;

    data.fluid.phase_ = FluidPhase::GAS;
    error.clear();
    EXPECT_FALSE(feed->PerformChecks(error, data.fluid));
    EXPECT_NE(error.find("liquid pump"), std::string::npos) << error;
  }

  // A pressure end may have a liquid pump; a compressor is refused. On a gas
  // deck the liquid pump is refused.
  TEST_F(LiquidDeckChecksTest, PressureEndsTakeALiquidPump) {
    BuildLiquidDeck();
    auto* pbc = dynamic_cast<PressureBoundaryCondition*>(data.cycle.step_list_[0].top_boundary_condition_.get());
    ASSERT_NE(pbc, nullptr);
    pbc->pump_ = CreatePump(PumpType::VACUUM_PUMP);
    pbc->pump_->use_pump_ = true;
    std::string error;
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("pressure end"), std::string::npos) << error;

    pbc->pump_ = CreatePump(PumpType::LIQUID_PUMP);
    pbc->pump_->use_pump_ = true;
    error.clear();
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
    EXPECT_TRUE(pbc->PerformChecks(error, data.fluid)) << error;

    data.fluid.phase_ = FluidPhase::GAS;
    error.clear();
    EXPECT_FALSE(pbc->PerformChecks(error, data.fluid));
    EXPECT_NE(error.find("liquid pump"), std::string::npos) << error;
  }

  // A stream whose flow follows from a set pump power stays refused on a
  // liquid deck, whatever its pump.
  TEST_F(LiquidDeckChecksTest, PowerDrivenPumpStreamsAreRefused) {
    BuildLiquidDeck();
    AddStep("Draw", 10.0);
    std::vector<std::unique_ptr<IBoundaryStream>> streams;
    auto pump_stream = std::make_unique<PumpBoundaryStream>();
    pump_stream->name_ = "Pump";
    streams.push_back(std::move(pump_stream));
    AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::OUTLET, "Draw");
    AddClosedBC(BoundaryLocation::BOTTOM, "Draw");
    std::string error;
    EXPECT_FALSE(data.LiquidChecks(error));
    EXPECT_NE(error.find("pump power"), std::string::npos) << error;
    data.fluid.phase_ = FluidPhase::GAS;
    error.clear();
    EXPECT_TRUE(data.LiquidChecks(error)) << error;
  }

  TEST_F(LiquidDeckChecksTest, GasCorrelationWarningOnlyOnALiquidWithACorrelation) {
    BuildLiquidDeck();
    auto& layer = GetLayer(layer_id_);
    layer.equations_.heat_dispersion_model_ = CreateAxialHeatDispersionModel(AxialHeatDispersionType::CONSTANT);
    EXPECT_TRUE(LiquidCorrelationWarnings(data.bed, data.fluid).empty());
    layer.equations_.internal_heat_transfer_model_ = std::make_unique<InternalHeatTransferModel_Dixon>();
    const auto w = LiquidCorrelationWarnings(data.bed, data.fluid);
    ASSERT_EQ(w.size(), 1u);
    EXPECT_NE(w[0].find("bed-to-wall"), std::string::npos) << w[0];
    data.fluid.phase_ = FluidPhase::GAS;
    EXPECT_TRUE(LiquidCorrelationWarnings(data.bed, data.fluid).empty());
  }

} // namespace adsim
