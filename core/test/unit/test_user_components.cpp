/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// User components of a liquid deck (Fluid::user_components_, Fluid version
// 8): the save/load round trip, the deck checks, the structural cascades
// (DefineUserComponent, EditUserComponent, RemoveComponentFromDeck), the
// constant diffusivity override and the Wilke-Chang value with a user V_A,
// the per-component trace tolerances, and the mass-concentration units of
// the composition leaves.

#include <cmath>
#include <filesystem>
#include <string>

#include <gtest/gtest.h>
#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/stringbuffer.h>
#include <cereal/external/rapidjson/writer.h>

#include "../src/pch.h"
#include "adsim/equations/binary_diffusion_model.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/objects/manifests.h"
#include "adsim/objects/reaction.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"

#include "../fixtures/user_data_test.h"

namespace adsim {

  namespace {
    constexpr const char* kWater = "Water";
    constexpr const char* kPfoa = "PFOA";
    constexpr double kPfoaMolarMass = 0.41407;  // [kg/mol]
    constexpr double kPfoaVA = 3.6e-4;          // [m3/mol]
    constexpr double kV0 = 1.8068e-5;           // [m3/mol], water at (T0, P0)
  }  // namespace

  class UserComponentTest : public UserDataTest {
  protected:
    AdsorbentID ads_id_ = 0;
    LayerID layer_id_ = 0;

    // A liquid deck of water with methanol; PFOA is defined through the
    // cascade so the deck has the user component everywhere.
    void BuildLiquidDeck(double feed_x = 1e-9) {
      AddComponents({ kWater, "Methanol" });
      data.fluid.phase_ = FluidPhase::LIQUID;
      data.fluid.liquid_molar_volume_ = kV0;
      auto [layer_id, ads_id] = AddLayer("Bed");
      layer_id_ = layer_id;
      ads_id_ = ads_id;
      GetLayer(layer_id).domain_.n_cells = 10;
      AddIsotherm({ kWater }, ads_id, std::make_unique<InertIsotherm>(kWater));
      AddIsotherm({ "Methanol" }, ads_id, std::make_unique<InertIsotherm>("Methanol"));
      AddLinearDrivingForceModel(ads_id, kWater, 0.1);
      AddLinearDrivingForceModel(ads_id, "Methanol", 0.1);
      SetHOA(ads_id, kWater, 0.0);
      SetHOA(ads_id, "Methanol", 0.0);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(1e5, 298.15, 298.15, { {kWater, 1.0}, {"Methanol", 0.0} });
      AddStep("Feed", 10.0);
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(1e-3), { {kWater, 1.0}, {"Methanol", 0.0} }, 298.15));
      AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(1e5), BoundaryLocation::TOP, "Feed");
      ConfigureCycle(1);

      std::string err;
      ASSERT_TRUE(DefineUserComponent(data, {kPfoa, kPfoaMolarMass, "C8HF15O2", kPfoaVA, 0.0}, err)) << err;
      // A Henry isotherm for PFOA and its feed composition.
      auto henry = std::make_unique<HenryIsotherm>(kPfoa);
      henry->params_[kPfoa].k = 1e-2;
      henry->params_[kPfoa].Q = 0.0;
      AddIsotherm({ kPfoa }, ads_id, std::move(henry));
      auto* flow = dynamic_cast<FlowBoundaryCondition*>(data.cycle.step_list_[0].bottom_boundary_condition_.get());
      ASSERT_NE(flow, nullptr);
      flow->streams_[0]->mole_fraction[kPfoa] = feed_x;
      flow->streams_[0]->mole_fraction[kWater] = 1.0 - feed_x;
    }

    bool Checks(std::string& err) {
      data.EvaluateAllExpressions();
      return data.fluid.PerformChecks(err);
    }
  };

  // ---- names --------------------------------------------------------------------

  TEST(UserComponentNames, CharacterSetAndLength) {
    EXPECT_EQ(UserComponentNameError("6:2-FTS"), "");
    EXPECT_EQ(UserComponentNameError("PFOA"), "");
    EXPECT_EQ(UserComponentNameError("Dye_Red.40+"), "");
    EXPECT_NE(UserComponentNameError(""), "");
    EXPECT_NE(UserComponentNameError("-PFOA"), "");       // first character a letter or a digit
    EXPECT_NE(UserComponentNameError("PF OA"), "");       // no spaces
    EXPECT_NE(UserComponentNameError("PFOA*"), "");       // '*' marks an adsorbed species
    EXPECT_NE(UserComponentNameError("phenol/x"), "");
    EXPECT_NE(UserComponentNameError(std::string(41, 'a')), "");
    EXPECT_EQ(UserComponentNameError(std::string(40, 'a')), "");
  }

  TEST(UserComponentNames, CollisionsWithTheTableAreCaseInsensitive) {
    EXPECT_EQ(TableComponentCollision("methanol"), "Methanol");  // the name
    EXPECT_EQ(TableComponentCollision("co2"), "CarbonDioxide");  // the formula
    EXPECT_EQ(TableComponentCollision("R717"), "Ammonia");       // a CoolProp alias
    EXPECT_EQ(TableComponentCollision("air"), "Nitrogen");       // a renamed component
    EXPECT_EQ(TableComponentCollision("Hexane"), "Hexane");      // a removed component
    EXPECT_EQ(TableComponentCollision("PFOA"), "");
    EXPECT_EQ(TableComponentCollision("6:2-FTS"), "");
  }

  // ---- round trip -------------------------------------------------------------------

  TEST_F(UserComponentTest, RoundTripKeepsTheDefinitionAndTheOverrides) {
    BuildLiquidDeck();
    data.fluid.solute_diffusivity_[kPfoa] = 5e-10;
    data.fluid.component_abstol_[kPfoa] = 1e-20;
    std::string text;
    text = adsim::test::V1DeckText(data, "simulation");
    EXPECT_NE(text.find("\"User_Components\""), std::string::npos);

    UserData loaded;
    LoadFromString(loaded, text);
    ASSERT_EQ(loaded.fluid.user_components_.size(), 1u);
    const UserComponent& u = loaded.fluid.user_components_.front();
    EXPECT_EQ(u.name, kPfoa);
    EXPECT_EQ(u.formula, "C8HF15O2");
    loaded.EvaluateAllExpressions();
    EXPECT_DOUBLE_EQ(loaded.fluid.ComponentMolarMass(kPfoa), kPfoaMolarMass);
    EXPECT_DOUBLE_EQ(loaded.fluid.SoluteDiffusivity(kPfoa), 5e-10);
    EXPECT_DOUBLE_EQ(loaded.fluid.ComponentAbsoluteTolerance(kPfoa), 1e-20);
    EXPECT_DOUBLE_EQ(loaded.fluid.SoluteMolarVolume(kPfoa), kPfoaVA);
    std::string err;
    EXPECT_TRUE(loaded.fluid.PerformChecks(err)) << err;
  }

  TEST_F(UserComponentTest, AVersion7DeckLoadsWithNone) {
    // Save a deck, then write its fluid as version 7: without the user
    // components, the diffusivities and the tolerances.
    BuildLiquidDeck();
    std::string text;
    text = adsim::test::V1DeckText(data, "simulation");
    rapidjson::Document doc;
    doc.Parse(text.c_str());
    ASSERT_FALSE(doc.HasParseError());
    rapidjson::Value& root = doc.HasMember("simulation") ? doc["simulation"] : doc["value0"];
    rapidjson::Value& fluid = root["Fluid"];
    ASSERT_EQ(fluid["cereal_class_version"].GetInt(), 8);
    fluid["cereal_class_version"].SetInt(7);
    fluid.RemoveMember("User_Components");
    fluid.RemoveMember("Solute_Diffusivity");
    fluid.RemoveMember("Component_Abstol");
    // A v7 deck has only table components: drop PFOA's component entry.
    rapidjson::Value& comps = fluid["Components"];
    for (auto it = comps.Begin(); it != comps.End(); ++it)
      if (std::string(it->GetString()) == kPfoa) { comps.Erase(it); break; }
    rapidjson::StringBuffer buffer;
    rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
    doc.Accept(writer);

    UserData loaded;
    ASSERT_NO_THROW(LoadFromString(loaded, buffer.GetString()));
    EXPECT_TRUE(loaded.fluid.user_components_.empty());
    for (const auto& c : loaded.fluid.components_) {
      EXPECT_DOUBLE_EQ(loaded.fluid.SoluteDiffusivity(c), 0.0) << c;
      EXPECT_DOUBLE_EQ(loaded.fluid.ComponentAbsoluteTolerance(c), 0.0) << c;
      EXPECT_TRUE(loaded.fluid.solute_diffusivity_.count(c)) << c;
    }
  }

  // ---- deck checks ------------------------------------------------------------------

  TEST_F(UserComponentTest, ALiquidDeckWithAUserComponentPassesTheChecks) {
    BuildLiquidDeck();
    std::string err;
    EXPECT_TRUE(data.PerformChecks(err)) << err;
  }

  TEST_F(UserComponentTest, OnAGasDeckItIsRefused) {
    BuildLiquidDeck();
    data.fluid.phase_ = FluidPhase::GAS;
    std::string err;
    EXPECT_FALSE(Checks(err));
    EXPECT_NE(err.find("liquid fluid only"), std::string::npos) << err;
    // The cascade refuses it too.
    std::string why;
    EXPECT_FALSE(DefineUserComponent(data, {"Phenol", 0.09411, "", 1e-4, 0.0}, why));
    EXPECT_NE(why.find("liquid"), std::string::npos) << why;
  }

  TEST_F(UserComponentTest, ANameThatIsATableComponentOrAliasIsRefused) {
    BuildLiquidDeck();
    std::string err;
    EXPECT_FALSE(DefineUserComponent(data, {"ethanol", 0.046, "", 1e-4, 0.0}, err));
    EXPECT_NE(err.find("Ethanol"), std::string::npos) << err;
    EXPECT_FALSE(DefineUserComponent(data, {"CO2", 0.044, "", 1e-4, 0.0}, err));
    EXPECT_NE(err.find("CarbonDioxide"), std::string::npos) << err;
    // A hand-edited deck with such a name fails the checks.
    UserComponent nh3;
    nh3.name = "nh3";
    nh3.molar_mass = 0.017;
    data.fluid.user_components_.push_back(nh3);
    std::string msg;
    EXPECT_FALSE(data.fluid.UserComponentChecks(msg));
    EXPECT_NE(msg.find("Ammonia"), std::string::npos) << msg;
  }

  TEST_F(UserComponentTest, AnInvalidNameIsRefused) {
    BuildLiquidDeck();
    std::string err;
    EXPECT_FALSE(DefineUserComponent(data, {"6:2 FTS", 0.428, "", 3e-4, 0.0}, err));
    EXPECT_NE(err.find("Invalid user component name"), std::string::npos) << err;
    EXPECT_TRUE(DefineUserComponent(data, {"6:2-FTS", 0.428, "", 3e-4, 0.0}, err)) << err;
  }

  TEST_F(UserComponentTest, ADuplicateNameIsRefused) {
    BuildLiquidDeck();
    std::string err;
    EXPECT_FALSE(DefineUserComponent(data, {"pfoa", 0.41, "", 3e-4, 0.0}, err));
    EXPECT_NE(err.find("already has"), std::string::npos) << err;
  }

  TEST_F(UserComponentTest, ANonPositiveMolarMassIsRefused) {
    BuildLiquidDeck();
    std::string err;
    EXPECT_FALSE(DefineUserComponent(data, {"Phenol", 0.0, "", 1e-4, 0.0}, err));
    EXPECT_FALSE(DefineUserComponent(data, {"Phenol", -0.1, "", 1e-4, 0.0}, err));
    data.fluid.FindUserComponent(kPfoa)->molar_mass = 0.0;
    std::string msg;
    EXPECT_FALSE(Checks(msg));
    EXPECT_NE(msg.find("molar mass"), std::string::npos) << msg;
  }

  TEST_F(UserComponentTest, AsTheSolventItIsRefused) {
    BuildLiquidDeck();
    auto& comps = data.fluid.components_;
    std::iter_swap(comps.begin(), std::find(comps.begin(), comps.end(), kPfoa));
    std::string err;
    EXPECT_FALSE(data.fluid.UserComponentChecks(err));
    EXPECT_NE(err.find("is the solvent"), std::string::npos) << err;
    // A deck without a solvent cannot define one either.
    UserData empty;
    empty.fluid.phase_ = FluidPhase::LIQUID;
    std::string why;
    EXPECT_FALSE(DefineUserComponent(empty, {"Phenol", 0.094, "", 1e-4, 0.0}, why));
    EXPECT_NE(why.find("solvent"), std::string::npos) << why;
  }

  TEST_F(UserComponentTest, NeitherMolarVolumeNorDiffusivityIsRefused) {
    BuildLiquidDeck();
    std::string err;
    EXPECT_FALSE(DefineUserComponent(data, {"Phenol", 0.094, "", 0.0, 0.0}, err));
    EXPECT_NE(err.find("molar volume"), std::string::npos) << err;
    data.fluid.solute_molar_volume_[kPfoa] = 0.0;
    std::string msg;
    EXPECT_FALSE(Checks(msg));
    EXPECT_NE(msg.find("needs its molar volume"), std::string::npos) << msg;
    data.fluid.solute_diffusivity_[kPfoa] = 4e-10;  // a diffusivity is enough
    msg.clear();
    EXPECT_TRUE(Checks(msg)) << msg;
  }

  TEST_F(UserComponentTest, AComponentWithoutTableEntryOrDefinitionIsRefused) {
    BuildLiquidDeck();
    data.fluid.user_components_.clear();  // a hand-edited deck
    std::string err;
    EXPECT_FALSE(Checks(err));
    EXPECT_NE(err.find("no user definition"), std::string::npos) << err;
  }

  // ---- cascades ---------------------------------------------------------------------

  TEST_F(UserComponentTest, DefineAddsItToEveryMoleFractionMapAndAdsorbent) {
    BuildLiquidDeck();
    EXPECT_TRUE(data.ic.mole_fraction.count(kPfoa));
    for (const auto& step : data.cycle.step_list_) {
      if (auto* p = dynamic_cast<PressureBoundaryCondition*>(step.top_boundary_condition_.get()))
        EXPECT_TRUE(p->mole_fraction_.count(kPfoa));
      if (auto* f = dynamic_cast<FlowBoundaryCondition*>(step.bottom_boundary_condition_.get()))
        for (const auto& s : f->streams_) EXPECT_TRUE(s->mole_fraction.count(kPfoa));
    }
    const auto& source = GetAdsorbent(ads_id_).adsorption_source_;
    EXPECT_TRUE(source.mass_transfer_models_.count(kPfoa));
    EXPECT_TRUE(source.heat_of_adsorption_.count(kPfoa));
    EXPECT_TRUE(data.fluid.gas_heat_capacity_.count(kPfoa));
    EXPECT_DOUBLE_EQ(data.fluid.gas_heat_capacity_.at(kPfoa).Get(), Fluid::kDefaultGasHeatCapacity);
    // The manifest describes it from the definition.
    const ComponentInfo info = DescribeComponent(kPfoa, data.fluid);
    EXPECT_TRUE(info.user_defined);
    EXPECT_EQ(info.formula, "C8HF15O2");
    EXPECT_DOUBLE_EQ(info.molar_mass, kPfoaMolarMass);
  }

  TEST_F(UserComponentTest, EditChangesTheFieldsAndRefusesAnInvalidResult) {
    BuildLiquidDeck();
    std::string err;
    UserComponentEdit e;
    e.molar_mass = 0.5;
    e.formula = "X";
    e.diffusivity = 6e-10;
    ASSERT_TRUE(EditUserComponent(data, kPfoa, e, err)) << err;
    data.EvaluateAllExpressions();
    EXPECT_DOUBLE_EQ(data.fluid.ComponentMolarMass(kPfoa), 0.5);
    EXPECT_EQ(data.fluid.FindUserComponent(kPfoa)->formula, "X");
    EXPECT_DOUBLE_EQ(data.fluid.SoluteDiffusivity(kPfoa), 6e-10);

    UserComponentEdit bad;
    bad.molar_mass = -1.0;
    EXPECT_FALSE(EditUserComponent(data, kPfoa, bad, err));
    data.EvaluateAllExpressions();
    EXPECT_DOUBLE_EQ(data.fluid.ComponentMolarMass(kPfoa), 0.5);  // unchanged
    EXPECT_FALSE(EditUserComponent(data, "Unknown", e, err));
    EXPECT_FALSE(EditUserComponent(data, kWater, e, err));  // a table component is not a user one
  }

  TEST_F(UserComponentTest, RemoveDeletesTheDefinitionAndIsRefusedWhileAReactionUsesIt) {
    BuildLiquidDeck();
    std::string err;
    const ReactionID r = build::AddReaction(data, ads_id_, "Degradation", {{kPfoa, -1.0}, {"Methanol", 1.0}},
                                            "power_law");
    EXPECT_FALSE(RemoveComponentFromDeck(data, kPfoa, err));
    EXPECT_NE(err.find("is used by"), std::string::npos) << err;
    EXPECT_TRUE(data.fluid.IsUserComponent(kPfoa));

    ASSERT_TRUE(RemoveReaction(data, ads_id_, r, err)) << err;
    ASSERT_TRUE(RemoveComponentFromDeck(data, kPfoa, err)) << err;
    EXPECT_FALSE(data.fluid.IsUserComponent(kPfoa));
    EXPECT_FALSE(data.fluid.solute_molar_volume_.count(kPfoa));
    EXPECT_FALSE(data.ic.mole_fraction.count(kPfoa));
    EXPECT_FALSE(IsAvailableComponent(data.fluid, kPfoa));
    // Not a table component: it cannot be added back without a definition.
    EXPECT_FALSE(AddComponentToDeck(data, kPfoa, err));
  }

  TEST_F(UserComponentTest, TheBuilderOpDefinesOne) {
    BuildLiquidDeck();
    build::DefineUserComponent(data, "Phenol", 0.09411, "C6H6O", 1.03e-4, 0.0);
    EXPECT_TRUE(data.fluid.IsUserComponent("Phenol"));
    EXPECT_THROW(build::DefineUserComponent(data, "Benzene", 0.078, "", 1e-4, 0.0), std::invalid_argument);
  }

  // ---- diffusivity ------------------------------------------------------------------

  TEST_F(UserComponentTest, TheConstantDiffusivityIsUsedExactlyAndWilkeChangOtherwise) {
    BuildLiquidDeck();
    data.fluid.solute_diffusivity_["Methanol"] = 1.234e-9;  // a table component takes it too
    std::string err;
    ASSERT_TRUE(data.PerformChecks(err)) << err;
    Equations eq;
    data.Initialise(eq);
    RunContext context(data, eq);
    eq.UpdateIndependentEquations(context);

    for (double D : eq.molecular_diffusion.at("Methanol").var) EXPECT_EQ(D, 1.234e-9);

    // PFOA: Wilke-Chang with the user's V_A, by hand.
    const LiquidProperties* water = FindLiquidProperties(kWater);
    ASSERT_NE(water, nullptr);
    const double T = 298.15;
    const double phi = 2.6, M_B = GetMolarMass(kWater);
    const double mu = LiquidViscosity(*water, T);
    // D = 7.4e-8 (phi M_B[g/mol])^0.5 T / (mu[cP] V_A[cm3/mol]^0.6) [cm2/s]
    const double hand = 7.4e-8 * std::sqrt(phi * M_B * 1e3) * T / (mu * 1e3 * std::pow(kPfoaVA * 1e6, 0.6)) * 1e-4;
    for (double D : eq.molecular_diffusion.at(kPfoa).var) EXPECT_NEAR(D, hand, 1e-12 * hand);
  }

  // ---- trace tolerances -------------------------------------------------------------

  TEST_F(UserComponentTest, TraceTolerancesScaleWithTheFeed) {
    const double x_feed = 2e-12;
    BuildLiquidDeck(x_feed);
    std::string err;
    ASSERT_TRUE(data.PerformChecks(err)) << err;
    Equations eq;
    data.Initialise(eq);
    const double s = data.settings.trace_tolerance_factor.Get();
    EXPECT_DOUBLE_EQ(s, IDASettings::kDefaultTraceToleranceFactor);
    EXPECT_DOUBLE_EQ(eq.mole_fraction.at(kPfoa).abstol, s * x_feed);
    EXPECT_DOUBLE_EQ(eq.mole_fraction.at(kWater).abstol, Equations::kTraceToleranceCap);
    EXPECT_DOUBLE_EQ(eq.mole_fraction.at("Methanol").abstol, Equations::kTraceToleranceCap);  // fed nowhere
    // q* = k c = k x C at the feed: the Henry isotherm of a liquid.
    const double C = data.fluid.LiquidEquationOfState().Concentration(1e5, 298.15);
    const double q = 1e-2 * x_feed * C;
    EXPECT_NEAR(eq.ads_concentration.at(ads_id_).at(kPfoa).abstol, s * q, 1e-9 * s * q);

    // The user's tolerance replaces s x_ref, and scales the loading's.
    data.fluid.component_abstol_[kPfoa] = 1e-18;
    data.EvaluateAllExpressions();
    data.Initialise(eq);
    EXPECT_DOUBLE_EQ(eq.mole_fraction.at(kPfoa).abstol, 1e-18);
    EXPECT_NEAR(eq.ads_concentration.at(ads_id_).at(kPfoa).abstol, 1e-18 * q / x_feed, 1e-9 * 1e-18 * q / x_feed);
  }

  TEST_F(UserComponentTest, AGasDeckKeepsTheScalarTolerances) {
    AddComponents({ "Nitrogen", "CarbonDioxide" });
    auto [layer_id, ads_id] = AddLayer("Bed");
    AddIsotherm({ "Nitrogen" }, ads_id, std::make_unique<InertIsotherm>("Nitrogen"));
    auto henry = std::make_unique<HenryIsotherm>("CarbonDioxide");
    henry->params_["CarbonDioxide"].k = 1e-5;
    AddIsotherm({ "CarbonDioxide" }, ads_id, std::move(henry));
    AddLinearDrivingForceModel(ads_id, "Nitrogen", 0.1);
    AddLinearDrivingForceModel(ads_id, "CarbonDioxide", 0.1);
    SetHOA(ads_id, "Nitrogen", 0.0);
    SetHOA(ads_id, "CarbonDioxide", 0.0);
    AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
    AddInitialConditions(1e5, 298.15, 298.15, { {"Nitrogen", 1.0 - 1e-12}, {"CarbonDioxide", 1e-12} });
    AddStep("Feed", 10.0);
    ConfigureCycle(1);
    Equations eq;
    data.Initialise(eq);
    for (const auto& [c, field] : eq.mole_fraction) EXPECT_EQ(field.abstol, 1e-8) << c;
    for (const auto& [id, m] : eq.ads_concentration)
      for (const auto& [c, eq] : m) EXPECT_EQ(eq.abstol, 1e-8) << c;
  }

  // ---- mass-concentration units -----------------------------------------------------

  TEST_F(UserComponentTest, MassUnitsRoundTripExactlyAtTheReferenceState) {
    BuildLiquidDeck();
    data.EvaluateAllExpressions();
    ParameterRegistry registry(data);
    const Parameter* any_inlet = nullptr;
    for (const auto& p : registry.All())
      if (p.Path().find(".y[PFOA]") != std::string::npos && p.Path().rfind("endpoint[", 0) == 0) {
        any_inlet = &p;
        break;
      }
    ASSERT_NE(any_inlet, nullptr);
    Parameter& y = registry.Get(any_inlet->Path());
    EXPECT_EQ(y.Info().mass_unit, "kg/m3");
    EXPECT_DOUBLE_EQ(y.MassConcentrationFactor(), kPfoaMolarMass / kV0);

    y.SetText("1 [mg/L]");
    data.EvaluateAllExpressions();
    const double x = 1e-3 * kV0 / kPfoaMolarMass;  // 1 mg/L = 1e-3 kg/m3
    EXPECT_NEAR(y.GetValue(), x, 1e-15 * x);
    EXPECT_NEAR(y.GetValueIn("mg/L"), 1.0, 1e-14);
    EXPECT_NEAR(y.GetValueIn("ng/L"), 1e6, 1e-8);
    EXPECT_NEAR(y.GetValueIn("kg/m3"), 1e-3, 1e-17);
    EXPECT_DOUBLE_EQ(y.GetValueIn("%"), 100.0 * y.GetValue());  // its own dimension still works
    y.SetText("250 ng/L");
    EXPECT_NEAR(y.GetValueIn("ng/L"), 250.0, 1e-10);
    EXPECT_THROW(y.SetText("1 [bar]"), std::invalid_argument);
    EXPECT_THROW(y.GetValueIn("bar"), std::invalid_argument);

    // The initial state too; a gas deck's composition has no mass unit.
    Parameter& y0 = registry.Get("initial.y[PFOA]");
    EXPECT_EQ(y0.Info().mass_unit, "kg/m3");
    data.fluid.phase_ = FluidPhase::GAS;
    ParameterRegistry gas(data);
    EXPECT_EQ(gas.Get("initial.y[Methanol]").Info().mass_unit, "");
    EXPECT_THROW(gas.Get("initial.y[Methanol]").SetText("1 [mg/L]"), std::invalid_argument);
  }

  TEST_F(UserComponentTest, RegistryLeavesOfTheUserComponent) {
    BuildLiquidDeck();
    ParameterRegistry registry(data);
    Parameter& m = registry.Get("fluid.user_component[PFOA].molar_mass");
    EXPECT_DOUBLE_EQ(m.GetValue(), kPfoaMolarMass);
    m.SetText("500 [g/mol]");
    data.EvaluateAllExpressions();
    EXPECT_DOUBLE_EQ(data.fluid.ComponentMolarMass(kPfoa), 0.5);
    Parameter& f = registry.Get("fluid.user_component[PFOA].formula");
    EXPECT_EQ(f.GetText(), "C8HF15O2");
    EXPECT_NO_THROW(registry.Get("fluid.solute_diffusivity[PFOA]"));
    EXPECT_NO_THROW(registry.Get("fluid.component_abstol[Water]"));
    EXPECT_NO_THROW(registry.Get("settings.trace_tolerance_factor"));
  }

}  // namespace adsim
