/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The component-order cascades of deck_edit.h: MoveComponent and SetSolvent.
// A move and the reverse move give the same deck, refused moves change
// nothing, the KPI configuration follows the order, and on a liquid deck the
// new first component is the solvent whose liquid data the run takes.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include "../src/pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/liquid_properties.h"

#include "../fixtures/user_data_test.h"

namespace adsim {

  namespace {

    const std::filesystem::path kDecks = std::filesystem::current_path() / ".." / "examples" / "decks";

    std::string ReadDeck(const std::string& name) {
      std::ifstream in(kDecks / name, std::ios::binary);
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }

    // The saved deck; SaveToString counts saves in info.sim_version, which is
    // put back so that two saves of the same deck compare equal.
    std::string Saved(UserData& data) {
      const auto version = data.info.sim_version;
      std::string text;
      SaveToString(data, text);
      data.info.sim_version = version;
      return text;
    }

    std::vector<std::string> KpiOrder(const UserData& data) {
      std::vector<std::string> out;
      for (const auto& c : data.kpi_config.per_component) out.push_back(c.product_component);
      return out;
    }

  }  // namespace

  TEST(MoveComponent, AMoveAndTheReverseMoveGiveTheSameDeck) {
    // Every gas example deck with at least two components: each component to
    // each position and back.
    size_t decks = 0;
    for (const char* name : {"Perez2019_A.json", "Ward2022_Q100ccm.json", "Fernandez2015_RFR_Dry.json"}) {
      UserData data;
      LoadDeckFlexible(data, ReadDeck(name));
      const auto components = data.fluid.components_;
      ASSERT_GE(components.size(), 2u) << name;
      SyncKpiConfigToComponents(data);
      const std::string original = Saved(data);
      for (size_t from = 0; from < components.size(); ++from) {
        for (size_t to = 0; to < components.size(); ++to) {
          std::string err;
          ASSERT_TRUE(MoveComponent(data, components[from], to, err)) << name << ": " << err;
          EXPECT_EQ(data.fluid.components_[to], components[from]);
          EXPECT_EQ(KpiOrder(data), data.fluid.components_) << name;
          ASSERT_TRUE(MoveComponent(data, components[from], from, err)) << err;
          EXPECT_EQ(data.fluid.components_, components);
          EXPECT_EQ(Saved(data), original) << name << ": " << components[from] << " to " << to << " and back";
        }
      }
      ++decks;
    }
    EXPECT_EQ(decks, 3u);
  }

  TEST(MoveComponent, OnlyTheOrderChanges) {
    UserData data;
    LoadDeckFlexible(data, ReadDeck("Perez2019_A.json"));
    SyncKpiConfigToComponents(data);
    ASSERT_GE(data.fluid.components_.size(), 2u);
    const std::string last = data.fluid.components_.back();
    // Mark the last component's KPI entry so its move can be followed.
    data.kpi_config.per_component.back().tracked = !data.kpi_config.per_component.back().tracked;
    const bool tracked = data.kpi_config.per_component.back().tracked;
    const std::vector<std::string> components = data.fluid.components_;
    const std::string before = Saved(data);

    std::string err;
    ASSERT_TRUE(MoveComponent(data, last, 0, err)) << err;
    EXPECT_EQ(data.fluid.components_.front(), last);
    EXPECT_EQ(data.kpi_config.per_component.front().product_component, last);
    EXPECT_EQ(data.kpi_config.per_component.front().tracked, tracked);

    // With the old order restored by hand, the deck is the one before.
    std::vector<std::string> order = data.fluid.components_;
    std::rotate(order.begin(), order.begin() + 1, order.end());
    EXPECT_EQ(order, components);
    data.fluid.components_ = order;
    SyncKpiConfigToComponents(data);
    EXPECT_EQ(Saved(data), before);
  }

  TEST(MoveComponent, RefusedMovesChangeNothing) {
    UserData data;
    LoadDeckFlexible(data, ReadDeck("Perez2019_A.json"));
    const std::string original = Saved(data);
    const auto& c = data.fluid.components_;
    std::string err;
    EXPECT_FALSE(MoveComponent(data, "Unobtainium", 0, err));
    EXPECT_NE(err.find("Unobtainium"), std::string::npos) << err;
    err.clear();
    EXPECT_FALSE(MoveComponent(data, c.front(), c.size(), err));
    EXPECT_NE(err.find("position"), std::string::npos) << err;
    err.clear();
    EXPECT_FALSE(SetSolvent(data, c.back(), err));  // a gas deck has no solvent
    EXPECT_NE(err.find("gas"), std::string::npos) << err;
    EXPECT_EQ(Saved(data), original);
    // A move to the component's own position is a no-op.
    ASSERT_TRUE(MoveComponent(data, c.front(), 0, err)) << err;
    EXPECT_EQ(Saved(data), original);
  }

  class SolventTest : public UserDataTest {
  protected:
    static constexpr double kT = 298.15;
    static constexpr double kP = 1.0e5;

    // A liquid of water and methanol through an inert bed. The liquid
    // constants are 0 (auto), so they come from the solvent's data.
    void Build() {
      AddComponents({ "Water", "Methanol" });
      data.fluid.phase_ = FluidPhase::LIQUID;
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
      ads.thermal_conductivity_ = 0.5;
      ads.ep_ = 0.0;
      for (const char* c : {"Water", "Methanol"}) {
        AddIsotherm({ c }, ads_id, std::make_unique<InertIsotherm>(c));
        AddLinearDrivingForceModel(ads_id, c, 1.0);
        SetHOA(ads_id, c, 0.0);
      }
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(kP, kT, kT, { {"Water", 0.0}, {"Methanol", 1.0} });
      AddStep("Feed", 5.0);
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(1e-4), { {"Water", 0.0}, {"Methanol", 1.0} }, kT));
      AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kP), BoundaryLocation::TOP, "Feed",
                          { {"Water", 0.0}, {"Methanol", 1.0} });
      ConfigureCycle(1);
      data.settings.css.method_ = CSSMethod::NONE;
    }

    // The molar concentration of the liquid at the end of the run [mol/m3],
    // in the middle cell.
    double RunConcentration() {
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      CoupledSolver solver{data};
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      const auto log = solver.GetLog().GetVariable(0, 0, VariableType::MOLAR_CONCENTRATION);
      const auto& last = log.values.back();
      return last[last.size() / 2];
    }
  };

  TEST_F(SolventTest, SetSolventMakesTheNewFirstComponentTheSolventOfTheRun) {
    Build();
    EXPECT_EQ(data.fluid.Solvent(), "Water");
    const double v_water = data.fluid.LiquidEquationOfState().v0;

    std::string err;
    ASSERT_TRUE(SetSolvent(data, "Methanol", err)) << err;
    EXPECT_EQ(data.fluid.components_, (std::vector<std::string>{"Methanol", "Water"}));
    EXPECT_EQ(data.fluid.Solvent(), "Methanol");
    EXPECT_EQ(data.fluid.SolventLiquidProperties(), FindLiquidProperties("Methanol"));
    const double v_methanol = data.fluid.LiquidEquationOfState().v0;
    // Methanol: 32.04 g/mol at 0.787 g/cm3, about 4.07e-5 m3/mol; water 1.81e-5.
    EXPECT_NEAR(v_methanol, 4.07e-5, 0.02e-5);
    EXPECT_GT(v_methanol, 2.0 * v_water);

    // The run's liquid has the methanol molar volume.
    const double C = RunConcentration();
    EXPECT_NEAR(C * v_methanol, 1.0, 1e-4) << "C = " << C;
  }

  TEST_F(SolventTest, AUserComponentCannotBecomeTheSolvent) {
    Build();
    std::string err;
    ASSERT_TRUE(DefineUserComponent(data, {"PFOA", 0.41407, "C8HF15O2", 3.6e-4, 0.0}, err)) << err;
    SyncKpiConfigToComponents(data);
    const std::string original = Saved(data);
    EXPECT_FALSE(SetSolvent(data, "PFOA", err));
    EXPECT_NE(err.find("user component"), std::string::npos) << err;
    // Moving the solvent away would leave the user component first, too.
    ASSERT_TRUE(MoveComponent(data, "PFOA", 1, err)) << err;  // Water, PFOA, Methanol
    err.clear();
    EXPECT_FALSE(MoveComponent(data, "Water", 2, err));
    EXPECT_NE(err.find("PFOA"), std::string::npos) << err;
    ASSERT_TRUE(MoveComponent(data, "PFOA", 2, err)) << err;
    EXPECT_EQ(Saved(data), original);
    // A table component can still take its place.
    ASSERT_TRUE(SetSolvent(data, "Methanol", err)) << err;
    EXPECT_EQ(data.fluid.Solvent(), "Methanol");
    std::string checks;
    EXPECT_TRUE(data.fluid.UserComponentChecks(checks)) << checks;
  }

}  // namespace adsim
