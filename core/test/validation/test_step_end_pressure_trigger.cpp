/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Steps that end on a bed-end pressure (StepEndCondition).
//
// An isothermal bed of inert packing is pressurised through a closed top by a
// constant molar feed, then blown down through a linear valve. Both have
// closed forms:
//
//   pressurisation:  P(t) = P0 + n_dot R T t / V_void
//                    t*   = (P* - P0) V_void / (n_dot R T)
//   valve blowdown:  P(t) = P_d + (P0 - P_d) exp(-t / tau),  tau = V_void 1e5 / (R T cv)
//                    t*   = tau ln((P0 - P_d) / (P* - P_d))
//
// Each step ends on its end pressure. The tests check that the step ends at
// the crossing (the watched face pressure equals the target to the
// integrator's tolerance), that the step length matches the closed form, that
// an unreached target ends the step at its maximum time, that the measured
// cycle time is the sum of the step lengths, that the chunked solver agrees,
// and that a deck without an end condition saves unchanged.

#include "validation_helpers.h"

#include <cereal/archives/json.hpp>
#include <sstream>

namespace adsim {

  using namespace adsim::validation;

  class StepEndPressureTriggerTest : public UserDataTest {
  public:
    LayerID layer_id{};
    AdsorbentID ads_id{};

    static constexpr double kLength = 1.0;        // [m]
    static constexpr double kDiameter = 0.1;      // [m]
    static constexpr double kVoidFraction = 0.4;  // [-] bed void; particle void zero
    static constexpr double kTemperature = 298.0; // [K]
    static constexpr double kP0 = 1.0e5;          // [Pa] initial pressure
    static constexpr double kFeed = 0.005;        // [mol/s] pressurisation feed
    static constexpr double kHigh = 3.0e5;        // [Pa] pressurisation end pressure (top)
    static constexpr double kLow = 1.5e5;         // [Pa] blowdown end pressure (bottom)
    static constexpr double kDownstream = 1.0e5;  // [Pa] valve downstream pressure
    static constexpr double kCv = 1.5e-3;         // valve coefficient

    // Inert, non-adsorbing packing with heavy thermal ballast: the gas holds
    // a fraction of a percent of the bed's heat capacity, so compression and
    // expansion barely move the temperature.
    void BuildInertBed(int n_cells) {
      AddComponents({"Nitrogen", "Oxygen"});
      auto ids = AddLayer("Inert Packing");
      layer_id = ids.first;
      ads_id = ids.second;
      auto& layer = GetLayer(layer_id);
      layer.domain_.length = kLength;
      layer.domain_.n_cells = n_cells;
      layer.eb_ = kVoidFraction;
      layer.particle_diameter_ = 0.004;
      std::get<CylinderBed>(data.bed.shape_).diameter = kDiameter;
      auto& adsorbent = GetAdsorbent(ads_id);
      adsorbent.ep_ = 0.0;
      adsorbent.solid_density_ = 1200.0;
      adsorbent.heat_capacity_ = 1000.0;
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(kP0, kTemperature, kTemperature, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}}, 0.0);
    }

    double VoidVolume() const { return kVoidFraction * 0.25 * M_PI * kDiameter * kDiameter * kLength; }
    double Tau() const { return VoidVolume() * 1.0e5 / (kR * kTemperature * kCv); }

    // Bottom feed at kFeed, top closed; ends when the top reaches `target`.
    void AddPressurisation(const std::string& name, double max_time, double target) {
      AddStep(name, max_time);
      Step& step = data.cycle.GetStep(name);
      auto inlet = CreateNoValveInletStream(CreateMolarFlowBC(kFeed), {{"Nitrogen", 1.0}, {"Oxygen", 0.0}},
                                            kTemperature);
      auto inlet_bc = std::make_unique<FlowBoundaryCondition>();
      inlet_bc->direction_ = BoundaryDirection::INLET;
      inlet_bc->location_ = BoundaryLocation::BOTTOM;
      inlet_bc->streams_.push_back(std::move(inlet));
      step.bottom_boundary_condition_ = std::move(inlet_bc);
      auto closed = std::make_unique<ClosedBoundaryCondition>();
      closed->location_ = BoundaryLocation::TOP;
      step.top_boundary_condition_ = std::move(closed);
      step.end_condition_.enabled_ = true;
      step.end_condition_.location_ = BoundaryLocation::TOP;
      step.end_condition_.pressure_ = target;
    }

    // Bottom closed, top valve to kDownstream; ends when the bottom falls to `target`.
    void AddBlowdown(const std::string& name, double max_time, double target) {
      AddStep(name, max_time);
      Step& step = data.cycle.GetStep(name);
      auto closed = std::make_unique<ClosedBoundaryCondition>();
      closed->location_ = BoundaryLocation::BOTTOM;
      step.bottom_boundary_condition_ = std::move(closed);
      auto outlet_bc = std::make_unique<FlowBoundaryCondition>();
      outlet_bc->direction_ = BoundaryDirection::OUTLET;
      outlet_bc->location_ = BoundaryLocation::TOP;
      outlet_bc->streams_.push_back(CreateValveOutletStream(CreateConstantBoundaryValue(kDownstream), kCv));
      step.top_boundary_condition_ = std::move(outlet_bc);
      step.end_condition_.enabled_ = true;
      step.end_condition_.location_ = BoundaryLocation::BOTTOM;
      step.end_condition_.direction_ = EndPressureDirection::FALLING;
      step.end_condition_.pressure_ = target;
    }

    void Configure(int cycles) {
      ConfigureCycle(cycles);
      data.settings.reltol = 1e-8;
      data.settings.max_cycles_to_keep_ = cycles;
    }

    // The logged face pressure at a bed end at the step's last instant.
    static double EndFacePressure(const EquationLog& log, int cycle, int step, BoundaryLocation where) {
      const auto P = log.GetVariable(cycle, step, VariableType::PRESSURE);
      if (P.values.empty()) return std::numeric_limits<double>::quiet_NaN();
      const auto& row = P.values.back();
      const size_t n = row.size();
      return where == BoundaryLocation::TOP ? 0.5 * (row[n - 1] + row[n - 2]) : 0.5 * (row[0] + row[1]);
    }
  };

  // A pressurisation and a blowdown, two cycles: each step stops at its end
  // pressure (to the integrator's tolerance) after the closed-form time.
  TEST_F(StepEndPressureTriggerTest, StepsEndAtTheirEndPressureAfterTheAnalyticTime) {
    BuildInertBed(20);
    AddPressurisation("Pressurise", 1000.0, kHigh);
    AddBlowdown("Blowdown", 1000.0, kLow);
    Configure(2);

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";

    const auto& log = solver.GetLog();
    const double V = VoidVolume();
    for (int cycle = 0; cycle < 2; ++cycle) {
      const auto& records = solver.GetKPIHistory().StepPressures(cycle);
      ASSERT_EQ(records.size(), 2u);

      // Pressurisation from the cycle's start pressure (the previous blowdown's end).
      const double p_start = cycle == 0 ? kP0 : kLow;
      const double t_press = (kHigh - p_start) * V / (kFeed * kR * kTemperature);
      EXPECT_TRUE(records[0].triggered);
      EXPECT_NEAR(records[0].duration, t_press, 0.01 * t_press)
          << "cycle " << cycle << ": pressurisation time off the closed form";
      EXPECT_NEAR(EndFacePressure(log, cycle, 0, BoundaryLocation::TOP), kHigh, 1e-6 * kHigh)
          << "cycle " << cycle << ": the step did not stop at its end pressure";
      EXPECT_NEAR(records[0].top, kHigh, 1e-6 * kHigh);

      const double t_blow = Tau() * std::log((kHigh - kDownstream) / (kLow - kDownstream));
      EXPECT_TRUE(records[1].triggered);
      EXPECT_NEAR(records[1].duration, t_blow, 0.02 * t_blow)
          << "cycle " << cycle << ": blowdown time off the closed form";
      EXPECT_NEAR(EndFacePressure(log, cycle, 1, BoundaryLocation::BOTTOM), kLow, 1e-6 * kLow)
          << "cycle " << cycle << ": the step did not stop at its end pressure";

      // The cycle time is a result: the sum of the step lengths, which the
      // productivity and production rate divide by.
      const double cycle_time = log.sys_data.CycleTime(cycle);
      EXPECT_NEAR(cycle_time, records[0].duration + records[1].duration, 1e-9 * cycle_time);
      EXPECT_NEAR(records[1].time, cycle_time, 1e-9 * cycle_time);
      EXPECT_LT(cycle_time, data.cycle.GetCycleTime());
    }
  }

  // A target the step never reaches: the step runs to its maximum time.
  TEST_F(StepEndPressureTriggerTest, UnreachedEndPressureEndsAtTheMaximumTime) {
    BuildInertBed(20);
    const double max_time = 20.0;
    AddPressurisation("Pressurise", max_time, 1.0e7);
    Configure(1);

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";

    const auto& r = solver.GetKPIHistory().StepPressures(0).at(0);
    EXPECT_FALSE(r.triggered);
    EXPECT_NEAR(r.duration, max_time, 1e-9 * max_time);
    const double expected = kP0 + kFeed * kR * kTemperature * max_time / VoidVolume();
    EXPECT_NEAR(EndFacePressure(solver.GetLog(), 0, 0, BoundaryLocation::TOP), expected, 0.01 * (expected - kP0));
  }

  // The chunked solver (the GUI's) ends the steps at the same instants.
  TEST_F(StepEndPressureTriggerTest, ChunkedSolverAgreesWithTheBlockingSolver) {
    BuildInertBed(20);
    AddPressurisation("Pressurise", 1000.0, kHigh);
    AddBlowdown("Blowdown", 1000.0, kLow);
    Configure(2);
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;

    std::vector<double> blocking;
    {
      CoupledSolver solver{data};
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      for (int c = 0; c < 2; ++c)
        for (const auto& r : solver.GetKPIHistory().StepPressures(c)) blocking.push_back(r.duration);
    }

    CoupledSolverChuncked chunked{data};
    chunked.Start();
    ASSERT_TRUE(chunked.IsActive()) << chunked.GetStatus().GetMessage();
    for (int chunks = 0; chunked.IsActive() && chunks < 20000; ++chunks) chunked.Integrate(50);
    ASSERT_NE(chunked.GetStatus().GetStatus(), SolverStatus::FAILED) << chunked.GetStatus().GetMessage();
    std::vector<double> stepped;
    for (int c = 0; c < 2; ++c)
      for (const auto& r : chunked.GetKPIHistory().StepPressures(c)) stepped.push_back(r.duration);

    ASSERT_EQ(stepped.size(), blocking.size());
    for (size_t i = 0; i < blocking.size(); ++i)
      EXPECT_NEAR(stepped[i], blocking[i], 1e-6 * blocking[i]) << "step " << i;
  }

  TEST_F(StepEndPressureTriggerTest, ChecksRejectANonPositiveEndPressure) {
    BuildInertBed(10);
    AddPressurisation("Pressurise", 100.0, 0.0);
    Configure(1);
    std::string error;
    EXPECT_FALSE(data.PerformChecks(error));
    EXPECT_NE(error.find("end pressure"), std::string::npos) << error;
  }

  // The end condition is written to a deck only when it is set: a deck
  // without one saves as before, and one with it round-trips.
  TEST_F(StepEndPressureTriggerTest, DeckCarriesTheConditionOnlyWhenSet) {
    auto save = [](const Cycle& cycle) {
      std::ostringstream os;
      {
        cereal::JSONOutputArchive ar(os);
        ar(cereal::make_nvp("cycle", cycle));
      }
      return os.str();
    };

    Cycle plain;
    plain.AddStep("Feed");
    EXPECT_EQ(save(plain).find("End_Condition"), std::string::npos);

    Cycle with;
    with.AddStep("Evacuate");
    StepEndCondition& end = with.step_list_[0].end_condition_;
    end.enabled_ = true;
    end.location_ = BoundaryLocation::TOP;
    end.direction_ = EndPressureDirection::FALLING;
    end.pressure_ = 1.0e4;
    const std::string json = save(with);
    ASSERT_NE(json.find("End_Condition"), std::string::npos);

    Cycle loaded;
    {
      std::istringstream is(json);
      cereal::JSONInputArchive ar(is);
      ar(cereal::make_nvp("cycle", loaded));
    }
    const StepEndCondition& back = loaded.step_list_.at(0).end_condition_;
    EXPECT_TRUE(back.enabled_);
    EXPECT_EQ(back.location_, BoundaryLocation::TOP);
    EXPECT_EQ(back.direction_, EndPressureDirection::FALLING);
    EXPECT_DOUBLE_EQ(back.pressure_.Get(), 1.0e4);
    EXPECT_TRUE(loaded.HasEndConditions());
    EXPECT_EQ(save(loaded), json);
  }

} // namespace adsim
