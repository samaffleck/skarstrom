/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Steps that end on a bed-end pressure (StepEndCondition): the measuring
// point, the checks and the closed forms not in test_step_end_pressure_trigger.
//
// An isothermal bed of inert packing (no adsorption, heavy thermal ballast):
//
//   blowdown on a set exponential boundary pressure (bottom closed):
//     P_b(t) = P_end + (P0 - P_end) exp(-lambda t),  lambda = ln(F) / t_r
//     the top face holds P_b, so a step that watches it ends at
//     t* = ln((P0 - P_end) / (P_target - P_end)) / lambda
//     to the integrator's tolerance, whatever the bed does.
//   evacuation by a vacuum pump at a constant actual volumetric flow Q (top
//   closed): n = P V / (R T), dn/dt = -P Q / (R T), so
//     P(t) = P_s exp(-Q t / V),  t* = (V / Q) ln(P_s / P_target)
//     (the small pressure drop along the bed aside).

#include "validation_helpers.h"

#include <cereal/archives/json.hpp>
#include <sstream>

#include "adsim/objects/compressor.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_view.h"
#include "adsim/parameters/parameter_registry.h"

namespace adsim {

  using namespace adsim::validation;

  class StepEndPressureGapsTest : public UserDataTest {
  public:
    LayerID layer_id{};
    AdsorbentID ads_id{};

    static constexpr double kLength = 1.0;        // [m]
    static constexpr double kDiameter = 0.1;      // [m]
    static constexpr double kVoidFraction = 0.4;  // [-] bed void; particle void zero
    static constexpr double kTemperature = 298.0; // [K]

    void BuildInertBed(int n_cells, double p0) {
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
      AddInitialConditions(p0, kTemperature, kTemperature, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}}, 0.0);
    }

    double VoidVolume() const { return kVoidFraction * 0.25 * M_PI * kDiameter * kDiameter * kLength; }

    void Configure(int cycles) {
      ConfigureCycle(cycles);
      data.settings.reltol = 1e-8;
      data.settings.max_cycles_to_keep_ = cycles;
    }

    // Bottom closed, top on an exponential boundary pressure to p_end over
    // the ramp time t_r (factor F = 100).
    void AddExponentialBlowdown(const std::string& name, double max_time, double p_end, double t_r) {
      AddStep(name, max_time);
      AddClosedBC(BoundaryLocation::BOTTOM, name);
      auto profile = CreateExponentialBoundaryValue(p_end, t_r);
      profile->use_step_time_ = false;
      AddPressureOutletBC(std::move(profile), BoundaryLocation::TOP, name, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
    }

    // Bottom feed at a constant molar flow, top closed, for a fixed time.
    void AddPressurisation(const std::string& name, double time, double feed) {
      AddStep(name, time);
      Step& step = data.cycle.GetStep(name);
      auto inlet = CreateNoValveInletStream(CreateMolarFlowBC(feed), {{"Nitrogen", 1.0}, {"Oxygen", 0.0}},
                                            kTemperature);
      inlet->name_ = "Feed";
      auto inlet_bc = std::make_unique<FlowBoundaryCondition>();
      inlet_bc->direction_ = BoundaryDirection::INLET;
      inlet_bc->location_ = BoundaryLocation::BOTTOM;
      inlet_bc->streams_.push_back(std::move(inlet));
      step.bottom_boundary_condition_ = std::move(inlet_bc);
      AddClosedBC(BoundaryLocation::TOP, name);
    }

    // Top closed, bottom outlet at a constant actual volumetric flow through
    // a vacuum pump; ends when the bottom face falls to `target`.
    void AddPumpEvacuation(const std::string& name, double max_time, double volume_flow, double target) {
      AddStep(name, max_time);
      Step& step = data.cycle.GetStep(name);
      AddClosedBC(BoundaryLocation::TOP, name);
      auto outlet = CreateNoValveOutletStream(CreateVolumeFlowBC(volume_flow));
      outlet->name_ = "Vacuum";
      outlet->pump_ = CreatePump(PumpType::VACUUM_PUMP);
      outlet->pump_->use_pump_ = true;
      auto outlet_bc = std::make_unique<FlowBoundaryCondition>();
      outlet_bc->direction_ = BoundaryDirection::OUTLET;
      outlet_bc->location_ = BoundaryLocation::BOTTOM;
      outlet_bc->streams_.push_back(std::move(outlet));
      step.bottom_boundary_condition_ = std::move(outlet_bc);
      step.end_condition_.enabled_ = true;
      step.end_condition_.location_ = BoundaryLocation::BOTTOM;
      step.end_condition_.direction_ = EndPressureDirection::FALLING;
      step.end_condition_.pressure_ = target;
    }

    // The logged pressure at a bed end at a step's last instant: the face
    // (mean of the ghost and the end cell) or the packed end cell.
    double EndPressure(const EquationLog& log, int cycle, int step, BoundaryLocation where,
                       EndPressurePoint point) const {
      const auto P = log.GetVariable(cycle, step, VariableType::PRESSURE);
      if (P.values.empty()) return std::numeric_limits<double>::quiet_NaN();
      const auto& row = P.values.back();
      const size_t n = row.size();
      if (point == EndPressurePoint::END_CELL) {
        const auto& packed = log.GetDomain().bed_cell_indices;
        const int i = where == BoundaryLocation::TOP ? packed.back() : packed.front();
        return row[static_cast<size_t>(i)];
      }
      return where == BoundaryLocation::TOP ? 0.5 * (row[n - 1] + row[n - 2]) : 0.5 * (row[0] + row[1]);
    }
  };

  // The verification case: the top face follows the set boundary pressure,
  // so the step ends at the closed-form time to the integrator's tolerance.
  TEST_F(StepEndPressureGapsTest, ExponentialBlowdownEndsAtTheClosedFormTime) {
    constexpr double kP0 = 3.0e5, kPEnd = 1.0e5, kTarget = 1.5e5, kRamp = 60.0;
    BuildInertBed(20, kP0);
    AddExponentialBlowdown("Blowdown", 200.0, kPEnd, kRamp);
    StepEndCondition& end = data.cycle.GetStep("Blowdown").end_condition_;
    end.enabled_ = true;
    end.location_ = BoundaryLocation::TOP;
    end.pressure_ = kTarget;  // AUTO: the step starts above it, so falling
    Configure(1);

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";

    const double lambda = std::log(100.0) / kRamp;
    const double t_star = std::log((kP0 - kPEnd) / (kTarget - kPEnd)) / lambda;
    const auto& r = solver.GetKPIHistory().StepPressures(0).at(0);
    EXPECT_TRUE(r.triggered);
    EXPECT_NEAR(r.duration, t_star, 1e-6 * t_star) << "the step did not end at the closed-form time";
    EXPECT_NEAR(EndPressure(solver.GetLog(), 0, 0, BoundaryLocation::TOP, EndPressurePoint::FACE), kTarget,
                1e-6 * kTarget);
    EXPECT_NEAR(solver.GetLog().sys_data.CycleTime(0), t_star, 1e-6 * t_star);
  }

  // Watching the end cell: the packed cell lags the face in a blowdown, so
  // the step ends later, with that cell at the target.
  TEST_F(StepEndPressureGapsTest, EndCellPointWatchesThePackedEndCell) {
    constexpr double kP0 = 3.0e5, kPEnd = 1.0e5, kTarget = 1.5e5, kRamp = 60.0;
    auto run = [&](EndPressurePoint point, double& duration, double& face, double& cell) {
      data = UserData{};
      BuildInertBed(20, kP0);
      AddExponentialBlowdown("Blowdown", 200.0, kPEnd, kRamp);
      StepEndCondition& end = data.cycle.GetStep("Blowdown").end_condition_;
      end.enabled_ = true;
      end.location_ = BoundaryLocation::TOP;
      end.point_ = point;
      end.pressure_ = kTarget;
      Configure(1);
      CoupledSolver solver{data};
      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
      const auto& r = solver.GetKPIHistory().StepPressures(0).at(0);
      EXPECT_TRUE(r.triggered);
      duration = r.duration;
      face = EndPressure(solver.GetLog(), 0, 0, BoundaryLocation::TOP, EndPressurePoint::FACE);
      cell = EndPressure(solver.GetLog(), 0, 0, BoundaryLocation::TOP, EndPressurePoint::END_CELL);
    };
    double t_face = 0, face_at_face = 0, cell_at_face = 0;
    double t_cell = 0, face_at_cell = 0, cell_at_cell = 0;
    run(EndPressurePoint::FACE, t_face, face_at_face, cell_at_face);
    run(EndPressurePoint::END_CELL, t_cell, face_at_cell, cell_at_cell);

    EXPECT_NEAR(face_at_face, kTarget, 1e-6 * kTarget);
    EXPECT_GT(cell_at_face, kTarget) << "the end cell lags the face in a blowdown";
    EXPECT_NEAR(cell_at_cell, kTarget, 1e-6 * kTarget) << "the step did not stop on its end cell";
    EXPECT_LT(face_at_cell, kTarget);
    EXPECT_GT(t_cell, t_face);
  }

  // An evacuation by a vacuum pump at a constant volumetric flow ends at its
  // target face pressure after the closed-form time; the production rate
  // divides by the measured cycle time, not the sum of the maximum times.
  TEST_F(StepEndPressureGapsTest, VacuumPumpEvacuationEndsAtTheTargetAndKpisUseTheCycleTime) {
    constexpr double kP0 = 1.0e5, kFeed = 0.005, kPressTime = 20.0, kQ = 1.0e-4, kTarget = 0.5e5;
    constexpr double kMaxTime = 500.0;
    BuildInertBed(20, kP0);
    AddPressurisation("Pressurise", kPressTime, kFeed);
    AddPumpEvacuation("Evacuate", kMaxTime, kQ, kTarget);
    Configure(2);
    ConfigureKPI(0, {0}, {BoundaryLocation::BOTTOM}, {1}, {BoundaryLocation::BOTTOM});

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";

    const double V = VoidVolume();
    const auto& log = solver.GetLog();
    for (int cycle = 0; cycle < 2; ++cycle) {
      const double p_start = cycle == 0 ? kP0 : kTarget;
      const double p_high = p_start + kFeed * kR * kTemperature * kPressTime / V;
      const double t_star = V / kQ * std::log(p_high / kTarget);
      const auto& records = solver.GetKPIHistory().StepPressures(cycle);
      ASSERT_EQ(records.size(), 2u);
      EXPECT_TRUE(records[1].triggered);
      EXPECT_NEAR(records[1].duration, t_star, 0.01 * t_star) << "cycle " << cycle;
      EXPECT_NEAR(EndPressure(log, cycle, 1, BoundaryLocation::BOTTOM, EndPressurePoint::FACE), kTarget,
                  1e-6 * kTarget)
          << "cycle " << cycle << ": the evacuation did not stop at its end pressure";
      // The optimiser's and the studies' output end_pressure_bottom agrees.
      EXPECT_NEAR(records[1].bottom, kTarget, 1e-6 * kTarget) << "cycle " << cycle;

      const double cycle_time = log.sys_data.CycleTime(cycle);
      EXPECT_NEAR(cycle_time, kPressTime + records[1].duration, 1e-9 * cycle_time);
      EXPECT_LT(cycle_time, kPressTime + kMaxTime);

      // Nitrogen pumped out over the cycle: the evacuation's pressure fall.
      const double moles_out = (p_high - kTarget) * V / (kR * kTemperature);
      const KPIRecord* kpi = nullptr;
      for (const auto& k : solver.GetKPIHistory().Cycle(cycle))
        if (k.component == "Nitrogen") kpi = &k;
      ASSERT_NE(kpi, nullptr);
      EXPECT_NEAR(kpi->production_rate, moles_out / cycle_time, 0.01 * moles_out / cycle_time)
          << "cycle " << cycle << ": the production rate must divide by the measured cycle time";
      EXPECT_TRUE(std::isfinite(kpi->energy_consumption)) << "the vacuum pump's work is counted";
    }
  }

  // A step that runs to its maximum time without its end pressure gives the
  // END_PRESSURE_NOT_REACHED run-health warning (the status stays complete);
  // one that reaches it gives none.
  TEST_F(StepEndPressureGapsTest, UnreachedEndPressureGivesARunHealthWarning) {
    constexpr double kP0 = 3.0e5, kPEnd = 1.0e5, kRamp = 60.0, kMaxTime = 100.0;
    BuildInertBed(10, kP0);
    AddExponentialBlowdown("Blowdown", kMaxTime, kPEnd, kRamp);
    StepEndCondition& end = data.cycle.GetStep("Blowdown").end_condition_;
    end.enabled_ = true;
    end.location_ = BoundaryLocation::TOP;
    end.pressure_ = 0.9e5;  // below the boundary's end pressure: never reached
    Configure(2);
    data.settings.css.method_ = CSSMethod::NONE;

    {
      CoupledSolver solver{data};
      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
      const RunHealthWarning* w = nullptr;
      for (const auto& x : solver.GetRunHealth().warnings)
        if (x.check == RunHealthCheck::EndPressureNotReached) w = &x;
      ASSERT_NE(w, nullptr) << "no END_PRESSURE_NOT_REACHED warning";
      EXPECT_EQ(w->code, "END_PRESSURE_NOT_REACHED");
      EXPECT_EQ(w->step, 0);
      EXPECT_EQ(w->step_name, "Blowdown");
      EXPECT_EQ(w->cycle, 1) << "the warning keeps the last cycle that missed";
      EXPECT_DOUBLE_EQ(w->threshold, 0.9e5);
      EXPECT_GT(w->value, 0.9e5) << "the watched pressure at the end is still above the target";
      EXPECT_NE(w->message.find("2 step ends"), std::string::npos) << w->message;
      EXPECT_FALSE(w->hint.empty());
      EXPECT_FALSE(w->suspects.empty());
    }

    data.cycle.GetStep("Blowdown").end_condition_.pressure_ = 1.5e5;  // reached after ~18 s
    data.cycle.number_of_cycles_ = 1;  // the next cycle would start below 1.5e5
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    for (const auto& x : solver.GetRunHealth().warnings)
      EXPECT_NE(x.check, RunHealthCheck::EndPressureNotReached) << x.message;
  }

  // A FRACTION cycle sets its step times as shares of a cycle time; a step
  // that ends on a pressure would make that time a result. The checks refuse it.
  TEST_F(StepEndPressureGapsTest, ChecksRefuseAnEndConditionInFractionMode) {
    BuildInertBed(10, 3.0e5);
    AddExponentialBlowdown("Blowdown", 100.0, 1.0e5, 60.0);
    Configure(1);
    data.cycle.step_time_mode_ = StepTimeMode::FRACTION;
    data.cycle.total_cycle_time_ = 100.0;
    data.cycle.GetStep("Blowdown").step_fraction_ = 1.0;
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;  // without an end condition: fine

    data.cycle.GetStep("Blowdown").end_condition_.enabled_ = true;
    data.cycle.GetStep("Blowdown").end_condition_.pressure_ = 1.5e5;
    error.clear();
    EXPECT_FALSE(data.PerformChecks(error));
    EXPECT_NE(error.find("FRACTION"), std::string::npos) << error;
    EXPECT_NE(error.find("Blowdown"), std::string::npos) << error;
  }

  // The measuring point is written only when it is not the face: a deck with
  // a face condition saves as before, one with the end cell round-trips.
  TEST_F(StepEndPressureGapsTest, DeckCarriesThePointOnlyWhenNotTheFace) {
    auto save = [](const Cycle& cycle) {
      std::ostringstream os;
      {
        cereal::JSONOutputArchive ar(os);
        ar(cereal::make_nvp("cycle", cycle));
      }
      return os.str();
    };
    auto load = [](const std::string& json) {
      Cycle c;
      std::istringstream is(json);
      cereal::JSONInputArchive ar(is);
      ar(cereal::make_nvp("cycle", c));
      return c;
    };

    Cycle face;
    face.AddStep("Evacuate");
    face.step_list_[0].end_condition_.enabled_ = true;
    face.step_list_[0].end_condition_.pressure_ = 1.0e4;
    const std::string face_json = save(face);
    ASSERT_NE(face_json.find("End_Condition"), std::string::npos);
    EXPECT_EQ(face_json.find("\"Point\""), std::string::npos);
    Cycle face_back = load(face_json);
    EXPECT_EQ(face_back.step_list_.at(0).end_condition_.point_, EndPressurePoint::FACE);
    EXPECT_EQ(save(face_back), face_json);

    Cycle cell;
    cell.AddStep("Evacuate");
    cell.step_list_[0].end_condition_.point_ = EndPressurePoint::END_CELL;  // set, though not enabled
    const std::string cell_json = save(cell);
    ASSERT_NE(cell_json.find("\"Point\""), std::string::npos);
    Cycle cell_back = load(cell_json);
    EXPECT_EQ(cell_back.step_list_.at(0).end_condition_.point_, EndPressurePoint::END_CELL);
    EXPECT_FALSE(cell_back.step_list_.at(0).end_condition_.enabled_);
    EXPECT_EQ(save(cell_back), cell_json);
  }

  // The registry lists the point for every step and sets it by name; the
  // deck view carries it with the step's values.
  TEST_F(StepEndPressureGapsTest, RegistryAndDeckViewCarryThePoint) {
    BuildInertBed(10, 3.0e5);
    AddExponentialBlowdown("Blowdown", 100.0, 1.0e5, 60.0);
    data.cycle.EnsureIds();
    const std::string sp = "step[" + std::to_string(data.cycle.GetStep("Blowdown").id_) + "].end_condition";
    ParameterRegistry reg(data);
    Parameter* point = reg.Find(sp + ".point");
    ASSERT_NE(point, nullptr);
    EXPECT_EQ(reg.Find("step[Blowdown].end_condition.point"), point);
    EXPECT_EQ(point->Info().choices, (std::vector<std::string>{"face", "end_cell"}));
    EXPECT_DOUBLE_EQ(point->GetValue(), 0.0);
    point->SetText("end_cell");
    EXPECT_EQ(data.cycle.GetStep("Blowdown").end_condition_.point_, EndPressurePoint::END_CELL);

    const std::string view = DeckView(data);
    EXPECT_NE(view.find("end_condition.point"), std::string::npos);
  }

  // A step that ends on a pressure cannot be connected: the deck edit
  // refuses the connection (the checks refuse a deck that has one).
  TEST_F(StepEndPressureGapsTest, DeckEditRefusesToConnectATriggerStep) {
    BuildInertBed(10, 1.0e5);
    AddPressurisation("Pressurise", 20.0, 0.005);
    AddPumpEvacuation("Evacuate", 100.0, 1e-4, 0.5e5);
    // Give the pressurisation's top an outlet to connect from.
    auto outlet = CreateNoValveOutletStream(CreateVelocityBC(0.0));
    outlet->name_ = "Out";
    auto bc = std::make_unique<FlowBoundaryCondition>();
    bc->direction_ = BoundaryDirection::OUTLET;
    bc->location_ = BoundaryLocation::TOP;
    bc->streams_.push_back(std::move(outlet));
    data.cycle.GetStep("Pressurise").top_boundary_condition_ = std::move(bc);
    data.cycle.EnsureIds();

    size_t out_id = 0, vacuum_id = 0;
    for (const auto& h : data.cycle.Endpoints()) {
      if (h.log_name == "Out") out_id = h.id;
      if (h.log_name == "Vacuum") vacuum_id = h.id;
    }
    ASSERT_NE(out_id, 0u);
    ASSERT_NE(vacuum_id, 0u);
    std::string err;
    EXPECT_FALSE(ConnectEndpoints(data, out_id, vacuum_id, err));
    EXPECT_NE(err.find("ends on a pressure"), std::string::npos) << err;

    data.cycle.GetStep("Evacuate").end_condition_.enabled_ = false;
    err.clear();
    EXPECT_TRUE(ConnectEndpoints(data, out_id, vacuum_id, err)) << err;
  }

} // namespace adsim
