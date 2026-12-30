// test_inflow_pressure_cap.cpp
//
// The opt-in limits on the gas a connection or a buffer tank delivers into a
// set-flow stream's bed:
//   - max_pressure (Connection::max_pressure_, BufferTankSource::max_pressure_):
//     the inflow is scaled by InflowPressureCapWeight of the bed-end face
//     pressure, so the face is held at the cap and the inflow drops to what
//     the bed takes there;
//   - non_negative (Connection::non_negative_): forward only, a donor's
//     back-flow is not replayed.
// Both are off by default, and the default replay is unchanged.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <vector>

#include "../src/pch.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/equation.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpi_quadrature.h"

#include <cereal/archives/json.hpp>
#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "../fixtures/run_logs.h"

namespace adsim {

  namespace {

    // The State the UniformBed equations use: it holds the donor's log.
    State& ReplayRun() {
      static State run;
      return run;
    }

    Equations UniformBed(double pressure, double temperature = 300.0, size_t n_cells = 4) {
      Equations state;
      state.BindState(&ReplayRun());
      state.pressure.var.assign(n_cells, pressure);
      state.fluid_temperature.var.assign(n_cells, temperature);
      return state;
    }

  }  // namespace

  // ---- the closure ----------------------------------------------------------

  TEST(InflowPressureCap, WeightIsAC1StepBelowTheCap) {
    const double p_max = 1.02e5;
    const double band = InflowPressureCapBand(p_max);
    EXPECT_DOUBLE_EQ(band, 1e-3 * p_max);
    EXPECT_DOUBLE_EQ(InflowPressureCapBand(1000.0), kInflowPressureCapMinBand);
    // No cap: weight 1 whatever the pressure.
    EXPECT_EQ(InflowPressureCapWeight(5e5, 0.0), 1.0);
    // Full flow below the band, none at or above the cap.
    EXPECT_EQ(InflowPressureCapWeight(p_max - band, p_max), 1.0);
    EXPECT_EQ(InflowPressureCapWeight(p_max - 2 * band, p_max), 1.0);
    EXPECT_EQ(InflowPressureCapWeight(p_max, p_max), 0.0);
    EXPECT_EQ(InflowPressureCapWeight(p_max + 1.0, p_max), 0.0);
    EXPECT_DOUBLE_EQ(InflowPressureCapWeight(p_max - 0.5 * band, p_max), 0.5);
    // Monotone, and the slope is continuous at both ends of the band (C1).
    double last = 1.0;
    for (int k = 0; k <= 100; ++k) {
      const double w = InflowPressureCapWeight(p_max - band + band * k / 100.0, p_max);
      EXPECT_LE(w, last + 1e-15);
      last = w;
    }
    const double h = 1e-6 * band;
    const double slope_top = (InflowPressureCapWeight(p_max - band + h, p_max) - 1.0) / h;
    const double slope_bottom = InflowPressureCapWeight(p_max - h, p_max) / h;
    EXPECT_NEAR(slope_top, 0.0, 1e-4);
    EXPECT_NEAR(slope_bottom, 0.0, 1e-4);
  }

  // The replay with the options: the cap scales the inflow by the weight of
  // this bed's face pressure, and leaves a drawn-out back-flow alone;
  // non_negative clips the back-flow to zero.
  TEST(InflowPressureCap, ReplayOptionsScaleAndClip) {
    BoundaryStream donor;
    donor.endpoint_id_ = 1;
    StreamData& donor_log = ReplayRun().Endpoint(donor.endpoint_id_).history;
    donor_log.Clear();
    donor_log.location_ = BoundaryLocation::TOP;
    // +2 mol/s leaves the donor's bed until t = 2, then -0.5 flows back into it.
    for (auto [t, F] : {std::pair{0.0, 2.0}, {2.0, 2.0}, {4.0, -0.5}, {10.0, -0.5}})
      donor_log.Log(F, 300.0 * F, 300.0, 1e5, 0.0, t, {}, {});

    const double p_max = 2e5;
    const double band = InflowPressureCapBand(p_max);
    BoundaryStream receiver;
    receiver.SetDirection(BoundaryDirection::INLET);
    receiver.connection_.MakeConnection(1, donor);

    // Default: replayed as it is, both ways.
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(p_max), 1.0, BoundaryLocation::BOTTOM), 2.0);
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(p_max), 6.0, BoundaryLocation::BOTTOM), -0.5);

    receiver.connection_.max_pressure_ = p_max;
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(p_max - 2 * band), 1.0, BoundaryLocation::BOTTOM), 2.0);
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(p_max - 0.5 * band), 1.0, BoundaryLocation::BOTTOM), 1.0);
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(p_max - 0.5 * band), 1.0, BoundaryLocation::TOP), -1.0);
    EXPECT_EQ(receiver.GetMolarFlow(UniformBed(p_max + 10.0), 1.0, BoundaryLocation::BOTTOM), 0.0);
    // A back-flow (gas drawn out of this bed) is not capped.
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(p_max + 10.0), 6.0, BoundaryLocation::BOTTOM), -0.5);

    receiver.connection_.max_pressure_ = 0.0;
    receiver.connection_.non_negative_ = true;
    EXPECT_DOUBLE_EQ(receiver.GetMolarFlow(UniformBed(1e5), 1.0, BoundaryLocation::BOTTOM), 2.0);
    EXPECT_EQ(receiver.GetMolarFlow(UniformBed(1e5), 6.0, BoundaryLocation::BOTTOM), 0.0);
    EXPECT_EQ(receiver.GetMolarFlow(UniformBed(1e5), 6.0, BoundaryLocation::TOP), 0.0);

    // On an outlet stream "forward" is out of the bed: the replay of gas
    // into the bed is clipped instead.
    BoundaryStream outlet;
    outlet.endpoint_id_ = 2;  // after the donor's: the donor sets the flow of this pair
    outlet.SetDirection(BoundaryDirection::OUTLET);
    outlet.connection_.MakeConnection(2, donor);
    outlet.connection_.non_negative_ = true;
    EXPECT_EQ(outlet.GetMolarFlow(UniformBed(1e5), 1.0, BoundaryLocation::BOTTOM), 0.0);
    EXPECT_DOUBLE_EQ(outlet.GetMolarFlow(UniformBed(1e5), 6.0, BoundaryLocation::BOTTOM), -0.5);
  }

  // ---- solver runs ------------------------------------------------------------

  class InflowPressureCapRun : public UserDataTest {
  protected:
    static constexpr double kAtm = 101325.0;
    const std::unordered_map<std::string, double> feed{ {"CarbonDioxide", 0.15}, {"Nitrogen", 0.85} };

    void SetUp() override {
      UserDataTest::SetUp();
      AddComponents({ "CarbonDioxide", "Nitrogen" });
      AddInitialConditions(kAtm, 293, 293, { {"CarbonDioxide", 0.0}, {"Nitrogen", 1.0} });
      auto [layer_id, ads_id] = AddLayer("Adsorbent");
      GetLayer(layer_id).domain_.n_cells = 10;
      AddIsotherm({ "Nitrogen" }, ads_id, std::make_unique<HenryIsotherm>("Nitrogen"));
      AddIsotherm({ "CarbonDioxide" }, ads_id, std::make_unique<LangmuirIsotherm>("CarbonDioxide"));
      AddLinearDrivingForceModel(ads_id, "CarbonDioxide", 0.5);
      AddLinearDrivingForceModel(ads_id, "Nitrogen", 0.5);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
    }

    FlowBoundaryCondition& Flow(const std::string& step, BoundaryLocation loc) {
      auto& s = data.cycle.GetStep(step);
      auto& bc = loc == BoundaryLocation::TOP ? s.top_boundary_condition_ : s.bottom_boundary_condition_;
      auto* flow = dynamic_cast<FlowBoundaryCondition*>(bc.get());
      EXPECT_NE(flow, nullptr);
      return *flow;
    }
    IBoundaryStream& Lpp() { return *Flow("Feed", BoundaryLocation::TOP).streams_.at(0); }
    IBoundaryStream& LppIn() { return *Flow("Pressurisation", BoundaryLocation::TOP).streams_.at(0); }

    // Feed (the donor): fed at the bottom from 1 atm, a light product "LPP"
    // through a valve at the top (it reads the receiver's logged pressure;
    // 0.5 atm downstream before the receiver has run). Blowdown: the bottom to 0.3 atm. Then
    // Pressurisation: the bottom closed, the top a set-flow inlet "LPP in"
    // that replays the LPP (connected) or draws it from a buffer tank.
    void LppCycle(int cycles, bool tank) {
      AddStep("Feed", 20.0);
      AddPressureInletBC(CreateConstantBoundaryValue(kAtm), feed, 293, BoundaryLocation::BOTTOM, "Feed");
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateValveOutletStream(CreateConstantBoundaryValue(0.5 * kAtm), 0.5));
        streams.back()->name_ = "LPP";
        AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::OUTLET, "Feed");
      }
      AddStep("Blowdown", 10.0);
      AddPressureOutletBC(CreateConstantBoundaryValue(0.3 * kAtm), BoundaryLocation::BOTTOM, "Blowdown");
      AddClosedBC(BoundaryLocation::TOP, "Blowdown");
      AddStep("Pressurisation", 20.0);
      AddClosedBC(BoundaryLocation::BOTTOM, "Pressurisation");
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateNoValveInletStream(CreateVelocityBC(0.0), feed, 293));
        streams.back()->name_ = "LPP in";
        AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::INLET, "Pressurisation");
      }
      ConfigureCycle(cycles);
      data.settings.css.method_ = CSSMethod::NONE;
      data.settings.warnings_.vacuum = false;
      data.cycle.EnsureIds();
      if (tank) build::SetBufferTank(data, LppIn().endpoint_id_, Lpp().endpoint_id_);
      else build::Connect(data, Lpp().endpoint_id_, LppIn().endpoint_id_);
    }

    // Pressure equalisation through a valve (as in test_connection_pressure):
    // the donor's valve outlet "PE out" is connected to the receiver's
    // set-flow inlet "PE in". A vent keeps the donor falling after the beds
    // have equalised, so its valve then draws gas back.
    void EqualisationCycle(int cycles) {
      AddStep("Feed", 20.0);
      AddPressureInletBC(CreateConstantBoundaryValue(3.0 * kAtm), feed, 293, BoundaryLocation::BOTTOM, "Feed");
      AddClosedBC(BoundaryLocation::TOP, "Feed");
      AddStep("Equalise down", 20.0);
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateValveOutletStream(CreateConstantBoundaryValue(kAtm), 0.05));
        streams.back()->name_ = "Vent";
        AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::OUTLET, "Equalise down");
      }
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateValveOutletStream(CreateConstantBoundaryValue(2.0 * kAtm), 10.0));
        streams.back()->name_ = "PE out";
        AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::OUTLET, "Equalise down");
      }
      AddStep("Blowdown", 10.0);
      AddPressureOutletBC(CreateConstantBoundaryValue(kAtm), BoundaryLocation::BOTTOM, "Blowdown");
      AddClosedBC(BoundaryLocation::TOP, "Blowdown");
      AddStep("Equalise up", 20.0);
      AddClosedBC(BoundaryLocation::BOTTOM, "Equalise up");
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateNoValveInletStream(CreateVelocityBC(0.0), feed, 293));
        streams.back()->name_ = "PE in";
        AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::INLET, "Equalise up");
      }
      ConfigureCycle(cycles);
      data.settings.css.method_ = CSSMethod::NONE;
      data.settings.warnings_.vacuum = false;
      data.cycle.EnsureIds();
      build::Connect(data, Flow("Equalise down", BoundaryLocation::TOP).streams_.at(0)->endpoint_id_,
                     Flow("Equalise up", BoundaryLocation::TOP).streams_.at(0)->endpoint_id_);
    }

    // The State of the last Run (the endpoint logs are run data).
    const State* run_ = nullptr;
    void Run(CoupledSolver& solver) {
      run_ = &solver.GetRunState();
      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    }

    // The integral of the positive part of sign * (the donor's outflow) over
    // its logged step, on a fine grid: what a replay of it delivers.
    static double ReplayIntegral(const StreamData& d, double sign) {
      const double t_end = d.time_series_.back();
      const int n = 20000;
      double sum = 0.0;
      for (int k = 0; k < n; ++k) {
        const double t0 = t_end * k / n, t1 = t_end * (k + 1) / n;
        sum += 0.5 * (std::max(sign * d.GetOutflow(t0), 0.0) + std::max(sign * d.GetOutflow(t1), 0.0)) * (t1 - t0);
      }
      return sum;
    }
  };

  // A replay into a closed bed with max_pressure. Without the cap the bed
  // fills above it; with the cap the bed-end pressure settles inside the
  // band below the cap, the moles the stream delivered are the bed's
  // inventory change, and the rest of the donor's gas is not delivered.
  static constexpr double kCapTestCap = 0.65 * 101325.0;
  static constexpr int kCapTestCycles = 3;

  // Without the cap the replay fills the bed above it (else the next test
  // would prove nothing).
  TEST_F(InflowPressureCapRun, UncappedReplayFillsAboveTheCap) {
    LppCycle(kCapTestCycles, /*tank=*/false);
    CoupledSolver solver{data};
    Run(solver);
    const StepBalance* b = solver.GetBoundaryLog().GetStepBalance(kCapTestCycles - 1, 2);
    ASSERT_NE(b, nullptr);
    std::printf("[InflowPressureCap] uncapped: end pressure %.1f Pa; delivered %.8g mol, inventory change %.8g mol\n",
                RunLog(*run_, LppIn().endpoint_id_).pressure_boundary_.back(), RunLog(*run_, LppIn().endpoint_id_).integrals_.NetMolesIn(),
                b->TotalInventoryChange());
    EXPECT_GT(RunLog(*run_, LppIn().endpoint_id_).pressure_boundary_.back(), kCapTestCap + 10 * InflowPressureCapBand(kCapTestCap));
  }

  TEST_F(InflowPressureCapRun, CappedReplayHoldsTheBedAtTheCap) {
    const double p_max = kCapTestCap;
    const int cycles = kCapTestCycles;
    const double band = InflowPressureCapBand(p_max);
    LppCycle(cycles, /*tank=*/false);
    LppIn().connection_.max_pressure_ = p_max;
    CoupledSolver solver{data};
    Run(solver);

    const StreamData& in = RunLog(*run_, LppIn().endpoint_id_);
    const StreamData& donor = RunLog(*run_, Lpp().endpoint_id_);
    const double p_end = in.pressure_boundary_.back();
    std::printf("[InflowPressureCap] end pressure %.3f Pa, cap %.3f Pa, band %.3f Pa\n", p_end, p_max, band);
    EXPECT_LE(p_end, p_max + 1e-3 * band);
    EXPECT_GE(p_end, p_max - band);

    ASSERT_TRUE(in.integrals_.valid);
    const StepBalance* b = solver.GetBoundaryLog().GetStepBalance(cycles - 1, 2);
    ASSERT_NE(b, nullptr);
    ASSERT_TRUE(b->valid);
    const double delivered = in.integrals_.NetMolesIn();
    EXPECT_GT(delivered, 0.0);
    // To the integration tolerance: measured 5e-6 relative (the uncapped run
    // closes to 2e-7; the steep closure at the cap costs IDA some accuracy).
    EXPECT_NEAR(delivered, b->TotalInventoryChange(), 1e-4 * delivered)
        << "delivered " << delivered << " mol, inventory change " << b->TotalInventoryChange() << " mol";

    // The donor gave more than the capped bed took; the excess stays in the
    // donor's log.
    const double given = ReplayIntegral(donor, 1.0);
    std::printf("[InflowPressureCap] donor gave %.6g mol, receiver took %.6g mol (%.1f %%)\n", given, delivered,
                100.0 * delivered / given);
    EXPECT_LT(delivered, 0.99 * given);
  }

  // The same cap on a buffer-tank inlet: the tank's flow is held back at the
  // cap, and the gas not delivered stays in the tank.
  TEST_F(InflowPressureCapRun, CappedBufferTankHoldsTheBedAtTheCap) {
    const double p_max = kCapTestCap;
    const int cycles = 3;
    const double band = InflowPressureCapBand(p_max);
    LppCycle(cycles, /*tank=*/true);
    LppIn().buffer_tank_.max_pressure_ = p_max;
    CoupledSolver solver{data};
    Run(solver);

    const StreamData& in = RunLog(*run_, LppIn().endpoint_id_);
    const double p_end = in.pressure_boundary_.back();
    EXPECT_LE(p_end, p_max + 1e-3 * band);
    EXPECT_GE(p_end, p_max - band);
    ASSERT_TRUE(LppIn().buffer_tank_.IsReady(*run_));
    const double tank = LppIn().buffer_tank_.GetMolarFlow(*run_, 20.0) * 20.0;
    const double delivered = in.integrals_.NetMolesIn();
    const StepBalance* b = solver.GetBoundaryLog().GetStepBalance(cycles - 1, 2);
    ASSERT_NE(b, nullptr);
    // To the integration tolerance: measured 5e-6 relative (the uncapped run
    // closes to 2e-7; the steep closure at the cap costs IDA some accuracy).
    EXPECT_NEAR(delivered, b->TotalInventoryChange(), 1e-4 * delivered);
    EXPECT_LT(delivered, 0.99 * tank) << "tank " << tank << " mol, delivered " << delivered << " mol";
  }

  // non_negative clips the donor's back-flow. The receiver takes in what
  // the donor gave (the positive part of its outflow) and never gives gas
  // back; the moles the donor drew back through the connection are then gas
  // from outside the pair: given net + drawn back = taken.
  TEST_F(InflowPressureCapRun, ForwardOnlyReplayClipsTheDonorBackflow) {
    const int cycles = 4;
    EqualisationCycle(cycles);
    IBoundaryStream& pe_in = *Flow("Equalise up", BoundaryLocation::TOP).streams_.at(0);
    pe_in.connection_.non_negative_ = true;
    CoupledSolver solver{data};
    Run(solver);

    const StreamData& donor = RunLog(*run_, Flow("Equalise down", BoundaryLocation::TOP).streams_.at(0)->endpoint_id_);
    const StreamData& receiver = RunLog(*run_, pe_in.endpoint_id_);
    const double given = ReplayIntegral(donor, 1.0);
    const double drawn_back = ReplayIntegral(donor, -1.0);
    ASSERT_GT(given, 0.0);
    ASSERT_GT(drawn_back, 1e-4 * given) << "the donor's valve drew no gas back";
    ASSERT_TRUE(receiver.integrals_.valid);
    EXPECT_LT(receiver.integrals_.moles_out, 1e-9 * given) << "the receiver gave gas back";
    EXPECT_NEAR(receiver.integrals_.moles_in, given, 1e-4 * given);
    // The pair's balance: the receiver took the donor's net outflow plus
    // what the donor drew back.
    const double net_given = given - drawn_back;
    EXPECT_NEAR(receiver.integrals_.NetMolesIn() - net_given, drawn_back, 1e-4 * given);
    std::printf("[ForwardOnly] donor gave %.6g mol and drew back %.6g mol; receiver took %.6g mol\n", given,
                drawn_back, receiver.integrals_.NetMolesIn());
  }

  // ---- deck format, checks and registry --------------------------------------

  namespace {
    template <class T>
    std::string ToJson(T& value) {
      std::ostringstream os;
      {
        cereal::JSONOutputArchive ar(os);
        ar(cereal::make_nvp("value", value));
      }
      return os.str();
    }
    template <class T>
    void FromJson(const std::string& text, T& value) {
      std::istringstream is(text);
      cereal::JSONInputArchive ar(is);
      ar(cereal::make_nvp("value", value));
    }
  }  // namespace

  // The options are written only when set, so a deck without them saves as
  // before; set, they survive a save and load.
  TEST(InflowPressureCap, OptionsAreSavedOnlyWhenSet) {
    Connection c;
    const std::string plain = ToJson(c);
    EXPECT_EQ(plain.find("Max_Pressure"), std::string::npos);
    EXPECT_EQ(plain.find("Non_Negative"), std::string::npos);
    Connection back;
    back.non_negative_ = true;
    FromJson(plain, back);  // an old deck reads as "no options" (the default object here)
    EXPECT_TRUE(back.non_negative_) << "absent fields leave the object as it was";

    c.max_pressure_.SetExpr("1.02 [bar]");
    c.non_negative_ = true;
    const std::string set = ToJson(c);
    EXPECT_NE(set.find("Max_Pressure"), std::string::npos);
    Connection loaded;
    FromJson(set, loaded);
    EXPECT_EQ(loaded.max_pressure_.GetExpr(), "1.02 [bar]");
    EXPECT_TRUE(loaded.non_negative_);

    BufferTankSource t;
    EXPECT_EQ(ToJson(t).find("Max_Pressure"), std::string::npos);
    t.max_pressure_ = 1.5e5;
    BufferTankSource t2;
    FromJson(ToJson(t), t2);
    EXPECT_DOUBLE_EQ(t2.max_pressure_.Get(), 1.5e5);

    // Disconnecting or removing the tank drops the options with it.
    c.Disconnect();
    EXPECT_FALSE(c.HasReplayOptions());
    t.Deactivate();
    EXPECT_FALSE(t.HasMaxPressure());
  }

  // The options act on set-flow streams only; the checks refuse them on a
  // valve or pump stream.
  TEST(InflowPressureCap, ValveAndPumpStreamsRefuseTheOptions) {
    Fluid fluid;
    std::string err;
    ValveBoundaryStream valve;
    valve.name_ = "PE out";
    valve.connection_.non_negative_ = true;
    EXPECT_FALSE(valve.PerformSpecificChecks(err, fluid));
    EXPECT_NE(err.find("set-flow"), std::string::npos) << err;
    err.clear();
    PumpBoundaryStream pump;
    pump.buffer_tank_.max_pressure_ = 1e5;
    EXPECT_FALSE(pump.PerformSpecificChecks(err, fluid));
    EXPECT_NE(err.find("set-flow"), std::string::npos) << err;
  }

  // The registry lists the options of a connected set-flow stream and of a
  // set-flow tank inlet.
  TEST_F(InflowPressureCapRun, RegistryListsTheOptions) {
    LppCycle(1, /*tank=*/false);
    const std::string ep = "endpoint[" + std::to_string(LppIn().endpoint_id_) + "]";
    {
      ParameterRegistry reg(data);
      Parameter* cap = reg.Find(ep + ".connection.max_pressure");
      Parameter* fwd = reg.Find(ep + ".connection.non_negative");
      ASSERT_NE(cap, nullptr);
      ASSERT_NE(fwd, nullptr);
      cap->SetText("1.02 [bar]");
      fwd->SetText("1");
    }
    data.EvaluateAllExpressions();
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    EXPECT_NEAR(LppIn().connection_.max_pressure_.Get(), 1.02e5, 1e-6);
    EXPECT_TRUE(LppIn().connection_.non_negative_);
  }

  // Switching a tank inlet to a valve stream drops the tank's cap (a valve
  // sets its own flow), so the deck still passes its checks.
  TEST_F(InflowPressureCapRun, StreamKindSwitchDropsTheTankCap) {
    LppCycle(1, /*tank=*/true);
    LppIn().buffer_tank_.max_pressure_ = 0.5 * kAtm;
    std::string err;
    ASSERT_TRUE(SetStreamKind(data, data.cycle.GetStep("Pressurisation").id_, BoundaryLocation::TOP, 0,
                              BoundaryStreamType::VALVE, err)) << err;
    EXPECT_TRUE(LppIn().buffer_tank_.IsActive());
    EXPECT_FALSE(LppIn().buffer_tank_.HasMaxPressure());
  }

}  // namespace adsim
