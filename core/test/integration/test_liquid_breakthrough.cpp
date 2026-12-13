/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// A liquid breakthrough (fluid.phase = liquid): water with 1 % methanol fed
// at a constant superficial velocity into a bed of water, Ergun momentum,
// the outlet at a real pressure boundary, and the feed velocity doubled
// within the step (a ramp over the first half). A weakly compressible liquid
// is close to incompressible: once the bed is saturated, the velocity must be
// the feed velocity on every face and each face's pressure drop must be the
// Ergun value at that velocity, both to the solver's tolerance. An ideal gas
// would expand along the bed instead.
//
// The isotherm is Henry, which on a liquid reads c_i = x_i C in place of
// P y_i; the front must break through at the time its capacity gives.

#include <algorithm>
#include <cmath>
#include <string>

#include "../src/pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/objects/liquid_properties.h"

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"

namespace adsim {

  class LiquidBreakthroughTest : public UserDataTest {
  protected:
    static constexpr const char* kWater = "Water";
    static constexpr const char* kSolute = "Methanol";
    static constexpr double kT = 298.15;      // [K]
    static constexpr double kPout = 1.0e5;    // [Pa]
    static constexpr double kU1 = 1.0e-3;     // [m/s] feed velocity at the start
    static constexpr double kU2 = 2.0e-3;     // [m/s] after the ramp
    static constexpr double kRamp = 300.0;    // [s]
    static constexpr double kStep = 900.0;    // [s]
    static constexpr double kLength = 0.2;    // [m]
    static constexpr double kVoid = 0.4;
    static constexpr double kHenry = 1.0e-3;  // [m3/kg]: q = k c on a liquid
    static constexpr double kSolidDensity = 1000.0;  // [kg/m3]
    static constexpr double kFeedX = 0.01;

    void Build(bool iast_and_capacity = false) {
      AddComponents({ kWater, kSolute });
      data.fluid.phase_ = FluidPhase::LIQUID;
      // The EOS constants of water, set here (not the liquid-data fits).
      data.fluid.liquid_molar_volume_ = 1.8068e-5;
      data.fluid.liquid_expansivity_ = 2.57e-4;
      data.fluid.liquid_compressibility_ = 4.52e-10;

      auto [layer_id, ads_id] = AddLayer("Bed");
      auto& layer = GetLayer(layer_id);
      layer.momentum_model_ = MomentumModel::Ergun;
      layer.domain_.n_cells = 20;
      layer.domain_.length = kLength;
      layer.eb_ = kVoid;
      layer.particle_diameter_ = 1.0e-3;
      std::get<CylinderBed>(data.bed.shape_).diameter = 0.05;

      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = kSolidDensity;
      ads.heat_capacity_ = 800.0;
      ads.thermal_conductivity_ = 0.5;
      ads.ep_ = 0.0;
      AddIsotherm({ kWater }, ads_id, std::make_unique<InertIsotherm>(kWater));
      auto henry = std::make_unique<HenryIsotherm>(kSolute);
      henry->params_[kSolute].k = kHenry;
      henry->params_[kSolute].Q = 0.0;
      AddIsotherm({ kSolute }, ads_id, std::move(henry));
      AddLinearDrivingForceModel(ads_id, kWater, 1.0);
      if (iast_and_capacity) {
        // IAST on the concentration basis, and the macropore coefficient
        // with the secant capacity factor evaluated at the liquid c.
        ads.adsorption_source_.mixing_rule_ = MixingRule::IAST;
        ads.ep_ = 0.3;
        AddLinearDrivingForceModel_MacroporeCapacity(ads_id, kSolute, 3.0, 0.3);
      } else {
        AddLinearDrivingForceModel(ads_id, kSolute, 1.0);
      }
      SetHOA(ads_id, kWater, 0.0);
      SetHOA(ads_id, kSolute, 0.0);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);

      AddInitialConditions(kPout, kT, kT, { {kWater, 1.0}, {kSolute, 0.0} });

      AddStep("Feed", kStep);
      auto velocity = std::make_unique<VelocityBoundaryValue>();
      velocity->profile_ = CreateLinearBoundaryValue(kU1, kU2, kRamp);
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(std::move(velocity), { {kWater, 1.0 - kFeedX}, {kSolute, kFeedX} }, kT));
      AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kPout), BoundaryLocation::TOP, "Feed",
                          { {kWater, 1.0}, {kSolute, 0.0} });
      ConfigureCycle(1);
      data.settings.css.method_ = CSSMethod::NONE;
    }
  };

  TEST_F(LiquidBreakthroughTest, VelocityIsUniformAndThePressureDropIsErgun) {
    Build();
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;

    CoupledSolver solver{data};
    const int retval = solver.IntegrateCycle(data.cycle, false);
    const Equations& eq = solver.GetEquations();
    ASSERT_GE(retval, 0) << "the liquid breakthrough did not complete";

    const auto& log = solver.GetLog();
    const auto u_log = log.GetFaceVariable(0, 0, VariableType::VELOCITY);
    const auto P_log = log.GetVariable(0, 0, VariableType::PRESSURE);
    const auto T_log = log.GetVariable(0, 0, VariableType::TEMPERATURE);
    const auto x_log = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, kSolute);
    ASSERT_FALSE(u_log.values.empty());
    const auto& u = u_log.values.back();
    const auto& P = P_log.values.back();
    const auto& T = T_log.values.back();
    const auto& x = x_log.values.back();
    const size_t N = P.size();  // cells with the two ghosts
    ASSERT_EQ(u.size(), N - 1);

    // Saturated: the feed composition everywhere, the temperature unchanged.
    for (size_t i = 1; i + 1 < N; ++i) {
      EXPECT_NEAR(x[i], kFeedX, 1e-5) << "cell " << i;
      EXPECT_NEAR(T[i], kT, 1e-3) << "cell " << i;
    }

    // Uniform velocity: every face carries the feed velocity. The liquid's
    // compressibility allows a relative departure of bT dP ~ 1e-7.
    double worst_u = 0.0;
    for (size_t f = 0; f + 1 < N; ++f) worst_u = std::max(worst_u, std::abs(u[f] / kU2 - 1.0));
    std::cout << "[LiquidBreakthrough] max |u / u_feed - 1| = " << worst_u << std::endl;
    EXPECT_LT(worst_u, 1e-5);

    // Ergun on each interior face, from the run's own permeability and
    // inertial coefficient: P_i - P_{i+1} = dx (mu u / K + beta rho u^2).
    const auto& dv = eq.domain_vectors;
    const LiquidProperties* water = FindLiquidProperties(kWater);
    ASSERT_NE(water, nullptr);
    const double mu = LiquidViscosity(*water, kT);
    const auto eos = data.fluid.LiquidEquationOfState();
    const double M = (1.0 - kFeedX) * GetMolarMass(kWater) + kFeedX * GetMolarMass(kSolute);
    double worst_dp = 0.0, total = 0.0, total_ergun = 0.0;
    for (size_t f = 1; f + 2 < N; ++f) {
      const double dx = 0.5 * (dv.cell_width[f] + dv.cell_width[f + 1]);
      const double rho = eos.Concentration(0.5 * (P[f] + P[f + 1]), kT) * M;
      const double ergun = dx * (mu * kU2 / dv.permeability[f] + dv.inertial_coefficient[f] * rho * kU2 * kU2);
      const double drop = P[f] - P[f + 1];
      worst_dp = std::max(worst_dp, std::abs(drop / ergun - 1.0));
      total += drop;
      total_ergun += ergun;
    }
    std::cout << "[LiquidBreakthrough] bed pressure drop " << total << " Pa (Ergun " << total_ergun
              << " Pa), max face error " << worst_dp << std::endl;
    EXPECT_GT(total, 100.0);
    EXPECT_LT(worst_dp, 1e-5);

    // The front: x at the outlet crosses half the feed at the time the Henry
    // capacity gives, t = L / v_i (1 + (1 - eb) rho_s k / eb), with the
    // interstitial velocity v_i = u / eb of the ramp.
    const auto& times = x_log.times;
    double t_half = -1.0;
    for (size_t k = 1; k < times.size(); ++k)
      if (x_log.values[k][N - 2] >= 0.5 * kFeedX && x_log.values[k - 1][N - 2] < 0.5 * kFeedX) {
        t_half = times[k];
        break;
      }
    ASSERT_GT(t_half, 0.0) << "no breakthrough";
    const double retention = 1.0 + (1.0 - kVoid) * kSolidDensity * kHenry / kVoid;
    // The volume fed up to time t (the ramp, then constant).
    auto fed = [&](double t) {
      if (t <= kRamp) return kU1 * t + 0.5 * (kU2 - kU1) * t * t / kRamp;
      return 0.5 * (kU1 + kU2) * kRamp + kU2 * (t - kRamp);
    };
    const double need = kLength * kVoid * retention;  // [m3/m2] to the outlet
    double lo = 0.0, hi = kStep;
    for (int k = 0; k < 60; ++k) {
      const double mid = 0.5 * (lo + hi);
      (fed(mid) < need ? lo : hi) = mid;
    }
    std::cout << "[LiquidBreakthrough] half breakthrough at " << t_half << " s (equilibrium front "
              << 0.5 * (lo + hi) << " s)" << std::endl;
    // Dispersion and the LDF film spread the front, not its centre.
    EXPECT_NEAR(t_half, 0.5 * (lo + hi), 0.05 * 0.5 * (lo + hi));

    // The saturated loading is Henry's in the liquid concentration,
    // q = k x C (the boundary-flow KPIs of a liquid are not part of this
    // version, so the mole balance is checked through the loading).
    const auto q_log = log.GetComponentVariable(0, 0, ComponentVariableType::ADSORBED_CONCENTRATION, kSolute);
    const auto& q = q_log.values.back();
    for (size_t i = 1; i + 1 < N; ++i) {
      const double c = eos.ConcentrationOf(P[i], T[i], x[i]);
      EXPECT_NEAR(q[i], kHenry * c, 1e-4 * kHenry * c) << "cell " << i;
    }
    EXPECT_TRUE(IsMolesConserved(log));
  }

  // The same breakthrough with IAST (Henry and an inert solvent) and the
  // secant capacity factor: on a liquid both read c = x C. IAST with one
  // adsorbing component is its pure Henry isotherm, so the equilibrium
  // loading is k x C in every cell.
  TEST_F(LiquidBreakthroughTest, IastAndCapacityFactorReadTheLiquidConcentration) {
    Build(true);
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "the liquid breakthrough did not complete";
    const auto& log = solver.GetLog();
    const auto P_log = log.GetVariable(0, 0, VariableType::PRESSURE);
    const auto T_log = log.GetVariable(0, 0, VariableType::TEMPERATURE);
    const auto x_log = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, kSolute);
    // The equilibrium loading IAST gives (the slower macropore kinetics has
    // not quite reached it at the outlet end).
    const auto q_log = log.GetComponentVariable(0, 0, ComponentVariableType::EQUILIBRIUM_ADSORBED_CONCENTRATION, kSolute);
    const auto eos = data.fluid.LiquidEquationOfState();
    const auto& P = P_log.values.back();
    const auto& T = T_log.values.back();
    const auto& x = x_log.values.back();
    const auto& q = q_log.values.back();
    for (size_t i = 1; i + 1 < P.size(); ++i) {
      EXPECT_NEAR(x[i], kFeedX, 1e-4) << "cell " << i;
      const double c = eos.ConcentrationOf(P[i], T[i], x[i]);
      EXPECT_NEAR(q[i], kHenry * c, 1e-6 * kHenry * c) << "cell " << i;
    }
    EXPECT_TRUE(IsMolesConserved(log));
  }

} // namespace adsim
