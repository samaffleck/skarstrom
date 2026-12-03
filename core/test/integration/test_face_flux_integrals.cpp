/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The face-flux integrals of the equation log (Log::face_flux): the moles
// through the two bed faces, integrated as the log is written, which the
// mass-balance CSS tests read (GetTotalMolesIn, GetTotalComponentMolesIn).
//
//  * On a bundled deck they equal the trapezoid over the logged rows that the
//    engine used before (TrapezoidTotalMolesIn, TrapezoidTotalComponentMolesIn),
//    for every step, face and component: to the last bit with GCC and MSVC,
//    to round-off where the compiler fuses multiply-adds (Apple clang).
//  * Thinning the stored rows to the memory budget does not change them: on a
//    synthetic history with a known flux they keep the trapezoid over every
//    logged point, while the rows are halved many times.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/math/constants.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/log.h"

namespace adsim {

  namespace {
    const std::filesystem::path kDecks = std::filesystem::current_path() / ".." / "examples" / "decks";
  }

  TEST(FaceFluxIntegrals, EqualTheTrapezoidOverTheLoggedRows) {
    Simulation sim = Simulation::FromFile((kDecks / "Illustrative_TSA_13X.json").string());
    sim.Data().cycle.number_of_cycles_ = 2;
    sim.Data().settings.css.method_ = CSSMethod::NONE;
    const RunResult run = sim.Run();
    ASSERT_TRUE(run.Ok()) << run.message;

    const EquationLog& log = sim.Log();
    const auto& components = log.sys_data.components_;
    ASSERT_FALSE(components.empty());
    // The two sum the same terms in the same order; GCC (Linux) and MSVC
    // give equal bits. Apple clang on arm64 contracts some of the products
    // into fused multiply-adds differently in the two, so they can differ by
    // an ulp. The bound is round-off on the cycle's throughput.
    double throughput = 0.0;
    for (const auto& [cycle, steps] : log.GetSimulationLog())
      for (const auto& [step, step_log] : steps)
        for (BoundaryLocation end : {BoundaryLocation::BOTTOM, BoundaryLocation::TOP})
          throughput = std::max(throughput, std::abs(GetTotalMolesIn(log, cycle, step, end)));
    ASSERT_GT(throughput, 0.0) << "GUARD: no face carried any flow";
    const double tol = 1e-13 * throughput;
    int checked = 0;
    for (const auto& [cycle, steps] : log.GetSimulationLog()) {
      for (const auto& [step, step_log] : steps) {
        ASSERT_EQ(step_log.step_data.thinnings, 0);  // GUARD: every row kept
        for (BoundaryLocation end : {BoundaryLocation::BOTTOM, BoundaryLocation::TOP}) {
          const double running = GetTotalMolesIn(log, cycle, step, end);
          EXPECT_NEAR(running, TrapezoidTotalMolesIn(log, cycle, step, end), tol)
              << "cycle " << cycle << " step " << step;
          double sum = 0.0;
          for (const auto& c : components) {
            const double n = GetTotalComponentMolesIn(log, cycle, step, end, c);
            EXPECT_NEAR(n, TrapezoidTotalComponentMolesIn(log, cycle, step, end, c), tol)
                << "cycle " << cycle << " step " << step << " " << c;
            sum += n;
          }
          // The component fluxes upwind y and the total does not, so they
          // agree only where y is smooth across the face; they must at least
          // be of the same size.
          EXPECT_NEAR(sum, running, 1e-2 * std::abs(running) + 1e-12);
          if (running != 0.0) ++checked;
        }
      }
    }
    EXPECT_GT(checked, 0) << "GUARD: no face carried any flow";
  }

  // A synthetic history: P, T and y held, the velocity linear in time, so the
  // flux through each face is linear and its trapezoid exact.
  class FaceFluxThinning : public UserDataTest {
  protected:
    void SetUp() override {
      AddComponents({"CarbonDioxide", "Nitrogen"});
      auto [layer_id, ads_id] = AddLayer("Layer1");
      GetLayer(layer_id).domain_.n_cells = 10;
      auto henry = std::make_unique<HenryIsotherm>();
      for (const auto& c : {"CarbonDioxide", "Nitrogen"}) {
        henry->params_[c].k = 0.0;
        henry->params_[c].Q = 0.0;
      }
      AddIsotherm({"CarbonDioxide", "Nitrogen"}, ads_id, std::move(henry));
      for (const auto& c : {"CarbonDioxide", "Nitrogen"}) {
        AddLinearDrivingForceModel(ads_id, c, 1.0);
        SetHOA(ads_id, c, 0.0);
      }
      AddConstantInternalHeatTransferCoefficientModel(10.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(10.0, layer_id);
      std::get<CylinderBed>(data.bed.shape_).diameter = 0.05;
      AddInitialConditions(1.0e5, 298.15, 298.15, {{"CarbonDioxide", 0.25}, {"Nitrogen", 0.75}});
      AddStep("Feed", 100.0);
      data.Initialise();
      log_.Initialise(data);
    }

    // Logs n points at t = i dt with u(t) = u0 + a t on every face.
    void LogRows(int n, double dt, double u0, double a) {
      for (int i = 0; i < n; ++i) {
        const double t = i * dt;
        for (double& u : data.state.velocity.var) u = u0 + a * t;
        log_.LogState(data.state, t, 0, 0);
      }
    }

    EquationLog log_;
  };

  TEST_F(FaceFluxThinning, ThinningTheRowsLeavesTheIntegralsExact) {
    const double P = 1.0e5, T = 298.15, u0 = 0.05, a = 1e-3;
    for (double& p : data.state.pressure.var) p = P;
    for (double& t : data.state.fluid_temperature.var) t = T;
    for (auto& [c, eq] : data.state.mole_fraction)
      for (double& y : eq.var) y = (c == "CarbonDioxide") ? 0.25 : 0.75;

    log_.LogState(data.state, 0.0, 0, 0);
    const std::size_t row_bytes = log_.GetLog(0, 0).step_data.row_bytes;
    ASSERT_GT(row_bytes, 0u);
    log_.max_bytes_per_step_ = 200 * row_bytes;

    const int n = 20000;
    const double dt = 1e-2;
    LogRows(n, dt, u0, a);  // restarts at t = 0 inside the same step: dt = 0 adds nothing
    const Log& l = log_.GetLog(0, 0);
    ASSERT_GT(l.step_data.thinnings, 0) << "GUARD: the rows were not thinned";
    ASSERT_LE(l.step_data.times.size(), 200u);

    const double t_end = (n - 1) * dt;
    const double C = P / (constants::kIdealGasConstant * T);
    const double flux_integral = C * (u0 * t_end + 0.5 * a * t_end * t_end);  // [mol/m2]
    const auto& A = log_.GetDomain().area;
    const double bottom = GetTotalMolesIn(log_, 0, 0, BoundaryLocation::BOTTOM);
    const double top = GetTotalMolesIn(log_, 0, 0, BoundaryLocation::TOP);
    EXPECT_NEAR(bottom, flux_integral * A.front(), 1e-12 * flux_integral * A.front());
    EXPECT_NEAR(top, -flux_integral * A.back(), 1e-12 * flux_integral * A.back());  // leaving at the top
    EXPECT_NEAR(GetTotalComponentMolesIn(log_, 0, 0, BoundaryLocation::BOTTOM, "CarbonDioxide"),
                0.25 * bottom, 1e-12 * std::abs(bottom));
    EXPECT_NEAR(GetTotalComponentMolesIn(log_, 0, 0, BoundaryLocation::TOP, "Nitrogen"),
                0.75 * top, 1e-12 * std::abs(top));
    EXPECT_EQ(GetTotalComponentMolesIn(log_, 0, 0, BoundaryLocation::TOP, "Argon"), 0.0);
  }

}  // namespace adsim
