/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The face-flux integrals of the equation log (Log::face_flux): the moles
// through the two bed faces, integrated as the log is written, which the
// mass-balance CSS tests read (GetTotalMolesIn, GetTotalComponentMolesIn),
// and the optional thinning of the stored rows (settings.thin_log_).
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
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/math/constants.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/log.h"
#include "../fixtures/atomic_write.h"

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
      data.Initialise(eq);
      log_.Initialise(data, eq);
    }

    // Logs n points at t = i dt with u(t) = u0 + a t on every face.
    void LogRows(int n, double dt, double u0, double a) {
      for (int i = 0; i < n; ++i) {
        const double t = i * dt;
        for (double& u : eq.velocity.var) u = u0 + a * t;
        log_.LogState(eq, t, 0, 0);
      }
    }

    Equations eq;  // the run's equations (the deck holds none)
    EquationLog log_;
  };

  TEST_F(FaceFluxThinning, ThinningTheRowsLeavesTheIntegralsExact) {
    const double P = 1.0e5, T = 298.15, u0 = 0.05, a = 1e-3;
    for (double& p : eq.pressure.var) p = P;
    for (double& t : eq.fluid_temperature.var) t = T;
    for (auto& [c, field] : eq.mole_fraction)
      for (double& y : field.var) y = (c == "CarbonDioxide") ? 0.25 : 0.75;

    log_.LogState(eq, 0.0, 0, 0);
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

namespace adsim {

  // settings.thin_log_ thins only the stored rows: the CSS check and the KPIs
  // are the same to the last bit, the step ends are kept, and each step keeps
  // a few hundred rows instead of every solver step.
  TEST(ThinnedLog, ChangesOnlyTheStoredRows) {
    auto run = [](bool thin) {
      Simulation sim = Simulation::FromFile((kDecks / "Illustrative_TSA_13X.json").string());
      sim.Data().cycle.number_of_cycles_ = 6;
      sim.Data().settings.css.min_cycles_ = 1;
      sim.Data().settings.thin_log_ = thin;
      const RunResult r = sim.Run();
      EXPECT_TRUE(r.Ok()) << r.message;
      return sim;
    };
    Simulation full = run(false);
    Simulation thin = run(true);
    ASSERT_EQ(full.Data().settings.css.method_, CSSMethod::END_OF_CYCLE_STATE);  // GUARD

    auto same = [](double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); };
    const auto css_full = full.CSSHistory();
    const auto css_thin = thin.CSSHistory();
    ASSERT_EQ(css_full.size(), css_thin.size());
    for (size_t i = 0; i < css_full.size(); ++i) {
      EXPECT_TRUE(same(css_full[i].error, css_thin[i].error)) << "cycle " << i;
      EXPECT_TRUE(same(css_full[i].state_change, css_thin[i].state_change)) << "cycle " << i;
      EXPECT_EQ(css_full[i].converged, css_thin[i].converged) << "cycle " << i;
    }
    const auto k_full = full.KPIs();
    const auto k_thin = thin.KPIs();
    ASSERT_EQ(k_full.size(), k_thin.size());
    ASSERT_FALSE(k_full.empty());
    for (size_t i = 0; i < k_full.size(); ++i) {
      EXPECT_TRUE(same(k_full[i].purity, k_thin[i].purity)) << i;
      EXPECT_TRUE(same(k_full[i].recovery, k_thin[i].recovery)) << i;
      EXPECT_TRUE(same(k_full[i].productivity_mass, k_thin[i].productivity_mass)) << i;
      EXPECT_TRUE(same(k_full[i].energy_consumption, k_thin[i].energy_consumption)) << i;
    }

    const int points = thin.Data().settings.max_log_points_per_step_;
    size_t rows_full = 0, rows_thin = 0, bytes_full = 0, bytes_thin = 0;
    const int cycle = full.Log().GetSimulationLog().rbegin()->first;
    for (const auto& [step, lf] : full.Log().GetSimulationLog().at(cycle)) {
      const Log& lt = thin.Log().GetLog(cycle, step);
      const auto& tf = lf.step_data.times;
      const auto& tt = lt.step_data.times;
      rows_full += tf.size();
      rows_thin += tt.size();
      bytes_full += tf.size() * lf.step_data.row_bytes;
      bytes_thin += tt.size() * lt.step_data.row_bytes;
      EXPECT_LE(tt.size(), static_cast<size_t>(2 * points + 100)) << "step " << step;
      EXPECT_GE(tt.size(), static_cast<size_t>(points)) << "step " << step;
      EXPECT_EQ(tt.front(), tf.front()) << "step " << step;
      EXPECT_EQ(tt.back(), tf.back()) << "step " << step;
      // The step's end state is kept exactly.
      const auto& pf = lf.variables.at(VariableType::PRESSURE).values;
      const auto& pt = lt.variables.at(VariableType::PRESSURE).values;
      EXPECT_EQ(pt.back(), pf.back()) << "step " << step;
      EXPECT_EQ(pt.front(), pf.front()) << "step " << step;
      // The face-flux integrals use every logged point either way.
      for (BoundaryLocation end : {BoundaryLocation::BOTTOM, BoundaryLocation::TOP})
        EXPECT_EQ(GetTotalMolesIn(thin.Log(), cycle, step, end), GetTotalMolesIn(full.Log(), cycle, step, end));
    }
    EXPECT_LT(rows_thin, rows_full);
    EXPECT_LT(bytes_thin, bytes_full);
    std::printf("thin_log on Illustrative_TSA_13X, last cycle: %zu rows (%.1f MB) -> %zu rows (%.1f MB)\n",
                rows_full, bytes_full / 1e6, rows_thin, bytes_thin / 1e6);
  }

  // The time grid and the memory budget together, on a synthetic history:
  // the grid keeps a row every half interval after the step-start rows, and
  // the budget then counts only those rows.
  TEST_F(FaceFluxThinning, TheTimeGridAndTheBudgetTogether) {
    for (double& u : eq.velocity.var) u = 0.1;
    const double dt = 0.01;
    const int n = 20001;  // t = 0 .. 200
    log_.min_row_interval_ = 1.0;
    for (int i = 0; i < n; ++i) log_.LogState(eq, i * dt, 0, 0);
    {
      const Log& l = log_.GetLog(0, 0);
      const auto& t = l.step_data.times;
      EXPECT_EQ(l.step_data.thinnings, 0);
      // 390 uniform rows after t = 5 plus about 50 geometric ones before.
      EXPECT_GE(t.size(), 420u);
      EXPECT_LE(t.size(), 470u);
      EXPECT_DOUBLE_EQ(t.front(), 0.0);
      EXPECT_DOUBLE_EQ(t.back(), (n - 1) * dt);
      for (size_t i = 1; i + 1 < t.size(); ++i) {
        const double due = std::min(0.5, EquationLog::kRowGridGeometricRatio * t[i - 1]);
        EXPECT_GE(t[i] - t[i - 1], due - 1e-9) << "row " << i;
        EXPECT_LE(t[i] - t[i - 1], due + dt + 1e-9) << "row " << i;
      }
      for (const auto& [type, d] : l.variables) EXPECT_EQ(d.values.size(), t.size());
    }

    // The next cycle's step with a budget of 100 rows on top of the grid.
    log_.max_bytes_per_step_ = 100 * log_.GetLog(0, 0).step_data.row_bytes;
    for (int i = 0; i < n; ++i) log_.LogState(eq, i * dt, 0, 1);
    const Log& l = log_.GetLog(1, 0);
    const auto& t = l.step_data.times;
    EXPECT_GT(l.step_data.thinnings, 0);
    EXPECT_LE(t.size(), 100u);
    EXPECT_GE(t.size(), 50u);
    EXPECT_DOUBLE_EQ(t.front(), 0.0);
    EXPECT_DOUBLE_EQ(t.back(), (n - 1) * dt);
    EXPECT_TRUE(std::is_sorted(t.begin(), t.end()));
    for (const auto& [type, d] : l.variables) EXPECT_EQ(d.values.size(), t.size());
    for (const auto& [component, vars] : l.component_variables)
      for (const auto& [type, d] : vars) EXPECT_EQ(d.values.size(), t.size()) << component;

    const double C = eq.pressure.var[0] / (constants::kIdealGasConstant * eq.fluid_temperature.var[0]);
    const double expected = 0.1 * C * (n - 1) * dt * log_.GetDomain().area.front();
    EXPECT_NEAR(GetTotalMolesIn(log_, 1, 0, BoundaryLocation::BOTTOM), expected, 1e-10 * expected);
  }

  // Off (the default), every logged point is a row.
  TEST_F(FaceFluxThinning, OffKeepsEveryRow) {
    EXPECT_FALSE(data.settings.thin_log_);
    for (int i = 0; i < 3000; ++i) log_.LogState(eq, i * 1e-3, 0, 0);
    EXPECT_EQ(log_.GetLog(0, 0).step_data.times.size(), 3000u);
  }

}  // namespace adsim

namespace adsim {

  // settings.thin_log_ is written to a deck only when it is on: a deck with
  // it off saves exactly as before it existed, and it round-trips when on.
  TEST(ThinnedLog, TheSettingIsSavedOnlyWhenOn) {
    const std::string path = (kDecks / "Illustrative_TSA_13X.json").string();
    UserData off;
    LoadFromJson(off, path);
    EXPECT_FALSE(off.settings.thin_log_);
    std::string text;
    text = adsim::test::V1DeckText(off, "simulation");
    EXPECT_EQ(text.find("Thin_Log"), std::string::npos);

    UserData on;
    LoadFromJson(on, path);
    on.settings.thin_log_ = true;
    text = adsim::test::V1DeckText(on, "simulation");
    EXPECT_NE(text.find("Thin_Log"), std::string::npos);
    UserData back;
    LoadFromJsonText(back, text);
    EXPECT_TRUE(back.settings.thin_log_);
    EXPECT_EQ(back.settings.max_log_points_per_step_, on.settings.max_log_points_per_step_);
  }

}  // namespace adsim
