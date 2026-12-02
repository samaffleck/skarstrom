/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The INTERNAL_ENERGY heat-of-adsorption convention against its definition.
//
// The energy balance of Haghpanah et al. (2013, Eq. A.8), and of Ward & Pini
// after it, gives the gas the enthalpy Cpg*T and the adsorbed phase Cpa*T - dH
// (both from 0 K). A mole that moves from the gas to the adsorbed phase at T
// therefore releases the isosteric heat
//
//     q_st = (Cpg*T) - (Cpa*T - dH) = dH + (Cpg - Cpa)*T,
//
// and with Cpa = Cpg it releases exactly the stored dH. (In Eq. A.8 the
// -Cpa*T*dq/dt term of the adsorbed phase is cancelled by the +Cpg*T*dq/dt that
// the gas balance carries through dP/dt.) The engine's energy balance carries
// the gas in temperature form, so q_st is its whole adsorption source.
//
// Two adiabatic breakthroughs with Cpa = Cpg (adsorbed-phase heat capacity
// mode GAS_PHASE) check this:
//
//   1. dH = 0: adsorption is thermally neutral, so the bed must stay at the feed
//      temperature. The former source dH - Cpa*T released -Cpa*T (about
//      -9 kJ/mol at 300 K) and cooled the bed by tens of kelvin.
//   2. dH > 0: INTERNAL_ENERGY must give the same run as ISOSTERIC.

#include "breakthrough_case.h"

namespace adsim {

  using namespace adsim::validation;

  namespace {

    struct ConventionRun {
      std::vector<double> T_mid;     // mid-plane temperature at each logged time [K]
      double T_min = 0.0, T_max = 0.0;  // over every cell and time [K]
    };

    ConventionRun RunAdiabaticBreakthrough(HeatOfAdsorptionConvention convention, double heat_of_adsorption) {
      BreakthroughCase c;
      c.n_cells = 30;
      c.length = 0.5;
      c.diameter = 0.1;
      c.molar_flow = 0.01;      // [mol/s]
      c.y_feed = 0.2;
      c.feed_temperature = 300.0;
      c.bed_temperature = 300.0;
      c.run_time = 600.0;
      c.max_step = 2.0;
      c.reltol = 1e-8;

      UserData data;
      Build(data, c);
      data.fluid.heat_of_adsorption_convention_ = convention;
      data.fluid.adsorbed_heat_capacity_mode_ = AdsorbedHeatCapacityMode::GAS_PHASE;  // Cpa = Cpg

      auto& layer = data.bed.layers_.layers_.front();
      auto& adsorbent = data.adsorbent_directory.Get(layer.composition_.begin()->first);
      auto isotherm = std::make_unique<HenryIsotherm>();
      isotherm->params_["Oxygen"].k = 6.0e-11;   // [mol/(kg-Pa)]
      isotherm->params_["Oxygen"].Q = 30000.0;   // [J/mol]
      adsorbent.adsorption_source_.AddIsotherm({"Oxygen"}, std::move(isotherm));
      auto ldf = std::make_unique<LinearDrivingForce>();
      auto mtc = std::make_unique<MassTransferCoefficientConstant>();
      mtc->constant_mtc_ = 2.0;
      ldf->mtc_model_ = ToResistances(std::move(mtc));
      adsorbent.adsorption_source_.mass_transfer_models_["Oxygen"] = std::move(ldf);
      adsorbent.adsorption_source_.heat_of_adsorption_["Oxygen"] = heat_of_adsorption;

      CoupledSolver solver{data};
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "solver did not complete";

      const auto T = solver.GetLog().GetVariable(0, 0, VariableType::TEMPERATURE);
      ConventionRun run;
      run.T_min = 1e300;
      run.T_max = -1e300;
      for (const auto& row : T.values) {
        run.T_mid.push_back(row[row.size() / 2]);
        for (size_t i = 1; i + 1 < row.size(); ++i) {  // packed cells, not the ghost cells
          run.T_min = std::min(run.T_min, row[i]);
          run.T_max = std::max(run.T_max, row[i]);
        }
      }
      return run;
    }

  } // namespace

  // Thermally neutral adsorption (dH = 0, Cpa = Cpg) leaves an adiabatic bed at
  // the feed temperature. Only the small compression work of the inlet pressure
  // rise is left (well below 0.1 K here).
  TEST(InternalEnergyConvention, NeutralAdsorptionKeepsTheBedAtTheFeedTemperature) {
    const ConventionRun run = RunAdiabaticBreakthrough(HeatOfAdsorptionConvention::INTERNAL_ENERGY, 0.0);
    ASSERT_FALSE(run.T_mid.empty());
    EXPECT_NEAR(run.T_min, 300.0, 0.1) << "the bed cooled: the convention releases a heat with dH = 0";
    EXPECT_NEAR(run.T_max, 300.0, 0.1) << "the bed warmed: the convention releases a heat with dH = 0";
  }

  // With Cpa = Cpg the INTERNAL_ENERGY heat is dH + (Cpg - Cpa) T = dH, the
  // ISOSTERIC heat: the two runs agree to the integrator's round-off.
  TEST(InternalEnergyConvention, EqualsIsostericWhenAdsorbedAndGasHeatCapacitiesAreEqual) {
    const ConventionRun ie = RunAdiabaticBreakthrough(HeatOfAdsorptionConvention::INTERNAL_ENERGY, 30000.0);
    const ConventionRun iso = RunAdiabaticBreakthrough(HeatOfAdsorptionConvention::ISOSTERIC, 30000.0);
    ASSERT_EQ(ie.T_mid.size(), iso.T_mid.size());
    ASSERT_GT(iso.T_max - 300.0, 5.0) << "the case releases too little heat to test the convention";
    for (size_t n = 0; n < ie.T_mid.size(); ++n)
      EXPECT_NEAR(ie.T_mid[n], iso.T_mid[n], 1e-9) << "logged time " << n;
  }

} // namespace adsim
