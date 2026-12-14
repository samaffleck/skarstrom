/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Verification of the liquid hold-up on the solid (condensation.holdup;
// UpdateLiquidHoldup): water condenses on an inert packing as an immobile
// liquid L [mol per m3 of bed], with
//
//   dL/dt = k_c a_v F(c_w - c_sat(T_s), L),   k_c = f_c Sh D / d_p,
//
// the switched driving force F of equations/wall_film.h. The expected values
// come from first principles:
//
// V1 (closed adiabatic cell, LTE and LTNE): humid nitrogen at x0 = y P /
//    p_sat(T0) > 1 on an inert solid, no heat exchange with the wall.
//    * at the end the gas is saturated at the final solid temperature;
//    * moles condensed + moles in the gas = the initial moles;
//    * to first order, in a rigid cell, (C_bed + L Cp_L) dT = (Dh_v - R T) dn
//      (a mole condensed releases its internal energy of vaporisation; the
//      gas loses the flow work R T of the vapour it gives up);
//    * the energy of the closed system (ideal gas U = H - R T, inert solid,
//      and the hold-up as a liquid of enthalpy h_v(T_s) - Dh_v(T_s)) is
//      conserved to 2e-3 of the latent heat.
// V2 (evaporation): a wet bed (L0 > 0) in dry nitrogen flow dries out: L
//    falls to 0 and stays there within tolerance, and the water through the
//    outlet equals the initial hold-up L0 V. In a closed cell the same
//    evaporation cools the bed by (Dh_v - R T) dn / (C_bed + L Cp_L).
// V3 (isothermal condensation): a supersaturated feed into an isothermal
//    inert column. The excess vapour condenses in an entrance zone; at steady
//    state, plug flow with no dispersion, the gas loses moles only by the
//    sink, so d(u y c)/dz = d(u c)/dz y_sat-free form gives
//      u dy/dz = -k_c a_v (1 - y) (y - y_sat),
//    and the excess decays as exp(-z / lambda) with
//      lambda = u / (k_c a_v (1 - y))
//    (u the superficial velocity). After breakthrough the outlet is saturated,
//    and the moles deposited are the water fed minus the water out minus the
//    change of the gas inventory. Mass terms only (no energy balance).
// V5 (steam front, LTE and LTNE): pure steam at p into an adiabatic inert bed
//    of nitrogen at T0 < T_sat(p). All the steam condenses at a thermal front
//    behind which the bed is at T_sat(p) and holds L_b. Per unit area, with
//    the vapour at T0 as the enthalpy datum, the front's mass and energy
//    balances (the gas R T terms cancel at one pressure) are
//      n_dot = w (L_b + et c_v),
//      n_dot int_{T0}^{T_in} Cp_v = w [C_bed (T_sat - T0)
//                                      + L_b (int_{T0}^{T_sat} Cp_v - Dh_v(T_sat))
//                                      + et c_v int_{T0}^{T_sat} Cp_v],
//    so L_b = C_bed (T_sat - T0) / (Dh_v(T_sat) + int_{T_sat}^{T_in} Cp_v) to
//    the gas terms, and the front speed is w = n_dot / (L_b + et c_v). (The
//    liquid's enthalpy h_v - Dh_v carries the condensate's sensible heat.)
//    The model meets the closed form to 1.9 % (front speed and L_b; 3 %
//    tolerance): the closed form takes the liquid's enthalpy as h_v - Dh_v
//    at T_sat, while the model condenses it at the local temperature in the
//    front and heats it with C_p,L, which is not exactly the Kirchhoff slope
//    C_p,v - dDh_v/dT of the Clausius-Clapeyron latent heat. Behind the front
//    T = T_sat(p) to within 0.3 K. The front speed does not depend on f_c
//    once it is large: f_c = 10 and 100 agree to 2 % (measured: 3e-5).
// V6 (steam purge above the dew point): steam on an inert bed at T > T_sat(p)
//    leaves L at 0 within its absolute tolerance, and LIQUID_HOLDUP and
//    SUPERSATURATION stay silent.
//
// NOT validated against measured in-bed condensation: these are statements
// of the model's own conservation and limits.
//
// Fast tier: 10-30 cells, one step each.

#include "validation_helpers.h"

#include "adsim/equations/wall_film.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/run_health.h"

namespace adsim {

  using namespace adsim::validation;

  namespace {

    constexpr double kLength = 0.2;     // [m]
    constexpr double kDiameter = 0.05;  // [m]
    constexpr double kVoid = 0.4;
    constexpr double kDp = 0.003;       // [m]

    double WaterLatentHeat(double T) { return LatentHeatOfVaporisation(*FindComponentProperties("Water"), T); }
    double WaterLiquidCp(double T) { return LiquidHeatCapacity(*FindLiquidProperties("Water"), T); }

    // T_sat(p) [K] by bisection on SaturationPressure.
    double WaterSaturationTemperature(double p) {
      double lo = 280.0, hi = 600.0;
      for (int k = 0; k < 100; ++k) {
        const double mid = 0.5 * (lo + hi);
        (SaturationPressure("Water", mid) < p ? lo : hi) = mid;
      }
      return 0.5 * (lo + hi);
    }

    // Water through every endpoint of step 0 of cycle 0 [mol], out positive.
    double WaterOut(const Simulation& sim) {
      double out = 0.0;
      for (const auto& s : sim.Streams()) {
        KPIEndpointRef ref;
        ref.step_index = s.step;
        ref.endpoint_name = s.name;
        ref.location = s.location;
        out -= EndpointComponentMolesIn(sim.Boundaries(), 0, ref, "Water", KPIIntegration::QUADRATURE);
      }
      return out;
    }

  }  // namespace

  class LiquidHoldupTest : public UserDataTest {
  public:
    LayerID layer_id{};
    AdsorbentID ads_id{};

    // An inert packing (no isotherm). hi = 0 and ho = 0 make the bed
    // adiabatic (the wall is decoupled).
    void BuildColumn(int cells, double hi, double ho, double solid_cp, bool ltne = false) {
      AddComponents({"Nitrogen", "Water"});
      auto ids = AddLayer("Inert");
      layer_id = ids.first;
      ads_id = ids.second;
      auto& layer = GetLayer(layer_id);
      layer.domain_.length = kLength;
      layer.domain_.n_cells = cells;
      layer.eb_ = kVoid;
      layer.particle_diameter_ = kDp;
      std::get<CylinderBed>(data.bed.shape_).diameter = kDiameter;
      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = 1000.0;
      ads.heat_capacity_ = solid_cp;
      ads.thermal_conductivity_ = 0.0;
      ads.ep_ = 0.0;
      AddConstantInternalHeatTransferCoefficientModel(hi, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(ho, layer_id);
      data.bed.wall_.thickness_ = 0.002;
      data.bed.wall_.density_ = 7900.0;
      data.bed.wall_.heat_capacity_ = 500.0;
      data.bed.wall_.thermal_conductivity_ = 16.2;
      data.bed.equations_.wall_temperature_boundary_condition_ =
          CreateWallTemperatureBoundaryCondition(WallTemperatureBoundaryConditionType::ZERO_FLUX);
      if (ltne) {
        data.bed.equations_.thermal_equilibrium_mode_ = ThermalEquilibriumMode::NON_LOCAL;
        auto php = std::make_unique<ConstantParticleHeatTransferModel>();
        php->heat_transfer_coefficient_ = 1.0e5;  // [W/(m3 K)]
        data.bed.equations_.particle_heat_transfer_model_ = std::move(php);
      }
      data.fluid.holdup_.SetEnabled("Water", true);
      data.settings.reltol = 1e-8;
    }

    void Seal(const std::string& step) {
      AddClosedBC(BoundaryLocation::BOTTOM, step);
      AddClosedBC(BoundaryLocation::TOP, step);
    }

    void Feed(const std::string& step, double u, double y_water, double T_in) {
      std::vector<std::unique_ptr<IBoundaryStream>> feed;
      feed.push_back(CreateNoValveInletStream(CreateVelocityBC(u), {{"Nitrogen", 1.0 - y_water}, {"Water", y_water}},
                                              T_in));
      AddFlowBC(std::move(feed), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, step);
      AddPressureOutletBC(CreateConstantBoundaryValue(1.0e5), BoundaryLocation::TOP, step,
                          {{"Nitrogen", 1.0 - y_water}, {"Water", y_water}});
    }
  };

  // Totals of one logged row [mol], [J].
  struct HoldupState {
    double water_gas = 0.0, water_liquid = 0.0, energy = 0.0;
  };

  // The conserved quantities of a closed column from one logged row (step
  // 0 of cycle 0). Enthalpies take T_ref as the datum for both species; the
  // liquid is h_v(T_s) - Dh_v(T_s) (its p v is negligible), T_s the solid
  // temperature (the gas temperature in LTE).
  HoldupState Totals(const UserData& data, const EquationLog& log, size_t row, double T_ref) {
    const auto& dom = log.GetDomain();
    const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values[row];
    const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values[row];
    const auto Ts = log.GetVariable(0, 0, VariableType::SOLID_TEMPERATURE).values[row];
    const auto L = log.GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values[row];
    const auto yw = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values[row];
    const auto& fluid = data.fluid;
    HoldupState s;
    for (size_t i = 1; i + 1 < P.size(); ++i) {
      const double n = dom.et[i] * dom.volume[i] * P[i] / (kR * T[i]);
      const double n_w = n * yw[i];
      const double n_n2 = n - n_w;
      const double V = dom.volume[i];
      s.water_gas += n_w;
      s.water_liquid += V * L[i];
      s.energy += n_w * (fluid.MolarEnthalpyChange("Water", T_ref, T[i]) - kR * T[i]);
      s.energy += n_n2 * (fluid.MolarEnthalpyChange("Nitrogen", T_ref, T[i]) - kR * T[i]);
      s.energy += V * dom.bulk_density[i] * dom.Cps[i] * (Ts[i] - T_ref);
      s.energy += V * L[i] * (fluid.MolarEnthalpyChange("Water", T_ref, Ts[i]) - WaterLatentHeat(Ts[i]));
    }
    return s;
  }

  // ===========================================================================
  // V1: condensation in a closed adiabatic cell (LTE and LTNE)
  // ===========================================================================

  class LiquidHoldupClosedCell : public LiquidHoldupTest, public ::testing::WithParamInterface<bool> {};

  TEST_P(LiquidHoldupClosedCell, CondensesToSaturationAndConserves) {
    const bool ltne = GetParam();
    data.info.title = "Validation: liquid hold-up condensation in a closed cell";
    BuildColumn(10, /*hi=*/0.0, /*ho=*/0.0, /*solid_cp=*/10.0, ltne);
    const double P0 = 1.0e5, T0 = 300.0;
    const double y_w = 0.06;  // x0 = 1.70 at 300 K
    ASSERT_GT(y_w * P0 / SaturationPressure("Water", T0), 1.5);
    AddInitialConditions(P0, T0, T0, {{"Nitrogen", 1.0 - y_w}, {"Water", y_w}});
    AddStep("Hold", 100.0);
    Seal("Hold");
    ConfigureCycle(1);
    data.settings.max_step = 1.0;

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
    const auto& log = solver.GetLog();
    const auto& dom = log.GetDomain();
    const auto Lrows = log.GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values;
    const auto Prows = log.GetVariable(0, 0, VariableType::PRESSURE).values;
    const auto Trows = log.GetVariable(0, 0, VariableType::TEMPERATURE).values;
    const auto Tsrows = log.GetVariable(0, 0, VariableType::SOLID_TEMPERATURE).values;
    const auto Yrows = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values;
    ASSERT_GE(Lrows.size(), 2u);
    const size_t last = Lrows.size() - 1;

    // The gas ends saturated at the final solid temperature (switch width
    // 1e-3 of c_sat).
    for (size_t i = 1; i + 1 < Prows[last].size(); ++i) {
      const double x = Yrows[last][i] * Prows[last][i] / SaturationPressure("Water", Tsrows[last][i]);
      EXPECT_NEAR(x, 1.0, 5e-3) << "cell " << i;
      EXPECT_GT(Lrows[last][i], 1e-2) << "cell " << i;
    }

    // Moles: condensed + gas = initial.
    const HoldupState s0 = Totals(data, log, 0, T0);
    const HoldupState s1 = Totals(data, log, last, T0);
    const double dn = s1.water_liquid - s0.water_liquid;
    ASSERT_GT(dn, 0.2 * s0.water_gas) << "too little condensed: the test proves nothing";
    EXPECT_NEAR(s1.water_gas + s1.water_liquid, s0.water_gas + s0.water_liquid, 1e-6 * s0.water_gas);

    // Energy of the closed system, relative to the latent heat released.
    const double latent = dn * WaterLatentHeat(T0);
    std::printf("  %s: condensed %.4e mol, energy change %.3e J (%.2e of latent)\n", ltne ? "LTNE" : "LTE", dn,
                s1.energy - s0.energy, (s1.energy - s0.energy) / latent);
    EXPECT_NEAR(s1.energy - s0.energy, 0.0, 2e-3 * latent);

    // First order, in a rigid cell: (C_bed + L Cp_L) dT = (Dh_v - R T) dn.
    double C = 0.0, dT = 0.0;
    for (size_t i = 1; i + 1 < Prows[last].size(); ++i) {
      const double V = dom.volume[i];
      const double n = dom.et[i] * V * P0 / (kR * T0);
      C += n * ((1 - y_w) * (data.fluid.MolarHeatCapacity("Nitrogen", T0) - kR) +
                y_w * (data.fluid.MolarHeatCapacity("Water", T0) - kR));
      C += V * dom.bulk_density[i] * dom.Cps[i] + V * 0.5 * Lrows[last][i] * WaterLiquidCp(T0);
      dT += (Tsrows[last][i] - T0) / (Prows[last].size() - 2);
      EXPECT_NEAR(Trows[last][i], Tsrows[last][i], 0.01);  // gas and solid have equilibrated
    }
    const double released = (WaterLatentHeat(T0) - kR * T0) * dn;
    std::printf("  dT %.4f K, C dT %.4e J, (Dh_v - R T) dn %.4e J\n", dT, C * dT, released);
    EXPECT_GT(dT, 0.5);
    EXPECT_NEAR(C * dT, released, 0.02 * released);
  }

  INSTANTIATE_TEST_SUITE_P(Thermal, LiquidHoldupClosedCell, ::testing::Values(false, true),
                           [](const ::testing::TestParamInfo<bool>& p) { return p.param ? "LTNE" : "LTE"; });

  // ===========================================================================
  // V2: evaporation
  // ===========================================================================

  // A wet closed cell in dry nitrogen: the hold-up evaporates until the gas is
  // saturated, and the bed cools by the internal energy of vaporisation.
  TEST_F(LiquidHoldupTest, EvaporationInAClosedCellCoolsByTheLatentHeat) {
    data.info.title = "Validation: liquid hold-up evaporation in a closed cell";
    BuildColumn(10, 0.0, 0.0, /*solid_cp=*/10.0);
    const double T0 = 300.0, L0 = 5.0;  // [K], [mol/m3]
    data.ic.liquid_holdup = L0;
    AddInitialConditions(1.0e5, T0, T0, {{"Nitrogen", 1.0}, {"Water", 0.0}});
    AddStep("Hold", 100.0);
    Seal("Hold");
    ConfigureCycle(1);
    data.settings.max_step = 1.0;

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    const auto& log = solver.GetLog();
    const auto& dom = log.GetDomain();
    const auto L = log.GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values;
    const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values;
    const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values;
    const auto Y = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values;
    const size_t last = L.size() - 1;
    for (size_t i = 1; i + 1 < L.front().size(); ++i) EXPECT_NEAR(L.front()[i], L0, 1e-12) << "cell " << i;

    const HoldupState s0 = Totals(data, log, 0, T0);
    const HoldupState s1 = Totals(data, log, last, T0);
    const double dn = s0.water_liquid - s1.water_liquid;  // evaporated
    ASSERT_GT(dn, 0.0);
    EXPECT_NEAR(s1.water_gas, dn, 1e-6 * dn);
    double C = 0.0, dT = 0.0;
    for (size_t i = 1; i + 1 < L[last].size(); ++i) {
      const double V = dom.volume[i];
      const double n = dom.et[i] * V * 1.0e5 / (kR * T0);
      C += n * (data.fluid.MolarHeatCapacity("Nitrogen", T0) - kR) + V * dom.bulk_density[i] * dom.Cps[i];
      C += V * 0.5 * (L0 + L[last][i]) * WaterLiquidCp(T0);
      dT += (T[last][i] - T0) / (L[last].size() - 2);
      EXPECT_NEAR(Y[last][i] * P[last][i] / SaturationPressure("Water", T[last][i]), 1.0, 5e-3) << "cell " << i;
    }
    const double absorbed = (WaterLatentHeat(T0) - kR * T0) * dn;
    std::printf("  evaporated %.4e mol, dT %.4f K, -C dT %.4e J, (Dh_v - R T) dn %.4e J\n", dn, dT, -C * dT,
                absorbed);
    EXPECT_LT(dT, -0.5) << "the bed did not cool";
    EXPECT_NEAR(-C * dT, absorbed, 0.02 * absorbed);
    EXPECT_NEAR(s1.energy - s0.energy, 0.0, 2e-3 * WaterLatentHeat(T0) * dn);
  }

  // A wet bed in a dry nitrogen sweep dries out completely.
  TEST_F(LiquidHoldupTest, WetBedDriesInDryGasAndStaysDry) {
    data.info.title = "Validation: liquid hold-up evaporation into a dry sweep";
    BuildColumn(10, /*hi=*/20.0, /*ho=*/50.0, /*solid_cp=*/10.0);
    data.bed.ambient_temperature_ = 300.0;
    const double L0 = 20.0;  // [mol/m3]
    data.ic.liquid_holdup = L0;
    AddInitialConditions(1.0e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Water", 0.0}});
    AddStep("Purge", 1500.0);
    Feed("Purge", 0.05, 0.0, 300.0);
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;
    data.settings.warnings_.liquid_holdup = false;  // the inert solid has no pore volume (auto L_max = 0)

    Simulation sim;
    sim.SetData(std::move(data));
    std::string error;
    ASSERT_TRUE(sim.Check(error)) << error;
    const RunResult r = sim.Run();
    ASSERT_TRUE(r.Ok()) << r.message;

    const auto& log = sim.Log();
    const auto& dom = log.GetDomain();
    const auto L = log.GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values;
    ASSERT_FALSE(L.empty());
    double inventory0 = 0.0;
    for (size_t i = 1; i + 1 < L.front().size(); ++i) inventory0 += dom.volume[i] * L.front()[i];
    EXPECT_NEAR(inventory0, L0 * 0.25 * M_PI * kDiameter * kDiameter * kLength, 1e-9);

    double lowest = 0.0;
    for (const auto& row : L)
      for (size_t i = 1; i + 1 < row.size(); ++i) lowest = std::min(lowest, row[i]);
    for (size_t i = 1; i + 1 < L.back().size(); ++i) EXPECT_NEAR(L.back()[i], 0.0, 1e-3) << "cell " << i;
    EXPECT_GT(lowest, -1e-4) << "the hold-up went below zero";

    // The water out of the top equals the initial hold-up (the gas holds
    // no water at the start or, once dry, at the end).
    const double out = WaterOut(sim);
    std::printf("  hold-up inventory %.6e mol, water out %.6e mol\n", inventory0, out);
    EXPECT_NEAR(out, inventory0, 2e-3 * inventory0);
  }

  // ===========================================================================
  // V3: isothermal condensation of a supersaturated feed
  // ===========================================================================

  TEST_F(LiquidHoldupTest, IsothermalSupersaturatedFeedLeavesSaturated) {
    data.info.title = "Validation: isothermal condensation of a supersaturated feed";
    BuildColumn(30, 0.0, 0.0, 10.0);
    data.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
    // An entrance zone of about a third of the bed (lambda ~ 0.07 m).
    data.fluid.holdup_.rate_multiplier = 0.02;
    data.settings.warnings_.liquid_holdup = false;
    data.settings.warnings_.supersaturation = false;
    const double T = 300.0, y_feed = 0.06, u = 0.05;
    const double y_sat = SaturationPressure("Water", T) / 1.0e5;
    AddInitialConditions(1.0e5, T, T, {{"Nitrogen", 1.0 - y_sat}, {"Water", y_sat}});
    AddStep("Feed", 200.0);
    Feed("Feed", u, y_feed, T);
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;

    Simulation sim;
    sim.SetData(std::move(data));
    std::string error;
    ASSERT_TRUE(sim.Check(error)) << error;
    const RunResult r = sim.Run();
    ASSERT_TRUE(r.Ok()) << r.message;

    const auto& log = sim.Log();
    const auto& dom = log.GetDomain();
    const auto Y = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values;
    const auto L = log.GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values;
    const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values;
    const auto U = log.GetVariable(0, 0, VariableType::VELOCITY).values;
    const auto Sh = log.GetVariable(0, 0, VariableType::SHERWOOD_NUMBER).values;
    const auto D = log.GetComponentVariable(0, 0, ComponentVariableType::MOLECULAR_DIFFUSION, "Water").values;
    const size_t last = Y.size() - 1;
    const int N = static_cast<int>(Y[last].size());

    // The excess decays along the bed with lambda = u / (k_c a_v (1 - y)):
    // the slope of ln(y - y_sat) over the entrance zone against the local
    // closed form (10 % for the first-order grid).
    const int i1 = 3, i2 = 12;
    // positions[i] is the face on the outlet side of cell i.
    const double z1 = dom.positions[i1] - 0.5 * dom.cell_width[i1];
    const double z2 = dom.positions[i2] - 0.5 * dom.cell_width[i2];
    const double ysat1 = SaturationPressure("Water", T) / P[last][i1];
    const double ysat2 = SaturationPressure("Water", T) / P[last][i2];
    ASSERT_GT(Y[last][i2] - ysat2, 1e-4) << "the zone is too short to measure";
    const double lambda_measured = (z2 - z1) / std::log((Y[last][i1] - ysat1) / (Y[last][i2] - ysat2));
    const int im = (i1 + i2) / 2;
    const double kc = 0.02 * Sh[last][im] * D[last][im] / kDp;
    const double lambda = U[last][im] / (kc * dom.av[im] * (1.0 - Y[last][im]));
    std::printf("  entrance zone: measured %.4f m, closed form %.4f m\n", lambda_measured, lambda);
    EXPECT_NEAR(lambda_measured, lambda, 0.1 * lambda);

    // After breakthrough the outlet is saturated.
    const double y_out = Y[last][N - 2];
    const double y_sat_out = SaturationPressure("Water", T) / P[last][N - 2];
    EXPECT_NEAR(y_out, y_sat_out, 0.02 * (y_feed - y_sat_out) + 1e-4);

    // Moles deposited = water fed - water out - change of the gas inventory.
    double fed = 0.0, out = 0.0;
    for (const auto& s : sim.Streams()) {
      KPIEndpointRef ref;
      ref.step_index = s.step;
      ref.endpoint_name = s.name;
      ref.location = s.location;
      const double in = EndpointComponentMolesIn(sim.Boundaries(), 0, ref, "Water", KPIIntegration::QUADRATURE);
      (in > 0 ? fed : out) += std::abs(in);
    }
    double deposited = 0.0, gas0 = 0.0, gas1 = 0.0;
    for (int i = 1; i + 1 < N; ++i) {
      deposited += dom.volume[i] * (L[last][i] - L.front()[i]);
      gas0 += dom.et[i] * dom.volume[i] * Y.front()[i] * P.front()[i] / (kR * T);
      gas1 += dom.et[i] * dom.volume[i] * Y[last][i] * P[last][i] / (kR * T);
    }
    std::printf("  fed %.5e, out %.5e, deposited %.5e mol\n", fed, out, deposited);
    ASSERT_GT(deposited, 0.1 * fed);
    EXPECT_NEAR(deposited, fed - out - (gas1 - gas0), 2e-3 * fed);
  }

  // ===========================================================================
  // V5: a steam front into a cold inert bed (LTE and LTNE)
  // ===========================================================================

  struct SteamFront {
    double speed = 0.0;        // measured front speed [m/s]
    double expected = 0.0;     // closed form [m/s]
    double holdup = 0.0;       // L behind the front [mol/m3]
    double holdup_expected = 0.0;
    double worst_T = 0.0;      // largest |T - T_sat(p)| behind the front [K]
  };

  class LiquidHoldupSteamFront : public LiquidHoldupTest, public ::testing::WithParamInterface<bool> {
  public:
    SteamFront Run(double f_c) {
      const bool ltne = GetParam();
      BuildColumn(20, 0.0, 0.0, /*solid_cp=*/800.0, ltne);
      data.fluid.holdup_.rate_multiplier = f_c;
      data.settings.warnings_.liquid_holdup = false;
      data.settings.warnings_.supersaturation = false;
      const double T0 = 290.0, u = 0.05;
      const double T_in = WaterSaturationTemperature(1.0e5) + 1.0;
      AddInitialConditions(1.0e5, T0, T0, {{"Nitrogen", 1.0}, {"Water", 0.0}});
      AddStep("Steam", 60.0);
      std::vector<std::unique_ptr<IBoundaryStream>> feed;
      feed.push_back(CreateNoValveInletStream(CreateVelocityBC(u), {{"Nitrogen", 0.0}, {"Water", 1.0}}, T_in));
      AddFlowBC(std::move(feed), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Steam");
      AddPressureOutletBC(CreateConstantBoundaryValue(1.0e5), BoundaryLocation::TOP, "Steam",
                          {{"Nitrogen", 1.0}, {"Water", 0.0}});
      ConfigureCycle(1);
      data.settings.css.method_ = CSSMethod::NONE;
      data.settings.max_step = 0.5;
      const double C_bed = (1.0 - kVoid) * 1000.0 * 800.0;  // [J/(m3 K)]

      Simulation sim;
      sim.SetData(std::move(data));
      std::string error;
      EXPECT_TRUE(sim.Check(error)) << error;
      const RunResult r = sim.Run();
      EXPECT_TRUE(r.Ok()) << r.message;

      const auto& log = sim.Log();
      const auto& dom = log.GetDomain();
      const auto Ts = log.GetVariable(0, 0, VariableType::SOLID_TEMPERATURE).values;
      const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values;
      const auto L = log.GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values;
      const auto& t = log.GetSimulationLog().at(0).at(0).step_data.times;
      const int N = static_cast<int>(Ts.front().size());
      const double T_sat = WaterSaturationTemperature(1.0e5);
      const double area = 0.25 * M_PI * kDiameter * kDiameter;

      // Front position from the bed's heat: z_f = sum V (T_s - T0) / (A (T_sat - T0)).
      auto front = [&](size_t r) {
        double z = 0.0;
        for (int i = 1; i + 1 < N; ++i) z += dom.volume[i] * (Ts[r][i] - T0);
        return z / (area * (T_sat - T0));
      };
      auto row_at = [&](double time) {
        size_t r = 0;
        while (r + 1 < t.size() && t[r] - t.front() < time) ++r;
        return r;
      };
      const size_t r1 = row_at(15.0), r2 = row_at(45.0);
      SteamFront f;
      f.speed = (front(r2) - front(r1)) / (t[r2] - t[r1]);

      // Behind the front (the first third of the bed at t = 45 s): T = T_sat(p).
      f.worst_T = 0.0;
      double Lsum = 0.0;
      int n = 0;
      for (int i = 2; i < N / 3; ++i) {
        f.worst_T = std::max(f.worst_T, std::abs(Ts[r2][i] - WaterSaturationTemperature(P[r2][i])));
        Lsum += L[r2][i];
        ++n;
      }
      f.holdup = Lsum / n;

      // Closed form.
      const double c_in = 1.0e5 / (kR * T_in);
      const double n_dot = u * c_in;  // [mol/(m2 s)]
      const double superheat = sim.LastModel()->Deck().fluid.MolarEnthalpyChange("Water", T_sat, T_in);
      const double sensible = sim.LastModel()->Deck().fluid.MolarEnthalpyChange("Water", T0, T_sat);
      const double c_v = 1.0e5 / (kR * T_sat);
      // Energy and mass at the front, solved for L_b and w (the vapour at T0
      // as datum).
      // n_dot (sensible + superheat) = w [C_bed dT + L_b (sensible - Dh_v) + et c_v sensible]
      // n_dot = w (L_b + et c_v)
      const double et = kVoid;
      f.holdup_expected = (C_bed * (T_sat - T0) - et * c_v * superheat) / (WaterLatentHeat(T_sat) + superheat);
      f.expected = n_dot / (f.holdup_expected + et * c_v);
      std::printf("  %s f_c = %g: front %.5e m/s (closed form %.5e), L_b %.2f mol/m3 (closed form %.2f), "
                  "|T - T_sat| <= %.3f K\n", ltne ? "LTNE" : "LTE", f_c, f.speed, f.expected, f.holdup,
                  f.holdup_expected, f.worst_T);
      return f;
    }
  };

  TEST_P(LiquidHoldupSteamFront, FrontSpeedFollowsTheLatentHeat) {
    data.info.title = "Validation: steam front into a cold inert bed";
    const SteamFront f = Run(100.0);
    EXPECT_LT(f.worst_T, 0.3);
    EXPECT_NEAR(f.holdup, f.holdup_expected, 0.03 * f.holdup_expected);
    EXPECT_NEAR(f.speed, f.expected, 0.03 * f.expected);
  }

  TEST_P(LiquidHoldupSteamFront, FrontSpeedDoesNotDependOnALargeRateMultiplier) {
    data.info.title = "Validation: steam front, f_c = 10";
    const SteamFront f10 = Run(10.0);
    data = UserData{};  // a new deck for the second run
    SetUp();
    data.info.title = "Validation: steam front, f_c = 100";
    const SteamFront f100 = Run(100.0);
    EXPECT_NEAR(f10.speed, f100.speed, 0.02 * f100.speed);
  }

  INSTANTIATE_TEST_SUITE_P(Thermal, LiquidHoldupSteamFront, ::testing::Values(false, true),
                           [](const ::testing::TestParamInfo<bool>& p) { return p.param ? "LTNE" : "LTE"; });

  // ===========================================================================
  // V6: a steam purge above the dew point
  // ===========================================================================

  TEST_F(LiquidHoldupTest, SteamAboveTheDewPointLeavesTheBedDry) {
    data.info.title = "Validation: steam purge above the dew point";
    BuildColumn(10, 0.0, 0.0, 800.0);
    const double T = 400.0;  // T_sat(1 bar) = 373 K
    AddInitialConditions(1.0e5, T, T, {{"Nitrogen", 1.0}, {"Water", 0.0}});
    AddStep("Steam", 60.0);
    std::vector<std::unique_ptr<IBoundaryStream>> feed;
    feed.push_back(CreateNoValveInletStream(CreateVelocityBC(0.05), {{"Nitrogen", 0.0}, {"Water", 1.0}}, T));
    AddFlowBC(std::move(feed), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Steam");
    AddPressureOutletBC(CreateConstantBoundaryValue(1.0e5), BoundaryLocation::TOP, "Steam",
                        {{"Nitrogen", 1.0}, {"Water", 0.0}});
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;

    Simulation sim;
    sim.SetData(std::move(data));
    std::string error;
    ASSERT_TRUE(sim.Check(error)) << error;
    const RunResult r = sim.Run();
    ASSERT_TRUE(r.Ok()) << r.message;
    const auto L = sim.Log().GetVariable(0, 0, VariableType::LIQUID_HOLDUP).values;
    double peak = 0.0;
    for (const auto& row : L)
      for (size_t i = 1; i + 1 < row.size(); ++i) peak = std::max(peak, std::abs(row[i]));
    std::printf("  largest |L| %.3e mol/m3\n", peak);
    EXPECT_LT(peak, 1e-6);
    const auto Y = sim.Log().GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values;
    EXPECT_GT(Y.back()[Y.back().size() - 2], 0.99) << "the steam did not fill the bed";
    for (const RunHealthWarning& w : sim.RunHealth().warnings) {
      EXPECT_NE(w.code, "LIQUID_HOLDUP") << w.message;
      EXPECT_NE(w.code, "SUPERSATURATION") << w.message;
    }
  }

}  // namespace adsim
