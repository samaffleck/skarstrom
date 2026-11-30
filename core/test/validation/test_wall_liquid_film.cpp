/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Verification of the wall liquid film (equations/wall_film.h): water vapour
// condenses on a cold inner wall as a static film, and a film evaporates into
// dry gas.
//
// V4 (closed cell): a closed, spatially uniform column of warm humid nitrogen
// on an inert packing (LTE), with a cold wall that is insulated on the
// outside and at its ends. The water partial pressure is above the
// saturation pressure at the wall temperature (x0 > 1 at the wall), but below
// it at the gas temperature. The expected values come from first principles:
//  * condensate forms only on the wall: the gas never passes its own
//    saturation, and the film grows in every cell;
//  * at the end the gas is saturated at the wall temperature;
//  * moles of water condensed + moles in the gas = the initial moles;
//  * the wall's temperature rise carries the heat of condensation, to first
//    order (wall + film + bed heat capacity) dT = (Dh_v - R T) dn (a rigid
//    cell: the internal energy of vaporisation);
//  * the energy of the whole closed system (ideal gas U = H - R T, inert
//    solid, wall, and the film as a liquid of enthalpy h_v(T_w) - Dh_v(T_w))
//    is conserved.
//
// Evaporation: a wet wall (L_w0 > 0) in a column swept by dry nitrogen. The
// film falls to zero and stays there within the solver tolerance, and the
// water that leaves through the outlet equals the initial film inventory.
//
// Fast tier: 10 cells, one step each (about 1 s together).

#include "validation_helpers.h"

#include "adsim/equations/wall_film.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpis.h"

namespace adsim {

  using namespace adsim::validation;

  namespace {

    constexpr double kLength = 0.2;     // [m]
    constexpr double kDiameter = 0.05;  // [m]
    constexpr double kVoid = 0.4;
    constexpr int kCells = 10;

    double WaterLatentHeat(double T) { return LatentHeatOfVaporisation(*FindComponentProperties("Water"), T); }
    double WaterLiquidCp(double T) { return LiquidHeatCapacity(*FindLiquidProperties("Water"), T); }

  }  // namespace

  class WallLiquidFilmTest : public UserDataTest {
  public:
    LayerID layer_id{};
    AdsorbentID ads_id{};

    // An inert packing (no isotherm), small solid heat capacity so that the
    // gas and the wall exchange heat quickly.
    void BuildColumn(double hi, double ho, double solid_cp) {
      AddComponents({"Nitrogen", "Water"});
      auto ids = AddLayer("Inert");
      layer_id = ids.first;
      ads_id = ids.second;
      auto& layer = GetLayer(layer_id);
      layer.domain_.length = kLength;
      layer.domain_.n_cells = kCells;
      layer.eb_ = kVoid;
      layer.particle_diameter_ = 0.003;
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
      data.fluid.wall_film_.SetEnabled("Water", true);
      data.settings.reltol = 1e-8;
    }

    void Seal(const std::string& step) {
      AddClosedBC(BoundaryLocation::BOTTOM, step);
      AddClosedBC(BoundaryLocation::TOP, step);
    }
  };

  // Totals of one logged row [mol], [J].
  struct ColumnState {
    double water_gas = 0.0, water_film = 0.0, energy = 0.0;
  };

  // The conserved quantities of a closed column from one logged row.
  // Enthalpies take the initial gas temperature T_ref as datum for both
  // species; the liquid is h_v(T_w) - Dh_v(T_w) (the film's u = h: its p v is
  // negligible).
  ColumnState Totals(const UserData& data, const EquationLog& log, size_t row, double T_ref, double Tw_ref) {
    const auto& dom = log.GetDomain();
    const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values[row];
    const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values[row];
    const auto Tw = log.GetVariable(0, 0, VariableType::WALL_TEMPERATURE).values[row];
    const auto L = log.GetVariable(0, 0, VariableType::WALL_LIQUID_FILM).values[row];
    const auto yw = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values[row];
    const auto& fluid = data.fluid;
    ColumnState s;
    for (size_t i = 1; i + 1 < P.size(); ++i) {
      const double n = dom.et[i] * dom.volume[i] * P[i] / (kR * T[i]);
      const double n_w = n * yw[i];
      const double n_n2 = n - n_w;
      const double A_w = InternalWallArea(dom, i);
      s.water_gas += n_w;
      s.water_film += A_w * L[i];
      // Ideal gas u = h - R T.
      s.energy += n_w * (fluid.MolarEnthalpyChange("Water", T_ref, T[i]) - kR * T[i]);
      s.energy += n_n2 * (fluid.MolarEnthalpyChange("Nitrogen", T_ref, T[i]) - kR * T[i]);
      s.energy += dom.volume[i] * dom.bulk_density[i] * dom.Cps[i] * (T[i] - T_ref);
      s.energy += WallCellVolume(dom, i) * dom.rho_w[i] * dom.Cpw[i] * (Tw[i] - Tw_ref);
      s.energy += A_w * L[i] * (fluid.MolarEnthalpyChange("Water", T_ref, Tw[i]) - WaterLatentHeat(Tw[i]));
    }
    return s;
  }

  // ===========================================================================
  // V4: condensation in a closed cell
  // ===========================================================================

  TEST_F(WallLiquidFilmTest, ClosedCellCondensesOnTheColdWallAndConserves) {
    data.info.title = "Validation: wall film condensation in a closed cell";
    BuildColumn(/*hi=*/20.0, /*ho=*/0.0, /*solid_cp=*/10.0);

    const double P0 = 1.0e5, T0 = 330.0, Tw0 = 290.0;
    const double y_w = 0.05;  // 5 kPa: x0 = 2.6 at 290 K, 0.29 at 330 K
    ASSERT_GT(y_w * P0 / SaturationPressure("Water", Tw0), 2.0);
    ASSERT_LT(y_w * P0 / SaturationPressure("Water", T0), 0.5);
    AddInitialConditions(P0, T0, Tw0, {{"Nitrogen", 1.0 - y_w}, {"Water", y_w}});

    AddStep("Hold", 300.0);
    Seal("Hold");
    ConfigureCycle(1);
    data.settings.max_step = 2.0;

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "Solver did not complete";
    const auto& log = solver.GetLog();
    const auto& dom = log.GetDomain();

    const auto Lrows = log.GetVariable(0, 0, VariableType::WALL_LIQUID_FILM).values;
    const auto Prows = log.GetVariable(0, 0, VariableType::PRESSURE).values;
    const auto Trows = log.GetVariable(0, 0, VariableType::TEMPERATURE).values;
    const auto Twrows = log.GetVariable(0, 0, VariableType::WALL_TEMPERATURE).values;
    const auto Yrows = log.GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, "Water").values;
    ASSERT_GE(Lrows.size(), 2u);
    const size_t last = Lrows.size() - 1;

    // Condensate only on the wall: the gas stays below its own saturation at
    // every logged instant, and the film grows in every cell.
    double worst_gas = 0.0;
    for (size_t r = 0; r <= last; ++r)
      for (size_t i = 1; i + 1 < Prows[r].size(); ++i)
        worst_gas = std::max(worst_gas, Yrows[r][i] * Prows[r][i] / SaturationPressure("Water", Trows[r][i]));
    EXPECT_LT(worst_gas, 1.0) << "the gas itself passed saturation";
    for (size_t i = 1; i + 1 < Lrows[last].size(); ++i) EXPECT_GT(Lrows[last][i], 1e-3) << "cell " << i;

    // The gas ends saturated at the wall temperature (the switch width is
    // 1e-3 of c_sat, the solver tolerance is far below).
    for (size_t i = 1; i + 1 < Prows[last].size(); ++i) {
      const double x = Yrows[last][i] * Prows[last][i] / SaturationPressure("Water", Twrows[last][i]);
      EXPECT_NEAR(x, 1.0, 5e-3) << "cell " << i;
    }

    // Moles: condensed + gas = initial.
    const ColumnState s0 = Totals(data, log, 0, T0, Tw0);
    const ColumnState s1 = Totals(data, log, last, T0, Tw0);
    const double n_cond = s1.water_film - s0.water_film;
    ASSERT_GT(n_cond, 0.3 * s0.water_gas) << "too little condensed: the test proves nothing";
    EXPECT_NEAR(s1.water_gas + s1.water_film, s0.water_gas + s0.water_film, 1e-6 * s0.water_gas);

    // Energy of the closed system, relative to the latent heat released.
    const double latent = n_cond * WaterLatentHeat(Tw0);
    std::printf("  condensed %.4e mol, latent heat %.4e J, energy change %.3e J (%.2e of latent)\n", n_cond, latent,
                s1.energy - s0.energy, (s1.energy - s0.energy) / latent);
    EXPECT_NEAR(s1.energy - s0.energy, 0.0, 2e-3 * latent);

    // First order: the wall (with its film) takes the heat of condensation
    // and the gas's sensible heat. In a rigid closed cell a mole condensed
    // releases Dh_v - R T (the gas also loses the flow work R T of the vapour
    // it gives up), so (C_wall + L Cp_L A) dT_w = (Dh_v - R T) dn - C_bed dT.
    double C_wall = 0.0, C_bed_dT = 0.0;
    for (size_t i = 1; i + 1 < Prows[last].size(); ++i) {
      C_wall += WallCellVolume(dom, i) * dom.rho_w[i] * dom.Cpw[i];
      C_wall += InternalWallArea(dom, i) * 0.5 * Lrows[last][i] * WaterLiquidCp(Twrows[last][i]);
    }
    for (size_t i = 1; i + 1 < Prows[last].size(); ++i) {
      const double n = dom.et[i] * dom.volume[i] * Prows[0][i] / (kR * Trows[0][i]);
      const double cv = (1 - y_w) * (data.fluid.MolarHeatCapacity("Nitrogen", T0) - kR) +
                        y_w * (data.fluid.MolarHeatCapacity("Water", T0) - kR);
      C_bed_dT += (n * cv + dom.volume[i] * dom.bulk_density[i] * dom.Cps[i]) * (Trows[last][i] - Trows[0][i]);
    }
    double dTw = 0.0;
    for (size_t i = 1; i + 1 < Twrows[last].size(); ++i) dTw += (Twrows[last][i] - Twrows[0][i]) / kCells;
    EXPECT_GT(dTw, 0.1) << "the wall did not warm";
    const double expected = n_cond * (WaterLatentHeat(Tw0) - kR * Tw0) - C_bed_dT;
    std::printf("  wall heat %.4e J, expected to first order %.4e J\n", C_wall * dTw, expected);
    EXPECT_NEAR(C_wall * dTw, expected, 0.01 * std::abs(expected));
  }

  // Wall at the gas temperature, gas supersaturated there: the first-order
  // statement (Dh_v - R T) dn = (C_wall + L Cp_L A + C_bed) dT. In a rigid
  // closed cell a mole condensed releases its internal energy of
  // vaporisation, Dh_v - R T: the remaining gas loses the flow work R T of the
  // vapour it gives up (the gas temperature equation carries it as the
  // pressure work et dP/dt).
  TEST_F(WallLiquidFilmTest, LatentHeatWarmsTheWallToFirstOrder) {
    data.info.title = "Validation: wall film latent heat";
    BuildColumn(/*hi=*/20.0, /*ho=*/0.0, /*solid_cp=*/10.0);
    const double P0 = 1.0e5, T0 = 300.0;
    const double y_w = 0.06;  // x0 = 1.7 at 300 K
    AddInitialConditions(P0, T0, T0, {{"Nitrogen", 1.0 - y_w}, {"Water", y_w}});
    AddStep("Hold", 200.0);
    Seal("Hold");
    ConfigureCycle(1);
    data.settings.max_step = 2.0;

    CoupledSolver solver{data};
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    const auto& log = solver.GetLog();
    const auto& dom = log.GetDomain();
    const size_t last = log.GetVariable(0, 0, VariableType::WALL_LIQUID_FILM).values.size() - 1;
    const ColumnState s0 = Totals(data, log, 0, T0, T0);
    const ColumnState s1 = Totals(data, log, last, T0, T0);
    const double dn = s1.water_film - s0.water_film;
    ASSERT_GT(dn, 0.0);
    const auto Tw = log.GetVariable(0, 0, VariableType::WALL_TEMPERATURE).values;
    const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values;
    const auto L = log.GetVariable(0, 0, VariableType::WALL_LIQUID_FILM).values[last];
    double C = 0.0, dT = 0.0;
    for (size_t i = 1; i + 1 < L.size(); ++i) {
      C += WallCellVolume(dom, i) * dom.rho_w[i] * dom.Cpw[i] + InternalWallArea(dom, i) * L[i] * WaterLiquidCp(T0);
      const double n = dom.et[i] * dom.volume[i] * P0 / (kR * T0);
      C += n * (data.fluid.MolarHeatCapacity("Nitrogen", T0) - kR) + dom.volume[i] * dom.bulk_density[i] * dom.Cps[i];
      dT += (Tw[last][i] - T0) / kCells;
      EXPECT_NEAR(T[last][i], Tw[last][i], 0.05);  // gas and wall have equilibrated
    }
    const double released = (WaterLatentHeat(T0) - kR * T0) * dn;
    std::printf("  dn %.4e mol, dT %.4f K, C dT %.4e J, (Dh - RT) dn %.4e J\n", dn, dT, C * dT, released);
    EXPECT_NEAR(C * dT, released, 0.01 * released);
    EXPECT_NEAR(s1.energy - s0.energy, 0.0, 2e-3 * WaterLatentHeat(T0) * dn);
  }

  // ===========================================================================
  // Evaporation of a wet wall into dry nitrogen
  // ===========================================================================

  TEST_F(WallLiquidFilmTest, WetWallEvaporatesIntoDryGasAndStaysDry) {
    data.info.title = "Validation: wall film evaporation";
    BuildColumn(/*hi=*/20.0, /*ho=*/50.0, /*solid_cp=*/10.0);
    data.bed.ambient_temperature_ = 300.0;
    const double L0 = 0.05;  // [mol/m2]
    data.ic.wall_liquid_film = L0;
    AddInitialConditions(1.0e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Water", 0.0}});

    AddStep("Purge", 1500.0);
    std::vector<std::unique_ptr<IBoundaryStream>> feed;
    feed.push_back(CreateNoValveInletStream(CreateVelocityBC(0.05), {{"Nitrogen", 1.0}, {"Water", 0.0}}, 300.0));
    AddFlowBC(std::move(feed), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Purge");
    AddPressureOutletBC(CreateConstantBoundaryValue(1.0e5), BoundaryLocation::TOP, "Purge",
                        {{"Nitrogen", 1.0}, {"Water", 0.0}});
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
    const auto L = log.GetVariable(0, 0, VariableType::WALL_LIQUID_FILM).values;
    ASSERT_FALSE(L.empty());
    double inventory0 = 0.0;
    for (size_t i = 1; i + 1 < L.front().size(); ++i) inventory0 += InternalWallArea(dom, i) * L.front()[i];
    EXPECT_NEAR(inventory0, L0 * M_PI * kDiameter * kLength, 1e-9);

    // Dry at the end, and never far below zero on the way.
    double lowest = 0.0;
    for (const auto& row : L)
      for (size_t i = 1; i + 1 < row.size(); ++i) lowest = std::min(lowest, row[i]);
    for (size_t i = 1; i + 1 < L.back().size(); ++i) EXPECT_NEAR(L.back()[i], 0.0, 1e-4) << "cell " << i;
    EXPECT_GT(lowest, -1e-5) << "the film went below zero";

    // The water out of the top equals the film inventory.
    double out = 0.0;
    for (const auto& s : sim.Streams()) {
      KPIEndpointRef ref;
      ref.step_index = s.step;
      ref.endpoint_name = s.name;
      ref.location = s.location;
      out -= EndpointComponentMolesIn(sim.Boundaries(), 0, ref, "Water", KPIIntegration::QUADRATURE);
    }
    std::printf("  film inventory %.6e mol, water out %.6e mol\n", inventory0, out);
    EXPECT_NEAR(out, inventory0, 2e-3 * inventory0);
  }

}  // namespace adsim
