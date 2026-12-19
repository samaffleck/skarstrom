/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The weakly compressible liquid EOS (equation_of_state.h) and the fluid's
// phase flag (Fluid::phase_): the EOS derivatives against central
// differences of C(T, P), the face-ratio and source identities, the EOS
// dispatch, the auto constants from the liquid data, the registry leaf and
// the load of a version-6 Fluid as a gas.

#include <gtest/gtest.h>

#include "adsim/equations/equation_of_state.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/liquid_properties.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"

#include <cereal/archives/json.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace adsim {
namespace {

  // The whole file; the stream is closed on return (Windows cannot remove
  // a directory with an open file in it).
  std::string ReadText(const std::filesystem::path& path) {
    std::ifstream in(path);
    std::stringstream ss;
    ss << in.rdbuf();
    return ss.str();
  }

  // Water-like constants, set explicitly (the tests do not depend on the
  // liquid-data fits).
  WeaklyCompressibleLiquidEOS Water() {
    WeaklyCompressibleLiquidEOS eos;
    eos.v0 = 1.8068e-5;
    eos.T0 = 298.15;
    eos.P0 = 1.0e5;
    eos.aP = 2.57e-4;
    eos.bT = 4.52e-10;
    return eos;
  }

  TEST(LiquidEos, MolarVolumeAndConcentrationFollowTheLinearForm) {
    const auto eos = Water();
    EXPECT_DOUBLE_EQ(eos.MolarVolume(eos.P0, eos.T0), eos.v0);
    EXPECT_DOUBLE_EQ(eos.Concentration(eos.P0, eos.T0), 1.0 / eos.v0);
    const double P = 3.0e6, T = 330.0;
    const double v = eos.v0 * (1.0 + eos.aP * (T - eos.T0) - eos.bT * (P - eos.P0));
    EXPECT_DOUBLE_EQ(eos.MolarVolume(P, T), v);
    EXPECT_DOUBLE_EQ(eos.ConcentrationOf(P, T, 0.25), 0.25 / v);
  }

  // d ln C / dP, -d ln C / dT and T (d ln v / dT)_P against central
  // differences of C(T, P).
  TEST(LiquidEos, DerivativesMatchCentralDifferences) {
    const auto eos = Water();
    for (double T : {278.15, 298.15, 343.15})
      for (double P : {1.0e5, 2.0e6, 2.0e7}) {
        const double C = eos.Concentration(P, T);
        const double hP = 1e3, hT = 1e-2;
        const double dlnC_dP = (eos.Concentration(P + hP, T) - eos.Concentration(P - hP, T)) / (2 * hP) / C;
        const double dlnC_dT = (eos.Concentration(P, T + hT) - eos.Concentration(P, T - hT)) / (2 * hT) / C;
        const double exact_dP = eos.ApplyDlnCdP(1.0, P, T);
        const double exact_dT = eos.ApplyMinusDlnCdT(1.0, T, P);
        EXPECT_NEAR(dlnC_dP, exact_dP, 1e-6 * exact_dP) << "T=" << T << " P=" << P;
        EXPECT_NEAR(-dlnC_dT, exact_dT, 1e-6 * exact_dT) << "T=" << T << " P=" << P;
        EXPECT_NEAR(-T * dlnC_dT, eos.ApplyPressureWork(1.0, T, P), 1e-6 * T * exact_dT);
        // At the reference state the coefficients are the constants.
        if (T == eos.T0 && P == eos.P0) {
          EXPECT_DOUBLE_EQ(exact_dP, eos.bT);
          EXPECT_DOUBLE_EQ(exact_dT, eos.aP);
        }
      }
  }

  // The residual terms: C_f / C_c = v_c / v_f, and the source scaling 1 / C_c = v.
  TEST(LiquidEos, FaceRatioAndSourceScalingIdentities) {
    const auto eos = Water();
    const double Pc = 2.0e5, Tc = 300.0, Pf = 1.7e5, Tf = 305.0;
    const double ratio = eos.Concentration(Pf, Tf) / eos.Concentration(Pc, Tc);
    EXPECT_NEAR(eos.ConvectiveFlux(Pc, Tc, Pf, Tf, 1.0), ratio, 1e-15);
    EXPECT_NEAR(eos.ConvectiveFlux(Pc, Tc, Pf, Tf, 0.3, 2.0), 0.6 * ratio, 1e-15);
    EXPECT_NEAR(eos.DispersiveFlux(Pc, Tc, Pf, Tf, 0.4, 1e-8, 0.01, 0.2), 0.4 * 1e-8 / 0.01 * ratio * 0.2, 1e-20);
    EXPECT_NEAR(eos.DispersiveFlux(Pc, Tc, Pf, Tf, 0.01, 3e-9), ratio * 3e-9 / 0.01, 1e-20);
    EXPECT_NEAR(eos.SourceOverConcentration(Tc, Pc, 0.02, 5.0), 0.02 * 5.0 / eos.Concentration(Pc, Tc), 1e-18);
  }

  // A closed volume of liquid: constant v, so dP = (aP / bT) dT exactly.
  TEST(LiquidEos, ConstantVolumeHeatingRaisesThePressureByTheRatio) {
    const auto eos = Water();
    const double dT = 2.0;
    const double dP = eos.aP / eos.bT * dT;
    EXPECT_NEAR(eos.MolarVolume(eos.P0 + dP, eos.T0 + dT), eos.v0, 1e-12 * eos.v0);
  }

  TEST(LiquidEos, DispatchCallsTheGasOrTheLiquid) {
    FluidEquationOfState gas;
    FluidEquationOfState liquid;
    liquid.liquid = true;
    liquid.liquid_eos = Water();
    const double P = 1.2e5, T = 310.0;
    EXPECT_EQ(gas.Concentration(P, T), IdealGasEOS::Concentration(P, T));
    EXPECT_EQ(liquid.Concentration(P, T), liquid.liquid_eos.Concentration(P, T));
    const double c_gas = WithEquationOfState(gas, [&](const auto& eos) { return eos.ConcentrationOf(P, T, 0.5); });
    const double c_liq = WithEquationOfState(liquid, [&](const auto& eos) { return eos.ConcentrationOf(P, T, 0.5); });
    EXPECT_EQ(c_gas, IdealGasEOS::ConcentrationOf(P, T, 0.5));
    EXPECT_EQ(c_liq, liquid.liquid_eos.ConcentrationOf(P, T, 0.5));
  }

  TEST(LiquidFluid, DefaultsToGasAndTakesAutoConstantsFromTheSolventData) {
    Fluid fluid;
    fluid.AddComponent("Water");
    fluid.AddComponent("Methanol");
    EXPECT_EQ(fluid.phase_, FluidPhase::GAS);
    EXPECT_FALSE(fluid.EquationOfStateForRun().liquid);

    fluid.phase_ = FluidPhase::LIQUID;
    const LiquidProperties* water = FindLiquidProperties("Water");
    ASSERT_NE(water, nullptr);
    const auto eos = fluid.LiquidEquationOfState();
    EXPECT_EQ(eos.T0, 298.15);
    EXPECT_EQ(eos.P0, 1.0e5);
    EXPECT_EQ(eos.v0, LiquidMolarVolume(*water, 1.0e5, 298.15));
    EXPECT_EQ(eos.aP, LiquidExpansivity(*water, 1.0e5, 298.15));
    EXPECT_EQ(eos.bT, LiquidCompressibility(*water, 298.15));
    EXPECT_NEAR(eos.v0, 1.807e-5, 0.01e-5);  // 18.07 cm3/mol
    EXPECT_TRUE(fluid.EquationOfStateForRun().liquid);
    EXPECT_EQ(fluid.AssociationFactor(), kWilkeChangPhiWater);
    // Methanol's molar volume at its normal boiling point (337.7 K): about 42.5 cm3/mol.
    EXPECT_NEAR(fluid.SoluteMolarVolume("Methanol"), 42.5e-6, 1.5e-6);

    // The user's constants replace the auto values.
    fluid.liquid_molar_volume_ = 2.0e-5;
    fluid.liquid_expansivity_ = 3.0e-4;
    fluid.liquid_compressibility_ = 5.0e-10;
    const auto user = fluid.LiquidEquationOfState();
    EXPECT_EQ(user.v0, 2.0e-5);
    EXPECT_EQ(user.aP, 3.0e-4);
    EXPECT_EQ(user.bT, 5.0e-10);

    std::string error;
    EXPECT_TRUE(fluid.PerformChecks(error)) << error;
  }

  TEST(LiquidFluid, ChecksRefuseASolventWithoutLiquidDataAndCondensation) {
    Fluid fluid;
    fluid.AddComponent("Helium");  // no liquid data
    fluid.AddComponent("Water");
    fluid.phase_ = FluidPhase::LIQUID;
    std::string error;
    EXPECT_FALSE(fluid.PerformChecks(error));
    EXPECT_NE(error.find("Helium"), std::string::npos) << error;

    Fluid water;
    water.AddComponent("Water");
    water.phase_ = FluidPhase::LIQUID;
    water.wall_film_.SetEnabled("Water", true);
    error.clear();
    EXPECT_FALSE(water.PerformChecks(error));
    EXPECT_NE(error.find("condense"), std::string::npos) << error;

    water.wall_film_.SetEnabled("Water", false);
    water.heat_of_adsorption_convention_ = HeatOfAdsorptionConvention::ISOSTERIC_RT;
    error.clear();
    EXPECT_FALSE(water.PerformChecks(error));
    EXPECT_NE(error.find("isosteric_rt"), std::string::npos) << error;
    // The same fluid as a gas passes.
    water.phase_ = FluidPhase::GAS;
    error.clear();
    EXPECT_TRUE(water.PerformChecks(error)) << error;
  }

  TEST(LiquidFluid, PhaseIsARegistryChoice) {
    UserData data;
    data.fluid.AddComponent("Water");
    ParameterRegistry registry(data);
    Parameter& phase = registry.Get("fluid.phase");
    EXPECT_EQ(phase.Info().choices, (std::vector<std::string>{"gas", "liquid"}));
    phase.SetText("liquid");
    EXPECT_EQ(data.fluid.phase_, FluidPhase::LIQUID);
    registry.Get("fluid.liquid_compressibility").SetValue(4.6e-10);
    EXPECT_EQ(data.fluid.liquid_compressibility_.Get(), 4.6e-10);
    EXPECT_NE(registry.Find("fluid.solute_molar_volume[Water]"), nullptr);
  }

  // A deck whose Fluid is at cereal version 6 (no phase) loads as a gas and
  // re-saves at version 8.
  TEST(LiquidFluid, VersionSixFluidLoadsAsGasAndResaves) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "adsim_liquid_fluid_v6";
    fs::create_directories(dir);
    UserData data;
    data.fluid.AddComponent("Nitrogen");
    data.fluid.phase_ = FluidPhase::LIQUID;  // must not survive the downgrade
    const fs::path v7 = dir / "v7.json";
    adsim::test::SaveToJsonAtomically(data, v7);

    // Downgrade: version 6 and none of the version-7 fields.
    std::string text = ReadText(v7);
    const std::string key = "\"Fluid\": {";
    const size_t at = text.find(key);
    ASSERT_NE(at, std::string::npos);
    const size_t ver = text.find("\"cereal_class_version\": 8", at);
    ASSERT_NE(ver, std::string::npos);
    text.replace(ver, std::string("\"cereal_class_version\": 8").size(), "\"cereal_class_version\": 6");
    for (const char* name : {"Phase", "Liquid_Reference_Temperature", "Liquid_Reference_Pressure",
                             "Liquid_Molar_Volume", "Liquid_Expansivity", "Liquid_Compressibility",
                             "Liquid_Association_Factor"})
      EXPECT_NE(text.find(std::string("\"") + name + "\"", at), std::string::npos) << name;
    // Cut every version-7 and version-8 field: from "Phase" to the end of
    // Component_Abstol, the last map of version 8.
    const size_t start = text.rfind(",", text.find("\"Phase\"", at));
    const size_t sol = text.find("\"Component_Abstol\"", at);
    ASSERT_NE(sol, std::string::npos);
    const size_t close = text.find("]", sol);
    text.erase(start, close + 1 - start);
    const fs::path v6 = dir / "v6.json";
    {
      std::ofstream out(v6);
      out << text;
    }

    UserData loaded;
    LoadFromJson(loaded, v6.string());
    EXPECT_EQ(loaded.fluid.phase_, FluidPhase::GAS);
    EXPECT_EQ(loaded.fluid.components_, (std::vector<std::string>{"Nitrogen"}));
    const fs::path again = dir / "again.json";
    adsim::test::SaveToJsonAtomically(loaded, again);
    const std::string out = ReadText(again);
    const size_t fl = out.find(key);
    ASSERT_NE(fl, std::string::npos);
    EXPECT_NE(out.find("\"cereal_class_version\": 8", fl), std::string::npos);
    EXPECT_NE(out.find("\"Phase\": 0", fl), std::string::npos);
    std::error_code ec;
    fs::remove_all(dir, ec);
  }

} // namespace
} // namespace adsim
