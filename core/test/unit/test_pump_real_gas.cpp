/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The gas machines on a real gas (compressor.h: IPump::BindGas,
// SetSuctionComposition, SuctionCompressibility). With a cubic EOS the
// suction volume flow is Q1 = Z1 R T1 n / P1; the polytropic work
//   W = (1/eta) (n/(n-1)) P1 Q1 [(P2/P1)^((n-1)/n) - 1]
// is linear in Q1, so for one machine and one state
//   W_real = Z1 W_ideal   and   n_dot_real = n_dot_ideal / Z1
// (CalculatePower, CalculateMolarFlow). Z1 = 1 without a cubic.
//
// Tolerance: Z1 is checked against the cubic evaluated directly at the same
// (P1, T1, y) (identical code path: 1e-12 relative); the power and flow
// ratios differ from Z1 only by floating-point rounding of the same
// products (1e-12 relative).

#include <gtest/gtest.h>

#include "adsim/equations/equation_of_state.h"
#include "adsim/objects/component_properties.h"
#include "adsim/objects/compressor.h"

#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace {

  using namespace adsim;

  constexpr double kRelTol = 1e-12;

  FluidEquationOfState PengRobinsonRun(const std::vector<std::string>& names) {
    std::vector<double> Tc, Pc, w;
    for (const auto& c : names) {
      const ComponentProperties* p = FindComponentProperties(c);
      EXPECT_NE(p, nullptr) << c;
      Tc.push_back(p->T_critical);
      Pc.push_back(p->p_critical);
      w.push_back(p->acentric);
    }
    FluidEquationOfState eos;
    eos.real_gas = true;
    eos.cubic = CubicEOS::Make(CubicModel::PengRobinson, names.size(), Tc.data(), Pc.data(), w.data());
    eos.components = names;
    return eos;
  }

  // Z of the cubic at (P, T, y), independent of the pump code.
  double CubicZ(const FluidEquationOfState& eos, double P, double T, const std::vector<double>& y) {
    std::array<double, CubicEOS::kMaxComponents> yh{};
    NormaliseMoleFractions(y.data(), eos.cubic.n, yh.data());
    return eos.cubic.CompressibilityFactor(T, P, eos.cubic.Mix(T, yh.data()));
  }

  void Configure(IPump& pump) {
    pump.use_pump_ = true;
    pump.poly_index_ = 1.4;
  }

  // CO2 at 300 K and 40 bar: well below the vapour pressure (~67 bar), Z ~ 0.7.
  constexpr double kT = 300.0;
  constexpr double kP1 = 40e5;
  constexpr double kP2 = 80e5;
  constexpr double kMolFlow = 0.5;  // [mol/s]

  TEST(PumpRealGas, CompressorTakesZ1FromTheCubic) {
    const FluidEquationOfState eos = PengRobinsonRun({"CarbonDioxide"});
    const double Z = CubicZ(eos, kP1, kT, {1.0});
    ASSERT_LT(Z, 0.85) << "state must be clearly non-ideal";

    Compressor ideal, real;
    Configure(ideal); Configure(real);
    ideal.suction_pressure_ = kP1; real.suction_pressure_ = kP1;
    real.BindGas(eos);
    const double y[] = {1.0};
    real.SetSuctionComposition(y, 1);

    EXPECT_TRUE(real.RealGas());
    EXPECT_FALSE(ideal.RealGas());
    EXPECT_NEAR(real.SuctionCompressibility(kP1, kT), Z, kRelTol * Z);
    EXPECT_EQ(ideal.SuctionCompressibility(kP1, kT), 1.0);

    const double W_ideal = ideal.CalculatePower(kP2, kMolFlow, kT);
    const double W_real = real.CalculatePower(kP2, kMolFlow, kT);
    ASSERT_GT(W_ideal, 0.0);
    EXPECT_NEAR(W_real / W_ideal, Z, kRelTol * Z);

    // Flow from a set power: the inverse, n_ideal / Z.
    const double n_ideal = ideal.CalculateMolarFlow(kP2, W_ideal, kT);
    const double n_real = real.CalculateMolarFlow(kP2, W_ideal, kT);
    EXPECT_NEAR(n_ideal, kMolFlow, kRelTol * kMolFlow);
    EXPECT_NEAR(n_real * Z / n_ideal, 1.0, kRelTol);
    // The real-gas power round-trips through the real-gas flow.
    EXPECT_NEAR(real.CalculateMolarFlow(kP2, W_real, kT), kMolFlow, 1e-9 * kMolFlow);

    // The explicit-suction-pressure overload uses the same Z1.
    EXPECT_NEAR(real.CalculateMolarFlow(kP2, W_ideal, kT, kP1), n_real, kRelTol * n_real);
  }

  TEST(PumpRealGas, VacuumPumpTakesZ1FromTheCubic) {
    const FluidEquationOfState eos = PengRobinsonRun({"CarbonDioxide"});
    const double Z = CubicZ(eos, kP1, kT, {1.0});
    ASSERT_LT(Z, 0.85);

    VacuumPump ideal, real;
    Configure(ideal); Configure(real);
    ideal.discharge_pressure_ = kP2; real.discharge_pressure_ = kP2;
    real.BindGas(eos);
    const double y[] = {1.0};
    real.SetSuctionComposition(y, 1);

    EXPECT_NEAR(real.SuctionCompressibility(kP1, kT), Z, kRelTol * Z);

    const double W_ideal = ideal.CalculatePower(kP1, kMolFlow, kT);
    const double W_real = real.CalculatePower(kP1, kMolFlow, kT);
    ASSERT_GT(W_ideal, 0.0);
    EXPECT_NEAR(W_real / W_ideal, Z, kRelTol * Z);

    const double n_ideal = ideal.CalculateMolarFlow(kP1, W_ideal, kT);
    const double n_real = real.CalculateMolarFlow(kP1, W_ideal, kT);
    EXPECT_NEAR(n_real * Z / n_ideal, 1.0, kRelTol);
    EXPECT_NEAR(real.CalculateMolarFlow(kP1, W_real, kT), kMolFlow, 1e-9 * kMolFlow);
    EXPECT_NEAR(real.CalculateMolarFlow(kP1, W_ideal, kT, kP2), n_real, kRelTol * n_real);

    // The suction VOLUME flow for a given power does not depend on Z1.
    EXPECT_EQ(real.SuctionVolumetricFlow(kP1, W_ideal, kP2), ideal.SuctionVolumetricFlow(kP1, W_ideal, kP2));
  }

  TEST(PumpRealGas, MixtureUsesTheSuctionComposition) {
    const FluidEquationOfState eos = PengRobinsonRun({"CarbonDioxide", "Nitrogen"});
    const std::vector<double> y = {0.3, 0.7};
    const double Zmix = CubicZ(eos, kP1, kT, y);
    const double Zco2 = CubicZ(eos, kP1, kT, {1.0, 0.0});
    ASSERT_GT(std::abs(Zmix - Zco2), 0.05) << "composition must matter";

    Compressor c;
    Configure(c);
    c.BindGas(eos);
    c.SetSuctionComposition(y.data(), 2);
    EXPECT_NEAR(c.SuctionCompressibility(kP1, kT), Zmix, kRelTol * Zmix);

    // Not normalised on input: 3:7 as 30:70 gives the same Z1.
    const double raw[] = {30.0, 70.0};
    c.SetSuctionComposition(raw, 2);
    EXPECT_NEAR(c.SuctionCompressibility(kP1, kT), Zmix, kRelTol * Zmix);

    // A new composition replaces the old one.
    const double pure[] = {1.0, 0.0};
    c.SetSuctionComposition(pure, 2);
    EXPECT_NEAR(c.SuctionCompressibility(kP1, kT), Zco2, kRelTol * Zco2);
  }

  TEST(PumpRealGas, Z1IsOneWithoutACubic) {
    Compressor c;
    VacuumPump v;
    Configure(c); Configure(v);
    c.suction_pressure_ = kP1;
    v.discharge_pressure_ = kP2;
    EXPECT_EQ(c.SuctionCompressibility(kP1, kT), 1.0);
    EXPECT_EQ(v.SuctionCompressibility(kP1, kT), 1.0);

    // Binding an ideal-gas run (real_gas = false) leaves Z1 = 1 and the power
    // exactly the ideal-gas value  W = (1/eta)(n/(n-1)) n_dot R T [(P2/P1)^((n-1)/n) - 1].
    FluidEquationOfState ideal_run;
    ASSERT_FALSE(ideal_run.real_gas);
    Compressor bound;
    Configure(bound);
    bound.suction_pressure_ = kP1;
    bound.BindGas(ideal_run);
    EXPECT_FALSE(bound.RealGas());
    EXPECT_EQ(bound.SuctionCompressibility(kP1, kT), 1.0);

    const double n = 1.4, eta = 0.7;
    const double expected = (1.0 / eta) * (n / (n - 1.0)) * kMolFlow * CubicEOS::R * kT *
                            (std::pow(kP2 / kP1, (n - 1.0) / n) - 1.0);
    EXPECT_NEAR(c.CalculatePower(kP2, kMolFlow, kT), expected, kRelTol * expected);
    EXPECT_EQ(bound.CalculatePower(kP2, kMolFlow, kT), c.CalculatePower(kP2, kMolFlow, kT));
  }

  TEST(PumpRealGas, Z1FallsBackToOneWhereTheCubicGivesNoFiniteZ) {
    // The header: Z1 = 1 "where the cubic has no vapour root". The cubic
    // reports that as NaN; a NaN suction temperature reaches the same
    // non-finite result, and SuctionCompressibility must then return 1 (the
    // ideal-gas power) instead of poisoning the power with NaN.
    const FluidEquationOfState eos = PengRobinsonRun({"CarbonDioxide"});
    Compressor c, ideal;
    Configure(c); Configure(ideal);
    c.suction_pressure_ = kP1; ideal.suction_pressure_ = kP1;
    c.BindGas(eos);
    const double y[] = {1.0};
    c.SetSuctionComposition(y, 1);

    const double nan = std::numeric_limits<double>::quiet_NaN();
    ASSERT_FALSE(std::isfinite(CubicZ(eos, kP1, nan, {1.0})));
    EXPECT_EQ(c.SuctionCompressibility(kP1, nan), 1.0);
  }

}  // namespace
