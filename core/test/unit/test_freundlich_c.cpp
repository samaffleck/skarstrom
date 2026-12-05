/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Freundlich in concentration (freundlich_c), q = K_f c^n: the closed form on
// a gas (c = P y / (R T)) and on a liquid (c = x C), the conversion of K_f
// from user units, IAST over it (gas and liquid basis), and the fit from
// concentration data (isofit::ConcentrationBasisPoints).

#include <gtest/gtest.h>

#include "adsim/equations/equation_of_state.h"
#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/solver/isotherm_fit.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace adsim {
namespace {

  constexpr double R = constants::kIdealGasConstant;

  std::unique_ptr<FreundlichIsotherm_Concentration> Make(const std::string& c, double K, double n) {
    auto iso = std::make_unique<FreundlichIsotherm_Concentration>(c);
    iso->params_[c].K_f = K;
    iso->params_[c].n = n;
    return iso;
  }

  FluidEquationOfState Water() {
    FluidEquationOfState eos;
    eos.liquid = true;
    eos.liquid_eos.v0 = 1.8068e-5;
    eos.liquid_eos.aP = 2.57e-4;
    eos.liquid_eos.bT = 4.52e-10;
    return eos;
  }

  TEST(FreundlichConcentration, KindIsRegisteredAndAppended) {
    EXPECT_STREQ(IsothermKindString(IsothermType::FREUNDLICH_C), "freundlich_c");
    IsothermType t{};
    ASSERT_TRUE(KindFromString("freundlich_c", t));
    EXPECT_EQ(t, IsothermType::FREUNDLICH_C);
    EXPECT_EQ(static_cast<int>(IsothermType::FREUNDLICH_C), static_cast<int>(IsothermType::CUBIC_LANGMUIR) + 1);
    EXPECT_TRUE(IsothermKindAllowedForLiquid(IsothermType::FREUNDLICH_C));
    EXPECT_FALSE(IsothermReadsConcentrationOnLiquid(IsothermType::FREUNDLICH_C));  // already a concentration
  }

  TEST(FreundlichConcentration, ClosedFormOnAGasAndALiquid) {
    const double K = 2.5e-2, n = 0.6;
    auto iso = Make("Phenol", K, n);
    for (double T : {288.15, 313.15})
      for (double P : {5e4, 1e5, 3e5})
        for (double y : {1e-3, 0.05, 0.4}) {
          const double c = P * y / (R * T);
          EXPECT_NEAR(EvalIsotherm(iso.get(), "Phenol", T, P, y, 0.0), K * std::pow(c, n), 1e-12 * K * std::pow(c, n));
          double q = 0.0;
          const auto eos = Water();
          IsothermFunction::Freundlich_Concentration(q, T, P, y, iso->params_["Phenol"], &eos);
          const double cl = eos.liquid_eos.ConcentrationOf(P, T, y);
          EXPECT_NEAR(q, K * std::pow(cl, n), 1e-12 * q);
        }
  }

  // K_f given for q in ng/mg and c in ng/L converts exactly: the loading of
  // the SI form at the SI concentration is the user's loading in mol/kg.
  TEST(FreundlichConcentration, UserUnitsConvertExactly) {
    const double M = 0.094;  // phenol [kg/mol]
    const double K_user = 3.7, n = 0.42;
    const double q_factor = 1e-12 / M / 1e-6;  // ng/mg -> mol/kg (1 ng = 1e-12 kg)
    const double c_factor = 1e-12 / M / 1e-3;  // ng/L  -> mol/m3
    const double K_si = FreundlichCFromUserUnits(K_user, n, q_factor, c_factor);
    for (double c_user : {10.0, 1e3, 2.5e5}) {
      const double q_user = K_user * std::pow(c_user, n);
      const double q_si = K_si * std::pow(c_factor * c_user, n);
      EXPECT_NEAR(q_si, q_factor * q_user, 1e-12 * q_si) << c_user;
    }
  }

  // IAST over freundlich_c is IAST over freundlich with a = K_f^(1/n) / (R T)
  // and v = 1 / n, the same pure isotherm in P.
  TEST(FreundlichConcentration, IastMatchesTheEquivalentPressureFreundlich) {
    const double T = 303.15, P = 2e5;
    auto a = Make("A", 4e-2, 0.5);
    auto b = Make("B", 1e-2, 0.8);
    auto pa = std::make_unique<FreundlichIsotherm>("A");
    pa->params_["A"].a = std::pow(4e-2, 1.0 / 0.5) / (R * T);
    pa->params_["A"].v = 1.0 / 0.5;
    auto pb = std::make_unique<FreundlichIsotherm>("B");
    pb->params_["B"].a = std::pow(1e-2, 1.0 / 0.8) / (R * T);
    pb->params_["B"].v = 1.0 / 0.8;
    const std::vector<double> y = {0.3, 0.7};
    std::vector<double> qc, qp;
    ASSERT_TRUE(EvalIastMixture({a.get(), b.get()}, {"A", "B"}, T, P, y, qc).converged);
    ASSERT_TRUE(EvalIastMixture({pa.get(), pb.get()}, {"A", "B"}, T, P, y, qp).converged);
    for (int i = 0; i < 2; ++i) EXPECT_NEAR(qc[i], qp[i], 1e-9 * qp[i]) << i;
    EXPECT_GT(qc[0], 0.0);
    EXPECT_GT(qc[1], 0.0);
  }

  // On a liquid the IAST solve's "pressure" is C: the pure loading at c is
  // K_f c^n, and a single adsorbing component gives its pure isotherm.
  TEST(FreundlichConcentration, IastOnTheLiquidBasis) {
    const double T = 298.15, K = 5e-3, n = 0.7;
    auto iso = Make("A", K, n);
    const PureIsotherm pure = PreparePureIsotherm(ResolvePureIsotherm(iso.get(), "A"), T, true);
    for (double c : {1.0, 50.0, 2e3}) EXPECT_NEAR(PureLoading(pure, c), K * std::pow(c, n), 1e-12 * K * std::pow(c, n));

    InertIsotherm water("Water");
    const PureIsotherm inert = PreparePureIsotherm(ResolvePureIsotherm(&water, "Water"), T, true);
    const PureIsotherm isos[2] = {pure, inert};
    const double C = 5.5e4;  // [mol/m3]
    const double x[2] = {1e-3, 1.0 - 1e-3};
    double q[2] = {0.0, 0.0};
    IastScratch scratch;
    ASSERT_TRUE(SolveIast(isos, 2, C, x, q, scratch).converged);
    EXPECT_NEAR(q[0], K * std::pow(x[0] * C, n), 1e-8 * q[0]);
    EXPECT_EQ(q[1], 0.0);
  }

  // Fit from concentration data: the points carry c, and the fit gives K_f, n.
  TEST(FreundlichConcentration, FitsConcentrationData) {
    const double K = 1.2e-2, n = 0.55, T = 298.15;
    std::vector<double> c, q;
    for (double ci : {0.5, 2.0, 8.0, 30.0, 120.0, 500.0}) {
      c.push_back(ci);
      q.push_back(K * std::pow(ci, n));
    }
    const auto pts = isofit::ConcentrationBasisPoints(IsothermType::FREUNDLICH_C, c, q, {T});
    ASSERT_EQ(pts.size(), c.size());
    EXPECT_NEAR(pts[2].P, 8.0 * R * T, 1e-9);
    std::vector<isofit::ParamSpec> specs;
    double t_ref = 0.0;
    std::string err;
    ASSERT_TRUE(isofit::DefaultSpecs(IsothermType::FREUNDLICH_C, pts, specs, t_ref, err)) << err;
    const auto fit = isofit::Fit(IsothermType::FREUNDLICH_C, pts, specs, t_ref);
    ASSERT_TRUE(fit.ok) << fit.error;
    for (const auto& p : fit.params) {
      if (p.name == "K_f") EXPECT_NEAR(p.value, K, 1e-6 * K);
      if (p.name == "n") EXPECT_NEAR(p.value, n, 1e-6);
    }
    // A kind in P y takes P = c on a liquid; a partial-pressure kind is refused.
    EXPECT_EQ(isofit::ConcentrationBasisPoints(IsothermType::SIPS, {3.0}, {1.0}, {T})[0].P, 3.0);
    EXPECT_THROW(isofit::ConcentrationBasisPoints(IsothermType::SINGLE_SITE_LANGMUIR_P, {3.0}, {1.0}, {T}),
                 std::invalid_argument);
  }

} // namespace
} // namespace adsim
