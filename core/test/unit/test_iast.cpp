/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Ideal Adsorbed Solution Theory (adsim/equations/iast.h) and the adsorbent
// mixing rule that selects it (AdsorptionSource::mixing_rule_).
//
//  * the reduced spreading pressures: closed forms against a brute-force
//    integral, the Toth series against a fine integral over a wide range, the
//    quadrature kinds against their closed-form special cases,
//    and the inversion psi -> P° round trip for every kind;
//  * the pure loading of the prepared isotherm matches the engine's own
//    EvalIsotherm for every kind at its default parameters;
//  * the solve: the pure limit, the classic identity (equal-capacity Langmuir
//    IAST == extended Langmuir), a binary against a brute-force bisection,
//    the Raoult / Gibbs relations in a ternary with an inert and an absent
//    component, the warm start, the anchored Redlich-Peterson integral, the
//    trace continuation of a steep Sips term and of steep dual-site Sips sites
//    and Freundlich terms, the Freundlich exponent floor, and vanishing
//    (subnormal) mole fractions;
//  * the deck: the mixing rule in the registry, in a save / load round trip,
//    the old-deck default, the deck warning, and a breakthrough run under IAST
//    that reproduces the extended-Langmuir run with equal capacities.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../src/pch.h"
#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/deck_warnings.h"

namespace adsim {
namespace {

constexpr double kT = 298.15;
const std::string kComp = "A";

// A pure isotherm of `kind` with its default parameters, some overridden.
std::unique_ptr<IIsotherm> Make(IsothermType kind, const std::map<std::string, double>& values = {}) {
  auto iso = CreateIsotherm(kind, kComp);
  for (auto& [name, p] : IsothermFields(iso.get(), kComp)) {
    auto it = values.find(name);
    if (it != values.end()) p->Get() = it->second;
  }
  return iso;
}

// Brute-force ∫_0^P q(p)/p dp = ∫ q(e^u) du by the trapezoid rule in u, from a
// pressure 1e-12 P below which the isotherm is a power law q ∝ p^n (n = 1 in
// the Henry regime, 1/v for Freundlich) whose tail integrates to q(p_min)/n.
double BruteForcePsi(const PureIsotherm& iso, double P) {
  const int n = 400000;
  const double u1 = std::log(P), u0 = u1 - std::log(1e12);
  const double h = (u1 - u0) / n;
  double sum = 0.5 * (PureLoading(iso, std::exp(u0)) + PureLoading(iso, P));
  for (int i = 1; i < n; ++i) sum += PureLoading(iso, std::exp(u0 + i * h));
  const double q_min = PureLoading(iso, std::exp(u0));
  const double slope = std::log(PureLoading(iso, std::exp(u0 + 0.01)) / q_min) / 0.01;
  return h * sum + q_min / slope;
}

// Every kind with the parameter values the tests use (defaults are either
// tiny b's meant for Pa or placeholder magnitudes; these give loadings of
// order 1 mol/kg between 0.1 and 10 bar).
struct Case {
  IsothermType kind;
  std::map<std::string, double> values;
};

std::vector<Case> AllCases() {
  return {
      {IsothermType::HENRY, {{"k", 1e-6}, {"Q", 5e3}}},
      {IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", 3.0}, {"b1", 2e-9}, {"q1", 2.5e4}}},
      {IsothermType::SINGLE_SITE_LANGMUIR_C, {{"m1", 3.0}, {"b1", 2e-5}, {"q1", 2.0e4}}},
      {IsothermType::DUAL_SITE_LANGMUIR_P, {{"m1", 2.0}, {"b1", 3e-9}, {"q1", 2.5e4}, {"m2", 1.5}, {"b2", 1e-10}, {"q2", 3.0e4}}},
      {IsothermType::DUAL_SITE_LANGMUIR_C, {{"m1", 2.0}, {"b1", 3e-5}, {"q1", 2.0e4}, {"m2", 1.5}, {"b2", 1e-6}, {"q2", 2.5e4}}},
      {IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_P, {{"m1", 3.0}, {"b1", 2e-9}, {"q1", 2.5e4}}},
      {IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_P, {{"m1", 2.0}, {"b1", 3e-9}, {"q1", 2.5e4}, {"m2", 1.5}, {"b2", 1e-10}, {"q2", 3.0e4}}},
      {IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_C, {{"m1", 3.0}, {"b1", 2e-5}, {"q1", 2.0e4}}},
      {IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_C, {{"m1", 2.0}, {"b1", 3e-5}, {"q1", 2.0e4}, {"m2", 1.5}, {"b2", 1e-6}, {"q2", 2.5e4}}},
      {IsothermType::FREUNDLICH, {{"a", 1e-5}, {"v", 2.0}}},
      {IsothermType::SIPS, {{"q_sat", 4.0}, {"b", 3e-5}, {"v", 1.4}}},
      {IsothermType::SIPS_2, {{"A1", 4.0}, {"A2", -0.6}, {"B1", 3.6e-9}, {"B2", 1.5e4}, {"C1", 0.8}, {"C2", 0.1}, {"T_ref", 298.0}}},
      {IsothermType::EXTENDED_SIPS_2, {{"A1", 4.0}, {"A2", -0.6}, {"B1", 3.6e-9}, {"B2", 1.5e4}, {"C1", 0.8}, {"C2", 0.1}, {"T_ref", 298.0}}},
      {IsothermType::DUAL_SITE_SIPS, {{"q_sat1", 2.0}, {"b1", 3e-5}, {"v1", 1.3}, {"q_sat2", 1.5}, {"b2", 2e-6}, {"v2", 0.9}}},
      {IsothermType::REDLICH_PETERSON, {{"a", 1e-4}, {"b", 2e-5}, {"v", 0.9}}},
      {IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-5}, {"v", 0.6}}},
      {IsothermType::TOTH_2, {{"q_sat", 3.715}, {"x", 0.1}, {"T_0", 324.0}, {"b0", 2e-5}, {"dH0", 2e4}, {"w0", 0.5}, {"alpha", 0.3}}},
      {IsothermType::ARRHENIUS_SIPS, {{"n_inf_a", 1.0}, {"n_inf_b", 3e3}, {"k_A", 1e-8}, {"k_B", 2e4}, {"c_ref", 0.9}, {"c_amp", 0.1}, {"c_beta", 0.05}, {"c_Tref", 298.15}}},
      {IsothermType::ANTI_LANGMUIR, {{"a", 1e-6}, {"b", 5e-7}}},
      {IsothermType::MULTI_SITE_LANGMUIR_P, {{"q_max", 4.71}, {"K0", 5.15e-9}, {"dH", 23387.0}, {"a", 1.84}}},
      {IsothermType::TOTH_AD, {{"q_m", 13.5}, {"T_0", 273.15}, {"b2_0", 3.262e-2}, {"Q2", 46170.0}, {"f0", 0.286}, {"alpha", 0.0073}, {"b3_0", 7.1e-5}, {"Q3", 41370.0}, {"n", 23.6}}},
      {IsothermType::EXTENDED_MULTI_SITE_LANGMUIR_P, {{"q_max", 4.71}, {"K0", 5.15e-9}, {"dH", 23387.0}, {"a", 1.84}}},
  };
}

}  // namespace

// ---- spreading pressures ------------------------------------------------------------

TEST(Iast, PureLoadingMatchesTheEngineIsotherm) {
  for (const auto& c : AllCases()) {
    SCOPED_TRACE(IsothermKindString(c.kind));
    auto iso = Make(c.kind, c.values);
    for (double T : {273.15, 298.15, 350.0}) {
      const PureIsotherm pure = PreparePureIsotherm(iso.get(), kComp, T);
      for (double P : {1e3, 2e4, 1e5, 5e5, 1e6}) {
        const double expected = EvalIsotherm(iso.get(), kComp, T, P, 1.0);
        EXPECT_NEAR(PureLoading(pure, P), expected, 1e-12 * std::abs(expected) + 1e-300) << "T " << T << " P " << P;
      }
    }
  }
  // Inert and a component without parameters are inert.
  auto inert = Make(IsothermType::INERT);
  EXPECT_EQ(PreparePureIsotherm(inert.get(), kComp, kT).kind, IsothermType::INERT);
  auto langmuir = Make(IsothermType::SINGLE_SITE_LANGMUIR_P);
  EXPECT_EQ(PreparePureIsotherm(langmuir.get(), "not_a_component", kT).kind, IsothermType::INERT);
  EXPECT_EQ(PreparePureIsotherm(nullptr, kComp, kT).kind, IsothermType::INERT);
}

TEST(Iast, SpreadingPressuresMatchABruteForceIntegral) {
  for (const auto& c : AllCases()) {
    SCOPED_TRACE(IsothermKindString(c.kind));
    auto iso = Make(c.kind, c.values);
    const PureIsotherm pure = PreparePureIsotherm(iso.get(), kComp, kT);
    for (double P : {2e4, 1e5, 8e5}) {
      const double psi = ReducedSpreadingPressure(pure, P);
      const double ref = BruteForcePsi(pure, P);
      EXPECT_GT(psi, 0.0);
      EXPECT_NEAR(psi, ref, 1e-7 * ref) << "P " << P;
    }
  }
  const PureIsotherm any = PreparePureIsotherm(Make(IsothermType::TOTH).get(), kComp, kT);
  EXPECT_EQ(ReducedSpreadingPressure(any, 0.0), 0.0);
  EXPECT_TRUE(std::isnan(ReducedSpreadingPressure(any, std::nan(""))));
}

TEST(Iast, QuadratureKindsReduceToTheirClosedFormSpecialCases) {
  // Toth with v = 1 is Langmuir: psi = q_sat ln(1 + b P).
  const PureIsotherm toth = PreparePureIsotherm(Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-5}, {"v", 1.0}}).get(), kComp, kT);
  // Redlich-Peterson with v = 1 is Langmuir with m = a / b.
  const PureIsotherm rp = PreparePureIsotherm(Make(IsothermType::REDLICH_PETERSON, {{"a", 1e-4}, {"b", 2e-5}, {"v", 1.0}}).get(), kComp, kT);
  for (double P : {1e2, 1e4, 1e5, 1e6, 1e7}) {
    EXPECT_NEAR(ReducedSpreadingPressure(toth, P), 4.0 * std::log1p(2e-5 * P), 1e-11 * 4.0 * std::log1p(2e-5 * P)) << P;
    EXPECT_NEAR(ReducedSpreadingPressure(rp, P), 5.0 * std::log1p(2e-5 * P), 1e-11 * 5.0 * std::log1p(2e-5 * P)) << P;
  }
}

// The Toth spreading pressure is an incomplete-beta series (iast.cpp). Check
// it against a fine composite Gauss-Legendre integral in ln p over 80 log
// units (the Henry tail below is negligible) across exponents and loadings,
// including the high loadings where the former ten-decade quadrature lost up to
// 1e-6.
TEST(Iast, TothSpreadingPressureMatchesAFineIntegral) {
  // 8-point Gauss-Legendre nodes and weights on [-1, 1].
  static const double x8[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
  static const double w8[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  for (double v : {0.2, 0.35, 0.6, 1.0, 1.4, 2.0, 3.0}) {
    const PureIsotherm toth = PreparePureIsotherm(Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-5}, {"v", v}}).get(), kComp, kT);
    for (double bP : {1e-6, 1e-2, 0.5, 1.0, 2.0, 30.0, 1e4}) {
      const double P = bP / 2e-5, u1 = std::log(P), u0 = u1 - 80.0;
      const int chunks = 2000;
      const double h = (u1 - u0) / chunks;
      double ref = 0.0;
      for (int j = 0; j < chunks; ++j) {
        const double mid = u0 + (j + 0.5) * h;
        for (int k = 0; k < 4; ++k)
          for (double sgn : {-1.0, 1.0}) ref += 0.5 * h * w8[k] * PureLoading(toth, std::exp(mid + sgn * 0.5 * h * x8[k]));
      }
      EXPECT_NEAR(ReducedSpreadingPressure(toth, P), ref, 1e-13 * ref) << "v " << v << " bP " << bP;
    }
  }
}

TEST(Iast, InvertingTheSpreadingPressureRoundTrips) {
  for (const auto& c : AllCases()) {
    SCOPED_TRACE(IsothermKindString(c.kind));
    auto iso = Make(c.kind, c.values);
    const PureIsotherm pure = PreparePureIsotherm(iso.get(), kComp, kT);
    for (double P : {5e2, 2e4, 1e5, 8e5}) {
      const double psi = ReducedSpreadingPressure(pure, P);
      // Cold (Henry estimate), warm, and a wrong guess all land on P.
      EXPECT_NEAR(InvertSpreadingPressure(pure, psi), P, 1e-9 * P) << "cold, P " << P;
      EXPECT_NEAR(InvertSpreadingPressure(pure, psi, P), P, 1e-9 * P) << "warm, P " << P;
      EXPECT_NEAR(InvertSpreadingPressure(pure, psi, 50.0 * P), P, 1e-9 * P) << "high guess, P " << P;
    }
    EXPECT_EQ(InvertSpreadingPressure(pure, 0.0), 0.0);
  }
}

// ---- the solve ------------------------------------------------------------------------

TEST(Iast, OneAdsorbingComponentIsItsPureIsothermAtThePartialPressure) {
  auto a = Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-5}, {"v", 0.6}});
  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> isos{a.get(), inert.get()};
  std::vector<std::string> names{kComp, kComp};
  std::vector<double> q;
  const double P = 2e5, y = 0.3;
  const auto r = EvalIastMixture(isos, names, kT, P, {y, 1.0 - y}, q);
  ASSERT_TRUE(r.converged);
  EXPECT_NEAR(q[0], EvalIsotherm(a.get(), kComp, kT, P, y), 1e-13);
  EXPECT_EQ(q[1], 0.0);

  // Nothing adsorbing, or no pressure: zero loadings; a bad input gives NaN.
  EXPECT_TRUE(EvalIastMixture(isos, names, kT, 0.0, {y, 1.0 - y}, q).converged);
  EXPECT_EQ(q[0], 0.0);
  EXPECT_TRUE(EvalIastMixture(isos, names, kT, P, {0.0, 1.0}, q).converged);
  EXPECT_EQ(q[0], 0.0);
  EXPECT_FALSE(EvalIastMixture(isos, names, kT, std::nan(""), {y, 1.0 - y}, q).converged);
  EXPECT_TRUE(std::isnan(q[0]));
}

// The textbook identity: with equal saturation capacities, IAST over Langmuir
// isotherms is exactly the extended Langmuir model.
TEST(Iast, EqualCapacityLangmuirIsExtendedLangmuir) {
  const double m = 3.2;
  const std::vector<double> b{2e-9, 3e-10, 8e-11}, Q{2.5e4, 1.8e4, 1.5e4};
  std::vector<std::unique_ptr<IIsotherm>> owned;
  std::vector<IIsotherm*> isos;
  std::vector<std::string> names;
  for (size_t i = 0; i < 3; ++i) {
    owned.push_back(Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", m}, {"b1", b[i]}, {"q1", Q[i]}}));
    isos.push_back(owned.back().get());
    names.push_back(kComp);
  }
  std::vector<double> q;
  for (double T : {280.0, 298.15, 330.0}) {
    for (double P : {5e4, 1e5, 6e5}) {
      for (const std::vector<double>& y : {std::vector<double>{0.15, 0.80, 0.05}, {0.5, 0.25, 0.25}, {0.02, 0.9, 0.08}}) {
        const auto r = EvalIastMixture(isos, names, T, P, y, q);
        ASSERT_TRUE(r.converged) << "T " << T << " P " << P;
        double denominator = 1.0;
        std::vector<double> B(3);
        for (size_t i = 0; i < 3; ++i) {
          B[i] = b[i] * std::exp(Q[i] / (constants::kIdealGasConstant * T));
          denominator += B[i] * P * y[i];
        }
        for (size_t i = 0; i < 3; ++i) {
          const double expected = m * B[i] * P * y[i] / denominator;
          EXPECT_NEAR(q[i], expected, 1e-10 * expected) << "T " << T << " P " << P << " i " << i;
        }
      }
    }
  }
}

// A binary with unequal capacities against a bisection on psi written out
// with the Langmuir closed forms, and the IAST relations themselves.
TEST(Iast, BinaryLangmuirAgainstABruteForceSolve) {
  const double m1 = 4.0, m2 = 2.5, B1 = 3e-5, B2 = 4e-6;  // q = m B P / (1 + B P) at this T (Q = 0)
  auto a = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", m1}, {"b1", B1}, {"q1", 0.0}});
  auto bb = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", m2}, {"b1", B2}, {"q1", 0.0}});
  std::vector<IIsotherm*> isos{a.get(), bb.get()};
  std::vector<std::string> names{kComp, kComp};
  const double P = 1.5e5, y1 = 0.2, y2 = 0.8;

  // Bisection on psi: F(psi) = y1 P / P1°(psi) + y2 P / P2°(psi) - 1.
  auto P0 = [](double psi, double m, double B) { return std::expm1(psi / m) / B; };
  double lo = 0.0, hi = 100.0;
  for (int it = 0; it < 300; ++it) {
    const double mid = 0.5 * (lo + hi);
    const double F = y1 * P / P0(mid, m1, B1) + y2 * P / P0(mid, m2, B2) - 1.0;
    (F > 0.0 ? lo : hi) = mid;
  }
  const double psi = 0.5 * (lo + hi);
  const double P1 = P0(psi, m1, B1), P2 = P0(psi, m2, B2);
  const double x1 = y1 * P / P1, x2 = y2 * P / P2;
  const double q1p = m1 * B1 * P1 / (1 + B1 * P1), q2p = m2 * B2 * P2 / (1 + B2 * P2);
  const double qT = 1.0 / (x1 / q1p + x2 / q2p);

  std::vector<double> q;
  const auto r = EvalIastMixture(isos, names, kT, P, {y1, y2}, q);
  ASSERT_TRUE(r.converged);
  EXPECT_NEAR(x1 + x2, 1.0, 1e-12);
  EXPECT_NEAR(r.psi, psi, 1e-10 * psi);
  EXPECT_NEAR(q[0], x1 * qT, 1e-10 * q[0]);
  EXPECT_NEAR(q[1], x2 * qT, 1e-10 * q[1]);
  // The strongly adsorbed component is enriched in the adsorbed phase; each
  // loads less than it would alone (the strong one at the total pressure, the
  // weak one at its partial pressure).
  EXPECT_GT(x1, y1);
  EXPECT_LT(q[0], EvalIsotherm(a.get(), kComp, kT, P, 1.0));
  EXPECT_LT(q[1], EvalIsotherm(bb.get(), kComp, kT, P, y2));
}

// Mixed kinds, an inert carrier and a component absent from the gas: the
// loadings satisfy the IAST relations (equal spreading pressures at the
// fictitious pure pressures, the Raoult analogue, the total-loading mixing
// rule) and the absent and inert components load nothing.
TEST(Iast, TernaryWithMixedKindsInertAndAbsentComponent) {
  auto a = Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-5}, {"v", 0.6}});
  auto b = Make(IsothermType::DUAL_SITE_LANGMUIR_P, {{"m1", 2.0}, {"b1", 3e-9}, {"q1", 2.5e4}, {"m2", 1.5}, {"b2", 1e-10}, {"q2", 3.0e4}});
  auto c = Make(IsothermType::SIPS, {{"q_sat", 3.0}, {"b", 1e-5}, {"v", 1.3}});
  auto d = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", 3.0}, {"b1", 2e-9}, {"q1", 2.5e4}});
  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> isos{a.get(), b.get(), c.get(), d.get(), inert.get()};
  std::vector<std::string> names(5, kComp);
  const double P = 3e5;
  const std::vector<double> y{0.2, 0.3, 0.1, 0.0, 0.4};
  std::vector<double> q;
  const auto r = EvalIastMixture(isos, names, kT, P, y, q);
  ASSERT_TRUE(r.converged);
  EXPECT_EQ(q[3], 0.0);
  EXPECT_EQ(q[4], 0.0);

  double qT = 0.0;
  for (int i = 0; i < 3; ++i) qT += q[i];
  double inv_qT = 0.0;
  for (int i = 0; i < 3; ++i) {
    const double x = q[i] / qT;
    const double Pi = y[i] * P / x;  // Raoult's analogue
    const PureIsotherm pure = PreparePureIsotherm(isos[i], kComp, kT);
    EXPECT_NEAR(ReducedSpreadingPressure(pure, Pi), r.psi, 1e-9 * r.psi) << i;
    inv_qT += x / PureLoading(pure, Pi);
    EXPECT_LT(q[i], PureLoading(pure, P));
  }
  EXPECT_NEAR(1.0 / inv_qT, qT, 1e-9 * qT);
}

// Ahead of a front the integrator produces mole fractions of order ±1e-12:
// the loading must be smooth through y = 0 (continuous, with a continuous
// slope), or every residual call there sees a kink and the run crawls.
TEST(Iast, LoadingIsSmoothThroughZeroMoleFraction) {
  auto a = Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-5}, {"v", 0.6}});
  auto b = Make(IsothermType::DUAL_SITE_LANGMUIR_P, {{"m1", 2.0}, {"b1", 3e-9}, {"q1", 2.5e4}, {"m2", 1.5}, {"b2", 1e-10}, {"q2", 3.0e4}});
  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> isos{a.get(), b.get(), inert.get()};
  std::vector<std::string> names(3, kComp);
  const double P = 2e5, ya = 0.3;
  auto qb = [&](double yb) {
    std::vector<double> q;
    EXPECT_TRUE(EvalIastMixture(isos, names, kT, P, {ya, yb, 1.0 - ya - yb}, q).converged) << yb;
    return q;
  };
  const double h = 1e-9;
  const auto minus = qb(-h), zero = qb(0.0), plus = qb(h), plus2 = qb(2 * h);
  EXPECT_EQ(zero[1], 0.0);
  EXPECT_LT(minus[1], 0.0);
  EXPECT_GT(plus[1], 0.0);
  // Equal slopes either side of zero (the dilute limit is the first-order
  // limit of the full solve), and the other component's loading is continuous.
  const double slope_left = (zero[1] - minus[1]) / h, slope_right = (plus2[1] - plus[1]) / h;
  EXPECT_NEAR(slope_left, slope_right, 1e-5 * slope_right);
  EXPECT_NEAR(minus[0], plus[0], 1e-7 * plus[0]);
  EXPECT_EQ(minus[2], 0.0);

  // Nothing in the gas: every adsorbing component is dilute, q = y P K.
  std::vector<double> q;
  ASSERT_TRUE(EvalIastMixture(isos, names, kT, P, {-1e-12, -2e-12, 1.0}, q).converged);
  const double Ka = DiluteSlope(PreparePureIsotherm(a.get(), kComp, kT));
  const double Kb = DiluteSlope(PreparePureIsotherm(b.get(), kComp, kT));
  EXPECT_NEAR(q[0], -1e-12 * P * Ka, 1e-12 * std::abs(q[0]));
  EXPECT_NEAR(q[1], -2e-12 * P * Kb, 1e-12 * std::abs(q[1]));
  EXPECT_EQ(q[2], 0.0);
}

TEST(Iast, AWarmStartConvergesInAStepOrTwo) {
  auto a = Make(IsothermType::DUAL_SITE_LANGMUIR_P, {{"m1", 2.0}, {"b1", 3e-9}, {"q1", 2.5e4}, {"m2", 1.5}, {"b2", 1e-10}, {"q2", 3.0e4}});
  auto b = Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 2e-7}, {"v", 0.7}});
  PureIsotherm pure[2] = {PreparePureIsotherm(a.get(), kComp, kT), PreparePureIsotherm(b.get(), kComp, kT)};
  const double y[2] = {0.15, 0.85};
  double q[2];
  IastScratch scratch;
  const auto cold = SolveIast(pure, 2, 1e5, y, q, scratch);
  ASSERT_TRUE(cold.converged);
  const double q_cold[2] = {q[0], q[1]};
  const auto warm = SolveIast(pure, 2, 1e5, y, q, scratch, cold.psi);
  ASSERT_TRUE(warm.converged);
  EXPECT_LE(warm.iterations, 2);
  EXPECT_LE(warm.iterations, cold.iterations);
  EXPECT_NEAR(q[0], q_cold[0], 1e-12 * q_cold[0]);
  EXPECT_NEAR(q[1], q_cold[1], 1e-12 * q_cold[1]);
  // A nearby state (the next cell) from the last psi: still a short iteration.
  const double y2[2] = {0.16, 0.84};
  const auto next = SolveIast(pure, 2, 1.02e5, y2, q, scratch, cold.psi);
  ASSERT_TRUE(next.converged);
  EXPECT_LE(next.iterations, 4);
}

// ---- GAB (water) ----------------------------------------------------------------------
//
// The GAB kinds need a real fluid for p_sat, so they use Water rather than the
// placeholder component of AllCases. Pressures are given as relative pressures
// x = P / p_sat, including the continuation above x_c = min(1, 0.95 / K).

namespace {
const std::string kWater = "Water";

std::vector<std::unique_ptr<IIsotherm>> GabCases() {
  std::vector<std::unique_ptr<IIsotherm>> out;
  auto gab = CreateIsotherm(IsothermType::GAB, kWater);       // defaults: C ~ 7.5, K = 0.7
  out.push_back(std::move(gab));
  auto bet = CreateIsotherm(IsothermType::GAB, kWater);       // BET: K = 1, x_c = 0.95
  for (auto& [name, p] : IsothermFields(bet.get(), kWater)) {
    if (name == "K0") p->Get() = 1.0;
    if (name == "dH_K") p->Get() = 0.0;
  }
  out.push_back(std::move(bet));
  out.push_back(CreateIsotherm(IsothermType::GAB_YOUNG, kWater));  // Lewatit (Young 2021)
  return out;
}
}  // namespace

TEST(Iast, GabPureLoadingSpreadingPressureAndInversion) {
  for (const auto& iso : GabCases()) {
    SCOPED_TRACE(IsothermKindString(iso->GetIsothermType()));
    for (double T : {288.15, 313.15}) {
      const double ps = SaturationPressure(kWater, T);
      const PureIsotherm pure = PreparePureIsotherm(iso.get(), kWater, T);
      EXPECT_EQ(pure.kind, iso->GetIsothermType());
      for (double x : {0.05, 0.3, 0.9, 0.97, 1.4}) {
        const double P = x * ps;
        const double expected = EvalIsotherm(iso.get(), kWater, T, P, 1.0);
        EXPECT_NEAR(PureLoading(pure, P), expected, 1e-12 * expected) << "x " << x;
        const double psi = ReducedSpreadingPressure(pure, P);
        EXPECT_NEAR(psi, BruteForcePsi(pure, P), 1e-7 * psi) << "x " << x;
        EXPECT_NEAR(InvertSpreadingPressure(pure, psi), P, 1e-9 * P) << "x " << x;
        EXPECT_NEAR(InvertSpreadingPressure(pure, psi, 3.0 * P), P, 1e-9 * P) << "x " << x;
      }
      EXPECT_NEAR(DiluteSlope(pure), PureLoading(pure, 1e-6 * ps) / (1e-6 * ps), 1e-5 * DiluteSlope(pure));
    }
  }
}

// Water (GAB) with CO2 (Langmuir) under IAST: the solution has one spreading
// pressure, sum x_i = 1, and with CO2 made inert water gets its pure loading
// at its partial pressure.
TEST(Iast, GabInAMixture) {
  auto water = CreateIsotherm(IsothermType::GAB_YOUNG, kWater);
  auto co2 = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", 3.0}, {"b1", 2e-9}, {"q1", 2.5e4}});
  std::vector<IIsotherm*> isos{water.get(), co2.get()};
  std::vector<std::string> names{kWater, kComp};
  const double T = 298.15, P = 1.0e5;
  const double y_w = 0.6 * SaturationPressure(kWater, T) / P;  // RH 0.6
  std::vector<double> q;
  const auto r = EvalIastMixture(isos, names, T, P, {y_w, 1.0 - y_w}, q);
  ASSERT_TRUE(r.converged);
  const double qT = q[0] + q[1];
  const double x_w = q[0] / qT, x_c = q[1] / qT;
  const PureIsotherm pw = PreparePureIsotherm(water.get(), kWater, T);
  const PureIsotherm pc = PreparePureIsotherm(co2.get(), kComp, T);
  const double psi_w = ReducedSpreadingPressure(pw, P * y_w / x_w);
  const double psi_c = ReducedSpreadingPressure(pc, P * (1.0 - y_w) / x_c);
  EXPECT_NEAR(psi_w, r.psi, 1e-8 * r.psi);
  EXPECT_NEAR(psi_c, r.psi, 1e-8 * r.psi);
  EXPECT_LT(q[0], EvalIsotherm(water.get(), kWater, T, P, y_w));  // CO2 takes part of the surface

  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> alone{water.get(), inert.get()};
  ASSERT_TRUE(EvalIastMixture(alone, names, T, P, {y_w, 1.0 - y_w}, q).converged);
  EXPECT_NEAR(q[0], EvalIsotherm(water.get(), kWater, T, P, y_w), 1e-12 * q[0]);
}

// Every isotherm kind has an IAST form, except the CO2 kinds that depend on
// the adsorbed water loading, which are refused; a kind without one (here an
// out-of-range value) is an error, never a silently inert component.
TEST(Iast, EveryKindHasAnIastFormAndAnUnknownKindThrows) {
  for (IsothermType t : AllIsothermTypes()) {
    SCOPED_TRACE(IsothermKindString(t));
    auto iso = CreateIsotherm(t, kWater);
    ASSERT_NE(iso, nullptr);
    if (IsWaterCoupledIsothermKind(t)) {
      EXPECT_THROW(PreparePureIsotherm(iso.get(), kWater, 300.0), std::invalid_argument);
      continue;
    }
    PureIsotherm pure;
    ASSERT_NO_THROW(pure = PreparePureIsotherm(iso.get(), kWater, 300.0));
    EXPECT_EQ(pure.kind, t);
    EXPECT_TRUE(std::isfinite(PureLoading(pure, 1.0e3)));
  }
  PureIsothermRef ref;
  ref.kind = static_cast<IsothermType>(999);
  EXPECT_THROW(PreparePureIsotherm(ref, 300.0), std::logic_error);
}

// ---- kind classification ---------------------------------------------------------------

// The competitive kinds and the pure / competitive pairs a front end uses to
// switch an adsorbent between independent, extended and IAST modes.
TEST(Iast, CompetitiveKindsAndTheirPureCounterparts) {
  int competitive = 0;
  for (IsothermType t : AllIsothermTypes()) {
    SCOPED_TRACE(IsothermKindString(t));
    if (IsCompetitiveIsothermKind(t)) ++competitive;
    // Every kind tagged extended_* is competitive.
    if (std::string(IsothermKindString(t)).rfind("extended_", 0) == 0) EXPECT_TRUE(IsCompetitiveIsothermKind(t));
    IsothermType other{};
    if (!PairedIsothermKind(t, other)) continue;
    // Pairs cross the families, are symmetric, and share the parameter layout.
    EXPECT_NE(IsCompetitiveIsothermKind(t), IsCompetitiveIsothermKind(other));
    IsothermType back{};
    ASSERT_TRUE(PairedIsothermKind(other, back));
    EXPECT_EQ(back, t);
    auto a = CreateIsotherm(t, kComp), b = CreateIsotherm(other, kComp);
    std::vector<std::string> na, nb;
    for (const auto& f : IsothermFields(a.get(), kComp)) na.push_back(f.first);
    for (const auto& f : IsothermFields(b.get(), kComp)) nb.push_back(f.first);
    EXPECT_EQ(na, nb);
    // The pure-component limit is the same function.
    std::map<std::string, double> values;
    for (const auto& c : AllCases()) if (c.kind == t) values = c.values;
    auto pa = Make(t, values), pb = Make(other, values);
    EXPECT_DOUBLE_EQ(EvalIsotherm(pa.get(), kComp, kT, 1e5, 1.0), EvalIsotherm(pb.get(), kComp, kT, 1e5, 1.0));
  }
  EXPECT_EQ(competitive, 8);
  IsothermType none{};
  EXPECT_FALSE(PairedIsothermKind(IsothermType::ARRHENIUS_SIPS, none));
  EXPECT_FALSE(PairedIsothermKind(IsothermType::EXTENDED_LANGMUIR_FREUNDLICH, none));
  EXPECT_FALSE(PairedIsothermKind(IsothermType::TOTH, none));
  EXPECT_FALSE(PairedIsothermKind(IsothermType::INERT, none));
}

// A Sips term with n < 1 has an infinite Henry slope. Without the trace
// continuation (iast.cpp, SolveSipsTrace) a mole fraction of -1e-14, which the
// integrator produces ahead of a front, took the dilute loading
// y P q_T / P°(psi) with P°(psi) -> 0, and gave about -1e7 mol/kg at the edge
// of a bed starting in an inert gas. The continuation below p0 = 1e-4 P keeps
// every loading bounded and smooth, and leaves IAST exact for y >= 1e-4.
TEST(Iast, SteepSipsTermIsContinuedBelowATraceMoleFraction) {
  constexpr double kY0 = 1e-4;  // kIastTraceY0 in iast.cpp
  // Streb & Mazzotti (2021) Table 3: CO2 (n = 0.425) and CH4 (n = 1.073) on 13X.
  auto a = Make(IsothermType::SIPS_2, {{"A1", 7.268}, {"A2", -0.6168}, {"B1", 1.129e-9}, {"B2", 28389},
                                       {"C1", 0.425}, {"C2", 0.7238}, {"T_ref", 298}});
  auto b = Make(IsothermType::SIPS_2, {{"A1", 4.473}, {"A2", -0.6569}, {"B1", 3.605e-9}, {"B2", 15561},
                                       {"C1", 1.073}, {"C2", 0.0}, {"T_ref", 298}});
  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> isos{a.get(), b.get(), inert.get()};
  std::vector<std::string> names(3, kComp);
  const double T = 298.0, P = 1e6;
  auto solve = [&](double ya, double yb) {
    std::vector<double> q;
    EXPECT_TRUE(EvalIastMixture(isos, names, T, P, {ya, yb, 1.0 - ya - yb}, q).converged) << ya << " " << yb;
    return q;
  };

  // Bounded with b at a trace level (was about -1e7 mol/kg), and smooth
  // through y_a = 0 ahead of a CO2 front in CH4.
  EXPECT_LT(std::abs(solve(-1e-14, 1e-12)[0]), 1e-6);
  const double h = 1e-12;
  const auto minus = solve(-h, 0.5), zero = solve(0.0, 0.5), plus = solve(h, 0.5);
  EXPECT_LT(minus[0], 0.0);
  EXPECT_EQ(zero[0], 0.0);
  const double slope_left = (zero[0] - minus[0]) / h, slope_right = (plus[0] - zero[0]) / h;
  EXPECT_NEAR(slope_left, slope_right, 1e-4 * slope_right);
  EXPECT_NEAR(minus[1], plus[1], 1e-7 * plus[1]);

  // Nothing else in the gas: a finite Henry slope (linear in y at trace levels).
  EXPECT_NEAR(solve(2e-16, 0.0)[0] / solve(1e-16, 0.0)[0], 2.0, 1e-4);

  // Alone in an inert, the continued loading meets the Sips value and slope
  // at y0 (C1).
  const double e = 1e-7;
  const double q_lo = solve(kY0 * (1 - e), 0.0)[0], q_0 = solve(kY0, 0.0)[0], q_hi = solve(kY0 * (1 + e), 0.0)[0];
  EXPECT_NEAR(q_lo, q_0, 1e-6 * q_0);
  EXPECT_NEAR(q_hi, q_0, 1e-6 * q_0);
  EXPECT_NEAR((q_0 - q_lo) / (kY0 * e), (q_hi - q_0) / (kY0 * e), 1e-3 * (q_hi - q_0) / (kY0 * e));
  EXPECT_DOUBLE_EQ(q_hi, EvalIsotherm(a.get(), kComp, T, P, kY0 * (1 + e)));

  // Above y0 the solve is exact IAST over the uncontinued Sips terms: equal
  // spreading pressures at P_i° = y_i P / x_i and 1/q_T = sum x_i / q_i°(P_i°).
  const PureIsotherm pa = PreparePureIsotherm(a.get(), kComp, T), pb = PreparePureIsotherm(b.get(), kComp, T);
  for (double ya : {kY0 * 1.01, 1e-3, 0.1, 0.5}) {
    const double yb = 0.5;
    const auto q = solve(ya, yb);
    const double qT = q[0] + q[1], xa = q[0] / qT, xb = q[1] / qT;
    const double Pa = ya * P / xa, Pb = yb * P / xb;
    EXPECT_NEAR(ReducedSpreadingPressure(pa, Pa), ReducedSpreadingPressure(pb, Pb), 1e-10 * ReducedSpreadingPressure(pb, Pb)) << ya;
    EXPECT_NEAR(1.0 / qT, xa / PureLoading(pa, Pa) + xb / PureLoading(pb, Pb), 1e-10 / qT) << ya;
  }
}

namespace {

// The checks of a trace continuation below y0 = kIastTraceY0 (iast.cpp) for
// a steep pure isotherm `a` mixed with a Langmuir component and an inert: the
// loading stays bounded and C1 at trace mole fractions, and the solve is exact
// IAST above y0.
void CheckTraceContinuation(IIsotherm* a) {
  constexpr double kY0 = 1e-4;  // kIastTraceY0 in iast.cpp
  auto b = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", 4.0}, {"b1", 5e-6}, {"q1", 0.0}});
  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> isos{a, b.get(), inert.get()};
  std::vector<std::string> names(3, kComp);
  const double T = 298.0, P = 1e6;
  auto solve = [&](double ya, double yb) {
    std::vector<double> q;
    EXPECT_TRUE(EvalIastMixture(isos, names, T, P, {ya, yb, 1.0 - ya - yb}, q).converged) << ya << " " << yb;
    return q;
  };

  // Bounded with b at a trace level, and smooth through y_a = 0.
  EXPECT_LT(std::abs(solve(-1e-14, 1e-12)[0]), 1e-6);
  const double h = 1e-12;
  const auto minus = solve(-h, 0.5), zero = solve(0.0, 0.5), plus = solve(h, 0.5);
  EXPECT_LT(minus[0], 0.0);
  EXPECT_EQ(zero[0], 0.0);
  const double slope_left = (zero[0] - minus[0]) / h, slope_right = (plus[0] - zero[0]) / h;
  EXPECT_NEAR(slope_left, slope_right, 1e-4 * slope_right);

  // Nothing else in the gas: a finite Henry slope.
  EXPECT_NEAR(solve(2e-16, 0.0)[0] / solve(1e-16, 0.0)[0], 2.0, 1e-4);

  // Alone in an inert: C1 at y0 and the engine isotherm above it.
  const double e = 1e-7;
  const double q_lo = solve(kY0 * (1 - e), 0.0)[0], q_0 = solve(kY0, 0.0)[0], q_hi = solve(kY0 * (1 + e), 0.0)[0];
  EXPECT_NEAR(q_lo, q_0, 1e-6 * q_0);
  EXPECT_NEAR((q_0 - q_lo) / (kY0 * e), (q_hi - q_0) / (kY0 * e), 1e-3 * (q_hi - q_0) / (kY0 * e));
  EXPECT_DOUBLE_EQ(q_hi, EvalIsotherm(a, kComp, T, P, kY0 * (1 + e)));

  // Above y0, exact IAST over the uncontinued isotherms.
  const PureIsotherm pa = PreparePureIsotherm(a, kComp, T), pb = PreparePureIsotherm(b.get(), kComp, T);
  for (double ya : {kY0 * 1.01, 1e-3, 0.1, 0.5}) {
    const double yb = 0.4;
    const auto q = solve(ya, yb);
    const double qT = q[0] + q[1], xa = q[0] / qT, xb = q[1] / qT;
    const double Pa = ya * P / xa, Pb = yb * P / xb;
    EXPECT_NEAR(ReducedSpreadingPressure(pa, Pa), ReducedSpreadingPressure(pb, Pb),
                1e-10 * ReducedSpreadingPressure(pb, Pb)) << ya;
    EXPECT_NEAR(1.0 / qT, xa / PureLoading(pa, Pa) + xb / PureLoading(pb, Pb), 1e-10 / qT) << ya;
  }
}

}  // namespace

// Dual-site Sips with a site exponent below 1: each such site is continued
// below y0 as the Sips term above.
TEST(Iast, SteepDualSiteSipsSitesAreContinuedBelowATraceMoleFraction) {
  for (const auto& [v1, v2] : std::vector<std::pair<double, double>>{{2.35, 0.9}, {1.6, 2.5}}) {
    SCOPED_TRACE(std::to_string(v1) + " " + std::to_string(v2));
    // Site exponents n = 1 / v: one or both sites steep.
    auto a = Make(IsothermType::DUAL_SITE_SIPS, {{"q_sat1", 3.0}, {"b1", 4e-5}, {"v1", v1},
                                                 {"q_sat2", 1.5}, {"b2", 2e-6}, {"v2", v2}});
    CheckTraceContinuation(a.get());
  }
}

// Freundlich with n < 1 (v > 1): a Langmuir-plus-Henry continuation below y0
// that keeps the spreading pressure at y0 exact.
TEST(Iast, SteepFreundlichTermIsContinuedBelowATraceMoleFraction) {
  for (double v : {1.05, 2.0, 3.0, 4.9}) {
    SCOPED_TRACE(v);
    auto a = Make(IsothermType::FREUNDLICH, {{"a", 1e-5}, {"v", v}});
    CheckTraceContinuation(a.get());
  }
}

// Below the floor (n < 0.2) IAST refuses a Freundlich isotherm: a throw where
// the solve resolves it, and a deck-check error.
TEST(Iast, FreundlichExponentBelowTheFloorIsRefused) {
  auto steep = Make(IsothermType::FREUNDLICH, {{"a", 1e-5}, {"v", 6.0}});
  auto ok = Make(IsothermType::FREUNDLICH, {{"a", 1e-5}, {"v", 4.0}});
  EXPECT_THROW(ResolvePureIsotherm(steep.get(), kComp), std::invalid_argument);
  EXPECT_NO_THROW(ResolvePureIsotherm(ok.get(), kComp));
  auto steep_c = Make(IsothermType::FREUNDLICH_C, {{"K_f", 1e-2}, {"n", 0.1}});
  auto ok_c = Make(IsothermType::FREUNDLICH_C, {{"K_f", 1e-2}, {"n", 0.25}});
  EXPECT_THROW(ResolvePureIsotherm(steep_c.get(), kComp), std::invalid_argument);
  EXPECT_NO_THROW(ResolvePureIsotherm(ok_c.get(), kComp));
  try {
    ResolvePureIsotherm(steep.get(), kComp);
  } catch (const std::invalid_argument& e) {
    EXPECT_NE(std::string(e.what()).find("Sips"), std::string::npos) << e.what();
  }
}

// The solve integrates the Redlich-Peterson spreading pressure from a per-
// component anchor (iast.cpp); its result must satisfy IAST with the full
// quadrature to roundoff, along a sweep that warm-starts like a cell does.
TEST(Iast, AnchoredRedlichPetersonSolveMatchesTheFullSpreadingPressure) {
  auto a = Make(IsothermType::REDLICH_PETERSON, {{"a", 1e-4}, {"b", 2e-5}, {"v", 0.9}});
  auto b = Make(IsothermType::TOTH, {{"q_sat", 4.0}, {"b", 1e-6}, {"v", 0.7}});
  auto inert = Make(IsothermType::INERT);
  const PureIsotherm isos[3] = {PreparePureIsotherm(a.get(), kComp, kT), PreparePureIsotherm(b.get(), kComp, kT),
                                PreparePureIsotherm(inert.get(), kComp, kT)};
  IastScratch scratch;
  double psi = 0.0;
  const double P = 3e5;
  for (double ya : {1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.2, 0.5, 0.8, 0.5, 0.2, 1e-3}) {
    const double y[3] = {ya, 0.6 * (1.0 - ya), 0.4 * (1.0 - ya)};
    double q[3];
    const IastResult r = SolveIast(isos, 3, P, y, q, scratch, psi);
    ASSERT_TRUE(r.converged) << ya;
    psi = r.psi;
    const double qT = q[0] + q[1], xa = q[0] / qT, xb = q[1] / qT;
    const double Pa = y[0] * P / xa, Pb = y[1] * P / xb;
    EXPECT_NEAR(ReducedSpreadingPressure(isos[0], Pa), r.psi, 1e-13 * r.psi) << ya;
    EXPECT_NEAR(ReducedSpreadingPressure(isos[1], Pb), r.psi, 1e-13 * r.psi) << ya;
    EXPECT_NEAR(1.0 / qT, xa / PureLoading(isos[0], Pa) + xb / PureLoading(isos[1], Pb), 1e-13 / qT) << ya;
  }
}

// The integrator's decaying front toes reach subnormal mole fractions (5e-321
// in the Streb 2021 decks), where the spreading pressure and its inverse
// underflow. Such values take the dilute limit instead of failing the solve.
TEST(Iast, VanishingMoleFractionsTakeTheDiluteLimit) {
  // Single-site Langmuir with no heat term: q = m1 b1 P / (1 + b1 P).
  auto a = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", 4.0}, {"b1", 2e-5}, {"q1", 0.0}});
  auto b = Make(IsothermType::SINGLE_SITE_LANGMUIR_P, {{"m1", 4.0}, {"b1", 5e-6}, {"q1", 0.0}});
  auto inert = Make(IsothermType::INERT);
  std::vector<IIsotherm*> isos{a.get(), b.get(), inert.get()};
  std::vector<std::string> names(3, kComp);
  const double P = 1e6, tiny = 4.925834489037228e-321;
  std::vector<double> q;
  ASSERT_TRUE(EvalIastMixture(isos, names, kT, P, {tiny, tiny, 1.0}, q).converged);
  EXPECT_TRUE(std::isfinite(q[0]) && std::isfinite(q[1]));
  EXPECT_GE(q[0], 0.0);
  ASSERT_TRUE(EvalIastMixture(isos, names, kT, P, {tiny, 0.3, 0.7}, q).converged);
  EXPECT_TRUE(std::isfinite(q[0]));
  // Equal capacities: IAST is extended Langmuir, q_b = m b P y / (1 + b P y).
  EXPECT_NEAR(q[1], 4.0 * 5e-6 * P * 0.3 / (1.0 + 5e-6 * P * 0.3), 1e-12);
}

// ---- the deck -----------------------------------------------------------------------

namespace {

// A one-step CO2/N2 breakthrough on a single-site Langmuir adsorbent: the
// caller chooses the isotherm kind and the mixing rule.
struct Breakthrough {
  Simulation sim;
  AdsorbentID ads = 0;
};

void BuildBreakthrough(Breakthrough& b, const std::string& isotherm_kind, const std::string& mixing_rule,
                       const std::string& coefficient = "constant") {
  UserData& d = b.sim.Data();
  build::AddComponent(d, "CarbonDioxide");
  build::AddComponent(d, "Nitrogen");
  b.ads = build::AddAdsorbent(d, "13X");
  build::SetIsotherm(d, b.ads, isotherm_kind, {"CarbonDioxide", "Nitrogen"});
  build::SetMixingRule(d, b.ads, mixing_rule);
  build::SetRateModel(d, b.ads, "CarbonDioxide", "ldf", coefficient);
  build::SetRateModel(d, b.ads, "Nitrogen", "ldf", coefficient);
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "13X");
  build::SetLayerComposition(d, layer, {{b.ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  build::AddStream(d, feed, "bottom", "Feed inlet", "velocity", "constant");
  build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  b.sim.RefreshParameters();

  // Equal capacities (IAST over Langmuir == extended Langmuir), small enough
  // that CO2 breaks through the 0.1 m bed after about 90 s of the 150 s feed.
  const double m = 1.0;
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.032"},
      {"wall.thickness", "0.0031"},
      {"adsorbent[13X].solid_density", "1138"},
      {"adsorbent[13X].heat_capacity", "900"},
      {"adsorbent[13X].thermal_conductivity", "0.63"},
      {"adsorbent[13X].particle_void_fraction", "0.35"},
      {"adsorbent[13X].isotherm[CarbonDioxide].m1", std::to_string(m)},
      {"adsorbent[13X].isotherm[CarbonDioxide].b1", "2e-9"},
      {"adsorbent[13X].isotherm[CarbonDioxide].q1", "25000"},
      {"adsorbent[13X].isotherm[Nitrogen].m1", std::to_string(m)},
      {"adsorbent[13X].isotherm[Nitrogen].b1", "3e-10"},
      {"adsorbent[13X].isotherm[Nitrogen].q1", "15000"},
      {"adsorbent[13X].heat_of_adsorption[CarbonDioxide]", "30000"},
      {"adsorbent[13X].heat_of_adsorption[Nitrogen]", "15000"},
      {"layer[13X].length", "0.1"},
      {"layer[13X].cells", "15"},
      {"layer[13X].bed_void_fraction", "0.41"},
      {"layer[13X].particle_diameter", "0.0015"},
      {"layer[13X].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", "298"},
      {"initial.y[Nitrogen]", "1"},
      {"initial.y[CarbonDioxide]", "0"},
      {"step[Feed].time", "150"},
      {"step[Feed].bottom[Feed inlet].velocity", "0.05"},
      {"step[Feed].bottom[Feed inlet].temperature", "298"},
      {"step[Feed].bottom[Feed inlet].y[CarbonDioxide]", "0.15"},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", "0.85"},
      {"step[Feed].top.pressure", "1e5"},
  };
  for (const auto& [path, text] : values) b.sim.SetParameterText(path, text);
  if (coefficient == "constant") {
    b.sim.SetParameterText("adsorbent[13X].kinetics[CarbonDioxide].k", "0.3");
    b.sim.SetParameterText("adsorbent[13X].kinetics[Nitrogen].k", "0.5");
  } else {
    for (const char* c : {"CarbonDioxide", "Nitrogen"}) {
      b.sim.SetParameterText(std::string("adsorbent[13X].kinetics[") + c + "].tortuosity", "3");
      b.sim.SetParameterText(std::string("adsorbent[13X].kinetics[") + c + "].macropore_void_fraction", "0.35");
    }
  }
}

// Outlet curves of two runs compared at the log times both runs share (the
// solver logs at fixed output times as well as at its own steps). Two runs of
// different code paths take slightly different steps, so interpolating one
// run's curve at the other's step times would measure interpolation error
// across the steep breakthrough front, not the difference between the runs.
// Returns the largest difference relative to the largest value, over mole
// fractions and loadings of both components; `shared` gets the number of
// common times of the last series compared.
double MaxRelativeDifference(const Simulation& a_sim, const Simulation& b_sim, size_t& shared) {
  double worst = 0.0;
  for (const char* variable : {"mole_fraction", "adsorbed_concentration"}) {
    for (const char* component : {"CarbonDioxide", "Nitrogen"}) {
      const TimeSeries a = a_sim.Series(variable, component, SeriesLocation::Top);
      const TimeSeries b = b_sim.Series(variable, component, SeriesLocation::Top);
      double max_diff = 0.0, max_val = 0.0;
      shared = 0;
      for (size_t i = 0; i < a.time.size(); ++i) {
        max_val = std::max(max_val, std::abs(a.values[i]));
        const auto it = std::lower_bound(b.time.begin(), b.time.end(), a.time[i]);
        if (it == b.time.end() || *it != a.time[i]) continue;
        ++shared;
        max_diff = std::max(max_diff, std::abs(a.values[i] - b.values[static_cast<size_t>(it - b.time.begin())]));
      }
      if (max_val > 0.0) worst = std::max(worst, max_diff / max_val);
    }
  }
  return worst;
}

}  // namespace

TEST(IastDeck, MixingRuleIsARegistryParameterAndSurvivesSaveAndLoad) {
  Breakthrough b;
  BuildBreakthrough(b, "single_site_langmuir_p", "none");
  EXPECT_EQ(b.sim.GetParameter("adsorbent[13X].mixing_rule"), 0.0);
  EXPECT_EQ(b.sim.Data().adsorbent_directory.Get(b.ads).adsorption_source_.mixing_rule_, MixingRule::None);
  b.sim.SetParameterText("adsorbent[13X].mixing_rule", "iast");
  EXPECT_EQ(b.sim.GetParameter("adsorbent[13X].mixing_rule"), 1.0);
  EXPECT_EQ(b.sim.Data().adsorbent_directory.Get(b.ads).adsorption_source_.mixing_rule_, MixingRule::IAST);
  EXPECT_THROW(b.sim.SetParameterText("adsorbent[13X].mixing_rule", "rast"), std::exception);
  EXPECT_THROW(build::SetMixingRule(b.sim.Data(), b.ads, "rast"), std::invalid_argument);
  EXPECT_EQ(build::MixingRuleKinds(), (std::vector<std::string>{"none", "iast"}));

  // Save / load round trip through cereal's JSON archive, and an archive from
  // before the mixing rule existed (AdsorptionSource version 0) loads as None.
  std::ostringstream oss;
  {
    cereal::JSONOutputArchive ar(oss);
    ar(b.sim.Data());
  }
  const std::string json = oss.str();
  EXPECT_NE(json.find("\"Mixing_Rule\": 1"), std::string::npos);
  UserData loaded;
  ASSERT_NO_THROW(LoadDeckFlexible(loaded, json));
  EXPECT_EQ(loaded.adsorbent_directory.Get(b.ads).adsorption_source_.mixing_rule_, MixingRule::IAST);

  std::string old = json;
  const std::string version_line = "\"cereal_class_version\": 2,";
  const auto source = old.find("\"Adsorption_Source\"");
  ASSERT_NE(source, std::string::npos);
  const auto version = old.find(version_line, source);
  ASSERT_NE(version, std::string::npos);
  old.replace(version, version_line.size(), "\"cereal_class_version\": 0,");
  const auto rule = old.find("\"Mixing_Rule\": 1");
  ASSERT_NE(rule, std::string::npos);
  const auto rule_start = old.rfind(',', rule);  // the comma that ends the previous field
  old.erase(rule_start, rule + std::string("\"Mixing_Rule\": 1").size() - rule_start);
  UserData from_old;
  ASSERT_NO_THROW(LoadDeckFlexible(from_old, old));
  EXPECT_EQ(from_old.adsorbent_directory.Get(b.ads).adsorption_source_.mixing_rule_, MixingRule::None);
}

TEST(IastDeck, OldDecksLoadWithTheNoneMixingRule) {
  const auto decks = std::filesystem::current_path() / ".." / "examples" / "decks";
  UserData d;
  ASSERT_NO_THROW(LoadFromJson(d, (decks / "Perez2019_A.json").string()));
  for (const auto& [id, ads] : d.adsorbent_directory.GetAll())
    EXPECT_EQ(ads.adsorption_source_.mixing_rule_, MixingRule::None) << ads.name_;
}

TEST(IastDeck, WarnsWhenIastIsCombinedWithACompetitiveKind) {
  Breakthrough b;
  BuildBreakthrough(b, "extended_single_site_langmuir_p", "iast");
  const auto& d = b.sim.Data();
  const auto warnings = MixingRuleWarnings(d.adsorbent_directory, d.fluid);
  ASSERT_EQ(warnings.size(), 1u);
  EXPECT_NE(warnings[0].find("13X"), std::string::npos);
  EXPECT_NE(warnings[0].find("extended_single_site_langmuir_p"), std::string::npos);
  EXPECT_NE(warnings[0].find("CarbonDioxide, Nitrogen"), std::string::npos);
  EXPECT_NE(warnings[0].find("use 'Single Site Langmuir' (single_site_langmuir_p)"), std::string::npos);

  Breakthrough plain;
  BuildBreakthrough(plain, "single_site_langmuir_p", "iast");
  EXPECT_TRUE(MixingRuleWarnings(plain.sim.Data().adsorbent_directory, plain.sim.Data().fluid).empty());
  Breakthrough none;
  BuildBreakthrough(none, "extended_single_site_langmuir_p", "none");
  EXPECT_TRUE(MixingRuleWarnings(none.sim.Data().adsorbent_directory, none.sim.Data().fluid).empty());
}

TEST(IastDeck, CheckRejectsAFreundlichExponentBelowTheFloor) {
  for (const auto& [v, rejected] : std::vector<std::pair<double, bool>>{{6.0, true}, {2.0, false}}) {
    Breakthrough b;
    BuildBreakthrough(b, "single_site_langmuir_p", "iast");
    build::SetIsotherm(b.sim.Data(), b.ads, "freundlich", {"CarbonDioxide", "Nitrogen"});
    b.sim.RefreshParameters();
    for (const std::string comp : {"CarbonDioxide", "Nitrogen"}) {
      b.sim.SetParameter("adsorbent[13X].isotherm[" + comp + "].a", 1e-5);
      b.sim.SetParameter("adsorbent[13X].isotherm[" + comp + "].v", v);
    }
    std::string error;
    const bool ok = b.sim.Check(error);
    EXPECT_EQ(ok, !rejected) << v << ": " << error;
    EXPECT_EQ(error.find("below 0.2") != std::string::npos, rejected) << error;
    if (rejected) EXPECT_NE(error.find("IAST mixing rule"), std::string::npos) << error;
  }
}

// The end-to-end check: with equal saturation capacities IAST over Langmuir is
// the extended Langmuir model, so the two breakthrough runs give the same
// outlet curves (the IAST path solves what the other writes in closed form).
TEST(IastDeck, BreakthroughUnderIastReproducesExtendedLangmuirWithEqualCapacities) {
  Breakthrough extended, iast;
  BuildBreakthrough(extended, "extended_single_site_langmuir_p", "none");
  BuildBreakthrough(iast, "single_site_langmuir_p", "iast");
  std::string error;
  ASSERT_TRUE(extended.sim.Check(error)) << error;
  ASSERT_TRUE(iast.sim.Check(error)) << error;

  RunOptions options;
  options.cycles = 1;
  const RunResult re = extended.sim.Run(options);
  ASSERT_TRUE(re.Ok()) << re.message;
  const RunResult ri = iast.sim.Run(options);
  ASSERT_TRUE(ri.Ok()) << ri.message;

  // The IAST loadings are smooth (including through zero mole fraction ahead
  // of the front), so the integrator takes the same path: a residual with a
  // kink or solver noise would show up here as many more steps.
  EXPECT_LE(ri.stats.num_steps, re.stats.num_steps * 11 / 10 + 5);
  // Agreement to the integration tolerance at the shared output times (8e-7
  // measured at the default relative tolerance of 1e-6, shrinking as it is
  // tightened); the bound leaves a margin for platform differences and is
  // still well below a real modelling difference (see the capacity test).
  size_t shared = 0;
  EXPECT_LT(MaxRelativeDifference(extended.sim, iast.sim, shared), 1e-5);
  EXPECT_GE(shared, 20u);
  EXPECT_GT(extended.sim.Series("adsorbed_concentration", "CarbonDioxide", SeriesLocation::Top).values.back(), 0.1);

  // A rerun of the same simulation starts its IAST iterations cold and
  // reproduces the first run exactly (the warm-start state is per run).
  const std::vector<double> first = iast.sim.Series("mole_fraction", "CarbonDioxide", SeriesLocation::Top).values;
  const RunResult again = iast.sim.Run(options);
  ASSERT_TRUE(again.Ok()) << again.message;
  EXPECT_EQ(iast.sim.Series("mole_fraction", "CarbonDioxide", SeriesLocation::Top).values, first);
}

// The capacity-factor macropore coefficient evaluates q* itself. Under IAST
// it must take the IAST mixture loading, not the component's own isotherm on
// its own: with equal capacities IAST is extended Langmuir, so the two runs
// agree only if the coefficient sees the competitive loading in both.
TEST(IastDeck, CapacityFactorCoefficientUsesTheIastLoading) {
  Breakthrough extended, iast;
  BuildBreakthrough(extended, "extended_single_site_langmuir_p", "none", "macropore_capacity");
  BuildBreakthrough(iast, "single_site_langmuir_p", "iast", "macropore_capacity");
  // Strong competition (N2's affinity a hundredfold up: b P is about 1 for each
  // component in the feed), so the competitive and pure CO2 loadings differ by
  // a factor of about two and a coefficient that used the pure one would show.
  // 6 mm particles make the macropore coefficient 16 times smaller than with
  // 1.5 mm, so the uptake is rate-limited and the coefficient shapes the front.
  for (Breakthrough* b : {&extended, &iast}) {
    b->sim.SetParameterText("adsorbent[13X].isotherm[Nitrogen].b1", "3e-8");
    b->sim.SetParameterText("layer[13X].particle_diameter", "0.006");
  }
  RunOptions options;
  options.cycles = 1;
  const RunResult re = extended.sim.Run(options);
  ASSERT_TRUE(re.Ok()) << re.message;
  const RunResult ri = iast.sim.Run(options);
  ASSERT_TRUE(ri.Ok()) << ri.message;
  size_t shared = 0;
  // 1.4e-6 with the fix; 5e-2 when the coefficient takes the pure loading.
  EXPECT_LT(MaxRelativeDifference(extended.sim, iast.sim, shared), 1e-5);
  EXPECT_GE(shared, 20u);
  EXPECT_GT(extended.sim.Series("adsorbed_concentration", "CarbonDioxide", SeriesLocation::Top).values.back(), 0.1);
}

}  // namespace adsim
