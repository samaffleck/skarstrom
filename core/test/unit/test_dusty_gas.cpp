/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Dusty-gas model kernel (adsim/equations/dusty_gas.h): the single-component
// limit, Bosanquet with Blanc's law at trace, the equimolar and non-equimolar
// Maxwell-Stefan limits, Graham's law, the gradient <-> flux round trip, the
// isobaric limit, the flux-ratio reduction and its sum rules.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/dusty_gas.h"
#include "adsim/math/constants.h"

namespace {

  using namespace adsim::dusty_gas;
  constexpr double kR = adsim::constants::kIdealGasConstant;

  // Owns the arrays a Mixture points to.
  struct Fixture {
    std::vector<double> y, D, DK;
    Mixture m{};
    Fixture(int n, double P, double T, double mu, double B0) : y(n), D(n * n, 1.0), DK(n, 1.0) {
      m = Mixture{n, y.data(), P, T, mu, D.data(), DK.data(), B0};
    }
    void SetD(int i, int j, double v) { D[i * m.n + j] = D[j * m.n + i] = v; }
  };

  double D_eff(const Mixture& m, const std::vector<double>& alpha, int a = 0) {
    std::vector<double> H(m.n);
    double G;
    FluxRatioCoefficients(m, alpha.data(), H.data(), &G);
    return 1.0 / H[a];
  }

  TEST(DustyGas, KnudsenDiffusivityFormula) {
    const double r = 5e-9, T = 573.0, M = 0.044;
    EXPECT_NEAR(KnudsenDiffusivity(r, T, M), (2.0 / 3.0) * r * std::sqrt(8.0 * kR * T / (adsim::constants::kPI * M)), 1e-18);
  }

  TEST(DustyGas, SingleComponentKnudsenPlusViscous) {
    Fixture f(1, 2e5, 400.0, 1.8e-5, 3e-16);
    f.y[0] = 1.0;
    f.DK[0] = 4e-6;
    EXPECT_NEAR(D_eff(f.m, {1.0}) / (f.DK[0] + f.m.B0 * f.m.P / f.m.mu), 1.0, 1e-12);
    // And the flux form: N = -(DK + B0 P / mu) grad P / RT.
    double gp = -1.0e4, N;
    FluxesFromGradients(f.m, &gp, gp, &N);
    EXPECT_NEAR(N, -(f.DK[0] + f.m.B0 * f.m.P / f.m.mu) * gp / (kR * f.m.T), 1e-12 * std::abs(N));
  }

  TEST(DustyGas, TraceLimitIsBosanquetWithBlanc) {
    Fixture f(3, 5e5, 573.0, 2e-5, 1e-15);
    const double yA = 1e-9;
    f.y = {yA, 0.6, 1.0 - 0.6 - yA};
    f.DK = {3e-6, 7e-6, 9e-6};
    f.SetD(0, 1, 2e-6);
    f.SetD(0, 2, 3e-6);
    f.SetD(1, 2, 4e-6);
    std::vector<double> alpha = {1.0, 0.7, -0.4}, H(3);
    double G;
    FluxRatioCoefficients(f.m, alpha.data(), H.data(), &G);
    const double bosanquet = 1.0 / f.DK[0] + f.y[1] / f.D[1] + f.y[2] / f.D[2];
    // F_A -> Bosanquet; alpha_j y_A / D_Aj vanishes with y_A.
    EXPECT_NEAR(H[0] / bosanquet, 1.0, 1e-8);
    const double beta_term = f.y[0] * f.m.B0 * f.m.P / (f.m.mu * f.DK[0]) * G;
    EXPECT_LT(std::abs(beta_term), 1e-8 * H[0]);
  }

  TEST(DustyGas, EquimolarEqualDNoKnudsenGivesD) {
    Fixture f(3, 3e5, 500.0, 2e-5, 0.0);
    f.y = {0.2, 0.5, 0.3};
    f.DK = {1e30, 1e30, 1e30};
    const double D = 2.5e-5;
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j)
        f.SetD(i, j, D);
    std::vector<double> alpha = {1.0, -0.3, -0.7}, H(3); // sum alpha = 0
    double G;
    FluxRatioCoefficients(f.m, alpha.data(), H.data(), &G);
    for (int i = 0; i < 3; ++i)
      EXPECT_NEAR(H[i] * D, alpha[i], 1e-12);
    EXPECT_NEAR(1.0 / H[0], D, 1e-12 * D);
    EXPECT_NEAR(H[1] / H[0], alpha[1], 1e-12);
    EXPECT_NEAR(H[2] / H[0], alpha[2], 1e-12);
  }

  TEST(DustyGas, NonEquimolarEqualDNoKnudsen) {
    Fixture f(3, 3e5, 500.0, 2e-5, 0.0);
    f.y = {0.2, 0.5, 0.3};
    f.DK = {1e30, 1e30, 1e30};
    const double D = 2.5e-5;
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j)
        f.SetD(i, j, D);
    std::vector<double> alpha = {1.0, 4.0, -2.0}; // sum alpha = 3
    EXPECT_NEAR(D_eff(f.m, alpha) / (D / (1.0 - f.y[0] * 3.0)), 1.0, 1e-12);
  }

  TEST(DustyGas, GrahamsLaw) {
    const double MA = 0.044, MB = 0.002;
    Fixture f(2, 1e5, 300.0, 1e-5, 0.0);
    f.y = {0.35, 0.65};
    f.DK = {1e-6 / std::sqrt(MA), 1e-6 / std::sqrt(MB)};
    f.SetD(0, 1, 6e-6);
    // grad P = 0: grad p_A = -grad p_B.
    const double gp[2] = {-120.0, 120.0};
    double N[2];
    FluxesFromGradients(f.m, gp, 0.0, N);
    EXPECT_NEAR(N[0] / N[1], -std::sqrt(MB / MA), 1e-12);
  }

  TEST(DustyGas, RoundTripFluxesGradients) {
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int trial = 0; trial < 50; ++trial) {
      const int n = 2 + trial % 5;
      Fixture f(n, 1e5 * (0.5 + 5 * u(rng)), 300.0 + 400 * u(rng), 1e-5 * (0.5 + u(rng)), 1e-16 * (0.1 + 10 * u(rng)));
      double s = 0;
      for (int i = 0; i < n; ++i)
        s += f.y[i] = 0.05 + u(rng);
      for (int i = 0; i < n; ++i) {
        f.y[i] /= s;
        f.DK[i] = 1e-6 * (0.2 + 5 * u(rng));
        for (int j = i + 1; j < n; ++j)
          f.SetD(i, j, 1e-6 * (0.2 + 20 * u(rng)));
      }
      std::vector<double> N(n), gp(n), N2(n);
      for (int i = 0; i < n; ++i)
        N[i] = 0.1 * (u(rng) - 0.5);
      const double gP = GradientsFromFluxes(f.m, N.data(), gp.data());
      double sum = 0;
      for (double g : gp)
        sum += g;
      EXPECT_NEAR(sum, gP, 1e-10 * (std::abs(gP) + 1e-30)); // sum_i grad p_i = grad P
      FluxesFromGradients(f.m, gp.data(), gP, N2.data());
      double scale = 0;
      for (double v : N)
        scale = std::max(scale, std::abs(v));
      for (int i = 0; i < n; ++i)
        EXPECT_NEAR(N2[i], N[i], 1e-10 * scale) << "trial " << trial << " i " << i;
    }
  }

  TEST(DustyGas, IsobaricLargeB0EqualsNegativeB0) {
    const int n = 3;
    Fixture a(n, 4e5, 450.0, 2e-5, 1e30), b(n, 4e5, 450.0, 2e-5, -1.0);
    for (Fixture* f : {&a, &b}) {
      f->y = {0.3, 0.5, 0.2};
      f->DK = {3e-6, 5e-6, 8e-6};
      f->SetD(0, 1, 2e-6);
      f->SetD(0, 2, 4e-6);
      f->SetD(1, 2, 3e-6);
    }
    const double N[3] = {0.02, -0.01, 0.005};
    double ga[3], gb[3];
    const double Pa = GradientsFromFluxes(a.m, N, ga);
    const double Pb = GradientsFromFluxes(b.m, N, gb);
    EXPECT_EQ(Pb, 0.0);
    EXPECT_LT(std::abs(Pa), 1e-20 * std::abs(ga[0]));
    for (int i = 0; i < n; ++i)
      EXPECT_NEAR(ga[i], gb[i], 1e-8 * std::abs(gb[i]));
    // Isobaric: sum of the partial-pressure gradients vanishes.
    EXPECT_NEAR(gb[0] + gb[1] + gb[2], 0.0, 1e-10 * std::abs(gb[0]));
    // FluxesFromGradients requires gradP = 0 there.
    double Nout[3];
    EXPECT_THROW(FluxesFromGradients(b.m, gb, 1.0, Nout), std::invalid_argument);
    FluxesFromGradients(b.m, gb, 0.0, Nout);
  }

  TEST(DustyGas, FluxRatioMatchesGradientsFromFluxes) {
    for (double B0 : {2e-15, -1.0}) {
      Fixture f(3, 5e5, 573.0, 2e-5, B0);
      f.y = {0.2, 0.7, 0.1};
      f.DK = {3e-6, 7e-6, 9e-6};
      f.SetD(0, 1, 2e-6);
      f.SetD(0, 2, 3e-6);
      f.SetD(1, 2, 4e-6);
      const double alpha[3] = {1.0, 4.0, -2.0}, NA = 0.013;
      double N[3] = {alpha[0] * NA, alpha[1] * NA, alpha[2] * NA}, gp[3], H[3], G;
      const double gP = GradientsFromFluxes(f.m, N, gp);
      FluxRatioCoefficients(f.m, alpha, H, &G);
      const double mRTNA = -kR * f.m.T * NA;
      EXPECT_NEAR(gP, mRTNA * G, 1e-12 * std::abs(gP) + 1e-300);
      for (int i = 0; i < 3; ++i)
        EXPECT_NEAR(gp[i], mRTNA * H[i], 1e-12 * std::abs(gp[i]));
    }
  }

  TEST(DustyGas, SumRules) {
    for (double B0 : {2e-15, -1.0}) {
      Fixture f(4, 5e5, 573.0, 2e-5, B0);
      f.y = {0.2, 0.5, 0.2, 0.1};
      f.DK = {3e-6, 7e-6, 9e-6, 5e-6};
      f.SetD(0, 1, 2e-6);
      f.SetD(0, 2, 3e-6);
      f.SetD(0, 3, 5e-6);
      f.SetD(1, 2, 4e-6);
      f.SetD(1, 3, 1.5e-6);
      f.SetD(2, 3, 6e-6);
      const double alpha[4] = {1.0, 4.0, -1.0, -2.0};
      double H[4], G;
      FluxRatioCoefficients(f.m, alpha, H, &G);
      const double sum = H[0] + H[1] + H[2] + H[3];
      if (B0 < 0) {
        EXPECT_EQ(G, 0.0);
        EXPECT_NEAR(sum, 0.0, 1e-12 * std::abs(H[0]));
      } else {
        EXPECT_NEAR(sum, G, 1e-12 * std::abs(G));
      }
    }
  }

  TEST(DustyGas, InputValidation) {
    Fixture f(2, 1e5, 300.0, 1e-5, 1e-15);
    f.y = {0.5, 0.5};
    f.SetD(0, 1, 1e-5);
    double N[2] = {1, 1}, gp[2];
    EXPECT_NO_THROW(GradientsFromFluxes(f.m, N, gp));
    f.y[0] = -0.1;
    EXPECT_THROW(GradientsFromFluxes(f.m, N, gp), std::invalid_argument);
    f.y[0] = 0.5;
    f.DK[1] = 0.0;
    EXPECT_THROW(GradientsFromFluxes(f.m, N, gp), std::invalid_argument);
    f.DK[1] = 1.0;
    f.m.mu = 0.0; // fine only when isobaric
    EXPECT_THROW(GradientsFromFluxes(f.m, N, gp), std::invalid_argument);
    f.m.B0 = -1.0;
    EXPECT_NO_THROW(GradientsFromFluxes(f.m, N, gp));
    f.m.n = 0;
    EXPECT_THROW(GradientsFromFluxes(f.m, N, gp), std::invalid_argument);
  }

  // Numeric anchor (printed, not asserted tightly): CO2 + 4 H2 -> CH4 + 2 H2O, key CO2,
  // 573 K, 5 bar, y_CO2 0.2, y_H2 0.8, products absent at the surface. Bare D_eff,A (no
  // eps/tau) is ~41e-6 m^2/s with the Wilke diffusivity and ~17e-6 m^2/s with the DGM
  // in the molecular limit.
  TEST(DustyGas, MethanationAnchor) {
    const double T = 573.0, P = 5e5;
    const double M[4] = {44.01, 2.016, 16.04, 18.015};     // CO2 H2 CH4 H2O [g/mol]
    const double V[4] = {26.9, 6.12, 25.14, 13.1};         // Fuller diffusion volumes
    Fixture f(4, P, T, 2e-5, -1.0);
    const double eps = 1e-12;
    f.y = {0.2, 0.8 - eps, eps / 2, eps / 2};
    for (int i = 0; i < 4; ++i) {
      f.DK[i] = 1e30;
      for (int j = i + 1; j < 4; ++j) {
        const double d = 1e-3 * std::pow(T, 1.75) * std::sqrt(1.0 / M[i] + 1.0 / M[j]) /
                         ((P / 101325.0) * std::pow(std::cbrt(V[i]) + std::cbrt(V[j]), 2.0)); // cm^2/s
        f.SetD(i, j, d * 1e-4);
      }
    }
    const std::vector<double> alpha = {1.0, 4.0, -1.0, -2.0};
    const double dgm = D_eff(f.m, alpha);
    // Wilke: D_A,m = (1 - y_A) / sum_{j != A} y_j / D_Aj  (y renormalised on the others).
    double s = 0;
    for (int j = 1; j < 4; ++j)
      s += f.y[j] / f.D[j];
    const double wilke = (1.0 - f.y[0]) / s;
    std::printf("[anchor] D_eff,A DGM = %.3g m2/s, Wilke = %.3g m2/s\n", dgm, wilke);
    EXPECT_GT(dgm, 5e-6);
    EXPECT_LT(dgm, 40e-6);
    EXPECT_GT(wilke, dgm);
  }

} // namespace
