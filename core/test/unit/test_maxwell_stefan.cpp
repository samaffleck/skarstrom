/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The Maxwell-Stefan matrices of adsim/equations/maxwell_stefan.h: the
// generalised Fick matrix, the dispersion form as a matrix function, and the
// face matrix of two cells.

#include <gtest/gtest.h>

#include "adsim/equations/maxwell_stefan.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace adsim {

  namespace {

    // Binary diffusivities at 298 K, 1 bar [m2/s] of H2, N2, CO2, CH4 (the
    // order of the matrix), of the order of the measured values.
    const std::vector<double> kD4 = {
      0.0,     7.9e-5,  6.5e-5,  7.3e-5,
      7.9e-5,  0.0,     1.67e-5, 2.2e-5,
      6.5e-5,  1.67e-5, 0.0,     1.7e-5,
      7.3e-5,  2.2e-5,  1.7e-5,  0.0,
    };

    // The sub-matrix of kD4 for the components `idx`, in that order.
    std::vector<double> Pick(const std::vector<int>& idx) {
      const int n = static_cast<int>(idx.size());
      std::vector<double> d(static_cast<size_t>(n) * n, 0.0);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) d[i * n + j] = kD4[idx[i] * 4 + idx[j]];
      return d;
    }

    // All n fluxes J = -[D] g (c = 1) with the last component the reference.
    std::vector<double> Fluxes(const std::vector<double>& y, const std::vector<double>& d, const std::vector<double>& g) {
      const int n = static_cast<int>(y.size());
      const int m = n - 1;
      std::vector<double> D(static_cast<size_t>(m) * m);
      MaxwellStefanFickMatrix(y.data(), d.data(), n, D.data());
      std::vector<double> J(n, 0.0);
      for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) J[i] -= D[i * m + j] * g[j];
        J[m] -= J[i];
      }
      return J;
    }

  } // namespace

  // Binary: [D] = D_12, whatever the composition.
  TEST(MaxwellStefan, BinaryIsTheBinaryDiffusivity) {
    const std::vector<double> d = Pick({0, 2});
    for (double y1 : {0.0, 0.3, 1.0}) {
      const std::vector<double> y = {y1, 1.0 - y1};
      double D = 0.0;
      MaxwellStefanFickMatrix(y.data(), d.data(), 2, &D);
      EXPECT_NEAR(D, 6.5e-5, 1e-18) << "y1 = " << y1;
    }
  }

  // Equal binary diffusivities: [D] = D I.
  TEST(MaxwellStefan, EqualDiffusivitiesGiveADiagonalMatrix) {
    const int n = 4;
    std::vector<double> d(n * n, 3e-5);
    const std::vector<double> y = {0.1, 0.2, 0.3, 0.4};
    std::vector<double> D(9);
    MaxwellStefanFickMatrix(y.data(), d.data(), n, D.data());
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) EXPECT_NEAR(D[i * 3 + j], i == j ? 3e-5 : 0.0, 1e-18);
  }

  // The fluxes satisfy every Maxwell-Stefan relation, the reference
  // component's included, and sum to zero.
  TEST(MaxwellStefan, FluxesSatisfyTheMaxwellStefanRelations) {
    const std::vector<std::vector<int>> mixtures = {{0, 1, 2}, {0, 1, 2, 3}, {2, 0, 3}};
    for (const auto& idx : mixtures) {
      const int n = static_cast<int>(idx.size());
      const std::vector<double> d = Pick(idx);
      std::vector<double> y(n), g(n);
      double ys = 0.0, gs = 0.0;
      for (int i = 0; i < n; ++i) {
        y[i] = 0.15 + 0.1 * i;
        g[i] = std::sin(1.0 + 2.0 * i);
        ys += y[i];
        gs += g[i];
      }
      for (int i = 0; i < n; ++i) {
        y[i] /= ys;
        g[i] -= gs / n;  // sum g = 0
      }
      const std::vector<double> J = Fluxes(y, d, g);
      double scale = 0.0, worst = 0.0, net = 0.0;
      for (int i = 0; i < n; ++i) {
        double rhs = 0.0;
        for (int j = 0; j < n; ++j)
          if (j != i) rhs += (y[j] * J[i] - y[i] * J[j]) / d[i * n + j];
        worst = std::max(worst, std::abs(-g[i] - rhs));
        scale = std::max(scale, std::abs(g[i]));
        net += J[i];
      }
      EXPECT_LT(worst, 1e-12 * scale) << n << " components";
      EXPECT_LT(std::abs(net), 1e-18) << n << " components";
    }
  }

  // The fluxes do not depend on which component is the reference.
  TEST(MaxwellStefan, FluxesDoNotDependOnTheReferenceComponent) {
    const std::vector<double> y = {0.35, 0.25, 0.3, 0.1};
    const std::vector<double> g = {0.4, -0.1, -0.5, 0.2};
    const std::vector<double> J = Fluxes(y, Pick({0, 1, 2, 3}), g);
    std::vector<int> perm = {0, 1, 2, 3};
    while (std::next_permutation(perm.begin(), perm.end())) {
      std::vector<double> yp(4), gp(4);
      for (int i = 0; i < 4; ++i) {
        yp[i] = y[perm[i]];
        gp[i] = g[perm[i]];
      }
      const std::vector<double> Jp = Fluxes(yp, Pick(perm), gp);
      for (int i = 0; i < 4; ++i) EXPECT_NEAR(Jp[i], J[perm[i]], 1e-12 * 5e-5);
    }
  }

  // Trace component i: D_ii is Blanc's law and the rest of row i vanishes.
  TEST(MaxwellStefan, TraceComponentFollowsBlancsLaw) {
    const std::vector<double> d = Pick({0, 1, 2});
    const std::vector<double> y = {0.0, 0.6, 0.4};
    std::vector<double> D(4);
    MaxwellStefanFickMatrix(y.data(), d.data(), 3, D.data());
    const double blanc = 1.0 / (0.6 / d[0 * 3 + 1] + 0.4 / d[0 * 3 + 2]);
    EXPECT_NEAR(D[0], blanc, 1e-12 * blanc);
    EXPECT_NEAR(D[1], 0.0, 1e-20);
  }

  // A pure component's cell keeps a regular matrix.
  TEST(MaxwellStefan, PureCellsAreRegular) {
    const std::vector<double> d = Pick({0, 1, 2});
    for (int pure = 0; pure < 3; ++pure) {
      std::vector<double> y(3, 0.0);
      y[pure] = 1.0;
      std::vector<double> D(4);
      MaxwellStefanFickMatrix(y.data(), d.data(), 3, D.data());
      for (double v : D) EXPECT_TRUE(std::isfinite(v));
      EXPECT_GT(D[0] * D[3] - D[1] * D[2], 0.0) << "pure " << pure;
    }
  }

  // The form as a matrix function. Scalar: the scalar form. Matrix: the
  // affine part is alpha D + beta I, and the blending term solves
  // (K - alpha D - beta I)(delta I + epsilon D) = gamma I.
  TEST(MaxwellStefan, DispersionMatrixIsTheFormOfTheMatrix) {
    DispersionForm f;
    f.alpha = 0.73;
    f.beta = 1e-6;
    f.gamma = 0.5 * 4e-6 * 4e-6;
    f.delta = 4e-6;
    f.epsilon = 9.49;
    const double d = 2.3e-5;
    double k = 0.0;
    DispersionMatrix(f, &d, 1, &k);
    EXPECT_NEAR(k, f.Scalar(d), 1e-15 * k);
    EXPECT_NEAR(f.Scalar(d), 0.73 * d + 1e-6 + 0.5 * 4e-6 * 4e-6 / (4e-6 + 9.49 * d), 1e-20);

    const std::vector<double> y = {0.3, 0.4, 0.3};
    std::vector<double> D(4), K(4);
    MaxwellStefanFickMatrix(y.data(), Pick({0, 1, 2}).data(), 3, D.data());
    DispersionMatrix(f, D.data(), 2, K.data());
    double worst = 0.0;
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j) {
        double p = 0.0;
        for (int l = 0; l < 2; ++l) {
          const double r = K[i * 2 + l] - f.alpha * D[i * 2 + l] - (i == l ? f.beta : 0.0);
          p += r * (f.epsilon * D[l * 2 + j] + (l == j ? f.delta : 0.0));
        }
        worst = std::max(worst, std::abs(p - (i == j ? f.gamma : 0.0)));
      }
    EXPECT_LT(worst, 1e-10 * f.gamma);
  }

  // The face matrix: the matrix itself when the two cells agree, the scalar
  // harmonic mean for one component, and the half cells in series
  // (w_a K_a^-1 + w_b K_b^-1) K_f = I for a matrix.
  TEST(MaxwellStefan, FaceMatrixIsTheHalfCellsInSeries) {
    const double ka = 2e-5, kb = 5e-5;
    double kf = 0.0;
    ASSERT_TRUE(FaceMatrix(&ka, 0.25, &kb, 0.75, 1, &kf));
    EXPECT_NEAR(kf, 1.0 / (0.25 / ka + 0.75 / kb), 1e-20);

    const std::vector<double> A = {3e-5, 1e-6, -2e-6, 2e-5};
    const std::vector<double> B = {6e-5, -3e-6, 4e-6, 5e-5};
    std::vector<double> F(4);
    ASSERT_TRUE(FaceMatrix(A.data(), 0.5, A.data(), 0.5, 2, F.data()));
    EXPECT_EQ(F, A);
    ASSERT_TRUE(FaceMatrix(A.data(), 0.4, B.data(), 0.6, 2, F.data()));
    auto inv = [](const std::vector<double>& M) {
      const double det = M[0] * M[3] - M[1] * M[2];
      return std::vector<double>{M[3] / det, -M[1] / det, -M[2] / det, M[0] / det};
    };
    const auto Ai = inv(A), Bi = inv(B);
    for (int i = 0; i < 2; ++i)
      for (int j = 0; j < 2; ++j) {
        double p = 0.0;
        for (int l = 0; l < 2; ++l) p += (0.4 * Ai[i * 2 + l] + 0.6 * Bi[i * 2 + l]) * F[l * 2 + j];
        EXPECT_NEAR(p, i == j ? 1.0 : 0.0, 1e-12);
      }

    const std::vector<double> Z(4, 0.0);
    EXPECT_FALSE(FaceMatrix(A.data(), 0.5, Z.data(), 0.5, 2, F.data()));
    EXPECT_EQ(F, Z);

    // Non-finite cells (a Newton probe with a non-physical T or P) are
    // refused, also when both cells hold the same matrix.
    std::vector<double> N = A;
    N[1] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(FaceMatrix(N.data(), 0.5, A.data(), 0.5, 2, F.data()));
    EXPECT_EQ(F, Z);
    std::vector<double> I = A;
    I[0] = std::numeric_limits<double>::infinity();
    EXPECT_FALSE(FaceMatrix(I.data(), 0.5, I.data(), 0.5, 2, F.data()));
    EXPECT_EQ(F, Z);
  }

} // namespace adsim
