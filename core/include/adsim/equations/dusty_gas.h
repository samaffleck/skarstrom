/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Dusty-gas model (DGM) of a multicomponent ideal gas in a porous solid
// (Mason and Malinauskas, Gas Transport in Porous Media: The Dusty-Gas Model,
// Elsevier 1983; Krishna and Wesselingh 1997). Header-only kernel with no deck
// or UserData dependency.
//
// N_i is the molar flux per particle cross-section [mol m^-2 s^-1], p_i and P
// are in Pa, y_i = p_i / P. For each component
//
//   N_i / DK_i + sum_{j != i} (y_j N_i - y_i N_j) / D_ij
//       = -(1/RT) grad p_i - (y_i / RT) beta_i grad P,   beta_i = B0 P / (mu DK_i).
//
// In matrix form A N = rhs with A_ii = 1/DK_i + sum_{j != i} y_j / D_ij and
// A_ij = -y_i / D_ij.
//
// D_ij, DK_i and B0 are EFFECTIVE values: the caller has already applied
// eps_p / tau. The default B0 = (eps_p / tau) r^2 / 8 is the caller's job. The
// caller also passes y already floored (y >= 0, sum y = 1); the kernel checks
// only that y >= 0. The binary diffusivities must be symmetric (D_ij = D_ji).
//
// Isobaric limit: B0 < 0 means B0 -> infinity. Then grad P = 0 while
// B0 grad P stays finite, and the viscous term closes the sum rule
// sum_i grad p_i = 0. grad P is returned as 0.

#include <cmath>
#include <stdexcept>

#include <Eigen/Dense>

#include "adsim/math/constants.h"

namespace adsim {
  namespace dusty_gas {

    struct Mixture {
      int n;            // number of components, 1 <= n <= 20
      const double* y;  // mole fractions, size n, already floored (>= 0)
      double P, T, mu;  // pressure [Pa], temperature [K], viscosity [Pa s]
      const double* D;  // effective binary diffusivities, n*n row-major, diagonal unused
      const double* DK; // effective Knudsen diffusivities, size n
      double B0;        // effective permeability [m^2]; < 0 selects the isobaric limit
    };

    // Knudsen diffusivity (2/3) r sqrt(8 R T / (pi M)) [m^2/s] for a pore radius r [m],
    // temperature T [K] and molar mass M [kg/mol]. Same formula as the mass-transfer model.
    inline double KnudsenDiffusivity(double r, double T, double M) {
      return (2.0 / 3.0) * r * std::sqrt(8.0 * constants::kIdealGasConstant * T / (constants::kPI * M));
    }

    namespace detail {

      constexpr int kMaxComponents = 20;

      inline bool Isobaric(const Mixture& m) { return m.B0 < 0.0; }

      inline void Validate(const Mixture& m) {
        if (m.n < 1 || m.n > kMaxComponents)
          throw std::invalid_argument("dusty_gas: n must be in [1, 20]");
        if (!m.y || !m.DK || (m.n > 1 && !m.D))
          throw std::invalid_argument("dusty_gas: null input array");
        if (!(m.P > 0.0) || !(m.T > 0.0))
          throw std::invalid_argument("dusty_gas: P and T must be positive");
        if (!Isobaric(m) && !(m.mu > 0.0))
          throw std::invalid_argument("dusty_gas: mu must be positive unless B0 < 0");
        for (int i = 0; i < m.n; ++i) {
          if (!(m.y[i] >= 0.0))
            throw std::invalid_argument("dusty_gas: y must be non-negative");
          if (!(m.DK[i] > 0.0))
            throw std::invalid_argument("dusty_gas: DK must be positive");
          for (int j = 0; j < m.n; ++j)
            if (i != j && !(m.D[i * m.n + j] > 0.0))
              throw std::invalid_argument("dusty_gas: D_ij must be positive");
        }
      }

      // beta_i = B0 P / (mu DK_i); 0 in the isobaric limit (handled separately there).
      inline double Beta(const Mixture& m, int i) { return m.B0 * m.P / (m.mu * m.DK[i]); }

      // Denominator that closes the sum rule: sum_k y_k (1 + beta_k) (full form) or
      // sum_k y_k / DK_k (isobaric form).
      inline double Denominator(const Mixture& m) {
        double s = 0.0;
        if (Isobaric(m)) {
          for (int k = 0; k < m.n; ++k)
            s += m.y[k] / m.DK[k];
        } else {
          for (int k = 0; k < m.n; ++k)
            s += m.y[k] * (1.0 + Beta(m, k));
        }
        return s;
      }

      // Given v = A N (or A alpha), returns grad p_i / (-RT) and grad P / (-RT). The sum
      // S = sum_k v_k equals sum_k N_k / DK_k because the molecular terms cancel for a
      // symmetric D. Shared by the flux and flux-ratio forms (both are linear in v).
      inline void Reduce(const Mixture& m, const double* v, double* dp_over_mRT, double& dP_over_mRT) {
        double sum_v = 0.0;
        for (int i = 0; i < m.n; ++i)
          sum_v += v[i];
        const double den = Denominator(m);
        if (Isobaric(m)) {
          dP_over_mRT = 0.0;
          for (int i = 0; i < m.n; ++i)
            dp_over_mRT[i] = v[i] - m.y[i] * (1.0 / m.DK[i]) * sum_v / den;
        } else {
          dP_over_mRT = sum_v / den;
          for (int i = 0; i < m.n; ++i)
            dp_over_mRT[i] = v[i] - m.y[i] * Beta(m, i) * dP_over_mRT;
        }
      }

    } // namespace detail

    // Partial-pressure gradients [Pa/m] from the fluxes N [mol m^-2 s^-1] (explicit, no
    // solve). Writes grad_p[0..n) and returns grad P [Pa/m] (0 in the isobaric limit).
    inline double GradientsFromFluxes(const Mixture& m, const double* N, double* grad_p) {
      detail::Validate(m);
      const int n = m.n;
      double v[detail::kMaxComponents] = {};
      for (int i = 0; i < n; ++i) {
        double s = N[i] / m.DK[i];
        for (int j = 0; j < n; ++j)
          if (j != i)
            s += (m.y[j] * N[i] - m.y[i] * N[j]) / m.D[i * n + j];
        v[i] = s;
      }
      double r[detail::kMaxComponents] = {}, dP = 0.0;
      detail::Reduce(m, v, r, dP);
      const double mRT = -constants::kIdealGasConstant * m.T;
      for (int i = 0; i < n; ++i)
        grad_p[i] = mRT * r[i];
      return mRT * dP;
    }

    // Fluxes N from the partial-pressure gradients and grad P: one n x n solve. In the
    // isobaric limit gradP must be 0 and the viscous term is dropped.
    inline void FluxesFromGradients(const Mixture& m, const double* grad_p, double gradP, double* N) {
      detail::Validate(m);
      const int n = m.n;
      if (detail::Isobaric(m) && gradP != 0.0)
        throw std::invalid_argument("dusty_gas: gradP must be 0 in the isobaric limit");
      const double RT = constants::kIdealGasConstant * m.T;
      Eigen::MatrixXd A(n, n);
      Eigen::VectorXd rhs(n);
      for (int i = 0; i < n; ++i) {
        double aii = 1.0 / m.DK[i];
        for (int j = 0; j < n; ++j) {
          if (j == i)
            continue;
          aii += m.y[j] / m.D[i * n + j];
          A(i, j) = -m.y[i] / m.D[i * n + j];
        }
        A(i, i) = aii;
        double r = -grad_p[i] / RT;
        if (!detail::Isobaric(m))
          r -= m.y[i] * detail::Beta(m, i) * gradP / RT;
        rhs(i) = r;
      }
      const Eigen::VectorXd x = A.partialPivLu().solve(rhs);
      for (int i = 0; i < n; ++i)
        N[i] = x(i);
    }

    // Flux-ratio reduction for a reacting particle, N_j = alpha_j N_A with alpha_A = 1.
    // Then grad p_i = -RT N_A H_i, grad P = -RT N_A G and D_eff,A = 1 / H_A.
    // sum_i H_i = G (full form) and sum_i H_i = 0 (isobaric, where G = 0).
    inline void FluxRatioCoefficients(const Mixture& m, const double* alpha, double* H, double* G) {
      detail::Validate(m);
      const int n = m.n;
      double F[detail::kMaxComponents] = {};
      for (int i = 0; i < n; ++i) {
        double s = alpha[i] / m.DK[i];
        for (int j = 0; j < n; ++j)
          if (j != i)
            s += (alpha[i] * m.y[j] - alpha[j] * m.y[i]) / m.D[i * n + j];
        F[i] = s;
      }
      // Reduce() expects v = A alpha = F and returns H_i and G directly.
      detail::Reduce(m, F, H, *G);
    }

  } // namespace dusty_gas
} // namespace adsim
