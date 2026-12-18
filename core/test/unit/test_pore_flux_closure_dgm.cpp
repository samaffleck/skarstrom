/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Dusty-gas reference for the scalar pore-flux closures of the macropore term.
//
// The macropore term keeps one scalar pore diffusivity D_i per component.
// This test solves the binary dusty-gas model (adsim/equations/dusty_gas.h)
// in a steady slab, a two-point boundary-value problem, and compares the
// scalar closures with it over a grid of pore radius (Knudsen number),
// pressure and composition:
//
//   dilute:            1/D_A = 1/D_K,A + 1/D_AB             (Bosanquet)
//   stagnant:          1/D_A = 1/D_K,A + y_B/D_AB           (stagnant others)
//   dilute + viscous:  D_A(dilute) + B0 P / mu
//   stagnant + viscous: D_A(stagnant) + B0 P / mu
//
// The "viscous" forms add the single-component viscous term in parallel; the
// engine has no viscous term, they are here only to show its size.
//
// Two slab configurations (CO2 = A, N2 = B, 298.15 K, effective values with
// eps_p / tau = 1, B0 = r^2 / 8):
//   open:   both ends at fixed composition and equal pressure, both fluxes
//           free (Wicke-Kallenbach cell): unknowns N_A and N_B;
//   closed: B has zero net flux (an inert carrier in an adsorbing particle at
//           quasi-steady state): unknown N_A, the far-end pressure is free.
// Each is integrated with RK4 from z = 0 and shot (Newton) on the fluxes.
//
// The error measure is local, as in the engine, which evaluates D_A at each
// cell's state: D_ref(z) = -R T N_A / (dp_A/dz) is the scalar diffusivity
// that reproduces the dusty-gas flux at z, and the error of a closure is the
// slab mean of D_closure(z) / D_ref(z) - 1 (signed) and its largest |.|.
//
// The test checks the exact identity (closed slab without viscous flow:
// stagnant is exact, with or without Knudsen), shows that the errors depend
// on the pore radius and the pressure only through r P, and pins the
// error-map numbers at 1 bar that docs/kinetic-models.md quotes. Set
// ADSIM_PRINT_DGM_MAP=1 to print the map.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/dusty_gas.h"
#include "adsim/math/constants.h"

namespace {

  using namespace adsim::dusty_gas;
  constexpr double kR = adsim::constants::kIdealGasConstant;

  constexpr double kT = 298.15;
  constexpr double kMA = 0.04401;     // CO2 [kg/mol]
  constexpr double kMB = 0.0280134;   // N2 [kg/mol]
  constexpr double kDAB1bar = 1.65e-5;  // D_CO2,N2 at 1 bar, 298 K [m2/s]
  constexpr double kMu = 1.78e-5;     // mixture viscosity [Pa s]
  constexpr double kL = 1e-3;         // slab thickness [m] (the ratios do not depend on it)

  struct Gas {
    double r;   // pore radius [m]
    double B0;  // permeability [m2]; 0: no viscous flow
    double DKA, DKB;
    double DAB(double P) const { return kDAB1bar * 1e5 / P; }
  };

  Gas MakeGas(double r, bool viscous) {
    return Gas{r, viscous ? r * r / 8.0 : 0.0, KnudsenDiffusivity(r, kT, kMA), KnudsenDiffusivity(r, kT, kMB)};
  }

  // dp/dz [Pa/m] of the dusty-gas model at partial pressures p for fluxes N.
  void Rhs(const Gas& g, const std::array<double, 2>& p, const std::array<double, 2>& N, std::array<double, 2>& dp) {
    const double P = p[0] + p[1];
    const double y[2] = {std::max(p[0] / P, 0.0), std::max(p[1] / P, 0.0)};
    const double dab = g.DAB(P);
    const double D[4] = {1.0, dab, dab, 1.0};
    const double DK[2] = {g.DKA, g.DKB};
    // B0 = 0 is the no-viscous limit; the kernel takes B0 >= 0 with mu > 0.
    const Mixture m{2, y, P, kT, kMu, D, DK, g.B0};
    GradientsFromFluxes(m, N.data(), dp.data());
  }

  // Integrates from z = 0 to L with `steps` RK4 steps; returns p(L). With a
  // non-null `profile`, records (p, dp/dz) at each node.
  struct Node { std::array<double, 2> p, dp; };
  std::array<double, 2> Integrate(const Gas& g, std::array<double, 2> p, const std::array<double, 2>& N, int steps,
                                  std::vector<Node>* profile = nullptr) {
    const double h = kL / steps;
    std::array<double, 2> k1, k2, k3, k4, t;
    for (int s = 0; s < steps; ++s) {
      Rhs(g, p, N, k1);
      if (profile) profile->push_back({p, k1});
      for (int i = 0; i < 2; ++i) t[i] = p[i] + 0.5 * h * k1[i];
      Rhs(g, t, N, k2);
      for (int i = 0; i < 2; ++i) t[i] = p[i] + 0.5 * h * k2[i];
      Rhs(g, t, N, k3);
      for (int i = 0; i < 2; ++i) t[i] = p[i] + h * k3[i];
      Rhs(g, t, N, k4);
      for (int i = 0; i < 2; ++i) p[i] += h * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
    }
    if (profile) {
      std::array<double, 2> d;
      Rhs(g, p, N, d);
      profile->push_back({p, d});
    }
    return p;
  }

  enum class Config { Open, Closed };

  struct Solution {
    std::array<double, 2> N;
    std::vector<Node> profile;
  };

  // Shoots on the fluxes: open, p(L) = p_L for both components; closed,
  // N_B = 0 and p_A(L) = p_A,L.
  Solution Solve(const Gas& g, Config c, double P, double y0, double yL, int steps = 400) {
    const std::array<double, 2> p0{y0 * P, (1.0 - y0) * P};
    const std::array<double, 2> pL{yL * P, (1.0 - yL) * P};
    // Initial guess: the fluxes of the linear profile at the mean state.
    std::array<double, 2> N{};
    {
      const double ym[2] = {0.5 * (y0 + yL), 1.0 - 0.5 * (y0 + yL)};
      const double dab = g.DAB(P);
      const double D[4] = {1.0, dab, dab, 1.0};
      const double DK[2] = {g.DKA, g.DKB};
      const Mixture m{2, ym, P, kT, kMu, D, DK, g.B0};
      const double grad[2] = {(pL[0] - p0[0]) / kL, (pL[1] - p0[1]) / kL};
      FluxesFromGradients(m, grad, 0.0, N.data());
    }
    if (c == Config::Closed) N[1] = 0.0;
    const int nu = c == Config::Open ? 2 : 1;
    for (int it = 0; it < 50; ++it) {
      const auto end = Integrate(g, p0, N, steps);
      double r[2] = {end[0] - pL[0], end[1] - pL[1]};
      if (std::abs(r[0]) < 1e-12 * P && (nu == 1 || std::abs(r[1]) < 1e-12 * P)) break;
      // Finite-difference Jacobian dp(L)/dN.
      double J[2][2];
      for (int k = 0; k < nu; ++k) {
        auto Np = N;
        const double h = 1e-7 * std::max(std::abs(N[0]) + std::abs(N[1]), 1e-30);
        Np[k] += h;
        const auto e = Integrate(g, p0, Np, steps);
        J[0][k] = (e[0] - end[0]) / h;
        J[1][k] = (e[1] - end[1]) / h;
      }
      if (nu == 1) {
        N[0] -= r[0] / J[0][0];
      } else {
        const double det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
        N[0] -= (J[1][1] * r[0] - J[0][1] * r[1]) / det;
        N[1] -= (-J[1][0] * r[0] + J[0][0] * r[1]) / det;
      }
    }
    Solution s{N, {}};
    Integrate(g, p0, N, steps, &s.profile);
    return s;
  }

  enum Closure { Dilute = 0, Stagnant, DiluteViscous, StagnantViscous, kClosures };
  const char* kClosureNames[] = {"dilute", "stagnant", "dilute+visc", "stagnant+visc"};

  double ClosureD(Closure c, const Gas& g, double P, double yA) {
    const double yB = 1.0 - yA;
    const double dab = g.DAB(P);
    const bool stagnant = c == Stagnant || c == StagnantViscous;
    const double inv = 1.0 / g.DKA + (stagnant ? yB : 1.0) / dab;
    double D = 1.0 / inv;
    if (c == DiluteViscous || c == StagnantViscous) D += (g.r * g.r / 8.0) * P / kMu;
    return D;
  }

  struct Error { double mean, max; };

  // Slab mean and largest |.| of D_closure / D_ref - 1 over the profile nodes.
  Error ClosureError(Closure c, const Gas& g, const Solution& s) {
    double sum = 0.0, worst = 0.0;
    int n = 0;
    for (const auto& node : s.profile) {
      const double P = node.p[0] + node.p[1];
      if (!(std::abs(node.dp[0]) > 0.0)) continue;
      const double Dref = -kR * kT * s.N[0] / node.dp[0];
      const double e = ClosureD(c, g, P, node.p[0] / P) / Dref - 1.0;
      sum += e;
      worst = std::max(worst, std::abs(e));
      ++n;
    }
    return {sum / n, worst};
  }

  const std::array<double, 5> kRadii{1e-9, 1e-8, 1e-7, 1e-6, 1e-5};
  const std::array<double, 3> kPressures{1e4, 1e5, 1e6};
  const std::array<std::array<double, 2>, 3> kEnds{{{0.10, 0.00}, {0.55, 0.45}, {0.95, 0.85}}};

  bool PrintMap() {
    const char* v = std::getenv("ADSIM_PRINT_DGM_MAP");
    return v && *v && std::string(v) != "0";
  }

  // The RK4 grid is converged: halving the step moves the fluxes by < 1e-9.
  TEST(PoreFluxClosureDgm, SlabSolutionIsGridConverged) {
    for (Config c : {Config::Open, Config::Closed}) {
      for (double r : {1e-9, 1e-7, 1e-5}) {
        const Gas g = MakeGas(r, true);
        const auto a = Solve(g, c, 1e5, 0.95, 0.85, 200);
        const auto b = Solve(g, c, 1e5, 0.95, 0.85, 400);
        EXPECT_NEAR(a.N[0] / b.N[0], 1.0, 1e-9) << "r " << r;
        // The shooting hit the far end.
        const auto& end = b.profile.back().p;
        EXPECT_NEAR(end[0], 0.85e5, 1e-6);
        if (c == Config::Open) EXPECT_NEAR(end[1], 0.15e5, 1e-6);
      }
    }
  }

  // Closed slab without viscous flow: B's equation gives
  // N_A (1/D_K,A + y_B/D_AB) = -grad p_A / RT exactly, the stagnant closure,
  // with or without Knudsen diffusion.
  TEST(PoreFluxClosureDgm, StagnantIsExactInClosedSlabWithoutViscousFlow) {
    for (double r : kRadii)
      for (double P : kPressures)
        for (const auto& e : kEnds) {
          const Gas g = MakeGas(r, false);
          const auto s = Solve(g, Config::Closed, P, e[0], e[1]);
          EXPECT_LT(ClosureError(Stagnant, g, s).max, 1e-9) << "r " << r << " P " << P << " y0 " << e[0];
        }
  }

  // The errors depend on r and P only through r P: D_K / D_AB and
  // (B0 P / mu) / D_AB both scale with it (D_AB ~ 1/P). So the map is given
  // at 1 bar over the pore radius; r at P is r P / 1 bar at 1 bar.
  TEST(PoreFluxClosureDgm, ErrorsDependOnRadiusTimesPressure) {
    for (Config c : {Config::Open, Config::Closed})
      for (const auto& e : kEnds)
        for (double r : {1e-8, 1e-7}) {
          const Gas g1 = MakeGas(r, true), g2 = MakeGas(10.0 * r, true);
          const auto s1 = Solve(g1, c, 1e5, e[0], e[1]);
          const auto s2 = Solve(g2, c, 1e4, e[0], e[1]);
          for (int k = 0; k < kClosures; ++k) {
            const double a = ClosureError(static_cast<Closure>(k), g1, s1).mean;
            const double b = ClosureError(static_cast<Closure>(k), g2, s2).mean;
            EXPECT_NEAR(a, b, 1e-8 * (1.0 + std::abs(a))) << kClosureNames[k];
          }
        }
  }

  // The error map at 1 bar: [config][radius][ends][closure], the slab-mean
  // signed error D_closure / D_ref - 1. docs/kinetic-models.md quotes it
  // ("Pore-flux closure"); a change here must change the docs.
  constexpr double kMap[2][5][3][kClosures] = {
      // open slab (Wicke-Kallenbach)
      {{{0.0002, 0.0009, 0.0030, 0.0038}, {0.0019, 0.0095, 0.0047, 0.0123}, {0.0034, 0.0172, 0.0063, 0.0201}},
       {{0.0017, 0.0084, 0.0338, 0.0405}, {0.0168, 0.0891, 0.0494, 0.1217}, {0.0303, 0.1700, 0.0633, 0.2031}},
       {{0.0076, 0.0394, 0.7168, 0.7485}, {0.0766, 0.5443, 0.8343, 1.3019}, {0.1379, 1.5008, 0.9387, 2.3016}},
       {{0.0118, 0.0625, 45.8908, 45.9415}, {0.1189, 1.1140, 50.8513, 51.8465}, {0.2140, 7.0759, 55.2607, 62.1225}},
       {{0.0125, 0.0664, 4337.5725, 4337.6264},
        {0.1258, 1.2445, 4823.0419, 4824.1605},
        {0.2265, 11.5789, 5254.5668, 5265.9191}}},
      // closed slab (B at zero net flux)
      {{{-0.0009, -0.0001, 0.0018, 0.0025}, {-0.0089, -0.0014, -0.0063, 0.0013}, {-0.0160, -0.0025, -0.0134, 0.0001}},
       {{-0.0079, -0.0012, 0.0224, 0.0291}, {-0.0786, -0.0127, -0.0506, 0.0153}, {-0.1415, -0.0242, -0.1155, 0.0018}},
       {{-0.0353, -0.0048, 0.6251, 0.6557}, {-0.3520, -0.0648, 0.0858, 0.3730}, {-0.6399, -0.1829, -0.4045, 0.0525}},
       {{-0.0504, -0.0028, 42.9205, 42.9681}, {-0.4960, -0.0466, 22.2747, 22.7241}, {-0.8997, -0.3040, 3.5662, 4.1619}},
       {{-0.0509, -0.0004, 4065.4819, 4065.5324},
        {-0.5019, -0.0070, 2133.1641, 2133.6590},
        {-0.9089, -0.0657, 389.1129, 389.9561}}}};

  TEST(PoreFluxClosureDgm, ErrorMap) {
    const bool print = PrintMap();
    for (int ci = 0; ci < 2; ++ci) {
      const Config c = ci == 0 ? Config::Open : Config::Closed;
      if (print) std::printf("\n%s slab, 1 bar (viscous flow in the reference)\n", ci == 0 ? "open" : "closed");
      if (print) std::printf("%8s %6s %8s | %12s %12s %12s %12s | max |e| dilute stagnant\n", "r [m]", "y_A",
                             "DK/DAB", kClosureNames[0], kClosureNames[1], kClosureNames[2], kClosureNames[3]);
      for (size_t ri = 0; ri < kRadii.size(); ++ri)
        for (size_t ei = 0; ei < kEnds.size(); ++ei) {
          const Gas g = MakeGas(kRadii[ri], true);
          const auto s = Solve(g, c, 1e5, kEnds[ei][0], kEnds[ei][1]);
          double e[kClosures];
          for (int k = 0; k < kClosures; ++k) {
            e[k] = ClosureError(static_cast<Closure>(k), g, s).mean;
            const double want = kMap[ci][ri][ei][k];
            EXPECT_NEAR(e[k], want, 1e-4 + 1e-6 * std::abs(want))
                << (ci == 0 ? "open" : "closed") << " r " << kRadii[ri] << " y_A " << kEnds[ei][0] << " "
                << kClosureNames[k];
          }
          if (print)
            std::printf("%8.0e %6.2f %8.2e | %+12.4f %+12.4f %+12.4f %+12.4f | %.4f %.4f\n", kRadii[ri],
                        0.5 * (kEnds[ei][0] + kEnds[ei][1]), g.DKA / g.DAB(1e5), e[0], e[1], e[2], e[3],
                        ClosureError(Dilute, g, s).max, ClosureError(Stagnant, g, s).max);
        }
    }
  }

}  // namespace
