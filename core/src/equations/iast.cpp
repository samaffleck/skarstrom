/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/model_kinds.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace adsim {

  namespace {

    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    constexpr double kInf = std::numeric_limits<double>::infinity();

    // The pure isotherm without its capacity scale (PureIsotherm::scale);
    // the public PureLoading and ReducedSpreadingPressure apply it.
    double RawLoading(const PureIsotherm& iso, double P);
    double RawPsi(const PureIsotherm& iso, double P);

    // PureIsotherm::c layout by kind (every pressure is the pure partial pressure P [Pa]):
    //   HENRY                                  q = K P                                c0 = K
    //   Langmuir family (P or C basis,         q = m B P / (1 + B P)                  c0 = m, c1 = B
    //     extended or not)                     B = b exp(q/RT) [/ (RT) on the C basis]
    //   dual-site Langmuir family              q = sum of two Langmuir terms          c0 = m1, c1 = B1, c2 = m2, c3 = B2
    //   FREUNDLICH                             q = (a P)^n                            c0 = a, c1 = n = 1/v
    //   FREUNDLICH_C                           q = K_f c^n = (K_f^(1/n) c)^n          c0 = K_f^(1/n) / (R T), c1 = n
    //                                                                                 (trace in c2-c6)
    //   SIPS, SIPS_2, EXTENDED_SIPS_2,         q = qs z / (1 + z), z = (b P)^n        c0 = qs, c1 = b, c2 = n
    //     ARRHENIUS_SIPS,
    //     EXTENDED_LANGMUIR_FREUNDLICH                                                (trace in c3-c5)
    //   DUAL_SITE_SIPS                         q = sum of two Sips terms              c0 = qs1, c1 = b1, c2 = n1, c3 = qs2, c4 = b2, c5 = n2
    //                                                                                 (trace of site 1 in c6-c8, site 2 in c9-c11)
    //   ANTI_LANGMUIR                          q = a P / (1 - b P)                    c0 = a, c1 = b
    //   REDLICH_PETERSON                       q = a P / (1 + (b P)^v)                c0 = a, c1 = b, c2 = v
    //   TOTH, TOTH_2                           q = qs b P / (1 + (b P)^v)^(1/v)       c0 = qs, c1 = b, c2 = v
    //   GAB, GAB_YOUNG                         q = GabLoading(qm, C, K, P / p_sat)    c0 = qm, c1 = C, c2 = K, c3 = 1 / p_sat
    //   CUBIC_LANGMUIR                         q = qsb (B1 P + 2 B2 P^2 + 3 B3 P^3)   c0 = qsb, c1 = B1, c2 = B2, c3 = B3,
    //                                              / (1 + B1 P + B2 P^2 + B3 P^3)     c4 = qsd, c5 = D
    //                                            + qsd D P / (1 + D P),
    //                                          B_j = b_j / (RT)^j, D = d / (RT), floored at 0
    //   MULTI_SITE_LANGMUIR_P (extended or     q = qm theta, theta = K P (1 - theta)^a   c0 = qm, c1 = K, c2 = a
    //     not)
    //   TOTH_AD                                q = Toth(qm, b2, f) g(b3 P)            c0 = qm, c1 = b2, c2 = f, c3 = b3, c4 = n
    //   INERT                                  q = 0

    // The pure-component form of each kind is its descriptor's IAST family
    // (objects/model_kinds.h).
    using Family = IastFamily;

    Family FamilyOf(IsothermType t) {
      const auto i = static_cast<std::size_t>(t);
      if (i < IsothermKindDescriptors().size()) {
        const IsothermKindDescriptor& d = IsothermKindDescriptors()[i];
        if (d.iast != Family::None) return d.iast;
        if (d.water_coupled)
          // The CO2 loading depends on the adsorbed water loading through
          // the sites themselves, not a competitive denominator: no pure
          // isotherm IAST could mix. The deck checks reject this first
          // (CheckLayerComposition); this guards direct callers.
          throw std::invalid_argument(std::string("the isotherm kind ") + IsothermKindString(t) +
                                      " depends on the adsorbed water loading and cannot be used with the IAST"
                                      " mixing rule; use the mixing rule none");
      }
      // Out-of-range value, or a kind added without its IAST form: fail loudly
      // rather than treat the component as inert.
      throw std::logic_error(std::string("IAST has no pure-isotherm form for isotherm kind ") +
                             IsothermKindString(t));
    }

    // Spreading pressure of the GAB loading GabLoading(q_m, C, K, x) in x,
    // psi = ∫_0^x q(x')/x' dx'. Exact branch: q/x = q_m C K / ((1 - K x)(1 + (C - 1) K x)),
    // whose integral is q_m [ln(1 + (C - 1) K x) - ln(1 - K x)]. Above
    // x_c the loading is the tangent q_c + s (x - x_c), adding
    // (q_c - s x_c) ln(x / x_c) + s (x - x_c).
    double GabSpreadingPressure(double q_m, double C, double K, double x) {
      auto exact = [&](double xe) { return q_m * (std::log1p((C - 1.0) * K * xe) - std::log1p(-K * xe)); };
      const double x_c = K > kGabMaxKx ? kGabMaxKx / K : 1.0;
      if (x <= x_c) return exact(x);
      // The tangent at x_c, as in GabLoading.
      const double A = q_m * C * K, u = 1.0 - K * x_c, v = 1.0 + (C - 1.0) * K * x_c;
      const double q_c = A * x_c / (u * v);
      const double s = A * (u * v + K * x_c * v - (C - 1.0) * K * x_c * u) / (u * u * v * v);
      return exact(x_c) + (q_c - s * x_c) * std::log(x / x_c) + s * (x - x_c);
    }

    // Cubic-Langmuir in the pure partial pressure P (c layout above): the raw
    // loading, its Henry slope and its closed spreading pressure
    // psi = qsb ln(1 + B1 P + B2 P^2 + B3 P^3) + qsd ln(1 + D P).
    double CubicRaw(const double* c, double P) {
      const double den = 1.0 + P * (c[1] + P * (c[2] + P * c[3]));
      const double num = P * (c[1] + P * (2.0 * c[2] + 3.0 * c[3] * P));
      return c[0] * num / den + c[4] * c[5] * P / (1.0 + c[5] * P);
    }
    double CubicHenry(const double* c) { return c[0] * c[1] + c[4] * c[5]; }
    double CubicPsi(const double* c, double P) {
      return c[0] * std::log1p(P * (c[1] + P * (c[2] + P * c[3]))) + c[4] * std::log1p(c[5] * P);
    }

    // Multi-site Langmuir: the coverage theta = K P v^a, and from
    // d ln P = (1 / theta + a / (1 - theta)) d theta
    //   psi = qm [(1 - a) theta - a ln(1 - theta)].
    double MultiSiteCoverage(const double* c, double P) {
      double x = c[1] * P, phi = 1.0;
      MultiSiteLangmuirVacancy(1, &x, &c[2], &phi);
      return x * phi;
    }
    double MultiSitePsi(const double* c, double P) {
      const double theta = MultiSiteCoverage(c, P);
      return c[0] * ((1.0 - c[2]) * theta - c[2] * std::log1p(-theta));
    }

    // ---- Gauss-Legendre quadrature for the kinds without a closed-form integral ----
    //
    // psi(P) = ∫_0^P q(p)/p dp = ∫_{-inf}^{ln P} q(e^u) du. In u the integrand is
    // smooth (the (b p)^v terms that have an infinite slope at p = 0 become
    // exponentials), so a Gauss rule on the window [ln P - L, ln P] converges
    // fast. Below the window the isotherm is in its Henry regime, q ≈ K p, whose
    // integral from -inf is q(p_min) exactly; at p_min = P e^{-L} = 1e-10 P the
    // tail is negligible anyway.

    constexpr int kGaussN = 48;
    constexpr double kLogWindow = 23.025850929940457;  // ln(1e10)

    template <int N>
    struct GaussRule {
      std::array<double, N> x{}, w{};
      GaussRule() {
        // Nodes by Newton on P_n(x) from the Chebyshev-like initial guesses
        // (Numerical Recipes gauleg), symmetric about 0.
        const int n = N;
        const int m = (n + 1) / 2;
        for (int i = 0; i < m; ++i) {
          double z = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5));
          double pp = 0.0;
          for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; ++j) {
              const double p3 = p2;
              p2 = p1;
              p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
          }
          x[i] = -z;
          x[n - 1 - i] = z;
          w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
        }
      }
    };

    const GaussRule<kGaussN>& Gauss() {
      static const GaussRule<kGaussN> rule;
      return rule;
    }

    double SpreadingPressureByQuadrature(const PureIsotherm& iso, double P) {
      const auto& g = Gauss();
      const double u_max = std::log(P);
      const double u_min = u_max - kLogWindow;
      const double half = 0.5 * (u_max - u_min);
      const double mid = 0.5 * (u_max + u_min);
      double sum = 0.0;
      for (int i = 0; i < kGaussN; ++i) sum += g.w[i] * RawLoading(iso, std::exp(mid + half * g.x[i]));
      return half * sum + RawLoading(iso, std::exp(u_min));
    }

    // ---- Toth spreading pressure in closed form ---------------------------------
    //
    // q = qs b p / (1 + w)^(1/v), w = (b p)^v. With x = w / (1 + w) and a = 1/v,
    //     psi(P) = (qs / v) F(u),   F(u) = ∫_0^u x^(a-1) / (1 - x) dx,   u = w(P) / (1 + w(P)),
    // an incomplete beta function B(u; a, 0). For w <= 1 (u <= 1/2) the series
    //     F = u^a sum_k u^k / (k + a),   u^a = theta = b P / (1 + w)^(1/v),
    // converges at least as 2^-k. Above, with r = 1 - u = 1 / (1 + w),
    //     F = ln(1 + w) - gamma - digamma(a) - sum_{j>=1} c_j r^j / j,   c_j = prod_{i<=j} (i - a) / i,
    // from F = -ln(1 - u) + G(1) - ∫_u^1 (x^(a-1) - 1) / (1 - x) dx with
    // G(1) = -gamma - digamma(a), the last integral expanded in powers of r.
    // Accurate to a few ulps (checked against a 40-digit integral for v from
    // 0.2 to 3 and b P from 1e-8 to 1e6: within 7e-15), where the former
    // 48-node quadrature over ten decades lost up to 1e-6 at high loadings.

    // digamma(x) for x > 0: the recurrence up to x >= 15, then the asymptotic
    // series (its next term is below 1e-17 there).
    double Digamma(double x) {
      double r = 0.0;
      while (x < 15.0) { r -= 1.0 / x; x += 1.0; }
      const double x2 = 1.0 / (x * x);
      return r + std::log(x) - 0.5 / x -
             x2 * (1.0 / 12 - x2 * (1.0 / 120 - x2 * (1.0 / 252 - x2 * (1.0 / 240 - x2 * (1.0 / 132 - x2 * 691.0 / 32760)))));
    }

    double TothSpreadingPressure(const double* c, double P) {
      const double qs = c[0], b = c[1], v = c[2], a = 1.0 / v;
      const double w = std::pow(b * P, v);
      if (!std::isfinite(w)) return kInf;
      if (w <= 1.0) {
        const double u = w / (1.0 + w), theta = b * P / std::pow(1.0 + w, a);
        double S = 0.0, t = 1.0;
        for (int k = 0; k < 200; ++k) {
          const double term = t / (k + a);
          S += term;
          if (term <= 1e-17 * S) break;
          t *= u;
        }
        return qs / v * theta * S;
      }
      constexpr double kEulerGamma = 0.57721566490153286061;
      const double r = 1.0 / (1.0 + w);
      double T = 0.0, cj = 1.0, rj = 1.0;
      for (int j = 1; j <= 400; ++j) {
        cj *= (j - a) / j;
        rj *= r;
        const double term = cj * rj / j;
        T += term;
        if (std::abs(term) <= 1e-17 * std::abs(T) || cj == 0.0) break;
      }
      return qs / v * (std::log1p(w) - kEulerGamma - Digamma(a) - T);
    }

    // ---- Toth-Aranovich-Donohue -------------------------------------------------
    //
    // q = T(p) g(b3 p), T the Toth loading and g the multilayer factor
    // (TothAdFactor). Up to p_c = u_c / b3, where g is the exact power,
    //     psi(P) = psi_Toth(P) + ∫_0^P T(p) (g - 1) / p dp,
    // the first term closed as above. With v = -ln(1 - b3 p), g = e^{n v} has no
    // pole, and in ln v the second integrand is
    //     T(p) (e^{n v} - 1) v / (e^v - 1),
    // smooth and falling at least as fast as v below its peak. A Gauss rule on
    // ten decades therefore converges fast; below them the integrand is a power
    // of v of at least one, and its value bounds the tail (below 1e-10 of psi).
    // Above p_c, g is linear and the rest is an increment in ln p.
    double TothAdLoading(const double* c, double P) {
      const double bp = c[1] * P;
      return c[0] * bp / std::pow(1.0 + std::pow(bp, c[2]), 1.0 / c[2]) * TothAdFactor(c[3] * P, c[4]).g;
    }
    double TothAdPsi(const double* c, double P) {  // P <= p_c
      const double n = c[4], V = -std::log1p(-c[3] * P);
      double correction = 0.0;
      if (n > 0.0 && V > 0.0) {
        auto integrand = [&](double v) {
          const double p = -std::expm1(-v) / c[3], bp = c[1] * p;
          return c[0] * bp / std::pow(1.0 + std::pow(bp, c[2]), 1.0 / c[2]) * std::expm1(n * v) * v / std::expm1(v);
        };
        // For f > 1 the singularities of the Toth term, at a distance pi / f
        // from the real axis, need shorter panels.
        const auto& g = Gauss();
        const int panels = static_cast<int>(std::ceil(std::min(std::max(c[2], 1.0), 10.0)));
        const double half = 0.5 * kLogWindow / panels;
        for (int k = 0; k < panels; ++k) {
          const double mid = std::log(V) - (2 * k + 1) * half;
          for (int i = 0; i < kGaussN; ++i) correction += half * g.w[i] * integrand(std::exp(mid + half * g.x[i]));
        }
        correction += integrand(V * std::exp(-kLogWindow));
      }
      return TothSpreadingPressure(c, P) + correction;
    }

    // ---- anchored increments of the quadrature (SolveIast) -----------------------
    //
    // One IAST solve inverts psi_i many times (a Newton iteration in ln P per
    // component per outer iteration, each step a full 48-node quadrature over
    // ten decades). The pressures visited in one solve are close together, so
    // SolveIast keeps per component an anchor (s_a = ln P_a, psi(P_a)) from a
    // full quadrature and evaluates psi elsewhere as
    //     psi(e^s) = psi(P_a) + ∫_{s_a}^{s} q(e^u) du
    // by a short Gauss-Legendre rule. In u the integrand of the
    // Redlich-Peterson kind is analytic except where (b e^u)^v = -1, at an
    // imaginary distance pi / v from the real axis, so on chunks of length at
    // most h = 2 / max(1, v) a 16-node rule is exact to roundoff (the Bernstein
    // ellipse parameter is at least 6.4, an error below 6.4^-32), and shorter
    // chunks need fewer nodes (8 up to h / 4, 4 up to h / 50). The increment
    // is exact to roundoff, so the anchored psi equals the full quadrature to
    // roundoff, and the solve's result is unchanged to its own tolerance.

    // The chunk length h for a kind whose psi is a quadrature (Redlich-Peterson,
    // Toth-Aranovich-Donohue), 0 otherwise (no anchoring: the closed forms are as
    // cheap as an increment).
    double AnchorChunk(const PureIsotherm& iso) {
      if (iso.kind == IsothermType::INERT) return 0.0;
      switch (FamilyOf(iso.kind)) {
        case Family::RedlichPeterson: {
          const double v = iso.c[2];
          return (v > 0.0 && std::isfinite(v)) ? 2.0 / std::max(1.0, v) : 0.0;
        }
        case Family::TothAd: {
          // The Toth term as above, and the pole of g at ln p = -ln b3, at a
          // real distance of at least -ln u_c from the exact branch.
          const double f = iso.c[2];
          return (f > 0.0 && std::isfinite(f)) ? std::min(2.0 / std::max(1.0, f), -0.5 * std::log(TothAdLimit(iso.c[4])))
                                               : 0.0;
        }
        default: return 0.0;
      }
    }
    // The pressure [Pa] of a kink in q'(p), which no increment may cross
    // (infinite: none).
    double KinkPressure(const PureIsotherm& iso) {
      return iso.kind == IsothermType::TOTH_AD && iso.c[3] > 0.0 ? TothAdLimit(iso.c[4]) / iso.c[3] : kInf;
    }

    template <int N>
    double GaussChunk(const PureIsotherm& iso, double u0, double u1) {
      static const GaussRule<N> g;
      const double half = 0.5 * (u1 - u0), mid = 0.5 * (u1 + u0);
      double sum = 0.0;
      for (int i = 0; i < N; ++i) sum += g.w[i] * RawLoading(iso, std::exp(mid + half * g.x[i]));
      return half * sum;
    }

    // ∫_{u0}^{u1} q(e^u) du in chunks of length at most h.
    double QuadratureIncrement(const PureIsotherm& iso, double u0, double u1, double h) {
      const double L = u1 - u0;
      if (L == 0.0) return 0.0;
      const int m = std::max(1, static_cast<int>(std::ceil(std::abs(L) / h)));
      const double l = L / m, al = std::abs(l);
      double sum = 0.0;
      for (int j = 0; j < m; ++j) {
        const double a = u0 + j * l, b = (j + 1 == m) ? u1 : a + l;
        if (al <= 0.02 * h) sum += GaussChunk<4>(iso, a, b);
        else if (al <= 0.25 * h) sum += GaussChunk<8>(iso, a, b);
        else sum += GaussChunk<16>(iso, a, b);
      }
      return sum;
    }

    // psi(P), s = ln P, from the anchor when it is within two chunks (an
    // increment costs at most 32 loadings, a full quadrature 49); otherwise
    // the full quadrature, which becomes the new anchor.
    double AnchoredPsi(const PureIsotherm& iso, double P, double s, IastPsiAnchor* anchor) {
      const double h = anchor ? AnchorChunk(iso) : 0.0;
      if (h > 0.0 && std::isfinite(anchor->s) && std::abs(s - anchor->s) <= 2.0 * h &&
          (P > KinkPressure(iso)) == (std::exp(anchor->s) > KinkPressure(iso))) {
        // Move the anchor along: the next point (a Newton iterate, or the
        // next outer iteration's P°) is usually closer to this one.
        const double psi = anchor->psi + QuadratureIncrement(iso, anchor->s, s, h);
        // The multilayer factor makes psi fall by orders of magnitude over a
        // few steps. The roundoff of the anchor would then dominate, so a full
        // integration replaces it.
        if (iso.kind != IsothermType::TOTH_AD || psi >= 0.5 * anchor->psi_full) {
          anchor->psi = psi;
          anchor->s = s;
          return psi;
        }
      }
      const double psi = RawPsi(iso, P);
      if (h > 0.0 && std::isfinite(psi) && std::isfinite(s)) {
        anchor->s = s;
        anchor->psi = anchor->psi_full = psi;
      }
      return psi;
    }

    // Henry's constant lim_{p->0} q/p where the kind has one (the start of the
    // numeric inversion); a finite-pressure secant otherwise.
    double HenryConstant(const PureIsotherm& iso) {
      switch (FamilyOf(iso.kind)) {
        case Family::DualSiteLangmuir: return iso.c[0] * iso.c[1] + iso.c[2] * iso.c[3];
        case Family::RedlichPeterson: return iso.c[0];
        case Family::Toth:
        case Family::TothAd:
        case Family::MultiSiteLangmuir: return iso.c[0] * iso.c[1];
        case Family::Gab: return iso.c[0] * iso.c[1] * iso.c[2] * iso.c[3];
        case Family::CubicLangmuir:
          if (CubicHenry(iso.c) > 0.0) return CubicHenry(iso.c);
          [[fallthrough]];
        default: {
          const double p = 1e-3;
          return RawLoading(iso, p) / p;
        }
      }
    }

    // P° with psi(P°) = psi by Newton in s = ln P: f(s) = psi(e^s) - psi is
    // increasing and convex (f' = q(e^s) > 0, f'' = p q'(p) > 0), so from any
    // start the first step lands at or right of the root and the iteration then
    // descends monotonically. Steps are capped so a start far to the left (the
    // Henry estimate is a lower bound) cannot overflow.
    double InvertByNewton(const PureIsotherm& iso, double psi, double guess, IastPsiAnchor* anchor = nullptr) {
      double s;
      if (guess > 0.0 && std::isfinite(guess)) {
        s = std::log(guess);
      } else {
        const double K = HenryConstant(iso);
        s = (K > 0.0 && std::isfinite(K)) ? std::log(std::max(psi / K, 1e-300)) : 0.0;
      }
      s = std::min(s, 700.0);
      double best_P = kNaN, best_err = kInf;
      for (int it = 0; it < 200; ++it) {
        const double P = std::exp(s);
        const double f = AnchoredPsi(iso, P, s, anchor) - psi;
        if (!std::isfinite(f)) break;
        const double err = std::abs(f) / psi;
        if (err < best_err) { best_err = err; best_P = P; }
        if (err <= 1e-14) return P;
        const double q = RawLoading(iso, P);
        if (!(q > 0.0)) break;
        double ds = -f / q;
        if (ds > 10.0) ds = 10.0;
        if (ds < -10.0) ds = -10.0;
        s = std::min(s + ds, 700.0);
        if (std::abs(ds) < 1e-15) break;
      }
      // Roundoff in the quadrature can keep |f| just above the target: accept
      // the best iterate when it is converged for every practical purpose.
      return (best_err <= 1e-9) ? best_P : kNaN;
    }

  }  // namespace

  std::string IastFreundlichExponentError(IsothermType kind, const double* p, const std::string& component) {
    double n;
    if (kind == IsothermType::FREUNDLICH) n = 1.0 / p[1];        // a, v
    else if (kind == IsothermType::FREUNDLICH_C) n = p[1];       // K_f, n
    else return {};
    if (n >= kIastMinFreundlichExponent || !std::isfinite(n)) return {};
    std::ostringstream ss;
    ss << "the " << component << " isotherm (" << IsothermKindString(kind) << ") has the exponent n = " << n
       << ", below " << kIastMinFreundlichExponent
       << ", which the IAST mixing rule does not accept: its dilute continuation would need a Henry slope"
          " too steep to integrate. Use a Sips isotherm (Freundlich is its low-loading limit) or the mixing"
          " rule none";
    return ss.str();
  }

  PureIsothermRef ResolvePureIsotherm(IIsotherm* iso, const std::string& component) {
    PureIsothermRef ref;
    if (!iso) return ref;
    const IsothermType kind = iso->GetIsothermType();
    if (kind == IsothermType::INERT) return ref;
    const auto fields = IsothermFields(iso, component);
    if (fields.empty()) return ref;  // no parameters for this component: inert
    (void)FamilyOf(kind);  // throws for a kind without an IAST form
    // A dual-site Langmuir with its water factors set reads the adsorbed
    // water loading: no pure isotherm IAST could mix. The deck checks reject
    // it first (CheckLayerComposition); this guards direct callers.
    if (IsothermUsesWaterLoading(iso, component))
      throw std::invalid_argument("the " + component + " isotherm (" + IsothermKindString(kind) +
                                  ") has water factors set (lambda1, lambda2, gamma2), so its loading depends on the"
                                  " adsorbed water loading and it cannot be used with the IAST mixing rule; use the"
                                  " mixing rule none");
    ref.kind = kind;
    ref.component = component;
    for (size_t i = 0; i < fields.size() && i < std::size(ref.p); ++i) ref.p[i] = fields[i].second->Get();
    const std::string error = IastFreundlichExponentError(kind, ref.p, component);
    if (!error.empty()) throw std::invalid_argument(error);
    return ref;
  }

  PureIsotherm PreparePureIsotherm(const PureIsothermRef& ref, double T, bool liquid) {
    using K = IsothermType;
    const double R = constants::kIdealGasConstant;
    const double RT = R * T;
    // The concentration per "pressure" unit of the solve: 1 / (R T) on a gas,
    // 1 on a liquid (the solve's pressure is then C).
    const double per_c = liquid ? 1.0 : RT;
    const double* p = ref.p;
    PureIsotherm iso;
    iso.kind = ref.kind;
    double* c = iso.c;
    switch (ref.kind) {
      case K::INERT:
        break;
      case K::HENRY:  // k, Q
        c[0] = p[0] * std::exp(p[1] / RT);
        break;
      case K::SINGLE_SITE_LANGMUIR_P:
      case K::EXTENDED_SINGLE_SITE_LANGMUIR_P:  // m1, b1, q1
        c[0] = p[0];
        c[1] = p[1] * std::exp(p[2] / RT);
        break;
      case K::SINGLE_SITE_LANGMUIR_C:
      case K::EXTENDED_SINGLE_SITE_LANGMUIR_C:  // m1, b1, q1 on c = P/(RT)
        c[0] = p[0];
        c[1] = liquid ? p[1] * std::exp(p[2] / RT) : p[1] * std::exp(p[2] / RT) / RT;
        break;
      case K::DUAL_SITE_LANGMUIR_P:
      case K::EXTENDED_DUAL_SITE_LANGMUIR_P:  // m1, b1, q1, m2, b2, q2
        c[0] = p[0];
        c[1] = p[1] * std::exp(p[2] / RT);
        c[2] = p[3];
        c[3] = p[4] * std::exp(p[5] / RT);
        break;
      case K::DUAL_SITE_LANGMUIR_C:
      case K::EXTENDED_DUAL_SITE_LANGMUIR_C:
        c[0] = p[0];
        c[1] = liquid ? p[1] * std::exp(p[2] / RT) : p[1] * std::exp(p[2] / RT) / RT;
        c[2] = p[3];
        c[3] = liquid ? p[4] * std::exp(p[5] / RT) : p[4] * std::exp(p[5] / RT) / RT;
        break;
      case K::FREUNDLICH:  // a, v
        c[0] = p[0];
        c[1] = 1.0 / p[1];
        break;
      case K::FREUNDLICH_C:  // K_f, n: K_f c^n = (K_f^(1/n) c)^n with c = P / per_c
        c[0] = std::pow(p[0], 1.0 / p[1]) / per_c;
        c[1] = p[1];
        break;
      case K::SIPS:  // q_sat, b, v
      case K::TOTH:  // q_sat, b, v (c2 = v itself for Toth)
        c[0] = p[0];
        c[1] = p[1];
        c[2] = (ref.kind == K::SIPS) ? 1.0 / p[2] : p[2];
        break;
      case K::SIPS_2:
      case K::EXTENDED_SIPS_2: {  // A1, A2, B1, B2, C1, C2, T_ref
        const double T_ref = p[6];
        c[0] = p[0] * std::exp(p[1] * ((T / T_ref) - 1.0));
        c[1] = p[2] * std::exp(p[3] / RT);
        c[2] = p[4] + p[5] * ((T / T_ref) - 1.0);
        break;
      }
      case K::ARRHENIUS_SIPS:  // n_inf_a, n_inf_b, k_A, k_B, c_ref, c_amp, c_beta, c_Tref
        c[0] = p[0] * std::exp(p[1] / RT);
        c[1] = p[2] * std::exp(p[3] / RT);
        c[2] = p[4] + p[5] * (2.0 / std::numbers::pi) * std::atan(p[6] * (T - p[7]));
        break;
      case K::EXTENDED_LANGMUIR_FREUNDLICH: {  // k1, k2, k3, k4, k5, k6, P_ref
        // b (P / P_ref)^n = (b^{1/n} P / P_ref)^n: a Sips term with
        // affinity b^{1/n} / P_ref [1/Pa] and exponent n.
        const double n = 1.0 / (p[4] + p[5] / T);
        c[0] = p[0] + p[1] * T;
        c[1] = std::pow(p[2] * std::exp(p[3] / T), 1.0 / n) / p[6];
        c[2] = n;
        break;
      }
      case K::DUAL_SITE_SIPS:  // q_sat1, b1, v1, q_sat2, b2, v2
        c[0] = p[0]; c[1] = p[1]; c[2] = 1.0 / p[2];
        c[3] = p[3]; c[4] = p[4]; c[5] = 1.0 / p[5];
        break;
      case K::ANTI_LANGMUIR:  // a, b
        c[0] = p[0];
        c[1] = p[1];
        break;
      case K::REDLICH_PETERSON:  // a, b, v
        c[0] = p[0];
        c[1] = p[1];
        c[2] = p[2];
        break;
      case K::TOTH_2: {  // q_sat, x, T_0, b0, dH0, w0, alpha
        const double T_0 = p[2];
        c[0] = p[0] * std::exp(p[1] * (1.0 - T / T_0));
        c[1] = p[3] * std::exp(p[4] / (R * T_0) * (T_0 / T - 1.0));
        c[2] = p[5] + p[6] * (1.0 - T_0 / T);
        break;
      }
      case K::TOTH_AD: {  // q_m, T_0, b2_0, Q2, f0, alpha, b3_0, Q3, n (TothAdConstantsAt)
        const double T_0 = p[1], x = (T_0 / T - 1.0) / (R * T_0);
        c[0] = p[0];
        c[1] = p[2] * std::exp(p[3] * x);
        c[2] = p[4] + p[5] * (1.0 - T_0 / T);
        c[3] = p[6] * std::exp(p[7] * x);
        c[4] = p[8];
        break;
      }
      case K::GAB:  // q_m0, dH_m, C0, dH_C, K0, dH_K
        c[0] = p[0] * std::exp(p[1] / RT);
        c[1] = p[2] * std::exp(p[3] / RT);
        c[2] = p[4] * std::exp(p[5] / RT);
        c[3] = 1.0 / SaturationPressure(ref.component, T);
        break;
      case K::GAB_YOUNG: {  // q_m, C_E, D, F, G, E10_A, E10_B
        const double E1 = p[1] - std::exp(p[2] * T);
        const double E2_9 = p[3] + p[4] * T;
        const double E10 = p[5] + p[6] * T;
        c[0] = p[0];
        c[1] = std::exp((E1 - E10) / RT);
        c[2] = std::exp((E2_9 - E10) / RT);
        c[3] = 1.0 / SaturationPressure(ref.component, T);
        break;
      }
      case K::MULTI_SITE_LANGMUIR_P:
      case K::EXTENDED_MULTI_SITE_LANGMUIR_P:  // q_max, K0, dH, a
        c[0] = p[0];
        c[1] = p[1] * std::exp(p[2] / RT);
        c[2] = p[3];
        break;
      case K::CUBIC_LANGMUIR: {  // q_sb, b0_1, b0_2, b0_3, dU1, q_sd, d0, dU2 on C = P/(RT)
        const double e1 = std::exp(-p[4] / RT);
        c[0] = p[0];
        c[1] = p[1] * e1 / RT;
        c[2] = p[2] * e1 / (RT * RT);
        c[3] = p[3] * e1 / (RT * RT * RT);
        c[4] = p[5];
        c[5] = p[6] * std::exp(-p[7] / RT) / RT;
        break;
      }
      default:
        (void)FamilyOf(ref.kind);  // throws for a kind without an IAST form
        break;
    }
    return iso;
  }

  PureIsotherm PreparePureIsotherm(IIsotherm* iso, const std::string& component, double T) {
    return PreparePureIsotherm(ResolvePureIsotherm(iso, component), T);
  }

  namespace {
    // ---- trace continuation of a steep Sips term (SolveIast) -------------------
    //
    // A Sips term q = qs z / (1 + z), z = (b p)^n, with n < 1 has an infinite
    // slope q/p at p -> 0, and so does everything IAST builds from it: a
    // component absent from the gas (y <= 0 ahead of a front) takes the dilute
    // loading y P q_T / P°(psi), and P°(psi) -> 0 faster than psi as psi -> 0,
    // so at the edge of a bed that starts in an inert gas a mole fraction of
    // -1e-14 gave loadings of order -1e7 mol/kg and the integrator failed. The
    // competitive Sips kinds continue the power below a small mole fraction
    // (isotherm.cpp, kSipsTraceY0); SolveIast does the same for the pure term
    // below p0 = kIastTraceY0 * P (P the total pressure), with
    //     q = A t / (1 + B t)^k,   t = p / p0,   0 < k <= 1,
    // whose three constants give the Sips value and slope at p0 (C1, so the
    // Newton iteration sees no kink) and the Sips spreading pressure at p0:
    //     psi(p0) = ∫_0^p0 q/p dp = (qs / n) ln(1 + z0).
    // The loading is monotone with the finite Henry slope A / p0, and psi above
    // p0 is the Sips closed form unchanged, so every IAST loading whose
    // fictitious pressures are at or above p0 (every component with y >= 1e-4)
    // is the exact IAST solution. The continuation's psi and inverse are closed
    // forms too. Stored in c3 = p0, c4 = B, c5 = k (0 = no continuation).
    // Dual-site Sips continues each site with n < 1 the same way, with its own
    // constants in c6-c8 (site 1) and c9-c11 (site 2); its psi stays the sum of
    // the two site integrals, exact above p0.
    //
    // The threshold is 1e-4, not the competitive kinds' 1e-5: matching the
    // spreading pressure puts the continuation's weight near p = 0, so its
    // Henry slope A / p0 is steeper than a plain C1 quadratic's (about 100x
    // at 1e-5 for n = 0.425), and at 1e-5 a Streb 2021 breakthrough crawled
    // (0.1 s of 4100 s in a minute of run time). At 1e-4 and at 1e-3 the nine
    // Streb runs give the same outlet and temperature metrics to 0.1 %.
    constexpr double kIastTraceY0 = 1e-4;

    // Mole fractions at or below this are treated as absent (the dilute,
    // first-order limit of IAST, exact to this order). The integrator's
    // decaying front toes reach subnormal values (5e-321 seen), where the
    // spreading pressure and its inverse underflow and the full solve fails.
    constexpr double kIastMinMoleFraction = 1e-150;

    struct SipsTrace {
      double p0, A, B, k, psi0;
    };

    // A Sips term is c = (qs, b, n); its continuation is tr = (p0, B, k).
    bool HasSipsTrace(const double* tr) { return tr[0] > 0.0; }

    SipsTrace SipsTraceOf(const double* c, const double* tr) {
      SipsTrace t;
      t.p0 = tr[0];
      t.B = tr[1];
      t.k = tr[2];
      const double z0 = std::pow(c[1] * t.p0, c[2]);
      t.A = c[0] * z0 / (1.0 + z0) * std::pow(1.0 + t.B, t.k);
      t.psi0 = c[0] / c[2] * std::log1p(z0);
      return t;
    }

    // ∫_0^t dt' / (1 + B t')^k = [(1 + B t)^(1-k) - 1] / (B (1 - k)), and its
    // k -> 1 limit ln(1 + B t) / B.
    double TraceIntegral(double B, double k, double t) {
      const double L = std::log1p(B * t);
      const double m = 1.0 - k;
      return std::abs(m * L) < 1e-8 ? L * (1.0 + 0.5 * m * L) / B : std::expm1(m * L) / (B * m);
    }

    // B and k of the continuation of the Sips term c (qs, b, n < 1) below p0.
    // Value and slope at t = 1 give A = q0 (1 + B)^k and k B / (1 + B) = 1 - s,
    // s = n / (1 + z0) the log-slope of the Sips term; the spreading pressure
    // then fixes B: R(B) = (1 + B)^k TraceIntegral(B, k, 1) = psi0 / q0. R runs
    // from ln(1/s) / (1 - s) at k = 1 (B = (1 - s) / s) to 1/s as B -> inf, and
    // psi0 / q0 = (1 + z0) ln(1 + z0) / (n z0) lies in between for n < 1.
    // Solved by the Illinois method in ln B. Returns false when it does not
    // bracket (then the term is left exact).
    bool SolveSipsTrace(const double* c, double p0, double& B, double& k) {
      const double n = c[2];
      const double z0 = std::pow(c[1] * p0, n);
      if (!(n > 0.0 && n < 1.0) || !(z0 > 0.0) || !std::isfinite(z0)) return false;
      const double s = n / (1.0 + z0);
      const double target = (1.0 + z0) * std::log1p(z0) / (n * z0);
      auto f = [&](double u, double& kk) {
        const double b = std::exp(u);
        kk = std::min(1.0, (1.0 - s) * (1.0 + b) / b);
        return std::pow(1.0 + b, kk) * TraceIntegral(b, kk, 1.0) / target - 1.0;
      };
      double k_lo = 1.0, k_hi = 1.0;
      double u_lo = std::log((1.0 - s) / s), u_hi = u_lo + 60.0;
      double f_lo = f(u_lo, k_lo), f_hi = f(u_hi, k_hi);
      if (!(f_lo < 0.0 && f_hi > 0.0)) return false;
      int side = 0;
      for (int it = 0; it < 200; ++it) {
        const double u = (u_lo * f_hi - u_hi * f_lo) / (f_hi - f_lo);
        double kk;
        const double fu = f(u, kk);
        if (std::abs(fu) <= 1e-14 || u_hi - u_lo <= 1e-14 * std::abs(u)) {
          B = std::exp(u);
          k = kk;
          return true;
        }
        if (fu < 0.0) {
          u_lo = u; f_lo = fu;
          if (side == -1) f_hi *= 0.5;
          side = -1;
        } else {
          u_hi = u; f_hi = fu;
          if (side == 1) f_lo *= 0.5;
          side = 1;
        }
      }
      return false;
    }

    // Loading, spreading pressure and Henry slope of one Sips term c with its
    // continuation tr (exact where tr is unset or P >= p0).
    double SipsTermLoading(const double* c, const double* tr, double P) {
      if (HasSipsTrace(tr) && P < tr[0]) {
        const SipsTrace t = SipsTraceOf(c, tr);
        const double tau = P / t.p0;
        return t.A * tau / std::pow(1.0 + t.B * tau, t.k);
      }
      const double z = std::pow(c[1] * P, c[2]);
      return c[0] * z / (1.0 + z);
    }
    double SipsTermPsi(const double* c, const double* tr, double P) {
      if (HasSipsTrace(tr) && P < tr[0]) {
        const SipsTrace t = SipsTraceOf(c, tr);
        return t.A * TraceIntegral(t.B, t.k, P / t.p0);
      }
      return c[0] / c[2] * std::log1p(std::pow(c[1] * P, c[2]));
    }
    double SipsTermDiluteSlope(const double* c, const double* tr) {
      if (HasSipsTrace(tr)) return SipsTraceOf(c, tr).A / tr[0];
      // lim q/p of qs (b p)^n: qs b for n = 1, 0 for n > 1, and infinite for
      // n < 1, reported as 0 (no linear extension below y = 0).
      return c[2] == 1.0 ? c[0] * c[1] : 0.0;
    }
    // ---- trace continuation of a Freundlich term with n < 1 (SolveIast) -------
    //
    // A power law q = q0 t^n (t = p / p0, q0 = (a p0)^n) has no continuation
    // of the Sips form above: its spreading-pressure ratio psi(p0) / q0 = 1/n
    // is the supremum of that family. Any bounded-slope continuation that keeps
    // psi(p0) exact must rise above t^n somewhere, so below p0 = kIastTraceY0 P
    // the term is a Langmuir term plus a Henry term,
    //     q = q0 [A t / (1 + B t) + C t],
    //     psi = q0 [A ln(1 + B t) / B + C t],
    // with value, slope and spreading pressure matched at t = 1 (C1, and psi
    // above p0 is the power law's own, so the solve is exact IAST for every
    // y >= 1e-4 as for Sips). Value and slope give A = (1 - n)(1 + B)^2 / B and
    // C = 1 - (1 - n)(1 + B) / B; the spreading pressure then fixes x = 1 + B by
    //     h(x) = x [x ln x - (x - 1)] / (x - 1)^2 = 1 / n,
    // h rising from 1/2 at x = 1 (through h(1/n) < 1/n, where C = 0) to
    // infinity, so B exists for every 0 < n < 1 with A, C > 0: the loading is
    // monotone with the finite Henry slope q0 (A + C) / p0 = q0 (1 + (1 - n) x) / p0
    // (about 8 at n = 0.5, 48 at 0.3, 315 at 0.2: steep for small n, which
    // is why IAST refuses n < kIastMinFreundlichExponent).
    // Stored in c2 = p0, c3 = B, c4 = q0 A, c5 = q0 C, c6 = q0 (0 = none).
    bool HasFreundlichTrace(const double* c) { return c[2] > 0.0; }

    // h(e^u) - 1/n of the comment above, with xu - B by its series for small u.
    double FreundlichTraceResidual(double u, double n) {
      const double B = std::expm1(u), x = 1.0 + B;
      const double d = u < 1e-3 ? u * u * (0.5 + u * (1.0 / 3 + u * (1.0 / 8 + u / 30))) : x * u - B;
      return x * d / (B * B) - 1.0 / n;
    }

    // B of the continuation for exponent n in (0, 1), by the Illinois method in
    // u = ln(1 + B) on [ln(1/n), 1/n + 3] (h(x) < ln x near its top). Returns
    // false if it does not bracket or converge (the term is then left exact).
    bool SolveFreundlichTrace(double n, double& B) {
      if (!(n > 0.0 && n < 1.0)) return false;
      double u_lo = std::log(1.0 / n), u_hi = 1.0 / n + 3.0;
      double f_lo = FreundlichTraceResidual(u_lo, n), f_hi = FreundlichTraceResidual(u_hi, n);
      if (!(f_lo < 0.0 && f_hi > 0.0)) return false;
      int side = 0;
      for (int it = 0; it < 200; ++it) {
        const double u = (u_lo * f_hi - u_hi * f_lo) / (f_hi - f_lo);
        const double fu = FreundlichTraceResidual(u, n);
        if (std::abs(fu) <= 1e-15 / n || u_hi - u_lo <= 1e-15 * u) {
          B = std::expm1(u);
          return std::isfinite(B) && B > 0.0;
        }
        if (fu < 0.0) {
          u_lo = u; f_lo = fu;
          if (side == -1) f_hi *= 0.5;
          side = -1;
        } else {
          u_hi = u; f_hi = fu;
          if (side == 1) f_lo *= 0.5;
          side = 1;
        }
      }
      return false;
    }

    void ContinueFreundlichTerm(double* c, double p0) {
      const double n = c[1], q0 = std::pow(c[0] * p0, n);
      double B = 0.0;
      if (!(q0 > 0.0 && std::isfinite(q0)) || !SolveFreundlichTrace(n, B)) return;
      const double x = 1.0 + B;
      c[2] = p0;
      c[3] = B;
      c[4] = q0 * (1.0 - n) * x * x / B;
      c[5] = q0 * (1.0 - (1.0 - n) * x / B);
      c[6] = q0;
    }

    double FreundlichLoading(const double* c, double P) {
      if (HasFreundlichTrace(c) && P < c[2]) {
        const double t = P / c[2];
        return c[4] * t / (1.0 + c[3] * t) + c[5] * t;
      }
      return std::pow(c[0] * P, c[1]);
    }
    double FreundlichPsi(const double* c, double P) {
      if (HasFreundlichTrace(c) && P < c[2]) {
        const double t = P / c[2];
        return c[4] * std::log1p(c[3] * t) / c[3] + c[5] * t;
      }
      return std::pow(c[0] * P, c[1]) / c[1];
    }
    double FreundlichInverse(const double* c, double psi) {
      if (HasFreundlichTrace(c) && psi < c[6] / c[1]) {
        // Newton in t on the increasing, concave psi(t) from t = 0: every
        // iterate stays left of the root and rises to it.
        double t = 0.0;
        for (int it = 0; it < 100; ++it) {
          const double f = c[4] * std::log1p(c[3] * t) / c[3] + c[5] * t - psi;
          const double dt = -f / (c[4] / (1.0 + c[3] * t) + c[5]);
          t += dt;
          if (std::abs(dt) <= 1e-16 * t) break;
        }
        return std::min(t, 1.0) * c[2];
      }
      return std::pow(c[1] * psi, 1.0 / c[1]) / c[0];
    }

    // Whether the term has an infinite Henry slope and no continuation yet,
    // and setting one below p0 (left exact if SolveSipsTrace fails).
    bool SipsTermNeedsTrace(const double* c, const double* tr) { return c[2] < 1.0 && !HasSipsTrace(tr); }
    void ContinueSipsTerm(const double* c, double* tr, double p0) {
      double B = 0.0, k = 0.0;
      if (SolveSipsTrace(c, p0, B, k)) {
        tr[0] = p0;
        tr[1] = B;
        tr[2] = k;
      }
    }
  }  // namespace

  namespace {
  double RawLoading(const PureIsotherm& iso, double P) {
    const double* c = iso.c;
    switch (FamilyOf(iso.kind)) {
      case Family::None:  // FamilyOf never returns it
      case Family::Inert: return 0.0;
      case Family::Henry: return c[0] * P;
      case Family::Langmuir: {
        const double BP = c[1] * P;
        return c[0] * BP / (1.0 + BP);
      }
      case Family::DualSiteLangmuir: {
        const double B1P = c[1] * P, B2P = c[3] * P;
        return c[0] * B1P / (1.0 + B1P) + c[2] * B2P / (1.0 + B2P);
      }
      case Family::Freundlich: return FreundlichLoading(c, P);
      case Family::Sips: return SipsTermLoading(c, c + 3, P);
      case Family::DualSiteSips: return SipsTermLoading(c, c + 6, P) + SipsTermLoading(c + 3, c + 9, P);
      case Family::AntiLangmuir: return c[0] * P / (1.0 - c[1] * P);
      case Family::RedlichPeterson: return c[0] * P / (1.0 + std::pow(c[1] * P, c[2]));
      case Family::Toth: {
        const double bp = c[1] * P;
        return c[0] * bp / std::pow(1.0 + std::pow(bp, c[2]), 1.0 / c[2]);
      }
      case Family::Gab: return GabLoading(c[0], c[1], c[2], c[3] * P);
      case Family::MultiSiteLangmuir: return c[0] * MultiSiteCoverage(c, P);
      case Family::TothAd: return TothAdLoading(c, P);
      case Family::CubicLangmuir: {
        if (!(P > 0.0)) return CubicHenry(c) * P;
        const double q = CubicRaw(c, P);
        return q > 0.0 ? q : 0.0;
      }
    }
    return 0.0;
  }

  double RawPsi(const PureIsotherm& iso, double P) {
    if (std::isnan(P)) return kNaN;
    if (!(P > 0.0)) return 0.0;
    const double* c = iso.c;
    switch (FamilyOf(iso.kind)) {
      case Family::None:  // FamilyOf never returns it
      case Family::Inert: return 0.0;
      case Family::Henry: return c[0] * P;
      case Family::Langmuir: return c[0] * std::log1p(c[1] * P);
      case Family::DualSiteLangmuir: return c[0] * std::log1p(c[1] * P) + c[2] * std::log1p(c[3] * P);
      case Family::Freundlich: return FreundlichPsi(c, P);
      case Family::Sips: return SipsTermPsi(c, c + 3, P);
      case Family::DualSiteSips: return SipsTermPsi(c, c + 6, P) + SipsTermPsi(c + 3, c + 9, P);
      case Family::AntiLangmuir: {
        if (c[1] == 0.0) return c[0] * P;
        const double bP = c[1] * P;
        if (bP >= 1.0) return kInf;
        return -(c[0] / c[1]) * std::log1p(-bP);
      }
      case Family::RedlichPeterson: return SpreadingPressureByQuadrature(iso, P);
      case Family::Toth: return TothSpreadingPressure(c, P);
      case Family::Gab: return GabSpreadingPressure(c[0], c[1], c[2], c[3] * P);
      case Family::MultiSiteLangmuir: return MultiSitePsi(c, P);
      case Family::TothAd: {
        const double p_c = KinkPressure(iso);
        if (P <= p_c) return TothAdPsi(c, P);
        if (!std::isfinite(P)) return kInf;
        return TothAdPsi(c, p_c) + QuadratureIncrement(iso, std::log(p_c), std::log(P), 2.0 / std::max(1.0, c[2]));
      }
      case Family::CubicLangmuir:
        // Closed form while the loading is non-negative from 0 to P (a
        // positive Henry slope; a parameter set with a negative raw loading
        // at small P is floored there, and the deck checks warn): quadrature
        // of the floored loading otherwise.
        if (CubicHenry(c) > 0.0) return CubicPsi(c, P);
        return SpreadingPressureByQuadrature(iso, P);
    }
    return 0.0;
  }

  double RawInvert(const PureIsotherm& iso, double psi, double guess) {
    if (std::isnan(psi)) return kNaN;
    if (!(psi > 0.0)) return 0.0;
    const double* c = iso.c;
    switch (FamilyOf(iso.kind)) {
      case Family::None:  // FamilyOf never returns it
      case Family::Inert: return kInf;  // never reached at any pressure
      case Family::Henry: return psi / c[0];
      case Family::Langmuir: return std::expm1(psi / c[0]) / c[1];
      case Family::Freundlich: return FreundlichInverse(c, psi);
      case Family::Sips:
        if (HasSipsTrace(c + 3)) {
          const SipsTrace t = SipsTraceOf(c, c + 3);
          if (psi < t.psi0) {
            // Invert A TraceIntegral(B, k, tau) = psi.
            const double m = 1.0 - t.k, r = psi * t.B / t.A;
            const double L = std::abs(m) < 1e-12 ? r : std::log1p(m * r) / m;
            return t.p0 * std::expm1(L) / t.B;
          }
        }
        return std::pow(std::expm1(c[2] * psi / c[0]), 1.0 / c[2]) / c[1];
      case Family::AntiLangmuir:
        return (c[1] == 0.0) ? psi / c[0] : -std::expm1(-c[1] * psi / c[0]) / c[1];
      case Family::DualSiteLangmuir:
      case Family::DualSiteSips:
      case Family::RedlichPeterson:
      case Family::Toth:
      case Family::Gab:
      case Family::CubicLangmuir:
      case Family::MultiSiteLangmuir:
      case Family::TothAd:
        return InvertByNewton(iso, psi, guess);
    }
    return kNaN;
  }

  double RawDiluteSlope(const PureIsotherm& iso);
  }  // namespace

  // The public forms apply the capacity scale of PureIsotherm (1 is exact:
  // x * 1.0 and x / 1.0 give x bit for bit).
  double PureLoading(const PureIsotherm& iso, double P) { return iso.scale * RawLoading(iso, P); }
  double ReducedSpreadingPressure(const PureIsotherm& iso, double P) { return iso.scale * RawPsi(iso, P); }
  double InvertSpreadingPressure(const PureIsotherm& iso, double psi, double guess) {
    return RawInvert(iso, psi / iso.scale, guess);
  }
  double DiluteSlope(const PureIsotherm& iso) { return iso.scale * RawDiluteSlope(iso); }

  double ReducedSpreadingPressure(IIsotherm* iso, const std::string& component, double T, double P) {
    return ReducedSpreadingPressure(PreparePureIsotherm(iso, component, T), P);
  }

  namespace {
  double RawDiluteSlope(const PureIsotherm& iso) {
    const double* c = iso.c;
    // lim q/p of scale * p^n as p -> 0: the scale for n = 1, 0 for n > 1, and
    // infinite for n < 1, reported as 0 (no linear extension below y = 0).
    auto power_law = [](double scale, double n) { return n == 1.0 ? scale : 0.0; };
    switch (FamilyOf(iso.kind)) {
      case Family::None:  // FamilyOf never returns it
      case Family::Inert: return 0.0;
      case Family::Henry: return c[0];
      case Family::Langmuir: return c[0] * c[1];
      case Family::DualSiteLangmuir: return c[0] * c[1] + c[2] * c[3];
      case Family::Freundlich:
        if (HasFreundlichTrace(c)) return (c[4] + c[5]) / c[2];
        return power_law(c[0], c[1]);
      case Family::Sips: return SipsTermDiluteSlope(c, c + 3);
      case Family::DualSiteSips: return SipsTermDiluteSlope(c, c + 6) + SipsTermDiluteSlope(c + 3, c + 9);
      case Family::AntiLangmuir: return c[0];
      case Family::RedlichPeterson: return c[0];
      case Family::Toth:
      case Family::TothAd:
      case Family::MultiSiteLangmuir: return c[0] * c[1];
      case Family::Gab: return c[0] * c[1] * c[2] * c[3];
      case Family::CubicLangmuir: return std::max(CubicHenry(c), 0.0);
    }
    return 0.0;
  }
  }  // namespace

  namespace {
    // InvertSpreadingPressure with the solve's anchor for the quadrature kinds.
    double AnchoredInverse(const PureIsotherm& iso, double psi, double guess, IastPsiAnchor& anchor) {
      if (AnchorChunk(iso) > 0.0 && psi > 0.0 && std::isfinite(psi)) return InvertByNewton(iso, psi, guess, &anchor);
      return RawInvert(iso, psi, guess);
    }

    IastResult SolveIastCore(const PureIsotherm* isos, int n, double P, const double* y, double* q,
                             IastScratch& scratch, double psi_guess);
  }  // namespace

  IastResult SolveIast(const PureIsotherm* isos, int n, double P, const double* y, double* q,
                       IastScratch& scratch, double psi_guess) {
    // A Sips term with n < 1 (Sips family, or either dual-site Sips site) and
    // a Freundlich term with n < 1 take their trace continuations below
    // kIastTraceY0 * P (SolveSipsTrace, SolveFreundlichTrace); every other
    // isotherm is used as prepared.
    auto steep = [](const PureIsotherm& iso) {
      if (iso.kind == IsothermType::INERT) return false;
      const double* c = iso.c;
      switch (FamilyOf(iso.kind)) {
        case Family::Sips: return SipsTermNeedsTrace(c, c + 3);
        case Family::DualSiteSips: return SipsTermNeedsTrace(c, c + 6) || SipsTermNeedsTrace(c + 3, c + 9);
        case Family::Freundlich: return c[1] < 1.0 && !HasFreundlichTrace(c);
        default: return false;
      }
    };
    bool any_steep = false;
    if (P > 0.0 && std::isfinite(P))
      for (int i = 0; i < n; ++i) any_steep = any_steep || steep(isos[i]);
    if (!any_steep) return SolveIastCore(isos, n, P, y, q, scratch, psi_guess);
    thread_local std::vector<PureIsotherm> traced;
    traced.assign(isos, isos + n);
    const double p0 = kIastTraceY0 * P;
    for (auto& iso : traced) {
      if (!steep(iso)) continue;
      double* c = iso.c;
      if (FamilyOf(iso.kind) == Family::Sips) {
        ContinueSipsTerm(c, c + 3, p0);
      } else if (FamilyOf(iso.kind) == Family::Freundlich) {
        ContinueFreundlichTerm(c, p0);
      } else {
        if (SipsTermNeedsTrace(c, c + 6)) ContinueSipsTerm(c, c + 6, p0);
        if (SipsTermNeedsTrace(c + 3, c + 9)) ContinueSipsTerm(c + 3, c + 9, p0);
      }
    }
    return SolveIastCore(traced.data(), n, P, y, q, scratch, psi_guess);
  }

  namespace {
  IastResult SolveIastCore(const PureIsotherm* isos, int n, double P, const double* y, double* q,
                           IastScratch& scratch, double psi_guess) {
    IastResult result;
    if (n <= 0) { result.converged = true; return result; }
    if (scratch.p0.size() != static_cast<size_t>(n)) scratch.p0.assign(static_cast<size_t>(n), 0.0);
    scratch.q0.assign(static_cast<size_t>(n), 0.0);
    scratch.yv.assign(static_cast<size_t>(n), 0.0);
    double* p0 = scratch.p0.data();
    double* q0 = scratch.q0.data();
    double* yv = scratch.yv.data();
    scratch.anchors.assign(static_cast<size_t>(n), IastPsiAnchor{});
    IastPsiAnchor* anchor = scratch.anchors.data();

    bool bad = !std::isfinite(P);
    for (int i = 0; i < n; ++i) if (!std::isfinite(y[i])) bad = true;
    if (bad) {
      for (int i = 0; i < n; ++i) q[i] = kNaN;
      return result;
    }
    for (int i = 0; i < n; ++i) q[i] = 0.0;
    if (!(P > 0.0)) { result.converged = true; return result; }

    // Components that adsorb at all (not inert, a non-zero capacity: judged at
    // the total pressure so the choice never depends on the composition). Of
    // these, the ones in the gas (y > kIastMinMoleFraction) set the spreading
    // pressure; the rest (y <= 0, which the integrator produces ahead of a
    // front, and the vanishing positive values of a decaying front toe) get the
    // infinite-dilution limit of IAST, q_i = y_i P q_T / P_i°(psi), linear in
    // y_i. That is the first-order limit of the full solve as y_i -> 0+, so the
    // loading is continuous with a continuous slope through y_i = 0, as the
    // extended isotherms (linear in y_i) are.
    int count = 0, last = -1;
    double Y = 0.0;
    for (int i = 0; i < n; ++i) {
      // q°(P) > 0 exactly when psi(P) > 0, and costs one evaluation instead
      // of a quadrature for Redlich-Peterson.
      const bool adsorbs = isos[i].kind != IsothermType::INERT && PureLoading(isos[i], P) > 0.0;
      yv[i] = adsorbs ? y[i] : 0.0;
      if (adsorbs && y[i] > kIastMinMoleFraction) { ++count; last = i; Y += y[i]; }
    }
    auto dilute = [&](double psi, double qT) {
      for (int i = 0; i < n; ++i) {
        if (yv[i] > kIastMinMoleFraction || yv[i] == 0.0) continue;
        if (psi > 0.0) {
          const double Pi = AnchoredInverse(isos[i], psi / isos[i].scale, p0[i], anchor[i]);
          if (Pi > 0.0 && std::isfinite(Pi)) { p0[i] = Pi; q[i] = yv[i] * P * qT / Pi; }
        } else {
          q[i] = yv[i] * P * DiluteSlope(isos[i]);
        }
      }
    };
    if (count == 0) {
      dilute(0.0, 0.0);
      result.converged = true;
      return result;
    }
    if (count == 1) {
      // Raoult's analogue with x = 1: the pure isotherm at the partial pressure.
      q[last] = PureLoading(isos[last], yv[last] * P);
      result.psi = ReducedSpreadingPressure(isos[last], yv[last] * P);
      result.converged = std::isfinite(q[last]);
      dilute(result.psi, q[last]);
      return result;
    }

    // Bracket: x_i <= 1 gives P_i° >= y_i P, so psi >= psi_i(y_i P) for every i;
    // some component has x_i >= y_i / Y (both sets sum to 1), so for it
    // P_i° <= Y P and psi <= psi_i(Y P). hi is infinite only for an
    // anti-Langmuir isotherm past its pole; the search then expands upwards.
    double lo = 0.0, hi = 0.0;
    for (int i = 0; i < n; ++i) {
      if (!(yv[i] > kIastMinMoleFraction)) continue;
      const double Pl = yv[i] * P, Ph = Y * P;
      if (isos[i].kind == IsothermType::TOTH_AD) {
        // 1 <= g(p) <= g(P) for p <= P gives closed bounds of psi, in place of
        // two quadratures.
        const double* c = isos[i].c;
        lo = std::max(lo, isos[i].scale * TothSpreadingPressure(c, Pl));
        hi = std::max(hi, isos[i].scale * TothSpreadingPressure(c, Ph) * TothAdFactor(c[3] * Ph, c[4]).g);
        continue;
      }
      lo = std::max(lo, isos[i].scale * AnchoredPsi(isos[i], Pl, std::log(Pl), &anchor[i]));
      hi = std::max(hi, isos[i].scale * AnchoredPsi(isos[i], Ph, std::log(Ph), &anchor[i]));
    }
    if (!std::isfinite(lo) || std::isnan(hi)) {
      for (int i = 0; i < n; ++i) q[i] = kNaN;
      return result;
    }
    if (hi < lo) hi = lo;

    // S(psi) = sum_i x_i with x_i = y_i P / P_i°(psi). H = ln S is decreasing and
    // convex in psi (ln of a sum of exponentials of convex functions) and close
    // to linear, so Newton on H from the left of the root (S >= 1) converges
    // monotonically and fast; a start right of the root steps left at once.
    auto evaluate = [&](double psi, double& S, double& dS) {
      S = 0.0;
      dS = 0.0;
      for (int i = 0; i < n; ++i) {
        if (!(yv[i] > kIastMinMoleFraction)) continue;
        const double Pi = AnchoredInverse(isos[i], psi / isos[i].scale, p0[i], anchor[i]);
        if (Pi == kInf) {
          // The closed inverse of a small capacity overflows at a high psi
          // (hydrogen next to condensing water): the component is displaced, x = 0.
          p0[i] = std::numeric_limits<double>::max();
          q0[i] = 1.0;
          continue;
        }
        const double qi = PureLoading(isos[i], Pi);
        if (!(Pi > 0.0) || !(qi > 0.0) || !std::isfinite(Pi)) { S = kNaN; return; }
        p0[i] = Pi;
        q0[i] = qi;
        const double x = yv[i] * P / Pi;
        S += x;
        dS -= x / qi;  // d/dpsi (y P / P°) = -y P / (P° q°)
      }
    };
    auto inside = [&](double lo_, double hi_) {
      return std::isfinite(hi_) ? 0.5 * (lo_ + hi_) : 2.0 * lo_ + 1.0;
    };

    double psi = (psi_guess > 0.0 && std::isfinite(psi_guess)) ? std::min(std::max(psi_guess, lo), hi) : lo;
    if (!(psi > 0.0)) psi = inside(lo, hi);
    double S = 0.0, dS = 0.0;
    for (int it = 0; it < 100; ++it) {
      ++result.iterations;
      evaluate(psi, S, dS);
      if (std::isnan(S)) break;
      const double H = std::log(S);
      if (std::abs(H) <= 1e-14) { result.converged = true; break; }
      if (H > 0.0) lo = psi; else hi = psi;
      double next = (dS < 0.0 && std::isfinite(dS)) ? psi - H * S / dS : kNaN;
      if (!(next >= lo && next <= hi) || next == psi) {
        if (std::isfinite(hi) && hi - lo <= 4e-16 * hi) {
          // The root is pinned to the last bit: S is 1 to within roundoff.
          result.converged = std::abs(H) < 1e-12;
          break;
        }
        next = inside(lo, hi);
      } else if (std::abs(next - psi) <= 1e-15 * psi && std::abs(H) < 1e-12) {
        psi = next;
        evaluate(psi, S, dS);
        result.converged = std::isfinite(S);
        ++result.iterations;
        break;
      }
      psi = next;
    }
    result.psi = psi;
    if (!result.converged) {
      for (int i = 0; i < n; ++i) q[i] = kNaN;
      return result;
    }

    // Adsorbed-phase composition (normalised so it sums to 1 exactly, which
    // removes the last-bit residual of the iteration) and the total loading.
    double inv_qT = 0.0;
    for (int i = 0; i < n; ++i) {
      if (!(yv[i] > kIastMinMoleFraction)) continue;
      inv_qT += (yv[i] * P / p0[i]) / S / q0[i];
    }
    const double qT = 1.0 / inv_qT;
    for (int i = 0; i < n; ++i) {
      if (!(yv[i] > kIastMinMoleFraction)) continue;
      q[i] = (yv[i] * P / p0[i]) / S * qT;
    }
    dilute(psi, qT);
    return result;
  }
  }  // namespace

  IastResult EvalIastMixture(const std::vector<IIsotherm*>& isos, const std::vector<std::string>& components,
                             double T, double P, const std::vector<double>& y, std::vector<double>& q) {
    const size_t n = isos.size();
    std::vector<PureIsotherm> pure(n);
    for (size_t i = 0; i < n; ++i) pure[i] = PreparePureIsotherm(isos[i], components[i], T);
    q.assign(n, 0.0);
    std::vector<double> yv(n, 0.0);
    for (size_t i = 0; i < n && i < y.size(); ++i) yv[i] = y[i];
    IastScratch scratch;
    return SolveIast(pure.data(), static_cast<int>(n), P, yv.data(), q.data(), scratch);
  }

}  // namespace adsim
