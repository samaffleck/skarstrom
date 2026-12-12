#pragma once

// AdSlice::Residual<S>: the templated residual of the slice. Included by
// ad_slice.h; the arithmetic of each term is copied from the engine function
// named in its comment, in the same operation order, so that S = double
// reproduces the engine bit for bit.

#include <cmath>
#include <numbers>
#include <vector>

namespace adsim {

  namespace ad_slice {

    template <class S>
    struct Work {
      std::vector<S> P, dP, C, u, T, dT, Ts;
      std::vector<std::vector<S>> y, dy, yface;  // [k][n]
      std::vector<std::vector<S>> q, dq, qs;      // [slot][n]
      std::vector<S> drift, ysum;  // UpdateDispersionDrift

      template <class Vec>
      static void Load(std::vector<S>& out, const Vec& base) {
        out.resize(base.size());
        for (std::size_t i = 0; i < base.size(); ++i) out[i] = S(base[i]);
      }
    };

    template <class S>
    Work<S>& WorkFor() {
      static thread_local Work<S> w;
      return w;
    }

    inline double FaceSpacing(double dx_a, double dx_b) { return 0.5 * (dx_a + dx_b); }

    inline double FaceCoefficient(double k_a, double dx_a, double k_b, double dx_b) {
      if (k_a == k_b) return k_a;
      if (!(k_a > 0.0) || !(k_b > 0.0)) return 0.0;
      const double w_b = dx_b / (dx_a + dx_b);
      return 1.0 / ((1.0 - w_b) / k_a + w_b / k_b);
    }

  } // namespace ad_slice

  template <class S>
  void AdSlice::Residual(const S* y, const S* yp, S* res) {
    using namespace ad_slice;
    using Eos = IdealGas;
    Work<S>& w = WorkFor<S>();
    const int N = cells_;

    // Every field from its captured base, then the unknowns from (y, yp).
    Work<S>::Load(w.P, P0_);
    Work<S>::Load(w.dP, dP0_);
    Work<S>::Load(w.C, C0_);
    Work<S>::Load(w.u, u0_);
    Work<S>::Load(w.T, T0_);
    Work<S>::Load(w.dT, dT0_);
    Work<S>::Load(w.Ts, Ts0_);
    w.y.resize(n_comp_);
    w.dy.resize(n_comp_);
    w.yface.resize(n_comp_);
    for (int k = 0; k < n_comp_; ++k) {
      Work<S>::Load(w.y[k], y0_[k]);
      Work<S>::Load(w.dy[k], dy0_[k]);
      w.yface[k].resize(faces_);
    }
    const int n_slots = static_cast<int>(slots_.size());
    w.q.resize(n_slots);
    w.dq.resize(n_slots);
    w.qs.resize(n_slots);
    for (int s = 0; s < n_slots; ++s) {
      Work<S>::Load(w.q[s], q0_[s]);
      Work<S>::Load(w.dq[s], dq0_[s]);
      w.qs[s].assign(N, S(0.0));
    }
    for (std::ptrdiff_t j = 0; j < n_; ++j) {
      const int f = var_field_[j];
      const int c = cell_[j];
      if (f < 0) continue;  // an unknown the slice rows do not read
      if (f == kP) { w.P[c] = y[j]; w.dP[c] = yp[j]; }
      else if (f == kC) { w.C[c] = y[j]; }
      else if (f == kU) { w.u[c] = y[j]; }
      else if (f == kT) { w.T[c] = y[j]; w.dT[c] = yp[j]; }
      else if (f == kTs) { w.Ts[c] = y[j]; }
      else if (f < kY0 + n_comp_) { w.y[f - kY0][c] = y[j]; w.dy[f - kY0][c] = yp[j]; }
      else { const int s = f - kY0 - n_comp_; w.q[s][c] = y[j]; w.dq[s][c] = yp[j]; }
    }

    // Equations::SyncDerivedFields: an aliased solid temperature is Tf.
    if (ts_aliased_) w.Ts = w.T;

    // Face values (UpdateMoleFractionFaceUpwind / ...WENO).
    const double eps_rel = scheme_ == AdvectionScheme::WENOScaled ? kWenoScaledRelativeEpsilon : 0.0;
    const bool weno = scheme_ == AdvectionScheme::WENO || scheme_ == AdvectionScheme::WENOScaled;
    for (int k = 0; k < n_comp_; ++k) {
      const auto& yi = w.y[k];
      auto& yf = w.yface[k];
      const int F = faces_;
      for (int n = 0; n < F; ++n) {
        if (!weno) {
          yf[n] = UpwindFace(w.u[n], [&] { return yi[n]; }, [&] { return yi[n + 1]; });
          continue;
        }
        auto left_biased = [&]() -> S {
          if (lumped_[n] || lumped_[n + 1]) return yi[n];
          return BoundFace(WenoFace(yi[n - 1], yi[n], yi[n + 1], dx_[n - 1], dx_[n], dx_[n + 1],
                                    static_cast<bool>(lumped_[n - 1]), eps_rel), yi[n], yi[n + 1]);
        };
        auto right_biased = [&]() -> S {
          if (lumped_[n + 1] || lumped_[n]) return yi[n + 1];
          return BoundFace(WenoFace(yi[n + 2], yi[n + 1], yi[n], dx_[n + 2], dx_[n + 1], dx_[n],
                                    static_cast<bool>(lumped_[n + 2]), eps_rel), yi[n], yi[n + 1]);
        };
        yf[n] = UpwindFace(w.u[n], left_biased, right_biased);
      }
    }
    // RescaleInteriorMoleFractionFaces (high-order schemes, two or more components).
    if (weno && n_comp_ >= 2) {
      const int F = faces_;
      for (int n = 1; n < F - 1; ++n) {
        S face_sum = S(0.0), left_sum = S(0.0), right_sum = S(0.0);
        for (int k : face_order_) {
          face_sum += w.yface[k][n];
          left_sum += w.y[k][n];
          right_sum += w.y[k][n + 1];
        }
        if (!(face_sum > 0.0)) continue;
        const S target = UpwindFace(w.u[n], [&] { return left_sum; }, [&] { return right_sum; });
        const S scale = target / face_sum;
        for (int k : face_order_) w.yface[k][n] *= scale;
      }
    }

    // UpdateDispersionDrift: per face, the sum of the components' dispersive
    // fluxes and of their mean face mole fractions (fluid order).
    if (per_component_dispersion_) {
      w.drift.assign(drift_faces_, S(0.0));
      w.ysum.assign(drift_faces_, S(0.0));
      for (int k = 0; k < n_comp_; ++k) {
        const auto& yk = w.y[k];
        for (int f = 0; f < drift_faces_; ++f) {
          w.drift[f] += Kface_[k][f] * (yk[f + 1] - yk[f]);
          w.ysum[f] += 0.5 * (yk[f] + yk[f + 1]);
        }
      }
    }

    // Equilibrium loadings (AdsorptionSource::UpdateIsothermAll per layer).
    for (const IsoGroup& g : iso_groups_) {
      for (int n = g.start; n <= g.end; ++n) {
        if (g.kind == 0) {  // InertIsotherm
          for (int k : g.out_k) {
            const int s = slot_of_ads_comp_[g.ads][k];
            if (s >= 0) w.qs[s][n] = S(0.0);
          }
          continue;
        }
        const S& T = w.Ts[n];
        if (g.kind == 1) {  // ExtendedDualSiteLangmuirIsotherm_Concentration (dry)
          S d1 = S(0.0), d2 = S(0.0);
          const std::size_t nt = g.term_k.size();
          S e1[16], e2[16];
          for (std::size_t t = 0; t < nt; ++t) {
            const auto& p = g.par[t];  // m1 b1 q1 m2 b2 q2
            const S ci = Eos::ConcentrationOf(w.P[n], T, w.y[g.term_k[t]][n]);
            e1[t] = exp(p[2] / (kR * T));
            e2[t] = exp(p[5] / (kR * T));
            d1 += p[1] * e1[t] * ci;
            d2 += p[4] * e2[t] * ci;
          }
          for (std::size_t o = 0; o < g.out_k.size(); ++o) {
            const int k = g.out_k[o];
            const int s = slot_of_ads_comp_[g.ads][k];
            if (s < 0) continue;
            const int t = g.out_term[o];
            const auto& p = g.par[t];
            const S ci = Eos::ConcentrationOf(w.P[n], T, w.y[k][n]);
            w.qs[s][n] = p[0] * p[1] * e1[t] * ci / (1.0 + d1) + p[3] * p[4] * e2[t] * ci / (1.0 + d2);
          }
        } else {  // ArrheniusSipsIsotherm
          S denominator = S(0.0);
          const std::size_t nt = g.term_k.size();
          S z[16];
          for (std::size_t t = 0; t < nt; ++t) {
            const auto& p = g.par[t];  // a b A B c_ref c_amp c_beta c_Tref
            const S k_i = p[2] * exp(p[3] / (kR * T));
            const S c_i = p[4] + p[5] * (2.0 / std::numbers::pi) * atan(S(p[6] * (T - p[7])));
            z[t] = SipsTraceTerm(S(k_i * w.P[n]), w.y[g.term_k[t]][n], c_i);
            denominator += z[t];
          }
          for (std::size_t o = 0; o < g.out_k.size(); ++o) {
            const int s = slot_of_ads_comp_[g.ads][g.out_k[o]];
            if (s < 0) continue;
            const auto& p = g.par[g.out_term[o]];
            const S n_inf = p[0] * exp(p[1] / (kR * T));
            w.qs[s][n] = n_inf * z[g.out_term[o]] / (1.0 + denominator);
          }
        }
      }
    }

    auto row = [&](int field, int cell) -> std::ptrdiff_t {
      return index_of_[static_cast<std::size_t>(cell) * n_fields_ + field];
    };

    for (int n = 1; n < N - 1; ++n) {
      const S Pc = DenomFloor(w.P[n], constants::kMinDenomPressure);
      const auto& T = w.T;
      const S Tc = DenomFloor(T[n], constants::kMinDenomTemperature);
      S Te = 0.5 * (T[n] + T[n + 1]);
      S Tw = 0.5 * (T[n] + T[n - 1]);
      Te = DenomFloor(Te, constants::kMinDenomTemperature);
      Tw = DenomFloor(Tw, constants::kMinDenomTemperature);
      const S Pe = 0.5 * (w.P[n] + w.P[n + 1]);
      const S Pw = 0.5 * (w.P[n] + w.P[n - 1]);

      // UpdateConcentration
      if (has_conc_) {
        const std::ptrdiff_t j = row(kC, n);
        if (j >= 0) res[j] = w.C[n] - Eos::Concentration(w.P[n], Tc);
      }

      // UpdatePressure (the total balance)
      {
        const std::ptrdiff_t j = row(kP, n);
        if (j >= 0) {
          const S dT = Eos::ApplyMinusDlnCdT(dx_[n] * et_[n] * w.dT[n], Tc);
          const S dP = Eos::ApplyDlnCdP(dx_[n] * et_[n] * w.dP[n], Pc);
          const S F_e = Eos::ConvectiveFlux(Pc, Tc, Pe, Te, w.u[n]);
          const S F_w = Eos::ConvectiveFlux(Pc, Tc, Pw, Tw, w.u[n - 1]);
          S rho_b_ddt_q = S(0.0);
          for (const auto& [a, bulk] : cell_ads_[n])
            for (int s : rate_term_slots_[a]) rho_b_ddt_q += bulk * w.dq[s][n];
          const S Src = Eos::SourceOverConcentration(T[n], Pc, dx_[n], rho_b_ddt_q);
          res[j] = dP - dT + (F_e - F_w) + Src;
        }
      }

      // UpdateMoleFraction (one dispersion coefficient)
      const double fe = dx_[n + 1] / (dx_[n] + dx_[n + 1]);
      const double fw = dx_[n] / (dx_[n - 1] + dx_[n]);
      const double d_e = 1 / ((1 - fe) / Dax_[n] + fe / Dax_[n + 1]);
      const double d_w = 1 / ((1 - fw) / Dax_[n - 1] + fw / Dax_[n]);
      auto face_eb = [&](int a, int b, double d_f) {
        if (eb_[a] == eb_[b]) return eb_[a];
        if (!(d_f > 0.0)) return 0.0;
        return FaceCoefficient(eb_[a] * Dax_[a], dx_[a], eb_[b] * Dax_[b], dx_[b]) / d_f;
      };
      for (int k = 0; k < n_comp_; ++k) {
        const std::ptrdiff_t j = row(kY0 + k, n);
        if (j < 0) continue;
        const auto& yi = w.y[k];
        const S acc = dx_[n] * et_[n] * (-w.dy[k][n] - Eos::ApplyDlnCdP(yi[n], Pc) * w.dP[n]
                                         + Eos::ApplyMinusDlnCdT(yi[n], Tc) * w.dT[n]);
        S D_e, D_w;
        if (!per_component_dispersion_) {
          D_e = (n == N - 2) ? S(0.0)
            : S(Eos::DispersiveFlux(Pc, Tc, Pe, Te, face_eb(n, n + 1, d_e), d_e,
                                    FaceSpacing(dx_[n], dx_[n + 1]), yi[n + 1] - yi[n]));
          D_w = (n == 1) ? S(0.0)
            : S(Eos::DispersiveFlux(Pc, Tc, Pw, Tw, face_eb(n - 1, n, d_w), d_w,
                                    FaceSpacing(dx_[n - 1], dx_[n]), yi[n] - yi[n - 1]));
        } else {
          // The drift-corrected flux (Ramshaw) or Fick's.
          auto face_flux = [&](int a, int b) -> S {
            const S& y_sum = w.ysum[a];
            const S y_hat = y_sum > 0.0 ? S(0.5 * (yi[a] + yi[b]) / y_sum) : S(0.0);
            const S correction = drift_correction_ ? S(y_hat * w.drift[a]) : S(0.0);
            return Kface_[k][a] * (yi[b] - yi[a]) - correction;
          };
          D_e = (n == N - 2) ? S(0.0)
            : S(Eos::DispersiveFluxJ(Pc, Tc, Pe, Te, FaceSpacing(dx_[n], dx_[n + 1]), face_flux(n, n + 1)));
          D_w = (n == 1) ? S(0.0)
            : S(Eos::DispersiveFluxJ(Pc, Tc, Pw, Tw, FaceSpacing(dx_[n - 1], dx_[n]), face_flux(n - 1, n)));
        }
        const S F_e = Eos::ConvectiveFlux(Pc, Tc, Pe, Te, w.yface[k][n], w.u[n]);
        const S F_w = Eos::ConvectiveFlux(Pc, Tc, Pw, Tw, w.yface[k][n - 1], w.u[n - 1]);
        S rho_b_ddt_q = S(0.0);
        for (const auto& [a, bulk] : cell_ads_[n]) {
          const int s = slot_of_ads_comp_[a][k];
          if (s >= 0) rho_b_ddt_q += bulk * w.dq[s][n];
        }
        const S adsorption_source = Eos::SourceOverConcentration(Tc, Pc, dx_[n], rho_b_ddt_q);
        res[j] = acc + (D_e - D_w) - (F_e - F_w) - adsorption_source;
      }

      // UpdateAdsorbedConcentration with LinearDrivingForce::Rate
      for (int s = 0; s < n_slots; ++s) {
        if (!slots_[s].active[n]) continue;
        const std::ptrdiff_t j = row(kY0 + n_comp_ + s, n);
        if (j < 0) continue;
        const S rate = K_[s][n] * (w.qs[s][n] - w.q[s][n]);
        res[j] = w.dq[s][n] * dx_[n] - dx_[n] * rate;
      }
    }
  }

} // namespace adsim
