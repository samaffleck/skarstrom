/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "pellet_reference.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>

#include <Eigen/Dense>

#include "adsim/equations/dusty_gas.h"
#include "adsim/math/constants.h"

namespace adsim::test {
  namespace {

    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    constexpr int kMaxN = dusty_gas::detail::kMaxComponents;

    // Cells uniform in s in [0, 1] mapped by xi(s) = (1 - a^s) / (1 - a): sizes
    // in geometric progression, smaller towards xi = 1. a is fixed per problem,
    // so 2 n cells split each of the n cells in two (a true refinement).
    struct Grid {
      int n = 0;
      std::vector<double> face, centre, volume, area;  // in xi; volume = int xi^s dxi
      double total_volume = 0.0;

      Grid(int cells, double a, int s) : n(cells) {
        face.resize(n + 1);
        for (int k = 0; k <= n; ++k) {
          const double t = static_cast<double>(k) / n;
          face[k] = std::abs(1.0 - a) < 1e-14 ? t : (1.0 - std::pow(a, t)) / (1.0 - a);
        }
        face[0] = 0.0;
        face[n] = 1.0;
        centre.resize(n);
        volume.resize(n);
        area.resize(n + 1);
        for (int k = 0; k < n; ++k) {
          centre[k] = 0.5 * (face[k] + face[k + 1]);
          volume[k] = (std::pow(face[k + 1], s + 1) - std::pow(face[k], s + 1)) / (s + 1);
          total_volume += volume[k];
        }
        for (int k = 0; k <= n; ++k) area[k] = s == 0 ? 1.0 : std::pow(face[k], s);
      }
    };

    class Pellet {
    public:
      explicit Pellet(const PelletProblem& pb) : pb_(pb) {
        if (pb.reactions.empty()) throw std::invalid_argument("pellet: no reactions");
        if (!pb.pores.components || !pb.pores.molar_mass) throw std::invalid_argument("pellet: no components");
        if (!pb.surface.y) throw std::invalid_argument("pellet: no surface composition");
        if (!(pb.radius > 0.0) || !(pb.particle_density > 0.0)) throw std::invalid_argument("pellet: size or density");
        comps_ = *pb.pores.components;
        nc_ = static_cast<int>(comps_.size());
        if (nc_ < 1 || nc_ > kMaxN || (nc_ > 1 && !pb.pores.D)) throw std::invalid_argument("pellet: component table");
        nr_ = static_cast<int>(pb.reactions.size());
        iso_ = pb.transport == PelletTransport::Isobaric;
        blk_ = iso_ ? nc_ + 1 : nc_;
        s_ = pb.shape == ParticleGeometry::Shape::Sphere ? 2 : pb.shape == ParticleGeometry::Shape::Cylinder ? 1 : 0;
        T_ = pb.surface.T;
        Ps_ = pb.surface.P;
        if (!(T_ > 0.0) || !(Ps_ > 0.0)) throw std::invalid_argument("pellet: surface T and P");
        f_ = pb.pores.porosity_over_tortuosity;
        if (!(f_ > 0.0) || !(pb.pores.pore_radius > 0.0)) throw std::invalid_argument("pellet: pore structure");
        mu_ = pb.pores.viscosity;
        if (pb.transport != PelletTransport::Isobaric && !(mu_ > 0.0)) throw std::invalid_argument("pellet: viscosity");
        for (int i = 0; i < nc_; ++i) {
          DK_[i] = f_ * dusty_gas::KnudsenDiffusivity(pb.pores.pore_radius, T_, pb.pores.molar_mass[i]);
          const auto it = pb.surface.y->find(comps_[i]);
          ps_[i] = (it == pb.surface.y->end() ? 0.0 : std::max(it->second, 0.0)) * Ps_;
        }
        switch (pb.transport) {
          case PelletTransport::Full:
            B0_ = pb.pores.permeability > 0.0 ? pb.pores.permeability
                                              : f_ * pb.pores.pore_radius * pb.pores.pore_radius / 8.0;
            break;
          case PelletTransport::Isobaric: B0_ = -1.0; break;
          case PelletTransport::FinePore: B0_ = 0.0; break;
        }
        Ptab_ = pb.pores.pressure > 0.0 ? pb.pores.pressure : Ps_;
        // Stoichiometry by component index.
        nu_.assign(static_cast<size_t>(nr_) * nc_, 0.0);
        for (int r = 0; r < nr_; ++r) {
          const Reaction* rx = pb.reactions[r];
          if (!rx || !rx->rate_) throw std::invalid_argument("pellet: a reaction without a rate");
          for (const auto& [key, v] : rx->nu_) {
            const auto it = std::find(comps_.begin(), comps_.end(), key);
            if (it == comps_.end()) throw std::invalid_argument("pellet: species " + key + " is not a gas component");
            nu_[r * nc_ + (it - comps_.begin())] = v;
          }
        }
        // Rate evaluation at partial pressures.
        y_ = *pb.surface.y;
        for (int i = 0; i < nc_; ++i) slot_[i] = &y_[comps_[i]];
        state_ = pb.surface;
        state_.y = &y_;
        // Scales: c_s D / R^2 per unit volume for the residual, D / R for V.
        double DK_mean = 0.0, D_mean = 0.0;
        int pairs = 0;
        for (int i = 0; i < nc_; ++i) {
          DK_mean += DK_[i] / nc_;
          for (int j = 0; j < nc_; ++j)
            if (i != j) { D_mean += f_ * pb.pores.D[i * nc_ + j] * Ptab_ / Ps_; ++pairs; }
        }
        D_mean = pairs ? D_mean / pairs : DK_mean;
        Dscale_ = 1.0 / (1.0 / DK_mean + 1.0 / D_mean);
        c_s_ = Ps_ / (constants::kIdealGasConstant * T_);
        Vref_ = Dscale_ / pb.radius;
        Rates(ps_.data(), surface_rate_.data());
      }

      int Blocks() const { return blk_; }
      int Components() const { return nc_; }
      int Reactions() const { return nr_; }
      double SurfaceRate(int r) const { return surface_rate_[r]; }
      double SurfacePressure(int i) const { return ps_[i]; }
      double Ps() const { return Ps_; }

      // r_r at partial pressures p (clipped at 0) [mol/(kg s)].
      void Rates(const double* p, double* r) {
        double P = 0.0;
        for (int i = 0; i < nc_; ++i) P += std::max(p[i], 0.0);
        if (!(P > 0.0) || !std::isfinite(P)) {
          for (int k = 0; k < nr_; ++k) r[k] = kNaN;
          return;
        }
        for (int i = 0; i < nc_; ++i) *slot_[i] = std::max(p[i], 0.0) / P;
        state_.P = P;
        for (int k = 0; k < nr_; ++k) r[k] = pb_.reactions[k]->IntrinsicRate(state_);
      }

      // sigma_i = lambda rho_p sum_r nu_ri r_r [mol/(m3 s)].
      void Source(const double* p, double lambda, double* sigma) {
        std::array<double, kMaxN> r{};
        Rates(p, r.data());
        for (int i = 0; i < nc_; ++i) {
          double s = 0.0;
          for (int k = 0; k < nr_; ++k) s += nu_[k * nc_ + i] * r[k];
          sigma[i] = lambda * pb_.particle_density * s;
        }
      }

      // Face fluxes N [mol/(m2 s)] (outward > 0) between a left and a right
      // state given as deviations from the surface state, d = (p - p_s) / P_s
      // (so the differences keep their digits when p is close to p_s), with
      // the face state at wL dL + (1 - wL) dR, the physical distance dx [m]
      // between them, and the face's viscous velocity V (isobaric only).
      void Flux(const double* dL, const double* dR, double wL, double dx, double V, double* N) const {
        std::array<double, kMaxN> y{}, g{};
        std::array<double, kMaxN * kMaxN> D{};
        double P = 0.0;
        for (int i = 0; i < nc_; ++i) {
          y[i] = std::max(ps_[i] + (wL * dL[i] + (1.0 - wL) * dR[i]) * Ps_, 0.0);
          P += y[i];
        }
        if (!(P > 0.0) || !std::isfinite(P)) {
          for (int i = 0; i < nc_; ++i) N[i] = kNaN;
          return;
        }
        for (int i = 0; i < nc_; ++i) y[i] /= P;
        const double scale = f_ * Ptab_ / P;
        for (int i = 0; i < nc_; ++i)
          for (int j = 0; j < nc_; ++j)
            if (i != j) D[i * nc_ + j] = scale * pb_.pores.D[i * nc_ + j];
        double gradP = 0.0;
        for (int i = 0; i < nc_; ++i) {
          g[i] = (dR[i] - dL[i]) * Ps_ / dx;
          gradP += g[i];
        }
        if (iso_) {
          // The finite limit of y_i beta_i grad P: y_i P V / D^e_K,i.
          for (int i = 0; i < nc_; ++i) g[i] += y[i] * P * V / DK_[i];
          gradP = 0.0;
        }
        const dusty_gas::Mixture m{nc_, y.data(), P, T_, mu_, D.data(), DK_.data(), B0_};
        try {
          dusty_gas::FluxesFromGradients(m, g.data(), gradP, N);
        } catch (const std::invalid_argument&) {
          for (int i = 0; i < nc_; ++i) N[i] = kNaN;
        }
      }

      // ---- one grid ----------------------------------------------------------

      struct Work {
        std::vector<double> Nf;     // (n + 1) * nc face fluxes
        std::vector<double> sigma;  // n * nc sources
        std::vector<double> F;      // n * blk scaled residual
      };

      // The unknowns of cell k: d_i = (p_i - p_s,i) / P_s (then V / Vref).
      double P(const std::vector<double>& x, int k, int i) const { return ps_[i] + x[k * blk_ + i] * Ps_; }

      // Pressures of cell k into p.
      void CellP(const std::vector<double>& x, int k, double* p) const {
        for (int i = 0; i < nc_; ++i) p[i] = P(x, k, i);
      }

      void FaceFlux(const Grid& g, const std::vector<double>& x, int j, double* N) const {
        if (j == 0) {
          for (int i = 0; i < nc_; ++i) N[i] = 0.0;
          return;
        }
        const double* dL = &x[(j - 1) * blk_];
        const double V = iso_ ? x[(j - 1) * blk_ + nc_] * Vref_ : 0.0;
        if (j == g.n) {
          const std::array<double, kMaxN> zero{};
          Flux(dL, zero.data(), 0.0, pb_.radius * (1.0 - g.centre[j - 1]), V, N);
          return;
        }
        const double xl = g.centre[j - 1], xr = g.centre[j], xf = g.face[j];
        const double wL = (xr - xf) / (xr - xl);
        Flux(dL, &x[j * blk_], wL, pb_.radius * (xr - xl), V, N);
      }

      double RowScale(const Grid& g, int k) const { return pb_.radius * g.volume[k] * c_s_ * Dscale_ / (pb_.radius * pb_.radius); }

      void CellResidual(const Grid& g, const std::vector<double>& x, const double* Nw, const double* Ne,
                        const double* sigma, int k, double* F) const {
        const double sc = 1.0 / RowScale(g, k);
        for (int i = 0; i < nc_; ++i)
          F[i] = (g.area[k + 1] * Ne[i] - g.area[k] * Nw[i] - pb_.radius * g.volume[k] * sigma[i]) * sc;
        if (iso_) {
          double s = 0.0;
          for (int i = 0; i < nc_; ++i) s += x[k * blk_ + i];
          F[nc_] = s;  // sum_i p_i = P_s
        }
      }

      // Residual; false when not finite.
      bool Residual(const Grid& g, const std::vector<double>& x, double lambda, Work& w) {
        const int n = g.n;
        w.Nf.assign(static_cast<size_t>(n + 1) * nc_, 0.0);
        w.sigma.assign(static_cast<size_t>(n) * nc_, 0.0);
        w.F.assign(static_cast<size_t>(n) * blk_, 0.0);
        for (int j = 0; j <= n; ++j) FaceFlux(g, x, j, &w.Nf[j * nc_]);
        std::array<double, kMaxN> p{};
        for (int k = 0; k < n; ++k) {
          CellP(x, k, p.data());
          Source(p.data(), lambda, &w.sigma[k * nc_]);
        }
        for (int k = 0; k < n; ++k)
          CellResidual(g, x, &w.Nf[k * nc_], &w.Nf[(k + 1) * nc_], &w.sigma[k * nc_], k, &w.F[k * blk_]);
        for (double v : w.F)
          if (!std::isfinite(v)) return false;
        return true;
      }

      static double Norm(const std::vector<double>& v) {
        double m = 0.0;
        for (double a : v) m = std::max(m, std::abs(a));
        return m;
      }

      // Newton at fixed lambda. x is updated in place on success.
      bool Newton(const Grid& g, std::vector<double>& x, double lambda, const PelletOptions& opt, int& iterations) {
        const int n = g.n, b = blk_;
        Work w, wt;
        if (!Residual(g, x, lambda, w)) return false;
        std::vector<Eigen::MatrixXd> A(n, Eigen::MatrixXd::Zero(b, b)), Dg(n, Eigen::MatrixXd::Zero(b, b)),
            C(n, Eigen::MatrixXd::Zero(b, b));
        std::vector<double> xp = x, dx(x.size()), xt(x.size());
        std::array<double, kMaxN> Nw{}, Ne{}, sig{}, p{};
        std::array<double, kMaxN + 1> Fr{};
        for (int it = 0; it < opt.max_newton_iterations; ++it) {
          ++iterations;
          // Jacobian by columns of cell m: faces m and m + 1, source of m.
          for (int m = 0; m < n; ++m) {
            for (int u = 0; u < b; ++u) {
              const int col = m * b + u;
              // The size of the unknown: p_i / P_s for a pressure, V / Vref.
              const double size = u < nc_ ? std::abs(P(x, m, u)) / Ps_ : std::abs(x[col]);
              const double h = 1.5e-8 * std::max(size, 1e-2);
              xp[col] = x[col] + h;
              const double inv = 1.0 / (xp[col] - x[col]);
              FaceFlux(g, xp, m, Nw.data());
              FaceFlux(g, xp, m + 1, Ne.data());
              CellP(xp, m, p.data());
              Source(p.data(), lambda, sig.data());
              // Row m.
              CellResidual(g, xp, Nw.data(), Ne.data(), sig.data(), m, Fr.data());
              for (int i = 0; i < b; ++i) Dg[m](i, u) = (Fr[i] - w.F[m * b + i]) * inv;
              // Row m - 1 (its east face is face m).
              if (m > 0) {
                CellResidual(g, xp, &w.Nf[(m - 1) * nc_], Nw.data(), &w.sigma[(m - 1) * nc_], m - 1, Fr.data());
                for (int i = 0; i < b; ++i) C[m - 1](i, u) = (Fr[i] - w.F[(m - 1) * b + i]) * inv;
              }
              // Row m + 1 (its west face is face m + 1).
              if (m + 1 < n) {
                CellResidual(g, xp, Ne.data(), &w.Nf[(m + 2) * nc_], &w.sigma[(m + 1) * nc_], m + 1, Fr.data());
                for (int i = 0; i < b; ++i) A[m + 1](i, u) = (Fr[i] - w.F[(m + 1) * b + i]) * inv;
              }
              xp[col] = x[col];
            }
          }
          // Block Thomas factorisation of J (kept for the simplified Newton
          // corrections of the damping test).
          std::vector<Eigen::PartialPivLU<Eigen::MatrixXd>> lu(n);
          std::vector<Eigen::MatrixXd> G(n);
          for (int k = 0; k < n; ++k) {
            Eigen::MatrixXd Dk = Dg[k];
            if (k > 0) Dk -= A[k] * G[k - 1];
            lu[k].compute(Dk);
            if (k + 1 < n) G[k] = lu[k].solve(C[k]);
          }
          // out = -J^-1 F.
          auto solve = [&](const std::vector<double>& F, std::vector<double>& out) {
            std::vector<Eigen::VectorXd> r(n);
            for (int k = 0; k < n; ++k) {
              Eigen::VectorXd rk(b);
              for (int i = 0; i < b; ++i) rk(i) = -F[k * b + i];
              if (k > 0) rk -= A[k] * r[k - 1];
              r[k] = lu[k].solve(rk);
            }
            out.assign(static_cast<size_t>(n) * b, 0.0);
            for (int k = n - 1; k >= 0; --k) {
              Eigen::VectorXd xk = r[k];
              if (k + 1 < n) {
                Eigen::VectorXd next(b);
                for (int i = 0; i < b; ++i) next(i) = out[(k + 1) * b + i];
                xk -= G[k] * next;
              }
              for (int i = 0; i < b; ++i) out[k * b + i] = xk(i);
            }
            for (double v : out)
              if (!std::isfinite(v)) return false;
            return true;
          };
          if (!solve(w.F, dx)) return false;
          const double dx_norm = Norm(dx);
          if (dx_norm < opt.newton_tolerance) return true;
          // Damping by the natural monotonicity test (Deuflhard): the
          // simplified correction -J^-1 F(x + t dx) must shrink, which does not
          // depend on the scaling of the rows (the viscous rows are far
          // stiffer than the diffusive ones in coarse pores).
          double t = 1.0;
          bool accepted = false;
          std::vector<double> dxbar;
          for (int ls = 0; ls < 16; ++ls) {
            for (size_t q = 0; q < x.size(); ++q) xt[q] = x[q] + t * dx[q];
            if (Residual(g, xt, lambda, wt) && solve(wt.F, dxbar)) {
              const double nb = Norm(dxbar);
              if (nb <= (1.0 - 0.25 * t) * dx_norm || nb < opt.newton_tolerance) {
                accepted = true;
                break;
              }
            }
            t *= 0.5;
          }
          if (!accepted) return false;
          double step = 0.0;
          for (size_t q = 0; q < x.size(); ++q) {
            // The V unknowns are scaled by Vref; compare them as the pressures.
            step = std::max(step, std::abs(t * dx[q]));
          }
          x = xt;
          xp = x;
          std::swap(w, wt);
          if (step < opt.newton_tolerance) return true;
        }
        return false;
      }

      // Solve one grid at lambda = 1: directly from x, else by continuation
      // from the lambda = 0 state (the uniform surface state).
      bool SolveGrid(const Grid& g, std::vector<double>& x, const PelletOptions& opt, int& iterations, int& steps,
                     std::string& message) {
        std::vector<double> trial = x;
        if (Newton(g, trial, 1.0, opt, iterations)) {
          x = trial;
          ++steps;
          return true;
        }
        std::vector<double> base = Uniform(g);
        double lambda = 0.0, dl = 1.0 / 16.0;
        int accepted = 0;
        for (int attempt = 0; attempt < 200 && accepted < opt.max_continuation_steps; ++attempt) {
          const double next = std::min(1.0, lambda + dl);
          trial = base;
          if (Newton(g, trial, next, opt, iterations)) {
            base = trial;
            lambda = next;
            ++accepted;
            ++steps;
            if (lambda >= 1.0) {
              x = base;
              return true;
            }
            dl *= 2.0;
          } else {
            dl *= 0.5;
            if (dl < 1e-6) break;
          }
        }
        message = "continuation stopped at lambda = " + std::to_string(lambda);
        return false;
      }

      std::vector<double> Uniform(const Grid& g) const {
        std::vector<double> x(static_cast<size_t>(g.n) * blk_, 0.0);
        for (int k = 0; k < g.n; ++k)
          for (int i = 0; i < nc_; ++i) x[k * blk_ + i] = 0.0;
        return x;
      }

      // The coarse solution on the refined grid (linear in the centres).
      std::vector<double> Refine(const Grid& coarse, const Grid& fine, const std::vector<double>& xc) const {
        std::vector<double> x(static_cast<size_t>(fine.n) * blk_, 0.0);
        for (int k = 0; k < fine.n; ++k) {
          const double c = fine.centre[k];
          int j = static_cast<int>(std::upper_bound(coarse.centre.begin(), coarse.centre.end(), c) -
                                   coarse.centre.begin());
          for (int i = 0; i < nc_; ++i) {
            double v;
            if (j == 0) v = xc[i];
            else if (j >= coarse.n) {
              // Between the last centre and the surface.
              const double c0 = coarse.centre[coarse.n - 1];
              const double w = (c - c0) / (1.0 - c0);
              v = (1.0 - w) * xc[(coarse.n - 1) * blk_ + i];
            } else {
              const double c0 = coarse.centre[j - 1], c1 = coarse.centre[j];
              const double w = (c - c0) / (c1 - c0);
              v = (1.0 - w) * xc[(j - 1) * blk_ + i] + w * xc[j * blk_ + i];
            }
            x[k * blk_ + i] = v;
          }
          // V: from the coarse face nearest outside (a starting guess only).
          if (iso_) x[k * blk_ + nc_] = xc[std::min(k / 2, coarse.n - 1) * blk_ + nc_];
        }
        return x;
      }

      std::vector<double> Eta(const Grid& g, const std::vector<double>& x) {
        std::vector<double> eta(nr_, 0.0);
        std::array<double, kMaxN> p{}, r{};
        for (int k = 0; k < g.n; ++k) {
          CellP(x, k, p.data());
          Rates(p.data(), r.data());
          for (int q = 0; q < nr_; ++q) eta[q] += r[q] * g.volume[k];
        }
        for (int q = 0; q < nr_; ++q)
          eta[q] = surface_rate_[q] != 0.0 ? eta[q] / (g.total_volume * surface_rate_[q]) : kNaN;
        return eta;
      }

      void Diagnostics(const Grid& g, const std::vector<double>& x, PelletSolution& out) {
        Work w;
        Residual(g, x, 1.0, w);
        const double As = g.area[g.n];
        double worst = 0.0, scale = 0.0;
        for (int i = 0; i < nc_; ++i) {
          double source = 0.0;
          for (int k = 0; k < g.n; ++k) source += pb_.radius * g.volume[k] * w.sigma[k * nc_ + i];
          const double flux = As * w.Nf[g.n * nc_ + i];
          worst = std::max(worst, std::abs(flux - source));
          scale = std::max(scale, std::abs(flux));
        }
        out.closure_error = scale > 0.0 ? worst / scale : 0.0;
        // eta of reaction 0 from its key reactant's surface flux.
        const std::string key = pb_.reactions[0]->KeyReactant();
        const auto it = std::find(comps_.begin(), comps_.end(), key);
        if (it != comps_.end() && surface_rate_[0] != 0.0) {
          const int a = static_cast<int>(it - comps_.begin());
          out.surface_flux_eta = As * w.Nf[g.n * nc_ + a] /
                                 (pb_.radius * g.total_volume * pb_.particle_density * nu_[a] * surface_rate_[0]);
        }
        out.profile.xi = g.centre;
        out.profile.p.assign(nc_, std::vector<double>(g.n));
        out.profile.P.assign(g.n, 0.0);
        for (int k = 0; k < g.n; ++k)
          for (int i = 0; i < nc_; ++i) {
            out.profile.p[i][k] = P(x, k, i);
            out.profile.P[k] += out.profile.p[i][k];
          }
      }

      int Shape() const { return s_; }

    private:
      const PelletProblem& pb_;
      std::vector<std::string> comps_;
      int nc_ = 0, nr_ = 0, blk_ = 0, s_ = 2;
      bool iso_ = false;
      double T_ = 0.0, Ps_ = 0.0, f_ = 0.0, mu_ = 0.0, B0_ = 0.0, Ptab_ = 0.0;
      double Dscale_ = 0.0, c_s_ = 0.0, Vref_ = 0.0;
      std::array<double, kMaxN> DK_{}, ps_{}, surface_rate_{};
      std::vector<double> nu_;
      std::map<std::string, double> y_;
      std::array<double*, kMaxN> slot_{};
      ReactionState state_;
    };

  }  // namespace

  PelletSolution SolvePellet(const PelletProblem& problem, const PelletOptions& options) {
    PelletSolution out;
    Pellet pellet(problem);
    const int nr = pellet.Reactions();
    out.surface_rate.resize(nr);
    for (int r = 0; r < nr; ++r) out.surface_rate[r] = pellet.SurfaceRate(r);
    const double a = std::pow(options.grading, options.cells);

    std::vector<double> eta_prev, x_prev;
    std::unique_ptr<Grid> g_prev;
    const int levels = options.extra_level ? 3 : 2;
    for (int level = 0; level < levels; ++level) {
      auto g = std::make_unique<Grid>(options.cells << level, a, pellet.Shape());
      std::vector<double> x = g_prev ? pellet.Refine(*g_prev, *g, x_prev) : pellet.Uniform(*g);
      std::string message;
      if (!pellet.SolveGrid(*g, x, options, out.newton_iterations, out.continuation_steps, message)) {
        out.message = std::to_string(g->n) + " cells: " + message;
        return out;
      }
      std::vector<double> eta = pellet.Eta(*g, x);
      if (level > 0) {
        double diff = 0.0;
        for (int r = 0; r < nr; ++r)
          if (std::isfinite(eta[r]) && eta[r] != 0.0) diff = std::max(diff, std::abs(eta[r] - eta_prev[r]) / std::abs(eta[r]));
        out.richardson_difference = diff;
        if (diff < options.richardson_tolerance) {
          out.converged = true;
          out.cells = g->n;
          out.eta_coarse = eta_prev;
          out.eta_fine = eta;
          out.eta.resize(nr);
          for (int r = 0; r < nr; ++r) out.eta[r] = eta[r] + (eta[r] - eta_prev[r]) / 3.0;
          pellet.Diagnostics(*g, x, out);
          return out;
        }
      }
      eta_prev = std::move(eta);
      x_prev = std::move(x);
      g_prev = std::move(g);
    }
    out.message = "grid: eta changed by " + std::to_string(out.richardson_difference) + " (relative) on the last refinement";
    return out;
  }

}  // namespace adsim::test
