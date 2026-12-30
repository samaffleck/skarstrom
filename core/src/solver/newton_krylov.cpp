/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/newton_krylov.h"

#include <algorithm>
#include <cmath>
#include <complex>

#include <Eigen/Eigenvalues>

namespace adsim {

  GmresResult Gmres(const std::function<bool(const Eigen::VectorXd&, Eigen::VectorXd&)>& apply,
                    const Eigen::VectorXd& b, double tolerance, int max_iterations) {
    GmresResult result;
    const Eigen::Index n = b.size();
    result.x = Eigen::VectorXd::Zero(n);
    const double beta = b.norm();
    result.residual = beta;
    if (n == 0 || !(beta > tolerance) || !(beta > 0.0)) {
      result.converged = !(beta > tolerance);
      return result;
    }
    const int m = std::max(1, max_iterations);

    Eigen::MatrixXd V = Eigen::MatrixXd::Zero(n, m + 1);  // Krylov basis
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(m + 1, m);  // Arnoldi (kept for the Ritz values)
    Eigen::MatrixXd R = Eigen::MatrixXd::Zero(m + 1, m);  // H after the Givens rotations
    Eigen::VectorXd c = Eigen::VectorXd::Zero(m), s = Eigen::VectorXd::Zero(m);
    Eigen::VectorXd g = Eigen::VectorXd::Zero(m + 1);
    g[0] = beta;
    V.col(0) = b / beta;

    int k = 0;  // completed columns
    Eigen::VectorXd w;
    for (int j = 0; j < m; ++j) {
      if (!apply(V.col(j), w) || w.size() != n || !w.allFinite()) {
        result.failed = true;
        break;
      }
      // Modified Gram-Schmidt, twice: each application is a whole cycle, so
      // the orthogonalisation costs nothing by comparison and the second pass
      // keeps the basis orthogonal when the cycle map's columns are close.
      for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i <= j; ++i) {
          const double hij = w.dot(V.col(i));
          H(i, j) += hij;
          w -= hij * V.col(i);
        }
      }
      H(j + 1, j) = w.norm();
      k = j + 1;

      // QR of H by Givens rotations: the earlier rotations on the new column,
      // then a new rotation to zero its subdiagonal entry.
      for (int i = 0; i <= j + 1; ++i) R(i, j) = H(i, j);
      for (int i = 0; i < j; ++i) {
        const double t = c[i] * R(i, j) + s[i] * R(i + 1, j);
        R(i + 1, j) = -s[i] * R(i, j) + c[i] * R(i + 1, j);
        R(i, j) = t;
      }
      const double r = std::hypot(R(j, j), R(j + 1, j));
      if (r > 0.0) {
        c[j] = R(j, j) / r;
        s[j] = R(j + 1, j) / r;
      } else {
        c[j] = 1.0;
        s[j] = 0.0;
      }
      R(j, j) = r;
      R(j + 1, j) = 0.0;
      g[j + 1] = -s[j] * g[j];
      g[j] = c[j] * g[j];
      result.residual = std::abs(g[j + 1]);

      // Breakdown: the Krylov space is invariant, the solution is exact.
      const bool breakdown = !(H(j + 1, j) > 1e-14 * beta);
      if (result.residual <= tolerance || breakdown) {
        result.converged = true;
        break;
      }
      V.col(j + 1) = w / H(j + 1, j);
    }
    result.iterations = k;
    if (k > 0) {
      // Back substitution on the triangular R (a zero pivot means a singular
      // operator on the Krylov space: leave that coordinate at zero).
      Eigen::VectorXd y = Eigen::VectorXd::Zero(k);
      for (int i = k - 1; i >= 0; --i) {
        double sum = g[i];
        for (int l = i + 1; l < k; ++l) sum -= R(i, l) * y[l];
        y[i] = (std::abs(R(i, i)) > 0.0) ? sum / R(i, i) : 0.0;
      }
      result.x = V.leftCols(k) * y;
      result.hessenberg = H.topLeftCorner(k, k);
    }
    // A failed application leaves the residual of the last completed column.
    return result;
  }

  double DominantMultiplierFromHessenberg(const Eigen::MatrixXd& hessenberg) {
    if (hessenberg.rows() == 0 || hessenberg.rows() != hessenberg.cols())
      return std::numeric_limits<double>::quiet_NaN();
    Eigen::EigenSolver<Eigen::MatrixXd> es(hessenberg, false);
    if (es.info() != Eigen::Success) return std::numeric_limits<double>::quiet_NaN();
    double dominant = 0.0;
    for (Eigen::Index i = 0; i < es.eigenvalues().size(); ++i)
      dominant = std::max(dominant, std::abs(std::complex<double>(1.0, 0.0) - es.eigenvalues()[i]));
    return dominant;
  }

  double GloverDamping(const std::vector<double>& x, const std::vector<double>& d,
                       const std::vector<double>* weights, double floor) {
    double alpha = 1.0;
    const size_t n = std::min(x.size(), d.size());
    const bool weighted = weights && weights->size() >= n;
    for (size_t i = 0; i < n; ++i) {
      if (!(x[i] > 0.0) || !(x[i] + d[i] < 0.0)) continue;
      if (weighted && (*weights)[i] * x[i] <= floor) continue;  // clipped by the projection
      alpha = std::min(alpha, 0.5 * x[i] / (-d[i]));
    }
    return alpha;
  }

  FixedPointNewtonResult SolveFixedPointNewtonKrylov(
      const std::function<bool(const std::vector<double>&, std::vector<double>&)>& map,
      const std::vector<double>& x0, const std::vector<double>& weights,
      const std::function<double(const std::vector<double>&)>& norm,
      const std::function<void(std::vector<double>&)>& project,
      const FixedPointNewtonOptions& options, const std::vector<double>* g0) {
    FixedPointNewtonResult result;
    const size_t n = x0.size();
    result.x = x0;
    if (n == 0 || weights.size() != n) {
      result.outcome = "no unknowns";
      return result;
    }

    std::vector<double> x = x0, gx;
    if (g0 && g0->size() == n) {
      gx = *g0;
    } else {
      ++result.map_evaluations;
      if (!map(x, gx) || gx.size() != n) {
        result.outcome = "the cycle from the start state failed";
        return result;
      }
    }

    auto scaled_residual = [&](const std::vector<double>& xv, const std::vector<double>& gv) {
      Eigen::VectorXd f(static_cast<Eigen::Index>(n));
      for (size_t i = 0; i < n; ++i) f[static_cast<Eigen::Index>(i)] = weights[i] * (gv[i] - xv[i]);
      return f;
    };
    auto as_vector = [](const Eigen::VectorXd& v) { return std::vector<double>(v.data(), v.data() + v.size()); };

    Eigen::VectorXd f = scaled_residual(x, gx);
    double r = norm(as_vector(f));
    result.initial_residual = r;
    result.residual = r;
    result.residual_history.push_back(r);
    result.gx = gx;

    double eta_prev = options.eta_initial;
    double f_euclid_prev = 0.0;
    const double sqrt_n = std::sqrt(static_cast<double>(n));
    bool stopped = false;

    // Evaluations of G still allowed (a large number without a cap).
    auto budget = [&]() {
      return options.max_map_evaluations > 0 ? options.max_map_evaluations - result.map_evaluations
                                             : std::numeric_limits<int>::max();
    };

    for (int k = 0; k < options.max_newton_iterations; ++k) {
      if (r <= options.tolerance) break;
      // At least one Krylov vector and the step itself.
      if (budget() < 2) {
        result.outcome = "cycle limit";
        stopped = true;
        break;
      }
      const double f_euclid = f.norm();

      // Forcing term (Eisenstat-Walker, choice 2, with its safeguard).
      double eta = options.eta_initial;
      if (k > 0 && f_euclid_prev > 0.0) {
        const double ratio = f_euclid / f_euclid_prev;
        eta = 0.9 * ratio * ratio;
        const double safeguard = 0.9 * eta_prev * eta_prev;
        if (safeguard > 0.1) eta = std::max(eta, safeguard);
      }
      eta = std::clamp(eta, options.eta_min, options.eta_max);
      if (r > 0.0) eta = std::max(eta, std::min(options.eta_max, 0.5 * options.tolerance / r));

      // Difference increment: the scaled perturbation has RMS
      // fd_relative_step * (1 + RMS(u)); GMRES vectors have unit norm.
      double u_sq = 0.0;
      for (size_t i = 0; i < n; ++i) u_sq += (weights[i] * x[i]) * (weights[i] * x[i]);
      const double h = options.fd_relative_step * (1.0 + std::sqrt(u_sq) / sqrt_n) * sqrt_n;

      std::vector<double> xp(n), gp;
      auto apply = [&](const Eigen::VectorXd& v, Eigen::VectorXd& av) {
        for (size_t i = 0; i < n; ++i) xp[i] = x[i] + h * v[static_cast<Eigen::Index>(i)] / weights[i];
        ++result.map_evaluations;
        if (!map(xp, gp) || gp.size() != n) return false;
        av.resize(static_cast<Eigen::Index>(n));
        for (size_t i = 0; i < n; ++i) {
          const Eigen::Index e = static_cast<Eigen::Index>(i);
          av[e] = v[e] - weights[i] * (gp[i] - gx[i]) / h;
        }
        return true;
      };
      const GmresResult gm = Gmres(apply, f, eta * f_euclid, std::min(options.max_krylov, budget() - 1));
      result.krylov_vectors.push_back(gm.iterations);
      if (gm.hessenberg.size() > 0) result.dominant_multiplier = DominantMultiplierFromHessenberg(gm.hessenberg);
      if (gm.iterations == 0) {
        result.outcome = "a Krylov cycle failed";
        stopped = true;
        break;
      }

      std::vector<double> d(n);
      for (size_t i = 0; i < n; ++i) d[i] = gm.x[static_cast<Eigen::Index>(i)] / weights[i];
      double alpha = options.nonnegative ? GloverDamping(x, d, &weights, options.tolerance) : 1.0;

      bool accepted = false;
      std::vector<double> xn(n), gn;
      Eigen::VectorXd fn;
      double rn = 0.0;
      for (int trial = 0; trial < 2 && !accepted && budget() > 0; ++trial, alpha *= 0.5) {
        for (size_t i = 0; i < n; ++i) xn[i] = x[i] + alpha * d[i];
        if (project) project(xn);
        ++result.map_evaluations;
        if (!map(xn, gn) || gn.size() != n) continue;
        fn = scaled_residual(xn, gn);
        rn = norm(as_vector(fn));
        if (rn < r) {
          accepted = true;
          result.damping.push_back(alpha);
        }
      }
      if (!accepted) {
        result.outcome = budget() > 0 ? "the Newton step did not reduce the residual" : "cycle limit";
        stopped = true;
        break;
      }
      x = xn;
      gx = gn;
      f = fn;
      f_euclid_prev = f_euclid;
      eta_prev = eta;
      r = rn;
      result.residual_history.push_back(r);
      ++result.newton_iterations;
      if (r < result.residual) {
        result.residual = r;
        result.x = x;
        result.gx = gx;
      }
    }

    result.converged = result.residual <= options.tolerance;
    if (result.converged) result.outcome = "converged";
    else if (!stopped) result.outcome = "iteration limit";
    return result;
  }

  FixedPointNewtonResult SolveFixedPointNewtonDirect(
      const std::function<bool(const std::vector<double>&, std::vector<double>&, Eigen::MatrixXd*)>& map,
      const std::vector<double>& x0, const std::vector<double>& weights,
      const std::function<double(const std::vector<double>&)>& norm,
      const std::function<void(std::vector<double>&)>& project, const FixedPointNewtonOptions& options) {
    FixedPointNewtonResult result;
    const size_t n = x0.size();
    const Eigen::Index m = static_cast<Eigen::Index>(n);
    result.x = x0;
    if (n == 0 || weights.size() != n) {
      result.outcome = "no unknowns";
      return result;
    }
    const Eigen::Map<const Eigen::VectorXd> w(weights.data(), m);
    auto budget = [&]() {
      return options.max_map_evaluations > 0 ? options.max_map_evaluations - result.map_evaluations
                                             : std::numeric_limits<int>::max();
    };
    auto scaled_residual = [&](const std::vector<double>& xv, const std::vector<double>& gv) -> Eigen::VectorXd {
      return w.cwiseProduct(Eigen::Map<const Eigen::VectorXd>(gv.data(), m)
                            - Eigen::Map<const Eigen::VectorXd>(xv.data(), m));
    };
    auto norm_of = [&](const Eigen::VectorXd& v) { return norm(std::vector<double>(v.data(), v.data() + v.size())); };

    // I - J in the scaled unknowns u = w x, inverted; Broyden's updates act on
    // the inverse.
    Eigen::MatrixXd jacobian, inverse;
    bool fresh = false;
    auto evaluate_jacobian = [&](const std::vector<double>& at, std::vector<double>& g) {
      ++result.map_evaluations;
      ++result.jacobian_evaluations;
      if (!map(at, g, &jacobian) || g.size() != n || jacobian.rows() != m || !jacobian.allFinite()) return false;
      Eigen::MatrixXd a = -(w.asDiagonal() * jacobian * w.cwiseInverse().asDiagonal());
      a.diagonal().array() += 1.0;
      inverse = a.partialPivLu().inverse();
      fresh = true;
      return inverse.allFinite();
    };

    std::vector<double> x = x0, gx;
    if (!evaluate_jacobian(x, gx)) {
      result.outcome = "the cycle with the Jacobian from the start state failed";
      return result;
    }
    Eigen::VectorXd f = scaled_residual(x, gx);
    double r = norm_of(f);
    result.initial_residual = result.residual = r;
    result.residual_history.push_back(r);
    result.gx = gx;

    bool stopped = false;
    bool renew = false;  // the last step's J did too little
    int idle = 0;  // steps in a row, each with a new J, that did not halve the best |F|
    for (int k = 0; k < options.max_newton_iterations && r > options.tolerance; ++k) {
      if (budget() < (renew ? 2 : 1)) {
        result.outcome = "cycle limit";
        stopped = true;
        break;
      }
      if (renew && !fresh && !evaluate_jacobian(x, gx)) {
        result.outcome = "a cycle with the Jacobian failed";
        stopped = true;
        break;
      }
      renew = false;

      bool accepted = false;
      std::vector<double> xn(n), gn;
      Eigen::VectorXd fn;
      double rn = 0.0;
      while (true) {
        const Eigen::VectorXd du = inverse * f;
        std::vector<double> d(n);
        for (size_t i = 0; i < n; ++i) d[i] = du[static_cast<Eigen::Index>(i)] / weights[i];
        double alpha = 1.0;  // the projection alone keeps the iterate physical
        const int trials = fresh ? 1 + kDirectHalvings : 1;
        for (int trial = 0; trial < trials && !accepted && budget() > 0; ++trial, alpha *= 0.5) {
          for (size_t i = 0; i < n; ++i) xn[i] = x[i] + alpha * d[i];
          if (project) project(xn);
          ++result.map_evaluations;
          if (!map(xn, gn, nullptr) || gn.size() != n) continue;
          fn = scaled_residual(xn, gn);
          rn = norm_of(fn);
          if (rn < kDirectGrowth * r) {
            accepted = true;
            result.damping.push_back(alpha);
          }
        }
        if (accepted || fresh || budget() < 2) break;
        if (!evaluate_jacobian(x, gx)) break;  // an old J: try again with a new one
      }
      if (!accepted) {
        result.outcome = budget() > 0 ? "the Newton step increased the residual" : "cycle limit";
        stopped = true;
        break;
      }

      // Broyden (good) update of the inverse of A = I - J, for F = G - x:
      // A s = -y with s = u_new - u, y = F_new - F.
      const Eigen::VectorXd s = w.cwiseProduct(Eigen::Map<const Eigen::VectorXd>(xn.data(), m)
                                               - Eigen::Map<const Eigen::VectorXd>(x.data(), m));
      const Eigen::VectorXd by = inverse * (f - fn);
      const double denominator = s.dot(by);
      if (std::abs(denominator) > 1e-8 * s.squaredNorm()) {
        const Eigen::RowVectorXd sb = s.transpose() * inverse;
        inverse += ((s - by) / denominator) * sb;
      }
      idle = fresh && rn > 0.5 * result.residual ? idle + 1 : 0;
      fresh = false;
      renew = rn > kDirectReuseRatio * r;
      x = xn;
      gx = gn;
      f = fn;
      r = rn;
      result.residual_history.push_back(r);
      ++result.newton_iterations;
      if (r < result.residual) {
        result.residual = r;
        result.x = x;
        result.gx = gx;
      }
      // Close to the solution a new J that does not help means that |F| is at
      // the noise of the cycle itself.
      if (idle >= kDirectIdleSteps && result.residual <= kDirectNoise * options.tolerance) {
        result.converged = true;
        break;
      }
    }
    if (jacobian.size() > 0) result.dominant_multiplier = jacobian.eigenvalues().cwiseAbs().maxCoeff();

    if (result.residual <= options.tolerance) {
      result.converged = true;
      result.outcome = "converged";
    } else if (result.converged) {
      result.outcome = "converged to the noise of the cycle";
    } else if (!stopped) {
      result.outcome = "iteration limit";
    }
    return result;
  }

}  // namespace adsim
