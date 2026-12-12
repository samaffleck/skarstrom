// AD slice benchmark: accuracy and cost of a forward-mode AD Jacobian
// (adsim/math/ad.h) for the slice of the residual in adsim/equations/
// ad_slice.h, against difference quotients over the solver's own colour
// groups. Experimental; not registered with CTest.
//
// Usage:
//   bench_ad_slice [--samples N] [--cycle C] [--repeat R] [--no-eigen] deck.json [deck.json ...]
//
// For each deck the run is integrated up to cycle C (0-based; default 1), and
// at N states spread over the accepted steps of cycle C (default 60):
//  * the slice's double residual is compared with the engine's residual rows
//    (bit for bit);
//  * the AD columns of the slice (Jet = Dual<16>, ceil(G / 16) passes over the
//    G colour groups) are compared with centred difference quotients of the
//    slice's double residual over the same groups and with the solver's own
//    increments, relative to each column's largest entry (and the one-sided
//    quotient, for reference);
// and at the middle sample the cost of one Jacobian of the slice rows is
// timed (best of R): G double slice evaluations (what the coloured quotient
// spends on these rows), the AD passes with Dual<16>, Dual<8> and Eigen's
// AutoDiffScalar<Matrix<double, 16, 1>>, and the engine's own functions for
// the slice rows (the original double code).

#include "adsim/simulation.h"
#include "adsim/equations/ad_slice.h"
#include "adsim/equations/adsorbent_equations.h"

#include <ida/ida.h>
#include <nvector/nvector_serial.h>

#ifndef ADSIM_AD_BENCH_NO_EIGEN
#include <unsupported/Eigen/AutoDiff>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <string>
#include <vector>

#ifndef ADSIM_AD_BENCH_NO_EIGEN
namespace Eigen {
  // The helpers ad_slice.h calls unqualified, for Eigen's AutoDiffScalar.
  template <class D> inline double val(const AutoDiffScalar<D>& x) { return x.value(); }
  // Eigen 3.4 has no atan for AutoDiffScalar.
  template <class D>
  inline AutoDiffScalar<typename internal::remove_all<D>::type::PlainObject> atan(const AutoDiffScalar<D>& x) {
    using std::atan;
    return MakeAutoDiffScalar(atan(x.value()), x.derivatives() * (1.0 / (1.0 + x.value() * x.value())));
  }
}
#endif

namespace {

  using Clock = std::chrono::steady_clock;
  using adsim::ad::Jet;

  template <class F>
  double BestOf(int repeat, F&& f) {
    double best = std::numeric_limits<double>::infinity();
    for (int r = 0; r < repeat; ++r) {
      const auto t0 = Clock::now();
      f();
      best = std::min(best, std::chrono::duration<double>(Clock::now() - t0).count());
    }
    return best;
  }

  struct Options {
    int samples = 60;
    int cycle = 1;
    int repeat = 200;
    bool eigen = true;
  };

  struct Outlier {
    double rel;
    std::string text;
  };

  struct DeckStats {
    int samples = 0;
    long rows_checked = 0;
    long rows_bit_identical = 0;
    double max_row_diff = 0.0;
    long entries = 0;
    long within = 0;          // |AD - centred| <= 1e-6 colmax
    double max_rel = 0.0;
    double max_rel_forward = 0.0;
    long forward_within = 0;  // |AD - one-sided| <= 1e-6 colmax
    std::vector<Outlier> outliers;
    std::map<std::string, long> outlier_kinds;
    // Outliers whose centred quotient lies within the range of the AD
    // derivative at y - h, y and y + h (the derivative changes inside the
    // increment: a kink or a curvature on a scale below h), by cause.
    long explained = 0;
    long rich_within = 0;  // |AD - 4th-order quotient| <= 1e-6 colmax
    long clean_entries = 0, clean_within = 0;  // no mole fraction within 10 h of 0 in the row's stencil
    double clean_max_rel = 0.0;
    std::map<std::string, long> explained_by;
    std::vector<Outlier> unexplained;
    int colours = 0;
    // timing at the middle sample [s]
    double t_double = 0, t_jet = 0, t_dual8 = 0, t_eigen = 0, t_engine = 0;
    int passes16 = 0, passes8 = 0;
    long slice_rows = 0, n = 0;
  };

  template <class S, int W>
  void SeedPass(int pass, const std::vector<int>& group_of, const double* y, const double* yp, double c_j,
                std::vector<S>& yS, std::vector<S>& ypS) {
    const std::size_t n = group_of.size();
    for (std::size_t j = 0; j < n; ++j) {
      yS[j] = S(y[j]);
      ypS[j] = S(yp[j]);
      const int lane = group_of[j] - W * pass;
      if (group_of[j] >= 0 && lane >= 0 && lane < W) {
        if constexpr (adsim::ad::IsDual<S>::value) {
          yS[j].d[lane] = 1.0;
          ypS[j].d[lane] = c_j;
        } else {
          yS[j].derivatives().setZero();
          ypS[j].derivatives().setZero();
          yS[j].derivatives()[lane] = 1.0;
          ypS[j].derivatives()[lane] = c_j;
        }
      }
    }
  }

  template <class S>
  void ZeroDerivs(std::vector<S>& v) {
    if constexpr (!adsim::ad::IsDual<S>::value)
      for (auto& x : v) x.derivatives().setZero();
  }

  void SampleState(adsim::Simulation& sim, adsim::AdSlice*& slice_ptr, DeckStats& st, bool time_it,
                   const Options& opt) {
    adsim::UserData& data = sim.Data();
    adsim::CoupledSolver& solver = *sim.BlockingSolver();
    const adsim::BandedJacobian& jac = solver.GetJacobian();
    const auto& groups = jac.ColourGroups();
    if (groups.empty()) return;
    void* ida = solver.GetSolverData().IdaMemory();

    N_Vector ycur = nullptr, ypcur = nullptr;
    IDAGetCurrentY(ida, &ycur);
    IDAGetCurrentYp(ida, &ypcur);
    double t = 0.0, hh = 0.0;
    IDAGetCurrentTime(ida, &t);
    IDAGetLastStep(ida, &hh);
    if (!(hh > 0.0)) return;
    const double c_j = 1.0 / hh;
    N_Vector yv = N_VClone(ycur), ypv = N_VClone(ypcur), rv = N_VClone(ycur), ewt = N_VClone(ycur);
    N_VScale(1.0, ycur, yv);
    N_VScale(1.0, ypcur, ypv);
    IDAGetErrWeights(ida, ewt);
    if (adsim::UpdateResiduals(t, yv, ypv, rv, &data) != 0) {
      for (N_Vector v : { yv, ypv, rv, ewt }) N_VDestroy(v);
      return;
    }
    if (!slice_ptr) slice_ptr = new adsim::AdSlice(data);
    adsim::AdSlice& slice = *slice_ptr;
    slice.Capture();
    const std::ptrdiff_t n = slice.Size();
    if (n != N_VGetLength(yv)) throw std::runtime_error("layout size mismatch");
    const double* y = N_VGetArrayPointer(yv);
    const double* yp = N_VGetArrayPointer(ypv);
    const double* r = N_VGetArrayPointer(rv);
    const double* w = N_VGetArrayPointer(ewt);

    // 1. Bit identity of the double slice.
    std::vector<double> res(n, 0.0);
    slice.Residual(y, yp, res.data());
    std::vector<char> is_row(n, 0);
    for (auto i : slice.Rows()) {
      is_row[i] = 1;
      ++st.rows_checked;
      if (res[i] == r[i]) ++st.rows_bit_identical;
      st.max_row_diff = std::max(st.max_row_diff, std::abs(res[i] - r[i]) / std::max(1e-300, std::abs(r[i])));
    }

    // 2. AD columns against centred quotients.
    const int G = static_cast<int>(groups.size());
    std::vector<int> group_of(n, -1);
    for (int g = 0; g < G; ++g)
      for (auto j : groups[g]) group_of[j] = g;
    std::vector<double> h(n);
    for (std::ptrdiff_t j = 0; j < n; ++j) h[j] = jac.IncrementOf(j, y[j], yp[j], w[j], hh);

    const int passes = (G + adsim::ad::kJetWidth - 1) / adsim::ad::kJetWidth;
    std::vector<Jet> yJ(n), ypJ(n), rJ(n);
    std::vector<std::vector<Jet>> lanes(passes);
    for (int p = 0; p < passes; ++p) {
      SeedPass<Jet, adsim::ad::kJetWidth>(p, group_of, y, yp, c_j, yJ, ypJ);
      for (auto& x : rJ) x = Jet(0.0);
      slice.Residual(yJ.data(), ypJ.data(), rJ.data());
      lanes[p] = rJ;
      for (auto i : slice.Rows())
        if (rJ[i].v != res[i])
          throw std::runtime_error("the dual value differs from the double residual at row " + slice.NameOf(i) +
                                   "@" + std::to_string(slice.CellOf(i)));
    }

    std::vector<double> yt(y, y + n), ypt(yp, yp + n), fp(n), fm(n);
    std::vector<Jet> yE(n), ypE(n), rPlus(n), rMinus(n);
    // AD at the state with group g moved by +/- h (lane 0 seeds the group).
    auto ad_at = [&](int g, double sign, std::vector<Jet>& out) {
      for (std::ptrdiff_t k = 0; k < n; ++k) { yE[k] = Jet(y[k]); ypE[k] = Jet(yp[k]); }
      for (auto j : groups[g]) {
        yE[j] = Jet(y[j] + sign * h[j]);
        ypE[j] = Jet(yp[j] + sign * c_j * h[j]);
        yE[j].d[0] = 1.0;
        ypE[j].d[0] = c_j;
      }
      slice.Residual(yE.data(), ypE.data(), out.data());
    };
    // The cause of a derivative that changes inside the increment, from the
    // state around row i: a mole fraction within 10 h of zero in the WENO
    // stencil (the BoundFace clamp, the WENO weights and the Sips trace
    // region all bend there), or a face velocity in the smoothed upwind band.
    int max_cell = 0;
    for (std::ptrdiff_t k = 0; k < n; ++k) max_cell = std::max(max_cell, slice.CellOf(k));
    std::vector<char> zero_cell(max_cell + 1, 0), slow_cell(max_cell + 1, 0);
    for (std::ptrdiff_t k = 0; k < n; ++k) {
      const std::string nm = slice.NameOf(k);
      if (nm[0] == 'y' && std::abs(y[k]) < 10.0 * std::abs(h[k])) zero_cell[slice.CellOf(k)] = 1;
      if (nm == "u" && std::abs(y[k]) < 2e-5) slow_cell[slice.CellOf(k)] = 1;
    }
    auto near = [&](const std::vector<char>& flag, std::ptrdiff_t i) {
      const int ci = slice.CellOf(i);
      for (int c = std::max(0, ci - 2); c <= std::min(max_cell, ci + 2); ++c)
        if (flag[c]) return true;
      return false;
    };
    auto cause_of = [&](std::ptrdiff_t i, std::ptrdiff_t) -> std::string {
      if (near(zero_cell, i)) return "a mole fraction within 10 h of 0 in the stencil (BoundFace clamp, WENO weights, Sips trace)";
      if (near(slow_cell, i)) return "|u| < 20 um/s in the stencil (smoothed upwind blend)";
      return "no near-zero mole fraction or slow face in the stencil";
    };
    // The full residual (every row) at y +/- h e_g, for each column's largest
    // entry: a ghost-cell column has its largest entries in boundary-condition
    // rows, outside the slice.
    N_Vector yF = N_VClone(yv), ypF = N_VClone(yv), rF = N_VClone(yv);
    std::vector<double> Fp(n), Fm(n);
    auto full_at = [&](int g, double sign, std::vector<double>& out) {
      double* a = N_VGetArrayPointer(yF);
      double* b = N_VGetArrayPointer(ypF);
      std::copy(y, y + n, a);
      std::copy(yp, yp + n, b);
      for (auto j : groups[g]) { a[j] += sign * h[j]; b[j] += sign * c_j * h[j]; }
      adsim::UpdateResiduals(t, yF, ypF, rF, &data);
      const double* r_ = N_VGetArrayPointer(rF);
      std::copy(r_, r_ + n, out.begin());
    };
    // Fourth-order centred quotient (Richardson over h and h / 2) of group g.
    std::vector<double> f2p(n), f2m(n), f10p(n), f10m(n);
    auto richardson_at = [&](int g) {
      for (auto j : groups[g]) { yt[j] = y[j] + 0.5 * h[j]; ypt[j] = yp[j] + 0.5 * c_j * h[j]; }
      slice.Residual(yt.data(), ypt.data(), f2p.data());
      for (auto j : groups[g]) { yt[j] = y[j] - 0.5 * h[j]; ypt[j] = yp[j] - 0.5 * c_j * h[j]; }
      slice.Residual(yt.data(), ypt.data(), f2m.data());
      for (auto j : groups[g]) { yt[j] = y[j]; ypt[j] = yp[j]; }
    };
    for (int g = 0; g < G; ++g) {
      for (auto j : groups[g]) { yt[j] = y[j] + h[j]; ypt[j] = yp[j] + c_j * h[j]; }
      slice.Residual(yt.data(), ypt.data(), fp.data());
      for (auto j : groups[g]) { yt[j] = y[j] - h[j]; ypt[j] = yp[j] - c_j * h[j]; }
      slice.Residual(yt.data(), ypt.data(), fm.data());
      for (auto j : groups[g]) { yt[j] = y[j]; ypt[j] = yp[j]; }
      full_at(g, +1.0, Fp);
      full_at(g, -1.0, Fm);
      richardson_at(g);
      bool have_pm = false, have_rich = true, have_big = false;
      const int p = g / adsim::ad::kJetWidth, lane = g % adsim::ad::kJetWidth;
      for (auto j : groups[g]) {
        const auto [b, e] = jac.PatternRows(j);
        double colmax = 0.0;  // over every pattern row of the column (the full residual)
        for (auto it = b; it != e; ++it) colmax = std::max(colmax, std::abs((Fp[*it] - Fm[*it]) / (2.0 * h[j])));
        for (auto it = b; it != e; ++it) {
          const auto i = *it;
          if (!is_row[i]) continue;
          const double dq = (fp[i] - fm[i]) / (2.0 * h[j]);
          const double fwd = (fp[i] - res[i]) / h[j];
          const double ad = lanes[p][i].d[lane];
          ++st.entries;
          const double scale = colmax > 0.0 ? colmax : 1.0;
          const double rel = std::abs(ad - dq) / scale;
          const double rich4 = (8.0 * (f2p[i] - f2m[i]) - (fp[i] - fm[i])) / (6.0 * h[j]);
          if (std::abs(ad - rich4) <= 1e-6 * scale) ++st.rich_within;
          const bool clean = !near(zero_cell, i);
          if (clean) { ++st.clean_entries; if (rel <= 1e-6) ++st.clean_within; else st.clean_max_rel = std::max(st.clean_max_rel, rel); }
          const double rel_f = std::abs(ad - fwd) / scale;
          st.max_rel_forward = std::max(st.max_rel_forward, rel_f);
          if (rel_f <= 1e-6) ++st.forward_within;
          if (rel <= 1e-6) { ++st.within; continue; }
          st.max_rel = std::max(st.max_rel, rel);
          // Round-off of the quotient itself: eps |F| / h, with |F| the
          // largest of the three residual values of row i.
          const double noise = 64.0 * 2.2e-16 * std::max({ std::abs(fp[i]), std::abs(fm[i]), std::abs(res[i]) }) / std::abs(h[j]);
          if (std::abs(ad - dq) <= noise) {
            ++st.explained;
            ++st.explained_by["round-off of the quotient (|AD - DQ| <= 64 eps |F| / h)"];
            continue;
          }
          if (!have_rich) { richardson_at(g); have_rich = true; }
          const double rich = (8.0 * (f2p[i] - f2m[i]) - (fp[i] - fm[i])) / (6.0 * h[j]);
          if (std::abs(ad - rich) <= 1e-6 * scale) {
            ++st.explained;
            ++st.explained_by["truncation error of the centred quotient (the 4th-order quotient agrees to 1e-6)"];
            continue;
          }
          if (!have_big) {
            for (auto jj : groups[g]) { yt[jj] = y[jj] + 10.0 * h[jj]; ypt[jj] = yp[jj] + 10.0 * c_j * h[jj]; }
            slice.Residual(yt.data(), ypt.data(), f10p.data());
            for (auto jj : groups[g]) { yt[jj] = y[jj] - 10.0 * h[jj]; ypt[jj] = yp[jj] - 10.0 * c_j * h[jj]; }
            slice.Residual(yt.data(), ypt.data(), f10m.data());
            for (auto jj : groups[g]) { yt[jj] = y[jj]; ypt[jj] = yp[jj]; }
            have_big = true;
          }
          const double dq10 = (f10p[i] - f10m[i]) / (20.0 * h[j]);
          if (std::abs(ad - dq10) <= 1e-6 * scale && std::abs(dq10 - dq) > 0.5 * std::abs(ad - dq)) {
            ++st.explained;
            ++st.explained_by["round-off of the centred quotient (the quotient with 10 h agrees to 1e-6)"];
            continue;
          }
          if (!have_pm) { ad_at(g, +1.0, rPlus); ad_at(g, -1.0, rMinus); have_pm = true; }
          const double a_p = rPlus[i].d[0], a_m = rMinus[i].d[0];
          const double lo = std::min({ ad, a_p, a_m }) - 1e-6 * scale, hi = std::max({ ad, a_p, a_m }) + 1e-6 * scale;
          // A branch taken only at the base point: the derivatives at y - h
          // and y + h agree with each other and with the quotient, the one at
          // y differs (a clamp active at y but not at y +/- h: BoundFace on a
          // round-off-level mole fraction; it vanishes with BoundFace off).
          if (std::abs(a_p - a_m) <= 1e-5 * scale && std::abs(0.5 * (a_p + a_m) - dq) <= 1e-5 * scale) {
            ++st.explained;
            ++st.explained_by["a branch taken only at the base point (BoundFace clamp at a round-off-level mole fraction), " +
                              cause_of(i, j)];
            continue;
          }
          // Several branches inside +/- h: the derivative jumps between the
          // three points (so the secant need not lie in their range).
          const bool jumps = std::abs(a_p - a_m) > 1e-5 * scale || std::abs(ad - a_p) > 1e-5 * scale;
          if (!(dq >= lo && dq <= hi) && jumps && near(zero_cell, i)) {
            ++st.explained;
            ++st.explained_by["several branches inside +/- h (the derivative jumps between y - h, y, y + h), " + cause_of(i, j)];
            continue;
          }
          if (dq >= lo && dq <= hi) {
            ++st.explained;
            ++st.explained_by["the AD derivative changes inside +/- h (kink or curvature below the increment's scale), " + cause_of(i, j)];
          } else if (st.unexplained.size() < 40) {
            char buf[320];
            std::snprintf(buf, sizeof(buf), "t=%.4g row %s@%d col %s@%d AD=% .6e AD(y-h)=% .6e AD(y+h)=% .6e centred=% .6e rel=%.2e",
                          t, slice.NameOf(i).c_str(), slice.CellOf(i), slice.NameOf(j).c_str(), slice.CellOf(j),
                          ad, a_m, a_p, dq, rel);
            st.unexplained.push_back({ rel, buf });
          }
          const std::string kind = slice.NameOf(i) + " <- " + slice.NameOf(j) + " (d cell " +
                                   std::to_string(slice.CellOf(i) - slice.CellOf(j)) + ")";
          ++st.outlier_kinds[kind];
          {
            char buf[320];
            std::snprintf(buf, sizeof(buf),
                          "t=%.4g row %s@%d col %s@%d  AD=% .6e  centred=% .6e  one-sided=% .6e  colmax=%.3e  rel=%.2e",
                          t, slice.NameOf(i).c_str(), slice.CellOf(i), slice.NameOf(j).c_str(), slice.CellOf(j),
                          ad, dq, fwd, colmax, rel);
            st.outliers.push_back({ rel, buf });
            if (st.outliers.size() > 400) {
              std::sort(st.outliers.begin(), st.outliers.end(), [](const Outlier& a, const Outlier& b) { return a.rel > b.rel; });
              st.outliers.resize(40);
            }
          }
        }
      }
    }
    st.colours = G;
    ++st.samples;

    // 3. Cost at this state.
    if (time_it) {
      const int R = opt.repeat;
      st.n = n;
      st.slice_rows = static_cast<long>(slice.Rows().size());
      st.passes16 = passes;
      st.t_double = BestOf(R, [&] { slice.Residual(y, yp, res.data()); });
      st.t_jet = BestOf(R, [&] {
        for (int p = 0; p < passes; ++p) {
          SeedPass<Jet, 16>(p, group_of, y, yp, c_j, yJ, ypJ);
          slice.Residual(yJ.data(), ypJ.data(), rJ.data());
        }
      });
      using D8 = adsim::ad::Dual<8>;
      const int passes8 = (G + 7) / 8;
      st.passes8 = passes8;
      std::vector<D8> y8(n), yp8(n), r8(n);
      st.t_dual8 = BestOf(R, [&] {
        for (int p = 0; p < passes8; ++p) {
          SeedPass<D8, 8>(p, group_of, y, yp, c_j, y8, yp8);
          slice.Residual(y8.data(), yp8.data(), r8.data());
        }
      });
#ifndef ADSIM_AD_BENCH_NO_EIGEN
      if (opt.eigen) {
        using E = Eigen::AutoDiffScalar<Eigen::Matrix<double, 16, 1>>;
        std::vector<E> yE(n), ypE(n), rE(n);
        ZeroDerivs(yE); ZeroDerivs(ypE); ZeroDerivs(rE);
        // Check once that Eigen's derivatives agree with ours.
        SeedPass<E, 16>(0, group_of, y, yp, c_j, yE, ypE);
        slice.Residual(yE.data(), ypE.data(), rE.data());
        double max_diff = 0.0;
        for (auto i : slice.Rows())
          for (int k = 0; k < 16; ++k)
            max_diff = std::max(max_diff, std::abs(rE[i].derivatives()[k] - lanes[0][i].d[k]) /
                                              std::max(1.0, std::abs(lanes[0][i].d[k])));
        std::printf("  eigen vs Dual<16> lanes, pass 0: max diff %.3e\n", max_diff);
        st.t_eigen = BestOf(std::max(1, R / 4), [&] {
          for (int p = 0; p < passes; ++p) {
            SeedPass<E, 16>(p, group_of, y, yp, c_j, yE, ypE);
            slice.Residual(yE.data(), ypE.data(), rE.data());
          }
        });
      }
#endif
      // The engine's own functions for the slice rows (state at y, yp).
      adsim::UpdateResiduals(t, yv, ypv, rv, &data);
      const auto comps = data.fluid.components_;
      std::vector<std::pair<std::size_t, std::string>> loadings;
      for (const auto& [id, cm] : data.state.ads_concentration)
        for (const auto& [c, eq] : cm) loadings.emplace_back(id, c);
      st.t_engine = BestOf(R, [&] {
        adsim::UpdateConcentration(&data);
        for (const auto& c : comps) adsim::UpdateMoleFractionFace(&data, c);
        for (const auto& [id, cm] : data.state.ads_concentration)
          adsim::UpdateEquilibriumAdsorbedConcentration(&data, id, comps.front());
        for (const auto& [id, c] : loadings) adsim::UpdateAdsorbedConcentration(&data, id, c);
        for (const auto& c : comps) adsim::UpdateMoleFraction(&data, c);
        adsim::UpdatePressure(&data);
      });
    }
    for (N_Vector v : { yv, ypv, rv, ewt, yF, ypF, rF }) N_VDestroy(v);
  }

  void RunDeck(const std::string& path, const Options& opt) {
    const std::string name = std::filesystem::path(path).stem().string();
    // Pass 1: count the accepted steps of the target cycle.
    long steps_in_cycle = 0;
    {
      adsim::Simulation sim = adsim::Simulation::FromFile(path);
      adsim::RunOptions run;
      run.cycles = opt.cycle + 1;
      run.on_step = [&](double, double, double, int cycle, int) { if (cycle == opt.cycle) ++steps_in_cycle; };
      sim.Run(run);
    }
    const long stride = std::max<long>(1, steps_in_cycle / (opt.samples + 2));

    DeckStats st;
    adsim::Simulation sim = adsim::Simulation::FromFile(path);
    adsim::AdSlice* slice = nullptr;
    adsim::RunOptions run;
    run.cycles = opt.cycle + 1;
    long k = 0;
    bool timed = false;
    std::string error;
    run.on_step = [&](double, double, double, int cycle, int) {
      if (cycle != opt.cycle || !error.empty()) return;
      if (++k % stride != 0 || st.samples >= opt.samples) return;
      try {
        const bool time_it = !timed && st.samples >= opt.samples / 2;
        SampleState(sim, slice, st, time_it, opt);
        if (time_it && st.t_double > 0.0) timed = true;
      } catch (const std::exception& e) {
        error = e.what();
      }
    };
    sim.Run(run);
    delete slice;
    if (!error.empty()) {
      std::printf("%s: ERROR %s\n", name.c_str(), error.c_str());
      return;
    }

    std::printf("== %s (cycle %d, %ld accepted steps, %d samples, %d colour groups, n = %ld, slice rows = %ld)\n",
                name.c_str(), opt.cycle, steps_in_cycle, st.samples, st.colours, st.n, st.slice_rows);
    std::printf("  double slice vs engine residual: %ld / %ld rows bit-identical (max rel diff %.3e)\n",
                st.rows_bit_identical, st.rows_checked, st.max_row_diff);
    std::printf("  AD vs centred DQ: %ld / %ld pattern entries within 1e-6 colmax (%.4f %%), max rel %.3e\n",
                st.within, st.entries, st.entries ? 100.0 * st.within / st.entries : 0.0, st.max_rel);
    std::printf("  AD vs centred DQ, rows with no mole fraction within 10 h of 0 in the stencil: %ld / %ld within 1e-6 (%.4f %%), max rel %.3e\n",
                st.clean_within, st.clean_entries, st.clean_entries ? 100.0 * st.clean_within / st.clean_entries : 0.0,
                st.clean_max_rel);
    std::printf("  AD vs the 4th-order centred quotient (Richardson over h, h / 2): %ld / %ld within 1e-6 (%.4f %%)\n",
                st.rich_within, st.entries, st.entries ? 100.0 * st.rich_within / st.entries : 0.0);
    std::printf("  AD vs one-sided DQ: %ld / %ld within 1e-6 colmax (%.4f %%), max rel %.3e\n",
                st.forward_within, st.entries, st.entries ? 100.0 * st.forward_within / st.entries : 0.0,
                st.max_rel_forward);
    const long outliers = st.entries - st.within;
    std::printf("  outliers: %ld; explained: %ld\n",
                outliers, st.explained);
    for (const auto& [why, count] : st.explained_by) std::printf("    explained, %s: %ld\n", why.c_str(), count);
    std::printf("  unexplained outliers: %ld\n", outliers - st.explained);
    for (const auto& o : st.unexplained) std::printf("    %s\n", o.text.c_str());
    if (std::getenv("ADSLICE_KINDS"))
      for (const auto& [kind, count] : st.outlier_kinds) std::printf("    outliers %-40s %ld\n", kind.c_str(), count);
    std::sort(st.outliers.begin(), st.outliers.end(), [](const Outlier& a, const Outlier& b) { return a.rel > b.rel; });
    for (std::size_t i = 0; i < st.outliers.size() && i < 12; ++i) std::printf("    %s\n", st.outliers[i].text.c_str());
    if (st.t_double > 0.0) {
      const double dq = st.colours * st.t_double;
      std::printf("  cost of one slice Jacobian (best of %d): double slice %.2f us x %d groups = %.2f us\n",
                  opt.repeat, 1e6 * st.t_double, st.colours, 1e6 * dq);
      std::printf("    Dual<16> x %d passes: %.2f us  -> %.3f x the coloured quotient\n", st.passes16, 1e6 * st.t_jet, st.t_jet / dq);
      std::printf("    Dual<8>  x %d passes: %.2f us  -> %.3f x\n", st.passes8, 1e6 * st.t_dual8, st.t_dual8 / dq);
      if (st.t_eigen > 0.0)
        std::printf("    Eigen AutoDiffScalar<16> x %d passes: %.2f us  -> %.3f x (%.2f x Dual<16>)\n",
                    st.passes16, 1e6 * st.t_eigen, st.t_eigen / dq, st.t_eigen / st.t_jet);
      std::printf("    engine's own slice functions (double): %.2f us; templated double slice: %.2f us (%.3f x)\n",
                  1e6 * st.t_engine, 1e6 * st.t_double, st.t_double / st.t_engine);
    }
    std::fflush(stdout);
  }

} // namespace

int main(int argc, char** argv) {
  Options opt;
  std::vector<std::string> decks;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--samples" && i + 1 < argc) opt.samples = std::atoi(argv[++i]);
    else if (arg == "--cycle" && i + 1 < argc) opt.cycle = std::atoi(argv[++i]);
    else if (arg == "--repeat" && i + 1 < argc) opt.repeat = std::max(1, std::atoi(argv[++i]));
    else if (arg == "--no-eigen") opt.eigen = false;
    else decks.push_back(arg);
  }
  if (decks.empty()) {
    std::fprintf(stderr, "usage: %s [--samples N] [--cycle C] [--repeat R] [--no-eigen] deck.json ...\n", argv[0]);
    return 2;
  }
  for (const auto& d : decks) RunDeck(d, opt);
  return 0;
}
