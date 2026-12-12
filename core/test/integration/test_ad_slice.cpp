// test_ad_slice.cpp
//
// The AD slice (adsim/equations/ad_slice.h): a templated copy of the mass
// balances, the upwind / WENO faces, the isotherms and the LDF rate. At the
// end of one cycle of a four-step VSA deck (30 cells):
//  * the double instantiation reproduces the engine's residual rows bit for
//    bit (the copy is faithful);
//  * the Dual<16> instantiation has the same values;
//  * its columns, over the solver's own colour groups, agree with a
//    fourth-order centred difference quotient of the double slice (to 1e-6
//    of the column's largest entry, on 99 % of the entries).
// The ColouredCentred Jacobian mode (jacobian.h) completes the same deck and
// counts its extra residual calls; Coloured counts none.

#include <algorithm>
#include <cmath>
#include <vector>

#include <gtest/gtest.h>

#include <ida/ida.h>
#include <nvector/nvector_serial.h>

#include "adsim/equations/ad_slice.h"
#include "adsim/objects/user_data.h"
#include "adsim/solver/coupled_solver.h"

namespace adsim {

  namespace {
    void LoadNguyen(UserData& data, JacobianMode mode) {
      LoadFromJson(data, "../examples/decks/Nguyen2023_Exp_I.json");
      data.settings.jacobian_mode_ = mode;
      for (auto& layer : data.bed.layers_.layers_) layer.domain_.n_cells = 30;
      data.cycle.number_of_cycles_ = 1;
    }
  } // namespace

  TEST(AdSlice, DoubleIsBitIdenticalAndDualColumnsMatchQuotients) {
    UserData data;
    LoadNguyen(data, JacobianMode::Coloured);
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);

    void* ida = solver.GetSolverData().IdaMemory();
    N_Vector ycur = nullptr, ypcur = nullptr;
    IDAGetCurrentY(ida, &ycur);
    IDAGetCurrentYp(ida, &ypcur);
    double t = 0.0, hh = 0.0;
    IDAGetCurrentTime(ida, &t);
    IDAGetLastStep(ida, &hh);
    ASSERT_GT(hh, 0.0);
    const double c_j = 1.0 / hh;
    N_Vector yv = N_VClone(ycur), ypv = N_VClone(ypcur), rv = N_VClone(ycur), ewt = N_VClone(ycur);
    N_VScale(1.0, ycur, yv);
    N_VScale(1.0, ypcur, ypv);
    IDAGetErrWeights(ida, ewt);
    ASSERT_EQ(UpdateResiduals(t, yv, ypv, rv, &data), 0);

    AdSlice slice(data);
    slice.Capture();
    const std::ptrdiff_t n = slice.Size();
    ASSERT_EQ(n, N_VGetLength(yv));
    const double* y = N_VGetArrayPointer(yv);
    const double* yp = N_VGetArrayPointer(ypv);
    const double* r = N_VGetArrayPointer(rv);
    ASSERT_GT(slice.Rows().size(), 0u);

    std::vector<double> res(n, 0.0);
    slice.Residual(y, yp, res.data());
    for (auto i : slice.Rows())
      ASSERT_EQ(res[i], r[i]) << "row " << slice.NameOf(i) << "@" << slice.CellOf(i);

    const auto& jac = solver.GetJacobian();
    const auto& groups = jac.ColourGroups();
    ASSERT_FALSE(groups.empty());
    std::vector<int> group_of(n, -1);
    for (int g = 0; g < static_cast<int>(groups.size()); ++g)
      for (auto j : groups[g]) group_of[j] = g;
    std::vector<double> h(n);
    const double* w = N_VGetArrayPointer(ewt);
    for (std::ptrdiff_t j = 0; j < n; ++j) h[j] = jac.IncrementOf(j, y[j], yp[j], w[j], hh);
    std::vector<char> is_row(n, 0);
    for (auto i : slice.Rows()) is_row[i] = 1;

    long entries = 0, agree = 0;
    std::vector<ad::Jet> yJ(n), ypJ(n), rJ(n);
    std::vector<double> yt(y, y + n), ypt(yp, yp + n), f1p(n), f1m(n), f2p(n), f2m(n);
    auto eval = [&](int g, double s, std::vector<double>& out) {
      for (auto j : groups[g]) { yt[j] = y[j] + s * h[j]; ypt[j] = yp[j] + s * c_j * h[j]; }
      slice.Residual(yt.data(), ypt.data(), out.data());
      for (auto j : groups[g]) { yt[j] = y[j]; ypt[j] = yp[j]; }
    };
    for (int g = 0; g < static_cast<int>(groups.size()); ++g) {
      const int lane = g % ad::kJetWidth;
      if (lane == 0) {
        const int pass = g / ad::kJetWidth;
        for (std::ptrdiff_t j = 0; j < n; ++j) {
          yJ[j] = ad::Jet(y[j]);
          ypJ[j] = ad::Jet(yp[j]);
          const int l = group_of[j] - ad::kJetWidth * pass;
          if (group_of[j] >= 0 && l >= 0 && l < ad::kJetWidth) { yJ[j].d[l] = 1.0; ypJ[j].d[l] = c_j; }
        }
        slice.Residual(yJ.data(), ypJ.data(), rJ.data());
        for (auto i : slice.Rows()) ASSERT_EQ(rJ[i].v, res[i]);
      }
      eval(g, 1.0, f1p);
      eval(g, -1.0, f1m);
      eval(g, 0.5, f2p);
      eval(g, -0.5, f2m);
      for (auto j : groups[g]) {
        const auto [b, e] = jac.PatternRows(j);
        double colmax = 0.0;
        for (auto it = b; it != e; ++it)
          if (is_row[*it]) colmax = std::max(colmax, std::abs(rJ[*it].d[lane]));
        if (!(colmax > 0.0)) continue;
        for (auto it = b; it != e; ++it) {
          const auto i = *it;
          if (!is_row[i]) continue;
          const double dq4 = (8.0 * (f2p[i] - f2m[i]) - (f1p[i] - f1m[i])) / (6.0 * h[j]);
          ++entries;
          if (std::abs(rJ[i].d[lane] - dq4) <= 1e-6 * colmax) ++agree;
        }
      }
    }
    ASSERT_GT(entries, 1000);
    // A few entries at the steep front differ by the 4th-order quotient's own
    // truncation error (bench_ad_slice classifies every such entry; at this
    // state 1782 / 1790 agree). An AD error would break whole columns.
    EXPECT_GE(static_cast<double>(agree) / entries, 0.99) << agree << " / " << entries;
    for (N_Vector v : { yv, ypv, rv, ewt }) N_VDestroy(v);
  }

  TEST(AdSlice, CentredJacobianModeRuns) {
    UserData coloured;
    LoadNguyen(coloured, JacobianMode::Coloured);
    CoupledSolver s1{coloured};
    ASSERT_GE(s1.IntegrateCycle(coloured.cycle, false), 0);
    EXPECT_EQ(s1.GetJacobian().NumCentredExtraResidualEvals(), 0);

    UserData centred;
    LoadNguyen(centred, JacobianMode::ColouredCentred);
    CoupledSolver s2{centred};
    ASSERT_GE(s2.IntegrateCycle(centred.cycle, false), 0);
    const auto& jac = s2.GetJacobian();
    EXPECT_GT(jac.NumCentredExtraResidualEvals(), 0);
    EXPECT_LT(jac.NumCentredExtraResidualEvals(), jac.NumResidualEvals());
    EXPECT_EQ(jac.NumColours(), s1.GetJacobian().NumColours());
    // The same cycle to within the integration tolerance.
    const auto& y1 = coloured.state.mole_fraction.at(coloured.fluid.components_.front()).var;
    const auto& y2 = centred.state.mole_fraction.at(centred.fluid.components_.front()).var;
    ASSERT_EQ(y1.size(), y2.size());
    for (size_t i = 0; i < y1.size(); ++i) EXPECT_NEAR(y1[i], y2[i], 1e-3);
  }

} // namespace adsim
