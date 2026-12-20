/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The isotherm pressure basis (adsorbent[ID].isotherm_pressure_basis[C]):
//   * the fitter recovers a synthetic isotherm written in the fugacity, with
//     phi of the pure component at each point;
//   * IAST in phi y is IAST in y when phi = 1, bit for bit, and is exact in
//     the fugacity (f_i = x_i f_i°) otherwise;
//   * the isosteric heat of an isotherm read at phi y is q_st on the fugacity
//     basis, R T^2 (d ln f / dT)_q;
//   * the basis is saved only when it is not the default, and round-trips.

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

#include "adsim/equations/equation_of_state.h"
#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/objects/component_properties.h"
#include "adsim/simulation.h"
#include "adsim/solver/isotherm_fit.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

constexpr double kR = constants::kIdealGasConstant;

// Langmuir in the argument x (a partial pressure or a fugacity [Pa]):
// q = qs b x / (1 + b x), b = b0 exp(Q / (R T)).
double LangmuirIn(double x, double T, double qs, double b0, double Q) {
  const double b = b0 * std::exp(Q / (kR * T));
  return qs * b * x / (1.0 + b * x);
}

TEST(FugacityBasis, PureFugacityCoefficientMatchesTheCubic) {
  const ComponentProperties* p = FindComponentProperties("CarbonDioxide");
  ASSERT_NE(p, nullptr);
  const double Tc = p->T_critical, Pc = p->p_critical, w = p->acentric, y = 1.0;
  const CubicEOS eos = CubicEOS::Make(CubicModel::PengRobinson, 1, &Tc, &Pc, &w);
  const double T = 303.15, P = 20e5;
  const CubicMixture m = eos.Mix(T, &y);
  const double Z = eos.CompressibilityFactor(T, P, m);
  double ln_phi = 0.0;
  eos.LnFugacityCoefficients(T, P, Z, m, &ln_phi);
  EXPECT_DOUBLE_EQ(isofit::PureFugacityCoefficient("CarbonDioxide", CubicModel::PengRobinson, T, P),
                   std::exp(ln_phi));
  // CO2 at 20 bar and 30 °C is clearly non-ideal: phi ~ 0.9.
  EXPECT_LT(std::exp(ln_phi), 0.93);
  EXPECT_GT(std::exp(ln_phi), 0.85);
  EXPECT_DOUBLE_EQ(isofit::PureFugacityCoefficient("CarbonDioxide", CubicModel::PengRobinson, T, 0.0), 1.0);
  EXPECT_TRUE(std::isnan(isofit::PureFugacityCoefficient("NotAFluid", CubicModel::PengRobinson, T, P)));
}

// Synthetic data from a Langmuir in the fugacity of CO2 (Peng-Robinson), at
// three temperatures up to 30 bar: the fit on the fugacity basis recovers the
// parameters; the fit on the partial-pressure basis cannot (phi falls to
// ~0.87 at 30 bar).
TEST(FugacityBasis, FitRecoversAFugacityBasisIsotherm) {
  const double qs = 5.0, b0 = 2.0e-10, Q = 25000.0;
  std::vector<isofit::Point> pts;
  for (double T : {283.15, 303.15, 323.15}) {
    for (double P = 0.5e5; P <= 30.01e5; P += 2.5e5) {
      const double phi = isofit::PureFugacityCoefficient("CarbonDioxide", CubicModel::PengRobinson, T, P);
      isofit::Point pt;
      pt.P = P;
      pt.T = T;
      pt.y = 1.0;
      pt.q = LangmuirIn(phi * P, T, qs, b0, Q);
      pts.push_back(pt);
    }
  }
  std::vector<isofit::ParamSpec> specs;
  double t_ref = 0.0;
  std::string err;
  ASSERT_TRUE(isofit::DefaultSpecs(IsothermType::SINGLE_SITE_LANGMUIR_P, pts, specs, t_ref, err)) << err;

  isofit::FitOptions opt;
  opt.component = "CarbonDioxide";
  opt.basis = isofit::PressureBasis::Fugacity;
  const isofit::FitResult f = isofit::Fit(IsothermType::SINGLE_SITE_LANGMUIR_P, pts, specs, t_ref, opt);
  ASSERT_TRUE(f.ok) << f.error;
  auto value = [&](const isofit::FitResult& r, const std::string& name) {
    for (const auto& p : r.params)
      if (p.name == name) return p.value;
    return std::nan("");
  };
  EXPECT_NEAR(value(f, "m1"), qs, 1e-4 * qs);
  EXPECT_NEAR(value(f, "q1"), Q, 1e-4 * Q);
  EXPECT_NEAR(value(f, "b1"), b0, 1e-3 * b0);
  EXPECT_LT(f.rmse, 1e-5);

  isofit::FitOptions pp = opt;
  pp.basis = isofit::PressureBasis::PartialPressure;
  const isofit::FitResult g = isofit::Fit(IsothermType::SINGLE_SITE_LANGMUIR_P, pts, specs, t_ref, pp);
  ASSERT_TRUE(g.ok) << g.error;
  EXPECT_GT(g.rmse, 100.0 * f.rmse) << "the partial-pressure fit should not reproduce fugacity data";

  // An unknown component: the fugacity basis has no critical constants.
  isofit::FitOptions bad = opt;
  bad.component = "NotAFluid";
  const isofit::FitResult h = isofit::Fit(IsothermType::SINGLE_SITE_LANGMUIR_P, pts, specs, t_ref, bad);
  EXPECT_FALSE(h.ok);
  EXPECT_NE(h.error.find("critical constants"), std::string::npos) << h.error;
}

// IAST at phi_i y_i with phi = 1 is IAST at y_i (the multiplication by 1.0 is
// exact), and with phi != 1 the solve is exact in the fugacity: each
// component's loading satisfies phi_i y_i P = x_i P_i°.
TEST(FugacityBasis, IastInTheFugacityReducesToIastInThePartialPressure) {
  auto a = std::make_unique<LangmuirIsotherm>("A");
  a->params_["A"].m1 = 4.0;
  a->params_["A"].b1 = 3e-10;
  a->params_["A"].q1 = 24000.0;
  auto b = std::make_unique<SipsIsotherm>("B");
  b->params_["B"].q_sat = 3.0;
  b->params_["B"].b = 2e-6;
  b->params_["B"].v = 0.8;
  const std::vector<IIsotherm*> isos{a.get(), b.get()};
  const std::vector<std::string> names{"A", "B"};
  const double T = 300.0, P = 15e5;
  const std::vector<double> y{0.3, 0.7};

  std::vector<double> q_p, q_f;
  ASSERT_TRUE(EvalIastMixture(isos, names, T, P, y, q_p).converged);
  const std::vector<double> phi_one{1.0, 1.0};
  std::vector<double> y_f{phi_one[0] * y[0], phi_one[1] * y[1]};
  ASSERT_TRUE(EvalIastMixture(isos, names, T, P, y_f, q_f).converged);
  ASSERT_EQ(q_p.size(), q_f.size());
  for (size_t i = 0; i < q_p.size(); ++i) EXPECT_EQ(q_p[i], q_f[i]) << "component " << i;

  // phi != 1: the solve at phi y is the IAST of the fugacities.
  const std::vector<double> phi{0.92, 0.97};
  y_f = {phi[0] * y[0], phi[1] * y[1]};
  ASSERT_TRUE(EvalIastMixture(isos, names, T, P, y_f, q_f).converged);
  const PureIsotherm pa = PreparePureIsotherm(a.get(), "A", T);
  const PureIsotherm pb = PreparePureIsotherm(b.get(), "B", T);
  const double qT = q_f[0] + q_f[1];
  const double x0 = q_f[0] / qT, x1 = q_f[1] / qT;
  const double f0 = phi[0] * y[0] * P / x0, f1 = phi[1] * y[1] * P / x1;  // the pure fugacities f_i°
  EXPECT_NEAR(ReducedSpreadingPressure(pa, f0), ReducedSpreadingPressure(pb, f1), 1e-8);
}

// The isosteric heat of an isotherm evaluated at phi y P is the heat on the
// fugacity basis: a Langmuir in f with b = b0 exp(Q / (R T)) gives Q exactly,
// whatever phi.
TEST(FugacityBasis, IsostericHeatAtPhiYIsTheFugacityBasisHeat) {
  auto iso = std::make_unique<LangmuirIsotherm>("CarbonDioxide");
  auto& p = iso->params_["CarbonDioxide"];
  p.m1 = 5.0;
  p.b1 = 2.0e-10;
  p.q1 = 25000.0;
  const double T = 303.15, P = 2.5e5;
  const double phi = isofit::PureFugacityCoefficient("CarbonDioxide", CubicModel::PengRobinson, T, P);
  const double q_st_f = IsostericHeatAtState(iso.get(), "CarbonDioxide", T, P, phi * 1.0, 0.0, 0.0);
  EXPECT_NEAR(q_st_f, 25000.0, 0.05);
}

// A deck on the partial-pressure basis saves no basis block; a fugacity entry
// is saved, read back and listed in the registry.
TEST(FugacityBasis, BasisIsSavedOnlyWhenNotTheDefault) {
  Simulation sim;
  sim.Data().fluid.AddComponent("CarbonDioxide");
  sim.Data().fluid.AddComponent("Nitrogen");
  const AdsorbentID id = sim.Data().adsorbent_directory.Add("Sorbent");
  sim.Data().adsorbent_directory.Get(id).adsorption_source_.Initialise(sim.Data().fluid);
  sim.RefreshParameters();
  const std::string path = "adsorbent[" + std::to_string(id) + "].isotherm_pressure_basis[CarbonDioxide]";
  EXPECT_EQ(sim.GetParameter(path), 0.0);  // partial_pressure
  EXPECT_EQ(adsim::test::V1DeckText(sim.Data(), "simulation").find("Isotherm_Pressure_Basis"), std::string::npos);

  sim.SetParameterText(path, "fugacity");
  const std::string json = adsim::test::V1DeckText(sim.Data(), "simulation");
  EXPECT_NE(json.find("Isotherm_Pressure_Basis"), std::string::npos);

  Simulation copy = Simulation::FromJson(json);
  const auto& src = copy.Data().adsorbent_directory.Get(id).adsorption_source_;
  EXPECT_EQ(src.IsothermPressureBasisOf("CarbonDioxide"), IsothermPressureBasis::Fugacity);
  EXPECT_EQ(src.IsothermPressureBasisOf("Nitrogen"), IsothermPressureBasis::PartialPressure);
  EXPECT_EQ(copy.GetParameter(path), 1.0);  // fugacity
  // A second save and load keeps it.
  Simulation again = Simulation::FromJson(adsim::test::V1DeckText(copy.Data(), "simulation"));
  EXPECT_EQ(again.Data().adsorbent_directory.Get(id).adsorption_source_.IsothermPressureBasisOf("CarbonDioxide"),
            IsothermPressureBasis::Fugacity);

  copy.SetParameterText(path, "partial_pressure");
  EXPECT_EQ(adsim::test::V1DeckText(copy.Data(), "simulation").find("Isotherm_Pressure_Basis"), std::string::npos);
}

}  // namespace
}  // namespace adsim
