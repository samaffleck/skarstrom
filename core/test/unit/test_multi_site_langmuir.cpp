/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The multi-site Langmuir kinds of Nitta, Shigetomi, Kuro-oka and Katayama,
// J. Chem. Eng. Japan 17 (1984) 45, doi:10.1252/jcej.17.45:
// multi_site_langmuir_p and the competitive extended_multi_site_langmuir_p.
// The CO2 / CH4 parameters are those of a carbon molecular sieve from the
// supporting information of doi:10.1007/s10450-026-00702-2.

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/equation.h"
#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/deck_warnings.h"
#include "adsim/solver/isotherm_fit.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kCH4 = "Methane";

using Params = MultiSiteLangmuirIsothermParameters;

Params Make(double q_max, double K0, double dH, double a) {
  Params p;
  p.q_max = q_max; p.K0 = K0; p.dH = dH; p.a = a;
  return p;
}
Params Ch4() { return Make(4.03, 1.31e-9, 20065.0, 2.77); }
Params Co2() { return Make(4.71, 5.15e-9, 23387.0, 1.84); }

// The loadings of `iso` through UpdateAll (and, per component, Update) in one cell.
std::vector<double> Loadings(IIsotherm& iso, const std::vector<std::string>& comps, double T, double P,
                             const std::vector<double>& y) {
  ComponentEquation yi;
  ComponentIndependentEquation q;
  std::vector<double> Tv{T}, Pv{P};
  for (size_t i = 0; i < comps.size(); ++i) {
    auto a = yi.emplace(std::piecewise_construct, std::forward_as_tuple(comps[i]),
                        std::forward_as_tuple(comps[i], CellType::CellCentre, EquationType::Differential, NoUpdate(), 1e-8));
    a.first->second.var.assign(1, y[i]);
    auto b = q.emplace(std::piecewise_construct, std::forward_as_tuple(comps[i]),
                       std::forward_as_tuple(comps[i], CellType::CellCentre, NoUpdate()));
    b.first->second.var.assign(1, 0.0);
  }
  IsothermUpdateParams state(yi, q, Tv, Pv, comps[0], 0, 0);
  iso.UpdateAll(state, comps);
  std::vector<double> out;
  for (const auto& c : comps) out.push_back(q.at(c).var[0]);
  for (size_t i = 0; i < comps.size(); ++i) {
    IsothermUpdateParams one(yi, q, Tv, Pv, comps[i], 0, 0);
    iso.Update(one);
    EXPECT_EQ(q.at(comps[i]).var[0], out[i]) << comps[i];
  }
  return out;
}

}  // namespace

// Independent solutions of the equation (Python), printed to 4 decimals.
TEST(MultiSiteLangmuir, CheckValues) {
  ExtendedMultiSiteLangmuirIsotherm iso;
  iso.params_[kCH4] = Ch4();
  iso.params_[kCO2] = Co2();
  struct Row { double T, p_ch4, p_co2, q_ch4, q_co2; };
  for (const Row& r : {Row{298, 0.0, 0.15, 0.0, 1.8391}, Row{298, 0.0, 1.0, 0.0, 3.3026},
                       Row{298, 3.0, 0.0, 1.4746, 0.0}, Row{298, 1.8, 1.2, 0.0847, 3.3305},
                       Row{303, 1.8, 1.2, 0.0896, 3.2338}, Row{298, 2.85, 0.15, 0.7918, 1.3539}}) {
    const double P = (r.p_ch4 + r.p_co2) * 1e5;
    const auto q = Loadings(iso, {kCH4, kCO2}, r.T, P, {r.p_ch4 * 1e5 / P, r.p_co2 * 1e5 / P});
    EXPECT_NEAR(q[0], r.q_ch4, 5.1e-5) << r.T << " " << r.p_ch4 << " " << r.p_co2;
    EXPECT_NEAR(q[1], r.q_co2, 5.1e-5) << r.T << " " << r.p_ch4 << " " << r.p_co2;
  }
}

TEST(MultiSiteLangmuir, OneSiteIsTheExtendedSingleSiteLangmuir) {
  ExtendedMultiSiteLangmuirIsotherm iso;
  ExtendedLangmuirIsotherm ref;
  for (const auto& [c, p] : {std::pair<std::string, Params>{kCH4, Ch4()}, {kCO2, Co2()}}) {
    iso.params_[c] = p;
    iso.params_[c].a = 1.0;
    ref.params_[c].m1 = p.q_max.Get();
    ref.params_[c].b1 = p.K0.Get();
    ref.params_[c].q1 = p.dH.Get();
  }
  for (double T : {250.0, 298.0, 400.0})
    for (double P : {1.0, 1e4, 1e5, 1e8})
      for (double y : {-1e-6, 0.0, 1e-9, 0.3, 1.0}) {
        const auto a = Loadings(iso, {kCH4, kCO2}, T, P, {y, 1.0 - y});
        const auto b = Loadings(ref, {kCH4, kCO2}, T, P, {y, 1.0 - y});
        for (int i = 0; i < 2; ++i) EXPECT_NEAR(a[i], b[i], 1e-12 * std::fabs(b[i])) << T << " " << P << " " << y;
      }
}

// The root satisfies the equation over the whole range, and any input gives a
// finite result.
TEST(MultiSiteLangmuir, VacancyIsRobust) {
  for (double a1 : {1.0, 1.84, 6.0, 20.0})
    for (double c1 : {-1e6, -0.6, -1e-3, -1e-12, 0.0, 1e-12, 1e-3, 1.0, 1e3, 1e12})
      for (double c2 : {-1e6, -0.6, -1e-3, -1e-12, 0.0, 1e-12, 1e-3, 1.0, 1e3, 1e12}) {
        double c[] = {c1, c2};
        const double a[] = {a1, 2.77};
        double phi[2];
        const double v = MultiSiteLangmuirVacancy(2, c, a, phi);
        ASSERT_TRUE(std::isfinite(v) && v > 0.0) << a1 << " " << c1 << " " << c2;
        for (int j = 0; j < 2; ++j)
          EXPECT_NEAR(phi[j], MultiSiteLangmuirSiteFactor(v, a[j]), 1e-12 * std::fabs(phi[j])) << a1 << " " << c1 << " " << c2;
        const double t1 = c[0] * phi[0];
        const double t2 = c[1] * phi[1];
        EXPECT_NEAR(t1 + t2 + v, 1.0, 1e-12 * (1.0 + std::fabs(t1) + std::fabs(t2) + v)) << a1 << " " << c1 << " " << c2;
        if (c1 >= -1e-2 && c2 >= -1e-2) EXPECT_TRUE(c[0] == c1 && c[1] == c2);  // not limited
      }
  double c = std::numeric_limits<double>::quiet_NaN();
  const double a = 2.0;
  double phi = 0.0;
  EXPECT_TRUE(std::isnan(MultiSiteLangmuirVacancy(1, &c, &a, &phi)));
}

// dq/dp and dq/dT against central differences, with zero and negative partial
// pressures (small, and large enough to be limited).
TEST(MultiSiteLangmuir, DerivativesMatchFiniteDifferences) {
  const std::vector<Params> ips = {Ch4(), Co2(), Make(3.0, 2e-10, 12000.0, 1.0)};
  const double T = 298.0;
  for (const std::vector<double>& p : std::vector<std::vector<double>>{
           {1.8e5, 1.2e5, 1e5}, {0.0, 1e5, 0.0}, {3e5, 0.0, 1e5}, {0.0, 0.0, 0.0}, {-10.0, 1e5, 1e4},
           {-10.0, -20.0, 0.0}, {-3e5, 2e5, 1e5}}) {
    const auto d = EvalMultiSiteLangmuir(ips, T, p);
    for (size_t j = 0; j < 3; ++j) {
      const double h = 1.0;
      auto hi = p, lo = p;
      hi[j] += h; lo[j] -= h;
      const auto qh = EvalMultiSiteLangmuir(ips, T, hi).q, ql = EvalMultiSiteLangmuir(ips, T, lo).q;
      for (size_t i = 0; i < 3; ++i)
        EXPECT_NEAR(d.dq_dp[i * 3 + j], (qh[i] - ql[i]) / (2 * h), 2e-5 * std::fabs(d.dq_dp[j * 3 + j]))
            << p[0] << " " << p[1] << " i " << i << " j " << j;
    }
    const double hT = 1e-3;
    const auto qh = EvalMultiSiteLangmuir(ips, T + hT, p).q, ql = EvalMultiSiteLangmuir(ips, T - hT, p).q;
    for (size_t i = 0; i < 3; ++i)
      EXPECT_NEAR(d.dq_dT[i], (qh[i] - ql[i]) / (2 * hT), 1e-7 * (std::fabs(d.q[i]) + 1e-3)) << p[0] << " i " << i;
  }
}

// The isosteric heat is dH. The reference is R T^2 (d ln p / dT)_q from
// central differences of the loading.
TEST(MultiSiteLangmuir, IsostericHeat) {
  MultiSiteLangmuirIsotherm pure(kCO2);
  ExtendedMultiSiteLangmuirIsotherm ext(kCO2);
  pure.params_[kCO2] = ext.params_[kCO2] = Co2();
  const double T = 298.0, hT = 1e-2, h = 1e-4;
  for (double p : {10.0, 1e4, 1e6}) {
    for (IIsotherm* iso : {static_cast<IIsotherm*>(&pure), static_cast<IIsotherm*>(&ext)}) {
      auto q = [&](double t, double pp) { return EvalIsotherm(iso, kCO2, t, pp, 1.0); };
      const double dT = (q(T + hT, p) - q(T - hT, p)) / (2 * hT);
      const double dl = (q(T, p * std::exp(h)) - q(T, p * std::exp(-h))) / (2 * h);
      const double fd = -constants::kIdealGasConstant * T * T * dT / dl;
      EXPECT_DOUBLE_EQ(IsostericHeat(iso, kCO2, T, p, 1.0), 23387.0);
      EXPECT_NEAR(fd, 23387.0, 1.0) << p;
    }
  }
  EXPECT_DOUBLE_EQ(IsostericHeatAtState(&ext, kCO2, T, 1e5, -1e-9, 0.0, -1.0), 23387.0);

  // In a mixture, at constant loadings of both components.
  const std::vector<Params> ips = {Ch4(), Co2()};
  const auto d = EvalMultiSiteLangmuir(ips, T, {1.8e5, 1.2e5});
  const double det = d.dq_dp[0] * d.dq_dp[3] - d.dq_dp[1] * d.dq_dp[2];
  const double dp0 = -(d.dq_dT[0] * d.dq_dp[3] - d.dq_dT[1] * d.dq_dp[1]) / det;
  const double dp1 = -(d.dq_dT[1] * d.dq_dp[0] - d.dq_dT[0] * d.dq_dp[2]) / det;
  const double RT2 = constants::kIdealGasConstant * T * T;
  EXPECT_NEAR(RT2 * dp0 / 1.8e5, 20065.0, 1e-4);
  EXPECT_NEAR(RT2 * dp1 / 1.2e5, 23387.0, 1e-4);
}

// The closed spreading pressure against a quadrature of q / p, its inverse,
// and the Langmuir limit.
TEST(MultiSiteLangmuir, SpreadingPressureAndIast) {
  const double T = 298.0;
  MultiSiteLangmuirIsotherm iso(kCO2);
  for (double a : {1.0, 1.84, 5.0}) {
    iso.params_[kCO2] = Co2();
    iso.params_[kCO2].a = a;
    const PureIsotherm pure = PreparePureIsotherm(&iso, kCO2, T);
    const double K = 5.15e-9 * std::exp(23387.0 / (constants::kIdealGasConstant * T));
    for (double P : {10.0, 1e4, 1e5, 2e6}) {
      EXPECT_NEAR(PureLoading(pure, P), EvalIsotherm(&iso, kCO2, T, P, 1.0), 1e-12);
      // Simpson's rule in u = ln p over 30 e-folds; the Henry tail below.
      const int n = 6000;
      const double u1 = std::log(P), h = 30.0 / n;
      double s = 0.0;
      for (int k = 0; k <= n; ++k)
        s += (k == 0 || k == n ? 1.0 : k % 2 ? 4.0 : 2.0) * EvalIsotherm(&iso, kCO2, T, std::exp(u1 - 30.0 + k * h), 1.0);
      const double quad = s * h / 3.0 + EvalIsotherm(&iso, kCO2, T, std::exp(u1 - 30.0), 1.0);
      const double psi = ReducedSpreadingPressure(pure, P);
      EXPECT_NEAR(psi, quad, 1e-9 * quad) << a << " " << P;
      EXPECT_NEAR(InvertSpreadingPressure(pure, psi), P, 1e-9 * P);
      if (a == 1.0) EXPECT_NEAR(psi, 4.71 * std::log1p(K * P), 1e-12 * psi);
    }
    EXPECT_DOUBLE_EQ(DiluteSlope(pure), 4.71 * K);
  }
}

// Plumbing: tags, appended enum values, flags, units, deck round trip, the
// site-density warning, and a cyclic run.
TEST(MultiSiteLangmuir, KindsDeckAndRun) {
  IsothermType pure{}, ext{}, paired{};
  ASSERT_TRUE(KindFromString("multi_site_langmuir_p", pure));
  ASSERT_TRUE(KindFromString("extended_multi_site_langmuir_p", ext));
  EXPECT_EQ(static_cast<int>(pure), 28);
  EXPECT_EQ(static_cast<int>(ext), 29);
  EXPECT_FALSE(IsCompetitiveIsothermKind(pure));
  EXPECT_TRUE(IsCompetitiveIsothermKind(ext));
  ASSERT_TRUE(PairedIsothermKind(ext, paired));
  EXPECT_EQ(paired, pure);
  EXPECT_FALSE(IsothermKindAllowedForLiquid(pure));
  EXPECT_FALSE(IsothermKindAllowedForLiquid(ext));

  Simulation sim;
  UserData& d = sim.Data();
  build::AddComponent(d, kCO2);
  build::AddComponent(d, kCH4);
  const AdsorbentID ads = build::AddAdsorbent(d, "CMS");
  build::SetIsotherm(d, ads, "extended_multi_site_langmuir_p", {kCO2, kCH4});
  for (const auto& c : {kCO2, kCH4}) build::SetRateModel(d, ads, c, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "CMS");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  for (const char* name : {"Feed", "Purge"}) {
    const size_t s = build::AddStep(d, name);
    build::SetFlowBoundary(d, s, "bottom", "inlet");
    build::AddStream(d, s, "bottom", "in", "velocity", "constant");
    build::SetPressureBoundary(d, s, "top", "outlet", "constant");
  }
  sim.RefreshParameters();
  std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.032"}, {"wall.thickness", "0.0031"},
      {"adsorbent[CMS].solid_density", "1100"}, {"adsorbent[CMS].heat_capacity", "900"},
      {"adsorbent[CMS].thermal_conductivity", "0.5"}, {"adsorbent[CMS].particle_void_fraction", "0.3"},
      {"adsorbent[CMS].isotherm[CarbonDioxide].q_max", "4.71"}, {"adsorbent[CMS].isotherm[CarbonDioxide].K0", "5.15e-9"},
      {"adsorbent[CMS].isotherm[CarbonDioxide].dH", "23387"}, {"adsorbent[CMS].isotherm[CarbonDioxide].a", "1.84"},
      {"adsorbent[CMS].isotherm[Methane].q_max", "4.03"}, {"adsorbent[CMS].isotherm[Methane].K0", "1.31e-9"},
      {"adsorbent[CMS].isotherm[Methane].dH", "20065"}, {"adsorbent[CMS].isotherm[Methane].a", "2.77"},
      {"adsorbent[CMS].heat_of_adsorption[CarbonDioxide]", "23387"}, {"adsorbent[CMS].heat_of_adsorption[Methane]", "20065"},
      {"adsorbent[CMS].kinetics[CarbonDioxide].k", "0.1"}, {"adsorbent[CMS].kinetics[Methane].k", "0.05"},
      {"layer[CMS].length", "0.1"}, {"layer[CMS].cells", "15"}, {"layer[CMS].bed_void_fraction", "0.4"},
      {"layer[CMS].particle_diameter", "0.0015"}, {"layer[CMS].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "1e5"}, {"initial.temperature", "298"},
      {"initial.y[CarbonDioxide]", "0"}, {"initial.y[Methane]", "1"}};
  for (const auto& [step, y] : {std::pair<std::string, std::string>{"Feed", "0.4"}, {"Purge", "0"}}) {
    const std::string in = "step[" + step + "].bottom[in].";
    values.insert(values.end(), {{"step[" + step + "].time", "60"}, {in + "velocity", "0.1"}, {in + "temperature", "298"},
                                 {in + "y[CarbonDioxide]", y}, {in + "y[Methane]", y == "0" ? "1" : "0.6"},
                                 {"step[" + step + "].top.pressure", "1e5"}});
  }
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);
  std::string error;
  ASSERT_TRUE(sim.Check(error)) << error;
  const Parameter* K0 = sim.Parameters().Find("adsorbent[CMS].isotherm[Methane].K0");
  ASSERT_NE(K0, nullptr);
  EXPECT_EQ(K0->Info().unit, "1/Pa");

  std::string text;
  SaveToString(d, text);
  UserData back;
  LoadDeckFlexible(back, text);
  IIsotherm* iso = back.adsorbent_directory.Get(ads).adsorption_source_.GetIsotherm(kCH4).get();
  ASSERT_EQ(iso->GetIsothermType(), ext);
  EXPECT_DOUBLE_EQ(IsothermFields(iso, kCH4)[3].second->Get(), 2.77);

  // a q_max is 11.2 (CH4) and 8.7 mol/kg (CO2): a warning, not an error.
  auto warnings = MixingRuleWarnings(d.adsorbent_directory, d.fluid);
  ASSERT_EQ(warnings.size(), 1u);
  EXPECT_NE(warnings[0].find("thermodynamically consistent"), std::string::npos);
  EXPECT_NE(warnings[0].find("CarbonDioxide 8.67 mol/kg, Methane 11.2 mol/kg"), std::string::npos) << warnings[0];

  RunOptions options;
  options.cycles = 2;
  const RunResult r = sim.Run(options);
  ASSERT_TRUE(r.Ok()) << r.message;
  double q_hi = 0.0;
  for (double v : sim.Series("adsorbed_concentration", kCO2, SeriesLocation::Bottom).values) {
    ASSERT_TRUE(std::isfinite(v));
    q_hi = std::max(q_hi, v);
  }
  EXPECT_GT(q_hi, 1.0);

  // Equal site densities: no warning.
  sim.SetParameter("adsorbent[CMS].isotherm[Methane].q_max", 4.71 * 1.84 / 2.77);
  EXPECT_TRUE(MixingRuleWarnings(d.adsorbent_directory, d.fluid).empty());
}

TEST(MultiSiteLangmuir, FitterRecoversTheParameters) {
  const IsothermType type = IsothermType::MULTI_SITE_LANGMUIR_P;
  isofit::Model truth(type);
  for (const auto& [n, v] : {std::pair<const char*, double>{"q_max", 4.71}, {"K0", 5.15e-9}, {"dH", 23387.0}, {"a", 1.84}})
    ASSERT_TRUE(truth.Set(n, v));
  std::vector<isofit::Point> pts;
  for (double T : {283.0, 298.0, 323.0})
    for (double p : {1e3, 5e3, 2e4, 5e4, 1e5, 3e5, 1e6}) pts.push_back({p, truth.Eval(T, p, 1.0), T, 1.0, 0.0, 0.0});
  std::vector<isofit::ParamSpec> specs;
  double t_ref = 0.0;
  std::string err;
  ASSERT_TRUE(isofit::DefaultSpecs(type, pts, specs, t_ref, err)) << err;
  const auto r = isofit::Fit(type, pts, specs, t_ref, {});
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_LT(r.rmse, 1e-5);
  for (const auto& p : r.params) EXPECT_NEAR(p.value / truth.Get(p.name), 1.0, 1e-3) << p.name;

  // The competitive kind has no default set-up.
  EXPECT_FALSE(isofit::DefaultSpecs(IsothermType::EXTENDED_MULTI_SITE_LANGMUIR_P, pts, specs, t_ref, err));
}

}  // namespace adsim
