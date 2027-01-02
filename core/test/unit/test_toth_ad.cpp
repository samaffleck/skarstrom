/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The Toth-Aranovich-Donohue kind toth_ad: water on activated alumina as
// Santos, Sousa, Relvas and Mendes, Ind. Eng. Chem. Res. (2026),
// doi:10.1021/acs.iecr.6c00750, Eqs. 2-4 and Table 6 (the kind's defaults).

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/isotherm_fit.h"

namespace adsim {
namespace {

const std::string kH2O = "Water";
const std::string kH2 = "Hydrogen";

double Loading(const TothAdIsothermParameters& p, double T, double P, double y = 1.0) {
  double q = 0.0;
  IsothermFunction::TothAd(q, T, P, y, p);
  return q;
}

}  // namespace

// An independent evaluation of the printed parameters, to 4 decimals. It used
// R = 8.314 J/(mol K); the engine's R is 8.314462618, so the first check takes
// the heats at the same Q / R and the second the heats as printed.
TEST(TothAd, CheckValues) {
  TothAdIsothermParameters exact, scaled;
  scaled.Q2 = 46170.0 * constants::kIdealGasConstant / 8.314;
  scaled.Q3 = 41370.0 * constants::kIdealGasConstant / 8.314;
  struct Row { double P, q20, q28, q40; };
  for (const Row& r : {Row{4, 0.1451, 0.0977, 0.0579}, Row{100, 1.1364, 0.8404, 0.5626},
                       Row{1000, 4.7851, 3.2598, 2.1530}, Row{2000, 9.9184, 5.7042, 3.3804}})
    for (const auto& [t, q] : {std::pair<double, double>{20.0, r.q20}, {28.5, r.q28}, {40.0, r.q40}}) {
      EXPECT_NEAR(Loading(scaled, t + 273.15, r.P), q, 5.1e-5) << t << " C " << r.P << " Pa";
      EXPECT_NEAR(Loading(exact, t + 273.15, r.P), q, 5.1e-5 + 1e-4 * q) << t << " C " << r.P << " Pa";
    }
}

// The exact branch covers the real states; above it the loading stays finite,
// increasing and C1 through the pole, and any input gives a finite result.
TEST(TothAd, PoleGuard) {
  const TothAdIsothermParameters p;
  for (double T : {273.15, 300.0, 350.0, 393.15}) {
    const TothAdConstants k = TothAdConstantsAt(T, p);
    EXPECT_GT(TothAdLimit(p.n) / k.b3, 4.0 * SaturationPressure(kH2O, T)) << T;
    const double P = SaturationPressure(kH2O, T);
    EXPECT_NEAR(TothAdFactor(k.b3 * P, p.n).g, std::pow(1.0 - k.b3 * P, -23.6), 1e-12 * std::pow(1.0 - k.b3 * P, -23.6));
  }
  for (double n : {0.0, 0.5, 1.0, 5.0, 23.6, 100.0}) {
    const double u_c = TothAdLimit(n), h = 1e-7;
    EXPECT_LE(u_c, kTothAdMaxU);
    const auto lo = TothAdFactor(u_c * (1 - h), n), hi = TothAdFactor(u_c * (1 + h), n);
    EXPECT_NEAR(hi.g / lo.g, 1.0, 1e-4) << n;
    EXPECT_NEAR(hi.dg, lo.dg, 1e-3 * lo.dg) << n;
  }
  double last = -std::numeric_limits<double>::infinity();
  for (double P : {-1e9, -1e5, -1.0, 0.0, 1e-3, 1e3, 1e4, 3e4, 4.5e4, 1e5, 1e6, 1e9}) {
    const double q = Loading(p, 300.0, P < 0.0 ? 1e5 : P, P < 0.0 ? P / 1e5 : 1.0);
    EXPECT_TRUE(std::isfinite(q)) << P;
    EXPECT_GT(q, last) << P;
    last = q;
  }
  EXPECT_TRUE(std::isnan(Loading(p, 300.0, std::numeric_limits<double>::quiet_NaN())));
}

// Trace rule of the Toth kinds: y itself in the linear factor, the smoothed
// value only inside the power.
TEST(TothAd, TraceMoleFractions) {
  const TothAdIsothermParameters p;
  const double T = 301.65, P = 7.8e5;
  EXPECT_EQ(Loading(p, T, P, 0.0), 0.0);
  EXPECT_LT(Loading(p, T, P, -1e-7), 0.0);
  const double pure = Loading(p, T, P * 5e-5);
  EXPECT_NEAR(Loading(p, T, P, 5e-5), pure, 1e-12 * pure);
  // Without the second factor it is toth_2 with the same constants.
  TothAdIsothermParameters toth = p;
  toth.n = 0.0;
  Toth2IsothermParameters ref;
  ref.q_sat = 13.5; ref.x = 0.0; ref.T_0 = 273.15; ref.b0 = 3.262e-2; ref.dH0 = 46170.0; ref.w0 = 0.286; ref.alpha = 0.0073;
  for (double y : {-1e-5, -1e-7, 0.0, 1e-9, 5e-6, 1e-3}) {
    double q = 0.0;
    IsothermFunction::Toth2(q, T, P, y, ref);
    EXPECT_NEAR(Loading(toth, T, P, y), q, 1e-12 * std::fabs(q)) << y;
  }
}

TEST(TothAd, DerivativesMatchFiniteDifferences) {
  TothAdIsothermParameters steep;  // a strong temperature dependence of f
  steep.alpha = 0.8;
  for (const TothAdIsothermParameters& p : {TothAdIsothermParameters{}, steep})
    for (double T : {293.15, 313.15, 393.15})
      for (double P : {1e5, 7.8e5})
        for (double y : {-1e-3, -1e-6, -1e-9, 0.0, 1e-12, 1e-9, 1e-6, 5e-6, 1e-4, 2e-3, 0.02, 0.5, 1.0}) {
          SCOPED_TRACE(testing::Message() << "T " << T << " P " << P << " y " << y << " alpha " << p.alpha.Get());
          const TothAdDerivatives d = EvalTothAd(p, T, P, y);
          EXPECT_NEAR(d.q, Loading(p, T, P, y), 1e-12 * std::fabs(d.q));
          const double hy = std::max(1e-9, 1e-5 * std::fabs(y)), hP = 1e-5 * P, hT = 1e-3;
          const double fy = (Loading(p, T, P, y + hy) - Loading(p, T, P, y - hy)) / (2 * hy);
          EXPECT_GT(d.dq_dy, 0.0);
          EXPECT_NEAR(d.dq_dy, fy, 1e-5 * d.dq_dy);
          const double fP = (Loading(p, T, P + hP, y) - Loading(p, T, P - hP, y)) / (2 * hP);
          EXPECT_NEAR(d.dq_dP, fP, 1e-6 * std::fabs(d.dq_dP));
          const double fT = (Loading(p, T + hT, P, y) - Loading(p, T - hT, P, y)) / (2 * hT);
          EXPECT_NEAR(d.dq_dT, fT, 1e-6 * std::fabs(d.dq_dT));
        }
}

TEST(TothAd, IsostericHeat) {
  TothAdIsotherm iso(kH2O);
  const auto& p = iso.params_[kH2O];
  const double T = 301.65, hT = 1e-2, h = 1e-4;
  for (double P : {1e-3, 4.0, 1e3, 3.5e3, 1e5}) {
    const double dT = (Loading(p, T + hT, P) - Loading(p, T - hT, P)) / (2 * hT);
    const double dl = (Loading(p, T, P * std::exp(h)) - Loading(p, T, P * std::exp(-h))) / (2 * h);
    const double fd = -constants::kIdealGasConstant * T * T * dT / dl;
    EXPECT_NEAR(IsostericHeat(&iso, kH2O, T, P, 1.0), fd, 1e-5 * fd) << P;
  }
  // About 46 kJ/mol at low loading and 42.7 kJ/mol at 7 mol/kg.
  EXPECT_NEAR(IsostericHeat(&iso, kH2O, T, 1.0, 1.0), 46000.0, 300.0);
  double P7 = 1e3;
  while (Loading(p, T, P7) < 7.0) P7 *= 1.001;
  EXPECT_NEAR(IsostericHeat(&iso, kH2O, T, P7, 1.0), 42700.0, 100.0);
}

// The spreading pressure against Simpson's rule in ln p over the exact branch,
// the kink and the linear branch; its inverse; and the pure loading.
TEST(TothAd, SpreadingPressure) {
  TothAdIsotherm iso(kH2O);
  for (const auto& [f, n] : {std::pair<double, double>{0.286, 23.6}, {1.0, 1.0}, {1.8, 5.0}, {0.286, 0.0}}) {
    iso.params_[kH2O].f0 = f;
    iso.params_[kH2O].n = n;
    const PureIsotherm pure = PreparePureIsotherm(&iso, kH2O, 301.65);
    const double p_c = TothAdLimit(n) / pure.c[3];
    for (double P : {1e-2, 4.0, 1e3, 3.7e3, 0.999 * p_c, 1.5 * p_c, 1e6}) {
      SCOPED_TRACE(testing::Message() << "f " << f << " n " << n << " P " << P);
      const double q = EvalIsotherm(&iso, kH2O, 301.65, P, 1.0);
      EXPECT_NEAR(PureLoading(pure, P), q, 1e-12 * q);
      auto simpson = [&](double u0, double u1, int m) {
        double s = 0.0;
        const double du = (u1 - u0) / m;
        for (int k = 0; k <= m; ++k) s += (k == 0 || k == m ? 1.0 : k % 2 ? 4.0 : 2.0) * PureLoading(pure, std::exp(u0 + k * du));
        return s * du / 3.0;
      };
      const double u_top = std::log(std::min(P, p_c));
      double ref = PureLoading(pure, std::exp(u_top - 60.0)) + simpson(u_top - 60.0, u_top - 2.0, 6000) + simpson(u_top - 2.0, u_top, 6000);
      if (P > p_c) ref += simpson(u_top, std::log(P), 4000);
      const double psi = ReducedSpreadingPressure(pure, P);
      EXPECT_NEAR(psi, ref, 1e-8 * ref);
      EXPECT_NEAR(InvertSpreadingPressure(pure, psi), P, 1e-8 * P);
    }
  }
}

// IAST of water with hydrogen (a Langmuir isotherm): converged and bounded from
// trace water to near saturation, and far above it (a solver iterate; the
// fictitious pressure of hydrogen overflows there). The little hydrogen that
// adsorbs barely moves the water loading near saturation.
TEST(TothAd, IastWithHydrogen) {
  TothAdIsotherm water(kH2O);
  LangmuirIsotherm h2(kH2);
  h2.params_[kH2].m1 = 0.057;
  h2.params_[kH2].q1 = 17260.0;
  h2.params_[kH2].b1 = 0.1178e-5 * std::exp(-17260.0 / (constants::kIdealGasConstant * 273.15));
  const double T = 301.65, P = 7.8e5;
  double last = -1.0;
  for (double y : {0.0, 1e-12, 1e-9, 5e-6, 1e-4, 1e-3, 4.7e-3, 1e-2, 0.03, 0.06, 0.1, 0.5}) {
    std::vector<double> q;
    const auto r = EvalIastMixture({&water, &h2}, {kH2O, kH2}, T, P, {y, 1.0 - y}, q);
    ASSERT_TRUE(r.converged) << y;
    const double pure = Loading(water.params_[kH2O], T, P * y);
    EXPECT_GT(q[0], last) << y;
    EXPECT_LE(q[0], pure * (1.0 + 1e-12)) << y;
    EXPECT_TRUE(q[1] >= 0.0 && q[1] < 0.03) << y;
    if (y >= 1e-3) EXPECT_GT(q[0], 0.95 * pure) << y;
    last = q[0];
  }
}

TEST(TothAd, FitterRecoversTheParameters) {
  const IsothermType type = IsothermType::TOTH_AD;
  isofit::Model truth(type);
  std::vector<isofit::Point> pts;
  for (double T : {293.15, 301.65, 313.15})
    for (double x : {0.001, 0.003, 0.01, 0.03, 0.06, 0.1, 0.2, 0.3, 0.45, 0.6, 0.7, 0.8, 0.9}) {
      const double p = x * SaturationPressure(kH2O, T);
      pts.push_back({p, truth.Eval(T, p, 1.0), T, 1.0, 0.0, 0.0});
    }
  std::vector<isofit::ParamSpec> specs;
  double t_ref = 0.0;
  std::string err;
  ASSERT_TRUE(isofit::DefaultSpecs(type, pts, specs, t_ref, err)) << err;
  const auto r = isofit::Fit(type, pts, specs, t_ref, {});
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_LT(r.rmse, 1e-4);
  // The fit refers b2, b3 and f to the mean data temperature.
  const TothAdConstants k = TothAdConstantsAt(t_ref, TothAdIsothermParameters{});
  for (const auto& p : r.params) {
    const double want = p.name == "q_m" ? 13.5 : p.name == "b2_0" ? k.b2 : p.name == "b3_0" ? k.b3 : p.name == "f0" ? k.f
                      : p.name == "Q2" ? 46170.0 : p.name == "Q3" ? 41370.0 : p.name == "n" ? 23.6
                      : p.name == "alpha" ? 0.0073 * 273.15 / t_ref : t_ref;
    EXPECT_NEAR(p.value, want, p.name == "alpha" ? 1e-3 : 1e-2 * want) << p.name;
  }
}

// Plumbing, and a breakthrough of hydrogen with water at 95 % relative
// humidity through the alumina, then a dry purge, under both mixing rules.
TEST(TothAd, KindDeckAndBreakthroughNearSaturation) {
  IsothermType kind{}, paired{};
  ASSERT_TRUE(KindFromString("toth_ad", kind));
  EXPECT_EQ(static_cast<int>(kind), 30);
  EXPECT_FALSE(IsCompetitiveIsothermKind(kind));
  EXPECT_FALSE(PairedIsothermKind(kind, paired));
  EXPECT_FALSE(IsothermKindAllowedForLiquid(kind));

  for (const char* rule : {"none", "iast"}) {
    SCOPED_TRACE(rule);
    Simulation sim;
    UserData& d = sim.Data();
    build::AddComponent(d, kH2O);
    build::AddComponent(d, kH2);
    const AdsorbentID ads = build::AddAdsorbent(d, "AA");
    build::SetIsotherm(d, ads, "toth_ad", {kH2O});
    build::SetIsotherm(d, ads, "single_site_langmuir_p", {kH2});
    d.adsorbent_directory.Get(ads).adsorption_source_.mixing_rule_ =
        std::string(rule) == "iast" ? MixingRule::IAST : MixingRule::None;
    for (const auto& c : {kH2O, kH2}) build::SetRateModel(d, ads, c, "ldf", "constant");
    build::SetBedShape(d, "cylinder");
    build::SetWallMaterial(d, "ss316l");
    build::SetWallBoundary(d, "zero_flux");
    build::SetThermalEquilibrium(d, "lte");
    const size_t layer = build::AddLayer(d, "AA");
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
    const double T = 301.65, P = 7.8e5, y_sat = SaturationPressure(kH2O, T) / P, y_feed = 0.95 * y_sat;
    std::vector<std::pair<std::string, std::string>> values = {
        {"bed.diameter", "0.032"}, {"wall.thickness", "0.0031"},
        {"adsorbent[AA].solid_density", "1300"}, {"adsorbent[AA].heat_capacity", "900"},
        {"adsorbent[AA].thermal_conductivity", "0.5"}, {"adsorbent[AA].particle_void_fraction", "0.4"},
        {"adsorbent[AA].isotherm[Hydrogen].m1", "0.057"}, {"adsorbent[AA].isotherm[Hydrogen].b1", "5.9e-10"},
        {"adsorbent[AA].isotherm[Hydrogen].q1", "17260"},
        {"adsorbent[AA].heat_of_adsorption[Water]", "46170"}, {"adsorbent[AA].heat_of_adsorption[Hydrogen]", "17260"},
        {"adsorbent[AA].kinetics[Water].k", "0.01"}, {"adsorbent[AA].kinetics[Hydrogen].k", "0.5"},
        {"layer[AA].length", "0.005"}, {"layer[AA].cells", "12"}, {"layer[AA].bed_void_fraction", "0.4"},
        {"layer[AA].particle_diameter", "0.00084"}, {"layer[AA].dispersion_coefficient", "1e-5"},
        {"initial.pressure", std::to_string(P)}, {"initial.temperature", std::to_string(T)},
        {"initial.y[Water]", "0"}, {"initial.y[Hydrogen]", "1"}};
    for (const auto& [step, y] : {std::pair<std::string, double>{"Feed", y_feed}, {"Purge", 0.0}}) {
      const std::string in = "step[" + step + "].bottom[in].";
      values.insert(values.end(), {{"step[" + step + "].time", step == "Feed" ? "1800" : "300"}, {in + "velocity", "0.1"},
                                   {in + "temperature", std::to_string(T)},
                                   {in + "y[Water]", std::to_string(y)}, {in + "y[Hydrogen]", std::to_string(1.0 - y)},
                                   {"step[" + step + "].top.pressure", std::to_string(P)}});
    }
    for (const auto& [path, v] : values) sim.SetParameterText(path, v);
    std::string error;
    ASSERT_TRUE(sim.Check(error)) << error;
    EXPECT_EQ(sim.Parameters().Find("adsorbent[AA].isotherm[Water].b3_0")->Info().unit, "1/Pa");

    sim.SetParameter("adsorbent[AA].isotherm[Water].n", 23.5);
    std::string text;
    SaveToString(d, text);
    UserData back;
    LoadDeckFlexible(back, text);
    IIsotherm* iso = back.adsorbent_directory.Get(ads).adsorption_source_.GetIsotherm(kH2O).get();
    ASSERT_EQ(iso->GetIsothermType(), kind);
    EXPECT_DOUBLE_EQ(IsothermFields(iso, kH2O)[8].second->Get(), 23.5);
    sim.SetParameter("adsorbent[AA].isotherm[Water].n", 23.6);

    RunOptions options;
    options.cycles = 1;
    const RunResult r = sim.Run(options);
    ASSERT_TRUE(r.Ok()) << r.message;
    double y_out = 0.0, q_hi = 0.0;
    for (double v : sim.Series("mole_fraction", kH2O, SeriesLocation::Top).values) {
      ASSERT_TRUE(std::isfinite(v));
      y_out = std::max(y_out, v);
    }
    for (double v : sim.Series("adsorbed_concentration", kH2O, SeriesLocation::Bottom).values) q_hi = std::max(q_hi, v);
    const double q_feed = Loading(TothAdIsothermParameters{}, T, y_feed * P);
    EXPECT_NEAR(y_out, y_feed, 0.02 * y_feed);  // broke through
    EXPECT_GT(q_hi, 0.9 * q_feed);
    EXPECT_LT(q_hi, 1.05 * q_feed);
  }
}

}  // namespace adsim
