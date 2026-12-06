/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Fitting a degradation mechanism to ageing data (solver/degradation_fit.h).
// Synthetic data only: a(t) generated from known parameters with the engine's
// ActivityAtConstantState, with and without noise.

#include <algorithm>
#include <cmath>
#include <map>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/math/constants.h"
#include "adsim/objects/degradation.h"
#include "adsim/solver/degradation_fit.h"

using namespace adsim;
using namespace adsim::degfit;

namespace {

constexpr double kE = 61500.0;        // J/mol
constexpr double kA = 6414.86;        // 1/(s bar)

MechanismSpec OxygenPowerLaw(double A, double E, double order, double n_a) {
  MechanismSpec spec;
  spec.kind = "power_law";
  spec.values = {{"pre_exp_factor", A}, {"activation_energy", E}, {"order[Oxygen]", order}, {"activity_order", n_a}};
  return spec;
}

// 50, 70, 90, 110 degC at 12 % and 21 % O2 (1 bar), every 6 h over 72 h.
std::vector<Series> AgeingData(const MechanismSpec& truth, double noise_sd = 0.0, unsigned seed = 7) {
  std::vector<Series> data;
  for (double tc : {50.0, 70.0, 90.0, 110.0})
    for (double y : {0.12, 0.21}) {
      Series s;
      s.name = std::to_string(static_cast<int>(tc)) + "C_" + std::to_string(static_cast<int>(100 * y)) + "%O2";
      s.temperature = tc + 273.15;
      s.pressure = 1e5;
      s.partial_pressure["Oxygen"] = y * 1e5;
      s.partial_pressure["Nitrogen"] = (1.0 - y) * 1e5;
      for (int h = 0; h <= 72; h += 6) s.time.push_back(h * 3600.0);
      data.push_back(s);
    }
  std::vector<std::vector<double>> a;
  std::string err;
  EXPECT_TRUE(Evaluate(truth, data, a, err)) << err;
  std::mt19937 rng(seed);
  std::normal_distribution<double> noise(0.0, noise_sd);
  for (size_t i = 0; i < data.size(); ++i)
    for (double v : a[i]) data[i].activity.push_back(noise_sd > 0.0 ? std::clamp(v + noise(rng), 0.0, 1.0) : v);
  return data;
}

double Value(const FitResult& r, const std::string& name) {
  for (const auto& p : r.params)
    if (p.name == name) return p.value;
  ADD_FAILURE() << "no parameter " << name;
  return NAN;
}

double StdError(const FitResult& r, const std::string& name) {
  for (const auto& p : r.params)
    if (p.name == name) return p.std_error;
  return NAN;
}

}  // namespace

TEST(DegradationFit, EvaluateMatchesActivityAtConstantState) {
  const auto truth = OxygenPowerLaw(kA, kE, 1.0, 1.0);
  const auto data = AgeingData(truth);
  const Degradation deg = BuildDegradation(truth);
  std::map<std::string, double> y{{"Oxygen", 0.21}, {"Nitrogen", 0.79}};
  ReactionState s;
  s.T = 383.15;
  s.P = 1e5;
  s.y = &y;
  // Closed form: a = exp(-A exp(-E/RT) p_O2[bar] t).
  const double k = kA * std::exp(-kE / (constants::kIdealGasConstant * 383.15)) * 0.21;
  const double t = 72 * 3600.0;
  EXPECT_NEAR(ActivityAtConstantState(deg, kDegradationAllComponents, s, 1.0, t), std::exp(-k * t), 1e-12);
  EXPECT_NEAR(data.back().activity.back(), std::exp(-k * t), 1e-12);
  // The hottest series loses a substantial fraction, the coldest little.
  EXPECT_LT(data.back().activity.back(), 0.4);
  EXPECT_GT(data.front().activity.back(), 0.9);
}

TEST(DegradationFit, RecoversArrheniusParametersWithoutNoise) {
  const auto data = AgeingData(OxygenPowerLaw(kA, kE, 1.0, 1.0));
  // Start from a wrong guess; the order and activity order are held.
  const auto start = OxygenPowerLaw(1.0, 40000.0, 1.0, 1.0);
  const auto r = Fit(start, data, {{"pre_exp_factor"}, {"activation_energy"}});
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_TRUE(r.converged) << r.stop_reason;
  EXPECT_NEAR(Value(r, "rate.pre_exp_factor") / kA, 1.0, 1e-6);
  EXPECT_NEAR(Value(r, "rate.activation_energy") / kE, 1.0, 1e-6);
  EXPECT_LT(r.rmse, 1e-8);
  EXPECT_GT(r.r2, 0.999999);
  EXPECT_EQ(r.n, 8 * 13);
  EXPECT_EQ(r.dof, 8 * 13 - 2);
  ASSERT_EQ(r.series.size(), 8u);
  EXPECT_EQ(r.series[0].name, "50C_12%O2");
  // ln k_ref is the well-conditioned form: k_ref = A exp(-E/(R T_ref)).
  EXPECT_NEAR(r.t_ref, 353.15, 1e-9);
  ASSERT_TRUE(r.ln_k_ref.count("rate.pre_exp_factor"));
  EXPECT_NEAR(r.ln_k_ref.at("rate.pre_exp_factor"),
              std::log(kA) - kE / (constants::kIdealGasConstant * 353.15), 1e-6);
}

TEST(DegradationFit, RecoversParametersFromNoisyData) {
  const double sd = 0.005;
  const auto data = AgeingData(OxygenPowerLaw(kA, kE, 1.0, 1.0), sd);
  const auto start = OxygenPowerLaw(1.0, 40000.0, 0.5, 1.0);
  const auto r = Fit(start, data, {{"pre_exp_factor"}, {"activation_energy"}, {"order[Oxygen]"}});
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_NEAR(Value(r, "rate.activation_energy") / kE, 1.0, 0.03);
  EXPECT_NEAR(Value(r, "rate.order[Oxygen]"), 1.0, 0.05);
  const double ln_k_true = std::log(kA) - kE / (constants::kIdealGasConstant * r.t_ref);
  EXPECT_NEAR(r.ln_k_ref.at("rate.pre_exp_factor"), ln_k_true, 0.05);
  // The residual matches the noise, and the standard errors cover the truth.
  EXPECT_NEAR(r.rmse, sd, 0.3 * sd);
  const double se_E = StdError(r, "rate.activation_energy");
  ASSERT_TRUE(std::isfinite(se_E));
  EXPECT_GT(se_E, 0.0);
  EXPECT_LT(std::abs(Value(r, "rate.activation_energy") - kE), 4.0 * se_E);
  ASSERT_EQ(r.covariance.size(), 3u);
  ASSERT_EQ(r.free_names.size(), 3u);
  // A and E are strongly correlated in the deck's form (that is why the fit
  // works in ln k_ref).
  EXPECT_GT(r.correlation[0][1], 0.9);
}

TEST(DegradationFit, RecoversActivityOrderOtherThanOne) {
  const auto data = AgeingData(OxygenPowerLaw(kA, kE, 1.0, 2.0));
  const auto start = OxygenPowerLaw(1.0, 50000.0, 1.0, 1.0);
  const auto r = Fit(start, data, {{"pre_exp_factor"}, {"activation_energy"}, {"activity_order"}});
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_NEAR(Value(r, "activity_order"), 2.0, 1e-5);
  EXPECT_NEAR(Value(r, "rate.activation_energy") / kE, 1.0, 1e-5);
  EXPECT_NEAR(Value(r, "rate.pre_exp_factor") / kA, 1.0, 1e-4);
}

TEST(DegradationFit, ExpressionRateThatReadsActivity) {
  // da/dt = -k a^2 written as an expression (RK4 path), n_a = 0.
  MechanismSpec truth;
  truth.kind = "expression";
  truth.expression = "2e-5 * exp(-30000/(R*T)) * 3e4 * p_Oxygen/1e5 * a^2";
  truth.values = {{"activity_order", 0.0}};
  std::vector<Series> data;
  Series s;
  s.temperature = 373.15;
  s.partial_pressure["Oxygen"] = 0.21e5;
  s.time = {0.0, 48 * 3600.0};
  data.push_back(s);
  std::vector<std::vector<double>> a;
  std::string err;
  ASSERT_TRUE(Evaluate(truth, data, a, err)) << err;
  // The closed form of n_a = 2: a = 1 / (1 + K t).
  const double K = 2e-5 * std::exp(-30000 / (constants::kIdealGasConstant * 373.15)) * 3e4 * 0.21;
  EXPECT_NEAR(a[0].back(), 1.0 / (1.0 + K * 48 * 3600.0), 1e-9);
}

TEST(DegradationFit, RefusesBadInput) {
  const auto spec = OxygenPowerLaw(kA, kE, 1.0, 1.0);
  const std::vector<FreeParameter> free = {{"pre_exp_factor"}, {"activation_energy"}};

  auto r = Fit(spec, {}, free);
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("no data"), std::string::npos) << r.error;

  Series empty;
  empty.name = "oven";
  r = Fit(spec, {empty}, free);
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("series 'oven': no points"), std::string::npos) << r.error;

  auto data = AgeingData(spec);
  data[2].activity[3] = 1.5;
  r = Fit(spec, data, free);
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("not a fraction"), std::string::npos) << r.error;

  data = AgeingData(spec);
  data[0].activity[1] = 98.0;
  r = Fit(spec, data, free);
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("percentage"), std::string::npos) << r.error;

  data = AgeingData(spec);
  data[0].activity.pop_back();
  r = Fit(spec, data, free);
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("13 times but 12 activities"), std::string::npos) << r.error;

  data = AgeingData(spec);
  data[0].time[2] = -1.0;
  EXPECT_FALSE(Fit(spec, data, free).ok);

  // Unknown kind, unknown parameter, nothing free.
  data = AgeingData(spec);
  MechanismSpec bad = spec;
  bad.kind = "arrhenius";
  r = Fit(bad, data, free);
  EXPECT_NE(r.error.find("unknown degradation rate kind"), std::string::npos) << r.error;
  r = Fit(spec, data, {{"rate.denominator[1].exponent"}});
  EXPECT_NE(r.error.find("unknown parameter"), std::string::npos) << r.error;
  r = Fit(spec, data, {});
  EXPECT_NE(r.error.find("no free parameter"), std::string::npos) << r.error;

  // One temperature cannot fix E; one O2 level cannot fix its order.
  std::vector<Series> one_t;
  for (const auto& s : data)
    if (s.temperature == data.front().temperature) one_t.push_back(s);
  r = Fit(spec, one_t, free);
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("two or more temperatures"), std::string::npos) << r.error;
  std::vector<Series> one_p;
  for (const auto& s : data)
    if (s.partial_pressure.at("Oxygen") == 0.21e5) one_p.push_back(s);
  r = Fit(spec, one_p, {{"pre_exp_factor"}, {"order[Oxygen]"}});
  EXPECT_FALSE(r.ok);
  EXPECT_NE(r.error.find("two or more partial pressures of Oxygen"), std::string::npos) << r.error;
}

TEST(DegradationFit, SmallExcessAboveOneIsScatter) {
  const auto spec = OxygenPowerLaw(kA, kE, 1.0, 1.0);
  auto data = AgeingData(spec);
  data[0].activity[0] = 1.01;  // a noisy first point
  const auto r = Fit(OxygenPowerLaw(1.0, 40000.0, 1.0, 1.0), data, {{"pre_exp_factor"}, {"activation_energy"}});
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_NEAR(Value(r, "rate.activation_energy") / kE, 1.0, 1e-3);
}
