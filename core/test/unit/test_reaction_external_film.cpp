/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The gas-to-catalyst film of a reaction (Reaction::FilmLimitedRate,
// ExternalFilm): the analytic series resistance of a first-order rate, the
// film balance of a nonlinear and a reversible rate, the film-controlled
// limit, the guards, the deck checks, the registry leaf and the archive.

#include <cmath>
#include <map>
#include <sstream>
#include <string>

#include <gtest/gtest.h>

#include <cereal/archives/json.hpp>

#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/reaction.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

const std::string A = "Butane", B = "Isobutane", N2 = "Nitrogen";
constexpr double kT = 400.0, kP = 1e5;

double Conc(double y) { return y * kP / (constants::kIdealGasConstant * kT); }

// A first-order (or `order`) power-law A -> B on the concentration basis with
// constant k [m3/(kg s)] per unit activity.
Reaction& FirstOrder(ReactionSource& src, double k, double order = 1.0) {
  Reaction& r = src.Get(src.Add("R", {{A, -1.0}, {B, 1.0}}, ReactionRateType::PowerLaw));
  r.basis_ = RateBasis::Concentration;
  auto& p = dynamic_cast<PowerLawRate&>(*r.rate_);
  p.pre_exp_factor_ = k;
  p.activation_energy_ = 0.0;
  p.order_[A] = order;
  return r;
}

ReactionState Bulk(const std::map<std::string, double>& y) {
  ReactionState s;
  s.T = kT;
  s.P = kP;
  s.y = &y;
  return s;
}

TEST(ReactionExternalFilm, FirstOrderIsTheSeriesResistance) {
  ReactionSource src;
  const double k = 2e-3, eta = 0.7, rho_b = 600.0;
  Reaction& r = FirstOrder(src, k);
  const std::map<std::string, double> y{{A, 0.1}, {B, 0.02}, {N2, 0.88}};
  const ReactionState bulk = Bulk(y);
  auto eta_of = [&](const ReactionState&) { return eta; };
  const double C = Conc(0.1);
  // Film conductance from far below to far above rho_b eta k (= 0.84 1/s).
  for (double kfa : {1e-3, 0.1, 0.84, 10.0, 1e4}) {
    SCOPED_TRACE(kfa);
    double warm = std::numeric_limits<double>::quiet_NaN();
    const double got = r.FilmLimitedRate(bulk, kfa, rho_b, eta_of, &warm);
    const double want = C / (1.0 / (eta * k) + rho_b / kfa);
    EXPECT_NEAR(got, want, 1e-11 * want);
    // The warm start holds C_A,s / C_A,b, and the film carries the rate.
    EXPECT_NEAR(warm, 1.0 - rho_b * want / (kfa * C), 1e-11);
    // A second call from the warm start gives the same rate.
    EXPECT_NEAR(r.FilmLimitedRate(bulk, kfa, rho_b, eta_of, &warm), want, 1e-11 * want);
  }
  // A very fast film is the bulk rate; a slow one is film control.
  // The limits keep their precision: a very fast film is the bulk rate, a
  // very slow one is film control (each to the series formula).
  for (double kfa : {1e12, 1e-6}) {
    const double want = C / (1.0 / (eta * k) + rho_b / kfa);
    EXPECT_NEAR(r.FilmLimitedRate(bulk, kfa, rho_b, eta_of), want, 1e-11 * want) << kfa;
  }
  EXPECT_NEAR(r.FilmLimitedRate(bulk, 1e12, rho_b, eta_of), eta * k * C, 1e-9 * eta * k * C);
}

TEST(ReactionExternalFilm, NonlinearRateSatisfiesTheFilmBalance) {
  ReactionSource src;
  const double rho_b = 800.0;
  Reaction& r = FirstOrder(src, 5e-4, 2.0);  // second order in A
  const std::map<std::string, double> y{{A, 0.3}, {N2, 0.7}};
  const ReactionState bulk = Bulk(y);
  auto eta_one = [](const ReactionState&) { return 1.0; };
  const double C_b = Conc(0.3);
  for (double kfa : {0.05, 1.0, 20.0}) {
    SCOPED_TRACE(kfa);
    const double R = r.FilmLimitedRate(bulk, kfa, rho_b, eta_one);
    const double C_s = C_b - rho_b * R / kfa;
    ASSERT_GT(C_s, 0.0);
    ASSERT_LT(C_s, C_b);
    EXPECT_NEAR(R, 5e-4 * C_s * C_s, 1e-10 * R);  // the rate at the surface
  }
}

TEST(ReactionExternalFilm, ReversibleRateStopsShortOfEquilibrium) {
  ReactionSource src;
  Reaction& r = src.Get(src.Add("R", {{A, -1.0}, {B, 1.0}}, ReactionRateType::ReversiblePowerLaw));
  r.basis_ = RateBasis::Concentration;
  auto& p = dynamic_cast<ReversiblePowerLawRate&>(*r.rate_);
  p.pre_exp_factor_ = 1e-2;
  p.activation_energy_ = 0.0;
  p.equilibrium_pre_exp_factor_ = 2.0;  // K = C_B / C_A at equilibrium
  p.equilibrium_energy_ = 0.0;
  p.order_[A] = 1.0;
  p.order_[B] = 0.0;
  const std::map<std::string, double> y{{A, 0.2}, {B, 0.05}, {N2, 0.75}};
  const ReactionState bulk = Bulk(y);
  auto eta_one = [](const ReactionState&) { return 1.0; };
  const double rho_b = 500.0, kfa = 0.5;
  const double R_bulk = r.IntrinsicRate(bulk);
  ASSERT_GT(R_bulk, 0.0);
  const double R = r.FilmLimitedRate(bulk, kfa, rho_b, eta_one);
  EXPECT_GT(R, 0.0);
  EXPECT_LT(R, R_bulk);
  // The surface state on the stoichiometric line has that rate.
  const double dC = rho_b * R / kfa;
  std::map<std::string, double> ys{{A, (Conc(0.2) - dC) / Conc(1.0)}, {B, (Conc(0.05) + dC) / Conc(1.0)}, {N2, 0.75}};
  EXPECT_NEAR(r.IntrinsicRate(Bulk(ys)), R, 1e-10 * R);
}

TEST(ReactionExternalFilm, GuardsTakeTheBulkRate) {
  ReactionSource src;
  Reaction& r = FirstOrder(src, 2e-3);
  const std::map<std::string, double> y{{A, 0.1}, {N2, 0.9}};
  const ReactionState bulk = Bulk(y);
  auto eta_half = [](const ReactionState&) { return 0.5; };
  const double bulk_rate = 0.5 * 2e-3 * Conc(0.1);
  EXPECT_DOUBLE_EQ(r.FilmLimitedRate(bulk, 0.0, 600.0, eta_half), bulk_rate);
  EXPECT_DOUBLE_EQ(r.FilmLimitedRate(bulk, std::nan(""), 600.0, eta_half), bulk_rate);
  EXPECT_DOUBLE_EQ(r.FilmLimitedRate(bulk, 1.0, 0.0, eta_half), bulk_rate);
  // No A in the gas: no rate.
  const std::map<std::string, double> none{{N2, 1.0}};
  EXPECT_EQ(r.FilmLimitedRate(Bulk(none), 1.0, 600.0, eta_half), 0.0);
}

struct Deck {
  Simulation sim;
  AdsorbentID cat = 0;
  ReactionID rx = 0;
};

void BuildDeck(Deck& b) {
  UserData& d = b.sim.Data();
  for (const auto& c : {N2, A, B}) build::AddComponent(d, c);
  b.cat = build::AddAdsorbent(d, "Catalyst");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{b.cat, 1.0}});
  b.rx = build::AddReaction(d, b.cat, "R", {{A, -1}, {B, 1}}, "power_law");
  b.sim.RefreshParameters();
}

TEST(ReactionExternalFilm, OffByDefaultRegistryLeafAndArchive) {
  Deck b;
  BuildDeck(b);
  Reaction& r = b.sim.Data().adsorbent_directory.Get(b.cat).reaction_source_.Get(b.rx);
  EXPECT_EQ(r.effectiveness_.external_film_, ExternalFilm::None);
  const std::string path = "adsorbent[Catalyst].reaction[R].external_film";
  EXPECT_EQ(b.sim.GetParameterText(path), "0");  // none
  b.sim.SetParameterText(path, "correlation");
  EXPECT_EQ(b.sim.GetParameterText(path), "1");
  EXPECT_EQ(r.effectiveness_.external_film_, ExternalFilm::Correlation);
  EXPECT_STREQ(ExternalFilmString(r.effectiveness_.external_film_), "correlation");

  // Round trip, and an archive of version 2 (no External_Film) loads as None.
  std::ostringstream oss;
  {
    cereal::JSONOutputArchive ar(oss);
    ar(cereal::make_nvp("e", r.effectiveness_));
  }
  const std::string text = oss.str();
  EXPECT_NE(text.find("\"External_Film\": 1"), std::string::npos) << text;
  {
    EffectivenessModel back;
    std::istringstream iss(text);
    cereal::JSONInputArchive ar(iss);
    ar(cereal::make_nvp("e", back));
    EXPECT_EQ(back.external_film_, ExternalFilm::Correlation);
  }
  std::string old = text;
  const size_t v = old.find("\"cereal_class_version\": 3");
  ASSERT_NE(v, std::string::npos) << text;
  old.replace(v, 25, "\"cereal_class_version\": 2");
  {
    EffectivenessModel back;
    back.external_film_ = ExternalFilm::Correlation;
    std::istringstream iss(old);
    cereal::JSONInputArchive ar(iss);
    ar(cereal::make_nvp("e", back));
    EXPECT_EQ(back.external_film_, ExternalFilm::None);
  }
}

TEST(ReactionExternalFilm, DeckChecksRefuseLiquidsAndAdsorbedSpecies) {
  Deck b;
  BuildDeck(b);
  UserData& d = b.sim.Data();
  Reaction& r = d.adsorbent_directory.Get(b.cat).reaction_source_.Get(b.rx);
  r.effectiveness_.external_film_ = ExternalFilm::Correlation;
  std::string err;
  EXPECT_TRUE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err)) << err;

  d.fluid.phase_ = FluidPhase::LIQUID;
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("external film is for a gas"), std::string::npos) << err;
  d.fluid.phase_ = FluidPhase::GAS;

  r.nu_[AdsorbedKey(A)] = -1.0;
  r.nu_.erase(A);
  d.adsorbent_directory.Get(b.cat).reaction_source_.SyncReferenceCapacities();
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("external film needs a rate of the gas only"), std::string::npos) << err;
}

}  // namespace
}  // namespace adsim
