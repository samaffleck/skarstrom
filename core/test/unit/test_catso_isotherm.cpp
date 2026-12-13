/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The CO2-with-water isotherm toth_catso: the Collaborative Adsorption Toth
// with Site Obstruction (CATSO) model of Grossmann, Saenz-Cavazos, Ferru,
// Williams and Mazzotti, Ind. Eng. Chem. Res. 64 (2025) 7165-7175,
// doi:10.1021/acs.iecr.4c04581, Eqs. 8-11 and 14-18, with the paper's
// triamine-grafted alumina parameters (Tables 4 and 6) as defaults. Unlike
// toth_wadst and toth_humid it reads the gas relative humidity of water.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <tuple>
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
#include "adsim/solver/isotherm_fit.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kWater = kCoadsorbedWaterComponent;

double Rel(double a, double b) { return std::fabs(a / b - 1.0); }

double Catso(const TothCatsoIsothermParameters& ips, double p, double T, double x) {
  double q = 0.0;
  IsothermFunction::TothCatso(q, T, p, 1.0, x, ips);
  return q;
}

template <class Map, class... Args>
void AddCells(Map& map, const std::string& c, size_t n, double v, Args&&... args) {
  auto [it, ok] = map.emplace(std::piecewise_construct, std::forward_as_tuple(c),
                              std::forward_as_tuple(c, std::forward<Args>(args)...));
  it->second.var.assign(n, v);
}

}  // namespace

// Hand values of Eqs. 8-11 and 14-18 with the defaults (Tables 4 and 6:
// b0_dry 2.96e3 1/kPa, b0_wet 40 1/kPa, dH = -dH_paper), from an independent
// evaluation of the printed equations.
TEST(CatsoIsotherm, HandValues) {
  const TothCatsoIsothermParameters ips;
  struct Case { double T, p, x, q; };
  const Case cases[] = {
      {298.15, 40.5, 0.0, 0.485530165716744},  {298.15, 40.5, 0.1, 0.471321528822458},
      {298.15, 40.5, 0.5, 0.72898942067752},   {298.15, 40.5, 0.9, 0.702096862305618},
      {308.15, 40.5, 0.2, 0.490100497941903},  {323.15, 1000.0, 0.3, 0.900421471543997},
      {353.15, 40.5, 0.05, 0.152829245640404},
  };
  for (const auto& c : cases)
    EXPECT_LT(Rel(Catso(ips, c.p, c.T, c.x), c.q), 1e-12) << c.T << " " << c.p << " " << c.x;
}

// Against the measured 400 ppm uptakes of the paper's SI Table S1 at 298 K
// (dry 0.48; 10, 20, 40, 50, 70, 90 % RH: 0.47, 0.6, 0.74, 0.74, 0.76, 0.76
// mmol/g) and the behaviour the paper attributes to CATSO (Sect. 3.4): the
// dip at 10 % RH (water obstructs dry sites before it creates wet ones) and
// the saturation above about 40 % RH. The bound is the largest measured
// deviation (0.058 mol/kg at 90 % RH), a regression bound.
TEST(CatsoIsotherm, PaperTableS1At298K) {
  const TothCatsoIsothermParameters ips;
  const double p = 400e-6 * 101325.0;  // 400 ppm at 1 atm
  const std::pair<double, double> measured[] = {{0.0, 0.48}, {0.1, 0.47}, {0.2, 0.6}, {0.4, 0.74},
                                                {0.5, 0.74}, {0.7, 0.76}, {0.9, 0.76}};
  for (const auto& [x, q] : measured) EXPECT_NEAR(Catso(ips, p, 298.15, x), q, 0.06) << x;
  EXPECT_LT(Catso(ips, p, 298.15, 0.1), Catso(ips, p, 298.15, 0.0));         // the 10 % dip
  EXPECT_NEAR(Catso(ips, p, 298.15, 0.9), Catso(ips, p, 298.15, 0.5), 0.03);  // saturation
}

// Each site is toth_2's Toth (the same q_s(T), b(T), t(T) forms). At x = 0
// the wet site keeps the weight Theta(0) = w(0) = 1 / (1 + exp(S x_m)) (the
// paper's form), so the kind is the dry Toth plus w(0) times the wet Toth.
TEST(CatsoIsotherm, DryLimitIsTwoToth2Sites) {
  const TothCatsoIsothermParameters ips;
  Toth2IsothermParameters dry_site, wet_site;
  dry_site.q_sat = 1.17; dry_site.x = 0.49; dry_site.T_0 = 308.0; dry_site.b0 = 2.96;
  dry_site.dH0 = 77800.0; dry_site.w0 = 0.25; dry_site.alpha = 0.19;
  wet_site.q_sat = 0.60; wet_site.x = 0.2; wet_site.T_0 = 298.15; wet_site.b0 = 0.04;
  wet_site.dH0 = 0.0; wet_site.w0 = 1.0; wet_site.alpha = 6.2;
  const double w0 = 1.0 / (1.0 + std::exp(20.0 * 0.43));
  for (double T : {288.15, 308.15, 373.15})
    for (double p : {1.0, 40.0, 1e3, 1e5}) {
      double dry = 0.0, wet = 0.0;
      IsothermFunction::Toth2(dry, T, p, 1.0, dry_site);
      IsothermFunction::Toth2(wet, T, p, 1.0, wet_site);
      EXPECT_LT(Rel(Catso(ips, p, T, 0.0), dry + w0 * wet), 1e-12) << T << " " << p;
    }
  // A negative humidity (a Newton iterate) is dry.
  EXPECT_EQ(Catso(ips, 40.0, 298.15, -0.01), Catso(ips, 40.0, 298.15, 0.0));
}

// Below x = 1e-6 the competitive term (b_H2O x)^t is continued linearly to 0:
// continuous at the switch, a finite slope at 0, exact above.
TEST(CatsoIsotherm, LinearContinuationNearDryGas) {
  const TothCatsoIsothermParameters ips;
  const double T = 298.15, p = 40.0, x0 = 1e-6;
  EXPECT_NEAR(Catso(ips, p, T, x0 * (1.0 - 1e-12)), Catso(ips, p, T, x0), 1e-12);
  const double slope = (Catso(ips, p, T, 2e-7) - Catso(ips, p, T, 1e-7)) / 1e-7;
  const double slope0 = (Catso(ips, p, T, 1e-7) - Catso(ips, p, T, 0.0)) / 1e-7;
  EXPECT_TRUE(std::isfinite(slope));
  // (b_H2O x)^t is linear in [0, x0]; q is a smooth function of it.
  EXPECT_NEAR(slope, slope0, 1e-2 * std::fabs(slope0));
  EXPECT_LT(slope, 0.0);  // water obstructs dry sites
}

// Update reads the water mole fraction of the same cell and the saturation
// pressure of water at the cell temperature; without a water component the
// kind is its x = 0 form.
TEST(CatsoIsotherm, UpdateReadsTheGasHumidity) {
  const size_t n = 5;
  ComponentEquation yi;
  ComponentIndependentEquation qi_sat;
  std::vector<double> T(n), P(n);
  for (const std::string& c : {kCO2, kWater}) {
    AddCells(yi, c, n, 0.0, CellType::CellCentre, EquationType::Differential, NoUpdate(), 1e-8);
    AddCells(qi_sat, c, n, -1.0, CellType::CellCentre, NoUpdate());
  }
  for (size_t i = 0; i < n; ++i) {
    T[i] = 288.15 + 10.0 * i;
    P[i] = 1.0e5;
    yi.at(kCO2).var[i] = 4e-4 * (i + 1);
    yi.at(kWater).var[i] = 0.005 * i - 0.002;  // cell 0 negative: dry
  }
  TothCatsoIsotherm iso(kCO2);
  IsothermUpdateParams state(yi, qi_sat, T, P, kCO2, 0, static_cast<int>(n) - 1);
  iso.Update(state);
  for (size_t i = 0; i < n; ++i) {
    const double x = P[i] * yi.at(kWater).var[i] / SaturationPressure(kWater, T[i]);
    const double expected = EvalIsotherm(&iso, kCO2, T[i], P[i], yi.at(kCO2).var[i], 0.0, x);
    EXPECT_DOUBLE_EQ(qi_sat.at(kCO2).var[i], expected) << "cell " << i;
    if (i > 0) EXPECT_NE(expected, EvalIsotherm(&iso, kCO2, T[i], P[i], yi.at(kCO2).var[i])) << "cell " << i;
  }
  EXPECT_DOUBLE_EQ(qi_sat.at(kCO2).var[0], EvalIsotherm(&iso, kCO2, T[0], P[0], yi.at(kCO2).var[0]));
  EXPECT_DOUBLE_EQ(qi_sat.at(kWater).var[0], -1.0);  // untouched

  ComponentEquation dry_yi;
  AddCells(dry_yi, kCO2, n, 4e-4, CellType::CellCentre, EquationType::Differential, NoUpdate(), 1e-8);
  IsothermUpdateParams dry(dry_yi, qi_sat, T, P, kCO2, 0, static_cast<int>(n) - 1);
  iso.Update(dry);
  for (size_t i = 0; i < n; ++i)
    EXPECT_DOUBLE_EQ(qi_sat.at(kCO2).var[i], EvalIsotherm(&iso, kCO2, T[i], P[i], 4e-4));
}

// The isosteric heat at a humidity holds the water partial pressure fixed; at
// x = 0 it is the call without the argument.
TEST(CatsoIsotherm, IsostericHeat) {
  TothCatsoIsotherm iso(kCO2);
  const double T = 298.15, p = 40.0;
  EXPECT_DOUBLE_EQ(IsostericHeat(&iso, kCO2, T, p, 1.0), IsostericHeat(&iso, kCO2, T, p, 1.0, 0.0, 0.0));
  const double dry = IsostericHeat(&iso, kCO2, T, p, 1.0);
  const double humid = IsostericHeat(&iso, kCO2, T, p, 1.0, 0.0, 0.3);
  EXPECT_GT(dry, 4.0e4);
  EXPECT_LT(dry, 1.2e5);
  EXPECT_TRUE(std::isfinite(humid));
  EXPECT_NE(dry, humid);
  EXPECT_DOUBLE_EQ(IsostericHeatAtState(&iso, kCO2, T, 1e5, 4e-4, 0.0, -1.0, 0.3),
                   IsostericHeat(&iso, kCO2, T, 40.0, 1.0, 0.0, 0.3));
}

// Plumbing: tag, appended enum value, layout, registry units, flags, deck
// round trip.
TEST(CatsoIsotherm, KindsRegistryAndDeckRoundTrip) {
  IsothermType t{};
  ASSERT_TRUE(KindFromString("toth_catso", t));
  EXPECT_EQ(t, IsothermType::TOTH_CATSO);
  EXPECT_EQ(static_cast<int>(IsothermType::TOTH_CATSO), 27);  // appended
  EXPECT_EQ(static_cast<int>(IsothermType::FREUNDLICH_C), 26);
  EXPECT_TRUE(IsSupportedIsothermKind(t));
  EXPECT_FALSE(IsCompetitiveIsothermKind(t));
  EXPECT_TRUE(IsWaterCoupledIsothermKind(t));
  EXPECT_FALSE(IsothermKindAllowedForLiquid(t));
  IsothermType paired{};
  EXPECT_FALSE(PairedIsothermKind(t, paired));

  Simulation sim;
  UserData& d = sim.Data();
  build::AddComponent(d, kCO2);
  build::AddComponent(d, kWater);
  const AdsorbentID a = build::AddAdsorbent(d, "Amine");
  build::SetIsotherm(d, a, "toth_catso", {kCO2});
  build::SetIsotherm(d, a, "gab", {kWater});
  sim.RefreshParameters();
  const std::vector<std::pair<std::string, double>> values = {
      {"T_0_dry", 305.0}, {"q_s0_dry", 1.2},  {"chi_dry", 0.5},  {"b0_dry", 3.0},   {"dH_dry", 78000.0},
      {"t0_dry", 0.26},   {"alpha_dry", 0.2}, {"T_0_wet", 299.0}, {"q_s0_wet", 0.61}, {"chi_wet", 0.21},
      {"b0_wet", 0.041},  {"dH_wet", 100.0},  {"t0_wet", 0.99},  {"alpha_wet", 6.1}, {"b_H2O", 0.065},
      {"K", 2.3},         {"x_m", 0.44},      {"S", 21.0}};
  for (const auto& [name, v] : values) sim.SetParameter("adsorbent[Amine].isotherm[CarbonDioxide]." + name, v);

  std::string text;
  SaveToString(d, text);
  UserData back;
  LoadDeckFlexible(back, text);
  IIsotherm* iso = back.adsorbent_directory.Get(a).adsorption_source_.GetIsotherm(kCO2).get();
  ASSERT_NE(iso, nullptr);
  EXPECT_EQ(iso->GetIsothermType(), IsothermType::TOTH_CATSO);
  const auto fields = IsothermFields(iso, kCO2);
  ASSERT_EQ(fields.size(), values.size());
  for (size_t i = 0; i < fields.size(); ++i) {
    EXPECT_EQ(fields[i].first, values[i].first);
    EXPECT_DOUBLE_EQ(fields[i].second->Get(), values[i].second) << values[i].first;
  }
  auto unit_of = [&](const std::string& name) {
    const Parameter* p = sim.Parameters().Find("adsorbent[" + std::to_string(a) + "].isotherm[CarbonDioxide]." + name);
    return p ? p->Info().unit : std::string("<missing>");
  };
  EXPECT_EQ(unit_of("b0_dry"), "1/Pa");
  EXPECT_EQ(unit_of("dH_wet"), "J/mol");
  EXPECT_EQ(unit_of("T_0_wet"), "K");
  EXPECT_EQ(unit_of("q_s0_wet"), "mol/kg");
  EXPECT_EQ(unit_of("b_H2O"), "-");
}

// IAST cannot mix the kind; without a water component it is its dry form (a
// warning).
TEST(CatsoIsotherm, DeckChecks) {
  Simulation sim;
  UserData& d = sim.Data();
  build::AddComponent(d, kCO2);
  build::AddComponent(d, "Nitrogen");
  const AdsorbentID a = build::AddAdsorbent(d, "Amine");
  build::SetIsotherm(d, a, "toth_catso", {kCO2});
  MixedAdsorbentLayer layer;
  layer.name_ = "L";
  layer.AddAdsorbent(a, 1.0);
  auto has = [](const std::vector<LayerCompositionIssue>& v, LayerCompositionIssue::Severity s, const char* text) {
    for (const auto& i : v)
      if (i.severity == s && i.message.find(text) != std::string::npos) return true;
    return false;
  };
  using S = LayerCompositionIssue::Severity;
  auto v = CheckLayerComposition(layer, d.adsorbent_directory);
  EXPECT_TRUE(has(v, S::Warning, "has no such component")) << (v.empty() ? "" : v[0].message);
  build::AddComponent(d, kWater);
  build::SetIsotherm(d, a, "gab", {kWater});
  v = CheckLayerComposition(layer, d.adsorbent_directory);
  EXPECT_TRUE(v.empty()) << v[0].message;
  build::SetMixingRule(d, a, "iast");
  v = CheckLayerComposition(layer, d.adsorbent_directory);
  EXPECT_TRUE(has(v, S::Error, "cannot mix")) << (v.empty() ? "" : v[0].message);
  TothCatsoIsotherm iso(kCO2);
  EXPECT_THROW(ResolvePureIsotherm(&iso, kCO2), std::invalid_argument);
}

// In a run: humid air into a short amine bed (toth_catso for CO2, GAB for
// water). The initial CO2 loading is in equilibrium with the gas humidity, and
// a short feed step runs to the end with finite loadings.
TEST(CatsoIsotherm, HumidFeedRuns) {
  Simulation sim;
  UserData& d = sim.Data();
  build::AddComponent(d, kCO2);
  build::AddComponent(d, kWater);
  build::AddComponent(d, "Nitrogen");
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  build::SetIsotherm(d, ads, "toth_catso", {kCO2});
  build::SetIsotherm(d, ads, "gab", {kWater});
  for (const auto& c : {kCO2, kWater, std::string("Nitrogen")}) build::SetRateModel(d, ads, c, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "Amine");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  build::AddStream(d, feed, "bottom", "Feed inlet", "velocity", "constant");
  build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  sim.RefreshParameters();
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.032"},
      {"wall.thickness", "0.0031"},
      {"adsorbent[Amine].solid_density", "1100"},
      {"adsorbent[Amine].heat_capacity", "1500"},
      {"adsorbent[Amine].thermal_conductivity", "0.2"},
      {"adsorbent[Amine].particle_void_fraction", "0.3"},
      {"adsorbent[Amine].isotherm[Water].q_m0", "0.351"},
      {"adsorbent[Amine].isotherm[Water].C0", "2.73"},
      {"adsorbent[Amine].isotherm[Water].K0", "0.867"},
      {"adsorbent[Amine].isotherm[Water].dH_C", "0"},
      {"adsorbent[Amine].kinetics[CarbonDioxide].k", "0.01"},
      {"adsorbent[Amine].kinetics[Water].k", "0.002"},
      {"adsorbent[Amine].kinetics[Nitrogen].k", "0.1"},
      {"adsorbent[Amine].heat_of_adsorption[CarbonDioxide]", "77800"},
      {"adsorbent[Amine].heat_of_adsorption[Water]", "45000"},
      {"layer[Amine].length", "0.05"},
      {"layer[Amine].cells", "10"},
      {"layer[Amine].bed_void_fraction", "0.4"},
      {"layer[Amine].particle_diameter", "0.0005"},
      {"layer[Amine].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", "298.15"},
      {"initial.y[CarbonDioxide]", "4e-4"},
      {"initial.y[Water]", "0.01"},
      {"initial.y[Nitrogen]", "0.9896"},
      {"step[Feed].time", "30"},
      {"step[Feed].bottom[Feed inlet].velocity", "0.05"},
      {"step[Feed].bottom[Feed inlet].temperature", "298.15"},
      {"step[Feed].bottom[Feed inlet].y[CarbonDioxide]", "4e-4"},
      {"step[Feed].bottom[Feed inlet].y[Water]", "0.02"},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", "0.9796"},
      {"step[Feed].top.pressure", "1e5"},
  };
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);
  std::string error;
  ASSERT_TRUE(sim.Check(error)) << error;

  {
    UserData& copy = d;
    Equations copy_eq;
    copy.Initialise(copy_eq);
    IIsotherm* iso = copy.adsorbent_directory.Get(ads).adsorption_source_.GetIsotherm(kCO2).get();
    const auto& q = copy_eq.ads_concentration.at(ads);
    const auto& s = copy_eq;
    const int first = copy.bed.GetFirstBedCellIndex(), last = copy.bed.GetLastBedCellIndex();
    ASSERT_LT(first, last);
    for (int i = first; i <= last; ++i) {
      const double T = s.solid_temperature.var[i], P = s.pressure.var[i];
      const double y = s.mole_fraction.at(kCO2).var[i];
      const double x = P * s.mole_fraction.at(kWater).var[i] / SaturationPressure(kWater, T);
      ASSERT_NEAR(x, 0.315, 0.01) << i;
      const double expected = EvalIsotherm(iso, kCO2, T, P, y, 0.0, x);
      EXPECT_NEAR(q.at(kCO2).var[i], expected, 1e-12 * expected) << i;
      EXPECT_GT(expected, EvalIsotherm(iso, kCO2, T, P, y) * 1.05) << i;  // above the dry loading
    }
  }

  RunOptions options;
  options.cycles = 1;
  const RunResult r = sim.Run(options);
  ASSERT_TRUE(r.Ok()) << r.message;
  for (double v : sim.Series("adsorbed_concentration", kCO2, SeriesLocation::Bottom).values)
    EXPECT_TRUE(std::isfinite(v));
}

// Fitter: dry data (x_w = 0) fit the dry Toth and hold the wet site; humid
// data fit the wet site with the dry block held. The water parameters are
// always held. Synthetic data from the defaults are recovered.
TEST(CatsoIsotherm, FitterSetUpAndRecovery) {
  const IsothermType type = IsothermType::TOTH_CATSO;
  const auto& kinds = isofit::FittableKinds();
  EXPECT_NE(std::find(kinds.begin(), kinds.end(), type), kinds.end());
  EXPECT_TRUE(isofit::IsTemperatureDependent(type));

  isofit::Model truth(type);
  std::vector<isofit::Point> dry, wet;
  for (double T : {288.15, 298.15, 308.15})
    for (double p : {5.0, 20.0, 40.0, 100.0, 400.0, 1000.0}) {
      dry.push_back({p, truth.Eval(T, p, 1.0), T, 1.0, 0.0, 0.0});
      for (double x : {0.2, 0.5, 0.8}) wet.push_back({p, truth.Eval(T, p, 1.0, 0.0, x), T, 1.0, 0.0, x});
    }
  std::vector<isofit::ParamSpec> specs;
  double t_ref = 0.0;
  std::string err;
  auto spec = [&](const std::string& name) -> const isofit::ParamSpec& {
    for (const auto& s : specs) if (s.name == name) return s;
    ADD_FAILURE() << "no spec " << name;
    return specs.front();
  };
  const std::vector<std::string> wet_block = {"q_s0_wet", "chi_wet", "b0_wet", "dH_wet", "t0_wet", "alpha_wet"};
  const std::vector<std::string> water = {"b_H2O", "K", "x_m", "S"};

  ASSERT_TRUE(isofit::DefaultSpecs(type, dry, specs, t_ref, err)) << err;
  EXPECT_EQ(specs.size(), truth.Names().size());
  for (size_t i = 0; i < specs.size(); ++i) EXPECT_EQ(specs[i].name, truth.Names()[i]);
  for (const auto& n : wet_block) EXPECT_TRUE(spec(n).fixed) << n;
  for (const auto& n : water) EXPECT_TRUE(spec(n).fixed) << n;
  EXPECT_FALSE(spec("q_s0_dry").fixed);
  EXPECT_FALSE(spec("b0_dry").fixed);

  ASSERT_TRUE(isofit::DefaultSpecs(type, wet, specs, t_ref, err)) << err;
  for (const auto& n : wet_block) EXPECT_FALSE(spec(n).fixed) << n;
  for (const auto& n : water) EXPECT_TRUE(spec(n).fixed) << n;
  EXPECT_TRUE(spec("q_s0_dry").fixed);
  EXPECT_DOUBLE_EQ(spec("T_0_dry").value, truth.Get("T_0_dry"));
  // Keep the test short: fit the wet capacity and affinity, the rest held at
  // truth (T_0_wet included, so b0_wet is comparable).
  for (auto& s : specs) {
    const bool keep = s.name == "q_s0_wet" || s.name == "b0_wet";
    if (!keep) { s.fixed = true; s.value = truth.Get(s.name); s.pair_energy.clear(); }
  }
  isofit::FitOptions opt;
  opt.max_global_evals = 60;
  const auto r = isofit::Fit(type, wet, specs, t_ref, opt);
  ASSERT_TRUE(r.ok) << r.error;
  EXPECT_LT(r.rmse, 1e-6);
  for (const auto& pr : r.params)
    if (!pr.fixed) EXPECT_LT(Rel(pr.value, truth.Get(pr.name)), 1e-4) << pr.name;
}

}  // namespace adsim
