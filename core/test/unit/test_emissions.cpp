/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Life-cycle emissions and net CO2 removal (solver/emissions.h): the deck's
// optional "Emissions" block, the per-cycle net removal KPIs of a KPI record
// and the yearly net removal and NCRC of a lifetime run.
//
// The deck is the small CO2 / N2 / O2 amine column of test_lifetime_cost.cpp
// (copied here, without degradation mechanisms).

#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/manifests.h"
#include "adsim/objects/porous_media.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"
#include "adsim/solver/cost_estimator.h"
#include "adsim/solver/emissions.h"
#include "adsim/solver/kpi_config.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/lifetime.h"
#include "adsim/solver/optimisation.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";
constexpr double kT = 273.15 + 85.0;
constexpr double kKWh = 3.6e6;

struct Deck {
  Simulation sim;
  AdsorbentID ads = 0;
};

// Purge (N2) then Air (21 % O2, 5 % CO2), both bottom to top at 85 C; CO2
// KPIs (feed: the air inlet, product: the purge outlet).
void BuildDeck(Deck& deck) {
  Simulation& sim = deck.sim;
  UserData& d = sim.Data();
  for (const auto& c : {kCO2, kN2, kO2}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  deck.ads = ads;
  build::SetIsotherm(d, ads, "single_site_langmuir_p", {kCO2});
  build::SetIsotherm(d, ads, "single_site_langmuir_p", {kN2});
  for (const auto& c : {kCO2, kN2, kO2}) build::SetRateModel(d, ads, c, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  for (const char* name : {"Purge", "Air"}) {
    const size_t step = build::AddStep(d, name);
    build::SetFlowBoundary(d, step, "bottom", "inlet");
    build::AddStream(d, step, "bottom", std::string(name) + " inlet", "velocity", "constant");
    build::SetPressureBoundary(d, step, "top", "outlet", "constant");
  }
  sim.RefreshParameters();
  const std::string Ts = std::to_string(kT);
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.021"},
      {"wall.thickness", "0.002"},
      {"adsorbent[Amine].solid_density", "1000"},
      {"adsorbent[Amine].heat_capacity", "1000"},
      {"adsorbent[Amine].thermal_conductivity", "0.2"},
      {"adsorbent[Amine].particle_void_fraction", "0.35"},
      {"adsorbent[Amine].kinetics[CarbonDioxide].k", "0.05"},
      {"adsorbent[Amine].kinetics[Nitrogen].k", "0.5"},
      {"adsorbent[Amine].heat_of_adsorption[CarbonDioxide]", "60000"},
      {"layer[Bed].length", "0.05"},
      {"layer[Bed].cells", "8"},
      {"layer[Bed].bed_void_fraction", "0.4"},
      {"layer[Bed].particle_diameter", "0.001"},
      {"layer[Bed].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "101325"},
      {"initial.temperature", Ts},
      {"initial.wall_temperature", Ts},
      {"initial.y[Nitrogen]", "1"},
      {"step[Purge].time", "20"},
      {"step[Purge].bottom[Purge inlet].velocity", "0.05"},
      {"step[Purge].bottom[Purge inlet].temperature", Ts},
      {"step[Purge].bottom[Purge inlet].y[Nitrogen]", "1"},
      {"step[Purge].top.pressure", "101325"},
      {"step[Air].time", "30"},
      {"step[Air].bottom[Air inlet].velocity", "0.05"},
      {"step[Air].bottom[Air inlet].temperature", Ts},
      {"step[Air].bottom[Air inlet].y[CarbonDioxide]", "0.05"},
      {"step[Air].bottom[Air inlet].y[Oxygen]", "0.21"},
      {"step[Air].bottom[Air inlet].y[Nitrogen]", "0.74"},
      {"step[Air].top.pressure", "101325"},
  };
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);
  size_t feed = 0, product = 0;
  for (const auto& h : d.cycle.Endpoints()) {
    if (h.step->step_name_ == "Air" && h.stream) feed = h.id;
    if (h.step->step_name_ == "Purge" && h.pressure) product = h.id;
  }
  build::SetKPI(d, kCO2, {feed}, {product});
  d.settings.css.method_ = CSSMethod::MOLAR_PROFILE;
  d.settings.css.consecutive_cycles_ = 1;
  d.cycle.number_of_cycles_ = 60;
  CostEstimator& ce = d.cost_estimator;
  ce.operating_days_per_year = 330;
  ce.plant_life_years = 20.0;
  ce.adsorbent_replacement_years = 5.0;
  ce.discount_rate = 0.07;
  ce.vessel_count = 2;
  ce.adsorbent_cost_per_kg[ads] = 10.0;
  ce.compressors_.units.clear();
  ce.vacuum_pumps_.units.clear();
  std::string err;
  EXPECT_TRUE(d.EvaluateAllExpressions(err)) << err;
}

double TotalMass(const UserData& d) {
  double m = 0.0;
  for (const auto& [id, v] : AdsorbentMasses(d)) m += v;
  return m;
}

// A CO2 record with the given specific energies [J/kg].
KPIRecord Record(double productivity_mass, double el, double th, double cool, const std::string& c = kCO2) {
  KPIRecord r;
  r.component = c;
  r.valid = true;
  r.productivity_mass = productivity_mass;
  r.energy_consumption = el;
  r.electrical_energy = el;
  r.thermal_energy = th;
  r.cooling_duty = cool;
  return r;
}

void SetAll(EmissionFactors& f, AdsorbentID ads, double v) {
  f.electricity = v;
  f.heat = v;
  f.cooling = v;
  f.adsorbent[ads] = v;
  f.construction = v;
  f.transport_storage = v;
}

double Rel(double a, double b) { return std::abs(a - b) / std::max(std::abs(b), 1e-300); }

// ---- the deck block --------------------------------------------------------------------

TEST(Emissions, BlockIsWrittenOnlyWhenAFactorIsSet) {
  Deck deck;
  BuildDeck(deck);
  Simulation& sim = deck.sim;
  // Every factor is unset by default, and the registry knows every path.
  sim.RefreshParameters();
  for (const std::string p : {"emissions.electricity", "emissions.heat", "emissions.cooling",
                              "emissions.construction", "emissions.transport_storage"}) {
    EXPECT_TRUE(std::isnan(sim.GetParameter(p))) << p;
    const Parameter* par = sim.Parameters().Find(p);
    ASSERT_NE(par, nullptr) << p;
    EXPECT_EQ(par->Info().category, "emissions");
    EXPECT_TRUE(par->Info().tunable) << p;
  }
  const std::string ads_path = "emissions.adsorbent[" + std::to_string(deck.ads) + "]";
  EXPECT_TRUE(std::isnan(sim.GetParameter(ads_path)));
  EXPECT_TRUE(std::isnan(sim.GetParameter("emissions.adsorbent[Amine]")));  // the alias
  EXPECT_EQ(adsim::test::V1DeckText(sim.Data(), "simulation").find("Emissions"), std::string::npos);

  // A factor given in another unit is converted to kg/kWh; an explicit 0 is data.
  sim.SetParameterText("emissions.electricity", "200 [kg/MWh]");
  sim.SetParameter("emissions.cooling", 0.0);
  sim.SetParameter(ads_path, 4.86);
  EXPECT_NEAR(sim.GetParameter("emissions.electricity"), 0.2, 1e-12);
  EXPECT_THROW(sim.SetParameterText("emissions.heat", "2 [bar]"), std::invalid_argument);
  const std::string text = adsim::test::V1DeckText(sim.Data(), "simulation");
  ASSERT_NE(text.find("\"Emissions\""), std::string::npos);
  EXPECT_EQ(text.find("\"Heat\""), std::string::npos);  // unset factors are not written

  Simulation back;
  back.LoadJson(text);
  const EmissionFactors& f = back.Data().emissions;
  EXPECT_NEAR(f.electricity, 0.2, 1e-12);
  EXPECT_EQ(f.cooling, 0.0);
  EXPECT_TRUE(std::isnan(f.heat));
  EXPECT_TRUE(std::isnan(f.construction));
  EXPECT_TRUE(std::isnan(f.transport_storage));
  EXPECT_EQ(f.Adsorbent(deck.ads), 4.86);
  // Saving the loaded deck again gives the same block.
  auto block = [](const std::string& t) {
    const auto a = t.find("\"Emissions\"");
    return a == std::string::npos ? std::string{} : t.substr(a, t.find('}', a) - a);
  };
  EXPECT_FALSE(block(text).empty());
  EXPECT_EQ(block(adsim::test::V1DeckText(back.Data(), "simulation")), block(text));

  // Removing the adsorbent removes its factor.
  back.Data().RemoveAdsorbent(deck.ads);
  EXPECT_TRUE(std::isnan(back.Data().emissions.Adsorbent(deck.ads)));
}

// ---- per cycle ---------------------------------------------------------------------------

TEST(Emissions, CycleHandCalculationGivesEveryTerm) {
  Deck deck;
  BuildDeck(deck);
  UserData& d = deck.sim.Data();
  EmissionFactors& f = d.emissions;
  f.electricity = 0.2;
  f.heat = 0.05;
  f.cooling = 0.01;
  f.adsorbent[deck.ads] = 4.86;
  f.construction = 1.0;
  f.transport_storage = 0.02;
  const double M = TotalMass(d);
  ASSERT_GT(M, 0.0);
  const double pm = 1e-4, tc = 50.0;
  const KPIRecord r = Record(pm, 1.0 * kKWh, 2.0 * kKWh, 1.0 * kKWh);
  const CycleNetRemoval n = ComputeCycleNetRemoval(d, r, M, tc);
  ASSERT_TRUE(n.defined) << n.reason;
  EXPECT_TRUE(n.missing.empty());
  EXPECT_TRUE(n.excluded.empty());

  const double m_rate = pm * M;
  const double annual = m_rate * 330.0 * 86400.0;
  const double process = 0.2 * 1.0 + 0.05 * 2.0 + 0.01 * 1.0 + 0.02;
  const double sorbent = 4.86 * M / 5.0 / annual;
  const double construction = 1.0 / 20.0 / (annual * 2.0);
  const double eff = 1.0 - process - sorbent - construction;
  const double m = m_rate * tc;
  EXPECT_NEAR(n.captured_kg, m, 1e-15 * m);
  EXPECT_LT(Rel(n.process_kg, process * m), 1e-12);
  EXPECT_LT(Rel(n.sorbent_kg, sorbent * m), 1e-12);
  EXPECT_LT(Rel(n.construction_kg, construction * m), 1e-12);
  EXPECT_LT(Rel(n.efficiency, eff), 1e-12);
  EXPECT_LT(Rel(n.net_kg, m - n.process_kg - n.sorbent_kg - n.construction_kg), 1e-12);
  EXPECT_LT(Rel(n.rate, eff * m_rate), 1e-12);
  bool ok = false;
  const double lcoc =
      d.cost_estimator.CalculateCostFromRates(d.bed, d.adsorbent_directory, m_rate, 1.0 * kKWh, &ok);
  ASSERT_TRUE(ok);
  EXPECT_LT(Rel(n.ncrc, lcoc / eff), 1e-12);
  EXPECT_GT(n.ncrc, lcoc);

  // The record fields.
  std::vector<KPIRecord> rows = {r};
  ApplyNetRemovalKPIs(rows, d, M, tc);
  EXPECT_EQ(rows[0].net_removal_efficiency, n.efficiency);
  EXPECT_EQ(rows[0].net_removal_rate, n.rate);
  EXPECT_EQ(rows[0].ncrc, n.ncrc);
}

TEST(Emissions, ZeroFactorsGiveTheCaptureAndTheLcoc) {
  Deck deck;
  BuildDeck(deck);
  UserData& d = deck.sim.Data();
  SetAll(d.emissions, deck.ads, 0.0);
  const double M = TotalMass(d);
  const KPIRecord r = Record(2e-4, 5e5, 3e6, 1e6);
  const CycleNetRemoval n = ComputeCycleNetRemoval(d, r, M, 50.0);
  ASSERT_TRUE(n.defined) << n.reason;
  EXPECT_EQ(n.efficiency, 1.0);
  EXPECT_EQ(n.net_kg, n.captured_kg);
  bool ok = false;
  const double lcoc = d.cost_estimator.CalculateCostFromRates(d.bed, d.adsorbent_directory, 2e-4 * M, 5e5, &ok);
  ASSERT_TRUE(ok);
  EXPECT_LT(Rel(n.ncrc, lcoc), 1e-12);
}

TEST(Emissions, UnsetRequiredFactorsAreNamed) {
  Deck deck;
  BuildDeck(deck);
  UserData& d = deck.sim.Data();
  const double M = TotalMass(d);
  const std::string ads = "adsorbent[" + std::to_string(deck.ads) + "]";
  // Nothing set: electricity, heat and the priced adsorbent are missing;
  // cooling is not used.
  CycleNetRemoval n = ComputeCycleNetRemoval(d, Record(1e-4, 1e6, 1e6, 0.0), M, 50.0);
  EXPECT_FALSE(n.defined);
  EXPECT_TRUE(std::isnan(n.efficiency) && std::isnan(n.rate) && std::isnan(n.ncrc));
  EXPECT_EQ(n.missing, (std::vector<std::string>{"electricity", "heat", ads}));
  EXPECT_NE(n.reason.find("electricity"), std::string::npos);
  EXPECT_EQ(n.excluded, (std::vector<std::string>{"construction", "transport_storage"}));

  // A process with no heat does not need the heat factor; an unpriced
  // adsorbent does not need its factor.
  d.emissions.electricity = 0.3;
  d.cost_estimator.adsorbent_cost_per_kg.erase(deck.ads);
  n = ComputeCycleNetRemoval(d, Record(1e-4, 1e6, 0.0, 0.0), M, 50.0);
  ASSERT_TRUE(n.defined) << n.reason;
  // The boundary terms are excluded (counted as 0): only the electricity.
  EXPECT_EQ(n.excluded, (std::vector<std::string>{"construction", "transport_storage"}));
  EXPECT_LT(Rel(n.efficiency, 1.0 - 0.3 * 1e6 / kKWh), 1e-12);
  // The cooling duty needs its factor.
  n = ComputeCycleNetRemoval(d, Record(1e-4, 1e6, 0.0, 2e5), M, 50.0);
  EXPECT_EQ(n.missing, (std::vector<std::string>{"cooling"}));
}

TEST(Emissions, OtherComponentsAndNoProductAreUndefined) {
  Deck deck;
  BuildDeck(deck);
  UserData& d = deck.sim.Data();
  SetAll(d.emissions, deck.ads, 0.0);
  const double M = TotalMass(d);
  CycleNetRemoval n = ComputeCycleNetRemoval(d, Record(1e-4, 0.0, 0.0, 0.0, kN2), M, 50.0);
  EXPECT_FALSE(n.defined);
  EXPECT_NE(n.reason.find("CarbonDioxide"), std::string::npos);
  n = ComputeCycleNetRemoval(d, Record(0.0, 0.0, 0.0, 0.0), M, 50.0);
  EXPECT_FALSE(n.defined);
  EXPECT_TRUE(std::isnan(n.efficiency));
}

TEST(Emissions, NegativeNetRemovalHasNoCost) {
  Deck deck;
  BuildDeck(deck);
  UserData& d = deck.sim.Data();
  SetAll(d.emissions, deck.ads, 0.0);
  d.emissions.electricity = 2.0;  // 2 kg CO2e per kWh, 1 kWh per kg captured
  const CycleNetRemoval n = ComputeCycleNetRemoval(d, Record(1e-4, kKWh, 0.0, 0.0), TotalMass(d), 50.0);
  ASSERT_TRUE(n.defined);
  EXPECT_NEAR(n.efficiency, -1.0, 1e-12);
  EXPECT_LT(n.rate, 0.0);
  EXPECT_TRUE(std::isnan(n.ncrc));
}

// A run: the records carry the net KPIs. With every factor 0 the net removal
// is the capture and the NCRC the static LCOC.
TEST(Emissions, RunRecordsCarryTheNetKpis) {
  Deck deck;
  BuildDeck(deck);
  Simulation& sim = deck.sim;
  sim.Data().cycle.number_of_cycles_ = 2;
  sim.Data().settings.css.method_ = CSSMethod::NONE;
  SetAll(sim.Data().emissions, deck.ads, 0.0);
  const RunResult r = sim.Run();
  ASSERT_TRUE(r.Ok()) << r.message;
  const std::vector<KPIRecord> kpis = sim.KPIs(-1);
  ASSERT_EQ(kpis.size(), 1u);
  const KPIRecord& k = kpis.front();
  ASSERT_GT(k.productivity_mass, 0.0);
  EXPECT_EQ(k.net_removal_efficiency, 1.0);
  EXPECT_TRUE(k.emissions_missing.empty());
  const double m_rate = k.productivity_mass * sim.Log().sys_data.adsorbent_mass;
  EXPECT_LT(Rel(k.net_removal_rate, m_rate), 1e-12);

  // The static LCOC of the cycle.
  UserData& d = sim.Data();
  KPIConfig cfg = d.kpi_config;
  cfg.ResolveIds(d.cycle.step_list_);
  const ComponentKPIConfig& c = cfg.per_component.front();
  KPIParams p(sim.Log(), sim.Boundaries());
  p.cycle_index_ = sim.LastCycle();
  p.product_comp_ = c.product_component;
  p.feed_endpoints = c.feed_endpoints;
  p.product_endpoints = c.product_endpoints;
  p.recycle_endpoints = c.recycle_endpoints;
  bool defined = false;
  const double lcoc = d.cost_estimator.CalculateCost(d.bed, d.adsorbent_directory, p, &defined);
  ASSERT_TRUE(defined);
  EXPECT_LT(Rel(k.ncrc, lcoc), 1e-12);
  // CalculateCost (now through CalculateCostFromRates) gives bit for bit the
  // formula it had: the same operations in the same order.
  {
    const CostEstimator& ce = d.cost_estimator;
    const int n_units = ce.vessel_count * ce.train_count;
    const double total_capex = ce.CalculateTotalCapex(d.bed, d.adsorbent_directory);
    const double annual_capex = total_capex * ce.CalculateCRF();
    const double productivity_kg_s = CalculateProductivity(p);
    const double annual_production_kg = productivity_kg_s * 3600.0 * 24.0 * ce.operating_days_per_year * n_units;
    const double replacement = (ce.adsorbent_replacement_years <= 0.0
                                    ? 0.0
                                    : ce.CalculateAdsorbentFillCost(d.bed, d.adsorbent_directory) /
                                          ce.adsorbent_replacement_years) * n_units;
    const double specific_energy_kWh = CalculateSpecificEnergyConsumption(p) / 3.6e6;
    const double electricity = specific_energy_kWh * ce.electricity_cost_per_kWh * annual_production_kg;
    const double opex = replacement + electricity + ce.CalculateFixedAnnualOpex(total_capex);
    EXPECT_EQ(lcoc, (annual_capex + opex) / annual_production_kg);
  }
  // The record kept by the history (before the log evicts the cycle) has them too.
  const std::vector<KPIRecord>& kept = sim.KPIHistoryRecords().Cycle(sim.LastCycle());
  ASSERT_EQ(kept.size(), 1u);
  EXPECT_EQ(kept.front().net_removal_efficiency, 1.0);

  // Unset again: undefined, with the missing factors named.
  sim.Data().emissions = EmissionFactors{};
  const std::vector<KPIRecord> unset = sim.KPIs(-1);
  EXPECT_TRUE(std::isnan(unset.front().net_removal_efficiency));
  EXPECT_FALSE(unset.front().emissions_missing.empty());
}

// ---- lifetime ------------------------------------------------------------------------------

LifetimeYearly ThreeYears() {
  LifetimeYearly y;
  y.years = {1, 2, 3};
  y.operating_years = {1.0, 1.0, 0.5};
  y.product_kg[kCO2] = {100.0, 80.0, 30.0};
  y.electrical_J[kCO2] = {100.0 * kKWh, 100.0 * kKWh, 50.0 * kKWh};
  y.thermal_J[kCO2] = {50.0 * kKWh, 40.0 * kKWh, 15.0 * kKWh};
  y.cooling_J[kCO2] = {20.0 * kKWh, 20.0 * kKWh, 10.0 * kKWh};
  y.replacements = {0, 1, 0};
  return y;
}

CostEstimator::LifetimeCostBasis CostBasis() {
  CostEstimator::LifetimeCostBasis b;
  b.annual_fixed = 1000.0;
  b.fill_cost = 500.0;
  b.electricity_per_J = 2.0 / kKWh;
  b.units = 2;
  return b;
}

LifetimeEmissionBasis EmissionBasis() {
  LifetimeEmissionBasis e;
  e.factors.electricity = 0.2;
  e.factors.heat = 0.1;
  e.factors.cooling = 0.05;
  e.factors.transport_storage = 0.03;
  e.factors.construction = 30.0;
  e.units = 2;
  e.fill_replaced_kg = 20.0;
  e.static_per_year_kg = 4.0;
  e.year0_kg = 50.0;
  return e;
}

// Three years of falling production, one replacement in year 2, a partial
// third year: every term by hand.
TEST(LifetimeEmissions, HandComputedThreeYears) {
  LifetimeYearly y = ThreeYears();
  const double i = 0.1;
  ComputeLifetimeCost(y, {kCO2}, CostBasis(), i);
  const LifetimeEmissions out = ComputeLifetimeEmissions(y, {kCO2}, EmissionBasis(), i);
  EXPECT_TRUE(out.missing.at(kCO2).empty());
  EXPECT_TRUE(out.excluded.empty());
  EXPECT_EQ(out.year0_kg, 50.0);
  // m_y = product x 2 units; energies x 2 units [kWh].
  const std::vector<double> m = {200.0, 160.0, 60.0};
  const std::vector<double> el = {200.0, 200.0, 100.0}, th = {100.0, 80.0, 30.0}, co = {40.0, 40.0, 20.0};
  const std::vector<double> sorbent = {4.0, 4.0 + 20.0, 2.0};
  std::vector<double> net(3);
  for (int k = 0; k < 3; ++k)
    net[k] = m[k] * (1.0 - 0.03) - 0.2 * el[k] - 0.1 * th[k] - 0.05 * co[k] - sorbent[k];
  const auto& C = y.cost.at(kCO2);
  double sn = -50.0, snd = -50.0, sc = 0.0, scd = 0.0;
  for (int k = 0; k < 3; ++k) {
    EXPECT_NEAR(y.net_removal_kg.at(kCO2)[k], net[k], 1e-12 * m[k]) << k;
    const double df = std::pow(1.0 + i, -(k + 1));
    sn += net[k];
    snd += net[k] * df;
    sc += C[k];
    scd += C[k] * df;
    EXPECT_LT(Rel(y.ncrc_cumulative_undiscounted.at(kCO2)[k], sc / sn), 1e-12) << k;
    EXPECT_LT(Rel(y.ncrc_cumulative.at(kCO2)[k], scd / snd), 1e-12) << k;
  }
  // The NCRC is above the cost per kg of product.
  EXPECT_GT(y.ncrc_cumulative_undiscounted.at(kCO2).back(), y.cost_per_kg_cumulative_undiscounted.at(kCO2).back());
}

TEST(LifetimeEmissions, ZeroFactorsGiveTheLifetimeCost) {
  LifetimeYearly y = ThreeYears();
  ComputeLifetimeCost(y, {kCO2}, CostBasis(), 0.07);
  LifetimeEmissionBasis e;
  e.units = 2;
  e.factors.electricity = e.factors.heat = e.factors.cooling = 0.0;
  e.factors.construction = e.factors.transport_storage = 0.0;
  ComputeLifetimeEmissions(y, {kCO2}, e, 0.07);
  for (int k = 0; k < 3; ++k) {
    EXPECT_EQ(y.net_removal_kg.at(kCO2)[k], y.product_kg.at(kCO2)[k] * 2.0);
    EXPECT_LT(Rel(y.ncrc_cumulative.at(kCO2)[k], y.cost_per_kg_cumulative.at(kCO2)[k]), 1e-12);
    EXPECT_LT(Rel(y.ncrc_cumulative_undiscounted.at(kCO2)[k], y.cost_per_kg_cumulative_undiscounted.at(kCO2)[k]),
              1e-12);
  }
}

TEST(LifetimeEmissions, ConstantProductionNoReplacementDiscountingCancels) {
  LifetimeYearly y;
  y.years = {1, 2, 3, 4};
  y.operating_years = {1.0, 1.0, 1.0, 1.0};
  y.product_kg[kCO2] = {50.0, 50.0, 50.0, 50.0};
  y.electrical_J[kCO2] = {10.0 * kKWh, 10.0 * kKWh, 10.0 * kKWh, 10.0 * kKWh};
  y.replacements = {0, 0, 0, 0};
  CostEstimator::LifetimeCostBasis b = CostBasis();
  ComputeLifetimeCost(y, {kCO2}, b, 0.08);
  LifetimeEmissionBasis e;
  e.units = 2;
  e.factors.electricity = 0.4;
  ComputeLifetimeEmissions(y, {kCO2}, e, 0.08);
  for (int k = 0; k < 4; ++k)
    EXPECT_LT(Rel(y.ncrc_cumulative.at(kCO2)[k], y.ncrc_cumulative_undiscounted.at(kCO2)[k]), 1e-12) << k;
}

TEST(LifetimeEmissions, MissingFactorsAndOtherComponents) {
  LifetimeYearly y = ThreeYears();
  y.product_kg[kN2] = {1.0, 1.0, 1.0};
  ComputeLifetimeCost(y, {kCO2, kN2}, CostBasis(), 0.07);
  LifetimeEmissionBasis e = EmissionBasis();
  e.factors.heat = EmissionFactors::kUnset;
  e.factors.construction = EmissionFactors::kUnset;
  e.missing_adsorbents = {"adsorbent[1]"};
  e.excluded = {"construction"};
  const LifetimeEmissions out = ComputeLifetimeEmissions(y, {kCO2, kN2}, e, 0.07);
  EXPECT_EQ(out.missing.at(kCO2), (std::vector<std::string>{"heat", "adsorbent[1]"}));
  EXPECT_NE(out.reason.at(kCO2).find("heat"), std::string::npos);
  EXPECT_EQ(out.excluded, (std::vector<std::string>{"construction"}));
  EXPECT_NE(out.reason.at(kN2).find("CarbonDioxide"), std::string::npos);
  for (const auto& c : {kCO2, kN2}) {
    for (double v : y.net_removal_kg.at(c)) EXPECT_TRUE(std::isnan(v));
    for (double v : y.ncrc_cumulative.at(c)) EXPECT_TRUE(std::isnan(v));
  }
}

TEST(LifetimeEmissions, NoNetRemovalHasNoCost) {
  LifetimeYearly y = ThreeYears();
  ComputeLifetimeCost(y, {kCO2}, CostBasis(), 0.07);
  LifetimeEmissionBasis e = EmissionBasis();
  e.year0_kg = 1e6;  // a plant that never pays back its embodied emissions
  ComputeLifetimeEmissions(y, {kCO2}, e, 0.07);
  for (double v : y.ncrc_cumulative.at(kCO2)) EXPECT_TRUE(std::isnan(v));
  for (double v : y.ncrc_cumulative_undiscounted.at(kCO2)) EXPECT_TRUE(std::isnan(v));
  for (double v : y.net_removal_kg.at(kCO2)) EXPECT_TRUE(std::isfinite(v));
}

TEST(LifetimeEmissions, BasisSplitsTheReplacedAdsorbents) {
  Deck deck;
  BuildDeck(deck);
  UserData& d = deck.sim.Data();
  d.emissions.adsorbent[deck.ads] = 5.0;
  d.emissions.construction = 1000.0;
  const double M = TotalMass(d);
  const LifetimeEmissionBasis none = CalculateLifetimeEmissionBasis(d, {});
  const LifetimeEmissionBasis all = CalculateLifetimeEmissionBasis(d, {deck.ads});
  EXPECT_EQ(none.units, 2);
  EXPECT_EQ(none.fill_replaced_kg, 0.0);
  EXPECT_LT(Rel(none.static_per_year_kg, 5.0 * M * 2.0 / 5.0), 1e-12);
  EXPECT_LT(Rel(all.fill_replaced_kg, 5.0 * M * 2.0), 1e-12);
  EXPECT_EQ(all.static_per_year_kg, 0.0);
  EXPECT_LT(Rel(all.year0_kg, 5.0 * M * 2.0 + 1000.0), 1e-12);
  EXPECT_EQ(all.excluded, (std::vector<std::string>{"transport_storage"}));
  EXPECT_TRUE(all.missing_adsorbents.empty());
  d.emissions.adsorbent.clear();
  EXPECT_EQ(CalculateLifetimeEmissionBasis(d, {}).missing_adsorbents,
            (std::vector<std::string>{"adsorbent[" + std::to_string(deck.ads) + "]"}));
}

// A lifetime run without degradation: with every factor 0 the lifetime NCRC
// is the lifetime cost and the net removal the product.
TEST(LifetimeEmissions, RunWithZeroFactorsGivesTheLifetimeCost) {
  Deck deck;
  BuildDeck(deck);
  Simulation& sim = deck.sim;
  CostEstimator& ce = sim.Data().cost_estimator;
  ce.operating_days_per_year = 1;  // a short year: 1728 cycles of 50 s
  ce.plant_life_years = 2.5;
  SetAll(sim.Data().emissions, deck.ads, 0.0);
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  const double cost = life.kpis.at("cost_per_kg_life");
  ASSERT_GT(cost, 0.0);
  EXPECT_LT(Rel(life.kpis.at("ncrc_life"), cost), 1e-12);
  EXPECT_LT(Rel(life.kpis.at("ncrc_life_undiscounted"), life.kpis.at("cost_per_kg_life_undiscounted")), 1e-12);
  EXPECT_LT(Rel(life.kpis.at(kCO2 + ".ncrc_life"), cost), 1e-12);
  EXPECT_LT(Rel(life.kpis.at("net_removed_kg_life"), life.kpis.at("product_kg") * 2.0), 1e-12);
  EXPECT_LT(Rel(life.kpis.at("net_removal_efficiency_life"), 1.0), 1e-12);
  EXPECT_TRUE(life.emissions.missing.at(kCO2).empty());
  EXPECT_TRUE(life.emissions.excluded.empty());

  // Unset factors: undefined, named.
  sim.Data().emissions = EmissionFactors{};
  sim.Data().emissions.electricity = 0.1;
  const LifetimeResult unset = RunLifetime(sim);
  ASSERT_EQ(unset.status, RunStatus::Completed) << unset.message;
  EXPECT_TRUE(std::isnan(unset.kpis.at("ncrc_life")));
  EXPECT_TRUE(std::isnan(unset.kpis.at("net_removed_kg_life")));
  EXPECT_EQ(unset.emissions.missing.at(kCO2),
            (std::vector<std::string>{"adsorbent[" + std::to_string(deck.ads) + "]"}));
  EXPECT_EQ(unset.emissions.excluded, (std::vector<std::string>{"construction", "transport_storage"}));
}

// ---- KPI lists ---------------------------------------------------------------------------

TEST(Emissions, KpiListsKnowTheNetRemovalKpis) {
  EXPECT_FALSE(IsLifetimeKPIType(KPIType::NET_REMOVAL_EFFICIENCY));
  EXPECT_FALSE(IsLifetimeKPIType(KPIType::NCRC));
  EXPECT_TRUE(IsLifetimeKPIType(KPIType::NCRC_LIFE));
  EXPECT_TRUE(IsLifetimeKPIType(KPIType::NET_REMOVED_KG_LIFE));
  EXPECT_EQ(kKPITypeList[static_cast<int>(KPIType::NCRC)], "Net CO2 removal cost");
  EXPECT_EQ(std::size(kKPITypeList), static_cast<std::size_t>(KPIType::SORBENT_USED_KG_LIFE) + 1);
  ASSERT_NE(FindKPIField("net_removal_efficiency"), nullptr);
  ASSERT_NE(FindKPIField("ncrc"), nullptr);
  EXPECT_EQ(FindKPIField("ncrc_life"), nullptr);  // a lifetime KPI, not a record field
  std::map<std::string, const KpiDefinition*> defs;
  for (const auto& k : KpiDefinitions()) defs[k.key] = &k;
  for (const char* key : {"net_removal_efficiency", "net_removal_rate", "ncrc"}) {
    ASSERT_TRUE(defs.count(key)) << key;
    EXPECT_FALSE(defs[key]->lifetime) << key;
  }
  for (const char* key : {"net_removed_kg_life", "net_removal_efficiency_life", "ncrc_life",
                          "ncrc_life_undiscounted"}) {
    ASSERT_TRUE(defs.count(key)) << key;
    EXPECT_TRUE(defs[key]->lifetime) << key;
  }
  EXPECT_EQ(defs["ncrc"]->better, "lower");
  EXPECT_EQ(defs["net_removal_efficiency"]->better, "higher");
  EXPECT_EQ(defs["ncrc"]->unit, "1/kg");
}

}  // namespace
}  // namespace adsim
