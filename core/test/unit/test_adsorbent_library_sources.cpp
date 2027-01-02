// Builds (and round-trips) the curated library blobs added for roadmap item 10
// from the values printed in their open-access sources. Running these tests
// re-saves the blobs into data/adsorbents/, exactly like the older
// generators in test_adsorbents.cpp; data/adsorbents/library.json carries
// the per-parameter provenance and scripts/docs/gen_adsorbent_library.py checks the
// catalogue against these blobs.
//
// Rules: every number below is transcribed from the cited table/equation (unit
// conversions only: kPa^-1 -> Pa^-1 is x1e-3, bar^-1 -> Pa^-1 is x1e-5,
// MPa^-1 -> Pa^-1 is x1e-6, mmol/g == mol/kg, kJ/mol -> J/mol is x1e3). The only
// computed values are (a) the Toth b0 re-referencing for Low 2023 (exact algebra,
// see ReferenceB0) and (b) heat capacities evaluated from the authors' fitted
// cp(T) correlations at 298.15 K. Quantities a source does not state keep the
// engine default and are marked "not stated in source" in library.json.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/porous_media.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

  const std::filesystem::path kLibDir = std::filesystem::current_path() / ".." / "data" / "adsorbents";

  // Save to data/adsorbents/<key>.json and load it back. `key` is the
  // entry's library key (library.json), never the display name: spaces and
  // parentheses in data file names break the asset-copy build steps of front
  // ends (see cmake/check_data_names.cmake).
  void SaveAndReload(const Adsorbent& a, const std::string& key, Adsorbent& out) {
    std::filesystem::create_directories(kLibDir);
    const auto path = kLibDir / (key + ".json");
    test::SaveAdsorbentToJsonAtomically(a, path);  // other tests read these files concurrently
    LoadAdsorbentFromJSON(path.string(), out);
  }

  void ExpectSameScalars(const Adsorbent& a, const Adsorbent& b) {
    EXPECT_EQ(a.name_, b.name_);
    EXPECT_DOUBLE_EQ(a.solid_density_.Get(), b.solid_density_.Get());
    EXPECT_DOUBLE_EQ(a.heat_capacity_.Get(), b.heat_capacity_.Get());
    EXPECT_DOUBLE_EQ(a.thermal_conductivity_.Get(), b.thermal_conductivity_.Get());
    EXPECT_DOUBLE_EQ(a.ep_.Get(), b.ep_.Get());
  }

  // Low et al. 2023/2024 write b(T) = b0 exp(-dH/(R T)) with an absolute
  // pre-exponential b0. The engine's TOTH_2 writes b(T) = b0' exp(dH0/(R T0)
  // (T0/T - 1)), i.e. b0' is b at T0. Equating both forms for every T gives
  // b0' = b0 exp(dH0/(R T0)) with dH0 = -dH > 0 (exact; no fitting).
  double ReferenceB0(double b0_per_Pa, double dH0, double T0) {
    return b0_per_Pa * std::exp(dH0 / (constants::kIdealGasConstant * T0));
  }

  const std::string CO2 = "CarbonDioxide";
  const std::string N2 = "Nitrogen";
  const std::string H2 = "Hydrogen";
  const std::string CH4 = "Methane";
  const std::string O2 = "Oxygen";
  const std::string WATER = "Water";

  // Water of Low et al. 2023, Table 9 + Eqs. 17-22 (Young-type GAB). The paper
  // prints C, F in kJ/mol and G in kJ/(mol K); Eqs. 18-22 are in J/mol, so the
  // engine takes C_E = 1e3 C, F = 1e3 F, G = 1e3 G. E10 is Eq. 22.
  std::unique_ptr<GabYoungIsotherm> LowWater(double q_m, double C_kJ, double D, double F_kJ, double G_kJ) {
    auto gab = std::make_unique<GabYoungIsotherm>(WATER);
    auto& g = gab->params_[WATER];
    g.q_m = q_m;          // mmol/g == mol/kg
    g.C_E = C_kJ * 1e3;
    g.D = D;
    g.F = F_kJ * 1e3;
    g.G = G_kJ * 1e3;
    g.E10_A = 57220.0;    // Eq. 22
    g.E10_B = -44.38;
    return gab;
  }

}  // namespace

// ---------------------------------------------------------------------------
// Low, Danaci, Azzan, Woodward, Petit (2023) J. Chem. Eng. Data 68, 3499.
// https://doi.org/10.1021/acs.jced.3c00401  (CC BY 4.0)
// CO2: td-Toth, Table 7 (eqs 8-11). N2: SSL, Table 8 (eq 15). Densities and
// porosity: Table 5. cp(T) = a T^-2 + b T - c (eq 7), Table 6.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, LewatitVPOC1065_Low2023) {
  Adsorbent a;
  a.name_ = "Lewatit VP OC 1065 (Low 2023)";
  a.solid_density_ = 744.0;  // Table 5, rho_particle 0.744 g/cm3
  a.ep_ = 0.338;             // Table 5, eps_particle
  {
    const double T = 298.15, ca = -3.23e4, cb = 0.00227, cc = -0.994;  // Table 6 (J K/g, J/(g K2), J/(g K))
    a.heat_capacity_ = 1000.0 * (ca / (T * T) + cb * T - cc);           // eq 7 at 298.15 K -> J/(kg K)
  }
  // thermal conductivity: not stated in the source -> engine default (0.5).

  // CO2 with water: the WADST fit of Young et al., Energy Environ. Sci. 14 (2021)
  // 5377 (Eq. 14, Eqs. 1-4; dry site Table 2, wet site and A Table 4) for
  // Lewatit VP OC 1065, which is also the set of the engine's toth_wadst defaults. Written out so the entry does not move if
  // the defaults ever change. Low's dry td-Toth fit (Table 7: q_inf,0 = 3.00,
  // chi = 0.7, T0 = 298.15 K, b0 = 2.0e-11 kPa^-1, dH = -70.1 kJ/mol,
  // tau0 = 0.431, alpha = 1.4e-10) stays in the entry notes.
  auto wadst = std::make_unique<TothWadstIsotherm>(CO2);
  auto& t = wadst->params_[CO2];
  t.T_0 = 298.15;
  t.q_inf_dry = 4.86;    t.chi_dry = 0.0;  t.b0_dry = 2.85e-21;  t.dH_dry = 117798.0;
  t.tau0_dry = 0.209;    t.alpha_dry = 0.523;
  t.q_inf_wet = 9.035;   t.chi_wet = 0.0;  t.b0_wet = 1.230e-18; t.dH_wet = 203687.0;
  t.tau0_wet = 0.053;    t.alpha_wet = 0.053;
  t.A = 1.532;
  a.adsorption_source_.AddIsotherm({CO2}, std::move(wadst));

  auto ssl = std::make_unique<LangmuirIsotherm>(N2);
  ssl->params_[N2].m1 = 0.315;            // q_inf [mmol/g]
  ssl->params_[N2].b1 = 5.06e-8 * 1e-3;   // b0 = 5.06e-8 kPa^-1
  ssl->params_[N2].q1 = 20.30e3;          // -dH [J/mol]
  a.adsorption_source_.AddIsotherm({N2}, std::move(ssl));

  // Water, Table 9 (Lewatit column).
  a.adsorption_source_.AddIsotherm({WATER}, LowWater(3.23, 46.83, 0.02446, 53.31, -0.03268));

  a.adsorption_source_.heat_of_adsorption_[CO2] = 70.1e3;   // Table 7 (td-Toth -dH)
  a.adsorption_source_.heat_of_adsorption_[N2] = 20.30e3;   // Table 8 (SSL -dH)
  a.adsorption_source_.heat_of_adsorption_[WATER] = 49.0e3; // Table 10, -dH0,H2O

  // Oxidative degradation: Snackers et al., RSC Sustainability (2026), doi:10.1039/d6su00583g, Table 1
  // (fitted to the data of Yu et al., 50-120 C, 12 and 21 % O2, dry): dc_amine/dt = -k_ox(T) c_amine
  // p_O2/p_O2,0 with k_ox = A exp(-E_A/(R T)), E_A = 61.5 kJ/mol, A = 1364.97 1/s, p_O2,0 = 0.21 x 1.01325 bar.
  // The engine rate is A' exp(-E_A/(R T)) p_O2[bar] with A' = A / p_O2,0. The activity scales the CO2 capacity
  // (the paper scales the CO2 maximum capacity by c_amine/c_amine,0; water is unchanged).
  {
    DegradationMechanism& m = a.degradation_.Add("Oxidative", CO2);
    m.basis_ = RateBasis::PartialPressure;
    auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());
    r->pre_exp_factor_.SetExpr("1364.97 / (0.21 * 1.01325)");
    r->activation_energy_ = 61500.0;
    r->order_[O2] = 1.0;
    m.activity_order_ = 1.0;
    a.degradation_.EvaluateExpressions(EvalContext{});
  }

  Adsorbent b;
  SaveAndReload(a, "lewatit_vp_oc_1065_low2023", b);
  ExpectSameScalars(a, b);
  ASSERT_EQ(b.degradation_.mechanisms_.size(), 1u);
  EXPECT_EQ(b.degradation_.mechanisms_[0].target_, CO2);
  // CO2 is the Young et al. WADST fit, water the Table 9 GAB: both survive the round trip.
  auto* iso = dynamic_cast<TothWadstIsotherm*>(b.adsorption_source_.GetIsotherm(CO2).get());
  ASSERT_NE(iso, nullptr);
  EXPECT_DOUBLE_EQ(iso->params_.at(CO2).b0_dry.Get(), 2.85e-21);
  auto* gab = dynamic_cast<GabYoungIsotherm*>(b.adsorption_source_.GetIsotherm(WATER).get());
  ASSERT_NE(gab, nullptr);
  EXPECT_DOUBLE_EQ(gab->params_.at(WATER).C_E.Get(), 46830.0);
  EXPECT_DOUBLE_EQ(gab->params_.at(WATER).G.Get(), -32.68);
  EXPECT_NEAR(a.heat_capacity_.Get(), 1307.44, 0.01);
}

TEST(AdsorbentLibrarySources, PuroliteA110_Low2023) {
  Adsorbent a;
  a.name_ = "Purolite A110 (Low 2023)";
  a.solid_density_ = 663.0;  // Table 5, rho_particle 0.663 g/cm3
  a.ep_ = 0.422;             // Table 5, eps_particle
  {
    const double T = 298.15, ca = -5.86e4, cb = 0.000994, cc = -1.69;  // Table 6
    a.heat_capacity_ = 1000.0 * (ca / (T * T) + cb * T - cc);          // eq 7 at 298.15 K
  }

  auto toth = std::make_unique<Toth2Isotherm>(CO2);
  auto& t = toth->params_[CO2];
  t.q_sat = 3.74;
  t.x = 0.3;
  t.T_0 = 298.15;
  t.dH0 = 70.1e3;
  t.b0 = ReferenceB0(3.4e-11 * 1e-3, 70.1e3, 298.15);  // b0 = 3.4e-11 kPa^-1
  t.w0 = 0.401;
  t.alpha = 1.43e-4;
  a.adsorption_source_.AddIsotherm({CO2}, std::move(toth));

  auto ssl = std::make_unique<LangmuirIsotherm>(N2);
  ssl->params_[N2].m1 = 0.0419;
  ssl->params_[N2].b1 = 75.6e-8 * 1e-3;   // b0 = 75.6e-8 kPa^-1
  ssl->params_[N2].q1 = 18.65e3;
  a.adsorption_source_.AddIsotherm({N2}, std::move(ssl));

  // Water, Table 9 (Purolite column). No humid CO2 source exists: CO2 stays dry.
  a.adsorption_source_.AddIsotherm({WATER}, LowWater(7.75, 45.79, 0.02441, 52.52, -0.03108));

  a.adsorption_source_.heat_of_adsorption_[CO2] = 70.1e3;
  a.adsorption_source_.heat_of_adsorption_[N2] = 18.65e3;
  a.adsorption_source_.heat_of_adsorption_[WATER] = 50.0e3;  // Table 10, -dH0,H2O

  Adsorbent b;
  SaveAndReload(a, "purolite_a110_low2023", b);
  ExpectSameScalars(a, b);
  EXPECT_NEAR(a.heat_capacity_.Get(), 1327.14, 0.01);
}

// ---------------------------------------------------------------------------
// Grossmann, Saenz-Cavazos, Ferru, Williams, Mazzotti (2025) Ind. Eng. Chem.
// Res. 64, 7165. https://doi.org/10.1021/acs.iecr.4c04581  (CC BY 4.0)
// Water: GAB in relative humidity, Table 5 + Eq. 12 (temperature independent).
// CO2: CATSO (Collaborative Adsorption Toth with Site Obstruction), Eqs. 14-18:
// the dry site of Table 4 (Toth, T0 = 308 K) and the wet site and water terms
// of Table 6 (CATSO column, T0 = 298.15 K). The kind toth_catso keeps both
// reference temperatures and the paper's b0 (the affinity at T0), so every
// value is stored as printed, with kPa^-1 -> 1/Pa.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, TriamineGraftedAlumina_Grossmann2025) {
  Adsorbent a;
  a.name_ = "Triamine-Grafted Alumina (Grossmann 2025)";
  // density, cp, conductivity, particle voidage: not stated in the source
  // (characterised in its ref 34) -> engine defaults.

  auto catso = std::make_unique<TothCatsoIsotherm>(CO2);
  auto& t = catso->params_[CO2];
  // Dry site, Table 4.
  t.T_0_dry = 308.0;                                    // T0 [K]
  t.q_s0_dry = 1.17;                                    // q_s,0 [mmol/g]
  t.chi_dry = 0.49;                                     // chi
  t.b0_dry = 2.96e3 * 1e-3;                             // b0 = 2.96e3 kPa^-1 at T0 -> 1/Pa
  t.dH_dry = 77.8e3;                                    // -dH [J/mol]
  t.t0_dry = 0.25;                                      // t0
  t.alpha_dry = 0.19;                                   // alpha
  // Wet site, Table 6 (CATSO column), T0 = 298.15 K (Section 2.3.4).
  t.T_0_wet = 298.15;
  t.q_s0_wet = 0.60;                                    // q_s,0,wet [mmol/g]
  t.chi_wet = 0.2;
  t.b0_wet = 40.0 * 1e-3;                               // 40 kPa^-1 -> 1/Pa
  t.dH_wet = 0.0;
  t.t0_wet = 1.0;
  t.alpha_wet = 6.2;
  // Water terms, Table 6 (Eqs. 15-18): b_H2O and K multiply the relative
  // humidity; S = 20 is chosen by the authors.
  t.b_H2O = 0.064;
  t.K = 2.28;
  t.x_m = 0.43;
  t.S = 20.0;
  a.adsorption_source_.AddIsotherm({CO2}, std::move(catso));

  // Water: GAB, Table 5 (q_m = 3.51 mmol/g, c = 2.73, k_G = 0.867), Eq. 12.
  auto gab = std::make_unique<GabIsotherm>(WATER);
  auto& g = gab->params_[WATER];
  g.q_m0 = 3.51; g.dH_m = 0.0;
  g.C0 = 2.73;   g.dH_C = 0.0;
  g.K0 = 0.867;  g.dH_K = 0.0;
  a.adsorption_source_.AddIsotherm({WATER}, std::move(gab));

  a.adsorption_source_.heat_of_adsorption_[CO2] = 77.8e3;   // Table 4
  a.adsorption_source_.heat_of_adsorption_[WATER] = 45.0e3; // Section 3.2.2, p. 7170

  Adsorbent b;
  SaveAndReload(a, "triamine_alumina_grossmann2025", b);
  ExpectSameScalars(a, b);
}

// ---------------------------------------------------------------------------
// Santos, Sousa, Relvas, Mendes (2026) Ind. Eng. Chem. Res. 65, 17315.
// https://doi.org/10.1021/acs.iecr.6c00750  (CC BY 4.0)
// Water: Toth-Aranovich-Donohue, Table 6 + Eqs. 2-4. Hydrogen: Langmuir, Table 5
// + Eqs. 1 and 3, b1 = b1_0 exp(Q1/(R T0) (T0/T - 1)) with T0 = 273.15 K. Bulk
// density: SI Table S3; bed porosity (assumed by the authors): text of Eq. 20.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, ActivatedAlumina_Santos2026) {
  Adsorbent a;
  a.name_ = "Activated Alumina (Santos 2026)";
  a.solid_density_ = 1315.7;  // 789.43 / (1 - 0.4)
  // cp, conductivity, particle voidage: not stated in the source -> engine defaults.

  auto water = std::make_unique<TothAdIsotherm>(WATER);
  auto& w = water->params_[WATER];
  w.q_m = 13.5;
  w.T_0 = 273.15;
  w.b2_0 = 3262.0 * 1e-5;  // bar^-1 -> 1/Pa
  w.Q2 = 46.17e3;
  w.f0 = 0.286;
  w.alpha = 0.0073;
  w.b3_0 = 7.1 * 1e-5;     // bar^-1 -> 1/Pa
  w.Q3 = 41.37e3;
  w.n = 23.6;
  a.adsorption_source_.AddIsotherm({WATER}, std::move(water));

  auto h2 = std::make_unique<LangmuirIsotherm>(H2);
  h2->params_[H2].m1 = 0.057;
  h2->params_[H2].b1 = 0.1178e-5 * std::exp(-17.26e3 / (constants::kIdealGasConstant * 273.15));
  h2->params_[H2].q1 = 17.26e3;
  a.adsorption_source_.AddIsotherm({H2}, std::move(h2));

  a.adsorption_source_.heat_of_adsorption_[WATER] = 46.17e3;  // Table 6, Q2
  a.adsorption_source_.heat_of_adsorption_[H2] = 17.26e3;     // Table 5, Q1

  Adsorbent b;
  SaveAndReload(a, "activated_alumina_santos2026", b);
  ExpectSameScalars(a, b);

  // The Conclusion gives 0.02 mol/kg of H2 at 8 bar, and SI Table S4 the water
  // loadings of breakthrough runs at 28.5 C: 5.41 (50 % RH) and 9.50 mol/kg (80 %).
  const auto q = [&](const std::string& c, double T, double p) {
    return EvalIsotherm(b.adsorption_source_.GetIsotherm(c).get(), c, T, p, 1.0);
  };
  EXPECT_NEAR(q(H2, 293.15, 8e5), 0.0205, 1e-4);
  const double p_sat = SaturationPressure(WATER, 301.65);
  EXPECT_NEAR(q(WATER, 301.65, 0.5 * p_sat), 5.41, 0.21);  // the RMSE of the fit
  EXPECT_NEAR(q(WATER, 301.65, 0.8 * p_sat), 9.50, 0.21);
}

// A library adsorbent with a Water isotherm, loaded into a deck without Water,
// must not leave an empty isotherm object of the water kind behind (it broke
// the deck -> script round trip). Initialise removes the stale component.
TEST(AdsorbentLibrarySources, StaleWaterIsothermLeavesNoEmptyIsothermObject) {
  Adsorbent a;
  LoadAdsorbentFromJSON((kLibDir / "lewatit_vp_oc_1065_low2023.json").string(), a);
  Fluid fluid;
  fluid.components_ = {N2, CO2};
  a.adsorption_source_.Initialise(fluid);
  const auto path = std::filesystem::temp_directory_path() / "adsim_stale_water_isotherm.json";
  test::SaveAdsorbentToJsonAtomically(a, path);
  std::string text;
  {
    std::ifstream ifs(path);  // closed before the file is removed (Windows refuses otherwise)
    text.assign(std::istreambuf_iterator<char>(ifs), std::istreambuf_iterator<char>());
  }
  std::filesystem::remove(path);
  EXPECT_EQ(text.find("GabYoungIsotherm"), std::string::npos);
  EXPECT_NE(text.find("TothWadstIsotherm"), std::string::npos);
  EXPECT_NE(text.find("LangmuirIsotherm"), std::string::npos);
}

// The humid library entries reproduce the numbers worked independently from the
// printed equations (Python, R = 8.314462618): the CATSO isotherm of Grossmann
// (Tables 4 and 6) dry and at 10 and 50 % relative humidity, the GAB at the
// monolayer point, and the Young-type GAB of Low Table 9 at 50 % relative humidity.
TEST(AdsorbentLibrarySources, HumidEntriesReproduceTheirPaperNumbers) {
  const auto load = [](const char* key) {
    Adsorbent a;
    LoadAdsorbentFromJSON((kLibDir / (std::string(key) + ".json")).string(), a);
    return a;
  };
  // Relative pressure x with p_sat = 1 Pa: the GAB kinds take P yi / p_sat.
  const auto gab_x = [](Adsorbent& a, double T, double x) {
    double q = 0.0;
    auto* iso = a.adsorption_source_.GetIsotherm(WATER).get();
    if (auto* g = dynamic_cast<GabIsotherm*>(iso)) IsothermFunction::Gab(q, T, x, 1.0, 1.0, g->params_.at(WATER));
    else IsothermFunction::GabYoung(q, T, x, 1.0, 1.0, dynamic_cast<GabYoungIsotherm*>(iso)->params_.at(WATER));
    return q;
  };
  const auto catso = [](Adsorbent& a, double T, double p, double x_w) {
    double q = 0.0;
    auto* c = dynamic_cast<TothCatsoIsotherm*>(a.adsorption_source_.GetIsotherm(CO2).get());
    IsothermFunction::TothCatso(q, T, p, 1.0, x_w, c->params_.at(CO2));
    return q;
  };

  // CATSO hand values (Eqs. 14-18 at 40.5 Pa, 298.15 K; test_catso_isotherm.cpp)
  // and SI Table S1 (measured at 400 ppm, 298 K: dry 0.48, 10 % RH 0.47, 50 % RH 0.74).
  Adsorbent g = load("triamine_alumina_grossmann2025");
  const double q_dry = catso(g, 298.15, 40.5, 0.0);
  const double q_10 = catso(g, 298.15, 40.5, 0.1);
  const double q_50 = catso(g, 298.15, 40.5, 0.5);
  const double q_m = 3.51, x_mono = 0.43;
  const double q_gab43 = gab_x(g, 298.15, x_mono);
  std::printf("[humid library] Grossmann CATSO 298.15 K, 40.5 Pa: dry %.4f, RH 0.1 %.4f, RH 0.5 %.4f mol/kg "
              "(Table S1: 0.48, 0.47, 0.74)\n", q_dry, q_10, q_50);
  std::printf("[humid library] Grossmann GAB x = 0.43: %.4f mol/kg = %.4f q_m (reference 0.986)\n", q_gab43, q_gab43 / q_m);
  EXPECT_NEAR(q_dry, 0.485530165716744, 1e-9);
  EXPECT_NEAR(q_10, 0.471321528822458, 1e-9);
  EXPECT_NEAR(q_50, 0.72898942067752, 1e-9);
  EXPECT_LT(q_10, q_dry);  // the dip at 10 % RH that WADST cannot show (Section 3.4)
  EXPECT_NEAR(q_gab43 / q_m, 0.986, 5e-4);

  Adsorbent lew = load("lewatit_vp_oc_1065_low2023");
  Adsorbent pur = load("purolite_a110_low2023");
  const double q_lew = gab_x(lew, 298.15, 0.5), q_pur = gab_x(pur, 298.15, 0.5);
  std::printf("[humid library] Lewatit gab_young 298.15 K, RH 0.5: %.4f mol/kg (reference 3.124)\n", q_lew);
  std::printf("[humid library] Purolite gab_young 298.15 K, RH 0.5: %.4f mol/kg (reference 5.005)\n", q_pur);
  EXPECT_NEAR(q_lew, 3.124, 5e-4);
  EXPECT_NEAR(q_pur, 5.005, 5e-4);
}

// ---------------------------------------------------------------------------
// Nguyen, Shimizu, Rajendran (2024) Ind. Eng. Chem. Res. 63, 3265-3281.
// https://doi.org/10.1021/acs.iecr.3c04266 (ChemRxiv preprint
// doi:10.26434/chemrxiv-2023-f3rzv). Structured CALF-20 (80 wt% crystals,
// 20 wt% binder), loadings per kg of sorbent.
// Water: the Cubic-Langmuir (type V) adsorption branch, preprint Table 2 (the
// same set as T. T. T. Nguyen, PhD thesis, U. Alberta 2021, Table 3.1).
// CO2: the dual-site Langmuir of the SI, Table S2 (the same as Nguyen et al.,
// Chem. Eng. J. 442 (2022) 136263), with the per-site water factors of the
// preprint (lambda1 0.0066, lambda2 2.483, lambda3 3.55). N2: as in the
// calf_20_nguyen2022 entry (equal-energy sites on the CO2 capacities), in the
// same extended isotherm. Energies: dU [kJ/mol] -> J/mol x1e3, engine q = -dU.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, CALF20Humid_Nguyen2024) {
  Adsorbent a;
  a.name_ = "CALF-20 (structured, with water)";
  a.solid_density_ = 570.0;      // as calf_20_nguyen2023 (Nguyen 2023 Table 1, measured)
  a.heat_capacity_ = 1350.0;     // as calf_20_nguyen2023 (Nguyen 2023 Table 1, fitted)
  a.thermal_conductivity_ = 0.63;
  a.ep_ = 0.35;                  // as calf_20_nguyen2023 (Nguyen 2023 Table 1, assumed)

  auto dsl = std::make_unique<ExtendedDualSiteLangmuirIsotherm_Concentration>(CO2);
  auto& c = dsl->params_[CO2];
  c.m1 = 2.387; c.b1 = 5.519e-7; c.q1 = 35.06e3;   // SI Table S2: q_sb, b0, -dU_b
  c.m2 = 3.271; c.b2 = 5.187e-8; c.q2 = 28.95e3;   // SI Table S2: q_sd, d0, -dU_d
  c.lambda1 = 0.0066; c.lambda2 = 2.483; c.lambda3 = 3.55;  // preprint, per-site water factors
  auto& n = dsl->params_[N2];
  n.m1 = 2.387; n.b1 = 8.139e-7; n.q1 = 17.96e3;   // calf_20_nguyen2022 entry
  n.m2 = 3.271; n.b2 = 8.139e-7; n.q2 = 17.96e3;
  a.adsorption_source_.AddIsotherm({CO2, N2}, std::move(dsl));

  auto cubic = std::make_unique<CubicLangmuirIsotherm>(WATER);
  auto& w = cubic->params_[WATER];
  w.q_sb = 1.629; w.b0_1 = -2.685e-17; w.b0_2 = 1.158e-16; w.b0_3 = 5.374e-17; w.dU1 = -97.99e3;
  w.q_sd = 5.781; w.d0 = 8.773e-12; w.dU2 = -64.72e3;
  a.adsorption_source_.AddIsotherm({WATER}, std::move(cubic));

  a.adsorption_source_.heat_of_adsorption_[CO2] = 38.0e3;  // as calf_20_nguyen2023
  a.adsorption_source_.heat_of_adsorption_[N2] = 15.0e3;   // as calf_20_nguyen2023
  // Water: the source prints no heat. The isosteric heat of the Cubic-Langmuir
  // set varies strongly with loading (negative below about 8 % RH, where the
  // anti-Langmuir start dominates, up to 87 kJ/mol near 45 % RH at 22 C), so
  // the entry stores its loading-weighted mean from 0 to saturation at 22 C,
  // (1/q_sat) integral of q_st dq (midpoint rule in RH, 2000 steps), rounded to
  // 0.1 kJ/mol: the integral heat of the whole uptake.
  {
    CubicLangmuirIsotherm probe(WATER);
    probe.params_[WATER] = w;
    const double T = 295.15, ps = SaturationPressure(WATER, T);
    const int n = 2000;
    double sum = 0.0, q_prev = 0.0;
    for (int i = 1; i <= n; ++i) {
      const double q = EvalIsotherm(&probe, WATER, T, ps * i / n, 1.0);
      sum += IsostericHeat(&probe, WATER, T, ps * (i - 0.5) / n, 1.0) * (q - q_prev);
      q_prev = q;
    }
    const double mean = sum / q_prev;
    a.adsorption_source_.heat_of_adsorption_[WATER] = std::round(mean / 100.0) * 100.0;
    std::printf("[humid library] CALF-20 water mean q_st (22 C, 0-100 %% RH): %.1f J/mol\n", mean);
    EXPECT_NEAR(mean, 54.2e3, 0.5e3);
  }

  // The desorption branch of the water hysteresis loop, preprint Table 2
  // (the energies are those of the adsorption branch). A step uses it when its
  // isotherm_branch is desorption.
  {
    auto& des = a.adsorption_source_.desorption_params_[WATER];
    des["q_sb"] = 0.731; des["b0_1"] = -5.405e-17; des["b0_2"] = 1.825e-16;
    des["b0_3"] = 7.311e-16; des["q_sd"] = 8.940; des["d0"] = 7.879e-12;
  }

  Adsorbent b;
  SaveAndReload(a, "calf_20_nguyen2024_humid", b);
  ExpectSameScalars(a, b);
  auto* iso = dynamic_cast<ExtendedDualSiteLangmuirIsotherm_Concentration*>(b.adsorption_source_.GetIsotherm(CO2).get());
  ASSERT_NE(iso, nullptr);
  EXPECT_DOUBLE_EQ(iso->params_.at(CO2).lambda2.Get(), 2.483);
  EXPECT_DOUBLE_EQ(iso->params_.at(N2).lambda1.Get(), 0.0);
  auto* wb = dynamic_cast<CubicLangmuirIsotherm*>(b.adsorption_source_.GetIsotherm(WATER).get());
  ASSERT_NE(wb, nullptr);
  EXPECT_DOUBLE_EQ(wb->params_.at(WATER).b0_1.Get(), -2.685e-17);
  EXPECT_DOUBLE_EQ(wb->params_.at(WATER).dU2.Get(), -64720.0);
  ASSERT_EQ(b.adsorption_source_.desorption_params_.count(WATER), 1u);
  EXPECT_DOUBLE_EQ(b.adsorption_source_.desorption_params_.at(WATER).at("q_sd").Get(), 8.940);
}

// ---------------------------------------------------------------------------
// Krishnamurthy, Blom, Ferrari, Brandani (2020) Adsorption 26, 711.
// https://doi.org/10.1007/s10450-019-00162-x  (CC BY 4.0)
// CO2/N2 dual-site Langmuir (eq 1, b0 in kPa^-1), Table 1; saturation
// capacities shared "for thermodynamic consistency" -> extended (competitive)
// DSL. Particle porosity: Table 2.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, CPO27Ni_Krishnamurthy2020) {
  Adsorbent a;
  a.name_ = "CPO-27-Ni (Krishnamurthy 2020)";
  a.ep_ = 0.383;  // Table 2, porosity (mercury intrusion)

  auto dsl = std::make_unique<ExtendedDualSiteLangmuirIsotherm>(CO2);
  auto& c = dsl->params_[CO2];
  c.m1 = 7.02;  c.b1 = 1.5e-8 * 1e-3;  c.q1 = 39.9e3;
  c.m2 = 6.95;  c.b2 = 9e-8 * 1e-3;    c.q2 = 23.6e3;
  auto& n = dsl->params_[N2];
  n.m1 = 7.02;  n.b1 = 8.3e-7 * 1e-3;  n.q1 = 17.3e3;
  n.m2 = 6.95;  n.b2 = 8.3e-7 * 1e-3;  n.q2 = 17.3e3;
  a.adsorption_source_.AddIsotherm({CO2, N2}, std::move(dsl));
  // Section 4: "the heat of adsorption of CO2 and N2 are found to be -39.7
  // and -17.3 kJ/mol".
  a.adsorption_source_.heat_of_adsorption_[CO2] = 39.7e3;
  a.adsorption_source_.heat_of_adsorption_[N2] = 17.3e3;

  Adsorbent b;
  SaveAndReload(a, "cpo_27_ni_krishnamurthy2020", b);
  ExpectSameScalars(a, b);
  // Table 1 lists the Henry constant at 303 K: 80.5 mol/(kg bar) for CO2.
  const double R = constants::kIdealGasConstant, T = 303.0;
  const double henry = (7.02 * 1.5e-8 * std::exp(39.9e3 / (R * T)) + 6.95 * 9e-8 * std::exp(23.6e3 / (R * T))) * 100.0;
  EXPECT_NEAR(henry, 80.5, 1.0);
}

// ---------------------------------------------------------------------------
// Azzan, Danaci, Petit, Pini (2023) J. Chem. Eng. Data 68, 3512.
// https://doi.org/10.1021/acs.jced.3c00504  (CC BY 4.0)
// Single-site Langmuir for absolute adsorption (eq 12, p in bar), Table 8;
// n_s,b is shared by CO2/N2/H2 of a material "for thermodynamic consistency"
// -> extended (competitive) SSL. For H-Y the published N2 parameters do not
// reproduce the paper's own tabulated N2 data (SI Table S3: ~10x higher
// loadings), so N2 is left out of that entry rather than "corrected".
// ---------------------------------------------------------------------------
namespace {
  struct SslRow { const char* comp; double b0_1e7_per_bar; double dU_kJ; };
  void BuildAzzan(const char* name, const std::string& key, double ns, const std::vector<SslRow>& rows) {
    Adsorbent a;
    a.name_ = name;
    // particle density, cp, conductivity, voidage, particle size: not stated
    // (powder samples) -> engine defaults.
    auto ssl = std::make_unique<ExtendedLangmuirIsotherm>(rows[0].comp);
    for (const auto& r : rows) {
      auto& p = ssl->params_[r.comp];
      p.m1 = ns;
      p.b1 = r.b0_1e7_per_bar * 1e-7 * 1e-5;  // (x1e-7) bar^-1 -> Pa^-1
      p.q1 = r.dU_kJ * 1e3;                   // -dU_b [J/mol]
    }
    std::vector<std::string> comps;
    for (const auto& r : rows) comps.emplace_back(r.comp);
    a.adsorption_source_.AddIsotherm(comps, std::move(ssl));
    for (const auto& r : rows) a.adsorption_source_.heat_of_adsorption_[r.comp] = r.dU_kJ * 1e3;
    Adsorbent b;
    SaveAndReload(a, key, b);
    ExpectSameScalars(a, b);
    for (const auto& r : rows) {
      auto* iso = dynamic_cast<ExtendedLangmuirIsotherm*>(b.adsorption_source_.GetIsotherm(r.comp).get());
      ASSERT_NE(iso, nullptr) << r.comp;
      EXPECT_DOUBLE_EQ(iso->params_.at(r.comp).m1.Get(), ns);
    }
  }
}  // namespace

TEST(AdsorbentLibrarySources, ZeoliteHY_Azzan2023) {
  // Table 8 also lists N2 (b0 = 193.42e-7 bar^-1, -dU_b = 11.35 kJ/mol); omitted, see above.
  BuildAzzan("Zeolite H-Y (Azzan 2023)", "zeolite_h_y_azzan2023", 5.86, {{"CarbonDioxide", 370.44, 23.31}, {"Hydrogen", 1406.86, 8.96}});
}
TEST(AdsorbentLibrarySources, ZeoliteNaY_Azzan2023) {
  BuildAzzan("Zeolite Na-Y (Azzan 2023)", "zeolite_na_y_azzan2023", 7.03,
             {{"CarbonDioxide", 102.10, 33.21}, {"Nitrogen", 1347.59, 13.44}, {"Hydrogen", 1035.24, 10.79}});
}
TEST(AdsorbentLibrarySources, ZeoliteNaTMAY_Azzan2023) {
  BuildAzzan("Zeolite NaTMA-Y (Azzan 2023)", "zeolite_natma_y_azzan2023", 6.91,
             {{"CarbonDioxide", 88.59, 31.98}, {"Nitrogen", 2078.48, 12.00}, {"Hydrogen", 744.94, 11.16}});
}

// ---------------------------------------------------------------------------
// Low, Danaci, Azzan, Jiayi, Yong, Itskou, Petit (2024) Energy Fuels 38, 11947.
// https://doi.org/10.1021/acs.energyfuels.4c01368  (CC BY 4.0)
// CO2 DSL (eqs 7-9, P in bar), N2 SSL, Table 1. Fitted separately (no shared
// saturation capacity) -> non-competitive DSL + SSL. Pellet densities and
// porosity: Table 5. cp = a (T+273.15)^-2 + b (T+273.15) - c (eq 6, T in C).
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, TIFSIX3Ni_Low2024) {
  Adsorbent a;
  a.name_ = "TIFSIX-3-Ni (Low 2024)";
  a.solid_density_ = 810.0;  // Table 5, rho_pellet 0.81 g/cm3 (binderless pellet)
  a.ep_ = 0.36;              // Table 5, eps_pellet
  {
    const double Tk = 25.0 + 273.15, ca = 1.077e5, cb = 5.65e-3, cc = 1.773;  // Section 3.1 (eq 6)
    a.heat_capacity_ = 1000.0 * (ca / (Tk * Tk) + cb * Tk - cc);               // at 25 C -> J/(kg K)
  }

  auto dsl = std::make_unique<DualSiteLangmuirIsotherm>(CO2);
  auto& c = dsl->params_[CO2];
  c.m1 = 0.38737;  c.b1 = 3.4932e-5 * 1e-5;  c.q1 = 29.256e3;
  c.m2 = 1.8730;   c.b2 = 1.2200e-7 * 1e-5;  c.q2 = 59.798e3;
  a.adsorption_source_.AddIsotherm({CO2}, std::move(dsl));

  auto ssl = std::make_unique<LangmuirIsotherm>(N2);
  ssl->params_[N2].m1 = 1.7934;
  ssl->params_[N2].b1 = 1.9277e-5 * 1e-5;
  ssl->params_[N2].q1 = 21.175e3;
  a.adsorption_source_.AddIsotherm({N2}, std::move(ssl));
  // CO2: only site energies + a graphical isosteric heat (Fig. 5) -> unset.
  a.adsorption_source_.heat_of_adsorption_[N2] = 21.175e3;  // SSL -dU, Table 1

  Adsorbent b;
  SaveAndReload(a, "tifsix_3_ni_low2024", b);
  ExpectSameScalars(a, b);
  EXPECT_NEAR(a.heat_capacity_.Get(), 1123.11, 0.01);
  // Section 3.2.1: 1.11 mmol/g at 0.4 mbar and 25 C.
  const double R = constants::kIdealGasConstant, T = 298.15, P = 40.0;
  const double b1 = 3.4932e-10 * std::exp(29.256e3 / (R * T)), b2 = 1.22e-12 * std::exp(59.798e3 / (R * T));
  EXPECT_NEAR(0.38737 * b1 * P / (1 + b1 * P) + 1.873 * b2 * P / (1 + b2 * P), 1.11, 0.02);
}

// ---------------------------------------------------------------------------
// Zhang, Liu, Zhou, Li, Wei, Song (2021) ACS Omega 6, 6914.
// https://doi.org/10.1021/acsomega.0c06148  (CC BY-NC-ND 4.0)
// Sips fits at 308 K (eq 2: q = qm (bp)^(1/n) / (1 + (bp)^(1/n)), b in MPa^-1),
// Table 1. The source fits each temperature separately, so the entry is the
// 308 K fit (no temperature dependence). Isosteric heats: Section 2.2.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, CMS3KT_Zhang2021) {
  Adsorbent a;
  a.name_ = "CMS-3KT (Zhang 2021)";
  auto sips = std::make_unique<SipsIsotherm>(CH4);
  auto set = [&](const std::string& comp, double qm, double b_perMPa, double n) {
    auto& p = sips->params_[comp];
    p.q_sat = qm;
    p.b = b_perMPa * 1e-6;
    p.v = n;
  };
  set(CH4, 3.73, 1.26, 1.37);
  set(O2, 2.25, 1.74, 1.03);
  set(N2, 1.63, 1.59, 1.01);
  a.adsorption_source_.AddIsotherm({CH4, O2, N2}, std::move(sips));
  a.adsorption_source_.heat_of_adsorption_[CH4] = 20.6e3;
  a.adsorption_source_.heat_of_adsorption_[O2] = 18.1e3;
  a.adsorption_source_.heat_of_adsorption_[N2] = 19.1e3;

  Adsorbent b;
  SaveAndReload(a, "cms_3kt_zhang2021", b);
  ExpectSameScalars(a, b);
}

// ---------------------------------------------------------------------------
// Henrotin, Heymans, Duprez, Mouchaham, Serre, Wong, Robinson, Mulrooney,
// Casaban, De Weireld (2024) Carbon Capture Science & Technology 12, 100224.
// https://doi.org/10.1016/j.ccst.2024.100224  (CC BY-NC-ND 4.0)
// MIL-160(Al) pellets (MOF Technologies). SI Table S1: single-site Langmuir
// q = q_s b0 exp(dH/(R T)) p / (1 + b0 exp(dH/(R T)) p), b0 in bar^-1, fitted
// separately for CO2 and N2 (no shared q_s); mixtures by IAST (Section 3.1,
// which the authors check against breakthrough loadings). Pellet density:
// Table 2.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, MIL160Al_Henrotin2024) {
  Adsorbent a;
  a.name_ = "MIL-160(Al) (Henrotin 2024)";
  a.solid_density_ = 554.65;  // Table 2, pellet density 554.65 kg/m3
  // Heat capacity and particle voidage: not stated in Henrotin 2024. The
  // values of MIL-160(Al) in Ferre et al. (2026), Table 2 (entry
  // mil_160_al_ferre2026), as in the Henrotin 2024 example decks.
  // Thermal conductivity: not stated -> engine default.
  a.heat_capacity_ = 1070.0;  // J/(kg K)
  a.ep_ = 0.35;
  a.adsorption_source_.mixing_rule_ = MixingRule::IAST;

  // One Langmuir object holds the parameters of both components (the engine
  // keeps one isotherm object per kind); IAST combines the pure isotherms.
  auto langmuir = std::make_unique<LangmuirIsotherm>(CO2);
  langmuir->params_[CO2].m1 = 6.17;              // q_s [mmol/g]
  langmuir->params_[CO2].b1 = 7.40e-6 * 1e-5;    // b0 [1/bar] -> [1/Pa]
  langmuir->params_[CO2].q1 = 30.24e3;           // dH [J/mol]
  langmuir->params_[N2].m1 = 4.71;
  langmuir->params_[N2].b1 = 2.73e-5 * 1e-5;
  langmuir->params_[N2].q1 = 18.63e3;
  a.adsorption_source_.AddIsotherm({CO2, N2}, std::move(langmuir));

  // CO2: Table 3 ("CO2 heat of adsorption", 30.49 kJ/mol). N2: no single
  // value is printed; the Langmuir dH of Table S1 is the isosteric heat of
  // the single-site fit.
  a.adsorption_source_.heat_of_adsorption_[CO2] = 30.49e3;
  a.adsorption_source_.heat_of_adsorption_[N2] = 18.63e3;

  Adsorbent b;
  SaveAndReload(a, "mil_160_al_henrotin2024", b);
  ExpectSameScalars(a, b);
  EXPECT_EQ(b.adsorption_source_.mixing_rule_, MixingRule::IAST);
  // Both components keep their own parameters in the one Langmuir object.
  for (const auto& [comp, m1] : {std::pair{CO2, 6.17}, std::pair{N2, 4.71}}) {
    const auto* iso = dynamic_cast<const LangmuirIsotherm*>(b.adsorption_source_.FindIsotherm(comp));
    ASSERT_NE(iso, nullptr) << comp;
    EXPECT_DOUBLE_EQ(iso->params_.at(comp).m1.Get(), m1) << comp;
  }

  // Section 3.2 quotes the N2 affinity of MIL-160(Al) at 20 C: 0.057 1/bar.
  const double R = constants::kIdealGasConstant;
  EXPECT_NEAR(2.73e-5 * std::exp(18.63e3 / (R * 293.15)), 0.057, 0.001);
}

// ---------------------------------------------------------------------------
// Marcinek, Moeller, Guderian, Bathen (2021) Adsorption 27, 1149-1173.
// https://doi.org/10.1007/s10450-021-00320-0  (CC BY 4.0)
// Carbon molecular sieve Shirasagi MSC CT-350. Table 1: temperature-dependent
// Sips (eqs 8-11), w_s = w_s0 exp[chi (1 - T/T0)],
// b = b0 exp[Q/(R T0) (T0/T - 1)], 1/n = 1/n0 + alpha (1 - T0/T).
// The first two are the Sips 2 forms exactly; the engine writes the exponent
// with (T/T_ref - 1), so the two agree at T0 and differ slightly away from it.
// T0 is not printed: 293.15 K, the only value that reproduces SI Tables 18-19.
// ---------------------------------------------------------------------------
TEST(AdsorbentLibrarySources, CMSCT350_Marcinek2021) {
  const double R = constants::kIdealGasConstant, T0 = 293.15;
  Adsorbent a;
  a.name_ = "MSC CT-350 (Marcinek 2021)";
  a.solid_density_ = 1195.0;  // bulk 712.005 g/l (SI Table 17) / (1 - 0.404) (Table 3)
  EXPECT_NEAR(712.005 / (1.0 - 0.404), 1195.0, 0.5);
  a.ep_ = 0.234;                   // Table 3
  a.heat_capacity_ = 880.0;        // Table 3
  a.thermal_conductivity_ = 0.675; // Table 3
  a.adsorption_source_.mixing_rule_ = MixingRule::IAST;

  auto sips = std::make_unique<Sips2Isotherm>(O2);
  auto set = [&](const std::string& c, double w_s0, double chi, double b0_bar, double Q, double n0, double alpha) {
    auto& p = sips->params_[c];
    p.A1 = w_s0;                                         // 1e3 x the printed kmol/kg
    p.A2 = -chi;
    p.B1 = b0_bar * 1e-5 * std::exp(-Q / (R * T0));      // 1/bar -> 1/Pa, referenced to 1/T = 0
    p.B2 = Q;                                            // printed kJ/kmol == J/mol
    p.C1 = 1.0 / n0;
    p.C2 = alpha;
    p.T_ref = T0;
  };
  set(O2, 3.384, 1.104, 9.436e-2, 1.222e4, 1.120, 3.341e-1);
  set(N2, 2.707, 1.146, 1.205e-1, 1.187e4, 1.185, 2.263e-1);
  a.adsorption_source_.AddIsotherm({O2, N2}, std::move(sips));

  // Isosteric heats at 0.5 mol/kg from the SI points (library.json; checked in
  // AdsorbentLibraryTest.CMSCT350FitAndHeatsFollowTheSourcePoints).
  a.adsorption_source_.heat_of_adsorption_[O2] = 17.9e3;
  a.adsorption_source_.heat_of_adsorption_[N2] = 17.7e3;

  Adsorbent b;
  SaveAndReload(a, "cms_ct350_marcinek2021", b);
  ExpectSameScalars(a, b);
  EXPECT_EQ(b.adsorption_source_.mixing_rule_, MixingRule::IAST);

  // Printed points of SI Tables 18 (O2) and 19 (N2) above 0.9 bar; the worst
  // point of the fit there is 2.1 % off (O2, 40 C, 1.96 bar).
  struct Point { const std::string& c; double T_C, p_bar, w; };
  for (const Point& pt : {Point{O2, 20, 0.964, 0.3564}, Point{O2, 20, 7.529, 1.424}, Point{O2, 20, 19.809, 2.157},
                          Point{O2, 40, 1.96, 0.4397},  Point{O2, 40, 7.51, 1.109},  Point{O2, 40, 20.035, 1.803},
                          Point{O2, 60, 1.964, 0.3095}, Point{O2, 60, 7.514, 0.8489}, Point{O2, 60, 20.034, 1.482},
                          Point{N2, 20, 0.95, 0.3779},  Point{N2, 20, 7.52, 1.287},  Point{N2, 20, 20.025, 1.837},
                          Point{N2, 40, 1.95, 0.4551},  Point{N2, 40, 7.495, 1.032}, Point{N2, 40, 12.52, 1.313},
                          Point{N2, 60, 1.965, 0.3420}, Point{N2, 60, 7.52, 0.8140}, Point{N2, 60, 15.065, 1.156}}) {
    const double q = EvalIsotherm(b.adsorption_source_.GetIsotherm(pt.c).get(), pt.c, pt.T_C + 273.15, pt.p_bar * 1e5, 1.0);
    EXPECT_NEAR(q, pt.w, 0.021 * pt.w) << pt.c << " " << pt.T_C << " C " << pt.p_bar << " bar";
  }
}

}  // namespace adsim
