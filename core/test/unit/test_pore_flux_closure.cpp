/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The pore-flux closure of the macropore term's molecular diffusion
// (MassTransferCoefficientSeriesResistance::pore_flux_closure_):
//   dilute:   1/D_i = 1/D_K,i + 1/D_m           (the default, today's form)
//   stagnant: 1/D_i = 1/D_K,i + S_i/D_m,  S_i = sum_{j != i} y_j (floored).
//
// Checked here:
//   * the smooth floor of S_i;
//   * dilute (stored or in effect) gives today's coefficient bit for bit in
//     every evaluation form and geometry;
//   * the stagnant coefficient against the closed form, binary and ternary
//     (with sum y != 1), with the state's and a constant D_m, with and
//     without Knudsen; the S_i -> 0 limits;
//   * the Stefan tube: the steady flux of the closure's local D(y) is
//     (c D / L) ln((1 - y_L) / (1 - y_0));
//   * presets, archives (no new keys for a default model; the closure and
//     its floor round-trip through JSON and the binary clone), the deck
//     check and warning, the display equation, the registry leaves, a run.

#include <cmath>
#include <cstring>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <cereal/archives/json.hpp>
#include <cereal/types/memory.hpp>

#include "adsim/equations/equation.h"
#include "adsim/equations/mass_transfer_model.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/deck_warnings.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

using Generic = MassTransferCoefficientSeriesResistance;

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";
constexpr AdsorbentID kAds = 1;
constexpr int kCells = 9;  // ghost cells 0 and 8, the layer 1..7
const double kR = constants::kIdealGasConstant;
const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";

enum class Geometry { Sphere, Cylinder, Monolith };
const std::vector<Geometry> kGeometries{Geometry::Sphere, Geometry::Cylinder, Geometry::Monolith};

// A non-uniform state of two or three components. y[c][n]; with three the
// mole fractions do not sum to 1 (the solver does not impose it).
struct CellState {
  Equations eq;
  MixedAdsorbentLayer layer{"bed"};
  Fluid fluid;
  std::vector<std::string> comps;

  CellState(Geometry g, bool ternary) {
    comps = ternary ? std::vector<std::string>{kCO2, kN2, kO2} : std::vector<std::string>{kCO2, kN2};
    const std::vector<double> T{300, 300, 298, 320, 305, 310, 350, 280, 280};
    const std::vector<double> P{1e5, 1e5, 2e5, 1e5, 1e5, 1e5, 5e4, 1.2e5, 1.2e5};
    const std::vector<double> y{0.15, 0.15, 0.02, 0.3, 0.95, 0.999, 0.5, 0.05, 0.05};
    eq.fluid_temperature.var = T;
    eq.solid_temperature.var = T;
    eq.pressure.var = P;
    eq.sherwood_number.var.assign(kCells, 3.0);
    for (const auto& c : comps) {
      Equation yi{"Mole Fraction", CellType::CellCentre, EquationType::Algebraic, nullptr};
      yi.var.resize(kCells);
      for (int n = 0; n < kCells; ++n) {
        if (c == kCO2) yi.var[n] = y[n];
        else if (!ternary) yi.var[n] = 1.0 - y[n];
        else if (c == kN2) yi.var[n] = 0.7 * (1.0 - y[n]);
        else yi.var[n] = 0.25 * (1.0 - y[n]);  // sum = 0.95 + 0.05 y
      }
      eq.mole_fraction.emplace(c, std::move(yi));
      IndependentEquation dm{"Molecular Diffusion", CellType::CellCentre, nullptr};
      dm.var.resize(kCells);
      for (int n = 0; n < kCells; ++n) dm.var[n] = (c == kCO2 ? 1.6e-5 : 2.0e-5) * (1.0 + 0.01 * n);
      eq.molecular_diffusion.emplace(c, std::move(dm));
      IndependentEquation k{"MTC", CellType::CellCentre, nullptr};
      k.var.assign(kCells, -1.0);
      eq.mass_transfer_coefficient[kAds].emplace(c, std::move(k));
      IndependentEquation q{"q*", CellType::CellCentre, nullptr};
      q.var.assign(kCells, -7.0);
      eq.eq_ads_concentration[kAds].emplace(c, std::move(q));
    }
    layer.domain_.start_index = 1;
    layer.domain_.end_index = kCells - 2;
    layer.particle_diameter_ = 2e-3;
    if (g == Geometry::Cylinder) layer.particle_shape_ = ParticleShape::Cylinder;
    if (g == Geometry::Monolith) layer.kind_ = LayerKind::Monolith;
    fluid.components_ = comps;
    fluid.molar_mass_[kCO2] = 0.04401;
    fluid.molar_mass_[kN2] = 0.028013;
    fluid.molar_mass_[kO2] = 0.031998;
  }

  const std::vector<double>& K() { return eq.mass_transfer_coefficient.at(kAds).at(kCO2).var; }
  void Update(IMassTransferCoefficientModel& m) { m.UpdateMassTransferCoefficient(eq, kAds, fluid, kCO2, layer, nullptr); }
  double Others(int n) const {
    double s = 0.0;
    for (const auto& c : comps)
      if (c != kCO2) s += eq.mole_fraction.at(c).var[n];
    return s;
  }
};

bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

Generic Make(const std::vector<std::string>& tags, CapacityFactorMode mode) {
  Generic m;
  for (const auto& t : tags) m.Switch(t) = true;
  m.resistances_.lumped = false;
  for (const auto& t : tags) m.resistances_.lumped = m.resistances_.lumped || t == "lumped";
  m.SetCapacityMode(mode);
  if (mode == CapacityFactorMode::FIXED) m.capacity_factor_ = 40.0;
  m.tortuosity_ = 2.7;
  m.macropore_void_fraction_ = 0.31;
  m.pore_radius_ = 5e-9;
  m.k_ = 0.4;
  m.film_resistance_factor_ = 0.9;
  return m;
}

std::string Save(const Generic& g) {
  std::unique_ptr<IMassTransferCoefficientModel> m = std::make_unique<Generic>(g);
  std::ostringstream os;
  {
    cereal::JSONOutputArchive ar(os);
    ar(cereal::make_nvp("model", m));
  }
  return os.str();
}

std::unique_ptr<Generic> Load(const std::string& text) {
  std::istringstream is(text);
  cereal::JSONInputArchive ar(is);
  std::unique_ptr<IMassTransferCoefficientModel> m;
  ar(cereal::make_nvp("model", m));
  return std::unique_ptr<Generic>(dynamic_cast<Generic*>(m.release()));
}

// ---------------------------------------------------------------------------

TEST(PoreFluxClosure, StagnantFractionFloor) {
  const double f = 0.01;
  EXPECT_EQ(StagnantFraction(0.0, f), f);
  EXPECT_EQ(StagnantFraction(-0.3, f), f);
  for (double S : {1e-6, 1e-3, 0.005, 0.01, 0.05, 0.2, 1.0}) {
    EXPECT_GE(StagnantFraction(S, f), f) << S;
    EXPECT_GE(StagnantFraction(S, f), S) << S;
    EXPECT_NEAR(StagnantFraction(S, f), S + f * std::exp(-S / f), 1e-17) << S;
  }
  // Within 5e-6 relative from S = 10 f; continuous with slope 0 at S = 0.
  EXPECT_LT(StagnantFraction(0.1, f) / 0.1 - 1.0, 5e-6);
  EXPECT_NEAR((StagnantFraction(1e-9, f) - f) / 1e-9, 0.0, 1e-6);
  EXPECT_EQ(ClosureMolecularDiffusivity(PoreFluxClosure::DILUTE, 2e-5, 0.3, f), 2e-5);
  EXPECT_DOUBLE_EQ(ClosureMolecularDiffusivity(PoreFluxClosure::STAGNANT, 2e-5, 0.5, f),
                   2e-5 / StagnantFraction(0.5, f));
}

// The default and a stored dilute closure are today's coefficient; so is a
// stored stagnant closure without molecular diffusion (Knudsen alone).
TEST(PoreFluxClosure, DiluteIsTodaysCoefficientBitForBit) {
  struct Case { std::vector<std::string> tags; CapacityFactorMode mode; };
  const std::vector<Case> cases{
      {{"macropore", "molecular"}, CapacityFactorMode::NONE},
      {{"macropore", "molecular", "knudsen"}, CapacityFactorMode::NONE},
      {{"film", "macropore", "molecular"}, CapacityFactorMode::NONE},
      {{"macropore", "molecular", "knudsen", "lumped"}, CapacityFactorMode::FIXED},
  };
  for (const auto& c : cases)
    for (Geometry g : kGeometries)
      for (bool ternary : {false, true}) {
        Generic today = Make(c.tags, c.mode);
        Generic dilute = Make(c.tags, c.mode);
        dilute.SetClosure(PoreFluxClosure::DILUTE);
        dilute.stagnant_fraction_floor_ = 0.3;
        CellState a(g, ternary), b(g, ternary);
        a.Update(today);
        b.Update(dilute);
        EXPECT_TRUE(SameBits(a.K(), b.K()));
      }
  Generic knudsen = Make({"macropore", "knudsen"}, CapacityFactorMode::NONE);
  Generic stored = knudsen;
  stored.SetClosure(PoreFluxClosure::STAGNANT);
  EXPECT_EQ(stored.Closure(), PoreFluxClosure::DILUTE) << "no molecular diffusion: no effect";
  CellState a(Geometry::Sphere, false), b(Geometry::Sphere, false);
  a.Update(knudsen);
  b.Update(stored);
  EXPECT_TRUE(SameBits(a.K(), b.K()));
}

// k = c eps_p D / (tau l^2) with 1/D = 1/D_K + S/D_m (mode none, macropore alone).
TEST(PoreFluxClosure, StagnantMatchesTheClosedForm) {
  for (Geometry g : kGeometries)
    for (bool ternary : {false, true})
      for (bool knudsen : {false, true})
        for (double Dm_const : {0.0, 1.6e-5}) {
          SCOPED_TRACE(std::string(ternary ? "ternary" : "binary") + (knudsen ? ", knudsen" : "") +
                       (Dm_const > 0 ? ", constant D_m" : ""));
          Generic m = Make(knudsen ? std::vector<std::string>{"macropore", "molecular", "knudsen"}
                                   : std::vector<std::string>{"macropore", "molecular"},
                           CapacityFactorMode::NONE);
          m.molecular_diffusion_coefficient_ = Dm_const;
          m.SetClosure(PoreFluxClosure::STAGNANT);
          m.stagnant_fraction_floor_ = 0.02;
          CellState s(g, ternary);
          s.Update(m);
          const auto geo = s.layer.GetDiffusionGeometry();
          for (int n = 1; n <= kCells - 2; ++n) {
            const double S = s.Others(n);
            const double Dm = Dm_const > 0 ? Dm_const : s.eq.molecular_diffusion.at(kCO2).var[n];
            double inv = StagnantFraction(S, 0.02) / Dm;
            if (knudsen) {
              const double T = s.eq.fluid_temperature.var[n];
              inv += 1.0 / ((2.0 / 3.0) * 5e-9 * std::sqrt(8.0 * kR * T / (constants::kPI * 0.04401)));
            }
            const double expected = geo.c * 0.31 / (2.7 * inv) / (geo.length * geo.length);
            EXPECT_NEAR(s.K()[n] / expected, 1.0, 1e-13) << "cell " << n << " S " << S;
          }
        }
}

// The ternary S_i is the others' sum, not 1 - y_i.
TEST(PoreFluxClosure, TernaryUsesTheOthersSum) {
  Generic m = Make({"macropore", "molecular"}, CapacityFactorMode::NONE);
  m.SetClosure(PoreFluxClosure::STAGNANT);
  m.molecular_diffusion_coefficient_ = 1e-5;
  CellState s(Geometry::Sphere, true);
  s.Update(m);
  const auto geo = s.layer.GetDiffusionGeometry();
  const int n = 3;  // y_CO2 = 0.3, others 0.665 (sum 0.965)
  const double S = s.Others(n);
  EXPECT_NEAR(S, 0.665, 1e-15);
  const double k_others = geo.c * 0.31 * (1e-5 / S) / (2.7 * geo.length * geo.length);
  const double k_one_minus = geo.c * 0.31 * (1e-5 / 0.7) / (2.7 * geo.length * geo.length);
  EXPECT_NEAR(s.K()[n] / k_others, 1.0, 1e-12);
  EXPECT_GT(std::abs(s.K()[n] / k_one_minus - 1.0), 0.04);
}

// S -> 0 (pure CO2): with Knudsen D -> D_K (within f D_K / D_m); without it
// D = D_m / f.
TEST(PoreFluxClosure, PureComponentLimits) {
  const double f = 0.01, Dm = 1e-5, T = 300.0;
  const double DK = (2.0 / 3.0) * 5e-9 * std::sqrt(8.0 * kR * T / (constants::kPI * 0.04401));
  for (bool knudsen : {false, true}) {
    Generic m = Make(knudsen ? std::vector<std::string>{"macropore", "molecular", "knudsen"}
                             : std::vector<std::string>{"macropore", "molecular"},
                     CapacityFactorMode::NONE);
    m.SetClosure(PoreFluxClosure::STAGNANT);
    m.molecular_diffusion_coefficient_ = Dm;
    CellState s(Geometry::Sphere, false);
    for (int n = 0; n < kCells; ++n) {
      s.eq.mole_fraction.at(kCO2).var[n] = 1.0;
      s.eq.mole_fraction.at(kN2).var[n] = 0.0;
      s.eq.fluid_temperature.var[n] = T;
    }
    s.Update(m);
    const auto geo = s.layer.GetDiffusionGeometry();
    const double D = geo.length * geo.length * 2.7 * s.K()[4] / (geo.c * 0.31);
    if (knudsen) {
      EXPECT_NEAR(D, 1.0 / (1.0 / DK + f / Dm), 1e-12 * D);
      EXPECT_NEAR(D / DK, 1.0, f * DK / Dm);
    } else {
      EXPECT_NEAR(D, Dm / f, 1e-12 * D);
    }
  }
}

// Stefan tube (isobaric, molecular only): A diffuses through stagnant B,
// N_A = -c D(y) dy/dz with the closure's local D(y) = D_m / S(1 - y). The
// steady flux is N_A L = c D_m ln((1 - y_L) / (1 - y_0)) (exact without the
// floor; the floor moves it by < f exp(-S/f) relative, S >= 0.1 here).
TEST(PoreFluxClosure, StefanTubeFlux) {
  const double c = 40.0, Dm = 1.6e-5, L = 0.1, f = 0.01;
  for (auto [y0, yL] : {std::pair{0.9, 0.1}, std::pair{0.5, 0.0}, std::pair{0.3, 0.29}}) {
    // N L = c int_{yL}^{y0} D(y) dy, by Simpson's rule on a fine grid.
    const int m = 20000;
    const double h = (y0 - yL) / m;
    double sum = 0.0;
    for (int k = 0; k <= m; ++k) {
      const double y = yL + k * h;
      const double D = ClosureMolecularDiffusivity(PoreFluxClosure::STAGNANT, Dm, 1.0 - y, f);
      sum += (k == 0 || k == m ? 1.0 : (k % 2 ? 4.0 : 2.0)) * D;
    }
    const double N = c * sum * h / 3.0 / L;
    const double exact = c * Dm / L * std::log((1.0 - yL) / (1.0 - y0));
    EXPECT_NEAR(N / exact, 1.0, 1e-5) << y0 << " " << yL;
    // The dilute closure misses the convective term: N = c D_m (y0 - yL) / L.
    const double dilute = c * Dm * (y0 - yL) / L;
    if (y0 - yL > 0.1) EXPECT_GT(exact / dilute, 1.15);
  }
}

TEST(PoreFluxClosure, PresetsAndSwitches) {
  Generic m;
  m.ApplyPreset(MassTransferCoefficientType::MACROPORE_KNUDSEN);
  EXPECT_EQ(m.PresetTag(), "macropore_knudsen");
  m.SetClosure(PoreFluxClosure::STAGNANT);
  EXPECT_EQ(m.Closure(), PoreFluxClosure::STAGNANT);
  EXPECT_EQ(m.PresetTag(), "custom");
  m.ApplyPreset(MassTransferCoefficientType::MACROPORE);
  EXPECT_EQ(m.Closure(), PoreFluxClosure::DILUTE) << "a preset is the dilute form";
  EXPECT_EQ(m.PresetTag(), "macropore");
  m.SetClosure(PoreFluxClosure::STAGNANT);
  std::string err;
  ASSERT_TRUE(m.SetResistance("knudsen", true, err)) << err;
  ASSERT_TRUE(m.SetResistance("molecular", false, err)) << err;
  EXPECT_EQ(m.Closure(), PoreFluxClosure::DILUTE) << "Knudsen alone";
  EXPECT_EQ(m.pore_flux_closure_, static_cast<int>(PoreFluxClosure::STAGNANT)) << "stored";
  ASSERT_TRUE(m.SetResistance("molecular", true, err)) << err;
  EXPECT_EQ(m.Closure(), PoreFluxClosure::STAGNANT) << "restored with molecular diffusion";
}

TEST(PoreFluxClosure, Archives) {
  Generic m = Make({"macropore", "molecular", "knudsen"}, CapacityFactorMode::NONE);
  // The defaults write no new keys (decks save unchanged).
  const std::string plain = Save(m);
  EXPECT_EQ(plain.find("Pore_Flux_Closure"), std::string::npos);
  EXPECT_EQ(plain.find("Stagnant_Fraction_Floor"), std::string::npos);
  EXPECT_EQ(Load(plain)->Closure(), PoreFluxClosure::DILUTE);
  // Stagnant with a floor: both keys, read back.
  m.SetClosure(PoreFluxClosure::STAGNANT);
  m.stagnant_fraction_floor_ = 0.05;
  const std::string text = Save(m);
  EXPECT_NE(text.find("\"Pore_Flux_Closure\": 1"), std::string::npos) << text;
  auto back = Load(text);
  ASSERT_TRUE(back);
  EXPECT_EQ(back->Closure(), PoreFluxClosure::STAGNANT);
  EXPECT_EQ(back->stagnant_fraction_floor_.Get(), 0.05);
  // The floor alone (closure dilute) is kept too.
  m.SetClosure(PoreFluxClosure::DILUTE);
  const std::string floor_only = Save(m);
  EXPECT_EQ(floor_only.find("Pore_Flux_Closure"), std::string::npos);
  EXPECT_EQ(Load(floor_only)->stagnant_fraction_floor_.Get(), 0.05);
  // The deck's binary clone (every compile) carries them.
  Simulation sim = Simulation::FromFile((kExamples / "Illustrative_Diluted_Bed.json").string());
  Generic* g = nullptr;
  for (auto& [id, ads] : sim.Data().adsorbent_directory.GetAll())
    for (auto& [c, rate] : ads.adsorption_source_.mass_transfer_models_)
      if (auto* x = dynamic_cast<Generic*>(rate->mtc_model_.get()); x && x->MolecularDiffusion() && !g) g = x;
  ASSERT_NE(g, nullptr);
  g->SetClosure(PoreFluxClosure::STAGNANT);
  g->stagnant_fraction_floor_ = 0.04;
  UserData copy = sim.Data().Clone();
  bool found = false;
  for (auto& [id, ads] : copy.adsorbent_directory.GetAll())
    for (auto& [c, rate] : ads.adsorption_source_.mass_transfer_models_)
      if (auto* x = dynamic_cast<Generic*>(rate->mtc_model_.get()); x && x->Closure() == PoreFluxClosure::STAGNANT) {
        found = true;
        EXPECT_EQ(x->stagnant_fraction_floor_.Get(), 0.04);
      }
  EXPECT_TRUE(found);
}

TEST(PoreFluxClosure, DeckCheckAndWarning) {
  auto check = [](bool knudsen, double floor) {
    auto model = CreateMassTransferModel(MassTransferModelType::LDF);
    auto g = std::make_unique<Generic>(Make(knudsen ? std::vector<std::string>{"macropore", "molecular", "knudsen"}
                                                    : std::vector<std::string>{"macropore", "molecular"},
                                            CapacityFactorMode::NONE));
    g->SetClosure(PoreFluxClosure::STAGNANT);
    g->stagnant_fraction_floor_ = floor;
    model->mtc_model_ = std::move(g);
    std::vector<std::string> errors, warnings;
    CheckMassTransferModel(*model, "the CO2 kinetics of AC", errors, warnings);
    std::string e, w;
    for (const auto& s : errors) e += s + "\n";
    for (const auto& s : warnings) w += s + "\n";
    return std::make_pair(e, w);
  };
  const auto with = check(true, 0.01);
  EXPECT_EQ(with.first, "");
  EXPECT_EQ(with.second, "");
  const auto without = check(false, 0.01);
  EXPECT_EQ(without.first, "");
  EXPECT_NE(without.second.find("stagnant pore-flux closure is on without Knudsen diffusion"), std::string::npos)
      << without.second;
  EXPECT_NE(check(true, 0.0).first.find("stagnant fraction floor must be positive"), std::string::npos);

  // In a deck: a run-start deck warning (the deck has no Knudsen term).
  Simulation sim = Simulation::FromFile((kExamples / "Illustrative_Diluted_Bed.json").string());
  bool set = false;
  for (auto& [id, ads] : sim.Data().adsorbent_directory.GetAll())
    for (auto& [c, rate] : ads.adsorption_source_.mass_transfer_models_)
      if (auto* g = dynamic_cast<Generic*>(rate->mtc_model_.get()); g && g->MolecularDiffusion() && !g->KnudsenDiffusion()) {
        g->SetClosure(PoreFluxClosure::STAGNANT);
        set = true;
      }
  ASSERT_TRUE(set);
  std::string error;
  EXPECT_TRUE(sim.Data().PerformChecks(error)) << error;
  bool found = false;
  for (const auto& w : MassTransferWarnings(sim.Data().adsorbent_directory, sim.Data().bed))
    found = found || w.find("stagnant pore-flux closure") != std::string::npos;
  EXPECT_TRUE(found);
}

TEST(PoreFluxClosure, DisplayEquation) {
  Generic m = Make({"macropore", "molecular"}, CapacityFactorMode::NONE);
  EXPECT_EQ(MassTransferEquationLatex(m, DiffusionShape::Sphere).find("S_i"), std::string::npos);
  m.SetClosure(PoreFluxClosure::STAGNANT);
  const std::string molecular = MassTransferEquationLatex(m, DiffusionShape::Sphere);
  EXPECT_NE(molecular.find(R"(\varepsilon_p\,D_{S,i})"), std::string::npos) << molecular;
  EXPECT_NE(molecular.find(R"(D_{S,i} &= \frac{D_{m,i}}{S_i})"), std::string::npos) << molecular;
  EXPECT_NE(molecular.find(R"(S_i &= \sum_{j \ne i} y_j)"), std::string::npos) << molecular;
  std::string err;
  ASSERT_TRUE(m.SetResistance("knudsen", true, err)) << err;
  const std::string both = MassTransferEquationLatex(m, DiffusionShape::Sphere);
  EXPECT_NE(both.find(R"(\frac{1}{D_{B,i}} &= \frac{1}{D_{K,i}} + \frac{S_i}{D_{m,i}})"), std::string::npos) << both;
  EXPECT_EQ(both.find("D_{S,i}"), std::string::npos) << both;
  // The descriptor.
  const KindDescriptor& kind = ResistanceKind();
  ASSERT_EQ(kind.pore_flux_closures.size(), 2u);
  EXPECT_EQ(kind.pore_flux_closures[0].tag, PoreFluxClosureList[0]);
  EXPECT_EQ(kind.pore_flux_closures[1].tag, PoreFluxClosureList[1]);
  for (const auto& c : kind.pore_flux_closures)
    for (const auto& p : c.parameters) EXPECT_NE(kind.Find(p), nullptr) << p;
}

TEST(PoreFluxClosure, RegistryLeaves) {
  Simulation sim;
  UserData& d = sim.Data();
  build::AddComponent(d, kCO2);
  build::AddComponent(d, kN2);
  const AdsorbentID a = build::AddAdsorbent(d, "AC");
  build::SetIsotherm(d, a, "henry", {kCO2, kN2});
  build::SetRateModel(d, a, kCO2, "ldf", "macropore_knudsen");
  sim.RefreshParameters();
  const std::string head = "adsorbent[AC].kinetics[" + kCO2 + "].";
  ASSERT_NE(sim.Parameters().Find(head + "pore_flux_closure"), nullptr);
  EXPECT_EQ(sim.GetParameter(head + "pore_flux_closure"), 0.0);
  EXPECT_EQ(sim.Parameters().Find(head + "stagnant_fraction_floor"), nullptr) << "dilute: not listed";
  sim.SetParameterText(head + "pore_flux_closure", "stagnant");
  sim.RefreshParameters();
  EXPECT_EQ(sim.GetParameter(head + "pore_flux_closure"), 1.0);
  ASSERT_NE(sim.Parameters().Find(head + "stagnant_fraction_floor"), nullptr);
  EXPECT_EQ(sim.GetParameter(head + "stagnant_fraction_floor"), 0.01);
  sim.SetParameterText(head + "stagnant_fraction_floor", "0.03");
  EXPECT_THROW(sim.SetParameterText(head + "pore_flux_closure", "graham"), std::invalid_argument);
  // Molecular off (Knudsen alone): the closure is not listed.
  sim.SetParameterText(head + "resistances.molecular", "false");
  sim.RefreshParameters();
  EXPECT_EQ(sim.Parameters().Find(head + "pore_flux_closure"), nullptr);
  sim.SetParameterText(head + "resistances.molecular", "true");
  sim.RefreshParameters();
  EXPECT_EQ(sim.GetParameter(head + "pore_flux_closure"), 1.0);

  const std::string json = sim.ToJson();
  Simulation back;
  back.LoadJson(json);
  EXPECT_EQ(back.GetParameter(head + "pore_flux_closure"), 1.0);
  EXPECT_DOUBLE_EQ(back.GetParameter(head + "stagnant_fraction_floor"), 0.03);
}

// A deck with the stagnant closure on both sites of a dual-rate model
// round-trips through a version 1 (cereal) file and a version 2 file, and a
// version 1 file read back writes the same version 2 text.
TEST(PoreFluxClosure, DeckRoundTripsThroughVersion1AndVersion2) {
  UserData d;
  build::AddComponent(d, kCO2);
  build::AddComponent(d, kN2);
  const AdsorbentID a = build::AddAdsorbent(d, "AC");
  build::SetIsotherm(d, a, "henry", {kCO2, kN2});
  build::SetRateModel(d, a, kCO2, "dual_rate_ldf", "macropore_knudsen");
  std::string err;
  for (MassTransferSite site : {MassTransferSite::Fast, MassTransferSite::Slow}) {
    ASSERT_TRUE(SetMassTransferResistance(d, a, kCO2, site, "macropore", true, err)) << err;
  }
  IMassTransferModel& rate = *d.adsorbent_directory.Get(a).adsorption_source_.mass_transfer_models_.at(kCO2);
  auto* fast = dynamic_cast<Generic*>(rate.mtc_model_.get());
  auto* dual = dynamic_cast<DualRateLinearDrivingForce*>(&rate);
  ASSERT_TRUE(fast && dual);
  auto* slow = dynamic_cast<Generic*>(dual->slow_mtc_model_.get());
  ASSERT_TRUE(slow);
  fast->SetClosure(PoreFluxClosure::STAGNANT);
  fast->stagnant_fraction_floor_ = 0.03;
  slow->SetClosure(PoreFluxClosure::STAGNANT);
  slow->stagnant_fraction_floor_ = 0.002;

  auto check = [&](UserData& back, const char* what) {
    SCOPED_TRACE(what);
    IMassTransferModel& r = *back.adsorbent_directory.Get(a).adsorption_source_.mass_transfer_models_.at(kCO2);
    auto* f = dynamic_cast<Generic*>(r.mtc_model_.get());
    auto* dr = dynamic_cast<DualRateLinearDrivingForce*>(&r);
    ASSERT_TRUE(f && dr);
    auto* s = dynamic_cast<Generic*>(dr->slow_mtc_model_.get());
    ASSERT_TRUE(s);
    EXPECT_EQ(f->Closure(), PoreFluxClosure::STAGNANT);
    EXPECT_EQ(f->stagnant_fraction_floor_.Get(), 0.03);
    EXPECT_EQ(s->Closure(), PoreFluxClosure::STAGNANT);
    EXPECT_EQ(s->stagnant_fraction_floor_.Get(), 0.002);
  };
  const std::string v1 = adsim::test::V1DeckText(d);
  EXPECT_NE(v1.find("Pore_Flux_Closure"), std::string::npos);
  UserData from_v1;
  LoadDeck(from_v1, v1);
  check(from_v1, "version 1");

  const std::string v2 = SaveDeckV2(d);
  EXPECT_NE(v2.find("pore_flux_closure"), std::string::npos);
  EXPECT_NE(v2.find("stagnant_fraction_floor"), std::string::npos);
  UserData from_v2;
  LoadDeck(from_v2, v2);
  check(from_v2, "version 2");
  EXPECT_EQ(SaveDeckV2(from_v1), v2);
  EXPECT_EQ(SaveDeckV2(from_v2), v2);
}

// A deck runs with the closure on (with Knudsen) and its result moves.
TEST(PoreFluxClosure, DeckRun) {
  auto run = [](bool stagnant) {
    Simulation sim = Simulation::FromFile((kExamples / "Illustrative_Diluted_Bed.json").string());
    for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 12;
    int set = 0;
    if (stagnant)
      for (auto& [id, ads] : sim.Data().adsorbent_directory.GetAll())
        for (auto& [c, rate] : ads.adsorption_source_.mass_transfer_models_)
          if (auto* g = dynamic_cast<Generic*>(rate->mtc_model_.get()); g && g->MolecularDiffusion()) {
            std::string err;
            EXPECT_TRUE(SetMassTransferResistance(sim.Data(), id, c, MassTransferSite::Fast, "knudsen", true, err))
                << err;
            g->SetClosure(PoreFluxClosure::STAGNANT);
            ++set;
          }
    EXPECT_EQ(set > 0, stagnant);
    const RunResult r = sim.Run();
    EXPECT_TRUE(r.Ok()) << r.message;
    return sim.FinalState().y;
  };
  const std::vector<double> dilute = run(false);
  const std::vector<double> stagnant = run(true);
  ASSERT_FALSE(dilute.empty());
  ASSERT_EQ(dilute.size(), stagnant.size());
  EXPECT_FALSE(SameBits(dilute, stagnant));
  for (double y : stagnant) EXPECT_TRUE(std::isfinite(y));
}

}  // namespace
}  // namespace adsim
