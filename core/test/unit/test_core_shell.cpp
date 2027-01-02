/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Core-shell pellets (MixedAdsorbentLayer::core_radius_ratio_): a sphere with
// an inert, non-porous core and a porous adsorbent shell.
//  - ShellLdfFactor against a finite-volume solution of the shell written out
//    here, the exact long-time decay rate and the thin-shell limit;
//  - the pellet's composite properties and the diffusion geometry;
//  - the deck checks, the displayed equation, the registry, the deck file
//    (left out without a core) and the in-memory copy of a deck.

#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/mass_transfer_model.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_format_v2.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/porous_media.h"
#include "adsim/objects/reactor.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";
constexpr double kPi = constants::kPI;
double Rel(double a, double b) { return std::abs(a - b) / std::abs(b); }

// Finite volumes of the shell kappa < x < 1 (x = r / R_p, D = 1): no flux at
// x = kappa, c = 0 at x = 1. Solves  -div grad c = s  for cell sources s.
struct Shell {
  int n;
  double kappa, dx;
  std::vector<double> area, volume;  // faces 0..n (x^2), cells (x^3 / 3)
  Shell(double k, int cells) : n(cells), kappa(k), dx((1.0 - k) / cells), area(cells + 1), volume(cells) {
    for (int i = 0; i <= n; ++i) area[i] = std::pow(kappa + i * dx, 2);
    for (int i = 0; i < n; ++i) volume[i] = (std::pow(kappa + (i + 1) * dx, 3) - std::pow(kappa + i * dx, 3)) / 3.0;
  }
  // The flow through face i is the source inside it, so the solution is a sum
  // from the surface inwards (the surface is half a cell from the last centre).
  std::vector<double> Solve(const std::vector<double>& s) const {
    std::vector<double> flow(n + 1, 0.0), c(n);
    for (int i = 0; i < n; ++i) flow[i + 1] = flow[i] + s[i] * volume[i];
    c[n - 1] = flow[n] / area[n] * 0.5 * dx;
    for (int i = n - 2; i >= 0; --i) c[i] = c[i + 1] + flow[i + 1] / area[i + 1] * dx;
    return c;
  }
  double Mean(const std::vector<double>& c) const {
    double a = 0.0, v = 0.0;
    for (int i = 0; i < n; ++i) { a += c[i] * volume[i]; v += volume[i]; }
    return a / v;
  }
};

// First root of tan(lambda (1 - kappa)) = -kappa lambda: lambda (1 - kappa) is
// between pi / 2 (slab) and pi (full sphere).
double DecayRate(double kappa) {
  double lo = 0.5 * kPi, hi = kPi;
  auto f = [&](double a) { return std::sin(a) + kappa * a / (1.0 - kappa) * std::cos(a); };
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (lo + hi);
    (f(mid) > 0.0 ? lo : hi) = mid;
  }
  return std::pow(0.5 * (lo + hi) / (1.0 - kappa), 2);
}

TEST(CoreShell, FactorMatchesTheNumericalShell) {
  EXPECT_EQ(ShellLdfFactor(0.0), 15.0);
  double last = 15.0 / (kPi * kPi) + 1e-12;
  for (double kappa : {0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 0.97}) {
    SCOPED_TRACE(kappa);
    const Shell shell(kappa, 4000);
    // Uptake at a constant rate (the assumption of the linear driving force):
    // k (c_s - c_mean) = dc_mean/dt.
    EXPECT_LT(Rel(1.0 / shell.Mean(shell.Solve(std::vector<double>(shell.n, 1.0))), ShellLdfFactor(kappa)), 1e-6);
    // The slowest mode by inverse iteration, against the exact rate.
    std::vector<double> c(shell.n, 1.0);
    double rate = 0.0;
    for (int i = 0; i < 60; ++i) {
      std::vector<double> next = shell.Solve(c);
      rate = shell.Mean(c) / shell.Mean(next);
      for (double& v : next) v *= rate;
      c = std::move(next);
    }
    const double exact = DecayRate(kappa);
    EXPECT_LT(Rel(rate, exact), 1e-6);
    // The linear driving force overstates the long-time rate by 15 / pi^2 for
    // the full sphere, falling to 12 / pi^2 for the slab.
    const double ratio = ShellLdfFactor(kappa) / exact;
    EXPECT_LT(ratio, last);
    EXPECT_GT(ratio, 12.0 / (kPi * kPi));
    last = ratio;
  }
}

TEST(CoreShell, ThinShellIsASlabWithOneClosedFace) {
  for (double t : {1e-2, 1e-3, 1e-4}) EXPECT_LT(Rel(ShellLdfFactor(1.0 - t), 3.0 / (t * t)), 1.1 * t) << t;
}

// One solid, or a blend of two, in a layer with a core.
struct Pellet {
  AdsorbentDirectory dir;
  MixedAdsorbentLayer layer{"bed"};
  explicit Pellet(double kappa, bool blend = false) {
    const AdsorbentID a = dir.Add("a"), b = dir.Add("b");
    dir.Get(a).solid_density_ = 1100.0; dir.Get(a).heat_capacity_ = 950.0; dir.Get(a).ep_ = 0.35;
    dir.Get(b).solid_density_ = 800.0; dir.Get(b).heat_capacity_ = 1050.0; dir.Get(b).ep_ = 0.5;
    layer.AddAdsorbent(a, blend ? 0.6 : 1.0);
    if (blend) layer.AddAdsorbent(b, 0.4);
    layer.eb_ = 0.4;
    layer.particle_diameter_ = 2e-3;
    layer.core_radius_ratio_ = kappa;
    layer.core_density_ = 3500.0;
    layer.core_heat_capacity_ = 880.0;
  }
};

TEST(CoreShell, CompositePropertiesPerPellet) {
  for (bool blend : {false, true}) {
    const Pellet plain(0.0, blend), cored(0.5, blend);
    const auto &p = plain.layer, &c = cored.layer;
    const double phi = 0.125;
    EXPECT_FALSE(p.HasCore());
    EXPECT_TRUE(c.HasCore());
    EXPECT_DOUBLE_EQ(c.GetCoreVolumeFraction(), phi);
    const double rho_s = p.GetEffectiveSolidDensity(plain.dir);
    const double rho = (1 - phi) * rho_s + phi * 3500.0;
    EXPECT_LT(Rel(c.GetEffectiveSolidDensity(cored.dir), rho), 1e-14);
    EXPECT_LT(Rel(c.GetBulkDensity(cored.dir), 0.6 * rho), 1e-14);
    EXPECT_LT(Rel(c.GetAdsorbentBulkDensity(cored.dir), 0.6 * (1 - phi) * rho_s), 1e-14);
    EXPECT_EQ(p.GetAdsorbentBulkDensity(plain.dir), p.GetBulkDensity(plain.dir));
    EXPECT_LT(Rel(c.GetEffectiveHeatCapacity(cored.dir),
                  ((1 - phi) * rho_s * p.GetEffectiveHeatCapacity(plain.dir) + phi * 3500.0 * 880.0) / rho), 1e-14);
    EXPECT_LT(Rel(c.GetEffectiveParticleVoidFraction(cored.dir), (1 - phi) * p.GetEffectiveParticleVoidFraction(plain.dir)), 1e-14);
    EXPECT_EQ(c.GetEffectiveThermalConductivity(cored.dir), p.GetEffectiveThermalConductivity(plain.dir));
    // The adsorbents' bulk densities are the shell's and sum to it.
    double sum = 0.0;
    for (const auto& [id, rho_b] : c.GetAdsorbentBulkDensities(cored.dir)) {
      sum += rho_b;
      EXPECT_LT(Rel(rho_b, (1 - phi) * p.GetAdsorbentBulkDensities(plain.dir).at(id)), 1e-14);
    }
    EXPECT_LT(Rel(sum, c.GetAdsorbentBulkDensity(cored.dir)), 1e-14);
    // The outside of the pellet does not change.
    EXPECT_EQ(c.GetSpecificSurfaceArea(), p.GetSpecificSurfaceArea());
    EXPECT_EQ(c.GetPermeability(), p.GetPermeability());
  }
}

TEST(CoreShell, DiffusionGeometry) {
  const Pellet plain(0.0), cored(0.5);
  const auto g0 = plain.layer.GetDiffusionGeometry(), g = cored.layer.GetDiffusionGeometry();
  EXPECT_EQ(g0.c, 60.0);
  EXPECT_EQ(g0.OnRadius(), 15.0);
  EXPECT_FALSE(g0.core);
  EXPECT_TRUE(g.core);
  EXPECT_EQ(g.length, g0.length);
  EXPECT_DOUBLE_EQ(g.OnRadius(), ShellLdfFactor(0.5));
  EXPECT_DOUBLE_EQ(g.volume_to_surface, 0.875 * g0.volume_to_surface);
}

// Plain: no error, whatever the core's own values. Otherwise one clear error.
TEST(CoreShell, DeckChecks) {
  auto errors = [](Pellet& p) {
    std::string all;
    for (const auto& e : CheckLayerGeometry(p.layer)) all += e + "\n";
    return all;
  };
  Pellet ok(0.5), plain(0.0);
  EXPECT_EQ(errors(ok), "");
  plain.layer.core_density_ = 0.0;
  plain.layer.particle_shape_ = ParticleShape::Cylinder;
  EXPECT_EQ(errors(plain), "");
  for (double bad : {-0.1, 1.0, 1.5}) {
    Pellet p(bad);
    EXPECT_NE(errors(p).find("must be at least 0 and less than 1"), std::string::npos) << bad;
  }
  Pellet no_density(0.5), no_cp(0.5), cylinder(0.5), monolith(0.5);
  no_density.layer.core_density_ = 0.0;
  EXPECT_NE(errors(no_density).find("core_density"), std::string::npos);
  no_cp.layer.core_heat_capacity_ = 0.0;
  EXPECT_NE(errors(no_cp).find("core_heat_capacity"), std::string::npos);
  cylinder.layer.particle_shape_ = ParticleShape::Cylinder;
  EXPECT_NE(errors(cylinder).find("needs spherical particles"), std::string::npos);
  monolith.layer.kind_ = LayerKind::Monolith;
  EXPECT_NE(errors(monolith).find("needs a packed layer of spheres"), std::string::npos);
  EXPECT_FALSE(monolith.layer.HasCore());  // the slab geometry is not touched
}

// The Thiele and dusty-gas effectiveness factors are those of a full sphere.
TEST(CoreShell, EffectivenessOfAFullSphereIsRefused) {
  for (EffectivenessMode mode : {EffectivenessMode::Constant, EffectivenessMode::Thiele, EffectivenessMode::DustyGas}) {
    Pellet p(0.5);
    Reaction reaction;
    reaction.effectiveness_.mode_ = mode;
    p.dir.Get(p.layer.composition_.begin()->first).reaction_source_.reactions_.push_back(std::move(reaction));
    auto refused = [&] {
      for (const auto& issue : CheckLayerComposition(p.layer, p.dir))
        if (issue.message.find("effectiveness factor, which is that of a full sphere") != std::string::npos) return true;
      return false;
    };
    EXPECT_EQ(refused(), mode != EffectivenessMode::Constant);
    p.layer.core_radius_ratio_ = 0.0;
    EXPECT_FALSE(refused());
  }
}

TEST(CoreShell, DisplayedEquation) {
  MassTransferCoefficientSeriesResistance m;
  MassTransferResistances r;
  r.film = r.macropore = r.molecular = r.surface = r.micropore = true;
  r.lumped = false;
  m.resistances_ = r;
  Pellet cored(0.5), plain(0.0);
  const std::string with = MassTransferEquationLatex(m, cored.layer);
  const std::string without = MassTransferEquationLatex(m, plain.layer);
  EXPECT_EQ(without.find("kappa"), std::string::npos);
  EXPECT_NE(without.find(R"({15\left(\varepsilon_p)"), std::string::npos);
  EXPECT_NE(with.find(R"(\frac{\left(1 - \kappa^{3}\right)K\,r_p}{3\,k_f})"), std::string::npos) << with;
  EXPECT_NE(with.find(R"({F\left(\varepsilon_p)"), std::string::npos) << with;
  EXPECT_NE(with.find(R"(F &= \frac{15)"), std::string::npos) << with;
  EXPECT_NE(with.find(R"(\frac{r_c^{2}}{15\,D_{c,i}})"), std::string::npos) << with;  // crystals: no change
}

TEST(CoreShell, DeckFileHoldsTheCoreOnlyWithACore) {
  Simulation sim = Simulation::FromFile((kExamples / "Perez2019_D1.json").string());
  const std::string plain = SaveDeckV2(sim.Data());
  EXPECT_EQ(plain.find("core_"), std::string::npos);
  sim.SetParameter("layer[1].core_density", 3500.0);
  EXPECT_EQ(SaveDeckV2(sim.Data()), plain);  // not used, so not saved

  sim.SetParameter("layer[1].core_radius_ratio", 0.5);
  sim.SetParameter("layer[1].core_heat_capacity", 880.0);
  const std::string cored = SaveDeckV2(sim.Data());
  Simulation back = Simulation::FromJson(cored);
  EXPECT_EQ(back.GetParameter("layer[1].core_radius_ratio"), 0.5);
  EXPECT_EQ(back.GetParameter("layer[1].core_density"), 3500.0);
  EXPECT_EQ(back.GetParameter("layer[1].core_heat_capacity"), 880.0);
  EXPECT_EQ(SaveDeckV2(back.Data()), cored);

  // An expression is kept even while it gives 0.
  ParameterRegistry reg(sim.Data());
  reg.Get("layer[1].core_radius_ratio").SetText("0 * 1");
  sim.Data().EvaluateAllExpressions();
  EXPECT_NE(SaveDeckV2(sim.Data()).find("core_radius_ratio"), std::string::npos);
}

// A run works on UserData::Clone, whose archive does not hold the core.
TEST(CoreShell, CloneKeepsTheCore) {
  Simulation sim = Simulation::FromFile((kExamples / "Perez2019_D1.json").string());
  sim.SetParameter("layer[1].core_radius_ratio", 0.5);
  sim.SetParameter("layer[1].core_density", 3500.0);
  sim.SetParameter("layer[1].core_heat_capacity", 880.0);
  const UserData copy = sim.Data().Clone();
  const auto& layer = copy.bed.layers_.layers_.front();
  EXPECT_EQ(layer.core_radius_ratio_.Get(), 0.5);
  EXPECT_EQ(layer.core_density_.Get(), 3500.0);
  EXPECT_EQ(layer.core_heat_capacity_.Get(), 880.0);
}

}  // namespace
}  // namespace adsim
