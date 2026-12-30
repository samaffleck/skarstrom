/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The geometry of a bed whose cross-section varies along it
// (Bed::area_profile_, DomainVectors::InitialiseAreas), against closed forms:
// a cone and an annulus crossed radially. Also every quantity that is computed
// from the bed's volume outside the residuals (adsorbent masses, fill cost,
// heater power), against the sum over the cells.

#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "../integration/cycle_state_decks.h"
#include "adsim/objects/domain.h"
#include "adsim/objects/reactor_equations.h"
#include "adsim/solver/emissions.h"

namespace adsim {
namespace {

using namespace test_decks;
constexpr double kPi = std::numbers::pi;

// An annulus of inner radius 0.2 m and height 0.05 m crossed outwards.
constexpr double kR0 = 0.2, kHeight = 0.05;
double Annulus(double z) { return 2.0 * kPi * (kR0 + z) * kHeight; }

// A cone: the diameter goes from 0.1 m to 0.2 m over 1 m.
double ConeDiameter(double z) { return 0.1 + 0.1 * z; }
double Cone(double z) { return 0.25 * kPi * ConeDiameter(z) * ConeDiameter(z); }

// Two layers (0.6 m of 6 cells, 0.4 m of 8 cells) with a void at each end.
UserData Deck(std::function<double(double)> area) {
  UserData data = TwoLayerDeck(6, 8);
  data.bed.bottom_void_.enabled_ = true;
  data.bed.bottom_void_.volume_ = 1e-4;
  data.bed.area_profile_ = std::move(area);
  return data;
}

void Initialise(UserData& data, Equations& eq) {
  std::string error;
  ASSERT_TRUE(data.EvaluateAllExpressions(error) && data.PerformChecks(error)) << error;
  data.Initialise(eq);
}

TEST(VaryingAreaDomain, FaceAreasAndVolumesAreThoseOfTheShape) {
  struct Case { const char* name; double (*area)(double); std::function<double(double)> integral; };
  const Case cases[] = {
      {"annulus", Annulus, [](double z) { return kPi * kHeight * (std::pow(kR0 + z, 2) - kR0 * kR0); }},
      {"cone", Cone, [](double z) { return kPi / 12.0 * (std::pow(ConeDiameter(z), 3) - 1e-3) / 0.1; }},
  };
  for (const auto& c : cases) {
    SCOPED_TRACE(c.name);
    UserData data = Deck(c.area);
    Equations eq;
    Initialise(data, eq);
    const DomainVectors& dv = eq.domain_vectors;
    const int N = static_cast<int>(dv.volume.size());
    ASSERT_EQ(N, 6 + 8 + 2 + 2);  // cells, voids, ghosts
    ASSERT_EQ(static_cast<int>(dv.face_area.size()), N - 1);
    EXPECT_FALSE(dv.uniform_area);

    double z = 0.0;
    for (int i = 2; i < N - 2; ++i) {
      const double top = z + dv.cell_width[i];
      EXPECT_NEAR(dv.volume[i], c.integral(top) - c.integral(z), 1e-14) << i;
      EXPECT_NEAR(dv.face_area[i - 1], c.area(z), 1e-13) << i;
      EXPECT_NEAR(dv.face_area[i], c.area(top), 1e-13) << i;
      EXPECT_NEAR(dv.area[i], dv.volume[i] / dv.cell_width[i], 1e-14) << i;
      z = top;
    }
    EXPECT_NEAR(z, 1.0, 1e-12);

    // A face has one area: the ratios of the two cells that share it give it.
    for (int i = 1; i < N - 2; ++i)
      EXPECT_NEAR(dv.area_ratio_top[i] * dv.area[i], dv.area_ratio_bottom[i + 1] * dv.area[i + 1], 1e-15) << i;

    // The voids keep their volume and take the area of the bed end; the ghost
    // cells hold the areas of the end faces.
    EXPECT_NEAR(dv.volume[1], 1e-4, 1e-18);
    EXPECT_NEAR(dv.volume[N - 2], 2e-4, 1e-18);
    EXPECT_NEAR(dv.area[1], c.area(0.0), 1e-14);
    EXPECT_NEAR(dv.area[N - 2], c.area(1.0), 1e-13);
    EXPECT_NEAR(dv.area[1] * dv.cell_width[1], 1e-4, 1e-17);
    EXPECT_EQ(dv.area[0], dv.face_area[0]);
    EXPECT_EQ(dv.area[N - 1], dv.face_area[N - 2]);
    EXPECT_NEAR(dv.area[0], c.area(0.0), 1e-14);
    EXPECT_NEAR(dv.area[N - 1], c.area(1.0), 1e-13);
  }
}

TEST(VaryingAreaDomain, TheWallOfAConeHasItsSlantArea) {
  UserData data = Deck(Cone);
  std::get<CylinderBed>(data.bed.shape_).diameter = 0.1;
  data.bed.wall_.thickness_ = 0.01;
  // Fine cells: the wall areas of a cell take its mean diameter.
  data.bed.layers_.layers_[0].domain_.n_cells = 60;
  data.bed.layers_.layers_[1].domain_.n_cells = 40;
  Equations eq;
  Initialise(data, eq);
  const DomainVectors& dv = eq.domain_vectors;
  double inner = 0.0, outer = 0.0;
  for (int i : dv.bed_cell_indices) {
    inner += dv.WithWallFactor(4.0 * dv.volume[i] / dv.di[i], i);
    outer += dv.wall_outer_area[i];
  }
  // Lateral area of a frustum: pi (r1 + r2) times the slant length.
  const double slant = std::sqrt(1.0 + 0.05 * 0.05);
  EXPECT_NEAR(inner, kPi * (0.05 + 0.10) * slant, 1e-5 * inner);
  EXPECT_NEAR(outer, kPi * (0.06 + 0.11) * slant, 1e-5 * outer);
}

TEST(VaryingAreaDomain, AConstantProfileGivesTheGeometryOfTheShape) {
  UserData plain = Deck({}), hooked = Deck({});
  const double area = hooked.bed.GetArea();
  hooked.bed.area_profile_ = [area](double) { return area; };
  Equations a, b;
  Initialise(plain, a);
  Initialise(hooked, b);
  const DomainVectors &p = a.domain_vectors, &h = b.domain_vectors;
  EXPECT_TRUE(p.uniform_area);
  EXPECT_FALSE(h.uniform_area);
  EXPECT_EQ(p.area, h.area);
  EXPECT_EQ(p.volume, h.volume);
  EXPECT_EQ(p.cell_width, h.cell_width);
  EXPECT_EQ(p.positions, h.positions);
  EXPECT_EQ(p.face_area, h.face_area);
  EXPECT_EQ(p.di, h.di);
  EXPECT_EQ(p.de, h.de);
  EXPECT_EQ(p.area_ratio_top, h.area_ratio_top);
  EXPECT_EQ(p.area_ratio_bottom, h.area_ratio_bottom);
  EXPECT_EQ(p.wall_factor, h.wall_factor);
  EXPECT_EQ(p.wall_ratio_top, h.wall_ratio_top);
  EXPECT_EQ(p.wall_ratio_bottom, h.wall_ratio_bottom);
  EXPECT_EQ(p.wall_outer_area, h.wall_outer_area);
}

TEST(VaryingAreaDomain, TheOuterWallAreaIsThePerimeterTimesTheHeight) {
  // A square column: 4 (w + 2 t) dx. d_i = w, so 4 d_o V / d_i^2 is exact.
  UserData data = Deck({});
  data.bed.shape_ = SquareBed{};
  std::get<SquareBed>(data.bed.shape_).width = 0.2;
  data.bed.wall_.thickness_ = 0.01;
  Equations eq;
  Initialise(data, eq);
  const DomainVectors& dv = eq.domain_vectors;
  for (int i : dv.bed_cell_indices) EXPECT_NEAR(dv.wall_outer_area[i], 4.0 * 0.22 * dv.cell_width[i], 1e-14);
}

TEST(VaryingAreaDomain, MassesCostAndHeaterPowerUseTheCellVolumes) {
  for (auto area : {Annulus, Cone}) {
    UserData data = Deck(area);
    Equations eq;
    Initialise(data, eq);
    const DomainVectors& dv = eq.domain_vectors;

    double mass = 0.0;
    for (int i : dv.bed_cell_indices) mass += dv.volume[i] * dv.bulk_density[i];
    EXPECT_NEAR(GetAdsorbentMass(data.bed, data.adsorbent_directory), mass, 1e-12 * mass);

    double by_adsorbent = 0.0, cost = 0.0;
    for (const auto& [id, kg] : AdsorbentMasses(data)) {
      data.cost_estimator.adsorbent_cost_per_kg[id] = 3.0;
      by_adsorbent += kg;
      cost += 3.0 * kg;
    }
    EXPECT_NEAR(by_adsorbent, mass, 1e-12 * mass);
    EXPECT_NEAR(data.cost_estimator.CalculateAdsorbentFillCost(data.bed, data.adsorbent_directory), cost, 1e-12 * cost);

    // A heater puts its whole power into its layer.
    std::map<size_t, EnergySource> sources;
    auto& source = sources[data.bed.layers_.layers_[1].id_];
    source.enabled_ = true;
    source.power_ = 500.0;
    eq.domain_vectors.PopulateEnergySources(sources, data.bed);
    double power = 0.0;
    for (int i : dv.bed_cell_indices) power += dv.energy_source_power[i] * dv.volume[i];
    EXPECT_NEAR(power, 500.0, 1e-9);
  }
}

TEST(VaryingAreaDomain, TheClosuresReadTheVelocityOfTheirCell) {
  UserData data = Deck(Annulus);
  Equations eq;
  Initialise(data, eq);
  const DomainVectors& dv = eq.domain_vectors;
  const size_t N = dv.volume.size();
  // One volumetric flow Q through every face: the velocity of cell n is Q / A_n.
  const double Q = 0.01;
  std::vector<double> u(N, 0.0);
  for (size_t f = 0; f + 1 < N; ++f) u[f] = Q / dv.face_area[f];
  for (size_t n = 1; n + 1 < N; ++n) {
    EXPECT_NEAR(dv.CellVelocity(u, n), Q / dv.area[n], 1e-15) << n;
    EXPECT_NEAR(dv.MeanCellVelocity(u, n), Q / dv.area[n], 1e-15) << n;
  }
}

TEST(VaryingAreaDomain, AStructuredLayerIsRefused) {
  UserData data = Deck(Annulus);
  std::string error;
  ASSERT_TRUE(data.EvaluateAllExpressions(error) && data.PerformChecks(error)) << error;
  data.bed.layers_.layers_[1].kind_ = LayerKind::Monolith;
  Equations eq;
  EXPECT_THROW(data.Initialise(eq), std::invalid_argument);
}

TEST(VaryingAreaDomain, ACloneKeepsTheProfile) {
  UserData data = Deck(Annulus);
  const UserData copy = data.Clone();
  ASSERT_FALSE(copy.bed.HasUniformArea());
  EXPECT_EQ(copy.bed.GetAreaAt(0.3), Annulus(0.3));
  EXPECT_TRUE(Deck({}).Clone().bed.HasUniformArea());
}

}  // namespace
}  // namespace adsim
