/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <string>

// SUNDIALS includes
#include <ida/ida.h>


namespace adsim {

  class UserData;
  class RunContext;
  class Equations;
  class Bed;
  using Component = std::string; // Forward declaration - Component is std::string from fluid.h
  using AdsorbentID = std::size_t; // mirrors porous_media.h; identical typedef redeclaration is legal

  void UpdateConcentration(RunContext& context);
  void UpdateVelocity(RunContext& context);

  // Momentum coefficients of the Ergun face `face` (between cells face and
  // face + 1), such that the face velocity u solves
  //   P[face] - P[face + 1] = A u + B |u| u.
  // Returns false, leaving A and B untouched, for a Darcy (Kozeny-Carman or
  // Blake-Kozeny) face (no inertial resistance on either side), whose
  // residual keeps its legacy closed form. Interior faces take the two half-cells in series; a face
  // with a void cell on one side takes the bed-side cell over its full width
  // plus, on a void-bed (not ghost-void) face, the void region's resistance
  // coefficient, read from `bed`. `bed` may be null only for the two
  // boundary faces (0 and n_cells - 2), which never carry that resistance.
  // The viscosity and density of a boundary face are the interior
  // neighbour's, never a ghost cell's (see the implementation).
  bool ErgunFaceCoefficients(const Equations& state, const Bed* bed, int face, double& A, double& B);
  void UpdateTemperature(RunContext& context);
  void UpdateFluidTemperature(RunContext& context);
  void UpdateSolidTemperature(RunContext& context);
  void UpdateWallTemperature(RunContext& context);
  // Residual of the wall liquid film L_w (equations/wall_film.h); registered
  // only when Equations::HasWallFilm().
  void UpdateWallLiquidFilm(RunContext& context);
  // Residual of the liquid hold-up L on the solid (equations/wall_film.h);
  // registered only when Equations::HasLiquidHoldup().
  void UpdateLiquidHoldup(RunContext& context);
  void UpdateParticleHeatTransferCoefficient(RunContext& context);
  void UpdatePressure(RunContext& context);
  void UpdateMolarConcentration(RunContext& context, Component component);
  void UpdateAdsorbedConcentration(RunContext& context, AdsorbentID ads_id, Component component);
  void UpdateSlowAdsorbedConcentration(RunContext& context, AdsorbentID ads_id, Component component);
  void UpdateSlowMassTransferCoefficient(RunContext& context, AdsorbentID ads_id, Component component);
  void UpdateEquilibriumAdsorbedConcentration(RunContext& context, AdsorbentID ads_id, Component component);
  void UpdateMoleFraction(RunContext& context, Component component);
  void UpdateMoleFractionFaceUpwind(RunContext& context, Component component);
  void UpdateMoleFractionFaceWENO(RunContext& context, Component component);
  void UpdateMoleFractionFaceVanLeer(RunContext& context, Component component);
  // Dispatches to the scheme selected in the run's settings.advection_scheme_.
  void UpdateMoleFractionFace(RunContext& context, Component component);
  void UpdateMassTransferCoefficient(RunContext& context, AdsorbentID ads_id, Component component);
  void UpdateMolecularDiffusionCoefficient(RunContext& context, Component component);
  void UpdateTotalMoleFraction(RunContext& context);
  void UpdateFluidDensity(RunContext& context);
  void UpdateViscosity(RunContext& context);
  void UpdateHeatCapacity(RunContext& context);
  void UpdateSherwoodNumber(RunContext& context);
  void UpdateReynoldsNumber(RunContext& context);
  void UpdateSchmidtNumber(RunContext& context);
  void UpdateFluidThermalConductivity(RunContext& context);
  void UpdateAxialThermalConductivity(RunContext& context);
  void UpdateInternalHeatTransferCoefficient(RunContext& context);
  void UpdateExternalHeatTransferCoefficient(RunContext& context);
  void UpdateMolarMass(RunContext& context);
  void UpdateVolumetricFlowRate(RunContext& context);
  void UpdateMolarFlowRate(RunContext& context);
  void UpdateMassSource(RunContext& context);
  void UpdateEnergySource(RunContext& context);
  void UpdateApproachToFluidisation(RunContext& context);
  void UpdatePressureGradient(RunContext& context);
  void UpdateComponentMassSource(RunContext& context, Component component);
  void UpdateComponentEnergySource(RunContext& context, Component component);
  void UpdateAxialDispersionCoefficient(RunContext& context);
  // D_ax,i of one component (Equations::component_axial_dispersion), and the
  // per-face drift sums of the corrected dispersive flux
  // (Equations::dispersion_drift). Registered only when
  // Equations::PerComponentDispersion().
  void UpdateComponentAxialDispersion(RunContext& context, Component component);
  void UpdateDispersionDrift(RunContext& context);
  // TESTING ONLY. The closure of the per-component dispersive flux through an
  // interior face (only when Equations::PerComponentDispersion()):
  //  - kRamshaw (the default): k_i,f (y_i,b - y_i,a) - y^_i,f S_f, Fick's law
  //    of each component with the drift correction (Ramshaw 1990, molar
  //    frame), so the fluxes sum to zero.
  //  - kFick: Fick's law of each component alone, k_i,f (y_i,b - y_i,a). The
  //    fluxes no longer sum to zero, and the mole fractions stop summing to 1
  //    (test_per_component_dispersion.cpp, check 6).
  //  - kMaxwellStefan: the multicomponent (Maxwell-Stefan) flux. In each cell
  //    the generalised Fick matrix [D] of the molecular diffusion
  //    (MaxwellStefanFickMatrix, from the binary D_ij of the cell) goes
  //    through the layer's dispersion correlation as a matrix function
  //    (IDispersionModel::Form, DispersionMatrix); the face matrix of eb [D_ax]
  //    is the half cells in series (FaceMatrix), and it acts on the face
  //    differences of the mole fractions, first made to sum to zero
  //    (dy_i - y^_i,f sum_j dy_j). The last component's flux is minus the sum
  //    of the others. The fluxes sum to zero to round-off. Binary: the same
  //    flux as kRamshaw. The kinetic models keep Wilke's D_m,i.
  // Set per model (ModelOptions::dispersion_closure, model_options.h; the
  // setter ModelOptions::SetDispersionClosureForTesting) and read by the
  // residuals from the UserData they evaluate.
  enum class DispersionClosure { kRamshaw, kFick, kMaxwellStefan };
  // The reaction fields of the state (Equations::reaction_heat and its
  // siblings): per interior non-void cell, per solid present, per reaction,
  // the intrinsic rate at the cell's gas composition and pressure and the
  // catalyst temperature (T in LTE and isothermal runs, Ts in LTNE) times the
  // effectiveness factor, accumulated into the component sources and the
  // heat of reaction. Registered only for a deck with reactions.
  void UpdateReactions(RunContext& context);

} // end adsim namespace
