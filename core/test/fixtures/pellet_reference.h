/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Test-support reference solver: the steady, isothermal catalyst pellet with
// the full dusty-gas model (DGM). It is a measuring tool for the
// effectiveness models of objects/reaction.h, not part of the library.
//
// Problem. A pellet of shape s = 2 (sphere), 1 (cylinder) or 0 (slab), of
// radius or half-thickness R, xi = r / R in [0, 1]. The unknowns are the
// partial pressures p_i(xi) of every gas component. For each component
//
//   (1 / xi^s) d/dxi (xi^s N_i) = R rho_p sum_r nu_ri r_r(p, T),
//
// with N_i (per unit area, outward > 0) from dusty_gas::FluxesFromGradients:
// molecular (Stefan-Maxwell) + Knudsen + viscous flux at the local state,
// with the gradients (1 / R) dp_i / dxi. Symmetry at xi = 0 and p_i(1) =
// p_i,surface. P = sum p_i varies inside the pellet. The rates are those of
// the Reaction objects (Reaction::IntrinsicRate), every reaction of the solid
// at once, each with its own rate law.
//
// Transport (scaled as Reaction::DustyGasModulus scales it): D^e_ij = (eps_p
// / tau) D_ij P_table / P (D_ij P constant), D^e_K,i = (eps_p / tau) D_K,i(r_p,
// T, M_i), B0 = PoreTransport::permeability or (eps_p / tau) r_p^2 / 8. The
// variants:
//   Full      the full DGM with that B0;
//   Isobaric  B0 -> infinity: P = P_surface everywhere, and the viscous
//             velocity V of each face is an extra unknown (the rhs of the
//             kernel gets y_i P V / D^e_K,i, the finite limit of
//             y_i beta_i grad P), closed by sum_i p_i = P_surface per cell;
//   FinePore  B0 = 0 (no viscous flux).
//
// Method. Conservative finite volumes, cell-centred, on a grid graded towards
// the surface (cell sizes in geometric progression), the face state linearly
// interpolated between the cell centres and the face gradient from the two
// centres (the surface face from the last centre and the surface state). The
// unknowns are the deviations from the surface state, (p_i - p_i,s) / P_s, so
// that the face gradients keep their digits where the viscous flux is stiff.
// Newton with a finite-difference block-tridiagonal Jacobian (cell k couples
// only to k - 1 and k + 1), solved by block Thomas elimination with dense LU
// blocks, damped by the natural monotonicity test (Deuflhard), which does not
// depend on the very different scales of the rows. Continuation in a rate
// scale lambda from 0 to 1 when the direct solve fails: the step halves on a
// failure and doubles after a success, at most `max_continuation_steps`
// accepted steps. Richardson extrapolation from two grids (n and 2 n cells,
// the same grading map): accepted when the two eta of every reaction differ
// by less than `richardson_tolerance` (relative), and the extrapolated value
// eta_2n + (eta_2n - eta_n) / 3 is reported. When the first pair misses the
// tolerance, one more level (4 n) is tried. A failure to converge is reported
// as a failure (`converged` false), never as a number.
//
// Limits of use: the DGM without a Knudsen term is singular in the total flux,
// and a very large B0 (beta = B0 P / (mu D_K) above about 1e4) makes the
// finite-difference Jacobian too coarse; both appear as a failure to converge.
//
// Output per reaction: eta_r = integral r_r dV / (V r_r(surface)).

#include <string>
#include <vector>

#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/reaction.h"

namespace adsim::test {

  enum class PelletTransport {
    Full,      // the full DGM, B0 from PoreTransport
    Isobaric,  // B0 -> infinity, grad P = 0
    FinePore   // B0 = 0
  };

  struct PelletProblem {
    // The reactions of one solid. Each must have a rate; none may name an
    // adsorbed species.
    std::vector<Reaction*> reactions;
    // Components (their order is the order of the profiles), molar masses,
    // D_ij at `pores.pressure`, eps_p / tau, r_p, B0 and viscosity. The
    // `viscous_flow` flag is ignored: `transport` selects the variant.
    PoreTransport pores;
    PelletTransport transport = PelletTransport::Full;
    ParticleGeometry::Shape shape = ParticleGeometry::Shape::Sphere;
    double radius = 0.0;            // R: radius (sphere, cylinder) or half-thickness (slab) [m]
    double particle_density = 0.0;  // rho_p [kg/m3]
    // Surface state: T [K], P [Pa] and the mole fractions (by component).
    ReactionState surface;
  };

  struct PelletOptions {
    int cells = 200;                 // cells of the first grid (then 2x, 4x)
    // Ratio of neighbouring cell sizes on the first grid (< 1: smaller
    // outward). 0.97 over 200 cells: the outer cell is 2e-3 of the inner one.
    // (0.9 over 200 cells gives 1e-9, where round-off swamps the gradients.)
    double grading = 0.97;
    double richardson_tolerance = 1e-4;
    bool extra_level = true;         // try 4 n cells when n / 2 n miss the tolerance
    int max_continuation_steps = 20;
    int max_newton_iterations = 30;
    double newton_tolerance = 1e-10; // on the scaled update (p / P_surface)
  };

  struct PelletProfile {
    std::vector<double> xi;                // cell centres [-]
    std::vector<std::vector<double>> p;    // p[i][k]: component i at cell k [Pa]
    std::vector<double> P;                 // total pressure [Pa]
  };

  struct PelletSolution {
    bool converged = false;
    std::string message;                   // why it failed, else empty
    std::vector<double> eta;               // per reaction, extrapolated
    std::vector<double> eta_coarse;        // per reaction, on the coarse grid of the accepted pair
    std::vector<double> eta_fine;          // per reaction, on the accepted pair's fine level
    std::vector<double> surface_rate;      // r_r at the surface state [mol/(kg s)]
    int cells = 0;                         // cells of the accepted fine grid
    double richardson_difference = 0.0;    // max_r |eta_fine - eta_coarse| / |eta_fine|
    // max_i |A_s N_i,s - R sum_k V_k sigma_i,k| / max(|A_s N_i,s|, ...) on the
    // fine grid: the discrete balance of the whole pellet.
    double closure_error = 0.0;
    double surface_flux_eta = 0.0;         // eta of the first reaction from the key reactant's surface flux (one reaction)
    int newton_iterations = 0;             // over all grids and continuation steps
    int continuation_steps = 0;            // accepted lambda steps over all grids
    PelletProfile profile;                 // on the fine grid
  };

  // Solve the pellet. Throws std::invalid_argument for an inconsistent
  // problem (no reactions, a component missing, a non-positive size).
  PelletSolution SolvePellet(const PelletProblem& problem, const PelletOptions& options = {});

}  // namespace adsim::test
