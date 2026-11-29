/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Maxwell-Stefan diffusion of an ideal-gas mixture in the molar-average frame,
// written as generalised Fick matrices (Taylor and Krishna, Multicomponent
// Mass Transfer, Wiley 1993, sections 2.1 and 3.2).
//
// The Maxwell-Stefan relations of n components with binary diffusivities D_ij,
//   -c grad y_i = sum_{j != i} (y_j J_i - y_i J_j) / D_ij,   sum_i J_i = 0,
// have n - 1 independent equations. With component n as the reference they
// give the n - 1 fluxes as J = -c [D] grad y, with [D] = [B]^-1 and
//   B_ii = y_i / D_in + sum_{k != i} y_k / D_ik,
//   B_ij = -y_i (1 / D_ij - 1 / D_in)      (i != j, both < n),
// and J_n = -sum_{i<n} J_i. The fluxes do not depend on which component is
// the reference (a different choice changes [D] by a constant similarity
// transformation), provided the gradients sum to zero.
//
// Used by the Maxwell-Stefan closure of the per-component axial dispersion
// (SetDispersionClosureForTesting, adsorbent_equations.h). All matrices are
// dense, row-major and of size m x m with m = n - 1.

namespace adsim {

	// An axial dispersion coefficient as a function of the molecular
	// diffusivity D,
	//   D_ax(D) = alpha D + beta + gamma / (delta + epsilon D),
	// the last term only when gamma != 0. Every per-component correlation has
	// this form (IDispersionModel::Form): Ruthven and Wakao-Funazkri are
	// affine in D, Edwards-Richardson adds the blending term and Taylor-Aris
	// the term in 1 / D. Of a matrix [D] it is the matrix function
	//   alpha [D] + beta I + gamma (delta I + epsilon [D])^-1,
	// so the mechanical part (beta, and gamma at fixed [D]) acts on every
	// component alike and only the molecular part couples them.
	//
	// ASSUMPTION. For the affine correlations this is the linear-dispersion
	// split of volume averaging (Quintard, Bletzacker, Chenu and Whitaker,
	// Chem. Eng. Sci. 61 (2006) 2643: the molecular diffusion matrix plus a
	// mechanical term times I). The Taylor-Aris form [D] + c [D]^-1 and the
	// matrix form of the Edwards-Richardson blending term are applied by
	// analogy and are not taken from a derivation; check them against the
	// multicomponent Taylor-dispersion literature (e.g. Taylor and Krishna,
	// Multicomponent Mass Transfer, 1993) before relying on them.
	struct DispersionForm {
		double alpha = 0.0;
		double beta = 0.0;
		double gamma = 0.0;
		double delta = 0.0;
		double epsilon = 0.0;

		double Scalar(double D) const {
			return alpha * D + beta + (gamma != 0.0 ? gamma / (delta + epsilon * D) : 0.0);
		}
	};

	// The generalised Fick matrix [D] (m x m, m = n - 1) of an ideal-gas
	// mixture of n >= 2 components with mole fractions y (n values, summing to
	// 1) and binary diffusivities D_ij (n x n, row-major, symmetric; the
	// diagonal is not read). Component n - 1 (the last) is the reference.
	// Binary: [D] = D_12. Trace component i: D_ii -> 1 / sum_k y_k / D_ik
	// (Blanc's law) and the off-diagonal entries of row i -> 0. Equal D_ij:
	// [D] = D I. Throws std::invalid_argument for n < 2.
	void MaxwellStefanFickMatrix(const double* y, const double* D_ij, int n, double* D_out);

	// The dispersion matrix of `form` at the molecular diffusivity matrix D
	// (m x m): alpha D + beta I + gamma (delta I + epsilon D)^-1, into out.
	void DispersionMatrix(const DispersionForm& form, const double* D, int m, double* out);

	// The face value of a transport-coefficient matrix between two cells: the
	// matrix form of the cell-width-weighted harmonic mean,
	//   K_f = (w_a K_a^-1 + w_b K_b^-1)^-1,   w_a + w_b = 1,
	// the conductance of the two half cells in series. K_a itself when
	// K_a == K_b; for m = 1 it is the scalar harmonic mean. Returns false (and
	// leaves K_f zero) when either matrix is singular or not finite, or the
	// result is not finite; the dispersion closure then writes NaN fluxes.
	bool FaceMatrix(const double* K_a, double w_a, const double* K_b, double w_b, int m, double* K_f);

} // namespace adsim
