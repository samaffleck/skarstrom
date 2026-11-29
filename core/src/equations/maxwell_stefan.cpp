/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/equations/maxwell_stefan.h"


namespace adsim {

	namespace {
		using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
		using ConstMap = Eigen::Map<const RowMatrix>;
		using Map = Eigen::Map<RowMatrix>;
	} // namespace

	void MaxwellStefanFickMatrix(const double* y, const double* D_ij, int n, double* D_out) {
		if (n < 2) throw std::invalid_argument("MaxwellStefanFickMatrix: needs at least two components");
		const int m = n - 1;
		const int ref = n - 1;
		auto inv_d = [&](int i, int j) { return 1.0 / D_ij[i * n + j]; };

		RowMatrix B(m, m);
		for (int i = 0; i < m; ++i) {
			double diag = y[i] * inv_d(i, ref);
			for (int k = 0; k < n; ++k)
				if (k != i) diag += y[k] * inv_d(i, k);
			B(i, i) = diag;
			for (int j = 0; j < m; ++j)
				if (j != i) B(i, j) = -y[i] * (inv_d(i, j) - inv_d(i, ref));
		}
		Map(D_out, m, m) = B.partialPivLu().inverse();
	}

	void DispersionMatrix(const DispersionForm& form, const double* D, int m, double* out) {
		const ConstMap Dm(D, m, m);
		Map K(out, m, m);
		K = form.alpha * Dm;
		K.diagonal().array() += form.beta;
		if (form.gamma != 0.0) {
			RowMatrix A = form.epsilon * Dm;
			A.diagonal().array() += form.delta;
			K += form.gamma * A.partialPivLu().inverse();
		}
	}

	bool FaceMatrix(const double* K_a, double w_a, const double* K_b, double w_b, int m, double* K_f) {
		const ConstMap Ka(K_a, m, m);
		const ConstMap Kb(K_b, m, m);
		Map Kf(K_f, m, m);
		if (!Ka.allFinite() || !Kb.allFinite()) {
			Kf.setZero();
			return false;
		}
		if (Ka == Kb) {
			Kf = Ka;
			return true;
		}
		Kf.setZero();
		const auto lu_a = Ka.fullPivLu();
		const auto lu_b = Kb.fullPivLu();
		if (!lu_a.isInvertible() || !lu_b.isInvertible()) return false;
		const RowMatrix R = w_a * lu_a.inverse() + w_b * lu_b.inverse();
		const auto lu_r = R.fullPivLu();
		if (!lu_r.isInvertible()) return false;
		const RowMatrix result = lu_r.inverse();
		if (!result.allFinite()) return false;
		Kf = result;
		return true;
	}

} // namespace adsim
