/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Cereal includes
#include <cereal/access.hpp>

#include "adsim/math/expression_param.h"


namespace adsim {

	struct FluidEquationOfState;

	// The flow law of a valve (append-only: the value is stored in decks).
	//   LINEAR      n = cv dp / 1e5 [mol/s] (the gas law of every deck before
	//               version 3 of the valve)
	//   LIQUID_ISA  the ISA / IEC 60534 law for an incompressible liquid:
	//               Q = N cv f(dp) / sqrt(SG p_u) [m3/s], n = Q C(T_up, P_up)
	//               (liquid decks only; see GetLiquidMolarFlowRate)
	enum class ValveLaw {
		LINEAR = 0,
		LIQUID_ISA = 1
	};

	static const char* ValveLawList[] = {
		"Linear",	// 0
		"Liquid (ISA)"	// 1
	};

	class Valve {
	public:
		double GetMolarFlowRate(double upstream_pressure, double downstream_pressure,
			double molar_mass, double upstream_temperature, double heat_capacity) const;

		// The LIQUID_ISA law, for an incompressible liquid (IEC 60534-2-1 in
		// US units):
		//   Q [m3/s] = N cv f(g) / sqrt(SG p_u),
		// with N = kIsaFlowUnit (1 US gal/min in m3/s), p_u = kIsaPressureUnit
		// (1 psi in Pa), cv in US gal/min/psi^0.5, SG = rho_up / kIsaReferenceDensity
		// and rho_up = C(T_up, P_up) M_mix the upstream liquid density from the
		// EOS. The molar flow is n = Q C(T_up, P_up). The square root of the
		// pressure drop is smoothed (IsaPressureFactor): without a check valve
		// g = dp; with one, g = CheckValvePressureDrop(dp). The sign of the flow
		// is that of dp = upstream - downstream: reverse flow when it is
		// negative. xt_ is not used. Returns the flow before the opening
		// fraction (the caller multiplies, as for the linear law).
		double GetLiquidMolarFlowRate(double upstream_pressure, double downstream_pressure,
			double upstream_temperature, double molar_mass, const FluidEquationOfState& eos,
			bool check_valve) const;

		// The flow of the valve's law (LINEAR or LIQUID_ISA). `eos` is the EOS
		// of the run; `check_valve` applies to LIQUID_ISA only (the linear law's
		// caller raises the downstream pressure instead, as before).
		double GetFlow(double upstream_pressure, double downstream_pressure, double molar_mass,
			double upstream_temperature, double heat_capacity, const FluidEquationOfState& eos,
			bool check_valve) const;

		// f(g) = g / (g^2 + delta^2)^(1/4), delta = kCheckValveBand: an odd,
		// smooth stand-in for sign(g) sqrt|g| with the finite slope
		// delta^(-1/2) at g = 0 (a bare square root has an infinite slope there,
		// which stalls IDA's Newton iteration when the flow passes through 0).
		// For |g| >= 100 delta it is sign(g) sqrt|g| to better than 3e-5.
		static double IsaPressureFactor(double g);

		static constexpr double kIsaFlowUnit = 6.30901964e-5;	// [m3/s] 1 US gal/min
		static constexpr double kIsaPressureUnit = 6894.757293168;	// [Pa] 1 psi
		static constexpr double kIsaReferenceDensity = 999.0;	// [kg/m3] water at 15.6 C (60 F)

		// Pressure drop that a check valve passes, smoothed over a band of
		// kCheckValveBand pascals: 0 for dp <= 0 (reverse flow is blocked),
		// exactly dp for dp >= kCheckValveBand, and the C1 cubic
		// 2 dp^2 / band - dp^3 / band^2 in between (monotonic, below dp).
		// A hard max(dp, 0) would put a kink in the boundary residual where
		// the flow decays through zero, and IDA's Newton iteration then
		// fails to converge there; the cubic keeps the residual
		// differentiable with a continuous slope, and passes the full flow
		// away from the closure.
		static double CheckValvePressureDrop(double dp);
		static constexpr double kCheckValveBand = 10.0;	// [Pa]

		// Opening fraction at `time` [s] from the start of the step: it
		// rises from opening_start_ to 1 over opening_ramp_time_ along the
		// C1 cubic s + (1 - s)(3x^2 - 2x^3), x = time / ramp, with a zero
		// slope at both ends of the ramp (a kink in the valve flow would
		// stall IDA's Newton iteration, as for the check valve). A ramp
		// time <= 0 or a start >= 1 gives 1: the valve is fully open for the
		// whole step. The flow of the valve law is cv_ times this fraction.
		double OpeningFraction(double time) const;
		static double OpeningFraction(double time, double start, double ramp_time);

		ValveLaw law_ = ValveLaw::LINEAR;	// version 3; older decks load as LINEAR
		ExpressionParam cv_{100};	// [USGPM]
		ExpressionParam xt_{0.53};	// [-]
		ExpressionParam opening_start_{1.0};		// [-] opening at the start of the step, in (0, 1]
		ExpressionParam opening_ramp_time_{0.0};	// [s] time to open fully; 0: open at once

		void EvaluateExpressions(const EvalContext& ctx) {
			cv_.Evaluate(ctx); xt_.Evaluate(ctx);
			opening_start_.Evaluate(ctx); opening_ramp_time_.Evaluate(ctx);
		}

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::make_nvp("CV", cv_),
				cereal::make_nvp("Xt", xt_)
			);
			// Version 2: the opening ramp. Older decks keep the defaults (fully open).
			if (version >= 2) {
				ar(
					cereal::make_nvp("Opening_Start", opening_start_),
					cereal::make_nvp("Opening_Ramp_Time", opening_ramp_time_)
				);
			}
			// Version 3: the flow law. Older decks keep the linear law.
			if (version >= 3) {
				ar(cereal::make_nvp("Law", law_));
			} else {
				law_ = ValveLaw::LINEAR;
			}
		}
	};

} // end adsim namespace

// Class versions live next to the inline serialize templates: every
// translation unit that saves or loads a deck must see the same numbers.
CEREAL_CLASS_VERSION(adsim::Valve, 3);
