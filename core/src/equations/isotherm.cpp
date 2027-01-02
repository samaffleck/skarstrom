/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/equation.h"
#include "adsim/objects/porous_media.h"
#include "adsim/math/constants.h"
#include "adsim/equations/equation_of_state.h"

#include <cmath>
#include <numbers>
#include <limits>
#include <memory>

#include "adsim/objects/component_properties.h"


namespace adsim {

  inline double softplus(double x, double tau) {
    // numerically stable softplus: smooth approximation to max(0, x)
    if (x > 40.0*tau) return x;
    if (x < -40.0*tau) return 0.0;
    return tau * std::log1p(std::exp(x / tau));
  }

  inline double safe_pow(double base, double exponent) {
    return std::exp(exponent * std::log(std::max(base, 1e-300)));
  }

  constexpr double kSoftplusTau = 1e-6;

  namespace {
    inline double ExpOverRT(double T, double q) {
      return std::exp(q / (constants::kIdealGasConstant * T));
    }

    // The water loading vector of the adsorbent, or null when the deck has no
    // water component (or the caller passed no loadings): the dry limit.
    const vec* WaterLoading(const IsothermUpdateParams& state) {
      if (!state.q_map) return nullptr;
      auto it = state.q_map->find(kCoadsorbedWaterComponent);
      return it == state.q_map->end() ? nullptr : &it->second.var;
    }

    // The water factors of a dual-site Langmuir component (DslWaterFactors)
    // at the adsorbed water loading q_w: the affinity multiplier
    // exp(-gamma2 q_w) and the two site multipliers 1 / (1 + lambda_k q_w^lambda3).
    struct DslWater { double aff = 1.0, f1 = 1.0, f2 = 1.0; };
    template <class P>
    inline DslWater DslWaterAt(double q_w, const P& p) {
      const double qw = q_w > 0.0 ? q_w : 0.0;
      const double x = std::pow(qw, static_cast<double>(p.lambda3));
      return { std::exp(-p.gamma2 * qw), 1.0 / (1.0 + p.lambda1 * x), 1.0 / (1.0 + p.lambda2 * x) };
    }

    // The loading expressions with their temperature-only factors passed in,
    // shared by the per-cell functions below and the Update loops (which
    // compute each factor once per cell and component), so both paths do the
    // same arithmetic in the same order.
    inline double HenryQ(double e, double P, double yi, const HenryIsothermParameters& ips) {
      return ips.k * P * yi * e;
    }
    inline double LangmuirQ(double e1, double P, double yi, const LangmuirIsothermParameters& ips) {
      return ips.m1 * ips.b1 * e1 * P * yi / (1 + ips.b1 * e1 * P * yi);
    }
    inline double DualSiteLangmuirQ(double e1, double e2, double P, double yi, const DualSiteLangmuirIsothermParameters& ips) {
      return (ips.m1 * ips.b1 * e1 * P * yi / (1 + ips.b1 * e1 * P * yi)) +
        (ips.m2 * ips.b2 * e2 * P * yi / (1 + ips.b2 * e2 * P * yi));
    }
    inline double LangmuirConcentrationQ(double e1, double ci, const LangmuirIsothermParametersConcentration& ips) {
      return ips.m1 * ips.b1 * e1 * ci / (1 + ips.b1 * e1 * ci);
    }
    inline double DualSiteLangmuirConcentrationQ(double e1, double e2, double ci, const DualSiteLangmuirIsothermParametersConcentration& ips) {
      return (ips.m1 * ips.b1 * e1 * ci / (1 + ips.b1 * e1 * ci)) +
        (ips.m2 * ips.b2 * e2 * ci / (1 + ips.b2 * e2 * ci));
    }
    // eB = exp(B2 / (R T)), eA = exp(A2 ((T / T_ref) - 1)).
    inline double Sips2Q(double eB, double eA, double T, double P, double yi, const Sips2IsothermParameters& ips) {
      double yi_pos = softplus(yi, kSoftplusTau);
      double b_i = ips.B1 * eB;
      double s_i = ips.C1 + ips.C2 * ((T / ips.T_ref) - 1);
      double z = safe_pow(b_i * P * yi_pos, s_i);
      double q_max = ips.A1 * eA;
      return q_max * z / (1 + z);
    }

    // Competitive Sips term z = (bP y)^s of extended_sips_2 and arrhenius_sips
    // near zero mole fraction (docs/isotherms.md, "Competitive Sips kinds near
    // zero mole fraction"). For s < 1 the power has an infinite slope at y = 0,
    // which the Newton iteration cannot linearise. Below kSipsTraceY0 it is
    // replaced by the quadratic in y that is zero at y = 0 and matches the
    // power's value and slope at y0 (C1):
    //     z = (bP y0)^s t ((2 - s) - (1 - s) t),   t = y / y0.
    // Exact for y >= y0; concave and increasing on [0, y0] for s < 1 (no
    // inflection, so the isotherm stays favourable), with the finite Henry slope
    // (2 - s)(bP y0)^s / y0 at y = 0. Below 0 (integrator excursions ahead of a
    // front) the slope is continued by (2 - s)(bP y0)^s tanh(t), which stays
    // bounded. y0 is 1000x the mole-fraction absolute tolerance (1e-8), so a
    // Newton correction near y = 0 sees an almost linear term. For s >= 2 the
    // quadratic would not be monotone, so the power is used, clipped at 0
    // (C1 there since its slope at 0 is 0).
    //
    // This replaces the former smooth step y^2 / (y^2 + 1e-6), which halved the
    // loading at y = 1e-3 and cut it by 1 % at y = 1e-2 (WP19-1).
    constexpr double kSipsTraceY0 = 1e-5;
    inline double SipsTraceTerm(double bP, double y, double s) {
      if (y >= kSipsTraceY0) return safe_pow(bP * y, s);
      if (s >= 2.0) return y > 0.0 ? safe_pow(bP * y, s) : 0.0;
      const double z0 = safe_pow(bP * kSipsTraceY0, s);
      const double t = y / kSipsTraceY0;
      if (y >= 0.0) return z0 * t * ((2.0 - s) - (1.0 - s) * t);
      return z0 * (2.0 - s) * std::tanh(t);
    }
    // eX = exp(x (1 - T / T_0)), eH = exp(dH0 / (R T_0) (T_0 / T - 1)).
    inline double Toth2Q(double eX, double eH, double T, double P, double yi, const Toth2IsothermParameters& ips) {
      // y~ = softplus(y) only inside the power; the linear factor uses y
      // itself, so q = 0 at y = 0 (see Toth below).
      double yi_pos = softplus(yi, kSoftplusTau);
      double qs = ips.q_sat * eX;
      double b = ips.b0 * eH;
      double w = ips.w0 + ips.alpha * (1 - ips.T_0 / T);
      double bp = b * P * yi_pos;
      double bpv = safe_pow(bp, w);
      double denom = safe_pow(1 + bpv, (1 / w));
      return qs * (b * P * yi) / denom;
    }
  } // namespace

	void IsothermFunction::Henry(double& qi, double T, double P, double yi, const HenryIsothermParameters& ips) {
		qi = HenryQ(std::exp(ips.Q / (constants::kIdealGasConstant * T)), P, yi, ips);
	}

	void IsothermFunction::Langmuir(double& qi, double T, double P, double yi, const LangmuirIsothermParameters& ips) {
		const double e1 = std::exp(ips.q1 / (constants::kIdealGasConstant * T));
		qi = LangmuirQ(e1, P, yi, ips);
	}
	
	void IsothermFunction::AntiLangmuir(double& qi, double T, double P, double yi, const AntiLangmuirIsothermParameters& ips) {
		qi = ips.a * P * yi / (1 - ips.b * P * yi);
	}
	
	void IsothermFunction::Freundlich(double& qi, double T, double P, double yi, const FreundlichIsothermParameters& ips) {
		double yi_pos = softplus(yi, kSoftplusTau);
		qi = safe_pow(ips.a * P * yi_pos, (1 / ips.v));
	}

	void IsothermFunction::Freundlich_Concentration(double& qi, double T, double P, double yi,
	                                                const FreundlichConcentrationIsothermParameters& ips,
	                                                const FluidEquationOfState* eos) {
		const double yi_pos = softplus(yi, kSoftplusTau);
		const double ci = eos && eos->liquid ? eos->liquid_eos.ConcentrationOf(P, T, yi_pos)
		                                     : EquationOfState::ConcentrationOf(P, T, yi_pos);
		qi = ips.K_f * safe_pow(ci, ips.n);
	}

	void IsothermFunction::Sips(double& qi, double T, double P, double yi, const SipsIsothermParameters& ips) {
		double yi_pos = softplus(yi, kSoftplusTau);
		double z = safe_pow(ips.b * P * yi_pos, (1 / ips.v));
		qi = ips.q_sat * z / (1 + z);
	}

	void IsothermFunction::Sips2(double& qi, double T, double P, double yi, const Sips2IsothermParameters& ips) {
		const double& R = constants::kIdealGasConstant;
    const double eB = std::exp(ips.B2 / (R * T));
    const double eA = std::exp(ips.A2 * ((T / ips.T_ref) - 1));
    qi = Sips2Q(eB, eA, T, P, yi, ips);
	}

	void IsothermFunction::ExtendedSips2(double& qi, double T, double P, double yi, const Sips2IsothermParameters& ips) {
		// Same arithmetic as ExtendedSips2Isotherm::UpdateAll with one component.
		const double& R = constants::kIdealGasConstant;
		const double b_i = ips.B1 * std::exp(ips.B2 / (R * T));
		const double s_i = ips.C1 + ips.C2 * ((T / ips.T_ref) - 1);
		const double z = SipsTraceTerm(b_i * P, yi, s_i);
		const double q_max = ips.A1 * std::exp(ips.A2 * ((T / ips.T_ref) - 1));
		qi = q_max * z / (1 + z);
	}

	void IsothermFunction::ArrheniusSips(double& qi, double T, double P, double yi, const ArrheniusSipsIsothermParameters& ips) {
		const double R = constants::kIdealGasConstant;
		// Extract to plain doubles first so all arithmetic is numeric (not built
		// up as symbolic ExpressionParam operations).
		const double a = ips.n_inf_a, b = ips.n_inf_b;
		const double A = ips.k_A, B = ips.k_B;
		const double c_ref = ips.c_ref, c_amp = ips.c_amp, c_beta = ips.c_beta, c_Tref = ips.c_Tref;
		const double n_inf = a * std::exp(b / (R * T));
		const double k_i = A * std::exp(B / (R * T));
		const double c_i = c_ref + c_amp * (2.0 / std::numbers::pi) * std::atan(c_beta * (T - c_Tref));
		// The competitive term as ArrheniusSipsIsotherm::UpdateAll evaluates it.
		const double z = SipsTraceTerm(k_i * P, yi, c_i);
		qi = n_inf * z / (1 + z);
	}

	void IsothermFunction::DualSiteSips(double& qi, double T, double P, double yi, const DualSiteSipsIsothermParameters& ips) {
		double yi_pos = softplus(yi, kSoftplusTau);
		double z1 = safe_pow(ips.b1 * P * yi_pos, (1 / ips.v1));
		double z2 = safe_pow(ips.b2 * P * yi_pos, (1 / ips.v2));
		qi = ips.q_sat1 * z1 / (1 + z1) + ips.q_sat2 * z2 / (1 + z2);
	}
	
	void IsothermFunction::RedlichPeterson(double& qi, double T, double P, double yi, const RedlichPetersonIsothermParameters& ips) {
		double yi_pos = softplus(yi, kSoftplusTau);
		double z = safe_pow(ips.b * P * yi_pos, ips.v);
		qi = ips.a * P * yi_pos / (1 + z);
	}
	
	void IsothermFunction::Toth(double& qi, double T, double P, double yi, const TothIsothermParameters& ips) {
    // The smoothed y~ = softplus(y) keeps the power (b P y~)^v real, but the
    // linear factor b P y uses y itself: the loading is exactly 0 at y = 0 and
    // follows the Henry line through it, as the Langmuir kinds do. With
    // b P y~ in the numerator the isotherm held q > 0 at y = 0
    // (y~(0) = tau ln 2), so a component absent from the cycle took up and
    // released loading as the pressure and temperature swung, and its gas
    // mole fraction left zero by far more than the tolerance. Identical for
    // y > 40 tau, where y~ = y.
    double yi_pos = softplus(yi, kSoftplusTau);
    double bp = ips.b * P * yi_pos;
		double bpv = safe_pow(bp, ips.v);
		double denom = safe_pow(1 + bpv, (1 / ips.v));
		qi = ips.q_sat * (ips.b * P * yi) / denom;
	}

	void IsothermFunction::Toth2(double& qi, double T, double P, double yi, const Toth2IsothermParameters& ips) {
		const double& R = constants::kIdealGasConstant;
    const double eX = std::exp(ips.x * (1 - T / ips.T_0));
    const double eH = std::exp(ips.dH0 / (R * ips.T_0) * (ips.T_0 / T - 1));
		qi = Toth2Q(eX, eH, T, P, yi, ips);
	}

	void IsothermFunction::DualSiteLangmuir(double& qi, double T, double P, double yi, const DualSiteLangmuirIsothermParameters& ips) {
		const double e1 = std::exp(ips.q1 / (constants::kIdealGasConstant * T));
		const double e2 = std::exp(ips.q2 / (constants::kIdealGasConstant * T));
		qi = DualSiteLangmuirQ(e1, e2, P, yi, ips);
	}

	void IsothermFunction::Langmuir_Concentration(double& qi, double T, double P, double yi, const LangmuirIsothermParametersConcentration& ips) {
		double ci = EquationOfState::ConcentrationOf(P, T, yi);
		const double e1 = std::exp(ips.q1 / (constants::kIdealGasConstant * T));
		qi = LangmuirConcentrationQ(e1, ci, ips);
	}

	void IsothermFunction::DualSiteLangmuir_Concentration(double& qi, double T, double P, double yi, const DualSiteLangmuirIsothermParametersConcentration& ips) {
		double ci = EquationOfState::ConcentrationOf(P, T, yi);
		const double e1 = std::exp(ips.q1 / (constants::kIdealGasConstant * T));
		const double e2 = std::exp(ips.q2 / (constants::kIdealGasConstant * T));
		qi = DualSiteLangmuirConcentrationQ(e1, e2, ci, ips);
	}

  void IsothermFunction::DualSiteLangmuir(double& qi, double T, double P, double yi, double q_w, const DualSiteLangmuirIsothermParameters& ips) {
    if (!DslWaterFactors::Active(ips)) { DualSiteLangmuir(qi, T, P, yi, ips); return; }
    const DslWater w = DslWaterAt(q_w, ips);
    const double B1 = ips.b1 * ExpOverRT(T, ips.q1) * w.aff, B2 = ips.b2 * ExpOverRT(T, ips.q2) * w.aff;
    const double p = P * yi;
    qi = ips.m1 * B1 * p / (1 + B1 * p) * w.f1 + ips.m2 * B2 * p / (1 + B2 * p) * w.f2;
  }

  void IsothermFunction::DualSiteLangmuir_Concentration(double& qi, double T, double P, double yi, double q_w, const DualSiteLangmuirIsothermParametersConcentration& ips) {
    if (!DslWaterFactors::Active(ips)) { DualSiteLangmuir_Concentration(qi, T, P, yi, ips); return; }
    const DslWater w = DslWaterAt(q_w, ips);
    const double B1 = ips.b1 * ExpOverRT(T, ips.q1) * w.aff, B2 = ips.b2 * ExpOverRT(T, ips.q2) * w.aff;
    const double ci = EquationOfState::ConcentrationOf(P, T, yi);
    qi = ips.m1 * B1 * ci / (1 + B1 * ci) * w.f1 + ips.m2 * B2 * ci / (1 + B2 * ci) * w.f2;
  }

  void FreundlichIsotherm_Concentration::Update(IsothermUpdateParams& state) {
    auto& qi_sat = state.qi_sat_map.at(state.component).var;
    const auto& yi = state.yi_map.at(state.component).var;
    const auto& params = params_[state.component];
    const double K_f = params.K_f, n_exp = params.n;
    auto& T = state.T;
    auto& P = state.P;
    WithEquationOfState(state.EquationOfStateOrGas(), [&](const auto& eos) {
      for (int n = state.start_index; n <= state.end_index; ++n)
        qi_sat[n] = K_f * safe_pow(eos.ConcentrationOf(P[n], T[n], softplus(yi[n], kSoftplusTau)), n_exp);
    });
  }

  void InertIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    int start_index = state.start_index;
    int end_index = state.end_index; 
    for (int n = start_index; n <= end_index; ++n) {
      qi_sat[n] = 0.0;
    }
	}

	void HenryIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    const double Q = params.Q;
    for (int n = start_index; n <= end_index; ++n) {
      qi_sat[n] = HenryQ(ExpOverRT(T[n], Q), P[n], yi[n], params);
    }
	}

	void LangmuirIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    const double q1 = params.q1;
    for (int n = start_index; n <= end_index; ++n) {
      qi_sat[n] = LangmuirQ(ExpOverRT(T[n], q1), P[n], yi[n], params);
    }
	}

  void AntiLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (int n = start_index; n <= end_index; ++n) {
      IsothermFunction::AntiLangmuir(qi_sat[n], T[n], P[n], yi[n], params);
    }
  }

  void FreundlichIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (int n = start_index; n <= end_index; ++n) {
      IsothermFunction::Freundlich(qi_sat[n], T[n], P[n], yi[n], params);
    }
	}

  void SipsIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (int n = start_index; n <= end_index; ++n) {
      IsothermFunction::Sips(qi_sat[n], T[n], P[n], yi[n], params);
    }
	}
	
  void Sips2Isotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    const double R = constants::kIdealGasConstant;
    const double B2 = params.B2, A2 = params.A2, T_ref = params.T_ref;
    for (int n = start_index; n <= end_index; ++n) {
      const double eB = std::exp(B2 / (R * T[n]));
      const double eA = std::exp(A2 * ((T[n] / T_ref) - 1));
      qi_sat[n] = Sips2Q(eB, eA, T[n], P[n], yi[n], params);
    }
	}

  void DualSiteSipsIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (int n = start_index; n <= end_index; ++n) {
      IsothermFunction::DualSiteSips(qi_sat[n], T[n], P[n], yi[n], params);
    }
  }

  void RedlichPetersonIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (int n = start_index; n <= end_index; ++n) {
      IsothermFunction::RedlichPeterson(qi_sat[n], T[n], P[n], yi[n], params);
    }
	}

  void TothIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (int n = start_index; n <= end_index; ++n) {
      IsothermFunction::Toth(qi_sat[n], T[n], P[n], yi[n], params);
    }
	}

  void Toth2Isotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    const double R = constants::kIdealGasConstant;
    const double x = params.x, T_0 = params.T_0, dH0 = params.dH0;
    for (int n = start_index; n <= end_index; ++n) {
      const double eX = std::exp(x * (1 - T[n] / T_0));
      const double eH = std::exp(dH0 / (R * T_0) * (T_0 / T[n] - 1));
      qi_sat[n] = Toth2Q(eX, eH, T[n], P[n], yi[n], params);
    }
	}

  void DualSiteLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    if (DslWaterFactors::Active(params)) {
      const vec* q_w = WaterLoading(state);
      for (int n = start_index; n <= end_index; ++n)
        IsothermFunction::DualSiteLangmuir(qi_sat[n], T[n], P[n], yi[n], q_w ? (*q_w)[n] : 0.0, params);
      return;
    }
    const double q1 = params.q1, q2 = params.q2;
    for (int n = start_index; n <= end_index; ++n) {
      const double e1 = ExpOverRT(T[n], q1);
      const double e2 = ExpOverRT(T[n], q2);
      qi_sat[n] = DualSiteLangmuirQ(e1, e2, P[n], yi[n], params);
    }
	}

  void LangmuirIsotherm_Concentration::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    const double q1 = params.q1;
    WithEquationOfState(state.EquationOfStateOrGas(), [&](const auto& eos) {
      for (int n = start_index; n <= end_index; ++n) {
        double ci = eos.ConcentrationOf(P[n], T[n], yi[n]);
        qi_sat[n] = LangmuirConcentrationQ(ExpOverRT(T[n], q1), ci, params);
      }
    });
	}

  void DualSiteLangmuirIsotherm_Concentration::Update(IsothermUpdateParams& state) {
    auto& component = state.component;
    auto& qi_sat = state.qi_sat_map.at(component).var;
    auto& yi = state.yi_map.at(component).var;
    auto& T = state.T;
    auto& P = state.P;
    auto& params = params_[component];
    int start_index = state.start_index;
    int end_index = state.end_index;

    if (DslWaterFactors::Active(params)) {
      const vec* q_w = WaterLoading(state);
      for (int n = start_index; n <= end_index; ++n)
        IsothermFunction::DualSiteLangmuir_Concentration(qi_sat[n], T[n], P[n], yi[n], q_w ? (*q_w)[n] : 0.0, params);
      return;
    }
    const double q1 = params.q1, q2 = params.q2;
    WithEquationOfState(state.EquationOfStateOrGas(), [&](const auto& eos) {
      for (int n = start_index; n <= end_index; ++n) {
        double ci = eos.ConcentrationOf(P[n], T[n], yi[n]);
        const double e1 = ExpOverRT(T[n], q1);
        const double e2 = ExpOverRT(T[n], q2);
        qi_sat[n] = DualSiteLangmuirConcentrationQ(e1, e2, ci, params);
      }
    });
	}

  // --- Competitive isotherms --------------------------------------------------
  // Each class's UpdateAll evaluates every requested component of the adsorbent
  // in one pass so the per-cell denominators (sums over all components, in
  // params_ map order) are shared; the per-component Update is the same pass
  // for a single component, so both give bit-identical loadings.

  void ExtendedLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
  }

  void ExtendedLangmuirIsotherm::UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) {
    auto& T = state.T;
    auto& P = state.P;
    int start_index = state.start_index;
    int end_index = state.end_index;

    // Materialise params for every requested component first (matches the
    // operator[] insertion behaviour of the former per-component Update).
    for (const auto& comp : components) params_[comp];

    // Hoist map lookups out of the cell loop. The denominator terms iterate
    // params_ in map order: summation order is observable in the result.
    struct Term { const LangmuirIsothermParameters* p; const std::vector<double>* yi; double q1; double e = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_) {
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var, comp_params.q1 });
    }

    struct Output { const LangmuirIsothermParameters* p; const std::vector<double>* yi; std::vector<double>* qi_sat; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.yi_map.at(comp).var, &state.qi_sat_map.at(comp).var, idx });
    }

    for (int n = start_index; n <= end_index; ++n) {
      // Denominator over all components, keeping each exponential so every
      // output component reuses it with the original operation order.
      double denominator = 0.0;
      for (auto& t : terms) {
        t.e = ExpOverRT(T[n], t.q1);
        denominator += t.p->b1 * t.e * P[n] * (*t.yi)[n];
      }

      for (const auto& out : outputs) {
        const double e = terms[out.term_index].e;
        (*out.qi_sat)[n] = out.p->m1 * out.p->b1 * e * P[n] * (*out.yi)[n] / (1 + denominator);
      }
    }
  }

	void ExtendedDualSiteLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
	}

  void ExtendedDualSiteLangmuirIsotherm::UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) {
    auto& T = state.T;
    auto& P = state.P;
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (const auto& comp : components) params_[comp];

    struct Term { const DualSiteLangmuirIsothermParameters* p; const std::vector<double>* yi; double q1; double q2; double e1 = 0.0; double e2 = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_) {
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var, comp_params.q1, comp_params.q2 });
    }

    struct Output { const DualSiteLangmuirIsothermParameters* p; const std::vector<double>* yi; std::vector<double>* qi_sat; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.yi_map.at(comp).var, &state.qi_sat_map.at(comp).var, idx });
    }

    // With water factors (DslWaterFactors) the affinities carry exp(-gamma2 q_w)
    // and each site term 1 / (1 + lambda_k q_w^lambda3); without, the dry pass
    // below runs unchanged.
    bool water = false;
    for (const auto& t : terms) water = water || DslWaterFactors::Active(*t.p);
    if (water) {
      const vec* q_w = WaterLoading(state);
      std::vector<DslWater> w(terms.size());
      for (int n = start_index; n <= end_index; ++n) {
        double denominator1 = 0.0;
        double denominator2 = 0.0;
        for (size_t j = 0; j < terms.size(); ++j) {
          auto& t = terms[j];
          w[j] = DslWaterAt(q_w ? (*q_w)[n] : 0.0, *t.p);
          t.e1 = ExpOverRT(T[n], t.q1) * w[j].aff;
          t.e2 = ExpOverRT(T[n], t.q2) * w[j].aff;
          denominator1 += t.p->b1 * t.e1 * P[n] * (*t.yi)[n];
          denominator2 += t.p->b2 * t.e2 * P[n] * (*t.yi)[n];
        }
        for (const auto& out : outputs) {
          const auto& t = terms[out.term_index];
          const DslWater& wo = w[out.term_index];
          (*out.qi_sat)[n] =
            out.p->m1 * out.p->b1 * t.e1 * P[n] * (*out.yi)[n] / (1 + denominator1) * wo.f1 +
            out.p->m2 * out.p->b2 * t.e2 * P[n] * (*out.yi)[n] / (1 + denominator2) * wo.f2;
        }
      }
      return;
    }

    for (int n = start_index; n <= end_index; ++n) {
      double denominator1 = 0.0;
      double denominator2 = 0.0;
      for (auto& t : terms) {
        t.e1 = ExpOverRT(T[n], t.q1);
        t.e2 = ExpOverRT(T[n], t.q2);
        denominator1 += t.p->b1 * t.e1 * P[n] * (*t.yi)[n];
        denominator2 += t.p->b2 * t.e2 * P[n] * (*t.yi)[n];
      }

      for (const auto& out : outputs) {
        const auto& t = terms[out.term_index];
        (*out.qi_sat)[n] =
          out.p->m1 * out.p->b1 * t.e1 * P[n] * (*out.yi)[n] / (1 + denominator1) +
          out.p->m2 * out.p->b2 * t.e2 * P[n] * (*out.yi)[n] / (1 + denominator2);
      }
    }
  }

	void ExtendedLangmuirIsotherm_Concentration::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
	}

  void ExtendedLangmuirIsotherm_Concentration::UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) {
    auto& T = state.T;
    auto& P = state.P;
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (const auto& comp : components) params_[comp];

    struct Term { const LangmuirIsothermParametersConcentration* p; const std::vector<double>* yi; double q1; double e = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_) {
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var, comp_params.q1 });
    }

    struct Output { const LangmuirIsothermParametersConcentration* p; const std::vector<double>* yi; std::vector<double>* qi_sat; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.yi_map.at(comp).var, &state.qi_sat_map.at(comp).var, idx });
    }

    WithEquationOfState(state.EquationOfStateOrGas(), [&](const auto& eos) {
      for (int n = start_index; n <= end_index; ++n) {
        // Denominator over all components (using concentration)
        double denominator = 0.0;
        for (auto& t : terms) {
          double ci = eos.ConcentrationOf(P[n], T[n], (*t.yi)[n]);
          t.e = ExpOverRT(T[n], t.q1);
          denominator += t.p->b1 * t.e * ci;
        }

        for (const auto& out : outputs) {
          const double e = terms[out.term_index].e;
          double ci = eos.ConcentrationOf(P[n], T[n], (*out.yi)[n]);
          (*out.qi_sat)[n] = out.p->m1 * out.p->b1 * e * ci / (1 + denominator);
        }
      }
    });
  }

  void ExtendedDualSiteLangmuirIsotherm_Concentration::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
  }

  void ExtendedDualSiteLangmuirIsotherm_Concentration::UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) {
    auto& T = state.T;
    auto& P = state.P;
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (const auto& comp : components) params_[comp];

    struct Term { const DualSiteLangmuirIsothermParametersConcentration* p; const std::vector<double>* yi; double q1; double q2; double e1 = 0.0; double e2 = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_) {
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var, comp_params.q1, comp_params.q2 });
    }

    struct Output { const DualSiteLangmuirIsothermParametersConcentration* p; const std::vector<double>* yi; std::vector<double>* qi_sat; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.yi_map.at(comp).var, &state.qi_sat_map.at(comp).var, idx });
    }

    // Water factors: as in ExtendedDualSiteLangmuirIsotherm::UpdateAll.
    bool water = false;
    for (const auto& t : terms) water = water || DslWaterFactors::Active(*t.p);
    if (water) {
      const vec* q_w = WaterLoading(state);
      std::vector<DslWater> w(terms.size());
      WithEquationOfState(state.EquationOfStateOrGas(), [&](const auto& eos) {
        for (int n = start_index; n <= end_index; ++n) {
          double denominator1 = 0.0;
          double denominator2 = 0.0;
          for (size_t j = 0; j < terms.size(); ++j) {
            auto& t = terms[j];
            w[j] = DslWaterAt(q_w ? (*q_w)[n] : 0.0, *t.p);
            const double ci = eos.ConcentrationOf(P[n], T[n], (*t.yi)[n]);
            t.e1 = ExpOverRT(T[n], t.q1) * w[j].aff;
            t.e2 = ExpOverRT(T[n], t.q2) * w[j].aff;
            denominator1 += t.p->b1 * t.e1 * ci;
            denominator2 += t.p->b2 * t.e2 * ci;
          }
          for (const auto& out : outputs) {
            const auto& t = terms[out.term_index];
            const DslWater& wo = w[out.term_index];
            const double ci = eos.ConcentrationOf(P[n], T[n], (*out.yi)[n]);
            (*out.qi_sat)[n] =
              out.p->m1 * out.p->b1 * t.e1 * ci / (1 + denominator1) * wo.f1 +
              out.p->m2 * out.p->b2 * t.e2 * ci / (1 + denominator2) * wo.f2;
          }
        }
      });
      return;
    }

    WithEquationOfState(state.EquationOfStateOrGas(), [&](const auto& eos) {
      for (int n = start_index; n <= end_index; ++n) {
        // Denominators over all components (using concentration)
        double denominator1 = 0.0;
        double denominator2 = 0.0;
        for (auto& t : terms) {
          double ci = eos.ConcentrationOf(P[n], T[n], (*t.yi)[n]);
          t.e1 = ExpOverRT(T[n], t.q1);
          t.e2 = ExpOverRT(T[n], t.q2);
          denominator1 += t.p->b1 * t.e1 * ci;
          denominator2 += t.p->b2 * t.e2 * ci;
        }

        for (const auto& out : outputs) {
          const auto& t = terms[out.term_index];
          double ci = eos.ConcentrationOf(P[n], T[n], (*out.yi)[n]);
          (*out.qi_sat)[n] =
            out.p->m1 * out.p->b1 * t.e1 * ci / (1 + denominator1) +
            out.p->m2 * out.p->b2 * t.e2 * ci / (1 + denominator2);
        }
      }
    });
  }

	void ExtendedSips2Isotherm::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
	}

  void ExtendedSips2Isotherm::UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) {
    const double& R = constants::kIdealGasConstant;
    auto& T = state.T;
    auto& P = state.P;
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (const auto& comp : components) params_[comp];

    // Competitive Sips term z = (b_i P y_i)^{s_i}, continued below y = 1e-5
    // (SipsTraceTerm). eB = exp(B2 / (R T)) for this cell.
    auto get_z = [&](double temp, double press, double mf, double eB, const Sips2IsothermParameters& params) -> double {
      const double b_i = params.B1 * eB;
      const double s_i = params.C1 + params.C2 * ((temp / params.T_ref) - 1);
      return SipsTraceTerm(b_i * press, mf, s_i);
    };

    // Hoist map lookups out of the cell loop. The denominator terms iterate
    // params_ in map order, so the shared sum is bit-identical whichever
    // components are requested; each output component reuses its own z.
    struct Term { const Sips2IsothermParameters* p; const std::vector<double>* yi; double B2; double z = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_) {
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var, comp_params.B2 });
    }

    struct Output { const Sips2IsothermParameters* p; std::vector<double>* qi_sat; double A2; double T_ref; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.qi_sat_map.at(comp).var, p->A2, p->T_ref, idx });
    }

    for (int n = start_index; n <= end_index; ++n) {
      // Calculate denominator over all components
      double denominator = 0.0;
      for (auto& t : terms) {
        const double eB = std::exp(t.B2 / (R * T[n]));
        t.z = get_z(T[n], P[n], (*t.yi)[n], eB, *t.p);
        denominator += t.z;
      }

      for (const auto& out : outputs) {
        const double eA = std::exp(out.A2 * ((T[n] / out.T_ref) - 1));
        double q_max = out.p->A1 * eA;
        double z = terms[out.term_index].z;
        (*out.qi_sat)[n] = q_max * z / (1 + denominator);
      }
    }
  }

  // --- Arrhenius Sips (Schell/Casas 2012) -----------------------------------
  // Shared helpers: evaluate the temperature-dependent Sips parameters and the
  // competitive term z_i = (k_i·P·y_i)^{c_i}, continued below y = 1e-5 exactly
  // as in ExtendedSips2Isotherm (SipsTraceTerm), so the Jacobian stays finite as
  // a mole fraction passes through 0.
  namespace {

    inline double ArrSips_ninf(double T, const ArrheniusSipsIsothermParameters& p) {
      const double R = constants::kIdealGasConstant;
      const double a = p.n_inf_a, b = p.n_inf_b;
      return a * std::exp(b / (R * T));
    }
    inline double ArrSips_k(double T, const ArrheniusSipsIsothermParameters& p) {
      const double R = constants::kIdealGasConstant;
      const double A = p.k_A, B = p.k_B;
      return A * std::exp(B / (R * T));
    }
    inline double ArrSips_c(double T, const ArrheniusSipsIsothermParameters& p) {
      // c(T) = c_ref + c_amp·(2/π)·arctan(c_beta·(T − c_Tref)); c_amp = 0 → constant.
      const double c_ref = p.c_ref, c_amp = p.c_amp, c_beta = p.c_beta, c_Tref = p.c_Tref;
      return c_ref + c_amp * (2.0 / std::numbers::pi) * std::atan(c_beta * (T - c_Tref));
    }
    inline double ArrSips_z(double T, double P, double mf,
                            const ArrheniusSipsIsothermParameters& p) {
      const double k_i = ArrSips_k(T, p);
      const double c_i = ArrSips_c(T, p);
      return SipsTraceTerm(k_i * P, mf, c_i);
    }
  } // namespace

  // --- Extended Langmuir-Freundlich (Yang 1987; toPSAil) ----------------------
  // z_i = b_i (P y_i / P_ref)^{n_i}. For n < 1 the power has an infinite slope at
  // y = 0; it is continued below y = 1e-5 exactly as the competitive Sips kinds
  // are (SipsTraceTerm with bP = P / P_ref, s = n), so the isotherm is exact for
  // y >= 1e-5 and has a finite Henry slope below. SipsTraceTerm also covers
  // n >= 2, so the temperature-dependent n needs no special case.
  namespace {
    inline double Elf_qs(double T, const ExtendedLangmuirFreundlichIsothermParameters& p) {
      const double k1 = p.k1, k2 = p.k2;
      return k1 + k2 * T;
    }
    inline double Elf_z(double T, double P, double mf, const ExtendedLangmuirFreundlichIsothermParameters& p) {
      const double k3 = p.k3, k4 = p.k4, k5 = p.k5, k6 = p.k6, P_ref = p.P_ref;
      const double b = k3 * std::exp(k4 / T);
      const double n = 1.0 / (k5 + k6 / T);
      return b * SipsTraceTerm(P / P_ref, mf, n);
    }
  } // namespace

  void IsothermFunction::ExtendedLangmuirFreundlich(double& qi, double T, double P, double yi,
                                                    const ExtendedLangmuirFreundlichIsothermParameters& ips) {
    const double z = Elf_z(T, P, yi, ips);
    qi = Elf_qs(T, ips) * z / (1.0 + z);
  }

  void ExtendedLangmuirFreundlichIsotherm::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
  }

  void ExtendedLangmuirFreundlichIsotherm::UpdateAll(IsothermUpdateParams& state,
                                                     const std::vector<std::string>& components) {
    auto& T = state.T;
    auto& P = state.P;
    const int start_index = state.start_index;
    const int end_index = state.end_index;

    for (const auto& comp : components) params_[comp];

    // The denominator iterates params_ in map order (bit-identical whichever
    // components are requested), as the other competitive kinds do.
    struct Term { const ExtendedLangmuirFreundlichIsothermParameters* p; const std::vector<double>* yi; double z = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_)
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var });

    struct Output { const ExtendedLangmuirFreundlichIsothermParameters* p; std::vector<double>* qi_sat; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.qi_sat_map.at(comp).var, idx });
    }

    for (int n = start_index; n <= end_index; ++n) {
      double denominator = 0.0;
      for (auto& t : terms) {
        t.z = Elf_z(T[n], P[n], (*t.yi)[n], *t.p);
        denominator += t.z;
      }
      for (const auto& out : outputs)
        (*out.qi_sat)[n] = Elf_qs(T[n], *out.p) * terms[out.term_index].z / (1.0 + denominator);
    }
  }

  void ArrheniusSipsIsotherm::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
  }

  void ArrheniusSipsIsotherm::UpdateAll(IsothermUpdateParams& state,
                                        const std::vector<std::string>& components) {
    auto& T = state.T;
    auto& P = state.P;
    int start_index = state.start_index;
    int end_index = state.end_index;

    for (const auto& comp : components) params_[comp];

    // Hoist map lookups; iterate params_ in map order for a shared denominator
    // that is bit-identical whichever components are requested.
    struct Term { const ArrheniusSipsIsothermParameters* p; const std::vector<double>* yi; double z = 0.0; };
    std::vector<Term> terms;
    terms.reserve(params_.size());
    for (const auto& [comp, comp_params] : params_) {
      terms.push_back({ &comp_params, &state.yi_map.at(comp).var });
    }

    struct Output { const ArrheniusSipsIsothermParameters* p; std::vector<double>* qi_sat; size_t term_index; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components) {
      const auto* p = &params_.at(comp);
      size_t idx = 0;
      while (idx < terms.size() && terms[idx].p != p) ++idx;
      outputs.push_back({ p, &state.qi_sat_map.at(comp).var, idx });
    }

    for (int n = start_index; n <= end_index; ++n) {
      double denominator = 0.0;
      for (auto& t : terms) {
        t.z = ArrSips_z(T[n], P[n], (*t.yi)[n], *t.p);
        denominator += t.z;
      }

      for (const auto& out : outputs) {
        const double n_inf = ArrSips_ninf(T[n], *out.p);
        const double z = terms[out.term_index].z;
        (*out.qi_sat)[n] = n_inf * z / (1 + denominator);
      }
    }
  }

  // --- GAB (Guggenheim-Anderson-de Boer) -------------------------------------

  namespace {
    // The saturation curve of a component: the vapour-pressure ancillary of
    // the generated table (component_properties.h) and the triple and critical
    // points. Null for a component the table does not have or without an
    // ancillary: the saturation pressure is then NaN.
    const ComponentProperties* SaturationCurveFor(const std::string& component) {
      const ComponentProperties* c = FindComponentProperties(component);
      return c && c->p_sat.valid ? c : nullptr;
    }

    // Above T_c, p_c; below 0.75 T_triple, the value at 0.75 T_triple.
    double SaturationPressureOn(const ComponentProperties* curve, double T) {
      if (!curve || !(T > 0.0)) return std::numeric_limits<double>::quiet_NaN();
      if (T >= curve->T_critical) return curve->p_critical;
      const double Tc = std::max(T, 0.75 * curve->T_triple);
      return curve->p_sat.Evaluate(Tc);
    }

    inline double GabExact(double A, double K, double C, double x) {
      const double u = 1.0 - K * x;              // pole at K x = 1
      const double v = 1.0 + (C - 1.0) * K * x;  // = 1 - K x + C K x
      return A * x / (u * v);
    }
  } // namespace

  double SaturationPressure(const std::string& component, double T) {
    return SaturationPressureOn(SaturationCurveFor(component), T);
  }

  double GabLoading(double q_m, double C, double K, double x) {
    const double A = q_m * C * K;  // Henry slope dq/dx at x = 0
    if (!(x > 0.0)) return A * x;  // x <= 0 (and NaN passes through)
    const double x_c = K > kGabMaxKx ? kGabMaxKx / K : 1.0;
    if (x <= x_c) return GabExact(A, K, C, x);
    // Linear continuation with the slope at x_c:
    //   dq/dx = A (u v + K x v - (C - 1) K x u) / (u v)^2.
    const double u = 1.0 - K * x_c;
    const double v = 1.0 + (C - 1.0) * K * x_c;
    const double q_c = A * x_c / (u * v);
    const double slope = A * (u * v + K * x_c * v - (C - 1.0) * K * x_c * u) / (u * u * v * v);
    return q_c + slope * (x - x_c);
  }

  GabConstants GabConstantsAt(double T, const GabIsothermParameters& p) {
    const double RT = constants::kIdealGasConstant * T;
    const double q_m0 = p.q_m0, dH_m = p.dH_m, C0 = p.C0, dH_C = p.dH_C, K0 = p.K0, dH_K = p.dH_K;
    return { q_m0 * std::exp(dH_m / RT), C0 * std::exp(dH_C / RT), K0 * std::exp(dH_K / RT) };
  }

  GabConstants GabConstantsAt(double T, const GabYoungIsothermParameters& p) {
    const double RT = constants::kIdealGasConstant * T;
    const double C_E = p.C_E, D = p.D, F = p.F, G = p.G, E10_A = p.E10_A, E10_B = p.E10_B;
    const double E1 = C_E - std::exp(D * T);
    const double E2_9 = F + G * T;
    const double E10 = E10_A + E10_B * T;
    return { p.q_m, std::exp((E1 - E10) / RT), std::exp((E2_9 - E10) / RT) };
  }

  void IsothermFunction::Gab(double& qi, double T, double P, double yi, double p_sat, const GabIsothermParameters& ips) {
    const GabConstants g = GabConstantsAt(T, ips);
    qi = GabLoading(g.q_m, g.C, g.K, P * yi / p_sat);
  }

  void IsothermFunction::GabYoung(double& qi, double T, double P, double yi, double p_sat, const GabYoungIsothermParameters& ips) {
    const GabConstants g = GabConstantsAt(T, ips);
    qi = GabLoading(g.q_m, g.C, g.K, P * yi / p_sat);
  }

  namespace {
    template <class Params>
    void UpdateGab(IsothermUpdateParams& state, const Params& params) {
      auto& qi_sat = state.qi_sat_map.at(state.component).var;
      const auto& yi = state.yi_map.at(state.component).var;
      const auto& T = state.T;
      const auto& P = state.P;
      const ComponentProperties* curve = SaturationCurveFor(state.component);
      for (int n = state.start_index; n <= state.end_index; ++n) {
        const GabConstants g = GabConstantsAt(T[n], params);
        qi_sat[n] = GabLoading(g.q_m, g.C, g.K, P[n] * yi[n] / SaturationPressureOn(curve, T[n]));
      }
    }
  } // namespace

  void GabIsotherm::Update(IsothermUpdateParams& state) {
    UpdateGab(state, params_[state.component]);
  }

  void GabYoungIsotherm::Update(IsothermUpdateParams& state) {
    UpdateGab(state, params_[state.component]);
  }

  // ---- CO2 kinds that read the adsorbed water loading --------------------------

  namespace {
    // One temperature-dependent Toth site of Young et al. (2021), Eqs. 1-4:
    // b = b0 exp(dH / (R T)) with no reference temperature. As in toth_2, the
    // power takes the floored partial pressure p~ = P softplus(y) and the
    // linear factor the partial pressure p = P y itself (zero loading at y = 0).
    inline double WadstSite(double T, double p, double p_pos, double T_0, double q_inf0, double chi,
                            double b0, double dH, double tau0, double alpha) {
      const double q_inf = q_inf0 * std::exp(chi * (1.0 - T / T_0));
      const double b = b0 * std::exp(dH / (constants::kIdealGasConstant * T));
      const double tau = tau0 + alpha * (1.0 - T_0 / T);
      return q_inf * (b * p) / safe_pow(1.0 + safe_pow(b * p_pos, tau), 1.0 / tau);
    }

    inline double TothWadstQ(double T, double P, double yi, double q_w, const TothWadstIsothermParameters& ips) {
      const double p = P * yi;
      const double p_pos = P * softplus(yi, kSoftplusTau);
      const double T_0 = ips.T_0;
      const double q_dry = WadstSite(T, p, p_pos, T_0, ips.q_inf_dry, ips.chi_dry, ips.b0_dry, ips.dH_dry,
                                     ips.tau0_dry, ips.alpha_dry);
      // exp(-A / q_w) -> 0 as q_w -> 0+ with every derivative, so the weight
      // is smooth at q_w = 0 and exactly 0 below.
      if (!(q_w > 0.0)) return q_dry;
      const double w_wet = std::exp(-ips.A / q_w);
      if (w_wet == 0.0) return q_dry;
      const double q_wet = WadstSite(T, p, p_pos, T_0, ips.q_inf_wet, ips.chi_wet, ips.b0_wet, ips.dH_wet,
                                     ips.tau0_wet, ips.alpha_wet);
      return (1.0 - w_wet) * q_dry + w_wet * q_wet;
    }

    inline double TothHumidQ(double T, double P, double yi, double q_w, const TothHumidIsothermParameters& ips) {
      const double R = constants::kIdealGasConstant;
      const double qw = q_w > 0.0 ? q_w : 0.0;
      const double T_0 = ips.T_0;
      const double qs = ips.q_sat * std::exp(ips.x * (1 - T / T_0)) / (1.0 - ips.gamma * qw);
      const double b = ips.b0 * std::exp(ips.dH0 / (R * T_0) * (T_0 / T - 1)) * (1.0 + ips.beta * qw);
      const double t = ips.w0 + ips.alpha * (1 - T_0 / T);
      // The smoothed y~ = softplus(y) keeps the power (b P y~)^t real, but
      // the linear factor b P y uses y itself: the loading is then exactly 0
      // at y = 0 and follows the Henry line q_s b P y / (1 + (b P y~)^t)^(1/t)
      // through it, as the Langmuir kinds do. With b P y~ in the numerator
      // the isotherm held q > 0 at y = 0 (y~(0) = tau ln 2), so a regenerated
      // bed drew the gas below y = 0 and the outlet carried a negative trace
      // flow of the component. Identical for y > 40 tau, where y~ = y.
      const double bp = b * P * softplus(yi, kSoftplusTau);
      return qs * (b * P * yi) / safe_pow(1 + safe_pow(bp, t), 1 / t);
    }


    template <class Params, class Fn>
    void UpdateWithWater(IsothermUpdateParams& state, const Params& params, Fn fn) {
      auto& qi_sat = state.qi_sat_map.at(state.component).var;
      const auto& yi = state.yi_map.at(state.component).var;
      const vec* q_w = WaterLoading(state);
      for (int n = state.start_index; n <= state.end_index; ++n)
        qi_sat[n] = fn(state.T[n], state.P[n], yi[n], q_w ? (*q_w)[n] : 0.0, params);
    }
  } // namespace

  void IsothermFunction::TothWadst(double& qi, double T, double P, double yi, double q_w, const TothWadstIsothermParameters& ips) {
    qi = TothWadstQ(T, P, yi, q_w, ips);
  }

  void IsothermFunction::TothHumid(double& qi, double T, double P, double yi, double q_w, const TothHumidIsothermParameters& ips) {
    qi = TothHumidQ(T, P, yi, q_w, ips);
  }

  void TothWadstIsotherm::Update(IsothermUpdateParams& state) {
    UpdateWithWater(state, params_[state.component], TothWadstQ);
  }

  void TothHumidIsotherm::Update(IsothermUpdateParams& state) {
    UpdateWithWater(state, params_[state.component], TothHumidQ);
  }

  // ---- CATSO: CO2 with the gas humidity (Grossmann et al. 2025) -----------------

  namespace {
    // One temperature-dependent Toth site of Grossmann et al. (2025), Eqs. 9-11.
    struct CatsoSite { double q_s, b, t; };
    inline CatsoSite CatsoSiteAt(double T, double T_0, double q_s0, double chi, double b0, double dH,
                                 double t0, double alpha) {
      const double R = constants::kIdealGasConstant;
      return { q_s0 * std::exp(chi * (1.0 - T / T_0)),
               b0 * std::exp(dH / (R * T_0) * (T_0 / T - 1.0)),
               t0 + alpha * (1.0 - T_0 / T) };
    }

    // Below this relative humidity the competitive water term (b_H2O x)^t is
    // continued linearly to 0 at x = 0: with t < 1 its slope is infinite at
    // x = 0, and a floor on x would bias the dry limit. Exact above.
    constexpr double kCatsoLinearX = 1e-6;

    inline double CatsoWaterTerm(double b_H2O, double x, double t) {
      if (!(x > 0.0)) return 0.0;  // x <= 0 (a Newton iterate) is dry
      if (x >= kCatsoLinearX) return safe_pow(b_H2O * x, t);
      return safe_pow(b_H2O * kCatsoLinearX, t) * (x / kCatsoLinearX);
    }

    // x_w is the water relative humidity (taken as 0 below 0). As in toth_2,
    // the Toth powers take the floored partial pressure p~ = P softplus(y) and
    // the linear factors the partial pressure P y itself (zero loading at y = 0).
    inline double TothCatsoQ(double T, double P, double yi, double x_w, const TothCatsoIsothermParameters& ips) {
      const double p = P * softplus(yi, kSoftplusTau);
      const double p_lin = P * yi;
      const double x = x_w > 0.0 ? x_w : 0.0;
      const CatsoSite d = CatsoSiteAt(T, ips.T_0_dry, ips.q_s0_dry, ips.chi_dry, ips.b0_dry, ips.dH_dry,
                                      ips.t0_dry, ips.alpha_dry);
      const double bp = d.b * p;
      // Eq. 15: water obstructs part of the dry sites (competitive term).
      const double q_comp = d.q_s * (d.b * p_lin) /
          safe_pow(1.0 + safe_pow(bp, d.t) + CatsoWaterTerm(ips.b_H2O, x, d.t), 1.0 / d.t);
      // Eqs. 16-18: new sites in proportion to the monolayer coverage Theta.
      const double S = ips.S, x_m = ips.x_m, K = ips.K;
      const double w = 1.0 / (1.0 + std::exp(-S * (x - x_m)));
      const double theta = (1.0 - w) * K * x + w;
      const CatsoSite s = CatsoSiteAt(T, ips.T_0_wet, ips.q_s0_wet, ips.chi_wet, ips.b0_wet, ips.dH_wet,
                                      ips.t0_wet, ips.alpha_wet);
      const double bpw = s.b * p;
      const double q_wet = theta * s.q_s * (s.b * p_lin) / safe_pow(1.0 + safe_pow(bpw, s.t), 1.0 / s.t);
      return q_comp + q_wet;
    }
  } // namespace

  void IsothermFunction::TothCatso(double& qi, double T, double P, double yi, double x_w,
                                   const TothCatsoIsothermParameters& ips) {
    qi = TothCatsoQ(T, P, yi, x_w, ips);
  }

  void TothCatsoIsotherm::Update(IsothermUpdateParams& state) {
    const auto& params = params_[state.component];
    auto& qi_sat = state.qi_sat_map.at(state.component).var;
    const auto& yi = state.yi_map.at(state.component).var;
    auto w = state.yi_map.find(kCoadsorbedWaterComponent);
    const vec* y_w = w == state.yi_map.end() ? nullptr : &w->second.var;
    const ComponentProperties* curve = y_w ? SaturationCurveFor(kCoadsorbedWaterComponent) : nullptr;
    for (int n = state.start_index; n <= state.end_index; ++n) {
      const double x_w = curve ? state.P[n] * (*y_w)[n] / SaturationPressureOn(curve, state.T[n]) : 0.0;
      qi_sat[n] = TothCatsoQ(state.T[n], state.P[n], yi[n], x_w, params);
    }
  }

  // ---- Multi-site Langmuir (Nitta et al. 1984) ------------------------------------

  double MultiSiteLangmuirSiteFactor(double v, double a) {
    return v <= 1.0 ? std::pow(v, a) : 1.0 + a * (v - 1.0);
  }

  namespace {
    // S = sum_{c_j < 0} a_j |c_j| above 1/2 is limited to f(S) = 1 - 1 / (4 S)
    // (C1 at 1/2, below 1). The factor f(S) / S on the negative c_j, and its
    // derivative in S.
    struct NegativeScale { double s = 1.0, ds = 0.0; };
    inline NegativeScale MultiSiteNegativeScale(int n, const double* c, const double* a) {
      double S = 0.0;
      for (int j = 0; j < n; ++j)
        if (c[j] < 0.0) S -= a[j] * c[j];
      if (!(S > 0.5)) return {};
      return { (1.0 - 0.25 / S) / S, (0.5 / S - 1.0) / (S * S) };
    }
  } // namespace

  double MultiSiteLangmuirVacancy(int n, double* c, const double* a, double* phi) {
    const double scale = MultiSiteNegativeScale(n, c, a).s;
    double sum = 0.0, slope = 1.0, a_max = 1.0;
    bool negative = false;
    for (int j = 0; j < n; ++j) {
      if (c[j] < 0.0) { c[j] *= scale; negative = true; }
      sum += c[j];
      slope += a[j] * c[j];  // g'(1), > 0 by the limit on the negative c_j
      a_max = std::max(a_max, a[j]);
    }
    auto finish = [&](double v) {
      for (int j = 0; j < n; ++j) phi[j] = MultiSiteLangmuirSiteFactor(v, a[j]);
      return v;
    };
    // g(v) = v - 1 + sum_j c_j phi_j(v), g(0) = -1, g(1) = sum. For sum <= 0 the
    // root is at v >= 1, where g is linear.
    if (!(sum > 0.0)) return finish(1.0 - sum / slope);  // NaN passes through
    // For c_j >= 0 and a_j >= 1, g is increasing and convex, and the root is
    // below both the Newton step from v = 1 and sum^(-1/a_max) (from
    // sum v^a_max <= 1 - v <= 1).
    double v = 1.0 - sum / slope;
    if (!negative && sum > 1.0) v = std::min(v, std::pow(sum, -1.0 / a_max));
    double lo = 0.0, hi = 1.0;  // g(lo) < 0 <= g(hi)
    if (!(v > lo && v < hi)) v = 0.5;
    for (int it = 0; it < 200; ++it) {
      const double lv = std::log(v), iv = 1.0 / v;
      double g = v - 1.0, s1 = 0.0, s2 = 0.0;
      for (int j = 0; j < n; ++j) {
        phi[j] = std::exp(a[j] * lv);
        const double t = c[j] * phi[j], at = a[j] * t;
        g += t;
        s1 += at;
        s2 += (a[j] - 1.0) * at;
      }
      if (g < 0.0) lo = v; else hi = v;
      // Newton with the second-order (Halley) correction: cubic convergence
      // for no more exponentials. It is written with two divisions in each
      // iteration, because the divisions cost as much as the exponentials.
      const double dg = 1.0 + s1 * iv, d2g = s2 * iv * iv, dg2 = dg * dg;
      const double next = v - g * dg / std::max(0.5 * dg2, dg2 - 0.5 * g * d2g);
      const double x = (next - v) * iv;
      if (std::abs(x) <= 1e-6) {
        // The error after this step is below roundoff, and so is that of the
        // second-order expansion of (1 + x)^a.
        for (int j = 0; j < n; ++j) phi[j] *= 1.0 + a[j] * x * (1.0 + 0.5 * (a[j] - 1.0) * x);
        return next;
      }
      v = next > lo && next < hi ? next : 0.5 * (lo + hi);
      if (!(hi - lo > 1e-16 * hi)) break;
    }
    return finish(v);
  }

  void IsothermFunction::MultiSiteLangmuir(double& qi, double T, double P, double yi,
                                           const MultiSiteLangmuirIsothermParameters& ips) {
    const double a = ips.a;
    double c = ips.K0 * ExpOverRT(T, ips.dH) * (P * yi), phi = 1.0;
    MultiSiteLangmuirVacancy(1, &c, &a, &phi);
    qi = ips.q_max * c * phi;
  }

  MultiSiteLangmuirDerivatives EvalMultiSiteLangmuir(const std::vector<MultiSiteLangmuirIsothermParameters>& ips,
                                                     double T, const std::vector<double>& p) {
    const size_t n = ips.size();
    if (p.size() != n) throw std::invalid_argument("EvalMultiSiteLangmuir: one partial pressure per component");
    std::vector<double> K(n), a(n), c(n);
    for (size_t j = 0; j < n; ++j) {
      K[j] = ips[j].K0 * ExpOverRT(T, ips[j].dH);
      a[j] = ips[j].a;
      c[j] = K[j] * p[j];
    }
    const std::vector<double> c_in = c;
    const NegativeScale ns = MultiSiteNegativeScale(static_cast<int>(n), c.data(), a.data());
    MultiSiteLangmuirDerivatives out;
    std::vector<double> phi(n), dphi(n);
    const double v = out.v = MultiSiteLangmuirVacancy(static_cast<int>(n), c.data(), a.data(), phi.data());
    double D = 1.0;  // dg/dv
    for (size_t j = 0; j < n; ++j) {
      dphi[j] = v <= 1.0 ? a[j] * std::pow(v, a[j] - 1.0) : a[j];
      D += c[j] * dphi[j];
    }
    out.q.resize(n);
    out.dq_dp.assign(n * n, 0.0);
    out.dq_dT.assign(n, 0.0);
    // dc_j / dc_in,k: the identity, except for negative c_j beyond the limit.
    auto dc = [&](size_t j, size_t k) {
      const double d = j == k ? 1.0 : 0.0;
      if (!(c_in[j] < 0.0)) return d;
      return ns.s * d - (c_in[k] < 0.0 ? c_in[j] * ns.ds * a[k] : 0.0);
    };
    for (size_t k = 0; k < n; ++k) {
      // dv/dc_j = -phi_j / D.
      double dv = 0.0;
      for (size_t j = 0; j < n; ++j) dv -= phi[j] * dc(j, k) / D;
      const double dcdT = -c_in[k] * ips[k].dH / (constants::kIdealGasConstant * T * T);
      for (size_t i = 0; i < n; ++i) {
        const double dq_dc = ips[i].q_max * (dc(i, k) * phi[i] + c[i] * dphi[i] * dv);
        out.dq_dp[i * n + k] = dq_dc * K[k];
        out.dq_dT[i] += dq_dc * dcdT;
      }
    }
    for (size_t i = 0; i < n; ++i) out.q[i] = ips[i].q_max * c[i] * phi[i];
    return out;
  }

  void MultiSiteLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    auto& qi_sat = state.qi_sat_map.at(state.component).var;
    const auto& yi = state.yi_map.at(state.component).var;
    const auto& params = params_[state.component];
    for (int n = state.start_index; n <= state.end_index; ++n)
      IsothermFunction::MultiSiteLangmuir(qi_sat[n], state.T[n], state.P[n], yi[n], params);
  }

  void ExtendedMultiSiteLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    UpdateAll(state, std::vector<std::string>{ state.component });
  }

  void ExtendedMultiSiteLangmuirIsotherm::UpdateAll(IsothermUpdateParams& state,
                                                    const std::vector<std::string>& components) {
    for (const auto& comp : components) params_[comp];

    // The competition set is every component of params_, in map order, so the
    // vacant fraction is bit-identical whichever components are requested.
    struct Term { const std::vector<double>* yi; double q_max, K0, dH; };
    std::vector<Term> terms;
    std::vector<double> a, c(params_.size()), phi(params_.size());
    terms.reserve(params_.size());
    a.reserve(params_.size());
    for (const auto& [comp, p] : params_) {
      terms.push_back({ &state.yi_map.at(comp).var, p.q_max, p.K0, p.dH });
      a.push_back(p.a);
    }
    struct Output { std::vector<double>* qi_sat; size_t term; };
    std::vector<Output> outputs;
    outputs.reserve(components.size());
    for (const auto& comp : components)
      outputs.push_back({ &state.qi_sat_map.at(comp).var,
                          static_cast<size_t>(std::distance(params_.begin(), params_.find(comp))) });

    for (int n = state.start_index; n <= state.end_index; ++n) {
      for (size_t j = 0; j < terms.size(); ++j)
        c[j] = terms[j].K0 * ExpOverRT(state.T[n], terms[j].dH) * (state.P[n] * (*terms[j].yi)[n]);
      MultiSiteLangmuirVacancy(static_cast<int>(c.size()), c.data(), a.data(), phi.data());
      for (const auto& out : outputs)
        (*out.qi_sat)[n] = terms[out.term].q_max * c[out.term] * phi[out.term];
    }
  }

  // ---- Toth-Aranovich-Donohue (Santos et al. 2026, Eqs. 2-4) ----------------------

  TothAdConstants TothAdConstantsAt(double T, const TothAdIsothermParameters& ips) {
    const double T_0 = ips.T_0, x = (T_0 / T - 1.0) / (constants::kIdealGasConstant * T_0);
    return { ips.b2_0 * std::exp(ips.Q2 * x), ips.b3_0 * std::exp(ips.Q3 * x), ips.f0 + ips.alpha * (1.0 - T_0 / T) };
  }

  double TothAdLimit(double n) {
    return std::min(kTothAdMaxU, 1.0 - std::pow(kTothAdMaxFactor, -1.0 / n));
  }

  TothAdFactorValue TothAdFactor(double u, double n) {
    if (u <= 0.0) return { 1.0, 0.0 };
    if (u <= kTothAdMaxU) {
      const double g = std::exp(-n * std::log1p(-u));
      if (g <= kTothAdMaxFactor) return { g, n * g / (1.0 - u) };
    }
    const double u_c = TothAdLimit(n);  // NaN passes through
    const double g_c = std::exp(-n * std::log1p(-u_c)), slope = n * g_c / (1.0 - u_c);
    return { g_c + slope * (u - u_c), slope };
  }

  void IsothermFunction::TothAd(double& qi, double T, double P, double yi, const TothAdIsothermParameters& ips) {
    // y~ = softplus(y) only inside the power; the linear factor uses y itself,
    // so q = 0 at y = 0 (see Toth above).
    const TothAdConstants k = TothAdConstantsAt(T, ips);
    const double w = safe_pow(k.b2 * P * softplus(yi, kSoftplusTau), k.f);
    const double p = P * yi;
    qi = ips.q_m * (k.b2 * p) / safe_pow(1.0 + w, 1.0 / k.f) * TothAdFactor(k.b3 * p, ips.n).g;
  }

  TothAdDerivatives EvalTothAd(const TothAdIsothermParameters& ips, double T, double P, double yi) {
    const TothAdConstants k = TothAdConstantsAt(T, ips);
    const double RT2 = constants::kIdealGasConstant * T * T, T_0 = ips.T_0;
    const double y_pos = softplus(yi, kSoftplusTau);
    const double lx = std::log(std::max(k.b2 * P * y_pos, 1e-300));
    const double w = std::exp(k.f * lx), theta = w / (1.0 + w);
    const double p = P * yi, u = k.b3 * p;
    const auto [g, dg] = TothAdFactor(u, ips.n);
    const double G = u * dg / g;                                             // d ln g / d ln p
    const double slope = ips.q_m * k.b2 * std::exp(-std::log1p(w) / k.f) * g;  // q / p
    // d ln y~ / dy: the logistic function over y~ (0 where y~ underflows).
    const double dly = y_pos > 0.0 ? 1.0 / ((1.0 + std::exp(-yi / kSoftplusTau)) * y_pos) : 0.0;
    const double df = ips.alpha * T_0 / (T * T);
    const double dlnq_dT = -(ips.Q2 * (1.0 - theta) + ips.Q3 * G) / RT2 +
                           df * (std::log1p(w) / k.f - theta * lx) / k.f;
    return { slope * p, slope * yi * (1.0 - theta + G), slope * P * (1.0 - yi * theta * dly + G), slope * p * dlnq_dT };
  }

  double TothAdIsostericHeat(const TothAdIsothermParameters& ips, double T, double p) {
    const TothAdDerivatives d = EvalTothAd(ips, T, p, 1.0);
    return -constants::kIdealGasConstant * T * T * d.dq_dT / (p * d.dq_dP);
  }

  void TothAdIsotherm::Update(IsothermUpdateParams& state) {
    auto& qi_sat = state.qi_sat_map.at(state.component).var;
    const auto& yi = state.yi_map.at(state.component).var;
    const auto& params = params_[state.component];
    for (int n = state.start_index; n <= state.end_index; ++n)
      IsothermFunction::TothAd(qi_sat[n], state.T[n], state.P[n], yi[n], params);
  }

  // ---- Cubic-Langmuir (type V) water isotherm -----------------------------------

  CubicLangmuirConstants CubicLangmuirConstantsAt(double T, const CubicLangmuirIsothermParameters& ips) {
    const double RT = constants::kIdealGasConstant * T;
    const double e1 = std::exp(-ips.dU1 / RT);
    return { ips.b0_1 * e1, ips.b0_2 * e1, ips.b0_3 * e1, ips.d0 * std::exp(-ips.dU2 / RT) };
  }

  double CubicLangmuirRawLoading(double C, double q_sb, double q_sd, const CubicLangmuirConstants& k) {
    const double den = 1.0 + C * (k.b1 + C * (k.b2 + C * k.b3));
    const double num = C * (k.b1 + C * (2.0 * k.b2 + 3.0 * k.b3 * C));
    return q_sb * num / den + q_sd * k.d * C / (1.0 + k.d * C);
  }

  namespace {
    // The floored loading: the Henry line below C = 0 (finite, smooth slope
    // for Newton iterates), max(q, 0) above (b0_1 < 0 can make the raw
    // loading negative at small C).
    inline double CubicLangmuirQ(double C, double q_sb, double q_sd, const CubicLangmuirConstants& k) {
      if (!(C > 0.0)) return (q_sb * k.b1 + q_sd * k.d) * C;
      const double q = CubicLangmuirRawLoading(C, q_sb, q_sd, k);
      return q > 0.0 ? q : 0.0;
    }
  } // namespace

  double CubicLangmuirDenominatorMin(const CubicLangmuirIsothermParameters& ips, double T, double C_max,
                                     double* C_at) {
    const CubicLangmuirConstants k = CubicLangmuirConstantsAt(T, ips);
    auto den = [&](double C) { return 1.0 + C * (k.b1 + C * (k.b2 + C * k.b3)); };
    double best_C = 0.0, best = 1.0;
    auto consider = [&](double C) {
      if (!(C >= 0.0 && C <= C_max)) return;
      const double v = den(C);
      if (v < best) { best = v; best_C = C; }
    };
    consider(C_max);
    // Stationary points: b1 + 2 b2 C + 3 b3 C^2 = 0.
    const double a = 3.0 * k.b3, b = 2.0 * k.b2, c = k.b1;
    if (a != 0.0) {
      const double disc = b * b - 4.0 * a * c;
      if (disc >= 0.0) {
        const double sq = std::sqrt(disc);
        consider((-b + sq) / (2.0 * a));
        consider((-b - sq) / (2.0 * a));
      }
    } else if (b != 0.0) {
      consider(-c / b);
    }
    if (C_at) *C_at = best_C;
    return best;
  }

  void IsothermFunction::CubicLangmuir(double& qi, double T, double P, double yi, const CubicLangmuirIsothermParameters& ips) {
    const double C = EquationOfState::ConcentrationOf(P, T, yi);
    qi = CubicLangmuirQ(C, ips.q_sb, ips.q_sd, CubicLangmuirConstantsAt(T, ips));
  }

  void CubicLangmuirIsotherm::Update(IsothermUpdateParams& state) {
    auto& qi_sat = state.qi_sat_map.at(state.component).var;
    const auto& yi = state.yi_map.at(state.component).var;
    const auto& params = params_[state.component];
    for (int n = state.start_index; n <= state.end_index; ++n) {
      const double C = EquationOfState::ConcentrationOf(state.P[n], state.T[n], yi[n]);
      qi_sat[n] = CubicLangmuirQ(C, params.q_sb, params.q_sd, CubicLangmuirConstantsAt(state.T[n], params));
    }
  }

} // end adsim namespace


// Register the derived type with the base type
CEREAL_REGISTER_TYPE(adsim::HenryIsotherm)
CEREAL_REGISTER_TYPE(adsim::MultiSiteLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::ExtendedMultiSiteLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::TothAdIsotherm)
CEREAL_REGISTER_TYPE(adsim::InertIsotherm)
CEREAL_REGISTER_TYPE(adsim::LangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::AntiLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::FreundlichIsotherm)
CEREAL_REGISTER_TYPE(adsim::FreundlichIsotherm_Concentration)
CEREAL_REGISTER_TYPE(adsim::SipsIsotherm)
CEREAL_REGISTER_TYPE(adsim::Sips2Isotherm)
CEREAL_REGISTER_TYPE(adsim::ExtendedSips2Isotherm)
CEREAL_REGISTER_TYPE(adsim::DualSiteSipsIsotherm)
CEREAL_REGISTER_TYPE(adsim::RedlichPetersonIsotherm)
CEREAL_REGISTER_TYPE(adsim::TothIsotherm)
CEREAL_REGISTER_TYPE(adsim::Toth2Isotherm)
CEREAL_REGISTER_TYPE(adsim::ArrheniusSipsIsotherm)
CEREAL_REGISTER_TYPE(adsim::ExtendedLangmuirFreundlichIsotherm)
CEREAL_REGISTER_TYPE(adsim::GabIsotherm)
CEREAL_REGISTER_TYPE(adsim::GabYoungIsotherm)
CEREAL_REGISTER_TYPE(adsim::TothWadstIsotherm)
CEREAL_REGISTER_TYPE(adsim::TothHumidIsotherm)
CEREAL_REGISTER_TYPE(adsim::CubicLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::TothCatsoIsotherm)
CEREAL_REGISTER_TYPE(adsim::ExtendedLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::DualSiteLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::ExtendedDualSiteLangmuirIsotherm)
CEREAL_REGISTER_TYPE(adsim::LangmuirIsotherm_Concentration)
CEREAL_REGISTER_TYPE(adsim::ExtendedLangmuirIsotherm_Concentration)
CEREAL_REGISTER_TYPE(adsim::DualSiteLangmuirIsotherm_Concentration)
CEREAL_REGISTER_TYPE(adsim::ExtendedDualSiteLangmuirIsotherm_Concentration)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::InertIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::HenryIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::LangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::AntiLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::FreundlichIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::FreundlichIsotherm_Concentration)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::SipsIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::Sips2Isotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedSips2Isotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::DualSiteSipsIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::RedlichPetersonIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::TothIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::Toth2Isotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ArrheniusSipsIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedLangmuirFreundlichIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::GabIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::GabYoungIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::TothWadstIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::TothHumidIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::CubicLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::TothCatsoIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::MultiSiteLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedMultiSiteLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::TothAdIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::DualSiteLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedDualSiteLangmuirIsotherm)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::LangmuirIsotherm_Concentration)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedLangmuirIsotherm_Concentration)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::DualSiteLangmuirIsotherm_Concentration)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IIsotherm, adsim::ExtendedDualSiteLangmuirIsotherm_Concentration)
