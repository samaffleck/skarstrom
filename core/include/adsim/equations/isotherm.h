/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <string>
#include <vector>
#include <map>
#include <unordered_map>
#include <memory>
#include <iterator>

// Eigen includes
#include <Eigen/Dense>

// Cereal includes
#include <cereal/types/vector.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/unordered_map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/string.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

// adsim includes
#include "adsim/equations/equation.h"
#include "adsim/math/user_variables.h"
#include "adsim/math/expression_param.h"


namespace adsim {

  // Forward declare
  class IsothermModel;
  class PorousMedia;
  class FluidData;
  class Equations;

  enum class IsothermType {
    SINGLE_SITE_LANGMUIR_P,
    DUAL_SITE_LANGMUIR_P,
    INERT, 
    HENRY,
    SINGLE_SITE_LANGMUIR_C,
    DUAL_SITE_LANGMUIR_C,
    EXTENDED_SINGLE_SITE_LANGMUIR_P,
    EXTENDED_DUAL_SITE_LANGMUIR_P,
    EXTENDED_SINGLE_SITE_LANGMUIR_C,
    EXTENDED_DUAL_SITE_LANGMUIR_C,
    ANTI_LANGMUIR,
    FREUNDLICH,
    SIPS,
    SIPS_2,
    EXTENDED_SIPS_2,
    DUAL_SITE_SIPS,
    REDLICH_PETERSON,
    TOTH,
    TOTH_2,
    ARRHENIUS_SIPS,
    EXTENDED_LANGMUIR_FREUNDLICH,
    GAB,
    GAB_YOUNG,
    TOTH_WADST,
    TOTH_HUMID,
    CUBIC_LANGMUIR,
    FREUNDLICH_C,  // appended: stored enum values never change
    TOTH_CATSO,
    MULTI_SITE_LANGMUIR_P,
    EXTENDED_MULTI_SITE_LANGMUIR_P,
    TOTH_AD,
  };

  static const char* isothermModelNames[] = {
    "Single Site Langmuir",      // 0
    "Dual Site Langmuir",        // 1
    "Inert",                                        // 2
    "Henry",                     // 3
    "Single Site Langmuir (Concentration)",   // 4
    "Dual Site Langmuir (Concentration)",      // 5
    "Extended Single Site Langmuir",      // 6
    "Extended Dual Site Langmuir",// 7
    "Extended Single Site Langmuir (Concentration)",      // 8
    "Extended Dual Site Langmuir (Concentration)",      // 9
    "Anti-Langmuir",  
    "Freundlich",
    "Sips",
    "Sips 2",
    "Extended Sips 2",
    "Dual Site Sips",
    "Redlich-Peterson",
    "Toth",
    "Toth 2",
    "Arrhenius Sips (Schell 2012)",
    "Extended Langmuir-Freundlich",
    "GAB",
    "GAB (Young 2021 energies)",
    "Toth WADST (CO2 with water, Young 2021)",
    "Toth humid (CO2 with water, Stampi-Bombelli 2020)",
    "Cubic-Langmuir (type V water, Nguyen 2024)",
    "Freundlich (Concentration)",
    "Toth CATSO (CO2 with water, Grossmann 2025)",
    "Multi-Site Langmuir (Nitta 1984)",
    "Extended Multi-Site Langmuir (Nitta 1984)",
    "Toth-Aranovich-Donohue (water, Santos 2026)"
  };

  // The names are indexed by IsothermType, so inserting a value mid-enum
  // without adding the matching name would silently mislabel every isotherm
  // after it in the GUI and the web contract.
  static_assert(std::size(isothermModelNames) ==
                    static_cast<size_t>(IsothermType::TOTH_AD) + 1,
                "isothermModelNames must have one entry per IsothermType");

  class InertIsothermParameters {
  public:
    void EvaluateExpressions(const EvalContext&) {}  // nothing to evaluate

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {}
  };

  class HenryIsothermParameters {
  public:
    ExpressionParam k{1.0e-12};
    ExpressionParam Q{4e4};

    void EvaluateExpressions(const EvalContext& ctx) {
      k.Evaluate(ctx); Q.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_k", k), cereal::make_nvp("IP_Q", Q));
    }
  };

  class AntiLangmuirIsothermParameters {
  public:
    ExpressionParam a{1.0e-6};
    ExpressionParam b{9.0e-6};

    void EvaluateExpressions(const EvalContext& ctx) {
      a.Evaluate(ctx); b.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_a", a), cereal::make_nvp("IP_b", b));
    }
  };

  class FreundlichIsothermParameters {
  public:
    ExpressionParam a{1.0};
    ExpressionParam v{2.0};

    void EvaluateExpressions(const EvalContext& ctx) {
      a.Evaluate(ctx); v.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_a", a), cereal::make_nvp("IP_v", v));
    }
  };

  // Freundlich in concentration, q = K_f c^n: K_f [mol/kg per (mol/m3)^n],
  // n [-]. FreundlichCFromUserUnits converts a K_f given in other units.
  class FreundlichConcentrationIsothermParameters {
  public:
    ExpressionParam K_f{1.0e-2};
    ExpressionParam n{0.5};

    void EvaluateExpressions(const EvalContext& ctx) {
      K_f.Evaluate(ctx); n.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_K_f", K_f), cereal::make_nvp("IP_n", n));
    }
  };

  // The SI K_f of q = K_f c^n from a K_f in user units: q_user = K_user
  // c_user^n, with q_si = q_factor q_user [mol/kg] and c_si = c_factor c_user
  // [mol/m3], gives K_f = q_factor K_user / c_factor^n. For a solute of molar
  // mass M [kg/mol] in ng/mg and ng/L: q_factor = 1e-12 / M / 1e-6 and
  // c_factor = 1e-12 / M / 1e-3 (1 L = 1e-3 m3).
  inline double FreundlichCFromUserUnits(double K_user, double n, double q_factor, double c_factor) {
    return q_factor * K_user / std::pow(c_factor, n);
  }

  class SipsIsothermParameters {
  public:
    ExpressionParam q_sat{2.0};
    ExpressionParam b{1.0e-5};
    ExpressionParam v{1.0};

    void EvaluateExpressions(const EvalContext& ctx) {
      q_sat.Evaluate(ctx); b.Evaluate(ctx); v.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_sat", q_sat), cereal::make_nvp("IP_b", b),
         cereal::make_nvp("IP_v", v));
    }
  };

  class Sips2IsothermParameters {
  public:
    ExpressionParam A1{4.0};        // [mol/kg]
    ExpressionParam A2{-0.6};       // [-]
    ExpressionParam B1{3.6e-9};     // [1/Pa] (b_i = B1 exp(B2/RT) multiplies the partial pressure in Pa)
    ExpressionParam B2{15.0e3};     // [J/mol]
    ExpressionParam C1{1.0};        // [-]
    ExpressionParam C2{0.0};        // [-]
    ExpressionParam T_ref{298};     // [K]

    void EvaluateExpressions(const EvalContext& ctx) {
      A1.Evaluate(ctx); A2.Evaluate(ctx);
      B1.Evaluate(ctx); B2.Evaluate(ctx);
      C1.Evaluate(ctx); C2.Evaluate(ctx);
      T_ref.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_A1", A1), cereal::make_nvp("IP_A2", A2),
         cereal::make_nvp("IP_B1", B1), cereal::make_nvp("IP_B2", B2),
         cereal::make_nvp("IP_C1", C1), cereal::make_nvp("IP_C2", C2),
         cereal::make_nvp("IP_T_ref", T_ref));
    }
  };

  // Temperature-dependent Sips parameters following Schell/Casas et al. (2012),
  // "Pure and binary adsorption of CO2, H2 and N2 on activated carbon", Adsorption.
  //   n_inf(T) = a · exp(b / (R·T))                      [Arrhenius, Eq. 6]
  //   k(T)     = A · exp(B / (R·T))                      [Arrhenius, Eq. 7]
  //   c(T)     = c_ref + c_amp·(2/π)·arctan(c_beta·(T − c_Tref))   [S-shaped exponent]
  // The competitive multicomponent loading (Ruthven 1984 empirical binary Sips) is
  //   q_i = n_inf_i · (k_i·p_i)^{c_i} / (1 + Σ_j (k_j·p_j)^{c_j}),  p_i = P·y_i.
  // For components with a temperature-independent exponent (H2, N2 in the paper)
  // set c_amp = 0, giving c(T) = c_ref. For a temperature-independent saturation
  // capacity (H2) set b = 0.
  class ArrheniusSipsIsothermParameters {
  public:
    ExpressionParam n_inf_a{1.0};    // a   [mol/kg]
    ExpressionParam n_inf_b{0.0};    // b   [J/mol]
    ExpressionParam k_A{1.0e-8};     // A   [1/Pa]
    ExpressionParam k_B{0.0};        // B   [J/mol]
    ExpressionParam c_ref{1.0};      // c_ref   [-]
    ExpressionParam c_amp{0.0};      // c_amp   [-]
    ExpressionParam c_beta{0.0};     // c_beta  [1/K]
    ExpressionParam c_Tref{298.15};  // c_Tref  [K]

    void EvaluateExpressions(const EvalContext& ctx) {
      n_inf_a.Evaluate(ctx); n_inf_b.Evaluate(ctx);
      k_A.Evaluate(ctx); k_B.Evaluate(ctx);
      c_ref.Evaluate(ctx); c_amp.Evaluate(ctx);
      c_beta.Evaluate(ctx); c_Tref.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_n_inf_a", n_inf_a), cereal::make_nvp("IP_n_inf_b", n_inf_b),
         cereal::make_nvp("IP_k_A", k_A), cereal::make_nvp("IP_k_B", k_B),
         cereal::make_nvp("IP_c_ref", c_ref), cereal::make_nvp("IP_c_amp", c_amp),
         cereal::make_nvp("IP_c_beta", c_beta), cereal::make_nvp("IP_c_Tref", c_Tref));
    }
  };

  // Extended Langmuir-Freundlich with temperature-dependent parameters (the
  // form of Yang, "Gas Separation by Adsorption Processes", 1987, used by
  // toPSAil's calcIsothermExtLangFreu.m):
  //   q_i  = q_s,i z_i / (1 + sum_j z_j),   z_i = b_i (P y_i / P_ref)^{n_i}
  //   q_s,i = k1 + k2 T,   b_i = k3 exp(k4 / T),   1 / n_i = k5 + k6 / T
  // The affinity multiplies the power (b P^n), unlike Sips 2's (b P)^n. P_ref
  // carries the pressure unit k3 was fitted in (1e5 Pa: k3 in bar^-n).
  class ExtendedLangmuirFreundlichIsothermParameters {
  public:
    ExpressionParam k1{4.0};        // [mol/kg]
    ExpressionParam k2{0.0};        // [mol/(kg K)]
    ExpressionParam k3{1.0};        // [-] (per P_ref^n)
    ExpressionParam k4{0.0};        // [K]
    ExpressionParam k5{1.0};        // [-]
    ExpressionParam k6{0.0};        // [K]
    ExpressionParam P_ref{1.0e5};   // [Pa]

    void EvaluateExpressions(const EvalContext& ctx) {
      k1.Evaluate(ctx); k2.Evaluate(ctx); k3.Evaluate(ctx); k4.Evaluate(ctx);
      k5.Evaluate(ctx); k6.Evaluate(ctx); P_ref.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_k1", k1), cereal::make_nvp("IP_k2", k2),
         cereal::make_nvp("IP_k3", k3), cereal::make_nvp("IP_k4", k4),
         cereal::make_nvp("IP_k5", k5), cereal::make_nvp("IP_k6", k6),
         cereal::make_nvp("IP_P_ref", P_ref));
    }
  };

  // GAB (Guggenheim-Anderson-de Boer) isotherm for a condensable vapour, in
  // the relative pressure x = p_i / p_sat,i(T), p_i = P y_i:
  //   q = q_m C K x / ((1 - K x) (1 - K x + C K x))
  // with
  //   q_m(T) = q_m0 exp(dH_m / (R T)),  C(T) = C0 exp(dH_C / (R T)),
  //   K(T)   = K0 exp(dH_K / (R T)).
  // BET is the special case K = 1 (K0 = 1, dH_K = 0). p_sat is the pure
  // component's saturation pressure (SaturationPressure). Near
  // the pole K x -> 1, and for x < 0, the loading is continued as described at
  // GabLoading.
  class GabIsothermParameters {
  public:
    ExpressionParam q_m0{3.0};     // [mol/kg] monolayer capacity (at dH_m = 0: q_m itself)
    ExpressionParam dH_m{0.0};     // [J/mol]
    ExpressionParam C0{1.0};       // [-]
    ExpressionParam dH_C{5000.0};  // [J/mol]
    ExpressionParam K0{0.7};       // [-]
    ExpressionParam dH_K{0.0};     // [J/mol]

    void EvaluateExpressions(const EvalContext& ctx) {
      q_m0.Evaluate(ctx); dH_m.Evaluate(ctx); C0.Evaluate(ctx);
      dH_C.Evaluate(ctx); K0.Evaluate(ctx); dH_K.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_m0", q_m0), cereal::make_nvp("IP_dH_m", dH_m),
         cereal::make_nvp("IP_C0", C0), cereal::make_nvp("IP_dH_C", dH_C),
         cereal::make_nvp("IP_K0", K0), cereal::make_nvp("IP_dH_K", dH_K));
    }
  };

  // GAB with the layer energies of Young et al. (2021), "The impact of binary
  // water-CO2 isotherm models on the optimal performance of sorbent-based
  // direct air capture processes", Energy Environ. Sci. 14, 5377 (also used by
  // pyDAC):
  //   C = exp((E1 - E10) / (R T)),   K = exp((E2_9 - E10) / (R T)),
  //   E1 = C_E - exp(D T),  E2_9 = F + G T,  E10 = E10_A + E10_B T,
  // with q_m constant; the loading is GabLoading(q_m, C, K, x) as for GAB. E10
  // is the heat of condensation of the bulk liquid (57220 - 44.38 T J/mol for
  // water), E1 the heat of adsorption of the first layer and E2_9 that of
  // layers 2 to 9. The paper calls C_E "C"; it is renamed so the energy is not
  // confused with the GAB constant C. Low et al. (2023), J. Chem. Eng. Data 68,
  // Eqs. 17-22, use the same form. The defaults are Young's Lewatit VP OC 1065
  // values as reprinted by Low et al. (SI Table S5), the energies in J/mol.
  class GabYoungIsothermParameters {
  public:
    ExpressionParam q_m{3.63};       // [mol/kg]
    ExpressionParam C_E{47110.0};    // [J/mol]
    ExpressionParam D{0.023744};     // [1/K]
    ExpressionParam F{57706.0};      // [J/mol]
    ExpressionParam G{-47.814};      // [J/(mol K)]
    ExpressionParam E10_A{57220.0};  // [J/mol]
    ExpressionParam E10_B{-44.38};   // [J/(mol K)]

    void EvaluateExpressions(const EvalContext& ctx) {
      q_m.Evaluate(ctx); C_E.Evaluate(ctx); D.Evaluate(ctx); F.Evaluate(ctx);
      G.Evaluate(ctx); E10_A.Evaluate(ctx); E10_B.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_m", q_m), cereal::make_nvp("IP_C_E", C_E),
         cereal::make_nvp("IP_D", D), cereal::make_nvp("IP_F", F),
         cereal::make_nvp("IP_G", G), cereal::make_nvp("IP_E10_A", E10_A),
         cereal::make_nvp("IP_E10_B", E10_B));
    }
  };

  class DualSiteSipsIsothermParameters {
  public:
    ExpressionParam q_sat1{2.0};
    ExpressionParam b1{1.0e-5};
    ExpressionParam v1{1.0};
    ExpressionParam q_sat2{2.0};
    ExpressionParam b2{1.0e-5};
    ExpressionParam v2{1.0};

    void EvaluateExpressions(const EvalContext& ctx) {
      q_sat1.Evaluate(ctx); b1.Evaluate(ctx); v1.Evaluate(ctx);
      q_sat2.Evaluate(ctx); b2.Evaluate(ctx); v2.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_sat1", q_sat1), cereal::make_nvp("IP_b1", b1),
         cereal::make_nvp("IP_v1", v1), cereal::make_nvp("IP_q_sat2", q_sat2),
         cereal::make_nvp("IP_b2", b2), cereal::make_nvp("IP_v2", v2));
    }
  };

  class RedlichPetersonIsothermParameters {
  public:
    ExpressionParam a{2.0};
    ExpressionParam b{1.0e-5};
    ExpressionParam v{1.0};

    void EvaluateExpressions(const EvalContext& ctx) {
      a.Evaluate(ctx); b.Evaluate(ctx); v.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_a", a), cereal::make_nvp("IP_b", b),
         cereal::make_nvp("IP_v", v));
    }
  };

  class TothIsothermParameters {
  public:
    ExpressionParam q_sat{2.0};
    ExpressionParam b{1.0e-5};
    ExpressionParam v{1.0};

    void EvaluateExpressions(const EvalContext& ctx) {
      q_sat.Evaluate(ctx); b.Evaluate(ctx); v.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_sat", q_sat), cereal::make_nvp("IP_b", b),
         cereal::make_nvp("IP_v", v));
    }
  };

  class Toth2IsothermParameters {
  public:
    ExpressionParam q_sat{3.715}; // [mol/kg]
    ExpressionParam x{0.0};       // [-]
    ExpressionParam T_0{324.0};   // [K]
    ExpressionParam b0{0.027};    // [1/Pa]
    ExpressionParam dH0{100000};  // [J/mol]
    ExpressionParam w0{0.28};     // [-]
    ExpressionParam alpha{0.446}; // [-]

    void EvaluateExpressions(const EvalContext& ctx) {
      q_sat.Evaluate(ctx); x.Evaluate(ctx); T_0.Evaluate(ctx);
      b0.Evaluate(ctx); dH0.Evaluate(ctx); w0.Evaluate(ctx);
      alpha.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_sat", q_sat), cereal::make_nvp("IP_x", x),
         cereal::make_nvp("IP_T_0", T_0), cereal::make_nvp("IP_b0", b0),
         cereal::make_nvp("IP_dH0", dH0), cereal::make_nvp("IP_w0", w0),
         cereal::make_nvp("IP_alpha", alpha));
    }
  };

  // ---- CO2 isotherms that depend on the adsorbed water loading ----------------
  //
  // The CO2 loading of these two kinds depends on the loading q_w [mol/kg] of
  // water adsorbed on the same adsorbent in the same cell: the actual
  // (rate-equation) loading of the component named kCoadsorbedWaterComponent,
  // which has its own isotherm (gab, gab_young, ...) and its own mass-transfer
  // model. Both papers use the adsorbed water loading, not its equilibrium
  // value, so with slow water uptake the CO2 capacity follows the water on the
  // sorbent rather than the gas humidity. Without a water component (or with
  // no water adsorbed) both kinds are their dry Toth isotherm. A negative q_w
  // (a Newton iterate) is taken as 0. They are not IAST-mixable.
  inline constexpr char kCoadsorbedWaterComponent[] = "Water";

  // Weighted-average dual-site Toth (WADST) of Young et al. (2021), "The impact
  // of binary water-CO2 isotherm models on the optimal performance of
  // sorbent-based direct air capture processes", Energy Environ. Sci. 14,
  // 5377, Eq. 14:
  //   q = (1 - exp(-A / q_w)) q_dry(p, T) + exp(-A / q_w) q_wet(p, T),
  // each site a temperature-dependent Toth (Eqs. 1-4),
  //   q_site = q_inf(T) b(T) p / (1 + (b(T) p)^tau(T))^(1 / tau(T)),
  //   q_inf = q_inf0 exp(chi (1 - T / T_0)),  b = b0 exp(dH / (R T)),
  //   tau = tau0 + alpha (1 - T_0 / T),
  // with p = P y the CO2 partial pressure [Pa] and dH = -dH_ads > 0 for
  // exothermic adsorption. The affinity has no reference temperature (the
  // paper's form), so b0 is b at infinite temperature; toth_2 writes the same
  // site as b0' exp(dH / (R T_0) (T_0 / T - 1)) with b0' = b0 exp(dH / (R T_0)).
  // At q_w = 0 the loading is exactly the dry site. The defaults are the
  // paper's Lewatit VP OC 1065 values.
  class TothWadstIsothermParameters {
  public:
    ExpressionParam T_0{298.15};         // [K]
    ExpressionParam q_inf_dry{4.86};     // [mol/kg]
    ExpressionParam chi_dry{0.0};        // [-]
    ExpressionParam b0_dry{2.85e-21};    // [1/Pa]
    ExpressionParam dH_dry{117798.0};    // [J/mol]
    ExpressionParam tau0_dry{0.209};     // [-]
    ExpressionParam alpha_dry{0.523};    // [-]
    ExpressionParam q_inf_wet{9.035};    // [mol/kg]
    ExpressionParam chi_wet{0.0};        // [-]
    ExpressionParam b0_wet{1.230e-18};   // [1/Pa]
    ExpressionParam dH_wet{203687.0};    // [J/mol]
    ExpressionParam tau0_wet{0.053};     // [-]
    ExpressionParam alpha_wet{0.053};    // [-]
    ExpressionParam A{1.532};            // [mol/kg]

    void EvaluateExpressions(const EvalContext& ctx) {
      T_0.Evaluate(ctx);
      q_inf_dry.Evaluate(ctx); chi_dry.Evaluate(ctx); b0_dry.Evaluate(ctx);
      dH_dry.Evaluate(ctx); tau0_dry.Evaluate(ctx); alpha_dry.Evaluate(ctx);
      q_inf_wet.Evaluate(ctx); chi_wet.Evaluate(ctx); b0_wet.Evaluate(ctx);
      dH_wet.Evaluate(ctx); tau0_wet.Evaluate(ctx); alpha_wet.Evaluate(ctx);
      A.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_T_0", T_0),
         cereal::make_nvp("IP_q_inf_dry", q_inf_dry), cereal::make_nvp("IP_chi_dry", chi_dry),
         cereal::make_nvp("IP_b0_dry", b0_dry), cereal::make_nvp("IP_dH_dry", dH_dry),
         cereal::make_nvp("IP_tau0_dry", tau0_dry), cereal::make_nvp("IP_alpha_dry", alpha_dry),
         cereal::make_nvp("IP_q_inf_wet", q_inf_wet), cereal::make_nvp("IP_chi_wet", chi_wet),
         cereal::make_nvp("IP_b0_wet", b0_wet), cereal::make_nvp("IP_dH_wet", dH_wet),
         cereal::make_nvp("IP_tau0_wet", tau0_wet), cereal::make_nvp("IP_alpha_wet", alpha_wet),
         cereal::make_nvp("IP_A", A));
    }
  };

  // Humid Toth of Stampi-Bombelli, van der Spek and Mazzotti (2020),
  // "Analysis of direct capture of CO2 from ambient air via steam-assisted
  // temperature-vacuum swing adsorption", Adsorption 26, 1183-1197,
  // doi:10.1007/s10450-020-00249-w (correction: Adsorption 28 (2022) 105,
  // doi:10.1007/s10450-021-00351-7), Eqs. 11-14: the temperature-dependent
  // Toth of toth_2 (same names)
  //   q = n_s b p / (1 + (b p)^t)^(1 / t),
  //   n_s = q_sat exp(x (1 - T / T_0)) / (1 - gamma q_w),
  //   b   = b0 exp(dH0 / (R T_0) (T_0 / T - 1)) (1 + beta q_w),
  //   t   = w0 + alpha (1 - T_0 / T),
  // with dH0 > 0 for exothermic adsorption (b falls with T). At q_w = 0 this is
  // toth_2 exactly. The defaults are the paper's corrected APDES-NFC values.
  class TothHumidIsothermParameters {
  public:
    ExpressionParam q_sat{2.38};    // [mol/kg]
    ExpressionParam x{0.0};         // [-]
    ExpressionParam T_0{296.0};     // [K]
    ExpressionParam b0{0.0707};     // [1/Pa]
    ExpressionParam dH0{57047.0};   // [J/mol]
    ExpressionParam w0{0.4148};     // [-]
    ExpressionParam alpha{-1.606};  // [-]
    ExpressionParam gamma{0.0016};  // [kg/mol]
    ExpressionParam beta{59.1};     // [kg/mol]

    void EvaluateExpressions(const EvalContext& ctx) {
      q_sat.Evaluate(ctx); x.Evaluate(ctx); T_0.Evaluate(ctx);
      b0.Evaluate(ctx); dH0.Evaluate(ctx); w0.Evaluate(ctx);
      alpha.Evaluate(ctx); gamma.Evaluate(ctx); beta.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_sat", q_sat), cereal::make_nvp("IP_x", x),
         cereal::make_nvp("IP_T_0", T_0), cereal::make_nvp("IP_b0", b0),
         cereal::make_nvp("IP_dH0", dH0), cereal::make_nvp("IP_w0", w0),
         cereal::make_nvp("IP_alpha", alpha), cereal::make_nvp("IP_gamma", gamma),
         cereal::make_nvp("IP_beta", beta));
    }
  };

  // Collaborative Adsorption Toth with Site Obstruction (CATSO) of Grossmann,
  // Saenz-Cavazos, Ferru, Williams and Mazzotti (2025), "Measuring and
  // Modeling Water and Carbon Dioxide Adsorption on Amine Functionalized
  // Alumina under Direct Air Capture Conditions", Ind. Eng. Chem. Res. 64,
  // 7165-7175, doi:10.1021/acs.iecr.4c04581, Eqs. 8-11 and 14-18:
  //   q = q_comp + q_wet,
  //   q_comp = q_s(T) b(T) p / [1 + (b(T) p)^t(T) + (b_H2O x)^t(T)]^(1/t(T)),
  //   q_wet  = Theta(x) q_s,wet(T) b_wet(T) p / [1 + (b_wet(T) p)^t_wet(T)]^(1/t_wet(T)),
  //   Theta(x) = (1 - w(x)) K x + w(x),  w(x) = 1 / (1 + exp(-S (x - x_m))),
  // each site a temperature-dependent Toth with its own reference temperature,
  //   q_s = q_s0 exp(chi (1 - T / T_0)),  b = b0 exp(dH / (R T_0) (T_0 / T - 1)),
  //   t = t0 + alpha (1 - T_0 / T),
  // with p = P y the CO2 partial pressure [Pa], dH = -dH_paper > 0 for
  // exothermic adsorption (toth_2's sign), and x = P y_w / p_sat,w(T) the
  // relative humidity [-] of the gas component kCoadsorbedWaterComponent in
  // the same cell (a fraction, not %; x < 0 is taken as 0, and (b_H2O x)^t is
  // continued linearly below x = 1e-6, where its slope would be infinite).
  // Unlike toth_wadst and toth_humid it reads the gas humidity, not the
  // adsorbed water loading. Without a water
  // component x = 0: the dry Toth plus w(0) times the wet site (w(0) = 1.8e-4
  // with the defaults; the paper's form, not exactly the dry isotherm). The
  // defaults are the paper's triamine-grafted alumina values (Tables 4 and 6).
  class TothCatsoIsothermParameters {
  public:
    ExpressionParam T_0_dry{308.0};     // [K]
    ExpressionParam q_s0_dry{1.17};     // [mol/kg]
    ExpressionParam chi_dry{0.49};      // [-]
    ExpressionParam b0_dry{2.96};       // [1/Pa] (2.96e3 1/kPa)
    ExpressionParam dH_dry{77800.0};    // [J/mol]
    ExpressionParam t0_dry{0.25};       // [-]
    ExpressionParam alpha_dry{0.19};    // [-]
    ExpressionParam T_0_wet{298.15};    // [K]
    ExpressionParam q_s0_wet{0.60};     // [mol/kg]
    ExpressionParam chi_wet{0.2};       // [-]
    ExpressionParam b0_wet{0.04};       // [1/Pa] (40 1/kPa)
    ExpressionParam dH_wet{0.0};        // [J/mol]
    ExpressionParam t0_wet{1.0};        // [-]
    ExpressionParam alpha_wet{6.2};     // [-]
    ExpressionParam b_H2O{0.064};       // [-] (per unit relative humidity)
    ExpressionParam K{2.28};            // [-]
    ExpressionParam x_m{0.43};          // [-]
    ExpressionParam S{20.0};            // [-]

    void EvaluateExpressions(const EvalContext& ctx) {
      T_0_dry.Evaluate(ctx); q_s0_dry.Evaluate(ctx); chi_dry.Evaluate(ctx); b0_dry.Evaluate(ctx);
      dH_dry.Evaluate(ctx); t0_dry.Evaluate(ctx); alpha_dry.Evaluate(ctx);
      T_0_wet.Evaluate(ctx); q_s0_wet.Evaluate(ctx); chi_wet.Evaluate(ctx); b0_wet.Evaluate(ctx);
      dH_wet.Evaluate(ctx); t0_wet.Evaluate(ctx); alpha_wet.Evaluate(ctx);
      b_H2O.Evaluate(ctx); K.Evaluate(ctx); x_m.Evaluate(ctx); S.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_T_0_dry", T_0_dry), cereal::make_nvp("IP_q_s0_dry", q_s0_dry),
         cereal::make_nvp("IP_chi_dry", chi_dry), cereal::make_nvp("IP_b0_dry", b0_dry),
         cereal::make_nvp("IP_dH_dry", dH_dry), cereal::make_nvp("IP_t0_dry", t0_dry),
         cereal::make_nvp("IP_alpha_dry", alpha_dry),
         cereal::make_nvp("IP_T_0_wet", T_0_wet), cereal::make_nvp("IP_q_s0_wet", q_s0_wet),
         cereal::make_nvp("IP_chi_wet", chi_wet), cereal::make_nvp("IP_b0_wet", b0_wet),
         cereal::make_nvp("IP_dH_wet", dH_wet), cereal::make_nvp("IP_t0_wet", t0_wet),
         cereal::make_nvp("IP_alpha_wet", alpha_wet),
         cereal::make_nvp("IP_b_H2O", b_H2O), cereal::make_nvp("IP_K", K),
         cereal::make_nvp("IP_x_m", x_m), cereal::make_nvp("IP_S", S));
    }
  };

  // ---- Optional water factors on the dual-site Langmuir kinds -----------------
  //
  // Every dual-site Langmuir kind (dual_site_langmuir_p/_c and their extended
  // forms) takes four optional parameters that lower its loading with the
  // adsorbed water loading q_w [mol/kg] of the same adsorbent (the component
  // kCoadsorbedWaterComponent, as for toth_humid):
  //   q_i = sum_k [q_s,k B_k,i c_i / (1 + sum_j B_k,j c_j)] / (1 + lambda_k q_w^lambda3),
  //   B_k,i = b_k,i exp(q_k,i / (R T)) exp(-gamma2 q_w),
  // with lambda1, lambda2 [(kg/mol)^lambda3] the per-site capacity factors,
  // lambda3 [-] their exponent and gamma2 [kg/mol] an affinity factor (Nguyen
  // et al., Ind. Eng. Chem. Res. 63 (2024) 3265; the pure kinds have no sum
  // over j). All four default to 0, which gives the dry isotherm exactly; the
  // fields are written to a deck only when one of them is set, so a deck
  // without them saves and loads unchanged. A negative q_w (a Newton iterate)
  // is taken as 0. With lambda3 = 0, q_w^0 = 1: the factor is a constant.
  struct DslWaterFactors {
    // Any factor that changes the loading (lambda3 alone does not).
    template <class P>
    static bool Active(const P& p) {
      return p.lambda1.Get() != 0.0 || p.lambda2.Get() != 0.0 || p.gamma2.Get() != 0.0;
    }
    static bool IsSet(const ExpressionParam& e) {
      return e.Get() != 0.0 || e.HasExpression() || e.DisplayUnitIndex() != 0;
    }
    template <class Archive, class P>
    static void Serialize(Archive& ar, P& p) {
      auto all = [&] {
        ar(cereal::make_nvp("IP_lambda1", p.lambda1), cereal::make_nvp("IP_lambda2", p.lambda2),
           cereal::make_nvp("IP_lambda3", p.lambda3), cereal::make_nvp("IP_gamma2", p.gamma2));
      };
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        all();  // binary archives carry every field
      } else if constexpr (Archive::is_saving::value) {
        if (IsSet(p.lambda1) || IsSet(p.lambda2) || IsSet(p.lambda3) || IsSet(p.gamma2)) all();
      } else {
        const char* next = ar.getNodeName();
        if (next && std::string(next) == "IP_lambda1") all();
      }
    }
  };

  class LangmuirIsothermParameters {
  public:
    ExpressionParam m1{3.0};
    ExpressionParam b1{1e-11};
    ExpressionParam q1{4e4};

    void EvaluateExpressions(const EvalContext& ctx) {
      m1.Evaluate(ctx); b1.Evaluate(ctx); q1.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_m1", m1), cereal::make_nvp("IP_b1", b1),
         cereal::make_nvp("IP_q1", q1));
    }
  };

  class LangmuirIsothermParametersConcentration {
  public:
    ExpressionParam m1{3.0};
    ExpressionParam b1{1e-7};
    ExpressionParam q1{4e4};

    void EvaluateExpressions(const EvalContext& ctx) {
      m1.Evaluate(ctx); b1.Evaluate(ctx); q1.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_m1", m1), cereal::make_nvp("IP_b1", b1),
         cereal::make_nvp("IP_q1", q1));
    }
  };

  class DualSiteLangmuirIsothermParameters {
  public:
    ExpressionParam m1{3.0};
    ExpressionParam b1{1e-12};
    ExpressionParam q1{4.7e4};
    ExpressionParam m2{3.0};
    ExpressionParam b2{1e-13};
    ExpressionParam q2{4.2e4};
    // Optional water factors (DslWaterFactors); 0 = the dry isotherm.
    ExpressionParam lambda1{0.0};   // [(kg/mol)^lambda3]
    ExpressionParam lambda2{0.0};   // [(kg/mol)^lambda3]
    ExpressionParam lambda3{0.0};   // [-]
    ExpressionParam gamma2{0.0};    // [kg/mol]

    void EvaluateExpressions(const EvalContext& ctx) {
      m1.Evaluate(ctx); b1.Evaluate(ctx); q1.Evaluate(ctx);
      m2.Evaluate(ctx); b2.Evaluate(ctx); q2.Evaluate(ctx);
      lambda1.Evaluate(ctx); lambda2.Evaluate(ctx); lambda3.Evaluate(ctx); gamma2.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_m1", m1), cereal::make_nvp("IP_b1", b1),
         cereal::make_nvp("IP_q1", q1), cereal::make_nvp("IP_m2", m2),
         cereal::make_nvp("IP_b2", b2), cereal::make_nvp("IP_q2", q2));
      DslWaterFactors::Serialize(ar, *this);
    }
  };

  class DualSiteLangmuirIsothermParametersConcentration {
  public:
    ExpressionParam m1{3.0};
    ExpressionParam b1{1e-8};
    ExpressionParam q1{4e4};
    ExpressionParam m2{3.0};
    ExpressionParam b2{1e-7};
    ExpressionParam q2{4e4};
    // Optional water factors (DslWaterFactors); 0 = the dry isotherm.
    ExpressionParam lambda1{0.0};   // [(kg/mol)^lambda3]
    ExpressionParam lambda2{0.0};   // [(kg/mol)^lambda3]
    ExpressionParam lambda3{0.0};   // [-]
    ExpressionParam gamma2{0.0};    // [kg/mol]

    void EvaluateExpressions(const EvalContext& ctx) {
      m1.Evaluate(ctx); b1.Evaluate(ctx); q1.Evaluate(ctx);
      m2.Evaluate(ctx); b2.Evaluate(ctx); q2.Evaluate(ctx);
      lambda1.Evaluate(ctx); lambda2.Evaluate(ctx); lambda3.Evaluate(ctx); gamma2.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_m1", m1), cereal::make_nvp("IP_b1", b1),
         cereal::make_nvp("IP_q1", q1), cereal::make_nvp("IP_m2", m2),
         cereal::make_nvp("IP_b2", b2), cereal::make_nvp("IP_q2", q2));
      DslWaterFactors::Serialize(ar, *this);
    }
  };

  // Cubic-Langmuir (type V) isotherm for water on CALF-20, Nguyen et al.,
  // Ind. Eng. Chem. Res. 63 (2024) 3265-3281 (the paper calls it
  // Cubic-Langmuir; T. T. T. Nguyen, PhD thesis, University of Alberta (2021),
  // calls the same form Quadratic-Langmuir). In the gas concentration
  // C = P y / (R T) [mol/m3]:
  //   q = q_sb (b1 C + 2 b2 C^2 + 3 b3 C^3) / (1 + b1 C + b2 C^2 + b3 C^3)
  //     + q_sd d C / (1 + d C),
  //   b_j = b0_j exp(-dU1 / (R T)) (j = 1, 2, 3, one energy),
  //   d   = d0 exp(-dU2 / (R T)),
  // with dU1, dU2 < 0 for exothermic adsorption (the paper's sign). b0_1 may
  // be negative (the anti-Langmuir start below the inflection); the
  // denominator must stay positive up to saturation, which the deck checks
  // test (CubicLangmuirDenominatorMin). The loading is floored at 0 for C > 0
  // and continued by its Henry line (q_sb b1 + q_sd d) C for C < 0. Its IAST
  // spreading pressure is closed: psi = q_sb ln(1 + b1 C + b2 C^2 + b3 C^3)
  // + q_sd ln(1 + d C). The defaults are the paper's adsorption-branch values
  // for CALF-20 (structured, 80 wt% CALF-20, per kg of sorbent).
  class CubicLangmuirIsothermParameters {
  public:
    ExpressionParam q_sb{1.629};       // [mol/kg]
    ExpressionParam b0_1{-2.685e-17};  // [m3/mol]
    ExpressionParam b0_2{1.158e-16};   // [(m3/mol)^2]
    ExpressionParam b0_3{5.374e-17};   // [(m3/mol)^3]
    ExpressionParam dU1{-97990.0};     // [J/mol]
    ExpressionParam q_sd{5.781};       // [mol/kg]
    ExpressionParam d0{8.773e-12};     // [m3/mol]
    ExpressionParam dU2{-64720.0};     // [J/mol]

    void EvaluateExpressions(const EvalContext& ctx) {
      q_sb.Evaluate(ctx); b0_1.Evaluate(ctx); b0_2.Evaluate(ctx); b0_3.Evaluate(ctx);
      dU1.Evaluate(ctx); q_sd.Evaluate(ctx); d0.Evaluate(ctx); dU2.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_sb", q_sb), cereal::make_nvp("IP_b0_1", b0_1),
         cereal::make_nvp("IP_b0_2", b0_2), cereal::make_nvp("IP_b0_3", b0_3),
         cereal::make_nvp("IP_dU1", dU1), cereal::make_nvp("IP_q_sd", q_sd),
         cereal::make_nvp("IP_d0", d0), cereal::make_nvp("IP_dU2", dU2));
    }
  };

  // Multi-site Langmuir of Nitta, Shigetomi, Kuro-oka and Katayama, "An
  // adsorption isotherm of multi-site occupancy model for homogeneous
  // surface", J. Chem. Eng. Japan 17 (1984) 45, doi:10.1252/jcej.17.45, without
  // adsorbate-adsorbate interactions. One molecule of component i occupies a_i
  // sites:
  //   q_i / q_max,i = K_i p_i v^{a_i},   v = 1 - sum_j q_j / q_max,j,
  //   K_i = K0_i exp(dH_i / (R T)),      p_i = P y_i,
  // with v the vacant fraction of the sites. dH is the heat of adsorption as a
  // positive number. The loading depends on T and p_i only through K_i p_i, so
  // the isosteric heat is dH at every loading, in a mixture too. a = 1 is the
  // (extended) single-site Langmuir. A mixture is thermodynamically consistent
  // only if a_i q_max,i (the site density) is the same for every component;
  // the engine accepts other values with a deck warning (deck_warnings.h).
  class MultiSiteLangmuirIsothermParameters {
  public:
    ExpressionParam q_max{4.0};   // [mol/kg]
    ExpressionParam K0{1.0e-9};   // [1/Pa]
    ExpressionParam dH{2.0e4};    // [J/mol]
    ExpressionParam a{2.0};       // [-] sites per molecule

    void EvaluateExpressions(const EvalContext& ctx) {
      q_max.Evaluate(ctx); K0.Evaluate(ctx); dH.Evaluate(ctx); a.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_max", q_max), cereal::make_nvp("IP_K0", K0),
         cereal::make_nvp("IP_dH", dH), cereal::make_nvp("IP_a", a));
    }
  };

  // The vacant fraction v of the multi-site Langmuir: the root of
  //   sum_j c_j phi_j(v) = 1 - v,   c_j = K_j p_j,   phi_j(v) = v^{a_j}.
  // For c_j >= 0 there is exactly one root, in (0, 1] (Newton with a
  // second-order correction, and bisection as the safeguard). Slightly negative c_j (integrator excursions) put the
  // root at or just above 1; there phi_j is its tangent 1 + a_j (v - 1), so the
  // loading is C1 through p = 0. A negative sum S = sum_{c_j < 0} a_j |c_j|
  // above 1/2 is limited to 1 - 1 / (4 S) (the negative c_j are scaled in
  // place), which keeps the root unique and finite for any input.
  // phi receives phi_j(v).
  double MultiSiteLangmuirVacancy(int n, double* c, const double* a, double* phi);
  // phi(v) as above: v^a for v <= 1, 1 + a (v - 1) above.
  double MultiSiteLangmuirSiteFactor(double v, double a);

  // Loadings q_i [mol/kg] of the multi-site Langmuir mixture at T [K] and
  // partial pressures p_i [Pa], with their analytic derivatives:
  // dq_dp[i * n + j] = dq_i / dp_j [mol/(kg Pa)] and dq_dT[i] at constant
  // partial pressures [mol/(kg K)].
  struct MultiSiteLangmuirDerivatives {
    double v = 1.0;
    std::vector<double> q, dq_dp, dq_dT;
  };
  MultiSiteLangmuirDerivatives EvalMultiSiteLangmuir(const std::vector<MultiSiteLangmuirIsothermParameters>& ips,
                                                     double T, const std::vector<double>& p);

  // Toth isotherm with the multilayer factor of Aranovich and Donohue, for water
  // on a desiccant with capillary condensation, as Santos, Sousa, Relvas and
  // Mendes, Ind. Eng. Chem. Res. (2026), doi:10.1021/acs.iecr.6c00750, write it
  // (Eqs. 2-4):
  //   q = q_m b2 p / (1 + (b2 p)^f)^(1/f) * 1 / (1 - b3 p)^n,   p = P y,
  //   b_k(T) = bk_0 exp(Q_k / (R T_0) (T_0 / T - 1)),  f(T) = f0 + alpha (1 - T_0 / T),
  // so bk_0 is b_k at T_0. The defaults are that paper's water on activated
  // alumina (Table 6, bar^-1 -> Pa^-1). The pole at b3 p = 1 is far above the
  // saturation pressure for that set (18 to 23 times, 0 to 120 C); TothAdFactor
  // removes it, because a solver iterate can pass it.
  class TothAdIsothermParameters {
  public:
    ExpressionParam q_m{13.5};      // [mol/kg]
    ExpressionParam T_0{273.15};    // [K]
    ExpressionParam b2_0{3.262e-2}; // [1/Pa]
    ExpressionParam Q2{46170.0};    // [J/mol]
    ExpressionParam f0{0.286};      // [-]
    ExpressionParam alpha{0.0073};  // [-]
    ExpressionParam b3_0{7.1e-5};   // [1/Pa]
    ExpressionParam Q3{41370.0};    // [J/mol]
    ExpressionParam n{23.6};        // [-]

    void EvaluateExpressions(const EvalContext& ctx) {
      q_m.Evaluate(ctx); T_0.Evaluate(ctx); b2_0.Evaluate(ctx); Q2.Evaluate(ctx);
      f0.Evaluate(ctx); alpha.Evaluate(ctx); b3_0.Evaluate(ctx); Q3.Evaluate(ctx);
      n.Evaluate(ctx);
    }

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(cereal::make_nvp("IP_q_m", q_m), cereal::make_nvp("IP_T_0", T_0),
         cereal::make_nvp("IP_b2_0", b2_0), cereal::make_nvp("IP_Q2", Q2),
         cereal::make_nvp("IP_f0", f0), cereal::make_nvp("IP_alpha", alpha),
         cereal::make_nvp("IP_b3_0", b3_0), cereal::make_nvp("IP_Q3", Q3),
         cereal::make_nvp("IP_n", n));
    }
  };

  // The constants of TothAdIsothermParameters at T: b2, b3 [1/Pa], f [-].
  struct TothAdConstants { double b2, b3, f; };
  TothAdConstants TothAdConstantsAt(double T, const TothAdIsothermParameters& ips);

  // The multilayer factor g(u) = (1 - u)^-n at u = b3 p and its slope dg/du. It
  // is exact for 0 <= u <= u_c (TothAdLimit); above, g is its tangent at u_c, so
  // the loading stays finite, C1 and increasing through the pole at u = 1. For
  // u < 0 (integrator excursions) g = 1, the Toth isotherm: p g(b3 p) is still C1.
  struct TothAdFactorValue { double g, dg; };
  TothAdFactorValue TothAdFactor(double u, double n);
  // u_c: where g reaches kTothAdMaxFactor, and at most kTothAdMaxU. For n = 23.6
  // u_c = 0.25, about five times the saturation pressure of water for the
  // default set.
  inline constexpr double kTothAdMaxFactor = 1e3;
  inline constexpr double kTothAdMaxU = 0.95;
  double TothAdLimit(double n);

  // The loading [mol/kg] with its analytic derivatives: dq_dP at constant y and
  // T, dq_dy at constant P and T, dq_dT at constant P and y. They include the
  // smoothed mole fraction of the Toth power (IsothermFunction::Toth).
  struct TothAdDerivatives { double q, dq_dP, dq_dy, dq_dT; };
  TothAdDerivatives EvalTothAd(const TothAdIsothermParameters& ips, double T, double P, double yi);
  // Isosteric heat R T^2 (d ln p / dT)_q [J/mol] at partial pressure p > 0 [Pa]:
  //   [Q2 / (1 + w) + Q3 G - R T^2 f' (ln(1 + w) / f^2 - w ln(b2 p) / (f (1 + w)))]
  //     / [1 / (1 + w) + G],   w = (b2 p)^f,  G = d ln g / d ln p,  f' = alpha T_0 / T^2.
  double TothAdIsostericHeat(const TothAdIsothermParameters& ips, double T, double p);

  // Namespace for isotherm functions
  namespace IsothermFunction {
    void Henry(double& qi, double T, double P, double yi, const HenryIsothermParameters& ips);
    void Langmuir(double& qi, double T, double P, double yi, const LangmuirIsothermParameters& ips);
    void DualSiteLangmuir(double& qi, double T, double P, double yi, const DualSiteLangmuirIsothermParameters& ips);
    void Langmuir_Concentration(double& qi, double T, double P, double yi, const LangmuirIsothermParametersConcentration& ips);
    void DualSiteLangmuir_Concentration(double& qi, double T, double P, double yi, const DualSiteLangmuirIsothermParametersConcentration& ips);
    void AntiLangmuir(double& qi, double T, double P, double yi, const AntiLangmuirIsothermParameters& ips);
    void Freundlich(double& qi, double T, double P, double yi, const FreundlichIsothermParameters& ips);
    // q = K_f c^n with c = P y / (R T) (the ideal gas) or c from `eos`.
    void Freundlich_Concentration(double& qi, double T, double P, double yi,
                                  const FreundlichConcentrationIsothermParameters& ips,
                                  const FluidEquationOfState* eos = nullptr);
    void Sips(double& qi, double T, double P, double yi, const SipsIsothermParameters& ips);
    void Sips2(double& qi, double T, double P, double yi, const Sips2IsothermParameters& ips);
    // Single-component loading of the competitive Sips 2 kind (extended_sips_2):
    // Sips2 with the same continuation below y = 1e-5 as ExtendedSips2Isotherm.
    void ExtendedSips2(double& qi, double T, double P, double yi, const Sips2IsothermParameters& ips);
    void DualSiteSips(double& qi, double T, double P, double yi, const DualSiteSipsIsothermParameters& ips);
    void RedlichPeterson(double& qi, double T, double P, double yi, const RedlichPetersonIsothermParameters& ips);
    void Toth(double& qi, double T, double P, double yi, const TothIsothermParameters& ips);
    void Toth2(double& qi, double T, double P, double yi, const Toth2IsothermParameters& ips);
    // Single-component Arrhenius Sips loading (Schell/Casas 2012). The competitive
    // multicomponent form is handled in ArrheniusSipsIsotherm::Update/UpdateAll;
    // this evaluates the pure-component isotherm q = n_inf·(k·p)^c/(1+(k·p)^c).
    void ArrheniusSips(double& qi, double T, double P, double yi, const ArrheniusSipsIsothermParameters& ips);
    // Single-component extended Langmuir-Freundlich loading q = q_s z / (1 + z).
    void ExtendedLangmuirFreundlich(double& qi, double T, double P, double yi, const ExtendedLangmuirFreundlichIsothermParameters& ips);
    // GAB kinds: p_sat [Pa] is the component's saturation pressure at T
    // (SaturationPressure(component, T)); the relative pressure is P yi / p_sat.
    void Gab(double& qi, double T, double P, double yi, double p_sat, const GabIsothermParameters& ips);
    void GabYoung(double& qi, double T, double P, double yi, double p_sat, const GabYoungIsothermParameters& ips);
    // CO2-with-water kinds: q_w [mol/kg] is the adsorbed water loading
    // (negative values are taken as 0; 0 gives the dry isotherm).
    void TothWadst(double& qi, double T, double P, double yi, double q_w, const TothWadstIsothermParameters& ips);
    void TothHumid(double& qi, double T, double P, double yi, double q_w, const TothHumidIsothermParameters& ips);
    // CATSO: x_w [-] is the gas relative humidity of water, P y_w / p_sat,w(T)
    // (negative values are taken as 0).
    void TothCatso(double& qi, double T, double P, double yi, double x_w, const TothCatsoIsothermParameters& ips);
    // Dual-site Langmuir with its water factors (DslWaterFactors) at the
    // adsorbed water loading q_w [mol/kg]; q_w = 0 or zero factors give the
    // dry functions above exactly.
    void DualSiteLangmuir(double& qi, double T, double P, double yi, double q_w, const DualSiteLangmuirIsothermParameters& ips);
    void DualSiteLangmuir_Concentration(double& qi, double T, double P, double yi, double q_w, const DualSiteLangmuirIsothermParametersConcentration& ips);
    // Single-component multi-site Langmuir (MultiSiteLangmuirIsothermParameters).
    void MultiSiteLangmuir(double& qi, double T, double P, double yi, const MultiSiteLangmuirIsothermParameters& ips);
    // Toth-Aranovich-Donohue isotherm, TothAdIsothermParameters.
    void TothAd(double& qi, double T, double P, double yi, const TothAdIsothermParameters& ips);
    // Cubic-Langmuir (type V) water isotherm, CubicLangmuirIsothermParameters.
    void CubicLangmuir(double& qi, double T, double P, double yi, const CubicLangmuirIsothermParameters& ips);
  }

  // The Cubic-Langmuir constants at T: b1 [m3/mol], b2 [(m3/mol)^2],
  // b3 [(m3/mol)^3], d [m3/mol].
  struct CubicLangmuirConstants { double b1, b2, b3, d; };
  CubicLangmuirConstants CubicLangmuirConstantsAt(double T, const CubicLangmuirIsothermParameters& ips);
  // The Cubic-Langmuir loading [mol/kg] at concentration C [mol/m3] from the
  // constants at T (unfloored: may be negative for b0_1 < 0 at small C).
  double CubicLangmuirRawLoading(double C, double q_sb, double q_sd, const CubicLangmuirConstants& k);
  // The minimum over 0 <= C <= C_max of the Cubic-Langmuir denominator
  // 1 + b1 C + b2 C^2 + b3 C^3 at T (exact: endpoints and the stationary
  // points), and where it is reached (*C_at). The loading is defined only
  // where this is > 0.
  double CubicLangmuirDenominatorMin(const CubicLangmuirIsothermParameters& ips, double T, double C_max,
                                     double* C_at = nullptr);

  // GAB constants at temperature T: q_m [mol/kg], C [-], K [-].
  struct GabConstants { double q_m, C, K; };
  GabConstants GabConstantsAt(double T, const GabIsothermParameters& ips);
  GabConstants GabConstantsAt(double T, const GabYoungIsothermParameters& ips);

  // The relative pressure above which the GAB loading is continued: the pole
  // of q is at x = 1/K, and the loading is exact for x <= x_c = min(1, kGabMaxKx / K).
  inline constexpr double kGabMaxKx = 0.95;

  // GAB loading [mol/kg] at relative pressure x:
  //   q = q_m C K x / ((1 - K x) (1 - K x + C K x))   for 0 <= x <= x_c,
  // and, so that q stays finite, smooth (C1) and increasing everywhere,
  //   q = q_m C K x                                   for x < 0 (the Henry line),
  //   q = q(x_c) + q'(x_c) (x - x_c)                  for x > x_c,
  // with x_c = min(1, kGabMaxKx / K). With K <= kGabMaxKx (the usual case for
  // water) the GAB is therefore exact up to saturation, x = 1; with K near or
  // above 1 (BET, K = 1) it is exact up to K x = kGabMaxKx. Condensation is not
  // modelled.
  double GabLoading(double q_m, double C, double K, double x);

  // Saturation pressure p_sat(T) [Pa] of a pure component (a CoolProp fluid
  // name), from the vapour-pressure ancillary equation of the CoolProp fluid
  // file, held in the generated table component_properties.h: a closed-form
  // fit of the full Helmholtz-energy saturation curve, about 0.1 us per call
  // (water: within 0.02 % of the IAPWS-95 saturation pressure, 273-647 K). T is
  // clamped to [0.75 T_triple, T_c]; above T_c the result is p_c. NaN for a
  // component the table does not have or without an ancillary. Thread-safe
  // (the table is constant).
  double SaturationPressure(const std::string& component, double T);

  struct IsothermUpdateParams {
    IsothermUpdateParams(
      ComponentEquation& yi_,
      ComponentIndependentEquation& qi_sat_,
      vec& T_,
      vec& P_,
      const std::string& component_,
      int start_index_,
      int end_index_,
      const UserVariableRegistry* registry_ = nullptr,
      const ComponentEquation* q_map_ = nullptr
    ) : yi_map(yi_), qi_sat_map(qi_sat_), T(T_), P(P_), component(component_), start_index(start_index_), end_index(end_index_), registry(registry_), q_map(q_map_) {}
    ~IsothermUpdateParams() = default;

    ComponentEquation& yi_map;
    ComponentIndependentEquation& qi_sat_map;
    vec& T;
    vec& P;
    const std::string& component;
    int start_index;
    int end_index;
    const UserVariableRegistry* registry = nullptr;
    // The adsorbent's actual (rate-equation) loadings, component -> q
    // [mol/kg]. Only the kinds that depend on another component's loading
    // read it (toth_wadst, toth_humid: the water loading); null leaves them
    // at their dry limit.
    const ComponentEquation* q_map = nullptr;
    // The EOS of the run (Equations::equation_of_state), which the
    // concentration kinds use for c_i; null is the ideal gas.
    const FluidEquationOfState* eos = nullptr;

    const FluidEquationOfState& EquationOfStateOrGas() const {
      static const FluidEquationOfState gas{};
      return eos ? *eos : gas;
    }
  };

  // Per-component isotherm parameters, keyed by component name.
  //
  // An ordered map, not std::unordered_map: competitive isotherms sum over
  // every component (the 1 + sum_j b_j c_j denominators), so iteration order
  // is summation order. An unordered_map's order depends on the standard
  // library's hash and on insertion history (the order of the entries in the
  // deck file, itself the iteration order of whichever library saved it), so a
  // deck and its re-saved copy could run to different numbers. With FMA
  // contraction (Apple clang on arm64 by default) even a two-component sum
  // depends on the order: fma(x2, c2, x1*c1) != fma(x1, c1, x2*c2). std::map
  // iterates in key order whatever the history; cereal writes both map kinds
  // identically ({key, value} arrays), so decks are unaffected.
  template <class P>
  using ParamMap = std::map<std::string, P>;

  // Keys of a per-component parameter map (used by IIsotherm::GetComponents).
  template <class Map>
  std::vector<std::string> ComponentKeys(const Map& params) {
    std::vector<std::string> keys;
    keys.reserve(params.size());
    for (const auto& [component, p] : params) keys.push_back(component);
    return keys;
  }

  class IIsotherm {
  public:
    virtual ~IIsotherm() = default;
    virtual void Update(IsothermUpdateParams& params) = 0;
    // Update several components owned by this isotherm in one call. The
    // default loops over the per-component Update; competitive (extended)
    // isotherms override this to share the per-cell denominator across
    // components instead of recomputing it for each one.
    virtual void UpdateAll(IsothermUpdateParams& params, const std::vector<std::string>& components) {
      for (const auto& comp : components) {
        IsothermUpdateParams p(params.yi_map, params.qi_sat_map, params.T, params.P,
                               comp, params.start_index, params.end_index, params.registry, params.q_map);
        p.eos = params.eos;
        Update(p);
      }
    }
    virtual void RemoveComponent(const std::string& component) = 0;
    // Components this isotherm holds parameters for (the keys of its params_).
    virtual std::vector<std::string> GetComponents() const = 0;
    virtual IsothermType GetIsothermType() = 0;
    virtual void EvaluateExpressions(const EvalContext& ctx) {}

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar) {}
  };

  // Every concrete isotherm is a per-component map of one parameter class plus
  // the same bookkeeping: construction for one component, component removal,
  // key listing, expression evaluation and serialisation. This base supplies
  // all of it; a concrete isotherm only adds Update (and UpdateAll when it is
  // competitive). The archive layout is unchanged: the parameter map is still
  // written under kParamsNvp directly after the IIsotherm base, and each
  // concrete class keeps its own cereal_class_version.
  inline constexpr char kIsothermParamsNvp[] = "Isotherm_Params";
  inline constexpr char kIsoParamsNvp[] = "ISO_Params";  // the Inert and Henry archives

  template <class Params, IsothermType kType, const char* kParamsNvp = kIsothermParamsNvp>
  class ParamIsotherm : public IIsotherm {
  public:
    ParamIsotherm() = default;
    explicit ParamIsotherm(std::string component) { params_[std::move(component)]; }
    void RemoveComponent(const std::string& component) override { params_.erase(component); }
    std::vector<std::string> GetComponents() const override { return ComponentKeys(params_); }
    IsothermType GetIsothermType() override { return kType; }
    void EvaluateExpressions(const EvalContext& ctx) override {
      for (auto& [c, p] : params_) p.EvaluateExpressions(ctx);
    }

    ParamMap<Params> params_{};

  private:
    friend class cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const /*version*/) {
      ar(
        cereal::virtual_base_class<IIsotherm>(this),
        cereal::make_nvp(kParamsNvp, params_)
      );
    }
  };

  class InertIsotherm : public ParamIsotherm<InertIsothermParameters, IsothermType::INERT, kIsoParamsNvp> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class HenryIsotherm : public ParamIsotherm<HenryIsothermParameters, IsothermType::HENRY, kIsoParamsNvp> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class LangmuirIsotherm : public ParamIsotherm<LangmuirIsothermParameters, IsothermType::SINGLE_SITE_LANGMUIR_P> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class AntiLangmuirIsotherm : public ParamIsotherm<AntiLangmuirIsothermParameters, IsothermType::ANTI_LANGMUIR> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class FreundlichIsotherm : public ParamIsotherm<FreundlichIsothermParameters, IsothermType::FREUNDLICH> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };
  
  class FreundlichIsotherm_Concentration
      : public ParamIsotherm<FreundlichConcentrationIsothermParameters, IsothermType::FREUNDLICH_C> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class SipsIsotherm : public ParamIsotherm<SipsIsothermParameters, IsothermType::SIPS> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class Sips2Isotherm : public ParamIsotherm<Sips2IsothermParameters, IsothermType::SIPS_2> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // Competitive Sips 2: q_i = q_max,i z_i / (1 + sum_j z_j), z_i = (b_i P y_i)^{s_i}.
  // Below y_i = 1e-5 each z_i is continued by a quadratic in y_i (exact above,
  // zero at y_i = 0, finite slope); see docs/isotherms.md, "Competitive Sips
  // kinds near zero mole fraction". ArrheniusSipsIsotherm does the same.
  class ExtendedSips2Isotherm : public ParamIsotherm<Sips2IsothermParameters, IsothermType::EXTENDED_SIPS_2> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };
  
  // Competitive Sips with Arrhenius n_inf(T), k(T) and an arctan-shaped exponent
  // c(T), matching Schell/Casas et al. (2012). See ArrheniusSipsIsothermParameters
  // for the exact functional forms. Like ExtendedSips2Isotherm this is inherently
  // competitive: the loading of each component shares a common denominator, and
  // each term is continued below y_i = 1e-5 in the same way.
  class ArrheniusSipsIsotherm : public ParamIsotherm<ArrheniusSipsIsothermParameters, IsothermType::ARRHENIUS_SIPS> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  // Competitive (shared denominator) extended Langmuir-Freundlich; see
  // ExtendedLangmuirFreundlichIsothermParameters.
  class ExtendedLangmuirFreundlichIsotherm : public ParamIsotherm<ExtendedLangmuirFreundlichIsothermParameters, IsothermType::EXTENDED_LANGMUIR_FREUNDLICH> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  // GAB kinds: each component's loading depends on its own relative pressure
  // only (not competitive). See GabIsothermParameters / GabYoungIsothermParameters.
  class GabIsotherm : public ParamIsotherm<GabIsothermParameters, IsothermType::GAB> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class GabYoungIsotherm : public ParamIsotherm<GabYoungIsothermParameters, IsothermType::GAB_YOUNG> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // CO2 kinds that read the adsorbed water loading (IsothermUpdateParams::
  // q_map, component kCoadsorbedWaterComponent); see TothWadstIsothermParameters
  // and TothHumidIsothermParameters.
  class TothWadstIsotherm : public ParamIsotherm<TothWadstIsothermParameters, IsothermType::TOTH_WADST> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class TothHumidIsotherm : public ParamIsotherm<TothHumidIsothermParameters, IsothermType::TOTH_HUMID> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // CO2 kind that reads the gas relative humidity of kCoadsorbedWaterComponent
  // (yi_map and its saturation pressure); see TothCatsoIsothermParameters.
  class TothCatsoIsotherm : public ParamIsotherm<TothCatsoIsothermParameters, IsothermType::TOTH_CATSO> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // Cubic-Langmuir (type V) water isotherm; not competitive (its own
  // concentration only). See CubicLangmuirIsothermParameters.
  class CubicLangmuirIsotherm : public ParamIsotherm<CubicLangmuirIsothermParameters, IsothermType::CUBIC_LANGMUIR> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class DualSiteSipsIsotherm : public ParamIsotherm<DualSiteSipsIsothermParameters, IsothermType::DUAL_SITE_SIPS> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };
  
  class RedlichPetersonIsotherm : public ParamIsotherm<RedlichPetersonIsothermParameters, IsothermType::REDLICH_PETERSON> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };
  
  class TothIsotherm : public ParamIsotherm<TothIsothermParameters, IsothermType::TOTH> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class Toth2Isotherm : public ParamIsotherm<Toth2IsothermParameters, IsothermType::TOTH_2> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class ExtendedLangmuirIsotherm : public ParamIsotherm<LangmuirIsothermParameters, IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_P> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  class ExtendedLangmuirIsotherm_Concentration : public ParamIsotherm<LangmuirIsothermParametersConcentration, IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_C> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  class DualSiteLangmuirIsotherm : public ParamIsotherm<DualSiteLangmuirIsothermParameters, IsothermType::DUAL_SITE_LANGMUIR_P> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class ExtendedDualSiteLangmuirIsotherm : public ParamIsotherm<DualSiteLangmuirIsothermParameters, IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_P> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  class ExtendedDualSiteLangmuirIsotherm_Concentration : public ParamIsotherm<DualSiteLangmuirIsothermParametersConcentration, IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_C> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  class LangmuirIsotherm_Concentration : public ParamIsotherm<LangmuirIsothermParametersConcentration, IsothermType::SINGLE_SITE_LANGMUIR_C> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  class DualSiteLangmuirIsotherm_Concentration : public ParamIsotherm<DualSiteLangmuirIsothermParametersConcentration, IsothermType::DUAL_SITE_LANGMUIR_C> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // Multi-site Langmuir, each component on its own; see
  // MultiSiteLangmuirIsothermParameters.
  class MultiSiteLangmuirIsotherm : public ParamIsotherm<MultiSiteLangmuirIsothermParameters, IsothermType::MULTI_SITE_LANGMUIR_P> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // Competitive multi-site Langmuir: the components of this isotherm share the
  // vacant fraction v, one scalar root per cell.
  class ExtendedMultiSiteLangmuirIsotherm : public ParamIsotherm<MultiSiteLangmuirIsothermParameters, IsothermType::EXTENDED_MULTI_SITE_LANGMUIR_P> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
    void UpdateAll(IsothermUpdateParams& state, const std::vector<std::string>& components) override;
  };

  // Toth-Aranovich-Donohue; see TothAdIsothermParameters.
  class TothAdIsotherm : public ParamIsotherm<TothAdIsothermParameters, IsothermType::TOTH_AD> {
  public:
    using ParamIsotherm::ParamIsotherm;
    void Update(IsothermUpdateParams& state) override;
  };

  // Factory Functions
  inline std::unique_ptr<IIsotherm> CreateIsotherm(IsothermType type, std::string component) {
    switch (type) {
    case IsothermType::INERT: return std::make_unique<InertIsotherm>(component);
    case IsothermType::HENRY: return std::make_unique<HenryIsotherm>(component);
    case IsothermType::SINGLE_SITE_LANGMUIR_P: return std::make_unique<LangmuirIsotherm>(component);
    case IsothermType::SINGLE_SITE_LANGMUIR_C: return std::make_unique<LangmuirIsotherm_Concentration>(component);
    case IsothermType::DUAL_SITE_LANGMUIR_P: return std::make_unique<DualSiteLangmuirIsotherm>(component);
    case IsothermType::DUAL_SITE_LANGMUIR_C: return std::make_unique<DualSiteLangmuirIsotherm_Concentration>(component);
    case IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_P: return std::make_unique<ExtendedLangmuirIsotherm>(component);
    case IsothermType::EXTENDED_SINGLE_SITE_LANGMUIR_C: return std::make_unique<ExtendedLangmuirIsotherm_Concentration>(component);
    case IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_P: return std::make_unique<ExtendedDualSiteLangmuirIsotherm>(component);
    case IsothermType::EXTENDED_DUAL_SITE_LANGMUIR_C: return std::make_unique<ExtendedDualSiteLangmuirIsotherm_Concentration>(component);
    case IsothermType::ANTI_LANGMUIR: return std::make_unique<AntiLangmuirIsotherm>(component);
    case IsothermType::FREUNDLICH: return std::make_unique<FreundlichIsotherm>(component);
    case IsothermType::SIPS: return std::make_unique<SipsIsotherm>(component);
    case IsothermType::SIPS_2: return std::make_unique<Sips2Isotherm>(component);
    case IsothermType::EXTENDED_SIPS_2: return std::make_unique<ExtendedSips2Isotherm>(component);
    case IsothermType::DUAL_SITE_SIPS: return std::make_unique<DualSiteSipsIsotherm>(component);
    case IsothermType::REDLICH_PETERSON: return std::make_unique<RedlichPetersonIsotherm>(component);
    case IsothermType::TOTH: return std::make_unique<TothIsotherm>(component);
    case IsothermType::TOTH_2: return std::make_unique<Toth2Isotherm>(component);
    case IsothermType::ARRHENIUS_SIPS: return std::make_unique<ArrheniusSipsIsotherm>(component);
    case IsothermType::EXTENDED_LANGMUIR_FREUNDLICH: return std::make_unique<ExtendedLangmuirFreundlichIsotherm>(component);
    case IsothermType::GAB: return std::make_unique<GabIsotherm>(component);
    case IsothermType::GAB_YOUNG: return std::make_unique<GabYoungIsotherm>(component);
    case IsothermType::TOTH_WADST: return std::make_unique<TothWadstIsotherm>(component);
    case IsothermType::TOTH_HUMID: return std::make_unique<TothHumidIsotherm>(component);
    case IsothermType::CUBIC_LANGMUIR: return std::make_unique<CubicLangmuirIsotherm>(component);
    case IsothermType::FREUNDLICH_C: return std::make_unique<FreundlichIsotherm_Concentration>(component);
    case IsothermType::TOTH_CATSO: return std::make_unique<TothCatsoIsotherm>(component);
    case IsothermType::MULTI_SITE_LANGMUIR_P: return std::make_unique<MultiSiteLangmuirIsotherm>(component);
    case IsothermType::EXTENDED_MULTI_SITE_LANGMUIR_P: return std::make_unique<ExtendedMultiSiteLangmuirIsotherm>(component);
    case IsothermType::TOTH_AD: return std::make_unique<TothAdIsotherm>(component);
    default: return nullptr;
    }
  }

} // end adsim namespace

// Class versions live next to the inline serialize templates: every
// translation unit that saves or loads a deck must see the same numbers.
CEREAL_CLASS_VERSION(adsim::InertIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::HenryIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::LangmuirIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::AntiLangmuirIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::FreundlichIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::SipsIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::Sips2Isotherm, 2);
CEREAL_CLASS_VERSION(adsim::ExtendedSips2Isotherm, 2);
CEREAL_CLASS_VERSION(adsim::DualSiteSipsIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::RedlichPetersonIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::TothIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::Toth2Isotherm, 2);
CEREAL_CLASS_VERSION(adsim::ArrheniusSipsIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::ExtendedLangmuirFreundlichIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::GabIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::GabYoungIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::TothWadstIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::TothHumidIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::CubicLangmuirIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::FreundlichIsotherm_Concentration, 1);
CEREAL_CLASS_VERSION(adsim::TothCatsoIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::MultiSiteLangmuirIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::ExtendedMultiSiteLangmuirIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::TothAdIsotherm, 1);
CEREAL_CLASS_VERSION(adsim::ExtendedLangmuirIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::DualSiteLangmuirIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::ExtendedDualSiteLangmuirIsotherm, 2);
CEREAL_CLASS_VERSION(adsim::LangmuirIsotherm_Concentration, 2);
CEREAL_CLASS_VERSION(adsim::ExtendedLangmuirIsotherm_Concentration, 2);
CEREAL_CLASS_VERSION(adsim::DualSiteLangmuirIsotherm_Concentration, 2);
CEREAL_CLASS_VERSION(adsim::ExtendedDualSiteLangmuirIsotherm_Concentration, 2);
