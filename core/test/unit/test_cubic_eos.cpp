/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The general cubic equation of state (CubicEOS, equation_of_state.h):
// Peng-Robinson and Soave-Redlich-Kwong.
//
//  1. The closed forms against the derivatives of the residual Helmholtz
//     energy (Michelsen & Mollerup, ch. 3)
//       A^R(T, V, n) = -N R T ln(1 - B_n / V)
//                      - D_n / (Delta B_n) ln((V + d1 B_n) / (V + d2 B_n)),
//     B_n = sum n_i b_i, D_n = sum n_i n_j a_ij. The derivatives are taken
//     with hyper-dual numbers in long double (Fike & Alonso, AIAA 2011-886:
//     the multi-variable generalisation of the complex step), so the first
//     and second derivatives have no truncation error and no subtractive
//     cancellation. Nothing in the reference uses the closed forms.
//  2. Identities: sum y_i h_bar_i^R = h^R, sum y_i v_bar_i = v, Gibbs-Duhem
//     (sum_i y_i d ln phi_i = 0 at fixed T, P), h_bar_i^R against
//     -R T^2 d ln phi_i / dT and v_bar_i against dV / dn_i at fixed T, P.
//     These finite differences go through the vapour-root solve in double;
//     they are central differences with one Richardson extrapolation.
//  3. Golden values from CoolProp 8.1.0 (PR and SRK backends, k_ij = 0) at
//     six states, and the Joule-Thomson coefficient. The engine does not
//     use CoolProp; cubic_eos_coolprop_golden.py prints these tables.
//  4. The exact ideal-gas limit Omega_a = Omega_b = 0, the Omega constants,
//     the vapour-root rule and the stability checks.

#include <gtest/gtest.h>

#include "adsim/equations/equation_of_state.h"
#include "adsim/objects/component_properties.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace {

  using adsim::CubicEOS;
  using adsim::CubicMixture;
  using adsim::CubicModel;
  constexpr double R = CubicEOS::R;

  double Rel(double a, double b) { return std::abs(a - b) / std::max(std::abs(b), 1e-300); }

  // ---------------------------------------------------------------------------
  // Hyper-dual numbers: f + e1 f_1 + e2 f_2 + e1 e2 f_12 with e1^2 = e2^2 = 0.
  // Seeding x.e1 = dx/dp, x.e2 = dx/dq gives f_1 = df/dp, f_2 = df/dq and
  // f_12 = d2f/dpdq exactly (to rounding).
  // ---------------------------------------------------------------------------
  using LD = long double;
  struct HD {
    LD f = 0, e1 = 0, e2 = 0, e12 = 0;
    HD() = default;
    HD(LD x) : f(x) {}  // NOLINT: constants promote implicitly
    HD(LD x, LD a, LD b, LD c) : f(x), e1(a), e2(b), e12(c) {}
  };
  HD operator+(const HD& a, const HD& b) { return {a.f + b.f, a.e1 + b.e1, a.e2 + b.e2, a.e12 + b.e12}; }
  HD operator-(const HD& a, const HD& b) { return {a.f - b.f, a.e1 - b.e1, a.e2 - b.e2, a.e12 - b.e12}; }
  HD operator-(const HD& a) { return {-a.f, -a.e1, -a.e2, -a.e12}; }
  HD operator*(const HD& a, const HD& b) {
    return {a.f * b.f, a.e1 * b.f + a.f * b.e1, a.e2 * b.f + a.f * b.e2,
            a.e12 * b.f + a.e1 * b.e2 + a.e2 * b.e1 + a.f * b.e12};
  }
  // g(x) from g, g', g'' at x.f.
  HD Chain(const HD& x, LD g, LD g1, LD g2) { return {g, g1 * x.e1, g1 * x.e2, g1 * x.e12 + g2 * x.e1 * x.e2}; }
  HD Inv(const HD& x) { return Chain(x, 1 / x.f, -1 / (x.f * x.f), 2 / (x.f * x.f * x.f)); }
  HD operator/(const HD& a, const HD& b) { return a * Inv(b); }
  HD Log(const HD& x) { return Chain(x, std::log(x.f), 1 / x.f, -1 / (x.f * x.f)); }
  HD Sqrt(const HD& x) {
    const LD s = std::sqrt(x.f);
    return Chain(x, s, 0.5L / s, -0.25L / (s * x.f));
  }

  // A^R(T, V, n) of the EOS's parameters, from their definitions.
  HD ResidualHelmholtz(const CubicEOS& e, const HD& T, const HD& V, const std::vector<HD>& n) {
    const std::size_t nc = e.n;
    HD N, Bn, Dn;
    std::vector<HD> s(nc);
    for (std::size_t i = 0; i < nc; ++i) {
      N = N + n[i];
      Bn = Bn + n[i] * HD(LD(e.b_i[i]));
      s[i] = HD(LD(e.sqrt_a_c[i])) * (HD(1) + HD(LD(e.kappa[i])) * (HD(1) - Sqrt(T / HD(LD(e.T_c[i])))));
    }
    for (std::size_t i = 0; i < nc; ++i)
      for (std::size_t j = 0; j < nc; ++j)
        Dn = Dn + n[i] * n[j] * HD(1 - LD(e.BinaryInteraction(i, j))) * s[i] * s[j];
    const LD d1 = e.c.delta1, d2 = e.c.delta2;
    return -(N * HD(LD(R)) * T * Log(HD(1) - Bn / V)) -
           Dn / (HD(d1 - d2) * Bn) * Log((V + HD(d1) * Bn) / (V + HD(d2) * Bn));
  }

  struct Reference {
    LD P, PT, Pv, Tbeta, hR, cvR, cpR, Z;
    std::vector<LD> lnphi;
  };

  // Every quantity from A^R at (T, v, y), with N = 1 mol (V = v).
  Reference FromHelmholtz(const CubicEOS& e, double T_, double v_, const std::vector<double>& y) {
    const LD T = T_, V = v_, RL = R;
    auto nf = [&]() { return std::vector<HD>(y.begin(), y.end()); };
    // A_V and A_VV: seed V in both directions.
    const HD aV = ResidualHelmholtz(e, HD(T), HD(V, 1, 1, 0), nf());
    // A_T and A_TT.
    const HD aT = ResidualHelmholtz(e, HD(T, 1, 1, 0), HD(V), nf());
    // A_TV.
    const HD aTV = ResidualHelmholtz(e, HD(T, 1, 0, 0), HD(V, 0, 1, 0), nf());
    Reference r;
    r.P = -aV.e1 + RL * T / V;
    r.PT = -aTV.e12 + RL / V;
    r.Pv = -aV.e12 - RL * T / (V * V);
    r.Tbeta = -T * r.PT / (V * r.Pv);
    r.Z = r.P * V / (RL * T);
    const LD UR = aT.f - T * aT.e1;  // -T^2 d(A/T)/dT
    r.hR = UR + r.P * V - RL * T;
    r.cvR = -T * aT.e12;
    r.cpR = r.cvR - RL - T * r.PT * r.PT / r.Pv;
    for (std::size_t i = 0; i < e.n; ++i) {
      std::vector<HD> m = nf();
      m[i].e1 = 1;
      const HD ai = ResidualHelmholtz(e, HD(T), HD(V), m);
      r.lnphi.push_back(ai.e1 / (RL * T) - std::log(r.Z));
    }
    return r;
  }

  // ---------------------------------------------------------------------------
  // The test states (the engine's generated critical constants and acentric
  // factors; k_ij = -0.017 for CO2 with N2 to exercise the mixing derivatives).
  // ---------------------------------------------------------------------------
  struct State {
    std::string label;
    std::vector<std::string> components;
    std::vector<double> y;
    double T, P;
  };
  const std::vector<State>& States() {
    static const std::vector<State> s = {
        {"Kr 9 bar", {"Krypton"}, {1.0}, 303.15, 9e5},
        {"Kr/Xe 93/7 9 bar", {"Krypton", "Xenon"}, {0.93, 0.07}, 303.15, 9e5},
        {"CO2 10 bar", {"CarbonDioxide"}, {1.0}, 303.15, 10e5},
        {"CO2/N2 10/90 10 bar", {"CarbonDioxide", "Nitrogen"}, {0.10, 0.90}, 303.15, 10e5},
        {"CO2/N2 50/50 30 bar", {"CarbonDioxide", "Nitrogen"}, {0.5, 0.5}, 313.15, 30e5},
        {"H2/CH4/CO2 70/20/10 30 bar", {"Hydrogen", "Methane", "CarbonDioxide"}, {0.7, 0.2, 0.1}, 300.0, 30e5},
    };
    return s;
  }

  CubicEOS EngineEOS(CubicModel model, const State& s) {
    std::vector<double> Tc, Pc, w;
    for (const auto& c : s.components) {
      const adsim::ComponentProperties* p = adsim::FindComponentProperties(c);
      EXPECT_NE(p, nullptr) << c;
      Tc.push_back(p->T_critical);
      Pc.push_back(p->p_critical);
      w.push_back(p->acentric);
    }
    CubicEOS e = CubicEOS::Make(model, Tc.size(), Tc.data(), Pc.data(), w.data());
    if (s.components.size() == 2 && s.components[0] == "CarbonDioxide") e.SetBinaryInteraction(0, 1, -0.017);
    return e;
  }

  const char* Name(CubicModel m) { return m == CubicModel::PengRobinson ? "PR" : "SRK"; }
  constexpr std::array<CubicModel, 2> kModels = {CubicModel::PengRobinson, CubicModel::SoaveRedlichKwong};

  std::vector<double> LnPhi(const CubicEOS& e, double T, double P, const std::vector<double>& y) {
    const CubicMixture m = e.Mix(T, y.data());
    std::vector<double> out(e.n);
    e.LnFugacityCoefficients(T, P, e.CompressibilityFactor(T, P, m), m, out.data());
    return out;
  }

  // Central difference with one Richardson step: (4 D(h/2) - D(h)) / 3.
  template <class F>
  double Richardson(F&& f, double x, double h) {
    auto D = [&](double k) { return (f(x + k) - f(x - k)) / (2 * k); };
    return (4 * D(h / 2) - D(h)) / 3;
  }

} // namespace

// The acentric factor of the generated table (the pinned CoolProp fluid files'
// EOS[0].acentric).
TEST(CubicEOS, AcentricFactorsInTheComponentTable) {
  EXPECT_EQ(adsim::FindComponentProperties("CarbonDioxide")->acentric, 0.22394);
  EXPECT_EQ(adsim::FindComponentProperties("Nitrogen")->acentric, 0.0372);
  EXPECT_EQ(adsim::FindComponentProperties("Methane")->acentric, 0.01142);
  EXPECT_EQ(adsim::FindComponentProperties("Krypton")->acentric, -0.00089);
  for (const auto& c : adsim::kComponentProperties) {
    EXPECT_TRUE(std::isfinite(c.acentric)) << c.name;
    EXPECT_GT(c.acentric, -0.5) << c.name;
    EXPECT_LT(c.acentric, 1.0) << c.name;
  }
}

// The Omega constants are the exact critical-point roots: at A = Omega_a,
// B = Omega_b the cubic in Z is (Z - Z_c)^3, so c1 = c2^2 / 3 and c0 = c2^3 / 27.
TEST(CubicEOS, OmegaConstantsSolveTheCriticalConditions) {
  for (CubicModel model : kModels) {
    const auto& k = adsim::CubicModelConstants(model);
    const double A = k.omega_a, B = k.omega_b, d1 = k.delta1, d2 = k.delta2;
    const double c2 = (d1 + d2 - 1) * B - 1;
    const double c1 = A + d1 * d2 * B * B - (d1 + d2) * B * (B + 1);
    const double c0 = -(A * B + d1 * d2 * B * B * (B + 1));
    EXPECT_NEAR(c1, c2 * c2 / 3, 1e-15) << Name(model);
    EXPECT_NEAR(c0, c2 * c2 * c2 / 27, 1e-15) << Name(model);
  }
  const double c = std::cbrt(2.0) - 1;
  EXPECT_LT(Rel(adsim::kSoaveRedlichKwongConstants.omega_a, 1 / (9 * c)), 1e-15);
  EXPECT_LT(Rel(adsim::kSoaveRedlichKwongConstants.omega_b, c / 3), 1e-15);
  EXPECT_NEAR(adsim::kPengRobinsonConstants.delta1 * adsim::kPengRobinsonConstants.delta2, -1.0, 1e-15);
}

// (1) The closed forms against the derivatives of A^R.
TEST(CubicEOS, ClosedFormsMatchTheResidualHelmholtzEnergy) {
  for (CubicModel model : kModels) {
    for (const State& s : States()) {
      SCOPED_TRACE(std::string(Name(model)) + " " + s.label);
      const CubicEOS e = EngineEOS(model, s);
      const CubicMixture m = e.Mix(s.T, s.y.data());
      const double Z = e.CompressibilityFactor(s.T, s.P, m);
      ASSERT_TRUE(std::isfinite(Z));
      const double v = Z * R * s.T / s.P;
      const auto cf = e.Properties(s.T, v, m);
      const Reference ref = FromHelmholtz(e, s.T, v, s.y);

      EXPECT_LT(Rel(cf.P, double(ref.P)), 1e-14);
      EXPECT_LT(Rel(cf.P, s.P), 1e-14);  // the root solves the cubic
      EXPECT_LT(Rel(cf.dPdT, double(ref.PT)), 1e-14);
      EXPECT_LT(Rel(cf.dPdv, double(ref.Pv)), 1e-14);
      EXPECT_LT(Rel(cf.T_beta, double(ref.Tbeta)), 1e-14);
      EXPECT_LT(Rel(cf.Z, double(ref.Z)), 1e-14);
      EXPECT_LT(Rel(cf.h_R, double(ref.hR)), 1e-13);
      EXPECT_LT(Rel(cf.cv_R, double(ref.cvR)), 1e-13);
      EXPECT_LT(Rel(cf.cp_R, double(ref.cpR)), 1e-13);
      EXPECT_LT(Rel(e.Pressure(s.T, 1 / v, m), s.P), 1e-14);

      std::vector<double> lnphi(e.n);
      e.LnFugacityCoefficients(s.T, s.P, Z, m, lnphi.data());
      for (std::size_t i = 0; i < e.n; ++i) EXPECT_NEAR(lnphi[i], double(ref.lnphi[i]), 1e-14) << i;

      EXPECT_TRUE(e.MechanicallyStable(s.T, v, m));
      EXPECT_LT(cf.dPdv, 0.0);
    }
  }
}

// (2) The identities and the finite-difference checks of h_bar_i^R and v_bar_i.
TEST(CubicEOS, PartialMolarPropertiesSatisfyTheIdentities) {
  for (CubicModel model : kModels) {
    for (const State& s : States()) {
      SCOPED_TRACE(std::string(Name(model)) + " " + s.label);
      const CubicEOS e = EngineEOS(model, s);
      const std::size_t nc = e.n;
      const CubicMixture m = e.Mix(s.T, s.y.data());
      const double Z = e.CompressibilityFactor(s.T, s.P, m);
      const double v = Z * R * s.T / s.P;
      const auto cf = e.Properties(s.T, v, m);

      std::vector<double> hbar(nc), vbar(nc), Zbar(nc);
      e.PartialMolarResidualEnthalpies(s.T, s.P, Z, m, hbar.data());
      e.PartialMolarVolumes(s.T, s.P, Z, m, vbar.data(), Zbar.data());

      // Euler sums.
      double sh = 0, sv = 0, sZ = 0;
      for (std::size_t i = 0; i < nc; ++i) {
        sh += s.y[i] * hbar[i];
        sv += s.y[i] * vbar[i];
        sZ += s.y[i] * Zbar[i];
        EXPECT_NEAR(Zbar[i], s.P * vbar[i] / (R * s.T), 1e-14) << i;
      }
      EXPECT_LT(Rel(sh, cf.h_R), 1e-13);
      EXPECT_LT(Rel(sv, v), 1e-14);
      EXPECT_LT(Rel(sZ, Z), 1e-14);

      // h_bar_i^R = -R T^2 (d ln phi_i / dT)_{P,y}.
      for (std::size_t i = 0; i < nc; ++i) {
        const double d = Richardson([&](double T) { return LnPhi(e, T, s.P, s.y)[i]; }, s.T, 0.2);
        EXPECT_NEAR(hbar[i], -R * s.T * s.T * d, 1e-9 * std::max(1.0, std::abs(hbar[i]))) << i;
      }

      // v_bar_i = (dV / dn_i)_{T,P}, V(n) = N Z(T, P, n / N) R T / P.
      auto Vof = [&](std::vector<double> n) {
        double N = 0;
        for (double x : n) N += x;
        for (double& x : n) x /= N;
        const CubicMixture mm = e.Mix(s.T, n.data());
        return N * e.CompressibilityFactor(s.T, s.P, mm) * R * s.T / s.P;
      };
      for (std::size_t i = 0; i < nc; ++i) {
        const double d = Richardson([&](double ni) { auto n = s.y; n[i] = ni; return Vof(n); }, s.y[i], 1e-3);
        EXPECT_LT(Rel(vbar[i], d), 1e-9) << i;
      }

      // Gibbs-Duhem: sum_i y_i (d ln phi_i / dn_k)_{T,P} = 0 for every k.
      if (nc > 1) {
        for (std::size_t k = 0; k < nc; ++k) {
          double gd = 0;
          for (std::size_t i = 0; i < nc; ++i) {
            gd += s.y[i] * Richardson([&](double nk) {
              auto n = s.y;
              n[k] = nk;
              double N = 0;
              for (double x : n) N += x;
              for (double& x : n) x /= N;
              return LnPhi(e, s.T, s.P, n)[i];
            }, s.y[k], 1e-3);
          }
          EXPECT_NEAR(gd, 0.0, 1e-10) << k;
        }
      }
    }
  }
}

// (3) Golden values from CoolProp 8.1.0, AbstractState("PR" | "SRK"), every
// k_ij = 0, phase forced to gas, PT_INPUTS. R = 8.31446261815324 J/(mol K) in
// CoolProp and in the engine. The critical constants and acentric factors
// are those of CoolProp's cubic library (get_fluid_constant), printed with
// the values; cubic_eos_coolprop_golden.py regenerates this table.
// Columns: label, model, n, Tc [K], Pc [Pa], omega, y, T [K], P [Pa];
// Z (compressibility_factor), T beta (T isobaric_expansion_coefficient),
// h^R [J/mol] (hmolar_residual), c_p^R [J/(mol K)] (cpmolar - cp0molar),
// ln phi_i (log fugacity_coefficient(i)).
namespace {
  struct Golden {
    const char* label;
    CubicModel model;
    std::size_t n;
    std::array<double, 3> Tc, Pc, w, y;
    double T, P;
    double Z, Tbeta, hR, cpR;
    std::array<double, 3> lnphi;
  };
  const Golden kGolden[] = {
    // CoolProp 8.1.0, R = 8.31446261815324 J/(mol K)
    {"PR Kr 9 bar", CubicModel::PengRobinson, 1, {209.48}, {5525000.0}, {-0.00089}, {1.0}, 303.15, 900000.0,
     0.9785269518336759, 1.0691080568783478, -169.37059672918417, 0.8789464608838848, {-0.021549420072849667}},
    {"PR Kr/Xe 93/7 9 bar", CubicModel::PengRobinson, 2, {209.48, 289.733}, {5525000.0, 5842000.0}, {-0.00089, 0.00363}, {0.93, 0.07}, 303.15, 900000.0,
     0.9767756763029478, 1.073887272276028, -180.47571239512612, 0.9309217509239787, {-0.021518676810431167, -0.04677472736459139}},
    {"PR CO2 10 bar", CubicModel::PengRobinson, 1, {304.1282}, {7377300.0}, {0.22394}, {1.0}, 303.15, 1000000.0,
     0.9466956201805177, 1.1809140928057382, -414.9795551840152, 2.3881802986197087, {-0.05260582249975161}},
    {"PR CO2/N2 10/90 10 bar", CubicModel::PengRobinson, 2, {304.1282, 126.192}, {7377300.0, 3395800.0}, {0.22394, 0.0372}, {0.1, 0.9}, 303.15, 1000000.0,
     0.9931483074199763, 1.0376520374356941, -95.41722931137876, 0.6276780841038097, {-0.03719481837854105, -0.0036843970938133714}},
    {"PR CO2/N2 50/50 30 bar", CubicModel::PengRobinson, 2, {304.1282, 126.192}, {7377300.0, 3395800.0}, {0.22394, 0.0372}, {0.5, 0.5}, 313.15, 3000000.0,
     0.9397313074577773, 1.2467152391149299, -598.0729160118946, 3.682530937396457, {-0.12937170087937397, 0.00610155751213778}},
    {"PR H2/CH4/CO2 70/20/10 30 bar", CubicModel::PengRobinson, 3, {33.145, 190.564, 304.1282}, {1296400.0, 4599200.0, 7377300.0}, {-0.219, 0.01142, 0.22394}, {0.7, 0.2, 0.1}, 300.0, 3000000.0,
     0.9924194325558927, 1.050518757641285, -131.90023479456218, 0.8135404668732917, {0.014008925731955885, -0.046042995795035735, -0.09175484565278094}},
    {"SRK Kr 9 bar", CubicModel::SoaveRedlichKwong, 1, {209.48}, {5525000.0}, {-0.00089}, {1.0}, 303.15, 900000.0,
     0.9827138273308074, 1.063825249068745, -156.85815184894432, 0.8925250747857412, {-0.017319989654259772}},
    {"SRK Kr/Xe 93/7 9 bar", CubicModel::SoaveRedlichKwong, 2, {209.48, 289.733}, {5525000.0, 5842000.0}, {-0.00089, 0.00363}, {0.93, 0.07}, 303.15, 900000.0,
     0.9810680800894154, 1.0685119683712734, -167.82640140216628, 0.9463115021781121, {-0.017288692015946037, -0.04102744656388276}},
    {"SRK CO2 10 bar", CubicModel::SoaveRedlichKwong, 1, {304.1282}, {7377300.0}, {0.22394}, {1.0}, 303.15, 1000000.0,
     0.9518518124817984, 1.1744020902691492, -401.63320524253214, 2.4386809102054627, {-0.04740236873582109}},
    {"SRK CO2/N2 10/90 10 bar", CubicModel::SoaveRedlichKwong, 2, {304.1282, 126.192}, {7377300.0, 3395800.0}, {0.22394, 0.0372}, {0.1, 0.9}, 303.15, 1000000.0,
     0.9971267756882412, 1.031818730600794, -80.82112007976795, 0.6237708198020684, {-0.031079851100424938, 0.00011808180541051742}},
    {"SRK CO2/N2 50/50 30 bar", CubicModel::SoaveRedlichKwong, 2, {304.1282, 126.192}, {7377300.0, 3395800.0}, {0.22394, 0.0372}, {0.5, 0.5}, 313.15, 3000000.0,
     0.9526276567826484, 1.2261037274544744, -552.7653743810116, 3.70902838246991, {-0.11381464689612979, 0.017372787480027487}},
    {"SRK H2/CH4/CO2 70/20/10 30 bar", CubicModel::SoaveRedlichKwong, 3, {33.145, 190.564, 304.1282}, {1296400.0, 4599200.0, 7377300.0}, {-0.219, 0.01142, 0.22394}, {0.7, 0.2, 0.1}, 300.0, 3000000.0,
     1.0025059575492024, 1.0366033268407238, -96.55640714479179, 0.7911100429609554, {0.021450175299417094, -0.03012176481039857, -0.0715368205144477}},
  };

  // Joule-Thomson (PR, rows 0, 2 and 4 above): label, cp0molar [J/(mol K)],
  // first_partial_deriv(iT, iP, iHmolar) = (dT/dP)_h [K/Pa].
  struct JouleThomson {
    const char* label;
    double cp0, mu;
  };
  const JouleThomson kJouleThomson[] = {
    {"PR Kr 9 bar", 20.7861565453831, 8.741580555585671e-06},
    {"PR CO2 10 bar", 37.36882877630657, 1.0858274570458793e-05},
    {"PR CO2/N2 50/50 30 bar", 33.47586442021816, 5.415119771133628e-06},
  };

  CubicEOS GoldenEOS(const Golden& g) { return CubicEOS::Make(g.model, g.n, g.Tc.data(), g.Pc.data(), g.w.data()); }
  const Golden& GoldenRow(const char* label) {
    for (const Golden& g : kGolden)
      if (std::string(g.label) == label) return g;
    ADD_FAILURE() << label;
    return kGolden[0];
  }
} // namespace

TEST(CubicEOS, MatchesCoolPropCubicBackends) {
  for (const Golden& g : kGolden) {
    SCOPED_TRACE(g.label);
    const CubicEOS e = GoldenEOS(g);
    const CubicMixture m = e.Mix(g.T, g.y.data());
    const double Z = e.CompressibilityFactor(g.T, g.P, m);
    const auto cf = e.Properties(g.T, Z * R * g.T / g.P, m);
    EXPECT_LT(Rel(Z, g.Z), 1e-14);
    EXPECT_LT(Rel(cf.T_beta, g.Tbeta), 1e-13);
    EXPECT_NEAR(cf.h_R, g.hR, 1e-10);
    EXPECT_NEAR(cf.cp_R, g.cpR, 1e-12);
    std::vector<double> lnphi(g.n);
    e.LnFugacityCoefficients(g.T, g.P, Z, m, lnphi.data());
    for (std::size_t i = 0; i < g.n; ++i) EXPECT_NEAR(lnphi[i], g.lnphi[i], 1e-14) << i;
    EXPECT_LT(Rel(e.Concentration(g.T, g.P, m), g.P / (g.Z * R * g.T)), 1e-14);
  }
}

// (3b) Steady adiabatic flow, v C c_p dT/dz + v (1 - T beta) dP/dz = 0, gives
// mu_JT = dT/dP = v (T beta - 1) / c_p, with c_p = c_p0 + c_p^R.
TEST(CubicEOS, JouleThomsonCoefficientMatchesCoolProp) {
  for (const JouleThomson& jt : kJouleThomson) {
    SCOPED_TRACE(jt.label);
    const Golden& g = GoldenRow(jt.label);
    const CubicEOS e = GoldenEOS(g);
    const CubicMixture m = e.Mix(g.T, g.y.data());
    const double Z = e.CompressibilityFactor(g.T, g.P, m);
    const double v = Z * R * g.T / g.P;
    const auto cf = e.Properties(g.T, v, m);
    const double mu = v * (cf.T_beta - 1) / (jt.cp0 + cf.cp_R);
    EXPECT_LT(Rel(mu, jt.mu), 1e-13);
  }
  // CO2 at 10 bar, 303.15 K: about 1.09 K/bar.
  EXPECT_NEAR(kJouleThomson[1].mu * 1e5, 1.0858, 1e-4);
}

// (4) Omega_a = Omega_b = 0 is the ideal gas, exactly.
TEST(CubicEOS, IdealGasLimitIsExact) {
  adsim::CubicConstants k = adsim::kPengRobinsonConstants;
  k.omega_a = 0.0;
  k.omega_b = 0.0;
  const double Tc[] = {304.1282, 126.192}, Pc[] = {7377300.0, 3395800.0}, w[] = {0.22394, 0.0372};
  CubicEOS e = CubicEOS::Make(k, 2, Tc, Pc, w);
  e.SetBinaryInteraction(0, 1, 0.05);
  for (double T : {250.0, 303.15, 450.0}) {
    for (double P : {1e4, 1e5, 3e6}) {
      for (double y0 : {0.0, 0.3, 1.0}) {
        const double y[] = {y0, 1 - y0};
        const CubicMixture m = e.Mix(T, y);
        const double Z = e.CompressibilityFactor(T, P, m);
        EXPECT_EQ(Z, 1.0);
        const double v = R * T / P;
        const auto cf = e.Properties(T, v, m);
        EXPECT_EQ(cf.Z, 1.0);
        EXPECT_EQ(cf.T_beta, 1.0);
        EXPECT_EQ(cf.h_R, 0.0);
        EXPECT_EQ(cf.cv_R, 0.0);
        EXPECT_EQ(cf.cp_R, 0.0);
        EXPECT_EQ(e.Pressure(T, 1 / v, m), R * T / (1 / (1 / v)));
        double lnphi[2], hbar[2], vbar[2], Zbar[2];
        e.LnFugacityCoefficients(T, P, Z, m, lnphi);
        e.PartialMolarResidualEnthalpies(T, P, Z, m, hbar);
        e.PartialMolarVolumes(T, P, Z, m, vbar, Zbar);
        for (int i = 0; i < 2; ++i) {
          EXPECT_EQ(lnphi[i], 0.0);
          EXPECT_EQ(hbar[i], 0.0);
          EXPECT_EQ(Zbar[i], 1.0);
          EXPECT_EQ(vbar[i], Z * R * T / P);
        }
        EXPECT_EQ(e.ResidualGibbsOverRT(T, P, Z, m), 0.0);
        EXPECT_TRUE(e.MechanicallyStable(T, v, m));
        EXPECT_FALSE(e.MetastableVapourCheck(T, P, m).three_roots);
      }
    }
  }
}

// The root rule: the largest real root with Z > B, continuous through
// saturation (never the minimum-Gibbs root). PR CO2 at 280 K saturates near
// 41.6 bar; between there and the vapour spinodal the vapour is metastable.
TEST(CubicEOS, VapourRootAndStabilityChecks) {
  const auto* co2 = adsim::FindComponentProperties("CarbonDioxide");
  const double Tc[] = {co2->T_critical}, Pc[] = {co2->p_critical}, w[] = {co2->acentric};
  const CubicEOS e = CubicEOS::Make(CubicModel::PengRobinson, 1, Tc, Pc, w);
  const double y[] = {1.0};
  const double T = 280.0;
  const CubicMixture m = e.Mix(T, y);

  // 35 bar: three roots, the vapour is the stable phase.
  {
    const auto pc = e.MetastableVapourCheck(T, 35e5, m);
    EXPECT_TRUE(pc.three_roots);
    EXPECT_FALSE(pc.metastable);
    EXPECT_NEAR(pc.Z_vapour, 0.7194334540695151, 1e-12);
    EXPECT_NEAR(pc.Z_liquid, 0.07909867194425489, 1e-12);
    EXPECT_LT(pc.g_vapour, pc.g_liquid);
    const auto r = e.Roots(T, 35e5, m);
    ASSERT_EQ(r.count, 3);
    // The middle root is mechanically unstable; the outer two are stable.
    const auto vof = [&](double Z) { return Z * R * T / 35e5; };
    EXPECT_TRUE(e.MechanicallyStable(T, vof(r.Z[0]), m));
    EXPECT_FALSE(e.MechanicallyStable(T, vof(r.Z[1]), m));
    EXPECT_TRUE(e.MechanicallyStable(T, vof(r.Z[2]), m));
    EXPECT_FALSE(e.MechanicallyStable(T, 0.5 * m.b, m));  // v < b
  }
  // 45 bar: the liquid root has the lower Gibbs energy; the EOS keeps the vapour root.
  {
    const auto pc = e.MetastableVapourCheck(T, 45e5, m);
    EXPECT_TRUE(pc.three_roots);
    EXPECT_TRUE(pc.metastable);
    EXPECT_LT(pc.g_liquid, pc.g_vapour);
    EXPECT_EQ(e.CompressibilityFactor(T, 45e5, m), pc.Z_vapour);
    EXPECT_NEAR(pc.Z_vapour, 0.590323690924619, 1e-12);
  }
  // A sweep through saturation: the vapour root moves smoothly.
  double prev = e.CompressibilityFactor(T, 30e5, m);
  for (double P = 30.5e5; P <= 48e5; P += 0.5e5) {
    const double Z = e.CompressibilityFactor(T, P, m);
    EXPECT_LT(Z, prev) << P;
    EXPECT_LT(prev - Z, 0.02) << P;
    prev = Z;
  }
  // 10 bar at 303.15 K: one real root.
  {
    const CubicMixture m2 = e.Mix(303.15, y);
    const auto pc = e.MetastableVapourCheck(303.15, 10e5, m2);
    EXPECT_FALSE(pc.three_roots);
    EXPECT_FALSE(pc.metastable);
    EXPECT_EQ(e.Roots(303.15, 10e5, m2).count, 1);
  }
}

TEST(CubicEOS, ParametersAndLimits) {
  const double Tc[] = {304.1282, 126.192}, Pc[] = {7377300.0, 3395800.0}, w[] = {0.22394, 0.0372};
  CubicEOS e = CubicEOS::Make(CubicModel::SoaveRedlichKwong, 2, Tc, Pc, w);
  ASSERT_TRUE(e.valid());
  EXPECT_EQ(e.BinaryInteraction(0, 1), 0.0);  // k_ij defaults to 0
  e.SetBinaryInteraction(1, 0, 0.1);
  EXPECT_EQ(e.BinaryInteraction(0, 1), 0.1);
  EXPECT_EQ(e.BinaryInteraction(1, 0), 0.1);
  EXPECT_EQ(e.BinaryInteraction(0, 0), 0.0);
  e.SetBinaryInteraction(0, 0, 0.3);  // ignored
  EXPECT_EQ(e.BinaryInteraction(0, 0), 0.0);
  EXPECT_DOUBLE_EQ(e.kappa[0], 0.480 + 1.574 * 0.22394 - 0.176 * 0.22394 * 0.22394);
  EXPECT_DOUBLE_EQ(e.b_i[1], adsim::kSoaveRedlichKwongConstants.omega_b * R * 126.192 / 3395800.0);

  std::vector<double> big(CubicEOS::kMaxComponents + 1, 300.0);
  EXPECT_FALSE(CubicEOS::Make(CubicModel::PengRobinson, big.size(), big.data(), big.data(), big.data()).valid());
  EXPECT_FALSE(CubicEOS::Make(CubicModel::PengRobinson, 0, Tc, Pc, w).valid());

  // Round trip C -> P -> C.
  const double y[] = {0.4, 0.6};
  const CubicMixture m = e.Mix(310.0, y);
  const double C = e.Concentration(310.0, 20e5, m);
  EXPECT_LT(Rel(e.Pressure(310.0, C, m), 20e5), 1e-14);
}
