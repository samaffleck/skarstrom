/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The isotherm pressure basis in a run.
//
//   * A closed, adiabatic cell of pure CO2 (Peng-Robinson, 20 bar), heated so
//     that the sorbent desorbs, with a Langmuir isotherm (b = b0 exp(Q/RT)).
//     The heat released per mole adsorbed, the logged energy source over the
//     logged mass source, is Z q_st,p = Z Q on the partial-pressure basis and
//     q_st,f + h^R = Q + h^R on the fugacity basis (pure gas: Z_bar = Z,
//     h_bar^R = h^R), each at the cell's EOS state. On the fugacity basis it
//     also equals Z q_st,p of the same isotherm written in the partial
//     pressure (R T^2 (d ln P / dT)_q along the isostere).
//   * An ideal-gas deck with every isotherm on the fugacity basis gives the
//     results of the same deck on the partial-pressure basis, bit for bit
//     (phi = 1), and so does a cubic with Omega_a = Omega_b = 0 through the
//     real-gas code path (also with IAST).

#include "validation_helpers.h"

#include "adsim/simulation.h"

#include <cmath>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

namespace adsim {

  using namespace adsim::validation;

  namespace {

    constexpr double kQ = 25000.0, kB0 = 2.0e-10, kQs = 5.0;  // Langmuir: J/mol, 1/Pa, mol/kg
    const std::string kCO2 = "CarbonDioxide";

    CubicEOS PureCubic(const std::string& component) {
      const ComponentProperties* p = FindComponentProperties(component);
      const double Tc = p->T_critical, Pc = p->p_critical, w = p->acentric;
      return CubicEOS::Make(CubicModel::PengRobinson, 1, &Tc, &Pc, &w);
    }

    // A closed, adiabatic cell of pure CO2 on a Langmuir sorbent, heated by
    // an energy source.
    void BuildClosedCell(UserData& d, IsothermPressureBasis basis) {
      d.fluid.AddComponent(kCO2);
      d.fluid.equation_of_state_ = GasEquationOfState::PENG_ROBINSON;
      const AdsorbentID ads = d.adsorbent_directory.Add("Sorbent");
      const LayerID lid = d.bed.layers_.Add("Sorbent");
      auto& layer = d.bed.layers_.Get(lid);
      layer.momentum_model_ = MomentumModel::KarmenCozeny;
      layer.domain_.length = 0.2;
      layer.domain_.n_cells = 6;
      layer.eb_ = 0.4;
      layer.particle_diameter_ = 0.003;
      layer.composition_[ads] = 1.0;
      std::get<CylinderBed>(d.bed.shape_).diameter = 0.05;
      auto& a = d.adsorbent_directory.Get(ads);
      a.ep_ = 0.3;
      a.solid_density_ = 1100.0;
      a.heat_capacity_ = 900.0;
      a.thermal_conductivity_ = 0.0;
      auto& src = a.adsorption_source_;
      auto iso = std::make_unique<LangmuirIsotherm>(kCO2);
      auto& p = iso->params_[kCO2];
      p.m1 = kQs;
      p.b1 = kB0;
      p.q1 = kQ;
      src.AddIsotherm({kCO2}, std::move(iso));
      src.heat_of_adsorption_[kCO2] = kQ;
      src.isotherm_pressure_basis_[kCO2] = basis;
      auto ldf = std::make_unique<LinearDrivingForce>();
      auto k = std::make_unique<MassTransferCoefficientConstant>();
      k->constant_mtc_ = 0.2;
      ldf->mtc_model_ = ToResistances(std::move(k));
      src.mass_transfer_models_[kCO2] = std::move(ldf);
      auto ihtc = std::make_unique<ConstantInternalHeatTransferModel>();
      ihtc->heat_transfer_coefficient_ = 0.0;
      layer.equations_.internal_heat_transfer_model_ = std::move(ihtc);
      auto ehtc = std::make_unique<ConstantExternalHeatTransferModel>();
      ehtc->heat_transfer_coefficient_ = 0.0;
      layer.equations_.external_heat_transfer_model_ = std::move(ehtc);
      d.bed.wall_.thickness_ = 0.005;
      d.bed.wall_.heat_capacity_ = 500;
      d.bed.wall_.density_ = 7800;
      d.bed.wall_.thermal_conductivity_ = 16.2;
      d.ic.pressure = 20e5;
      d.ic.temperature = 303.15;
      d.ic.wall_temperature = 303.15;
      d.ic.velocity = 0.0;
      d.ic.mole_fraction[kCO2] = 1.0;
      d.cycle.number_of_cycles_ = 1;
      d.cycle.AddStep("Heat");
      Step& step = d.cycle.GetStep("Heat");
      step.step_time_ = 60.0;
      auto closed_b = std::make_unique<ClosedBoundaryCondition>();
      closed_b->location_ = BoundaryLocation::BOTTOM;
      step.bottom_boundary_condition_ = std::move(closed_b);
      auto closed_t = std::make_unique<ClosedBoundaryCondition>();
      closed_t->location_ = BoundaryLocation::TOP;
      step.top_boundary_condition_ = std::move(closed_t);
      EnergySource heater;
      heater.enabled_ = true;
      heater.power_ = 30.0;  // [W]
      step.energy_sources_[lid] = heater;
      d.settings.reltol = 1e-9;
      d.settings.max_step = 2.0;
    }

    // The pressure of pure CO2 on the isostere q of the Langmuir in the
    // fugacity, at T.
    double PressureOnIsostere(const CubicEOS& eos, double q, double T) {
      const double y = 1.0;
      const double b = kB0 * std::exp(kQ / (kR * T));
      const double f = q / (kQs - q) / b;
      double P = f;
      for (int k = 0; k < 80; ++k) {
        const CubicMixture m = eos.Mix(T, &y);
        const double Z = eos.CompressibilityFactor(T, P, m);
        double lnphi = 0.0;
        eos.LnFugacityCoefficients(T, P, Z, m, &lnphi);
        P = f / std::exp(lnphi);
      }
      return P;
    }

  }  // namespace

  TEST(FugacityBasisRuns, HeatReleasedInAClosedCellOnEachBasis) {
    const CubicEOS eos = PureCubic(kCO2);
    const double y = 1.0;
    for (IsothermPressureBasis basis : {IsothermPressureBasis::PartialPressure, IsothermPressureBasis::Fugacity}) {
      const bool fugacity = basis == IsothermPressureBasis::Fugacity;
      SCOPED_TRACE(fugacity ? "fugacity" : "partial pressure");
      UserData d;
      BuildClosedCell(d, basis);
      CoupledSolver solver{d};
      std::string error;
      ASSERT_TRUE(d.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(d.cycle, false), 0);
      const auto& log = solver.GetLog();
      const auto C = log.GetVariable(0, 0, VariableType::MOLAR_CONCENTRATION).values;
      const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values;
      const auto Se = log.GetComponentVariable(0, 0, ComponentVariableType::COMPONENT_ENERGY_SOURCE, kCO2).values;
      const auto Sm = log.GetComponentVariable(0, 0, ComponentVariableType::COMPONENT_MASS_SOURCE, kCO2).values;
      const auto q = log.GetComponentVariable(0, 0, ComponentVariableType::EQUILIBRIUM_ADSORBED_CONCENTRATION, kCO2).values;
      ASSERT_GE(C.size(), 3u);
      int checked = 0;
      for (size_t row = C.size() / 2; row < C.size(); ++row) {
        for (size_t i = 1; i + 1 < C[row].size(); ++i) {
          if (!(std::abs(Sm[row][i]) > 1e-6)) continue;  // [mol/(m3 s)]: the sorbent must be desorbing
          const double heat = std::abs(Se[row][i] / Sm[row][i]);
          const double Ti = T[row][i];
          const CubicCellProperties s = eos.Properties(Ti, 1.0 / C[row][i], eos.Mix(Ti, &y));
          const double expected = fugacity ? kQ + s.h_R : s.Z * kQ;
          EXPECT_NEAR(heat, expected, 1e-9 * expected) << "row " << row << " cell " << i;
          if (fugacity) {
            // The same isotherm in the partial pressure: Z q_st,p at the
            // equilibrium loading of the cell state.
            const double dT = 0.01;
            const double qst_p = kR * Ti * Ti *
                                 (std::log(PressureOnIsostere(eos, q[row][i], Ti + dT)) -
                                  std::log(PressureOnIsostere(eos, q[row][i], Ti - dT))) /
                                 (2 * dT);
            EXPECT_NEAR(heat, s.Z * qst_p, 0.1) << "row " << row << " cell " << i;
          }
          // The two bases differ visibly at 20 bar (h^R ~ -1 kJ/mol).
          EXPECT_GT(std::abs(kQ + s.h_R - s.Z * kQ), 100.0);
          ++checked;
        }
      }
      EXPECT_GT(checked, 10) << "no desorbing cells were checked";
    }
  }

  namespace {

    const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";

    Simulation ShortDeck(const std::string& name) {
      Simulation sim = Simulation::FromFile((kExamples / (name + ".json")).string());
      sim.SetParameter("css.method", 0);
      sim.SetParameter("cycle.number_of_cycles", 2);
      for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 8;
      return sim;
    }

    // Every isotherm of every adsorbent of the deck on `basis`.
    void SetEveryBasis(Simulation& sim, const char* basis) {
      sim.RefreshParameters();
      std::vector<std::string> paths;
      for (const auto& p : sim.Parameters().All())
        if (p.Path().find(".isotherm_pressure_basis[") != std::string::npos) paths.push_back(p.Path());
      ASSERT_FALSE(paths.empty());
      for (const auto& path : paths) sim.SetParameterText(path, basis);
    }

    bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
      return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
    }

    // Every logged row of every bulk and component variable, bit for bit.
    void ExpectSameLogs(const EquationLog& a, const EquationLog& b) {
      const auto& la = a.GetSimulationLog();
      const auto& lb = b.GetSimulationLog();
      ASSERT_EQ(la.size(), lb.size());
      size_t compared = 0;
      for (const auto& [cycle, steps] : la) {
        for (const auto& [step, log] : steps) {
          const Log& other = lb.at(cycle).at(step);
          for (const auto& [type, entry] : log.variables) {
            const auto& rows = other.variables.at(type).values;
            ASSERT_EQ(entry.values.size(), rows.size());
            for (size_t r = 0; r < rows.size(); ++r, ++compared)
              EXPECT_TRUE(SameBits(entry.values[r], rows[r])) << entry.variable_name << " cycle " << cycle
                                                              << " step " << step << " row " << r;
          }
          for (const auto& [comp, vars] : log.component_variables)
            for (const auto& [type, entry] : vars) {
              const auto& rows = other.component_variables.at(comp).at(type).values;
              ASSERT_EQ(entry.values.size(), rows.size());
              for (size_t r = 0; r < rows.size(); ++r, ++compared)
                EXPECT_TRUE(SameBits(entry.values[r], rows[r])) << comp << " " << entry.variable_name << " cycle "
                                                                << cycle << " step " << step << " row " << r;
            }
        }
      }
      EXPECT_GT(compared, 0u);
    }

    void ExpectBasisMakesNoDifference(const std::string& deck, bool zero_cubic, bool iast) {
      SCOPED_TRACE(deck + (zero_cubic ? ", zero cubic" : ", ideal gas") + (iast ? ", IAST" : ""));
      Simulation a = ShortDeck(deck);
      Simulation b = ShortDeck(deck);
      SetEveryBasis(b, "fugacity");
      for (Simulation* s : {&a, &b}) {
        if (zero_cubic) {
          CubicConstants zero = kPengRobinsonConstants;
          zero.omega_a = zero.omega_b = 0.0;
          s->Data().model_options_.SetCubicConstantsForTesting(zero);
        }
        if (iast) {
          std::vector<AdsorbentID> ids;
          for (const auto& [id, ads] : s->Data().adsorbent_directory.GetAll()) ids.push_back(id);
          for (AdsorbentID id : ids) s->Data().adsorbent_directory.Get(id).adsorption_source_.mixing_rule_ = MixingRule::IAST;
        }
      }
      RunOptions options;
      options.on_message = [](LogLevel, const std::string&) {};
      const RunResult ra = a.Run(options);
      const RunResult rb = b.Run(options);
      ASSERT_TRUE(ra.Ok()) << ra.message;
      ASSERT_TRUE(rb.Ok()) << rb.message;
      ASSERT_EQ(b.RunEquations()->IsRealGas(), zero_cubic);
      ExpectSameLogs(a.Log(), b.Log());
      const auto ka = a.KPIs();
      const auto kb = b.KPIs();
      ASSERT_EQ(ka.size(), kb.size());
      for (size_t i = 0; i < ka.size(); ++i) {
        EXPECT_TRUE(std::memcmp(&ka[i].purity, &kb[i].purity, sizeof(double)) == 0) << ka[i].component;
        EXPECT_TRUE(std::memcmp(&ka[i].recovery, &kb[i].recovery, sizeof(double)) == 0) << ka[i].component;
      }
    }

  }  // namespace

  // phi = 1 exactly for the ideal gas and for the zero cubic (ln phi = 0), so
  // the fugacity basis changes no bit of the results.
  TEST(FugacityBasisRuns, IdealGasDeckIsBitIdenticalOnTheFugacityBasis) {
    ExpectBasisMakesNoDifference("Perez2019_A", false, false);
  }

  TEST(FugacityBasisRuns, ZeroCubicIsBitIdenticalOnTheFugacityBasis) {
    ExpectBasisMakesNoDifference("Perez2019_A", true, false);
    ExpectBasisMakesNoDifference("Perez2019_A", true, true);
  }

}  // namespace adsim

namespace adsim {

  // With Peng-Robinson the fugacity basis changes the loadings (phi < 1), and
  // the deck still runs.
  TEST(FugacityBasisRuns, PengRobinsonDeckRunsAndDiffersOnTheFugacityBasis) {
    Simulation a = ShortDeck("Perez2019_A");
    Simulation b = ShortDeck("Perez2019_A");
    for (Simulation* s : {&a, &b}) s->SetParameterText("fluid.equation_of_state", "peng_robinson");
    SetEveryBasis(b, "fugacity");
    RunOptions options;
    options.on_message = [](LogLevel, const std::string&) {};
    const RunResult ra = a.Run(options);
    const RunResult rb = b.Run(options);
    ASSERT_TRUE(ra.Ok()) << ra.message;
    ASSERT_TRUE(rb.Ok()) << rb.message;
    const auto qa = a.Log().GetComponentVariable(1, 0, ComponentVariableType::EQUILIBRIUM_ADSORBED_CONCENTRATION,
                                                 "CarbonDioxide").values.back();
    const auto qb = b.Log().GetComponentVariable(1, 0, ComponentVariableType::EQUILIBRIUM_ADSORBED_CONCENTRATION,
                                                 "CarbonDioxide").values.back();
    ASSERT_EQ(qa.size(), qb.size());
    double max_rel = 0.0;
    for (size_t i = 1; i + 1 < qa.size(); ++i)
      if (qa[i] > 0.0) max_rel = std::max(max_rel, std::abs(qb[i] - qa[i]) / qa[i]);
    EXPECT_GT(max_rel, 1e-4) << "the fugacity basis made no difference with Peng-Robinson";
  }

}  // namespace adsim
