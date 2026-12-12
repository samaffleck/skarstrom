/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Physics of the real gas (a cubic equation of state, fluid.equation_of_state).
//
// Each test compares the simulated state with thermodynamics evaluated
// independently here, from CubicEOS and the fluid's ideal-gas enthalpy:
//   * a closed adiabatic bed heated electrically: the real-gas internal energy
//     U = sum V et (C (h^ig + h^R) - P) + the solid's rises by the heat supplied;
//   * an open adiabatic inert bed fed with hot CO2 at 20 bar: the change of U
//     equals the enthalpy in less the enthalpy out (h^ig + h^R at the outlet);
//   * adiabatic filling of a rigid inert bed from 1 to 20 bar: the end
//     temperature against a 0-D integration of N c~p dT/dt - V T beta dP/dt =
//     n_dot (h_in - h);
//   * steady throttling through an inert adiabatic bed: the outlet
//     temperature change equals the integral of the Joule-Thomson coefficient
//     mu_JT = v (T beta - 1) / c~p along the pressure profile (the ideal gas:
//     no change at all);
//   * the heat of adsorption of a pure gas: Z q_st,p = q_st,f + h^R;
//   * the pressure scaling of the departure from the ideal gas on a
//     breakthrough;
//   * the cycle mole balance of a PSA deck with Peng-Robinson.

#include "validation_helpers.h"

#include "adsim/simulation.h"
#include "adsim/solver/kpi_quadrature.h"

#include <array>
#include <cstdio>
#include <cmath>
#include <filesystem>
#include <functional>

namespace adsim {

  using namespace adsim::validation;

  namespace {

    constexpr double kDiameter = 0.05;  // [m]
    constexpr double kVoid = 0.4;
    constexpr double kSolidDensity = 2000.0;  // [kg/m3]

    CubicEOS PureCubic(const std::string& component, CubicModel model = CubicModel::PengRobinson) {
      const ComponentProperties* p = FindComponentProperties(component);
      const double Tc = p->T_critical, Pc = p->p_critical, w = p->acentric;
      return CubicEOS::Make(model, 1, &Tc, &Pc, &w);
    }

    // Vapour-root state of a pure gas at (T, P).
    struct PureState {
      double C, Z, h_R, T_beta, cp_R;
    };
    PureState StateAt(const CubicEOS& eos, double T, double P) {
      const double y = 1.0;
      const CubicMixture m = eos.Mix(T, &y);
      const double Z = eos.CompressibilityFactor(T, P, m);
      const double v = Z * kR * T / P;
      const CubicCellProperties p = eos.Properties(T, v, m);
      return {1.0 / v, Z, p.h_R, p.T_beta, p.cp_R};
    }

    // An inert packed bed of one gas (no isotherm), adiabatic (no bed-wall or
    // wall-ambient exchange), no axial conduction or dispersion of heat.
    struct InertBed {
      double length = 0.5;
      int cells = 20;
      double particle_diameter = 0.003;
      double solid_heat_capacity = 900.0;
      std::string component = "CarbonDioxide";
      GasEquationOfState eos = GasEquationOfState::PENG_ROBINSON;
      double P0 = 20e5, T0 = 300.0;

      void Build(UserData& d) const {
        d.fluid.AddComponent(component);
        d.fluid.equation_of_state_ = eos;
        auto ads = d.adsorbent_directory.Add("Inert Packing");
        auto lid = d.bed.layers_.Add("Inert Packing");
        auto& layer = d.bed.layers_.Get(lid);
        layer.momentum_model_ = MomentumModel::KarmenCozeny;
        layer.domain_.length = length;
        layer.domain_.n_cells = cells;
        layer.eb_ = kVoid;
        layer.particle_diameter_ = particle_diameter;
        layer.composition_[ads] = 1.0;
        std::get<CylinderBed>(d.bed.shape_).diameter = kDiameter;
        auto& a = d.adsorbent_directory.Get(ads);
        a.ep_ = 0.0;
        a.solid_density_ = kSolidDensity;
        a.heat_capacity_ = solid_heat_capacity;
        a.thermal_conductivity_ = 0.0;
        auto ihtc = std::make_unique<ConstantInternalHeatTransferModel>();
        ihtc->heat_transfer_coefficient_ = 0.0;
        layer.equations_.internal_heat_transfer_model_ = std::move(ihtc);
        auto ehtc = std::make_unique<ConstantExternalHeatTransferModel>();
        ehtc->heat_transfer_coefficient_ = 0.0;
        layer.equations_.external_heat_transfer_model_ = std::move(ehtc);
        auto heat_disp = std::make_unique<HeatDispersionModelConstant>();
        heat_disp->dispersion_coefficient_ = 0.0;
        layer.equations_.heat_dispersion_model_ = std::move(heat_disp);
        d.bed.wall_.thickness_ = 0.005;
        d.bed.wall_.heat_capacity_ = 500;
        d.bed.wall_.density_ = 7800;
        d.bed.wall_.thermal_conductivity_ = 16.2;
        d.ic.pressure = P0;
        d.ic.temperature = T0;
        d.ic.wall_temperature = T0;
        d.ic.velocity = 0.0;
        d.ic.mole_fraction[component] = 1.0;
        d.cycle.number_of_cycles_ = 1;
      }
    };

    std::unique_ptr<FlowBoundaryCondition> MolarFeed(const std::string& component, double molar_flow, double T_in) {
      auto inlet = std::make_unique<BoundaryStream>();
      auto flow = std::make_unique<MolarFlowBoundaryValue>();
      static_cast<ConstantBoundaryValue*>(flow->profile_.get())->constant_value_ = molar_flow;
      inlet->boundary_flow_ = std::move(flow);
      inlet->mole_fraction[component] = 1.0;
      inlet->temperature_ = T_in;
      auto bc = std::make_unique<FlowBoundaryCondition>();
      bc->direction_ = BoundaryDirection::INLET;
      bc->location_ = BoundaryLocation::BOTTOM;
      bc->streams_.push_back(std::move(inlet));
      return bc;
    }

    std::unique_ptr<PressureBoundaryCondition> PressureOutlet(const std::string& component, double P) {
      auto bc = std::make_unique<PressureBoundaryCondition>();
      bc->direction_ = BoundaryDirection::OUTLET;
      bc->location_ = BoundaryLocation::TOP;
      bc->pressure_ = std::make_unique<ConstantBoundaryValue>(P);
      bc->mole_fraction_[component] = 1.0;
      return bc;
    }

    // The real-gas internal energy of the gas and the solid of a pure-gas
    // inert bed in one logged row [J], relative to T_ref (h^ig(T_ref) = 0),
    // from the concentration and the temperature (the differential unknowns
    // of a real gas): U = V [et (C (h^ig + h^R) - P^EOS) + rho_b Cps (T - T_ref)].
    double BedEnergy(const UserData& d, const EquationLog& log, const CubicEOS& eos, const std::string& component,
                     const std::vector<double>& C, const std::vector<double>& T, double T_ref, double Cps) {
      const auto& dom = log.GetDomain();
      const double y = 1.0;
      double U = 0.0;
      for (size_t i = 1; i + 1 < T.size(); ++i) {
        const CubicCellProperties p = eos.Properties(T[i], 1.0 / C[i], eos.Mix(T[i], &y));
        const double h = d.fluid.MolarEnthalpyChange(component, T_ref, T[i]) + p.h_R;
        U += dom.volume[i] * (dom.et[i] * (C[i] * h - p.P) + (1.0 - kVoid) * kSolidDensity * Cps * (T[i] - T_ref));
      }
      return U;
    }

  }  // namespace

  // A closed, adiabatic, inert bed of CO2 at 20 bar, heated electrically:
  // the real-gas internal energy rises by the heat supplied. With the ideal-gas
  // energy terms (T beta = 1, c_p^R = 0) the same run would miss the real
  // gas's U(T, v) by percent of the heat.
  TEST(RealGasPhysics, ClosedBedHeatingConservesTheRealGasEnergy) {
   for (GasEquationOfState kind : {GasEquationOfState::IDEAL_GAS, GasEquationOfState::PENG_ROBINSON}) {
    SCOPED_TRACE(kind == GasEquationOfState::IDEAL_GAS ? "ideal gas" : "Peng-Robinson");
    UserData d;
    InertBed bed;
    bed.solid_heat_capacity = 50.0;  // a light packing: the gas holds a large share of the heat
    bed.eos = kind;
    bed.Build(d);
    d.cycle.AddStep("Heat");
    Step& step = d.cycle.GetStep("Heat");
    step.step_time_ = 200.0;
    auto closed_b = std::make_unique<ClosedBoundaryCondition>();
    closed_b->location_ = BoundaryLocation::BOTTOM;
    step.bottom_boundary_condition_ = std::move(closed_b);
    auto closed_t = std::make_unique<ClosedBoundaryCondition>();
    closed_t->location_ = BoundaryLocation::TOP;
    step.top_boundary_condition_ = std::move(closed_t);
    EnergySource heater;
    heater.enabled_ = true;
    heater.power_ = 20.0;  // [W]
    step.energy_sources_[d.bed.layers_.layers_.front().id_] = heater;
    d.settings.reltol = 1e-10;
    d.settings.max_step = 2.0;

    CoupledSolver solver{d};
    std::string error;
    ASSERT_TRUE(d.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(d.cycle, false), 0);
    const auto& log = solver.GetLog();
    CubicEOS eos = PureCubic("CarbonDioxide");
    if (kind == GasEquationOfState::IDEAL_GAS) {
      CubicConstants zero = kPengRobinsonConstants;
      zero.omega_a = zero.omega_b = 0.0;
      const ComponentProperties* p = FindComponentProperties("CarbonDioxide");
      eos = CubicEOS::Make(zero, 1, &p->T_critical, &p->p_critical, &p->acentric);
    }
    const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values;
    const auto C = log.GetVariable(0, 0, VariableType::MOLAR_CONCENTRATION).values;
    const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values;
    const double Q = EnergySourceHeat(log, 0, 0);
    ASSERT_GT(Q, 1e3);
    const double dU = BedEnergy(d, log, eos, "CarbonDioxide", C.back(), T.back(), 300.0, 50.0)
                    - BedEnergy(d, log, eos, "CarbonDioxide", C.front(), T.front(), 300.0, 50.0);
    // 3e-6 of Q at reltol 1e-10 with Peng-Robinson (below 1e-6 with every
    // unknown in IDA's error test, suppress_alg_ off): the pressure of a real
    // gas is algebraic and leaves the error test. The ideal gas closes to 1e-6.
    std::printf("closed bed: (dU - Q) / Q = %.3e\n", (dU - Q) / Q);
    EXPECT_NEAR(dU, Q, 1e-5 * Q) << "dU = " << dU << " J, heat supplied " << Q << " J";
    // The heating is isochoric for the gas: dP/dT of the cubic, not P/T.
    const auto& vol = log.GetDomain().volume;
    const double rise = InteriorMean(P.back(), vol) / InteriorMean(P.front(), vol);
    const double ideal_rise = InteriorMean(T.back(), vol) / InteriorMean(T.front(), vol);
    if (kind != GasEquationOfState::IDEAL_GAS)
      EXPECT_GT(std::abs(rise - ideal_rise), 1e-3) << "the pressure rose as for an ideal gas";
   }
  }

  // An open, adiabatic, inert bed fed with CO2 at 360 K into CO2 at 300 K and
  // 20 bar: the change of the real-gas energy of the bed equals the enthalpy
  // fed less the enthalpy that leaves (h^ig + h^R at the outlet state), to the
  // discretisation error of the temperature-form balance, which falls with
  // the cell width.
  TEST(RealGasPhysics, OpenSystemEnergyBalanceCloses) {
    const double P_out = 20e5, T_feed = 360.0, n_dot = 0.02, t_run = 600.0;
    const CubicEOS eos = PureCubic("CarbonDioxide");
    std::vector<double> imbalance;
    for (int cells : {20, 40}) {
      UserData d;
      InertBed bed;
      bed.cells = cells;
      bed.P0 = P_out;
      bed.Build(d);
      d.cycle.AddStep("Feed");
      Step& step = d.cycle.GetStep("Feed");
      step.step_time_ = t_run;
      step.bottom_boundary_condition_ = MolarFeed("CarbonDioxide", n_dot, T_feed);
      step.top_boundary_condition_ = PressureOutlet("CarbonDioxide", P_out);
      d.settings.reltol = 1e-9;
      d.settings.max_step = 2.0;
      CoupledSolver solver{d};
      std::string error;
      ASSERT_TRUE(d.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(d.cycle, false), 0) << cells;
      const auto& log = solver.GetLog();
      const auto P = log.GetVariable(0, 0, VariableType::PRESSURE);
      const auto C = log.GetVariable(0, 0, VariableType::MOLAR_CONCENTRATION);
      const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE);
      const auto n = log.GetFaceVariable(0, 0, VariableType::MOLAR_FLOW_RATE);
      const double T_ref = 300.0;
      const double dU = BedEnergy(d, log, eos, "CarbonDioxide", C.values.back(), T.values.back(), T_ref, 900.0)
                      - BedEnergy(d, log, eos, "CarbonDioxide", C.values.front(), T.values.front(), T_ref, 900.0);
      const double h_in = d.fluid.MolarEnthalpyChange("CarbonDioxide", T_ref, T_feed)
                        + StateAt(eos, T_feed, P_out).h_R;  // ~ the inlet state
      // Enthalpy that leaves through the top face: the face flow at the
      // outlet face state (the mean of the last cell and the ghost).
      std::vector<double> out_rate(P.times.size());
      std::vector<double> in_rate(P.times.size());
      for (size_t k = 0; k < P.times.size(); ++k) {
        const auto& Pk = P.values[k];
        const auto& Tk = T.values[k];
        const size_t N = Pk.size();
        const double Pf = 0.5 * (Pk[N - 1] + Pk[N - 2]);
        const double Tf = 0.5 * (Tk[N - 1] + Tk[N - 2]);
        const double h_out = d.fluid.MolarEnthalpyChange("CarbonDioxide", T_ref, Tf) + StateAt(eos, Tf, Pf).h_R;
        out_rate[k] = n.values[k].back() * h_out;
        // The inlet face: the feed enthalpy at the face pressure.
        const double Pin = 0.5 * (Pk[0] + Pk[1]);
        in_rate[k] = n.values[k].front()
                   * (d.fluid.MolarEnthalpyChange("CarbonDioxide", T_ref, T_feed) + StateAt(eos, T_feed, Pin).h_R);
      }
      (void)h_in;
      const double H_in = TimeIntegral(P.times, in_rate);
      const double H_out = TimeIntegral(n.times, out_rate);
      const double e = (dU - (H_in - H_out)) / std::max(std::abs(H_in), std::abs(dU));
      imbalance.push_back(std::abs(e));
      std::printf("open system, %d cells: relative energy imbalance %.3e\n", cells, e);
      EXPECT_LT(std::abs(e), 2e-2) << cells << " cells: dU " << dU << " J, H_in " << H_in << " J, H_out " << H_out;
    }
    EXPECT_LT(imbalance[1], 0.7 * imbalance[0]) << "the closure does not improve with the grid";
  }

  // A rigid inert bed of CO2 filled from 1 to 20 bar at a constant molar
  // flow, adiabatic, with a closed top and a high conductivity so that it
  // stays nearly uniform: its mean temperature follows the 0-D real-gas
  // balance (N c~p + M_s Cps) dT/dt - V et T beta dP/dt = n_dot (h_in - h).
  TEST(RealGasPhysics, AdiabaticFillingMatchesTheZeroDimensionalBalance) {
    UserData d;
    InertBed bed;
    bed.length = 0.1;
    bed.cells = 10;
    bed.P0 = 1e5;
    bed.T0 = 303.15;
    bed.solid_heat_capacity = 50.0;
    bed.particle_diameter = 0.01;
    bed.Build(d);
    auto& layer = d.bed.layers_.layers_.front();
    auto heat_disp = std::make_unique<HeatDispersionModelConstant>();
    heat_disp->dispersion_coefficient_ = 50.0;  // [W/(m K)]: a nearly uniform temperature
    layer.equations_.heat_dispersion_model_ = std::move(heat_disp);
    const double n_dot = 0.002, T_in = 303.15;
    const double V = 0.25 * M_PI * kDiameter * kDiameter * bed.length;
    const double Vg = kVoid * V, Ms = (1.0 - kVoid) * kSolidDensity * V;
    const CubicEOS eos = PureCubic("CarbonDioxide");
    const double N0 = Vg * StateAt(eos, bed.T0, 1e5).C;
    const double N_end = Vg * 0.5 * (StateAt(eos, 330.0, 20e5).C + StateAt(eos, 360.0, 20e5).C);
    const double t_end = std::floor((N_end - N0) / n_dot);
    d.cycle.AddStep("Fill");
    Step& step = d.cycle.GetStep("Fill");
    step.step_time_ = t_end;
    step.bottom_boundary_condition_ = MolarFeed("CarbonDioxide", n_dot, T_in);
    auto closed = std::make_unique<ClosedBoundaryCondition>();
    closed->location_ = BoundaryLocation::TOP;
    step.top_boundary_condition_ = std::move(closed);
    d.settings.reltol = 1e-9;
    d.settings.max_step = 0.5;
    CoupledSolver solver{d};
    std::string error;
    ASSERT_TRUE(d.PerformChecks(error)) << error;
    ASSERT_GE(solver.IntegrateCycle(d.cycle, false), 0);
    const auto& log = solver.GetLog();
    const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values.back();
    const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values.back();

    // The 0-D balance in (N, T), RK4. h^ig from the fluid's polynomial.
    const auto& fluid = d.fluid;
    auto h_ig = [&](double t) { return fluid.MolarEnthalpyChange("CarbonDioxide", 298.15, t); };
    const double h_in = h_ig(T_in) + StateAt(eos, T_in, 1e5).h_R;  // the feed at the (low) inlet pressure
    (void)h_in;
    auto rhs = [&](double N, double Tk, double P_face) {
      const double y = 1.0;
      const CubicMixture m = eos.Mix(Tk, &y);
      const CubicCellProperties p = eos.Properties(Tk, Vg / N, m);
      const double cp = fluid.MolarHeatCapacity("CarbonDioxide", Tk) + p.cp_R;
      const double h = h_ig(Tk) + p.h_R;
      const double hin = h_ig(T_in) + StateAt(eos, T_in, P_face).h_R;
      const double dvdt = -Vg * n_dot / (N * N);
      // (N cp + Ms Cps) dT/dt - Vg T beta (P_T dT/dt + P_v dv/dt) = n_dot (h_in - h)
      return (n_dot * (hin - h) + Vg * p.T_beta * p.dPdv * dvdt)
           / (N * cp + Ms * bed.solid_heat_capacity - Vg * p.T_beta * p.dPdT);
    };
    double N = N0, Tz = bed.T0, t = 0.0;
    const double dt = 0.05;
    while (t < t_end - 1e-9) {
      const double h = std::min(dt, t_end - t);
      auto P_of = [&](double n, double tt) {
        const double y = 1.0;
        return eos.Pressure(tt, n / Vg, eos.Mix(tt, &y));
      };
      const double k1 = rhs(N, Tz, P_of(N, Tz));
      const double k2 = rhs(N + 0.5 * h * n_dot, Tz + 0.5 * h * k1, P_of(N + 0.5 * h * n_dot, Tz + 0.5 * h * k1));
      const double k3 = rhs(N + 0.5 * h * n_dot, Tz + 0.5 * h * k2, P_of(N + 0.5 * h * n_dot, Tz + 0.5 * h * k2));
      const double k4 = rhs(N + h * n_dot, Tz + h * k3, P_of(N + h * n_dot, Tz + h * k3));
      Tz += h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4);
      N += h * n_dot;
      t += h;
    }
    const auto& vol = log.GetDomain().volume;
    const double T_sim = InteriorMean(T, vol);
    const double P_sim = InteriorMean(P, vol);
    const double y = 1.0;
    const double P_0d = eos.Pressure(Tz, N / Vg, eos.Mix(Tz, &y));
    ASSERT_GT(P_sim, 15e5);
    std::printf("filling to %.0f Pa: simulated %.3f K, 0-D %.3f K\n", P_sim, T_sim, Tz);
    EXPECT_NEAR(T_sim, Tz, 0.3) << "0-D end temperature " << Tz << " K, simulated " << T_sim << " K";
    EXPECT_NEAR(P_sim, P_0d, 2e-3 * P_0d);
  }

  // Steady flow of CO2 through an inert, adiabatic bed with a large pressure
  // drop (30 -> ~12 bar): the outlet temperature change is the integral of the
  // Joule-Thomson coefficient mu_JT = v (T beta - 1) / c~p along the pressure
  // profile. The ideal gas has no temperature change at all.
  TEST(RealGasPhysics, ThrottlingFollowsTheJouleThomsonCoefficient) {
    for (GasEquationOfState kind : {GasEquationOfState::PENG_ROBINSON, GasEquationOfState::IDEAL_GAS}) {
      SCOPED_TRACE(kind == GasEquationOfState::IDEAL_GAS ? "ideal gas" : "Peng-Robinson");
      UserData d;
      InertBed bed;
      bed.length = 1.0;
      bed.cells = 60;
      bed.particle_diameter = 0.8e-4;
      bed.solid_heat_capacity = 1.0;  // reaches the steady state quickly
      bed.P0 = 12e5;
      bed.eos = kind;
      bed.Build(d);
      const double T_in = 320.0, n_dot = 1.0, P_out = 12e5;
      d.ic.temperature = T_in;
      d.ic.wall_temperature = T_in;
      d.cycle.AddStep("Flow");
      Step& step = d.cycle.GetStep("Flow");
      step.step_time_ = 200.0;
      step.bottom_boundary_condition_ = MolarFeed("CarbonDioxide", n_dot, T_in);
      step.top_boundary_condition_ = PressureOutlet("CarbonDioxide", P_out);
      d.settings.reltol = 1e-9;
      d.settings.max_step = 2.0;
      CoupledSolver solver{d};
      std::string error;
      ASSERT_TRUE(d.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(d.cycle, false), 0);
      const auto& log = solver.GetLog();
      const auto P = log.GetVariable(0, 0, VariableType::PRESSURE).values.back();
      const auto T = log.GetVariable(0, 0, VariableType::TEMPERATURE).values.back();
      const size_t N = P.size();
      const double P_first = 0.5 * (P[0] + P[1]);  // the inlet face
      const double P_last = P[N - 2];
      ASSERT_GT(P_first - P_last, 10e5) << "the pressure drop is too small to test";
      const double dT_sim = T[N - 2] - T_in;
      if (kind == GasEquationOfState::IDEAL_GAS) {
        EXPECT_NEAR(dT_sim, 0.0, 1e-6) << "an ideal gas does not change temperature on throttling";
        continue;
      }
      // dT/dP = mu_JT(T, P), RK4 from (P_first, T_in) to P_last.
      const CubicEOS eos = PureCubic("CarbonDioxide");
      auto mu = [&](double Tk, double Pk) {
        const PureState s = StateAt(eos, Tk, Pk);
        const double cp = d.fluid.MolarHeatCapacity("CarbonDioxide", Tk) + s.cp_R;
        return (s.T_beta - 1.0) / (s.C * cp);
      };
      double Tk = T_in, Pk = P_first;
      const int steps = 2000;
      const double h = (P_last - P_first) / steps;
      for (int k = 0; k < steps; ++k) {
        const double k1 = mu(Tk, Pk);
        const double k2 = mu(Tk + 0.5 * h * k1, Pk + 0.5 * h);
        const double k3 = mu(Tk + 0.5 * h * k2, Pk + 0.5 * h);
        const double k4 = mu(Tk + h * k3, Pk + h);
        Tk += h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4);
        Pk += h;
      }
      const double dT_jt = Tk - T_in;
      std::printf("throttling %.0f -> %.0f Pa: simulated dT = %.4f K, integral of mu_JT = %.4f K\n", P_first, P_last,
                  dT_sim, dT_jt);
      ASSERT_LT(dT_jt, -5.0) << "CO2 should cool by several kelvin";
      EXPECT_NEAR(dT_sim, dT_jt, 0.02 * std::abs(dT_jt))
        << "simulated " << dT_sim << " K, integral of mu_JT " << dT_jt << " K";
    }
  }

  // The heat released per mole adsorbed of a pure gas: with q_st,p = R T^2
  // (d ln P / dT)_q of the isotherm in the partial pressure, Z q_st,p = q_st,f
  // + h^R, the identity the engine's Z_bar q_st rests on. The 'true' isotherm
  // is a Langmuir in the fugacity with Q = 25 kJ/mol (so q_st,f = Q exactly).
  TEST(RealGasPhysics, HeatOfAdsorptionIsZTimesThePartialPressureHeat) {
    const CubicEOS eos = PureCubic("CarbonDioxide");
    const double Q = 25000.0, b0 = 2.0e-10, qs = 5.0;
    const double y = 1.0;
    auto P_on_isostere = [&](double q, double T) {
      const double b = b0 * std::exp(Q / (kR * T));
      const double f = q / (qs - q) / b;
      double P = f;
      for (int k = 0; k < 80; ++k) {
        const CubicMixture m = eos.Mix(T, &y);
        const double Z = eos.CompressibilityFactor(T, P, m);
        double lnphi = 0.0;
        eos.LnFugacityCoefficients(T, P, Z, m, &lnphi);
        P = f / std::exp(lnphi);
      }
      return P;
    };
    for (double q : {1.0, 2.5}) {
      const double T = 303.15, dT = 0.01;
      const double P = P_on_isostere(q, T);
      const double qst_p =
        kR * T * T * (std::log(P_on_isostere(q, T + dT)) - std::log(P_on_isostere(q, T - dT))) / (2 * dT);
      const PureState s = StateAt(eos, T, P);
      // Z_bar of a pure gas is Z.
      const CubicMixture m = eos.Mix(T, &y);
      double Zbar = 0.0;
      eos.PartialMolarVolumes(T, P, s.Z, m, nullptr, &Zbar);
      EXPECT_NEAR(Zbar, s.Z, 1e-12);
      EXPECT_NEAR(s.Z * qst_p, Q + s.h_R, 0.05) << "q = " << q << ", P = " << P << " Pa";
      if (q == 2.5) {
        EXPECT_NEAR(qst_p, 25228.4, 0.1);
        EXPECT_NEAR(s.Z * qst_p, 24899.4, 0.1);
      }
    }
  }

  // The departure of a real gas from the ideal gas is first order in the
  // pressure at low pressure, so the difference of a result between
  // Peng-Robinson and the ideal gas halves when the pressure halves. The
  // result is the bed's gas inventory after a feed step of a breakthrough.
  TEST(RealGasPhysics, DepartureHalvesWithThePressure) {
    auto inventory = [](GasEquationOfState kind, double P_bed) {
      UserData d;
      InertBed bed;
      bed.length = 0.2;
      bed.cells = 20;
      bed.P0 = P_bed;
      bed.eos = kind;
      bed.Build(d);
      d.cycle.AddStep("Feed");
      Step& step = d.cycle.GetStep("Feed");
      step.step_time_ = 60.0;
      step.bottom_boundary_condition_ = MolarFeed("CarbonDioxide", 1e-4 * P_bed / 1e5, 340.0);
      step.top_boundary_condition_ = PressureOutlet("CarbonDioxide", P_bed);
      d.settings.reltol = 1e-10;
      CoupledSolver solver{d};
      std::string error;
      EXPECT_TRUE(d.PerformChecks(error)) << error;
      EXPECT_GE(solver.IntegrateCycle(d.cycle, false), 0);
      const auto& log = solver.GetLog();
      const auto& dom = log.GetDomain();
      const auto C = log.GetComponentVariable(0, 0, ComponentVariableType::COMPONENT_MOLAR_CONCENTRATION, "CarbonDioxide");
      double n = 0.0;
      const auto& c = C.values.back();
      for (size_t i = 1; i + 1 < c.size(); ++i) n += dom.volume[i] * dom.et[i] * c[i];
      return n;
    };
    std::vector<double> rel;
    for (double P : {1e5, 0.5e5, 0.25e5}) {
      const double ideal = inventory(GasEquationOfState::IDEAL_GAS, P);
      const double real = inventory(GasEquationOfState::PENG_ROBINSON, P);
      rel.push_back((real - ideal) / ideal);
    }
    std::printf("relative departure of the inventory at 1, 0.5, 0.25 bar: %.4e %.4e %.4e\n", rel[0], rel[1], rel[2]);
    ASSERT_GT(rel[0], 1e-3) << "CO2 at 1 bar is denser than the ideal gas";
    EXPECT_NEAR(rel[0] / rel[1], 2.0, 0.05) << rel[0] << " " << rel[1];
    EXPECT_NEAR(rel[1] / rel[2], 2.0, 0.03) << rel[1] << " " << rel[2];
  }

  // The cycle mole balance of a PSA deck with Peng-Robinson closes to the
  // integrator's accuracy, as for the ideal gas (Casas 2012 at 15 bar, where
  // the real gas matters).
  TEST(RealGasPhysics, CycleMoleBalanceClosesWithPengRobinson) {
    const std::filesystem::path deck =
      std::filesystem::current_path() / ".." / "examples" / "decks" / "Casas2012_Fig4_50_50_15bar_25C.json";
    for (const char* eos : {"ideal_gas", "peng_robinson"}) {
      SCOPED_TRACE(eos);
      Simulation sim = Simulation::FromFile(deck.string());
      sim.SetParameterText("fluid.equation_of_state", eos);
      sim.SetParameter("css.method", 0);
      sim.SetParameter("cycle.number_of_cycles", 2);
      for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 20;
      RunOptions options;
      options.on_message = [](LogLevel, const std::string&) {};
      const RunResult r = sim.Run(options);
      ASSERT_TRUE(r.Ok()) << r.message;
      for (const auto& k : sim.KPIs()) {
        if (!std::isfinite(k.mass_balance_error)) continue;
        EXPECT_LT(std::abs(k.mass_balance_error), 1e-5) << k.component << " cycle " << k.cycle;
      }
    }
  }

}  // namespace adsim
