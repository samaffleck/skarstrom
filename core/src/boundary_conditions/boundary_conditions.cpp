/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/solver/state.h"
#include "adsim/solver/cycle.h"
#include "adsim/math/constants.h"
#include "adsim/objects/reactor.h"
#include "adsim/objects/valve.h"

#include <limits>


namespace adsim {

  // Boundary-face momentum residual of an Ergun layer under a boundary
  // condition that fixes the face's pressure drop g (a pressure condition:
  // g = 2 d (P_bc - P_first) from the ghost-cell relation P_ghost + P_first =
  // 2 P_bc; a closed end: g = 0). It replaces UpdateVelocity's implicit
  // residual u - (g - B|u|u)/A on that face by the explicit root
  //   u - ErgunVelocity(g, A, B),
  // written with g from the boundary value rather than the ghost pressure.
  // Both have the same solution, but at a step switch, when the condition
  // changes and the face velocity must jump, they behave very differently in
  // IDA's corrector, a modified Newton iteration whose Jacobian is evaluated
  // at the predicted (pre-switch) state:
  //  * the implicit residual has slope (A + 2 B |u|) / A in u, which changes
  //    by an order of magnitude between the old and the new velocity of a
  //    high-Reynolds face (~33 -> 1, i.e. 1 + 2 x 16, when the 15 bar biogas feed face of
  //    BiogasPSA_8Step_Skarstrom_Ergun is closed),
  //    so the iteration contracts too slowly (or overshoots) and IDA declares
  //    a convergence failure at every step size down to hmin;
  //  * the explicit root written in the ghost pressure has a square-root
  //    characteristic in g (slope 1/A at g = 0, ~1/sqrt(B|g|) beyond), so a
  //    jump of the ghost pressure is mis-linearised the same way.
  // Written in u and the boundary value, the residual is linear in u with
  // slope 1 and depends only on the first-cell pressure, which is continuous
  // across a switch (it follows the differential concentration and
  // temperature): Newton resolves the jump in one iteration. A flow
  // condition instead fixes the face velocity through its molar-flow
  // residual, which is where the implicit form (linear in the pressures) is
  // the well-conditioned one, so flow conditions keep it. Darcy (Kozeny-
  // Carman) faces are left untouched.
  static void ImposeBoundaryFaceVelocity(Equations& state, BoundaryLocation location, double g) {
    auto& u = state.velocity.var;
    auto& res_u = state.velocity.res_var;
    if (u.empty() || res_u.size() != u.size()) return;
    const int face = (location == BoundaryLocation::BOTTOM) ? 0 : static_cast<int>(u.size()) - 1;
    double A = 0.0;
    double B = 0.0;
    if (!ErgunFaceCoefficients(state, nullptr, face, A, B)) return;
    res_u[face] = u[face] - ErgunVelocity(g, A, B);
  }

  // Root of a scalar function by Brent's method, from a bracket [a, b] with
  // fa = h(a) and fb = h(b) of opposite sign (or one of them zero). Converges
  // to within 4 eps |x| + tol_abs of the root; the function is evaluated at
  // most max_iter times. Returns false when the bracket is invalid.
  template <class H>
  static bool BrentRoot(H&& h, double a, double b, double fa, double fb, double tol_abs,
                        int max_iter, double& root) {
    if (fa == 0.0) { root = a; return true; }
    if (fb == 0.0) { root = b; return true; }
    if ((fa > 0.0) == (fb > 0.0)) return false;
    double c = a, fc = fa;
    double d_step = b - a, e_step = d_step;
    for (int iter = 0; iter < max_iter; ++iter) {
      if ((fb > 0.0) == (fc > 0.0)) { c = a; fc = fa; d_step = b - a; e_step = d_step; }
      if (std::abs(fc) < std::abs(fb)) {
        a = b; b = c; c = a;
        fa = fb; fb = fc; fc = fa;
      }
      const double tol = 2.0 * std::numeric_limits<double>::epsilon() * std::abs(b) + 0.5 * tol_abs;
      const double m = 0.5 * (c - b);
      if (std::abs(m) <= tol || fb == 0.0) { root = b; return true; }
      if (std::abs(e_step) >= tol && std::abs(fa) > std::abs(fb)) {
        // Inverse quadratic interpolation (secant when only two points differ).
        const double s = fb / fa;
        double p, q;
        if (a == c) {
          p = 2.0 * m * s;
          q = 1.0 - s;
        } else {
          const double qq = fa / fc, r = fb / fc;
          p = s * (2.0 * m * qq * (qq - r) - (b - a) * (r - 1.0));
          q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
        }
        if (p > 0.0) q = -q; else p = -p;
        if (2.0 * p < std::min(3.0 * m * q - std::abs(tol * q), std::abs(e_step * q))) {
          e_step = d_step; d_step = p / q;
        } else {
          d_step = m; e_step = m;
        }
      } else {
        d_step = m; e_step = m;
      }
      a = b; fa = fb;
      if (std::abs(d_step) > tol) b += d_step;
      else b += (m > 0.0 ? tol : -tol);
      fb = h(b);
    }
    root = b;
    return true;
  }

  // Pressure Boundary Conditions
  PressureBoundaryCondition::PressureBoundaryCondition() {
    pressure_ = std::make_unique<ConstantBoundaryValue>(constants::kStandardAtmosphere);
    pump_ = CreatePump(PumpType::COMPRESSOR);
  }

  void PressureBoundaryCondition::Initialise(Equations& state, double step_time) {
    auto& P = state.pressure.var;

    int i = 0;
    int d = 1;
    int N = P.size() - 1;
    if (location_ == BoundaryLocation::TOP) {
      i = N; d = -1;
    }

    double Pstart = 0.5 * (P[i] + P[i + d]);
    state.Run().step_values[endpoint_id_] = RampStart{Pstart, step_time};
    step_time_cached_ = step_time;
    isothermal_temperature_ = state.IsothermalTemperature();
    if (pump_) pump_->BindRun(state.equation_of_state, direction_ == BoundaryDirection::INLET);
    if (pump_) pump_->BindGas(state.equation_of_state);
  }

  void PressureBoundaryCondition::Apply(Equations& state, double time) {
    auto& molar_concentration_map = state.molar_concentration;
    
    auto& temperature = state.fluid_temperature;
    auto& T = temperature.var;
    auto& res_T = temperature.res_var;
    
    auto& pressure = state.pressure;
    auto& P = pressure.var;
    auto& res_P = pressure.res_var;

    auto& mole_frac = state.mole_fraction;

    auto& concentration = state.concentration;
    auto& C = concentration.var;
    auto& res_C = concentration.res_var;

    const double R = constants::kIdealGasConstant;

    int N = (int)T.size() - 1;  // Last valid index (includes ghost cells: indices 0 and N)

    int i = 0;
    int d = 1;
    if (location_ == BoundaryLocation::TOP) {
     i = N;
     d = -1; 
    }

    // Calculate outlet pressure for pump calculations (if needed)
    double outlet_pressure = 0.5 * (P[i] + P[i + d]);

    // Get inlet temperature (for INLET boundaries)
    double inlet_temperature = 0.0;
    if (direction_ == BoundaryDirection::INLET) {
      inlet_temperature = InletTemperature(state.Run(), time); // Same source as Log()

      if (pump_->use_pump_ && !isothermal_temperature_) { // no compression heating in an isothermal run
        // Increases the inlet temperature due to compression
        double outlet_temperature = pump_->CalculateOutletTemperature(outlet_pressure, inlet_temperature);
        inlet_temperature = outlet_temperature; // The outlet temp from the compressor is used as the inlet temp to the bed.
      }
    }

    // Concentration boundary (based on specified pressure)
    double Tf = 0.0;
    if (direction_ == BoundaryDirection::INLET) {
      Tf = inlet_temperature; // Use specified inlet temperature for INLET
    } else {
      Tf = 0.5 * (T[i] + T[i + d]); // Use average temperature for OUTLET
    }
    
    // double Cf = pressure_->GetValue(time) / (R * Tf);
    // res_C[i] = C[i] + C[i + d] - 2 * Cf;

    double Pf = pressure_->GetValue(time, state.Run().Ramp(endpoint_id_));
    res_P[i] = P[i] + P[i + d] - 2 * Pf;

    // Ergun layer: this condition fixes the boundary-face pressure drop, so
    // the face velocity is imposed as the explicit Ergun root of it (see
    // ImposeBoundaryFaceVelocity). Darcy faces keep their residual.
    ImposeBoundaryFaceVelocity(state, location_, 2.0 * d * (Pf - P[i + d]));

    // Temperature boundary condition
    if (direction_ == BoundaryDirection::INLET) {
      res_T[i] = T[i] + T[i + d] - 2 * inlet_temperature;
    } else { // OUTLET
      res_T[i] = T[i] - T[i + d];
    }

    // Component molar concentration boundary conditions
    for (auto& [comp, molar_conc] : molar_concentration_map) {
      auto& Yi = mole_frac.at(comp).var;
      auto& res_Yi = mole_frac.at(comp).res_var;
      auto& Ci = molar_conc.var;
      // auto& res_Ci = molar_conc.res_var;
      
      if (direction_ == BoundaryDirection::INLET) {
        // Inlet mole fraction: buffer tank, connected stream or user value
        // (same source as Log()).
        const double Y_inlet = InletMoleFraction(state.Run(), time, comp);
        
        // double Cf_inlet = 0.5 * (C[i] + C[i + d]);
        // double Ci_inlet = Cf_inlet * Y_inlet;
        // res_Ci[i] = Ci[i] + Ci[i + d] - 2 * Ci_inlet;

        // Enforce inlet composition directly on the ghost cell: it is the
        // upwind face value of the inlet face, and no dispersive flux crosses
        // that face (UpdateMoleFraction), so the species flux into the bed is
        // exactly the logged molar_flow * y_inlet (Danckwerts).
        res_Yi[i] = Yi[i] - Y_inlet;
      } else { // OUTLET
        // Zero flux boundary condition
        // res_Ci[i] = Ci[i] - Yi[i + d] * C[i];

        res_Yi[i] = Yi[i] - Yi[i + d];
      }
    }
  }

  bool PressureBoundaryCondition::PerformChecks(std::string& error_msg, const Fluid& fluid) {
    bool connection_checks_passed = connection_.PerformChecks(error_msg);
    if (!connection_checks_passed)
      return false;

    if (!buffer_tank_.PerformChecks(error_msg))
      return false;

    if (pump_ && !pump_->PerformChecks(error_msg)) {
      error_msg += "(pump of the pressure boundary) ";
      return false;
    }
    // A liquid pump reads the liquid EOS (a liquid deck refuses the gas
    // machines, UserData::LiquidChecks).
    if (pump_ && pump_->use_pump_ && pump_->GetType() == PumpType::LIQUID_PUMP && !fluid.IsLiquid()) {
      error_msg += "The pressure boundary has a liquid pump, which is for a liquid (fluid.phase = liquid). "
                   "Use a compressor or a vacuum pump on a gas deck. ";
      return false;
    }

    // Key the inlet composition exactly by the fluid's components (back-fill
    // missing ones with 0, drop removed ones). Without this a map that sums to
    // 1 but lacks a fluid component passes the check below and Apply() would
    // meet a missing key inside the IDA residual.
    ReconcileMoleFractionMap(mole_fraction_, fluid.components_);

    if (direction_ == BoundaryDirection::OUTLET)
      return true;

    double total_mole_fraction = 0;
    for (const auto& [comp, yi] : mole_fraction_) {
      (void)comp;
      total_mole_fraction += yi;
    }

    if (std::abs(1 - total_mole_fraction) > 1e-10) {
      error_msg += "Sum of mole fractions in boundary condition does not equal 1. ";
      return false;
    }

    return true;
  }

  void PressureBoundaryCondition::Log(const Equations& state, double time) {
    EndpointSample sample = Sample(state, time);
    // Record the bed end, as IBoundaryStream::Log does: GetOutflow (what a
    // connected stream replays) turns the axial flow into flow out of the bed
    // by it, and the default (TOP) has the wrong sign at the bottom.
    StreamData& history = state.Run().Endpoint(endpoint_id_).history;
    history.location_ = location_;
    history.Log(sample, time);
  }

  EndpointSample PressureBoundaryCondition::Sample(const Equations& state, double time) const {
    auto& molar_flowrate = state.molar_flow_rate.var;
    auto& component_mole_fractions = state.mole_fraction;
    auto& T = state.fluid_temperature.var;
    auto& P = state.pressure.var;
    
    double molar_flow = 0.0;
    double temperature = 0.0;
    double suction_temperature = 0.0; // Pump suction-side (pre-compression) temperature
    double pressure = 0.0;
    double enthalpy_flow = 0.0;
    std::unordered_map<std::string, double> component_molar_flow{};
    std::unordered_map<std::string, double> mole_fraction{};

    if (location_ == BoundaryLocation::BOTTOM) {
      molar_flow = molar_flowrate[0];
      pressure = 0.5 * (P[0] + P[1]); 
    } else {
      int N = T.size() - 1;
      molar_flow = molar_flowrate[molar_flowrate.size() - 1];
      pressure = 0.5 * (P[N] + P[N - 1]);
    }

    int i = 0;
    int d = 1;
    int N = static_cast<int>(T.size()) - 1;
    if (location_ == BoundaryLocation::TOP) {
      i = N;
      d = -1;
    }

    // Log the stream-side values:
    // - Inlet: the specified/connected inlet stream values (the values used by Apply()).
    // - Outlet: boundary-adjacent bed values (the component flows below use
    //   the bed-end face composition instead).
    if (direction_ == BoundaryDirection::INLET) {
      temperature = InletTemperature(state.Run(), time);

      // The source stream is the pump's suction side; keep its temperature for
      // the power calculation and log the post-compression temperature.
      suction_temperature = temperature;
      if (pump_->use_pump_ && !isothermal_temperature_) { // no compression heating in an isothermal run
        temperature = pump_->CalculateOutletTemperature(pressure, temperature);
      }

      for (const auto& [component, yi] : component_mole_fractions) {
        (void)yi;
        // Signed, as IBoundaryStream::Sample logs it: a connected inlet
        // replays its partner's log, whose trace noise has either sign.
        double y = InletMoleFraction(state.Run(), time, component);
        if (!std::isfinite(y)) y = 0.0;
        mole_fraction[component] = y;
      }
    } else {
      temperature = 0.5 * (T[i] + T[i + d]);
      suction_temperature = temperature; // The bed is the pump's suction side.
      for (const auto& [component, yi] : component_mole_fractions) {
        mole_fraction[component] = 0.5 * (yi.var[i] + yi.var[i + d]);
      }
    }

    double sum_y = 0.0;
    for (const auto& [component, y] : mole_fraction) {
      (void)component;
      sum_y += y;
    }
    if (sum_y > 0.0) {
      for (auto& [component, y] : mole_fraction) {
        (void)component;
        y /= sum_y;
      }
    }

    // Component flows: gas entering through an inlet carries the inlet
    // composition; gas leaving the bed (at an outlet, or back-flowing through
    // an inlet) carries the bed-end face composition the species balance
    // convects (the logged composition above keeps its sampling), so the KPIs
    // count the moles the balance moves.
    const bool leaving = (location_ == BoundaryLocation::BOTTOM) ? molar_flow < 0.0 : molar_flow > 0.0;
    for (const auto& [component, y] : mole_fraction) {
      component_molar_flow[component] = (direction_ == BoundaryDirection::INLET && !leaving)
                                            ? molar_flow * y
                                            : molar_flow * BedEndFaceMoleFraction(state, location_, component);
    }

    enthalpy_flow = molar_flow * temperature;

    double power = 0.0;
    if (pump_->use_pump_) {
      // A real gas: the suction gas is the source stream (inlet) or the bed
      // end (outlet), with the logged composition.
      state.SetPumpSuction(*pump_, [&](const std::string& c) {
        auto it = mole_fraction.find(c);
        return it == mole_fraction.end() ? 0.0 : it->second;
      });
      power = pump_->CalculatePower(pressure, molar_flow, suction_temperature);
    }

    EndpointSample sample;
    sample.molar_flow = molar_flow;
    sample.enthalpy_flow = enthalpy_flow;
    sample.temperature = temperature;
    sample.pressure = pressure;
    sample.power = power;
    sample.end_cell_pressure = P[i + d];
    if (direction_ == BoundaryDirection::INLET && !isothermal_temperature_) {
      sample.heater_inlet_temperature = buffer_tank_.HeaterSourceTemperature(state.Run());
      if (sample.heater_inlet_temperature > 0.0) sample.heater_outlet_temperature = suction_temperature;
    }
    sample.component_molar_flow = std::move(component_molar_flow);
    sample.mole_fraction = std::move(mole_fraction);
    return sample;
  }

  void PressureBoundaryCondition::ClearLog(State& run) {
    run.Endpoint(endpoint_id_).history.Clear();
  }

  // Flow Boundary Conditions
  void FlowBoundaryCondition::Initialise(Equations& state, double step_time) {
    for (const auto& stream : streams_) {
      stream->isothermal_temperature_ = state.IsothermalTemperature();
      stream->Initialise(state, step_time, location_, direction_);
    }
  }

  // Boundary face of an Ergun layer under a flow condition. The condition
  // relates the molar flow through the face to the face pressure (a valve or
  // pump stream follows the pressure drop across it; a set flow is fixed; a
  // connected stream carries the previous cycle's series), and the Ergun law
  // relates the face velocity to the ghost pressure, so the two unknowns of
  // the face, u and P_ghost, are determined together by
  //   Cf(u) A_c u = F(P_face(u), t),   P_ghost(u) = P_1 + d (A u + B |u| u).
  // Written as the pair of residuals "flow condition" and "implicit momentum
  // law" (the form Darcy faces use, where both are linear), the Jacobian
  // block of the two unknowns changes by an order of magnitude when the face
  // velocity jumps at a step switch: the momentum law's slope in u is
  // (A + 2 B |u|) / A, and the explicit root's slope in the ghost pressure is
  // 1 / sqrt(A^2 + 4 B |g|). A feed step opening a valve on a bed that the
  // previous step left above the valve's downstream pressure (Perez 2019 D1:
  // pressurised to 101325 Pa, vented through a Cv = 10 valve at 1e5 Pa) asks
  // the face for a surge of several m/s from a standstill; IDA's modified
  // Newton, whose Jacobian is evaluated at the pre-switch state, then
  // overshoots (or contracts by less than a tenth per iteration) at every
  // step size down to hmin, and the consistent-IC restart gave out after a
  // few cycles. Solving the face problem here instead and imposing
  //   res_u = u - u*,   res_P = P_ghost - P_ghost(u*)
  // leaves the two unknowns' Jacobian block the identity, and u* depends
  // only on the first bed cell's state (continuous through the switch), the
  // ghost temperature and the time: the corrector resolves the jump in one
  // iteration. The solution is the same, so results move only within the
  // solver tolerance. Returns false (nothing imposed) when the face problem
  // has no root with a positive ghost pressure, e.g. a set outflow the bed
  // cannot deliver, which the fallback residuals then fail on as before.
  bool FlowBoundaryCondition::ImposeFlowFace(Equations& state, double time, int i, int d, int ui) {
    auto& P = state.pressure.var;
    auto& res_P = state.pressure.res_var;
    auto& u = state.velocity.var;
    auto& res_u = state.velocity.res_var;
    const auto& T = state.fluid_temperature.var;
    const auto& area = state.domain_vectors.area;
    if (u.empty() || res_u.size() != u.size() || ui < 0 || ui >= (int)u.size()) return false;

    double A = 0.0;
    double B = 0.0;
    if (!ErgunFaceCoefficients(state, nullptr, ui, A, B) || !(A > 0.0)) return false;

    const double R = constants::kIdealGasConstant;
    const double P1 = P[i + d];
    const double T_face = 0.5 * (T[i] + T[i + d]);
    const double Tc = detail::DenomFloor(T_face, constants::kMinDenomTemperature);
    const double A_c = area[i];
    const double P_ghost_saved = P[i];

    auto ghost_pressure = [&](double v) { return P1 + d * (A * v + B * std::abs(v) * v); };
    // Mismatch between the flow through the face at velocity v and the flow
    // the streams give at the face pressure that v implies. Evaluating the
    // streams at that pressure means writing it to the ghost cell for the
    // call: the streams read the state's boundary pressure.
    auto mismatch = [&](double v) {
      const double Pg = ghost_pressure(v);
      P[i] = Pg;
      const double F = GetTotalMolarFlow(state, time);
      P[i] = P_ghost_saved;
      const double Cf = state.FaceConcentration(static_cast<size_t>(ui), 0.5 * (Pg + P1), Tc);
      return Cf * A_c * v - F;
    };

    // The ghost pressure is positive for u on one side of u_zero only: the
    // velocity whose pressure drop across the face equals the first-cell
    // pressure (outflow at the top is positive, outflow at the bottom
    // negative).
    const double u_zero = ErgunVelocity(P1, A, B);
    const double margin = 1.0 - 1.0e-9;
    auto clamp = [&](double v) {
      if (d < 0) return std::min(v, margin * u_zero);
      return std::max(v, -margin * u_zero);
    };

    // Bracket the root by expanding away from the current iterate. The
    // mismatch increases with u (more flow through the face than the streams
    // pass at the lower face pressure it implies), so step down when it is
    // positive and up when negative.
    double a = clamp(std::isfinite(u[ui]) ? u[ui] : 0.0);
    double fa = mismatch(a);
    if (!std::isfinite(fa)) return false;
    double b = a;
    double fb = fa;
    if (fa != 0.0) {
      const double dir = (fa > 0.0) ? -1.0 : 1.0;
      double step = std::max(1.0e-3, 0.25 * std::abs(a));
      bool bracketed = false;
      for (int k = 0; k < 64; ++k) {
        const double next = clamp(a + dir * step);
        const double fn = mismatch(next);
        if (!std::isfinite(fn)) return false;
        if (fn == 0.0 || (fn > 0.0) != (fa > 0.0)) { b = next; fb = fn; bracketed = true; break; }
        if (next == a) break;  // pinned at the physical bound: no root there
        a = next; fa = fn;
        step *= 2.0;
      }
      if (!bracketed) return false;
    }

    double u_star = 0.0;
    if (!BrentRoot(mismatch, a, b, fa, fb, 1.0e-15, 200, u_star)) return false;
    if (!std::isfinite(u_star)) return false;

    res_u[ui] = u[ui] - u_star;
    res_P[i] = P[i] - ghost_pressure(u_star);
    return true;
  }

  void FlowBoundaryCondition::Apply(Equations& state, double time) {
    auto& molar_concentration_map = state.molar_concentration;
    
    auto& temperature = state.fluid_temperature;
    auto& T = temperature.var;
    auto& res_T = temperature.res_var;
    
    auto& pressure = state.pressure;
    auto& P = pressure.var;
    auto& res_P = pressure.res_var;

    auto& mole_frac = state.mole_fraction;

    auto& concentration = state.concentration;
    auto& C = concentration.var;
    auto& res_C = concentration.res_var;

    const auto& velocity = state.velocity;
    const auto& u = velocity.var;

    const auto& eb = state.domain_vectors.eb;
    const auto& A = state.domain_vectors.area;

    int N = (int)T.size() - 1;  // Last valid index (includes ghost cells: indices 0 and N)
    int N_u = (int)u.size() - 1;  // Last valid velocity face index

    int i = 0; // Ghost cell index
    int ui = 0; // Face index at boundary
    int d = 1; // Interior direction
    if (location_ == BoundaryLocation::TOP) {
      i = N;  
      ui = N - 1;  
      d = -1;
    }
    
    // Pressure boundary condition
    // Match interior equation form: F = (T/P) * (P_face * u / T_face)
    // At boundary, use face-averaged values
    double P_face = 0.5 * (P[i] + P[i + d]);
    double T_face = 0.5 * (T[i] + T[i + d]);
    double u_face = u[ui];
    
    // Use first interior cell's properties for material parameters
    int interior_idx = i + d;
    double P_interior = P[interior_idx];
    double T_interior = T[interior_idx];
    
    double Cf = state.FaceConcentration(static_cast<size_t>(ui), P_face, T_face);
    double molar_flow_face = 0.0;
    bool face_imposed = false;
    const double beta_i = state.domain_vectors.inertial_coefficient[i];
    if (beta_i == 0.0) {
      // Darcy layer (Kozeny-Carman or Blake-Kozeny): the flow through the boundary face is
      // carried by the face's velocity unknown, whose own residual
      // (UpdateVelocity) is the Darcy law of the face with the two half-cells
      // in series. A closed form here with only the ghost cell's mobility,
      // K / (mu_ghost dx), disagreed with it whenever the ghost and first-cell
      // viscosities differ (the ghost holds the feed composition and the
      // mirrored temperature 2 T_in - T_1), so the bed took in a different
      // flow from the one the streams log: about 1 % with the first cell
      // 20 K off the feed temperature, several per cent while the feed
      // displaces a lighter gas (Streb 2021: CO2/CH4 into helium).
      molar_flow_face = Cf * A[i] * u_face;
    } else {
      // Ergun layer: the flow through the boundary face is carried by the
      // face's own velocity unknown. The face problem (the streams' molar
      // flow at the face pressure, and the Ergun law between the ghost and
      // the first bed cell) is solved here for the face velocity and the
      // ghost pressure, which the residuals then impose directly (see
      // ImposeFlowFace); the implicit momentum residual UpdateVelocity set on
      // the face is the fallback when the face problem has no bracketed root.
      face_imposed = ImposeFlowFace(state, time, i, d, ui);
      if (!face_imposed) molar_flow_face = Cf * A[i] * u_face;
    }
    double total_molar_flow = GetTotalMolarFlow(state, time);
    if (!face_imposed) res_P[i] = molar_flow_face - total_molar_flow;

    // The inlet stream's temperature/composition (flow-weighted over the
    // streams) applies while gas flows in; at zero flow the ghost cell takes the
    // interior value instead. (No dispersion or conduction crosses the boundary
    // face either way: the residuals drop those terms there, Danckwerts.)
    // Blend smoothly between the two: a hard switch at a tiny flow threshold
    // makes the residual jump whenever the boundary flow decays through zero
    // (e.g. a valve at pressure equalisation) and Newton cannot converge.
    const double inflow_scale = Cf * A[i] * constants::kUpwindSmoothingVelocity;  // [mol/s]
    const double w_in = detail::InflowWeight(total_molar_flow, inflow_scale);
    auto inlet_value = [&](double stream_flow_weighted, double interior) {
      if (w_in == 0.0) return interior;
      const double stream_value = stream_flow_weighted / total_molar_flow;
      if (!std::isfinite(stream_value)) return interior;
      if (w_in == 1.0) return stream_value;
      return w_in * stream_value + (1.0 - w_in) * interior;
    };

    // Temperature boundary condition
    if (direction_ == BoundaryDirection::INLET) {
      double total_enthalpy_flow = GetTotalEnthalpyFlow(state, time);
      double Tin = inlet_value(total_enthalpy_flow, T[interior_idx]);
      res_T[i] = T[i] + T[interior_idx] - 2 * Tin;
    } else { // OUTLET
      // Zero flux boundary condition for outlet (zero gradient)
      res_T[i] = T[i] - T[interior_idx];
    }

    // Mole fraction boundary conditions
    for (auto& [comp, molar_conc] : molar_concentration_map) {
      auto& Yi = mole_frac.at(comp).var;
      auto& res_Yi = mole_frac.at(comp).res_var;
      double total_component_molar_flow = GetTotalComponentMolarFlow(state, comp, time);
      
      // Use first interior cell's properties
      int interior_idx = i + d;
      double P_interior = P[interior_idx];
      double T_interior = T[interior_idx];
      double P_face = 0.5 * (P[i] + P[interior_idx]);
      double T_face = 0.5 * (T[i] + T[interior_idx]);
      
      if (direction_ == BoundaryDirection::INLET) {
        // Calculate inlet mole fraction from specified component and total molar flows
        double Y_inlet = inlet_value(total_component_molar_flow, Yi[interior_idx]);

        // Enforce inlet composition directly on the ghost cell: it is the
        // upwind face value of the inlet face, and no dispersive flux crosses
        // that face (UpdateMoleFraction), so the species flux into the bed is
        // exactly the logged molar_flow * y_inlet (Danckwerts).
        res_Yi[i] = Yi[i] - Y_inlet;
      } else { // OUTLET
        // Zero flux boundary condition (zero gradient)
        // This ensures both advective and dispersive fluxes are zero
        res_Yi[i] = Yi[i] - Yi[interior_idx];
      }
    }
  }

  void FlowBoundaryCondition::AddStream(const std::string& stream_name) {
    auto it = std::find_if(streams_.begin(), streams_.end(),
      [&stream_name](const auto& stream) {
      return stream->name_ == stream_name;
    });

    if (it == streams_.end()) { // wasnt found in list 
      auto new_stream = CreateStream(BoundaryStreamType::NONE); // No valve is default
      new_stream->name_ = stream_name;
      streams_.push_back(std::move(new_stream));
    }
  }

  void FlowBoundaryCondition::RemoveStream(const std::string& stream_name) {
    auto it = std::find_if(streams_.begin(), streams_.end(),
      [&stream_name](const auto& stream) {
      return stream->name_ == stream_name;
    });

    if (it != streams_.end()) 
      streams_.erase(it);
  }

  double FlowBoundaryCondition::GetTotalMolarFlow(const Equations& state, double time) const {
    double total = 0.0;

    for (auto& stream : streams_) {
      total += stream->GetMolarFlow(state, time, location_);
    }

    return total;
  }

  double FlowBoundaryCondition::GetTotalComponentMolarFlow(const Equations& state, const std::string& component, double time) const {
    double total = 0.0;

    for (auto& stream : streams_) {
      total += stream->GetComponentMolarFlow(state, time, location_, component);
    }

    return total;
  }

  double FlowBoundaryCondition::GetTotalEnthalpyFlow(const Equations& state, double time) const {
    double total = 0.0;

    for (auto& stream : streams_) {
      total += stream->GetEnthalpyFlow(state, time, location_);
    }

    return total;
  }

  bool FlowBoundaryCondition::PerformChecks(std::string& error_msg, const Fluid& fluid) {
    bool checksSuccess = true;

    if (streams_.empty()) {
      error_msg += "Stream list is empty. Add at least one stream. ";
      checksSuccess = false;
    }

    for (const auto& stream : streams_) {
      stream->SetDirection(direction_);
      if (stream->PerformChecks(error_msg, fluid) == false) {
        checksSuccess = false;
      }
    }

    return checksSuccess;
  }

  NodeMixing FlowBoundaryCondition::Mixing(const Equations& state, double time) const {
    NodeMixing mix;
    if (direction_ != BoundaryDirection::OUTLET || streams_.size() < 2) return mix;

    // Flow out of the bed through each stream (GetMolarFlow is signed along
    // the bed axis, positive upwards).
    const double out_sign = location_ == BoundaryLocation::TOP ? 1.0 : -1.0;
    std::vector<double> out(streams_.size(), 0.0);
    double leaving = 0.0, inflow = 0.0;
    for (size_t k = 0; k < streams_.size(); ++k) {
      if (!streams_[k]) continue;
      out[k] = out_sign * streams_[k]->GetMolarFlow(state, time, location_);
      if (!std::isfinite(out[k])) return mix;
      if (out[k] > 0.0) leaving += out[k];
      else inflow -= out[k];
    }
    if (!(leaving > 0.0) || !(inflow > 0.0)) return mix;

    const auto& Y = state.mole_fraction;
    if (Y.empty()) return mix;
    const int N = static_cast<int>(Y.begin()->second.var.size()) - 1;
    const int i = location_ == BoundaryLocation::TOP ? N : 0;
    const int d = location_ == BoundaryLocation::TOP ? -1 : 1;

    std::vector<std::string> components;
    components.reserve(Y.size());
    for (const auto& [c, y] : Y) { (void)y; components.push_back(c); }

    // The inflowing streams' own gas (or the bed-end gas for a stream with
    // no composition).
    std::vector<std::unordered_map<std::string, double>> y_in(streams_.size());
    std::vector<bool> own(streams_.size(), false);
    for (size_t k = 0; k < streams_.size(); ++k)
      if (streams_[k] && out[k] < 0.0) own[k] = streams_[k]->BackflowComposition(state.Run(), time, components, y_in[k]);

    const double net = std::max(leaving - inflow, 0.0);
    const double total = net + inflow;
    for (const auto& c : components) {
      const auto& y = Y.at(c).var;
      const double bed_face = BedEndFaceMoleFraction(state, location_, c);
      const double bed_logged = 0.5 * (y[i] + y[i + d]);
      double face = net * bed_face, logged = net * bed_logged;
      for (size_t k = 0; k < streams_.size(); ++k) {
        if (!(out[k] < 0.0)) continue;
        face -= out[k] * (own[k] ? y_in[k].at(c) : bed_face);
        logged -= out[k] * (own[k] ? y_in[k].at(c) : bed_logged);
      }
      mix.y_face[c] = face / total;
      mix.y_logged[c] = logged / total;
    }
    mix.active = true;
    return mix;
  }

  void FlowBoundaryCondition::Log(const Equations& state, double time) {
    const NodeMixing mix = Mixing(state, time);
    for (const auto& stream : streams_) {
      stream->Log(state, time, location_, &mix);
    }
  }

  void FlowBoundaryCondition::ClearLog(State& run) {
    for (const auto& stream : streams_) {
      run.Endpoint(stream->endpoint_id_).history.Clear();
    }
  }

  // Closed Boundary Conditions
  void ClosedBoundaryCondition::Apply(Equations& state, double time) {
    auto& molar_concentration_map = state.molar_concentration;
    
    auto& mole_frac = state.mole_fraction;
    
    auto& temperature = state.fluid_temperature;
    auto& T = temperature.var;
    auto& res_T = temperature.res_var;
    
    auto& pressure = state.pressure;
    auto& P = pressure.var;
    auto& res_P = pressure.res_var;

    auto N = (int)T.size() - 1;

    int i = 0;
    int d = 1;
    if (location_ == BoundaryLocation::TOP) {
     i = N;
     d = -1; 
    }
    
    for (auto& [comp, molar_concentration] : molar_concentration_map) {
      auto& Yi = mole_frac.at(comp).var;
      auto& res_Yi = mole_frac.at(comp).res_var;
      // auto& Ci = molar_concentration.var;
      // auto& res_Ci = molar_concentration.res_var;
      // res_Ci[i] = Ci[i] - Yi[i + d] * C[i];

      res_Yi[i] = Yi[i] - Yi[i + d];
    }
    
    // res_C[i] = C[i] - C[i + d];
    res_P[i] = P[i] - P[i + d];
    res_T[i] = T[i] - T[i + d];

    // Ergun layer: no pressure drop across a closed end, so its boundary-face
    // velocity is imposed as zero (see ImposeBoundaryFaceVelocity).
    ImposeBoundaryFaceVelocity(state, location_, 0.0);
  }

  bool ClosedBoundaryCondition::PerformChecks(std::string& error_msg, const Fluid& fluid) {
    return true;
  }

  void ClosedBoundaryCondition::Log(const Equations& state, double time) {}

  void ClosedBoundaryCondition::ClearLog(State&) {}

} // end adsim namespace


// Register the derived type with the base type
CEREAL_REGISTER_TYPE(adsim::PressureBoundaryCondition)
CEREAL_REGISTER_TYPE(adsim::FlowBoundaryCondition)
CEREAL_REGISTER_TYPE(adsim::ClosedBoundaryCondition)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IBoundaryCondition, adsim::PressureBoundaryCondition)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IBoundaryCondition, adsim::FlowBoundaryCondition)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IBoundaryCondition, adsim::ClosedBoundaryCondition)
