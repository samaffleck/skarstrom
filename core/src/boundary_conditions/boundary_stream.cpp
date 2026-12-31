/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include <cmath>
#include <limits>
#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/math/constants.h"
#include "adsim/math/general_functions.h"
#include "adsim/equations/equation.h"
#include "adsim/solver/state.h"


namespace adsim {

  State& StateOf(const Equations& state) { return state.Run(); }

  void IBoundaryStream::Log(const Equations& state, double time, BoundaryLocation location) {
    const EndpointSample sample = Sample(state, time, location);
    state.Run().Endpoint(endpoint_id_).history.Log(sample, time);
  }

  void IBoundaryStream::Log(const Equations& state, double time, BoundaryLocation location, const NodeMixing* mix) {
    const EndpointSample sample = Sample(state, time, location, mix);
    state.Run().Endpoint(endpoint_id_).history.Log(sample, time);
  }

  bool IBoundaryStream::BackflowComposition(const State& run, double time, const std::vector<std::string>& components,
                                            std::unordered_map<std::string, double>& y) const {
    y.clear();
    double sum = 0.0;
    for (const auto& c : components) {
      double yc = InletMoleFraction(run, time, c);
      if (!std::isfinite(yc) || yc < 0.0) yc = 0.0;
      y[c] = yc;
      sum += yc;
    }
    if (!(sum > 0.0)) return false;
    for (auto& [c, yc] : y) {
      (void)c;
      yc /= sum;
    }
    return true;
  }

  EndpointSample IBoundaryStream::Sample(const Equations& state, double time, BoundaryLocation location,
                                         const NodeMixing* mix) {
    auto& component_mole_fractions = state.mole_fraction;
    auto& T = state.fluid_temperature.var;
    auto& P = state.pressure.var;

    int i = 0;
    int d = 1;
    int N = static_cast<int>(T.size()) - 1;
    if (location == BoundaryLocation::TOP) {
      i = N;
      d = -1;
    }

    const double boundary_temperature = 0.5 * (T[i] + T[i + d]);
    const double boundary_pressure = 0.5 * (P[i] + P[i + d]);

    const State& run = state.Run();
    {
      StreamData& history = state.Run().Endpoint(endpoint_id_).history;
      history.location_ = location;
      history.from_valve_ = GetType() == BoundaryStreamType::VALVE;
    }
    double molar_flow = GetMolarFlow(state, time, location);
    double enthalpy_flow = GetEnthalpyFlow(state, time, location);
    constexpr double kTinyFlow = 1e-12;

    // Log the stream-side temperature. For inlets this should reflect the
    // connected/specified stream value (including pump heating via enthalpy flow).
    double temperature = boundary_temperature;
    if (std::abs(molar_flow) > kTinyFlow) {
      temperature = enthalpy_flow / molar_flow;
    } else if (direction_ == BoundaryDirection::INLET) {
      temperature = InletTemperature(run, time);
    }

    std::unordered_map<std::string, double> component_molar_flow{};
    std::unordered_map<std::string, double> logged_mole_fraction{};
    // Gas leaving the bed through an inlet stream (a back-flow) carries the
    // bed-end face gas, as the species balance convects it, not the stream's
    // composition; at an outlet GetComponentMolarFlow uses the face already.
    const bool leaving = (location == BoundaryLocation::BOTTOM) ? molar_flow < 0.0 : molar_flow > 0.0;

    // At a mixing outlet node (NodeMixing): a leaving stream carries the
    // node's mix, a stream flowing back in its own gas when it has one.
    const bool mixed = mix && mix->active && direction_ == BoundaryDirection::OUTLET;
    std::unordered_map<std::string, double> y_back{};
    bool own_backflow = false;
    if (mixed && !leaving) {
      std::vector<std::string> components;
      components.reserve(component_mole_fractions.size());
      for (const auto& [component, yi] : component_mole_fractions) { (void)yi; components.push_back(component); }
      own_backflow = BackflowComposition(run, time, components, y_back);
    }

    for (const auto& [component, yi] : component_mole_fractions) {
      if (mixed && (leaving || own_backflow)) {
        const double y_flow = leaving ? mix->y_face.at(component) : y_back.at(component);
        const double y_log = leaving ? mix->y_logged.at(component) : y_back.at(component);
        component_molar_flow[component] = molar_flow * y_flow;
        logged_mole_fraction[component] = std::isfinite(y_log) ? y_log : 0.0;  // signed: see below
        continue;
      }
      const double n_i = (direction_ == BoundaryDirection::INLET && leaving)
                             ? molar_flow * BedEndFaceMoleFraction(state, location, component)
                             : GetComponentMolarFlow(state, time, location, component);
      component_molar_flow[component] = n_i;

      // The logged composition: the stream's at an inlet (its flow ratio,
      // which carries the imposed composition), the bed-end gas (ghost and
      // end cell average) at an outlet. The outlet's component flow above is
      // on the face basis instead (GetComponentMolarFlow); the logged
      // composition keeps the bed-end sampling, which connected streams
      // replay, so a connection's inlet gas does not change with the KPI basis.
      double y = 0.0;
      if (direction_ == BoundaryDirection::INLET && !leaving) {
        y = std::abs(molar_flow) > kTinyFlow ? n_i / molar_flow : InletMoleFraction(run, time, component);
      } else if (direction_ == BoundaryDirection::INLET) {
        y = InletMoleFraction(run, time, component);  // the logged series of a back-flowing inlet, as before
      } else {
        y = 0.5 * (yi.var[i] + yi.var[i + d]);
      }

      // The logged composition keeps its sign. Near zero, a component's
      // bed-end mole fraction is solver noise of either sign, and a connected
      // partner replays this log as its inlet gas (the donor's component flow
      // keeps the signed face value). Clipping it at 0 passed on only the
      // positive half of the noise, so a trace crept up cycle after cycle.
      if (!std::isfinite(y)) y = 0.0;
      logged_mole_fraction[component] = y;
    }

    double sum_y = 0.0;
    for (const auto& [component, y] : logged_mole_fraction) {
      (void)component;
      sum_y += y;
    }
    if (sum_y > 0.0) {
      for (auto& [component, y] : logged_mole_fraction) {
        (void)component;
        y /= sum_y;
      }
    }

    EndpointSample sample;
    sample.power = GetPower(run, boundary_pressure, molar_flow, time);
    sample.molar_flow = molar_flow;
    sample.enthalpy_flow = enthalpy_flow;
    sample.temperature = temperature;
    sample.pressure = boundary_pressure;
    sample.end_cell_pressure = P[i + d];
    if (direction_ == BoundaryDirection::INLET && !isothermal_temperature_) {
      sample.heater_inlet_temperature = buffer_tank_.HeaterSourceTemperature(run);
      if (sample.heater_inlet_temperature > 0.0) sample.heater_outlet_temperature = InletTemperature(run, time);
    }
    sample.component_molar_flow = std::move(component_molar_flow);
    sample.mole_fraction = std::move(logged_mole_fraction);
    return sample;
  }

  bool IBoundaryStream::PerformChecks(std::string& error_msg, const Fluid& fluid) {
    bool connection_checks_passed = connection_.PerformChecks(error_msg);
    if (!connection_checks_passed)
      return false;

    if (!buffer_tank_.PerformChecks(error_msg))
      return false;

    bool specific_check_passed = PerformSpecificChecks(error_msg, fluid);
    if (!specific_check_passed)
      return false;

    // Key the inlet composition exactly by the fluid's components (back-fill
    // missing ones with 0, drop removed ones) so the residual never meets a
    // missing key. Unconditional: a component swapped for another leaves the
    // count unchanged but the keys wrong.
    ReconcileMoleFractionMap(mole_fraction, fluid.components_);

    if (direction_ == BoundaryDirection::OUTLET)
      return true;

    // Is an INLET
    double totalMoleFractions = 0;
    for (const auto& [component, yi] : mole_fraction) {
      (void)component;
      totalMoleFractions += yi;
    }

    if (std::abs(1 - totalMoleFractions) > 1e-10) {
      error_msg += "Sum of mole fractions in the Flow step does not equal 1. ";
      return false;
    }

    return true;  
  }

  namespace {
    // Gas-phase value at the bed end `loc`: the average of the ghost cell and
    // the first interior cell, as the boundary fluxes see it.
    double BedEndValue(const std::vector<double>& v, BoundaryLocation loc) {
      const int N = static_cast<int>(v.size()) - 1;
      return loc == BoundaryLocation::TOP ? 0.5 * (v[N] + v[N - 1]) : 0.5 * (v[0] + v[1]);
    }
  }

  double BedEndFaceMoleFraction(const Equations& state, BoundaryLocation loc, const std::string& component) {
    const auto face = state.mole_fraction_face.find(component);
    if (face != state.mole_fraction_face.end() && !face->second.var.empty()) {
      const auto& y = face->second.var;
      return loc == BoundaryLocation::TOP ? y.back() : y.front();
    }
    return BedEndValue(state.mole_fraction.at(component).var, loc);
  }

  double IBoundaryStream::GetComponentMolarFlow(const Equations& state, double time, BoundaryLocation loc, const std::string& component) {
    const double n = GetMolarFlow(state, time, loc);
    if (direction_ == BoundaryDirection::INLET) return n * InletMoleFraction(state.Run(), time, component);
    return n * BedEndFaceMoleFraction(state, loc, component);
  }

  double IBoundaryStream::GetEnthalpyFlow(const Equations& state, double time, BoundaryLocation loc) {
    const double n = GetMolarFlow(state, time, loc);
    if (direction_ == BoundaryDirection::INLET) return n * BedInletTemperature(state, time, loc);
    return n * BedEndValue(state.fluid_temperature.var, loc);
  }

  ValveBoundaryStream::ValveBoundaryStream() {
    boundary_value_ = std::make_unique<ConstantBoundaryValue>(constants::kStandardAtmosphere);
  }

  // void ValveBoundaryStream::Initialise(double step_time) {}

  void ValveBoundaryStream::Initialise(Equations& state, double step_time, BoundaryLocation location, BoundaryDirection dir) {
    int i = 0;
    int d = 1;
    auto& P = state.pressure.var;
    int N = P.size() - 1;
    if (location == BoundaryLocation::TOP) {
      i = N; d = -1;
    }

    double Pstart = 0.5 * (P[i] + P[i + d]);
    state.Run().step_values[endpoint_id_] = RampStart{Pstart, step_time};
    direction_ = dir;
    step_time_cached_ = step_time;
  }

  double ValveBoundaryStream::GetMolarFlow(const Equations& state, double time, BoundaryLocation loc) {
    const auto& T = state.fluid_temperature.var;
    const auto& P = state.pressure.var;
    const auto& C = state.concentration.var;
    const auto& Cp = state.heat_capacity.var;
    const auto& Mr = state.molar_mass.var;
    const double R = constants::kIdealGasConstant;

    int N = (int)P.size() - 1;
    int i = 0;
    int d = 1;
    if (loc == BoundaryLocation::TOP) {
      i = N;
      d = -1;
    }

    // double C_boundary = 0.5 * (C[i] + C[i + d]);
    double T_boundary = 0.5 * (T[i] + T[i + d]);
    // Bed side of the valve law: the bed-end face, or the end cell when the
    // run asks for it (IDASettings::valve_bed_pressure_).
    const bool at_end_cell = state.ValveAtEndCell();
    double P_boundary = at_end_cell ? P[i + d] : 0.5 * (P[i] + P[i + d]);
    // double P_boundary = C_boundary * R * T_boundary;
    double Cp_boundary = 0.5 * (Cp[i] + Cp[i + d]);
    double Mr_boundary = 0.5 * (Mr[i] + Mr[i + d]);

    // A check valve (unconnected streams only) passes the pressure drop in
    // the stream's own direction and shuts, smoothly, against the reverse:
    // the downstream pressure the valve law sees is raised to
    // upstream - CheckValvePressureDrop(upstream - downstream).
    const bool check = check_valve_ && !connection_.IsConnected();
    auto downstream_seen = [&](double upstream, double downstream) {
      return check ? upstream - Valve::CheckValvePressureDrop(upstream - downstream) : downstream;
    };

    // The valve's opening fraction at this time of the step (1 unless the
    // valve has an opening ramp): the valve law's flow is scaled by it.
    const double opening = valve_.OpeningFraction(time);

    // The liquid valve law (Valve::LIQUID_ISA) reads the upstream liquid
    // from the EOS and applies the check valve inside its smoothed square
    // root; the linear law keeps its form (the check valve raises the
    // downstream pressure). The molar mass is the bed-end liquid's.
    const bool liquid_law = valve_.law_ == ValveLaw::LIQUID_ISA;
    auto flow = [&](double upstream, double downstream, double T_upstream, bool use_check) {
      if (liquid_law)
        return valve_.GetLiquidMolarFlowRate(upstream, downstream, T_upstream, Mr_boundary, state.equation_of_state,
                                             use_check);
      return valve_.GetMolarFlowRate(upstream, use_check ? downstream_seen(upstream, downstream) : downstream,
                                     Mr_boundary, T_upstream, Cp_boundary);
    };

    auto get_molar_flow = [&](){
      if (direction_ == BoundaryDirection::INLET) {
        // Upstream gas is the buffer tank's once it is ready (the tank's
        // pressure is still the user-specified upstream boundary value).
        const double P_up = boundary_value_->GetValue(time, state.Run().Ramp(endpoint_id_));
        double mol_flow = flow(P_up, P_boundary, InletTemperature(state.Run(), time), check) * opening;
        if (loc == BoundaryLocation::TOP)
          return -mol_flow;
        else
          return mol_flow;
      } else { // Outlet
        double mol_flow = flow(P_boundary, boundary_value_->GetValue(time, state.Run().Ramp(endpoint_id_)), T_boundary, check) * opening;
        if (loc == BoundaryLocation::TOP)
          return mol_flow;
        else
          return -mol_flow;
      }
    };

    if (!connection_.IsConnected()) {
      return get_molar_flow();
    } else { // Connected, get flow rate from another stream
      const StreamData* partner = connection_.PartnerHistory(state.Run());

      if (!partner || partner->molar_flow_.empty()) { 
        return get_molar_flow(); // If no data, use the user specified assumption for first cycle
      }

      // The partner's side of the valve, read where this side is read.
      const double P_partner = at_end_cell ? partner->GetEndCellPressure(time)
                                           : partner->GetPressure(time);
      if (direction_ == BoundaryDirection::INLET) {
        double mol_flow = flow(P_partner, P_boundary, AssumedInletTemperature(time), false) * opening;
        if (loc == BoundaryLocation::TOP)
          return -mol_flow;
        else
          return mol_flow;
      } else { // Outlet
        double mol_flow = flow(P_boundary, P_partner, T_boundary, false) * opening;
        if (loc == BoundaryLocation::TOP)
          return mol_flow;
        else
          return -mol_flow;
      }
    }
  }

  namespace {
    // The inflow pressure cap and the forward-only replay act on a set-flow
    // stream only: a valve or pump sets its own flow from the pressures.
    bool NoReplayOptions(const IBoundaryStream& s, std::string& error_msg) {
      if (s.connection_.HasReplayOptions()) {
        error_msg += "Stream '" + s.name_ + "': the connection's max_pressure and non_negative options apply to a "
                     "set-flow stream only (a valve or pump stream sets its flow from the pressures). ";
        return false;
      }
      if (s.buffer_tank_.HasMaxPressure()) {
        error_msg += "Stream '" + s.name_ + "': the buffer tank's max_pressure applies to a set-flow inlet only. ";
        return false;
      }
      return true;
    }
  }

  bool ValveBoundaryStream::PerformSpecificChecks(std::string& error_msg, const Fluid& fluid) {
    bool ok = NoReplayOptions(*this, error_msg);
    const double start = valve_.opening_start_;
    if (!(start > 0.0 && start <= 1.0)) {
      error_msg += "Valve opening start of stream '" + name_ + "' must be in (0, 1]. ";
      ok = false;
    }
    if (!(valve_.opening_ramp_time_ >= 0.0)) {
      error_msg += "Valve opening ramp time of stream '" + name_ + "' must not be negative. ";
      ok = false;
    }
    // The liquid law reads the liquid EOS: a gas deck keeps the linear law
    // (a liquid deck refuses the linear law, UserData::LiquidChecks).
    if (valve_.law_ == ValveLaw::LIQUID_ISA && !fluid.IsLiquid()) {
      error_msg += "Valve of stream '" + name_ + "' uses the liquid_isa law, which is for a liquid "
                   "(fluid.phase = liquid). Use the linear law on a gas deck. ";
      ok = false;
    }
    return ok;
  }

  namespace {
    // A real gas: the pump's suction gas, before a pump evaluation. A
    // compressor (inlet) draws the stream's gas; a vacuum pump (outlet) the
    // gas of the bed-end face. No-op without a cubic.
    void SetPumpSuction(IPump* pump, BoundaryDirection dir, const IBoundaryStream& stream, const Equations& state,
                        double time, BoundaryLocation loc) {
      if (!pump || !pump->RealGas()) return;
      if (dir == BoundaryDirection::INLET)
        state.SetPumpSuction(*pump, [&](const std::string& c) { return stream.InletMoleFraction(state.Run(), time, c); });
      else
        state.SetPumpSuction(*pump, [&](const std::string& c) { return BedEndFaceMoleFraction(state, loc, c); });
    }

    // The gas concentration at the bed-end face, at (P, T) [mol/m3]: P / (R T)
    // for an ideal gas, the face rule of a cubic (Equations::FaceConcentration).
    double SuctionConcentration(const Equations& state, BoundaryLocation loc, double P, double T) {
      const size_t N = state.pressure.var.size();
      return state.FaceConcentration(loc == BoundaryLocation::TOP ? N - 2 : 0, P, T);
    }
  }

  BoundaryStream::BoundaryStream() {
    boundary_flow_ = std::make_unique<VelocityBoundaryValue>();
    pump_ = CreatePump(PumpType::COMPRESSOR);
  }

  void BoundaryStream::Initialise(Equations& state, double step_time, BoundaryLocation location, BoundaryDirection dir) {
    direction_ = dir;
    step_time_cached_ = step_time;
    if (boundary_flow_) boundary_flow_->Initialise(step_time);
    if (pump_) pump_->BindRun(state.equation_of_state, dir == BoundaryDirection::INLET);
    if (pump_) pump_->BindGas(state.equation_of_state);
  }

  ConnectedFlowRole FlowRoleInConnection(const ConnectedStreamEnd& stream, const ConnectedStreamEnd& partner) {
    if (stream.type != BoundaryStreamType::NONE || partner.type != BoundaryStreamType::NONE)
      return ConnectedFlowRole::NONE;
    const bool sets = stream.direction != partner.direction ? stream.direction == BoundaryDirection::OUTLET
                                                            : stream.endpoint_id < partner.endpoint_id;
    return sets ? ConnectedFlowRole::SETS : ConnectedFlowRole::REPLAYS;
  }

  bool BoundaryStream::SetsConnectedFlow() const {
    IBoundaryStream* partner = connection_.partner_stream_;
    if (!partner) return false;
    return FlowRoleInConnection({BoundaryStreamType::NONE, direction_, endpoint_id_},
                                {partner->GetType(), partner->Direction(), partner->endpoint_id_}) ==
           ConnectedFlowRole::SETS;
  }

  double BoundaryStream::GetMolarFlow(const Equations& state, double time, BoundaryLocation loc) {
    double mol_flow = 0.0;
    SetPumpSuction(pump_.get(), direction_, *this, state, time, loc);

    // The inlet's pressure cap (Connection::max_pressure_ when connected,
    // BufferTankSource::max_pressure_ with a tank; 0 = none): the weight on
    // gas entering the bed at this bed-end face pressure.
    double p_max = 0.0;
    if (buffer_tank_.IsActive() && direction_ == BoundaryDirection::INLET) p_max = buffer_tank_.max_pressure_.Get();
    else if (connection_.IsConnected()) p_max = connection_.max_pressure_.Get();
    auto cap_weight = [&]() { return InflowPressureCapWeight(BedEndValue(state.pressure.var, loc), p_max); };

    if (buffer_tank_.IsActive() && direction_ == BoundaryDirection::INLET) {
      // Constant inlet flow rate: source's last-cycle total moles, scaled by
      // pct and spread over the consumer step's duration. Falls back to the
      // user-specified first-cycle assumption until the source has run.
      if (buffer_tank_.IsReady(state.Run())) {
        mol_flow = buffer_tank_.GetMolarFlow(state.Run(), step_time_cached_);
      } else {
        mol_flow = boundary_flow_->GetMolarFlow(state, time, loc);
      }
    } else if (!connection_.IsConnected() || SetsConnectedFlow()) {
      mol_flow = boundary_flow_->GetMolarFlow(state, time, loc);
    } else {
      const StreamData* partner = connection_.PartnerHistory(state.Run());
      if (partner && !partner->molar_flow_.empty()) {
        // What leaves the connected stream's bed enters this one, and what
        // flowed back into it is drawn out of this one, so the connection
        // conserves moles. The sign must be kept: taking the magnitude (as
        // the unconnected branch below does) turned a donor's backflow into
        // more inflow here and created gas.
        //
        // A partner valve stream sets its flow from the pressure difference,
        // both ways (StreamData::from_valve_), so its flow is replayed as it
        // is in both directions too.
        double into_this_bed = partner->GetOutflow(time);
        // The opt-in replay options, which give up that balance on request
        // (the partner's run is not changed):
        //  - forward only: the replay flows only in this stream's own
        //    direction (into the bed for an inlet, out of it for an outlet);
        //    the partner's flow the other way is clipped to zero;
        //  - max_pressure: gas entering the bed is scaled down as the face
        //    pressure reaches the cap (InflowPressureCapWeight).
        if (connection_.non_negative_) {
          into_this_bed = (direction_ == BoundaryDirection::INLET) ? std::max(0.0, into_this_bed)
                                                                   : std::min(0.0, into_this_bed);
        }
        if (p_max > 0.0 && into_this_bed > 0.0) into_this_bed *= cap_weight();
        return (loc == BoundaryLocation::BOTTOM) ? into_this_bed : -into_this_bed;
      } else {
        mol_flow = boundary_flow_->GetMolarFlow(state, time, loc); // First cycle uses the specified values
      }
    }

    mol_flow = std::abs(mol_flow); // We give the right sign with the logic below:
    // The cap also holds the first-cycle assumption of a connected or tank inlet.
    if (p_max > 0.0 && direction_ == BoundaryDirection::INLET) mol_flow *= cap_weight();
    if (
      direction_ == BoundaryDirection::OUTLET && loc == BoundaryLocation::TOP ||
      direction_ == BoundaryDirection::INLET && loc == BoundaryLocation::BOTTOM
    ) {
      return mol_flow;
    }
    else
      return -mol_flow;
  }

  double BoundaryStream::BedInletTemperature(const Equations& state, double time, BoundaryLocation loc) {
    const double inlet_temperature = InletTemperature(state.Run(), time);
    // No compression heating without a pump, or in an isothermal run.
    if (!pump_->use_pump_ || isothermal_temperature_) return inlet_temperature;
    // The compressor discharges at the bed-end pressure; its outlet temperature
    // is what enters the bed.
    return pump_->CalculateOutletTemperature(BedEndValue(state.pressure.var, loc), inlet_temperature);
  }

  double BoundaryStream::GetPower(const State& /*run*/, double pressure, double molar_flow, double time) {
    // Suction side is the user-specified inlet gas (as before; isothermal runs
    // use the isothermal temperature, see AssumedInletTemperature).
    return pump_->CalculatePower(pressure, molar_flow, AssumedInletTemperature(time));
  }

  bool BoundaryStream::PerformSpecificChecks(std::string& error_msg, const Fluid& fluid) {
    // The optional pump only computes the logged power here, but an invalid
    // polytropic index or efficiency would still make that power non-finite.
    if (pump_ && !pump_->PerformChecks(error_msg)) {
      error_msg += "(pump of stream '" + name_ + "') ";
      return false;
    }
    // A liquid pump reads the liquid EOS (a liquid deck refuses the gas
    // machines, UserData::LiquidChecks).
    if (pump_ && pump_->use_pump_ && pump_->GetType() == PumpType::LIQUID_PUMP && !fluid.IsLiquid()) {
      error_msg += "Stream '" + name_ + "' has a liquid pump, which is for a liquid (fluid.phase = liquid). "
                   "Use a compressor or a vacuum pump on a gas deck. ";
      return false;
    }
    return true;
  }

  // ========================================
  // Pump boundary stream
  // ========================================
  PumpBoundaryStream::PumpBoundaryStream() {
    pump_ = CreatePump(PumpType::COMPRESSOR);
    pump_->use_pump_ = true;
    power_ = CreatePumpPowerModel(PumpPowerType::CONSTANT);
    setpoint_ = std::make_unique<ConstantBoundaryValue>(kDefaultPumpSetpoint);
  }

  void PumpBoundaryStream::Initialise(Equations& state, double step_time, BoundaryLocation location,
                                      BoundaryDirection dir) {
    direction_ = dir;
    step_time_cached_ = step_time;
    // A setpoint ramp starts at the bed-end pressure, as a valve stream's
    // pressure profile does (State::step_values).
    if (setpoint_) state.Run().step_values[endpoint_id_] = RampStart{BedEndValue(state.pressure.var, location), step_time};
  }

  double PumpBoundaryStream::SetpointWeight(const State& run, double P, double time) const {
    if (!use_setpoint_ || !setpoint_) return 1.0;
    return PumpSetpointWeight(P, setpoint_->GetValue(time, run.Ramp(endpoint_id_)), proportional_band_,
                              direction_ == BoundaryDirection::OUTLET);
  }

  double PumpBoundaryStream::GetMolarFlow(const Equations& state, double time, BoundaryLocation loc) {    
    SetPumpSuction(pump_.get(), direction_, *this, state, time, loc);
    const auto& T = state.fluid_temperature.var;
    const auto& P = state.pressure.var;
    const double R = constants::kIdealGasConstant;

    int N = (int)P.size() - 1;

    double P_boundary = 0.0;
    double T_boundary = 0.0;

    if (loc == BoundaryLocation::TOP) {
      P_boundary = 0.5 * (P[N] + P[N - 1]);
      T_boundary = 0.5 * (T[N] + T[N - 1]);
    } else {
      P_boundary = 0.5 * (P[0] + P[1]);
      T_boundary = 0.5 * (T[0] + T[1]);
    }

    auto get_molar_flow = [&](){
      if (direction_ == BoundaryDirection::INLET) { // Compressor
        // Suction-side temperature: the buffer tank's once it is ready, the
        // same value GetEnthalpyFlow compresses from.
        double mol_flow = pump_->CalculateMolarFlow(P_boundary, power_->CalculatePower(PumpPowerModelParams{P_boundary}), InletTemperature(state.Run(), time));
        if (loc == BoundaryLocation::TOP)
          return -mol_flow;
        else
          return mol_flow;
      } else { // Outlet -> Vacuum pump
        double mol_flow = 0.0;
        const auto* vp = dynamic_cast<const VacuumPump*>(pump_.get());
        if (speed_ > 0.0 && vp) {
          // Speed-limited: the suction volume flow, converted at the bed end.
          mol_flow = VacuumSuctionFlow(*vp, P_boundary, vp->discharge_pressure_) * SuctionConcentration(state, loc, P_boundary, T_boundary);
        } else {
          mol_flow = pump_->CalculateMolarFlow(P_boundary, power_->CalculatePower(PumpPowerModelParams{P_boundary}), T_boundary);
        }
        mol_flow *= UltimatePressureFactor(P_boundary, ultimate_pressure_);
        if (loc == BoundaryLocation::TOP)
          return mol_flow;
        else
          return -mol_flow;
      }
    };

    // The control valve of a pressure setpoint throttles every branch below.
    const double w = SetpointWeight(state.Run(), P_boundary, time);
    if (!(w > 0.0)) return 0.0;

    if (!connection_.IsConnected()) {
      return w * get_molar_flow();
    } else { // Connected, get flow rate from another stream
      const StreamData* partner = connection_.PartnerHistory(state.Run());

      if (!partner || partner->molar_flow_.empty()) { 
        return w * get_molar_flow(); // If no data, use the user specified assumption for first cycle
      }

      // The connected stream's pressure replaces the user's suction/discharge
      // pressure for this evaluation only. It is passed as an argument rather
      // than assigned to the ExpressionParam, which would overwrite the user's
      // expression string (and the saved deck) on every residual evaluation.
      const double P_connected = partner->GetPressure(time);

      if (direction_ == BoundaryDirection::INLET) {
        if (auto* comp = dynamic_cast<Compressor*>(pump_.get())){
          // Suction side of the compressor is the connected stream, so use its
          // temperature (the same one GetEnthalpyFlow uses for this case).
          const double T_connected = isothermal_temperature_ ? *isothermal_temperature_ : partner->GetTemperature(time);
          double mol_flow = w * comp->CalculateMolarFlow(P_boundary, power_->CalculatePower(PumpPowerModelParams{P_boundary}), T_connected, P_connected);
          if (loc == BoundaryLocation::TOP)
            return -mol_flow;
          else
            return mol_flow;
        }
      } else { // Outlet
        if (auto* vp = dynamic_cast<VacuumPump*>(pump_.get())){
          // Suction side of the vacuum pump is the bed, so use the bed-side
          // temperature as the unconnected branch does.
          double mol_flow = (speed_ > 0.0)
                                ? VacuumSuctionFlow(*vp, P_boundary, P_connected) * SuctionConcentration(state, loc, P_boundary, T_boundary)
                                : vp->CalculateMolarFlow(P_boundary, power_->CalculatePower(PumpPowerModelParams{P_boundary}),
                                                         T_boundary, P_connected);
          mol_flow *= w * UltimatePressureFactor(P_boundary, ultimate_pressure_);
          if (loc == BoundaryLocation::TOP)
            return mol_flow;
          else
            return -mol_flow;
        }
      }
      // Fallback if dynamic_cast fails
      return w * get_molar_flow();
    } 
  }

  bool PumpBoundaryStream::PerformSpecificChecks(std::string& error_msg, const Fluid& /*fluid*/) {
    if (!NoReplayOptions(*this, error_msg)) return false;
    if (!pump_) {
      error_msg += "Pump is null. ";
      return false;
    }

    if (!power_) {
      error_msg += "Pump power model is null. ";
      return false;
    }

    switch (direction_) {
    case BoundaryDirection::OUTLET:
      if (pump_->GetType() != PumpType::VACUUM_PUMP) {
        error_msg += "Direction = OUTLET but Pump Type is not Vacuum Pump. ";
        return false;
      }
      break;

    case BoundaryDirection::INLET:
      if (pump_->GetType() != PumpType::COMPRESSOR) {
        error_msg += "Direction = INLET but Pump Type is not Compressor. ";
        return false;
      }
      break;

    default:
      error_msg += "Unknown boundary direction. ";
      return false;
    }

    if (!pump_->PerformChecks(error_msg)) {
      error_msg += "(pump of stream '" + name_ + "') ";
      return false;
    }

    const double speed = speed_;
    if (!std::isfinite(speed) || speed < 0.0) {
      error_msg += "Pump speed must be >= 0 m3/s (0 turns it off; got " + std::to_string(speed) +
                   ") (stream '" + name_ + "'). ";
      return false;
    }

    const double p_ult = ultimate_pressure_;
    if (!std::isfinite(p_ult) || p_ult < 0.0) {
      error_msg += "Pump ultimate pressure must be >= 0 Pa (0 turns it off; got " + std::to_string(p_ult) +
                   ") (stream '" + name_ + "'). ";
      return false;
    }

    if (use_setpoint_) {
      if (!setpoint_) {
        error_msg += "Pump pressure setpoint is null (stream '" + name_ + "'). ";
        return false;
      }
      const double band = proportional_band_;
      if (!std::isfinite(band) || band < 0.0) {
        error_msg += "Pump proportional band must be >= 0 Pa (0 uses the default; got " + std::to_string(band) +
                     ") (stream '" + name_ + "'). ";
        return false;
      }
      // The setpoint's settled value: a constant's value, a ramp's end. A
      // ramp's start is the bed-end pressure, which is positive.
      const double end = setpoint_->GetValue(std::numeric_limits<double>::max());
      if (!std::isfinite(end) || !(end > 0.0)) {
        error_msg += "Pump pressure setpoint must be > 0 Pa (got " + std::to_string(end) + ") (stream '" + name_ +
                     "'). ";
        return false;
      }
    }

    return true; // all checks passed
  }

  double PumpBoundaryStream::BedInletTemperature(const Equations& state, double time, BoundaryLocation loc) {
    const double inlet_temperature = InletTemperature(state.Run(), time);
    // No compression heating without a pump, or in an isothermal run.
    if (!pump_->use_pump_ || isothermal_temperature_) return inlet_temperature;
    const double outlet_pressure = BedEndValue(state.pressure.var, loc);
    // When connected (with logged data) the suction pressure is the connected
    // stream's pressure, consistent with GetMolarFlow.
    const StreamData* partner = connection_.PartnerHistory(state.Run());
    if (connection_.IsConnected() && partner && !partner->molar_flow_.empty()) {
      if (auto* comp = dynamic_cast<Compressor*>(pump_.get())) {
        return comp->CalculateOutletTemperature(outlet_pressure, inlet_temperature, partner->GetPressure(time));
      }
    }
    return pump_->CalculateOutletTemperature(outlet_pressure, inlet_temperature);
  }

  double PumpBoundaryStream::VacuumSuctionFlow(const VacuumPump& vp, double P1, double P2) const {
    const double q_power = vp.SuctionVolumetricFlow(P1, power_->CalculatePower(PumpPowerModelParams{P1}), P2);
    return std::max(SpeedLimitedFlow(q_power, speed_), 0.0);
  }

  double PumpBoundaryStream::VacuumDischargePressure(const State& run, const VacuumPump& vp, double time) const {
    const StreamData* partner = connection_.PartnerHistory(run);
    if (connection_.IsConnected() && partner && !partner->molar_flow_.empty())
      return partner->GetPressure(time);
    return vp.discharge_pressure_;
  }

  double PumpBoundaryStream::GetPower(const State& run, double pressure, double molar_flow, double time) {
    // The control valve of a pressure setpoint throttles the flow; the pump
    // then moves that share of its gas at the same pressures and efficiency,
    // so its power falls in proportion. (The pump's suction is taken at the
    // bed-end pressure: the pressure drop over the control valve is not
    // charged to the pump.)
    return SetpointWeight(run, pressure, time) * UnthrottledPower(run, pressure, molar_flow, time);
  }

  double PumpBoundaryStream::UnthrottledPower(const State& run, double pressure, double /*molar_flow*/, double time) const {
    const double power = power_->CalculatePower(PumpPowerModelParams{pressure});
    // A speed-limited vacuum pump moves less gas than its power would drive;
    // the shaft power scales with the suction volume flow at the same
    // pressures and efficiency, so it is the power times the delivered share
    // of the power-driven flow (W itself while the power limits the flow).
    // The ultimate-pressure factor leaves the power unchanged, as without a
    // speed.
    const auto* vp = dynamic_cast<const VacuumPump*>(pump_.get());
    if (!(speed_ > 0.0) || direction_ != BoundaryDirection::OUTLET || !vp) return power;
    const double q_power = vp->SuctionVolumetricFlow(pressure, power, VacuumDischargePressure(run, *vp, time));
    if (!(q_power > 0.0)) return power;
    return power * std::max(SpeedLimitedFlow(q_power, speed_), 0.0) / q_power;
  }

  void StreamData::Clear() {
    molar_flow_.clear();
    enthalpy_flow_.clear();
    temperature_boundary_.clear();
    pressure_boundary_.clear();
    end_cell_pressure_.clear();
    electrical_power_.clear();
    heater_duty_.clear();
    time_series_.clear();
    component_molar_flow_.clear();
    mole_fraction_boundary_.clear();
    integrals_ = EndpointIntegrals{};
  }

  void StreamData::Log(const EndpointSample& sample, double time) {
    Log(sample.molar_flow, sample.enthalpy_flow, sample.temperature, sample.pressure, sample.power, time,
        sample.component_molar_flow, sample.mole_fraction);
    LogEndCellPressure(sample.end_cell_pressure);
  }

  void StreamData::Log(
    double molar_flow, 
    double enthalpy_flow,
    double temperature_boundary, 
    double pressure_boundary, 
    double power,
    double time,
    std::unordered_map<std::string, double> component_molar_flow,
    std::unordered_map<std::string, double> mole_fraction_boundary
  ) {
    molar_flow_.emplace_back(molar_flow);
    enthalpy_flow_.emplace_back(enthalpy_flow);
    temperature_boundary_.emplace_back(temperature_boundary);
    pressure_boundary_.emplace_back(pressure_boundary);
    electrical_power_.emplace_back(power);
    time_series_.emplace_back(time);

    for (const auto& [comp, mf] : component_molar_flow) {
      component_molar_flow_[comp].emplace_back(mf);
    }

    if (mole_fraction_boundary.empty()) return;  // begin() below would dereference end()
    double sum_indep = 0.0;
    const std::string last_comp = mole_fraction_boundary.begin()->first;
    for (const auto& [comp, x] : mole_fraction_boundary) {
      if (comp == last_comp) continue; // ignore if accidentally passed
      mole_fraction_boundary_[comp].emplace_back(x);
      sum_indep += x;
    }
    double x_dep = 1.0 - sum_indep;
    mole_fraction_boundary_[last_comp].emplace_back(x_dep);
  }

  // InterpolateTimeSeries is defined once in outlet_conditions.cpp.

  double StreamData::GetMolarFlow(double time) const {
    return InterpolateTimeSeries(time_series_, molar_flow_, time);
  }

  double StreamData::GetOutflow(double time) const {
    const double axial = GetMolarFlow(time);
    return (location_ == BoundaryLocation::TOP) ? axial : -axial;
  }

  double StreamData::GetEnthalpyFlow(double time) const {
    return InterpolateTimeSeries(time_series_, enthalpy_flow_, time);
  }

  double StreamData::GetTemperature(double time) const {
    return InterpolateTimeSeries(time_series_, temperature_boundary_, time);
  }

  double StreamData::GetPressure(double time) const {
    return InterpolateTimeSeries(time_series_, pressure_boundary_, time);
  }

  double StreamData::GetEndCellPressure(double time) const {
    if (end_cell_pressure_.size() != time_series_.size()) return GetPressure(time);
    return InterpolateTimeSeries(time_series_, end_cell_pressure_, time);
  }

  double StreamData::GetComponentFlow(double time, const std::string& component) const {
    return InterpolateTimeSeries(time_series_, component_molar_flow_.at(component), time);
  }

  double StreamData::GetMoleFraction(double time, const std::string& component) const {
    // Read by connected inlets inside the IDA residual: a component the source
    // stream never logged contributes 0 rather than throwing.
    const auto it = mole_fraction_boundary_.find(component);
    if (it == mole_fraction_boundary_.end()) return 0.0;
    return InterpolateTimeSeries(time_series_, it->second, time);
  }

  double StreamData::GetAveragePurity(const std::string& component) const {
    double comp_molar_flow = std::abs(IntegrateVariableInTime(component_molar_flow_.at(component), time_series_));
    double total_molar_flow = std::abs(IntegrateVariableInTime(molar_flow_, time_series_));
    
    double purity = 0.0;
    if (total_molar_flow > 0) {
      purity = comp_molar_flow / total_molar_flow; 
    }

    return purity;
  }

} // end adsim namespace

CEREAL_REGISTER_TYPE(adsim::BoundaryStream)
CEREAL_REGISTER_TYPE(adsim::ValveBoundaryStream)
CEREAL_REGISTER_TYPE(adsim::PumpBoundaryStream)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IBoundaryStream, adsim::BoundaryStream)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IBoundaryStream, adsim::ValveBoundaryStream)
CEREAL_REGISTER_POLYMORPHIC_RELATION(adsim::IBoundaryStream, adsim::PumpBoundaryStream)
