/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <algorithm>
#include <string>
#include <unordered_map>
#include <memory>
#include <vector>

// adsim includes
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/boundary_conditions/outlet_conditions.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/boundary_conditions/cycle_endpoint_summary.h"
#include "adsim/boundary_conditions/buffer_tank_source.h"
#include "adsim/math/expression_map.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/valve.h"
#include "adsim/objects/compressor.h"


namespace adsim {

  class Equations;
  class State;

	static const char* BoundaryStreamTypeList[] = {
		"None",	// 0
		"Valve",	// 1
		"Pump"	// 2
	};

  // Component Type
	enum class BoundaryStreamType {
		NONE = 0,
		VALVE = 1,
		PUMP = 2
	};

	static const char* BoundaryDirectionList[] = {
		"Inlet",	// 0 
		"Outlet"	// 1
	};

	enum class BoundaryDirection {
		INLET = 0,
		OUTLET = 1
	};

	// Make an inlet mole-fraction map keyed exactly by the fluid's components:
	// every component gets an entry (0.0 when missing, e.g. a component added to
	// the fluid after the map was last edited) and entries for components no
	// longer in the fluid are erased. Run by the boundary checks so the residual
	// never meets a missing key.
	inline void ReconcileMoleFractionMap(ExpressionMap& mole_fraction,
	                                     const std::vector<std::string>& components) {
		for (auto it = mole_fraction.begin(); it != mole_fraction.end();) {
			if (std::find(components.begin(), components.end(), it->first) == components.end())
				it = mole_fraction.erase(it);
			else
				++it;
		}
		for (const auto& comp : components)
			mole_fraction.try_emplace(comp, 0.0);
	}

	// Pump type a boundary needs for its flow direction: an INLET pushes gas
	// into the bed (compressor), an OUTLET draws gas out of it (vacuum pump).
	inline PumpType PumpTypeForDirection(BoundaryDirection direction) {
		return direction == BoundaryDirection::INLET ? PumpType::COMPRESSOR : PumpType::VACUUM_PUMP;
	}

	// Replaces `pump` with a default pump of the type required by `direction`,
	// but only when it is null or of the wrong type. A pump that already matches
	// the direction is left untouched so its user settings (use_pump_,
	// efficiency model, polytropic index, energy model) survive. Returns true if
	// the pump was replaced.
	// A liquid pump serves both directions (it takes its side from the
	// boundary at run time, IPump::BindRun), so it is kept.
	inline bool EnsurePumpMatchesDirection(std::unique_ptr<IPump>& pump, BoundaryDirection direction) {
		const PumpType required = PumpTypeForDirection(direction);
		if (pump && (pump->GetType() == required || pump->GetType() == PumpType::LIQUID_PUMP)) return false;
		pump = CreatePump(required);
		return true;
	}

	// What one endpoint (a flow stream or a pressure boundary) carries at one
	// instant, evaluated from the bed state: the values the stream log records
	// (StreamData::Log) and the KPI quadratures integrate. molar_flow and the
	// component flows are signed along the bed axis (positive upwards);
	// temperature is the stream-side temperature, power the pump or
	// compressor power [W] (0 without one).
	struct EndpointSample {
		double molar_flow = 0.0;         // [mol/s]
		double enthalpy_flow = 0.0;      // [mol K/s] molar flow times temperature
		double temperature = 0.0;        // [K]
		double pressure = 0.0;           // [Pa] bed-end face pressure
		double power = 0.0;              // [W]
		double end_cell_pressure = 0.0;  // [Pa]
		// The heater of a buffer-tank inlet (BufferTankSource::heater_): the gas
		// temperature before and after it [K], both 0 when it has no duty (no
		// heater, no tank gas yet, an outlet, an isothermal run).
		double heater_inlet_temperature = 0.0;
		double heater_outlet_temperature = 0.0;
		std::unordered_map<std::string, double> component_molar_flow{};  // [mol/s]
		std::unordered_map<std::string, double> mole_fraction{};         // [-]
	};

	// Mixing at an outlet flow boundary with several streams
	// (FlowBoundaryCondition::Mixing). When some streams leave the bed and
	// others flow back in through the same end (a vent that back-feeds a
	// light-product draw), the gas the leaving streams carry is the mix of
	// the bed's net outflow (bed-end gas) and the inflowing streams' own gas,
	// so every component is conserved at the node. Without it, every stream
	// carried the bed-end gas and the back-fed gas became a copy of it.
	struct NodeMixing {
		bool active = false;  // false: every stream keeps the bed-end gas
		// Composition of the gas the leaving streams carry: on the face basis
		// of the component flows (BedEndFaceMoleFraction) and on the bed-end
		// basis of the logged composition (ghost and end cell average).
		std::unordered_map<std::string, double> y_face{};
		std::unordered_map<std::string, double> y_logged{};
	};

	// Time integrals of one endpoint over one step, integrated by IDAS as
	// quadrature states alongside the solution (SolverData's KPI quadratures)
	// instead of the trapezoid over the logged samples. Flows use the KPI
	// convention: "in" is gas entering the bed through the endpoint, "out" gas
	// leaving it, both >= 0 (the net flow into the bed is in - out). `valid`
	// is false when the quadratures were not integrated for the step (turned
	// off, or the step failed).
	struct EndpointIntegrals {
		bool valid = false;
		double moles_in = 0.0;                    // [mol]
		double moles_out = 0.0;                   // [mol]
		std::unordered_map<std::string, double> component_in{};   // [mol]
		std::unordered_map<std::string, double> component_out{};  // [mol]
		double energy = 0.0;                      // [J] integral of the pump / compressor power
		double abs_axial_moles = 0.0;             // [mol] integral of |molar flow|
		double temperature_weighted_moles = 0.0;  // [K mol] integral of T |molar flow|
		double heater_heat_in = 0.0;              // [J] heat a buffer-tank inlet's heater gave the gas
		double heater_heat_out = 0.0;             // [J] heat it took from the gas (>= 0; the set temperature is below the tank's)

		// Net moles entering the bed (negative when gas left).
		double NetMolesIn() const { return moles_in - moles_out; }
		double NetComponentMolesIn(const std::string& component) const {
			const auto in = component_in.find(component);
			const auto out = component_out.find(component);
			return (in == component_in.end() ? 0.0 : in->second) - (out == component_out.end() ? 0.0 : out->second);
		}
	};

	// The same summary from the endpoint's KPI quadratures (StreamData::
	// integrals_, integrated by IDAS alongside the solution) instead of the
	// trapezoid over its logged samples; `location` is the bed end the endpoint
	// sits on. Not valid when the integrals are not. Buffer-tank consumers still
	// read ComputeSummary; this is its quadrature counterpart for comparison.
	CycleEndpointSummary ComputeQuadratureSummary(const EndpointIntegrals& integrals,
	                                              BoundaryLocation location, int cycle_index);

	class StreamData {
	public:
		void Clear();
		// Appends one sample (time from the step start).
		void Log(const EndpointSample& sample, double time);
		void Log(
      double molar_flow, 
      double enthalpy_flow, 
      double temperature_boundary,
      double pressure_boundary,
      double power,
      double time,
			std::unordered_map<std::string, double> component_molar_flow,
			std::unordered_map<std::string, double> mole_fraction_boundary
    );
    double GetMolarFlow(double time) const;
    // Molar flow out of the bed the stream was logged on: positive when gas
    // left that bed, negative when it flowed back in (e.g. a valve outlet
    // whose bed fell below the downstream pressure). GetMolarFlow is signed
    // along the bed axis instead (positive upwards), so this flips it for a
    // stream at the bottom.
    double GetOutflow(double time) const;
		double GetEnthalpyFlow(double time) const;
		double GetTemperature(double time) const;
		double GetPressure(double time) const;
		// Pressure of the bed's end cell (the last packed cell at the stream's
		// bed end) at `time`; what a connected valve reads with
		// IDASettings::valve_bed_pressure_ = EndCell. Falls back to GetPressure
		// when the end cell was not logged.
		double GetEndCellPressure(double time) const;
		void LogEndCellPressure(double pressure) { end_cell_pressure_.emplace_back(pressure); }
		double GetComponentFlow(double time, const std::string& component) const;
		double GetMoleFraction(double time, const std::string& component) const;
    double GetAveragePurity(const std::string& component) const;
		
		std::vector<double> molar_flow_{};   // signed along the bed axis: positive upwards
		std::vector<double> enthalpy_flow_{};
		std::vector<double> temperature_boundary_{};
		std::vector<double> pressure_boundary_{};
		std::vector<double> end_cell_pressure_{};  // one entry per logged time (see LogEndCellPressure)
		std::vector<double> electrical_power_{};
		// Duty of a buffer-tank inlet's heater [W], positive when it heats the
		// gas: one entry per logged time, logged with the equation log
		// (EquationLog::LogState). Empty for an endpoint without a heater.
		std::vector<double> heater_duty_{};
		std::vector<double> time_series_{};
		std::unordered_map<std::string, std::vector<double>> component_molar_flow_{};
		std::unordered_map<std::string, std::vector<double>> mole_fraction_boundary_{};
		// The bed end the stream was logged at (set by IBoundaryStream::Log and PressureBoundaryCondition::Log).
		BoundaryLocation location_ = BoundaryLocation::TOP;
		// The step's quadrature integrals of this endpoint, set when the step
		// ends (not serialised; cleared with the log).
		EndpointIntegrals integrals_{};
		// True for the log of a valve stream (set by IBoundaryStream::Sample;
		// not serialised, kept by Clear). A connected valve sets its flow from its
		// own bed's pressure and its partner's logged pressure, of either sign
		// (Valve::GetMolarFlowRate). A set-flow stream connected to one must
		// replay that flow as it is, both ways: a one-sided closure on the
		// replay lets the valve draw back gas that the set-flow side never
		// gives, and the connection makes gas. The default replay has no
		// closure (BoundaryStream::GetMolarFlow), so nothing reads the flag.
		// The opt-in replay options (Connection::max_pressure_, non_negative_)
		// do give up that balance, on the user's request, for any partner.
		bool from_valve_ = false;
	};

	// The run's State of `state` (Equations::Run).
	State& StateOf(const Equations& state);

	// Mole fraction of `component` on the bed-end face at `loc`: the face
	// value the species balance convects through that face (the upwind or
	// high-order reconstruction, Equations::mole_fraction_face), so an
	// outlet's component flow n * y counts the moles the balance removes.
	// Falls back to the bed-end gas (ghost and end cell average) when the
	// face values are not set up.
	double BedEndFaceMoleFraction(const Equations& state, BoundaryLocation loc, const std::string& component);

	class IBoundaryStream {
	public:
		virtual ~IBoundaryStream() = default;
		virtual BoundaryStreamType GetType() = 0;
		virtual void Initialise(Equations& state, double step_time, BoundaryLocation location, BoundaryDirection dir) = 0;
		virtual bool PerformSpecificChecks(std::string& error_msg, const Fluid& fluid) = 0;
    // The pump or compressor power [W] at the stream's flow; `run` gives a
    // connected partner's log (the discharge pressure of a vacuum pump).
    virtual double GetPower(const State& run, double outlet_pressure, double molar_flow, double time) = 0;

    virtual double GetMolarFlow(const Equations& state,double time, BoundaryLocation loc) = 0;
    // Molar flow of one component and the enthalpy flow (molar flow times the
    // gas temperature) through this stream, with the sign of GetMolarFlow. An
    // inlet carries the stream-side composition and the temperature from
    // BedInletTemperature. At an outlet the component flow carries the gas
    // of the bed-end face as the species balance convects it
    // (BedEndFaceMoleFraction), so the KPIs count the moles the balance
    // removes; the enthalpy flow carries the bed-end gas temperature (the
    // average of the ghost and first interior cell). The same for every
    // stream kind.
    double GetComponentMolarFlow(const Equations& state, double time, BoundaryLocation loc, const std::string& component);
    double GetEnthalpyFlow(const Equations& state, double time, BoundaryLocation loc);
		virtual void EvaluateExpressions(const EvalContext& ctx) {
			temperature_.Evaluate(ctx);
			if (temperature_profile_) temperature_profile_->EvaluateExpressions(ctx);
			EvaluateExpressionMap(mole_fraction, ctx);
			buffer_tank_.EvaluateExpressions(ctx);
			connection_.EvaluateExpressions(ctx);
		}

    // Appends a sample to this endpoint's log in the run's State
    // (State::endpoints[endpoint_id_].history, through Equations::Run).
    void Log(const Equations& state, double time, BoundaryLocation location);
    // The values Log records at `time` (seconds since the step start), without
    // recording them.
    // `mix`: the outlet node's mixing (FlowBoundaryCondition::Mixing); null
    // or inactive keeps the bed-end gas for every stream.
    void Log(const Equations& state, double time, BoundaryLocation location, const NodeMixing* mix);
    EndpointSample Sample(const Equations& state, double time, BoundaryLocation location,
                          const NodeMixing* mix = nullptr);
    // The gas this stream brings in when it flows back into the bed through
    // an outlet: its own composition (the connected partner's, a buffer
    // tank's or its mole fractions; see InletMoleFraction), normalised. False
    // when that composition is all zero ("no backflow composition"): the
    // back-fed gas is then the bed-end gas, as without mixing.
    bool BackflowComposition(const State& run, double time, const std::vector<std::string>& components,
                             std::unordered_map<std::string, double>& y) const;
    bool PerformChecks(std::string& error_msg, const Fluid& fluid);
		void SetDirection(BoundaryDirection dir) { direction_ = dir; }
		// The parent boundary's direction (set by its PerformChecks and Initialise).
		BoundaryDirection Direction() const { return direction_; }

    // The user-specified inlet temperature at `time` (seconds since step
    // start): temperature_ when the profile is constant, otherwise the ramp
    // (see EvaluateInletTemperatureProfile). In an isothermal run it is the
    // isothermal temperature instead. This is the first-cycle / unconnected
    // value; InletTemperature applies the buffer-tank / connection precedence.
    double AssumedInletTemperature(double time) const {
      if (isothermal_temperature_) return *isothermal_temperature_;
      return EvaluateInletTemperatureProfile(temperature_, temperature_profile_.get(), time);
    }

    // Stream-side inlet temperature / mole fraction (buffer tank, connected
    // stream or user value; see SelectInletTemperature). Used by every stream
    // kind's flow functions and by Log so they always agree. Isothermal runs
    // bypass the selection: every stream-side gas is at the isothermal
    // temperature. `run` holds the partner's log and the tank's summary.
    double InletTemperature(const State& run, double time) const {
      if (isothermal_temperature_) return *isothermal_temperature_;
      return SelectInletTemperature(run, buffer_tank_, connection_, AssumedInletTemperature(time), time);
    }
    double InletMoleFraction(const State& run, double time, const std::string& component) const {
      return SelectInletMoleFraction(run, buffer_tank_, connection_, mole_fraction, component, time);
    }

		ExpressionMap mole_fraction{}; // Inlet mole fraction (also acts as first-cycle assumption when buffer_tank_ is active)
		std::string name_{};
		// Stable identity of this endpoint within the cycle (unique across every
		// stream and pressure boundary of every step; 0 = not yet assigned, see
		// Cycle::EnsureIds). Survives renames; KPI endpoint references, buffer-tank
		// sources and parameter paths ("endpoint[<id>]") refer to it.
		size_t endpoint_id_ = 0;
		ExpressionParam temperature_{293.0}; // Inlet temperature (also first-cycle assumption when buffer_tank_ is active)
    // Optional inlet-temperature time profile (linear / exponential ramp over
    // the step, reusing the boundary-value profile classes). nullptr — the
    // default, and what every pre-v3 archive loads as — means constant
    // temperature_. A ConstantBoundaryValue is treated the same way.
    std::unique_ptr<IBoundaryValue> temperature_profile_{};
    // Isothermal-run override (transient, never serialised): set from the
    // solver state by the parent boundary condition's Initialise.
    std::optional<double> isothermal_temperature_{};
    Connection connection_;
    // The cycle summary of this endpoint as the deck file holds it: loaded
    // and saved as it is, never read by a run. A run keeps its own summaries
    // in its State (State::endpoints[endpoint_id_].summary), and a save after
    // a run writes those (Simulation::SaveText).
    CycleEndpointSummary cycle_summary_{};
    // When active, the inlet pulls its temperature and composition from
    // another step's endpoint summary (in the run's State) rather than from temperature_ and
    // mole_fraction, for every stream kind. A direct-flow BoundaryStream also
    // takes its molar flow from the summary (instead of boundary_flow_); a
    // valve or pump keeps its pressure/power-driven flow, evaluated at the
    // tank's temperature. With the tank's heater on, the gas is at
    // temperature_ instead. Mutually exclusive with connection_.
    BufferTankSource buffer_tank_{};
    // The line (named source or sink, boundary_conditions/line.h) that gives
    // this endpoint its outside pressure, temperature and composition; 0 =
    // none, the endpoint's own values. Mutually exclusive with connection_
    // and buffer_tank_.
    size_t line_id_ = 0;

    // Last step duration seen by Initialise. Buffer-tank inlets use this to
    // turn `total_moles` from the source into a constant molar flow rate.
    double step_time_cached_ = 0.0;

  protected:
    // Temperature of the gas an INLET delivers to the bed at `time`: the
    // stream-side InletTemperature, raised by compression heating in the
    // pump-driven stream kinds (they override this).
    virtual double BedInletTemperature(const Equations& state, double time, BoundaryLocation loc) {
      (void)loc;
      return InletTemperature(StateOf(state), time);
    }

    // Set during initialisation to be equal to parent boundary condition direction
		BoundaryDirection direction_ = BoundaryDirection::OUTLET;

  private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::make_nvp("Stream_Name", name_),
				cereal::make_nvp("Boundary_Temperature", temperature_)
			);
			// version < 5: the mole fractions were plain numbers.
			SerializeExpressionMap(ar, "Boundary_Mole_Fraction", mole_fraction, version < 5);
			ar(cereal::make_nvp("Boundary_Connection", connection_));

			if (version >= 2) {
				ar(
					cereal::make_nvp("Buffer_Tank_Source", buffer_tank_),
					cereal::make_nvp("Cycle_Endpoint_Summary", cycle_summary_)
				);
			}
			if (version >= 3) {
				ar(cereal::make_nvp("Temperature_Profile", temperature_profile_));
			}
			// version < 3: temperature_profile_ stays nullptr (constant temperature_).
			if (version >= 4) {
				ar(cereal::make_nvp("Endpoint_ID", endpoint_id_));
			}
			// version < 4: endpoint_id_ stays 0 and Cycle::EnsureIds assigns it on load.
			// The line is in the deck file format only; a binary archive
			// (UserData::Clone) carries it.
			if constexpr (!cereal::traits::is_text_archive<Archive>::value) ar(cereal::make_nvp("Line_ID", line_id_));
		}
	};

  // ------------------------------------------------------
  // Boundary condition with a valve.  
  // ------------------------------------------------------
	class ValveBoundaryStream : public IBoundaryStream {
	public:
		ValveBoundaryStream();

		BoundaryStreamType GetType() override { return BoundaryStreamType::VALVE; }
		void Initialise(Equations& state, double step_time, BoundaryLocation location, BoundaryDirection dir) override;
		bool PerformSpecificChecks(std::string& error_msg, const Fluid& fluid) override;
    double GetPower(const State&, double, double, double) override { return 0.0; } // No compressor

    double GetMolarFlow(const Equations& state,double time, BoundaryLocation loc) override;
		void EvaluateExpressions(const EvalContext& ctx) override {
			IBoundaryStream::EvaluateExpressions(ctx);
			if (boundary_value_) boundary_value_->EvaluateExpressions(ctx);
			valve_.EvaluateExpressions(ctx);
		}

    std::unique_ptr<IBoundaryValue> boundary_value_; // Pressure
		Valve valve_{};
		// Check valve: when true, an unconnected valve passes gas only in its
		// own direction (out of the bed through an outlet, into the bed
		// through an inlet). The closure is smoothed over
		// Valve::kCheckValveBand; while it is shut the stream carries no flow,
		// so the end acts as a closed end for it. Ignored on a connected
		// stream: flow both ways through a connection (pressure equalisation,
		// light-product pressurisation) is expected. Off by default, which
		// keeps the plain valve law (flow of either sign).
		bool check_valve_ = false;

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::virtual_base_class<IBoundaryStream>(this),
				cereal::make_nvp("Valve", valve_),
				cereal::make_nvp("Boundary_Value", boundary_value_)
			);
			// v2: the check valve (off for older decks).
			if (version >= 2) ar(cereal::make_nvp("Check_Valve", check_valve_));
			else check_valve_ = false;
		}
	};

	// The part of a connected stream in setting the flow of its connection.
	enum class ConnectedFlowRole {
		NONE = 0,    // not a pair of set-flow streams: a pressure sets the flow
		SETS = 1,    // runs at its own flow in every cycle
		REPLAYS = 2  // replays the other stream; its own flow is the first-cycle assumption
	};

	// What the flow rule reads from one stream of a connection. `direction` is
	// the direction of the parent boundary (IBoundaryCondition::direction_, the
	// saved value). A stream's own Direction() is a copy that the boundary's
	// PerformChecks and Initialise make, so it is stale after a load or an edit.
	struct ConnectedStreamEnd {
		BoundaryStreamType type = BoundaryStreamType::NONE;
		BoundaryDirection direction = BoundaryDirection::OUTLET;
		size_t endpoint_id = 0;
	};

	// The rule for which of two connected streams sets the flow, used by the
	// solver (BoundaryStream::SetsConnectedFlow) and the deck view. Of two
	// set-flow streams the outlet sets it; if they have the same direction, the
	// one with the lower endpoint ID does. The result is the role of `stream`.
	ConnectedFlowRole FlowRoleInConnection(const ConnectedStreamEnd& stream, const ConnectedStreamEnd& partner);

	class BoundaryStream : public IBoundaryStream {
	public:
		BoundaryStream();
		BoundaryStreamType GetType() override { return BoundaryStreamType::NONE; }
		// Also binds the run's EOS and side to the pump (IPump::BindRun).
		void Initialise(Equations& state, double step_time, BoundaryLocation location, BoundaryDirection dir) override;
		bool PerformSpecificChecks(std::string& error_msg, const Fluid& fluid) override;
    double GetPower(const State& run, double outlet_pressure, double molar_flow, double time) override;

    double GetMolarFlow(const Equations& state,double time, BoundaryLocation loc) override;
    // True when this stream sets the flow of its connection: its partner is a
    // set-flow stream too, so neither end gets a flow from a pressure. The
    // outlet of such a pair then always runs at its own boundary_flow_ and
    // the inlet replays it. If both replayed, no run after the first would
    // read either flow: a warm start would keep the flow of the run its state
    // came from, and a velocity or volume flow would stay at the moles of the
    // first cycle. Of two streams with the same direction, the one with the
    // lower endpoint ID sets the flow, so the pair still conserves moles.
    // False when not connected, or when the partner is a valve, a pump or a
    // pressure boundary: this stream then replays the partner's logged flow.
    // The rule is FlowRoleInConnection, with the streams' own directions: call
    // it after the boundaries' PerformChecks or Initialise.
    bool SetsConnectedFlow() const;
		void EvaluateExpressions(const EvalContext& ctx) override {
			IBoundaryStream::EvaluateExpressions(ctx);
			if (boundary_flow_) boundary_flow_->EvaluateExpressions(ctx);
			if (pump_) pump_->EvaluateExpressions(ctx);
		}

		std::unique_ptr<IFlowBoundaryValue> boundary_flow_;
    std::unique_ptr<IPump> pump_{};

	protected:
		double BedInletTemperature(const Equations& state, double time, BoundaryLocation loc) override;

	private:
		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::virtual_base_class<IBoundaryStream>(this),
				cereal::make_nvp("Boundary_Flow", boundary_flow_),
				cereal::make_nvp("Pump", pump_)
			);
		}
	};

	class PumpBoundaryStream : public IBoundaryStream {
	public:
		PumpBoundaryStream();
		BoundaryStreamType GetType() override { return BoundaryStreamType::PUMP; }
		// Starts the setpoint profile at the bed-end pressure, as a valve
		// stream starts its pressure profile.
		void Initialise(Equations& state, double step_time, BoundaryLocation location, BoundaryDirection dir) override;
		bool PerformSpecificChecks(std::string& error_msg, const Fluid& fluid) override;
    double GetPower(const State& run, double outlet_pressure, double molar_flow, double time) override;

    double GetMolarFlow(const Equations& state,double time, BoundaryLocation loc) override;
		void EvaluateExpressions(const EvalContext& ctx) override {
			IBoundaryStream::EvaluateExpressions(ctx);
			if (power_) power_->EvaluateExpressions(ctx);
			if (pump_) pump_->EvaluateExpressions(ctx);
			ultimate_pressure_.Evaluate(ctx);
			speed_.Evaluate(ctx);
			if (setpoint_) setpoint_->EvaluateExpressions(ctx);
			proportional_band_.Evaluate(ctx);
		}

    std::unique_ptr<IPumpPowerModel> power_{};
    std::unique_ptr<IPump> pump_{};
    // Ultimate (blank-off) pressure of a vacuum pump [Pa]: the suction
    // pressure at which the pump stops delivering gas. 0 turns it off (the
    // flow follows the power alone). Used on an OUTLET (vacuum pump) only;
    // the flow is scaled by UltimatePressureFactor.
    ExpressionParam ultimate_pressure_{0.0};
    // Pumping speed of a vacuum pump [m3/s]: the largest suction volumetric
    // flow it can displace. The flow is the smaller of the flow the power
    // drives and this speed (SpeedLimitedFlow), so a pump opened at a
    // pressure ratio of about 1 is held to its speed instead of the
    // near-unbounded flow a fixed power gives there. 0 turns it off (the
    // flow follows the power alone). Used on an OUTLET (vacuum pump) only.
    ExpressionParam speed_{0.0};
    // Pressure setpoint: a control valve between the bed end and the pump
    // holds the bed-end pressure at setpoint_ (a pressure profile, as a
    // valve stream's) while the pump can move the gas that takes. The flow
    // the pump drives (power, speed and ultimate pressure as above) is
    // scaled by PumpSetpointWeight: 1 (valve fully open) while the bed is
    // at least proportional_band_ on the pump's side of the setpoint (above
    // it for a vacuum pump, below it for a compressor), 0 (valve shut) at
    // the setpoint. A pump that cannot keep up so leaves the bed on the far
    // side of the setpoint, at its full speed. Off (the pump alone sets the
    // flow) when use_setpoint_ is false, which older decks load with.
    bool use_setpoint_ = false;
    std::unique_ptr<IBoundaryValue> setpoint_{};  // [Pa]
    // Width of the controller's proportional band [Pa]. 0 uses the default
    // PumpSetpointBand: 1 % of the setpoint, at least 100 Pa.
    ExpressionParam proportional_band_{0.0};

	protected:
		double BedInletTemperature(const Equations& state, double time, BoundaryLocation loc) override;

	private:
		// The suction volumetric flow [m3/s] of the vacuum pump on an outlet at
		// the bed-end pressure P1, discharging at P2: the power-driven flow,
		// limited by speed_ when it is set. The ultimate-pressure factor is
		// not applied here.
		double VacuumSuctionFlow(const VacuumPump& vp, double P1, double P2) const;
		// The discharge pressure of the vacuum pump at `time`: the connected
		// stream's logged pressure once it has one, else the pump's own.
		double VacuumDischargePressure(const State& run, const VacuumPump& vp, double time) const;
		// The shaft power before the setpoint's throttle: the power model,
		// scaled by the delivered share when the speed limits the flow.
		double UnthrottledPower(const State& run, double pressure, double molar_flow, double time) const;

		friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::virtual_base_class<IBoundaryStream>(this),
				cereal::make_nvp("Power_Model", power_),
				cereal::make_nvp("Pump", pump_)
			);
			// Version 2 added the ultimate pressure; older decks have none (off).
			if (version >= 2) ar(cereal::make_nvp("Ultimate_Pressure", ultimate_pressure_));
			// Version 3 added the pumping speed; older decks have none (off).
			if (version >= 3) ar(cereal::make_nvp("Speed", speed_));
			// Version 4 added the pressure setpoint; older decks have none (off).
			if (version >= 4) {
				ar(cereal::make_nvp("Use_Setpoint", use_setpoint_),
				   cereal::make_nvp("Setpoint", setpoint_),
				   cereal::make_nvp("Proportional_Band", proportional_band_));
			}
			if (!setpoint_) setpoint_ = std::make_unique<ConstantBoundaryValue>(kDefaultPumpSetpoint);
		}
		// The flow weight of the pressure setpoint at bed-end pressure P and
		// `time` (1 without a setpoint).
		double SetpointWeight(const State& run, double P, double time) const;

	public:
		// The default setpoint of a new pump stream [Pa].
		static constexpr double kDefaultPumpSetpoint = 1e5;
	};

	// The proportional band of a pump's pressure setpoint p_set [Pa]: `band`
	// when it is set (> 0), else 1 % of the setpoint, at least 100 Pa.
	inline constexpr double kPumpSetpointRelativeBand = 1e-2;
	inline constexpr double kPumpSetpointMinBand = 100.0;  // [Pa]
	inline double PumpSetpointBand(double p_set, double band) {
		if (band > 0.0) return band;
		return std::max(kPumpSetpointMinBand, kPumpSetpointRelativeBand * std::abs(p_set));
	}
	// The opening of the control valve in front of a pump with a pressure
	// setpoint p_set, at the bed-end pressure P: the C1 smoothstep
	// x^2 (3 - 2 x) of x = (P - p_set) / band for a vacuum pump (outlet) and
	// x = (p_set - P) / band for a compressor (inlet), clamped to [0, 1]. It
	// is 1 at least one band from the setpoint on the pump's side and 0 at
	// the setpoint and beyond, so the bed settles inside the band while the
	// pump can keep up.
	inline double PumpSetpointWeight(double P, double p_set, double band, bool outlet) {
		const double x = (outlet ? (P - p_set) : (p_set - P)) / PumpSetpointBand(p_set, band);
		if (x >= 1.0) return 1.0;
		if (!(x > 0.0)) return 0.0;
		return x * x * (3.0 - 2.0 * x);
	}

	// Smooth minimum of a vacuum pump's power-driven suction flow q_power and
	// its pumping speed S (both m3/s): exactly min(q_power, S) when they
	// differ by at least d = kPumpSpeedBlend * S, and the C1 blend
	//   (q + S)/2 - (q - S)^2 / (4 d) - d/4
	// in between (IDA's Newton iteration needs a smooth residual). It never
	// exceeds either argument by more than round-off and is non-decreasing
	// in q_power. q_power itself when S <= 0 (no speed limit).
	inline constexpr double kPumpSpeedBlend = 0.02;
	inline double SpeedLimitedFlow(double q_power, double speed) {
		if (!(speed > 0.0)) return q_power;
		const double d = kPumpSpeedBlend * speed;
		const double diff = q_power - speed;
		if (diff >= d) return speed;
		if (diff <= -d) return q_power;
		return 0.5 * (q_power + speed) - diff * diff / (4.0 * d) - 0.25 * d;
	}

	// Weight on the inflow of a set-flow stream with a pressure cap
	// (Connection::max_pressure_ on a connected replay,
	// BufferTankSource::max_pressure_ on a buffer-tank inlet) at the bed-end
	// face pressure P: 1 for P <= p_max - band, 0 for P >= p_max, and the C1
	// smoothstep x^2 (3 - 2 x), x = (p_max - P) / band, in between, so IDA's
	// Newton iteration sees a smooth residual (like the check valve's band).
	// The inflow then falls to what the bed takes at the cap: a closed bed
	// settles inside [p_max - band, p_max]. The band is 0.1 % of the cap, at
	// least Valve::kCheckValveBand (10 Pa). 1 when p_max <= 0 (no cap).
	inline constexpr double kInflowPressureCapRelativeBand = 1e-3;
	inline constexpr double kInflowPressureCapMinBand = 10.0;  // [Pa]
	inline double InflowPressureCapBand(double p_max) {
		return std::max(kInflowPressureCapMinBand, kInflowPressureCapRelativeBand * p_max);
	}
	inline double InflowPressureCapWeight(double P, double p_max) {
		if (!(p_max > 0.0)) return 1.0;
		const double x = (p_max - P) / InflowPressureCapBand(p_max);
		if (x >= 1.0) return 1.0;
		if (!(x > 0.0)) return 0.0;
		return x * x * (3.0 - 2.0 * x);
	}

	// Factor on a vacuum pump's flow for its ultimate pressure p_ult at the
	// suction pressure P1: the rotary-pump speed law u = 1 - p_ult / P1
	// (S_eff = S (1 - p_ult / P1)), with the corner at u = 0 rounded so the
	// factor is C1 (IDA's Newton iteration needs a smooth residual):
	//   f = 0                               for u <= 0 (P1 <= p_ult)
	//   f = 2 u^2 / d - u^3 / d^2           for 0 < u < d
	//   f = u                               for u >= d
	// with d = kUltimatePressureBlend. f is non-decreasing in P1, so the bed
	// pressure approaches p_ult from above and is held there. 1 when p_ult <= 0
	// (no ultimate pressure).
	inline constexpr double kUltimatePressureBlend = 0.02;
	inline double UltimatePressureFactor(double P1, double p_ult) {
		if (!(p_ult > 0.0)) return 1.0;
		if (!(P1 > p_ult)) return 0.0;
		const double u = 1.0 - p_ult / P1;
		const double d = kUltimatePressureBlend;
		if (u >= d) return u;
		return u * u * (2.0 / d - u / (d * d));
	}

	/* Factory function */
	inline std::unique_ptr<IBoundaryStream> CreateStream(BoundaryStreamType type) {
		switch (type) {
      case BoundaryStreamType::NONE: return std::make_unique<BoundaryStream>();
      case BoundaryStreamType::VALVE: return std::make_unique<ValveBoundaryStream>();
      case BoundaryStreamType::PUMP: return std::make_unique<PumpBoundaryStream>();
      default: return nullptr;
		}
	}

} // end adsim namespace

// Class versions live next to the inline serialize templates: every
// translation unit that saves or loads a deck must see the same numbers.
CEREAL_CLASS_VERSION(adsim::IBoundaryStream, 5);
CEREAL_CLASS_VERSION(adsim::BoundaryStream, 1);
CEREAL_CLASS_VERSION(adsim::ValveBoundaryStream, 2);
CEREAL_CLASS_VERSION(adsim::PumpBoundaryStream, 4);
