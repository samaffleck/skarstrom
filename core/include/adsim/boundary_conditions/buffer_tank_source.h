/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

#include <string>
#include <unordered_map>

#include <cereal/types/string.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

#include "adsim/boundary_conditions/cycle_endpoint_summary.h"
#include "adsim/math/expression_map.h"
#include "adsim/math/expression_param.h"
#include <cereal/details/traits.hpp>


namespace adsim {

  class Connection;
  class State;

  // Models a buffer tank between two steps: a consumer inlet pulls a
  // user-specified percentage of the source endpoint's most-recently-completed
  // total moles, distributed uniformly over the consumer step's duration, and
  // adopts the source's molar-flow-weighted average temperature and composition.
  //
  // The source's summary is run data: the run's State holds it
  // (State::endpoints[source_endpoint_id_].summary). Until the source step has
  // completed at least one run in this run (no valid summary), the consumer falls back to its user-specified "first-cycle
  // assumption" values (`temperature_`, `mole_fraction`, `boundary_flow_`).
  class BufferTankSource {
  public:
    void Activate(const std::string& source_step_name, const std::string& source_endpoint_name);
    void Deactivate();
    bool IsActive() const noexcept { return active_; }
    // The source's summary in `run`, or nullptr when the tank is inactive or
    // the source has no entry.
    const CycleEndpointSummary* Summary(const State& run) const;
    bool IsReady(const State& run) const { const CycleEndpointSummary* s = Summary(run); return s && s->is_valid; }
    bool PerformChecks(std::string& error_msg) const;

    // Consumer-side accessors. All assume IsReady(run); callers should branch
    // on IsReady(run) and fall back to direct values when it returns false.
    double GetMolarFlow(const State& run, double consumer_step_time) const;          // [mol/s]
    double GetTemperature(const State& run) const;                                 // [K]
    double GetMoleFraction(const State& run, const std::string& component) const;    // [-]

    ExpressionParam percentage_{100.0}; // 0..100, validated in PerformChecks
    // The source endpoint. The IDs (Step::id_, endpoint_id_) are the
    // reference; the names are display labels that
    // Cycle::ResolveBufferTankReferences refreshes from the IDs, so renaming
    // the source step or stream does not break the tank. A source set by name
    // only (IDs 0: an old deck, Activate, the web document) is resolved by
    // name once and gets its IDs then.
    std::string source_step_name_{};
    std::string source_endpoint_name_{};
    size_t source_step_id_ = 0;
    size_t source_endpoint_id_ = 0;

    // Pressure cap of a set-flow inlet that draws from the tank [Pa], 0 = no
    // cap: the tank's flow is scaled by InflowPressureCapWeight of the bed's
    // end-face pressure, so the face is held at the cap (within
    // InflowPressureCapBand) and the inflow drops to what that pressure
    // admits. The gas not delivered stays in the tank (nothing else draws
    // it). Not used by a valve, pump or pressure inlet.
    ExpressionParam max_pressure_{0.0};
    bool HasMaxPressure() const { return max_pressure_.Get() > 0.0 || max_pressure_.HasExpression(); }

    // A heater (or cooler) between the tank and the inlet: when on, the gas
    // reaches the inlet at the consumer's own temperature (temperature_ and
    // its profile), not at the tank's. It is upstream of the inlet's
    // compressor, valve or bed end. Off by default: the tank's temperature
    // applies and the consumer's own is only the first-cycle assumption. The
    // duty is InletHeaterDuty (solver/kpi_quadrature.h).
    bool heater_ = false;
    // The temperature [K] of the gas the heater takes in (the tank's), or 0
    // when there is no duty to count: no heater, or no tank gas yet in `run`.
    double HeaterSourceTemperature(const State& run) const {
      return active_ && heater_ && IsReady(run) ? GetTemperature(run) : 0.0;
    }

    void EvaluateExpressions(const EvalContext& ctx) {
      percentage_.Evaluate(ctx);
      max_pressure_.Evaluate(ctx);
    }

  private:
    bool active_ = false;

    friend class cereal::access;

    template <class Archive>
    void save(Archive& ar, std::uint32_t const /*version*/) const {
      ar(
        cereal::make_nvp("Active", active_),
        cereal::make_nvp("Percentage", percentage_),
        cereal::make_nvp("Source_Step_Name", source_step_name_),
        cereal::make_nvp("Source_Endpoint_Name", source_endpoint_name_),
        cereal::make_nvp("Source_Step_ID", source_step_id_),
        cereal::make_nvp("Source_Endpoint_ID", source_endpoint_id_)
      );
      // The pressure cap: written only when set (read only when present), so
      // a tank without one saves byte for byte as before (no class-version
      // bump; an older engine cannot read a deck that sets one). Binary
      // archives carry it always. The heater is in the deck file format only;
      // a binary archive (UserData::Clone) carries it.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value)
        ar(cereal::make_nvp("Max_Pressure", max_pressure_), cereal::make_nvp("Heater", heater_));
      else if (HasMaxPressure())
        ar(cereal::make_nvp("Max_Pressure", max_pressure_));
    }

    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void load(Archive& ar, std::uint32_t const version) {
      LoadFields(ar, version);
      if (version >= 3) {
        ar(
          cereal::make_nvp("Source_Step_ID", source_step_id_),
          cereal::make_nvp("Source_Endpoint_ID", source_endpoint_id_)
        );
      }
      // version < 3: IDs stay 0 and are resolved from the names on load.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("Max_Pressure", max_pressure_), cereal::make_nvp("Heater", heater_));
      } else {
        const char* next = ar.getNodeName();
        if (next && std::string(next) == "Max_Pressure") ar(cereal::make_nvp("Max_Pressure", max_pressure_));
      }
    }

    template <class Archive>
    void LoadFields(Archive& ar, std::uint32_t const version) {
      if (version < 2) {
        // v1: Percentage was a plain double.
        double pct = 100.0;
        ar(
          cereal::make_nvp("Active", active_),
          cereal::make_nvp("Percentage", pct),
          cereal::make_nvp("Source_Step_Name", source_step_name_),
          cereal::make_nvp("Source_Endpoint_Name", source_endpoint_name_)
        );
        percentage_ = pct; // ExpressionParam::operator=(double) re-stringifies
      } else {
        ar(
          cereal::make_nvp("Active", active_),
          cereal::make_nvp("Percentage", percentage_),
          cereal::make_nvp("Source_Step_Name", source_step_name_),
          cereal::make_nvp("Source_Endpoint_Name", source_endpoint_name_)
        );
      }
    }
  };

  // Stream-side inlet temperature / composition of an inlet endpoint (every
  // IBoundaryStream kind and PressureBoundaryCondition), shared by the
  // residuals and Log() so the two can never pick different sources:
  //   1. an active buffer tank: its source summary once ready, otherwise the
  //      user-specified first-cycle assumption. With the tank's heater on, the
  //      temperature is the user-specified one in every cycle;
  //   2. an interacting-step connection with logged data: the connected
  //      stream's value at `time`;
  //   3. otherwise the user-specified value (also the first-cycle assumption
  //      of a connection that has no data yet).
  // A component missing from `assumed_mole_fraction` reads as 0.
  double SelectInletTemperature(const State& run,
                                const BufferTankSource& buffer_tank,
                                const Connection& connection,
                                double assumed_temperature,
                                double time);
  double SelectInletMoleFraction(const State& run,
                                 const BufferTankSource& buffer_tank,
                                 const Connection& connection,
                                 const ExpressionMap& assumed_mole_fraction,
                                 const std::string& component,
                                 double time);

  // Canonical endpoint name used when the source is a PressureBoundaryCondition.
  // FlowBoundaryCondition streams use their stream->name_ as-is.
  inline constexpr const char* kPressureBoundaryEndpointName = "Pressure Boundary";

} // end adsim namespace

CEREAL_CLASS_VERSION(adsim::BufferTankSource, 3);
