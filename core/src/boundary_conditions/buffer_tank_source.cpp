/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/boundary_conditions/buffer_tank_source.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/connection.h"

#include "adsim/solver/state.h"
#include <cmath>


namespace adsim {

  void BufferTankSource::Activate(const std::string& source_step_name,
                                  const std::string& source_endpoint_name) {
    active_ = true;
    source_step_name_ = source_step_name;
    source_endpoint_name_ = source_endpoint_name;
    // Named source: Cycle::ResolveBufferTankReferences fills the IDs in.
    source_step_id_ = 0;
    source_endpoint_id_ = 0;
  }

  void BufferTankSource::Deactivate() {
    active_ = false;
    max_pressure_ = 0.0;
    heater_ = false;
  }

  bool BufferTankSource::PerformChecks(std::string& error_msg) const {
    if (!active_) return true;

    const double pct = percentage_.Get();
    if (pct < 0.0 || pct > 100.0) {
      error_msg += "Buffer tank percentage must be between 0 and 100 (got "
                + std::to_string(pct) + "). ";
      return false;
    }
    if (max_pressure_.Get() < 0.0 || !std::isfinite(max_pressure_.Get())) {
      error_msg += "Buffer tank max_pressure must be a finite pressure >= 0 (0: no cap). ";
      return false;
    }
    if (source_step_name_.empty()) {
      error_msg += "Buffer tank inlet has no source step selected. ";
      return false;
    }
    if (source_endpoint_name_.empty()) {
      error_msg += "Buffer tank inlet has no source endpoint selected. ";
      return false;
    }
    return true;
  }

  const CycleEndpointSummary* BufferTankSource::Summary(const State& run) const {
    if (!active_) return nullptr;
    const EndpointState* source = run.FindEndpoint(source_endpoint_id_);
    return source ? &source->summary : nullptr;
  }

  double BufferTankSource::GetMolarFlow(const State& run, double consumer_step_time) const {
    if (!IsReady(run) || consumer_step_time <= 0.0) return 0.0;
    return (percentage_.Get() / 100.0) * Summary(run)->total_moles / consumer_step_time;
  }

  double BufferTankSource::GetTemperature(const State& run) const {
    if (!IsReady(run)) return 0.0;
    return Summary(run)->avg_temperature;
  }

  double BufferTankSource::GetMoleFraction(const State& run, const std::string& component) const {
    if (!IsReady(run)) return 0.0;
    const CycleEndpointSummary* summary = Summary(run);
    const auto it = summary->avg_mole_fraction.find(component);
    if (it == summary->avg_mole_fraction.end()) return 0.0;
    return it->second;
  }

  namespace {
    // The log of an interacting-step connection's partner once it has
    // logged data to read, else nullptr.
    const StreamData* ConnectionData(const State& run, const Connection& connection) {
      if (!connection.IsConnected()) return nullptr;
      const StreamData* partner = connection.PartnerHistory(run);
      return partner && !partner->molar_flow_.empty() ? partner : nullptr;
    }
  } // anonymous namespace

  double SelectInletTemperature(const State& run,
                                const BufferTankSource& buffer_tank,
                                const Connection& connection,
                                double assumed_temperature,
                                double time) {
    if (buffer_tank.IsActive()) {
      // The heater brings the tank's gas to the inlet's own temperature.
      if (!buffer_tank.heater_ && buffer_tank.IsReady(run)) return buffer_tank.GetTemperature(run);
    } else if (const StreamData* partner = ConnectionData(run, connection)) {
      return partner->GetTemperature(time);
    }
    return assumed_temperature; // Heated tank gas / first-cycle assumption / unconnected value
  }

  double SelectInletMoleFraction(const State& run,
                                 const BufferTankSource& buffer_tank,
                                 const Connection& connection,
                                 const ExpressionMap& assumed_mole_fraction,
                                 const std::string& component,
                                 double time) {
    if (buffer_tank.IsActive()) {
      if (buffer_tank.IsReady(run)) return buffer_tank.GetMoleFraction(run, component);
    } else if (const StreamData* partner = ConnectionData(run, connection)) {
      return partner->GetMoleFraction(time, component);
    }
    // First-cycle assumption / unconnected value
    const auto it = assumed_mole_fraction.find(component);
    return (it != assumed_mole_fraction.end()) ? it->second.Get() : 0.0;
  }

} // end adsim namespace
