/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// State: the values one run writes while it integrates, kept apart from the
// deck objects it reads.
//
// The solver owns one State per run (SolverData::State of CoupledSolver and
// CoupledSolverChuncked). The equations of the run reach it through
// Equations::Run(), and the equation update functions through
// RunContext::State(). Nothing here is saved with the deck: a run therefore
// leaves its deck objects without run history, and two runs of one deck do
// not share histories.
//
// What a State holds:
//   * endpoints: the logged time series (StreamData) and the cycle summary
//     (CycleEndpointSummary) of every endpoint, keyed by its endpoint ID
//     (IBoundaryStream::endpoint_id_, PressureBoundaryCondition::endpoint_id_).
//     A connected endpoint replays its partner's entry
//     (Connection::PartnerEndpointId), and a buffer-tank inlet reads its
//     source's summary (BufferTankSource::source_endpoint_id_).
//   * step_values: the start values of the pressure ramps of the steps
//     (RampStart), set when a step starts.
//   * activity and iast_psi: the per-cell degradation activities and the IAST
//     warm starts of each adsorbent.
//   * reactions: the warm starts of the reaction solves.
//   * step, step_start_time, residual_time, residual_error, profile, jacobian:
//     where the integrator is and what it measures.

#include <cstddef>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "adsim/boundary_conditions/boundary_stream.h"         // StreamData
#include "adsim/boundary_conditions/boundary_value.h"          // RampStart
#include "adsim/boundary_conditions/cycle_endpoint_summary.h"  // CycleEndpointSummary
#include "adsim/solver/solver_profile.h"

namespace adsim {

  class BandedJacobian;
  class Cycle;

  // The run data of one endpoint (flow stream or pressure boundary).
  struct EndpointState {
    // The endpoint's log of its most recent step (step-relative time).
    StreamData history;
    // The aggregates of that log (Step::UpdateCycleSummary).
    CycleEndpointSummary summary;
  };

  // Warm starts of one reaction field (Equations::reaction_fields, same
  // index), one value per cell. NaN: no warm start yet.
  struct ReactionWarmStart {
    std::vector<double> equilibrium_guess;  // Thiele: the previous equilibrium concentration
    std::vector<double> film_guess;         // external film: the previous C_A,s / C_A,b
  };

  // The ramp start values of the pressure-driven endpoints, by endpoint ID.
  using StepValues = std::map<std::size_t, RampStart>;

  class State {
  public:
    // ---- endpoints ----------------------------------------------------------
    std::map<std::size_t, EndpointState> endpoints;

    // The entry of an endpoint, created when absent (the writers: Log, the
    // summaries, a warm start).
    EndpointState& Endpoint(std::size_t endpoint_id) { return endpoints[endpoint_id]; }
    // The entry of an endpoint, or nullptr (the readers).
    const EndpointState* FindEndpoint(std::size_t endpoint_id) const {
      const auto it = endpoints.find(endpoint_id);
      return it == endpoints.end() ? nullptr : &it->second;
    }
    // The log of an endpoint, or nullptr.
    const StreamData* History(std::size_t endpoint_id) const {
      const EndpointState* e = FindEndpoint(endpoint_id);
      return e ? &e->history : nullptr;
    }

    // ---- steps -----------------------------------------------------------------
    StepValues step_values;
    // The start values of the ramp of an endpoint, or nullptr.
    const RampStart* Ramp(std::size_t endpoint_id) const {
      const auto it = step_values.find(endpoint_id);
      return it == step_values.end() ? nullptr : &it->second;
    }
    // Index of the running step in the cycle (-1 before the first step).
    int step = -1;
    // Integrator time at the start of the running cycle step [s]. The boundary
    // values and the heating medium are functions of the time relative to it.
    double step_start_time = 0.0;
    // Integrator time of the residual being evaluated [s] (set by
    // UpdateResiduals; read by the manufactured sources and the heating
    // medium).
    double residual_time = 0.0;

    // ---- adsorbents ------------------------------------------------------------
    // Per-cell degradation activity of each target ("*" or a component) of
    // each adsorbent (absolute cell index). A target without values uses the
    // adsorbent's uniform (initial) activity (AdsorptionSource::Activity).
    // Set from a CycleState (ApplyCycleState); empty for a cold run.
    std::map<std::size_t, std::map<std::string, std::vector<double>>> activity;
    // The per-cell values of one target, or nullptr when it has none.
    const std::vector<double>* CellActivity(std::size_t adsorbent, const std::string& target) const {
      const auto a = activity.find(adsorbent);
      if (a == activity.end()) return nullptr;
      const auto t = a->second.find(target);
      return t == a->second.end() || t->second.empty() ? nullptr : &t->second;
    }
    // True when an adsorbent has a per-cell activity.
    bool HasCellActivity(std::size_t adsorbent) const {
      const auto a = activity.find(adsorbent);
      if (a == activity.end()) return false;
      for (const auto& [t, v] : a->second)
        if (!v.empty()) return true;
      return false;
    }
    // The IAST warm start of each adsorbent: the reduced spreading pressure
    // of each cell's last solve. Cleared with the run's compile
    // (UserData::Initialise), so every run starts the IAST solves cold.
    std::map<std::size_t, std::vector<double>> iast_psi;
    // The reaction warm starts (Equations::reaction_fields order).
    std::vector<ReactionWarmStart> reactions;

    // ---- integrator --------------------------------------------------------------
    // Message of the first exception caught at the IDA residual boundary (see
    // UpdateResiduals) since the last TakeResidualError(); empty if none. The
    // solver appends it to its failure log.
    std::string residual_error;
    std::string TakeResidualError() { return std::exchange(residual_error, std::string{}); }

    // Wall-clock profile of the run. Collection is a run option
    // (RunOptions::profile; profile.enabled); off, every timer is a no-op.
    SolverProfile profile;

    // Jacobian builder of the live integrator, if a custom one is installed
    // (set by SolverData::Initialise, reset by SolverData::Free); nullptr
    // otherwise. The SolverData that owns this State owns the builder.
    BandedJacobian* jacobian = nullptr;

    // Forgets the endpoint histories and summaries (the start of a run).
    void ClearEndpoints() {
      endpoints.clear();
      endpoints_reset = true;
    }
    // True once a run has started on this State (ClearEndpoints): from then
    // on an endpoint without an entry has an invalid summary.
    bool endpoints_reset = false;

    // Takes the run data of `other` (endpoints, step values, step,
    // activities, IAST and reaction warm starts); the integrator's own
    // values (times, residual error, profile, Jacobian) stay. Used when
    // equations move to another State (Equations::BindState), so the data
    // follows the equations it was written with.
    void AdoptRunData(State&& other) {
      endpoints = std::move(other.endpoints);
      step_values = std::move(other.step_values);
      step = other.step;
      activity = std::move(other.activity);
      iast_psi = std::move(other.iast_psi);
      reactions = std::move(other.reactions);
    }
  };

  // TRANSITIONAL (the save after a run; a later deck-format change drops
  // the summaries from the file). Writes the run's endpoint summaries into
  // the cycle_summary_ fields of `cycle`'s endpoints, so that a save of the
  // deck after the run writes them as when the run wrote the deck: an
  // endpoint without an entry gets a cleared summary. Does nothing before a
  // run started on `run` (State::endpoints_reset false). Returns the
  // overwritten values, to restore them after the write.
  std::vector<std::pair<CycleEndpointSummary*, CycleEndpointSummary>> WriteRunSummaries(const State& run,
                                                                                        Cycle& cycle);

}  // namespace adsim
