/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The endpoint logs and summaries of a run are in the run's State
// (solver/state.h), not on the deck's boundary objects.

#include <cstddef>

#include "adsim/solver/state.h"

namespace adsim {

  // The log of the endpoint with this ID in `run`; an empty log when the run
  // has none for it.
  inline const StreamData& RunLog(const State& run, std::size_t endpoint_id) {
    static const StreamData kNone;
    const StreamData* log = run.History(endpoint_id);
    return log ? *log : kNone;
  }

  // The summary of the endpoint with this ID in `run`; an invalid summary
  // when the run has none for it.
  inline const CycleEndpointSummary& RunSummary(const State& run, std::size_t endpoint_id) {
    static const CycleEndpointSummary kNone;
    const EndpointState* e = run.FindEndpoint(endpoint_id);
    return e ? e->summary : kNone;
  }

}  // namespace adsim
