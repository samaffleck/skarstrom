/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/solver/state.h"
#include "adsim/solver/cycle.h"

namespace adsim {

  std::vector<std::pair<CycleEndpointSummary*, CycleEndpointSummary>> WriteRunSummaries(const State& run,
                                                                                        Cycle& cycle) {
    std::vector<std::pair<CycleEndpointSummary*, CycleEndpointSummary>> saved;
    if (!run.endpoints_reset) return saved;
    for (const auto& h : cycle.Endpoints()) {
      CycleEndpointSummary* target =
          h.stream ? &h.stream->cycle_summary_ : h.pressure ? &h.pressure->cycle_summary_ : nullptr;
      if (!target) continue;
      saved.emplace_back(target, *target);
      if (const EndpointState* e = run.FindEndpoint(h.id)) {
        *target = e->summary;
      } else {
        target->Clear();
      }
    }
    return saved;
  }

}  // namespace adsim
