/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The values a run writes are in adsim::State (solver/state.h). RunState is
// its former name, kept for code outside the engine.
#include "adsim/solver/state.h"

namespace adsim {
  using RunState = State;
}  // namespace adsim
