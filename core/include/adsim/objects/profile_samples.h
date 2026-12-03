/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The time profile of one endpoint value, sampled over its step with the
// engine's own profile evaluation (boundary_value.h), so a front end can draw
// the profile a user edits without a copy of the profile shapes.

#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include "adsim/objects/deck_edit.h"  // ProfileTarget

namespace adsim {

  class UserData;

  struct ProfileSamples {
    bool ok = false;
    std::string message;  // why the samples could not be taken; empty when ok
    std::string kind;     // the profile kind tag ("constant", "linear", ...; KindTags(ModelFamily::Profile))
    std::string unit;     // SI unit of the values: Pa, K, or the flow kind's (m/s, m3/s, mol/s, kg/s)
    double step_time = 0.0;  // [s] the step's time; the samples cover [0, step_time]
    // The start value the samples use. For a pressure ramp (a pressure
    // boundary's pressure, a valve stream's back pressure), a run starts the
    // ramp from the bed-end pressure at the start of the step, which only a
    // run knows: the samples start from `start_pressure` when given, else from
    // the deck's initial pressure, and `start_from_bed` is true. A flow or
    // inlet-temperature ramp starts from its own start value, as in a run.
    double start_value = std::numeric_limits<double>::quiet_NaN();
    bool start_from_bed = false;
    std::vector<double> time;   // [s] from the step start, n points, equally spaced, both ends included
    std::vector<double> value;  // the profile at each time, in `unit`
  };

  // `n` (2 to 10000) samples of the profile of `target` of endpoint
  // `endpoint_id`, evaluated on a copy of the profile as a run does: a
  // pressure ramp is initialised with the start pressure and the step time,
  // a flow or temperature ramp keeps its own start value and ramp time. A
  // constant value (no profile object) gives n equal samples. The deck is not
  // changed. Not ok (message set) for an unknown endpoint, a target the
  // endpoint does not have, or n out of range.
  ProfileSamples SampleProfile(UserData& data, std::size_t endpoint_id, ProfileTarget target, int n,
                               std::optional<double> start_pressure = std::nullopt);

}  // namespace adsim
