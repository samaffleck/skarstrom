/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// A line: a named source or sink outside the beds (a feed header, a product
// tank, a vacuum header, a vent) that the endpoints of a cycle can refer to by
// id (IBoundaryStream::line_id_, PressureBoundaryCondition::line_id_).
//
// The line holds the values that its endpoints share: the pressure outside
// the bed, the temperature and the composition. Cycle::ApplyLines writes them
// into each endpoint that refers to the line, so the model equations read the
// endpoint as before and an endpoint without a line is not touched. What a
// line gives to an endpoint:
//   * the composition, and the temperature (the end of a temperature ramp);
//   * the outside pressure of a valve stream (the end of a pressure ramp);
//   * the suction pressure of the pump on an inlet, the discharge pressure of
//     the pump on an outlet.
// A pressure boundary keeps its own pressure and a pump stream its own
// setpoint: they are the pressure at the bed end, not of the line.

#include <cstdint>
#include <string>

#include <cereal/cereal.hpp>
#include <cereal/types/string.hpp>

#include "adsim/math/expression_map.h"
#include "adsim/math/expression_param.h"

namespace adsim {

  enum class LineKind {
    SOURCE = 0,  // gas for inlets
    SINK,        // takes the gas of outlets
  };

  inline const char* LineKindName(LineKind kind) { return kind == LineKind::SOURCE ? "source" : "sink"; }

  struct Line {
    // Stable identity within the cycle (0 = not yet assigned, see
    // Cycle::EnsureIds). Parameter paths ("line[<id>]") and endpoints use it.
    size_t id_ = 0;
    std::string name_;
    LineKind kind_ = LineKind::SOURCE;
    ExpressionParam pressure_{1e5};        // [Pa]
    ExpressionParam temperature_{293.0};   // [K]
    // Of a sink: only a backflow that feeds another stream of the same end uses
    // the composition (FlowBoundaryCondition::Mixing).
    ExpressionMap mole_fraction_{};        // [-]

    void EvaluateExpressions(const EvalContext& ctx) {
      pressure_.Evaluate(ctx);
      temperature_.Evaluate(ctx);
      EvaluateExpressionMap(mole_fraction_, ctx);
    }

    // Binary archives only (UserData::Clone): the version 1 text archive is
    // frozen and has no lines.
    template <class Archive>
    void serialize(Archive& ar) {
      ar(cereal::make_nvp("ID", id_), cereal::make_nvp("Name", name_), cereal::make_nvp("Kind", kind_),
         cereal::make_nvp("Pressure", pressure_), cereal::make_nvp("Temperature", temperature_),
         cereal::make_nvp("Mole_Fraction", mole_fraction_));
    }
  };

} // end adsim namespace
