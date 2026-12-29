/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <string>
#include <unordered_map>

// Cereal includes
#include <cereal/types/unordered_map.hpp>
#include <cereal/types/string.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

// adsim includes
#include "adsim/objects/fluid.h"
#include "adsim/math/constants.h"
#include "adsim/math/expression_map.h"
#include "adsim/math/sorted_map_archive.h"


namespace adsim {

  class InitialConditions {
  public:
    bool PerformChecks(const Fluid& fluid, std::string& error_message) const;

	  ExpressionParam temperature{293.0};       // [K], fluid and solid temperature
	  ExpressionParam wall_temperature{293.0};  // [K]
	  ExpressionParam pressure{constants::kStandardAtmosphere};       // [Pa]
	  ExpressionParam velocity{0.0};            // [m/s]
	  // Liquid film on the inner wall at the start, per m2 of wall [mol/m2]
	  // (version 4). Used only when a component condenses on the wall
	  // (Fluid::wall_film_).
	  ExpressionParam wall_liquid_film{0.0};
	  // Liquid hold-up on the solid at the start, per m3 of bed [mol/m3]
	  // (version 5), in every packed cell. Used only when a component
	  // condenses on the solid (Fluid::holdup_).
	  ExpressionParam liquid_holdup{0.0};
	  ExpressionMap mole_fraction{}; // [mol/mol]
	  std::unordered_map<std::string, double> adsorbed_concentration{}; // [mol/kg]

    void EvaluateExpressions(const EvalContext& ctx) {
      temperature.Evaluate(ctx);
      wall_temperature.Evaluate(ctx);
      pressure.Evaluate(ctx);
      velocity.Evaluate(ctx);
      wall_liquid_film.Evaluate(ctx);
      liquid_holdup.Evaluate(ctx);
      EvaluateExpressionMap(mole_fraction, ctx);
    }

  private:
    friend class ::cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template<class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Initial_Temperature", temperature),
        cereal::make_nvp("Initial_Wall_Temperature", wall_temperature),
        cereal::make_nvp("Initial_Pressure", pressure),
        cereal::make_nvp("Initial_Velocity", velocity)
      );
      // version < 3: the mole fractions were plain numbers.
      SerializeExpressionMap(ar, "Initial_Composition", mole_fraction, version < 3);
      SerializeMap(ar, "Adsorbed_Concentration", adsorbed_concentration);
      // version < 4: no wall liquid film (the default 0 is kept).
      if (version >= 4) ar(cereal::make_nvp("Initial_Wall_Liquid_Film", wall_liquid_film));
      // version < 5: no liquid hold-up on the solid (the default 0 is kept).
      if (version >= 5) ar(cereal::make_nvp("Initial_Liquid_Holdup", liquid_holdup));
    }
  };

} // end adsim namespace

CEREAL_CLASS_VERSION(adsim::InitialConditions, 5);
