/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Which advisory warnings a run reports. None of them stops a run; a switched-
// off warning is neither logged nor listed in the operating-limit or run-health
// report.
// Saved with the deck (IDASettings, "Warnings"); registry paths
// settings.warn_<name>.

#include <cstdint>
#include <string>

#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

namespace adsim {

  struct WarningSettings {
    // Start of a run (deck_warnings.h).
    bool pressure_step_change = true;  // a constant pressure boundary far from the bed pressure
    bool wall_thickness = true;        // the wall is thinner than its pressure design requires
    // End of a run, over the last logged cycle (operating_limits.h).
    bool design_pressure = true;       // pressure above the wall's design pressure
    bool vacuum = true;                // below atmospheric without vacuum service
    bool design_temperature = true;    // wall temperature above the design temperature
    bool fluidisation = true;          // approach to fluidisation above 1
    bool channel_reynolds = true;      // channel Re above 2000 in a structured layer (laminar closures)
    bool outlet_backflow = true;       // gas flows back into the bed through an unconnected outlet
    bool connection_pressure = true;   // gas through a connection from the lower to the higher pressure (diagnostic)
    bool pump_stall = true;            // a pump stream's power is <= 0 for part of its step (it moves no gas)
    // Run health, after every cycle (run_health.h).
    bool mole_fraction_sum = true;     // MOLE_FRACTION_SUM: the gas mole fractions do not sum to 1
    bool mass_balance_stuck = true;    // MASS_BALANCE_STUCK: a cycle mole balance stays open as the run settles
    bool step_retries = true;          // STEP_RETRIES: many rejected integrator attempts in a cycle
    bool reaction_stiff = true;        // REACTION_STIFF: the step collapsed at a reacting cell
    // A component above its saturation pressure: SUPERSATURATION after every
    // cycle (run_health.h) and, at the start of a run, supersaturated inlet
    // streams and initial gas (deck_warnings.h).
    bool supersaturation = true;
    // LIQUID_HOLDUP: the liquid hold-up on the solid past what the model can
    // carry (run_health.h).
    bool liquid_holdup = true;
    // ENERGY_BALANCE: the cycle energy balance stays open as the run settles
    // (run_health.h).
    bool energy_balance = true;
    // END_PRESSURE_NOT_REACHED: a step that ends on a pressure ran to its
    // maximum time (run_health.h).
    bool end_pressure_not_reached = true;

  private:
    friend class ::cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template <class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Pressure_Step_Change", pressure_step_change),
        cereal::make_nvp("Wall_Thickness", wall_thickness),
        cereal::make_nvp("Design_Pressure", design_pressure),
        cereal::make_nvp("Vacuum", vacuum),
        cereal::make_nvp("Design_Temperature", design_temperature),
        cereal::make_nvp("Fluidisation", fluidisation)
      );
      // v1: the channel Reynolds number warning (on for older decks).
      if (version >= 1) ar(cereal::make_nvp("Channel_Reynolds", channel_reynolds));
      else channel_reynolds = true;
      // v2: the run-health warnings (on for older decks).
      if (version >= 2) {
        ar(cereal::make_nvp("Mole_Fraction_Sum", mole_fraction_sum),
           cereal::make_nvp("Mass_Balance_Stuck", mass_balance_stuck),
           cereal::make_nvp("Step_Retries", step_retries));
      } else {
        mole_fraction_sum = mass_balance_stuck = step_retries = true;
      }
      // v5 removed the HISTORY_TRUNCATED warning: the switch of a v2, v3 or
      // v4 deck is read and ignored.
      if (version >= 2 && version <= 4) {
        bool history_truncated = true;
        ar(cereal::make_nvp("History_Truncated", history_truncated));
      }
      // v3: the outlet backflow warning (on for older decks).
      if (version >= 3) ar(cereal::make_nvp("Outlet_Backflow", outlet_backflow));
      else outlet_backflow = true;
      // v4: the reaction step-collapse warning (on for older decks).
      if (version >= 4) ar(cereal::make_nvp("Reaction_Stiff", reaction_stiff));
      else reaction_stiff = true;
      // v5: the connection pressure warning (on for older decks).
      if (version >= 5) ar(cereal::make_nvp("Connection_Pressure", connection_pressure));
      else connection_pressure = true;
      // v6: the supersaturation warning (on for older decks).
      if (version >= 6) ar(cereal::make_nvp("Supersaturation", supersaturation));
      else supersaturation = true;
      // v7: the liquid hold-up warning (on for older decks).
      if (version >= 7) ar(cereal::make_nvp("Liquid_Holdup", liquid_holdup));
      else liquid_holdup = true;
      // v8: the cycle energy balance warning (on for older decks).
      if (version >= 8) ar(cereal::make_nvp("Energy_Balance", energy_balance));
      else energy_balance = true;
      // The pump stall warning: in a text (JSON) archive it is written only
      // when it is off, so decks that keep the default save unchanged and a
      // deck without the field loads it on. It stays the last field (the
      // load looks at the next node's name). Binary archives carry it always.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("Pump_Stall", pump_stall));
      } else if constexpr (Archive::is_saving::value) {
        if (!pump_stall) ar(cereal::make_nvp("Pump_Stall", pump_stall));
      } else {
        const char* next = ar.getNodeName();
        pump_stall = true;
        if (next && std::string(next) == "Pump_Stall") ar(cereal::make_nvp("Pump_Stall", pump_stall));
      }
      // The END_PRESSURE_NOT_REACHED switch, the same way: written to a text
      // archive only when it is off, after Pump_Stall, so a deck that keeps the
      // default saves unchanged.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("End_Pressure_Not_Reached", end_pressure_not_reached));
      } else if constexpr (Archive::is_saving::value) {
        if (!end_pressure_not_reached)
          ar(cereal::make_nvp("End_Pressure_Not_Reached", end_pressure_not_reached));
      } else {
        const char* next = ar.getNodeName();
        end_pressure_not_reached = true;
        if (next && std::string(next) == "End_Pressure_Not_Reached")
          ar(cereal::make_nvp("End_Pressure_Not_Reached", end_pressure_not_reached));
      }
    }
  };

} // namespace adsim

CEREAL_CLASS_VERSION(adsim::WarningSettings, 8);
