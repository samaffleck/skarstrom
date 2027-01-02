/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Plant size: scale the simulated column to a plant (trains, vessels, bed
// volume, solid masses, footprint). Evaluated after the simulation; the
// solver does not see it.
//
// The plant has parallel, equal trains of N_bed beds. Each bed runs the
// simulated cycle, shifted in time, at the simulated superficial velocity and
// with the simulated layers and bed length, in a cylindrical vessel of
// diameter D. So every flow, volume and mass of the column scales with the
// cross-section, s = (pi D^2 / 4) / A_column:
//
//   D        = min(D_max, L / (L/D)_min)           (the limits that are set)
//   f        = net moles fed per cycle / cycle time         [mol/s], column
//   trains   = F_plant / (N_bed f s)
//   installed trains = ceil(trains), vessels = N_bed * installed trains
//   volume, masses, footprint = vessels * s * (those of the column)
//
// Assumptions: the same velocity, bed length and profiles in the vessel as in
// the column (no maldistribution, no change of the wall effects with the
// diameter), and equal flow to every train.

#include <limits>
#include <vector>

#include "adsim/solver/kpi_config.h"

namespace adsim {

  class EquationLog;
  class UserData;
  struct BoundaryLog;
  struct KPIRecord;

  // What the plant size needs of the simulated column (one bed).
  struct PlantSizeColumn {
    double feed_rate = 0.0;       // [mol/s] cycle-mean feed, all components
    double area = 0.0;            // [m2] cross-section (the larger end of a tapered bed)
    double length = 0.0;          // [m] packed bed length
    double bed_volume = 0.0;      // [m3]
    double adsorbent_mass = 0.0;  // [kg] solids that adsorb or react
    double inert_mass = 0.0;      // [kg] solids with only Inert isotherms and no reactions
  };

  struct PlantSize {
    double trains = std::numeric_limits<double>::quiet_NaN();            // [-] real
    double trains_installed = std::numeric_limits<double>::quiet_NaN();  // [-] rounded up
    double vessel_diameter = std::numeric_limits<double>::quiet_NaN();   // [m]
    double vessels = std::numeric_limits<double>::quiet_NaN();           // [-]
    double bed_volume = std::numeric_limits<double>::quiet_NaN();        // [m3]
    double adsorbent_mass = std::numeric_limits<double>::quiet_NaN();    // [kg]
    double inert_mass = std::numeric_limits<double>::quiet_NaN();        // [kg]
    double footprint = std::numeric_limits<double>::quiet_NaN();         // [m2]
  };

  // The plant for `config`. config.beds_per_train is rounded to a whole
  // number; unset, `default_beds` is used. Every field is NaN when the inputs
  // are not set or an input, the column's feed or its geometry is not
  // positive.
  PlantSize ComputePlantSize(const PlantSizeConfig& config, const PlantSizeColumn& column, int default_beds = 1);

  // The column of one logged cycle, with the feed through `feed_endpoints`
  // (already resolved against the steps; net, as the other KPIs count it). The
  // geometry and the masses are those of the logged cells; `data` only says
  // which solids are inert. Its `area` is NaN for a radial annulus, whose flow
  // area does not scale with the cross-section of the vessel.
  PlantSizeColumn PlantSizeColumnOf(const UserData& data, const EquationLog& eq_log, const BoundaryLog& b_log,
                                    int cycle, const std::vector<KPIEndpointRef>& feed_endpoints);

  // Fill the plant_* fields of the valid records of one logged cycle from
  // data.kpi_config.plant (the default of the beds per train:
  // data.cost_estimator.vessel_count). Does nothing when it is not set.
  void ApplyPlantSizeKPIs(std::vector<KPIRecord>& records, const UserData& data, const EquationLog& eq_log,
                          const BoundaryLog& b_log, int cycle);

}  // namespace adsim
