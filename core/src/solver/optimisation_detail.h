/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Internal helpers shared by optimisation.cpp (the set-up checks) and
// optimisation_driver.cpp (the run). Not installed.

#include <limits>
#include <string>
#include <vector>

#include "adsim/simulation.h"
#include "adsim/solver/optimisation.h"
#include "adsim/solver/step_end_pressure.h"

namespace adsim::optimisation_detail {

  inline constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

  inline constexpr KPIType kStepKPIs[] = {KPIType::END_PRESSURE_BOTTOM, KPIType::END_PRESSURE_TOP,
                                          KPIType::END_PRESSURE_MIN, KPIType::END_PRESSURE_MEAN,
                                          KPIType::END_PRESSURE_MAX};

  // The per-cycle KPIs every evaluation reports for each tracked component.
  inline constexpr KPIType kRunKPIs[] = {KPIType::PURITY,           KPIType::RECOVERY,
                                         KPIType::PRODUCTIVITY_MASS, KPIType::PRODUCTIVITY_VOLUME,
                                         KPIType::ENERGY_CONSUMPTION, KPIType::PRODUCTION_RATE,
                                         KPIType::THERMAL_ENERGY,    KPIType::COOLING_DUTY,
                                         KPIType::BED_VOLUMES_TREATED, KPIType::BV10,
                                         KPIType::BV50,              KPIType::CARBON_USE_RATE,
                                         KPIType::NET_REMOVAL_EFFICIENCY, KPIType::NET_REMOVAL_RATE,
                                         KPIType::NCRC};

  inline constexpr KPIType kLifetimeKPIs[] = {KPIType::COST_PER_KG_LIFE,    KPIType::COST_PER_KG_LIFE_UNDISCOUNTED,
                                              KPIType::NET_REMOVED_KG_LIFE, KPIType::NET_REMOVAL_EFFICIENCY_LIFE,
                                              KPIType::NCRC_LIFE,           KPIType::NCRC_LIFE_UNDISCOUNTED,
                                              KPIType::PRODUCTIVITY_LIFE,   KPIType::ENERGY_PER_KG_LIFE,
                                              KPIType::THERMAL_PER_KG_LIFE, KPIType::PRODUCT_KG_LIFE,
                                              KPIType::SORBENT_USED_KG_LIFE};

  // The key of a lifetime KPI of a component in LifetimeResult::kpis:
  // "<component>.<key>", or the bare key for a KPI of the whole run (the
  // sorbent used).
  inline std::string LifetimeResultKey(const std::string& component, KPIType type) {
    const std::string key(LifetimeKPIKey(type));
    return type == KPIType::SORBENT_USED_KG_LIFE ? key : component + "." + key;
  }

  // The decision variables a lifetime run uses (not model values; see
  // CheckOptimization).
  inline constexpr const char* kReplacementIntervalPath = "cost.adsorbent_replacement_years";
  inline constexpr const char* kCapacityThresholdPath = "lifetime.capacity_threshold";

  // The KPI of a record for an optimiser KPI type; NaN when the run does not
  // report it (LCOC needs cost data the run does not use; the step and
  // lifetime types come from elsewhere).
  double KPIValue(const KPIRecord& k, KPIType type);
  // The step output of a step-end pressure record for a step KPI type.
  double StepKPIValue(const StepEndPressure& r, KPIType type);

  // A candidate's deck: the call-level variables are added as user variables
  // holding their values (first, so the settings and assignments may use
  // them), then the settings are written (PrepareDeck stops here), the
  // registry variables are set and the assignments are written. Throws
  // std::invalid_argument with the reason.
  void PrepareDeck(Simulation& sim, const std::string& deck_json, const std::vector<OptimizationVariable>& variables,
                   const std::vector<double>& x, const SimulationOptimizerSettings& settings);
  void SetUpCandidate(Simulation& sim, const std::string& deck_json,
                      const std::vector<OptimizationVariable>& variables, const std::vector<double>& x,
                      const SimulationOptimizerSettings& settings);

  // True when `text` uses the identifier `name` (a whole token).
  bool UsesName(const std::string& text, const std::string& name);

  // The search coordinate of a value (log10 with log_scale) and back.
  double ToSearch(const OptimizationVariable& v, double x);
  double FromSearch(const OptimizationVariable& v, double u);
  std::vector<double> Values(const std::vector<OptimizationVariable>& variables, const std::vector<double>& u);

}  // namespace adsim::optimisation_detail
