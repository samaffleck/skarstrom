/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// dlib (global optimisation)
#include <dlib/global_optimization.h>

// AdSim includes
#include "adsim/solver/kpis.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"            // RunStatus, CancelPoll
#include "adsim/solver/lifetime.h"       // LifetimeOptions, LifetimeResult
#include "adsim/solver/state_cache.h"    // CycleStateCache


namespace adsim {

  // ENERGY_CONSUMPTION is the specific electrical energy (compressor and
  // vacuum-pump work per kg of net product); ELECTRICAL_ENERGY is the same
  // enumerator under its explicit name, so objectives and constraints that
  // use either mean the same KPI. New KPIs are appended at the end.
  enum class KPIType {
    PURITY,
    RECOVERY,
    PRODUCTIVITY_MASS,
    PRODUCTIVITY_VOLUME,
    ENERGY_CONSUMPTION,
    PRODUCTION_RATE,
    LCOC,
    THERMAL_ENERGY,
    COOLING_DUTY,
    // Step outputs (step_end_pressure.h): the term's product_component is a
    // step reference "step[<ID or name>]" instead of a component.
    END_PRESSURE_BOTTOM,
    END_PRESSURE_TOP,
    END_PRESSURE_MIN,
    END_PRESSURE_MEAN,
    END_PRESSURE_MAX,
    // Liquid decks (NaN on a gas deck), appended after the step outputs so
    // stored indices do not move.
    BED_VOLUMES_TREATED,
    BV10,
    BV50,
    CARBON_USE_RATE,
    // Lifetime KPIs (solver/lifetime.h, LifetimeResult::kpis): defined only
    // after a lifetime run; a single run does not report them (NaN).
    COST_PER_KG_LIFE,
    COST_PER_KG_LIFE_UNDISCOUNTED,
    // Net CO2 removal (solver/emissions.h): per-cycle KPIs of the
    // CarbonDioxide record (NaN without the emission factors the process uses).
    NET_REMOVAL_EFFICIENCY,
    NET_REMOVAL_RATE,
    NCRC,
    // Lifetime net removal (LifetimeResult::kpis): a lifetime run only.
    NET_REMOVED_KG_LIFE,
    NET_REMOVAL_EFFICIENCY_LIFE,
    NCRC_LIFE,
    NCRC_LIFE_UNDISCOUNTED,
    // Reaction KPIs (KPIRecord; NaN on a deck without reactions and on the
    // records of components the reaction KPI configuration does not name).
    CONVERSION,
    SELECTIVITY,
    REACTION_YIELD,
    SPACE_TIME_YIELD,
    PEAK_TEMPERATURE,
    // More lifetime KPIs (LifetimeResult::kpis): a lifetime run only.
    // SORBENT_USED_KG_LIFE is the same for every component.
    PRODUCTIVITY_LIFE,
    ENERGY_PER_KG_LIFE,
    THERMAL_PER_KG_LIFE,
    PRODUCT_KG_LIFE,
    SORBENT_USED_KG_LIFE,
    // Drying KPIs (KPIRecord; NaN without water in the product gas).
    PRODUCT_WATER_PPMV,
    PRODUCT_DEW_POINT,
    PRODUCT_DEW_POINT_ATM,
    DEW_POINT_MEAN,
    DEW_POINT_MEAN_ATM,
    DEW_POINT_MAX,
    DEW_POINT_MAX_ATM,
    // Plant size (KPIRecord; NaN without the plant inputs). PLANT_TRAINS is
    // the smooth one; the others but the diameter step with the rounded trains.
    PLANT_TRAINS,
    PLANT_TRAINS_INSTALLED,
    PLANT_VESSEL_DIAMETER,
    PLANT_VESSELS,
    PLANT_BED_VOLUME,
    PLANT_ADSORBENT_MASS,
    PLANT_INERT_MASS,
    PLANT_FOOTPRINT,
    // Aliases last: an enumerator after them would take the alias's value + 1.
    ELECTRICAL_ENERGY = ENERGY_CONSUMPTION
  };

  inline constexpr std::string_view kKPITypeList[] = {
    "Purity",
    "Recovery",
    "Productivity (mass)",
    "Productivity (volume)",
    "Electrical Energy",
    "Production Rate",
    "LCOC",
    "Thermal Energy",
    "Cooling Duty",
    "End Pressure (bottom)",
    "End Pressure (top)",
    "End Pressure (bed min)",
    "End Pressure (bed mean)",
    "End Pressure (bed max)",
    "Bed volumes treated",
    "Bed volumes to 10 % breakthrough",
    "Bed volumes to 50 % breakthrough",
    "Carbon use rate",
    "Lifetime cost",
    "Lifetime cost (undiscounted)",
    "Net removal efficiency",
    "Net removal rate",
    "Net CO2 removal cost",
    "Lifetime net removal",
    "Lifetime net removal efficiency",
    "Lifetime net removal cost",
    "Lifetime net removal cost (undiscounted)",
    "Conversion",
    "Selectivity",
    "Reaction yield",
    "Space-time yield",
    "Peak temperature",
    "Lifetime productivity",
    "Lifetime electrical energy",
    "Lifetime thermal energy",
    "Lifetime product",
    "Lifetime sorbent used",
    "Product water content",
    "Product dew point",
    "Product dew point (1 atm)",
    "Mean dew point",
    "Mean dew point (1 atm)",
    "Maximum dew point",
    "Maximum dew point (1 atm)",
    "Plant trains",
    "Plant trains (installed)",
    "Plant vessel diameter",
    "Plant vessels",
    "Plant bed volume",
    "Plant adsorbent mass",
    "Plant inert mass",
    "Plant footprint"
  };

  // The key of a KPI type as the KPI records and the manifests name it
  // ("purity", "energy_consumption", "cost_per_kg_life",
  // "end_pressure_bottom", ...).
  const char* KPITypeKey(KPIType type);
  // The KPI type of a key: a KPITypeKey, "electrical_energy" (the same KPI
  // as "energy_consumption") or a lifetime key with the prefix "life:"
  // ("life:cost_per_kg_life"). Throws std::invalid_argument listing the keys.
  KPIType KPITypeFromKey(std::string_view key);

  // True for the lifetime KPI types (defined only after a lifetime run).
  inline constexpr bool IsLifetimeKPIType(KPIType type) {
    return type == KPIType::COST_PER_KG_LIFE || type == KPIType::COST_PER_KG_LIFE_UNDISCOUNTED ||
           type == KPIType::NET_REMOVED_KG_LIFE || type == KPIType::NET_REMOVAL_EFFICIENCY_LIFE ||
           type == KPIType::NCRC_LIFE || type == KPIType::NCRC_LIFE_UNDISCOUNTED ||
           type == KPIType::PRODUCTIVITY_LIFE || type == KPIType::ENERGY_PER_KG_LIFE ||
           type == KPIType::THERMAL_PER_KG_LIFE || type == KPIType::PRODUCT_KG_LIFE ||
           type == KPIType::SORBENT_USED_KG_LIFE;
  }

  // The key of a lifetime KPI type in LifetimeResult::kpis ("cost_per_kg_life",
  // ...; per component "<component>.<key>", except sorbent_used_kg, which has
  // no component); empty for another type. The other keys of
  // LifetimeResult::kpis are not optimiser KPIs: replacements (a count; the
  // sorbent used gives the same information in kg), operating_years (the
  // horizon, an input), cycles (the horizon over the cycle time) and
  // mean_capacity_at_replacement (set by the replacement rule, no better
  // direction, NaN without a replacement).
  inline constexpr std::string_view LifetimeKPIKey(KPIType type) {
    switch (type) {
      case KPIType::COST_PER_KG_LIFE: return "cost_per_kg_life";
      case KPIType::COST_PER_KG_LIFE_UNDISCOUNTED: return "cost_per_kg_life_undiscounted";
      case KPIType::NET_REMOVED_KG_LIFE: return "net_removed_kg_life";
      case KPIType::NET_REMOVAL_EFFICIENCY_LIFE: return "net_removal_efficiency_life";
      case KPIType::NCRC_LIFE: return "ncrc_life";
      case KPIType::NCRC_LIFE_UNDISCOUNTED: return "ncrc_life_undiscounted";
      case KPIType::PRODUCTIVITY_LIFE: return "productivity_life";
      case KPIType::ENERGY_PER_KG_LIFE: return "energy_per_kg_life";
      case KPIType::THERMAL_PER_KG_LIFE: return "thermal_per_kg_life";
      case KPIType::PRODUCT_KG_LIFE: return "product_kg";
      case KPIType::SORBENT_USED_KG_LIFE: return "sorbent_used_kg";
      default: return {};
    }
  }

  // True for the KPI types a step reference carries (END_PRESSURE_*).
  inline constexpr bool IsStepKPIType(KPIType type) {
    return type == KPIType::END_PRESSURE_BOTTOM || type == KPIType::END_PRESSURE_TOP ||
           type == KPIType::END_PRESSURE_MIN || type == KPIType::END_PRESSURE_MEAN ||
           type == KPIType::END_PRESSURE_MAX;
  }

  static std::string GetKPITypeUnits(KPIType type) {
    switch (type) {
      case KPIType::PURITY: return "[mol/mol]";
      case KPIType::RECOVERY: return "[mol/mol]";
      case KPIType::PRODUCTIVITY_MASS: return "[kg_gas/(kg_solid·s)]";
      case KPIType::PRODUCTIVITY_VOLUME: return "[kg_gas/(m3·s)]";
      case KPIType::ENERGY_CONSUMPTION: return "[J/kg]";
      case KPIType::PRODUCTION_RATE: return "[mol/s]";
      case KPIType::LCOC: return "[£/kg]";
      case KPIType::COST_PER_KG_LIFE: return "[£/kg]";
      case KPIType::COST_PER_KG_LIFE_UNDISCOUNTED: return "[£/kg]";
      case KPIType::NET_REMOVAL_RATE: return "[kg/s]";
      case KPIType::NCRC: return "[£/kg]";
      case KPIType::NET_REMOVED_KG_LIFE: return "[kg]";
      case KPIType::NCRC_LIFE: return "[£/kg]";
      case KPIType::NCRC_LIFE_UNDISCOUNTED: return "[£/kg]";
      case KPIType::PRODUCTIVITY_LIFE: return "[kg_gas/(kg_solid·s)]";
      case KPIType::ENERGY_PER_KG_LIFE: return "[J/kg]";
      case KPIType::THERMAL_PER_KG_LIFE: return "[J/kg]";
      case KPIType::PRODUCT_KG_LIFE: return "[kg]";
      case KPIType::SORBENT_USED_KG_LIFE: return "[kg]";
      case KPIType::THERMAL_ENERGY: return "[J/kg]";
      case KPIType::COOLING_DUTY: return "[J/kg]";
      case KPIType::CARBON_USE_RATE: return "[kg/m3]";
      case KPIType::PEAK_TEMPERATURE: return "[K]";
      case KPIType::PRODUCT_WATER_PPMV: return "[ppmv]";
      case KPIType::PRODUCT_DEW_POINT:
      case KPIType::PRODUCT_DEW_POINT_ATM:
      case KPIType::DEW_POINT_MEAN:
      case KPIType::DEW_POINT_MEAN_ATM:
      case KPIType::DEW_POINT_MAX:
      case KPIType::DEW_POINT_MAX_ATM: return "[K]";
      case KPIType::PLANT_VESSEL_DIAMETER: return "[m]";
      case KPIType::PLANT_BED_VOLUME: return "[m3]";
      case KPIType::PLANT_ADSORBENT_MASS: return "[kg]";
      case KPIType::PLANT_INERT_MASS: return "[kg]";
      case KPIType::PLANT_FOOTPRINT: return "[m2]";
      case KPIType::END_PRESSURE_BOTTOM:
      case KPIType::END_PRESSURE_TOP:
      case KPIType::END_PRESSURE_MIN:
      case KPIType::END_PRESSURE_MEAN:
      case KPIType::END_PRESSURE_MAX: return "[Pa]";
      default: return "[-]";
    }
  }

  enum class ObjectiveDirection { MINIMIZE, MAXIMIZE };

  enum class ConstraintSense {
    GREATER_OR_EQUAL,  // actual >= target; penalty when actual < target
    LESS_OR_EQUAL      // actual <= target; penalty when actual > target
  };

  inline constexpr std::string_view kConstraintSenseList[] = { "≥", "≤" };

  struct ObjectiveTerm {
    std::string product_component{};  // which component's KPI this term refers to
    KPIType type{};
    double weight{1.0};
    ObjectiveDirection direction{ObjectiveDirection::MINIMIZE};
  };

  struct ConstraintTerm {
    std::string product_component{};  // which component's KPI this term refers to
    KPIType type{};
    double target{0.0};
    double penalty_scale{1.0};
    ConstraintSense sense{ConstraintSense::GREATER_OR_EQUAL};
  };

  using ObjectiveId = size_t;
  using ConstraintId = size_t;

  // KPI values nested by component then KPI type. For the cost function a
  // non-finite value (NaN/Inf) means "undefined" -- see ComputeCost.
  using PerComponentKPIValues =
    std::unordered_map<std::string, std::unordered_map<KPIType, double>>;

  // Cost reported for a candidate that cannot be scored: an objective or
  // constraint KPI is undefined (e.g. no product drawn), or the solve failed
  // (the desktop optimisation loop uses the same 1e10). Large but FINITE, so
  // dlib's MaxLIPO model stays well-conditioned, and positive so the candidate
  // is never attractive whichever way the objective is directed (the cost is
  // always minimised; a maximise term contributes -w*v). The web optimiser
  // settles the same case as double max (adsim_opt_tell).
  inline constexpr double kOptimisationPenaltyCost = 1e10;

  // ---- operating limits as constraints ---------------------------------------
  //
  // A candidate can be held to limits on how the plant runs, beside its KPIs
  // (the practical constraints of examples/perez_2019_case_study_optimise.py):
  //   fluidisation   the largest approach to fluidisation over the steps <= target [-]
  //   min_pressure   the lowest bed pressure over the steps >= target [Pa]
  //   pressure_drop  the largest bed pressure drop per metre over the steps <= target [Pa/m]
  //                  (StepOperatingSummary::max_pressure_drop_per_metre)
  //   healthy_css    the run-health checks passed and the run reached its
  //                  cyclic steady state (the measure 1, else 0, kept >= 1;
  //                  the target is not used)
  //   dew_point      the highest dew point of the product gas over the product
  //                  steps, at the line pressure <= target [K]
  //                  (StepOperatingSummary::max_product_dew_point)
  //   water_ppmv     the highest water content of the product gas over the
  //                  product steps <= target [ppmv]
  //                  (StepOperatingSummary::max_product_water_ppmv)
  // Those two check the peak. A bound on the mixed product or on the time
  // average is a constraint on the KPI (product_water_ppmv, dew_point_mean).
  // The measures are those of the last logged cycle (Simulation::
  // OperatingLimits) and of the run (RunResult::healthy, css_reached).
  enum class OptimisationLimit { FLUIDISATION, MIN_PRESSURE, PRESSURE_DROP, HEALTHY_CSS, DEW_POINT, WATER_PPMV };

  inline constexpr std::string_view kOptimisationLimitList[] = {"fluidisation", "min_pressure", "pressure_drop",
                                                                "healthy_css",  "dew_point",    "water_ppmv"};

  // The limit of a key of kOptimisationLimitList. Throws std::invalid_argument.
  OptimisationLimit OptimisationLimitFromKey(std::string_view key);

  struct LimitTerm {
    OptimisationLimit kind = OptimisationLimit::FLUIDISATION;
    double target = 0.0;         // SI units (not used for HEALTHY_CSS)
    double penalty_scale = 1.0;
  };

  // The measures of one finished run that the limits check; NaN where the run
  // does not give one (a failed run, nothing logged).
  struct LimitMeasures {
    double fluidisation = std::numeric_limits<double>::quiet_NaN();             // [-]
    double min_pressure = std::numeric_limits<double>::quiet_NaN();             // [Pa]
    double pressure_drop_per_metre = std::numeric_limits<double>::quiet_NaN();  // [Pa/m]
    double dew_point = std::numeric_limits<double>::quiet_NaN();                // [K]
    double water_ppmv = std::numeric_limits<double>::quiet_NaN();               // [ppmv]
    double healthy = std::numeric_limits<double>::quiet_NaN();  // 1: no run-health warning; 0: a warning
    double css = std::numeric_limits<double>::quiet_NaN();      // 1: the run reached CSS; 0: it did not

    // The measure a limit checks (HEALTHY_CSS: 1 when healthy and at CSS,
    // else 0; NaN when either is unknown).
    double Value(OptimisationLimit kind) const;
  };

  // The measures of a run: the largest approach to fluidisation, the lowest
  // pressure and the largest pressure drop per metre over the steps of the
  // report, and the run's health and CSS verdicts.
  LimitMeasures MeasureLimits(const OperatingLimitsReport& report, bool healthy, bool css_reached);

  // The violation the penalty multiplies: how far `value` is on the wrong
  // side of the limit's bound (0 when it holds). The pressure limits count it
  // as a fraction of |target| (of 1 for a zero target), so the penalty does
  // not depend on the unit (a run 2 kPa under a 10 kPa floor violates it by
  // 0.2), and so does water_ppmv; fluidisation, dew_point (in K) and
  // healthy_css count it as it is.
  double LimitViolation(const LimitTerm& term, double value);

  class OptimizationCostFunction {
  public:
    ObjectiveId AddObjective(const std::string& product_component, KPIType type,
                             double weight, ObjectiveDirection direction) {
      ObjectiveId id = next_objective_id_++;
      objectives_[id] = ObjectiveTerm{product_component, type, weight, direction};
      return id;
    }

    void RemoveObjective(ObjectiveId id) {
      objectives_.erase(id);
    }

    ConstraintId AddConstraint(const std::string& product_component, KPIType type,
                               double target, double penalty_scale, ConstraintSense sense) {
      ConstraintId id = next_constraint_id_++;
      constraints_[id] = ConstraintTerm{product_component, type, target, penalty_scale, sense};
      return id;
    }

    void RemoveConstraint(ConstraintId id) {
      constraints_.erase(id);
    }

    // An operating limit (penalty_scale x LimitViolation is added to the cost).
    void AddLimit(OptimisationLimit kind, double target, double penalty_scale) {
      limits_.push_back(LimitTerm{kind, target, penalty_scale});
    }
    const std::vector<LimitTerm>& GetLimits() const { return limits_; }
    void ClearLimits() { limits_.clear(); }

    // Scalar cost to MINIMISE: +w*v for a minimise objective, -w*v for a
    // maximise one, plus penalty_scale*violation per constraint. A referenced
    // KPI whose value is non-finite is undefined (kpis.h convention: the KPI
    // returns 0 with defined=false; the caller stores NaN here), and the
    // candidate gets kOptimisationPenaltyCost instead of being scored -- a
    // placeholder 0 would make e.g. "minimise energy" chase the degenerate
    // no-product region. The result is always finite.
    //
    // Each operating limit adds penalty_scale x LimitViolation of its measure
    // in `measures`; a limit whose measure is non-finite (or `measures` null)
    // makes the candidate cost kOptimisationPenaltyCost too. Without limits
    // `measures` is not read.
    double ComputeCost(const PerComponentKPIValues& kpi_by_component, const LimitMeasures* measures = nullptr) const {
      auto LookupKPI = [&](const std::string& component, KPIType type) -> const double* {
        auto cit = kpi_by_component.find(component);
        if (cit == kpi_by_component.end()) return nullptr;
        auto kit = cit->second.find(type);
        if (kit == cit->second.end()) return nullptr;
        return &kit->second;
      };

      double cost = 0.0;
      for (const auto& [id, term] : objectives_) {
        (void)id;
        const double* v = LookupKPI(term.product_component, term.type);
        if (!v) continue;
        if (!std::isfinite(*v)) return kOptimisationPenaltyCost;
        if (term.direction == ObjectiveDirection::MINIMIZE) {
          cost += term.weight * (*v);
        } else {
          cost += term.weight * (-(*v));
        }
      }
      for (const auto& [id, term] : constraints_) {
        (void)id;
        const double* v = LookupKPI(term.product_component, term.type);
        if (!v) continue;
        if (!std::isfinite(*v)) return kOptimisationPenaltyCost;
        double violation = (term.sense == ConstraintSense::GREATER_OR_EQUAL)
            ? std::max(0.0, term.target - (*v))
            : std::max(0.0, (*v) - term.target);
        cost += term.penalty_scale * violation;
      }
      for (const LimitTerm& term : limits_) {
        const double v = measures ? measures->Value(term.kind) : std::numeric_limits<double>::quiet_NaN();
        if (!std::isfinite(v)) return kOptimisationPenaltyCost;
        cost += term.penalty_scale * LimitViolation(term, v);
      }
      return std::isfinite(cost) ? cost : kOptimisationPenaltyCost;
    }

    // The objective terms' KPI values in the order the terms were added (NaN
    // for one the KPIs do not have); not signed or weighted.
    std::vector<double> ObjectiveValues(const PerComponentKPIValues& kpi_by_component) const {
      std::vector<double> out;
      for (ObjectiveId id : SortedIds(objectives_)) {
        const ObjectiveTerm& term = objectives_.at(id);
        out.push_back(Lookup(kpi_by_component, term.product_component, term.type));
      }
      return out;
    }

    // The objective terms in the order they were added.
    std::vector<ObjectiveTerm> OrderedObjectives() const {
      std::vector<ObjectiveTerm> out;
      for (ObjectiveId id : SortedIds(objectives_)) out.push_back(objectives_.at(id));
      return out;
    }

    // The summed constraint violation, each relative to its target (to 1
    // for a zero target), for a feasibility rule: 0 when every constraint
    // holds, +Inf when a constraint's KPI is undefined. Penalty scales are
    // not used. Each operating limit adds its LimitViolation (+Inf when its
    // measure is undefined).
    double Violation(const PerComponentKPIValues& kpi_by_component, const LimitMeasures* measures = nullptr) const {
      double total = 0.0;
      for (ConstraintId id : SortedIds(constraints_)) {
        const ConstraintTerm& term = constraints_.at(id);
        const double v = Lookup(kpi_by_component, term.product_component, term.type);
        if (!std::isfinite(v)) return std::numeric_limits<double>::infinity();
        const double violation = (term.sense == ConstraintSense::GREATER_OR_EQUAL) ? std::max(0.0, term.target - v)
                                                                                   : std::max(0.0, v - term.target);
        total += violation / (term.target != 0.0 ? std::abs(term.target) : 1.0);
      }
      for (const LimitTerm& term : limits_) {
        const double v = measures ? measures->Value(term.kind) : std::numeric_limits<double>::quiet_NaN();
        if (!std::isfinite(v)) return std::numeric_limits<double>::infinity();
        total += LimitViolation(term, v);
      }
      return total;
    }

    // Returns the set of distinct components referenced by any enabled term.
    std::vector<std::string> GetReferencedComponents() const {
      std::vector<std::string> out;
      auto Add = [&](const std::string& name) {
        if (std::find(out.begin(), out.end(), name) == out.end())
          out.push_back(name);
      };
      for (const auto& [id, term] : objectives_)  { (void)id; Add(term.product_component); }
      for (const auto& [id, term] : constraints_) { (void)id; Add(term.product_component); }
      return out;
    }

    const std::unordered_map<ObjectiveId, ObjectiveTerm>& GetObjectives() const {
      return objectives_;
    }

    std::unordered_map<ObjectiveId, ObjectiveTerm>& GetObjectives() {
      return objectives_;
    }

    const std::unordered_map<ConstraintId, ConstraintTerm>& GetConstraints() const {
      return constraints_;
    }

    std::unordered_map<ConstraintId, ConstraintTerm>& GetConstraints() {
      return constraints_;
    }

  private:
    template <class Map>
    static std::vector<size_t> SortedIds(const Map& map) {
      std::vector<size_t> ids;
      for (const auto& [id, term] : map) {
        (void)term;
        ids.push_back(id);
      }
      std::sort(ids.begin(), ids.end());
      return ids;
    }

    static double Lookup(const PerComponentKPIValues& kpis, const std::string& component, KPIType type) {
      auto cit = kpis.find(component);
      if (cit == kpis.end()) return std::numeric_limits<double>::quiet_NaN();
      auto kit = cit->second.find(type);
      return kit == cit->second.end() ? std::numeric_limits<double>::quiet_NaN() : kit->second;
    }

    std::unordered_map<ObjectiveId, ObjectiveTerm> objectives_{};
    std::unordered_map<ConstraintId, ConstraintTerm> constraints_{};
    std::vector<LimitTerm> limits_{};
    ObjectiveId next_objective_id_{1};
    ConstraintId next_constraint_id_{1};
  };

  // A tunable model value. value_ref / expr_param point straight into the
  // model, so an OptimizationParameter is only valid while the object it was
  // enumerated from is alive; see AvailableParameters for the lifetime rules.
  struct OptimizationParameter {
    std::string name;
    std::string category;
    std::string subcategory;
    std::string units;
    // Stable identity assigned by AvailableParameters (empty for parameters
    // built by hand). Unlike value_ref it survives model edits, so callers
    // that hold a selection across edits store keys and re-resolve them with
    // AvailableParameters::Find after re-enumerating.
    std::string key;
    double& value_ref;
    ExpressionParam* expr_param = nullptr;
    double lower_bound;
    double upper_bound;
    double default_value;  // value_ref's value when this entry was built

    // For plain doubles (user variables, mole fractions, etc.)
    OptimizationParameter(
      const std::string& name,
      double& value,
      double lower,
      double upper)
        : name(name),
          category(""),
          subcategory(""),
          units(""),
          value_ref(value),
          expr_param(nullptr),
          lower_bound(lower),
          upper_bound(upper),
          default_value(value) {}

    OptimizationParameter(
      const std::string& name,
      const std::string& category,
      const std::string& subcategory,
      const std::string& units,
      double& value,
      double lower,
      double upper)
        : name(name),
          category(category),
          subcategory(subcategory),
          units(units),
          value_ref(value),
          expr_param(nullptr),
          lower_bound(lower),
          upper_bound(upper),
          default_value(value) {}

    // For ExpressionParam-backed parameters — SetValue keeps expr_str_ in sync
    // so EvaluateAllExpressions can safely re-run without clobbering optimizer changes.
    OptimizationParameter(
      const std::string& name,
      const std::string& category,
      const std::string& subcategory,
      const std::string& units,
      ExpressionParam& param,
      double lower,
      double upper)
        : name(name),
          category(category),
          subcategory(subcategory),
          units(units),
          value_ref(param.Get()),
          expr_param(&param),
          lower_bound(lower),
          upper_bound(upper),
          default_value(param.Get()) {}

    void SetValue(double v) {
      if (expr_param) {
        *expr_param = v;  // updates both value_ and expr_str_
      } else {
        value_ref = v;
      }
    }
  };

  class OptimizationParameters {
  public:
    void Add(const std::string& name, double& value, double lower, double upper) {
      if (Contains(value)) return;
      parameters_.emplace_back(name, value, lower, upper);
    }

    void Add(
      const std::string& name,
      const std::string& category,
      const std::string& subcategory,
      const std::string& units,
      double& value,
      double lower,
      double upper
    ) {
      if (Contains(value)) return;
      parameters_.emplace_back(name, category, subcategory, units, value, lower, upper);
    }

    void Add(const OptimizationParameter& param) {
      if (Contains(param.value_ref)) return;
      parameters_.push_back(param);
    }

    bool Contains(const double& value) const {
      for (const auto& p : parameters_) {
        if (&p.value_ref == &value) return true;
      }
      return false;
    }

    size_t Size() const { return parameters_.size(); }

    OptimizationParameter& operator[](size_t i) { return parameters_[i]; }
    const OptimizationParameter& operator[](size_t i) const {
      return parameters_[i];
    }

    auto begin() { return parameters_.begin(); }
    auto end() { return parameters_.end(); }
    auto begin() const { return parameters_.begin(); }
    auto end() const { return parameters_.end(); }

  private:
    std::vector<OptimizationParameter> parameters_;
  };

  // Settings for GlobalOptimizer. n_init_samples is kept alongside
  // n_iterations so existing call sites can express the same evaluation
  // budget as before: the optimizer performs
  // (n_init_samples + n_iterations) objective evaluations in total.
  struct OptimizerSettings {
    int n_iterations = 30;
    int n_init_samples = 5;
  };

  // Derivative-free global optimizer over the selected parameters.
  // Wraps dlib::find_min_global (MaxLIPO + trust region), which targets
  // expensive black-box objectives with few evaluations. Deterministic for
  // a given objective and bounds.
  //
  // Two ways to give the objective:
  //   * over OptimizationParameters: each candidate is written into the model
  //     (OptimizationParameter::SetValue) and objective_fn() is called;
  //     CurrentPoint() holds the candidate during the call, e.g. to key a
  //     CycleStateCache (adsim/solver/state_cache.h);
  //   * over plain bounds: objective_fn(x) receives the candidate.
  class GlobalOptimizer {
  public:
    GlobalOptimizer(
      OptimizationParameters& params,
      std::function<double()> objective_fn,
      OptimizerSettings settings = {}
    ) : params_ref_(&params),
        objective_function_(std::move(objective_fn)),
        settings_(settings) {
      for (const auto& p : params) {
        lower_.push_back(p.lower_bound);
        upper_.push_back(p.upper_bound);
      }
    }

    // Throws std::invalid_argument when the bounds differ in size.
    GlobalOptimizer(
      std::vector<double> lower,
      std::vector<double> upper,
      std::function<double(const std::vector<double>&)> objective_fn,
      OptimizerSettings settings = {}
    ) : vector_objective_(std::move(objective_fn)),
        settings_(settings),
        lower_(std::move(lower)),
        upper_(std::move(upper)) {
      if (lower_.size() != upper_.size())
        throw std::invalid_argument("GlobalOptimizer: lower and upper bounds differ in size");
    }

    std::vector<double> OptimizeParameters() {
      if (params_ref_) {
        // The parameters and their bounds may have changed since construction.
        lower_.resize(params_ref_->Size());
        upper_.resize(params_ref_->Size());
        for (size_t i = 0; i < params_ref_->Size(); ++i) {
          lower_[i] = (*params_ref_)[i].lower_bound;
          upper_[i] = (*params_ref_)[i].upper_bound;
        }
      }
      const long n = static_cast<long>(lower_.size());
      dlib::matrix<double, 0, 1> lower_bound(n);
      dlib::matrix<double, 0, 1> upper_bound(n);

      for (long i = 0; i < n; ++i) {
        lower_bound(i) = lower_[static_cast<size_t>(i)];
        upper_bound(i) = upper_[static_cast<size_t>(i)];
      }

      const int max_calls =
        std::max(1, settings_.n_init_samples + settings_.n_iterations);

      auto f = [this](const dlib::matrix<double, 0, 1>& x) { return EvaluateSample(x); };
      dlib::function_evaluation result;
      if (initial_x_.empty()) {
        result = dlib::find_min_global(f, lower_bound, upper_bound,
                                       dlib::max_function_calls(static_cast<size_t>(max_calls)));
      } else {
        // dlib searches a variable whose bounds span 1000x or more (lower > 0)
        // in its logarithm; the points given to it must be in that scale too.
        std::vector<dlib::function_evaluation> initial;
        for (size_t k = 0; k < initial_x_.size(); ++k) {
          dlib::matrix<double, 0, 1> x(n);
          for (long i = 0; i < n; ++i) {
            const double v = initial_x_[k][static_cast<size_t>(i)];
            const bool log = lower_bound(i) > 0 && upper_bound(i) / lower_bound(i) >= 1000;
            x(i) = log ? std::log(v) : v;
          }
          initial.emplace_back(x, std::isfinite(initial_y_[k]) ? initial_y_[k] : kOptimisationPenaltyCost);
        }
        result = dlib::find_min_global(f, lower_bound, upper_bound,
                                       dlib::max_function_calls(static_cast<size_t>(max_calls)), dlib::FOREVER, 0.0,
                                       initial);
      }

      std::vector<double> optimal_values(static_cast<size_t>(n));
      for (long i = 0; i < n; ++i) {
        optimal_values[static_cast<size_t>(i)] = result.x(i);
      }
      best_value_ = result.y;
      return optimal_values;
    }

    // Points evaluated before the search (x in the box, the objective's
    // value): the search builds on them and may return one of them. The
    // budget (n_init_samples + n_iterations) counts only new evaluations.
    void SetInitialEvaluations(std::vector<std::vector<double>> x, std::vector<double> y) {
      if (x.size() != y.size())
        throw std::invalid_argument("GlobalOptimizer: initial points and values differ in number");
      initial_x_ = std::move(x);
      initial_y_ = std::move(y);
    }

    int GetIterationCount() const { return iteration_count_; }
    // The objective at the returned optimum, as the search evaluated it.
    double GetBestValue() const { return best_value_; }
    // The candidate being evaluated (valid during an objective call).
    const std::vector<double>& CurrentPoint() const { return current_; }
    const std::vector<double>& Lower() const { return lower_; }
    const std::vector<double>& Upper() const { return upper_; }

  private:
    double EvaluateSample(const dlib::matrix<double, 0, 1>& x) {
      iteration_count_++;

      current_.resize(static_cast<size_t>(x.size()));
      for (long i = 0; i < x.size(); ++i) current_[static_cast<size_t>(i)] = x(i);
      double cost = 0.0;
      if (params_ref_) {
        for (size_t i = 0; i < params_ref_->Size(); ++i) {
          (*params_ref_)[i].SetValue(current_[i]);
        }
        cost = objective_function_();
      } else {
        cost = vector_objective_(current_);
      }

      // dlib must only ever see finite values: settle a non-finite objective
      // (whatever its source) as the penalty cost.
      return std::isfinite(cost) ? cost : kOptimisationPenaltyCost;
    }

    OptimizationParameters* params_ref_ = nullptr;
    std::function<double()> objective_function_;
    std::function<double(const std::vector<double>&)> vector_objective_;
    OptimizerSettings settings_;
    std::vector<double> lower_;
    std::vector<double> upper_;
    std::vector<double> current_;
    std::vector<std::vector<double>> initial_x_;
    std::vector<double> initial_y_;
    double best_value_ = std::numeric_limits<double>::quiet_NaN();
    int iteration_count_ = 0;
  };

  // The search of GlobalOptimizer (dlib::find_min_global: MaxLIPO with a
  // trust region) as ask/tell, for a caller that evaluates each point itself
  // and must yield between evaluations (OptimisationRun). Given the same
  // points' costs it asks for the same points, in the same order, as
  // find_min_global with the same bounds, budget and initial evaluations:
  // a variable whose bounds span 1000x or more (lower > 0) is searched in its
  // logarithm, and the sampling effort follows the evaluation time as dlib's
  // loop does (it only changes when an evaluation is faster than proposing
  // the next point, never for a simulation).
  class GlobalSearch {
  public:
    // `max_calls` new evaluations. The initial evaluations (points in the
    // variables' own scale, with their costs; a non-finite cost counts as
    // kOptimisationPenaltyCost) are given to the search first and do not
    // count. Throws std::invalid_argument for bounds that differ in size or
    // initial points and costs that differ in number.
    GlobalSearch(const std::vector<double>& lower, const std::vector<double>& upper, int max_calls,
                 const std::vector<std::vector<double>>& initial_x = {}, const std::vector<double>& initial_y = {});
    ~GlobalSearch();
    GlobalSearch(const GlobalSearch&) = delete;
    GlobalSearch& operator=(const GlobalSearch&) = delete;

    // True when the budget is spent (Tell was called max_calls times).
    bool Done() const;
    // The next point to evaluate. Asked once per evaluation: repeated calls
    // before Tell return the same point (the first outstanding one).
    const std::vector<double>& Ask();
    // The cost of the point Ask returned (non-finite: kOptimisationPenaltyCost)
    // and how long its evaluation took [s]. After AskBatch: the costs of its
    // points, one call each, in the order it returned them.
    void Tell(double cost, double seconds);
    // How many points the search asks for next without using any cost (its
    // start: the middle of the box, then random points, until it holds
    // max(3, number of variables) evaluations), capped by the budget left;
    // 0 while a point is outstanding or once the search uses the costs.
    int IndependentPoints() const;
    // Asks for n <= IndependentPoints() points at once, to evaluate in any
    // order or at the same time and Tell in the order returned. The points
    // are those that n Ask/Tell rounds would give, so the search continues
    // exactly as it would have. Throws std::logic_error for a larger n.
    std::vector<std::vector<double>> AskBatch(int n);
    int Calls() const;
    // The best point so far and its cost (as find_min_global returns them).
    std::vector<double> BestX() const;
    double BestCost() const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };

  // ---- optimising a deck -----------------------------------------------------
  //
  // OptimizeSimulation runs the whole loop on a deck: GlobalOptimizer over
  // registry paths, one run per candidate, the cost from the candidate's KPIs
  // at its last cycle (OptimizationCostFunction). Each candidate is run on a
  // fresh copy of the deck, warm-started from the cyclic steady state of the
  // nearest candidate evaluated so far (CycleStateCache, scaled by the
  // variables' bounds); the optimum is then re-run from the deck's initial
  // conditions and that cold value is the reported one. The loop is the
  // chunked driver OptimisationRun (adsim/solver/optimisation_driver.h) run
  // to its end; each candidate is a chunked Simulation run. The
  // implementation is in core/src/solver/optimisation_driver.cpp.

  // One decision variable and its bounds (SI units).
  //
  // `path` is either a tunable registry path ("step[Feed].time",
  // "variable[t_feed]") or a bare name ("feed_per_cycle": a letter or '_',
  // then letters, digits and '_'; IsCallLevelVariable). A bare name is a
  // call-level variable: each candidate deck gets it as a user variable that
  // holds the candidate's value, and SimulationOptimizerSettings::assign writes
  // the dependent registry values as expressions of it. The deck itself is
  // not changed. log_scale searches log10 of the value (bounds > 0), for a
  // quantity that spans orders of magnitude.
  struct OptimizationVariable {
    std::string path;
    double lower = 0.0;
    double upper = 0.0;
    bool log_scale = false;
  };

  // True when `path` is a bare name (a call-level variable), not a registry path.
  bool IsCallLevelVariable(std::string_view path);

  // Lifetime objectives. When any objective or constraint of `cost` is a
  // lifetime KPI (IsLifetimeKPIType), every candidate is a lifetime run
  // (RunLifetime on the candidate's deck, with SimulationOptimizerSettings::
  // lifetime): cold at its start, with the driver's own warm starts between
  // its CSS solves, and no warm-start cache across candidates. The lifetime
  // KPIs come from LifetimeResult::kpis ("<component>.<key>"); the per-cycle
  // KPI terms of the same problem read the first epoch's CSS (the fresh
  // sorbent). Step-end pressure terms are not available then. The search's
  // value is the reported one (no cold re-run), and the optimum's
  // LifetimeResult is kept. cost.adsorbent_replacement_years (the interval
  // rule) and lifetime.capacity_threshold (the threshold rule) may then be
  // decision variables. Without lifetime terms nothing changes. The
  // operating-limit measures, run health and CSS verdict of a lifetime
  // candidate are those of its first CSS solve (the fresh sorbent, as for
  // its per-cycle KPIs; LifetimeResult::first_solve_limits).
  bool IsLifetimeOptimization(const OptimizationCostFunction& cost);

  struct OptimizationEvaluation {
    int index = 0;                // 0-based evaluation number (-1: the cold re-run)
    std::vector<double> x;        // the candidate
    double cost = kOptimisationPenaltyCost;
    // The KPIs of every component the deck's KPI configuration tracks and of
    // every referenced step (NaN: undefined): the per-cycle KPIs, the
    // lifetime KPIs of a lifetime run, and any other KPI a term references.
    PerComponentKPIValues kpis;
    // The values the assignments wrote (SimulationOptimizerSettings::assign,
    // in that order; NaN when the candidate could not be set up).
    std::vector<double> assigned;
    // The objective terms' KPI values (OptimizationCostFunction::ObjectiveValues)
    // and the relative constraint violation (::Violation; 0: feasible); NaN
    // when the run was not accepted.
    std::vector<double> objectives;
    double violation = std::numeric_limits<double>::quiet_NaN();
    RunStatus status = RunStatus::NotRun;
    std::string message;
    bool accepted = false;        // the run finished (and reached CSS when required)
    bool warm = false;            // started from a cached state
    double distance = std::numeric_limits<double>::quiet_NaN();  // scaled distance to that state
    std::string note;             // why a warm start was skipped or repeated
    bool css_reached = false;
    int cycles_run = 0;           // a lifetime run: the cycles of all its CSS solves
    double wall_time_s = 0.0;
    // The operating-limit measures of the run (MeasureLimits; NaN when the
    // run gave none), its run-health warnings, and whether the candidate is
    // feasible: accepted, with every constraint and operating limit holding
    // (violation 0).
    LimitMeasures measures;
    std::vector<RunHealthWarning> health_warnings;
    bool feasible = false;
    // Lifetime objectives (IsLifetimeOptimization): the candidate's lifetime
    // run. The optimisers keep it for the optimum (OptimizeSimulation) or the
    // front points (OptimizeSimulationFront) and release it for the other
    // evaluations once a better one is found; on_evaluation sees every one.
    // Null otherwise.
    std::shared_ptr<const LifetimeResult> lifetime;
  };

  struct SimulationOptimizerSettings {
    // GlobalOptimizer's budget: n_init_samples + n_iterations evaluations.
    int n_iterations = 30;
    int n_init_samples = 5;
    // Warm-start each candidate from the nearest cached cyclic steady state.
    bool warm_start = true;
    // Re-run the optimum from the deck's initial conditions (the reported
    // value). Off: the search's own value is reported. Not used with
    // lifetime objectives (every candidate starts cold).
    bool rerun_cold = true;
    size_t cache_capacity = CycleStateCache::kDefaultCapacity;
    // A candidate that stops at the cycle limit without reaching CSS gets the
    // penalty cost.
    bool require_css = false;
    // Overrides the deck's number of cycles for every run (0: the deck's);
    // with lifetime objectives, for every CSS solve of the lifetime run.
    int cycles = 0;
    // Lifetime objectives: the options of every candidate's lifetime run
    // (the replacement rule and integrator overrides, fixed_cycles,
    // reuse_lives, max_epochs, log_level, on_message; unset: the deck's
    // Lifetime block). progress is called after every epoch as usual;
    // `cancel` also stops the run. The deck's lifetime.* values (for example
    // lifetime.max_activity_change) are set through `settings`.
    LifetimeOptions lifetime;
    // Registry text sets applied to the deck before any run (path, text).
    std::vector<std::pair<std::string, std::string>> settings;
    // Dependent values of every candidate (path, expression): written as
    // expressions after the call-level variables are added, so they follow
    // the candidate's values. E.g. {"step[Feed].time", "feed_per_cycle /
    // velocity"} with call-level variables feed_per_cycle and velocity. The
    // expressions may use the call-level variables and the deck's user
    // variables. A path must not also be a decision variable.
    std::vector<std::pair<std::string, std::string>> assign;
    // Points evaluated first, in order (each one value per variable, in the
    // variables' units, within their bounds): a published operating point or
    // an earlier optimum. The search builds on them. They count towards the
    // budget n_init_samples + n_iterations.
    std::vector<std::vector<double>> seed_points;
    // OptimizeSimulationFront: the seed of its random weights and start design.
    std::uint64_t random_seed = 1;
    // OptimizeSimulationFront: re-run every point of the front from the deck's
    // initial conditions (one run each). Not used with lifetime objectives.
    bool rerun_front_cold = false;
    // Batched evaluation (opt-in). Some evaluations do not depend on each
    // other's results: the start of the MaxLIPO search (the seed points, then
    // the middle of the box and random points until it holds max(3, number of
    // variables) evaluations), the seed points and the Latin hypercube start
    // of OptimizeSimulationFront, and the cold re-runs of its front. With
    // parallel_batches, each such group is one batch run on `threads` threads
    // (lifetime candidates are not batched: they run one at a time). Every
    // candidate of a batch warm-starts from the cache as it was when the batch
    // began, and the batch's final states are cached after it, in evaluation
    // order: so any threads >= 1 gives bit-identical results. Off (the
    // default), each candidate warm-starts from every earlier one, as before;
    // the two modes can differ at the level of the CSS tolerance when
    // warm_start is on. WebAssembly builds without threads run a batch on the
    // calling thread. `cancel` is still only polled by the calling thread.
    bool parallel_batches = false;
    int threads = 1;  // >= 1; read only with parallel_batches
    CancelPoll cancel;
    // Called after every evaluation, and after the cold re-run (index -1).
    std::function<void(const OptimizationEvaluation&)> on_evaluation;
  };

  struct SimulationOptimizationResult {
    std::vector<double> x;          // the optimum
    // The optimum's cost: the cold re-run's when rerun_cold, else the search's.
    double cost = kOptimisationPenaltyCost;
    double search_cost = kOptimisationPenaltyCost;  // the optimum's cost as the search evaluated it
    int best_index = -1;            // the evaluation that found the optimum
    bool rerun_cold = false;        // `cold` holds the re-run
    OptimizationEvaluation cold;    // the cold re-run of the optimum
    std::vector<OptimizationEvaluation> evaluations;
    bool cancelled = false;         // stopped early by settings.cancel
    // Lifetime objectives: the optimum's lifetime run (also in
    // evaluations[best_index].lifetime); null otherwise.
    std::shared_ptr<const LifetimeResult> lifetime;
  };

  // The outcome of OptimizeSimulationFront.
  struct SimulationParetoResult {
    // The non-dominated feasible evaluations: indices into `evaluations`,
    // ordered by the first objective.
    std::vector<int> front;
    // The cold re-runs of the front points, in the order of `front`, when
    // rerun_front_cold (index -1 each).
    std::vector<OptimizationEvaluation> cold;
    bool rerun_cold = false;
    std::vector<OptimizationEvaluation> evaluations;
    std::vector<ObjectiveTerm> objectives;  // the objective terms, in the order of `objectives` values
    bool cancelled = false;
  };

  // Checks the set-up without running: the deck loads, every variable is a
  // tunable parameter or a call-level variable with finite bounds lower <
  // upper (> 0 with log_scale; no path twice), a call-level variable's name is
  // free in the deck and an assignment or setting uses it, every assignment
  // names a numeric parameter (not a decision variable, not twice) and
  // evaluates at the middle of the bounds, every cost term names a component
  // the deck's KPI configuration tracks and a KPI a run reports (not LCOC), or
  // a step of the cycle ("step[<ID or name>]") and a step KPI type
  // (END_PRESSURE_*), and there is at least one objective. With lifetime
  // objectives (IsLifetimeOptimization): no step-end pressure term,
  // cost.adsorbent_replacement_years is a decision variable only under the
  // interval rule and lifetime.capacity_threshold only under the threshold
  // rule (bounds in (0, 1)); without them, lifetime.capacity_threshold is
  // not a decision variable (it has no effect). Every operating limit has a
  // finite target (but healthy_css) and penalty. Throws
  // std::invalid_argument with the reason.
  void CheckOptimization(const std::string& deck_json, const std::vector<OptimizationVariable>& variables,
                         const OptimizationCostFunction& cost, const SimulationOptimizerSettings& settings = {});

  // Multi-objective search (ParetoSearch, adsim/solver/pareto.h: ParEGO-style
  // random Chebyshev scalarisations on the MaxLIPO / trust-region search):
  // every objective term is one objective (its weight is not used), the
  // constraints are a feasibility rule (a violated candidate is worse than
  // every feasible one; penalty scales are not used), and the result is the
  // non-dominated set of the feasible evaluations. Needs two or more
  // objectives. Warm starts, the seed points, cancellation and on_evaluation
  // work as for OptimizeSimulation; rerun_front_cold re-runs the front.
  SimulationParetoResult OptimizeSimulationFront(const std::string& deck_json,
                                                 const std::vector<OptimizationVariable>& variables,
                                                 const OptimizationCostFunction& cost,
                                                 const SimulationOptimizerSettings& settings = {});

  // Runs the optimisation (after CheckOptimization). Never throws for a failed
  // run: the candidate gets kOptimisationPenaltyCost. The deck text is not
  // changed; apply result.x to it to keep the optimum.
  SimulationOptimizationResult OptimizeSimulation(const std::string& deck_json,
                                                  const std::vector<OptimizationVariable>& variables,
                                                  const OptimizationCostFunction& cost,
                                                  const SimulationOptimizerSettings& settings = {});

  // The tunable values of a UserData, as optimiser decision variables: the
  // tunable subset of the ParameterRegistry (adsim/parameters/
  // parameter_registry.h), in registry order. Each entry's key is the
  // registry path, so a key survives renames of the step, stream, layer or
  // adsorbent it belongs to.
  //
  // Lifetime: each entry's value_ref / expr_param points into `data` as it was
  // at the last UpdateParameterList call. Structural edits (changing a BC,
  // stream, profile, isotherm or rate-model type; adding or removing steps,
  // streams, layers or user variables; loading or resetting the model) destroy
  // the referenced objects, so entries must not be dereferenced after such an
  // edit. Anything that outlives an edit (a GUI selection, bounds the user
  // typed) should be keyed by OptimizationParameter::key and re-resolved with
  // Find after calling UpdateParameterList again: Find then returns the entry
  // backed by the live object, or nullptr when the parameter no longer exists.
  class AvailableParameters {
  public:
    void UpdateParameterList(UserData& data) {
      parameters_.clear();
      ParameterRegistry registry(data);
      for (Parameter* p : registry.Tunable()) {
        const ParameterInfo& i = p->Info();
        if (ExpressionParam* e = p->ExpressionPointer()) {
          parameters_.emplace_back(i.name, i.category, i.subcategory, i.unit, *e, i.lower, i.upper);
        } else {
          parameters_.emplace_back(i.name, i.category, i.subcategory, i.unit, *p->ValuePointer(),
                                   i.lower, i.upper);
        }
        parameters_.back().key = i.path;
      }
    }

    // Look up an entry by OptimizationParameter::key; nullptr if absent.
    // The pointer is valid until the next UpdateParameterList call.
    OptimizationParameter* Find(std::string_view key) {
      for (auto& p : parameters_)
        if (p.key == key) return &p;
      return nullptr;
    }

    const OptimizationParameter* Find(std::string_view key) const {
      return const_cast<AvailableParameters*>(this)->Find(key);
    }

    // Builds an OptimizationParameters from keys, in the order given. Keys
    // that no longer resolve are skipped. Like Find, the result references the
    // model as of the last UpdateParameterList call.
    OptimizationParameters SelectByKeys(const std::vector<std::string>& keys) {
      OptimizationParameters result;
      for (const auto& key : keys) {
        if (const auto* p = Find(key)) result.Add(*p);
      }
      return result;
    }

    void Print() const {
      std::cout << "==== Available Parameters ====\n";
      for (const auto& param : parameters_) {
        std::cout << param.category << " > " << param.subcategory << " > "
                  << param.name << " [" << param.units << "]\n";
      }
    }

    size_t Size() const { return parameters_.size(); }

    const std::vector<OptimizationParameter>& GetParameters() const { return parameters_; }
    std::vector<OptimizationParameter>& GetParameters() { return parameters_; }

    const OptimizationParameter& operator[](size_t i) const {
      return parameters_[i];
    }

    OptimizationParameters SelectForOptimization(
      const std::vector<size_t>& selected_indices
    ) {
      OptimizationParameters result;
      for (size_t idx : selected_indices) {
        result.Add(parameters_[idx]);
      }
      return result;
    }

    std::vector<OptimizationParameter> FilterByCategory(
      const std::string& category
    ) const {
      std::vector<OptimizationParameter> result;
      for (const auto& p : parameters_) {
        if (p.category == category) {
          result.push_back(p);
        }
      }
      return result;
    }

    auto begin() { return parameters_.begin(); }
    auto end() { return parameters_.end(); }
    auto begin() const { return parameters_.begin(); }
    auto end() const { return parameters_.end(); }

  private:
    std::vector<OptimizationParameter> parameters_{};
  };

} // end adsim namespace
