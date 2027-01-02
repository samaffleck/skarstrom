/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/optimisation.h"
#include "optimisation_detail.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <deque>
#include <limits>
#include <memory>
#include <stdexcept>

namespace adsim {

  namespace optimisation_detail {

    // The KPI of a record for an optimiser KPI type; NaN when the run does not
    // report it (LCOC needs cost data the run does not use).
    double KPIValue(const KPIRecord& k, KPIType type) {
      switch (type) {
        case KPIType::PURITY: return k.purity;
        case KPIType::RECOVERY: return k.recovery;
        case KPIType::PRODUCTIVITY_MASS: return k.productivity_mass;
        case KPIType::PRODUCTIVITY_VOLUME: return k.productivity_volume;
        case KPIType::ENERGY_CONSUMPTION: return k.energy_consumption;
        case KPIType::PRODUCTION_RATE: return k.production_rate;
        case KPIType::THERMAL_ENERGY: return k.thermal_energy;
        case KPIType::COOLING_DUTY: return k.cooling_duty;
        case KPIType::BED_VOLUMES_TREATED: return k.bed_volumes_treated;
        case KPIType::BV10: return k.bv10;
        case KPIType::BV50: return k.bv50;
        case KPIType::CARBON_USE_RATE: return k.carbon_use_rate;
        case KPIType::NET_REMOVAL_EFFICIENCY: return k.net_removal_efficiency;
        case KPIType::NET_REMOVAL_RATE: return k.net_removal_rate;
        case KPIType::NCRC: return k.ncrc;
        case KPIType::CONVERSION: return k.conversion;
        case KPIType::SELECTIVITY: return k.selectivity;
        case KPIType::REACTION_YIELD: return k.reaction_yield;
        case KPIType::SPACE_TIME_YIELD: return k.space_time_yield;
        case KPIType::PEAK_TEMPERATURE: return k.peak_temperature;
        case KPIType::PRODUCT_WATER_PPMV: return k.product_water_ppmv;
        case KPIType::PRODUCT_DEW_POINT: return k.product_dew_point;
        case KPIType::PRODUCT_DEW_POINT_ATM: return k.product_dew_point_atm;
        case KPIType::DEW_POINT_MEAN: return k.dew_point_mean;
        case KPIType::DEW_POINT_MEAN_ATM: return k.dew_point_mean_atm;
        case KPIType::DEW_POINT_MAX: return k.dew_point_max;
        case KPIType::DEW_POINT_MAX_ATM: return k.dew_point_max_atm;
        case KPIType::PLANT_TRAINS: return k.plant_trains;
        case KPIType::PLANT_TRAINS_INSTALLED: return k.plant_trains_installed;
        case KPIType::PLANT_VESSEL_DIAMETER: return k.plant_vessel_diameter;
        case KPIType::PLANT_VESSELS: return k.plant_vessels;
        case KPIType::PLANT_BED_VOLUME: return k.plant_bed_volume;
        case KPIType::PLANT_ADSORBENT_MASS: return k.plant_adsorbent_mass;
        case KPIType::PLANT_INERT_MASS: return k.plant_inert_mass;
        case KPIType::PLANT_FOOTPRINT: return k.plant_footprint;
        case KPIType::LCOC: return kNaN;
        default: return kNaN;  // the step KPI types: StepKPIValue
      }
      return kNaN;
    }

    // The step output of a step-end pressure record for a step KPI type.
    double StepKPIValue(const StepEndPressure& r, KPIType type) {
      switch (type) {
        case KPIType::END_PRESSURE_BOTTOM: return r.bottom;
        case KPIType::END_PRESSURE_TOP: return r.top;
        case KPIType::END_PRESSURE_MIN: return r.bed_min;
        case KPIType::END_PRESSURE_MEAN: return r.bed_mean;
        case KPIType::END_PRESSURE_MAX: return r.bed_max;
        default: return kNaN;
      }
    }

    // A candidate's deck: the call-level variables are added as user variables
    // holding their values (first, so the settings and assignments may use
    // them), then the settings are written, the registry variables are set
    // and the assignments are written. Throws std::invalid_argument with the reason.
    // PrepareDeck does the first two steps (the deck as CheckOptimization sees it).
    void PrepareDeck(Simulation& sim, const std::string& deck_json,
                     const std::vector<OptimizationVariable>& variables, const std::vector<double>& x,
                     const SimulationOptimizerSettings& settings) {
      try {
        sim.LoadJson(deck_json);
      } catch (const std::exception& e) {
        throw std::invalid_argument(std::string("the deck does not load: ") + e.what());
      }
      bool added = false;
      for (size_t i = 0; i < variables.size(); ++i) {
        if (!IsCallLevelVariable(variables[i].path)) continue;
        if (sim.Data().variable_registry.Contains(variables[i].path))
          throw std::invalid_argument("variable '" + variables[i].path + "' is a user variable of the deck: use variable[" +
                                      variables[i].path + "]");
        UserVariable v;
        v.name = variables[i].path;
        v.value = x[i];
        v.description = "optimiser variable";
        sim.Data().variable_registry.Add(std::move(v));
        added = true;
      }
      if (added) sim.RefreshParameters();
      for (const auto& [path, text] : settings.settings) {
        try {
          sim.SetParameterText(path, text);
        } catch (const std::exception& e) {
          throw std::invalid_argument("setting '" + path + "': " + e.what());
        }
      }
    }

    void SetUpCandidate(Simulation& sim, const std::string& deck_json,
                        const std::vector<OptimizationVariable>& variables, const std::vector<double>& x,
                        const SimulationOptimizerSettings& settings) {
      PrepareDeck(sim, deck_json, variables, x, settings);
      for (size_t i = 0; i < variables.size(); ++i) {
        if (IsCallLevelVariable(variables[i].path)) continue;
        sim.SetParameter(variables[i].path, x[i]);
      }
      // Last, so an assignment sees every candidate value even where the
      // parameter keeps the number its text evaluates to.
      for (const auto& [path, text] : settings.assign) {
        try {
          // A deck user variable takes the expression as its formula (the
          // registry writes a user variable as a number only).
          Parameter* p = sim.Parameters().Find(path);
          const std::string resolved = p ? p->Info().path : std::string();
          const std::string prefix = "variable[";
          if (resolved.rfind(prefix, 0) == 0 && resolved.back() == ']') {
            UserVariable* v =
                sim.Data().variable_registry.Find(resolved.substr(prefix.size(), resolved.size() - prefix.size() - 1));
            if (!v) throw std::invalid_argument("no such user variable");
            v->value_expr = text;
            std::string err;
            if (!sim.Data().EvaluateAllExpressions(err)) throw std::invalid_argument(err);
            sim.RefreshParameters();
          } else {
            sim.SetParameterText(path, text);
          }
        } catch (const std::exception& e) {
          throw std::invalid_argument("assignment '" + path + "': " + e.what());
        }
      }
    }

    // True when `text` uses the identifier `name` (a whole token, not a part
    // of a longer name or of a registry path in brackets).
    bool UsesName(const std::string& text, const std::string& name) {
      auto ident = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; };
      size_t i = 0;
      while (i < text.size()) {
        if (!ident(text[i])) {
          ++i;
          continue;
        }
        size_t j = i;
        while (j < text.size() && ident(text[j])) ++j;
        if (text.compare(i, j - i, name) == 0 && j - i == name.size() &&
            !std::isdigit(static_cast<unsigned char>(text[i])))
          return true;
        i = j;
      }
      return false;
    }

    // The search coordinate of a value (log10 with log_scale) and back.
    double ToSearch(const OptimizationVariable& v, double x) { return v.log_scale ? std::log10(x) : x; }
    double FromSearch(const OptimizationVariable& v, double u) { return v.log_scale ? std::pow(10.0, u) : u; }

    std::vector<double> Values(const std::vector<OptimizationVariable>& variables, const std::vector<double>& u) {
      std::vector<double> x(u.size());
      for (size_t i = 0; i < u.size(); ++i) x[i] = FromSearch(variables[i], u[i]);
      return x;
    }

  }  // namespace optimisation_detail

  using namespace optimisation_detail;

  bool IsCallLevelVariable(std::string_view path) {
    if (path.empty()) return false;
    const unsigned char first = static_cast<unsigned char>(path[0]);
    if (!(std::isalpha(first) || first == '_')) return false;
    for (char c : path)
      if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_')) return false;
    return true;
  }

  bool IsLifetimeOptimization(const OptimizationCostFunction& cost) {
    for (const auto& [id, term] : cost.GetObjectives()) {
      (void)id;
      if (IsLifetimeKPIType(term.type)) return true;
    }
    for (const auto& [id, term] : cost.GetConstraints()) {
      (void)id;
      if (IsLifetimeKPIType(term.type)) return true;
    }
    return false;
  }

  void CheckOptimization(const std::string& deck_json, const std::vector<OptimizationVariable>& variables,
                         const OptimizationCostFunction& cost, const SimulationOptimizerSettings& settings) {
    const bool lifetime = IsLifetimeOptimization(cost);
    if (variables.empty()) throw std::invalid_argument("an optimisation needs at least one variable");
    if (cost.GetObjectives().empty()) throw std::invalid_argument("an optimisation needs at least one objective");
    if (settings.n_init_samples + settings.n_iterations < 1)
      throw std::invalid_argument("an optimisation needs at least one evaluation");
    for (const auto& v : variables) {
      if (!std::isfinite(v.lower) || !std::isfinite(v.upper) || !(v.lower < v.upper)) {
        throw std::invalid_argument("variable '" + v.path + "' needs finite bounds with lower < upper");
      }
      if (v.log_scale && !(v.lower > 0.0))
        throw std::invalid_argument("variable '" + v.path + "' is searched on a log scale: its bounds must be > 0");
      if (IsCallLevelVariable(v.path) && UserVariableRegistry::IsReservedName(v.path))
        throw std::invalid_argument("variable '" + v.path + "': the name is reserved in expressions");
      if (IsCallLevelVariable(v.path)) {
        int n = 0;
        for (const auto& w : variables)
          if (w.path == v.path || w.path == "variable[" + v.path + "]") ++n;
        if (n > 1) throw std::invalid_argument("variable '" + v.path + "' is listed twice");
      }
    }
    // The middle of the box (geometric for a log-scale variable).
    std::vector<double> mid;
    for (const auto& v : variables)
      mid.push_back(v.log_scale ? std::sqrt(v.lower * v.upper) : 0.5 * (v.lower + v.upper));
    Simulation sim;
    PrepareDeck(sim, deck_json, variables, mid, settings);
    ParameterRegistry& registry = sim.Parameters();
    std::vector<std::string> seen;
    for (const auto& v : variables) {
      if (IsCallLevelVariable(v.path)) {
        bool used = false;
        for (const auto& [path, text] : settings.assign) used = used || UsesName(text, v.path);
        for (const auto& [path, text] : settings.settings) used = used || UsesName(text, v.path);
        if (!used)
          throw std::invalid_argument("variable '" + v.path +
                                      "' is not a parameter of the deck, and no assignment uses it");
        seen.push_back("variable[" + v.path + "]");
      } else {
        Parameter* p = registry.Find(v.path);
        if (!p) throw std::invalid_argument("variable '" + v.path + "': no such parameter in the deck");
        const std::string& path = p->Info().path;
        // The replacement interval is a cost setting, a decision variable of
        // a lifetime run only.
        const bool interval = path == kReplacementIntervalPath;
        const bool threshold = path == kCapacityThresholdPath;
        if (!p->Info().tunable && !(lifetime && interval))
          throw std::invalid_argument("variable '" + v.path + "' is not a tunable parameter" +
                                      (interval ? ": the replacement interval is a decision variable only with a "
                                                  "lifetime objective or constraint"
                                                : ""));
        if (threshold && !lifetime)
          throw std::invalid_argument("variable '" + v.path +
                                      "' only affects a lifetime run: add a lifetime objective or constraint");
        if (lifetime && (interval || threshold)) {
          const LifetimeReplacementRule rule =
              settings.lifetime.replacement_rule.value_or(sim.Data().lifetime.replacement_rule);
          const LifetimeReplacementRule needs =
              interval ? LifetimeReplacementRule::Interval : LifetimeReplacementRule::Threshold;
          if (rule != needs)
            throw std::invalid_argument(std::string("variable '") + v.path + "' applies to the '" +
                                        LifetimeReplacementRuleName(needs) +
                                        "' replacement rule, but the lifetime runs use the '" +
                                        LifetimeReplacementRuleName(rule) +
                                        "' rule (lifetime.replacement_rule or the lifetime replacement option)");
          if (threshold && !(v.lower > 0.0 && v.upper < 1.0))
            throw std::invalid_argument("variable '" + v.path + "' needs bounds in (0, 1)");
          if (interval && !(v.lower > 0.0))
            throw std::invalid_argument("variable '" + v.path + "' needs a lower bound > 0");
        }
        for (const auto& s : seen)
          if (s == path) throw std::invalid_argument("variable '" + v.path + "' is listed twice");
        seen.push_back(path);
      }
    }
    std::vector<std::string> targets;
    for (const auto& [path, text] : settings.assign) {
      (void)text;
      Parameter* p = registry.Find(path);
      if (!p) throw std::invalid_argument("assignment '" + path + "': no such parameter in the deck");
      if (p->Info().kind == ParameterKind::String)
        throw std::invalid_argument("assignment '" + path + "': the parameter is not a number");
      const std::string& resolved = p->Info().path;
      for (const auto& s : seen)
        if (s == resolved)
          throw std::invalid_argument("'" + path + "' is both a decision variable and an assignment");
      for (const auto& t : targets)
        if (t == resolved) throw std::invalid_argument("assignment '" + path + "' is listed twice");
      targets.push_back(resolved);
    }
    if (!settings.assign.empty()) {
      // The assignments must evaluate: set the deck up at the middle of the box.
      Simulation probe;
      SetUpCandidate(probe, deck_json, variables, mid, settings);
    }
    for (size_t k = 0; k < settings.seed_points.size(); ++k) {
      const auto& p = settings.seed_points[k];
      const std::string which = "seed point " + std::to_string(k + 1);
      if (p.size() != variables.size())
        throw std::invalid_argument(which + " has " + std::to_string(p.size()) + " values; there are " +
                                    std::to_string(variables.size()) + " variables");
      for (size_t i = 0; i < p.size(); ++i)
        if (!(p[i] >= variables[i].lower && p[i] <= variables[i].upper))
          throw std::invalid_argument(which + ": " + variables[i].path + " = " + std::to_string(p[i]) +
                                      " is outside its bounds");
    }
    auto CheckTerm = [&](const std::string& component, KPIType type) {
      if (type == KPIType::LCOC) {
        throw std::invalid_argument("the levelised cost (LCOC) is not available to OptimizeSimulation");
      }
      if (lifetime && IsStepReference(component)) {
        throw std::invalid_argument("'" + component +
                                    "': step-end pressure terms are not available with lifetime objectives or "
                                    "constraints");
      }
      if (IsStepReference(component) != IsStepKPIType(type)) {
        throw std::invalid_argument(IsStepReference(component)
                                        ? "'" + component + "' is a step: its terms take a step-end pressure KPI"
                                        : "a step-end pressure KPI needs a step reference step[<ID or name>], not '" +
                                              component + "'");
      }
      if (IsStepReference(component)) {
        try {
          ResolveStepReference(sim.Data().cycle.step_list_, component);
        } catch (const std::exception& e) {
          throw std::invalid_argument(e.what());
        }
        return;
      }
      bool tracked = false;
      for (const auto& c : sim.Data().kpi_config.per_component)
        if (c.tracked && c.product_component == component) tracked = true;
      if (!tracked) {
        throw std::invalid_argument("component '" + component +
                                    "' is not tracked by the deck's KPI configuration");
      }
    };
    for (const auto& [id, term] : cost.GetObjectives()) {
      (void)id;
      CheckTerm(term.product_component, term.type);
    }
    for (const auto& [id, term] : cost.GetConstraints()) {
      (void)id;
      CheckTerm(term.product_component, term.type);
    }
    for (const LimitTerm& l : cost.GetLimits()) {
      const std::string name(kOptimisationLimitList[static_cast<size_t>(l.kind)]);
      if (l.kind != OptimisationLimit::HEALTHY_CSS && !std::isfinite(l.target))
        throw std::invalid_argument("operating limit '" + name + "' needs a finite target");
      if (!std::isfinite(l.penalty_scale))
        throw std::invalid_argument("operating limit '" + name + "' needs a finite penalty");
    }
  }

  // ---- KPI keys ----------------------------------------------------------------

  namespace {

    struct KPIKey {
      KPIType type;
      const char* key;
    };

    // Every KPI type with its key, in enum order (the aliases are not listed).
    constexpr KPIKey kKPIKeys[] = {
        {KPIType::PURITY, "purity"},
        {KPIType::RECOVERY, "recovery"},
        {KPIType::PRODUCTIVITY_MASS, "productivity_mass"},
        {KPIType::PRODUCTIVITY_VOLUME, "productivity_volume"},
        {KPIType::ENERGY_CONSUMPTION, "energy_consumption"},
        {KPIType::PRODUCTION_RATE, "production_rate"},
        {KPIType::LCOC, "lcoc"},
        {KPIType::THERMAL_ENERGY, "thermal_energy"},
        {KPIType::COOLING_DUTY, "cooling_duty"},
        {KPIType::END_PRESSURE_BOTTOM, "end_pressure_bottom"},
        {KPIType::END_PRESSURE_TOP, "end_pressure_top"},
        {KPIType::END_PRESSURE_MIN, "end_pressure_min"},
        {KPIType::END_PRESSURE_MEAN, "end_pressure_mean"},
        {KPIType::END_PRESSURE_MAX, "end_pressure_max"},
        {KPIType::BED_VOLUMES_TREATED, "bed_volumes_treated"},
        {KPIType::BV10, "bv10"},
        {KPIType::BV50, "bv50"},
        {KPIType::CARBON_USE_RATE, "carbon_use_rate"},
        {KPIType::COST_PER_KG_LIFE, "cost_per_kg_life"},
        {KPIType::COST_PER_KG_LIFE_UNDISCOUNTED, "cost_per_kg_life_undiscounted"},
        {KPIType::NET_REMOVAL_EFFICIENCY, "net_removal_efficiency"},
        {KPIType::NET_REMOVAL_RATE, "net_removal_rate"},
        {KPIType::NCRC, "ncrc"},
        {KPIType::NET_REMOVED_KG_LIFE, "net_removed_kg_life"},
        {KPIType::NET_REMOVAL_EFFICIENCY_LIFE, "net_removal_efficiency_life"},
        {KPIType::NCRC_LIFE, "ncrc_life"},
        {KPIType::NCRC_LIFE_UNDISCOUNTED, "ncrc_life_undiscounted"},
        {KPIType::CONVERSION, "conversion"},
        {KPIType::SELECTIVITY, "selectivity"},
        {KPIType::REACTION_YIELD, "reaction_yield"},
        {KPIType::SPACE_TIME_YIELD, "space_time_yield"},
        {KPIType::PEAK_TEMPERATURE, "peak_temperature"},
        {KPIType::PRODUCTIVITY_LIFE, "productivity_life"},
        {KPIType::ENERGY_PER_KG_LIFE, "energy_per_kg_life"},
        {KPIType::THERMAL_PER_KG_LIFE, "thermal_per_kg_life"},
        {KPIType::PRODUCT_KG_LIFE, "product_kg"},
        {KPIType::SORBENT_USED_KG_LIFE, "sorbent_used_kg"},
        {KPIType::PRODUCT_WATER_PPMV, "product_water_ppmv"},
        {KPIType::PRODUCT_DEW_POINT, "product_dew_point"},
        {KPIType::PRODUCT_DEW_POINT_ATM, "product_dew_point_atm"},
        {KPIType::DEW_POINT_MEAN, "dew_point_mean"},
        {KPIType::DEW_POINT_MEAN_ATM, "dew_point_mean_atm"},
        {KPIType::DEW_POINT_MAX, "dew_point_max"},
        {KPIType::DEW_POINT_MAX_ATM, "dew_point_max_atm"},
        {KPIType::PLANT_TRAINS, "plant_trains"},
        {KPIType::PLANT_TRAINS_INSTALLED, "plant_trains_installed"},
        {KPIType::PLANT_VESSEL_DIAMETER, "plant_vessel_diameter"},
        {KPIType::PLANT_VESSELS, "plant_vessels"},
        {KPIType::PLANT_BED_VOLUME, "plant_bed_volume"},
        {KPIType::PLANT_ADSORBENT_MASS, "plant_adsorbent_mass"},
        {KPIType::PLANT_INERT_MASS, "plant_inert_mass"},
        {KPIType::PLANT_FOOTPRINT, "plant_footprint"},
    };

  }  // namespace

  const char* KPITypeKey(KPIType type) {
    for (const auto& k : kKPIKeys)
      if (k.type == type) return k.key;
    return "";
  }

  KPIType KPITypeFromKey(std::string_view key) {
    constexpr std::string_view kLife = "life:";
    const bool life = key.substr(0, kLife.size()) == kLife;
    const std::string_view name = life ? key.substr(kLife.size()) : key;
    if (name == "electrical_energy" && !life) return KPIType::ENERGY_CONSUMPTION;
    for (const auto& k : kKPIKeys) {
      if (name != k.key || k.type == KPIType::LCOC) continue;
      if (life && !IsLifetimeKPIType(k.type))
        throw std::invalid_argument("'" + std::string(key) + "': '" + std::string(name) + "' is not a lifetime KPI");
      return k.type;
    }
    std::string run, lifetime, step;
    for (const auto& k : kKPIKeys) {
      if (k.type == KPIType::LCOC) continue;
      std::string& list = IsLifetimeKPIType(k.type) ? lifetime : IsStepKPIType(k.type) ? step : run;
      list += (list.empty() ? "" : ", ") + std::string(k.key);
      if (k.type == KPIType::ENERGY_CONSUMPTION) list += ", electrical_energy";
    }
    throw std::invalid_argument("unknown KPI '" + std::string(key) + "' (" + run + "; lifetime, also as life:<key>: " +
                                lifetime + "; for a step[...]: " + step + ")");
  }

  // ---- operating limits ----------------------------------------------------------

  OptimisationLimit OptimisationLimitFromKey(std::string_view key) {
    for (size_t i = 0; i < std::size(kOptimisationLimitList); ++i)
      if (key == kOptimisationLimitList[i]) return static_cast<OptimisationLimit>(i);
    std::string list;
    for (auto k : kOptimisationLimitList) list += (list.empty() ? "" : ", ") + std::string(k);
    throw std::invalid_argument("unknown operating limit '" + std::string(key) + "' (" + list + ")");
  }

  double LimitMeasures::Value(OptimisationLimit kind) const {
    switch (kind) {
      case OptimisationLimit::FLUIDISATION: return fluidisation;
      case OptimisationLimit::MIN_PRESSURE: return min_pressure;
      case OptimisationLimit::PRESSURE_DROP: return pressure_drop_per_metre;
      case OptimisationLimit::DEW_POINT: return dew_point;
      case OptimisationLimit::WATER_PPMV: return water_ppmv;
      case OptimisationLimit::HEALTHY_CSS:
        if (std::isnan(healthy) || std::isnan(css)) return kNaN;
        return healthy > 0.0 && css > 0.0 ? 1.0 : 0.0;
    }
    return kNaN;
  }

  LimitMeasures MeasureLimits(const OperatingLimitsReport& report, bool healthy, bool css_reached) {
    LimitMeasures m;
    for (const auto& s : report.steps) {
      if (std::isfinite(s.max_approach_to_fluidisation) && !(s.max_approach_to_fluidisation <= m.fluidisation))
        m.fluidisation = s.max_approach_to_fluidisation;
      if (std::isfinite(s.min_pressure) && !(s.min_pressure >= m.min_pressure)) m.min_pressure = s.min_pressure;
      if (std::isfinite(s.max_pressure_drop_per_metre) && !(s.max_pressure_drop_per_metre <= m.pressure_drop_per_metre))
        m.pressure_drop_per_metre = s.max_pressure_drop_per_metre;
      if (std::isfinite(s.max_product_dew_point) && !(s.max_product_dew_point <= m.dew_point))
        m.dew_point = s.max_product_dew_point;
      if (std::isfinite(s.max_product_water_ppmv) && !(s.max_product_water_ppmv <= m.water_ppmv))
        m.water_ppmv = s.max_product_water_ppmv;
    }
    m.healthy = healthy ? 1.0 : 0.0;
    m.css = css_reached ? 1.0 : 0.0;
    return m;
  }

  double LimitViolation(const LimitTerm& term, double value) {
    switch (term.kind) {
      case OptimisationLimit::FLUIDISATION:
      case OptimisationLimit::DEW_POINT: return std::max(0.0, value - term.target);
      case OptimisationLimit::MIN_PRESSURE:
        return std::max(0.0, term.target - value) / (term.target != 0.0 ? std::abs(term.target) : 1.0);
      case OptimisationLimit::PRESSURE_DROP:
      case OptimisationLimit::WATER_PPMV:
        return std::max(0.0, value - term.target) / (term.target != 0.0 ? std::abs(term.target) : 1.0);
      case OptimisationLimit::HEALTHY_CSS: return std::max(0.0, 1.0 - value);
    }
    return 0.0;
  }

  // ---- GlobalSearch ----------------------------------------------------------------
  //
  // dlib::find_min_global is impl::find_max_global with ymult = -1, one
  // function, no time limit, solver_epsilon 0 and a thread pool of no threads
  // (each evaluation runs at once). Its loop, one evaluation per Ask/Tell:
  //   request = search.get_next_x()        (timed: the solver overhead)
  //   y = ymult * f(x)                     (timed: the evaluation)
  //   request.set(y)
  //   then the Monte Carlo sample count follows the two times.

  struct GlobalSearch::Impl {
    // An asked point waiting for its cost (several after AskBatch).
    struct Pending {
      dlib::function_evaluation_request request;
      std::vector<double> x;    // in the variables' scale
      double overhead_ns = 0.0;  // the time get_next_x took for it
    };

    std::unique_ptr<dlib::global_function_search> search;
    std::vector<bool> log_scale;
    int max_calls = 0;
    int calls = 0;
    int initial = 0;  // the initial evaluations given to dlib
    std::deque<Pending> pending;
    double max_overhead_ns = 0.0;
    dlib::running_stats_decayed<double> eval_time{5};  // functions.size() * 5

    void AskOne() {
      const auto t0 = std::chrono::steady_clock::now();
      dlib::function_evaluation_request request = search->get_next_x();
      const double overhead = static_cast<double>(
          std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count());
      const dlib::matrix<double, 0, 1> x = request.x();
      std::vector<double> v(static_cast<size_t>(x.size()));
      for (long j = 0; j < x.size(); ++j)
        v[static_cast<size_t>(j)] = log_scale[static_cast<size_t>(j)] ? std::exp(x(j)) : x(j);
      pending.push_back(Pending{std::move(request), std::move(v), overhead});
    }
  };

  GlobalSearch::GlobalSearch(const std::vector<double>& lower, const std::vector<double>& upper, int max_calls,
                             const std::vector<std::vector<double>>& initial_x, const std::vector<double>& initial_y)
      : impl_(std::make_unique<Impl>()) {
    if (lower.size() != upper.size())
      throw std::invalid_argument("GlobalSearch: lower and upper bounds differ in size");
    if (initial_x.size() != initial_y.size())
      throw std::invalid_argument("GlobalSearch: initial points and values differ in number");
    const long n = static_cast<long>(lower.size());
    dlib::matrix<double, 0, 1> lo(n), hi(n);
    for (long i = 0; i < n; ++i) {
      lo(i) = lower[static_cast<size_t>(i)];
      hi(i) = upper[static_cast<size_t>(i)];
    }
    dlib::function_spec spec(lo, hi);
    impl_->log_scale.assign(static_cast<size_t>(n), false);
    for (long j = 0; j < n; ++j) {
      if (!spec.is_integer_variable[j] && spec.lower(j) > 0 && spec.upper(j) / spec.lower(j) >= 1000) {
        impl_->log_scale[static_cast<size_t>(j)] = true;
        spec.lower(j) = std::log(spec.lower(j));
        spec.upper(j) = std::log(spec.upper(j));
      }
    }
    std::vector<dlib::function_evaluation> initial;
    for (size_t k = 0; k < initial_x.size(); ++k) {
      if (initial_x[k].size() != lower.size())
        throw std::invalid_argument("GlobalSearch: an initial point has the wrong number of values");
      dlib::matrix<double, 0, 1> x(n);
      for (long i = 0; i < n; ++i) {
        const double v = initial_x[k][static_cast<size_t>(i)];
        x(i) = impl_->log_scale[static_cast<size_t>(i)] ? std::log(v) : v;
      }
      const double y = std::isfinite(initial_y[k]) ? initial_y[k] : kOptimisationPenaltyCost;
      initial.emplace_back(x, -y);  // ymult
    }
    impl_->initial = static_cast<int>(initial.size());
    impl_->search = std::make_unique<dlib::global_function_search>(
        std::vector<dlib::function_spec>{spec}, std::vector<std::vector<dlib::function_evaluation>>{initial});
    impl_->search->set_solver_epsilon(0.0);
    impl_->max_calls = max_calls;
  }

  GlobalSearch::~GlobalSearch() = default;

  bool GlobalSearch::Done() const { return impl_->calls >= impl_->max_calls; }

  int GlobalSearch::Calls() const { return impl_->calls; }

  const std::vector<double>& GlobalSearch::Ask() {
    Impl& m = *impl_;
    if (!m.pending.empty()) return m.pending.front().x;
    if (Done()) throw std::logic_error("GlobalSearch: the budget is spent");
    m.AskOne();
    return m.pending.front().x;
  }

  int GlobalSearch::IndependentPoints() const {
    const Impl& m = *impl_;
    if (!m.pending.empty()) return 0;
    // dlib's get_next_x: while a function holds fewer than max(3, dims)
    // evaluations it returns the middle of the box (the very first point)
    // or a random point, whatever the costs so far.
    const int dims = static_cast<int>(m.log_scale.size());
    const int start = std::max(3, dims) - (m.initial + m.calls);
    return std::max(0, std::min(start, m.max_calls - m.calls));
  }

  std::vector<std::vector<double>> GlobalSearch::AskBatch(int n) {
    Impl& m = *impl_;
    if (n < 0 || n > IndependentPoints())
      throw std::logic_error("GlobalSearch: AskBatch asks for more points than the search chooses without costs");
    std::vector<std::vector<double>> out;
    for (int i = 0; i < n; ++i) {
      m.AskOne();
      out.push_back(m.pending.back().x);
    }
    return out;
  }

  void GlobalSearch::Tell(double cost, double seconds) {
    Impl& m = *impl_;
    if (m.pending.empty()) throw std::logic_error("GlobalSearch: Tell without Ask");
    const double y = -(std::isfinite(cost) ? cost : kOptimisationPenaltyCost);
    const double overhead_ns = m.pending.front().overhead_ns;
    m.pending.front().request.set(y);
    m.pending.pop_front();
    ++m.calls;
    // The sampling effort, as dlib's loop sets it after every evaluation.
    m.eval_time.add(seconds * 1e9);
    const double obj_funct_time = m.eval_time.mean();
    m.max_overhead_ns = std::max(m.max_overhead_ns, overhead_ns);
    if (m.eval_time.current_n() > 5) {
      dlib::global_function_search& opt = *m.search;
      if (obj_funct_time < overhead_ns) {
        const size_t v = static_cast<size_t>(std::floor(opt.get_monte_carlo_upper_bound_sample_num() * 0.8));
        opt.set_monte_carlo_upper_bound_sample_num(std::max<size_t>(1, v));
        if (opt.get_monte_carlo_upper_bound_sample_num() == 1) opt.set_pure_random_search_probability(1);
      } else if (obj_funct_time > 1.5 * m.max_overhead_ns) {
        const size_t v = static_cast<size_t>(std::ceil(opt.get_monte_carlo_upper_bound_sample_num() * 1.28));
        opt.set_monte_carlo_upper_bound_sample_num(std::min<size_t>(5000, v));
        opt.set_pure_random_search_probability(0.02);
      }
    }
  }

  std::vector<double> GlobalSearch::BestX() const {
    dlib::matrix<double, 0, 1> x;
    double y = 0.0;
    size_t idx = 0;
    impl_->search->get_best_function_eval(x, y, idx);
    std::vector<double> out(static_cast<size_t>(x.size()));
    for (long j = 0; j < x.size(); ++j)
      out[static_cast<size_t>(j)] = impl_->log_scale[static_cast<size_t>(j)] ? std::exp(x(j)) : x(j);
    return out;
  }

  double GlobalSearch::BestCost() const {
    dlib::matrix<double, 0, 1> x;
    double y = 0.0;
    size_t idx = 0;
    impl_->search->get_best_function_eval(x, y, idx);
    return -y;
  }

}  // namespace adsim
