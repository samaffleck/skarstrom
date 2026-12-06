/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/optimisation.h"
#include "adsim/solver/pareto.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

namespace adsim {

  namespace {

    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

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

    constexpr KPIType kStepKPIs[] = {KPIType::END_PRESSURE_BOTTOM, KPIType::END_PRESSURE_TOP,
                                     KPIType::END_PRESSURE_MIN, KPIType::END_PRESSURE_MEAN,
                                     KPIType::END_PRESSURE_MAX};

    constexpr KPIType kRunKPIs[] = {KPIType::PURITY,           KPIType::RECOVERY,
                                    KPIType::PRODUCTIVITY_MASS, KPIType::PRODUCTIVITY_VOLUME,
                                    KPIType::ENERGY_CONSUMPTION, KPIType::PRODUCTION_RATE,
                                    KPIType::THERMAL_ENERGY,    KPIType::COOLING_DUTY,
                                    KPIType::BED_VOLUMES_TREATED, KPIType::BV10,
                                    KPIType::BV50,              KPIType::CARBON_USE_RATE,
                                    KPIType::NET_REMOVAL_EFFICIENCY, KPIType::NET_REMOVAL_RATE,
                                    KPIType::NCRC};

    constexpr KPIType kLifetimeKPIs[] = {KPIType::COST_PER_KG_LIFE,      KPIType::COST_PER_KG_LIFE_UNDISCOUNTED,
                                         KPIType::NET_REMOVED_KG_LIFE,   KPIType::NET_REMOVAL_EFFICIENCY_LIFE,
                                         KPIType::NCRC_LIFE,             KPIType::NCRC_LIFE_UNDISCOUNTED};

    // The decision variables a lifetime run uses (not model values; see
    // CheckOptimization).
    constexpr const char* kReplacementIntervalPath = "cost.adsorbent_replacement_years";
    constexpr const char* kCapacityThresholdPath = "lifetime.capacity_threshold";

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

    // A candidate set up in `sim`, evaluated by a lifetime run (lifetime
    // objectives): the lifetime KPIs from LifetimeResult::kpis, the per-cycle
    // KPIs from the first epoch's CSS (the fresh sorbent).
    OptimizationEvaluation EvaluateLifetime(Simulation& sim, OptimizationEvaluation ev,
                                            const OptimizationCostFunction& cost,
                                            const SimulationOptimizerSettings& settings) {
      if (settings.cycles > 0) sim.Data().cycle.number_of_cycles_ = settings.cycles;
      auto result = std::make_shared<LifetimeResult>();
      {
        Lifetime life(sim, settings.lifetime);
        if (life.Start()) {
          while (life.Advance(200) == RunStatus::Running) {
            if (settings.cancel && settings.cancel()) {
              life.Stop();
              break;
            }
          }
        }
        *result = life.Result();
      }
      const LifetimeResult& r = *result;
      ev.status = r.status;
      ev.message = r.message;
      ev.css_reached = !r.epochs.empty();
      for (const auto& e : r.epochs) ev.css_reached = ev.css_reached && e.css_reached;
      ev.cycles_run = r.css_cycles;
      ev.wall_time_s = r.wall_time_s;
      ev.lifetime = result;
      ev.accepted = r.Ok() && (!settings.require_css || ev.css_reached);
      if (r.Ok() && settings.require_css && !ev.css_reached)
        ev.message = "a CSS solve of the lifetime run did not reach cyclic steady state";
      if (!ev.accepted) return ev;

      const std::vector<KPIRecord> no_records;
      const std::vector<KPIRecord>& records = r.epochs.empty() ? no_records : r.epochs.front().kpis;
      for (const std::string& component : cost.GetReferencedComponents()) {
        auto& values = ev.kpis[component];
        for (KPIType t : kRunKPIs) values[t] = kNaN;
        for (const auto& k : records) {
          if (k.component != component) continue;
          for (KPIType t : kRunKPIs) values[t] = KPIValue(k, t);
          break;
        }
        for (KPIType t : kLifetimeKPIs) {
          const auto it = r.kpis.find(component + "." + std::string(LifetimeKPIKey(t)));
          values[t] = it == r.kpis.end() ? kNaN : it->second;
        }
      }
      ev.cost = cost.ComputeCost(ev.kpis);
      ev.objectives = cost.ObjectiveValues(ev.kpis);
      ev.violation = cost.Violation(ev.kpis);
      return ev;
    }

    // x: the candidate's values; u: its search coordinates (the cache key).
    OptimizationEvaluation Evaluate(const std::string& deck_json, const std::vector<OptimizationVariable>& variables,
                                    const std::vector<double>& x, const std::vector<double>& u,
                                    const OptimizationCostFunction& cost, const SimulationOptimizerSettings& settings,
                                    CycleStateCache* cache, int index, bool lifetime) {
      OptimizationEvaluation ev;
      ev.index = index;
      ev.x = x;
      ev.assigned.assign(settings.assign.size(), kNaN);
      Simulation sim;
      try {
        SetUpCandidate(sim, deck_json, variables, x, settings);
        for (size_t i = 0; i < settings.assign.size(); ++i) ev.assigned[i] = sim.GetParameter(settings.assign[i].first);
      } catch (const std::exception& e) {
        ev.status = RunStatus::Failed;
        ev.message = e.what();
        return ev;
      }

      if (lifetime) return EvaluateLifetime(sim, std::move(ev), cost, settings);

      RunOptions options;
      if (settings.cycles > 0) options.cycles = settings.cycles;
      options.cancel = settings.cancel;
      CachedRunInfo info;
      const RunResult r = RunWithStateCache(sim, cache, u, options, &info);
      ev.status = r.status;
      ev.message = r.message;
      ev.warm = info.warm;
      ev.distance = info.distance;
      ev.note = info.note;
      ev.css_reached = r.css_reached;
      ev.cycles_run = r.cycles_run;
      ev.wall_time_s = r.wall_time_s;
      ev.accepted = r.Ok() && (!settings.require_css || r.css_reached);
      if (r.Ok() && settings.require_css && !r.css_reached) {
        ev.message = "did not reach cyclic steady state in " + std::to_string(r.cycles_run) + " cycles";
      }
      if (!ev.accepted) return ev;

      const std::vector<KPIRecord> records = sim.KPIs(-1);
      std::vector<StepEndPressure> step_pressures;
      for (const std::string& component : cost.GetReferencedComponents()) {
        auto& values = ev.kpis[component];
        if (IsStepReference(component)) {
          for (KPIType t : kStepKPIs) values[t] = kNaN;
          if (step_pressures.empty()) step_pressures = sim.StepEndPressures(-1);
          const int s = ResolveStepReference(sim.Data().cycle.step_list_, component);
          if (s >= 0 && static_cast<size_t>(s) < step_pressures.size())
            for (KPIType t : kStepKPIs) values[t] = StepKPIValue(step_pressures[static_cast<size_t>(s)], t);
          continue;
        }
        for (KPIType t : kRunKPIs) values[t] = kNaN;
        for (const auto& k : records) {
          if (k.component != component) continue;
          for (KPIType t : kRunKPIs) values[t] = KPIValue(k, t);
          break;
        }
      }
      ev.cost = cost.ComputeCost(ev.kpis);
      ev.objectives = cost.ObjectiveValues(ev.kpis);
      ev.violation = cost.Violation(ev.kpis);
      return ev;
    }

  }  // namespace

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
  }

  SimulationOptimizationResult OptimizeSimulation(const std::string& deck_json,
                                                  const std::vector<OptimizationVariable>& variables,
                                                  const OptimizationCostFunction& cost,
                                                  const SimulationOptimizerSettings& settings) {
    CheckOptimization(deck_json, variables, cost, settings);
    SimulationOptimizationResult result;
    // Lifetime objectives: every candidate is a cold lifetime run, and only
    // the best one's LifetimeResult is kept (keep: its evaluation index).
    const bool lifetime = IsLifetimeOptimization(cost);
    int keep = -1;

    // The search runs in the variables' search coordinates (log10 for a
    // log_scale variable); the cache is keyed by them too.
    std::vector<double> lower, upper;
    for (const auto& v : variables) {
      lower.push_back(ToSearch(v, v.lower));
      upper.push_back(ToSearch(v, v.upper));
    }
    std::unique_ptr<CycleStateCache> cache;
    if (settings.warm_start && !lifetime)
      cache = std::make_unique<CycleStateCache>(lower, upper, settings.cache_capacity);

    OptimizerSettings search;
    search.n_init_samples = settings.n_init_samples;
    search.n_iterations = settings.n_iterations;
    auto objective = [&](const std::vector<double>& u) -> double {
      OptimizationEvaluation ev;
      const std::vector<double> x = Values(variables, u);
      if (result.cancelled) {
        // dlib asks for its whole budget: answer the rest without running.
        ev.index = static_cast<int>(result.evaluations.size());
        ev.x = x;
        ev.assigned.assign(settings.assign.size(), kNaN);
        ev.status = RunStatus::Cancelled;
        ev.message = "optimisation cancelled";
      } else {
        ev = Evaluate(deck_json, variables, x, u, cost, settings, cache.get(),
                      static_cast<int>(result.evaluations.size()), lifetime);
        if (ev.status == RunStatus::Cancelled) result.cancelled = true;
        if (settings.on_evaluation) settings.on_evaluation(ev);
      }
      if (ev.lifetime) {
        if (keep < 0 || ev.cost < result.evaluations[static_cast<size_t>(keep)].cost) {
          if (keep >= 0) result.evaluations[static_cast<size_t>(keep)].lifetime.reset();
          keep = ev.index;
        } else {
          ev.lifetime.reset();
        }
      }
      result.evaluations.push_back(ev);
      return ev.cost;
    };
    std::vector<double> u_best;
    if (settings.seed_points.empty()) {
      GlobalOptimizer optimizer(lower, upper, objective, search);
      u_best = optimizer.OptimizeParameters();
      result.x = Values(variables, u_best);
      result.search_cost = optimizer.GetBestValue();
      for (const auto& ev : result.evaluations) {
        if (ev.x == result.x) {
          result.best_index = ev.index;
          break;
        }
      }
    } else {
      // The seed points first, then the search from them; they count
      // towards the budget.
      std::vector<std::vector<double>> seed_u;
      std::vector<double> seed_cost;
      for (const auto& p : settings.seed_points) {
        std::vector<double> u(p.size());
        for (size_t i = 0; i < p.size(); ++i) u[i] = ToSearch(variables[i], p[i]);
        seed_cost.push_back(objective(u));
        seed_u.push_back(std::move(u));
      }
      const int budget = std::max(1, settings.n_init_samples + settings.n_iterations);
      const int left = budget - static_cast<int>(seed_u.size());
      if (left > 0 && !result.cancelled) {
        search.n_init_samples = left;
        search.n_iterations = 0;
        GlobalOptimizer optimizer(lower, upper, objective, search);
        optimizer.SetInitialEvaluations(seed_u, seed_cost);
        optimizer.OptimizeParameters();
      }
      // The best evaluation (the first of equal ones): dlib may return a
      // seed point through a log transform, so it is matched by cost.
      for (const auto& ev : result.evaluations)
        if (result.best_index < 0 || ev.cost < result.evaluations[static_cast<size_t>(result.best_index)].cost)
          result.best_index = ev.index;
      const OptimizationEvaluation& best = result.evaluations[static_cast<size_t>(result.best_index)];
      result.x = best.x;
      result.search_cost = best.cost;
      u_best.resize(variables.size());
      for (size_t i = 0; i < variables.size(); ++i) u_best[i] = ToSearch(variables[i], result.x[i]);
    }
    result.cost = result.search_cost;

    if (lifetime) {
      // No cold re-run: every candidate's lifetime run started cold. The
      // optimum's LifetimeResult is the kept one; should the search report
      // another evaluation of equal cost, its run is repeated.
      if (result.best_index >= 0) {
        OptimizationEvaluation& best = result.evaluations[static_cast<size_t>(result.best_index)];
        if (!best.lifetime && best.accepted && !result.cancelled) {
          const OptimizationEvaluation again =
              Evaluate(deck_json, variables, best.x, u_best, cost, settings, nullptr, best.index, true);
          if (again.status == RunStatus::Cancelled) result.cancelled = true;
          else best.lifetime = again.lifetime;
        }
        result.lifetime = best.lifetime;
      }
      return result;
    }

    if (settings.rerun_cold && !result.cancelled) {
      result.cold = Evaluate(deck_json, variables, result.x, u_best, cost, settings, nullptr, -1, false);
      result.rerun_cold = true;
      result.cost = result.cold.cost;
      if (result.cold.status == RunStatus::Cancelled) result.cancelled = true;
      if (settings.on_evaluation) settings.on_evaluation(result.cold);
    }
    return result;
  }

  SimulationParetoResult OptimizeSimulationFront(const std::string& deck_json,
                                                 const std::vector<OptimizationVariable>& variables,
                                                 const OptimizationCostFunction& cost,
                                                 const SimulationOptimizerSettings& settings) {
    CheckOptimization(deck_json, variables, cost, settings);
    if (cost.GetObjectives().size() < 2)
      throw std::invalid_argument("a multi-objective search needs two or more objectives");
    SimulationParetoResult result;
    result.objectives = cost.OrderedObjectives();
    const bool lifetime = IsLifetimeOptimization(cost);

    std::vector<double> lower, upper;
    for (const auto& v : variables) {
      lower.push_back(ToSearch(v, v.lower));
      upper.push_back(ToSearch(v, v.upper));
    }
    std::unique_ptr<CycleStateCache> cache;
    if (settings.warm_start && !lifetime)
      cache = std::make_unique<CycleStateCache>(lower, upper, settings.cache_capacity);

    auto evaluate = [&](const std::vector<double>& u) -> ParetoPoint {
      const std::vector<double> x = Values(variables, u);
      OptimizationEvaluation ev = Evaluate(deck_json, variables, x, u, cost, settings, cache.get(),
                                           static_cast<int>(result.evaluations.size()), lifetime);
      if (ev.status == RunStatus::Cancelled) result.cancelled = true;
      if (settings.on_evaluation) settings.on_evaluation(ev);
      ParetoPoint p;
      p.ok = ev.accepted && !ev.objectives.empty();
      for (size_t k = 0; k < result.objectives.size() && p.ok; ++k) {
        const double v = k < ev.objectives.size() ? ev.objectives[k] : kNaN;
        if (!std::isfinite(v)) p.ok = false;
        p.f.push_back(result.objectives[k].direction == ObjectiveDirection::MAXIMIZE ? -v : v);
      }
      p.violation = std::isfinite(ev.violation) ? ev.violation : 0.0;
      if (p.ok && !std::isfinite(ev.violation)) p.ok = false;
      result.evaluations.push_back(std::move(ev));
      return p;
    };

    ParetoSearchSettings search;
    search.n_init_samples = settings.n_init_samples;
    search.evaluations = std::max(1, settings.n_init_samples + settings.n_iterations);
    search.random_seed = settings.random_seed;
    ParetoSearch pareto(lower, upper, evaluate, search);
    for (const auto& p : settings.seed_points) {
      std::vector<double> u(p.size());
      for (size_t i = 0; i < p.size(); ++i) u[i] = std::clamp(ToSearch(variables[i], p[i]), lower[i], upper[i]);
      pareto.AddSeedPoint(std::move(u));
    }
    const std::vector<ParetoPoint> points = pareto.Run([&] { return result.cancelled; });
    std::vector<size_t> front = NonDominated(points);
    std::stable_sort(front.begin(), front.end(), [&](size_t a, size_t b) { return points[a].f[0] < points[b].f[0]; });
    for (size_t i : front) result.front.push_back(static_cast<int>(i));

    if (lifetime) {
      // Keep the front points' lifetime runs only; no cold re-runs (every
      // lifetime run started cold).
      std::vector<bool> on_front(result.evaluations.size(), false);
      for (int i : result.front) on_front[static_cast<size_t>(i)] = true;
      for (size_t i = 0; i < result.evaluations.size(); ++i)
        if (!on_front[i]) result.evaluations[i].lifetime.reset();
      return result;
    }

    if (settings.rerun_front_cold && !result.cancelled) {
      result.rerun_cold = true;
      for (int i : result.front) {
        const auto& ev = result.evaluations[static_cast<size_t>(i)];
        std::vector<double> u(ev.x.size());
        for (size_t k = 0; k < u.size(); ++k) u[k] = ToSearch(variables[k], ev.x[k]);
        OptimizationEvaluation cold = Evaluate(deck_json, variables, ev.x, u, cost, settings, nullptr, -1, false);
        if (settings.on_evaluation) settings.on_evaluation(cold);
        const bool stop = cold.status == RunStatus::Cancelled;
        result.cold.push_back(std::move(cold));
        if (stop) {
          result.cancelled = true;
          break;
        }
      }
    }
    return result;
  }

}  // namespace adsim
