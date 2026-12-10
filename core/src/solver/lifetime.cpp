/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/lifetime.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "adsim/objects/degradation.h"
#include "adsim/objects/porous_media.h"

namespace adsim {

  const char* LifetimeReplacementRuleName(LifetimeReplacementRule rule) {
    switch (rule) {
      case LifetimeReplacementRule::Interval: return "interval";
      case LifetimeReplacementRule::Threshold: return "threshold";
      case LifetimeReplacementRule::None: return "none";
    }
    return "interval";
  }

  const char* LifetimeIntegratorName(LifetimeIntegrator integrator) {
    return integrator == LifetimeIntegrator::Explicit ? "explicit" : "heun";
  }

  void ComputeLifetimeCost(LifetimeYearly& y, const std::vector<std::string>& components,
                           const CostEstimator::LifetimeCostBasis& basis, double discount_rate) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::size_t years = y.years.size();
    auto at = [](const std::map<std::string, std::vector<double>>& m, const std::string& c, std::size_t k) {
      const auto it = m.find(c);
      return it != m.end() && k < it->second.size() ? it->second[k] : 0.0;
    };
    for (const auto& c : components) {
      auto& cost = y.cost[c];
      auto& cum = y.cost_per_kg_cumulative[c];
      auto& cum_u = y.cost_per_kg_cumulative_undiscounted[c];
      cost.assign(years, 0.0);
      cum.assign(years, nan);
      cum_u.assign(years, nan);
      double sc = 0.0, sm = 0.0, scd = 0.0, smd = 0.0;
      for (std::size_t k = 0; k < years; ++k) {
        const double op = k < y.operating_years.size() ? y.operating_years[k] : 0.0;
        const double rep = k < y.replacements.size() ? static_cast<double>(y.replacements[k]) : 0.0;
        const double C = basis.annual_fixed * op + basis.electricity_per_J * at(y.electrical_J, c, k) +
                         basis.fill_cost * rep;
        const double m = at(y.product_kg, c, k) * static_cast<double>(basis.units);
        // End-of-year discounting: year y is discounted by (1 + i)^-y.
        const double df = std::pow(1.0 + discount_rate, -static_cast<double>(y.years[k]));
        cost[k] = C;
        sc += C;
        sm += m;
        scd += C * df;
        smd += m * df;
        if (sm > 0.0 && std::isfinite(sc) && std::isfinite(sm)) cum_u[k] = sc / sm;
        if (smd > 0.0 && std::isfinite(scd) && std::isfinite(smd)) cum[k] = scd / smd;
      }
    }
  }

  double AdvanceActivity(double a0, const std::vector<double>& C, const std::vector<double>& n, double dN) {
    if (!(a0 > 0.0) || dN <= 0.0 || C.empty()) return std::max(a0, 0.0);
    bool same = true;
    for (double v : n)
      if (v != n.front()) same = false;
    if (same) {
      double K = 0.0;
      for (double c : C) K += c;
      if (!(K > 0.0)) return a0;
      const double order = n.front();
      if (order == 1.0) return a0 * std::exp(-K * dN);
      const double base = std::pow(a0, 1.0 - order) - (1.0 - order) * K * dN;
      if (order < 1.0) return base <= 0.0 ? 0.0 : std::pow(base, 1.0 / (1.0 - order));
      // order > 1: base grows without bound, a falls towards 0.
      return std::pow(base, 1.0 / (1.0 - order));
    }
    auto rate = [&](double a) {
      const double x = std::max(a, 0.0);
      double r = 0.0;
      for (std::size_t m = 0; m < C.size(); ++m) r += C[m] * (n[m] == 0.0 ? 1.0 : std::pow(x, n[m]));
      return -r;
    };
    // Classical RK4 on the scalar ODE: as many steps as keep each one small
    // against the activity's scale.
    const int steps = 400;
    const double h = dN / steps;
    double a = a0;
    for (int s = 0; s < steps && a > 0.0; ++s) {
      const double k1 = rate(a);
      const double k2 = rate(a + 0.5 * h * k1);
      const double k3 = rate(a + 0.5 * h * k2);
      const double k4 = rate(a + h * k3);
      a += h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    return std::max(a, 0.0);
  }

  namespace {

    constexpr std::int64_t kMaxCycles = std::int64_t{1} << 50;

    using Key = std::pair<std::size_t, std::string>;

    // The per-cycle coefficients of one target: C[cell][m] with orders n[m].
    struct TargetCoefficients {
      std::vector<double> n;
      std::vector<std::vector<double>> C;  // [cell][mechanism]
      std::vector<double> mass;            // solid mass per cell [kg]
    };
    using Coefficients = std::map<Key, TargetCoefficients>;

    // A CSS at a fixed activity.
    struct Point {
      ActivityProfile activity;
      CycleState state;
      std::vector<KPIRecord> kpis;
      DegradationCycleResult loss;
      LifetimeCycleTotals totals;
      bool css = true;
      int cycles = 0;
    };

    double MeanOf(const std::vector<double>& a, const std::vector<double>& mass) {
      double sm = 0.0, s = 0.0;
      for (std::size_t j = 0; j < a.size() && j < mass.size(); ++j) {
        if (!(mass[j] > 0.0)) continue;
        sm += mass[j];
        s += mass[j] * a[j];
      }
      return sm > 0.0 ? s / sm : 1.0;
    }

  }  // namespace

  struct Lifetime::Impl {
    enum class Phase { Idle, Solving, Done };
    enum class Purpose { First, Predict, End, Replaced };

    Simulation& sim;
    LifetimeOptions opt;
    LifetimeResult res;
    Phase phase = Phase::Idle;
    Purpose purpose = Purpose::First;

    // Run constants.
    double H = 0.0;   // horizon [operating years]
    double S = 0.0;   // operating seconds per year
    double interval = 0.0;
    double delta = 0.02;
    bool heun = true;
    LifetimeReplacementRule rule = LifetimeReplacementRule::Interval;
    std::map<Key, std::vector<std::pair<std::string, double>>> mechanisms;  // per target: (loss key, order)
    std::map<Key, std::string> labels;                                      // "<label>/<target>"
    ActivityProfile fresh;
    double adsorbent_mass = 0.0;   // all solids of the column [kg]
    double degrading_mass = 0.0;   // the degrading adsorbents [kg]
    std::vector<std::size_t> degrading_ids;  // the adsorbents the run replaces

    // Driver state.
    Point cur;
    Coefficients cur_coeffs;
    double t = 0.0;
    std::int64_t N = 0;
    int life = 0;
    bool replaced_before_next = false;
    bool degrading = false;  // any mechanism with a nonzero loss

    // The epoch being built.
    std::int64_t dN = 0;
    bool end_on_replacement = false;
    bool end_on_horizon = false;
    ActivityProfile a_pred;
    double err = 0.0;
    int rejections = 0;
    int epoch_solves = 0;
    int epoch_cycles = 0;
    bool epoch_css = true;
    std::chrono::steady_clock::time_point epoch_t0;
    std::optional<Point> predicted;  // Heun: the CSS at the prediction

    // The solve in progress.
    ActivityProfile solve_activity;
    std::set<std::string> health_noted;
    std::chrono::steady_clock::time_point run_t0;

    Impl(Simulation& s, LifetimeOptions o) : sim(s), opt(std::move(o)) {}

    // ---- helpers ------------------------------------------------------------

    void Fail(const std::string& why) {
      res.status = RunStatus::Failed;
      res.message = why;
      phase = Phase::Done;
    }

    std::string Label(const DegradationCycleResult::Target& t) const {
      return (t.adsorbent_label.empty() ? std::to_string(t.adsorbent) : t.adsorbent_label) + "/" + t.target;
    }

    // The mechanisms of each target, with the key Simulation::Degradation
    // gives their loss under and their order (0 for an expression of `a`).
    void CollectMechanisms(const DegradationCycleResult& loss) {
      mechanisms.clear();
      labels.clear();
      res.targets.clear();
      res.target_keys.clear();
      for (const auto& tr : loss.targets) {
        const Key key{tr.adsorbent, tr.target};
        const Adsorbent& ads = sim.Data().adsorbent_directory.Get(tr.adsorbent);
        const auto& list = ads.degradation_.mechanisms_;
        std::vector<std::pair<std::string, double>> out;
        for (const auto& m : list) {
          if (m.target_ != tr.target) continue;
          int same = 0;
          for (const auto& o : list)
            if (o.name_ == m.name_) ++same;
          const std::string name = same > 1 ? m.name_ + " #" + std::to_string(m.id_) : m.name_;
          const double order = m.ReadsActivity() ? 0.0 : std::max(0.0, m.activity_order_.Get());
          out.emplace_back(name, order);
        }
        mechanisms[key] = std::move(out);
        const std::string label = Label(tr);
        labels[key] = label;
        res.targets.push_back(label);
        res.target_keys[label] = key;
      }
    }

    // The coefficients C = L / a^n of a CSS.
    Coefficients CoefficientsOf(const Point& p) const {
      Coefficients out;
      for (const auto& tr : p.loss.targets) {
        const Key key{tr.adsorbent, tr.target};
        const auto mit = mechanisms.find(key);
        if (mit == mechanisms.end()) continue;
        TargetCoefficients tc;
        tc.mass = tr.solid_mass;
        const auto& mechs = mit->second;
        bool same = true;
        for (const auto& [name, order] : mechs)
          if (order != mechs.front().second) same = false;
        const std::size_t cells = tr.loss_per_cell.size();
        tc.C.assign(cells, {});
        const auto ait = p.activity.find(tr.adsorbent);
        const std::vector<double>* act = nullptr;
        if (ait != p.activity.end()) {
          const auto t2 = ait->second.find(tr.target);
          if (t2 != ait->second.end()) act = &t2->second;
        }
        if (mechs.empty()) {
          out[key] = std::move(tc);
          continue;
        }
        // Shares of the mechanisms (bed means) when their orders differ.
        std::vector<double> share(mechs.size(), 0.0);
        if (!same) {
          double total = 0.0;
          for (std::size_t m = 0; m < mechs.size(); ++m) {
            const auto it = tr.loss_by_mechanism.find(mechs[m].first);
            share[m] = it != tr.loss_by_mechanism.end() ? std::max(0.0, it->second) : 0.0;
            total += share[m];
          }
          for (auto& s : share) s = total > 0.0 ? s / total : 1.0 / static_cast<double>(mechs.size());
          tc.n.clear();
          for (const auto& [name, order] : mechs) tc.n.push_back(order);
        } else {
          tc.n = {mechs.front().second};
        }
        for (std::size_t j = 0; j < cells; ++j) {
          const double a = act && j < act->size() ? (*act)[j] : (j < tr.activity.size() ? tr.activity[j] : 1.0);
          const double L = std::max(0.0, tr.loss_per_cell[j]);
          if (same) {
            const double n = tc.n.front();
            tc.C[j] = {a > 0.0 ? L / (n == 0.0 ? 1.0 : std::pow(a, n)) : 0.0};
          } else {
            std::vector<double> c(mechs.size(), 0.0);
            for (std::size_t m = 0; m < mechs.size(); ++m) {
              const double n = tc.n[m];
              c[m] = a > 0.0 ? L * share[m] / (n == 0.0 ? 1.0 : std::pow(a, n)) : 0.0;
            }
            tc.C[j] = std::move(c);
          }
        }
        out[key] = std::move(tc);
      }
      return out;
    }

    static Coefficients Average(const Coefficients& a, const Coefficients& b) {
      Coefficients out = a;
      for (auto& [key, tc] : out) {
        const auto it = b.find(key);
        if (it == b.end()) continue;
        for (std::size_t j = 0; j < tc.C.size() && j < it->second.C.size(); ++j)
          for (std::size_t m = 0; m < tc.C[j].size() && m < it->second.C[j].size(); ++m)
            tc.C[j][m] = 0.5 * (tc.C[j][m] + it->second.C[j][m]);
      }
      return out;
    }

    static ActivityProfile Predict(const ActivityProfile& a, const Coefficients& coeffs, double cycles) {
      ActivityProfile out = a;
      for (const auto& [key, tc] : coeffs) {
        auto ait = out.find(key.first);
        if (ait == out.end()) continue;
        auto tit = ait->second.find(key.second);
        if (tit == ait->second.end()) continue;
        auto& v = tit->second;
        for (std::size_t j = 0; j < v.size() && j < tc.C.size(); ++j) {
          if (j >= tc.mass.size() || !(tc.mass[j] > 0.0)) continue;
          v[j] = AdvanceActivity(v[j], tc.C[j], tc.n, cycles);
        }
      }
      return out;
    }

    double MaxChange(const ActivityProfile& a, const ActivityProfile& b, const Coefficients& coeffs) const {
      double m = 0.0;
      for (const auto& [key, tc] : coeffs) {
        const auto& va = a.at(key.first).at(key.second);
        const auto& vb = b.at(key.first).at(key.second);
        for (std::size_t j = 0; j < va.size() && j < vb.size() && j < tc.mass.size(); ++j)
          if (tc.mass[j] > 0.0) m = std::max(m, std::abs(va[j] - vb[j]));
      }
      return m;
    }

    std::map<std::string, double> Means(const ActivityProfile& a) const {
      std::map<std::string, double> out;
      for (const auto& [key, label] : labels) {
        const auto ait = a.find(key.first);
        if (ait == a.end()) continue;
        const auto tit = ait->second.find(key.second);
        if (tit == ait->second.end()) continue;
        out[label] = MeanOf(tit->second, MassOf(key));
      }
      return out;
    }

    const std::vector<double>& MassOf(const Key& key) const {
      static const std::vector<double> none;
      for (const auto& tr : cur.loss.targets)
        if (tr.adsorbent == key.first && tr.target == key.second) return tr.solid_mass;
      return none;
    }

    static double MinOf(const std::map<std::string, double>& m) {
      double v = std::numeric_limits<double>::quiet_NaN();
      for (const auto& [k, x] : m)
        if (!(v <= x)) v = x;
      return v;
    }

    bool AnyLoss(const Coefficients& coeffs) const {
      for (const auto& [key, tc] : coeffs)
        for (std::size_t j = 0; j < tc.C.size(); ++j)
          if (j < tc.mass.size() && tc.mass[j] > 0.0)
            for (double c : tc.C[j])
              if (c > 0.0) return true;
      return false;
    }

    LifetimeCycleTotals TotalsOf(const std::vector<KPIRecord>& kpis) const {
      LifetimeCycleTotals out;
      const EquationLog& log = sim.Log();
      const int c = sim.LastCycle();
      out.cycle_time = c >= 0 ? log.sys_data.CycleTime(c) : 0.0;
      const double mass = log.sys_data.adsorbent_mass;
      auto finite = [](double v) { return std::isfinite(v) ? v : 0.0; };
      for (const auto& k : kpis) {
        double product = 0.0;
        if (k.valid && std::isfinite(k.productivity_mass)) product = k.productivity_mass * mass * out.cycle_time;
        out.product_kg[k.component] = product;
        out.electrical_J[k.component] = k.valid ? finite(k.energy_consumption) * product : 0.0;
        out.thermal_J[k.component] = k.valid ? finite(k.thermal_energy) * product : 0.0;
        out.cooling_J[k.component] = k.valid ? finite(k.cooling_duty) * product : 0.0;
      }
      return out;
    }

    // ---- solves ---------------------------------------------------------------

    bool StartSolve(const ActivityProfile* activity, const CycleState* warm, Purpose p) {
      purpose = p;
      ++res.css_solves;
      ++epoch_solves;
      bool ok;
      auto forward = opt.on_message;
      const LogLevel level = opt.log_level;
      SolverMessageCallback cb;
      if (forward) cb = [forward](LogLevel l, const std::string& m) { forward(l, m); };
      if (warm) {
        CycleState s = *warm;
        if (activity) {
          s.activity = *activity;
          solve_activity = *activity;
        }
        ok = sim.Start(level, cb, &s);
      } else {
        solve_activity.clear();
        ok = sim.Start(level, cb, nullptr);
      }
      if (!ok) {
        Fail("the CSS solve could not start: " + sim.LastResult().message);
        return false;
      }
      phase = Phase::Solving;
      return true;
    }

    // The finished solve as a Point; false (and Failed) when it did not end well.
    bool FinishSolve(Point& out) {
      const RunResult& r = sim.LastResult();
      if (r.status == RunStatus::Cancelled) {
        res.status = RunStatus::Cancelled;
        res.message = "lifetime run cancelled";
        phase = Phase::Done;
        return false;
      }
      if (!r.Ok() || !sim.HasFinalState()) {
        Fail("a CSS solve failed at t = " + std::to_string(t) + " years: " + r.message);
        return false;
      }
      out.state = sim.FinalState();
      out.kpis = sim.KPIs(-1);
      out.loss = sim.Degradation(-1);
      out.totals = TotalsOf(out.kpis);
      out.css = r.css_reached;
      out.cycles = r.cycles_run;
      res.css_cycles += r.cycles_run;
      epoch_cycles += r.cycles_run;
      if (!r.css_reached) epoch_css = false;
      // Run-health warnings of the solves (run_health.h), once per check.
      for (const auto& w : r.health_warnings) {
        if (!health_noted.insert(w.code).second) continue;
        res.notes.push_back("run health " + w.code + " in the CSS solve at t = " + std::to_string(t) +
                            " years: " + w.message);
      }
      if (!solve_activity.empty()) {
        out.activity = solve_activity;
      } else {
        out.activity.clear();
        for (const auto& tr : out.loss.targets) out.activity[tr.adsorbent][tr.target] = tr.activity;
      }
      return true;
    }

    // ---- the driver -----------------------------------------------------------

    bool Begin() {
      res = LifetimeResult{};
      res.status = RunStatus::Running;
      health_noted.clear();
      UserData& d = sim.Data();
      std::string err_text;
      if (!d.EvaluateAllExpressions(err_text)) {
        Fail("expression evaluation failed: " + err_text);
        return false;
      }
      res.settings = d.lifetime;
      if (opt.replacement_rule) res.settings.replacement_rule = *opt.replacement_rule;
      if (opt.integrator) res.settings.integrator = *opt.integrator;
      rule = res.settings.replacement_rule;
      heun = res.settings.integrator == LifetimeIntegrator::Heun;
      delta = res.settings.max_activity_change;
      const CostEstimator& cost = d.cost_estimator;
      H = cost.plant_life_years;
      S = static_cast<double>(cost.operating_days_per_year) * 86400.0;
      interval = rule == LifetimeReplacementRule::Interval ? cost.adsorbent_replacement_years : 0.0;
      res.horizon_years = H;
      res.interval_years = interval;
      res.operating_seconds_per_year = S;
      if (!(H > 0.0) || !std::isfinite(H)) {
        Fail("the plant life (cost.plant_life_years) must be positive");
        return false;
      }
      if (!(S > 0.0)) {
        Fail("the operating days per year (cost.operating_days_per_year) must be positive");
        return false;
      }
      if (!(delta > 0.0) || !(delta < 1.0)) {
        Fail("lifetime.max_activity_change must be in (0, 1)");
        return false;
      }
      if (!(res.settings.max_epoch_years > 0.0)) {
        Fail("lifetime.max_epoch_years must be positive");
        return false;
      }
      if (rule == LifetimeReplacementRule::Threshold &&
          !(res.settings.capacity_threshold > 0.0 && res.settings.capacity_threshold < 1.0)) {
        Fail("lifetime.capacity_threshold must be in (0, 1)");
        return false;
      }
      run_t0 = std::chrono::steady_clock::now();
      t = 0.0;
      N = 0;
      life = 0;
      res.lives_simulated = 1;
      NewEpochCounters();
      return StartSolve(nullptr, nullptr, Purpose::First);
    }

    void NewEpochCounters() {
      rejections = 0;
      epoch_solves = 0;
      epoch_cycles = 0;
      epoch_css = true;
      err = 0.0;
      predicted.reset();
      epoch_t0 = std::chrono::steady_clock::now();
    }

    // The whole number of cycles nearest to `years` of operation.
    std::int64_t CyclesFor(double years, double cycle_time) const {
      if (!(cycle_time > 0.0)) return 1;
      const double x = years * S / cycle_time;
      if (!(x < static_cast<double>(kMaxCycles))) return kMaxCycles;
      return static_cast<std::int64_t>(std::llround(x));
    }

    double NextReplacementTime() const {
      if (rule != LifetimeReplacementRule::Interval || !(interval > 0.0) || !degrading_any()) return H + 1.0;
      return (life + 1) * interval;
    }

    bool degrading_any() const { return !mechanisms.empty(); }

    double MinMean(const ActivityProfile& a) const { return MinOf(Means(a)); }

    // Choose dN for the epoch from the current CSS; sets the flags.
    void Plan() {
      const double tc = cur.totals.cycle_time;
      end_on_replacement = false;
      end_on_horizon = false;
      std::int64_t cap = std::max<std::int64_t>(1, CyclesFor(res.settings.max_epoch_years, tc));
      if (opt.fixed_cycles > 0) {
        cap = std::min(cap, opt.fixed_cycles);
      } else if (degrading) {
        // The largest dN whose predicted change stays within delta (the
        // change grows with dN).
        auto change = [&](std::int64_t n) { return MaxChange(cur.activity, Predict(cur.activity, cur_coeffs, double(n)), cur_coeffs); };
        if (change(cap) > delta) {
          std::int64_t lo = 1, hi = cap;  // change(lo) may exceed delta: then one cycle
          if (change(1) > delta) {
            cap = 1;
          } else {
            while (hi - lo > 1) {
              const std::int64_t mid = lo + (hi - lo) / 2;
              if (change(mid) <= delta) lo = mid; else hi = mid;
            }
            cap = lo;
          }
        }
      }
      dN = cap;
      // An epoch that would end just short of a replacement or the horizon
      // (within one cycle or 1 %) is stretched onto it: no sliver epoch.
      // Fixed epochs stay exact.
      const std::int64_t slack = opt.fixed_cycles > 0 ? std::int64_t{0} : std::max<std::int64_t>(1, dN / 100);
      const double t_rep = NextReplacementTime();
      if (t_rep < H - 1e-12) {
        const double x = (t_rep - t) * S / std::max(tc, 1e-300);
        const std::int64_t n_rep = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(std::min(x, double(kMaxCycles)))));
        if (n_rep <= dN + slack) {
          dN = n_rep;
          end_on_replacement = true;
        }
      }
      {
        const double x = (H - t) * S / std::max(tc, 1e-300);
        const std::int64_t n_h = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::ceil(std::min(x, double(kMaxCycles)) - 1e-9)));
        if (n_h <= dN + slack) {
          dN = n_h;
          end_on_horizon = true;
          end_on_replacement = false;
        }
      }
      if (rule == LifetimeReplacementRule::Threshold && degrading) {
        const double thr = res.settings.capacity_threshold;
        auto below = [&](std::int64_t n) { return MinMean(Predict(cur.activity, cur_coeffs, double(n))) < thr; };
        if (below(dN)) {
          std::int64_t lo = 0, hi = dN;  // below(hi) holds; find the smallest
          while (hi - lo > 1) {
            const std::int64_t mid = lo + (hi - lo) / 2;
            if (below(mid)) hi = mid; else lo = mid;
          }
          dN = std::max<std::int64_t>(1, hi);
          end_on_replacement = true;
          end_on_horizon = false;
        }
      }
    }

    // Starts the epoch from `cur`: plan, predict and solve (or close it
    // directly when nothing degrades).
    void StartEpoch() {
      if (static_cast<int>(res.epochs.size()) >= opt.max_epochs) {
        Fail("the lifetime run needed more than " + std::to_string(opt.max_epochs) + " epochs");
        return;
      }
      Plan();
      a_pred = Predict(cur.activity, cur_coeffs, double(dN));
      if (!degrading) {
        // Nothing changes: the end is the start, no solve.
        Point same = cur;
        CloseEpoch(std::move(same));
        return;
      }
      StartSolve(&a_pred, &cur.state, heun ? Purpose::Predict : Purpose::End);
    }

    void OnPredicted(Point q) {
      const Coefficients c_end = CoefficientsOf(q);
      const ActivityProfile a_corr = Predict(cur.activity, Average(cur_coeffs, c_end), double(dN));
      err = MaxChange(a_corr, a_pred, cur_coeffs);
      if (opt.fixed_cycles <= 0 && err > delta / 10.0 && dN > 1) {
        ++rejections;
        ++res.rejected_epochs;
        dN = std::max<std::int64_t>(1, dN / 2);
        end_on_replacement = false;
        end_on_horizon = false;
        a_pred = Predict(cur.activity, cur_coeffs, double(dN));
        StartSolve(&a_pred, &cur.state, Purpose::Predict);
        return;
      }
      predicted = std::move(q);
      StartSolve(&a_corr, &predicted->state, Purpose::End);
    }

    void CloseEpoch(Point end) {
      LifetimeEpoch e;
      e.life = life;
      e.t_start_years = t;
      e.cycle_start = N;
      e.cycles = dN;
      e.cycle_time = cur.totals.cycle_time;
      e.replacement_before = replaced_before_next;
      e.activity = cur.activity;
      e.activity_end = end.activity;
      e.mean_activity = Means(cur.activity);
      e.mean_activity_end = Means(end.activity);
      e.kpis = cur.kpis;
      e.loss = cur.loss;
      e.start = cur.totals;
      e.end = end.totals;
      e.error_estimate = err;
      e.rejections = rejections;
      e.css_solves = epoch_solves;
      e.css_cycles = epoch_cycles;
      e.css_reached = epoch_css && cur.css && end.css;
      e.wall_time_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - epoch_t0).count();
      const double tc = 0.5 * (cur.totals.cycle_time + end.totals.cycle_time);
      double t_end = t + static_cast<double>(dN) * tc / S;
      if (end_on_horizon) t_end = H;  // within one cycle by construction
      e.t_end_years = t_end;
      if (!e.css_reached)
        res.notes.push_back("epoch " + std::to_string(res.epochs.size()) + " (t = " + std::to_string(t) +
                            " years): a CSS solve stopped at the deck's number of cycles before the CSS");
      res.epochs.push_back(std::move(e));
      replaced_before_next = false;
      t = t_end;
      N += dN;
      const bool replace = end_on_replacement;
      cur = std::move(end);
      cur_coeffs = CoefficientsOf(cur);
      NewEpochCounters();
      Report();
      if (phase == Phase::Done) return;
      if (end_on_horizon || t >= H - 1e-12) {
        Finish();
        return;
      }
      if (replace || (rule == LifetimeReplacementRule::Threshold && degrading &&
                      MinMean(cur.activity) < res.settings.capacity_threshold)) {
        Replace();
        return;
      }
      StartEpoch();
    }

    void Report() {
      if (!opt.progress) return;
      LifetimeProgress p;
      p.t_years = t;
      p.horizon_years = H;
      p.epochs = static_cast<int>(res.epochs.size());
      p.css_solves = res.css_solves;
      p.fraction = H > 0.0 ? std::min(1.0, t / H) : 0.0;
      if (!opt.progress(p)) {
        res.status = RunStatus::Cancelled;
        res.message = "lifetime run cancelled";
        phase = Phase::Done;
      }
    }

    void Replace() {
      LifetimeReplacement r;
      r.t_years = t;
      r.life = life;
      r.mean_activity = Means(cur.activity);
      r.min_mean_activity = MinOf(r.mean_activity);
      res.replacements.push_back(r);

      // Interval rule: every later life is the first one again.
      if (rule == LifetimeReplacementRule::Interval && opt.reuse_lives && life == 0) {
        CopyLives();
        Finish();
        return;
      }
      ActivityProfile a = cur.activity;
      for (const auto& [id, targets] : fresh)
        for (const auto& [target, values] : targets) a[id][target] = values;
      ++life;
      ++res.lives_simulated;
      replaced_before_next = true;
      StartSolve(&a, &cur.state, Purpose::Replaced);
    }

    void OnReplaced(Point p) {
      cur = std::move(p);
      cur_coeffs = CoefficientsOf(cur);
      if (rule == LifetimeReplacementRule::Threshold &&
          !(MinMean(cur.activity) >= res.settings.capacity_threshold)) {
        Fail("the fresh sorbent's bed-mean activity is below lifetime.capacity_threshold");
        return;
      }
      StartEpoch();
    }

    void CopyLives() {
      const std::vector<LifetimeEpoch> first = res.epochs;
      if (first.empty()) return;
      const double T = first.back().t_end_years;
      const std::int64_t cycles = N;
      const LifetimeReplacement rep = res.replacements.back();
      if (!(T > 0.0)) return;
      // A life is a whole number of cycles, so copying it k times would drift
      // from k x interval by k x (T - interval). Instead, the k-th
      // replacement is placed at the cycle nearest to k x interval and the
      // life in between gets the cycles that remain (it can differ from the
      // first life by one cycle). A life or a replacement within one cycle of
      // the horizon is not one.
      const double tol = OneCycleYears();
      const double tc0 = T * S / static_cast<double>(cycles);  // mean cycle time of the first life [s]
      std::vector<std::int64_t> M{0, cycles};                  // M[k]: cycle of the k-th replacement
      auto cycle_of = [&](std::size_t k) {
        while (M.size() <= k) {
          const std::int64_t m = static_cast<std::int64_t>(std::llround(static_cast<double>(M.size()) * interval * S / tc0));
          M.push_back(std::max<std::int64_t>(M.back() + 1, m));
        }
        return M[k];
      };
      auto time_of = [&](std::size_t k) { return k == 1 ? T : static_cast<double>(cycle_of(k)) * tc0 / S; };
      for (int k = 1; time_of(k) < H - tol; ++k) {
        ++res.lives_copied;
        const double t_k = time_of(k);
        const double t_next = time_of(k + 1);
        const bool replaced_at_end = t_next < H - tol;
        const std::int64_t life_cycles = cycle_of(k + 1) - cycle_of(k);
        for (std::size_t i = 0; i < first.size(); ++i) {
          LifetimeEpoch e = first[i];
          e.life = k;
          e.copied = true;
          e.t_start_years += t_k;
          e.t_end_years += t_k;
          e.cycle_start += cycle_of(k);
          e.replacement_before = i == 0;
          e.css_solves = 0;
          e.css_cycles = 0;
          e.rejections = 0;
          e.wall_time_s = 0.0;
          if (replaced_at_end && i + 1 == first.size()) {
            // The life ends at the next replacement: its cycles and end time
            // follow the schedule, not the copy.
            e.cycles = std::max<std::int64_t>(1, e.cycles + life_cycles - cycles);
            e.t_end_years = std::max(t_next, e.t_start_years);
          }
          if (e.t_start_years >= H - 1e-12) break;
          if (e.t_end_years > H) {
            // Cut at the horizon: the cycles pro rata, the end activity
            // interpolated in time.
            const double f = (H - e.t_start_years) / (e.t_end_years - e.t_start_years);
            e.cycles = std::max<std::int64_t>(1, static_cast<std::int64_t>(std::llround(f * static_cast<double>(e.cycles))));
            for (auto& [id, targets] : e.activity_end)
              for (auto& [target, v] : targets) {
                const auto& v0 = e.activity.at(id).at(target);
                for (std::size_t j = 0; j < v.size() && j < v0.size(); ++j) v[j] = v0[j] + f * (v[j] - v0[j]);
              }
            for (auto& [label, m] : e.mean_activity_end) {
              const double m0 = e.mean_activity.count(label) ? e.mean_activity.at(label) : m;
              m = m0 + f * (m - m0);
            }
            e.t_end_years = H;
          }
          res.epochs.push_back(std::move(e));
        }
        if (replaced_at_end) {
          LifetimeReplacement r = rep;
          r.t_years = t_next;
          r.life = k;
          r.copied = true;
          res.replacements.push_back(r);
        }
      }
      // The last life stops within a cycle of the horizon: end it there.
      if (!res.epochs.empty() && res.epochs.back().t_end_years < H && H - res.epochs.back().t_end_years <= tol)
        res.epochs.back().t_end_years = H;
      t = H;
    }

    // One cycle in operating years (the longest cycle of the run).
    double OneCycleYears() const {
      double tc = cur.totals.cycle_time;
      for (const auto& e : res.epochs) tc = std::max({tc, e.start.cycle_time, e.end.cycle_time});
      return S > 0.0 ? tc / S : 0.0;
    }

    void Finish() {
      BuildYearly();
      BuildKpis();
      res.wall_time_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - run_t0).count();
      res.status = RunStatus::Completed;
      std::ostringstream m;
      m << res.epochs.size() << " epoch(s) over " << H << " years, " << res.replacements.size()
        << " replacement(s), " << res.css_solves << " CSS solve(s)";
      res.message = m.str();
      phase = Phase::Done;
    }

    void BuildYearly() {
      LifetimeYearly& y = res.yearly;
      const int years = std::max(1, static_cast<int>(std::ceil(H - 1e-9)));
      y = LifetimeYearly{};
      for (int k = 1; k <= years; ++k) {
        y.years.push_back(k);
        y.operating_years.push_back(std::min(1.0, H - (k - 1)));
      }
      for (const auto& c : res.components) {
        y.product_kg[c].assign(years, 0.0);
        y.electrical_J[c].assign(years, 0.0);
        y.thermal_J[c].assign(years, 0.0);
        y.cooling_J[c].assign(years, 0.0);
      }
      for (const auto& label : res.targets) y.mean_activity[label].assign(years, 0.0);
      y.replacements.assign(years, 0);
      for (const auto& e : res.epochs) {
        const double a = e.t_start_years;
        const double b = std::min(e.t_end_years, H);
        const double span = e.t_end_years - e.t_start_years;
        if (!(b > a) || !(span > 0.0)) continue;
        for (int k = 0; k < years; ++k) {
          const double lo = std::max(a, double(k)), hi = std::min(b, double(k + 1));
          if (!(hi > lo)) continue;
          const double f = (hi - lo) / span;
          const double n = f * static_cast<double>(e.cycles);
          for (const auto& c : res.components) {
            auto avg = [&](const std::map<std::string, double>& s, const std::map<std::string, double>& t2) {
              const double x = s.count(c) ? s.at(c) : 0.0;
              const double z = t2.count(c) ? t2.at(c) : x;
              return 0.5 * (x + z);
            };
            y.product_kg[c][k] += n * avg(e.start.product_kg, e.end.product_kg);
            y.electrical_J[c][k] += n * avg(e.start.electrical_J, e.end.electrical_J);
            y.thermal_J[c][k] += n * avg(e.start.thermal_J, e.end.thermal_J);
            y.cooling_J[c][k] += n * avg(e.start.cooling_J, e.end.cooling_J);
          }
          for (const auto& label : res.targets) {
            const double m0 = e.mean_activity.count(label) ? e.mean_activity.at(label) : 1.0;
            const double m1 = e.mean_activity_end.count(label) ? e.mean_activity_end.at(label) : m0;
            // The bed mean over [lo, hi], linear in time across the epoch.
            const double x0 = m0 + (m1 - m0) * (lo - a) / span;
            const double x1 = m0 + (m1 - m0) * (hi - a) / span;
            y.mean_activity[label][k] += 0.5 * (x0 + x1) * (hi - lo);
          }
        }
      }
      for (const auto& label : res.targets)
        for (int k = 0; k < years; ++k)
          if (y.operating_years[k] > 0.0) y.mean_activity[label][k] /= y.operating_years[k];
      // A replacement within one cycle before a year boundary is at the
      // boundary (the cycles round the interval): it belongs to the new year.
      const double tol = OneCycleYears();
      for (const auto& r : res.replacements) {
        const int k = std::min(years - 1, std::max(0, static_cast<int>(std::floor(r.t_years + tol))));
        ++y.replacements[k];
      }
      BuildYearlyCost();
    }

    // The yearly cost columns (lifetime.h, LifetimeYearly). Only the
    // adsorbents with mechanisms are replaced by the run; the others keep the
    // estimator's static replacement charge.
    void BuildYearlyCost() {
      LifetimeYearly& y = res.yearly;
      const UserData& d = sim.Data();
      const CostEstimator& ce = d.cost_estimator;
      // An adsorbent is replaced only when the rule can replace it.
      const std::vector<std::size_t> replaced =
          rule == LifetimeReplacementRule::None ? std::vector<std::size_t>{} : degrading_ids;
      const CostEstimator::LifetimeCostBasis basis = ce.CalculateLifetimeCostBasis(d.bed, d.adsorbent_directory, replaced);
      ComputeLifetimeCost(y, res.components, basis, ce.discount_rate);
      // The net removal (solver/emissions.h) on the same schedule.
      const LifetimeEmissionBasis eb = CalculateLifetimeEmissionBasis(d, replaced);
      res.emissions = ComputeLifetimeEmissions(y, res.components, eb, ce.discount_rate);
    }

    void BuildKpis() {
      auto& k = res.kpis;
      k.clear();
      const double nan = std::numeric_limits<double>::quiet_NaN();
      double cycles = 0.0;
      for (const auto& e : res.epochs) {
        const double span = e.t_end_years - e.t_start_years;
        const double b = std::min(e.t_end_years, H);
        if (span > 0.0 && b > e.t_start_years) cycles += (b - e.t_start_years) / span * static_cast<double>(e.cycles);
      }
      const double seconds = H * S;
      const CostEstimator& ce = sim.Data().cost_estimator;
      const int units = std::max(1, ce.vessel_count * ce.train_count);
      bool first = true;
      for (const auto& c : res.components) {
        double product = 0.0, el = 0.0, th = 0.0;
        for (double v : res.yearly.product_kg[c]) product += v;
        for (double v : res.yearly.electrical_J[c]) el += v;
        for (double v : res.yearly.thermal_J[c]) th += v;
        const double prod_life = adsorbent_mass > 0.0 && seconds > 0.0 ? product / (adsorbent_mass * seconds) : nan;
        const double e_kg = product > 0.0 ? el / product : nan;
        const double th_kg = product > 0.0 ? th / product : nan;
        k[c + ".productivity_life"] = prod_life;
        k[c + ".energy_per_kg_life"] = e_kg;
        k[c + ".thermal_per_kg_life"] = th_kg;
        k[c + ".product_kg"] = product;
        const auto& cum = res.yearly.cost_per_kg_cumulative[c];
        const auto& cum_u = res.yearly.cost_per_kg_cumulative_undiscounted[c];
        const double cost_kg = cum.empty() ? nan : cum.back();
        const double cost_kg_u = cum_u.empty() ? nan : cum_u.back();
        k[c + ".cost_per_kg_life"] = cost_kg;
        k[c + ".cost_per_kg_life_undiscounted"] = cost_kg_u;
        // Net removal: year 0 (first fill, construction) plus every year.
        double net = nan, net_eff = nan, ncrc = nan, ncrc_u = nan;
        const auto& net_y = res.yearly.net_removal_kg[c];
        if (!net_y.empty() && std::isfinite(net_y.front())) {
          net = -res.emissions.year0_kg;
          for (double v : net_y) net += v;
          const double plant_product = product * static_cast<double>(units);
          net_eff = plant_product > 0.0 ? net / plant_product : nan;
          const auto& nc = res.yearly.ncrc_cumulative[c];
          const auto& nc_u = res.yearly.ncrc_cumulative_undiscounted[c];
          ncrc = nc.empty() ? nan : nc.back();
          ncrc_u = nc_u.empty() ? nan : nc_u.back();
        }
        k[c + ".net_removed_kg_life"] = net;
        k[c + ".net_removal_efficiency_life"] = net_eff;
        k[c + ".ncrc_life"] = ncrc;
        k[c + ".ncrc_life_undiscounted"] = ncrc_u;
        if (first) {
          k["productivity_life"] = prod_life;
          k["energy_per_kg_life"] = e_kg;
          k["thermal_per_kg_life"] = th_kg;
          k["product_kg"] = product;
          k["cost_per_kg_life"] = cost_kg;
          k["cost_per_kg_life_undiscounted"] = cost_kg_u;
          k["net_removed_kg_life"] = net;
          k["net_removal_efficiency_life"] = net_eff;
          k["ncrc_life"] = ncrc;
          k["ncrc_life_undiscounted"] = ncrc_u;
          first = false;
        }
      }
      if (first) {
        k["productivity_life"] = nan;
        k["energy_per_kg_life"] = nan;
        k["thermal_per_kg_life"] = nan;
        k["product_kg"] = nan;
        k["cost_per_kg_life"] = nan;
        k["cost_per_kg_life_undiscounted"] = nan;
        k["net_removed_kg_life"] = nan;
        k["net_removal_efficiency_life"] = nan;
        k["ncrc_life"] = nan;
        k["ncrc_life_undiscounted"] = nan;
      }
      const double n_rep = static_cast<double>(res.replacements.size());
      k["replacements"] = n_rep;
      k["sorbent_used_kg"] = adsorbent_mass + n_rep * degrading_mass;
      double mean = 0.0;
      for (const auto& r : res.replacements) mean += r.min_mean_activity;
      k["mean_capacity_at_replacement"] = n_rep > 0.0 ? mean / n_rep : nan;
      k["operating_years"] = H;
      k["cycles"] = cycles;
    }

    // ---- solve outcomes -------------------------------------------------------

    void OnSolved() {
      Point p;
      if (!FinishSolve(p)) return;
      switch (purpose) {
        case Purpose::First: {
          res.first_solve_limits = sim.OperatingLimits(-1);
          res.first_solve_health = sim.LastResult().health_warnings;
          res.first_solve_css = sim.LastResult().css_reached;
          CollectMechanisms(p.loss);
          fresh = p.activity;
          const EquationLog& log = sim.Log();
          adsorbent_mass = log.sys_data.adsorbent_mass;
          degrading_mass = 0.0;
          std::set<std::size_t> ids;
          for (const auto& tr : p.loss.targets) ids.insert(tr.adsorbent);
          degrading_ids.assign(ids.begin(), ids.end());
          for (std::size_t id : ids)
            for (const auto& tr : p.loss.targets)
              if (tr.adsorbent == id) {
                for (double m : tr.solid_mass) degrading_mass += m;
                break;
              }
          res.components.clear();
          for (const auto& kr : p.kpis) res.components.push_back(kr.component);
          cur = std::move(p);
          cur_coeffs = CoefficientsOf(cur);
          degrading = AnyLoss(cur_coeffs);
          if (!degrading && !mechanisms.empty())
            res.notes.push_back("no degradation target lost activity at the first CSS: the activity stays constant");
          if (rule == LifetimeReplacementRule::Threshold && degrading &&
              !(MinMean(cur.activity) >= res.settings.capacity_threshold)) {
            Fail("the fresh sorbent's bed-mean activity is below lifetime.capacity_threshold");
            return;
          }
          StartEpoch();
          break;
        }
        case Purpose::Predict:
          OnPredicted(std::move(p));
          break;
        case Purpose::End:
          CloseEpoch(std::move(p));
          break;
        case Purpose::Replaced:
          OnReplaced(std::move(p));
          break;
      }
    }
  };

  Lifetime::Lifetime(Simulation& sim, LifetimeOptions options)
      : impl_(std::make_unique<Impl>(sim, std::move(options))) {}

  Lifetime::~Lifetime() {
    if (impl_ && impl_->phase == Impl::Phase::Solving && impl_->sim.IsRunning()) impl_->sim.Stop();
  }

  bool Lifetime::Start() {
    if (impl_->sim.IsRunning()) throw std::logic_error("a chunked run is already in progress");
    impl_->phase = Impl::Phase::Idle;
    try {
      return impl_->Begin();
    } catch (const std::exception& e) {
      impl_->Fail(std::string("the lifetime run failed: ") + e.what());
      return false;
    }
  }

  RunStatus Lifetime::Advance(int max_time_ms) {
    Impl& d = *impl_;
    const auto t0 = std::chrono::steady_clock::now();
    try {
      while (d.phase == Impl::Phase::Solving) {
        const auto used = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
        const int left = static_cast<int>(std::max<long long>(1, max_time_ms - used));
        const RunStatus st = d.sim.Advance(left);
        if (st == RunStatus::Running) {
          if (std::chrono::steady_clock::now() - t0 >= std::chrono::milliseconds(max_time_ms)) break;
          continue;
        }
        d.phase = Impl::Phase::Idle;
        d.OnSolved();
        if (std::chrono::steady_clock::now() - t0 >= std::chrono::milliseconds(max_time_ms)) break;
      }
    } catch (const std::exception& e) {
      d.Fail(std::string("the lifetime run failed: ") + e.what());
    }
    if (d.phase == Impl::Phase::Done && d.res.status == RunStatus::Running) d.res.status = RunStatus::Completed;
    return d.res.status;
  }

  void Lifetime::Stop() {
    Impl& d = *impl_;
    if (d.phase == Impl::Phase::Done) return;
    if (d.sim.IsRunning()) d.sim.Stop();
    d.res.status = RunStatus::Cancelled;
    d.res.message = "lifetime run cancelled";
    d.phase = Impl::Phase::Done;
  }

  bool Lifetime::IsRunning() const { return impl_->phase == Impl::Phase::Solving; }

  double Lifetime::ProgressPercent() const {
    const Impl& d = *impl_;
    if (d.phase == Impl::Phase::Done && d.res.status == RunStatus::Completed) return 100.0;
    return d.H > 0.0 ? 100.0 * std::min(1.0, d.t / d.H) : 0.0;
  }

  const LifetimeResult& Lifetime::Result() const { return impl_->res; }

  LifetimeResult RunLifetime(Simulation& sim, const LifetimeOptions& options) {
    Lifetime life(sim, options);
    if (life.Start()) {
      while (life.Advance(1 << 30) == RunStatus::Running) {
      }
    }
    return life.Result();
  }

}  // namespace adsim
