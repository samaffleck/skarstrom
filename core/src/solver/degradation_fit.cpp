/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/solver/degradation_fit.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

#include <Eigen/Dense>
#include <dlib/global_optimization.h>

#include "adsim/math/constants.h"

namespace adsim {
namespace degfit {

namespace {

constexpr const char* kActivityOrder = "activity_order";
constexpr const char* kRatePrefix = "rate.";

std::string Number(double v) {
  std::ostringstream ss;
  ss << v;
  return ss.str();
}

std::string SeriesLabel(const Series& s, size_t i) {
  return s.name.empty() ? "series " + std::to_string(i + 1) : "series '" + s.name + "'";
}

// "pre_exp_factor" -> "rate.pre_exp_factor"; "activity_order" stays.
std::string Canonical(const std::string& leaf) {
  if (leaf == kActivityOrder || leaf.rfind(kRatePrefix, 0) == 0) return leaf;
  return kRatePrefix + leaf;
}

double TotalPressure(const Series& s) {
  double sum = 0.0;
  for (const auto& [c, p] : s.partial_pressure) sum += p;
  if (s.pressure > 0.0) return s.pressure;
  return std::max(1e5, sum);
}

double ReferenceTemperature(const std::vector<Series>& data) {
  double sum = 0.0;
  for (const auto& s : data) sum += s.temperature;
  return std::round(100.0 * sum / static_cast<double>(data.size())) / 100.0;
}

// Creates the map entries and LHHW terms a rate leaf names, so that
// ReactionRateFields lists it.
void EnsureLeaf(IReactionRate* rate, const std::string& leaf) {
  static const std::regex order_re(R"(^order\[(.+)\]$)");
  static const std::regex den_re(R"(^denominator\[(\d+)\]\.(.*)$)");
  static const std::regex ads_re(R"(^adsorption\[(\d+)\]\.(.*)$)");
  static const std::regex exp_re(R"(^exponent\[(.+)\]$)");
  std::smatch m;
  if (std::regex_match(leaf, m, order_re)) {
    if (auto* r = dynamic_cast<PowerLawRate*>(rate)) r->order_.try_emplace(m[1].str(), 1.0);
    if (auto* r = dynamic_cast<LhhwRate*>(rate)) r->order_.try_emplace(m[1].str(), 1.0);
    return;
  }
  auto* lhhw = dynamic_cast<LhhwRate*>(rate);
  if (!lhhw || !std::regex_match(leaf, m, den_re)) return;
  const size_t k = std::stoul(m[1].str());
  if (k == 0 || k > 16) return;
  if (lhhw->denominators_.size() < k) lhhw->denominators_.resize(k);
  const std::string rest = m[2].str();
  std::smatch a;
  if (!std::regex_match(rest, a, ads_re)) return;
  const size_t j = std::stoul(a[1].str());
  if (j == 0 || j > 64) return;
  auto& terms = lhhw->denominators_[k - 1].adsorption_;
  if (terms.size() < j) terms.resize(j);
  std::smatch e;
  const std::string tail = a[2].str();
  if (std::regex_match(tail, e, exp_re)) terms[j - 1].exponent_.try_emplace(e[1].str(), 1.0);
}

// A Degradation block with one mechanism and its leaves by name.
struct Model {
  Degradation deg;
  std::string target;
  std::vector<std::pair<std::string, ExpressionParam*>> fields;

  ExpressionParam* Field(const std::string& name) const {
    for (const auto& [n, p] : fields)
      if (n == name) return p;
    return nullptr;
  }
};

std::unique_ptr<Model> MakeModel(const MechanismSpec& spec, const std::vector<std::string>& extra_leaves = {}) {
  ReactionRateType type;
  if (spec.kind == "power_law") type = ReactionRateType::PowerLaw;
  else if (spec.kind == "lhhw") type = ReactionRateType::Lhhw;
  else if (spec.kind == "expression") type = ReactionRateType::Expression;
  else
    throw std::invalid_argument("unknown degradation rate kind '" + spec.kind +
                                "'; expected power_law, lhhw or expression");
  auto model = std::make_unique<Model>();
  model->target = spec.target.empty() ? std::string(kDegradationAllComponents) : spec.target;
  auto& mech = model->deg.Add("Fit", model->target, type);
  mech.basis_ = spec.basis;
  if (auto* e = dynamic_cast<ExpressionRate*>(mech.rate_.get())) {
    if (spec.expression.empty()) throw std::invalid_argument("an expression rate needs its formula (expression)");
    e->expression_.SetExpr(spec.expression);
  } else if (!spec.expression.empty()) {
    throw std::invalid_argument("expression is only used by the expression kind");
  }
  std::vector<std::string> leaves;
  for (const auto& [leaf, v] : spec.values) leaves.push_back(Canonical(leaf));
  for (const auto& leaf : extra_leaves) leaves.push_back(Canonical(leaf));
  for (const auto& leaf : leaves)
    if (leaf != kActivityOrder) EnsureLeaf(mech.rate_.get(), leaf.substr(std::string(kRatePrefix).size()));

  model->fields.emplace_back(kActivityOrder, &mech.activity_order_);
  for (auto& [leaf, p] : ReactionRateFields(mech.rate_.get())) {
    if (leaf == "expression") continue;  // text, not a number
    // An irreversible LHHW rate never reads its equilibrium constant.
    if (type == ReactionRateType::Lhhw && leaf.rfind("equilibrium_", 0) == 0) continue;
    model->fields.emplace_back(kRatePrefix + leaf, p);
  }
  for (const auto& leaf : leaves)
    if (!model->Field(leaf))
      throw std::invalid_argument("unknown parameter '" + leaf + "' for a " + spec.kind + " degradation rate");
  for (const auto& [leaf, v] : spec.values) {
    if (!std::isfinite(v)) throw std::invalid_argument("parameter '" + leaf + "' has a non-finite value");
    *model->Field(Canonical(leaf)) = v;
  }
  if (type == ReactionRateType::Expression) {
    // The formula must evaluate (the names it reads at a placeholder state).
    EvalContext ctx;
    mech.EvaluateExpressions(ctx);
    auto* e = dynamic_cast<ExpressionRate*>(mech.rate_.get());
    if (!e->expression_.LastError().empty())
      throw std::invalid_argument("the expression does not evaluate: " + e->expression_.LastError());
  }
  return model;
}

// The state of a series as the rate law reads it (y and q owned by the caller).
struct SeriesState {
  std::map<std::string, double> y;
  std::map<std::string, double> q;
  ReactionState state;
};

std::vector<SeriesState> MakeStates(const std::vector<Series>& data) {
  std::vector<SeriesState> out(data.size());
  for (size_t i = 0; i < data.size(); ++i) {
    const double P = TotalPressure(data[i]);
    for (const auto& [c, p] : data[i].partial_pressure) out[i].y[c] = p / P;
    out[i].q = data[i].loading;
    out[i].state.T = data[i].temperature;
    out[i].state.P = P;
  }
  // Pointers after the vector is final.
  for (auto& s : out) {
    s.state.y = &s.y;
    s.state.q = &s.q;
  }
  return out;
}

void Predict(const Model& model, const std::vector<Series>& data, const std::vector<SeriesState>& states,
             std::vector<std::vector<double>>& a) {
  a.resize(data.size());
  for (size_t i = 0; i < data.size(); ++i) {
    a[i].resize(data[i].time.size());
    for (size_t k = 0; k < data[i].time.size(); ++k)
      a[i][k] = ActivityAtConstantState(model.deg, model.target, states[i].state, data[i].initial_activity,
                                        data[i].time[k]);
  }
}

size_t DistinctTemperatures(const std::vector<Series>& data) {
  std::vector<double> ts;
  for (const auto& s : data) {
    bool seen = false;
    for (double t : ts) if (std::abs(t - s.temperature) < 0.5) seen = true;
    if (!seen) ts.push_back(s.temperature);
  }
  return ts.size();
}

size_t DistinctPartialPressures(const std::vector<Series>& data, const std::string& c) {
  std::vector<double> ps;
  for (const auto& s : data) {
    auto it = s.partial_pressure.find(c);
    const double p = it == s.partial_pressure.end() ? 0.0 : it->second;
    bool seen = false;
    for (double v : ps) if (std::abs(v - p) <= 1e-6 * std::max(std::abs(v), 1.0)) seen = true;
    if (!seen) ps.push_back(p);
  }
  return ps.size();
}

bool EndsWith(const std::string& s, const std::string& suffix) {
  return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

// The energy that a pre-exponential factor leaf multiplies (empty if none).
std::string PairedEnergy(const Model& model, const std::string& leaf) {
  if (!EndsWith(leaf, "pre_exp_factor")) return {};
  const std::string head = leaf.substr(0, leaf.size() - std::string("pre_exp_factor").size());
  for (const char* e : {"activation_energy", "energy"})
    if (model.Field(head + e)) return head + e;
  return {};
}

// One free parameter as the search sees it.
struct Coord {
  std::string name;
  ExpressionParam* field = nullptr;
  enum class Kind { Linear, Log, LnKRef } kind = Kind::Linear;
  std::string energy;  // LnKRef: the paired energy leaf
  double lo = 0.0, hi = 1.0;  // bounds of z
  double z0 = 0.0;
};

}  // namespace

namespace {

// need_activity = false: a series for Evaluate (times only; activity may be
// empty).
bool CheckSeriesImpl(const std::vector<Series>& data, std::string& err, double tol, bool need_activity) {
  bool ok = true;
  auto fail = [&](const std::string& msg) {
    err += msg + "\n";
    ok = false;
  };
  if (data.empty()) {
    fail("no data: give at least one series of (time, activity) points");
    return false;
  }
  double total_weight = 0.0;
  for (size_t i = 0; i < data.size(); ++i) {
    const Series& s = data[i];
    const std::string who = SeriesLabel(s, i);
    if (s.time.empty() || (need_activity && s.activity.empty())) {
      fail(who + (s.time.empty() ? ": no points (time is empty)" : ": no measured activity"));
      continue;
    }
    if ((need_activity || !s.activity.empty()) && s.time.size() != s.activity.size())
      fail(who + ": " + std::to_string(s.time.size()) + " times but " + std::to_string(s.activity.size()) +
           " activities");
    if (!s.weight.empty() && s.weight.size() != s.time.size())
      fail(who + ": " + std::to_string(s.weight.size()) + " weights for " + std::to_string(s.time.size()) +
           " points");
    if (!(std::isfinite(s.temperature) && s.temperature > 0.0))
      fail(who + ": temperature must be finite and > 0 K, got " + Number(s.temperature));
    if (!std::isfinite(s.pressure) || s.pressure < 0.0)
      fail(who + ": total pressure must be finite and >= 0 Pa, got " + Number(s.pressure));
    double sum = 0.0;
    for (const auto& [c, p] : s.partial_pressure) {
      if (!(std::isfinite(p) && p >= 0.0)) fail(who + ": partial pressure of " + c + " must be finite and >= 0 Pa");
      sum += p;
    }
    if (s.pressure > 0.0 && sum > s.pressure * (1.0 + 1e-9))
      fail(who + ": the partial pressures add to " + Number(sum) + " Pa, more than the total pressure " +
           Number(s.pressure) + " Pa");
    for (const auto& [c, q] : s.loading)
      if (!(std::isfinite(q) && q >= 0.0)) fail(who + ": loading of " + c + " must be finite and >= 0 mol/kg");
    if (!(s.initial_activity > 0.0 && s.initial_activity <= 1.0))
      fail(who + ": initial activity must be in (0, 1], got " + Number(s.initial_activity));
    for (size_t k = 0; k < s.time.size(); ++k)
      if (!(std::isfinite(s.time[k]) && s.time[k] >= 0.0)) {
        fail(who + ": time " + Number(s.time[k]) + " s at point " + std::to_string(k + 1) +
             " must be finite and >= 0");
        break;
      }
    for (size_t k = 0; k < s.activity.size(); ++k) {
      const double a = s.activity[k];
      if (!(std::isfinite(a) && a >= 0.0 && a <= 1.0 + tol)) {
        std::string msg = who + ": activity " + Number(a) + " at point " + std::to_string(k + 1) +
                          " is not a fraction in [0, 1]";
        if (a > 1.0 + tol && a <= 100.0) msg += " (a percentage? divide by 100)";
        fail(msg);
        break;
      }
    }
    for (size_t k = 0; k < s.weight.size(); ++k) {
      if (!(std::isfinite(s.weight[k]) && s.weight[k] >= 0.0)) {
        fail(who + ": weight at point " + std::to_string(k + 1) + " must be finite and >= 0");
        break;
      }
    }
    if (s.weight.empty()) total_weight += static_cast<double>(s.time.size());
    else for (double w : s.weight) total_weight += w;
  }
  if (ok && need_activity && !(total_weight > 0.0)) fail("every weight is 0");
  return ok;
}

}  // namespace

bool CheckSeries(const std::vector<Series>& data, std::string& err, double tol) {
  return CheckSeriesImpl(data, err, tol, true);
}

Degradation BuildDegradation(const MechanismSpec& spec) {
  auto model = MakeModel(spec);
  return std::move(model->deg);
}

std::map<std::string, double> MechanismValues(const MechanismSpec& spec) {
  auto model = MakeModel(spec);
  std::map<std::string, double> out;
  for (const auto& [n, p] : model->fields) out[n] = p->Get();
  return out;
}

bool Evaluate(const MechanismSpec& spec, const std::vector<Series>& data,
              std::vector<std::vector<double>>& activity, std::string& err) {
  if (!CheckSeriesImpl(data, err, std::numeric_limits<double>::infinity(), false)) return false;
  std::unique_ptr<Model> model;
  try {
    model = MakeModel(spec);
  } catch (const std::exception& e) {
    err += std::string(e.what()) + "\n";
    return false;
  }
  const auto states = MakeStates(data);
  Predict(*model, data, states, activity);
  return true;
}

FitResult Fit(const MechanismSpec& spec, const std::vector<Series>& data,
              const std::vector<FreeParameter>& free_in, const Options& opt) {
  FitResult res;
  const double R = constants::kIdealGasConstant;
  {
    std::string err;
    if (!CheckSeries(data, err, opt.activity_tolerance)) {
      res.error = err;
      if (!res.error.empty() && res.error.back() == '\n') res.error.pop_back();
      return res;
    }
  }
  std::unique_ptr<Model> model;
  try {
    std::vector<std::string> extra;
    for (const auto& f : free_in) extra.push_back(f.name);
    model = MakeModel(spec, extra);
  } catch (const std::exception& e) {
    res.error = e.what();
    return res;
  }
  const auto states = MakeStates(data);
  const double t_ref = opt.t_ref > 0.0 ? opt.t_ref : ReferenceTemperature(data);
  res.t_ref = t_ref;

  // Points (flattened) and weights.
  int n = 0;
  for (const auto& s : data) n += static_cast<int>(s.time.size());
  res.n = n;
  std::vector<double> meas, sw;
  meas.reserve(static_cast<size_t>(n));
  sw.reserve(static_cast<size_t>(n));
  for (const auto& s : data)
    for (size_t k = 0; k < s.time.size(); ++k) {
      meas.push_back(s.activity[k]);
      sw.push_back(std::sqrt(s.weight.empty() ? 1.0 : s.weight[k]));
    }

  // Free parameters -> search coordinates.
  std::set<std::string> seen;
  std::vector<Coord> coords;
  for (const auto& f : free_in) {
    Coord c;
    c.name = Canonical(f.name);
    if (!seen.insert(c.name).second) { res.error = "parameter '" + c.name + "' is listed twice"; return res; }
    c.field = model->Field(c.name);
    if (!c.field) { res.error = "unknown parameter '" + c.name + "'"; return res; }
    coords.push_back(c);
  }
  const long p = static_cast<long>(coords.size());
  if (p == 0) { res.error = "no free parameter: name at least one to fit"; return res; }
  if (n < p) {
    res.error = "need at least " + std::to_string(p) + " points to fit " + std::to_string(p) + " free parameters";
    return res;
  }
  // Identifiability that the data alone decide.
  const size_t n_temps = DistinctTemperatures(data);
  for (const auto& c : coords) {
    const bool energy = EndsWith(c.name, "activation_energy") || EndsWith(c.name, ".energy");
    if (energy && n_temps < 2) {
      res.error = "'" + c.name + "' needs series at two or more temperatures; hold it (give its value) or add data";
      return res;
    }
    static const std::regex order_re(R"(^rate\.(?:order|.*exponent)\[(.+)\]$)");
    std::smatch m;
    if (std::regex_match(c.name, m, order_re) && DistinctPartialPressures(data, m[1].str()) < 2) {
      res.error = "'" + c.name + "' needs series at two or more partial pressures of " + m[1].str() +
                  "; hold it (give its value) or add data";
      return res;
    }
  }

  auto value_of = [&](const std::string& name) { return model->Field(name)->Get(); };

  // Initial guess of the rate constant at T_ref of the main pre-exponential
  // factor: the median over points of the apparent first-order rate
  // -ln(a/a0)/t divided by the rest of the rate law (A = 1, E = 0).
  auto apparent_k_ref = [&]() -> double {
    auto* A = model->Field("rate.pre_exp_factor");
    auto* E = model->Field("rate.activation_energy");
    if (!A || !E) return std::numeric_limits<double>::quiet_NaN();
    const double A0 = A->Get(), E0 = E->Get();
    *A = 1.0;
    *E = 0.0;
    std::vector<double> ks;
    const auto& mech = model->deg.mechanisms_.front();
    for (size_t i = 0; i < data.size(); ++i) {
      const double base = mech.BaseRate(states[i].state, 1.0);
      if (!(base > 0.0) || !std::isfinite(base)) continue;
      for (size_t k = 0; k < data[i].time.size(); ++k) {
        const double ratio = data[i].activity[k] / data[i].initial_activity;
        const double t = data[i].time[k];
        if (t > 0.0 && ratio > 1e-6 && ratio < 0.999) ks.push_back(-std::log(ratio) / t / base);
      }
    }
    *A = A0;
    *E = E0;
    if (ks.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::nth_element(ks.begin(), ks.begin() + static_cast<long>(ks.size() / 2), ks.end());
    return ks[ks.size() / 2];
  };

  // Defaults, bounds and initial values. Energies first: a paired
  // pre-exponential factor's initial k_ref uses its energy's initial value.
  auto spec_of = [&](const Coord& c) -> const FreeParameter& {
    for (const auto& f : free_in) if (Canonical(f.name) == c.name) return f;
    return free_in.front();
  };
  std::map<std::string, double> initial;  // natural units
  for (auto& c : coords) {
    const FreeParameter& f = spec_of(c);
    if (!c.energy.empty() || !PairedEnergy(*model, c.name).empty()) continue;
    double lo, hi, init = std::isfinite(f.initial) ? f.initial : value_of(c.name);
    const bool has_value = spec.values.count(c.name) || spec.values.count(c.name.substr(std::string(kRatePrefix).size()));
    if (c.name == kActivityOrder) { lo = 0.0; hi = 4.0; }
    else if (EndsWith(c.name, "activation_energy")) { lo = 0.0; hi = 3e5; if (!std::isfinite(f.initial) && !has_value) init = 5e4; }
    else if (EndsWith(c.name, ".energy")) { lo = -2e5; hi = 2e5; }
    else if (EndsWith(c.name, "]") || EndsWith(c.name, ".exponent")) { lo = 0.0; hi = 3.0; }
    else if (EndsWith(c.name, "pre_exp_factor")) { lo = 1e-12; hi = 1e12; c.kind = Coord::Kind::Log; }
    else { lo = -1e6; hi = 1e6; }
    if (std::isfinite(f.lower)) lo = f.lower;
    if (std::isfinite(f.upper)) hi = f.upper;
    if (f.log_scale) c.kind = Coord::Kind::Log;
    if (hi < lo) std::swap(lo, hi);
    if (!(hi > lo)) { res.error = "parameter '" + c.name + "' needs lower < upper"; return res; }
    if (c.kind == Coord::Kind::Log) {
      if (!(lo > 0.0)) { res.error = "parameter '" + c.name + "' is searched in log space and needs bounds > 0"; return res; }
      c.lo = std::log(lo);
      c.hi = std::log(hi);
      c.z0 = std::log(std::clamp(init > 0.0 ? init : std::sqrt(lo * hi), lo, hi));
    } else {
      c.lo = lo;
      c.hi = hi;
      c.z0 = std::clamp(init, lo, hi);
    }
    initial[c.name] = c.kind == Coord::Kind::Log ? std::exp(c.z0) : c.z0;
  }
  for (auto& c : coords) {
    const std::string energy = PairedEnergy(*model, c.name);
    if (energy.empty()) continue;
    const FreeParameter& f = spec_of(c);
    c.kind = Coord::Kind::LnKRef;
    c.energy = energy;
    const double E0 = initial.count(energy) ? initial[energy] : value_of(energy);
    const bool has_value = spec.values.count(c.name) || spec.values.count(c.name.substr(std::string(kRatePrefix).size()));
    double k0;
    if (std::isfinite(f.initial)) k0 = f.initial * std::exp(-E0 / (R * t_ref));
    else if (has_value) k0 = value_of(c.name) * std::exp(-E0 / (R * t_ref));
    else {
      const double guess = c.name == "rate.pre_exp_factor" ? apparent_k_ref() : std::numeric_limits<double>::quiet_NaN();
      k0 = std::isfinite(guess) && guess > 0.0 ? guess : (c.name == "rate.pre_exp_factor" ? 1e-6 : 1.0);
    }
    double lo = k0 * 1e-6, hi = k0 * 1e6;
    if (!std::isfinite(f.initial) && !has_value && c.name != "rate.pre_exp_factor") { lo = 1e-8; hi = 1e8; }
    if (std::isfinite(f.lower)) lo = f.lower;
    if (std::isfinite(f.upper)) hi = f.upper;
    if (hi < lo) std::swap(lo, hi);
    if (!(lo > 0.0) || !(hi > lo)) {
      res.error = "parameter '" + c.name + "' needs bounds 0 < lower < upper (they bound its rate constant at T_ref)";
      return res;
    }
    if (!(k0 > 0.0) || !std::isfinite(k0)) k0 = std::sqrt(lo * hi);
    c.lo = std::log(lo);
    c.hi = std::log(hi);
    c.z0 = std::clamp(std::log(k0), c.lo, c.hi);
  }

  // z -> model values: the others first, then each paired factor from its
  // (now set) energy.
  auto apply_z = [&](const Eigen::VectorXd& z) {
    for (long k = 0; k < p; ++k) {
      const Coord& c = coords[static_cast<size_t>(k)];
      if (c.kind == Coord::Kind::Linear) *c.field = z(k);
      else if (c.kind == Coord::Kind::Log) *c.field = std::exp(z(k));
    }
    for (long k = 0; k < p; ++k) {
      const Coord& c = coords[static_cast<size_t>(k)];
      if (c.kind == Coord::Kind::LnKRef) *c.field = std::exp(z(k) + value_of(c.energy) / (R * t_ref));
    }
  };
  // A held pre-exponential factor keeps the deck's value A as given, even
  // when its energy is free.

  Eigen::VectorXd lo(p), hi(p);
  for (long k = 0; k < p; ++k) {
    lo(k) = coords[static_cast<size_t>(k)].lo;
    hi(k) = coords[static_cast<size_t>(k)].hi;
  }
  auto to_z = [&](const Eigen::VectorXd& u) {
    Eigen::VectorXd z(p);
    for (long k = 0; k < p; ++k) z(k) = lo(k) + std::clamp(u(k), 0.0, 1.0) * (hi(k) - lo(k));
    return z;
  };

  double mean = 0.0;
  for (double a : meas) mean += a;
  mean /= n;
  double sst = 0.0;
  for (double a : meas) sst += (a - mean) * (a - mean);
  const double bad = 1e6 * (static_cast<double>(n) + 1.0);

  int evals = 0;
  Eigen::VectorXd best_u(p);
  double best = std::numeric_limits<double>::infinity();
  std::vector<std::vector<double>> pred;
  std::vector<std::pair<double, Eigen::VectorXd>> history;
  // Weighted residuals at u; returns the SSE (a finite stand-in if not).
  auto residuals = [&](const Eigen::VectorXd& u, Eigen::VectorXd& r) -> double {
    ++evals;
    apply_z(to_z(u));
    Predict(*model, data, states, pred);
    double sse = 0.0;
    long i = 0;
    for (const auto& s : pred)
      for (double a : s) {
        r(i) = sw[static_cast<size_t>(i)] * (a - meas[static_cast<size_t>(i)]);
        sse += r(i) * r(i);
        ++i;
      }
    sse = std::isfinite(sse) ? std::min(sse, bad) : bad;
    if (sse < best) { best = sse; best_u = u; }
    return sse;
  };
  Eigen::VectorXd r_buf(n);
  auto sse_u = [&](const Eigen::VectorXd& u) {
    const double v = residuals(u, r_buf);
    history.emplace_back(v, u);
    return v;
  };

  Eigen::VectorXd u0(p);
  for (long k = 0; k < p; ++k) u0(k) = (coords[static_cast<size_t>(k)].z0 - lo(k)) / (hi(k) - lo(k));
  sse_u(u0);

  // 1. Global: dlib MaxLIPO + trust region over the unit box.
  const int n_global = opt.max_global_evals > 0 ? opt.max_global_evals : static_cast<int>(100 + 80 * p);
  {
    dlib::matrix<double, 0, 1> ulo(p), uhi(p);
    for (long k = 0; k < p; ++k) { ulo(k) = 0.0; uhi(k) = 1.0; }
    try {
      (void)dlib::find_min_global(
          [&](const dlib::matrix<double, 0, 1>& x) {
            Eigen::VectorXd u(p);
            for (long k = 0; k < p; ++k) u(k) = x(k);
            return sse_u(u);
          },
          ulo, uhi, dlib::max_function_calls(static_cast<size_t>(n_global)));
    } catch (const std::exception& e) {
      res.warning += std::string("global search stopped early: ") + e.what() + ". ";
    }
  }

  // 2. Local: bounded Levenberg-Marquardt from the best few distinct points.
  std::sort(history.begin(), history.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  std::vector<Eigen::VectorXd> starts;
  for (const auto& [v, u] : history) {
    (void)v;
    bool distinct = true;
    for (const auto& s : starts) if ((s - u).cwiseAbs().maxCoeff() < 0.02) { distinct = false; break; }
    if (distinct) starts.push_back(u);
    if (starts.size() >= 4) break;
  }
  const int lm_budget = std::max(200, opt.max_local_evals);
  bool any_converged = false;
  double best_converged = std::numeric_limits<double>::infinity();
  Eigen::VectorXd r(n), r_new(n), r_h(n);
  for (const auto& start : starts) {
    Eigen::VectorXd u = start;
    double f = residuals(u, r);
    double lambda = 1e-3;
    const int eval_cap = evals + lm_budget;
    bool converged = f == 0.0;
    for (int it = 0; it < 300 && evals < eval_cap && f > 0.0; ++it) {
      Eigen::MatrixXd J(n, p);
      for (long k = 0; k < p; ++k) {
        const double h = 1e-7;
        Eigen::VectorXd uh = u;
        const double step = (u(k) + h <= 1.0) ? h : -h;
        uh(k) += step;
        residuals(uh, r_h);
        J.col(k) = (r_h - r) / step;
      }
      const Eigen::MatrixXd A = J.transpose() * J;
      const Eigen::VectorXd g = J.transpose() * r;
      const double dfloor = std::max(1e-30, 1e-12 * A.diagonal().maxCoeff());
      bool improved = false;
      double f_new = f;
      Eigen::VectorXd u_new = u;
      while (lambda < 1e12) {
        Eigen::MatrixXd M = A;
        for (long k = 0; k < p; ++k) M(k, k) += lambda * std::max(A(k, k), dfloor);
        const Eigen::VectorXd delta = M.ldlt().solve(-g);
        if (!delta.allFinite()) { lambda *= 10.0; continue; }
        u_new = (u + delta).cwiseMax(0.0).cwiseMin(1.0);
        f_new = residuals(u_new, r_new);
        if (f_new < f) { improved = true; break; }
        lambda *= 4.0;
      }
      if (!improved) { converged = true; break; }  // no descent left: a (local) minimum
      const double gain = f - f_new;
      const double move = (u_new - u).cwiseAbs().maxCoeff();
      u = u_new;
      r = r_new;
      f = f_new;
      lambda = std::max(lambda / 3.0, 1e-12);
      if (gain <= 1e-14 * f || move < 1e-13 || f == 0.0) { converged = true; break; }
    }
    if (converged) {
      any_converged = true;
      best_converged = std::min(best_converged, f);
    }
  }
  res.converged = any_converged && best_converged <= best * (1.0 + 1e-9) + 1e-300;
  res.stop_reason = res.converged ? "converged: the local search found no further decrease"
                                  : "stopped at the evaluation budget (max_local_evals) before converging";
  if (!res.converged) res.warning += "The fit stopped at its evaluation budget; raise max_local_evals. ";

  // Final state and statistics.
  const Eigen::VectorXd z_final = to_z(best_u);
  apply_z(z_final);
  Predict(*model, data, states, pred);
  res.evaluations = evals;
  double sse = 0.0, sse_unw = 0.0;
  size_t i = 0;
  for (size_t s = 0; s < data.size(); ++s) {
    SeriesFit sf;
    sf.name = data[s].name;
    sf.a_fit = pred[s];
    double ss = 0.0;
    for (size_t k = 0; k < pred[s].size(); ++k, ++i) {
      const double d = pred[s][k] - meas[i];
      sf.residual.push_back(d);
      ss += d * d;
      sse += sw[i] * sw[i] * d * d;
    }
    sse_unw += ss;
    sf.rmse = std::sqrt(ss / static_cast<double>(pred[s].size()));
    res.series.push_back(std::move(sf));
  }
  if (!std::isfinite(sse)) { res.error = "the model is not finite at the best point found"; return res; }
  res.sse = sse;
  res.rmse = std::sqrt(sse_unw / n);
  res.r2 = sst > 0.0 ? 1.0 - sse_unw / sst : (sse_unw == 0.0 ? 1.0 : 0.0);
  res.dof = n - static_cast<int>(p);

  // Covariance in z (central differences), mapped to the deck's parameters.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Eigen::MatrixXd cov_z = Eigen::MatrixXd::Constant(p, p, nan);
  if (res.dof > 0) {
    Eigen::MatrixXd J(n, p);
    Eigen::VectorXd rp(n), rm(n);
    bool finite = true;
    for (long k = 0; k < p; ++k) {
      const double h = 1e-6 * (hi(k) - lo(k));
      Eigen::VectorXd zp = z_final, zm = z_final;
      zp(k) += h;
      zm(k) -= h;
      for (auto [zz, rr] : {std::pair{&zp, &rp}, std::pair{&zm, &rm}}) {
        apply_z(*zz);
        Predict(*model, data, states, pred);
        long j = 0;
        for (const auto& s : pred)
          for (double a : s) { (*rr)(j) = sw[static_cast<size_t>(j)] * a; ++j; }
      }
      J.col(k) = (rp - rm) / (2.0 * h);
      if (!J.col(k).allFinite()) finite = false;
    }
    apply_z(z_final);
    Eigen::VectorXd scale(p);
    bool any_zero = false;
    for (long k = 0; k < p; ++k) {
      const double nrm = J.col(k).norm();
      scale(k) = nrm > 0.0 ? 1.0 / nrm : 0.0;
      if (scale(k) == 0.0) any_zero = true;
    }
    if (finite && !any_zero) {
      const Eigen::MatrixXd Js = J * scale.asDiagonal();
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(Js.transpose() * Js);
      const double emax = es.eigenvalues().maxCoeff();
      const double emin = es.eigenvalues().minCoeff();
      if (es.info() == Eigen::Success && emin > 0.0 && emin > emax * 1e-13) {
        const Eigen::MatrixXd Ainv =
            es.eigenvectors() * es.eigenvalues().cwiseInverse().asDiagonal() * es.eigenvectors().transpose();
        cov_z = (sse / res.dof) * scale.asDiagonal() * Ainv * scale.asDiagonal();
      } else {
        res.warning += "Parameters are strongly correlated (J^T J near-singular); standard errors are not reported. ";
      }
    } else {
      res.warning += "A parameter does not change the model at the optimum; standard errors are not reported. ";
    }
  }
  // d(natural)/dz.
  Eigen::MatrixXd G = Eigen::MatrixXd::Zero(p, p);
  for (long k = 0; k < p; ++k) {
    const Coord& c = coords[static_cast<size_t>(k)];
    const double v = c.field->Get();
    if (c.kind == Coord::Kind::Linear) G(k, k) = 1.0;
    else if (c.kind == Coord::Kind::Log) G(k, k) = v;
    else {
      G(k, k) = v;
      for (long j = 0; j < p; ++j)
        if (coords[static_cast<size_t>(j)].name == c.energy) G(k, j) = v / (R * t_ref);
    }
  }
  const Eigen::MatrixXd cov = G * cov_z * G.transpose();
  res.covariance.assign(static_cast<size_t>(p), std::vector<double>(static_cast<size_t>(p), nan));
  res.correlation = res.covariance;
  for (long a = 0; a < p; ++a)
    for (long b = 0; b < p; ++b) {
      res.covariance[static_cast<size_t>(a)][static_cast<size_t>(b)] = cov(a, b);
      res.correlation[static_cast<size_t>(a)][static_cast<size_t>(b)] = cov(a, b) / std::sqrt(cov(a, a) * cov(b, b));
    }

  for (long k = 0; k < p; ++k) {
    const Coord& c = coords[static_cast<size_t>(k)];
    res.free_names.push_back(c.name);
    if (c.kind == Coord::Kind::LnKRef) {
      res.ln_k_ref[c.name] = z_final(k);
      res.ln_k_ref_std_error[c.name] = std::sqrt(cov_z(k, k));
    }
  }
  for (const auto& [name, field] : model->fields) {
    ParamResult pr;
    pr.name = name;
    pr.value = field->Get();
    for (long k = 0; k < p; ++k) {
      if (coords[static_cast<size_t>(k)].name != name) continue;
      pr.fixed = false;
      pr.std_error = std::sqrt(cov(k, k));
      const double tol = 1e-6 * (hi(k) - lo(k));
      if (z_final(k) - lo(k) < tol) {
        pr.at_bound = true;
        res.warning += name + " is at its lower bound; consider widening it. ";
      } else if (hi(k) - z_final(k) < tol) {
        pr.at_bound = true;
        res.warning += name + " is at its upper bound; consider widening it. ";
      }
    }
    res.params.push_back(pr);
  }
  if (!res.warning.empty() && res.warning.back() == ' ') res.warning.pop_back();
  res.ok = true;
  return res;
}

}  // namespace degfit
}  // namespace adsim
