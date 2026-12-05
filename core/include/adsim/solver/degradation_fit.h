/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Fitting a sorbent-degradation mechanism (objects/degradation.h) to ageing
// data, without a bed run. Used by the Python package
// (skarstrom.calibration.fit_degradation); the implementation is in
// core/src/solver/degradation_fit.cpp.
//
// Ageing data (TGA cycling, oven ageing) are measured at a constant state:
// the remaining capacity fraction a(t) of a sample held at a stated
// temperature, total pressure and partial pressures (and, when the rate law
// reads them, loadings). Each such set is a SERIES; a data set has one or
// more series (for example several temperatures and oxygen partial
// pressures). The model of a series is the engine's own
// ActivityAtConstantState for a Degradation block with ONE mechanism: the
// closed form for an activity order n_a (a0 exp(-K t) for n_a = 1), or RK4
// for an expression rate that reads `a`. There is no second copy of the rate
// law here.
//
// Objective: weighted least squares on the activity,
//
//   S = sum_k w_k (a_model(t_k) - a_k)^2.
//
// Parameters are addressed by the registry's leaf names after
// "degradation.mechanism[ID].": `activity_order` and the rate leaves of
// ReactionRateFields (`rate.pre_exp_factor`, `rate.activation_energy`,
// `rate.order[C]`, the LHHW `rate.denominator[k]...` leaves). The "rate."
// prefix may be left out.
//
// Conditioning: a pre-exponential factor A paired with its energy E
// (A exp(-E/(R T))) is searched as ln k_ref, k_ref = A exp(-E/(R T_ref)),
// with T_ref the mean series temperature (rounded to 0.01 K). This removes
// the near-total A/E correlation of a fit in (A, E); the bounds of a paired
// pre-exponential factor therefore apply to k_ref. The result reports the
// deck's parameters (A, E), and k_ref with its standard error.
//
// Solver: the same two stages as the isotherm fitter (isotherm_fit.h), on
// the free parameters mapped to the unit box: dlib::find_min_global (MaxLIPO
// + trust region), then a bounded Levenberg-Marquardt polish from the best
// few distinct points. The isotherm fitter's loop is written for its Model
// class, so this file has its own copy of the two stages over a generic
// residual function.
//
// Uncertainty: Cov = s^2 (J^T J)^-1 in the search coordinates (ln k_ref, E,
// the others in their own units), s^2 = S/(n - p), J by central
// differences at the optimum, then mapped to the deck's parameters with the
// Jacobian of the transform (A = k_ref exp(E/(R T_ref))). Null (NaN) when
// J^T J is numerically singular, e.g. E free with one temperature only.

#include <limits>
#include <map>
#include <string>
#include <vector>

#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/degradation.h"

namespace adsim {
namespace degfit {

// One ageing series at a constant state, SI base units.
struct Series {
  std::string name;              // optional, for messages
  double temperature = 298.15;   // [K]
  // Total pressure [Pa]; <= 0 means 1e5 Pa, or the sum of the partial
  // pressures when that is larger.
  double pressure = 0.0;
  std::map<std::string, double> partial_pressure{};  // [Pa] per component
  std::map<std::string, double> loading{};           // [mol/kg] per component (q_<C>)
  std::vector<double> time{};      // [s], >= 0
  std::vector<double> activity{};  // measured remaining capacity fraction [-]
  std::vector<double> weight{};    // empty: 1 for every point; else >= 0 per point
  double initial_activity = 1.0;   // a0 at t = 0, in (0, 1]
};

// The mechanism to fit: its kind and every value that is not free.
struct MechanismSpec {
  std::string kind = "power_law";  // power_law | lhhw (irreversible) | expression
  RateBasis basis = RateBasis::PartialPressure;
  std::string target = kDegradationAllComponents;
  std::string expression;          // the formula of an expression rate
  // Leaf -> value for the held (and the initial) values; see the file
  // comment for the names. A leaf not given keeps the engine default
  // (A = 1, E = 0, n_a = 1, no orders).
  std::map<std::string, double> values{};
};

// One free parameter. NaN fields take the defaults (DefaultBounds).
struct FreeParameter {
  std::string name;
  double initial = std::numeric_limits<double>::quiet_NaN();
  double lower = std::numeric_limits<double>::quiet_NaN();
  double upper = std::numeric_limits<double>::quiet_NaN();
  bool log_scale = false;  // a pre-exponential factor is always searched as ln k_ref
};

struct Options {
  int max_global_evals = 0;  // 0 => automatic (100 + 80 * free parameters)
  int max_local_evals = 4000;
  double t_ref = 0.0;        // <= 0: the mean series temperature
  // A measured activity above 1 + this is refused (data are fractions; a
  // small excess is measurement scatter).
  double activity_tolerance = 0.05;
};

struct ParamResult {
  std::string name;   // leaf, as in MechanismSpec::values (with the "rate." prefix)
  double value = 0.0;
  double std_error = std::numeric_limits<double>::quiet_NaN();
  bool fixed = true;
  bool at_bound = false;
};

struct SeriesFit {
  std::string name;
  std::vector<double> a_fit{};      // model at each point
  std::vector<double> residual{};   // a_fit - a (unweighted)
  double rmse = 0.0;
};

struct FitResult {
  bool ok = false;
  bool converged = false;  // the local stage met its tolerance (not a budget stop)
  std::string error;
  std::string warning;
  std::string stop_reason;
  std::vector<ParamResult> params{};      // every leaf of the mechanism
  std::vector<std::string> free_names{};  // order of covariance / correlation
  std::vector<std::vector<double>> covariance{};   // deck units; NaN if n/a
  std::vector<std::vector<double>> correlation{};
  double t_ref = 0.0;
  // ln k_ref of each paired pre-exponential factor (by its name) and its
  // standard error: the well-conditioned form of the rate constant.
  std::map<std::string, double> ln_k_ref{};
  std::map<std::string, double> ln_k_ref_std_error{};
  double sse = 0.0;    // weighted objective S
  double rmse = 0.0;   // sqrt(mean unweighted residual^2)
  double r2 = 0.0;     // 1 - SSE/SST on the unweighted residuals
  int n = 0;
  int dof = 0;
  int evaluations = 0;
  std::vector<SeriesFit> series{};
};

// Errors in the data (empty list, empty series, length mismatch, a measured
// activity outside [0, 1 + tolerance], a non-finite or negative time,
// temperature, pressure, weight or loading, an initial activity outside
// (0, 1]). Appends "series <name>: ..." lines to err; false on an error.
bool CheckSeries(const std::vector<Series>& data, std::string& err, double activity_tolerance = 0.05);

// The mechanism the spec describes, as a Degradation block with one
// mechanism (ID 1). Throws std::invalid_argument for an unknown kind or leaf.
Degradation BuildDegradation(const MechanismSpec& spec);

// Every leaf of the spec's mechanism with its value ("activity_order",
// "rate.pre_exp_factor", ...).
std::map<std::string, double> MechanismValues(const MechanismSpec& spec);

// The model activity at each point of each series for the spec's values.
// False (and err) on bad data or a bad spec.
bool Evaluate(const MechanismSpec& spec, const std::vector<Series>& data,
              std::vector<std::vector<double>>& activity, std::string& err);

FitResult Fit(const MechanismSpec& spec, const std::vector<Series>& data,
              const std::vector<FreeParameter>& free, const Options& opt = {});

}  // namespace degfit
}  // namespace adsim
