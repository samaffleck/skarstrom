// The cyclic-steady-state stopping rules (CyclicSteadyState) on synthetic
// histories, the loading of decks saved before the state test (class version
// < 2) and before End-of-cycle state (class version < 3), and the deprecation
// of the older methods.
//
// The histories mimic what a slow PSA cycle does on its way to CSS (the
// Yancy-Caballero 2020 13X cycle, case C2, at 10 cells): the per-cycle
// component balance error is a decaying oscillation that swings through zero
// (the bed alternately gains and loses CO2), while the cycle-to-cycle change of
// the bed state decays geometrically and never crosses zero. A single-cycle
// balance test with a 0.5 % band passes on the fifth cycle, long before the
// purity and recovery have settled.

#include <algorithm>
#include <functional>
#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <cereal/archives/json.hpp>

#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/kpi_history.h"

namespace adsim {

  namespace {

    // The first cycle (0-based) at which a rule stops: the single-cycle test
    // `passes` has passed on `k` consecutive cycles, no cycle of the window
    // but its oldest has a state change that rose on the cycle before it
    // (End-of-cycle state only: `change` given), and at least `min_cycles`
    // cycles have run (CyclicSteadyState::CheckCSS on numbers).
    std::optional<int> StoppingCycle(int cycles, const std::function<bool(int)>& passes, int k, int min_cycles,
                                     const std::vector<double>* change = nullptr, double state_tolerance = 0.0) {
      for (int c = 0; c < cycles; ++c) {
        auto window_passes = [&](int i) {
          if (!passes(i)) return false;
          return !(change && i > c - k + 1 &&
                   CyclicSteadyState::StateChangeRising((*change)[i], (*change)[i - 1], state_tolerance));
        };
        if (c >= min_cycles - 1 && CyclicSteadyState::TrailingPasses(c, k, window_passes) >= k) return c;
      }
      return std::nullopt;
    }

    // End-of-cycle state: the state change within its tolerance.
    std::optional<int> StateStop(const std::vector<double>& change, double tol, int k, int min_cycles = 5) {
      return StoppingCycle(static_cast<int>(change.size()),
                           [&](int c) { return CyclicSteadyState::StateCyclePasses(change[c], tol); }, k,
                           min_cycles, &change, tol);
    }

    // The mass-balance methods (balance-only since class version 3).
    std::optional<int> BalanceStop(const std::vector<double>& balance, double tol, int k, int min_cycles = 5) {
      return StoppingCycle(static_cast<int>(balance.size()), [&](int c) { return balance[c] <= tol; }, k,
                           min_cycles);
    }

    // The mass-balance methods before class version 3: the balance AND the
    // state change, with the rising check.
    std::optional<int> CombinedStop(const std::vector<double>& balance, const std::vector<double>& change,
                                    double balance_tol, double state_tol, int k, int min_cycles = 5) {
      return StoppingCycle(
          static_cast<int>(change.size()),
          [&](int c) { return balance[c] <= balance_tol && CyclicSteadyState::StateCyclePasses(change[c], state_tol); },
          k, min_cycles, &change, state_tol);
    }

    // Synthetic slow approach to CSS. The KPI error decays as rho^c; the balance
    // error is that decay times a slow oscillation (period ~40 cycles), plus a
    // constant offset standing in for a boundary-flux defect; the state change is
    // the (non-negative) cycle-to-cycle step of the decay. `kpi_error[c]` is the
    // distance of the KPIs from their converged values.
    struct History {
      std::vector<double> balance, change, kpi_error;
    };

    History SlowApproach(int cycles, double offset = 0.0) {
      History h;
      const double rho = 0.92, pi = std::acos(-1.0);
      for (int c = 0; c < cycles; ++c) {
        const double decay = std::pow(rho, c);
        h.kpi_error.push_back(6e-3 * decay);
        h.balance.push_back(std::abs(offset + 2e-2 * decay * std::cos(2.0 * pi * c / 40.0 + 1.2)));
        h.change.push_back(c == 0 ? -1.0 : 5e-2 * decay * (1.0 - rho));
      }
      return h;
    }

  }  // namespace

  TEST(CSSStoppingRule, SingleCycleBalanceStopsByAccident) {
    // The balance only, one cycle: the balance is inside 0.5 % at the minimum
    // cycle count, so it stops while the KPIs are still far off.
    const History h = SlowApproach(300);
    const auto stop = BalanceStop(h.balance, 0.005, 1);
    ASSERT_TRUE(stop.has_value());
    EXPECT_LT(*stop, 30);
    EXPECT_GT(h.kpi_error[*stop], 1e-3);
  }

  TEST(CSSStoppingRule, ConsecutiveCyclesAloneDoNotFixALooseBand) {
    // The balance stays inside a loose band for many cycles in a row near a
    // zero crossing, so requiring consecutive passes is not enough on its own:
    // the deprecated balance methods, with their defaults, stop far off.
    const History h = SlowApproach(300);
    const auto stop = BalanceStop(h.balance, 0.005, CyclicSteadyState::kDefaultConsecutiveCycles);
    ASSERT_TRUE(stop.has_value());
    EXPECT_GT(h.kpi_error[*stop], 1e-3);
  }

  TEST(CSSStoppingRule, StateTestStopsCloseToCSS) {
    const History h = SlowApproach(300);
    const auto stop = StateStop(h.change, CyclicSteadyState::kDefaultStateTolerance,
                                CyclicSteadyState::kDefaultConsecutiveCycles);
    ASSERT_TRUE(stop.has_value());
    EXPECT_GT(*stop, 30);
    EXPECT_LT(h.kpi_error[*stop], 1e-4);
    // The state change was small on every cycle of the window.
    for (int c = *stop - CyclicSteadyState::kDefaultConsecutiveCycles + 1; c <= *stop; ++c)
      EXPECT_LE(h.change[c], CyclicSteadyState::kDefaultStateTolerance);
  }

  TEST(CSSStoppingRule, StateTestStopsWhereTheCombinedRuleDid) {
    // Before class version 3 the balance methods stopped on the balance AND
    // the state change. The state test decided: at its stop the balance is
    // far inside its band, so End-of-cycle state stops on the same cycle
    // (the reason the migration maps those decks to it). A constant balance
    // offset inside the band (a boundary-flux defect, which a much tighter
    // balance tolerance could never get past) moves nothing either.
    const double tol = CyclicSteadyState::kDefaultStateTolerance;
    const int k = CyclicSteadyState::kDefaultConsecutiveCycles;
    for (double offset : {0.0, 3e-3}) {
      SCOPED_TRACE(offset);
      const History h = SlowApproach(300, offset);
      const auto state = StateStop(h.change, tol, k);
      ASSERT_TRUE(state.has_value());
      EXPECT_EQ(CombinedStop(h.balance, h.change, 0.005, tol, k), state);
      // A balance-only rule tight enough for the clean history never converges.
      if (offset > 0.0) EXPECT_FALSE(BalanceStop(h.balance, 1e-4, k).has_value());
    }
  }

  TEST(CSSStoppingRule, ASingleQuietCycleDoesNotStop) {
    // One accidental quiet cycle (a dip in the state change) inside a drifting
    // stretch passes the single-cycle test but not the consecutive rule.
    std::vector<double> change(40, 1e-3);
    change[0] = -1.0;
    change[20] = 1e-6;
    EXPECT_EQ(StateStop(change, 5e-5, 1), 20);
    EXPECT_FALSE(StateStop(change, 5e-5, 3).has_value());
  }

  TEST(CSSStoppingRule, ARisingStateChangeDoesNotStop) {
    // The isothermal 13X Kr/Xe cycle of Luberti & Wright (2026), Run 26, from
    // a bed of pure Kr: the state change dips below the tolerance for a few
    // cycles, then grows again as the Xe front moves in. The changes of
    // cycles 1-6 are those of the run; the later ones stand in for the slow
    // drift (the recovery falls from 57.0 % to 50.8 %) and its geometric
    // decay. Without the rising check the rule stopped at cycle 6 (passes on
    // cycles 4, 5 and 6), with the change up 1.9 times on cycle 5's.
    std::vector<double> change = {-1.0, 6.79e-4, 1.08e-4, 3.08e-5, 1.53e-5, 6.63e-6, 1.28e-5,
                                  1.9e-5, 2.6e-5, 3.0e-5};
    while (change.size() < 60) change.push_back(change.back() * 0.7);
    const double tol = CyclicSteadyState::kDefaultStateTolerance;
    const int k = CyclicSteadyState::kDefaultConsecutiveCycles;
    EXPECT_TRUE(CyclicSteadyState::StateChangeRising(1.28e-5, 6.63e-6, tol));
    const auto stop = StateStop(change, tol, k, 0);
    ASSERT_TRUE(stop.has_value());
    // Passes from the first cycle below the tolerance after the peak (cycle
    // 11: 3.0e-5 * 0.7^2 = 1.47e-5) onwards, all decreasing: 11, 12, 13.
    EXPECT_EQ(*stop, 13);
    // The rule without the rising check (k passes in a row) stops at cycle 6.
    auto passes = [&](int c) { return CyclicSteadyState::StateCyclePasses(change[c], tol); };
    EXPECT_EQ(CyclicSteadyState::TrailingPasses(6, k, passes), k);
  }

  TEST(CSSStoppingRule, RisingCheckLeavesNoiseAndDecayAlone) {
    const double tol = CyclicSteadyState::kDefaultStateTolerance;
    // Below the noise floor (max(1e-6, tol / 4) = 5e-6 here) a rise is noise.
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(4e-6, 1e-6, tol));
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(9e-7, 1e-7, 0.0));
    EXPECT_TRUE(CyclicSteadyState::StateChangeRising(2e-6, 1e-7, 0.0));
    // A small rise (up to kRisingRatio) is not a trend.
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(1.5e-5, 1.0e-5, tol));
    EXPECT_TRUE(CyclicSteadyState::StateChangeRising(1.55e-5, 1.0e-5, tol));
    // A deck at CSS that alternates between two levels (Dolat2025_DFM_Cycle:
    // 4.0, 6.0, 4.4, 5.9 x 1e-6) still stops at the minimum cycle count.
    const std::vector<double> alternating = {-1.0, 3.97e-6, 6.04e-6, 4.40e-6, 5.86e-6, 4.2e-6, 6.0e-6};
    EXPECT_EQ(StateStop(alternating, tol, 3), 4);
    // Not available: never rising.
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(1e-5, -1.0, tol));
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(std::nan(""), 1e-7, tol));
    // A monotone decay stops where it does without the check.
    const History h = SlowApproach(300);
    auto plain = [&](int c) { return CyclicSteadyState::StateCyclePasses(h.change[c], tol); };
    std::optional<int> plain_stop;
    for (int c = 4; c < 300 && !plain_stop; ++c)
      if (CyclicSteadyState::TrailingPasses(c, 3, plain) >= 3) plain_stop = c;
    EXPECT_EQ(StateStop(h.change, tol, 3), plain_stop);
    // A noisy plateau below the floor (the changes wander between 1e-6 and
    // 4e-6) stops at the minimum cycle count.
    std::vector<double> noisy = {-1.0};
    for (int c = 1; c < 20; ++c) noisy.push_back(c % 2 ? 1e-6 : 4e-6);
    EXPECT_EQ(StateStop(noisy, tol, 3), 4);
  }

  TEST(CSSStoppingRule, MinimumCyclesAndMissingState) {
    // Everything passes from cycle 1: the stop is the minimum-cycle floor.
    std::vector<double> balance(20, 0.0), change(20, 0.0);
    change[0] = -1.0;  // cycle 0 has no previous cycle
    EXPECT_EQ(StateStop(change, 5e-5, 3, 5), 4);
    EXPECT_EQ(StateStop(change, 5e-5, 3, 1), 3);     // cycles 1, 2, 3
    EXPECT_EQ(BalanceStop(balance, 0.005, 3, 1), 2);  // no state test: cycles 0, 1, 2
    EXPECT_FALSE(CyclicSteadyState::StateCyclePasses(-1.0, 5e-5));
    EXPECT_FALSE(CyclicSteadyState::StateCyclePasses(std::nan(""), 5e-5));
    EXPECT_TRUE(CyclicSteadyState::StateCyclePasses(5e-5, 5e-5));
    // A state tolerance of 0 (or less) never passes: it is not a switch.
    EXPECT_FALSE(CyclicSteadyState::StateCyclePasses(0.0, 0.0));
    EXPECT_FALSE(CyclicSteadyState::StateCyclePasses(0.0, -1.0));
  }

  // The per-component balance skips a component whose inflow is negligible
  // against the moles fed in the cycle. A synthetic cycle of a lab column:
  // 1e-2 mol of N2/CO2 fed, a fed trace at 1 ppm, a product-only component
  // (inflow exactly 0) and an absent component whose flows are round-off (what
  // IAST gives it), with an O(1) relative error.
  TEST(CSSStoppingRule, NegligibleThroughputSkipsOnlyRoundOff) {
    struct Component { const char* name; double in, out; };
    const std::vector<Component> cycle{
        {"Nitrogen", 8.5e-3, 8.52e-3},      // error 2.4e-3
        {"CarbonDioxide", 1.5e-3, 1.497e-3},  // error 2.0e-3
        {"Trace", 1.0e-8, 1.00003e-8},    // fed at 1 ppm: error 3.0e-5, tested
        {"Product", 0.0, 1e-6},           // never fed
        {"Water", 3.1e-19, 6.2e-19},      // round-off: error 1.0
    };
    double total_in = 0.0;
    for (const auto& c : cycle) total_in += c.in;

    double max_error = 0.0;
    std::vector<std::string> untested;
    for (const auto& c : cycle) {
      if (CyclicSteadyState::NegligibleThroughput(c.in, total_in)) {
        untested.push_back(c.name);
        continue;
      }
      max_error = std::max(max_error, std::abs(c.in - c.out) / c.in);
    }
    EXPECT_EQ(untested, (std::vector<std::string>{"Product", "Water"}));
    EXPECT_NEAR(max_error, 0.02e-3 / 8.5e-3, 1e-12);  // N2 decides, as without Water
    EXPECT_LE(max_error, 0.005);

    // The largest inflow of the absent Water in the deck of
    // test_css_absent_component.cpp: noise of the solver, above the
    // arithmetic's round-off. The same cycle fed with 1 ppm of it: tested.
    EXPECT_TRUE(CyclicSteadyState::NegligibleThroughput(1.208e-12, 3.017e-2));
    EXPECT_FALSE(CyclicSteadyState::NegligibleThroughput(3.017e-8, 3.017e-2));

    // The threshold scales with the cycle, so a plant-scale round-off is
    // skipped and a lab-scale fed trace is not.
    EXPECT_TRUE(CyclicSteadyState::NegligibleThroughput(1e-9, 1e4));
    EXPECT_FALSE(CyclicSteadyState::NegligibleThroughput(1e-9, 1e-2));
    // Exactly at the fraction: not negligible (strictly below is).
    EXPECT_FALSE(CyclicSteadyState::NegligibleThroughput(
        CyclicSteadyState::kNegligibleThroughputFraction * 1.0, 1.0));
    // With nothing fed at all, only the absolute floor applies (the old rule).
    EXPECT_TRUE(CyclicSteadyState::NegligibleThroughput(0.0, 0.0));
    EXPECT_TRUE(CyclicSteadyState::NegligibleThroughput(1e-31, 0.0));
    EXPECT_FALSE(CyclicSteadyState::NegligibleThroughput(1e-29, 1e-29));
  }

  // A trace solute of a liquid deck (one with a reference mole fraction) is
  // tested against its own scale: the trace floor of the run-health cycle
  // balance (TraceBalanceFloor). A synthetic cycle of a lab column: 11 mol of
  // water fed, a 1 ng/L solute (x_ref 4.4e-17) supplying 1.2e-16 mol.
  TEST(CSSStoppingRule, NegligibleThroughputTraceFloor) {
    using CSS = CyclicSteadyState;
    const double total_in = 11.0, x_ref = 4.4e-17, supplied = 1.2e-16;
    const double floor = TraceBalanceFloor(x_ref, total_in);
    EXPECT_DOUBLE_EQ(floor, kCycleBalanceTraceFloor * x_ref * total_in);
    EXPECT_TRUE(CSS::NegligibleThroughput(supplied, total_in));          // the feed rule skips it
    EXPECT_FALSE(CSS::NegligibleThroughput(supplied, total_in, floor));  // its own scale tests it
    EXPECT_TRUE(CSS::NegligibleThroughput(1e-25, total_in, floor));      // its round-off is still skipped
    // A floor above the feed rule changes nothing: a tested component stays tested.
    EXPECT_FALSE(CSS::NegligibleThroughput(1e-9, 1e-2, 1.0));
    EXPECT_TRUE(CSS::NegligibleThroughput(1e-15, 1e-2, 1.0));
    // The absolute floor stays.
    EXPECT_TRUE(CSS::NegligibleThroughput(1e-31, 1.0, 1e-40));
    // No reference: NaN, and the two-argument rule.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (double bad_x : {0.0, -1e-17, nan, inf}) EXPECT_TRUE(std::isnan(TraceBalanceFloor(bad_x, total_in)));
    for (double bad_floor : {0.0, -1.0, nan, inf})
      for (double in : {0.0, 1e-31, 1e-16, 1e-11, 1.0})
        EXPECT_EQ(CSS::NegligibleThroughput(in, total_in, bad_floor), CSS::NegligibleThroughput(in, total_in))
            << in << " " << bad_floor;
  }

  TEST(CSSStoppingRule, CyclesToLog) {
    CyclicSteadyState css;
    css.method_ = CSSMethod::NONE;
    EXPECT_EQ(css.CyclesToLog(), 0);
    // Every other method records the state change of each cycle of the window.
    for (CSSMethod m : {CSSMethod::END_OF_CYCLE_STATE, CSSMethod::MASS_BALANCE_COMPONENT,
                        CSSMethod::MASS_BALANCE_TOTAL, CSSMethod::MOLAR_PROFILE}) {
      css.method_ = m;
      css.consecutive_cycles_ = CyclicSteadyState::kDefaultConsecutiveCycles;
      EXPECT_EQ(css.CyclesToLog(), CyclicSteadyState::kDefaultConsecutiveCycles + 1);
      css.consecutive_cycles_ = 0;  // counts as 1
      EXPECT_EQ(css.CyclesToLog(), 2);
    }
  }

  TEST(CSSStoppingRule, EndOfCycleStateIsTheDefault) {
    const CyclicSteadyState css;
    EXPECT_EQ(css.method_, CSSMethod::END_OF_CYCLE_STATE);
    EXPECT_DOUBLE_EQ(css.state_tolerance_.Get(), CyclicSteadyState::kDefaultStateTolerance);
    EXPECT_EQ(css.consecutive_cycles_, CyclicSteadyState::kDefaultConsecutiveCycles);
    EXPECT_EQ(css.min_cycles_, 5);
    // Appended: the stored numbers of the older methods do not move.
    EXPECT_EQ(static_cast<int>(CSSMethod::NONE), 0);
    EXPECT_EQ(static_cast<int>(CSSMethod::MOLAR_PROFILE), 1);
    EXPECT_EQ(static_cast<int>(CSSMethod::MASS_BALANCE_TOTAL), 2);
    EXPECT_EQ(static_cast<int>(CSSMethod::MASS_BALANCE_COMPONENT), 3);
    EXPECT_EQ(static_cast<int>(CSSMethod::END_OF_CYCLE_STATE), 4);
    EXPECT_STREQ(CSSMethodList[4], "End-of-cycle state");
  }

  TEST(CSSStoppingRule, OlderMethodsAreDeprecated) {
    for (CSSMethod m : {CSSMethod::MOLAR_PROFILE, CSSMethod::MASS_BALANCE_TOTAL,
                        CSSMethod::MASS_BALANCE_COMPONENT}) {
      SCOPED_TRACE(static_cast<int>(m));
      EXPECT_TRUE(CyclicSteadyState::IsDeprecated(m));
      const std::string w = CyclicSteadyState::DeprecationWarning(m);
      EXPECT_EQ(w.rfind("Warning: ", 0), 0u) << w;
      EXPECT_NE(w.find("deprecated"), std::string::npos) << w;
      EXPECT_NE(w.find("End-of-cycle state"), std::string::npos) << w;
      EXPECT_NE(std::string(CSSMethodList[static_cast<int>(m)]).find("deprecated"), std::string::npos);
    }
    for (CSSMethod m : {CSSMethod::NONE, CSSMethod::END_OF_CYCLE_STATE}) {
      EXPECT_FALSE(CyclicSteadyState::IsDeprecated(m));
      EXPECT_TRUE(CyclicSteadyState::DeprecationWarning(m).empty());
    }
  }

  namespace {

    // Serialises `css`, then rewrites the document to class version `as_version`
    // (the current version when 0). For version 1 it also drops the fields
    // version 2 added (what a deck saved before them contains).
    CyclicSteadyState RoundTrip(const CyclicSteadyState& css, int as_version = 0) {
      std::ostringstream out;
      {
        cereal::JSONOutputArchive archive(out);
        archive(cereal::make_nvp("css", css));
      }
      std::string json = out.str();
      if (as_version > 0) {
        const std::string current = "\"cereal_class_version\": 3";
        const auto pos = json.find(current);
        EXPECT_NE(pos, std::string::npos) << json;
        json.replace(pos, current.size(), "\"cereal_class_version\": " + std::to_string(as_version));
      }
      if (as_version == 1) {
        // Cut from the comma before "state_tolerance" to the end of "consecutive_cycles".
        const auto start = json.rfind(',', json.find("\"state_tolerance\""));
        const auto key = json.find("\"consecutive_cycles\"");
        EXPECT_NE(key, std::string::npos);
        const auto end = json.find_first_of("\n}", json.find(':', key));
        json.erase(start, end - start);
      }
      std::istringstream in(json);
      cereal::JSONInputArchive archive(in);
      CyclicSteadyState loaded;
      loaded.state_tolerance_ = 0.123;   // a stale value must not survive the load
      loaded.consecutive_cycles_ = 7;
      loaded.method_ = CSSMethod::NONE;
      archive(cereal::make_nvp("css", loaded));
      return loaded;
    }

  }  // namespace

  TEST(CSSStoppingRule, VersionOneBalanceDecksLoadAsEndOfCycleState) {
    // Version 1 had no state test, and loaded with the default one: the
    // combined rule, which version 3 migrates to End-of-cycle state.
    for (CSSMethod m : {CSSMethod::MASS_BALANCE_COMPONENT, CSSMethod::MASS_BALANCE_TOTAL}) {
      CyclicSteadyState css;
      css.method_ = m;
      css.min_cycles_ = 9;
      css.mass_balance_tolerance_ = 0.002;
      const CyclicSteadyState loaded = RoundTrip(css, 1);
      EXPECT_EQ(loaded.method_, CSSMethod::END_OF_CYCLE_STATE);
      EXPECT_EQ(loaded.min_cycles_, 9);
      EXPECT_DOUBLE_EQ(loaded.mass_balance_tolerance_.Get(), 0.002);
      EXPECT_DOUBLE_EQ(loaded.state_tolerance_.Get(), CyclicSteadyState::kDefaultStateTolerance);
      EXPECT_EQ(loaded.consecutive_cycles_, CyclicSteadyState::kDefaultConsecutiveCycles);
    }
  }

  TEST(CSSStoppingRule, VersionTwoBalanceWithStateTestLoadsAsEndOfCycleState) {
    for (CSSMethod m : {CSSMethod::MASS_BALANCE_COMPONENT, CSSMethod::MASS_BALANCE_TOTAL}) {
      SCOPED_TRACE(static_cast<int>(m));
      CyclicSteadyState css;
      css.method_ = m;
      css.state_tolerance_ = 3e-6;
      css.consecutive_cycles_ = 4;
      css.min_cycles_ = 11;
      const CyclicSteadyState loaded = RoundTrip(css, 2);
      EXPECT_EQ(loaded.method_, CSSMethod::END_OF_CYCLE_STATE);
      EXPECT_DOUBLE_EQ(loaded.state_tolerance_.Get(), 3e-6);
      EXPECT_EQ(loaded.consecutive_cycles_, 4);
      EXPECT_EQ(loaded.min_cycles_, 11);
    }
  }

  TEST(CSSStoppingRule, VersionTwoBalanceOnlyAndOtherMethodsLoadUnchanged) {
    // A balance method with the state test off was balance-only already.
    for (CSSMethod m : {CSSMethod::MASS_BALANCE_COMPONENT, CSSMethod::MASS_BALANCE_TOTAL}) {
      CyclicSteadyState css;
      css.method_ = m;
      css.state_tolerance_ = 0.0;
      css.consecutive_cycles_ = 1;
      const CyclicSteadyState loaded = RoundTrip(css, 2);
      EXPECT_EQ(loaded.method_, m);
      EXPECT_DOUBLE_EQ(loaded.state_tolerance_.Get(), 0.0);
      EXPECT_EQ(loaded.consecutive_cycles_, 1);
    }
    for (CSSMethod m : {CSSMethod::NONE, CSSMethod::MOLAR_PROFILE}) {
      CyclicSteadyState css;
      css.method_ = m;
      EXPECT_EQ(RoundTrip(css, 2).method_, m);
      EXPECT_EQ(RoundTrip(css, 1).method_, m);
    }
  }

  TEST(CSSStoppingRule, CurrentDecksRoundTrip) {
    // Version 3: a balance method stays one, whatever the state tolerance.
    for (CSSMethod m : {CSSMethod::MASS_BALANCE_TOTAL, CSSMethod::MASS_BALANCE_COMPONENT,
                        CSSMethod::END_OF_CYCLE_STATE, CSSMethod::MOLAR_PROFILE, CSSMethod::NONE}) {
      CyclicSteadyState css;
      css.method_ = m;
      css.state_tolerance_ = 4e-5;
      css.consecutive_cycles_ = 2;
      const CyclicSteadyState loaded = RoundTrip(css);
      EXPECT_EQ(loaded.method_, m);
      EXPECT_DOUBLE_EQ(loaded.state_tolerance_.Get(), 4e-5);
      EXPECT_EQ(loaded.consecutive_cycles_, 2);
    }
  }

}  // namespace adsim
