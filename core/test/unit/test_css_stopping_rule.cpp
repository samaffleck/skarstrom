// The cyclic-steady-state stopping rule (CyclicSteadyState) on synthetic
// histories, and the loading of decks saved before the rule (class version < 2).
//
// The histories mimic what a slow PSA cycle does on its way to CSS (the
// Yancy-Caballero 2020 13X cycle, case C2, at 10 cells): the per-cycle
// component balance error is a decaying oscillation that swings through zero
// (the bed alternately gains and loses CO2), while the cycle-to-cycle change of
// the bed state decays geometrically and never crosses zero. A single-cycle
// balance test with a 0.5 % band passes on the fifth cycle, long before the
// purity and recovery have settled.

#include <algorithm>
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

    // The first cycle (0-based) at which the mass-balance rule stops: the
    // single-cycle test has passed on `k` consecutive cycles, no cycle of the
    // window but its oldest has a state change that rose on the cycle before
    // it (with the state test on), and at least `min_cycles` cycles have run
    // (CyclicSteadyState::CheckCSS on numbers).
    std::optional<int> StoppingCycle(const std::vector<double>& balance, const std::vector<double>& change,
                                     double balance_tolerance, double state_tolerance, int k,
                                     int min_cycles = 5) {
      for (int c = 0; c < static_cast<int>(balance.size()); ++c) {
        auto passes = [&](int i) {
          if (!CyclicSteadyState::MassBalanceCyclePasses(balance[i], balance_tolerance, change[i],
                                                         state_tolerance))
            return false;
          return !(state_tolerance > 0.0 && i > c - k + 1 &&
                   CyclicSteadyState::StateChangeRising(change[i], change[i - 1], state_tolerance));
        };
        if (c >= min_cycles - 1 && CyclicSteadyState::TrailingPasses(c, k, passes) >= k) return c;
      }
      return std::nullopt;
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
    // The old rule (balance only, one cycle): the balance is inside 0.5 % at the
    // minimum cycle count, so it stops while the KPIs are still far off.
    const History h = SlowApproach(300);
    const auto stop = StoppingCycle(h.balance, h.change, 0.005, 0.0, 1);
    ASSERT_TRUE(stop.has_value());
    EXPECT_LT(*stop, 30);
    EXPECT_GT(h.kpi_error[*stop], 1e-3);
  }

  TEST(CSSStoppingRule, ConsecutiveCyclesAloneDoNotFixALooseBand) {
    // The balance stays inside a loose band for many cycles in a row near a
    // zero crossing, so requiring consecutive passes is not enough on its own.
    const History h = SlowApproach(300);
    const auto stop = StoppingCycle(h.balance, h.change, 0.005, 0.0, 3);
    ASSERT_TRUE(stop.has_value());
    EXPECT_GT(h.kpi_error[*stop], 1e-3);
  }

  TEST(CSSStoppingRule, StateTestStopsCloseToCSS) {
    const History h = SlowApproach(300);
    const auto stop = StoppingCycle(h.balance, h.change, 0.005, CyclicSteadyState::kDefaultStateTolerance,
                                    CyclicSteadyState::kDefaultConsecutiveCycles);
    ASSERT_TRUE(stop.has_value());
    EXPECT_GT(*stop, 30);
    EXPECT_LT(h.kpi_error[*stop], 1e-4);
    // The state change was small on every cycle of the window.
    for (int c = *stop - CyclicSteadyState::kDefaultConsecutiveCycles + 1; c <= *stop; ++c)
      EXPECT_LE(h.change[c], CyclicSteadyState::kDefaultStateTolerance);
  }

  TEST(CSSStoppingRule, StateTestIsIndependentOfABalanceOffset) {
    // A constant balance offset inside the band (a boundary-flux defect, which
    // a much tighter balance tolerance could never get past) moves nothing.
    const History clean = SlowApproach(300), offset = SlowApproach(300, 3e-3);
    const double tol = CyclicSteadyState::kDefaultStateTolerance;
    const int k = CyclicSteadyState::kDefaultConsecutiveCycles;
    EXPECT_EQ(StoppingCycle(clean.balance, clean.change, 0.005, tol, k),
              StoppingCycle(offset.balance, offset.change, 0.005, tol, k));
    // A balance-only rule tight enough for the clean history never converges.
    EXPECT_FALSE(StoppingCycle(offset.balance, offset.change, 1e-4, 0.0, k).has_value());
  }

  TEST(CSSStoppingRule, ASingleQuietCycleDoesNotStop) {
    // One accidental quiet cycle (a dip in the state change) inside a drifting
    // stretch passes the single-cycle test but not the consecutive rule.
    std::vector<double> balance(40, 1e-3), change(40, 1e-3);
    change[0] = -1.0;
    change[20] = 1e-6;
    EXPECT_EQ(StoppingCycle(balance, change, 0.005, 5e-5, 1), 20);
    EXPECT_FALSE(StoppingCycle(balance, change, 0.005, 5e-5, 3).has_value());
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
    const std::vector<double> balance(change.size(), 1e-4);
    const double tol = CyclicSteadyState::kDefaultStateTolerance;
    const int k = CyclicSteadyState::kDefaultConsecutiveCycles;
    EXPECT_TRUE(CyclicSteadyState::StateChangeRising(1.28e-5, 6.63e-6, tol));
    const auto stop = StoppingCycle(balance, change, 0.005, tol, k, 0);
    ASSERT_TRUE(stop.has_value());
    // Passes from the first cycle below the tolerance after the peak (cycle
    // 11: 3.0e-5 * 0.7^2 = 1.47e-5) onwards, all decreasing: 11, 12, 13.
    EXPECT_EQ(*stop, 13);
    // The rule without the rising check (k passes in a row) stops at cycle 6.
    auto passes = [&](int c) { return CyclicSteadyState::MassBalanceCyclePasses(balance[c], 0.005, change[c], tol); };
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
    EXPECT_EQ(StoppingCycle(std::vector<double>(7, 5e-5), alternating, 0.005, tol, 3), 4);
    // Not available: never rising.
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(1e-5, -1.0, tol));
    EXPECT_FALSE(CyclicSteadyState::StateChangeRising(std::nan(""), 1e-7, tol));
    // A monotone decay stops where it did before the check existed.
    const History h = SlowApproach(300);
    auto old_rule = [&](int c) {
      return CyclicSteadyState::MassBalanceCyclePasses(h.balance[c], 0.005, h.change[c], tol);
    };
    std::optional<int> old_stop;
    for (int c = 4; c < 300 && !old_stop; ++c)
      if (CyclicSteadyState::TrailingPasses(c, 3, old_rule) >= 3) old_stop = c;
    EXPECT_EQ(StoppingCycle(h.balance, h.change, 0.005, tol, 3), old_stop);
    // A noisy plateau below the floor (the changes wander between 1e-6 and
    // 4e-6) stops at the minimum cycle count, as before.
    std::vector<double> noisy = {-1.0};
    for (int c = 1; c < 20; ++c) noisy.push_back(c % 2 ? 1e-6 : 4e-6);
    EXPECT_EQ(StoppingCycle(std::vector<double>(20, 0.0), noisy, 0.005, tol, 3), 4);
  }

  TEST(CSSStoppingRule, MinimumCyclesAndMissingState) {
    // Everything passes from cycle 1: the stop is the minimum-cycle floor.
    std::vector<double> balance(20, 0.0), change(20, 0.0);
    change[0] = -1.0;  // cycle 0 has no previous cycle
    EXPECT_EQ(StoppingCycle(balance, change, 0.005, 5e-5, 3, 5), 4);
    EXPECT_EQ(StoppingCycle(balance, change, 0.005, 5e-5, 3, 1), 3);   // cycles 1, 2, 3
    EXPECT_EQ(StoppingCycle(balance, change, 0.005, 0.0, 3, 1), 2);    // state off: cycles 0, 1, 2
    EXPECT_FALSE(CyclicSteadyState::MassBalanceCyclePasses(0.0, 0.005, -1.0, 5e-5));
    EXPECT_TRUE(CyclicSteadyState::MassBalanceCyclePasses(0.0, 0.005, -1.0, 0.0));
    EXPECT_FALSE(CyclicSteadyState::MassBalanceCyclePasses(std::nan(""), 0.005, 0.0, 5e-5));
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
    EXPECT_EQ(css.CyclesToLog(), 0);  // None
    css.method_ = CSSMethod::MASS_BALANCE_COMPONENT;
    EXPECT_EQ(css.CyclesToLog(), CyclicSteadyState::kDefaultConsecutiveCycles + 1);
    css.state_tolerance_ = 0.0;
    css.consecutive_cycles_ = 1;
    EXPECT_EQ(css.CyclesToLog(), 1);
    css.method_ = CSSMethod::MOLAR_PROFILE;
    EXPECT_EQ(css.CyclesToLog(), 2);
    css.consecutive_cycles_ = 0;  // counts as 1
    EXPECT_EQ(css.CyclesToLog(), 2);
  }

  namespace {

    // Serialises `css`, then rewrites the document to class version 1 and drops
    // the fields version 2 added (what a deck saved before them contains).
    CyclicSteadyState RoundTrip(const CyclicSteadyState& css, bool as_version_1) {
      std::ostringstream out;
      {
        cereal::JSONOutputArchive archive(out);
        archive(cereal::make_nvp("css", css));
      }
      std::string json = out.str();
      if (as_version_1) {
        const std::string current = "\"cereal_class_version\": 2";
        const auto pos = json.find(current);
        EXPECT_NE(pos, std::string::npos) << json;
        json.replace(pos, current.size(), "\"cereal_class_version\": 1");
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
      archive(cereal::make_nvp("css", loaded));
      return loaded;
    }

  }  // namespace

  TEST(CSSStoppingRule, VersionOneDecksLoadWithTheRobustRule) {
    CyclicSteadyState css;
    css.method_ = CSSMethod::MASS_BALANCE_COMPONENT;
    css.min_cycles_ = 9;
    css.mass_balance_tolerance_ = 0.002;
    const CyclicSteadyState loaded = RoundTrip(css, true);
    EXPECT_EQ(loaded.method_, CSSMethod::MASS_BALANCE_COMPONENT);
    EXPECT_EQ(loaded.min_cycles_, 9);
    EXPECT_DOUBLE_EQ(loaded.mass_balance_tolerance_.Get(), 0.002);
    EXPECT_DOUBLE_EQ(loaded.state_tolerance_.Get(), CyclicSteadyState::kDefaultStateTolerance);
    EXPECT_EQ(loaded.consecutive_cycles_, CyclicSteadyState::kDefaultConsecutiveCycles);
  }

  TEST(CSSStoppingRule, NewFieldsRoundTrip) {
    CyclicSteadyState css;
    css.method_ = CSSMethod::MASS_BALANCE_TOTAL;
    css.state_tolerance_ = 0.0;
    css.consecutive_cycles_ = 1;
    const CyclicSteadyState loaded = RoundTrip(css, false);
    EXPECT_EQ(loaded.method_, CSSMethod::MASS_BALANCE_TOTAL);
    EXPECT_DOUBLE_EQ(loaded.state_tolerance_.Get(), 0.0);
    EXPECT_EQ(loaded.consecutive_cycles_, 1);
  }

}  // namespace adsim
