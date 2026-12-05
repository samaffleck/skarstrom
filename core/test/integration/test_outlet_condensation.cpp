/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Condensation in the line after the column (outlet_condensation.h): the dew
// point, the knock-out flash against its closed form, and the calculation on
// a logged stream of a humid TVSA run (one cycle, fast tier).

#include <cmath>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/equations/isotherm.h"
#include "adsim/objects/compressor.h"
#include "adsim/simulation.h"
#include "adsim/solver/outlet_condensation.h"

namespace adsim {
namespace {

  // ---- dew point ---------------------------------------------------------------

  // The dew point inverts the saturation curve.
  TEST(OutletCondensation, DewPointInvertsTheSaturationCurve) {
    for (double T : {275.0, 298.15, 330.0, 373.15, 450.0}) {
      const double p = SaturationPressure("Water", T);
      EXPECT_NEAR(DewPoint("Water", p), T, 1e-6) << "T = " << T;
    }
    // Water at 3169.9 Pa (25 C).
    EXPECT_NEAR(DewPoint("Water", 3169.9), 298.15, 0.02);
    EXPECT_TRUE(std::isnan(DewPoint("Water", 0.0)));
    EXPECT_TRUE(std::isnan(DewPoint("Water", 3e7)));  // above the critical pressure
    EXPECT_TRUE(std::isnan(DewPoint("NoSuchGas", 1000.0)));
  }

  // ---- the knock-out flash -----------------------------------------------------

  // Constant flows: the closed form, the mole balance of each component, and
  // the dew points at the line and the knock-out pressure.
  TEST(OutletCondensation, FlashMatchesTheClosedForm) {
    const std::vector<double> t{0.0, 5.0, 10.0};
    const std::vector<double> p_line(3, 10e3);  // 0.1 bar: the vacuum side
    const double n_w = 0.2, n_n2 = 0.8;         // [mol/s]
    const std::map<std::string, std::vector<double>> flows{{"Water", std::vector<double>(3, n_w)},
                                                           {"Nitrogen", std::vector<double>(3, n_n2)}};
    const double P = 101325.0, T = 298.15;
    const OutletCondensationResult r = CondenseOutletStream("Water", t, p_line, flows, P, T);

    const double y_sat = SaturationPressure("Water", T) / P;
    const double liquid = n_w - y_sat / (1.0 - y_sat) * n_n2;
    EXPECT_NEAR(r.vapour_out, n_w * 10.0, 1e-12);
    EXPECT_NEAR(r.condensed, liquid * 10.0, 1e-10);
    EXPECT_NEAR(r.fraction_condensed, liquid / n_w, 1e-12);
    EXPECT_NEAR(r.gas_out.at("Water") + r.condensed, r.vapour_out, 1e-12);
    EXPECT_NEAR(r.gas_out.at("Nitrogen"), n_n2 * 10.0, 1e-12);
    // The gas leaving the knock-out is saturated at (P, T).
    EXPECT_NEAR(r.gas_out.at("Water") / (r.gas_out.at("Water") + r.gas_out.at("Nitrogen")), y_sat, 1e-12);

    // Dew points: y_w = 0.2 at 0.1 bar (2 kPa, about 17.5 C) and at 1 atm.
    EXPECT_NEAR(r.max_dew_point_line, DewPoint("Water", 0.2 * 10e3), 1e-9);
    EXPECT_NEAR(r.max_dew_point_knockout, DewPoint("Water", 0.2 * P), 1e-9);
    EXPECT_LT(r.max_dew_point_line, T);       // dry in the line ...
    EXPECT_GT(r.max_dew_point_knockout, T);   // ... wet after the pump
  }

  // Nothing condenses below the dew point, when the knock-out is warmer than
  // the saturation temperature at its pressure, or from a backflow into the bed.
  TEST(OutletCondensation, NothingCondensesWhenNotSaturated) {
    const std::vector<double> t{0.0, 1.0};
    const std::vector<double> p_line(2, 1e5);
    const std::map<std::string, std::vector<double>> dilute{{"Water", {0.01, 0.01}}, {"Nitrogen", {0.99, 0.99}}};
    EXPECT_EQ(CondenseOutletStream("Water", t, p_line, dilute, 101325.0, 298.15).condensed, 0.0);

    // Pure vapour at 1 atm in a 110 C knock-out: p_sat > P.
    const std::map<std::string, std::vector<double>> steam{{"Water", {1.0, 1.0}}, {"Nitrogen", {0.0, 0.0}}};
    EXPECT_EQ(CondenseOutletStream("Water", t, p_line, steam, 101325.0, 383.15).condensed, 0.0);
    // ... and all of it at 25 C.
    EXPECT_NEAR(CondenseOutletStream("Water", t, p_line, steam, 101325.0, 298.15).fraction_condensed, 1.0, 1e-12);

    // A backflow (flow into the bed) counts as zero.
    const std::map<std::string, std::vector<double>> back{{"Water", {-0.5, -0.5}}, {"Nitrogen", {-0.5, -0.5}}};
    const OutletCondensationResult r = CondenseOutletStream("Water", t, p_line, back, 101325.0, 298.15);
    EXPECT_EQ(r.vapour_out, 0.0);
    EXPECT_EQ(r.condensed, 0.0);
    EXPECT_TRUE(std::isnan(r.fraction_condensed));
    EXPECT_TRUE(std::isnan(r.max_dew_point_line));
  }

  // A point whose total flow goes into the bed is a backflow, even when the
  // vapour's own flow (a trace) points out of it.
  TEST(OutletCondensation, TotalFlowSetsTheDirection) {
    const std::vector<double> t{0.0, 1.0};
    const std::vector<double> p(2, 1e5);
    const std::map<std::string, std::vector<double>> f{{"Water", {1e-200, 1e-200}}, {"Nitrogen", {-1e-16, -1e-16}}};
    const OutletCondensationResult r = CondenseOutletStream("Water", t, p, f, 101325.0, 298.15);
    EXPECT_EQ(r.vapour_out, 0.0);
    EXPECT_TRUE(std::isnan(r.max_dew_point_line));
  }

  TEST(OutletCondensation, RefusesBadInput) {
    const std::vector<double> t{0.0, 1.0};
    const std::vector<double> p(2, 1e5);
    const std::map<std::string, std::vector<double>> f{{"Water", {0.1, 0.1}}, {"Nitrogen", {0.9, 0.9}}};
    EXPECT_THROW(CondenseOutletStream("Methanol", t, p, f, 1e5, 298.15), std::invalid_argument);
    EXPECT_THROW(CondenseOutletStream("Water", t, p, f, 0.0, 298.15), std::invalid_argument);
    EXPECT_THROW(CondenseOutletStream("Water", t, p, f, 1e5, -1.0), std::invalid_argument);
    EXPECT_THROW(CondenseOutletStream("Water", t, {1e5}, f, 1e5, 298.15), std::invalid_argument);
    EXPECT_THROW(CondenseOutletStream("Foo", t, p, {{"Foo", {0.1, 0.1}}}, 1e5, 298.15), std::invalid_argument);
  }

  // ---- on a logged stream --------------------------------------------------------

  // One cycle of the humid TVSA deck: the water-rich gas drawn from the bed
  // at vacuum is below its dew point in the line and above it at 1 atm and
  // 25 C, and the moles balance over the step.
  TEST(OutletCondensation, HumidTvsaEvacuationCondensesAfterCompression) {
    const auto deck = std::filesystem::current_path() / ".." / "examples" / "decks" / "Illustrative_Humid_DAC_TVSA.json";
    Simulation sim = Simulation::FromFile(deck.string());
    sim.SetParameter("cycle.number_of_cycles", 1);
    sim.SetParameter("css.method", 0);  // none: one cycle only
    const RunResult run = sim.Run();
    ASSERT_TRUE(run.Ok()) << run.message;

    // Every outlet stream of the cycle: the balance closes, and some step
    // condenses water once its gas is compressed to 1 atm.
    double condensed = 0.0;
    for (const StreamInfo& s : sim.Streams()) {
      OutletCondensationResult r;
      try {
        r = OutletCondensation(sim, s.step, s.name, "Water");
      } catch (const std::out_of_range&) {
        continue;  // no log for this endpoint
      }
      EXPECT_EQ(r.pressure_source, "default");
      EXPECT_EQ(r.pressure, kKnockoutDefaultPressure);
      EXPECT_NEAR(r.gas_out.at("Water") + r.condensed, r.vapour_out, 1e-9 * (1.0 + r.vapour_out)) << s.name;
      EXPECT_GE(r.condensed, 0.0);
      if (r.condensed > 0.0) {
        EXPECT_GT(r.max_dew_point_knockout, kKnockoutDefaultTemperature) << s.name;
        std::printf("  %s (step %d): %.4g of %.4g mol water condensed, dew point %.1f K in the line, %.1f K at 1 atm\n",
                    s.name.c_str(), s.step, r.condensed, r.vapour_out, r.max_dew_point_line, r.max_dew_point_knockout);
      }
      condensed += r.condensed;
    }
    EXPECT_GT(condensed, 0.0);

    // A given pressure is used as is; a stream that is not there is refused.
    const StreamInfo first = sim.Streams().front();
    EXPECT_EQ(OutletCondensation(sim, first.step, first.name, "Water", 2e5).pressure_source, "given");
    EXPECT_THROW(OutletCondensation(sim, 0, "no such stream", "Water"), std::out_of_range);
  }

  // Without a pressure, an endpoint with a vacuum pump in use takes the
  // pump's discharge pressure; the others the default (one cycle of a VSA
  // deck with vacuum pumps, on a coarse grid).
  TEST(OutletCondensation, DefaultPressureIsTheVacuumPumpDischarge) {
    const auto deck = std::filesystem::current_path() / ".." / "examples" / "decks" / "Haghpanah2013_PL002.json";
    Simulation sim = Simulation::FromFile(deck.string());
    sim.SetParameter("cycle.number_of_cycles", 1);
    sim.SetParameter("css.method", 0);
    sim.SetParameter("layer[1].cells", 10);
    // The vacuum pumps in use deliver at 1.3 bar.
    std::map<size_t, bool> pumped;  // endpoint ID -> it has a vacuum pump in use
    for (const auto& h : sim.Data().cycle.Endpoints()) {
      IPump* pump = nullptr;
      if (h.pressure) pump = h.pressure->pump_.get();
      else if (auto* b = dynamic_cast<BoundaryStream*>(h.stream)) pump = b->pump_.get();
      else if (auto* q = dynamic_cast<PumpBoundaryStream*>(h.stream)) pump = q->pump_.get();
      if (auto* v = dynamic_cast<VacuumPump*>(pump); v && v->use_pump_) {
        v->discharge_pressure_ = 1.3e5;
        pumped[h.id] = true;
      }
    }
    ASSERT_FALSE(pumped.empty());
    const RunResult run = sim.Run();
    ASSERT_TRUE(run.Ok()) << run.message;

    int with_pump = 0;
    for (const StreamInfo& s : sim.Streams()) {
      const OutletCondensationResult r = OutletCondensation(sim, s.step, s.name, "CarbonDioxide");
      if (pumped.count(s.endpoint_id)) {
        ++with_pump;
        EXPECT_EQ(r.pressure_source, "vacuum pump discharge") << s.name;
        EXPECT_NEAR(r.pressure, 1.3e5, 1e-6) << s.name;
      } else {
        EXPECT_EQ(r.pressure_source, "default") << s.name;
      }
      EXPECT_EQ(r.condensed, 0.0) << s.name;  // CO2 does not condense at 1.3 bar and 25 C
    }
    EXPECT_GT(with_pump, 0);
  }

}  // namespace
}  // namespace adsim
