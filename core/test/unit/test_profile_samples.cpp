/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// SampleProfile (objects/profile_samples.h): an endpoint's profile sampled
// over its step with the engine's evaluation, the deck unchanged.

#include <cmath>
#include <filesystem>
#include <sstream>

#include <cereal/archives/json.hpp>
#include <gtest/gtest.h>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/objects/profile_samples.h"
#include "adsim/objects/user_data.h"

namespace adsim {
namespace {

const std::filesystem::path kDecks = std::filesystem::current_path() / ".." / "examples" / "decks";

std::string Snapshot(UserData& data) {
  std::ostringstream oss;
  {
    cereal::JSONOutputArchive ar(oss);
    ar(data);
  }
  return oss.str();
}

void Load(UserData& data, const char* deck) {
  LoadFromJson(data, (kDecks / deck).string());
  data.EvaluateAllExpressions();
}

// Ferre2026_NaYF: the blowdown's top end (endpoint 3) is an exponential
// pressure ramp. A run starts it from the bed pressure and stretches it over
// the step time; the samples do the same from the given start pressure, and
// match the ramp's closed form.
TEST(ProfileSamples, PressureRampStartsFromTheGivenBedPressure) {
  UserData data;
  Load(data, "Ferre2026_NaYF.json");
  const auto h = data.cycle.FindEndpoint(3);
  ASSERT_TRUE(h && h->pressure);
  auto* ramp = dynamic_cast<ExponentialBoundaryValue*>(h->pressure->pressure_.get());
  ASSERT_NE(ramp, nullptr);
  const std::string before = Snapshot(data);

  const double p0 = 5.0e5;
  const ProfileSamples s = SampleProfile(data, 3, ProfileTarget::Pressure, 51, p0);
  ASSERT_TRUE(s.ok) << s.message;
  EXPECT_EQ(s.kind, "exponential");
  EXPECT_EQ(s.unit, "Pa");
  EXPECT_TRUE(s.start_from_bed);
  EXPECT_DOUBLE_EQ(s.start_value, p0);
  ASSERT_EQ(s.time.size(), 51u);
  ASSERT_EQ(s.value.size(), 51u);
  const double T = h->step->step_time_.Get();
  EXPECT_DOUBLE_EQ(s.step_time, T);
  EXPECT_DOUBLE_EQ(s.time.front(), 0.0);
  EXPECT_DOUBLE_EQ(s.time.back(), T);
  const double ev = ramp->end_value_.Get(), f = ramp->factor_.Get();
  const double ts = ramp->use_step_time_ ? T : ramp->step_time_.Get();
  for (std::size_t i = 0; i < s.time.size(); ++i) {
    const double expected = p0 + (ev - p0) * (1.0 - std::exp(-std::log(f) / ts * s.time[i]));
    EXPECT_NEAR(s.value[i], expected, 1e-9 * std::abs(p0)) << i;
  }
  // Without a start pressure: the deck's initial pressure.
  const ProfileSamples d = SampleProfile(data, 3, ProfileTarget::Pressure, 2);
  ASSERT_TRUE(d.ok);
  EXPECT_DOUBLE_EQ(d.start_value, data.ic.pressure.Get());
  EXPECT_DOUBLE_EQ(d.value.front(), data.ic.pressure.Get());
  // The deck, its profile included, is unchanged.
  EXPECT_EQ(Snapshot(data), before);
}

// A constant flow and a constant inlet temperature give n equal samples of
// the endpoint's value; a target the endpoint does not have, an unknown
// endpoint or a bad n is refused.
TEST(ProfileSamples, ConstantsAndRefusals) {
  UserData data;
  Load(data, "Perez2019_A.json");
  bool flow_seen = false;
  for (const auto& h : data.cycle.Endpoints()) {
    auto* s = dynamic_cast<BoundaryStream*>(h.stream);
    if (!s || !s->boundary_flow_) continue;
    const ProfileSamples f = SampleProfile(data, h.id, ProfileTarget::Flow, 5);
    ASSERT_TRUE(f.ok) << f.message;
    EXPECT_FALSE(f.start_from_bed);
    EXPECT_FALSE(f.unit.empty());
    for (double v : f.value) EXPECT_DOUBLE_EQ(v, f.value.front());
    const ProfileSamples t = SampleProfile(data, h.id, ProfileTarget::Temperature, 3);
    ASSERT_TRUE(t.ok) << t.message;
    EXPECT_EQ(t.unit, "K");
    if (t.kind == "constant")
      for (double v : t.value) EXPECT_DOUBLE_EQ(v, s->temperature_.Get());
    EXPECT_FALSE(SampleProfile(data, h.id, ProfileTarget::Pressure, 3).ok);  // a set-flow stream
    flow_seen = true;
  }
  EXPECT_TRUE(flow_seen);
  EXPECT_FALSE(SampleProfile(data, 9999, ProfileTarget::Pressure, 3).ok);
  EXPECT_FALSE(SampleProfile(data, 1, ProfileTarget::Pressure, 1).ok);
  EXPECT_FALSE(SampleProfile(data, 1, ProfileTarget::Pressure, 10001).ok);
}

}  // namespace
}  // namespace adsim
