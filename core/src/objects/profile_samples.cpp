/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/profile_samples.h"

#include <memory>
#include <sstream>

#include <cereal/archives/json.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>

#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/boundary_value.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/user_data.h"

namespace adsim {

  namespace {

    // A deep copy, so evaluating (and initialising) it leaves the deck's
    // profile as it is.
    std::unique_ptr<IBoundaryValue> Copy(const std::unique_ptr<IBoundaryValue>& profile) {
      std::stringstream ss;
      {
        cereal::JSONOutputArchive out(ss);
        out(profile);
      }
      std::unique_ptr<IBoundaryValue> copy;
      cereal::JSONInputArchive in(ss);
      in(copy);
      return copy;
    }

    const char* FlowUnit(FlowType type) {
      switch (type) {
        case FlowType::VELOCITY: return "m/s";
        case FlowType::VOLUME: return "m3/s";
        case FlowType::MOLAR: return "mol/s";
        case FlowType::MASS: return "kg/s";
      }
      return "";
    }

  }  // namespace

  ProfileSamples SampleProfile(UserData& data, std::size_t endpoint_id, ProfileTarget target, int n,
                               std::optional<double> start_pressure) {
    ProfileSamples out;
    if (n < 2 || n > 10000) {
      out.message = "the number of samples must be 2 to 10000, not " + std::to_string(n);
      return out;
    }
    data.cycle.EnsureIds();
    const auto h = data.cycle.FindEndpoint(endpoint_id);
    if (!h) {
      out.message = "no endpoint " + std::to_string(endpoint_id);
      return out;
    }
    auto refuse = [&](const char* what) {
      out.message = "endpoint " + std::to_string(endpoint_id) + " ('" + h->log_name + "') has no " + what;
      return out;
    };
    out.step_time = h->step->step_time_.Get();
    const ExpressionParam* constant = nullptr;      // the value of a constant without a profile object
    const std::unique_ptr<IBoundaryValue>* slot = nullptr;
    bool pressure = false;
    if (target == ProfileTarget::Temperature) {
      if (h->stream) {
        constant = &h->stream->temperature_;
        slot = &h->stream->temperature_profile_;
      } else if (h->pressure) {
        constant = &h->pressure->temperature_;
        slot = &h->pressure->temperature_profile_;
      } else {
        return refuse("inlet temperature (it is closed)");
      }
      out.unit = "K";
    } else if (target == ProfileTarget::Pressure) {
      if (h->pressure) slot = &h->pressure->pressure_;
      else if (auto* v = dynamic_cast<ValveBoundaryStream*>(h->stream)) slot = &v->boundary_value_;
      else if (auto* p = dynamic_cast<PumpBoundaryStream*>(h->stream)) slot = &p->setpoint_;
      else return refuse("pressure profile (it is not a pressure boundary, a valve stream or a pump stream)");
      pressure = true;
      out.unit = "Pa";
    } else {
      auto* s = dynamic_cast<BoundaryStream*>(h->stream);
      if (!s || !s->boundary_flow_) return refuse("flow profile (it is not a set-flow stream)");
      slot = &s->boundary_flow_->profile_;
      out.unit = FlowUnit(s->boundary_flow_->GetType());
    }

    std::unique_ptr<IBoundaryValue> profile = (slot && *slot) ? Copy(*slot) : nullptr;
    const BoundaryValueType type = profile ? profile->GetType() : BoundaryValueType::CONSTANT;
    const KindDescriptor* kind = KindAt(ModelFamily::Profile, static_cast<std::size_t>(type));
    out.kind = kind ? kind->tag : std::string("constant");
    std::optional<RampStart> ramp;
    if (pressure && profile && type != BoundaryValueType::CONSTANT) {
      // As PressureBoundaryCondition / ValveBoundaryStream / PumpBoundaryStream::Initialise do.
      out.start_from_bed = true;
      out.start_value = start_pressure ? *start_pressure : data.ic.pressure.Get();
      ramp = RampStart{out.start_value, out.step_time};
    }
    out.time.resize(static_cast<std::size_t>(n));
    out.value.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      const double t = out.step_time * static_cast<double>(i) / static_cast<double>(n - 1);
      out.time[static_cast<std::size_t>(i)] = t;
      double v;
      if (constant) v = EvaluateInletTemperatureProfile(*constant, profile.get(), t);
      else v = profile ? profile->GetValue(t, ramp ? &*ramp : nullptr) : std::numeric_limits<double>::quiet_NaN();
      out.value[static_cast<std::size_t>(i)] = v;
    }
    if (!out.start_from_bed) out.start_value = out.value.front();
    out.ok = true;
    return out;
  }

}  // namespace adsim
