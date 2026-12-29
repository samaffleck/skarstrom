/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/math/expression_param.h"

// STL includes
#include <string>
#include <vector>
#include <unordered_map>
#include <memory>
#include <atomic>

// Cereal includes
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/unordered_map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/access.hpp>
#include <cereal/cereal.hpp>

namespace adsim {
  
  class Step;
  class State;
  class StreamData;
  class IBoundaryStream;
  class PressureBoundaryCondition;

  static const char* ValveConnectionList[] = {
		"Not Connected",	// 0
		"Connected"		// 1 
	};

	enum class ValveConnection {
		NOT_CONNECTED = 0,
		CONNECTED = 1
	};

  class Connection {
  public:
    void MakeConnection(size_t id, 
      IBoundaryStream& connected_stream);
    void MakeConnection(size_t id,
      PressureBoundaryCondition& connected_pressure_boundary);
    void Disconnect();
    void DisconnectKeepID();
    bool PerformChecks(std::string& error_msg) const;
    bool IsConnected() const noexcept { return type_ == ValveConnection::CONNECTED; }
    bool CanConnect() const noexcept { return !IsConnected(); }
    const size_t GetID() const noexcept { return pair_id_; } 

    // The partner endpoint (set by MakeConnection; null when not connected):
    // a link to its endpoint ID field (IBoundaryStream::endpoint_id_ or
    // PressureBoundaryCondition::endpoint_id_), so the link follows an ID
    // that Cycle::EnsureIds assigns after the connection was made. The
    // partner's log is run data: PartnerHistory reads it from the run's State.
    const size_t* partner_ = nullptr;
    bool HasPartner() const noexcept { return partner_ != nullptr; }
    size_t PartnerEndpointId() const noexcept { return partner_ ? *partner_ : 0; }
    // The partner's log in `run` (State::endpoints[PartnerEndpointId()]),
    // or nullptr when there is no partner or it has no entry yet.
    const StreamData* PartnerHistory(const State& run) const;
    // The partner when it is a flow stream, set and cleared with partner_
    // (null for a pressure boundary). A set-flow stream asks its kind and
    // direction, to know which stream of a set-flow pair sets the flow
    // (BoundaryStream::SetsConnectedFlow).
    IBoundaryStream* partner_stream_ = nullptr;

    // Options of the replay into a connected set-flow stream (BoundaryStream
    // without a device). They limit the gas the replay delivers into this
    // stream's bed; the partner's run, and so its log, is not changed.
    // Ignored on any other endpoint kind (PerformSpecificChecks refuses them
    // on valve and pump streams). Both off by default: the replay is then the
    // partner's logged flow as it is, both ways. Of two connected set-flow
    // streams only one replays (BoundaryStream::SetsConnectedFlow); the
    // options do nothing on the other.
    //
    // max_pressure_ [Pa], 0 = no cap: the replayed inflow is scaled by
    // InflowPressureCapWeight of this bed's end-face pressure, so the face is
    // held at the cap (within InflowPressureCapBand) and the inflow drops to
    // what that pressure admits. Gas the partner logged as given but this bed
    // did not take is not delivered: it stays in the partner's log.
    ExpressionParam max_pressure_{0.0};
    // Forward only: a replayed back-flow (gas that flowed into the partner's
    // bed through its endpoint) is clipped to zero, so this bed is not
    // drained. The partner's back-flow is then gas from outside the pair.
    bool non_negative_ = false;

    bool HasMaxPressure() const { return max_pressure_.Get() > 0.0 || max_pressure_.HasExpression(); }
    bool HasReplayOptions() const { return non_negative_ || HasMaxPressure(); }
    void EvaluateExpressions(const EvalContext& ctx) { max_pressure_.Evaluate(ctx); }
    
  private:
    ValveConnection type_ = ValveConnection::NOT_CONNECTED;
    size_t pair_id_ = 0; 

    friend class cereal::access;
		// Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
		// deck field goes to the parameter registry and the version 2 layout, not here.
		template <class Archive>
		void serialize(Archive& ar, std::uint32_t const version) {
			ar(
				cereal::make_nvp("Connection_Type", type_),
				cereal::make_nvp("Pair_ID", pair_id_)
			);
			// The replay options: written only when one is set and read only
			// when present, so a connection without them saves byte for byte
			// as before (no class-version bump; an older engine cannot read a
			// deck that sets one). Binary archives carry them always.
			if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
				ar(cereal::make_nvp("Max_Pressure", max_pressure_), cereal::make_nvp("Non_Negative", non_negative_));
			} else if constexpr (Archive::is_saving::value) {
				if (HasReplayOptions())
					ar(cereal::make_nvp("Max_Pressure", max_pressure_), cereal::make_nvp("Non_Negative", non_negative_));
			} else {
				const char* next = ar.getNodeName();
				if (next && std::string(next) == "Max_Pressure")
					ar(cereal::make_nvp("Max_Pressure", max_pressure_), cereal::make_nvp("Non_Negative", non_negative_));
			}
		}
  };

  struct ConnectionEndpoint {
    Connection* conn = nullptr;
    Step* step = nullptr;
    IBoundaryStream* stream = nullptr;
    PressureBoundaryCondition* p_boundary = nullptr;
  };

  // A new pair id: one more than any id this process has given out or
  // kept (MakeMutualConnection with an id).
  size_t GenerateID();
  ConnectionEndpoint MakeEndpoint(Step& step, IBoundaryStream& stream);
  ConnectionEndpoint MakeEndpoint(Step& step, PressureBoundaryCondition& pressure);
  void MutualDisconnect(ConnectionEndpoint& a, ConnectionEndpoint& b);
  // Connect a and b under pair id `id`, or under a new id (GenerateID) when
  // `id` is 0. A loaded deck keeps its stored ids this way, so loading the
  // same deck twice gives the same ids. A kept id is never given out again
  // by GenerateID.
  bool MakeMutualConnection(ConnectionEndpoint& a, ConnectionEndpoint& b, size_t id = 0);

} // end adsim namespace

// Here rather than in the .cpp, so that every archive that serialises this
// class sees the version (a translation unit without it would use 0).
CEREAL_CLASS_VERSION(adsim::Connection, 1);
