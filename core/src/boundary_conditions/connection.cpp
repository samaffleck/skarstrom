/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "../pch.h"
#include "adsim/boundary_conditions/connection.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/solver/state.h"

#include <atomic>
#include <cmath>


namespace adsim {

  void Connection::MakeConnection(
    size_t id, 
    IBoundaryStream& connected_stream  
  ) {
    type_ = ValveConnection::CONNECTED;
    partner_ = &connected_stream.endpoint_id_;
    partner_stream_ = &connected_stream;
    pair_id_ = id;
  }

  void Connection::MakeConnection(
    size_t id, 
    PressureBoundaryCondition& connected_pressure_boundary  
  ) {
    type_ = ValveConnection::CONNECTED;
    partner_ = &connected_pressure_boundary.endpoint_id_;
    partner_stream_ = nullptr;
    pair_id_ = id;
  }

  // Keeps id (only used during serialisation)
  void Connection::DisconnectKeepID() {
    type_ = ValveConnection::NOT_CONNECTED;
    partner_ = nullptr;
    partner_stream_ = nullptr;
  }

  // Resets id and the replay options (they belong to the pair)
  void Connection::Disconnect() {
    type_ = ValveConnection::NOT_CONNECTED;
    partner_ = nullptr;
    partner_stream_ = nullptr;
    pair_id_ = 0;
    max_pressure_ = 0.0;
    non_negative_ = false;
  }

  const StreamData* Connection::PartnerHistory(const State& run) const {
    return partner_ ? run.History(*partner_) : nullptr;
  }

  bool Connection::PerformChecks(std::string& error_msg) const {
    if (type_ == ValveConnection::CONNECTED) {
      if (partner_ == nullptr) {
        error_msg += "No connected boundary selected.\n";
        return false;
      }
    }
    if (max_pressure_.Get() < 0.0 || !std::isfinite(max_pressure_.Get())) {
      error_msg += "The connection's max_pressure must be a finite pressure >= 0 (0: no cap). ";
      return false;
    }

    return true;
  }

  // Functions
  namespace {
    std::atomic<size_t>& IdCounter() {
      static std::atomic<size_t> counter{1};
      return counter;
    }

    // GenerateID never gives out `id` (or a smaller id) after this.
    void ReserveID(size_t id) {
      auto& counter = IdCounter();
      size_t next = counter.load(std::memory_order_relaxed);
      while (next <= id && !counter.compare_exchange_weak(next, id + 1, std::memory_order_relaxed)) {
      }
    }
  }  // namespace

  size_t GenerateID() {
    return IdCounter().fetch_add(1, std::memory_order_relaxed);
  }
  
  ConnectionEndpoint MakeEndpoint(Step& step, IBoundaryStream& stream) {
    ConnectionEndpoint endpoint;
    endpoint.conn = &stream.connection_;
    endpoint.step = &step;
    endpoint.stream = &stream;
    return endpoint;
  }

  ConnectionEndpoint MakeEndpoint(Step& step, PressureBoundaryCondition& pressure) {
    ConnectionEndpoint endpoint;
    endpoint.conn = &pressure.connection_;
    endpoint.step = &step;
    endpoint.p_boundary = &pressure;
    return endpoint;
  }

  void MutualDisconnect(ConnectionEndpoint& a, ConnectionEndpoint& b) {
    if (a.conn) {
      a.conn->Disconnect();
    }
    if (b.conn) {
      b.conn->Disconnect();
    }
  }

  bool MakeMutualConnection(ConnectionEndpoint& a, ConnectionEndpoint& b, size_t id) {
    assert(a.conn);
    assert(b.conn);
    if (!a.conn->CanConnect() || !b.conn->CanConnect()) // Can't connect to an endpoint that already has a connection 
      return false; 
    if (!a.stream && !b.stream) return false;  // pressure-pressure not supported

    if (id == 0) id = GenerateID();
    else ReserveID(id);

    if (a.stream && b.stream) {
      a.conn->MakeConnection(id, *b.stream);
      b.conn->MakeConnection(id, *a.stream);
      return true;
    }
    if (a.stream && b.p_boundary) {
      a.conn->MakeConnection(id, *b.p_boundary);
      b.conn->MakeConnection(id, *a.stream);
      return true;
    }
    if (a.p_boundary && b.stream) {
      a.conn->MakeConnection(id, *b.stream);
      b.conn->MakeConnection(id, *a.p_boundary);
      return true;
    }
    return false; // pressure-pressure not supported
  }

} // end adsim namespace
