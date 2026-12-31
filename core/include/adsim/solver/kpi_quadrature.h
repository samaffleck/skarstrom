/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// KPI quadratures: the time integrals behind the KPIs integrated by IDAS as
// quadrature states alongside the solution, instead of the trapezoid over the
// logged boundary samples.
//
// The integrands are what the stream log records at each logged instant (each
// endpoint's EndpointSample) plus the species flux through the two bed faces,
// evaluated at IDA's corrected solution of every step, so the integrals carry
// the integrator's own accuracy rather than the log's sampling. Quadrature
// error control is off by default (IDASettings::quadrature_error_control_):
// the quadratures then do not enter IDA's error test or step-size choice, and
// the solution, the logs and the reported (trapezoid) KPIs are exactly those of
// a run without them.
//
// Each cycle step starts the integrals from zero. The vector layout is the same
// for every step: the face block first, then the column block (the energy
// closure's heat and conversion terms), then one endpoint block per logged
// endpoint of the current step (Step::LoggedEndpoints order; unused blocks
// stay zero), then the degradation block (only for a deck whose adsorbents
// carry degradation mechanisms; DegradationQuadratureLayout). The layout is a
// plain vector of integrals so that quadrature sensitivities (IDAQuadSensInit)
// could be added over the same states later.

#include <cstddef>
#include <string>
#include <vector>

namespace adsim {

  class Fluid;
  struct EndpointSample;
  enum class BoundaryLocation;
  class UserData;
  class Equations;
  class State;
  class Step;
  class Simulation;
  class RunLayout;
  class AdsorbentDirectory;
  struct DomainVectors;

  // Reference temperature of the energy closure's enthalpies and stored
  // energies [K]. Any fixed value gives the same cycle closure once the moles
  // close (every term that depends on it is a multiple of a mole change).
  inline constexpr double kEnergyReferenceTemperature = 298.15;

  // Sorbent degradation (objects/degradation.h): the activity each cell loses
  // over a step, with the activity frozen at the value the run holds,
  //
  //   da_j = integral of sum_m r_m(T_j, p_j, q_j) a_j^n_m dt,
  //
  // T_j the cell's solid temperature, p_j and y_j the bulk gas pressure and
  // composition, q_j the cell's loadings on the adsorbent. One integral per
  // (adsorbent with mechanisms, target, absolute cell index; ghost and void
  // cells and cells without the adsorbent stay 0), then one per mechanism:
  // its loss averaged over the bed weighted by the adsorbent's solid mass in
  // each cell. Offsets are relative to the start of the block. A deck without
  // mechanisms has an empty block.
  struct DegradationQuadratureLayout {
    struct Target {
      std::size_t adsorbent = 0;  // AdsorbentID
      std::string target;         // "*" or a component
      int offset = 0;             // n_cells entries
    };
    struct Mechanism {
      std::size_t adsorbent = 0;
      std::size_t mechanism_id = 0;
      std::size_t mechanism_index = 0;  // in Degradation::mechanisms_
      std::string name;
      std::string target;
      int offset = 0;
    };
    int n_cells = 0;  // cells of the column, ghosts included
    std::vector<Target> targets;
    std::vector<Mechanism> mechanisms;
    int Size() const { return static_cast<int>(targets.size()) * n_cells + static_cast<int>(mechanisms.size()); }
    bool Empty() const { return targets.empty(); }

    // The block after a run, from the last run's layout (Simulation::RunModel):
    // the mechanisms are the deck's, the cells and their packing the run's.
    // Empty without a run.
    static DegradationQuadratureLayout For(const Simulation& sim);
    // The block for the mechanisms of `adsorbents` over the cells of `domain`
    // (n_cells cells, ghosts included): the adsorbents packed in a cell of the
    // bed with at least one mechanism, by ID, targets sorted, mechanisms in
    // stored order. The overload above and the solver (the domain of its
    // equations) call this.
    static DegradationQuadratureLayout For(const AdsorbentDirectory& adsorbents, const DomainVectors& domain,
                                           int n_cells);
  };

  // Solid mass of adsorbent `adsorbent` in each cell of the column [kg]
  // (V rho_b,k of the cell's entry; 0 in ghost and void cells and where the
  // adsorbent is absent), from the last run's layout (Simulation::RunModel);
  // empty when it is.
  std::vector<double> DegradationCellMasses(const RunLayout& run, std::size_t adsorbent);

  struct KpiQuadratureLayout {
    int n_components = 0;
    int max_endpoints = 0;  // most logged endpoints of any step of the cycle

    // Column block (after the face block): the heat that crosses the column's
    // boundary and the conversions inside it, each the sum over the cells of
    // the term the energy residuals use [W]; the *Abs entries integrate the
    // sum of the cells' magnitudes (the gross values of the closure's scale).
    enum ColumnTerm {
      kHeater,               // step energy sources, Qe dV (heaters > 0, coolers < 0)
      kHeaterAbs,
      kExchanger,            // the step medium's internal exchanger, into the bed
      kExchangerAbs,
      kJacket,               // the step medium's jacket, into the wall (outer face)
      kJacketAbs,
      kAmbient,              // the surroundings, into the wall (outer face, no medium)
      kAmbientAbs,
      kWallEnds,             // conduction into the wall through its two end faces
      kWallEndsAbs,
      kAdsorptionHeat,       // heat of adsorption released, sum rho_b,k heat dq/dt dV
      kAdsorptionHeatAbs,
      kAdsorptionTransfer,   // sensible enthalpy the adsorbed moles carry between the phases
      kLatentHeat,           // heat of condensation released (hold-up and wall film)
      kLatentHeatAbs,
      kLatentTransfer,       // sensible enthalpy the condensed moles carry between the phases
      kColumnTerms
    };
    int Column(int term) const { return 2 * n_components + term; }

    // Face block: species flux entering the bed through the bottom (end 0) and
    // top (end 1) face, per component.
    int Face(int end, int component) const { return end * n_components + component; }
    // Endpoint block k: moles in, moles out, component in (n), component out
    // (n), pump energy, integral of |molar flow|, integral of T |molar flow|,
    // enthalpy in, enthalpy out, gross enthalpy (sum_c |n_c| |h_c - h_c,ref|),
    // heat in and heat out of a buffer-tank inlet's heater (InletHeaterDuty).
    int BlockSize() const { return 10 + 2 * n_components; }
    int Block(int k) const { return 2 * n_components + kColumnTerms + k * BlockSize(); }
    static int In() { return 0; }
    static int Out() { return 1; }
    int ComponentIn(int c) const { return 2 + c; }
    int ComponentOut(int c) const { return 2 + n_components + c; }
    int Energy() const { return 2 + 2 * n_components; }
    int AbsMoles() const { return 3 + 2 * n_components; }
    int TemperatureMoles() const { return 4 + 2 * n_components; }
    int EnthalpyIn() const { return 5 + 2 * n_components; }
    int EnthalpyOut() const { return 6 + 2 * n_components; }
    int EnthalpyAbs() const { return 7 + 2 * n_components; }
    int HeaterIn() const { return 8 + 2 * n_components; }
    int HeaterOut() const { return 9 + 2 * n_components; }
    // Degradation block (after the endpoint blocks; empty without mechanisms).
    DegradationQuadratureLayout degradation;
    int DegradationStart() const { return 2 * n_components + kColumnTerms + max_endpoints * BlockSize(); }
    int Size() const { return DegradationStart() + degradation.Size(); }

    // The layout for the deck's components and cycle, over the cells of the
    // run's equations.
    static KpiQuadratureLayout For(const UserData& user_data, const Equations& equations);
    // The layout of a quadrature vector of `size` entries for `n_components`
    // (max_endpoints from the size; Size() differs from `size` when no layout
    // fits). No degradation block.
    static KpiQuadratureLayout ForSize(int n_components, int size);
    // The same for the deck's components and degradation block
    // (max_endpoints from what remains of `size`).
    static KpiQuadratureLayout ForSize(const UserData& user_data, const Equations& equations, int size);
  };

  // Duty [W] of the heater of a buffer-tank inlet (BufferTankSource::heater_) at
  // one sample of the endpoint, positive when it heats the gas:
  //   sum_c n_c (h_c(T_out) - h_c(T_in)),
  // n_c the component flows into the bed, T_in the tank's temperature, T_out the
  // inlet's set temperature (before any compressor) and h_c the enthalpy of the
  // energy balance (a real gas adds h_bar_c^R, at the bed-end pressure). 0
  // without a heater, before the tank has gas, in an isothermal run and while
  // gas leaves the bed through the inlet.
  double InletHeaterDuty(const Fluid& fluid, const Equations& equations, const EndpointSample& sample,
                         BoundaryLocation location);

  // Writes the integrands at the current state of the run's equations into
  // out[0 .. layout.Size()). The state must be unpacked with its independent
  // and diagnostic equations updated (as for logging); t_relative is the time
  // since the step start.
  void EvaluateKpiQuadratureIntegrands(UserData& user_data, Equations& equations, double t_relative,
                                       const KpiQuadratureLayout& layout, double* out);

  // Gas plus adsorbed amount of each component in the column [mol], in
  // fluid.components_ order, from the current state: the sum over the bed cells
  // of V (et y P / (R T) + sum_k rho_b,k q_k), plus the wall liquid film
  // A_w L_w of the condensing component (A_w = 4 V / d_i) and the liquid
  // hold-up V L on the solid, the quantity whose
  // time derivative the species balance holds.
  std::vector<double> ColumnInventory(const UserData& user_data, const Equations& equations);

  // Energy stored in the column (bed plus wall) [J], relative to
  // kEnergyReferenceTemperature, from the current state; each a sum over the
  // interior cells of the cell volume times:
  //   gas       et (sum_c c_c (h_c(T) - h_c(T_ref)) - P), c_c = y_c P / (R T),
  //             h_c the ideal-gas enthalpy of the energy balance's C_p
  //   solid     rho_b Cps (T_s - T_ref)       (T_s = T under LTE)
  //   adsorbed  sum_k rho_b,k sum_c q_k,c (h_a,c(T_s) - h_a,c(T_ref)), h_a the
  //             integral of the adsorbed-phase Cpa
  //   wall      V_w / V rho_w Cpw (T_w - T_ref), V_w = V (d_o^2 - d_i^2) / d_i^2
  //             the wall volume the wall balance's area factors imply
  //   hold-up   L (h_L(T_s) - h_L(T_ref)), h_L the integral of the saturated
  //             liquid's C_p,L (packed cells)
  //   film      A_w / V L_w (h_L(T_w) - h_L(T_ref)), A_w = 4 V / d_i
  // Their time derivatives are the accumulation terms of the energy balances
  // (with the gas, adsorbed and liquid mole changes the conversion terms of
  // the KPI quadratures carry). `valid` is false for an isothermal run (no
  // energy balance) and for a deck with reactions (the heat of reaction needs
  // formation enthalpies, which the closure does not have).
  struct ColumnEnergy {
    bool valid = false;
    double gas = 0.0;
    double solid = 0.0;
    double adsorbed = 0.0;
    double wall = 0.0;
    double holdup = 0.0;
    double film = 0.0;
    double Total() const { return gas + solid + adsorbed + wall + holdup + film; }
    // Sum of the magnitudes of the parts (the floor of the closure's scale).
    double Magnitude() const;
  };
  ColumnEnergy ColumnStoredEnergy(const UserData& user_data, const Equations& equations);

  // Mole balance of one cycle step from the quadratures and the column
  // inventory at the step's start and end (the per-step accumulation form of
  // Glover, Papathanasiou & Pini 2026): what entered through the endpoints (or
  // through the faces) must equal the change of the inventory. Per component,
  // in `components` order.
  struct StepBalance {
    bool valid = false;
    int open_ends = 0;  // bed ends not closed (Step::NumberOfOpenEnds)
    std::vector<std::string> components;
    std::vector<double> inventory_start;   // [mol]
    std::vector<double> inventory_end;     // [mol]
    std::vector<double> face_in_bottom;    // [mol] species flux into the bed through the bottom face
    std::vector<double> face_in_top;       // [mol] ... through the top face
    std::vector<double> endpoint_in;       // [mol] entering through the step's endpoints (gross)
    std::vector<double> endpoint_out;      // [mol] leaving through the step's endpoints (gross)

    // Energy balance of the step (kpi_history.h, CycleEnergyBalance): the
    // stored energy at the step's start and end, and the step's integrals of
    // the column block (KpiQuadratureLayout::ColumnTerm order) and of the
    // endpoint enthalpy, sum_c n_c (h_c(T_endpoint) - h_c(T_ref)) entering
    // (in) and leaving (out), from the quadratures and from the trapezoid
    // over the logged endpoint samples [J].
    ColumnEnergy energy_start;
    ColumnEnergy energy_end;
    std::vector<double> column;            // [J] per ColumnTerm; empty without the quadratures
    double enthalpy_in = 0.0;
    double enthalpy_out = 0.0;
    double enthalpy_abs = 0.0;             // gross: integral of sum_c |n_c| |h_c - h_c,ref|
    bool trapezoid_enthalpy_valid = false;
    double trapezoid_enthalpy_in = 0.0;
    double trapezoid_enthalpy_out = 0.0;
    double trapezoid_enthalpy_abs = 0.0;
    // The step's degradation block (KpiQuadratureLayout::degradation order;
    // empty without mechanisms or without the quadratures).
    std::vector<double> degradation;
    bool EnergyValid() const {
      return valid && energy_start.valid && energy_end.valid
             && column.size() == static_cast<size_t>(KpiQuadratureLayout::kColumnTerms);
    }

    double InventoryChange(size_t c) const { return inventory_end[c] - inventory_start[c]; }
    double EndpointNetIn(size_t c) const { return endpoint_in[c] - endpoint_out[c]; }
    double FaceNetIn(size_t c) const { return face_in_bottom[c] + face_in_top[c]; }
    // Totals over the components [mol].
    double TotalInventoryChange() const;
    double TotalEndpointNetIn() const;
    double TotalFaceNetIn() const;
    double TotalThroughput() const;  // gross moles in + out through the endpoints
    // Endpoint (face) moles in minus the inventory change [mol]: zero for an
    // exactly conservative integration. With one open end this is the
    // inventory-difference cross-check of that end's outflow.
    double EndpointDiscrepancy() const { return TotalEndpointNetIn() - TotalInventoryChange(); }
    double FaceDiscrepancy() const { return TotalFaceNetIn() - TotalInventoryChange(); }
    // EndpointDiscrepancy relative to the larger of |inventory change| and the
    // endpoint throughput (0 when both are 0).
    double RelativeEndpointDiscrepancy() const;
  };

  // Writes the step's quadrature vector `q` into the integrals of each logged
  // endpoint of `step` (StreamData::integrals_ of its log in `run`, the run's
  // State) and the face and endpoint totals into `balance`. `valid` false
  // marks the integrals invalid.
  void DistributeKpiQuadratures(Step& step, State& run, const KpiQuadratureLayout& layout,
                                const std::vector<std::string>& components,
                                const std::vector<double>& q, bool valid, StepBalance& balance);

  // Stores the step's energy terms in `balance` (after
  // DistributeKpiQuadratures): the stored energy at the start (taken when
  // the step started) and at the end (from the current state, which must hold
  // the step's end), and the trapezoid over the logged samples of each
  // logged endpoint of `step` of its enthalpy flow.
  void RecordStepEnergy(const UserData& user_data, const Equations& equations, Step& step, ColumnEnergy energy_start,
                        StepBalance& balance);

}  // namespace adsim
