/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// STL includes
#include <vector>
#include <cstdio>
#include <string>

// SUNDIALS includes
#include <ida/ida.h>                  // IDA core
#include <sundials/sundials_types.h>  // realtype
#include <nvector/nvector_serial.h>   // or your N_Vector of choice

// Adsim includes
#include "adsim/solver/cyclic_steady_state.h"
#include "adsim/solver/warning_settings.h"
#include "adsim/solver/jacobian.h"
#include "adsim/math/expression_param.h"


namespace adsim {

  // Convective face-reconstruction scheme for the species balance. WENO
  // and van Leer are higher-order reconstructions of the interior
  // face value; Upwind is first order (the default up to engine 0.4, and what a
  // deck saved before the setting existed runs with). Selecting a scheme changes only
  // how the face mole fraction is interpolated, not the conserved cell-centred
  // state, so total species mass is unaffected. WENOScaled (the default) is WENO with an
  // epsilon relative to the profile's scale (kWenoScaledRelativeEpsilon): it
  // keeps the dissipative linear weights on nearly flat profiles, for steep
  // reaction fronts where WENO and van Leer leave undamped ripples on the
  // products (docs/numerics.md). Values are serialised as integers: append
  // new schemes, never renumber.
  enum class AdvectionScheme { Upwind, WENO, VanLeer, WENOScaled };

  // Relative epsilon of AdvectionScheme::WENOScaled: epsilon = 1e-12 +
  // kWenoScaledRelativeEpsilon s^2, s = min(max y, 1 - min y) over the stencil,
  // so the weights stay near linear where the profile changes by less than
  // about sqrt(0.03) s = 0.17 s per cell. Chosen on the steep reaction-front
  // reproducer (test_reaction_front_advection.cpp): 0.01 still took 7.6 times
  // Upwind's steps on 60 cells, 0.03 to 0.1 took about 2 times on every
  // variant, and the step-front overshoot grows with it (1.0e-2, 1.6e-2 and
  // 2.2e-2 on a 0.2 -> 0.5 step for 0.01, 0.03 and 0.1).
  inline constexpr double kWenoScaledRelativeEpsilon = 0.03;

  // Where a valve stream reads the bed-side pressure of its linear valve law.
  // Face (the default) is the bed end: the mean of the ghost and the end cell,
  // the pressure the boundary fluxes see. EndCell is the centre of the last
  // packed cell, as in models that represent the column as a series of
  // well-mixed cells and attach the valve to the last one (toPSAil,
  // calcVolFlowRaTa2ValFiv.m); the two differ by the half-cell pressure drop
  // and agree as the grid is refined. A connected valve then also reads its
  // partner's end-cell pressure (StreamData::GetEndCellPressure).
  enum class ValveBedPressure { Face = 0, EndCell = 1 };

  class IDASettings {
  public:
    long int max_num_steps = 100000;
    // Cap on OneStep iterations within a single IntegrateStep call. Guards
    // against the outer loop spinning forever when IDA shrinks the step size
    // aggressively (e.g. near a singular Jacobian). 0 disables the cap.
    long int max_iters_per_step = 50000;
    ExpressionParam init_step{1e-10};
    ExpressionParam min_step{1e-15};
    // Maximum internal step [s]; 0 (the default) means no cap, leaving the step
    // size to IDA's error control. The logged trajectory no longer depends on
    // it (long steps are filled in from IDA's interpolant).
    ExpressionParam max_step{0.0};
    ExpressionParam reltol{1e-6};
    int max_order = 5; // BDF [1->5]
    int max_nonlin_iters = 15; // per step
    int max_conv_fails = 200;
    int max_err_test_fails = 40;
    ExpressionParam nonlin_conv_coef{0.1}; // 0 => default; otherwise (0,1]
    // s [-] of the trace-concentration tolerances of a liquid deck (version 8;
    // Equations::ScaleTraceTolerances): the absolute tolerance of component
    // i's mole fraction is s x_ref,i and of its loading s q*(x_ref,i), with
    // x_ref,i the largest inlet or initial mole fraction of i, between 1e-30
    // and the scalar 1e-8 of a gas deck. A gas deck does not read it.
    ExpressionParam trace_tolerance_factor{kDefaultTraceToleranceFactor};
    static constexpr double kDefaultTraceToleranceFactor = 1e-4;

    // Convective face-reconstruction scheme for the species balance. WENO
    // reaches a grid-converged result on 4-10x fewer cells than Upwind, and
    // WENOScaled reaches the same limit with a smaller error in most KPIs and
    // fewer steps (docs/numerics.md, "Advection schemes").
    AdvectionScheme advection_scheme_ = AdvectionScheme::WENOScaled;

    // Bed-side pressure of every valve stream's flow law (see ValveBedPressure).
    ValveBedPressure valve_bed_pressure_ = ValveBedPressure::Face;

    // Cycles of series and profiles the log keeps (the memory-heavy data; the
    // KPIs and the CSS record of every cycle are always kept). The log always
    // keeps the cycles the CSS check reads (CyclicSteadyState::CyclesToLog).
    // 1 keeps a long run of a fine grid inside the 2 GB of the web solver.
    int max_cycles_to_keep_ = 1;

    // Number of rows per step written to the profile CSV files
    // (EquationLog::SaveToFile): the written rows are decimated to about this
    // many, the first and last row of every step always included. It does not
    // limit the in-memory log, which records every accepted solver step (the
    // profiles use that resolution; the mass-balance check's face-flux
    // integrals are accumulated over every point as it is logged) up to the
    // memory budget kMaxEquationLogBytesPerStep (log.h). The solver also logs at least
    // this many points per step: when one solver step is longer than
    // step_time / max_log_points_per_step_, fill-in points are interpolated
    // inside it. <= 0 writes every row and adds no fill-in points.
    int max_log_points_per_step_ = 200;

    // Thin the in-memory result log (EquationLog::min_row_interval_): keep
    // about one to two times max_log_points_per_step_ rows per step, plus
    // geometrically spaced rows over the transient at each step start and the
    // step's first and last row, instead of every logged point. It cuts the
    // log's memory by up to an order of magnitude on long steps. The CSS
    // check, the KPIs and the integrals over a step use every point whether
    // or not the log is thinned; the profiles, series and the peaks read from
    // the rows (operating limits, run-health peaks) are sampled more coarsely,
    // and the bed-end series is no longer row-aligned with the stream logs.
    // Off by default. Has no effect when max_log_points_per_step_ <= 0.
    bool thin_log_ = false;

    // Jacobian construction (transient, not serialised): benchmarking and
    // verification switches only.
    JacobianMode jacobian_mode_ = JacobianMode::Coloured;
    bool record_jacobian_pattern_ = false;

    // Reduced DAE unknowns (transient, not serialised; see solver_performance.md
    // item 9 in samaffleck/skarstrom-gui). With local thermal equilibrium the
    // solid temperature is the algebraic constraint Ts = Tf: aliasing it to Tf
    // removes one unknown per cell. The gas concentration C = P / (R T) has no
    // time derivative in any residual: deriving it from P and T removes
    // another. Both shrink the band (2 neq each side), the LU and the colour
    // count (1.13-1.25x on the example decks). The equations solved are the
    // same; the error test loses the removed entries, so the integration path
    // (step sizes, results in the last digits) differs from the full set.
    bool alias_lte_solid_temperature_ = true;
    bool derived_concentration_ = true;
    // Size the banded matrix from the coupling reach measured by a difference-
    // quotient probe at the initial state (BandedJacobian::ProbeBandwidth)
    // instead of the 2 neq each side that covers every scheme (about 45% less
    // LU work; results are byte-identical). The coloured Jacobian's band
    // audits keep scanning the full 2 neq reach; if one finds a coupling
    // outside the matrix band, the solver rebuilds the linear solver with the
    // full band and restarts from the current point (SolverData::WidenBand).
    bool band_from_probe_ = true;
    // Testing only: narrows the probed band by this many diagonals on each side
    // so that an audit finds couplings outside it and WidenBand runs.
    int band_probe_shrink_for_testing_ = 0;
    // Testing only: the coloured Jacobian learns its pattern from its first
    // band evaluation alone (no generic-state probes, no learning windows in
    // the first cycle), so the pattern starts incomplete and the band audits
    // must find the rest (BandedJacobian::NumMisses).
    bool jacobian_learn_once_for_testing_ = false;

    // Solver settings (transient, not serialised; see item 10 of
    // solver_performance.md in samaffleck/skarstrom-gui).
    // IDASetSuppressAlg: leave the algebraic variables out of the local error
    // test. With pressure_differential_ those are the ghost cells (mirror
    // relations with no time derivative) and the face velocity: their jumps at
    // a boundary-condition switch no longer fail the error test, which took
    // 40-60% of the steps on the cyclic example decks (1.3-2.1x) at the same
    // accuracy against a reltol = 1e-8 reference.
    bool suppress_alg_ = true;
    // IDASetDeltaCjLSetup: IDA refreshes the Jacobian when cj / cj_old leaves
    // [(1 - dcj) / (1 + dcj), its inverse]; SUNDIALS' default is 0.25. < 0
    // leaves the default.
    double delta_cj_lsetup_ = -1.0;
    // Step-growth threshold (IDASetEtaFixedStepBounds, eta_max_fx): after an
    // accepted step IDA keeps the step size unless its error estimate allows
    // one at least this many times larger (it never grows by more than 2).
    // SUNDIALS' default is 2, so IDA holds a step until it can double it.
    // A lower threshold (1.2-1.5) takes fewer steps and fails more error
    // tests, at the same tolerances (docs/numerics.md, "The start of a cycle
    // step"). 0 leaves the default; other values must be >= 1.
    double step_growth_threshold_ = 0.0;
    // Tag the pressure as a differential variable (its residual carries dP/dt)
    // instead of algebraic: with suppress_alg_ it then stays in the error test
    // while the ghost cells and the face velocity leave it.
    bool pressure_differential_ = true;
    // KPI quadratures (transient, not serialised; kpi_quadrature.h): integrate
    // the endpoint flows, pump energy and face fluxes as IDAS quadrature
    // states, reported beside the trapezoid KPIs. Error control is off by
    // default, so the quadratures leave the step sequence (and every other
    // result) unchanged; on, they join IDA's error test with reltol and
    // quadrature_abstol_ [mol or J].
    bool kpi_quadratures_ = true;
    bool quadrature_error_control_ = false;
    double quadrature_abstol_ = 1e-10;

    CyclicSteadyState css{};
    AccelerateCyclicSteadyState acc_css{};
    WarningSettings warnings_{};  // advisory warnings a run reports

    void EvaluateExpressions(const EvalContext& ctx) {
      init_step.Evaluate(ctx);
      min_step.Evaluate(ctx);
      max_step.Evaluate(ctx);
      reltol.Evaluate(ctx);
      nonlin_conv_coef.Evaluate(ctx);
      trace_tolerance_factor.Evaluate(ctx);
      css.EvaluateExpressions(ctx);
    }

  private:
    friend class ::cereal::access;
    // Version 1 archive (deck import; adsorbent and cycle files): frozen. A new
    // deck field goes to the parameter registry and the version 2 layout, not here.
    template<class Archive>
    void serialize(Archive& ar, std::uint32_t const version) {
      ar(
        cereal::make_nvp("Maximum_Number_Of_Steps", max_num_steps),
        cereal::make_nvp("Initial_Step_Size", init_step),
        cereal::make_nvp("Minimum_Step_Size", min_step),
        cereal::make_nvp("Maximum_Step_Size", max_step),
        cereal::make_nvp("Relative_Tolerance", reltol),
        cereal::make_nvp("Maximum_Backwards_Difference_Formula_Order", max_order),
        cereal::make_nvp("Maximum_Nonlinear_Itterations_Per_Step", max_nonlin_iters),
        cereal::make_nvp("Maximum_Nonlinear_Convergence_Failures", max_conv_fails),
        cereal::make_nvp("Maximum_Error_Test_Failures", max_err_test_fails),
        cereal::make_nvp("Cyclic_Steady_State", css),
        cereal::make_nvp("max_cycles_to_keep", max_cycles_to_keep_)
      );
      if (version >= 1) {
        ar(cereal::make_nvp("Maximum_Iterations_Per_Step", max_iters_per_step));
      }
      if (version >= 2) {
        ar(cereal::make_nvp("Advection_Scheme", advection_scheme_));
      } else if constexpr (Archive::is_loading::value) {
        // A deck saved before the setting existed (v < 2) was an upwind run:
        // keep it one rather than move it to a newer default.
        advection_scheme_ = AdvectionScheme::Upwind;
      }
      if (version >= 3) {
        ar(cereal::make_nvp("Accelerate_Cyclic_Steady_State", acc_css));
      }
      if (version >= 4) {
        ar(cereal::make_nvp("Maximum_Log_Points_Per_Step", max_log_points_per_step_));
      }
      if (version >= 6) {
        ar(cereal::make_nvp("Warnings", warnings_));
      }
      if (version >= 7) {
        ar(cereal::make_nvp("Valve_Bed_Pressure", valve_bed_pressure_));
      }
      // version < 7: valve_bed_pressure_ stays Face (the behaviour before v7).
      if (version >= 8) {
        ar(cereal::make_nvp("Trace_Tolerance_Factor", trace_tolerance_factor));
      }
      // thin_log_ is written only when it is on, so a deck with it off saves
      // as before (no class-version bump); a deck without it loads with it
      // off. Binary archives always carry it. It must stay the last field.
      if constexpr (!cereal::traits::is_text_archive<Archive>::value) {
        ar(cereal::make_nvp("Thin_Log", thin_log_));
      } else if constexpr (Archive::is_saving::value) {
        if (thin_log_) ar(cereal::make_nvp("Thin_Log", thin_log_));
      } else {
        const char* next = ar.getNodeName();
        if (next && std::string(next) == "Thin_Log") ar(cereal::make_nvp("Thin_Log", thin_log_));
      }
      // v5: the default max step changed from 2 s to no cap. Decks saved before
      // v5 that still carry the old default ("2") move to the new one; any value
      // or expression the user chose is kept.
      if constexpr (Archive::is_loading::value) {
        if (version < 5 && max_step.GetExpr() == "2") max_step = 0.0;
      }
    }
  };

  inline int ida_accumulate(int current, int flag, const char* what) {
    if (flag != IDA_SUCCESS) {
      std::fprintf(stderr, "[IDA] %s failed with flag = %d\n", what, flag);
      if (current == IDA_SUCCESS) return flag;
    }
    return current;
  }

  inline int ApplyIDASettings(void* ida_mem, const IDASettings& s) {
    int rc = IDA_SUCCESS;

    if (s.max_num_steps > 0)
      rc = ida_accumulate(rc, IDASetMaxNumSteps(ida_mem, s.max_num_steps), "IDASetMaxNumSteps");
    if (s.init_step.Get() > 0.0)
      rc = ida_accumulate(rc, IDASetInitStep(ida_mem, s.init_step.Get()), "IDASetInitStep");
    if (s.min_step.Get() > 0.0)
      rc = ida_accumulate(rc, IDASetMinStep(ida_mem, s.min_step.Get()), "IDASetMinStep");
    if (s.max_step.Get() > 0.0)
      rc = ida_accumulate(rc, IDASetMaxStep(ida_mem, s.max_step.Get()), "IDASetMaxStep");

    if (s.max_order > 0)
      rc = ida_accumulate(rc, IDASetMaxOrd(ida_mem, s.max_order), "IDASetMaxOrd");
    if (s.max_nonlin_iters > 0)
      rc = ida_accumulate(rc, IDASetMaxNonlinIters(ida_mem, s.max_nonlin_iters), "IDASetMaxNonlinIters");
    if (s.max_conv_fails > 0)
      rc = ida_accumulate(rc, IDASetMaxConvFails(ida_mem, s.max_conv_fails), "IDASetMaxConvFails");
    if (s.max_err_test_fails > 0)
      rc = ida_accumulate(rc, IDASetMaxErrTestFails(ida_mem, s.max_err_test_fails), "IDASetMaxErrTestFails");
    if (s.nonlin_conv_coef.Get() > 0.0)
      rc = ida_accumulate(rc, IDASetNonlinConvCoef(ida_mem, s.nonlin_conv_coef.Get()), "IDASetNonlinConvCoef");
    if (s.suppress_alg_)
      rc = ida_accumulate(rc, IDASetSuppressAlg(ida_mem, SUNTRUE), "IDASetSuppressAlg");
    if (s.delta_cj_lsetup_ >= 0.0 && s.delta_cj_lsetup_ < 1.0)
      rc = ida_accumulate(rc, IDASetDeltaCjLSetup(ida_mem, s.delta_cj_lsetup_), "IDASetDeltaCjLSetup");
    if (s.step_growth_threshold_ >= 1.0)
      rc = ida_accumulate(rc, IDASetEtaFixedStepBounds(ida_mem, 1.0, s.step_growth_threshold_), "IDASetEtaFixedStepBounds");

    // The other step-size ratio bounds (IDASetEtaMax/EtaMin/EtaLow/...) are left
    // at the SUNDIALS defaults. Note SUNDIALS does not reject out-of-range eta
    // values: it silently substitutes its default and still returns
    // IDA_SUCCESS (ida_io.c), so a return-code check cannot catch a bad one.
    // A former IDASetEtaMax(0.9) (must be > 1) was replaced by 2 this way, and
    // the accompanying IDASetEtaMin(0.1) never binds: after a successful step
    // IDA's proposed ratio is always >= ~0.58, above the default floor of 0.5.

    // First failing flag (IDA_SUCCESS if every call succeeded). Callers must
    // check it: a rejected setting otherwise leaves IDA on its default.
    return rc;
  }

} // end adsim namespace

CEREAL_CLASS_VERSION(adsim::IDASettings, 8);
