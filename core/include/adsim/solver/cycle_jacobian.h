/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The Jacobian of the cycle map, from assembled matrices (prototype).
//
// Internal header, for the prototype Newton method on the cyclic steady state
// (AccelerateCyclicSteadyState::newton_jacobian_) and its tests.
//
// G maps the differential state x at the start of a cycle to the state one
// cycle later. CycleJacobian runs one cycle from x exactly as the solver does
// (the step sequence is IDA's own) and, when asked, carries S = dy/dx along
// it. At each accepted point (t_n, y_n, y'_n) the residual F is linearised
// with the solver's coloured difference quotient, which gives the matrices
// F_y and F_y', and S takes one implicit step of the variational equation
//     F_y S + F_y' S' = 0,   S'_n = a_0 S_n + a_1 S_(n-1) + ...
// with the variable-step BDF weights a_i on the accepted points:
//     (F_y + a_0 F_y') S_n = -F_y' (a_1 S_(n-1) + ...).
// So all columns share one band factorisation for each accepted step. The
// equation is linear in S by construction: there is no corrector iteration
// that the corners of the residual (upwind switch, limiters, clamps) could
// stop, which is what defeats IDAS's own sensitivities
// (cycle_sensitivity.h; docs/cyclic-steady-state.md).
//
// At a step switch the differential unknowns are continuous, so the columns of
// S at them carry over, and the BDF starts again at order 1. That formula
// reads only the differential entries of S_(n-1) (F_y' has no other columns),
// so the algebraic sensitivities need no consistent-IC solve of their own.
//
// S is integrated on IDA's steps but without error control of its own: the
// result is an approximation of dG/dx, good enough to steer a Newton method
// whose residual G(x) - x is the engine's own cycle.
//
// Scope: a single bed without connected streams, buffer tanks, steps that end
// on a pressure or sorbent degradation. Create refuses other decks.

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include <Eigen/Dense>

namespace adsim {

  class Equations;
  class UserData;

  struct CycleJacobianOptions {
    // Relative tolerance of the cycles (0: the deck's settings.reltol).
    double reltol = 0.0;
    // Highest BDF order of the sensitivity steps; the order is the smallest
    // of this, IDA's order at the step and the points since the last switch.
    int max_order = 3;
    // A sensitivity step may span this many accepted steps (1: every step).
    // The last point of each cycle step is always one.
    int stride = 4;
  };

  // Work and time, summed over the calls of Evaluate.
  struct CycleJacobianStats {
    int cycles = 0;               // cycles run, with or without the Jacobian
    int jacobians = 0;            // of those, cycles that also gave the Jacobian
    long steps = 0;               // accepted steps
    long sensitivity_steps = 0;   // sensitivity steps (one factorisation each)
    double plain_s = 0.0;         // wall time of the cycles without the Jacobian
    double jacobian_s = 0.0;      // wall time of the cycles with it
    double assembly_s = 0.0;      // of that: the matrices F_y and F_y'
    double linear_algebra_s = 0.0;  // of that: factorisations and solves
  };

  class CycleJacobian {
  public:
    // Sets up an integrator for `data`, which must outlive the object and
    // must not be run by anything else meanwhile. nullptr, with the reason in
    // `error`, for a deck outside the scope or one that does not initialise.
    static std::unique_ptr<CycleJacobian> Create(UserData& data, const CycleJacobianOptions& options,
                                                 std::string& error);
    ~CycleJacobian();
    CycleJacobian(const CycleJacobian&) = delete;
    CycleJacobian& operator=(const CycleJacobian&) = delete;

    // The unknowns: IDA's differential entries, as indices into the banded
    // state vector (CycleState::differential_index), ascending.
    const std::vector<std::size_t>& DifferentialIndex() const;
    std::size_t Size() const { return DifferentialIndex().size(); }
    // The integrator's current values of the unknowns (the deck's initial
    // state before the first Evaluate).
    std::vector<double> Current() const;
    // Replaces the whole banded state (y and y' of a CycleState), including
    // the algebraic entries from which the next consistent-IC solve starts.
    bool SetState(const std::vector<double>& y, const std::vector<double>& yp);

    // One cycle from the unknowns x: gx = G(x) and, unless null,
    // (*jacobian)(i, j) = dG_i / dx_j. False when the cycle fails (`error`).
    bool Evaluate(const std::vector<double>& x, std::vector<double>& gx, Eigen::MatrixXd* jacobian,
                  std::string& error);

    // For the evaluations that follow (<= 0: the deck's).
    bool SetRelativeTolerance(double reltol);

    const CycleJacobianStats& Stats() const;

  private:
    struct Impl;
    explicit CycleJacobian(std::unique_ptr<Impl> impl);
    std::unique_ptr<Impl> impl_;
  };

}  // namespace adsim
