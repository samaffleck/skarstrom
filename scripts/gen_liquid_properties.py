#!/usr/bin/env python3
# Skarstrom - pressure and temperature swing adsorption simulator
# Copyright (c) 2024-2026 Sam Affleck and contributors
# Licensed under the terms in the LICENSE file at the repository root.
"""Generate core/include/adsim/objects/liquid_properties.gen.h.

Saturated-liquid property data for the components of the component table
(component_properties.h) that have a saturation curve. The hand-written
functions that use the data are in liquid_properties.h.

Sources (development time only; the engine does not link CoolProp):
  molar density     ANCILLARIES.rhoL of the pinned CoolProp fluid file
                    (gen_component_properties.py pins the files by SHA-256),
                    kept as the ancillary: rho = reducing_value * (1 + sum n_i theta^t_i)
  Cp,L, beta_T, alpha_P, mu, k   CoolProp 6.7.0 (Python) at saturation (Q = 0), fitted over
                    the window [T_lo, T_hi] = [max(T_triple, 200 K), min(0.9 T_c, 600 K)]:
                      Cp,L  [J/(mol K)]  degree-4 polynomial in x (all three polynomials: near-minimax
                      relative error, Lawson's algorithm)
                      beta_T [1/Pa]      exp of a degree-6 polynomial in x (ln beta_T is fitted, minimax in the
                                         relative error; a plain polynomial cannot follow the minimum of
                                         beta_T of water and its rise towards T_c)
                      alpha_P [1/K]      exp of a degree-12 polynomial in x, fitted to CoolProp's
                                         isobaric_expansion_coefficient (not to the derivative of the rhoL
                                         ancillary, which is 20 % low for water at 298 K). Fitted and
                                         scored only where alpha_P >= ALPHA_FLOOR of its maximum: water has
                                         its density maximum at 277 K, where alpha_P is zero and a relative
                                         error has no meaning
                      k     [W/(m K)]    degree-2 polynomial in x
                      mu    [Pa s]       Vogel, ln mu = A + B / (T - C)
                    with x = 2 (T - T_lo) / (T_hi - T_lo) - 1, so x is in [-1, 1].
The beta_T and alpha_P fits are to the saturated liquid. Below its normal boiling
point that is the 1 bar isobar (the two agree to better than 0.5 % for water at
368 K); above it the saturated liquid follows the pressure of a heated closed
bed, and the window is the one of the density ancillary. The accessors ignore p.
A component whose window is narrower than MIN_WINDOW, or for which CoolProp
has no liquid transport model, has no row.

The coefficients (6 significant digits) and the recorded fit errors are rounded to a fixed number of digits
(errors below 1e-9 are recorded as 1e-9) so that the output
does not depend on the platform. The maximum relative error of each fit
(the fitted value against CoolProp, on a grid of the window) is written next
to each row, and the largest per property in the header comment.

Requirements (not in a shared requirements file): CoolProp==6.7.0, numpy.

Usage:
    python scripts/gen_liquid_properties.py                # write the header
    python scripts/gen_liquid_properties.py --check        # fail if the committed header differs (numbers: rel. 1e-5)
    python scripts/gen_liquid_properties.py --fluids DIR   # local CoolProp dev/fluids directory
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gen_component_properties as gcp  # noqa: E402  (pinned fluid files, num(), cstr())

ROOT = gcp.ROOT
OUT = ROOT / "core/include/adsim/objects/liquid_properties.gen.h"

T_LO_MIN = 200.0  # [K]
T_HI_MAX = 600.0  # [K]
T_C_FRACTION = 0.9
MIN_WINDOW = 20.0  # [K]
GRID = 241  # points of the error grid and of the fits
CP_DEG, BETA_DEG, ALPHA_DEG, K_DEG = 4, 6, 12, 2
ALPHA_FLOOR = 0.02  # alpha_P is fitted and scored where it is at least this fraction of its maximum
LAWSON_ITERATIONS = 60
SIG_POLY = 6  # significant digits of the polynomial coefficients (rounding 5e-7 is far below the fit errors, >= 9e-5; far above the ~1e-10 BLAS round-off)
SIG_VOGEL = 8  # of the Vogel A, B (C is 6)
SIG_VOGEL_C = 6
SIG_ERR = 3  # of the recorded fit errors
ERR_FLOOR = 1e-9  # smaller errors are recorded as this value


REL_TOL = 1e-5  # --check: numbers agree to this relative tolerance (the last printed digit flips between runners)
ABS_TOL = 1e-12  # --check: floor for values near zero
_NUMBER = re.compile(r"(?<![\w.])([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)(?![\w])")


def compare_headers(old: str, new: str, rel_tol: float = REL_TOL, abs_tol: float = ABS_TOL) -> list[str]:
    """Compare two generated headers; return one message per difference (empty: they agree).

    Both texts are split into numeric and non-numeric tokens. The non-numeric text
    must be identical (so any added or removed fluid, coefficient or comment word
    is a difference). Each number must agree within rel_tol (relative to the larger
    magnitude) or abs_tol (absolute)."""
    a_lines, b_lines = old.splitlines(), new.splitlines()
    problems: list[str] = []
    if len(a_lines) != len(b_lines):
        problems.append(f"line count: committed {len(a_lines)}, generated {len(b_lines)}")
    for i, (a, b) in enumerate(zip(a_lines, b_lines), 1):
        ta, tb = _NUMBER.split(a), _NUMBER.split(b)  # even index: text, odd index: number
        if len(ta) != len(tb) or ta[0::2] != tb[0::2]:
            problems.append(f"line {i}: structure differs\n  committed: {a}\n  generated: {b}")
            continue
        for x, y in zip(ta[1::2], tb[1::2]):
            fx, fy = float(x), float(y)
            if abs(fx - fy) > max(abs_tol, rel_tol * max(abs(fx), abs(fy))):
                problems.append(f"line {i}: {x} vs {y} (outside rel {rel_tol:g}, abs {abs_tol:g})\n  committed: {a}")
    return problems


def sig(x: float, digits: int) -> float:
    return float(f"{x:.{digits - 1}e}")


def import_numpy_coolprop():
    try:
        import numpy as np
        import CoolProp
        from CoolProp.CoolProp import PropsSI
    except ImportError as e:
        sys.exit(f"{e}: this generator needs numpy and CoolProp=={gcp.COOLPROP_VERSION} (pip install CoolProp=={gcp.COOLPROP_VERSION} numpy)")
    if CoolProp.__version__ != gcp.COOLPROP_VERSION:
        sys.exit(f"CoolProp {CoolProp.__version__} is installed; the data are pinned to {gcp.COOLPROP_VERSION}")
    return np, PropsSI


def rho_ancillary(a: dict, T: float) -> float:
    """CoolProp's evaluation of an rhoLnoexp ancillary [mol/m3]."""
    theta = 1.0 - T / a["T_r"]
    return a["reducing_value"] * (1.0 + sum(n * theta ** t for n, t in zip(a["n"], a["t"])))


def horner(c, x):
    v = 0.0
    for k in reversed(c):
        v = v * x + k
    return v


def fit_poly(np, x, y, deg):
    """Polynomial that nearly minimises the maximum relative error (Lawson's
    iteratively reweighted least squares, a fixed number of iterations)."""
    w = 1.0 / y
    for _ in range(LAWSON_ITERATIONS):
        c = np.polyfit(x, y, deg, w=w)
        w = w * (np.abs(np.polyval(c, x) / y - 1.0) + 1e-12)
        w = w / w.max()
    c = c[::-1]  # rising powers
    return [sig(float(v), SIG_POLY) for v in c]


def fit_logpoly(np, x, y, deg, mask):
    """Coefficients (rising powers) of p(x) with exp(p) ~ y on the points of
    `mask`: Lawson's algorithm on ln y, so the maximum relative error is
    nearly minimal. The polynomial is also defined outside the mask."""
    ly = np.log(y[mask])
    w = np.ones_like(ly)
    for _ in range(LAWSON_ITERATIONS):
        c = np.polyfit(x[mask], ly, deg, w=w)
        w = w * (np.abs(np.polyval(c, x[mask]) - ly) + 1e-12)
        w = w / w.max()
    return [sig(float(v), SIG_POLY) for v in c[::-1]]


def vogel_fit(np, T, mu):
    """ln mu = A + B / (T - C): C by a fixed-step golden-section search, A and B linear."""
    ly = np.log(mu)

    def solve(C):
        X = np.column_stack([np.ones_like(T), 1.0 / (T - C)])
        coef, *_ = np.linalg.lstsq(X, ly, rcond=None)
        return coef, float(np.sum((X @ coef - ly) ** 2))

    lo, hi = 0.0, float(T.min()) - 5.0
    g = (5 ** 0.5 - 1) / 2
    a, b = hi - g * (hi - lo), lo + g * (hi - lo)
    fa, fb = solve(a)[1], solve(b)[1]
    for _ in range(80):
        if fa < fb:
            hi, b, fb = b, a, fa
            a = hi - g * (hi - lo)
            fa = solve(a)[1]
        else:
            lo, a, fa = a, b, fb
            b = lo + g * (hi - lo)
            fb = solve(b)[1]
    C = sig(0.5 * (lo + hi), SIG_VOGEL_C)
    if C < 1e-6:
        C = 0.0  # the search ended at its lower limit; a value near 1e-13 is round-off
    (A, B), _ = solve(C)
    return sig(float(A), SIG_VOGEL), sig(float(B), SIG_VOGEL), C


def component_row(np, PropsSI, name: str, path: Path):
    d = json.loads(path.read_text(encoding="utf-8"))
    anc = d["ANCILLARIES"]
    if "pS" not in anc and "pV" not in anc:
        return None
    rho = anc.get("rhoL")
    if rho is None:
        return None
    if rho["type"] != "rhoLnoexp" or rho["using_tau_r"] or len(rho["n"]) > gcp.MAX_TERMS:
        sys.exit(f"{path.name}: rhoL ancillary of type {rho['type']} is not handled")
    Tc = d["STATES"]["critical"]["T"]
    Tt = d["EOS"][0]["STATES"]["sat_min_liquid"]["T"]
    lo, hi = max(Tt, T_LO_MIN), min(T_C_FRACTION * Tc, T_HI_MAX)
    if hi - lo < MIN_WINDOW:
        return None
    cp_name = d["INFO"]["NAME"]
    T = np.linspace(lo, hi, GRID)
    x = 2.0 * (T - lo) / (hi - lo) - 1.0
    try:
        def prop(key):
            return np.array([PropsSI(key, "T", float(t), "Q", 0, cp_name) for t in T])
        cp, beta, mu, k, rho_eos = prop("Cpmolar"), prop("isothermal_compressibility"), prop("V"), prop("L"), prop("Dmolar")
        alpha = prop("isobaric_expansion_coefficient")  # negative below 277 K for water
    except ValueError:
        return None  # CoolProp has no model for this liquid property
    if not all(np.all(np.isfinite(v)) and np.all(v > 0) for v in (cp, beta, mu, k)):
        return None
    if not (np.all(np.isfinite(alpha)) and alpha.max() > 0):
        return None
    amask = alpha >= ALPHA_FLOOR * alpha.max()
    ccp, ck = fit_poly(np, x, cp, CP_DEG), fit_poly(np, x, k, K_DEG)
    cbeta = fit_logpoly(np, x, beta, BETA_DEG, np.ones_like(amask))
    calpha = fit_logpoly(np, x, alpha, ALPHA_DEG, amask)
    A, B, C = vogel_fit(np, T, mu)

    def err(fit, ref):
        # Rounded to SIG_ERR digits and floored at ERR_FLOOR: an error far below the
        # floor (e.g. the ancillary against the EOS) is round-off noise that differs
        # between BLAS/CPU paths.
        return sig(max(float(np.max(np.abs(fit / ref - 1.0))), ERR_FLOOR), SIG_ERR)

    rho_anc = np.array([rho_ancillary(rho, float(t)) for t in T])
    errs = [
        err(rho_anc, rho_eos),
        err(np.array([horner(ccp, v) for v in x]), cp),
        err(np.exp(np.array([horner(cbeta, v) for v in x])), beta),
        err(np.exp(A + B / (T - C)), mu),
        err(np.array([horner(ck, v) for v in x]), k),
        err(np.exp(np.array([horner(calpha, v) for v in x]))[amask], alpha[amask]),
    ]
    T_alpha = float(T[amask][0])
    n, t = rho["n"], rho["t"]
    pad = [0.0] * (gcp.MAX_TERMS - len(n))
    num, cstr = gcp.num, gcp.cstr

    def arr(v):
        return "{{" + ", ".join(num(c) for c in v) + "}}"

    text = (
        f"    // {path.name}, ANCILLARIES.rhoL; max rel. error rho {errs[0]:.2e}, Cp {errs[1]:.2e}, "
        f"beta {errs[2]:.2e}, mu {errs[3]:.2e}, k {errs[4]:.2e}, alpha {errs[5]:.2e} (T >= {T_alpha:.1f} K)\n"
        f"    {{{cstr(name)}, {num(lo)}, {num(hi)},\n"
        f"     {{{len(n)}, {arr(n + pad)}, {arr(t + pad)}, {num(rho['T_r'])}, {num(rho['reducing_value'])}}},\n"
        f"     {arr(ccp)}, {arr(cbeta)}, {arr(calpha)}, {arr(ck)},\n"
        f"     {{{num(A)}, {num(B)}, {num(C)}}},\n"
        f"     {arr(errs)}}},"
    )
    return text, errs


def generate(fluids: Path | None) -> str:
    np, PropsSI = import_numpy_coolprop()
    names = gcp.component_names()
    files = gcp.fluid_files(fluids, names)
    rows, errs, skipped = [], [], []
    for n in names:
        r = component_row(np, PropsSI, n, files[n])
        if r is None:
            skipped.append(n)
        else:
            rows.append(r[0])
            errs.append(r[1])
    worst = [max(e[i] for e in errs) for i in range(6)]
    body = "\n".join(rows)
    return f"""/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// GENERATED by scripts/gen_liquid_properties.py. Do not edit.
#pragma once

#include <array>
#include <cstddef>
#include <string_view>

// ---------------------------------------------------------------------------
// Saturated-liquid property data of the components of component_properties.h
// that have a saturation curve and a liquid window of at least {MIN_WINDOW:g} K.
// The functions that use the data are in liquid_properties.h.
//
// Source: the CoolProp {gcp.COOLPROP_VERSION} fluid files at commit {gcp.COOLPROP_COMMIT[:12]} (pinned by
// SHA-256 in gen_component_properties.py) for the density ancillary; CoolProp
// {gcp.COOLPROP_VERSION} (Python, Q = 0) for the fits. CoolProp is a development-time source only.
//   window [T_lo, T_hi] = [max(T_triple, {T_LO_MIN:g} K), min({T_C_FRACTION} T_c, {T_HI_MAX:g} K)]
//   x = 2 (T - T_lo) / (T_hi - T_lo) - 1
//   rho    rhoL ancillary [mol/m3]: rho = reducing_value (1 + sum n_i theta^t_i), theta = 1 - T / T_r
//   Cp,L   [J/(mol K)]  degree {CP_DEG} polynomial in x (rising powers)
//   beta_T [1/Pa]       exp of a degree {BETA_DEG} polynomial in x (ln beta_T fitted)
//   alpha_P [1/K]       exp of a degree {ALPHA_DEG} polynomial in x (ln alpha_P fitted to CoolProp's
//                       isobaric_expansion_coefficient, where alpha_P >= {ALPHA_FLOOR:.0%} of its maximum)
//   k      [W/(m K)]    degree {K_DEG} polynomial in x
//   mu     [Pa s]       ln mu = A + B / (T - C)
// Maximum relative error of the fits against CoolProp on a {GRID}-point grid of
// the window, the largest over all rows (each row has its own in the comment
// above it, and in max_rel_error: rho, Cp, beta, mu, k, alpha):
//   rho {worst[0]:.2e}   Cp {worst[1]:.2e}   beta {worst[2]:.2e}   mu {worst[3]:.2e}   k {worst[4]:.2e}   alpha {worst[5]:.2e}
// The beta_T and alpha_P fits are to the saturated liquid (1 bar isobar below the normal boiling point).
// alpha_P is fitted and scored only where it is at least {ALPHA_FLOOR:.0%} of its maximum
// (water: T >= 280 K; its density maximum at 277 K makes a relative error there meaningless).
// (rho: the ancillary against CoolProp's equation of state.)
// Components without a row: {", ".join(skipped)}.
// ---------------------------------------------------------------------------

namespace adsim {{

  struct LiquidDensityAncillary {{
    std::size_t terms = 0;
    std::array<double, {gcp.MAX_TERMS}> n{{}};
    std::array<double, {gcp.MAX_TERMS}> t{{}};
    double T_r = 0.0;             // [K]
    double reducing_value = 0.0;  // [mol/m3]
  }};

  struct LiquidProperties {{
    std::string_view name;  // engine (CoolProp) name, as in kComponentProperties
    double T_lo, T_hi;      // [K] window; the accessors clamp T to it
    LiquidDensityAncillary rho;
    std::array<double, {CP_DEG + 1}> cp;    // [J/(mol K)], in x
    std::array<double, {BETA_DEG + 1}> beta;  // ln beta_T [1/Pa], in x
    std::array<double, {ALPHA_DEG + 1}> alpha;  // ln alpha_P [1/K], in x
    std::array<double, {K_DEG + 1}> k;     // [W/(m K)], in x
    std::array<double, 3> vogel;   // A, B, C of ln mu = A + B / (T - C), mu in [Pa s]
    std::array<double, 6> max_rel_error;  // rho, Cp, beta, mu, k, alpha
  }};

  inline const std::array<LiquidProperties, {len(rows)}> kLiquidProperties = {{{{
{body}
  }}}};

}} // namespace adsim
"""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="fail if the committed header differs from the output")
    ap.add_argument("--fluids", type=Path, default=None, help="local CoolProp dev/fluids directory (default: download)")
    args = ap.parse_args()
    text = generate(args.fluids)
    if args.check:
        old = OUT.read_text(encoding="utf-8") if OUT.exists() else ""
        problems = compare_headers(old, text)
        if problems:
            print("\n".join(problems))
            print(f"\n{OUT.relative_to(ROOT)} is out of date ({len(problems)} difference(s)): run python scripts/gen_liquid_properties.py",
                  file=sys.stderr)
            return 1
        print(f"{OUT.relative_to(ROOT)} is up to date")
        return 0
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
