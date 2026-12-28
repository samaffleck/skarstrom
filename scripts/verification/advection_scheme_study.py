#!/usr/bin/env python3
"""Grid study of two advection schemes on the example decks: KPI error and cost.

`run` runs one deck with one scheme on a sequence of grids (factors of the
deck's own cells). On each grid it does three things:

1. *Cold run.* The deck as shipped, from its own initial conditions, to its
   own CSS rule (a deck without a rule gets the end-of-cycle state test):
   cycles, integrator counters, wall time. `--cold-max` skips it on the grids
   above a factor, or `--cold-cycles` when the coarser grid took more cycles.
2. *Refinement.* From that state (or the CSS of the coarser grid, remapped)
   to a state tolerance of 2e-7 with Anderson acceleration: the KPIs. The
   shipped tolerance of 2e-5 leaves a KPI error of up to about 1e-4 on a deck
   with a slow approach to CSS, which is as large as the scheme differences.
3. *One cycle at CSS*, three times, without acceleration: counters, median
   wall time, and how far the mole fractions leave [0, 1].

`sweep` runs `run` for the default decks and both schemes, one process per
deck and scheme. `report` reads the JSON files and writes Markdown tables:

    p     = log2((f2 - f1) / (f4 - f2))       three finest grids, factor 1, 2, 4
    f*    = f4 + (f4 - f2) / (2^p - 1)        Richardson extrapolation
    error = |f - f*|

A sequence with no order in (0.5, 4) uses p = 1 for the extrapolation and is marked.

Needs the skarstrom package (pip install . from the repository root).

    python scripts/verification/advection_scheme_study.py sweep --out study --jobs 4
    python scripts/verification/advection_scheme_study.py report --out study
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import skarstrom as sk

SCHEMES = ["weno", "weno_scaled"]
# Deck -> grid factors. Coarse decks get more levels; the cheap ones run first.
DECKS = {
    "Illustrative_TSA_13X": [0.5, 1, 2, 4, 8],
    "Illustrative_DAC_TVSA_Degradation": [1, 2, 4, 8],
    "Haghpanah2013_Fig5Benchmark": [1, 2, 4, 8, 16],
    "WardPini2022_13X_PL003": [1, 2, 4, 8],
    "Illustrative_Humid_DAC_TVSA": [0.5, 1, 2, 4],
    "Perez2019_A": [0.25, 0.5, 1, 2, 4],
    "Nguyen2023_Exp_I": [0.25, 0.5, 1, 2, 4],
    "Nguyen2023_Exp_VI": [0.25, 0.5, 1, 2, 4],
    "Perez2019_CaseStudy_Base": [0.25, 0.5, 1, 2, 4],
    "Perez2019_CaseStudy_Base_LPP": [0.25, 0.5, 1, 2, 4],
    "Perez2019_C1": [0.25, 0.5, 1, 2, 4],
    "Perez2019_B": [0.25, 0.5, 1, 2, 4],
    "Perez2019_D1": [0.25, 0.5, 1, 2, 4],
    "Perez2019_E": [0.25, 0.5, 1, 2, 4],
    "Haghpanah2013_PL003": [0.5, 1, 2, 4],
    "Vysyaraju2024_PSA_exp1": [0.25, 0.5, 1, 2, 4],
    "Ward2024": [0.25, 0.5, 1, 2, 4],
    "Ferre2026_NaYF": [0.25, 0.5, 1, 2, 4],
    "Arora2021_LiLSX_PVSA": [0.25, 0.5, 1, 2, 4],
    "Fernandez2015_RFR_Dry": [0.5, 1, 2, 4],
    "Perez2019_F": [0.25, 0.5, 1, 2, 4],
}
# KPIs of the decks that track none: component -> (feed, product) endpoint IDs.
TRACK = {
    "Ferre2026_NaYF": {"CarbonDioxide": ([1, 5], [4]), "Methane": ([1, 5], [2])},
    "Vysyaraju2024_PSA_exp1": {"Helium": ([1, 2], [3])},
}
KPIS = ["purity", "recovery", "productivity_mass", "energy_consumption", "thermal_energy"]
COUNTERS = ["steps", "error_test_failures", "convergence_failures"]


def load(deck: str, scheme: str, factor: float) -> sk.Simulation:
    sim = sk.examples.get(deck).load()
    for layer in sim.layers:
        layer.cells = round(layer.cells * factor)
    sim.set("settings.advection_scheme", scheme)
    if sim.get("css.method") == 0:
        sim.set("css.method", 4)
    for comp, (feed, product) in TRACK.get(deck, {}).items():
        sim.kpi.track(comp, feed=feed, product=product)
    if deck == "Fernandez2015_RFR_Dry":
        sim.kpi.track_reaction("Methane")
    return sim


def kpis(sim: sk.Simulation) -> dict:
    out = {}
    for k in sim.kpis(-1):
        for name in KPIS:
            v = getattr(k, name)
            if math.isfinite(v) and v != 0.0:
                out[f"{k.component}.{name}"] = v
        for name in ("conversion", "peak_temperature"):
            v = k.as_dict().get(name)
            if k.reaction_kpis and v is not None and math.isfinite(v):
                out[name] = v
    return out


def summary(result, wall: float) -> dict:
    return {"status": result.status, "message": result.message, "wall_s": wall,
            **{c: result.stats[c] for c in COUNTERS}, "warnings": [w.code for w in result.warnings]}


def timed(call):
    t0 = time.perf_counter()
    result = call()
    return result, time.perf_counter() - t0


def run_level(deck, scheme, factor, start, cold, max_cycles, refine_cycles) -> tuple[dict, object]:
    sim = load(deck, scheme, factor)
    row = {"deck": deck, "scheme": scheme, "factor": factor, "cells": sum(l.cells for l in sim.layers)}
    if cold or start is None:
        result, wall = timed(lambda: sim.run(cycles=max_cycles))
        row["cold"] = {**summary(result, wall), "cycles": len(sim.css_history()), "kpis": kpis(sim)}
        if not result.ok:
            return row, None
        start = sim.final_state()

    sim = load(deck, scheme, factor)
    sim.update({"css.method": 4, "css.state_tolerance": 2e-7, "settings.acceleration_method": "anderson"})
    result, wall = timed(lambda: sim.run(cycles=refine_cycles, initial_state=start))
    last = sim.css_history()[-1] if sim.css_history() else None
    row["refined"] = {**summary(result, wall), "cycles": len(sim.css_history()), "kpis": kpis(sim),
                      "state_change": last.state_change if last else math.nan,
                      "distance": last.distance if last else math.nan}
    if not result.ok:
        return row, None
    state = sim.final_state()

    sim = load(deck, scheme, factor)
    walls = []
    for _ in range(3):
        result, wall = timed(lambda: sim.run_cycle(state))
        if not result.ok:
            break
        walls.append(wall)
    row["cycle"] = summary(result, statistics.median(walls) if walls else math.nan)
    if walls:
        low, high = math.inf, -math.inf
        for comp in sim.components:
            for step in range(len(sim.steps)):
                y = sim.profile("mole_fraction", comp, cycle=-1, step=step).values
                low, high = min(low, float(y.min())), max(high, float(y.max()))
        row["cycle"].update(y_min=low, y_max_minus_1=high - 1.0)
    return row, state


def cmd_run(args) -> int:
    path = Path(args.out) / f"{args.deck}__{args.scheme}.json"
    rows, state, cycles = [], None, 0
    for factor in args.factors or DECKS[args.deck]:
        cold = factor <= args.cold_max and cycles <= args.cold_cycles
        row, state = run_level(args.deck, args.scheme, factor, state, cold, args.max_cycles, args.refine_cycles)
        cycles = row.get("cold", {}).get("cycles", cycles)
        rows.append(row)
        path.write_text(json.dumps(rows, indent=1))
        print(json.dumps(row), flush=True)
    return 0


def cmd_sweep(args) -> int:
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    def job(case):
        deck, scheme = case
        if (out / f"{deck}__{scheme}.json").exists() and not args.force:
            return
        with open(out / f"{deck}__{scheme}.log", "w") as log:
            try:
                rc = subprocess.run([sys.executable, __file__, "run", deck, scheme, "--out", args.out],
                                    stdout=log, stderr=log, timeout=args.timeout).returncode
            except subprocess.TimeoutExpired:
                rc = "timeout"
        print(f"{deck} {scheme}: {rc}", flush=True)

    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(job, [(d, s) for d in args.decks or DECKS for s in SCHEMES]))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("run", help="one deck with one scheme")
    p.add_argument("deck")
    p.add_argument("scheme", choices=["upwind", "weno", "van_leer", "weno_scaled"])
    p.add_argument("--factors", nargs="+", type=float, help="grids as factors of the deck's cells, coarse to fine")
    p.add_argument("--cold-max", type=float, default=2, help="largest factor with a cold run")
    p.add_argument("--cold-cycles", type=int, default=150, help="no cold run after a grid that took more cycles")
    p.add_argument("--max-cycles", type=int, default=3000)
    p.add_argument("--refine-cycles", type=int, default=60)
    p.set_defaults(func=cmd_run)
    p = sub.add_parser("sweep", help="the default decks, both schemes")
    p.add_argument("--decks", nargs="+")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--timeout", type=float, default=7200, help="seconds for one deck and scheme")
    p.add_argument("--force", action="store_true", help="run again what has a result file")
    p.set_defaults(func=cmd_sweep)
    for p in sub.choices.values():
        p.add_argument("--out", default="advection_scheme_study")
    args = ap.parse_args(argv)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
