#!/usr/bin/env python3
"""Grid study of two advection schemes on the example decks: KPI error and cost.

`run` runs one deck with one scheme on a sequence of grids (factors of the
deck's own cells). On each grid it does three things:

1. *Cold run.* The deck as shipped, from its own initial conditions, to its
   own CSS rule (a deck without a rule gets the end-of-cycle state test):
   cycles, integrator counters, wall time. `--cold-max` skips it on the grids
   above a factor, or `--cold-cycles` when the coarser grid took more cycles.
2. *Refinement.* From that state (or the CSS of the coarser grid, remapped)
   to a state tolerance of 2e-7 with Newton-Krylov acceleration: the KPIs. The
   shipped tolerance of 2e-5 leaves a KPI error of up to about 1e-4 on a deck
   with a slow approach to CSS, which is as large as the scheme differences.
3. *One cycle at CSS*, three times, without acceleration: counters, median
   wall time, and how far the mole fractions leave [0, 1].

`sweep` runs `run` for the default decks and both schemes, one process per
deck and scheme. `breakthrough` compares the outlet curves of the one-cycle
decks, which have no KPIs at CSS. `report` reads the JSON files and writes
Markdown tables:

    p     = log2((f2 - f1) / (f4 - f2))       three finest grids, factor 1, 2, 4
    f*    = f4 + (f4 - f2) / (2^p - 1)        Richardson extrapolation
    error = |f - f*|

A sequence with no order in (0.5, 4) uses p = 1 for the extrapolation, and its
order is shown as a dash. The cost at equal error compares one cycle at CSS on
the grids where both schemes have the error that the better one has on the
deck's own grid (a power law between the runs). Its work is steps x cells: the
wall time of a sweep that fills all cores is only indicative. `timing` measures
the time: runs that alternate between the schemes, alone on the machine.

Needs the skarstrom package (pip install . from the repository root).

    python scripts/verification/advection_scheme_study.py sweep --out study --jobs 4
    python scripts/verification/advection_scheme_study.py report --out study
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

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
    "Ferre2026_NaYF": [0.25, 0.5, 1, 2],  # the 4x grid needs more than 8 GB
    "Arora2021_LiLSX_PVSA": [0.25, 0.5, 1, 2],
    "Fernandez2015_RFR_Dry": [0.5, 1, 2, 4],
    "Perez2019_F": [0.25, 0.5, 1, 2, 4],
}
# KPIs of the decks that track none: component -> (feed, product) endpoint IDs.
TRACK = {
    "Ferre2026_NaYF": {"CarbonDioxide": ([1, 5], [4]), "Methane": ([1, 5], [2])},
    "Vysyaraju2024_PSA_exp1": {"Helium": ([1, 2], [3])},
}
# Runs of one cycle: the error of the outlet curves against a grid 4 times as fine.
BREAKTHROUGHS = ["Casas2012_Fig4_50_50_15bar_25C", "Illustrative_DAC_Breakthrough", "Illustrative_Humid_DAC_Breakthrough",
                 "Nguyen2022_Fig4", "Nguyen2022_Fig4_100pct", "Ward2022_Q100ccm"]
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
    sim.update({"css.method": 4, "css.state_tolerance": 2e-7, "settings.acceleration_method": "newton_krylov"})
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
                rc = subprocess.run([sys.executable, __file__, "run", deck, scheme, "--out", args.out,
                                     *(["--factors", *map(str, args.factors)] if args.factors else [])],
                                    stdout=log, stderr=log, timeout=args.timeout).returncode
            except subprocess.TimeoutExpired:
                rc = "timeout"
        print(f"{deck} {scheme}: {rc}", flush=True)

    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(job, [(d, s) for d in args.decks or DECKS for s in SCHEMES]))
    return 0


def richardson(f1: float, f2: float, f4: float) -> tuple[float, float]:
    """Observed order (nan outside 0.5 to 4) and extrapolated value of three grids, each twice as fine."""
    a, b = f2 - f1, f4 - f2
    p = math.log2(a / b) if b != 0.0 and a / b > 0.0 else math.nan
    if not 0.5 < p < 4.0:
        return math.nan, f4 + b
    return p, f4 + b / (2.0**p - 1.0)


def loglog(x: float, xs: list, ys: list) -> float:
    """y at x on the piecewise power law through the points; nan outside xs. xs may fall or rise."""
    pts = [(math.log(a), math.log(b)) for a, b in zip(xs, ys) if a > 0.0 and b > 0.0]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if min(x0, x1) <= math.log(x) <= max(x0, x1) and x0 != x1:
            return math.exp(y0 + (y1 - y0) * (math.log(x) - x0) / (x1 - x0))
    return math.nan


def analyse(rows: list, kpi: str) -> dict:
    """The grid sequence of one KPI: values, observed order, limit, errors."""
    rows = [r for r in rows if kpi in r.get("refined", {}).get("kpis", {}) and r["refined"]["status"] != "failed"]
    values = [r["refined"]["kpis"][kpi] for r in rows]
    order, limit = richardson(*values[-3:]) if len(values) >= 3 else (math.nan, math.nan)
    return {"rows": rows, "factors": [r["factor"] for r in rows], "values": values, "order": order, "limit": limit,
            "errors": [abs(v - limit) for v in values],
            "residual": max((r["refined"]["state_change"] for r in rows), default=math.nan)}


def cost_ratio(a: dict, b: dict, target: float, power: int) -> float:
    """Steps x cells^power of one cycle at CSS of b over that of a, each on the grid where its error is target."""
    ca, cb = (loglog(target, x["errors"], [r["cycle"]["steps"] * r["cells"] ** power for r in x["rows"]])
              for x in (a, b))
    return cb / ca


def outlet_curves(deck: str, scheme: str, factor: float) -> tuple[dict, dict]:
    """Top-end mole fraction of each component over the last cycle, and the run's counters."""
    sim = load(deck, scheme, factor)
    result = sim.run()
    if not result.ok:
        raise RuntimeError(f"{deck} {scheme} x{factor:g}: {result.message}")
    curves = {}
    for comp in sim.components:
        s = sim.series("mole_fraction", comp, location="top", cycle=-1)
        curves[comp] = (np.asarray(s.time), np.asarray(s.values))
    return curves, result.stats


def cmd_breakthrough(args) -> int:
    print("Outlet mole fractions against the mean of the two schemes on 4 times the cells (" + " / ".join(SCHEMES) + ")\n")
    print("| Deck | RMS error (worst component) | Rise above the reference maximum | Steps | Error-test failures |")
    print("|---|---|---|---|---|")
    for deck in args.decks or BREAKTHROUGHS:
        fine = [outlet_curves(deck, s, 4)[0] for s in SCHEMES]
        rms, over, steps, fails = [], [], [], []
        for scheme in SCHEMES:
            curves, stats = outlet_curves(deck, scheme, 1)
            worst = rise = 0.0
            for comp, (t, y) in curves.items():
                grid = np.linspace(t[0], t[-1], 4000)
                ref = np.mean([np.interp(grid, *f[comp]) for f in fine], axis=0)
                worst = max(worst, float(np.sqrt(np.mean((np.interp(grid, t, y) - ref) ** 2))))
                rise = max(rise, float(y.max() - max(f[comp][1].max() for f in fine)))
            rms.append(worst), over.append(rise)
            steps.append(stats["steps"]), fails.append(stats["error_test_failures"])
        print(f"| `{deck}` | {rms[0]:.1e} / {rms[1]:.1e} | {over[0]:.0e} / {over[1]:.0e} | {steps[0]} / {steps[1]} "
              f"| {fails[0]} / {fails[1]} |", flush=True)
    return 0


def cmd_timing(args) -> int:
    print(f"The first {args.cycles} cycles on the deck's own grid, medians of {args.repeats} runs that alternate "
          "between the schemes (" + " / ".join(SCHEMES) + ")\n")
    print("| Deck | Steps | Residual evaluations | CPU time [s] | Wall time [s] | Spread of the CPU time |")
    print("|---|---|---|---|---|---|")
    logs = []
    for deck in args.decks or DECKS:
        cpu, wall, stats = {s: [] for s in SCHEMES}, {s: [] for s in SCHEMES}, {}
        for i in range(args.repeats):
            for scheme in SCHEMES if i % 2 == 0 else SCHEMES[::-1]:
                sim = load(deck, scheme, 1)
                sim.set("css.method", 0)
                t0 = time.process_time()
                result, w = timed(lambda: sim.run(cycles=args.cycles))
                cpu[scheme].append(time.process_time() - t0), wall[scheme].append(w)
                stats[scheme] = result.stats
        a, b = SCHEMES

        def cell(x, y, f):
            return f"{x:{f}} / {y:{f}} ({100.0 * (y / x - 1.0):+.0f} %)"

        medians = [statistics.median(cpu[s]) for s in SCHEMES]
        logs.append(math.log(medians[1] / medians[0]))
        spread = " / ".join(f"{100.0 * (max(cpu[s]) - min(cpu[s])) / m:.0f} %" for s, m in zip(SCHEMES, medians))
        print(f"| `{deck}` | {cell(stats[a]['steps'], stats[b]['steps'], 'd')} "
              f"| {cell(stats[a]['residual_evaluations'], stats[b]['residual_evaluations'], 'd')} "
              f"| {cell(*medians, '.2f')} | {cell(*(statistics.median(wall[s]) for s in SCHEMES), '.2f')} "
              f"| {spread} |", flush=True)
    print(f"\nGeometric mean of the CPU-time ratios: {math.exp(statistics.mean(logs)):.2f}")
    return 0


def cmd_report(args) -> int:
    num = lambda v, f=".2g": "–" if v is None or not math.isfinite(v) else format(v, f)
    pct = lambda new, old: num(100.0 * (new / old - 1.0) if old else math.nan, "+.0f")
    data = {}
    for path in Path(args.out).glob("*__*.json"):
        deck, scheme = path.stem.split("__")
        data.setdefault(deck, {})[scheme] = json.loads(path.read_text())
    accuracy = ["| Deck | KPI | Grid factor of the finest run | Order | Error at the deck's grid | Limits differ by "
                "| Steps at equal error | Steps × cells at equal error | Largest state change |",
                "|---|---|---|---|---|---|---|---|---|"]
    cost = ["| Deck | Cells | Cycles to CSS | Steps to CSS | Error-test failures | Newton failures | Steps "
            "| Wall time | Largest overshoot |", "|---|---|---|---|---|---|---|---|---|"]
    for deck in (d for d in DECKS if len(data.get(d, {})) == 2):
        runs = [data[deck][s] for s in SCHEMES]
        names = sorted({k for r in runs for row in r for k in row.get("refined", {}).get("kpis", {})})
        for kpi in (n for n in names if not args.kpi or n.split(".")[-1] in args.kpi):
            a, b = (analyse(r, kpi) for r in runs)
            if not (a["values"] and b["values"]) or 1 not in a["factors"] or 1 not in b["factors"]:
                continue
            ea, eb = (x["errors"][x["factors"].index(1)] for x in (a, b))
            scale = 1.0 if kpi.endswith(("purity", "recovery", "conversion", "temperature")) else abs(a["limit"])
            target = min(ea, eb)
            accuracy.append(f"| `{deck}` | {kpi} | {num(a['factors'][-1])} / {num(b['factors'][-1])} "
                            f"| {num(a['order'])} / {num(b['order'])} | {num(ea / scale)} / {num(eb / scale)} "
                            f"| {num(abs(a['limit'] - b['limit']) / scale)} "
                            f"| {num(cost_ratio(a, b, target, 0))} "
                            f"| {num(cost_ratio(a, b, target, 1))} "
                            f"| {num(max(a['residual'], b['residual']), '.0e')} |")
        for ra, rb in itertools.zip_longest(*runs, fillvalue={}):
            ca, cb, ya, yb = ra.get("cold", {}), rb.get("cold", {}), ra.get("cycle", {}), rb.get("cycle", {})
            pair = lambda x, y, k: f"{x.get(k, '–')} / {y.get(k, '–')}"
            over = [max(0.0, -y.get("y_min", 0.0), y.get("y_max_minus_1", 0.0)) for y in (ya, yb)]
            both = ya and yb
            cost.append(f"| `{deck}` | {(ra or rb)['cells']} | {pair(ca, cb, 'cycles')} | {pair(ca, cb, 'steps')} "
                        f"| {pair(ya, yb, 'error_test_failures')} | {pair(ya, yb, 'convergence_failures')} "
                        f"| {pair(ya, yb, 'steps')} ({pct(yb['steps'], ya['steps']) if both else '–'} %) "
                        f"| {pct(yb['wall_s'], ya['wall_s']) if both else '–'} % | {num(over[0])} / {num(over[1])} |")
    pairs = " / ".join(SCHEMES)
    print(f"KPI errors and cost at equal error ({pairs}; ratios are {SCHEMES[1]} over {SCHEMES[0]}; purity, recovery "
          "and conversion absolute, temperature in K, the others relative)\n")
    print("\n".join(accuracy))
    print(f"\nCost ({pairs}). From the failures on: one cycle at CSS\n")
    print("\n".join(cost))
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
    p.add_argument("--refine-cycles", type=int, default=400)
    p.set_defaults(func=cmd_run)
    p = sub.add_parser("sweep", help="the default decks, both schemes")
    p.add_argument("--decks", nargs="+")
    p.add_argument("--factors", nargs="+", type=float)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--timeout", type=float, default=7200, help="seconds for one deck and scheme")
    p.add_argument("--force", action="store_true", help="run again what has a result file")
    p.set_defaults(func=cmd_sweep)
    p = sub.add_parser("breakthrough", help="outlet curves of the one-cycle decks, both schemes")
    p.add_argument("--decks", nargs="+")
    p.set_defaults(func=cmd_breakthrough)
    p = sub.add_parser("timing", help="CPU time on the decks' own grids, runs that alternate between the schemes")
    p.add_argument("--decks", nargs="+")
    p.add_argument("--cycles", type=int, default=10)
    p.add_argument("--repeats", type=int, default=5)
    p.set_defaults(func=cmd_timing)
    p = sub.add_parser("report", help="Markdown tables of the result files")
    p.add_argument("--kpi", nargs="+", help="only these KPIs, for example recovery")
    p.set_defaults(func=cmd_report)
    for p in sub.choices.values():
        p.add_argument("--out", default="advection_scheme_study")
    args = ap.parse_args(argv)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
