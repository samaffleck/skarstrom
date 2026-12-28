#!/usr/bin/env python3
"""Compare the files of bench_css_sweep: one variant against another.

    css_sweep_report.py DIR [DIR ...] --variant g1.2 --variant g1.5
                        [--base plain] [--markdown]

Each DIR holds one run of each (deck, variant). With more than one DIR, the wall
time is the median. The counters and results are the same in each DIR, and the
script stops if they are not.

Columns for each variant (differences are from the base variant):
  cycles   cycles run ('*': the CSS rule did not stop the run)
  steps, etf, ncf, wall   change of the IDA steps, error-test failures, Newton
           failures and median wall time
  KPI      largest change of a KPI at the last cycle of each run: absolute for
           purity and recovery, relative for the others
  KPI@n    the same at the last cycle that both runs have
  state    largest difference of a differential unknown at the end of the run,
           relative to the largest value of its field
  moles    largest difference of the moles of a component through an endpoint in
           the last cycle, relative to the largest such value of the deck
"""
import argparse
import json
import math
import statistics
import sys
from pathlib import Path

ABSOLUTE = ("purity", "recovery")
RELATIVE = ("productivity_mass", "productivity_volume", "electrical_energy", "thermal_energy", "cooling_duty", "production_rate")
COUNTERS = ("cycles_run", "steps", "error_test_failures", "newton_failures", "retries")
SMALLEST_FIELD = 1e-6


def load(directories):
    runs = {}
    for directory in directories:
        for path in sorted(Path(directory).glob("*.json")):
            run = json.loads(path.read_text())
            key = (run["deck"], run["variant"])
            if key in runs:
                first = runs[key]
                if any(first[c] != run[c] for c in COUNTERS):
                    sys.exit(f"{path}: the counters are not those of the first run")
                first["walls"].append(run["wall_s"])
            else:
                run["walls"] = [run["wall_s"]]
                runs[key] = run
    return runs


def kpi_change(a, b, common_cycle):
    """(largest change, its KPI) of run b from run a."""
    def last(run, cycle):
        return {k["component"]: k for k in run["kpis"] if k["cycle"] == cycle}
    n = min(a["cycles_run"], b["cycles_run"]) - 1
    ka = last(a, n if common_cycle else a["cycles_run"] - 1)
    kb = last(b, n if common_cycle else b["cycles_run"] - 1)
    worst, where = math.nan, ""
    for component in ka.keys() & kb.keys():
        for name in ABSOLUTE + RELATIVE:
            x, y = ka[component][name], kb[component][name]
            if x is None or y is None:
                continue
            change = abs(y - x)
            if name in RELATIVE:
                if abs(x) < 1e-12:
                    continue
                change /= abs(x)
            if not change <= worst:
                worst, where = change, f"{component} {name}"
    return worst, where


def state_change(a, b):
    worst, where = math.nan, ""
    for fa, fb in zip(a.get("fields", []), b.get("fields", [])):
        scale = max((abs(v) for v in fa["values"]), default=0.0)
        if scale <= SMALLEST_FIELD or len(fa["values"]) != len(fb["values"]):
            continue
        change = max(abs(x - y) for x, y in zip(fa["values"], fb["values"])) / scale
        if not change <= worst:
            worst, where = change, fa["name"]
    return worst, where


def moles_change(a, b):
    sb = {s["endpoint"]: s for s in b.get("streams", [])}
    scale = max((abs(v) for s in a.get("streams", []) for v in s["components"].values()), default=0.0)
    changes = [abs(v - sb[s["endpoint"]]["components"][c]) / scale
               for s in a.get("streams", []) if s["endpoint"] in sb and scale > 0
               for c, v in s["components"].items()]
    return max(changes, default=math.nan)


def compare(a, b):
    kpi, kpi_name = kpi_change(a, b, False)
    state, field = state_change(a, b)
    return {"kpi": kpi, "kpi_name": kpi_name, "kpi_common": kpi_change(a, b, True)[0], "state": state, "field": field,
            "moles": moles_change(a, b), "steps": b["steps"] / a["steps"] - 1,
            "wall": statistics.median(b["walls"]) / statistics.median(a["walls"]) - 1}


def sci(x):
    return "-" if math.isnan(x) else f"{x:.0e}"


def cycles(run):
    ok = run["status"] in ("completed", "reached_css")
    return f"{run['cycles_run']}{'' if run['css_reached'] else '*'}{'' if ok else ' FAILED'}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directories", nargs="+")
    parser.add_argument("--base", default="plain")
    parser.add_argument("--variant", action="append", required=True)
    parser.add_argument("--markdown", action="store_true")
    args = parser.parse_args()
    runs = load(args.directories)
    decks = sorted({deck for deck, _ in runs})
    for variant in args.variant:
        rows = [("deck", "cycles", "steps", "", "etf", "ncf", "wall", "", "KPI", "KPI@n", "state", "moles", "largest KPI, field")]
        total = {"steps": [0, 0], "error_test_failures": [0, 0], "newton_failures": [0, 0], "wall": [0.0, 0.0]}
        for deck in decks:
            a, b = runs.get((deck, args.base)), runs.get((deck, variant))
            if not a or not b:
                rows.append((deck, "not run") + ("",) * 11)
                continue
            c = compare(a, b)
            for name in ("steps", "error_test_failures", "newton_failures"):
                total[name][0] += a[name]
                total[name][1] += b[name]
            total["wall"][0] += statistics.median(a["walls"])
            total["wall"][1] += statistics.median(b["walls"])
            rows.append((deck, f"{cycles(a)} -> {cycles(b)}", f"{a['steps']:,}", f"{100 * c['steps']:+.0f} %",
                         f"{a['error_test_failures']} -> {b['error_test_failures']}",
                         f"{a['newton_failures']} -> {b['newton_failures']}", f"{statistics.median(a['walls']):.1f} s",
                         f"{100 * c['wall']:+.0f} %", sci(c["kpi"]), sci(c["kpi_common"]), sci(c["state"]),
                         sci(c["moles"]), f"{c['kpi_name']}, {c['field']}"))
        t = total
        rows.append(("total", "", f"{t['steps'][0]:,}", f"{100 * (t['steps'][1] / max(1, t['steps'][0]) - 1):+.1f} %",
                     f"{t['error_test_failures'][0]} -> {t['error_test_failures'][1]}",
                     f"{t['newton_failures'][0]} -> {t['newton_failures'][1]}", f"{t['wall'][0]:.0f} s",
                     f"{100 * (t['wall'][1] / max(1e-9, t['wall'][0]) - 1):+.1f} %", "", "", "", "", ""))
        print(f"\n{variant} against {args.base}")
        if args.markdown:
            for i, row in enumerate(rows):
                print("| " + " | ".join(row) + " |")
                if i == 0:
                    print("|" + "---|" * len(row))
        else:
            widths = [max(len(row[i]) for row in rows) for i in range(len(rows[0]))]
            for row in rows:
                print("  ".join(v.ljust(w) for v, w in zip(row, widths)).rstrip())


if __name__ == "__main__":
    main()
