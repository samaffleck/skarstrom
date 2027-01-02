"""The ``skarstrom`` command-line tool.

    skarstrom run deck.json [--cycles N] [--set PATH=VALUE ...] [--csv DIR] [--json] [--degradation]
    skarstrom params deck.json [--all] [--search TEXT] [--json]
    skarstrom sensitivity deck.json [--input PATH=SPEC ...] [--output COMPONENT.KPI ...] [--method both]
    skarstrom calibrate deck.json --param PATH[:LO:HI[:log]] ... [--dataset NAME[:WEIGHT] ...] [--case OTHER.json ...]
    skarstrom lifetime deck.json [--replacement RULE] [--set PATH=VALUE ...] [--out life.json] [--json]
    skarstrom examples [list] [--json]
    skarstrom examples run NAME [run options]
    skarstrom examples path NAME
    skarstrom examples copy NAME [DEST]
    skarstrom --version
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import sys
from typing import Dict, List, Optional, Sequence, Tuple

from . import Simulation, __version__, examples, manifests
from . import calibration as cal
from . import optimisation as opt
from . import sensitivity as sa
from .model import DegradationResult, _degradation
from ._core import CSS_DISTANCE_WARNING_RATIO


def _num(x):
    """A float for JSON: None for nan or inf."""
    return None if isinstance(x, float) and not math.isfinite(x) else x


def _css_entry(c) -> dict:
    """One cycle's CSS check for the --json summary (undefined numbers are null)."""
    return {"cycle": c.cycle, "converged": c.converged, "error": c.error, "tolerance": c.tolerance,
            "method": c.method, "state_change": _num(c.state_change), "state_tolerance": c.state_tolerance,
            "balance_error": _num(c.balance_error),
            "distance_estimated": c.distance_estimated, "convergence_rate": _num(c.convergence_rate),
            "distance": _num(c.distance), "distance_ratio": _num(c.distance_ratio),
            "distance_note": c.distance_note}


def _health_entry(w) -> dict:
    """One run-health warning for the --json summary."""
    return {"code": w.code, "value": _num(w.value), "threshold": w.threshold,
            "cycle": w.cycle, "step": w.step, "step_name": w.step_name, "component": w.component,
            "suspects": list(w.suspects), "hint": w.hint, "message": w.message}


def _css_distance_text(c) -> str:
    """The remaining-distance diagnostic of one CSS check, in words."""
    if not c.distance_estimated:
        return f"estimated distance to CSS: not estimated ({c.distance_note})"
    ratio = f"{c.distance_ratio:.3g} x state tolerance, " if math.isfinite(c.distance_ratio) else ""
    return f"estimated distance to CSS: {c.distance:.3e} ({ratio}convergence rate {c.convergence_rate:.3g})"


def _fmt(x) -> str:
    if isinstance(x, (bool, str)):
        return str(x).lower() if isinstance(x, bool) else x
    if isinstance(x, float) and math.isnan(x):
        return "n/a"
    if isinstance(x, int) or x == 0:
        return str(x)
    if 1e-3 <= abs(x) < 1e5:
        return f"{x:.6g}"
    return f"{x:.4e}"


def _resolve_deck(path: str) -> str:
    if os.path.isfile(path):
        return path
    try:
        return examples.get(path).path
    except KeyError:
        pass
    raise SystemExit(f"skarstrom: no such deck: {path} (not a file, nor a bundled example; see 'skarstrom examples')")


def _split_assignment(sim: Simulation, text: str) -> Tuple[str, str]:
    """Split PATH=VALUE at the first '=' whose left side names a parameter.

    Paths may contain '=' (display names such as "Q=100"), so the split point
    is found by asking the deck which prefix is a parameter.
    """
    positions = [i for i, c in enumerate(text) if c == "="]
    if not positions:
        raise SystemExit(f"skarstrom: --set expects PATH=VALUE, got {text!r}")
    for i in positions:
        path = text[:i].strip()
        try:
            sim.get_text(path)
        except (KeyError, ValueError, RuntimeError):
            continue
        return path, text[i + 1 :].strip()
    raise SystemExit(
        f"skarstrom: unknown parameter in {text!r}; list them with 'skarstrom params DECK'"
    )


def _apply_sets(sim: Simulation, assignments: Sequence[str]) -> None:
    for a in assignments:
        path, value = _split_assignment(sim, a)
        try:
            number = float(value)
        except ValueError:
            number = None
        try:
            if number is not None:
                sim.set(path, number)
            else:
                sim.set(path, value)
        except (ValueError, RuntimeError) as e:
            raise SystemExit(f"skarstrom: cannot set {path} = {value!r}: {e}")


def _print_table(rows: List[List[str]], header: List[str], out=None) -> None:
    out = out or sys.stdout  # resolved per call, so redirected stdout is honoured
    widths = [len(h) for h in header]
    for r in rows:
        widths = [max(w, len(c)) for w, c in zip(widths, r)]
    line = "  ".join(h.ljust(w) for h, w in zip(header, widths))
    print(line, file=out)
    print("  ".join("-" * w for w in widths), file=out)
    for r in rows:
        print("  ".join(c.ljust(w) for c, w in zip(r, widths)), file=out)


# The KPIs, from the engine's KPI manifest (skarstrom.kpi_manifest()): the
# column head is the short label with the SI unit, "purity [mol/mol]". The
# table printed by `run` shows the displayed KPIs (the electrical energy, not
# its duplicate energy_consumption); kpis.csv has every per-cycle KPI in the
# engine's order, so its original columns keep their order and headers
# (scripts read them) and new KPIs are appended.
def _kpi_columns(display_only: bool, reaction: bool = False) -> List[Tuple[str, str]]:
    return [(k["key"], f"{k['short_label']} [{k['unit']}]") for k in manifests.kpi_manifest()
            if not k["per_step"] and not k["diagnostic"] and not k.get("lifetime", False)
            and k.get("reaction", False) == reaction
            and (k["display"] or not display_only)]


KPI_FIELDS = _kpi_columns(display_only=True)
KPI_CSV_FIELDS = _kpi_columns(display_only=False)
KPI_LIQUID_KEYS = ("bed_volumes_treated", "bv10", "bv50", "carbon_use_rate")
# The drying columns: in the run table and in kpis.csv only when some record has a value (water in
# the product gas), so the file of any other deck does not change.
KPI_DRYING_KEYS = ("product_water_ppmv", "product_dew_point", "product_dew_point_atm", "dew_point_mean",
                   "dew_point_mean_atm", "dew_point_max", "dew_point_max_atm")
# The plant-size columns: in the run table and in kpis.csv only when the deck sets the kpi.plant.*
# inputs, so the file of any other deck does not change.
KPI_PLANT_KEYS = ("plant_trains", "plant_trains_installed", "plant_vessel_diameter", "plant_vessels",
                  "plant_bed_volume", "plant_adsorbent_mass", "plant_inert_mass", "plant_footprint")
# The net CO2 removal columns: in the run table only when the deck sets an emission factor and some
# record has a value.
KPI_NET_KEYS = ("net_removal_efficiency", "net_removal_rate", "ncrc")
# The reaction KPIs (conversion, selectivity, yield, ...): appended to kpis.csv only when some
# record carries them (a deck with reactions and a key reactant), so other decks keep their file.
KPI_REACTION_CSV_FIELDS = _kpi_columns(display_only=False, reaction=True)


def _reaction_csv_fields(kpis) -> List[Tuple[str, str]]:
    """The reaction columns of kpis.csv: none without reaction KPIs; the space-time yield's
    unit follows the deck's basis."""
    rx = [k for k in kpis if k.reaction_kpis]
    if not rx:
        return []
    unit = next((k.space_time_yield_unit for k in rx if k.space_time_yield_unit), "")
    out = []
    for key, head in KPI_REACTION_CSV_FIELDS:
        if key == "space_time_yield" and unit:
            head = head[:head.rindex("[")] + f"[{unit}]"
        out.append((key, head))
    return out


# Appended last to kpis.csv (after the manifest and reaction columns, so no existing column moves):
# the uncounted-inflow diagnostic, as a fraction of the counted feed.
KPI_CSV_DIAGNOSTIC_FIELDS = [("uncounted_inflow_fraction", "uncounted inflow fraction [mol/mol]")]


def _emission_factors_set(sim) -> bool:
    """True when the deck sets any emission factor (emissions.*)."""
    return any(p.path.startswith("emissions.") and math.isfinite(p.value)
               for p in sim.parameters(search="emissions."))


def _print_net_removal_note(sim, final) -> None:
    """With emission factors in the deck: why the net removal of the CO2 record is undefined, and
    the boundary terms left out."""
    if not _emission_factors_set(sim):
        return
    for k in final:
        if k.component != "CarbonDioxide" or not k.valid:
            continue
        if k.emissions_missing:
            print("Net removal: undefined (unset emission factor(s): " + ", ".join(k.emissions_missing) + ")")
        if k.emissions_excluded:
            print("Net removal: excluded boundary term(s): " + ", ".join(k.emissions_excluded))


def cmd_run(args: argparse.Namespace) -> int:
    sim = Simulation.from_file(_resolve_deck(args.deck))
    _apply_sets(sim, args.set or [])
    if args.cycles is not None:
        sim.set("cycle.number_of_cycles", args.cycles)

    def progress(p):
        if not args.quiet:
            print(
                f"\r  cycle {p['cycle'] + 1}/{p['total_cycles']}  step {p['step'] + 1}/{p['total_steps']}",
                end="",
                file=sys.stderr,
                flush=True,
            )
        return True

    def on_message(level: str, text: str) -> None:
        print(f"[{level}] {text}", file=sys.stderr)

    try:
        result = sim.run(
            progress=progress,
            log_level=args.log or "low",
            on_message=on_message if args.log else None,
        )
    except KeyboardInterrupt:
        if not args.quiet:
            print("", file=sys.stderr)
        print("skarstrom: interrupted", file=sys.stderr)
        return 130
    if not args.quiet:
        print("", file=sys.stderr)

    kpis = sim.kpis() if sim.has_results else []
    step_pressures = sim.step_end_pressures() if sim.has_results else []
    css = sim.css_history() if sim.has_results else []
    warnings = [w.message for w in sim.operating_limits().warnings] if sim.has_results else []
    # Run-health warnings go to stderr even with -q (and beside --json), so a script or an agent cannot
    # miss them; the exit code and the status are unchanged. The text summary lists them on stdout.
    health = list(result.warnings)
    warnings += [w.message for w in health]
    if args.quiet or args.json:
        for w in health:
            print(f"skarstrom: run health: {w.message}", file=sys.stderr)
    last = sim.last_cycle
    # Sorbent degradation per logged cycle (--degradation; empty for a deck without mechanisms).
    degradation: List[DegradationResult] = []
    if getattr(args, "degradation", False) and sim.has_results:
        degradation = [_degradation(sim, c) for c in sim._sim.cycles]

    if args.json:
        payload = {
            "deck": args.deck,
            "status": result.status,
            "message": result.message,
            "css_reached": result.css_reached,
            "css_cycle": result.css_cycle,
            "cycles_run": result.cycles_run,
            "wall_time_s": result.wall_time_s,
            "stats": result.stats,
            "kpis": [{k: (None if isinstance(v, float) and math.isnan(v) else v) for k, v in r.as_dict().items()}
                     for r in kpis],
            "css": [_css_entry(c) for c in css],
            "step_end_pressures": [{k: (None if isinstance(v, float) and math.isnan(v) else v)
                                    for k, v in r.as_dict().items()} for r in step_pressures],
            "warnings": warnings,
            "healthy": result.healthy,
            "run_health": [_health_entry(w) for w in health],
        }
        if getattr(args, "degradation", False):
            payload["degradation"] = [d.as_dict() for d in degradation]
        print(json.dumps(payload, indent=2))
    else:
        print(f"Deck:    {args.deck}")
        print(f"Status:  {result.status} ({result.message})")
        print(f"Cycles:  {result.cycles_run} run in {result.wall_time_s:.2f} s "
              f"({result.stats['steps']} integrator steps)")
        if result.css_reached:
            print(f"CSS:     reached at cycle {result.css_cycle + 1}")
            stop = next((c for c in css if c.cycle == result.css_cycle), None)
            if stop is not None:
                print(f"         {_css_distance_text(stop)}")
                if stop.distance_estimated and stop.distance_ratio > CSS_DISTANCE_WARNING_RATIO:
                    print(f"\nWarning: the run stopped about {stop.distance_ratio:.3g} state tolerances from the "
                          f"cyclic steady state (convergence rate {stop.convergence_rate:.3g}); a smaller "
                          f"css.state_tolerance stops closer to it.")
        elif css and css[-1].method != "None":
            c = css[-1]
            min_cycles = sim.get("css.min_cycles")
            if result.cycles_run < min_cycles:
                print(f"CSS:     not reached ({c.method}; the check starts at cycle {min_cycles}, "
                      f"css.min_cycles)")
            else:
                print(f"CSS:     not reached ({c.method}: error {c.error:.3e}, tolerance {c.tolerance:.3e})")
        else:
            print("CSS:     not checked (the deck's CSS method is None)")
        if result.ok:
            print("Health:  " + ("no run-health warnings" if result.healthy else
                                 f"{len(health)} run-health warning(s): "
                                 + ", ".join(w.code for w in health)))
        final = [k for k in kpis if k.cycle == last]
        if final:
            print(f"\nKPIs at cycle {last + 1}:")
            rows = []
            # The liquid breakthrough columns are shown only when some record has a value (liquid decks).
            # The net removal columns only when the deck sets an emission factor.
            net = _emission_factors_set(sim)
            fields = [(f, h) for f, h in KPI_FIELDS
                      if (f not in KPI_LIQUID_KEYS + KPI_DRYING_KEYS + KPI_PLANT_KEYS + KPI_NET_KEYS
                          or any(math.isfinite(getattr(k, f)) for k in final))
                      and (f not in KPI_NET_KEYS or net)]
            for k in final:
                rows.append([k.component] + ([_fmt(getattr(k, f)) for f, _ in fields] if k.valid
                                             else ["(no feed/product endpoints)"] + [""] * (len(fields) - 1)))
            _print_table(rows, ["component"] + [h for _, h in fields])
            reaction = [k for k in final if k.reaction_kpis]
            if reaction:
                columns = [c for c in _reaction_csv_fields(reaction)
                           if c[0] not in ("peak_temperature_position", "peak_temperature_time")]
                print(f"\nReaction KPIs at cycle {last + 1}:")
                _print_table([[k.component] + [_fmt(getattr(k, f)) for f, _ in columns] for k in reaction],
                             ["component"] + [h for _, h in columns])
            _print_net_removal_note(sim, final)
        elif sim.has_results:
            print("\nKPIs:    none (no component is tracked in the deck's KPI configuration)")
        if getattr(args, "degradation", False):
            _print_degradation(degradation[-1] if degradation else None)
        for w in warnings:
            print(f"\n{w}")

    if args.csv:
        os.makedirs(args.csv, exist_ok=True)
        with open(os.path.join(args.csv, "kpis.csv"), "w", newline="") as f:
            w = csv.writer(f)
            dry = any(math.isfinite(getattr(k, key)) for k in kpis for key in KPI_DRYING_KEYS)
            plant = any(k.plant_kpis for k in kpis)
            columns = [c for c in KPI_CSV_FIELDS if (dry or c[0] not in KPI_DRYING_KEYS)
                       and (plant or c[0] not in KPI_PLANT_KEYS)]
            columns += _reaction_csv_fields(kpis) + KPI_CSV_DIAGNOSTIC_FIELDS
            w.writerow(["cycle", "component", "valid"] + [h for _, h in columns])
            for k in kpis:
                w.writerow([k.cycle + 1, k.component, k.valid] + [getattr(k, fld) for fld, _ in columns])
        with open(os.path.join(args.csv, "css.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["cycle", "method", "converged", "error", "tolerance", "state_change", "state_tolerance",
                        "balance_error", "convergence_rate", "distance", "distance_ratio"])
            for c in css:
                w.writerow([c.cycle + 1, c.method, c.converged, c.error, c.tolerance, c.state_change,
                            c.state_tolerance, c.balance_error, c.convergence_rate, c.distance, c.distance_ratio])
        with open(os.path.join(args.csv, "run.json"), "w") as f:
            json.dump({"status": result.status, "message": result.message, "css_reached": result.css_reached,
                       "css_cycle": result.css_cycle, "cycles_run": result.cycles_run,
                       "wall_time_s": result.wall_time_s, "stats": result.stats,
                       **({"degradation": [d.as_dict() for d in degradation]}
                          if getattr(args, "degradation", False) else {})}, f, indent=2)
        if sim.has_results:
            sim.save_logs(os.path.join(args.csv, "logs"))
        if degradation:
            _write_degradation_csv(args.csv, degradation)
        if not args.json:
            extra = " degradation.csv, degradation_cells.csv," if degradation else ""
            print(f"\nWrote kpis.csv, css.csv, run.json,{extra} and logs/ to {args.csv}")

    return 0 if result.ok else 1


def _print_degradation(d: Optional[DegradationResult]) -> None:
    """The text summary of --degradation: per target the cycle's bed-mean activity loss, its split by
    step and by mechanism, and the peak logged rate."""
    if d is None or not d:
        print("\nDegradation: none (no adsorbent in the bed has degradation mechanisms)")
        return

    def fmt(v):
        return "n/a" if v is None else _fmt(v)

    print(f"\nDegradation at cycle {d.cycle + 1} (activity lost, solid-mass-weighted bed mean):")
    for t in d.as_dict()["targets"]:
        peak = t["peak"]
        print(f"  {t['adsorbent']} / {t['target']}: {fmt(t['mean_loss'])} per cycle"
              + ("" if t["valid"] else " (incomplete: a step has no integrals)"))
        if peak["rate"] is not None:
            print(f"    peak rate {fmt(peak['rate'])} 1/s in cell {peak['cell']}, step "
                  f"'{peak['step_name']}', t = {fmt(peak['time'])} s from the cycle start")
        mean = t["mean_loss"] or 0.0
        rows = [[s["step_name"], fmt(s["mean_loss"]),
                 fmt(100.0 * s["mean_loss"] / mean) if mean and s["mean_loss"] is not None else "-"]
                for s in t["by_step"]]
        _print_table(rows, ["step", "loss", "share %"])
        if len(t["by_mechanism"]) > 1:
            _print_table([[k, fmt(v)] for k, v in t["by_mechanism"].items()], ["mechanism", "loss"])


def _write_degradation_csv(directory: str, results: List[DegradationResult]) -> None:
    """degradation.csv (per cycle, target and step, plus a 'cycle' total row) and degradation_cells.csv
    (per cycle, target, step and cell)."""
    with open(os.path.join(directory, "degradation.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cycle", "adsorbent", "target", "step", "mean_loss", "peak_rate", "peak_cell",
                    "peak_step", "peak_time"])
        for d in results:
            for t in d.targets:
                for s, v in enumerate(t["mean_loss_by_step"]):
                    w.writerow([d.cycle + 1, t["adsorbent_label"], t["target"], d._step_name(s), v, "", "", "", ""])
                w.writerow([d.cycle + 1, t["adsorbent_label"], t["target"], "cycle", t["mean_loss"], t["peak_rate"],
                            t["peak_cell"], d._step_name(t["peak_step"]), t["peak_time"]])
    with open(os.path.join(directory, "degradation_cells.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cycle", "adsorbent", "target", "step", "cell", "z", "activity", "loss"])
        for d in results:
            for t in d.targets:
                cells = [n for n, m in enumerate(t["solid_mass"]) if m > 0.0]
                for s, row in enumerate(t["loss_by_step"]):
                    for n in cells:
                        w.writerow([d.cycle + 1, t["adsorbent_label"], t["target"], d._step_name(s), n,
                                    d._cell_z(n), t["activity"][n], row[n]])


def cmd_params(args: argparse.Namespace) -> int:
    sim = Simulation.from_file(_resolve_deck(args.deck))
    params = sim.parameters(tunable_only=not args.all, search=args.search)
    if args.json:
        out = []
        for p in params:
            d = dict(p.__dict__)
            for k in ("lower", "upper", "value"):
                if isinstance(d[k], float) and math.isnan(d[k]):
                    d[k] = None
            out.append(d)
        print(json.dumps(out, indent=2))
        return 0
    rows = []
    for p in params:
        if p.kind == "string":
            value = repr(p.text)
        elif p.kind == "expression" and p.text != _fmt(p.value):
            value = f"{p.text} (= {_fmt(p.value)})"  # a formula: show both
        else:
            value = _fmt(p.value)
        b = p.bounds
        rows.append([p.path, value, p.unit, f"{_fmt(b[0])} .. {_fmt(b[1])}" if b else "", p.alias if p.alias != p.path else ""])
    _print_table(rows, ["path", "value", "unit", "bounds", "alias"])
    if not args.all:
        print(f"\n{len(rows)} tunable parameters. Use --all to include solver settings, integers and text.")
    return 0


def _parse_input(sim: Simulation, text: str) -> "sa.Input":
    """PATH=SPEC: '10%' or '+-10%' (relative, uniform), 'LO:HI' (uniform),
    'normal:MEAN:SD[:LO:HI]' or 'triangular:LO:MODE:HI'; numbers in SI units."""
    path, spec = _split_assignment(sim, text)
    s = spec.replace(" ", "")

    def num(x: str, what: str) -> Optional[float]:
        if x == "":
            return None
        try:
            return float(x)
        except ValueError:
            raise SystemExit(f"skarstrom: --input {path}: {what} {x!r} is not a number") from None

    try:
        if s.endswith("%"):
            return sa.relative(path, float(s.lstrip("±+-")[:-1]) / 100.0)
        parts = s.split(":")
        if parts[0] == "normal" and len(parts) in (3, 5):
            lo, hi = (parts[3], parts[4]) if len(parts) == 5 else ("", "")
            return sa.normal(path, num(parts[1], "mean"), num(parts[2], "sd"), num(lo, "lower"), num(hi, "upper"))
        if parts[0] == "triangular" and len(parts) == 4:
            return sa.triangular(path, num(parts[1], "lower"), num(parts[2], "mode"), num(parts[3], "upper"))
        if len(parts) == 2:
            return sa.uniform(path, num(parts[0], "lower"), num(parts[1], "upper"))
    except ValueError:
        pass
    raise SystemExit(f"skarstrom: --input {path}={spec}: expected 10%, LO:HI, normal:MEAN:SD[:LO:HI] or "
                     "triangular:LO:MODE:HI")


def cmd_sensitivity(args: argparse.Namespace) -> int:
    sim = Simulation.from_file(_resolve_deck(args.deck))
    _apply_sets(sim, args.set or [])
    settings = {}
    for t in args.setting or []:
        path, value = _split_assignment(sim, t)
        settings[path] = value
    # Options given on the command line; the rest come from the deck's saved
    # study (no --input) or the built-in defaults.
    given = {k: getattr(args, k) for k in ("seed", "trajectories", "levels", "threshold", "runs", "batch",
                                            "max_runs", "rel_tol") if getattr(args, k) is not None}
    if args.output:
        given["outputs"] = args.output
    if args.cycles is not None:
        given["cycles"] = args.cycles
    if args.no_require_css:
        given["require_css"] = False
    if args.no_warm_start:
        given["warm_start"] = False
    try:
        if args.input:
            inputs = [_parse_input(sim, t) for t in args.input]
            study = sa.Study(sim, inputs, settings=settings, workers=args.workers, **given)
        else:
            if settings:
                given["settings"] = settings
            study = sa.Study.from_deck(sim, workers=args.workers, **given)
    except (KeyError, ValueError) as e:
        raise SystemExit(f"skarstrom: {e.args[0]}") from None

    def progress(label: str):
        def report(done: int, total: int) -> None:
            if not args.quiet:
                print(f"\r  {label}: run {done}/{total}", end="", file=sys.stderr, flush=True)
        return report

    payload = {"deck": args.deck, "study": study.describe()}
    screening = propagation = None
    try:
        if args.method in ("screen", "both"):
            screening = study.screen(progress=progress("screening"))
            if not args.quiet:
                print("", file=sys.stderr)
            payload["screening"] = screening.to_dict()
        if args.method in ("propagate", "both"):
            chosen = screening.important() if screening else None
            propagation = study.propagate(inputs=chosen, progress=progress("propagation"))
            if not args.quiet:
                print("", file=sys.stderr)
            payload["propagation"] = propagation.to_dict()
    except KeyboardInterrupt:
        print("\nskarstrom: interrupted", file=sys.stderr)
        return 130

    if args.save:
        with open(args.save, "w", encoding="utf-8") as f:
            json.dump(sa._nan_to_none(payload), f, indent=1)
    if args.json:
        print(json.dumps(sa._nan_to_none(payload), indent=1))
        return 0

    print(f"Deck:    {args.deck}")
    print(f"Inputs:  {len(study.inputs)}   outputs: {', '.join(study.outputs)}")
    if screening:
        print(f"\nScreening (Morris): {screening.runs} runs, {screening.failed} did not count")
        print("mu* = typical change of the output when the input moves across its range; "
              "sigma ~ mu* means interactions or curvature\n")
        for o in screening.result["outputs"]:
            print(o["output"])
            rows = []
            for e in sorted(o["effects"], key=lambda e: -e["mu_star"] if math.isfinite(e["mu_star"]) else 0):
                ci = e["mu_star_interval"]
                rows.append([e["input"], _fmt(e["mu_star"]), f"{_fmt(ci['low'])} .. {_fmt(ci['high'])}",
                             _fmt(e["mu"]), _fmt(e["sigma"])])
            _print_table(rows, ["input", "mu*", "95% interval", "mu", "sigma"])
            print()
        if args.method == "both":
            print(f"Kept for propagation (mu* >= {study.threshold:g} x the largest): "
                  f"{', '.join(screening.important()) or 'none'}")
    if propagation:
        state = "converged" if propagation.converged else f"NOT converged at --max-runs {study.max_runs}"
        print(f"\nPropagation (Latin hypercube Monte Carlo): {propagation.runs} runs ({state}), "
              f"{propagation.failed} did not count\n")
        rows = []
        for o in propagation.result["outputs"]:
            rows.append([o["output"], _fmt(o["p50"]), f"{_fmt(o['p05'])} .. {_fmt(o['p95'])}", _fmt(o["mean"]),
                         _fmt(o["sd"]), "yes" if o["converged"] else "no", f"{o['valid']}/{o['valid'] + o['missing']}"])
        _print_table(rows, ["output", "median", "90% band (p05 .. p95)", "mean", "sd", "converged", "valid"])
        print("\nShare of each output's spread (rank regression; the shares add up to R^2):\n")
        for o in propagation.result["outputs"]:
            rows = [[s["input"], _fmt(s["share"]), _fmt(s["spearman"])]
                    for s in sorted(o["shares"], key=lambda s: -s["share"] if math.isfinite(s["share"]) else 0)]
            print(f"{o['output']}   (R^2 {_fmt(o['r2'])})")
            _print_table(rows, ["input", "share", "rank correlation"])
            print()
    for w in (screening.warnings if screening else []) + (propagation.warnings if propagation else []):
        print(f"warning: {w}", file=sys.stderr)
    if args.save:
        print(f"Wrote {args.save}")
    return 0


def _example_families() -> Dict[str, str]:
    """Example name -> the paper / study it belongs to, from the engine's example manifest."""
    try:
        return {e["name"]: e["family_key"] for e in manifests.example_manifest()}
    except (FileNotFoundError, RuntimeError):
        return {}


def _example_family(name: str, families: Dict[str, str]) -> str:
    """The deck's declared family; for a deck missing from the manifest, its AuthorYear prefix."""
    if name in families:
        return families[name]
    m = re.match(r"[A-Za-z]+\d{4}", name)
    return m.group(0) if m else name.split("_")[0]


def _example(name: str) -> "examples.Example":
    try:
        return examples.get(name)
    except KeyError as e:
        raise SystemExit(f"skarstrom: {e.args[0]}") from None


_PARAM_FLAGS = ("log", "linear", "per_case", "shared")


def _parse_param(text: str) -> "cal.Parameter":
    """PATH[:LO:HI][:log][:per_case]: bounds in SI units (or quantities such as '2 min');
    without them, the registry's suggested bounds."""
    parts = text.split(":")
    flags = []
    while len(parts) > 1 and parts[-1].strip().lower() in _PARAM_FLAGS:
        flags.append(parts.pop().strip().lower())
    lower = upper = None
    if len(parts) >= 3:
        lower, upper = parts[-2].strip(), parts[-1].strip()
        parts = parts[:-2]
    path = ":".join(parts).strip()
    if not path:
        raise SystemExit(f"skarstrom: --param expects PATH[:LO:HI[:log]], got {text!r}")
    return cal.Parameter(path, lower, upper, scale="log" if "log" in flags else "linear",
                         shared="per_case" not in flags)


def _parse_dataset(text: str) -> Tuple[str, Optional[float]]:
    """NAME[:WEIGHT]."""
    name, sep, weight = text.rpartition(":")
    if sep:
        try:
            return name, float(weight)
        except ValueError:
            pass
    return text, None


def cmd_calibrate(args: argparse.Namespace) -> int:
    decks = [args.deck] + list(args.case or [])
    datasets = [_parse_dataset(t) for t in args.dataset or []] or None
    cases = []
    for i, deck in enumerate(decks):
        sim = Simulation.from_file(_resolve_deck(deck))
        _apply_sets(sim, args.set or [])
        name = os.path.splitext(os.path.basename(deck))[0]
        if len(decks) > 1 and name in [c.name for c in cases]:
            name = f"{name} ({i + 1})"
        cases.append(cal.Case(sim, datasets, name=name, cycles=args.cycles))
    params = [_parse_param(t) for t in args.param]

    def progress(p: dict) -> None:
        if args.quiet:
            return
        if p.get("bootstrap_sample", 0) > 0:
            print(f"\r  bootstrap refit {p['bootstrap_sample']}/{args.bootstrap}: S = {p['objective']:.6g}, "
                  f"{p['simulations']} simulations", end="", file=sys.stderr, flush=True)
        else:
            print(f"\r  {p['solver']} iteration {p['iteration']}: S = {p['objective']:.6g}, "
                  f"{p['simulations']} simulations", end="", file=sys.stderr, flush=True)

    try:
        result = cal.calibrate(cases, params, method=args.method, refine=args.refine, threads=args.threads,
                               max_simulations=args.max_simulations, differences=args.differences,
                               global_evaluations=args.global_evaluations,
                               uncertainty="bootstrap" if args.bootstrap else "jacobian",
                               bootstrap_samples=args.bootstrap or 100, bootstrap_seed=args.seed,
                               interval_level=args.level, progress=progress)
    except KeyboardInterrupt:
        print("\nskarstrom: interrupted", file=sys.stderr)
        return 130
    except KeyError as e:
        raise SystemExit(f"skarstrom: {e.args[0]}") from None
    if not args.quiet:
        print("", file=sys.stderr)
    print(result.table())
    if args.json:
        result.to_json(args.json)
        print(f"Wrote {args.json}")
    if result.ok and args.out:
        outs = [args.out] if len(cases) == 1 else [
            f"{os.path.splitext(args.out)[0]}_{i + 1}{os.path.splitext(args.out)[1] or '.json'}"
            for i in range(len(cases))]
        for i, out in enumerate(outs):
            calibrated = result.calibrated(case=i)
            calibrated.save(out)
            print(f"Wrote {out}")
    return 0 if result.ok and not result.cancelled else 1


def _parse_var(sim: Simulation, text: str) -> Tuple[str, "opt.Bounds"]:
    """PATH[:LO:HI][:log], or NAME:LO:HI[:log] for a call-level variable; bounds in SI units or as
    quantities ('2 min'). Without bounds, the registry's suggested bounds."""
    parts = text.split(":")
    log = False
    while len(parts) > 1 and parts[-1].strip().lower() in ("log", "linear"):
        log = log or parts.pop().strip().lower() == "log"
    lower = upper = None
    if len(parts) >= 3:
        lower, upper = parts[-2].strip(), parts[-1].strip()
        parts = parts[:-2]
    path = ":".join(parts).strip()
    if not path:
        raise SystemExit(f"skarstrom: --var expects PATH[:LO:HI[:log]], got {text!r}")
    if lower is None:
        if opt._is_name(path):
            raise SystemExit(f"skarstrom: --var {path}: a call-level variable needs bounds (NAME:LO:HI)")
        info = sim._index().find(path)
        bounds = info.bounds if info is not None else None
        if not bounds:
            raise SystemExit(f"skarstrom: --var {path}: no suggested bounds; give PATH:LO:HI")
        lower, upper = bounds
    return path, opt.Bounds(lower, upper, "log" if log else "linear")


def _parse_objective(text: str, flag: str) -> Tuple[str, str, float]:
    """COMPONENT.KPI[:WEIGHT] (the component may be step[<ID or name>])."""
    spec, sep, weight = text.rpartition(":")
    if not sep:
        spec, weight = text, "1"
    component, dot, kpi = spec.rpartition(".")
    if not dot or not component:
        raise SystemExit(f"skarstrom: {flag} expects COMPONENT.KPI[:WEIGHT], got {text!r}")
    try:
        return component, kpi, float(weight)
    except ValueError:
        raise SystemExit(f"skarstrom: {flag} expects COMPONENT.KPI[:WEIGHT], got {text!r}") from None


def _parse_constraint(text: str, flag: str) -> Tuple[str, str, float, float]:
    """COMPONENT.KPI=TARGET[:PENALTY]."""
    spec, sep, value = text.rpartition("=")
    component, dot, kpi = spec.rpartition(".")
    target, _, penalty = value.partition(":")
    try:
        if not sep or not dot or not component:
            raise ValueError
        return component, kpi, float(target), float(penalty) if penalty else 1.0
    except ValueError:
        raise SystemExit(f"skarstrom: {flag} expects COMPONENT.KPI=TARGET[:PENALTY], got {text!r}") from None


def _parse_limit(text: str) -> "opt.Limit":
    """KIND=TARGET[:PENALTY], or healthy_css[:PENALTY]."""
    kind, sep, value = text.partition("=")
    if not sep:
        kind, _, penalty = text.partition(":")
        value = "1" + (":" + penalty if penalty else "")
    target, _, penalty = value.partition(":")
    try:
        return opt.limit(kind.strip(), float(target), float(penalty) if penalty else 1.0)
    except ValueError as e:
        raise SystemExit(f"skarstrom: --limit expects KIND=TARGET[:PENALTY] (KIND: {', '.join(opt.LIMITS)}), "
                         f"got {text!r}: {e}") from None


def _limit_measures(e: dict) -> dict:
    lim = e.get("limits") or {}
    return {k: (_num(v) if not isinstance(v, bool) and v is not None else v) for k, v in lim.items()}


def _optimisation_json(result: "opt.OptimisationResult") -> dict:
    def ev(e):
        return {"index": e["index"], "x": dict(zip(result.paths, e["x"])),
                "assigned": {p: _num(v) for p, v in zip(result.assign, e["assigned"])},
                "cost": _num(e["cost"]),
                "kpis": {c: {k: _num(v) for k, v in vals.items()} for c, vals in e["kpis"].items()},
                "status": e["status"], "message": e["message"], "accepted": e["accepted"], "warm": e["warm"],
                "distance": _num(e["distance"]), "note": e["note"], "css_reached": e["css_reached"],
                "cycles_run": e["cycles_run"], "wall_time_s": e["wall_time_s"], "feasible": e["feasible"],
                "limits": _limit_measures(e), "run_health": e["run_health"]}

    return {"x": result.x, "assigned": {p: _num(v) for p, v in result.assigned.items()},
            "cost": _num(result.cost), "search_cost": _num(result.search_cost), "best_index": result.best_index,
            "kpis": {c: {k: _num(v) for k, v in vals.items()} for c, vals in result.kpis.items()},
            "assign": result.assign, "cancelled": result.cancelled,
            "lifetime_kpis": ({k: _num(v) for k, v in result.lifetime.kpis.items()}
                              if result.lifetime is not None else None),
            "cold": ev(result.cold) if result.cold is not None else None,
            "evaluations": [ev(e) for e in result.evaluations]}


def _parse_seed_point(text: str, paths: List[str]) -> Dict[str, str]:
    """VAR=VALUE[,VAR=VALUE...]: one value per --var."""
    point: Dict[str, str] = {}
    for item in text.split(","):
        name, sep, value = item.rpartition("=")
        if not sep or not name.strip():
            raise SystemExit(f"skarstrom: --seed-point expects VAR=VALUE[,VAR=VALUE...], got {text!r}")
        point[name.strip()] = value.strip()
    return point


def _front_json(result: "opt.ParetoResult") -> dict:
    def ev(e):
        return {"index": e["index"], "x": dict(zip(result.paths, e["x"])),
                "assigned": {p: _num(v) for p, v in zip(result.assign, e["assigned"])},
                "objectives": {lab: _num(v) for lab, v in zip(result.labels, e["objectives"])},
                "violation": _num(e["violation"]),
                "kpis": {c: {k: _num(v) for k, v in vals.items()} for c, vals in e["kpis"].items()},
                "status": e["status"], "message": e["message"], "accepted": e["accepted"], "warm": e["warm"],
                "distance": _num(e["distance"]), "note": e["note"], "css_reached": e["css_reached"],
                "cycles_run": e["cycles_run"], "wall_time_s": e["wall_time_s"], "feasible": e["feasible"],
                "limits": _limit_measures(e), "run_health": e["run_health"]}

    return {"objectives": result.labels, "assign": result.assign, "cancelled": result.cancelled,
            "front": [{"index": p["index"], "x": p["x"], "assigned": {k: _num(v) for k, v in p["assigned"].items()},
                       "objectives": {k: _num(v) for k, v in p["objectives"].items()},
                       "kpis": {c: {k: _num(v) for k, v in vals.items()} for c, vals in p["kpis"].items()},
                       "cold": ev(p["cold"]) if p["cold"] is not None else None} for p in result.front],
            "evaluations": [ev(e) for e in result.evaluations]}


def _report_front(args: argparse.Namespace, sim: Simulation, front: "opt.ParetoResult") -> int:
    if not args.quiet:
        print("", file=sys.stderr)
    payload = _front_json(front)
    if args.save:
        with open(args.save, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=1)
    if args.out and front.front_indices:
        stem, ext = os.path.splitext(args.out)
        for k in range(len(front.front_indices)):
            point = sim.copy()
            front.apply(point, k)
            point.save(f"{stem}_{k + 1}{ext or '.json'}")
    if args.json:
        print(json.dumps(payload, indent=1))
    else:
        names = front.paths + list(front.assign)
        rows = []
        for p in front.front:
            rows.append([str(p["index"])] + [_fmt(v) for v in list(p["x"].values()) + list(p["assigned"].values())] +
                        [_fmt(v if v is not None else math.nan) for v in p["objectives"].values()])
        print(f"Front: {len(front.front_indices)} non-dominated points of {len(front.evaluations)} evaluations"
              + (" (cold re-runs)" if front.cold else ""))
        _print_table(rows, ["#"] + names + front.labels)
        if args.save:
            print(f"Wrote {args.save}")
        if args.out and front.front_indices:
            print(f"Wrote {len(front.front_indices)} decks {os.path.splitext(args.out)[0]}_<n>.json")
    if front.cancelled:
        return 130
    return 0 if front.front_indices else 1


def _optimise_problem(args: argparse.Namespace, sim: Simulation) -> int:
    """--problem FILE: the engine's driver over a problem JSON; prints the result JSON."""
    with open(args.problem, encoding="utf-8") as f:
        problem = f.read()
    budget = [0]

    def progress(row: dict) -> None:
        budget[0] += 1
        if not args.quiet:
            print(f"\r  evaluation {row['index'] + 1}: cost {_fmt(row['cost'] if row['cost'] is not None else math.nan)}",
                  end="", file=sys.stderr, flush=True)

    try:
        result = opt.optimise_problem(sim, problem, progress)
    except KeyboardInterrupt:
        print("\nskarstrom: interrupted", file=sys.stderr)
        return 130
    except ValueError as e:
        raise SystemExit(f"skarstrom: {e}") from None
    if not args.quiet:
        print("", file=sys.stderr)
    if args.save:
        with open(args.save, "w", encoding="utf-8") as f:
            json.dump(result, f, indent=1)
    if args.out and result.get("method") == "maxlipo" and result.get("best_index", -1) >= 0:
        optimum = sim.copy()
        for path, value in result["x"].items():
            if not opt._is_name(path):
                optimum.set(path, value)
        optimum.save(args.out)
    if args.json or not args.save:
        print(json.dumps(result, indent=1))
    if result.get("cancelled"):
        return 130
    return 0 if result.get("status") == "completed" else 1


def cmd_optimise(args: argparse.Namespace) -> int:
    sim = Simulation.from_file(_resolve_deck(args.deck))
    _apply_sets(sim, args.set or [])
    if args.problem:
        return _optimise_problem(args, sim)
    if not args.var:
        raise SystemExit("skarstrom: optimise needs --var (or --problem FILE)")
    variables = dict(_parse_var(sim, t) for t in args.var)
    objectives = [opt.maximise(*_parse_objective(t, "--maximise")) for t in args.maximise or []]
    objectives += [opt.minimise(*_parse_objective(t, "--minimise")) for t in args.minimise or []]
    constraints = [opt.at_least(*_parse_constraint(t, "--at-least")) for t in args.at_least or []]
    constraints += [opt.at_most(*_parse_constraint(t, "--at-most")) for t in args.at_most or []]
    settings = dict(_split_assignment(sim, t) for t in args.setting or [])
    assign = dict(_split_assignment(sim, t) for t in args.assign or [])

    def progress(e: dict) -> None:
        if args.quiet:
            return
        label = "cold re-run" if e["index"] < 0 else f"evaluation {e['index'] + 1}/{args.evaluations}"
        print(f"\r  {label}: cost {_fmt(e['cost'])}", end="", file=sys.stderr, flush=True)

    seeds = [_parse_seed_point(t, list(variables)) for t in args.seed_point or []] or None
    limits = [_parse_limit(t) for t in args.limit or []]
    lifetime = {"replacement": args.replacement} if args.replacement else None
    try:
        if args.front:
            front = opt.pareto(sim, variables, objectives, constraints, evaluations=args.evaluations,
                               init_samples=args.init_samples, seeds=seeds, warm_start=not args.no_warm_start,
                               rerun_cold=args.rerun_cold, require_css=args.require_css, cycles=args.cycles,
                               settings=settings, assign=assign, progress=progress, random_seed=args.random_seed,
                               lifetime=lifetime, limits=limits)
            return _report_front(args, sim, front)
        result = opt.optimise(sim, variables, objectives, constraints, evaluations=args.evaluations,
                              init_samples=args.init_samples, warm_start=not args.no_warm_start,
                              rerun_cold=not args.no_rerun_cold, require_css=args.require_css, cycles=args.cycles,
                              settings=settings, assign=assign, progress=progress, seeds=seeds, lifetime=lifetime,
                              limits=limits)
    except KeyboardInterrupt:
        print("\nskarstrom: interrupted", file=sys.stderr)
        return 130
    except KeyError as e:
        raise SystemExit(f"skarstrom: {e.args[0]}") from None
    if not args.quiet:
        print("", file=sys.stderr)
    payload = _optimisation_json(result)
    if args.save:
        with open(args.save, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=1)
    if args.out:
        optimum = sim.copy()
        result.apply(optimum)
        optimum.save(args.out)
    if args.json:
        print(json.dumps(payload, indent=1))
    else:
        names = result.paths + list(result.assign)
        rows = []
        for e in result.evaluations + ([result.cold] if result.cold is not None else []):
            values = list(e["x"]) + list(e["assigned"])
            rows.append([str(e["index"])] + [_fmt(v) for v in values] +
                        [_fmt(e["cost"]), "yes" if e["warm"] else "no", str(e["cycles_run"]), e["status"]])
        _print_table(rows, ["#"] + names + ["cost", "warm", "cycles", "status"])
        print(f"\nOptimum (evaluation {result.best_index}): cost {_fmt(result.cost)} "
              f"(search {_fmt(result.search_cost)})")
        for name, value in list(result.x.items()) + list(result.assigned.items()):
            print(f"  {name} = {_fmt(value)}")
        for component, values in result.kpis.items():
            print(f"  {component}: " + ", ".join(f"{k} {_fmt(v)}" for k, v in values.items() if math.isfinite(v)))
        if result.lifetime is not None:
            life = result.lifetime.kpis
            print("  lifetime: " + ", ".join(f"{k} {_fmt(life[k])}" for k in (
                "cost_per_kg_life", "ncrc_life", "productivity_life", "replacements",
                "mean_capacity_at_replacement") if k in life and math.isfinite(life[k])))
        for path in (args.save, args.out):
            if path:
                print(f"Wrote {path}")
    if result.cancelled:
        return 130
    return 0 if math.isfinite(result.cost) and result.cost < 1e10 else 1


def cmd_lifetime(args: argparse.Namespace) -> int:
    sim = Simulation.from_file(_resolve_deck(args.deck))
    _apply_sets(sim, args.set or [])

    def progress(p):
        if not args.quiet:
            print(f"\r  {p['t_years']:.3g} / {p['horizon_years']:.3g} years  epochs {p['epochs']}  "
                  f"CSS solves {p['css_solves']}", end="", file=sys.stderr, flush=True)
        return True

    def on_message(level: str, text: str) -> None:
        print(f"[{level}] {text}", file=sys.stderr)

    try:
        life = sim.run_lifetime(args.replacement, integrator=args.integrator, progress=progress,
                                log_level=args.log or "low", on_message=on_message if args.log else None)
    except KeyboardInterrupt:
        if not args.quiet:
            print("", file=sys.stderr)
        print("skarstrom: interrupted", file=sys.stderr)
        return 130
    if not args.quiet:
        print("", file=sys.stderr)
    for note in life.notes:
        print(f"skarstrom: lifetime: {note}", file=sys.stderr)
    if args.out:
        life.to_json(args.out)
    if args.json:
        d = life.as_dict()["lifetime"]
        summary = {k: d[k] for k in ("status", "message", "settings", "targets", "components", "kpis", "stats",
                                     "notes", "yearly", "emissions")}
        summary["replacements"] = d["replacements"]
        summary["deck"] = args.deck
        print(json.dumps(summary, indent=1))
    else:
        st = life.settings
        print(f"{args.deck}: {life.status} ({life.message})")
        print(f"  rule {st['rule']}, horizon {st['plant_life_years']:g} years, integrator {st['integrator']}")
        for k in ("productivity_life", "energy_per_kg_life", "thermal_per_kg_life", "product_kg",
                  "sorbent_used_kg", "replacements", "mean_capacity_at_replacement", "cost_per_kg_life",
                  "cost_per_kg_life_undiscounted", "net_removed_kg_life", "net_removal_efficiency_life",
                  "ncrc_life", "ncrc_life_undiscounted"):
            if k in life.kpis:
                print(f"  {k:30s} {life.kpis[k]:.6g}")
        em = life.emissions
        for c, why in em.get("reason", {}).items():
            if why:
                print(f"  net removal ({c}): undefined, {why}")
        if em.get("excluded"):
            print("  net removal: excluded boundary term(s): " + ", ".join(em["excluded"]))
        stats = life.stats
        print(f"  {len(life.epochs)} epochs, {stats['css_solves']} CSS solves ({stats['css_cycles']} cycles), "
              f"{stats['lives_simulated']} lives simulated, {stats['lives_copied']} copied, "
              f"{stats['wall_time_s']:.1f} s")
    if life.status == "cancelled":
        return 130
    return 0 if life.ok else 1


def cmd_examples(args: argparse.Namespace) -> int:
    action = getattr(args, "action", None) or "list"
    if action == "list":
        names = examples.names()
        if args.json:
            families = _example_families()
            print(json.dumps([{"name": e.name, "title": e.title, "family": _example_family(e.name, families), "path": e.path}
                              for e in examples.ALL], indent=2))
            return 0
        for name in names:
            print(name)
        if not names:
            print("skarstrom: no example decks are installed with this package", file=sys.stderr)
            return 1
        return 0
    if action == "path":
        print(_example(args.name).path)
        return 0
    if action == "copy":
        print(_example(args.name).copy_to(args.dest))
        return 0
    if action == "run":
        args.deck = args.name
        return cmd_run(args)
    raise SystemExit(f"skarstrom: unknown examples action {action!r}")


def _add_run_arguments(r: argparse.ArgumentParser) -> None:
    r.add_argument("--cycles", type=int, help="override the number of cycles")
    r.add_argument("--set", action="append", metavar="PATH=VALUE",
                   help="set a parameter before running (repeatable); VALUE may be an expression such as '5 [bar]'")
    r.add_argument("--csv", metavar="DIR", help="write kpis.csv, css.csv, run.json and the solver logs to DIR")
    r.add_argument("--json", action="store_true", help="print the run summary as JSON")
    r.add_argument("--log", choices=["low", "medium", "high"], help="print solver messages to stderr")
    r.add_argument("-q", "--quiet", action="store_true", help="no progress line")
    r.add_argument("--degradation", action="store_true",
                   help="report the sorbent activity each cycle consumed (decks with degradation mechanisms); "
                        "adds 'degradation' to --json and run.json, and degradation*.csv to --csv")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="skarstrom", description="Skarstrom PSA/TSA cycle simulator")
    ap.add_argument("--version", action="version", version=f"skarstrom {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    r = sub.add_parser("run", help="run a deck and print its KPIs and CSS status")
    r.add_argument("deck", help="deck file (or the name of a shipped example, see 'skarstrom examples')")
    _add_run_arguments(r)
    r.set_defaults(func=cmd_run)

    p = sub.add_parser("params", help="list a deck's settable parameters")
    p.add_argument("deck")
    p.add_argument("--all", action="store_true", help="include solver settings, integers and text fields")
    p.add_argument("--search", metavar="TEXT", help="only entries whose path, alias or name contains TEXT")
    p.add_argument("--json", action="store_true", help="print as JSON")
    p.set_defaults(func=cmd_params)

    s = sub.add_parser("sensitivity", help="which inputs move the KPIs (Morris screening) and their error bars "
                                           "(Monte Carlo propagation)")
    s.add_argument("deck")
    s.add_argument("--input", action="append", metavar="PATH=SPEC",
                   help="an uncertain input (repeatable): 10%% (+-10 %% of the deck's value), LO:HI (uniform), "
                        "normal:MEAN:SD[:LO:HI] or triangular:LO:MODE:HI; numbers in SI units. Without "
                        "--input, the study saved with the deck is run (the options below override it)")
    s.add_argument("--output", action="append", metavar="COMPONENT.KPI",
                   help="a KPI to watch (repeatable), e.g. CarbonDioxide.purity; default: purity, recovery, "
                        "productivity_mass and energy_consumption (the electrical energy; electrical_energy "
                        "is the same KPI) of every tracked component")
    s.add_argument("--method", choices=["screen", "propagate", "both"], default="both",
                   help="screen, propagate, or both: screen, then propagate the inputs that matter (default)")
    s.add_argument("--trajectories", type=int, help="Morris trajectories (default 10)")
    s.add_argument("--levels", type=int, help="Morris grid levels (even, default 4)")
    s.add_argument("--threshold", type=float,
                   help="with --method both, propagate inputs whose mu* reaches this fraction of the largest "
                        "(default 0.1)")
    s.add_argument("--runs", type=int, help="first Monte Carlo batch (default 100)")
    s.add_argument("--batch", type=int, help="runs added per batch until converged (default 50)")
    s.add_argument("--max-runs", type=int, help="Monte Carlo run limit (default 400)")
    s.add_argument("--rel-tol", type=float,
                   help="convergence: percentile uncertainty as a fraction of the 5-95 %% band (default 0.1)")
    s.add_argument("--setting", action="append", metavar="PATH=VALUE",
                   help="applied to every run and recorded with the study (repeatable), e.g. a tighter "
                        "css.state_tolerance")
    s.add_argument("--set", action="append", metavar="PATH=VALUE", help="change the deck before the study")
    s.add_argument("--cycles", type=int, help="override the deck's cycle limit")
    s.add_argument("--no-require-css", action="store_true",
                   help="count runs that stop at the cycle limit without reaching CSS")
    s.add_argument("--no-warm-start", action="store_true",
                   help="start every run from the deck's initial conditions (default: from the cyclic "
                        "steady state of the nearest earlier run)")
    s.add_argument("--seed", type=int, help="random seed (default 1)")
    s.add_argument("--workers", type=int, default=1, help="parallel processes (default 1)")
    s.add_argument("--save", metavar="FILE", help="write the study, every run and the results as JSON")
    s.add_argument("--json", action="store_true", help="print the study and results as JSON")
    s.add_argument("-q", "--quiet", action="store_true", help="no progress line")
    s.set_defaults(func=cmd_sensitivity)

    c = sub.add_parser("calibrate", help="fit deck parameters to the measured datasets stored in the deck(s)")
    c.add_argument("deck", help="deck file whose experimental data are bound to observables")
    c.add_argument("--param", action="append", required=True, metavar="PATH[:LO:HI[:log]]",
                   help="a parameter to estimate (repeatable): bounds in SI units or as quantities ('2 min'); "
                        "without bounds, the registry's suggested bounds. Add ':log' to search its logarithm "
                        "and ':per_case' for one value per deck (with --case)")
    c.add_argument("--dataset", action="append", metavar="NAME[:WEIGHT]",
                   help="a dataset to fit, in every deck (repeatable); default: every bound dataset")
    c.add_argument("--case", action="append", metavar="OTHER.json",
                   help="another experiment (deck) fitted at the same time (repeatable); shared parameters "
                        "take one value for all decks")
    c.add_argument("--method", choices=list(cal.METHODS), default="least_squares",
                   help="least_squares (default: fast, gives standard errors) or global (MaxLIPO search)")
    c.add_argument("--refine", action="store_true", help="with --method global, polish with least squares")
    c.add_argument("--differences", choices=list(cal.DIFFERENCES), default="forward",
                   help="finite differences for the Jacobian (central: for strongly correlated parameters)")
    c.add_argument("--global-evaluations", type=int, default=30, help="candidates of the global search (default 30)")
    c.add_argument("--threads", type=int, help="simulations run at once (default: the cores - 1)")
    c.add_argument("--max-simulations", type=int, default=500, help="run budget (default 500)")
    c.add_argument("--cycles", type=int, help="override the decks' number of cycles")
    c.add_argument("--bootstrap", type=int, metavar="N", default=0,
                   help="also estimate the uncertainty by N residual-bootstrap refits (percentile intervals); "
                        "default: Jacobian standard errors only")
    c.add_argument("--seed", type=int, default=1, help="seed of the bootstrap draws (default 1)")
    c.add_argument("--level", type=float, default=0.95, help="level of the bootstrap interval (default 0.95)")
    c.add_argument("--set", action="append", metavar="PATH=VALUE", help="change every deck before the fit")
    c.add_argument("--out", metavar="FILE", help="write the calibrated deck (FILE_<i>.json per deck with --case)")
    c.add_argument("--json", metavar="FILE", help="write the full result as JSON")
    c.add_argument("-q", "--quiet", action="store_true", help="no progress line")
    c.set_defaults(func=cmd_calibrate)

    o = sub.add_parser("optimise", aliases=["optimize"],
                       help="search decision variables for the best KPIs (MaxLIPO with a trust region, "
                            "warm-started runs)")
    o.add_argument("deck")
    o.add_argument("--var", action="append", metavar="PATH[:LO:HI[:log]]",
                   help="a decision variable (repeatable): a registry path (variable[NAME] for a deck user "
                        "variable) with bounds in SI units or as quantities ('2 min'); without bounds, the "
                        "registry's suggested bounds. A bare NAME:LO:HI is a call-level variable that --assign "
                        "expressions use. Add ':log' to search its logarithm")
    o.add_argument("--assign", action="append", metavar="PATH=EXPRESSION",
                   help="write a dependent value for every candidate (repeatable), e.g. "
                        "'step[Feed].time=feed_per_cycle / velocity'")
    o.add_argument("--maximise", "--maximize", action="append", metavar="COMPONENT.KPI[:WEIGHT]",
                   help="an objective to maximise (repeatable), e.g. CarbonDioxide.recovery")
    o.add_argument("--minimise", "--minimize", action="append", metavar="COMPONENT.KPI[:WEIGHT]",
                   help="an objective to minimise (repeatable), e.g. CarbonDioxide.energy_consumption")
    o.add_argument("--at-least", action="append", metavar="COMPONENT.KPI=TARGET[:PENALTY]",
                   help="a soft constraint KPI >= TARGET (repeatable); PENALTY x violation is added to the cost")
    o.add_argument("--at-most", action="append", metavar="COMPONENT.KPI=TARGET[:PENALTY]",
                   help="a soft constraint KPI <= TARGET (repeatable)")
    o.add_argument("--limit", action="append", metavar="KIND=TARGET[:PENALTY]",
                   help="an operating limit (repeatable): fluidisation=1 (largest approach to fluidisation), "
                        "min_pressure=PA, pressure_drop=PA_PER_M (largest bed pressure drop per metre), dew_point=K "
                        "(highest product dew point at the line pressure), water_ppmv=PPMV (highest product water content) or "
                        "healthy_css (run-health checks passed and CSS reached); PENALTY x violation is added "
                        "to the cost (the pressure limits relative to the target)")
    o.add_argument("--problem", metavar="FILE",
                   help="run an optimisation problem JSON (variables, objectives, constraints, limits, options; "
                        "skarstrom.optimisation.problem_manifest()) instead of --var and the term options; "
                        "prints the result JSON")
    o.add_argument("--evaluations", type=int, default=35, help="runs of the search (default 35)")
    o.add_argument("--init-samples", type=int, default=5, help="of which spread over the box first (default 5)")
    o.add_argument("--setting", action="append", metavar="PATH=VALUE",
                   help="applied to every run (repeatable), e.g. a tighter css.state_tolerance")
    o.add_argument("--set", action="append", metavar="PATH=VALUE", help="change the deck before the search")
    o.add_argument("--cycles", type=int, help="override the deck's cycle limit")
    o.add_argument("--require-css", action="store_true",
                   help="penalise candidates that stop at the cycle limit without reaching CSS")
    o.add_argument("--no-warm-start", action="store_true",
                   help="start every run from the deck's initial conditions")
    o.add_argument("--no-rerun-cold", action="store_true",
                   help="report the optimum's search value (default: re-run it cold and report that)")
    o.add_argument("--front", action="store_true",
                   help="multi-objective: return the non-dominated set of two or more objectives (ParEGO "
                        "scalarisations on the same search); constraints are a feasibility rule")
    o.add_argument("--seed-point", action="append", metavar="VAR=VALUE[,VAR=VALUE...]",
                   help="a point evaluated first (repeatable), one value per --var, e.g. a published operating "
                        "point; it counts towards --evaluations")
    o.add_argument("--random-seed", type=int, default=1, help="with --front: seed of the weights (default 1)")
    o.add_argument("--replacement", choices=["interval", "threshold", "none"],
                   help="with a lifetime KPI (e.g. --minimise CarbonDioxide.cost_per_kg_life): override the "
                        "deck's replacement rule of every candidate's lifetime run")
    o.add_argument("--rerun-cold", action="store_true",
                   help="with --front: re-run every front point from the deck's initial conditions")
    o.add_argument("--save", metavar="FILE", help="write the result and every evaluation as JSON")
    o.add_argument("--out", metavar="FILE",
                   help="write the deck with the optimum applied (with --front: FILE_<n>.json per front point)")
    o.add_argument("--json", action="store_true", help="print the result as JSON")
    o.add_argument("-q", "--quiet", action="store_true", help="no progress line")
    o.set_defaults(func=cmd_optimise)

    lt = sub.add_parser("lifetime", help="advance the sorbent's activity over the plant life (degradation "
                                         "mechanisms), with sorbent replacement")
    lt.add_argument("deck", help="deck file (or the name of a shipped example)")
    lt.add_argument("--replacement", choices=["interval", "threshold", "none"],
                    help="override the deck's replacement rule (lifetime.replacement_rule)")
    lt.add_argument("--integrator", choices=["heun", "explicit"], help="override lifetime.integrator")
    lt.add_argument("--set", action="append", metavar="PATH=VALUE",
                    help="set a parameter before the run (repeatable), e.g. cost.plant_life_years=10")
    lt.add_argument("--out", metavar="FILE", help="write the full lifetime result as JSON")
    lt.add_argument("--json", action="store_true", help="print the summary (KPIs, yearly table) as JSON")
    lt.add_argument("--log", choices=["low", "medium", "high"], help="print solver messages to stderr")
    lt.add_argument("-q", "--quiet", action="store_true", help="no progress line")
    lt.set_defaults(func=cmd_lifetime)

    e = sub.add_parser("examples", help="list, run or copy the example decks shipped with the package")
    e.add_argument("--json", action="store_true", help="list as JSON (name, family, path)")
    e.set_defaults(func=cmd_examples, action="list")
    esub = e.add_subparsers(dest="action")
    el = esub.add_parser("list", help="list the bundled decks (the default)")
    el.add_argument("--json", action="store_true", help="list as JSON (name, family, path)")
    er = esub.add_parser("run", help="run a bundled deck (same options as 'skarstrom run')")
    er.add_argument("name", help="deck name, with or without .json (see 'skarstrom examples')")
    _add_run_arguments(er)
    ep = esub.add_parser("path", help="print the absolute path of a bundled deck")
    ep.add_argument("name")
    ec = esub.add_parser("copy", help="copy a bundled deck to DEST (default: the current directory)")
    ec.add_argument("name")
    ec.add_argument("dest", nargs="?", default=".")
    return ap


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except BrokenPipeError:  # e.g. piped into `head`
        try:
            sys.stdout = open(os.devnull, "w")
        except OSError:
            pass
        return 0
    except (RuntimeError, ValueError, OSError) as e:
        print(f"skarstrom: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
