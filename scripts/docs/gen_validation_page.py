#!/usr/bin/env python3
"""Generate docs/validation.md and docs/validation-figures.md from the paper-validation runs.

    python scripts/docs/gen_validation_page.py                 # render from the committed summaries
    python scripts/docs/gen_validation_page.py --merge DIR     # merge DIR/*.json into the summaries first
    python scripts/docs/gen_validation_page.py --check         # fail if a generated file is stale

1. With --merge, reads every <paper>__<case>.json written by
   core/test/fixtures/validation_metrics.h (ctest points the paper tests at
   <build>/validation). The metrics go to core/test/papers/validation_summary.json
   and the figure panels (simulated and reference curves) to
   core/test/papers/validation_figures.json. A case that has a file in DIR
   replaces the same case; every other committed case is kept, so one suite,
   or one test of a suite, can be run on its own. A case that no test writes
   any more stays until it is removed with --prune PAPER/CASE.
2. Renders, from the two summaries and core/test/papers/papers.json (GENERATED -
   never edit them by hand):
   - docs/validation.md: the metric tables;
   - docs/validation-figures.md and docs/assets/validation/: the reproduced
     figures (light and dark SVG of each case) and the parity plots of the
     published scalar values.

Standard library only.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _fmt import fmt, is_fraction_metric  # noqa: E402
import _svgplot  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SUMMARY = ROOT / "core/test/papers/validation_summary.json"
MANIFEST = ROOT / "core/test/papers/papers.json"
PAGE = ROOT / "docs/validation.md"
FIGURES = ROOT / "core/test/papers/validation_figures.json"
FIG_PAGE = ROOT / "docs/validation-figures.md"
FIG_DIR = ROOT / "docs/assets/validation"
# The validation figure of the repository README (light and dark), drawn from
# the same recorded panels as the docs, so it follows every validation run.
README_FIGURE = ("streb_2021", "ExperimentA4")
README_SVG = ROOT / "docs/assets/readme-validation.svg"
README_SVG_DARK = ROOT / "docs/assets/readme-validation-dark.svg"
REPO_URL = "https://github.com/samaffleck/skarstrom"

# What a metric is compared against: a measurement, the paper's own model, or
# an equilibrium fit. Defaults per paper, overridden by the quantity label.
DEFAULT_BASIS = {
    "arora_hasan_2021": "paper model",
    "casas_2012": "paper model",
    "ferre_2026": "paper model",
    "nguyen_2022": "experiment",
    "nguyen_2023": "experiment",
    "perez_2019": "experiment",
    "streb_2021": "experiment",
    "vysyarajua_2024": "experiment",
    "ward_2022": "experiment",
    "ward_pini_2022": "paper model",
    "ward_pini_2024": "paper model",
}

METRIC_LABEL = {
    "abs_error": "abs. error",
    "rel_error": "rel. error",
    "rmse": "RMSE",
    "nrmse": "NRMSE",
    "max_rel_error": "max rel. error",
}


def _round(v, digits=6):
    if v is None or not math.isfinite(v):
        return None
    return float(f"{v:.{digits}g}")


def compact_panel(panel: dict) -> dict:
    """Simplify the line series of a panel (experiment points are kept) and round the numbers."""
    pts = [(x, y) for s in panel["series"] for x, y in zip(s["x"], s["y"])
           if x is not None and y is not None and math.isfinite(x) and math.isfinite(y)]
    xr = (min(p[0] for p in pts), max(p[0] for p in pts)) if pts else (0.0, 1.0)
    yr = (min(p[1] for p in pts), max(p[1] for p in pts)) if pts else (0.0, 1.0)
    series = []
    for s in panel["series"]:
        xs, ys = s["x"], s["y"]
        if s["kind"] != "experiment":
            xs, ys = _svgplot.simplify(xs, ys, xr, yr)
        series.append({"label": s["label"], "kind": s["kind"],
                       "x": [_round(v) for v in xs], "y": [_round(v) for v in ys]})
    out = {"title": panel["title"], "x_label": panel["x_label"], "y_label": panel["y_label"]}
    if panel.get("reference_name"):
        out["reference_name"] = panel["reference_name"]
    out["series"] = series
    return out


def merge_case_files(directory: Path, summary: dict, figures: dict, prune=()):
    """Merge the per-case files of DIR into the committed summaries (case by case)."""
    if not directory.is_dir():
        sys.exit(f"metrics directory not found: {directory}")
    files = sorted(p for p in directory.iterdir() if p.suffix == ".json")
    if not files:
        sys.exit(f"no metric files in {directory}: run the paper tests first")
    new_cases = [json.loads(p.read_text(encoding="utf-8")) for p in files]
    replaced = {(c["paper"], c["case"]) for c in new_cases} | {tuple(x.split("/", 1)) for x in prune}
    papers = {c["paper"] for c in new_cases}
    cases = [c for c in summary.get("cases", []) if (c["paper"], c["case"]) not in replaced]
    figs = [f for f in figures.get("cases", []) if (f["paper"], f["case"]) not in replaced]
    for c in new_cases:
        panels = c.pop("panels", None)
        cases.append(c)
        if panels:
            figs.append({"paper": c["paper"], "case": c["case"], "panels": [compact_panel(p) for p in panels]})
    cases.sort(key=lambda c: c["paper"] + c["case"])
    figs.sort(key=lambda c: c["paper"] + c["case"])
    today = _dt.date.today().isoformat()
    summary = {
        "generated": "GENERATED by scripts/docs/gen_validation_page.py from the paper tests — do not edit",
        "generated_at": today,
        "cases": cases,
    }
    figures = {
        "generated": "GENERATED by scripts/docs/gen_validation_page.py from the paper tests — do not edit",
        "generated_at": today,
        "cases": figs,
    }
    return summary, figures, sorted(papers)


def dump_figures(figures: dict) -> str:
    """JSON with one line per series, so a diff shows which curve changed."""
    out = ["{",
           f'  "generated": {json.dumps(figures["generated"], ensure_ascii=False)},',
           f'  "generated_at": {json.dumps(figures["generated_at"])},',
           '  "cases": [']
    for i, c in enumerate(figures["cases"]):
        out.append(f'    {{"paper": {json.dumps(c["paper"])}, "case": {json.dumps(c["case"])}, "panels": [')
        for j, p in enumerate(c["panels"]):
            head = {k: v for k, v in p.items() if k != "series"}
            out.append("      " + json.dumps(head, ensure_ascii=False)[:-1] + ', "series": [')
            for k, s in enumerate(p["series"]):
                comma = "," if k + 1 < len(p["series"]) else ""
                out.append("        " + json.dumps(s, ensure_ascii=False) + comma)
            out.append("      ]}" + ("," if j + 1 < len(c["panels"]) else ""))
        out.append("    ]}" + ("," if i + 1 < len(figures["cases"]) else ""))
    out += ["  ]", "}"]
    return "\n".join(out) + "\n"


def basis_of(paper: str, c: dict, m: dict) -> str:
    q = m["quantity"].lower()
    if "vs paper model" in q:
        return "paper model"
    if "vs experiment" in q or "repeat experiment" in q:
        return "experiment"
    if c["case"] == "Isotherm_Table3":
        return "isotherm fit"
    if paper == "ward_2022" and m["tolerance"] is None:
        return "paper model (95% CI)"
    if paper == "casas_2012" and "experiment" in q:
        return "experiment"
    if paper == "streb_2021" and m["tolerance"] is None:
        return "experiment (text, approx.)"
    if paper == "vysyarajua_2024" and c["case"] == "DCB_HighPressure_N2":
        return "isotherm (derived)"
    return DEFAULT_BASIS.get(paper, "reference")


def _unit_suffix(m: dict) -> str:
    u = m.get("error_units")
    if u == "%":
        return " pp"
    if u and u != "-":
        return f" {u}"
    return ""


def fmt_error(m: dict) -> str:
    if m["error"] is None:
        return "—"
    if is_fraction_metric(m):
        return f"{fmt(100 * m['error'])} %"
    return f"{fmt(m['error'])}{_unit_suffix(m)}"


def fmt_tol(m: dict) -> str:
    if m["tolerance"] is None:
        return "info"
    if is_fraction_metric(m):
        return f"{fmt(100 * m['tolerance'])} %"
    return f"{fmt(m['tolerance'])}{_unit_suffix(m)}"


def cell(s) -> str:
    """Markdown-table-safe cell text."""
    s = "" if s is None else str(s)
    return (s.replace("|", "\\|").replace("<", "&lt;").replace(">", "&gt;")
             .replace("$", "&#36;").replace("\n", " "))


def sim_ref_cells(m: dict):
    if m["metric"] in ("rmse", "nrmse"):
        return "curve", "digitised data"
    if m["metric"] == "max_rel_error":
        return "—", "—"
    u = f" {m['units']}" if m.get("units") and m["units"] != "-" else ""
    return f"{fmt(m['simulated'], 4)}{u}", f"{fmt(m['reference'], 4)}{u}"


def anchor(paper_id: str) -> str:
    return paper_id.replace("_", "-")


def render(summary: dict, manifest: list, fig_papers=frozenset()) -> str:
    by_paper: dict = {}
    for c in summary["cases"]:
        by_paper.setdefault(c["paper"], []).append(c)
    all_metrics = [(c, m) for c in summary["cases"] for m in c["metrics"]]
    asserted = [(c, m) for c, m in all_metrics if m["tolerance"] is not None]
    failing = [(c, m) for c, m in asserted if not m["pass"]]

    L: list = []
    out = L.append
    out("<!-- GENERATED — do not edit. Built by scripts/docs/gen_validation_page.py from")
    out("     core/test/papers/validation_summary.json, which the paper tests in core/test/papers/ write.")
    out("     Regenerate: run the paper tests (ctest), then")
    out("     python scripts/docs/gen_validation_page.py --merge <build>/validation -->")
    out("")
    out("# Validation")
    out("")
    out(f"Skarstrom is checked against published adsorption studies by automated tests. Every comparison on this page is produced by a test in [`core/test/papers/`]({REPO_URL}/tree/main/core/test/papers) that runs the bundled input deck, computes an explicit error metric against numbers transcribed from the paper (`reference_values.csv` in each paper folder) or digitised from its figures (`core/data/`), and writes the result to a machine-readable summary. This page is generated from that summary — it is never edited by hand. The simulated curves next to the published figures are on [Reproduced Figures](validation-figures.md).")
    out("")
    out("**How to read the tables.**")
    out("")
    out("- **Against** says what the reference is: an *experiment* (measured data — this is validation), the *paper model* (the authors' own simulation — a code-to-code comparison), or an isotherm fit.")
    out("- **NRMSE** is the root-mean-square difference between the simulated and the digitised outlet mole fraction, divided by the feed mole fraction of that component. **RMSE** on temperature is in kelvin. Purity and recovery errors are absolute, in percentage points (pp); productivity and breakthrough-time errors are relative.")
    out("- **Tolerance** is a regression bound set from the measured error of the current model, rounded up — not an acceptance criterion chosen in advance. A case \"passes\" when it reproduces its recorded error; a large tolerance means a large, documented disagreement, not a good fit. Rows marked *info* are recorded but not asserted (e.g. approximate values read from the paper text).")
    out("- Most input decks are *predictions* with the paper's published parameters. Two are calibrated, and their findings say so: Ward 2022 (fitted to the curves it is compared with) and Streb 2021 (calibrated on experiment A3, with a sampling line and per-experiment feed flows). Known causes of disagreement are listed per paper below and in each folder's README.")
    out("")
    out("## Summary")
    out("")
    out(f"{len(summary['cases'])} cases from {len(by_paper)} publications; {len(asserted)} asserted comparisons ({len(failing)} outside their recorded tolerance) and {len(all_metrics) - len(asserted)} informational ones. Summary generated on {summary['generated_at']}.")
    out("")
    out("| Publication | Cases | Against | Comparisons | Median error | Worst error |")
    out("|---|---|---|---|---|---|")
    for p in manifest:
        cases = by_paper.get(p["id"])
        if not cases:
            continue
        ms = [(c, m) for c in cases for m in c["metrics"] if m["tolerance"] is not None]
        bases = ", ".join(dict.fromkeys(basis_of(p["id"], c, m) for c, m in ms))
        families: dict = {}
        for _, m in ms:
            fam = f"abs:{m.get('error_units')}" if m["metric"] == "abs_error" else m["metric"]
            families.setdefault(fam, []).append(m)

        def stat(pick):
            parts = []
            for arr in families.values():
                srt = sorted(arr, key=lambda m: m["error"])
                m = pick(srt)
                parts.append(f"{fmt_error(m)} ({METRIC_LABEL.get(m['metric'], m['metric'])})")
            return "<br/>".join(parts)

        median = lambda a: a[(len(a) - 1) // 2]  # noqa: E731
        worst = lambda a: a[-1]  # noqa: E731
        out(f"| [{cell(p['label'])}](#{anchor(p['id'])}) | {len(cases)} | {cell(bases)} | {len(ms)} | {stat(median)} | {stat(worst)} |")
    out("")

    for p in manifest:
        cases = by_paper.get(p["id"])
        out(f"## {cell(p['label'])} {{#{anchor(p['id'])}}}")
        out("")
        sec = f"; [doi:{p['doi_secondary']}](https://doi.org/{p['doi_secondary']})" if p.get("doi_secondary") else ""
        out(f"{cell(p['citation'])} [doi:{p['doi']}](https://doi.org/{p['doi']}){sec}")
        out("")
        out(f"*System:* {cell(p['system'])}. *Compared against:* {cell(p['reference_kind'])}.")
        out("")
        if p.get("findings"):
            out("**Findings.**")
            out("")
            for f in p["findings"]:
                out(f"- {cell(f)}")
            out("")
        if not cases:
            out("_No metrics recorded in this summary._")
            out("")
            continue
        out("| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |")
        out("|---|---|---|---|---|---|---|---|")
        for c in cases:
            for m in c["metrics"]:
                sim, ref = sim_ref_cells(m)
                flag = " **(outside)**" if m["tolerance"] is not None and not m["pass"] else ""
                out(f"| {cell(c['case'])} | {cell(m['quantity'])} | {cell(basis_of(p['id'], c, m))} | {cell(sim)} | {cell(ref)} | "
                    f"{cell(fmt_error(m))} {cell(METRIC_LABEL.get(m['metric'], m['metric']))}{flag} | {cell(fmt_tol(m))} | {cell(m.get('source'))} |")
        out("")
        notes = list(dict.fromkeys(m.get("note") for c in cases for m in c["metrics"] if m.get("note")))
        if notes:
            out('??? note "Notes on these comparisons"')
            out("")
            for n in notes:
                out(f"    - {cell(n)}")
            out("")
        plots = f" Plots: [Reproduced Figures](validation-figures.md#{anchor(p['id'])})." if p["id"] in fig_papers else ""
        out(f"Input decks, assumptions and known discrepancies: [`core/test/papers/{p['id']}/README.md`]({REPO_URL}/blob/main/core/test/papers/{p['id']}/README.md).{plots}")
        out("")

    out("## Reproducing this page")
    out("")
    out("<!-- no-run: builds the engine and runs the paper tests -->")
    out("```bash")
    out("cmake --preset linux-release")
    out("cmake --build --preset linux-release")
    out('ctest --preset linux-release -R "(Arora2021|Casas2012|Ferre2026|Nguyen2022|Nguyen2023|Perez2019|Streb2021|Vysyaraju2024|Ward2022|WardPini2022|WardPini2024)" -j2')
    out("python scripts/docs/gen_validation_page.py --merge build/linux-release/validation")
    out("```")
    out("")
    out("Each test writes `<build>/validation/<paper>__<case>.json`; the script merges them into `core/test/papers/validation_summary.json` and regenerates this page.")
    out("")
    return "\n".join(L)



PARITY_TITLE = {
    "%": "Purity, recovery and other percentages",
    "s": "Breakthrough and front times",
    "min": "Times",
    "K": "Temperatures",
    "cycles": "Cycles to cyclic steady state",
    "kWh/t": "Specific energy",
    "kWh/tonne": "Specific energy",
    "mol/kg": "Loadings",
}


def parity_panels(paper: str, cases: list) -> list:
    """Parity panels (published vs simulated) of the asserted scalar comparisons, one per unit."""
    fam: dict = {}
    for c in cases:
        for m in c["metrics"]:
            if m["tolerance"] is None or m["metric"] not in ("abs_error", "rel_error"):
                continue
            if m["simulated"] is None or m["reference"] is None:
                continue
            units = m.get("units") or "-"
            fam.setdefault(units, []).append((basis_of(paper, c, m), m["reference"], m["simulated"]))
    panels = []
    for units, pts in fam.items():
        if len(pts) < 2:
            continue
        unit = "" if units == "-" else f" [{units}]"
        title = PARITY_TITLE.get(units)
        if title is None:
            title = "Productivity" if units.startswith("mol") and "s)" in units else f"Values in {units}"
        series = []
        for basis in dict.fromkeys(b for b, _, _ in pts):
            sel = [(r, v) for b, r, v in pts if b == basis]
            series.append({"label": f"vs {basis}", "kind": "point",
                           "x": [r for r, _ in sel], "y": [v for _, v in sel]})
        panels.append({"title": f"{title} ({len(pts)})", "x_label": f"Published{unit}",
                       "y_label": f"Skarstrom{unit}", "series": series})
    return panels


def case_heading(case: str) -> str:
    return case.replace("_", " ")


def svg_pair(rel_dir: str, name: str, alt: str, indent: str = "") -> list:
    return [f"{indent}![{alt}](assets/validation/{rel_dir}/{name}.svg#only-light)",
            f"{indent}![{alt}](assets/validation/{rel_dir}/{name}-dark.svg#only-dark)"]


def metric_rows(paper: str, c: dict, indent: str = "") -> list:
    rows = [f"{indent}| Comparison | Against | Error | Tolerance |", f"{indent}|---|---|---|---|"]
    for m in c["metrics"]:
        flag = " **(outside)**" if m["tolerance"] is not None and not m["pass"] else ""
        rows.append(f"{indent}| {cell(m['quantity'])} | {cell(basis_of(paper, c, m))} | "
                    f"{cell(fmt_error(m))} {cell(METRIC_LABEL.get(m['metric'], m['metric']))}{flag} | {cell(fmt_tol(m))} |")
    return rows


def render_figures(summary: dict, figures: dict, manifest: list):
    """Return (page text, {path relative to FIG_DIR: svg text})."""
    by_paper: dict = {}
    for c in summary["cases"]:
        by_paper.setdefault(c["paper"], []).append(c)
    panels_of = {(f["paper"], f["case"]): f["panels"] for f in figures.get("cases", [])}
    missing = [f"{c['paper']}/{c['case']}" for c in summary["cases"]
               if any(m["metric"] in ("rmse", "nrmse") for m in c["metrics"]) and (c["paper"], c["case"]) not in panels_of]
    if missing:
        sys.exit("these cases compare curves but recorded no figure panel (CaseReport::AddPanel): " + ", ".join(missing))

    svgs: dict = {}
    sections: set = set()
    n_fig = 0
    L: list = []
    out = L.append
    out("<!-- GENERATED — do not edit. Built by scripts/docs/gen_validation_page.py from")
    out("     core/test/papers/validation_figures.json and validation_summary.json, which the paper tests write.")
    out("     Regenerate: run the paper tests (ctest), then")
    out("     python scripts/docs/gen_validation_page.py --merge <build>/validation -->")
    out("")
    out("# Reproduced Figures")
    out("")
    out("This page puts the results of Skarstrom next to the figures of the papers it is validated against. "
        "It shows only the papers whose validation is complete: every step of the validation protocol is done and no question about "
        "the deck, the data or a disagreement is open. A paper is listed here when its entry in `core/test/papers/papers.json` "
        "has a `showcase` record; a calibrated case says which values were fitted to the data it is shown against. "
        "Each plot is drawn from the curves that a paper test in "
        f"[`core/test/papers/`]({REPO_URL}/tree/main/core/test/papers) records when it runs: the simulated curve is the one "
        "the error metrics are computed from, and the reference is the digitised experiment or the paper's own model curve. "
        "The page and its plots are generated from that run, so they show the current engine, not a picture made once. "
        "The error metrics, the tolerances and the findings of each paper are on the [Validation](validation.md) page.")
    out("")
    out("**How to read the plots.**")
    out("")
    out("- **Solid line:** Skarstrom. **Open circles:** the experiment (measured or digitised points). "
        "**Dashed line:** the paper's own model. **Dotted line:** another reference, e.g. an analytic solution.")
    out("- One colour is one component, position or operating condition: a simulated line and the data it is compared with share a colour.")
    out("- **Parity plots** show the published scalar values (purity, recovery, productivity, energy, breakthrough times) "
        "against the simulated ones. Points on the dashed diagonal agree exactly. Colour shows what the value is compared against.")
    out("- Times are measured from the start of the experiment or step, as in the paper.")
    out("")

    pending = []
    for p in manifest:
        pid = p["id"]
        cases = by_paper.get(pid)
        if not cases:
            continue
        if not p.get("showcase"):
            pending.append(p)
            continue
        curve_cases = [c for c in cases if (pid, c["case"]) in panels_of]
        parity = parity_panels(pid, cases)
        if not curve_cases and not parity:
            continue
        sections.add(pid)
        out(f"## {cell(p['label'])} {{#{anchor(pid)}}}")
        out("")
        out(f"*System:* {cell(p['system'])}. [doi:{p['doi']}](https://doi.org/{p['doi']}). "
            f"Metrics and findings: [Validation](validation.md#{anchor(pid)}). "
            f"Decks and data provenance: [`README.md`]({REPO_URL}/blob/main/core/test/papers/{pid}/README.md).")
        out("")
        show = p["showcase"]
        if show.get("basis") == "calibrated":
            out('!!! info "Calibrated on these data"')
            out("")
            out(f"    {cell(show['note'])}")
            out("")
        elif show.get("note"):
            out(cell(show["note"]))
            out("")
        base = [c for c in curve_cases if not c["case"].endswith("_IAST")]
        variants = {c["case"][: -len("_IAST")]: c for c in curve_cases if c["case"].endswith("_IAST")}
        for c in base:
            name = c["case"]
            alt = f"{p['label']}, {case_heading(name)}"
            for theme, suffix in (("light", ""), ("dark", "-dark")):
                svgs[f"{pid}/{name}{suffix}.svg"] = _svgplot.render_figure(
                    panels_of[(pid, name)], theme, alt, f"{pid}-{name}")
            n_fig += 1
            out(f"### {cell(case_heading(name))}")
            out("")
            L.extend(svg_pair(pid, name, alt))
            out("")
            L.extend(metric_rows(pid, c))
            out("")
            v = variants.get(name)
            if v:
                vname = v["case"]
                valt = f"{p['label']}, {case_heading(vname)}"
                for theme, suffix in (("light", ""), ("dark", "-dark")):
                    svgs[f"{pid}/{vname}{suffix}.svg"] = _svgplot.render_figure(
                        panels_of[(pid, vname)], theme, valt, f"{pid}-{vname}")
                n_fig += 1
                out(f'??? note "The same experiment with IAST ({cell(case_heading(vname))}, not asserted)"')
                out("")
                L.extend(svg_pair(pid, vname, valt, "    "))
                out("")
                L.extend(metric_rows(pid, v, "    "))
                out("")
        if parity:
            alt = f"{p['label']}: published against simulated values"
            for theme, suffix in (("light", ""), ("dark", "-dark")):
                svgs[f"{pid}/parity{suffix}.svg"] = _svgplot.render_figure(
                    parity, theme, alt, f"{pid}-parity", parity=True)
            n_fig += 1
            out("### Published against simulated values")
            out("")
            L.extend(svg_pair(pid, "parity", alt))
            out("")

    if not sections:
        out("!!! note \"No paper is shown yet\"")
        out("")
        out("    No paper case has completed every step of the validation protocol with nothing left open. "
            "The re-validation of the breakthrough papers (re-digitising the measured points, which earlier digitisations "
            "had partly taken from the papers' model lines) is in progress.")
        out("")
    if pending:
        out("## Not on this page yet")
        out("")
        out("These papers are compared on the [Validation](validation.md) page, but their validation still has open items "
            "(listed in each paper's README), so their figures are not shown here:")
        out("")
        for p in pending:
            out(f"- [{cell(p['label'])}](validation.md#{anchor(p['id'])}): {cell(p['system'])}")
        out("")
    out("## Regenerating this page")
    out("")
    out("<!-- no-run: builds the engine and runs the paper tests -->")
    out("```bash")
    out('ctest --preset linux-release -L paper -j2')
    out("python scripts/docs/gen_validation_page.py --merge build/linux-release/validation")
    out("```")
    out("")
    out("A test records a plot with `CaseReport::AddPanel` (`core/test/fixtures/validation_metrics.h`); "
        "a case that compares curves must record one. The merged curves are in "
        f"[`core/test/papers/validation_figures.json`]({REPO_URL}/blob/main/core/test/papers/validation_figures.json); "
        "the line series are simplified (Ramer–Douglas–Peucker, 0.15 % of the panel) and the experiment points are kept as digitised. "
        "CI fails if this page or a plot differs from what the script generates from the committed data.")
    out("")
    return "\n".join(L), svgs, n_fig, sections


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--merge", metavar="DIR", type=Path, help="merge per-case files from DIR into the summaries first")
    ap.add_argument("--prune", metavar="PAPER/CASE", action="append", default=[],
                    help="with --merge: drop this case from the summaries (a case no test writes any more)")
    ap.add_argument("--check", action="store_true", help="fail if a generated page or plot is out of date")
    args = ap.parse_args(argv)
    if args.merge and args.check:
        ap.error("--merge and --check are exclusive")
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    figures = json.loads(FIGURES.read_text(encoding="utf-8")) if FIGURES.is_file() else {"cases": []}
    if args.merge:
        summary, figures, papers = merge_case_files(args.merge, summary, figures, args.prune)
        SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        FIGURES.write_text(dump_figures(figures), encoding="utf-8")
        print(f"merged {', '.join(papers)}: wrote {SUMMARY.relative_to(ROOT)} ({len(summary['cases'])} cases) "
              f"and {FIGURES.relative_to(ROOT)} ({len(figures['cases'])} cases with figures)")
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))["papers"]
    fig_text, svgs, n_fig, sections = render_figures(summary, figures, manifest)
    expected = {PAGE: render(summary, manifest, sections), FIG_PAGE: fig_text}
    readme_panels = next((f["panels"] for f in figures.get("cases", [])
                          if (f["paper"], f["case"]) == README_FIGURE), None)
    if readme_panels is None:
        sys.exit(f"the README figure case {README_FIGURE} has no recorded panels")
    for path, theme in ((README_SVG, "light"), (README_SVG_DARK, "dark")):
        expected[path] = _svgplot.render_figure(readme_panels, theme, "Streb & Mazzotti (2021), experiment A4",
                                                "readme-validation")
    for rel, text in svgs.items():
        expected[FIG_DIR / rel] = text
    stale = sorted(p for p in FIG_DIR.rglob("*.svg") if p not in expected) if FIG_DIR.is_dir() else []
    if args.check:
        drift = [p for p, t in expected.items() if not p.is_file() or p.read_text(encoding="utf-8") != t]
        if drift or stale:
            for p in drift:
                print(f"DRIFT: {p.relative_to(ROOT)} is out of date", file=sys.stderr)
            for p in stale:
                print(f"STALE: {p.relative_to(ROOT)} is not generated any more", file=sys.stderr)
            print("run python scripts/docs/gen_validation_page.py", file=sys.stderr)
            return 1
        print(f"{PAGE.relative_to(ROOT)} and {FIG_PAGE.relative_to(ROOT)} ({n_fig} figures) are up to date")
        return 0
    for p, text in expected.items():
        if not p.is_file() or p.read_text(encoding="utf-8") != text:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(text, encoding="utf-8")
    for p in stale:
        p.unlink()
    print(f"wrote {PAGE.relative_to(ROOT)}, {FIG_PAGE.relative_to(ROOT)} and {n_fig} figures "
          f"({len(svgs)} SVG files) in {FIG_DIR.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
