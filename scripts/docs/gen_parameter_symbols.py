#!/usr/bin/env python3
"""Generate core/src/objects/parameter_symbols.inc: the symbol of each
model-kind parameter, taken from the symbol tables of the documentation.

The docs give a parameter's symbol in "| Symbol | ... |" tables under the
section of its kind (docs/isotherms.md, kinetic-models.md,
transport-correlations.md, boundary-conditions.md, ...). This script reads
those tables and matches each row to a parameter of the kind:

  * a "Parameter" or "Name" column that names the parameter (`b0_dry`,
    `layer[ID].leva_eta1`), or a "(`name`)" after the symbol;
  * else a symbol that spells the parameter name ($q_{sat}$ = q_sat,
    $m_1, m_2$ = m1, m2, $\\Delta H_0$ = dH0).

A table belongs to a kind when a heading above it starts with the kind's
label, or the text between that heading and the table names the kind's tag.
The C-form, extended (competitive) and humid isotherm kinds that the docs
describe in the section of their base kind take its symbols. A parameter
the docs give no symbol for has none (""): the script never invents one.

Needs the built package (it reads skarstrom.model_kinds()). Run it after a
docs change to a symbol table, then rebuild; --check exits 1 when the file
is out of date. The test Manifests.ParameterSymbolsComeFromTheDocs checks
that every symbol in the file occurs in the doc it cites.
"""
import argparse
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "core", "src", "objects", "parameter_symbols.inc")
DOCS = ["isotherms.md", "kinetic-models.md", "transport-correlations.md", "boundary-conditions.md",
        "reactions.md", "momentum-balance.md", "energy-balance.md", "wall-energy-balance.md"]
# Kinds the docs describe in the section of another kind (same parameter names).
BASE = {
    "single_site_langmuir_c": "single_site_langmuir_p",
    "dual_site_langmuir_c": "dual_site_langmuir_p",
    "extended_single_site_langmuir_p": "single_site_langmuir_p",
    "extended_single_site_langmuir_c": "single_site_langmuir_p",
    "extended_dual_site_langmuir_p": "dual_site_langmuir_p",
    "extended_dual_site_langmuir_c": "dual_site_langmuir_p",
    "extended_sips_2": "sips_2",
    "toth_humid": "toth_2",
}


def read_tables():
    tables = []  # (doc, headings, rows[(symbol cell, explicit names cell)], text since the heading)
    for doc in DOCS:
        lines = open(os.path.join(ROOT, "docs", doc), encoding="utf-8").read().split("\n")
        heads, i = [], 0
        while i < len(lines):
            line = lines[i]
            m = re.match(r"^(#+)\s+(.*)", line)
            if m:
                level = len(m.group(1))
                heads = [h for h in heads if h[0] < level] + [(level, m.group(2), i)]
            if line.startswith("|") and "Symbol" in line.split("|")[1]:
                cols = [c.strip() for c in line.strip("|").split("|")]
                pcol = cols.index("Parameter") if "Parameter" in cols else (cols.index("Name") if "Name" in cols else None)
                rows, j = [], i + 2
                while j < len(lines) and lines[j].startswith("|"):
                    cells = [c.strip() for c in lines[j].strip("|").split("|")]
                    rows.append((cells[0], cells[pcol] if pcol is not None and pcol < len(cells) else None))
                    j += 1
                start = heads[-1][2] if heads else 0
                tables.append((doc, [h[1] for h in heads], rows, "\n".join(lines[start:i])))
                i = j
                continue
            i += 1
    return tables


def norm(s):
    s = s.strip().strip("$")
    s = re.sub(r"\\(mathrm|text|operatorname)\{([^}]*)\}", r"\2", s)
    s = s.replace("\\Delta", "d").replace("\\infty", "inf").replace("\\", "")
    return re.sub(r"[^A-Za-z0-9]", "", s).lower()


def symbols_of(cell):
    c = re.sub(r"\(`[^`]*`\)", "", cell).strip()
    if "$" not in c:
        return []
    return [x.strip(" $") for x in re.split(r",\s*(?![^{]*\})", c.strip("$ "))]


def heading_match(label, heading):
    a, b = norm(label), norm(heading)
    return bool(a) and b.startswith(a) and not b[len(a):len(a) + 1].isdigit()


def lookup(tables, tag, label, name):
    for doc, heads, rows, text in tables:
        if not (any(heading_match(label, h) for h in heads) or ("`" + tag + "`") in text):
            continue
        for cell, explicit in rows:
            syms = symbols_of(cell)
            if not syms:
                continue
            if explicit:
                if name in [x.split(".")[-1] for x in re.findall(r"`([^`]*)`", explicit)]:
                    return syms[0], doc
                continue
            named = re.search(r"\(`([^`]*)`\)", cell)
            if named:
                if named.group(1) == name:
                    return syms[0], doc
                continue
            for x in syms:
                if norm(x) == norm(name):
                    return x, doc
    return "", ""


def generate():
    import skarstrom as sk  # the built package

    tables = read_tables()
    found = {}
    for family, kinds in sk.model_kinds().items():
        for k in kinds:
            for p in k.get("parameters", []):
                found[(family, k["tag"], p["name"])] = lookup(tables, k["tag"], k["label"], p["name"])
    for tag, base in BASE.items():
        for (family, t, name), value in list(found.items()):
            if family == "isotherm" and t == tag and not value[0]:
                found[(family, t, name)] = found.get((family, base, name), ("", ""))
    def cpp(s):
        return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'
    lines = ["// GENERATED by scripts/docs/gen_parameter_symbols.py from the docs' symbol tables.",
             "// Do not edit: change the docs and run the script. {family, kind, parameter, symbol, doc}."]
    for (family, tag, name), (sym, doc) in sorted(found.items()):
        if sym:
            lines.append("{" + ", ".join(cpp(x) for x in (family, tag, name, sym, doc)) + "},")
    return "\n".join(lines) + "\n", found


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="exit 1 when the file is out of date")
    ap.add_argument("--report", action="store_true", help="list the kinds with and without symbols")
    args = ap.parse_args()
    text, found = generate()
    if args.report:
        by_kind = {}
        for (family, tag, name), (sym, _) in sorted(found.items()):
            by_kind.setdefault((family, tag), []).append(bool(sym))
        for (family, tag), flags in by_kind.items():
            print(f"{family}.{tag}: {sum(flags)}/{len(flags)}")
    current = open(OUT, encoding="utf-8").read() if os.path.exists(OUT) else ""
    if args.check:
        if current != text:
            print(f"{os.path.relpath(OUT, ROOT)} is out of date: run scripts/docs/gen_parameter_symbols.py")
            return 1
        return 0
    if current != text:
        with open(OUT, "w", encoding="utf-8") as f:
            f.write(text)
    print(f"{sum(1 for v in found.values() if v[0])} of {len(found)} parameters have a symbol")
    return 0


if __name__ == "__main__":
    sys.exit(main())
