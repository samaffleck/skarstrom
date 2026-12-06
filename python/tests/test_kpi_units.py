"""Every KPI states its unit: the docs tables and the KPIRecord docstrings match the KPI manifest."""
import pathlib
import re

import pytest

import skarstrom as sk

DOCS = pathlib.Path(__file__).resolve().parents[2] / "docs"
MANIFEST = sk.kpi_manifest()
UNITS = {k["key"]: k["unit"] for k in MANIFEST}


def norm(text):
    return (text.replace("³", "3").replace("²", "2").replace("·", " ").replace("–", "-")
            .replace("\\", "").replace(" ", "").lower())


def unit_in(unit, text):
    return norm(unit) in norm(text) or (unit == "-" and "dimensionless" in text)


def tables(path):
    """Yield (header cells, rows of cells) for each markdown table of a page."""
    lines = path.read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("|") and i + 1 < len(lines) and re.match(r"^\|[-| :]+\|$", lines[i + 1]):
            cells = lambda s: [c.strip() for c in s.strip().strip("|").split("|")]
            header, rows = cells(lines[i]), []
            i += 2
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(cells(lines[i]))
                i += 1
            yield header, rows
        else:
            i += 1


def kpi_tables():
    """Tables of the performance-metrics page with a Field column that names KPI keys."""
    out = []
    for header, rows in tables(DOCS / "performance-metrics.md"):
        if "Field" not in header:
            continue
        keys = [k for r in rows for k in re.findall(r"`(\w+)`", r[header.index("Field")]) if k in UNITS]
        if keys:
            out.append((header, rows))
    return out


def test_manifest_has_a_unit_for_every_kpi():
    for k in MANIFEST:
        assert k["unit"].strip(), f"KPI {k['key']} has no unit in manifests.cpp"


def test_every_docs_kpi_table_has_a_unit_column():
    for header, rows in kpi_tables():
        assert "Unit" in header, f"a KPI table without a Unit column: {header}"


def test_docs_units_match_the_manifest():
    for header, rows in kpi_tables():
        fi, ui = header.index("Field"), header.index("Unit")
        for r in rows:
            keys = [k for k in re.findall(r"`(\w+)`", r[fi]) if k in UNITS]
            for k in keys:
                if len(keys) == 1 or k == keys[0] and "also" in r[fi]:
                    assert unit_in(UNITS[k], r[ui]), f"{k}: docs say {r[ui]!r}, manifest says {UNITS[k]!r}"


def test_every_kpi_is_in_the_docs_unit_table():
    listed = set()
    for header, rows in kpi_tables():
        fi, ui = header.index("Field"), header.index("Unit")
        for r in rows:
            keys = [k for k in re.findall(r"`(\w+)`", r[fi]) if k in UNITS]
            if len(keys) == 1 and unit_in(UNITS[keys[0]], r[ui]):
                listed.add(keys[0])
    missing = set(UNITS) - listed
    assert not missing, f"KPIs missing from a docs table with their unit: {sorted(missing)}"


@pytest.mark.parametrize("key", sorted(k["key"] for k in MANIFEST if not k.get("lifetime")))
def test_kpirecord_docstring_states_the_unit(key):
    doc = getattr(sk.KPIRecord, key).__doc__ or ""
    if key == "space_time_yield":
        assert "kg/(kg s)" in doc and "kg/(m3 s)" in doc
    else:
        assert f"[{UNITS[key]}]" in doc, f"KPIRecord.{key} docstring has no [{UNITS[key]}]: {doc!r}"
