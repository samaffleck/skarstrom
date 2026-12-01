"""Numeric comparison of `scripts/gen_liquid_properties.py --check` (no CoolProp needed)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import gen_liquid_properties as g  # noqa: E402

HEADER = """// Components without a row: A, B.
// max error rho 1.23e-05   Cp 4.50e-04
  inline const std::array<LiquidProperties, 2> k = {{
    {"SF6", 200, 300, {1, {-0.000715863, 2.5}, {3}}, {4.0e-3, 0}},
    {"Water", 273.16, 570, {2, {1.5, -2.5}, {3}}, {1.0, 0}},
  }};
"""


def test_identical():
    assert g.compare_headers(HEADER, HEADER) == []


def test_last_digit_flip_passes():
    assert g.compare_headers(HEADER, HEADER.replace("-0.000715863", "-0.000715862")) == []


def test_small_value_near_zero_passes():
    assert g.compare_headers(HEADER, HEADER.replace("4.0e-3, 0", "4.0e-3, 1e-14")) == []


def test_relative_change_fails():
    assert g.compare_headers(HEADER, HEADER.replace("-0.000715863", "-0.000716579"))


def test_dropped_coefficient_fails():
    assert g.compare_headers(HEADER, HEADER.replace("{-0.000715863, 2.5}", "{-0.000715863}"))


def test_missing_fluid_and_comment_change_fail():
    assert g.compare_headers(HEADER, HEADER.replace('    {"Water", 273.16, 570, {2, {1.5, -2.5}, {3}}, {1.0, 0}},\n', ""))
    assert g.compare_headers(HEADER, HEADER.replace("Components without", "Fluids without"))
    assert g.compare_headers(HEADER, HEADER.replace('"SF6"', '"SF7"'))
