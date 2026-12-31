"""Compare two decks field by field (for the builder tests).

Two decks that describe the same simulation can still differ in bookkeeping:
object IDs, the order of maps, experimental data, cost data and the wall
design values. :func:`normalise` removes those, and the settings the engine
ignores. What remains must be equal.

A saved deck (``sim.to_json()``) is deck file format version 2: keyed on the
parameter registry, with only the values in use. Its references are by id
(adsorbents in a layer's mass fractions, layers in a step's energy sources,
steps in a reaction's step scope, endpoints in connections, KPIs and buffer
tanks); :func:`normalise` writes names in their place. A plain-number text
compares by its double ("1e+02" is "100": a save writes the shortest form).

A version 1 deck (a cereal archive) is
normalised as before: polymorphic type numbering, embedded results, the
start and duration of a pressure ramp, an unused pump's values and an
inactive buffer tank are removed too.
"""

from __future__ import annotations

import json
import math
import re
from typing import Any, Dict, List, Tuple

DROP = {
    "cereal_class_version", "DisplayUnitIndex", "Cycle_Endpoint_Summary", "Experimental_Data", "Cost_Estimator",
    "Next_ID", "Next_Layer_ID", "ID", "Endpoint_ID", "Pair_ID", "Step_ID", "Version",
    "Design_Pressure", "Design_Temperature", "Weld_Joint_Efficiency", "Vacuum_Service", "Design_Code",
    "Corrosion_Allowance", "Proportional_Gain",
}
# Values the engine overrides at run time for pressure profiles (bed pressure, and the
# step time unless the profile has its own ramp time: Use_Step_Time false).
PRESSURE_PROFILE_KEYS = {"Boundary_Pressure", "Boundary_Value"}
RUNTIME_PROFILE_FIELDS = {"Start_Value", "Ramp_Time", "Step_Time"}
# Per-component maps where a missing component means 0 (the engine fills it in).
ZERO_DEFAULT_MAPS = {"Boundary_Mole_Fraction", "Adsorbed_Heat_Capacity"}
ZERO_DEFAULT_PATHS = (".y[", "adsorbed_heat_capacity[")


_QUANTITY = re.compile(r"^\s*[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?\s*\[[^\]]+\]\s*$")


def _root(text: str) -> Dict[str, Any]:
    d = json.loads(text)
    return d.get("value0", d.get("simulation", d))


class _Normaliser:
    def __init__(self) -> None:
        self.poly: Dict[int, str] = {}
        self.adsorbent_names: Dict[Any, str] = {}
        self.layer_names: Dict[Any, str] = {}

    def value(self, o: Any, key: str = "") -> Any:
        if isinstance(o, dict):
            if "polymorphic_id" in o:
                pid = o["polymorphic_id"]
                if "polymorphic_name" in o:
                    self.poly[pid & 0x7FFFFFFF] = o["polymorphic_name"]
                name = self.poly.get(pid & 0x7FFFFFFF, f"?{pid}")
                inner = o.get("ptr_wrapper", {}).get("data", {})
                out = self.value(inner, key)
                if isinstance(out, dict):
                    out = {"type": name, **out}
                return out
            if "ptr_wrapper" in o:
                return self.value(o["ptr_wrapper"].get("data"), key)
            if "Value" in o and "Expression" in o:
                text = o["Expression"]
                try:
                    float(text)
                    return o["Value"]
                except (TypeError, ValueError):
                    if _QUANTITY.match(text):  # "30.85 [kJ/mol]": a number written with a unit
                        return o["Value"]
                    return ("expr", text)
            if set(o) == {"index", "data"}:  # std::variant
                return {"variant": o["index"], **(self.value(o["data"]) or {})}
            out = {}
            for k, v in o.items():
                if k in DROP:
                    continue
                if key in PRESSURE_PROFILE_KEYS and k in RUNTIME_PROFILE_FIELDS and \
                        (k == "Start_Value" or o.get("Use_Step_Time", True) is not False):
                    continue
                out[k] = self.value(v, k)
            if out.get("Use_Pump") is False:  # an unused pump: its settings do nothing
                return {"Use_Pump": False}
            if out.get("Active") is False and "Percentage" in out:  # an inactive buffer tank
                return {"Active": False}
            return out
        if isinstance(o, list):
            if key in ZERO_DEFAULT_MAPS:
                pairs = ((str(x["key"]), self.value(x["value"], key)) for x in o)
                return {k: v for k, v in pairs if v != 0}
            if o and all(isinstance(x, dict) and set(x) == {"key", "value"} for x in o):
                return {str(self.key(x["key"], key)): self.value(x["value"], key) for x in o}
            return [self.value(x, key) for x in o]
        return o

    def key(self, k: Any, map_name: str) -> Any:
        if map_name == "Composition":
            return self.adsorbent_names.get(k, k)
        if map_name == "Energy_Sources":
            return self.layer_names.get(k, k)
        return k


def text_value(text: Any) -> Any:
    """A registry text for comparison: a plain number as its float, anything else as it is."""
    if isinstance(text, str):
        try:
            x = float(text)
        except ValueError:
            return text
        return "nan" if math.isnan(x) else x  # NaN equals NaN here
    return text


# Version 2: sections and keys with no counterpart in a deck built in code.
V2_DROP_SECTIONS = {"$schema", "format", "format_version", "experimental_data", "cost"}
V2_DROP_KEYS = {"id", "design_code", "design_pressure", "design_temperature", "weld_joint_efficiency",
                "corrosion_allowance", "vacuum_service"}
# Per-component maps where a missing component means 0, or the default choice.
V2_ZERO_DEFAULT_MAPS = {"y", "adsorbed_heat_capacity"}
V2_DEFAULT_CHOICE_MAPS = {"isotherm_pressure_basis": "partial_pressure"}


def _normalise_v2(d: Dict[str, Any], ignore_info: bool) -> Dict[str, Any]:
    ads_names = {a["id"]: a["name"] for a in d.get("adsorbents", [])}
    layer_names = {layer["id"]: layer["name"] for layer in d.get("layers", [])}
    steps = d.get("cycle", {}).get("steps", [])
    step_names = {s["id"]: s["name"] for s in steps}
    endpoints: Dict[int, str] = {}
    for s in steps:
        for loc in ("bottom", "top"):
            end = s.get(loc, {})
            if "id" in end:
                endpoints[end["id"]] = f"{s['name']}/{loc}"
            for i, st in enumerate(end.get("streams", [])):
                endpoints[st["id"]] = f"{s['name']}/{loc}/{i}"
    used = {int(a) for layer in d.get("layers", []) for a, w in layer.get("mass_fraction", {}).items()
            if text_value(w) != 0}

    def ep(i: Any) -> Any:
        return endpoints.get(i, f"?{i}")

    def value(o: Any, key: str = "") -> Any:
        if isinstance(o, dict):
            out = {}
            for k, v in o.items():
                if k in V2_DROP_KEYS:
                    continue
                if key == "mass_fraction" and k.isdigit():
                    out[ads_names.get(int(k), k)] = text_value(v)
                elif key == "energy" and k.isdigit():
                    out[layer_names.get(int(k), k)] = value(v, k)
                elif key in V2_ZERO_DEFAULT_MAPS and text_value(v) == 0:
                    continue
                elif key in V2_DEFAULT_CHOICE_MAPS and v == V2_DEFAULT_CHOICE_MAPS[key]:
                    continue
                else:
                    out[k] = value(v, k)
            # A map with only default entries is no map.
            for k in list(out):
                if (k in V2_ZERO_DEFAULT_MAPS or k in V2_DEFAULT_CHOICE_MAPS) and out[k] == {}:
                    del out[k]
            return out
        if isinstance(o, list):
            if o and all(isinstance(x, int) and not isinstance(x, bool) for x in o):
                if key in ("feed", "product", "recycle", "endpoints"):
                    return sorted(ep(x) for x in o)
                if key == "steps":
                    return [step_names.get(x, f"?{x}") for x in o]
            return [value(x, key) for x in o]
        if key == "source_endpoint":
            return ep(o)
        return text_value(o)

    root = {k: v for k, v in d.items() if k not in V2_DROP_SECTIONS and not (ignore_info and k == "info")}
    out = value(root)
    # Adsorbents by name, not ID; one no layer holds has its adsorption models unread.
    ads = {}
    for a, n in zip(d.get("adsorbents", []), out.get("adsorbents", [])):
        if a["id"] not in used:
            for m in ("isotherm", "kinetics", "heat_of_adsorption", "heat_of_adsorption_mode"):
                n.pop(m, None)
        ads[n["name"]] = n
    if "adsorbents" in out:
        out["adsorbents"] = ads
    if "cycle" in out and "connections" in out["cycle"]:
        out["cycle"]["connections"] = sorted(c["endpoints"] for c in out["cycle"]["connections"])
    return out


def normalise(text: str, ignore_info: bool = False) -> Dict[str, Any]:
    """A deck's JSON with the bookkeeping removed (see the module docstring).

    ``ignore_info`` also drops the deck's title, description and author.
    """
    d = json.loads(text)
    if d.get("format") == "skarstrom-deck":
        return _normalise_v2(d, ignore_info)
    root = dict(_root(text))
    if ignore_info:
        root.pop("System_Information", None)
    n = _Normaliser()
    for entry in root.get("Adsorbent_Directory", {}).get("Adsorbents", []):
        n.adsorbent_names[entry["key"]] = entry["value"]["Name"]
    for layer in root.get("Bed", {}).get("Layers", {}).get("Layers", []):
        n.layer_names[layer.get("ID")] = layer.get("Name")
    used = set()
    for layer in root.get("Bed", {}).get("Layers", {}).get("Layers", []):
        for x in layer.get("Composition", []):
            w = x["value"]["Value"] if isinstance(x["value"], dict) else x["value"]  # an expression (v5) or a number
            if w > 0:
                used.add(str(x["key"]))
    out = n.value(root)
    ads = out.get("Adsorbent_Directory", {}).get("Adsorbents", {})
    if isinstance(ads, dict):  # key adsorbents by name, not ID
        for key, a in ads.items():
            if key not in used:  # no layer holds it, so the engine never reads its adsorption models
                a.pop("Adsorption_Source", None)
        out["Adsorbent_Directory"]["Adsorbents"] = {v["Name"]: v for v in ads.values()}
    return out


def _close(a: Any, b: Any, rel: float) -> bool:
    if isinstance(a, bool) or isinstance(b, bool):
        return a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if math.isnan(a) and math.isnan(b):
            return True
        return a == b or abs(a - b) <= rel * max(abs(a), abs(b))
    return a == b


def diff(a: Any, b: Any, path: str = "", rel: float = 1e-12) -> List[Tuple[str, Any, Any]]:
    """Every (path, a, b) where two normalised decks differ."""
    out: List[Tuple[str, Any, Any]] = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k not in a or k not in b:
                out.append((f"{path}/{k}", a.get(k, "<missing>"), b.get(k, "<missing>")))
            else:
                out += diff(a[k], b[k], f"{path}/{k}", rel)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((f"{path}[len]", len(a), len(b)))
        for i, (x, y) in enumerate(zip(a, b)):
            out += diff(x, y, f"{path}[{i}]", rel)
    elif not _close(a, b, rel):
        out.append((path, a, b))
    return out


def without_lines(example: Any) -> Any:
    """An example deck with its values at each endpoint, not at named sources and sinks."""
    sim = example.load()
    for line in list(sim.lines):
        sim.edit.remove_line(line)
    return sim


def endpoint_alias(sim: Any, endpoint_id: int) -> str:
    """A name for an endpoint that survives renumbering: step, end, stream position."""
    for s in sim.describe()["steps"]:
        for loc in ("bottom", "top"):
            end = s[loc]
            if end.get("endpoint") == endpoint_id:
                return f"{s['name']}/{loc}"
            for i, st in enumerate(end.get("streams", [])):
                if st["endpoint"] == endpoint_id:
                    return f"{s['name']}/{loc}/{i}"
    return f"?{endpoint_id}"


def connections(sim: Any) -> set:
    return {frozenset((endpoint_alias(sim, a), endpoint_alias(sim, b))) for a, b in sim.describe()["connections"]}


def parameter_values(sim: Any) -> Dict[str, Any]:
    """Every registry value keyed by alias (display names, so independent of IDs).

    Zero entries of per-component maps where a missing component means 0
    (backflow mole fractions, adsorbed-phase heat capacities) are left out.
    """
    d = sim.describe()
    used = {i for layer in d["layers"] for i, frac in layer["composition"] if frac > 0}
    unused = tuple(f"adsorbent[{a['name']}].{m}" for a in d["adsorbents"] if a["id"] not in used
                   for m in ("isotherm", "kinetics", "heat_of_adsorption"))
    out = {}
    for p in sim.parameters():
        value = p.text if p.kind == "string" else p.value
        if value == 0 and any(s in p.alias for s in ZERO_DEFAULT_PATHS) and not p.alias.startswith("initial."):
            continue
        if unused and p.alias.startswith(unused):
            continue
        out[p.alias] = value
    return out


def parameter_diff(a: Any, b: Any, rel: float = 1e-12) -> List[Tuple[str, Any, Any]]:
    """Every (alias, a, b) where two simulations' registry values differ."""
    pa, pb = parameter_values(a), parameter_values(b)
    return [(k, pa.get(k, "<missing>"), pb.get(k, "<missing>")) for k in sorted(set(pa) | set(pb), key=str)
            if k not in pa or k not in pb or not _close(pa[k], pb[k], rel)]
