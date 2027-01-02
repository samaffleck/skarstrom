"""Skarstrom: pressure and temperature swing adsorption cycle simulation.

Load a deck (a JSON simulation file; :mod:`skarstrom.examples` holds the
bundled ones), change it, run it to cyclic steady state and read the results::

    import skarstrom
    from skarstrom import ureg as u                # pint's unit registry

    sim = skarstrom.examples.Perez2019_A.load()   # or skarstrom.Simulation("deck.json")
    sim.cycle.number_of_cycles = 20
    sim.steps["Feed"].time = 2 * u.min             # a step by name; a pint quantity...
    sim.steps["Feed"].set("time", 2, "min")        # ...or a number and its unit...
    sim.steps["Feed"].bottom.temperature = 298.15  # ...or a bare number, in SI (K, s, Pa, m, mol/s)
    sim.layers[0].length = 1.2 * u.m
    result = sim.run()
    print(result.status, result.css_cycle)
    for k in sim.kpis(cycle=-1):
        print(k.component, k.purity, k.recovery)
    y = sim.series("mole_fraction", "CarbonDioxide", location="top")
    y.time, y.values                               # NumPy arrays

Every value also has a stable string path (``sim["step[Feed].time"] = 120``)
for sweeps, the optimiser and the CLI; ``sim.parameters()`` lists them. A bare
number is always in SI units; see :mod:`skarstrom.units`. Full guide:
https://samaffleck.github.io/skarstrom/python/
"""

from __future__ import annotations

import functools
import json
import math
import os
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Mapping, NamedTuple, Optional, Sequence, Union

import numpy as np

from . import _core, calibration, examples, humidity, optimisation, sensitivity, units
from .calibration import CalibrationResult, calibrate
from .manifests import (
    check_unit,
    component_aliases,
    component_manifest,
    deck_view_schema,
    example_manifest,
    kpi_manifest,
    series_manifest,
    unit_display,
    unit_manifest,
    warning_manifest,
)
from .units import Quantity, ureg
from ._core import (
    AxialProfile,
    CSSRecord,
    CycleState,
    KPIRecord,
    OperatingLimitsReport,
    OperatingWarning,
    RunHealthCycle,
    RunHealthReport,
    RunHealthWarning,
    OutletCondensation,
    RunResult,
    StateCache,
    StepEndPressure,
    StepOperatingSummary,
    TimeSeries,
    WallDesignResult,
)
from ._example import Example
from .build import (
    Flow,
    KPIConfig,
    PolynomialPower,
    Profile,
    Pump,
    PumpStream,
    Stream,
    ValveStream,
    build_kinds,
    constant,
    exponential,
    linear,
    log_linear,
    double_exponential,
    mass_flow,
    molar_flow,
    polynomial_power,
    to_script,
    velocity,
    volumetric_flow,
)
from .model import (
    CSS,
    Adsorbent,
    Bed,
    BufferTank,
    Collection,
    Condensation,
    Cycle,
    EnergyBalance,
    EnergySource,
    Holdup,
    Endpoint,
    Reaction,
    Fluid,
    Info,
    InitialConditions,
    Isotherm,
    Kinetics,
    Layer,
    Line,
    NodeMap,
    Settings,
    Step,
    StepEnd,
    Valve,
    ValueMap,
    VoidRegion,
    Wall,
    WallFilm,
)
from . import build
from . import model as _model
from .edit import Editor, model_kinds

__version__: str = _core.__version__

__all__ = [
    "CalibrationResult",
    "calibrate",
    "calibration",
    "Adsorbent",
    "Reaction",
    "Editor",
    "model_kinds",
    "AxialProfile",
    "Bed",
    "BufferTank",
    "CSS",
    "CSSRecord",
    "CycleState",
    "OperatingLimitsReport",
    "OperatingWarning",
    "RunHealthCycle",
    "RunHealthReport",
    "RunHealthWarning",
    "StateCache",
    "StepOperatingSummary",
    "WallDesignResult",
    "Collection",
    "CoverageSeries",
    "Cycle",
    "EnergyBalance",
    "EnergySource",
    "ExperimentalData",
    "ExperimentalSeries",
    "Observable",
    "Endpoint",
    "Example",
    "Flow",
    "Fluid",
    "Condensation",
    "Holdup",
    "Info",
    "InitialConditions",
    "Isotherm",
    "KPIConfig",
    "KPIRecord",
    "StepEndPressure",
    "OutletCondensation",
    "Kinetics",
    "Layer",
    "Line",
    "NodeMap",
    "Parameter",
    "PolynomialPower",
    "Profile",
    "Pump",
    "PumpStream",
    "Quantity",
    "RunResult",
    "Settings",
    "Simulation",
    "Step",
    "StepEnd",
    "Stream",
    "TimeSeries",
    "Valve",
    "ValueMap",
    "ValveStream",
    "VoidRegion",
    "Wall",
    "WallFilm",
    "__version__",
    "adsorbent_library",
    "adsorbent_library_dir",
    "adsorbent_path",
    "build",
    "build_kinds",
    "bulk_variables",
    "dew_point",
    "check_unit",
    "component_aliases",
    "component_manifest",
    "deck_view_schema",
    "example_manifest",
    "kpi_manifest",
    "series_manifest",
    "unit_display",
    "unit_manifest",
    "warning_manifest",
    "component_variables",
    "per_adsorbent_variables",
    "reaction_variables",
    "constant",
    "evaluate_iast",
    "evaluate_isotherm",
    "examples",
    "exponential",
    "fit_isotherm",
    "humidity",
    "pure_fugacity_coefficient",
    "ideal_gas_heat_capacity",
    "ideal_gas_heat_capacity_reference",
    "ideal_gas_heat_capacity_source",
    "components_with_held_heat_capacity",
    "isotherm_kinds",
    "isotherm_parameters",
    "linear",
    "log_linear",
    "double_exponential",
    "mass_flow",
    "molar_flow",
    "polynomial_power",
    "stream_component_variables",
    "stream_variables",
    "to_script",
    "units",
    "ureg",
    "velocity",
    "volumetric_flow",
]

PathLike = Union[str, "os.PathLike[str]"]


@dataclass(frozen=True)
class Parameter:
    """One settable deck value, as listed by :meth:`Simulation.parameters`.

    ``path`` is the stable, ID-based address (it survives renames); ``alias``
    is the same address written with display names. Either can be passed to
    :meth:`Simulation.get` / :meth:`Simulation.set`.
    """

    path: str
    alias: str
    category: str
    subcategory: str
    name: str
    unit: str  # SI unit ("-" dimensionless); bare numbers are in this unit
    kind: str  # "real", "expression", "integer", "boolean" or "string"
    tunable: bool
    lower: float
    upper: float
    value: Union[float, bool, str]
    text: str
    unit_checked: bool = True  # False: a custom-unit user variable (units are not checked)
    choices: Sequence[str] = ()  # names of a model/mode switch's values (assign a name or its number)
    # "kg/m3" when the leaf (a composition of a liquid deck) also takes and gives a mass concentration
    # ("mg/L", "ng/L"), converted at the liquid reference state. *New in 0.19.*
    mass_unit: str = ""
    # LaTeX symbol (no $) of a model-kind parameter, from the docs ("q_{sat}"); "" when none. *New in 0.19.*
    symbol: str = ""

    @property
    def bounds(self) -> Optional[tuple]:
        """Suggested (lower, upper) search bounds, or None."""
        if math.isnan(self.lower) or math.isnan(self.upper):
            return None
        return (self.lower, self.upper)


def _data_dir() -> str:
    return os.path.join(os.path.dirname(__file__), "data")


def adsorbent_library_dir() -> str:
    """Directory of the curated adsorbent library shipped with the package.

    It holds ``library.json`` (the catalogue: citation, DOI and per-parameter
    provenance of every entry) and one adsorbent file per entry
    (``<key>.json``, a single serialised adsorbent).
    """
    return os.path.join(_data_dir(), "adsorbents")


def adsorbent_library() -> Dict[str, Any]:
    """The curated adsorbent library catalogue (``library.json``) as a dict.

    ``adsorbent_library()["materials"]`` maps each material id (e.g.
    ``"zeolite-13x"``) to its name, family and ``recommended`` entry key;
    ``["entries"]`` lists every adsorbent with its ``key``, ``label``,
    ``material_id``, ``variant``, components, sources and properties;
    ``["sources"]`` maps source ids to citations and DOIs.
    """
    with open(os.path.join(adsorbent_library_dir(), "library.json"), encoding="utf-8") as f:
        return json.load(f)


def _resolve_library_key(lib: Dict[str, Any], key: str) -> Dict[str, Any]:
    """The entry for an entry key, or a material's recommended entry for a
    material id or the alias of a removed entry (as ``AdsorbentLibrary::Resolve``)."""
    by_key = {e["key"]: e for e in lib["entries"]}
    if key in by_key:
        return by_key[key]
    for mid, mat in (lib.get("materials") or {}).items():
        if key == mid or key in (mat.get("aliases") or []):
            return by_key[mat["recommended"]]
    raise KeyError(f"no adsorbent or material {key!r} in the library")


def adsorbent_path(key: str) -> str:
    """Absolute path of one library adsorbent file.

    ``key`` is an entry key (``"zeolite_13x_streb2021"``) or a material id
    (``"zeolite-13x"``), which gives the material's recommended entry.
    """
    e = _resolve_library_key(adsorbent_library(), key)
    return os.path.join(adsorbent_library_dir(), e["file"])


_NUMERIC_KINDS = ("real", "expression")


@functools.lru_cache(maxsize=256)
def _dimensional(unit: str) -> bool:
    """Whether a parameter unit has a physical dimension (so a bare number is ambiguous)."""
    if unit in ("", "-"):
        return False
    try:
        return not units.parse(unit).dimensionless
    except ValueError:
        return True


def _is_mass_concentration(value: Any) -> bool:
    """True for a pint Quantity of mass per volume (``5 * u.mg / u.L``)."""
    try:
        return dict(value.to_base_units().dimensionality) == {"[mass]": 1, "[length]": -3}
    except Exception:  # pragma: no cover - not a pint quantity
        return False


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool)


class Observable:
    """What a dataset measures: the simulated quantity it is compared with
    (``adsim/solver/experimental_data.h``).

    ``variable`` is a bulk series name (:func:`bulk_variables`: ``"temperature"``,
    ``"pressure"``...), a component series name (:func:`component_variables`:
    ``"mole_fraction"``...; give ``component``) or a per-cycle KPI
    (``sensitivity.kpi_names()``: ``"purity"``, ``"recovery"``...; give the
    tracked ``component``). The kind (``"bulk"``, ``"component"``, ``"kpi"``) is
    inferred from the name unless ``kind`` is given.

    For a time series, ``location`` is ``"top"``, ``"bottom"`` or a position z
    [m] from the bottom of the column (a number, or a pint length), and
    ``cycle`` is the 0-based cycle (-1: the last logged one); x is time from
    the start of that cycle. For a KPI, x is the cycle number and the solver's
    0-based cycle index is ``x + cycle_offset`` (``cycle_offset=-1`` for
    1-based data).
    """

    __slots__ = ("kind", "variable", "component", "location", "z", "cycle", "cycle_offset")

    def __init__(self, variable: str, component: str = "", location: Any = "top", cycle: int = -1,
                 cycle_offset: int = 0, kind: Optional[str] = None) -> None:
        if kind is None:
            if variable in _core.bulk_variables():
                kind = "bulk"
            elif variable in _core.component_variables():
                kind = "component"
            elif variable in sensitivity.kpi_names():
                kind = "kpi"
            else:
                raise ValueError(f"unknown observable {variable!r}: not a bulk or component series name "
                                 "(skarstrom.bulk_variables(), skarstrom.component_variables()) or a KPI "
                                 "(skarstrom.sensitivity.kpi_names())")
        z = 0.0
        if isinstance(location, str):
            if location not in ("top", "bottom", "position"):
                raise ValueError(f"location must be 'top', 'bottom' or a position z [m]; got {location!r}")
        else:
            z = units._quantity_to(location, "m", "location") if units.is_quantity(location) else float(location)
            location = "position"
        for name, value in (("kind", kind), ("variable", variable), ("component", component or ""),
                            ("location", location), ("z", z), ("cycle", int(cycle)),
                            ("cycle_offset", int(cycle_offset))):
            object.__setattr__(self, name, value)

    def __setattr__(self, name: str, value: Any) -> None:
        raise AttributeError("Observable is immutable; make a new one")

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> Optional["Observable"]:
        """The binding of the engine's dict form (``None`` for kind ``"none"``)."""
        if d.get("kind", "none") == "none":
            return None
        loc = d.get("z", 0.0) if d.get("location") == "position" else d.get("location", "top")
        return cls(d["variable"], d.get("component", ""), loc, d.get("cycle", -1), d.get("cycle_offset", 0),
                   kind=d["kind"])

    def to_dict(self) -> Dict[str, Any]:
        return {name: getattr(self, name) for name in self.__slots__}

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Observable) and self.to_dict() == other.to_dict()

    def __hash__(self) -> int:
        return hash(tuple(self.to_dict().values()))

    def __repr__(self) -> str:
        args = [repr(self.variable)]
        if self.component:
            args.append(f"component={self.component!r}")
        if self.kind == "kpi":
            if self.cycle_offset:
                args.append(f"cycle_offset={self.cycle_offset}")
        else:
            args.append(f"location={self.z!r}" if self.location == "position" else f"location={self.location!r}")
            if self.cycle != -1:
                args.append(f"cycle={self.cycle}")
        return f"Observable({', '.join(args)})"


ObservableLike = Union[Observable, Mapping[str, Any], None]


def _observable_dict(observable: ObservableLike, x_unit: Optional[str], y_unit: Optional[str],
                     uncertainty: Optional[Sequence[float]], weight: Optional[float],
                     base: Optional[Mapping[str, Any]] = None, sim: Optional["Simulation"] = None) -> Dict[str, Any]:
    """The engine's binding dict: the observable, units, uncertainty and weight
    (``None`` keeps the value in ``base``, the dataset's current binding). With
    ``sim``, a component given by formula or alias ("CO2") takes the deck's name."""
    d: Dict[str, Any] = dict(base) if base else {}
    d.pop("si_unit", None)
    d.pop("x_axis", None)
    if isinstance(observable, Mapping):
        observable = Observable.from_dict({"kind": None, **observable})  # kind inferred when absent
        if observable is None:
            d["kind"] = "none"
    if isinstance(observable, Observable):
        d.update(observable.to_dict())
    elif observable is not None:
        raise TypeError(f"observable must be an Observable, a dict or None; got {observable!r}")
    if x_unit is not None:
        d["x_unit"] = x_unit
    if y_unit is not None:
        d["y_unit"] = y_unit
    if uncertainty is not None:
        d["uncertainty"] = [float(v) for v in uncertainty]
    if weight is not None:
        d["weight"] = float(weight)
    if sim is not None and d.get("component"):
        try:
            d["component"] = sim._component(d["component"])
        except KeyError:
            pass  # the engine names the problem
    return {k: v for k, v in d.items() if v is not None}


class ExperimentalSeries:
    """One set of measured (x, y) points stored in the deck, and what they measure.

    ``observable`` (an :class:`Observable`, or ``None`` when not bound),
    ``x_unit``, ``y_unit``, ``uncertainty`` and ``weight`` are written back to
    the deck when assigned. The points are kept as measured, in ``x_unit``
    (a time unit, or ``"cycle"`` for a KPI) and ``y_unit`` (empty: the
    observable's SI unit, ``si_unit``).
    """

    def __init__(self, name: str, x: np.ndarray, y: np.ndarray, x_label: str = "", y_label: str = "",
                 binding: Optional[Mapping[str, Any]] = None, _owner: Optional["ExperimentalData"] = None,
                 _index: Optional[int] = None) -> None:
        self.name = name
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.x_label = x_label
        self.y_label = y_label
        self._binding: Dict[str, Any] = dict(binding) if binding else {"kind": "none", "x_unit": "s", "y_unit": "",
                                                                        "uncertainty": None, "weight": 1.0}
        self._owner = _owner
        self._index = _index

    # -- the binding (read; write-through when the series is in a deck) --------
    def _rebind(self, **changes: Any) -> None:
        sim = self._owner._sim if self._owner is not None else None
        d = _observable_dict(changes.pop("observable", None), base=self._binding, sim=sim, **{
            k: changes.get(k) for k in ("x_unit", "y_unit", "uncertainty", "weight")})
        if "unbind" in changes:
            d["kind"] = "none"
        if self._owner is not None and self._index is not None:
            self._owner._sim._sim.set_experimental_data_binding(self._index, d)
            self._binding = dict(self._owner._sim._sim.experimental_data()[self._index]["observable"])
        else:
            self._binding = d

    def bind(self, observable: ObservableLike, x_unit: Optional[str] = None, y_unit: Optional[str] = None,
             uncertainty: Optional[Sequence[float]] = None, weight: Optional[float] = None) -> "ExperimentalSeries":
        """Set the observable and, in the same change, any of the units,
        uncertainty and weight (``None`` keeps a value): needed when the new
        observable has another dimension than the current ``y_unit``.
        ``observable=None`` unbinds. Returns the series."""
        changes: Dict[str, Any] = {"x_unit": x_unit, "y_unit": y_unit, "uncertainty": uncertainty, "weight": weight}
        if observable is None:
            changes["unbind"] = True
        else:
            changes["observable"] = observable
        self._rebind(**changes)
        return self

    @property
    def observable(self) -> Optional[Observable]:
        return Observable.from_dict(self._binding)

    @observable.setter
    def observable(self, value: ObservableLike) -> None:
        if value is None:
            self._rebind(unbind=True)
        else:
            self._rebind(observable=value)

    @property
    def x_unit(self) -> str:
        return self._binding.get("x_unit", "s")

    @x_unit.setter
    def x_unit(self, value: str) -> None:
        self._rebind(x_unit=value)

    @property
    def y_unit(self) -> str:
        return self._binding.get("y_unit", "")

    @y_unit.setter
    def y_unit(self, value: str) -> None:
        self._rebind(y_unit=value)

    @property
    def si_unit(self) -> str:
        """The observable's SI unit (empty when not bound)."""
        return self._binding.get("si_unit", "")

    @property
    def uncertainty(self) -> Optional[np.ndarray]:
        u = self._binding.get("uncertainty")
        return None if u is None else np.asarray(u, dtype=float)

    @uncertainty.setter
    def uncertainty(self, value: Optional[Sequence[float]]) -> None:
        self._rebind(uncertainty=[] if value is None else value)

    @property
    def weight(self) -> float:
        return float(self._binding.get("weight", 1.0))

    @weight.setter
    def weight(self, value: float) -> None:
        self._rebind(weight=value)

    # -- the simulation side ------------------------------------------------------
    def simulated(self, sim: "Simulation") -> tuple:
        """The simulated counterpart of these points after ``sim`` ran: ``(x, y)``
        NumPy arrays in this dataset's units (time from the cycle start in
        ``x_unit``, or the cycle number for a KPI; y in ``y_unit``). Requires an
        :attr:`observable`."""
        if self.observable is None:
            raise ValueError(f"dataset {self.name!r} is not bound to an observable; set .observable first")
        return sim._sim.simulated_dataset(self.name, self.x.tolist(), self.y.tolist(), self._engine_binding(sim))

    def compare(self, x: Any, y: Any = None, normalise: Optional[float] = None) -> Dict[str, float]:
        """Compare these points with a simulation.

        ``compare(sim)``: the engine extracts the bound observable from ``sim``'s
        last run (:meth:`simulated`) and compares in this dataset's units.
        Returns ``rmse``, ``nrmse`` (RMSE over the range of the measured y),
        ``max_abs_error``, ``points`` (measured points compared; a time series is
        interpolated at the measured times it covers, a KPI matched by cycle)
        and ``weighted_sse`` (``weight * sum((r / uncertainty)**2)``).

        ``compare(x, y)``: a simulated curve given directly (e.g. a
        :class:`TimeSeries`'s ``time`` and ``values``), interpolated linearly at
        the measured x it covers; ``nrmse`` is the RMSE over ``normalise``
        (default: the range of the measured y).
        """
        if y is None and isinstance(x, Simulation):
            if self.observable is None:
                raise ValueError(f"dataset {self.name!r} is not bound to an observable; set .observable first")
            return dict(x._sim.compare_dataset(self.name, self.x.tolist(), self.y.tolist(), self._engine_binding(x)))
        if y is None:
            raise TypeError("compare takes a Simulation, or the simulated x and y")
        xs = np.asarray(x, dtype=float)
        ys = np.asarray(y, dtype=float)
        inside = (self.x >= xs.min()) & (self.x <= xs.max())
        if not inside.any():
            raise ValueError(f"the simulated x range [{xs.min()}, {xs.max()}] does not cover '{self.name}'")
        err = np.interp(self.x[inside], xs, ys) - self.y[inside]
        rmse = float(np.sqrt(np.mean(err**2)))
        scale = float(normalise) if normalise is not None else float(np.ptp(self.y))
        return {"rmse": rmse, "nrmse": rmse / scale if scale > 0 else math.nan,
                "max_abs_error": float(np.max(np.abs(err))), "points": int(inside.sum())}

    def _engine_binding(self, sim: Optional["Simulation"] = None) -> Dict[str, Any]:
        return _observable_dict(None, None, None, None, None, base=self._binding, sim=sim)

    def __repr__(self) -> str:
        bound = f", observable={self.observable!r}" if self.observable is not None else ""
        return f"<ExperimentalSeries {self.name!r}: {len(self.x)} points{bound}>"


class ExperimentalData:
    """Measured data stored in the deck (``sim.experimental_data``): breakthrough
    curves, temperature histories, KPIs per cycle... It is saved with the deck,
    so a case and the data it is checked against travel together. Each dataset
    can record what it measures (its :class:`Observable`), so
    ``dataset.compare(sim)`` needs no further description.

    Index by name or position; ``add``, ``load_csv``, ``remove`` and ``clear``
    change it.
    """

    def __init__(self, sim: "Simulation") -> None:
        self._sim = sim

    def _all(self) -> List[ExperimentalSeries]:
        return [ExperimentalSeries(d["name"], np.asarray(d["x"]), np.asarray(d["y"]), d["x_label"], d["y_label"],
                                   d["observable"], _owner=self, _index=i)
                for i, d in enumerate(self._sim._sim.experimental_data())]

    def add(self, name: str, x: Sequence[float], y: Sequence[float], x_label: str = "", y_label: str = "",
            observable: ObservableLike = None, x_unit: Optional[str] = None, y_unit: Optional[str] = None,
            uncertainty: Optional[Sequence[float]] = None, weight: Optional[float] = None) -> ExperimentalSeries:
        """Store a set of points.

        ``x_label`` and ``y_label`` describe the columns (e.g. ``"time [s]"``).
        ``observable`` (an :class:`Observable`) says what they measure;
        ``x_unit`` (a time unit, default ``"s"``) and ``y_unit`` (default: the
        observable's SI unit) the units they are in; ``uncertainty`` a per-point
        standard deviation in ``y_unit`` and ``weight`` the dataset's weight in
        a fit. The engine checks the binding against the deck (ValueError).
        """
        binding = _observable_dict(observable, x_unit, y_unit, uncertainty, weight, sim=self._sim)
        self._sim._sim.add_experimental_data(name, [float(v) for v in x], [float(v) for v in y], x_label, y_label,
                                             binding)
        return self[-1]

    def load_csv(self, path: PathLike, name: Optional[str] = None, x_column: Union[int, str] = 0,
                 y_column: Union[int, str] = 1, delimiter: Optional[str] = None, observable: ObservableLike = None,
                 x_unit: Optional[str] = None, y_unit: Optional[str] = None,
                 uncertainty_column: Union[int, str, None] = None,
                 weight: Optional[float] = None) -> ExperimentalSeries:
        """Read two columns of a delimited text file (comma, semicolon, tab or
        whitespace; a header row is detected and gives the labels).

        Columns are chosen by position or by header name. ``name`` defaults to
        the file name without its extension. ``uncertainty_column`` reads a
        per-point standard deviation; ``observable``, ``x_unit``, ``y_unit`` and
        ``weight`` are as in :meth:`add`.
        """
        import csv

        text = open(os.fspath(path), newline="").read()
        if delimiter is None:
            try:
                delimiter = csv.Sniffer().sniff(text.splitlines()[0], delimiters=",;\t ").delimiter
            except (csv.Error, IndexError):
                delimiter = ","
        rows = [r for r in csv.reader(text.splitlines(), delimiter=delimiter, skipinitialspace=True) if r]

        def number(cell: str) -> Optional[float]:
            try:
                return float(cell)
            except ValueError:
                return None

        header = rows[0] if rows and any(number(c) is None for c in rows[0]) else None
        body = rows[1:] if header else rows

        def index(column: Union[int, str]) -> int:
            if isinstance(column, int):
                return column
            if header is None or column not in header:
                raise KeyError(f"no column {column!r} in {os.fspath(path)}")
            return header.index(column)

        cols = [index(x_column), index(y_column)]
        if uncertainty_column is not None:
            cols.append(index(uncertainty_column))
        pts = [tuple(number(r[i]) for i in cols) for r in body if len(r) > max(cols)]
        pts = [p for p in pts if all(v is not None for v in p)]
        if not pts:
            raise ValueError(f"no numeric rows in {os.fspath(path)}")
        label = (lambda i: header[i] if header else "")
        return self.add(name or os.path.splitext(os.path.basename(os.fspath(path)))[0],
                        [p[0] for p in pts], [p[1] for p in pts], label(cols[0]), label(cols[1]),
                        observable=observable, x_unit=x_unit, y_unit=y_unit,
                        uncertainty=[p[2] for p in pts] if uncertainty_column is not None else None, weight=weight)

    def remove(self, key: Union[int, str]) -> None:
        """Delete one set (by name or position)."""
        self._sim._sim.remove_experimental_data(self._index(key))

    def clear(self) -> None:
        for _ in range(len(self)):
            self._sim._sim.remove_experimental_data(0)

    def names(self) -> List[str]:
        return [s.name for s in self._all()]

    def _index(self, key: Union[int, str]) -> int:
        items = self._all()
        if isinstance(key, int):
            if not -len(items) <= key < len(items):
                raise IndexError(f"experimental data has {len(items)} sets")
            return key % len(items)
        for i, s in enumerate(items):
            if s.name == key:
                return i
        raise KeyError(f"no experimental data named {key!r}; have {[s.name for s in items]}")

    def __getitem__(self, key: Union[int, str]) -> ExperimentalSeries:
        return self._all()[self._index(key)]

    def __iter__(self):
        return iter(self._all())

    def __len__(self) -> int:
        return len(self._sim._sim.experimental_data())

    def __contains__(self, name: object) -> bool:
        return name in self.names()

    def compare(self, sim: "Simulation") -> Dict[str, Dict[str, float]]:
        """``compare(sim)`` of every bound dataset, by name."""
        return {s.name: s.compare(sim) for s in self._all() if s.observable is not None}

    def __repr__(self) -> str:
        def row(s: ExperimentalSeries) -> str:
            what = f" -> {s.observable!r}" if s.observable is not None else ""
            return f"  {s.name!r}: {len(s.x)} points ({s.x_label or 'x'} vs {s.y_label or 'y'}){what}"
        rows = [row(s) for s in self._all()]
        return "<experimental data" + (":\n" + "\n".join(rows) if rows else ": none") + ">"



class CoverageSeries(NamedTuple):
    """:meth:`Simulation.coverage`: ``time`` [s] and ``values`` (theta [-]) as NumPy arrays,
    the ``component``, the ``adsorbent`` label and the ``reference_capacity`` [mol/kg] used.
    *New in 0.19.*"""

    time: Any
    values: Any
    component: str
    adsorbent: str
    reference_capacity: float

class Simulation:
    """One deck and its solver.

    ``Simulation(deck)`` accepts a path to a deck file, an :class:`Example`
    (``skarstrom.examples.Perez2019_A``), the deck's JSON text, or nothing (an
    empty deck, mainly useful with :meth:`load`).

    The deck's parts are objects: :attr:`steps`, :attr:`layers`,
    :attr:`adsorbents`, :attr:`variables`, :attr:`cycle`, :attr:`bed`,
    :attr:`wall`, :attr:`settings`, :attr:`css`, :attr:`energy_balance` and
    :attr:`info` (see :mod:`skarstrom.model`). Every value also has a string
    path for :meth:`get` / :meth:`set` and ``sim[path]``.

    With ``require_units=True`` a bare number for a dimensional parameter is
    rejected (``TypeError``): every time, temperature, pressure... must carry
    its unit (``2 * ureg.minute``, ``set(path, 2, unit="min")``).
    """

    def __init__(self, deck: Optional[Union[PathLike, str, Example]] = None, require_units: bool = False) -> None:
        self._sim = _core.Simulation()
        self._index_cache: Optional[_model._Index] = None
        self._epoch = 0  # bumped by every structural change; deck objects re-read themselves
        self.require_units = require_units
        if deck is not None:
            text = os.fspath(deck)
            if text.lstrip().startswith("{"):
                self._sim.load_json(text)
            else:
                self._sim.load(text)

    # ---- deck --------------------------------------------------------------
    @classmethod
    def from_file(cls, path: PathLike, require_units: bool = False) -> "Simulation":
        sim = cls(require_units=require_units)
        sim._sim.load(os.fspath(path))
        return sim

    @classmethod
    def from_json(cls, text: str, require_units: bool = False) -> "Simulation":
        sim = cls(require_units=require_units)
        sim._sim.load_json(text)
        return sim

    def load(self, path: PathLike) -> None:
        self._sim.load(os.fspath(path))
        self._invalidate()

    def save(self, path: PathLike) -> None:
        """Write the deck (with any parameter changes) as a deck file.

        The file is deck file format version 8, keyed on the parameter
        registry (docs/deck-file-format.md). The deck is not modified, two
        saves give the same bytes, and a save after a run writes the same
        bytes as a save before it (the run's results are not saved). An engine
        before 0.30 cannot read the file.
        """
        self._sim.save(os.fspath(path))

    def to_json(self) -> str:
        """The deck as deck file format version 8 text: the bytes ``save`` writes."""
        return self._sim.to_json()

    def copy(self) -> "Simulation":
        """An independent copy of the deck (results are not copied)."""
        return Simulation.from_json(self.to_json(), require_units=self.require_units)

    def check(self) -> tuple:
        """(ok, message): evaluates every expression and runs the deck checks."""
        return self._sim.check()

    # ---- the deck as objects ---------------------------------------------------
    def _index(self) -> "_model._Index":
        if self._index_cache is None:
            self._index_cache = _model._Index(self.parameters(), self._sim.steps, self._sim.streams())
        return self._index_cache

    def _invalidate(self) -> None:
        self._index_cache = None
        self._epoch += 1

    @property
    def edit(self) -> Editor:
        """Structural edits with the engine's cascades: ``sim.edit.add_step()``,
        ``sim.edit.set_stream_kind("Feed", "bottom", 0, "valve")`` (see :mod:`skarstrom.edit`)."""
        return Editor(self)

    @property
    def steps(self) -> Collection[Step]:
        """The cycle's steps in order: ``sim.steps["Feed"]``, ``sim.steps[0]``."""
        return _model._steps(self)

    @property
    def lines(self) -> Collection[Line]:
        """The cycle's named sources and sinks: ``sim.lines["Feed"].pressure``. *New in 0.29.*"""
        return _model._lines(self)

    @property
    def layers(self) -> Collection[Layer]:
        """The bed's adsorbent layers, feed end first."""
        return _model._layers(self)

    @property
    def adsorbents(self) -> Collection[Adsorbent]:
        """The adsorbents the layers use: ``sim.adsorbents["13X"].isotherm["CO2"].b1``."""
        return _model._adsorbents(self)

    @property
    def variables(self) -> ValueMap:
        """User variables by name (the names expressions refer to)."""
        return _model._variables(self)

    @property
    def cycle(self) -> Cycle:
        """Cycle-level values: number of cycles, total cycle time."""
        return _model._group(self, Cycle, "cycle")

    @property
    def bed(self) -> Bed:
        """Column geometry and ambient temperature."""
        return _model._group(self, Bed, "bed")

    @property
    def wall(self) -> Wall:
        """Column wall properties."""
        return _model._group(self, Wall, "wall")

    @property
    def settings(self) -> Settings:
        """Integrator and logging settings."""
        return _model._group(self, Settings, "settings")

    @property
    def css(self) -> CSS:
        """Cyclic-steady-state detection settings."""
        return _model._group(self, CSS, "css")

    @property
    def energy_balance(self) -> EnergyBalance:
        """Energy-balance switches (isothermal or not)."""
        return _model._group(self, EnergyBalance, "energy_balance")

    @property
    def initial_conditions(self) -> InitialConditions:
        """The state of the bed at the start of the first cycle."""
        return _model._group(self, InitialConditions, "initial")

    @property
    def fluid(self) -> Fluid:
        """Gas and adsorbed-phase properties (adsorbed-phase heat capacity, heat of adsorption convention)."""
        return _model._group(self, Fluid, "fluid")

    @property
    def condensation(self) -> Condensation:
        """Condensation models: ``condensation.wall_film`` (a static liquid film on the inner wall) and
        ``condensation.holdup`` (an immobile liquid hold-up on the solid)."""
        return _model._group(self, Condensation, "condensation")

    @property
    def experimental_data(self) -> ExperimentalData:
        """Measured data stored in the deck (see :class:`ExperimentalData`)."""
        return ExperimentalData(self)

    @property
    def kpi(self) -> KPIConfig:
        """KPI configuration: ``sim.kpi.track("CO2", feed=[...], product=[...])``."""
        return KPIConfig(self)

    @property
    def cost(self) -> "_model.CostData":
        """The cost estimate's values (``cost.*``)."""
        return _model._group(self, _model.CostData, "cost")

    @property
    def emissions(self) -> "_model.Emissions":
        """The emission factors of the net CO2 removal (``emissions.*``). *New in 0.20.*"""
        return _model._group(self, _model.Emissions, "emissions")

    @property
    def study_settings(self) -> "_model.StudySettings":
        """Settings of the deck's sensitivity study (``sensitivity.*``)."""
        return _model._group(self, _model.StudySettings, "sensitivity")

    @property
    def lifetime(self) -> "_model.LifetimeSettings":
        """Settings of a lifetime run (``lifetime.*``, :meth:`run_lifetime`). *New in 0.20.*"""
        return _model._group(self, _model.LifetimeSettings, "lifetime")

    @property
    def kpi_tracked(self) -> "_model.ValueMap":
        """Whether each component's KPIs are computed: ``sim.kpi_tracked["CO2"] = True`` (``kpi[C].tracked``)."""
        return _model._kpi_tracked(self)

    @property
    def reaction_kpi(self) -> "_model.ReactionKPI":
        """The reaction KPIs' configuration: ``sim.reaction_kpi.key_reactant = "Methane"``,
        ``sim.reaction_kpi.product["Hydrogen"] = True``, ``sim.reaction_kpi.basis`` (``kpi.reaction.*``)."""
        return _model._reaction_kpi(self)

    @property
    def kpi_settings(self) -> "_model.KPISettings":
        """The KPI settings that are not per component: ``sim.kpi_settings.breakthrough_fraction = 0.05``
        (``kpi.breakthrough_fraction``, the carbon use rate's breakthrough fraction; *New in 0.19*) and the
        plant-size inputs ``sim.kpi_settings.plant.feed_flow = 6500`` (``kpi.plant.*``; *New in 0.32*)."""
        return _model._kpi_settings(self)

    @property
    def info(self) -> Info:
        """Title, description and author of the deck."""
        return _model._group(self, Info, "info")

    # ---- parameters by path ------------------------------------------------------
    def parameters(self, tunable_only: bool = False, search: Optional[str] = None) -> List[Parameter]:
        """Every settable parameter of this deck.

        ``tunable_only`` keeps the numeric model values the optimiser may vary
        (each with suggested bounds). ``search`` keeps entries whose path,
        alias or name contains the text (case-insensitive).
        """
        out = [Parameter(**d) for d in self._sim.parameters(tunable_only)]
        if search:
            s = search.lower()
            out = [p for p in out if s in p.path.lower() or s in p.alias.lower() or s in p.name.lower()]
        return out

    def get(self, path: str, unit: Optional[str] = None) -> Union[float, int, str]:
        """A parameter's value: float in its SI unit (or converted to ``unit``),
        int for integers, bool for switches, str for text.

        Raises KeyError for a path the deck does not have.
        """
        try:
            value = self._sim.get(path)
        except IndexError as e:
            raise KeyError(str(e)) from None
        if unit is None:
            return value
        info = self._index().find(path)
        if info is None or info.kind not in _NUMERIC_KINDS or not info.unit_checked:
            raise TypeError(f"{path} has no unit to convert from")
        if info.mass_unit:  # a composition of a liquid deck: also a mass concentration
            return self._sim.get_in_unit(path, unit)
        return units.convert(float(value), info.unit, unit)

    def get_text(self, path: str) -> str:
        """A parameter's text: the expression for expression parameters."""
        try:
            return self._sim.get_text(path)
        except IndexError as e:
            raise KeyError(str(e)) from None

    def set(self, path: str, value: Union[float, int, str, Any], unit: Optional[str] = None) -> None:
        """Set a parameter.

        * a number is in the parameter's SI unit (``unit="min"`` says otherwise);
        * a pint Quantity is converted with pint;
        * a string is an expression of user variables (``"2*feed_time"``), a
          deck-syntax quantity (``"2 [min]"``, also ``"2 min"``), or the text
          of a text parameter.

        A unit of the wrong dimension raises ValueError, as does an invalid
        expression (the old value is kept).
        """
        info = self._index().find(path)
        try:
            self._set(path, info, value, unit)
        except IndexError as e:
            raise KeyError(str(e)) from None
        if info is None or info.kind not in _NUMERIC_KINDS:
            self._invalidate()  # a model switch or a renamed object can change the deck's structure

    def _set(self, path: str, info: Optional[Parameter], value: Any, unit: Optional[str]) -> None:
        if isinstance(value, bool):
            value = int(value)
        if unit is not None:
            if not _is_number(value):
                raise TypeError(f"unit= gives the unit of a plain number; got {type(value).__name__} for {path}")
            self._sim.set_text(path, f"{float(value)!r} [{unit}]")
        elif units.is_quantity(value):
            if info is None:
                raise KeyError(f"unknown parameter: {path}")
            if info.kind not in _NUMERIC_KINDS:
                raise TypeError(f"{path} is {info.kind}, not a dimensional value")
            if info.mass_unit and _is_mass_concentration(value):
                # A mass concentration of a liquid deck's composition: the engine converts it.
                number = units._quantity_to(value, info.mass_unit, path)
                self._sim.set_text(path, f"{number!r} [{info.mass_unit}]")
                return
            if info.unit_checked:
                number = units._quantity_to(value, info.unit, path)
            else:
                number = float(value.to_base_units().magnitude)
            self._sim.set_value(path, number)
        elif isinstance(value, str):
            if self.require_units and info is not None and self._needs_unit(info):
                try:
                    float(value)
                except ValueError:
                    pass
                else:
                    raise TypeError(self._unit_required(info, value))
            self._sim.set_text(path, value)
        elif _is_number(value):
            if self.require_units and info is not None and self._needs_unit(info):
                raise TypeError(self._unit_required(info, value))
            self._sim.set_value(path, float(value))
        else:
            raise TypeError(f"cannot set {path} to a {type(value).__name__}")

    @staticmethod
    def _needs_unit(info: Parameter) -> bool:
        return info.kind in _NUMERIC_KINDS and info.unit_checked and _dimensional(info.unit)

    @staticmethod
    def _unit_required(info: Parameter, value: Any) -> str:
        return (f"{info.path} is a {units.dimension_name(info.unit)} [{info.unit}]; with require_units=True "
                f"give the unit, e.g. '{value} {info.unit}' or set(..., unit='{info.unit}')")

    def update(self, values: Mapping[str, Union[float, int, str, Any]]) -> None:
        """Set several parameters: ``sim.update({"step[1].time": 50 * ureg.s, ...})``."""
        for k, v in values.items():
            self.set(k, v)

    def __getitem__(self, path: str) -> Union[float, int, str]:
        return self.get(path)

    def __setitem__(self, path: str, value: Union[float, int, str, Any]) -> None:
        self.set(path, value)

    def calibrate(self, parameters: Sequence[Any], datasets: Optional[Sequence[Any]] = None,
                  **options: Any) -> "CalibrationResult":
        """Fit ``parameters`` to this deck's measured ``datasets`` (default: every
        dataset bound to an observable). Shorthand for
        ``skarstrom.calibrate(skarstrom.calibration.Case(sim, datasets), parameters, **options)``;
        see :func:`skarstrom.calibrate` for the parameters and options. The deck
        is not changed: ``result.apply()`` writes the estimates into it."""
        return calibration.calibrate(calibration.Case(self, datasets), parameters, **options)

    # ---- run -------------------------------------------------------------------
    def run(
        self,
        cycles: Optional[int] = None,
        progress: Optional[Callable[[Dict[str, Any]], Optional[bool]]] = None,
        log_level: str = "low",
        on_message: Optional[Callable[[str, str], None]] = None,
        initial_state: Optional[CycleState] = None,
    ) -> RunResult:
        """Run the deck (blocking) and return the run summary.

        ``cycles`` overrides the deck's number of cycles. ``progress`` is
        called after every step with a dict (cycle, step, total_cycles,
        total_steps, fraction); return False to cancel. ``on_message`` gets
        the solver's messages up to ``log_level`` ("low", "medium", "high").
        Ctrl-C cancels the run and raises KeyboardInterrupt.

        ``initial_state`` (a :class:`CycleState`, e.g. a previous run's
        :meth:`final_state`) starts this run from that state instead of the
        initial conditions, for this run only (see :meth:`set_initial_state`
        for every later run). A state on other cells per layer is remapped
        onto this deck's grid and its histories are stretched onto changed
        step times (:meth:`prepare_state`); one that does not fit (other
        components, layers or steps) fails the run with the reason.

        The result's ``healthy`` is False when a run-health check fired after
        a cycle (the gas mole fractions not summing to 1, a cycle mole balance
        that stays open, many rejected integrator steps, a log too short for
        the diagnostics); ``warnings`` lists them (:class:`RunHealthWarning`:
        ``code``, ``value``, ``threshold``, ``cycle``, ``step``, ``suspects``,
        ``hint``). The status and results are unchanged; see docs/run-health.md.
        """
        return self._sim.run(cycles, progress, log_level, on_message, initial_state)

    # ---- cycle state: restart, warm start, the cycle map ------------------------------
    @property
    def has_final_state(self) -> bool:
        """True when the last run completed (or reached CSS) and kept its final state."""
        return self._sim.has_final_state

    def final_state(self) -> CycleState:
        """The state at the end of the last completed run (a :class:`CycleState`).

        It holds everything the next cycle depends on: the DAE unknowns
        (``.y``, ``.yp``; ``.differential`` is the part the next cycle reads),
        every endpoint's logged history (what connected inlets replay) and the
        buffer-tank summaries, plus the deck structure it belongs to. It lives
        for the session only and is never saved in the deck. Raises
        RuntimeError when there is none (no run yet, or the run failed).
        """
        return self._sim.final_state()

    def run_cycle(
        self,
        state: Optional[CycleState] = None,
        progress: Optional[Callable[[Dict[str, Any]], Optional[bool]]] = None,
        log_level: str = "low",
        on_message: Optional[Callable[[str, str], None]] = None,
    ) -> RunResult:
        """Run exactly one cycle from ``state`` (the deck's number of cycles is unchanged).

        Without ``state``: from the last run's final state if there is one,
        else the warm-start state, else the initial conditions, so repeated
        calls step the cycle map. Afterwards :meth:`final_state` is the map
        applied to ``state``.
        """
        return self._sim.run_cycle(state, progress, log_level, on_message)

    def set_initial_state(self, state: CycleState) -> None:
        """Warm start: later runs start from ``state`` instead of the initial conditions.

        Stays set until :meth:`clear_initial_state` or :meth:`load`. The deck's
        CSS minimum number of cycles counts the cycles behind the state, so a
        run from a state at CSS stops as soon as the consecutive-cycles rule
        holds. Raises ValueError with the reason when the state does not fit
        the deck (see :meth:`check_state`).
        """
        self._sim.set_initial_state(state)

    def warm_start(self, state: Optional[CycleState] = None) -> CycleState:
        """Set the warm-start state to ``state`` or, by default, this run's final state; return it."""
        state = self.final_state() if state is None else state
        self.set_initial_state(state)
        return state

    def clear_initial_state(self) -> None:
        """Start later runs from the deck's initial conditions again."""
        self._sim.clear_initial_state()

    @property
    def initial_state(self) -> Optional[CycleState]:
        """The warm-start state, or None."""
        return self._sim.initial_state

    def prepare_state(self, state: CycleState) -> tuple:
        """``(state, note)``: ``state`` as a run of this deck would start from it.

        Remapped onto this deck's cells per layer (conservatively: every
        component's inventory in every layer is kept) and with its endpoint
        histories stretched onto changed step times; ``note`` says what was
        done ('' when nothing). Raises ValueError when the state does not fit.
        """
        return self._sim.prepare_state(state)

    def check_state(self, state: CycleState) -> str:
        """Why ``state`` cannot start a run of this deck ('' when it can).

        Refused: other components, layers or void regions, or another step or
        endpoint structure. Other cells per layer and changed step times are
        fine (see :meth:`prepare_state`). A different DAE layout (e.g. another
        energy balance) is found when the run starts and fails it with the
        reason.
        """
        return self._sim.check_state(state)

    @property
    def last_result(self) -> RunResult:
        return self._sim.last_result

    @property
    def messages(self) -> List[tuple]:
        """Solver messages of the last run as (level, text) pairs."""
        return self._sim.messages

    # ---- structural edits ---------------------------------------------------------
    # ---- building from scratch (skarstrom.build) --------------------------------------
    @classmethod
    def new(cls, title: str = "", description: str = "", author: str = "",
            require_units: bool = False) -> "Simulation":
        """An empty deck to build in code: add components, adsorbents, layers and steps."""
        sim = cls(require_units=require_units)
        for key, value in (("title", title), ("description", description), ("author", author)):
            if value:
                sim.set(f"info.{key}", value)
        return sim

    def _build(self, op: str, *args: Any) -> Any:
        try:
            result = self._sim.build(op, list(args))
        finally:
            self._invalidate()
        return result

    def _component(self, name: str) -> str:
        return _model._resolve_key(name, self.components, "components")

    def _adsorbent_id(self, adsorbent: Any) -> int:
        if isinstance(adsorbent, Adsorbent):
            return adsorbent.id
        if isinstance(adsorbent, int):
            return adsorbent
        return self.adsorbents[adsorbent].id

    def _layer_id(self, layer: Any) -> int:
        if isinstance(layer, Layer):
            return layer.id
        if isinstance(layer, int):
            return layer
        return self.layers[layer].id

    def _endpoint(self, endpoint_id: int) -> Endpoint:
        return _model._endpoint(self, endpoint_id)

    def describe(self) -> Dict[str, Any]:
        """The deck's structure: the model kind of every object, how each step end is set up,
        connections and KPI endpoints (endpoint IDs). Values are in :meth:`parameters`."""
        return self._sim.describe()

    def deck_view(self) -> Dict[str, Any]:
        """The deck view: the structure plus every editable value with its registry path,
        value, text, unit, bounds, choices and label (``adsim/objects/deck_view.h``; its
        shape is :func:`skarstrom.deck_view_schema`). Read-only: change values with
        :meth:`set` by path and structure with the builder, then take a new view."""
        return json.loads(self._sim.deck_view())

    def profile_samples(self, endpoint: int, target: str = "pressure", n: int = 101,
                        start_pressure: Optional[float] = None) -> Dict[str, Any]:
        """``n`` samples of one endpoint's time profile over its step, evaluated by the engine
        (``adsim/objects/profile_samples.h``): ``{kind, unit, step_time, start_value,
        start_from_bed, time, value}`` (SI units). ``endpoint`` is the endpoint ID,
        ``target`` ``"pressure"`` (a pressure boundary or a valve stream's back pressure),
        ``"flow"`` (a set-flow stream) or ``"temperature"`` (the inlet temperature). A run
        starts a pressure ramp from the bed pressure at the step start: give it as
        ``start_pressure`` [Pa], else the samples start from the initial pressure and
        ``start_from_bed`` is True. The deck is not changed. *New in 0.19.*"""
        return dict(self._sim.profile_samples(endpoint, target, n, start_pressure))

    def add_adsorbent(self, name: str, pore_radius: Any = None, **values: Any) -> Adsorbent:
        """A new adsorbent (default physics for every component: inert isotherm, LDF with a
        constant coefficient); ``values`` set its fields (solid_density, heat_capacity,
        thermal_conductivity, particle_void_fraction). ``pore_radius`` [m] sets
        ``adsorbent.pore_structure.pore_radius``: when it is above 0, a Thiele reaction's
        diffusivity is the Bosanquet mean of the Knudsen and molecular values (0, the
        default, keeps the molecular value); a ``"dusty_gas"`` reaction needs it.
        *New in 0.19.*"""
        adsorbent_id = self._build("add_adsorbent", name)
        ads = self.adsorbents.by_id(adsorbent_id)
        _model._apply(ads, values)
        if pore_radius is not None:
            ads.pore_structure.pore_radius = pore_radius
        return ads

    def add_layer(self, name: str, composition: Optional[Mapping[Any, Any]] = None, momentum: str = "ergun",
                  kind: str = "packed", channel_shape: Optional[str] = None, **values: Any) -> Layer:
        """A new layer at the product end of the bed.

        ``composition`` maps adsorbents (names, IDs or Adsorbent objects) to
        mass fractions (numbers, or expressions over the deck variables such as
        ``"x"`` and ``"1 - x"``); ``momentum`` is ``"ergun"``, ``"kozeny_carman"`` or
        ``"blake_kozeny"`` (see ``Layer.set_momentum``);
        ``values`` set its fields (length, cells, bed_void_fraction,
        particle_diameter...). The transport models start as constant
        dispersion and constant heat transfer; change them with
        ``layer.set_dispersion(...)`` and the like.

        ``kind`` is ``"packed"`` (default), ``"monolith"`` or ``"laminate"``, and
        ``channel_shape`` (``"square"`` or ``"circular"``) a monolith's channels (see
        ``Layer.set_kind``; new in 0.19). They are set before ``values``, so ``values``
        take the structured geometry (cell_density, wall_thickness, sheet_thickness,
        gap, washcoat_thickness...); a structured kind installs the channel closures.
        """
        layer_id = self._build("add_layer", name)
        if composition:
            _model._set_layer_composition(self, layer_id, composition)
        self._build("set_momentum", layer_id, momentum)
        if kind != "packed":
            self._build("set_layer_kind", layer_id, kind)
        if channel_shape is not None:
            self._build("set_channel_shape", layer_id, channel_shape)
        layer = self.layers.by_id(layer_id)
        _model._apply(layer, values)
        return layer

    def add_step(self, name: str, time: Any = None, fraction: Any = None) -> Step:
        """A new step at the end of the cycle, both ends closed until set
        (``step.bottom.set_streams(...)``, ``step.top.set_pressure(...)``)."""
        step_id = self._build("add_step", name)
        step = self.steps.by_id(step_id)
        if time is not None:
            step.time = time
        if fraction is not None:
            step.fraction = fraction
        return step

    def add_line(self, name: str, kind: str = "source", pressure: Any = None, temperature: Any = None,
                 y: Optional[Dict[str, Any]] = None) -> Line:
        """A named line outside the beds that endpoints can share (``endpoint.set_line(line)``):
        a ``"source"`` for inlets or a ``"sink"`` for outlets, with its ``pressure`` [Pa],
        ``temperature`` [K] and composition ``y`` (for a sink: of a backflow that feeds another stream).
        *New in 0.29.*"""
        line_id = self._build("add_line", kind, name)
        line = self.lines.by_id(line_id)
        if pressure is not None:
            line.pressure = pressure
        if temperature is not None:
            line.temperature = temperature
        for component, value in (y or {}).items():
            line.y[component] = value
        return line

    def connect(self, a: Any, b: Any, max_pressure: Any = None, non_negative: bool = False) -> None:
        """Connect two endpoints so one supplies the other (light-product pressurisation, a purge
        drawn from another step's product). Each is an Endpoint, a single-endpoint step end, or an ID.

        A set-flow stream in the pair replays its partner's logged flow. When both ends are
        set-flow streams, the outlet sets the flow of the pair (change its flow to change the
        exchange) and the inlet replays it; the inlet's own flow is a first-cycle assumption.
        Two options limit the replay; they are set on each set-flow stream of the pair
        (``endpoint.connection``):

        - ``max_pressure``: the largest bed-end pressure the replayed inflow fills the bed to. At
          the cap the inflow drops to what the bed takes; the rest is not delivered (it stays in
          the partner's log). ``None`` or 0: no cap.
        - ``non_negative``: forward only. The replay flows only in the stream's own direction, so a
          partner's back-flow is clipped to zero and does not drain this bed.

        Both change the gas the pair exchanges without changing the partner's run, so the moles
        through the connection no longer balance (see the connecting-beds docs).
        """
        ids = build._endpoint_ids(a) + build._endpoint_ids(b)
        if len(ids) != 2:
            raise ValueError("connect() takes exactly two endpoints (choose one stream of a multi-stream end)")
        self._build("connect", ids[0], ids[1])
        options = max_pressure is not None or bool(non_negative)
        if not options:
            return
        targets = [i for i in ids if f"endpoint[{i}].connection.non_negative" in self._index().by_path]
        if not targets:
            raise ValueError("connect(): max_pressure and non_negative need a set-flow stream in the pair "
                             "(a valve, pump or pressure end sets its own flow)")
        for i in targets:
            if max_pressure is not None:
                self.set(f"endpoint[{i}].connection.max_pressure", max_pressure)
            if non_negative:
                self.set(f"endpoint[{i}].connection.non_negative", True)

    def add_variable(self, name: str, value: Any = None, category: str = "dimensionless",
                     formula: Optional[str] = None, description: str = "") -> None:
        """A user variable that other values' expressions can use (``sim.steps["Feed"].time = "2 * t_feed"``).

        ``category`` is its unit category (``skarstrom.build_kinds()["variable_category"]``:
        ``"time"``, ``"pressure"``...), which fixes the SI unit of ``value`` and lets a
        quantity (``30 * ureg.s``) be converted. Give a ``value`` or a ``formula`` of other
        variables. A variable of the same name is replaced.
        """
        self._build("add_variable", name, category, formula or "", description)
        if value is not None:
            self.set(f"variable[{name}]", value)

    def add_component(self, name: str) -> None:
        """Add a fluid component (a CoolProp name such as ``"Argon"``).

        The component gets a zero mole fraction in every inlet, boundary and
        initial condition, and default physics on every adsorbent (inert
        isotherm, LDF rate model, zero heat of adsorption) for you to set.
        """
        self._build("add_component", name)

    def add_user_component(self, name: str, molar_mass: Any, *, molar_volume: Any = None,
                           diffusivity: Any = None, formula: str = "") -> None:
        """Define and add a solute the component table does not have (a PFAS, phenol, a dye...).

        Liquid decks only (``fluid.phase = "liquid"``, with the solvent already added).
        ``molar_mass`` [kg/mol]; then ``molar_volume``, its molar volume at the normal boiling
        point V_A [m3/mol] for the Wilke-Chang diffusivity, or a constant ``diffusivity`` in the
        solvent [m2/s], or both (the diffusivity wins). Quantities are converted
        (``414.07 * u.g / u.mol``). ``formula`` is for display only. The name has 1 to 40
        letters, digits and ``_ . : + -`` and starts with a letter or a digit (``"6:2-FTS"``); it
        must not be a table component, its formula or an alias. The component gets a zero mole
        fraction everywhere and default physics on every adsorbent, as :meth:`add_component`.
        Change it with ``sim.edit.edit_user_component``; remove it with :meth:`remove_component`.
        *New in 0.19.*
        """
        def si(value: Any, unit: str, what: str) -> float:
            if value is None:
                return 0.0
            return units._quantity_to(value, unit, what) if units.is_quantity(value) else float(value)

        self._build("define_user_component", name, si(molar_mass, "kg/mol", "molar_mass"), formula,
                    si(molar_volume, "m3/mol", "molar_volume"), si(diffusivity, "m2/s", "diffusivity"))

    def remove_component(self, name: str) -> None:
        """Remove a component from the fluid, every adsorbent and every mole-fraction map.

        A user component's definition goes with it. Raises ``ValueError`` while a reaction uses
        the component."""
        self._sim.remove_component(name)
        self._invalidate()

    def add_library_adsorbent(self, key: str) -> int:
        """Add an adsorbent from the bundled library; returns its adsorbent ID.

        ``key`` is an entry key, or a material id (``"zeolite-13x"``) to add
        that material's recommended entry.

        Components of the deck that the entry does not cover get default
        physics. A layer with no adsorbent yet gets it automatically; otherwise
        assign it to a layer in C++ (its parameters appear in
        :meth:`parameters` once a layer uses it). See :func:`adsorbent_library`.
        """
        adsorbent_id = int(self._sim.add_library_adsorbent(adsorbent_library_dir(), key))
        self._invalidate()
        return adsorbent_id

    # ---- structure -------------------------------------------------------------
    @property
    def components(self) -> List[str]:
        """Fluid components (CoolProp names), in deck order."""
        return self._sim.components

    def streams(self) -> List[Dict[str, Any]]:
        """Boundary endpoints: dicts with step (index), step_name, name, endpoint_id and location."""
        return self._sim.streams()

    # ---- results ---------------------------------------------------------------
    @property
    def has_results(self) -> bool:
        return self._sim.has_results

    @property
    def cycles(self) -> List[int]:
        """Logged cycle indices (0-based)."""
        return self._sim.cycles

    @property
    def last_cycle(self) -> int:
        return self._sim.last_cycle

    @property
    def positions(self) -> np.ndarray:
        """Centres of the bed cells [m] from the bottom of the column (the ``z``
        of a cell variable's :meth:`profile`; no ghost cells)."""
        return self._sim.positions

    @property
    def face_positions(self) -> np.ndarray:
        """Cell-face positions [m], from 0 (bottom) to the column length (top):
        the ``z`` of a face variable's :meth:`profile` (velocity, flow rates)."""
        return self._sim.face_positions

    @property
    def radii(self) -> Optional[np.ndarray]:
        """The radius of each of :attr:`positions` [m] in a radial annulus bed (NaN in a
        void region); None for every other bed. *New in 0.30.*"""
        return self._sim.radii

    @property
    def face_radii(self) -> Optional[np.ndarray]:
        """The radius of each of :attr:`face_positions` [m] in a radial annulus bed (NaN at the
        far face of a void region); None for every other bed. *New in 0.30.*"""
        return self._sim.face_radii

    def kpis(self, cycle: Optional[int] = None) -> List[KPIRecord]:
        """KPIs of every tracked component: every cycle of the run (whatever
        ``settings.max_cycles_to_keep`` is), or one (-1 = the last logged cycle). Cycles the log no longer holds come from the record
        the solver made when each cycle completed. The unit of each field is in its
        :class:`KPIRecord` docstring and in :func:`kpi_manifest` (``unit``): purity and
        recovery [mol/mol], productivity [kg/(kg s)] or [kg/(m3 s)], energies [J/kg],
        production rate [mol/s]."""
        return self._sim.kpis(cycle)

    def kpi_table(self, cycle: Optional[int] = None):
        """:meth:`kpis` as a pandas DataFrame (needs pandas)."""
        import pandas as pd

        return pd.DataFrame([k.as_dict() for k in self.kpis(cycle)])

    def step_end_pressures(self, cycle: int = -1) -> List[StepEndPressure]:
        """The pressure [Pa] each step of one cycle (-1 = the last logged one)
        ended at, one :class:`StepEndPressure` per step in cycle order:
        ``bottom`` and ``top`` (the bed-end values of :meth:`series`
        ``("pressure", location=...)`` at the step's last instant), and
        ``bed_min``, ``bed_mean``, ``bed_max`` over the packed cells; ``time``
        (the step's end from the cycle start: the last step's is the cycle
        time), ``duration`` [s] and ``triggered`` (the step ended on its end
        pressure, :meth:`Step.end_on_pressure`). Recorded
        when each cycle completes, so every cycle of the run is available. A
        study or the optimiser reads them as ``step[<ID or name>].end_pressure_bottom``
        (``_top``, ``_min``, ``_mean``, ``_max``)."""
        return self._sim.step_end_pressures(cycle)

    def css_history(self) -> List[CSSRecord]:
        """The deck's cyclic-steady-state check at every cycle of the run. Cycles the log
        has evicted (``settings.max_cycles_to_keep``) come from the check made when each
        cycle completed."""
        return self._sim.css_history()

    def operating_limits(self, cycle: int = -1) -> OperatingLimitsReport:
        """Pressure, wall-temperature and fluidisation extremes of each step of
        one cycle (-1 = last), with ``warnings`` where the cycle passes the
        wall's design pressure or temperature, goes below atmospheric without
        vacuum service, or the approach to fluidisation passes 1. The design
        checks run only when the wall has a design (a positive
        ``wall.design_pressure`` or ``wall.vacuum_service``)."""
        return self._sim.operating_limits(cycle)

    def run_health(self) -> RunHealthReport:
        """The run-health checks of the last run: ``cycles`` (per completed cycle:
        ``mole_fraction_sum_error``, ``state_change``, ``mass_balance_error`` per
        component in ``components`` order, ``energy_balance_error`` (the
        cycle energy balance of the column), integrator ``steps`` and
        ``rejected`` attempts), ``warnings`` (the same as ``RunResult.warnings``) and
        ``healthy``. See docs/run-health.md."""
        return self._sim.run_health()

    def wall_design(self) -> WallDesignResult:
        """The wall's minimum thickness [m] for its pressure design
        (``wall.design_code``, ``design_pressure``, ``design_temperature``,
        ``weld_joint_efficiency``, ``corrosion_allowance``,
        ``vacuum_service``): ``required_thickness``, or ``valid`` False with
        a ``message``. Set ``sim.wall.thickness`` to it to size the wall."""
        return self._sim.wall_design()

    def series(
        self,
        variable: str,
        component: Optional[str] = None,
        location: str = "top",
        z: Optional[float] = None,
        cycle: int = -1,
        adsorbent: Any = None,
        reaction: Any = None,
    ) -> TimeSeries:
        """A log variable over one cycle at one point of the bed.

        ``location`` is "top", "bottom" or "position"; passing ``z`` [m, from
        the bottom of the column] implies "position". Time is measured from
        the start of the cycle.

        "top" and "bottom" are the physical boundary values. For pressure,
        temperature and mole fraction they are the logged values of the
        step's endpoint at that end (the same as :meth:`stream_series`): at
        an inlet the value the boundary imposes (feed composition, feed
        temperature after any compressor, set pressure), at an outlet the
        bed-end face value. A closed end, and every other variable, gives the
        face value (face variables such as velocity: the boundary face).

        ``adsorbent`` (a name or label of :meth:`series_adsorbents`, a deck ID,
        or an adsorbent object such as ``sim.adsorbents["13X"]``) gives that
        solid's own series of a :func:`per_adsorbent_variables` variable (its
        loading per kg of that solid, 0 where it is absent). Without it the
        series is the mass-weighted sum over the solids of each cell, which is
        the same for a layer of one solid.

        ``reaction`` (a reaction's name or ID, :meth:`series_reactions`) is required for a
        :func:`reaction_variables` variable (``"reaction_rate"``: eta r of that reaction on its
        solid [mol/(kg s)], 0 where the solid is absent) and refused for the others;
        ``adsorbent`` then picks the solid when the reaction is on more than one. The rate has
        no boundary value: "top" and "bottom" give the last and first packed cell. The
        reactions' totals are the bulk ``"reaction_heat"`` and the per-component
        ``"reaction_source"``.
        """
        if z is not None:
            location = "position"
        return self._sim.series(variable, component or "", location, 0.0 if z is None else float(z), cycle,
                                _adsorbent_arg(adsorbent), _reaction_arg(reaction))

    def coverage(self, adsorbent: Any, component: str, location: str = "top", z: Optional[float] = None,
                 cycle: int = -1) -> "CoverageSeries":
        """The coverage theta = q / q_ref of an adsorbed species of a reaction over one cycle:
        the solid's loading of ``component`` (:meth:`series` of ``"adsorbed_concentration"``
        with ``adsorbent``) over its reference capacity (``adsorbent.reference_capacity``).
        ``location`` and ``z`` as in :meth:`series`. Raises KeyError when no reaction of the
        solid names the component as an adsorbed species. *New in 0.19.*"""
        node = self.adsorbents.by_id(self._adsorbent_id(adsorbent))
        name = self._component(component)
        q_ref = float(node.reference_capacity[name])
        s = self.series("adsorbed_concentration", name, location=location, z=z, cycle=cycle, adsorbent=node.id)
        return CoverageSeries(s.time, s.values / q_ref, name, s.adsorbent, q_ref)

    def series_adsorbents(self) -> List[Dict[str, Any]]:
        """The adsorbents packed in the last run's bed: ``id`` (deck ID), ``label`` (the name,
        with `` #<id>`` when two share one; the ``adsorbent=`` of :meth:`series` and the
        bracket in the log names, ``"<component> Adsorbed Concentration (<label>)"``) and
        ``logged`` (True when the bed has a mixed layer and the run logged per-adsorbent
        series; otherwise they are read off the aggregate). Empty without results."""
        return self._sim.series_adsorbents()

    def series_reactions(self) -> List[Dict[str, Any]]:
        """The reactions whose rates the last run logged, one per reaction per solid: ``id``
        (the reaction's ID), ``name`` (the ``reaction=`` of :meth:`series` and :meth:`profile`),
        ``adsorbent_id``, ``adsorbent`` (the solid's label) and ``variable_name`` (the log
        name, ``"<reaction> Rate (<adsorbent>)"``, also the CSV file name of
        :meth:`save_logs`). Empty without results or reactions."""
        return self._sim.series_reactions()

    # ---- degradation (per-cycle results) ----
    def degradation(self, cycle: int = -1) -> "_model.DegradationResult":
        """Sorbent degradation of one logged cycle (-1 = the last): what the cycle consumed of the
        activity of each degradation target, as a :class:`~skarstrom.model.DegradationResult`
        (``summary``, ``by_step``, ``by_mechanism``, ``loss_per_cell``, ``loss_by_step``,
        ``peak_rate`` DataFrames and ``as_dict()``). Empty for a deck without degradation
        mechanisms. See docs/performance-metrics.md."""
        from .model import _degradation

        return _degradation(self, cycle)
    # ---- end degradation (per-cycle results) ----

    # ---- lifetime ----
    def run_lifetime(
        self,
        replacement: Optional[str] = None,
        *,
        integrator: Optional[str] = None,
        progress: Optional[Callable[[Dict[str, Any]], Any]] = None,
        log_level: str = "low",
        on_message: Optional[Callable[[str, str], Any]] = None,
        **options: Any,
    ) -> "_model.LifetimeResult":
        """Advance the sorbent's activity over the plant life (``cost.plant_life_years``),
        many cycles per epoch between warm CSS solves, replacing the degrading adsorbents
        on a rule. Returns a :class:`~skarstrom.model.LifetimeResult`.

        The settings come from the deck's ``lifetime.*`` parameters; ``replacement``
        (``"interval"``, ``"threshold"`` or ``"none"``) and ``integrator`` (``"heun"`` or
        ``"explicit"``) override them for this run. Further options: ``fixed_cycles``
        (every epoch that many cycles; 1 is the coupled model with a one-cycle lag),
        ``reuse_lives`` (interval rule: copy the first life, default True) and
        ``max_epochs``. ``progress`` is called with ``{t_years, horizon_years, epochs,
        css_solves, fraction}`` about every 0.2 s; returning False cancels, as does
        Ctrl-C. The simulation keeps the results of the last CSS solve. See
        docs/degradation.md ("Lifetime runs")."""
        from .model import _run_lifetime

        return _run_lifetime(self, replacement, integrator, progress, log_level, on_message, **options)
    # ---- end lifetime ----

    def profile(
        self,
        variable: str,
        component: Optional[str] = None,
        cycle: int = -1,
        step: int = 0,
        adsorbent: Any = None,
        reaction: Any = None,
    ) -> AxialProfile:
        """Axial profiles over one step: ``values`` has shape (len(time), len(z)).

        ``z`` [m] are the cell centres (:attr:`positions`) for a cell variable
        and the faces (:attr:`face_positions`, ``faces`` True) for a face
        variable (velocity, volumetric and molar flow rate, approach to
        fluidisation). The bed-end values are :meth:`series` with
        ``location="bottom"`` or ``"top"``. ``adsorbent`` and ``reaction`` as in :meth:`series`.
        ``radius`` [m] is the radius of each ``z`` in a radial annulus bed (:attr:`radii` or
        :attr:`face_radii`), None for every other bed.
        """
        return self._sim.profile(variable, component or "", cycle, step, _adsorbent_arg(adsorbent),
                                 _reaction_arg(reaction))

    def stream_series(
        self, step: int, stream: str, variable: str, component: Optional[str] = None, cycle: int = -1
    ) -> TimeSeries:
        """A boundary-stream log variable over one step (time from the step start)."""
        return self._sim.stream_series(step, stream, variable, component or "", cycle)

    def endpoint_series(
        self, endpoint_id: int, variable: str, component: Optional[str] = None, cycle: int = -1
    ) -> TimeSeries:
        """:meth:`stream_series` for the endpoint with this stable ID (see :meth:`streams`)."""
        return self._sim.endpoint_series(endpoint_id, variable, component or "", cycle)

    def outlet_condensation(
        self,
        step: int,
        stream: str,
        component: str = "Water",
        pressure: Any = None,
        temperature: Any = 298.15,
        cycle: int = -1,
    ) -> OutletCondensation:
        """Condensation in the line after the column: the gas that left the bed
        through ``stream`` of ``step`` (a row of :meth:`streams`) in one cycle
        (-1 = the last logged one), flashed in a knock-out at ``pressure`` [Pa]
        and ``temperature`` [K] (numbers in SI units or pint quantities).

        Without ``pressure`` the knock-out is at the discharge pressure of the
        endpoint's vacuum pump when one is in use, else at 101325 Pa. Only
        ``component`` condenses; the other gases do not dissolve. The result
        gives ``vapour_out`` and ``condensed`` [mol over the step],
        ``fraction_condensed``, ``gas_out`` (per component, after the
        knock-out), ``max_dew_point_line`` and ``max_dew_point_knockout`` [K],
        and the series ``time``, ``dew_point_line``, ``dew_point_knockout``
        and ``condensation_rate`` [mol/s]. Post-processing only: the run is
        not changed."""
        def si(value: Any, unit: str, what: str) -> float:
            return units._quantity_to(value, unit, what) if units.is_quantity(value) else float(value)

        p = math.nan if pressure is None else si(pressure, "Pa", "pressure")
        t = si(temperature, "K", "temperature")
        return self._sim.outlet_condensation(step, stream, self._component(component), p, t, cycle)

    def save_logs(self, directory: PathLike) -> None:
        """Write the full equation log as CSV files."""
        self._sim.save_logs(os.fspath(directory))

    def __repr__(self) -> str:
        return f"<skarstrom.Simulation {len(self.steps)} steps, components {self.components}>"


def bulk_variables() -> List[str]:
    """Names accepted by :meth:`Simulation.series` / :meth:`Simulation.profile` without a component."""
    return _core.bulk_variables()


def component_variables() -> List[str]:
    """Names accepted by :meth:`Simulation.series` / :meth:`Simulation.profile` with a component."""
    return _core.component_variables()


def per_adsorbent_variables() -> List[str]:
    """The component variables :meth:`Simulation.series` / :meth:`Simulation.profile` also give
    per adsorbent (``adsorbent=``): the adsorbed and equilibrium loading, the mass-transfer
    coefficient and the slow-site loading."""
    return _core.per_adsorbent_variables()


def reaction_variables() -> List[str]:
    """The variables :meth:`Simulation.series` / :meth:`Simulation.profile` give per reaction
    (``reaction=``): ``"reaction_rate"``."""
    return _core.reaction_variables()


def _reaction_arg(reaction: Any) -> str:
    """The ``reaction=`` of series/profile as the engine takes it: a name, or an ID as text."""
    if reaction is None:
        return ""
    if isinstance(reaction, bool):
        raise TypeError("reaction must be a reaction name or ID")
    return str(reaction)


def _adsorbent_arg(adsorbent: Any) -> str:
    """The ``adsorbent=`` of series/profile as the engine takes it: a label, or a deck ID as text."""
    if adsorbent is None:
        return ""
    if isinstance(adsorbent, bool):
        raise TypeError("adsorbent must be a name, a deck ID or an adsorbent object")
    if isinstance(adsorbent, int):
        return str(adsorbent)
    if isinstance(adsorbent, str):
        return adsorbent
    ads_id = getattr(adsorbent, "id", None)
    if isinstance(ads_id, int):
        return str(ads_id)
    raise TypeError("adsorbent must be a name, a deck ID or an adsorbent object")


def dew_point(component: str, partial_pressure: Any) -> float:
    """Dew point [K] of ``component`` at its partial pressure [Pa] (a number or a
    pint quantity): the temperature at which its saturation pressure equals it.
    NaN without a saturation curve, for a partial pressure that is not
    positive, and at or above the critical pressure."""
    p = units._quantity_to(partial_pressure, "Pa", "partial_pressure") if units.is_quantity(partial_pressure) \
        else float(partial_pressure)
    return _core.dew_point(component, p)


def stream_variables() -> List[str]:
    return _core.stream_variables()


def stream_component_variables() -> List[str]:
    return _core.stream_component_variables()


# ---- gas properties ----------------------------------------------------------------

def ideal_gas_heat_capacity(component: str, temperature: float) -> float:
    """Ideal-gas heat capacity C_p0 [J/(mol K)] of ``component`` (CoolProp name) at
    ``temperature`` [K], from the NASA 7-coefficient polynomials (McBride, Gordon and
    Reno 1993, NASA TM-4513) that the default ``ideal_gas`` gas heat capacity mode
    uses (one coefficient set per component, to 1000 K). Outside a polynomial's range
    the value at the nearer limit. Every engine component has a polynomial; ValueError
    for a name that is not an engine component."""
    return _core.ideal_gas_heat_capacity(component, float(temperature))


def ideal_gas_heat_capacity_reference() -> str:
    """Literature reference of the ideal-gas heat-capacity polynomials (NASA TM-4513)."""
    return _core.ideal_gas_heat_capacity_reference()


def ideal_gas_heat_capacity_source(component: str) -> Dict[str, str]:
    """Provenance of ``component``'s polynomial: ``{"species": TM-4513 species label,
    "source": TM-4513 data-source code}``.
    ValueError for a name that is not an engine component."""
    return dict(_core.ideal_gas_heat_capacity_source(component))


def components_with_held_heat_capacity() -> List[str]:
    """Components without a polynomial: always empty, because every engine component has one."""
    return list(_core.components_with_held_heat_capacity())


# ---- isotherms -------------------------------------------------------------------

def isotherm_kinds() -> List[str]:
    """Isotherm kinds that can be evaluated and fitted."""
    return _core.isotherm_kinds()


def isotherm_parameters(kind: str) -> List[str]:
    """Parameter names of an isotherm kind (SI units, as stored in decks)."""
    return _core.isotherm_parameters(kind)


def _as_list(x: Union[float, Sequence[float], np.ndarray], n: Optional[int] = None) -> List[float]:
    a = np.atleast_1d(np.asarray(x, dtype=float))
    if n is not None and a.size == 1 and n != 1:
        a = np.full(n, float(a[0]))
    return a.tolist()


def evaluate_isotherm(
    kind: str,
    params: Mapping[str, float],
    pressure: Union[float, Sequence[float], np.ndarray],
    temperature: Union[float, Sequence[float], np.ndarray],
    mole_fraction: Union[float, Sequence[float], np.ndarray] = 1.0,
    component: Optional[str] = None,
    water_loading: Union[float, Sequence[float], np.ndarray] = 0.0,
    relative_humidity: Union[float, Sequence[float], np.ndarray] = 0.0,
) -> np.ndarray:
    """Equilibrium loading q [mol/kg] from the engine's isotherm code.

    ``pressure`` [Pa] is the total pressure; the component's partial pressure
    is ``mole_fraction * pressure``. Parameters left out keep the engine
    default. ``component`` (a CoolProp name such as ``"Ethanol"``) is the
    vapour whose saturation pressure the GAB kinds use; default water. Other
    kinds ignore it. ``water_loading`` [mol/kg] is the adsorbed water loading
    the CO2-with-water kinds (``toth_wadst``, ``toth_humid``) and the
    dual-site Langmuir kinds with water factors (``lambda1``, ``lambda2``,
    ``lambda3``, ``gamma2``) read; 0 (the default) gives their dry isotherm.
    ``relative_humidity`` [-] (a fraction, not %) is the gas relative humidity
    of water that ``toth_catso`` reads; 0 (the default) is dry gas. Other
    kinds ignore both.
    """
    p = _as_list(pressure)
    return _core.evaluate_isotherm(kind, dict(params), p, _as_list(temperature, len(p)), _as_list(mole_fraction, len(p)),
                                   component or "", _as_list(water_loading, len(p)),
                                   _as_list(relative_humidity, len(p)))


def pure_fugacity_coefficient(
    component: str, temperature: float, pressure: float, equation_of_state: str = "peng_robinson"
) -> float:
    """Fugacity coefficient phi [-] of a pure component on the vapour root of a cubic.

    ``component`` is a fluid name with critical constants and an acentric
    factor, at ``temperature`` [K] and ``pressure`` [Pa]; ``equation_of_state``
    is ``"peng_robinson"`` or ``"soave_redlich_kwong"``. The fugacity is
    ``phi * pressure``. This is the phi that ``fit_isotherm(...,
    basis="fugacity")`` applies to each point.
    """
    return _core.pure_fugacity_coefficient(component, float(temperature), float(pressure), equation_of_state)


def evaluate_iast(
    kinds: Sequence[str],
    params: Sequence[Mapping[str, float]],
    pressure: float,
    temperature: float,
    mole_fraction: Sequence[float],
    components: Optional[Sequence[Optional[str]]] = None,
) -> np.ndarray:
    """Mixture loadings q_i [mol/kg] by Ideal Adsorbed Solution Theory.

    One pure isotherm per component: ``kinds[i]`` (see ``isotherm_kinds()``)
    with its parameters ``params[i]`` (those left out keep the engine default),
    at total ``pressure`` [Pa], ``temperature`` [K] and gas mole fractions
    ``mole_fraction``. An inert kind or a zero mole fraction gives zero loading.
    The engine's ``adsim/equations/iast.h``; see the isotherms page of the docs.
    ``components`` optionally names each component (CoolProp names); the GAB
    kinds use it for the saturation pressure (default water).
    """
    names = [] if components is None else [c or "" for c in components]
    if names and len(names) != len(kinds):
        raise ValueError("components must have one entry per kind")
    return _core.evaluate_iast(list(kinds), [dict(p) for p in params], float(pressure), float(temperature),
                               _as_list(mole_fraction, len(kinds)), names)


def fit_isotherm(
    kind: str,
    pressure: Union[Sequence[float], np.ndarray],
    loading: Union[Sequence[float], np.ndarray],
    temperature: Union[float, Sequence[float], np.ndarray],
    mole_fraction: Union[float, Sequence[float], np.ndarray] = 1.0,
    fixed: Optional[Mapping[str, float]] = None,
    initial: Optional[Mapping[str, float]] = None,
    bounds: Optional[Mapping[str, tuple]] = None,
    max_global_evals: int = 0,
    component: Optional[str] = None,
    water_loading: Union[float, Sequence[float], np.ndarray] = 0.0,
    relative_humidity: Union[float, Sequence[float], np.ndarray] = 0.0,
    basis: str = "partial_pressure",
    equation_of_state: str = "peng_robinson",
) -> Dict[str, Any]:
    """Fit an isotherm kind to (pressure [Pa], loading [mol/kg], temperature [K]) data.

    Uses the engine's fitter (adsim/solver/isotherm_fit.h: a global MaxLIPO
    search, then bounded Levenberg-Marquardt). ``fixed`` holds parameters at given values; ``initial`` and
    ``bounds`` override the data-derived starting guesses and search bounds
    (for a pre-exponential factor paired with an energy, b in b*exp(Q/RT),
    the bounds apply to its value at the reference temperature t_ref).
    Returns a dict with params, std_errors, r2, rmse, sse, n, dof, t_ref,
    q_fit (model at each point) and any warning. ``component`` (a CoolProp
    name) is the vapour whose saturation pressure the GAB kinds use; default
    water. ``water_loading`` [mol/kg] is the adsorbed water loading of each
    point, for ``toth_wadst`` and ``toth_humid``: points at 0 fit the dry
    Toth, points above 0 the water terms (A and the wet site; gamma and beta).
    A block without data is held at the engine default, so with humid data
    only, pass the dry fit's values in ``fixed``. The dual-site Langmuir water
    factors are held at 0 without points above 0; with them, lambda1, lambda2
    and lambda3 are fitted and gamma2 is held at 0. ``relative_humidity`` [-]
    (a fraction) is the gas relative humidity of water at each point, for
    ``toth_catso``: points at 0 fit the dry Toth, points above 0 the wet Toth;
    the water parameters (b_H2O, K, x_m, S) are held.
    ``basis="fugacity"`` fits the isotherm to the fugacity f = phi y P of the
    pure ``component`` (required) in place of the partial pressure y P, with
    phi from the cubic ``equation_of_state`` (``"peng_robinson"`` or
    ``"soave_redlich_kwong"``) at each point's temperature and partial
    pressure: the parameters are those of a deck whose
    ``adsorbent[ID].isotherm_pressure_basis[C]`` is ``fugacity``.
    """
    if basis not in ("partial_pressure", "fugacity"):
        raise ValueError(f"basis must be 'partial_pressure' or 'fugacity', not {basis!r}")
    if basis == "fugacity" and not component:
        raise ValueError("basis='fugacity' needs the component (a fluid name) for its critical constants")
    p = _as_list(pressure)
    q = _as_list(loading)
    t = _as_list(temperature, len(p))
    y = _as_list(mole_fraction, len(p))
    qw = _as_list(water_loading, len(p))
    xw = _as_list(relative_humidity, len(p))
    specs = None
    if fixed or initial or bounds:
        specs, _t_ref = _core.default_fit_specs(kind, p, q, t, qw, xw)
        names = {s["name"] for s in specs}
        for group in (fixed or {}), (initial or {}), (bounds or {}):
            for k in group:
                if k not in names:
                    raise ValueError(f"unknown parameter {k!r} for {kind}; expected one of {sorted(names)}")
        for s in specs:
            n = s["name"]
            if bounds and n in bounds:
                s["lower"], s["upper"] = (float(b) for b in bounds[n])
            if initial and n in initial:
                s["value"] = float(initial[n])
            if fixed and n in fixed:
                s["value"] = float(fixed[n])  # held: bounds are not used
                s["fixed"] = True
    return _core.fit_isotherm(kind, p, q, t, y, specs, 0.0, max_global_evals, component or "", qw, xw,
                              basis, equation_of_state)
