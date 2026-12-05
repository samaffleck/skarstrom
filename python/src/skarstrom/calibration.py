"""Calibration: fit deck parameters to measured data stored in the decks.

The engine's calibration object (``adsim/solver/calibration.h``) from Python.
One deck and the datasets in it::

    import skarstrom

    sim = skarstrom.examples.Illustrative_Diluted_Bed.load()
    result = sim.calibrate(["adsorbent[1].isotherm[CarbonDioxide].m2"], max_simulations=20)
    print(result.table())          # estimates, standard errors, fit per dataset
    result.apply(sim)              # write the estimates into the deck

Several experiments (decks) with shared and per-case parameters::

    from skarstrom import calibration as cal

    result = skarstrom.calibrate(
        [cal.Case(sim_50, ["outlet_CO2"]), cal.Case(sim_100, ["outlet_CO2"])],
        [cal.Parameter("adsorbent[1].isotherm[CarbonDioxide].m2", 3, 8),                # one value
         cal.Parameter("layer[1].film_coefficient", 1, 500, scale="log", shared=False)])  # one per case

Each dataset must be bound to the quantity it measures
(``sim.experimental_data[name].observable``, :class:`skarstrom.Observable`).
The objective is a weighted least-squares sum over every measured point,
scaled by each point's uncertainty (else by the dataset's y range) and by the
dataset's weight over its number of points; see ``docs/parameterisation.md``.

The runs happen in the engine's threads (``threads``); the GIL is released
while they run. Ctrl-C or :meth:`CancelToken.cancel` stops the fit: Ctrl-C
raises ``KeyboardInterrupt`` afterwards, ``cancel()`` returns the best point
so far (``result.cancelled``). The decks passed are never changed by the fit
(:meth:`CalibrationResult.apply` writes the estimates).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field, fields
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from . import _core, units

if TYPE_CHECKING:  # pragma: no cover
    from . import Simulation

__all__ = [
    "CalibrationResult",
    "CancelToken",
    "Case",
    "DatasetFit",
    "DegradationFitResult",
    "DegradationSeries",
    "Estimate",
    "Parameter",
    "calibrate",
    "evaluate_degradation",
    "fit_degradation",
]

#: A flag that stops a running calibration from any thread (or from a
#: ``progress`` callback): ``token = CancelToken(); calibrate(..., cancel=token)``,
#: then ``token.cancel()``. The fit returns its best point so far.
CancelToken = _core.CalibrationCancel

METHODS = ("least_squares", "global")
DIFFERENCES = ("forward", "central")
UNCERTAINTIES = ("jacobian", "bootstrap")
SCALES = ("linear", "log")

DatasetSpec = Union[str, int, Tuple[Union[str, int], Optional[float]]]


@dataclass
class Parameter:
    """One parameter to estimate.

    ``path`` is a tunable registry path or alias (``sim.parameters(tunable_only=True)``).
    ``lower``, ``upper`` and ``start`` are in the parameter's SI unit, or
    carry their own: a pint Quantity, a text such as ``"2 min"`` or
    ``"2 [min]"``, or a number with ``unit="min"``. Bounds left as ``None``
    take the registry's suggested bounds. ``start=None`` starts from the
    deck's value (moved inside the bounds when outside, with a note).

    ``scale="log"`` searches the logarithm (for positive values that span
    decades: rate coefficients, affinities); ``shared=False`` estimates one
    value per case. For a per-case parameter, ``case_bounds`` (a ``(lower,
    upper)`` per case, ``None`` entries keep the bounds above) and
    ``case_start`` (a start per case) are optional.
    """

    path: str
    lower: Any = None
    upper: Any = None
    scale: str = "linear"
    shared: bool = True
    start: Any = None
    unit: Optional[str] = None
    case_bounds: Optional[Sequence[Optional[Tuple[Any, Any]]]] = None
    case_start: Optional[Sequence[Any]] = None

    def __post_init__(self) -> None:
        if self.scale not in SCALES:
            raise ValueError(f"scale is 'linear' or 'log'; got {self.scale!r}")


class Case:
    """One experiment: a deck and the datasets in it to reproduce.

    ``datasets``: names (or 0-based indices) of the deck's experimental data,
    each optionally as ``(name, weight)``; ``None`` fits every bound dataset.
    ``weight`` is the weight of the listed datasets that give none (default:
    each dataset's own ``weight``). ``cycles`` caps the cycles of every run
    (default: the deck's), ``require_css`` counts a run only when it reaches
    cyclic steady state (off by default: calibration data are often
    breakthrough runs), and ``settings`` (path -> value) are applied to every
    run before the parameters (e.g. a tighter ``css.state_tolerance``).

    The deck is copied when the fit starts; later changes to ``sim`` do not
    reach a fit that is running.
    """

    def __init__(self, sim: "Simulation", datasets: Optional[Sequence[DatasetSpec]] = None,
                 weight: Optional[float] = None, name: Optional[str] = None, cycles: Optional[int] = None,
                 require_css: bool = False, settings: Optional[Dict[str, Any]] = None) -> None:
        self.sim = sim
        self.datasets = list(datasets) if datasets is not None else None
        self.weight = None if weight is None else float(weight)
        self.name = name
        self.cycles = cycles
        self.require_css = bool(require_css)
        self.settings = dict(settings or {})

    @classmethod
    def of(cls, item: Any) -> "Case":
        """A case from a :class:`Case`, a Simulation, or a ``(Simulation, datasets[, weight])`` tuple."""
        if isinstance(item, Case):
            return item
        if isinstance(item, tuple):
            if not 1 <= len(item) <= 3:
                raise TypeError("a case tuple is (Simulation, [dataset names], weight)")
            return cls(*item)
        if hasattr(item, "_sim") and hasattr(item, "to_json"):
            return cls(item)
        raise TypeError(f"a case is a Simulation, a (Simulation, datasets, weight) tuple or a Case; got {item!r}")

    def _dataset_refs(self) -> Optional[List[Tuple[Union[str, int], Optional[float]]]]:
        names: Optional[List[Any]] = self.datasets
        if names is None:
            if self.weight is None:
                return None  # every bound dataset, with its own weight
            names = [s.name for s in self.sim.experimental_data if s.observable is not None]
        refs = []
        for d in names:
            if isinstance(d, tuple):
                key, w = d
                refs.append((key, None if w is None else float(w)))
            else:
                refs.append((d, self.weight))
        return refs

    def _to_engine(self) -> Dict[str, Any]:
        d: Dict[str, Any] = {"deck_json": self.sim.to_json(), "require_css": self.require_css,
                             "cycles": self.cycles, "settings": {k: _setting_text(v) for k, v in self.settings.items()}}
        if self.name is not None:
            d["name"] = self.name
        refs = self._dataset_refs()
        if refs is not None:
            d["datasets"] = refs
        return d

    def __repr__(self) -> str:
        what = "every bound dataset" if self.datasets is None else ", ".join(map(str, self.datasets))
        label = f"{self.name!r}: " if self.name else ""
        return f"<Case {label}{what}>"


def _setting_text(value: Any) -> str:
    if units.is_quantity(value):
        return f"{float(value.magnitude)!r} [{value.units:~}]"
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _to_si(sim: "Simulation", path: str, value: Any, unit: Optional[str], what: str) -> Optional[float]:
    """A bound or start in the parameter's SI unit: a number (in ``unit`` when
    given), a pint Quantity, or a text "2 min" / "2 [min]"."""
    if value is None:
        return None
    info = sim._index().find(path)
    if info is None:
        raise KeyError(f"unknown parameter: {path}; list them with sim.parameters(tunable_only=True)")
    si = info.unit if info.unit_checked else None
    if units.is_quantity(value):
        if si is None:
            return float(value.to_base_units().magnitude)
        return units._quantity_to(value, si, f"{path} ({what})")
    if isinstance(value, str):
        split = _core.split_quantity(value.strip())
        if split is None:
            try:
                number, text_unit = float(value), None
            except ValueError:
                raise ValueError(f"{path}: the {what} {value!r} is not a number or a quantity such as '2 min'") from None
        else:
            number, text_unit = split
            text_unit = text_unit or None
        if text_unit is not None and unit is not None:
            raise ValueError(f"{path}: the {what} {value!r} has a unit; do not also give unit={unit!r}")
        value, unit = number, text_unit or unit
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{path}: the {what} must be a number, a quantity or a text such as '2 min'; got {value!r}")
    if unit is None or si is None:
        return float(value)
    return units.convert(float(value), unit, si)


def _parameter(item: Any) -> Parameter:
    if isinstance(item, Parameter):
        return item
    if isinstance(item, str):
        return Parameter(item)
    if isinstance(item, tuple) and 1 <= len(item) <= 4:
        return Parameter(*item)
    raise TypeError(f"a parameter is a path, a (path, lower, upper[, scale]) tuple or a Parameter; got {item!r}")


def _parameter_to_engine(p: Parameter, sim: "Simulation") -> Dict[str, Any]:
    lower = _to_si(sim, p.path, p.lower, p.unit, "lower bound")
    upper = _to_si(sim, p.path, p.upper, p.unit, "upper bound")
    if lower is None or upper is None:
        info = sim._index().find(p.path)
        bounds = info.bounds if info is not None else None
        if bounds is None:
            raise ValueError(f"{p.path} has no suggested bounds; give them: Parameter({p.path!r}, lower, upper)")
        lower = bounds[0] if lower is None else lower
        upper = bounds[1] if upper is None else upper
    d: Dict[str, Any] = {"path": p.path, "lower": lower, "upper": upper, "scale": p.scale, "shared": bool(p.shared),
                         "initial": _to_si(sim, p.path, p.start, p.unit, "start")}
    if p.case_bounds is not None:
        d["case_bounds"] = [None if b is None else (_to_si(sim, p.path, b[0], p.unit, "lower bound"),
                                                    _to_si(sim, p.path, b[1], p.unit, "upper bound"))
                            for b in p.case_bounds]
    if p.case_start is not None:
        d["case_initial"] = [_to_si(sim, p.path, v, p.unit, "start") for v in p.case_start]
    return d


# ---- the result -----------------------------------------------------------------

def _none_to_nan(x: Any) -> float:
    return math.nan if x is None else float(x)


def _nan_to_none(x: Any) -> Any:
    if isinstance(x, (float, np.floating)):
        return None if not math.isfinite(float(x)) else float(x)
    if isinstance(x, np.ndarray):
        return [_nan_to_none(v) for v in x.tolist()]
    if isinstance(x, dict):
        return {k: _nan_to_none(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_nan_to_none(v) for v in x]
    return x


def _array(x: Any) -> np.ndarray:
    return np.asarray([math.nan if v is None else v for v in x], dtype=float)


@dataclass
class Estimate:
    """One estimated value: a shared parameter, or a per-case parameter in one case.

    ``value``, ``std_error``, ``start``, ``lower`` and ``upper`` are in the
    parameter's SI ``unit``. ``std_error`` is NaN when the data cannot fix the
    value (see ``CalibrationResult.notes``); at a bound it is only a local
    statement (``at_bound``).

    With ``uncertainty="bootstrap"``: ``bootstrap_std_error`` (the standard
    deviation of the refitted values), ``interval`` (the percentile interval
    at the result's ``interval_level``, as ``(lower, upper)``) and
    ``bootstrap_at_bound`` (the share of refits that ended at a bound). They
    are NaN otherwise.
    """

    name: str            # the path, with " [<case name>]" for a per-case value
    path: str
    case: Optional[int]  # None: shared
    value: float
    std_error: float
    start: float
    lower: float
    upper: float
    at_lower: bool
    at_upper: bool
    scale: str
    unit: str = ""
    bootstrap_std_error: float = math.nan
    interval: Tuple[float, float] = (math.nan, math.nan)
    bootstrap_at_bound: float = math.nan

    def __eq__(self, other: object) -> bool:
        # Field by field, with NaN equal to NaN (an unavailable value is the
        # same in a result and its JSON round trip).
        if not isinstance(other, Estimate):
            return NotImplemented

        def same(a: Any, b: Any) -> bool:
            if isinstance(a, tuple) and isinstance(b, tuple):
                return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
            if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
                return True
            return a == b

        return all(same(getattr(self, f.name), getattr(other, f.name)) for f in fields(self))

    @property
    def at_bound(self) -> bool:
        return self.at_lower or self.at_upper

    @property
    def relative_error(self) -> float:
        """``std_error / |value|`` (NaN at zero)."""
        return self.std_error / abs(self.value) if self.value else math.nan


@dataclass
class DatasetFit:
    """How the calibrated model reproduces one dataset (in the dataset's units).

    ``x``, ``measured``, ``simulated`` and ``residuals`` (simulated - measured)
    are at the points in the objective; ``weighted_residuals`` are the
    objective's entries. ``series_x`` and ``series_y`` are the whole simulated
    series at the estimate.
    """

    case: int
    case_name: str
    name: str
    weight: float
    points: int
    skipped: int
    rmse: float
    nrmse: float
    max_abs_error: float
    objective: float
    x: np.ndarray = field(repr=False)
    measured: np.ndarray = field(repr=False)
    simulated: np.ndarray = field(repr=False)
    residuals: np.ndarray = field(repr=False)
    weighted_residuals: np.ndarray = field(repr=False)
    series_x: np.ndarray = field(repr=False)
    series_y: np.ndarray = field(repr=False)


_ARRAYS = ("x", "measured", "simulated", "residuals", "weighted_residuals", "series_x", "series_y")
_FLOATS = ("weight", "rmse", "nrmse", "max_abs_error", "objective")


class CalibrationResult:
    """The outcome of :func:`calibrate`.

    ``parameters`` (one :class:`Estimate` per estimated value), ``correlation``
    (NumPy matrix in the same order; NaN when unavailable), ``datasets`` (one
    :class:`DatasetFit` each), ``objective`` (S at the estimate), ``sigma2``
    (S / (N - p)), ``objective_trace``, ``simulations``, ``failed_simulations``,
    ``iterations``, ``wall_time_s``, ``method``, ``stop_reason``, ``message``,
    ``notes``, ``ok`` and ``cancelled``. With ``uncertainty="bootstrap"`` also
    ``interval_level``, ``bootstrap_samples`` (refits made),
    ``bootstrap_unconverged``, ``bootstrap_estimates`` (refits x estimates,
    SI units) and ``bootstrap_correlation``.
    """

    def __init__(self, data: Dict[str, Any], cases: Optional[List[Case]] = None) -> None:
        self._data = data
        self._cases = cases
        self.parameters: List[Estimate] = [
            Estimate(name=p["label"], path=p["path"], case=None if p["case_index"] < 0 else p["case_index"],
                     value=_none_to_nan(p["estimate"]), std_error=_none_to_nan(p["standard_error"]),
                     start=_none_to_nan(p["initial"]), lower=_none_to_nan(p["lower"]),
                     upper=_none_to_nan(p["upper"]), at_lower=bool(p["at_lower"]), at_upper=bool(p["at_upper"]),
                     scale=p["scale"], unit=p.get("unit", ""),
                     bootstrap_std_error=_none_to_nan(p.get("bootstrap_standard_error")),
                     interval=(_none_to_nan(p.get("interval_lower")), _none_to_nan(p.get("interval_upper"))),
                     bootstrap_at_bound=_none_to_nan(p.get("bootstrap_at_bound")))
            for p in data["parameters"]]
        n = len(self.parameters)
        corr = data["correlation"]
        self.correlation: np.ndarray = (np.asarray([[_none_to_nan(v) for v in row] for row in corr], dtype=float)
                                        if len(corr) else np.full((n, n), math.nan)).reshape(n, n)
        self.datasets: List[DatasetFit] = []
        for d in data["datasets"]:
            kw = {k: _array(d[k]) for k in _ARRAYS}
            kw.update({k: _none_to_nan(d[k]) for k in _FLOATS})
            self.datasets.append(DatasetFit(case=int(d["case_index"]), case_name=d["case_name"], name=d["name"],
                                            points=int(d["points"]), skipped=int(d["skipped"]), **kw))
        self.trace: List[Dict[str, Any]] = [
            {"solver": t["solver"], "iteration": t["iteration"], "objective": _none_to_nan(t["objective"]),
             "values": _array(t["values"]), "simulations": t["simulations"]} for t in data["trace"]]
        self.objective: float = _none_to_nan(data["objective"])
        self.sigma2: float = _none_to_nan(data["sigma2"])
        self.residual_count: int = int(data["residuals"])
        self.simulations: int = int(data["simulations"])
        self.failed_simulations: int = int(data["failed_simulations"])
        self.iterations: int = int(data["iterations"])
        self.wall_time_s: float = float(data["wall_time_s"])
        self.method: str = data["solver"]
        self.refined: bool = bool(data["refined"])
        self.stop_reason: str = data["stop_reason"]
        self.message: str = data["message"]
        self.notes: List[str] = list(data["notes"])
        self.cancelled: bool = bool(data["cancelled"])
        self.ok: bool = bool(data["ok"])
        self.calibrated_decks: List[str] = list(data["calibrated_decks"])
        self.case_names: List[str] = list(data.get("case_names", []))
        self.uncertainty: str = data.get("uncertainty", "jacobian")
        self.interval_level: float = _none_to_nan(data.get("interval_level"))
        self.bootstrap_samples: int = int(data.get("bootstrap_samples", 0))
        self.bootstrap_unconverged: int = int(data.get("bootstrap_unconverged", 0))
        boot = data.get("bootstrap_estimates")
        self.bootstrap_estimates: np.ndarray = (
            np.asarray([[_none_to_nan(v) for v in row] for row in boot], dtype=float).reshape(-1, n)
            if boot is not None and len(boot) else np.empty((0, n)))
        bcorr = data.get("bootstrap_correlation")
        self.bootstrap_correlation: np.ndarray = (
            np.asarray([[_none_to_nan(v) for v in row] for row in bcorr], dtype=float).reshape(n, n)
            if bcorr is not None and len(bcorr) else np.full((n, n), math.nan))

    # -- reading -----------------------------------------------------------------------
    @property
    def objective_trace(self) -> np.ndarray:
        """The objective S after each iteration (or global candidate)."""
        return np.asarray([t["objective"] for t in self.trace], dtype=float)

    @property
    def values(self) -> Dict[str, float]:
        """The estimates by name (SI units)."""
        return {p.name: p.value for p in self.parameters}

    def __getitem__(self, name: str) -> Estimate:
        """An estimate by name (``path`` or ``path [case name]``), or by path for a shared parameter."""
        for p in self.parameters:
            if p.name == name:
                return p
        matches = [p for p in self.parameters if p.path == name]
        if len(matches) == 1:
            return matches[0]
        if matches:
            raise KeyError(f"{name} is per case; ask for one of {[p.name for p in matches]}")
        raise KeyError(f"no estimate {name!r}; have {[p.name for p in self.parameters]}")

    def dataset(self, name: str, case: Optional[int] = None) -> DatasetFit:
        """The fit of one dataset by name (``case``: its case index when several cases have it)."""
        matches = [d for d in self.datasets if d.name == name and (case is None or d.case == case)]
        if len(matches) == 1:
            return matches[0]
        if not matches:
            raise KeyError(f"no dataset {name!r}; have {[d.name for d in self.datasets]}")
        raise KeyError(f"{len(matches)} cases have dataset {name!r}; give case=")

    # -- using the estimates ----------------------------------------------------------
    def _case_values(self, case: int) -> Dict[str, float]:
        out: Dict[str, float] = {}
        for p in self.parameters:
            if p.case is None or p.case == case:
                out[p.path] = p.value
        return out

    def apply(self, target: Union[int, "Simulation", None] = None, case: Optional[int] = None) -> "Simulation":
        """Write the estimates into a deck, as ordinary parameter edits.

        ``apply()`` or ``apply(i)``: case ``i``'s own Simulation (the one
        passed to :func:`calibrate`; default 0). ``apply(sim)``: any deck,
        with the shared values and the per-case values of ``case`` (default:
        the case whose Simulation ``sim`` is, else 0). Returns the deck.
        """
        if target is None or isinstance(target, (int, np.integer)):
            index = int(target or 0)
            if self._cases is None:
                raise ValueError("this result has no decks (it was read from JSON): pass the Simulation, "
                                 "apply(sim, case=i), or use calibrated()")
            if not 0 <= index < len(self._cases):
                raise IndexError(f"the fit has {len(self._cases)} cases")
            sim = self._cases[index].sim
            case = index if case is None else case
        else:
            sim = target
            if case is None:
                case = next((i for i, c in enumerate(self._cases or []) if c.sim is sim), 0)
        if not self.ok:
            raise ValueError(f"the fit has no estimate to apply: {self.message}")
        for path, value in self._case_values(case).items():
            sim.set(path, value)
        return sim

    def calibrated(self, case: Optional[int] = None) -> Union["Simulation", List["Simulation"]]:
        """New Simulations with the estimates applied: case ``case``'s, or, by
        default, the only case's (a list when the fit had several cases). The
        case's ``settings`` are not applied."""
        from . import Simulation

        if not self.calibrated_decks:
            raise ValueError(f"the fit has no calibrated decks: {self.message}")
        if case is not None:
            return Simulation.from_json(self.calibrated_decks[case])
        sims = [Simulation.from_json(text) for text in self.calibrated_decks]
        return sims[0] if len(sims) == 1 else sims

    # -- text ------------------------------------------------------------------------
    def table(self) -> str:
        """The estimates, the fit of each dataset and how the fit stopped, as text."""
        from .cli import _fmt

        def column(rows: List[List[str]], header: List[str]) -> List[str]:
            widths = [max(len(h), *(len(r[i]) for r in rows)) if rows else len(h) for i, h in enumerate(header)]
            lines = ["  ".join(h.ljust(w) for h, w in zip(header, widths)).rstrip(),
                     "  ".join("-" * w for w in widths).rstrip()]
            lines += ["  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip() for r in rows]
            return lines

        rows = []
        boot = self.uncertainty == "bootstrap"
        for p in self.parameters:
            rel = f"{100 * p.relative_error:.3g} %" if math.isfinite(p.relative_error) else "n/a"
            flag = "at lower bound" if p.at_lower else "at upper bound" if p.at_upper else ""
            row = [p.name, _fmt(p.value), _fmt(p.std_error), rel]
            if boot:
                row += [_fmt(p.bootstrap_std_error), f"{_fmt(p.interval[0])} .. {_fmt(p.interval[1])}"]
            rows.append(row + [p.unit, _fmt(p.start), f"{_fmt(p.lower)} .. {_fmt(p.upper)}", p.scale, flag])
        header = ["parameter", "estimate", "std error", "rel."]
        if boot:
            level = f"{100 * self.interval_level:g} %" if math.isfinite(self.interval_level) else "interval"
            header += ["bootstrap se", f"{level} interval"]
        lines = column(rows, header + ["unit", "start", "bounds", "scale", ""])
        lines.append("")
        rows = [[d.name, d.case_name, str(d.points) + (f" (+{d.skipped} skipped)" if d.skipped else ""),
                 _fmt(d.rmse), _fmt(d.nrmse), _fmt(d.max_abs_error), _fmt(d.weight)] for d in self.datasets]
        lines += column(rows, ["dataset", "case", "points", "rmse", "nrmse", "max |error|", "weight"])
        lines.append("")
        n = len(self.parameters)
        if n > 1 and np.isfinite(self.correlation).all():
            off = np.abs(self.correlation - np.eye(n))
            i, j = np.unravel_index(int(np.argmax(off)), off.shape)
            lines.append(f"largest correlation: {self.correlation[i, j]:+.3f} "
                         f"({self.parameters[i].name}, {self.parameters[j].name})")
        failed = f" ({self.failed_simulations} failed)" if self.failed_simulations else ""
        lines.append(f"objective S = {_fmt(self.objective)}, sigma^2 = {_fmt(self.sigma2)}, "
                     f"{self.residual_count} residuals")
        lines.append(f"{self.method}{' + least_squares' if self.refined else ''}: {self.stop_reason} after "
                     f"{self.iterations} iterations, {self.simulations} simulations{failed}, "
                     f"{self.wall_time_s:.1f} s")
        if boot:
            lines.append(f"bootstrap: {self.bootstrap_samples} refits"
                         + (f" ({self.bootstrap_unconverged} unconverged)" if self.bootstrap_unconverged else ""))
        lines.append(self.message)
        lines += [f"note: {n}" for n in self.notes]
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.table()

    def __repr__(self) -> str:
        values = ", ".join(f"{p.name}={p.value:.6g}" for p in self.parameters)
        return f"<CalibrationResult {self.stop_reason}, S={self.objective:.6g}, {values}>"

    # -- serialisation -------------------------------------------------------------
    def to_dict(self) -> Dict[str, Any]:
        """Every field as JSON-ready values (NaN as ``None``, arrays as lists),
        including the calibrated decks. :meth:`from_dict` reads it back."""
        return _nan_to_none({
            "parameters": [{"label": p.name, "path": p.path, "case_index": -1 if p.case is None else p.case,
                            "estimate": p.value, "standard_error": p.std_error, "initial": p.start,
                            "lower": p.lower, "upper": p.upper, "at_lower": p.at_lower, "at_upper": p.at_upper,
                            "scale": p.scale, "unit": p.unit,
                            "bootstrap_standard_error": p.bootstrap_std_error,
                            "interval_lower": p.interval[0], "interval_upper": p.interval[1],
                            "bootstrap_at_bound": p.bootstrap_at_bound} for p in self.parameters],
            "correlation": self.correlation,
            "datasets": [{"case_index": d.case, "case_name": d.case_name, "name": d.name, "points": d.points,
                          "skipped": d.skipped, **{k: getattr(d, k) for k in _FLOATS},
                          **{k: getattr(d, k) for k in _ARRAYS}} for d in self.datasets],
            "trace": [dict(t) for t in self.trace],
            "objective": self.objective, "sigma2": self.sigma2, "residuals": self.residual_count,
            "simulations": self.simulations, "failed_simulations": self.failed_simulations,
            "iterations": self.iterations, "wall_time_s": self.wall_time_s, "solver": self.method,
            "refined": self.refined, "stop_reason": self.stop_reason, "message": self.message,
            "notes": self.notes, "cancelled": self.cancelled, "ok": self.ok,
            "case_names": self.case_names, "case_settings": self._data.get("case_settings", []),
            "calibrated_decks": self.calibrated_decks,
            "uncertainty": self.uncertainty, "interval_level": self.interval_level,
            "bootstrap_samples": self.bootstrap_samples, "bootstrap_unconverged": self.bootstrap_unconverged,
            "bootstrap_estimates": self.bootstrap_estimates, "bootstrap_correlation": self.bootstrap_correlation,
        })

    def to_json(self, path: Optional[str] = None, indent: Optional[int] = 1) -> str:
        """:meth:`to_dict` as JSON text, also written to ``path`` when given."""
        text = json.dumps(self.to_dict(), indent=indent)
        if path is not None:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
        return text

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "CalibrationResult":
        return cls(data)

    @classmethod
    def from_json(cls, text: str) -> "CalibrationResult":
        """A result from :meth:`to_json` text (or a path to such a file)."""
        if not text.lstrip().startswith("{"):
            with open(text, encoding="utf-8") as f:
                text = f.read()
        return cls(json.loads(text))

    # -- plot ------------------------------------------------------------------------
    def _start_series(self, d: DatasetFit) -> Optional[Tuple[np.ndarray, np.ndarray]]:
        """The dataset's simulated counterpart at the starting values (one run of its case)."""
        from . import Simulation

        if not self.calibrated_decks:
            return None
        sim = Simulation.from_json(self.calibrated_decks[d.case])
        settings = self._data.get("case_settings") or []
        if d.case < len(settings):
            for path, text in (settings[d.case].get("settings") or {}).items():
                sim.set(path, text)
            if settings[d.case].get("cycles"):
                sim.cycle.number_of_cycles = settings[d.case]["cycles"]
        for p in self.parameters:
            if p.case is None or p.case == d.case:
                sim.set(p.path, p.start)
        if not sim.run().ok:
            return None
        x, y = sim.experimental_data[d.name].simulated(sim)
        return np.asarray(x), np.asarray(y)

    def plot(self, dataset: Union[str, int, None] = None, start: bool = True, axes: Any = None):
        """Plot the measured points, the simulated curve at the estimate and
        (``start=True``: one more run per dataset's case) at the start, with
        the residuals below. ``dataset`` picks one (name or index; default:
        every dataset, one column each). Needs matplotlib. Returns the figure."""
        import matplotlib.pyplot as plt

        if dataset is None:
            chosen = self.datasets
        elif isinstance(dataset, int):
            chosen = [self.datasets[dataset]]
        else:
            chosen = [d for d in self.datasets if d.name == dataset]
            if not chosen:
                raise KeyError(f"no dataset {dataset!r}; have {[d.name for d in self.datasets]}")
        if axes is None:
            fig, axes = plt.subplots(2, len(chosen), squeeze=False, sharex="col",
                                     gridspec_kw={"height_ratios": [3, 1]}, figsize=(5 * len(chosen), 5))
        else:
            axes = np.asarray(axes).reshape(2, len(chosen))
            fig = axes[0, 0].figure
        for k, d in enumerate(chosen):
            top, bottom = axes[0, k], axes[1, k]
            top.plot(d.x, d.measured, "o", ms=3, label="measured")
            if start:
                s = self._start_series(d)
                if s is not None:
                    top.plot(s[0], s[1], "--", label="start")
            top.plot(d.series_x, d.series_y, "-", label="calibrated")
            top.set_title(d.name if len(self.case_names) <= 1 else f"{d.name} [{d.case_name}]", fontsize="small")
            top.legend(fontsize="small")
            bottom.axhline(0.0, color="0.6", lw=0.8)
            bottom.plot(d.x, d.residuals, "o", ms=3)
            bottom.set_ylabel("residual")
        fig.tight_layout()
        return fig


# ---- the fit ----------------------------------------------------------------------

def calibrate(
    cases: Union[Any, Sequence[Any]],
    parameters: Sequence[Union[str, Parameter, tuple]],
    method: str = "least_squares",
    refine: bool = False,
    threads: Optional[int] = None,
    max_simulations: int = 500,
    max_iterations: int = 50,
    ftol: float = 1e-6,
    xtol: float = 1e-6,
    differences: str = "forward",
    fd_step: float = 1e-3,
    global_evaluations: int = 30,
    warm_start: bool = True,
    standard_errors: bool = True,
    uncertainty: str = "jacobian",
    bootstrap_samples: int = 100,
    bootstrap_max_iterations: int = 10,
    bootstrap_seed: int = 1,
    interval_level: float = 0.95,
    progress: Optional[Callable[[Dict[str, Any]], Any]] = None,
    cancel: Optional[CancelToken] = None,
) -> CalibrationResult:
    """Fit deck parameters to the measured datasets stored in the decks.

    ``cases``: one experiment or a list of them; each a Simulation (every
    bound dataset), a ``(Simulation, [dataset names], weight)`` tuple or a
    :class:`Case`. ``parameters``: registry paths (bounds from the registry's
    suggested bounds), ``(path, lower, upper[, scale])`` tuples or
    :class:`Parameter` objects (shared or per case, linear or log scale).

    ``method="least_squares"`` (bounded Levenberg-Marquardt, the default) is
    fast and gives standard errors; ``"global"`` (MaxLIPO over the bounds,
    ``global_evaluations`` candidates) is for a poor start or several minima,
    and ``refine=True`` polishes its best point with least squares.
    ``differences="central"`` doubles the cost of a Jacobian but is needed
    for strongly correlated parameters. ``max_simulations`` caps the runs
    (one case run is one simulation); ``ftol`` / ``xtol`` stop least squares
    on a small relative change of the objective / of the normalised values.
    ``threads`` runs that many simulations at once (default: the cores - 1).
    ``warm_start`` starts a cyclic deck's runs from the nearest cached
    steady state.

    ``uncertainty="bootstrap"`` adds a residual bootstrap after the fit:
    ``bootstrap_samples`` refits (each at most ``bootstrap_max_iterations``
    iterations, from the estimate) to data made from the fitted curve and
    resampled residuals, drawn with ``bootstrap_seed``. Each estimate then
    has ``bootstrap_std_error`` and a percentile ``interval`` at
    ``interval_level``. Use it where the Jacobian standard errors are
    doubtful: a parameter at a bound, strongly correlated parameters. It
    costs about ``bootstrap_samples`` times a short fit.

    ``progress(info)`` is called after each iteration with ``solver``,
    ``iteration``, ``objective``, ``values`` (per estimate, SI),
    ``simulations`` and ``bootstrap_sample`` (0 during the fit, ``k`` after
    bootstrap refit ``k``); returning ``False`` stops the fit. ``cancel`` is a
    :class:`CancelToken`. Raises ``ValueError`` for an invalid problem (an
    unknown path, a dataset that is missing or not bound to an observable,
    bad bounds), before any run.
    """
    if method not in METHODS:
        raise ValueError(f"method is 'least_squares' or 'global'; got {method!r}")
    if differences not in DIFFERENCES:
        raise ValueError(f"differences is 'forward' or 'central'; got {differences!r}")
    if uncertainty not in UNCERTAINTIES:
        raise ValueError(f"uncertainty is 'jacobian' or 'bootstrap'; got {uncertainty!r}")
    if isinstance(cases, (Case, tuple)) or hasattr(cases, "to_json"):
        cases = [cases]
    case_list = [Case.of(c) for c in cases]
    if not case_list:
        raise ValueError("a calibration needs at least one case")
    if isinstance(parameters, (str, Parameter)):
        parameters = [parameters]
    params = [_parameter(p) for p in parameters]
    if not params:
        raise ValueError("a calibration needs at least one parameter")
    first = case_list[0].sim
    engine_cases = [c._to_engine() for c in case_list]
    engine_params = [_parameter_to_engine(p, first) for p in params]
    options = {"method": method, "refine": bool(refine), "threads": 0 if threads is None else int(threads),
               "max_simulations": int(max_simulations), "max_iterations": int(max_iterations),
               "ftol": float(ftol), "xtol": float(xtol), "differences": differences, "fd_step": float(fd_step),
               "global_evaluations": int(global_evaluations), "warm_start": bool(warm_start),
               "standard_errors": bool(standard_errors), "uncertainty": uncertainty,
               "bootstrap_samples": int(bootstrap_samples),
               "bootstrap_max_iterations": int(bootstrap_max_iterations),
               "bootstrap_seed": int(bootstrap_seed), "interval_level": float(interval_level)}
    raw = _core.calibrate(engine_cases, engine_params, options, progress, cancel)
    unit_of = {}
    for p in params:
        info = first._index().find(p.path)
        unit_of[p.path] = info.unit if info is not None and info.unit not in ("-",) else ""
    for p in raw["parameters"]:
        p["unit"] = unit_of.get(p["path"], "")
    names = {d["case_index"]: d["case_name"] for d in raw["datasets"]}
    raw["case_names"] = [names.get(i, f"case {i + 1}") for i in range(len(case_list))]
    raw["case_settings"] = [{"settings": c["settings"], "cycles": c["cycles"]} for c in engine_cases]
    return CalibrationResult(raw, case_list)


# ---- degradation (fitting) ---------------------------------------------------
#
# Fit a sorbent-degradation mechanism (objects/degradation.h) to ageing data
# measured at constant conditions, without a bed run: the engine's
# adsim/solver/degradation_fit.h.


@dataclass
class DegradationSeries:
    """One ageing series: the remaining capacity fraction a(t) at a constant state.

    Bare numbers are SI (K, Pa, s, mol/kg); pint quantities are converted
    (``u.Quantity(90, "degC")``, ``np.array(hours) * u.hour``). ``activity`` is
    a fraction (1 = fresh), not a percentage. ``pressure`` is the total
    pressure; ``None`` means 1e5 Pa, or the sum of the partial pressures when
    that is larger. ``loading`` gives q_<C> [mol/kg] for a rate that reads it.
    ``weight`` is one non-negative weight per point (default 1).
    """

    temperature: Any
    time: Any
    activity: Any
    partial_pressure: Optional[Dict[str, Any]] = None
    pressure: Any = None
    loading: Optional[Dict[str, Any]] = None
    weight: Any = None
    initial_activity: float = 1.0
    name: str = ""


def _si_scalar(value: Any, unit: str, what: str) -> Optional[float]:
    if value is None:
        return None
    if units.is_quantity(value):
        return units._quantity_to(value, unit, what)
    return float(value)


def _si_array(value: Any, unit: str, what: str) -> List[float]:
    if value is None:
        return []
    if units.is_quantity(value):
        magnitude = np.atleast_1d(np.asarray(value.magnitude, dtype=float))
        factor = units._quantity_to(1.0 * value.units, unit, what)
        return [float(v) * factor for v in magnitude]
    return [float(v) for v in np.atleast_1d(np.asarray(value, dtype=float))]


def _activity_array(value: Any, what: str) -> List[float]:
    if units.is_quantity(value):
        value = value.to("dimensionless").magnitude
    return [float(v) for v in np.atleast_1d(np.asarray(value, dtype=float))]


def _series_to_engine(item: Any, index: int) -> Dict[str, Any]:
    if isinstance(item, DegradationSeries):
        d = {f.name: getattr(item, f.name) for f in fields(item)}
    elif isinstance(item, dict):
        known = {f.name for f in fields(DegradationSeries)}
        unknown = sorted(set(item) - known)
        if unknown:
            raise ValueError(f"unknown series field(s) {unknown}; expected some of {sorted(known)}")
        d = dict(item)
    else:
        raise TypeError(f"a degradation series is a DegradationSeries or a dict, got {type(item).__name__}")
    who = f"series {d.get('name') or index + 1}"
    for key in ("temperature", "time", "activity"):
        if d.get(key) is None:
            raise ValueError(f"{who}: {key} is required")
    return {
        "name": str(d.get("name") or ""),
        "temperature": _si_scalar(d["temperature"], "K", f"{who} temperature"),
        "pressure": _si_scalar(d.get("pressure"), "Pa", f"{who} pressure"),
        "partial_pressure": {c: _si_scalar(v, "Pa", f"{who} partial pressure of {c}")
                             for c, v in (d.get("partial_pressure") or {}).items()},
        "loading": {c: _si_scalar(v, "mol/kg", f"{who} loading of {c}") for c, v in (d.get("loading") or {}).items()},
        "time": _si_array(d["time"], "s", f"{who} time"),
        "activity": _activity_array(d["activity"], f"{who} activity"),
        "weight": None if d.get("weight") is None else _activity_array(d["weight"], f"{who} weight"),
        "initial_activity": float(d.get("initial_activity", 1.0)),
    }


def _leaf(name: str) -> str:
    """The engine's leaf name: ``rate.`` in front of a rate parameter."""
    return name if name == "activity_order" or name.startswith("rate.") else "rate." + name


class DegradationFitResult:
    """The result of :func:`fit_degradation`.

    ``parameters`` holds every leaf of the fitted mechanism (``activity_order``,
    ``rate.pre_exp_factor``, ``rate.activation_energy``, ``rate.order[C]``, ...)
    in the deck's units; ``std_errors`` the one-sigma standard errors of the
    free ones (NaN when the data do not fix them); ``covariance`` and
    ``correlation`` are over ``free`` in that order. ``ln_k_ref`` is the
    well-conditioned form of each fitted pre-exponential factor, ln of the
    rate constant at ``t_ref``, with ``ln_k_ref_std_error``.
    """

    def __init__(self, raw: Dict[str, Any], mechanism: Dict[str, Any], series: List[Dict[str, Any]]):
        self.ok: bool = bool(raw["ok"])
        self.converged: bool = bool(raw["converged"])
        self.error: str = raw["error"]
        self.warning: str = raw["warning"]
        self.stop_reason: str = raw["stop_reason"]
        self.parameters: Dict[str, float] = {p["name"]: p["value"] for p in raw["params"]}
        self.std_errors: Dict[str, float] = {p["name"]: p["std_error"] for p in raw["params"] if not p["fixed"]}
        self.at_bound: List[str] = [p["name"] for p in raw["params"] if p["at_bound"]]
        self.free: List[str] = list(raw["free"])
        self.covariance = np.array(raw["covariance"], dtype=float).reshape(len(self.free), len(self.free))
        self.correlation = np.array(raw["correlation"], dtype=float).reshape(len(self.free), len(self.free))
        self.t_ref: float = raw["t_ref"]
        self.ln_k_ref: Dict[str, float] = dict(raw["ln_k_ref"])
        self.ln_k_ref_std_error: Dict[str, float] = dict(raw["ln_k_ref_std_error"])
        self.sse: float = raw["sse"]
        self.rmse: float = raw["rmse"]
        self.r2: float = raw["r2"]
        self.n: int = raw["n"]
        self.dof: int = raw["dof"]
        self.evaluations: int = raw["evaluations"]
        self.kind: str = mechanism["kind"]
        self.basis: str = mechanism["basis"]
        self.target: str = mechanism["target"]
        self.expression: Optional[str] = mechanism.get("expression")
        #: One dict per series: name, time [s], activity (measured), fit, residual (fit - measured), rmse.
        self.series: List[Dict[str, Any]] = []
        for s, f in zip(series, raw["series"]):
            self.series.append({"name": s["name"], "time": np.asarray(s["time"]), "activity": np.asarray(s["activity"]),
                                "fit": np.asarray(f["fit"]), "residual": np.asarray(f["residual"]), "rmse": f["rmse"]})

    def mechanism(self) -> Dict[str, Any]:
        """The fitted mechanism as a spec: kind, basis, target, expression and every value."""
        return {"kind": self.kind, "basis": self.basis, "target": self.target,
                "expression": self.expression, "values": dict(self.parameters)}

    def predict(self, data: Sequence[Any]) -> List[np.ndarray]:
        """The fitted model's activity at each point of each series of ``data``."""
        return evaluate_degradation(data, **{k: v for k, v in self.mechanism().items()})

    def apply(self, sim: "Simulation", adsorbent: Any, name: str = "Fitted", mechanism: Any = None) -> int:
        """Write the fitted mechanism into ``sim`` on ``adsorbent`` (name, ID or object).

        Without ``mechanism`` a new mechanism ``name`` is added; with one (its name or ID)
        that mechanism is changed to the fitted kind, target and values. The target must be
        ``"*"`` or a component the adsorbent has an isotherm for. Returns the mechanism's ID.
        """
        if not self.ok:
            raise ValueError(f"the fit failed, nothing to apply: {self.error}")
        edit = sim.edit
        aid = adsorbent.id if hasattr(adsorbent, "id") and not isinstance(adsorbent, (str, int)) \
            else sim.adsorbents[adsorbent].id
        if mechanism is None:
            m = edit.add_degradation(aid, name, self.target, self.kind)
        else:
            m = edit._mech(aid, mechanism)[1]
            current = {d["id"]: d for d in edit.degradation_mechanisms(aid)}[m]
            if current["kind"] != self.kind:
                edit.set_degradation_kind(aid, m, self.kind)
            if current["target"] != self.target:
                edit.set_degradation_target(aid, m, self.target)
        path = f"adsorbent[{aid}].degradation[{m}]."
        sim[path + "basis"] = self.basis
        if self.kind == "expression" and self.expression:
            sim[path + "rate.expression"] = self.expression
        # LHHW structure: as many denominators and adsorption terms as the fit has.
        if self.kind == "lhhw":
            import re
            need: Dict[int, int] = {}
            for leaf in self.parameters:
                hit = re.match(r"rate\.denominator\[(\d+)\](?:\.adsorption\[(\d+)\])?", leaf)
                if hit:
                    k = int(hit.group(1))
                    need[k] = max(need.get(k, 0), int(hit.group(2) or 0))
            view = next(a for a in sim.deck_view()["adsorbents"] if a["id"] == aid)
            mech = next(x for x in view["degradation"]["mechanisms"] if x["id"] == m)
            have = {d["index"]: len(d["terms"]) for d in mech.get("denominators", [])}
            for k in sorted(need):
                while k not in have:
                    have[edit.add_degradation_denominator(aid, m)] = 0
                while have[k] < need[k]:
                    edit.add_degradation_adsorption_term(aid, m, k)
                    have[k] += 1
        for leaf, value in self.parameters.items():
            hit = leaf.startswith("rate.order[") and leaf.endswith("]")
            if hit:
                edit.set_degradation_order(aid, m, leaf[len("rate.order["):-1], value)
            else:
                sim[path + leaf] = value
        return m

    def table(self) -> str:
        """The parameters, their standard errors and the fit, as text."""
        from .cli import _fmt

        rows = []
        for name, value in self.parameters.items():
            free = name in self.std_errors
            se = self.std_errors.get(name, math.nan)
            rel = f"{100 * se / abs(value):.3g} %" if free and math.isfinite(se) and value != 0 else ""
            flag = "at bound" if name in self.at_bound else ""
            rows.append([name, _fmt(value), _fmt(se) if free else "held", rel, flag])
        header = ["parameter", "value", "std error", "rel.", ""]
        widths = [max(len(h), *(len(r[i]) for r in rows)) for i, h in enumerate(header)]
        lines = ["  ".join(h.ljust(w) for h, w in zip(header, widths)).rstrip(),
                 "  ".join("-" * w for w in widths).rstrip()]
        lines += ["  ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip() for r in rows]
        for name, v in self.ln_k_ref.items():
            lines.append(f"ln k_ref of {name} at {self.t_ref:g} K: {_fmt(v)} +/- "
                         f"{_fmt(self.ln_k_ref_std_error.get(name, math.nan))}")
        lines.append(f"n = {self.n}, dof = {self.dof}, RMSE = {_fmt(self.rmse)}, R2 = {self.r2:.6f}, "
                     f"evaluations = {self.evaluations}")
        lines.append(self.stop_reason)
        if self.warning:
            lines.append("warning: " + self.warning)
        return "\n".join(lines)

    def __repr__(self) -> str:
        if not self.ok:
            return f"DegradationFitResult(ok=False, error={self.error!r})"
        values = ", ".join(f"{k}={self.parameters[k]:.6g}" for k in self.free)
        return f"DegradationFitResult({values}, rmse={self.rmse:.3g}, r2={self.r2:.6f})"


def _mechanism_spec(kind: str, basis: str, target: str, expression: Optional[str], values: Optional[Dict[str, float]],
                    orders: Optional[Dict[str, float]], activity_order: Optional[float]) -> Dict[str, Any]:
    if basis not in ("partial_pressure", "concentration"):
        raise ValueError(f"unknown rate basis {basis!r}; expected 'partial_pressure' or 'concentration'")
    held: Dict[str, float] = {}
    for c, n in (orders or {}).items():
        held[_leaf(f"order[{c}]")] = float(n)
    if activity_order is not None:
        held["activity_order"] = float(activity_order)
    for k, v in (values or {}).items():
        held[_leaf(k)] = float(v)
    return {"kind": kind, "basis": basis, "target": target or "*", "expression": expression, "values": held}


def evaluate_degradation(
    data: Sequence[Any],
    kind: str = "power_law",
    *,
    values: Optional[Dict[str, float]] = None,
    orders: Optional[Dict[str, float]] = None,
    activity_order: Optional[float] = None,
    basis: str = "partial_pressure",
    target: str = "*",
    expression: Optional[str] = None,
) -> List[np.ndarray]:
    """The activity a(t) of a degradation mechanism at each point of each series.

    ``data`` and the mechanism arguments are as in :func:`fit_degradation`
    (``activity`` may be left out of a series). Uses the engine's
    ``ActivityAtConstantState``.
    """
    series = []
    for i, item in enumerate(data):
        d = dict(item) if isinstance(item, dict) else {f.name: getattr(item, f.name) for f in fields(item)}
        if d.get("activity") is None:
            d["activity"] = np.ones(len(_si_array(d.get("time"), "s", "time")))
        series.append(_series_to_engine(d, i))
    spec = _mechanism_spec(kind, basis, target, expression, values, orders, activity_order)
    return list(_core.evaluate_degradation(series, spec))


def fit_degradation(
    data: Sequence[Any],
    kind: str = "power_law",
    *,
    free: Sequence[str] = ("pre_exp_factor", "activation_energy"),
    orders: Optional[Dict[str, float]] = None,
    activity_order: Optional[float] = None,
    values: Optional[Dict[str, float]] = None,
    initial: Optional[Dict[str, float]] = None,
    bounds: Optional[Dict[str, Tuple[float, float]]] = None,
    log_scale: Sequence[str] = (),
    basis: str = "partial_pressure",
    target: str = "*",
    expression: Optional[str] = None,
    t_ref: Optional[float] = None,
    max_global_evals: int = 0,
    max_local_evals: int = 4000,
    activity_tolerance: float = 0.05,
) -> DegradationFitResult:
    """Fit a degradation mechanism to ageing data measured at constant conditions.

    ``data`` is a list of series (:class:`DegradationSeries` or dicts with the
    same fields): the remaining capacity fraction ``activity`` against
    ``time`` at a stated ``temperature`` and ``partial_pressure`` (several
    series at different temperatures and partial pressures identify the
    activation energy and the orders). No bed is run: each point is the
    engine's ``ActivityAtConstantState`` for one mechanism.

    The mechanism: ``kind`` (``power_law``, ``lhhw`` irreversible, or
    ``expression`` with ``expression``), ``basis``, ``target`` (``"*"`` or a
    component), the reaction ``orders`` ({component: n}), the
    ``activity_order`` n_a and any other held ``values`` (leaf: value). The
    parameters in ``free`` are fitted; the leaf names are ``pre_exp_factor``,
    ``activation_energy``, ``order[C]``, ``activity_order`` and the LHHW
    ``denominator[k]...`` leaves. ``initial``, ``bounds`` and ``log_scale``
    override the defaults per free parameter. A pre-exponential factor is
    searched as ln k_ref, its rate constant at the reference temperature
    ``t_ref`` (default: the mean series temperature), so its ``bounds``
    bound k_ref, not A. Activation energies default to 0..300 kJ/mol,
    orders to 0..3 and the activity order to 0..4.

    All values are in the deck's units: on the partial-pressure basis a
    power-law A is in 1/(s bar^n). Returns a :class:`DegradationFitResult`;
    check ``result.ok``, ``result.error`` and ``result.warning``.
    """
    if isinstance(free, str):
        free = [free]
    series = [_series_to_engine(item, i) for i, item in enumerate(data)]
    spec = _mechanism_spec(kind, basis, target, expression, values, orders, activity_order)
    free_leaves = [_leaf(n) for n in free]
    for group, label in ((initial or {}, "initial"), (bounds or {}, "bounds"), ({n: 0 for n in log_scale}, "log_scale")):
        for k in group:
            if _leaf(k) not in free_leaves:
                raise ValueError(f"{label} names {k!r}, which is not in free {list(free)}")
    initial_l = {_leaf(k): float(v) for k, v in (initial or {}).items()}
    bounds_l = {_leaf(k): (float(v[0]), float(v[1])) for k, v in (bounds or {}).items()}
    log_l = {_leaf(k) for k in log_scale}
    free_specs = []
    for leaf in free_leaves:
        lo, hi = bounds_l.get(leaf, (None, None))
        free_specs.append({"name": leaf, "initial": initial_l.get(leaf), "lower": lo, "upper": hi,
                           "log_scale": leaf in log_l})
    options = {"max_global_evals": max_global_evals, "max_local_evals": max_local_evals,
               "t_ref": t_ref, "activity_tolerance": activity_tolerance}
    raw = _core.fit_degradation(series, spec, free_specs, options)
    return DegradationFitResult(raw, spec, series)
