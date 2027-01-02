"""Optimisation of a deck, single- or multi-objective, with warm-started candidates.

Searches registry paths within bounds for the lowest cost, where the cost is
built from the KPIs of each candidate's last cycle::

    import skarstrom
    from skarstrom import optimisation as opt

    sim = skarstrom.examples.Perez2019_A.load()
    result = opt.optimise(
        sim,
        {"step[Feed].time": (60, 150), "step[Evacuation].bottom.pressure_double_exponential_end": (2e3, 6e3)},
        objectives=[opt.maximise("CarbonDioxide", "recovery")],
        constraints=[opt.at_least("CarbonDioxide", "purity", 0.9, penalty=10)],
        evaluations=20,
    )
    result.x, result.cost, result.kpis      # the optimum, its cold cost and KPIs
    result.table()                         # every evaluation (pandas DataFrame)

:func:`pareto` returns the trade-off between two or more objectives instead
(the non-dominated set), e.g. purity against recovery::

    front = opt.pareto(sim, {"step[Feed].time": (60, 150)},
                       objectives=[opt.maximise("CarbonDioxide", "purity"),
                                   opt.maximise("CarbonDioxide", "recovery")],
                       evaluations=30, seeds=[{"step[Feed].time": 99}])
    front.front, front.front_table(), front.table()

The search is the engine's ``GlobalOptimizer`` (dlib's MaxLIPO with a trust
region; ``adsim/solver/optimisation.h``). Each candidate is run on a fresh copy
of the deck. With ``warm_start`` (default) it starts from the cyclic steady
state of the nearest candidate evaluated so far (Euclidean distance in the
variables scaled to [0, 1] by their bounds), which saves cycles; a state that
does not fit (a structural change) is skipped with a note. The optimum is then
re-run from the deck's initial conditions (``rerun_cold``, default) and that
cold value is the reported one; ``search_cost`` is the value the search saw.

The cost is minimised: ``+weight * KPI`` for :func:`minimise` terms,
``-weight * KPI`` for :func:`maximise` terms, plus ``penalty * violation`` per
constraint. A candidate whose run fails, or whose KPI is undefined, costs
1e10.

A lifetime KPI as an objective or constraint (``cost_per_kg_life``,
``ncrc_life``, ...; :data:`LIFETIME_KPIS`) makes every candidate a lifetime
run (``Simulation.run_lifetime``), cold at its start; per-cycle KPI terms of
the same problem read the first epoch (the fresh sorbent), and the optimum's
:class:`~skarstrom.model.LifetimeResult` is ``result.lifetime``::

    result = opt.optimise(sim, {"variable[T_cool_end]": (313.15, 363.15)},
                          objectives=[opt.minimise("CarbonDioxide", "cost_per_kg_life")],
                          lifetime={"replacement": "interval", "max_activity_change": 0.05},
                          evaluations=12)
    result.lifetime.yearly

For a loop of your own (SciPy, Optuna, an ask/tell front end), use
:class:`StateCache` and :func:`run_warm` directly::

    cache = opt.StateCache(lower, upper)
    for x in candidates:
        cand = sim.copy(); ...set x...
        result, info = opt.run_warm(cand, cache, x)    # starts from the nearest cached state
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from . import _core, units
from ._core import StateCache

if TYPE_CHECKING:  # pragma: no cover
    from . import Simulation

__all__ = [
    "LIFETIME_KPIS",
    "Bounds",
    "Constraint",
    "LIMITS",
    "Limit",
    "Objective",
    "OptimisationResult",
    "ParetoResult",
    "StateCache",
    "at_least",
    "at_most",
    "bounds",
    "limit",
    "maximise",
    "minimise",
    "optimise",
    "optimise_problem",
    "pareto",
    "problem_manifest",
    "run_warm",
]

# The lifetime KPIs (LifetimeResult.kpis): a term on one makes every candidate a lifetime run.
# Each is also accepted as "life:<key>". The other keys of LifetimeResult.kpis (replacements,
# operating_years, cycles, mean_capacity_at_replacement) are not objectives.
LIFETIME_KPIS = ("cost_per_kg_life", "cost_per_kg_life_undiscounted", "net_removed_kg_life",
                 "net_removal_efficiency_life", "ncrc_life", "ncrc_life_undiscounted", "productivity_life",
                 "energy_per_kg_life", "thermal_per_kg_life", "product_kg", "sorbent_used_kg")
KPIS = ("purity", "recovery", "productivity_mass", "productivity_volume", "energy_consumption",
        "electrical_energy", "production_rate", "thermal_energy", "cooling_duty", "bed_volumes_treated", "bv10",
        "bv50", "carbon_use_rate", "net_removal_efficiency", "net_removal_rate", "ncrc", "conversion",
        "selectivity", "reaction_yield", "space_time_yield", "peak_temperature", "product_water_ppmv",
        "product_dew_point", "product_dew_point_atm", "dew_point_mean", "dew_point_mean_atm", "dew_point_max",
        "dew_point_max_atm", "plant_trains", "plant_trains_installed", "plant_vessel_diameter", "plant_vessels",
        "plant_bed_volume", "plant_adsorbent_mass", "plant_inert_mass", "plant_footprint") + LIFETIME_KPIS
# The operating limits a candidate can be held to (Limit): the measure, its sense and unit.
LIMITS = {"fluidisation": ("<=", ""), "min_pressure": (">=", "Pa"), "pressure_drop": ("<=", "Pa/m"),
          "healthy_css": (">=", ""), "dew_point": ("<=", "K"), "water_ppmv": ("<=", "ppmv")}
# The lifetime options: run options (as Simulation.run_lifetime) and deck settings (lifetime.<key>).
_LIFETIME_RUN_OPTIONS = ("replacement", "integrator", "fixed_cycles", "reuse_lives", "max_epochs")
_LIFETIME_SETTINGS = ("max_activity_change", "capacity_threshold", "max_epoch_years")
# The KPIs of a step reference "step[<ID or name>]": the pressure the step ends at [Pa].
STEP_KPIS = ("end_pressure_bottom", "end_pressure_top", "end_pressure_min", "end_pressure_mean",
             "end_pressure_max")


@dataclass(frozen=True)
class Objective:
    """One objective term: a tracked component's KPI, minimised or maximised.

    ``component`` may instead be a step reference ``"step[<ID or name>]"`` with
    a step-end pressure ``kpi`` (``end_pressure_bottom``, ``end_pressure_top``,
    ``end_pressure_min``, ``end_pressure_mean``, ``end_pressure_max``; Pa), e.g.
    ``at_least("step[Evacuation]", "end_pressure_bottom", 1e4)``.
    """

    component: str
    kpi: str
    direction: str = "max"  # "min" or "max"
    weight: float = 1.0


@dataclass(frozen=True)
class Constraint:
    """One soft constraint: ``penalty * violation`` is added to the cost.

    The violation is in the KPI's unit (Pa for a step-end pressure), so scale
    ``penalty`` to it. ``component`` is a tracked component or a step
    reference, as for :class:`Objective`.
    """

    component: str
    kpi: str
    sense: str  # ">=" or "<="
    target: float
    penalty: float = 1.0


@dataclass(frozen=True)
class Limit:
    """One operating limit: ``penalty * violation`` is added to the cost.

    ``kind`` is one of :data:`LIMITS`: ``fluidisation`` (the largest approach
    to fluidisation over the steps <= ``target``), ``min_pressure`` (the
    lowest bed pressure >= ``target``, Pa), ``pressure_drop`` (the largest
    bed pressure drop per metre <= ``target``, Pa/m), ``healthy_css`` (the
    run-health checks passed and the run reached CSS; ``target`` is not
    used), ``dew_point`` (the highest dew or frost point of the product gas
    over the product steps, at the line pressure, <= ``target``, K) or
    ``water_ppmv`` (its highest water content <= ``target``, ppmv). The
    pressure limits and ``water_ppmv`` count the violation as a fraction of
    the target, so ``penalty`` does not depend on the unit. ``dew_point``
    counts it in K. To bound the mixed product or the time average, use
    :func:`at_most` with ``product_water_ppmv`` or ``dew_point_mean``.
    """

    kind: str
    target: float = 1.0
    penalty: float = 1.0

    def __post_init__(self) -> None:
        if self.kind not in LIMITS:
            raise ValueError(f"unknown operating limit {self.kind!r} ({', '.join(LIMITS)})")


def limit(kind: str, target: Any = 1.0, penalty: float = 1.0) -> Limit:
    """``Limit(kind, target, penalty)``: an operating limit. ``target`` is in
    SI units (Pa, Pa/m, K; ppmv for ``water_ppmv``) or a pint Quantity, e.g.
    ``limit("dew_point", u.Quantity(-40, "degC"))``."""
    if units.is_quantity(target):
        target = float(target.to_base_units().magnitude)
    return Limit(kind, float(target), float(penalty))


@dataclass(frozen=True)
class Bounds:
    """The search range of one decision variable. ``scale="log"`` searches the
    logarithm of the value (bounds > 0), for a quantity that spans orders of
    magnitude. A plain ``(lower, upper)`` tuple is ``Bounds(lower, upper)``;
    ``(lower, upper, "log")`` is the log-scale form."""

    lower: Any
    upper: Any
    scale: str = "linear"  # "linear" or "log"

    def __post_init__(self) -> None:
        if self.scale not in ("linear", "log"):
            raise ValueError(f"a variable's scale is 'linear' or 'log', not {self.scale!r}")


def bounds(lower: Any, upper: Any, scale: str = "linear") -> Bounds:
    """``Bounds(lower, upper, scale)``: the range of a decision variable."""
    return Bounds(lower, upper, scale)


def _as_bounds(path: str, value: Any) -> Bounds:
    if isinstance(value, Bounds):
        return value
    if isinstance(value, (tuple, list)) and len(value) in (2, 3):
        return Bounds(*value)
    raise ValueError(f"variable {path!r}: give (lower, upper), (lower, upper, 'log') or opt.bounds(...)")


def minimise(component: str, kpi: str, weight: float = 1.0) -> Objective:
    return Objective(component, kpi, "min", float(weight))


def maximise(component: str, kpi: str, weight: float = 1.0) -> Objective:
    return Objective(component, kpi, "max", float(weight))


def at_least(component: str, kpi: str, target: float, penalty: float = 1.0) -> Constraint:
    return Constraint(component, kpi, ">=", float(target), float(penalty))


def at_most(component: str, kpi: str, target: float, penalty: float = 1.0) -> Constraint:
    return Constraint(component, kpi, "<=", float(target), float(penalty))


def run_warm(sim: "Simulation", cache: StateCache, x: Sequence[float], cycles: Optional[int] = None,
             progress: Optional[Callable] = None, log_level: str = "low",
             on_message: Optional[Callable] = None) -> Tuple[Any, Dict[str, Any]]:
    """Run ``sim`` from the state in ``cache`` nearest to ``x`` and cache its
    final state under ``x``. Returns ``(RunResult, info)``; ``info`` has
    ``warm``, ``distance``, ``start_cycles``, ``skipped``, ``retried_cold``,
    ``cached`` and ``note`` (why a warm start was skipped or repeated cold).
    ``x`` is in the units of the cache's bounds (or already scaled for a cache
    made without bounds)."""
    return _core.run_with_state_cache(sim._sim, cache, [float(v) for v in x], cycles, progress, log_level,
                                      on_message)


def _nan(x: Any) -> Any:
    return None if isinstance(x, float) and not math.isfinite(x) else x


class OptimisationResult:
    """The outcome of :func:`optimise`."""

    def __init__(self, paths: List[str], raw: Dict[str, Any], assign: Optional[Dict[str, str]] = None,
                 positions: Sequence[float] = ()) -> None:
        self.paths = paths
        self.raw = raw
        self._positions = list(positions)
        #: The dependent values written for every candidate: path -> expression.
        self.assign: Dict[str, str] = dict(assign or {})
        #: The optimum: decision variable (path or call-level name) -> value (SI units).
        self.x: Dict[str, float] = dict(zip(paths, raw["x"]))
        #: The optimum's cost: the cold re-run's, or the search's without it.
        self.cost: float = raw["cost"]
        #: The optimum's cost as the (warm-started) search evaluated it.
        self.search_cost: float = raw["search_cost"]
        self.best_index: int = raw["best_index"]
        #: The cold re-run of the optimum (a dict like each evaluation), or None.
        self.cold: Optional[Dict[str, Any]] = raw["cold"]
        self.evaluations: List[Dict[str, Any]] = raw["evaluations"]
        self.cancelled: bool = raw["cancelled"]

    @property
    def kpis(self) -> Dict[str, Dict[str, float]]:
        """The optimum's KPIs per referenced component (from the cold re-run when there is one)."""
        if self.cold is not None:
            return self.cold["kpis"]
        if 0 <= self.best_index < len(self.evaluations):
            return self.evaluations[self.best_index]["kpis"]
        return {}

    def _optimum(self) -> Optional[Dict[str, Any]]:
        if self.cold is not None:
            return self.cold
        if 0 <= self.best_index < len(self.evaluations):
            return self.evaluations[self.best_index]
        return None

    @property
    def lifetime(self):
        """With lifetime objectives: the optimum's lifetime run (a
        :class:`~skarstrom.model.LifetimeResult`); None otherwise."""
        best = self._optimum()
        raw = best.get("lifetime") if best is not None else None
        return _lifetime_result(raw, self._positions)

    @property
    def assigned(self) -> Dict[str, float]:
        """The values the assignments wrote at the optimum: path -> value (SI units)."""
        best = self._optimum()
        return dict(zip(self.assign, best["assigned"])) if best is not None else {}

    def apply(self, sim: "Simulation") -> None:
        """Set the optimum's values in ``sim``: the registry variables, and the
        values the assignments wrote at the optimum (as numbers; a call-level
        variable is not added to the deck)."""
        for path, value in self.x.items():
            if not _is_name(path):
                sim.set(path, value)
        for path, value in self.assigned.items():
            sim.set(path, value)

    def table(self):
        """Every evaluation, then the cold re-run (index -1): values, cost, KPIs, warm start, cycles,
        wall time (pandas DataFrame)."""
        import pandas as pd

        rows = []
        for e in self.evaluations + ([self.cold] if self.cold is not None else []):
            row: Dict[str, Any] = {"index": e["index"]}
            row.update(dict(zip(self.paths, e["x"])))
            row.update({p: _nan(v) for p, v in zip(self.assign, e["assigned"])})
            row["cost"] = e["cost"]
            for comp, values in e["kpis"].items():
                for k, v in values.items():
                    row[f"{comp}.{k}"] = _nan(v)
            row.update(status=e["status"], accepted=e["accepted"], warm=e["warm"], distance=_nan(e["distance"]),
                       cycles_run=e["cycles_run"], css_reached=e["css_reached"], wall_time_s=e["wall_time_s"],
                       note=e["note"], message=e["message"])
            rows.append(row)
        return pd.DataFrame(rows)

    def __repr__(self) -> str:
        return (f"<OptimisationResult cost={self.cost:.6g} (search {self.search_cost:.6g}), "
                f"{len(self.evaluations)} evaluations, x={self.x}>")


_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\Z")


def _is_name(path: str) -> bool:
    """A bare name (a call-level variable), not a registry path."""
    return bool(_NAME.match(path))


def _lifetime_result(raw: Optional[Mapping[str, Any]], positions: Sequence[float]):
    if raw is None:
        return None
    from .model import LifetimeResult

    return LifetimeResult(raw, positions)


def _setting_text(value: Any) -> str:
    if units.is_quantity(value):
        return f"{float(value.magnitude)!r} [{value.units:~}]"
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _bound(sim: "Simulation", path: str, value: Any) -> float:
    """A bound in the variable's SI unit: a number, a pint Quantity or a text "2 min" / "2 [min]"."""
    info = None if _is_name(path) else sim._index().find(path)
    si = info.unit if info is not None and info.unit_checked else None
    if isinstance(value, str):
        split = _core.split_quantity(value.strip())
        if split is None:
            try:
                return float(value)
            except ValueError:
                raise ValueError(f"{path}: the bound {value!r} is not a number or a quantity such as '2 min'") from None
        number, text_unit = split
        if not text_unit:
            return float(number)
        if si is None:
            return float(units.ureg.Quantity(float(number), text_unit).to_base_units().magnitude)
        return units.convert(float(number), text_unit, si)
    if units.is_quantity(value):
        if si is not None:
            return units._quantity_to(value, si, path)
        return float(value.to_base_units().magnitude)
    return float(value)


def _prepare(sim: "Simulation", variables: Mapping[str, Any], objectives: Sequence[Objective],
             constraints: Sequence[Constraint], settings: Optional[Mapping[str, Any]],
             assign: Optional[Mapping[str, Any]], seeds: Optional[Sequence[Any]], options: Dict[str, Any],
             lifetime: Optional[Mapping[str, Any]] = None, limits: Sequence[Limit] = ()):
    """The arguments of _core.optimise / optimise_front."""
    if not variables:
        raise ValueError("an optimisation needs at least one variable")
    if not objectives:
        raise ValueError("an optimisation needs at least one objective")
    for term in list(objectives) + list(constraints):
        if term.component.startswith("step[") and term.component.endswith("]"):
            if term.kpi not in STEP_KPIS:
                raise ValueError(f"unknown step KPI {term.kpi!r} for {term.component} ({', '.join(STEP_KPIS)})")
        elif term.kpi not in KPIS and term.kpi.removeprefix("life:") not in LIFETIME_KPIS:
            raise ValueError(f"unknown KPI {term.kpi!r} ({', '.join(KPIS)})")
    paths = list(variables)
    var_list = []
    for path in paths:
        b = _as_bounds(path, variables[path])
        var_list.append((path, _bound(sim, path, b.lower), _bound(sim, path, b.upper), b.scale == "log"))
    seed_list = []
    for k, point in enumerate(seeds or ()):
        if isinstance(point, Mapping):
            missing = [p for p in paths if p not in point]
            extra = [p for p in point if p not in variables]
            if missing or extra:
                raise ValueError(f"seed point {k + 1}: " + (f"no value for {', '.join(missing)}" if missing else
                                                            f"{', '.join(extra)} is not a variable"))
            values = [point[p] for p in paths]
        else:
            values = list(point)
            if len(values) != len(paths):
                raise ValueError(f"seed point {k + 1} has {len(values)} values; there are {len(paths)} variables")
        seed_list.append([_bound(sim, p, v) for p, v in zip(paths, values)])
    assign_text = {path: _setting_text(value) for path, value in (assign or {}).items()}
    options = dict(options)
    settings = dict(settings or {})
    if lifetime:
        unknown = [k for k in lifetime if k not in _LIFETIME_RUN_OPTIONS + _LIFETIME_SETTINGS]
        if unknown:
            raise ValueError(f"unknown lifetime option {', '.join(map(repr, unknown))} "
                             f"({', '.join(_LIFETIME_RUN_OPTIONS + _LIFETIME_SETTINGS)})")
        options["lifetime"] = {k: v for k, v in lifetime.items() if k in _LIFETIME_RUN_OPTIONS}
        for k in _LIFETIME_SETTINGS:
            if k in lifetime and lifetime[k] is not None:
                settings[f"lifetime.{k}"] = lifetime[k]
    options["settings"] = {path: _setting_text(value) for path, value in settings.items()}
    options["assign"] = assign_text
    options["seeds"] = seed_list
    options["limits"] = [{"kind": lim.kind, "target": float(lim.target), "penalty": float(lim.penalty)}
                         for lim in limits]
    objs = [{"component": o.component, "kpi": o.kpi, "direction": o.direction, "weight": o.weight} for o in objectives]
    cons = [{"component": c.component, "kpi": c.kpi, "sense": c.sense, "target": c.target, "penalty": c.penalty}
            for c in constraints]
    return paths, var_list, objs, cons, options, assign_text


def _workers(workers: Optional[int]) -> Optional[int]:
    if workers is None:
        return None
    if int(workers) < 1:
        raise ValueError("workers must be at least 1 (or None: one candidate at a time)")
    return int(workers)


def optimise(
    sim: "Simulation",
    variables: Mapping[str, Any],
    objectives: Sequence[Objective],
    constraints: Sequence[Constraint] = (),
    evaluations: int = 35,
    init_samples: int = 5,
    warm_start: bool = True,
    rerun_cold: bool = True,
    require_css: bool = False,
    cycles: Optional[int] = None,
    settings: Optional[Mapping[str, Any]] = None,
    cache_capacity: int = 64,
    progress: Optional[Callable[[Dict[str, Any]], Any]] = None,
    assign: Optional[Mapping[str, Any]] = None,
    seeds: Optional[Sequence[Any]] = None,
    lifetime: Optional[Mapping[str, Any]] = None,
    limits: Sequence[Limit] = (),
    workers: Optional[int] = None,
) -> OptimisationResult:
    """Minimise the cost of ``objectives`` and ``constraints`` over ``variables``.

    ``variables`` maps registry paths to ``(lower, upper)`` bounds (SI numbers
    or pint Quantities), ``(lower, upper, "log")`` or :func:`bounds` (a
    log-scale variable searches the logarithm of its value). A deck user
    variable is ``"variable[<name>]"``. A key that is a bare name
    (``"feed_per_cycle"``) is a call-level variable: it is not in the deck,
    and ``assign`` (path -> expression) writes the dependent registry values
    from it for each candidate, e.g. ``assign={"step[Feed].time":
    "feed_per_cycle / velocity"}``. The expressions may use the call-level
    variables and the deck's user variables. ``sim`` is not changed; the
    result reports the call-level values in ``x`` and the written values in
    ``assigned`` and the table. ``evaluations`` is the total number of runs of the
    search (``init_samples`` of them spread over the box first), plus one
    cold re-run of the optimum. ``warm_start`` starts each candidate from the
    nearest cached cyclic steady state; ``rerun_cold`` re-runs the optimum
    from the deck's initial conditions and reports that value. ``require_css``
    penalises candidates that stop at the cycle limit; ``cycles`` overrides
    the deck's cycle limit; ``settings`` (path -> value) are applied to the
    deck before any run. ``progress(evaluation)`` is called after every run
    with the evaluation's dict. ``seeds`` are points evaluated first, in
    order, each a mapping {variable: value} or a sequence in the order of
    ``variables`` (a published operating point, an earlier optimum); the
    search builds on them and they count towards ``evaluations``. ``sim`` is
    not changed (see :meth:`OptimisationResult.apply`). Ctrl-C stops the
    search.

    A lifetime KPI (:data:`LIFETIME_KPIS`) in an objective or constraint makes
    every candidate a lifetime run, cold at its start (no warm-start cache
    across candidates and no cold re-run); per-cycle KPI terms then read the
    first epoch's CSS (the fresh sorbent), and :attr:`OptimisationResult.lifetime`
    is the optimum's run. ``lifetime`` gives its options: ``replacement``
    (``"interval"``, ``"threshold"`` or ``"none"``), ``integrator``,
    ``fixed_cycles``, ``reuse_lives``, ``max_epochs`` (as
    ``Simulation.run_lifetime``) and the deck settings ``max_activity_change``,
    ``capacity_threshold`` and ``max_epoch_years`` (``lifetime.<name>``); the
    deck's ``Lifetime`` block by default. ``cost.adsorbent_replacement_years``
    (interval rule) and ``lifetime.capacity_threshold`` (threshold rule) can
    then be decision variables. A lifetime run is tens of CSS solves: keep
    ``evaluations`` small.

    ``limits`` holds a candidate to operating limits (:func:`limit`:
    ``fluidisation``, ``min_pressure``, ``pressure_drop``, ``healthy_css``),
    each a penalty on the cost like a constraint. Every evaluation reports
    its measures (``limits``), its run-health codes (``run_health``) and
    whether it is ``feasible``. With lifetime objectives they are measured on
    the lifetime run's first CSS solve (the fresh sorbent), as its per-cycle
    KPIs are.

    ``workers`` (*new in 0.21*) runs the candidates that do not depend on each
    other's results (the seed points, then the search's start: the middle of
    the box and random points until it holds max(3, number of variables)
    evaluations) as one batch on that many threads of this process. Every
    candidate of a batch warm-starts from the cache as it was when the batch
    began, so any ``workers >= 1`` gives the same result, bit for bit. The
    default ``None`` evaluates one candidate at a time, each warm-started from
    every earlier one; with ``warm_start`` the two can differ at the level of
    the CSS tolerance. Lifetime candidates are not batched.
    """
    paths, var_list, objs, cons, options, assign_text = _prepare(
        sim, variables, objectives, constraints, settings, assign, seeds,
        {"evaluations": int(evaluations), "init_samples": int(init_samples), "warm_start": bool(warm_start),
         "rerun_cold": bool(rerun_cold), "require_css": bool(require_css), "cycles": cycles,
         "cache_capacity": int(cache_capacity), "workers": _workers(workers)}, lifetime, limits)
    raw = _core.optimise(sim.to_json(), var_list, objs, cons, options, progress)
    return OptimisationResult(paths, raw, assign_text, sim._sim.positions)


def _objective_label(o: Objective) -> str:
    return f"{o.direction} {o.component}.{o.kpi}"


class ParetoResult:
    """The outcome of :func:`pareto`: the non-dominated set of a multi-objective search."""

    def __init__(self, paths: List[str], objectives: Sequence[Objective], raw: Dict[str, Any],
                 assign: Optional[Dict[str, str]] = None, positions: Sequence[float] = ()) -> None:
        self.paths = paths
        self.raw = raw
        self._positions = list(positions)
        self.assign: Dict[str, str] = dict(assign or {})
        #: The objective terms, in the order of each point's ``objectives``.
        self.objectives: List[Objective] = list(objectives)
        #: Labels of the objectives ("max CarbonDioxide.purity"), the keys of a front point's ``objectives``.
        self.labels: List[str] = [_objective_label(o) for o in objectives]
        #: Every evaluation, in order (dicts as for :class:`OptimisationResult`, with ``objectives``
        #: (the KPI values) and ``violation`` (the relative constraint violation; 0: feasible)).
        self.evaluations: List[Dict[str, Any]] = raw["evaluations"]
        #: Indices of the non-dominated feasible evaluations, ordered by the first objective.
        self.front_indices: List[int] = list(raw["front"])
        #: The cold re-runs of the front points (same order), when ``rerun_cold``.
        self.cold: List[Dict[str, Any]] = raw["cold"]
        self.cancelled: bool = raw["cancelled"]

    @property
    def front(self) -> List[Dict[str, Any]]:
        """The front: one dict per point with ``index``, ``x`` {variable: value}, ``assigned``
        {path: value}, ``objectives`` {label: KPI value}, ``kpis``, ``cold`` (its cold re-run, or
        None) and ``lifetime`` (with lifetime objectives, its
        :class:`~skarstrom.model.LifetimeResult`; else None). With ``rerun_cold`` the objectives
        and KPIs are the cold re-run's."""
        out = []
        for k, i in enumerate(self.front_indices):
            e = self.evaluations[i]
            cold = self.cold[k] if k < len(self.cold) else None
            src = cold if cold is not None else e
            out.append({"index": i, "x": dict(zip(self.paths, e["x"])),
                        "assigned": {p: _nan(v) for p, v in zip(self.assign, e["assigned"])},
                        "objectives": {lab: _nan(v) for lab, v in zip(self.labels, src["objectives"])},
                        "kpis": src["kpis"], "cold": cold,
                        "lifetime": _lifetime_result(e.get("lifetime"), self._positions)})
        return out

    def apply(self, sim: "Simulation", point: int = 0) -> None:
        """Set front point ``point`` (0: the first, by the first objective) in ``sim``: the registry
        variables and the assigned values."""
        p = self.front[point]
        for path, value in p["x"].items():
            if not _is_name(path):
                sim.set(path, value)
        for path, value in p["assigned"].items():
            sim.set(path, value)

    def table(self):
        """Every evaluation: values, objective KPIs, violation, ``on_front``, KPIs, warm start, cycles
        (pandas DataFrame)."""
        import pandas as pd

        on_front = set(self.front_indices)
        rows = []
        for e in self.evaluations:
            row: Dict[str, Any] = {"index": e["index"]}
            row.update(dict(zip(self.paths, e["x"])))
            row.update({p: _nan(v) for p, v in zip(self.assign, e["assigned"])})
            row.update({lab: _nan(v) for lab, v in zip(self.labels, e["objectives"] or [math.nan] * len(self.labels))})
            row["violation"] = _nan(e["violation"])
            row["on_front"] = e["index"] in on_front
            for comp, values in e["kpis"].items():
                for k, v in values.items():
                    row[f"{comp}.{k}"] = _nan(v)
            row.update(status=e["status"], accepted=e["accepted"], warm=e["warm"], distance=_nan(e["distance"]),
                       cycles_run=e["cycles_run"], css_reached=e["css_reached"], wall_time_s=e["wall_time_s"],
                       note=e["note"], message=e["message"])
            rows.append(row)
        return pd.DataFrame(rows)

    def front_table(self):
        """The front points only (pandas DataFrame): values, assigned values and objective KPIs."""
        import pandas as pd

        rows = []
        for p in self.front:
            row: Dict[str, Any] = {"index": p["index"]}
            row.update(p["x"])
            row.update(p["assigned"])
            row.update(p["objectives"])
            rows.append(row)
        return pd.DataFrame(rows)

    def __repr__(self) -> str:
        return (f"<ParetoResult {len(self.front_indices)} front points of {len(self.evaluations)} evaluations, "
                f"objectives {self.labels}>")


def pareto(
    sim: "Simulation",
    variables: Mapping[str, Any],
    objectives: Sequence[Objective],
    constraints: Sequence[Constraint] = (),
    evaluations: int = 35,
    init_samples: int = 5,
    seeds: Optional[Sequence[Any]] = None,
    warm_start: bool = True,
    rerun_cold: bool = False,
    require_css: bool = False,
    cycles: Optional[int] = None,
    settings: Optional[Mapping[str, Any]] = None,
    cache_capacity: int = 64,
    progress: Optional[Callable[[Dict[str, Any]], Any]] = None,
    assign: Optional[Mapping[str, Any]] = None,
    random_seed: int = 1,
    lifetime: Optional[Mapping[str, Any]] = None,
    limits: Sequence[Limit] = (),
    workers: Optional[int] = None,
) -> ParetoResult:
    """Search ``variables`` for the trade-off between two or more ``objectives``.

    Returns the non-dominated set of the feasible evaluations (the Pareto
    front) and every evaluation. The search suits expensive runs: each
    iteration scores the points so far with a random weighting of the
    normalised objectives (augmented Chebyshev, ParEGO) and lets the
    engine's MaxLIPO / trust-region search propose the next point
    (``adsim/solver/pareto.h``). An objective's weight is not used.

    ``constraints`` are a feasibility rule here, not a penalty: a candidate
    that violates one is worse than every feasible one and is never on the
    front (``penalty`` is not used). ``seeds`` are evaluated first (as for
    :func:`optimise`), then ``init_samples`` points of a Latin hypercube, then
    the search, ``evaluations`` runs in all. ``rerun_cold`` re-runs every front
    point from the deck's initial conditions (one run each) and reports those
    values. ``random_seed`` fixes the weights and the start design. The other
    arguments are those of :func:`optimise`, ``lifetime`` included (lifetime
    objectives: no cold re-runs; each front point keeps its lifetime run).
    ``limits`` (:func:`limit`) join the feasibility rule, as constraints do.
    ``workers`` (*new in 0.21*) runs the seed points and the Latin hypercube
    start as one batch, and the cold re-runs of the front as another, on that
    many threads (see :func:`optimise`).
    """
    if len(objectives) < 2:
        raise ValueError("a multi-objective search needs two or more objectives (use optimise for one)")
    paths, var_list, objs, cons, options, assign_text = _prepare(
        sim, variables, objectives, constraints, settings, assign, seeds,
        {"evaluations": int(evaluations), "init_samples": int(init_samples), "warm_start": bool(warm_start),
         "rerun_cold": bool(rerun_cold), "require_css": bool(require_css), "cycles": cycles,
         "cache_capacity": int(cache_capacity), "random_seed": int(random_seed),
         "workers": _workers(workers)}, lifetime, limits)
    raw = _core.optimise_front(sim.to_json(), var_list, objs, cons, options, progress)
    return ParetoResult(paths, objectives, raw, assign_text, sim._sim.positions)


def optimise_problem(sim: "Simulation", problem: Any,
                     progress: Optional[Callable[[Dict[str, Any]], Any]] = None) -> Dict[str, Any]:
    """Run an optimisation problem given as JSON (text or a dict) on ``sim``.

    The problem has ``variables``, ``objectives``, ``constraints``,
    ``limits`` and ``options`` (method ``maxlipo`` or ``pareto``, budget,
    seed, warm start, ...); :func:`problem_manifest` lists every field. The
    engine's driver runs it, as every front end does, so the same problem
    gives the same result anywhere. Returns the result as a dict: ``status``,
    ``evaluations`` (one row per candidate: values, KPIs of every tracked
    component, operating-limit measures, run health, cost, ``feasible``) and
    the optimum (``x``, ``cost``, ``search_cost``, ``best_index``, ``cold``)
    or the front (``front``, ``objectives``, ``cold``). ``progress(row)`` is
    called with each row as it finishes. ``sim`` is not changed. Ctrl-C
    stops the search.
    """
    import json

    text = problem if isinstance(problem, str) else json.dumps(problem)
    callback = None if progress is None else (lambda row: progress(json.loads(row)))
    return json.loads(_core.optimise_problem(sim.to_json(), text, callback))


def problem_manifest() -> Dict[str, Any]:
    """The fields of an optimisation problem (:func:`optimise_problem`): sections, metrics, limits, methods."""
    import json

    return json.loads(_core.optimisation_problem_manifest())
