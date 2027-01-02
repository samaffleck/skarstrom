"""Objects for the parts of a deck: cycle steps and their streams, layers,
adsorbents, user variables and the settings groups.

They are views onto the engine's parameter registry, the same one behind
string paths (``sim["step[Feed].time"]``), the CLI and the optimiser. Reading
an attribute reads the deck; assigning one sets it, with the same checks.
Nothing is copied, so a view stays valid while the deck changes (and the IDs
it holds survive renames)::

    from skarstrom import ureg as u                   # pint's unit registry

    sim.steps["Feed"].time = 2 * u.min                # a step, by name
    sim.steps[0].bottom.set("temperature", 25, "degC")  # its feed-end stream
    sim.steps["Feed"].bottom.y["CO2"] = 0.15          # a mole fraction
    sim.layers[0].length = 1.2                        # metres (SI)
    sim.adsorbents["13X"].isotherm["CO2"].b1          # an isotherm parameter
    sim.variables["feed_flow"] = 2 * u.L / u.min      # a user variable
    sim.settings.reltol = 1e-6

Rules:

* Attributes are the fields every object of that kind has (``time``,
  ``length``); brackets select things you named (steps, streams, layers,
  adsorbents) or components. An integer in brackets is a position (0-based);
  ``.by_id(n)`` selects by the ID stored in the deck.
* A bare number is in the field's SI unit (see :mod:`skarstrom.units`); give
  a pint Quantity (``2 * u.min``) or ``set(name, 2, "min")`` to use another
  unit. Text is an expression (``"2 * t_feed"``) or a deck-syntax quantity.
* A field the deck does not have (``fraction`` when steps are timed, ``velocity``
  on a pressure boundary) raises ``AttributeError`` naming what it does have;
  so does a misspelling, so a typo never creates a new attribute silently.
* Component names are CoolProp names (``"CarbonDioxide"``); the usual formulas
  (``"CO2"``, ``"N2"``, ``"CH4"``...) are accepted too.
"""

from __future__ import annotations

import difflib
import re
from typing import (
    TYPE_CHECKING,
    Any,
    Callable,
    Dict,
    Generic,
    Iterable,
    Iterator,
    List,
    Mapping,
    Optional,
    Sequence,
    Tuple,
    TypeVar,
    Union,
    overload,
)

from .manifests import component_aliases

# The resistances of the generic coefficient model, in series order.
_RESISTANCE_TAGS = ("film", "macropore", "molecular", "knudsen", "surface", "micropore", "lumped")
# The terms that refine the macropore term (its pore diffusivity, and surface
# diffusion in parallel); switching macropore off switches them off.
_PORE_TAGS = ("molecular", "knudsen", "surface")


def _wanted_resistances(resistances: Iterable[str]) -> List[str]:
    """The switch set ``resistances`` names. The macropore term holds molecular diffusion unless
    the set says otherwise: a set with macropore and without molecular keeps molecular on (the form
    before molecular had its own switch). Switch it off with ``set_rate_resistance``."""
    wanted = list(resistances)
    if "macropore" in wanted and "molecular" not in wanted:
        wanted.append("molecular")
    return wanted

if TYPE_CHECKING:
    from . import Parameter, Simulation

__all__ = [
    "Adsorbent",
    "Bed",
    "CSS",
    "Collection",
    "DegradationResult",
    "Cycle",
    "EnergyBalance",
    "EnergySource",
    "Endpoint",
    "Fluid",
    "Info",
    "InitialConditions",
    "Isotherm",
    "Kinetics",
    "Layer",
    "NodeMap",
    "Pump",
    "Settings",
    "Step",
    "StepEnd",
    "BufferTank",
    "Valve",
    "ValueMap",
    "VoidRegion",
    "Wall",
]

#: What a field accepts: a number (SI), a pint Quantity, or a string (an
#: expression such as "2*feed_time", or a deck-syntax quantity such as "2 [min]").
Value = Union[float, int, str, Any]

# ---------------------------------------------------------------------------
# The registry, as a tree
# ---------------------------------------------------------------------------


def _split_path(path: str) -> List[Tuple[str, Optional[str]]]:
    """``"adsorbent[1].isotherm[CO2].b1"`` -> [("adsorbent", "1"), ("isotherm", "CO2"), ("b1", None)]."""
    parts: List[str] = []
    depth = start = 0
    for i, c in enumerate(path):
        if c == "[":
            depth += 1
        elif c == "]":
            depth = max(0, depth - 1)
        elif c == "." and depth == 0:
            parts.append(path[start:i])
            start = i + 1
    parts.append(path[start:])
    out: List[Tuple[str, Optional[str]]] = []
    for p in parts:
        b = p.find("[")
        if b > 0 and p.endswith("]"):
            out.append((p[:b], p[b + 1 : -1]))
        else:
            out.append((p, None))
    return out


class _Tree:
    """The registry paths under one object, grouped by shape."""

    __slots__ = ("leaves", "maps", "groups", "keyed")

    def __init__(self) -> None:
        self.leaves: Dict[str, str] = {}  # time -> "step[1].time"
        self.maps: Dict[str, Dict[str, str]] = {}  # y -> {Nitrogen: "endpoint[1].y[Nitrogen]"}
        self.groups: Dict[str, _Tree] = {}  # pump -> subtree
        self.keyed: Dict[str, Dict[str, _Tree]] = {}  # isotherm -> {CarbonDioxide: subtree}

    def insert(self, segments: List[Tuple[str, Optional[str]]], path: str) -> None:
        node = self
        for i, (name, key) in enumerate(segments):
            last = i == len(segments) - 1
            if last and key is None:
                node.leaves[name] = path
            elif last:
                node.maps.setdefault(name, {})[key] = path
            elif key is None:
                node = node.groups.setdefault(name, _Tree())
            else:
                node = node.keyed.setdefault(name, {}).setdefault(key, _Tree())

    def names(self) -> List[str]:
        return [*self.leaves, *self.maps, *self.groups, *self.keyed]

    def paths(self) -> Iterator[str]:
        yield from self.leaves.values()
        for m in self.maps.values():
            yield from m.values()
        for g in self.groups.values():
            yield from g.paths()
        for k in self.keyed.values():
            for t in k.values():
                yield from t.paths()


_EMPTY = _Tree()


class _Index:
    """One snapshot of the registry: parameters by path, the tree, object names."""

    def __init__(self, params: List["Parameter"], step_names: List[str], streams: List[Dict[str, Any]]) -> None:
        self.by_path: Dict[str, "Parameter"] = {p.path: p for p in params}
        self.by_alias: Dict[str, List["Parameter"]] = {}
        for p in params:
            if p.alias != p.path:
                self.by_alias.setdefault(p.alias, []).append(p)
        self.root = _Tree()
        self.names: Dict[Tuple[str, str], str] = {}
        for p in params:
            if " #" in p.path:  # a duplicate the registry disambiguated; string paths only
                continue
            segments = _split_path(p.path)
            self.root.insert(segments, p.path)
            kind, key = segments[0]
            if key is not None and kind in ("step", "layer", "adsorbent", "line"):
                rest = p.path[len(kind) + len(key) + 2 :]  # after "kind[key]"
                if p.alias.startswith(kind + "[") and p.alias.endswith(rest) and p.alias != p.path:
                    self.names.setdefault((kind, key), p.alias[len(kind) + 1 : len(p.alias) - len(rest) - 1])
        self.step_names = step_names
        self.streams = streams

    def find(self, path: str) -> Optional["Parameter"]:
        p = self.by_path.get(path)
        if p is not None:
            return p
        matches = self.by_alias.get(path, [])
        if len(matches) == 1:
            return matches[0]
        legacy = _lhhw_denominator_alias(path)
        return self.find(legacy) if legacy else None


_LEGACY_LHHW = re.compile(r"^(.*\.reaction\[[^\]]*\]\.rate\.)(denominator_exponent|adsorption\[.*)$")


def _lhhw_denominator_alias(path: str) -> Optional[str]:
    """The path of LHHW denominator 1 for a path written before a rate could have
    several denominators (``...rate.denominator_exponent``, ``...rate.adsorption[j].*``),
    as the engine's registry resolves it; None for any other path."""
    m = _LEGACY_LHHW.match(path)
    if not m:
        return None
    head, tail = m.groups()
    return head + ("denominator[1].exponent" if tail == "denominator_exponent" else "denominator[1]." + tail)


# ---------------------------------------------------------------------------
# Fields
# ---------------------------------------------------------------------------

T = TypeVar("T")


class _Field(Generic[T]):
    """A declared field: documents it (with its SI unit) for editors and help().

    Reading returns the deck's value; assigning sets it (see :data:`Value`).
    """

    def __init__(self) -> None:
        self.name = ""

    def __set_name__(self, owner: type, name: str) -> None:
        self.name = name

    @overload
    def __get__(self, obj: None, owner: Any = None) -> "_Field[T]": ...

    @overload
    def __get__(self, obj: "_Node", owner: Any = None) -> T: ...

    def __get__(self, obj: Optional["_Node"], owner: Any = None) -> Any:
        if obj is None:
            return self
        return obj._read(self.name)

    def __set__(self, obj: "_Node", value: Value) -> None:
        obj._write(self.name, value)


class Real(_Field[float]):
    """A number (or an expression, which reads back as its value)."""


class Integer(_Field[int]):
    """A whole number: a count or a model switch."""


class Boolean(_Field[bool]):
    """A switch."""


class Text(_Field[str]):
    """Free text."""


class Choice(_Field[str]):
    """One of a fixed set of names (a model or mode switch). Reads give the
    name; assign the name (or its number). ``parameters()`` lists the choices."""


def _format(value: Any, unit: str) -> str:
    if isinstance(value, bool) or isinstance(value, str):
        return repr(value)
    if isinstance(value, float):
        text = f"{value:.6g}"
    else:
        text = str(value)
    return f"{text} {unit}" if unit and unit != "-" else text


def _suggest(name: str, options: List[str]) -> str:
    close = difflib.get_close_matches(name, options, n=3)
    if close:
        return f"; did you mean {', '.join(close)}?"
    if options:
        return f"; it has: {', '.join(options)}"
    return ""


# ---------------------------------------------------------------------------
# Nodes
# ---------------------------------------------------------------------------


class _Node:
    """Base of every deck object: attribute access to its registry fields."""

    __slots__ = ("_sim", "_t", "_label", "_epoch")

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str) -> None:
        object.__setattr__(self, "_sim", sim)
        object.__setattr__(self, "_t", tree)
        object.__setattr__(self, "_label", label)
        object.__setattr__(self, "_epoch", sim._epoch)

    # ---- lookup ---------------------------------------------------------------
    @property
    def _tree(self) -> Optional[_Tree]:
        """The object's fields, refreshed when a structural edit changed the deck
        (a step, layer or adsorbent held in a variable stays usable)."""
        if self._epoch != self._sim._epoch:
            object.__setattr__(self, "_epoch", self._sim._epoch)
            try:
                fresh = self._refetch()
            except KeyError:  # the object was removed: keep what it had
                fresh = None
            if fresh is not None:
                for cls in type(self).__mro__:
                    for slot in getattr(cls, "__slots__", ()):
                        if slot not in ("_sim", "_epoch"):
                            object.__setattr__(self, slot, getattr(fresh, slot))
        return self._t

    def _refetch(self) -> Optional["_Node"]:
        """This object, read again from the current deck (None: keep the old fields)."""
        if type(self) in _TOP_LEVEL:
            return _group(self._sim, type(self), self._label)
        return None

    def _tree_or_raise(self) -> _Tree:
        tree = self._tree
        if tree is None:
            raise AttributeError(self._no_tree())
        return tree

    def _no_tree(self) -> str:
        return f"{self._label} has no parameters"

    def _missing(self, name: str) -> str:
        tree = self._tree if self._tree is not None else _EMPTY
        declared = isinstance(getattr(type(self), name, None), _Field)
        where = " in this deck" if declared else ""
        return f"{self._label} has no {name!r}{where}" + _suggest(name, tree.names())

    def _path_of(self, name: str) -> str:
        path = self._tree_or_raise().leaves.get(name)
        if path is None:
            raise AttributeError(self._missing(name))
        return path

    def _read(self, name: str) -> Any:
        return self._value(self._path_of(name))

    def _value(self, path: str) -> Any:
        """A registry value; the name for a choice (an enum-valued integer)."""
        value = self._sim.get(path)
        info = self._sim._index().by_path.get(path)
        if info is not None and info.choices and isinstance(value, int) and 0 <= value < len(info.choices):
            return info.choices[value]
        return value

    def _write(self, name: str, value: Value) -> None:
        self._sim.set(self._path_of(name), value)

    def __getattr__(self, name: str) -> Any:
        if name.startswith("_"):
            raise AttributeError(name)
        tree = self._tree_or_raise()
        if name in tree.leaves:
            return self._value(tree.leaves[name])
        if name in tree.maps:
            return ValueMap(self._sim, tree.maps[name], f"{self._label}.{name}")
        if name in tree.groups:
            return Group(self._sim, tree.groups[name], f"{self._label}.{name}")
        if name in tree.keyed:
            return NodeMap(self._sim, tree.keyed[name], f"{self._label}.{name}", Group)
        raise AttributeError(self._missing(name))

    def __setattr__(self, name: str, value: Any) -> None:
        if name.startswith("_"):
            object.__setattr__(self, name, value)
            return
        attr = getattr(type(self), name, None)
        if isinstance(attr, _Field):
            attr.__set__(self, value)
            return
        if isinstance(attr, property):
            raise AttributeError(f"{self._label}.{name} cannot be assigned")
        tree = self._tree_or_raise()
        if name in tree.leaves:
            self._sim.set(tree.leaves[name], value)
            return
        if name in tree.maps or name in tree.groups or name in tree.keyed:
            raise AttributeError(f"{self._label}.{name} holds several values; assign its entries, e.g. "
                                 f"{self._label}.{name}[...]")
        raise AttributeError(self._missing(name))

    def __dir__(self) -> List[str]:
        cls = type(self)
        own = [n for n in dir(cls) if not n.startswith("_") and not isinstance(getattr(cls, n, None), _Field)]
        tree = self._tree if self._tree is not None else _EMPTY
        return sorted(set(own) | set(tree.names()))

    # ---- public helpers ---------------------------------------------------------
    @property
    def fields(self) -> List[str]:
        """Names of the values this object has in this deck."""
        tree = self._tree if self._tree is not None else _EMPTY
        return list(tree.leaves)

    def get(self, name: str, unit: Optional[str] = None) -> Any:
        """A field's value, in its SI unit or converted to ``unit`` (``get("time", unit="min")``)."""
        if unit is None:
            return self._read(name)
        return self._sim.get(self._path_of(name), unit=unit)

    def set(self, name: str, value: Value, unit: Optional[str] = None) -> None:
        """Set a field; ``unit`` gives the unit of a plain number (``set("time", 2, unit="min")``)."""
        self._sim.set(self._path_of(name), value, unit=unit)

    def path(self, name: str) -> str:
        """The stable string path of a field (for ``sim[...]``, sweeps and the optimiser)."""
        return self._path_of(name)

    def text(self, name: str) -> str:
        """A field's text: its expression (``"2*feed_time"``, ``"25 [degC]"``) or formatted value."""
        return self._sim.get_text(self._path_of(name))

    def parameters(self) -> List["Parameter"]:
        """Every parameter under this object, with units, bounds and paths."""
        tree = self._tree if self._tree is not None else _EMPTY
        mine = set(tree.paths())
        return [p for p in self._sim.parameters() if p.path in mine]

    def _header(self) -> str:
        return f"<{self._label}>"

    def __repr__(self) -> str:
        lines = [self._header()]
        tree = self._tree
        if tree is None:
            lines.append(f"  ({self._no_tree()})")
            return "\n".join(lines)
        index = self._sim._index()
        rows: List[Tuple[str, str, str]] = []

        def row(label: str, path: str) -> None:
            p = index.by_path.get(path)
            unit = p.unit if p is not None else ""
            try:
                value = _format(self._sim.get(path), unit)
            except Exception as e:  # noqa: BLE001 - a repr must not raise
                value = f"<{e}>"
            rows.append((label, value, path))

        for name, path in tree.leaves.items():
            row(name, path)
        for name, entries in tree.maps.items():
            for key, path in entries.items():
                row(f"{name}[{key!r}]", path)
        for name in tree.groups:
            rows.append((name, f"(.{name})", ""))
        for name, entries in tree.keyed.items():
            rows.append((f"{name}[...]", ", ".join(repr(k) for k in entries), ""))
        width = max((len(r[0]) for r in rows), default=0)
        vwidth = max((len(r[1]) for r in rows if r[2]), default=0)
        for label, value, path in rows:
            lines.append(f"  {label:<{width}}  {value:<{vwidth}}  {path}".rstrip())
        return "\n".join(lines)


class Group(_Node):
    """A group of values with no fixed fields (fields depend on the model)."""


def _alias_key(alias: str, head: str) -> str:
    """The display name in ``...<head>[<name>]...`` of an alias (the last such bracket)."""
    i = alias.rfind(head + "[")
    if i < 0:
        return alias
    j, depth = i + len(head) + 1, 1
    k = j
    while k < len(alias) and depth:
        depth += {"[": 1, "]": -1}.get(alias[k], 0)
        k += 1
    return alias[j : k - 1]


def _named_paths(sim: "Simulation", paths: Dict[str, str], head: str) -> Dict[str, str]:
    """``paths`` (keyed by ID) re-keyed by the display name in each path's alias."""
    index = sim._index()
    out: Dict[str, str] = {}
    for key, path in paths.items():
        p = index.by_path.get(path)
        out[_alias_key(p.alias, head) if p is not None else key] = path
    return out


def _named_trees(sim: "Simulation", trees: Dict[str, "_Tree"], head: str) -> Dict[str, "_Tree"]:
    index = sim._index()
    out: Dict[str, _Tree] = {}
    for key, tree in trees.items():
        name = key
        for path in tree.paths():
            p = index.by_path.get(path)
            if p is not None:
                name = _alias_key(p.alias, head)
            break
        out[name] = tree
    return out


def _apply(node: "_Node", values: Dict[str, Any]) -> None:
    """Set several fields of a node (``None`` values are skipped)."""
    for name, value in values.items():
        if value is not None:
            node.set(name, value)


# ---------------------------------------------------------------------------
# Mappings
# ---------------------------------------------------------------------------


def _resolve_key(key: str, keys: List[str], what: str) -> str:
    if key in keys:
        return key
    # An adsorbed species key "<component>*": resolve the component part.
    if isinstance(key, str) and len(key) > 1 and key.endswith("*"):
        bases = [k[:-1] for k in keys if k.endswith("*")]
        if bases:
            return _resolve_key(key[:-1], bases, what) + "*"
    alias = component_aliases().get(key)
    if alias in keys:
        return alias  # type: ignore[return-value]
    folded = [k for k in keys if k.lower() == str(key).lower()]
    if len(folded) == 1:
        return folded[0]
    raise KeyError(f"{what} has no {key!r}" + _suggest(str(key), keys))


class ValueMap:
    """Values keyed by name: mole fractions ``y[...]``, heats of adsorption,
    user variables. ``map[key]`` reads, ``map[key] = value`` sets."""

    __slots__ = ("_sim", "_paths", "_label")

    def __init__(self, sim: "Simulation", paths: Dict[str, str], label: str) -> None:
        self._sim = sim
        self._paths = paths
        self._label = label

    def _path(self, key: str) -> str:
        return self._paths[_resolve_key(key, list(self._paths), self._label)]

    def __getitem__(self, key: str) -> Any:
        return self._sim.get(self._path(key))

    def __setitem__(self, key: str, value: Value) -> None:
        self._sim.set(self._path(key), value)

    def get(self, key: str, unit: Optional[str] = None) -> Any:
        """The value of ``key``, in SI or converted to ``unit``."""
        return self._sim.get(self._path(key), unit=unit)

    def set(self, key: str, value: Value, unit: Optional[str] = None) -> None:
        """Set ``key``; ``unit`` gives the unit of a plain number."""
        self._sim.set(self._path(key), value, unit=unit)

    def path(self, key: str) -> str:
        """The stable string path of one entry."""
        return self._path(key)

    def text(self, key: str) -> str:
        return self._sim.get_text(self._path(key))

    def update(self, values: Dict[str, Value]) -> None:
        for k, v in values.items():
            self[k] = v

    def keys(self) -> List[str]:
        return list(self._paths)

    def values(self) -> List[Any]:
        return [self[k] for k in self._paths]

    def items(self) -> List[Tuple[str, Any]]:
        return [(k, self[k]) for k in self._paths]

    def to_dict(self) -> Dict[str, Any]:
        return dict(self.items())

    def __iter__(self) -> Iterator[str]:
        return iter(list(self._paths))

    def __len__(self) -> int:
        return len(self._paths)

    def __contains__(self, key: object) -> bool:
        try:
            _resolve_key(str(key), list(self._paths), self._label)
        except KeyError:
            return False
        return True

    def _ipython_key_completions_(self) -> List[str]:
        return list(self._paths)

    def __repr__(self) -> str:
        index = self._sim._index()
        lines = [f"<{self._label}>"]
        rows = []
        for key, path in self._paths.items():
            p = index.by_path.get(path)
            rows.append((f"[{key!r}]", _format(self._sim.get(path), p.unit if p is not None else ""), path))
        width = max((len(r[0]) for r in rows), default=0)
        vwidth = max((len(r[1]) for r in rows), default=0)
        for key, value, path in rows:
            lines.append(f"  {key:<{width}}  {value:<{vwidth}}  {path}")
        return "\n".join(lines)


N = TypeVar("N", bound=_Node)


class NodeMap(Generic[N]):
    """Objects keyed by component: ``adsorbent.isotherm["CO2"]``, ``adsorbent.kinetics["N2"]``."""

    __slots__ = ("_sim", "_trees", "_label", "_make")

    def __init__(self, sim: "Simulation", trees: Dict[str, _Tree], label: str, make: Callable[..., N]) -> None:
        self._sim = sim
        self._trees = trees
        self._label = label
        self._make = make

    def __getitem__(self, key: str) -> N:
        k = _resolve_key(key, list(self._trees), self._label)
        return self._make(self._sim, self._trees[k], f"{self._label}[{k!r}]")

    def keys(self) -> List[str]:
        return list(self._trees)

    def __iter__(self) -> Iterator[str]:
        return iter(list(self._trees))

    def __len__(self) -> int:
        return len(self._trees)

    def __contains__(self, key: object) -> bool:
        try:
            _resolve_key(str(key), list(self._trees), self._label)
        except KeyError:
            return False
        return True

    def _ipython_key_completions_(self) -> List[str]:
        return list(self._trees)

    def __repr__(self) -> str:
        return "\n\n".join(repr(self[k]) for k in self._trees) or f"<{self._label}: empty>"


# ---------------------------------------------------------------------------
# Collections of named objects
# ---------------------------------------------------------------------------


class Collection(Generic[N]):
    """Named deck objects (steps, layers, adsorbents, a step end's streams).

    ``c["Feed"]`` selects by name, ``c[0]`` by position (negative counts from
    the end), ``c.by_id(3)`` by the ID stored in the deck. Iterating yields the
    objects; ``c.names`` lists the names.
    """

    __slots__ = ("_items", "_label")

    def __init__(self, items: List[N], label: str) -> None:
        self._items = items
        self._label = label

    def __getitem__(self, key: Union[int, str]) -> N:
        if isinstance(key, bool):
            raise TypeError(f"{self._label} are selected by name (str) or position (int)")
        if isinstance(key, int):
            try:
                return self._items[key]
            except IndexError:
                raise IndexError(f"{self._label} has {len(self._items)} entries; no position {key}") from None
        if isinstance(key, str):
            matches = [x for x in self._items if x.name == key]
            if not matches:
                matches = [x for x in self._items if x.name.lower() == key.lower()]
            if len(matches) == 1:
                return matches[0]
            if len(matches) > 1:
                ids = ", ".join(str(x.id) for x in matches)
                raise KeyError(f"{self._label}: {len(matches)} entries are named {key!r} (IDs {ids}); "
                               f"select one by position or with .by_id()")
            raise KeyError(f"{self._label} has no {key!r}" + _suggest(key, self.names))
        raise TypeError(f"{self._label} are selected by name (str) or position (int), not {type(key).__name__}")

    def by_id(self, id: int) -> N:
        """The entry with this deck ID (the number in its string path, e.g. ``step[3]``)."""
        for x in self._items:
            if x.id == int(id):
                return x
        raise KeyError(f"{self._label} has no ID {id}; IDs: {', '.join(str(x.id) for x in self._items)}")

    @property
    def names(self) -> List[str]:
        return [x.name for x in self._items]

    def __iter__(self) -> Iterator[N]:
        return iter(list(self._items))

    def __len__(self) -> int:
        return len(self._items)

    def __contains__(self, key: object) -> bool:
        if isinstance(key, str):
            return any(x.name == key for x in self._items)
        return any(x is key for x in self._items)

    def _ipython_key_completions_(self) -> List[str]:
        return [x.name for x in self._items if x.name]

    def __repr__(self) -> str:
        lines = [f"<{self._label}: {len(self._items)}>"]
        for i, x in enumerate(self._items):
            lines.append(f"  [{i}] {x.name!r:<36} id {x.id}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# Typed objects. Each declared field documents its SI unit in brackets; the
# test suite checks the brackets against the engine registry.
# ---------------------------------------------------------------------------


class Info(_Node):
    """The deck's descriptive information."""

    title = Text()
    """Title of the deck."""
    description = Text()
    """What the deck models and where it comes from."""
    author = Text()
    """Who made the deck."""


class Settings(_Node):
    """Integrator (SUNDIALS IDA) and logging settings."""

    init_step = Real()
    """Initial integrator step [s]."""
    min_step = Real()
    """Minimum integrator step [s]."""
    max_step = Real()
    """Maximum integrator step [s]."""
    reltol = Real()
    """Relative tolerance [-]."""
    nonlin_conv_coef = Real()
    """Nonlinear convergence coefficient [-]."""
    trace_tolerance_factor = Real()
    """Factor s of the trace-concentration tolerances of a liquid deck [-]: each component's mole fraction has
    the absolute tolerance s x_ref, its loading s q*(x_ref) (x_ref: its largest inlet or initial mole fraction),
    between 1e-30 and the gas decks' 1e-8. *New in 0.19.*"""
    max_order = Integer()
    """Maximum BDF order."""
    max_nonlin_iters = Integer()
    """Maximum nonlinear iterations per step."""
    max_conv_fails = Integer()
    """Maximum convergence failures per step."""
    max_err_test_fails = Integer()
    """Maximum error-test failures per step."""
    max_num_steps = Integer()
    """Maximum internal steps per call."""
    max_iters_per_step = Integer()
    """Maximum iterations per step."""
    advection_scheme = Choice()
    """Advection discretisation: "weno_scaled" (the default), "weno", "van_leer" or "upwind"."""
    valve_bed_pressure = Choice()
    """Bed-side pressure of the valve law: "face" (the bed end) or "end_cell" (the last cell, as toPSAil)."""
    max_cycles_to_keep = Integer()
    """Cycles kept in the log."""
    max_log_points_per_step = Integer()
    """Maximum logged points per step."""
    thin_log = Boolean()
    """Keep about max_log_points_per_step rows per step in the result log (plus the step-start transient), not every solver step. Off by default."""
    warn_pressure_step_change = Boolean()
    """Warn at the start of a run about a constant pressure boundary far from the bed pressure."""
    warn_wall_thickness = Boolean()
    """Warn at the start of a run when the wall is thinner than its pressure design requires."""
    warn_design_pressure = Boolean()
    """Warn when the last cycle's pressure passes the wall's design pressure."""
    warn_vacuum = Boolean()
    """Warn when the last cycle goes below atmospheric and the wall is not in vacuum service."""
    warn_design_temperature = Boolean()
    """Warn when the last cycle's wall temperature passes the design temperature."""
    warn_fluidisation = Boolean()
    """Warn when the last cycle's approach to fluidisation passes 1."""
    warn_channel_reynolds = Boolean()
    """Warn when the last cycle's channel Reynolds number in a structured layer passes 2000."""
    warn_outlet_backflow = Boolean()
    """Warn when gas flows back into the bed through an unconnected outlet in the last cycle
    (more than 0.1 % of the cycle feed). *New in 0.9.*"""
    warn_connection_pressure = Boolean()
    """Warn when, in the last cycle, gas flows through a connection from the lower to the higher
    pressure (more than 0.1 % of the cycle feed). *New in 0.9.*"""
    warn_pump_stall = Boolean()
    """Warn when, in the last cycle, a pump stream's power at the bed-end pressure is zero or negative
    for more than 5 % of its step, so it moves no gas. *New in 0.19.*"""
    warn_mole_fraction_sum = Boolean()
    """Run health: warn when the gas mole fractions do not sum to 1 (MOLE_FRACTION_SUM)."""
    warn_mass_balance_stuck = Boolean()
    """Run health: warn when a cycle mole balance stays open as the run settles (MASS_BALANCE_STUCK)."""
    warn_step_retries = Boolean()
    """Run health: warn on many rejected integrator attempts in a cycle (STEP_RETRIES)."""
    warn_reaction_stiff = Boolean()
    """Run health: warn when the integrator's step collapses at a reacting cell (REACTION_STIFF).
    *New in 0.9.*"""
    warn_supersaturation = Boolean()
    """Run health: warn when a component's partial pressure passes its saturation pressure, in the gas or at
    the wall temperature (SUPERSATURATION); also checks the inlets and the initial gas at the start of a run.
    *New in 0.16.*"""
    warn_liquid_holdup = Boolean()
    """Run health: warn when the liquid hold-up on the solid passes L_max or fills more than 1 % of the bed's
    void (LIQUID_HOLDUP). *New in 0.19.*"""
    warn_energy_balance = Boolean()
    """Run health: warn when the cycle energy balance of the column stays open as the run settles
    (ENERGY_BALANCE). *New in 0.19.*"""
    warn_end_pressure_not_reached = Boolean()
    """Run health: warn when a step that ends on a pressure runs to its maximum time without reaching it
    (END_PRESSURE_NOT_REACHED). *New in 0.20.*"""
    acceleration_method = Choice()
    """Cyclic-steady-state acceleration: "none", "aitken" (Graves-Morris extrapolation), "anderson",
    "newton_krylov" (Newton-Krylov with finite-difference Jacobian-vector products) or "newton" (Newton
    with the whole Jacobian of the cycle, for decks that need many cycles)."""


class CSS(_Node):
    """Cyclic-steady-state detection."""

    method = Choice()
    """CSS criterion: "end_of_cycle_state" (the default: the end-of-cycle bed state changes by at most
    ``state_tolerance`` on ``consecutive_cycles`` cycles in a row) or "none". *New in 0.21.* The older
    "molar_profile", "mass_balance_total" and "mass_balance_component" are deprecated: they can stop long
    before the cyclic steady state, and a run with one of them logs a warning. The two mass-balance methods
    are balance-only since 0.21 (decks that paired them with the state test load as "end_of_cycle_state")."""
    min_cycles = Integer()
    """Minimum number of cycles before CSS can be declared."""
    molar_absolute_tolerance = Real()
    """Absolute tolerance on the cycle-to-cycle molar change [-]."""
    molar_relative_tolerance = Real()
    """Relative tolerance on the cycle-to-cycle molar change [-]."""
    mass_balance_tolerance = Real()
    """Mass-balance closure tolerance of the deprecated mass-balance methods [-]."""
    state_tolerance = Real()
    """Largest relative cycle-to-cycle change of the end-of-cycle bed state that "end_of_cycle_state"
    accepts [-]. Also the tolerance of the distance-to-CSS estimate."""
    consecutive_cycles = Integer()
    """Number of consecutive cycles on which the method's test must pass."""


class EnergyBalance(_Node):
    """Energy-balance switches."""

    energy_balance_mode = Choice()
    """"non_isothermal" (solve the energy balances) or "isothermal"."""
    isothermal_use_initial_temperature = Boolean()
    """Isothermal runs take their temperature from the initial conditions."""
    isothermal_temperature = Real()
    """Temperature of an isothermal run [K]."""


class Cycle(_Node):
    """Cycle-level values."""

    number_of_cycles = Integer()
    """Number of cycles to run."""
    step_time_mode = Choice()
    """"time" (each step has a duration in seconds) or "fraction" (steps are fractions of total_time)."""
    total_time = Real()
    """Total cycle time when steps are given as fractions [s]."""


class Pump(_Node):
    """The pump, compressor or vacuum pump on a stream or boundary."""

    efficiency = Real()
    """Isentropic efficiency [-] (constant efficiency model)."""
    polytropic_index = Real()
    """Polytropic index of the compression [-]."""
    suction_pressure = Real()
    """Compressor suction pressure [Pa]."""
    discharge_pressure = Real()
    """Vacuum-pump discharge pressure [Pa]."""
    ultimate_pressure = Real()
    """Ultimate (blank-off) pressure of a vacuum-pump stream [Pa]: no flow at or below it; 0 turns it off."""
    speed = Real()
    """Pumping speed of a vacuum-pump stream [m3/s]: the largest suction volume flow; 0 turns it off. *New in 0.19.*"""
    eta_max = Real()
    """Peak efficiency of the vacuum-pump efficiency curve [-]."""
    alpha = Real()
    """Decay coefficient of the vacuum-pump efficiency curve [-]."""
    poly_a = Real()
    """Efficiency polynomial coefficient a [-] (eta = a + b P + c P^2 + d P^3 + e P^4 + f P^5)."""
    poly_b = Real()
    """Efficiency polynomial coefficient b, of P [1/Pa]."""
    poly_c = Real()
    """Efficiency polynomial coefficient c, of P^2 [1/Pa^2]."""
    poly_d = Real()
    """Efficiency polynomial coefficient d, of P^3 [1/Pa^3]."""
    poly_e = Real()
    """Efficiency polynomial coefficient e, of P^4 [1/Pa^4]."""
    poly_f = Real()
    """Efficiency polynomial coefficient f, of P^5 [1/Pa^5]."""


class BufferTank(_Node):
    """The buffer tank an inlet draws from (:meth:`Endpoint.set_buffer_tank`)."""

    __slots__ = ("_source_of",)

    percentage = Real()
    """Share of the source endpoint's moles (from its step's last run) the inlet draws [%]."""
    max_pressure = Real()
    """Set-flow inlets: largest bed-end pressure the tank's inflow fills the bed to; 0: no cap [Pa]."""
    heater = Boolean()
    """Heater (or cooler) that brings the tank's gas to the inlet's own ``temperature``. Off by
    default: the gas then keeps the tank's temperature. *New in 0.29.*"""

    def _refetch(self) -> Optional[_Node]:
        return _endpoint(self._sim, self._source_of).buffer_tank

    @property
    def source(self) -> "Endpoint":
        """The endpoint whose product fills the tank."""
        for s in self._sim.describe()["steps"]:
            for loc in ("bottom", "top"):
                end = s[loc]
                for e in [end] + end.get("streams", []):
                    if e.get("endpoint") == self._source_of and e.get("buffer_tank"):
                        return self._sim._endpoint(e["buffer_tank"])
        raise AttributeError(f"{self._label} has no source")


class Line(_Node):
    """A named source or sink outside the beds (:meth:`Simulation.add_line`): one pressure,
    temperature and composition for every endpoint that refers to it. *New in 0.29.*"""

    __slots__ = ("_id", "_name")

    pressure = Real()
    """Pressure outside the bed [Pa]: of a valve stream, the suction of an inlet's pump, the discharge of an outlet's."""
    temperature = Real()
    """Temperature of the gas that a source delivers [K]."""

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str, id: int, name: str) -> None:
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_id", id)
        object.__setattr__(self, "_name", name)

    def _refetch(self) -> Optional[_Node]:
        return _lines(self._sim).by_id(self._id)

    @property
    def id(self) -> int:
        """The line ID stored in the deck (``line[<id>]`` in string paths)."""
        return self._id

    @property
    def name(self) -> str:
        return self._name

    @property
    def kind(self) -> str:
        """``"source"`` (feeds inlets) or ``"sink"`` (takes outlets)."""
        return next(str(l["kind"]) for l in self._sim.describe()["lines"] if l["id"] == self._id)

    @property
    def y(self) -> ValueMap:
        """Mole fractions by component [-]."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("y", {}), f"{self._label}.y")

    @property
    def endpoints(self) -> List["Endpoint"]:
        """The endpoints that refer to this line."""
        return [self._sim._endpoint(e["endpoint"]) for e in _ends(self._sim) if e.get("line") == self._id]

    def _header(self) -> str:
        return f"<{self._label} ({self.kind}, id {self._id})>"


class ConnectionOptions(_Node):
    """The replay options of a connected set-flow stream (:meth:`Simulation.connect`).

    The stream replays its partner's logged flow; these options limit what
    the replay delivers into this stream's bed. The partner's run is not
    changed by them.
    """

    __slots__ = ("_source_of",)

    max_pressure = Real()
    """Largest bed-end pressure the replayed inflow fills the bed to; 0: no cap [Pa]."""
    non_negative = Boolean()
    """Forward only: the replay flows only in the stream's own direction (a donor's back-flow is clipped to zero)."""

    def _refetch(self) -> Optional[_Node]:
        return _endpoint(self._sim, self._source_of).connection


class Valve(_Node):
    """The valve of a valve stream."""

    cv = Real()
    """Flow coefficient Cv (US gpm per psi^0.5) [-]."""
    xt = Real()
    """Pressure-drop ratio factor xT [-]."""
    check_valve = Boolean()
    """Check valve: pass gas only in the stream's own direction (out of the bed through an
    outlet, into it through an inlet), with a smoothed closure. Off by default. Ignored on a
    connected stream. *New in 0.9.*"""
    opening_start = Real()
    """Opening at the start of the step, in (0, 1] [-]: the valve opens from it to fully open
    over ``opening_ramp_time`` along a smooth (C1) cubic, and the valve flow is ``cv`` times
    the opening. 1 (the default) is fully open from the start. *New in 0.9.*"""
    opening_ramp_time = Real()
    """Time from the start of the step to open fully [s]. 0 (the default): no ramp.
    *New in 0.9.*"""
    law = Choice()
    """Flow law: "linear" (the gas law, the default) or "liquid_isa" (the ISA law of an
    incompressible liquid; liquid decks only). *New in 0.19.*"""


class Endpoint(_Node):
    """A flow stream or a pressure boundary at one end of a step."""

    __slots__ = ("_id", "_name", "_location", "_step")

    temperature = Real()
    """Inlet temperature [K]."""
    temperature_linear_start = Real()
    """Inlet temperature at the start of a linear ramp [K]."""
    temperature_linear_end = Real()
    """Inlet temperature at the end of a linear ramp [K]."""
    temperature_exponential_start = Real()
    """Inlet temperature at the start of an exponential ramp [K]."""
    temperature_exponential_end = Real()
    """Inlet temperature at the end of an exponential ramp [K]."""
    temperature_linear_time = Real()
    """Duration of the inlet temperature linear ramp [s]."""
    temperature_exponential_time = Real()
    """Duration of the inlet temperature exponential ramp [s]."""
    temperature_exponential_factor = Real()
    """Exponential factor F of the inlet temperature ramp: the change left at the ramp time is 1/F of the initial [-]."""
    temperature_log_linear_start = Real()
    """Inlet temperature at the start of a log-linear ramp [K]."""
    temperature_log_linear_end = Real()
    """Inlet temperature at the end of a log-linear ramp [K]."""
    temperature_log_linear_time = Real()
    """Duration of the inlet temperature log-linear ramp [s]."""
    temperature_double_exponential_start = Real()
    """Inlet temperature at the start of a double-exponential decay [K]."""
    temperature_double_exponential_end = Real()
    """Inlet temperature at the end of a double-exponential decay [K]."""
    temperature_double_exponential_rate_1 = Real()
    """Rate of the first (weighted) term of the inlet temperature double-exponential decay [1/s]."""
    temperature_double_exponential_rate_2 = Real()
    """Rate of the second term of the inlet temperature double-exponential decay [1/s]."""
    temperature_double_exponential_weight = Real()
    """Share of the initial excess in the first term of the inlet temperature double-exponential decay [-]."""
    velocity_linear_start = Real()
    """Superficial velocity at the start of a linear ramp [m/s]."""
    velocity_linear_end = Real()
    """Superficial velocity at the end of a linear ramp [m/s]."""
    velocity_linear_time = Real()
    """Duration of the velocity linear ramp [s]."""
    velocity_exponential_start = Real()
    """Superficial velocity at the start of an exponential ramp [m/s]."""
    velocity_exponential_end = Real()
    """Superficial velocity at the end of an exponential ramp [m/s]."""
    velocity_exponential_time = Real()
    """Duration of the velocity exponential ramp [s]."""
    velocity_exponential_factor = Real()
    """Exponential factor F of the velocity ramp: the change left at the ramp time is 1/F of the initial [-]."""
    velocity_log_linear_start = Real()
    """Superficial velocity at the start of a log-linear ramp [m/s]."""
    velocity_log_linear_end = Real()
    """Superficial velocity at the end of a log-linear ramp [m/s]."""
    velocity_log_linear_time = Real()
    """Duration of the velocity log-linear ramp [s]."""
    velocity_double_exponential_start = Real()
    """Superficial velocity at the start of a double-exponential decay [m/s]."""
    velocity_double_exponential_end = Real()
    """Superficial velocity at the end of a double-exponential decay [m/s]."""
    velocity_double_exponential_rate_1 = Real()
    """Rate of the first (weighted) term of the superficial velocity double-exponential decay [1/s]."""
    velocity_double_exponential_rate_2 = Real()
    """Rate of the second term of the superficial velocity double-exponential decay [1/s]."""
    velocity_double_exponential_weight = Real()
    """Share of the initial excess in the first term of the superficial velocity double-exponential decay [-]."""
    molar_flow_linear_start = Real()
    """Molar flow at the start of a linear ramp [mol/s]."""
    molar_flow_linear_end = Real()
    """Molar flow at the end of a linear ramp [mol/s]."""
    molar_flow_linear_time = Real()
    """Duration of the molar flow linear ramp [s]."""
    molar_flow_exponential_start = Real()
    """Molar flow at the start of an exponential ramp [mol/s]."""
    molar_flow_exponential_end = Real()
    """Molar flow at the end of an exponential ramp [mol/s]."""
    molar_flow_exponential_time = Real()
    """Duration of the molar flow exponential ramp [s]."""
    molar_flow_exponential_factor = Real()
    """Exponential factor F of the molar flow ramp: the change left at the ramp time is 1/F of the initial [-]."""
    molar_flow_log_linear_start = Real()
    """Molar flow at the start of a log-linear ramp [mol/s]."""
    molar_flow_log_linear_end = Real()
    """Molar flow at the end of a log-linear ramp [mol/s]."""
    molar_flow_log_linear_time = Real()
    """Duration of the molar flow log-linear ramp [s]."""
    molar_flow_double_exponential_start = Real()
    """Molar flow at the start of a double-exponential decay [mol/s]."""
    molar_flow_double_exponential_end = Real()
    """Molar flow at the end of a double-exponential decay [mol/s]."""
    molar_flow_double_exponential_rate_1 = Real()
    """Rate of the first (weighted) term of the molar flow double-exponential decay [1/s]."""
    molar_flow_double_exponential_rate_2 = Real()
    """Rate of the second term of the molar flow double-exponential decay [1/s]."""
    molar_flow_double_exponential_weight = Real()
    """Share of the initial excess in the first term of the molar flow double-exponential decay [-]."""
    volumetric_flow_linear_start = Real()
    """Volumetric flow at the start of a linear ramp [m3/s]."""
    volumetric_flow_linear_end = Real()
    """Volumetric flow at the end of a linear ramp [m3/s]."""
    volumetric_flow_linear_time = Real()
    """Duration of the volumetric flow linear ramp [s]."""
    volumetric_flow_exponential_start = Real()
    """Volumetric flow at the start of an exponential ramp [m3/s]."""
    volumetric_flow_exponential_end = Real()
    """Volumetric flow at the end of an exponential ramp [m3/s]."""
    volumetric_flow_exponential_time = Real()
    """Duration of the volumetric flow exponential ramp [s]."""
    volumetric_flow_exponential_factor = Real()
    """Exponential factor F of the volumetric flow ramp: the change left at the ramp time is 1/F of the initial [-]."""
    volumetric_flow_log_linear_start = Real()
    """Volumetric flow at the start of a log-linear ramp [m3/s]."""
    volumetric_flow_log_linear_end = Real()
    """Volumetric flow at the end of a log-linear ramp [m3/s]."""
    volumetric_flow_log_linear_time = Real()
    """Duration of the volumetric flow log-linear ramp [s]."""
    volumetric_flow_double_exponential_start = Real()
    """Volumetric flow at the start of a double-exponential decay [m3/s]."""
    volumetric_flow_double_exponential_end = Real()
    """Volumetric flow at the end of a double-exponential decay [m3/s]."""
    volumetric_flow_double_exponential_rate_1 = Real()
    """Rate of the first (weighted) term of the volumetric flow double-exponential decay [1/s]."""
    volumetric_flow_double_exponential_rate_2 = Real()
    """Rate of the second term of the volumetric flow double-exponential decay [1/s]."""
    volumetric_flow_double_exponential_weight = Real()
    """Share of the initial excess in the first term of the volumetric flow double-exponential decay [-]."""
    mass_flow_linear_start = Real()
    """Mass flow at the start of a linear ramp [kg/s]."""
    mass_flow_linear_end = Real()
    """Mass flow at the end of a linear ramp [kg/s]."""
    mass_flow_linear_time = Real()
    """Duration of the mass flow linear ramp [s]."""
    mass_flow_exponential_start = Real()
    """Mass flow at the start of an exponential ramp [kg/s]."""
    mass_flow_exponential_end = Real()
    """Mass flow at the end of an exponential ramp [kg/s]."""
    mass_flow_exponential_time = Real()
    """Duration of the mass flow exponential ramp [s]."""
    mass_flow_exponential_factor = Real()
    """Exponential factor F of the mass flow ramp: the change left at the ramp time is 1/F of the initial [-]."""
    mass_flow_log_linear_start = Real()
    """Mass flow at the start of a log-linear ramp [kg/s]."""
    mass_flow_log_linear_end = Real()
    """Mass flow at the end of a log-linear ramp [kg/s]."""
    mass_flow_log_linear_time = Real()
    """Duration of the mass flow log-linear ramp [s]."""
    mass_flow_double_exponential_start = Real()
    """Mass flow at the start of a double-exponential decay [kg/s]."""
    mass_flow_double_exponential_end = Real()
    """Mass flow at the end of a double-exponential decay [kg/s]."""
    mass_flow_double_exponential_rate_1 = Real()
    """Rate of the first (weighted) term of the mass flow double-exponential decay [1/s]."""
    mass_flow_double_exponential_rate_2 = Real()
    """Rate of the second term of the mass flow double-exponential decay [1/s]."""
    mass_flow_double_exponential_weight = Real()
    """Share of the initial excess in the first term of the mass flow double-exponential decay [-]."""
    velocity = Real()
    """Inlet superficial velocity [m/s]."""
    molar_flow = Real()
    """Inlet molar flow [mol/s]."""
    volumetric_flow = Real()
    """Inlet volumetric flow [m3/s]."""
    mass_flow = Real()
    """Inlet mass flow [kg/s]."""
    pressure = Real()
    """Constant boundary pressure [Pa] (on a pump stream with ``use_setpoint``: its pressure setpoint)."""
    pressure_linear_end = Real()
    """Boundary pressure at the end of a linear ramp [Pa]."""
    pressure_linear_use_step_time = Boolean()
    """The pressure linear ramp lasts the whole step (off: it lasts pressure_linear_time)."""
    pressure_linear_time = Real()
    """Duration of the pressure linear ramp when it does not use the step time; at most the step time [s]."""
    pressure_exponential_end = Real()
    """Boundary pressure at the end of an exponential ramp [Pa]."""
    pressure_exponential_use_step_time = Boolean()
    """The pressure exponential ramp lasts the whole step (off: it lasts pressure_exponential_time)."""
    pressure_exponential_time = Real()
    """Duration of the pressure exponential ramp when it does not use the step time; at most the step time [s]."""
    pressure_exponential_factor = Real()
    """Exponential factor F of the pressure ramp: the change left at the ramp time is 1/F of the initial [-]."""
    pressure_log_linear_end = Real()
    """Boundary pressure at the end of a log-linear ramp [Pa]."""
    pressure_log_linear_use_step_time = Boolean()
    """The pressure log-linear ramp lasts the whole step (off: it lasts pressure_log_linear_time)."""
    pressure_log_linear_time = Real()
    """Duration of the pressure log-linear ramp when it does not use the step time; at most the step time [s]."""
    pressure_double_exponential_end = Real()
    """Boundary pressure at the end of a double-exponential decay [Pa]."""
    pressure_double_exponential_rate_1 = Real()
    """Rate of the first (weighted) term of the boundary pressure's double-exponential decay [1/s]."""
    pressure_double_exponential_rate_2 = Real()
    """Rate of the second term of the boundary pressure's double-exponential decay [1/s]."""
    pressure_double_exponential_weight = Real()
    """Share of the initial excess in the first term of the boundary pressure's double-exponential decay [-]."""
    power = Real()
    """Shaft power of a pump-driven stream (constant power model) [W]."""
    power_poly_a = Real()
    """Pump power polynomial a, in a + b P + ... + f P^5 with P the boundary pressure [W]."""
    power_poly_b = Real()
    """Pump power polynomial b [W/Pa]."""
    power_poly_c = Real()
    """Pump power polynomial c [W/Pa^2]."""
    power_poly_d = Real()
    """Pump power polynomial d [W/Pa^3]."""
    power_poly_e = Real()
    """Pump power polynomial e [W/Pa^4]."""
    power_poly_f = Real()
    """Pump power polynomial f [W/Pa^5]."""
    use_setpoint = Boolean()
    """A pump stream holds the bed-end pressure at a setpoint (the ``pressure`` values) with a control
    valve in front of the pump. *New in 0.28.*"""
    proportional_band = Real()
    """Proportional band of a pump stream's pressure setpoint [Pa]: the valve is fully open this far
    from the setpoint; 0 uses 1 % of the setpoint, at least 100 Pa. *New in 0.28.*"""

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str, id: int, name: str,
                 location: str, step: str) -> None:
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_id", id)
        object.__setattr__(self, "_name", name)
        object.__setattr__(self, "_location", location)
        object.__setattr__(self, "_step", step)

    @property
    def id(self) -> int:
        """The endpoint ID stored in the deck (``endpoint[<id>]`` in string paths)."""
        return self._id

    def _refetch(self) -> Optional[_Node]:
        return _endpoint(self._sim, self._id)

    @property
    def name(self) -> str:
        return self._name

    @property
    def location(self) -> str:
        """``"bottom"`` (the feed end, z = 0) or ``"top"``."""
        return self._location

    @property
    def step(self) -> str:
        """Name of the step this endpoint belongs to."""
        return self._step

    @property
    def y(self) -> ValueMap:
        """Inlet mole fractions by component [-]."""
        return self._map("y")

    @property
    def pump(self) -> Pump:
        """The pump on this stream or boundary."""
        tree = self._tree_or_raise().groups.get("pump")
        if tree is None:
            raise AttributeError(self._missing("pump"))
        return Pump(self._sim, tree, f"{self._label}.pump")

    @property
    def valve(self) -> Valve:
        """The valve of a valve stream."""
        tree = self._tree_or_raise().groups.get("valve")
        if tree is None:
            raise AttributeError(self._missing("valve"))
        return Valve(self._sim, tree, f"{self._label}.valve")

    @property
    def buffer_tank(self) -> Optional[BufferTank]:
        """The buffer tank this inlet draws from, or ``None``."""
        tree = self._tree_or_raise().groups.get("buffer_tank")
        if tree is None:
            return None
        tank = BufferTank(self._sim, tree, f"{self._label}.buffer_tank")
        object.__setattr__(tank, "_source_of", self._id)
        return tank

    @property
    def line(self) -> Optional[Line]:
        """The line that gives this endpoint its outside pressure, temperature and
        composition, or ``None``. *New in 0.29.*"""
        line = next((e["line"] for e in _ends(self._sim) if e["endpoint"] == self._id), None)
        return None if line is None else _lines(self._sim).by_id(line)

    def set_line(self, line: Any) -> "Endpoint":
        """Take the outside pressure, temperature and composition from ``line`` (a
        :class:`Line`, its name or its ID); ``None``: the endpoint's own values again.

        The endpoint's own ``temperature``, ``y``, valve pressure and pump suction or
        discharge pressure are then not listed: set them on the line. A ramp keeps its
        shape and ends at the line's value. A pressure boundary keeps its pressure and
        a pump stream its setpoint. An inlet takes a source, an outlet a sink. An
        endpoint with a connection or a buffer tank cannot have a line. *New in 0.29.*
        """
        if isinstance(line, str):
            line = _lines(self._sim)[line]
        self._sim._build("set_line", self._id, 0 if line is None else int(getattr(line, "id", line)))
        return self._sim._endpoint(self._id)

    @property
    def connection(self) -> Optional[ConnectionOptions]:
        """The replay options of this connected set-flow stream, or ``None``
        when it is not one (:meth:`Simulation.connect`)."""
        tree = self._tree_or_raise().groups.get("connection")
        if tree is None:
            return None
        node = ConnectionOptions(self._sim, tree, f"{self._label}.connection")
        object.__setattr__(node, "_source_of", self._id)
        return node

    def set_buffer_tank(self, source: Optional["Endpoint"], percentage: Any = 100,
                        max_pressure: Any = None, heater: Optional[bool] = None) -> "Endpoint":
        """Feed this inlet from a buffer tank holding what ``source`` (another
        endpoint, usually a product outlet) produced in its step's last run.

        The inlet draws ``percentage`` % of those moles, spread evenly over its
        own step, at their average temperature and composition: a well-mixed
        surge tank between two beds. Until the source step has run once, the
        inlet uses its own temperature, composition and flow. ``None`` removes
        the tank. An endpoint with a connection cannot have a buffer tank.

        ``max_pressure`` (set-flow inlets only) caps the bed-end pressure the
        tank's inflow fills the bed to: at the cap the inflow drops to what
        the bed takes, and the rest stays in the tank. ``None`` or 0: no cap.

        ``heater=True`` heats or cools the tank's gas to the inlet's own
        ``temperature`` (or its ramp). Its duty is the ``heater_duty`` of
        ``sim.stream_series`` [W] and is part of the ``thermal_energy`` (heating) and
        ``cooling_duty`` (cooling) KPIs. ``None`` keeps the switch as it is (off for a
        new tank). *New in 0.29.*
        """
        self._sim._build("set_buffer_tank", self._id, 0 if source is None else int(getattr(source, "id", source)))
        if source is not None:
            self._sim.set(f"endpoint[{self._id}].buffer_tank.percentage", percentage)
            if max_pressure is not None:
                self._sim.set(f"endpoint[{self._id}].buffer_tank.max_pressure", max_pressure)
            if heater is not None:
                self._sim.set(f"endpoint[{self._id}].buffer_tank.heater", bool(heater))
        return self._sim._endpoint(self._id)

    def set_pump(self, pump: Any) -> "Endpoint":
        """Fit a pump (a :class:`skarstrom.Pump`) to this stream or boundary; ``None`` removes it."""
        from . import build

        build._apply_pump(self._sim, self._id, pump)
        return self._sim._endpoint(self._id)

    def _missing(self, name: str) -> str:
        line = self.line
        text = super()._missing(name)
        if line is None or name not in ("temperature", "y", "pressure"):
            return text
        if name == "pressure" and "valve" not in self._tree_or_raise().groups:
            return text
        return f"{text}; the {line.kind} {line.name!r} gives it: sim.lines[{line.name!r}].{name}"

    def _map(self, name: str) -> ValueMap:
        paths = self._tree_or_raise().maps.get(name)
        if paths is None:
            raise AttributeError(self._missing(name))
        return ValueMap(self._sim, paths, f"{self._label}.{name}")

    def _header(self) -> str:
        return f"<{self._label} (endpoint id {self._id})>"


class StepEnd(Endpoint):
    """One end of a step (``step.bottom`` or ``step.top``): its streams, or its pressure boundary.

    ``end["Feed gas"]`` / ``end[0]`` selects one endpoint. When the end has
    exactly one, its fields are available directly: ``step.bottom.temperature``.
    """

    __slots__ = ("_eps", "_step_id")

    def __init__(self, sim: "Simulation", endpoints: List[Endpoint], label: str, step: str, location: str,
                 step_id: int = -1) -> None:
        only = endpoints[0] if len(endpoints) == 1 else None
        super().__init__(sim, only._tree if only else None, label, only.id if only else -1,
                         only.name if only else "", location, step)
        object.__setattr__(self, "_eps", endpoints)
        object.__setattr__(self, "_step_id", step_id)

    def _refetch(self) -> Optional[_Node]:
        return _steps(self._sim).by_id(self._step_id)._end(self._location)

    @property
    def _endpoints(self) -> List[Endpoint]:
        self._tree  # re-read after a structural edit
        return self._eps

    # ---- building ----------------------------------------------------------------
    def set_closed(self) -> None:
        """Close this end of the step (no flow)."""
        self._sim._build("set_closed", self._step_id, self._location)

    def set_pressure(self, direction: str, pressure: Any, temperature: Any = None, y: Optional[Dict[str, Any]] = None,
                     pump: Any = None) -> Endpoint:
        """Make this end a pressure boundary.

        ``direction`` is ``"inlet"`` or ``"outlet"``; ``pressure`` a value or a
        profile (:func:`skarstrom.constant`, :func:`skarstrom.linear`,
        :func:`skarstrom.exponential`, :func:`skarstrom.log_linear`,
        :func:`skarstrom.double_exponential`). ``temperature`` and ``y`` are the gas
        that enters (for an outlet, when the flow reverses); ``pump`` a
        :class:`skarstrom.Pump`. Returns the new boundary.
        """
        from . import build

        return build._set_pressure(self._sim, self._step_id, self._location, direction, pressure, temperature, y, pump)

    def set_streams(self, direction: str, streams: List[Any]) -> List[Endpoint]:
        """Make this end a flow boundary with these streams (:class:`skarstrom.Stream`,
        :class:`skarstrom.ValveStream`). Returns the new streams, in order."""
        from . import build

        return build._set_streams(self._sim, self._step_id, self._location, direction, streams)

    def _no_tree(self) -> str:
        if not self._endpoints:
            return f"{self._label} is closed (no stream or pressure boundary)"
        names = ", ".join(repr(e.name) for e in self._endpoints)
        return (f"{self._label} has {len(self._endpoints)} streams ({names}); "
                f"choose one: {self._label}[{self._endpoints[0].name!r}] or {self._label}[0]")

    @property
    def endpoints(self) -> Collection[Endpoint]:
        """Every stream or boundary at this end."""
        return Collection(list(self._endpoints), self._label)

    def __getitem__(self, key: Union[int, str]) -> Endpoint:
        return self.endpoints[key]

    def __len__(self) -> int:
        return len(self._endpoints)

    def __iter__(self) -> Iterator[Endpoint]:
        return iter(list(self._endpoints))

    def _ipython_key_completions_(self) -> List[str]:
        return [e.name for e in self._endpoints if e.name]

    def __repr__(self) -> str:
        if len(self._endpoints) == 1:
            return repr(self._endpoints[0])
        return repr(self.endpoints) if self._endpoints else f"<{self._no_tree()}>"


class Step(_Node):
    """One step of the cycle."""

    __slots__ = ("_id", "_name", "_index")

    time = Real()
    """Duration of the step [s] (when steps are timed)."""
    fraction = Real()
    """Share of the total cycle time [-] (when steps are fractions of cycle.total_time)."""
    isotherm_branch = Choice()
    """Isotherm branch the step's cells use: ``"adsorption"`` (default) or ``"desorption"``
    (the desorption parameters of ``Adsorbent.set_desorption``)."""

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str, id: int, name: str, index: int) -> None:
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_id", id)
        object.__setattr__(self, "_name", name)
        object.__setattr__(self, "_index", index)

    @property
    def id(self) -> int:
        """The step ID stored in the deck (``step[<id>]`` in string paths)."""
        return self._id

    def _refetch(self) -> Optional[_Node]:
        return _steps(self._sim).by_id(self._id)

    @property
    def name(self) -> str:
        return self._name

    @property
    def index(self) -> int:
        """Position of the step in the cycle (0-based), as used by results (``sim.profile(step=...)``)."""
        return self._index

    def _end(self, location: str) -> StepEnd:
        index = self._sim._index()
        root = index.root.keyed.get("endpoint", {})
        endpoints = []
        for s in index.streams:
            if s["step"] != self._index or s["location"] != location:
                continue
            eid = int(s["endpoint_id"])
            label = f"steps[{self._name!r}].{location}[{s['name']!r}]"
            endpoints.append(Endpoint(self._sim, root.get(str(eid), _Tree()), label, eid, s["name"], location,
                                      self._name))
        return StepEnd(self._sim, endpoints, f"steps[{self._name!r}].{location}", self._name, location, self._id)

    @property
    def bottom(self) -> StepEnd:
        """The feed end (z = 0): its stream(s) or pressure boundary."""
        return self._end("bottom")

    @property
    def top(self) -> StepEnd:
        """The product end (z = L): its stream(s) or pressure boundary."""
        return self._end("top")

    @property
    def energy_sources(self) -> "NodeMap[EnergySource]":
        """Heaters and coolers acting on a layer during this step, by layer name."""
        trees = self._tree_or_raise().keyed.get("energy", {})
        return NodeMap(self._sim, _named_trees(self._sim, trees, "energy"), f"{self._label}.energy_sources",
                       EnergySource)

    def add_energy_source(self, layer: Union["Layer", str, int], power: Value = None, enabled: bool = True) -> None:
        """Heat (positive ``power``) or cool (negative) a layer during this step [W]."""
        layer_id = self._sim._layer_id(layer)
        self._sim._build("set_energy_source", self._id, layer_id, bool(enabled))
        if power is not None:
            self._sim.set(f"step[{self._id}].energy[{layer_id}].power", power)

    def set_heating_medium(self, temperature: Any = None, *, enabled: bool = True, **values: Value) -> None:
        """Heat or cool the column during this step with a medium (a jacket on the wall's outer
        face and, with ``exchanger_area_per_volume`` > 0, an internal heat exchanger).

        ``temperature`` is a value [K] or a profile (``sk.linear(end, start=, time=)``,
        ``sk.exponential``, ``sk.log_linear``, ``sk.double_exponential``); a ramp without
        ``start``/``time`` starts at the medium's current temperature and lasts the step.
        ``values``: ``heat_transfer_coefficient`` [W/(m2 K)], ``exchanger_area_per_volume``
        [1/m] and ``exchanger_heat_transfer_coefficient`` [W/(m2 K)]. ``enabled=False`` switches
        the medium off and keeps its values. The values are then ``step[ID].medium.*``.
        """
        from .build import _apply_heating_medium

        if not enabled:
            if temperature is not None or values:
                raise ValueError("enabled=False takes no temperature or values")
            self._sim._build("set_heating_medium", self._id, False, "constant")
            return
        _apply_heating_medium(self._sim, self._id, temperature, values)

    def end_on_pressure(self, pressure: Value, location: str = "bottom", direction: str = "auto",
                        max_time: Value = None, point: str = "face") -> None:
        """End this step when the pressure at a bed end reaches ``pressure`` [Pa],
        not after a fixed time: a blowdown or evacuation to a vacuum level, a
        pressurisation to the feed pressure.

        ``location`` is the bed end watched (``"bottom"`` or ``"top"``; its
        face pressure, as :meth:`Simulation.series` ``("pressure", location=...)``
        gives it). ``direction`` is ``"rising"``, ``"falling"`` or ``"auto"``
        (rising when the step starts below ``pressure``). ``point`` is where at
        that end the pressure is measured: ``"face"`` (the default, the face
        pressure above) or ``"end_cell"``, the pressure of the packed cell at
        that end (no void cell), the cell the step-end ``bed_min`` /
        ``bed_mean`` / ``bed_max`` pressures start from. *New in 0.20.* The step time is the
        step's maximum duration: a step that does not reach the pressure ends
        there; ``max_time`` sets it. The solver finds the crossing with the
        integrator's root finder. :meth:`Simulation.step_end_pressures` gives
        each step's ``duration`` and whether it ``triggered``. A step that ends
        on a pressure cannot have a connected stream.
        """
        base = f"step[{self._id}].end_condition"
        self._sim.set(f"{base}.bed_end", location)
        self._sim.set(f"{base}.direction", direction)
        self._sim.set(f"{base}.pressure", pressure)
        self._sim.set(f"{base}.point", point)
        if max_time is not None:
            self._sim.set(f"step[{self._id}].time", max_time)
        self._sim.set(f"{base}.enabled", True)

    def _header(self) -> str:
        return f"<{self._label} (position {self._index}, id {self._id})>"


class EnergySource(_Node):
    """A heater or cooler acting on one layer during one step."""

    enabled = Boolean()
    """Whether the source is on."""
    power = Real()
    """Total power into the layer [W] (negative = cooling)."""


class Bed(_Node):
    """Column geometry and surroundings."""

    diameter = Real()
    """Inner diameter of a cylindrical column [m]."""
    width = Real()
    """Width of a square or rectangular column [m]."""
    length = Real()
    """Depth of a rectangular column [m] (bed length is per layer: layers[i].length)."""
    bottom_diameter = Real()
    """Inner diameter at the bottom end of a tapered column [m]. *New in 0.30.*"""
    top_diameter = Real()
    """Inner diameter at the top end of a tapered column [m]. *New in 0.30.*"""
    inner_radius = Real()
    """Inner radius of a radial annulus bed [m]; the outer radius is this plus the sum of the layer
    lengths. *New in 0.30.*"""
    height = Real()
    """Packed height of a radial annulus bed [m]. *New in 0.30.*"""
    flow_direction = Choice()
    """Direction from the bottom end to the top end of a radial annulus bed: ``"inward"`` (the bottom
    end is at the outer radius) or ``"outward"`` (at the inner radius). *New in 0.30.*"""
    ambient_temperature = Real()
    """Ambient temperature outside the wall [K]."""
    thermal_equilibrium_mode = Choice()
    """"lte" (gas and solid at one temperature) or "ltne" (separate gas and solid temperatures)."""
    particle_htc = Real()
    """Gas-to-particle heat transfer coefficient (non-equilibrium model) [W/m2-K]."""

    @property
    def bottom_void(self) -> "VoidRegion":
        """The empty volume below the bed."""
        return VoidRegion(self._sim, self._tree_or_raise().groups.get("bottom_void", _Tree()), "bed.bottom_void")

    @property
    def top_void(self) -> "VoidRegion":
        """The empty volume above the bed."""
        return VoidRegion(self._sim, self._tree_or_raise().groups.get("top_void", _Tree()), "bed.top_void")

    def set_shape(self, kind: str, **values: Value) -> "Bed":
        """``"cylinder"`` (diameter), ``"square"`` (width), ``"rectangle"`` (width, length),
        ``"tapered"`` (bottom_diameter, top_diameter) or ``"radial_annulus"`` (inner_radius, height,
        flow_direction).

        A tapered bed is a circular cone: the diameter is linear from the bottom end to the top end
        of the packed bed. It holds packed layers only. *New in 0.30.*

        A radial annulus is a radial-flow bed: the gas crosses the packing between the inner radius
        and the outer radius. The layers are rings, so their lengths are radial depths. ``flow_direction``
        is ``"inward"`` (the default: the bottom end and the first layer are at the outer radius) or
        ``"outward"``. It holds packed layers only. *New in 0.30.*
        """
        self._sim._build("set_bed_shape", kind)
        bed = self._sim.bed
        _apply(bed, values)
        return bed

    def set_thermal_equilibrium(self, kind: str) -> None:
        """``"lte"`` (gas and solid at one temperature) or ``"ltne"``."""
        self._sim._build("set_thermal_equilibrium", kind)

    def set_particle_heat_transfer(self, kind: str = "constant", **values: Value) -> None:
        """The gas-to-particle heat transfer model (``"constant"``: particle_htc)."""
        self._sim._build("set_particle_heat_transfer", kind)
        _apply(self._sim.bed, values)


class VoidRegion(_Node):
    """An empty volume at one end of the bed."""

    enabled = Boolean()
    """Whether the void volume is modelled."""
    volume = Real()
    """Void volume [m3]."""
    resistance_coefficient = Real()
    """Flow resistance through the void [Pa.s/m]."""


class Wall(_Node):
    """The column wall."""

    density = Real()
    """Wall density [kg/m3]."""
    heat_capacity = Real()
    """Wall specific heat capacity [J/(kg-K)]."""
    thermal_conductivity = Real()
    """Wall thermal conductivity [W/(m-K)]."""
    thickness = Real()
    """Wall thickness [m]."""
    fixed_temperature = Real()
    """Wall temperature when it is held fixed [K]."""
    design_code = Choice()
    """Pressure design code: ``"asme_viii_1"`` (UG-27) or ``"asme_b31_3"`` (304.1.2); see
    :meth:`Simulation.wall_design`."""
    design_pressure = Real()
    """Design (maximum internal) pressure, gauge [Pa]; 0 = no pressure design."""
    design_temperature = Real()
    """Design temperature, for the allowable stress [K]."""
    weld_joint_efficiency = Real()
    """Weld joint efficiency E [-]: 1.0 seamless or fully radiographed, 0.85 spot, 0.70 none."""
    corrosion_allowance = Real()
    """Corrosion allowance added to the required thickness [m]."""
    vacuum_service = Boolean()
    """Also design the wall for full vacuum (external pressure)."""

    def set_material(self, kind: str, **values: Value) -> "Wall":
        """A wall material (``"ss316l"``, ``"carbon_steel_a106"``...; ``"custom"``): sets its
        density, heat capacity and conductivity, which ``values`` may then override."""
        self._sim._build("set_wall_material", kind)
        wall = self._sim.wall
        _apply(wall, values)
        return wall

    def set_boundary(self, kind: str, **values: Value) -> "Wall":
        """The outside of the wall: ``"zero_flux"`` (insulated by the ambient model) or ``"fixed"``
        (``fixed_temperature``)."""
        self._sim._build("set_wall_boundary", kind)
        wall = self._sim.wall
        _apply(wall, values)
        return wall


class CostData(_Node):
    """The deck's cost estimate (levelised cost of the product): plant, finance and operating
    values; ``.vessel``, ``.heat_exchanger``, ``.compressor[1]``, ``.vacuum_pump[1]`` and
    ``.adsorbent[ID]`` hold the equipment's. Money is in the deck's currency (GBP)."""

    vessel_count = Integer()
    """Vessels per train."""
    train_count = Integer()
    """Trains."""
    operating_days_per_year = Integer()
    """Operating days per year."""
    plant_life_years = Real()
    """Plant life in years [-]."""
    discount_rate = Real()
    """Discount rate [-]."""
    electricity_cost_per_kWh = Real()
    """Electricity cost per kWh [currency]."""
    maintenance_fraction = Real()
    """Maintenance cost per year as a fraction of the CAPEX [-]."""
    overhead_fraction = Real()
    """Overhead cost per year as a fraction of the CAPEX [-]."""
    labour_cost_per_year = Real()
    """Labour cost per year [currency]."""
    adsorbent_replacement_years = Real()
    """Years between full adsorbent replacements [-]."""


class Emissions(_Node):
    """The deck's emission factors (``emissions.*``; net CO2 removal, NCRC). Every factor is
    unset (NaN) until given, and unset is not 0: a net KPI is defined only when every factor the
    process uses is set. ``construction`` and ``transport_storage`` count 0 when unset (excluded
    from the boundary). ``.adsorbent[ID]`` holds the sorbent factors. *New in 0.20.*"""

    electricity = Real()
    """Emission factor of the electrical energy (compressors, vacuum pumps) [kg CO2e/kWh]."""
    heat = Real()
    """Emission factor of the heat delivered to the process [kg CO2e/kWh]."""
    cooling = Real()
    """Emission factor of the cooling duty [kg CO2e/kWh]."""
    construction = Real()
    """Embodied emissions of the plant, once at year 0 [kg CO2e] (boundary term)."""
    transport_storage = Real()
    """Transport, compression and storage per kg of CO2 captured [kg CO2e/kg] (boundary term)."""

    @property
    def adsorbent(self) -> ValueMap:
        """Embodied emissions per kg of each adsorbent bought, by adsorbent ID [kg CO2e/kg]."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("adsorbent", {}), f"{self._label}.adsorbent")


class ReactionKPI(_Node):
    """The reaction KPIs' configuration (``kpi.reaction.*``): ``.product["Hydrogen"] = True``
    marks a product. ``sim.kpi.track_reaction(...)`` sets all three at once."""

    key_reactant = Choice()
    """The key reactant A of the conversion, selectivity and yield ("none" for no reaction KPIs)."""
    basis = Choice()
    """Space-time yield basis: "catalyst_mass" (per kg of catalyst) or "bed_volume" (per m3 of bed)."""

    def _refetch(self) -> Optional["_Node"]:
        return _reaction_kpi(self._sim)


class PlantSettings(_Node):
    """The plant that the simulated column is scaled to (``kpi.plant.*``). Every value is unset
    (nan) by default. The plant-size KPIs need ``feed_flow`` and at least one of ``max_diameter``
    and ``min_length_to_diameter``. *New in 0.32.*"""

    feed_flow = Real()
    """Feed of the whole plant, all components together [mol/s]."""
    max_diameter = Real()
    """Largest permitted inner diameter of a vessel [m]."""
    min_length_to_diameter = Real()
    """Smallest permitted ratio of the bed length to the vessel diameter [-]."""
    beds_per_train = Real()
    """Beds of one train [-], rounded to a whole number. Unset: ``cost.vessel_count``."""


class KPISettings(_Node):
    """The KPI settings that are not per component (``kpi.breakthrough_fraction``, ``kpi.plant.*``)."""

    @property
    def plant(self) -> PlantSettings:
        """The plant-size inputs: ``sim.kpi_settings.plant.feed_flow = 6500``. *New in 0.32.*"""
        return PlantSettings(self._sim, self._tree_or_raise().groups.get("plant", _Tree()), f"{self._label}.plant")

    breakthrough_fraction = Real()
    """Outlet c/c_feed at which the carbon use rate reads the bed volumes treated (liquid decks) [-].
    0.1 by default. *New in 0.19.*"""

    def _refetch(self) -> Optional["_Node"]:
        return _kpi_settings(self._sim)


class StudySettings(_Node):
    """Settings of the deck's sensitivity study (its inputs and outputs: :mod:`skarstrom.sensitivity`)."""

    seed = Integer()
    """Random seed."""
    trajectories = Integer()
    """Morris trajectories."""
    levels = Integer()
    """Morris grid levels (even, at least 2)."""
    threshold = Real()
    """Inputs propagated after screening: mu* at least this fraction of the largest [-]."""
    runs = Integer()
    """Monte Carlo runs of the first batch."""
    batch = Integer()
    """Monte Carlo runs added per batch."""
    max_runs = Integer()
    """Monte Carlo run limit."""
    rel_tol = Real()
    """Percentile tolerance as a fraction of each output's 5-95 % band [-]."""
    bootstrap = Integer()
    """Bootstrap resamples."""
    require_css = Boolean()
    """Runs must reach cyclic steady state to count."""
    cycles = Integer()
    """Cycles per run (0: the deck's number of cycles)."""


class LifetimeSettings(_Node):
    """Settings of a lifetime run (``Simulation.run_lifetime``; ``lifetime.*``). The horizon,
    operating days and replacement interval are in :attr:`Simulation.cost`. *New in 0.20.*"""

    replacement_rule = Choice()
    """When the degrading adsorbents are replaced: interval, threshold or none."""
    capacity_threshold = Real()
    """Threshold rule: the bed-mean activity at which the sorbent is replaced [-]."""
    max_activity_change = Real()
    """The largest change of any cell's activity over one epoch [-]."""
    max_epoch_years = Real()
    """The longest epoch, in years of operation."""
    integrator = Choice()
    """The epoch integrator: explicit or heun."""


class InitialConditions(_Node):
    """The state of the bed at the start of the first cycle."""

    pressure = Real()
    """Initial pressure [Pa]."""
    temperature = Real()
    """Initial gas and solid temperature [K]."""
    wall_temperature = Real()
    """Initial wall temperature [K]."""
    velocity = Real()
    """Initial superficial velocity [m/s]."""
    wall_liquid_film = Real()
    """Initial liquid film on the inner wall, per m2 of wall [mol/m2]; used only when a component condenses on the
    wall (``sim.condensation.wall_film``)."""
    liquid_holdup = Real()
    """Initial liquid hold-up on the solid, per m3 of bed, in every packed cell [mol/m3]; used only when a component
    condenses on the solid (``sim.condensation.holdup``). *New in 0.19.*"""

    @property
    def y(self) -> ValueMap:
        """Initial gas mole fractions by component [-]."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("y", {}), f"{self._label}.y")


class PairMap(ValueMap):
    """Values keyed by a pair of components, symmetric in the pair: the binary interaction parameters
    ``fluid.binary_interaction["CO2", "N2"]`` (the same entry as ``["N2", "CO2"]``)."""

    __slots__ = ()

    def __init__(self, sim: "Simulation", paths: Dict[str, str], label: str) -> None:
        super().__init__(sim, {tuple(k.split("][")): v for k, v in paths.items()}, label)  # type: ignore[misc]

    def _path(self, key: Any) -> str:
        if not isinstance(key, tuple) or len(key) != 2:
            raise KeyError(f"{self._label} takes a pair of components, e.g. [\"CarbonDioxide\", \"Nitrogen\"]")
        names = sorted({c for pair in self._paths for c in pair})
        a, b = (_resolve_key(k, names, self._label) for k in key)
        if a == b:
            raise KeyError(f"{self._label} has no entry for a component with itself (k_ii = 0)")
        path = self._paths.get((a, b)) or self._paths.get((b, a))  # type: ignore[call-overload]
        if path is None:
            raise KeyError(f"{self._label} has no pair ({a!r}, {b!r})")
        return path

    def __iter__(self) -> Iterator[Tuple[str, str]]:
        return iter(self._paths)  # type: ignore[arg-type]

    def __contains__(self, key: object) -> bool:
        try:
            self._path(key)
        except KeyError:
            return False
        return True

    def __len__(self) -> int:
        return len(self._paths)

    def __repr__(self) -> str:
        return f"<{self._label}: " + ", ".join(f"{a}-{b}={self._sim.get(v)!r}" for (a, b), v in self._paths.items()) + ">"


class Fluid(_Node):
    """Properties of the gas and the adsorbed phase."""

    adsorbed_heat_capacity_mode = Choice()
    """"constant" (adsorbed_heat_capacity per component) or "gas_phase" (equal to the gas phase)."""
    heat_of_adsorption_convention = Choice()
    """Heats of adsorption are "isosteric" heats, follow the "internal_energy" convention of Haghpanah et al.
    (2013) (the heat released is dH + (Cp - Cpa)*T, which is dH when Cpa = Cp; changed in 0.19.1), are -dU with the
    isosteric heat -dU + R*T at the local temperature ("isosteric_rt"), or the same plus the sensible-heat
    difference (Cpg_m - Cpa) T between the local gas mixture and the adsorbed component ("isosteric_rt_sensible",
    Ward & Pini 2022, Eq. A4; new in 0.19.1)."""
    gas_heat_capacity_mode = Choice()
    """"ideal_gas" (ideal-gas Cp0(T) of each component at the local temperature; "coolprop" is accepted as its former name) or "constant" (gas_heat_capacity per component)."""
    viscosity_mode = Choice()
    """"polynomial" (mole-fraction average of the pure-component fits) or "constant" (viscosity)."""
    viscosity = Real()
    """Gas mixture viscosity of the "constant" viscosity mode [Pa.s]."""
    thermal_conductivity_mode = Choice()
    """"polynomial" (mole-fraction average of the pure-component fits) or "constant" (thermal_conductivity).
    *New in 0.27.*"""
    thermal_conductivity = Real()
    """Gas mixture thermal conductivity of the "constant" thermal conductivity mode [W/(m.K)]. *New in 0.27.*"""
    phase = Choice()
    """"gas" (ideal-gas law, the default) or "liquid" (a weakly compressible liquid; the first component is the
    solvent, whose liquid data give the heat capacity, viscosity, conductivity and the defaults below).
    *New in 0.19.*"""
    equation_of_state = Choice()
    """The equation of state of a gas: "ideal_gas" (the default), "peng_robinson" or "soave_redlich_kwong". A cubic
    makes the mass and energy balances, the boundaries and the closures exact for a real gas; the isotherms stay on
    the partial-pressure basis. A liquid fluid takes "ideal_gas" here. *New in 0.21.*"""
    liquid_reference_temperature = Real()
    """Reference temperature T0 of the liquid equation of state [K]. *New in 0.19.*"""
    liquid_reference_pressure = Real()
    """Reference pressure P0 of the liquid equation of state [Pa]. *New in 0.19.*"""
    liquid_molar_volume = Real()
    """Liquid molar volume v0 at (T0, P0) [m3/mol]; 0 takes the solvent's value. *New in 0.19.*"""
    liquid_expansivity = Real()
    """Isobaric expansivity aP of the liquid [1/K]; 0 takes the solvent's value at (T0, P0). *New in 0.19.*"""
    liquid_compressibility = Real()
    """Isothermal compressibility bT of the liquid [1/Pa]; 0 takes the solvent's value at T0. *New in 0.19.*"""
    liquid_association_factor = Real()
    """Wilke-Chang association factor of the solvent [-]; 0 takes 2.6 (water), 1.9 (methanol), 1.5 (ethanol) or 1.
    *New in 0.19.*"""

    @property
    def binary_interaction(self) -> PairMap:
        """Binary interaction parameter k_ij of each pair of components [-], the van der Waals mixing rule of the
        cubic equations of state (symmetric, 0 by default): ``fluid.binary_interaction["CO2", "N2"] = 0.02``.
        *New in 0.21.*"""
        return PairMap(self._sim, self._tree_or_raise().maps.get("binary_interaction", {}),
                       f"{self._label}.binary_interaction")

    @property
    def adsorbed_heat_capacity(self) -> ValueMap:
        """Adsorbed-phase molar heat capacity by component [J/(mol-K)]."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("adsorbed_heat_capacity", {}),
                        f"{self._label}.adsorbed_heat_capacity")

    @property
    def solute_molar_volume(self) -> ValueMap:
        """Molar volume of each component at its normal boiling point, the solute volume of the Wilke-Chang
        diffusivity of a liquid fluid [m3/mol]; 0 takes the component's liquid data. *New in 0.19.*"""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("solute_molar_volume", {}),
                        f"{self._label}.solute_molar_volume")

    @property
    def solute_diffusivity(self) -> ValueMap:
        """Constant diffusivity of each component in the solvent of a liquid fluid [m2/s]; 0 takes the
        Wilke-Chang value. *New in 0.19.*"""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("solute_diffusivity", {}),
                        f"{self._label}.solute_diffusivity")

    @property
    def component_abstol(self) -> ValueMap:
        """Absolute tolerance of each component's mole fraction on a liquid fluid [-]; 0 takes the trace
        scaling (``settings.trace_tolerance_factor`` times the largest inlet or initial mole fraction).
        *New in 0.19.*"""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("component_abstol", {}),
                        f"{self._label}.component_abstol")

    @property
    def gas_heat_capacity(self) -> ValueMap:
        """Gas-phase molar heat capacity by component of the "constant" gas heat capacity mode [J/(mol-K)]."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("gas_heat_capacity", {}),
                        f"{self._label}.gas_heat_capacity")


class WallFilm(_Node):
    """Condensation of one vapour on the inner wall as a static liquid film (off by default)."""

    rate_multiplier = Real()
    """Multiplier f_c of the Chilton-Colburn wall mass-transfer coefficient [-]."""
    evaporation_holdup = Real()
    """Film hold-up L_eps below which evaporation slows down smoothly [mol/m2]."""

    @property
    def enabled(self) -> ValueMap:
        """Whether each component condenses on the wall (at most one may)."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("enabled", {}), f"{self._label}.enabled")


class Holdup(_Node):
    """Condensation of one vapour on the solid as an immobile liquid hold-up per m3 of bed (off by default).
    *New in 0.19.*"""

    rate_multiplier = Real()
    """Multiplier f_c of the film mass-transfer coefficient k_c = Sh D / l [-]."""
    evaporation_holdup = Real()
    """Hold-up L_eps below which evaporation slows down smoothly [mol/m3]."""
    max_holdup = Real()
    """Hold-up L_max above which the LIQUID_HOLDUP warning fires [mol/m3]; 0 = auto, the pore volume the
    adsorbed phase does not fill. It does not limit the hold-up."""

    @property
    def enabled(self) -> ValueMap:
        """Whether each component condenses on the solid (at most one may)."""
        return ValueMap(self._sim, self._tree_or_raise().maps.get("enabled", {}), f"{self._label}.enabled")


class Condensation(_Node):
    """Condensation models (the wall liquid film and the liquid hold-up on the solid)."""

    @property
    def wall_film(self) -> WallFilm:
        """The liquid film on the inner wall."""
        return WallFilm(self._sim, self._tree_or_raise().groups.get("wall_film", _Tree()), f"{self._label}.wall_film")

    @property
    def holdup(self) -> Holdup:
        """The liquid hold-up on the solid. *New in 0.19.*"""
        return Holdup(self._sim, self._tree_or_raise().groups.get("holdup", _Tree()), f"{self._label}.holdup")


def _set_layer_composition(sim: Any, layer_id: int, composition: Mapping[Any, Any]) -> None:
    """Replace a layer's composition; text fractions become expressions."""
    ids = [(sim._adsorbent_id(a), f) for a, f in composition.items()]
    pairs = [[i, 0.0 if isinstance(f, str) else float(f)] for i, f in ids]
    sim._build("set_layer_composition", layer_id, pairs)
    for i, f in ids:
        if isinstance(f, str):
            sim[f"layer[{layer_id}].mass_fraction[{i}]"] = f


class Layer(_Node):
    """An adsorbent layer of the bed (feed end first)."""

    __slots__ = ("_id", "_name")

    length = Real()
    """Layer length [m]."""
    cells = Integer()
    """Number of finite-volume cells."""
    bed_void_fraction = Real()
    """Interparticle (bed) void fraction [-]."""
    particle_diameter = Real()
    """Particle diameter [m]. For a cylinder (``particle_shape = "cylinder"``) the extrudate or fibre
    diameter 2 r_f."""
    particle_shape = Choice()
    """Shape of the packed particles for the LDF diffusion geometry: "sphere" (default; k = 15 D / r_p^2,
    V/S = r_p / 3) or "cylinder" (an infinite cylinder of radius r_f = d_p / 2; k = 8 D / r_f^2,
    V/S = r_f / 2). Pressure drop, dispersion and the film correlations keep d_p as an equivalent-sphere
    diameter. See docs/kinetic-models.md."""
    momentum_model = Choice()
    """Pressure-drop model: "kozeny_carman" (Darcy, constant 180), "ergun" (viscous + inertial terms) or
    "blake_kozeny" (Darcy, constant 150: Ergun's viscous term without the inertial one)."""
    film_correlation = Choice()
    """Gas-particle film correlation of a packed layer, giving both the particle Nusselt number (film particle
    heat transfer) and the Sherwood number (the "haynes" rate coefficient's k_f): "wakao_funazkri" (default),
    "gunn" or "ranz_marshall" (a single sphere; a deck warning). See docs/transport-correlations.md."""
    channel_shape = Choice()
    """Channel cross-section of a monolith layer: "square" or "circular". Set the layer kind first
    (:meth:`set_kind`); a packed or laminate layer has no channel shape. New in 0.19."""
    cell_density = Real()
    """Channels per unit frontal area of a monolith layer [1/m2] (1 cpsi = 1550 1/m2). New in 0.19."""
    wall_thickness = Real()
    """Channel wall thickness of a monolith layer, washcoat excluded [m]. New in 0.19."""
    sheet_thickness = Real()
    """Sheet thickness of a laminate layer [m]. New in 0.19."""
    gap = Real()
    """Gap between the sheets of a laminate layer (the channel height) [m]. New in 0.19."""
    washcoat_thickness = Real()
    """Washcoat thickness on the channel walls of a structured (monolith or laminate) layer [m]. New in 0.19."""
    entrance_effects = Boolean()
    """Developing-flow (Hawthorn) film coefficients over the length of a structured layer. New in 0.19."""
    dispersion_coefficient = Real()
    """Constant axial dispersion coefficient [m2/s]."""
    heat_dispersion_coefficient = Real()
    """Constant effective axial thermal conductivity lambda of the energy balance [W/(m-K)]."""
    dynamic_coefficient = Real()
    """Dynamic coefficient c of the stagnant + dynamic heat dispersion, lambda = k0 + c k_g Pr Re [-]:
    0.75 Yagi and Kunii, 0.5 Wakao and Kaguei, 1/K_ax Bauer and Schlunder."""
    internal_htc = Real()
    """Constant bed-to-wall heat transfer coefficient [W/m2-K]."""
    leva_eta1 = Real()
    """Leva correlation Re coefficient [-]."""
    leva_eta2 = Real()
    """Leva correlation Re exponent [-]."""
    leva_exp_coeff = Real()
    """Leva correlation wall-decay coefficient [-]."""
    external_htc = Real()
    """Constant wall-to-ambient heat transfer coefficient [W/m2-K]."""
    holman_c = Real()
    """Holman correlation coefficient [-]."""
    holman_m = Real()
    """Holman correlation Re exponent [-]."""
    holman_n = Real()
    """Holman correlation Pr exponent [-]."""
    external_velocity = Real()
    """Air velocity outside the column for the Holman, Churchill-Bernstein and mixed convection correlations [m/s]."""
    mixed_convection_exponent = Real()
    """Exponent n of the mixed convection blend h = (h_F^n + h_N^n)^(1/n) [-]."""

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str, id: int, name: str) -> None:
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_id", id)
        object.__setattr__(self, "_name", name)

    @property
    def id(self) -> int:
        """The layer ID stored in the deck (``layer[<id>]`` in string paths)."""
        return self._id

    @property
    def composition(self) -> ValueMap:
        """Mass fraction of each adsorbent in the layer, by adsorbent name [-]."""
        paths = self._tree_or_raise().maps.get("mass_fraction", {})
        return ValueMap(self._sim, _named_paths(self._sim, paths, "mass_fraction"), f"{self._label}.composition")

    # ---- building ----------------------------------------------------------------
    def _fresh(self) -> "Layer":
        return self._sim.layers.by_id(self._id)

    _refetch = _fresh

    def set_composition(self, composition: Dict[Any, Any]) -> "Layer":
        """The layer's adsorbents (names, IDs or Adsorbent objects) and their mass fractions.

        A fraction is a number or an expression over the deck variables, such as
        ``{"13X": "x", "5A": "1 - x"}`` with a variable ``x``: the fractions must
        sum to 1 once evaluated (checked at run start).
        """
        _set_layer_composition(self._sim, self._id, composition)
        return self._fresh()

    def set_momentum(self, kind: str) -> "Layer":
        """The pressure-drop model.

        ``"ergun"`` (viscous term with the constant 150 plus the inertial
        Burke-Plummer term), ``"kozeny_carman"`` (Darcy's law, constant 180) or
        ``"blake_kozeny"`` (Darcy's law, constant 150: Ergun without its
        inertial term, as in Haghpanah et al. 2013 and Estupinan Perez et al.
        2019). See docs/momentum-balance.md.
        """
        self._sim._build("set_momentum", self._id, kind)
        return self._fresh()

    def set_kind(self, kind: str, channel_shape: Optional[str] = None, **values: Value) -> "Layer":
        """What the layer is packed with: ``"packed"`` (particles), ``"monolith"`` (parallel
        channels; :attr:`channel_shape`, :attr:`cell_density`, :attr:`wall_thickness`) or
        ``"laminate"`` (parallel sheets; :attr:`sheet_thickness`, :attr:`gap`). New in 0.19.

        The structured fields exist only once the kind is set, so set the kind first, then the
        geometry (``values``). The composition, domain and every other value are kept, so a
        switch back restores them. A switch to a structured kind uses laminar channel flow
        instead of the momentum model and installs the channel closures: Taylor-Aris
        dispersion, channel heat conduction and a constant wall coefficient. A switch back to
        ``"packed"`` restores constant dispersion and heat dispersion. ``channel_shape``
        (``"square"`` or ``"circular"``) applies to a monolith. See docs/momentum-balance.md
        ("Structured layers") and docs/transport-correlations.md.
        """
        self._sim._build("set_layer_kind", self._id, kind)
        if channel_shape is not None:
            self._sim._build("set_channel_shape", self._id, channel_shape)
        layer = self._fresh()
        _apply(layer, values)
        return layer

    def set_channel_shape(self, shape: str) -> "Layer":
        """The channel cross-section of a monolith layer: ``"square"`` or ``"circular"``. New in 0.19."""
        self._sim._build("set_channel_shape", self._id, shape)
        return self._fresh()

    def _set_model(self, op: str, kind: str, values: Dict[str, Value]) -> "Layer":
        self._sim._build(op, self._id, kind)
        layer = self._fresh()
        _apply(layer, values)
        return layer

    def set_dispersion(self, kind: str, **values: Value) -> "Layer":
        """Axial dispersion: ``"constant"`` (dispersion_coefficient); ``"ruthven"``, ``"edwards_richardson"``
        or ``"wakao_funazkri"`` (packed beds); ``"taylor_aris"`` (monoliths and laminates). The correlations
        take no input: each component's coefficient is built on its mixture-averaged molecular diffusivity
        (docs/transport-correlations.md)."""
        return self._set_model("set_dispersion", kind, values)

    def set_heat_dispersion(self, kind: str, **values: Value) -> "Layer":
        """Axial heat dispersion: ``"constant"`` (heat_dispersion_coefficient); ``"ruthven"``,
        ``"krupiczka"`` or ``"zehner_schlunder"`` (packed beds; the last two take dynamic_coefficient);
        or ``"channel"`` (monoliths and laminates). ``"yagi_kunii"`` (legacy) is ``"krupiczka"`` at
        dynamic_coefficient 0.75."""
        return self._set_model("set_heat_dispersion", kind, values)

    def set_internal_heat_transfer(self, kind: str, **values: Value) -> "Layer":
        """Bed-to-wall heat transfer: ``"constant"`` (internal_htc), ``"dixon"``, ``"leva"``
        (leva_eta1, leva_eta2, leva_exp_coeff), ``"li_finlayson"`` or ``"martin_nilles"``."""
        return self._set_model("set_internal_heat_transfer", kind, values)

    def set_external_heat_transfer(self, kind: str, **values: Value) -> "Layer":
        """Wall-to-ambient heat transfer: ``"constant"`` (external_htc), ``"churchill_bernstein"``
        (air crossing the column, a cylinder in crossflow; external_velocity), natural convection to still air,
        ``"churchill_chu_vertical"``, ``"churchill_chu_horizontal"`` or ``"yang_vertical_cylinder"``
        (a vertical column at any height-to-diameter ratio; no values), or natural and forced
        convection together, ``"mixed_convection_vertical"`` or ``"mixed_convection_horizontal"``
        (external_velocity, mixed_convection_exponent). ``"holman"`` (legacy; holman_c, holman_m,
        holman_n, external_velocity) has the default constants of turbulent flow in a pipe, not of
        air that crosses a column: use ``"churchill_bernstein"``."""
        return self._set_model("set_external_heat_transfer", kind, values)

    @property
    def name(self) -> str:
        return self._name

    def _header(self) -> str:
        return f"<{self._label} (id {self._id})>"


class Isotherm(_Node):
    """Isotherm parameters of one component. The fields depend on the isotherm
    kind (``b1``, ``q1``, ``m1`` for dual-site Langmuir; ``q_sat``, ``b``, ``v``
    for Sips...); ``fields`` lists them and the repr shows them with units."""


class Kinetics(_Node):
    """Mass-transfer (rate) model parameters of one component.

    The coefficient is the generic resistance model (``series_resistance``): a
    switch per resistance in the group ``resistances`` (``film``,
    ``macropore``, ``molecular`` and ``knudsen`` (with macropore on; one of
    them stays on), ``micropore``, ``lumped``;
    ``kinetics["CO2"].resistances.micropore = True``), the pore-flux closure
    ``pore_flux_closure`` (while molecular diffusion is on), the capacity-factor mode
    ``capacity_factor_mode`` (while film or macropore is on) and the parameters
    of the enabled terms. A parameter of a switched-off term is not listed
    (reading or setting it raises AttributeError). A dual-rate model's slow
    site has the same under ``slow_resistances`` and ``slow_<name>``.
    ``pre_exp_factor`` (the former arrhenius name) is the lumped ``k``."""

    # The former arrhenius kind's name of the lumped coefficient.
    _RENAMED = {"pre_exp_factor": "k", "slow_pre_exp_factor": "slow_k"}

    def _path_of(self, name: str) -> str:
        tree = self._tree_or_raise()
        if name not in tree.leaves and self._RENAMED.get(name) in tree.leaves:
            name = self._RENAMED[name]
        return super()._path_of(name)

    k = Real()
    """Lumped mass transfer coefficient k (the lumped resistance 1/k) [1/s] ([kg/(mol-s)] for the LDF2 model)."""
    pre_exp_factor = Real()
    """Former name of ``k`` (the arrhenius preset's pre-exponential factor k_0) [1/s]."""
    activation_energy = Real()
    """Activation energy E_a of the lumped coefficient, k_L = k exp(-E_a / R T); 0 keeps k [J/mol]."""
    capacity_factor_mode = Choice()
    """How the capacity factor K of the film and macropore terms is taken: "slope" (eps_p +
    rho_p dq*/dc, the default) or "secant" (eps_p + rho_p q*/c). *Changed in 0.30:* "none" (K = 1) and
    "fixed" (``capacity_factor``) were removed."""
    tortuosity = Real()
    """Particle tortuosity of the macropore term [-]."""
    macropore_void_fraction = Real()
    """Macropore void fraction of the macropore term [-]."""
    concentration_floor = Real()
    """Concentration floor of the slope and secant capacity factors: the gas concentration below which K is evaluated at this value [mol/m3]."""
    pore_radius = Real()
    """Pore radius of the Knudsen diffusivity [m]."""
    surface_diffusivity = Real()
    """Effective surface diffusivity pre-exponential D_s0 of the surface term (surface tortuosity folded in),
    D_s = D_s0 exp(-E_s / R T) [m2/s]. *New in 0.24.*"""
    surface_activation_energy = Real()
    """Activation energy E_s of the surface diffusivity; 0 keeps D_s = D_s0 [J/mol]. *New in 0.24.*"""
    pore_flux_closure = Choice()
    """How the molecular part of the pore diffusivity treats the other components (while molecular
    diffusion is on): "dilute" (the default, 1/D = 1/D_K + 1/D_m) or "stagnant" (the others have zero
    net flux, 1/D = 1/D_K + S/D_m with S the sum of the other components' mole fractions).
    *New in 0.25.*"""
    stagnant_fraction_floor = Real()
    """Floor of S in the "stagnant" pore-flux closure (smooth; listed only with that closure) [-].
    *New in 0.25.*"""
    molecular_diffusion_coefficient = Real()
    """Constant molecular diffusivity D_m of the macropore term [m2/s]; 0 (the default) uses the binary-diffusion
    value from the local T and P, which scales as 1/P. Haghpanah et al. (2013) and Estupinan Perez et al. (2019)
    use a constant 1.6e-5 m2/s."""
    film_resistance_factor = Real()
    """Multiplier of the external-film resistance [-]; 1 (the default) keeps the correlation's value."""
    crystal_radius = Real()
    """Crystal (micropore) radius r_c of the micropore term [m]."""
    micropore_diffusivity = Real()
    """Micropore diffusivity pre-exponential D_c0 of the micropore term [m2/s]."""
    micropore_activation_energy = Real()
    """Activation energy E_a of the micropore diffusivity D_c = D_c0 exp(-E_a / R T) [J/mol]."""
    split = Real()
    """Fast-site fraction phi of the equilibrium loading in the ``dual_rate_ldf`` model [-]; 1 is the plain LDF."""
    slow_k = Real()
    """Slow-site value of ``k`` in the ``dual_rate_ldf`` model: lumped mass transfer coefficient [1/s]."""
    slow_pre_exp_factor = Real()
    """Former name of ``slow_k`` [1/s]."""
    slow_activation_energy = Real()
    """Slow-site value of ``activation_energy`` in the ``dual_rate_ldf`` model: lumped activation energy [J/mol]."""
    slow_capacity_factor_mode = Choice()
    """Slow-site value of ``capacity_factor_mode`` in the ``dual_rate_ldf`` model."""
    slow_tortuosity = Real()
    """Slow-site value of ``tortuosity`` in the ``dual_rate_ldf`` model: particle tortuosity [-]."""
    slow_macropore_void_fraction = Real()
    """Slow-site value of ``macropore_void_fraction`` in the ``dual_rate_ldf`` model: macropore void fraction [-]."""
    slow_concentration_floor = Real()
    """Slow-site value of ``concentration_floor`` in the ``dual_rate_ldf`` model: capacity-factor concentration floor [mol/m3]."""
    slow_pore_radius = Real()
    """Slow-site value of ``pore_radius`` in the ``dual_rate_ldf`` model: Knudsen pore radius [m]."""
    slow_surface_diffusivity = Real()
    """Slow-site value of ``surface_diffusivity`` in the ``dual_rate_ldf`` model: surface diffusivity D_s0 [m2/s]."""
    slow_surface_activation_energy = Real()
    """Slow-site value of ``surface_activation_energy`` in the ``dual_rate_ldf`` model: surface diffusion activation energy E_s [J/mol]."""
    slow_pore_flux_closure = Choice()
    """Slow-site value of ``pore_flux_closure`` in the ``dual_rate_ldf`` model. *New in 0.25.*"""
    slow_stagnant_fraction_floor = Real()
    """Slow-site value of ``stagnant_fraction_floor`` in the ``dual_rate_ldf`` model [-]. *New in 0.25.*"""
    slow_molecular_diffusion_coefficient = Real()
    """Slow-site value of ``molecular_diffusion_coefficient`` in the ``dual_rate_ldf`` model: constant molecular diffusivity D_m [m2/s]."""
    slow_film_resistance_factor = Real()
    """Slow-site value of ``film_resistance_factor`` in the ``dual_rate_ldf`` model: film-resistance multiplier [-]."""
    slow_crystal_radius = Real()
    """Slow-site value of ``crystal_radius`` in the ``dual_rate_ldf`` model: crystal radius r_c [m]."""
    slow_micropore_diffusivity = Real()
    """Slow-site value of ``micropore_diffusivity`` in the ``dual_rate_ldf`` model: micropore diffusivity D_c0 [m2/s]."""
    slow_micropore_activation_energy = Real()
    """Slow-site value of ``micropore_activation_energy`` in the ``dual_rate_ldf`` model: micropore activation energy E_a [J/mol]."""


class Reaction(Group):
    """A heterogeneous reaction on an adsorbent (``adsorbent.reactions["SMR"]``).

    Its values are the fields of ``adsorbent[A].reaction[R].*``: ``basis``,
    ``heat_of_reaction``, ``heat_mode``, ``heat_reference_temperature``,
    ``effectiveness`` (constant mode), ``tortuosity`` (Thiele mode) or ``viscous_flow``
    (dusty-gas mode: ``False`` takes the isobaric limit; *New in 0.19*),
    ``external_film`` (``"none"`` or ``"correlation"``: a gas-to-catalyst film
    in series with the rate; *New in 0.19*); the rate
    law's parameters are under ``.rate`` (``r.rate.pre_exp_factor``,
    ``r.rate.order["Water"]``, ``r.rate.denominator[1].adsorption[1].energy``...) and the
    stoichiometric coefficients are ``r.nu["Hydrogen"]`` (read-only; change them
    with :meth:`set_stoichiometry`).

    An ``"lhhw"`` rate has one or more denominators (one per kind of site),
    ``r.rate.denominator[k]`` with an ``exponent`` and adsorption terms
    ``adsorption[j]``. ``r.rate.adsorption[j]`` and ``r.rate.denominator_exponent``
    still address denominator 1.

    *New in 0.9.*
    """

    __slots__ = ("_id", "_name", "_adsorbent")

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str, id: int, name: str,
                 adsorbent: int) -> None:
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_id", id)
        object.__setattr__(self, "_name", name)
        object.__setattr__(self, "_adsorbent", adsorbent)

    @property
    def id(self) -> int:
        """The reaction ID stored in the deck (``reaction[<id>]`` in string paths)."""
        return self._id

    @property
    def name(self) -> str:
        return self._name

    def _refetch(self) -> "Reaction":
        return self._sim.adsorbents.by_id(self._adsorbent).reactions.by_id(self._id)

    def _fresh(self) -> "Reaction":
        return self._refetch()

    def _args(self, *rest: Any) -> List[Any]:
        return [self._adsorbent, self._id, *rest]

    def set_kind(self, kind: str) -> "Reaction":
        """A new rate law of ``kind`` (``skarstrom.build_kinds()["reaction_rate"]``: ``"power_law"``,
        ``"reversible_power_law"``, ``"lhhw"``, ``"expression"``). Parameters the new law shares
        with the old one keep their values."""
        self._sim._build("set_reaction_kind", *self._args(kind))
        return self._fresh()

    def set_stoichiometry(self, nu: Mapping[str, float]) -> "Reaction":
        """Replace the stoichiometry: species -> coefficient (< 0 reactant, > 0 product). A key
        ``"<component>*"`` is the component adsorbed on this reaction's solid."""
        self._sim._build("set_reaction_stoichiometry", *self._args(_nu(self._sim, nu)))
        return self._fresh()

    def set_basis(self, basis: str) -> "Reaction":
        """The activity the rate uses: ``"partial_pressure"`` (bar) or ``"concentration"`` (mol/m3)."""
        self._sim._build("set_reaction_basis", *self._args(basis))
        return self._fresh()

    def set_effectiveness(self, mode: str = "constant", key_component: Optional[str] = None) -> "Reaction":
        """The effectiveness model: ``"constant"`` (the ``effectiveness`` field), ``"thiele"``
        (from the generalised Thiele modulus of ``key_component``, a reactant of this reaction,
        with one effective diffusivity and the reaction's ``tortuosity``) or ``"dusty_gas"``
        (the same modulus with the key reactant's diffusivity from the dusty-gas model along
        the composition path in the particle, from the solid's ``pore_structure``:
        ``pore_radius``, ``tortuosity`` and ``permeability``; *New in 0.19*). Both diffusion
        modes take the shape of the layer: sphere, cylinder or washcoat slab. The first switch
        to ``"dusty_gas"`` sets a pore radius of 10 nm on a solid that has none. A reaction
        with an adsorbed species, or a rate that reads the loading, keeps ``"constant"``."""
        args = [mode] + ([self._sim._component(key_component)] if key_component else [])
        self._sim._build("set_effectiveness", *self._args(*args))
        return self._fresh()

    @property
    def steps(self) -> Optional[List[str]]:
        """The names of the steps the reaction runs in, in cycle order, or ``None`` when it runs
        in every step (the default). *New in 0.19.*"""
        info = next(r for r in self._sim.describe()["adsorbents"] if r["id"] == self._adsorbent)
        rx = next(r for r in info["reactions"] if r["id"] == self._id)
        if rx["step_scope"] == "all":
            return None
        listed = set(rx["steps"])
        return [s.name for s in self._sim.steps if s.id in listed]

    def set_steps(self, steps: Optional[Sequence[Any]]) -> "Reaction":
        """Run the reaction only in ``steps`` (names, IDs or step objects). Outside them its rate
        is 0, for every rate kind: a capture cycle can have uptake only in adsorption and release
        only in the purge. ``None`` runs it in every step (the default); an empty list runs it in
        none (a deck warning). Steps are held by ID, so renaming or moving a step keeps the scope;
        removing a step drops it from the scope and duplicating one copies its membership.
        An engine older than 0.19 ignores the scope. *New in 0.19.*"""
        edit = self._sim.edit
        if steps is None:
            edit.set_reaction_step_scope(self._adsorbent, self._id, "all")
            return self._fresh()
        ids = []
        for st in ([steps] if isinstance(steps, (str, int)) or hasattr(steps, "id") else steps):
            node = st if hasattr(st, "id") and not isinstance(st, (str, int)) else (
                self._sim.steps.by_id(st) if isinstance(st, int) else self._sim.steps[st])
            ids.append(int(node.id))
        edit.set_reaction_step_scope(self._adsorbent, self._id, "listed")
        for s in self._sim.steps:
            edit.set_reaction_step_active(self._adsorbent, self._id, s.id, int(s.id) in ids)
        return self._fresh()

    def add_adsorption_term(self, denominator: int = 1) -> int:
        """A new term of denominator ``denominator`` (from 1) of an ``"lhhw"`` rate; returns its
        index j (from 1). Its values are ``rate.denominator[k].adsorption[j].*``.
        (``denominator`` is *new in 0.14*.)"""
        j = self._sim._build("add_adsorption_term", *self._args(int(denominator)))
        return int(j)

    def remove_adsorption_term(self, j: int, denominator: int = 1) -> "Reaction":
        """Remove term ``j`` (from 1) of denominator ``denominator`` of an ``"lhhw"`` rate."""
        self._sim._build("remove_adsorption_term", *self._args(int(j), int(denominator)))
        return self._fresh()

    def add_denominator(self) -> int:
        """A new denominator of an ``"lhhw"`` rate (one more kind of site, exponent 1, no
        terms); returns its index k (from 1). Its values are ``rate.denominator[k].*``.

        *New in 0.14.*"""
        return int(self._sim._build("add_denominator", *self._args()))

    def remove_denominator(self, k: int) -> "Reaction":
        """Remove denominator ``k`` (from 1) of an ``"lhhw"`` rate; the later ones move down.
        The last denominator cannot be removed. *New in 0.14.*"""
        self._sim._build("remove_denominator", *self._args(int(k)))
        return self._fresh()

    def __getattr__(self, name: str) -> Any:
        value = super().__getattr__(name)
        if name == "rate" and isinstance(value, Group):
            return _RateGroup(self._sim, value._t, value._label)
        return value

    def _header(self) -> str:
        return f"<{self._label} (id {self._id})>"


class _RateGroup(Group):
    """A reaction's ``.rate``: ``adsorption`` and ``denominator_exponent`` (an ``"lhhw"``
    rate with one denominator, as before it could have several) address denominator 1."""

    __slots__ = ()

    def _first(self) -> Optional[Group]:
        tree = self._tree
        first = tree.keyed.get("denominator", {}).get("1") if tree is not None else None
        return Group(self._sim, first, f"{self._label}.denominator[1]") if first is not None else None

    def __getattr__(self, name: str) -> Any:
        tree = self._tree
        if tree is not None and name in ("adsorption", "denominator_exponent") and name not in tree.names():
            first = self._first()
            if first is not None:
                return getattr(first, "exponent" if name == "denominator_exponent" else name)
        return super().__getattr__(name)

    def __setattr__(self, name: str, value: Any) -> None:
        tree = self._tree
        if tree is not None and name == "denominator_exponent" and name not in tree.names():
            first = self._first()
            if first is not None:
                first.exponent = value
                return
        super().__setattr__(name, value)


def _species(sim: "Simulation", key: str) -> str:
    """A species key: a component (gas) or ``"<component>*"`` (adsorbed on the solid)."""
    if isinstance(key, str) and len(key) > 1 and key.endswith("*"):
        return sim._component(key[:-1]) + "*"
    return sim._component(key)


def _nu(sim: "Simulation", nu: Mapping[str, float]) -> Dict[str, float]:
    return {_species(sim, c): float(v) for c, v in nu.items()}


# ---- degradation (editing): the adsorbent's degradation node ----
class DegradationBlock(_Node):
    """An adsorbent's degradation block (``ads.degradation``): ``mechanisms[name]`` (each
    mechanism's values: ``basis``, ``activity_order``, ``rate.pre_exp_factor``, ...) and
    ``initial_activity[target]``. Structure goes through the ``Adsorbent`` methods
    (:meth:`Adsorbent.add_degradation` ...). *New in 0.20.*"""

    __slots__ = ("_aid",)

    def __init__(self, sim: "Simulation", adsorbent_tree: _Tree, label: str, aid: int) -> None:
        index = sim._index()
        tree = _Tree()
        group = adsorbent_tree.groups.get("degradation")
        tree.maps["initial_activity"] = dict(group.maps.get("initial_activity", {})) if group else {}
        mechanisms: Dict[str, _Tree] = {}
        for key, t in adsorbent_tree.keyed.get("degradation", {}).items():
            alias = index.by_path[t.leaves["basis"]].alias if "basis" in t.leaves else ""
            mechanisms[_alias_key(alias, "degradation") if alias else key] = t
        tree.keyed["mechanisms"] = mechanisms
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_aid", aid)

    def _refetch(self) -> Optional["_Node"]:
        return self._sim.adsorbents.by_id(self._aid).degradation

    def describe(self) -> List[Dict[str, Any]]:
        """The mechanisms in deck order: ``{"id", "name", "target", "kind", "basis"}`` each."""
        return self._sim.edit.degradation_mechanisms(self._aid)

    def __iter__(self) -> Iterator[Dict[str, Any]]:
        """Iterating gives :meth:`describe`'s entries (one dict per mechanism)."""
        return iter(self.describe())

    def __len__(self) -> int:
        return len(self.describe())
# ---- end degradation (editing) ----


class Adsorbent(_Node):
    """An adsorbent used by the bed's layers.

    ``pore_structure.pore_radius`` [m] (0 = not set) switches a Thiele reaction's diffusivity
    from the molecular value to the Bosanquet mean of the Knudsen and molecular values.
    A ``"dusty_gas"`` reaction needs it (> 0) and also reads ``pore_structure.tortuosity``
    [-] (default 3) and ``pore_structure.permeability`` [m2] (the effective pellet
    permeability B0; 0, the default, is (eps_p / tau) r^2 / 8); those two leaves exist
    while a reaction of the solid uses the dusty-gas mode. *New in 0.19.*"""

    __slots__ = ("_id", "_name")

    solid_density = Real()
    """Particle (pellet) density [kg/m3]."""
    heat_capacity = Real()
    """Specific heat capacity [J/(kg-K)]."""
    thermal_conductivity = Real()
    """Thermal conductivity [W/(m-K)]."""
    particle_void_fraction = Real()
    """Intraparticle void fraction [-]."""
    mixing_rule = Choice()
    """How the components' isotherms combine into mixture loadings: "none" (each
    isotherm on its own) or "iast" (Ideal Adsorbed Solution Theory over the pure
    isotherms)."""

    def __init__(self, sim: "Simulation", tree: Optional[_Tree], label: str, id: int, name: str) -> None:
        super().__init__(sim, tree, label)
        object.__setattr__(self, "_id", id)
        object.__setattr__(self, "_name", name)

    @property
    def id(self) -> int:
        """The adsorbent ID stored in the deck (``adsorbent[<id>]`` in string paths)."""
        return self._id

    @property
    def name(self) -> str:
        return self._name

    @property
    def reference_capacity(self) -> ValueMap:
        """Reference capacity q_ref of each adsorbed species of this solid's reactions [mol/kg]
        (``adsorbent[A].reference_capacity[C]``): a rate reads the coverage theta = q / q_ref.
        An entry exists for each component that a reaction names as an adsorbed species
        (``"CarbonDioxide*"``). *New in 0.19.*"""
        paths = self._tree_or_raise().maps.get("reference_capacity", {})
        return ValueMap(self._sim, paths, f"{self._label}.reference_capacity")

    @property
    def heat_of_adsorption(self) -> ValueMap:
        """Heat of adsorption by component [J/mol]."""
        paths = self._tree_or_raise().maps.get("heat_of_adsorption")
        if paths is None:
            raise AttributeError(self._missing("heat_of_adsorption"))
        return ValueMap(self._sim, paths, f"{self._label}.heat_of_adsorption")

    @property
    def isotherm(self) -> NodeMap[Isotherm]:
        """Isotherm parameters by component: ``isotherm["CO2"].b1``."""
        return NodeMap(self._sim, self._tree_or_raise().keyed.get("isotherm", {}), f"{self._label}.isotherm",
                       Isotherm)

    @property
    def kinetics(self) -> NodeMap[Kinetics]:
        """Rate-model parameters by component: ``kinetics["CO2"].k``."""
        return NodeMap(self._sim, self._tree_or_raise().keyed.get("kinetics", {}), f"{self._label}.kinetics",
                       Kinetics)

    # ---- building ----------------------------------------------------------------
    def _fresh(self) -> "Adsorbent":
        return self._sim.adsorbents.by_id(self._id)

    _refetch = _fresh

    def set_isotherm(self, kind: str, params: Optional[Dict[str, Dict[str, Value]]] = None,
                     components: Optional[List[str]] = None) -> "Adsorbent":
        """One isotherm of ``kind`` (see ``skarstrom.isotherm_kinds()``) for several components.

        ``params`` maps each component to its parameter values
        (``{"CO2": {"m1": 3.1, "b1": 2e-7 * u.m**3 / u.mol, ...}}``); ``components``
        defaults to the keys of ``params``. A competitive kind couples the
        components given together.
        """
        params = params or {}
        names = [self._sim._component(c) for c in (components if components is not None else params)]
        self._sim._build("set_isotherm", self._id, kind, names)
        ads = self._fresh()
        for component, values in params.items():
            _apply(ads.isotherm[self._sim._component(component)], values)
        return ads

    def set_mixing_rule(self, kind: str) -> "Adsorbent":
        """How this adsorbent's components share its surface: ``"none"`` (each
        component's isotherm is evaluated on its own; the extended kinds couple
        components themselves) or ``"iast"`` (Ideal Adsorbed Solution Theory
        over the components' pure isotherms, which then needs no competitive
        kind: give every component its pure-component isotherm). The same
        switch is the ``mixing_rule`` field."""
        self._sim._build("set_mixing_rule", self._id, kind)
        return self._fresh()

    def set_desorption(self, component: str, params: Optional[Mapping[str, Value]] = None) -> "Adsorbent":
        """Isotherm hysteresis: the isotherm parameters of ``component`` that
        take another value on the desorption branch, ``{name: value}``. The
        others are shared with the adsorption branch (the stored isotherm). A
        step evaluates this branch when its ``isotherm_branch`` is
        ``"desorption"``. The values are the registry parameters
        ``adsorbent[ID].desorption[C].<name>``. The mapping replaces the
        previous one; an empty one (the default) removes the branch."""
        params = params or {}
        name = self._sim._component(component)
        self._sim._build("set_desorption_parameters", self._id, name, list(params))
        for key, value in params.items():
            self._sim[f"adsorbent[{self._id}].desorption[{name}].{key}"] = value
        return self._fresh()

    def set_rate_model(self, component: str, model: str = "ldf", coefficient: str = "constant",
                       resistances: Optional[Iterable[str]] = None, capacity_factor_mode: Optional[str] = None,
                       **values: Value) -> "Adsorbent":
        """The mass-transfer model of one component.

        ``model`` is ``"ldf"``, ``"ldf2"`` or ``"dual_rate_ldf"`` (two parallel LDF sites; split, and
        slow_<name> for the slow site's coefficient). The coefficient is the resistance model:
        ``coefficient`` is ``"series_resistance"`` (the generic model; a new one has the lumped term
        only, k = 0.5 1/s) or a preset that sets its switches: ``"constant"`` (lumped k),
        ``"arrhenius"`` (lumped k, activation_energy), ``"macropore"`` (tortuosity,
        macropore_void_fraction, molecular_diffusion_coefficient), ``"macropore_knudsen"`` (+
        pore_radius), ``"macropore_capacity"`` (macropore with the secant capacity factor of Haghpanah
        et al. 2013; + concentration_floor) or ``"haynes"`` (film + macropore).

        ``resistances`` switches on exactly the terms named (``"film"``, ``"macropore"``,
        ``"molecular"``, ``"knudsen"``, ``"surface"``, ``"micropore"``, ``"lumped"``) and the others off; the
        macropore term keeps molecular diffusion on (for Knudsen diffusion alone, switch
        ``"molecular"`` off after with ``set_rate_resistance``); ``capacity_factor_mode`` is ``"slope"``
        (the default, *new in 0.30*) or ``"secant"``. Both apply to the two sites of a dual-rate model. Then
        ``values`` set the parameters of the enabled terms (a parameter of a switched-off term raises
        AttributeError); ``pore_flux_closure`` (``"dilute"`` or ``"stagnant"``, *new in 0.25*) is set
        before the others, so ``stagnant_fraction_floor`` can follow in the same call."""
        name = self._sim._component(component)
        self._sim._build("set_rate_model", self._id, name, model, coefficient)
        sites = ["fast", "slow"] if model == "dual_rate_ldf" else ["fast"]
        if resistances is not None:
            wanted = _wanted_resistances(resistances)
            for site in sites:
                for tag in _RESISTANCE_TAGS:  # on first: a set must keep one term on
                    if tag in wanted:
                        self._sim.edit.set_mass_transfer_resistance(self._id, name, tag, True, site=site)
                for tag in reversed(_RESISTANCE_TAGS):
                    if tag in _PORE_TAGS and "macropore" not in wanted:
                        continue  # macropore off switches them off
                    if tag not in wanted:
                        self._sim.edit.set_mass_transfer_resistance(self._id, name, tag, False, site=site)
        if capacity_factor_mode is not None:
            for site in sites:
                self._sim.edit.set_capacity_factor_mode(self._id, name, capacity_factor_mode, site=site)
        ads = self._fresh()
        # The pore-flux closures first: they decide whether their floors are listed.
        closures = {k: values.pop(k) for k in ("pore_flux_closure", "slow_pore_flux_closure") if k in values}
        if closures:
            _apply(ads.kinetics[name], closures)
            ads = self._fresh()
        _apply(ads.kinetics[name], values)
        return ads

    def set_rate_resistance(self, component: str, tag: str, on: bool = True, site: str = "fast") -> "Adsorbent":
        """Switch one resistance (``"film"``, ``"macropore"``, ``"molecular"``, ``"knudsen"``,
        ``"surface"``, ``"micropore"`` or ``"lumped"``) of a component's coefficient on or off, on the
        ``"fast"`` site or the ``"slow"`` site of a dual-rate model. The engine refuses (ValueError)
        switching the last of film, macropore, micropore and lumped off, molecular, knudsen or surface
        without macropore, and the last of molecular and knudsen off while macropore is on; macropore on
        also switches molecular on when neither molecular nor knudsen is on, and macropore off switches
        molecular, knudsen and surface off. Parameter values are kept."""
        self._sim.edit.set_mass_transfer_resistance(self._id, self._sim._component(component), tag, bool(on),
                                                    site=site)
        return self._fresh()

    @property
    def reactions(self) -> "Collection[Reaction]":
        """The reactions on this adsorbent (``reactions["SMR"]``, ``reactions[0]``,
        ``reactions.by_id(1)``). *New in 0.9.*"""
        index = self._sim._index()
        items = []
        for key, tree in self._tree_or_raise().keyed.get("reaction", {}).items():
            alias = index.by_path[tree.leaves["basis"]].alias if "basis" in tree.leaves else ""
            name = _alias_key(alias, "reaction") if alias else key
            items.append(Reaction(self._sim, tree, f"{self._label}.reactions[{name!r}]", int(key), name, self._id))
        return Collection(items, f"{self._label}.reactions")

    def add_reaction(self, name: str, nu: Mapping[str, float], kind: str = "power_law",
                     basis: Optional[str] = None, effectiveness: Optional[str] = None,
                     key_component: Optional[str] = None, adsorption_terms: int = 0,
                     denominators: Optional[Sequence[int]] = None, **values: Value) -> "Reaction":
        """A reaction on this adsorbent.

        ``nu`` maps species to stoichiometric coefficients (< 0 reactant, > 0 product): a
        component for the gas, ``"<component>*"`` for the component adsorbed on this solid
        (*new in 0.19*; its activity in a rate is the coverage, see :attr:`reference_capacity`);
        ``kind`` is the rate law (``skarstrom.build_kinds()["reaction_rate"]``); ``basis`` is
        ``"partial_pressure"`` (the default) or ``"concentration"``; ``effectiveness`` is
        ``"constant"``, ``"thiele"`` or ``"dusty_gas"`` (*new in 0.19*; both with their
        ``key_component``, see :meth:`Reaction.set_effectiveness`); ``adsorption_terms`` adds
        that many terms to the denominator of an ``"lhhw"`` rate; ``denominators`` (*new in
        0.14*) gives an ``"lhhw"`` rate one denominator per entry, with that many terms each
        (``[4, 2]``: a two-site rate; not with ``adsorption_terms``). ``values`` set the reaction's fields
        (``heat_of_reaction``...); the rate law's parameters are set on the returned object
        (``r.rate.pre_exp_factor = ...``). Orders default to -nu for reactants and 0 for products.

        *New in 0.9.*
        """
        rid = self._sim._build("add_reaction", self._id, name, _nu(self._sim, nu), kind)
        rx = self._fresh().reactions.by_id(rid)
        if basis is not None:
            rx = rx.set_basis(basis)
        if denominators is not None:
            if adsorption_terms:
                raise ValueError("give adsorption_terms or denominators, not both")
            for k, n in enumerate(denominators, start=1):
                if k > 1:
                    rx.add_denominator()
                for _ in range(int(n)):
                    rx.add_adsorption_term(k)
        for _ in range(adsorption_terms):
            rx.add_adsorption_term()
        if effectiveness is not None:
            rx = rx.set_effectiveness(effectiveness, key_component)
        else:
            rx = rx._fresh()
        _apply(rx, values)
        return rx

    def remove_reaction(self, reaction: Any) -> "Adsorbent":
        """Remove a reaction (name, ID or :class:`Reaction`). IDs are not reused."""
        rx = reaction if isinstance(reaction, Reaction) else (
            self.reactions.by_id(reaction) if isinstance(reaction, int) else self.reactions[reaction])
        self._sim._build("remove_reaction", self._id, rx.id)
        return self._fresh()

    # ---- degradation (editing) ----
    # Thin wrappers over the sim.edit degradation operations (edit.py) and the
    # registry paths adsorbent[A].degradation[M].*. *New in 0.20.*
    @property
    def degradation(self) -> DegradationBlock:
        """The degradation block: ``degradation.mechanisms[name].rate.pre_exp_factor``,
        ``degradation.initial_activity[target]``; ``degradation.describe()`` lists the
        mechanisms (id, name, target, kind, basis). *New in 0.20.*"""
        return DegradationBlock(self._sim, self._tree_or_raise(), f"{self._label}.degradation", self._id)

    def _degradation_path(self, mechanism: int, leaf: str) -> str:
        return f"adsorbent[{self._id}].degradation[{mechanism}].{leaf}"

    def add_degradation(self, name: str = "", target: str = "*", kind: str = "power_law", *,
                        pre_exp_factor: Value = None, activation_energy: Value = None,
                        orders: Optional[Mapping[str, float]] = None, activity_order: Value = None,
                        basis: Optional[str] = None, expression: Optional[str] = None) -> int:
        """A degradation mechanism that lowers the activity of ``target`` (``"*"``, the whole
        adsorbent, or a component) with a ``kind`` rate law (``"power_law"``, ``"lhhw"``
        (irreversible) or ``"expression"``). ``orders`` maps gas components to their orders; the
        values (numbers in SI units, quantities or expression text) are set through the registry.
        Returns the mechanism's ID. *New in 0.20.*"""
        m = self._sim.edit.add_degradation(self._id, name, target, kind)
        for c, n in (orders or {}).items():
            self._sim.edit.set_degradation_order(self._id, m, c, n)
        for leaf, value in (("rate.pre_exp_factor", pre_exp_factor), ("rate.activation_energy", activation_energy),
                            ("activity_order", activity_order), ("basis", basis), ("rate.expression", expression)):
            if value is not None:
                self._sim[self._degradation_path(m, leaf)] = value
        return m

    def remove_degradation(self, mechanism: Any) -> "Adsorbent":
        """Remove a mechanism (name or ID). IDs are not reused. *New in 0.20.*"""
        self._sim.edit.remove_degradation(self._id, mechanism)
        return self._fresh()

    def rename_degradation(self, mechanism: Any, name: str) -> "Adsorbent":
        """Rename a mechanism (name or ID). *New in 0.20.*"""
        self._sim.edit.rename_degradation(self._id, mechanism, name)
        return self._fresh()

    def set_degradation_kind(self, mechanism: Any, kind: str) -> "Adsorbent":
        """A new rate law; the shared values are kept. *New in 0.20.*"""
        self._sim.edit.set_degradation_kind(self._id, mechanism, kind)
        return self._fresh()

    def set_degradation_target(self, mechanism: Any, target: str) -> "Adsorbent":
        """``"*"`` or a component this adsorbent has an isotherm for. *New in 0.20.*"""
        self._sim.edit.set_degradation_target(self._id, mechanism, target)
        return self._fresh()

    def set_degradation_order(self, mechanism: Any, component: str, order: Optional[float]) -> "Adsorbent":
        """Add or set the order of a gas component; ``None`` erases it. *New in 0.20.*"""
        if order is None:
            self._sim.edit.remove_degradation_order(self._id, mechanism, component)
        else:
            self._sim.edit.set_degradation_order(self._id, mechanism, component, order)
        return self._fresh()

    def set_initial_activity(self, target: str, activity: Value) -> "Adsorbent":
        """The activity of ``target`` (``"*"`` or a component) at the start of a run, in (0, 1]: a
        number, a quantity or an expression. *New in 0.20.*"""
        key = target if target == "*" else self._sim._component(target)
        path = f"adsorbent[{self._id}].degradation.initial_activity[{key}]"
        if isinstance(activity, (int, float)) and not isinstance(activity, bool):
            self._sim.edit.set_initial_activity(self._id, key, float(activity))
        else:
            if path not in self._sim._index().by_path:
                self._sim.edit.set_initial_activity(self._id, key, 1.0)
            self._sim[path] = activity
        return self._fresh()

    def remove_initial_activity(self, target: str) -> "Adsorbent":
        """Erase the initial activity of ``target`` (it is then fresh). *New in 0.20.*"""
        self._sim.edit.remove_initial_activity(self._id, target)
        return self._fresh()
    # ---- end degradation (editing) ----

    def _header(self) -> str:
        return f"<{self._label} (id {self._id})>"


# ---------------------------------------------------------------------------
# Builders used by Simulation
# ---------------------------------------------------------------------------

# The deck-wide groups (sim.bed, sim.cycle...), read again by name when stale.
_TOP_LEVEL = (Info, Settings, CSS, EnergyBalance, Cycle, Bed, Wall, InitialConditions, Fluid, CostData,
              StudySettings, Condensation, LifetimeSettings)


def _kpi_tracked(sim: "Simulation") -> ValueMap:
    trees = sim._index().root.keyed.get("kpi", {})
    return ValueMap(sim, {c: t.leaves["tracked"] for c, t in trees.items() if "tracked" in t.leaves}, "kpi_tracked")


def _kpi_settings(sim: "Simulation") -> KPISettings:
    tree = sim._index().root.groups.get("kpi", _Tree())
    return KPISettings(sim, tree, "kpi_settings")


def _reaction_kpi(sim: "Simulation") -> ReactionKPI:
    tree = sim._index().root.groups.get("kpi", _Tree()).groups.get("reaction", _Tree())
    return ReactionKPI(sim, tree, "reaction_kpi")


def _group(sim: "Simulation", cls: Callable[..., N], name: str) -> N:
    tree = sim._index().root.groups.get(name, _Tree())
    return cls(sim, tree, name)


def _steps(sim: "Simulation") -> Collection[Step]:
    index = sim._index()
    trees = index.root.keyed.get("step", {})
    items = []
    for i, (key, tree) in enumerate(trees.items()):
        name = index.names.get(("step", key))
        if name is None:
            name = index.step_names[i] if i < len(index.step_names) else key
        items.append(Step(sim, tree, f"steps[{name!r}]", int(key), name, i))
    return Collection(items, "steps")


def _lines(sim: "Simulation") -> Collection[Line]:
    index = sim._index()
    items = []
    for key, tree in index.root.keyed.get("line", {}).items():
        name = index.names.get(("line", key), key)
        items.append(Line(sim, tree, f"lines[{name!r}]", int(key), name))
    return Collection(items, "lines")


def _ends(sim: "Simulation") -> List[Dict[str, Any]]:
    """Every endpoint's entry in ``describe()``."""
    out = []
    for s in sim.describe()["steps"]:
        for loc in ("bottom", "top"):
            out += [e for e in [s[loc]] + s[loc].get("streams", []) if e.get("endpoint")]
    return out


def _layers(sim: "Simulation") -> Collection[Layer]:
    index = sim._index()
    items = []
    for key, tree in index.root.keyed.get("layer", {}).items():
        name = index.names.get(("layer", key), key)
        items.append(Layer(sim, tree, f"layers[{name!r}]", int(key), name))
    return Collection(items, "layers")


def _adsorbents(sim: "Simulation") -> Collection[Adsorbent]:
    index = sim._index()
    items = []
    for key, tree in index.root.keyed.get("adsorbent", {}).items():
        name = index.names.get(("adsorbent", key), key)
        items.append(Adsorbent(sim, tree, f"adsorbents[{name!r}]", int(key), name))
    return Collection(items, "adsorbents")


def _endpoint(sim: "Simulation", endpoint_id: int) -> Endpoint:
    """The endpoint (stream or pressure boundary) with this deck ID."""
    for step in _steps(sim):
        for end in (step.bottom, step.top):
            for e in end:
                if e.id == endpoint_id:
                    return e
    raise KeyError(f"no stream or pressure boundary with endpoint ID {endpoint_id}")


def _variables(sim: "Simulation") -> ValueMap:
    return ValueMap(sim, sim._index().root.maps.get("variable", {}), "variables")


# ---------------------------------------------------------------------------
# Sorbent degradation per cycle
# ---------------------------------------------------------------------------


class DegradationResult:
    """What one cycle consumed of the activity of each degradation target
    (``Simulation.degradation()``).

    The loss of a cell is the integral over the cycle of its target's rate
    with the activity frozen at the value the run held,
    ``da_j = integral of sum_m r_m(T_j, p_j, q_j) a_j^n_m dt``, integrated by the
    solver beside the solution. Losses are activity fractions [-] (fresh = 1);
    rates are in [1/s]; ``mean`` values are bed means weighted by the
    adsorbent's solid mass in each cell. Cells are absolute cell indices (as
    ``CycleState.activity``: the first bed cell is 1); ``z`` [m] is the cell
    centre. Only the cells that hold the adsorbent are listed.

    DataFrames (need pandas), one row per target and:

    * ``summary``: ``mean_loss``, ``peak_rate``, ``peak_cell``, ``peak_z``,
      ``peak_step``, ``peak_step_name``, ``peak_time`` (from the cycle start
      [s]) and ``valid``.
    * ``loss_per_cell``: ``cell``, ``z``, ``activity``, ``solid_mass`` [kg],
      ``loss``.
    * ``loss_by_step``: ``step``, ``step_name``, ``cell``, ``z``, ``loss``.
    * ``by_step``: ``step``, ``step_name``, ``mean_loss``, ``share`` (of the
      cycle's mean loss).
    * ``by_mechanism``: ``mechanism``, ``mean_loss``, ``share``.
    * ``peak_rate``: the logged sample with the largest rate (``rate``,
      ``cell``, ``z``, ``step``, ``step_name``, ``time``).

    ``targets`` holds the raw results (NumPy arrays per absolute cell) and
    :meth:`as_dict` a JSON-ready form.
    """

    def __init__(self, raw: Mapping[str, Any], positions: Sequence[float], step_names: Sequence[str]):
        self.cycle: int = int(raw["cycle"])
        self.targets: List[Dict[str, Any]] = [dict(t) for t in raw["targets"]]
        self._z = [float(v) for v in positions]
        self._steps = list(step_names)

    def __len__(self) -> int:
        return len(self.targets)

    def __bool__(self) -> bool:
        return bool(self.targets)

    def __repr__(self) -> str:
        parts = ", ".join(f"{t['adsorbent_label']}:{t['target']} {t['mean_loss']:.3g}" for t in self.targets)
        return f"DegradationResult(cycle={self.cycle}, mean_loss={{{parts}}})"

    # helpers
    def _cell_z(self, cell: int) -> float:
        i = int(cell) - 1  # positions have no ghost cells
        return self._z[i] if 0 <= i < len(self._z) else float("nan")

    def _step_name(self, step: int) -> str:
        return self._steps[step] if 0 <= step < len(self._steps) else ""

    @staticmethod
    def _cells(t: Mapping[str, Any]) -> List[int]:
        return [n for n, m in enumerate(t["solid_mass"]) if m > 0.0]

    @staticmethod
    def _key(t: Mapping[str, Any]) -> Dict[str, Any]:
        return {"adsorbent": t["adsorbent_label"], "adsorbent_id": int(t["adsorbent"]), "target": t["target"]}

    def _rows_summary(self) -> List[Dict[str, Any]]:
        rows = []
        for t in self.targets:
            rows.append({**self._key(t), "mean_loss": t["mean_loss"], "peak_rate": t["peak_rate"],
                         "peak_cell": t["peak_cell"], "peak_z": self._cell_z(t["peak_cell"]),
                         "peak_step": t["peak_step"], "peak_step_name": self._step_name(t["peak_step"]),
                         "peak_time": t["peak_time"], "valid": t["valid"]})
        return rows

    def _rows_by_step(self) -> List[Dict[str, Any]]:
        rows = []
        for t in self.targets:
            total = t["mean_loss"]
            for s, v in enumerate(t["mean_loss_by_step"]):
                rows.append({**self._key(t), "step": s, "step_name": self._step_name(s), "mean_loss": float(v),
                             "share": float(v) / total if total else float("nan")})
        return rows

    def _rows_by_mechanism(self) -> List[Dict[str, Any]]:
        rows = []
        for t in self.targets:
            total = t["mean_loss"]
            for name, v in t["loss_by_mechanism"].items():
                rows.append({**self._key(t), "mechanism": name, "mean_loss": float(v),
                             "share": float(v) / total if total else float("nan")})
        return rows

    @staticmethod
    def _frame(rows: List[Dict[str, Any]]):
        import pandas as pd

        return pd.DataFrame(rows)

    @property
    def summary(self):
        return self._frame(self._rows_summary())

    @property
    def loss_per_cell(self):
        rows = []
        for t in self.targets:
            for n in self._cells(t):
                rows.append({**self._key(t), "cell": n, "z": self._cell_z(n), "activity": float(t["activity"][n]),
                             "solid_mass": float(t["solid_mass"][n]), "loss": float(t["loss_per_cell"][n])})
        return self._frame(rows)

    @property
    def loss_by_step(self):
        rows = []
        for t in self.targets:
            cells = self._cells(t)
            for s, row in enumerate(t["loss_by_step"]):
                for n in cells:
                    rows.append({**self._key(t), "step": s, "step_name": self._step_name(s), "cell": n,
                                 "z": self._cell_z(n), "loss": float(row[n])})
        return self._frame(rows)

    @property
    def by_step(self):
        return self._frame(self._rows_by_step())

    @property
    def by_mechanism(self):
        return self._frame(self._rows_by_mechanism())

    @property
    def peak_rate(self):
        rows = []
        for t in self.targets:
            rows.append({**self._key(t), "rate": t["peak_rate"], "cell": t["peak_cell"],
                         "z": self._cell_z(t["peak_cell"]), "step": t["peak_step"],
                         "step_name": self._step_name(t["peak_step"]), "time": t["peak_time"]})
        return self._frame(rows)

    def as_dict(self) -> Dict[str, Any]:
        """A JSON-ready form: per target the summary, the split by step and by
        mechanism, and the loss per cell (absolute cell index, NaN as None)."""

        def clean(v: Any) -> Any:
            v = float(v)
            return None if v != v or v in (float("inf"), float("-inf")) else v

        out = []
        for t in self.targets:
            cells = self._cells(t)
            out.append({
                **self._key(t),
                "valid": bool(t["valid"]),
                "mean_loss": clean(t["mean_loss"]),
                "peak": {"rate": clean(t["peak_rate"]), "cell": int(t["peak_cell"]),
                         "step": int(t["peak_step"]), "step_name": self._step_name(t["peak_step"]),
                         "time": clean(t["peak_time"])},
                "by_step": [{"step": s, "step_name": self._step_name(s), "mean_loss": clean(v)}
                            for s, v in enumerate(t["mean_loss_by_step"])],
                "by_mechanism": {k: clean(v) for k, v in t["loss_by_mechanism"].items()},
                "cells": cells,
                "loss_per_cell": [clean(t["loss_per_cell"][n]) for n in cells],
                "activity": [clean(t["activity"][n]) for n in cells],
            })
        return {"cycle": self.cycle, "targets": out}


def _degradation(sim: Any, cycle: int = -1) -> DegradationResult:
    """``Simulation.degradation``: the engine result wrapped as a DegradationResult."""
    core = sim._sim
    return DegradationResult(core.degradation(cycle), core.positions, core.steps)


# ---------------------------------------------------------------------------
# Lifetime runs
# ---------------------------------------------------------------------------

_LIFETIME_KPI_FIELDS = ("purity", "recovery", "productivity_mass", "productivity_volume", "energy_consumption",
                        "production_rate", "thermal_energy", "cooling_duty", "net_removal_efficiency", "ncrc")


def _clean(v: Any) -> Any:
    """A JSON-ready value: NaN and infinities as None, NumPy values as Python ones."""
    if isinstance(v, Mapping):
        return {str(k): _clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x) for x in v]
    if hasattr(v, "tolist"):
        return _clean(v.tolist())
    if isinstance(v, bool) or v is None or isinstance(v, str):
        return v
    if isinstance(v, int):
        return v
    try:
        f = float(v)
    except (TypeError, ValueError):
        return v
    return None if f != f or f in (float("inf"), float("-inf")) else f


class LifetimeResult:
    """A lifetime run (``Simulation.run_lifetime()``): the activity of each
    degradation target advanced over the plant life between warm CSS solves,
    with the degrading adsorbents replaced on the deck's rule.

    Time is operating time in years (``cost.operating_days_per_year`` days a
    year). Targets are named ``"<adsorbent>/<target>"``; the cells are the
    absolute cell indices that hold the adsorbent (the first bed cell is 1).

    * ``status``, ``message``, ``ok``, ``settings``, ``notes``, ``stats``
      (lives simulated and copied, CSS solves and their cycles, rejected
      epochs, wall time).
    * ``epochs``: one dict per epoch (``t`` (start, end) [years], ``cycles``,
      ``cycle_time``, ``life``, ``replacement_before``, ``copied``,
      ``activity`` and ``activity_end`` per target, ``mean_activity``,
      ``kpis`` (the CSS KPIs at the epoch start, KPIRecord objects),
      ``loss_per_cycle``, ``start`` / ``end`` per-cycle totals and the
      integrator's diagnostics).
    * ``replacements``: one dict per replacement (``t``, ``life``,
      ``mean_activity``, ``min_mean_activity``).
    * ``kpis``: the lifetime totals (``productivity_life`` [kg/(kg s)],
      ``energy_per_kg_life`` and ``thermal_per_kg_life`` [J/kg],
      ``product_kg``, ``sorbent_used_kg``, ``replacements``,
      ``mean_capacity_at_replacement``, the lifetime cost ``cost_per_kg_life``
      (discounted levelised) and ``cost_per_kg_life_undiscounted`` [currency/kg],
      the net CO2 removal ``net_removed_kg_life`` [kg], ``net_removal_efficiency_life``
      [-], ``ncrc_life`` (discounted) and ``ncrc_life_undiscounted`` [currency/kg];
      ``"<component>.<name>"`` per tracked component; NaN when undefined).
    * ``emissions``: the net removal's ``missing`` emission factors and ``reason``
      per component (empty when defined), the ``excluded`` boundary terms and
      ``year0_kg`` (the first sorbent fill and the construction term) [kg CO2e].

    DataFrames (need pandas): ``activity`` (rows: the epoch boundaries in
    years, columns: (target, cell); with ``target=`` one target's cells),
    ``yearly`` (one row per year: product, energy, cost and replacements, the
    cumulative cost per kg, mean activity per target) and ``epoch_table``. :meth:`as_dict` and
    :meth:`to_json` give the results file of ``skarstrom lifetime --out``.
    """

    def __init__(self, raw: Mapping[str, Any], positions: Sequence[float] = ()):
        self._raw = dict(raw)
        self.status: str = str(raw["status"])
        self.message: str = str(raw["message"])
        self.settings: Dict[str, Any] = dict(raw["settings"])
        self.targets: List[str] = list(raw["targets"])
        self.components: List[str] = list(raw["components"])
        self.cells: Dict[str, List[int]] = {k: [int(c) for c in v] for k, v in raw["cells"].items()}
        self.epochs: List[Dict[str, Any]] = [dict(e) for e in raw["epochs"]]
        self.replacements: List[Dict[str, Any]] = [dict(r) for r in raw["replacements"]]
        self.kpis: Dict[str, float] = {k: float(v) for k, v in raw["kpis"].items()}
        self.stats: Dict[str, Any] = dict(raw["stats"])
        self.notes: List[str] = list(raw["notes"])
        self.emissions: Dict[str, Any] = dict(raw.get("emissions", {}))
        self._yearly = dict(raw["yearly"])
        self._z = [float(v) for v in positions]

    @property
    def ok(self) -> bool:
        return self.status == "completed"

    def __repr__(self) -> str:
        return (f"LifetimeResult(status={self.status!r}, epochs={len(self.epochs)}, "
                f"replacements={len(self.replacements)}, css_solves={self.stats.get('css_solves')})")

    def _target(self, target: Optional[str]) -> str:
        if target is None:
            if len(self.targets) != 1:
                raise ValueError(f"name a target: one of {self.targets}")
            return self.targets[0]
        if target in self.targets:
            return target
        hits = [t for t in self.targets if t.split("/", 1)[-1] == target or t.split("/", 1)[0] == target]
        if len(hits) == 1:
            return hits[0]
        raise ValueError(f"unknown or ambiguous target {target!r}: one of {self.targets}")

    def activity(self, target: Optional[str] = None):
        """The activity per cell at each epoch boundary: a DataFrame indexed by
        the time in operating years (each epoch's start, then the last end;
        a replacement shows the fresh fill at its time). With ``target`` (or a
        deck with one target) the columns are the cells; otherwise a
        (target, cell) MultiIndex."""
        import pandas as pd

        names = [self._target(target)] if (target is not None or len(self.targets) == 1) else list(self.targets)
        rows, index = [], []
        for e in self.epochs:
            index.append(float(e["t"][0]))
            rows.append({(n, c): float(v) for n in names for c, v in zip(self.cells.get(n, []), e["activity"].get(n, []))})
        if self.epochs:
            e = self.epochs[-1]
            index.append(float(e["t"][1]))
            rows.append({(n, c): float(v) for n in names for c, v in zip(self.cells.get(n, []), e["activity_end"].get(n, []))})
        df = pd.DataFrame(rows, index=pd.Index(index, name="years"))
        if len(names) == 1 and not df.empty:
            df.columns = [c for (_, c) in df.columns]
            df.columns.name = "cell"
        return df

    @property
    def yearly(self):
        """One row per year of operation: ``operating_years``, per tracked
        component ``product_kg``, ``electrical_J``, ``thermal_J``, the plant
        ``cost`` of the year [currency] and the cumulative cost per kg over years
        1..y, ``cost_per_kg_cumulative`` (discounted) and
        ``cost_per_kg_cumulative_undiscounted`` [currency/kg], ``cooling_J``, the
        net CO2 removal of the year ``net_removal_kg`` [kg] and the cumulative net
        removal cost ``ncrc_cumulative`` and ``ncrc_cumulative_undiscounted``
        [currency/kg] (the year-0 emission included; NaN when undefined)
        (columns ``"<name>"`` for the first component and ``"<component>.<name>"``),
        ``replacements`` and the time-weighted bed-mean activity per target
        (``"activity:<target>"``)."""
        import pandas as pd

        y = self._yearly
        data: Dict[str, Any] = {"operating_years": list(y["operating_years"])}
        for i, c in enumerate(self.components):
            for name in ("product_kg", "electrical_J", "thermal_J", "cost", "cost_per_kg_cumulative",
                         "cost_per_kg_cumulative_undiscounted", "cooling_J", "net_removal_kg", "ncrc_cumulative",
                         "ncrc_cumulative_undiscounted"):
                values = list(y.get(name, {}).get(c, []))
                data[f"{c}.{name}"] = values
                if i == 0:
                    data[name] = values
        data["replacements"] = list(y["replacements"])
        for t in self.targets:
            data[f"activity:{t}"] = list(y["mean_activity"].get(t, []))
        return pd.DataFrame(data, index=pd.Index(list(y["years"]), name="year"))

    @property
    def epoch_table(self):
        """One row per epoch: ``t_start``, ``t_end``, ``cycles``, ``cycle_time``,
        ``life``, ``replacement_before``, ``copied``, the bed-mean activity per
        target at the start, and the integrator's diagnostics."""
        import pandas as pd

        rows = []
        for e in self.epochs:
            row = {"t_start": e["t"][0], "t_end": e["t"][1], "cycles": e["cycles"], "cycle_time": e["cycle_time"],
                   "life": e["life"], "replacement_before": e["replacement_before"], "copied": e["copied"]}
            for t, v in e["mean_activity"].items():
                row[f"activity:{t}"] = v
            for k in ("error_estimate", "rejections", "css_solves", "css_cycles", "css_reached", "wall_time_s"):
                row[k] = e[k]
            rows.append(row)
        return pd.DataFrame(rows)

    def as_dict(self) -> Dict[str, Any]:
        """The JSON-ready results: ``{"lifetime": {settings, targets, cells,
        epochs, replacements, yearly, kpis, emissions, stats, notes}}`` (NaN as None)."""

        def kpi_dict(records: Sequence[Any]) -> Dict[str, Any]:
            out: Dict[str, Any] = {}
            for r in records:
                out[r.component] = {"valid": bool(r.valid), **{f: _clean(getattr(r, f)) for f in _LIFETIME_KPI_FIELDS}}
            return out

        epochs = []
        for e in self.epochs:
            epochs.append({
                "t": [e["t"][0], e["t"][1]], "life": e["life"], "cycles": e["cycles"], "cycle_time": e["cycle_time"],
                "replacement_before": e["replacement_before"], "copied": e["copied"],
                "activity": e["activity"], "activity_end": e["activity_end"], "mean_activity": e["mean_activity"],
                "mean_activity_end": e["mean_activity_end"], "kpis": kpi_dict(e["kpis"]),
                "loss_per_cycle": e["loss_per_cycle"], "per_cycle": {"start": e["start"], "end": e["end"]},
                "error_estimate": e["error_estimate"], "rejections": e["rejections"], "css_solves": e["css_solves"],
                "css_cycles": e["css_cycles"], "css_reached": e["css_reached"], "wall_time_s": e["wall_time_s"],
            })
        return _clean({"lifetime": {
            "status": self.status, "message": self.message, "settings": self.settings, "targets": self.targets,
            "components": self.components, "cells": self.cells, "epochs": epochs,
            "replacements": self.replacements, "yearly": self._yearly, "kpis": self.kpis,
            "emissions": self.emissions, "stats": self.stats, "notes": self.notes,
        }})

    def to_json(self, path: Optional[str] = None, indent: int = 1) -> str:
        """The results as JSON text (:meth:`as_dict`); written to ``path`` when given."""
        import json

        text = json.dumps(self.as_dict(), indent=indent)
        if path is not None:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
        return text


def _run_lifetime(sim: Any, replacement: Optional[str] = None, integrator: Optional[str] = None,
                  progress: Optional[Callable[[Dict[str, Any]], Any]] = None, log_level: str = "low",
                  on_message: Optional[Callable[[str, str], Any]] = None, **options: Any) -> LifetimeResult:
    """``Simulation.run_lifetime``: the engine run wrapped as a LifetimeResult."""
    core = sim._sim
    opts: Dict[str, Any] = dict(options)
    if replacement is not None:
        opts["replacement"] = replacement
    if integrator is not None:
        opts["integrator"] = integrator
    raw = core.run_lifetime(opts, progress, log_level, on_message)
    return LifetimeResult(raw, core.positions)
