"""Structural deck edits: the engine's cascades (``adsim/objects/deck_edit.h``).

``sim.edit`` changes a deck's structure the way a front end does: adding,
removing and moving layers, steps and streams, and switching a model to
another kind. Every edit keeps the rest of the deck consistent (connections,
KPI references, buffer tanks, mole fractions), and a kind switch keeps the
parameters the old and new kinds share (the same name and unit; see
:func:`skarstrom.model_kinds`). Values are then set through the parameter
registry as usual (``sim["layer[3].length"] = 0.2``).

Objects are given by ID or by their Python object (``sim.steps["Feed"]``,
``sim.layers[0]``, an endpoint); kinds by their tags (``"valve"``,
``"macropore"``, ...). A refused edit raises ``ValueError`` with the engine's
message and changes nothing.

>>> sim.edit.add_layer()                        # "Layer 2", seeded composition
>>> sim.edit.set_isotherm_kind("13X", "CarbonDioxide", "extended_dual_site_langmuir_p")
>>> sim.edit.set_stream_kind("Feed", "bottom", 0, "valve")
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Dict, List

from . import _core

if TYPE_CHECKING:  # pragma: no cover
    from . import Simulation

__all__ = ["Editor", "model_kinds"]


def model_kinds() -> Dict[str, List[Dict[str, Any]]]:
    """Every model kind's descriptor, by family.

    Each kind is ``{"tag", "label", "legacy", "parameters": [{"name", "unit",
    "default", "lower", "upper", "tunable", "label"}]}`` in its family's stored
    order. A legacy kind is not offered (the former rate coefficients, now
    presets). The rate-coefficient kind ``series_resistance`` also has
    ``resistances`` (tag, label, parent, scaled_by_capacity, parameters, LaTeX
    ``fragments`` per shape, source), ``capacity_modes`` and ``presets``.
    The kinds of the layer closure families (dispersion, heat_dispersion,
    internal_heat_transfer, external_heat_transfer) also have ``layer_kinds``:
    the layer kinds (packed, monolith, laminate) they may be set on; the
    momentum kinds have ``["packed"]`` (a structured layer does not use them).
    ``film_correlation`` lists the packed film correlations in the same form.
    Families: rate_model, rate_coefficient, momentum, dispersion,
    heat_dispersion, internal_heat_transfer, external_heat_transfer,
    particle_heat_transfer, boundary, stream, profile, flow, pump,
    pump_energy, pump_efficiency, pump_power and isotherm (with ``competitive``,
    ``water_coupled``, ``fittable``, ``iast`` and ``paired``). A profile
    parameter whose unit is ``"@"`` takes the unit of the profiled quantity.
    """
    return dict(_core.model_kinds())


class Editor:
    """The structural cascades of one :class:`~skarstrom.Simulation` (``sim.edit``)."""

    __slots__ = ("_sim",)

    def __init__(self, sim: "Simulation") -> None:
        self._sim = sim

    # ---- plumbing ------------------------------------------------------------------
    def _do(self, op: str, *args: Any) -> Any:
        try:
            return self._sim._sim.edit(op, list(args))
        finally:
            self._sim._invalidate()

    def _step(self, step: Any) -> int:
        if isinstance(step, int):
            return step
        if hasattr(step, "id") and not isinstance(step, str):
            return int(step.id)
        return int(self._sim.steps[step].id)

    def _layer(self, layer: Any) -> int:
        return int(self._sim._layer_id(layer))

    def _adsorbent(self, adsorbent: Any) -> int:
        return int(self._sim._adsorbent_id(adsorbent))

    def _reaction(self, adsorbent_id: int, reaction: Any) -> int:
        if isinstance(reaction, int):
            return reaction
        if hasattr(reaction, "id") and not isinstance(reaction, str):
            return int(reaction.id)
        return int(self._sim.adsorbents.by_id(adsorbent_id).reactions[reaction].id)

    def _rx(self, adsorbent: Any, reaction: Any) -> tuple:
        aid = self._adsorbent(adsorbent)
        return aid, self._reaction(aid, reaction)

    @staticmethod
    def _endpoint(endpoint: Any) -> int:
        if isinstance(endpoint, int):
            return endpoint
        eid = int(getattr(endpoint, "id", -1))
        if eid < 0:
            raise ValueError("give one endpoint (a stream or a pressure boundary), not a step end with several")
        return eid

    # ---- layers ----------------------------------------------------------------------
    def edit_user_component(self, name: str, *, molar_mass: Any = None, formula: Any = None,
                            molar_volume: Any = None, diffusivity: Any = None) -> None:
        """Change a user component's molar mass [kg/mol], formula, molar volume V_A [m3/mol]
        or constant diffusivity [m2/s] (0 = Wilke-Chang from V_A); a field left as None keeps
        its value. Quantities are converted. There is no rename. *New in 0.19.*"""
        from . import units

        fields: Dict[str, Any] = {}
        for key, value, unit in (("molar_mass", molar_mass, "kg/mol"), ("molar_volume", molar_volume, "m3/mol"),
                                 ("diffusivity", diffusivity, "m2/s")):
            if value is not None:
                fields[key] = units._quantity_to(value, unit, key) if units.is_quantity(value) else float(value)
        if formula is not None:
            fields["formula"] = str(formula)
        self._do("edit_user_component", name, fields)

    # ---- components ----------------------------------------------------------------
    def move_component(self, name: str, index: int) -> None:
        """Move a component to position ``index`` (0-based) of the component list; the
        components between move one place. Every setting of each component is kept (they are
        stored by name); the KPI configuration follows the new order. On a liquid deck the
        first component is the solvent; a move that makes a user component the solvent is
        refused. *New in 0.19.*"""
        index = int(index)
        if index < 0:
            raise ValueError(f"the component position must be 0 or more, not {index}")
        self._do("move_component", name, index)

    def set_solvent(self, name: str) -> None:
        """Make a component the solvent of a liquid deck (move it to position 0; see
        :meth:`move_component`). Refused on a gas deck. *New in 0.19.*"""
        self._do("set_solvent", name)

    def add_layer(self, name: str = "") -> int:
        """Append a layer ("Layer N" when unnamed; a taken name is made unique) with a
        seeded composition; returns its layer ID."""
        return int(self._do("add_layer", name))

    def remove_layer(self, layer: Any) -> None:
        """Remove a layer and the steps' energy sources on it."""
        self._do("remove_layer", self._layer(layer))

    def move_layer(self, layer: Any, offset: int) -> None:
        """Move a layer one place towards the product end (+1) or the feed end (-1)."""
        self._do("move_layer", self._layer(layer), int(offset))

    # ---- steps -------------------------------------------------------------------------
    def add_step(self, name: str = "") -> int:
        """Append a step with the default ends (a one-stream flow inlet at the bottom, a
        constant-pressure outlet at the top; compositions sum to 1); returns its step ID."""
        return int(self._do("add_step", name))

    def remove_step(self, step: Any) -> None:
        """Remove a step; its connections, KPI references and the buffer tanks drawing from it go too."""
        self._do("remove_step", self._step(step))

    def duplicate_step(self, step: Any) -> int:
        """Copy a step (inserted after it, disconnected); returns the copy's step ID."""
        return int(self._do("duplicate_step", self._step(step)))

    def move_step(self, step: Any, offset: int) -> None:
        """Move a step one place later (+1) or earlier (-1)."""
        self._do("move_step", self._step(step), int(offset))

    # ---- streams and connections ----------------------------------------------------------
    def add_stream(self, step: Any, side: str, kind: str = "flow") -> int:
        """Add a ``"flow"``, ``"valve"`` or ``"pump"`` stream to a step's flow end; returns its endpoint ID."""
        return int(self._do("add_stream", self._step(step), side, kind))

    def remove_stream(self, step: Any, side: str, index: int) -> None:
        """Remove stream ``index`` of a step's flow end, with its connection and references."""
        self._do("remove_stream", self._step(step), side, int(index))

    def connect(self, a: Any, b: Any) -> None:
        """Connect two endpoints under a fresh pair id."""
        self._do("connect", self._endpoint(a), self._endpoint(b))

    # ---- lines (named sources and sinks) ---------------------------------------------------
    def make_lines(self) -> int:
        """Give the deck its lines: endpoints of one direction with the same outside pressure,
        temperature and composition share one. An endpoint with a connection or a buffer tank
        stays as it is. The results do not change. Returns how many lines were added. *New in 0.29.*"""
        return int(self._do("make_lines"))

    def set_endpoint_line(self, endpoint: Any, line: Any) -> None:
        """Refer an endpoint to a line (``None``: to none). Unlike ``endpoint.set_line``, this
        replaces a connection or a buffer tank. *New in 0.29.*"""
        self._do("set_endpoint_line", self._endpoint(endpoint), 0 if line is None else self._line(line))

    def rename_line(self, line: Any, name: str) -> None:
        """Rename a line; the name of another line is refused. *New in 0.29.*"""
        self._do("rename_line", self._line(line), name)

    def remove_line(self, line: Any) -> None:
        """Remove a line; its endpoints keep the values it gave them. *New in 0.29.*"""
        self._do("remove_line", self._line(line))

    def prune_lines(self) -> int:
        """Drop the line references a run refuses (a missing line, a source on an outlet); returns
        how many. *New in 0.29.*"""
        return int(self._do("prune_lines"))

    def _line(self, line: Any) -> int:
        if isinstance(line, str):
            line = self._sim.lines[line]
        return int(getattr(line, "id", line))

    def set_pressure_boundary_name(self, endpoint: Any, name: str) -> None:
        """Name a pressure boundary (``""``: no name). A label only: results and references keep
        the endpoint's ID and automatic name. *New in 0.29.*"""
        self._do("set_pressure_boundary_name", self._endpoint(endpoint), name)

    # ---- kind switches ---------------------------------------------------------------------
    def set_isotherm_kind(self, adsorbent: Any, component: str, kind: str) -> None:
        """The isotherm of one component; shared parameters (same name and unit) are kept."""
        self._do("set_isotherm_kind", self._adsorbent(adsorbent), self._sim._component(component), kind)

    def set_mass_transfer_kind(self, adsorbent: Any, component: str, model: str, coefficient: str) -> None:
        """The rate model (``"ldf"``, ``"ldf2"``, ``"dual_rate_ldf"``) of one component and a coefficient
        preset (``"constant"``, ``"arrhenius"``, ``"macropore"``, ``"macropore_knudsen"``, ``"haynes"``,
        ``"macropore_capacity"``) or ``"series_resistance"``, which keeps the current switches."""
        self._do("set_mass_transfer_kind", self._adsorbent(adsorbent), self._sim._component(component), model,
                 coefficient)

    def set_mass_transfer_resistance(self, adsorbent: Any, component: str, tag: str, on: bool,
                                     site: str = "fast") -> None:
        """Switch one resistance (``"film"``, ``"macropore"``, ``"molecular"``, ``"knudsen"``,
        ``"surface"``, ``"micropore"``, ``"lumped"``) of a component's coefficient on or off, on the
        ``"fast"`` or ``"slow"`` site. Refused (ValueError): the last of film, macropore, micropore and
        lumped off, molecular, knudsen or surface without macropore, the last of molecular and knudsen
        off while macropore is on."""
        self._do("set_mass_transfer_resistance", self._adsorbent(adsorbent), self._sim._component(component),
                 site, tag, bool(on))

    def set_capacity_factor_mode(self, adsorbent: Any, component: str, mode: str, site: str = "fast") -> None:
        """The capacity-factor mode (``"none"``, ``"slope"``, ``"secant"``, ``"fixed"``) of a
        component's coefficient, on the ``"fast"`` or ``"slow"`` site."""
        self._do("set_capacity_factor_mode", self._adsorbent(adsorbent), self._sim._component(component),
                 site, mode)

    def set_dispersion_kind(self, layer: Any, kind: str) -> None:
        self._do("set_dispersion_kind", self._layer(layer), kind)

    def set_heat_dispersion_kind(self, layer: Any, kind: str) -> None:
        self._do("set_heat_dispersion_kind", self._layer(layer), kind)

    def set_internal_heat_transfer_kind(self, layer: Any, kind: str) -> None:
        self._do("set_internal_heat_transfer_kind", self._layer(layer), kind)

    def set_external_heat_transfer_kind(self, layer: Any, kind: str) -> None:
        self._do("set_external_heat_transfer_kind", self._layer(layer), kind)

    def set_particle_heat_transfer_kind(self, kind: str) -> None:
        self._do("set_particle_heat_transfer_kind", kind)

    def set_boundary_kind(self, step: Any, side: str, kind: str) -> None:
        """Make a step end a ``"pressure"``, ``"flow"`` or ``"closed"`` boundary."""
        self._do("set_boundary_kind", self._step(step), side, kind)

    def set_stream_kind(self, step: Any, side: str, index: int, kind: str) -> None:
        """The device of a stream (``"flow"``, ``"valve"``, ``"pump"``); it keeps its endpoint ID."""
        self._do("set_stream_kind", self._step(step), side, int(index), kind)

    def set_flow_kind(self, endpoint: Any, kind: str) -> None:
        """The flow quantity of a set-flow stream (velocity, volumetric_flow, molar_flow, mass_flow)."""
        self._do("set_flow_kind", self._endpoint(endpoint), kind)

    def set_profile_kind(self, endpoint: Any, target: str, kind: str) -> None:
        """The profile of an endpoint's ``"pressure"``, ``"flow"`` or ``"temperature"``."""
        self._do("set_profile_kind", self._endpoint(endpoint), target, kind)

    def set_pump_kind(self, endpoint: Any, kind: str) -> None:
        """``"none"``, ``"compressor"`` or ``"vacuum_pump"``; efficiency and energy models carry over."""
        self._do("set_pump_kind", self._endpoint(endpoint), kind)

    def set_pump_efficiency_kind(self, endpoint: Any, kind: str) -> None:
        self._do("set_pump_efficiency_kind", self._endpoint(endpoint), kind)

    def set_pump_power_kind(self, endpoint: Any, kind: str) -> None:
        self._do("set_pump_power_kind", self._endpoint(endpoint), kind)

    # ---- reactions -------------------------------------------------------------------------
    # A reaction is given by its ID, its name on the adsorbent or its object
    # (``sim.adsorbents["Ni"].reactions["SMR"]``). Values go through the registry
    # (``adsorbent[A].reaction[R].*``). *New in 0.18.*
    def add_reaction(self, adsorbent: Any, name: str = "", kind: str = "power_law") -> int:
        """A reaction with an empty stoichiometry and a ``kind`` rate at its defaults ("Reaction N"
        when unnamed; a name the adsorbent has is made unique); returns its reaction ID."""
        return int(self._do("add_reaction", self._adsorbent(adsorbent), name, kind))

    def remove_reaction(self, adsorbent: Any, reaction: Any) -> None:
        """Remove a reaction (the reaction KPIs name components and stay)."""
        self._do("remove_reaction", *self._rx(adsorbent, reaction))

    def rename_reaction(self, adsorbent: Any, reaction: Any, name: str) -> None:
        """Rename a reaction; refused for an empty name or one the adsorbent's other reactions have."""
        self._do("rename_reaction", *self._rx(adsorbent, reaction), name)

    def set_reaction_kind(self, adsorbent: Any, reaction: Any, kind: str) -> None:
        """A new rate law (``"power_law"``, ``"reversible_power_law"``, ``"lhhw"``, ``"expression"``);
        shared parameters keep their values."""
        self._do("set_reaction_kind", *self._rx(adsorbent, reaction), kind)

    def set_stoichiometric_coefficient(self, adsorbent: Any, reaction: Any, component: str,
                                       coefficient: float, phase: str = "gas") -> None:
        """One coefficient (< 0 reactant, > 0 product); 0 removes the entry and its order. A new
        entry takes the default order (-coefficient for a reactant, 0 for a product).
        ``phase="adsorbed"`` (*new in 0.19*) sets the entry of the component adsorbed on the
        solid (``"<component>*"``); the first such entry seeds the solid's reference capacity.
        ``component`` may also be given as ``"<component>*"``."""
        if isinstance(component, str) and len(component) > 1 and component.endswith("*"):
            component, phase = component[:-1], "adsorbed"
        self._do("set_stoichiometric_coefficient", *self._rx(adsorbent, reaction),
                 self._sim._component(component), float(coefficient), phase)

    def set_reaction_basis(self, adsorbent: Any, reaction: Any, basis: str) -> None:
        """``"partial_pressure"`` (bar) or ``"concentration"`` (mol/m3)."""
        self._do("set_reaction_basis", *self._rx(adsorbent, reaction), basis)

    def set_reaction_effectiveness(self, adsorbent: Any, reaction: Any, mode: str, key_component: str = "") -> None:
        """``"constant"`` or ``"thiele"`` with a key reactant (empty: the first reactant)."""
        key = self._sim._component(key_component) if key_component else ""
        self._do("set_reaction_effectiveness", *self._rx(adsorbent, reaction), mode, key)

    def set_reaction_step_scope(self, adsorbent: Any, reaction: Any, scope: str) -> None:
        """``"all"`` (every step) or ``"listed"`` (only the steps of
        :meth:`set_reaction_step_active`). From ``"all"``, ``"listed"`` starts with every step
        listed. *New in 0.19.*"""
        self._do("set_reaction_step_scope", *self._rx(adsorbent, reaction), scope)

    def set_reaction_step_active(self, adsorbent: Any, reaction: Any, step: Any, active: bool = True) -> None:
        """Run (or stop) the reaction in ``step`` (name, ID or object); the scope becomes
        ``"listed"``. *New in 0.19.*"""
        self._do("set_reaction_step_active", *self._rx(adsorbent, reaction), self._step(step), bool(active))

    def add_reaction_denominator(self, adsorbent: Any, reaction: Any) -> int:
        """A new LHHW denominator (exponent 1, no terms); returns its index k (from 1)."""
        return int(self._do("add_reaction_denominator", *self._rx(adsorbent, reaction)))

    def remove_reaction_denominator(self, adsorbent: Any, reaction: Any, k: int) -> None:
        """Remove LHHW denominator k (from 1); refused for the last one."""
        self._do("remove_reaction_denominator", *self._rx(adsorbent, reaction), int(k))

    def add_reaction_adsorption_term(self, adsorbent: Any, reaction: Any, k: int = 1) -> int:
        """A new adsorption term of LHHW denominator k; returns its index j (from 1)."""
        return int(self._do("add_reaction_adsorption_term", *self._rx(adsorbent, reaction), int(k)))

    def remove_reaction_adsorption_term(self, adsorbent: Any, reaction: Any, k: int, j: int) -> None:
        """Remove adsorption term j of LHHW denominator k (both from 1)."""
        self._do("remove_reaction_adsorption_term", *self._rx(adsorbent, reaction), int(k), int(j))

    # ---- sorbent degradation ---------------------------------------------------------------
    # The structure of an adsorbent's degradation block (``adsim/objects/degradation.h``).
    # A mechanism is given by its ID, its name on the adsorbent or a dict of
    # :meth:`degradation_mechanisms`. A target is ``"*"`` (the whole adsorbent) or a
    # component. Values go through the registry (``adsorbent[A].degradation[M].*``,
    # ``adsorbent[A].degradation.initial_activity[T]``). *New in 0.20.*
    def _deg(self, op: str, *args: Any) -> Any:
        try:
            return self._sim._sim.edit_degradation(op, list(args))
        finally:
            self._sim._invalidate()

    def _gas(self, component: str) -> str:
        """A deck component's name; a gas the deck does not have is kept as given."""
        try:
            return self._sim._component(component)
        except KeyError:
            return component

    def _target(self, target: str) -> str:
        return target if target == "*" else self._sim._component(target)

    def degradation_mechanisms(self, adsorbent: Any) -> List[Dict[str, Any]]:
        """The adsorbent's degradation mechanisms in deck order: ``{"id", "name", "target",
        "kind", "basis"}`` each (empty without a degradation block)."""
        aid = self._adsorbent(adsorbent)
        for a in self._sim.deck_view()["adsorbents"]:
            if a["id"] == aid:
                block = a.get("degradation") or {"mechanisms": []}
                return [{k: m[k] for k in ("id", "name", "target", "kind", "basis")} for m in block["mechanisms"]]
        return []

    def _mech(self, adsorbent: Any, mechanism: Any) -> tuple:
        aid = self._adsorbent(adsorbent)
        if isinstance(mechanism, dict):
            mechanism = mechanism["id"]
        if isinstance(mechanism, int):
            return aid, mechanism
        if hasattr(mechanism, "id") and not isinstance(mechanism, str):
            return aid, int(mechanism.id)
        names = []
        for m in self.degradation_mechanisms(aid):
            if m["name"] == mechanism:
                return aid, int(m["id"])
            names.append(m["name"])
        raise KeyError(f"no degradation mechanism {mechanism!r} on adsorbent {aid}; it has {names}")

    def add_degradation(self, adsorbent: Any, name: str = "", target: str = "*", kind: str = "power_law") -> int:
        """A mechanism with a ``kind`` rate (``"power_law"``, ``"lhhw"`` (irreversible) or
        ``"expression"``) at its defaults: A = 1, E = 0, no orders, activity order 1, partial-pressure
        basis ("Mechanism N" when unnamed; a name the adsorbent has is made unique). Returns its ID."""
        return int(self._deg("add", self._adsorbent(adsorbent), name, self._target(target), kind))

    def remove_degradation(self, adsorbent: Any, mechanism: Any) -> None:
        """Remove a mechanism (the initial activities stay)."""
        self._deg("remove", *self._mech(adsorbent, mechanism))

    def rename_degradation(self, adsorbent: Any, mechanism: Any, name: str) -> None:
        """Rename a mechanism; refused for an empty name or one another mechanism of the adsorbent has."""
        self._deg("rename", *self._mech(adsorbent, mechanism), name)

    def set_degradation_kind(self, adsorbent: Any, mechanism: Any, kind: str) -> None:
        """A new rate law (``"power_law"``, ``"lhhw"``, ``"expression"``); shared parameters keep
        their values."""
        self._deg("set_kind", *self._mech(adsorbent, mechanism), kind)

    def set_degradation_target(self, adsorbent: Any, mechanism: Any, target: str) -> None:
        """``"*"`` or a component the adsorbent has an isotherm for."""
        self._deg("set_target", *self._mech(adsorbent, mechanism), self._target(target))

    def set_degradation_order(self, adsorbent: Any, mechanism: Any, component: str, order: float) -> None:
        """Give the rate law an order for a gas component (or set the one it has). A gas the deck
        does not have is accepted as named (the deck checks report it)."""
        self._deg("set_order", *self._mech(adsorbent, mechanism), self._gas(component), float(order))

    def remove_degradation_order(self, adsorbent: Any, mechanism: Any, component: str) -> None:
        """Erase the rate law's order entry for a component."""
        self._deg("remove_order", *self._mech(adsorbent, mechanism), self._gas(component))

    def add_degradation_denominator(self, adsorbent: Any, mechanism: Any) -> int:
        """A new LHHW denominator (exponent 1, no terms); returns its index k (from 1)."""
        return int(self._deg("add_denominator", *self._mech(adsorbent, mechanism)))

    def remove_degradation_denominator(self, adsorbent: Any, mechanism: Any, k: int) -> None:
        """Remove LHHW denominator k (from 1); refused for the last one."""
        self._deg("remove_denominator", *self._mech(adsorbent, mechanism), int(k))

    def add_degradation_adsorption_term(self, adsorbent: Any, mechanism: Any, k: int = 1) -> int:
        """A new adsorption term of LHHW denominator k; returns its index j (from 1)."""
        return int(self._deg("add_adsorption_term", *self._mech(adsorbent, mechanism), int(k)))

    def remove_degradation_adsorption_term(self, adsorbent: Any, mechanism: Any, k: int, j: int) -> None:
        """Remove adsorption term j of LHHW denominator k (both from 1)."""
        self._deg("remove_adsorption_term", *self._mech(adsorbent, mechanism), int(k), int(j))

    def set_initial_activity(self, adsorbent: Any, target: str, activity: float) -> None:
        """The activity of ``target`` at the start of a run, in (0, 1] (adds the entry or sets it).
        For an expression, set ``adsorbent[A].degradation.initial_activity[T]`` afterwards."""
        self._deg("set_initial_activity", self._adsorbent(adsorbent), self._target(target), float(activity))

    def remove_initial_activity(self, adsorbent: Any, target: str) -> None:
        """Erase the initial activity of ``target`` (it is then fresh, a = 1)."""
        self._deg("remove_initial_activity", self._adsorbent(adsorbent), self._target(target))

    # ---- identity and repair -----------------------------------------------------------------
    def ensure_ids(self) -> None:
        """Stable IDs by first appearance, connection pair ids renumbered 1..N."""
        self._do("ensure_ids")

    def repair_connections(self) -> int:
        """Re-link connections from their pair ids; returns how many orphans were disconnected."""
        return int(self._do("repair_connections"))

    def sync_kpi_config(self) -> None:
        """One KPI entry per component; references to missing endpoints dropped."""
        self._do("sync_kpi_config")

    def fill_gaps(self) -> None:
        """Fill every entry run-time initialisation would otherwise fill (idempotent)."""
        self._do("fill_gaps")
