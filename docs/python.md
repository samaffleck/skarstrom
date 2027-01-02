# Python and the command line

<!-- doc-setup
import numpy as np
time_s = np.linspace(0, 99, 50)
temperature_K = 298 + 5 * np.exp(-time_s / 30)
open("outlet_CO2.csv", "w").write("time [s],outlet_CO2\n" + "".join(f"{t},{0.01 * t / 99}\n" for t in time_s))
p_pa = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 4.0]) * 1e5
q_molkg = np.array([1.06, 1.94, 2.76, 3.47, 4.01, 4.36])
T_K = 298.15
-->

This page is the reference for the `skarstrom` Python package and the `skarstrom` command-line tool. It covers the run, the deck as objects, units, parameter paths, structural edits, the builder, results, optimisation, calibration, isotherms and the CLI. Read [Getting Started](getting-started.md) first. [Run Health](run-health.md) tells you how to examine a finished run.

The `skarstrom` Python package wraps the C++ engine (`adsim`) and runs deck files. Use it for these tasks:

- parametric studies, sensitivity analysis and optimisation.
- calibration against measured data and isotherm fitting.
- your own cost functions and your own plots.
- runs of decks from a terminal, with the `skarstrom` command.

The package is in `python/src/skarstrom/` (`__init__.py` for `Simulation`, `model.py` for the deck objects, `build.py` for the builder, `cli.py` for the CLI). The bindings are in `python/src/bindings.cpp`. They wrap `adsim::Simulation` (`core/include/adsim/simulation.h`).

## Install

[Getting Started](getting-started.md) gives the details. In short:

```bash
pip install skarstrom
pip install "skarstrom[examples]"   # also pandas, matplotlib, scipy and Jupyter
```

For the development version, build the package from a checkout. You must have Python 3.11+, CMake 3.15+ and a C++20 compiler:

<!-- no-run: builds from source -->
```bash
git clone --recursive https://github.com/samaffleck/skarstrom.git
cd skarstrom
pip install .                       # builds the engine; several minutes the first time
```

Make sure that the install is correct:

```bash
skarstrom --version
skarstrom examples                  # the bundled decks
skarstrom run Perez2019_A --cycles 3
```

The package bundles each example deck of the repository and the curated adsorbent library (refer to [Bundled data](#bundled-data)). The package also runs each deck file that `sim.save()`, the C++ API or a front end on the engine writes.

## A first run

```python
import skarstrom
from skarstrom import ureg as u                 # pint's unit registry

sim = skarstrom.examples.Perez2019_A.load()     # a bundled deck; or skarstrom.Simulation("my_deck.json")
sim.cycle.number_of_cycles = 20                 # the cycle limit, stored in the deck
sim.steps["Feed"].time = 2 * u.min              # units are explicit; a bare number is SI (seconds)
result = sim.run()

print(result.status, result.message)            # here "completed", "completed 20 cycle(s)": no CSS in 20 cycles
print(result.healthy, result.warnings)          # run-health checks (docs: Run Health)
for k in sim.kpis(cycle=-1):                    # KPIs at the last cycle
    print(k.component, k.purity, k.recovery, k.electrical_energy)
```

`run()` blocks until the run finishes. It returns a `RunResult` with these fields:

| Field | Meaning |
|---|---|
| `status` | `completed`, `reached_css`, `failed` or `cancelled` |
| `ok` | `True` for `completed` and `reached_css` |
| `message` | why the run stopped (for a failure, the reason from the solver) |
| `css_reached`, `css_cycle` | whether the run reached [cyclic steady state](cyclic-steady-state.md), and at which cycle (0-based, `-1` if not) |
| `cycles_run`, `wall_time_s` | cycles completed and wall-clock time |
| `stats` | integrator counters: steps, residual evaluations, error-test and convergence failures, Jacobian evaluations |
| `return_code` | the return value of `CoupledSolver::IntegrateCycle` (blocking runs), for diagnostics |
| `healthy`, `warnings` | `False` and a list of `RunHealthWarning` when a [run-health check](run-health.md) fired. The status and the results do not change |

The options of `run()`:

| Option | Effect |
|---|---|
| `cycles=N` | Run a maximum of N cycles in this run. The deck keeps its own `cycle.number_of_cycles`: a later `save()`, `to_json()`, optimisation, sensitivity study or calibration uses the value of the deck. *Changed in 0.21:* before, the run also wrote N into the deck. To change the deck, set `sim.cycle.number_of_cycles`. |
| `progress=f` | Calls `f(info)` after each step with a dict that has `cycle`, `step`, `total_cycles`, `total_steps` and `fraction`. If `f` returns `False`, the run stops. |
| `log_level="medium"`, `on_message=f` | Send the log messages of the solver up to that level (`low`, `medium`, `high`) to `f(level, text)`. |
| `initial_state=state` | Start from a state instead of the initial conditions of the deck (below). |

Ctrl-C stops a run and raises `KeyboardInterrupt`. A run does not change the deck: the engine compiles a copy of the deck and integrates the copy ([A run does not write the deck](cpp-library.md#a-run-does-not-write-the-deck)).

`run(initial_state=state)` starts this run from the state of a previous run, not from the initial conditions of the deck. The state is a `CycleState`, for example `sim.final_state()`. This is a warm start. After an edit (a step time, a feed composition, the cell count), the run gets to the new cyclic steady state in fewer cycles. These rules apply:

- The run remaps a state from a grid with other cells in each layer onto the grid of the deck.
- The run stretches the histories of the state onto changed step times.
- A state that does not fit (other components, layers or steps) makes the run fail, with the reason.

[Restarting from a cycle state and warm starts](cyclic-steady-state.md#restarting-from-a-cycle-state-and-warm-starts) describes `final_state()`, `run_cycle()`, `set_initial_state()`, `prepare_state()` and `check_state()`.

```python
base = skarstrom.examples.Illustrative_TSA_13X.load()
base.run()                                        # CSS after 24 cycles
edited = skarstrom.examples.Illustrative_TSA_13X.load()
edited.steps["Adsorption"].time = 660
edited.run(initial_state=base.final_state())      # CSS after 9 cycles (16 from cold)
```

## Example decks

`skarstrom.examples` has one attribute for each bundled deck. Thus your editor completes the names and shows the title and the description of each deck:

```python
ex = skarstrom.examples.Ward2022_Q100ccm
ex.title, ex.description, ex.path
sim = ex.load()                                 # same as skarstrom.Simulation(ex)
ex.copy_to("my_deck.json")                      # an editable copy
skarstrom.examples.names()                      # every name; skarstrom.examples.ALL holds the objects
skarstrom.examples.get("Perez2019_A")           # by name, when the name is in a variable
```

The decks are the decks of `examples/decks/` in the repository ([Examples](examples.md)).

## The deck as objects

A `Simulation` gives the parts of its deck as objects (`python/src/skarstrom/model.py`). When you read an attribute, you read the deck. When you assign an attribute, you set the deck value:

```python
from skarstrom import ureg as u
sim = skarstrom.examples.Perez2019_A.load()
sim.steps                                       # the cycle's steps, in order
sim.steps["Feed"].time = 120                    # a step by name...
sim.steps[0].time                               # ...or by position (0-based)
sim.steps["Feed"].bottom.velocity = 0.085       # the feed-end stream of that step
sim.lines["Feed"].temperature = 298.15          # a named source or sink of the cycle
sim.lines["Feed"].y["CO2"] = 0.15               # its mole fractions by component
sim.steps["Blowdown"].top.pressure_exponential_end = 0.1 * u.bar
sim.layers[0].length = 1.2 * u.m                # adsorbent layers, feed end first
sim.layers[0].bed_void_fraction = 0.37
ads = sim.adsorbents["13X"]
ads.heat_of_adsorption["CO2"] = 35 * u.kJ / u.mol
ads.isotherm["CO2"].b1 = 3.9e-7                 # isotherm parameters (fields depend on the isotherm kind)
ads.kinetics["CO2"].tortuosity = 3.0           # rate-model parameters (fields depend on the model)
sim.variables                                   # user variables by name: sim.variables["feed_flow"] = 2 * u.L / u.min
sim.bed.diameter, sim.wall.thickness
sim.settings.reltol = 1e-6                      # solver, CSS and energy-balance settings
sim.css.min_cycles = 3
sim.energy_balance.energy_balance_mode = 1      # isothermal
sim.info.title = "my variant"
```

The rules:

- **Attributes are the fields that each object of that kind has** (`time`, `length`, `temperature`).
- **Brackets select the things that have a name in the deck**: steps, streams, layers and adsorbents by name, and components. An integer in brackets is a position. `sim.steps.by_id(3)` selects by the ID in the deck.
- **Each step has a `bottom` (feed end, z = 0) and a `top`.** When that end has one stream or pressure boundary, its fields are available directly (`step.bottom.velocity`). When it has more than one, select one: `step.top["Purge stream"]` or `step.top[0]`.
- **A misspelt name causes an error.** A misspelt field, or a field that this deck does not have (`fraction` when the steps are timed, `velocity` on a pressure boundary), raises `AttributeError` with the fields that it has. An assignment never makes a new attribute.
- **Components** are CoolProp names (`"CarbonDioxide"`). The usual formulas (`"CO2"`, `"N2"`, `"CH4"`, `"He"`...) also work.
- **When you print an object**, it lists its values with units and string paths:

```text
>>> sim.steps["Feed"].bottom
<steps['Feed'].bottom['Feed inlet'] (endpoint id 1)>
  velocity  0.08487 m/s  endpoint[1].velocity
>>> sim.steps["Feed"].bottom.line
<lines['Feed'] (source, id 1)>
  pressure            95300 Pa  line[1].pressure
  temperature         298 K     line[1].temperature
  y['CarbonDioxide']  0.15      line[1].y[CarbonDioxide]
  y['Nitrogen']       0.85      line[1].y[Nitrogen]
```

*New in 0.29:* the example decks have named [sources and sinks](boundary-conditions.md#lines-named-sources-and-sinks). An endpoint that uses one has no `temperature` and no `y` of its own: set them on the source or sink (`sim.lines["Feed"].temperature`, `line[Feed].temperature`). In a deck without sources and sinks, set them on the stream (`step.bottom.temperature`, `endpoint[1].temperature`).

Each object also has `fields` (its field names), `get(name, unit=None)`, `set(name, value, unit=None)`, `text(name)` (the expression of a value), `path(name)` (the string path, below) and `parameters()` (its entries of `sim.parameters()`, with units and bounds). The objects are typed. Thus editors complete the fields and show the unit of each field.

## Units

**A bare number is in the SI unit of the field**: seconds, kelvin, pascal, metre, m/s, mol/s, kg/m³, J/mol and so on. The documentation of each field, the printed objects and `Parameter.unit` give the unit. To use a different unit, give a [pint](https://pint.readthedocs.io) quantity, or the number and its unit:

```python
from skarstrom import ureg as u       # pint's application registry (skarstrom installs pint)

step = sim.steps["Feed"]
step.time = 120                       # 120 s
step.time = 2 * u.min                 # a pint quantity
step.set("time", 2, "min")            # a number and its unit
step.get("time", unit="min")          # 2.0: read back in any unit
sim.lines["Feed"].temperature = u.Quantity(25, "degC")   # offset units (°C, °F) need Quantity()
sim.layers[0].set("length", 1.2, "m")
sim.adsorbents["13X"].heat_of_adsorption.set("CO2", 35, "kJ/mol")
```

The engine compares the unit with the dimension of the field. Thus a mistake causes an error, not a wrong number:

```text
>>> step.time = 2 * u.bar
ValueError: step[1].time expects a time [s]; 2 bar is a pressure
```

pint converts pint quantities. Thus each unit that pint knows works, and a quantity from your own `pint.UnitRegistry()` also works. The engine reads a unit given as text (the `unit=` argument) with the [LLNL units](https://github.com/LLNL/units) library, as it reads the units in decks and in `skarstrom run --set`. It accepts:

- SI symbols with prefixes (`kPa`, `mmol`, `cm`, `kJ`).
- compound units (`kJ/mol`, `W/(m^2*K)`, `mmol/g`, `kg/m3`, `1/bar`).
- named units (`bar`, `atm`, `psi`, `degC`, `degF`, `min`, `h`, `L/min`, `SCCM`, `Nm3/h`, `%`, `ppm`).

All the text after a `/` is in the denominator. Thus `W/m2-K` means W/(m²·K). A temperature in `degC` alone is absolute. Inside a compound unit (`J/(kg*degC)`), it is a temperature difference. `skarstrom.units.convert(25, "degC", "K")` converts plain numbers.

A field also accepts text. Decks store values as text. The text is an expression (`"t_feed / 3"`, with the [user variables](global-variables.md) of the deck) or a quantity in deck syntax (`"2 [min]"`, also `"2 min"`). In scripts, use pint or `set(value, unit)`. Use text for decks, the command line and expressions.

To make units mandatory, make the simulation with `require_units=True`. A bare number for a dimensional field then raises `TypeError`. Dimensionless values, counts and switches still take plain numbers:

<!-- no-run: shows the error -->
```python
from skarstrom import ureg as u
sim = skarstrom.Simulation(skarstrom.examples.Perez2019_A, require_units=True)
sim.steps["Feed"].time = 120          # TypeError: step[1].time is a time [s]; ... give the unit
sim.steps["Feed"].time = 120 * u.s    # fine
```

## Parameter paths

Each value also has a stable string **path**. The object layer uses the paths internally. Use paths when the parameter is data: sweeps, sensitivity studies, the optimiser, configuration files and the command line. `sim.parameters()` lists them, and `skarstrom params deck.json` prints the same list. The registry is `adsim::ParameterRegistry` (`core/include/adsim/parameters/parameter_registry.h`):

```python
for p in sim.parameters(tunable_only=True):
    print(p.path, p.value, p.unit, p.bounds, p.alias)
```

Paths look like this:

| Path | Value |
|---|---|
| `cycle.number_of_cycles`, `cycle.total_time` | number of cycles; total cycle time (fraction mode) |
| `step[2].time`, `step[2].fraction` | a step's duration or cycle fraction |
| `line[1].temperature`, `line[1].pressure`, `line[Feed].y[CarbonDioxide]` | values of a named source or sink |
| `endpoint[5].temperature`, `endpoint[5].y[CarbonDioxide]` | inlet temperature and mole fraction of a stream or pressure boundary without a source or sink |
| `endpoint[5].velocity`, `.molar_flow`, `.volumetric_flow`, `.mass_flow` | a stream's constant flow |
| `endpoint[3].pressure` | a pressure boundary's constant pressure (`pressure_linear_end`, `pressure_exponential_end`, `pressure_log_linear_end` for ramps) |
| `endpoint[5].pump.efficiency` | pump, compressor and vacuum-pump settings |
| `bed.diameter` (a tapered bed: `bed.bottom_diameter`, `bed.top_diameter`; a radial annulus: `bed.inner_radius`, `bed.height`, `bed.flow_direction`), `bed.ambient_temperature`, `wall.thickness` | column and wall |
| `layer[1].length`, `layer[1].bed_void_fraction`, `layer[1].particle_diameter` | layer properties and correlation coefficients |
| `adsorbent[1].solid_density`, `adsorbent[1].heat_of_adsorption[CarbonDioxide]` | adsorbent properties |
| `adsorbent[1].isotherm[CarbonDioxide].b1`, `adsorbent[1].kinetics[CarbonDioxide].k` | isotherm and rate-model parameters |
| `variable[feed_flow]` | a [user variable](global-variables.md) |
| `layer[1].momentum_model`, `energy_balance.energy_balance_mode`, `energy_balance.isothermal_temperature` | model switches (integers or true/false) and the isothermal temperature |
| `settings.reltol`, `css.min_cycles`, `info.title` | solver settings, CSS settings, deck information |

The numbers in brackets are IDs in the deck. Thus a path continues to work when you rename a step, stream, layer or adsorbent. Each parameter also has an **alias** that uses the display names, for example `step[Feed].time`, `step[Feed].bottom[Feed gas].temperature` or `layer[Layer 1].length`. You can use the two forms. The registry does not accept an alias that matches two objects with the same name. Then you must use the ID path. `obj.path("time")` gives the path of a field of an object.

```python
from skarstrom import ureg as u
sim["step[Feed].time"] = 120.0                # a number (SI)
sim["endpoint[2].pressure"] = 1.5 * u.bar     # a quantity
sim["step[2].time"] = "0.2 * 95"              # an expression (it may use the deck's user variables)
sim.set("step[1].time", 2, unit="min")
sim.update({"css.min_cycles": 3, "settings.reltol": 1e-6})
print(sim["step[Feed].time"], sim.get("step[1].time", unit="min"), sim.get_text("endpoint[2].pressure"))
```

Values use the same unit rules as the objects. A string sets the expression of the parameter, and the engine evaluates it immediately. An expression that is not valid raises `ValueError`, and the old value stays. `tunable_only=True` keeps the numeric model values that the optimiser can change, each with suggested search bounds. A value that is a formula is not tunable, because a number would replace the formula.

`sim.save("new_deck.json")` writes the deck with your changes. After a run, while the deck is unchanged since that run, the file holds the copy of the deck that the run used (its evaluated expressions and fix-ups). The number of cycles in the file is the value of the deck, not the `cycles=` of the run. *Changed in 0.21.*

### Structural edits

Parameters change values. Some methods change the structure of the deck, with the cascades that keep it consistent. They call `adsim/objects/deck_edit.h` of the engine:

```python
sim.add_component("Argon")            # 0 mole fraction everywhere, default physics on every adsorbent
sim.remove_component("Argon")
ads = sim.add_library_adsorbent("zeolite-13x")   # a material's recommended entry; returns the new adsorbent's ID
ads = sim.add_library_adsorbent("zeolite_13x_streb2021")   # or one entry (a variant) by its key
```

The method adds a library adsorbent to the adsorbent directory of the deck. The run uses it, and its values occur in `sim.parameters()`, when a layer contains it. A layer that had no adsorbent gets it automatically.

`sim.edit` holds the other cascades of the engine: the edits that a front end makes. Each edit keeps the connections, KPI references, buffer tanks and mole fractions consistent. A kind switch keeps each parameter that the old and the new kinds share (the same name and unit, from the kind descriptors that `skarstrom.model_kinds()` lists). The other parameters get the defaults of the new kind. Give objects by ID or as objects. An edit that the engine does not accept raises `ValueError` and changes nothing.

```python
layer = sim.edit.add_layer()                   # "Layer 2" (a taken name is made unique), composition seeded
sim.edit.move_layer(layer, -1)                 # one place towards the feed end
step = sim.edit.add_step()                     # a one-stream flow inlet at the bottom, a pressure outlet at the top
copy = sim.edit.duplicate_step(step); sim.edit.move_step(copy, -1); sim.edit.remove_step(copy)
valve = sim.edit.add_stream(step, "bottom", "valve")     # returns the endpoint ID
sim.edit.set_stream_kind(step, "bottom", 0, "pump")      # keeps the endpoint ID, name, temperature, composition
sim.edit.set_boundary_kind(step, "top", "flow")          # pressure / flow / closed
sim.edit.set_profile_kind(valve, "pressure", "exponential")   # a constant's value becomes the ramp's end
sim.edit.set_isotherm_kind("13X", "CarbonDioxide", "extended_dual_site_langmuir_p")  # keeps m1, b1, q1, ...
sim.edit.set_mass_transfer_kind("13X", "CarbonDioxide", "ldf", "macropore_knudsen")  # keeps the tortuosity, ...
sim.edit.set_dispersion_kind(layer, "ruthven"); sim.edit.set_pump_kind(4, "none")      # a pressure boundary's pump (endpoint 4 of Perez2019_A)
sim.edit.connect(valve, 3); sim.edit.ensure_ids(); sim.edit.repair_connections(); sim.edit.fill_gaps()
sim.edit.move_component("Nitrogen", 0)         # reorder the components; their settings are kept (New in 0.19)
```

`ensure_ids()` numbers the steps, endpoints and layers in the order in which they first occur, and numbers the connection pair ids 1..N again. Thus two decks with the same structure save the same IDs. `fill_gaps()` fills each entry that the run would otherwise fill: a mole fraction for each component everywhere, heat capacities, default physics on each adsorbent, empty layer compositions, KPI entries. A deck that you edit only through these methods already has them.

The builder methods of the next section also work on a loaded deck, not only on a new deck.

## Views and manifests

The engine describes a deck and the related data (KPIs, units, warnings, components, example decks) as JSON. The package returns that JSON without change. Nothing here is a Python copy: a front end, a script and the CLI read the same data. [Deck View and Manifests](deck-view.md) defines the shapes.

```python
import skarstrom as sk

sim = sk.examples.Perez2019_A.load()
view = sim.deck_view()                   # structure plus every editable value, as plain dicts
schema = sk.deck_view_schema()           # JSON Schema of the view (validate it with jsonschema if you like)

feed = view["steps"][0]                  # steps, layers, adsorbents, cycle, kpis, variables ...
time = next(v for v in feed["values"] if v["key"] == "time")
print(time["path"], time["text"], time["unit"], time["lower"], time["upper"])   # step[1].time 99 s 0.0 1000.0

sim[time["path"]] = 2 * sk.ureg.min      # every value in the view is a registry path: edit by path
sim.save("modified.json")
```

Each value has its `path`, `alias`, `label`, `value` (SI), `text` (the expression), `unit`, bounds and, for a choice, its `choices`. If you set each value back by its path, the deck does not change. The test suite examines this for each bundled deck. After a structural edit (`sim.edit`), call `sim.deck_view()` again: the view always describes the current deck.

The package reads the manifests one time in each process:

```python
sk.kpi_manifest()          # KPI key, label, unit, family, description (the KPIRecord fields)
sk.unit_manifest()         # unit categories and suggested units; sk.check_unit("kPa", "pressure")
sk.unit_display("W/(m2-K)") # "W/(m²·K)": a unit's display form (New in 0.19)
sk.warning_manifest()      # advisory warnings; each one's switch is a settings.warn_* path
sk.component_manifest()    # formula, molar mass, CAS, heat-capacity source, aliases
sk.component_aliases()     # {"CO2": "CarbonDioxide", ...}: the names the typed objects accept
sk.example_manifest()      # the bundled decks: title, family, summary
```

## Building a simulation in Python

You can write a full deck in code. `Simulation.new()` starts an empty deck. The `add_*` and `set_*` methods make the structure, and a kind name selects each model. The C++ code makes the structure (`core/include/adsim/objects/deck_builder.h`). Then you set each value like other fields, with the same unit rules. `skarstrom.build_kinds()` lists the kinds of each model family. An unknown kind raises `ValueError` with a list of the valid kinds. A new deck uses the End-of-cycle state [CSS method](cyclic-steady-state.md) unless you set `css.method`.

```python
import skarstrom as sk
from skarstrom import ureg as u

sim = sk.Simulation.new(title="CO2/N2 VSA")
sim.add_component("CarbonDioxide")
sim.add_component("Nitrogen")

ads = sim.add_adsorbent("13X", solid_density=1138 * u.kg / u.m**3, heat_capacity=900 * u.J / (u.kg * u.K),
                        thermal_conductivity=0.63 * u.W / (u.m * u.K), particle_void_fraction=0.35)
ads.set_isotherm("extended_dual_site_langmuir_c", {
    "CO2": {"m1": 2.768, "b1": 3.934e-7, "q1": 40.98 * u.kJ / u.mol, "m2": 2.758, "b2": 1.256e-7, "q2": 34.19 * u.kJ / u.mol},
    "N2":  {"m1": 2.768, "b1": 3.134e-6, "q1": 15.71 * u.kJ / u.mol, "m2": 2.758, "b2": 3.134e-6, "q2": 15.72 * u.kJ / u.mol},
})
ads.set_rate_model("CO2", "ldf", "macropore", tortuosity=3, macropore_void_fraction=0.35)
ads.set_rate_model("N2", "ldf", "macropore", tortuosity=3, macropore_void_fraction=0.35)
ads.heat_of_adsorption["CO2"] = 30.85 * u.kJ / u.mol
ads.heat_of_adsorption["N2"] = 15.93 * u.kJ / u.mol

sim.bed.set_shape("cylinder", diameter=3.2 * u.cm)
sim.wall.set_material("ss316l")                       # library properties; or "custom" with your own
sim.wall.thickness = 3.1 * u.mm
sim.wall.set_boundary("zero_flux")                    # or "fixed", fixed_temperature=...

layer = sim.add_layer("13X", composition={"13X": 1.0}, momentum="kozeny_carman",
                      length=0.3 * u.m, cells=30, bed_void_fraction=0.41, particle_diameter=1.5 * u.mm)
layer.set_dispersion("ruthven")
layer.set_heat_dispersion("constant", heat_dispersion_coefficient=0.0903)
layer.set_internal_heat_transfer("constant", internal_htc=8.6)
layer.set_external_heat_transfer("constant", external_htc=10)

sim.initial_conditions.pressure = 1 * u.bar
sim.initial_conditions.temperature = 298
sim.initial_conditions.y["N2"] = 1.0

feed = sim.add_step("Feed", time=99 * u.s)              # a new step has both ends closed
feed.bottom.set_streams("inlet", [
    sk.Stream("Feed inlet", flow=sk.velocity(8.5 * u.cm / u.s), y={"CO2": 0.15, "N2": 0.85}, temperature=298),
])
feed.top.set_pressure("outlet", 1 * u.bar)
blowdown = sim.add_step("Blowdown", time=19)
blowdown.top.set_pressure("outlet", sk.exponential(0.06 * u.bar))
evacuation = sim.add_step("Evacuation", time=57)
evacuation.bottom.set_pressure("outlet", sk.exponential(0.032 * u.bar),
                               pump=sk.Pump("vacuum_pump", efficiency=0.72, discharge_pressure=1 * u.bar))
pressurisation = sim.add_step("Pressurisation", time=30)
pressurisation.bottom.set_pressure("inlet", sk.linear(1 * u.bar), y={"CO2": 0.15, "N2": 0.85}, temperature=298)

sim.kpi.track("CO2", feed=[feed.bottom, pressurisation.bottom], product=[evacuation.bottom])
sim.cycle.number_of_cycles = 50
result = sim.run()
```

What each part takes:

| Call | Kinds and values |
|---|---|
| `sim.add_variable(name, value, category=, formula=, description=)` | a user variable other values can use in expressions (`time="2 * t_feed"`); `category` is its unit category (`build_kinds()["variable_category"]`); a `value` or a `formula` of other variables |
| `sim.add_component(name)` | a CoolProp name or formula |
| `sim.add_adsorbent(name, **values)` | `solid_density`, `heat_capacity`, `thermal_conductivity`, `particle_void_fraction`; new components get an inert isotherm and a constant LDF rate |
| `ads.set_isotherm(kind, {component: {param: value}}, components=None)` | `build_kinds()["isotherm"]`; the parameters are those of `skarstrom.isotherm_parameters(kind)`. Components given together share one (competitive) isotherm |
| `ads.set_mixing_rule(kind)` | `none` (each isotherm on its own) or `iast` (Ideal Adsorbed Solution Theory over the pure isotherms; see [Isotherms](isotherms.md#mixture-loadings-the-mixing-rule-and-iast)); also the field `ads.mixing_rule` |
| `ads.set_rate_model(component, model, coefficient, resistances=None, capacity_factor_mode=None, **values)` | model `ldf`, `ldf2` or `dual_rate_ldf` (`split`, slow-site `slow_<name>` values); coefficient `series_resistance` (the [resistance model](kinetic-models.md#mass-transfer-coefficient): lumped term only until `resistances=[...]` switches terms on) or a preset: `constant` (k), `arrhenius`, `macropore`, `macropore_knudsen`, `haynes`, `macropore_capacity`; `capacity_factor_mode` `slope` (the default) or `secant`. *New in 0.9:* `resistances=`, `capacity_factor_mode=` |
| `ads.set_rate_resistance(component, tag, on=True, site="fast")` | Switch one resistance (`film`, `macropore`, `molecular`, `knudsen`, `micropore`, `lumped`) on or off; `site="slow"` for a dual-rate slow site. *New in 0.9;* `molecular` *new in 0.12.* |
| `ads.add_reaction(name, nu, kind="power_law", basis=None, effectiveness=None, key_component=None, adsorption_terms=0, denominators=None, **values)` | a [reaction](reactions.md) on the adsorbent; `nu` maps components to coefficients (< 0 reactant); `kind` `power_law`, `reversible_power_law`, `lhhw` or `expression`; `basis` `partial_pressure` or `concentration`; `effectiveness` `constant` or `thiele` (with `key_component`); `denominators` the term count of each `lhhw` denominator, one per kind of site (*New in 0.14.*). A key `"<C>*"` in `nu` is the component adsorbed on this solid, and `ads.reference_capacity["<C>"]` its reference capacity in mol/kg (see [Adsorbed species](reactions.md#adsorbed-species); *New in 0.19.*). Returns a `Reaction` whose `set_kind`, `set_stoichiometry`, `set_basis`, `set_effectiveness`, `set_steps` (the steps a reaction runs in; *New in 0.19*), `add_denominator`, `add_adsorption_term(denominator=1)` and rate-law values (`rx.rate.pre_exp_factor`, `rx.rate.denominator[k].adsorption[j].energy`) change it. *New in 0.9.* |
| `sim.bed.set_shape(kind, **values)` | `cylinder` (diameter), `square` (width), `rectangle` (width, length), `tapered` (bottom_diameter, top_diameter: a [cone](deck-file-format.md#tapered-bed-shape-version-7), *New in 0.30.*), `radial_annulus` (inner_radius, height, flow_direction `inward` or `outward`: a [radial-flow bed](deck-file-format.md#radial-annulus-bed-shape-version-8), *New in 0.30.*) |
| `sim.bed.set_thermal_equilibrium(kind)`, `sim.bed.set_particle_heat_transfer("constant", particle_htc=...)` | `lte` or `ltne` |
| `sim.wall.set_material(kind, **values)`, `sim.wall.set_boundary(kind, **values)` | a library material or `custom`; `zero_flux` or `fixed` |
| `sim.add_layer(name, composition=, momentum=, kind=, channel_shape=, **values)` | composition by adsorbent name (mass fractions: numbers, or expressions over deck variables such as `"x"` and `"1 - x"`); momentum `ergun`, `kozeny_carman` or `blake_kozeny`; `length`, `cells`, `bed_void_fraction`, `particle_diameter`; `kind` `packed` (default), `monolith` or `laminate` with its geometry ([below](#monolith-and-laminate-layers); *New in 0.19.*) |
| `layer.set_kind(kind, channel_shape=, **values)`, `layer.set_channel_shape(shape)` | `packed`, `monolith` or `laminate`, then the geometry of that kind; `square` or `circular` channels. *New in 0.19.* |
| `layer.set_dispersion`, `set_heat_dispersion`, `set_internal_heat_transfer`, `set_external_heat_transfer` | `constant` or a correlation (`ruthven`, `krupiczka`, `zehner_schlunder` (*New in 0.17.*), `channel`, `dixon`, `leva`, `li_finlayson`, `martin_nilles` (*New in 0.17.*), `churchill_bernstein`, `churchill_chu_vertical`, `churchill_chu_horizontal`, `yang_vertical_cylinder`, `mixed_convection_vertical`, `mixed_convection_horizontal`; legacy: `holman`, use `churchill_bernstein`) with its values |
| `sim.add_step(name, time=)` or `fraction=` | appended to the cycle |
| `end.set_streams(direction, [streams])` | `"inlet"` or `"outlet"`; `sk.Stream(name, flow=, y=, temperature=, pump=)`, `sk.ValveStream(name, pressure=, cv=, xt=, check_valve=, opening_start=, opening_ramp_time=, law=)` or `sk.PumpStream(name, power=, pump=, y=, temperature=, setpoint=, proportional_band=)` |
| `end.set_pressure(direction, pressure, temperature=, y=, pump=)` | a value or a profile |
| `end.set_closed()` | no flow |
| `step.add_energy_source(layer, power=)` | heats (positive) or cools a layer during the step [W] |
| `step.set_heating_medium(temperature, heat_transfer_coefficient=, exchanger_area_per_volume=, exchanger_heat_transfer_coefficient=, enabled=True)` | a [heating medium](wall-energy-balance.md#heating-medium-jacket) for the step: a jacket on the wall and, with an exchanger area, an internal exchanger. `temperature` is a value or a profile, e.g. `sk.linear(400, start=300, time=600)`; its values are then `step[ID].medium.*`. `enabled=False` switches it off. *New in 0.19.* |
| `sim.connect(a, b)` | two endpoints (an outlet stream feeding an inlet stream or pressure boundary of another step) |
| `inlet.set_buffer_tank(source, percentage=)` | an inlet fed, time-averaged, with `percentage` % of what endpoint `source` produced in its last run; `None` removes it. `heater=True` brings the gas to the `temperature` of the inlet ([heater](boundary-conditions.md#heater-on-a-buffer-tank-inlet), *New in 0.29.*) |
| `sim.add_line(name, kind, pressure=, temperature=, y=)` | a named `"source"` or `"sink"` outside the beds, shared by the endpoints that refer to it ([Lines](boundary-conditions.md#lines-named-sources-and-sinks)); `sim.lines["Feed"].pressure` changes its values. *New in 0.29.* |
| `endpoint.set_line(line)` | the outside pressure, temperature and composition of the endpoint come from `line`; `None` ends this. *New in 0.29.* |
| `sim.kpi.track(component, feed=, product=, recycle=)` | endpoints or step ends (all their streams); `recycle` is optional |

The builder helpers are in `python/src/skarstrom/build.py`:

- **Flows:** `sk.velocity`, `sk.volumetric_flow`, `sk.molar_flow` or `sk.mass_flow`, each with a value or a profile.
- **Profiles:** `sk.constant(v)`, `sk.linear(end, start=, time=)`, `sk.exponential(end, start=, time=, factor=)`, `sk.log_linear(end, start=, time=)` and `sk.double_exponential(end, rate_1, rate_2, weight, start=)`. `factor` is the F of the exponential: after `time`, the change that remains is 1/F of the initial change (default 100). The double exponential takes its two rates [1/s] and the weight of the first term. It does not use `time`.
- **Pressure ramps** start from the bed pressure. Do not give `start` for them. A ramp lasts the full step, unless you give `time` (not longer than the step). For example, `sk.linear("1 bar", time="10 s")` pressurises in 10 s and then holds.
- **Pumps:** `sk.Pump(kind, energy, efficiency_model, **values)` is a `compressor` or a `vacuum_pump`, with `isothermal` or `adiabatic` compression, and a `constant`, `vacuum_pump` or `polynomial` efficiency.
- **Outlets** ignore `y` and `temperature`. Gas that flows back in through an outlet has the composition and the temperature of the bed end. To stop the reverse flow through a valve outlet, give it `check_valve=True` (*New in 0.9*, refer to [Check valve](boundary-conditions.md#check-valve)). The run warns about backflow through an outlet that has no connection (`settings.warn_outlet_backflow`).
- **Valves:** `opening_start` (in (0, 1]) and `opening_ramp_time` [s] open a valve smoothly over the start of its step (*New in 0.9*). `law` is `"linear"` (gas decks, the default) or `"liquid_isa"` (liquid decks, *New in 0.19*).

`set_*` replaces the old content. When you set the streams of an end, the old streams of that end and their connections are removed. A new model kind starts from the defaults of that model. Objects that you keep in variables (a step, a layer, `sim.bed`) follow these changes. `sim.describe()` returns the structure: the kind of each model, the set-up of each step end, the connections and the KPI endpoints. `sim.check()` runs the deck checks and does not run the deck. It returns `(ok, message)`.

`skarstrom.to_script(sim)` writes the builder code for a deck, with each value explicit. Thus you can change a deck into a script and edit the script. `python/tests/test_build.py` makes sure that this round trip gives each example deck again, parameter for parameter. For five of the decks, it also makes sure that a run gives the same KPIs and series. The [example scripts](examples.md) build each bundled case in this way, written by hand with units and comments.

### Monolith and laminate layers

!!! note "New in 0.19"
    `layer.set_kind`, `layer.set_channel_shape`, the `kind=` and `channel_shape=` arguments of `sim.add_layer`, and the layer fields `channel_shape`, `cell_density`, `wall_thickness`, `sheet_thickness`, `gap`, `washcoat_thickness` and `entrance_effects`.

A layer is `packed` (particles), unless you set its kind to `monolith` (parallel channels) or `laminate` (parallel sheets). The structured geometry exists only after you set the kind. Thus set the kind first, and then the geometry. A structured layer uses laminar channel flow instead of the momentum model (refer to [Momentum balance](momentum-balance.md#structured-layers-laminar-flow-in-channels)). The switch sets the channel closures: Taylor–Aris dispersion, channel heat conduction, a constant wall coefficient and the film gas–solid heat transfer. To change them after the switch, use `set_dispersion` and the related methods.

```python
mono = sk.Simulation.new(title="Monolith")
mono.add_component("Methane")
mono.add_component("Nitrogen")
mono.add_adsorbent("Cordierite", solid_density=2500, heat_capacity=900, thermal_conductivity=2.5,
                   particle_void_fraction=0.3)
channels = mono.add_layer("Catalyst", composition={"Cordierite": 1.0}, kind="monolith", channel_shape="square",
                          length=0.15, cells=24, cell_density=390 * 1550 / u.m**2, wall_thickness=0.15 * u.mm,
                          washcoat_thickness=30 * u.um)
sheets = mono.add_layer("Sheets", composition={"Cordierite": 1.0}, length=0.1, cells=10)
sheets = sheets.set_kind("laminate", sheet_thickness=0.5 * u.mm, gap=0.4 * u.mm)
print(mono.describe()["layers"][0]["kind"], channels.cell_density, sheets.gap)
```

| Kind | Fields |
|---|---|
| `packed` | `bed_void_fraction`, `particle_diameter`, `particle_shape`, `momentum_model`, `film_correlation` |
| `monolith` | `channel_shape` (`square` or `circular`), `cell_density` [1/m²], `wall_thickness` [m], `washcoat_thickness` [m], `entrance_effects` |
| `laminate` | `sheet_thickness` [m], `gap` [m], `washcoat_thickness` [m], `entrance_effects` |

A switch keeps each value of the layer, including the fields that the new kind does not list. Thus a switch back to `packed` gives them back. `build_kinds()["layer"]` and `build_kinds()["channel_shape"]` list the kinds. `sim.describe()` gives the `kind` and the `channel_shape` of each layer. `to_script` writes a structured layer as a packed `add_layer(...)` with its packed-bed values, then `set_kind(...)` with the geometry. Thus the script gives the same deck.

### Pump-driven streams and buffer tanks

A `sk.PumpStream` is a stream whose flow comes from the shaft power of a pump. You do not set the flow. Examples are a vacuum pump on an outlet and a compressor on an inlet. The power is constant or a polynomial of the boundary pressure. `pump=` gives the compression and efficiency models:

```python
from skarstrom import ureg as u

evac = sim.steps["Evacuation"]
(vacuum,) = evac.bottom.set_streams("outlet", [
    sk.PumpStream("Vacuum pump", power=40 * u.W,
                  pump=sk.Pump(efficiency_model="vacuum_pump", eta_max=0.7, alpha=19.55, discharge_pressure=1 * u.bar)),
])
vacuum.power = 60 * u.W                                    # endpoint[N].power in paths
# power = a + b P + ... + f P^5 with P the boundary pressure [Pa]
sk.PumpStream("Compressor", power=sk.polynomial_power(a=20.0, b=1e-3), pump=sk.Pump(energy="adiabatic", efficiency=0.75))
```

*New in 0.28:* `setpoint=` (a pressure or a pressure profile) puts a control valve in front of the pump that holds the bed-end pressure at the setpoint. The pump runs at its full flow until the bed gets near the setpoint. `proportional_band=` [Pa] is the distance from the setpoint at which the valve is fully open (default 1 % of the setpoint, at least 100 Pa). Refer to [Pressure setpoint of a pump](boundary-conditions.md#pressure-setpoint-of-a-pump).

```python
sk.PumpStream("Vacuum pump", power=200 * u.W, setpoint=sk.exponential(10 * u.kPa, time=30),
              pump=sk.Pump(efficiency_model="vacuum_pump", discharge_pressure=1 * u.bar, speed=1.7e-3))
```

A **buffer tank** feeds an inlet with a percentage of the gas that a different endpoint produced in the last run of its step. The tank spreads this gas evenly over the step of the inlet, at the average temperature and composition of the source. It is a well-mixed surge tank between beds ([Light reflux and recycle](light-reflux-recycle.md#buffer-tank-averaging)). Until the source step runs one time, the inlet uses its own values.

```python
press = sim.steps["Pressurisation"].bottom
press.set_buffer_tank(sim.steps["Feed"].top, percentage=40 * u.percent)
press.buffer_tank.percentage, press.buffer_tank.source.name
press.set_buffer_tank(None)                                # remove it
```

### Experimental data

`sim.experimental_data` holds measured curves in the deck. Thus a case and its comparison data stay together:

```python
data = sim.experimental_data
data.load_csv("outlet_CO2.csv")                            # two columns; a header row gives the labels
data.add("T at 7 cm", time_s, temperature_K, "time [s]", "T [K]")
data.names(), data["T at 7 cm"].x, data["T at 7 cm"].y     # NumPy arrays
y = sim.series("mole_fraction", "CarbonDioxide", location="top", cycle=-1)
data["outlet_CO2"].compare(y.time, y.values)               # rmse, nrmse, max_abs_error, points
data.remove("T at 7 cm"); data.clear()
```

#### What a dataset measures

!!! note "New in 0.10"
    `sk.Observable`, the `observable`, `x_unit`, `y_unit`, `uncertainty` and `weight` of a dataset
    (arguments of `add` and `load_csv`, and writable properties), `uncertainty_column` of
    `load_csv`, `dataset.bind(...)`, `dataset.simulated(sim)`, `dataset.compare(sim)` and
    `data.compare(sim)`.

A dataset can record the simulated quantity that it measures: its *observable*. The deck stores it with
the points. Thus the comparison needs no other description:

```python
import skarstrom as sk

ward = sk.examples.Ward2022_Q100ccm.load()       # outlet CO2, outlet flow and a thermocouple, bound
ward["layer[1].cells"] = 20                      # a coarse grid for this example
ward.run()
outlet = ward.experimental_data[0]
outlet.observable                                # Observable('mole_fraction', component='CarbonDioxide', location='top')
t, y = outlet.simulated(ward)                    # the simulated counterpart, in the dataset's units
outlet.compare(ward)                             # rmse, nrmse, max_abs_error, points, weighted_sse
ward.experimental_data.compare(ward)             # every bound dataset, by name

# Bind a dataset: a thermocouple at z = 0.0715 m, recorded in minutes and degC
T = ward.experimental_data.add("T (degC)", [0, 10, 20, 50], [20.0, 33.1, 27.5, 20.2],
                               observable=sk.Observable("temperature", location=0.0715),
                               x_unit="min", y_unit="degC", uncertainty=[0.5] * 4)
T.compare(ward)["points"]
T.weight = 2.0                                   # written back to the deck
T.bind(sk.Observable("pressure", location="top"), y_unit="kPa")   # observable and units in one change
T.observable = None                              # unbind
```

| Field | Meaning |
|---|---|
| `Observable(variable, component="", location="top", cycle=-1, cycle_offset=0)` | `variable` is a bulk series name (`sk.bulk_variables()`), a component series name (`sk.component_variables()`, with `component`) or a per-cycle KPI (`sk.sensitivity.kpi_names()`, with the tracked `component`). The kind (`bulk`, `component`, `kpi`) is inferred from the name. The [reaction KPIs](reactions.md) `conversion`, `selectivity`, `reaction_yield`, `space_time_yield` and `peak_temperature` are KPI observables too, with the key reactant or a product as `component`; `space_time_yield` is in kg/(kg s) or kg/(m3 s) by the deck's basis, and a `y_unit` of the other basis is a `ValueError` at `compare` (*New in 0.19.*) |
| `location` | `"top"`, `"bottom"` or a position z [m] from the bottom of the column (a number or a length quantity) |
| `cycle` | The 0-based cycle of a time series; -1 is the last logged cycle. x is the time from the start of that cycle |
| `cycle_offset` | For a KPI, x is the cycle number and the solver's 0-based cycle is `x + cycle_offset` (-1 for 1-based data) |
| `x_unit` | A time unit (`s`, `ms`, `min`, `h`...; default `s`); `cycle` for a KPI |
| `y_unit` | Any unit of the observable's dimension (`K`, `degC`, `%`, `kPa`, `ccm`...); empty is the SI unit (`si_unit`) |
| `uncertainty` | A per-point standard deviation in `y_unit` (optional) |
| `weight` | The dataset's weight in a fit (default 1) |

The points stay as measured. A unit gives their unit, and the engine converts the simulation to
it. `compare(sim)` interpolates a time series at the measured times that the simulation covers (it
does not extrapolate). It matches a KPI by cycle. `nrmse` is the RMSE divided by the range of the
measured y. `weighted_sse` is `weight * sum((r / uncertainty)**2)` (uncertainty 1 when not given),
the least-squares term of the dataset. The engine examines a binding when you set it. An unknown
variable, a component that the deck does not have, or a unit of the wrong dimension raises a
`ValueError`. The bundled decks with data (Ward 2022, Streb 2021, Nguyen 2022 and the diluted-bed
example) are bound, with two exceptions: the Nguyen temperatures (the paper does not give the
thermocouple position) and the Nguyen curves of the feeds that the deck does not simulate.

In C++, the binding is `XYData::observable` (`adsim/solver/experimental_data.h`). `SimulatedSeries`
and `CompareWithSimulation` (`adsim/solver/parameterisation.h`) give the simulated counterpart and the
comparison. The structural edits `AddExperimentalData`, `SetExperimentalDataBinding` and
`RemoveExperimentalData` are in `adsim/objects/deck_edit.h`. The [deck view](deck-view.md) lists
each dataset with its points and binding.

The builder does not make cost data. Load a deck that has cost data, or add it in a front end.

## Results

After a run:

```python
sim.run()                  # the results below are those of the last run: run again after an edit
sim.cycles                 # logged cycles, e.g. [13] (settings.max_cycles_to_keep, default 1)
sim.kpis()                 # KPIRecord per tracked component per cycle (every cycle run)
sim.kpi_table()            # the same as a pandas DataFrame
sim.css_history()          # the deck's CSS check at every cycle: cycle, converged, error, tolerance, method,
                           # state_change, state_tolerance, balance_error, passing_cycles, required_cycles,
                           # distance_estimated, convergence_rate, distance, distance_ratio, distance_note,
                           # floquet_multiplier and the newton_* fields of a Newton-Krylov or Newton acceleration
y = sim.series("mole_fraction", "CarbonDioxide", location="top")   # NumPy arrays y.time, y.values
T = sim.series("temperature", z=0.25, cycle=-1)                     # at z = 0.25 m in the last logged cycle
prof = sim.profile("adsorbed_concentration", "CarbonDioxide", cycle=-1, step=0)
prof.z, prof.time, prof.values                                       # values has shape (len(time), len(z))
sim.positions, sim.face_positions                                    # cell centres, cell faces [m]
for s in sim.streams():                                              # every endpoint: step, name, endpoint_id, location
    f = sim.stream_series(s["step"], s["name"], "molar_flow_rate")
    f = sim.endpoint_series(s["endpoint_id"], "molar_flow_rate")    # the same, by ID
```

- **KPIs.** The engine calculates the KPIs for the components that the [KPI configuration](performance-metrics.md) of the deck tracks: purity, recovery, productivity (mass and volume), specific energy consumption and production rate. With the inputs `sim.kpi_settings.plant` set, it also calculates the [plant size](performance-metrics.md#plant-size) of the run: trains, vessels and bed volume (*New in 0.32.*). A KPI that is not defined (no product drawn) is `nan`. Their flow and energy integrals are the solver quadratures. The same KPIs from the trapezoid over the logged samples are the `trapezoid_*` fields and `kpi_table()` columns (*New in 0.9*, refer to [how the KPIs are integrated](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance)). `productivity_volume` is per m³ of packed bed, without the ghost cells.
- **Series** are one cycle long. They start at `t = 0` at the start of that cycle. `location` is `"top"`, `"bottom"` or `"position"` (implied by `z=`, in metres from the bottom of the column). `cycle=-1` is the last logged cycle.
- **Bed ends.** `"bottom"` ($z = 0$) and `"top"` ($z = L$) are the physical boundary values, not the value of a cell. For pressure, temperature and mole fraction, they are the logged values of the endpoint of the step at that end, the same numbers as `stream_series`. At an inlet, this is the value that the boundary sets (the feed composition, the feed temperature after a compressor, the set pressure). At an outlet, it is the value at the bed-end face. A closed end, and each other variable, gives the face value. For face variables (velocity, flow rates), this is the boundary face itself. Between a bed end and the centre of the end cell, `z=` interpolates between the two.
- **Positions.** The solver stores cell variables at the cell centres. It stores velocity, volumetric and molar flow rate and the approach to fluidisation at the cell faces. Each end of the column also has a ghost cell that only holds the boundary condition. For a cell variable, `profile(...).z` is `sim.positions` (cell centres, no ghost cells). For a face variable, it is `sim.face_positions` (from 0 to the column length, and `profile(...).faces` is `True`). Void regions are also cells. Thus positions start at the bottom of the bottom void.
- **Radius.** *New in 0.30.* In a [radial annulus bed](deck-file-format.md#radial-annulus-bed-shape-version-8), `profile(...).radius` is the radius [m] of each `z`. `sim.radii` and `sim.face_radii` are the radii of `sim.positions` and `sim.face_positions`. A void region has no radius (NaN). For every other bed shape, the three are `None`. `wall_temperature` has one value, the temperature of the outer shell: `series` gives it for each location, and `profile` gives NaN in the cells that have no wall.
- **Variable names.** `skarstrom.bulk_variables()` (pressure, temperature, velocity, ...) and `skarstrom.component_variables()` (mole_fraction, adsorbed_concentration, ...) list the names that `series` and `profile` accept. `stream_series` accepts `temperature`, `molar_flow_rate`, `compressor_power`, `pressure` (the bed-end face pressure, or the set value of a pressure boundary) and `heater_duty` (the heater of a buffer-tank inlet in W, 0 without one, *New in 0.29.*), `water_ppmv`, `dew_point` and `dew_point_atm` (the water content in ppmv and the dew or frost point in K at the line pressure and at 1 atm, NaN without water, *New in 0.31.*, refer to [Drying KPIs](performance-metrics.md#drying-kpis)), or `mole_fraction` and `molar_flow` with a component.
- **Mixed layers.** In a layer of more than one solid, `adsorbed_concentration` (and the other `skarstrom.per_adsorbent_variables()`) is the mass-weighted sum over the solids, per kg of solid. `adsorbent="13X"` (a name, a deck ID or `sim.adsorbents[...]`) gives the loading of one solid per kg of that solid, and 0 where the solid is absent. `sim.series_adsorbents()` lists the names. When the bed has a mixed layer, the log and `save_logs` also hold these series, as `"<component> Adsorbed Concentration (<adsorbent>)"`.
- **Reactions.** *New in 0.9.* `sim.series("reaction_rate", reaction="SMR")` and `sim.profile("reaction_rate", reaction="SMR", step=0)` give the rate of one reaction on its solid, eta r in mol/(kg of that solid s), and 0 where the solid is absent. `reaction=` takes the name or the ID of the reaction. Add `adsorbent=` when the reaction is on more than one solid. `sim.series_reactions()` lists the reactions, and `skarstrom.reaction_variables()` lists the names. The rate has no boundary value: `"top"` and `"bottom"` are the last and first packed cell. The totals of the reactions are `reaction_heat` (bulk, W/m³) and `reaction_source` (per component, mol/(m³ s)). `save_logs` and the `--csv` logs of the CLI write one CSV for each reaction and solid, `"<reaction> Rate (<solid>)"`. A reaction with an adsorbed species also logs `"<C> Reaction Loading Source (<solid>)"`. `sim.coverage(adsorbent, component, location="top", z=None, cycle=-1)` gives the coverage theta = q / q_ref of the adsorbed species of the solid (`time`, `values`, `reference_capacity`). *New in 0.19.*
- **Wall liquid film.** *New in 0.19.* With a component condensing on the wall (`sim.condensation.wall_film.enabled["Water"] = True`, see [Condensation on the wall](mass-balance.md#condensation-on-the-wall)), the bulk series `wall_liquid_film` is the film on the inner wall in mol per m² of wall. A deck without the film does not log it.
- **Liquid hold-up on the solid.** *New in 0.19.* Turn on the condensation of a component on the solid with `sim.condensation.holdup.enabled["Water"] = True`. Its other settings are `rate_multiplier`, `evaporation_holdup` and `max_holdup`, and its initial value is `sim.initial_conditions.liquid_holdup` (refer to [Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up)). The bulk series `liquid_holdup` is then the hold-up in mol per m³ of bed (0 in void cells). A deck without the hold-up does not log it. `sim.run_health().cycles` has `liquid_holdup_ratio` and `liquid_volume_fraction`, the measures of the [LIQUID_HOLDUP](run-health.md#liquid_holdup) warning.
- **Condensation after the column.** *New in 0.19.* `sim.outlet_condensation(step, stream, component="Water", pressure=None, temperature=298.15, cycle=-1)` flashes the gas that left the bed through one logged endpoint in a knock-out. The default knock-out is at the discharge pressure of its vacuum pump (else 1 atm) and at 25 °C. It gives the moles condensed and the gas that leaves the knock-out, and the dew point in the line and at the knock-out. `skarstrom.dew_point(component, partial_pressure)` gives a dew point. See [Condensation after the column](mass-balance.md#condensation-after-the-column-outlet-lines-and-knock-out).
- `sim.save_logs("out")` writes the full solver log as CSV files.

The solver keeps the last `settings.max_cycles_to_keep` cycles in memory (1 by default). The log always keeps the cycles that the CSS check reads. The series, profiles and stream series cover only those cycles. The solver records the KPIs and the CSS check at the end of each cycle. Thus `sim.kpis()`, `sim.kpi_table()` and `sim.css_history()` cover the full run (a few hundred bytes for each cycle: a 2000-cycle run adds much less than 1 MB).

## Optimisation

`skarstrom.optimisation` searches registry paths within bounds for the lowest cost. The cost comes from the KPIs of the last cycle of each candidate. The search is the derivative-free global optimiser of the engine (dlib MaxLIPO with a trust region, `adsim/solver/optimisation.h`):

```python
from skarstrom import optimisation as opt

result = opt.optimise(
    sim,
    {"step[Feed].time": (60, 150), "step[Evacuation].time": (100, 200)},   # path: (lower, upper)
    objectives=[opt.maximise("CarbonDioxide", "recovery")],                # opt.minimise(...), weight=
    constraints=[opt.at_least("CarbonDioxide", "purity", 0.9, penalty=10)],  # opt.at_most(...)
    evaluations=20,              # runs of the search (5 spread over the box first: init_samples)
    settings={"css.state_tolerance": 5e-6},   # applied to the deck before any run
)
result.x                         # the optimum: {path: value}
result.cost, result.kpis         # its cost and KPIs from a cold re-run
result.search_cost               # its cost as the warm-started search saw it
result.table()                   # every evaluation: values, cost, KPIs, warm, cycles_run, wall_time_s
result.apply(sim)                # set the optimum in sim (optimise never changes sim)
```

The search minimises the cost. The cost is the sum of these terms:

- `+weight × KPI` for each `minimise` term.
- `-weight × KPI` for each `maximise` term.
- `penalty × violation` for each constraint.

A term can also name a step with a [step-end pressure](performance-metrics.md#step-end-pressures), for example `opt.at_least("step[Evacuation]", "end_pressure_bottom", 1e4, penalty=1e-3)` (*New in 0.9*, the violation is in Pa). A candidate whose run fails, or whose KPI is not defined (no product), costs 10¹⁰. With `require_css=True`, a candidate that stops at the cycle limit also costs 10¹⁰. Ctrl-C stops the search.

**Warm starts.** Each candidate starts from the cyclic steady state of the nearest candidate evaluated before it, not from the initial conditions of the deck. The distance is Euclidean, in the variables scaled to [0, 1] by their bounds. The search uses the nearest candidate, not the previous one, because at the start the search moves across the full box. The start uses the usual warm-start path. Thus step-time and cell-count variables are correct. The search does not use a cached state that does not fit (a different structure). The candidate then runs cold, and the `note` of the evaluation gives the reason. After the search, the optimum runs again cold (`rerun_cold=True`), and the result reports that cold value. `warm_start=False` runs each candidate cold. [Cyclic Steady State](cyclic-steady-state.md#warm-started-optimisation-and-studies) gives the measured savings and the agreement with cold runs.

**Derived and log-scale variables.** *New in 0.20.*

- A global variable of the deck is a decision variable by its path, `variable[<name>]`.
- A key that is a bare name (`"feed_per_cycle"`) is a call-level variable. It is not in the deck. `assign={path: expression}` writes the dependent values from it for each candidate, for example `assign={"variable[t_feed]": "feed_per_cycle / feed_velocity"}`. The bounds apply to the call-level variable. `result.x` reports it, `result.assigned` gives the written values at the optimum, and `result.table()` has a column for each.
- `(lower, upper, "log")` or `opt.bounds(lower, upper, scale="log")` searches the logarithm of a value.

[Derived decision variables](parameterisation.md#derived-decision-variables) gives the procedure. `skarstrom optimise deck.json --var PATH:LO:HI[:log] --assign PATH=EXPR --maximise C.kpi --at-least C.kpi=TARGET[:PENALTY]` runs the same search from the command line.

**Seed points and the front.** *New in 0.20.*

- `seeds=[{path: value, ...}, ...]` gives points that run first, for example a published operating point or an earlier optimum. The search starts from them.
- `opt.pareto(sim, variables, objectives=[...two or more...], constraints=..., evaluations=30)` returns the trade-off, not one optimum: `.front` (the non-dominated feasible points with their values, objective KPIs and KPIs), `.front_table()`, `.table()` and `.apply(sim, i)`. It takes the same variables, assignments and warm starts. There, the constraints are a feasibility rule, and `rerun_cold` is off by default (one run for each front point).

Refer to [Multi-objective optimisation](parameterisation.md#multi-objective-optimisation). From the command line, use `skarstrom optimise ... --front` and `--seed-point VAR=VALUE[,VAR=VALUE]`.

**Lifetime objectives.** *New in 0.20.* When a lifetime KPI (`cost_per_kg_life`, `ncrc_life`, ..., the list is `opt.LIFETIME_KPIS`) is an objective or a constraint, each candidate is a lifetime run, cold at its start. The per-cycle terms then read the first epoch (the new sorbent). `result.lifetime` is the `LifetimeResult` of the optimum. `lifetime={"replacement": ..., "max_activity_change": ...}` sets the run options. `cost.adsorbent_replacement_years` and `lifetime.capacity_threshold` can be decision variables. Each evaluation is tens of CSS solves. Refer to [Lifetime objectives](parameterisation.md#lifetime-objectives).

**Operating limits and problem files.** *New in 0.21.* `limits=[opt.limit("fluidisation", 1.0, penalty=10), opt.limit("min_pressure", 1e4), opt.limit("pressure_drop", 1e4), opt.limit("healthy_css")]` holds each candidate to operating limits. Each evaluation reports its measures (`limits`), its run-health codes (`run_health`) and whether it is `feasible`. `opt.optimise_problem(sim, problem)` runs a full problem given as JSON (`opt.problem_manifest()` lists its fields), the form that the web workspace uses. Refer to [Operating limits and the optimisation problem](parameterisation.md#operating-limits-and-the-optimisation-problem). The command-line forms are `skarstrom optimise --limit KIND=TARGET[:PENALTY]` and `--problem FILE`.

For your own loop (SciPy, Optuna, a front end that proposes one candidate at a time), keep a `StateCache` and run each candidate through `run_warm`:

```python
cache = opt.StateCache([60, 100], [150, 200])     # the variables' bounds
cand = sim.copy(); cand.set("step[Feed].time", 90); cand.set("step[Evacuation].time", 150)
run, info = opt.run_warm(cand, cache, [90, 150])   # from the nearest cached state; caches this one
info["warm"], info["distance"], info["note"]
```

In C++, the same parts are `CycleStateCache` and `RunWithStateCache` (`adsim/solver/state_cache.h`), `OptimizeSimulation` (`adsim/solver/optimisation.h`) and its chunked form `OptimisationRun` (`adsim/solver/optimisation_driver.h`, *New in 0.21*).

## Calibration

!!! note "New in 0.12"
    `skarstrom.calibrate`, `Simulation.calibrate`, the `skarstrom.calibration` module and
    `skarstrom calibrate`.

To fit deck parameters to the measured data in the deck, call `sim.calibrate` (one deck) or
`skarstrom.calibrate` (more than one experiment, with shared parameters and parameters for each case).
Do not write your own optimiser loop. Each dataset must be bound to an observable
([What a dataset measures](#what-a-dataset-measures)). The guide
[Fitting parameters to measured data](parameterisation.md#fitting-parameters-to-measured-data) gives
the objective, the standard errors and the selection of the method.

<!-- no-run: an API summary; the guide's examples run -->
```python
from skarstrom import calibration as cal

result = sim.calibrate(["adsorbent[1].isotherm[CarbonDioxide].m2"])     # bounds from the registry
result = skarstrom.calibrate(
    [cal.Case(sim_a, ["outlet_CO2"], name="A"), (sim_b, ["outlet_CO2"], 1.0)],   # cases
    [cal.Parameter(path, lower, upper, scale="log", shared=False, start=None)],  # one value per case
    method="least_squares",       # or "global" (refine=True polishes with least squares)
    differences="forward",        # "central" for strongly correlated parameters
    threads=None, max_simulations=500, ftol=1e-6, xtol=1e-6,
    uncertainty="jacobian",       # "bootstrap": + bootstrap_samples=100, bootstrap_max_iterations=10,
                                  #   bootstrap_seed=1, interval_level=0.95 (New in 0.13)
    progress=None, cancel=None)   # progress(info) -> False stops; cal.CancelToken().cancel()
print(result.table())             # estimates, standard errors, fit per dataset, why it stopped
result.parameters                 # Estimate: name, path, case, value, std_error, start, lower, upper,
                                  # at_lower, at_upper, at_bound, relative_error, scale, unit
                                  # (bootstrap: bootstrap_std_error, interval, bootstrap_at_bound)
result.correlation                # NumPy matrix in the order of result.parameters
result.datasets                   # DatasetFit: rmse, nrmse, max_abs_error, points, skipped, x, measured,
                                  # simulated, residuals, weighted_residuals, series_x, series_y
result.objective, result.sigma2, result.objective_trace, result.simulations, result.iterations
result.wall_time_s, result.stop_reason, result.message, result.notes, result.ok, result.cancelled
result.apply(sim)                 # write the estimates into a deck; apply(i): case i's own deck
result.calibrated()               # new Simulation(s) with the estimates
result.plot()                     # data, start, calibrated and residuals (matplotlib)
result.to_json("fit.json"); cal.CalibrationResult.from_json("fit.json")
```

Bounds and starts are SI numbers, pint quantities, texts such as `"2 min"`, or numbers with
`unit=`. The runs occur in the threads of the engine, with the GIL released. Ctrl-C stops a fit and
raises `KeyboardInterrupt`. In C++, the calibration is in `adsim/solver/calibration.h`. Examine
`result.ok`, `result.stop_reason`, `result.notes` and the standard errors. A NaN standard error or a
correlation near ±1 means that the data do not fix the value.

## Isotherms

The isotherm functions use the isotherm code of the engine and the fitter of the [Isotherm Fitting](isotherm-fitting.md) tool:

```python
skarstrom.isotherm_kinds()                        # e.g. "single_site_langmuir_p", "sips", "toth", ...
skarstrom.isotherm_parameters("single_site_langmuir_p")   # ["m1", "b1", "q1"]
q = skarstrom.evaluate_isotherm("single_site_langmuir_p", {"m1": 4.0, "b1": 2e-9, "q1": 2.5e4},
                                pressure=p_pa, temperature=303.15)
fit = skarstrom.fit_isotherm("sips", p_pa, q_molkg, temperature=T_K)
fit["params"], fit["std_errors"], fit["r2"], fit["rmse"]
# IAST mixture loadings [mol/kg] from one pure isotherm per component:
q_mix = skarstrom.evaluate_iast(["toth", "dual_site_langmuir_p"],
                                [{"q_sat": 4.0, "b": 2e-5, "v": 0.6},
                                 {"m1": 2.0, "b1": 3e-9, "q1": 2.5e4, "m2": 1.5, "b2": 1e-10, "q2": 3e4}],
                                pressure=2e5, temperature=298.15, mole_fraction=[0.3, 0.7])
```

The isotherm functions take these extra arguments:

- The GAB water kinds (`gab`, `gab_young`) take `component="Ethanol"` (a CoolProp name, default water) in `evaluate_isotherm` and `fit_isotherm`, and `components=[...]` in `evaluate_iast`, for the saturation pressure of the vapour.
- The CO₂-with-water kinds (`toth_wadst`, `toth_humid`) take `water_loading=` [mol/kg], the adsorbed water loading, in `evaluate_isotherm` and `fit_isotherm`. The default is 0, which gives their dry isotherm. The dual-site Langmuir kinds with their water factors (`lambda1`, `lambda2`, `lambda3`, `gamma2`, *New in 0.12.*) also take it.
- The CO₂-with-humidity kind `toth_catso` takes `relative_humidity=` [-], the relative humidity of water in the gas as a fraction (*New in 0.19.*). The default 0 is dry gas.
- `fit_isotherm` accepts `fixed={...}` to hold parameters, and `initial={...}` and `bounds={...}` to replace the starting values and search bounds that it gets from the data.

All values are in SI base units (Pa, K, mol/kg, J/mol).

## Command line

<!-- no-run: command synopsis, not a command -->
```bash
skarstrom run deck.json [--cycles N] [--set PATH=VALUE ...] [--csv DIR] [--json] [--degradation] [--log low|medium|high] [-q]
skarstrom params deck.json [--all] [--search TEXT] [--json]
skarstrom sensitivity deck.json --input PATH=SPEC ... [--output C.kpi ...] [--method both] [--workers N]
skarstrom calibrate deck.json --param PATH[:LO:HI[:log][:per_case]] ... [--dataset NAME[:WEIGHT] ...]
          [--case OTHER.json ...] [--method least_squares|global] [--threads N] [--max-simulations N]
          [--bootstrap N [--seed S] [--level 0.95]] [--out calibrated.json] [--json result.json]
skarstrom optimise deck.json --var PATH[:LO:HI[:log]] ... [--maximise|--minimise C.kpi[:WEIGHT] ...]
          [--at-least|--at-most C.kpi=TARGET[:PENALTY] ...] [--assign PATH=EXPR ...]
          [--limit KIND=TARGET[:PENALTY] ...] [--front] [--problem FILE]          # alias: optimize
skarstrom lifetime deck.json [--replacement RULE] [--set PATH=VALUE ...] [--out life.json] [--json]
skarstrom examples [list] [--json]          # the bundled decks
skarstrom examples run NAME [run options]   # run a bundled deck
skarstrom examples path NAME                # where it is installed
skarstrom examples copy NAME [DEST]         # copy it to edit
```

`skarstrom run` prints the run status, the CSS result and the KPIs at the last cycle. The deck can be a file or the name of a bundled example (with or without `.json`). These options apply:

- `--set` takes the same paths and values as Python, with units. You can use it more than one time, for example `--set "step[Feed].time=2 min" --set "line[Feed].temperature=25 degC"`. An unknown path stops the command with the message "unknown parameter".
- `--cycles N` sets the cycle limit of the run.
- `--csv DIR` writes `kpis.csv` (each cycle), `css.csv`, `run.json` and the CSV logs of the solver.
- `--json` prints the summary as JSON: `deck`, `status`, `message`, `css_reached`, `css_cycle` (0-based, -1 without CSS), `cycles_run`, `wall_time_s`, `stats`, `kpis` (each tracked component in each cycle, `null` for undefined values), `css`, `step_end_pressures`, `warnings` (the operating limits of the last cycle, then the run-health messages), `healthy` and `run_health`. With `--degradation`, it also has `degradation`. It is the easiest way to drive the engine from a different program.
- `-q` stops the progress output on stderr. The run-health warnings still go to stderr.

```bash
skarstrom examples run "Ward2022_Q100ccm" --json -q | jq '.status, .css_reached'
```

The exit code is 0 when the run completes or reaches CSS, 1 when it fails and 130 when it is interrupted. The warnings do not change the status or the exit code.

`skarstrom params` lists the tunable parameters of a deck with their values, units, suggested bounds and aliases. `--all` adds solver settings, integers and text fields. `--search TEXT` keeps the entries whose path, alias or name contains the text. `--json` prints them as a list of objects.

`skarstrom optimise` runs the search of [Optimisation](#optimisation) from the command line. `skarstrom lifetime` advances the activity of the sorbent over the life of the plant ([Lifetime runs](degradation.md#lifetime-runs)).

`skarstrom sensitivity` screens uncertain inputs and puts error bars on the KPIs. Refer to [Sensitivity Analysis and Error Bars](sensitivity.md), which also describes the Python API (`skarstrom.sensitivity`).

`skarstrom calibrate` fits deck parameters to the datasets in the deck (*New in 0.12*, refer to
[Calibration](#calibration)). The options:

- `--param`: a registry path with optional bounds (SI numbers or quantities such as `2 min`. Without
  them, the suggested bounds), `:log` to search its logarithm and `:per_case` for one value for each deck.
- `--dataset`: the datasets to fit in each deck (default: each bound dataset), with an optional weight.
- `--case`: a different experiment that the command fits at the same time. The shared parameters take
  one value for all decks.
- `--out`: writes the calibrated deck (`FILE_<i>.json` for each deck with `--case`). `--json` writes the full result.
- `--bootstrap N`: adds N residual-bootstrap refits and prints their standard errors and percentile
  intervals (`--seed`, default 1, `--level`, default 0.95, *New in 0.13*).
- `--method global`, `--refine`, `--differences central`, `--set`, `--cycles` and `-q` are also accepted.

The command prints the estimates with their standard errors and the fit of each dataset. The exit code
is 1 when the fit fails (a problem that is not valid, or a failed run at the start) or is cancelled:

```bash
skarstrom examples copy Illustrative_Diluted_Bed .
skarstrom calibrate Illustrative_Diluted_Bed.json --set "layer[1].cells=12" \
    --param "adsorbent[1].isotherm[CarbonDioxide].m2:4:8" --max-simulations 10 -q
```

## Bundled data

```python
skarstrom.examples.Perez2019_A.path        # the example decks (see Example decks above)
lib = skarstrom.adsorbent_library()        # data/adsorbents/library.json as a dict
lib["materials"]["zeolite-13x"]["recommended"]   # each material's recommended entry key
skarstrom.adsorbent_path("zeolite-13x")    # a material id, or an entry key
```

The decks are the decks of `examples/decks/` in the repository. The library is `data/adsorbents/` ([Adsorbent Library](adsorbent-library.md)).

## Examples and notebooks

[Examples](examples.md) lists the runnable scripts in `examples/`. Each script runs its decks, prints KPIs or the CSS status, and compares the results with the published or digitised data. The repository also has five executed notebooks in `examples/notebooks/`:

- `parametric_study.ipynb` sweeps the feed-step time of a CO₂ VSA cycle and plots purity and recovery.
- `sensitivity_analysis.ipynb` screens uncertain inputs of a CO₂ VSA cycle and puts error bars on its KPIs with `skarstrom.sensitivity` ([Sensitivity Analysis and Error Bars](sensitivity.md)).
- `isotherm_fit.ipynb` fits single-temperature and temperature-dependent isotherm models with the fitter of the engine.
- `case_study_vsa.ipynb` runs the [VSA case study](case-study-vsa.md).
- `calibrate_ward_2022.ipynb` fits the Ward 2022 decks with `skarstrom.calibrate`.

## Licence

Skarstrom is open source under the Apache License 2.0. The wheels contain the engine and its third-party dependencies. The wheel installs `LICENSE`, `NOTICE` and `THIRD_PARTY_NOTICES.md` in `skarstrom/licenses/`.
