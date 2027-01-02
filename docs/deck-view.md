# Deck View and Manifests

This page defines the JSON that the engine gives to a front end: the deck view (the structure of a deck with its editable values), the boundary-profile samples and the manifests (the fixed lists that the engine defines). Read [Python and the Command Line](python.md#parameter-paths) first for the parameter paths that each value uses.

A front end (a web workspace, a notebook, a script that shows a form) must have two things from the engine:

1. the structure of the deck, with its editable values.
2. the fixed lists that the engine defines (KPIs, units, warnings, example decks, components).

The engine gives the two as JSON. Thus a front end does not need its own copy of either.

## The deck view

```python
import skarstrom as sk

sim = sk.examples.Perez2019_A.load()
view = sim.deck_view()          # dict
schema = sk.deck_view_schema()  # JSON Schema (draft 4) of the view
```

In C++, the same calls are `adsim::DeckView(UserData&)` and `adsim::DeckViewSchema()` (`adsim/objects/deck_view.h`, implemented in `core/src/objects/deck_view.cpp`). The two calls return JSON text.

The root of the view has these fields:

| Field | Contents |
|---|---|
| `view_version` | The version of the shape of the view (now 2). Refer to [View version](#view-version). |
| `engine_version` | The engine version (`adsim::kVersionString`). |
| `info`, `settings`, `css`, `energy_balance` | The registry values of these sections (`info.*`, `settings.*`, `css.*`, `energy_balance.*`). |
| `components` | Each component: name, formula, molar mass. |
| `fluid`, `initial_conditions`, `condensation` | The registry values under `fluid.`, `initial.` and `condensation.`. |
| `adsorbents` | Each adsorbent: `id`, `name`, `mixing_rule`, `reactions`, `values`, and `components` (the isotherm kind and the rate-model kinds of each component; refer to [Kinetics entries](#kinetics-entries)). |
| `layers` | Each layer: kind, transport models, composition, `values` and `derived` (refer to [Layers](#layers)). |
| `bed` | The bed and its wall. `derived` lists the volume and the adsorbent mass of the packed bed (refer to [Bed](#bed)). |
| `cycle` | `step_time_mode` and the `cycle.*` values. |
| `steps` | Each step: `id`, `index`, `name`, `time_mode`, the `bottom` and `top` ends (with their streams, profiles, pumps and buffer tanks), `energy_sources`, `heating_medium` and `values`. |
| `lines` | The [lines](boundary-conditions.md#lines-named-sources-and-sinks) (named sources and sinks) of the cycle: `id`, `name`, `kind` (`source` or `sink`), `endpoints` (the ids of its endpoints) and `values` (`line[ID].*`). A stream or a pressure end gives its line as `line` (`null`: none). A pressure end also gives its `name`. *New in 0.29.* |
| `connections` | The connections between endpoints. |
| `kpis` | The KPI configuration. The entry of each component also lists its `kpi[C].tracked` value. |
| `reaction_kpi` | The reaction KPI configuration: `key_reactant`, `products`, `basis` and the `kpi.reaction.*` values. |
| `kpi_settings` | `kpi.breakthrough_fraction` (*New in 0.19.*) and the [plant size](performance-metrics.md#plant-size) inputs `kpi.plant.*` (*New in 0.32.*). |
| `variables` | The user variables. |
| `cost` | The cost estimate (`cost.*`). |
| `lifetime` | The [lifetime-run](degradation.md#lifetime-runs) settings (`lifetime.*`). *New in 0.20.* |
| `emissions` | The [emission factors](performance-metrics.md#emissions-and-net-co2-removal) (`emissions.*`). *New in 0.20.* |
| `sensitivity` | The stored study (refer to [The sensitivity study](#the-sensitivity-study)). |
| `experimental_data` | The measured datasets (refer to [Experimental datasets](#experimental-datasets)). |
| `other` | The registry entries that no other node claims. |

Each node has its stable id (step, endpoint, layer, adsorbent and reaction id). The view gives model kinds by the kind names of the builder (`skarstrom.build_kinds()`).

### Values

The `values` list of each node holds the editable values that belong to that node. Each value is an entry of the [parameter registry](python.md#parameter-paths). The view copies its fields from the registry:

| Field | Meaning |
|---|---|
| `path` | Stable, id-based registry path (`endpoint[5].temperature`) |
| `alias` | The same address with display names (`step[Feed].bottom[Feed inlet].temperature`) |
| `key` | The path relative to its node (`temperature`, `pump.efficiency`) |
| `label`, `category`, `subcategory` | Display names |
| `symbol` | The LaTeX symbol (no `$`) of a model-kind parameter, as the symbol table of its kind in these docs gives it (`q_{sat}`, `\Delta H_0`). `""` when the docs give none. *New in 0.19* |
| `kind` | `real`, `expression`, `integer`, `boolean` or `string` |
| `value` | Number in SI units (boolean or string for those kinds; `null` when not finite) |
| `text` | The text form: the expression for an expression entry |
| `formula` | True when an expression entry is a formula of user variables |
| `unit`, `unit_checked` | SI unit symbol (`-` dimensionless); whether the engine converts values given with a unit |
| `unit_category` | The category key of the unit in the unit manifest (`heat_transfer_coefficient`, `inverse_pressure`, ...; `custom` when no category describes it; `""` without a unit). *New in 0.19* |
| `unit_display` | The display form of the unit (`W/(m²·K)`). *New in 0.19* |
| `tunable`, `lower`, `upper` | For optimisers and studies |
| `choices`, `choice` | For an enumerated value: each `{name, label, index}`, and the current name. `label` is the display label (*New in 0.19*): the descriptor label of a model kind (`Ergun`), the label of a layer choice (`Wakao-Funazkri`), a fixed label (`Local thermal equilibrium (LTE)`), else the name with spaces for underscores |
| `group` | Layer values only: the panel group, `geometry`, `composition` (the mass fractions), `momentum`, `film`, `dispersion`, `heat_dispersion`, `internal_heat_transfer` or `external_heat_transfer`. A closure parameter takes the family of the current kind of that closure of the layer. *New in 0.19* |

Each node claims the registry entries under its path prefix (`endpoint[5].pump.` for a pump, `endpoint[5].` for the rest of the stream). Thus each registry entry occurs exactly one time. The view lists an entry that no node claims under `other`, so that the view never hides a newer registry family.

The view is read-only. To change a value, use its path (`sim.set(path, value)`, `Parameter::SetValue` or `SetText` in C++). To change the structure, use the [builder](python.md#building-a-simulation-in-python) or `sim.edit`. Then get a new view. For each example deck, the test suite makes sure that the view agrees with the schema. It also makes sure that the deck does not change when you set each value back by its path.

### Experimental datasets

!!! note "New in 0.10"
    The root field `experimental_data`.

`experimental_data` lists the datasets of the deck, in deck order. Each dataset has these fields:

- `index`: the position that the edits use.
- `name`, `x_label`, `y_label`.
- the points `x` and `y` as measured.
- `observable`: what the dataset measures (refer to [What a dataset measures](python.md#what-a-dataset-measures)).

| `observable` field | Meaning |
|---|---|
| `kind` | `none` (not bound), `bulk`, `component` or `kpi` |
| `variable`, `component` | The series name or KPI name, and the component for a component variable or a KPI |
| `location`, `z` | `top`, `bottom` or `position` (with `z` [m] from the bottom) |
| `cycle` | The 0-based cycle of a time series (-1: the last logged cycle) |
| `cycle_offset` | For a KPI: solver cycle = x + `cycle_offset` |
| `x_axis`, `x_unit`, `x_scale` | `time` (in `x_unit`, `x_scale` seconds for each unit) or `cycle` |
| `y_unit`, `si_unit` | The unit of y (empty: `si_unit`), and the SI unit of the observable |
| `uncertainty`, `weight` | The standard deviation of each point in `y_unit` (`null` when there is none), and the weight of the dataset |

The datasets are not registry values. To change them, use one of these:

- the `sim.edit` operations `add_experimental_data`, `set_experimental_data_binding` and `remove_experimental_data`.
- in C++, `AddExperimentalData`, `SetExperimentalDataBinding` and `RemoveExperimentalData` in `adsim/objects/deck_edit.h`.
- `sim.experimental_data` in Python.

### The sensitivity study

!!! note "New in 0.19"
    The fields `inputs`, `outputs` and `settings` of `sensitivity`.

`sensitivity` holds the stored [sensitivity study](sensitivity.md) of the deck. Its `values` are the registry settings of the study (`sensitivity.*`: seed, trajectories, runs and the others). The lists of the study are not registry values. The view gives them as the deck stores them:

| Field | Meaning |
|---|---|
| `inputs` | Each input: `path` (registry path), `distribution` (`uniform`, `triangular` or `normal`) and its numbers `lower`, `upper`, `mode`, `mean`, `sd` (`null` when the distribution does not use one; the `lower` and `upper` of a normal input are an optional truncation) |
| `outputs` | `Component.kpi` names. Empty means the default outputs of the deck when the study runs |
| `settings` | `{path, text}`: the registry text values that the study sets on each run before its sample values |

Change the lists as a whole. In Python, save a study into the deck with `sensitivity.Study.save_to(sim)`. In C++, assign `UserData::sensitivity_study`. Then get a new view.

### View version

`view_version` changes when the shape of the view changes incompatibly. Version 2 changed the `type` of a stream to its tag in the `stream` kind list (`flow`, `valve`, `pump`), the tag that `set_stream_kind` takes. Version 1 said `stream` for a set-flow stream.

### Stream connections

The `connection` of a stream is `null` when the stream is not connected. Otherwise it has these fields:

| Field | Meaning |
|---|---|
| `pair` | The pair id of the connection |
| `partner_endpoint` | The endpoint id of the other end (0 when none is found) |
| `flow_role` | For [two connected set-flow streams](connecting-beds.md#two-set-flow-streams): `sets` for the stream that uses its own flow in each cycle, `replays` for the stream that replays it. The own flow of a stream that replays is only the first-cycle assumption. `null` when one end or the two ends are not set-flow streams (a valve stream, a pump stream or a pressure boundary). *New in 0.29* |
| `values` | The registry values under `endpoint[N].connection.` |

The view calculates `flow_role` from the deck with the rule that the solver uses (`FlowRoleInConnection`, `adsim/boundary_conditions/boundary_stream.h`). Thus it is correct immediately after a load or an edit, and a run is not necessary.

### Layers

Each layer has these fields:

- `kind` (`packed`, `monolith`, `laminate`).
- `channel_shape` (the shape of a monolith, else `null`).
- `particle_shape` (`sphere` or `cylinder` for a packed layer, `null` for a structured layer, refer to [Kinetic Models](kinetic-models.md#particle-shape)).
- `momentum`, `film_correlation` and the transport model kinds (`dispersion`, `heat_dispersion`, `internal_heat_transfer`, `external_heat_transfer`).
- `composition`, `values` and `derived`.

!!! note "New in 0.9"
    The layer field `particle_shape` and its registry entry `layer[L].particle_shape`.

`derived` lists the geometry that the inputs of a layer give. The engine calculates it with the code that the solver uses (`LayerGeometrySummary`). These entries are read-only: they are not registry entries, and nothing sets them. Each entry has `key`, `label`, `unit` (SI) and `value` (`null` when the geometry gives no value). A packed layer has the first four keys (*New in 0.19*. Before 0.19, its list was empty).

| Key | Meaning | Unit |
|---|---|---|
| `open_frontal_area` | Open (gas) fraction of the cross-section; the bed void fraction of a packed layer | - |
| `hydraulic_diameter` | Hydraulic diameter of a channel; $4\epsilon_b/a_v$ for a packed layer | m |
| `specific_surface` | Channel wall area per bed volume; the particle surface per bed volume $a_v$ for a packed layer | 1/m |
| `diffusion_length` | Washcoat thickness, else half the wall or sheet; $d_p/2$ for a packed layer | m |
| `channel_count` | Channels across the column (monolith only; absent for a laminate) | - |
| `washcoat_fraction` | Washcoat share of the solid cross-section | - |

| Symbol | Meaning | Unit |
|---|---|---|
| $\epsilon_b$ | Bed void fraction (`layer[L].bed_void_fraction`) | - |
| $a_v$ | Particle surface per bed volume | 1/m |
| $d_p$ | Particle diameter (`layer[L].particle_diameter`) | m |

The `values` of a structured layer still have `particle_diameter`. No closure that a structured layer accepts reads it. But the registry keeps the path for sweeps and for a switch back to packed, and the view lists each registry entry.

!!! note "New in 0.13"
    The layer field `derived`.

### Bed

`shape` is the kind of the bed shape (`cylinder`, `square`, `rectangle`, `tapered`, `radial_annulus`). `values` holds the dimensions of this shape.

!!! note "New in 0.30"
    The shapes `tapered` and `radial_annulus`, and the bed field `derived`.

`derived` lists read-only values, with the same fields as the `derived` list of a layer. The engine calculates them from the volumes of the cells that the solver uses. `value` is `null` for a deck without a layer.

| Key | Meaning | Unit |
|---|---|---|
| `bed_volume` | Volume of the packed bed; void regions are not included | m³ |
| `adsorbent_mass` | Mass of all the solids in the layers | kg |
| `outer_radius` | Outer radius of the packing: `bed.inner_radius` plus the sum of the layer lengths. Only for the shape `radial_annulus` | m |

### Parameter symbols

!!! note "New in 0.19"
    `symbol` on deck-view values, model-kind parameters and `sim.parameters()`.

The symbols come only from the symbol tables of these docs: the isotherm sections of [Isotherms](isotherms.md), the closure sections of [Transport Correlations](transport-correlations.md) and the valve laws of [Boundary Conditions](boundary-conditions.md). `scripts/docs/gen_parameter_symbols.py` reads the tables and writes `core/src/objects/parameter_symbols.inc`. A test makes sure that each symbol occurs in the doc that it comes from. The engine does not make its own notation. A parameter whose kind has no symbol table (the rate coefficients, most closures, profiles, flows and pumps) has `symbol` `""`. To add symbols, add the table to the docs and run the script (`--report` lists the coverage of each kind).

### Kinetics entries

Each component of an adsorbent has `rate_model` and `rate_coefficient`. The coefficient is the [resistance model](kinetic-models.md#mass-transfer-coefficient), so `rate_coefficient` is `series_resistance` for each deck. These fields describe it:

| Field | Meaning |
|---|---|
| `resistances` | The switch of each resistance: `{film, macropore, molecular, knudsen, micropore, lumped}` (booleans; *New in 0.12:* `molecular`) |
| `capacity_factor_mode` | `slope` or `secant` |
| `preset` | The [preset](kinetic-models.md#presets) that the switches, the mode and the values match (a former kind: `constant`, `haynes`, ...), or `custom`. The engine calculates it each time. The deck does not store it |
| `equation` | The LaTeX of the coefficient. If the adsorbent is in a packed layer, the packed form (sphere, or cylinder when the first packed layer that holds the adsorbent has cylinders). Else the slab form |
| `equation_slab` | The slab form, if the adsorbent is in a packed layer and in a structured layer; else `null` |
| `slow_resistances`, `slow_capacity_factor_mode`, `slow_preset`, `slow_equation`, `slow_equation_slab` | The same for the slow site of a dual-rate model; `null` without a slow site |

All of them are `null` for a component without a rate model. The registry values of the switches and the mode (`kinetics[C].resistances.<tag>`, `kinetics[C].capacity_factor_mode`) are in the `values` of the component.

!!! note "New in 0.9"
    The kinetics fields above, and `rate_coefficient` = `series_resistance` (in 0.8 it was the tag of
    the preset that the switches matched). `model_kinds()["rate_coefficient"]` gives the descriptor
    from which a front end builds its resistance checkboxes, parameters and preset shortcuts.

## Boundary-profile samples

!!! note "New in 0.19"
    `sim.profile_samples(...)` and `SampleProfile` (`adsim/objects/profile_samples.h`).

A front end that draws the time profile that a user edits can get the samples from the engine. It does not need a copy of the profile shapes. `sim.profile_samples(endpoint, target, n)` evaluates the profile of one endpoint value over its step. It uses the profile code of the engine on a copy of the profile, so the deck does not change:

```python
sim = sk.examples.Ferre2026_NaYF.load()
s = sim.profile_samples(3, "pressure", n=5, start_pressure=5e5)
print(s["kind"], s["unit"], s["step_time"], s["start_from_bed"])
print(s["time"], s["value"])
```

`target` is one of:

- `pressure`: a pressure boundary, or the back pressure of a valve stream.
- `flow`: a set-flow stream, in the unit of its flow kind.
- `temperature`: the inlet temperature.

The result has `kind` (the profile kind tag), `unit` (SI), `step_time`, `start_value`, `start_from_bed`, and `n` equally spaced `time` and `value` samples from the step start to the step end.

A run starts a pressure ramp from the bed-end pressure at the start of the step. Only a run knows this pressure. Give it as `start_pressure` [Pa], for example the end pressure of the step before. Without it, the samples start from the initial pressure of the deck. `start_from_bed` is true in the two cases. A flow ramp or an inlet-temperature ramp starts from its own start value, as in a run. A constant gives `n` equal samples. These inputs raise a `ValueError` (in C++, `ok` is false and `message` gives the reason):

- an unknown endpoint.
- a target that the endpoint does not have.
- `n` outside 2 to 10000.

## Manifests

| Python | C++ (`adsim/objects/manifests.h`) | Contents |
|---|---|---|
| `sk.kpi_manifest()` | `KpiManifest()`, `KpiDefinitions()` | Each KPI that the engine reports, in report order: `key` (the `KPIRecord` field), `label`, `short_label`, SI `unit`, `family` (`purity`, `recovery`, `productivity`, `energy`, `thermal`, `reaction`, `liquid`, `balance`, `cost`, `emissions`), `description`, `display`, `per_step`, `diagnostic`, `reaction`, `lifetime` and `better`. The reported KPIs come first, then the diagnostics (`diagnostic: true`: the `trapezoid_*` values and the `mass_balance_error` fractions, [mol/mol]), which a front end can show in a separate section. `reaction: true` marks a reaction KPI, which only the records of the key reactant and the products have. `lifetime: true` marks a lifetime KPI (a key of `LifetimeResult::kpis`, defined only after a lifetime run, not a `KPIRecord` field). `better`: the better direction, `higher` (purity, recovery, productivity, yield), `lower` (energy per product, carbon use rate, peak temperature) or `none` (positions, times, balance terms); a `trapezoid_*` diagnostic has the direction of its KPI. *New in 0.19:* `better` |
| `sk.unit_manifest()` | `UnitManifest()`, `UnitCategoryKeys()` | `categories` (`key`, `name`, `si_unit`, with suggested display units), the symbol `overrides` of the parser and the `syntax` notes. Each unit has `symbol` (the text that the parser reads), `display` (the same unit for display: `m³/s`, `W/(m²·K)`, `°C`, `µm`; `sk.unit_display(text)`, `UnitDisplay(text)`), `category`, `dimension`, `factor` and `offset`. Each category has `si_display` and `variable_category`: true for the user-variable categories, false for the categories of parameter and KPI units that a user variable cannot take (`inverse_pressure` 1/Pa, `henry_coefficient` mol/(kg·Pa), `molar_volume` m³/mol, `ldf2_rate_constant` kg/(mol·s), `molar_heat_capacity` J/(mol·K), `power` W, `productivity_mass` kg/(kg·s), `productivity_volume` kg/(m³·s); and for registry values `inverse_temperature` 1/K, `inverse_length` 1/m, `inverse_area` 1/m², `surface_concentration` mol/m², `adsorption_rate` mol/(kg·s); `specific_cost` 1/kg, cost per mass in the deck's currency, of the lifetime cost and the net CO2 removal cost KPIs; `emission_factor` kg/J, emissions per energy, of the emission factors `emissions.electricity`, `heat` and `cooling`, which the registry stores in kg/kWh). `check_unit` puts a unit of their dimension in them. *New in 0.19:* `display`, `si_display`, `variable_category` and the categories with `variable_category` false. *New in 0.20:* `specific_cost` and `emission_factor` |
| `sk.check_unit(text, category)` | `CheckUnit(text, category)` | `{ok, category, dimension, factor, offset, message}` from the unit parser of the engine |
| `sk.warning_manifest()` | `WarningManifest()`, `WarningDefinitions()` | Advisory warnings: `key`, `label`, `phase` (`start` of a run or `end`), `setting` (the registry path of its switch, or `null` for a deck warning that has no switch), `default_on`, `code` (the [run-health](run-health.md) code, or `null`), `message` template |
| `sk.example_manifest()` | `ExampleDeckManifest(manifest, decks_dir)` | Example decks: `file`, `name`, `title`, `family` (display label, "Perez (2019)"), `family_key` ("Perez2019"), `application` ("CO2 capture", the label to group by; *New in 0.30*), `hidden`, `variant_of` (the name of the deck that this one repeats with other operating conditions, or `""`; *New in 0.30*), `summary`, `description` |
| `sk.model_kinds()` | `ModelKindManifest()` | Each model kind by family: `tag`, `label`, `legacy` (a kind kept for old decks and as a preset tag, not offered), `parameters` (`name`, `unit`, `default`, `lower`, `upper`, `tunable`, `label`, `symbol`; *New in 0.19:* `symbol`, the LaTeX symbol of the parameter from the docs or `""`). The rate-coefficient kind `series_resistance` also has `resistances` (`tag`, `label`, `parent`, `scaled_by_capacity`, `parameters`, LaTeX `fragments` for each shape: `sphere`, `cylinder`, `slab`; `source`), `capacity_modes` (`tag`, `label`, `latex`) and `presets` (`tag`, `on`, `capacity_mode`, `values`). The entry `particle_shape` lists the packed particle shapes in the same form. *New in 0.9.* The kinds of the layer closure families (`dispersion`, `heat_dispersion`, `internal_heat_transfer`, `external_heat_transfer`) also have `layer_kinds`: the layer kinds (`packed`, `monolith`, `laminate`) on which the deck checks accept the kind. *New in 0.13:* `layer_kinds`. The `momentum` kinds have `layer_kinds` `["packed"]`: a structured layer does not use its momentum kind (laminar channel flow), and the deck checks accept any. The entry `film_correlation` lists the packed film correlations (`layer[L].film_correlation`) in the same form, with labels and `layer_kinds` `["packed"]`: a structured layer uses its channel film coefficients. *New in 0.19:* `layer_kinds` on `momentum`, and `film_correlation`. The entry `isotherm` lists the isotherm kinds in the same form, each also with `competitive` (a mixture form), `water_coupled`, `fittable` (the isotherm fitter offers it), `iast` (IAST can mix it) and `paired` (the tag of its competitive or pure-component pair, or null). *New in 0.19:* `isotherm` in the C++ manifest (the Python list had it already; it now also has `legacy`) |
| `sk.component_manifest()` | `ComponentManifest()`, `DescribeComponent(name)` | `{cp_reference, components}`. `cp_reference` names the table that the Cp polynomials come from. Each component has `name` (CoolProp), `formula`, `molar_mass` [kg/mol], `cas`, `properties_source`, `aliases`, `ideal_gas_heat_capacity`, `heat_capacity_held` (always false; kept for one release), `cp_species` and `cp_source` (the source of the Cp polynomial) |
| `skarstrom.optimisation.problem_manifest()` | `OptimisationProblemManifest()` | The fields of an optimisation problem (`ParseOptimisationProblem`, `adsim/solver/optimisation_driver.h`): `sections` (`variables`, `objectives`, `constraints`, `limits`, `options`, each with its `fields`: `key`, `type`, `required`, `default`, `choices`, `unit`, `description`), the `metrics` that a term can name (`key`, `label`, `unit`, `kind`: cycle, lifetime or step, `co2_only`), the operating `limits` (`key`, `sense`, `unit`, `relative`), the `methods` and the `row_fields` of a progress row. Refer to [Operating limits and the optimisation problem](parameterisation.md#operating-limits-and-the-optimisation-problem). *New in 0.21.* |

The `unit` of the deck view is the spelling of the registry (`W/m2-K`). Its `unit_category` names the manifest category, whose `si_unit` (`W/(m2-K)`) is the same unit in the spelling of the manifest. Use the category to offer conversions. Use its `si_display`, or the `unit_display` of the value, to show the unit.

Units: the parser accepts each LLNL-units symbol with an SI prefix, combined as [Global Variables and Units](global-variables.md) describes. Thus the manifest lists suggested units for each category, not each accepted unit. Their factor and offset come from the parser. To validate a unit that a user typed, use `check_unit`, not a list.

Example decks: `examples/example_decks.json` gives the family label and key, the application, the hidden flag, the main deck of a variant and the summary of each deck. The titles and descriptions come from the decks. The manifest must list each deck in `examples/decks/`. The test suite makes sure of this.

A variant (`variant_of`) has the same components, adsorbent, column and cycle as its main deck. Only the operating conditions or the coefficients fitted to that run are different. For a list of distinct examples, show only the decks without `variant_of`, and continue to open a variant by its name. A main deck is not hidden, is not a variant itself, and has the same application as its variants.

`sk.bulk_variables()` and the related functions list the series and profiles of the results. `sk.build_kinds()` lists the model kinds.
