# Deck File Format

!!! note "Changed in 0.25"
    Every save writes the plain JSON layout below. Version 1 is import only: the engine reads it
    and writes it no more.

!!! note "Changed in 0.28"
    Every save writes version 3. It has the layout of version 2. Only the default of a left-out
    `settings.advection_scheme` differs: `weno_scaled` in version 3, `weno` in version 2.

!!! note "Changed in 0.29"
    Version 4 adds the [lines of the cycle](#lines-version-4) and the name of
    a pressure boundary to the layout of version 3.

    Version 5 adds the
    [heater of a buffer-tank inlet](#heater-of-a-buffer-tank-inlet-version-5) to version 4.

!!! note "Changed in 0.30"
    Version 6 is version 5 without the capacity-factor modes `none` and
    `fixed`.

    Version 7 adds the [tapered bed shape](#tapered-bed-shape-version-7) to version 6.

    Every save writes version 8. It adds the
    [radial annulus bed shape](#radial-annulus-bed-shape-version-8) to version 7.

On this page, *version 2* is also the name of the layout that versions 2 to 8 share, as in
`adsim::SaveDeckV2` and `adsim::ReadDeckFileV2`.

A deck file is the JSON text of one simulation: components, adsorbents, the column and its layers,
the cycle, solver settings, the KPI configuration, user variables, measured data and the optional
cost, emission, lifetime and sensitivity sections.

| Version | Written by | Read by |
|---|---|---|
| 7 | every save of 0.30 and later (below) | 0.30 and later |
| 6 | development versions of 0.30 only | 0.30 and later |
| 5 | every save of 0.29 | 0.29 and later (from 0.30 through a [migration](#format-versions-and-migrations)) |
| 4 | development versions of 0.29 only | 0.29 and later |
| 3 | every save of 0.28 | 0.28 and later |
| 2 | every save of 0.25 to 0.27 | 0.24 and later (from 0.28 through a [migration](#format-versions-and-migrations)) |
| 1 | engines before 0.25 | every engine (import only from 0.25) |

## Saving a deck

!!! note "New in 0.25"
    `adsim::SaveDeck` (`adsim/objects/deck_io.h`). `adsim::SaveDeckV2` is its former name and stays
    as an alias.

Every save writes the current version, 6 (`adsim::SaveDeck`):

| Entry point | Writes |
|---|---|
| `adsim::SaveDeck(data)` | the version 8 text |
| `adsim::SaveToString(data, out)` | the same text into `out` |
| `adsim::SaveToJson(data, path)` | the same text to a file; throws `std::runtime_error` when the file cannot be written |
| `Simulation::SaveText()`, `Simulation::ToJson()` | the same text |
| `Simulation::Save(path)` | the same text to a file |
| Python `sim.save(path)`, `sim.to_json()` | the same text (no change of the Python API) |
| CLI options that write a deck (`skarstrom calibrate ... --out FILE`, the optimiser's `--out`) | the same text |

- **A save does not modify the deck.** It only assigns missing step and endpoint ids
  (`Cycle::EnsureIds`), as the registry does.
- **Two saves of one deck give the same bytes.** There is no save counter: the version 1 field
  `System_Information.Version` is read and dropped.
- **A save after a run writes the same bytes as a save before it.** The file holds the input of the
  deck only. The run's results (KPIs, logs, endpoint cycle summaries) stay in the `Simulation` and
  are not saved. (A version 1 save after a run wrote the run's copy of the deck, with its endpoint
  summaries, resolved step times and the run's fix-ups.)
- **A load and a save give the file back** for a version 8 file in the engine's own layout. A file
  of version 2 to 7 comes back as version 8. A file
  that a person wrote can come back in another form: keys in the writer's order, plain numbers in
  their shortest form, values that the load added (`ApplyDeckFixUps`, below).
- **The core of a pellet is in the file only when there is one.** A save leaves out `core_radius_ratio`,
  `core_density` and `core_heat_capacity` of a layer while `core_radius_ratio` is the number 0
  ([core-shell pellets](kinetic-models.md#core-shell-pellets), *new in 0.32*). Thus a deck without a
  core has the same bytes as before. An engine before 0.32 refuses a deck with a core: the keys are
  unknown to it.
- An older engine cannot read a file of a newer version: an engine before 0.24 refuses version 2, and
  an engine before 0.28 refuses version 3, an engine before 0.29 refuses versions 4 and 5,
  and an engine before 0.30 refuses versions 6, 7 and 8.

## Version 1: the cereal archive (import only)

Version 1 is the archive cereal writes from the engine's C++ objects (`adsim::UserData`); its keys
are the C++ member names, its model objects carry their C++ class names, and every value is written
as its number and its expression text. Engines before 0.25 wrote it; the root is `value0` for a
file and `simulation` for a string save.

- **Import only.** `LoadDeck` reads it (below). No engine API writes it.
- **Import window.** The version 1 reader stays for at least 12 months after 0.25, the first release
  that does not write it. Open a version 1 deck and save it to convert it.
- **Class versions.** The `cereal_class_version` of each class and the migrations in its `load` /
  `serialize` function keep every version 1 deck loading. They are frozen: a new parameter goes to
  the parameter registry and the version 2 and later layout only, not to a `serialize` function (see
  [Using the C++ Library](cpp-library.md#deck-files-and-versioning)).
- The bundled example decks (`examples/decks/`) are version 8 files. The cycle templates
  (`data/cycles/`) are not decks: each one is the version 1 archive of a cycle only.

## Version 2 and later: keyed on the parameter registry

!!! note "New in 0.23"
    `adsim::SaveDeckV2`, `adsim::WriteDeckFileV2` and `adsim::DeckFileSchema`
    (`adsim/objects/deck_io.h`, `adsim/objects/deck_format_v2.h`). The names in the code that end
    in `V2` are for this layout, not for one version of it.

The versions 2 to 8 have the same layout. Version 4 adds [lines](#lines-version-4). Version 5 adds the [heater of a buffer-tank inlet](#heater-of-a-buffer-tank-inlet-version-5). Version 6 removes two [capacity-factor modes](#format-versions-and-migrations). Version 7 adds the [tapered bed shape](#tapered-bed-shape-version-7). Version 8 adds the [radial annulus bed shape](#radial-annulus-bed-shape-version-8). The deck is a plain JSON document whose keys are the names of the
[parameter registry](parameterisation.md), the same paths `sim.parameters()`, `sim["..."]` and the
CLI's `--set` use. Its JSON Schema (draft 4) is `docs/schema/deck-v8.json` in the repository,
published with the documentation at
[`schema/deck-v8.json`](schema/deck-v8.json); `adsim::DeckFileSchema()` emits it. The schemas of
versions 2 to 7 stay at [`schema/deck-v2.json`](schema/deck-v2.json),
[`schema/deck-v3.json`](schema/deck-v3.json), [`schema/deck-v4.json`](schema/deck-v4.json),
[`schema/deck-v5.json`](schema/deck-v5.json), [`schema/deck-v6.json`](schema/deck-v6.json) and
[`schema/deck-v7.json`](schema/deck-v7.json) and do not change.

### Rules

- The root has `"format": "skarstrom-deck"` and `"format_version": 8`, and names the schema in
  `$schema` so an editor can validate and complete a hand-written deck.
- Every registry entry is written once. Its family chooses the section and the rest of its path the
  key inside it:

    | Registry path | Place in the document |
    |---|---|
    | `settings.reltol` | `settings.reltol` |
    | `layer[1].bed_void_fraction` | `layers[i].bed_void_fraction`, where `layers[i].id` is 1 |
    | `adsorbent[1].isotherm[CarbonDioxide].b1` | `adsorbents[i].isotherm.CarbonDioxide.b1` |
    | `step[2].time` | `cycle.steps[i].time` |
    | `endpoint[5].y[Nitrogen]` | `.y.Nitrogen` of the stream or pressure boundary whose `id` is 5 |
    | `line[1].pressure` | `cycle.lines[i].pressure`, where `cycle.lines[i].id` is 1 |
    | `endpoint[5].pump.efficiency` | `.pump.efficiency_model.efficiency` of endpoint 5 |
    | `kpi[CarbonDioxide].tracked` | `kpi.components.CarbonDioxide.tracked` |
    | `variable[t_feed]` | `variables[i].value`, where `variables[i].name` is `t_feed` |
    | `cost.compressor[1].rated_power` | `cost.compressor[0].rated_power` |

    A key in brackets is an object key (a component name or an object id). The 1-based positions of
    the cost units and of the LHHW denominators and adsorption terms are arrays.
- A model object is `{"kind": "<tag>", <parameter>: <value>, ...}`. The tag is the builder's kind
  name (`skarstrom.build_kinds()`) and the parameter keys are the registry's leaf names. A leaf
  of a model moves into its object: `layer[1].dispersion_coefficient` is
  `layers[i].dispersion.dispersion_coefficient`, `bed.diameter` is `bed.shape.diameter`, a rate
  coefficient's values are under `kinetics.<component>.coefficient` (the slow site of a dual-rate
  model keeps its `slow_` names there).
- A profiled value (a pressure, a temperature, a flow, a heating-medium temperature) is its text when
  it is constant and a profile object when it is a ramp: the registry's
  `endpoint[4].pressure_linear_end` is `"pressure": {"kind": "linear", "end": "..."}`. A flow stream
  has `"flow": {"kind": "velocity", "velocity": ...}`.
- Objects with an id carry it (`id`), and references are by id: layer compositions name adsorbent
  ids, KPIs and connections name endpoint ids.
- Values are text: an expression exactly as written (`"t_feed / 2"`, `"25 [degC]"`), or a number in
  the shortest form that reads back as the same double, fixed notation on a tie (`"8000"`,
  `"1e+06"`, `"0.0328"`). Counts are JSON integers, choices their names (`"kozeny_carman"`),
  switches `true` / `false`. Measured data are number arrays on one line.
- Only the values the registry lists are written: the active values of each variant (no packed-bed
  values of a monolith, no step fraction in time mode, no isotherm that no component uses). Unset
  values (cost and emission entries that are NaN) are left out.
- Left out because they are not input: display units, the save counter, id counters (taken as the
  largest id + 1), connection pair ids, the start of a pressure ramp (the bed pressure when the step
  starts), run results and caches.

### Example

The start of `Perez2019_D1` as version 8:

```json
{
  "$schema": "https://samaffleck.github.io/skarstrom/schema/deck-v8.json",
  "format": "skarstrom-deck",
  "format_version": 8,
  "info": {"title": "CO2 capture 4-step VSA with LPP (Perez, 2019)", "...": "..."},
  "fluid": {
    "components": ["CarbonDioxide", "Nitrogen"],
    "viscosity_mode": "polynomial",
    "viscosity": "1.8e-05",
    "gas_heat_capacity": {"CarbonDioxide": "30.7", "Nitrogen": "30.7"}
  },
  "adsorbents": [
    {
      "id": 1,
      "name": "13X",
      "solid_density": "1138.0252816422599",
      "mixing_rule": "none",
      "isotherm": {
        "CarbonDioxide": {"kind": "extended_dual_site_langmuir_c", "m1": "2.768", "b1": "3.934e-07", "...": "..."}
      },
      "kinetics": {
        "CarbonDioxide": {
          "kind": "ldf",
          "coefficient": {
            "kind": "series_resistance",
            "resistances": {"film": false, "macropore": true, "molecular": true, "...": "..."},
            "tortuosity": "3",
            "capacity_factor_mode": "secant"
          }
        }
      },
      "heat_of_adsorption": {"CarbonDioxide": "30850", "Nitrogen": "15930"}
    }
  ],
  "bed": {"shape": {"kind": "cylinder", "diameter": "0.032"}, "...": "..."},
  "wall": {"material": "ss316l", "density": "7800", "boundary": {"kind": "fixed", "fixed_temperature": "298"}},
  "layers": [
    {
      "id": 1, "name": "13X", "kind": "packed", "length": "0.3", "cells": 80,
      "momentum_model": "kozeny_carman",
      "dispersion": {"kind": "ruthven"},
      "heat_dispersion": {"kind": "constant", "heat_dispersion_coefficient": "0.0903"},
      "mass_fraction": {"1": "1"}
    }
  ],
  "cycle": {
    "number_of_cycles": 260,
    "step_time_mode": "time",
    "steps": [
      {
        "id": 1, "name": "Feed 1", "time": "27.5",
        "bottom": {
          "kind": "flow", "direction": "inlet",
          "streams": [
            {
              "kind": "flow", "id": 1, "name": "Feed 1 inlet", "temperature": "298",
              "flow": {"kind": "velocity", "velocity": "0.032799999999999996"},
              "y": {"CarbonDioxide": "0.15", "Nitrogen": "0.85"}
            }
          ]
        },
        "top": {"kind": "flow", "direction": "outlet", "streams": ["..."]}
      }
    ],
    "connections": [{"endpoints": [3, 8]}]
  },
  "kpi": {"components": {"CarbonDioxide": {"tracked": true, "feed": [1, 4], "product": [7], "recycle": []}}}
}
```

On the example decks a version 2 file is about one seventh of the size of the version 1 file.

### What the schema cannot check

### Lines (version 4)

!!! note "New in 0.29"
    `cycle.lines`, the `line` of a stream or a pressure boundary and the `name` of a pressure
    boundary.

A [line](boundary-conditions.md#lines-named-sources-and-sinks) is a named source or sink. The cycle
holds the list, and an endpoint refers to a line by its id:

```json
"cycle": {
  "lines": [
    {"id": 1, "name": "Feed", "kind": "source", "pressure": "2 [bar]", "temperature": "298.15",
     "y": {"CarbonDioxide": "0.15", "Nitrogen": "0.85"}}
  ],
  "steps": [
    {"id": 1, "name": "Feed", "time": "100",
     "bottom": {"kind": "flow", "direction": "inlet", "streams": [
       {"id": 1, "name": "Feed valve", "kind": "valve", "line": 1,
        "pressure": {"kind": "exponential", "factor": "100"}, "valve": {"cv": "1"}}]}}
  ]
}
```

- The file holds each value that a line gives one time, at the line. It does not hold them at the
  endpoint: `y`, `temperature`, the pressure of a valve, the suction pressure of an inlet pump and
  the discharge pressure of an outlet pump. The profile object of a ramp stays without its `end`.
- An endpoint with a `line` and one of these values is an error.
- A deck without lines has no `lines` key. Then the file is the version 3 file with a new
  `$schema` and `format_version`.
- The `name` of a pressure boundary is written only when it is set.

### Heater of a buffer-tank inlet (version 5)

!!! note "New in 0.29"
    `heater` in the `buffer_tank` of a stream or a pressure boundary.

The [heater](boundary-conditions.md#heater-on-a-buffer-tank-inlet) is a switch of the tank:

```json
"buffer_tank": {"source_endpoint": 3, "percentage": "100", "max_pressure": "0", "heater": true}
```

- Every save writes the key for an inlet that has a buffer tank. A left-out `heater` is `false`.
- A deck without a buffer tank is the version 4 file with a new `$schema` and `format_version`.

### Tapered bed shape (version 7)

!!! note "New in 0.30"
    The `kind` `tapered` of `bed.shape`.

The kinds of `bed.shape` are:

| `kind` | Keys (each also a registry path `bed.<key>`) | Unit | Default | Registry bounds |
|---|---|---|---|---|
| `cylinder` | `diameter` | m | 0.1 | 0.01 to 1 |
| `square` | `width` | m | 0.1 | 0.01 to 1 |
| `rectangle` | `width`, `length` (the two sides of the cross-section) | m | 0.1, 0.1 | 0.01 to 1 |
| `tapered` | `bottom_diameter`, `top_diameter` | m | 0.1, 0.1 | 0.01 to 1 |
| `radial_annulus` | `inner_radius` | m | 0.1 | 0.01 to 5 |
| | `height` | m | 1 | 0.01 to 30 |
| | `flow_direction`: `inward` or `outward` | – | `inward` | – |

```json
"bed": {"shape": {"kind": "tapered", "bottom_diameter": "0.5", "top_diameter": "0.8"}, "...": "..."}
```

A tapered bed is a circular cone (`adsim::TaperedBed`, `adsim/objects/bed_shape.h`):

$$
D(z) = D_b + (D_t - D_b)\frac{z}{L}, \qquad V = \frac{\pi L}{12}\left(D_b^2 + D_b D_t + D_t^2\right)
$$

| Symbol | Meaning | Unit |
|---|---|---|
| $D_b$, $D_t$ | `bottom_diameter` and `top_diameter`: the inner diameters at the bottom end and the top end of the packed bed | m |
| $L$ | Length of the packed bed: the sum of the layer lengths. Void regions are not included | m |
| $z$ | Distance from the bottom end of the packed bed | m |
| $V$ | Volume of the packed bed | m³ |

- The slope of the cone is the same in all layers.
- The area of each cell face, the volume of each cell and the wall diameter of each cell are those of the
  cone. The wall area includes the slant of the wall.
- A void region keeps its volume and has the area of the bed end that it touches.
- A `velocity` of a stream is the superficial velocity at its bed end. The same velocity gives a different
  flow at the two ends. Use a molar, volumetric or mass flow to set the quantity of gas.
- A tapered bed with equal diameters gives the results of the cylinder to rounding, not bit for bit.
- The deck checks (`Bed::PerformChecks`) refuse a diameter that is not positive and a structured layer
  (monolith or laminate).
- The [wall design](wall-design.md) is not available for a tapered bed.
- A deck with a different shape is the version 6 file with a new `$schema` and `format_version`.

### Radial annulus bed shape (version 8)

!!! note "New in 0.30"
    The `kind` `radial_annulus` of `bed.shape`.

A radial annulus is a radial-flow bed (`adsim::RadialAnnulusBed`, `adsim/objects/bed_shape.h`). The
packing fills the space between an inner radius and an outer radius. The gas crosses it in the radial
direction over the full height.

```json
"bed": {"shape": {"kind": "radial_annulus", "inner_radius": "0.5", "height": "6", "flow_direction": "inward"}, "...": "..."}
```

$$
r_o = r_i + L, \qquad A(r) = 2\pi r H, \qquad V = \pi\left(r_o^2 - r_i^2\right)H
$$

| Symbol | Meaning | Unit |
|---|---|---|
| $r_i$ | `inner_radius`: the inner radius of the packing | m |
| $H$ | `height`: the packed height | m |
| $L$ | Radial depth of the packing: the sum of the layer lengths. Void regions are not included | m |
| $r_o$ | Outer radius. The deck does not store it. The [deck view](deck-view.md#bed) gives it as `outer_radius` | m |
| $z$ | Distance from the bottom end of the packed bed | m |
| $r$ | Radius at $z$: $r_o - z$ for `inward`, $r_i + z$ for `outward` | m |
| $A$ | Area that the gas crosses at the radius $r$ | m² |
| $V$ | Volume of the packed bed | m³ |

`flow_direction` is the direction from the bottom end to the top end of the bed. A positive velocity has
this direction. It is not the direction of the gas in a step: the two ends of each step set that.

| `flow_direction` | Bottom end ($z = 0$) | Top end ($z = L$) |
|---|---|---|
| `inward` | $r_o$ | $r_i$ |
| `outward` | $r_i$ | $r_o$ |

**Geometry**

- The layers are rings. The length of a layer is its radial depth. The first layer is at the bottom end:
  the outermost ring of an `inward` bed, the innermost ring of an `outward` bed.
- The bottom and top [void regions](getting-started.md) are the gas space around the packing and the
  centre pipe. For an `inward` bed, the bottom void is the outer gap and the top void is the centre pipe.
  A first value for the volume of the centre pipe is $\pi r_i^2 H$.
- A `velocity` of a stream is the superficial velocity at its bed end. The same velocity gives a different
  flow at the two ends. Use a molar, volumetric or mass flow to set the quantity of gas.
- The pressure drop per metre is the mean along the radial path. The largest local value is at the inner
  radius.

**Wall.** The wall is the outer shell: a cylinder of inner diameter $2 r_o$ and height $H$. It has one
temperature. Refer to [Radial annulus beds](wall-energy-balance.md#radial-annulus-beds).

**Checks.** The deck checks (`Bed::PerformChecks`) refuse:

- an `inner_radius` or a `height` that is not positive;
- a structured layer (monolith or laminate);
- a bed-to-wall coefficient that is not `constant` in the outermost layer. `dixon`, `leva`,
  `li_finlayson` and `martin_nilles` are for a tube with flow along its wall;
- the wall boundary `fixed`, because the shell has no end.

**Results**

- `profile(...).radius`, `sim.radii` and `sim.face_radii` give the radius of each position. Refer to
  [Python](python.md#results). `z` stays the distance from the bottom end of the column.
- [`approach_to_fluidisation`](momentum-balance.md#approach-to-fluidisation) is not defined, because the
  gas flow is normal to gravity. Its values are NaN, and the run gives no fluidisation warning.

**Limits of the model**

- The flow is uniform along the height. There is no model of the flow distribution in the centre pipe and
  the outer gap.
- There is no temperature or composition gradient along the height. There is no heat loss through the two
  heads.
- The parts of the packing above and below the perforated part of the screens (dead zones) are not in the
  model. $H$ is the height that the gas crosses.
- The screens are not in the model: they have no heat capacity and no cost. The `resistance_coefficient` of
  a void region can give their pressure drop.
- The dispersion and film correlations come from axial beds. The engine uses them with the local velocity.
- The bed does not move, and no gap from settling is in the model.
- The heat loss to the shell uses the mean temperature of the outermost cell. Thus it changes with the cell
  size where the temperature gradient at the outer radius is steep. Increase the number of cells to examine
  this.

A deck with a different shape is the version 7 file with a new `$schema` and `format_version`.

### What the schema does not check

The schema gives every key and every kind's parameters, but not the rules between values: that a
component key is in `fluid.components`, that ids are unique and references exist, that a layer's
mass fractions sum to one, or that a layer closure kind is allowed on the layer's kind. The reader
checks the components, ids and references (see [Errors](#errors)). The mass fractions are checked
before a run (`UserData::PerformChecks`), as for a version 1 deck. Neither check looks at the
closure kinds of a layer against its kind.

## Reading a deck

!!! note "New in 0.24"
    `adsim::LoadDeck`, `adsim::DeckLoadReport`, `adsim::DeckLoadError`, `adsim::kDeckFormatVersion`
    (`adsim/objects/deck_io.h`), `adsim::ReadDeckFileV2` and `adsim::DeckMigrations`
    (`adsim/objects/deck_format_v2.h`).

`adsim::LoadDeck(data, text, &report)` reads every supported format. The file name and extension
are not used: the text decides.

| The JSON text | Read as |
|---|---|
| An object with `"format": "skarstrom-deck"` and `"format_version"` N, 2 ≤ N ≤ `kDeckFormatVersion` | Version 2 or later: migrated from N to the current version, then read (below) |
| The same with N > `kDeckFormatVersion` | Refused: `this deck was saved by a newer Skarstrom (format N); this engine reads formats up to M` |
| An object with exactly one key, `value0` or `simulation`, and no `format` | Version 1: the cereal archive, read as before |
| Anything else (empty, not JSON, another object) | Refused: `not a Skarstrom deck: ...` |

- **Strong guarantee:** a load that fails leaves `data` unchanged. A load that succeeds replaces the
  deck as a whole.
- **Report:** `DeckLoadReport::source_format_version` is 1 for a cereal archive, otherwise the
  file's `format_version` before any migration. `DeckLoadReport::notes` lists, one sentence each,
  what the load changed that a user can see: a migration step, a renamed component of an earlier
  engine (`Air -> Nitrogen`), the values `ApplyDeckFixUps` added or removed.
- **Entry points:** every load goes through `LoadDeck`: `adsim::LoadDeckFlexible`,
  `adsim::LoadFromJson` (a file), `adsim::LoadFromString` (it now also accepts the `value0` root),
  `adsim::LoadFromJsonText`, `Simulation::Load`, `Simulation::LoadJson` and `Simulation::FromJson`.
  In Python, `skarstrom.Simulation(path | text)`, `Simulation.from_json` and `Simulation.load`
  therefore read every version with no new argument.

### How version 2 and later are read

The reader is the writer run backwards. The layout table of the writer is the only map between the
registry paths and the document.

1. Check the root keys (`$schema`, `format`, `format_version` and the section names).
2. Build the structure with the deck builder (`adsim/objects/deck_builder.h`), from the ids, names,
   kinds and map keys of the document: components (user components need `fluid.phase` `liquid`),
   user variables, adsorbents with their isotherm, rate model, reaction and degradation kinds, the
   bed shape, the wall material and boundary, layers with their kind, composition and closure kinds,
   steps with their bed ends, streams, profiles and pumps, the heating-medium ramp, energy sources,
   connections, buffer tanks, lines, KPI endpoints, the cost units, the sensitivity study and the datasets.
   Every id in the file is kept. The id counters become the largest id of each kind.
3. Set the choices, counts and switches through the parameter registry. These can change which
   other entries the registry lists, so this step repeats until nothing changes.
4. Set every other value with `Parameter::SetText` at its registry path. The writer's layout of the
   structure just built gives the JSON pointer of each path.
5. Refuse every key that is not a registry entry or structure of its object.
6. Evaluate the expressions (`UserData::EvaluateAllExpressions`). An expression that does not
   evaluate is an error.
7. Make the fix-ups of every load (below).

Both formats end with the same fix-ups. Thus the first save of an imported version 1 deck reads back
to its own bytes. The fix-ups are:

- Assign the missing step, endpoint and layer ids. Number the connection pairs 1..N in the order
  their first endpoint appears. A deck with a connection that is not a valid pair keeps its ids, and
  the deck checks report the connection.
- Resolve the KPI endpoint references to endpoint ids.
- Change a user variable whose formula is a plain number into that value.
- Apply `adsim::ApplyDeckFixUps`: a gas heat capacity and an adsorbed-phase heat capacity for each
  component that has none, and the per-component defaults of each adsorbent that a layer uses. It
  also removes the entries of components that the fluid does not hold. A run applies it again to its
  copy of the deck.
- Evaluate the expressions.

A value that the document leaves out keeps the builder's default. A change of such a default is
therefore a new format version, whose migration writes the old default into an older document. A key with no place is never
ignored: a misspelt key would otherwise drop a value without a message.

### Errors

A document of version 2 or later that does not read throws `adsim::DeckLoadError` (a `std::invalid_argument`,
a `ValueError` in Python). `DeckLoadError::Pointer()` is the JSON pointer (RFC 6901) of the value
at fault, and the message starts with `deck file <pointer>:`.

| Error | Example message |
|---|---|
| Unknown key | `deck file /layers/0/bed_void_fractio: unknown key "bed_void_fractio" (neither a parameter nor structure of this object); did you mean "bed_void_fraction"?` |
| Value of an inactive variant | `deck file /cycle/steps/0/fraction: unknown key "fraction" ...` (the step fraction in time mode) |
| Unknown kind | `deck file /layers/0/dispersion/kind: unknown dispersion kind 'bogus'; one of: constant, ruthven` |
| Unknown choice | `deck file /layers/0/momentum_model: unknown choice 'darcy' for layer[1].momentum_model; one of: kozeny_carman, ergun, blake_kozeny` |
| Bad reference | `deck file /cycle/connections/0/endpoints/1: no endpoint with id 999` |
| A value that the line gives | `deck file /cycle/steps/0/bottom/streams/0/temperature: the endpoint has a "line", which gives its temperature ...` |
| Repeated id | `deck file /cycle/steps/1/id: a second step with id 1` |
| Component not in `fluid.components` | `deck file /initial/y/Argon: 'Argon' is not a component of this deck (fluid.components)` |
| Wrong JSON type | `deck file /layers/0/cells: expected an integer, found a string` |
| Wrong dimension | `deck file /cycle/steps/0/time: ...` (the registry's unit message) |
| Expression that does not evaluate | `deck file /cycle/steps/0/time: 't_missing * 2' does not evaluate: ...` |

## Format versions and migrations

- `kDeckFormatVersion` (`adsim/objects/deck_io.h`) is the one integer version of the format.
  Every change of the schema increases it, an additive change too.
- Each increase adds one migration to `adsim::DeckMigrations()`
  (`adsim/objects/deck_format_v2.h`): entry i upgrades a parsed document of format i + 2 to i + 3
  in place and, when a user can see the change, adds a note to the report. Thus `kDeckFormatVersion` is
  `2 + DeckMigrations().size()`. The migrations are:

    | From | To | Change of the document |
    |---|---|---|
    | 2 | 3 | *New in 0.28.* A left-out `settings.advection_scheme` becomes `weno`, the default of version 2, with a note in the report. A stored scheme does not change. |
    | 3 | 4 | *New in 0.29.* None: version 4 adds optional keys only. |
    | 4 | 5 | *New in 0.29.* None: version 5 adds an optional key only. |
    | 5 | 6 | *New in 0.30.* The capacity-factor modes `none` (K = 1) and `fixed` (`capacity_factor`) are gone. A rate coefficient with a film or macropore term and one of these modes, or no mode, gets `capacity_factor_mode` `slope`. **Its results change.** The report has a warning that names the coefficients, and each run logs this warning at its start. |
    | 6 | 7 | *New in 0.30.* None: version 7 adds a kind of bed shape only. |
    | 7 | 8 | *New in 0.30.* None: version 8 adds a kind of bed shape only. |

- `LoadDeck` applies the migrations in order, then reads the result with the reader of the current
  version. Only the current reader exists.
- A migration that does nothing (an additive change whose default gives the old behaviour) still
  increases the version, so a reader can refuse every version above its own.
- Each version keeps frozen fixtures in `core/test/deck_formats/v<N>/`: a deck file of that
  version and the registry values it must give (`<name>.expected.txt`). The test
  `DeckFormatV2Reader.FrozenFixturesReadAsExpected` loads every fixture through the chain and
  compares. The version 1 fixtures are four example decks as they were before their conversion. A new version
  adds its migration and its own fixtures and keeps the older ones.
  `ADSIM_UPDATE_DECK_FORMAT_FIXTURES=1` (run from `core/`) rewrites the expectations; do this only
  for an intended change.
- Component renames (`Components::renamedComponents`) are not format changes. The version 1 path
  applies them to the text before cereal reads it (`MigrateRenamedComponents`).

## Writing and reading a deck from C++

```cpp
#include "adsim/objects/deck_io.h"

adsim::UserData deck;
adsim::DeckLoadReport report;
adsim::LoadDeck(deck, text, &report);               // version 1 to 8
std::string v2 = adsim::SaveDeck(deck);             // the version 8 document (every save writes it)
adsim::LoadDeck(deck, v2);                          // reads it back
std::string schema = adsim::DeckFileSchema();       // its JSON Schema
```

`adsim::WriteDeckFileV2` (`adsim/objects/deck_format_v2.h`) also returns where each registry
entry was written (a JSON pointer per path).
