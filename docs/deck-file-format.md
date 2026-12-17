# Deck File Format

!!! note "Version 2 is in preparation"
    Every save still writes version 1. The engine reads both versions (`adsim::LoadDeck`, below),
    writes a version 2 document on request (`adsim::SaveDeckV2`) and publishes its schema, so the
    layout can be reviewed and tested against every example deck before it becomes the format of
    record.

A deck file is the JSON text of one simulation: components, adsorbents, the column and its layers,
the cycle, solver settings, the KPI configuration, user variables, measured data and the optional
cost, emission, lifetime and sensitivity sections.

## Version 1: the cereal archive

Version 1 is the archive cereal writes from the engine's C++ objects (`adsim::UserData`); its keys
are the C++ member names, its model objects carry their C++ class names, and every value is written
as its number and its expression text. [Using the C++ Library](cpp-library.md) describes how its
class versions keep old decks loading. `sim.save()`, `adsim::SaveToJson` and every front end write
it.

## Version 2: keyed on the parameter registry

!!! note "New in 0.23"
    `adsim::SaveDeckV2`, `adsim::WriteDeckFileV2` and `adsim::DeckFileSchema`
    (`adsim/objects/deck_io.h`, `adsim/objects/deck_format_v2.h`).

Version 2 is a plain JSON document whose keys are the names of the
[parameter registry](parameterisation.md), the same paths `sim.parameters()`, `sim["..."]` and the
CLI's `--set` use. Its JSON Schema (draft 4) is `docs/schema/deck-v2.json` in the repository,
published with the documentation at
[`schema/deck-v2.json`](schema/deck-v2.json); `adsim::DeckFileSchema()` emits it.

### Rules

- The root has `"format": "skarstrom-deck"` and `"format_version": 2`, and names the schema in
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

The start of `Perez2019_D1` as version 2:

```json
{
  "$schema": "https://samaffleck.github.io/skarstrom/schema/deck-v2.json",
  "format": "skarstrom-deck",
  "format_version": 2,
  "info": {"title": "Perez 2019 - Configuration D1", "...": "..."},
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
| An object with `"format": "skarstrom-deck"` and `"format_version"` N, 2 ≤ N ≤ `kDeckFormatVersion` | Version 2: migrated from N to the current version, then read (below) |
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
  therefore read version 2 with no new argument.

### How version 2 is read

The reader is the writer run backwards. The layout table of the writer is the only map between the
registry paths and the document.

1. Check the root keys (`$schema`, `format`, `format_version` and the section names).
2. Build the structure with the deck builder (`adsim/objects/deck_builder.h`), from the ids, names,
   kinds and map keys of the document: components (user components need `fluid.phase` `liquid`),
   user variables, adsorbents with their isotherm, rate model, reaction and degradation kinds, the
   bed shape, the wall material and boundary, layers with their kind, composition and closure kinds,
   steps with their bed ends, streams, profiles and pumps, the heating-medium ramp, energy sources,
   connections, buffer tanks, KPI endpoints, the cost units, the sensitivity study and the datasets.
   Every id in the file is kept. The id counters become the largest id of each kind.
3. Set the choices, counts and switches through the parameter registry. These can change which
   other entries the registry lists, so this step repeats until nothing changes.
4. Set every other value with `Parameter::SetText` at its registry path. The writer's layout of the
   structure just built gives the JSON pointer of each path.
5. Refuse every key that is not a registry entry or structure of its object.
6. Evaluate the expressions (`UserData::EvaluateAllExpressions`). An expression that does not
   evaluate is an error.
7. Apply `adsim::ApplyDeckFixUps`: a gas heat capacity and an adsorbed-phase heat capacity for each
   component that has none, and the per-component defaults of each adsorbent that a layer uses. A
   version 1 load does not apply them (its bytes stay as they were); a run applies them to its copy
   of the deck in both cases.

A value that the document leaves out keeps the builder's default. A key with no place is never
ignored: a misspelt key would otherwise drop a value without a message.

### Errors

A version 2 document that does not read throws `adsim::DeckLoadError` (a `std::invalid_argument`,
a `ValueError` in Python). `DeckLoadError::Pointer()` is the JSON pointer (RFC 6901) of the value
at fault, and the message starts with `deck file <pointer>:`.

| Error | Example message |
|---|---|
| Unknown key | `deck file /layers/0/bed_void_fractio: unknown key "bed_void_fractio" (neither a parameter nor structure of this object); did you mean "bed_void_fraction"?` |
| Value of an inactive variant | `deck file /cycle/steps/0/fraction: unknown key "fraction" ...` (the step fraction in time mode) |
| Unknown kind | `deck file /layers/0/dispersion/kind: unknown dispersion kind 'bogus'; one of: constant, ruthven` |
| Unknown choice | `deck file /layers/0/momentum_model: unknown choice 'darcy' for layer[1].momentum_model; one of: kozeny_carman, ergun, blake_kozeny` |
| Bad reference | `deck file /cycle/connections/0/endpoints/1: no endpoint with id 999` |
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
  in place and adds a note to the report. Thus `kDeckFormatVersion` is
  `2 + DeckMigrations().size()`. The list is empty while version 2 is current.
- `LoadDeck` applies the migrations in order, then reads the result with the reader of the current
  version. Only the current reader exists.
- A migration that does nothing (an additive change whose default gives the old behaviour) still
  increases the version, so a reader can refuse every version above its own.
- Each version keeps frozen fixtures in `core/test/deck_formats/v<N>/`: a deck file of that
  version and the registry values it must give (`<name>.expected.txt`). The test
  `DeckFormatV2Reader.FrozenFixturesReadAsExpected` loads every fixture through the chain and
  compares. A new version adds its migration and its own fixtures and keeps the older ones.
  `ADSIM_UPDATE_DECK_FORMAT_FIXTURES=1` (run from `core/`) rewrites the expectations; do this only
  for an intended change.
- Component renames (`Components::renamedComponents`) are not format changes. The version 1 path
  applies them to the text before cereal reads it (`MigrateRenamedComponents`).

## Writing and reading version 2 from C++

```cpp
#include "adsim/objects/deck_io.h"

adsim::UserData deck;
adsim::DeckLoadReport report;
adsim::LoadDeck(deck, text, &report);               // version 1 or 2
std::string v2 = adsim::SaveDeckV2(deck);           // the version 2 document
adsim::LoadDeck(deck, v2);                          // reads it back
std::string schema = adsim::DeckFileSchema();       // its JSON Schema
```

`adsim::WriteDeckFileV2` (`adsim/objects/deck_format_v2.h`) also returns where each registry
entry was written (a JSON pointer per path).
