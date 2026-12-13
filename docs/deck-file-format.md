# Deck File Format

!!! note "Version 2 is in preparation"
    Every save still writes version 1, and only version 1 is read. The engine can already write a
    version 2 document (below) and publishes its schema, so the layout can be reviewed and tested
    against every example deck before it becomes the format of record.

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

!!! note "New in 0.21"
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
checks these.

### Writing version 2 from C++

```cpp
#include "adsim/objects/deck_io.h"

adsim::UserData deck;
adsim::LoadDeckFlexible(deck, text);                // any version 1 deck
std::string v2 = adsim::SaveDeckV2(deck);           // the version 2 document
std::string schema = adsim::DeckFileSchema();       // its JSON Schema
```

`adsim::WriteDeckFileV2` (`adsim/objects/deck_format_v2.h`) also returns where each registry
entry was written (a JSON pointer per path).
