# Using the C++ Library

This page tells you how to use the engine from your own C++ project: the public headers, the `adsim::Simulation` class, an install with `find_package`, a subproject build with `add_subdirectory`, a WebAssembly build, and the deck file format. Read [Getting Started](getting-started.md#building-the-c-library-and-tests) first to build the engine.

The engine is the static library `adsim` (CMake target `Adsim::adsim`), written in C++20. Its public headers are in `core/include/adsim/`. The most useful entry points are:

| Header | What it gives you |
|---|---|
| `adsim/simulation.h` | `adsim::Simulation`: load a deck, get and set parameters, run (blocking or in slices), and read the KPIs, the CSS history, time series and axial profiles. The Python package wraps this class. |
| `adsim/solver/model.h` | `adsim::Model`: the compiled copy of a deck that a run integrates (`Model::Compile`), and `RunOverrides`. *New in 0.21.* Refer to [A run does not write the deck](#a-run-does-not-write-the-deck). |
| `adsim/solver/state.h` | `adsim::State`: the data that a run writes and that is not part of the deck (endpoint logs and summaries, ramp start values, warm starts). *New in 0.24.* Refer to [Run data: the State](#run-data-the-state). |
| `adsim/objects/user_data.h` | `adsim::UserData`, the full deck (fluid, adsorbents, bed, cycle, settings), and `LoadFromJson` / `SaveToJson` / `SaveToString` / `LoadFromString` (the saves write deck file format version 7). |
| `adsim/objects/deck_io.h` | `LoadDeck` (reads every deck format: version 2, or a version 1 cereal archive with the root `"simulation"` or `"value0"`), `SaveDeck` (writes version 2) and `DeckFileSchema`. See [Deck File Format](deck-file-format.md). |
| `adsim/objects/deck_edit.h` | Structural edits that keep a deck consistent: add or remove a component (with each mole-fraction map and adsorbent), add or remove adsorbents and library adsorbents, add, remove and move layers, steps and streams, switch a model to a different kind and keep the parameters that the two kinds share, connect and disconnect endpoints, stable IDs, connection repair, and the fill-in of the entries that the run initialisation would fill. With the parameter registry, these edits are the full editing API of a deck. |
| `adsim/objects/model_kinds.h` | One descriptor for each model kind (tag, label, ordered parameters with unit, default, bounds and tunable flag; for isotherms also the IAST family and the fitter flags), and `ModelFields`, which binds the parameters of a live model to those names. |
| `adsim/parameters/parameter_registry.h` | The parameter registry: each settable deck value by a stable path (`step[2].time`, `adsorbent[1].isotherm[CarbonDioxide].b1`, ...). |
| `adsim/objects/adsorbent_library.h` | Read the curated adsorbent catalogue (`data/adsorbents/library.json`). |
| `adsim/objects/porous_media.h` | `adsim::Adsorbent` and `SaveAdsorbentToJSON` / `LoadAdsorbentFromJSON`, one adsorbent in each file (the format of a library entry). The save is atomic: it writes a temporary file and renames it over the target. If it cannot write the file, it throws `std::runtime_error` with the file name and the reason. |
| `adsim/equations/isotherm_kinds.h` | Isotherm kind tags (`"sips"`, `"dual_site_langmuir_p"`, ...), generic parameter access and single-component evaluation. |
| `adsim/solver/isotherm_fit.h` | The isotherm fitter (global MaxLIPO search, then bounded Levenberg–Marquardt). |
| `adsim/solver/coupled_solver.h` | `CoupledSolver` (blocking cycle loop) and `CoupledSolverChuncked` (time-sliced, for single-threaded hosts). |
| `adsim/solver/cycle_state.h` | `CycleState`: the state at the end of a cycle, for restarts and warm starts ([Cyclic Steady State](cyclic-steady-state.md#restarting-from-a-cycle-state-and-warm-starts)). |
| `adsim/solver/run_health.h` | The run-health checks, their thresholds and `RunHealthWarning` ([Run Health](run-health.md)). |
| `adsim/solver/kpis.h`, `adsim/solver/kpi_config.h` | KPI calculation and the KPI configuration of the deck. |
| `adsim/solver/optimisation.h`, `adsim/solver/parameterisation.h` | The dlib-based optimiser and the parameter-fitting helpers. |
| `adsim/solver/calibration.h` | The fit of deck parameters to measured data ([Parameterisation](parameterisation.md#fitting-parameters-to-measured-data)). |
| `adsim/solver/optimisation_driver.h` | The optimisation of a deck in chunks (`OptimisationRun`: `Start` / `Advance` / `Stop`), the optimisation problem as JSON and the progress rows. *New in 0.21.* |
| `adsim/version.h` | Generated version macros (`ADSIM_VERSION_STRING`, `adsim::kVersionString`). |

```cpp
#include <cstdio>

#include "adsim/simulation.h"

int main() {
  adsim::Simulation sim = adsim::Simulation::FromFile("examples/decks/Perez2019_A.json");
  sim.SetParameter("step[Feed].time", 120.0);
  adsim::RunOptions options;
  options.cycles = 20;                     // this run only; the deck keeps its own value
  adsim::RunResult r = sim.Run(options);
  for (const auto& k : sim.KPIs(-1)) std::printf("%s purity %.3f\n", k.component.c_str(), k.purity);
  return r.Ok() ? 0 : 1;
}
```

## A run does not write the deck

!!! note "Changed in 0.21"
    `adsim::Model`, `Simulation::LastModel()`, `Simulation::SaveText()`, `RunOptions::min_cycles`
    and `RunOptions::reltol` are new. `RunOptions::cycles` no longer stays in the deck after the run.

`Simulation::Run` and `Simulation::Start` compile the deck one time for each run (`Model::Compile`, `adsim/solver/model.h`). The compile does these steps on a copy of the deck:

1. It copies the deck (`UserData::Clone`).
2. It evaluates each expression of the copy.
3. It runs the deck checks.
4. If the checks pass, it applies the `Initialise` fix-ups and fills the caches that the run reads (the layer cells, the fluid cache, the binary-diffusion table).

The run integrates the copy. Thus the deck in `Simulation::Data()` does not change during a run. `Simulation::LastModel()` gives the model of the last run (`nullptr` before the first run).

| Item | Behaviour |
|---|---|
| `RunOptions::cycles` | The maximum number of cycles for this run. The deck keeps its `cycle.number_of_cycles`. |
| `RunOptions::min_cycles` | Replaces `css.min_cycles` for this run. A warm start subtracts the cycles behind its state. |
| `RunOptions::reltol` | Replaces `settings.reltol` for this run. |
| `Save`, `ToJson`, `SaveText()` | *Changed in 0.25:* they write the deck in deck file format version 2, before and after a run: the same bytes. The run's copy, its endpoint summaries and its results are not saved. (From 0.21 to 0.24, a save after a run wrote the run's copy with the endpoint summaries of the run.) `SaveText()` gives the bytes that `Save` writes. Refer to [Deck File Format](deck-file-format.md#saving-a-deck). |

The number of cycles in the file is the value of the deck, not the value of `RunOptions::cycles`. To change the number of cycles in the deck, set `cycle.number_of_cycles`. In Python, `sim.run(cycles=N)` uses `RunOptions::cycles`.

### Run data: the State

!!! note "New in 0.24"
    `adsim::State` (`adsim/solver/state.h`) and `Simulation::LastRunState()` are new. `RunState` is an alias of `State`.

The solver of a run owns one `State`. The run writes these values into it, and not into the objects of the deck copy:

| Member | Content |
|---|---|
| `endpoints` | For each endpoint ID: the log of its last step (`history`, a `StreamData`) and its cycle summary (`summary`). A connected endpoint reads the log of its partner (`Connection::PartnerHistory`). A buffer-tank inlet reads the summary of its source (`BufferTankSource::Summary`). |
| `step_values` | For each endpoint ID of a pressure boundary or valve stream: the start of its pressure ramp (`RampStart`: the bed-end pressure and the step time at the step start). |
| `step` | The index of the step that runs. |
| `activity` | The per-cell degradation activities that a warm start sets (`ApplyCycleState`). Empty for a cold run. |
| `iast_psi` | The IAST warm start of each adsorbent: the reduced spreading pressure of the last solve in each cell. |
| `reactions` | The warm starts of the reaction solves. |

`Simulation::LastRunState()` gives the `State` of the last run (`nullptr` before the first run). The equations of a run reach their `State` through `Equations::Run()`. The deck objects keep the cycle summaries that the deck file holds. A run does not read or change them.

## As an installed package (`find_package`)

<!-- no-run: builds the C++ library -->
```bash
cmake --preset linux-release -DCMAKE_INSTALL_PREFIX=$HOME/.local
cmake --build --preset linux-release
cmake --install build/linux-release
```

```cmake
find_package(Adsim 0.21 CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE Adsim::adsim)
```

The package accepts a request only for its own major.minor version (CMake `SameMinorVersion`). Thus `0.21` finds a 0.21.x install, but it does not find 0.22.0. Ask for the version that you installed.

The install tree contains:

- the static libraries (adsim, SUNDIALS, muparser, dlib).
- the public headers, and the third-party headers that they include (under `include/adsim/third_party`).
- the CMake package files.
- the licence texts.

`scripts/test_install_consumer.sh` builds `core/install_consumer/` against a new install to make sure that the install works.

## As a subproject (`add_subdirectory`)

A front end that pins the engine as a git submodule (or a release tarball) builds it in its own tree:

```cmake
add_subdirectory(external/skarstrom)          # this repository
target_link_libraries(my_frontend PRIVATE Adsim::adsim)
```

- The option defaults are those that a front end usually needs. `ADSIM_BUILD_TESTS`, `ADSIM_BUILD_BENCH` and `ADSIM_INSTALL` are `OFF` when the engine is not the top-level project. To change them, set them before `add_subdirectory`.
- The settings of the engine have directory scope (C++20, the Emscripten exception flag). They do not change the settings of the parent. The dependency options that the engine sets (`BUILD_SHARED_LIBS`, the SUNDIALS and dlib switches) are cache entries without `FORCE`. Thus a value that the parent already set has priority.
- `Adsim::adsim` gives the include directories and `EIGEN_MPL2_ONLY` to your targets.
- The targets of the engine (`adsim`, `dlib`, `muparser`, the `sundials_*` libraries) must not have the same names as targets of the parent.
- The bundled data are in `examples/decks/`, `data/adsorbents/` and `data/cycles/` of the checkout, for front ends that ship them as assets. The file names there are shell-safe (the `DataFileNamesAreShellSafe` test examines them).

`core/subproject_consumer/` is a minimal front end that uses this method. `scripts/test_subproject_consumer.sh` builds and runs it.

## WebAssembly (Emscripten)

The engine compiles with Emscripten, as a subproject of a front end that you configure with `emcmake`. The engine and cereal throw and catch C++ exceptions. `ADSIM_EMSCRIPTEN_EXCEPTIONS` selects how:

| `ADSIM_EMSCRIPTEN_EXCEPTIONS` | Flag | Notes |
|---|---|---|
| `wasm` (default) | `-fwasm-exceptions` | Native WebAssembly exceptions. You must have Chrome 95, Firefox 100, Safari 15.2 or Node 17, or a later version. On the Skarstrom web solver this scheme ran 10 % faster than `js`, with a 12 % smaller `.wasm`. |
| `js` | `-fexceptions` | The JavaScript-based exceptions of Emscripten: each call that can throw goes out to JavaScript and back. For hosts that do not support WebAssembly exceptions. |

All objects in a module must use the same scheme. Thus the build compiles the full engine tree with the selected flag, and `Adsim::adsim` gives the flag to the compile and link of your target. Do not add your own exception flags. Specifically, do not use `-sNO_DISABLE_EXCEPTION_CATCHING=1` with `wasm`. The front end selects all other settings (threads, memory growth, the file system, exported functions). In a browser, drive the solver with `CoupledSolverChuncked` (or `Simulation::Start` / `Advance(max_time_ms)`) so that the host continues to respond. Refer to [Numerics](numerics.md#the-chunked-solver-for-cooperative-front-ends).

<!-- no-run: builds the C++ library -->
```bash
source /path/to/emsdk/emsdk_env.sh
bash scripts/test_subproject_consumer.sh --emscripten   # builds adsim + a tiny module, runs it under Node.js
```

CI builds the engine with native WebAssembly exceptions on each pull request. On pushes to main, at night and on manual runs, CI builds it with the two schemes. In the script, `CMAKE_ARGS="-DADSIM_EMSCRIPTEN_EXCEPTIONS=js"` selects the `js` scheme.

## Deck files and versioning

Every save writes deck file format version 7 (`adsim::SaveDeck`): a JSON document keyed on the parameter registry. [Deck File Format](deck-file-format.md) gives its layout, its schema and its migrations.

- **A new parameter goes to the parameter registry only.** The writer places each registry entry by its path, so the new value is saved and read with no other change. A new kind goes to the kind descriptors and the deck builder.
- **Do not add a field to a cereal `serialize` or `load` function.** These functions read version 1 decks (import only). Their `cereal_class_version` values and migrations are frozen, so that each version 1 deck continues to load.
- **A change of the layout, or of the default of a value that a file can leave out,** increases `kDeckFormatVersion` and adds a migration (`adsim::DeckMigrations`).
- An older engine possibly cannot load a deck from a newer engine. An engine before 0.24 cannot load a version 2 deck, an engine before 0.28 cannot load a version 3 deck, an engine before 0.29 cannot load a version 4 or 5 deck, and an engine before 0.30 cannot load a version 6 or 7 deck.
