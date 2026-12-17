# Getting Started

<!-- doc-setup
import skarstrom
skarstrom.examples.Ward2022_Q100ccm.copy_to("my_deck.json")
skarstrom.examples.Perez2019_A.copy_to("Perez2019_A.json")
-->

This page tells you how to install Skarstrom and run a first deck from the command line and from Python. It also tells you how to build the C++ engine and its tests. Read it first. Then read [Python and the Command Line](python.md) for the full Python API.

Skarstrom has two layers:

- the C++ engine (`adsim`).
- the `skarstrom` Python package and command-line tool, which wrap the engine.

Most users need only the Python package.

---

## 1. Install the Python package

Install a pre-built wheel from PyPI. Wheels are available for Linux x86_64 and aarch64, macOS 13.3+ arm64 and x86_64, and Windows x64, for Python 3.11–3.15:

<!-- no-run: installs the package -->
```bash
pip install skarstrom
pip install "skarstrom[examples]"     # also pandas, matplotlib, scipy and Jupyter
```

### From source

Build from a checkout to use the development version, or on a platform that has no wheel. You must have:

- Python 3.11 or newer.
- CMake 3.15 or newer.
- a C++20 compiler (GCC 11+, Clang 14+, Apple clang from Xcode 15+, or MSVC 2022).
- Ninja (recommended, not necessary).

<!-- no-run: builds from source -->
```bash
git clone --recursive https://github.com/samaffleck/skarstrom.git
cd skarstrom
pip install .                 # compiles the engine: several minutes the first time
```

If you did not use `--recursive`, run `git submodule update --init --recursive` before the build. Each GitHub release has a source distribution (`skarstrom-<version>.tar.gz`). It contains the submodule sources, so `pip install skarstrom-<version>.tar.gz` builds offline.

A build of `main` reports a development version with its commit, for example `skarstrom 0.9.1.dev0+g0a19084`. This version is on its way to the release after 0.9.0. It is not 0.9.0. A workflow releases `main` automatically, a maximum of one time each day, so PyPI is never more than one day behind `main` (`RELEASING.md` in the repository). *New in 0.9.*

Make sure that the install is correct:

```bash
skarstrom --version
skarstrom examples            # the bundled example decks
```

## 2. Run a deck from the command line

```bash
skarstrom run Perez2019_A.json --cycles 3
```

This command runs three cycles of a bundled deck: the four-step CO₂/N₂ vacuum swing cycle of Estupiñan Perez et al. (2019), configuration A. It prints the run status, the cyclic-steady-state (CSS) check and the KPIs of the last cycle. Without `--cycles`, the run uses the cycle limit and the CSS settings of the deck. Other useful commands:

```bash
skarstrom examples run "Ward2022_Q100ccm" --json -q     # JSON summary on stdout
skarstrom run my_deck.json --set "step[Feed].time=120" --csv out/
skarstrom params Perez2019_A.json                           # the parameters you can set
```

## 3. Run a deck from Python

```python
import skarstrom
from skarstrom import ureg as u

sim = skarstrom.examples.Ward2022_Q100ccm.load()
result = sim.run()
print(result.status, f"{result.wall_time_s:.1f} s")

y = sim.series("mole_fraction", "CarbonDioxide", location="top")   # outlet breakthrough curve
print(y.time[-1], y.values[-1])

sim = skarstrom.examples.Perez2019_A.load()
sim.steps["Feed"].time = 2 * u.min        # a bare number would be seconds (SI)
result = sim.run()                      # to cyclic steady state
for k in sim.kpis(cycle=-1):
    print(k.component, f"purity {k.purity:.3f}", f"recovery {k.recovery:.3f}")
```

The Ward (2022) deck is one breakthrough experiment. Pure CO₂ flows at 100 cm³/min into a column of activated carbon that is full of helium at the start. The run takes approximately one second. The outlet gets to 50 % CO₂ at approximately 1277 s. This is approximately 5 % after the measured front. The deck uses the values of the paper. No value is fitted to the measurements (refer to [Validation](validation.md#ward-2022)).

[Python and the Command Line](python.md) describes the deck objects, units, parameter paths, results, the isotherm functions, the CLI and the bundled data.

## 4. Next steps

- Do a tutorial: the [O₂ PSA (Arora 2021)](arora-2021-o2-psa.md), the [CO₂ VPSA with light-product pressurisation (Perez 2019)](perez-2019-vpsa.md) or the [TSA regeneration](tsa-regeneration.md).
- Read the [Examples](examples.md): one runnable script for each deck family in `examples/`. Each script compares its results with its paper.
- Read how the model works. Start with the [Governing Equations](equations.md).

---

## Building the C++ library and tests

CMake builds the engine, its GoogleTest suite and the `bench_solver` timing tool. The presets in `CMakePresets.json` are for Linux (GCC or Clang), macOS (Apple clang) and Windows (Visual Studio 2022):

<!-- no-run: builds and tests the engine -->
```bash
git clone --recursive https://github.com/samaffleck/skarstrom.git
cd skarstrom
cmake --preset linux-release          # or macos-release, windows
cmake --build --preset linux-release  # (windows: --preset windows-release)
ctest --preset linux-release -j3
```

- The full suite has more than 1000 tests, including the paper replications. It takes approximately 10 minutes on four cores.
- `ctest --preset linux-release -j3 -LE "paper|slow"` runs the fast tier only (approximately one minute). Pull-request CI runs this tier.
- `ctest -R` runs a subset, for example `ctest --preset linux-release -R "Isotherm|AdsorbentLibrary|Version"`.
- `build/linux-release/core/bench/bench_solver deck.json` solves a deck and prints the wall time and the solver statistics. Add `--log medium` to see the log of each cycle, which includes the cycle at which the run reached CSS.
- Without presets: `cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DADSIM_BUILD_TESTS=ON`.

[Using the C++ library](cpp-library.md) tells you how to use the engine from your own C++ project. [Numerics](numerics.md) tells you what the solver does with a deck.
