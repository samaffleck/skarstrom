# Skarstrom

![Skarstrom](assets/logo.png#only-light){ width="420" }
![Skarstrom](assets/logo-dark.png#only-dark){ width="420" }

**Skarstrom** is an open-source simulator for pressure, vacuum and temperature swing adsorption (PSA, VSA and TSA) processes. It solves a one-dimensional finite-volume model of a packed adsorption column. The model couples the mass, momentum and energy balances with non-linear isotherms and mass-transfer kinetics. SUNDIALS IDA integrates the model in time. The engine assembles multi-step, multi-bed cycles, runs them to cyclic steady state (CSS), and reports purity, recovery, productivity and energy.

This page gives a map of the documentation. If you are new to Skarstrom, read [Getting Started](getting-started.md) first, then [Python and the Command Line](python.md).

The engine (`adsim`) is a C++20 library. The `skarstrom` Python package and command-line tool wrap the engine. Front ends (desktop or browser) can build the engine as a subproject.

```python
import skarstrom
from skarstrom import ureg as u

sim = skarstrom.examples.Perez2019_A.load()
sim.steps["Feed"].time = 2 * u.min
result = sim.run()                                   # to cyclic steady state
print(result.status, result.css_cycle)
for k in sim.kpis(cycle=-1):
    print(k.component, k.purity, k.recovery)
```

---

## Why Skarstrom

Before Skarstrom, there was no good open-source tool to simulate adsorption processes. Researchers and engineers wrote their own column models, or they used closed commercial packages. It was then difficult to reproduce or compare results. Skarstrom gives a shared, tested base: a standard engine, a standard deck format and a cited adsorbent library. With this base, the community can reproduce published work and extend the models of other people.

## Start here

- [Getting Started](getting-started.md): install the Python package or build from source. Run a first deck from Python and from the command line.
- [Python and the Command Line](python.md): the deck as objects, units, parameter paths, results, isotherms, the CLI and its JSON output.
- [Examples](examples.md): a runnable script for each bundled deck family. Each script compares its results with its paper.
- Tutorials: the [O₂ PSA (Arora 2021)](arora-2021-o2-psa.md), the [CO₂ VPSA with light-product pressurisation (Perez 2019)](perez-2019-vpsa.md) and the illustrative [TSA regeneration](tsa-regeneration.md).
- [Using the C++ library](cpp-library.md): `find_package(Adsim)`, `add_subdirectory`, and the public headers.
- [Deck View and Manifests](deck-view.md): the JSON that the engine gives to a front end.
- [Solver Settings](solver-settings.md) and [Run Health](run-health.md): the integrator settings, the advisory warnings and the checks that tell you when a completed run is not correct.

## The model

The **Model** section documents the physics that the solver uses:

- [Governing Equations](equations.md): an overview of the coupled system.
- [Mass Balance](mass-balance.md), [Momentum Balance](momentum-balance.md), [Energy Balance](energy-balance.md) and [Wall Energy Balance](wall-energy-balance.md).
- [Isotherms](isotherms.md): the equilibrium models and their parameters.
- [Kinetic Models](kinetic-models.md): the linear driving force and the mass-transfer coefficient correlations.
- [Transport Correlations](transport-correlations.md): axial dispersion, thermal conductivity and heat transfer coefficients.
- [Equation of State and Fluid Properties](equation-of-state.md): the gas model (ideal gas or a cubic equation of state) and the component constants.

## Simulating a process

- [Cycles and Initial Conditions](cycles.md), [Boundary Conditions](boundary-conditions.md) and [Solver Settings](solver-settings.md).
- [Connecting Beds](connecting-beds.md), [Pressure Equalisation](pressure-equalization.md), [Light-Product Pressurisation](light-product-pressurization.md) and [Light Reflux / Recycle](light-reflux-recycle.md).
- [Numerics](numerics.md) and [Cyclic Steady State](cyclic-steady-state.md).
- [Performance Metrics](performance-metrics.md): purity, recovery, productivity and energy.
- [Global Variables, Expressions and Units](global-variables.md).

## Studies and data

- [Parameterisation](parameterisation.md): parametric studies, optimisation, and the fit of deck parameters to measured data from Python.
- [Sensitivity Analysis and Error Bars](sensitivity.md): screen uncertain inputs and propagate their uncertainty to the KPIs.
- [Isotherm Fitting](isotherm-fitting.md): fit isotherm models to equilibrium data with the fitter of the engine.
- [Adsorbent Library](adsorbent-library.md): the curated, cited adsorbent data (a generated page).
- [Validation](validation.md): each comparison with published studies, generated from the test suite. [Verification](verification.md): the analytic and numerical checks.

## Project

The source, the issues and the releases are at <https://github.com/samaffleck/skarstrom>. Skarstrom has the Apache License 2.0. Refer to the `LICENSE`, `NOTICE` and `THIRD_PARTY_NOTICES.md` files of the repository. If you use Skarstrom in published work, please cite it (`CITATION.cff`).

**Get involved.** We are forming a steering committee to guide the direction of the project. People from academia and from industry are welcome. To join, contact [Sam Affleck on LinkedIn](https://www.linkedin.com/in/sam-affleck).

For AI agents: `llms.txt` and `llms-full.txt` are at the site root (the documentation as plain Markdown). Also read [AGENTS.md](https://github.com/samaffleck/skarstrom/blob/main/AGENTS.md).
