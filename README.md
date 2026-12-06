<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/logo-dark.png">
    <img src="docs/assets/logo.png" alt="Skarstrom" width="480">
  </picture>
</p>

# Skarstrom

[![CI](https://github.com/samaffleck/skarstrom/actions/workflows/ci.yml/badge.svg)](https://github.com/samaffleck/skarstrom/actions/workflows/ci.yml)
[![Docs](https://github.com/samaffleck/skarstrom/actions/workflows/docs.yml/badge.svg)](https://samaffleck.github.io/skarstrom/)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**Skarstrom** is an open-source library for adsorption process simulations including **pressure, vacuum and temperature swing adsorption** (PSA, VSA and TSA). Written in C++, the engine solves a 1D finite-volume model of a packed-bed adsorption column with multiple layers. Skarstrom is designed for engineers and scientists to rapidly develop new adsorption-based gas separation systems, with modules for accelerating convergence to cyclic steady state and for optimising purity, recovery, productivity and energy consumption.

## Get started

Use [Skarstrom](https://www.skarstrom.co.uk/) to run the engine in your browser, with no install.

[![The Skarstrom web interface: the simulation tree, the plotter options and the simulated outlet CO₂ and CH₄ mole fractions of a breakthrough experiment on zeolite 13X (Streb & Mazzotti 2021, experiment A3)](docs/assets/skarstrom-web.png)](https://www.skarstrom.co.uk/)

Or ask Claude or Codex to use this repo. An example prompt:

```text
Use Skarstrom (https://github.com/samaffleck/skarstrom) to design a 4-step LPP cycle for CO2/N2 separation on zeolite 13X. Optimise the process parameters to maximise purity and recovery.
```

[9/11/2026] Using Opus 5.5 High, the following Pareto front was generated:

![CO2 purity against CO2 recovery: the evaluated points and the Pareto front of the agent's optimisation of a 4-step LPP cycle on zeolite 13X](docs/assets/agent-pareto-front.png)

[`AGENTS.md`](AGENTS.md) tells the agent how to install and run Skarstrom and how to check its results.

## Why Skarstrom

Several commercial simulation packages are available, but to date there has been no good open-source tool for adsorption modelling. It has become common practice for people to write their own models from scratch, resulting in a lot of repeated work and a lack of transparency and reproducibility.

Skarstrom aims to bridge this gap by being the first comprehensive open project for adsorption researchers to collaborate on. We also showcase exceptional solver speed and performance, and hope this can be improved further by collaboration with the community.

## Validation

Skarstrom is checked against published experiments by automated tests: each test runs a bundled deck, compares it with the paper's measured data and fails if the agreement gets worse. The figure below is drawn from those tests, so it always shows the current engine.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/readme-validation-dark.svg">
  <img src="docs/assets/readme-validation.svg" alt="Streb and Mazzotti (2021), experiment A4: simulated outlet CO2 and CH4 mole fractions and five centre-line thermocouple temperatures against the measured points" width="720">
</picture>

*Streb & Mazzotti (2021), experiment A4: an equimolar CO₂/CH₄ feed at 10 bar and 40 cm³/s through a 1.2 m column of zeolite 13X. Lines are simulation results from Skarstrom and circles are experimental data digitised from the paper's Fig. 7.*

The [validation pages](https://samaffleck.github.io/skarstrom/validation/) list every paper case, its metrics and its open questions.

## Documentation

The full documentation is at <https://samaffleck.github.io/skarstrom/>: getting started, the Python API and command line, tutorials, the model equations, the adsorbent library and the validation results.

## Citing

If you use Skarstrom in published work, please cite it using [`CITATION.cff`](CITATION.cff).

## Contributing

Contributions are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md) (DCO sign-off, tests, data-integrity rules) and the [Code of Conduct](CODE_OF_CONDUCT.md). Security issues: [SECURITY.md](SECURITY.md). Coding agents: [AGENTS.md](AGENTS.md).

## Licence

Skarstrom is licensed under the [Apache License 2.0](LICENSE); see also [NOTICE](NOTICE). It builds on third-party components under their own permissive licences, listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
