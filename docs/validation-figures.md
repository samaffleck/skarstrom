<!-- GENERATED — do not edit. Built by scripts/docs/gen_validation_page.py from
     core/test/papers/validation_figures.json and validation_summary.json, which the paper tests write.
     Regenerate: run the paper tests (ctest), then
     python scripts/docs/gen_validation_page.py --merge <build>/validation -->

# Reproduced Figures

This page puts the results of Skarstrom next to the figures of the papers it is validated against. It shows only the papers whose validation is complete: every step of the validation protocol is done and no question about the deck, the data or a disagreement is open. A paper is listed here when its entry in `core/test/papers/papers.json` has a `showcase` record; a calibrated case says which values were fitted to the data it is shown against. Each plot is drawn from the curves that a paper test in [`core/test/papers/`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers) records when it runs: the simulated curve is the one the error metrics are computed from, and the reference is the digitised experiment or the paper's own model curve. The page and its plots are generated from that run, so they show the current engine, not a picture made once. The error metrics, the tolerances and the findings of each paper are on the [Validation](validation.md) page.

**How to read the plots.**

- **Solid line:** Skarstrom. **Open circles:** the experiment (measured or digitised points). **Dashed line:** the paper's own model. **Dotted line:** another reference, e.g. an analytic solution.
- One colour is one component, position or operating condition: a simulated line and the data it is compared with share a colour.
- **Parity plots** show the published scalar values (purity, recovery, productivity, energy, breakthrough times) against the simulated ones. Points on the dashed diagonal agree exactly. Colour shows what the value is compared against.
- Times are measured from the start of the experiment or step, as in the paper.

!!! note "No paper is shown yet"

    No paper case has completed every step of the validation protocol with nothing left open. The re-validation of the breakthrough papers (re-digitising the measured points, which earlier digitisations had partly taken from the papers' model lines) is in progress.

## Not on this page yet

These papers are compared on the [Validation](validation.md) page, but their validation still has open items (listed in each paper's README), so their figures are not shown here:

- [Arora & Hasan (2021)](validation.md#arora-hasan-2021): O2/N2 (air) on LiLSX, 4-step PSA and PVSA
- [Casas et al. (2012) / Schell et al. (2012)](validation.md#casas-2012): CO2/H2 breakthrough on activated carbon AP3-60
- [Ferré et al. (2026)](validation.md#ferre-2026): CO2/CH4 (biogas) 4-step PVSA, four adsorbents
- [Haghpanah et al. (2013) / Glover et al. (2026)](validation.md#haghpanah-2013): CO2/N2 4-step PVSA on zeolite 13X (pressurisation, adsorption, forward blowdown, reverse evacuation)
- [Nguyen et al. (2022)](validation.md#nguyen-2022): CO2/He and CO2/N2 breakthrough on CALF-20 (six runs of Figs. 4 and 5)
- [Nguyen et al. (2023)](validation.md#nguyen-2023): CO2/N2 VSA on CALF-20 (4-step and LPP)
- [Nguyen et al. (2025)](validation.md#nguyen-2024): CO2/N2 VSA with light-product pressurisation on CALF-20 (dry cases of a humid-feed study)
- [Estupiñan Perez et al. (2019)](validation.md#perez-2019): CO2/N2 VSA on zeolite 13X (4-step and LPP)
- [Streb & Mazzotti (2021)](validation.md#streb-2021): CO2/CH4 and H2/CO2/CH4 breakthrough on zeolite 13X
- [Vysyaraju et al. (2024)](validation.md#vysyarajua-2024): He/N2 on zeolite 5A: breakthrough and 5-step PSA
- [Ward & Pini (2022)](validation.md#ward-2022): CO2 breakthrough on activated carbon at 50/100/200 ccm
- [Ward & Pini (2022), PVSA](validation.md#ward-pini-2022): CO2/N2 4-step PVSA with feed pressurisation on zeolite 13X and ZIF-36-FRL, ten cost-optimal designs
- [Ward & Pini (2024)](validation.md#ward-pini-2024): CO2/N2 4-step VSA on Mg-MOF-74
- [Halabi (2011)](validation.md#halabi-2011): Sorption-enhanced steam methane reforming: Rh/Ce0.6Zr0.4O2 catalyst mixed with K2CO3-promoted hydrotalcite, 450 C, 1.5-6 bar
- [Fernández et al. (2015)](validation.md#fernandez-2015): Lean CH4 combustion on a Pd/cordierite monolith: isothermal light-off and a bench reverse-flow reactor (monolith catalyst between inert monoliths)
- [Stampi-Bombelli et al. (2020)](validation.md#stampi-bombelli-2020): Direct air capture (400 ppm CO2, humid air) on APDES-NFC: four-step TVSA with (cycle A) and without (cycle B) a steam purge at 50 mbar

## Regenerating this page

<!-- no-run: builds the engine and runs the paper tests -->
```bash
ctest --preset linux-release -L paper -j2
python scripts/docs/gen_validation_page.py --merge build/linux-release/validation
```

A test records a plot with `CaseReport::AddPanel` (`core/test/fixtures/validation_metrics.h`); a case that compares curves must record one. The merged curves are in [`core/test/papers/validation_figures.json`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/validation_figures.json); the line series are simplified (Ramer–Douglas–Peucker, 0.15 % of the panel) and the experiment points are kept as digitised. CI fails if this page or a plot differs from what the script generates from the committed data.
