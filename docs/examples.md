# Examples

This page lists the example scripts, the worked tutorials and the 75 example decks that ship with Skarstrom. Read [Getting Started](getting-started.md) first to install the package. [Python and the Command Line](python.md) describes the API that the scripts use.

Most example decks reproduce published adsorption studies. They are in `examples/decks/`, and the Python package bundles all of them (`skarstrom examples`, `skarstrom.examples.<name>`). An example deck is the quickest way to see a complete process: run it, examine its set-up (`skarstrom params deck.json --all`), and change it.

Each paper-based deck is also an automated validation test. The [Validation](validation.md) page lists, for each case, the simulated and published values and the error metric. It also tells where Skarstrom and the paper do not agree, and why.

## Example scripts

`examples/` has a runnable script for most deck families. Each script does these steps:

1. It **builds its cases from the start in code**: fluid, adsorbents, column, each step and boundary condition, KPIs and solver settings, each value with its unit. `build(case)` returns the simulation.
2. It runs the cases and prints the KPIs or the cyclic-steady-state (CSS) status.
3. From a repository checkout, it compares the result with the published values of the paper (`core/test/papers/*/reference_values.csv`) or with digitised curves (`core/data/`).
4. If matplotlib is installed, it saves a plot to `examples/output/`. `--no-plot` stops the plot.

Common options: `--case NAME` (you can use it more than one time) runs a subset. `--cycles N` gives a quick look.

`python/tests/test_examples_build.py` makes sure that each script makes the same deck as the deck in `examples/decks/`.

<!-- no-run: installs the package; the example scripts are in the repository -->
```bash
pip install "skarstrom[examples]"        # or pip install . && pip install matplotlib
python examples/ward_2022.py --case 100  # the fastest: about a second
```

| Script | Decks | Process | Compared with | Runtime |
|---|---|---|---|---|
| [`ward_2022.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/ward_2022.py) | `Ward2022_Q50ccm`, `_Q100ccm`, `_Q200ccm` | CO₂ breakthrough on activated carbon, three flow rates | digitised outlet y_CO₂ and thermocouple; paper-model breakthrough-time interval | 2 s |
| [`casas_2012.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/casas_2012.py) | `Casas2012_Fig4_*`, `Casas2012_Fig6_*` (3) | CO₂/H₂ breakthrough on AP3-60 at 15 bar | paper-model breakthrough times (Table 5) | 8 s |
| [`nguyen_2022.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/nguyen_2022.py) | `Nguyen2022_Fig4`, `_Fig4_50pct`, `_Fig4_100pct`, `Nguyen2022_Fig5`, `_Fig5_5pct`, `_Fig5_30pct` | CO₂/He and CO₂/N₂ breakthrough on CALF-20, six runs | measured outlet y_CO₂ (NRMSE, half-feed crossing time) and thermocouple (RMSE) | 2 s |
| [`streb_2021.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/streb_2021.py) | `Streb2021_A1`–`_A7`, `_B1`, `_B2` | CO₂/CH₄ and H₂/CO₂/CH₄ breakthrough on 13X with thermocouples, nine runs | digitised outlet mole fractions and five thermocouples | 16 s (A1, A3; all nine about 3 min) |
| [`arora_2021.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/arora_2021.py) | `Arora2021_LiLSX_PSA`, `_PVSA` | O₂ PSA and PVSA on LiLSX (50 cycles) | paper-model O₂ purity and net recovery (Table 4) | 2 min |
| [`ferre_2026.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/ferre_2026.py) | `Ferre2026_NaYF` | Biogas CO₂/CH₄ PVSA on NaY, to CSS | paper-model purity and recovery of both products (Table 5) | 4 min |
| [`nguyen_2023.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/nguyen_2023.py) | `Nguyen2023_Exp_I` … `_X` (10) | CO₂/N₂ VPSA on CALF-20, with and without LPP, to CSS | measured and paper-model CO₂ purity/recovery (Table 2) | 22 min |
| [`haghpanah_2013.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/haghpanah_2013.py) | `Haghpanah2013_Sec61`, `_PL002` … `_PL010`, `_Fig5Benchmark` | CO₂/N₂ 4-step PVSA on 13X with compression and vacuum energy, to CSS | paper-model CO₂ purity/recovery (Haghpanah 2013 Sect. 6.1; Glover 2026 Table 4) | 4 min |
| [`henrotin_2024.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/henrotin_2024.py) | `Henrotin2024_13X_Breakthrough`, `_MIL160_Breakthrough`, `Henrotin2024_13X_Exp23`, `_MIL160_Exp27` | CO₂/N₂ breakthrough and 6-step dual-reflux PVSA on zeolite 13X and MIL-160(Al), to CSS; `--case` also runs experiments 3 (13X), 3 and 36 (MIL-160) from the two cycle decks; `--doe 13X` and `--doe MIL160` run the 28 and 42 experiments of SI Tables S2 and S3; `--calibrate` fits the vacuum pump speed, the two dead volumes and the CO₂ rate coefficients to 16 of them. *New in 0.28.* | measured CO₂ purity, recovery and specific energy (Table 4, SI Tables S2 and S3), IAST checks (Table 3), breakthrough loadings (Section 3.1), and the digitised isotherm points (Fig. 4), breakthrough curves (Fig. 5) and cycle traces (Figs. S4, S5) | 45 s (`--case MIL160_Exp27`); all seven cases about 7 min; `--doe` about 30 min and `--calibrate` about 30 min on 4 workers |
| [`perez_2019.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/perez_2019.py) | `Perez2019_A`, `_B`, `_C1`, `_D1`, `_E`, `_F` | CO₂/N₂ VSA on 13X, with and without LPP, to CSS | measured and paper-model CO₂ purity/recovery (Table 3) | 13 min |
| [`perez_2019_case_study.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/perez_2019_case_study.py) | `Perez2019_CaseStudy_Base`, `_Base_LPP` | Perez 2019 A and D1 run by devices (blower, valves with a ramped opening for pressurisation, vacuum pump) on a 3-bed schedule, to CSS | the step-end pressures, purity, recovery and specific energy of the validated decks | 2 min |
| [`perez_2019_case_study_optimise.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/perez_2019_case_study_optimise.py) | `Perez2019_CaseStudy_Base`, `_Base_LPP` | NSGA-II search (pymoo) of the device settings and the schedule under plant constraints, each candidate run to CSS in a process pool ([case study](case-study-vsa.md)) | — (the energy / productivity or purity / recovery front) | depends on `--pop`, `--gen` and `--workers` (not measured) |
| [`vysyaraju_2024.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/vysyaraju_2024.py) | `Vysyaraju2024_PSA_exp1` | He/N₂ 5-step PSA on binderless 5A, to CSS | measured and paper-model He purity/recovery (Table 3) | 30 s |
| [`ward_pini_2024.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/ward_pini_2024.py) | `Ward2024` | CO₂/N₂ 4-step VSA on Mg-MOF-74, to CSS | paper-model CO₂ purity/recovery (Table 4) | 80 s |
| [`tsa_illustrative.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/tsa_illustrative.py) | `Illustrative_TSA_13X` | Illustrative 4-step TSA heated and cooled by a heating medium (jacket and internal exchanger), to CSS | — (KPIs, CSS status, bed temperatures) | 3 s |
| [`illustrative_dac_breakthrough.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/illustrative_dac_breakthrough.py) | `Illustrative_DAC_Breakthrough` | Illustrative 400 ppm CO₂ breakthrough on Lewatit VP OC 1065 with dual-rate LDF and series-resistance kinetics | — (outlet times to 5, 50 and 95 % of the feed) | 2 s |
| [`illustrative_humid_dac_tvsa.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/illustrative_humid_dac_tvsa.py) | `Illustrative_Humid_DAC_TVSA`, `Illustrative_Humid_DAC_TVSA_Wall_Film`, `Illustrative_Humid_DAC_TVSA_Holdup` | Illustrative humid DAC TVSA on APDES-NFC whose cooling step crosses water saturation at the wall, to CSS *New in 0.16.*; the same cycle with water condensing on the wall *New in 0.19.*, or on the solid as a liquid hold-up with a chilled adsorption step *New in 0.19.* | — (KPIs, CSS status, the SUPERSATURATION warning and the gas and wall relative saturation) | 10 s |
| [`illustrative_dac_tvsa_degradation.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/illustrative_dac_tvsa_degradation.py) | `Illustrative_DAC_TVSA_Degradation` | Illustrative DAC TVSA on Lewatit VP OC 1065 with oxidative degradation, cooled to 85 °C and to 47 °C before air contact, to CSS *New in 0.20.* | — (KPIs, CSS status, the loss per cycle by step and the peak degradation rate) | 2 s |
| [`illustrative_heatless_dryer.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/illustrative_heatless_dryer.py) | `Illustrative_Heatless_Dryer` | Illustrative heatless twin-tower air dryer (Skarstrom cycle) on activated alumina at 7 bar, to CSS; `--study` runs six purge ratios ([Heatless Air Dryer](heatless-dryer.md)) *New in 0.31.* | — (product water content and dew point, delivered air, CSS status) | 12 s (`--study`: about 1 min on 4 cores) |
| [`five_step_product_purge.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/five_step_product_purge.py) | `FiveStepProductPurge` | CO₂/N₂ VSA template with product purge | — (CSS status, integrator statistics) | 4 s |
| [`optimise_nsga2.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/optimise_nsga2.py) | `Perez2019_A` | NSGA-II search (pymoo) of feed time and evacuation pressure, each candidate run to CSS in a process pool | — (the CO₂ purity / recovery Pareto front) | about 10 min (estimated: 60 runs of about 30 s, 4 cores) |
| [`calibrate_ward_2022.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/calibrate_ward_2022.py) | `Ward2022_Q50ccm`, `_Q100ccm`, `_Q200ccm` | `skarstrom.calibrate`: the three breakthrough runs fitted together to the measured curves (shared q_s,2 and dispersion factor, one h_in per flow); *New in 0.12.* | the paper's values and the earlier hand calibration (`core/test/papers/ward_2022/README.md`) | 40 s (`--quick`: 3 s) |
| [`calibrate_cycle_kpis.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/calibrate_cycle_kpis.py) | `Perez2019_A` | `skarstrom.calibrate` against per-cycle purity and recovery (KPI observables): a twin experiment that fits the CO₂ affinity and the bed voidage back; *New in 0.12.* | the values that made the data | 30 s (`--quick`: 13 s) |

The runtimes are wall-clock times of a full run of the script on one core of a shared 4-core Linux machine. A full run does all the cases, to CSS where the deck checks CSS. The decks use their grid-converged settings and their shipped start states (from the paper tests, which run the same cases). For a quick look, decrease `cells` or use `--cycles`. `python/tests/test_examples.py` imports each script and runs it one time with fast options (one breakthrough case, or two cycles of one cyclic case).

`examples/notebooks/` has five executed notebooks:

- `parametric_study.ipynb`: a parametric study of the feed time of a CO₂ VSA cycle.
- `sensitivity_analysis.ipynb`: a sensitivity study with error bars on the KPIs of that cycle.
- `isotherm_fit.ipynb`: isotherm fitting with the fitter of the engine.
- `case_study_vsa.ipynb`: the [VSA case study](case-study-vsa.md) (the base decks, their operating-limit and KPI reports, a small optimisation and the three purity–recovery fronts). *New in 0.9.*
- `calibrate_ward_2022.ipynb`: the Ward 2022 calibration with `skarstrom.calibrate`, with the overlay and residual plots. *New in 0.12.*

## Worked tutorials

- [O₂ PSA (Arora 2021)](arora-2021-o2-psa.md): a four-step Skarstrom cycle for medical oxygen on LiLSX, and how to read purity and recovery when product is recycled.
- [Case study: CO₂ VSA base decks](case-study-vsa.md): the Perez 2019 cycles run by a blower, valves and a vacuum pump on an n-bed schedule, with each plant constraint as a parameter.
- [CO₂ VPSA with LPP (Perez 2019)](perez-2019-vpsa.md): a four-step vacuum swing cycle on zeolite 13X with light-product pressurisation, run to CSS and compared with experiment.
- [TSA regeneration](tsa-regeneration.md): an illustrative temperature swing cycle heated and cooled by a heating medium (a jacket and an internal heat exchanger).
- [Heatless air dryer](heatless-dryer.md): an illustrative twin-tower dryer on activated alumina, and the effect of the purge ratio on the product dew point. *New in 0.31.*

## Bundled example decks

Each deck names the [sources and sinks](boundary-conditions.md#lines-named-sources-and-sinks) of its cycle, for example *Feed*, *Vent* and *CO2 product*: `sim.lines` lists them.

| Family | Decks | What they are |
|---|---|---|
| **Arora (2021)** | `Arora2021_LiLSX_PSA`, `Arora2021_LiLSX_PVSA` | O₂ from air on LiLSX zeolite, 4-step PSA and vacuum PSA (Table 4) |
| **Casas (2012)** | `Casas2012_Fig4_50_50_15bar_25C`, `Casas2012_Fig6_25_75_15bar_25C`, `Casas2012_Fig6_75_25_15bar_25C` | CO₂/H₂ breakthrough on activated carbon AP3-60 at 15 bar and 25 °C, three feed compositions (Figs. 4 and 6) |
| **Dolat (2025)** | `Dolat2025_DFM_Cycle` | Cyclic CO₂ capture and methanation on a NiRu–Ca/Al dual-function material at 380 °C: adsorption (12.2 % CO₂), N₂ purge and hydrogenation (10 % H₂), with the coverage kinetics as reactions of the adsorbed phase switched by step, from the [DFM validation](validation.md#dolat-2025). *New in 0.19.* |
| **Fernández (2015)** | `Fernandez2015_LightOff`, `Fernandez2015_RFR_Dry` | Lean methane combustion on a Pd monolith catalyst: the isothermal light-off, a steady catalytic bed (Fig. 2a), and the bench reverse-flow reactor of monolith layers (Fig. 4b: 4500 ppm CH₄, switching time 300 s, dry), from the [reaction validation](validation.md#fernandez-2015). *New in 0.19.* |
| **Ferré (2026)** | `Ferre2026_NaYF` | CO₂/CH₄ biogas upgrading, 4-step PVSA on zeolite NaY (Table 5) |
| **Ferreira (2015)** | `Ferreira2015_O2_VPSA_run31` | Oxygen (99 %) from air in one stage on AgLiLSX: a two-bed VPSA with vacuum purge, pressure equalisation and product backfill, 0.3 to 1.6 bar (Table 4.7, run 31), from the [O₂ VPSA validation](validation.md#ferreira-2015). *New in 0.27.* |
| **Haghpanah (2013)** | `Haghpanah2013_Sec61`, `Haghpanah2013_PL002` … `_PL010`, `Haghpanah2013_Fig5Benchmark` | CO₂/N₂ 4-step PVSA on zeolite 13X (pressurisation, adsorption, forward blowdown, reverse evacuation) with compressor and vacuum-pump energy: the Sect. 6.1 reference design, the five minimum-energy designs of Table 6, and the CSS benchmark design of Glover et al. (2026) |
| **Henrotin (2024)** | `Henrotin2024_13X_Breakthrough`, `Henrotin2024_MIL160_Breakthrough`, `Henrotin2024_13X_Exp23`, `Henrotin2024_MIL160_Exp27` | CO₂/N₂ (15/85) on zeolite 13X and MIL-160(Al) pellets: the 1.4 bar breakthroughs and the 6-step dual-reflux PVSA of experiments 23 (13X) and 27 (MIL-160) (Table 4). The MIL-160(Al) adsorbent is the library entry `mil_160_al_henrotin2024`. The CO₂ isotherm of 13X is our refit, not the authors' fit. The heat transfer, the CO₂ rate, the vacuum pump speed and the dead volumes are fitted to the pilot's measurements. The MIL-160(Al) breakthrough and cycle decks have different CO₂ rate coefficients (an open mismatch). *New in 0.28.* |
| **Nguyen (2022)** | `Nguyen2022_Fig4` (70 % CO₂), `Nguyen2022_Fig4_50pct`, `Nguyen2022_Fig4_100pct`, `Nguyen2022_Fig5` (15 % CO₂), `Nguyen2022_Fig5_5pct`, `Nguyen2022_Fig5_30pct` | CO₂ in helium (Fig. 4) and CO₂ in nitrogen (Fig. 5) fed into a helium-filled bed of CALF-20 |
| **Nguyen (2023)** | `Nguyen2023_Exp_I` … `Nguyen2023_Exp_X` | CO₂/N₂ VPSA on structured CALF-20: experiments I–V use the basic 4-step cycle, VI–X the 4-step cycle with light-product pressurisation (Table 2) |
| **Nguyen (2025)** | `Nguyen2024_A0`, `Nguyen2024_B0` | The dry cases A0 and B0 (Table 1) of the humid-feed VSA experiments on structured CALF-20 (Adsorption 31 (2025) 45): the `Nguyen2023_Exp_VII` light-product-pressurisation deck at 0.96 bar and 22 °C. *New in 0.10.* |
| **Perez (2019)** | `Perez2019_A`, `_B`, `_C1`, `_D1`, `_E`, `_F` | CO₂/N₂ VSA on zeolite 13X: A, B and C1 are the basic 4-step cycle, D1, E and F add light-product pressurisation (Table 3). `Perez2019_CaseStudy_Base` and `_Base_LPP` run A and D1 by devices on a 3-bed schedule ([case study](case-study-vsa.md), *New in 0.9.*) |
| **Schell (2013)** | `Schell2013_20bar_40s` | H₂ PSA of CO₂/H₂ (50/50) on activated carbon AP3-60 at 20 bar: two beds with pressure equalisation, feed pressurisation and a feed purge (Table 2, 40 s of adsorption), from the [H₂ PSA validation](validation.md#schell-2013). *New in 0.27.* |
| **Streb (2021)** | `Streb2021_A1` … `Streb2021_A7`, `Streb2021_B1`, `Streb2021_B2` | CO₂/CH₄ (A) and H₂/CO₂/CH₄ (B) breakthrough on zeolite 13X with thermocouple data, calibrated on A3 |
| **Vysyaraju (2024)** | `Vysyaraju2024_PSA_exp1` | He/N₂ separation on binderless zeolite 5A, 5-step PSA |
| **Ward (2022)** | `Ward2022_Q50ccm`, `Ward2022_Q100ccm`, `Ward2022_Q200ccm` | CO₂ breakthrough on activated carbon at three feed flow rates |
| **Ward (2024)** | `Ward2024` | CO₂/N₂ 4-step VSA on Mg-MOF-74 (Table 4) |
| **Ward & Pini (2022)** | `WardPini2022_13X_PL003`, `WardPini2022_ZIF36FRL_PL007` | CO₂/N₂ 4-step PVSA with feed pressurisation and compressor and vacuum-pump energy (Ind. Eng. Chem. Res. 61 (2022) 13650): the minimum-capture-cost designs of Table 7 on zeolite 13X and ZIF-36-FRL. *New in 0.14.* |
| **Yáñez (2020)** | `Yanez2020_H2_PSA_8bar` | Hydrogen purification from ammonia purge gas (H₂/N₂/CH₄/Ar 58/25/15/2) on zeolite 5A at 8 bar: a four-bed PSA with product purge, pressure equalisation and product backfill (Table 4.10, run 9), from the [H₂ PSA validation](validation.md#yanez-2020). The recovery is 9 points below the measured value. *New in 0.27.* |
| **Illustrative** | `Illustrative_TSA_13X` | **Not a reproduction.** A four-step indirectly heated TSA for CO₂ on zeolite 13X, built for the [TSA tutorial](tsa-regeneration.md) |
| **Illustrative** | `Illustrative_DAC_Breakthrough` | **Not a reproduction.** An isothermal breakthrough of 400 ppm CO₂ in N₂ on the Lewatit VP OC 1065 library adsorbent, with the [dual-rate LDF and series-resistance kinetics](kinetic-models.md#which-to-use-for-direct-air-capture) |
| **Illustrative** | `Illustrative_Humid_DAC_Breakthrough` | **Not a reproduction.** A non-isothermal breakthrough of 400 ppm CO₂ in humid N₂ (49 % RH at 20 °C) on the APDES-NFC library adsorbent: water on a GAB isotherm, CO₂ on the [humid Toth](isotherms.md#co2-with-adsorbed-water-toth-wadst-and-humid-toth) that reads the adsorbed water, and the water sorption heat in the temperature trace ([Humid feeds](tsa-regeneration.md#6-humid-feeds)). *New in 0.9.* |
| **Illustrative** | `Illustrative_Humid_DAC_TVSA` | **Not a reproduction.** A temperature-vacuum swing cycle for direct air capture on the APDES-NFC library adsorbent with a humid air feed. In the cooling step the water-rich gas passes its saturation pressure at the cold wall, so the [`SUPERSATURATION`](run-health.md#supersaturation) warning fires. This deck does not model condensation ([A humid cycle that crosses saturation](tsa-regeneration.md#7-a-humid-cycle-that-crosses-saturation)). *New in 0.16.* |
| **Illustrative** | `Illustrative_Humid_DAC_TVSA_Wall_Film` | **Not a reproduction.** The `Illustrative_Humid_DAC_TVSA` cycle with water condensing on the inner wall as a static liquid film ([Condensation on the wall](mass-balance.md#condensation-on-the-wall)): the film takes the vapour that passes its saturation pressure at the cold wall in the cooling step, the latent heat warms the wall, and the film evaporates again when the wall warms. *New in 0.19.* |
| **Illustrative** | `Illustrative_Humid_DAC_TVSA_Holdup` | **Not a reproduction.** The `Illustrative_Humid_DAC_TVSA` cycle with water condensing on the solid as an immobile liquid hold-up ([Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up)), the wall film off, and chilled water (8 °C) in the jacket and exchanger during adsorption: the 20 °C humid air is supersaturated against the cold bed, so water condenses near the feed end (about 41 mol m⁻³ of bed at CSS) and evaporates again on heating. Not validated against measured in-bed condensation. *New in 0.19.* |
| **Illustrative** | `Illustrative_DAC_TVSA_Degradation` | **Not a reproduction.** A temperature-vacuum swing cycle for direct air capture on the Lewatit VP OC 1065 library adsorbent with 21 % O₂ in the dry feed air and the oxidative [degradation](degradation.md) mechanism of the library entry. The closed, oxygen-free cooling step ramps the medium down to the cooling end temperature (variable `T_cool_end`, 85 °C) before air is let in again. The oxidation peaks at that first air contact ([Worked example: cooling before air contact](degradation.md#worked-example-cooling-before-air-contact)). *New in 0.20.* |
| **Illustrative** | `Illustrative_Heatless_Dryer` | **Not a reproduction.** A heatless twin-tower air dryer on the library activated alumina: humid compressed air at 7 bar and 35 °C, and a purge of dry product at 1 bar. Dry air is N₂, and the water rate is an estimate. Refer to [Heatless Air Dryer](heatless-dryer.md) for the sources and the purge-ratio study. *New in 0.31.* |
| **Illustrative** | `Illustrative_Diluted_Bed` | **Not a reproduction.** The Ward 2022 100 ccm CO₂ breakthrough on activated carbon with the adsorbent diluted by 30 % glass beads by mass in a [mixed layer](mixed-layers.md) |
| **Other** | `FiveStepProductPurge` | A CO₂/N₂ VSA cycle with feed, blowdown, evacuation, pressurisation and product purge on a 13X-type isotherm. The feed is split into two sub-steps, so that one light-product connection pressurises and the other purges (six steps in the deck). It comes from an integration test, has no KPI configuration and has no literature source. Use it as a template, not as data |

Some decks also have the experimental curves digitised from their paper (the experimental-data section of the deck). These are the same data as in `core/data/`.

## Working with an example

```python
import skarstrom
from skarstrom import ureg as u

path = skarstrom.examples.Perez2019_A.copy_to(".")   # an editable copy
sim = skarstrom.Simulation(path)
print(sim.steps["Feed"])                  # the step's values, with units and string paths
sim.steps["Feed"].time = 80 * u.s
sim.run()
sim.save("Perez2019_A_80s.json")
```

The cycle templates in `data/cycles/` (breakthrough, 4-step VPSA with and without LPP, Skarstrom cycle, 6-step VPSA with rinse) are starting points for a new process in C++ (refer to [Cycles](cycles.md)).
