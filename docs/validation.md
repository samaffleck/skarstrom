<!-- GENERATED — do not edit. Built by scripts/docs/gen_validation_page.py from
     core/test/papers/validation_summary.json, which the paper tests in core/test/papers/ write.
     Regenerate: run the paper tests (ctest), then
     python scripts/docs/gen_validation_page.py --merge <build>/validation -->

# Validation

Skarstrom is checked against published adsorption studies by automated tests. Every comparison on this page is produced by a test in [`core/test/papers/`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers) that runs the bundled input deck, computes an explicit error metric against numbers transcribed from the paper (`reference_values.csv` in each paper folder) or digitised from its figures (`core/data/`), and writes the result to a machine-readable summary. This page is generated from that summary — it is never edited by hand. The simulated curves next to the published figures are on [Reproduced Figures](validation-figures.md).

**How to read the tables.**

- **Against** says what the reference is: an *experiment* (measured data — this is validation), the *paper model* (the authors' own simulation — a code-to-code comparison), or an isotherm fit.
- **NRMSE** is the root-mean-square difference between the simulated and the digitised outlet mole fraction, divided by the feed mole fraction of that component. **RMSE** on temperature is in kelvin. Purity and recovery errors are absolute, in percentage points (pp); productivity and breakthrough-time errors are relative.
- **Tolerance** is a regression bound set from the measured error of the current model, rounded up — not an acceptance criterion chosen in advance. A case "passes" when it reproduces its recorded error; a large tolerance means a large, documented disagreement, not a good fit. Rows marked *info* are recorded but not asserted (e.g. approximate values read from the paper text).
- Most input decks are *predictions* with the paper's published parameters. Two are calibrated, and their findings say so: Ward 2022 (fitted to the curves it is compared with) and Streb 2021 (calibrated on experiment A3, with a sampling line and per-experiment feed flows). Known causes of disagreement are listed per paper below and in each folder's README.

## Summary

173 cases from 24 publications; 717 asserted comparisons (0 outside their recorded tolerance) and 188 informational ones. Summary generated on 2026-12-31.

| Publication | Cases | Against | Comparisons | Median error | Worst error |
|---|---|---|---|---|---|
| [Arora & Hasan (2021)](#arora-hasan-2021) | 2 | paper model | 4 | 5.36 pp (abs. error) | 46.6 pp (abs. error) |
| [Casas et al. (2012) / Schell et al. (2012)](#casas-2012) | 4 | paper model, isotherm fit | 8 | 3.08 % (rel. error)<br/>0.595 % (max rel. error) | 17.2 % (rel. error)<br/>6.99 % (max rel. error) |
| [Ferré et al. (2026)](#ferre-2026) | 4 | paper model | 20 | 1.53 pp (abs. error)<br/>5.01 % (rel. error) | 14.3 pp (abs. error)<br/>61.4 % (rel. error) |
| [Haghpanah et al. (2013) / Glover et al. (2026)](#haghpanah-2013) | 7 | reference | 22 | 4.54e-4 (abs. error)<br/>0.62 pp (abs. error)<br/>2.28 % (rel. error) | 4.54e-4 (abs. error)<br/>2.13 pp (abs. error)<br/>4.49 % (rel. error) |
| [Nguyen et al. (2022)](#nguyen-2022) | 6 | experiment, paper model | 57 | 9.88 % (NRMSE)<br/>2.41 % (rel. error)<br/>1.72 K (RMSE)<br/>1.04 K (abs. error) | 23.9 % (NRMSE)<br/>12.6 % (rel. error)<br/>5.87 K (RMSE)<br/>3.8 K (abs. error) |
| [Nguyen et al. (2023)](#nguyen-2023) | 10 | experiment, paper model | 69 | 1.66 pp (abs. error)<br/>8.07 % (rel. error)<br/>0.244 bar (RMSE) | 5.65 pp (abs. error)<br/>15.9 % (rel. error)<br/>0.433 bar (RMSE) |
| [Nguyen et al. (2025)](#nguyen-2024) | 2 | experiment | 8 | 3.02 pp (abs. error)<br/>2.22 % (rel. error)<br/>0.232 bar (RMSE) | 10.2 pp (abs. error)<br/>19.7 % (rel. error)<br/>0.328 bar (RMSE) |
| [Estupiñan Perez et al. (2019)](#perez-2019) | 6 | experiment, paper model | 40 | 1.55 pp (abs. error)<br/>5.06 K (RMSE)<br/>10.7 % (NRMSE) | 6.76 pp (abs. error)<br/>7.09 K (RMSE)<br/>90.5 % (NRMSE) |
| [Streb & Mazzotti (2021)](#streb-2021) | 18 | experiment | 47 | 4.46 % (NRMSE)<br/>0.0361 % (rel. error)<br/>8.54 K (RMSE) | 50 % (NRMSE)<br/>15.6 % (rel. error)<br/>16.6 K (RMSE) |
| [Vysyaraju et al. (2024)](#vysyarajua-2024) | 3 | experiment, isotherm (derived), paper model | 7 | 1.89 % (rel. error)<br/>0.223 K (abs. error)<br/>1.96 pp (abs. error) | 3.92 % (rel. error)<br/>0.223 K (abs. error)<br/>32.5 pp (abs. error) |
| [Ward & Pini (2022)](#ward-2022) | 3 | experiment, paper model | 24 | 18.8 % (NRMSE)<br/>1.94 % (rel. error)<br/>0.481 K (RMSE) | 38.4 % (NRMSE)<br/>5.94 % (rel. error)<br/>1 K (RMSE) |
| [Ward & Pini (2022), PVSA](#ward-pini-2022) | 10 | paper model | 28 | 0.77 pp (abs. error)<br/>1.29 % (rel. error) | 3.42 pp (abs. error)<br/>3.81 % (rel. error) |
| [Ward & Pini (2024)](#ward-pini-2024) | 1 | paper model | 3 | 0.692 pp (abs. error)<br/>3.77 % (rel. error) | 1.14 pp (abs. error)<br/>3.77 % (rel. error) |
| [Halabi (2011)](#halabi-2011) | 2 | paper model | 15 | 0.61 pp (abs. error) | 1.95 pp (abs. error) |
| [Dolat et al. (2025)](#dolat-2025) | 5 | experiment, paper model, reference | 20 | 11 % (NRMSE)<br/>8.88 % (rel. error)<br/>2.54e-6 (abs. error) | 501 % (NRMSE)<br/>10.7 % (rel. error)<br/>0.0766 (abs. error) |
| [Fernández et al. (2015)](#fernandez-2015) | 7 | experiment, reference | 14 | 0.568 % (NRMSE)<br/>64.1 K (RMSE)<br/>3 (count) | 15 % (NRMSE)<br/>148 K (RMSE)<br/>3 (count) |
| [Stampi-Bombelli et al. (2020)](#stampi-bombelli-2020) | 2 | reference | 5 | 1.57 % (rel. error)<br/>0.0341 (abs. error)<br/>6.35 degC (abs. error) | 1.57 % (rel. error)<br/>0.2 (abs. error)<br/>6.35 degC (abs. error) |
| [Ferru et al. (2026)](#ferru-2026) | 4 | reference | 15 | 1.52 pp (abs. error)<br/>5.91 degC (abs. error)<br/>32.9 % (rel. error) | 3.61 pp (abs. error)<br/>6.04 degC (abs. error)<br/>1010 % (rel. error) |
| [Henrotin et al. (2024)](#henrotin-2024) | 9 | reference | 42 | 4.97 pp (abs. error)<br/>1.41 % (rel. error)<br/>1.93 K (RMSE)<br/>0.0188 mmol/g (abs. error)<br/>2.78 % (NRMSE) | 8.88 pp (abs. error)<br/>18.4 % (rel. error)<br/>7.03 K (RMSE)<br/>0.0275 mmol/g (abs. error)<br/>6.63 % (NRMSE) |
| [Luberti & Wright (2026)](#luberti-2026) | 28 | reference | 112 | 0.78 pp (abs. error)<br/>22.2 % (rel. error) | 26.2 pp (abs. error)<br/>35.4 % (rel. error) |
| [Schell et al. (2013)](#schell-2013) | 7 | experiment, paper model | 53 | 2.7 K (RMSE)<br/>0.0866 bar (abs. error)<br/>1.41 pp (abs. error) | 6.03 K (RMSE)<br/>1.48 bar (abs. error)<br/>6.28 pp (abs. error) |
| [Yáñez et al. (2020)](#yanez-2020) | 15 | experiment, paper model | 46 | 9.83 % (rel. error)<br/>4.39 % (NRMSE)<br/>0.364 K (RMSE)<br/>1.35 pp (abs. error) | 32.8 % (rel. error)<br/>22.4 % (NRMSE)<br/>0.555 K (RMSE)<br/>12.1 pp (abs. error) |
| [Ferreira et al. (2015)](#ferreira-2015) | 11 | experiment, paper model | 33 | 5.76 % (rel. error)<br/>0.116 pp (abs. error)<br/>0.0439 bar (RMSE) | 8.67 % (rel. error)<br/>0.895 pp (abs. error)<br/>0.0439 bar (RMSE) |
| [Ganesan & Grande (2026)](#ganesan-2026) | 7 | experiment, paper model, reference | 25 | 4.63 pp (abs. error)<br/>0.0564 pp (abs. error)<br/>1.69 % (rel. error)<br/>0.142 bar (abs. error)<br/>1.27 K (RMSE) | 6.29 pp (abs. error)<br/>0.139 pp (abs. error)<br/>10.6 % (rel. error)<br/>0.192 bar (abs. error)<br/>3.89 K (RMSE) |

## Arora & Hasan (2021) {#arora-hasan-2021}

A. Arora, M.M.F. Hasan, Flexible oxygen concentrators for medical applications, Scientific Reports 11 (2021) 14317. [doi:10.1038/s41598-021-93796-3](https://doi.org/10.1038/s41598-021-93796-3)

*System:* O2/N2 (air) on LiLSX, 4-step PSA and PVSA. *Compared against:* paper's optimised model results (Table 4).

**Findings.**

- O2 purity is within about 4 percentage points of Table 4, but recovery is far below the paper (4 % vs 30 % for PSA, 20 % vs 66 % for PVSA). This is an open disagreement, not a tuned result.
- The paper's recovery is a model value from an optimiser; the t1/t4 rows of the PSA column of Table 4 were lost in the text extraction (t1 = 3.0 s is an estimate). The isotherm form is the non-competitive dual-site Langmuir; the paper does not state whether its DSL is competitive, so it was left as is.
- The PSA deck now vents the depressurisation step counter-currently (feed end), as the paper states for every Table 4 case; it previously vented co-currently.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| LiLSX_PSA | O2 purity at cycle 50 | paper model | 90.08 % | 84.72 % | 5.36 pp abs. error | 6.5 pp | Table 4, PSA cycle with LiLSX adsorbent, column PC_O2 &gt;= 5 L/min, P_O2 &gt;= 85% |
| LiLSX_PSA | O2 recovery at cycle 50 | paper model | 7.344 % | 30.14 % | 22.8 pp abs. error | 30 pp | Table 4, PSA cycle with LiLSX adsorbent, column PC_O2 &gt;= 5 L/min, P_O2 &gt;= 85% |
| LiLSX_PVSA | O2 purity at cycle 50 | paper model | 93.84 % | 89.97 % | 3.87 pp abs. error | 4.7 pp | Table 4, PVSA cycle with LiLSX adsorbent, column PC_O2 &gt;= 5 L/min, P_O2 &gt;= 90% |
| LiLSX_PVSA | O2 recovery at cycle 50 | paper model | 18.94 % | 65.51 % | 46.6 pp abs. error | 53 pp | Table 4, PVSA cycle with LiLSX adsorbent, column PC_O2 &gt;= 5 L/min, P_O2 &gt;= 90% |

??? note "Notes on these comparisons"

    - paper's optimised model result (simulation, not experiment)
    - paper's optimised model result; recovery net of the O2 product recycled to purge and pressurisation

Input decks, assumptions and known discrepancies: [`core/test/papers/arora_hasan_2021/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/arora_hasan_2021/README.md).

## Casas et al. (2012) / Schell et al. (2012) {#casas-2012}

N. Casas, J. Schell, R. Pini, M. Mazzotti, Fixed bed adsorption of CO2/H2 mixtures on activated carbon: experiments and modeling, Adsorption 18 (2012) 143-161; J. Schell, N. Casas, R. Pini, M. Mazzotti, Pure and binary adsorption of CO2, H2, and N2 on activated carbon, Adsorption 18 (2012) 49-65. [doi:10.1007/s10450-012-9389-z](https://doi.org/10.1007/s10450-012-9389-z); [doi:10.1007/s10450-011-9382-y](https://doi.org/10.1007/s10450-011-9382-y)

*System:* CO2/H2 breakthrough on activated carbon AP3-60. *Compared against:* paper's simulated breakthrough times (Table 5); isotherm fits (Schell Table 3).

**Findings.**

- CO2 breakthrough times agree with the paper's simulated Table 5 values to 0.5-1.3 % for the 50/50 and 25/75 feeds and 13 % for 75/25; H2 breakthrough is 15-19 % early for the two CO2-lean feeds.
- Table 5 is the paper's simulation (feed velocity fitted per experiment, piping to the mass spectrometer modelled); adsim uses the 10 cm3/s set-point and no piping. The experimental curves (Figs. 4, 6) have not been digitised.
- The competitive Arrhenius-Sips isotherm reproduces the paper's per-temperature Sips fits (Schell et al., Table 3) to 7 % (CO2) and 0.6 % (H2).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Fig4_Reference_50_50_15bar_25C | H2 breakthrough time (y &gt; 0.002) | paper model | 101.8 s | 105 s | 3.08 % rel. error | 4.1 % | Casas et al. 2012, Table 5 (50/50, 25 C, 15 bar) |
| Fig4_Reference_50_50_15bar_25C | CO2 breakthrough time (y &gt; 0.002) | paper model | 449.7 s | 440 s | 2.21 % rel. error | 2.4 % | Casas et al. 2012, Table 5 (50/50, 25 C, 15 bar) |
| Fig4_Reference_50_50_15bar_25C | H2 breakthrough time vs experiment (approx.) | experiment | 101.8 s | 110 s | 7.48 % rel. error | info | Casas et al. 2012, Sect. 4.1 text (Fig. 4) |
| Fig6_25_75_15bar_25C | H2 breakthrough time (y &gt; 0.002) | paper model | 75.19 s | 80 s | 6.01 % rel. error | 7.6 % | Casas et al. 2012, Table 5 (25/75, 25 C, 15 bar) |
| Fig6_25_75_15bar_25C | CO2 breakthrough time (y &gt; 0.002) | paper model | 628.1 s | 610 s | 2.97 % rel. error | 3.6 % | Casas et al. 2012, Table 5 (25/75, 25 C, 15 bar) |
| Fig6_75_25_15bar_25C | H2 breakthrough time (y &gt; 0.002) | paper model | 152.4 s | 130 s | 17.2 % rel. error | 21 % | Casas et al. 2012, Table 5 (75/25, 25 C, 15 bar) |
| Fig6_75_25_15bar_25C | CO2 breakthrough time (y &gt; 0.002) | paper model | 360.6 s | 320 s | 12.7 % rel. error | 15 % | Casas et al. 2012, Table 5 (75/25, 25 C, 15 bar) |
| Isotherm_Table3 | CO2 loading vs Table 3 Sips (25-140 C, 0.5-40 bar), max deviation | isotherm fit | — | — | 6.99 % max rel. error | 8 % | Schell et al. 2012, Table 3 |
| Isotherm_Table3 | H2 loading vs Table 3 Sips (25-65 C, 0.5-40 bar), max deviation | isotherm fit | — | — | 0.595 % max rel. error | 2 % | Schell et al. 2012, Table 3 |

??? note "Notes on these comparisons"

    - paper's SIMULATED breakthrough time; Sect. 4.4 defines breakthrough as the time the outlet mole fraction first exceeds 0.002. The paper's model also simulates the piping between column and MS (Sect. 3.2); adsim does not
    - paper's simulated breakthrough time (y &gt; 0.002), see note above
    - approximate experimental value: 'the temperature peak at 110 cm is measured at about 110 s, which corresponds to the H2 breakthrough time observed in Fig. 4'; text value is approximate ('about 110 s')
    - ArrheniusSipsIsotherm with the casas_2012.h constants vs the paper's per-temperature Sips fits

Input decks, assumptions and known discrepancies: [`core/test/papers/casas_2012/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/casas_2012/README.md).

## Ferré et al. (2026) {#ferre-2026}

A. Ferré, C. Wedler, A. Ward, J. Burger, R. Pini, C. Petit, Co-production of high-purity carbon dioxide and methane via a single-bed pressure-vacuum swing adsorption process, Separation and Purification Technology 406 (2026) 138821. [doi:10.1016/j.seppur.2026.138821](https://doi.org/10.1016/j.seppur.2026.138821)

*System:* CO2/CH4 (biogas) 4-step PVSA, four adsorbents. *Compared against:* paper's optimised detailed-model results (Table 5).

**Findings.**

- Product purities agree with Table 5 within 0.1-1.8 percentage points and CO2 recovery within 0.6-3 pp; CH4 recovery is 5-7 pp low for the zeolites and 11 pp high for MIL-160(Al), whose CH4 productivity is 59 % high.
- The decks now use the extended (competitive) DSL isotherm the paper states (Sect. 3.1); they previously used the non-competitive form. adsim uses a constant LDF coefficient and a single heat of adsorption per component instead of the paper's loading-dependent forms.
- Specific energy is not compared: the decks drive the pressure steps with pressure boundary conditions, not pump models.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| MIL160Al | CO2 purity (heavy product) | paper model | 96.79 % | 95 % | 1.79 pp abs. error | 2.3 pp | Table 5, MIL-160(Al), recovery-recovery case, first row |
| MIL160Al | CO2 recovery | paper model | 85.48 % | 94.1 % | 8.62 pp abs. error | 11 pp | Table 5, MIL-160(Al), recovery-recovery case, first row |
| MIL160Al | CH4 purity (light product) | paper model | 93.7 % | 97.6 % | 3.9 pp abs. error | 4.9 pp | Table 5, MIL-160(Al), recovery-recovery case, first row |
| MIL160Al | CH4 recovery | paper model | 50.15 % | 35.8 % | 14.3 pp abs. error | 18 pp | Table 5, MIL-160(Al), recovery-recovery case, first row |
| MIL160Al | CH4 productivity | paper model | 1.453 mol/(m3 s) | 0.9 mol/(m3 s) | 61.4 % rel. error | 77 % | Table 5, MIL-160(Al), recovery-recovery case, first row |
| NaY_F | CO2 purity (heavy product) | paper model | 95.77 % | 95.1 % | 0.673 pp abs. error | 0.84 pp | Table 5, NaY (F), recovery-recovery (Re_CO2-Re_CH4) case, first row |
| NaY_F | CO2 recovery | paper model | 96.01 % | 97.8 % | 1.79 pp abs. error | 2.3 pp | Table 5, NaY (F), recovery-recovery case, first row |
| NaY_F | CH4 purity (light product) | paper model | 97.81 % | 98.8 % | 0.99 pp abs. error | 1.3 pp | Table 5, NaY (F), recovery-recovery case, first row |
| NaY_F | CH4 recovery | paper model | 66.22 % | 66 % | 0.221 pp abs. error | 0.28 pp | Table 5, NaY (F), recovery-recovery case, first row |
| NaY_F | CH4 productivity | paper model | 3.182 mol/(m3 s) | 3.2 mol/(m3 s) | 0.574 % rel. error | 0.88 % | Table 5, NaY (F), recovery-recovery case, first row |
| NaY_W | CO2 purity (heavy product) | paper model | 95.08 % | 95 % | 0.0795 pp abs. error | 0.13 pp | Table 5, NaY (W), recovery-recovery case, first row |
| NaY_W | CO2 recovery | paper model | 92.69 % | 95.9 % | 3.21 pp abs. error | 4.1 pp | Table 5, NaY (W), recovery-recovery case, first row |
| NaY_W | CH4 purity (light product) | paper model | 95.97 % | 97.6 % | 1.63 pp abs. error | 2.1 pp | Table 5, NaY (W), recovery-recovery case, first row |
| NaY_W | CH4 recovery | paper model | 63.95 % | 65.4 % | 1.45 pp abs. error | 1.9 pp | Table 5, NaY (W), recovery-recovery case, first row |
| NaY_W | CH4 productivity | paper model | 2.945 mol/(m3 s) | 3.1 mol/(m3 s) | 5.01 % rel. error | 6.3 % | Table 5, NaY (W), recovery-recovery case, first row |
| Zeolite13X | CO2 purity (heavy product) | paper model | 94.68 % | 95 % | 0.323 pp abs. error | 0.41 pp | Table 5, 13X, recovery-recovery case, first row |
| Zeolite13X | CO2 recovery | paper model | 93 % | 95.9 % | 2.9 pp abs. error | 3.7 pp | Table 5, 13X, recovery-recovery case, first row |
| Zeolite13X | CH4 purity (light product) | paper model | 96.47 % | 98 % | 1.53 pp abs. error | 2 pp | Table 5, 13X, recovery-recovery case, first row |
| Zeolite13X | CH4 recovery | paper model | 47.08 % | 48.6 % | 1.52 pp abs. error | 2 pp | Table 5, 13X, recovery-recovery case, first row |
| Zeolite13X | CH4 productivity | paper model | 1.207 mol/(m3 s) | 1.3 mol/(m3 s) | 7.16 % rel. error | 9 % | Table 5, 13X, recovery-recovery case, first row |

??? note "Notes on these comparisons"

    - paper's detailed-model result
    - CH4 per bed volume per cycle time
    - paper's optimised detailed-model result (simulation)
    - CH4 produced per bed volume per total cycle time (Sect. 4.2)

Input decks, assumptions and known discrepancies: [`core/test/papers/ferre_2026/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ferre_2026/README.md).

## Haghpanah et al. (2013) / Glover et al. (2026) {#haghpanah-2013}

R. Haghpanah, A. Majumder, R. Nilam, A. Rajendran, S. Farooq, I.A. Karimi, M. Amanullah, Multiobjective optimization of a four-step adsorption process for postcombustion CO2 capture via finite volume simulation, Industrial & Engineering Chemistry Research 52 (2013) 4249-4265; A. Glover, M. M. Papathanasiou, R. Pini, Accelerating simulation and optimisation of cyclic adsorption processes with differentiable programming, arXiv:2606.21523 (2026). [doi:10.1021/ie302658y](https://doi.org/10.1021/ie302658y)

*System:* CO2/N2 4-step PVSA on zeolite 13X (pressurisation, adsorption, forward blowdown, reverse evacuation). *Compared against:* paper's own model results (Sect. 6.1, Table 6); Glover et al.'s re-implementation of the same model (Table 4) and its CSS multiplier.

**Findings.**

- On the five minimum-energy designs of Table 6, CO2 purity and recovery agree with Glover et al.'s verification runs within 1.6 percentage points and the productivity within 3.4 %. The specific energy is 0.7-6 % above Haghpanah's Table 6 for evacuation pressures of 0.05-0.1 bar but 12 % above at 0.02-0.03 bar, where nearly all of it is vacuum work.
- The energy gap and the Sect. 6.1 purity (79.7 % against 88.74 %; recovery matches within 1.6 pp) are open. Grid, heat-of-adsorption value and convention, wall heat transfer and dispersion closure move them by under 0.3 pp or 1 %; the unit basis of q* in the paper's loading-dependent LDF coefficient (Eq. 40) moves the energy into agreement only at the cost of the Sect. 6.1 recovery (README).
- The dominant multiplier of the cycle map at Glover et al.'s benchmark design, fitted from the decay of the end-of-cycle state change on 10 cells, is 0.9513 against Glover's 0.9509.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Fig5Benchmark | Dominant CSS multiplier (fitted decay) | reference | 0.9514 | 0.9509 | 4.54e-4 abs. error | 0.0015 | Glover et al. 2026, p. 27 |
| Fig5Benchmark | Dominant CSS multiplier (engine rate, median) | reference | 0.9514 | 0.9509 | 4.73e-4 abs. error | info | Glover et al. 2026, p. 27 |
| Fig5Benchmark | Cycles to a 1e-5 state change, N2 start | reference | 108 cycles | 115 cycles | 6.09 % rel. error | info | Glover et al. 2026, pp. 23-24 |
| Fig5Benchmark | Cycles to a 1e-5 state change, feed start | reference | 66 cycles | 82 cycles | 19.5 % rel. error | info | Glover et al. 2026, pp. 23-24 |
| PL002 | Energy vs Haghpanah Table 6 | reference | 165.4 kWh/t | 149 kWh/t | 11.1 % rel. error | info | Haghpanah et al. 2013, Table 6, P_L = 0.02 bar |
| PL002 | CO2 purity vs Glover | reference | 91.15 % | 90.6 % | 0.55 pp abs. error | 0.7 pp | Glover et al. 2026, Table 4, this work |
| PL002 | CO2 recovery vs Glover | reference | 87.27 % | 89.4 % | 2.13 pp abs. error | 2.8 pp | Glover et al. 2026, Table 4, this work |
| PL002 | Productivity vs Glover | reference | 0.2859 mol/(m3 s) | 0.297 mol/(m3 s) | 3.74 % rel. error | 4.8 % | Glover et al. 2026, Table 4, this work |
| PL002 | Productivity vs Glover Ref. | reference | 0.2859 mol/(m3 s) | 0.312 mol/(m3 s) | 8.37 % rel. error | info | Glover et al. 2026, Table 4, Ref. |
| PL002 | Energy vs Glover | reference | 165.4 kWh/t | 143.6 kWh/t | 15.2 % rel. error | info | Glover et al. 2026, Table 4, this work |
| PL002 | Productivity vs Haghpanah | reference | 0.4538 mol/(m3 adsorbent s) | 0.49 mol/(m3 adsorbent s) | 7.39 % rel. error | info | Haghpanah et al. 2013, Conclusions, p. 4262 |
| PL003 | Energy vs Haghpanah Table 6 | reference | 224.3 kWh/t | 201.5 kWh/t | 11.3 % rel. error | info | Haghpanah et al. 2013, Table 6, P_L = 0.03 bar |
| PL003 | CO2 purity vs Glover | reference | 91.22 % | 90.6 % | 0.62 pp abs. error | 0.79 pp | Glover et al. 2026, Table 4, this work |
| PL003 | CO2 recovery vs Glover | reference | 88.61 % | 90.7 % | 2.09 pp abs. error | 2.8 pp | Glover et al. 2026, Table 4, this work |
| PL003 | Productivity vs Glover | reference | 0.4852 mol/(m3 s) | 0.508 mol/(m3 s) | 4.49 % rel. error | 5.8 % | Glover et al. 2026, Table 4, this work |
| PL003 | Productivity vs Glover Ref. | reference | 0.4852 mol/(m3 s) | 0.512 mol/(m3 s) | 5.24 % rel. error | info | Glover et al. 2026, Table 4, Ref. |
| PL003 | Energy vs Glover | reference | 224.3 kWh/t | 194.5 kWh/t | 15.3 % rel. error | info | Glover et al. 2026, Table 4, this work |
| PL005 | Energy vs Haghpanah Table 6 | reference | 318.1 kWh/t | 298.9 kWh/t | 6.41 % rel. error | info | Haghpanah et al. 2013, Table 6, P_L = 0.05 bar |
| PL005 | CO2 purity vs Glover | reference | 90.13 % | 90.3 % | 0.166 pp abs. error | 0.21 pp | Glover et al. 2026, Table 4, this work |
| PL005 | CO2 recovery vs Glover | reference | 90.09 % | 90.9 % | 0.805 pp abs. error | 1.1 pp | Glover et al. 2026, Table 4, this work |
| PL005 | Productivity vs Glover | reference | 0.3254 mol/(m3 s) | 0.333 mol/(m3 s) | 2.28 % rel. error | 3 % | Glover et al. 2026, Table 4, this work |
| PL005 | Productivity vs Glover Ref. | reference | 0.3254 mol/(m3 s) | 0.348 mol/(m3 s) | 6.49 % rel. error | info | Glover et al. 2026, Table 4, Ref. |
| PL005 | Energy vs Glover | reference | 318.1 kWh/t | 289.3 kWh/t | 9.95 % rel. error | info | Glover et al. 2026, Table 4, this work |
| PL007 | Energy vs Haghpanah Table 6 | reference | 403.8 kWh/t | 388.7 kWh/t | 3.89 % rel. error | 4.9 % | Haghpanah et al. 2013, Table 6, P_L = 0.07 bar |
| PL007 | CO2 purity vs Glover | reference | 91 % | 91 % | 0.00493 pp abs. error | 0.067 pp | Glover et al. 2026, Table 4, this work |
| PL007 | CO2 recovery vs Glover | reference | 90.18 % | 91.4 % | 1.22 pp abs. error | 1.6 pp | Glover et al. 2026, Table 4, this work |
| PL007 | Productivity vs Glover | reference | 0.6796 mol/(m3 s) | 0.704 mol/(m3 s) | 3.46 % rel. error | 4.5 % | Glover et al. 2026, Table 4, this work |
| PL007 | Productivity vs Glover Ref. | reference | 0.6796 mol/(m3 s) | 0.688 mol/(m3 s) | 1.22 % rel. error | 1.7 % | Glover et al. 2026, Table 4, Ref. |
| PL007 | Energy vs Glover | reference | 403.8 kWh/t | 373.2 kWh/t | 8.2 % rel. error | info | Glover et al. 2026, Table 4, this work |
| PL010 | Energy vs Haghpanah Table 6 | reference | 506.2 kWh/t | 499.6 kWh/t | 1.31 % rel. error | 1.7 % | Haghpanah et al. 2013, Table 6, P_L = 0.1 bar |
| PL010 | CO2 purity vs Glover | reference | 91.36 % | 91.8 % | 0.443 pp abs. error | 0.55 pp | Glover et al. 2026, Table 4, this work |
| PL010 | CO2 recovery vs Glover | reference | 90.8 % | 91.1 % | 0.302 pp abs. error | 0.41 pp | Glover et al. 2026, Table 4, this work |
| PL010 | Productivity vs Glover | reference | 0.7087 mol/(m3 s) | 0.721 mol/(m3 s) | 1.7 % rel. error | 2.2 % | Glover et al. 2026, Table 4, this work |
| PL010 | Productivity vs Glover Ref. | reference | 0.7087 mol/(m3 s) | 0.694 mol/(m3 s) | 2.13 % rel. error | 2.7 % | Glover et al. 2026, Table 4, Ref. |
| PL010 | Energy vs Glover | reference | 506.2 kWh/t | 486.8 kWh/t | 3.98 % rel. error | 5.1 % | Glover et al. 2026, Table 4, this work |
| Sec61 | CO2 purity | reference | 79.45 % | 88.74 % | 9.29 pp abs. error | info | Haghpanah et al. 2013, Sect. 6.1, p. 4257 |
| Sec61 | CO2 recovery | reference | 36.5 % | 35.83 % | 0.67 pp abs. error | 0.8 pp | Haghpanah et al. 2013, Sect. 6.1, p. 4257 |

??? note "Notes on these comparisons"

    - dominant Floquet multiplier of the cycle map at the Figure 5 design, Glover's model on 10 cells; least-squares slope of ln(state change) over the geometric window, N2-saturated start
    - dominant Floquet multiplier of the cycle map at the Figure 5 design, Glover's model on 10 cells; median of the CSS check's fitted convergence rate over the window; spread 0.000867
    - successive substitution to a 1e-5 relative state change, bed saturated with N2; engine state-change norm, not Glover's max norm
    - successive substitution to a 1e-5 relative state change, bed saturated with feed gas; engine state-change norm, not Glover's max norm
    - minimum-energy point of the fixed-P_L Pareto front; paper model on 30 cells
    - Glover's model (constant LDF 26.25 1/s, 10 cells) on Haghpanah's design; printed as the fraction 0.906
    - Glover's model on Haghpanah's design; printed as the fraction 0.894
    - per column volume; per column volume
    - per column volume; not printed in Haghpanah et al. 2013; per column volume; Glover's reference value, not printed by Haghpanah
    - Glover's model on Haghpanah's design
    - per volume of adsorbent; at 149 kWh/t, P_L = 0.02 bar; per adsorbent volume (1 - eps) A L
    - Glover's model on Haghpanah's design; printed as the fraction 0.906
    - Glover's model on Haghpanah's design; printed as the fraction 0.907
    - Glover's model on Haghpanah's design; printed as the fraction 0.903
    - Glover's model on Haghpanah's design; printed as the fraction 0.909
    - Glover's model on Haghpanah's design; printed as the fraction 0.910
    - Glover's model on Haghpanah's design; printed as the fraction 0.914
    - Glover's model on Haghpanah's design; printed as the fraction 0.918
    - Glover's model on Haghpanah's design; printed as the fraction 0.911
    - paper model, WENO on 1000 cells, 500 cycles; design of Table 4

Input decks, assumptions and known discrepancies: [`core/test/papers/haghpanah_2013/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/haghpanah_2013/README.md).

## Nguyen et al. (2022) {#nguyen-2022}

T.T.T. Nguyen, J.-B. Lin, G.K.H. Shimizu, A. Rajendran, Separation of CO2 and N2 on a hydrophobic metal organic framework CALF-20, Chemical Engineering Journal 442 (2022) 136263. [doi:10.1016/j.cej.2022.136263](https://doi.org/10.1016/j.cej.2022.136263)

*System:* CO2/He and CO2/N2 breakthrough on CALF-20 (six runs of Figs. 4 and 5). *Compared against:* measured markers re-digitised from Figs. 4 and 5 (outlet y_CO2, y_N2, thermocouple); the paper's model curves (code to code); the CO2 loadings of each run's mass balance (thesis Table A2.1).

**Findings.**

- Source of record: Chapter 2 of the first author's PhD thesis (University of Alberta, 2021) and the paper's open SI; the published text is closed access. The paper's solver (its ref. [109], Haghpanah et al. 2013) holds the wall ends at ambient, and the SI gives the pellets as 1.0 mm cylinders, 1-3 mm long. The decks now use these (wall ends fixed at ambient; particle diameter 1.2 mm = 6V/S) and the paper's constant viscosity.
- With the paper's parameters (nothing fitted), the CO2 fronts are +6.0, +4.1, +12.6 % (Fig. 4: 100, 70, 50 % CO2 in He) and -4.5, +8.6, -8.1 % (Fig. 5: 30, 15, 5 % in N2) from the measurements; the paper's own model is +7.6, +5.0, +15.4, -9.6, +10.0, -5.8 %. Code to code the fronts agree with the paper's model within 0.8-2.8 %; the remaining Fig. 4 gap is the paper's single molecular diffusivity (the engine uses one per component).
- The wall-end condition explained the Fig. 4 temperature excess: the peaks are now +0.7 to +3.7 K from the measurement and within 0.1-1.8 K of the paper's model (was +3.6 to +6.8 K). The Fig. 5 peaks of the 30 % and 15 % feeds are 2.7-3.7 K low against both (open item). The isotherm is 1.2-5.2 % above five of the six measured loadings.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Fig4_100pct | outlet y_CO2 | experiment | curve | digitised data | 23.9 % NRMSE | 27 % | Fig. 4 (measured markers, re-digitised) |
| Fig4_100pct | CO2 front time (y_CO2 = y_feed/2) | experiment | 1230 s | 1160 s | 6.03 % rel. error | 6.7 % | Fig. 4 (measured markers, re-digitised) |
| Fig4_100pct | thermocouple T (1.82 cm from the outlet) | experiment | curve | digitised data | 5.87 K RMSE | 6.5 K | Fig. 4 (measured markers, re-digitised) |
| Fig4_100pct | thermocouple peak T | experiment | 329.1 K | 325.4 K | 3.67 K abs. error | 4.1 K | Fig. 4 (measured markers, re-digitised) |
| Fig4_100pct | outlet y_CO2 vs paper model | paper model | curve | digitised data | 10.4 % NRMSE | 12 % | Fig. 4 (paper's model curve, digitised) |
| Fig4_100pct | CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 1230 s | 1258 s | 2.23 % rel. error | 2.5 % | Fig. 4 (paper's model curve, digitised) |
| Fig4_100pct | thermocouple T vs paper model | paper model | curve | digitised data | 1.72 K RMSE | 1.9 K | Fig. 4 (paper's model curve, digitised) |
| Fig4_100pct | thermocouple peak T vs paper model | paper model | 329.1 K | 327.3 K | 1.78 K abs. error | 2 K | Fig. 4 (paper's model curve, digitised) |
| Fig4_100pct | CO2 loading at the feed (isotherm) | experiment | 3.01 mol/kg | 2.945 mol/kg | 2.21 % rel. error | 2.5 % | thesis Table A2.1 (SI Table S1) |
| Fig4_50pct | outlet y_CO2 | experiment | curve | digitised data | 17.3 % NRMSE | 20 % | Fig. 4 (measured markers, re-digitised) |
| Fig4_50pct | CO2 front time (y_CO2 = y_feed/2) | experiment | 2384 s | 2116 s | 12.6 % rel. error | 14 % | Fig. 4 (measured markers, re-digitised) |
| Fig4_50pct | thermocouple T (1.82 cm from the outlet) | experiment | curve | digitised data | 4.54 K RMSE | 5 K | Fig. 4 (measured markers, re-digitised) |
| Fig4_50pct | thermocouple peak T | experiment | 315.1 K | 314.5 K | 0.668 K abs. error | 0.74 K | Fig. 4 (measured markers, re-digitised) |
| Fig4_50pct | outlet y_CO2 vs paper model | paper model | curve | digitised data | 4.11 % NRMSE | 4.6 % | Fig. 4 (paper's model curve, digitised) |
| Fig4_50pct | CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 2384 s | 2441 s | 2.35 % rel. error | 2.6 % | Fig. 4 (paper's model curve, digitised) |
| Fig4_50pct | thermocouple T vs paper model | paper model | curve | digitised data | 1.05 K RMSE | 1.2 K | Fig. 4 (paper's model curve, digitised) |
| Fig4_50pct | thermocouple peak T vs paper model | paper model | 315.1 K | 315 K | 0.102 K abs. error | 0.2 K | Fig. 4 (paper's model curve, digitised) |
| Fig4_50pct | CO2 loading at the feed (isotherm) | experiment | 2.641 mol/kg | 2.51 mol/kg | 5.23 % rel. error | 5.8 % | thesis Table A2.1 (SI Table S1) |
| Fig4_70pct | outlet y_CO2 | experiment | curve | digitised data | 9.84 % NRMSE | 11 % | Fig. 4 (measured markers, re-digitised) |
| Fig4_70pct | CO2 front time (y_CO2 = y_feed/2) | experiment | 1733 s | 1664 s | 4.13 % rel. error | 4.6 % | Fig. 4 (measured markers, re-digitised) |
| Fig4_70pct | thermocouple T (1.82 cm from the outlet) | experiment | curve | digitised data | 3.84 K RMSE | 4.3 K | Fig. 4 (measured markers, re-digitised) |
| Fig4_70pct | thermocouple peak T | experiment | 320.8 K | 320.1 K | 0.708 K abs. error | 0.78 K | Fig. 4 (measured markers, re-digitised) |
| Fig4_70pct | outlet y_CO2 vs paper model | paper model | curve | digitised data | 2.25 % NRMSE | 2.5 % | Fig. 4 (paper's model curve, digitised) |
| Fig4_70pct | CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 1733 s | 1747 s | 0.812 % rel. error | 0.9 % | Fig. 4 (paper's model curve, digitised) |
| Fig4_70pct | thermocouple T vs paper model | paper model | curve | digitised data | 1.24 K RMSE | 1.4 K | Fig. 4 (paper's model curve, digitised) |
| Fig4_70pct | thermocouple peak T vs paper model | paper model | 320.8 K | 320.6 K | 0.183 K abs. error | 0.2 K | Fig. 4 (paper's model curve, digitised) |
| Fig4_70pct | CO2 loading at the feed (isotherm) | experiment | 2.81 mol/kg | 2.744 mol/kg | 2.4 % rel. error | 2.7 % | thesis Table A2.1 (SI Table S1) |
| Fig5_15pct | outlet y_CO2 | experiment | curve | digitised data | 17 % NRMSE | 19 % | Fig. 5 (measured markers, re-digitised) |
| Fig5_15pct | CO2 front time (y_CO2 = y_feed/2) | experiment | 3322 s | 3059 s | 8.6 % rel. error | 9.5 % | Fig. 5 (measured markers, re-digitised) |
| Fig5_15pct | thermocouple T (1.82 cm from the outlet) | experiment | curve | digitised data | 2.03 K RMSE | 2.3 K | Fig. 5 (measured markers, re-digitised) |
| Fig5_15pct | thermocouple peak T | experiment | 307.2 K | 309.9 K | 2.63 K abs. error | 3 K | Fig. 5 (measured markers, re-digitised) |
| Fig5_15pct | outlet y_N2 | experiment | curve | digitised data | 0.0412 RMSE | 0.046 | Fig. 5 (measured markers, re-digitised) |
| Fig5_15pct | outlet y_CO2 vs paper model | paper model | curve | digitised data | 9.15 % NRMSE | 10 % | Fig. 5 (paper's model curve, digitised) |
| Fig5_15pct | CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 3322 s | 3364 s | 1.24 % rel. error | 1.4 % | Fig. 5 (paper's model curve, digitised) |
| Fig5_15pct | thermocouple T vs paper model | paper model | curve | digitised data | 3.48 K RMSE | 3.9 K | Fig. 5 (paper's model curve, digitised) |
| Fig5_15pct | thermocouple peak T vs paper model | paper model | 307.2 K | 309.9 K | 2.7 K abs. error | 3 K | Fig. 5 (paper's model curve, digitised) |
| Fig5_15pct | CO2 loading at the feed (isotherm) | experiment | 2.152 mol/kg | 2.101 mol/kg | 2.41 % rel. error | 2.7 % | thesis Table A2.1 (SI Table S1) |
| Fig5_30pct | outlet y_CO2 | experiment | curve | digitised data | 9.88 % NRMSE | 11 % | Fig. 5 (measured markers, re-digitised) |
| Fig5_30pct | CO2 front time (y_CO2 = y_feed/2) | experiment | 1757 s | 1839 s | 4.44 % rel. error | 5 % | Fig. 5 (measured markers, re-digitised) |
| Fig5_30pct | thermocouple T (1.82 cm from the outlet) | experiment | curve | digitised data | 3.86 K RMSE | 4.3 K | Fig. 5 (measured markers, re-digitised) |
| Fig5_30pct | thermocouple peak T | experiment | 319.1 K | 322.8 K | 3.7 K abs. error | 4.2 K | Fig. 5 (measured markers, re-digitised) |
| Fig5_30pct | outlet y_N2 | experiment | curve | digitised data | 0.0907 RMSE | 0.1 | Fig. 5 (measured markers, re-digitised) |
| Fig5_30pct | outlet y_CO2 vs paper model | paper model | curve | digitised data | 10.4 % NRMSE | 12 % | Fig. 5 (paper's model curve, digitised) |
| Fig5_30pct | CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 1757 s | 1708 s | 2.88 % rel. error | 3.2 % | Fig. 5 (paper's model curve, digitised) |
| Fig5_30pct | thermocouple T vs paper model | paper model | curve | digitised data | 5.7 K RMSE | 6.3 K | Fig. 5 (paper's model curve, digitised) |
| Fig5_30pct | thermocouple peak T vs paper model | paper model | 319.1 K | 322.9 K | 3.8 K abs. error | 4.3 K | Fig. 5 (paper's model curve, digitised) |
| Fig5_30pct | CO2 loading at the feed (isotherm) | experiment | 2.42 mol/kg | 2.392 mol/kg | 1.18 % rel. error | 1.4 % | thesis Table A2.1 (SI Table S1) |
| Fig5_5pct | outlet y_CO2 | experiment | curve | digitised data | 8.37 % NRMSE | 9.2 % | Fig. 5 (measured markers, re-digitised) |
| Fig5_5pct | CO2 front time (y_CO2 = y_feed/2) | experiment | 7219 s | 7849 s | 8.03 % rel. error | 8.9 % | Fig. 5 (measured markers, re-digitised) |
| Fig5_5pct | thermocouple T (1.82 cm from the outlet) | experiment | curve | digitised data | 1.13 K RMSE | 1.3 K | Fig. 5 (measured markers, re-digitised) |
| Fig5_5pct | thermocouple peak T | experiment | 301.2 K | 300.7 K | 0.436 K abs. error | 0.47 K | Fig. 5 (measured markers, re-digitised) |
| Fig5_5pct | outlet y_N2 | experiment | curve | digitised data | 0.0263 RMSE | 0.029 | Fig. 5 (measured markers, re-digitised) |
| Fig5_5pct | outlet y_CO2 vs paper model | paper model | curve | digitised data | 13.9 % NRMSE | 16 % | Fig. 5 (paper's model curve, digitised) |
| Fig5_5pct | CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 7219 s | 7397 s | 2.41 % rel. error | 2.7 % | Fig. 5 (paper's model curve, digitised) |
| Fig5_5pct | thermocouple T vs paper model | paper model | curve | digitised data | 0.722 K RMSE | 0.8 K | Fig. 5 (paper's model curve, digitised) |
| Fig5_5pct | thermocouple peak T vs paper model | paper model | 301.2 K | 300.1 K | 1.04 K abs. error | 1.2 K | Fig. 5 (paper's model curve, digitised) |
| Fig5_5pct | CO2 loading at the feed (isotherm) | experiment | 1.493 mol/kg | 1.514 mol/kg | 1.38 % rel. error | 1.6 % | thesis Table A2.1 (SI Table S1) |

??? note "Notes on these comparisons"

    - RMSE over 13 digitised points; normalised by 1 -
    - first time the curve reaches 0.5 (reference time interpolated from the digitised points)
    - RMSE over 25 digitised points
    - highest digitised marker
    - RMSE over 15 digitised points; normalised by 1 -
    - RMSE over 32 digitised points
    - measured by the run's mass balance
    - RMSE over 64 digitised points; normalised by 0.5 -
    - first time the curve reaches 0.25 (reference time interpolated from the digitised points)
    - RMSE over 31 digitised points
    - RMSE over 24 digitised points; normalised by 0.5 -
    - RMSE over 30 digitised points
    - RMSE over 70 digitised points; normalised by 0.7 -
    - first time the curve reaches 0.35 (reference time interpolated from the digitised points)
    - RMSE over 34 digitised points
    - RMSE over 22 digitised points; normalised by 0.7 -
    - RMSE over 35 digitised points
    - RMSE over 45 digitised points; normalised by 0.15 -
    - first time the curve reaches 0.075 (reference time interpolated from the digitised points)
    - RMSE over 38 digitised points
    - RMSE over 28 digitised points
    - RMSE over 31 digitised points; normalised by 0.15 -
    - RMSE over 37 digitised points
    - RMSE over 26 digitised points; normalised by 0.3 -
    - first time the curve reaches 0.15 (reference time interpolated from the digitised points)
    - RMSE over 29 digitised points
    - RMSE over 14 digitised points
    - RMSE over 32 digitised points; normalised by 0.3 -
    - RMSE over 49 digitised points
    - RMSE over 81 digitised points; normalised by 0.05 -
    - first time the curve reaches 0.025 (reference time interpolated from the digitised points)
    - RMSE over 69 digitised points
    - RMSE over 48 digitised points
    - RMSE over 16 digitised points; normalised by 0.05 -
    - RMSE over 23 digitised points

Input decks, assumptions and known discrepancies: [`core/test/papers/nguyen_2022/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/nguyen_2022/README.md).

## Nguyen et al. (2023) {#nguyen-2023}

T.T.T. Nguyen, G.K.H. Shimizu, A. Rajendran, CO2/N2 separation by vacuum swing adsorption using a metal-organic framework, CALF-20: Multi-objective optimization and experimental validation, Chemical Engineering Journal 452 (2023) 139550. [doi:10.1016/j.cej.2022.139550](https://doi.org/10.1016/j.cej.2022.139550)

*System:* CO2/N2 VSA on CALF-20 (4-step and LPP). *Compared against:* experimental and model purity/recovery/productivity (Table 2).

**Findings.**

- Four-step cycles (I-V): CO2 purity within 0.8-3.7 pp and recovery within 1.4-2.8 pp of the experiments; productivity 7-11 % low.
- LPP cycles (VI-X): purity within 0.1-2.3 pp; recovery 2.9-5.7 pp high (6.3-8.0 pp before 2026-12). The earlier excess came from the deck's Feed 1 vent, which had no check valve and back-fed ambient N2 for more than half of the light product; the rig's column pressure falls in that step instead (SI Figs. S7-S9). The decks now have check-valved vents and a molar feed; the rest of the excess follows the deck's LPP draw, larger than the rig's (README attribution).
- Gas is held in the bed voids only, as in SI Table S2. The column pressure over the CSS cycle (SI Figs. S1-S9, digitised) agrees in its levels; its RMSE of 0.14-0.43 bar is a timing offset of the step times. Only the SI was read here: Table 1 and Table 2 values of the main text are not re-checked (README open items).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| ExperimentI | CO2 purity vs experiment | experiment | 96.04 % | 97.7 % | 1.66 pp abs. error | 1.9 pp | Table 2, Exp. I, Experimental Pu |
| ExperimentI | CO2 recovery vs experiment | experiment | 69.62 % | 66.9 % | 2.72 pp abs. error | 3.2 pp | Table 2, Exp. I, Experimental Re |
| ExperimentI | CO2 productivity vs experiment | experiment | 0.603 mol CO2/(m3 s) | 0.65 mol CO2/(m3 s) | 7.23 % rel. error | 8.2 % | Table 2, Exp. I, Experimental Pr |
| ExperimentI | CO2 purity vs paper model | paper model | 96.04 % | 96.7 % | 0.659 pp abs. error | 0.76 pp | Table 2, Exp. I, Model Pu |
| ExperimentI | CO2 recovery vs paper model | paper model | 69.62 % | 70.1 % | 0.481 pp abs. error | 0.53 pp | Table 2, Exp. I, Model Re |
| ExperimentI | CO2 productivity vs paper model | paper model | 0.603 mol CO2/(m3 s) | 0.63 mol CO2/(m3 s) | 4.28 % rel. error | 4.9 % | Table 2, Exp. I, Model Pr |
| ExperimentI | column pressure over the CSS cycle | experiment | curve | digitised data | 0.14 bar RMSE | 0.17 bar | SI Fig. S1(c) (measured markers, digitised) |
| ExperimentII | CO2 purity vs experiment | experiment | 89.99 % | 91.2 % | 1.21 pp abs. error | 1.4 pp | Table 2, Exp. II, Experimental Pu |
| ExperimentII | CO2 recovery vs experiment | experiment | 73.04 % | 71.7 % | 1.34 pp abs. error | 1.6 pp | Table 2, Exp. II, Experimental Re |
| ExperimentII | CO2 productivity vs experiment | experiment | 0.465 mol CO2/(m3 s) | 0.52 mol CO2/(m3 s) | 10.6 % rel. error | 13 % | Table 2, Exp. II, Experimental Pr |
| ExperimentII | CO2 purity vs paper model | paper model | 89.99 % | 90.3 % | 0.312 pp abs. error | 0.4 pp | Table 2, Exp. II, Model Pu |
| ExperimentII | CO2 recovery vs paper model | paper model | 73.04 % | 72.3 % | 0.739 pp abs. error | 0.91 pp | Table 2, Exp. II, Model Re |
| ExperimentII | CO2 productivity vs paper model | paper model | 0.465 mol CO2/(m3 s) | 0.54 mol CO2/(m3 s) | 13.9 % rel. error | 16 % | Table 2, Exp. II, Model Pr |
| ExperimentII | column pressure over the CSS cycle | experiment | curve | digitised data | 0.244 bar RMSE | 0.29 bar | SI Fig. S2(c) (measured markers, digitised) |
| ExperimentIII | CO2 purity vs experiment | experiment | 84.77 % | 85.6 % | 0.828 pp abs. error | 0.94 pp | Table 2, Exp. III, Experimental Pu |
| ExperimentIII | CO2 recovery vs experiment | experiment | 74.29 % | 71.8 % | 2.49 pp abs. error | 3 pp | Table 2, Exp. III, Experimental Re |
| ExperimentIII | CO2 productivity vs experiment | experiment | 0.4324 mol CO2/(m3 s) | 0.48 mol CO2/(m3 s) | 9.91 % rel. error | 12 % | Table 2, Exp. III, Experimental Pr |
| ExperimentIII | CO2 purity vs paper model | paper model | 84.77 % | 85.7 % | 0.928 pp abs. error | 1.1 pp | Table 2, Exp. III, Model Pu |
| ExperimentIII | CO2 recovery vs paper model | paper model | 74.29 % | 73.4 % | 0.893 pp abs. error | 1.1 pp | Table 2, Exp. III, Model Re |
| ExperimentIII | CO2 productivity vs paper model | paper model | 0.4324 mol CO2/(m3 s) | 0.51 mol CO2/(m3 s) | 15.2 % rel. error | 18 % | Table 2, Exp. III, Model Pr |
| ExperimentIII | column pressure over the CSS cycle | experiment | curve | digitised data | 0.286 bar RMSE | 0.33 bar | SI Fig. S3(c) (measured markers, digitised) |
| ExperimentIV | CO2 purity vs experiment | experiment | 80.17 % | 82.3 % | 2.13 pp abs. error | 2.5 pp | Table 2, Exp. IV, Experimental Pu |
| ExperimentIV | CO2 recovery vs experiment | experiment | 75.09 % | 72.5 % | 2.59 pp abs. error | 3.1 pp | Table 2, Exp. IV, Experimental Re |
| ExperimentIV | CO2 productivity vs experiment | experiment | 0.4203 mol CO2/(m3 s) | 0.46 mol CO2/(m3 s) | 8.62 % rel. error | 9.9 % | Table 2, Exp. IV, Experimental Pr |
| ExperimentIV | CO2 purity vs paper model | paper model | 80.17 % | 81.3 % | 1.13 pp abs. error | 1.3 pp | Table 2, Exp. IV, Model Pu |
| ExperimentIV | CO2 recovery vs paper model | paper model | 75.09 % | 74.3 % | 0.787 pp abs. error | 0.95 pp | Table 2, Exp. IV, Model Re |
| ExperimentIV | CO2 productivity vs paper model | paper model | 0.4203 mol CO2/(m3 s) | 0.5 mol CO2/(m3 s) | 15.9 % rel. error | 19 % | Table 2, Exp. IV, Model Pr |
| ExperimentIV | column pressure over the CSS cycle | experiment | curve | digitised data | 0.342 bar RMSE | 0.4 bar | SI Fig. S4(c) (measured markers, digitised) |
| ExperimentIX | CO2 purity vs experiment | experiment | 85.54 % | 85.67 % | 0.133 pp abs. error | 0.23 pp | Table 2, Exp. IX, Experimental Pu |
| ExperimentIX | CO2 recovery vs experiment | experiment | 94.94 % | 90.5 % | 4.44 pp abs. error | 5.2 pp | Table 2, Exp. IX, Experimental Re |
| ExperimentIX | CO2 productivity vs experiment | experiment | 0.1373 mol CO2/(m3 s) | 0.13 mol CO2/(m3 s) | 5.6 % rel. error | 6.5 % | Table 2, Exp. IX, Experimental Pr |
| ExperimentIX | CO2 purity vs paper model | paper model | 85.54 % | 88.3 % | 2.76 pp abs. error | 3.2 pp | Table 2, Exp. IX, Model Pu |
| ExperimentIX | CO2 recovery vs paper model | paper model | 94.94 % | 91.6 % | 3.34 pp abs. error | 3.9 pp | Table 2, Exp. IX, Model Re |
| ExperimentIX | CO2 productivity vs paper model | paper model | 0.1373 mol CO2/(m3 s) | 0.14 mol CO2/(m3 s) | 1.94 % rel. error | 2.5 % | Table 2, Exp. IX, Model Pr |
| ExperimentIX | column pressure over the CSS cycle | experiment | curve | digitised data | 0.145 bar RMSE | 0.17 bar | SI Fig. S9(c) (measured markers, digitised) |
| ExperimentV | CO2 purity vs experiment | experiment | 74.68 % | 78.4 % | 3.72 pp abs. error | 4.3 pp | Table 2, Exp. V, Experimental Pu |
| ExperimentV | CO2 recovery vs experiment | experiment | 76.62 % | 74.2 % | 2.42 pp abs. error | 2.8 pp | Table 2, Exp. V, Experimental Re |
| ExperimentV | CO2 productivity vs experiment | experiment | 0.3725 mol CO2/(m3 s) | 0.4 mol CO2/(m3 s) | 6.88 % rel. error | 7.9 % | Table 2, Exp. V, Experimental Pr |
| ExperimentV | CO2 purity vs paper model | paper model | 74.68 % | 75.6 % | 0.921 pp abs. error | 1.1 pp | Table 2, Exp. V, Model Pu |
| ExperimentV | CO2 recovery vs paper model | paper model | 76.62 % | 75.4 % | 1.22 pp abs. error | 1.4 pp | Table 2, Exp. V, Model Re |
| ExperimentV | CO2 productivity vs paper model | paper model | 0.3725 mol CO2/(m3 s) | 0.44 mol CO2/(m3 s) | 15.3 % rel. error | 18 % | Table 2, Exp. V, Model Pr |
| ExperimentV | column pressure over the CSS cycle | experiment | curve | digitised data | 0.37 bar RMSE | 0.43 bar | SI Fig. S5(c) (measured markers, digitised) |
| ExperimentVI | CO2 purity vs experiment | experiment | 96.45 % | 97.2 % | 0.749 pp abs. error | 0.87 pp | Table 2, Exp. VI, Experimental Pu |
| ExperimentVI | CO2 recovery vs experiment | experiment | 88.75 % | 83.1 % | 5.65 pp abs. error | 6.6 pp | Table 2, Exp. VI, Experimental Re |
| ExperimentVI | CO2 productivity vs experiment | experiment | 0.2765 mol CO2/(m3 s) | 0.3 mol CO2/(m3 s) | 7.82 % rel. error | 9 % | Table 2, Exp. VI, Experimental Pr |
| ExperimentVI | CO2 purity vs paper model | paper model | 96.45 % | 96.7 % | 0.249 pp abs. error | 0.36 pp | Table 2, Exp. VI, Model Pu |
| ExperimentVI | CO2 recovery vs paper model | paper model | 88.75 % | 84.8 % | 3.95 pp abs. error | 4.7 pp | Table 2, Exp. VI, Model Re |
| ExperimentVI | CO2 productivity vs paper model | paper model | 0.2765 mol CO2/(m3 s) | 0.28 mol CO2/(m3 s) | 1.23 % rel. error | 1.7 % | Table 2, Exp. VI, Model Pr |
| ExperimentVI | column pressure over the CSS cycle | experiment | curve | digitised data | 0.433 bar RMSE | 0.5 bar | SI Fig. S6(c) (measured markers, digitised) |
| ExperimentVII | CO2 purity vs experiment | experiment | 93.71 % | 94.3 % | 0.586 pp abs. error | 0.69 pp | Table 2, Exp. VII.a, Experimental Pu |
| ExperimentVII | CO2 recovery vs experiment | experiment | 91.27 % | 88.4 % | 2.87 pp abs. error | 3.4 pp | Table 2, Exp. VII.a, Experimental Re |
| ExperimentVII | CO2 productivity vs experiment | experiment | 0.1513 mol CO2/(m3 s) | 0.14 mol CO2/(m3 s) | 8.07 % rel. error | 9.4 % | Table 2, Exp. VII.a, Experimental Pr |
| ExperimentVII | CO2 purity vs paper model | paper model | 93.71 % | 95.5 % | 1.79 pp abs. error | 2.1 pp | Table 2, Exp. VII, Model Pu |
| ExperimentVII | CO2 recovery vs paper model | paper model | 91.27 % | 88.1 % | 3.17 pp abs. error | 3.7 pp | Table 2, Exp. VII, Model Re |
| ExperimentVII | CO2 productivity vs paper model | paper model | 0.1513 mol CO2/(m3 s) | 0.14 mol CO2/(m3 s) | 8.07 % rel. error | 9.4 % | Table 2, Exp. VII, Model Pr |
| ExperimentVII | CO2 purity vs repeat experiment VII.b | experiment | 93.71 % | 93.8 % | 0.0856 pp abs. error | info | Table 2, Exp. VII.b, Experimental Pu |
| ExperimentVII | CO2 recovery vs repeat experiment VII.b | experiment | 91.27 % | 87.5 % | 3.77 pp abs. error | info | Table 2, Exp. VII.b, Experimental Re |
| ExperimentVII | column pressure over the CSS cycle | experiment | curve | digitised data | 0.147 bar RMSE | 0.17 bar | SI Fig. S7(c) (measured markers, digitised) |
| ExperimentVIII | CO2 purity vs experiment | experiment | 90.36 % | 92.7 % | 2.34 pp abs. error | 2.7 pp | Table 2, Exp. VIII, Experimental Pu |
| ExperimentVIII | CO2 recovery vs experiment | experiment | 91.87 % | 87.8 % | 4.07 pp abs. error | 4.8 pp | Table 2, Exp. VIII, Experimental Re |
| ExperimentVIII | CO2 productivity vs experiment | experiment | 0.1482 mol CO2/(m3 s) | 0.17 mol CO2/(m3 s) | 12.8 % rel. error | 15 % | Table 2, Exp. VIII, Experimental Pr |
| ExperimentVIII | CO2 purity vs paper model | paper model | 90.36 % | 93.6 % | 3.24 pp abs. error | 3.8 pp | Table 2, Exp. VIII, Model Pu |
| ExperimentVIII | CO2 recovery vs paper model | paper model | 91.87 % | 89.9 % | 1.97 pp abs. error | 2.4 pp | Table 2, Exp. VIII, Model Re |
| ExperimentVIII | CO2 productivity vs paper model | paper model | 0.1482 mol CO2/(m3 s) | 0.16 mol CO2/(m3 s) | 7.38 % rel. error | 8.5 % | Table 2, Exp. VIII, Model Pr |
| ExperimentVIII | column pressure over the CSS cycle | experiment | curve | digitised data | 0.239 bar RMSE | 0.28 bar | SI Fig. S8(c) (measured markers, digitised) |
| ExperimentX | CO2 purity vs experiment | experiment | 82.17 % | 80.6 % | 1.57 pp abs. error | 1.9 pp | Table 2, Exp. X, Experimental Pu |
| ExperimentX | CO2 recovery vs experiment | experiment | 96.22 % | 92.4 % | 3.82 pp abs. error | 4.5 pp | Table 2, Exp. X, Experimental Re |
| ExperimentX | CO2 productivity vs experiment | experiment | 0.1458 mol CO2/(m3 s) | 0.15 mol CO2/(m3 s) | 2.82 % rel. error | 3.3 % | Table 2, Exp. X, Experimental Pr |
| ExperimentX | CO2 purity vs paper model | paper model | 82.17 % | 80.6 % | 1.57 pp abs. error | 1.9 pp | Table 2, Exp. X, Model Pu |
| ExperimentX | CO2 recovery vs paper model | paper model | 96.22 % | 93.6 % | 2.62 pp abs. error | 3.1 pp | Table 2, Exp. X, Model Re |
| ExperimentX | CO2 productivity vs paper model | paper model | 0.1458 mol CO2/(m3 s) | 0.13 mol CO2/(m3 s) | 12.1 % rel. error | 14 % | Table 2, Exp. X, Model Pr |

??? note "Notes on these comparisons"

    - measured at CSS
    - per m3 of adsorbent per second (Sect. 2.3)
    - paper's detailed model
    - RMSE over 61 digitised points
    - RMSE over 76 digitised points
    - RMSE over 70 digitised points
    - RMSE over 62 digitised points
    - measured at CSS (LPP cycle)
    - RMSE over 59 digitised points
    - RMSE over 63 digitised points
    - RMSE over 74 digitised points
    - repeat VII.b: 93.8 %
    - repeat VII.b: 87.5 %
    - repeat VII.b: 0.13
    - repeat experiment; repeat run of VII
    - RMSE over 50 digitised points

Input decks, assumptions and known discrepancies: [`core/test/papers/nguyen_2023/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/nguyen_2023/README.md).

## Nguyen et al. (2025) {#nguyen-2024}

T.T.T. Nguyen, G.K.H. Shimizu, A. Rajendran, Experimental demonstration of humid post-combustion CO2 capture by vacuum swing adsorption using CALF-20, Adsorption 31 (2025) 45. [doi:10.1007/s10450-025-00600-z](https://doi.org/10.1007/s10450-025-00600-z)

*System:* CO2/N2 VSA with light-product pressurisation on CALF-20 (dry cases of a humid-feed study). *Compared against:* experimental purity/recovery/productivity of the dry cases (Table 1).

**Findings.**

- Dry cases A0 and B0 with the three deck fixes of the Nguyen 2023 re-validation (molar feed, check-valved vents, gas in the bed voids only): B0 CO2 purity +1.2 pp and productivity -2.2 % against Table 1; A0 purity -3.0 pp. Recovery is 10.4 pp (A0) and 7.7 pp (B0) high (B0: 11.6 pp before the fixes, which removed the vent's N2 back-feed into the light product).
- The column pressure over the CSS cycle (SI Figs. A.2 (b), A.7 (b), digitised) gives RMSE 0.33 and 0.23 bar: a timing error. The rig ends its steps on pressure triggers and holds each column closed for 200-240 s while the other runs (measured cycle 518 and 504 s against the deck's 330 and 307 s). With the figure's step times the RMSE falls to 0.11 and 0.16 bar and purity and recovery move by less than 2 pp (README attribution). The printed productivities match the moles per cycle over the cycle without the idle hold (within 6 %), not over the measured cycle.
- Remaining recovery excess: the SI's fitted decay rates lower it by about 5 pp; at B0's operating point the two campaigns of the authors differ by 4-5 pp (Nguyen 2023 Exp. VII 88.4 %, this paper 83.3 %). Only the SI and the publisher correction were read here; the main-text values (Table 1, Eqs. 2-4, cycle schedule) are not re-checked, and the humid cases are not reproduced (README open items).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| CaseA0 | CO2 purity vs experiment | experiment | 95.28 % | 98.3 % | 3.02 pp abs. error | 3.5 pp | Table 1, p. 6, Case 1, 0 % RH (A0), purity |
| CaseA0 | CO2 recovery vs experiment | experiment | 81.43 % | 71.2 % | 10.2 pp abs. error | 12 pp | Table 1, p. 6, Case 1, 0 % RH (A0), recovery |
| CaseA0 | CO2 productivity vs experiment | experiment | 0.4631 mol CO2/(m3 s) | 0.577 mol CO2/(m3 s) | 19.7 % rel. error | 23 % | Table 1, p. 6, Case 1, 0 % RH (A0), productivity |
| CaseA0 | column pressure over the CSS cycle vs experiment | experiment | curve | digitised data | 0.328 bar RMSE | 0.38 bar | SI Fig. A.2 (b) (P1 trace, digitised) |
| CaseB0 | CO2 purity vs experiment | experiment | 93.6 % | 92.4 % | 1.2 pp abs. error | 1.4 pp | Table 1, p. 6, Case 2, 0 % RH (B0), purity |
| CaseB0 | CO2 recovery vs experiment | experiment | 90.98 % | 83.3 % | 7.68 pp abs. error | 8.9 pp | Table 1, p. 6, Case 2, 0 % RH (B0), recovery |
| CaseB0 | CO2 productivity vs experiment | experiment | 0.1437 mol CO2/(m3 s) | 0.147 mol CO2/(m3 s) | 2.22 % rel. error | 2.7 % | Table 1, p. 6, Case 2, 0 % RH (B0), productivity |
| CaseB0 | column pressure over the CSS cycle vs experiment | experiment | curve | digitised data | 0.232 bar RMSE | 0.27 bar | SI Fig. A.7 (b) (P1 trace, digitised) |

??? note "Notes on these comparisons"

    - measured at CSS, dry basis (Eq. 2); printed uncertainty +/- 0.88
    - measured at CSS (Eq. 3); printed uncertainty +/- 1.46; recovery excess: README "Reading the agreement"
    - per m3 of adsorbent per second (Eq. 4); printed uncertainty +/- 0.014; the printed value does not follow from the cycle time (README "Productivity basis")
    - RMSE over 216 digitised points
    - measured at CSS, dry basis (Eq. 2); printed uncertainty +/- 1.31
    - measured at CSS (Eq. 3); printed uncertainty +/- 1.97; recovery excess: README "Reading the agreement"
    - per m3 of adsorbent per second (Eq. 4); printed uncertainty +/- 0.005
    - RMSE over 229 digitised points

Input decks, assumptions and known discrepancies: [`core/test/papers/nguyen_2024/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/nguyen_2024/README.md).

## Estupiñan Perez et al. (2019) {#perez-2019}

L. Estupiñan Perez, P. Sarkar, A. Rajendran, Experimental validation of multi-objective optimization techniques for design of vacuum swing adsorption processes, Separation and Purification Technology 224 (2019) 553-563. [doi:10.1016/j.seppur.2019.05.039](https://doi.org/10.1016/j.seppur.2019.05.039)

*System:* CO2/N2 VSA on zeolite 13X (4-step and LPP). *Compared against:* experimental and model purity/recovery (Table 3).

**Findings.**

- The decks use the paper's model forms (WP10 audit of the paper and SI, 2026-10-31): the two-term exponential evacuation pressure of Sect. 4.3 (0.019 and 0.101 1/s; the split of the terms is not printed and an equal split is used, chosen on A), wall ends at ambient (SI Table S2), the Blake-Kozeny pressure drop (Ergun) and the capacity-factor LDF of SI Eq. S4. Four-step cycles: CO2 purity within 0.2-0.6 pp and recovery within 0.7-1.1 pp of experiments A and B (recovery was 8-10 pp high); C1 is 4.5 pp below its experiment and 12 pp below the repeat C2, which differ from each other by 7 pp. LPP cycles: purity 1.5-3.3 pp low and recovery 1.9-3.3 pp high.
- Attribution (README): the four-step recovery excess was the evacuation pressure history. The paper's profile keeps the column above P_low for most of the 57 s step where the deck's single exponential reached it; the capacity-factor kinetics, the wall ends and the pressure-drop constant are each worth under 0.5 pp. The LPP cycles' 167 s evacuation reaches P_low whatever the profile; their remaining recovery excess is the composition-coupled LPP connection.
- Open: the split of the two evacuation terms (Fig. 6c would pin it); the experiment ended steps on pressure triggers whose durations are not printed; the one-second hold between steps and about 5 % dead volume are not modelled.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| ConfigA | CO2 purity vs experiment | experiment | 99.38 % | 99.7 % | 0.32 pp abs. error | 0.42 pp | Table 3, 4-step, Experiment A, Experimental Purity |
| ConfigA | CO2 recovery vs experiment | experiment | 59.64 % | 58.7 % | 0.942 pp abs. error | 1.1 pp | Table 3, 4-step, Experiment A, Experimental Recovery |
| ConfigA | CO2 purity vs paper model | paper model | 99.38 % | 99.3 % | 0.0803 pp abs. error | 0.19 pp | Table 3, 4-step, Experiment A, Model Purity |
| ConfigA | CO2 recovery vs paper model | paper model | 59.64 % | 60 % | 0.358 pp abs. error | 0.47 pp | Table 3, 4-step, Experiment A, Model Recovery |
| ConfigB | CO2 purity vs experiment | experiment | 96.75 % | 96.1 % | 0.648 pp abs. error | 0.75 pp | Table 3, 4-step, Experiment B, Experimental Purity |
| ConfigB | CO2 recovery vs experiment | experiment | 61.35 % | 61.8 % | 0.451 pp abs. error | 0.58 pp | Table 3, 4-step, Experiment B, Experimental Recovery |
| ConfigB | CO2 purity vs paper model | paper model | 96.75 % | 95.2 % | 1.55 pp abs. error | 1.8 pp | Table 3, 4-step, Experiment B, Model Purity |
| ConfigB | CO2 recovery vs paper model | paper model | 61.35 % | 64.1 % | 2.75 pp abs. error | 3.1 pp | Table 3, 4-step, Experiment B, Model Recovery |
| ConfigC1 | thermocouples T1-T3 vs experiment (pooled) | experiment | curve | digitised data | 7.09 K RMSE | 7.8 K | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | pressure over one cycle vs experiment | experiment | curve | digitised data | 2.45 kPa RMSE | 2.7 kPa | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | outlet y_CO2, adsorption vs experiment | experiment | curve | digitised data | 8.04 % NRMSE | 44 % | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | outlet flow, adsorption vs experiment | experiment | curve | digitised data | 3.85 % NRMSE | 100 % | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | outlet y_CO2, blowdown vs experiment | experiment | curve | digitised data | 39.4 % NRMSE | 44 % | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | outlet flow, blowdown vs experiment | experiment | curve | digitised data | 90.5 % NRMSE | 100 % | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | outlet y_CO2, evacuation vs experiment | experiment | curve | digitised data | 6.13 % NRMSE | 6.8 % | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | outlet flow, evacuation vs experiment | experiment | curve | digitised data | 9.14 % NRMSE | 100 % | Fig. 6 (measured symbols, digitised) |
| ConfigC1 | CO2 purity vs experiment | experiment | 88.06 % | 88.1 % | 0.045 pp abs. error | 0.16 pp | Table 3, 4-step, Experiment C1, Experimental Purity |
| ConfigC1 | CO2 recovery vs experiment | experiment | 61.44 % | 64.6 % | 3.16 pp abs. error | 3.6 pp | Table 3, 4-step, Experiment C1, Experimental Recovery |
| ConfigC1 | CO2 purity vs paper model | paper model | 88.06 % | 83.4 % | 4.66 pp abs. error | 5.2 pp | Table 3, 4-step, Experiment C1/C2, Model Purity |
| ConfigC1 | CO2 recovery vs paper model | paper model | 61.44 % | 68.2 % | 6.76 pp abs. error | 7.6 pp | Table 3, 4-step, Experiment C1/C2, Model Recovery |
| ConfigC1 | CO2 purity vs repeat experiment C2 | experiment | 88.06 % | 86.9 % | 1.16 pp abs. error | info | Table 3, 4-step, Experiment C2, Experimental Purity |
| ConfigC1 | CO2 recovery vs repeat experiment C2 | experiment | 61.44 % | 71.9 % | 10.5 pp abs. error | info | Table 3, 4-step, Experiment C2, Experimental Recovery |
| ConfigD1 | thermocouples T1-T3 vs experiment (pooled) | experiment | curve | digitised data | 5.06 K RMSE | 5.6 K | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | pressure over one cycle vs experiment | experiment | curve | digitised data | 5.96 kPa RMSE | 6.6 kPa | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | outlet y_CO2, adsorption vs experiment | experiment | curve | digitised data | 9.06 % NRMSE | 13 % | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | outlet flow, adsorption vs experiment | experiment | curve | digitised data | 24.5 % NRMSE | 81 % | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | outlet y_CO2, blowdown vs experiment | experiment | curve | digitised data | 11.1 % NRMSE | 13 % | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | outlet flow, blowdown vs experiment | experiment | curve | digitised data | 73.2 % NRMSE | 81 % | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | outlet y_CO2, evacuation vs experiment | experiment | curve | digitised data | 16.7 % NRMSE | 19 % | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | outlet flow, evacuation vs experiment | experiment | curve | digitised data | 10.7 % NRMSE | 81 % | Fig. 7 (measured symbols, digitised) |
| ConfigD1 | CO2 purity vs experiment | experiment | 94.31 % | 97.1 % | 2.79 pp abs. error | 3.1 pp | Table 3, LPP, Experiment D1, Experimental Purity |
| ConfigD1 | CO2 recovery vs experiment | experiment | 88.63 % | 86.1 % | 2.53 pp abs. error | 2.8 pp | Table 3, LPP, Experiment D1, Experimental Recovery |
| ConfigD1 | CO2 purity vs paper model | paper model | 94.31 % | 96.1 % | 1.79 pp abs. error | 2 pp | Table 3, LPP, Experiment D1/D2, Model Purity |
| ConfigD1 | CO2 recovery vs paper model | paper model | 88.63 % | 86.8 % | 1.83 pp abs. error | 2.1 pp | Table 3, LPP, Experiment D1/D2, Model Recovery |
| ConfigD1 | CO2 purity vs repeat experiment D2 | experiment | 94.31 % | 94.5 % | 0.194 pp abs. error | info | Table 3, LPP, Experiment D2, Experimental Purity |
| ConfigD1 | CO2 recovery vs repeat experiment D2 | experiment | 88.63 % | 83.4 % | 5.23 pp abs. error | info | Table 3, LPP, Experiment D2, Experimental Recovery |
| ConfigE | CO2 purity vs experiment | experiment | 87.8 % | 88.5 % | 0.697 pp abs. error | 0.8 pp | Table 3, LPP, Experiment E, Experimental Purity |
| ConfigE | CO2 recovery vs experiment | experiment | 92.88 % | 91.7 % | 1.18 pp abs. error | 1.3 pp | Table 3, LPP, Experiment E, Experimental Recovery |
| ConfigE | CO2 purity vs paper model | paper model | 87.8 % | 90.4 % | 2.6 pp abs. error | 2.9 pp | Table 3, LPP, Experiment E, Model Purity |
| ConfigE | CO2 recovery vs paper model | paper model | 92.88 % | 91.1 % | 1.78 pp abs. error | 2 pp | Table 3, LPP, Experiment E, Model Recovery |
| ConfigF | CO2 purity vs experiment | experiment | 77.94 % | 77.7 % | 0.236 pp abs. error | 0.35 pp | Table 3, LPP, Experiment F, Experimental Purity |
| ConfigF | CO2 recovery vs experiment | experiment | 96.16 % | 95.6 % | 0.559 pp abs. error | 0.66 pp | Table 3, LPP, Experiment F, Experimental Recovery |
| ConfigF | CO2 purity vs paper model | paper model | 77.94 % | 79.9 % | 1.96 pp abs. error | 2.2 pp | Table 3, LPP, Experiment F, Model Purity |
| ConfigF | CO2 recovery vs paper model | paper model | 96.16 % | 94.6 % | 1.56 pp abs. error | 1.8 pp | Table 3, LPP, Experiment F, Model Recovery |

??? note "Notes on these comparisons"

    - measured at CSS
    - paper's detailed model
    - RMSE pooled over 741 points over the whole run, both from a bed full of N2
    - column pressure at mid-length; the transducer position is not printed; RMSE over 74 digitised points
    - RMSE over 38 digitised points; normalised by 0.15 -
    - flow at 1 bar and 25 C (the paper's reference state is not printed); normalised by the measured adsorption-outlet maximum; RMSE over 29 digitised points; normalised by 1.6745 L/min
    - RMSE over 17 digitised points; normalised by 0.15 -
    - flow at 1 bar and 25 C (the paper's reference state is not printed); normalised by the measured adsorption-outlet maximum; RMSE over 16 digitised points; normalised by 1.6745 L/min
    - RMSE over 29 digitised points; normalised by 0.15 -
    - repeat C2: 86.9 %
    - repeat C2: 71.9 %
    - repeat of C1; repeat run
    - RMSE pooled over 903 points over the whole run, both from a bed full of N2
    - column pressure at mid-length; the transducer position is not printed; RMSE over 180 digitised points
    - RMSE over 25 digitised points; normalised by 0.15 -
    - flow at 1 bar and 25 C (the paper's reference state is not printed); normalised by the measured adsorption-outlet maximum; RMSE over 24 digitised points; normalised by 1.814 L/min
    - RMSE over 21 digitised points; normalised by 0.15 -
    - flow at 1 bar and 25 C (the paper's reference state is not printed); normalised by the measured adsorption-outlet maximum; RMSE over 21 digitised points; normalised by 1.814 L/min
    - RMSE over 33 digitised points; normalised by 0.15 -
    - flow at 1 bar and 25 C (the paper's reference state is not printed); normalised by the measured adsorption-outlet maximum; RMSE over 33 digitised points; normalised by 1.814 L/min
    - repeat D2: 94.5 %
    - repeat D2: 83.4 %
    - repeat of D1; repeat run

Input decks, assumptions and known discrepancies: [`core/test/papers/perez_2019/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/perez_2019/README.md). Plots: [Reproduced Figures](validation-figures.md#perez-2019).

## Streb & Mazzotti (2021) {#streb-2021}

A. Streb, M. Mazzotti, Adsorption for efficient low carbon hydrogen production: part 1 - adsorption equilibrium and breakthrough studies for H2/CO2/CH4 on zeolite 13X, Adsorption 27 (2021) 541-558. [doi:10.1007/s10450-021-00306-y](https://doi.org/10.1007/s10450-021-00306-y)

*System:* CO2/CH4 and H2/CO2/CH4 breakthrough on zeolite 13X. *Compared against:* digitised experimental outlet compositions and thermocouples (Figs. 6, 7, 11); decks calibrated on A3.

**Findings.**

- The decks are calibrated on A3 alone, against the outlet curves and thermocouples re-digitised from the measured symbols: CO2 LDF coefficient 0.0670 1/s (Table 4: 0.06; CH4 keeps Table 4's 0.2), wall-to-thermofluid coefficient 44.2 W/(m2 K) (paper 220) and a 0.0431 L plug-flow sampling line to the MS (an inert, nearly empty layer above the bed). Each other case is a prediction except its feed flow, which is fitted to the time of its own outlet CO2 front (as the paper fits the velocity per experiment), so the CO2 front times are not a check. CH4 fronts are within 3 % in A1, A4, A6, A7, late in A2, A3, A5, B2 (5-16 %) and 9.7 % early in B1; outlet NRMSE 1.3-4.5 % (CO2) and 4-50 % (CH4); thermocouple RMSE 7.6-16.6 K.
- Eight flow factors exceed 2 % of the set point (A1 +5.4, A2 -5.5, A3 +3.3, A4 -9.4, A5 -3.1, A6 -3.2, B1 +5.9, B2 -11.1 %; A7 +0.2). The paper's bound is 2 % of the MFC full scale, which is not printed; read with Part I Sect. 4.2.5, A2, A3, A6 and B2 are outside it and A4 needs a full scale of at least 102 NL/min. The paper's own extended-Sips velocities are within 1.5 points of these, except A3 (paper about -9 %) (README).
- The engine's void region is one well-mixed cell, which smears the CH4 front, so the line is a multi-cell inert layer. The decks keep extended Sips competition; the IAST comparison (recorded) still uses the extended-Sips flow factors.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| ExperimentA1 | outlet y_CO2 | experiment | curve | digitised data | 4.23 % NRMSE | 4.7 % | Fig. 7 (digitised) |
| ExperimentA1 | outlet y_CH4 | experiment | curve | digitised data | 20.9 % NRMSE | 24 % | Fig. 7 (digitised) |
| ExperimentA1 | CO2 front time (y_CO2 = y_feed/2) | experiment | 3662 s | 3662 s | 0.00495 % rel. error | 0.2 % | Fig. 7 (digitised) |
| ExperimentA1 | CH4 front time (y_CH4 = y_feed/2) | experiment | 453.6 s | 440.4 s | 3 % rel. error | 3.4 % | Fig. 7 (digitised) |
| ExperimentA1 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 8.49 K RMSE | 9.4 K | Fig. 7 (digitised) |
| ExperimentA1_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 15.4 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA1_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 17.4 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA1_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 3748 s | 3662 s | 2.35 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA1_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 446.6 s | 440.4 s | 1.41 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA1_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 12.6 K RMSE | info | Fig. 7 (digitised) |
| ExperimentA2 | outlet y_CO2 | experiment | curve | digitised data | 3.27 % NRMSE | 3.6 % | Fig. 7 (digitised) |
| ExperimentA2 | outlet y_CH4 | experiment | curve | digitised data | 50 % NRMSE | 56 % | Fig. 7 (digitised) |
| ExperimentA2 | CO2 front time (y_CO2 = y_feed/2) | experiment | 954 s | 953.7 s | 0.0322 % rel. error | 0.2 % | Fig. 7 (digitised) |
| ExperimentA2 | CH4 front time (y_CH4 = y_feed/2) | experiment | 353.2 s | 322.8 s | 9.43 % rel. error | 11 % | Fig. 7 (digitised) |
| ExperimentA2 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 7.82 K RMSE | 8.6 K | Fig. 7 (digitised) |
| ExperimentA2_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 24.7 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA2_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 54.4 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA2_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 1051 s | 953.7 s | 10.2 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA2_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 346.2 s | 322.8 s | 7.26 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA2_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 17.7 K RMSE | info | Fig. 7 (digitised) |
| ExperimentA3 | outlet y_CO2 | experiment | curve | digitised data | 4.27 % NRMSE | 4.8 % | Fig. 6 (digitised) |
| ExperimentA3 | outlet y_CH4 | experiment | curve | digitised data | 14.2 % NRMSE | 16 % | Fig. 6 (digitised) |
| ExperimentA3 | CO2 front time (y_CO2 = y_feed/2) | experiment | 409.8 s | 409.9 s | 0.0323 % rel. error | 0.2 % | Fig. 6 (digitised) |
| ExperimentA3 | CH4 front time (y_CH4 = y_feed/2) | experiment | 151.2 s | 143.9 s | 5.09 % rel. error | 5.6 % | Fig. 6 (digitised) |
| ExperimentA3 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 7.62 K RMSE | 8.4 K | Fig. 6 (digitised) |
| ExperimentA3 | CH4 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 150.7 s | 140 s | 10.7 s abs. error | info | Sect. 4.2.1 text (Fig. 6, reference experiment A3) |
| ExperimentA3 | CO2 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 397.9 s | 400 s | 2.12 s abs. error | info | Sect. 4.2.1 text (Fig. 6, reference experiment A3) |
| ExperimentA3_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 11.4 % NRMSE | info | Fig. 6 (digitised) |
| ExperimentA3_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 14.5 % NRMSE | info | Fig. 6 (digitised) |
| ExperimentA3_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 444.3 s | 409.9 s | 8.39 % rel. error | info | Fig. 6 (digitised) |
| ExperimentA3_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 148 s | 143.9 s | 2.86 % rel. error | info | Fig. 6 (digitised) |
| ExperimentA3_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 9.22 K RMSE | info | Fig. 6 (digitised) |
| ExperimentA3_IAST | CH4 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 147.5 s | 140 s | 7.49 s abs. error | info | Sect. 4.2.1 text (Fig. 6, reference experiment A3) |
| ExperimentA3_IAST | CO2 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 435 s | 400 s | 35 s abs. error | info | Sect. 4.2.1 text (Fig. 6, reference experiment A3) |
| ExperimentA4 | outlet y_CO2 | experiment | curve | digitised data | 2.17 % NRMSE | 2.4 % | Fig. 7 (digitised) |
| ExperimentA4 | outlet y_CH4 | experiment | curve | digitised data | 3.96 % NRMSE | 4.4 % | Fig. 7 (digitised) |
| ExperimentA4 | CO2 front time (y_CO2 = y_feed/2) | experiment | 222.9 s | 222.8 s | 0.0361 % rel. error | 0.2 % | Fig. 7 (digitised) |
| ExperimentA4 | CH4 front time (y_CH4 = y_feed/2) | experiment | 82.33 s | 84.05 s | 2.04 % rel. error | 2.3 % | Fig. 7 (digitised) |
| ExperimentA4 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 10.5 K RMSE | 12 K | Fig. 7 (digitised) |
| ExperimentA4_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 14.2 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA4_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 18.8 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA4_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 239.9 s | 222.8 s | 7.68 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA4_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 80.35 s | 84.05 s | 4.4 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA4_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 10.6 K RMSE | info | Fig. 7 (digitised) |
| ExperimentA5 | outlet y_CO2 | experiment | curve | digitised data | 4.46 % NRMSE | 5 % | Fig. 7 (digitised) |
| ExperimentA5 | outlet y_CH4 | experiment | curve | digitised data | 20.2 % NRMSE | 23 % | Fig. 7 (digitised) |
| ExperimentA5 | CO2 front time (y_CO2 = y_feed/2) | experiment | 184.1 s | 184.1 s | 0.0265 % rel. error | 0.2 % | Fig. 7 (digitised) |
| ExperimentA5 | CH4 front time (y_CH4 = y_feed/2) | experiment | 88.61 s | 83.22 s | 6.48 % rel. error | 7.2 % | Fig. 7 (digitised) |
| ExperimentA5 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 10.7 K RMSE | 12 K | Fig. 7 (digitised) |
| ExperimentA5_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 18.2 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA5_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 28.5 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA5_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 207.3 s | 184.1 s | 12.6 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA5_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 86.98 s | 83.22 s | 4.51 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA5_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 12.4 K RMSE | info | Fig. 7 (digitised) |
| ExperimentA6 | outlet y_CO2 | experiment | curve | digitised data | 2.53 % NRMSE | 2.8 % | Fig. 7 (digitised) |
| ExperimentA6 | outlet y_CH4 | experiment | curve | digitised data | 12.8 % NRMSE | 15 % | Fig. 7 (digitised) |
| ExperimentA6 | CO2 front time (y_CO2 = y_feed/2) | experiment | 439.5 s | 439.6 s | 0.0149 % rel. error | 0.2 % | Fig. 7 (digitised) |
| ExperimentA6 | CH4 front time (y_CH4 = y_feed/2) | experiment | 152.7 s | 152.1 s | 0.45 % rel. error | 0.49 % | Fig. 7 (digitised) |
| ExperimentA6 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 8.54 K RMSE | 9.4 K | Fig. 7 (digitised) |
| ExperimentA6_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 17.1 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA6_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 20.8 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA6_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 469.7 s | 439.6 s | 6.84 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA6_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 149.5 s | 152.1 s | 1.71 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA6_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 10.7 K RMSE | info | Fig. 7 (digitised) |
| ExperimentA7 | outlet y_CO2 | experiment | curve | digitised data | 1.83 % NRMSE | 2 % | Fig. 7 (digitised) |
| ExperimentA7 | outlet y_CH4 | experiment | curve | digitised data | 18.7 % NRMSE | 21 % | Fig. 7 (digitised) |
| ExperimentA7 | CO2 front time (y_CO2 = y_feed/2) | experiment | 415.5 s | 415.6 s | 0.0185 % rel. error | 0.2 % | Fig. 7 (digitised) |
| ExperimentA7 | CH4 front time (y_CH4 = y_feed/2) | experiment | 137.2 s | 140.3 s | 2.19 % rel. error | 2.5 % | Fig. 7 (digitised) |
| ExperimentA7 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 8.42 K RMSE | 9.3 K | Fig. 7 (digitised) |
| ExperimentA7_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 15.5 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA7_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 24.5 % NRMSE | info | Fig. 7 (digitised) |
| ExperimentA7_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 438.7 s | 415.6 s | 5.56 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA7_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 134.2 s | 140.3 s | 4.32 % rel. error | info | Fig. 7 (digitised) |
| ExperimentA7_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 9.39 K RMSE | info | Fig. 7 (digitised) |
| ExperimentB1 | outlet y_CO2 | experiment | curve | digitised data | 3.36 % NRMSE | 3.7 % | Fig. 11 (digitised) |
| ExperimentB1 | outlet y_CH4 | experiment | curve | digitised data | 15.6 % NRMSE | 18 % | Fig. 11 (digitised) |
| ExperimentB1 | CO2 front time (y_CO2 = y_feed/2) | experiment | 8435 s | 8438 s | 0.0351 % rel. error | 0.2 % | Fig. 11 (digitised) |
| ExperimentB1 | CH4 front time (y_CH4 = y_feed/2) | experiment | 319.9 s | 354.4 s | 9.72 % rel. error | 11 % | Fig. 11 (digitised) |
| ExperimentB1 | outlet y_H2 | experiment | curve | digitised data | 10.4 % NRMSE | 12 % | Fig. 11 (digitised) |
| ExperimentB1 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 8.69 K RMSE | 9.6 K | Fig. 11 (digitised) |
| ExperimentB1_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 4.1 % NRMSE | info | Fig. 11 (digitised) |
| ExperimentB1_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 16.6 % NRMSE | info | Fig. 11 (digitised) |
| ExperimentB1_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 8468 s | 8438 s | 0.353 % rel. error | info | Fig. 11 (digitised) |
| ExperimentB1_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 319.9 s | 354.4 s | 9.72 % rel. error | info | Fig. 11 (digitised) |
| ExperimentB1_IAST | outlet y_H2 vs experiment (IAST) | experiment | curve | digitised data | 10.4 % NRMSE | info | Fig. 11 (digitised) |
| ExperimentB1_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 8.88 K RMSE | info | Fig. 11 (digitised) |
| ExperimentB2 | outlet y_CO2 | experiment | curve | digitised data | 1.25 % NRMSE | 1.4 % | Fig. 11 (digitised) |
| ExperimentB2 | outlet y_CH4 | experiment | curve | digitised data | 28.5 % NRMSE | 32 % | Fig. 11 (digitised) |
| ExperimentB2 | CO2 front time (y_CO2 = y_feed/2) | experiment | 2671 s | 2670 s | 0.0337 % rel. error | 0.2 % | Fig. 11 (digitised) |
| ExperimentB2 | CH4 front time (y_CH4 = y_feed/2) | experiment | 714.5 s | 618.1 s | 15.6 % rel. error | 18 % | Fig. 11 (digitised) |
| ExperimentB2 | outlet y_H2 | experiment | curve | digitised data | 11.1 % NRMSE | 13 % | Fig. 11 (digitised) |
| ExperimentB2 | thermocouple T (5 positions, pooled) | experiment | curve | digitised data | 16.6 K RMSE | 19 K | Fig. 11 (digitised) |
| ExperimentB2_IAST | outlet y_CO2 vs experiment (IAST) | experiment | curve | digitised data | 10.1 % NRMSE | info | Fig. 11 (digitised) |
| ExperimentB2_IAST | outlet y_CH4 vs experiment (IAST) | experiment | curve | digitised data | 30.8 % NRMSE | info | Fig. 11 (digitised) |
| ExperimentB2_IAST | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 2733 s | 2670 s | 2.36 % rel. error | info | Fig. 11 (digitised) |
| ExperimentB2_IAST | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 705.4 s | 618.1 s | 14.1 % rel. error | info | Fig. 11 (digitised) |
| ExperimentB2_IAST | outlet y_H2 vs experiment (IAST) | experiment | curve | digitised data | 11.3 % NRMSE | info | Fig. 11 (digitised) |
| ExperimentB2_IAST | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | curve | digitised data | 16.8 K RMSE | info | Fig. 11 (digitised) |

??? note "Notes on these comparisons"

    - RMSE over 137 digitised points; normalised by 0.5 -
    - RMSE over 136 digitised points; normalised by 0.5 -
    - first time the curve reaches 0.25 (reference time interpolated from the digitised points)
    - RMSE pooled over 445 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 145 digitised points; normalised by 0.5 -
    - RMSE over 119 digitised points; normalised by 0.5 -
    - RMSE pooled over 733 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 956 digitised points; normalised by 0.5 -
    - RMSE pooled over 1184 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - approximate experimental value: 'After 140 s ... CH4 breaks through'; simulated: first time outlet y_CH4 &gt; 0.01
    - approximate experimental value: 'After 400 s ... CO2 breakthrough occurs'; simulated: first time outlet y_CO2 &gt; 0.01
    - RMSE over 140 digitised points; normalised by 0.5 -
    - RMSE over 91 digitised points; normalised by 0.5 -
    - RMSE pooled over 694 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 152 digitised points; normalised by 0.5 -
    - RMSE over 120 digitised points; normalised by 0.5 -
    - RMSE pooled over 639 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 144 digitised points; normalised by 0.5 -
    - RMSE pooled over 715 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 143 digitised points; normalised by 0.5 -
    - RMSE over 112 digitised points; normalised by 0.5 -
    - RMSE pooled over 724 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 132 digitised points; normalised by 0.2 -
    - RMSE over 125 digitised points; normalised by 0.05 -
    - first time the curve reaches 0.1 (reference time interpolated from the digitised points)
    - first time the curve reaches 0.025 (reference time interpolated from the digitised points)
    - RMSE over 144 digitised points; normalised by 0.75 -
    - RMSE pooled over 271 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm
    - RMSE over 114 digitised points; normalised by 0.2 -
    - RMSE over 108 digitised points; normalised by 0.05 -
    - RMSE pooled over 456 digitised points of the centre-line thermocouples at z = 10, 35, 60, 85, 110 cm

Input decks, assumptions and known discrepancies: [`core/test/papers/streb_2021/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/streb_2021/README.md). Plots: [Reproduced Figures](validation-figures.md#streb-2021).

## Vysyaraju et al. (2024) {#vysyarajua-2024}

R. Vysyaraju, J.A. Sawada, L. Estupiñan Perez, A. Rajendran, Simulation and experimental demonstration of helium purification from He/N2 mixtures by pressure swing adsorption, Chemical Engineering Journal 499 (2024) 155929. [doi:10.1016/j.cej.2024.155929](https://doi.org/10.1016/j.cej.2024.155929)

*System:* He/N2 on zeolite 5A: breakthrough and 5-step PSA. *Compared against:* experimental values stated in the text and Table 3.

**Findings.**

- The N2 breakthrough loadings are within 3.9 % (ambient, reported value) and 1.9 % (11.2 bar, DSL value derived from Table 2) and the peak bed temperature within 0.22 K.
- PSA Exp. 1: He purity 99.95 % against 98.0 % (experiment) and 99.9 % (paper model); He recovery 63.1 % against 30.6 % and 31.3 %. The recovery is set by the deck's ADS feed velocity, which has no source in the paper; at the paper's recovery the model gives 99.9999 % purity. The single-bed equalisation conserves moles at CSS, so the bed count is not the cause.
- The cycle has one cyclic steady state (eight starts and solver settings agree to 0.0001 pp in purity and 0.003 pp in recovery) and passes on Linux, macOS and Windows.
- The paper text and SI were not read in this review: the provenance and model-form audits, the Exp. 1 feed flow and the digitisation of Figs. 4-5 are open.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| DCB_Ambient_N2 | N2 equilibrium loading | experiment | 0.538 mol/kg | 0.56 mol/kg | 3.92 % rel. error | 4.4 % | Sect. 4.2 text (Fig. 4a) |
| DCB_Ambient_N2 | peak bed temperature | experiment | 304.2 K | 304 K | 0.223 K abs. error | 0.25 K | Sect. 4.2 text (Fig. 4) |
| DCB_HighPressure_N2 | N2 equilibrium loading | isotherm (derived) | 2.126 mol/kg | 2.167 mol/kg | 1.89 % rel. error | 2.1 % | Table 2 DSL parameters evaluated at 11.2 bar, 298 K (Sect. 4.2, Fig. 5b) |
| PSA_Exp1 | He purity vs experiment | experiment | 99.96 % | 98 % | 1.96 pp abs. error | 1.98 pp | Table 3, Exp. 1, Exp Pu_He |
| PSA_Exp1 | He purity vs paper model | paper model | 99.96 % | 99.9 % | 0.0554 pp abs. error | 0.074 pp | Table 3, Exp. 1, Model Pu_He |
| PSA_Exp1 | He recovery vs experiment | experiment | 63.15 % | 30.6 % | 32.5 pp abs. error | 33.1 pp | Table 3, Exp. 1, Exp Re_He |
| PSA_Exp1 | He recovery vs paper model | paper model | 63.15 % | 31.3 % | 31.8 pp abs. error | 32.4 pp | Table 3, Exp. 1, Model Re_He |

??? note "Notes on these comparisons"

    - N2 equilibrium loading from the mass balance of the 100 % N2 adsorption DCB at 0.95 bar, 295 K
    - 'The temperature inside the bed reached a maximum of 304 K from 295 K during adsorption'
    - DERIVED, not printed in the paper: the paper states the measured high-pressure DCB loading 'was within 5% of the loading obtained from the DSL model'; this is that DSL loading computed from Table 2
    - measured at CSS (3-bed rig)
    - paper's detailed model
    - measured at CSS (3-bed rig); recovery by He conservation; set by the ADS feed velocity, which is not traced to the paper (README Attribution)
    - paper's detailed model; set by the ADS feed velocity, which is not traced to the paper (README Attribution)

Input decks, assumptions and known discrepancies: [`core/test/papers/vysyarajua_2024/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/vysyarajua_2024/README.md).

## Ward & Pini (2022) {#ward-2022}

A. Ward, R. Pini, Integrated uncertainty quantification and sensitivity analysis of single-component dynamic column breakthrough experiments, Adsorption 28 (2022) 161-183. [doi:10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z)

*System:* CO2 breakthrough on activated carbon at 50/100/200 ccm. *Compared against:* measured outlet composition, thermocouple and outlet flow (Fig. 2 open circles, digitised); the paper's model lines (code to code).

**Findings.**

- Prediction with the paper's values and model forms; nothing is fitted: q_s,2 6.04 mol/kg (Table 2), the factor 4 on the dispersion of Eq. 4 and the inside heat-transfer coefficients of Table 6 (the authors' own fits), the LDF coefficient of Eqs. 6-7 and the axial conductivity of Eqs. 8-10 with Table 1's constants, Blake-Kozeny (Eq. A3), and the heat released per mole adsorbed of Eq. A4, -dU + RT + (Cp_gas - Cp_ads) T (convention isosteric_rt_sensible). The ambient and wall-end temperature is 293 K (Table 1 prints 291.4 K; the paper's model lines need 293 K).
- Against the measurements the CO2 front is 4.7-5.9 % late and the thermocouple RMSE 0.65-1.0 K. The measured fronts are pinned only to about +-20-40 s by the circles of Fig. 2. Against the paper's own model lines the decks agree to 0.7-1.9 % in front time and 0.35-0.5 K at the thermocouple.
- Table 1's D_m (0.605e-5 m2/s) is about a tenth of the CO2-He diffusivity, but it is the value the paper's simulations used (it reproduces their model lines; 6.05e-5 does not), so the decks keep it. Until 2026-11-30 the digitised curves were the paper's model lines, not the measurements, and the decks were calibrated on them; that calibration is dropped.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Q100ccm | outlet y_CO2 vs experiment | experiment | curve | digitised data | 34.9 % NRMSE | 39 % | Fig. 2, measurements (open circles), digitised |
| Q100ccm | CO2 front time (y_CO2 = 0.5) vs experiment | experiment | 1277 s | 1216 s | 4.98 % rel. error | 5.5 % | Fig. 2, measurements (open circles), digitised |
| Q100ccm | thermocouple T at z = 0.0715 m vs experiment | experiment | curve | digitised data | 0.986 K RMSE | 1.1 K | Fig. 2, measurements (open circles), digitised |
| Q100ccm | outlet volumetric flow vs experiment | experiment | curve | digitised data | 19.1 % NRMSE | 21 % | Fig. 2, measurements (open circles), digitised |
| Q100ccm | outlet y_CO2 vs paper model | paper model | curve | digitised data | 11.3 % NRMSE | 13 % | Fig. 2, paper's model (solid lines), digitised |
| Q100ccm | CO2 front time (y_CO2 = 0.5) vs paper model | paper model | 1277 s | 1259 s | 1.43 % rel. error | 1.6 % | Fig. 2, paper's model (solid lines), digitised |
| Q100ccm | thermocouple T at z = 0.0715 m vs paper model | paper model | curve | digitised data | 0.352 K RMSE | 0.39 K | Fig. 2, paper's model (solid lines), digitised |
| Q100ccm | outlet volumetric flow vs paper model | paper model | curve | digitised data | 11.4 % NRMSE | 13 % | Fig. 2, paper's model (solid lines), digitised |
| Q100ccm | breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 1277 s | 1250 s | 27.5 s abs. error | info | Table 10, adsorption, f_in = 100 ccm, t_br 95% CI |
| Q100ccm | temperature rise at z = 0.0715 m | paper model (95% CI) | 12.99 K | 15.05 K | 2.06 K abs. error | info | Table 10, adsorption, f_in = 100 ccm, Delta T_ads 95% CI |
| Q200ccm | outlet y_CO2 vs experiment | experiment | curve | digitised data | 24 % NRMSE | 27 % | Fig. 2, measurements (open circles), digitised |
| Q200ccm | CO2 front time (y_CO2 = 0.5) vs experiment | experiment | 595.2 s | 561.8 s | 5.94 % rel. error | 6.6 % | Fig. 2, measurements (open circles), digitised |
| Q200ccm | thermocouple T at z = 0.0715 m vs experiment | experiment | curve | digitised data | 1 K RMSE | 1.2 K | Fig. 2, measurements (open circles), digitised |
| Q200ccm | outlet volumetric flow vs experiment | experiment | curve | digitised data | 10.1 % NRMSE | 12 % | Fig. 2, measurements (open circles), digitised |
| Q200ccm | outlet y_CO2 vs paper model | paper model | curve | digitised data | 5.88 % NRMSE | 6.5 % | Fig. 2, paper's model (solid lines), digitised |
| Q200ccm | CO2 front time (y_CO2 = 0.5) vs paper model | paper model | 595.2 s | 591.1 s | 0.692 % rel. error | 0.76 % | Fig. 2, paper's model (solid lines), digitised |
| Q200ccm | thermocouple T at z = 0.0715 m vs paper model | paper model | curve | digitised data | 0.409 K RMSE | 0.46 K | Fig. 2, paper's model (solid lines), digitised |
| Q200ccm | outlet volumetric flow vs paper model | paper model | curve | digitised data | 8.73 % NRMSE | 9.7 % | Fig. 2, paper's model (solid lines), digitised |
| Q200ccm | breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 595.2 s | 575 s | 20.2 s abs. error | info | Table 10, adsorption, f_in = 200 ccm, t_br 95% CI |
| Q200ccm | temperature rise at z = 0.0715 m | paper model (95% CI) | 20.86 K | 23.6 K | 2.74 K abs. error | info | Table 10, adsorption, f_in = 200 ccm, Delta T_ads 95% CI |
| Q50ccm | outlet y_CO2 vs experiment | experiment | curve | digitised data | 38.4 % NRMSE | 43 % | Fig. 2, measurements (open circles), digitised |
| Q50ccm | CO2 front time (y_CO2 = 0.5) vs experiment | experiment | 2624 s | 2505 s | 4.73 % rel. error | 5.2 % | Fig. 2, measurements (open circles), digitised |
| Q50ccm | thermocouple T at z = 0.0715 m vs experiment | experiment | curve | digitised data | 0.652 K RMSE | 0.72 K | Fig. 2, measurements (open circles), digitised |
| Q50ccm | outlet volumetric flow vs experiment | experiment | curve | digitised data | 26 % NRMSE | 29 % | Fig. 2, measurements (open circles), digitised |
| Q50ccm | outlet y_CO2 vs paper model | paper model | curve | digitised data | 19.2 % NRMSE | 22 % | Fig. 2, paper's model (solid lines), digitised |
| Q50ccm | CO2 front time (y_CO2 = 0.5) vs paper model | paper model | 2624 s | 2574 s | 1.94 % rel. error | 2.2 % | Fig. 2, paper's model (solid lines), digitised |
| Q50ccm | thermocouple T at z = 0.0715 m vs paper model | paper model | curve | digitised data | 0.481 K RMSE | 0.53 K | Fig. 2, paper's model (solid lines), digitised |
| Q50ccm | outlet volumetric flow vs paper model | paper model | curve | digitised data | 18.8 % NRMSE | 21 % | Fig. 2, paper's model (solid lines), digitised |
| Q50ccm | breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 2624 s | 2540 s | 83.1 s abs. error | info | Table 10, adsorption, f_in = 50 ccm, t_br 95% CI |
| Q50ccm | temperature rise at z = 0.0715 m | paper model (95% CI) | 6.274 K | 8.445 K | 2.17 K abs. error | info | Table 10, adsorption, f_in = 50 ccm, Delta T_ads 95% CI |

??? note "Notes on these comparisons"

    - RMSE over 5 digitised points; normalised by 1 -
    - first time the curve reaches 0.5 (reference time interpolated from the digitised points)
    - RMSE over 26 digitised points
    - RMSE over 33 digitised points; normalised by 1.666666667e-06 m3/s
    - RMSE over 29 digitised points; normalised by 1 -
    - RMSE over 37 digitised points
    - RMSE over 25 digitised points; normalised by 1.666666667e-06 m3/s
    - 95% credibility interval of the paper's model prediction; reference = CI midpoint; simulated value inside the paper's 95% CI [1048, 1451]; t_br = the time y_CO2,out reaches 0.5 (Table 9)
    - 95% credibility interval of the paper's model prediction; reference = CI midpoint; simulated value inside the paper's 95% CI [12.9, 17.2]; simulated = max T at the thermocouple minus T_F (Table 9)
    - RMSE over 3 digitised points; normalised by 1 -
    - RMSE over 47 digitised points
    - RMSE over 40 digitised points; normalised by 3.333333333e-06 m3/s
    - RMSE over 28 digitised points; normalised by 1 -
    - RMSE over 39 digitised points
    - RMSE over 30 digitised points; normalised by 3.333333333e-06 m3/s
    - 95% credibility interval of the paper's model prediction; reference = CI midpoint; simulated value inside the paper's 95% CI [482, 668]; t_br = the time y_CO2,out reaches 0.5 (Table 9)
    - 95% credibility interval of the paper's model prediction; reference = CI midpoint; simulated value inside the paper's 95% CI [20, 27.2]; simulated = max T at the thermocouple minus T_F (Table 9)
    - RMSE over 6 digitised points; normalised by 1 -
    - RMSE over 17 digitised points
    - RMSE over 25 digitised points; normalised by 8.333333333e-07 m3/s
    - RMSE over 27 digitised points; normalised by 1 -
    - RMSE over 31 digitised points
    - RMSE over 23 digitised points; normalised by 8.333333333e-07 m3/s
    - 95% credibility interval of the paper's MODEL prediction (not a measurement); t_br = time y_out reaches 0.5 (Table 9); reference = CI midpoint; simulated value inside the paper's 95% CI [2132, 2949]; t_br = the time y_CO2,out reaches 0.5 (Table 9)
    - 95% credibility interval of the paper's model prediction; reference = CI midpoint; simulated value outside the paper's 95% CI [7.36, 9.53]; simulated = max T at the thermocouple minus T_F (Table 9)

Input decks, assumptions and known discrepancies: [`core/test/papers/ward_2022/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_2022/README.md). Plots: [Reproduced Figures](validation-figures.md#ward-2022).

## Ward & Pini (2022), PVSA {#ward-pini-2022}

A. Ward, R. Pini, Efficient Bayesian optimization of industrial-scale pressure-vacuum swing adsorption processes for CO2 capture, Industrial & Engineering Chemistry Research 61 (2022) 13650-13668. [doi:10.1021/acs.iecr.2c02313](https://doi.org/10.1021/acs.iecr.2c02313)

*System:* CO2/N2 4-step PVSA with feed pressurisation on zeolite 13X and ZIF-36-FRL, ten cost-optimal designs. *Compared against:* paper's detailed-model results at its cost-optimal designs (SI Tables S2, S3; Table 7).

**Findings.**

- On the ten fully specified designs of SI Tables S2 and S3 (p_L = 0.02-0.1 bar), CO2 purity agrees within 0.61 percentage points in all ten; recovery within 1.8 pp and productivity within 2.1 % in the other eight. Zeolite 13X at p_L = 0.02 and 0.03 bar is 5.5 and 2.3 pp low in recovery (and 7 % and 3 % low in productivity); a faster CO2 rate (D_m x 10 in Eq. 6) closes it, so the shortfall is in the rate at deep vacuum.
- The specific energy is 0.7-7 % below the paper at p_L = 0.02 bar and for 13X at 0.03 bar, but 13-37 % below in the other six cases, where feed compression dominates. The engine's compression work matches the paper's printed formula (SI Eq. 45) to 1 % by hand; grid, compressor efficiency (0.72 instead of eta(1 bar) = 0.761) and heat-of-adsorption form change the energy by at most 5 % (a faster rate lowers it). The cause is open and the energy is recorded, not asserted, in those six cases.
- The deck uses the paper's model forms: the paper's 10 WENO cells, gas held in the bed voids only, Eq. 6 LDF coefficient, -dU_b + RT as the heat of adsorption, wall ends at ambient and eta(p) = 0.8 x 19.55p / (1 + 19.55p) for every pump. Two assumptions: r_in = L / 6.43 with the Table 3 wall-to-bore ratio for the scaled columns, and the adsorption step at p_H (SI Eq. 13 normalises by p_F).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| 13X_PL002 | CO2 purity | paper model | 97.17 % | 96.4 % | 0.77 pp abs. error | 0.95 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.02 bar |
| 13X_PL002 | CO2 recovery | paper model | 82.98 % | 90.2 % | 7.22 pp abs. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.02 bar |
| 13X_PL002 | Productivity | paper model | 1.49 mol/(m3 s) | 1.64 mol/(m3 s) | 9.14 % rel. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.02 bar |
| 13X_PL002 | Energy | paper model | 639.3 kWh/tonne | 647 kWh/tonne | 1.19 % rel. error | 1.4 % | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.02 bar |
| 13X_PL003 | CO2 purity | paper model | 96.41 % | 95.8 % | 0.61 pp abs. error | 0.78 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.03 bar (also main text Table 7) |
| 13X_PL003 | CO2 recovery | paper model | 85.88 % | 89.3 % | 3.42 pp abs. error | 4.5 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.03 bar (also main text Table 7) |
| 13X_PL003 | Productivity | paper model | 1.074 mol/(m3 s) | 1.13 mol/(m3 s) | 4.97 % rel. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.03 bar (also main text Table 7) |
| 13X_PL003 | Energy | paper model | 555.3 kWh/tonne | 599 kWh/tonne | 7.3 % rel. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.03 bar (also main text Table 7) |
| 13X_PL005 | CO2 purity | paper model | 96.95 % | 96.5 % | 0.453 pp abs. error | 0.57 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.05 bar |
| 13X_PL005 | CO2 recovery | paper model | 88.31 % | 90.4 % | 2.09 pp abs. error | 2.8 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.05 bar |
| 13X_PL005 | Productivity | paper model | 1.232 mol/(m3 s) | 1.27 mol/(m3 s) | 2.97 % rel. error | 3.9 % | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.05 bar |
| 13X_PL005 | Energy | paper model | 577.5 kWh/tonne | 693 kWh/tonne | 16.7 % rel. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.05 bar |
| 13X_PL007 | CO2 purity | paper model | 96.17 % | 95.9 % | 0.271 pp abs. error | 0.33 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.07 bar |
| 13X_PL007 | CO2 recovery | paper model | 88.89 % | 92 % | 3.11 pp abs. error | 4 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.07 bar |
| 13X_PL007 | Productivity | paper model | 2.059 mol/(m3 s) | 2.14 mol/(m3 s) | 3.81 % rel. error | 4.9 % | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.07 bar |
| 13X_PL007 | Energy | paper model | 552 kWh/tonne | 865 kWh/tonne | 36.2 % rel. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.07 bar |
| 13X_PL010 | CO2 purity | paper model | 95.22 % | 94.9 % | 0.319 pp abs. error | 0.41 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.1 bar |
| 13X_PL010 | CO2 recovery | paper model | 88.58 % | 89.9 % | 1.32 pp abs. error | 1.8 pp | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.1 bar |
| 13X_PL010 | Productivity | paper model | 0.9826 mol/(m3 s) | 0.994 mol/(m3 s) | 1.15 % rel. error | 1.6 % | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.1 bar |
| 13X_PL010 | Energy | paper model | 503.2 kWh/tonne | 666 kWh/tonne | 24.4 % rel. error | info | Ward & Pini 2022 SI, Table S2, zeolite 13X, p_L = 0.1 bar |
| ZIF_PL002 | CO2 purity | paper model | 96.86 % | 96.6 % | 0.261 pp abs. error | 0.33 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.02 bar |
| ZIF_PL002 | CO2 recovery | paper model | 87.77 % | 89.5 % | 1.73 pp abs. error | 2.3 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.02 bar |
| ZIF_PL002 | Productivity | paper model | 0.7719 mol/(m3 s) | 0.782 mol/(m3 s) | 1.29 % rel. error | 1.8 % | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.02 bar |
| ZIF_PL002 | Energy | paper model | 597.2 kWh/tonne | 641 kWh/tonne | 6.84 % rel. error | info | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.02 bar |
| ZIF_PL003 | CO2 purity | paper model | 96 % | 95.8 % | 0.201 pp abs. error | 0.25 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.03 bar |
| ZIF_PL003 | CO2 recovery | paper model | 88.13 % | 89.9 % | 1.77 pp abs. error | 2.4 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.03 bar |
| ZIF_PL003 | Productivity | paper model | 0.5755 mol/(m3 s) | 0.586 mol/(m3 s) | 1.79 % rel. error | 2.5 % | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.03 bar |
| ZIF_PL003 | Energy | paper model | 455 kWh/tonne | 523 kWh/tonne | 13 % rel. error | info | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.03 bar |
| ZIF_PL005 | CO2 purity | paper model | 95.63 % | 95.6 % | 0.032 pp abs. error | 0.079 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.05 bar |
| ZIF_PL005 | CO2 recovery | paper model | 89.34 % | 90.5 % | 1.16 pp abs. error | 1.6 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.05 bar |
| ZIF_PL005 | Productivity | paper model | 0.798 mol/(m3 s) | 0.811 mol/(m3 s) | 1.6 % rel. error | 2.1 % | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.05 bar |
| ZIF_PL005 | Energy | paper model | 424.1 kWh/tonne | 562 kWh/tonne | 24.5 % rel. error | info | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.05 bar |
| ZIF_PL007 | CO2 purity | paper model | 94.38 % | 94.2 % | 0.177 pp abs. error | 0.22 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.07 bar (also main text Table 7) |
| ZIF_PL007 | CO2 recovery | paper model | 89.52 % | 90.3 % | 0.781 pp abs. error | 1.1 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.07 bar (also main text Table 7) |
| ZIF_PL007 | Productivity | paper model | 0.7503 mol/(m3 s) | 0.75 mol/(m3 s) | 0.0424 % rel. error | 0.37 % | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.07 bar (also main text Table 7) |
| ZIF_PL007 | Energy | paper model | 419.5 kWh/tonne | 531 kWh/tonne | 21 % rel. error | info | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.07 bar (also main text Table 7) |
| ZIF_PL010 | CO2 purity | paper model | 96.3 % | 96.3 % | 5.92e-4 pp abs. error | 0.064 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.1 bar |
| ZIF_PL010 | CO2 recovery | paper model | 88.44 % | 89.3 % | 0.855 pp abs. error | 1.2 pp | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.1 bar |
| ZIF_PL010 | Productivity | paper model | 1.003 mol/(m3 s) | 1.01 mol/(m3 s) | 0.727 % rel. error | 1.2 % | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.1 bar |
| ZIF_PL010 | Energy | paper model | 525.1 kWh/tonne | 692 kWh/tonne | 24.1 % rel. error | info | Ward & Pini 2022 SI, Table S3, ZIF-36-FRL, p_L = 0.1 bar |

??? note "Notes on these comparisons"

    - CO2 in the evacuation product (Eq. 7); paper model, WENO on 10 cells
    - CO2 from evacuation over CO2 fed in pressurisation and adsorption (Eq. 8)
    - CO2 from evacuation per column volume pi r_in^2 L per cycle time (Eq. 9); per column volume
    - compression and evacuation work per tonne of CO2 product (Eq. 10, SI Eqs. 44-49)

Input decks, assumptions and known discrepancies: [`core/test/papers/ward_pini_2022/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_pini_2022/README.md).

## Ward & Pini (2024) {#ward-pini-2024}

A. Ward, R. Pini, Design and Performance Evaluation of Multisorbent Vacuum-Swing Adsorption Processes for Postcombustion Carbon Capture, Industrial & Engineering Chemistry Research 63 (2024) 13787-13800. [doi:10.1021/acs.iecr.4c01345](https://doi.org/10.1021/acs.iecr.4c01345)

*System:* CO2/N2 4-step VSA on Mg-MOF-74. *Compared against:* paper's optimised detailed-model results (Table 4).

**Findings.**

- CO2 purity within 2.3 pp, recovery within 1.8 pp and productivity within 0.7 % of Table 4.
- The deck now uses the extended (competitive) DSL the paper states (Sect. 2.1). Energy is not compared (no pump model in the deck).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| FourStepPSA | CO2 purity | paper model | 97.36 % | 98.5 % | 1.14 pp abs. error | 1.5 pp | Table 4, Maximum separation effectiveness, Mg-MOF-74 (single-adsorbent) |
| FourStepPSA | CO2 recovery | paper model | 88.31 % | 89 % | 0.692 pp abs. error | 0.88 pp | Table 4, Maximum separation effectiveness, Mg-MOF-74 (single-adsorbent) |
| FourStepPSA | CO2 productivity | paper model | 0.7967 mol/(m3 s) | 0.828 mol/(m3 s) | 3.77 % rel. error | 4.8 % | Table 4, Maximum separation effectiveness, Mg-MOF-74 (single-adsorbent) |

??? note "Notes on these comparisons"

    - paper's optimised detailed-model result (simulation)
    - paper's detailed-model result
    - CO2 from the evacuation step per bed volume (V_bed = L A) per total cycle time (Sect. 4.2)

Input decks, assumptions and known discrepancies: [`core/test/papers/ward_pini_2024/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_pini_2024/README.md).

## Halabi (2011) {#halabi-2011}

M.H. Halabi, Sorption enhanced catalytic reforming of methane for pure hydrogen production: experimental and modeling, PhD thesis, Eindhoven University of Technology, 2011 (chapters 8 and 9). [doi:10.6100/IR709035](https://doi.org/10.6100/IR709035)

*System:* Sorption-enhanced steam methane reforming: Rh/Ce0.6Zr0.4O2 catalyst mixed with K2CO3-promoted hydrotalcite, 450 C, 1.5-6 bar. *Compared against:* thesis's computed gas-phase equilibria (Fig. 7 legend, Table 6); measured conversion and H2 (Table 6, recorded only).

**Findings.**

- With an inert sorbent the chapter-8 rate model (LHHW, the two site balances expanded into one denominator) reaches the thesis's printed equilibria: Fig. 7 within 0.46 pp, the Table 6 equilibrium column within 1.95 pp. The model equals a direct solution of the two equilibria with the thesis's K values; the Table 6 column lies 0.3-2.0 pp below it.
- The sorption-enhanced runs are recorded, not asserted. The model's conversion has no plateau before breakthrough, and CO2 breaks through after 1.6-3.4 min against the thesis's 4-15 min. A 60 s reading seemed to agree at 1.5 bar, but that is an artefact of the read time.
- The open input is the sorbent capacity below 0.05 bar CO2: the thesis's Freundlich fit (0.13 mol/kg at 0.024 bar), its Table 3 and its Henry constant disagree by up to 2x (skarstrom#245).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Fig. 7 feed, 1.5 bar | paper model | 57.15 % | 57.1 % | 0.0528 pp abs. error | 1 pp | Ch. 9, Fig. 7 legend (p. 205): 'Equilibrium conversion' |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Fig. 7 feed, 4.5 bar | paper model | 40.14 % | 40.1 % | 0.0372 pp abs. error | 1 pp | Ch. 9, Fig. 7 legend (p. 205): 'Equilibrium conversion' |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Fig. 7 feed, 6 bar | paper model | 36.35 % | 36.8 % | 0.455 pp abs. error | 1 pp | Ch. 9, Fig. 7 legend (p. 205): 'Equilibrium conversion' |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 3, 1.5 bar | paper model | 47.25 % | 45.3 % | 1.95 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 3, 4.5 bar | paper model | 32.71 % | 32.1 % | 0.61 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 3, 6 bar | paper model | 29.55 % | 29.2 % | 0.349 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 4, 1.5 bar | paper model | 52.86 % | 51.2 % | 1.66 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 4, 4.5 bar | paper model | 36.76 % | 36.1 % | 0.656 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 4, 6 bar | paper model | 33.22 % | 31.8 % | 1.42 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 5, 1.5 bar | paper model | 57.41 % | 55.6 % | 1.81 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 5, 4.5 bar | paper model | 40.13 % | 39.6 % | 0.532 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 5, 6 bar | paper model | 36.3 % | 35.9 % | 0.403 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 6, 1.5 bar | paper model | 61.21 % | 59.4 % | 1.81 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 6, 4.5 bar | paper model | 43.04 % | 42.4 % | 0.645 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| GasPhaseEquilibrium | CH4 equilibrium conversion vs paper model, Table 6, S/C 6, 6 bar | paper model | 38.97 % | 38.5 % | 0.472 pp abs. error | 2.5 pp | Ch. 9, Table 6 (p. 204), CH4 equil. conversion |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 3, 1.5 bar | experiment | 79.17 % | 82 % | 2.83 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 3, 1.5 bar | experiment | 93.35 % | 82 % | 11.3 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 3, 1.5 bar | experiment | 93.57 % | 94.7 % | 1.13 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 3, 1.5 bar | experiment | 1.487 min | 4 min | 2.51 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 4, 1.5 bar | experiment | 88.3 % | 92.7 % | 4.4 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 4, 1.5 bar | experiment | 98.77 % | 92.7 % | 6.07 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 4, 1.5 bar | experiment | 96.58 % | 98 % | 1.42 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 4, 1.5 bar | experiment | 1.522 min | 4 min | 2.48 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 5, 1.5 bar | experiment | 94.76 % | 98 % | 3.24 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 5, 1.5 bar | experiment | 99.87 % | 98 % | 1.87 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 5, 1.5 bar | experiment | 98.51 % | 99.5 % | 0.993 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 5, 1.5 bar | experiment | 1.636 min | 4 min | 2.36 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 6, 1.5 bar | experiment | 98.36 % | 99.6 % | 1.24 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 6, 1.5 bar | experiment | 99.97 % | 99.6 % | 0.365 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 6, 1.5 bar | experiment | 99.53 % | 99.8 % | 0.268 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 6, 1.5 bar | experiment | 1.751 min | 4 min | 2.25 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 3, 4.5 bar | experiment | 70.63 % | 74.9 % | 4.27 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 3, 4.5 bar | experiment | 82.89 % | 74.9 % | 7.99 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 3, 4.5 bar | experiment | 90.58 % | 91.9 % | 1.32 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 3, 4.5 bar | experiment | 2.722 min | 4 min | 1.28 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 4, 4.5 bar | experiment | 78.69 % | 85.2 % | 6.51 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 4, 4.5 bar | experiment | 90.38 % | 85.2 % | 5.18 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 4, 4.5 bar | experiment | 93.63 % | 95.6 % | 1.97 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 4, 4.5 bar | experiment | 2.645 min | 4 min | 1.35 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 5, 4.5 bar | experiment | 84.82 % | 93.4 % | 8.58 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 5, 4.5 bar | experiment | 94.76 % | 93.4 % | 1.36 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 5, 4.5 bar | experiment | 95.68 % | 98.2 % | 2.52 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 5, 4.5 bar | experiment | 2.662 min | 4 min | 1.34 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 6, 4.5 bar | experiment | 89.54 % | 97.5 % | 7.96 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 6, 4.5 bar | experiment | 97.25 % | 97.5 % | 0.25 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 6, 4.5 bar | experiment | 97.12 % | 99.2 % | 2.08 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 6, 4.5 bar | experiment | 2.698 min | 4 min | 1.3 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 3, 6 bar | experiment | 67.9 % | 72 % | 4.1 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 3, 6 bar | experiment | 79.25 % | 72 % | 7.25 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 3, 6 bar | experiment | 89.46 % | 91.3 % | 1.84 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 3, 6 bar | experiment | 3.189 min | 4 min | 0.811 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 4, 6 bar | experiment | 75.6 % | 83.4 % | 7.8 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 4, 6 bar | experiment | 86.71 % | 83.4 % | 3.31 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 4, 6 bar | experiment | 92.53 % | 95.3 % | 2.77 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 4, 6 bar | experiment | 3.072 min | 4 min | 0.928 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 5, 6 bar | experiment | 81.48 % | 91.4 % | 9.92 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 5, 6 bar | experiment | 91.48 % | 91.4 % | 0.0768 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 5, 6 bar | experiment | 94.61 % | 97.5 % | 2.89 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 5, 6 bar | experiment | 3.087 min | 4 min | 0.913 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |
| SorptionEnhanced | CH4 conversion at 60 s vs experiment, S/C 6, 6 bar | experiment | 86.11 % | 95.2 % | 9.09 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | max CH4 conversion (t &gt;= 5 s) vs experiment, S/C 6, 6 bar | experiment | 94.62 % | 95.2 % | 0.584 pp abs. error | info | Ch. 9, Table 6 (p. 204), CH4 conversion |
| SorptionEnhanced | H2 dry Ar-free at 60 s vs experiment, S/C 6, 6 bar | experiment | 96.1 % | 98.8 % | 2.7 pp abs. error | info | Ch. 9, Table 6 (p. 204), H2 concentration |
| SorptionEnhanced | CO2 breakthrough time vs experiment, S/C 6, 6 bar | experiment | 3.111 min | 4 min | 0.889 min abs. error | info | Ch. 9, p. 203: "average breakthrough times were determined in the range of 4-15 min" |

??? note "Notes on these comparisons"

    - thesis's computed equilibrium, feed 3 vol% CH4, 0.1 vol% H2, S/C 4, 75 nml/min, 450 C (caption and p. 205)
    - thesis's computed equilibrium, S/C 3, 1.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 3, 4.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 3, 6 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 4, 1.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 4, 4.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 4, 6 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 5, 1.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 5, 4.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 5, 6 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 6, 1.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 6, 4.5 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - thesis's computed equilibrium, S/C 6, 6 bar, 450 C, feed 3.94 vol% CH4, 0.1 vol% H2 (p. 203)
    - measured, sorption-enhanced regime; the thesis does not say when it was read (recorded against the model at 60 s and at its peak); recorded only: no plateau before breakthrough, early breakthrough (README)
    - measured; taken as dry, Ar-free (the thesis reports effluent composition on a dry basis, Fig. 3, p. 201); recorded only: no plateau before breakthrough, early breakthrough (README)
    - low end of the range the thesis gives for all Table 6 runs; no per-row value is printed; recorded only: the thesis gives a range of 4-15 min for all rows; the reference is its low end

Input decks, assumptions and known discrepancies: [`core/test/papers/halabi_2011/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/halabi_2011/README.md).

## Dolat et al. (2025) {#dolat-2025}

M. Dolat, A.D. Wright, S. Bahrami Gharamaleki, L.-P. Merkouri, M.S. Duyar, M. Short, Kinetic modelling of the CO2 capture and utilisation on NiRu-Ca/Al dual function material via parameter estimation, Computers & Chemical Engineering 206 (2026) 109537. [doi:10.1016/j.compchemeng.2025.109537](https://doi.org/10.1016/j.compchemeng.2025.109537)

*System:* Cyclic CO2 capture and methanation on a NiRu-Ca/Al dual-function material (2.0 g, 1 cm bed): adsorption of 12.2 % CO2, N2 purge and hydrogenation in 10 % H2 at 220, 300 and 380 C, with coverage kinetics as reactions of the adsorbed phase switched by step. *Compared against:* the authors' measured outlet data (Zenodo, CC BY 4.0): the 380 C CO2 breakthrough and the hydrogenation CH4, H2O and CO2 at three temperatures; Table 3 coverages (code-to-code).

**Findings.**

- After the paper's analyser filter, the 380 C breakthrough agrees to NRMSE 0.027 and a front time within 5 %. The hydrogenation CH4 and H2O follow the data to 9-11 % and 11-18 % of the peak, and the CH4 yield is within 11 % at every temperature.
- The engine reproduces the paper's model: the purge coverage matches the script's purge equation to 2e-6, and the hydrogenation outlet matches an independent re-implementation of the paper's 5-node scheme to 2 % (CH4) and 3-5 % (H2O).
- Two disagreements are inside the paper. Table 3's coverages (0.85, 0.79, 0.68) do not follow from Table 2's purge constants (0.84, 0.73, 0.60), and the published constants give 4-9 times the measured CO2 in hydrogenation at 220 and 300 C. The text and the code also differ (k2, k3, the purge rate form, k5, the filter constants); the README records each choice and its effect.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Adsorption_380C | outlet CO2 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 2.73 % NRMSE | 3 % | Zenodo 10.5281/zenodo.15678772, Adsorption_Data_delagged.xlsx |
| Adsorption_380C | CO2 front time y = y_feed/2 vs experiment (filtered) | experiment | 321.8 s | 306.2 s | 5.08 % rel. error | 5.5 % | Zenodo 10.5281/zenodo.15678772, Adsorption_Data_delagged.xlsx |
| Adsorption_380C | outlet CO2 NRMSE vs experiment without the analyser filter | experiment | 0.3967 | 0 | 0.397 abs. error | info | Adsorption_Data_delagged.xlsx |
| Adsorption_380C | outlet CO2 NRMSE vs experiment with Table 2 k2 = 20, k3 = 1.0 cm3/(g s) | experiment | 0.02697 | 0 | 0.027 abs. error | info | Table 2 |
| ChainedCycle_380C | theta_CO2 at the start of hydrogenation, chained cycle, vs paper model (Table 3) | paper model | 0.6034 | 0.68 | 0.0766 abs. error | info | Table 3 |
| ChainedCycle_380C | outlet CH4 NRMSE vs experiment, chained cycle (filtered) | experiment | 0.09367 | 0 | 0.0937 abs. error | info | Zenodo 10.5281/zenodo.15678772 |
| ChainedCycle_380C | outlet H2O NRMSE vs experiment, chained cycle (filtered) | experiment | 0.1073 | 0 | 0.107 abs. error | info | Zenodo 10.5281/zenodo.15678772 |
| ChainedCycle_380C | outlet CO2 NRMSE vs experiment, chained cycle (filtered) | experiment | 0.4152 | 0 | 0.415 abs. error | info | Zenodo 10.5281/zenodo.15678772 |
| Hydrogenation_220C | theta_CO2 at the start of hydrogenation vs paper model (Table 3) | paper model | 0.8369 | 0.85 | 0.0131 abs. error | 0.015 | Table 3 |
| Hydrogenation_220C | theta_CO2 at the start of hydrogenation vs paper model equation (script purge, RK4) | paper model | 0.8369 | 0.8369 | 2.54e-6 abs. error | 1.00e-5 | Purge_Hydrogenation_PE.py, Table 2 constants |
| Hydrogenation_220C | outlet CH4 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 11 % NRMSE | 12 % | Zenodo 10.5281/zenodo.15678772, CH4-220.xlsx |
| Hydrogenation_220C | CH4 yield 0-1800 s (Eq. 2) vs the yield integrated from the data | reference | 0.2391 | 0.2159 | 10.7 % rel. error | 12 % | Eq. 2 over the CH4 data |
| Hydrogenation_220C | outlet H2O vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 17.7 % NRMSE | 19 % | Zenodo 10.5281/zenodo.15678772, H2O-220.xlsx |
| Hydrogenation_220C | outlet CO2 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 501 % NRMSE | 520 % | Zenodo 10.5281/zenodo.15678772, CO2-220.xlsx |
| Hydrogenation_300C | theta_CO2 at the start of hydrogenation vs paper model (Table 3) | paper model | 0.7268 | 0.79 | 0.0632 abs. error | 0.07 | Table 3 |
| Hydrogenation_300C | theta_CO2 at the start of hydrogenation vs paper model equation (script purge, RK4) | paper model | 0.7268 | 0.7268 | 1.63e-6 abs. error | 1.00e-5 | Purge_Hydrogenation_PE.py, Table 2 constants |
| Hydrogenation_300C | outlet CH4 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 8.82 % NRMSE | 9.5 % | Zenodo 10.5281/zenodo.15678772, CH4-300.xlsx |
| Hydrogenation_300C | CH4 yield 0-1800 s (Eq. 2) vs the yield integrated from the data | reference | 0.3308 | 0.3012 | 9.83 % rel. error | 11 % | Eq. 2 over the CH4 data |
| Hydrogenation_300C | outlet H2O vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 17.8 % NRMSE | 19 % | Zenodo 10.5281/zenodo.15678772, H2O-300.xlsx |
| Hydrogenation_300C | outlet CO2 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 228 % NRMSE | 240 % | Zenodo 10.5281/zenodo.15678772, CO2-300.xlsx |
| Hydrogenation_380C | theta_CO2 at the start of hydrogenation vs paper model (Table 3) | paper model | 0.6034 | 0.68 | 0.0766 abs. error | 0.085 | Table 3 |
| Hydrogenation_380C | theta_CO2 at the start of hydrogenation vs paper model equation (script purge, RK4) | paper model | 0.6034 | 0.6034 | 4.99e-7 abs. error | 1.00e-5 | Purge_Hydrogenation_PE.py, Table 2 constants |
| Hydrogenation_380C | outlet CH4 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 9.37 % NRMSE | 10 % | Zenodo 10.5281/zenodo.15678772, CH4-380.xlsx |
| Hydrogenation_380C | CH4 yield 0-1800 s (Eq. 2) vs the yield integrated from the data | reference | 0.2744 | 0.3012 | 8.88 % rel. error | 10 % | Eq. 2 over the CH4 data |
| Hydrogenation_380C | outlet H2O vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 10.7 % NRMSE | 12 % | Zenodo 10.5281/zenodo.15678772, H2O-380.xlsx |
| Hydrogenation_380C | outlet CO2 vs experiment (filtered, Eq. 16) | experiment | curve | digitised data | 41.5 % NRMSE | 45 % | Zenodo 10.5281/zenodo.15678772, CO2-380.xlsx |

??? note "Notes on these comparisons"

    - NRMSE over the feed mole fraction 0.122; RMSE over 193 digitised points; normalised by 0.122 -
    - first time the curve reaches 0.061 (reference time interpolated from the digitised points)
    - the data are delagged; the script filters the model all the same (README, decision 5)
    - README, decision 1
    - CO2 coverage at the start of hydrogenation at 380 C; output of the paper's purge model (code-to-code); the paper's stages are not chained (README, decision 6)
    - periodic state of the chained cycle
    - CO2 coverage at the start of hydrogenation at 220 C; output of the paper's purge model (code-to-code)
    - code-to-code: the purge coverage is uniform and follows a local ODE
    - NRMSE over the measured peak, 0-1800 s; RMSE over 303 digitised points; normalised by 0.0049 -
    - mmol/g; filtered model
    - NRMSE over the measured peak, 0-1800 s; RMSE over 283 digitised points; normalised by 0.0091 -
    - NRMSE over the measured peak, 0-1800 s; RMSE over 283 digitised points; normalised by 0.0009 -
    - CO2 coverage at the start of hydrogenation at 300 C; output of the paper's purge model (code-to-code)
    - NRMSE over the measured peak, 0-1800 s; RMSE over 317 digitised points; normalised by 0.0079 -
    - NRMSE over the measured peak, 0-1800 s; RMSE over 317 digitised points; normalised by 0.0091 -
    - NRMSE over the measured peak, 0-1800 s; RMSE over 317 digitised points; normalised by 0.0008 -
    - CO2 coverage at the start of hydrogenation at 380 C; output of the paper's purge model (code-to-code)
    - NRMSE over the measured peak, 0-1800 s; RMSE over 316 digitised points; normalised by 0.0066 -
    - NRMSE over the measured peak, 0-1800 s; RMSE over 316 digitised points; normalised by 0.0082 -
    - NRMSE over the measured peak, 0-1800 s; RMSE over 316 digitised points; normalised by 0.0019 -

Input decks, assumptions and known discrepancies: [`core/test/papers/dolat_2025/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/dolat_2025/README.md).

## Fernández et al. (2015) {#fernandez-2015}

J. Fernández, P. Marín, F.V. Díez, S. Ordóñez, Coal mine ventilation air methane combustion in a catalytic reverse flow reactor: Influence of emission humidity, Fuel Processing Technology 133 (2015) 202-209. [doi:10.1016/j.fuproc.2015.02.005](https://doi.org/10.1016/j.fuproc.2015.02.005)

*System:* Lean CH4 combustion on a Pd/cordierite monolith: isothermal light-off and a bench reverse-flow reactor (monolith catalyst between inert monoliths). *Compared against:* measured light-off conversion (Fig. 2), mid-cycle thermocouple profiles (Figs. 3, 4, 6b) and ignition/extinction of 14 experiments (Fig. 7a), all digitised.

**Findings.**

- The engine reproduces the paper's kinetics (Eq. 1) to 0.006 in conversion and the light-off of Fig. 2b, the data they were fitted to, to 0.009-0.033. The dry light-off of Fig. 2a is 40 % slower than the printed constants give: a disagreement inside the paper.
- With the steel tube modelled (2 mm, h_i 30 W/(m2 K), insulated outside), the dry mid-cycle profiles agree to 20-54 K RMSE and the centre temperature to 15-33 K. The wet case of Fig. 6b is 100 K too hot in the centre, as is the paper's own model. Without the tube the adiabatic monolith traps the heat and runs away (above 1250 C). The tube's coupling, an assumption, is the largest factor in the attribution.
- 12 of 14 experiments of the stability map are classified correctly. The two misses lie on the stability boundary, where the model stays ignited, as does the paper's model. The decks use Upwind on 64 cells: WENO and van Leer stall on the reaction front (skarstrom#348). The grid-converged model is about 75 K hotter at the peak. Gas-to-solid film mass transfer (skarstrom#347) moves the results by 1 K or less.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| LightOff | Fig2a_dry: CH4 conversion vs experiment | experiment | curve | digitised data | 15 % NRMSE | 16 % | Fig. 2 (digitised) |
| LightOff | Fig2a_dry: CH4 conversion vs Eq. 1 plug flow | reference | curve | digitised data | 0.568 % NRMSE | 0.7 % | Eq. 1, Sect. 3.2 constants |
| LightOff | Fig2b_w3000: CH4 conversion vs experiment | experiment | curve | digitised data | 2.01 % NRMSE | 2.3 % | Fig. 2 (digitised) |
| LightOff | Fig2b_w3000: CH4 conversion vs Eq. 1 plug flow | reference | curve | digitised data | 0.0865 % NRMSE | 0.11 % | Eq. 1, Sect. 3.2 constants |
| LightOff | Fig2b_w8000: CH4 conversion vs experiment | experiment | curve | digitised data | 0.881 % NRMSE | 1 % | Fig. 2 (digitised) |
| LightOff | Fig2b_w8000: CH4 conversion vs Eq. 1 plug flow | reference | curve | digitised data | 0.0838 % NRMSE | 0.11 % | Eq. 1, Sect. 3.2 constants |
| LightOff | Fig2b_w23000: CH4 conversion vs experiment | experiment | curve | digitised data | 3.32 % NRMSE | 3.6 % | Fig. 2 (digitised) |
| LightOff | Fig2b_w23000: CH4 conversion vs Eq. 1 plug flow | reference | curve | digitised data | 0.0216 % NRMSE | 0.03 % | Eq. 1, Sect. 3.2 constants |
| RFR_Dry_Fig3a_tsw600_y5400 | thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | curve | digitised data | 33.9 K RMSE | 37 K | Figs. 3-4 (digitised) |
| RFR_Dry_Fig3b_tsw100_y3600 | thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | curve | digitised data | 109 K RMSE | 118 K | Figs. 3-4 (digitised) |
| RFR_Dry_Fig4a_tsw300_y3600 | thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | curve | digitised data | 31.6 K RMSE | 35 K | Figs. 3-4 (digitised) |
| RFR_Dry_Fig4b_tsw300_y4500 | thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | curve | digitised data | 64.1 K RMSE | 70 K | Figs. 3-4 (digitised) |
| RFR_Stability_Dry | lowest stable CH4 feed vs experiment (Sect. 3.3) at t_sw = 600 s (map points) | experiment | 3600 ppm | 5400 ppm | 1800 ppm abs. error | info | Sect. 3.3, p. 9: "at switching time 600 s stable reactor operation is only achieved for methane feed concentration above 5400 ppm" |
| RFR_Stability_Dry | lowest stable CH4 feed vs experiment (Sect. 3.3) at t_sw = 100 s (map points) | experiment | 2700 ppm | 3600 ppm | 900 ppm abs. error | info | Sect. 3.3, p. 9: "while at 100 s the reactor is stable for methane concentrations as low as 3600 ppm" |
| RFR_Stability_Dry | ignition/extinction vs experiment: experiments misclassified (Fig. 7a, of 14) | experiment | 3 | 0 | 3 count | 3 | Fig. 7a (digitised) |
| RFR_Wet_Fig6b | thermocouple RMSE vs experiment (Fig. 6b, three stages) | experiment | curve | digitised data | 148 K RMSE | 160 K | Fig. 6b (digitised) |

??? note "Notes on these comparisons"

    - RMSE over 13 digitised points; normalised by 1 -
    - RMSE over 6 digitised points; normalised by 1 -
    - RMSE over 4 digitised points; normalised by 1 -
    - RMSE over 7 digitised points; normalised by 1 -
    - stated for the dry feed (Fig. 3a context); the map of Fig. 7a has 4500 ppm unstable and 5400 ppm stable at 600 s; lowest of the Fig. 7a feed levels the model keeps ignited
    - the map of Fig. 7a has 2700 ppm unstable and 3600 ppm stable at 100 s; lowest of the Fig. 7a feed levels the model keeps ignited

Input decks, assumptions and known discrepancies: [`core/test/papers/fernandez_2015/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/fernandez_2015/README.md).

## Stampi-Bombelli et al. (2020) {#stampi-bombelli-2020}

V. Stampi-Bombelli, M. van der Spek, M. Mazzotti, Analysis of direct capture of CO2 from ambient air via steam-assisted temperature-vacuum swing adsorption, Adsorption 26 (2020) 1183-1197; Correction, Adsorption 28 (2022) 105. [doi:10.1007/s10450-020-00249-w](https://doi.org/10.1007/s10450-020-00249-w); [doi:10.1007/s10450-021-00351-7](https://doi.org/10.1007/s10450-021-00351-7)

*System:* Direct air capture (400 ppm CO2, humid air) on APDES-NFC: four-step TVSA with (cycle A) and without (cycle B) a steam purge at 50 mbar. *Compared against:* paper's simulation results stated in the text (Sects. 3.1 and 3.3); the paper has no result table.

**Findings.**

- The steam purge runs without condensation: at 95 C and 50 mbar the water in the gas stays below 0.44 of saturation through the steam step. The SUPERSATURATION check fires once, for a millisecond at the start of adsorption, where the 1 bar outlet pushes the steam-rich gas at the top of the bed back into the hot top cell; a check-valve outlet removes it without changing any compared quantity.
- At the column exit the bed reaches 90.1 % of its humid Toth capacity by the end of adsorption (paper: 90 %), and that capacity is 2.052 mol/kg against the paper's 2.02.
- Cycle B's peak production is 5.6 % below cycle A's (paper: 9 %) and its specific thermal energy at the peak 90 % below (paper: 70 %). Over the t4 range of the figure captions (up to 6100 s) the gaps are 10.8 % and 85 %; counting the bed-side term of Eq. 18 as well brings the thermal gap to 78 %. The paper's specific thermal energy definition and t4 range are ambiguous, so R6 stays an open disagreement.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| CycleA_Base | CO2 capacity at the column exit, end of adsorption | reference | 2.052 mol/kg | 2.02 mol/kg | 1.57 % rel. error | 2 % | p. 1191, Sect. 3.1 (Fig. 4a): 'how 90% of its adsorption capacity in that point is reached, which is 2.02 mmol/g' |
| CycleA_Base | CO2 loading at the column exit, end of adsorption | reference | 1.849 mol/kg | 2.02 mol/kg | 8.48 % rel. error | info | p. 1191, Sect. 3.1 (Fig. 4a): 'how 90% of its adsorption capacity in that point is reached, which is 2.02 mmol/g' |
| CycleA_Base | fraction of the exit capacity reached | reference | 0.9011 | 0.9 | 0.00108 abs. error | 0.005 | p. 1191, Sect. 3.1: 't1 = time at which the last gridpoint reaches 90% saturation'; 'how 90% of its adsorption capacity in that point is reached' |
| CycleA_Base | coldest bed temperature at the end of heating | reference | 48.35 degC | 42 degC | 6.35 degC abs. error | 7 degC | Table 5, Heating, minimum temperature T_M(p_L) = 42 C (p_L = 50 mbar); p. 1191: 5 C above the boiling point |
| CycleA_Base | outlet air mole fraction at the end of heating | reference | 0.001769 | 0.2 | 0.198 abs. error | info | p. 1191, Sect. 3.1: 'removal of air (yAir &lt; 20%) from the column' |
| PeakProduction_BvsA | peak CO2 production, decrease of cycle B against cycle A | reference | 0.05593 | 0.09 | 0.0341 abs. error | 0.04 | p. 1194, Sect. 3.3: 'the peak in production rate in cycle B with no steam yields a decrease in production of 9% ... with respect to the peak at flow rates of Fs = 25 cm3/s' |
| PeakProduction_BvsA | specific thermal energy at the peak, decrease of cycle B against cycle A | reference | 0.9001 | 0.7 | 0.2 abs. error | 0.21 | p. 1194, Sect. 3.3: '... and in specific thermal energy consumptions of 70% with respect to the peak at flow rates of Fs = 25 cm3/s' |
| PeakProduction_BvsA | production decrease of B against A, largest values over t4 &lt;= 6100 s | reference | 0.1082 | 0.09 | 0.0182 abs. error | info | p. 1194, Sect. 3.3: 'the peak in production rate in cycle B with no steam yields a decrease in production of 9% ... with respect to the peak at flow rates of Fs = 25 cm3/s' |
| PeakProduction_BvsA | thermal energy decrease of B against A, largest values over t4 &lt;= 6100 s | reference | 0.8482 | 0.7 | 0.148 abs. error | info | p. 1194, Sect. 3.3: '... and in specific thermal energy consumptions of 70% with respect to the peak at flow rates of Fs = 25 cm3/s' |
| PeakProduction_BvsA | cycle B peak production (paper: below this value) | reference | 2.77e-5 kg/h | 2.45e-5 kg/h | 13.1 % rel. error | info | p. 1194-1195, Sect. 3.4 (Fig. 7): 'Such a rate [2.45 x 10^-5 kg/h] can be produced at lower evacuation pressures ... at 50 and 100 mbar. However, even at such low pressures, it is not possible to reach such production rate without steam' |

??? note "Notes on these comparisons"

    - paper's simulation, cyclic steady state, p_L = 50 mbar, F_s = 25 cm3/s; adsorbed CO2 at the column exit at the end of adsorption; humid Toth at the exit cell's T, P, y_CO2 and adsorbed water
    - paper's simulation, cyclic steady state, p_L = 50 mbar, F_s = 25 cm3/s; adsorbed CO2 at the column exit at the end of adsorption; the other reading of the sentence (2.02 mmol/g as the loading reached)
    - paper's step-time criterion for t1 (reached from a fully regenerated column); loading / humid Toth capacity at the exit cell, end of adsorption, at cyclic steady state
    - criterion that sets t3 = 704 s: the column reaches T_M by the end of heating; the paper's t3 is the time the column reaches T_M; the deck's bed is warmer by then
    - criterion that sets t3: outlet air fraction below 20 % by the end of heating; criterion y_air &lt; 0.20 (met)
    - 1 - (peak CO2 production rate of cycle B) / (peak of cycle A at F_s = 25 cm3/s), peaks over t4 at p_L = 50 mbar (Fig. 6a); peaks over t4 = 4000-16000 s (parabola through the largest grid point and its neighbours)
    - 1 - (specific thermal energy, Eq. 17, at the production peak of cycle B) / (that at the peak of cycle A), Fig. 6b; Eq. 17: net jacket heat over heating and desorption plus the steam enthalpy of Eq. 19
    - 1 - (peak CO2 production rate of cycle B) / (peak of cycle A at F_s = 25 cm3/s), peaks over t4 at p_L = 50 mbar (Fig. 6a); t4 range of the Fig. 6 caption; both largest values at t4 = 6000 s
    - 1 - (specific thermal energy, Eq. 17, at the production peak of cycle B) / (that at the peak of cycle A), Fig. 6b; t4 range of the Fig. 6 caption; both at t4 = 6000 s
    - an upper bound on the cycle B production at p_L = 50 mbar over the paper's t4 range; over t4 = 4000-16000 s; 2.476129267e-05 kg/h at t4 = 6000 s

Input decks, assumptions and known discrepancies: [`core/test/papers/stampi_bombelli_2020/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/stampi_bombelli_2020/README.md).

## Ferru et al. (2026) {#ferru-2026}

N. Ferru, N. Antunes Morgado, A. Bardow, M. Mazzotti, Leveraging the phase change of water for energy efficient direct air capture, Chemical Engineering Journal 535 (2026) 175574. [doi:10.1016/j.cej.2026.175574](https://doi.org/10.1016/j.cej.2026.175574)

*System:* Direct air capture (400 ppm CO2, humid air) on an amine-alumina monolith: latent-heat TVSA with direct steam heating at 300 mbar and vacuum water desorption for cooling; steam onto a cold monolith with condensation (Sect. 4.2). *Compared against:* paper's simulation results (Table 2 and the text of Sects. 2.3 and 4.2.2); a model-to-model comparison. The engine's condensation model is not validated against measured in-bed condensation..

**Findings.**

- Model to model: the paper prints no measured value, and the engine's liquid hold-up is not validated against measured in-bed condensation (no open dataset with measured in-bed condensate is known). Not to be confused with Ferré et al. (2026), biogas PVSA.
- Steam onto a cold monolith above the condensation threshold (x_loss = 2.0): the hold-up leaves a persistent film of 5.8 % of the solid pore volume (paper: about 6 %), the bed behind the front sits at 57.80 C (saturated steam at 180 mbar, paper 57.8 C) and the CO2 pulse reaches 163 mbar (paper: about 160). Below the threshold (x_loss = 0.5) no condensate is left, as in the paper, but the paper's transient pulse of about 4 % does not form with the paper's transport coefficients; it forms with a slower water uptake.
- The full cycle is limited by the CO2 isotherm form: the paper uses CATSO, which the engine does not have. With WADST the CO2 stays on the sorbent under steam (94 % low); with the dry Toth site alone it is 31 % low, while the specific water loss agrees to 1.2 % and T_D,max is 6 K low. The hold-up stays at zero in the reference cycle, as the paper assumes, but the engine leaves 48 mol/m3 at RH 90 %.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Fig10_CondensationWindow | x_loss 2.0: persistent condensate film (mean over the depth, end of step) | reference | 5.837 % | 6 % | 0.163 pp abs. error | 0.2 pp | Sect. 4.2.2, p. 12: 'a condensate film of about 6 % of the pore volume forms across the entire contactor depth and persists well beyond the time at which the step-like wave front reaches the end of the channel' |
| Fig10_CondensationWindow | x_loss 2.0: condensate peak near the inlet | reference | 8.394 % | 12 % | 3.61 pp abs. error | 3.7 pp | Sect. 4.2.2, p. 12: 'a condensate peak does form near the inlet, reaching a condensed-liquid volume equivalent to approximately 12 % of the solid pore volume' |
| Fig10_CondensationWindow | bed temperature behind the front (saturated steam at 180 mbar) | reference | 57.8 degC | 57.8 degC | 0.00311 degC abs. error | 0.01 degC | Sect. 4.2.2, p. 12: 'the temperature immediately reduces at the inlet from the injection level to that of saturated steam at 180 mbar (T ~ 57.8 C)' |
| Fig10_CondensationWindow | x_loss 2.0: CO2 partial pressure in the pulse | reference | 162.9 mbar | 160 mbar | 1.84 % rel. error | 2 % | Sect. 4.2.2, p. 12: 'the broader pulse on the right panel, which reaches approximately 160 mbar' |
| Fig10_CondensationWindow | x_loss 2.0: CO2 mole fraction in the pulse (wet basis) | reference | 90.52 % | 89 % | 1.52 pp abs. error | 1.6 pp | Sect. 4.2.2, p. 12: 'the CO2 purity within this pulse is seen to reach high values (approx. 89% for x_loss = 2.0), not only relative to air impurities but also relative to water vapor' |
| Fig10_CondensationWindow | x_loss 0.5: transient condensate peak | reference | 3.23e-13 % | 4 % | 4 pp abs. error | info | Sect. 4.2.2, p. 12: 'the cold surface near the inlet rapidly condenses an amount of liquid equivalent to approximately 4 % of the pore volume'; 'a peak of roughly 4 % of eps_p' |
| Fig10_CondensationWindow | x_loss 0.5: CO2 partial pressure in the pulse | reference | 162 mbar | 10 mbar | 1520 % rel. error | info | Sect. 4.2.2, p. 12: 'the approx. 10 mbar peak in the left panel of Fig. 11' |
| ReferenceCycle_DryToth | CO2 captured per cycle (Eq. 11) | reference | 0.584 kg | 0.85 kg | 31.3 % rel. error | 32 % | Table 2, RH = 50 % row (the reference cycle of Sect. 2.3; Table 1, T_A = 25 C row, prints the same values) |
| ReferenceCycle_DryToth | specific water loss (Eq. 15 / Eq. 11) | reference | 5.627 kg/kg | 5.7 kg/kg | 1.28 % rel. error | 1.5 % | Table 2, RH = 50 % row |
| ReferenceCycle_DryToth | relative water loss (Eq. 15 / steam) | reference | 0.1445 kg/kg | 0.21 kg/kg | 31.2 % rel. error | 32 % | Table 2, RH = 50 % row |
| ReferenceCycle_DryToth | largest desorption temperature | reference | 71.96 degC | 78 degC | 6.04 degC abs. error | 6.1 degC | Table 2, RH = 50 % row, T_D max. |
| ReferenceCycle_DryToth | net water loss per cycle | reference | 3.286 kg | 4.9 kg | 32.9 % rel. error | 34 % | Sect. 2.3, p. 4: 'the net water loss amounts to 4.9 kg per cycle, equivalent to around 20 % of the mass of steam injected' |
| ReferenceCycle_DryToth | induction period of desorption (CO2 outflow at 10 % of its peak) | reference | 5.667 min | 10 min | 4.33 min abs. error | info | Sect. 2.3, p. 4: 'Induction period: In the first 10 min of desorption, zero outflow is observed for both CO2 and H2O' |
| ReferenceCycle_DryToth | water fed with the air | reference | 0.1279 mol/s | 0.15 mol/s | 14.7 % rel. error | info | Sect. 2.3, p. 4: 'more water flows out of the column in the first 10 min of adsorption (~0.4 mol s-1) than is being fed into the column (0.15 mol s-1)' |
| ReferenceCycle_Wadst | CO2 captured per cycle (Eq. 11) | reference | 0.04782 kg | 0.85 kg | 94.4 % rel. error | 95 % | Table 2, RH = 50 % row (the reference cycle of Sect. 2.3; Table 1, T_A = 25 C row, prints the same values) |
| ReferenceCycle_Wadst | specific water loss (Eq. 15 / Eq. 11) | reference | 63.3 kg/kg | 5.7 kg/kg | 1010 % rel. error | 1050 % | Table 2, RH = 50 % row |
| ReferenceCycle_Wadst | relative water loss (Eq. 15 / steam) | reference | 0.1331 kg/kg | 0.21 kg/kg | 36.6 % rel. error | 37 % | Table 2, RH = 50 % row |
| ReferenceCycle_Wadst | largest desorption temperature | reference | 72.09 degC | 78 degC | 5.91 degC abs. error | 6 degC | Table 2, RH = 50 % row, T_D max. |
| ReferenceCycle_Wadst | net water loss per cycle | reference | 3.027 kg | 4.9 kg | 38.2 % rel. error | 39 % | Sect. 2.3, p. 4: 'the net water loss amounts to 4.9 kg per cycle, equivalent to around 20 % of the mass of steam injected' |
| ReferenceCycle_Wadst | induction period of desorption (CO2 outflow at 10 % of its peak) | reference | 8.572 min | 10 min | 1.43 min abs. error | info | Sect. 2.3, p. 4: 'Induction period: In the first 10 min of desorption, zero outflow is observed for both CO2 and H2O' |
| ReferenceCycle_Wadst | water fed with the air | reference | 0.1279 mol/s | 0.15 mol/s | 14.7 % rel. error | info | Sect. 2.3, p. 4: 'more water flows out of the column in the first 10 min of adsorption (~0.4 mol s-1) than is being fed into the column (0.15 mol s-1)' |
| Table2_HumiditySweep | RH10: CO2 captured per cycle | reference | 1.103 kg | 1.03 kg | 7.07 % rel. error | info | Table 2, RH = 10 % row |
| Table2_HumiditySweep | RH10: relative water loss | reference | 0.1961 kg/kg | 0.36 kg/kg | 45.5 % rel. error | info | Table 2, RH = 10 % row |
| Table2_HumiditySweep | RH10: largest desorption temperature | reference | 74.42 degC | 91 degC | 16.6 degC abs. error | info | Table 2, RH = 10 % row |
| Table2_HumiditySweep | RH90: CO2 captured per cycle | reference | 0.1982 kg | 0.73 kg | 72.8 % rel. error | info | Table 2, RH = 90 % row |
| Table2_HumiditySweep | RH90: relative water loss | reference | 0.08888 kg/kg | 0.14 kg/kg | 36.5 % rel. error | info | Table 2, RH = 90 % row |
| Table2_HumiditySweep | RH90: largest desorption temperature | reference | 69.34 degC | 71 degC | 1.66 degC abs. error | info | Table 2, RH = 90 % row |

??? note "Notes on these comparisons"

    - x_loss = 2.0; approximate
    - x_loss = 2.0; CO2 mole fraction in the channel gas (wet basis); approximate
    - x_loss = 0.5, (RH, q_inf) = (0.6, 0.6); condensate volume as a percentage of the solid pore volume; approximate; the engine forms no transient pulse with the Table S5 transport (README, Step 6: it appears with a slower water uptake)
    - x_loss = 0.5; approximate; open disagreement (README)
    - paper's simulation, cyclic steady state, 1 m long 1 m2 column (SI Table S1); CO2 recovered per cycle, Eq. 11
    - net water loss (Eq. 15) per kg CO2 captured
    - net water loss per kg of steam injected
    - largest temperature in the desorption step (steam saturated at 70 C, 300 mbar)
    - approximate statement; not asserted; the paper states 'the first 10 min'; not asserted
    - water fed with the 50 % RH air; not asserted; the deck's 50 % RH at 25 C, 1 bar and 0.2 m/s superficial; the paper prints 0.15 mol/s
    - same step times and desorption conditions as the reference cycle; dry Toth site only; not asserted (the CO2 isotherm form differs, README)
    - dry Toth site only; not asserted (the CO2 isotherm form differs, README)

Input decks, assumptions and known discrepancies: [`core/test/papers/ferru_2026/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ferru_2026/README.md).

## Henrotin et al. (2024) {#henrotin-2024}

A. Henrotin, N. Heymans, M.E. Duprez, G. Mouchaham, C. Serre, D. Wong, R. Robinson, D. Mulrooney, J. Casaban, G. De Weireld, Lab-scale pilot for CO2 capture vacuum pressure swing adsorption: MIL-160(Al) vs zeolite 13X, Carbon Capture Science & Technology 12 (2024) 100224. [doi:10.1016/j.ccst.2024.100224](https://doi.org/10.1016/j.ccst.2024.100224)

*System:* CO2/N2 (15/85) on zeolite 13X and MIL-160(Al) pellets in a 3-column pilot: breakthrough at 1.4 bar and the 3-bed 6-step dual-reflux VPSA (2 bar / 0.1 bar), five runs of Table 4. *Compared against:* measured pilot purity and recovery (Table 4; all 70 runs of SI Tables S2, S3 in the example script), measured breakthrough loadings (Section 3.1), the CO2 isotherm on 13X (Fig. 4), the breakthrough curves (Fig. 5) and one cycle of two runs (Figs. S4, S5), digitised; the authors' IAST numbers (Table 3) code to code; the energy is Eq. 6 on measured flows.

**Findings.**

- The engine's IAST over the authors' fits reproduces their selectivities and breakthrough loadings to 0.3 %; the MIL-160(Al) working capacity of Table 3 is 3.5 % above the engine for every definition tried.
- The bed values that the paper does not give (gas-to-wall coefficient, axial heat dispersion, heat capacity, CO2 rate) are fitted to the two breakthroughs of Fig. 5. The CO2 isotherm on 13X is our refit to Figs. 4 and 5, because the paper's fit loses too much loading above 40 C. The fitted fronts are 1 % (13X) and 10 % (MIL-160(Al)) late, the loadings are inside the measurement uncertainty (2.64 against 2.61 +/- 0.24 mmol/g, 1.43 against 1.41 +/- 0.27) and the peak temperatures agree to 3 C and 1 C. The 13X heat front reaches the 25 cm thermocouple about 35 s late.
- The effective pump speed (3.57 m3/h), a dead volume at each end (0.38 and 0.95 L) and one CO2 rate coefficient for each adsorbent are fitted to the measured purity and recovery of 16 training runs. On the 54 held-out runs the RMSE is 4.1 points in purity and 5.4 in recovery (4.4 without one suspect run); the 13X runs are biased high by 3 to 4 points.
- The cycle purity and recovery are within 9 points of the pilot in all five Table 4 runs; the recovery of the MIL-160(Al) runs with the highest recovery is 5 to 9 points low. The energy is within 19 % of the paper's Eq. 6 estimate.
- One constant CO2 rate coefficient does not describe MIL-160(Al): the breakthrough needs 0.047 1/s and the cycles 0.0198 1/s. The cause is not known.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| 13X_Exp23 | CO2 purity | reference | 83.35 % | 79.7 % | 3.65 pp abs. error | 5 pp | Table 4 and SI Table S2, experiment 23 |
| 13X_Exp23 | CO2 recovery | reference | 86.42 % | 85 % | 1.42 pp abs. error | 2.75 pp | Table 4 and SI Table S2, experiment 23 |
| 13X_Exp23 | specific energy | reference | 280 kWh/t | 341 kWh/t | 17.9 % rel. error | 21.5 % | Table 4 and SI Table S2, experiment 23 |
| 13X_Exp23 | productivity | reference | 1.759 t/(m3 day) | 1.88 t/(m3 day) | 6.46 % rel. error | info | Table 4 and SI Table S2, experiment 23 |
| 13X_Exp23 | column pressure in evacuation and light reflux | reference | curve | digitised data | 0.0788 bar RMSE | 0.1 bar | SI Fig. S4, digitised |
| 13X_Exp23 | thermocouple T at 5 cm over the cycle | reference | curve | digitised data | 3.81 K RMSE | 5 K | SI Fig. S4, digitised |
| 13X_Exp23 | thermocouple T at 25 cm over the cycle | reference | curve | digitised data | 3.58 K RMSE | 4.5 K | SI Fig. S4, digitised |
| 13X_Exp3 | CO2 purity | reference | 91.58 % | 94.5 % | 2.92 pp abs. error | 4.25 pp | Table 4 and SI Table S2, experiment 3 |
| 13X_Exp3 | CO2 recovery | reference | 57.95 % | 64.5 % | 6.55 pp abs. error | 8 pp | Table 4 and SI Table S2, experiment 3 |
| 13X_Exp3 | specific energy | reference | 568.3 kWh/t | 528.5 kWh/t | 7.54 % rel. error | 11 % | Table 4 and SI Table S2, experiment 3 |
| 13X_Exp3 | productivity | reference | 1.179 t/(m3 day) | 1.43 t/(m3 day) | 17.5 % rel. error | info | Table 4 and SI Table S2, experiment 3 |
| Breakthrough_13X | CO2 loading (Eq. 7) | reference | 2.637 mmol/g | 2.61 mmol/g | 0.0275 mmol/g abs. error | 0.06 mmol/g | Section 3.1, Eq. 7 |
| Breakthrough_13X | breakthrough time | reference | 589.2 s | 560 s | 5.21 % rel. error | info | Section 3.1 |
| Breakthrough_13X | peak temperature | reference | 94.39 C | 91.6 C | 2.79 C abs. error | info | Section 3.1 |
| Breakthrough_13X | outlet y_CO2 | reference | curve | digitised data | 2.78 % NRMSE | 4.5 % | Fig. 5 (a, c), digitised |
| Breakthrough_13X | CO2 front time (y_CO2 = 7.5 %) | reference | 646.5 s | 637.5 s | 1.41 % rel. error | 3 % | Fig. 5 (a, c), digitised |
| Breakthrough_13X | thermocouple T at 5 cm | reference | curve | digitised data | 3.46 K RMSE | 4.5 K | Fig. 5 (a, c), digitised |
| Breakthrough_13X | thermocouple T at 25 cm | reference | curve | digitised data | 5.89 K RMSE | 7 K | Fig. 5 (a, c), digitised |
| Breakthrough_MIL160 | CO2 loading (Eq. 7) | reference | 1.429 mmol/g | 1.41 mmol/g | 0.0188 mmol/g abs. error | 0.06 mmol/g | Section 3.1, Eq. 7 |
| Breakthrough_MIL160 | breakthrough time | reference | 143.1 s | 130 s | 10.1 % rel. error | info | Section 3.1 |
| Breakthrough_MIL160 | peak temperature | reference | 43.25 C | 43.7 C | 0.446 C abs. error | info | Section 3.1 |
| Breakthrough_MIL160 | outlet y_CO2 | reference | curve | digitised data | 6.63 % NRMSE | 8.5 % | Fig. 5 (b, d), digitised |
| Breakthrough_MIL160 | CO2 front time (y_CO2 = 7.5 %) | reference | 191.7 s | 173.8 s | 10.3 % rel. error | 12.5 % | Fig. 5 (b, d), digitised |
| Breakthrough_MIL160 | thermocouple T at 5 cm | reference | curve | digitised data | 1.93 K RMSE | 2.75 K | Fig. 5 (b, d), digitised |
| Breakthrough_MIL160 | thermocouple T at 25 cm | reference | curve | digitised data | 1.31 K RMSE | 2 K | Fig. 5 (b, d), digitised |
| Isotherms_13X | CO2 isotherm at 20 °C (our refit) | reference | curve | digitised data | 0.0276 mmol/g RMSE | 0.04 mmol/g | Fig. 4, digitised |
| Isotherms_13X | CO2 isotherm at 30 °C (our refit) | reference | curve | digitised data | 0.129 mmol/g RMSE | 0.15 mmol/g | Fig. 4, digitised |
| Isotherms_13X | CO2 isotherm at 40 °C (our refit) | reference | curve | digitised data | 0.113 mmol/g RMSE | 0.135 mmol/g | Fig. 4, digitised |
| Isotherms_13X | IAST CO2 loading at the breakthrough conditions | reference | 2.795 mmol/g | 2.79 mmol/g | 0.162 % rel. error | 0.3 % | Section 3.1 |
| Isotherms_13X | competitive working capacity 0.1-2 bar | reference | 1.799 mmol/g | 1.8 mmol/g | 0.0812 % rel. error | 0.2 % | Table 3 |
| Isotherms_13X | IAST selectivity at 0.1 bar | reference | 853.6 | 852.5 | 0.121 % rel. error | 0.3 % | Table 3 |
| Isotherms_13X | IAST selectivity at 2 bar | reference | 873.9 | 871 | 0.331 % rel. error | 0.5 % | Table 3 |
| Isotherms_MIL160 | IAST CO2 loading at the breakthrough conditions | reference | 1.41 mmol/g | 1.41 mmol/g | 0.00285 % rel. error | 0.2 % | Section 3.1 |
| Isotherms_MIL160 | competitive working capacity 0.1-2 bar | reference | 1.9 mmol/g | 1.97 mmol/g | 3.54 % rel. error | 4 % | Table 3 |
| Isotherms_MIL160 | IAST selectivity at 0.1 bar | reference | 41.79 | 41.9 | 0.264 % rel. error | 0.4 % | Table 3 |
| Isotherms_MIL160 | IAST selectivity at 2 bar | reference | 45.08 | 45.23 | 0.321 % rel. error | 0.5 % | Table 3 |
| MIL160_Exp27 | CO2 purity | reference | 82.42 % | 90 % | 7.58 pp abs. error | 9 pp | Table 4 and SI Table S3, experiment 27 |
| MIL160_Exp27 | CO2 recovery | reference | 87.73 % | 92.7 % | 4.97 pp abs. error | 6.25 pp | Table 4 and SI Table S3, experiment 27 |
| MIL160_Exp27 | specific energy | reference | 322.3 kWh/t | 367.7 kWh/t | 12.4 % rel. error | 15.5 % | Table 4, experiment 27 |
| MIL160_Exp27 | productivity | reference | 1.785 t/(m3 day) | 2.11 t/(m3 day) | 15.4 % rel. error | info | Table 4 and SI Table S3, experiment 27 |
| MIL160_Exp27 | column pressure in evacuation and light reflux | reference | curve | digitised data | 0.0863 bar RMSE | 0.105 bar | SI Fig. S5, digitised |
| MIL160_Exp27 | thermocouple T at 5 cm over the cycle | reference | curve | digitised data | 7.03 K RMSE | 8.25 K | SI Fig. S5, digitised |
| MIL160_Exp27 | thermocouple T at 25 cm over the cycle | reference | curve | digitised data | 5.35 K RMSE | 6.5 K | SI Fig. S5, digitised |
| MIL160_Exp3 | CO2 purity | reference | 90.36 % | 96 % | 5.64 pp abs. error | 7 pp | Table 4 and SI Table S3, experiment 3 |
| MIL160_Exp3 | CO2 recovery | reference | 81.67 % | 88.7 % | 7.03 pp abs. error | 8.5 pp | Table 4 and SI Table S3, experiment 3 |
| MIL160_Exp3 | specific energy | reference | 369.8 kWh/t | 312.3 kWh/t | 18.4 % rel. error | 22 % | Table 4 and SI Table S3, experiment 3 |
| MIL160_Exp3 | productivity | reference | 1.662 t/(m3 day) | 2 t/(m3 day) | 16.9 % rel. error | info | Table 4 and SI Table S3, experiment 3 |
| MIL160_Exp36 | CO2 purity | reference | 72.02 % | 75.3 % | 3.28 pp abs. error | 4.5 pp | Table 4 and SI Table S3, experiment 36 |
| MIL160_Exp36 | CO2 recovery | reference | 86.42 % | 95.3 % | 8.88 pp abs. error | 10.2 pp | Table 4 and SI Table S3, experiment 36 |
| MIL160_Exp36 | specific energy | reference | 309.7 kWh/t | 327 kWh/t | 5.28 % rel. error | 8.5 % | Table 4 and SI Table S3, experiment 36 |
| MIL160_Exp36 | productivity | reference | 1.759 t/(m3 day) | 2.06 t/(m3 day) | 14.6 % rel. error | info | Table 4 and SI Table S3, experiment 36 |

??? note "Notes on these comparisons"

    - measured, +/- 1.9 %
    - measured, +/- 2.8 %
    - Eq. 6 evaluated on the measured flows; simulated: the deck's compressors and vacuum pumps (Eq. 6 form, gamma = 1.4)
    - Eq. 5, per adsorbent volume (V_ads not stated); simulated: per column volume (1.157 L); the paper's V_ads is not stated
    - the simulated pressure at the bottom of the bed; RMSE over 71 digitised points
    - RMSE over 413 digitised points
    - RMSE over 278 digitised points
    - measured, +/- 2.1 %
    - Eq. 6 evaluated on the measured flows (adiabatic, efficiency 0.85 compression, 0.75 vacuum pump); simulated: the deck's compressors and vacuum pumps (Eq. 6 form, gamma = 1.4)
    - measured: 2.61 +/- 0.24 mmol/g, from the outlet CO2 until it reaches the feed 15 %; integrated until the outlet reaches 99 % of the feed CO2
    - measured, 'around 560 s'; the paper does not define the level: Fig. 5 shows it is the first rise of the outlet CO2 (the suite compares at 5 % of the feed); simulated: outlet y_CO2 at 5 % of the feed; the paper does not define its level
    - measured, the thermocouple at about 2/3 of the column (the position is not stated exactly); simulated: the larger peak at 5 and 25 cm; the paper's thermocouple position is not stated
    - RMSE over 109 digitised points; normalised by 0.15 -
    - first time the curve reaches 0.075 (reference time interpolated from the digitised points)
    - RMSE over 196 digitised points
    - RMSE over 277 digitised points
    - measured: 1.41 +/- 0.27 mmol/g; integrated until the outlet reaches 99 % of the feed CO2
    - measured; the first rise of the outlet CO2 in Fig. 5 (the suite compares at 5 % of the feed); simulated: outlet y_CO2 at 5 % of the feed; the paper does not define its level
    - measured; the thermocouple position is not stated; simulated: the larger peak at 5 and 25 cm; the paper's thermocouple position is not stated
    - RMSE over 102 digitised points; normalised by 0.154 -
    - RMSE over 117 digitised points
    - RMSE over 127 digitised points
    - RMSE over 8 digitised points
    - RMSE over 9 digitised points
    - RMSE over 10 digitised points
    - IAST over the SI Table S1 fits, 15/85 CO2/N2 at 28.4 C and 1.39 bar (the authors' calculation)
    - IAST, 15/85 CO2/N2 at 20 C, CO2 loading at 2 bar minus at 0.1 bar
    - 15/85 CO2/N2 at 20 C
    - IAST over the SI Table S1 fits, 15.4/84.6 CO2/N2 at 25.1 C and 1.38 bar (the authors' calculation)
    - measured, +/- 1.8 %
    - Eq. 6 evaluated on the measured flows; SI Table S3 prints 367.6; simulated: the deck's compressors and vacuum pumps (Eq. 6 form, gamma = 1.4)
    - the simulated pressure at the bottom of the bed; RMSE over 70 digitised points
    - RMSE over 377 digitised points
    - RMSE over 260 digitised points
    - measured, +/- 2.6 %
    - measured, +/- 2.0 %
    - measured, +/- 3.4 %

Input decks, assumptions and known discrepancies: [`core/test/papers/henrotin_2024/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/henrotin_2024/README.md).

## Luberti & Wright (2026) {#luberti-2026}

M. Luberti, A. Wright, Purification of krypton from an air separation unit krypton-xenon concentrate by pressure swing adsorption, Adsorption 33 (2027) 3. [doi:10.1007/s10450-026-00728-6](https://doi.org/10.1007/s10450-026-00728-6)

*System:* Krypton purification (93 % Kr / 7 % Xe ASU concentrate) to 99.9 % and 99.99 % on activated carbon (SorboNorit B3) and 13X (Koestrolith 13X-K2): 2-bed, 6-step Skarstrom cycle with pressure equalisation and product pressurisation at 3, 6 and 9 bar. *Compared against:* paper's simulation results (gPROMS; Tables 4-6, 28 runs); a model-to-model comparison. The paper prints no measured cycle data..

**Findings.**

- Equalisation by connected valves, so the gas is conserved as in the paper (mass balance errors 0.001-0.01 %). At the paper's purge-to-feed ratios the engine reaches the target purity but recovers less krypton: 1.5-3.2 points less at 3 bar, 5.2-6.3 at 6 bar and 8.5-10.6 at 9 bar. The gap stays at matched purity (13X, 9 bar: 35.7 % against 45.0 % at 99.9 %).
- The beds equalise at 3.6 bar at 9 bar, against the paper's 5.0 bar. A hand check with the paper's own isotherm puts a conserving equalisation of two identical beds at 4.3 bar or lower, so the paper's equalisation pressures, its closed mass balance and its isotherm do not agree. Imposing the paper's pressures reproduces Fig. 8 and halves the recovery gap, but it does not conserve the gas.
- The isothermal runs (25-26) are 26 recovery points below the paper (54 % against 79.7 %), an open disagreement. Run 26 passes through a plateau at cycles 4-6 (Kr recovery 57.0 %) before it settles at 50.8 %; the CSS check does not count a cycle whose state change is rising, so the run stops at cycle 23 on the default minimum cycles.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Run01 | Kr purity | reference | 99.98 % | 99.9 % | 0.0804 pp abs. error | 0.1 pp | Table 4, Run 1 |
| Run01 | Kr recovery | reference | 16.6 % | 19.5 % | 2.9 pp abs. error | 3.3 pp | Table 4, Run 1 |
| Run01 | Bed productivity | reference | 20.28 mol/(kg h) | 23.8 mol/(kg h) | 14.8 % rel. error | 17 % | Table 4, Run 1 |
| Run01 | Kr purity in the offgas | reference | 91.73 % | 91.4 % | 0.325 pp abs. error | 0.7 pp | Table 4, Run 1 |
| Run02 | Kr purity | reference | 99.99 % | 99.93 % | 0.0618 pp abs. error | 0.09 pp | Table 4, Run 2 |
| Run02 | Kr recovery | reference | 14.41 % | 17.6 % | 3.19 pp abs. error | 3.5 pp | Table 4, Run 2 |
| Run02 | Bed productivity | reference | 17.61 mol/(kg h) | 21.5 mol/(kg h) | 18.1 % rel. error | 20 % | Table 4, Run 2 |
| Run02 | Kr purity in the offgas | reference | 91.92 % | 91.6 % | 0.317 pp abs. error | 0.7 pp | Table 4, Run 2 |
| Run03 | Kr purity | reference | 100 % | 99.97 % | 0.0277 pp abs. error | 0.05 pp | Table 4, Run 3 |
| Run03 | Kr recovery | reference | 11.15 % | 14.1 % | 2.95 pp abs. error | 3.3 pp | Table 4, Run 3 |
| Run03 | Bed productivity | reference | 13.62 mol/(kg h) | 17.2 mol/(kg h) | 20.8 % rel. error | 23 % | Table 4, Run 3 |
| Run03 | Kr purity in the offgas | reference | 92.19 % | 91.9 % | 0.291 pp abs. error | 0.6 pp | Table 4, Run 3 |
| Run04 | Kr purity | reference | 100 % | 99.99 % | 0.00929 pp abs. error | 0.03 pp | Table 4, Run 4 |
| Run04 | Kr recovery | reference | 7.889 % | 10.9 % | 3.01 pp abs. error | 3.4 pp | Table 4, Run 4 |
| Run04 | Bed productivity | reference | 9.637 mol/(kg h) | 13.3 mol/(kg h) | 27.5 % rel. error | 30 % | Table 4, Run 4 |
| Run04 | Kr purity in the offgas | reference | 92.45 % | 92.2 % | 0.246 pp abs. error | 0.6 pp | Table 4, Run 4 |
| Run05 | Kr purity | reference | 100 % | 99.9 % | 0.0982 pp abs. error | 0.12 pp | Table 4, Run 5 |
| Run05 | Kr recovery | reference | 22.6 % | 28.4 % | 5.8 pp abs. error | 6.1 pp | Table 4, Run 5 |
| Run05 | Bed productivity | reference | 39.02 mol/(kg h) | 50.1 mol/(kg h) | 22.1 % rel. error | 24 % | Table 4, Run 5 |
| Run05 | Kr purity in the offgas | reference | 91.14 % | 90.5 % | 0.637 pp abs. error | 1 pp | Table 4, Run 5 |
| Run06 | Kr purity | reference | 100 % | 99.93 % | 0.0696 pp abs. error | 0.09 pp | Table 4, Run 6 |
| Run06 | Kr recovery | reference | 20.41 % | 25.7 % | 5.29 pp abs. error | 5.6 pp | Table 4, Run 6 |
| Run06 | Bed productivity | reference | 35.22 mol/(kg h) | 45.3 mol/(kg h) | 22.2 % rel. error | 24 % | Table 4, Run 6 |
| Run06 | Kr purity in the offgas | reference | 91.36 % | 90.8 % | 0.56 pp abs. error | 0.9 pp | Table 4, Run 6 |
| Run07 | Kr purity | reference | 100 % | 99.97 % | 0.0299 pp abs. error | 0.05 pp | Table 4, Run 7 |
| Run07 | Kr recovery | reference | 18.21 % | 23.4 % | 5.19 pp abs. error | 5.5 pp | Table 4, Run 7 |
| Run07 | Bed productivity | reference | 31.44 mol/(kg h) | 41.3 mol/(kg h) | 23.9 % rel. error | 26 % | Table 4, Run 7 |
| Run07 | Kr purity in the offgas | reference | 91.57 % | 91.1 % | 0.472 pp abs. error | 0.8 pp | Table 4, Run 7 |
| Run08 | Kr purity | reference | 100 % | 99.99 % | 0.00997 pp abs. error | 0.03 pp | Table 4, Run 8 |
| Run08 | Kr recovery | reference | 16.03 % | 21.3 % | 5.27 pp abs. error | 5.6 pp | Table 4, Run 8 |
| Run08 | Bed productivity | reference | 27.67 mol/(kg h) | 37.6 mol/(kg h) | 26.4 % rel. error | 28 % | Table 4, Run 8 |
| Run08 | Kr purity in the offgas | reference | 91.77 % | 91.3 % | 0.473 pp abs. error | 0.8 pp | Table 4, Run 8 |
| Run09 | Kr purity | reference | 100 % | 99.9 % | 0.0998 pp abs. error | 0.12 pp | Table 4, Run 9 |
| Run09 | Kr recovery | reference | 22.23 % | 31.5 % | 9.27 pp abs. error | 9.6 pp | Table 4, Run 9 |
| Run09 | Bed productivity | reference | 45.13 mol/(kg h) | 64.1 mol/(kg h) | 29.6 % rel. error | 32 % | Table 4, Run 9 |
| Run09 | Kr purity in the offgas | reference | 91.17 % | 90.1 % | 1.07 pp abs. error | 1.4 pp | Table 4, Run 9 |
| Run10 | Kr purity | reference | 100 % | 99.93 % | 0.07 pp abs. error | 0.09 pp | Table 4, Run 10 |
| Run10 | Kr recovery | reference | 20.03 % | 28.5 % | 8.47 pp abs. error | 8.8 pp | Table 4, Run 10 |
| Run10 | Bed productivity | reference | 40.66 mol/(kg h) | 58 mol/(kg h) | 29.9 % rel. error | 32 % | Table 4, Run 10 |
| Run10 | Kr purity in the offgas | reference | 91.4 % | 90.5 % | 0.896 pp abs. error | 1.2 pp | Table 4, Run 10 |
| Run11 | Kr purity | reference | 100 % | 99.97 % | 0.03 pp abs. error | 0.05 pp | Table 4, Run 11 |
| Run11 | Kr recovery | reference | 17.84 % | 26.3 % | 8.46 pp abs. error | 8.8 pp | Table 4, Run 11 |
| Run11 | Bed productivity | reference | 36.21 mol/(kg h) | 53.5 mol/(kg h) | 32.3 % rel. error | 34 % | Table 4, Run 11 |
| Run11 | Kr purity in the offgas | reference | 91.61 % | 90.7 % | 0.906 pp abs. error | 1.3 pp | Table 4, Run 11 |
| Run12 | Kr purity | reference | 100 % | 99.99 % | 0.01 pp abs. error | 0.03 pp | Table 4, Run 12 |
| Run12 | Kr recovery | reference | 15.65 % | 24.2 % | 8.55 pp abs. error | 8.9 pp | Table 4, Run 12 |
| Run12 | Bed productivity | reference | 31.76 mol/(kg h) | 49.2 mol/(kg h) | 35.4 % rel. error | 37 % | Table 4, Run 12 |
| Run12 | Kr purity in the offgas | reference | 91.81 % | 91 % | 0.806 pp abs. error | 1.2 pp | Table 4, Run 12 |
| Run13 | Kr purity | reference | 99.64 % | 99.9 % | 0.259 pp abs. error | 0.29 pp | Table 5, Run 13 |
| Run13 | Kr recovery | reference | 31.93 % | 33.4 % | 1.47 pp abs. error | 1.8 pp | Table 5, Run 13 |
| Run13 | Bed productivity | reference | 26.36 mol/(kg h) | 27.6 mol/(kg h) | 4.48 % rel. error | 6 % | Table 5, Run 13 |
| Run13 | Kr purity in the offgas | reference | 90.18 % | 89.8 % | 0.382 pp abs. error | 0.7 pp | Table 5, Run 13 |
| Run14 | Kr purity | reference | 99.92 % | 99.93 % | 0.0145 pp abs. error | 0.04 pp | Table 5, Run 14 |
| Run14 | Kr recovery | reference | 28.66 % | 31.3 % | 2.64 pp abs. error | 3 pp | Table 5, Run 14 |
| Run14 | Bed productivity | reference | 23.66 mol/(kg h) | 25.8 mol/(kg h) | 8.28 % rel. error | 10 % | Table 5, Run 14 |
| Run14 | Kr purity in the offgas | reference | 90.48 % | 90.1 % | 0.384 pp abs. error | 0.7 pp | Table 5, Run 14 |
| Run15 | Kr purity | reference | 99.99 % | 99.97 % | 0.0163 pp abs. error | 0.04 pp | Table 5, Run 15 |
| Run15 | Kr recovery | reference | 25.4 % | 28.1 % | 2.7 pp abs. error | 3.1 pp | Table 5, Run 15 |
| Run15 | Bed productivity | reference | 20.97 mol/(kg h) | 23.2 mol/(kg h) | 9.61 % rel. error | 12 % | Table 5, Run 15 |
| Run15 | Kr purity in the offgas | reference | 90.84 % | 90.5 % | 0.339 pp abs. error | 0.7 pp | Table 5, Run 15 |
| Run16 | Kr purity | reference | 100 % | 99.99 % | 0.00814 pp abs. error | 0.03 pp | Table 5, Run 16 |
| Run16 | Kr recovery | reference | 22.14 % | 24.7 % | 2.56 pp abs. error | 2.9 pp | Table 5, Run 16 |
| Run16 | Bed productivity | reference | 18.28 mol/(kg h) | 20.4 mol/(kg h) | 10.4 % rel. error | 12 % | Table 5, Run 16 |
| Run16 | Kr purity in the offgas | reference | 91.19 % | 90.9 % | 0.285 pp abs. error | 0.6 pp | Table 5, Run 16 |
| Run17 | Kr purity | reference | 99.9 % | 99.9 % | 0.00187 pp abs. error | 0.03 pp | Table 5, Run 17 |
| Run17 | Kr recovery | reference | 35.83 % | 41.9 % | 6.07 pp abs. error | 6.4 pp | Table 5, Run 17 |
| Run17 | Bed productivity | reference | 41.8 mol/(kg h) | 49.9 mol/(kg h) | 16.2 % rel. error | 18 % | Table 5, Run 17 |
| Run17 | Kr purity in the offgas | reference | 89.55 % | 88.5 % | 1.05 pp abs. error | 1.4 pp | Table 5, Run 17 |
| Run18 | Kr purity | reference | 99.98 % | 99.93 % | 0.054 pp abs. error | 0.08 pp | Table 5, Run 18 |
| Run18 | Kr recovery | reference | 33.59 % | 39.9 % | 6.31 pp abs. error | 6.7 pp | Table 5, Run 18 |
| Run18 | Bed productivity | reference | 39.18 mol/(kg h) | 47.6 mol/(kg h) | 17.7 % rel. error | 20 % | Table 5, Run 18 |
| Run18 | Kr purity in the offgas | reference | 89.83 % | 88.9 % | 0.927 pp abs. error | 1.3 pp | Table 5, Run 18 |
| Run19 | Kr purity | reference | 100 % | 99.97 % | 0.0286 pp abs. error | 0.05 pp | Table 5, Run 19 |
| Run19 | Kr recovery | reference | 31.37 % | 37 % | 5.63 pp abs. error | 6 pp | Table 5, Run 19 |
| Run19 | Bed productivity | reference | 36.6 mol/(kg h) | 44.1 mol/(kg h) | 17 % rel. error | 19 % | Table 5, Run 19 |
| Run19 | Kr purity in the offgas | reference | 90.12 % | 89.3 % | 0.817 pp abs. error | 1.2 pp | Table 5, Run 19 |
| Run20 | Kr purity | reference | 100 % | 99.99 % | 0.0099 pp abs. error | 0.03 pp | Table 5, Run 20 |
| Run20 | Kr recovery | reference | 29.18 % | 34.7 % | 5.52 pp abs. error | 5.9 pp | Table 5, Run 20 |
| Run20 | Bed productivity | reference | 34.04 mol/(kg h) | 41.4 mol/(kg h) | 17.8 % rel. error | 20 % | Table 5, Run 20 |
| Run20 | Kr purity in the offgas | reference | 90.39 % | 89.7 % | 0.693 pp abs. error | 1 pp | Table 5, Run 20 |
| Run21 | Kr purity | reference | 99.96 % | 99.9 % | 0.0616 pp abs. error | 0.08 pp | Table 5, Run 21 |
| Run21 | Kr recovery | reference | 34.49 % | 45 % | 10.5 pp abs. error | 10.8 pp | Table 5, Run 21 |
| Run21 | Bed productivity | reference | 47.33 mol/(kg h) | 61.9 mol/(kg h) | 23.5 % rel. error | 26 % | Table 5, Run 21 |
| Run21 | Kr purity in the offgas | reference | 89.71 % | 88 % | 1.71 pp abs. error | 2.1 pp | Table 5, Run 21 |
| Run22 | Kr purity | reference | 100 % | 99.93 % | 0.0675 pp abs. error | 0.09 pp | Table 5, Run 22 |
| Run22 | Kr recovery | reference | 32.21 % | 42.8 % | 10.6 pp abs. error | 10.9 pp | Table 5, Run 22 |
| Run22 | Bed productivity | reference | 44.2 mol/(kg h) | 58.9 mol/(kg h) | 25 % rel. error | 27 % | Table 5, Run 22 |
| Run22 | Kr purity in the offgas | reference | 90.01 % | 88.4 % | 1.61 pp abs. error | 2 pp | Table 5, Run 22 |
| Run23 | Kr purity | reference | 100 % | 99.97 % | 0.0299 pp abs. error | 0.05 pp | Table 5, Run 23 |
| Run23 | Kr recovery | reference | 29.99 % | 40.4 % | 10.4 pp abs. error | 10.8 pp | Table 5, Run 23 |
| Run23 | Bed productivity | reference | 41.15 mol/(kg h) | 55.6 mol/(kg h) | 26 % rel. error | 28 % | Table 5, Run 23 |
| Run23 | Kr purity in the offgas | reference | 90.29 % | 88.8 % | 1.49 pp abs. error | 1.8 pp | Table 5, Run 23 |
| Run24 | Kr purity | reference | 100 % | 99.99 % | 0.01 pp abs. error | 0.03 pp | Table 5, Run 24 |
| Run24 | Kr recovery | reference | 27.79 % | 37.3 % | 9.51 pp abs. error | 9.9 pp | Table 5, Run 24 |
| Run24 | Bed productivity | reference | 38.13 mol/(kg h) | 51.3 mol/(kg h) | 25.7 % rel. error | 28 % | Table 5, Run 24 |
| Run24 | Kr purity in the offgas | reference | 90.56 % | 89.3 % | 1.26 pp abs. error | 1.6 pp | Table 5, Run 24 |
| Run25 | Kr purity | reference | 100 % | 99.9 % | 0.1 pp abs. error | 0.12 pp | Table 6, Run 25 |
| Run25 | Kr recovery | reference | 54.03 % | 79.7 % | 25.7 pp abs. error | 26 pp | Table 6, Run 25 |
| Run25 | Bed productivity | reference | 74.14 mol/(kg h) | 109.6 mol/(kg h) | 32.4 % rel. error | 34 % | Table 6, Run 25 |
| Run25 | Kr purity in the offgas | reference | 85.93 % | 73 % | 12.9 pp abs. error | 13.3 pp | Table 6, Run 25 |
| Run26 | Kr purity | reference | 100 % | 99.99 % | 0.01 pp abs. error | 0.03 pp | Table 6, Run 26 |
| Run26 | Kr recovery | reference | 50.8 % | 77 % | 26.2 pp abs. error | 26.6 pp | Table 6, Run 26 |
| Run26 | Bed productivity | reference | 69.7 mol/(kg h) | 105.9 mol/(kg h) | 34.2 % rel. error | 36 % | Table 6, Run 26 |
| Run26 | Kr purity in the offgas | reference | 86.73 % | 75.3 % | 11.4 pp abs. error | 11.8 pp | Table 6, Run 26 |
| Run27 | Kr purity | reference | 99.96 % | 99.9 % | 0.0552 pp abs. error | 0.08 pp | Table 6, Run 27 |
| Run27 | Kr recovery | reference | 28.97 % | 36.1 % | 7.13 pp abs. error | 7.5 pp | Table 6, Run 27 |
| Run27 | Bed productivity | reference | 39.75 mol/(kg h) | 49.6 mol/(kg h) | 19.9 % rel. error | 22 % | Table 6, Run 27 |
| Run27 | Kr purity in the offgas | reference | 90.43 % | 89.5 % | 0.932 pp abs. error | 1.3 pp | Table 6, Run 27 |
| Run28 | Kr purity | reference | 100 % | 99.99 % | 0.00977 pp abs. error | 0.03 pp | Table 6, Run 28 |
| Run28 | Kr recovery | reference | 20.21 % | 27.5 % | 7.29 pp abs. error | 7.6 pp | Table 6, Run 28 |
| Run28 | Bed productivity | reference | 27.73 mol/(kg h) | 37.8 mol/(kg h) | 26.6 % rel. error | 29 % | Table 6, Run 28 |
| Run28 | Kr purity in the offgas | reference | 91.38 % | 90.6 % | 0.78 pp abs. error | 1.1 pp | Table 6, Run 28 |

??? note "Notes on these comparisons"

    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; activated carbon (SorboNorit B3), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 3.0 bar, non-isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 6.0 bar, non-isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, isothermal, equilibrium theory; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, isothermal, equilibrium theory; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, isothermal, equilibrium theory; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, isothermal, equilibrium theory; Eq. 4 (BD and PU offgas)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, LDF mass transfer; Eq. 1
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, LDF mass transfer; Eq. 2 (net of purge and PR)
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, LDF mass transfer; Eq. 3, mol Kr per kg adsorbent of one bed per hour
    - paper's simulation (gPROMS) at cyclic steady state; 13X zeolite (Koestrolith 13X-K2), P_AD = 9.0 bar, non-isothermal, LDF mass transfer; Eq. 4 (BD and PU offgas)

Input decks, assumptions and known discrepancies: [`core/test/papers/luberti_2026/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/luberti_2026/README.md).

## Schell et al. (2013) {#schell-2013}

J. Schell, N. Casas, D. Marx, M. Mazzotti, Precombustion CO2 Capture by Pressure Swing Adsorption (PSA): Comparison of Laboratory PSA Experiments and Simulations, Industrial & Engineering Chemistry Research 52 (2013) 8311-8322. [doi:10.1021/ie3026532](https://doi.org/10.1021/ie3026532)

*System:* H2 PSA: CO2/H2 (50/50) on AP3-60 activated carbon in two 1.2 m columns at 10, 20 and 30 bar, with pressure equalisation, co-current feed pressurisation and a counter-current feed purge. *Compared against:* measured purity and recovery (Table 2), thermocouples (Fig. 6, digitised) and equalisation pressures (Fig. 7, digitised); the paper's own simulations (Figs. 7 and 9, digitised).

**Findings.**

- The engine reproduces the paper's own model: over the 20 bar runs with 20 to 100 s of adsorption, the purity and the recovery of H2 and CO2 agree to 1.5 percentage points (2.5 for the H2 recovery at 20 s), and the equalisation pressures at 10, 20 and 30 bar to 0.09 bar.
- Against the experiment, the H2 purity is 1.2 to 3.2 points off and the H2 recovery 2.0 to 6.1 points (printed uncertainty 1.5 and 3.5 to 5.8 points). The paper's model has the same differences: the measured purity falls more quickly with the adsorption time than either model gives. The measured equalisation pressures are 0.5 to 1.5 bar higher than in both models.
- The bed temperatures agree to 2.3 K (10 bar), 3.4 K (20 bar) and 4.0 K (30 bar) pooled RMSE for swings of up to 55 K. This is not an independent prediction: the authors selected the heat of adsorption of CO2, the blowdown rate and the 10 bar feed flow with these experiments. The paper's gas conductivity (0.04 W/(m K)) matters: the engine's mixture value for CO2/H2 (0.1) lowers the H2 recovery by 2.5 points, so the constant conductivity was added as an option.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Fig6_10bar_40s | bed temperature at z = 10 cm vs experiment | experiment | curve | digitised data | 1.99 K RMSE | 2.2 K | Fig. 6c (digitised symbols) |
| Fig6_10bar_40s | bed temperature at z = 35 cm vs experiment | experiment | curve | digitised data | 2.4 K RMSE | 2.6 K | Fig. 6c (digitised symbols) |
| Fig6_10bar_40s | bed temperature at z = 60 cm vs experiment | experiment | curve | digitised data | 4 K RMSE | 4.2 K | Fig. 6c (digitised symbols) |
| Fig6_10bar_40s | bed temperature at z = 85 cm vs experiment | experiment | curve | digitised data | 0.532 K RMSE | 0.65 K | Fig. 6c (digitised symbols) |
| Fig6_10bar_40s | bed temperature at z = 110 cm vs experiment | experiment | curve | digitised data | 1.44 K RMSE | 1.6 K | Fig. 6c (digitised symbols) |
| Fig6_10bar_40s | pressure after equalisation vs experiment | experiment | 4.964 bar | 5.51 bar | 0.546 bar abs. error | 0.6 bar | Fig. 7 (digitised asterisk) |
| Fig6_10bar_40s | pressure after equalisation vs paper model | paper model | 4.964 bar | 5 bar | 0.0362 bar abs. error | 0.08 bar | Fig. 7 (digitised circle) |
| Fig6_20bar_40s | bed temperature at z = 10 cm vs experiment | experiment | curve | digitised data | 3.89 K RMSE | 4.1 K | Fig. 6b (digitised symbols) |
| Fig6_20bar_40s | bed temperature at z = 35 cm vs experiment | experiment | curve | digitised data | 1.99 K RMSE | 2.2 K | Fig. 6b (digitised symbols) |
| Fig6_20bar_40s | bed temperature at z = 60 cm vs experiment | experiment | curve | digitised data | 2.7 K RMSE | 2.9 K | Fig. 6b (digitised symbols) |
| Fig6_20bar_40s | bed temperature at z = 85 cm vs experiment | experiment | curve | digitised data | 3.19 K RMSE | 3.4 K | Fig. 6b (digitised symbols) |
| Fig6_20bar_40s | bed temperature at z = 110 cm vs experiment | experiment | curve | digitised data | 4.62 K RMSE | 4.9 K | Fig. 6b (digitised symbols) |
| Fig6_20bar_40s | pressure after equalisation vs experiment | experiment | 8.603 bar | 9.5 bar | 0.897 bar abs. error | 1 bar | Fig. 7 (digitised asterisk) |
| Fig6_20bar_40s | pressure after equalisation vs paper model | paper model | 8.603 bar | 8.69 bar | 0.0866 bar abs. error | 0.13 bar | Fig. 7 (digitised circle) |
| Fig6_30bar_35s | bed temperature at z = 10 cm vs experiment | experiment | curve | digitised data | 2.59 K RMSE | 2.8 K | Fig. 6a (digitised symbols) |
| Fig6_30bar_35s | bed temperature at z = 35 cm vs experiment | experiment | curve | digitised data | 2.2 K RMSE | 2.4 K | Fig. 6a (digitised symbols) |
| Fig6_30bar_35s | bed temperature at z = 60 cm vs experiment | experiment | curve | digitised data | 4.07 K RMSE | 4.3 K | Fig. 6a (digitised symbols) |
| Fig6_30bar_35s | bed temperature at z = 85 cm vs experiment | experiment | curve | digitised data | 4.12 K RMSE | 4.3 K | Fig. 6a (digitised symbols) |
| Fig6_30bar_35s | bed temperature at z = 110 cm vs experiment | experiment | curve | digitised data | 6.03 K RMSE | 6.3 K | Fig. 6a (digitised symbols) |
| Fig6_30bar_35s | pressure after equalisation vs experiment | experiment | 12.13 bar | 13.61 bar | 1.48 bar abs. error | 1.6 bar | Fig. 7 (digitised asterisk) |
| Fig6_30bar_35s | pressure after equalisation vs paper model | paper model | 12.13 bar | 12.21 bar | 0.0768 bar abs. error | 0.12 bar | Fig. 7 (digitised circle) |
| Table2_20bar_100s | H2 purity vs experiment | experiment | 74.98 % | 71.8 % | 3.18 pp abs. error | 3.4 pp | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | H2 purity vs paper model | paper model | 74.98 % | 75.2 % | 0.216 pp abs. error | 0.35 pp | Fig. 9 (digitised line) |
| Table2_20bar_100s | H2 purity vs repeat experiment | experiment | 74.98 % | 72.5 % | 2.48 pp abs. error | info | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | H2 recovery vs experiment | experiment | 91.79 % | 93.8 % | 2.01 pp abs. error | 2.3 pp | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | H2 recovery vs paper model | paper model | 91.79 % | 91.2 % | 0.586 pp abs. error | 0.75 pp | Fig. 9 (digitised line) |
| Table2_20bar_100s | H2 recovery vs repeat experiment | experiment | 91.79 % | 95.4 % | 3.61 pp abs. error | info | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | CO2 purity vs experiment | experiment | 89.41 % | 91.1 % | 1.69 pp abs. error | 1.9 pp | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | CO2 purity vs paper model | paper model | 89.41 % | 88.9 % | 0.513 pp abs. error | 0.65 pp | Fig. 9 (digitised line) |
| Table2_20bar_100s | CO2 purity vs repeat experiment | experiment | 89.41 % | 93.4 % | 3.99 pp abs. error | info | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | CO2 recovery vs experiment | experiment | 69.38 % | 63.1 % | 6.28 pp abs. error | 6.6 pp | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_100s | CO2 recovery vs paper model | paper model | 69.38 % | 70 % | 0.621 pp abs. error | 0.8 pp | Fig. 9 (digitised line) |
| Table2_20bar_100s | CO2 recovery vs repeat experiment | experiment | 69.38 % | 63.9 % | 5.48 pp abs. error | info | Table 2, t_ads = 100 s, p_high = 20 bar |
| Table2_20bar_20s | H2 purity vs experiment | experiment | 92.19 % | 95.2 % | 3.01 pp abs. error | 3.2 pp | Table 2, t_ads = 20 s, p_high = 20 bar |
| Table2_20bar_20s | H2 purity vs paper model | paper model | 92.19 % | 92.3 % | 0.109 pp abs. error | 0.2 pp | Fig. 9 (digitised line) |
| Table2_20bar_20s | H2 recovery vs experiment | experiment | 56.32 % | 62 % | 5.68 pp abs. error | 6 pp | Table 2, t_ads = 20 s, p_high = 20 bar |
| Table2_20bar_20s | H2 recovery vs paper model | paper model | 56.32 % | 53.9 % | 2.42 pp abs. error | 2.6 pp | Fig. 9 (digitised line) |
| Table2_20bar_20s | CO2 purity vs experiment | experiment | 68.56 % | 71.9 % | 3.34 pp abs. error | 3.6 pp | Table 2, t_ads = 20 s, p_high = 20 bar |
| Table2_20bar_20s | CO2 purity vs paper model | paper model | 68.56 % | 67.3 % | 1.26 pp abs. error | 1.4 pp | Fig. 9 (digitised line) |
| Table2_20bar_20s | CO2 recovery vs experiment | experiment | 95.23 % | 96.9 % | 1.67 pp abs. error | 1.8 pp | Table 2, t_ads = 20 s, p_high = 20 bar |
| Table2_20bar_20s | CO2 recovery vs paper model | paper model | 95.23 % | 95.2 % | 0.03 pp abs. error | 0.2 pp | Fig. 9 (digitised line) |
| Table2_20bar_40s | H2 purity vs experiment | experiment | 92.21 % | 93.4 % | 1.19 pp abs. error | 1.4 pp | Table 2, t_ads = 40 s, p_high = 20 bar |
| Table2_20bar_40s | H2 purity vs paper model | paper model | 92.21 % | 92 % | 0.215 pp abs. error | 0.35 pp | Fig. 9 (digitised line) |
| Table2_20bar_40s | H2 recovery vs experiment | experiment | 76.94 % | 74.4 % | 2.54 pp abs. error | 2.8 pp | Table 2, t_ads = 40 s, p_high = 20 bar |
| Table2_20bar_40s | H2 recovery vs paper model | paper model | 76.94 % | 77.2 % | 0.263 pp abs. error | 0.4 pp | Fig. 9 (digitised line) |
| Table2_20bar_40s | CO2 purity vs experiment | experiment | 80.21 % | 78.7 % | 1.51 pp abs. error | 1.7 pp | Table 2, t_ads = 40 s, p_high = 20 bar |
| Table2_20bar_40s | CO2 purity vs paper model | paper model | 80.21 % | 80.4 % | 0.186 pp abs. error | 0.3 pp | Fig. 9 (digitised line) |
| Table2_20bar_40s | CO2 recovery vs experiment | experiment | 93.51 % | 94.8 % | 1.29 pp abs. error | 1.5 pp | Table 2, t_ads = 40 s, p_high = 20 bar |
| Table2_20bar_40s | CO2 recovery vs paper model | paper model | 93.51 % | 93.3 % | 0.206 pp abs. error | 0.35 pp | Fig. 9 (digitised line) |
| Table2_20bar_60s | H2 purity vs experiment | experiment | 90.11 % | 88.5 % | 1.61 pp abs. error | 1.8 pp | Table 2, t_ads = 60 s, p_high = 20 bar |
| Table2_20bar_60s | H2 purity vs paper model | paper model | 90.11 % | 88.7 % | 1.41 pp abs. error | 1.6 pp | Fig. 9 (digitised line) |
| Table2_20bar_60s | H2 recovery vs experiment | experiment | 86.94 % | 93 % | 6.06 pp abs. error | 6.4 pp | Table 2, t_ads = 60 s, p_high = 20 bar |
| Table2_20bar_60s | H2 recovery vs paper model | paper model | 86.94 % | 86.6 % | 0.344 pp abs. error | 0.5 pp | Fig. 9 (digitised line) |
| Table2_20bar_60s | CO2 purity vs experiment | experiment | 87.39 % | 92.6 % | 5.21 pp abs. error | 5.5 pp | Table 2, t_ads = 60 s, p_high = 20 bar |
| Table2_20bar_60s | CO2 purity vs paper model | paper model | 87.39 % | 86.9 % | 0.486 pp abs. error | 0.6 pp | Fig. 9 (digitised line) |
| Table2_20bar_60s | CO2 recovery vs experiment | experiment | 90.46 % | 88 % | 2.46 pp abs. error | 2.7 pp | Table 2, t_ads = 60 s, p_high = 20 bar |
| Table2_20bar_60s | CO2 recovery vs paper model | paper model | 90.46 % | 89 % | 1.46 pp abs. error | 1.6 pp | Fig. 9 (digitised line) |

??? note "Notes on these comparisons"

    - RMSE over 53 digitised points
    - RMSE over 52 digitised points
    - RMSE over 46 digitised points
    - RMSE over 36 digitised points
    - RMSE over 56 digitised points
    - RMSE over 48 digitised points
    - RMSE over 55 digitised points
    - RMSE over 27 digitised points
    - RMSE over 37 digitised points
    - RMSE over 40 digitised points
    - RMSE over 42 digitised points
    - RMSE over 45 digitised points
    - measured at cyclic steady state; printed uncertainty +/- 1.5
    - measured at cyclic steady state; printed uncertainty +/- 1.5; the paper ran this experiment twice
    - measured at cyclic steady state; printed uncertainty +/- 3.5
    - measured at cyclic steady state; printed uncertainty +/- 3.7; the paper ran this experiment twice
    - measured at cyclic steady state; printed uncertainty +/- 5.1; CO2 value computed by difference from the H2 measurement
    - measured at cyclic steady state; printed uncertainty +/- 5.4; CO2 value computed by difference from the H2 measurement; the paper ran this experiment twice
    - measured at cyclic steady state; printed uncertainty +/- 3.5; CO2 value computed by difference from the H2 measurement
    - measured at cyclic steady state; printed uncertainty +/- 3.7; CO2 value computed by difference from the H2 measurement; the paper ran this experiment twice
    - measured at cyclic steady state; printed uncertainty +/- 5.8
    - measured at cyclic steady state; printed uncertainty +/- 4.3; CO2 value computed by difference from the H2 measurement
    - measured at cyclic steady state; printed uncertainty +/- 5.8; CO2 value computed by difference from the H2 measurement
    - measured at cyclic steady state; printed uncertainty +/- 5.7
    - measured at cyclic steady state; printed uncertainty +/- 4.7; CO2 value computed by difference from the H2 measurement
    - measured at cyclic steady state; printed uncertainty +/- 5.7; CO2 value computed by difference from the H2 measurement
    - measured at cyclic steady state; printed uncertainty +/- 5.5
    - measured at cyclic steady state; printed uncertainty +/- 5.4; CO2 value computed by difference from the H2 measurement

Input decks, assumptions and known discrepancies: [`core/test/papers/schell_2013/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/schell_2013/README.md).

## Yáñez et al. (2020) {#yanez-2020}

M. Yáñez, F. Relvas, A. Ortiz, D. Gorri, A. Mendes, I. Ortiz, PSA purification of waste hydrogen from ammonia plants to fuel cell grade, Separation and Purification Technology 240 (2020) 116334. Values from the open-access source of the same work: M. Yáñez, PhD thesis, Universidad de Cantabria (2019), Chapter 4. [doi:10.1016/j.seppur.2019.116334](https://doi.org/10.1016/j.seppur.2019.116334)

*System:* H2 purification PSA: simulated ammonia purge gas (H2/N2/CH4/Ar 58/25/15/2) on zeolite 5A in four 0.345 m columns at 7 to 9 bar, with product purge, one pressure equalisation and product backfill; breakthrough of the same gases in He on the same zeolite. *Compared against:* measured H2 recovery and purity (Table 4.10); measured breakthrough curves and thermocouples and the author's Aspen simulation (Figs. 4.13, 4.15 and 4.16, digitised).

**Findings.**

- The PSA is a prediction with no fitted value: the thesis did not simulate it. The trends agree (correlation 0.99 and slope 1.0 for the H2 recovery of 27 runs), but the recovery is 9.2 points too low (standard deviation 2.1 points).
- The product is too pure: the measured N2 + Ar is a median of 42 times the engine's value, in the correct order of the runs. This case is evidence for trends, not for an absolute recovery or a ppm purity.
- The probable cause of the recovery difference is the last pressurisation. If the backfill valve is slow and the last 4 s are an equalisation with the producing bed, as one sentence of the thesis says, the difference is 1.5 points. The thesis gives no valve setting, so the tests do not use this variant.
- The breakthrough times agree with the author's model to 2 to 6 % for H2, Ar and CH4 and to 11 to 12 % for N2. The measured times are later by a constant 11 to 15 s, which is probably the dead volume between the bed and the analyser (not given).

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Breakthrough_Ar_1bar | Ar half-height time vs experiment | experiment | 85.02 s | 104.1 s | 18.3 % rel. error | 20 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_Ar_1bar | Ar half-height time vs paper model | paper model | 85.02 s | 88.04 s | 3.43 % rel. error | 4 % | Fig. 4.15, 4.16 |
| Breakthrough_Ar_1bar | Ar curve vs paper model | paper model | curve | digitised data | 3.4 % NRMSE | 4 % | Fig. 4.15, 4.16 |
| Breakthrough_Ar_4p5bar | Ar half-height time vs experiment | experiment | 69.79 s | 86.75 s | 19.6 % rel. error | 21 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_CH4_1bar | CH4 half-height time vs experiment | experiment | 318.3 s | 339.4 s | 6.23 % rel. error | 7 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_CH4_1bar | CH4 half-height time vs paper model | paper model | 318.3 s | 325 s | 2.08 % rel. error | 3 % | Fig. 4.15, 4.16 |
| Breakthrough_CH4_1bar | CH4 curve vs paper model | paper model | curve | digitised data | 2.53 % NRMSE | 3 % | Fig. 4.15, 4.16 |
| Breakthrough_CH4_1bar | bed temperature at the bottom thermocouple vs experiment | experiment | curve | digitised data | 0.469 K RMSE | 0.55 K | Fig. 4.15, 4.16 |
| Breakthrough_CH4_1bar | bed temperature at the top thermocouple vs experiment | experiment | curve | digitised data | 0.21 K RMSE | 0.25 K | Fig. 4.15, 4.16 |
| Breakthrough_CH4_4p5bar | CH4 half-height time vs experiment | experiment | 218.1 s | 236.1 s | 7.63 % rel. error | 8.5 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_H2_1bar | H2 half-height time vs experiment | experiment | 28.68 s | 42.4 s | 32.4 % rel. error | 34 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_H2_1bar | H2 half-height time vs paper model | paper model | 28.68 s | 30.15 s | 4.88 % rel. error | 5.5 % | Fig. 4.15, 4.16 |
| Breakthrough_H2_1bar | H2 curve vs paper model | paper model | curve | digitised data | 3.3 % NRMSE | 4 % | Fig. 4.15, 4.16 |
| Breakthrough_H2_4p5bar | H2 half-height time vs experiment | experiment | 23.71 s | 35.29 s | 32.8 % rel. error | 34.5 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_N2_1bar | N2 half-height time vs experiment | experiment | 209.4 s | 232.2 s | 9.83 % rel. error | 11 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_N2_1bar | N2 half-height time vs paper model | paper model | 209.4 s | 238.1 s | 12.1 % rel. error | 13 % | Fig. 4.15, 4.16 |
| Breakthrough_N2_1bar | N2 curve vs paper model | paper model | curve | digitised data | 14 % NRMSE | 15 % | Fig. 4.15, 4.16 |
| Breakthrough_N2_1bar | bed temperature at the bottom thermocouple vs experiment | experiment | curve | digitised data | 0.364 K RMSE | 0.4 K | Fig. 4.15, 4.16 |
| Breakthrough_N2_1bar | bed temperature at the top thermocouple vs experiment | experiment | curve | digitised data | 0.247 K RMSE | 0.3 K | Fig. 4.15, 4.16 |
| Breakthrough_N2_4p5bar | N2 half-height time vs experiment | experiment | 143.5 s | 155.4 s | 7.65 % rel. error | 8.5 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_mixture_1bar | H2 half-height time vs experiment | experiment | 40.32 s | 58.81 s | 31.4 % rel. error | 33 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_mixture_1bar | H2 half-height time vs paper model | paper model | 40.32 s | 42.39 s | 4.89 % rel. error | 6 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | H2 curve vs paper model | paper model | curve | digitised data | 10.4 % NRMSE | 12 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | Ar half-height time vs experiment | experiment | 113.1 s | 133.4 s | 15.2 % rel. error | 17 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_mixture_1bar | Ar half-height time vs paper model | paper model | 113.1 s | 119 s | 4.97 % rel. error | 6 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | Ar curve vs paper model | paper model | curve | digitised data | 22.4 % NRMSE | 24 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | N2 half-height time vs experiment | experiment | 214.5 s | 260.1 s | 17.5 % rel. error | 19 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_mixture_1bar | N2 half-height time vs paper model | paper model | 214.5 s | 241.7 s | 11.2 % rel. error | 12.5 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | N2 curve vs paper model | paper model | curve | digitised data | 20 % NRMSE | 21 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | CH4 half-height time vs experiment | experiment | 297.2 s | 346.2 s | 14.2 % rel. error | 15.5 % | Fig. 4.13, 4.15, 4.16 |
| Breakthrough_mixture_1bar | CH4 half-height time vs paper model | paper model | 297.2 s | 305 s | 2.57 % rel. error | 3.5 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | CH4 curve vs paper model | paper model | curve | digitised data | 4.39 % NRMSE | 5 % | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | bed temperature at the bottom thermocouple vs experiment | experiment | curve | digitised data | 0.555 K RMSE | 0.6 K | Fig. 4.15, 4.16 |
| Breakthrough_mixture_1bar | bed temperature at the top thermocouple vs experiment | experiment | curve | digitised data | 0.457 K RMSE | 0.5 K | Fig. 4.15, 4.16 |
| Table4.10_Run09 | H2 recovery vs experiment | experiment | 52.73 % | 62.1 % | 9.37 pp abs. error | 9.6 pp | Table 4.10, run 9 (P_h 8 bar, t_ad 75 s, P/F 0.09) |
| Table4.10_Run09 | H2 purity vs experiment | experiment | 100 % | 99.84 % | 0.157 pp abs. error | 0.17 pp | Table 4.10, run 9 (P_h 8 bar, t_ad 75 s, P/F 0.09) |
| Table4.10_Run09 | N2 + Ar in the H2 product vs experiment | experiment | 34.38 ppm | 1551 ppm | 1520 ppm abs. error | info | Table 4.10, run 9 (P_h 8 bar, t_ad 75 s, P/F 0.09) |
| Table4.10_Run12 | H2 recovery vs experiment | experiment | 48.5 % | 60.6 % | 12.1 pp abs. error | 12.3 pp | Table 4.10, run 12 (P_h 7 bar, t_ad 60 s, P/F 0.09) |
| Table4.10_Run12 | H2 purity vs experiment | experiment | 100 % | 99.82 % | 0.176 pp abs. error | 0.19 pp | Table 4.10, run 12 (P_h 7 bar, t_ad 60 s, P/F 0.09) |
| Table4.10_Run12 | N2 + Ar in the H2 product vs experiment | experiment | 38.56 ppm | 1764 ppm | 1730 ppm abs. error | info | Table 4.10, run 12 (P_h 7 bar, t_ad 60 s, P/F 0.09) |
| Table4.10_Run15 | H2 recovery vs experiment | experiment | 26.62 % | 37.4 % | 10.8 pp abs. error | 11 pp | Table 4.10, run 15 (P_h 9 bar, t_ad 60 s, P/F 0.13) |
| Table4.10_Run15 | H2 purity vs experiment | experiment | 100 % | 99.98 % | 0.02 pp abs. error | 0.03 pp | Table 4.10, run 15 (P_h 9 bar, t_ad 60 s, P/F 0.13) |
| Table4.10_Run15 | N2 + Ar in the H2 product vs experiment | experiment | 0.3593 ppm | 100 ppm | 99.6 ppm abs. error | info | Table 4.10, run 15 (P_h 9 bar, t_ad 60 s, P/F 0.13) |
| Table4.10_Run18 | H2 recovery vs experiment | experiment | 65.34 % | 75.4 % | 10.1 pp abs. error | 10.3 pp | Table 4.10, run 18 (P_h 7 bar, t_ad 90 s, P/F 0.09) |
| Table4.10_Run18 | H2 purity vs experiment | experiment | 99.88 % | 99.12 % | 0.76 pp abs. error | 0.8 pp | Table 4.10, run 18 (P_h 7 bar, t_ad 90 s, P/F 0.09) |
| Table4.10_Run18 | N2 + Ar in the H2 product vs experiment | experiment | 1196 ppm | 8820 ppm | 7620 ppm abs. error | info | Table 4.10, run 18 (P_h 7 bar, t_ad 90 s, P/F 0.09) |
| Table4.10_Run21 | H2 recovery vs experiment | experiment | 69.63 % | 79.5 % | 9.87 pp abs. error | 10.1 pp | Table 4.10, run 21 (P_h 8 bar, t_ad 90 s, P/F 0.04) |
| Table4.10_Run21 | H2 purity vs experiment | experiment | 99.62 % | 98.27 % | 1.35 pp abs. error | 1.4 pp | Table 4.10, run 21 (P_h 8 bar, t_ad 90 s, P/F 0.04) |
| Table4.10_Run21 | N2 + Ar in the H2 product vs experiment | experiment | 3831 ppm | 16040 ppm | 12200 ppm abs. error | info | Table 4.10, run 21 (P_h 8 bar, t_ad 90 s, P/F 0.04) |
| Table4.10_Run24 | H2 recovery vs experiment | experiment | 43.48 % | 51.4 % | 7.92 pp abs. error | 8.1 pp | Table 4.10, run 24 (P_h 9 bar, t_ad 90 s, P/F 0.16) |
| Table4.10_Run24 | H2 purity vs experiment | experiment | 100 % | 99.98 % | 0.0191 pp abs. error | 0.03 pp | Table 4.10, run 24 (P_h 9 bar, t_ad 90 s, P/F 0.16) |
| Table4.10_Run24 | N2 + Ar in the H2 product vs experiment | experiment | 9.353 ppm | 245 ppm | 236 ppm abs. error | info | Table 4.10, run 24 (P_h 9 bar, t_ad 90 s, P/F 0.16) |

??? note "Notes on these comparisons"

    - first time the curve reaches 0.01 (reference time interpolated from the digitised points)
    - RMSE over the feed mole fraction
    - first time the curve reaches 0.075 (reference time interpolated from the digitised points)
    - RMSE over 70 digitised points
    - first time the curve reaches 0.1 (reference time interpolated from the digitised points)
    - first time the curve reaches 0.125 (reference time interpolated from the digitised points)
    - measured at cyclic steady state
    - measured at cyclic steady state; the engine's front is sharper than the measured one (README)
    - printed as +99.98: the value is a lower bound
    - below the detection limit: the value is an upper bound; the engine's front is sharper than the measured one (README)

Input decks, assumptions and known discrepancies: [`core/test/papers/yanez_2020/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/yanez_2020/README.md).

## Ferreira et al. (2015) {#ferreira-2015}

D. Ferreira, P. Bárcia, R. D. Whitley, A. Mendes, Single-Stage Vacuum Pressure Swing Adsorption for Producing High-Purity Oxygen from Air, Industrial & Engineering Chemistry Research 54 (2015) 9591-9604. Values from the open-access source of the same work: D. Ferreira, PhD thesis, Universidade do Porto (2016), Chapters III and IV. [doi:10.1021/acs.iecr.5b02151](https://doi.org/10.1021/acs.iecr.5b02151)

*System:* Air separation VPSA: 99 % O2 from dry air (N2/O2/Ar 78/21/1) on AgLiLSX in two 0.404 m columns between 0.3 and 1.4 to 1.6 bar, with vacuum purge, pressure equalisation and product backfill; breakthrough of N2, O2, Ar and air on the same adsorbent. *Compared against:* measured O2 purity and recovery and the author's Aspen simulation (Tables 4.5 and 4.7); measured pressure history (Fig. 4.4, digitised); measured breakthrough times (Section 3.3.2).

**Findings.**

- The O2 purity agrees with the measurement to 0.15 points in all 34 lab runs (98.8 to 99.1 % O2, the remainder is Ar).
- The O2 recovery has the correct trend (correlation 0.99) but it is 0.89 times the measured value in all the runs: 0.8 points of 6 to 10 %. The author's model does not have this difference. The cause is open: no single change in the attribution table closes it and keeps the purity.
- The valve and pump coefficients are not printed. They were set with the measured pressure history of run 31 (RMSE 0.044 bar) and not changed for the other runs. No constant was set with a purity or a recovery.
- The purity depends on the rate model: with the LDF constants that the author fitted to the breakthrough curves, the purity is 92 %. The macropore rate of the author's VPSA model gives 99.1 %.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| Breakthrough_Ar | Argon breakthrough time vs experiment | experiment | 157.4 s | 167 s | 5.76 % rel. error | 6.5 % | Section 3.3.2 |
| Breakthrough_N2 | Nitrogen breakthrough time vs experiment | experiment | 444.5 s | 468 s | 5.02 % rel. error | 5.5 % | Section 3.3.2 |
| Breakthrough_O2 | Oxygen breakthrough time vs experiment | experiment | 143.7 s | 155 s | 7.3 % rel. error | 8 % | Section 3.3.2 |
| Breakthrough_air | Argon breakthrough time vs experiment | experiment | 300.2 s | 323 s | 7.04 % rel. error | 8 % | Section 3.3.2, Fig. 3.12 |
| Breakthrough_air | Nitrogen breakthrough time vs experiment | experiment | 526 s | 510 s | 3.13 % rel. error | 3.5 % | Section 3.3.2, Fig. 3.12 |
| Breakthrough_air | Oxygen breakthrough time vs experiment | experiment | 287.7 s | 315 s | 8.67 % rel. error | 9.5 % | Section 3.3.2, Fig. 3.12 |
| Breakthrough_air_O2_bed | Argon breakthrough time vs experiment | experiment | 281.4 s | 266 s | 5.78 % rel. error | 6.5 % | Section 3.3.2, Fig. 3.14 |
| Breakthrough_air_O2_bed | Nitrogen breakthrough time vs experiment | experiment | 536.8 s | 526 s | 2.05 % rel. error | 2.5 % | Section 3.3.2, Fig. 3.14 |
| Run10 | O2 purity vs experiment | experiment | 98.95 % | 99.02 % | 0.0703 pp abs. error | 0.15 pp | Table 4.5, run 10 (t_PR 10 s, t_AD 6 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run10 | O2 recovery vs experiment | experiment | 6.535 % | 7.42 % | 0.885 pp abs. error | 0.94 pp | Table 4.5, run 10 (t_PR 10 s, t_AD 6 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run10 | O2 purity vs paper model | paper model | 98.95 % | 99.04 % | 0.0903 pp abs. error | 0.17 pp | Table 4.5, run 10 (t_PR 10 s, t_AD 6 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run10 | O2 recovery vs paper model | paper model | 6.535 % | 7.32 % | 0.785 pp abs. error | 0.84 pp | Table 4.5, run 10 (t_PR 10 s, t_AD 6 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run24 | O2 purity vs experiment | experiment | 99.1 % | 99.03 % | 0.067 pp abs. error | 0.07 pp | Table 4.5, run 24 (t_PR 7 s, t_AD 9 s, t_B 1 s, F_PG 0.25 LSTP/min, P_H 1.5 bar) |
| Run24 | O2 recovery vs experiment | experiment | 6.859 % | 7.69 % | 0.831 pp abs. error | 0.88 pp | Table 4.5, run 24 (t_PR 7 s, t_AD 9 s, t_B 1 s, F_PG 0.25 LSTP/min, P_H 1.5 bar) |
| Run24 | O2 purity vs paper model | paper model | 99.1 % | 99.04 % | 0.057 pp abs. error | 0.06 pp | Table 4.5, run 24 (t_PR 7 s, t_AD 9 s, t_B 1 s, F_PG 0.25 LSTP/min, P_H 1.5 bar) |
| Run24 | O2 recovery vs paper model | paper model | 6.859 % | 7.71 % | 0.851 pp abs. error | 0.9 pp | Table 4.5, run 24 (t_PR 7 s, t_AD 9 s, t_B 1 s, F_PG 0.25 LSTP/min, P_H 1.5 bar) |
| Run25 | O2 purity vs experiment | experiment | 98.9 % | 98.83 % | 0.0696 pp abs. error | 0.08 pp | Table 4.5, run 25 (t_PR 10 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.4 bar) |
| Run25 | O2 recovery vs experiment | experiment | 8.735 % | 9.63 % | 0.895 pp abs. error | 0.95 pp | Table 4.5, run 25 (t_PR 10 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.4 bar) |
| Run25 | O2 purity vs paper model | paper model | 98.9 % | 98.86 % | 0.0396 pp abs. error | 0.05 pp | Table 4.5, run 25 (t_PR 10 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.4 bar) |
| Run25 | O2 recovery vs paper model | paper model | 8.735 % | 9.51 % | 0.775 pp abs. error | 0.83 pp | Table 4.5, run 25 (t_PR 10 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.4 bar) |
| Run3 | O2 purity vs experiment | experiment | 98.93 % | 98.98 % | 0.0505 pp abs. error | 0.13 pp | Table 4.5, run 3 (t_PR 4 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run3 | O2 recovery vs experiment | experiment | 6.502 % | 7.33 % | 0.828 pp abs. error | 0.88 pp | Table 4.5, run 3 (t_PR 4 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run3 | O2 purity vs paper model | paper model | 98.93 % | 98.88 % | 0.0495 pp abs. error | 0.06 pp | Table 4.5, run 3 (t_PR 4 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run3 | O2 recovery vs paper model | paper model | 6.502 % | 7.31 % | 0.808 pp abs. error | 0.85 pp | Table 4.5, run 3 (t_PR 4 s, t_AD 12 s, t_B 0.5 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run30 | O2 purity vs experiment | experiment | 99.22 % | 99.1 % | 0.116 pp abs. error | 0.13 pp | Table 4.5, run 30 (t_PR 4 s, t_AD 6 s, t_B 1.5 s, F_PG 0.4 LSTP/min, P_H 1.4 bar) |
| Run30 | O2 recovery vs experiment | experiment | 5.847 % | 6.61 % | 0.763 pp abs. error | 0.82 pp | Table 4.5, run 30 (t_PR 4 s, t_AD 6 s, t_B 1.5 s, F_PG 0.4 LSTP/min, P_H 1.4 bar) |
| Run30 | O2 purity vs paper model | paper model | 99.22 % | 99.14 % | 0.076 pp abs. error | 0.09 pp | Table 4.5, run 30 (t_PR 4 s, t_AD 6 s, t_B 1.5 s, F_PG 0.4 LSTP/min, P_H 1.4 bar) |
| Run30 | O2 recovery vs paper model | paper model | 5.847 % | 6.64 % | 0.793 pp abs. error | 0.85 pp | Table 4.5, run 30 (t_PR 4 s, t_AD 6 s, t_B 1.5 s, F_PG 0.4 LSTP/min, P_H 1.4 bar) |
| Run31 | O2 purity vs experiment | experiment | 99.16 % | 99.12 % | 0.0421 pp abs. error | 0.05 pp | Table 4.7, run 31 (t_PR 5 s, t_AD 6 s, t_B 1.2 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run31 | O2 recovery vs experiment | experiment | 5.54 % | 6.35 % | 0.81 pp abs. error | 0.85 pp | Table 4.7, run 31 (t_PR 5 s, t_AD 6 s, t_B 1.2 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run31 | O2 purity vs paper model | paper model | 99.16 % | 99.07 % | 0.0921 pp abs. error | 0.1 pp | Table 4.7, run 31 (t_PR 5 s, t_AD 6 s, t_B 1.2 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run31 | O2 recovery vs paper model | paper model | 5.54 % | 6.25 % | 0.71 pp abs. error | 0.75 pp | Table 4.7, run 31 (t_PR 5 s, t_AD 6 s, t_B 1.2 s, F_PG 0.1 LSTP/min, P_H 1.6 bar) |
| Run31 | column pressure over the cycle vs experiment | experiment | curve | digitised data | 0.0439 bar RMSE | 0.05 bar | Fig. 4.4 (digitised symbols) |

??? note "Notes on these comparisons"

    - printed in the text; measured; engine: half of the feed mole fraction
    - measured
    - the authors' Aspen Adsorption simulation
    - the valve and pump coefficients are set with this curve; RMSE over 52 digitised points

Input decks, assumptions and known discrepancies: [`core/test/papers/ferreira_2015/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ferreira_2015/README.md).

## Ganesan & Grande (2026) {#ganesan-2026}

S. Ganesan, C.A. Grande, Impact of pressure equalization direction on product purity in Pressure Swing Adsorption (PSA) process, Adsorption 32 (2026) 36. [doi:10.1007/s10450-026-00702-2](https://doi.org/10.1007/s10450-026-00702-2)

*System:* Biogas upgrading PSA: CH4/CO2 60/40 on the carbon molecular sieve KP-407 (a kinetic separation) in four 0.257 m columns between 3 and 0.16 bar, a 7-step cycle with two pressure equalisations, each top to top or top to bottom. *Compared against:* measured CH4 purity, CH4 recovery and tail-gas purity and the authors' gPROMS simulation (Tables 2 and 3, Table S.I. 11); measured pressure and temperature histories (Fig. 2, digitised).

**Findings.**

- The change of the CH4 purity with the equalisation direction agrees with the experiment: -0.70 and -0.89 points against -0.64 and -1.03 (one and two equalisations top to bottom).
- The CH4 purity itself is 4.5 to 4.7 points too low (90.8 to 91.7 % against 95.3 to 96.3 %) with the parameters that the paper prints. No value was fitted. Do not use this case as evidence for an absolute purity.
- The cause of the purity difference is open. The CO2 loadings in the paper's own Fig. 3 are much lower than its printed CO2 isotherm permits, and an independent measurement of the same sieve gives a Henry constant 6.6 times smaller. With that isotherm and 15 times the printed rate constants the purity is within 1.1 points, but the temperature swing near the feed end is then twice the measured one.
- The multi-site Langmuir isotherm of the paper is a dual-site Langmuir fit here, because the engine does not have the form (RMS error 11 % for CH4, 1.7 % for CO2). A change of 10 % in the CH4 loading changes the purity by 0.04 points.
- A line pressure drop of 0.05 bar lowers the tail-gas purity, as in the paper, but only by 0.2 to 0.3 points; the paper's simulation gives 0.8 to 3.3 points.

| Case | Quantity | Against | Simulated | Reference | Error | Tolerance | Source |
|---|---|---|---|---|---|---|---|
| BothTopToBottom | CH4 purity vs experiment | experiment | 90.77 % | 95.3 % | 4.53 pp abs. error | 4.7 pp | Table 2 |
| BothTopToBottom | CH4 purity vs paper model | paper model | 90.77 % | 95.22 % | 4.45 pp abs. error | 4.6 pp | Table 2 |
| BothTopToBottom | CO2 in the tail gas vs experiment | experiment | 94.04 % | 87.75 % | 6.29 pp abs. error | 6.5 pp | Table 3 |
| BothTopToBottom | CH4 recovery vs experiment | experiment | 96.4 % | 91.32 % | 5.08 pp abs. error | info | Table 3 |
| BothTopToBottom_LinePressureDrop | CO2 in the tail gas vs experiment | experiment | 93.75 % | 87.75 % | 6 pp abs. error | 6.2 pp | Table 3 |
| BothTopToBottom_LinePressureDrop | CO2 in the tail gas vs paper model with the pressure drop | paper model | 93.75 % | 88.13 % | 5.62 pp abs. error | 5.8 pp | SI, Table S.I. 11 |
| DirectionEffect | change of the CH4 purity, E2 top to bottom, vs experiment | experiment | -0.6964 pp | -0.64 pp | 0.0564 pp abs. error | 0.4 pp | Table 2 |
| DirectionEffect | change of the CH4 purity, E1 and E2 top to bottom, vs experiment | experiment | -0.8913 pp | -1.03 pp | 0.139 pp abs. error | 0.4 pp | Table 2 |
| DirectionEffect | change of the CH4 purity, E2 top to bottom, vs paper model | paper model | -0.6964 pp | -0.88 pp | 0.184 pp abs. error | info | Table 2 |
| DirectionEffect | change of the CH4 purity, E1 and E2 top to bottom, vs paper model | paper model | -0.8913 pp | -1.26 pp | 0.369 pp abs. error | info | Table 2 |
| E2TopToBottom | CH4 purity vs experiment | experiment | 90.97 % | 95.69 % | 4.72 pp abs. error | 4.9 pp | Table 2 |
| E2TopToBottom | CH4 purity vs paper model | paper model | 90.97 % | 95.6 % | 4.63 pp abs. error | 4.8 pp | Table 2 |
| E2TopToBottom | CO2 in the tail gas vs experiment | experiment | 94.08 % | 89.8 % | 4.28 pp abs. error | 4.4 pp | Table 3 |
| E2TopToBottom | CH4 recovery vs experiment | experiment | 96.41 % | 92.9 % | 3.51 pp abs. error | info | Table 3 |
| E2TopToBottom_LinePressureDrop | CO2 in the tail gas vs experiment | experiment | 93.93 % | 89.8 % | 4.13 pp abs. error | 4.3 pp | Table 3 |
| E2TopToBottom_LinePressureDrop | CO2 in the tail gas vs paper model with the pressure drop | paper model | 93.93 % | 90.08 % | 3.85 pp abs. error | 4 pp | SI, Table S.I. 11 |
| IsothermFit | CH4 loading, dual-site fit vs multi-site Langmuir | reference | 0.1059 | 0 | 10.6 % rel. error | 11 % | SI, Table S.I. 4 |
| IsothermFit | CO2 loading, dual-site fit vs multi-site Langmuir | reference | 0.01691 | 0 | 1.69 % rel. error | 1.8 % | SI, Table S.I. 4 |
| TopToTop | CH4 purity vs experiment | experiment | 91.67 % | 96.33 % | 4.66 pp abs. error | 4.8 pp | Table 2 |
| TopToTop | CH4 purity vs paper model | paper model | 91.67 % | 96.48 % | 4.81 pp abs. error | 5 pp | Table 2 |
| TopToTop | CO2 in the tail gas vs experiment | experiment | 94.21 % | 90.11 % | 4.1 pp abs. error | 4.3 pp | Table 3 |
| TopToTop | CH4 recovery vs experiment | experiment | 96.44 % | 93.07 % | 3.37 pp abs. error | info | Table 3 |
| TopToTop | pressure after D1 vs experiment | experiment | 1.915 bar | 1.77 bar | 0.145 bar abs. error | 0.15 bar | Fig. 2a (digitised) |
| TopToTop | pressure after D2 vs experiment | experiment | 1.018 bar | 1.21 bar | 0.192 bar abs. error | 0.2 bar | Fig. 2a (digitised) |
| TopToTop | pressure after D1 vs paper model | paper model | 1.915 bar | 1.83 bar | 0.0849 bar abs. error | 0.09 bar | Fig. 2a (digitised) |
| TopToTop | pressure after D2 vs paper model | paper model | 1.018 bar | 1.16 bar | 0.142 bar abs. error | 0.15 bar | Fig. 2a (digitised) |
| TopToTop | bed pressure over one cycle vs experiment | experiment | curve | digitised data | 0.169 bar RMSE | 0.18 bar | Fig. 2a (digitised) |
| TopToTop | bed temperature at x/L = 0.15 vs experiment | experiment | curve | digitised data | 3.89 K RMSE | 4.1 K | Fig. 2b (digitised) |
| TopToTop | bed temperature at x/L = 0.40 vs experiment | experiment | curve | digitised data | 3.18 K RMSE | 3.4 K | Fig. 2b (digitised) |
| TopToTop | bed temperature at x/L = 0.625 vs experiment | experiment | curve | digitised data | 1.27 K RMSE | 1.4 K | Fig. 2b (digitised) |

??? note "Notes on these comparisons"

    - the paper's simulation at 298 K
    - not independent of the compositions; the measured value follows from the compositions, so it is not an independent measurement
    - the paper's simulation with 0.05 bar in the top-to-bottom line
    - derived: 95.69 - 96.33
    - derived: 95.30 - 96.33
    - derived: 95.60 - 96.48
    - derived: 95.22 - 96.48
    - RMS of the relative error over 290-306 K, 0.05-3 bar, all compositions
    - follows from the feed, product and tail-gas compositions to 0.01 points: not an independent measurement; the measured value follows from the compositions, so it is not an independent measurement
    - colour segmentation of the 300 dpi figure; axes calibrated on the grid lines (0 and 3.5 bar, 0 and 560 s); read uncertainty 0.02 bar
    - the paper's simulation; colour segmentation of the 300 dpi figure; axes calibrated on the grid lines; read uncertainty 0.02 bar
    - RMSE over 129 digitised points
    - RMSE over 74 digitised points
    - RMSE over 60 digitised points
    - RMSE over 107 digitised points

Input decks, assumptions and known discrepancies: [`core/test/papers/ganesan_2026/README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ganesan_2026/README.md).

## Reproducing this page

<!-- no-run: builds the engine and runs the paper tests -->
```bash
cmake --preset linux-release
cmake --build --preset linux-release
ctest --preset linux-release -R "(Arora2021|Casas2012|Ferre2026|Nguyen2022|Nguyen2023|Perez2019|Streb2021|Vysyaraju2024|Ward2022|WardPini2022|WardPini2024)" -j2
python scripts/docs/gen_validation_page.py --merge build/linux-release/validation
```

Each test writes `<build>/validation/<paper>__<case>.json`; the script merges them into `core/test/papers/validation_summary.json` and regenerates this page.
