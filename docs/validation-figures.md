<!-- GENERATED — do not edit. Built by scripts/docs/gen_validation_page.py from
     core/test/papers/validation_figures.json and validation_summary.json, which the paper tests write.
     Regenerate: run the paper tests (ctest), then
     python scripts/docs/gen_validation_page.py --merge <build>/validation -->

# Reproduced Figures

This page puts the results of Skarstrom next to the figures of the papers it is validated against. Each plot is drawn from the curves that a paper test in [`core/test/papers/`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers) records when it runs: the simulated curve is the one the error metrics are computed from, and the reference is the digitised experiment or the paper's own model curve. The page and its plots are generated from that run, so they show the current engine, not a picture made once. The error metrics, the tolerances and the findings of each paper are on the [Validation](validation.md) page.

**How to read the plots.**

- **Solid line:** Skarstrom. **Open circles:** the experiment (measured or digitised points). **Dashed line:** the paper's own model. **Dotted line:** another reference, e.g. an analytic solution.
- One colour is one component, position or operating condition: a simulated line and the data it is compared with share a colour.
- **Parity plots** show the published scalar values (purity, recovery, productivity, energy, breakthrough times) against the simulated ones. Points on the dashed diagonal agree exactly. Colour shows what the value is compared against.
- Times are measured from the start of the experiment or step, as in the paper.

## Arora & Hasan (2021) {#arora-hasan-2021}

*System:* O2/N2 (air) on LiLSX, 4-step PSA and PVSA. [doi:10.1038/s41598-021-93796-3](https://doi.org/10.1038/s41598-021-93796-3). Metrics and findings: [Validation](validation.md#arora-hasan-2021). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/arora_hasan_2021/README.md).

### Published against simulated values

![Arora & Hasan (2021): published against simulated values](assets/validation/arora_hasan_2021/parity.svg#only-light)
![Arora & Hasan (2021): published against simulated values](assets/validation/arora_hasan_2021/parity-dark.svg#only-dark)

## Casas et al. (2012) / Schell et al. (2012) {#casas-2012}

*System:* CO2/H2 breakthrough on activated carbon AP3-60. [doi:10.1007/s10450-012-9389-z](https://doi.org/10.1007/s10450-012-9389-z). Metrics and findings: [Validation](validation.md#casas-2012). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/casas_2012/README.md).

### Published against simulated values

![Casas et al. (2012) / Schell et al. (2012): published against simulated values](assets/validation/casas_2012/parity.svg#only-light)
![Casas et al. (2012) / Schell et al. (2012): published against simulated values](assets/validation/casas_2012/parity-dark.svg#only-dark)

## Ferré et al. (2026) {#ferre-2026}

*System:* CO2/CH4 (biogas) 4-step PVSA, four adsorbents. [doi:10.1016/j.seppur.2026.138821](https://doi.org/10.1016/j.seppur.2026.138821). Metrics and findings: [Validation](validation.md#ferre-2026). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ferre_2026/README.md).

### Published against simulated values

![Ferré et al. (2026): published against simulated values](assets/validation/ferre_2026/parity.svg#only-light)
![Ferré et al. (2026): published against simulated values](assets/validation/ferre_2026/parity-dark.svg#only-dark)

## Haghpanah et al. (2013) / Glover et al. (2026) {#haghpanah-2013}

*System:* CO2/N2 4-step PVSA on zeolite 13X (pressurisation, adsorption, forward blowdown, reverse evacuation). [doi:10.1021/ie302658y](https://doi.org/10.1021/ie302658y). Metrics and findings: [Validation](validation.md#haghpanah-2013). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/haghpanah_2013/README.md).

### Published against simulated values

![Haghpanah et al. (2013) / Glover et al. (2026): published against simulated values](assets/validation/haghpanah_2013/parity.svg#only-light)
![Haghpanah et al. (2013) / Glover et al. (2026): published against simulated values](assets/validation/haghpanah_2013/parity-dark.svg#only-dark)

## Nguyen et al. (2022) {#nguyen-2022}

*System:* CO2/He and CO2/N2 breakthrough on CALF-20 (six runs of Figs. 4 and 5). [doi:10.1016/j.cej.2022.136263](https://doi.org/10.1016/j.cej.2022.136263). Metrics and findings: [Validation](validation.md#nguyen-2022). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/nguyen_2022/README.md).

### Fig4 100pct

![Nguyen et al. (2022), Fig4 100pct](assets/validation/nguyen_2022/Fig4_100pct.svg#only-light)
![Nguyen et al. (2022), Fig4 100pct](assets/validation/nguyen_2022/Fig4_100pct-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 16.7 % NRMSE | 33 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 3.58 % rel. error | 7.5 % |
| thermocouple T (1.82 cm from the outlet) | experiment | 6.6 K RMSE | 9 K |
| outlet y_CO2 vs paper model | paper model | 21.2 % NRMSE | 24 % |
| CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 4.5 % rel. error | 5 % |

### Fig4 50pct

![Nguyen et al. (2022), Fig4 50pct](assets/validation/nguyen_2022/Fig4_50pct.svg#only-light)
![Nguyen et al. (2022), Fig4 50pct](assets/validation/nguyen_2022/Fig4_50pct-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 14.6 % NRMSE | 21 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 9.45 % rel. error | 12 % |
| thermocouple T (1.82 cm from the outlet) | experiment | 5.45 K RMSE | 7 K |
| outlet y_CO2 vs paper model | paper model | 9.33 % NRMSE | 12 % |
| CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 5.12 % rel. error | 6 % |

### Fig4 70pct

![Nguyen et al. (2022), Fig4 70pct](assets/validation/nguyen_2022/Fig4_70pct.svg#only-light)
![Nguyen et al. (2022), Fig4 70pct](assets/validation/nguyen_2022/Fig4_70pct-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 5.67 % NRMSE | 13 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 1.23 % rel. error | 4 % |
| thermocouple T (1.82 cm from the outlet) | experiment | 4.43 K RMSE | 6 K |
| outlet y_CO2 vs paper model | paper model | 9.04 % NRMSE | 10 % |
| CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 3.58 % rel. error | 4 % |

### Fig5 15pct

![Nguyen et al. (2022), Fig5 15pct](assets/validation/nguyen_2022/Fig5_15pct.svg#only-light)
![Nguyen et al. (2022), Fig5 15pct](assets/validation/nguyen_2022/Fig5_15pct-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 13 % NRMSE | 15 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 5.59 % rel. error | 6.5 % |
| thermocouple T (1.82 cm from the outlet) | experiment | 1.03 K RMSE | 1.25 K |
| outlet y_N2 | experiment | 0.0395 RMSE | 0.16 |
| outlet y_CO2 vs paper model | paper model | 8.26 % NRMSE | 10 % |
| CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 3.97 % rel. error | 4.5 % |

### Fig5 30pct

![Nguyen et al. (2022), Fig5 30pct](assets/validation/nguyen_2022/Fig5_30pct.svg#only-light)
![Nguyen et al. (2022), Fig5 30pct](assets/validation/nguyen_2022/Fig5_30pct-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 15.1 % NRMSE | 17 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 7.26 % rel. error | 8 % |
| thermocouple T (1.82 cm from the outlet) | experiment | 2.66 K RMSE | 3 K |
| outlet y_N2 | experiment | 0.0982 RMSE | 0.32 |
| outlet y_CO2 vs paper model | paper model | 9.71 % NRMSE | 11 % |
| CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 0.153 % rel. error | 0.5 % |

### Fig5 5pct

![Nguyen et al. (2022), Fig5 5pct](assets/validation/nguyen_2022/Fig5_5pct.svg#only-light)
![Nguyen et al. (2022), Fig5 5pct](assets/validation/nguyen_2022/Fig5_5pct-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 9.37 % NRMSE | 11 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 9.62 % rel. error | 11 % |
| thermocouple T (1.82 cm from the outlet) | experiment | 1.72 K RMSE | 2 K |
| outlet y_N2 | experiment | 0.0262 RMSE | 0.04 |
| outlet y_CO2 vs paper model | paper model | 12.7 % NRMSE | 15 % |
| CO2 front time (y_CO2 = y_feed/2) vs paper model | paper model | 4.1 % rel. error | 5 % |

### Published against simulated values

![Nguyen et al. (2022): published against simulated values](assets/validation/nguyen_2022/parity.svg#only-light)
![Nguyen et al. (2022): published against simulated values](assets/validation/nguyen_2022/parity-dark.svg#only-dark)

## Nguyen et al. (2023) {#nguyen-2023}

*System:* CO2/N2 VSA on CALF-20 (4-step and LPP). [doi:10.1016/j.cej.2022.139550](https://doi.org/10.1016/j.cej.2022.139550). Metrics and findings: [Validation](validation.md#nguyen-2023). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/nguyen_2023/README.md).

### Published against simulated values

![Nguyen et al. (2023): published against simulated values](assets/validation/nguyen_2023/parity.svg#only-light)
![Nguyen et al. (2023): published against simulated values](assets/validation/nguyen_2023/parity-dark.svg#only-dark)

## Estupiñan Perez et al. (2019) {#perez-2019}

*System:* CO2/N2 VSA on zeolite 13X (4-step and LPP). [doi:10.1016/j.seppur.2019.05.039](https://doi.org/10.1016/j.seppur.2019.05.039). Metrics and findings: [Validation](validation.md#perez-2019). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/perez_2019/README.md).

### Published against simulated values

![Estupiñan Perez et al. (2019): published against simulated values](assets/validation/perez_2019/parity.svg#only-light)
![Estupiñan Perez et al. (2019): published against simulated values](assets/validation/perez_2019/parity-dark.svg#only-dark)

## Streb & Mazzotti (2021) {#streb-2021}

*System:* CO2/CH4 and H2/CO2/CH4 breakthrough on zeolite 13X. [doi:10.1007/s10450-021-00306-y](https://doi.org/10.1007/s10450-021-00306-y). Metrics and findings: [Validation](validation.md#streb-2021). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/streb_2021/README.md).

### ExperimentA1

![Streb & Mazzotti (2021), ExperimentA1](assets/validation/streb_2021/ExperimentA1.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA1](assets/validation/streb_2021/ExperimentA1-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 16.5 % NRMSE | 19 % |
| outlet y_CH4 | experiment | 20.3 % NRMSE | 23 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.639 % rel. error | 1 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 1.3 % rel. error | 1.5 % |
| thermocouple T (5 positions, pooled) | experiment | 6.91 K RMSE | 8 K |

??? note "The same experiment with IAST (ExperimentA1 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA1 IAST](assets/validation/streb_2021/ExperimentA1_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA1 IAST](assets/validation/streb_2021/ExperimentA1_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 32 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 34.3 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 3.01 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 0.277 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 13.6 K RMSE | info |

### ExperimentA2

![Streb & Mazzotti (2021), ExperimentA2](assets/validation/streb_2021/ExperimentA2.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA2](assets/validation/streb_2021/ExperimentA2-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 10.5 % NRMSE | 12 % |
| outlet y_CH4 | experiment | 26.4 % NRMSE | 30 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.783 % rel. error | 1 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 1.76 % rel. error | 2 % |
| thermocouple T (5 positions, pooled) | experiment | 8.51 K RMSE | 9.5 K |

??? note "The same experiment with IAST (ExperimentA2 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA2 IAST](assets/validation/streb_2021/ExperimentA2_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA2 IAST](assets/validation/streb_2021/ExperimentA2_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 44.7 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 44.8 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 11 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 0.277 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 22 K RMSE | info |

### ExperimentA3

![Streb & Mazzotti (2021), ExperimentA3](assets/validation/streb_2021/ExperimentA3.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA3](assets/validation/streb_2021/ExperimentA3-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 8.26 % NRMSE | 10 % |
| outlet y_CH4 | experiment | 17.7 % NRMSE | 20 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 1.43 % rel. error | 2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 2.39 % rel. error | 3 % |
| thermocouple T (5 positions, pooled) | experiment | 5.45 K RMSE | 6 K |
| CH4 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 18.9 s abs. error | info |
| CO2 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 7.79 s abs. error | info |

??? note "The same experiment with IAST (ExperimentA3 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA3 IAST](assets/validation/streb_2021/ExperimentA3_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA3 IAST](assets/validation/streb_2021/ExperimentA3_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 27.8 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 31.3 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 10 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 0.194 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 13.9 K RMSE | info |
    | CH4 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 15.5 s abs. error | info |
    | CO2 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 46.2 s abs. error | info |

### ExperimentA4

![Streb & Mazzotti (2021), ExperimentA4](assets/validation/streb_2021/ExperimentA4.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA4](assets/validation/streb_2021/ExperimentA4-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 2.34 % NRMSE | 3 % |
| outlet y_CH4 | experiment | 28.9 % NRMSE | 32 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.339 % rel. error | 0.5 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 0.691 % rel. error | 1 % |
| thermocouple T (5 positions, pooled) | experiment | 7.07 K RMSE | 8 K |

??? note "The same experiment with IAST (ExperimentA4 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA4 IAST](assets/validation/streb_2021/ExperimentA4_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA4 IAST](assets/validation/streb_2021/ExperimentA4_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 23.6 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 51.5 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 7.3 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 1.79 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 9 K RMSE | info |

### ExperimentA5

![Streb & Mazzotti (2021), ExperimentA5](assets/validation/streb_2021/ExperimentA5.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA5](assets/validation/streb_2021/ExperimentA5-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 4.99 % NRMSE | 6 % |
| outlet y_CH4 | experiment | 31.2 % NRMSE | 35 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 1.4 % rel. error | 2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 1.01 % rel. error | 1.5 % |
| thermocouple T (5 positions, pooled) | experiment | 11.4 K RMSE | 13 K |

??? note "The same experiment with IAST (ExperimentA5 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA5 IAST](assets/validation/streb_2021/ExperimentA5_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA5 IAST](assets/validation/streb_2021/ExperimentA5_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 27.3 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 49.6 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 10.9 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 2.87 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 14.3 K RMSE | info |

### ExperimentA6

![Streb & Mazzotti (2021), ExperimentA6](assets/validation/streb_2021/ExperimentA6.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA6](assets/validation/streb_2021/ExperimentA6-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 1.32 % NRMSE | 2 % |
| outlet y_CH4 | experiment | 11.8 % NRMSE | 13 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.186 % rel. error | 0.5 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 0.172 % rel. error | 0.5 % |
| thermocouple T (5 positions, pooled) | experiment | 7.46 K RMSE | 8.5 K |

??? note "The same experiment with IAST (ExperimentA6 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA6 IAST](assets/validation/streb_2021/ExperimentA6_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA6 IAST](assets/validation/streb_2021/ExperimentA6_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 30 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 45.9 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 6.69 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 2.01 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 13 K RMSE | info |

### ExperimentA7

![Streb & Mazzotti (2021), ExperimentA7](assets/validation/streb_2021/ExperimentA7.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA7](assets/validation/streb_2021/ExperimentA7-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 1.38 % NRMSE | 2 % |
| outlet y_CH4 | experiment | 25.9 % NRMSE | 29 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.406 % rel. error | 0.5 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 0.286 % rel. error | 0.5 % |
| thermocouple T (5 positions, pooled) | experiment | 7.16 K RMSE | 8 K |

??? note "The same experiment with IAST (ExperimentA7 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA7 IAST](assets/validation/streb_2021/ExperimentA7_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA7 IAST](assets/validation/streb_2021/ExperimentA7_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 20.6 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 51 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 5.18 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 2.48 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 9.86 K RMSE | info |

### ExperimentB1

![Streb & Mazzotti (2021), ExperimentB1](assets/validation/streb_2021/ExperimentB1.svg#only-light)
![Streb & Mazzotti (2021), ExperimentB1](assets/validation/streb_2021/ExperimentB1-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 4.51 % NRMSE | 5 % |
| outlet y_CH4 | experiment | 6.51 % NRMSE | 8 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0969 % rel. error | 0.5 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 4.7 % rel. error | 5.5 % |
| outlet y_H2 | experiment | 24.9 % NRMSE | 28 % |
| thermocouple T (5 positions, pooled) | experiment | 7.37 K RMSE | 8.5 K |

??? note "The same experiment with IAST (ExperimentB1 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentB1 IAST](assets/validation/streb_2021/ExperimentB1_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentB1 IAST](assets/validation/streb_2021/ExperimentB1_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 8.93 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 6.9 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 0.291 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 4.7 % rel. error | info |
    | outlet y_H2 vs experiment (IAST) | experiment | 25 % NRMSE | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 6.59 K RMSE | info |

### ExperimentB2

![Streb & Mazzotti (2021), ExperimentB2](assets/validation/streb_2021/ExperimentB2.svg#only-light)
![Streb & Mazzotti (2021), ExperimentB2](assets/validation/streb_2021/ExperimentB2-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 4.96 % NRMSE | 6 % |
| outlet y_CH4 | experiment | 4.68 % NRMSE | 6 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0639 % rel. error | 0.5 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 1.67 % rel. error | 2 % |
| outlet y_H2 | experiment | 21.7 % NRMSE | 24 % |
| thermocouple T (5 positions, pooled) | experiment | 9.13 K RMSE | 10.5 K |

??? note "The same experiment with IAST (ExperimentB2 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentB2 IAST](assets/validation/streb_2021/ExperimentB2_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentB2 IAST](assets/validation/streb_2021/ExperimentB2_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 20.9 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 9.43 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 2.26 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 0.33 % rel. error | info |
    | outlet y_H2 vs experiment (IAST) | experiment | 22.2 % NRMSE | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 16.2 K RMSE | info |

### Published against simulated values

![Streb & Mazzotti (2021): published against simulated values](assets/validation/streb_2021/parity.svg#only-light)
![Streb & Mazzotti (2021): published against simulated values](assets/validation/streb_2021/parity-dark.svg#only-dark)

## Vysyaraju et al. (2024) {#vysyarajua-2024}

*System:* He/N2 on zeolite 5A: breakthrough and 5-step PSA. [doi:10.1016/j.cej.2024.155929](https://doi.org/10.1016/j.cej.2024.155929). Metrics and findings: [Validation](validation.md#vysyarajua-2024). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/vysyarajua_2024/README.md).

### Published against simulated values

![Vysyaraju et al. (2024): published against simulated values](assets/validation/vysyarajua_2024/parity.svg#only-light)
![Vysyaraju et al. (2024): published against simulated values](assets/validation/vysyarajua_2024/parity-dark.svg#only-dark)

## Ward & Pini (2022) {#ward-2022}

*System:* CO2 breakthrough on activated carbon at 50/100/200 ccm. [doi:10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z). Metrics and findings: [Validation](validation.md#ward-2022). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_2022/README.md).

### Q100ccm

![Ward & Pini (2022), Q100ccm](assets/validation/ward_2022/Q100ccm.svg#only-light)
![Ward & Pini (2022), Q100ccm](assets/validation/ward_2022/Q100ccm-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 2.73 % NRMSE | 3.2 % |
| CO2 front time (y_CO2 = 0.5) | experiment | 0.0203 % rel. error | 0.2 % |
| thermocouple T at z = 0.0715 m | experiment | 0.675 K RMSE | 0.78 K |
| breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 9.2 s abs. error | info |
| temperature rise at z = 0.0715 m | paper model (95% CI) | 1.96 K abs. error | info |

### Q200ccm

![Ward & Pini (2022), Q200ccm](assets/validation/ward_2022/Q200ccm.svg#only-light)
![Ward & Pini (2022), Q200ccm](assets/validation/ward_2022/Q200ccm-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 3.88 % NRMSE | 4.5 % |
| CO2 front time (y_CO2 = 0.5) | experiment | 0.402 % rel. error | 0.47 % |
| thermocouple T at z = 0.0715 m | experiment | 1.4 K RMSE | 1.6 K |
| breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 18.5 s abs. error | info |
| temperature rise at z = 0.0715 m | paper model (95% CI) | 2.73 K abs. error | info |

### Q50ccm

![Ward & Pini (2022), Q50ccm](assets/validation/ward_2022/Q50ccm.svg#only-light)
![Ward & Pini (2022), Q50ccm](assets/validation/ward_2022/Q50ccm-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 2.76 % NRMSE | 3.3 % |
| CO2 front time (y_CO2 = 0.5) | experiment | 0.0205 % rel. error | 0.2 % |
| thermocouple T at z = 0.0715 m | experiment | 0.181 K RMSE | 0.22 K |
| breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 33.7 s abs. error | info |
| temperature rise at z = 0.0715 m | paper model (95% CI) | 1.78 K abs. error | info |

### Published against simulated values

![Ward & Pini (2022): published against simulated values](assets/validation/ward_2022/parity.svg#only-light)
![Ward & Pini (2022): published against simulated values](assets/validation/ward_2022/parity-dark.svg#only-dark)

## Ward & Pini (2022), PVSA {#ward-pini-2022}

*System:* CO2/N2 4-step PVSA with feed pressurisation on zeolite 13X and ZIF-36-FRL, ten cost-optimal designs. [doi:10.1021/acs.iecr.2c02313](https://doi.org/10.1021/acs.iecr.2c02313). Metrics and findings: [Validation](validation.md#ward-pini-2022). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_pini_2022/README.md).

### Published against simulated values

![Ward & Pini (2022), PVSA: published against simulated values](assets/validation/ward_pini_2022/parity.svg#only-light)
![Ward & Pini (2022), PVSA: published against simulated values](assets/validation/ward_pini_2022/parity-dark.svg#only-dark)

## Ward & Pini (2024) {#ward-pini-2024}

*System:* CO2/N2 4-step VSA on Mg-MOF-74. [doi:10.1021/acs.iecr.4c01345](https://doi.org/10.1021/acs.iecr.4c01345). Metrics and findings: [Validation](validation.md#ward-pini-2024). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_pini_2024/README.md).

### Published against simulated values

![Ward & Pini (2024): published against simulated values](assets/validation/ward_pini_2024/parity.svg#only-light)
![Ward & Pini (2024): published against simulated values](assets/validation/ward_pini_2024/parity-dark.svg#only-dark)

## Halabi (2011) {#halabi-2011}

*System:* Sorption-enhanced steam methane reforming: Rh/Ce0.6Zr0.4O2 catalyst mixed with K2CO3-promoted hydrotalcite, 450 C, 1.5-6 bar. [doi:10.6100/IR709035](https://doi.org/10.6100/IR709035). Metrics and findings: [Validation](validation.md#halabi-2011). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/halabi_2011/README.md).

### Published against simulated values

![Halabi (2011): published against simulated values](assets/validation/halabi_2011/parity.svg#only-light)
![Halabi (2011): published against simulated values](assets/validation/halabi_2011/parity-dark.svg#only-dark)

## Fernández et al. (2015) {#fernandez-2015}

*System:* Lean CH4 combustion on a Pd/cordierite monolith: isothermal light-off and a bench reverse-flow reactor (monolith catalyst between inert monoliths). [doi:10.1016/j.fuproc.2015.02.005](https://doi.org/10.1016/j.fuproc.2015.02.005). Metrics and findings: [Validation](validation.md#fernandez-2015). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/fernandez_2015/README.md).

### LightOff

![Fernández et al. (2015), LightOff](assets/validation/fernandez_2015/LightOff.svg#only-light)
![Fernández et al. (2015), LightOff](assets/validation/fernandez_2015/LightOff-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| Fig2a_dry: CH4 conversion vs experiment | experiment | 15 % NRMSE | 16 % |
| Fig2a_dry: CH4 conversion vs Eq. 1 plug flow | reference | 0.574 % NRMSE | 0.7 % |
| Fig2b_w3000: CH4 conversion vs experiment | experiment | 2.01 % NRMSE | 2.3 % |
| Fig2b_w3000: CH4 conversion vs Eq. 1 plug flow | reference | 0.0872 % NRMSE | 0.11 % |
| Fig2b_w8000: CH4 conversion vs experiment | experiment | 0.882 % NRMSE | 1 % |
| Fig2b_w8000: CH4 conversion vs Eq. 1 plug flow | reference | 0.0848 % NRMSE | 0.11 % |
| Fig2b_w23000: CH4 conversion vs experiment | experiment | 3.32 % NRMSE | 3.6 % |
| Fig2b_w23000: CH4 conversion vs Eq. 1 plug flow | reference | 0.0218 % NRMSE | 0.03 % |

### RFR Dry Fig3a tsw600 y5400

![Fernández et al. (2015), RFR Dry Fig3a tsw600 y5400](assets/validation/fernandez_2015/RFR_Dry_Fig3a_tsw600_y5400.svg#only-light)
![Fernández et al. (2015), RFR Dry Fig3a tsw600 y5400](assets/validation/fernandez_2015/RFR_Dry_Fig3a_tsw600_y5400-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | 20.2 K RMSE | 22 K |

### RFR Dry Fig3b tsw100 y3600

![Fernández et al. (2015), RFR Dry Fig3b tsw100 y3600](assets/validation/fernandez_2015/RFR_Dry_Fig3b_tsw100_y3600.svg#only-light)
![Fernández et al. (2015), RFR Dry Fig3b tsw100 y3600](assets/validation/fernandez_2015/RFR_Dry_Fig3b_tsw100_y3600-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | 53.8 K RMSE | 58 K |

### RFR Dry Fig4a tsw300 y3600

![Fernández et al. (2015), RFR Dry Fig4a tsw300 y3600](assets/validation/fernandez_2015/RFR_Dry_Fig4a_tsw300_y3600.svg#only-light)
![Fernández et al. (2015), RFR Dry Fig4a tsw300 y3600](assets/validation/fernandez_2015/RFR_Dry_Fig4a_tsw300_y3600-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | 45.8 K RMSE | 50 K |

### RFR Dry Fig4b tsw300 y4500

![Fernández et al. (2015), RFR Dry Fig4b tsw300 y4500](assets/validation/fernandez_2015/RFR_Dry_Fig4b_tsw300_y4500.svg#only-light)
![Fernández et al. (2015), RFR Dry Fig4b tsw300 y4500](assets/validation/fernandez_2015/RFR_Dry_Fig4b_tsw300_y4500-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouple RMSE vs experiment (Fig. 3/4, mid half-cycle) | experiment | 44.7 K RMSE | 49 K |

### RFR Wet Fig6b

![Fernández et al. (2015), RFR Wet Fig6b](assets/validation/fernandez_2015/RFR_Wet_Fig6b.svg#only-light)
![Fernández et al. (2015), RFR Wet Fig6b](assets/validation/fernandez_2015/RFR_Wet_Fig6b-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouple RMSE vs experiment (Fig. 6b, three stages) | experiment | 92.7 K RMSE | 100 K |

## Regenerating this page

<!-- no-run: builds the engine and runs the paper tests -->
```bash
ctest --preset linux-release -L paper -j2
python scripts/docs/gen_validation_page.py --merge build/linux-release/validation
```

A test records a plot with `CaseReport::AddPanel` (`core/test/fixtures/validation_metrics.h`); a case that compares curves must record one. The merged curves are in [`core/test/papers/validation_figures.json`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/validation_figures.json); the line series are simplified (Ramer–Douglas–Peucker, 0.15 % of the panel) and the experiment points are kept as digitised. CI fails if this page or a plot differs from what the script generates from the committed data.
