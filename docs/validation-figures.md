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

## Streb & Mazzotti (2021) {#streb-2021}

*System:* CO2/CH4 and H2/CO2/CH4 breakthrough on zeolite 13X. [doi:10.1007/s10450-021-00306-y](https://doi.org/10.1007/s10450-021-00306-y). Metrics and findings: [Validation](validation.md#streb-2021). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/streb_2021/README.md).

!!! info "Calibrated on these data"

    Calibrated on these data: the two LDF coefficients, the wall heat-transfer coefficient and the sampling-line volume are fitted to experiment A3, and the feed flow of every other run is fitted to its own thermocouples (factors 0.89-1.06). The composition fronts therefore agree by construction more than by prediction.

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

## Ward & Pini (2022) {#ward-2022}

*System:* CO2 breakthrough on activated carbon at 50/100/200 ccm. [doi:10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z). Metrics and findings: [Validation](validation.md#ward-2022). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_2022/README.md).

!!! info "Calibrated on these data"

    Calibrated on these data: the second-site saturation capacity, the axial-dispersion factor, the inside heat-transfer coefficient of each flow and the ambient temperature are fitted to the three runs shown. With the paper's own values the front is 1.7-4.5 % late.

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
- [Vysyaraju et al. (2024)](validation.md#vysyarajua-2024): He/N2 on zeolite 5A: breakthrough and 5-step PSA
- [Ward & Pini (2022), PVSA](validation.md#ward-pini-2022): CO2/N2 4-step PVSA with feed pressurisation on zeolite 13X and ZIF-36-FRL, ten cost-optimal designs
- [Ward & Pini (2024)](validation.md#ward-pini-2024): CO2/N2 4-step VSA on Mg-MOF-74
- [Halabi (2011)](validation.md#halabi-2011): Sorption-enhanced steam methane reforming: Rh/Ce0.6Zr0.4O2 catalyst mixed with K2CO3-promoted hydrotalcite, 450 C, 1.5-6 bar
- [Fernández et al. (2015)](validation.md#fernandez-2015): Lean CH4 combustion on a Pd/cordierite monolith: isothermal light-off and a bench reverse-flow reactor (monolith catalyst between inert monoliths)

## Regenerating this page

<!-- no-run: builds the engine and runs the paper tests -->
```bash
ctest --preset linux-release -L paper -j2
python scripts/docs/gen_validation_page.py --merge build/linux-release/validation
```

A test records a plot with `CaseReport::AddPanel` (`core/test/fixtures/validation_metrics.h`); a case that compares curves must record one. The merged curves are in [`core/test/papers/validation_figures.json`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/validation_figures.json); the line series are simplified (Ramer–Douglas–Peucker, 0.15 % of the panel) and the experiment points are kept as digitised. CI fails if this page or a plot differs from what the script generates from the committed data.
