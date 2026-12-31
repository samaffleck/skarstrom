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

## Estupiñan Perez et al. (2019) {#perez-2019}

*System:* CO2/N2 VSA on zeolite 13X (4-step and LPP). [doi:10.1016/j.seppur.2019.05.039](https://doi.org/10.1016/j.seppur.2019.05.039). Metrics and findings: [Validation](validation.md#perez-2019). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/perez_2019/README.md).

!!! info "Calibrated on these data"

    One value is fitted: the split between the two terms of the evacuation pressure profile, chosen on experiment A. The adsorption pressure is the rig's measured plateau (95.3 kPa in Fig. 6c for the four-step cycles, 98.6 kPa in Fig. 7c for the LPP cycles), and the bed starts saturated with N2, as the rig did. Every other value is the paper's.

### ConfigC1

![Estupiñan Perez et al. (2019), ConfigC1](assets/validation/perez_2019/ConfigC1.svg#only-light)
![Estupiñan Perez et al. (2019), ConfigC1](assets/validation/perez_2019/ConfigC1-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouples T1-T3 vs experiment (pooled) | experiment | 7.09 K RMSE | 7.8 K |
| pressure over one cycle vs experiment | experiment | 2.45 kPa RMSE | 2.7 kPa |
| outlet y_CO2, adsorption vs experiment | experiment | 8.04 % NRMSE | 44 % |
| outlet flow, adsorption vs experiment | experiment | 3.85 % NRMSE | 100 % |
| outlet y_CO2, blowdown vs experiment | experiment | 39.4 % NRMSE | 44 % |
| outlet flow, blowdown vs experiment | experiment | 90.5 % NRMSE | 100 % |
| outlet y_CO2, evacuation vs experiment | experiment | 6.13 % NRMSE | 6.8 % |
| outlet flow, evacuation vs experiment | experiment | 9.14 % NRMSE | 100 % |
| CO2 purity vs experiment | experiment | 0.045 pp abs. error | 0.16 pp |
| CO2 recovery vs experiment | experiment | 3.16 pp abs. error | 3.6 pp |
| CO2 purity vs paper model | paper model | 4.66 pp abs. error | 5.2 pp |
| CO2 recovery vs paper model | paper model | 6.76 pp abs. error | 7.6 pp |
| CO2 purity vs repeat experiment C2 | experiment | 1.16 pp abs. error | info |
| CO2 recovery vs repeat experiment C2 | experiment | 10.5 pp abs. error | info |

### ConfigD1

![Estupiñan Perez et al. (2019), ConfigD1](assets/validation/perez_2019/ConfigD1.svg#only-light)
![Estupiñan Perez et al. (2019), ConfigD1](assets/validation/perez_2019/ConfigD1-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| thermocouples T1-T3 vs experiment (pooled) | experiment | 5.06 K RMSE | 5.6 K |
| pressure over one cycle vs experiment | experiment | 5.96 kPa RMSE | 6.6 kPa |
| outlet y_CO2, adsorption vs experiment | experiment | 9.06 % NRMSE | 13 % |
| outlet flow, adsorption vs experiment | experiment | 24.5 % NRMSE | 81 % |
| outlet y_CO2, blowdown vs experiment | experiment | 11.1 % NRMSE | 13 % |
| outlet flow, blowdown vs experiment | experiment | 73.2 % NRMSE | 81 % |
| outlet y_CO2, evacuation vs experiment | experiment | 16.7 % NRMSE | 19 % |
| outlet flow, evacuation vs experiment | experiment | 10.7 % NRMSE | 81 % |
| CO2 purity vs experiment | experiment | 2.79 pp abs. error | 3.1 pp |
| CO2 recovery vs experiment | experiment | 2.53 pp abs. error | 2.8 pp |
| CO2 purity vs paper model | paper model | 1.79 pp abs. error | 2 pp |
| CO2 recovery vs paper model | paper model | 1.83 pp abs. error | 2.1 pp |
| CO2 purity vs repeat experiment D2 | experiment | 0.194 pp abs. error | info |
| CO2 recovery vs repeat experiment D2 | experiment | 5.23 pp abs. error | info |

### Published against simulated values

![Estupiñan Perez et al. (2019): published against simulated values](assets/validation/perez_2019/parity.svg#only-light)
![Estupiñan Perez et al. (2019): published against simulated values](assets/validation/perez_2019/parity-dark.svg#only-dark)

## Streb & Mazzotti (2021) {#streb-2021}

*System:* CO2/CH4 and H2/CO2/CH4 breakthrough on zeolite 13X. [doi:10.1007/s10450-021-00306-y](https://doi.org/10.1007/s10450-021-00306-y). Metrics and findings: [Validation](validation.md#streb-2021). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/streb_2021/README.md).

!!! info "Calibrated on these data"

    Calibrated on the measured data: the CO2 LDF coefficient, the wall-to-thermofluid heat-transfer coefficient and the sampling-line volume are fitted on experiment A3, and each run's feed flow is fitted to its own outlet CO2 front time (so the CO2 fronts agree by construction). Every other value is the paper's.

### ExperimentA1

![Streb & Mazzotti (2021), ExperimentA1](assets/validation/streb_2021/ExperimentA1.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA1](assets/validation/streb_2021/ExperimentA1-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 4.23 % NRMSE | 4.7 % |
| outlet y_CH4 | experiment | 20.9 % NRMSE | 24 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.00495 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 3 % rel. error | 3.4 % |
| thermocouple T (5 positions, pooled) | experiment | 8.49 K RMSE | 9.4 K |

??? note "The same experiment with IAST (ExperimentA1 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA1 IAST](assets/validation/streb_2021/ExperimentA1_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA1 IAST](assets/validation/streb_2021/ExperimentA1_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 15.4 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 17.4 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 2.35 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 1.41 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 12.6 K RMSE | info |

### ExperimentA2

![Streb & Mazzotti (2021), ExperimentA2](assets/validation/streb_2021/ExperimentA2.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA2](assets/validation/streb_2021/ExperimentA2-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 3.27 % NRMSE | 3.6 % |
| outlet y_CH4 | experiment | 50 % NRMSE | 56 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0322 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 9.43 % rel. error | 11 % |
| thermocouple T (5 positions, pooled) | experiment | 7.82 K RMSE | 8.6 K |

??? note "The same experiment with IAST (ExperimentA2 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA2 IAST](assets/validation/streb_2021/ExperimentA2_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA2 IAST](assets/validation/streb_2021/ExperimentA2_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 24.7 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 54.4 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 10.2 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 7.26 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 17.7 K RMSE | info |

### ExperimentA3

![Streb & Mazzotti (2021), ExperimentA3](assets/validation/streb_2021/ExperimentA3.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA3](assets/validation/streb_2021/ExperimentA3-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 4.27 % NRMSE | 4.8 % |
| outlet y_CH4 | experiment | 14.2 % NRMSE | 16 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0323 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 5.09 % rel. error | 5.6 % |
| thermocouple T (5 positions, pooled) | experiment | 7.62 K RMSE | 8.4 K |
| CH4 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 10.7 s abs. error | info |
| CO2 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 2.12 s abs. error | info |

??? note "The same experiment with IAST (ExperimentA3 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA3 IAST](assets/validation/streb_2021/ExperimentA3_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA3 IAST](assets/validation/streb_2021/ExperimentA3_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 11.4 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 14.5 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 8.39 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 2.86 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 9.22 K RMSE | info |
    | CH4 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 7.49 s abs. error | info |
    | CO2 breakthrough time (y &gt; 0.01) | experiment (text, approx.) | 35 s abs. error | info |

### ExperimentA4

![Streb & Mazzotti (2021), ExperimentA4](assets/validation/streb_2021/ExperimentA4.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA4](assets/validation/streb_2021/ExperimentA4-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 2.17 % NRMSE | 2.4 % |
| outlet y_CH4 | experiment | 3.96 % NRMSE | 4.4 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0361 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 2.04 % rel. error | 2.3 % |
| thermocouple T (5 positions, pooled) | experiment | 10.5 K RMSE | 12 K |

??? note "The same experiment with IAST (ExperimentA4 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA4 IAST](assets/validation/streb_2021/ExperimentA4_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA4 IAST](assets/validation/streb_2021/ExperimentA4_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 14.2 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 18.8 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 7.68 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 4.4 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 10.6 K RMSE | info |

### ExperimentA5

![Streb & Mazzotti (2021), ExperimentA5](assets/validation/streb_2021/ExperimentA5.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA5](assets/validation/streb_2021/ExperimentA5-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 4.46 % NRMSE | 5 % |
| outlet y_CH4 | experiment | 20.2 % NRMSE | 23 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0265 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 6.48 % rel. error | 7.2 % |
| thermocouple T (5 positions, pooled) | experiment | 10.7 K RMSE | 12 K |

??? note "The same experiment with IAST (ExperimentA5 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA5 IAST](assets/validation/streb_2021/ExperimentA5_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA5 IAST](assets/validation/streb_2021/ExperimentA5_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 18.2 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 28.5 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 12.6 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 4.51 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 12.4 K RMSE | info |

### ExperimentA6

![Streb & Mazzotti (2021), ExperimentA6](assets/validation/streb_2021/ExperimentA6.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA6](assets/validation/streb_2021/ExperimentA6-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 2.53 % NRMSE | 2.8 % |
| outlet y_CH4 | experiment | 12.8 % NRMSE | 15 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0149 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 0.45 % rel. error | 0.49 % |
| thermocouple T (5 positions, pooled) | experiment | 8.54 K RMSE | 9.4 K |

??? note "The same experiment with IAST (ExperimentA6 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA6 IAST](assets/validation/streb_2021/ExperimentA6_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA6 IAST](assets/validation/streb_2021/ExperimentA6_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 17.1 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 20.8 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 6.84 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 1.71 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 10.7 K RMSE | info |

### ExperimentA7

![Streb & Mazzotti (2021), ExperimentA7](assets/validation/streb_2021/ExperimentA7.svg#only-light)
![Streb & Mazzotti (2021), ExperimentA7](assets/validation/streb_2021/ExperimentA7-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 1.83 % NRMSE | 2 % |
| outlet y_CH4 | experiment | 18.7 % NRMSE | 21 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0185 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 2.19 % rel. error | 2.5 % |
| thermocouple T (5 positions, pooled) | experiment | 8.42 K RMSE | 9.3 K |

??? note "The same experiment with IAST (ExperimentA7 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentA7 IAST](assets/validation/streb_2021/ExperimentA7_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentA7 IAST](assets/validation/streb_2021/ExperimentA7_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 15.5 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 24.5 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 5.56 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 4.32 % rel. error | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 9.39 K RMSE | info |

### ExperimentB1

![Streb & Mazzotti (2021), ExperimentB1](assets/validation/streb_2021/ExperimentB1.svg#only-light)
![Streb & Mazzotti (2021), ExperimentB1](assets/validation/streb_2021/ExperimentB1-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 3.36 % NRMSE | 3.7 % |
| outlet y_CH4 | experiment | 15.6 % NRMSE | 18 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0351 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 9.72 % rel. error | 11 % |
| outlet y_H2 | experiment | 10.4 % NRMSE | 12 % |
| thermocouple T (5 positions, pooled) | experiment | 8.69 K RMSE | 9.6 K |

??? note "The same experiment with IAST (ExperimentB1 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentB1 IAST](assets/validation/streb_2021/ExperimentB1_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentB1 IAST](assets/validation/streb_2021/ExperimentB1_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 4.1 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 16.6 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 0.353 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 9.72 % rel. error | info |
    | outlet y_H2 vs experiment (IAST) | experiment | 10.4 % NRMSE | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 8.88 K RMSE | info |

### ExperimentB2

![Streb & Mazzotti (2021), ExperimentB2](assets/validation/streb_2021/ExperimentB2.svg#only-light)
![Streb & Mazzotti (2021), ExperimentB2](assets/validation/streb_2021/ExperimentB2-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 | experiment | 1.25 % NRMSE | 1.4 % |
| outlet y_CH4 | experiment | 28.5 % NRMSE | 32 % |
| CO2 front time (y_CO2 = y_feed/2) | experiment | 0.0337 % rel. error | 0.2 % |
| CH4 front time (y_CH4 = y_feed/2) | experiment | 15.6 % rel. error | 18 % |
| outlet y_H2 | experiment | 11.1 % NRMSE | 13 % |
| thermocouple T (5 positions, pooled) | experiment | 16.6 K RMSE | 19 K |

??? note "The same experiment with IAST (ExperimentB2 IAST, not asserted)"

    ![Streb & Mazzotti (2021), ExperimentB2 IAST](assets/validation/streb_2021/ExperimentB2_IAST.svg#only-light)
    ![Streb & Mazzotti (2021), ExperimentB2 IAST](assets/validation/streb_2021/ExperimentB2_IAST-dark.svg#only-dark)

    | Comparison | Against | Error | Tolerance |
    |---|---|---|---|
    | outlet y_CO2 vs experiment (IAST) | experiment | 10.1 % NRMSE | info |
    | outlet y_CH4 vs experiment (IAST) | experiment | 30.8 % NRMSE | info |
    | CO2 front time (y_CO2 = y_feed/2) vs experiment (IAST) | experiment | 2.36 % rel. error | info |
    | CH4 front time (y_CH4 = y_feed/2) vs experiment (IAST) | experiment | 14.1 % rel. error | info |
    | outlet y_H2 vs experiment (IAST) | experiment | 11.3 % NRMSE | info |
    | thermocouple T (5 positions, pooled) vs experiment (IAST) | experiment | 16.8 K RMSE | info |

### Published against simulated values

![Streb & Mazzotti (2021): published against simulated values](assets/validation/streb_2021/parity.svg#only-light)
![Streb & Mazzotti (2021): published against simulated values](assets/validation/streb_2021/parity-dark.svg#only-dark)

## Ward & Pini (2022) {#ward-2022}

*System:* CO2 breakthrough on activated carbon at 50/100/200 ccm. [doi:10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z). Metrics and findings: [Validation](validation.md#ward-2022). Decks and data provenance: [`README.md`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ward_2022/README.md).

### Q100ccm

![Ward & Pini (2022), Q100ccm](assets/validation/ward_2022/Q100ccm.svg#only-light)
![Ward & Pini (2022), Q100ccm](assets/validation/ward_2022/Q100ccm-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 vs experiment | experiment | 34.9 % NRMSE | 39 % |
| CO2 front time (y_CO2 = 0.5) vs experiment | experiment | 4.98 % rel. error | 5.5 % |
| thermocouple T at z = 0.0715 m vs experiment | experiment | 0.986 K RMSE | 1.1 K |
| outlet volumetric flow vs experiment | experiment | 19.1 % NRMSE | 21 % |
| outlet y_CO2 vs paper model | paper model | 11.3 % NRMSE | 13 % |
| CO2 front time (y_CO2 = 0.5) vs paper model | paper model | 1.43 % rel. error | 1.6 % |
| thermocouple T at z = 0.0715 m vs paper model | paper model | 0.352 K RMSE | 0.39 K |
| outlet volumetric flow vs paper model | paper model | 11.4 % NRMSE | 13 % |
| breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 27.5 s abs. error | info |
| temperature rise at z = 0.0715 m | paper model (95% CI) | 2.06 K abs. error | info |

### Q200ccm

![Ward & Pini (2022), Q200ccm](assets/validation/ward_2022/Q200ccm.svg#only-light)
![Ward & Pini (2022), Q200ccm](assets/validation/ward_2022/Q200ccm-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 vs experiment | experiment | 24 % NRMSE | 27 % |
| CO2 front time (y_CO2 = 0.5) vs experiment | experiment | 5.94 % rel. error | 6.6 % |
| thermocouple T at z = 0.0715 m vs experiment | experiment | 1 K RMSE | 1.2 K |
| outlet volumetric flow vs experiment | experiment | 10.1 % NRMSE | 12 % |
| outlet y_CO2 vs paper model | paper model | 5.88 % NRMSE | 6.5 % |
| CO2 front time (y_CO2 = 0.5) vs paper model | paper model | 0.692 % rel. error | 0.76 % |
| thermocouple T at z = 0.0715 m vs paper model | paper model | 0.409 K RMSE | 0.46 K |
| outlet volumetric flow vs paper model | paper model | 8.73 % NRMSE | 9.7 % |
| breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 20.2 s abs. error | info |
| temperature rise at z = 0.0715 m | paper model (95% CI) | 2.74 K abs. error | info |

### Q50ccm

![Ward & Pini (2022), Q50ccm](assets/validation/ward_2022/Q50ccm.svg#only-light)
![Ward & Pini (2022), Q50ccm](assets/validation/ward_2022/Q50ccm-dark.svg#only-dark)

| Comparison | Against | Error | Tolerance |
|---|---|---|---|
| outlet y_CO2 vs experiment | experiment | 38.4 % NRMSE | 43 % |
| CO2 front time (y_CO2 = 0.5) vs experiment | experiment | 4.73 % rel. error | 5.2 % |
| thermocouple T at z = 0.0715 m vs experiment | experiment | 0.652 K RMSE | 0.72 K |
| outlet volumetric flow vs experiment | experiment | 26 % NRMSE | 29 % |
| outlet y_CO2 vs paper model | paper model | 19.2 % NRMSE | 22 % |
| CO2 front time (y_CO2 = 0.5) vs paper model | paper model | 1.94 % rel. error | 2.2 % |
| thermocouple T at z = 0.0715 m vs paper model | paper model | 0.481 K RMSE | 0.53 K |
| outlet volumetric flow vs paper model | paper model | 18.8 % NRMSE | 21 % |
| breakthrough time (y_CO2,out = 0.5) | paper model (95% CI) | 83.1 s abs. error | info |
| temperature rise at z = 0.0715 m | paper model (95% CI) | 2.17 K abs. error | info |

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
- [Vysyaraju et al. (2024)](validation.md#vysyarajua-2024): He/N2 on zeolite 5A: breakthrough and 5-step PSA
- [Ward & Pini (2022), PVSA](validation.md#ward-pini-2022): CO2/N2 4-step PVSA with feed pressurisation on zeolite 13X and ZIF-36-FRL, ten cost-optimal designs
- [Ward & Pini (2024)](validation.md#ward-pini-2024): CO2/N2 4-step VSA on Mg-MOF-74
- [Halabi (2011)](validation.md#halabi-2011): Sorption-enhanced steam methane reforming: Rh/Ce0.6Zr0.4O2 catalyst mixed with K2CO3-promoted hydrotalcite, 450 C, 1.5-6 bar
- [Dolat et al. (2025)](validation.md#dolat-2025): Cyclic CO2 capture and methanation on a NiRu-Ca/Al dual-function material (2.0 g, 1 cm bed): adsorption of 12.2 % CO2, N2 purge and hydrogenation in 10 % H2 at 220, 300 and 380 C, with coverage kinetics as reactions of the adsorbed phase switched by step
- [Fernández et al. (2015)](validation.md#fernandez-2015): Lean CH4 combustion on a Pd/cordierite monolith: isothermal light-off and a bench reverse-flow reactor (monolith catalyst between inert monoliths)
- [Stampi-Bombelli et al. (2020)](validation.md#stampi-bombelli-2020): Direct air capture (400 ppm CO2, humid air) on APDES-NFC: four-step TVSA with (cycle A) and without (cycle B) a steam purge at 50 mbar
- [Ferru et al. (2026)](validation.md#ferru-2026): Direct air capture (400 ppm CO2, humid air) on an amine-alumina monolith: latent-heat TVSA with direct steam heating at 300 mbar and vacuum water desorption for cooling; steam onto a cold monolith with condensation (Sect. 4.2)
- [Henrotin et al. (2024)](validation.md#henrotin-2024): CO2/N2 (15/85) on zeolite 13X and MIL-160(Al) pellets in a 3-column pilot: breakthrough at 1.4 bar and the 3-bed 6-step dual-reflux VPSA (2 bar / 0.1 bar), five runs of Table 4
- [Luberti & Wright (2026)](validation.md#luberti-2026): Krypton purification (93 % Kr / 7 % Xe ASU concentrate) to 99.9 % and 99.99 % on activated carbon (SorboNorit B3) and 13X (Koestrolith 13X-K2): 2-bed, 6-step Skarstrom cycle with pressure equalisation and product pressurisation at 3, 6 and 9 bar
- [Schell et al. (2013)](validation.md#schell-2013): H2 PSA: CO2/H2 (50/50) on AP3-60 activated carbon in two 1.2 m columns at 10, 20 and 30 bar, with pressure equalisation, co-current feed pressurisation and a counter-current feed purge
- [Yáñez et al. (2020)](validation.md#yanez-2020): H2 purification PSA: simulated ammonia purge gas (H2/N2/CH4/Ar 58/25/15/2) on zeolite 5A in four 0.345 m columns at 7 to 9 bar, with product purge, one pressure equalisation and product backfill; breakthrough of the same gases in He on the same zeolite
- [Ferreira et al. (2015)](validation.md#ferreira-2015): Air separation VPSA: 99 % O2 from dry air (N2/O2/Ar 78/21/1) on AgLiLSX in two 0.404 m columns between 0.3 and 1.4 to 1.6 bar, with vacuum purge, pressure equalisation and product backfill; breakthrough of N2, O2, Ar and air on the same adsorbent
- [Ganesan & Grande (2026)](validation.md#ganesan-2026): Biogas upgrading PSA: CH4/CO2 60/40 on the carbon molecular sieve KP-407 (a kinetic separation) in four 0.257 m columns between 3 and 0.16 bar, a 7-step cycle with two pressure equalisations, each top to top or top to bottom

## Regenerating this page

<!-- no-run: builds the engine and runs the paper tests -->
```bash
ctest --preset linux-release -L paper -j2
python scripts/docs/gen_validation_page.py --merge build/linux-release/validation
```

A test records a plot with `CaseReport::AddPanel` (`core/test/fixtures/validation_metrics.h`); a case that compares curves must record one. The merged curves are in [`core/test/papers/validation_figures.json`](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/validation_figures.json); the line series are simplified (Ramer–Douglas–Peucker, 0.15 % of the panel) and the experiment points are kept as digitised. CI fails if this page or a plot differs from what the script generates from the committed data.
