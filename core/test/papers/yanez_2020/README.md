# Yáñez et al. (2020): H₂ PSA on zeolite 5A for ammonia purge gas

A measured four-column pressure swing adsorption (PSA) unit that purifies hydrogen
to fuel-cell grade from a simulated ammonia purge gas (H₂/N₂/CH₄/Ar 58/25/15/2) at 7
to 9 bar. The cycle is the industrial type: product purge, one pressure equalisation
and product backfill. The same work has breakthrough experiments on the same zeolite.

> M. Yáñez, F. Relvas, A. Ortiz, D. Gorri, A. Mendes, I. Ortiz, *PSA purification of
> waste hydrogen from ammonia plants to fuel cell grade*, Sep. Purif. Technol. 240
> (2020) 116334. DOI: [10.1016/j.seppur.2019.116334](https://doi.org/10.1016/j.seppur.2019.116334).

**The article itself was not read.** The source is the open-access PhD thesis of the
first author, which contains the same work: M. Yáñez, Universidad de Cantabria (2019),
Chapter 4 and its appendix (CC BY-NC-SA). All table and figure numbers below are those
of the thesis. The thesis is not in this repository. The digitised curves are in
`core/data/yanez_2020/` (refer to its README).

## Reproduced cases

| Test | Conditions | Compared with |
|---|---|---|
| `Yanez2020Breakthrough/{H2,Ar,N2,CH4}_1bar` | one gas in He, 0.5 LN/min, 1 bar, 40 °C | Fig. 4.15: experiment and the author's Aspen model |
| `Yanez2020Breakthrough/mixture_1bar` | the four gases in He | Fig. 4.16: experiment and model |
| `Yanez2020Breakthrough/{H2,Ar,N2,CH4}_4p5bar` | one gas in He, 2.75 LN/min, 4.5 bar | Fig. 4.13: experiment |
| `Yanez2020Psa.Table4_10/Run{09,12,15,18,21,24}` | PSA, 7 to 9 bar, t_ad 60 to 90 s, P/F 0.04 to 0.16 | Table 4.10: measured recovery and purity |

`Run09` writes the example deck `Yanez2020_H2_PSA_8bar` (deck file format version 3).

## Results: breakthrough

Time at half of the feed mole fraction [s].

| | Engine | Author's model | Experiment |
|---|---|---|---|
| H₂ / Ar / N₂ / CH₄, 1 bar, one gas in He | 28.7 / 85.0 / 209 / 318 | 30.1 / 88.0 / 238 / 325 | 42.4 / 104 / 232 / 339 |
| the same, mixture | 40.3 / 113 / 214 / 297 | 42.4 / 119 / 242 / 305 | 58.8 / 133 / 260 / 346 |
| the same, 4.5 bar, one gas in He | 23.7 / 69.7 / 143 / 218 | – | 35.3 / 86.8 / 155 / 236 |

- **The engine agrees with the author's model** to 2 to 6 % for H₂, Ar and CH₄. N₂ is
  the exception (11 to 12 %). A hand mass balance with the printed N₂ isotherm gives at
  most about 220 s for the one-gas run, less than the 238 s of the model's curve. The
  printed N₂ parameters thus cannot give that curve.
- **The measured times are later than in the two models by a constant.** One delay of
  15 s added to the engine's 1 bar curves lowers the NRMSE against the experiment to
  0.024 (H₂), 0.036 (Ar), 0.049 (N₂) and 0.029 (CH₄). The same volume (0.13 to 0.14 L of
  gas) fits the 4.5 bar runs. Thus the difference is probably the dead volume between
  the bed and the analyser. The thesis gives no dead volume. The tests do not add it.
- The bed temperature agrees to 0.21 to 0.55 K RMSE.

## Results: PSA

All 28 measured runs, 60 cells. The model has **no fitted value**: the thesis did not
simulate the PSA (it has only regression models), so there is no author's model to
compare with. "Variant" is the slow-backfill hypothesis below, 30 cells. The measured
impurity 100 ppm is the detection limit. The table was made with `weno`, the engine's
default before 0.28.

| Run | P_h [bar] | t_ad [s] | P/F | H₂ recovery: engine | measured | variant | H₂ purity: engine | measured | N₂ + Ar [ppm]: engine | measured |
|---|---|---|---|---|---|---|---|---|---|---|
| 01 | 7 | 90 | 0.11 | 61.8 | 71.4 | 66.4 | 99.959 | 99.51 | 408 | 4940 |
| 02 | 8 | 75 | 0.20 | 33.5 | 43.3 | 41.0 | 100.000 | 99.99 | 1 | 100 |
| 03 | 8 | 75 | 0.21 | 31.8 | 43.2 | 39.3 | 100.000 | 99.98 | 0 | 100 |
| 04 | 9 | 75 | 0.20 | 27.8 | 37.2 | 36.5 | 100.000 | 99.98 | 0 | 100 |
| 05 | 8 | 60 | 0.23 | 16.8 | 28.1 | 27.4 | 100.000 | 99.98 | 0 | 100 |
| 06 | 7 | 60 | 0.15 | 38.0 | 49.4 | 46.9 | 100.000 | 99.98 | 1 | 183 |
| 07 | 8 | 75 | 0.14 | 44.0 | 50.9 | 51.5 | 100.000 | 99.98 | 3 | 100 |
| 08 | 8 | 75 | 0.14 | 44.0 | 50.3 | 51.5 | 100.000 | 99.98 | 3 | 100 |
| 09 | 8 | 75 | 0.09 | 52.7 | 62.1 | 60.3 | 99.996 | 99.84 | 37 | 1551 |
| 10 | 9 | 90 | 0.09 | 55.8 | 61.6 | 62.3 | 99.995 | 99.89 | 48 | 1111 |
| 11 | 9 | 90 | 0.10 | 54.0 | 60.7 | 60.5 | 99.997 | 99.88 | 28 | 1170 |
| 12 | 7 | 60 | 0.09 | 48.5 | 60.6 | 57.4 | 99.998 | 99.82 | 25 | 1764 |
| 13 | 8 | 90 | 0.18 | 44.7 | 56.2 | 50.3 | 99.999 | 99.92 | 7 | 752 |
| 14 | 7 | 75 | 0.19 | 41.1 | 54.9 | 47.3 | 100.000 | 99.96 | 3 | 447 |
| 15 | 9 | 60 | 0.13 | 26.7 | 37.4 | 39.1 | 100.000 | 99.98 | 0 | 100 |
| 16 | 9 | 60 | 0.16 | 21.5 | 29.7 | 33.8 | 100.000 | 99.98 | 0 | 100 |
| 17 | 9 | 90 | 0.16 | 43.5 | 40.0 | 49.9 | 100.000 | 99.97 | 3 | 325 |
| 18 | 7 | 90 | 0.09 | 65.3 | 75.4 | 69.9 | 99.891 | 99.12 | 1095 | 8820 |
| 19 | 9 | 75 | 0.10 | 45.1 | 52.5 | 54.0 | 100.000 | 99.99 | 4 | 100 |
| 20 | 9 | 75 | 0.08 | 48.7 | 55.9 | 57.5 | 99.999 | 99.93 | 12 | 740 |
| 21 | 8 | 90 | 0.04 | 69.6 | 79.5 | 75.1 | 99.627 | 98.27 | 3730 | 16043 |
| 22 | 8 | 75 | 0.06 | 58.1 | 68.1 | 65.7 | 99.975 | 99.49 | 246 | 5090 |
| 23 | 9 | 60 | 0.17 | 19.7 | 30.9 | 32.1 | 100.000 | 99.98 | 0 | 100 |
| 24 | 9 | 90 | 0.16 | 43.5 | 51.4 | 49.9 | 100.000 | 99.98 | 3 | 245 |
| Opt1 | 9 | 84 | 0.11 | 49.1 | 55.5 | – | 99.999 | 99.97 | 8 | 281 |
| Opt2 | 9 | 83 | 0.08 | 53.8 | 61.0 | – | 99.996 | 99.92 | 38 | 831 |
| Opt2_1 | 9 | 83 | 0.08 | 54.0 | 61.0 | – | 100.000 | 99.98 | 0 | 100 |
| Opt3 | 7 | 90 | 0.09 | 65.3 | 75.3 | – | 99.891 | 99.25 | 1095 | 7514 |

What this shows:

- **The trends are correct.** Without run 17, the correlation of the recoveries is 0.99
  and the slope is 1.0. The recovery changes by −5.7 points per bar (measured −7.3), by
  +9.8 points per 15 s of adsorption (+9.0) and by −1.75 points per 0.01 P/F (−1.64).
  Run 17 has the same conditions as run 24 but a measured recovery 11 points lower. It is
  probably an outlier of the experiment.
- **The recovery is 9 points too low.** The bias is −9.2 points with a standard deviation
  of 2.1 (27 runs). Per cycle, the engine loses about 6 mmol H₂ more in the blowdown than
  the measurement permits.
- **The product is too pure.** The order of the impurities is correct (rank correlation
  0.92) and Ar is the first impurity, as in the experiment. But the measured N₂ + Ar is a
  median of 42 times the engine's value (17 runs above the detection limit). The engine predicts fuel-cell grade (99.97 %)
  for runs that did not reach it.

**Do not use this case as evidence for an absolute recovery or for a ppm purity.** It is
evidence for trends.

### Probable cause of the recovery bias

The text and the tables do not agree on how a bed gets back to P_h. The base deck
follows Fig. 4.6 (a schematic): the product backfill takes the bed to P_h, and the last
4 s step (SPPE) does almost nothing. But the text calls SPPE a "second pressurization
pressure equalization with the effluent from the producing Bed 4", and the backfill goes
through a needle valve whose setting is not given.

If the needle valve is slow (5×10⁻⁵ mol/(s bar)), the backfill ends at 4.3 to 6 bar and
SPPE is a real equalisation with the bed that ends its adsorption. The cycle then has two
equalisations, and the blowdown loses less H₂. This variant gives a bias of −1.5 points
(standard deviation 3.0, 23 runs; without the change −9.5 points for the same runs), and
the Ar increases by about 5 times.

This is a hypothesis with one value selected on the result, so the tests do not use it.
A measured pressure history of the unit would decide it.

## Cycle and how it is modelled

One bed is simulated. Times for t_ad = 75 s.

| Step | Time | Bottom | Top |
|---|---|---|---|
| Adsorption (AD) | t_ad | feed, 2 LN/min | product at P_h; the purge draw |
| Equalisation down (DPE) | 4 s | closed | valve to the bed in FPPE |
| Blowdown (BD) | t_ad − 8 s | valve to P_l | closed |
| Purge (PG) | 8 s | open at P_l | product, P/F × feed of one adsorption |
| Idle | t_ad − 4 s | closed | closed |
| Equalisation up (FPPE) | 4 s | closed | valve from the bed in DPE |
| Backfill (BF) | t_ad − 8 s | closed | product through a needle valve |
| Final pressurisation (SPPE) | 4 s | closed | product to P_h |

- The schedule is Table 4.4. The text gives other durations for BD (4 s) and PG (t_ad);
  the attribution table shows a small effect.
- Purge and backfill gas come from the product through buffer tanks. H₂ recovery: the H₂
  in the net product divided by the H₂ in the feed.

## Provenance

`[C]` is a component, `[1]` is the only layer or adsorbent.

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 34.5 cm, 2.7 cm, 0.15 cm | `layer[1].length`, `bed.diameter`, `wall.thickness` | Section 4.2.2.3 | PSA column. Table 4.5 rounds the length to 35 cm |
| 33.8 cm, 3.16 cm, 0.165 cm | the same | Table 4.3; Table A.4.2 (rounded) | breakthrough column |
| 0.589 (PSA), 0.565 (breakthrough) | `layer[1].bed_void_fraction` | 136.1 g and 193.12 g per column | derived: 1 − bulk density / 1675.6 kg/m³. Table A.4.2 prints 0.57 |
| 0.29 | `adsorbent[1].particle_void_fraction` | Table A.4.2 | |
| 1675.6 kg/m³ | `adsorbent[1].solid_density` | Table A.4.2 | derived: 2360 × (1 − 0.29). 2360 is the helium density of the solid |
| 2.06 mm | `layer[1].particle_diameter` | Table A.4.2, r_p = 1.03 mm | |
| 1000 J/(kg K) | `adsorbent[1].heat_capacity` | Table A.4.3 | |
| 477 J/(kg K), 14.4 W/(m K), 7860 kg/m³ | `wall.*` | Table A.4.3 | |
| q_max, b∞, ΔH | `adsorbent[1].isotherm[C].*` | Table 4.6 | values in `yanez_2020.cpp`. One ΔH for the two sites |
| 9.45, 20.88, 23.13, 13.88 kJ/mol | `adsorbent[1].heat_of_adsorption[C]` | Table 4.6 | H₂, N₂, CH₄, Ar |
| 4.9, 13.6, 15.3, 6.1 s⁻¹ | `adsorbent[1].kinetics[C].k` | Table A.4.3 | constant LDF |
| 8.1 to 15.3 W/(m² K) | `layer[1].internal_htc` | Table A.4.4 | breakthrough at 1 bar. All the other runs use Li–Finlayson, the correlation that the thesis used |
| 6 W/(m² K) | `layer[1].external_htc` | Table A.4.3 | |
| ideal-gas C_p | `fluid.gas_heat_capacity[C]` (`constant`) | not printed | **assumption**: values at 25 and 40 °C from the engine's component data |
| 2 LN/min | `step[Adsorption].bottom[Feed].molar_flow` | Table 4.5 | derived: 22.414 L/mol, which gives the printed productivities |
| 0.58 / 0.25 / 0.15 / 0.02 | feed composition | Section 4.2.2.3 | H₂, N₂, CH₄, Ar. Table 4.5 has the values of CH₄ and Ar in the wrong order |
| P_h, t_ad, P/F | step pressures and times, purge flow | Table 4.10, 4.12 | |
| 1 bar | blowdown and purge pressure | Table 4.5 | |
| pure H₂ at P_h | `initial.*` | Section 4.2.2.3 | |
| 25 °C | `bed.ambient_temperature`, feed | Table 4.5 | |
| **0.02 mol/(s bar)** | `valve.cv` of all the valves but the backfill | not given | **assumption**: large enough to complete each step |
| **10⁻³ mol/(s bar)** | `step[Backfill].top[Backfill].valve.cv` | not given | **assumption**: the backfill reaches P_h, as in Fig. 4.6. Refer to the probable cause above |
| **Ruthven** | `layer[1]` dispersion model | the thesis says "constant dispersion", no value | **assumption** |
| 60 cells (30 in five PSA tests) | `layer[1].cells` | the thesis: 60 nodes | numerical |

## Model-form audit

| Item | Thesis | Deck | Same? |
|---|---|---|---|
| Isotherm | dual-site Langmuir | the same | yes |
| **Mixture rule** | not stated | extended dual-site Langmuir | **not known** |
| Rate | LDF, constant k | the same | yes |
| Gas, pressure drop | ideal, Ergun | the same | yes |
| Energy | gas and solid at one temperature in the printed equation; wall with h_i and h_o | LTE, the same wall | yes |
| **Axial heat conduction** | assumed in the text, not in the printed equation, no value | 0 | **not known** |
| **Dispersion** | constant, no value | Ruthven | **not known** |
| Numerics | upwind, 60 nodes | scaled WENO, 60 cells | no: upwind adds dispersion |
| Dead volume | not in the model | not in the model | yes |

IAST in place of the extended isotherm runs for the PSA (table below). The breakthrough
of H₂ and of the mixture into a bed of pure He does not start with IAST (a convergence
failure of the solver at the first cell).

## Attribution runs

One change at a time from run 09 (30 cells). To repeat one, set `YANEZ_OPT`, for example
`YANEZ_OPT="cells=30 q_scale=0.9"` (the bounds then do not apply), or use the probe
`Yanez2020Test.DISABLED_Attribution` with `YANEZ_CASES`. Measured: 62.1 %, 1551 ppm N₂ + Ar.
The table was made with `weno`, the engine's default before 0.28.

| Change | H₂ recovery [%] | Ar [ppm] |
|---|---|---|
| **Base (30 cells)** | 52.7 | 64 |
| 60 cells (the test) | 52.7 | 37 |
| 120 cells | 52.7 | 31 |
| Slow backfill (5×10⁻⁵) and SPPE as an equalisation | 60.3 | 194 |
| the same, backfill valve 10⁻⁴ | 57.0 | 114 |
| SPPE as an equalisation only | 52.7 | 64 |
| All capacities × 0.9 / × 0.8 | 54.8 / 56.9 | 144 / 341 |
| H₂ capacity × 0.5 / × 0 | 57.7 / 62.6 | 43 / 32 |
| Low pressure 1.3 bar (from 1.0) | 55.3 | 308 |
| Capacities × 0.9 and low pressure 1.2 bar | 56.4 | 386 |
| All k × 0.2 | 52.3 | 645 |
| Isothermal | 48.8 | 25 |
| + 10 K | 56.1 | 254 |
| No competition / IAST | 50.3 / 53.0 | 23 / 68 |
| No dispersion | 52.7 | 4 |
| BD 4 s and PG t_ad (durations of the text) | 52.8 | 56 |

Reading of the table:

- **Only the slow backfill, or no H₂ adsorption at all, closes the recovery difference.**
  The breakthrough experiments show that H₂ does adsorb as printed.
- **No factor gives the measured impurity.** The Ar level depends strongly on the
  dispersion and on the grid, so the model has no predictive value for it at the ppm
  level. The unit also has valves, a manifold and a tank that the model does not have.

## Bounds

Each tolerance is the measured error rounded up (a regression bound, not a target). The
wide recovery bounds (8 to 12 points) show the disagreement; they do not hide it. The
impurity is recorded without a bound.

## Open items

- The backfill and SPPE: a pressure history or the valve settings of the unit.
- The mixture rule and the dispersion of the author's model.
- The article was not read, only the thesis.

Because of the open items, the case has no `showcase` record in `papers.json`.
