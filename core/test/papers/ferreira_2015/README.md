# Ferreira et al. (2015): O₂ VPSA from air on AgLiLSX

A measured two-column vacuum pressure swing adsorption (VPSA) unit that makes 99 %
oxygen from dry air in one stage. The adsorbent AgLiLSX adsorbs a little more argon than
oxygen, so the unit removes N₂ and most of the Ar. The cycle is the industrial type for
air: vacuum regeneration, product purge, pressure equalisation and product backfill. The
work compares 34 runs with the author's own model, and it has breakthrough experiments on
the same adsorbent.

> D. Ferreira, P. Bárcia, R. D. Whitley, A. Mendes, *Single-Stage Vacuum Pressure Swing
> Adsorption for Producing High-Purity Oxygen from Air*, Ind. Eng. Chem. Res. 54 (2015)
> 9591–9604. DOI: [10.1021/acs.iecr.5b02151](https://doi.org/10.1021/acs.iecr.5b02151).

**The article itself was not read.** The source is the open-access PhD thesis of the
first author, which contains the same work: D. Ferreira, Universidade do Porto (2016),
Chapters III and IV ([repository](https://repositorio-aberto.up.pt/bitstream/10216/92645/2/118704.pdf)).
Chapter III (isotherms, breakthrough) is also published: Ind. Eng. Chem. Res. 53 (2014)
15508–15516, doi:[10.1021/ie500442r](https://doi.org/10.1021/ie500442r). All table and
figure numbers below are those of the thesis. The thesis is not in this repository. The
digitised pressure history is in `core/data/ferreira_2015/` (refer to its README).

## Reproduced cases

| Test | Conditions | Compared with |
|---|---|---|
| `Ferreira2015Breakthrough/{N2,O2,Ar}` | pure gas into He, 0.5 LSTP/min, 1.4 bar, 25 °C | breakthrough times printed in Section 3.3.2 |
| `Ferreira2015Breakthrough/air` | N₂/O₂/Ar 78/21/1 into He | the same |
| `Ferreira2015Breakthrough/air_O2_bed` | the same air into O₂ | the same |
| `Ferreira2015Vpsa.LabUnit/Run31` | 5 s PR, 6 s AD, 1.2 s B, 1.6 bar | Table 4.7: experiment and model; Fig. 4.4: pressure history |
| `Ferreira2015Vpsa.LabUnit/Run{3,10,24,25,30}` | the range of the experimental design | Table 4.5: experiment and model |

`Run31` writes the example deck `Ferreira2015_O2_VPSA_run31` (deck file format version 3).
The 15 runs of the larger prototype unit (Table 4.9) are not modelled.

## Results: VPSA

All 34 runs, 40 cells, with one set of constants [%]. The table was made with `weno`, the
engine's default before 0.28. The tests run `weno_scaled`, which gives up to 0.07 points
more O₂ purity (see [Grid and advection scheme](#grid-and-advection-scheme)).

| Run | t_PR / t_AD / t_B [s] | Purge [LSTP/min] | P_H [bar] | O₂ purity: engine | measured | author's model | O₂ recovery: engine | measured | author's model |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 / 6 / 0.5 | 0.40 | 1.6 | 98.98 | 99.10 | 99.03 | 5.08 | 5.87 | 6.01 |
| 2 | 7 / 9 / 1 | 0.10 | 1.5 | 99.03 | 99.01 | 99.01 | 6.95 | 7.72 | 7.67 |
| 3 | 4 / 12 / 0.5 | 0.10 | 1.6 | 98.88 | 98.98 | 98.88 | 6.50 | 7.33 | 7.31 |
| 4 | 10 / 12 / 0.5 | 0.40 | 1.6 | 98.83 | 98.88 | 98.90 | 7.69 | 8.58 | 8.59 |
| 5 | 7 / 9 / 1 | 0.25 | 1.5 | 99.04 | 99.03 | 99.04 | 6.86 | 7.76 | 7.71 |
| 6 | 10 / 12 / 1.5 | 0.40 | 1.4 | 99.05 | 98.90 | 98.92 | 8.67 | 9.49 | 9.69 |
| 7 | 4 / 12 / 1.5 | 0.40 | 1.6 | 99.03 | 98.98 | 98.96 | 6.52 | 7.36 | 7.31 |
| 8 | 10 / 12 / 1.5 | 0.10 | 1.6 | 99.00 | 98.90 | 98.89 | 8.23 | 9.06 | 9.15 |
| 9 | 10 / 9 / 1 | 0.25 | 1.5 | 99.00 | 98.95 | 99.02 | 7.61 | 8.46 | 8.43 |
| 10 | 10 / 6 / 0.5 | 0.10 | 1.6 | 98.90 | 99.02 | 99.04 | 6.53 | 7.42 | 7.32 |
| 11 | 7 / 9 / 0.5 | 0.25 | 1.5 | 98.93 | 98.99 | 99.01 | 6.73 | 7.57 | 7.55 |
| 12 | 7 / 9 / 1 | 0.25 | 1.4 | 99.06 | 99.00 | 99.05 | 7.21 | 8.04 | 8.00 |
| 13 | 4 / 12 / 0.5 | 0.40 | 1.4 | 98.93 | 98.95 | 98.95 | 6.87 | 7.79 | 7.84 |
| 14 | 10 / 6 / 1.5 | 0.40 | 1.6 | 99.07 | 99.02 | 99.05 | 6.69 | 7.63 | 7.66 |
| 15 | 10 / 6 / 0.5 | 0.40 | 1.4 | 98.97 | 99.01 | 99.07 | 7.08 | 7.95 | 8.12 |
| 16 | 7 / 9 / 1 | 0.25 | 1.5 | 99.04 | 99.03 | 99.04 | 6.86 | 7.68 | 7.71 |
| 17 | 4 / 9 / 1 | 0.25 | 1.5 | 99.05 | 99.04 | 99.07 | 6.13 | 7.01 | 6.97 |
| 18 | 7 / 9 / 1 | 0.25 | 1.5 | 99.04 | 99.02 | 99.04 | 6.86 | 7.70 | 7.71 |
| 19 | 7 / 9 / 1.5 | 0.25 | 1.5 | 99.10 | 99.02 | 99.06 | 6.99 | 7.80 | 7.72 |
| 20 | 7 / 9 / 1 | 0.40 | 1.5 | 99.04 | 99.02 | 99.03 | 6.77 | 7.59 | 7.62 |
| 21 | 7 / 12 / 1 | 0.25 | 1.5 | 98.99 | 98.98 | 98.95 | 7.54 | 8.39 | 8.40 |
| 22 | 4 / 12 / 1.5 | 0.10 | 1.4 | 99.11 | 98.98 | 99.00 | 7.42 | 8.26 | 8.20 |
| 23 | 4 / 6 / 1.5 | 0.10 | 1.6 | 99.12 | 99.11 | 99.10 | 5.38 | 6.15 | 6.15 |
| 24 | 7 / 9 / 1 | 0.25 | 1.5 | 99.04 | 99.03 | 99.04 | 6.86 | 7.69 | 7.71 |
| 25 | 10 / 12 / 0.5 | 0.10 | 1.4 | 98.85 | 98.83 | 98.86 | 8.73 | 9.63 | 9.51 |
| 26 | 7 / 9 / 1 | 0.25 | 1.6 | 99.00 | 99.03 | 99.03 | 6.57 | 7.44 | 7.37 |
| 27 | 4 / 6 / 0.5 | 0.10 | 1.4 | 99.01 | 99.02 | 99.01 | 5.70 | 6.53 | 6.56 |
| 28 | 7 / 6 / 1 | 0.25 | 1.5 | 99.07 | 99.07 | 99.07 | 6.19 | 6.98 | 6.95 |
| 29 | 10 / 6 / 1.5 | 0.10 | 1.4 | 99.12 | 99.02 | 99.04 | 7.47 | 8.35 | 8.40 |
| 30 | 4 / 6 / 1.5 | 0.40 | 1.4 | 99.15 | 99.10 | 99.14 | 5.84 | 6.61 | 6.64 |
| 31 | 5 / 6 / 1.2 | 0.10 | 1.6 | 99.09 | 99.12 | 99.07 | 5.54 | 6.35 | 6.25 |
| 32 | 5.5 / 6 / 1.5 | 0.40 | 1.4 | 99.16 | 99.12 | 99.12 | 6.21 | 6.49 | 7.03 |
| 33 | 9 / 8.5 / 1.5 | 0.40 | 1.4 | 99.11 | 99.00 | 99.05 | 7.64 | 8.34 | 8.57 |
| 34 | 4 / 6 / 1.5 | 0.30 | 1.4 | 99.16 | 99.09 | 99.15 | 5.87 | 6.58 | 6.69 |

| 34 runs | Bias | RMSE | Largest | Correlation |
|---|---|---|---|---|
| O₂ purity, engine − measured [points] | +0.02 | 0.07 | 0.15 | 0.65 |
| O₂ purity, author's model − measured | +0.01 | 0.04 | 0.10 | 0.87 |
| O₂ recovery, engine − measured [points] | −0.82 | 0.83 | 0.94 | 0.993 |
| O₂ recovery, author's model − measured | +0.03 | 0.12 | 0.54 | 0.990 |

What this shows:

- **The purity agrees to 0.15 points in all 34 runs.** All the measured values are
  between 98.8 and 99.1 %, and the impurity is only Ar in the engine as in the thesis.
  This is a strong test of the Ar/O₂ separation, but the range is narrow. Thus the
  correlation is low: the engine gives a larger effect of the backfill time (t_B) on the
  purity than the measurement.
- **The recovery has the correct trend and a constant factor.** The engine gives
  0.89 ± 0.02 of the measured recovery in all the runs. The absolute difference is only
  0.8 points, because the recovery is low (6 to 10 %), but the engine needs 12 % more air
  than the unit for the same product. The author's model does not have this difference.
- **The pressure history** of run 31 agrees to 0.044 bar RMSE.

**What is a prediction and what is not.** Five constants of the valves and the pump are
not in the thesis. They were set with the pressure history of run 31 (Fig. 4.4). They
were not changed for the other 33 runs, and no constant was set with a purity or a
recovery. The isotherms and the pore data come from separate experiments.

## Results: breakthrough

Time at half of the feed mole fraction (engine) and the printed breakthrough time [s].

| Run | N₂ | O₂ | Ar |
|---|---|---|---|
| Pure gas into He: engine / measured | 444 / 468 | 144 / 155 | 157 / 167 |
| Air into He | 526 / 510 | 288 / 315 | 300 / 323 |
| Air into O₂ | 537 / 526 | – | 281 / 266 |

The differences are 2 to 9 %. The order of the gases is correct. The thesis does not
define its breakthrough time, so the half-height point is an assumption. The pure N₂ run
is sensitive to the heat balance: an isothermal bed gives 514 s.

## Cycle and how it is modelled

One bed is simulated. The half cycle is t_E + t_B + t_PR + t_AD (Table 4.3).

| Step | Time (run 31) | Bottom | Top |
|---|---|---|---|
| Equalisation down | 4 s | closed | valve to the other bed |
| Evacuation | t_B + t_PR (6.2 s) | vacuum pump | closed |
| Vacuum purge | t_AD (6 s) | vacuum pump | product, F_PG |
| Equalisation up | 4 s | closed | valve from the other bed |
| Backfill | t_B (1.2 s) | closed | product from the storage column |
| Pressurisation | t_PR (5 s) | feed through a valve | closed |
| Adsorption | t_AD (6 s) | feed at P_H | product; the purge and backfill draws |

- Purge and backfill gas come from the product through buffer tanks (the storage column
  of the unit).
- The net product is 0.10 LSTP/min (Table 4.4). The feed is a result of the model.
- O₂ recovery: the O₂ in the net product divided by the O₂ in all the feed.

## Provenance

`[C]` is a component, `[1]` is the only layer or adsorbent.

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 40.4 cm, 4.2 cm, 0.2 cm | `layer[1].length`, `bed.diameter`, `wall.thickness` | Table 4.2 | VPSA column |
| 34 cm, 3.2 cm | the same | Section 3.2.2 | breakthrough column. **Wall 0.15 cm is an assumption** |
| 0.36 | `layer[1].bed_void_fraction` | Table 4.2 | |
| 0.605 | `adsorbent[1].particle_void_fraction` | Table 4.2 | |
| 1218 kg/m³ | `adsorbent[1].solid_density` | Table 4.2, bulk density 0.780 g/cm³ | derived: 780 / (1 − 0.36) |
| 1.02 mm | `layer[1].particle_diameter` | Table 4.2 | |
| 1172 J/(kg K) | `adsorbent[1].heat_capacity` | Table 4.2 | |
| 0.3 W/(m K) | `layer[1].heat_dispersion_coefficient` | Table 4.2 | |
| q_max, b∞, ΔH | `adsorbent[1].isotherm[C].*` | Table 3.3 = Table 4.1 | values in `ferreira_2015.cpp`. N₂ has two sites. b is in 10⁻³ bar⁻¹ for all (the heading of Table 4.1 has a misprint for the second N₂ site) |
| **28.5**, 14.0, 15.0 kJ/mol | `adsorbent[1].heat_of_adsorption[C]` | Table 4.1 | N₂, O₂, Ar. **N₂ is derived**: the mean of 31.1 and 17.6 kJ/mol, weighted with the loadings at 1 bar and 25 °C |
| 3.6×10⁻⁹ m, 0.605 | in `adsorbent[1].kinetics[C].k` | Table 4.2 | VPSA: macropore LDF, Eq. 4.5 and 4.6 |
| **3** (tortuosity) | in `adsorbent[1].kinetics[C].k` | not printed | **assumption** (the usual value) |
| 0.13, 0.24, 0.23 s⁻¹ | `adsorbent[1].kinetics[C].k` | Table 3.6 | N₂, O₂, Ar. Breakthrough only: the author fitted them to these experiments |
| **Li–Finlayson** | `layer[1]` internal heat transfer | – | **deviation**: the thesis has its own Nusselt correlation (Eq. 4.12). No effect (attribution table) |
| **10 W/(m² K)** | `layer[1].external_htc` | not printed | **assumption**: no effect (attribution table) |
| **8000 kg/m³, 500 J/(kg K), 16 W/(m K)** | `wall.*` | "stainless steel" | **assumption**: usual values. The wall of the thesis has no heat capacity (Eq. 4.14): no effect (attribution table) |
| ideal-gas C_p | `fluid.gas_heat_capacity[C]` (`constant`) | not printed | **assumption** |
| 0.78 / 0.21 / 0.01 | feed composition | Table 4.4 | N₂, O₂, Ar |
| 25 °C | `bed.ambient_temperature`, feeds | Table 4.4 | |
| 0.10 LSTP/min | `step[Adsorption].top[Product].molar_flow` | Table 4.4 | 22.414 L/mol; continuous flow, so the step flow is × half cycle / t_AD |
| t_PR, t_AD, t_B, F_PG, P_H | step times, purge flow, feed pressure | Table 4.5, 4.7 | |
| **0.05 mol/(s bar)** | `step[Equalisation *].top[*].valve.cv` | Fig. 4.4, run 31 | **set with the pressure history** |
| **0.025 mol/(s bar), 0.14 bar** | `step[Evacuation, Vacuum purge].bottom[Vacuum]` valve and pressure | Fig. 4.4, run 31 | **set with the pressure history**. A pump with a constant speed and an end pressure is a linear valve law |
| **0.047 mol/(s bar)** | `step[Pressurisation].bottom[Feed].valve.cv` | Fig. 4.4, run 31 | **set with the pressure history** |
| **9.2×10⁻³ mol/s** | `step[Backfill].top[Backfill].molar_flow` | Fig. 4.4, run 31 | **set with the pressure swing of the storage column** (1.555 to 1.278 bar in 1.2 s, 0.99 L) |
| 40 cells | `layer[1].cells` | the thesis: 40 nodes | numerical |

## Model-form audit

| Item | Thesis (Chapter IV) | Deck | Same? |
|---|---|---|---|
| Isotherm | extended dual-site Langmuir | the same | yes |
| Rate | LDF with the macropore diffusivity, no capacity factor (Eq. 4.5) | lumped `k` = Eq. 4.5 as an expression of T and P | yes, but for the tortuosity |
| Gas, pressure drop | ideal, Ergun | the same | yes |
| Dispersion | Edwards–Richardson (Eq. 4.2) | the same | yes |
| **Energy** | gas and solid at different temperatures | one temperature (LTE) | **no** |
| **Wall** | quasi-steady balance, no heat capacity (Eq. 4.14) | heat capacity of steel | **no** |
| **Gas-to-wall coefficient** | Eq. 4.12 | Li–Finlayson | **no** |
| **Second bed, storage column, valves, pump** | all in the flowsheet, coefficients not printed | one bed, constant purge and backfill flow, coefficients set with Fig. 4.4 | **no** |
| Numerics | quadratic upwind, 40 nodes | scaled WENO, 40 cells | no |

The breakthrough model of Chapter III has one temperature for the gas, the solid and the
wall, and an overall heat transfer coefficient. Its mixture runs used IAST. The breakthrough tests here use the extended
isotherm.

The macropore LDF of Eq. 4.5 has no capacity factor (the slope of the isotherm). It is
much faster than the fitted breakthrough constants. The thesis uses the two in different
chapters and does not discuss the difference. The deck follows the thesis. The macropore
term of the engine always has a capacity factor, so the deck writes Eq. 4.5 as the
lumped coefficient `k(T, P)` of each cell, with the binary D_m at 1 bar and 25 °C
(2.07×10⁻⁵ m²/s; Ar 1.97×10⁻⁵) scaled by T^1.75/P.

## Attribution runs

One change at a time from run 31 (40 cells). To repeat one, set `FERREIRA_OPT`, for
example `FERREIRA_OPT="tortuosity=4"` (the bounds then do not apply), or use the probe
`Ferreira2015Test.DISABLED_Attribution` with `FERREIRA_CASES`. Measured: 99.12 % and
6.35 %. The table was made with `weno`, the engine's default before 0.28.

| Change | O₂ purity [%] | O₂ recovery [%] | Feed [LSTP/min] |
|---|---|---|---|
| **Base** | 99.09 | 5.54 | 8.52 |
| 20 cells / 80 cells | 98.73 / 99.20 | 5.56 / 5.52 | – |
| Breakthrough constants of Table 3.6 | 92.48 | 7.06 | 6.24 |
| Eq. 4.5 with the capacity factor (secant) | 97.13 | 6.60 | 7.01 |
| the same, tortuosity 2 | 97.74 | 6.21 | 7.49 |
| All macropore rates × 0.3 | 97.94 | 5.51 | 8.46 |
| Isothermal | 99.19 | 5.12 | 9.23 |
| IAST | 99.02 | 5.60 | 8.42 |
| All capacities × 0.9 | 99.00 | 5.88 | 8.01 |
| Gas in the particles: porosity 0.385 / 0.01 (from 0.605) | 99.10 / 99.14 | 5.65 / 5.84 | 8.35 / 8.08 |
| Wall to ambient 5 / 20 W/(m² K) | 99.08 / 99.09 | 5.54 / 5.53 | 8.51 / 8.53 |
| Wall with no heat capacity (Eq. 4.14) | 99.09 | 5.54 | 8.52 |
| Gas to wall 50 W/(m² K) (from Li–Finlayson) | 99.09 | 5.54 | 8.52 |
| + 3 K | 99.04 | 5.61 | 8.40 |
| Backfill flow × 0.75 / × 1.25 | 99.05 / 99.13 | 5.53 / 5.54 | 8.52 / 8.52 |
| End pressure of the pump 0.10 bar (from 0.14) | 99.09 | 5.34 | 8.83 |

Reading of the table:

- **The purity depends on the rate model.** The fitted breakthrough constants or a
  capacity factor give 92 to 98 %, not 99 %. The measured purity supports the fast
  macropore rate of Eq. 4.5.
- **The thermal model of the wall has no effect.** The differences from the thesis in the
  wall and its coefficients do not explain the recovery.
- **No single factor closes the recovery difference** and keeps the purity. The feed that
  the bed takes follows from the adsorbed amount at P_H and P_L. The capacity (10 %) gives
  0.3 of the 0.8 points. The product flow is a second candidate: the printed productivity
  of run 31 is 6 % higher than 0.10 LSTP/min over the adsorbent gives, but in run 32 it
  is 2 % lower, so this is not systematic.

## Grid and advection scheme

O₂ purity of run 31 [%] (measured: 99.12, the author's model: 99.07):

| Cells | `weno` | `weno_scaled` |
|---|---|---|
| 20 | 98.73 | – |
| 40 (the test) | 99.09 | 99.16 |
| 80 | 99.20 | 99.22 |
| 160 | – | 99.23 |

The other tested runs that moved out of their first bounds:

| Run | `weno`, 40 cells | `weno_scaled`, 40 cells | `weno_scaled`, 80 cells | Measured | Author's model |
|---|---|---|---|---|---|
| 3 | 98.88 | 98.93 | 98.98 | 98.98 | 98.88 |
| 24 | 99.04 | 99.10 | 99.15 | 99.03 | 99.04 |
| 25 | 98.85 | 98.90 | 98.96 | 98.83 | 98.86 |
| 30 | 99.15 | 99.22 | 99.27 | 99.10 | 99.14 |

The purity increases as the grid gets finer. On 40 cells `weno_scaled` is nearer to the
fine-grid value. The `weno` runs on 40 cells agree better with the author's model because
their grid error offsets a part of the difference. The better agreement is thus not a
better model.

## Bounds

Each tolerance is the measured error rounded up (a regression bound, not a target). The
bounds were set with `weno`. In 0.28, seven O₂ purity bounds of runs 3, 24, 25, 30 and 31
were set again from the `weno_scaled` errors, for the reason in the section above. The
recovery bounds did not change.

**Run 25, O₂ purity against the author's model: 0.05, set from the numerical spread.** The
bound was 0.04, and the error in the committed results is 0.0385. Round-off alone moves the
error up to 0.0441, so 0.04 was inside the spread:

| Run 25, 40 cells, `weno_scaled` | Stop cycle | O₂ purity [%] | Largest error [points] |
|---|---|---|---|
| The test, Linux (GCC) | 124 | 98.8985 | 0.0385 |
| The test, Windows (MSVC) | 105 | 98.8982 | 0.0382 |
| The test, macOS (Apple clang, arm64) | 95 | 98.8965 | 0.0365 |
| Linux, round-off changed (29 runs, 11 different results) | 92 to 135 | 98.8966 to 98.9035 | 0.0435 |
| Windows, round-off changed (13 runs, 6 different results) | 100 to 155 | 98.8941 to 98.9012 | 0.0412 |
| macOS, round-off changed (10 runs, 3 different results) | 95 to 119 | 98.8965 to 98.9041 | 0.0441 |
| Linux, no CSS acceleration, round-off changed (3 runs) | 181 to 183 | 98.8991 | 0.0391 |
| All three platforms, `css.state_tolerance` 2×10⁻⁶, round-off changed (8 runs) | 211 to 252 | 98.8995 to 98.8998 | 0.0398 |

"Round-off changed" is one of these changes: a different order of the three loadings in the
sum that scales the acceleration, the maths library without its FMA instructions (not on macOS), or an
initial pressure that is different by a factor of 1 ± 2.4×10⁻¹⁴ or less.

- **Cause.** The Anderson acceleration amplifies a difference in the last bit. Thus the runs
  make different jumps and stop at different cycles. Each stop obeys the CSS rule
  (`css.state_tolerance` 2×10⁻⁵), and the purity is then up to 0.006 points from the
  converged value. Without acceleration, the runs agree to 2×10⁻⁵ points.
- **Two runs of one binary** could differ before
  [#589](https://github.com/samaffleck/skarstrom/pull/589), because that sum used the order
  of the memory addresses ([#584](https://github.com/samaffleck/skarstrom/issues/584)). One
  of the three possible sums gives 98.9012 on Windows. This is the value with which the test
  failed on some Windows CI runs. The order is now fixed, so one binary gives one value.
- **The CPU model has no effect.** Two Linux runners (Intel, AMD) and three Windows runners
  gave the same bits. Only a CPU without FMA gives a different value.
- **A tighter CSS tolerance is not a solution.** The converged error is 0.0395 to 0.0398, so
  the margin to 0.04 stays smaller than the spread, and the run takes twice as many cycles.

The same type of change (five on each run, Linux) moves the purity of the other five runs by
0.002 to 0.006 points. All of them stay in their bounds. Run 24 has the smallest margin, 0.002 points.

## Open items

- The 11 % lower recovery in all 34 runs.
- The tortuosity, the wall data and the valve coefficients of the author's flowsheet.
- The prototype unit (Table 4.9).
- The article was not read, only the thesis.

Because of the open items, the case has no `showcase` record in `papers.json`.
