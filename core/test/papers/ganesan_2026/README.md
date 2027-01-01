# Ganesan & Grande (2026): direction of the pressure equalisation in a biogas PSA

A measured four-bed pressure swing adsorption unit that makes biomethane from CH₄/CO₂
60/40 at 3 bar on the carbon molecular sieve KP-407. The separation is kinetic: CO₂
enters the micropores approximately 440 times faster than CH₄. The experiment changes
only the direction of the two pressure equalisations: from the top of the donor bed to
the top (T-T) or to the bottom (T-B) of the receiver bed.

> S. Ganesan, C.A. Grande, *Impact of pressure equalization direction on product purity
> in Pressure Swing Adsorption (PSA) process*, Adsorption 32 (2026) 36.
> DOI: [10.1007/s10450-026-00702-2](https://doi.org/10.1007/s10450-026-00702-2)
> (open access, CC BY-NC-ND).

The paper and its supplementary information (SI) were read in full. They are not in this
repository. The digitised curves are in `core/data/ganesan_2026/` (refer to its README).

## Summary

- **The effect of the direction agrees.** The purity changes by −0.70 and −0.89 points
  (measured −0.64 and −1.03).
- **The purity itself does not agree.** It is 4.5 to 4.7 points too low with the
  parameters that the paper prints. No value was fitted to close this difference.
- **The cause is open.** No candidate agrees with the purity, the pressures and the
  temperatures at the same time. Refer to "Candidates for the purity difference".

**Do not use this case as evidence for an absolute purity.** It is evidence for the sign
and the size of the effect of the direction.

## Reproduced cases

| Test | Conditions | Compared with |
|---|---|---|
| `EqualisationDirection` | E1 and E2 T-T; E2 T-B; E1 and E2 T-B | Tables 2 and 3, Fig. 2: experiment and the authors' gPROMS model |
| `LinePressureDrop` | the two T-B configurations with 0.05 bar in the T-B line | Table 3; Table S.I. 11 |
| `IsothermFit` | the dual-site fit against the printed isotherm | Table S.I. 4 |

No example deck ships with this case.

## Results

Purity: CH₄ in the product [mol %]. Tail gas: CO₂ in the evacuated gas [mol %].

| | T-T | E2 T-B | E1 and E2 T-B |
|---|---|---|---|
| Purity: engine | 91.67 | 90.97 | 90.77 |
| Purity: experiment / authors' model | 96.33 / 96.48 | 95.69 / 95.60 | 95.30 / 95.22 |
| **Change of the purity from T-T: engine** | – | **−0.70** | **−0.89** |
| **the same: experiment** / authors' model | – | **−0.64** / −0.88 | **−1.03** / −1.26 |
| Tail gas: engine | 94.21 | 94.08 | 94.04 |
| Tail gas: experiment | 90.11 | 89.80 | 87.75 |
| CH₄ recovery: engine | 96.4 | 96.4 | 96.4 |
| CH₄ recovery: experiment | 93.07 | 92.90 | 91.32 |

| T-T | Engine | Experiment | Authors' model |
|---|---|---|---|
| Pressure after D1 / D2 [bar] | 1.91 / 1.02 | 1.77 / 1.21 | 1.83 / 1.16 |
| Pressure over the cycle, RMSE [bar] | – | 0.17 | – |
| Temperature at x/L = 0.15 / 0.40 / 0.625, RMSE [K] | – | 3.9 / 3.2 / 1.3 | – |

- The measured recovery is not an independent number. It follows from the measured
  compositions of the feed, the product and the tail gas to 0.01 points.
- The limit for the change of the purity is 0.4 points. **The limit is met, but the
  result depends on the dispersion model.** With the dispersion coefficient of the paper
  (see the audit) the changes are −0.50 and −0.65 points. The second one is then 0.38
  points from the experiment, only just in the limit.
- The simulated temperature swing is approximately 1.5 times the measured one. The wall
  coefficient of the paper's correlation is too small: with 60 W/(m² K) in place of 18.5
  the RMSE is 1.2 / 0.7 / 0.25 K. The authors say that they tuned the heat-transfer
  parameters, but they do not give the values. The purity changes by only +0.25 points.

### Line pressure drop

The donor ends 0.05 bar above the receiver, in the T-B lines only.

| CO₂ in the tail gas [mol %] | E2 T-B | E1 and E2 T-B |
|---|---|---|
| Engine, no pressure drop → 0.05 bar | 94.08 → 93.93 (−0.16) | 94.04 → 93.75 (−0.29) |
| Authors' model, no pressure drop → 0.05 bar | 90.91 → 90.08 (−0.83) | 91.43 → 88.13 (−3.30) |

The sign agrees, but the effect is 5 to 11 times smaller in the engine. With 0.05 bar
the donor keeps only a few per cent more gas for the evacuation, which cannot lower the
tail gas by 3 points. The change of the authors' model probably contains something else.
The paper also names the volume of the line, but it gives no value.

## Cycle and how it is modelled

One bed is simulated. A connection takes the gas of a donor step to its receiver step.

| Step | Time [s] | Bottom | Top |
|---|---|---|---|
| Adsorption 1 (A) | 120 | feed, 600 sccm | product at 3 bar |
| Adsorption 2 (A) | 20 | feed, less the part for PF | product at 3 bar |
| D1 | 120 | closed | to the bed in E1 |
| D2 | 20 | closed | to the bed in E2 |
| Evacuation (EV) | 120 | the measured pressure curve | closed |
| E2 | 20 | from D2 (T-B) | from D2 (T-T) |
| E1 | 120 | from D1 (T-B) | from D1 (T-T) |
| Feed pressurisation (PF) | 20 | a part of the feed | closed |

- The donor has a valve against the logged pressure of the receiver. The receiver replays
  the flow and the composition of the donor. The moles of the two streams are equal to
  2×10⁻⁴ in each cycle. Two connected valves conserve the moles only at cyclic steady
  state (CSS), and with fast valves the equalisation pressures stay near their
  first-cycle values.
- **CH₄ steady state.** CH₄ needs many cycles (1/K_m = 7.7 h, 49 cycles). The runs use
  Anderson acceleration and stop at CSS (103 to 131 cycles). The test then examines the
  moles of the last cycle: CH₄ and CO₂ close to 10⁻³ (measured 7×10⁻⁵). It also examines
  the end pressures of the two beds of each equalisation (equal to 0.005 bar), because the
  CSS test does not see them (#605). A start from the feed gas at 1 bar gives the same
  purity to 0.01 points.

## Isotherm fit

The paper uses the multi-site Langmuir isotherm. The engine does not have this form.
**The deck has an extended dual-site Langmuir fit, an approximation.** The fit is to the
printed isotherm at 290 to 306 K, 0.05 to 3 bar and all compositions, not to a
measurement of this case.

| | RMS relative error | Largest |
|---|---|---|
| CO₂ | 1.7 % | 4.5 % |
| CH₄ | 10.6 % | 51 % |

The large CH₄ errors are at a high CO₂ loading. Sensitivity of the purities to the CH₄
fit (base: 91.65, −0.68, −0.87 with 15 cells):

| | T-T purity | E2 T-B | E1 and E2 T-B |
|---|---|---|---|
| CH₄ loading × 0.9 | 91.62 | −0.68 | −0.87 |
| CH₄ loading × 1.1 | 91.69 | −0.69 | −0.88 |
| a second fit with 4 times the weight on CH₄ | 91.62 | −0.68 | −0.87 |

Thus the fit is not the cause of the purity difference. A multi-site Langmuir kind in the
engine would remove the approximation.

## Provenance

`[C]` is a component, `[1]` is the only layer or adsorbent. Assumptions and deviations are
in bold.

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 0.2565 m, 0.02 m | `layer[1].length`, `bed.diameter` | Table 1 | |
| 0.37 | `layer[1].bed_void_fraction` | Table S.I. 3 | the printed mass, 53.15 g per bed, is 1.2 % less than 1060 × (1 − 0.37) gives |
| 0.46 | `adsorbent[1].particle_void_fraction`, `kinetics[C].macropore_void_fraction` | Table S.I. 3 | |
| 1060 kg/m³ | `adsorbent[1].solid_density` | Table S.I. 3 | particle density |
| 1.6 mm | `layer[1].particle_diameter` | Table S.I. 3, r_p = 0.8 mm | |
| 880 J/(kg K) | `adsorbent[1].heat_capacity` | Table S.I. 3 | |
| 9 mm, 7860 kg/m³, 477 J/(kg K) | `wall.*` | Table S.I. 3 | |
| 45 W/(m² K) | `layer[1].external_htc` | Table S.I. 3 | |
| **18.5 W/(m² K)** | `layer[1].internal_htc` | SI Section 2: h_w = k_g/d_c (12.5 + 0.048 Re) | derived: k_g = 0.029 W/(m K), Re ≈ 5. **A constant**, the engine does not have this correlation |
| **fit** | `adsorbent[1].isotherm[C].*` | Table S.I. 4 | **fit**, refer to "Isotherm fit" |
| 20.065, 23.387 kJ/mol | `adsorbent[1].heat_of_adsorption[C]` | Table S.I. 4 | CH₄, CO₂ |
| 3.62×10⁻⁵, 1.58×10⁻² s⁻¹ | `adsorbent[1].kinetics[C].k` | Table S.I. 4 | CH₄, CO₂; the SI calls it "micropore diffusion coefficient" but uses it as the LDF constant (eq. 4) |
| **3** | `kinetics[C].tortuosity` | not stated (checked: paper, SI) | **assumption**, small effect |
| **50 nm** | `kinetics[C].pore_radius` | not stated (checked: paper, SI) | **assumption**, small effect |
| 600 sccm = 4.461×10⁻⁴ mol/s | feed `molar_flow` | Table 1 | derived: 22.414 L/mol, which gives the printed productivities |
| 0.6 / 0.4 | feed `y[C]` | Table 1 | |
| 298.15 K | feed, ambient, initial temperature | Table 2 is at 298 K | Table S.I. 3 prints 303 K for the feed. Refer to the attribution table |
| 3 bar | product pressure | Table 1 | the measured pressure in Fig. 2a is 3.06 bar |
| step times | `step[*].time` | Fig. 1b, Fig. 2a | |
| **0.39** | the part of the feed for PF | not stated | **assumption**: the bed gets to 3 bar in 20 s. No effect (attribution table) |
| 0.1595 bar, exp(−0.288 t) | `step[Evacuation].bottom.pressure_exponential_*` | Fig. 2a (digitised) | the measured curve is imposed. Table 1 prints "~ 0.15 bar" |
| **3×10⁻³ mol/(s bar)** | `valve.cv` of D1 and D2 | the values are "tuned", not given | **assumption**: the pressures are equal after 5 to 10 s, as in Fig. 2a |
| ideal-gas C_p(T) | `fluid.gas_heat_capacity_mode` | not stated | the engine's default |
| 20 cells | `layer[1].cells` | the paper: 30 finite elements | numerical |

## Model-form audit

| Item | Paper | Deck | Same? |
|---|---|---|---|
| **Isotherm and mixture rule** | multi-site Langmuir | extended dual-site Langmuir, fitted | **no** |
| Rate | bi-LDF: film, macropore, micropore; a balance of the macropore gas | the same three resistances in series, one LDF | approximately: with the micropore term alone the purity changes by 0.15 points |
| **Axial dispersion** | D_m/ε (2 + 0.5 Sc Re) | Ruthven: 0.7 D_m + 0.5 d_p u/ε | **no**: refer to the text below |
| Film coefficients | 2 + 1.1 Re^0.6 Sc^(1/3) | the same | yes |
| Pressure drop | Ergun | Ergun | yes |
| Energy | gas, solid and wall temperatures | the same | yes |
| **Wall coefficient, inside** | k_g/d_c (12.5 + 0.048 Re) | constant 18.5 W/(m² K) | approximately |
| **Heat dispersion** | a coefficient λ, no value | 0 | **not known** |
| **Valves** | tuned, no values | 3×10⁻³ mol/(s bar) | **not known** |
| Beds | four beds at the same time | one bed with connections | the same at CSS |

**Dispersion.** The paper's form is the Wakao–Funazkri correlation with 2 in place of 20.
The engine has 20 only, which is ten times the molecular term of the paper. Ruthven's
form is nearer (0.7 against 5.4, the coefficient of D_m), so the deck uses it. A local
build of the engine with 2 in place of 20 gave a T-T purity of 91.24 % and changes of
−0.50 and −0.65 points (20 cells). The engine in this repository does not have this form.

## Attribution runs

One change at a time from the base, all with 15 cells and one temperature for gas and
solid (this gives the same results as the test to 0.02 points). All the runs reached CSS.
To repeat one, set `GANESAN_OPT` and run the probe, for example:

`GANESAN_OPT="ltne=0 cells=15 k_co2=0.0316" GANESAN_CASES="0 1 2"` with
`--gtest_also_run_disabled_tests --gtest_filter=Ganesan2026Test.DISABLED_Attribution`.

Pressures and tail gas are those of T-T.

| Change | T-T purity | E2 T-B | E1, E2 T-B | Recovery | Tail gas | P after D1 / D2 |
|---|---|---|---|---|---|---|
| **Experiment** | **96.33** | **−0.64** | **−1.03** | **93.1** | **90.1** | **1.77 / 1.21** |
| **Base** | 91.65 | −0.68 | −0.87 | 96.4 | 94.2 | 1.92 / 1.02 |
| Start: feed gas at 1 bar | 91.65 | −0.68 | −0.87 | 96.4 | 94.2 | 1.91 / 1.02 |
| *Evacuation* | | | | | | |
| linear to 0.15 bar in 120 s | 80.50 | −0.30 | −0.41 | 97.1 | 93.8 | 1.99 / 1.14 |
| linear to 0.15 bar in 30 s | 92.02 | −0.64 | −0.82 | 96.4 | 94.3 | 1.91 / 1.01 |
| end pressure 0.13 bar | 93.48 | −0.67 | −0.86 | 96.3 | 94.1 | 1.90 / 1.00 |
| end pressure 0.19 bar | 89.70 | −0.67 | −0.86 | 96.6 | 94.3 | 1.93 / 1.04 |
| *Kinetics* | | | | | | |
| micropore term alone | 91.80 | −0.73 | −0.94 | 96.4 | 94.2 | 1.92 / 1.02 |
| tortuosity 6 | 91.53 | −0.65 | −0.82 | 96.5 | 94.2 | 1.91 / 1.02 |
| pore radius 500 nm | 91.72 | −0.70 | −0.90 | 96.4 | 94.2 | 1.92 / 1.02 |
| K_m of CO₂ × 0.5 | 88.62 | −0.34 | −0.41 | 96.6 | 94.1 | 1.88 / 1.02 |
| K_m of CO₂ × 2 | 92.73 | −1.00 | −1.29 | 96.4 | 94.2 | 1.93 / 1.02 |
| K_m of CH₄ = 0 | 91.20 | −0.61 | −0.77 | 96.6 | 94.3 | 1.92 / 1.02 |
| K_m of CH₄ × 2 | 91.97 | −0.71 | −0.91 | 96.3 | 94.0 | 1.91 / 1.02 |
| **K_m of CO₂ and CH₄ × 15** | 97.37 | −1.11 | −1.43 | 93.2 | 90.5 | 1.80 / 0.98 |
| *Isotherm* | | | | | | |
| Rocha (2016), the same sieve, measured | 85.22 | −0.36 | −0.42 | 96.7 | 93.8 | 1.89 / 1.01 |
| Rocha and K_m × 15 | 95.28 | −0.74 | −1.05 | 91.4 | 87.9 | 1.66 / 0.93 |
| K₀ of CO₂ = 1.15×10⁻⁴ bar⁻¹ (printed 5.15×10⁻⁴) | 88.99 | −0.50 | −0.64 | 96.5 | 94.0 | 1.90 / 1.01 |
| the same and K_m × 15 | 96.79 | −0.84 | −1.16 | 91.7 | 88.5 | 1.69 / 0.94 |
| *Bed, heat, operation* | | | | | | |
| dispersion of the paper (local build) | 91.22 | −0.48 | −0.63 | 96.4 | 94.1 | 1.92 / 1.02 |
| Wakao–Funazkri dispersion | 90.51 | −0.29 | −0.39 | 96.3 | 93.8 | 1.91 / 1.02 |
| no dispersion | 91.90 | −0.81 | −1.04 | 96.5 | 94.2 | 1.92 / 1.02 |
| wall coefficient 60 W/(m² K) | 91.91 | −0.74 | −0.94 | 96.1 | 93.8 | 1.93 / 1.04 |
| isothermal | 92.78 | −0.92 | −1.21 | 95.9 | 93.5 | 1.96 / 1.06 |
| 293.15 K | 91.29 | −0.66 | −0.84 | 96.4 | 94.2 | 1.91 / 1.02 |
| 303.15 K | 91.96 | −0.70 | −0.90 | 96.5 | 94.3 | 1.92 / 1.02 |
| dead volume (particle porosity + 0.1) | 91.69 | −0.75 | −0.96 | 96.1 | 93.7 | 1.92 / 1.02 |
| equalisation valves × 0.1 | 92.14 | −1.15 | −1.37 | 96.4 | 94.2 | 1.91 / 1.02 |
| 0.5 of the feed to PF | 91.67 | −0.68 | −0.88 | 96.4 | 94.2 | 1.93 / 1.02 |

Reading of the table:

- **The sign of the effect does not change in any run.** T-T always gives the highest
  purity, and T-B in the two equalisations the lowest. The paper's conclusion is robust.
- **The size of the effect does change**, from −0.4 to −1.4 points for E1 and E2 T-B. It
  increases with the CO₂ rate constant and decreases with dispersion. Thus the good
  agreement of the base is in part a coincidence of these two.
- The end pressure of the evacuation is important: 0.6 points of purity per 0.01 bar. The
  read uncertainty of Fig. 2a (0.02 bar) is 1.2 points, not 4.6.
- Only faster kinetics gives the measured purity.

## Candidates for the purity difference

1. **The printed CO₂ isotherm is probably not the one that the authors simulated.** The
   printed K₀ and ΔH give a Henry constant of 6.4 bar⁻¹ at 298 K. L.A.M. Rocha (MSc
   thesis, Universidade do Porto, 2016,
   [handle](https://repositorio-aberto.up.pt/bitstream/10216/90148/2/35605.pdf),
   Table 5.1) measured the same sieve and gives 0.98 bar⁻¹. For CH₄ the two sources agree
   (0.43 and 0.46 bar⁻¹). The CO₂ loadings in Fig. 3 of the paper (approximately
   2 mol/kg at the feed end and 0.4 to 0.9 mol/kg after the evacuation) agree with the
   small constant. With the printed one the engine has approximately 3 and 2 mol/kg.
2. **The rate constants.** The SI calls K_m a "micropore diffusion coefficient". If the
   printed values are D/r², the LDF constant is 15 times larger. With this change the
   purity is 95.3 % (Rocha) to 97.4 % (printed isotherm). But the thesis of Rocha gives
   D/r² = 0.75 to 1.0×10⁻³ s⁻¹ for CO₂, so 15 D/r² = 0.011 to 0.015 s⁻¹. This agrees with
   the printed 0.0158 s⁻¹ with the 15 already in it.
3. **The temperatures do not agree with candidate 2.** The temperature swing at x/L = 0.15
   is 11.7 K in the experiment. With the wall coefficient of 60 W/(m² K) the printed
   parameters give 13 K, but the fast kinetics gives 27 K (printed isotherm) or 21 K
   (Rocha).
4. **The parameters that the authors tuned** (valve coefficients and heat transfer) are
   not printed.

The sources that the paper cites for the isotherm and the kinetics (its SI references 2
and 5) were not read. The tests use the printed values and no candidate.

## Bounds

Each tolerance is the measured error rounded up (a regression bound, not a target). The
exception is the change of the purity with the direction. Its limit of 0.4 points was set
before the runs, as the acceptance test of the case. The wide purity bounds (4.7 to 4.9
points) show the disagreement; they do not hide it.

## Open items

- The absolute purity: the CO₂ isotherm and the rate constants that the authors used.
- A multi-site Langmuir isotherm and the paper's dispersion coefficient in the engine.
- The small effect of the line pressure drop on the tail gas.
- The valve coefficients, the heat-transfer parameters, the tortuosity and the pore
  radius: not printed.

Because of the open items, the case has no `showcase` record in `papers.json`.
