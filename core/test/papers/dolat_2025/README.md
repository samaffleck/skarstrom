# Dolat et al. (2025): cyclic CO₂ capture and methanation on a NiRu–Ca/Al dual-function material

## Citation

> M. Dolat, A.D. Wright, S. Bahrami Gharamaleki, L.-P. Merkouri, M.S. Duyar,
> M. Short, *Kinetic modelling of the CO₂ capture and utilisation on NiRu-Ca/Al
> dual function material via parameter estimation*, Computers & Chemical
> Engineering 206 (2026) 109537 (online 2025).
> DOI: [10.1016/j.compchemeng.2025.109537](https://doi.org/10.1016/j.compchemeng.2025.109537) (Crossref-checked).
> Preprint: arXiv:2510.12439, DOI [10.48550/arXiv.2510.12439](https://doi.org/10.48550/arXiv.2510.12439) (CC BY-NC-ND 4.0).
> Code and data: Zenodo DOI [10.5281/zenodo.15678772](https://doi.org/10.5281/zenodo.15678772) (CC BY 4.0).

This is the validation of the reactions of the adsorbed phase and of the
per-step reaction scope (`docs/reactions.md`, "Adsorbed species" and
"Reactions in some steps only").

## System

A dual-function material (DFM) holds a sorbent and a catalyst on one support:
15 wt% Ni, 1 wt% Ru and 10 wt% Ca(O) on 1 mm alumina spheres. One cycle in a
fixed bed has three steps:

1. **Adsorption:** 12.2 vol% CO₂ in N₂. CaO is carbonated.
2. **Purge:** N₂. Weakly bound carbonate decomposes.
3. **Hydrogenation:** 10 vol% H₂ in N₂. H₂ spillover decomposes the stored carbonate, and the CO₂ that it releases is methanated on Ni/Ru (Sabatier).

The cycle is isothermal at 220, 300 or 380 °C and 1 atm.

## Files

- `dolat_2025.cpp`: fixture `Dolat2025Test`. It builds every deck from kind names (`deck_builder.h`) and the parameter registry. The paper's constants are at the top, converted to SI.
- `reference_values.csv`: the numbers of Table 3 (the coverage at the start of hydrogenation, and the capacities that are deck inputs).
- `core/data/dolat_2025/`: the authors' measured outlet data, and their provenance (`README.md` there).
- `assets/` (git-ignored): the preprint and its local text extraction.

Bundled example deck (written by the test):

- `Dolat2025_DFM_Cycle`: the chained three-step cycle at 380 °C. `ChainedCycle` saves it after the run reaches its periodic state.

## Reproduced cases

| Test | What it does | Asserted |
|---|---|---|
| `Adsorption_380C` | The 380 °C adsorption step from the start state of `Adsorption_PE.py` (θ_H₂O = 0.5, θ_CO₂ = 0, N₂ in the bed), 1200 s. | Outlet CO₂ NRMSE (over the feed fraction) and the time at y_feed/2, after the analyser filter |
| `Hydrogenation` | Purge (900 s) then hydrogenation (1800 s) at 220, 300 and 380 °C, from the start of `Purge_Hydrogenation_PE.py` (θ_CO₂ = 1, 12.2 % CO₂ in the bed gas). | θ_CO₂ at the start of hydrogenation against Table 3 and against the script's purge equation; outlet CH₄, H₂O and CO₂ NRMSE (over the measured peak) after the analyser filter; CH₄ yield (Eq. 2) |
| `ChainedCycle` | The three steps chained from a clean bed to the periodic state at 380 °C. | Recorded only; saves the example deck |
| `DISABLED_Attribution` | The one-factor runs of [Attribution](#6-attribution). About 12 min, so not part of the suite: run it with `--gtest_also_run_disabled_tests`. | Recorded only |

The suite is in `ADSIM_PAPER_TESTS` (ctest label `paper`). It takes about 8.5 min:
adsorption 26 s, hydrogenation 3.6 min, chained cycle 4.4 min.

## Validation status

| Step | Status | Where |
|---|---|---|
| 1. Source | **Done** for the preprint (full text read) and the Zenodo code and data. The journal version of record was not read; the preprint is used. | [Source](#1-source) |
| 2. Provenance audit | **Done.** | [Provenance](#2-provenance-audit) |
| 3. Model-form audit | **Done.** Every rate of the paper is a reaction of the adsorbed phase. The per-step scope switches the rates by step. The remaining differences are recorded. | [Model form](#3-model-form-audit) |
| 4. Data | **Done.** The measured data are from the authors' repository, transcribed to `core/data/dolat_2025/`. | [Data](#4-data) |
| 5. Metrics | **Done.** | [Errors](#5-metrics-and-errors) |
| 6. Attribution | **Done.** | [Attribution](#6-attribution) |
| 7. Report | **Done.** Bounds are set from the measured errors, and the validation page is regenerated. | |

## 1. Source

- **Text.** The full text of the arXiv preprint (v1, 14 Oct 2025, 32 pages, 3 tables, 10 figures) was read. It was kept locally and not committed. The journal version of record is behind a paywall and was not read. Its values could differ from the preprint.
- **Code and data.** The Zenodo record (`MeshkatD/DFM_Kinetics_PE` v1.0, commit `116ba74`) contains two scripts and the measured outlet data:
  - `Adsorption_PE.py` fits the adsorption stage.
  - `Purge_Hydrogenation_PE.py` fits purge and hydrogenation together.
  - The scripts are the paper's model as it was run. They were read, not run. Where they differ from the printed text, both values are recorded below, with the decision.
- **SI.** The preprint has no supplementary information.

## 2. Provenance audit

Registry paths use the deck's names. `ads = adsorbent[NiRu-Ca/Al DFM]`; the
steps are `Adsorption`, `Purge` and `Hydrogenation`. The kinetic constants are
user variables (`variable[k1]` ...), so they are tunable registry paths and the
rate expressions read them. Bold marks a deviation from the paper or a choice
between the paper's text and its code.

### Bed and operation

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 1.0 cm bed length | `layer[DFM bed].length` = 0.01 m | Table 1 (L) | The tube is 20 cm long. The bed is held to 1 cm "to approximate differential reactor conditions" (Sect. 2.3). |
| 2.216 cm inside diameter | `bed.diameter` = 0.02216 m | Table 1 (D_i); Sect. 2.2 | |
| 0.35 bed voidage | `layer[DFM bed].bed_void_fraction` | Table 1 (ε) | Eq. 3 puts the gas in the bed voids only (ε ∂C/∂t), so `ads.particle_void_fraction` = 0. |
| 2.0 g DFM | `ads.solid_density` = 797.8 kg/m³ | Table 1 (W_DFM) | derived: ρ_b = 2.0 g / (π/4 · 2.216² cm² · 1.0 cm) = 518.6 kg/m³ and ρ_s = ρ_b / (1 − 0.35) = 797.8 kg/m³. The scripts use π ≈ 3.14, which gives ρ_b 0.05 % higher. |
| 1 mm particle diameter | `layer[DFM bed].particle_diameter` | Sect. 2.1 | Only used by the momentum balance (Kozeny–Carman). The pressure drop over 1 cm is negligible. |
| D = 0.16 cm²/s | `layer[DFM bed].dispersion_coefficient` = 4.571 × 10⁻⁵ m²/s | Table 1 (D) | derived: the paper's dispersive flux is D ∂C/∂z per bed area (Eq. 3, scripts). The engine's flux is ε D_ax C ∂y/∂z, so D_ax = D/ε = 0.16/0.35 cm²/s. The same constant applies to every component and temperature. |
| 202 mL/min at 293 K, 1 atm | `variable[u_293]` = 8.729 × 10⁻³ m/s; `step[*].bottom[Feed].velocity` = `u_293 * T_bed / 293` | Table 1 (F_total, T_amb) | derived: 3.367 cm³/s / 3.857 cm² = 0.873 cm/s at 293 K. At the bed temperature this is 1.946 cm/s (653 K), 1.708 (573 K) and 1.469 (493 K). The scripts use 1.95, 1.71 and 1.47 cm/s. |
| 1 atm in every step | `initial.pressure`, `step[*].top.pressure` = 101325 Pa | Table 1 (P) | |
| 220, 300, 380 °C, isothermal | `variable[T_bed]` (493.15, 573.15, 653.15 K); `initial.temperature` and the feed temperatures = `T_bed`; energy balance off | Table 1 note 2; Sect. 2.3 | The paper has no energy balance. The heats of reaction are 0 and unused. The paper prints none. |
| Adsorption: 12.2 % CO₂ / N₂, 1200 s | `step[Adsorption].time`, `step[Adsorption].bottom[Feed].y[*]` | Table 1; Sect. 2.3; Sect. 4.1 | Table 1 says "> 1200 s". The scripts and Sect. 4.1 use 1200 s. |
| Purge: N₂, 900 s | `step[Purge].time` | Table 1; Sect. 4.1 | Table 1 says "> 900 s". |
| Hydrogenation: 10 % H₂ / N₂, 1800 s | `step[Hydrogenation].time` | Table 1; Sect. 4.1; scripts | **Decision 7.** Sect. 2.3 and Fig. 3 say 20 min, and the repository README says 30 min. Table 1 ("> 1800 s"), Sect. 4.1 and the scripts say 1800 s, and the data run to about 1920 s. The deck uses 1800 s, and the comparisons use the data from 0 to 1800 s. |
| Danckwerts inlet, zero-gradient outlet | engine boundaries | Eqs. 5, 6 | The scripts fix the concentration at the inlet node (see the model-form audit). |
| Start states | probe run, then the loadings and the gas set in the start state (`StartState` in the test) | `Adsorption_PE.py`, `Purge_Hydrogenation_PE.py` | **Decision 6.** See [Start states and chaining](#start-states-and-chaining). |

### Kinetics

The paper's units: C in mmol/cm³, P in atm, rates in mmol g⁻¹ s⁻¹, E in J/mmol
(= kJ/mol). Conversions: a constant in cm³ g⁻¹ s⁻¹ times 10⁻³ is in m³ kg⁻¹ s⁻¹
(the engine's `c_<C>` is in mol/m³), and mmol g⁻¹ s⁻¹ = mol kg⁻¹ s⁻¹. Every
expression uses the engine's gas constant `R` (8.3145 J mol⁻¹ K⁻¹; the scripts
use 8.314).

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| k1 = 60 cm³ s⁻¹ g⁻¹ | `variable[k1]` = 0.060 | Table 2; both scripts | Uptake, Eq. 7: reaction `CO2 uptake`, CO₂ → CO₂*, `k1 * c_CarbonDioxide * theta_free`. |
| k2 = 12 cm³ s⁻¹ g⁻¹ | `variable[k2]` = 0.012 | `Purge_Hydrogenation_PE.py` | **Decision 1.** Table 2 gives 20. Reaction `CO2-H2O exchange`, CO₂ + H₂O* → CO₂* + H₂O, `k2 * c_CarbonDioxide * theta_Water`. |
| k3 = 20 cm³ s⁻¹ g⁻¹ | `variable[k3]` = 0.020 | `Purge_Hydrogenation_PE.py` | **Decision 1.** Table 2 gives 1.0. Reaction `H2O uptake`, H₂O → H₂O*, `k3 * c_Water * theta_free` (Eq. 8). |
| k4 = 0.012 mmol g⁻¹ s⁻¹, E4 = 34 J/mmol, α = 0.5 | `variable[k4]`, `variable[E4]` = 34000 J/mol, `variable[alpha]` | Table 2 | **Decision 2.** Reaction `Carbonate desorption`, CO₂* → CO₂, `k4 * exp(-E4 / (R * T) * (1 - alpha * theta_CarbonDioxide)) * theta_CarbonDioxide`, the script's form. |
| k5 = 43.96 × 10³ mmol g⁻¹ s⁻¹ atm⁻⁵ⁿ, E5 = 65 J/mmol, n = 0.14 | `variable[k5]`, `variable[E5]`, `variable[n_LK]` | Table 2 (note 1: n fixed from Lunde & Kester) | **Decision 3.** Reaction `Sabatier`, CO₂ + 4 H₂ → CH₄ + 2 H₂O (gas), Eq. 11. |
| K_eq(T) | inside the `Sabatier` expression | **not printed** (Eq. 11 names it only) | **Decision 8.** The scripts' Lunde & Kester form: K_eq = exp(0.5032 (56000/T² + 34633/T − 16.4 ln T + 0.00557 T) + 33.165) atm⁻². |
| Regularisation of Eq. 11 near equilibrium | inside the `Sabatier` expression | Sect. 3.2.2 (no numbers printed); scripts | For \|Δ\| ≤ 10⁻⁶ atm⁵, \|Δ\|ⁿ becomes (268851.797 − 1.2430782 × 10¹¹ \|Δ\|)\|Δ\|, keeping the sign, as the scripts do. It is continuous at 10⁻⁶. |
| k6 = 38 cm³ s⁻¹ g⁻¹, E6 = 14 J/mmol | `variable[k6]` = 0.038, `variable[E6]` | Table 2; Eq. 12 | Reaction `H2-assisted decomposition`, CO₂* → CO₂, `k6 * exp(-E6 / (R * T)) * theta_CarbonDioxide * c_Hydrogen`. H₂ is in the rate but not in the stoichiometry. |
| k7 = 144 cm³ s⁻¹ g⁻¹, E7 = 10 J/mmol, k8 = 0.003 | `variable[k7]` = 0.144, `variable[E7]`, `variable[k8]` | Table 2; Eq. 13 | Reaction `H2O adsorption`, H₂O → H₂O*, `k7 * exp(-E7 / (R * T)) * c_Water * theta_free - k8 * theta_Water`. Table 2 gives k8 in cm³ s⁻¹ g⁻¹, but k8 θ_H₂O is a rate, so mmol g⁻¹ s⁻¹ is meant. |
| Ω_CO₂ = 0.665, 0.550, 0.448 mmol/g at 220, 300, 380 °C | `variable[omega]` (the quadratic through the three points, a formula of `T_bed`); `ads.reference_capacity[CarbonDioxide]` = `ads.reference_capacity[Water]` = `omega` | Table 3 | The capacity Ω(T) is temperature-dependent. The scripts use the same Ω for the H₂O sites. |
| θ_CO₂ at the start of hydrogenation: 0.85, 0.79, 0.68 | `reference_values.csv` (not an input) | Table 3 | Output of the paper's purge model, so a code-to-code reference. |
| Analyser filter: τ_rise = 182.9 s, ζ_rise = 0.76 | test post-processing (`AnalyserFilter`) | Fig. 4a; scripts | |
| Analyser filter: τ_fall = 222.4 s, ζ_fall = 0.78 | test post-processing | scripts | **Decision 4.** Fig. 4b gives 229.4 s and 0.80. |

The step scope of each reaction (the paper's per-stage rates):

| Reaction | Adsorption | Purge | Hydrogenation |
|---|---|---|---|
| `CO2 uptake` (Eq. 7) | ✓ | | |
| `CO2-H2O exchange` (Eq. 7) | ✓ | ✓ | |
| `H2O uptake` (Eq. 8) | ✓ | ✓ | |
| `Carbonate desorption` (Eq. 10) | | ✓ | |
| `H2-assisted decomposition` (Eq. 12) | | | ✓ |
| `H2O adsorption` (Eq. 13) | | | ✓ |
| `Sabatier` (Eq. 11) | | | ✓ |

### Decisions on the paper's text and code

1. **k2 and k3: the script values (12, 20), not Table 2 (20, 1.0).** The header of `Purge_Hydrogenation_PE.py` gives k2 = 12 and k3 = 20 as "fitted parameters from adsorption stage". Table 2's values (60, 20, 1) are the starting guess that `Adsorption_PE.py` queues for its search. That search also bounds k3 to 19–20, which Table 2's k3 = 1.0 lies outside. Sect. 3.1.2 expects k3 "considerably lower than k1", which both sets satisfy. The choice hardly matters:
   - In the adsorption case, the outlet NRMSE is 0.0273 with the script values and 0.0270 with Table 2.
   - In the purge-hydrogenation cases, the two constants act only on H₂O, and there is none in the purge.
2. **The purge rate: the script's Temkin form**, k4 exp(−(E4/RT)(1 − αθ)) θ, not Eq. 10 as printed, k4 exp(−E4/RT) exp(1 − αθ) θ. The script comments that it changed the printed form. Table 2 is the fit of the script's form. The printed form with Table 2's constants hardly desorbs: θ falls only to 0.93–0.99 over 900 s, against 0.68–0.85 in Table 3 ([Attribution](#6-attribution)).
3. **k5 = 43.96 × 10³ (Table 2), not 58.5 × 10³ (Sect. 4.3).** The fit searched 42–58 × 10³. The value in Sect. 4.3 lies outside that range and is close to the starting guess, 58 × 10³. With 58.5 × 10³, the CH₄ yield error rises from 10.7 % to 26.8 % at 220 °C.
4. **Lag on the falling side: the scripts' 222.4 s and 0.78**, which produced the fitted constants, not Fig. 4b's 229.4 s and 0.80. With Fig. 4b's values, the CH₄ NRMSE changes by less than 0.007.
5. **The adsorption data are filtered as the script does.** The file is called "delagged". All the same, `Adsorption_PE.py` passes the model through the analyser filter before it compares the model with these data. The test does the same. Without the filter, the model's breakthrough is complete in about 50 s, against a measured half-height time of 306 s (NRMSE 0.40). The "delagging" seems to have removed a transport delay only.
6. **Per-stage start states, and the chained cycle as well.** See [Start states and chaining](#start-states-and-chaining).
7. **Hydrogenation 1800 s** (see the provenance table).
8. **K_eq from the scripts** (not printed).
9. **The purge's exchange term conserves.** In the purge script, the CO₂/H₂O exchange produces gas H₂O and removes adsorbed H₂O, but it adds no adsorbed CO₂ and removes no gas CO₂. The deck uses the conserving exchange of the adsorption stage in the purge as well. In the per-stage purge, the term is exactly zero (there is no H₂O), so the choice changes nothing there.

### Start states and chaining

The paper fits each stage on its own. The scripts do not chain the stages:

- The adsorption starts with θ_H₂O = 0.5.
- The purge starts with θ_CO₂ = 1 and 12.2 % CO₂ in the bed gas.
- The hydrogenation starts from the purge-end θ_CO₂, which is constrained to a window for each temperature.

A deck cannot start a reaction-only loading at a set value: a loading starts in equilibrium with the initial gas, which for an inert isotherm is zero. The test therefore makes a short probe run of the same deck, sets the loadings (θ Ω) and the gas in its final state, and starts the real run from that state (`RunOptions::initial_state`). `Hydrogenation` runs the purge and the hydrogenation as two chained steps from the script's purge start. The purge coverage stays uniform (its only CO₂ rate depends on θ alone), so this is the script's sequence.

`ChainedCycle` runs the full cycle from a clean bed. It reaches its periodic state in five cycles. At every temperature, the adsorption saturates the bed (θ_CO₂ = 1.000 at the end), and θ_H₂O is below 10⁻⁴ at the start of hydrogenation. The chained cycle thus repeats the per-stage start states. Its hydrogenation outlet agrees with `Hydrogenation` to 10⁻⁴ in NRMSE at every temperature. The shipped deck is the chained cycle at 380 °C.

## 3. Model-form audit

| Item | Paper | Deck | Status |
|---|---|---|---|
| Gas balance | Axially dispersed plug flow, constant u, gas in the bed voids only (Eq. 3) | Finite volume, dispersion D_ax = D/ε, zero particle porosity | matches. **Deviation:** the engine closes the overall mole balance, so the velocity changes with the uptake and with the Sabatier mole change. The paper holds u constant and lets the total concentration drift. At 12.2 % CO₂ uptake, this matters only during the first ~50 s of adsorption. |
| Pressure drop, energy | None, isothermal | Kozeny–Carman (negligible over 1 cm), isothermal | matches |
| Uptake, exchange, H₂O (adsorption, purge) | Coverage balances, Eqs. 7, 8 | Reactions with adsorbed species on a solid whose isotherms are all inert (reaction-only loadings), `theta_free` = max(0, 1 − θ_CO₂ − θ_H₂O) | matches (the clip is never active here) |
| Desorption (purge) | Eq. 10 (the script's form) | `Carbonate desorption` | matches the script; decision 2 |
| H₂-assisted decomposition (hydrogenation) | Eq. 12 | `H2-assisted decomposition`: CO₂* → CO₂ with c_H₂ in the rate | matches |
| H₂O on the CaO sites (hydrogenation) | Eq. 13 | `H2O adsorption` | matches |
| Sabatier | Gas phase, Lunde–Kester approach to equilibrium, Eq. 11 | `Sabatier`, gas phase on the DFM's mass, `expression` rate | matches |
| Stage-dependent rates | Each stage has its own rates | Per-step reaction scope ([table above](#kinetics)) | matches |
| Capacity Ω | Measured at each temperature (Table 3) | `omega`(T_bed), the reference capacity of CO₂* and H₂O* | matches |
| CO | Measured in traces, not modelled (Sect. 2.3) | Not modelled | matches |
| Analyser lag | Second-order filter on the outlet (Eq. 16) | Applied in the test to the simulated outlet, explicit Euler on the scripts' grid (0.4 s adsorption, 0.36 s hydrogenation), with the scripts' rising/falling switch | matches |
| Inlet boundary | Eq. 5 (Danckwerts) is printed. The scripts fix the concentration at the inlet node and drop the dispersion to its left | Danckwerts | **deviation** (the scripts); effect within the grid attribution below |
| Grid | 5 nodes, backward Euler, upwind (Eq. 14; Table 1) | 20 cells, adaptive BDF, the engine's default scheme | grid-converged: 20 and 40 cells agree to 10⁻⁴ ([Attribution](#6-attribution)) |

## 4. Data

Measured outlet mole fractions from the authors' Zenodo repository (CC BY 4.0).
They are transcribed without changing any point. The per-file provenance is in
[`core/data/dolat_2025/README.md`](../../../data/dolat_2025/README.md).

- **Adsorption, 380 °C:** CO₂, delagged by the authors (193 points, 0–1094 s).
- **Hydrogenation, 220 / 300 / 380 °C:** CH₄, CO₂ and H₂O, raw analyser signal (283–340 points each, 0–1692 to 0–1932 s, t = 0 at the H₂ switch). The comparisons use the points up to 1800 s.
- **Not available:** purge data, adsorption at 220 and 300 °C, and the CO trace.

The paper prints no tabulated values of the outlet curves. Its printed scalars are:
- the measured capacities Ω and the start-of-hydrogenation coverages θ (Table 3);
- the CO amounts (Sect. 2.3): 21.3 and 10.5 μmol/g in adsorption at 380 and 300 °C, and 15.0 and 1.5 μmol/g in hydrogenation. CO is not modelled.

The CH₄ yields of Fig. 10 are a bar chart without printed numbers. The test
integrates the yield (Eq. 2) from the CH₄ data instead: the molar flow,
202 mL/min at 293 K and 1 atm, times ∫ y_CH₄ dt over 0–1800 s, per gram of DFM.

## 5. Metrics and errors

Curve errors are RMSE at the measured points, after the analyser filter. The
adsorption RMSE is normalised by the feed fraction, 0.122. The hydrogenation
RMSE is normalised by the measured peak of each species. Bounds are the
measured errors rounded up (regression bounds).

| Case | Metric | Model | Reference | Error | Bound |
|---|---|---|---|---|---|
| Adsorption 380 °C | outlet CO₂ NRMSE | | data | 0.0273 | 0.03 |
| Adsorption 380 °C | time at y = 0.061 | 321.8 s | 306.2 s | 5.1 % | 5.5 % |
| Hydrogenation 220 °C | θ_CO₂ at the start, vs Table 3 | 0.8369 | 0.85 | 0.013 | 0.015 |
| Hydrogenation 300 °C | θ_CO₂ at the start, vs Table 3 | 0.7268 | 0.79 | 0.063 | 0.07 |
| Hydrogenation 380 °C | θ_CO₂ at the start, vs Table 3 | 0.6034 | 0.68 | 0.077 | 0.085 |
| Hydrogenation, all | θ_CO₂ at the start, vs the script's purge equation (RK4) | | | ≤ 2 × 10⁻⁶ | 10⁻⁵ |
| Hydrogenation 220 °C | CH₄ / H₂O / CO₂ NRMSE | | data | 0.110 / 0.177 / 5.01 | 0.12 / 0.19 / 5.2 |
| Hydrogenation 300 °C | CH₄ / H₂O / CO₂ NRMSE | | data | 0.088 / 0.178 / 2.28 | 0.095 / 0.19 / 2.4 |
| Hydrogenation 380 °C | CH₄ / H₂O / CO₂ NRMSE | | data | 0.094 / 0.107 / 0.415 | 0.10 / 0.12 / 0.45 |
| Hydrogenation 220 °C | CH₄ yield 0–1800 s | 0.239 mmol/g | 0.216 mmol/g | 10.7 % | 12 % |
| Hydrogenation 300 °C | CH₄ yield 0–1800 s | 0.331 mmol/g | 0.301 mmol/g | 9.8 % | 11 % |
| Hydrogenation 380 °C | CH₄ yield 0–1800 s | 0.274 mmol/g | 0.301 mmol/g | 8.9 % | 10 % |

What the numbers say:

- **CH₄ and H₂O follow the data** to 9–11 % and 11–18 % of the peak, and the CH₄ yield is within 11 % at every temperature. This is the paper's own fit quality. The model is the paper's model, and the engine reproduces it (next item).
- **Code-to-code.** The purge coverage matches an independent integration of the script's purge equation to 2 × 10⁻⁶. For the hydrogenation outlet, an independent re-implementation of the paper's discretisation was run with the Table 2 constants (5 nodes, backward Euler with the neighbours at the old time level, upwind, Dirichlet inlet, the scripts' filter). This was our own code, not the authors' scripts. The engine agrees with it to the following NRMSE (over the re-implementation's peak):

  | Temperature | CH₄ | H₂O | CO₂ |
  |---|---|---|---|
  | 220 °C | 0.019 | 0.033 | 0.06 |
  | 300 °C | 0.021 | 0.048 | 0.16 |
  | 380 °C | 0.020 | 0.045 | 0.44 |

  The CO₂ signal is the smallest (peak 0.1–0.8 %), and its relative difference grows with temperature. The paper's grid does not explain it (the engine on 4 cells with upwind changes the 380 °C CO₂ NRMSE against the data by only 0.02). The remaining differences in form are the engine's variable velocity and Danckwerts inlet, against the paper's constant u and its Dirichlet inlet node. They were not isolated further.
- **The paper's Table 3 coverages do not follow from its Table 2 constants.** With Table 2's k4, E4 and α, the script's purge gives θ = 0.837, 0.727 and 0.603 at 220, 300 and 380 °C. The engine and the independent RK4 integration agree on these values. Table 3 prints 0.85, 0.79 and 0.68. The difference, 0.013–0.077, is inside the paper: Table 3 is not the output of the published constants. It is recorded, not hidden: the bounds are the measured differences.
- **CO₂ in hydrogenation at 220 and 300 °C is 4–9 times too high** (model peak 0.84 % and 0.38 % after the filter, against 0.09 % and 0.08 % measured). The independent re-implementation of the paper's model with Table 2's constants gives the same excess (peaks 0.78 % and 0.31 %). Thus the published constants release CO₂ by H₂-assisted decomposition faster than Sabatier converts it at low temperature. The paper notes that the CO₂ signal is near the detection limit, and its fit gives CO₂ a weight of only 0.2 at 220 °C. At 380 °C, the CO₂ peak is right (0.19 % against 0.19 %), and the NRMSE of 0.42 comes from its timing.

## 6. Attribution

One factor at a time (`DISABLED_Attribution`), against the hydrogenation errors
at 220 and 380 °C. Values are NRMSE of CH₄ and CO₂ and the CH₄ yield error.

| Variant | 220 °C θ | 220 °C CH₄ / CO₂ / yield | 380 °C θ | 380 °C CH₄ / CO₂ / yield |
|---|---|---|---|---|
| baseline (20 cells) | 0.837 | 0.110 / 5.01 / 10.7 % | 0.603 | 0.094 / 0.415 / 8.9 % |
| paper grid: 5 nodes (4 cells), upwind | 0.837 | 0.123 / 4.90 / 14.3 % | 0.603 | 0.095 / 0.397 / 8.1 % |
| fine grid: 40 cells | 0.837 | 0.110 / 5.01 / 10.7 % | 0.603 | 0.094 / 0.415 / 8.9 % |
| falling filter of Fig. 4b (229.4 s, 0.80) | 0.837 | 0.117 / 5.07 / 13.6 % | 0.603 | 0.087 / 0.422 / 5.6 % |
| no analyser filter | 0.837 | 0.428 / 6.03 / 0.3 % | 0.603 | 0.689 / 0.367 / 20.3 % |
| purge rate as printed (Eq. 10) | 0.993 | 0.152 / 5.86 / 23.8 % | 0.926 | 0.227 / 0.738 / 25.0 % |
| k5 of Sect. 4.3 (58.5 × 10³) | 0.837 | 0.160 / 4.59 / 26.8 % | 0.603 | 0.097 / 0.381 / 7.0 % |
| dispersion D_ax = D (not D/ε) | 0.837 | 0.102 / 5.09 / 8.3 % | 0.603 | 0.093 / 0.426 / 9.4 % |

The adsorption case is insensitive to the grid. With 4, 20 and 40 cells, the NRMSE is 0.0273 and the half-height time 321.8 s.

Conclusions:

- **The analyser filter dominates the shape of every curve.** Without it, the CH₄ NRMSE is four to seven times larger. The yield changes less, because the filter redistributes the curve in time but keeps most of its area.
- **The paper's two printed alternatives make the fit worse.** These are Eq. 10 as printed and k5 from Sect. 4.3. This supports the decisions to use the script's form and Table 2's k5.
- **The grid, the dispersion convention and the falling-side filter constants are second order.** Each moves the CH₄ NRMSE by ≤ 0.013 and the yield error by ≤ 3.6 percentage points.
- **The CO₂ excess at low temperature is in the published constants.** No variant removes it.

## Numerics

- **Run time.** A purge-hydrogenation run (2700 s of process time) takes about 70 s on 20 cells, and one chained cycle about 50 s.
- **Run health.** No case gives a run-health warning. The test asserts it for every run.
