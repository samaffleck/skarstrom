# Vysyaraju et al. (2024) — He/N₂ PSA on binderless Zeolite 5A

## Citation

> Vysyaraju, R., Sawada, J.A., Estupiñan Perez, L., Rajendran, A. *Simulation and
> experimental demonstration of helium purification from He/N₂ mixtures by
> pressure swing adsorption.* Chemical Engineering Journal 499 (2024) 155929.
> DOI: [10.1016/j.cej.2024.155929](https://doi.org/10.1016/j.cej.2024.155929)

The folder name `vysyarajua_2024` has a stray `a`. It is kept, because the
validation summary, the generated pages and the docs anchors
(`validation.md#vysyarajua-2024`) use it.

## Protocol status (2026-12-18)

| Step | Status |
|---|---|
| 1. Source | **Open.** The paper and its SI were not available to this review. Crossref lists the article under CC BY-NC-ND 4.0, but the publisher and repository pages could not be fetched. No value below was checked against the text in this review. |
| 2. Provenance audit | **Open** for the paper values (they need the text). Done for the deck's own choices: the table below marks each value as "paper (not re-checked)", "derived" or "assumption". |
| 3. Model-form audit | **Open** (needs the text). The deck's forms are listed below, so the audit can be done line by line when the text is available. |
| 4. Data | **Open.** Figs. 4 and 5 are not digitised; `core/data/` has no folder for this paper. |
| 5. Metrics | Done with the data in hand: purity and recovery of Table 3 Exp. 1, the DCB loadings and the peak temperature. Productivity is transcribed but not compared (its volume basis needs the text). |
| 6. Attribution | Done for the recovery (below). |
| 7. Report | Done: tolerances reset, summary and pages regenerated. |

### What the paper and its SI are needed for

1. The provenance of each deck value in the table below (Tables 1-3, Sect. 3-4).
2. The **ADS feed flow of Exp. 1** (and the PRES feed rule). This value sets the
   recovery (see [Attribution](#attribution)); the deck's 0.005 m/s has no source.
3. The 3-bed schedule: which step of which bed is connected to which, and the
   step times other than t_ADS.
4. The paper's model form: rate model (LDF or pore diffusion) and its
   coefficient, dispersion and heat-transfer closures, wall model, pressure-drop
   law, He adsorption, and the heat-of-adsorption form of the energy balance.
5. The volume basis of the productivity (one bed or all three; bed or adsorbent).
6. The paper's own value for the 11.2 bar DCB loading, if it prints one.
7. Figs. 4 and 5 (the breakthrough curves and the temperature traces) to digitise,
   and the SI for any tabulated measured data.

## Files

| File | Purpose |
|------|---------|
| `vysyarajua_2024.cpp` | GoogleTest cases |
| `reference_values.csv` | Published numbers that the tests compare with |

## Reproduced cases

### Dynamic column breakthrough (Section 4.2): the N₂ isotherm and the energy balance

| Test (`Vysyaraju2024Test.*`) | Condition | N₂ loading (model / reference) | Peak T (model / paper) |
|------------------------------|-----------|----------------------------|------------------------|
| `DCB_Ambient_N2`      | 100 % N₂, 0.95 bar, 295 K (Fig. 4)  | 0.538 / 0.56 mol/kg (paper) | 304.22 / 304 K |
| `DCB_HighPressure_N2` | 100 % N₂, 11.2 bar, 298 K (Fig. 5b) | 2.126 / 2.167 mol/kg (DSL of Table 2, **derived**) | — |

The 11.2 bar reference is the DSL of Table 2 at 11.2 bar and 298 K, not a
printed number: the paper states only that the measured loading was within 5 %
of the DSL value. Replace it with the paper's own number if the text prints one
(open item 6).

### 5-step PSA cycle (Section 3.2): Table 3, Exp. 1

`PSA_Exp1`: 10 % He, t_ADS 15 s, P_H 15.1 bar. Steps PRES → ADS (He product at
the top) → PED → BLO → PER. PED and PER are connected top to top
(`MakeMutualConnection`): the PED valve discharges against the logged PER
pressure, and PER (a set-flow stream) takes in the gas that PED released.

| Metric | Model (cycle 60) | Experiment | Paper model |
|--------|------------------|------------|-------------|
| He purity   | 99.9535 % | 98.0 % | 99.9 % |
| He recovery | 63.142 %  | 30.6 % | 31.3 % |

Recovery is computed by conservation, 1 − (blow-down He)/(fed He). At CSS it
equals product He / fed He (the Python KPI gives the same 63.14 %).

## Provenance

"Paper (not re-checked)": the value is attributed to the paper by the earlier
deck author; this review could not check it (open item 1). **Bold**: a value
with no source in the paper, or a known deviation.

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 0.305 m | `layer[1].length` | Table 1, paper (not re-checked) | |
| 0.034 m | `bed.diameter` | Table 1 inner radius 0.017 m, paper (not re-checked) | derived: 2 × 0.017 |
| 0.002 m | `wall.thickness` | Table 1 outer radius 0.019 m, paper (not re-checked) | derived: 0.019 − 0.017 |
| 0.35 | `layer[1].bed_void_fraction` | Table 1, paper (not re-checked) | |
| 0.33 | `adsorbent[1].particle_void_fraction` | Table 1, paper (not re-checked) | |
| 2.06 mm | `layer[1].particle_diameter` | Table 1 r_p 1.03 mm, paper (not re-checked) | derived: 2 × 1.03 |
| 1183.6 kg/m³ | `adsorbent[1].solid_density` | Table 1 particle density, paper (not re-checked) | the engine takes the particle density here; bulk = 1183.6 × (1 − 0.35) |
| 960 J/(kg K) | `adsorbent[1].heat_capacity` | Table 1, paper (not re-checked) | |
| **0.15 W/(m K)** | `adsorbent[1].thermal_conductivity` | **assumption** | not in the source per the adsorbent library entry |
| 3.072, 0.646 mol/kg; 1.576e-6, 9.195e-6 m³/mol; 18090, 19360 J/mol | `adsorbent[1].isotherm[Nitrogen].m1,m2,b1,b2,q1,q2` | Table 2 (DSL, concentration form), paper (not re-checked) | |
| He not adsorbed | (no He isotherm) | paper (not re-checked) | the deck carries a He LDF k = 0.5 /s that has no effect without an isotherm |
| 104.98 /s | `adsorbent[1].kinetics[Nitrogen].k` | derived from Table 1 | k = 15 ε_p D_m / (τ r_p²) = 15 × 0.33 × 6.75e-5 / (3 × 1.03e-3²); D_m 6.75e-5 m²/s and τ 3 from Table 1 (not re-checked). The paper's rate form is open (item 4) |
| **18700 J/mol** | `adsorbent[1].heat_of_adsorption[Nitrogen]` | **derived** | isosteric heat of the DSL at the ambient DCB loading, between the two site energies; the paper's form is open |
| 29.1 J/(mol K) | adsorbed-phase heat capacity of N₂ | paper: C_p,a = C_p,g (not re-checked) | 1040 J/(kg K) × 0.028 kg/mol |
| N₂ 29.13, He 20.79 J/(mol K) | gas heat capacity (constant mode) | paper: NIST constants (not re-checked) | 1040 × 0.02801348; 5193 × 0.004002602 |
| 15 W/(m² K) | `layer[1].internal_htc`, `layer[1].external_htc` | Table 1, paper (not re-checked) | |
| 7800 kg/m³, 502 J/(kg K), 16 W/(m K) | `wall.density`, `wall.heat_capacity`, `wall.thermal_conductivity` | paper (not re-checked) | stainless-steel values |
| Ruthven | axial dispersion model | **assumption** | the paper's closure is open |
| 298 K | `bed.ambient_temperature`, feed temperature | paper (not re-checked) | |
| 0.10 He | feed `y[Helium]` | Table 3, Exp. 1 (not re-checked) | |
| 15 s | `step[ADS].time` | Table 3, Exp. 1 (not re-checked) | |
| **30 s each** | `step[PRES|PED|BLO|PER].time` | **not traced** | open item 3 |
| 15.1 bar | ADS top pressure, PRES valve target | Table 3, Exp. 1 (not re-checked) | |
| **7.0 bar** | `endpoint[4].pressure` | **assumption** | PED's first-cycle target only; after cycle 1 the valve uses the logged PER pressure. The equalisation settles at 7.016 bar |
| **1.0 bar** | `endpoint[5].pressure_exponential_end` | **not traced** | BLO ends at 1.06 bar at CSS |
| **0.005 m/s** | `endpoint[2].velocity` | **not traced** | sets the recovery (see Attribution) |
| **0.012** | `endpoint[1].valve.cv` | **assumption** | PRES feed valve; PRES reaches 15.095 bar |
| **0.2** | `endpoint[4].valve.cv` | **assumption** | equalisation valve; PED and PER end at the same 7.016 bar |
| **0.93 × P_H, pure He** | `initial.*` | **assumption** | start only; the CSS does not depend on it (see Determinism) |
| `weno_scaled`, 80 cells | `settings.advection_scheme`, `layer[1].cells` | numerics | grid study below |
| 0.5 s | `settings.max_step` | numerics | |
| 60 | `cycle.number_of_cycles` | numerics | within 0.002 pp of the CSS (cycle 73) |

### Model forms of the deck (for the model-form audit, open)

- Isotherm: dual-site Langmuir in the gas concentration, N₂ only; He not adsorbed.
- Rate: constant lumped LDF, k from the macropore expression above.
- Dispersion: Ruthven correlation. Axial thermal conduction: constant, 0 W/(m K) (`layer[1].heat_dispersion_coefficient`), so none.
- Heat transfer: constant inside (gas-wall) and outside (wall-ambient) coefficients of 15 W/(m² K).
- Pressure drop: Kozeny-Carman (`layer[1].momentum_model` = 0).
- Energy balance: non-isothermal, ISOSTERIC heat-of-adsorption convention. The N₂
  DCB excursion (~9 K) is reproduced only when the full isosteric heat
  (≈ 18.7 kJ/mol) is released; the internal-energy form releases about
  10 kJ/mol here and gives a rise about 4 K lower.
- Gas: constant heat capacities per species (above).

## Determinism

The earlier README said that the PSA cycle is bistable and fails on macOS and
Windows. **Neither is true on the current engine.**

- The platform dependence came from a step-restart defect, fixed in 0.4.0
  (`SolverData::RestartForNewStep`, tests `StepBoundaryRestart.*`). PER replays
  the PED pulse (2.8 mol/s decaying in about 0.1 s). When the previous step ended
  on a longer remainder, PER's first integrator step jumped the pulse, and the run
  restarted its approach to CSS. Which cycle tripped depended on round-off.
- Since then, `PSA_Exp1` passes in the all-tiers CI on Linux (GCC), macOS
  (Apple clang) and Windows (MSVC), for example the main run of 2026-12-18
  (commit 555de0e), with the purity bound of 0.084 pp from the paper model.
- One CSS. Each start below runs with End-of-cycle state, `css.min_cycles` 5
  (Linux, 2026-12-18):

| Start or setting | CSS stop (cycle) | He purity [%] | He recovery [%] |
|---|---|---|---|
| shipped (He at 0.93 P_H) | 73 | 99.9536 | 63.140 |
| He at 1 bar | 71 | 99.9536 | 63.140 |
| feed gas (10 % He) at 1 bar | 62 | 99.9536 | 63.140 |
| N₂ at P_H (a flooded bed) | 80 | 99.9537 | 63.139 |
| `settings.max_log_points_per_step` = 0 | 71 | 99.9536 | 63.140 |
| `settings.reltol` = 1e-7 | 72 | 99.9536 | 63.140 |
| `settings.reltol` = 1e-5 | 86 | 99.9537 | 63.140 |
| `settings.max_step` = 1 s | 71 | 99.9536 | 63.140 |

The deck runs a fixed 60 cycles (cap 60, `css.min_cycles` 60). At cycle 60 the
purity is 99.9535 % and the recovery 63.142 %: 0.002 pp from the CSS. The
slow-tier test `CSSStartIndependence.EveryStartReachesTheSameCss` also finds one CSS for this deck
(`docs/cyclic-steady-state.md`).

## Attribution

**Recovery: 63.1 % against 30.6 % (experiment) and 31.3 % (paper model).**

The earlier README attributed the factor of two to the bed count (one bed
against three). That is not the cause. The engine represents a multi-bed cycle
with one bed and connections; at CSS this is the symmetric multi-bed cycle. The
equalisation conserves moles at CSS: PED releases 0.0380 mol per cycle and PER
takes in 0.0380 mol, and the two beds end at the same 7.016 bar. Moles per
cycle at cycle 60:

| Stream | Total [mol] | He [mol] |
|---|---|---|
| PRES feed (bottom, in) | 0.1671 | 0.0167 |
| ADS feed (bottom, in) | 0.0415 | 0.0041 |
| ADS product (top, out) | 0.0132 | 0.0132 |
| PED → PER (top) | 0.0380 | 0.0379 |
| BLO waste (bottom, out) | 0.1954 | 0.0077 |

One-factor runs (60 cycles, all else as the deck):

| Factor | Value (deck) | He purity [%] | He recovery [%] | Δ recovery [pp] |
|---|---|---|---|---|
| deck | | 99.9535 | 63.14 | — |
| ADS feed velocity | 0.002 m/s (0.005) | 99.9999 | 28.78 | −34.4 |
| ADS feed velocity | 0.0025 m/s | 99.9996 | 35.21 | −27.9 |
| ADS feed velocity | 0.003 m/s | 99.9989 | 41.31 | −21.8 |
| ADS feed velocity | 0.004 m/s | 99.9922 | 52.70 | −10.4 |
| ADS feed velocity | 0.0045 m/s | 99.9806 | 58.03 | −5.1 |
| ADS feed velocity | 0.0055 m/s | 99.8921 | 68.04 | +4.9 |
| ADS feed velocity | 0.006 m/s | 99.7581 | 72.73 | +9.6 |
| ADS feed velocity | 0.007 m/s | 98.9109 | 81.51 | +18.4 |
| ADS feed velocity | 0.01 m/s | 68.5989 | 96.34 | +33.2 |
| PRES valve C_v | 0.006 (0.012) | 99.9556 | 62.81 | −0.3 |
| PRES valve C_v | 0.024 | 99.9525 | 63.30 | +0.2 |
| equalisation valve C_v | 0.02 (0.2) | 99.9992 | 63.32 | +0.2 |
| equalisation valve C_v | 0.05 | 99.9971 | 63.29 | +0.1 |
| BLO end pressure | 1.5 bar (1.0) | 99.7266 | 69.65 | +6.5 |
| N₂ LDF k | 10.5 /s (105) | 97.5314 | 62.94 | −0.2 |
| N₂ LDF k | 1.05 /s | 91.5949 | 64.07 | +0.9 |
| heat of adsorption N₂ | 9.35 kJ/mol (18.7) | 99.9943 | 55.17 | −8.0 |
| heat of adsorption N₂ | 28.05 kJ/mol | 99.7096 | 71.17 | +8.0 |
| energy balance | isothermal (non-isothermal) | 99.9996 | 47.09 | −16.1 |
| inside and outside HTC | 150 W/(m² K) (15) | 99.9720 | 57.87 | −5.3 |
| bed voidage | 0.40 (0.35) | 99.7512 | 68.75 | +5.6 |
| advection scheme | upwind (WENO) | 99.8388 | 62.99 | −0.2 |

Conclusions:

1. **The ADS feed velocity sets the recovery.** The recovery is almost linear in
   it (about +12 pp per 0.001 m/s). The model gives 31.3 % at about 0.0022 m/s.
   The deck's 0.005 m/s has no source in the paper. It sits where the model's
   purity is 99.9 %, so the purity match with the paper model (0.05 pp) is a
   consequence of that choice, not an independent check.
2. **The model's purity-recovery curve lies above the paper's.** At the paper's
   recovery (31 %) the model gives 99.9999 % purity; the paper's model gives
   99.9 %, the experiment 98.0 %. No single model factor tried here closes the
   gap: the energy balance and the heat of adsorption move the recovery by up
   to 16 pp at a fixed feed, the valves and the grid by less than 0.3 pp.
3. A firm attribution needs the paper's Exp. 1 feed flow and model form (open
   items 2 and 4).

**Purity: 99.95 % against 98.0 % (experiment).** The paper's own model is 1.9 pp
above its experiment, as this deck is. The cause is not attributed (it needs the
paper's discussion of Exp. 1).

## Tolerances

Reset 2026-12-18 from the measured errors (Linux, GCC, WENO on 80 cells):

| Case | Quantity | Reference | Model | Error | Bound before → after |
|---|---|---|---|---|---|
| DCB_Ambient_N2 | N₂ loading (rel.) | 0.56 | 0.5380 | 0.0392 | 0.049 → 0.044 (×1.1) |
| DCB_Ambient_N2 | peak bed temperature [K] | 304.0 | 304.22 | 0.2225 | 0.56 → 0.25 (×1.1) |
| DCB_HighPressure_N2 | N₂ loading (rel.) | 2.167 | 2.1260 | 0.0189 | 0.029 → 0.021 (×1.1) |
| PSA_Exp1 | He purity vs experiment [pp] | 98.0 | 99.9535 | 1.9535 | 2.4 → 1.98 (+0.02 pp) |
| PSA_Exp1 | He purity vs paper model [pp] | 99.9 | 99.9535 | 0.0535 | 0.084 → 0.074 (+0.02 pp) |
| PSA_Exp1 | He recovery vs experiment [pp] | 30.6 | 63.142 | 32.542 | 36 → 33.1 (+0.5 pp) |
| PSA_Exp1 | He recovery vs paper model [pp] | 31.3 | 63.142 | 31.842 | 35 → 32.4 (+0.5 pp) |

The DCB bounds are the error × 1.1, rounded up. The PSA bounds add a fixed
margin, because a relative margin on a 32 pp error is 3 pp. The PSA margin
covers the drift from cycle 60 to the CSS (0.002 pp) and the spread between
platforms.

## Validation

The tests compare the simulation with the paper using the helpers in
`../../fixtures/validation_metrics.h`; the published numbers are in
[`reference_values.csv`](reference_values.csv), each with its table, figure or
page. Results of the last run:
[validation page](../../../../docs/validation.md#vysyarajua-2024)
(generated from `../validation_summary.json`).

## History

### Gas heat capacity as in the paper (2026-11)

The deck uses the constant gas heat capacity mode with the paper's NIST values
per mole (N₂ 29.13, He 20.79 J/(mol K); before: the default ideal-gas C_p0(T),
within 0.1 % of these at 298 K). Every metric moved by less than 0.001 in its
unit. All papers' settings: [../README.md](../README.md#gas-heat-capacity-per-paper).

### Grid and advection scheme (2026-11-04)

The PSA deck ran first-order upwind advection on 30 cells. A grid study (10-160
cells, Richardson extrapolation; [Numerics](../../../../docs/numerics.md#advection-schemes))
found the He purity converged by 40 WENO cells. The deck now runs WENO, the
engine's default then (`weno_scaled` since 0.28), on 80 cells; the DCB cases keep 30 cells. Upwind on 30 cells
gave a purity of 99.36 % and a recovery of 63.06 %.

### Mole-conserving equalisation (2026-11)

Until November 2026 the connection replayed the magnitude of PED's flow. The
backflow through the PED valve then reached PER as more inflow: PER took in
29 % more gas than PED released, and the conservation recovery read 17 %. The
replay now keeps the sign of the donor flow.
