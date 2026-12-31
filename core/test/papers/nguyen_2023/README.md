# Nguyen et al. (2023) — CO₂/N₂ VSA cycles on CALF-20

## Citation

> T.T.T. Nguyen, G.K.H. Shimizu, A. Rajendran, CO₂/N₂ separation by vacuum
> swing adsorption using a metal-organic framework, CALF-20: Multi-objective
> optimization and experimental validation, *Chemical Engineering Journal* 452
> (2023) 139550.
> DOI: [10.1016/j.cej.2022.139550](https://doi.org/10.1016/j.cej.2022.139550)

## Sources read (protocol step 1)

| Source | Status | Used for |
|---|---|---|
| Supporting Information (Elsevier `mmc1.pdf`, open on the publisher's supplementary-material host) | **read in full** (2026-12) | Table S1 (isotherms), Table S2 (model equations), Figs. S1–S9 (CSS histories), Fig. S11 |
| Main text | **not read.** Open access as the submitted version on ChemRxiv (doi:[10.26434/chemrxiv-2022-c7hp1](https://doi.org/10.26434/chemrxiv-2022-c7hp1), CC BY-NC-ND), but not reachable from the validation environment | Table 1 (column and transport parameters), Table 2 (operating conditions and KPIs), Sect. 2 (rig, LPP arrangement), the indicator definitions |

Every value that only the main text prints is marked **"existing value, not
re-checked"** below. A second pass with the main text closes them (see
[Open items](#open-items)). Keep the PDFs in the git-ignored `assets/`.

## Files

| File | Purpose |
|------|---------|
| `nguyen_2023.cpp` | GoogleTest cases + `RunNguyen2023Experiment` / `RunNguyen2023LPP` helpers |
| `nguyen_2023.h`   | `Nguyen2023Test` fixture + `SetUpNguyen2023(particle_void_fraction)` |
| `reference_values.csv` | Table 2 KPIs (experiment and the paper's model) |
| [`../../../data/nguyen_2023/`](../../../data/nguyen_2023/README.md) | measured column pressure over the CSS cycle, digitised from SI Figs. S1–S9 (c) |

## Reproduced cases

Ten experiments from the paper. Experiments I–V use the basic four-step cycle
(`RunNguyen2023Experiment`); VI–X add light-product pressurisation
(`RunNguyen2023LPP`). Each maps to a saved example `Nguyen2023_Exp_<n>`.

| Test (`Nguyen2023Test.*`) | Cycle | feed_time [s] | feed vel [m/s] | bd P [bar] | evac P [bar] |
|---------------------------|-------|---------------|----------------|------------|--------------|
| `ExperimentI`    | 4-step     | 176 | 0.093 | 0.119 | 0.031 |
| `ExperimentII`   | 4-step     | 174 | 0.065 | 0.148 | 0.031 |
| `ExperimentIII`  | 4-step     | 174 | 0.058 | 0.189 | 0.031 |
| `ExperimentIV`   | 4-step     | 174 | 0.055 | 0.233 | 0.031 |
| `ExperimentV`    | 4-step     | 174 | 0.046 | 0.263 | 0.031 |
| `ExperimentVI`   | 4-step LPP | 193 | 0.041 | 0.063 | 0.031 |
| `ExperimentVII`  | 4-step LPP | 157 | 0.024 | 0.046 | 0.031 |
| `ExperimentVIII` | 4-step LPP | 162 | 0.023 | 0.060 | 0.034 |
| `ExperimentIX`   | 4-step LPP | 156 | 0.021 | 0.066 | 0.031 |
| `ExperimentX`    | 4-step LPP | 156 | 0.022 | 0.080 | 0.031 |

The feed velocity is the interstitial velocity of Table 2 (existing value, not
re-checked). The authoritative parameters are in the `TEST_F` bodies of
`nguyen_2023.cpp`.

## Key parameters

Adsorbent CALF-20 (structured), competitive DSL (SI Table S1), macropore LDF,
gas held in the bed voids only (ε = 0.4), 36.0 g in a 0.021 m column, feed
15 % CO₂ in N₂ as a molar flow, 293 K (assumed). Every value with its source is
in the provenance table below.

## Provenance (protocol step 2)

"Existing value, not re-checked": the value is in the deck since before this
audit, its source is the main text, and the main text was not read here.

| Deck value | Parameter / where | Source | Note |
|---|---|---|---|
| CO₂ DSL: q_sb 2.687, q_sd 4.597 mol/kg; b₀ 5.742e-7, d₀ 3.684e-9 m³/mol; ΔU_b −35.18, ΔU_d −35.03 kJ/mol | `adsorbent[1].isotherm[CarbonDioxide].*` (m1, m2, b1, b2, q1, q2) | **SI Table S1** (checked) | the deck stores q = −ΔU |
| N₂: q_sb 2.687, q_sd 4.597 mol/kg; b₀ = d₀ = 7.466e-7 m³/mol; ΔU −17.91 kJ/mol | `adsorbent[1].isotherm[Nitrogen].*` | **SI Table S1** (checked) | equal energy scheme (EES): both sites share b₀ and ΔU |
| Isotherm temperature law b = b₀ exp(−ΔU/RT) | extended DSL, concentration form | **SI Table S2** (checked) | |
| Gas held in the bed voids only (ε_t = ε = 0.4) | `adsorbent[1].particle_void_fraction` = 0 | **SI Table S2** (mass balances: (RT/P)(1−ε)/ε ∂q/∂t) | **changed 2026-12** from 0.35 (ε_t = 0.61); see the model-form audit |
| LDF k = 15 ε_p D_p / r_p² · c/q*, D_p = D_m/τ | `kinetics[C]` = `macropore_capacity`, τ = 3, ε_p = 0.35 | form: **SI Table S2** (checked); τ, ε_p, D_m: Table 1 | τ = 3 and ε_p = 0.35: existing values, not re-checked |
| Particle diameter 1 mm (r_p = 0.5 mm) | `layer[1].particle_diameter` | Sect. 2 | existing value, not re-checked |
| Adsorbent mass 36.0 g, particle density 570 kg/m³ | `adsorbent[1].solid_density` = 570; length | Table 1 | existing values, not re-checked. The same numbers are in SI Table A.1 of Nguyen et al. (2025) (same rig, `../nguyen_2024/`) |
| Bed voidage 0.4 | `layer[1].bed_void_fraction` | Table 1 | existing value, not re-checked |
| Column length 0.3039 m (derived) | `layer[1].length` | derived: L = m / (ρ_p (1 − ε) A) = 0.036 / (570 · 0.6 · π/4 · 0.021²) = 0.3039 m | the column is 0.267 m (Table 1, existing value; Nguyen 2025 SI Table A.1: 0.267 m). 36.0 g in 0.267 m needs ε = 0.317. The deck keeps the inventory |
| Column inner/outer diameter 0.021 / 0.025 m | `bed.diameter`, `wall.thickness` 2 mm | Table 1 | existing values, not re-checked (same in Nguyen 2025 SI Table A.1) |
| Adsorbent C_p 1350 J/(kg K), k 0.63 W/(m K) | `adsorbent[1].heat_capacity`, `.thermal_conductivity` | Table 1 | existing values, not re-checked. k_ads is not in the SI Table S2 balances (it acts only through the engine's heat dispersion option, which is constant here) |
| Gas C_p N₂ 1040, CO₂ 841 J/(kg K), constant; adsorbed C_p = gas C_p | `fluid.gas_heat_capacity[C]` 29.13 / 37.01 J/(mol K), `fluid.adsorbed_heat_capacity_mode` = gas_phase | Table 1 | existing values, not re-checked |
| Heat of adsorption CO₂ 38, N₂ 15 kJ/mol | `adsorbent[1].heat_of_adsorption[C]`, isosteric convention | Table 1 | existing values, not re-checked. ΔH = ΔU − RT from SI Table S1 at 293 K gives 37.6 and 20.3 kJ/mol |
| K_z 0.4 W/(m K) | `layer[1]` heat dispersion (constant) | Table 1 | existing value, not re-checked |
| h_in 8, h_out 10 W/(m² K) | `layer[1]` internal / external heat transfer | Table 1 | existing values, not re-checked |
| Wall ρ 7800 kg/m³, C_p 502 J/(kg K), k 10 W/(m K) | `wall.*` | Table 1 | existing values, not re-checked |
| Axial dispersion: Ruthven, per component | `layer[1]` dispersion | the paper uses a constant D_L (SI Table S2); its value is in Table 1 | **not matched**: open item |
| Feed: 15 % CO₂ in N₂, 1 bar | feed streams | Sect. 2 / Table 2 | existing value, not re-checked |
| **Feed as a molar flow**: n = P v ε A / (R T) at 1 bar and 293 K | `endpoint[N].molar_flow` of the feed inlets | v: Table 2 (existing value); metered flow: **SI Figs. S1–S9 (d)** | **changed 2026-12** from a velocity boundary; see "LPP over-recovery" |
| **Vents with a check valve** (LPP cycles) | `endpoint[2].valve.check_valve`, `endpoint[5].valve.check_valve` = true | **SI Figs. S7–S9 (c)** (the column pressure falls in the LPP donor step) | **changed 2026-12**; vent valve Cv 10, x_T 0.53: deck choices (the rig's back-pressure arrangement is in the main text) |
| Temperature 293 K (feed, ambient, initial bed and wall) | `endpoint[N].temperature`, `bed.ambient_temperature`, `initial.*` | **assumption** | the SI prints none; the thermocouples of SI Figs. S1–S9 (a, b) read near 20 °C between cycles. Nguyen 2025 (same rig) prints 22 °C. Attribution run (5): ≤ 0.2 pp purity, ≤ 1.0 pp recovery |
| Step times; blowdown t = ln(P_H/P_I) / 0.153 s (4-step); LPP cycle 50 / feed − 50 / 60 / 40 / 50 s | `step[N].time` | Table 1 (α_BD = 0.153 s⁻¹) and Table 2 | existing values, not re-checked. **SI Figs. S1–S9 (c) disagree** (see "Pressure history") |
| Blowdown and evacuation profiles: exponential to P_I and P_L, factor 100 | `endpoint[N].pressure_exponential_*` | deck choice | the paper fits α_BD and α_EVAC (Table 1); its form is not in the SI. Attribution run (3) |
| Grid: 80 cells, `weno_scaled`; feed-loaded start | `layer[1].cells`, settings | deck choices | README "Grid and advection scheme" below |

## Model-form audit (protocol step 3)

SI Table S2 against the deck, line by line.

| Item | Paper (SI Table S2) | Deck | Verdict |
|---|---|---|---|
| Isotherm | DSL; N₂ by the equal energy scheme (Table S1). Table S2 prints the single-component form | extended (competitive) DSL, `extended_dual_site_langmuir_c` | kept. The EES of Table S1 only has a meaning in the competitive form (for one component it is a single Langmuir site). The main text's statement on the competition (Sect. 2) is not re-checked |
| Gas holdup | gas in the bed voids only: (RT/P)(1−ε)/ε ∂q/∂t | was ε_t = ε_b + (1−ε_b) ε_p = 0.61 | **changed**: `particle_void_fraction` = 0, macropore ε_p = 0.35 kept in the rate (docs/model-conventions.md "Total voidage") |
| Rate | LDF, k = 15 ε_p D_p/r_p² · c/q*, D_p = D_m/τ | `macropore_capacity`: K = ε_p + ρ_s q*/c | match, with ε_p added (the D_m value is in Table 1: open item). **Changed 2026-12-30**: the deck had the macropore term without c/q* (K = 1), and this row said that the forms matched |
| Axial dispersion | constant D_L (Table 1) | Ruthven per component (0.7 D_m,i + v r_p) | **not matched**: the D_L value is in Table 1. Open item |
| Axial heat conduction | K_z/ε ∂²T/∂z², constant | constant 0.4 W/(m K) | match (value: Table 1) |
| Energy balance | [(1−ε)/ε (ρ_s C_ps + C_pa Σq)] ∂T/∂t … − (1−ε)/ε C_pa T Σ∂q/∂t + (1−ε)/ε Σ(−ΔH)∂q/∂t | isosteric heat, C_pa = C_pg (gas_phase mode) | match: with C_pa = C_pg the paper's form equals the engine's isosteric convention (docs/model-conventions.md "Heat of adsorption sign") |
| Wall | wall balance with axial conduction K_w, h_in to the bed, h_out to T_amb | wall model with k_w, h_in, h_out | match |
| Pressure drop | −∂P/∂z = 150/4 · 1/r_p² · ((1−ε)/ε)² μ v | Kozeny–Carman | the pressure drop over the bed is about 0.2 kPa at the highest feed (Exp. I, Kozeny–Carman estimate), so the form does not matter here; not changed |
| Gas properties | ideal gas; constant C_p (Table 1) | ideal gas, constant C_p | match |
| Carrier gas | N₂ | N₂ | match |

## Data (protocol step 4)

[`core/data/nguyen_2023/`](../../../data/nguyen_2023/README.md): the measured
column pressure over one CSS cycle, SI Figs. S1–S9, panel (c), 59–82 markers
each, digitised by `digitise_figures.py` (reproducible). The SI has no figure
for Exp. X. The temperature panels (a, b) are not digitised: the thermocouple
positions are in the main text. The flow and composition panels (d–f) are not
digitised.

## Validation

Protocol steps 5 (metrics) and 7 (report).

The tests compare the simulation with the paper using the helpers in
`../../fixtures/validation_metrics.h`; the published numbers they use are in
[`reference_values.csv`](reference_values.csv) (each with its table / figure /
page). Results of the last run:
[validation page](../../../../docs/validation.md#nguyen-2023)
(generated from `../validation_summary.json`).

Indicators: the paper's (Table 2). Purity of the evacuation product; recovery
= CO₂ in that product / CO₂ fed in the feed steps (and, for the four-step
cycle, the feed-pressurisation step); productivity = CO₂ in the product per m³
of adsorbent (m_ads/ρ_p) per second. The definitions are those of the earlier
deck (Sect. 2.3 of the main text, not re-checked). Energy (Table 2 "En") is not
compared: the deck has no vacuum-pump model. New: the RMSE of the column
pressure over the CSS cycle against SI Fig. S*n* (c).

- Four-step cycles (I–V): CO₂ purity within 0.8–3.7 pp and recovery within
  1.4–2.8 pp of the experiments; productivity 7–11 % low.
- LPP cycles (VI–X): purity within 0.1–2.3 pp; recovery 2.9–5.7 pp high
  (6.3–8.0 pp before 2026-12); productivity 3–13 % off.
- Pressure history: RMSE 0.14–0.43 bar. It is a timing offset: the deck's step
  times do not follow the figures (see "Pressure history").

**Tolerances (2026-12).** Each bound is the measured error plus 15 %, at
least plus 0.1 pp (purity, recovery), 0.005 (relative productivity) or
0.01 bar (pressure RMSE), rounded up to two significant figures. The measured
values are in comments next to `kNguyen2023Tol`.

### Molar feed, check-valved vents, gas in the bed voids only (2026-12)

Three deck changes (bold: changed bound):

1. **Feed as a molar flow.** The rig meters the feed (SI Figs. S1–S9 (d): the
   adsorption flow is constant through the step). The deck fed a fixed
   velocity, so its moles fell when the column pressure fell. The feed is now
   the moles of the Table 2 velocity at 1 bar and 293 K
   (`FeedMolarFlow`). Alone, it changes nothing measurable: with the old vents
   the column stays at 1 bar.
2. **Check valve on the vents** of Feed 1 and Feed 2 (LPP cycles). See
   "LPP over-recovery".
3. **Gas in the bed voids only** (SI Table S2). Purity +0.3–0.5 pp, recovery
   ≤ 0.7 pp.

Cycles to CSS (from the feed-loaded start): I–V 37, 42, 45, 46, 50; VI–X 73,
183, 216, 351, 422 (before: 80, 326, 447, 1166, 1558). The caps are about
30 % above: VI 95, VII 240, VIII 280, IX 460, X 550.

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| Exp. I | CO₂ purity vs experiment | 97.7 | 95.66 | 96.05 | 2.04 → 1.65 | **2.4 → 1.9** |
| Exp. I | CO₂ recovery vs experiment | 66.9 | 68.98 | 69.68 | 2.08 → 2.78 | **2.8 → 3.2** |
| Exp. I | CO₂ productivity vs experiment | 0.65 | 0.6042 | 0.6037 | 0.070 → 0.071 | **0.076 → 0.082** |
| Exp. I | CO₂ purity vs paper model | 96.7 | 95.66 | 96.05 | 1.04 → 0.65 | **1.4 → 0.76** |
| Exp. I | CO₂ recovery vs paper model | 70.1 | 68.98 | 69.68 | 1.12 → 0.42 | **1.4 → 0.53** |
| Exp. I | CO₂ productivity vs paper model | 0.63 | 0.6042 | 0.6037 | 0.041 → 0.042 | **0.046 → 0.049** |
| Exp. I | pressure history RMSE [bar] | SI Fig. S1(c) | – | – | – → 0.140 | – → **0.17** |
| Exp. II | CO₂ purity vs experiment | 91.2 | 89.31 | 90.00 | 1.89 → 1.20 | **2.2 → 1.4** |
| Exp. II | CO₂ recovery vs experiment | 71.7 | 72.71 | 73.08 | 1.01 → 1.38 | 1.6 |
| Exp. II | CO₂ productivity vs experiment | 0.52 | 0.4695 | 0.4654 | 0.097 → 0.105 | **0.11 → 0.13** |
| Exp. II | CO₂ purity vs paper model | 90.3 | 89.31 | 90.00 | 0.99 → 0.30 | **1.3 → 0.4** |
| Exp. II | CO₂ recovery vs paper model | 72.3 | 72.71 | 73.08 | 0.41 → 0.78 | **0.94 → 0.91** |
| Exp. II | CO₂ productivity vs paper model | 0.54 | 0.4695 | 0.4654 | 0.131 → 0.138 | **0.15 → 0.16** |
| Exp. II | pressure history RMSE [bar] | SI Fig. S2(c) | – | – | – → 0.244 | – → **0.29** |
| Exp. III | CO₂ purity vs experiment | 85.6 | 83.87 | 84.79 | 1.73 → 0.81 | **2.1 → 0.94** |
| Exp. III | CO₂ recovery vs experiment | 71.8 | 74.08 | 74.33 | 2.28 → 2.53 | **2.9 → 3** |
| Exp. III | CO₂ productivity vs experiment | 0.48 | 0.4379 | 0.4328 | 0.088 → 0.098 | **0.098 → 0.12** |
| Exp. III | CO₂ purity vs paper model | 85.7 | 83.87 | 84.79 | 1.83 → 0.91 | **2.2 → 1.1** |
| Exp. III | CO₂ recovery vs paper model | 73.4 | 74.08 | 74.33 | 0.68 → 0.93 | **1.2 → 1.1** |
| Exp. III | CO₂ productivity vs paper model | 0.51 | 0.4379 | 0.4328 | 0.141 → 0.151 | **0.16 → 0.18** |
| Exp. III | pressure history RMSE [bar] | SI Fig. S3(c) | – | – | – → 0.286 | – → **0.33** |
| Exp. IV | CO₂ purity vs experiment | 82.3 | 79.09 | 80.19 | 3.21 → 2.11 | **3.7 → 2.5** |
| Exp. IV | CO₂ recovery vs experiment | 72.5 | 74.96 | 75.12 | 2.46 → 2.62 | 3.1 |
| Exp. IV | CO₂ productivity vs experiment | 0.46 | 0.4264 | 0.4207 | 0.073 → 0.085 | **0.081 → 0.099** |
| Exp. IV | CO₂ purity vs paper model | 81.3 | 79.09 | 80.19 | 2.21 → 1.11 | **2.6 → 1.3** |
| Exp. IV | CO₂ recovery vs paper model | 74.3 | 74.96 | 75.12 | 0.66 → 0.82 | **1.2 → 0.95** |
| Exp. IV | CO₂ productivity vs paper model | 0.5 | 0.4264 | 0.4207 | 0.147 → 0.159 | **0.17 → 0.19** |
| Exp. IV | pressure history RMSE [bar] | SI Fig. S4(c) | – | – | – → 0.342 | – → **0.4** |
| Exp. V | CO₂ purity vs experiment | 78.4 | 73.49 | 74.69 | 4.91 → 3.71 | **5.7 → 4.3** |
| Exp. V | CO₂ recovery vs experiment | 74.2 | 76.55 | 76.60 | 2.35 → 2.40 | **3 → 2.8** |
| Exp. V | CO₂ productivity vs experiment | 0.4 | 0.379 | 0.3726 | 0.052 → 0.069 | **0.06 → 0.079** |
| Exp. V | CO₂ purity vs paper model | 75.6 | 73.49 | 74.69 | 2.11 → 0.91 | **2.4 → 1.1** |
| Exp. V | CO₂ recovery vs paper model | 75.4 | 76.55 | 76.60 | 1.15 → 1.20 | **1.7 → 1.4** |
| Exp. V | CO₂ productivity vs paper model | 0.44 | 0.379 | 0.3726 | 0.139 → 0.153 | **0.16 → 0.18** |
| Exp. V | pressure history RMSE [bar] | SI Fig. S5(c) | – | – | – → 0.370 | – → **0.43** |
| Exp. VI | CO₂ purity vs experiment | 97.2 | 96.21 | 96.45 | 0.99 → 0.75 | **1.3 → 0.87** |
| Exp. VI | CO₂ recovery vs experiment | 83.1 | 89.48 | 88.82 | 6.38 → 5.72 | **7.8 → 6.6** |
| Exp. VI | CO₂ productivity vs experiment | 0.3 | 0.279 | 0.2767 | 0.070 → 0.078 | **0.076 → 0.09** |
| Exp. VI | CO₂ purity vs paper model | 96.7 | 96.21 | 96.45 | 0.49 → 0.25 | **0.74 → 0.36** |
| Exp. VI | CO₂ recovery vs paper model | 84.8 | 89.48 | 88.82 | 4.68 → 4.02 | **5.9 → 4.7** |
| Exp. VI | CO₂ productivity vs paper model | 0.28 | 0.279 | 0.2767 | 0.003 → 0.012 | **0.0042 → 0.017** |
| Exp. VI | pressure history RMSE [bar] | SI Fig. S6(c) | – | – | – → 0.433 | – → **0.5** |
| Exp. VII | CO₂ purity vs experiment | 94.3 | 93.48 | 93.72 | 0.82 → 0.58 | **1.1 → 0.69** |
| Exp. VII | CO₂ recovery vs experiment | 88.4 | 94.71 | 91.30 | 6.31 → 2.90 | **9 → 3.4** |
| Exp. VII | CO₂ productivity vs experiment | 0.14 | 0.1571 | 0.1513 | 0.122 → 0.081 | **0.16 → 0.094** |
| Exp. VII | CO₂ purity vs paper model | 95.5 | 93.48 | 93.72 | 2.02 → 1.78 | **2.3 → 2.1** |
| Exp. VII | CO₂ recovery vs paper model | 88.1 | 94.71 | 91.30 | 6.61 → 3.20 | **9.3 → 3.7** |
| Exp. VII | CO₂ productivity vs paper model | 0.14 | 0.1571 | 0.1513 | 0.122 → 0.081 | **0.16 → 0.094** |
| Exp. VII | CO₂ purity vs repeat experiment VII.b | 93.8 | 93.48 | 93.72 | 0.32 → 0.08 | – |
| Exp. VII | CO₂ recovery vs repeat experiment VII.b | 87.5 | 94.71 | 91.30 | 7.21 → 3.80 | – |
| Exp. VII | pressure history RMSE [bar] | SI Fig. S7(c) | – | – | – → 0.147 | – → **0.17** |
| Exp. VIII | CO₂ purity vs experiment | 92.7 | 89.95 | 90.36 | 2.75 → 2.34 | **3.1 → 2.7** |
| Exp. VIII | CO₂ recovery vs experiment | 87.8 | 95.69 | 91.90 | 7.89 → 4.10 | **11 → 4.8** |
| Exp. VIII | CO₂ productivity vs experiment | 0.17 | 0.1544 | 0.1482 | 0.092 → 0.128 | **0.11 → 0.15** |
| Exp. VIII | CO₂ purity vs paper model | 93.6 | 89.95 | 90.36 | 3.65 → 3.24 | **4.1 → 3.8** |
| Exp. VIII | CO₂ recovery vs paper model | 89.9 | 95.69 | 91.90 | 5.79 → 2.00 | **8.3 → 2.4** |
| Exp. VIII | CO₂ productivity vs paper model | 0.16 | 0.1544 | 0.1482 | 0.035 → 0.074 | **0.04 → 0.085** |
| Exp. VIII | pressure history RMSE [bar] | SI Fig. S8(c) | – | – | – → 0.239 | – → **0.28** |
| Exp. IX | CO₂ purity vs experiment | 85.67 | 84.58 | 85.54 | 1.09 → 0.13 | **1.6 → 0.23** |
| Exp. IX | CO₂ recovery vs experiment | 90.5 | 98.54 | 94.96 | 8.04 → 4.46 | **12 → 5.2** |
| Exp. IX | CO₂ productivity vs experiment | 0.13 | 0.1426 | 0.1373 | 0.097 → 0.056 | **0.14 → 0.065** |
| Exp. IX | CO₂ purity vs paper model | 88.3 | 84.58 | 85.54 | 3.72 → 2.76 | **4.2 → 3.2** |
| Exp. IX | CO₂ recovery vs paper model | 91.6 | 98.54 | 94.96 | 6.94 → 3.36 | **11 → 3.9** |
| Exp. IX | CO₂ productivity vs paper model | 0.14 | 0.1426 | 0.1373 | 0.018 → 0.019 | **0.047 → 0.025** |
| Exp. IX | pressure history RMSE [bar] | SI Fig. S9(c) | – | – | – → 0.145 | – → **0.17** |
| Exp. X | CO₂ purity vs experiment | 80.6 | 80.81 | 82.18 | 0.21 → 1.58 | **0.25 → 1.9** |
| Exp. X | CO₂ recovery vs experiment | 92.4 | 99.17 | 96.25 | 6.77 → 3.85 | **9.7 → 4.5** |
| Exp. X | CO₂ productivity vs experiment | 0.15 | 0.1503 | 0.1458 | 0.002 → 0.028 | **0.029 → 0.033** |
| Exp. X | CO₂ purity vs paper model | 80.6 | 80.81 | 82.18 | 0.21 → 1.58 | **0.25 → 1.9** |
| Exp. X | CO₂ recovery vs paper model | 93.6 | 99.17 | 96.25 | 5.57 → 2.65 | **8.3 → 3.1** |
| Exp. X | CO₂ productivity vs paper model | 0.13 | 0.1503 | 0.1458 | 0.156 → 0.122 | **0.21 → 0.14** |

## LPP over-recovery (2026-12)

**Cause.** The four-step LPP cycle is emulated on one bed: the
pressurisation step (receiver) is connected to an "LPP Stream" on the top of
Feed 1 (donor). The engine replays the receiver's logged molar flow as the
donor's draw (docs/connecting-beds.md). Feed 1's top also has the vent valve
to 1 bar. That valve had no check valve, so it let ambient gas, set to N₂,
flow **into** the column whenever the draw took more than the feed pushed
through. At CSS of Exp. VII (old deck) the vent supplied 5.9 mmol of the
11.9 mmol of LPP gas per cycle; the feed delivered 6.8 mmol in that step. More
than half of the light product came from outside the column. That clean N₂
kept the top of the bed free of CO₂, so the raffinate lost less CO₂, and
recovery rose 6–8 pp above the experiment. Exp. VI changes least
(6.4 → 5.7 pp): its feed (0.041 m/s) supplies most of the draw, so its vent
back-fed little; its remaining excess goes with its step times (run (7)).

**Evidence that the rig does not do this.** SI Figs. S7–S9 (c): the measured
column pressure falls in the LPP donor step (Exp. VII to about 0.87 bar, VIII
to about 0.62 bar, IX starts the cycle at about 0.80 bar). The rig supplies
the LPP gas from the column and its feed. The vent of a real column cannot
inject N₂.

**Not an engine bug.** The engine does what the deck asks: an unchecked valve
passes flow both ways, and docs/connecting-beds.md ("Pressure order through a
connection") describes this exact case. The composition coupling is correct:
at CSS the LPP moles and CO₂ balance between donor and receiver (Exp. VII,
run (1c): 11.835 mmol drawn, 11.835 mmol received). The earlier statement in
this README that the connection "couples by composition, not by moles" was
wrong for the CSS: the moles balance at CSS; it was the vent that added gas.

**Fix.** Check valves on the two vents and a molar feed (with only the check
valve, the velocity feed fell with the donor pressure and the column did not
recover to 1 bar: Exp. VII purity 87.5 %, recovery 92.1 %). Recovery excess
now 2.9–5.7 pp.

**What remains.** The deck's receiver ramps linearly to 1 bar in 50 s and
takes 11.8 mmol (Exp. VII). The donor must then supply more than its feed, so
its pressure falls to about 0.4–0.5 bar, below the measured 0.6–0.9 bar. In
Exps. VIII and IX the measured receiver ends at only about 0.73 and 0.56 bar
(SI Figs. S8 (c), S9 (c)), so the rig transfers less LPP gas than the deck.
The LPP arrangement of the rig (step pressures, a buffer, the step times) is
in the main text. Attribution run (6) ends the receiver ramp at the measured
pressure: recovery −1.1 pp (VIII) and −1.9 pp (IX).

## Pressure history (SI Figs. S1–S9 (c))

The RMSE (0.14–0.43 bar) is a timing offset, not a pressure-level error: the
plateaus (1 bar, P_I, P_L) agree, the step boundaries do not.

- **Four-step (I–V).** The measured blowdown lasts about 30 s (Exp. I:
  172–202 s) and ends near P_I; the deck's blowdown is t = ln(P_H/P_I)/0.153 =
  8–14 s. The measured cycle ends about when the deck's does in Exp. I, and
  10–27 s before it in II–V.
- **Exp. VI.** The measured blowdown starts at about 146 s; the deck feeds for
  193 s (Table 2 as transcribed). Attribution run (7) feeds for 143 s: purity
  −2.6 pp, recovery +3.4 pp, both away from Table 2. The figure and the
  transcribed feed time disagree; the main text decides.
- **LPP donor step (VII–IX).** See "LPP over-recovery".

## Attribution (protocol step 6)

One factor at a time, on the deck before the 2026-12 changes ("old") or after
them ("new"), at CSS. Values: CO₂ purity / recovery [%] and the change.

| Run | Factor | Exp. I | Exp. VII |
|---|---|---|---|
| (0) | old deck | 95.66 / 68.98 | 93.48 / 94.71 |
| (1a) | old + check valves only | – | 87.46 (−6.0) / 92.08 (−2.6) |
| (1b) | old + molar feed only | 95.65 (−0.0) / 69.01 (+0.0) | 93.48 (−0.0) / 94.71 (+0.0) |
| (1c) | old + both | – | 93.23 (−0.3) / 91.25 (−3.5) |
| (2) | old + gas in the bed voids only | 96.06 (+0.4) / 69.65 (+0.7) | 93.92 (+0.4) / 94.22 (−0.5) |
| (2') | (1c) + gas in the bed voids only = **new deck** | 96.05 / 69.68 | 93.72 / 91.30 |
| (3) | α decay rates in the form P = P_end + (P_0 − P_end) e^(−α t), α_BD 0.153, α_EVAC 0.075 s⁻¹ (old I; (1c) for VII) | 88.44 (−7.2) / 71.27 (+2.3) | 97.13 (+3.9) / 86.24 (−5.0) |
| (5) | 295.15 K (22 °C) for feed, ambient and initial state (old I; (1c) for VII) | 95.76 (+0.1) / 70.02 (+1.0) | 93.39 (+0.2) / 91.36 (+0.1) |
| (6) | new deck, receiver ramp ends at the measured pressure (VIII 0.73, IX 0.56 bar) | VIII: 90.29 (−0.1) / 90.81 (−1.1) | IX: 85.45 (−0.1) / 93.11 (−1.9) |
| (7) | new deck VI, feed 143 s (Fig. S6 (c)) | VI: 93.88 (−2.6) / 92.22 (+3.4) | |

- Runs (1)–(2) explain the 2026-12 changes. The vent back-feed was the largest
  single factor in the LPP recovery (−3.5 pp in VII).
- Run (3): α_EVAC = 0.075 s⁻¹ is from Nguyen et al. (2025) SI Table A.1 (same
  rig); α_BD = 0.153 s⁻¹ is the value the earlier deck took from Table 1. The
  profile form (towards P_end or towards 0) is in the main text. The run moves
  purity and recovery by 2–7 pp in opposite directions, so the decay rates
  stay out of the deck until the main text fixes the form and the step times.
- Run (5): the temperature assumption is worth at most 1 pp.
- What run (6) leaves (1.7–4.5 pp recovery in VIII–X) waits for the LPP
  arrangement of the main text.

## What this means for Nguyen et al. (2025) (`../nguyen_2024/`)

Its decks (`Nguyen2024_A0`, `B0`) are built from the Exp. VII deck structure
with velocity feeds and vents without a check valve. They have the same vent
back-feed, which explains most of their ≈ 11 pp recovery excess. They also
still hold gas in the particle pores (`SetUpNguyen2023()` keeps
ε_p = 0.35 by default). They are not changed here. Their re-validation should
apply the three changes of this README and re-measure.

## Open items

Waiting for the main text (second pass):

1. Table 1: τ, ε_p, D_m, D_L, K_z, h_in, h_out, wall and adsorbent properties,
   ΔH, the column length vs mass inconsistency, and α_BD/α_EVAC with their
   profile form.
2. Table 2: step times, feed velocities, P_I, P_L for each experiment
   (Exp. VI's feed time against Fig. S6 (c)).
3. Sect. 2: the rig's LPP arrangement (buffer, step pressures), the
   temperature, the thermocouple positions (for a temperature comparison
   against SI Figs. S1–S9 (a, b)), the indicator definitions.
4. Axial dispersion: the paper's constant D_L against the deck's Ruthven
   correlation (needs Table 1).

Without the main text, the deck keeps its existing values; the pressure-history
and LPP-recovery residuals above are recorded, not hidden.

## History

Earlier changes, kept for their measurements. Statements in them about the
LPP connection are superseded by "LPP over-recovery" above.

### Capacity factor of the rate (2026-12-30)

The macropore term of the deck had no capacity factor (K = 1), which is not the paper's
form. It now has K = ε_p + ρ_s q*/c (SI Table S2 has q*/c; the engine adds the gas in the
macropores). The rate is still much faster than the steps, so the results move little:
purity by at most 0.03 pp, recovery by at most 0.08 pp and productivity by at most 0.14 %.
No bound changed.

### Dispersion per component (2026-11-17)

The engine's Ruthven model now gives each component its own coefficient
0.7 D_m,i + v r_p, with D_m,i the mixture-averaged molecular diffusivity
(Chapman–Enskog, Wilke's equation; in this CO₂/N₂ gas both equal D_12, which grows
as 1/P in the evacuation step), instead of one D_m = 1.6 × 10⁻⁵ m²/s, and
keeps the dispersive fluxes summing to zero (docs/mass-balance.md). Most
metrics moved by less than 0.5 pp or 0.6 %. Three bounds were exceeded and
re-measured: Exp. I recovery vs the paper's model 0.69 → 1.12 pp (bound 1.1 →
1.4), Exp. VI productivity vs the paper's model 0.06 → 0.34 % (bound 0.26 →
0.42 %), and Exp. X purity 0.04 → 0.21 pp vs both the experiment and the
paper's model (bounds 0.13 → 0.25). Recovery against the experiments improved
in I, IV, V, VI, VIII, IX and X (by 0.2–0.4 pp); the LPP cycles still recover
5–8 pp too much.

### Gas heat capacity as in the paper (2026-11)

The paper takes constant gas heat capacities per species from NIST (N₂ 1040, CO₂ 841 J/(kg K)) and sets the adsorbed phase's equal to the gas's. The deck now uses the constant gas heat capacity mode with those values per mole (CO₂ 37.01, N₂ 29.13 J/(mol K)) and the `gas_phase` adsorbed heat capacity mode (before: the default ideal-gas C_p0(T), and constant adsorbed values 37.435 / 29.171 J/(mol K)). Every metric moves by less than 0.01 pp or 0.03 %; the largest is Exp. I recovery vs the paper model, 0.688 → 0.695 pp (bound 1.1). No bound changed. All papers' settings: [../README.md](../README.md#gas-heat-capacity-per-paper).

### Grid and advection scheme (2026-11-04)

The decks ran first-order upwind advection on 100 cells. A grid study (10-160
cells, Richardson extrapolation; [Numerics](../../../../docs/numerics.md#advection-schemes))
put the CO2 recovery 0.2 (I), 0.3 (V) and 0.35 pp (VI) below its grid limit
there; 0.1 pp needs 170-340 upwind cells but 40-76 WENO cells (I 68, V 76,
VI 40; II-IV lie between I and V, VII-X share VI's column). The decks now run
WENO, the engine's default then (`weno_scaled`
since 0.28), on 80 cells.

The decks also start from a feed-loaded bed (owner's decision, 2026-11-04):
the feed gas (15 % CO2) with the loadings in equilibrium with it, instead of a
clean N2 bed. The cyclic steady state is the same, reached in fewer cycles.

Before: upwind, 100 cells, clean start; after: WENO, 80 cells, feed-loaded
start (bold: changed bound). Every recovery rose by 0.15-0.40 pp and the
purities moved by less than 0.2 pp; no bound was crossed. Cycles to CSS from
the feed-loaded start: I-V 37, 42, 44, 46, 50; VI-X 80, 326, 447, 1166 and
1558 (from a clean bed with WENO: VI-X 104, 391, 532, 1283, 1669; under
upwind from a clean bed X had not reached CSS by the old cap of 1000, so its
earlier numbers were not at CSS: its purity error fell from 0.12 to 0.04 pp
and that bound was tightened, as was VI's productivity bound). The caps are
about 30 % above the feed-start stops (VI 110, VII 430, VIII 590, IX 1520,
X 2030; I-V keep 250). IX and X stay slow from any start: X's slowest mode
contracts by only about 0.3 % per cycle (0.997), because the deck couples the
light-product pressurisation to the feed step by composition, not by moles
(the limitation noted above), which leaves the CO2 inventory weakly
constrained; its cap stays high for that reason.

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| ExperimentI | CO2 purity vs experiment | 97.70 | 95.70 | 95.71 | 2.00 → 1.99 | 2.4 |
| ExperimentI | CO2 recovery vs experiment | 66.90 | 69.27 | 69.41 | 2.37 → 2.51 | 2.8 |
| ExperimentI | CO2 productivity vs experiment | 0.65 | 0.6068 | 0.6081 | 0.06653 → 0.06451 | 0.076 |
| ExperimentI | CO2 purity vs paper model | 96.70 | 95.70 | 95.71 | 1.00 → 0.99 | 1.4 |
| ExperimentI | CO2 recovery vs paper model | 70.10 | 69.27 | 69.41 | 0.83 → 0.69 | 1.1 |
| ExperimentI | CO2 productivity vs paper model | 0.63 | 0.6068 | 0.6081 | 0.03689 → 0.03481 | 0.046 |
| ExperimentII | CO2 purity vs experiment | 91.20 | 89.33 | 89.36 | 1.87 → 1.84 | 2.2 |
| ExperimentII | CO2 recovery vs experiment | 71.70 | 72.81 | 73.01 | 1.11 → 1.31 | 1.6 |
| ExperimentII | CO2 productivity vs experiment | 0.52 | 0.4702 | 0.4716 | 0.09581 → 0.09313 | 0.11 |
| ExperimentII | CO2 purity vs paper model | 90.30 | 89.33 | 89.36 | 0.97 → 0.94 | 1.3 |
| ExperimentII | CO2 recovery vs paper model | 72.30 | 72.81 | 73.01 | 0.51 → 0.71 | 0.94 |
| ExperimentII | CO2 productivity vs paper model | 0.54 | 0.4702 | 0.4716 | 0.1293 → 0.1267 | 0.15 |
| ExperimentIII | CO2 purity vs experiment | 85.60 | 83.88 | 83.92 | 1.72 → 1.68 | 2.1 |
| ExperimentIII | CO2 recovery vs experiment | 71.80 | 74.14 | 74.37 | 2.34 → 2.57 | 2.9 |
| ExperimentIII | CO2 productivity vs experiment | 0.48 | 0.4383 | 0.4397 | 0.0869 → 0.084 | 0.098 |
| ExperimentIII | CO2 purity vs paper model | 85.70 | 83.88 | 83.92 | 1.82 → 1.78 | 2.2 |
| ExperimentIII | CO2 recovery vs paper model | 73.40 | 74.14 | 74.37 | 0.74 → 0.97 | 1.2 |
| ExperimentIII | CO2 productivity vs paper model | 0.51 | 0.4383 | 0.4397 | 0.1406 → 0.1379 | 0.16 |
| ExperimentIV | CO2 purity vs experiment | 82.30 | 79.10 | 79.15 | 3.20 → 3.15 | 3.7 |
| ExperimentIV | CO2 recovery vs experiment | 72.50 | 75.00 | 75.23 | 2.50 → 2.73 | 3.1 |
| ExperimentIV | CO2 productivity vs experiment | 0.46 | 0.4266 | 0.428 | 0.07254 → 0.06948 | 0.081 |
| ExperimentIV | CO2 purity vs paper model | 81.30 | 79.10 | 79.15 | 2.20 → 2.15 | 2.6 |
| ExperimentIV | CO2 recovery vs paper model | 74.30 | 75.00 | 75.23 | 0.70 → 0.93 | 1.2 |
| ExperimentIV | CO2 productivity vs paper model | 0.5 | 0.4266 | 0.428 | 0.1467 → 0.1439 | 0.17 |
| ExperimentIX | CO2 purity vs experiment | 85.67 | 84.50 | 84.40 | 1.17 → 1.27 | 1.6 |
| ExperimentIX | CO2 recovery vs experiment | 90.50 | 98.58 | 98.89 | 8.08 → 8.39 | 12 |
| ExperimentIX | CO2 productivity vs experiment | 0.13 | 0.1426 | 0.1431 | 0.09697 → 0.1005 | 0.14 |
| ExperimentIX | CO2 purity vs paper model | 88.30 | 84.50 | 84.40 | 3.80 → 3.90 | 4.2 |
| ExperimentIX | CO2 recovery vs paper model | 91.60 | 98.58 | 98.89 | 6.98 → 7.29 | 11 |
| ExperimentIX | CO2 productivity vs paper model | 0.14 | 0.1426 | 0.1431 | 0.01862 → 0.02187 | 0.047 |
| ExperimentV | CO2 purity vs experiment | 78.40 | 73.49 | 73.55 | 4.91 → 4.85 | 5.7 |
| ExperimentV | CO2 recovery vs experiment | 74.20 | 76.58 | 76.84 | 2.38 → 2.64 | 3 |
| ExperimentV | CO2 productivity vs experiment | 0.4 | 0.3791 | 0.3805 | 0.05215 → 0.04864 | 0.06 |
| ExperimentV | CO2 purity vs paper model | 75.60 | 73.49 | 73.55 | 2.11 → 2.05 | 2.4 |
| ExperimentV | CO2 recovery vs paper model | 75.40 | 76.58 | 76.84 | 1.18 → 1.44 | 1.7 |
| ExperimentV | CO2 productivity vs paper model | 0.44 | 0.3791 | 0.3805 | 0.1383 → 0.1351 | 0.16 |
| ExperimentVI | CO2 purity vs experiment | 97.20 | 96.20 | 96.21 | 1.00 → 0.99 | 1.3 |
| ExperimentVI | CO2 recovery vs experiment | 83.10 | 89.48 | 89.83 | 6.38 → 6.73 | 7.8 |
| ExperimentVI | CO2 productivity vs experiment | 0.3 | 0.279 | 0.2802 | 0.06987 → 0.06614 | 0.076 |
| ExperimentVI | CO2 purity vs paper model | 96.70 | 96.20 | 96.21 | 0.50 → 0.49 | 0.74 |
| ExperimentVI | CO2 recovery vs paper model | 84.80 | 89.48 | 89.83 | 4.68 → 5.03 | 5.9 |
| ExperimentVI | CO2 productivity vs paper model | 0.28 | 0.279 | 0.2802 | 0.003429 → 0.0005595 | **0.011 → 0.0026** |
| ExperimentVII | CO2 purity vs experiment | 94.30 | 93.45 | 93.46 | 0.85 → 0.84 | 1.1 |
| ExperimentVII | CO2 recovery vs experiment | 88.40 | 94.84 | 95.25 | 6.44 → 6.85 | 9 |
| ExperimentVII | CO2 productivity vs experiment | 0.14 | 0.1573 | 0.158 | 0.1236 → 0.1284 | 0.16 |
| ExperimentVII | CO2 purity vs paper model | 95.50 | 93.45 | 93.46 | 2.05 → 2.04 | 2.3 |
| ExperimentVII | CO2 recovery vs paper model | 88.10 | 94.84 | 95.25 | 6.74 → 7.15 | 9.3 |
| ExperimentVII | CO2 productivity vs paper model | 0.14 | 0.1573 | 0.158 | 0.1236 → 0.1284 | 0.16 |
| ExperimentVII | CO2 purity vs repeat experiment VII.b | 93.80 | 93.45 | 93.46 | 0.35 → 0.34 | – |
| ExperimentVII | CO2 recovery vs repeat experiment VII.b | 87.50 | 94.84 | 95.25 | 7.34 → 7.75 | – |
| ExperimentVIII | CO2 purity vs experiment | 92.70 | 89.91 | 89.90 | 2.79 → 2.80 | 3.1 |
| ExperimentVIII | CO2 recovery vs experiment | 87.80 | 95.75 | 96.14 | 7.95 → 8.34 | 11 |
| ExperimentVIII | CO2 productivity vs experiment | 0.17 | 0.1545 | 0.1552 | 0.09109 → 0.08733 | 0.11 |
| ExperimentVIII | CO2 purity vs paper model | 93.60 | 89.91 | 89.90 | 3.69 → 3.70 | 4.1 |
| ExperimentVIII | CO2 recovery vs paper model | 89.90 | 95.75 | 96.14 | 5.85 → 6.24 | 8.3 |
| ExperimentVIII | CO2 productivity vs paper model | 0.16 | 0.1545 | 0.1552 | 0.03428 → 0.03029 | 0.04 |
| ExperimentX | CO2 purity vs experiment | 80.60 | 80.72 | 80.56 | 0.12 → 0.04 | **1.1 → 0.13** |
| ExperimentX | CO2 recovery vs experiment | 92.40 | 99.15 | 99.43 | 6.75 → 7.03 | 9.7 |
| ExperimentX | CO2 productivity vs experiment | 0.15 | 0.1503 | 0.1507 | 0.001794 → 0.004638 | 0.029 |
| ExperimentX | CO2 purity vs paper model | 80.60 | 80.72 | 80.56 | 0.12 → 0.04 | **1.1 → 0.13** |
| ExperimentX | CO2 recovery vs paper model | 93.60 | 99.15 | 99.43 | 5.55 → 5.83 | 8.3 |
| ExperimentX | CO2 productivity vs paper model | 0.13 | 0.1503 | 0.1507 | 0.1559 → 0.1592 | 0.21 |
