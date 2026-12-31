# Nguyen et al. (2025) — humid CO₂/N₂ VSA on CALF-20: the dry cases A0 and B0

## Citation

> T.T.T. Nguyen, G.K.H. Shimizu, A. Rajendran, *Experimental demonstration of
> humid post-combustion CO₂ capture by vacuum swing adsorption using
> CALF-20*, Adsorption 31 (2025) 45. DOI: [10.1007/s10450-025-00600-z](https://doi.org/10.1007/s10450-025-00600-z).
> Publisher correction: [10.1007/s10450-025-00628-1](https://doi.org/10.1007/s10450-025-00628-1)
> (it adds the missing panels b of Figs. 3–9; no table changes).

The folder is named `nguyen_2024` after the year of submission (the paper was
received in September 2024); the example decks are `Nguyen2024_A0` and
`Nguyen2024_B0`.

The paper is experimental: it runs a two-column, four-step VSA cycle with light
product pressurisation (LPP) on the rig, columns and structured CALF-20 of
Nguyen et al. (2023) ([`../nguyen_2023/`](../nguyen_2023/README.md)), with a dry
and a humidified 15 % CO₂ / N₂ feed, and reports the measured purity, recovery
and productivity (Table 1). It has no process model of its own.

## Sources read (protocol step 1)

| Source | Status | Used for |
|---|---|---|
| Supporting Information (Springer ESM `10450_2025_600_MOESM1_ESM.pdf`, open) | **read in full** (2026-12-19) | Table A.1 (column and transport parameters), Fig. A.1 (humid KPI histories), Figs. A.2–A.11 (pressure histories), Fig. A.12 |
| Publisher correction doi:10.1007/s10450-025-00628-1 (free to read on the publisher site) | **read in full** (2026-12-19) | Figs. 3–9 with panels (a) and (b); the Fig. 3 caption gives the thermocouple positions 1, 8 and 19 cm |
| Main text | **not read.** Paywalled at the publisher. The open copy is the submitted version on ChemRxiv (doi:[10.26434/chemrxiv-2024-nx3vg](https://doi.org/10.26434/chemrxiv-2024-nx3vg), CC BY-NC-ND), which was not reachable from the validation environment | Table 1 (operating conditions and KPIs), Eqs. 2–4 (KPI definitions), Fig. 2 (cycle schedule), Sect. 2 (rig) |

The values that only the main text prints (Table 1, Eqs. 2–4, P_H = 0.96 bar,
22 °C, the 15 % CO₂ feed) were transcribed earlier by the maintainers, with
table and page. They are marked **"transcribed earlier, not re-checked"**
below. A second pass with the main text closes them (open item 1). Keep the
PDFs in the git-ignored `assets/`.

## Files

| File | Purpose |
|------|---------|
| `nguyen_2024.cpp` | `Nguyen2024Test.CaseA0`, `CaseB0`; `DISABLED_Attribution` (the one-factor runs below) |
| `reference_values.csv` | every Table 1 and SI Table A.1 number used, with table and page |
| [`../../../data/nguyen_2024/`](../../../data/nguyen_2024/README.md) | measured column pressure over the CSS cycle, digitised from SI Figs. A.2 (b) and A.7 (b); step times read from them |

The fixture derives from `Nguyen2023Test` (`../nguyen_2023/nguyen_2023.h`) and
builds the `Nguyen2023_Exp_VII` deck structure (`RunNguyen2023LPP` in
`../nguyen_2023/nguyen_2023.cpp`) at this paper's conditions.

## Reproduced cases

| Test (`Nguyen2024Test.*`) | Table 1 row | t_ads [s] | v_feed [m/s] | P_I [bar] | P_L [bar] | Example deck |
|---|---|---|---|---|---|---|
| `CaseA0` | Case 1, 0 % RH (A0) | 180 | 0.081 | 0.119 | 0.032 | `Nguyen2024_A0` |
| `CaseB0` | Case 2, 0 % RH (B0) | 157 | 0.024 | 0.046 | 0.031 | `Nguyen2024_B0` |

B0 is the operating point of Nguyen 2023 Exp. VII (that paper measured
94.3 / 88.4 % and, in a repeat, 93.8 / 87.5 %; this paper 92.4 / 83.3 %).

The humid cases A1–A4 and B1–B4 are not reproduced (open item 4).

## Provenance (protocol step 2)

The deck is the `Nguyen2023_Exp_VII` deck; the rows marked "this paper" were
changed. "Transcribed earlier, not re-checked": the value is from the main
text, which was not read here. Deviations from this paper's SI are in bold.

| Value | Deck parameter (registry path) | Source | Note (derived arithmetic, assumption status) |
|---|---|---|---|
| P_H = 0.96 bar | raffinate vents of `Feed 1` and `Feed 2`, LPP end pressure, `initial_conditions.pressure` | this paper: Table 1 caption; p. 5 | transcribed earlier, not re-checked. SI Figs. A.2 (b), A.7 (b): feed plateau 0.965 and 0.945 bar |
| T = 295.15 K | feed and LPP stream temperatures, `initial_conditions.temperature`, `initial_conditions.wall_temperature`, `bed.ambient_temperature` | this paper: Table 1 caption (22 °C) | transcribed earlier, not re-checked |
| Feed 15 % CO₂ / 85 % N₂ | `endpoint[...].y[CO2]` of both feed inlets | this paper p. 2 (premixed cylinder) | transcribed earlier, not re-checked; dry cases only |
| t_ads, v_feed, P_I, P_L | `step[Feed 2].time` = t_ads − 50 s; feed molar flow; blowdown and evacuation end pressures; LPP start pressure | this paper: Table 1 | transcribed earlier, not re-checked. v_feed read as interstitial ("Feed velocity" below). SI figures: the feed lasts 180.0 s (A0) and 153.0 s (B0); P_I is reached; the pressure minimum is 0.037 bar in both (P_L 0.032, 0.031) |
| **Feed as a molar flow**: n = P_H v_feed ε A / (R T) | `endpoint[N].molar_flow` of the feed inlets | v_feed: Table 1; ε = 0.4, A = π/4 · 0.021²; P_H, T as above | **changed 2026-12-19** from a velocity boundary. A0: 0.96e5 · 0.081 · 0.4 · 3.464e-4 / (8.3145 · 295.15) = 4.389e-4 mol/s; B0 (0.024 m/s): 1.300e-4 mol/s. The rig meters the feed (Nguyen 2023 SI Figs. S1–S9 (d), same rig) |
| **Vents with a check valve** | `endpoint[...].valve.check_valve` of the `Feed 1` and `Feed 2` vents = true | SI Figs. A.2 (b), A.7 (b): the column pressure falls in the LPP donor step (to 0.85 and 0.83 bar) | **changed 2026-12-19**. Without it the LPP draw pulled ambient N₂ in through the vent (Nguyen 2023 README "LPP over-recovery"). Vent Cv 10, x_T 0.53: deck choices |
| **Gas in the bed voids only** (ε_t = ε = 0.4) | `adsorbent[1].particle_void_fraction` = 0 | Nguyen 2023 SI Table S2 (same model family and rig) | **changed 2026-12-19** from 0.35 (ε_t = 0.61). ε_p = 0.35 stays in the macropore LDF coefficient |
| Step times: Feed 1 50 s, blowdown 60 s, evacuation 40 s, pressurisation 50 s; no idle step | `step[...].time` | VII deck | **the rig ends blowdown, evacuation and pressurisation on pressure triggers and holds each column closed while the other runs**: the SI figures give a cycle of 518 s (A0) and 504 s (B0) against the deck's 330 and 307 s (see "Cycle schedule"). Not changed from figure reads alone (open item 2); attribution runs (5), (6) |
| Blowdown and evacuation profiles | exponential to P_I and P_L, F = 100 (99 % of the change at the step end: 0.077 and 0.115 s⁻¹) | VII deck | **SI Table A.1: α_BD = 0.153 s⁻¹, α_EVAC = 0.075 s⁻¹, fitted to the measured pressure histories**; the form is in the main text; attribution run (1) |
| Column inner / outer diameter 0.021 / 0.025 m | `bed.diameter`, `wall.thickness` 2 mm | SI Table A.1 (measured) | |
| Column length | `layer[1].length` = 0.3039 m | **SI Table A.1: 0.267 m (measured)** | derived in the VII deck from m_ads, ρ_p and ε = 0.4: L = 0.036 / (570 · 0.6 · π/4 · 0.021²) = 0.3039 m, so the 36.0 g inventory is kept; 36.0 g in 0.267 m needs ε = 1 − 0.036 / (570 · 9.248e-5 m³) = 0.317; attribution run (2) |
| Bed voidage 0.4 | `layer[1].bed_void_fraction` | VII deck (Nguyen 2023 Table 1, not re-checked there) | not in SI Table A.1 |
| Adsorbent mass 36.0 g, particle density 570 kg/m³ | `adsorbent[1].solid_density` = 570 | SI Table A.1 (measured) | adsorbent volume m/ρ_p = 63.2 cm³ (productivity basis) |
| Particle voidage 0.35, tortuosity 3, pellet diameter 1 mm | `kinetics[C].*`, `layer[1].particle_diameter` | VII deck (Nguyen 2023) | not in SI Table A.1 |
| Isotherm: competitive DSL (CO₂ and N₂) | `adsorbent[1].isotherm[C].*` | VII deck (Nguyen 2023 SI Table S1) | the SI prints no isotherm |
| Heats of adsorption 38.0 / 15.0 kJ/mol | `adsorbent[1].heat_of_adsorption[C]` | VII deck | |
| LDF: macropore with the capacity factor c/q*, D_m from the state | `adsorbent[1].kinetics[C].*` | VII deck (Nguyen 2023 SI Table S2); **assumption** for this paper | SI Table A.1 D_m: attribution run (3) |
| Axial dispersion: Ruthven per component, D_m,i mixture-averaged | `layer[1]` dispersion | VII deck | **SI Table A.1: D_m = 1.496e-5 m²/s (printed unit "m s⁻²")**; attribution run (3) |
| Viscosity | polynomial mixture value | VII deck | **SI Table A.1: 1.812e-5 kg/(m s), constant**; attribution run (3) |
| Pressure drop | Kozeny–Carman (180) | VII deck | the Rajendran group uses Blake–Kozeny (150) (Nguyen 2023 SI Table S2); the SI prints no form; attribution run (4) |
| Gas C_p N₂ 1040, CO₂ 841 J/(kg K), constant; adsorbed phase = gas | `fluid.gas_heat_capacity[C]` 29.13 / 37.01 J/(mol K), `fluid.adsorbed_heat_capacity_mode` = gas_phase | SI Table A.1 (NIST; adsorbed "assumed") | H₂O 4165 J/(kg K) is a liquid value; not used here |
| Adsorbent C_p 1350 J/(kg K) | `adsorbent[1].heat_capacity` | SI Table A.1 (fitted) | |
| Wall ρ 7800 kg/m³, C_p 502 J/(kg K), k 10 W/(m K) | `wall.*` | SI Table A.1 (standard) | |
| K_z = 0.4 W/(m K) | `layer[1]` heat dispersion (constant) | SI Table A.1 (fitted) | |
| h_in 8, h_out 10 W/(m² K) | `layer[1]` internal / external heat transfer | SI Table A.1 (fitted) | |
| KPIs | feed = `Feed 1` + `Feed 2` bottom; product = evacuation bottom | this paper Eqs. 2–4 (p. 6) | transcribed earlier, not re-checked. Purity = CO₂ / (CO₂ + N₂) of the evacuation product; recovery = CO₂ in it / CO₂ fed in the adsorption steps; productivity = CO₂ in it / (m_ads / ρ_p · t_cycle) |
| CSS | end-of-cycle state, ≥ 5 cycles; caps 50 (A0) and 250 (B0) | VII deck | A0 stops after 38 cycles, B0 after 189 (before 2026-12-19: 39 and 326) |
| Grid | `weno_scaled`, 80 cells | VII deck (grid-converged, Nguyen 2023 README) | |

**Feed velocity.** Table 1 prints a "feed velocity" without saying whether it
is superficial or interstitial. The Nguyen 2023 decks read it as interstitial,
and the decks here do the same. With the printed recovery and the deck's 307 s
cycle of B0, mass conservation gives a productivity of 0.132 mol/(m³ s), 10 %
below the printed 0.147; with the superficial reading it would be 0.33, so the
interstitial reading is the consistent one. For A0 the same arithmetic gives
0.405 at the 330 s cycle against the printed 0.577. A0's printed productivity
is inconsistent with the deck's cycle time under either reading of v_feed, so
it is a regression bound, not a validation (see "Productivity basis").

## Model-form audit (protocol step 3)

The paper has no model. The SI prints the parameters of a model (Table A.1)
but not its equations; they are the model of Nguyen et al. (2023) SI Table S2
(same authors, rig and parameter set). The audit is of the deck against
that model and the experiment.

| Item | Paper / experiment | Deck | Verdict |
|---|---|---|---|
| Gas holdup | bed voids only (Nguyen 2023 SI Table S2) | was ε_t = 0.61 | **changed** to `particle_void_fraction` = 0 |
| Feed | mass-flow controlled | was a velocity boundary | **changed** to a molar flow |
| Raffinate vent | outflow only (SI Figs. A.2 (b), A.7 (b): the pressure falls in the donor step) | was a valve without a check valve | **changed**: check valve |
| Cycle | two columns; each holds closed while the other runs (SI figures) | one column emulates both (the Feed 1 light product feeds its own pressurisation step); no idle step | kept; idle and figure step times: attribution runs (5), (6); open item 2 |
| Step ends | pressure triggers | fixed step times; exponential approach to P_I, P_L (F = 100) | kept; SI decay rates: run (1) |
| Column | 0.267 m measured | 0.304 m (keeps 36.0 g at ε 0.4) | kept; run (2) |
| Dispersion, D_m, μ | constant D_m, μ (Table A.1) | from the state | kept; run (3): < 1 pp |
| Pressure drop | Blake–Kozeny (Nguyen 2023) | Kozeny–Carman | kept; run (4): < 0.6 pp |
| Isotherm, rate, energy balance, wall, gas C_p | Nguyen 2023 model | as the Nguyen 2023 decks | match (Nguyen 2023 README "Model-form audit") |
| Not modelled | dead volumes and piping, valve hold times, the humid feed | | |

## Data (protocol step 4)

[`core/data/nguyen_2024/`](../../../data/nguyen_2024/README.md): the measured
column pressure (trace P1) over the last complete cycle of SI Fig. A.2 (b)
(A0, 285 points, 518 s) and Fig. A.7 (b) (B0, 303 points, 504 s), digitised by
`digitise_figures.py` (reproducible), and the step times read from them. The
humid pressure figures (A.3–A.6, A.8–A.11), the temperatures (Fig. 3) and the
outlet CO₂ mole fractions (Fig. 4) are not digitised (that README, "Not
digitised"). No measured data are published as tables.

### Cycle schedule (SI Figs. A.2 (b), A.7 (b))

| Interval | Deck [s] | A0 figure [s] | B0 figure [s] |
|---|---|---|---|
| LPP donor (`Feed 1`) | 50 | 15.0 | 71.8 |
| Feed (`Feed 1` + `Feed 2`) | t_ads (180, 157) | 180.0 | 153.0 |
| Blowdown (to P_I) | 60 | 24.8 | 75.1 |
| Evacuation (to the minimum) | 40 | 58.8 | 13.0 |
| Pressurisation (minimum to P_H) | 50 | 17.0 | 63.7 |
| Idle, column closed | – | 237.0 | 199.1 |
| Cycle | 330 / 307 | 517.6 | 503.9 |

- After pressurisation the column holds closed at 1.02 bar (A0) and 1.05 bar
  (B0), above P_H, for about 200–240 s. The other column runs its feed and
  evacuation in that time. The deck has no such step.
- In the donor step the measured pressure dips to 0.85 / 0.83 bar and then
  rises above P_H (to 1.06 / 1.09 bar) before the vent opens. The deck's
  donor (B0) falls to 0.53 bar, because its receiver takes the light product
  over a 50 s linear ramp.
- The SI does not say where P1 is measured; P1 and P2 have the same shape and
  timing.

## Validation (protocol steps 5 and 7)

Metrics: purity and recovery as absolute errors in percentage points,
productivity as a relative error, all against Table 1 (experiment); the
column pressure over the CSS cycle as an RMSE against the digitised SI figure,
over the measured points inside the simulated cycle (the deck's cycle is
shorter, so the idle hold is outside it). There is no paper model to compare
with. Energy is not reported by the paper.

| Case | Quantity | Reference | Engine | Error | Bound |
|---|---|---|---|---|---|
| A0 | CO₂ purity | 98.3 ± 0.88 % | 95.28 % | −3.02 pp | 3.5 pp |
| A0 | CO₂ recovery | 71.2 ± 1.46 % | 81.56 % | +10.36 pp | 12 pp |
| A0 | CO₂ productivity | 0.577 ± 0.014 mol/(m³ s) | 0.4638 | −19.6 % | 0.23 |
| A0 | pressure RMSE | SI Fig. A.2 (b) | | 0.328 bar | 0.38 bar |
| B0 | CO₂ purity | 92.4 ± 1.31 % | 93.60 % | +1.20 pp | 1.4 pp |
| B0 | CO₂ recovery | 83.3 ± 1.97 % | 91.01 % | +7.71 pp | 8.9 pp |
| B0 | CO₂ productivity | 0.147 ± 0.005 mol/(m³ s) | 0.1438 | −2.2 % | 0.027 |
| B0 | pressure RMSE | SI Fig. A.7 (b) | | 0.232 bar | 0.27 bar |

Cycles to CSS and run time (one core, Linux release build): A0 38 cycles,
21 s; B0 189 cycles, 81 s.

**Tolerances (2026-12-19).** Each bound is the measured error plus 15 %, at
least plus 0.1 pp (purity, recovery), 0.005 (relative productivity) or
0.01 bar (pressure RMSE), rounded up to two significant figures, as for
Nguyen 2023. All eight are asserted as regression bounds; before, only B0's
purity (1.0 pp) and productivity (2.5 %) were asserted and the rest recorded.
The measured values are in comments next to the bounds in `nguyen_2024.cpp`.

**Reading the agreement.**

- B0's purity (+1.2 pp) and productivity (−2.2 %) are within the printed
  uncertainty or near it. A0's purity is 3.0 pp low, outside it.
- Recovery is 10.4 pp (A0) and 7.7 pp (B0) high. The three fixes lowered B0's
  excess from 11.0 to 7.7 pp; they did not change A0's (run (0)), because A0's
  feed (0.081 m/s) supplies the light-product draw, so its vent back-fed
  little, as for Nguyen 2023 Exp. VI.
- At B0's operating point the two campaigns disagree: Nguyen 2023 measured
  88.4 and 87.5 % recovery (Exp. VII and its repeat), this paper 83.3 %. The
  Nguyen 2023 Exp. VII deck gives 91.30 %, this B0 deck 91.01 %. Against the
  2023 measurements the excess is 2.6–3.5 pp; the 4–5 pp between the two
  campaigns at nominally the same point (0.96 against 1 bar, 22 against
  about 20 °C) is larger than the printed uncertainty (± 1.97).
- The pressure RMSE is a timing error, not a level error (see "Cycle
  schedule"); with the figure's step times it falls to 0.114 (A0) and
  0.163 bar (B0) (run (6)).

### Productivity basis

The printed productivities do not follow from the deck's cycle time, and the
measured cycle (with the idle hold) makes the gap larger (run (5): A0 0.295,
B0 0.087 mol/(m³ s)). Two bases tried on the figure-schedule run (6), as
arithmetic only (not asserted):

| Basis | A0 | B0 |
|---|---|---|
| Printed (Table 1) | 0.577 | 0.147 |
| Moles per cycle / (m_ads/ρ_p · measured cycle) | 0.2925 (−49 %) | 0.0887 (−40 %) |
| Same moles / (m_ads/ρ_p · cycle without the idle step: 278.6, 316.9 s) | 0.543 (−5.8 %) | 0.142 (−3.3 %) |

Excluding the idle time brings both within 6 % of the printed values, so the
paper's Eq. 4 may use the active time of one column. Eq. 4 and the schedule
are in the main text (open item 2). Until then the decks keep the VII-deck
cycle and the productivity bounds are regression bounds.

## Attribution (protocol step 6)

One change at a time from the deck, both cases
(`Nguyen2024Test.DISABLED_Attribution`; run with
`--gtest_also_run_disabled_tests --gtest_filter='Nguyen2024Test.DISABLED_*'`
from `core/`, about 30 min). Purity and recovery in %, productivity in
mol CO₂/(m³ adsorbent s); the change from the deck in brackets (pp, or
relative for productivity). P = pressure RMSE [bar] against the SI figure.

| Run | A0 purity | A0 recovery | A0 productivity | A0 P | B0 purity | B0 recovery | B0 productivity | B0 P |
|---|---|---|---|---|---|---|---|---|
| Experiment (Table 1) | 98.3 ± 0.88 | 71.2 ± 1.46 | 0.577 ± 0.014 | – | 92.4 ± 1.31 | 83.3 ± 1.97 | 0.147 ± 0.005 | – |
| Deck | 95.28 | 81.56 | 0.4638 | 0.328 | 93.60 | 91.01 | 0.1438 | 0.232 |
| (0) Deck before 2026-12-19 (velocity feed, vents without a check valve, ε_p 0.35 holds gas) | 94.87 (−0.41) | 81.72 (+0.16) | 0.4656 (+0.4 %) | 0.328 | 93.35 (−0.25) | 94.32 (+3.31) | 0.1491 (+3.7 %) | 0.173 |
| (1) SI decay rates α_BD 0.153, α_EVAC 0.075 s⁻¹ (F = e^(α t_step): 9.7e3 and 20.1) | 96.35 (+1.07) | 76.29 (−5.27) | 0.4339 (−6.4 %) | 0.315 | 97.13 (+3.53) | 86.48 (−4.53) | 0.1366 (−5.0 %) | 0.224 |
| (2) Measured column, L 0.267 m, ε 0.317 (36.0 g), same interstitial velocity | 93.53 (−1.75) | 83.64 (+2.08) | 0.3770 (−18.7 %) | 0.327 | 91.44 (−2.16) | 91.23 (+0.22) | 0.1142 (−20.6 %) | 0.270 |
| (3) SI D_m 1.496e-5 m²/s and μ 1.812e-5 Pa s, constant | 95.30 (+0.02) | 80.76 (−0.80) | 0.4593 (−1.0 %) | 0.327 | 93.59 (−0.01) | 90.93 (−0.08) | 0.1437 (−0.1 %) | 0.233 |
| (4) Blake–Kozeny (150) | 95.27 (−0.01) | 82.07 (+0.51) | 0.4667 (+0.6 %) | 0.328 | 93.62 (+0.02) | 91.06 (+0.05) | 0.1439 (+0.1 %) | 0.232 |
| (5) Deck steps + closed idle step to the measured cycle (517.6, 507.9 s) | 95.28 (0.00) | 81.27 (−0.29) | 0.2947 (−36.5 %) | 0.286 | 93.57 (−0.03) | 91.22 (+0.21) | 0.0871 (−39.4 %) | 0.207 |
| (6) Figure schedule: every step time from the SI figure, idle step, t_ads of Table 1 | 94.96 (−0.32) | 80.66 (−0.90) | 0.2925 (−36.9 %) | 0.114 | 94.00 (+0.40) | 92.92 (+1.91) | 0.0887 (−38.3 %) | 0.163 |

Cycles to CSS: deck 38 / 189; (0) 38 / 252; (1) 35 / 106; (2) 50 / 238;
(3) 38 / 187; (4) 38 / 191; (5) 31 / 182; (6) 32 / 233 (A0 / B0).

Run (6) uses the donor time of the figure for both connected LPP steps (the
engine connects steps of equal time only); the receiver's own rise to P_H is
2 s longer (A0) and 8 s shorter (B0), which goes to the idle step.

- **(0) The three fixes** lower B0's recovery by 3.3 pp (the vent back-fed N₂
  into the LPP gas) and leave A0 within 0.4 pp. B0's pressure RMSE rises from
  0.173 to 0.232 bar: the donor step now supplies the receiver from the
  column, so its pressure falls to 0.53 bar against the measured 0.83 bar
  (the deck's 50 s receiver ramp takes more gas than the rig's).
- **(1) The SI decay rates** are the largest single factor on recovery (−5.3
  and −4.5 pp) and raise purity (+1.1, +3.5 pp; B0 then 4.7 pp above the
  experiment). Their profile form and the step times they go with are in the
  main text.
- **(5) and (6) The cycle schedule** moves purity and recovery by at most
  1.9 pp. The idle step (closed column near 1 bar) changes the bed state
  little; it changes the productivity basis (see above).
- **(2) The measured column** raises recovery and lowers purity by about 2 pp
  and the productivity by about 20 % (less feed at ε 0.317).
- **(3) and (4)** move every KPI by less than 0.9 pp or 1 %.

What remains: no single factor closes the recovery excess. Runs (1) and the
campaign difference at B0 (4–5 pp) are each of its size. The cause cannot be
assigned further without the main text (Eq. 3, the decay-rate form and the
schedule) or the measured outlet compositions (Fig. 4, whose definition is in
the main text).

## Open items

1. **Main text** not read (step 1). It closes: Table 1, Eqs. 2–4, P_H, the
   temperature, the feed, the v_feed reading, and the thermocouple and
   pressure-transducer positions.
2. **Cycle schedule.** The SI figures show pressure-triggered steps and an
   idle hold of 200–240 s that the deck does not have (cycle 518 / 504 s
   against 330 / 307 s). The decks keep the VII-deck step times until Fig. 2
   of the main text gives the schedule; run (6) gives its effect. With it,
   the productivity basis (above) and the LPP donor/receiver arrangement
   (the measured donor rises above P_H before the vent opens) can be settled.
3. **Recovery excess** of 10.4 (A0) and 7.7 pp (B0), see "Attribution".
4. **Humid cases (A1–A4, B1–B4).** This paper and its SI print no water
   isotherm. The engine now has the parts: the library entry
   `calf_20_nguyen2024_humid` (Cubic-Langmuir water, CO₂ extended DSL with
   per-site water factors; sources in its library record and in
   `core/test/unit/test_adsorbent_library_sources.cpp`)
   and the condensation and liquid-holdup options. The humid cases need the
   main text's RH and feed conditions and stay open.
5. **Temperatures and outlet compositions** (Figs. 3–4, in the publisher
   correction) are not compared: the 0 % RH traces are mostly hidden under the
   humid ones, the temperature panels do not show the dry CSS, and the Fig. 4
   quantity is not the Eq. 2 purity (B0: Evac ≈ 0.955 against 92.4 %).

## History

### Capacity factor of the rate (2026-12-30)

The rate has the capacity factor of the Nguyen (2023) decks (before: K = 1). A0: purity
−0.005 pp, recovery −0.15 pp. B0: −0.002 pp and −0.03 pp. No bound changed.

### Re-validation without the main text (2026-12-19)

The SI and the publisher correction were read in full; the main text was not
reachable. Changes:

1. The three deck fixes of the Nguyen 2023 re-validation: molar feed,
   check-valved vents, gas in the bed voids only (run (0)).
2. The pressure history of SI Figs. A.2 (b) and A.7 (b), digitised, bound to
   the decks and compared (new metric).
3. Tolerances reset from the measured errors; all metrics asserted.
4. Attribution extended with the pre-fix deck and the figure schedule.

Before → after (bold: changed bound; "info": recorded, not asserted):

| Case | Quantity | Before | After | Bound before → after |
|---|---|---|---|---|
| A0 | CO₂ purity | 94.89 (−3.41 pp) | 95.28 (−3.02 pp) | info → **3.5** |
| A0 | CO₂ recovery | 81.98 (+10.78 pp) | 81.56 (+10.36 pp) | info → **12** |
| A0 | CO₂ productivity | 0.467 (−19.1 %) | 0.4638 (−19.6 %) | info → **0.23** |
| A0 | pressure RMSE | – | 0.328 bar | – → **0.38** |
| B0 | CO₂ purity | 93.33 (+0.93 pp) | 93.60 (+1.20 pp) | **1.0 → 1.4** |
| B0 | CO₂ recovery | 94.87 (+11.57 pp) | 91.01 (+7.71 pp) | info → **8.9** |
| B0 | CO₂ productivity | 0.1500 (+2.0 %) | 0.1438 (−2.2 %) | **0.025 → 0.027** |
| B0 | pressure RMSE | – | 0.232 bar | – → **0.27** |
