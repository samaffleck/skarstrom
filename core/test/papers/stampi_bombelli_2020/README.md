# Stampi-Bombelli, van der Spek & Mazzotti (2020): steam-assisted TVSA for direct air capture

V. Stampi-Bombelli, M. van der Spek, M. Mazzotti, *Analysis of direct capture
of CO₂ from ambient air via steam-assisted temperature–vacuum swing
adsorption*, Adsorption 26 (2020) 1183–1197,
[doi:10.1007/s10450-020-00249-w](https://doi.org/10.1007/s10450-020-00249-w)
(CC BY 4.0). Correction: Adsorption 28 (2022) 105,
[doi:10.1007/s10450-021-00351-7](https://doi.org/10.1007/s10450-021-00351-7)
(b0 = 70.7 kPa⁻¹, γ = 0.0016 kg/mol, β = 59.1 kg/mol replace the Table 2
values; the correction says these were used for all simulations).

The paper is a simulation study: a four-step temperature–vacuum swing cycle
on the amine sorbent APDES-NFC, fed with humid air, regenerated either by a
95 °C jacket alone (cycle B) or by the jacket plus a purge of superheated
steam at the evacuation pressure (cycle A). Every reference value here is the
paper's own model result, stated in its text (it has no result table).

## Cases

| Test | What it reproduces |
|---|---|
| `CycleA_Base` | The base case of Table 5 and Fig. 4 (p_L = 50 mbar, F_s = 25 cm³/s, t4 = 30,000 s): the CO₂ capacity at the column exit and the fraction of it reached by the end of adsorption (p. 1191), the heating-step criteria of Sect. 3.1 (T_M, y_air), and the water saturation in every step. |
| `CycleB_Base` | The same cycle without steam: run health and the thermal-energy bookkeeping. |
| `PeakProduction_BvsA` | Sect. 3.3, p. 1194: the peak CO₂ production rate over t4 of cycle B is 9 % below that of cycle A at F_s = 25 cm³/s, and its specific thermal energy at the peak 70 % below. Both cycles are swept over t4 = 4000–16,000 s in steps of 1000 s (26 runs, about 25 s). |
| `DISABLED_Explore` | Not part of the suite: one run with the options from environment variables (`SB_STEAM`, `SB_FS` [cm³/s], `SB_T4`, `SB_CELLS`, `SB_CHECK_VALVE`, `SB_BD_FACTOR`, `SB_HL`, `SB_MAX_CYCLES`), used for the attribution runs below. Run it with `--gtest_also_run_disabled_tests`. |

No example deck ships from this suite: the cycle A deck carries a documented
`SUPERSATURATION` warning (see [Run health](#run-health)), and every bundled
deck must run without one.

## Step 1: source

The paper and the correction were read in full (local copies in the
git-ignored `assets/`). There is no supplementary information. The figures
(Figs. 4–7) were not digitised; the comparison uses only numbers printed in
the text and tables.

## Step 2: provenance

Registry paths are those of a deck saved from the test (`skarstrom params
deck.json --all`); IDs are 1-based. Step IDs: 1 Adsorption, 2 Blowdown,
3 Heating, 4 Desorption.

| Value | Deck parameter (registry path) | Source (table / equation / page / sentence) | Note (derived arithmetic, assumption status) |
|---|---|---|---|
| L = 0.01 m | `layer[1].length` | Table 1; p. 1191 "1 cm in length" | |
| d = 0.08 m | `bed.diameter` | Table 1 "Inner column diameter R_in 0.08"; p. 1191 "8 cm in diameter" | Table 1 uses the symbol R_in for a diameter; the text settles it. |
| wall 1 mm | `wall.thickness` | Table 1, outer diameter 0.082 m | derived: (0.082 − 0.08)/2 |
| C_w = 4 × 10⁶ J/(K m³) | `wall.density` × `wall.heat_capacity` | Table 1 | 4000 kg/m³ × 1000 J/(kg K); only the product enters the wall balance (Eq. 5). |
| no wall axial conduction | `wall.thermal_conductivity` = 0 | Eq. 5 (no conduction term) | |
| ρ_p = 61 kg/m³ | `adsorbent[1].solid_density` | Table 1 | the engine's `solid_density` is the particle density (docs/model-conventions.md) |
| ε_b = 0.0918 | `layer[1].bed_void_fraction` | Table 1, ρ_b = 55.4, ρ_p = 61 | derived: 1 − 55.4/61 |
| ε_p = 0.9616 | `adsorbent[1].particle_void_fraction` | Table 1, ρ_p = 61, ρ_mat = 1590 | derived: 1 − 61/1590; then ε_t = ε_b + (1 − ε_b) ε_p = 0.9652 = 1 − ρ_b/ρ_mat, the paper's total voidage of Eqs. 1, 2, 4 |
| d_p = 7.5 mm | `layer[1].particle_diameter` | Table 1 | Ergun only |
| C_s = 2070 J/(kg K) | `adsorbent[1].heat_capacity` | Table 1 | |
| C_ads: CO₂ 42.46, H₂O 73.1 J/(mol K) | `fluid.adsorbed_heat_capacity[C]` | Table 1 "Heat capacity C_CO2, C_H2O" | **assumption**: read as the adsorbed-phase C_ads of Eq. 4 (73.1 is close to liquid water's 75.3; the vapour's is 33.6). Not stated which of C_g, C_ads they are. |
| C_g: N₂ 29.12, CO₂ 36.95, H₂O 33.57 J/(mol K) | `fluid.gas_heat_capacity_mode` = constant, `fluid.gas_heat_capacity[C]` | Sect. 2.1 "heat capacities ... are constant"; no value for the gas | **assumption**: C_p0 at 20 °C (papers/README.md, "Gas heat capacity per paper"). The gas holds < 1 % of the bed's heat capacity. |
| ΔH: CO₂ 57, H₂O 49 kJ/mol | `adsorbent[1].heat_of_adsorption[C]` | Table 1 (−57, −49) | library entry, isosteric convention |
| k_CO₂ = 2 × 10⁻⁴, k_H₂O = 2 × 10⁻³ 1/s | `adsorbent[1].kinetics[C].mass_transfer_coefficient` | Table 1; Sect. 2.2.2 | constant LDF (Eq. 3) |
| N₂ inert, k = 0.1 1/s | `adsorbent[1].kinetics[Nitrogen]` | p. 1188 "air is modeled as an inert compound made entirely up of N2" | the rate of an inert has no effect |
| humid Toth (CO₂), GAB (H₂O) | `adsorbent[1].isotherm[...]` | Eqs. 6–14, Table 2, correction | library entry `apdes_nfc_stampi2020`, loaded unchanged |
| h_L = 3 W/(m² K) | `layer[1]` internal heat transfer (constant) | Table 1 | Eq. 4: 2 h_L / R_in on the bed side |
| h_W = 26 W/(m² K) | `layer[1]` external heat transfer; `step[3].medium.heat_transfer_coefficient`, `step[4].medium.heat_transfer_coefficient` | Table 1 | Eq. 5: h_W R_out to the working fluid, in every step |
| T_wf = 20 °C (steps 1–2) | `bed.ambient_temperature` | Table 5, "Jacket temp. T_L" | |
| T_wf = 95 °C (steps 3–4) | `step[3].medium.temperature`, `step[4].medium.temperature` | Table 5, "Jacket temp. T_H" | a heating medium on the wall replaces the ambient exchange during the step |
| no axial dispersion or conduction | (no dispersion models) | Sect. 2.1, fourth bullet | |
| Ergun | `layer[1].momentum_model` | Sect. 2.1 | |
| air: y_CO₂ 0.0004, y_H₂O 0.0115, y_N₂ 0.9881, 20 °C | `endpoint[...]` of step 1 bottom | Table 5 | y_H₂O = 0.0115 is 49 % RH at 20 °C with p_sat = 2339 Pa (the text says 50 %) |
| F_air = 50 cm³/s | step 1 bottom velocity 9.947 × 10⁻³ m/s | Table 5 | derived: 50 × 10⁻⁶ / (π 0.04²); a velocity feed is an actual flow at the inlet face |
| p_H = 1 bar at z = L in adsorption | step 1 top pressure | Table 3, Table 5 | pressure outlet; see [Run health](#run-health) |
| t1 = 13,772 s, t2 = 30 s, t3 = 704 s | `step[1..3].time` | Table 5 (base case) | |
| blowdown p(t) to p_L = 50 mbar | step 2 top: exponential, factor 100 over 30 s | Table 3, p. 1189 "exponential decay p(t)" (Casas et al. 2013) | **assumption**: the time constant is not stated; factor 100 over the step (τ = 6.5 s). Fig. 4b shows the drop as "almost instant". Factor 10 or 1000 moves the production, the jacket heat and the exit loading by less than 0.01 % (t4 = 9000 s, both cycles). |
| heating: bottom closed, top at p_L | step 3 | Table 3 | |
| desorption: top at p_L | step 4 top | Table 3 | |
| cycle B: bottom closed | step 4 bottom | Table 3 | |
| cycle A: steam at the bottom, pure H₂O, 95 °C | step 4 bottom flow inlet | Table 3 (u_steam, T_steam, y_steam at z = 0); Table 5 (T_s = T_H, p_s = p_L) | |
| F_s = 25 cm³/s | molar flow 4.084 × 10⁻⁵ mol/s | Table 5, base case and Sensitivity 2 | **assumption**: the volumetric flow at the inlet conditions (p_L, T_H), F_s p_L/(R T_H). The paper gives u_steam at z = 0 (Table 3) but not the reference state of F_s. |
| t4 = 30,000 s (base) | `step[4].time` | Table 5 | the sweep of `PeakProduction_BvsA` sets t4 |
| initial bed: N₂, 1 bar, 20 °C | initial conditions | not stated (the paper runs to CSS) | CSS reached in 5–7 cycles |
| CSS | `css.method` = mass-balance per component, `css.min_cycles` = 5 | p. 1185 "solved ... until a cyclic steady-state is reached"; criterion not stated | engine default tolerances |
| 10 cells | `layer[1].cells` | not stated | grid-converged: 20 and 40 cells move every compared quantity by < 0.1 % |
| T_amb = 20 °C, T_b = 37 °C, ΔH_v, c_l, c_v | the test's Eq. 19 | Eq. 19; Table 5 (T_b = 37 °C at 50 mbar) | **assumption** for the property values: c_l = 4.18 kJ/(kg K), ΔH_v(37 °C) = 2413.8 kJ/kg, c_v = 1.87 kJ/(kg K) (IAPWS-95). Not deck values. |

Two inconsistencies inside the paper are noted, not resolved:

- Table 5 gives T_b(50 mbar) = 37 °C and T_M = 42 °C; water boils at
  32.9 °C at 50 mbar (IAPWS-95). The deck uses 37 °C only in Eq. 19 (a
  1.4 % effect on Q_steam) and the printed T_M as the reference.
- The t4 range is 2000–50,000 s in the text (Sects. 3.2, 3.3) and in
  Table 5, but 500–6100 s in the captions of Figs. 5 and 6. See
  [Attribution](#step-6-attribution).

## Step 3: model form

| Item | Paper | Deck |
|---|---|---|
| Isotherms | GAB for water in relative humidity, temperature-independent constants (Eq. 6); humid Toth for CO₂ reading the adsorbed water (Eqs. 11–14) | the same forms (`gab`, `toth_humid`); p_sat(T) from CoolProp (the paper does not name its correlation; it uses Antoine's equation for T_b, p. 1191) |
| Competition | water independent of CO₂; CO₂ enhanced by adsorbed water | the same (mixing rule `none`) |
| Rate | LDF, constant k (Eq. 3) | the same |
| Dispersion, axial conduction | neglected | none |
| Thermal equilibrium | solid and gas in equilibrium (Sect. 2.1) | local thermal equilibrium |
| Energy balance | Eq. 4: (ε_t C_g + ρ_b C_s + ρ_b C_ads) ∂T/∂t − ε_t ∂p/∂t + u C_g ∂T/∂z + ρ_b Σ ΔH ∂q/∂t = −(2 h_L / R_in)(T − T_w) | the engine's balance (docs/energy-balance.md); the same terms. ΔH constant, isosteric |
| Wall | Eq. 5, lumped, h_L R_in inside and h_W R_out outside, no conduction | the engine's wall balance with zero conductivity; per unit length the same |
| Jacket | T_wf per step | ambient 20 °C (steps 1–2); heating medium 95 °C with h_m = h_W (steps 3–4) |
| Pressure drop | Ergun | Ergun |
| Gas properties | constant C_g, μ | constant C_g (C_p0 at 20 °C); CoolProp mixture viscosity |
| Numerics | finite volumes, TVD (van Leer), LSODES | finite volumes, `weno_scaled` (the engine default), IDA |
| Outlet in adsorption | p(z = L) = p_H | pressure outlet at 1 bar; backflow carries the bed-end composition (see [Run health](#run-health)) |

## Thermal energy

Eq. 17: Q = max(0, Q_ext) + Q_steam.

- **Q_ext** (Eq. 18): the test takes the net heat the 95 °C jacket gives the
  column over the heating and desorption steps, the logged medium duty
  (`StepHeatDuty::medium_heat_in − medium_heat_out` of steps 3 and 4). This is
  what the engine's `thermal_energy` KPI counts. Eq. 18 as printed adds two
  terms, jacket to wall, h_W 2π R_out (T_wf − T_w), and wall to bed,
  h_L 2π R_in (T_w − T); counting both counts the heat that crosses the wall
  twice, so the test uses the first. The second term is computed and
  reported as an attribution row.
- **Q_steam** (Eq. 19): the steam moles that enter through the desorption
  inlet times the heat to make them from liquid water at 20 °C:
  M_w [c_l (T_b − T_amb) + ΔH_v + c_v (T_H − T_b)] = 46.72 kJ/mol. The engine's
  `thermal_energy` KPI does not include it: the steam enters the deck as a
  gas stream at 95 °C, and its generation is outside the column. In cycle A
  the KPI is therefore far below the paper's Q (base case: 7.4 vs 255 MJ/kg).
  In cycle B the two agree (checked in `CycleB_Base`).
- Specific thermal energy = Q / m_CO₂, with m_CO₂ the CO₂ leaving the top in
  the desorption step. The production rate (Eq. 16) is m_CO₂ / t_cycle.

## Step 4: data

No curves. `reference_values.csv` holds the numbers printed in the text,
each with its page and sentence:

- R7, p. 1191: "showing how 90 % of its adsorption capacity in that point is
  reached, which is 2.02 mmol/g". The sentence can name 2.02 mmol/g as the
  capacity or as the loading reached. With the corrected isotherm the
  capacity at the exit at the end of adsorption is 2.05 mol/kg and the
  loading 1.85 mol/kg (90.1 % of it), so the capacity reading is the one that
  agrees with the "90 %" in the same sentence. The test asserts that reading
  and records the other without a bound.
- R5 and R6, p. 1194: the 9 % and 70 %.
- p. 1191: the heating criteria T_M = 42 °C (Table 5) and y_air < 20 %.
- p. 1194–1195: at 50 mbar, 2.45 × 10⁻⁵ kg/h "is not possible to reach ...
  without steam" (recorded, not asserted). The same paragraph says the
  triangles are at "50 and 100 mbar" while the Fig. 7 legend and the previous
  sentence put no 2.45 × 10⁻⁵ isoline at 100 mbar; the statement for 50 mbar
  is used.

## Step 5: measured errors

Linux, release build, 10 cells. Tolerances are the measured errors rounded
up.

| Case | Quantity | Simulated | Paper | Error | Bound |
|---|---|---|---|---|---|
| CycleA_Base | CO₂ capacity at the exit, end of adsorption | 2.052 mol/kg | 2.02 | 1.57 % | 2 % |
| CycleA_Base | CO₂ loading at the exit (other reading) | 1.849 mol/kg | 2.02 | 8.5 % | info |
| CycleA_Base | fraction of the exit capacity reached | 0.901 | 0.90 | 0.0011 | 0.005 |
| CycleA_Base | coldest bed temperature, end of heating | 48.3 °C | T_M = 42 °C | 6.3 K | 7 K |
| CycleA_Base | outlet y_air, end of heating | 0.0018 | < 0.20 | met | info |
| PeakProduction_BvsA | peak production, decrease of B against A | 5.59 % | 9 % | 3.4 pp | 4 pp |
| PeakProduction_BvsA | specific thermal energy at the peak, decrease of B against A | 90.0 % | 70 % | 20.0 pp | 21 pp |
| PeakProduction_BvsA | the same two over t4 ≤ 6100 s | 10.8 %, 84.8 % | 9 %, 70 % | 1.8, 14.8 pp | info |
| PeakProduction_BvsA | cycle B peak production | 2.77 × 10⁻⁵ kg/h | below 2.45 × 10⁻⁵ | 13 % above | info |

Other results (not compared): at the base case cycle A produces
1.87 × 10⁻⁵ kg/h of CO₂ (cycle B 1.83 × 10⁻⁵) at a dry-basis purity of
0.99998 (paper: > 0.996). The production peaks are at t4 = 9000 s
(A: 2.94 × 10⁻⁵ kg/h, 98.3 MJ/kg) and 10,090 s (B: 2.77 × 10⁻⁵ kg/h,
9.82 MJ/kg). CSS is reached in 5 to 7 cycles; each run takes about 1 s.

## Run health

The relative saturation of water, S = y_H₂O P / p_sat, at the gas and at the
wall temperature, largest over the cells and times of each step of the last
cycle (the measure of the `SUPERSATURATION` check, docs/run-health.md):

| Step | Cycle A base, gas / wall | Cycle B base, gas / wall |
|---|---|---|
| Adsorption | **1.149 / 1.19** (top cell, t ≈ 1.5 ms) | 0.49 / 0.49 |
| Blowdown | 0.49 / 0.49 | 0.49 / 0.49 |
| Heating | 0.49 / 0.45 | 0.49 / 0.45 |
| Desorption (steam) | 0.44 / 0.07 | 0.40 / 0.07 |

- **The steam step is silent**, as it should be: the bed is above the
  boiling point at 50 mbar by then (the coldest cell is at 48 °C at the end of
  heating), and the steam enters at 95 °C. `CycleA_Base` asserts S < 1 there.
- **The check fires in cycle A at the start of adsorption**, in cell 10 (the
  top, z = 9.5 mm), with S = 1.15 in the gas and 1.19 at the wall (run-health
  value 1.15, step "Adsorption"). At the end of desorption the top of the bed
  holds steam and CO₂ at 50 mbar and 95 °C. The adsorption step sets the top
  to 1 bar at once (Table 3), so gas flows back in through the top. An
  outlet's backflow carries the bed-end composition (docs/boundary-conditions.md,
  "Backflow through an outlet"), so the top cell is filled with steam at
  1 bar, above p_sat(95 °C) = 0.85 bar, for about 1.5 ms until the humid-air
  feed and the backflow mix it down. The value varies with t4 (1.29–1.67 over
  the sweep: a shorter desorption leaves the top cooler, so p_sat there is
  lower). In the plant,
  air at 20 °C from behind the outlet would flow back instead; the model has
  no such reservoir. With a check-valve outlet in the adsorption step (no
  backflow, the bed refills from the feed), the largest value of that step is
  0.52 / 0.56 and the run is healthy, and no compared quantity moves by more
  than 0.01 %. The threshold is not changed and the check stays on; the
  literal boundary condition of Table 3 is kept.
- Cycle B is healthy at the base case and at t4 ≥ 4000 s.

## Step 6: attribution

One factor at a time against the base deck. "Gap" is 1 − (B/A) at the peaks
over t4 (R5: production; R6: specific thermal energy). Rows marked † compare
single runs at t4 = 9000 s instead of the peaks (the peaks are within
1000 s of it in every case).

| Change | Coldest bed at end of heating | R5 gap (paper 9 %) | R6 gap (paper 70 %) |
|---|---|---|---|
| base | 48.3 °C | 5.6 % | 90.0 % |
| 20 or 40 cells | 48.3 °C | 5.6 % | 90.0 % (all quantities < 0.1 %) |
| check-valve outlet in adsorption (cycle A) | 48.3 °C | 5.6 % | 90.0 % (< 0.01 %) |
| t4 ≤ 6100 s (Fig. 5–6 captions) | – | 10.8 % | 84.8 % |
| Q_ext with the bed-side term of Eq. 18 added | – | 5.6 % | 84.8 % |
| t4 ≤ 6100 s and the bed-side term | – | 10.8 % | 77.6 % |
| F_s = 10 cm³/s (Q_ext as base) | – | 4.8 % | 78.6 % |
| F_s = 10 cm³/s and the bed-side term | – | 4.8 % | 69.4 % |
| F_s = 5 cm³/s | – | 4.2 % | 64.9 % |
| h_L = 2.25 W/(m² K) † | 44.3 °C | 8.7 % | 89.4 % |
| h_L = 1.5 W/(m² K) † | 38.1 °C | 16.1 % | 88.8 % |
| base † | 48.3 °C | 6.1 % | 89.6 % |

What the table says:

- **The heating step and R5 follow the bed-to-wall coupling.** The paper set
  t3 = 704 s as the time the column reaches T_M = 42 °C. The deck's column
  is 6 K warmer by then. With h_L lowered to 2.25 W/(m² K) it ends heating at
  44 °C and cycle B, which depends on the wall heat alone, falls 8.7 % below
  cycle A: both close to the paper. The paper's h_L was fitted to a different
  rig (Sect. 2.2.2), and its Eq. 4 coupling may differ in a factor the deck
  does not show (Table 1 labels the 0.08 m diameter R_in). The bound keeps
  the printed h_L.
- **R6 follows the steam heat, not the heat transfer.** Changing h_L moves
  the thermal gap by less than 1 pp. The paper's 70 % needs about 2.5 times
  less steam heat at the cycle A peak than the deck computes from F_s at the
  inlet conditions, or the Eq. 18 bed-side term, or the shorter t4 range
  (each closes part of the gap; F_s = 10 cm³/s with the bed-side term gives
  69 %). The paper does not give the reference state of F_s or the steam
  properties of Eq. 19, and Eq. 18 adds a term that counts the wall heat
  twice. R6 stays an open disagreement with an honest 21 pp bound.
- **The t4 range matters.** Over the range of the captions (≤ 6100 s) the
  cycle B production is still rising, and its largest value, 2.48 × 10⁻⁵ kg/h
  at 6000 s, matches the paper's statement that 2.45 × 10⁻⁵ kg/h cannot be
  reached without steam at 50 mbar. Over the text's range the deck's cycle B
  peak is 2.77 × 10⁻⁵ kg/h, at 10,090 s.

## Step 7: report

Tolerances set from the final errors (above); `validation_summary.json` and
`docs/validation.md` regenerated. Open items:

- R6: the definition of Q in the paper (reference state of F_s, Eq. 18) is
  ambiguous; a reply from the authors or their code would settle it.
- The h_L / T_M disagreement (6 K at the end of heating).
- The `SUPERSATURATION` warning at the start of adsorption in cycle A, from
  the outlet backflow composition.
- No electrical energy comparison: the deck has no fan or vacuum-pump model
  (Eqs. 20–22), and the paper prints no electrical number in the text.
