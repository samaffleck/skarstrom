# Ferru, Antunes Morgado, Bardow & Mazzotti (2026): latent-heat TVSA with direct steam heating

N. Ferru, N. Antunes Morgado, A. Bardow, M. Mazzotti, *Leveraging the phase
change of water for energy efficient direct air capture*, Chemical Engineering
Journal 535 (2026) 175574,
[doi:10.1016/j.cej.2026.175574](https://doi.org/10.1016/j.cej.2026.175574)
(CC BY 4.0). Authors and DOI checked on Crossref.

Not to be confused with Ferré et al. (2026), biogas PVSA, in
[`../ferre_2026`](../ferre_2026/).

**A model-to-model comparison.** The paper is a simulation study. Every
reference value is the paper's own model result, and the engine's condensation
model (an immobile liquid hold-up on the solid, `condensation.holdup`) is **not
validated against measured in-bed condensation**: no open dataset with measured
in-bed condensate is known.

The paper proposes the LH-TVSA cycle: steam is the direct heating agent, and
vacuum water desorption cools the bed. It simulates the full cycle with a 1-D
column model that has no condensation (Sect. 2), and then uses a second 1-D
model of a monolith channel and wall, with condensation on the solid surface
(Sect. 4), to find the threshold below which any condensate is transient (the
process "self-regulates").

## Cases

| Test | What it reproduces |
|---|---|
| `ReferenceCycle_Wadst` | The five-step cycle of Sect. 2.3 (adsorption 130 min, blowdown to 300 mbar, steam at 70 °C and 0.1 m/s, cooling to 50 mbar for 40 min, pressurisation) against Table 2, RH = 50 %: CO₂ captured, the specific and relative water loss, T_D,max and the net water loss of the text. The CO₂ isotherm is the engine's WADST form in place of the paper's CATSO (a **deviation**). |
| `ReferenceCycle_DryToth` | The same cycle with the dry Toth site only, the water-free limit of both forms. |
| `Table2_HumiditySweep` | The dry-Toth cycle at RH = 10, 50 and 90 %: the direction of the Table 2 trends (asserted) and their values (recorded), and the hold-up left at the end of desorption. |
| `Fig10_CondensationWindow` | Sect. 4.2.2: steam (RH 0.6 at 180 mbar) onto a cold 130 mm monolith with q∞ = 0.6, at x_loss = 0.5 (below the threshold) and 2.0 (above it): the condensate as a percentage of the solid pore volume, the saturation temperature behind the front and the CO₂ pulse. |
| `DISABLED_Attribution` | The one-factor runs of [Step 6](#step-6-attribution). Run it with `--gtest_also_run_disabled_tests`. |

No example deck ships from this suite. `FERRU_SAVE_DECK=<file>` saves the deck
of a reference-cycle run.

What the comparison shows:

- **Model to model, not measured.** The paper prints no measured value.
- **The condensation window agrees.** Above the threshold, the engine's
  hold-up gives the persistent film of the paper (5.8 % of the pore volume,
  paper about 6 %), the saturation temperature behind the front (57.80 °C,
  paper 57.8 °C) and the CO₂ pulse (163 mbar, paper about 160 mbar). Below the
  threshold, no condensate is left at the end of the step, as in the paper.
- **The transient pulse below the threshold does not form** with the paper's
  transport coefficients. It forms when the water uptake is slower (Step 6).
  The engine's hold-up condenses only when the gas at the solid temperature is
  supersaturated. The paper condenses on the outer surface of the wall in
  parallel with a pore-diffusion-limited uptake.
- **The full cycle is limited by the CO₂ isotherm form.** The engine has no
  CATSO isotherm, the paper's form (open issue). With WADST the CO₂ stays on the
  sorbent under steam (−94 % CO₂). With the dry site only, the CO₂ is 31 % low,
  and the specific water loss agrees to 1.2 %.

## Step 1: source

The paper (published version, CC BY 4.0, from the ETH Research Collection,
doi:10.3929/ethz-c-000798532) and its supplementary information (SI, sections
S1–S3) were read in full. Local copies are in the git-ignored `assets/`. The
supplementary video was not used. The figures were not digitised: every
reference value is a number printed in a table or in the text.

## Step 2: provenance

Registry paths are those of the deck that `FERRU_SAVE_DECK` saves; IDs are
1-based. Steps: 1 adsorption, 2 blowdown, 3 desorption, 4 cooling,
5 pressurisation.

### Reference cycle (Sects. 2.2–2.3, SI S1)

| Value | Deck parameter (registry path) | Source (table / equation / page / sentence) | Note (derived arithmetic, assumption status) |
|---|---|---|---|
| L = 1 m | `layer[1].length` | SI Table S1 "Column length 1 m"; p. 3 "a 1 m long column" | |
| A = 1 m² | `bed.width` = 1 m (square) | SI Table S1 "Column cross-sectional area 1 m²" | square shape; only the area enters |
| adiabatic | `layer[1].internal_htc` = 0, `wall.boundary` zero flux | SI Table S1 "Heat losses 0"; p. 4 "the column is modeled as adiabatic" | the wall is decoupled from the bed |
| square-channel monolith, channel 2 mm, wall 0.4 mm | `layer[1].kind` monolith, `layer[1].cell_density` = 1/(2.4 mm)², `layer[1].wall_thickness` = 0.4 mm | SI Table S5 (condensation model, "the honeycomb monoliths studied by Grossmann et al.") | **assumption** for the Sect. 2 column: Table S1 gives no channel size. Derived: open fraction (2/2.4)² = 0.694 = 1 − 592/1937 (Table S1 bed and wall densities), so the two tables agree. |
| ρ_wall = 1937 kg/m³ | `adsorbent[1].solid_density` | SI Table S1 "Density of porous wall" | the engine's solid density is the density of the porous solid (docs/model-conventions.md) |
| ε_p = 0.390 | `adsorbent[1].particle_void_fraction` | SI Table S1 (1937, 3175 kg/m³); SI Table S5 "Wall porosity 0.39" | derived: 1 − 1937/3175 = 0.390 |
| c_p = 837 J/(kg K) | `adsorbent[1].heat_capacity` | SI Table S1 "Mullite heat capacity" | the solid heat capacity per bed volume is (1 − 0.694) × 1937 × 837 = 592 × 837, as Table S1 |
| k_s = 2.28 W/(m K) | `adsorbent[1].thermal_conductivity` | SI Table S5 | used only by the structured-layer axial conduction |
| GAB water: q_m 0.351 mol/kg, c 2.73, k_G 0.867, temperature-independent | `adsorbent[1].isotherm[Water].q_m0, C0, K0` (dH_* = 0) | SI Table S3 (Grossmann et al. 2025 fit, loadings × 0.1 for the 10 % amine-alumina mass fraction) | Table S3 prints q_m already scaled. The engine kind `gab` in relative humidity with CoolProp p_sat. |
| CO₂: CATSO (Table S3) | `adsorbent[1].isotherm[CarbonDioxide]` kind `toth_wadst` | SI Table S3; the CATSO form is in Grossmann et al. 2025, Eqs. 14–18 | **deviation: the engine has no CATSO kind.** The deck uses WADST of the same paper for the same material (library entry `triamine_alumina_grossmann2025`, re-referenced values), with q_inf,dry, q_inf,wet and A × 0.1, as Ferru scale CATSO. Ferru's dry Toth is the library's dry site (q_s,0 0.117 = 1.17 × 0.1, b0 2960 kPa⁻¹, ΔH −77.8 kJ/mol, t0 0.25, α 0.19, T0 308 K). Table S3 prints χ_dry = 0.117; Grossmann Table 4 and the library have 0.49; 0.117 repeats q_s,0,dry and is taken as a misprint. Ferru print x_H2O,m = 43; Grossmann has 0.43. `ReferenceCycle_DryToth` sets q_inf,wet = 0 (dry site only). |
| ΔH CO₂ 77.8 kJ/mol | `adsorbent[1].heat_of_adsorption[CarbonDioxide]` | SI Table S3 ΔH_dry | |
| ΔH H₂O 45 kJ/mol | `adsorbent[1].heat_of_adsorption[Water]` | not stated (checked: Sects. 2.2, 4, Appendix A, SI S1–S2) | **assumption**: the library value of Grossmann et al. 2025 (average isosteric heat, p. 7170). Step 6 varies it. |
| rate: film + macropore (ε_p 0.39, τ 3), concentration basis | `adsorbent[1].kinetics[C].resistances.film/macropore`, `tortuosity`, `macropore_void_fraction`, `capacity_factor_mode` secant | SI Table S5 and SI Eqs. 1–6 (condensation model: film Sh correlation in series with pore diffusion, Eq. 26) | **assumption** for the Sect. 2 column: the paper says only "a lumped mass transfer coefficient for a linear driving force (LDF) model" (p. 3) and gives no value for it. The engine's series resistance with the laminar-channel Sh (2.976) and the slab pore term stands in for Table S5's k_i. |
| air 0.2 m/s, 25 °C, 50 % RH, 400 ppm | step 1 bottom stream | Sect. 2.3 p. 4; SI Table S2 | y_H₂O = 0.5 × 3169.9 Pa / 1 bar = 0.01585 (IAPWS-95 p_sat at 25 °C, 1 bar) |
| t_A = 130 min | `step[1].time` | SI Table S2 | |
| blowdown to 300 mbar | step 2 top: exponential, factor 100 | p. 3 "the pressure is reduced to a fixed vacuum level" | **assumption**: 60 s and the profile are not stated |
| steam 70 °C, 0.1 m/s, pure water, 300 mbar | step 3 bottom stream, top at 300 mbar | Sect. 2.3 p. 4 ("saturated steam at T_D = 70 °C, corresponding to a desorption pressure of p_D = 300 mbar"; "0.1 m s−1"); SI Table S2 | 70 °C is 0.9 K above saturation at 300 mbar (69.1 °C); the deck uses both printed values. Superficial velocity at the inlet. |
| t_D = 1200 s | `step[3].time` | **derived**: not printed for the reference cycle (SI Table S2 gives 10–75 min for the sweeps). Table 2 gives 5.7 kg/kg × 0.85 kg = 4.85 kg of water lost = 0.21 of the steam, so the steam is 23.1 kg = 1281 mol; at 0.1 m/s, 300 mbar, 70 °C over 1 m², 1.05 mol/s, that is 1218 s. The text's 4.9 kg ≈ 20 % gives 1294 s. | Step 6 varies it by ±10 % |
| cooling to 50 mbar, 40 min, linear | step 4 top, `step[4].time` | Sect. 2.3 p. 4 ("the pressure is reduced slowly"); SI Table S2 | **assumption**: the linear ramp over the step |
| pressurisation with ambient air | step 5 bottom, 60 s, linear to 1 bar | p. 3 "opening it to the atmosphere" | **assumption**: duration, end and profile not stated |
| outlet at z = 1 m in steps 2–4 | top boundaries | Fig. 2 caption "at the column outlet (z = 1)" | |
| no condensation in Sect. 2 | `condensation.holdup.enabled[Water]` = true | p. 4 "To avoid condensation, heat losses were neglected" | the hold-up is on, to show that it stays at zero |
| CSS | 15 cycles, CSS check off | p. 3 "iteratively until reaching cyclic steady state" | every output moves by < 0.01 % from 10 to 30 cycles |
| 20 cells | `layer[1].cells` | not stated | 40 cells move CO₂ by 0.2 %, the water loss by 0.06 % |

### Condensation window (Sect. 4.2, SI S2)

The same sorbent and transport, with these changes:

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| L = 130 mm | `layer[1].length` | SI Table S5 "Contactor length 130 mm" | 26 cells (5 mm) |
| q∞ = 0.6 | `adsorbent[1].isotherm[Water].q_m0` = 0.6 × 0.351 | Sect. 4.2.2, the point (RH, q∞) = (0.6, 0.6); Eq. 16 | q∞ scales the water capacity |
| x_loss = 0.5, 2.0 | `adsorbent[1].heat_capacity` = 837 (1 + x_loss) | Sect. 4.2.2 p. 12 "In this model, x_loss represents a variable heat capacity of the solid mass"; Eq. 17 | **derived** from that sentence: Q_loss = x_loss m c_p (T_s − T_0) is an extra heat sink of x_loss times the sorbent's sensible heat |
| 180 mbar | step 1 top pressure, initial pressure | p. 12 "saturated steam at 180 mbar (T ≈ 57.8 °C)" | |
| steam 69.1 °C, RH 0.6 | step 1 bottom stream temperature 342.25 K | Sect. 4.2.2 (RH = 0.6); Eq. 18 | **derived**: p_sat(T_s) = 180/0.6 = 300 mbar, T_s = 69.1 °C |
| u = 13.5 cm/s in the channel | step 1 bottom velocity 0.135 × 0.694 m/s | p. 12 "(u ≈ 13.5 cm s−1)" | the channel velocity at the inlet; the deck's is superficial |
| cold monolith: 25 °C, gas at the water and CO₂ partial pressures of 50 % RH, 400 ppm air | initial conditions | not stated (checked: Sect. 4.2, SI S2; the SI table lists transport only) | **assumption**: the state after blowdown, with loadings in equilibrium |
| local thermal equilibrium | `bed.thermal_equilibrium` lte | **deviation**: the paper resolves T_channel and T_solid (Eqs. 19c, 22d, Nu 3.095) | Step 6: LTNE changes no compared quantity by more than 0.5 % |
| condensation flux k_f (c_w − c_sat(T_s)), smooth switch (Eq. 27) | `condensation.holdup` (rate_multiplier 1) | Appendix C, Eqs. 27–28; SI Table S5 k_f,H2O = 0.032 m/s | the engine's form is the same driving force with k_c = Sh D/D_h (about 0.25 m/s at 180 mbar, 330 K). Ferru's 0.032 m/s is rate_multiplier ≈ 0.13 (Step 6). |
| t = 600 s | `step[1].time` | not stated | the front reaches the outlet at 125 s (x_loss 0.5) and 241 s (2.0) |

## Step 3: model form

| Item | Paper | Deck |
|---|---|---|
| CO₂ isotherm | CATSO (Grossmann 2025): dry and wet Toth sites with a competitive and a cooperative water term | **WADST** (no CATSO kind; issue samaffleck/skarstrom#164), or the dry site alone |
| Water isotherm | GAB in RH, constant parameters | the same (`gab`) |
| Rate | Sect. 2: lumped LDF (value not given). Sect. 4: channel film in series with pore diffusion (Eq. 26), gas-concentration basis | film + macropore series resistance, secant capacity factor (concentration basis), both sections |
| Condensation | Sect. 2: none (adiabatic, assumed below the threshold). Sect. 4: liquid film on the outer solid surface, parallel to pore uptake, Eq. 27 | immobile hold-up on the solid with the same driving force, `condensation.holdup`. The condensate does not reduce the pore volume or block the uptake, in both. |
| Thermal equilibrium | Sect. 2: LTE. Sect. 4: separate channel-gas and solid temperatures | LTE (Step 6: LTNE checked) |
| Axial dispersion, conduction | Sect. 2: axial dispersion, no axial conduction. Sect. 4: Fick in the channel and the pores, conduction in the solid | the engine's structured-layer closures (Taylor–Aris dispersion, solid conduction) |
| Pressure drop | laminar channel, Eq. 19a | laminar channel flow of the monolith layer |
| Wall | none (adiabatic) | decoupled wall (h = 0) |
| Gas properties | ideal gas; COMSOL mixture properties | ideal gas; the engine's default ideal-gas heat capacity |
| Numerics | Sect. 2: finite volumes (Casas et al.). Sect. 4: COMSOL FEM with 10 mm open regions at both ends | finite volumes, IDA |

## Step 4: data

No curves. `reference_values.csv` holds the numbers printed in Table 2 and in
the text of Sects. 2.3 and 4.2.2. The Sect. 4.2.2 values are "approximately"
values in the text, and the README says so in each note.

Two inconsistencies inside the paper, noted and not resolved:

- The caption of Table 1 says RH = 25 %, the text (Sect. 2.4) says RH = 50 %.
  The T_A = 25 °C row of Table 1 equals the RH = 50 % row of Table 2, so 50 %
  is the value used.
- The water fed with the air: the text prints 0.15 mol/s. At 0.2 m/s, 1 m²,
  1 bar, 25 °C and 50 % RH the feed holds 0.128 mol/s (recorded, not
  asserted).

## Step 5: measured errors

Linux, release build. The bounds are the measured errors rounded up.

| Case | Quantity | Engine | Paper | Error | Bound |
|---|---|---|---|---|---|
| ReferenceCycle_Wadst | CO₂ captured per cycle | 0.0477 kg | 0.85 kg | 94.4 % | 95 % |
| ReferenceCycle_Wadst | specific water loss | 63.5 kg/kg | 5.7 | 1014 % | 1050 % |
| ReferenceCycle_Wadst | relative water loss | 0.133 | 0.21 | 36.6 % | 37 % |
| ReferenceCycle_Wadst | T_D,max | 72.09 °C | 78 °C | 5.91 K | 6.0 K |
| ReferenceCycle_Wadst | net water loss | 3.03 kg | 4.9 kg | 38.2 % | 39 % |
| ReferenceCycle_Wadst | induction period | 8.6 min | about 10 min | 1.4 min | info |
| ReferenceCycle_DryToth | CO₂ captured per cycle | 0.584 kg | 0.85 kg | 31.3 % | 32 % |
| ReferenceCycle_DryToth | specific water loss | 5.63 kg/kg | 5.7 | 1.23 % | 1.5 % |
| ReferenceCycle_DryToth | relative water loss | 0.145 | 0.21 | 31.2 % | 32 % |
| ReferenceCycle_DryToth | T_D,max | 71.96 °C | 78 °C | 6.04 K | 6.1 K |
| ReferenceCycle_DryToth | net water loss | 3.29 kg | 4.9 kg | 32.9 % | 34 % |
| ReferenceCycle_DryToth | induction period | 5.7 min | about 10 min | 4.3 min | info |
| both | hold-up at the end of desorption | < 1e-18 mol/m³ | none | | asserted < 1e-3 |
| Table2_HumiditySweep | CO₂, RH 10 / 90 % | 1.108 / 0.198 kg | 1.03 / 0.73 | 7.5 / 73 % | info |
| Table2_HumiditySweep | relative water loss, RH 10 / 90 % | 0.196 / 0.089 | 0.36 / 0.14 | 45 / 37 % | info |
| Table2_HumiditySweep | T_D,max, RH 10 / 90 % | 74.4 / 69.3 °C | 91 / 71 °C | 16.6 / 1.7 K | info |
| Table2_HumiditySweep | all three trends with RH | decreasing | decreasing | match | asserted |
| Fig10, x_loss 2.0 | persistent film (mean over the depth, end) | 5.84 % | about 6 % | 0.16 pp | 0.2 pp |
| Fig10, x_loss 2.0 | condensate peak near the inlet | 8.39 % | about 12 % | 3.61 pp | 3.7 pp |
| Fig10 | bed temperature behind the front | 57.797 °C | 57.8 °C | 0.003 K | 0.01 K |
| Fig10, x_loss 2.0 | CO₂ partial pressure in the pulse | 162.9 mbar | about 160 | 1.8 % | 2 % |
| Fig10, x_loss 2.0 | CO₂ mole fraction in the pulse (wet) | 90.5 % | about 89 % | 1.5 pp | 1.6 pp |
| Fig10, x_loss 0.5 | condensate left at the end of the step | 0 | none | | asserted < 0.01 % |
| Fig10, x_loss 0.5 | transient condensate peak | 0 | about 4 % | 4 pp | info |
| Fig10, x_loss 0.5 | CO₂ partial pressure in the pulse | 161.9 mbar | about 10 | 15× | info |

Each reference-cycle run takes about 10 s (15 cycles); the window runs take
about 0.6 s each. The suite takes about 65 s.

## Run health

- **SUPERSATURATION (wall measure) fires in every reference-cycle run**, at
  9.5. The deck's wall is decoupled from the bed (the paper's column is
  adiabatic and has no wall), so it stays at 25 °C and the steam at 300 mbar
  is above its saturation pressure there. This is an artefact of the
  measure, not of the model. In the gas the largest relative saturation is
  0.90 (RH 50 %).
- **In the window case the gas measure passes 1 above the threshold**
  (x_loss 2.0: 1.033). The hold-up can grow only while the gas is
  supersaturated at the solid temperature, so a condensing run always passes
  the check's threshold of 1. LIQUID_HOLDUP fires at x_loss 2.0 too: the
  liquid fills 1.23 % of the void (the threshold is 1 %), which is the
  paper's 6 % of the solid pore volume. The paper case is above the
  threshold on purpose.

## Step 6: attribution

One factor at a time (`DISABLED_Attribution`).

Reference cycle, dry Toth, RH 50 %:

| Change | CO₂ [kg] | water loss [kg] | T_D,max [°C] | hold-up at end of desorption |
|---|---|---|---|---|
| base | 0.584 | 3.29 | 71.96 | 0 |
| ΔH_H₂O 55 kJ/mol | 0.577 | 2.82 | 72.79 | 0 |
| ΔH_H₂O 65 kJ/mol | 0.573 | 2.47 | 73.52 | 0 |
| 40 cells | 0.585 | 3.28 | 71.96 | 0 |
| t_D 1080 s / 1320 s (±10 %) | 0.581 / 0.586 | 3.28 / 3.29 | 71.96 | 0 |
| hold-up rate_multiplier 10 | 0.584 | 3.29 | 71.96 | 0 |
| WADST in place of the dry site | 0.048 | 3.03 | 72.09 | 0 |
| q∞ = 0.1 (water capacity / 10) | 0.984 | 2.21 | 69.10 | **440 mol/m³** |

Condensation window:

| Change | condensate peak | film at the end (mean) | front at the outlet |
|---|---|---|---|
| x_loss 0.5 (base) | 0 | 0 | 125 s |
| x_loss 1.0 | 1.76 % | 0.26 % | 161 s |
| x_loss 1.5 | 5.07 % | 3.01 % | 201 s |
| x_loss 2.0 (base) | 8.39 % | 5.84 % | 241 s |
| x_loss 2.0, rate_multiplier 0.13 (Ferru's k_f = 0.032 m/s) | 6.98 % | 5.83 % | 239 s |
| x_loss 2.0, rate_multiplier 10 | 8.53 % | 5.84 % | 241 s |
| x_loss 2.0, ΔH_H₂O 35 kJ/mol | 11.50 % | 8.47 % | 279 s |
| x_loss 2.0, ΔH_H₂O 55 kJ/mol | 5.31 % | 3.27 % | 204 s |
| x_loss 2.0, 52 cells | 10.63 % | 5.85 % | 244 s |
| x_loss 0.5, tortuosity 30 | 2.58 % | 0 | 124 s |
| x_loss 0.5, tortuosity 300 | 7.89 % | 0 | 121 s |
| LTNE in place of LTE (prototype runs, x_loss 0.5 and 2.0) | < 0.5 % change | < 0.5 % change | < 0.5 s |

`condensation.holdup.max_holdup` is only the LIQUID_HOLDUP threshold; it does
not enter the equations, so it changes no compared quantity.

What the tables say:

- **The film above the threshold is set by the heat balance, not the rate.**
  rate_multiplier from 0.13 to 10 moves the persistent film by less than
  0.1 pp. It follows the water heat of adsorption (ΔH_H₂O ±10 kJ/mol moves it
  by −2.6 / +2.6 pp), the value the paper does not print. The inlet peak
  follows the rate and the grid (52 cells: 10.6 %, paper about 12 %).
- **The threshold.** In the engine it lies between x_loss 0.5 and 1.0 (1.0
  leaves 0.26 %), and in the paper's dynamic model between 0.5 and 2.0
  (Fig. 8); the paper prints no closer value.
- **The transient pulse below the threshold** needs a slow water uptake: it
  appears with tortuosity 30 (2.6 %, evaporated before the end) and grows
  with 300 (7.9 %); the paper's about 4 % lies between. In the paper the
  surface film forms in parallel with a pore-diffusion-limited uptake
  (Sect. 4.2.2, p. 12), and the pores stay below saturation while the surface
  condenses. The engine's single LDF uptake with the Table S5 transport is
  fast enough that the gas at the front never supersaturates at x_loss 0.5.
- **The CO₂ pulse below the threshold** (engine 162 mbar, paper about
  10 mbar) is an open disagreement. The engine's pulse is the same at both
  x_loss values: the CO₂ desorbed at the front is pushed ahead of it and
  rolls up to the same plateau. The paper's 10 mbar pulse at x_loss 0.5 is
  narrower. The paper's CO₂ isotherm (CATSO) and its separate pore and
  channel balances can both change the roll-up. Not attributed further.
- **The cycle's CO₂ follows the isotherm form.** WADST keeps the CO₂ on the
  sorbent under steam: its wet site has no temperature dependence
  (ΔH_wet = 0, Grossmann 2025 Table 6) and is fully weighted near RH = 1, so
  heating does not release the CO₂ (0.048 kg desorbed, 0.055 kg more in the
  cooling step). CATSO has a competitive water term that the engine lacks.
  The dry site alone gives 0.584 kg; the paper's 0.85 kg needs the humid
  enhancement during adsorption without the steam penalty, which is what
  CATSO's competitive term gives.
- **The water balance follows the water physics** and does not depend on the
  CO₂ form: the specific water loss agrees to 1.2 % with the dry site, and the
  relative water loss is 31 % low at RH 50 %, with the same trend over RH.
- **T_D,max is 6 K low** and does not move much with ΔH_H₂O (+1.6 K for
  +20 kJ/mol). At RH 10 % the gap is 17 K. The paper's T_D,max rises much
  faster with drier air (91 °C at RH 10 %) than the engine's (74 °C).
  Not attributed: the paper's water heat of adsorption and its isotherm
  temperature dependence are the first suspects.
- **Condensation in the cycle.** At RH 50 % the hold-up stays at zero, as the
  paper's assumption requires. At RH 90 % the engine leaves 48 mol/m³ (0.3 %
  of the solid pore volume) at the end of desorption; the paper reports no
  condensate. With a tenth of the water capacity the cycle is far above the
  threshold (440 mol/m³ left), which agrees with the paper's statement that a
  higher water capacity tolerates more heat loss before condensing (Fig. 8).

## Step 7: report

Tolerances set from the final errors (above); `validation_summary.json` and
`docs/validation.md` regenerated. Open items:

- A CATSO isotherm kind (issue #164). The full-cycle CO₂ comparison waits for
  it.
- The water heat of adsorption and the Sect. 2 LDF coefficients are not in the
  paper. A reply from the authors would settle both.
- The transient pulse below the threshold (parallel surface condensation and
  pore uptake is not an engine form).
- The CO₂ pulse at x_loss 0.5 and the T_D,max gap at low RH.
- The wall measure of SUPERSATURATION on an adiabatic column with a decoupled
  wall, and the gas measure in any condensing run (see Run health).
