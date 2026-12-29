# Ward & Pini (2022) — CO₂ breakthrough on activated carbon (lab-scale rig)

## Citation

> Ward, A., Pini, R. *Integrated uncertainty quantification and sensitivity
> analysis of single-component dynamic column breakthrough experiments.*
> Adsorption 28:161–183 (2022).
> DOI: [10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z).
> Open access, CC BY 4.0.

The runs are those of the paper's ref. [5] (Pini, Joss, Hejazi 2021,
Adsorption 27:801–818).

## Files

| File | Purpose |
|------|---------|
| `ward_2022.cpp` | `Ward2022Test` fixture + reproduced breakthrough cases |
| `reference_values.csv` | numbers printed in the paper that the tests use |

Curves: [`core/data/ward_2022/`](../../../data/ward_2022/README.md).

## Reproduced cases

| Test (`Ward2022Test.*`) | Notes |
|-------------------------|-------|
| `Q50ccm`  | CO₂ adsorption at 50 cm³/min feed |
| `Q100ccm` | CO₂ adsorption at 100 cm³/min feed |
| `Q200ccm` | CO₂ adsorption at 200 cm³/min feed |
| `MTC_Invariance` | Sanity check, not a paper case: the equilibrium loading must not depend on the mass-transfer coefficient |

The paper also reports three desorption runs (pure helium at 100, 150 and
250 cm³/min after saturation; Fig. 2 right, Table 6, Table 10). They are not
reproduced (see [Open items](#open-items)).

## Source (protocol step 1)

The paper was read in full on 2026-11-29: main text, Tables 1–10,
Figs. 1–15, Appendix A (the dimensional balances A1–A6 and the groups
A7–A17) and the data-availability statement. Equations were read from the
typeset pages. The paper has no supplementary information. Its data
repository (doi:10.14469/hpc/10397) holds example MATLAB code for the
isotherm analysis only, not the breakthrough data.

**Two references: the measurements and the paper's model.** Fig. 2 shows
the measurements as open circles and the paper's fitted 1D model ("predictions
by the fitted 1D DCB model", caption) as solid lines. Until 2026-11-30 the
files in `core/data/ward_2022/` traced the solid lines, so every comparison and
the 2026-11 calibration were code to code. Now:

- `core/data/ward_2022/Qin=<flow>/`: the measured circles (digitised
  2026-11-30 by `core/data/ward_2022/digitise_fig2.py`; method, dropped
  circles and uncertainty in the [data README](../../../data/ward_2022/README.md)).
  The example decks embed these.
- `core/data/ward_2022/paper_model/Qin=<flow>/`: the paper's model lines.

The test compares with both, and the quantity names say which ("vs
experiment", "vs paper model"). The deck is still the one calibrated on the
model lines; earlier sections of this README that call the curves "the
experiment" or "measured" mean the model lines.

**Against the measurements (2026-11-30).** 50 / 100 / 200 ccm. The shipped
decks are the last row: the paper's values and model forms, nothing fitted.

| Deck | CO₂ front time error | Thermocouple RMSE | Outlet flow NRMSE |
|---|---|---|---|
| Calibrated on the model lines (until 2026-11-30) | 2.8 / 3.5 / 5.6 % | 0.89 / 1.38 / 1.48 K | 0.22 / 0.18 / 0.10 |
| Paper values, engine forms, ambient 291.4 K (Table 1) | 7.4 / 7.3 / 7.1 % | 1.47 / 2.11 / 2.24 K | 0.31 / 0.20 / 0.11 |
| Paper values, engine forms, ambient 293 K | 4.5 / 4.3 / 4.2 % | 0.87 / 1.41 / 1.27 K | 0.26 / 0.19 / 0.08 |
| Paper values and forms, ambient 293 K (2026-11-30) | 4.5 / 4.2 / 4.1 % | 0.88 / 1.41 / 1.28 K | 0.26 / 0.19 / 0.07 |
| **+ Eq. A4's sensible-heat term (`isosteric_rt_sensible`), Table 1's D_m (shipped, 2026-12-03)** | **4.7 / 5.0 / 5.9 %** | **0.65 / 0.99 / 1.00 K** | **0.26 / 0.19 / 0.10** |

With the sensible-heat term of Eq. A4 (audit item 11; engine convention
`isosteric_rt_sensible`, new in 0.19.1) the decks reproduce the paper's own
model lines: front time within 1.9 / 1.4 / 0.7 % and thermocouple RMSE
0.48 / 0.35 / 0.41 K (without the term: 1.7 / 0.7 / 1.1 % and 0.64 / 1.50 /
3.02 K).

**D_m.** Table 1 prints D_m = 0.605 × 10⁻⁵ m²/s, about a tenth of the CO₂–He
binary diffusivity at 293 K and 1 bar (Chapman–Enskog 5.86 × 10⁻⁵ m²/s), so
it looks like a misprint of 0.605 × 10⁻⁴. With the term above, the two values
compare as follows (50 / 100 / 200 ccm):

| D_m | vs measurements: front, thermocouple | vs the paper's model: front, thermocouple |
|---|---|---|
| 0.605 × 10⁻⁵ (Table 1, shipped) | 4.7 / 5.0 / 5.9 %, 0.65 / 0.99 / 1.00 K | 1.9 / 1.4 / 0.7 %, 0.48 / 0.35 / 0.41 K |
| 6.05 × 10⁻⁵ (expected) | 0.7 / 2.2 / 4.6 %, 2.00 / 1.98 / 1.12 K | 3.3 / 1.3 / 0.6 %, 1.38 / 2.11 / 1.99 K |

The printed value reproduces the paper's model lines, so the paper's
simulations used it; the decks keep it (owner decision 2026-12-03). With the
expected value the LDF coefficient of Eq. 6 is about 9 times larger and the
dispersion of Eq. 4 2–4 times larger: the fronts move closer to the
measurements and the thermocouples further away.

The simulated fronts are late in every case. The measured fronts are pinned
to about ±20 s (50 ccm) and ±40 s (100, 200 ccm) only, because no circle lies
on the steep part at 100 and 200 ccm, so the front-time errors carry about
±1.5–7 % of digitising uncertainty. The calibration on the model lines does
not improve the agreement with the measurements over the paper's own values
with a 293 K ambient.

## Provenance (rewritten 2026-11-29 from `ward_2022.cpp`)

One row per deck value of the three paper cases. Registry paths are read
from the registry source (`core/src/parameters/parameter_registry.cpp`,
`core/src/objects/model_kinds.cpp`); the layer and the adsorbent both have
ID 1 in the bundled decks. Bold rows differ from the paper's model. Since 2026-11-30
the decks use the paper's values and forms; nothing is fitted (owner decision).

| Value | Deck parameter (registry path) | Source (table / equation / page / sentence) | Note (derived arithmetic, assumption status) |
|---|---|---|---|
| CO₂ and He | the deck's components | Sect. 2, p. 164: "the CO₂/He system"; Table 1: ω₁ = 0.044, ω₂ = 0.004 kg/mol | the engine's molar masses are 44.0098 and 4.0026 g/mol |
| 0.286 m | `layer[1].length` | Table 1, L | |
| 0.0189 m | `bed.diameter` | Table 1, r_in = 0.00945 m | derived: 2 r_in |
| 3.25 mm | `wall.thickness` | Table 1, r_out = 0.0127 m | derived: r_out − r_in = 0.0127 − 0.00945 |
| 2700 kg/m³, 902 J/(kg K), 205 W/(m K) | `wall.density`, `wall.heat_capacity`, `wall.thermal_conductivity` | Table 1, ρ_w, C_p,w, K_w | the paper does not name the wall material; the values are those of aluminium |
| 0.456 | `layer[1].bed_void_fraction` | Table 1, ε | |
| 3 mm | `layer[1].particle_diameter` | Table 1, r_p = 1.5 × 10⁻³ m | derived: 2 r_p. The pellets are rods (Sect. 2); the paper's Eqs. 6–7 use sphere forms, as does the deck (default particle shape) |
| 799.6 kg/m³ | `adsorbent[1].solid_density` | Table 1, ρ_b = 435 kg/m³ and ε = 0.456 | derived: 435 / (1 − 0.456) = 799.6; with the particle void fraction 0 the bulk density is 435 kg/m³ |
| 0 | `adsorbent[1].particle_void_fraction` | Eqs. A1, A2, p. 180–181: gas holdup in the bed voidage ε only | Table 1's ε_p = 0.59 enters only Eq. 6 (row "LDF coefficient") |
| 1040 J/(kg K), 0.63 W/(m K) | `adsorbent[1].heat_capacity`, `adsorbent[1].thermal_conductivity` | Table 1, C_p,s and k_s | k_s enters only Eqs. 9–10 |
| 36.96 J/(mol K) | `fluid.adsorbed_heat_capacity[CarbonDioxide]` | Table 1, C_p,a = 840 J/(kg K); text after Eq. A6: ω_a = ω₁ | derived: 840 × 0.044 |
| constant, 36.97 and 3.362 J/(mol K) | `fluid.gas_heat_capacity_mode` = constant, `fluid.gas_heat_capacity[CarbonDioxide]`, `fluid.gas_heat_capacity[Helium]` | Table 1, C_p,g = 840 J/(kg K); Eq. A4 (ω_g C_p,g) | derived: 840 × M_i; the engine's mixture C_p is then 840 J/(kg K) at every composition |
| **mixture polynomial viscosity** | `fluid.viscosity_mode` = polynomial | Table 1: constant μ = 1.72 × 10⁻⁵ Pa s | the engine has the constant mode; it had no measurable effect in the 2026-11 calibration runs |
| **mixture polynomial gas conductivity** | none (the engine has no constant mode) | Table 1: constant k_g = 9.38 × 10⁻³ Btu/(hr ft °F) = 0.01623 W/(m K) | enters Eqs. 8–10; the engine's k_g in helium is about 9 times larger (row "Axial thermal conductivity") |
| DSL, concentration form | `adsorbent[1].isotherm[CarbonDioxide]` (kind) | Eqs. 1–3, p. 164 | Table 2 labels its site-2 rows q_s,1 and ΔU₁ by mistake; they are q_s,2 and ΔU₂ |
| q_s,1 0.418 mol/kg; b₀,₁ 2.05 × 10⁻⁶ m³/mol; −ΔU₁ 29 980 J/mol | `adsorbent[1].isotherm[CarbonDioxide].m1`, `.b1`, `.q1` | Table 2 | |
| q_s,2 6.04 mol/kg | `adsorbent[1].isotherm[CarbonDioxide].m2` | Table 2 | |
| b₀,₂ 3.32 × 10⁻⁶ m³/mol; −ΔU₂ 20 367 J/mol | `adsorbent[1].isotherm[CarbonDioxide].b2`, `.q2` | Table 2 | |
| He inert | the helium isotherm (inert), `adsorbent[1].kinetics[Helium].k` = 0 | Sect. 3.2, p. 165: "an inert non-adsorbing gas" | |
| 29 980 J/mol, `isosteric_rt_sensible` | `adsorbent[1].heat_of_adsorption[CarbonDioxide]`, `fluid.heat_of_adsorption_convention` = isosteric_rt_sensible | Eq. A4: heat (−ΔU₁ + RT) per mole adsorbed; Table 2, ΔU₁ | the engine releases −ΔU + RT + (c̃_p,g − C_p,a) T at the local state, as Eq. A4 (item 11) |
| k₁ = 4.930 / 5.257 / 5.635 1/s, constant | `adsorbent[1].kinetics[CarbonDioxide]` (constant), `.k` | Eqs. 6–7, p. 166; Table 1: τ_p, ε_p, D_m, μ, r_p; ρ = p_F ω₁/(R T_F) | the paper's formula with Table 1's constants, to 4 significant figures (`PaperLdfFormula` in `ward_2022.cpp`; a test checks the stored values against it) |
| D_L = 4 × (0.7 D_m + v_F r_p): 5.60 × 10⁻⁵ / 9.51 × 10⁻⁵ / 1.73 × 10⁻⁴ m²/s | `layer[1].dispersion` = constant, `layer[1].dispersion_coefficient` | Eq. 4 and the sentence after it, p. 165 (factor 4, fitted by the authors); Table 1: D_m, r_p, ε | v_F = Q / (π r_in² ε), the interstitial feed velocity |
| K_z = 0.09363 / 0.1038 / 0.1240 W/(m K), constant | `layer[1].heat_dispersion` = constant, `layer[1].heat_dispersion_coefficient` | Eqs. 8–10, p. 166, with Table 1's constant k_g, μ, C_p,g, k_s and ε | to 4 significant figures (`PaperAxialConductivityFormula`; checked by a test) |
| h_in 77.5 / 57.9 / 45.2 W/(m² K) | `layer[1].internal_htc` | Table 6 (fitted by the authors to their measured thermocouple) | |
| Holman: c 0.027, m 0.8, n 1/3, u 0.5 m/s | `layer[1].holman_c`, `.holman_m`, `.holman_n`, `.external_velocity` | Eq. 5 and the text after it, p. 166 | the engine takes dry-air properties at the film temperature; the paper takes Table 1's (C_p,air 1012 J/(kg K), μ_air 1.81 × 10⁻⁵ Pa s, k_air 0.0258 W/(m K), ω_air 0.029 kg/mol). The model is insensitive to h_out (Sect. 5.4; Sect. 6.3, Fig. 15) |
| **293 K** | `bed.ambient_temperature` | Table 1: T_a = 291.4 K | **assumption**, inferred from Fig. 2, not stated in the text ([Ambient and wall-end temperature](#ambient-and-wall-end-temperature)) |
| **wall ends fixed at 293 K** | wall temperature boundary condition = fixed, `wall.fixed_temperature` | Table 4, "Tight thermal contact": T_w(0) = T_w(L) = T_a | the form is the paper's; the value is the deck's 293 K, not Table 1's T_a |
| Blake–Kozeny | `layer[1].momentum_model` = BlakeKozeny | Eq. A3 | |
| 60 cells, WENO | `layer[1].cells` | Table 5: N = 30; p. 165: WENO finite volumes | a numerical choice; 60 cells are grid-converged (History, "Grid and advection scheme") |
| 1 bar, 291.4 K bed and wall, pure helium | `initial.pressure`, `initial.temperature`, `initial.wall_temperature`, `initial.y[Helium]` | Sect. 2: "an initially regenerated packed bed", regenerated with pure helium; Fig. 2: the thermocouple starts at about 291.5 K | **assumption**: the paper states no initial temperature or pressure (checked: Sect. 2, Tables 1, 4, 5, Appendix A). 291.4 K is Table 1's T_a and matches the start of Fig. 2; 1 bar is the outlet pressure of Table 4 |
| pure CO₂, 50 / 100 / 200 ccm = 8.333 × 10⁻⁷ / 1.667 × 10⁻⁶ / 3.333 × 10⁻⁶ m³/s, 293 K | `step[Feed].bottom[CO2 Inlet].y[CarbonDioxide]`, `.volumetric_flow`, `.temperature` | Sect. 2: "pure CO₂"; Table 6: f_in; Table 1: T_F = 293 K; Table 4: v̄(Z=0) = 1 | derived: ccm × 1.6667 × 10⁻⁸. The paper does not state the reference conditions of ccm; the deck takes the flow at the feed conditions |
| 1 bar at the outlet | `step[Feed].top.pressure` | Table 4: p̄(Z=1) = 1; Appendix A: p₀ = p_F = 100 000 Pa (Table 1) | |
| 3000 s | `step[Feed].time` | Table 5: t_max = 3000 s; Fig. 2 time axis | |
| thermocouple at z = 0.0715 m | the test, not the deck | Sect. 3.2, p. 166: z = L/4 | derived: 0.286 / 4 |
| t_br at y_out = 0.5; ΔT_ads = max T_tc − T_F | the test | Table 9 | |

## Model-form audit (2026-11-29)

Each item compares the paper's balances and closures (Table 3, Table 4,
Eqs. 4–10, Appendix A) with the engine docs (`docs/mass-balance.md`,
`docs/energy-balance.md`, `docs/wall-energy-balance.md`,
`docs/kinetic-models.md`, `docs/transport-correlations.md`,
`docs/model-conventions.md`) and the deck.

| # | Item | Paper | Engine and deck | Status |
|---|---|---|---|---|
| 1 | Overall mass balance | Eq. A1: gas in the bed voidage ε only, interstitial velocity v | the engine's overall balance with ε_t = ε_b (particle void fraction 0) and u = ε v | matches |
| 2 | Component balance | Eq. A2, one constant D_L | ε_b D_ax C ∂y/∂z with the constant model | matches |
| 3 | Composition boundary conditions | Table 4: Danckwerts inlet, zero gradient at the outlet | the same (Danckwerts inlet since 2026-11) | matches |
| 4 | Solid balance | Table 3 and Eq. A9: ∂q/∂t = k₁ (q* − q) | LDF | matches |
| 5 | Isotherm | Eqs. 1–3, DSL in concentration, b_i = b₀,ᵢ exp(−ΔU_i/RT) | `DualSiteLangmuirIsotherm_Concentration` | matches |
| 6 | LDF coefficient | Eq. 6: 1/k₁ = r_p/(3 k_f) + τ_p r_p²/(15 ε_p D_m), **no capacity factor**. Eq. 7: Sh = 2 + 1.1 Sc^1/3 Re_p^0.6 with Sh = 2 k_f r_p/D_m, Sc = μ/(D_m ρ), Re_p = 2 r_p ε v_F ρ/μ. D_m and μ are Table 1's constants | the `haynes` preset is the same formula (capacity factor `none`) with Wakao–Funazkri and Re on the superficial velocity (= ε v_F). The engine takes D_m from Chapman–Enskog per cell (CO₂–He: about 5.9 × 10⁻⁵ m²/s at 293 K and 1 bar) and μ, ρ from the local mixture | **differs in the inputs**. Engine k ≈ 45 1/s; Table 1's values give k₁ = 4.93 / 5.26 / 5.64 1/s (film 0.077 / 0.064 / 0.051 s, macropore 0.126 s; ρ = p_F ω₁/(R T_F) = 1.806 kg/m³). The engine's constant `molecular_diffusion_coefficient` replaces D_m in the macropore term only (the film term stays local, k ≈ 7.4 1/s). The `constant` preset with k₁ from Eqs. 6–7 per flow reproduces the paper exactly. This closes the 2026-11 note that Eq. 6 "could not be checked for the capacity factor" |
| 7 | D_m value | Table 1: 0.605 × 10⁻⁵ m²/s, used in Eqs. 4 and 6 | — | Table 1's value is close to one tenth of the CO₂–He binary diffusivity (0.6 cm²/s = 6 × 10⁻⁵ m²/s). The text does not show which value the paper's code used. The same authors' PVSA paper needed D_m × 10 in Eq. 6 to match at deep vacuum (`ward_pini_2022` in `papers.json`). **Closed 2026-12-03**: the printed value reproduces the paper's model lines ([D_m](#against-the-measurements-2026-11-30)); the decks keep it |
| 8 | Pressure drop | Eq. A3: −∂p/∂z = 150 μ (1−ε)² v / (4 r_p² ε²), i.e. Blake–Kozeny on the superficial velocity | deck: Ergun; engine option `BlakeKozeny` is exact | differs, negligible; the option exists |
| 9 | Column energy balance | Eq. A4. Inserting Eq. A1 into its gas terms gives the engine's form: (ε ρ C_p,g + ρ_b C_p,s + ρ_b ω_a C_p,a q) ∂T/∂t + u ρ C_p,g ∂T/∂z − K_z ∂²T/∂z² + (2 h_in/r_in)(T − T_w) − ρ_b [−ΔU₁ + RT + (ω_g C_p,g − ω_a C_p,a) T] ∂q/∂t = 0 | the engine's LTE balance: the same accumulation, convection, conduction (λ = K_z) and wall coupling (4 h_i/d_i = 2 h_in/r_in) terms; a pressure-work term −ε_t ∂P/∂t; heat ΔH_eff ∂q/∂t | accumulation, convection, conduction and wall coupling **match**. Pressure work: the paper has none; negligible at a constant 1 bar. Heat: **differs**, see items 10 and 11 |
| 10 | Heat of adsorption, RT term | −ΔU₁ + RT at the local T, site-1 value at every loading | 29 980 J/mol with −ΔU + RT at the local temperature (`isosteric_rt_sensible`) | matches. The site-1 choice matches |
| 11 | Heat of adsorption, composition term | (ω_g C_p,g − ω_a C_p,a) T per mole adsorbed, from Eq. A4, which puts ω_g (Eq. A6) outside the derivatives. With Table 1's values this is −33.6 (1 − y) T J/mol: zero in pure CO₂, −9.8 kJ/mol in helium at 293 K. In a constant-pattern front, where the uptake is spread evenly over y, the mean is about −4.9 kJ/mol, about 15 % of the heat | no such option. The `internal_energy` convention adds (C_p,i − C_p,a) T with the adsorbing component's own gas heat capacity, not the mixture's, so it does not depend on the composition | **matches** since 2026-12-03 with the `isosteric_rt_sensible` convention; with it the decks reproduce the paper's model lines to 0.35–0.5 K, so the paper's code had the term |
| 12 | Inlet energy condition | Table 4: ∂T̄/∂Z = −v̄ Pe (T̄_F − T̄) at Z = 0, with the mass Péclet number Pe = v₀ L/D_L (Eq. A8) | the inlet face carries the feed enthalpy exactly, with no conduction across it | differs: the paper uses D_L where an energy Danckwerts condition has the thermal diffusivity. Minor: the feed (293 K) and the initial bed (291.4 K) differ by 1.6 K. No engine option |
| 13 | Outlet energy condition | Table 4: zero gradient | the same | matches |
| 14 | Axial thermal conductivity | Eqs. 8–10 with Table 1's constant k_g, μ and C_p,g | `yagi_kunii` (the engine's Krupiczka stagnant term, Eqs. 9–10, plus 0.75 k_g Pr Re_p) with the local mixture k_g and μ | the form **matches**; the input k_g **differs**. Ahead of the front (helium) the engine's K_z is about 3 times the paper's. Table 1's values give K_z = 0.0936 / 0.1038 / 0.1240 W/(m K), which the `constant` model reproduces |
| 15 | Axial dispersion | Eq. 4 × 4, constant per run | constant per flow, × 3.75 | the form matches; the factor is calibrated |
| 16 | Wall energy balance | Eq. A5, annular wall with axial conduction, h_in, h_out | the engine's wall balance (4 d_i h_i/(d_o² − d_i²) = 2 r_in h_in/(r_out² − r_in²)) | matches |
| 17 | Wall ends | Table 4: T_w = T_a at both ends | fixed wall-end temperature | the form matches; the value differs (293 K) |
| 18 | Outside heat transfer | Eq. 5 with Table 1's air properties | Holman with dry-air properties at the film temperature | the form matches; the properties differ slightly; insensitive (Sect. 5.4) |
| 19 | Gas properties | all constant (Table 1) | C_p,g constant as in the paper; μ and k_g mixture polynomials; D_m Chapman–Enskog | differs (items 6, 14; μ has no measurable effect) |
| 20 | Carrier and initial gas | helium | helium | matches |
| 21 | Dead volumes, sampling lines | none in the model (Tables 3, 4) | none | matches |

## Ambient and wall-end temperature

- The paper's text gives T_a = 291.4 K (Table 1) and holds the wall ends at
  T_a (Table 4). T_F = 293 K is the feed temperature (Table 1). No sentence
  sets the ambient or the wall ends to 293 K, and the paper states no
  initial bed temperature.
- 293 K is therefore not justified by the text. It is justified by Fig. 2.
  The paper's own model line (the digitised curves) starts at about 291.5 K
  and ends at 292.9–293.0 K at 3000 s at all three flows. The measured
  circles end at about 292.8–294 K.
- With the wall ends held at 291.4 K, a model of this column cannot end at
  293 K. The wall conducts about 0.3 W/K to each end, against about
  0.005 W/K of feed heat-capacity flow at 200 ccm, so the bed behind the
  front settles at the wall-end temperature. The engine shows this (History,
  "Calibration"). So the paper's model most likely ran with T_a = T_F = 293 K
  (for example T̄_a = 1 in its non-dimensional form) and started from
  291.4 K. This is an inference from Fig. 2. The deck keeps 293 K as a
  labelled assumption.

## Temperature rise and the Table 10 intervals

- The digitised paper-model lines give ΔT_ads = 6.41 / 13.05 / 20.28 K
  (maximum minus T_F). Table 10's 95 % intervals are [7.36, 9.53],
  [12.9, 17.2] and [20.0, 27.2] K. The paper's nominal model is below its own
  interval at 50 ccm and at the lower edge at 100 and 200 ccm. The
  measured circles peak at about 299.5 / 307.8 / 314.0 K (read off the
  figure, about 6.5 / 14.8 / 21.0 K), so the 50 ccm measurement is also
  below its interval.
- The paper does not comment on this. The reason is in its method: Table 10
  propagates the posterior distributions of Sect. 5.2, not the nominal fit.
  The posterior means of h_in (Table 8: 70.7 / 52.8 / 36.1 W/(m² K)) are
  9–20 % below the nominal fit of Table 6 (77.5 / 57.9 / 45.2), and a lower
  h_in gives a higher peak. Sect. 5.3 gives a relative uncertainty of
  ±12.8 % at 50 ccm. So the intervals are centred above the nominal model.
- The Table 10 intervals are context, not a reference for ΔT_ads. The
  test records them with `Info` only.

## Outlet flow and other data in the paper

- Fig. 2, bottom-left panel, shows the outlet volumetric flow f_out in ccm
  (0–200 ccm, 0–3000 s), model line and measured circles. The digitised
  files hold the model line in m³/s. The paper gives no reference conditions
  for ccm. The model plateau equals f_in, with pure CO₂ at the outlet at
  1 bar and about 293 K, so f_out is the volumetric flow at the outlet. The
  matching engine quantity is the logged face variable
  `VOLUMETRIC_FLOW_RATE` (u A) at the top face, in m³/s at the local outlet
  temperature and pressure. It is not compared yet.
- The paper reports three desorption runs (Fig. 2 right; Table 6: h_in
  77.6 / 66.8 / 52.6 W/(m² K) at 100 / 150 / 250 ccm; Table 10: t_regen,
  ΔT_des, Q_regen). Its own model describes the desorption temperatures
  poorly (Sects. 5.2 and 5.4). Not reproduced.
- The internal adsorption profiles of ref. [5] (X-ray CT) appear only as
  model intervals (Figs. 8, 10). There is nothing to compare.

## Open items

1. **Ambient 293 K and initial 291.4 K** are assumptions inferred from
   Fig. 2 ([Ambient and wall-end temperature](#ambient-and-wall-end-temperature)).
2. **Inlet energy condition** (audit item 12). No engine option; expected
   to be minor.
3. **Desorption runs** (Fig. 2 right; 100 / 150 / 250 ccm) not reproduced.
4. **Viscosity and gas conductivity** are the engine's mixture values where
   the paper's are constants (provenance rows). The conductivity enters
   only K_z, which is now the paper's constant; the viscosity enters only
   the pressure drop, which is negligible.

Accepted by the owner (2026-12): these items; the paper is on the Reproduced
Figures page.

Closed 2026-12-03: the composition (sensible-heat) term of Eq. A4 is an
engine convention, `isosteric_rt_sensible`, and the decks use it; D_m is
Table 1's printed value, which the paper's simulations used (above).

Closed 2026-11-30: the measured circles are digitised and compared, with the
outlet flow; the decks use the paper's values and model forms (LDF from
Eqs. 6–7, K_z from Eqs. 8–10, Blake–Kozeny, −ΔU + RT at the local
temperature, q_s,2 = 6.04 mol/kg, the factor 4, Table 6 h_in); the 2026-11
calibration (fitted to the model lines) is dropped.

## Validation

The tests compare the simulation with the digitised curves using the helpers
in `../../fixtures/validation_metrics.h`; the published numbers they use are
in [`reference_values.csv`](reference_values.csv) (each with its table /
figure / page). Every tolerance is the measured error rounded up, with the
measured value in a comment next to it. Results of the last run:
[validation page](../../../../docs/validation.md#ward-2022)
(generated from `../validation_summary.json`).

- Against the measurements, with the paper's values and forms (nothing
  fitted): the CO₂ front is 4.1–4.5 % late at all three flows, the
  thermocouple RMSE is 0.88–1.41 K and the outlet-flow NRMSE 0.07–0.26. The
  measured fronts are pinned only to about ±20–40 s by the digitised circles.
- Against the paper's model lines: front 0.7–1.7 %, thermocouple RMSE
  0.64–3.02 K (open item 1).

## History

The sections below record the history of the decks, oldest first. Their
numbers are the results at the time. Read with the 2026-11-29 audit:

- "experiment", "measured" and "measurement" mean the digitised curves,
  which are the paper's model lines (Fig. 2), not the measurements;
- the provenance table of the 2026-10-31 audit (in the git history of this file) is replaced by the one above;
- Eq. 6 has been checked: it has no capacity factor (audit item 6).

### Attribution runs (2026-10-31)

One model-form change at a time on the bundled decks (Python, same engine),
against the digitised experiment. NRMSE of the outlet CO₂ curve; the front
time where y_out = 0.5 (Table 9's t_br); the thermocouple RMSE; ΔT_ads per
Table 9 (measured: 13.1 K at 100 ccm, 6.4 K at 50, 20.3 K at 200).

| Variant (100 ccm) | y NRMSE | t_br sim / exp [s] | T RMSE [K] | ΔT_ads sim [K] |
|---|---|---|---|---|
| deck before the audit (air, Ruthven D_m 1.6e-5, 29.98 kJ/mol, zero-flux wall ends, Kozeny–Carman) | 0.379 | 1182 / 1259 (−6.1 %) | 4.24 | 24.9 |
| + paper's dispersion (Eq. 4 × 4, D_m 0.605e-5) | 0.400 | 1150 / 1259 (−8.6 %) | 3.66 | 15.1 |
| + −ΔU₁ + RT | 0.383 | 1169 / 1259 (−7.1 %) | 4.98 | 26.3 |
| + helium carrier | 0.378 | 1183 / 1259 (−6.1 %) | 3.97 | 23.9 |
| + wall ends at T_a (Table 4) | 0.368 | 1324 / 1259 (+5.1 %) | 3.30 | 22.8 |
| + Ergun | 0.383 | 1169 / 1259 (−7.1 %) | 4.55 | 25.0 |
| all five (the paper's model) | **0.129** | **1280 / 1259 (+1.6 %)** | **2.65** | **13.2** |

| Variant | 50 ccm: y NRMSE, t_br error, T RMSE, ΔT_ads | 200 ccm: y NRMSE, t_br error, T RMSE, ΔT_ads |
|---|---|---|
| deck before the audit | 0.382, −4.3 %, 2.64 K, 14.4 K | 0.336, −4.6 %, 5.24 K, 31.6 K |
| paper's dispersion + wall ends at T_a | 0.185, +1.9 %, 1.42 K, 5.4 K | 0.132, +1.7 %, 3.87 K, 21.6 K |
| all five | 0.184, +1.9 %, 1.38 K, 5.6 K | 0.029, +0.1 %, 5.50 K, 22.9 K |

Two forms carry the result: the paper's (fitted) dispersion coefficient halves
the temperature rise and brings it inside the paper's 95 % interval, and the
wall ends held at ambient move the front from 4–6 % early to 1–2 % late. The
carrier gas, the RT term in the heat and the pressure-drop constant are
each worth less than 1 % in the front time. The heat-of-adsorption
explanation recorded before the audit (that a single site-1 value "heats the
bed more") was wrong: the paper's own model uses that value plus RT.

The decks now use all five forms, i.e. the paper's model; the remaining
error (the table's last rows) is the engine-vs-paper-model difference plus
the digitising error of the curves.

### Danckwerts inlet fix (2026-11)

The inlet face of the bed used to let axial dispersion carry CO₂ into the bed
on top of the feed, eb·D·C·(1 − y₁)/Δz with the ghost cell at the feed's
y = 1. With the paper's (×4) dispersion coefficient that is about 2 % of the
fed CO₂ at 50 cm³/min (the per-step component balance against the stream log
was off by 2.1 %), which the stream log and the breakthrough indicators never
saw. The inlet is now Danckwerts (the face carries exactly the feed's
u·C·y_in), so the bed holds the same capacity but is fed less CO₂ and the
front arrives later:

| Case | front time sim / exp [s], before → after | y NRMSE, before → after | T RMSE [K], before → after |
|---|---|---|---|
| 50 ccm | 2623 → 2682 / 2574 (+1.9 % → +4.2 %) | 0.184 → 0.332 | 1.19 → 1.18 |
| 100 ccm | 1280 → 1301 / 1259 (+1.7 % → +3.3 %) | 0.129 → 0.244 | 2.06 → 1.18 |
| 200 ccm | 591.7 → 599.8 / 591.1 (+0.1 % → +1.5 %) | 0.029 → 0.120 | 4.01 → 2.76 |

The temperature fit improves (the inlet energy balance now carries exactly
the feed enthalpy, with no conduction across the inlet face), the front-time
and curve fits get worse: part of the previous agreement came from the
unaccounted CO₂. The front-time and NRMSE tolerances were re-measured
accordingly (see `ward_2022.cpp`). At 100 ccm ΔT_ads is now 12.89 K, just
below the paper model's 95 % interval [12.9, 17.2] K (informational metric).

### Gas heat capacity as in the paper (2026-11)

Table 1 gives one constant heat capacity, 840 J/(kg K), for the CO₂/He gas and the adsorbed phase. The deck now uses the constant gas heat capacity mode with 840 J/(kg K) for each component, converted with its own molar mass (CO₂ 36.97, He 3.362 J/(mol K)). The two differ by a factor of 11 per mole, but the engine forms the mixture's heat capacity per kilogram as Σ y_i C_p,i / Σ y_i M_i, so every CO₂/He mixture has exactly the paper's 840 J/(kg K). Before, the default ideal-gas C_p0(T) (He 20.8 J/(mol K), i.e. 5193 J/(kg K)). Changes: Q200 front-time error 1.724 → 1.735 % (bound 1.8 %), outlet NRMSE 0.1402 → 0.1410 (bound 0.17), thermocouple RMSE 2.58 → 2.56 K; Q50 and Q100 move by less than 0.002 K and 0.0001 in NRMSE. No bound changed. All papers' settings: [../README.md](../README.md#gas-heat-capacity-per-paper).

### Grid and advection scheme (2026-11-04)

The decks keep their 60 cells and now run WENO, the engine's default then (`weno_scaled`
since 0.27), instead
of first-order upwind. A grid study (10-160 cells, Richardson extrapolation;
[Numerics](../../../../docs/numerics.md#advection-schemes)) found the CO2
half-feed time within 0.5 % of its grid limit on about 23 WENO (40 upwind)
cells, so 60 are converged. The outlet curves are sharper than the digitised
measurements: every outlet NRMSE rose by about 0.02 and Q200's passed its
bound (0.14 → 0.17); the front times moved by 0.1-0.3 % (later), and the
temperature rises at the thermocouple moved 0.4-0.9 K towards the
experiment. Before: upwind; after: WENO; both on 60 cells (bold: changed
bound).

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| Q100ccm | outlet y_CO2 | 1.00 | 0.2427 | 0.2645 | 0.2427 → 0.2645 | 0.29 |
| Q100ccm | CO2 front time (y_CO2 = 0.5) | 1258.95 | 1300.35 | 1303.77 | 0.03289 → 0.0356 | 0.039 |
| Q100ccm | thermocouple T at z = 0.0715 m | 0 | 1.18 | 1.15 | 1.178 → 1.147 | 2.4 |
| Q100ccm | breakthrough time (y_CO2,out = 0.5) | 1249.50 | 1300.35 | 1303.77 | 50.85 → 54.27 | – |
| Q100ccm | temperature rise at z = 0.0715 m | 15.05 | 12.90 | 13.65 | 2.15 → 1.40 | – |
| Q200ccm | outlet y_CO2 | 1.00 | 0.1194 | 0.1404 | 0.1194 → 0.1404 | **0.14 → 0.17** |
| Q200ccm | CO2 front time (y_CO2 = 0.5) | 591.08 | 599.74 | 601.28 | 0.01466 → 0.01726 | 0.018 |
| Q200ccm | thermocouple T at z = 0.0715 m | 0 | 2.76 | 2.57 | 2.759 → 2.574 | 4.6 |
| Q200ccm | breakthrough time (y_CO2,out = 0.5) | 575.00 | 599.74 | 601.28 | 24.74 → 26.28 | – |
| Q200ccm | temperature rise at z = 0.0715 m | 23.60 | 22.54 | 23.43 | 1.06 → 0.17 | – |
| Q50ccm | outlet y_CO2 | 1.00 | 0.332 | 0.3521 | 0.332 → 0.3521 | 0.39 |
| Q50ccm | CO2 front time (y_CO2 = 0.5) | 2573.62 | 2681.75 | 2689.05 | 0.04201 → 0.04485 | 0.049 |
| Q50ccm | thermocouple T at z = 0.0715 m | 0 | 1.18 | 1.24 | 1.177 → 1.243 | 1.4 |
| Q50ccm | breakthrough time (y_CO2,out = 0.5) | 2540.50 | 2681.75 | 2689.05 | 141.25 → 148.55 | – |
| Q50ccm | temperature rise at z = 0.0715 m | 8.45 | 5.42 | 5.85 | 3.03 → 2.60 | – |

### Calibration (2026-11, dropped 2026-11-30)

The calibration below was fitted to the paper's model lines (digitised by
mistake as the measurements). It is kept as history; the decks no longer
use it.

After the steps above the decks used the paper's model with the paper's values,
and the CO2 front still arrived 1.7-4.5 % late (most at 50 ccm), with an
outlet NRMSE of 14-35 % and a thermocouple RMSE of 1.15-2.56 K. A recheck of every
deck value against Tables 1, 2, 4, 5 and 6 found no transcription error. The
equations of the paper (Eqs. 4-10, Appendix A) were not available in readable
form for this recheck. The only remaining difference was the particle density,
which the decks rounded to 799 kg/m³ (Table 1 gives 435 / 0.544 = 799.6).

The measured thermocouple gives the cause. It reads 291.5 K at the start (Table
1's ambient, 291.4 K), but after the front it settles at about 293 K, the feed
temperature, and stays there to the end of the run. With the wall ends held at
291.4 K (Table 4), the simulated bed cools to 291.4 K behind the front. A cooler
bed holds more CO2, so the front arrives late, and most at the lowest flow,
where the bed has the most time to cool. Insulated wall ends (zero flux) do not
fix this: the bed then keeps its heat and the front arrives 5-10 % early.

The decks are now calibrated. A weighted least-squares fit (scipy
`least_squares`; residual weights 0.03 in y and 0.5 K, the assumed digitising
error) to the outlet y_CO2 and thermocouple points of all three flows together
gave these values. The ambient temperature was set to 293 K from the measured
thermocouple, not fitted.

| Value | Calibrated (± 1 σ of the fit) | Paper |
|---|---|---|
| Ambient and wall-end temperature | 293 K (set) | 291.4 K (Table 1) |
| q_s,2 | 5.89 ± 0.01 mol/kg | 6.04 mol/kg (Table 2); 95 % interval 5.64-6.42 (Table 7) |
| Factor on Eq. 4 | 3.75 ± 0.12 | 4 (Sect. 3.2, itself fitted to the outlet curves) |
| h_in, 50 / 100 / 200 ccm | 97.3 ± 6.6 / 81.5 ± 2.4 / 69.0 ± 1.1 W/(m² K) | 77.5 / 57.9 / 45.2 W/(m² K) (Table 6, fitted) |

The rate model keeps the engine's Haynes coefficient (no capacity factor, the
mixture's molecular diffusivity, tortuosity 3). The coefficient is about 40 1/s,
so the bed is close to equilibrium. A fit with the capacity factor rho_p q*/c
and the constant D_m of Table 1 in the coefficient (about 0.15 1/s) gave an
almost equal fit (total cost 267 against 314). Eq. 6 of the paper could not be
checked for the capacity factor, so the decks do not use it. A constant gas
viscosity (Table 1: 1.72e-5 Pa s) had no measurable effect on the fit; the
decks keep the engine's viscosity model, which keeps the 320-cell outlet in the
regime that `FineGridBreakthrough` tests.

One change at a time on the decks before the calibration (Python, the same
runs as the paper test; front-time error, outlet NRMSE and ΔT_ads per Table 9;
measured ΔT_ads 6.4 / 13.1 / 20.3 K):

| Variant | 50 ccm | 100 ccm | 200 ccm |
|---|---|---|---|
| decks before the calibration | +4.5 %, 35.2 %, 5.9 K | +3.6 %, 26.5 %, 13.7 K | +1.7 %, 14.1 %, 23.4 K |
| particle density 799.6 only | +4.6 %, 35.5 %, 5.9 K | +3.6 %, 26.9 %, 13.7 K | +1.8 %, 14.7 %, 23.4 K |
| ambient and wall ends at 293 K only | +1.6 %, 16.1 %, 7.4 K | +0.7 %, 5.1 %, 15.1 K | −1.0 %, 9.0 %, 24.3 K |
| q_s,2 5.89 only | +2.3 %, 22.2 %, 5.9 K | +1.4 %, 11.1 %, 13.6 K | −0.3 %, 4.2 %, 23.3 K |
| factor 3.75 on Eq. 4 only | +4.6 %, 36.2 %, 6.1 K | +3.7 %, 27.5 %, 14.1 K | +1.8 %, 15.1 %, 23.8 K |
| h_in 97.3 / 81.5 / 69.0 only | +4.8 %, 36.5 %, 4.8 K | +4.8 %, 31.9 %, 11.3 K | +5.2 %, 29.3 %, 19.5 K |
| ambient + q_s,2 | −0.5 %, 5.4 %, 7.4 K | −1.4 %, 12.4 %, 15.1 K | −3.0 %, 21.3 %, 24.2 K |
| all (the calibrated decks) | +0.0 %, 2.8 %, 6.7 K | −0.0 %, 2.7 %, 13.1 K | +0.4 %, 3.9 %, 20.9 K |

The ambient temperature carries most of the front-time correction, and q_s,2
the rest. The larger h_in then takes the excess heat out of the bed at the
higher ambient, and the dispersion factor sets the front width.

The fit is reproducible with the calibration API: `examples/calibrate_ward_2022.py`
(`skarstrom.calibrate`, the same cases, datasets, weights and parameters, from the
paper's values) gives q_s,2 5.89 ± 0.01 mol/kg, the factor 3.74 ± 0.12 and h_in
96.7 ± 6.7 / 81.6 ± 2.4 / 69.0 ± 1.1 W/(m² K), within 0.1 σ of the table above and
with the same standard errors. Its estimate has a slightly lower objective than the
rounded values above (S = 639.9 against 642.9), mostly from q_s,2 = 5.894 before
rounding.

Results of the paper test (the decks as shipped):

| Case | Front-time error, before → after | Outlet NRMSE, before → after | Thermocouple RMSE [K], before → after |
|---|---|---|---|
| 50 ccm | +4.49 % → +0.021 % | 0.352 → 0.0276 | 1.243 → 0.181 |
| 100 ccm | +3.56 % → +0.019 % | 0.265 → 0.0272 | 1.147 → 0.675 |
| 200 ccm | +1.73 % → +0.40 % | 0.141 → 0.0389 | 2.555 → 1.403 |

The tolerances are re-measured (front-time bounds with a floor of 0.2 %).

Limits:

- The calibration is fitted to the same digitised curves that the test compares
  with, so this is a calibration, not an independent validation. The raw data of
  ref. [5] would allow an independent check.
- At 200 ccm the simulated bed cools slightly too fast just after the
  temperature peak. ΔT_ads at 50 ccm (6.7 K) is below the paper model's 95 %
  interval [7.36, 9.53] K, as is the measured rise (6.4 K).
- The adsorbent library entry `activated_carbon_ward2022` keeps the published
  Table 2 isotherm (q_s,2 6.04 mol/kg). It is no longer deck-checked against
  `Ward2022_Q50ccm`.
