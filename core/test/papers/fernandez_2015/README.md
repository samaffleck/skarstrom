# Fernández et al. (2015) — reverse-flow catalytic combustion of lean methane (Pd monolith)

## Citation

J. Fernández, P. Marín, F. V. Díez, S. Ordóñez, *Coal mine ventilation air
methane combustion in a catalytic reverse flow reactor: Influence of emission
humidity*, Fuel Processing Technology 133 (2015) 202–209.
[doi:10.1016/j.fuproc.2015.02.005](https://doi.org/10.1016/j.fuproc.2015.02.005)
(checked on Crossref). Open access: the accepted manuscript is in the White
Rose repository, <https://eprints.whiterose.ac.uk/id/eprint/124481/>
(CC BY-NC-ND 4.0). Page, line and figure numbers below are those of that manuscript.

This is the first paper validation of the reaction models (`docs/reactions.md`).
It covers a steady catalytic bed (light-off) and a cyclic reverse-flow reactor.

## Files

- `fernandez_2015.cpp`: fixture `Fernandez2015Test`. Builds every deck from kind
  names (`deck_builder.h`) and the parameter registry. The paper's constants are
  at the top, with their Pa → bar conversions.
- `reference_values.csv`: the few comparison numbers the paper prints in the text.
- `core/data/fernandez_2015/`: the curves digitised from Figs. 2, 3, 4, 6b and 7a,
  and their provenance (`README.md` there).
- `assets/` (git-ignored): the accepted manuscript and a local text extraction.

Bundled example decks (written by the test):

- `Fernandez2015_LightOff`: the steady catalytic bed. It is the isothermal fixed
  bed of ground catalyst, dry, 1000 ppm CH₄, 450 °C, WHSV 0.98 m³(n.t.p.)/(kg min).
- `Fernandez2015_RFR_Dry`: the cyclic reverse-flow reactor at Fig. 4b (t_sw = 300 s,
  4500 ppm CH₄, dry). It has two steps, `Forward` and `Reverse`, of t_sw each, and
  three monolith layers. `RFR_Dry_Profiles` saves it after it validates the case.

## Reproduced cases

| Test | What it does | Asserted |
|---|---|---|
| `LightOff` | Isothermal light-off (Sect. 2.2): Fig. 2a (dry, WHSV 0.98) and three water series of Fig. 2b (3000, 8000, 23000 ppm H₂O, WHSV 1.22). Each point is one run. | Conversion RMSE against the figure and against the plug-flow solution of Eq. 1 |
| `RFR_Dry_Profiles` | The bench reverse-flow reactor (Sect. 2.3) at the four dry operating points of Figs. 3a, 3b, 4a and 4b: the temperature profile at mid half-cycle against the five thermocouples. | Thermocouple RMSE per case |
| `RFR_Wet_Fig6b` | 5400 ppm CH₄, 37000 ppm H₂O, t_sw = 300 s: the profiles at the beginning, middle and end of a half-cycle (Fig. 6b) with the water-inhibited rate. | Thermocouple RMSE over the 14 readable points |
| `RFR_Stability_Dry` | The 14 dry experiments of the stability map (Fig. 7a): ignited or extinguished after up to 8 h of operation. | Number of experiments misclassified; the lowest stable feed at 100 s and 600 s against Sect. 3.3 (recorded) |

The suite is in `ADSIM_PAPER_TESTS` (ctest label `paper`). It takes about 10 min:
LightOff 3 s, profiles 95 s, Fig. 6b 30 s, the stability map 7.5 min.

## Protocol status

| Step | Status |
|---|---|
| 1. Source | Done. The accepted manuscript (text, Tables 1–2, Figs. 1–7) was read in full. The paper has no SI. The published version was not compared with the manuscript. |
| 2. Provenance audit | Done ([below](#provenance)). Open: the transport correlations of the group's earlier paper (ref. [22]: Thompson et al., Chem. Eng. J. 221 (2013) 44–54, paywalled) were not available, so the engine's own closures are used and marked as deviations. |
| 3. Model-form audit | Done ([below](#model-form-audit)). Two forms differ: no gas-to-solid film mass transfer (engine issue [#347](https://github.com/samaffleck/skarstrom/issues/347); measured effect ≤ 1 K here), and the steel tube is modelled. The paper's model has no tube. |
| 4. Data | Done ([`core/data/fernandez_2015/README.md`](../../../data/fernandez_2015/README.md)). All curves are digitised; the paper prints no data tables. |
| 5. Metrics | Done ([below](#validation)). |
| 6. Attribution | Done ([below](#attribution-runs)). |
| 7. Report | Done: bounds set from the measured errors; validation page regenerated. Open: the grid ([Numerics](#numerics)). |

## Provenance

Registry paths use the deck's names. `rx = adsorbent[Pd monolith].reaction[Combustion]`
(in the light-off deck `adsorbent[Pd monolith (ground)]`).

### Kinetics and catalyst (both decks)

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| CH₄ + 2 O₂ → CO₂ + 2 H₂O | `rx` stoichiometry, kind `lhhw`, `rx.rate.reversible` = 0 | Sect. 3.2, Eq. 1 (complete oxidation) | irreversible |
| −r = k_w p_CH₄ / (1 + K_H₂O p_H₂O) | `rx.rate.order[Methane]` = 1, `rx.rate.order[Oxygen]` = 0, one denominator term on water | Sect. 3.2, Eq. 1 ("the terms corresponding to oxygen, in great excess, in the constants") | partial-pressure basis |
| k_w = 2.44 exp(−80000/RT) mol/(kg_cat s Pa) | `rx.rate.pre_exp_factor` = 2.44×10⁵, `rx.rate.activation_energy` = 80000 | Sect. 3.2, p. 7, l. 178 | Pa → bar: × 10⁵ |
| K_H₂O = 8.07×10⁻⁹ exp(67600/RT) Pa⁻¹ | `rx.rate.denominator[1].adsorption[1].pre_exp_factor` = 8.07×10⁻⁴, `.energy` = −67600, `.exponent[Water]` = 1 | Sect. 3.2, p. 7, l. 179 | Pa⁻¹ → bar⁻¹: × 10⁵. The engine's form is A exp(−E/RT), so E = −67600 |
| ΔH = −802.3 kJ/mol at 298.15 K, Kirchhoff | `rx.heat_of_reaction`, `rx.heat_mode` = `kirchhoff` | not printed in the paper | **assumption**: the standard heat of combustion of CH₄ to H₂O(g) (NIST-JANAF formation enthalpies) |
| Effectiveness 1 | `rx.effectiveness` (constant) | Sect. 3.2 (no diffusion limitation in the ground catalyst, Weisz and Carberry numbers printed); Table 1 has η but no value | **assumption** for the monolith washcoat. Thiele runs in the [attribution](#attribution-runs) |
| Kinetics per kg of whole monolith | `adsorbent[...].solid_density` = 2300 kg/m³ | Sect. 2.1–2.2: the kinetics were measured on ground monolith (cordierite + washcoat); Table 1 uses ρ_S with the same rate | the engine's rate is per kg of the solid that carries it, so the rate applies to the whole monolith solid, as in the paper |
| ρ_S 2300 kg/m³, C_p 900 J/(kg K), k 0.8 W/(m K) | `adsorbent[Pd monolith].solid_density`, `.heat_capacity`, `.thermal_conductivity` (also `adsorbent[Inert monolith]`) | Sect. 2.1, p. 4, l. 84–85 | |
| internal porosity 12 % | `adsorbent[...].particle_void_fraction` = 0.12 | Sect. 2.1, p. 4, l. 88 | |

### Light-off deck (Sect. 2.2, Fig. 2)

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| 9 mm ID | `bed.diameter` | Sect. 2.2, p. 4, l. 93 | |
| isothermal | energy balance `isothermal`, `initial.temperature` = feed temperature = T of the point | Sect. 2.2 ("isothermal fixed-bed reactor") | |
| WHSV 0.98 (Fig. 2a), 1.22 (Fig. 2b) m³(n.t.p.)/(kg_cat min) | `step[Feed].bottom[Feed inlet].molar_flow` = WHSV · W · p₀/(R · 273.15 K) | Sect. 3.2, p. 7, l. 157 and l. 173; Fig. 2 caption | **assumption**: n.t.p. = 0 °C, 1 atm |
| 50 mm bed, 10 % catalyst by mass in glass, ε_b 0.4, d_p 355 µm | `layer[Catalyst bed].*`, `adsorbent[Glass].*` (2500 kg/m³) | Sect. 2.2: ground monolith (100–250 µm) mixed with ground glass (355–710 µm) in a 0.6 m tube | **assumption**: neither the catalyst mass nor the dilution is printed. In an isothermal plug-flow bed the conversion depends only on W/F₀ (Eq. 2); the dilution keeps the cells' residence time above the reaction time (`REACTION_STIFF` on a 10 mm undiluted bed). The engine run is within 0.006 of the Eq. 1 plug-flow conversion |
| 1000 ppm CH₄ in air | feed `y[*]` | Fig. 2 caption | Fig. 2a: the four concentrations overlap (first order); the digitised series is run at 1000 ppm |
| H₂O 3000 / 8000 / 23000 ppm | feed `y[Water]` | Fig. 2b caption | |
| 20 cells, Ergun, Ruthven dispersion | `layer[Catalyst bed]` | | engine closures |

### Reverse-flow deck (Sect. 2.3, Tables 1–2)

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| 0.05 m ID | `bed.diameter` | Sect. 2.3, p. 5, l. 103 | |
| inert 0.125 m, catalyst 0.15 m, inert 0.125 m | `layer[Inert inlet].length`, `layer[Catalyst].length`, `layer[Inert outlet].length` | Sect. 2.3, p. 5, l. 104–105 | total 0.40 m, as Sect. 3.4 l. 222 |
| monolith, 390 cpsi, square channel 1.02 mm | layer kind `monolith`, `layer[*].cell_density` = 6.045×10⁵ m⁻², channel `square` | Sect. 2.1, p. 4, l. 80 | 390/0.0254² m⁻²; pitch 1.286 mm |
| washcoat 81 µm | `layer[Catalyst].washcoat_thickness` = 8.1×10⁻⁵ | Sect. 2.1, p. 4, l. 81 | |
| cordierite wall 0.104 mm | `layer[Catalyst].wall_thickness` = 1.042×10⁻⁴ | derived | p − a − 2 t_wc = 1.286 − 1.02 − 0.162 mm. The open frontal area is then a²/p² = 0.629 (paper: 0.65); the washcoat is 20 % of the cross-section, as printed |
| inert monolith: same channel, no washcoat | `layer[Inert *].wall_thickness` = 0.266 mm, `washcoat_thickness` = 0 | Sect. 2.3 ("two inert" monolithic beds) | **assumption**: the paper does not describe the inert monoliths. Same cell density and channel, same cordierite properties |
| 0.15 m/s (n.t.p.) | `step[*].*[Feed].molar_flow` = 0.01314 mol/s | Sect. 2.3, p. 5, l. 118 | 0.15 × π/4 × 0.05² × 101325/(R × 273.15). **assumption**: n.t.p. = 0 °C, 1 atm |
| feed at 20 °C | `step[*].*[Feed].temperature` = 293.15 K | Sect. 2.3, p. 5, l. 118–119 | |
| CH₄ 3600–5400 ppm, H₂O 0 or 37000 ppm, air | feed `y[*]`; O₂/N₂ = 0.21/0.79 of the rest | Figs. 3, 4, 6, 7 captions | **assumption**: dry air. 1 ppm CO₂ in the feed and the initial gas: a product starting at exactly zero stalls the integrator (`docs/reactions.md`, "Start-up of fast reactions"); it takes no part in the rate |
| t_sw = 100–600 s, both directions | `step[Forward].time`, `step[Reverse].time` = t_sw | Sect. 1, l. 42 ("time elapsed between two consecutive flow reversals") | one cycle = 2 t_sw |
| pre-heated to 400 °C | `initial.temperature`, `initial.wall_temperature` = 673.15 K | Sect. 2.3, p. 5, l. 117–118 | the bed starts in air |
| 1 atm outlet | `step[*].*.pressure` = 101325 Pa | | **assumption** (not printed) |
| LTNE, gas–solid film heat transfer | `ltne`, particle heat transfer `film` (channel Nu) | Table 1 (separate gas and solid energy balances) | engine closure (the correlations of ref. [22] were not available) |
| Taylor–Aris dispersion, channel conduction | `layer[*]` dispersion `taylor_aris`, heat dispersion `channel` | Table 1 (D_ax, k_G,ax, k_S) | **deviation**: engine closures, not ref. [22]'s |
| **steel tube 2 mm, h_i = 30 W/(m² K), h_o = 0** | `wall.thickness` = 0.002, `wall` material `ss316l`, `layer[*].internal_htc` = 30, `layer[*].external_htc` = 0 | Sect. 2.3: 316 stainless steel tube, glass wool around the beds, an oven that compensates the heat transfer through the tube ("close to adiabatic") | **deviation and assumption**. The paper's model (Table 1) has no tube. Without it the bed runs away to 1250 °C and more ([attribution](#attribution-runs)). The tube's thickness and the glass-wool coefficient are not printed: 2 mm and 30 W/(m² K) (glass wool of ~2–3 mm at k ≈ 0.06–0.1 W/(m K)) are estimates |
| 64 cells (dz = 6.25 mm), Upwind, reltol 10⁻⁷ | `layer[*].cells` = 20/24/20, `settings.advection_scheme` = Upwind, `settings.reltol` | | see [Numerics](#numerics) |
| CSS: per-component balance with the state test, up to 8 h | `css.method` = Mass Balance (Component), `cycle.number_of_cycles` = max(60, 8 h / 2 t_sw) | Sect. 2.3 ("operated until pseudo-steady state or extinction") | |

## Model-form audit

- **Rate.** Eq. 1 in the engine's `lhhw` kind, irreversible. With a dry feed the
  denominator still sees the product water. The paper says the water
  concentration is "nearly constant" and uses a pseudo-first-order constant. Its
  effect here: ≤ 4 K ([attribution](#attribution-runs)).
- **Composition the rate uses.** The engine evaluates the rate at the bulk gas
  composition. The paper's Table 1 has a solid-phase mole fraction y_S with a
  film term a K_G (y_G − y_S). The engine has no such form: issue
  [#347](https://github.com/samaffleck/skarstrom/issues/347). An attribution run
  puts the film in series with Eq. 1 as an `expression` rate
  (`RfrOptions::film`). It moves the RMSE by ≤ 0.2 K and the peak by ≤ 1 K: at
  500–550 °C the kinetic constant k' ≈ 0.06 m³/(kg s) is far below the film
  conductance k_G a_v/ρ_b ≈ 0.9 m³/(kg s). This gap does not limit the
  agreement here. It would matter for the peak temperature and the extinction
  boundary of a hotter or more active catalyst.
- **Effectiveness.** The paper uses η (Table 1) but prints no value. η = 1 in the decks.
  The engine's Thiele model (a sphere of R/3 = t_wc) gives η ≈ 1 with the
  molecular diffusivity. If the 12 nm pores are taken as Knudsen-limited
  (τ = 90 equivalent), the peak rises by 17–19 K.
- **Energy.** Gas and solid balances (LTNE) as Table 1. Solid axial conduction
  (1 − φ) k_s, channel gas conduction, film gas–solid heat transfer.
  **Deviation:** the 316 stainless tube is a separate thermal body, coupled to
  the solid through the glass wool and insulated outside. The paper's model is adiabatic with no
  tube. In the engine, an adiabatic bed with no tube does not reach a bounded state.
  The fronts in a 390 cpsi monolith are sharp (effective axial conductivity
  ≈ 0.4 W/(m K)), so the bed traps nearly all the heat of reaction cycle after
  cycle (+40 K per cycle at 300 s / 4500 ppm). The ends stay cold, so the outlet
  carries none of the heat away. The tube (k ≈ 16 W/(m K) over a 2 mm annulus:
  λA about 7× that of the bed) spreads the heat along the reactor, as the broad
  measured profiles show. The paper's own model profiles (Fig. 6b, lines) are as
  broad as the measurements. Its closures (ref. [22]) must therefore carry a
  larger axial heat dispersion than the engine's channel closures. They could
  not be checked.
- **Boundary conditions.** Danckwerts at the inlet and zero gradient at the outlet, as Table 2.
  Flow reversal by swapping the ends, as the paper.
- **Momentum.** Laminar channel flow (Hagen–Poiseuille). The paper has no momentum balance.
- **Gas.** Ideal gas, CoolProp mixture properties, ideal-gas C_p(T) (the paper
  prints no gas property values).

## Validation

Errors at the digitised points; the bounds are these values rounded up.

### Light-off (`LightOff`)

RMSE of the conversion (absolute, in conversion units):

| Series | vs experiment | vs Eq. 1 plug flow | Bounds |
|---|---|---|---|
| Fig. 2a, dry, WHSV 0.98 (13 pts) | 0.150 | 0.0057 | 0.16, 0.007 |
| Fig. 2b, 3000 ppm H₂O, WHSV 1.22 (6 pts) | 0.020 | 0.0009 | 0.023, 0.0011 |
| Fig. 2b, 8000 ppm H₂O (4 pts) | 0.0088 | 0.0008 | 0.010, 0.0011 |
| Fig. 2b, 23000 ppm H₂O (7 pts) | 0.033 | 0.0002 | 0.036, 0.0003 |

- The engine reproduces Eq. 1 (code-to-equation). The difference from the plug
  flow is the product water in the denominator (largest in the dry series) and the
  axial dispersion.
- **The printed constants match Fig. 2b, but not Fig. 2a.** With them the dry
  light-off is 40 % too fast: X = 0.457 against 0.322 at 455 °C. Sect. 3.2 fits
  the constants to the water series of Fig. 2b. Its apparent first-order
  constants are below those of Fig. 2a by about this factor. The dry curve was
  measured at a lower WHSV (0.98), so it should lie above Fig. 2b, but it lies
  below. The likely cause is the catalyst's state: Fig. 1 shows a 1.5 h initial
  deactivation. This is a disagreement inside the paper, not a model error.
  The reverse-flow decks use the printed constants.

### Reverse-flow profiles (`RFR_Dry_Profiles`, `RFR_Wet_Fig6b`)

Solid temperature at the thermocouples, mid half-cycle (Figs. 3–4), flow from
z = 0 to z = L. The thermocouples are compared with the solid temperature. The
gas differs by ≤ 1.5 K RMSE.

| Case | Cycles (CSS) | Peak T_s | Model at z = 0.050 / 0.116 / 0.200 / 0.284 / 0.350 m | Measured | RMSE | Bound |
|---|---|---|---|---|---|---|
| Fig. 3a, 600 s, 5400 ppm | 23 (yes) | 545 °C | 148 / 350 / 519 / 439 / 258 | 184 / 334 / 524 / 454 / 273 | 20.2 K | 22 |
| Fig. 3b, 100 s, 3600 ppm | 137 (yes) | 529 °C | 274 / 449 / 494 / 468 / 278 | 311 / 402 / 468 / 456 / 377 | 53.8 K | 58 |
| Fig. 4a, 300 s, 3600 ppm | 60 (no) | 469 °C | 177 / 325 / 462 / 358 / 208 | 249 / 374 / 447 / 388 / 251 | 45.8 K | 50 |
| Fig. 4b, 300 s, 4500 ppm | 28 (yes) | 530 °C | 220 / 402 / 499 / 460 / 258 | 254 / 353 / 532 / 447 / 330 | 44.7 K | 49 |
| Fig. 6b, 300 s, 5400 ppm, 37000 ppm H₂O (begin / middle / end, 14 pts) | 60 (no) | 618 °C | middle: 257 / 470 / 565 / 540 / 304 | middle: 232 / 335 / 465 / 433 / 318 | 92.7 K | 100 |

- **Dry.** The centre temperature (z = 0.2 m) is within 15–33 K in every case,
  and the hot zone is where it is measured. The ends are too cold by 30–100 K.
  The measured profiles are broader than the model's (see the tube and the grid,
  below).
- **Wet (Fig. 6b).** The model is 100 K too hot in the centre. The paper's own
  model shows the same: its Fig. 6b lines peak at about 545 °C against 465 °C
  measured. The paper puts this on the poorer temperature control in the hot
  middle of the reactor (Sect. 3.4, l. 241–244). **The 100 K is not the water
  term.** The wet-case attribution ([below](#wet-case-fig-6b)) found that:
  - the ignited model converts the methane completely (X = 0.999), so its
    profile is set by the heat released and the axial heat transport, not by
    the kinetics;
  - with the feed water removed, the profile moves by 3 K (RMSE 92.7 → 93.0 K);
  - with Eq. 1's inhibition 3× stronger, or its rate constant halved, the
    reactor goes out. No ignited state lies in between.

  So within Eq. 1 the model cannot show the 30–140 K drop that the measured wet
  profiles of Figs. 3–4 show against the dry ones. That drop needs incomplete
  conversion in the experiment, which the paper does not report, or a heat loss
  that grows with temperature. The likely causes lie outside the kinetic model:
  the rig's heat loss at the hot centre, which is the paper's explanation, and
  the tube coupling and the grid (h_i 100: 86 K; 128 cells: 115 K). The
  thermocouple positions are those of Sect. 3.4. The 100 K bound is therefore a
  **regression bound, not a claim of agreement**: it holds the current
  disagreement so that a change is seen.
- Fig. 4a and Fig. 6b stop at 60 cycles without CSS. The peak still moves by
  < 1 K per cycle there.

### Stability map (`RFR_Stability_Dry`)

**12 of 14 experiments are classified correctly** (bound: 2 misclassified).
"Stable" means a cycle CH₄ conversion above 0.5 at the end of the run, up to 8 h
of operation. Every ignited run ends above 0.9, every extinguished one at 0.00.

| t_sw | Feed | Experiment | Model (X, peak T_s) |
|---|---|---|---|
| 50 s | 1800 ppm | extinction | extinction (0.00) |
| 100 s | 1800 | extinction | extinction (0.00) |
| 100 s | 2700 | extinction | **stable** (0.92, 435 °C) |
| 100 s | 3600 / 4500 | stable | stable |
| 200 s | 3600 / 4500 | stable | stable |
| 300 s | 2700 | extinction | extinction |
| 300 s | 3800 / 4500 / 5400 | stable | stable |
| 600 s | 3600 | extinction | extinction |
| 600 s | 4500 | extinction | **stable** (0.99, 496 °C) |
| 600 s | 5400 | stable | stable |

Both misses lie on the stability boundary, and in both the model is too stable.
The paper's own model draws its boundary through the same two points (the dashed
line of Fig. 7a, ≈ 2700 ppm at 100 s and ≈ 4500 ppm at 600 s). Sect. 3.3 states
the lowest stable feeds as 5400 ppm at 600 s and 3600 ppm at 100 s. The model's
lowest stable map points are 4500 and 2700 ppm (recorded, not asserted). An
extra heat loss of the real rig would move the model's boundary up: the oven
compensates the loss, but only "close to adiabatic" (Sect. 2.3). So would a
slower catalyst, such as the dry light-off of Fig. 2a.

### Run health

Every run is free of run-health warnings, with one exception that the test
switches off: `MASS_BALANCE_STUCK` for the wet case (Fig. 6b).

The wet case does not reach CSS in 60 cycles (state change 3·10⁻⁵ and falling
slowly). Its CO₂ (product) cycle balance does not settle. It changes by up to
4·10⁻³ and changes sign from cycle to cycle, around the 0.2 % threshold. The steep
Upwind front is the likely source (not isolated). A tighter `settings.reltol` does not
remove it: at 10⁻⁷ and 10⁻⁸ the last cycles have |balance| between 10⁻⁴ and
4·10⁻³ (the value at 10⁻⁶ was 0.24 %). The warning needs five cycles in a row above the threshold,
so it appears or not with the platform's round-off. It tripped on macOS
(0.27 %), and not on Linux or Windows. The temperature profiles do not move with it.
The warning is therefore expected for this case, and the test does not check
it. The global threshold is not changed. The decks run at `reltol` 10⁻⁷.

### Numerics

The reverse-flow decks use **Upwind** advection on 64 cells. WENO (the default)
and van Leer stall with "too much work" on the steep reaction front once the bed
has ignited (engine issue
[#348](https://github.com/samaffleck/skarstrom/issues/348)). Upwind's numerical
dispersion (about u·dz/2) broadens the fronts, and the result is **not grid-converged**:

| Fig. 4b, cells per 25 mm | Peak T_s | RMSE |
|---|---|---|
| 2 (32 cells), Upwind | 493 °C | 55.3 K |
| 4 (64 cells), Upwind — the decks | 530 °C | 44.7 K |
| 8 (128 cells), Upwind | 562 °C | 49.3 K |
| 16 (256 cells), Upwind (60 cycles, no CSS) | 582 °C | 55.5 K |
| 8 (128 cells), van Leer (60 cycles, no CSS) | 606 °C | 65.0 K |

The grid-converged model is therefore about 70–80 K hotter in the centre than the
decks, and its RMSE is about 60–65 K at Fig. 4b. The 64-cell decks are kept
because the finer grids take 4–12× longer per run. This is open. A robust
higher-order scheme (#348) would let the decks run grid-converged.

### Attribution runs

One factor at a time on the final deck. Fig. 4b (300 s, 4500 ppm, dry) unless
stated. These were made with a temporary harness over `RfrOptions`. Every switch
named here is a field of `RfrOptions` in `fernandez_2015.cpp`.

| Change | Peak T_s | RMSE | Note |
|---|---|---|---|
| final deck | 530 °C | 44.7 K | CSS at cycle 28 |
| **no tube** (h_i = 0) | 1255 °C (still rising) | 497 K | the bed traps the heat: see the model-form audit |
| h_i 10 W/(m² K) | 648 °C | 93.6 K | |
| h_i 100 W/(m² K) | 510 °C | 43.7 K | |
| tube 1 mm | 651 °C | 93.0 K | |
| tube 3 mm | 491 °C | 56.8 K | |
| LTE instead of LTNE | 543 °C | 44.7 K | |
| film mass transfer in series (#347) | 530 °C | 44.5 K | 28× the run time (`expression` rate) |
| Thiele, τ = 3 (molecular D) | 530 °C | 44.3 K | η ≈ 1 |
| Thiele, τ = 90 (Knudsen-limited 12 nm pores) | 547 °C | 42.6 K | X 0.9964 |
| no water term in the rate | 528 °C | 45.2 K | the product water's inhibition |
| grid and scheme | 493–606 °C | 44.7–65 K | [Numerics](#numerics) |

#### Wet case (Fig. 6b)

| Change | RMSE (14 pts) | X | Peak T_s | Model, middle of the half-cycle (z = 0.05 … 0.35 m) |
|---|---|---|---|---|
| final deck | 92.7 K | 0.9988 | 618 °C | 257 / 470 / 565 / 540 / 304 |
| no water in the feed | 93.0 K | 0.9988 | 620 °C | 260 / 472 / 562 / 541 / 307 |
| K_H₂O × 3, × 5, × 10, × 100 | 330 K | 0.000 | 23 °C | extinguished |
| k_w × 0.6 | 95.9 K | 0.9988 | 620 °C | 256 / 471 / 574 / 542 / 303 |
| k_w × 0.3, × 0.1 | 330 K | 0.000 | 23 °C | extinguished |
| h_i 100 W/(m² K) | 86.0 K | 0.9989 | 590 °C | 269 / 462 / 560 / 514 / 299 |
| 8 cells per 25 mm | 114.7 K | 0.9988 | 659 °C | 271 / 499 / 585 / 575 / 319 |
| measured | | | | 232 / 335 / 465 / 433 / 318 |

#### Fig. 3a

Fig. 3a (600 s, 5400 ppm): final 545 °C / 20.2 K; h_i 10: 618 °C / 47.7 K;
h_i 100: 565 °C / 36.4 K; film: 546 °C / 20.2 K; Thiele τ = 90: 564 °C / 26.2 K;
LTE: 555 °C / 20.4 K.

**Why the model differs from the experiment.** The largest single factor is the
tube: its existence, its thickness and its coupling. Without the tube the
engine's adiabatic monolith cannot reproduce a bounded reactor at all. Within
the plausible range (h_i 10–100 W/(m² K), 1–3 mm), the RMSE moves between 44 and
94 K. The next is the grid (≈ 20 K of RMSE, 75 K of peak). The kinetic details
are small: the film, the effectiveness, the water term and LTE each move it by
≤ 5 K. The remaining profile errors are consistent with a reactor whose
effective axial heat transport is larger than the deck's. The measured profiles
are broader, and the measured ends are hotter.

## Open items

- The transport correlations of ref. [22] (Thompson et al. 2013) and of
  Marín et al. (AIChE J. 56 (2010) 3162), which the paper uses, were not available.
- The tube thickness and the glass-wool coefficient are estimates (they dominate
  the attribution).
- The decks are not grid-converged (Upwind, #348).
- No gas-to-solid film mass transfer in the engine (#347). It does not matter here.
- The paper-model curves of Fig. 6 (lines) are not digitised. A code-to-code
  comparison is open.
- Possible extension: the adsorption-enhanced reverse-flow reactor of the same
  group and rig (Fernández et al., Chem. Eng. J. 279 (2015) 198–206,
  doi:10.1016/j.cej.2015.04.096, open access). Its inert end sections are
  γ-alumina water adsorbent beds, which makes it a sorption-enhanced cyclic case.
