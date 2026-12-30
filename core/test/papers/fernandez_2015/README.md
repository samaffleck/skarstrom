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

The suite is in `ADSIM_PAPER_TESTS` (ctest label `paper`). Measured with other
runs sharing a 4-core machine, it took about 50 min: LightOff 3 s, profiles 6.5 min,
Fig. 6b 4.6 min, the stability map 37 min (the sum of its 14 points; they run as separate
tests, in parallel under `ctest -j`, and an aggregate test checks the count). The Upwind decks of engine 0.18 took
about 10 min. `weno_scaled` costs about 2× per cycle, and more of its runs go to
the cycle limit without CSS.

## Protocol status

| Step | Status |
|---|---|
| 1. Source | Done. The accepted manuscript (text, Tables 1–2, Figs. 1–7) was read in full. The paper has no SI. The published version was not compared with the manuscript. |
| 2. Provenance audit | Done ([below](#provenance)). Open: the transport correlations of the group's earlier paper (ref. [22]: Thompson et al., Chem. Eng. J. 221 (2013) 44–54, paywalled) were not available, so the engine's own closures are used and marked as deviations. |
| 3. Model-form audit | Done ([below](#model-form-audit)). Two forms differ: no gas-to-solid film mass transfer (engine issue [#347](https://github.com/samaffleck/skarstrom/issues/347); measured effect ≤ 1 K on the Upwind deck, likely larger on the grid-converged decks), and the steel tube is modelled. The paper's model has no tube. |
| 4. Data | Done ([`core/data/fernandez_2015/README.md`](../../../data/fernandez_2015/README.md)). All curves are digitised; the paper prints no data tables. |
| 5. Metrics | Done ([below](#validation)). |
| 6. Attribution | Done ([below](#attribution-runs)). |
| 7. Report | Done: bounds set from the measured errors on the grid-converged decks (`weno_scaled`, [Numerics](#numerics)); validation page regenerated. |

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
| 64 cells (dz = 6.25 mm), `weno_scaled`, reltol 10⁻⁷ | `layer[*].cells` = 20/24/20, `settings.advection_scheme` = `weno_scaled`, `settings.reltol` | | grid-converged within ≈ 7 K of peak: see [Numerics](#numerics) |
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
  (`RfrOptions::film`). On the Upwind deck (up to engine 0.18, peak 530 °C) it
  moved the RMSE by ≤ 0.2 K and the peak by ≤ 1 K: at 500–550 °C the kinetic
  constant k' ≈ 0.06 m³/(kg s) is far below the film conductance
  k_G a_v/ρ_b ≈ 0.9 m³/(kg s). The grid-converged decks peak at 600–715 °C, where
  k' ≈ 0.2–0.6 m³/(kg s) is of the same order as the film. So this gap can now
  limit the peak temperature, and it is a candidate for part of the remaining
  disagreement. The run was not repeated on the converged decks (the `expression`
  rate takes 28× the run time).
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
| Fig. 3a, 600 s, 5400 ppm | 26 (yes) | 590 °C | 144 / 387 / 545 / 483 / 273 | 184 / 334 / 524 / 454 / 273 | 33.8 K | 37 |
| Fig. 3b, 100 s, 3600 ppm | 144 (no) | 658 °C | 343 / 564 / 573 / 597 / 348 | 311 / 402 / 468 / 456 / 377 | 108.9 K | 118 |
| Fig. 4a, 300 s, 3600 ppm | 58 (yes) | 510 °C | 204 / 380 / 471 / 435 / 237 | 249 / 374 / 447 / 388 / 251 | 31.6 K | 35 |
| Fig. 4b, 300 s, 4500 ppm | 60 (no) | 598 °C | 251 / 462 / 533 / 531 / 291 | 254 / 353 / 532 / 447 / 330 | 64.1 K | 70 |
| Fig. 6b, 300 s, 5400 ppm, 37000 ppm H₂O (begin / middle / end, 14 pts) | 60 (no) | 715 °C | middle: 295 / 542 / 621 / 618 / 344 | middle: 232 / 335 / 465 / 433 / 318 | 148.4 K | 160 |

These are the grid-converged results (`weno_scaled` on 64 cells; [Numerics](#numerics)).
Up to engine 0.18 the decks ran Upwind on 64 cells, with RMSEs of 20.2, 53.8, 45.8,
44.7 and 92.7 K in the order of the table. **That closer agreement was partly
numerical:** Upwind's numerical dispersion (about u·dz/2) spread the heat along the
reactor, as a larger axial heat dispersion would, and held the peak 40–130 K below
the converged model. With the dispersion removed, the agreement is better only for
Fig. 4a (45.8 → 31.6 K) and worse for every other case.

- **Dry.** The centre temperature (z = 0.2 m) is within 1–24 K of the measured
  value for Figs. 3a, 4a and 4b (Fig. 3b: 105 K). The model's hot zone is a
  plateau that is too wide: the thermocouples at z = 0.116 and 0.284 m are too hot
  by up to 110 K (Fig. 3b: 140–160 K), and the ends at z = 0.05 and 0.35 m are
  mostly too cold, by up to 45 K. The measured profiles are cooler in the hot zone
  and warmer at the ends.
  Fig. 3b, the shortest switching time (100 s), is the worst case.
- **Wet (Fig. 6b).** The model is 155 K too hot in the centre (Upwind: 100 K). The
  paper's own model shows the same tendency: its Fig. 6b lines peak at about 545 °C
  against 465 °C measured. The paper puts this on the poorer temperature control in
  the hot middle of the reactor (Sect. 3.4, l. 241–244). **The gap is not the water
  term.** The wet-case attribution ([below](#wet-case-fig-6b), made on the Upwind
  deck) found that:
  - the ignited model converts the methane completely (X = 0.999), so its
    profile is set by the heat released and the axial heat transport, not by
    the kinetics;
  - with the feed water removed, the profile moves by 3 K;
  - with Eq. 1's inhibition 3× stronger, or its rate constant halved, the
    reactor goes out. No ignited state lies in between.

  So within Eq. 1 the model cannot show the 30–140 K drop that the measured wet
  profiles of Figs. 3–4 show against the dry ones. That drop needs incomplete
  conversion in the experiment, which the paper does not report, or a heat loss
  that grows with temperature. The 160 K bound is therefore a
  **regression bound, not a claim of agreement**: it holds the current
  disagreement so that a change is seen.
- **Where the remaining gap points.** Numerical dispersion is no longer part of
  the comparison. The remaining gap is in the direction of the model-form gaps
  already listed: too little effective axial heat transport and too little heat
  loss at the hot centre. The candidates are the tube estimate (its thickness and
  the glass-wool coefficient are not printed, and they dominate the
  [attribution](#attribution-runs)), the transport closures of ref. [22] that could
  not be checked, and the missing gas-to-solid film mass transfer (#347). The film
  was measured at ≤ 1 K on the Upwind deck, where the peak was 530 °C and the
  kinetic constant k' ≈ 0.06 m³/(kg s) was far below the film conductance
  ≈ 0.9 m³/(kg s) ([model-form audit](#model-form-audit)). At the converged
  600–715 °C, k' is ≈ 0.2–0.6 m³/(kg s), the same order as the film, so the film
  would now limit the rate in the hot zone. That measurement is not valid for the
  converged decks; it is open.
- Figs. 3b, 4b and 6b stop at their cycle limit without CSS (state change
  ≈ 4·10⁻⁵ against 2·10⁻⁵). The peak moves by < 1 K per cycle there.

### Stability map (`RFR_Stability_Dry`)

**11 of 14 experiments are classified correctly** (bound: 3 misclassified; 12 of
14 on the Upwind deck of engine 0.18). "Stable" means a cycle CH₄ conversion above
0.5 at the end of the run, up to 8 h of operation (at least 60 cycles). Every
ignited run ends above 0.95. Every extinguished one ends at 0.00, except 50 s /
1800 ppm, which smoulders at X = 0.07 (peak 281 °C).

| t_sw | Feed | Experiment | Model (X, peak T_s) |
|---|---|---|---|
| 50 s | 1800 ppm | extinction | extinction (0.07, 281 °C) |
| 100 s | 1800 | extinction | extinction (0.00) |
| 100 s | 2700 | extinction | **stable** (0.997, 501 °C) |
| 100 s | 3600 / 4500 | stable | stable |
| 200 s | 3600 / 4500 | stable | stable |
| 300 s | 2700 | extinction | extinction (0.00) |
| 300 s | 3800 / 4500 / 5400 | stable | stable |
| 600 s | 3600 | extinction | **stable** (0.95, 480 °C) |
| 600 s | 4500 | extinction | **stable** (0.999, 532 °C) |
| 600 s | 5400 | stable | stable |

All three misses lie on the stability boundary, and in all three the model is too
stable. The paper's own model draws its boundary through two of them (the dashed
line of Fig. 7a, ≈ 2700 ppm at 100 s and ≈ 4500 ppm at 600 s). Sect. 3.3 states
the lowest stable feeds as 5400 ppm at 600 s and 3600 ppm at 100 s. The model's
lowest stable map points are 3600 and 2700 ppm (recorded, not asserted). The
grid-converged model holds more heat in the bed than the Upwind deck did, so its
boundary moves down: at 600 s, 3600 ppm is now ignited (Upwind: extinguished). An
extra heat loss of the real rig would move the boundary up: the oven compensates
the loss, but only "close to adiabatic" (Sect. 2.3). So would a slower catalyst,
such as the dry light-off of Fig. 2a.

### Run health

Every run is free of run-health warnings, with one exception that the test
switches off: `SUPERSATURATION` for the wet case (Fig. 6b).

- **The wet feed is above saturation (open item).** The paper's feed is
  37000 ppm H₂O at 20 °C and 1 atm: p_H₂O = 3.75 kPa against p_sat(20 °C) =
  2.34 kPa, a relative saturation of 1.6 at the feed temperature. The deck uses
  the printed values (Sect. 2.3, Fig. 6 caption). The gas heats up within the
  first cells, so in the bed the largest relative saturation is 1.05, at the cold
  inlet end. The paper does not say how the humid feed was made or whether it was
  heated before the reactor. The deck input is not changed. The check is off for
  this case only. The check does not change the result: condensation (wall film
  and hold-up) is off in the decks, the default, so the vapour stays in the gas.
- **No `MASS_BALANCE_STUCK` exception is needed any more.** Up to engine 0.18 the
  cycle balance of a component was divided by the moles that entered. For the
  product CO₂ that is only the 1 ppm seed in the feed, so the generation
  quadrature's small error read about a thousand times too large. It tripped the
  warning for the wet case under Upwind, and for Figs. 3a, 3b and 4b under
  `weno_scaled`, and it kept the per-component CSS test from passing (engine issue
  [#376](https://github.com/samaffleck/skarstrom/issues/376)). The balance is now
  divided by the moles that entered plus those made. The CO₂ and CH₄ residuals are
  then both ≈ 2·10⁻⁶ of the throughput.
- The decks run at `reltol` 10⁻⁷, the value at which they were validated.

### Numerics

The reverse-flow decks use the **`weno_scaled`** advection scheme (the default) on 64 cells
([numerics](../../../../docs/numerics.md)). Plain WENO
and van Leer stall with "too much work" on the steep reaction front once the bed
has ignited (engine issue [#348](https://github.com/samaffleck/skarstrom/issues/348)):
WENO at 32 and 64 cells, van Leer at 64 cells and, for Fig. 3b and the wet case,
also at 128. `weno_scaled` runs every case on every grid. Up to engine 0.18 the
decks used Upwind, whose numerical dispersion (about u·dz/2) broadens the fronts
and is not grid-converged.

Peak solid temperature and thermocouple RMSE (Fig. 6b: 14 points) against the
grid. Cells per 25 mm 2 / 4 / 8 = 32 / 64 / 128 cells; full runs to CSS or the
cycle limit.

| Case | Upwind 32 | Upwind 64 | Upwind 128 | `weno_scaled` 32 | **`weno_scaled` 64 (the decks)** | `weno_scaled` 128 |
|---|---|---|---|---|---|---|
| Fig. 3a | 512 °C, 31.7 K | 545 °C, 20.2 K | 568 °C, 23.4 K | 578 °C, 29.9 K | **590 °C, 33.8 K** | 597 °C, 35.2 K |
| Fig. 3b | 471 °C, 76.0 K | 529 °C, 53.8 K | 584 °C, 67.9 K | 626 °C, 93.3 K | **658 °C, 108.9 K** | 663 °C, 112.0 K |
| Fig. 4a | extinguished | 469 °C, 45.8 K | 489 °C, 32.9 K | 496 °C, 31.7 K | **510 °C, 31.6 K** | 514 °C, 31.1 K |
| Fig. 4b | 493 °C, 55.3 K | 530 °C, 44.7 K | 562 °C, 49.3 K | 588 °C, 59.9 K | **598 °C, 64.1 K** | 603 °C, 64.7 K |
| Fig. 6b (wet) | 560 °C, 63.3 K | 618 °C, 92.7 K | 659 °C, 114.7 K | 701 °C, 144.9 K | **715 °C, 148.4 K** | 712 °C, 146.9 K |

- **`weno_scaled` is grid-converged within about 7 K of peak at 64 cells.** From
  64 to 128 cells the peak moves by 2–7 K and the RMSE by ≤ 3 K. It agrees with
  van Leer at 128 cells where van Leer runs (Fig. 4b 606 °C, Fig. 3a 600 °C,
  Fig. 4a 514 °C).
- **Upwind converges slowly from below.** Each doubling of the grid adds 20–60 K
  to the peak. Fig. 4b on 256 cells (60 cycles, no CSS) gave 582 °C, still 20 K
  below the converged model. At 32 cells, Fig. 4a goes out.
- **Upwind's RMSE was not a convergence trend.** It was smallest at 64 cells
  in three of the five cases (Figs. 3a, 3b, 4b), where the numerical dispersion
  happened to broaden the profile towards the measured one.
- Cost: `weno_scaled` takes about twice Upwind's time per cycle on the same grid.

### Attribution runs

One factor at a time. Fig. 4b (300 s, 4500 ppm, dry) unless stated. These were
made with a temporary harness over `RfrOptions`. Every switch named here is a
field of `RfrOptions` in `fernandez_2015.cpp`. **The tables below were made on the
Upwind deck of engine 0.18** ("final deck" = Upwind, 64 cells). The tube factors
are repeated on the grid-converged deck in [the next table](#tube-on-the-grid-converged-deck).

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

#### Tube on the grid-converged deck

Fig. 4b, `weno_scaled` on 64 cells (the decks).

| Change | Peak T_s | RMSE | Note |
|---|---|---|---|
| final deck | 598 °C | 64.1 K | 60 cycles, no CSS |
| h_i 10 W/(m² K) | 797 °C | 191 K | 60 cycles, no CSS; `STEP_RETRIES` (0.28) |
| h_i 100 W/(m² K) | 566 °C | 50.8 K | 60 cycles, no CSS |
| tube 1 mm | 798 °C | 185 K | 60 cycles, no CSS; `STEP_RETRIES` (0.29) |
| tube 3 mm | 531 °C | 46.3 K | CSS at cycle 56 |

**Why the model differs from the experiment.** Numerical dispersion is no longer
part of the comparison (Upwind's held the peak 40–130 K low and flattered the
agreement: [Numerics](#numerics)). The largest single factor is the tube: its
existence, its thickness and its coupling. Without the tube the engine's
adiabatic monolith cannot reproduce a bounded reactor at all. Within the
plausible range (h_i 10–100 W/(m² K), 1–3 mm), the RMSE of Fig. 4b moves between
46 and 191 K on the converged deck, and every change that carries more heat along
the tube brings the model closer to the data. The kinetic details were small on
the Upwind deck: the effectiveness, the water term and LTE each moved it by
≤ 5 K. The film mass transfer (#347) can matter more at the converged decks'
600–715 °C (model-form audit). The remaining profile errors are consistent with a
reactor whose effective axial heat transport is larger than the deck's, and whose
hot centre loses more heat: the measured profiles are cooler in the hot zone and
warmer at the ends. The two estimates that set this in the deck, the tube thickness and the
glass-wool coefficient, are not printed in the paper.

## Open items

- The transport correlations of ref. [22] (Thompson et al. 2013) and of
  Marín et al. (AIChE J. 56 (2010) 3162), which the paper uses, were not available.
- The tube thickness and the glass-wool coefficient are estimates (they dominate
  the attribution).
- No gas-to-solid film mass transfer in the engine (#347). It moved the Upwind
  deck by ≤ 1 K, but the grid-converged decks run hot enough for it to matter. It
  is a candidate for part of the remaining disagreement.
- The wet feed (37000 ppm H₂O at 20 °C) is above saturation as printed
  ([Run health](#run-health)). How the paper's humid feed was made is not stated.
- The kinetic and transport attribution runs (film, Thiele, LTE, water term) were
  made on the Upwind deck and not repeated on the grid-converged one.
- The paper-model curves of Fig. 6 (lines) are not digitised. A code-to-code
  comparison is open.
- Possible extension: the adsorption-enhanced reverse-flow reactor of the same
  group and rig (Fernández et al., Chem. Eng. J. 279 (2015) 198–206,
  doi:10.1016/j.cej.2015.04.096, open access). Its inert end sections are
  γ-alumina water adsorbent beds, which makes it a sorption-enhanced cyclic case.
