# Haghpanah et al. (2013) — four-step CO₂/N₂ PVSA on zeolite 13X

The four-step pressure–vacuum swing cycle for post-combustion CO₂ capture
(pressurisation with feed, high-pressure adsorption, forward blowdown, reverse
evacuation) of Haghpanah et al. (2013). It is checked against the paper's own
results and against the independent re-implementation of the same model by
Glover et al. (2026), which also gives the dominant multiplier of the cycle map
at a benchmark design.

## Citation

> R. Haghpanah, A. Majumder, R. Nilam, A. Rajendran, S. Farooq, I.A. Karimi,
> M. Amanullah. *Multiobjective Optimization of a Four-Step Adsorption Process
> for Postcombustion CO₂ Capture Via Finite Volume Simulation.* Ind. Eng. Chem.
> Res. 52 (2013) 4249–4265. DOI: [10.1021/ie302658y](https://doi.org/10.1021/ie302658y)

> A. Glover, M. M. Papathanasiou, R. Pini. *Accelerating Simulation and
> Optimisation of Cyclic Adsorption Processes with Differentiable Programming.*
> arXiv:2606.21523 (2026).

Isotherm: the fit of Krishnamurthy, Haghpanah, Rajendran and Farooq (APCChE
2012 conference), as cited by Haghpanah et al. (2013), ref. 38, and printed in
their Table 2.

## Files

| File | Purpose |
|------|---------|
| `haghpanah_2013.h` | `Haghpanah2013Test` fixture; `BuildHaghpanah` builds the whole deck for one design |
| `haghpanah_2013.cpp` | the cases below |
| `reference_values.csv` | the printed numbers compared with (both papers) |

## Reproduced cases

| Test (`Haghpanah2013Test.*`) | Design | Compared with | Deck |
|---|---|---|---|
| `Sec61` | Sect. 6.1 / Table 4: t = 15/15/30/40 s, P_H 1 bar, P_I 0.2 bar, P_L 0.1 bar, v_feed 1 m/s; 30 cells | Haghpanah's purity 88.74 % and recovery 35.83 % (p. 4257) | `Haghpanah2013_Sec61` |
| `PL002` … `PL010` | the minimum-energy designs of Table 6 (= Glover Table S2) at P_L = 0.02, 0.03, 0.05, 0.07, 0.1 bar; t_press 20 s; 30 cells | Haghpanah's energies (Table 6), Glover's purity, recovery, productivity and energy (Table 4) | `Haghpanah2013_PL002` … `_PL010` |
| `Fig5Benchmark` | Glover's CSS benchmark (Fig. 5 caption): P_H 8, P_I 1.5, P_L 0.05 bar, v_feed 0.8 m/s, t = 20/50/100/100 s; 10 cells (Glover's grid) | the dominant multiplier ρ = 0.9509 (Glover p. 27); cycles to CSS from a feed- and an N₂-saturated bed (82 and 115, pp. 23–24) | `Haghpanah2013_Fig5Benchmark` |

Every case starts from a bed full of N₂ at P_L and 298.15 K (Sect. 6.1) and runs
to CSS (Mass Balance (Per-Component), default state tolerance, at most 500
cycles as in Sect. 6.2). Runtime: Sec61 1 min (465 cycles), the Table 6 cases
30–40 s each, Fig5Benchmark 45 s (two runs of 200 cycles on 10 cells).

## Provenance

Sources: **H** = Haghpanah et al. (2013), **G** = Glover et al. (2026). Paths are
the registry paths of the shipped decks (`skarstrom params <deck> --all`).

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 1 m | `layer[1].length` | H Table 3 | |
| inner radius 0.1445 m → diameter 0.289 m | `bed.diameter` | H Table 3 | G prints 0.145 m (0.7 % in area); per-volume and per-tonne KPIs do not depend on it at a fixed v_feed |
| wall thickness 0.0175 m | `wall.thickness` | H Table 3: r_out 0.162 m | derived: 0.162 − 0.1445 |
| ε = 0.37 | `layer[1].bed_void_fraction` | H Table 3 | |
| particle density 1130 kg/m³ | `adsorbent[1].solid_density` | H Table 3 (ρ_s, the pellet including its pores) | ρ_s (1 − ε) = 711.9 kg/m³ = G's bed density 712 |
| **particle voidage in the holdup: 0** | `adsorbent[1].particle_void_fraction` | H Eqs. A.2–A.3: gas is held in ε only | ε_t = ε_b (docs/model-conventions.md "Total voidage") |
| ε_p = 0.35, τ = 3 in the rate | `adsorbent[1].kinetics[C].macropore_void_fraction`, `.tortuosity` | H Table 3 | |
| r_p = 1 mm | `layer[1].particle_diameter` = 2 mm | H Table 3 | |
| C_p,s 1070 J/(kg K) | `adsorbent[1].heat_capacity` | H Table 3 | |
| C_p,g = C_p,a = 30.7 J/(mol K), constant | `fluid.gas_heat_capacity_mode` = constant, `fluid.gas_heat_capacity[*]`, `fluid.adsorbed_heat_capacity[*]` | H Table 3 | |
| μ = 1.72 × 10⁻⁵ Pa s, constant | `fluid.viscosity_mode` = constant, `fluid.viscosity` | H Table 3; App. A (μ independent of T) | |
| D_m = 1.60 × 10⁻⁵ m²/s, constant | `adsorbent[1].kinetics[C].molecular_diffusion_coefficient` | H Table 3 | G prints 1.5 × 10⁻⁷, which is inconsistent with its own k (its Eq. S36 gives 26.25 1/s only for 1.5 × 10⁻⁵): not used |
| D_L = 0.7 D_m + v_feed r_p | `layer[1].dispersion_coefficient` (constant model) | H Eq. 42 (G Eq. 14) | derived per design, e.g. 1.0112 × 10⁻³ m²/s at v_feed 1 m/s |
| K_z = 0.09 W/(m K) | `layer[1].heat_dispersion_coefficient` | H Table 3 | |
| h_in 8.6, h_out 2.5 W/(m² K) | `layer[1].internal_htc`, `layer[1].external_htc` | H Table 3 | |
| wall ρ 7800 kg/m³, C_p 502 J/(kg K), k 16 W/(m K) | `wall.density`, `wall.heat_capacity`, `wall.thermal_conductivity` | H Table 3 | |
| wall ends at T_a = 298.15 K | `wall.boundary` = fixed, `wall.fixed_temperature` | H Eq. 12, SI Table 2 | |
| T_feed = T_a = 298.15 K | stream and boundary temperatures, `bed.ambient_temperature` | H Table 3 | |
| feed 15 % CO₂ / 85 % N₂ | stream `y` | H Sect. 6.1 | |
| isotherm: CO₂ q_sb 3.09, q_sd 2.54 mol/kg, b₀ 8.65 × 10⁻⁷, d₀ 2.63 × 10⁻⁸ m³/mol, ΔU_b −36 641.21, ΔU_d −35 690.66 J/mol; N₂ q_sb 5.84 mol/kg, b₀ 2.50 × 10⁻⁶ m³/mol, ΔU_b −15 800 J/mol, site d empty | `adsorbent[1].isotherm[C].m1/b1/q1/m2/b2/q2` | H Table 2 (Krishnamurthy et al. 2012) | competitive dual-site Langmuir in concentration form (H Eqs. 37–39), the engine's `extended_dual_site_langmuir_c` |
| LDF k_i = (c_i/q_i\*) 15 ε_p D_m / (τ r_p²) | `adsorbent[1].kinetics[C]` = `macropore_capacity` | H Eqs. 40–41 | q\* per particle volume (ρ_s q\*), the dimensionally consistent reading; the paper does not state the basis (see "Attribution") |
| **heat of adsorption, constant: CO₂ 35 983.8, N₂ 15 800 J/mol** | `adsorbent[1].heat_of_adsorption[C]` | **assumption** (not printed; checked: Tables 2–4, Sect. 2, App. A; G p. S-13 says the paper does not specify it) | CO₂: dual-site isosteric weighting (|ΔU_b| ∂q_b/∂c + |ΔU_d| ∂q_d/∂c)/(∂q_b/∂c + ∂q_d/∂c) at the feed partial pressure 0.15 bar, 298.15 K (as the Ferré 2026 decks); N₂: its single site. The engine has no dynamic Clausius–Clapeyron heat (G Eqs. 15–16) |
| heat-of-adsorption convention: internal energy | `fluid.heat_of_adsorption_convention` | H Eq. A.8 carries −C_p,a T Σ ∂q/∂t, which the +C_p,g T ∂q/∂t of the gas (through ∂P/∂t) cancels when C_p,a = C_p,g | the net source is ΔH + (C_p,g − C_p,a) T = ΔH here (changed in 0.19.1; before, the engine applied ΔH − C_p,a T) |
| pressure drop: Darcy with the Blake–Kozeny constant 150 | `layer[1].momentum_model` = blake_kozeny | H Eq. 6 | |
| exponential pressure profiles, λ = 0.5 1/s | step boundary pressure: `double_exponential`, both rates 0.5 1/s, weight 1 | H Eqs. 57–59, Table 4 | exactly P_end + (P_start − P_end) e^(−λt), from the bed pressure at the start of the step |
| interstitial feed velocity v_feed | stream velocity (superficial) = ε v_feed | H Table 3 ("interstitial feed velocity") | |
| t_press = 20 s for the Table 6 designs | `step[1].time` | H Sect. 7.1, G p. 21 | not listed in Table 6 / Table S2 |
| P_L = 0.05 bar, t_press = 20 s for Fig5Benchmark | | G p. 21 (fixed in G's optimisation) | not repeated in the Fig. 5 caption |
| compression and evacuation: isentropic, γ = 1.4, η = 0.72, from / to 1 bar | stream and boundary `pump` (compressor on the pressurisation and feed inlets, vacuum pump on the blowdown and evacuation outlets), energy model isothermal | H Eqs. 66–69, p. 4260; G p. S-13 (constant 0.72 for the verification) | the outlet-temperature model only sets the temperature of the gas entering the bed; the power uses γ either way, so the feed enters at 298.15 K as in the paper |
| initial bed: N₂ at P_L, 298.15 K | `initial_conditions.*` | H Sect. 6.1 | |

## Model-form audit

| Item | Paper | Deck |
|---|---|---|
| Isotherm and competition | competitive DSL, shared denominators per site (H Eqs. 37–39) | same |
| Rate model | LDF, k from Eq. 40 with c_i/q_i\* | `macropore_capacity`, whose capacity factor adds the pore gas: K = ε_p + ρ_s q\*/c (the paper has ρ_s q\*/c; the added ε_p changes no purity by more than 0.01 pp and no recovery by more than 0.05 pp) |
| Gas holdup | ε only (Eqs. A.2–A.3) | ε_t = ε_b (`particle_void_fraction` 0) |
| Axial dispersion | constant D_L per design (Eq. 42) | constant |
| Axial conduction | constant K_z | constant |
| Wall | wall energy balance, ends at T_a | same |
| Pressure drop | Darcy, Blake–Kozeny 150 | same |
| Energy balance | H Eq. A.8: no gas-phase accumulation term, −(C_p,g/R) ∂P/∂t on the right | the engine's column energy balance (gas, solid and adsorbed phases in local equilibrium). An isothermal run moves the KPIs by ≤ 0.15 pp and the energy by 1 % (Sect. 6.1), so the form is not what limits the agreement |
| Heat of adsorption | not specified | constant (above) |
| Inlet composition / temperature | Danckwerts at the feed end (SI Table 2) | the engine's inlet boundary |
| KPIs | boundary-flux integrals (H Eqs. 60–64, 66–71) | the engine's boundary-flux KPIs: purity and recovery of the evacuation product, CO₂ fed in pressurisation and adsorption, energy = time-integrated pump power per kg of CO₂ product (J/kg ÷ 3600 = kWh/t), productivity = CO₂ product per column volume per cycle time |
| Scheme | WENO, 30 cells (optimisation), 1000 (Sect. 6.1 reference) | `weno_scaled`, 30 cells (10 for Fig5Benchmark) |

### Grid

30 against 60 cells (the deck, once, 2026-11-07):

| Case | Metric | 30 cells | 60 cells |
|---|---|---|---|
| Sec61 | purity / recovery | 77.04 % / 37.98 % | 77.05 % / 38.01 % |
| Sec61 | energy | 141.28 kWh/t | 141.20 kWh/t |
| PL002 | purity / recovery | 90.16 % / 87.75 % | 90.13 % / 87.82 % |
| PL002 | energy, productivity | 169.12 kWh/t, 0.2915 mol/(m³ s) | 168.73 kWh/t, 0.2918 mol/(m³ s) |

(Measured before the macropore holdup was removed.) Doubling the grid moves
every KPI by ≤ 0.07 pp or 0.25 %: 30 cells, Haghpanah's optimisation grid, is
converged for these comparisons.

## Measured errors (2026-12-02)

Purity and recovery in percentage points (Glover prints fractions: 0.906 is
stored as 90.6 %), the others relative. Bounds are regression bounds set from the
measured error; a metric is asserted where it is within the 5 % target, and
recorded without a bound (–) otherwise.

| Case | Metric | Paper | Engine | Error | Bound |
|---|---|---|---|---|---|
| Sec61 | CO₂ purity vs H | 88.74 % | 79.44 % | 9.30 pp | – |
| Sec61 | CO₂ recovery vs H | 35.83 % | 36.46 % | 0.63 pp | 0.8 |
| PL002 | energy vs H Table 6 | 148.96 kWh/t | 165.39 | 11.0 % | – |
| PL002 | CO₂ purity vs G | 90.6 % | 91.16 % | 0.56 pp | 0.7 |
| PL002 | CO₂ recovery vs G | 89.4 % | 87.20 % | 2.20 pp | 2.8 |
| PL002 | productivity vs G | 0.297 | 0.2856 | 3.8 % | 4.8 % |
| PL002 | productivity vs G Ref. | 0.312 | 0.2856 | 8.5 % | – |
| PL002 | energy vs G | 143.6 | 165.39 | 15.2 % | – |
| PL002 | productivity vs H (per adsorbent volume) | 0.49 | 0.4534 | 7.5 % | – |
| PL003 | energy vs H Table 6 | 201.5 | 224.32 | 11.3 % | – |
| PL003 | CO₂ purity vs G | 90.6 % | 91.23 % | 0.63 pp | 0.79 |
| PL003 | CO₂ recovery vs G | 90.7 % | 88.53 % | 2.17 pp | 2.8 |
| PL003 | productivity vs G | 0.508 | 0.4846 | 4.6 % | 5.8 % |
| PL003 | productivity vs G Ref. | 0.512 | 0.4846 | 5.3 % | – |
| PL003 | energy vs G | 194.5 | 224.32 | 15.3 % | – |
| PL005 | energy vs H Table 6 | 298.92 | 318.18 | 6.4 % | – |
| PL005 | CO₂ purity vs G | 90.3 % | 90.15 % | 0.15 pp | 0.21 |
| PL005 | CO₂ recovery vs G | 90.9 % | 90.03 % | 0.87 pp | 1.1 |
| PL005 | productivity vs G | 0.333 | 0.3251 | 2.4 % | 3 % |
| PL005 | productivity vs G Ref. | 0.348 | 0.3251 | 6.6 % | – |
| PL005 | energy vs G | 289.3 | 318.18 | 10.0 % | – |
| PL007 | energy vs H Table 6 | 388.68 | 403.91 | 3.9 % | 4.9 % |
| PL007 | CO₂ purity vs G | 91 % | 91.02 % | 0.02 pp | 0.067 |
| PL007 | CO₂ recovery vs G | 91.4 % | 90.13 % | 1.27 pp | 1.6 |
| PL007 | productivity vs G | 0.704 | 0.6790 | 3.5 % | 4.5 % |
| PL007 | productivity vs G Ref. | 0.688 | 0.6790 | 1.3 % | 1.7 % |
| PL007 | energy vs G | 373.2 | 403.91 | 8.2 % | – |
| PL010 | energy vs H Table 6 | 499.65 | 506.31 | 1.3 % | 1.7 % |
| PL010 | CO₂ purity vs G | 91.8 % | 91.37 % | 0.43 pp | 0.55 |
| PL010 | CO₂ recovery vs G | 91.1 % | 90.78 % | 0.32 pp | 0.41 |
| PL010 | productivity vs G | 0.721 | 0.7085 | 1.7 % | 2.2 % |
| PL010 | productivity vs G Ref. | 0.694 | 0.7085 | 2.1 % | 2.7 % |
| PL010 | energy vs G | 486.8 | 506.31 | 4.0 % | 5.1 % |
| Fig5Benchmark | dominant multiplier (fitted decay) | 0.9509 | 0.95131 | 0.00041 | 0.0015 |
| Fig5Benchmark | engine CSS rate, median over the window | 0.9509 | 0.95134 | 0.00044 | – |
| Fig5Benchmark | cycles to a 10⁻⁵ state change, N₂ start | 115 | 99 | 14 % | order of magnitude |
| Fig5Benchmark | cycles to a 10⁻⁵ state change, feed start | 82 | 72 | 12 % | order of magnitude |

Glover's "Ref." productivities are not printed in Haghpanah et al. (2013)
(presumably read from its Fig. 12), so they are soft references. Glover's
productivity is per column volume (its Eq. 55) and Haghpanah's per adsorbent
volume: 0.312 / (1 − ε) = 0.495 reproduces Haghpanah's 0.49, so the engine's
column-volume value is divided by (1 − ε) for that comparison.

### Heat-of-adsorption convention fixed (2026-12, 0.19.1)

The decks use the `internal_energy` heat-of-adsorption convention. Before 0.19.1, the engine released ΔH − C_p,a T per mole adsorbed under it: 9.2 kJ/mol (25 %) less than H Eq. A.8 at 298 K. In Eq. A.8, the −C_p,a T Σ ∂q/∂t term is cancelled by the +C_p,g T ∂q/∂t that the gas carries through ∂P/∂t. With C_p,a = C_p,g, the net heat is the stored ΔH. The engine now releases ΔH + (C_p,g − C_p,a) T, which is ΔH here ([energy balance](../../../../docs/energy-balance.md)).

Evidence:
- With ΔH = 0 and C_p,a = C_p,g, an adiabatic breakthrough had cooled the bed from 298 K to 205 K. It now stays at the feed temperature (the `InternalEnergyConvention` tests).
- In the Sect. 5 adiabatic breakthrough (100 cells, ΔH_CO₂ = 36 641 J/mol), the CO₂ front at y = 0.075 moves from 606 s to 533 s. Haghpanah reports about 520 s.
- SwingPy 1.0.0, an independent implementation of H, agrees with the fixed engine:
  - breakthrough front within 0.3 s;
  - at CSS on Sect. 6.1 and PL002–PL010, within 0.09 pp of purity, 0.2 pp of recovery, 0.2 % of energy and 0.7 % of productivity.

Effect on the cycles:
- Purity rises by 0.3–0.7 pp (Sect. 6.1: −0.25 pp) and recovery falls by 0.6–1.0 pp. Productivity falls by 1.1–1.8 %, and energy moves by −1.2 to +0.6 %.
- Against Glover, purity moves closer at PL005–PL010 and further at PL002–PL003. Recovery and productivity vs G move further at every design except PL010 recovery. Sect. 6.1 recovery moves closer (1.59 → 0.64 pp).
- PL003 "productivity vs G Ref." (5.3 %) is now outside the 5 % target and is recorded without a bound.

The Sect. 6.1 deck now meets the CSS test at about cycle 520, so the cycle cap is 600 (it was Sect. 6.2's 500). Every other bound is reset to the new measured error, rounded up (bold: changed bound). The one-factor tables under "Attribution" are from before the fix.

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| PL002 | CO2 purity vs Glover | 90.60 | 90.86 | 91.16 | 0.26 → 0.56 | **0.35 → 0.7** |
| PL002 | CO2 recovery vs Glover | 89.40 | 87.86 | 87.20 | 1.54 → 2.20 | **1.8 → 2.8** |
| PL002 | Energy vs Glover | 143.60 | 167.46 | 165.39 | 0.1662 → 0.1517 | – |
| PL002 | Energy vs Haghpanah Table 6 | 148.96 | 167.46 | 165.39 | 0.1242 → 0.1103 | – |
| PL002 | Productivity vs Glover | 0.297 | 0.2888 | 0.2856 | 0.0277 → 0.0383 | **0.033 → 0.048** |
| PL002 | Productivity vs Glover Ref. | 0.312 | 0.2888 | 0.2856 | 0.0744 → 0.0845 | – |
| PL002 | Productivity vs Haghpanah | 0.49 | 0.4584 | 0.4534 | 0.0645 → 0.0748 | – |
| PL003 | CO2 purity vs Glover | 90.60 | 90.94 | 91.23 | 0.34 → 0.63 | **0.45 → 0.79** |
| PL003 | CO2 recovery vs Glover | 90.70 | 89.17 | 88.53 | 1.53 → 2.17 | **1.8 → 2.8** |
| PL003 | Energy vs Glover | 194.50 | 225.31 | 224.32 | 0.1584 → 0.1533 | – |
| PL003 | Energy vs Haghpanah Table 6 | 201.50 | 225.31 | 224.32 | 0.1182 → 0.1132 | – |
| PL003 | Productivity vs Glover | 0.508 | 0.491 | 0.4846 | 0.0336 → 0.0460 | **0.04 → 0.058** |
| PL003 | Productivity vs Glover Ref. | 0.512 | 0.491 | 0.4846 | 0.0411 → 0.0534 | **0.048 → –** |
| PL005 | CO2 purity vs Glover | 90.30 | 89.69 | 90.15 | 0.61 → 0.15 | **0.75 → 0.21** |
| PL005 | CO2 recovery vs Glover | 90.90 | 90.73 | 90.03 | 0.17 → 0.87 | **0.25 → 1.1** |
| PL005 | Energy vs Glover | 289.30 | 317.85 | 318.18 | 0.0987 → 0.0998 | – |
| PL005 | Energy vs Haghpanah Table 6 | 298.92 | 317.85 | 318.18 | 0.0633 → 0.0644 | – |
| PL005 | Productivity vs Glover | 0.333 | 0.3305 | 0.3251 | 0.0075 → 0.0238 | **0.012 → 0.03** |
| PL005 | Productivity vs Glover Ref. | 0.348 | 0.3305 | 0.3251 | 0.0502 → 0.0659 | – |
| PL007 | CO2 purity vs Glover | 91.00 | 90.57 | 91.02 | 0.43 → 0.02 | **0.55 → 0.067** |
| PL007 | CO2 recovery vs Glover | 91.40 | 90.78 | 90.13 | 0.62 → 1.27 | **0.75 → 1.6** |
| PL007 | Energy vs Glover | 373.20 | 402.55 | 403.91 | 0.0787 → 0.0823 | – |
| PL007 | Energy vs Haghpanah Table 6 | 388.68 | 402.55 | 403.91 | 0.0357 → 0.0392 | **0.042 → 0.049** |
| PL007 | Productivity vs Glover | 0.704 | 0.691 | 0.679 | 0.0184 → 0.0355 | **0.023 → 0.045** |
| PL007 | Productivity vs Glover Ref. | 0.688 | 0.691 | 0.679 | 0.0044 → 0.0131 | **0.01 → 0.017** |
| PL010 | CO2 purity vs Glover | 91.80 | 90.65 | 91.37 | 1.15 → 0.43 | **1.35 → 0.55** |
| PL010 | CO2 recovery vs Glover | 91.10 | 91.57 | 90.78 | 0.47 → 0.32 | **0.6 → 0.41** |
| PL010 | Energy vs Glover | 486.80 | 503.23 | 506.31 | 0.0337 → 0.0401 | **0.04 → 0.051** |
| PL010 | Energy vs Haghpanah Table 6 | 499.65 | 503.23 | 506.31 | 0.0072 → 0.0133 | **0.012 → 0.017** |
| PL010 | Productivity vs Glover | 0.721 | 0.7213 | 0.7085 | 0.0004 → 0.0174 | **0.005 → 0.022** |
| PL010 | Productivity vs Glover Ref. | 0.694 | 0.7213 | 0.7085 | 0.0393 → 0.0208 | **0.046 → 0.027** |
| Sec61 | CO2 purity | 88.74 | 79.68 | 79.44 | 9.06 → 9.30 | – |
| Sec61 | CO2 recovery | 35.83 | 37.42 | 36.46 | 1.59 → 0.63 | **1.9 → 0.8** |

### CSS multiplier (Fig5Benchmark)

The deck runs 200 cycles from each start with the stopping rule held off, and
the end-of-cycle state change of every cycle is read from the log. From the N₂
start, the change decays geometrically from cycle 52 (below 10⁻⁴) to cycle 143
(above 10⁻⁶, a few times the noise floor of the state change at reltol 10⁻⁶).
The least-squares slope of ln(change) over that window gives ρ = 0.95131; the
CSS check's own rate estimate (geometric mean over the last five changes) has a
median of 0.95134 and spans 0.95043–0.95166 over the window, so the bound of
0.0015 is the diagnostic's own scatter. From the feed start the window is
cycles 31–115 and the fit 0.94824: that start is closer to the CSS, and the
dominant mode is not yet alone at the start of its window. Glover's 0.9509 is the
spectral radius of the sensitivity matrix, from its own model (constant LDF
coefficient, its energy balance); the engine's value is that of the
Haghpanah-form deck above.

Cycles to a 10⁻⁵ state change are 99 (N₂ start) and 72 (feed start) against
Glover's 115 and 82. The criteria differ (Glover: the largest relative change of
any state; the engine: its norm of the end-of-cycle state change), so only the
order of magnitude and the order of the two starts are asserted. The engine's
own stopping rule stops at cycles 86 and 60.

## Attribution

### Specific energy (PL002, PL003)

The energy is 0.7–6 % above Table 6 for P_L = 0.05–0.1 bar and 12 % above for
0.02–0.03 bar. The productivity and purity at PL002 are within 3 % and 0.3 pp
of Glover, so about the same CO₂ is produced; the excess is in how deep a vacuum
it leaves at. At PL002 the evacuation pump does 95 % of the work (200 kJ per
cycle for 8.9 mol, 22.4 kJ/mol; the isentropic work per mole at 0.02 bar is
24.8 kJ/mol and at 0.05 bar 16.3). One-factor runs on PL002 (energy in kWh/t):

| Change | Energy | Recovery | Note |
|---|---|---|---|
| deck | 167.5 | 87.9 % | |
| 60 cells | 168.7 | 87.8 % | (before the holdup change, deck 169.1) |
| isosteric heat-of-adsorption convention | 167.0 | 87.1 % | (before the holdup change) |
| macropore holdup on (ε_p = 0.35 in ε_t) | 169.1 | 87.8 % | |
| constant LDF 26.25 1/s (Glover) | 135.4 | 91.6 % | (with the holdup on) |
| D_m in the rate × 10 | 147.2 | 90.9 % | |
| D_m in the rate × 163.6 | 134.2 | 91.3 % | |

The energy depends on the CO₂ rate: with the coefficient of Eq. 40 read per
particle volume, k_CO₂ ≈ 0.04 1/s at the feed, CO₂ desorbs late and leaves at
the deepest vacuum. Eq. 40 does not state the basis of q\*: the factor 163.6 is
R T₀ ρ_s q_s0 / P₀, what the ratio becomes if it is formed from the paper's
dimensionless variables (c̄ = c R T₀/P₀, x = q/q_s0). A factor of about 10
matches Table 6 at PL002, but every faster rate raises the Sect. 6.1 recovery to
46 % against the paper's 35.83 % (below), which the dimensional reading
reproduces. No single reading of Eq. 40 fits both of the paper's own results, so
the deck keeps the dimensionally consistent one and the energy at P_L ≤ 0.05 bar
is recorded, not asserted.

### Sect. 6.1 purity

Recovery matches (36.5 % against 35.83 %), purity does not (79.4 % against
88.74 %). SwingPy 1.0.0, an independent implementation of the same model, gives
79.39 % and 36.64 % with the same inputs (December 2026). The two codes agree
to 0.04 pp of purity, so the 9 pp gap is not specific to this engine.

One-factor runs on Sec61, from before the 0.19.1 heat-of-adsorption fix. The
"isosteric convention" row is what the deck now gives.

| Change | Purity | Recovery | Energy |
|---|---|---|---|
| deck | 79.68 % | 37.42 % | 131.8 kWh/t |
| isothermal | 79.83 % | 38.95 % | 130.7 |
| CO₂ heat of adsorption 36 641 J/mol (site b) | 79.68 % | 37.39 % | 131.8 |
| isosteric convention | 79.43 % | 36.47 % | 132.8 |
| no wall heat transfer | 79.70 % | 37.40 % | 131.7 |
| Ruthven dispersion (local velocity) | 79.84 % | 37.82 % | 131.1 |
| constant k_N₂ = 42 1/s (no cap) | 79.67 % | 37.41 % | 131.6 |
| D_m in the rate × 10 | 81.85 % | 45.55 % | 114.2 |
| D_m in the rate × 163.6 | 81.87 % | 45.83 % | 111.6 |
| constant LDF 26.25 1/s (with the holdup on) | 80.01 % | 47.72 % | 117.4 |
| macropore holdup on | 77.04 % | 37.98 % | 141.3 |
| 60 cells (holdup on) | 77.05 % | 38.01 % | 141.2 |

Nothing thermal, the dispersion closure, the grid or the N₂ rate moves the
purity by more than 0.3 pp, and the CO₂ rate by about 2 pp at the cost of the
recovery. The design has a small evacuation swing (0.2 → 0.1 bar) after a short
adsorption step whose CO₂ front reaches the product end (p. 4257), so the purity
is set by the N₂ left in the bed after blowdown; the cause of the 9 pp is open.
The Table 6 purities, from the same deck, agree with Glover within 1.2 pp.

### What is not modelled

- Glover's dynamic heat of adsorption (G Eqs. 15–16): the engine uses a
  constant heat per component.
- Haghpanah's energy-balance form (Eq. A.8): see the model-form audit; the
  isothermal run bounds its effect.

## Validation protocol

1. **Source**: both papers and their SI were read in full and every input and
   reference value transcribed; the numbers here are the printed ones (no value
   read off a figure).
2. **Provenance**: above; one assumption (the heat of adsorption), one
   misprint not used (G's D_m).
3. **Model form**: above; gas holdup corrected to the paper's (ε only).
4. **Data**: no experimental curves (both references are model results).
5. **Metrics**: the papers' KPI definitions (H Eqs. 60–71, G Eq. 55); purity
   and recovery in pp, the rest relative.
6. **Attribution**: above; two open disagreements (energy at P_L ≤ 0.05 bar,
   Sect. 6.1 purity).
7. **Report**: bounds from the measured errors; the validation page regenerated.
