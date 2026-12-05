# Ward & Pini (2022) — four-step CO₂/N₂ PVSA on zeolite 13X and ZIF-36-FRL

The four-step pressure–vacuum swing cycle with feed pressurisation (adsorption,
forward blowdown, reverse evacuation, feed pressurisation) that Ward and Pini
optimised for post-combustion capture from a 1000 MW coal plant. The paper's
process model is the Haghpanah et al. (2013) model, re-implemented
([../haghpanah_2013/](../haghpanah_2013/)), with a pressure-dependent pump
efficiency and a column that scales with its length. The SI prints the ten
cost-optimal designs completely, with the model's purity, recovery,
productivity and energy. The deck is run at each design and compared with these
numbers (a code-to-code comparison; there is no experiment).

This is not the Ward & Pini (2022) breakthrough paper in *Adsorption*
([../ward_2022/](../ward_2022/)).

## Citation

> A. Ward, R. Pini. *Efficient Bayesian Optimization of Industrial-Scale
> Pressure-Vacuum Swing Adsorption Processes for CO₂ Capture.* Ind. Eng. Chem.
> Res. 61 (2022) 13650–13668. DOI: [10.1021/acs.iecr.2c02313](https://doi.org/10.1021/acs.iecr.2c02313)

Sources below: **P** = the paper, **S** = its Supporting Information.

## Files

| File | Purpose |
|------|---------|
| `ward_pini_2022.h` | `WardPini2022Test` fixture; `BuildWardPini` builds the whole deck for one design |
| `ward_pini_2022.cpp` | the ten cases below |
| `reference_values.csv` | the printed numbers compared with (S Tables S2, S3) |

## Reproduced cases

| Test (`WardPini2022Test.*`) | Design | Deck |
|---|---|---|
| `Zeolite13X_PL002` … `_PL010` | S Table S2: the minimum-capture-cost design of zeolite 13X at p_L = 0.02, 0.03, 0.05, 0.07, 0.1 bar | `PL003` (= P Table 7): `WardPini2022_13X_PL003` |
| `ZIF36FRL_PL002` … `_PL010` | S Table S3: the same for ZIF-36-FRL | `PL007` (= P Table 7): `WardPini2022_ZIF36FRL_PL007` |

Each design fixes p_H, p_I, p_L, t_ads, t_bd, t_evac, the interstitial feed
velocity v_F and the column length L; t_pres is 20 s for every design (P Sect.
3.3). Every case starts from a bed full of N₂ at p_H and 298.15 K (P p. 13653)
and runs to CSS (Mass Balance (Per-Component), default state tolerance, at most
500 cycles): 120–170 cycles, 10–14 s each. The two P Table 7 designs are
shipped as example decks; the other eight are run only by the tests.

## Provenance

Paths are the registry paths of the shipped decks (`skarstrom params <deck> --all`).

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| L per design (1.57–4.18 m) | `layer[1].length` | S Tables S2, S3 | |
| **r_in = L / 6.43** | `bed.diameter` = 2 L / 6.43 | P Sect. 6.1: "the aspect ratio … is fixed … such that L/r_in = 6.43" | P Table 3 gives r_in = 0.145 m at L = 1 m (L / r_in = 6.9); the stated ratio is used. Per-volume and per-tonne KPIs depend on it only through the wall heat transfer |
| **wall thickness (0.162/0.145 − 1) r_in** | `wall.thickness` | **assumption** (not stated for the scaled columns; checked: P Sects. 2.3, 6.1, Table 3, S Sects. S.1, S.6) | the r_out / r_in of the Table 3 column, kept as the column scales |
| ε = 0.37 | `layer[1].bed_void_fraction` | P Table 3 | |
| ρ_b = 712 kg/m³ | `adsorbent[1].solid_density` = 712 / (1 − 0.37) = 1130.2 kg/m³ | P Table 3 | derived; the same for both materials (P Sect. 2.3) |
| **particle voidage in the holdup: 0** | `adsorbent[1].particle_void_fraction` | S Eq. 1 (ψ = R T₀ ρ_b q_s0 / (p₀ ε)): gas is held in ε only | ε_t = ε_b (docs/model-conventions.md "Total voidage") |
| ε_p = 0.35, τ_p = 3 in the rate | `adsorbent[1].kinetics[C].macropore_void_fraction`, `.tortuosity` | P Table 3 | |
| r_p = 1 mm | `layer[1].particle_diameter` = 2 mm | P Table 3 | |
| D_m = 1.5 × 10⁻⁵ m²/s | `adsorbent[1].kinetics[C].molecular_diffusion_coefficient` | P Table 3 | Haghpanah prints 1.6 × 10⁻⁵ |
| D_L = 0.7 D_m + v_F r_p | `layer[1].dispersion_coefficient` (constant model) | P Eq. 5 | derived per design |
| K_z = 0.09 W/(m K) | `layer[1].heat_dispersion_coefficient` | P Table 3 | |
| C_p,g = C_p,a = 30.7 J/(mol K), constant | `fluid.gas_heat_capacity_mode` = constant, `fluid.gas_heat_capacity[*]`, `fluid.adsorbed_heat_capacity[*]` | P Table 3 | |
| C_p,s = 1070 J/(kg K) | `adsorbent[1].heat_capacity` | P Table 3 | |
| μ = 1.72 × 10⁻⁵ Pa s, constant | `fluid.viscosity_mode` = constant, `fluid.viscosity` | P Table 3 | |
| h_in 8.6, h_out 2.5 W/(m² K) | `layer[1].internal_htc`, `layer[1].external_htc` | P Table 3 | |
| wall ρ 7800 kg/m³, C_p 502 J/(kg K), k 16 W/(m K) | `wall.density`, `wall.heat_capacity`, `wall.thermal_conductivity` | P Table 3 | |
| wall ends at T_a | `wall.boundary` = fixed, `wall.fixed_temperature` = 298.15 K | S Eq. 18 | |
| feed 15 % CO₂ / 85 % N₂, 1 bar, 298.15 K | stream `y`, temperatures, `bed.ambient_temperature` | P Sect. 2.1, Table 3 | |
| 13X isotherm: CO₂ q_b 3.09, q_d 2.54 mol/kg, b₀ 8.65 × 10⁻⁷, d₀ 2.63 × 10⁻⁸ m³/mol, ΔU_b −36 600, ΔU_d −35 700 J/mol; N₂ q_b 5.84 mol/kg, b₀ 2.50 × 10⁻⁶ m³/mol, ΔU_b −15 800 J/mol | `adsorbent[1].isotherm[C].m1/b1/q1/m2/b2/q2` | P Table 1 | extended dual-site Langmuir in concentration form (P Eqs. 1–4), `extended_dual_site_langmuir_c`; the ΔU are the rounded values of Haghpanah's Table 2 |
| ZIF-36-FRL isotherm: CO₂ q_b 2.01, q_d 1.01 mol/kg, b₀ 5.00 × 10⁻⁸, d₀ 9.10 × 10⁻⁷ m³/mol, ΔU_b −38 100, ΔU_d −21 900 J/mol; N₂ q_b 3.02 mol/kg, b₀ 6.29 × 10⁻⁷ m³/mol, ΔU_b −16 230 J/mol | the same | P Table 1 | the deck's adsorbent is inline; ZIF-36-FRL is not in the adsorbent library |
| LDF k_i = (c_i / q_i\*) 15 ε_p D_m / (τ_p r_p²) | `adsorbent[1].kinetics[C]` = `macropore_capacity` | P Eq. 6 | q\* per particle volume (ρ_s q\*), the dimensionally consistent reading, as the Haghpanah decks |
| heat of adsorption −ΔU_b,i + R T_F: CO₂ 39 079 (13X), 40 579 (ZIF) J/mol; N₂ 18 279 (13X), 18 709 (ZIF) J/mol | `adsorbent[1].heat_of_adsorption[C]` | S Eq. 8 (σ_i carries −ΔU_b,i + R T₀ T̄) | site b only, as the paper; R T at T_F instead of the local T (≤ 0.1 kJ/mol over the run) |
| heat-of-adsorption convention: internal energy | `fluid.heat_of_adsorption_convention` | P Table 2: the source is Σ (σ_i − Ω₃ T̄) ∂x_i/∂τ, Ω₃ ∝ C_p,a; the gas carries + C_p,g T ∂x_i/∂τ through ∂p̄/∂τ | the net source is σ_i + (C_p,g − C_p,a) T = σ_i here (C_p,a = C_p,g; changed in 0.19.1, before σ_i − C_p,a T) |
| pressure drop: Darcy, 150 (1 − ε)² / ε² | `layer[1].momentum_model` = blake_kozeny | P Table 2 | |
| exponential pressure profiles, λ = 0.5 1/s | step boundary pressure: `double_exponential`, both rates 0.5 1/s, weight 1 | S Eqs. 24, 30, 36; P Table 3 | from the bed pressure at the start of the step |
| **adsorption at p_H** | `step[2].top` pressure = p_H | P Sect. 2.3; S Eq. 13 | S Eq. 13 writes p̄ = 1 with p₀ = p_F (S Sect. S.1), but S Eqs. 24, 30, 36 normalise by p_H: the text (adsorption at p_H) is used |
| interstitial feed velocity v_F | stream velocity (superficial) = ε v_F | S Eq. 45 (ε π r_in² v₀) | |
| compression and evacuation: isentropic, γ = 1.4, from p_F / to p_atm = 1 bar | stream and boundary `pump`; energy model isothermal (the gas enters the bed at T_F) | S Eqs. 45–48 | no work when the pressure ratio is below 1 (S Eqs. 46, 48) |
| η(p) = 0.8 × 19.55 p / (1 + 19.55 p), p in bar, every pump | pump efficiency `vacuum_pump` (eta_max 0.8, alpha 19.55) | P Eq. 11, S Eq. 49; P Table 3 (η = η(p)); Ward & Pini 2024 nomenclature ("adiabatic vacuum/compression efficiency") | evaluated at the suction pressure: the bed for the vacuum pumps, p_F for the compressors (η = 0.761) |
| initial bed: N₂ at p_H, 298.15 K | `initial_conditions.*` | P p. 13653 | |
| grid: WENO, 10 cells | `layer[1].n_cells` | P Sect. 2.2 (N = 10) | see "Grid" |

## Model-form audit

| Item | Paper | Deck |
|---|---|---|
| Isotherm and competition | extended DSL, shared denominators per site (P Eq. 1) | same |
| Rate model | LDF, k from P Eq. 6 with c_i/q_i\* | `macropore_capacity` |
| Gas holdup | ε only (S Eq. 1) | ε_t = ε_b |
| Axial dispersion, conduction | constant D_L (P Eq. 5), constant K_z | same |
| Wall | wall energy balance, ends at T_a | same |
| Pressure drop | Darcy, 150 | same |
| Energy balance | P Table 2 (Haghpanah's form: no gas accumulation term, Ω₂ ∂p̄/∂τ) | the engine's column energy balance (see the Haghpanah README: an isothermal run moves the KPIs by ≤ 0.15 pp) |
| KPIs | P Eqs. 7–10 (S Eqs. 37–48, from column inventories and boundary integrals) | the engine's boundary-flux KPIs: purity and recovery of the evacuation product, CO₂ fed in pressurisation and adsorption, energy = time-integrated pump power per kg of CO₂ product (J/kg ÷ 3600 = kWh/t), productivity = CO₂ product per π r_in² L per cycle time |
| CSS | relative change of purity, recovery, productivity and energy < 0.5 % over 10 cycles | Mass Balance (Per-Component), tighter |

## Measured errors (2026-12-02)

Purity and recovery in percentage points, productivity and energy relative.
Bounds are regression bounds set from the measured error; a metric is asserted
where it is within the 5 % target (5 pp), and recorded without a bound (–)
otherwise.

| Case | Purity paper / engine | Recovery paper / engine | Productivity [mol/(m³ s)] paper / engine | Energy [kWh/t] paper / engine |
|---|---|---|---|---|
| 13X_PL002 | 96.4 / 97.16 (0.76 pp, 0.95) | 90.2 / 82.83 (7.37 pp, –) | 1.64 / 1.488 (9.3 %, –) | 647 / 640.1 (1.1 %, 1.4 %) |
| 13X_PL003 | 95.8 / 96.42 (0.62 pp, 0.78) | 89.3 / 85.72 (3.58 pp, 4.5) | 1.13 / 1.0717 (5.2 %, –) | 599 / 556.0 (7.2 %, –) |
| 13X_PL005 | 96.5 / 96.96 (0.46 pp, 0.57) | 90.4 / 88.22 (2.18 pp, 2.8) | 1.27 / 1.231 (3.1 %, 3.9 %) | 693 / 578.0 (16.6 %, –) |
| 13X_PL007 | 95.9 / 96.16 (0.26 pp, 0.33) | 92 / 88.80 (3.20 pp, 4) | 2.14 / 2.056 (3.9 %, 4.9 %) | 865 / 552.6 (36.1 %, –) |
| 13X_PL010 | 94.9 / 95.22 (0.32 pp, 0.41) | 89.9 / 88.50 (1.40 pp, 1.8) | 0.994 / 0.9817 (1.2 %, 1.6 %) | 666 / 503.7 (24.4 %, –) |
| ZIF_PL002 | 96.6 / 96.86 (0.26 pp, 0.33) | 89.5 / 87.70 (1.80 pp, 2.3) | 0.782 / 0.7713 (1.4 %, 1.8 %) | 641 / 597.7 (6.8 %, –) |
| ZIF_PL003 | 95.8 / 96.00 (0.20 pp, 0.25) | 89.9 / 87.99 (1.91 pp, 2.4) | 0.586 / 0.5745 (2.0 %, 2.5 %) | 523 / 455.5 (12.9 %, –) |
| ZIF_PL005 | 95.6 / 95.63 (0.03 pp, 0.079) | 90.5 / 89.27 (1.23 pp, 1.6) | 0.811 / 0.7974 (1.7 %, 2.1 %) | 562 / 424.5 (24.5 %, –) |
| ZIF_PL007 | 94.2 / 94.37 (0.17 pp, 0.22) | 90.3 / 89.43 (0.87 pp, 1.1) | 0.75 / 0.7495 (0.1 %, 0.37 %) | 531 / 420.0 (20.9 %, –) |
| ZIF_PL010 | 96.3 / 96.29 (0.01 pp, 0.064) | 89.3 / 88.36 (0.94 pp, 1.2) | 1.01 / 1.0017 (0.8 %, 1.2 %) | 692 / 525.6 (24.1 %, –) |

The paper's conclusion holds in the deck: at the two P Table 7 designs, the
ZIF-36-FRL process uses less energy than the 13X process (420 against 556
kWh/t; paper 531 against 599) and has the lower productivity (0.75 against 1.07
mol/(m³ s); paper 0.750 against 1.13).

### Heat-of-adsorption convention fixed (2026-12, 0.19.1)

The deck uses the `internal_energy` heat-of-adsorption convention. Before 0.19.1 the engine released σ_i − C_p,a T per mole adsorbed under it, about 9.2 kJ/mol less than the paper's model at 298 K. P Table 2 carries the source Σ (σ_i − Ω₃ T̄) ∂x_i/∂τ, but the gas carries + C_p,g T ∂x_i/∂τ through ∂p̄/∂τ (as in Haghpanah's Eq. A.8). With C_p,a = C_p,g, the net heat is σ_i. The engine now releases σ_i + (C_p,g − C_p,a) T, which is σ_i here ([energy balance](../../../../docs/energy-balance.md)). The independent SwingPy code and Haghpanah's Sect. 5 breakthrough front confirm the fix (see [../haghpanah_2013/README.md](../haghpanah_2013/README.md)).

Effect:
- The bed is hotter during adsorption. CO2 recovery falls by 1.0-2.2 pp, productivity by 1.4-2.7 %, and CO2 purity rises by 0.4-0.7 pp. Energy moves by -0.4 to +2.2 %.
- Recovery moves further from the paper's model values at every point except ZIF_PL010. Productivity moves further at every point except ZIF_PL007 and ZIF_PL010. Purity moves closer at five of the ten points.
- 13X_PL003 productivity (5.2 %) is now outside the 5 % target and is recorded without a bound.
- The tables "Energy by step" and the one-factor runs below are from before the fix.

Every other bound is reset to the new measured error, rounded up (bold: changed bound).

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| 13X_PL002 | CO2 purity | 96.40 | 96.77 | 97.16 | 0.37 → 0.76 | **0.45 → 0.95** |
| 13X_PL002 | CO2 recovery | 90.20 | 84.66 | 82.83 | 5.54 → 7.37 | – |
| 13X_PL002 | Energy | 647.00 | 642.52 | 640.10 | 0.0069 → 0.0107 | **0.012 → 0.014** |
| 13X_PL002 | Productivity | 1.640 | 1.522 | 1.488 | 0.0717 → 0.0930 | – |
| 13X_PL003 | CO2 purity | 95.80 | 95.85 | 96.42 | 0.05 → 0.62 | **0.1 → 0.78** |
| 13X_PL003 | CO2 recovery | 89.30 | 87.04 | 85.72 | 2.26 → 3.58 | **2.6 → 4.5** |
| 13X_PL003 | Energy | 599.00 | 555.54 | 556.03 | 0.0726 → 0.0717 | – |
| 13X_PL003 | Productivity | 1.130 | 1.092 | 1.072 | 0.0336 → 0.0516 | **0.04 → –** |
| 13X_PL005 | CO2 purity | 96.50 | 96.24 | 96.96 | 0.26 → 0.46 | **0.35 → 0.57** |
| 13X_PL005 | CO2 recovery | 90.40 | 89.63 | 88.22 | 0.77 → 2.18 | **0.9 → 2.8** |
| 13X_PL005 | Energy | 693.00 | 573.04 | 578.02 | 0.1731 → 0.1659 | – |
| 13X_PL005 | Productivity | 1.270 | 1.256 | 1.231 | 0.0108 → 0.0308 | **0.015 → 0.039** |
| 13X_PL007 | CO2 purity | 95.90 | 95.48 | 96.16 | 0.42 → 0.26 | **0.5 → 0.33** |
| 13X_PL007 | CO2 recovery | 92.00 | 90.22 | 88.80 | 1.78 → 3.20 | **2 → 4** |
| 13X_PL007 | Energy | 865.00 | 547.59 | 552.64 | 0.3669 → 0.3611 | – |
| 13X_PL007 | Productivity | 2.140 | 2.097 | 2.056 | 0.0203 → 0.0390 | **0.025 → 0.049** |
| 13X_PL010 | CO2 purity | 94.90 | 94.50 | 95.22 | 0.40 → 0.32 | **0.5 → 0.41** |
| 13X_PL010 | CO2 recovery | 89.90 | 89.52 | 88.50 | 0.38 → 1.40 | **0.45 → 1.8** |
| 13X_PL010 | Energy | 666.00 | 499.98 | 503.67 | 0.2493 → 0.2437 | – |
| 13X_PL010 | Productivity | 0.994 | 0.9975 | 0.9817 | 0.0035 → 0.0124 | **0.008 → 0.016** |
| ZIF_PL002 | CO2 purity | 96.60 | 96.38 | 96.86 | 0.22 → 0.26 | **0.3 → 0.33** |
| ZIF_PL002 | CO2 recovery | 89.50 | 89.16 | 87.70 | 0.34 → 1.80 | **0.45 → 2.3** |
| ZIF_PL002 | Energy | 641.00 | 596.53 | 597.65 | 0.0694 → 0.0676 | – |
| ZIF_PL002 | Productivity | 0.782 | 0.7852 | 0.7713 | 0.0041 → 0.0137 | **0.008 → 0.018** |
| ZIF_PL003 | CO2 purity | 95.80 | 95.64 | 96.00 | 0.16 → 0.20 | 0.25 |
| ZIF_PL003 | CO2 recovery | 89.90 | 89.14 | 87.99 | 0.76 → 1.91 | **0.9 → 2.4** |
| ZIF_PL003 | Energy | 523.00 | 455.39 | 455.52 | 0.1293 → 0.1290 | – |
| ZIF_PL003 | Productivity | 0.586 | 0.583 | 0.5745 | 0.0052 → 0.0196 | **0.009 → 0.025** |
| ZIF_PL005 | CO2 purity | 95.60 | 95.07 | 95.63 | 0.53 → 0.03 | **0.65 → 0.079** |
| ZIF_PL005 | CO2 recovery | 90.50 | 90.39 | 89.27 | 0.11 → 1.23 | **0.2 → 1.6** |
| ZIF_PL005 | Energy | 562.00 | 422.17 | 424.49 | 0.2488 → 0.2447 | – |
| ZIF_PL005 | Productivity | 0.811 | 0.809 | 0.7974 | 0.0025 → 0.0168 | **0.006 → 0.021** |
| ZIF_PL007 | CO2 purity | 94.20 | 93.82 | 94.37 | 0.38 → 0.17 | **0.45 → 0.22** |
| ZIF_PL007 | CO2 recovery | 90.30 | 90.47 | 89.43 | 0.17 → 0.87 | **0.25 → 1.1** |
| ZIF_PL007 | Energy | 531.00 | 417.12 | 420.00 | 0.2145 → 0.2090 | – |
| ZIF_PL007 | Productivity | 0.75 | 0.7604 | 0.7495 | 0.0139 → 0.0007 | **0.018 → 0.0037** |
| ZIF_PL010 | CO2 purity | 96.30 | 95.69 | 96.29 | 0.61 → 0.01 | **0.75 → 0.064** |
| ZIF_PL010 | CO2 recovery | 89.30 | 90.54 | 88.36 | 1.24 → 0.94 | **1.45 → 1.2** |
| ZIF_PL010 | Energy | 692.00 | 514.50 | 525.57 | 0.2565 → 0.2405 | – |
| ZIF_PL010 | Productivity | 1.010 | 1.030 | 1.002 | 0.0196 → 0.0082 | **0.024 → 0.012** |

### Energy by step (engine, kWh/t)

| Case | Pressurisation | Adsorption | Blowdown | Evacuation |
|---|---|---|---|---|
| 13X_PL002 | 7.1 | 252.2 | 0.0 | 383.2 |
| 13X_PL003 | 13.9 | 287.7 | 0.1 | 253.9 |
| 13X_PL005 | 25.8 | 405.0 | 0.0 | 142.2 |
| 13X_PL007 | 25.1 | 424.5 | 0.0 | 97.9 |
| 13X_PL010 | 28.8 | 398.5 | 0.0 | 72.7 |
| ZIF_PL002 | 7.0 | 228.6 | 0.1 | 360.9 |
| ZIF_PL003 | 7.9 | 196.7 | 0.7 | 250.1 |
| ZIF_PL005 | 11.6 | 272.7 | 0.0 | 137.9 |
| ZIF_PL007 | 18.5 | 300.3 | 0.0 | 98.3 |
| ZIF_PL010 | 29.2 | 419.8 | 0.0 | 65.4 |

The blowdown costs nearly nothing: it ends at p_I ≥ 0.48 bar, and no work is
done above 1 bar (S Eq. 46).

### Grid

10 against 30 cells (the deck, once, 2026-11-15):

| Case | Recovery 10 / 30 cells | Productivity 10 / 30 | Energy 10 / 30 |
|---|---|---|---|
| 13X_PL002 | 84.66 / 85.55 % | 1.522 / 1.540 | 642.5 / 637.8 |
| 13X_PL003 | 87.04 / 88.48 % | 1.092 / 1.115 | 555.5 / 546.9 |
| 13X_PL007 | 90.22 / 90.64 % | 2.097 / 2.108 | 547.6 / 544.5 |
| ZIF_PL002 | 89.16 / 90.69 % | 0.7852 / 0.8000 | 596.5 / 583.0 |
| ZIF_PL007 | 90.47 / 91.08 % | 0.7604 / 0.7663 | 417.1 / 413.3 |

Over all ten designs, purity moves by ≤ 0.3 pp, energy by ≤ 2.3 %. Recovery rises by
0.4–1.5 pp at 30 cells: 10 cells is not grid-converged, but it is the paper's
grid, and the comparison is code to code. The deck keeps 10 cells.

## Attribution

One-factor runs on all ten designs (the deck, 10 cells).

| Change | Purity | Recovery | Productivity | Energy |
|---|---|---|---|---|
| compressor efficiency 0.72 (Haghpanah) instead of η(1 bar) = 0.761 | 0 | 0 | 0 | +2.3 to +5.0 % |
| isosteric heat −ΔU + R T (`isosteric_rt`) instead of the internal-energy form | +0.4 to +0.7 pp | −1.0 to −2.2 pp | −1.4 to −2.7 % | −0.4 to +2.1 % |
| D_m in the rate × 10 | −1.0 to +0.04 pp | +0.4 to +6.2 pp | +0.4 to +8.6 % | −2.8 to −18.7 % |
| 30 cells | −0.3 to 0 pp | +0.4 to +1.5 pp | +0.5 to +2.1 % | −0.5 to −2.3 % |

### Recovery of 13X at p_L = 0.02 and 0.03 bar

The deck is 5.5 and 2.3 pp low (with productivity 7 % and 3 % low). The
ZIF-36-FRL designs at the same pressures agree within 0.8 pp. A ten times faster
CO₂ rate gives 90.8 % and 90.2 % (paper 90.2 % and 89.3 %): the shortfall is CO₂
that desorbs too slowly in the deep vacuum. The rate coefficient of P Eq. 6 is
proportional to c_i / q_i\*, which is smallest for the steep 13X isotherm at low
pressure. The paper does not state the basis of q\* in Eq. 6 (the same open
question as Haghpanah's Eq. 40, see the Haghpanah README), so the deck keeps
the dimensionally consistent reading.

### Specific energy

The energy agrees at p_L = 0.02 bar (0.7 % for 13X, 6.9 % for ZIF-36-FRL) and
for 13X at 0.03 bar (7.3 %). In the six designs where feed compression is most
of the work, the deck is 13–37 % low. Checks:

- The engine's feed-compression work matches the printed formula (S Eq. 45).
  By hand, for 13X_PL007: ε π r_in² v_F p_H / (R T) t_ads moles at
  γ/(γ − 1) R T [(9.01)^0.286 − 1] / 0.761 per mole give 420 kWh/t; the engine
  logs 424.5.
- The one-factor runs above move the energy by at most 5 %, except the faster
  rate, which lowers it.
- The paper's number cannot be matched by one factor on the compression work
  (it would be ×1.0 to ×1.7 between designs), nor on the evacuation work
  (×1.0 to ×4.2). A least-squares fit of both factors over the ten designs
  still leaves errors of up to 14 %.
- The paper does not give its energy by step, so the gap cannot be put on one
  step. P Table 7's electricity cost (599 kWh/t × 0.06 $/kWh = 35.94 $/t)
  confirms that the printed energies are the ones the paper used.

The cause is open. The energy is asserted only where it is within 5 % (13X_PL002).

### What is not modelled

- The paper's CSS rule (KPIs settled to 0.5 % over 10 cycles): the engine runs
  to its own, tighter CSS.
- P Table 2's energy-balance form: see the model-form audit.

## Validation protocol

1. **Source**: the paper and its SI were read in full and every input and
   reference value transcribed. The numbers here are the printed ones (no value
   read off a figure).
2. **Provenance**: above. Two assumptions: the wall of the scaled columns and
   the adsorption pressure (S Eq. 13 against the text).
3. **Model form**: above; gas holdup in the bed voids only, the paper's grid.
4. **Data**: no experimental curves (the references are model results).
5. **Metrics**: the paper's KPI definitions (P Eqs. 7–10); purity and recovery
   in pp, the rest relative.
6. **Attribution**: above. Two open disagreements: the 13X recovery at
   p_L ≤ 0.03 bar, and the energy where compression dominates.
7. **Report**: bounds from the measured errors; the validation page regenerated.
