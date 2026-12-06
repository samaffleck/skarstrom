# Luberti & Wright (2026): krypton purification from a Kr/Xe concentrate by PSA

M. Luberti, A. Wright, *Purification of krypton from an air separation unit
krypton-xenon concentrate by pressure swing adsorption*, Adsorption 33 (2027) 3,
[doi:10.1007/s10450-026-00728-6](https://doi.org/10.1007/s10450-026-00728-6)
(CC BY 4.0, published online 5 December 2026). Authors, title and DOI checked
on Crossref.

**A model-to-model comparison.** The paper is a simulation study in gPROMS. It
prints no measured cycle data. Every reference value is the paper's own model
result (Tables 4–6). The isotherms come from Bazan et al. (2011) measured data,
but the paper prints only its Langmuir fit (Table 2), and that fit is what the
deck uses.

The paper designs a 2-bed, 6-step modified Skarstrom cycle (adsorption,
depressurising equalisation, blowdown, purge, pressurising equalisation,
product pressurisation; Fig. 3) that purifies krypton from a 93 % Kr / 7 % Xe
concentrate to 99.9 % and 99.99 %, on activated carbon (SorboNorit B3) and 13X
(Köstrolith 13X-K2), at 3, 6 and 9 bar. The purge-to-feed ratio P/F of each run
is tuned to hit the purity.

**Status: in progress.** Steps 1–3 are done. Steps 4–7 are open (see
[Open items](#open-items)).

## Cases

| Test | What it reproduces |
|---|---|
| `Run21_Zeolite13X_9bar` | Table 5, Run 21: 13X, P_AD = 9 bar, P/F = 0.47, non-isothermal, equilibrium theory. |

No example deck ships from this suite yet.

## Step 1: source

The published version (14 pages) was read in full. It has no supplementary
information. A local copy is in the git-ignored `assets/`. The figures were not
digitised: every reference value is a number printed in Tables 4–6 or in the
text.

## Step 2: provenance

Registry paths are those of the deck that the test builds; IDs are 1-based.
Steps: 1 AD, 2 DPE, 3 BD, 4 PU, 5 PPE, 6 PR. Values for the 3 / 6 / 9 bar
levels are written in that order.

| Value | Deck parameter (registry path) | Source (table / equation / page / sentence) | Note (derived arithmetic, assumption status) |
|---|---|---|---|
| Kr, Xe | components `Krypton`, `Xenon` | Sect. 3; Table 3 | |
| feed 93 % Kr, 7 % Xe, 303 K | `step[AD].bottom[Feed].y[*]`, `.temperature` | Table 3 | |
| feed 0.0654 mol/s | `step[AD].bottom[Feed].molar_flow` | Table 3; Sect. 3 p. 6 | molar, so the paper's Peng–Robinson volumetric flows (Table 3) do not enter |
| P_AD = 3.0 / 6.0 / 9.0 bar | product valve `step[AD].top[Product].pressure`, PR end `step[PR].top.pressure`, `initial.pressure` | Table 3 | |
| P_BD = 1.0 bar | `step[BD].bottom.pressure`, `step[PU].bottom.pressure` | Table 3; p. 10 "the blowdown pressure was kept at 1.0 bar" | |
| L = 0.246 / 0.348 / 0.432 m | `layer[1].length` | Table 3 | |
| D = 0.082 / 0.058 / 0.048 m | `bed.diameter` | Table 3 | |
| ε = 0.37 | `layer[1].bed_void_fraction` | Table 2 | the paper has one voidage, used in the mass and energy balances (Table 1) |
| no intraparticle gas | `adsorbent[1].particle_void_fraction` = 0 | Table 1: the accumulation terms have ε only | `docs/model-conventions.md` "When the other code has no particle porosity" |
| ρ_s = 730 / 1080 kg/m³ (AC / 13X) | `adsorbent[1].solid_density` | Table 2 (manufacturer datasheets) | the balances use (1 − ε) ρ_s, so ρ_s is the particle density |
| d_p = 2.0 mm | `layer[1].particle_diameter` | Table 2 | |
| c_p,s = 900 / 920 J/(kg K) | `adsorbent[1].heat_capacity` | Table 2 | |
| extended Langmuir, q_s = 6.335 / 11.344 mol/kg for both Kr and Xe | `adsorbent[1].isotherm[*].m1`, kind `extended_single_site_langmuir_p` | Table 1; Table 2 | |
| b_0,Kr / b_0,Xe = 2.546 × 10⁻⁵ / 1.690 × 10⁻⁵ bar⁻¹ (AC); 2.694 × 10⁻⁶ / 2.352 × 10⁻⁶ bar⁻¹ (13X) | `adsorbent[1].isotherm[*].b1` (Pa⁻¹) | Table 2 | × 10⁻⁵ bar/Pa. Check: 2.546 × 10⁻⁵ exp(22000 / (8.314 × 303)) = 0.158 bar⁻¹ = Table 2 b_Kr at 303 K; the other three agree to 3 digits |
| (−ΔH_Kr) / (−ΔH_Xe) = 22 / 28 kJ/mol (AC), 25 / 32 kJ/mol (13X) | `adsorbent[1].isotherm[*].q1`, `adsorbent[1].heat_of_adsorption[*]` | Table 2 | the same value in the isotherm and the energy balance; isosteric convention |
| equilibrium theory, q̄ = q* | `adsorbent[1].kinetics[*].k` = 50 s⁻¹ (constant LDF) | Table 1 "Adsorption kinetics"; Sect. 2 | **deviation**: the engine has no instantaneous-equilibrium rate; a fast LDF stands in. Step 6 checks the effect of k |
| D_z = 4.5 / 3.6 / 3.3 × 10⁻⁴ m²/s | `layer[1].dispersion_coefficient` | Table 3 | the paper computes D_z from a correlation (Table 1) and prints one value per pressure; the deck uses the printed constant |
| k_z = 0.33 / 0.60 / 0.86 W/(m K) | `layer[1].thermal_conductivity` | Table 3 | as D_z |
| h_w = 21.6 / 41.7 / 60.3 W/(m² K) | `layer[1].internal_htc` | Table 3; Table 1 energy balance 4 h_w/D_b (T − T_w) | as D_z |
| T_w = 303 K | `layer[1].external_htc` = 10⁴ W/(m² K), `bed.ambient_temperature` = 303 K, `initial.wall_temperature` | **assumption** (not stated; checked: Sect. 2, Table 1, Table 3). The paper's energy balance has T_w and no wall balance | a large outer coefficient holds the engine's wall at the ambient temperature |
| initial bed: pure Kr at P_AD, 303 K | `initial.*` | Sect. 2 p. 5 "the beds were initially assumed to be filled with pure krypton at the adsorption or blowdown pressure, depending on the cycle schedule, and at a temperature of 303 K" | the cycle starts with AD, so P_AD |
| step times 40 / 10 / 10 / 40 / 10 / 10 s | `step[*].time` | Fig. 3 caption | cycle 120 s |
| P/F (Tables 4–6) | `step[AD].top[Purge draw].molar_flow` = `step[PU].top[Purge].molar_flow` = P/F × 0.0654 mol/s | Sect. 4.1 "the ratio of the purge molar flowrate during the purge step to the feed molar flowrate during the adsorption step" | constant in the step; **assumption** (the paper does not say whether the purge flow is constant) |
| purge drawn from the AD bed's product end | connection AD `Purge draw` ↔ PU `Purge` | Fig. 3 (the AD top feeds the PU top) | the two steps run at the same time in the 2-bed schedule |
| PR from a buffer tank of product | `step[PR].top` pressure inlet with a buffer tank on `step[AD].top[Product]` | Sect. 3 p. 6 "an additional buffer tank should be installed to enable this step" | composition and temperature: the cycle mean of the product |
| AD top held at P_AD | `step[AD].top[Product]`: valve to P_AD, C_v 2 mol/(s bar) | **assumption** (the paper's valve model is not given) | the bed runs about 0.03 bar above P_AD |
| equalisation top to top | DPE `Equalisation out` ↔ PPE `Equalisation in`, valves, C_v 0.5 mol/(s bar) | Fig. 3 (top-to-top arrow); Fig. 8a (the beds meet at about 2.0 / 3.5 / 5.0 bar within the 10 s step) | **assumption**: C_v chosen to equalise within the step |
| BD and PR profiles | exponential, factor 100, over the step | Fig. 8a (exponential-looking approaches) | **assumption** (the paper's valve model is not given) |
| 50 cells | `layer[1].cells` | the paper: second-order centred differences, 100 nodes | step 6 checks the grid |
| CSS | engine CSS check | Sect. 2 p. 5: Δ purity and Δ recovery < 10⁻⁵ between cycles; 30–40 cycles | |

## Step 3: model form

| Item | Paper (Table 1, Sect. 2) | Deck |
|---|---|---|
| Flow | axially dispersed plug flow | the same |
| Isotherm | extended Langmuir, equal q_s, b = b_0 exp(−ΔH/RT) | `extended_single_site_langmuir_p`: the same form |
| Rate | equilibrium theory (q̄ = q*) | **constant LDF, k = 50 s⁻¹** (no instantaneous kind) |
| Axial dispersion | Wakao–Funazkri form ε D_z / D_m = 20 + 0.5 Sc Re; Table 3 constant per pressure | constant, Table 3 |
| Axial conduction | k_z / k_g = 7 + 0.5 Pr Re; Table 3 constant per pressure | constant, Table 3 |
| Wall heat transfer | h_w = (k_g/d_p) 0.0835 Re^0.91 (Leva); Table 3 constant per pressure; exchange 4 h_w/D_b (T − T_w) | constant internal coefficient, Table 3; wall held at 303 K |
| Pressure drop | Ergun | Ergun |
| Equation of state | **Peng–Robinson** | **ideal gas** (the engine has no cubic EoS). At 9 bar and 303 K, Z ≈ 0.97 for the feed (Table 3: 1.78 × 10⁻⁴ m³/s against 1.83 × 10⁻⁴ ideal) |
| Energy balance | gas, particle and heat of adsorption, wall exchange; the balance is written per void volume, divided by ε (Table 1) | the engine's LTE balance. **Open**: whether the paper's k_z and h_w are per void or per bed volume (a factor ε = 0.37) |
| Adsorbed-phase heat capacity | not stated (U_s is "particle internal energy") | the engine default (adsorbed C_p = gas C_p0 at 25 °C). **Assumption**, checked in Step 6 |
| Gas heat capacity | from the PR EoS (gPROMS property package, not stated) | ideal-gas C_p0 (5/2 R for Kr and Xe) |
| Numerics | centred differences, 100 nodes, tolerances 10⁻⁶ | finite volumes, WENO, IDA |

## Open items

- Step 4 (data): nothing to digitise for the KPI comparison; Figs. 8 and 9
  (pressure, temperature and profiles) are not digitised.
- Step 5 (metrics): first runs and tolerances.
- Step 6 (attribution): rate coefficient, grid, valve coefficients, the ε
  factor on k_z and h_w, the adsorbed-phase heat capacity, the ideal gas.
- Step 7 (report).
