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

**Status: in progress.** Steps 1–3 and 5 are done. Steps 4, 6 and 7 are
open, and two disagreements are not explained (see [Open items](#open-items)).

## Cases

One parameterised test, `Tables/Luberti2026Test.Run/RunNN`, runs each of the
paper's 28 runs at the paper's P/F and compares the four printed KPIs
(Kr purity, Kr recovery, bed productivity, Kr purity in the offgas).

| Runs | Source | Sorbent | P_AD (bar) | Mode |
|---|---|---|---|---|
| 1–4, 5–8, 9–12 | Table 4 | activated carbon | 3, 6, 9 | non-isothermal, equilibrium theory |
| 13–16, 17–20, 21–24 | Table 5 | 13X | 3, 6, 9 | non-isothermal, equilibrium theory |
| 25–26 | Table 6 | 13X | 9 | isothermal, equilibrium theory |
| 27–28 | Table 6 | 13X | 9 | non-isothermal, LDF mass transfer |

The four runs of each block are the paper's 99.9, 99.93, 99.97 and 99.99 %
purity targets (Runs 25–28: 99.9 and 99.99 %).

`Luberti2026Probe.DISABLED_Probe` is the attribution tool (not part of the
suite). It runs one deck at a list of P/F values. Environment variables:
`LUBERTI_PF` (comma list), `LUBERTI_SORBENT` (`ac` or `13x`), `LUBERTI_P`
(`3`, `6` or `9`), `LUBERTI_ISOTHERMAL`, `LUBERTI_VALVES` (valve
equalisation), `LUBERTI_K` (LDF coefficient), `LUBERTI_CELLS`,
`LUBERTI_ACCEL`, `LUBERTI_MAX_CYCLES`, `LUBERTI_VOLUMETRIC_PF`. Run it with
`--gtest_also_run_disabled_tests`. `LUBERTI_VERBOSE=1` prints the stream
mole integrals, the end-of-AD profiles and the step-end pressures.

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
| P_AD = 3.0 / 6.0 / 9.0 bar | product valve `step[AD].top[Product].pressure`, PR end `step[PR].top.pressure_exponential_end`, `initial.pressure` | Table 3 | |
| P_BD = 1.0 bar | `step[BD].bottom.pressure_exponential_end`, `step[PU].bottom.pressure` | Table 3; p. 10 "the blowdown pressure was kept at 1.0 bar" | |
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
| k_z = 0.33 / 0.60 / 0.86 W/(m K) | `layer[1].heat_dispersion_coefficient` | Table 3 | as D_z |
| h_w = 21.6 / 41.7 / 60.3 W/(m² K) | `layer[1].internal_htc` | Table 3; Table 1 energy balance 4 h_w/D_b (T − T_w) | as D_z |
| T_w = 303 K | `layer[1].external_htc` = 10⁴ W/(m² K), `bed.ambient_temperature` = 303 K, `initial.wall_temperature` | **assumption** (not stated; checked: Sect. 2, Table 1, Table 3). The paper's energy balance has T_w and no wall balance | a large outer coefficient holds the engine's wall at the ambient temperature |
| initial bed: pure Kr at P_AD, 303 K | `initial.*` | Sect. 2 p. 5 "the beds were initially assumed to be filled with pure krypton at the adsorption or blowdown pressure, depending on the cycle schedule, and at a temperature of 303 K" | the cycle starts with AD, so P_AD |
| step times 40 / 10 / 10 / 40 / 10 / 10 s | `step[*].time` | Fig. 3 caption | cycle 120 s |
| P/F (Tables 4–6) | `step[AD].top[Purge draw].molar_flow` = `step[PU].top[Purge].molar_flow` = P/F × 0.0654 mol/s | Sect. 4.1 "the ratio of the purge molar flowrate during the purge step to the feed molar flowrate during the adsorption step" | constant in the step; **assumption** (the paper does not say whether the purge flow is constant) |
| purge drawn from the AD bed's product end | connection AD `Purge draw` ↔ PU `Purge` | Fig. 3 (the AD top feeds the PU top) | the two steps run at the same time in the 2-bed schedule |
| PR from a buffer tank of product | `step[PR].top` pressure inlet with a buffer tank on `step[AD].top[Product]` | Sect. 3 p. 6 "an additional buffer tank should be installed to enable this step" | composition and temperature: the cycle mean of the product |
| AD top held at P_AD | `step[AD].top[Product]`: valve to P_AD, C_v 2 mol/(s bar) | **assumption** (the paper's valve model is not given) | the bed runs about 0.03 bar above P_AD |
| equalisation top to top, meeting at 2.0 / 3.5 / 5.0 bar | DPE: `step[DPE].top.pressure_exponential_end`; PPE: `step[PPE].top.pressure_exponential_end`, a pressure inlet with a buffer tank on the DPE outlet (composition and temperature) | Fig. 3 (top-to-top arrow); p. 9–10 "the bed pressure equalizes at approximately 2.0, 3.5, and 5.0 bar"; Fig. 8a (both beds reach that pressure, exponential approach) | (P_AD + P_BD)/2 for the three levels. **Assumption**: the paper's equalisation model is not given. **Not conserving**: the two ends are imposed separately, so the PPE bed takes more gas than the DPE bed gives (Step 5). `LUBERTI_VALVES` gives the conserving alternative: valves C_v 0.5 mol/(s bar) on a lagged connection |
| BD and PR profiles | exponential, factor 100, over the step | Fig. 8a (exponential-looking approaches) | **assumption** (the paper's valve model is not given) |
| 50 cells | `layer[1].cells` | the paper: second-order centred differences, 100 nodes | step 6 checks the grid |
| CSS | `css.method` = 3, `settings.acceleration_method` = 2 (Anderson) | Sect. 2 p. 5: Δ purity and Δ recovery < 10⁻⁵ between cycles; 30–40 cycles | the engine reaches CSS in 6–43 cycles. Anderson gives the same KPIs as plain cycling (Run 21: 39 against 230 cycles) |
| KPIs | `build::SetKPI` for Kr: feed AD `Feed`; product AD `Product` and `Purge draw`; recycle PU `Purge` and the PR inlet. A second KPI for Xe on BD bottom and PU bottom gives the offgas | Eqs. 1–4 | recovery = (product − purge − PR) / feed, as Eq. 2. Offgas Kr purity = 1 − Xe purity of BD + PU. Productivity = `productivity_mass` / M_Kr × 3600 mol/(kg h), per kg of one bed, as Eq. 3 |
| LDF coefficient, Runs 27–28 | `adsorbent[1].kinetics[*].k` = 15 D_e / r_p² = 1.41 / 1.40 s⁻¹ | Table 2: D_e,Kr = 9.4 × 10⁻⁸, D_e,Xe = 9.3 × 10⁻⁸ m²/s; r_p = d_p / 2 | **assumption**: the Glueckauf form; the paper gives D_e but not its LDF formula |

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

## Step 4: data

Every compared value is printed in Tables 4–6 (`reference_values.csv`,
173 rows). The text also prints the equalisation pressures and the 40 K
temperature swing at 9 bar; these are in the CSV as approximate rows and are
not compared. Figs. 8 and 9 are not digitised.

## Step 5: metrics

Engine minus paper at the paper's P/F, 50 cells, imposed equalisation.
Purity, recovery and offgas in percentage points; productivity relative.
The test bounds are these errors rounded up with a small margin (`kRuns` in
`luberti_2026.cpp`, the measured error in the comment of each row).

| Runs | Purity | Recovery | Productivity | Offgas purity |
|---|---|---|---|---|
| 1–4 (AC, 3 bar) | +0.01 to +0.09 | −1.3 to −1.6 | −7 to −13 % | +0.4 to +0.5 |
| 5–8 (AC, 6 bar) | +0.01 to +0.10 | −1.8 to −2.4 | −9 to −11 % | +0.8 to +1.0 |
| 9–12 (AC, 9 bar) | +0.01 to +0.10 | −4.0 to −4.8 | −14 to −17 % | +1.2 to +1.6 |
| 13–16 (13X, 3 bar) | −0.13 to +0.02 | +0.3 to −0.9 | +1 to −3 % | +0.5 to +0.6 |
| 17–20 (13X, 6 bar) | +0.01 to +0.08 | −1.6 to −2.4 | −7 to −8 % | +1.2 to +1.6 |
| 21–24 (13X, 9 bar) | +0.01 to +0.10 | −4.2 to −5.3 | −12 to −13 % | +1.9 to +2.5 |
| 25–26 (isothermal) | +0.01 to +0.10 | −19.7 to −20.3 | −25 to −27 % | +12.8 to +14.5 |
| 27–28 (LDF) | +0.01 to +0.10 | −1.9 to −2.1 | −5 to −8 % | +1.3 to +1.6 |

All 28 runs reach CSS. The pattern:

- At the paper's P/F the engine is purer than the paper (it reaches 99.98–100 %
  where the paper has 99.9 %), and it recovers less. The gap grows with the
  pressure.
- At matched purity the gap is small. 13X at 9 bar, P/F scan: P/F 0.43 gives
  99.84 % / 44.3 % (Run 21: 99.90 / 45.0); P/F 0.44 gives 99.93 % / 43.1 %
  (Run 22: 99.93 / 42.8). Thus the engine needs about 0.04 less P/F for the
  same purity.
- The Kr balance does not close: at Run 21 the recovery (39.7 %) implies an
  offgas purity of 88.9 %, the engine prints 90.5 %. The paper's numbers close
  (45.0 % gives 88.0 %, as printed). The cause is the imposed equalisation:
  at 9 bar and P/F 0.47 the DPE bed gives 0.257 mol and the PPE bed takes
  0.533 mol per cycle.
- With conserving valve equalisation the beds meet at 3.58 bar, not 5.0, and
  at matched purity the recovery is about 9 points low (99.91 % / 35.7 % at
  P/F 0.46). The imposed form agrees with the paper's Fig. 8 (pressure, and
  the bed-mean temperatures 321 / 309 / 284 / 321 K at the end of AD, DPE, BD
  and PR); the valve form does not.
- The end-of-AD profiles (Run 21 deck) agree with Fig. 9a and 9b by eye:
  at z/L = 0.5, y_Kr 0.975 (paper about 0.97) and q_Kr 2.33 mol/kg (about
  2.15).

## Open items

- **Equalisation (open disagreement).** The paper's beds meet at
  (P_AD + P_BD)/2, but a conserving equalisation of this deck meets much
  lower. Either the paper's equalisation is not conserving, or its beds hold
  less gas in the pressure range than the engine's (EoS, isotherm, heat
  capacities). The paper does not describe its equalisation model. A
  question for the authors.
- **Isothermal runs 25–26 (open disagreement).** The engine recovers 60 %
  against the paper's 79.7 %. Even with almost no purge (P/F 0.11 / 9 as a
  volumetric ratio) the recovery stays at 65–71 %. Thus the purge alone does
  not explain the gap. Not yet explained.
- Step 4: digitise Figs. 8 and 9 and compare the curves (Fig. 9 is the
  strongest check that does not depend on the KPI definitions).
- Step 6 (attribution): the LDF coefficient (k = 50 s⁻¹ against equilibrium),
  the grid (50 against the paper's 100 nodes), the ε factor on k_z and h_w,
  the adsorbed-phase heat capacity, the ideal gas against Peng–Robinson.
- Step 7 (report).
