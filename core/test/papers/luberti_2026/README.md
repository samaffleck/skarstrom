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
(`3`, `6` or `9`), `LUBERTI_ISOTHERMAL`, `LUBERTI_CV_PE` (equalisation
valve C_v), `LUBERTI_IMPOSED_PE` (imposed equalisation pressures, not
conserving; see Step 5), `LUBERTI_K` (LDF coefficient), `LUBERTI_CELLS`,
`LUBERTI_ACCEL`, `LUBERTI_MIN_CYCLES`, `LUBERTI_MAX_CYCLES`,
`LUBERTI_VOLUMETRIC_PF`. Run it with
`--gtest_also_run_disabled_tests`. `LUBERTI_VERBOSE=1` prints the stream
mole integrals, the end-of-AD profiles and the step-end pressures.

No example deck ships from this suite yet. `LUBERTI_SAVE=<path>` on the probe
writes one for the CLI or Python.

**The deck's user variables.** The operating values and every value used in
more than one field are user variables, and the fields refer to them by name.
One change reaches every field that uses it (test
`Luberti2026Deck.VariablesDriveTheirFields`):

| Variable | Used by |
|---|---|
| `purge_to_feed` (P/F), `feed_flow`, `purge_flow` = `purge_to_feed * feed_flow` | AD `Feed`; AD `Purge draw` and PU `Purge` |
| `p_ad`, `p_bd`, `p_eq` = `(p_ad + p_bd) / 2` | product valve, PR end, initial pressure; BD end, PU outlet; first-cycle pressure of the equalisation valves |
| `cv_pe`, `cv_product` | DPE `Equalisation out` and PPE `Equalisation in`; AD `Product` |
| `t_ad`, `t_short` | AD and PU; DPE, BD, PPE and PR |
| `y_kr_feed`, `T_feed`, `T_wall` | feed composition (Xe = `1 - y_kr_feed`); feed, purge, PPE and PR gas, initial bed; wall and ambient |
| `k_ldf_kr`, `k_ldf_xe` | the LDF coefficients of both adsorbents |
| `qs_ac`, `qs_13x`, `dH_kr_ac`, `dH_xe_ac`, `dH_kr_13x`, `dH_xe_13x` | the isotherm m1 (Kr and Xe) and q1 and the heat of adsorption of each adsorbent |

Both adsorbents are in every deck: `adsorbent[1]` is SorboNorit B3 (AC) and
`adsorbent[2]` is Koestrolith 13X-K2. The layer composition selects the one
of the case. To change the adsorbent, change the layer composition; for the
paper's other pressure levels, also change `p_ad`, the bed length and
diameter, and the three transport constants of Table 3.

## Step 1: source

The published version (14 pages) was read in full. It has no supplementary
information. A local copy is in the git-ignored `assets/`. The figures were not
digitised: every reference value is a number printed in Tables 4–6 or in the
text.

## Step 2: provenance

Registry paths are those of the deck that the test builds; IDs are 1-based.
Where a value is a user variable (see [Cases](#cases)), the field holds the
variable's name.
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
| no intraparticle gas | `adsorbent[1–2].particle_void_fraction` = 0 | Table 1: the accumulation terms have ε only | `docs/model-conventions.md` "When the other code has no particle porosity" |
| ρ_s = 730 / 1080 kg/m³ (AC / 13X) | `adsorbent[1–2].solid_density` | Table 2 (manufacturer datasheets) | the balances use (1 − ε) ρ_s, so ρ_s is the particle density |
| d_p = 2.0 mm | `layer[1].particle_diameter` | Table 2 | |
| c_p,s = 900 / 920 J/(kg K) | `adsorbent[1–2].heat_capacity` | Table 2 | |
| extended Langmuir, q_s = 6.335 / 11.344 mol/kg for both Kr and Xe | `adsorbent[1–2].isotherm[*].m1` = `qs_ac` / `qs_13x`, kind `extended_single_site_langmuir_p` | Table 1; Table 2 | |
| b_0,Kr / b_0,Xe = 2.546 × 10⁻⁵ / 1.690 × 10⁻⁵ bar⁻¹ (AC); 2.694 × 10⁻⁶ / 2.352 × 10⁻⁶ bar⁻¹ (13X) | `adsorbent[1–2].isotherm[*].b1` (Pa⁻¹) | Table 2 | × 10⁻⁵ bar/Pa. Check: 2.546 × 10⁻⁵ exp(22000 / (8.314 × 303)) = 0.158 bar⁻¹ = Table 2 b_Kr at 303 K; the other three agree to 3 digits |
| (−ΔH_Kr) / (−ΔH_Xe) = 22 / 28 kJ/mol (AC), 25 / 32 kJ/mol (13X) | `adsorbent[1–2].isotherm[*].q1` and `adsorbent[1–2].heat_of_adsorption[*]` = `dH_*_ac` / `dH_*_13x` | Table 2 | the same value in the isotherm and the energy balance; isosteric convention |
| equilibrium theory, q̄ = q* | `adsorbent[1–2].kinetics[*].k` = `k_ldf_kr`, `k_ldf_xe` = 50 s⁻¹ (constant LDF) | Table 1 "Adsorption kinetics"; Sect. 2 | **deviation**: the engine has no instantaneous-equilibrium rate; a fast LDF stands in. Step 6 checks the effect of k |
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
| equalisation top to top | DPE `Equalisation out` ↔ PPE `Equalisation in`: connected valves, `step[DPE].top[Equalisation out].valve.cv` = `step[PPE].top[Equalisation in].valve.cv` = 0.5 mol/(s bar) | Fig. 3 (top-to-top arrow); Sect. 2 p. 5 "Overall and component-wise mass balance errors at CSS ranged from 0.001% to 0.01%" (so the paper's equalisation conserves the gas) | **assumption**: the paper gives no equalisation model (checked: Sect. 2, Table 1, Sect. 3, Sect. 4.2; no supplementary information). The beds equalise within the 10 s step for any C_v from 0.25 to 2, and the KPIs change by < 0.01 points over that range. The beds meet at 3.58 bar at 9 bar, not at the paper's 5.0 (Step 5) |
| BD and PR profiles | exponential, factor 100, over the step | Fig. 8a (exponential-looking approaches) | **assumption** (the paper's valve model is not given) |
| 50 cells | `layer[1].cells` | the paper: second-order centred differences, 100 nodes | step 6 checks the grid |
| CSS | `css.method` = 3, `settings.acceleration_method` = 2 (Anderson), default `css.min_cycles` (5) | Sect. 2 p. 5: Δ purity and Δ recovery < 10⁻⁵ between cycles; 30–40 cycles | the engine reaches CSS in 24–64 cycles. Anderson gives the same KPIs as plain cycling. Isothermal Run 26 has a plateau at cycles 4–6 (recovery 57.0 %), then drifts to 50.8 % by cycle 20 and stays there to cycle 60. The CSS check does not count a cycle whose state change rose on the previous cycle, so the run continues past the plateau and stops at cycle 23 (50.80 %). Before that check, the run stopped at cycle 6 and the suite set `css.min_cycles` = 40. Without the 40-cycle minimum, the KPIs of all 28 runs move by at most 0.0034 points |
| KPIs | `build::SetKPI` for Kr: feed AD `Feed`; product AD `Product` and `Purge draw`; recycle PU `Purge` and the PR inlet. A second KPI for Xe on BD bottom and PU bottom gives the offgas | Eqs. 1–4 | recovery = (product − purge − PR) / feed, as Eq. 2. Offgas Kr purity = 1 − Xe purity of BD + PU. Productivity = `productivity_mass` / M_Kr × 3600 mol/(kg h), per kg of one bed, as Eq. 3 |
| LDF coefficient, Runs 27–28 | `adsorbent[1–2].kinetics[*].k` = 15 D_e / r_p² = 1.41 / 1.40 s⁻¹ | Table 2: D_e,Kr = 9.4 × 10⁻⁸, D_e,Xe = 9.3 × 10⁻⁸ m²/s; r_p = d_p / 2 | **assumption**: the Glueckauf form; the paper gives D_e but not its LDF formula |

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
| Numerics | centred differences, 100 nodes, tolerances 10⁻⁶ | finite volumes, `weno_scaled`, IDA |

## Step 4: data

Every compared value is printed in Tables 4–6 (`reference_values.csv`,
173 rows). The text also prints the equalisation pressures and the 40 K
temperature swing at 9 bar; these are in the CSV as approximate rows and are
not compared. Figs. 8 and 9 are not digitised.

## Step 5: metrics

Engine minus paper at the paper's P/F, 50 cells, valve equalisation.
Purity, recovery and offgas in percentage points; productivity relative.
The test bounds are these errors rounded up with a small margin (`kRuns` in
`luberti_2026.cpp`, the measured error in the comment of each row).

| Runs | Purity | Recovery | Productivity | Offgas purity |
|---|---|---|---|---|
| 1–4 (AC, 3 bar) | +0.01 to +0.08 | −2.9 to −3.2 | −15 to −28 % | +0.3 |
| 5–8 (AC, 6 bar) | +0.01 to +0.10 | −5.2 to −5.8 | −22 to −26 % | +0.5 to +0.6 |
| 9–12 (AC, 9 bar) | +0.01 to +0.10 | −8.5 to −9.3 | −30 to −35 % | +0.8 to +1.1 |
| 13–16 (13X, 3 bar) | −0.26 to +0.02 | −1.5 to −2.7 | −5 to −10 % | +0.3 to +0.4 |
| 17–20 (13X, 6 bar) | −0.00 to +0.05 | −5.5 to −6.3 | −16 to −18 % | +0.7 to +1.1 |
| 21–24 (13X, 9 bar) | +0.01 to +0.07 | −9.5 to −10.6 | −24 to −26 % | +1.3 to +1.7 |
| 25–26 (isothermal) | +0.01 to +0.10 | −25.7 to −26.2 | −32 to −34 % | +11.4 to +12.9 |
| 27–28 (LDF) | +0.01 to +0.05 | −7.1 to −7.3 | −20 to −27 % | +0.8 to +0.9 |

All 28 runs reach CSS, and the Kr balance closes: at Run 21 the recovery
(34.50 %) implies an offgas purity of 89.70 %, and the engine gives 89.71 %.
The pattern:

- At the paper's P/F the engine reaches the target purity, or more, and it
  recovers less. The gap grows with the pressure.
- The gap is not a P/F offset. At matched purity it stays: 13X at 9 bar,
  P/F 0.46 gives 99.91 % / 35.7 % against Run 21's 99.90 % / 45.0 %.
- **The equalisation pressure.** The beds meet at 3.58 bar at 9 bar
  (paper: 5.0). The PPE bed then starts PR 1.4 bar lower, so PR takes more
  product. This agrees with a recovery gap that grows with the pressure.
- A hand check with the paper's Table 2 isotherm (pure Kr, 13X, two
  identical beds, closed, isothermal) puts a conserving equalisation from
  9 and 1 bar at 4.3 bar at 303 K, and at 3.0 bar at the engine's start
  temperatures of the two steps (321 and 286 K). From 9 to 5 bar the DPE
  bed gives 0.74 mol; from 1 to 5 bar the PPE bed takes 1.03 mol (303 K).
  The Langmuir curvature takes more gas per bar at low pressure. Thus the
  paper's three statements (the beds meet at (P_AD + P_BD)/2; the mass
  balance closes to 0.01 %; the Table 2 isotherm) do not agree for two
  identical beds.
- The imposed form (`LUBERTI_IMPOSED_PE`: both beds follow a ramp to
  (P_AD + P_BD)/2) reproduces Fig. 8a and 8b and about halves the recovery
  gap (at most 1.6, 2.4 and 5.3 points low at 3, 6 and 9 bar, against 3.2,
  6.3 and 10.6 with valves). But it does not conserve
  the gas: at 9 bar, P/F 0.47, the DPE bed gives 0.257 mol and the PPE bed
  takes 0.533 mol per cycle, and the Kr balance does not close (recovery
  39.7 % implies offgas 88.9 %, the engine gives 90.5 %). The suite does not
  use it.
- The end-of-AD profiles (imposed form, P/F 0.44) agree with Fig. 9a and 9b
  by eye: at z/L = 0.5, y_Kr 0.975 (paper about 0.97) and q_Kr 2.33 mol/kg
  (about 2.15).

## Open items

- **Equalisation pressure (open disagreement).** A conserving equalisation
  of this deck meets at 3.58 bar at 9 bar; the paper's beds meet at
  5.0 bar. The hand check above says that the paper's own isotherm cannot
  give 5.0 bar with a conserving equalisation of two identical beds. The
  paper does not describe its equalisation model. The model papers that it
  cites (refs. 7, 9 and 11, earlier gPROMS models of the same authors) can
  give the valve and boundary equations. Otherwise, a question for the
  authors.
- **Isothermal runs 25–26 (open disagreement).** The engine recovers 51–54 %
  against the paper's 77–80 %. Even with almost no purge (P/F 0.11 / 9) the
  recovery is only 65 %. Thus the purge alone does not explain the gap.
- **Early CSS (closed).** The engine's CSS check passed at cycle 7 on a
  plateau in isothermal Run 26 (see Step 2). The CSS check now refuses a
  rising state change, and the suite uses the default `css.min_cycles`.
- Step 4: digitise Figs. 8 and 9 and compare the curves.
- Step 6 (attribution): the LDF coefficient (k = 50 s⁻¹ against
  equilibrium), the grid (50 against the paper's 100 nodes), the ε factor on
  k_z and h_w, the adsorbed-phase heat capacity, the ideal gas against
  Peng–Robinson.
- Step 7 (report).
