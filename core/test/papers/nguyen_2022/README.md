# Nguyen et al. (2022) — CO₂ breakthrough on CALF-20

## Citation

> Nguyen, T.T.T., Lin, J.-B., Shimizu, G.K.H., Rajendran, A. *Separation of CO₂
> and N₂ on a hydrophobic metal organic framework CALF-20.* Chemical Engineering
> Journal 442:136263 (2022).
> DOI: [10.1016/j.cej.2022.136263](https://doi.org/10.1016/j.cej.2022.136263)

This is a different publication from `../nguyen_2023` (the VSA-cycle paper,
DOI 10.1016/j.cej.2022.139550), which cites it as its ref. [10].

### Source of record (re-validation, 2026-12-18)

The published text is closed access (no open copy or repository copy exists). The
re-validation uses two open sources:

- **The thesis.** T.T.T. Nguyen, *Humid post-combustion CO₂ capture by vacuum swing
  adsorption using CALF-20*, PhD thesis, University of Alberta (2021), ERA handle
  [a5615f1a-b04a-453f-bfad-2a3776b5dd24](https://era.library.ualberta.ca/items/a5615f1a-b04a-453f-bfad-2a3776b5dd24).
  Chapter 2 is the paper: the same equations, tables and figures, with
  thesis numbers. Its appendix holds Tables A2.1 and A2.2.
- **The paper's supporting information** (Elsevier, `mmc1.pdf`, 2 pages, open). It
  gives the pellet shape (Fig. S1), Tables S1 and S2 (= thesis Tables A2.1 and
  A2.2), Fig. S4 (more CO₂/N₂ runs) and Table S3 (the same column and transport
  values, for the paper's cycle study).

The paper's solver is described only by reference: "The details of the solution
methodology can be found in the previous study [109]" (thesis Sect. 2.4.1). Ref.
[109] is Haghpanah et al., Ind. Eng. Chem. Res. 52 (2013) 4249,
DOI 10.1021/ie302658y (see `../haghpanah_2013`).

The code and this README use the **paper's** numbers. The thesis numbers are:

| Paper | Thesis | Content |
|---|---|---|
| Sect. 2 | Sect. 2.2, SI Fig. S1 | synthesis, pellets |
| Sect. 3.2 | Sect. 2.3.2 | DCB apparatus, thermocouple 1.82 cm from the outlet |
| Sect. 4.1, Eqs. 1–9 | Sect. 2.4.1, Eqs. 2.1–2.9 | column model |
| Fig. 2d | Fig. 2.3d | isosteric heats |
| Table 2 | Table 2.2 | simulation parameters |
| Table 3, Eq. 20 | Table 2.3, Eq. 2.20 | extended dual-site Langmuir |
| Figs. 4, 5 | Figs. 2.6, 2.7 | the breakthrough curves of the tests |
| Table A2.1 (thesis) | SI Table S1 | the conditions and loadings of each run |

Labelled **[published text]** below: items that only the published text could
settle. They are also in the open items.

## Files

| File | Purpose |
|------|---------|
| `nguyen_2022.cpp` | `Nguyen2022Test`: the six breakthrough experiments, each saved as an example deck |
| `nguyen_2022.h`   | `Nguyen2022Fixture`: the column, CALF-20, the transport and the feed of one case |
| `assets/` (git-ignored) | local copies of the thesis and the SI; never committed |

The measured curves and the paper's model curves are in
[`core/data/nguyen_2022/`](../../../data/nguyen_2022/) (its README records how they were digitised).

## Reproduced cases

Fig. 4 is single-component CO₂ (balance helium) at 50 cm³/min. Fig. 5 is CO₂/N₂
(no helium) at 100 cm³/min. The column starts full of helium (Sect. 3.2).
Conditions and the measured CO₂ loadings: thesis Table A2.1 (= SI Table S1).

| Test (`Nguyen2022Test.*`) | Example deck | Feed | Flow [cm³/min] | T [°C] | P [bar] | q*_CO₂ [mol/kg] |
|---|---|---|---|---|---|---|
| `Fig4_100pct` | `Nguyen2022_Fig4_100pct` | 100 % CO₂ | 50 | 22.4 | 0.97 | 2.945 |
| `Fig4_70pct` | `Nguyen2022_Fig4` | 70 % CO₂, 30 % He | 50 | 22.3 | 0.97 | 2.744 |
| `Fig4_50pct` | `Nguyen2022_Fig4_50pct` | 50 % CO₂, 50 % He | 50 | 22.4 | 0.97 | 2.510 |
| `Fig5_30pct` | `Nguyen2022_Fig5_30pct` | 30 % CO₂, 70 % N₂ | 100 | 21.8 | 0.98 | 2.392 |
| `Fig5_15pct` | `Nguyen2022_Fig5` | 15 % CO₂, 85 % N₂ | 100 | 20.3 | 0.97 | 2.101 |
| `Fig5_5pct` | `Nguyen2022_Fig5_5pct` | 5 % CO₂, 95 % N₂ | 100 | 23.4 | 0.97 | 1.514 |

## Provenance (re-validated 2026-12-18 from the thesis and the SI)

| Deck value | Value | Source | Note |
|---|---|---|---|
| Column inner / outer diameter | 0.0282 / 0.0318 m | Table 2 | wall 1.8 mm |
| Bed length | **0.0782 m** | derived: m / (ρ_p (1 − ε) A) = 0.0167 / (570 × 0.6 × 6.246 × 10⁻⁴) | Table 2 and Sect. 3.2 give 0.0786 m. The Table 2 values are 0.5 % inconsistent; the deck keeps the measured mass (attribution: +0.5 to +0.7 pp on the fronts) |
| Adsorbent mass | 16.7 g | Table 2, Sect. 3.2 | |
| Bed voidage, particle density | 0.4, 570 kg/m³ | Table 2 | ε from a He/Ar breakthrough, ρ_p measured (Sect. 5.4) |
| Particle voidage, tortuosity | 0.35, 3 | Table 2 ("assumed", from Haghpanah et al.) | used in the LDF coefficient only |
| Gas holdup | bed voidage only | Eqs. 1–3 | the adsorbent's particle voidage is 0 in the deck |
| Particle diameter | **1.2 mm (derived)** | SI Fig. S1: cylinders 1.0 mm in diameter, 1.0–3.0 mm long | Sauter diameter 6V/S = 1.5 d L / (L + d/2) at the mean length L = 2.0 mm: 1.5 × 1.0 × 2.0 / 2.5 = 1.2 mm (1.0 mm at L = 1 mm, 1.29 mm at L = 3 mm). The r_p of the paper's model is not printed **[published text]**. Was 1.5 mm (an assumption). Sensitivity: below |
| Isotherm | extended dual-site Langmuir, concentration form, equal-energy-site N₂ | Table 3, Eq. 20 | parameters copied unchanged |
| LDF coefficient | macropore with the capacity factor, D_m 1.496 × 10⁻⁵ m²/s | Eq. 5, Table 2 | engine preset `macropore_capacity` (k = 15 ε_p D_m / (τ r_p² K), with K = ε_p + ρ_p q*/c; the paper has ρ_p q*/c). Eq. 5 writes D_p; D_p = D_m / τ is the form of the paper's solver |
| Heats of adsorption | 38, 15 kJ/mol | Fig. 2d (isosteric, about 37.5 and 15 kJ/mol) | read from the figure. Table 2 does not list the values of the paper's model **[published text]** |
| Gas heat capacity | constant: CO₂ 841, N₂ 1040, He 5200 J/(kg K), used per mole | Table 2 (NIST) | 37.01, 29.13, 20.81 J/(mol K) |
| Adsorbed-phase heat capacity | equal to the gas's | Table 2 ("assumed") | Sect. 5.4 calls it "of the adsorbent" in one sentence; Table 2 and Eq. 8 make it the adsorbed phase |
| Adsorbent heat capacity | 1371 J/(kg K) | Table 2 (fitted) | |
| Wall | 7800 kg/m³, 502 J/(kg K), 16 W/(m K) | Table 2 | |
| Wall-end condition | **fixed at ambient** | the paper's solver, ref. [109]: Haghpanah et al. 2013, Eq. 12 (T_w = T_a at both ends) | was zero flux (an assumption). Approved form change, 2026-12-18 |
| h_in, h_out | 6.963, 14 W/(m² K) | Table 2 (fitted) | |
| Axial conduction K_z | 0.4 W/(m K) | Table 2 (fitted) | |
| Axial dispersion | **Ruthven per component: D_L,i = 0.7 D_m,i + v r_p, D_m,i mixture-averaged (Chapman–Enskog, Wilke's equation)** | Eq. 6: D_L = 0.7 D_m + v r_p with one D_m = 1.496 × 10⁻⁵ | the engine has no single-D_m Ruthven option. The difference is an attribution row below |
| Pressure drop | Blake–Kozeny (Darcy, 150) | Eq. 7 | |
| Gas viscosity | **1.812 × 10⁻⁵ Pa s, constant** | Table 2, assumption v (Sect. 4.1) | was the engine's polynomial |
| Cells | 30 | Sect. 4.1 | grid-converged (below) |
| Flow, T, P, feed gas | per case (table above) | thesis Table A2.1 = SI Table S1 | the flow is taken at the feed conditions. Whether the MFC flows are at standard conditions is not stated **[published text]** |
| Ambient, initial and feed temperature | the run's T | Table A2.1 | Sect. 4.1: the lab temperature varied by at most 0.5 °C |
| Thermocouple | 1.82 cm from the outlet (z = L − 0.0182 m) | Sect. 3.2 | the Fig. 5 caption says z = 0.75 L (0.3 K effect, attribution) |

Bold entries are derived values or differ from the paper.

### Assumptions

| Assumption | Status |
|---|---|
| Particle diameter | closed: derived from the SI pellet shape (1.2 mm); the paper's r_p is not printed |
| Wall-end condition | closed: the paper's solver (Haghpanah Eq. 12) |
| Heats of adsorption read from Fig. 2d | open **[published text]** |
| Bed length from the mass | kept (0.5 % inconsistency of Table 2) |
| Flow at the feed conditions | open **[published text]**; the dimensionless-time curves are mostly insensitive to it |

## Model-form audit (2026-12-18)

| Item | Paper (thesis Ch. 2, solver ref. [109]) | Deck | Status |
|---|---|---|---|
| Isotherm, competition | extended DSL, EES for N₂ (Eq. 20, Table 3) | `extended_dual_site_langmuir_c`, the same parameters | same |
| Rate model | LDF, k = 15 ε_p D_p c / (r_p² q*) (Eq. 5) | `macropore_capacity` | same |
| Dispersion | D_L = 0.7 D_m + v r_p, one D_m (Eq. 6) | Ruthven, D_m,i per component | differs; no engine option (open item). Size: attribution |
| Axial conduction | constant K_z (Eq. 8) | `HeatDispersionModelConstant` 0.4 | same |
| Bed–wall, wall–ambient heat transfer | h_in, h_out constant (Eqs. 8, 9) | constant 6.963, 14 | same |
| Wall balance | axial conduction K_w (Eq. 9), ends at T_a (ref. [109]) | wall balance with fixed ends at T | **changed** from zero flux |
| Pressure drop | Darcy with 150 (Eq. 7) | Blake–Kozeny | same |
| Gas properties | ideal gas, constant μ 1.812 × 10⁻⁵ Pa s, constant C_p per species | ideal gas; C_p `constant`; μ `constant` 1.812 × 10⁻⁵ Pa s | **changed** μ from the engine's polynomial (the pressure drop is < 0.03 bar: one y_CO₂ NRMSE moved by 1 × 10⁻⁵, nothing else) |
| Thermal equilibrium solid–gas | instantaneous (assumption vi) | one bed temperature | same |
| Carrier gas | He (Fig. 4), N₂ (Fig. 5); He initially | the same | same |

## Validation

### The data were the paper's model curves (2026-11-12)

The curves in `core/data/nguyen_2022/Fig{4,5}/` that the tests used until
2026-11-12 trace the paper's **simulation lines**, not its measured markers.
Those files are now in `paper_model/` and give the "vs paper model" (code-to-code)
metrics. The measured markers were re-digitised from the figures (`Y_CO2`,
`T_CO2` and the outlet `Y_N2` of Fig. 5). The data README records the method and
the 2026-12-18 check against the thesis figures.

### Results (2026-12-18)

Every case is a prediction with the paper's values; nothing is fitted. Signed
errors (simulation minus reference). Front: the time at half the feed fraction.
NRMSE: y_CO₂ RMSE over the feed fraction. T RMSE and peak: the thermocouple.

| Case | Front | y_CO₂ NRMSE | T RMSE [K] | Peak [K] | y_N₂ RMSE |
|---|---|---|---|---|---|
| Fig4_100pct | +6.0 % | 0.239 | 5.87 | +3.67 | – |
| Fig4_70pct | +4.1 % | 0.098 | 3.84 | +0.71 | – |
| Fig4_50pct | +12.6 % | 0.173 | 4.54 | +0.67 | – |
| Fig5_30pct | −4.5 % | 0.099 | 3.86 | −3.74 | 0.091 |
| Fig5_15pct | +8.6 % | 0.170 | 2.03 | −2.66 | 0.041 |
| Fig5_5pct | −8.1 % | 0.083 | 1.13 | +0.43 | 0.026 |

Against the paper's model curves (code to code):

| Case | Front | y_CO₂ NRMSE | T RMSE [K] | Peak [K] |
|---|---|---|---|---|
| Fig4_100pct | −2.2 % | 0.104 | 1.72 | +1.78 |
| Fig4_70pct | −0.8 % | 0.023 | 1.24 | +0.18 |
| Fig4_50pct | −2.4 % | 0.041 | 1.05 | +0.10 |
| Fig5_30pct | +2.8 % | 0.104 | 5.70 | −3.83 |
| Fig5_15pct | −1.3 % | 0.091 | 3.48 | −2.72 |
| Fig5_5pct | −2.4 % | 0.139 | 0.72 | +1.03 |

CO₂ loading at the feed (the isotherm, Table 3) against the loading of each run's
mass balance (Table A2.1): +2.2, +2.4, +5.2 % (Fig. 4: 100, 70, 50 %) and +1.2,
+2.4, −1.4 % (Fig. 5: 30, 15, 5 %).

The paper's own model against the same measured markers (its digitised lines,
the same metrics, 2026-11-12): fronts +7.6, +5.0, +15.4, −9.6, +10.0, −5.8 %;
y_CO₂ NRMSE 0.10–0.31; thermocouple RMSE 1.5–5.3 K, with the peaks within
0.1–1.9 K of the measurement. Skarstrom places the fronts as well as the
published model (closer in five of six cases).

Tolerances: the measured error × 1.1, rounded up to two significant figures,
with floors of 0.002 (front times, loadings) and 0.2 K (peaks). The measured
errors are in a comment above each case in `nguyen_2022.cpp`. Every bound was
reset on 2026-12-18; no earlier bound is kept (for example, the Fig4_100pct
y_CO₂ NRMSE bound was 0.33 against a measured 0.167, now 0.27 against 0.239).

### Attribution (2026-12-18, one change at a time from the deck above)

Fronts and peaks against the measurement, Fig. 4 (100 / 70 / 50 %) and Fig. 5
(30 / 15 / 5 %):

| Change | Fronts | Peaks [K] | Other |
|---|---|---|---|
| **deck (wall ends at ambient, d_p 1.2 mm, constant μ)** | +6.0 / +4.1 / +12.6; −4.5 / +8.6 / −8.1 % | +3.7 / +0.7 / +0.7; −3.7 / −2.7 / +0.4 | fronts vs paper model −2.2 / −0.8 / −2.4; +2.8 / −1.3 / −2.4 % |
| wall ends zero flux (the deck before) | +3.6 / +1.3 / +9.5; −7.3 / +5.5 / −9.7 % | +6.8 / +4.2 / +3.6; −1.6 / −0.6 / +1.3 | fronts vs paper model −4.5 / −3.6 / −5.1; −0.2 / −4.0 / −4.2 %; Fig. 4 peaks vs paper model +4.9 / +3.7 / +3.0 K |
| viscosity from the engine's polynomial (the deck before) | unchanged (< 0.005 pp) | unchanged | one y_CO₂ NRMSE (Fig5_5pct) moves by 1 × 10⁻⁵; the pressure drop is < 0.03 bar |
| d_p 1.0 mm / 1.29 mm / 1.5 mm | within 0.05 pp | within 0.1 K | y_CO₂ NRMSE within 0.003, y_N₂ RMSE within 0.002 |
| one D_m: constant D_L = 0.7 × 1.496 × 10⁻⁵ + v_feed r_p (1.25 × 10⁻⁵ Fig. 4, 1.45 × 10⁻⁵ m²/s Fig. 5) | +9.0 / +6.1 / +14.0; Fig. 5 within 0.05 pp | +5.8 / +3.9 / +3.4; Fig. 5 within 0.15 K | Fig. 4 fronts vs paper model +0.5 / +1.1 / −1.2 %; y_CO₂ NRMSE 0.44 / 0.18 / 0.20; y_N₂ RMSE 0.26 / 0.13 / 0.035 |
| bed length 0.0786 m (Table 2) | +0.5 to +0.7 pp on every front | within 0.1 K | |
| CO₂ heat of adsorption 35.06 kJ/mol (−ΔU_b) | +0.3 to +1.6 pp | −2.3 / −1.8 / −1.3; −1.6 / −1.0 / −0.3 | |
| N₂ heat of adsorption 0 / 17.96 / 30 kJ/mol (Fig. 5) | within 0.3 pp | +0.5 / −0.1 / −0.5 (30 %); +0.3 / −0.1 / −0.3 (15 %) | |

Earlier one-factor runs (2026-11-12, from the deck before the audit of that date) that
still hold: the paper's gas heat capacity moves the fronts by < 0.1 %; the gas
holdup in the pores moves the Fig. 4 fronts by −0.6 to −1.1 %; the thermocouple at
0.75 L moves the peaks by about 0.3 K; a calibration of C_p,s, h_in, h_out and K_z
on Fig. 4 makes the Fig. 5 temperatures 5–7 K worse; neither unit slip in the
heat capacities reproduces the paper's model temperatures.

What the attribution says:

1. **The Fig. 4 peak excess (6–8 K before) was the wall-end condition.** With the
   paper's solver form (ends at ambient) the Fig. 4 peaks are +0.7 to +3.7 K above
   the measurement and within 0.1–1.8 K of the paper's model (T RMSE vs the model
   1.0–1.7 K). The trade-off: the Fig. 4 fronts move 2.4–3.2 pp later (away from
   the measurement, toward the paper's model), and the Fig. 5 peaks drop by
   2.1–2.2 K (30 %, 15 %).
2. **The remaining Fig. 4 front gap to the paper's model (−0.8 to −2.4 %) is the
   single D_m.** With the paper's single D_m the Fig. 4 fronts agree with the
   paper's model within 1.2 %. With He as the carrier, D(CO₂–He) ≈ 6 × 10⁻⁵ m²/s is
   four times the paper's value, so the per-component dispersion is closer to the
   measurements (y_CO₂ NRMSE 0.24 / 0.10 / 0.17 against 0.44 / 0.18 / 0.20, y_N₂
   RMSE 0.09 / 0.04 / 0.03 against 0.26 / 0.13 / 0.035).
3. **The fronts against the measurement** have mixed signs (−8.1 to +12.6 %), as
   have the paper's model's (−9.6 to +15.4 %). Part of the Fig. 4 error is the
   isotherm: it is 2.2–5.2 % above each run's own mass-balance loading, and the
   front time scales with the loading. The rest is the run-to-run scatter that
   neither model captures.
4. **The Fig. 5 peaks of the 30 % and 15 % feeds are 2.7–3.7 K low**, against the
   measurement and the paper's model alike. The wall ends give 2.1 K of this. The
   N₂ heat of adsorption (≤ 0.5 K), the particle diameter, the dispersion and the
   bed length do not explain the rest. Open item.

### Open items

- **[published text]** The heats of adsorption and the particle radius of the
  paper's model; whether the published Table 2, Eqs. 1–9 and Figs. 4–5 differ from
  the thesis; whether the flows are at standard conditions.
- The Fig. 5 peaks of the 30 % and 15 % feeds are 2.7–3.7 K below the measurement and
  the paper's model (attribution 4). The cause is not found.
- A single-D_m option of the Ruthven dispersion (the paper's Eq. 6) is not in the
  engine. Its effect is in the attribution table.
- The run-to-run scatter of the measured fronts (mixed signs).
- SI Fig. S4 holds four more CO₂/N₂ runs (40, 50, 70, 80 % CO₂; conditions in
  Table S1). They are not digitised.

### Grid and advection scheme (2026-11-04)

History: this study compared the decks of the time with the curves then in `core/data/nguyen_2022/Fig{4,5}/`, which are the paper's model lines (now `paper_model/`), not measurements, and its case names are the old ones. The grid result holds: 30 cells are converged.

The decks keep their 30 cells and now run WENO, the engine's default then (`weno_scaled`
since 0.28), instead
of first-order upwind. A grid study (10-160 cells, Richardson extrapolation;
[Numerics](../../../../docs/numerics.md#advection-schemes)) found the CO2
half-feed time within 0.5 % of its grid limit on 10 (Fig. 4) and 21 (Fig. 5)
WENO cells (11 and 26 upwind), so 30 cells are converged. The outlet curves
are sharper: every NRMSE rose by 0.001-0.017, the front times moved by less
than 0.3 % (19 s of 7400 for the 5 % feed, whose error fell from 0.31 % to
0.06 %; that bound was tightened). Before: upwind; after: WENO; both on 30
cells (bold: changed bound).

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| Fig4_BinaryBreakthrough | outlet y_CO2 | 0.7 | 0.05689 | 0.06231 | 0.08128 → 0.08901 | 0.1 |
| Fig4_BinaryBreakthrough | CO2 front time (y_CO2 = y_feed/2) | 1747.30 | 1730.66 | 1733.98 | 0.009525 → 0.007626 | 0.027 |
| Fig4_Binary_100pct | outlet y_CO2 | 1.00 | 0.1021 | 0.1053 | 0.1021 → 0.1053 | 0.12 |
| Fig4_Binary_100pct | CO2 front time (y_CO2 = y_feed/2) | 1258.45 | 1248.50 | 1250.91 | 0.007906 → 0.00599 | 0.017 |
| Fig4_Binary_50pct | outlet y_CO2 | 0.5 | 0.04642 | 0.0486 | 0.09283 → 0.0972 | 0.14 |
| Fig4_Binary_50pct | CO2 front time (y_CO2 = y_feed/2) | 2441.30 | 2360.61 | 2364.22 | 0.03305 → 0.03158 | 0.06 |
| Fig5_TernaryBreakthrough | outlet y_CO2 | 0.15 | 0.01132 | 0.01275 | 0.0755 → 0.08497 | 0.097 |
| Fig5_TernaryBreakthrough | CO2 front time (y_CO2 = y_feed/2) | 3364.00 | 3206.85 | 3202.04 | 0.04672 → 0.04814 | 0.059 |
| Fig5_Ternary_30pct | outlet y_CO2 | 0.3 | 0.02911 | 0.03033 | 0.09704 → 0.1011 | 0.13 |
| Fig5_Ternary_30pct | CO2 front time (y_CO2 = y_feed/2) | 1708.31 | 1727.23 | 1727.87 | 0.01108 → 0.01145 | 0.039 |
| Fig5_Ternary_5pct | outlet y_CO2 | 0.05 | 0.006039 | 0.006875 | 0.1208 → 0.1375 | 0.15 |
| Fig5_Ternary_5pct | CO2 front time (y_CO2 = y_feed/2) | 7397.26 | 7420.14 | 7401.34 | 0.003093 → 0.0005517 | **0.026 → 0.0026** |
