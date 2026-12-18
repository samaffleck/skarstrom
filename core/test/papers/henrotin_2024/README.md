# Henrotin et al. (2024): CO₂/N₂ VPSA pilot, zeolite 13X against MIL-160(Al)

## Citation

> A. Henrotin, N. Heymans, M.E. Duprez, G. Mouchaham, C. Serre, D. Wong,
> R. Robinson, D. Mulrooney, J. Casaban, G. De Weireld (2024), *Lab-scale pilot
> for CO₂ capture vacuum pressure swing adsorption: MIL-160(Al) vs zeolite 13X*,
> Carbon Capture Science & Technology **12**, 100224.
> DOI: [10.1016/j.ccst.2024.100224](https://doi.org/10.1016/j.ccst.2024.100224)
> (CC BY-NC-ND 4.0), with its Supporting Information.

## System

The UMONS VPSA pilot: three columns of 30 cm × 7.01 cm (1.157 L), filled with
zeolite 13X pellets (Honeywell Fluka, 800.2 g per column) or MIL-160(Al)
pellets (MOF Technologies, 446 g per column). The feed is 1 Nm³/h of 15/85
CO₂/N₂. The cycle is the 3-bed 6-step dual-reflux cycle of Khurana & Farooq
(2016), adapted to three beds (Fig. 2): adsorption at 2 bar, heavy reflux (HR),
co-current evacuation (co-evac), counter-current evacuation (cn-evac, the CO₂
product, 0.1 bar), light reflux (LR) and light product pressurisation (LPP).
The authors ran a design of experiments of 28 runs on 13X and 42 runs on
MIL-160(Al) (SI Tables S2, S3) and report the best runs in Table 4. They also
measured one breakthrough curve per adsorbent (Section 3.1).

The paper reports experiments only. It has no process model; the isotherm fits
(SI Table S1) and the IAST calculations are the authors' only model results.

## Files

| File | Purpose |
|---|---|
| `henrotin_2024.cpp` | GoogleTest suite `Henrotin2024Test`: one `TEST_F` per case below |
| `reference_values.csv` | the published numbers the suite compares with (table / section of each) |
| `../../../../examples/henrotin_2024.py` | builds every case from scratch; `--save-decks` writes the shipped decks; `--calibrate` fits the two calibrated values; `--doe` runs the SI tables |
| `../../../data/henrotin_2024/` | the digitised curves of Figs. 5, S4 and S5 and the printed DOE tables (its README gives the method and the accuracy) |
| `examples/decks/Henrotin2024_*.json` | the four shipped decks (two breakthroughs, one cycle deck per adsorbent) |

The suite loads the shipped decks. The script is their complete description:
`python/tests/test_examples_build.py` checks that the script builds each
shipped deck exactly. The cycle deck of an adsorbent is set to experiment 23
(13X) or 27 (MIL-160(Al)), the two runs of Figs. S4 and S5. The suite runs the
other Table 4 experiments on the same deck with the experiment's user
variables (`t_ads`, `t_LR`, `t_co`, `Q_LR`, `p_co`).

## Reproduced cases

| Case | What | Compared with |
|---|---|---|
| `Isotherms_13X`, `Isotherms_MIL160` | IAST over the SI Table S1 fits, as the deck holds them | Table 3 (working capacity, selectivities) and the Section 3.1 IAST loadings: code to code |
| `Breakthrough_13X`, `Breakthrough_MIL160` | 1 Nm³/h of 15/85 CO₂/N₂ into a clean column at the run's temperature and pressure | the Eq. 7 loading (measured); the Fig. 5 outlet CO₂ and the two thermocouples (digitised) |
| `Cycle_13X_Exp3`, `Cycle_13X_Exp23` | the cycle at experiments 3 and 23 of SI Table S2 | Table 4: purity, recovery (measured); energy, productivity (from the measured flows). Experiment 23: the Fig. S4 column pressure and thermocouples (digitised) |
| `Cycle_MIL160_Exp3`, `_Exp27`, `_Exp36` | the cycle at experiments 3, 27 and 36 of SI Table S3 | Table 4, as above. Experiment 27: Fig. S5 |
| (script) `--doe 13X`, `--doe MIL160` | all 70 runs of SI Tables S2 and S3 | the measured purity and recovery of each run (Calibration) |

## Validation status

| Step | Status |
|---|---|
| 1. Source | done: the paper and the SI read in full (2026-12) |
| 2. Provenance | done: the tables below; every assumption is labelled |
| 3. Model form | done; the vacuum system has two calibrated values (Calibration) |
| 4. Data | done: printed numbers, the DOE tables, and curves digitised from Figs. 5, S4 and S5 (`core/data/henrotin_2024/`) |
| 5. Metrics | done |
| 6. Attribution | done for MIL-160(Al) experiment 27 and 13X experiment 23 |
| 7. Report | this README; not on the showcase page (open items remain) |

## 1. Source

The paper (12 pages) and the SI (Word file: uncertainty formulas, the MIL-160
structure, the isotherm parameters, the breakthrough repeats, the DoE tables,
the pressure and temperature traces of experiments 23 and 27, the response
surface) were read in full. They are kept outside the repository.

## 2. Provenance audit

Paths are the registry paths of the shipped decks (`skarstrom params <deck>
--all`). An **assumption** is a value the paper does not state; it is in bold
where it can change a result by more than the measurement uncertainty.

### Column and adsorbents

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| 0.30 m, 7.01 cm | `layer[1].length`, `bed.diameter` | Section 2.1 | 1.157 L |
| 30 cells, WENO | `layer[1].cells`, `settings.advection_scheme` | - | 30 vs 50 cells: see "Grid" below |
| 1178.83 / 554.65 kg/m³ | `adsorbent[1].density` | Table 2, pellet density | |
| 0.41 / 0.30 | `layer[1].bed_void_fraction` | Table 2, bed porosity | the authors' 1 − ρ_bulk/ρ_pellet |
| 2.05 / 2.49 mm | `layer[1].particle_diameter` | Table 2 | derived: 6V/S of a cylinder of the mean diameter and length (1.61 × 4.50 mm; 2.07 × 4.20 mm) |
| isotherms | `adsorbent[1].isotherm…` | SI Table S1 | 13X: CO₂ dual-site Langmuir, N₂ Langmuir; MIL-160(Al): Langmuir for both. b₀ in 1/bar converted to 1/Pa (× 1e-5) |
| IAST | `adsorbent[1].mixing_rule` | Section 2.3 | the authors' mixing rule |
| CO₂ heat of adsorption 41.21 / 30.49 kJ/mol | `adsorbent[1].heat_of_adsorption[CarbonDioxide]` | Table 3 | |
| N₂ heat of adsorption 22.67 / 18.63 kJ/mol | `adsorbent[1].heat_of_adsorption[Nitrogen]` | SI Table S1 | the Langmuir ΔH, the isosteric heat of the fit; no other value is printed |
| 900 / 1070 J/(kg K) | `adsorbent[1].heat_capacity` | **assumption** (checked: Sections 2-3, Tables 1-3, SI) | 13X: Estupiñan Perez et al. (2019), Table 1. MIL-160(Al): Ferré et al. (2026), Table 2 |
| particle voidage 0.35 | `adsorbent[1].particle_void_fraction` | **assumption** | the same two sources |
| macropore LDF, tortuosity 3 | `adsorbent[1].mass_transfer…` | **assumption** | the rate model of the validated Perez 2019 decks; the paper reports "fast" kinetics only (Section 3.1) |
| 3 mm 316L wall, 8.6 and 10 W/(m² K) | `bed.wall.*`, `layer[1].internal_htc`, `layer[1].external_htc` | **assumption** | the wall is not described; the columns have no temperature regulation (Section 3.1). 8.6: Haghpanah et al. (2013), Table 3; 10: still air |
| Ergun, Ruthven dispersion, LTE | `layer[1].momentum_model`, … | - | engine defaults for a packed column |

The MIL-160(Al) decks load the library entry `mil_160_al_henrotin2024`
(`data/adsorbents/library.json`; `add_library_adsorbent` in the script). The
entry holds the isotherms, the pellet density, the heats of adsorption and the
two assumptions (heat capacity, particle voidage) of this table; the script
adds the rate model. The 13X fits are in the 13X decks only: the library has
other 13X entries, and this one adds no new material.

### Operation

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| 1 Nm³/h of 15/85 CO₂/N₂ | `variable[Q_feed]`, the feed streams | Section 2.2 | 0 °C, 1 atm |
| t_ads, t_LR, t_co, Q_LR, p_co | `variable[…]` | SI Tables S2, S3 | Table 4 runs |
| t_LPP = t_ads − t_LR, t_cn = t_ads − t_LR − t_co | `variable[t_LPP]`, `variable[t_cn]` | Eqs. 1, 2 | |
| p_ads = 2 bar, p_cn = 0.1 bar | `variable[p_ads]`, `variable[p_cn]` | Section 2.2, SI tables | the column sits at 2.07 bar in Figs. S4, S5 |
| light product to the N₂ tank at p_ads (valve, check valve) | the `Light product` streams | Section 2.1 (back-pressure controller) | **assumption**: C_v 1 mol/(s bar) holds the bed within 0.01 bar of p_ads |
| LR: Q_LR from the top of an adsorbing bed | `LR draw` → `LR in` | Section 2.1, Fig. 2 | |
| HR: the LR bed's outflow, through the vacuum pump and the compressor | `LR pump` → `HR in` | Section 2.1 | |
| LPP: from the bed in Ads-2 through a valve | `LPP valve out` ↔ `LPP valve in` | Fig. 2 | **assumption**: C_v 0.01 mol/(s bar); the LPP bed reaches 1.98-2.0 bar, as in Figs. S4, S5 |
| co-evac to p_co: an exponential approach over the step | `Co-evac` top | Section 2.1 (vented, then pumped) | **assumption** on the shape |
| cn-evac and LR: the vacuum pump behind a PID valve with the setpoint p_cn | `Cn pump`, `LR pump` (Pump streams with `setpoint` and `speed`) | Section 2.1 (one scroll pump, PID valve), Section 2.2 (0.1 bar at the pump inlet) | the setpoint approaches p_cn exponentially over 5 s; the power (5 kW) is large, so the speed limits the flow. Figs. S4, S5: the pump holds 0.1 bar only late in cn-evac and not in LR (0.15-0.2 bar) |
| **effective pump speed 2.05 m³/h** | `variable[S_vp]` | **calibrated** (Calibration) | the HiScroll 6 is rated 6.1 m³/h at 1 atm; the gas reaches it through the flow meter, the PID valve and the lines |
| **feed-end dead volume 0.78 L** | `bed.bottom_void.*` | **calibrated** (Calibration) | the filter, the plenum and the lines below each column; not stated. A well-mixed cell of the column's diameter |
| 20 °C feed, ambient and initial bed | `bed.ambient_temperature`, … | **assumption** | Figs. S4, S5: the beds are at 13-21 °C at the end of LPP |
| compressors 0.85, vacuum pumps 0.75, from/to 1 atm | the pumps | Eq. 6 | **assumption**: γ = 1.4 |
| breakthrough: 28.4 °C, 1.39 bar (13X); 25.1 °C, 1.38 bar (MIL) | the breakthrough decks | Section 3.1 | the temperature "stabilized" after the front and the measured inlet pressure |

## 3. Model-form audit

| Item | Paper (pilot) | Deck |
|---|---|---|
| Isotherm and mixing | Langmuir / dual-site Langmuir fits, IAST | the same (`single_site_langmuir_p`, `dual_site_langmuir_p`, mixing rule IAST) |
| Excess vs absolute | the fits are to gravimetric excess loadings | read as absolute loadings: the difference is small below 2 bar |
| CO₂ fit range | CO₂ measured to 1 bar | the CO₂ partial pressure goes above 1 bar in the heavy-reflux step at 2 bar: the fit is extrapolated there, as in the authors' own Table 3 (2 bar) |
| Rate | not modelled | macropore LDF (assumption) |
| Heat | the pilot is not insulated or regulated | LTE, wall with internal and external coefficients (assumption) |
| Product, LR, HR, LPP | tanks, flow controllers, back-pressure controllers | valves to the tank pressure, set flows, connections between the simultaneous steps |
| **Vacuum system** | one scroll pump (6.1 m³/h) behind a PID-controlled valve; the pump cannot hold 0.1 bar during LR | a Pump stream with a pressure setpoint (New in 0.24) and one effective speed at all pressures, calibrated (Calibration). A real scroll pump's speed falls at low suction pressure |
| Dead volume | filters, plenums and lines; not described | one well-mixed void at the feed end, calibrated; none at the top |
| Energy | Eq. 6 on the measured flows | the same form on the simulated flows (`energy_consumption` KPI) |
| Purity, recovery | Eqs. 3, 4: the CO₂ tank | the `Cn-evac` bottom over the two feed streams |

## 4. Data

- `reference_values.csv` holds only numbers printed in the paper or the SI.
- `core/data/henrotin_2024/doe_*.csv` are SI Tables S2 and S3 as printed: the
  settings and the measured KPIs of all 70 cycle runs.
- The curves are digitised (`core/data/henrotin_2024/`, with the method and the
  accuracy in its README): the Fig. 5 breakthroughs (outlet CO₂, the thermocouples
  at 5 and 25 cm) and one cycle of experiments 23 and 27 (Figs. S4, S5: the column
  pressure and the two thermocouples).

## 5. Metrics and errors

Purity and recovery: absolute error in percentage points; energy and the
isotherm numbers: relative error. Curves (digitised): RMSE in the unit of the
curve, or NRMSE over the feed CO₂ (0.15) for the outlet mole fraction. The
productivity is recorded only: the paper divides by an adsorbent volume it does
not state. The peak temperature is recorded only: the paper does not say
exactly where its 91.6 °C thermocouple is.

Measured with 0.23.1.dev0 (Linux, GCC); the isotherm rows with 0.22.1, which
gives the same numbers. The suite asserts each number against a regression
bound: the measured error plus a margin. A bound is not a claim of agreement.

### Isotherms (code to code, relative error)

| Quantity | 13X: engine / paper | error | MIL-160(Al): engine / paper | error |
|---|---|---|---|---|
| IAST CO₂ loading at the breakthrough conditions (mmol/g) | 2.795 / 2.79 | 0.16 % | 1.410 / 1.41 | 0.003 % |
| competitive working capacity 0.1-2 bar, 20 °C (mmol/g) | 1.799 / 1.80 | 0.08 % | 1.900 / 1.97 | **3.5 %** |
| IAST selectivity at 0.1 bar | 853.6 / 852.53 | 0.12 % | 41.79 / 41.90 | 0.26 % |
| IAST selectivity at 2 bar | 873.9 / 871.04 | 0.33 % | 45.08 / 45.23 | 0.32 % |

The engine's IAST reproduces the authors' IAST to 0.3 %, except the MIL-160(Al)
working capacity: Table 3 is 3.5 % above the engine for every definition
tried (competitive or pure CO₂, 20-30 °C). The selectivities at both pressures agree,
so the two loadings that make the working capacity are each correct to 0.3 %;
the Table 3 value is probably computed at other conditions. Not resolved.

### Breakthroughs

| Quantity | 13X: engine / pilot | MIL-160(Al): engine / pilot |
|---|---|---|
| Eq. 7 CO₂ loading (mmol/g), asserted | 2.602 / 2.61 ± 0.24 (−0.01) | 1.295 / 1.41 ± 0.27 (−0.12) |
| outlet CO₂ against Fig. 5, NRMSE, asserted | 0.143 | 0.106 |
| front time at y = 7.5 % (s), asserted | 555 / 638 (−13 %) | 193 / 174 (+11 %) |
| thermocouple at 5 cm against Fig. 5, RMSE (K), asserted | 4.1 | 2.7 |
| thermocouple at 25 cm against Fig. 5, RMSE (K), asserted | 11.3 | 2.7 |
| first rise of the outlet CO₂ (s), recorded | 514 / ~560 | 170 / 130 |
| peak temperature (°C), recorded | 75.6 / 91.6 | 44.2 / 43.7 |

The printed breakthrough times (560 s, 130 s) are the first rise of the outlet
CO₂ in Fig. 5, not the half-height. The suite records the simulated time at
5 % of the feed against them, and asserts the half-height time against Fig. 5.

The loadings are inside the measurement uncertainty. The simulated loading
stops at 99 % of the feed CO₂ (the outlet approaches the feed slowly); the
remaining 1 % adds about 0.02 mmol/g.

- **13X**: the simulated front is 83 s (13 %) early and steeper than the
  pilot's, and the 25 cm thermocouple peaks 16 °C low. The loading is right, so
  the bed capacity is right; the front shape is not. The bed passes 75-90 °C
  behind the front, and the SI Table S1 fits were measured at 20-40 °C: the
  isotherm is extrapolated there. No transport parameter tried (the LDF
  coefficient, the wall, the dead volume) moves the front to 638 s.
- **MIL-160(Al)**: the front is 19 s (11 %) late and the loading is 8 % low,
  inside the uncertainty. The temperatures agree to 2.7 K.

### Cycles (Table 4)

Purity and recovery in %, the error in points; energy in kWh/t CO₂, the error
relative. All runs reach CSS (36-63 cycles, with Aitken acceleration) with no
run-health warning. The decks carry the calibrated vacuum system
(Calibration); all five runs are training runs of the calibration.

| Experiment | Purity: engine / pilot | error | Recovery: engine / pilot | error | Energy: engine / paper | error |
|---|---|---|---|---|---|---|
| 13X 3 | 89.7 / 94.5 ± 1.9 | −4.8 | 60.3 / 64.5 ± 2.1 | −4.2 | 437 / 528.5 | −17 % |
| 13X 23 | 86.4 / 79.7 ± 1.9 | +6.7 | 90.9 / 85.0 ± 2.8 | +5.9 | 219 / 341 | −36 % |
| MIL 3 | 92.4 / 96.0 ± 1.8 | −3.6 | 82.9 / 88.7 ± 2.6 | −5.8 | 301 / 312.3 | −4 % |
| MIL 27 | 87.9 / 90.0 ± 1.8 | −2.1 | 96.4 / 92.7 ± 2.8 | +3.7 | 239 / 367.7 | −35 % |
| MIL 36 | 76.5 / 75.3 ± 2.0 | +1.2 | 97.7 / 95.3 ± 3.4 | +2.4 | 223 / 327 | −32 % |

- **Purity and recovery** are within 7 points in all five runs. Before the
  calibration (the a-priori deck, Attribution) the recovery was 5-35 points
  high in every run.
- **The cycle traces** (Figs. S4, S5, one cycle of experiments 23 and 27):

  | Trace | 13X 23 | MIL 27 |
  |---|---|---|
  | column pressure in cn-evac and LR, RMSE (bar) | 0.095 | 0.108 |
  | thermocouple at 5 cm, RMSE (K) | 4.7 | 7.9 |
  | thermocouple at 25 cm, RMSE (K) | 3.1 | 4.6 |

  The pressure is compared from the end of co-evac to the end of LR, where the
  vacuum pump sets it. The SI does not say which transducer gives it; the suite
  compares the bottom of the bed. The simulated temperature swings are larger
  and faster than the pilot's: the traces agree better if the simulation is
  passed through a first-order lag of about 60 s, which suggests that the
  thermocouples in their immersion sleeves respond slowly. The suite does not
  apply a lag.
- **Energy** is 4-36 % low. Two parts are known: (1) the paper divides by the
  measured CO₂, and the recoveries differ (above); (2) the paper applies Eq. 6
  to the measured flows at the setpoint pressures (`p` in bar, "before" and
  "after" the machine), while the engine integrates the work over the
  simulated pressures. The flows are not printed, so the remainder cannot be
  split further. Recorded as an open item.
- **Productivity** (recorded only) is 1.23-1.99 t/(m³ day) per column volume
  against 1.43-2.11.

## Calibration

The a-priori deck held the light-reflux bed at 0.1 bar and had no dead volume.
Its recovery was 5-35 points above the pilot in every Table 4 run
(Attribution). The pilot's vacuum system is one scroll pump behind a PID valve
(Section 2.1). Figs. S4 and S5 show that it holds 0.1 bar only late in cn-evac
and never in LR (0.15-0.2 bar). The source does not give the speed of the pump
at the bed, or the volume of the lines and the filters. These two values are
fitted to the pilot's measured purity and recovery.

| Value | Deck parameter | Fitted | Standard error | Bounds |
|---|---|---|---|---|
| effective vacuum pump speed (m³/h at suction) | `variable[S_vp]` (× 3600) | 2.05 | 0.09 | 1-3 |
| feed-end dead volume (L) | `bed.bottom_void.volume` (× 1000) | 0.78 | 0.17 | 0.2-1.5 |

- **Method.** `skarstrom.calibrate` (`python examples/henrotin_2024.py
  --calibrate --workers 4`): bounded Levenberg-Marquardt over 16 training runs,
  8 per adsorbent, spread over the factor ranges of SI Tables S2 and S3 (13X 1,
  3, 4, 7, 13, 19, 23, 26; MIL-160(Al) 3, 6, 12, 18, 27, 31, 33, 36). Each run
  has two points, the CO₂ purity and recovery at CSS, weighted by their printed
  uncertainties. Both values are shared: one pump and one set of columns serve
  both adsorbents. The fit stopped at its budget of 400 runs, with the
  objective flat to 0.1 % over the last 10 iterations. The correlation of the
  two estimates is +0.37. The residual variance is 7.2: the model error is
  about 2.7 times the printed measurement uncertainty.
- **The choice of the two values.** One factor at a time, the pump speed and
  the dead volume are the only values that move the recovery and the purity
  by more than the uncertainty in most runs. The internal heat transfer
  coefficient, the wall thickness and a dead volume at the top move them less. A lower pump speed lowers the recovery (CO₂ stays in
  the LR bed and goes to the N₂ product); a dead volume at the feed end lowers
  the purity (it holds N₂-rich gas that goes to the CO₂ product).
- **MIL-160(Al) run 11 is not a training run.** Its measured energy
  (176 kWh/t) is half that of its neighbours, and its recovery is 30 points
  lower: probably a fault in the measured product flow. The model gives 86.4 %
  against 54.8 %.
- **The pump speed.** 2.05 m³/h is a third of the pump's rating (6.1 m³/h at
  1 atm). The gas reaches the pump through a flow meter, the PID valve and the
  lines, and a scroll pump's speed falls at low suction pressure. The engine's
  speed is one value at all pressures. Alone, the pressure traces of Figs. S4
  and S5 are matched best at 2.5-3 m³/h: then the simulated LR pressure falls
  to the pilot's 0.15-0.2 bar, but the recovery is too high.

**Validation on all 70 runs** (`python examples/henrotin_2024.py --doe 13X
--workers 4`, `--doe MIL160`), RMSE in points, the mean error in brackets:

| Runs | Purity | Recovery |
|---|---|---|
| training, 16 | 4.3 (+1.3) | 6.2 (+1.6) |
| held out, 13X, 20 | 5.6 (+4.7) | 7.3 (+5.5) |
| held out, MIL-160(Al), 34 | 3.9 (−0.6) | 8.1 (+2.6) |
| held out, MIL-160(Al) without run 11, 33 | 4.0 (−0.6) | 6.1 (+1.7) |
| all 70 | 4.6 (+1.3) | 7.5 (+3.2) |

- The held-out errors are close to the training errors: the two values are
  not over-fitted.
- **13X** is biased: the model gives a purity 4.7 points and a recovery 5.5
  points above the pilot. With one shared pump speed, the 13X runs would need
  a slower pump than the MIL-160(Al) runs. A pump speed that changes with the
  suction pressure, or a 13X-specific property (the isotherm above 40 °C, the
  rate), can explain this. The source does not give either.
- The largest held-out errors are in the recovery: 13X run 2 +13.2 and run 28
  +10.0; MIL-160(Al) run 11 +31.6, run 13 +14.8 and run 7 −12.9.
- Every run reaches CSS.

## 6. Attribution

These runs were made on the **a-priori deck**, before the calibration: the LR
bottom held at p_cn, the cn-evac pressure ramped to p_cn in min(30 s, t_cn),
and no dead volume. They show why the vacuum system was calibrated. One factor
at a time from that deck, run to CSS. Each change is a few
lines on top of `henrotin_2024.build(case)`; the scripts are not committed. Purity / recovery in %, energy in kWh/t.

**MIL-160(Al) experiment 27** (pilot: 90.0 / 92.7 / 367.7):

| Change | Purity | Recovery | Energy |
|---|---|---|---|
| a-priori deck (20 °C) | 88.13 | 99.92 | 217.1 |
| feed, ambient and initial bed at 25 °C | 89.62 | 99.92 | 220.6 |
| adiabatic wall (h_in 0.01 W/(m² K)) | 87.89 | 99.94 | 214.8 |
| isothermal wall (h_in 100, h_ext 1000 W/(m² K)) | 86.66 | 99.82 | 237.4 |
| LDF coefficient halved (tortuosity 6) | 88.39 | 99.46 | 221.0 |
| 50 cells instead of 30 | 88.09 | 99.94 | 215.9 |
| **LR drawn by a 1.2 m³/h pump, not held at 0.1 bar** | 87.92 | **91.79** | 216.1 |
| **LR drawn by a 0.9 m³/h pump** | 86.48 | **85.91** | 214.7 |
| Cn-evac and LR by a 6.1 m³/h pump behind a setpoint at p_cn | 88.00 | 99.92 | 249.3 |

**Zeolite 13X experiment 23** (pilot: 79.7 / 85.0 / 341):

| Change | Purity | Recovery | Energy |
|---|---|---|---|
| a-priori deck (20 °C) | 84.70 | 99.47 | 226.9 |
| 25 °C | 84.42 | 99.60 | 229.4 |
| adiabatic wall | 84.51 | 99.47 | 226.1 |
| isothermal wall | 88.07 | 99.15 | 240.6 |
| LDF coefficient halved | 88.91 | 98.04 | 235.9 |
| **LR drawn by a 1.2 m³/h pump** | 92.37 | **81.64** | 216.0 |
| **LR drawn by a 2.4 m³/h pump** | 92.81 | **93.03** | 221.6 |
| Cn-evac and LR by a 6.1 m³/h pump behind a setpoint at p_cn | 85.79 | 99.31 | 258.4 |

(The 13X rows were run before the cn-evac ramp became `min(30 s, t_cn)`; for
experiment 23, t_cn = 64 s, so the ramp is the same 30 s.)

- The temperature, the wall, the LDF coefficient and the grid move the
  purity by up to 4 points and the recovery by less than 1.5 points. None of
  them explains the recovery.
- **The light-reflux vacuum is the dominant factor.** In the deck the LR bed
  end is held at p_cn = 0.1 bar, as Section 2.2 states for the pump inlet. In
  the pilot one scroll pump (6.1 m³/h) serves the LR and cannot hold the
  setpoint: Figs. S4 and S5 show the columns at 0.15-0.2 bar during LR. With
  the LR bottom drawn by a speed-limited Pump stream instead (the engine's
  `PumpStream` with `speed`), the bed is regenerated less, CO₂ reaches the N₂
  product, and the recovery falls to the pilot's level: 91.8 % at 1.2 m³/h for
  MIL 27 (pilot 92.7 %), 81.6-93.0 % at 1.2-2.4 m³/h for 13X 23 (pilot 85.0 %).
  The speed that matches is lower than the pump's rating. With the pump alone,
  the 13X purity rises to 92 % (pilot 79.7 %); the feed-end dead volume brings
  it back down. Both values are now calibrated (Calibration).
- **The pilot's vacuum system at its rating does not explain it.** With the
  Cn-evac and LR bottoms drawn by a Pump stream at the rated 6.1 m³/h behind
  a pressure setpoint at p_cn (a 5 s exponential approach, a power large
  enough that the speed limits the flow), the pump reaches and holds the
  setpoint: the steps end at 10.0 kPa. The purity and the recovery are those
  of the a-priori deck to within 1.1 points. The pump that the pilot shows
  (0.15-0.2 bar in LR) moves less gas than its rating at 0.1 bar: a scroll
  pump's speed falls at low suction pressure, and the lines and the control
  valve lose pressure. The engine's speed is one value at all pressures. The
  energy is 13-14 % higher in these rows: the LR pump stream is connected to
  `HR in`, so the engine takes its discharge at the HR bed pressure (2 bar),
  not at 1 atm (the pilot's KNF compressor does that step).
- The energy gap is not explained by any of these changes (all within 10 %);
  see Metrics.

## Open items

- **The speed curve of the vacuum pump.** The engine's pump speed is one value
  at all suction pressures, and it is calibrated (2.05 m³/h). The 13X runs are
  biased high (Calibration), and the pressure traces want a faster pump than
  the KPIs. A measured speed curve of the pilot's pump at the bed would remove
  one calibrated value.
- **The 13X breakthrough front** is 13 % early, and the peak temperature 16 °C
  low. The isotherm fits are extrapolated above 40 °C.
- **The thermocouple response.** The pilot's thermocouples seem to lag the gas
  by about 60 s; the suite compares the simulated gas temperature.
- The co-evac shape (vent to the atmosphere, then pump) is an assumption.
- The heat capacity, the particle voidage and the rate model of both pellets,
  and the wall, are not in the source (assumptions above).
- The productivity basis (V_ads) is not stated.
- The energy is 4-36 % below the paper. The paper evaluates Eq. 6 on measured
  flows that it does not print (Metrics).
- The MIL-160(Al) working capacity of Table 3 is 3.5 % above the engine's
  IAST, although the selectivities agree (Metrics).
