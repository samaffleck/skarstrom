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
| `../../../../examples/henrotin_2024.py` | builds every case from scratch; `--save-decks` writes the shipped decks; `--calibrate` fits the values of the cycle runs (Calibration); `--doe` runs the SI tables |
| `../../../data/henrotin_2024/` | the digitised curves of Figs. 4, 5, S4 and S5 and the printed DOE tables (its README gives the method and the accuracy) |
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
| `Isotherms_13X`, `Isotherms_MIL160` | IAST over the SI Table S1 fits; for 13X, also our refit of the CO₂ isotherm | Table 3 (working capacity, selectivities) and the Section 3.1 IAST loadings: code to code. The refit: the measured points of Fig. 4 (digitised) |
| `Breakthrough_13X`, `Breakthrough_MIL160` | 1 Nm³/h of CO₂/N₂ into a clean column at the pressure of the run | the Eq. 7 loading (measured); the Fig. 5 outlet CO₂ and the two thermocouples (digitised) |
| `Cycle_13X_Exp3`, `Cycle_13X_Exp23` | the cycle at experiments 3 and 23 of SI Table S2 | Table 4: purity, recovery (measured); energy, productivity (from the measured flows). Experiment 23: the Fig. S4 column pressure and thermocouples (digitised) |
| `Cycle_MIL160_Exp3`, `_Exp27`, `_Exp36` | the cycle at experiments 3, 27 and 36 of SI Table S3 | Table 4, as above. Experiment 27: Fig. S5 |
| (script) `--doe 13X`, `--doe MIL160` | all 70 runs of SI Tables S2 and S3 | the measured purity and recovery of each run (Calibration) |

## Validation status

| Step | Status |
|---|---|
| 1. Source | done: the paper and the SI read in full (2026-12) |
| 2. Provenance | done: the tables below; every assumption is labelled |
| 3. Model form | done; the 13X CO₂ isotherm is our refit, and the transport and the vacuum system have fitted values (Calibration) |
| 4. Data | done: printed numbers, the DOE tables, and curves digitised from Figs. 4, 5, S4 and S5 (`core/data/henrotin_2024/`) |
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
where it can change a result by more than the measurement uncertainty. A
**fitted** value comes from the pilot's own measurements (Calibration).

### Column and adsorbents

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| 0.30 m, 7.01 cm | `layer[1].length`, `bed.diameter` | Section 2.1 | 1.157 L |
| 30 cells, `weno_scaled` | `layer[1].cells`, `settings.advection_scheme` | - | 30 vs 50 cells: see "Grid" below |
| 1178.83 / 554.65 kg/m³ | `adsorbent[1].density` | Table 2, pellet density | |
| 0.41 / 0.30 | `layer[1].bed_void_fraction` | Table 2, bed porosity | the authors' 1 − ρ_bulk/ρ_pellet |
| 2.05 / 2.49 mm | `layer[1].particle_diameter` | Table 2 | derived: 6V/S of a cylinder of the mean diameter and length (1.61 × 4.50 mm; 2.07 × 4.20 mm) |
| N₂ isotherms; CO₂ isotherm of MIL-160(Al) | `adsorbent[1].isotherm…` | SI Table S1 | Langmuir. b₀ in 1/bar converted to 1/Pa (× 1e-5) |
| **CO₂ isotherm of 13X** | `adsorbent[1].isotherm[CarbonDioxide]…` | **fitted: our refit, not SI Table S1** | the authors' form (dual-site Langmuir): 2.175 mol/kg, 2.095e-7 1/bar, 40.85 kJ/mol; 2.225 mol/kg, 3.102e-4 1/bar, 30.67 kJ/mol |
| IAST | `adsorbent[1].mixing_rule` | Section 2.3 | the authors' mixing rule |
| CO₂ heat of adsorption 41.21 / 30.49 kJ/mol | `adsorbent[1].heat_of_adsorption[CarbonDioxide]` | Table 3 | |
| N₂ heat of adsorption 22.67 / 18.63 kJ/mol | `adsorbent[1].heat_of_adsorption[Nitrogen]` | SI Table S1 | the Langmuir ΔH, the isosteric heat of the fit; no other value is printed |
| 792 / 1145 J/(kg K) | `adsorbent[1].heat_capacity` | **fitted** | not in the paper (checked: Sections 2-3, Tables 1-3, SI). Published: 900 (13X, Estupiñan Perez et al. 2019, Table 1) and 1070 (MIL-160(Al), Ferré et al. 2026, Table 2) |
| particle voidage 0.35 | `adsorbent[1].particle_void_fraction` | assumption | the same two sources |
| **LDF with constant coefficients: CO₂ 0.0131 1/s (13X); 0.0198 1/s in the cycle and 0.047 1/s in the breakthrough (MIL-160(Al))** | `adsorbent[1].kinetics[CarbonDioxide].k` | **fitted** | the paper reports "fast" kinetics only (Section 3.1). N₂: 1 1/s, fast enough to have no effect |
| 3.16 / 3.43 W/(m² K) gas to wall; 0.206 / 0.384 W/(m K) axial heat dispersion | `layer[1].internal_htc`, `layer[1].heat_dispersion_coefficient` | **fitted** | constant values |
| 3 mm 316L wall, 10 W/(m² K) to the ambient air | `wall.*`, `layer[1].external_htc` | assumption | the wall is not described; the columns have no temperature regulation (Section 3.1). 10: still air. No heat flows through the two ends of the wall |
| Ergun, Ruthven mass dispersion, LTE | `layer[1].momentum_model`, … | - | engine defaults for a packed column |

The MIL-160(Al) decks load the library entry `mil_160_al_henrotin2024`
(`data/adsorbents/library.json`; `add_library_adsorbent` in the script). The
entry holds the isotherms, the pellet density, the heats of adsorption and the
particle voidage of this table; the script replaces its heat capacity with the
fitted one and adds the rate model. The 13X values are in the 13X decks only:
the library has other 13X entries, and this one adds no new material.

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
| **effective pump speed 3.57 m³/h** | `variable[S_vp]` | **fitted** | the HiScroll 6 is rated 6.1 m³/h at 1 atm; the gas reaches it through the flow meter, the PID valve and the lines |
| **dead volumes 0.38 L (feed end) and 0.95 L (product end)** | `bed.bottom_void.*`, `bed.top_void.*` | **fitted** | the filters, the plenums and the lines at the ends of each column; not stated. Each is a well-mixed cell of the column's diameter |
| 20 °C feed, ambient and initial bed (cycles) | `bed.ambient_temperature`, … | **assumption** | Figs. S4, S5: the beds are at 13-21 °C at the end of LPP |
| compressors 0.85, vacuum pumps 0.75, from/to 1 atm | the pumps | Eq. 6 | **assumption**: γ = 1.4 |
| breakthrough: 1.39 bar, 15/85 (13X); 1.38 bar, 15.4/84.6 (MIL-160(Al)) | the breakthrough decks | Section 3.1 | the measured inlet pressure and the feed at which the authors evaluate IAST |
| breakthrough: the bed starts at 23.9 / 25.0 °C | `initial_conditions.temperature` | Fig. 5 | the thermocouples at time 0 (digitised) |
| breakthrough: feed at 27.9 / 22.9 °C, ambient at 29.0 / 19.9 °C | the feed stream, `bed.ambient_temperature` | **fitted** | not stated. The paper gives 28.4 / 25.1 °C for the bed after the front |

## 3. Model-form audit

| Item | Paper (pilot) | Deck |
|---|---|---|
| Isotherm and mixing | Langmuir / dual-site Langmuir fits, IAST | the same forms (`single_site_langmuir_p`, `dual_site_langmuir_p`, mixing rule IAST); the 13X CO₂ parameters are our refit |
| Excess vs absolute | the fits are to gravimetric excess loadings | read as absolute loadings: the difference is small below 2 bar |
| CO₂ fit range | CO₂ measured to 1 bar | the CO₂ partial pressure goes above 1 bar in the heavy-reflux step at 2 bar: the fit is extrapolated there, as in the authors' own Table 3 (2 bar) |
| Rate | not modelled | LDF with a constant coefficient for each component (fitted) |
| Heat | the pilot is not insulated or regulated | LTE; constant gas-to-wall coefficient and axial heat dispersion (fitted); wall to still air |
| Product, LR, HR, LPP | tanks, flow controllers, back-pressure controllers | valves to the tank pressure, set flows, connections between the simultaneous steps |
| **Vacuum system** | one scroll pump (6.1 m³/h) behind a PID-controlled valve; the pump cannot hold 0.1 bar during LR | a Pump stream with a pressure setpoint (New in 0.28) and one effective speed at all pressures, fitted (Calibration). A real scroll pump's speed falls at low suction pressure |
| Dead volume | filters, plenums and lines; not described | one well-mixed void at each end, fitted |
| Energy | Eq. 6 on the measured flows | the same form on the simulated flows (`energy_consumption` KPI) |
| Purity, recovery | Eqs. 3, 4: the CO₂ tank | the `Cn-evac` bottom over the two feed streams |

## 4. Data

- `reference_values.csv` holds only numbers printed in the paper or the SI.
- `core/data/henrotin_2024/doe_*.csv` are SI Tables S2 and S3 as printed: the
  settings and the measured KPIs of all 70 cycle runs.
- The curves are digitised (`core/data/henrotin_2024/`, with the method and the
  accuracy in its README): the measured CO₂ points on 13X (Fig. 4), the Fig. 5
  breakthroughs (outlet CO₂, the thermocouples at 5 and 25 cm) and one cycle of
  experiments 23 and 27 (Figs. S4, S5: the column pressure and the two
  thermocouples).

## 5. Metrics and errors

Purity and recovery: absolute error in percentage points; energy and the
isotherm numbers: relative error. Curves (digitised): RMSE in the unit of the
curve, or NRMSE over the feed CO₂ (0.15) for the outlet mole fraction. The
productivity is recorded only: the paper divides by an adsorbent volume it does
not state. The peak temperature is recorded only: the paper does not say
exactly where its 91.6 °C thermocouple is.

Measured with 0.27.1.dev0 (Linux, GCC). The suite asserts each number against a regression
bound: the measured error plus a margin. A bound is not a claim of agreement.

### Isotherms (code to code, relative error)

These rows use the SI Table S1 fits for both adsorbents: the suite puts the
Table S1 fit of CO₂ back into the 13X deck.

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

### The 13X CO₂ isotherm against Fig. 4

RMSE against the measured points (digitised, mmol/g). The suite asserts the refit.

| Temperature | Points | Our refit (the decks) | SI Table S1 |
|---|---|---|---|
| 20 °C | 8 | 0.028 | 0.055 |
| 30 °C | 9 | 0.129 | 0.130 |
| 40 °C | 10 | 0.113 | 0.041 |

### Breakthroughs

| Quantity | 13X: engine / pilot | MIL-160(Al): engine / pilot |
|---|---|---|
| Eq. 7 CO₂ loading (mmol/g), asserted | 2.637 / 2.61 ± 0.24 (+0.03) | 1.429 / 1.41 ± 0.27 (+0.02) |
| outlet CO₂ against Fig. 5, NRMSE, asserted | 0.028 | 0.066 |
| front time at y = 7.5 % (s), asserted | 646 / 638 (+1.4 %) | 192 / 174 (+10 %) |
| thermocouple at 5 cm against Fig. 5, RMSE (K), asserted | 3.5 | 1.9 |
| thermocouple at 25 cm against Fig. 5, RMSE (K), asserted | 5.9 | 1.3 |
| first rise of the outlet CO₂ (s), recorded | 589 / ~560 | 143 / 130 |
| peak temperature (°C), recorded | 94.4 / 91.6 | 43.3 / 43.7 |

The deck values are fitted to these two breakthroughs (Calibration, stage 1), so
this table shows the quality of the fit. It is not an independent test.

The printed breakthrough times (560 s, 130 s) are the first rise of the outlet
CO₂ in Fig. 5, not the half-height. The suite records the simulated time at
5 % of the feed against them, and asserts the half-height time against Fig. 5.
The markers of Fig. 5 make a band 20-30 s wide at the front. The suite reads its
early edge (638 s, 174 s); the centre of the band is at about 654 s and 182 s.

The loadings are inside the measurement uncertainty. The simulated loading
stops at 99 % of the feed CO₂ (the outlet approaches the feed slowly); the
remaining 1 % adds about 0.02 mmol/g.

- **13X**: the CO₂ front and the loading agree. The heat front reaches 25 cm
  about 35 s late (half of the rise: 521 s against 487 s). The 5 cm position
  peaks 4 °C high and then cools too fast between 500 and 900 s.
- **MIL-160(Al)**: the front is 18 s (10 %) late against the early edge of the
  markers, and it is less steep than the pilot's. The 5 cm position heats about
  15 s early and peaks 4 °C high.
- **The thermocouple RMSE of the suite is optimistic.** The suite compares one
  marker for each time, so the steep part of a curve has little weight. Over all
  the digitised markers, the RMSE at 5 / 25 cm is 6.7 / 11.1 K (13X) and
  2.7 / 1.3 K (MIL-160(Al)).

### Cycles (Table 4)

Purity and recovery in %, the error in points; energy in kWh/t CO₂, the error
relative. All runs reach CSS (39-60 cycles, with Aitken acceleration) with no
run-health warning. All five runs are training runs of the calibration.

| Experiment | Purity: engine / pilot | error | Recovery: engine / pilot | error | Energy: engine / paper | error |
|---|---|---|---|---|---|---|
| 13X 3 | 91.6 / 94.5 ± 1.9 | −2.9 | 57.9 / 64.5 ± 2.1 | −6.6 | 568 / 528.5 | +8 % |
| 13X 23 | 83.3 / 79.7 ± 1.9 | +3.6 | 86.4 / 85.0 ± 2.8 | +1.4 | 280 / 341 | −18 % |
| MIL 3 | 90.4 / 96.0 ± 1.8 | −5.6 | 81.6 / 88.7 ± 2.6 | −7.1 | 370 / 312.3 | +18 % |
| MIL 27 | 82.4 / 90.0 ± 1.8 | −7.6 | 87.7 / 92.7 ± 2.8 | −5.0 | 322 / 367.7 | −12 % |
| MIL 36 | 72.0 / 75.3 ± 2.0 | −3.3 | 86.4 / 95.3 ± 3.4 | −8.9 | 310 / 327 | −5 % |

- **Purity and recovery** are within 9 points in all five runs. Most of the
  errors are larger than the printed uncertainty.
- **The three MIL-160(Al) runs of this table are worse than with the earlier
  fit** (the a-priori bed, with only the pump speed and a feed-end volume
  fitted). That fit gave −3.6 / −5.8, −2.1 / +3.7 and +1.2 / +2.4 points for
  experiments 3, 27 and 36. The present values are better on the set of
  42 MIL-160(Al) runs: the recovery RMSE is 6.0 points against 7.8, and the
  purity RMSE is 3.9 in both. Experiments 27 and 36 have the highest measured
  recoveries, and the present fit is low there.
- **The cycle traces** (Figs. S4, S5, one cycle of experiments 23 and 27):

  | Trace | 13X 23 | MIL 27 |
  |---|---|---|
  | column pressure in cn-evac and LR, RMSE (bar) | 0.079 | 0.086 |
  | thermocouple at 5 cm, RMSE (K) | 3.8 | 7.0 |
  | thermocouple at 25 cm, RMSE (K) | 3.6 | 5.4 |

  These curves are not in the fit. The pressure is compared from the end of
  co-evac to the end of LR, where the vacuum pump sets it. The SI does not say
  which transducer gives it; the suite compares the bottom of the bed. The suite
  compares the simulated bed temperature with the thermocouples directly, with
  no sensor model.
- **Energy** is 18 % low to 18 % high, and it is not in the fit. Two parts are
  known: (1) the paper divides by the measured CO₂, and the recoveries differ
  (above); (2) the paper applies Eq. 6 to the measured flows at the setpoint
  pressures (`p` in bar, "before" and "after" the machine), while the engine
  integrates the work over the simulated pressures. The flows are not printed,
  so the remainder cannot be split further. Recorded as an open item.
- **Productivity** (recorded only) is 1.18-1.79 t/(m³ day) per column volume
  against 1.43-2.11.

## Calibration

The source does not describe the heat transfer, the mass-transfer rate, the
vacuum line or the dead volumes, and the SI Table S1 fit of CO₂ on 13X does not
hold at the temperatures of the bed. The decks take these values from the
pilot's own measurements, in two stages.

### Stage 1: the bed, from Figs. 4 and 5

Each adsorbent has one breakthrough: the outlet CO₂ and two thermocouples.

| Value | Deck parameter | 13X | MIL-160(Al) |
|---|---|---|---|
| CO₂ isotherm, site 1 (mol/kg; 1/bar; kJ/mol) | `adsorbent[1].isotherm[CarbonDioxide].m1, b1, q1` | 2.175; 2.095e-7; 40.85 | SI Table S1 (not fitted) |
| CO₂ isotherm, site 2 | `…m2, b2, q2` | 2.225; 3.102e-4; 30.67 | - |
| gas-to-wall coefficient (W/(m² K)) | `layer[1].internal_htc` | 3.16 | 3.43 |
| axial heat dispersion (W/(m K)) | `layer[1].heat_dispersion_coefficient` | 0.206 | 0.384 |
| heat capacity of the pellets (J/(kg K)) | `adsorbent[1].heat_capacity` | 792 | 1145 |
| feed temperature of the breakthrough (°C) | the feed stream | 27.9 | 22.9 |
| ambient temperature of the breakthrough (°C) | `bed.ambient_temperature` | 29.0 | 19.9 |
| CO₂ rate coefficient (1/s) | `adsorbent[1].kinetics[CarbonDioxide].k` | 0.0096 (replaced in stage 2) | 0.047 (breakthrough deck only) |

- **Method.** Bounded least squares. The residuals are the times at which the
  outlet CO₂ rises through 12 levels, the times at which each thermocouple
  rises through 5 levels, and the outlet CO₂ and the two temperatures after
  the front. The scales are 15 s, 0.3 % CO₂ and 2 K (13X), and 8 s, 0.3 % and
  1 K (MIL-160(Al)). The 13X fit also has the measured CO₂ points of Fig. 4
  (scale 0.06 mmol/g). The columns had no dead volume in this stage. The fit
  script is not committed.
- **Not fitted.** The N₂ isotherms, the CO₂ heats of adsorption (Table 3), the
  CO₂ isotherm of MIL-160(Al), the wall and the particle voidage. The axial
  mass dispersion comes from the Ruthven correlation. A free constant value goes
  to 0.01 m²/s, which is not physical for this bed.
- **Why the 13X CO₂ isotherm is refitted.** The bed reaches 92 °C in the
  breakthrough, and the isotherms were measured at 20-40 °C. At 0.2 bar, the
  Table S1 fit keeps 52 % of its 20 °C loading at 60 °C. Published isotherms of
  13X keep 60-68 % (Jaschik et al. 2020,
  [10.1016/j.dib.2020.105638](https://doi.org/10.1016/j.dib.2020.105638);
  Zabielska et al. 2018,
  [10.24425/122952](https://doi.org/10.24425/122952); the library entry of
  Estupiñan Perez et al. 2019). The refit keeps 65 %. These published values
  are a check: they are not in the fit.
- **What the refit costs.** The table under "Isotherms" compares the two fits
  with the points of Fig. 4. The refit is better at 20 °C, equal at 30 °C and
  worse at 40 °C.
- **The breakthrough alone does not give an isotherm.** Without the points of
  Fig. 4, the fit of the breakthrough improves a little, but the isotherm misses
  the 20 °C points by 0.3-0.8 mmol/g.

### Stage 2: the rate and the vacuum system, from 16 cycle runs

| Value | Deck parameter | Fitted | Standard error | Bounds |
|---|---|---|---|---|
| effective vacuum pump speed (m³/h at suction) | `variable[S_vp]` (× 3600) | 3.57 | 17 % | 1.5-6.1 |
| dead volume at the feed end (L) | `bed.bottom_void.volume` (× 1000) | 0.38 | 70 % | 0.05-1.5 |
| dead volume at the product end (L) | `bed.top_void.volume` (× 1000) | 0.95 | 42 % | 0.05-3 |
| CO₂ rate coefficient on 13X (1/s) | `adsorbent[1].kinetics[CarbonDioxide].k` | 0.0131 | 16 % | 0.003-0.3 |
| CO₂ rate coefficient on MIL-160(Al) (1/s) | the same | 0.0198 | 15 % | 0.003-0.3 |

- **Method.** Bounded least squares over 16 training runs, 8 per adsorbent,
  spread over the factor ranges of SI Tables S2 and S3 (13X 1, 3, 4, 7, 13, 19,
  23, 26; MIL-160(Al) 3, 6, 12, 18, 27, 31, 33, 36). Each run has two points,
  the CO₂ purity and recovery at CSS, weighted by their printed uncertainties.
  One pump and one set of columns serve both adsorbents, so the first three
  values are shared.
- **Check with `skarstrom.calibrate`** (`python examples/henrotin_2024.py
  --calibrate`, about 30 min). Started from the deck values, it gives
  3.60 m³/h, 0.37 L, 0.97 L, 0.0126 1/s and 0.0195 1/s: all within 4 % of the
  decks. The objective goes from 149.6 to 149.1 in the first iteration and then
  does not change; the fit stops at its limit of 400 runs. The standard errors
  in the table are from this fit. It starts at the deck values, so it does not
  exclude a different optimum far from them.
- **The dead volumes are not well determined.** Their standard errors are
  40-70 %. The purity and the recovery react to the sum of several effects of
  the ends; the split between the two ends is uncertain.
- **The pump speed.** 3.57 m³/h is 59 % of the pump's rating (6.1 m³/h at
  1 atm). The gas reaches the pump through a flow meter, the PID valve and the
  lines, and a scroll pump's speed falls at low suction pressure. The engine's
  speed is one value at all pressures.
- **The rate coefficients.** On 13X one value serves the breakthrough and the
  cycles: with 0.0131 1/s in place of its own optimum (0.0096 1/s) and with the
  two dead volumes, the breakthrough fits almost as well. **On MIL-160(Al) it
  does not**: the breakthrough needs 0.047 1/s and the cycles need 0.0198 1/s.
  With both coefficients held at their breakthrough values and the other three
  values fitted again (a short fit), the recovery RMSE of the training runs is
  8.2 points on 13X (mean error −7.2) and 11.9 on MIL-160(Al) (mean error +9.5).
  The MIL-160(Al) breakthrough deck therefore has its own value. This is a mismatch of the model
  that this work does not explain (Open items).
- **MIL-160(Al) run 11 is not a training run.** Its measured energy
  (176 kWh/t) is half that of its neighbours, and its recovery is 30 points
  lower: probably a fault in the measured product flow. The model gives
  79 % against 54.8 %.

**Validation on all 70 runs** (`python examples/henrotin_2024.py --doe 13X
--workers 4`, `--doe MIL160`), RMSE in points, the mean error in brackets:

| Runs | Purity | Recovery |
|---|---|---|
| training, 16 | 3.5 (+0.2) | 5.3 (−0.2) |
| held out, 13X, 20 | 4.3 (+3.8) | 4.6 (+3.1) |
| held out, MIL-160(Al), 34 | 3.9 (−2.0) | 5.9 (+0.8) |
| held out, MIL-160(Al) without run 11, 33 | 3.9 (−1.9) | 4.2 (0.0) |
| all 70 | 4.0 (+0.2) | 5.4 (+1.2) |
| all 70, with the a-priori bed and only the pump speed and a feed-end volume fitted | 4.5 (+1.3) | 7.5 (+3.2) |

- The held-out errors are close to the training errors: the values are not
  over-fitted.
- **13X** is biased high: 3.8 points in purity and 3.1 in recovery on the
  held-out runs.
- The largest recovery errors are MIL-160(Al) run 11 (+24.2), run 31 (+12.9, a
  training run) and run 36 (−8.9, a training run), and 13X run 18 (+8.0).
- Every run reaches CSS.

## 6. Attribution

These runs were made on the **a-priori deck**, before the calibration: the SI
Table S1 isotherms, a macropore LDF (tortuosity 3), 8.6 W/(m² K) from the gas to
the wall, no axial heat dispersion, 900 / 1070 J/(kg K), the LR bottom held at
p_cn, the cn-evac pressure ramped to p_cn in min(30 s, t_cn), and no dead
volume. They show why the vacuum system was calibrated. One factor at a time
from that deck, run to CSS with `weno` (the engine's default before 0.28); the scripts
are not committed. Purity / recovery in %, energy in kWh/t.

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
  the 13X purity rises to 92 % (pilot 79.7 %); a dead volume at the feed end
  brings it back down. These values are now fitted (Calibration).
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

- **The CO₂ rate on MIL-160(Al).** The breakthrough needs a coefficient 2.4
  times that of the cycles (0.047 against 0.0198 1/s). One constant coefficient
  does not describe both. A rate that depends on the pressure (the breakthrough
  is at 1.4 bar, the regeneration at 0.1-0.2 bar), or a loss of recovery that the
  deck does not have, can explain this. The source does not show which.
- **The recovery of the high-recovery MIL-160(Al) runs is low** (experiments 27
  and 36, 5 and 9 points; Metrics), while the set of 42 runs has no mean error.
- **The speed curve of the vacuum pump.** The engine's pump speed is one value
  at all suction pressures, and it is fitted (3.57 m³/h). A measured speed curve
  of the pilot's pump at the bed would remove one fitted value.
- **The dead volumes** have standard errors of 40-70 %. A measurement (for
  example a pressure equalisation of an empty column) would replace them.
- **The 13X CO₂ isotherm above 40 °C** is not measured for this pellet. The
  refit takes it from the breakthrough.
- The co-evac shape (vent to the atmosphere, then pump) is an assumption.
- The particle voidage of both pellets and the wall are not in the source
  (assumptions above).
- The productivity basis (V_ads) is not stated.
- The energy is 18 % below to 18 % above the paper. The paper evaluates Eq. 6 on
  measured flows that it does not print (Metrics).
- The MIL-160(Al) working capacity of Table 3 is 3.5 % above the engine's
  IAST, although the selectivities agree (Metrics).
