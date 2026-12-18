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
| `../../../../examples/henrotin_2024.py` | builds every case from scratch; `--save-decks` writes the shipped decks |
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
| `Breakthrough_13X`, `Breakthrough_MIL160` | 1 Nm³/h of 15/85 CO₂/N₂ into a clean column at the run's temperature and pressure | the Eq. 7 loading (measured); the breakthrough time and the peak temperature are recorded only |
| `Cycle_13X_Exp3`, `Cycle_13X_Exp23` | the cycle at experiments 3 and 23 of SI Table S2 | Table 4: purity, recovery (measured); energy, productivity (from the measured flows) |
| `Cycle_MIL160_Exp3`, `_Exp27`, `_Exp36` | the cycle at experiments 3, 27 and 36 of SI Table S3 | Table 4, as above |

## Validation status

| Step | Status |
|---|---|
| 1. Source | done: the paper and the SI read in full (2026-12) |
| 2. Provenance | done: the tables below; every assumption is labelled |
| 3. Model form | done, with one open deviation (the vacuum system, below) |
| 4. Data | done: only printed numbers; no curve was digitised |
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
| HR: the LR bed's outflow, through the vacuum pump and the compressor | `LR` bottom → `HR in` | Section 2.1 | |
| LPP: from the bed in Ads-2 through a valve | `LPP valve out` ↔ `LPP valve in` | Fig. 2 | **assumption**: C_v 0.01 mol/(s bar); the LPP bed reaches 1.98-2.0 bar, as in Figs. S4, S5 |
| co-evac to p_co: an exponential approach over the step | `Co-evac` top | Section 2.1 (vented, then pumped) | **assumption** on the shape |
| cn-evac to p_cn: an exponential approach, 99 % in min(30 s, t_cn) | `Cn-evac` bottom, `variable[t_cn_ramp]` | **assumption** | Fig. S4 shows 0.1 bar after ~28 s; 13X experiment 3 has t_cn = 21 s |
| **LR bottom held at p_cn** | `LR` bottom | Section 2.2 ("to maintain a pressure of 0.1 bar at the vacuum pump inlet") | **deviation**: the columns are at 0.15-0.2 bar in LR in Figs. S4, S5; see "Attribution" |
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
| **Vacuum system** | one scroll pump (6.1 m³/h) behind a PID-controlled valve; the pump cannot hold 0.1 bar during LR | **pressure boundaries with imposed profiles**. A Pump stream with a speed and a pressure setpoint (New in 0.24) models this system; at the rated speed it gives the same KPIs (Attribution) |
| Energy | Eq. 6 on the measured flows | the same form on the simulated flows (`energy_consumption` KPI) |
| Purity, recovery | Eqs. 3, 4: the CO₂ tank | the `Cn-evac` bottom over the two feed streams |

## 4. Data

`reference_values.csv` holds only numbers printed in the paper or the SI. No
curve was digitised: the breakthrough curves (Fig. 5) and the cycle traces
(Figs. S4, S5) were read only to choose the assumptions above, and the README
says where.

## 5. Metrics and errors

Purity and recovery: absolute error in percentage points; energy and the
isotherm numbers: relative error. The productivity is recorded only: the paper
divides by an adsorbent volume it does not state. The breakthrough time and the
peak temperature are recorded only: the paper does not define the breakthrough
level, and it does not say exactly where the 91.6 °C thermocouple is.

Measured with 0.22.1 (Linux, GCC). The suite asserts each number against a
regression bound: the measured error plus a margin. A bound is not a claim of
agreement.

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

| Quantity | 13X: engine / paper | MIL-160(Al): engine / paper |
|---|---|---|
| Eq. 7 CO₂ loading (mmol/g), asserted | 2.598 / 2.61 ± 0.24 (−0.01) | 1.284 / 1.41 ± 0.27 (−0.13) |
| breakthrough time (s), recorded | 552 / ~560 | 190 / 130 |
| peak temperature (°C), recorded | 75.6 / 91.6 | 44.2 / 43.7 |

The loadings are inside the measurement uncertainty. The simulated loading
stops at 99 % of the feed CO₂ (the outlet approaches the feed slowly); the
remaining 1 % adds about 0.02 mmol/g. The 13X front is on time, but the
peak is 16 °C low: with LTE and a lumped 8.6 W/(m² K) wall, the model spreads
the heat front more than the pilot. The MIL-160(Al) front comes 60 s late,
while the loading is 9 % low: the pilot front is earlier and more spread out
than the macropore LDF gives.

### Cycles (Table 4)

Purity and recovery in %, the error in points; energy in kWh/t CO₂, the error
relative. All runs reach CSS (26-102 cycles, with Aitken acceleration)
with no run-health warning.

| Experiment | Purity: engine / pilot | error | Recovery: engine / pilot | error | Energy: engine / paper | error |
|---|---|---|---|---|---|---|
| 13X 3 | 89.4 / 94.5 ± 1.9 | −5.1 | 99.7 / 64.5 ± 2.1 | **+35.2** | 278 / 528.5 | −47 % |
| 13X 23 | 84.7 / 79.7 ± 1.9 | +5.0 | 99.5 / 85.0 ± 2.8 | **+14.5** | 227 / 341 | −33 % |
| MIL 3 | 96.3 / 96.0 ± 1.8 | +0.3 | 99.8 / 88.7 ± 2.6 | **+11.1** | 255 / 312.3 | −18 % |
| MIL 27 | 88.1 / 90.0 ± 1.8 | −1.9 | 99.9 / 92.7 ± 2.8 | **+7.2** | 217 / 367.7 | −41 % |
| MIL 36 | 81.2 / 75.3 ± 2.0 | +5.9 | 100.0 / 95.3 ± 3.4 | **+4.7** | 234 / 327 | −28 % |

- **Purity** is within 6 points in all five runs and within the measurement
  uncertainty for MIL 3 and 27. The model ranks the runs as the pilot does:
  13X 3 above 23, and MIL 3 above 27 above 36.
- **Recovery** is 5-35 points high in every run: the simulated bed loses
  almost no CO₂ to the N₂ product. The error is largest for the long
  light-reflux steps (t_LR = 100 s: 13X 3, MIL 3). See Attribution.
- **Energy** is 18-47 % low. Two parts are known: (1) the paper divides by the
  measured CO₂, which is smaller by the recovery ratio (13X 3: 278 × 99.7/64.5
  = 429 kWh/t; MIL 27: 234 kWh/t); (2) the paper applies Eq. 6 to the measured
  flows at the setpoint pressures (`p` in bar, "before" and "after" the
  machine), while the engine integrates the work over the simulated bed-end
  pressure, which is above the setpoint for most of each evacuation. The flows
  are not printed, so the remainder cannot be split further. Recorded as an
  open item.
- **Productivity** (recorded only) is 2.02-2.04 t/(m³ day) per column volume
  against 1.43-2.11: with almost full recovery the engine's productivity is
  the feed CO₂ over the volume of the three columns.

## 6. Attribution

One factor at a time from the shipped deck, run to CSS. Each change is a few
lines on top of `henrotin_2024.build(case)`; the scripts are not committed. Purity / recovery in %, energy in kWh/t.

**MIL-160(Al) experiment 27** (pilot: 90.0 / 92.7 / 367.7):

| Change | Purity | Recovery | Energy |
|---|---|---|---|
| shipped deck (20 °C) | 88.13 | 99.92 | 217.1 |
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
| shipped deck (20 °C) | 84.70 | 99.47 | 226.9 |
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
  The speed that matches is lower than the pump's rating, and for 13X the
  purity then rises to 92 % (pilot 79.7 %), so a single pump speed is a
  calibration knob, not a model of the pilot's vacuum system. The deck keeps
  the a-priori setpoint boundary.
- **The pilot's vacuum system at its rating does not explain it.** With the
  Cn-evac and LR bottoms drawn by a Pump stream at the rated 6.1 m³/h behind
  a pressure setpoint at p_cn (a 5 s exponential approach, a power large
  enough that the speed limits the flow), the pump reaches and holds the
  setpoint: the steps end at 10.0 kPa. The purity and the recovery are those
  of the shipped deck to within 1.1 points. The pump that the pilot shows
  (0.15-0.2 bar in LR) moves less gas than its rating at 0.1 bar: a scroll
  pump's speed falls at low suction pressure, and the lines and the control
  valve lose pressure. The engine's speed is one value at all pressures. The
  energy is 13-14 % higher in these rows: the LR pump stream is connected to
  `HR in`, so the engine takes its discharge at the HR bed pressure (2 bar),
  not at 1 atm (the pilot's KNF compressor does that step).
- The energy gap is not explained by any of these changes (all within 10 %);
  see Metrics.

## Open items

- **The speed curve of the vacuum pump.** The pilot holds each evacuation at
  a setpoint with a PID valve in front of one scroll pump; when the pump
  cannot hold the setpoint (LR), the column pressure rises. A Pump stream with
  a speed and a pressure setpoint models this (Attribution), but at the rated
  speed it holds 0.1 bar. The speed of the pump at 0.1 bar, which the source
  does not give, is the open item. The LR pressure is the largest factor in
  the recovery.
- The co-evac shape (vent to the atmosphere, then pump) is an assumption.
- The heat capacity, the particle voidage and the rate model of both pellets,
  and the wall, are not in the source (assumptions above).
- The productivity basis (V_ads) is not stated.
- The energy is 18-47 % below the paper. The paper evaluates Eq. 6 on measured
  flows that it does not print; part of the gap is the recovery (the
  denominator) and the setpoint pressures (Metrics).
- The MIL-160(Al) working capacity of Table 3 is 3.5 % above the engine's
  IAST, although the selectivities agree (Metrics).
