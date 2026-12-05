# Experimental data: Estupiñan Perez et al. (2019)

Measured cycle transients from L. Estupiñan Perez, P. Sarkar, A. Rajendran,
*Experimental validation of multi-objective optimization techniques for design
of vacuum swing adsorption processes*, Sep. Purif. Technol. 224 (2019)
553–563, doi:[10.1016/j.seppur.2019.05.039](https://doi.org/10.1016/j.seppur.2019.05.039).
CO₂/N₂ (15/85) VSA on zeolite 13X, one 30 cm column (the LPP cycle uses two).
The validation cases are in `core/test/papers/perez_2019/`.

| Folder | Experiment | Cycle | Figure (page) |
|---|---|---|---|
| `C1/` | C1 (Table 3: t_ads 114 s, P_int 0.107 bar, P_low 0.032 bar, v_feed 0.078 m/s) | basic 4-step | Fig. 6 (p. 561) |
| `D1/` | D1 (Table 3: t_ads 142 s, P_int 0.072 bar, P_low 0.030 bar, v_feed 0.080 m/s) | 4-step with LPP | Fig. 7 (p. 562) |

**These are figure points read from the paper, not data files.** The paper and
its SI (5 pages: model equations, boundary conditions, Fig. S1 isotherms,
Fig. S2 decision variables) publish no tabulated transients and no data
repository. If the measurements are ever published or sent by the authors,
they replace these files (protocol step 4 in `core/test/papers/README.md`).

## Source figures

Fig. 6 caption (p. 561): "Comparison of experimental and simulated transient
histories for the basic 4-step cycle, experiment C1. [...] (a) Evolution of
CO2 product purity; (b) Temperature histories at three locations in the
column; (c) Pressure history for one cycle at CSS; (d) CO2 composition and
flow rate at the outlet of the adsorption step; (e) CO2 composition and flow
rate at the outlet of the blowdown step; (f) CO2 composition and flow rate at
the outlet of the evacuation step. In all the figures the symbols are
experimental measurements while the lines are numerical simulations."

Fig. 7 (p. 562) has the same six panels for experiment D1, and adds: "The idle
times have been removed from the various steps for clarity." (Its caption also
says "basic 4-step cycle"; the text, Sect. 6.3, and the step labels of panel
(c) show that it is the LPP cycle.)

**Measured vs model.** Only the symbols are read. In every panel the symbols
are the measurements; the solid and dashed lines are the paper's simulations
(solid: flow, pressure, purity, temperature; dashed: CO₂ mole fraction). The
vertical dashed lines in panels (c) are step boundaries drawn by the authors.

| Panel | x axis (as printed) | y axis (as printed) | Symbols |
|---|---|---|---|
| (a) | Cycle number [-], 0–80 (Fig. 7: 0–120) | Averaged CO₂ purity [%], 20–100 | filled circles (Fig. 7: grey) |
| (b) | Time [s], 0–18 × 10³ (Fig. 7: 0–30 × 10³) | Temperature [°C], three stacked sub-axes: T1 bottom, T2 middle, T3 top; each 20–40 (Fig. 7: T1 10–70, T2 and T3 10–40) | open circles |
| (c) | Time [s], 0–220 (Fig. 7: 0–360) | Pressure [kPa], 0–100 | open circles |
| (d) | Time [s], 0–120 | left: Adsorption Flow [LPM], 1.0–2.0; right: CO₂ Mol Fraction, 0–0.20 | filled: flow, open: CO₂ |
| (e) | Time [s], 0–16 (Fig. 7: 0–20) | left: Blowdown Flow [LPM], 0–8; right: CO₂ Mol Fraction, 0–0.30 | filled: flow, open: CO₂ |
| (f) | Time [s], 0–60 (Fig. 7: 0–160) | left: Evacuation Flow [LPM], 0–2.0; right: CO₂ Mol Fraction, 0.5–1.0 | filled: flow, open: CO₂ |

In (d)–(f) the arrows of the figure point from the filled series to the left
axis and from the open series to the right axis.

**Thermocouple positions** (Sect. 2, p. 554): "The temperatures inside the
column were measured using three thermocouples (Omega Engineering, USA)
located at 8 and 15 and 27 cm from the column inlet." T1 is the one "close to
the feed inlet" and the peak moves "from T1 to T3" (Sect. 6.2), so T1, T2 and
T3 are at z = 0.08, 0.15 and 0.27 m from the feed end of the 0.30 m column
(z/L = 0.27, 0.50, 0.90). The radial position is not stated.

## Method

Run: `python3 -I core/data/perez_2019/digitise_figures.py <local PDF>
[--overlays <scratch dir>]`. The script needs numpy and pdfminer.six (pdftoppm
and Pillow only for `--overlays`). It writes the 22 CSV files in place and
stores no PDF content or image in the repository.

- **Both figures are vector graphics** (the paper's only rasters are the
  logos on p. 1). Every symbol is its own small Bézier circle in the page
  content stream: an open symbol is one stroked path (`m c c c c h`); a filled
  symbol is a filled path (`m c c c c`) followed by a stroked outline with the
  same centre. Diameters 1.81 pt (1.79 pt in Fig. 7e), 2.26 pt in Fig. 6b and
  Fig. 7a. The model lines are long polylines (`m l l l ...`) and are never
  read.
- The symbol centre is the mean of the four on-curve points of its circle.
  It is mapped to data with a least-squares line through the tick-mark paths
  of the axis (tick values as printed). Panel (b) has one line per stacked
  sub-axis; a symbol belongs to the sub-axis band it lies in (no symbol lies
  between two bands).
- The cycle numbers of panels (a) are integers to within 0.05 (checked by the
  script) and are written as integers.
- **Nothing is dropped.** Every symbol of every panel is written, including
  those that the model lines cover in the printed page (many in Fig. 7b) and
  the outliers (for example the T1 spikes of 29.5–32.4 °C near 6200, 11 300,
  14 100 and 14 800 s in Fig. 6b, and the purity points near 91 % in Fig. 6a). The script
  stops if a symbol would go to two files.
- Odd symbols, kept: in Fig. 6b one T3 symbol (t = 3013.8 s) is stroked in
  60 % grey instead of black; in Fig. 7b three T2 symbols (t = 4700.6, 9802.7
  and 10 505.7 s) are stroked thicker and in a lighter grey than the rest.
  They sit on the common time grid (T2 has 301 points with them, like T1 and
  T3). The second of them is the T2 maximum (30.97 °C); without the three,
  the maximum is 30.42 °C at 8702.9 s.
- **Checks.** Each panel was overlaid with the points (scratch images, not in
  the repository); every point is at the centre of a symbol and none is on a
  line. The flow-weighted mean of the Fig. 6f CO₂ mole fraction (trapezoids,
  y interpolated to the flow times) is 88.06 %, the C1 purity of Table 3 is
  88.1 %; for Fig. 7f it is 96.8 % against 97.1 % (D1).

**Uncertainty.** The positions are exact to the drawing: the content stream
gives coordinates to 0.001 pt and the tick lines fit their values to within
0.03 pt (1 pt is 0.6 cycle and 1.2 % purity in (a), 132 s (Fig. 7: 219 s) and
1.1 °C (Fig. 7 T1: 3.2 °C, T2/T3: 1.6 °C) in (b), 1.6 s (2.6 s) and 1.5 kPa in
(c), 0.015 L/min and 0.003 in y in (d)). The files are rounded to 0.01 s
(0.1 s in (b)), 0.01 % purity, 0.01 °C, 0.01 kPa, 0.0001 L/min and 0.0001
mole fraction. The reading error is therefore negligible. The paper gives no
measurement uncertainty for these transients; it reports only the recovery
uncertainty (std of the last five cycles, Fig. 5) and a variation of about
10 s in the evacuation length between cycles (Sect. 6.2).

## Files

Time origins: (b) time from the start of the run (cumulative; the run starts
with the column saturated with pure N₂, Sect. 6); (c) one cycle at CSS (which
cycle is not stated); C1 from the start of pressurisation, D1 from the start
of the adsorption step whose first part feeds the other column (LPP donor);
(d)–(f) time from the start of that step. Temperatures are in °C as printed
(add 273.15 for K). Pressure in kPa as printed. Flow in "LPM" (litres per
minute) as printed; see the caveats for its reference state.

| File | Points | x range | y range |
|---|---|---|---|
| `C1/fig6a_CO2_purity_vs_cycle.csv` | 80 | cycles 1–80 | 34.0–91.1 % |
| `C1/fig6b_temperature_T1.csv` | 247 | 2.1–17 223.9 s | 22.80–38.18 °C |
| `C1/fig6b_temperature_T2.csv` | 247 | 2.1–17 223.9 s | 22.80–34.71 °C |
| `C1/fig6b_temperature_T3.csv` | 247 | 2.1–17 223.9 s | 23.04–32.10 °C |
| `C1/fig6c_pressure.csv` | 74 | 0.03–219.06 s | 3.32–98.24 kPa |
| `C1/fig6d_adsorption_outlet_flow.csv` | 29 | 1.01–113.01 s | 1.338–1.675 L/min |
| `C1/fig6d_adsorption_outlet_y_CO2.csv` | 39 | 0.01–114.03 s | 0.0389–0.0402 |
| `C1/fig6e_blowdown_outlet_flow.csv` | 16 | 0–15.00 s | 0.235–6.508 L/min |
| `C1/fig6e_blowdown_outlet_y_CO2.csv` | 17 | 0–16.00 s | 0.0651–0.2103 |
| `C1/fig6f_evacuation_outlet_flow.csv` | 31 | 0.01–60.01 s | 0.053–0.947 L/min |
| `C1/fig6f_evacuation_outlet_y_CO2.csv` | 31 | 0.01–60.01 s | 0.858–0.916 |
| `D1/fig7a_CO2_purity_vs_cycle.csv` | 120 | cycles 1–120 | 41.5–97.9 % |
| `D1/fig7b_temperature_T1.csv` | 301 | 3.5–30 004.8 s | 16.56–47.65 °C |
| `D1/fig7b_temperature_T2.csv` | 301 | 3.5–30 004.8 s | 16.71–30.97 °C |
| `D1/fig7b_temperature_T3.csv` | 301 | 3.5–30 004.8 s | 16.59–27.79 °C |
| `D1/fig7c_pressure.csv` | 180 | 0.04–358.07 s | 3.38–98.96 kPa |
| `D1/fig7d_adsorption_outlet_flow.csv` | 24 | 0.01–115.02 s | 1.573–1.814 L/min |
| `D1/fig7d_adsorption_outlet_y_CO2.csv` | 25 | 0.01–120.02 s | 0.0249–0.0269 |
| `D1/fig7e_blowdown_outlet_flow.csv` | 21 | 0–20.00 s | 0.147–6.344 L/min |
| `D1/fig7e_blowdown_outlet_y_CO2.csv` | 21 | 0–20.00 s | 0.0446–0.1469 |
| `D1/fig7f_evacuation_outlet_flow.csv` | 33 | 0.02–160.03 s | 0.103–0.554 L/min |
| `D1/fig7f_evacuation_outlet_y_CO2.csv` | 33 | 0.02–160.03 s | 0.955–0.985 |

Sampling as plotted: (a) every cycle; (b) every 69.4–74.5 s (C1) and
99.1–107.6 s (D1), the same instants for T1, T2 and T3, so a cycle of about
220 s (C1) holds about three samples at shifting phases (aliased); (c) every
3.0 s (C1) and 2.0 s (D1); (d)–(f) every 1–5 s.

## Key values

**C1 (Fig. 6).**

- (c) Step boundaries (the dashed lines): pressurisation 0–31.1 s, adsorption
  31.1–142.8 s (111.7 s), blowdown 142.8–161.85 s (19.0 s), evacuation
  161.85 s to the end of the axis at 220 s (about 58 s). Pressurisation rises
  linearly from 5.9 kPa (t = 0) to 98.2 kPa (t = 30.05 s); the adsorption
  plateau is 95.29 ± 0.18 kPa (37 points), atmospheric pressure at the rig
  (the DCB runs were "at 298.15 K and 95 kPa", Sect. 4.2), not 100 kPa.
  Blowdown: 95.6 kPa (144 s), 69.0, 38.3, 23.9, 16.0, 11.5, 9.6 kPa (162 s,
  P_int = 10.7 kPa in Table 3). Evacuation: 9.0 kPa (165 s) down to 3.4 kPa
  (219 s, P_low = 3.2 kPa).
- (d) The adsorption outlet data run to 114 s (the Table 3 t_ads), although
  the dashed boundaries in (c) give 111.7 s. Outlet flow 1.674 L/min at 1 s,
  then 1.348 ± 0.002 L/min; outlet y_CO₂ 0.0398 ± 0.0005.
- (e) Blowdown outlet flow 6.51 L/min at 0 s falling to 0.24 L/min at 15 s;
  y_CO₂ rises from 0.065 to 0.210 (16 s); the step jump at 8–9 s (y 0.095 to
  0.131) is the "sharp increase at ≈ 8 s" of Sect. 6.2.
- (f) Evacuation outlet flow 0.44 L/min at 0 s, 0.95 L/min at 2 s, then
  decaying to 0.25 L/min at 56 s and 0.05 L/min at 60 s; y_CO₂ 0.858 at 0 s,
  0.88 plateau, rising to 0.916 at 60 s.
- (b) Peaks: T1 38.2 °C at 1332 s, T2 34.7 °C at 2662 s, T3 32.1 °C at
  5043 s. Start 24.9, 24.9, 24.7 °C. Mean of the last 20 samples
  (about 15 900–17 200 s): T1 26.2, T2 26.2, T3 26.4 °C (sample std 0.6–0.7).
  Paper: "the experimental temperature increases up to ≈10 °C from the
  initial condition and once CSS is reached, the temperature variation is
  within ≈5 °C."
- (a) Purity 34.0 % at cycle 1, 70–73 % at cycles 2–5, about 80 % from
  cycle 8; mean of cycles 71–80 82.5 ± 1.5 %.

**D1 (Fig. 7).**

- (c) Step boundaries: LPP donor 0–25.1 s, adsorption 25.1–142.8 s (the whole
  feed step 0–142.8 s, t_ads 142 s in Table 3), blowdown 142.8–163.5 s
  (20.8 s), evacuation 163.5–329.8 s (166.2 s), LPP receiver 329.8 s to
  360 s. Donor dip from 96.9 kPa to 83.1 kPa (12 s), adsorption plateau
  98.61 ± 0.15 kPa, blowdown 98.7 kPa (142 s) to 8.6 kPa (162 s),
  evacuation 8.1 kPa (164 s) down to 3.4–3.8 kPa (3.75 kPa mean over the
  last 30 s), LPP repressurisation 3.9 kPa (330 s) to 98.0 kPa (358 s),
  about linear.
- (d) Outlet flow 1.57 L/min at 0 s, then 1.814 ± 0.002 L/min (to 115 s);
  y_CO₂ 0.0258 ± 0.0005 (to 120 s).
- (e) Blowdown flow 6.34 L/min at 0 s to 0.15 L/min at 20 s; y_CO₂ 0.061 at
  0 s, 0.045 at 1–2 s, rising to 0.147 at 20 s.
- (f) Evacuation flow 0.55 L/min at 0–5 s decaying to 0.10 L/min at 160 s;
  y_CO₂ 0.978 at 0 s, 0.985 at 10 s, 0.955–0.977 after.
- (b) Peaks: T1 47.6 °C at 2708 s, T2 31.0 °C at 9803 s (one of the three
  odd symbols; 30.4 °C at 8703 s without them), T3 27.8 °C at 21 206 s. Start 21.8, 22.0,
  21.6 °C; last 20 samples: T1 22.6, T2 21.3, T3 21.6 °C. The samples of each thermocouple fall in two bands (high and
  low phase of the cycle), so a cycle mean needs both.
- (a) Purity 41.5 % at cycle 1, mean of cycles 111–120 97.2 ± 0.2 %
  (Table 3: 97.1 %).

## Caveats for a comparison

- **Fig. 6a does not end at the Table 3 purity.** Its last ten cycles average
  82.5 % (and the model line ends near 83 %, the Table 3 model value 83.4 %),
  while Table 3 gives 88.1 % for C1 (86.9 % for C2). The evacuation-step data
  of Fig. 6f give 88.06 %. The paper does not define "averaged CO₂ purity";
  compare Fig. 6a for its shape and use Table 3 for the CSS value.
- **Pressure.** The plotted transducer is not named (PT-1 to PT-4 at the inlet
  and outlet of each column). The adsorption pressure is 95.3 kPa (C1) and
  98.6 kPa (D1); since 2026-12-05 the decks use these values (4-step and LPP
  cycles respectively; before, 100 kPa). The pressurisation of C1 ends
  at 98.2 kPa (the 100 kPa trigger of Sect. 6.1 less the trigger lag) and the
  pressure falls to 95.3 kPa when the outlet opens.
- **Flow units.** "LPM" is printed; the meters are mass flow meters (MFM-1 to
  MFM-3) calibrated with a primary calibrator, but the reference state is
  not given. For C1, v_feed = 0.078 m/s (interstitial) × ε 0.41 × 8.04 cm²
  is 1.54 L/min at the column (95 kPa, 298 K), 1.33 L/min at 0 °C and 1 atm;
  the measured adsorption outlet (1.35 L/min, at 4 % CO₂) is 0.87 of the
  former. For D1 the outlet (1.81 L/min) is above the 1.58 L/min that
  v_feed = 0.080 m/s gives at column conditions. So the basis of v_feed or of
  "LPM" is uncertain; compare flows after fixing one conversion, and say
  which.
- **Time axes.** Fig. 6 does not say whether its idle holds (1 s between
  steps, Sect. 6) are in the plotted times; Fig. 7 says they are removed. The
  D1 run in Fig. 7b ends at 30 005 s; with a 360 s cycle that is about 83
  cycles, not the 120 of Fig. 7a, so the time axis of Fig. 7b and the cycle
  count of Fig. 7a cannot both be the full run as plotted.
- **Initial state.** The experiments start from a column saturated with pure
  N₂ (Sect. 6), at about 25 °C (C1) and 22 °C (D1) by the first thermocouple
  samples. The decks start from the feed gas at 298 K, so the first cycles of
  (a) and the first hours of (b) differ by construction.
- **Step order.** Fig. 6c starts with pressurisation; the C1 deck runs Feed,
  Blowdown, Evacuation, Pressurisation. Shift the simulated cycle by the
  pressurisation time (or the data by 31.1 s) before comparing.

## What to compare with

| Files | Simulated quantity | Units / conversion |
|---|---|---|
| `*a_CO2_purity_vs_cycle` | CO₂ purity of the evacuation product of each cycle (cycle 1 = first cycle) | % |
| `*b_temperature_T1/T2/T3` | column temperature at z = 0.08 / 0.15 / 0.27 m from the feed (bottom) end, against cumulative time from the start of the run; interpolate the simulation at the sample times | °C (+ 273.15 for K) |
| `*c_pressure` | column pressure over one CSS cycle, time from the start of pressurisation (C1) or of the feed step (D1); the boundary pressure of each step (feed end in pressurisation and evacuation, product end in blowdown and adsorption) | kPa (Pa / 1000) |
| `*d_adsorption_outlet_flow`, `*_y_CO2` | product-end (top) outlet of the adsorption step: total molar flow and CO₂ mole fraction, time from the step start | flow in L/min (mol/s × V_m × 60; state V_m), y in mol/mol |
| `*e_blowdown_outlet_*` | product-end (top) outlet of the co-current blowdown | as above |
| `*f_evacuation_outlet_*` | feed-end (bottom) outlet of the counter-current evacuation | as above |

## Other figures with measured data (not digitised)

| Figure | Content | Why not digitised |
|---|---|---|
| Fig. 2 (p. 556) | CO₂ and N₂ isotherms (volumetric symbols, DSL lines); competitive loadings from DCB desorption | equilibrium data, not a cycle experiment; the decks use the Table 2 parameters |
| Fig. 3 (p. 557), vector | DCB experiments at 298.15 K and 95 kPa: (a, b) pure CO₂ and N₂ breakthrough and temperatures T1, T3; (c, d) competitive desorption of CO₂:N₂ 5:95 and 15:85 into He; (e, f) 15/85 adsorption into a He-filled bed, T1 and T3; the curves used to fit h_in = 8.6 W/(m² K) | not one of the reproduced experiments A–F; the time axis is dimensionless (τ = t v / L) and the flow rate of the DCB runs is not printed. The same script method would read them |
| Fig. 5 (p. 559) | Pareto fronts with the experimental purity–recovery points | the experimental points are printed in Table 3 |
| SI Fig. S1 | CO₂ isotherms, gravimetric symbols, volumetric lines | equilibrium data |

Experiments A, B, E and F have no transient figures; only their Table 3
purity and recovery are published.
