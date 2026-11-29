# Experimental data: Streb & Mazzotti (2021)

Breakthrough curves from Streb & Mazzotti, *Adsorption for efficient low
carbon hydrogen production: part 1 — adsorption equilibrium and breakthrough
studies for H₂/CO₂/CH₄ on zeolite 13X*, Adsorption 27:541–558 (2021),
doi:[10.1007/s10450-021-00306-y](https://doi.org/10.1007/s10450-021-00306-y).
One folder per experiment of the paper's Table 2: the binary CO₂:CH₄ = 50:50
experiments A1–A7 and the ternary H₂:CO₂:CH₄ = 75:20:5 experiments B1 and B2
(the column starts under helium). Each folder holds the outlet mole fraction
of every fed component and the five centre-line thermocouples at z = 10, 35,
60, 85 and 110 cm (Sect. 2.2).

| Experiment | T [°C] | P [bar] | Flow [cm³/s at P, T] | Feed |
|---|---|---|---|---|
| A1 | 25 | 1 | 20 | CO₂:CH₄ 50:50 |
| A2 | 25 | 10 | 10 | CO₂:CH₄ 50:50 |
| A3 | 25 | 10 | 20 | CO₂:CH₄ 50:50 (reference experiment) |
| A4 | 25 | 10 | 40 | CO₂:CH₄ 50:50 |
| A5 | 25 | 25 | 20 | CO₂:CH₄ 50:50 |
| A6 | 45 | 10 | 20 | CO₂:CH₄ 50:50 |
| A7 | 65 | 10 | 20 | CO₂:CH₄ 50:50 |
| B1 | 25 | 1 | 20 | H₂:CO₂:CH₄ 75:20:5 |
| B2 | 25 | 10 | 10 | H₂:CO₂:CH₄ 75:20:5 |

(Conditions from Table 2 of part I, checked against the paper on 2026-11-29.)

**These are digitised figure points, not measured data files.** Part I has no
supplementary information and no data-availability statement (checked: the
full text). Part II (doi:10.1007/s10450-021-00308-w, the cyclic experiments)
has an SI; it was not read, because the Springer page refused the download,
and it is about the cycles, not these breakthroughs. If the measurements are
ever published or sent by the authors, they replace these files (protocol
step 4 in `core/test/papers/README.md`).

**The files mix measured points and the paper's simulated curves (re-check of
2026-11-29, below).** Treat them as provisional until they are re-digitised.

## Source figures (re-checked 2026-11-29)

All figures are in part I (Adsorption 27:541–558). Each panel plots the
measured points as symbols and the paper's three simulations as lines:
extended Sips (dashed), IAST (dotted) and RAST (solid). The temperature axis
is in °C; the files are in K (°C + 273.15: the 25 °C baselines read
297.4–298.6 K). The time axis of every panel ends at the last point of its
files, so each file covers the whole panel.

| Files | Figure, panel (page) | Time axis | Temperature axis | Mole-fraction axis |
|---|---|---|---|---|
| `A3/*` | Fig. 6, top "Temperatures inside column", bottom "Composition after column outlet" (p. 550) | 0 to about 1180 s | 20–160 °C | 0–1.0 |
| `A2/*` | Fig. 7a (p. 552) | 0 to about 1450 s | 20–160 °C | 0–1.0 |
| `A4/*` | Fig. 7b | 0 to about 920 s | 20–160 °C | 0–1.0 |
| `A1/*` | Fig. 7c | 0 to about 4040 s | 20–160 °C | 0–1.0 |
| `A5/*` | Fig. 7d | 0 to about 695 s | 20–160 °C | 0–1.0 |
| `A6/*` | Fig. 7e | 0 to about 1005 s | 20–160 °C | 0–1.0 |
| `A7/*` | Fig. 7f | 0 to about 1060 s | 20–160 °C | 0–1.0 |
| `B2/*` | Fig. 11a (p. 554) | 0 to about 3310 s | **20–140 °C** | 0–1.0 (CH₄ at 5 % and CO₂ at 20 % use a small part of it) |
| `B1/*` | Fig. 11c | 0 to about 10 350 s | 20–160 °C | 0–1.0 |

| Item | Record |
|---|---|
| Thermocouples | TI1–TI5 at 10, 35, 60, 85 and 110 cm from the column bottom, at r = 0 (part I, Sect. 2.2.2) |
| Digitising tool and operator | not recorded (the files predate the repository's history, which starts with the open-source release of 2026-10-17) |
| Points per file | 10–45. The figures plot the measurements every few seconds, so the files are much sparser than the figures. |

## Re-check against the figures (2026-11-29)

The figures were rendered from the PDF. The files of A1, A2, A3 and B2 were
plotted on their panels (axes calibrated on the panel frame and gridlines);
the other panels were read by eye (about ±2 K, ±0.02 in mole fraction and
±3 s on the short fronts). Where the symbols and the lines of a panel
coincide, the files agree with both. **Where they separate, the files follow
the paper's simulated line, mostly the dashed extended-Sips line, and not the
measured symbols.** In the overlays: A1's thermocouple files follow the lines
through the whole peak and decay, above the symbols; A2's and A3's CH₄ fronts
lie on the dashed line, about 40 s and 11 s after the symbols; A3's CH₄ and
CO₂ tails lie on the dashed line; B2's TI5 peak, CH₄ front and the dip of
y_H₂ at CH₄ breakthrough lie on the model line. A3's TI1 tail is the one
segment that follows the symbols. A colour trace
that takes the line and the symbols of one series together (they share the
colour) gives this result, because on the steep fronts and the peaks the
figure has only a few symbols and a continuous line.

Half-feed CH₄ front times (y_CH₄ = y_feed/2):

| Case | File [s] | Measured symbols [s] | Extended-Sips line [s] |
|---|---|---|---|
| A2 | 365.0 | about 325 | about 368 |
| A3 | 156.5 | about 145 | about 158 |
| A5 | 95.0 | about 84 | about 96 |
| A6 | 160.6 | about 153 | about 160 |
| A7 | 146.2 | about 142 | about 150 |
| B2 | 713 | about 600 | about 707 |
| A1, A4 | 458.6, 85.7 | the lines and symbols coincide | |
| B1 | 337.7 | not resolvable (5 % on a 0–1 axis) | |

The text supports the symbols: for A3 it says "After 140 s ... CH₄ breaks
through" (Sect. 4.2.1). The file's first CH₄ point above 0.01 is at 154 s.
The CO₂ fronts agree better: A3's file crosses y = 0.25 at 415 s, the symbols
at about 406 s, and the lines lie close to the symbols in every panel.
After CO₂ breakthrough the A3 files follow the dashed line, which nears 0.5
sooner than the symbols (at 600 s: file y_CO₂ ≈ 0.475, symbols about 0.44,
dashed about 0.48).

Thermocouple peaks, TI1 / TI5 [°C]:

| Case | File | Measured symbols | Paper's lines |
|---|---|---|---|
| A1 | 92.4 / 86.8 | about 81 / 79 | about 91 / 86 |
| A2 | 125.7 / 106.5 | about 128 / 115 | about 126 / 111 |
| A3 | 124.6 / 109.8 | about 133 / 117 | dashed about 125 / 110 |
| A4 | 117.8 / 108.4 | about 138 / 129 | about 121 / 112 |
| A5 | 122.6 / 113.3 | about 150 / 137 | about 127 / 122 |
| A6 | 137.5 / 124.2 | about 144 / 134 | about 141 / 126 |
| A7 | 149.8 / 139.5 | about 151 / 143 | about 149 / 141 |
| B1 | 67.9 / 66.9 | about 67 / 57 | about 68 / 68 |
| B2 | 112.3 / 109.4 | about 116 / 91 | about 113 / 109 |

Also: after the CO₂ front, TI1 of A6 and A7 settles below the thermostat
temperature. The symbols settle at about 39 °C (A6, 45 °C run) and 52 °C (A7,
65 °C run); the paper's lines settle lower, at about 37 and 47 °C. The files
settle at 35.9 and 46.7 °C, on the lines. Elsewhere in the tails (for example
A3 TI1 at 200 s: file 65.4 °C, symbols about 62 °C, lines about 41 °C) the
files follow the symbols.

Consequences: the CH₄ front times and the thermocouple peaks of the
validation compare partly with the paper's model, not with the experiment.
The A3 calibration fitted the sampling line to a CH₄ front that is about 8 %
later than the measured one. The fix is a marker-only re-digitisation of all
61 files, or the measured data from the authors (open item, below).

## Files

Columns: *Points* counts data rows; *Time range* and *Data range* are the
minimum and maximum of the points in the file. Every file is two columns,
time in s and the quantity named in the header, comma-separated.

| File | Quantity (header) | Points | Time range [s] | Data range | Note |
|---|---|---|---|---|---|
| `A1/A1_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 17 | 0–4042 | 0–1.002 |  |
| `A1/A1_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 13 | 0–4041 | 0–0.439 |  |
| `A1/A1_temperature_z=10[cm].csv` | `Time [s], T [K]` | 39 | 0–4041 | 297.3–365.5 | 1 point(s) out of time order (the metrics helpers sort by time) |
| `A1/A1_temperature_z=110[cm].csv` | `Time [s], T [K]` | 32 | 0–4039 | 297.6–359.9 |  |
| `A1/A1_temperature_z=35[cm].csv` | `Time [s], T [K]` | 35 | 0–4047 | 297.4–360.7 |  |
| `A1/A1_temperature_z=60[cm].csv` | `Time [s], T [K]` | 34 | 0–4046 | 297.5–360.3 |  |
| `A1/A1_temperature_z=85[cm].csv` | `Time [s], T [K]` | 39 | 0–4043 | 297.6–359.4 |  |
| `A2/A2_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 27 | 0–1451 | 0–1.003 |  |
| `A2/A2_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 21 | 0–1451 | 0–0.5016 |  |
| `A2/A2_temperature_z=10[cm].csv` | `Time [s], T [K]` | 41 | 0–1449 | 298–398.9 |  |
| `A2/A2_temperature_z=110[cm].csv` | `Time [s], T [K]` | 39 | 0–1449 | 297.8–379.6 |  |
| `A2/A2_temperature_z=35[cm].csv` | `Time [s], T [K]` | 36 | 0–1452 | 298–390.2 |  |
| `A2/A2_temperature_z=60[cm].csv` | `Time [s], T [K]` | 39 | 0–1451 | 297.8–385 |  |
| `A2/A2_temperature_z=85[cm].csv` | `Time [s], T [K]` | 38 | 0–1449 | 297.7–381.8 |  |
| `A3/A3_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 33 | 0–1181 | 0–1 |  |
| `A3/A3_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 26 | 0–1179 | 0–0.4993 |  |
| `A3/A3_temperature_z=10[cm].csv` | `Time [s], T [K]` | 39 | 0–1180 | 297.4–397.7 |  |
| `A3/A3_temperature_z=110[cm].csv` | `Time [s], T [K]` | 37 | 0–1180 | 298–383 |  |
| `A3/A3_temperature_z=35[cm].csv` | `Time [s], T [K]` | 42 | 0–1181 | 297.8–393.4 |  |
| `A3/A3_temperature_z=60[cm].csv` | `Time [s], T [K]` | 42 | 0–1180 | 297.6–389.2 |  |
| `A3/A3_temperature_z=85[cm].csv` | `Time [s], T [K]` | 36 | 0–1180 | 297.8–385.6 |  |
| `A4/A4_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 31 | 0–920.1 | 0–1.002 |  |
| `A4/A4_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 19 | 0–920.1 | 0–0.5025 |  |
| `A4/A4_temperature_z=10[cm].csv` | `Time [s], T [K]` | 30 | 0–920.1 | 297.9–391 |  |
| `A4/A4_temperature_z=110[cm].csv` | `Time [s], T [K]` | 41 | 0–920.2 | 298.5–381.6 |  |
| `A4/A4_temperature_z=35[cm].csv` | `Time [s], T [K]` | 39 | 0–920.2 | 297.9–390.3 |  |
| `A4/A4_temperature_z=60[cm].csv` | `Time [s], T [K]` | 45 | 0–920.6 | 297.9–387.8 |  |
| `A4/A4_temperature_z=85[cm].csv` | `Time [s], T [K]` | 41 | 0–921.6 | 298.2–384.7 |  |
| `A5/A5_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 34 | 0–694.7 | 0–1.001 |  |
| `A5/A5_mole_fraction_CO2.csv` | `Time [s], Y_CO2` | 19 | 0–694.6 | 0–0.5111 |  |
| `A5/A5_temperature_z=10[cm].csv` | `Time [s], T [K]` | 27 | 0–694.3 | 297.3–395.7 |  |
| `A5/A5_temperature_z=110[cm].csv` | `Time [s], T [K]` | 42 | 0–692.6 | 297.8–386.4 |  |
| `A5/A5_temperature_z=35[cm].csv` | `Time [s], T [K]` | 32 | 0–694.5 | 297.3–396.8 |  |
| `A5/A5_temperature_z=60[cm].csv` | `Time [s], T [K]` | 35 | 0–694.4 | 297.3–393.6 |  |
| `A5/A5_temperature_z=85[cm].csv` | `Time [s], T [K]` | 32 | 0–694.5 | 297.6–389.7 |  |
| `A6/A6_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 26 | 0–1005 | 0–1.001 |  |
| `A6/A6_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 19 | 0–1005 | 0–0.4986 |  |
| `A6/A6_temperature_z=10[cm].csv` | `Time [s], T [K]` | 32 | 0–1005 | 309–410.7 |  |
| `A6/A6_temperature_z=110[cm].csv` | `Time [s], T [K]` | 29 | 0–1006 | 317.7–397.4 |  |
| `A6/A6_temperature_z=35[cm].csv` | `Time [s], T [K]` | 38 | 0–1006 | 316.8–406.5 |  |
| `A6/A6_temperature_z=60[cm].csv` | `Time [s], T [K]` | 34 | 0–1005 | 318.1–402.5 |  |
| `A6/A6_temperature_z=85[cm].csv` | `Time [s], T [K]` | 33 | 0–1005 | 318–399.8 |  |
| `A7/A7_mole_fraction_CH4.csv` | `Time [s], Y_CH4` | 28 | 0–1061 | 0–1.001 |  |
| `A7/A7_mole_fraction_CO2.csv` | `Time [s], Y_CO2` | 17 | 0–1060 | 0–0.4962 |  |
| `A7/A7_temperature_z=10[cm].csv` | `Time [s], T [K]` | 29 | 0–1059 | 319.9–423 |  |
| `A7/A7_temperature_z=110[cm].csv` | `Time [s], T [K]` | 26 | 0–1059 | 337.5–412.6 |  |
| `A7/A7_temperature_z=35[cm].csv` | `Time [s], T [K]` | 35 | 0–1059 | 335–419.8 |  |
| `A7/A7_temperature_z=60[cm].csv` | `Time [s], T [K]` | 31 | 0–1060 | 337.6–416.4 |  |
| `A7/A7_temperature_z=85[cm].csv` | `Time [s], T [K]` | 33 | 0–1059 | 337.5–413.9 |  |
| `B1/B1_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 13 | 0–1.034e+04 | 0–0.0633 |  |
| `B1/B1_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 14 | 0–1.035e+04 | 0–0.2023 |  |
| `B1/B1_mole_fraction_H2.csv` | `Time [s], Y_H2 [-]` | 25 | 0–1.034e+04 | 0–1.001 | 1 point(s) out of time order (the metrics helpers sort by time) |
| `B1/B1_temperature_z=10[cm].csv` | `Time [s], T [K]` | 20 | 0–1.034e+04 | 298.1–341.1 |  |
| `B1/B1_temperature_z=110[cm].csv` | `Time [s], T [K]` | 18 | 0–1.035e+04 | 297.9–340.1 |  |
| `B1/B1_temperature_z=35[cm].csv` | `Time [s], T [K]` | 18 | 0–1.035e+04 | 298.1–340.3 |  |
| `B1/B1_temperature_z=60[cm].csv` | `Time [s], T [K]` | 18 | 0–1.034e+04 | 298.1–340.1 |  |
| `B1/B1_temperature_z=85[cm].csv` | `Time [s], T [K]` | 18 | 0–1.035e+04 | 298.2–340.4 |  |
| `B2/B2_mole_fraction_CH4.csv` | `Time [s], Y_CH4 [-]` | 17 | 0–3310 | 0–0.08164 |  |
| `B2/B2_mole_fraction_CO2.csv` | `Time [s], Y_CO2 [-]` | 10 | 0–3308 | 0–0.1992 |  |
| `B2/B2_mole_fraction_H2.csv` | `Time [s], Y_H2 [-]` | 24 | 0–3309 | 0–1.001 |  |
| `B2/B2_temperature_z=10[cm].csv` | `Time [s], T [K]` | 30 | 0–3308 | 297.4–385.4 |  |
| `B2/B2_temperature_z=110[cm].csv` | `Time [s], T [K]` | 30 | 0–3309 | 297.9–382.5 |  |
| `B2/B2_temperature_z=35[cm].csv` | `Time [s], T [K]` | 34 | 0–3308 | 297.7–382.9 |  |
| `B2/B2_temperature_z=60[cm].csv` | `Time [s], T [K]` | 35 | 0–3308 | 297.7–382.7 |  |
| `B2/B2_temperature_z=85[cm].csv` | `Time [s], T [K]` | 31 | 0–3307 | 298–382.4 |  |

## Use

- `core/test/papers/streb_2021/streb_2021.cpp`: outlet curve NRMSE (normalised
  by the feed mole fraction) and front time at half the feed fraction for CO₂
  and CH₄ (and the H₂ curve for B1, B2); thermocouple RMSE pooled over the
  five positions.
- Embedded as experimental data in the bundled `Streb2021_A1` and
  `Streb2021_A3` decks (`examples/decks/`).

## Known caveats

- **Simulated curves in the files.** See the re-check above. The CH₄ fronts of
  A2, A3, A5, A6 and B2, most thermocouple peaks and the TI1 tails of A6 and A7
  follow the paper's simulated lines.
- **Piping delays.** The compositions are measured at the mass spectrometer,
  downstream of the back-pressure regulator and the mass flow meters, after
  10.51 m of piping. The feed also passes 3.52 m (high-flow MFC) or 2.84 m
  (low-flow MFC) of piping before the column. Part I gives both lengths with
  an effective diameter of 6 mm that includes the dead volume of valves,
  regulators and sensors (Table 1, footnote c). The paper models both pipes as
  isothermal plug flow, the downstream one at column pressure up to the BPR
  and at ambient pressure after it (Sect. 3.2). The decks model the
  downstream line as one plug-flow volume at column pressure (0.142 L, fitted
  on A3) and have no upstream delay. The upstream pipe delays the arrival of
  the feed, and so also the thermocouple fronts, by its volume over the feed
  flow: about 0.08 L / 20 cm³/s = 4 s for A3.
- **Thermocouples on the centre line.** The paper says its simulated
  temperatures cool slightly faster than the centre-line thermocouples
  (Sect. 4.2.1) and peak slightly lower than them in the ternary runs
  (Sect. 4.2.3), because the 1D model has no radial profile.
- **Out-of-order points.** Two files have a point earlier in time than the
  one before it: `A1/A1_temperature_z=10[cm].csv` (rows 15–16, near 260 s on
  the steep rise) and `B1/B1_mole_fraction_H2.csv` (rows 3–4, near 58 s).
  The validation helpers sort the points by time before use.
- Header spelling differs between files (`Y_CO2` without `[-]` in A5 and A7,
  `Y_CH4` in A7); the loaders do not read the header.
- Values slightly above the physical limit (y up to 1.003) are digitising
  error.

## Open items

- **Re-digitise all 61 files from the symbols only**, or get the measured data
  from the authors (ETH Zurich). Then re-derive the per-case flow factors and
  the A3 calibration, and reset the tolerances. Closable without engine work.
