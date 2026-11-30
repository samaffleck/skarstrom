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

**Re-digitised from the measured symbols only (2026-11-30)** with
[`digitise_figures.py`](digitise_figures.py). The earlier files (before
2026-11-30) mixed measured points and the paper's simulated lines; see
"Earlier files" below.

## Source figures

All figures are in part I (Adsorption 27:541–558). Each panel plots the
measured points as symbols and the paper's three simulations as lines:
extended Sips (dashed), IAST (dotted) and RAST (solid). The lines use a darker
shade of the series colour. The temperature axis is in °C; the files are in K
(°C + 273.15).

| Files | Figure, panel (page) | Graphics | Time axis | Temperature axis | Mole-fraction axis |
|---|---|---|---|---|---|
| `A3/*` | Fig. 6, top "Temperatures inside column", bottom "Composition after column outlet" (p. 550) | vector | 0 to about 1180 s | 20–160 °C | 0–1.0 |
| `A2/*` | Fig. 7a (p. 552) | 300 ppi raster | 0 to about 1450 s | 20–160 °C | 0–1.0 |
| `A4/*` | Fig. 7b | 300 ppi raster | 0 to about 920 s | 20–160 °C | 0–1.0 |
| `A1/*` | Fig. 7c | 300 ppi raster | 0 to about 4040 s | 20–160 °C | 0–1.0 |
| `A5/*` | Fig. 7d | 300 ppi raster | 0 to about 695 s | 20–160 °C | 0–1.0 |
| `A6/*` | Fig. 7e | 300 ppi raster | 0 to about 1005 s | 20–160 °C | 0–1.0 |
| `A7/*` | Fig. 7f | 300 ppi raster | 0 to about 1060 s | 20–160 °C | 0–1.0 |
| `B2/*` | Fig. 11a (p. 554) | 300 ppi raster | 0 to about 3310 s | **20–140 °C** | 0–1.0 |
| `B1/*` | Fig. 11c | 300 ppi raster | 0 to about 10 340 s | 20–160 °C | 0–1.0 |

Symbols: in Fig. 6, CH₄ diamonds and CO₂ squares; in Figs. 7 and 11, CH₄
squares, CO₂ diamonds, H₂ circles. Thermocouples TI1–TI5 (squares, diamonds,
left triangles, right triangles, circles) are at 10, 35, 60, 85 and 110 cm from
the column bottom, at r = 0 (Sect. 2.2.2).

## Method (2026-11-30)

Run: `python3 -I core/data/streb_2021/digitise_figures.py <local PDF of part I>
[--overlays <scratch dir>]`. The script reads the PDF and writes the 65 CSV
files in place (same names, headers and units). It does not store the PDF or
any image in the repository.

- **Fig. 6 (A3), vector.** Every symbol is its own path in the PDF, stroked in
  the series colour (the lines are separate paths of a darker shade). The
  script takes the centre of each symbol path (box centre; vertex centroid for
  triangles) and maps it with the gridline paths of the figure. This is exact
  to the drawing: 956 points per outlet curve (every 1.2 s) and 237 per
  thermocouple (every 5 s), all kept.
- **Figs. 7 and 11, raster.** The plot area is an embedded lossless 300 ppi
  raster (text and ticks are vector on top). For each series the script:
  1. classifies a pixel as the series' symbol colour when it is a blend of that
     colour and white, and no other colour of the panel (this series' line
     colour, or another series' symbol or line colour) explains it better;
  2. matches the symbol outline, taken from the figure's own legend, against
     that mask (FFT correlation). Outline pixels on or next to a model line of
     the same series count as unknown (lines are drawn over the symbols);
     pixels on the frame or a legend count as misses;
  3. accepts a centre when ≥ 70 % of the outline that is not under a line is
     found in the symbol colour, ≥ 35 % of the whole outline is found away
     from any line (a line's anti-aliased fringe looks like a light symbol
     pixel), every quadrant of the visible outline is ≥ 40 % found, and
     ≤ 25 % of the outline is covered by symbols of another series;
  4. reduces the accepted region to its medial axis (Zhang–Suen thinning): an
     isolated symbol gives its centre, a run of overlapping symbols gives the
     curve through their centres; points closer than 4 px are merged;
  5. drops a point that lies within 3 px of a point of another series of the
     same panel (overlap, "Dropped" column);
  6. maps pixels to data with a least-squares fit through the panel frame and
     its gridlines (tick values as printed).
  Every point in a run of overlapping symbols is kept (no thinning beyond the
  4 px merge): 32–187 points per raster file; 132 points were dropped as overlaps in all.
- **Checks.** Each panel was overlaid with the new points (scratch images, not
  in the repository); the points sit on the symbols and not on the lines. In
  A3 the first CH₄ point above y = 0.01 is at 143 s and the first CO₂ point
  above 0.01 at 395 s; the text says "After 140 s ... CH₄ breaks through" and
  "After 400 s ... CO₂ breakthrough occurs" (Sect. 4.2.1).

**Uncertainty.**

| Source | Time | Temperature | Mole fraction |
|---|---|---|---|
| Fig. 6 (vector) | < 0.1 s | < 0.05 K | < 0.001 |
| One raster pixel | A5 0.9 s, A4 1.2 s, A6 1.3 s, A7 1.3 s, A2 1.8 s, B2 4.2 s, A1 5.1 s, B1 13 s | 0.43 K (B2 0.37 K) | 0.0031 |
| Raster symbol centre | ±1 px isolated, ±2 px in a run of symbols | | |

**Known limits of the raster files.**

- Symbols drawn under another series are not recovered. So the thermocouple
  baselines before the first front are mostly in the TI5 file only (TI5 is
  drawn on top); TI1–TI4 start at their fronts. The CH₄ files start at the CH₄
  front (the CH₄ baseline is under the CO₂ symbols). In B1, TI1–TI4 hold only
  their peaks (32–43 points).
- Symbols largely hidden by a model line can be missed (some peak tops in
  A5 TI1–TI2, B2 TI4). In B1, where a peak is a solid blob of symbols, the
  medial axis under-reads the top by about 3 K (TI5: file 51.5 °C, symbol top
  about 54 °C).
- The CH₄ fronts of A4 and A6 have no symbol below y_feed/2 (the fronts last
  about 2 s); the lowest symbols are at y = 0.42 (84.0 s) and 0.29 (152.1 s).
  In B1 and B2 the CH₄ step is 5 % of a 0–1 axis (16 px), so the half-feed time
  is uncertain by about ±30 s (B1) and ±20 s (B2). B2 keeps one or two points
  near 690 s where the model line crosses the symbol band.
- A few vertical-front points share one time (rounded pixel column); the
  metrics helpers make the series strictly increasing.

**Measured half-feed times and thermocouple peaks of the new files.**

| Run | CO₂ t(y_feed/2) [s] | CH₄ t(y_feed/2) [s] | Peak TI1 / TI2 / TI3 / TI4 / TI5 [K] (time [s]) |
|---|---|---|---|
| A1 | 3662 | 442 | 361.2 (263) / 352.7 (923) / 347.1 (1748) / 349.2 (2552) / 354.2 (3350) |
| A2 | 954 | 324 | 399.0 (104) / 391.0 (278) / 386.6 (462) / 386.2 (671) / 387.3 (881) |
| A3 | 409.9 | 143.9 | 406.9 (60) / 397.9 (130) / 396.5 (215) / 393.4 (305) / 390.4 (390) |
| A4 | 222.8 | 84.0 (lowest symbol, y = 0.42) | 408.6 (39) / 405.3 (84) / 398.8 (121) / 400.1 (167) / 400.3 (221) |
| A5 | 184.1 | 83.2 | 422.9 (35) / 415.3 (71) / 415.3 (105) / 411.4 (144) / 409.5 (180) |
| A6 | 439.6 | 152.1 (lowest symbol, y = 0.29) | 417.3 (62) / 410.5 (142) / 410.5 (229) / 407.1 (324) / 405.5 (418) |
| A7 | 415.6 | 140.4 | 423.8 (61) / 419.2 (132) / 414.9 (217) / 416.2 (305) / 415.5 (401) |
| B1 | 8438 | 354 (±30) | 336.4 (637) / 335.8 (2379) / 335.8 (4150) / 331.0 (5918) / 324.7 (7645), blob tops about 3 K higher |
| B2 | 2670 | 618 (±20; lowest symbol y = 0.026) | 387.5 (216) / 380.6 (756) / 382.1 (1310) / 381.4 (1880) / 362.5 (2415) |

Against the earlier files: the CH₄ fronts are 4–13 % earlier (A2 365 → 324 s,
A3 156.5 → 143.9 s, A5 95.0 → 83.2 s, A6 160.6 → 152.1 s, A7 146.2 → 140.4 s,
B2 713 → 618 s; A1 459 → 442 s), the CO₂ fronts 0–3 % earlier (A3 414.9 →
409.9 s, A5 189.5 → 184.1 s), and most thermocouple peaks are higher (A3 TI1 397.7 → 406.9 K, A4
TI1 391.0 → 408.6 K, A5 TI1 395.7 → 422.9 K) except where the earlier files
followed a model line that peaked above the symbols (A1 TI1 365.5 → 361.2 K,
B2 TI5 382.5 → 362.5 K, B1 TI5 340.1 → 324.7 K).

## Earlier files (before 2026-11-30)

The earlier files had 10–45 points each; their tool and operator were not
recorded. A re-check on 2026-11-29 found that wherever the symbols and the
model lines of a panel separate, they follow the line (mostly the dashed
extended-Sips line): for example the CH₄ fronts of A2 (365 s against about
325 s for the symbols), A3, A5, A6 and B2, most thermocouple peaks, and the
TI1 tails of A6 and A7. They are replaced by the files below.

## Files

Columns: *Points* counts data rows; *Dropped* counts points removed because
they overlap a point of another series; *Time range* and *Data range* are the
minimum and maximum of the points. Every file is two columns, time in s and
the quantity named in the header, comma-separated, sorted by time.

| File | Source | Points | Dropped (overlap) | Time range [s] | Data range | Note |
|---|---|---|---|---|---|---|
| `A1/A1_mole_fraction_CH4.csv` | Fig. 7 | 165 | 0 | 437.2–3985 | 0.04206–1.002 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `A1/A1_mole_fraction_CO2.csv` | Fig. 7 | 141 | 0 | 43–4000 | -0.003115–0.4174 |  |
| `A1/A1_temperature_z=10[cm].csv` | Fig. 7 | 68 | 1 | 63.5–1471 | 304.2–361.2 | starts at its front: the earlier symbols are under the other thermocouples |
| `A1/A1_temperature_z=35[cm].csv` | Fig. 7 | 76 | 1 | 130–3299 | 297.5–352.7 | starts at its front: the earlier symbols are under the other thermocouples |
| `A1/A1_temperature_z=60[cm].csv` | Fig. 7 | 90 | 0 | 197.4–3991 | 297.9–347.1 | starts at its front: the earlier symbols are under the other thermocouples |
| `A1/A1_temperature_z=85[cm].csv` | Fig. 7 | 84 | 1 | 274.2–4011 | 298.8–349.2 | starts at its front: the earlier symbols are under the other thermocouples |
| `A1/A1_temperature_z=110[cm].csv` | Fig. 7 | 147 | 1 | 12.3–4036 | 298.1–354.2 |  |
| `A2/A2_mole_fraction_CH4.csv` | Fig. 7 | 131 | 0 | 322.3–1323 | 0.04206–0.9984 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `A2/A2_mole_fraction_CO2.csv` | Fig. 7 | 147 | 0 | 12.5–1431 | 0–0.4984 |  |
| `A2/A2_temperature_z=10[cm].csv` | Fig. 7 | 163 | 0 | 36.3–1340 | 297.7–399 | starts at its front: the earlier symbols are under the other thermocouples |
| `A2/A2_temperature_z=35[cm].csv` | Fig. 7 | 135 | 0 | 109.6–1292 | 300.1–391 | starts at its front: the earlier symbols are under the other thermocouples |
| `A2/A2_temperature_z=60[cm].csv` | Fig. 7 | 146 | 1 | 155.8–1410 | 301.8–386.6 | starts at its front: the earlier symbols are under the other thermocouples |
| `A2/A2_temperature_z=85[cm].csv` | Fig. 7 | 142 | 2 | 212.6–1434 | 301.8–386.2 | starts at its front: the earlier symbols are under the other thermocouples |
| `A2/A2_temperature_z=110[cm].csv` | Fig. 7 | 157 | 1 | 5.1–1426 | 297.7–387.3 |  |
| `A3/A3_mole_fraction_CH4.csv` | Fig. 6 (vector) | 956 | 0 | 0–1179 | -0.0006929–0.9984 |  |
| `A3/A3_mole_fraction_CO2.csv` | Fig. 6 (vector) | 956 | 0 | 0–1179 | -0.0006437–0.4947 |  |
| `A3/A3_temperature_z=10[cm].csv` | Fig. 6 (vector) | 237 | 0 | 0–1180 | 298.2–406.9 |  |
| `A3/A3_temperature_z=35[cm].csv` | Fig. 6 (vector) | 237 | 0 | 0–1180 | 298.2–397.9 |  |
| `A3/A3_temperature_z=60[cm].csv` | Fig. 6 (vector) | 237 | 0 | 0–1180 | 297.8–396.5 |  |
| `A3/A3_temperature_z=85[cm].csv` | Fig. 6 (vector) | 237 | 0 | 0–1180 | 297.9–393.4 |  |
| `A3/A3_temperature_z=110[cm].csv` | Fig. 6 (vector) | 237 | 0 | -0–1180 | 298.1–390.4 |  |
| `A4/A4_mole_fraction_CH4.csv` | Fig. 7 | 100 | 0 | 84–594.4 | 0.419–0.9984 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `A4/A4_mole_fraction_CO2.csv` | Fig. 7 | 141 | 0 | 7.3–907.1 | 0–0.5047 |  |
| `A4/A4_temperature_z=10[cm].csv` | Fig. 7 | 114 | 4 | 8.5–613 | 297.3–408.6 | starts at its front: the earlier symbols are under the other thermocouples |
| `A4/A4_temperature_z=35[cm].csv` | Fig. 7 | 158 | 4 | 30.6–855.9 | 296.2–405.3 | starts at its front: the earlier symbols are under the other thermocouples |
| `A4/A4_temperature_z=60[cm].csv` | Fig. 7 | 153 | 7 | 44.7–908.4 | 297.1–398.8 | starts at its front: the earlier symbols are under the other thermocouples |
| `A4/A4_temperature_z=85[cm].csv` | Fig. 7 | 126 | 6 | 41.2–803.8 | 297.1–400.1 | starts at its front: the earlier symbols are under the other thermocouples |
| `A4/A4_temperature_z=110[cm].csv` | Fig. 7 | 167 | 1 | -0.8–918.7 | 298.1–400.3 |  |
| `A5/A5_mole_fraction_CH4.csv` | Fig. 7 | 126 | 0 | 82.8–565 | 0.03583–0.9953 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `A5/A5_mole_fraction_CO2.csv` | Fig. 7 | 155 | 0 | 7.3–679.2 | -0.003115–0.4984 |  |
| `A5/A5_temperature_z=10[cm].csv` | Fig. 7 | 100 | 22 | 20.5–641.5 | 297.3–422.9 | starts at its front: the earlier symbols are under the other thermocouples |
| `A5/A5_temperature_z=35[cm].csv` | Fig. 7 | 92 | 21 | 30.1–623 | 296.2–415.3 | starts at its front: the earlier symbols are under the other thermocouples |
| `A5/A5_temperature_z=60[cm].csv` | Fig. 7 | 159 | 6 | 45.2–687.3 | 297.1–415.3 | starts at its front: the earlier symbols are under the other thermocouples |
| `A5/A5_temperature_z=85[cm].csv` | Fig. 7 | 140 | 2 | 64.5–641.6 | 301–411.4 | starts at its front: the earlier symbols are under the other thermocouples |
| `A5/A5_temperature_z=110[cm].csv` | Fig. 7 | 156 | 0 | 30.1–688 | 298.1–409.5 |  |
| `A6/A6_mole_fraction_CH4.csv` | Fig. 7 | 130 | 0 | 152.1–834.6 | 0.285–1.002 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `A6/A6_mole_fraction_CO2.csv` | Fig. 7 | 152 | 0 | 11–989.7 | 0.003115–0.4953 |  |
| `A6/A6_temperature_z=10[cm].csv` | Fig. 7 | 166 | 0 | 18.6–1002 | 311.6–417.3 | starts at its front: the earlier symbols are under the other thermocouples |
| `A6/A6_temperature_z=35[cm].csv` | Fig. 7 | 128 | 0 | 50.4–959.1 | 318.8–410.5 | starts at its front: the earlier symbols are under the other thermocouples |
| `A6/A6_temperature_z=60[cm].csv` | Fig. 7 | 149 | 6 | 41.7–996.2 | 317.1–410.5 | starts at its front: the earlier symbols are under the other thermocouples |
| `A6/A6_temperature_z=85[cm].csv` | Fig. 7 | 137 | 7 | 105.3–994.9 | 322.7–407.1 | starts at its front: the earlier symbols are under the other thermocouples |
| `A6/A6_temperature_z=110[cm].csv` | Fig. 7 | 144 | 2 | 3.4–996 | 318.1–405.5 |  |
| `A7/A7_mole_fraction_CH4.csv` | Fig. 7 | 120 | 0 | 140–842.8 | 0.04829–0.9984 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `A7/A7_mole_fraction_CO2.csv` | Fig. 7 | 148 | 0 | 14.1–1044 | 0.003115–0.4922 |  |
| `A7/A7_temperature_z=10[cm].csv` | Fig. 7 | 187 | 0 | 23.5–1049 | 321.6–423.8 | starts at its front: the earlier symbols are under the other thermocouples |
| `A7/A7_temperature_z=35[cm].csv` | Fig. 7 | 137 | 1 | 44.9–1049 | 336.6–419.2 | starts at its front: the earlier symbols are under the other thermocouples |
| `A7/A7_temperature_z=60[cm].csv` | Fig. 7 | 166 | 17 | 69.2–1051 | 339.2–414.9 | starts at its front: the earlier symbols are under the other thermocouples |
| `A7/A7_temperature_z=85[cm].csv` | Fig. 7 | 124 | 16 | 101.4–1030 | 341.4–416.2 | starts at its front: the earlier symbols are under the other thermocouples |
| `A7/A7_temperature_z=110[cm].csv` | Fig. 7 | 130 | 0 | 22.2–1002 | 337.7–415.5 |  |
| `B1/B1_mole_fraction_CH4.csv` | Fig. 11 | 125 | 0 | 204.3–10173 | -0.004673–0.05763 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `B1/B1_mole_fraction_CO2.csv` | Fig. 11 | 133 | 0 | 413.9–10200 | 0–0.1869 | starts at 413 s: earlier baseline symbols are under other series |
| `B1/B1_mole_fraction_H2.csv` | Fig. 11 | 156 | 0 | 60.2–10200 | 0.02648–0.9984 |  |
| `B1/B1_temperature_z=10[cm].csv` | Fig. 11 | 32 | 0 | 544.9–1344 | 303.8–336.4 | peak only: baseline and tail are under the other thermocouples |
| `B1/B1_temperature_z=35[cm].csv` | Fig. 11 | 37 | 0 | 2222–3270 | 302.3–335.8 | peak only: baseline and tail are under the other thermocouples |
| `B1/B1_temperature_z=60[cm].csv` | Fig. 11 | 40 | 0 | 3927–4870 | 301.4–335.8 | peak only: baseline and tail are under the other thermocouples |
| `B1/B1_temperature_z=85[cm].csv` | Fig. 11 | 43 | 0 | 5774–8551 | 296.6–331 | peak only: baseline and tail are under the other thermocouples |
| `B1/B1_temperature_z=110[cm].csv` | Fig. 11 | 151 | 0 | 34–10173 | 296.4–324.7 |  |
| `B2/B2_mole_fraction_CH4.csv` | Fig. 11 | 108 | 0 | 618.1–3299 | 0.02648–0.07009 | starts at the CH₄ front: the baseline symbols are under the CO₂ symbols |
| `B2/B2_mole_fraction_CO2.csv` | Fig. 11 | 114 | 0 | 563.7–3312 | -0.003115–0.1963 | starts at 563 s: earlier baseline symbols are under other series |
| `B2/B2_mole_fraction_H2.csv` | Fig. 11 | 153 | 0 | 35.8–3304 | 0.001558–1.002 |  |
| `B2/B2_temperature_z=10[cm].csv` | Fig. 11 | 70 | 1 | 69.3–789.9 | 301.6–387.5 | starts at its front: the earlier symbols are under the other thermocouples |
| `B2/B2_temperature_z=35[cm].csv` | Fig. 11 | 64 | 1 | 207.6–1196 | 302.9–380.6 | starts at its front: the earlier symbols are under the other thermocouples |
| `B2/B2_temperature_z=60[cm].csv` | Fig. 11 | 86 | 0 | 321.4–2558 | 297.3–382.1 | starts at its front: the earlier symbols are under the other thermocouples |
| `B2/B2_temperature_z=85[cm].csv` | Fig. 11 | 106 | 0 | 430.3–3166 | 296.9–381.4 | starts at its front: the earlier symbols are under the other thermocouples |
| `B2/B2_temperature_z=110[cm].csv` | Fig. 11 | 163 | 0 | 10.7–3308 | 297.4–362.5 |  |

## Use

- `core/test/papers/streb_2021/streb_2021.cpp`: outlet curve NRMSE (normalised
  by the feed mole fraction) and front time at half the feed fraction for CO₂
  and CH₄ (and the H₂ curve for B1, B2); thermocouple RMSE pooled over the
  five positions.
- Embedded as experimental data in the bundled `Streb2021_A1` and
  `Streb2021_A3` decks (`examples/decks/`).

## Known caveats

- **Piping delays.** The compositions are measured at the mass spectrometer,
  downstream of the back-pressure regulator and the mass flow meters, after
  10.51 m of piping. The feed also passes 3.52 m (high-flow MFC) or 2.84 m
  (low-flow MFC) of piping before the column. Part I gives both lengths with
  an effective diameter of 6 mm that includes the dead volume of valves,
  regulators and sensors (Table 1, footnote c). The paper models both pipes as
  isothermal plug flow, the downstream one at column pressure up to the BPR
  and at ambient pressure after it (Sect. 3.2). The decks model the
  downstream line as one plug-flow volume at column pressure (0.0431 L, fitted
  on A3 against these files on 2026-11-30) and have no upstream delay. The upstream
  pipe delays the arrival of the feed, and so also the thermocouple fronts, by
  its volume over the feed flow: about 0.08 L / 20 cm³/s = 4 s for A3.
- **Thermocouples on the centre line.** The paper says its simulated
  temperatures cool slightly faster than the centre-line thermocouples
  (Sect. 4.2.1) and peak slightly lower than them in the ternary runs
  (Sect. 4.2.3), because the 1D model has no radial profile.
- **Feed temperature at 45 and 65 °C.** TI1 of A6 and A7 settles below the
  thermostat temperature after the CO₂ front (new files: about 39 and 52 °C).
- Header spelling differs between files (`Y_CO2` without `[-]` in A5 and A7,
  `Y_CH4` in A7), kept from the earlier files; the loaders do not read the
  header.
- Values slightly outside 0–1 (−0.003 to 1.002) are digitising error.

## Open items

- None for the data themselves. The A3 calibration and the flow factors of
  `core/test/papers/streb_2021/` were re-fitted to these files on 2026-11-30;
  the tolerances and the IAST comparison follow (see that README).
