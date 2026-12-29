# Data: Henrotin et al. (2024)

Measured curves from Henrotin, Heymans, Duprez, Mouchaham, Serre, Wong, Robinson,
Mulrooney, Casaban, De Weireld, *Lab-scale pilot for CO₂ capture vacuum pressure swing
adsorption: MIL-160(Al) vs zeolite 13X*, Carbon Capture Science & Technology 12:100224
(2024), doi:[10.1016/j.ccst.2024.100224](https://doi.org/10.1016/j.ccst.2024.100224),
and its Supporting Information (SI). The paper test is
[`core/test/papers/henrotin_2024/`](../../test/papers/henrotin_2024/).

**The curves are digitised from figures.** The paper and the SI give no tabulated
curves. `digitise_figures.py` (this folder) writes every curve file from the figure
rasters embedded in the paper's PDF and the SI's .docx. A rerun on the same files gives
these files byte for byte. The PDF and the SI are not in the repository.

**The two DOE tables are printed numbers, not digitised.** `doe_13X.csv` and
`doe_MIL160.csv` are SI Tables S2 and S3 as printed: the settings, the measured purity,
recovery, energy and productivity, and their uncertainties, of the 28 and 42 cycle
runs. `examples/henrotin_2024.py --doe` and `--calibrate` read them.

| Files | Figure | What | Units |
|---|---|---|---|
| `13X_CO2_isotherm_20C.csv`, `_30C.csv`, `_40C.csv` | Fig. 4, left panel | The measured CO₂ isotherm points on zeolite 13X | Pa, mol/kg |
| `13X_y_CO2.csv`, `MIL160_y_CO2.csv` | Fig. 5 (a), (b) | Breakthrough: outlet CO₂ mole fraction, 1 Nm³/h of 15/85 CO₂/N₂ into a clean column | s, mole fraction |
| `13X_T_bottom.csv`, `13X_T_top.csv` | Fig. 5 (c) | Breakthrough: the immersion-sleeve thermocouples at 5 cm (bottom) and 25 cm (top) above the bottom of the bed | s, K |
| `MIL160_T_bottom.csv`, `MIL160_T_top.csv` | Fig. 5 (d) | As above, MIL-160(Al) | s, K |
| `13X_Exp23_T_bottom.csv`, `13X_Exp23_T_top.csv`, `13X_Exp23_P.csv` | SI Fig. S4 | One cycle of DOE experiment 23 (13X): the two thermocouples and the column pressure. Time 0 is the start of adsorption | s, K, Pa |
| `MIL160_Exp27_T_bottom.csv`, `MIL160_Exp27_T_top.csv`, `MIL160_Exp27_P.csv` | SI Fig. S5 | As above, DOE experiment 27 (MIL-160(Al)) | s, K, Pa |
| `doe_13X.csv`, `doe_MIL160.csv` | SI Tables S2, S3 (printed) | The design of experiments: settings and measured KPIs of each run | s, Nm³/h, bar, %, kWh/t, t/(m³ day) |

## Method (`digitise_figures.py`)

- **Sources.** Fig. 4 is the second image of page 9 of the PDF, a 1800 × 925 px JPEG
  (300 ppi). Fig. 5 is the 1800 × 894 px JPEG (300 ppi) on page 10 of the PDF,
  extracted without resampling (`pdfimages -j`). Figs. S4 and S5 are
  `word/media/image4.png` and `image5.png` of the SI (1387 × 1046 px).
- **Axes.** Fig. 5: each panel is calibrated on its grid lines (13X: 0 and 6000 s;
  MIL-160(Al): 0 and 3500 s; y: 0 and 15 %, 20 and 80 °C). Figs. S4 and S5 have no
  grid: each panel is calibrated on its tick marks (50 and 350 s; the end ticks of
  the temperature and pressure axes). A grid line or a tick is found to ±0.5 px. On
  the axes, ±0.5 px is ±5 s and ±0.03 % CO₂ (Fig. 5, 13X), ±0.11 °C (Fig. 5), ±0.16 s,
  ±0.02 °C and ±0.003 bar (Fig. S4).
- **Curves.** Each series is found by its colour: black (Fig. 5 CO₂), red and green
  (Fig. 5 bottom and top sensor), matplotlib blue and orange (Figs. S4 and S5 bottom
  and top sensor; the pressure is blue). The frame, the tick marks (4 px inside the
  frame) and the legend boxes are masked. In each pixel column the colour runs are
  found. A short run (≤ 6 px, the line width) gives one point at its centre, every
  6 px along x. A longer run is a steep stretch (a front, a step change of pressure):
  it gives a point every 6 px along y.
- **Isotherm points (Fig. 4).** The panel is calibrated on its grid lines (0 and 1 bar;
  1 and 4 mmol/g). The markers are filled disks over the fit lines of the same colour. An
  opening of the colour mask with a disk of 8 px radius removes the lines and keeps the
  markers; a point is the centre of a marker. ±0.5 px is ±0.0007 bar and ±0.002 mmol/g.
  A marker that a marker of a different colour covers is not in the files.
- **Gaps.** The Fig. 5 curves are dashed: there are no points in the gaps. Where the
  bottom and top sensor curves cross, the curve drawn first is hidden for a few
  pixels. In Figs. S4 and S5 the red step-transition lines hide the curves for 3 px.
- **Conversions.** % → mole fraction; °C → K (+273.15); bar → Pa.

Each file was checked by eye on an overlay of its points on the figure.

## Limits

- The line width (about 3 px in Fig. 5, 2 px in Figs. S4 and S5) limits the resolution
  of a point across the line, to about ±1.5 px.
- The SI does not say which transducer gives the pressure of Figs. S4 and S5. The
  pilot measures the pressure before the beds (the feed side, the bottom) and after
  the top flow meter (Section 2.1). The paper test compares the simulated pressure at
  the bottom of the bed.
- The thermocouples of Fig. 5 start the run at about 24 °C (13X) and 25 °C
  (MIL-160(Al)); the bed then settles at the 28.4 °C and 25.1 °C that Section 3.1
  gives.
