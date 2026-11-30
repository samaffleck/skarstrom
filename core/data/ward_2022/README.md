# Digitised curves: Ward & Pini (2022)

Curves for the three single-component CO₂ adsorption runs of Ward & Pini,
*Integrated uncertainty quantification and sensitivity analysis of
single-component dynamic column breakthrough experiments*, Adsorption
28:161–183 (2022), doi:[10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z)
(CC BY 4.0). The runs are those of the paper's ref. [5] (Pini, Joss, Hejazi
2021): pure CO₂ fed at 50, 100 and 200 cm³/min into a column of activated
carbon that starts under helium. Fig. 2 (p. 167, left column "Adsorption:")
shows the outlet CO₂ mole fraction, the thermocouple at z = L/4 = 0.0715 m
and the outlet volumetric flow. Its caption: "The open circles correspond to
experimental measurements [5] and the solid lines correspond to predictions
by the fitted 1D DCB model".

All the files are digitised from that figure. The raw data of ref. [5] are
not available here: the paper's data-availability statement points only to
example MATLAB code for the isotherm analysis. If the raw data become
available, they replace the measured files (protocol step 4 in
`core/test/papers/README.md`).

| Folder | What it is | Used as |
|---|---|---|
| `Qin=50/`, `Qin=100/`, `Qin=200/` | the **measurements**: the open circles of Fig. 2, digitised 2026-11-30 with `digitise_fig2.py` | the experiment; embedded in the bundled `Ward2022_Q*ccm` decks as experimental data |
| `paper_model/Qin=*/` | the **paper's model**: the solid lines of Fig. 2 (the fitted 1D DCB model), digitised before 2026-10-17 with an unrecorded tool | code-to-code reference |

The two folders use the same file names, headers and units. Every file has
two comma-separated columns: time in s and the quantity in the header. The
`[ccm]` in a file name is the feed flow `Qin` in cm³/min.

## Source figure

| Item | Record |
|---|---|
| Figure | Fig. 2, p. 167, left column. Its right column holds the desorption runs (100, 150, 250 ccm), which are not digitised. |
| Panels | top: y₁,out [-], 0–1; middle: T_tc [K], 290–320; bottom: f_out [ccm], 0–200. Time 0–3000 s on all three. |
| Colours | black 50 ccm, blue 100 ccm, red 200 ccm (caption). |
| Raster | one embedded JPEG image, 1421 × 1222 px at 300 ppi, on page 7 of the PDF. Rendering the page at a higher resolution adds no detail, so the script reads the embedded image (`pdfimages`). |
| Pixel scale | 177.8 px per 1000 s (5.62 s/px); 265 px per unit of y (0.0038 /px); 8.95 px/K (0.112 K/px); 1.335 px/ccm (0.75 ccm/px). |
| Axis calibration | least-squares lines through the tick positions read from the image (in `digitise_fig2.py`). |

## Measured files (`Qin=*/`, the open circles)

### Method

`digitise_fig2.py` (run: `python core/data/ward_2022/digitise_fig2.py --pdf
<local PDF> --out core/data/ward_2022 [--overlay <png>]`; the PDF and the image
stay outside the repository; needs numpy, Pillow and poppler's `pdfimages`):

1. Colour masks for the three marker colours. The legend box of the
   thermocouple panel is excluded.
2. A ring score: the fraction of 32 directions with a pixel of the colour at
   3.5–6 px from a trial centre (the drawn rings span about 3–6 px). An open
   circle scores about 1, also where a line crosses it; a line alone scores
   0.5 or less.
3. Where to look. In the thermocouple and outlet-flow panels the circles of
   all three flows sit on one regular time grid per panel: every 64.38 s
   (thermocouple, 47 times from 0 to 2961 s) and every 75.09 s (flow, 41 times
   from 0 to 3003 s). The grids were fitted to the isolated circles (residual
   SD about 3.4 s). For each grid time and colour the script searches the
   column ± 3 px over the full panel height. The outlet-mole-fraction circles
   are few and not on a grid; their approximate positions were placed by eye
   (`Y_SEEDS`) and are searched ± 4 px.
4. The centre of each circle is set by a ring template (+1 for pixels 3–6 px
   from the centre, −1 for pixels 6.5–7.5 px out), so that a line through
   the circle does not pull it.
5. Acceptance. Score ≥ 0.80: a fully visible circle. Score below 0.80 but a
   visible arc of ≥ 180° whose missing part is covered by other ink: a circle
   partly hidden by circles of another flow ("partly hidden", written). The
   seeded outlet-mole-fraction circles on the y = 1 line and the frame may
   instead show two opposite caps of ≥ 6 directions. Anything else is
   flagged and not written.

The result was checked by overlaying every point on the figure (the overlay
is not kept in the repository): each written point sits on one circle of its
colour, and no circle has two points.

### Files

| File | Points | Partly hidden | Range | Key values |
|---|---|---|---|---|
| `Qin=50/outlet_CO2_mole_fraction[-]_Qin=50[ccm].csv` | 6 | 2 | 1798–2847 s | 0.104 at 2457 s, 0.585 at 2516 s; y = 0.5 at about 2505 s (linear between those two) |
| `Qin=50/temperature[K]_z=0.0715[m]_Qin=50[ccm].csv` | 17 | 7 | 193–2969 s | peak 299.43 K at 636 s (ΔT = 6.43 K against 293 K); 293.86–293.93 K after 2700 s |
| `Qin=50/outlet_volumetric_flowrate_Qin=50[ccm].csv` | 25 | 0 | 0–2995 s | 43.3 ccm at t = 0; plateau 47.3 ccm |
| `Qin=100/outlet_CO2_mole_fraction[-]_Qin=100[ccm].csv` | 5 | 2 | 599–2059 s | 0.011 at 1176 s, 0.966 at 1255 s; no circle on the front (y = 0.5 at about 1216 s by linear interpolation only) |
| `Qin=100/temperature[K]_z=0.0715[m]_Qin=100[ccm].csv` | 26 | 17 | 124–2894 s | peak 307.78 K at 317 s (ΔT = 14.78 K); 293.31–293.39 K after 2750 s |
| `Qin=100/outlet_volumetric_flowrate_Qin=100[ccm].csv` | 34 | 0 | 0–3002 s | 82.2 ccm at t = 0; plateau 97.3 ccm |
| `Qin=200/outlet_CO2_mole_fraction[-]_Qin=200[ccm].csv` | 3 | 0 | 0–597 s | 0.006 at 526 s, 0.993 at 597 s; no circle on the front (y = 0.5 at about 562 s by linear interpolation only) |
| `Qin=200/temperature[K]_z=0.0715[m]_Qin=200[ccm].csv` | 47 | 0 | 0–2962 s | peak 313.97 K at 189 s (ΔT = 20.97 K); 292.60–292.81 K after 2690 s |
| `Qin=200/outlet_volumetric_flowrate_Qin=200[ccm].csv` | 41 | 0 | 0–3001 s | 62.7 ccm at t = 0; plateau 195.4 ccm |

### Dropped and ambiguous circles

Circles that lie under circles of another flow are not written. Where two
flows overlap, the later-drawn colour (red over blue over black) hides the
other; the hidden colour is then not identifiable.

- Thermocouple, 200 ccm: all 47 grid circles written.
- Thermocouple, 100 ccm: 21 of 47 dropped: t = 0 and 64 s (under the red
  circles), 644–837 s (under the red and black circles) and 15 times between
  1094 and 2961 s, where the three flows read within about 1 K of each other.
- Thermocouple, 50 ccm: 30 of 47 dropped: t = 0–129 s (under the red and
  blue circles) and 966–2639 s (under the blue and red circles, which read
  within 0.5 K).
- Outlet flow, 200 ccm: all 41 written. 100 ccm: the 7 circles at 75–525 s
  are dropped; they lie just under the red circles at the bottom of the panel.
  50 ccm: the 16 circles at 75–1201 s are dropped; they lie under the blue
  circles (both flows about 3.7 ccm there).
- Outlet mole fraction: at t = 0 the three flows coincide at y = 0; only the
  red circle is visible and written. A black arc beside the blue circle at
  about 1180 s, y = 0 cannot be separated from the start of the black line;
  it is dropped. 14 circles are written from this panel.
- The script also reports a few flagged locations that are not circles (a
  frame tick, line crossings). They are not written.

### Uncertainty

- Time: ± 3 s (about 0.5 px). The circles at t = 0 come out 3–4 s before
  the axis origin; those times are set to 0. The other times may carry the
  same −3 s offset.
- y: ± 0.004 (1 px). Thermocouple: ± 0.1 K (1 px), ± 0.15 K for partly
  hidden circles. Flow: ± 0.75 ccm (1 px).
- The y = 0.5 crossing times are coarse: at 100 and 200 ccm no circle lies on
  the front, and the 50 ccm front has two circles on it. The figure gives
  the measured front time only to about ± 40 s (100, 200 ccm) and ± 20 s
  (50 ccm).

## Model files (`paper_model/Qin=*/`, the solid lines)

| Item | Record |
|---|---|
| What was digitised | The solid lines of Fig. 2 (the paper's fitted model). Checked 2026-11-29 by an overlay on the figure image: each point sits on the solid line of its colour, within about one pixel. |
| Digitising tool and operator | Not recorded. The files predate the repository history, which starts with the open-source release (2026-10-17). The values sit on a regular grid (time steps of 1000/512 s in the temperature files), so a pixel-based digitiser on an enlarged image is likely. |

| File | Points | Time range [s] | Data range | Note |
|---|---|---|---|---|
| `paper_model/Qin=50/outlet_CO2_mole_fraction[-]_Qin=50[ccm].csv` | 27 | 0–2994 | 0–0.9961 | y = 0.5 at about 2574 s |
| `paper_model/Qin=50/outlet_volumetric_flowrate_Qin=50[ccm].csv` | 23 | 0–2998 | 2.163e-08–8.323e-07 | plateau 8.323e-07 m³/s = 49.9 ccm |
| `paper_model/Qin=50/temperature[K]_z=0.0715[m]_Qin=50[ccm].csv` | 31 | 0–3000 | 291.7–299.4 | peak 299.41 K at 619 s |
| `paper_model/Qin=100/outlet_CO2_mole_fraction[-]_Qin=100[ccm].csv` | 29 | 0–3000 | 0–0.9961 | y = 0.5 at about 1259 s |
| `paper_model/Qin=100/outlet_volumetric_flowrate_Qin=100[ccm].csv` | 26 | 0–3002 | 3.025e-08–1.686e-06 | plateau 1.686e-06 m³/s = 101.2 ccm |
| `paper_model/Qin=100/temperature[K]_z=0.0715[m]_Qin=100[ccm].csv` | 37 | 0–2996 | 291.4–306.1 | peak 306.05 K at 320 s |
| `paper_model/Qin=200/outlet_CO2_mole_fraction[-]_Qin=200[ccm].csv` | 28 | 0–2992 | 0–0.9974 | y = 0.5 at about 591 s |
| `paper_model/Qin=200/outlet_volumetric_flowrate_Qin=200[ccm].csv` | 30 | 0–2998 | 8.2e-08–3.333e-06 | plateau 3.333e-06 m³/s = 200 ccm |
| `paper_model/Qin=200/temperature[K]_z=0.0715[m]_Qin=200[ccm].csv` | 42 | 0–3008 | 291.7–313.3 | peak 313.28 K at 152 s |

## Measurements against the paper's model

From the two folders (all values read off the same figure):

| Flow | Thermocouple peak, measured / model | Late temperature, measured / model | Flow plateau, measured / model | y = 0.5, measured / model |
|---|---|---|---|---|
| 50 ccm | 299.43 K at 636 s / 299.41 K at 619 s | about 293.9 K / 292.9 K | 47.3 / 49.9 ccm | about 2505 s / 2574 s |
| 100 ccm | 307.78 K at 317 s / 306.05 K at 320 s | about 293.3 K / 293.0 K | 97.3 / 101.2 ccm | about 1216 s (coarse) / 1259 s |
| 200 ccm | 313.97 K at 189 s / 313.28 K at 152 s | about 292.7 K / 292.9 K | 195.4 / 200 ccm | about 562 s (coarse) / 591 s |

## Known caveats

- **Outlet-flow unit.** Fig. 2 gives f_out in ccm. The files hold the values
  in m³/s (ccm × 1.6667 × 10⁻⁸). The experimental-data loader does not parse
  units from headers.
- **Outlet-flow reference conditions.** The paper does not say at which
  temperature and pressure its ccm are counted. The model line equals f_in
  on the plateau, with pure CO₂ at the outlet at 1 bar (Table 4) and about
  293 K. The measured plateaus are 2–5 % below f_in.
- **Outlet flow before breakthrough.** The model line lies slightly above
  zero there (the front pushes out the helium in the bed voids, about 1.6 %
  of the feed by a hold-up estimate). The measured circles read about 3.7 ccm
  (100 ccm) and 7–9 ccm (200 ccm).
- **Flow at t = 0.** The measured flow starts at 43, 82 and 63 ccm and falls
  within the first time step; the model files start at about zero.
