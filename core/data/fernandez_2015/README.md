# Experimental data: Fernández et al. (2015)

Curves for the paper validation `core/test/papers/fernandez_2015/`:
J. Fernández, P. Marín, F. V. Díez, S. Ordóñez, *Coal mine ventilation air
methane combustion in a catalytic reverse flow reactor: Influence of emission
humidity*, Fuel Processing Technology 133 (2015) 202–209,
doi:[10.1016/j.fuproc.2015.02.005](https://doi.org/10.1016/j.fuproc.2015.02.005).

**These are digitised figure points, not measured data files.** The paper has no
SI and prints no data tables. If the measurements become available, they
replace these files (protocol step 4 in `core/test/papers/README.md`).

## How they were digitised

- Source: the figure images of the accepted manuscript (White Rose eprint 124481).
  They are raster images at 150–190 dpi, one panel per image. They are kept only
  in the git-ignored `core/test/papers/fernandez_2015/assets/`.
- Axes: the plot box is taken from the axis lines found in the image. The axis
  ranges of each figure span it exactly, as in Excel charts. The ranges are given
  per file below.
- Markers: the pixels of the series' grey level, eroded to drop the lines. The
  centre of the marker's bounding box is used (the Excel marker centre).
- Hidden markers: where another series' marker covers part of a marker, its
  centre is taken from the visible edge plus half the marker size (15–17 px).
  These points are marked below. Their reading uncertainty is about ±7 K. The
  others' is about ±2 K or ±0.003 in conversion.
- Triangles: the bounding-box centre lies about 2 px below a triangle's centroid.
  The bounding-box centre is used, as for the other markers.
- Operator: a coding agent, with a script written for the task (2026-11-29). The
  figures were checked by eye against the extracted values.

## Files

Each file has two columns (comma-separated, one header line), except the stability map.

| File | Figure / series | Axes | Points | Note |
|---|---|---|---|---|
| `fig2a_lightoff_conversion.csv` | Fig. 2a, black squares (one of 1000/2000/3000/5000 ppm CH₄; the curves overlap), no water, WHSV 0.98 | T 250–550 °C, X 0–0.8 | 13 | the legend symbols are lost in the manuscript text, so which concentration the squares are is not known. The test runs 1000 ppm (first-order: the conversion does not depend on it) |
| `fig2b_lightoff_conversion_w=3000ppm.csv` | Fig. 2b, black diamonds, 3000 ppm H₂O, 1000 ppm CH₄, WHSV 1.22 | T 300–475 °C, X 0–0.4 | 6 | the first diamond (≈ 330 °C) is hidden and not used |
| `fig2b_lightoff_conversion_w=8000ppm.csv` | Fig. 2b, dark grey triangles, 8000 ppm H₂O | as above | 4 | the triangles below 390 °C are hidden and not used |
| `fig2b_lightoff_conversion_w=23000ppm.csv` | Fig. 2b, light grey circles, 23000 ppm H₂O | as above | 7 | |
| — | Fig. 2b, 15000 ppm (squares) and 33000 ppm (crosses) | | | not digitised: the squares are mostly hidden, and the thin crosses do not survive the line removal |
| `fig3a_profile_tsw=600s_y=5400ppm_dry.csv` | Fig. 3a, black squares (no water), t_sw 600 s, 5400 ppm | z 0–0.4 m, T 0–600 °C | 5 | the thermocouples at z = 0.050, 0.116, 0.200, 0.284, 0.350 m |
| `fig3b_profile_tsw=100s_y=3600ppm_dry.csv` | Fig. 3b, black squares, 100 s, 3600 ppm | as above | 5 | z = 0.050, 0.116, 0.200 hidden behind the diamonds (edge method) |
| `fig4a_profile_tsw=300s_y=3600ppm_dry.csv` | Fig. 4a, black squares, 300 s, 3600 ppm | as above | 5 | z = 0.284 hidden (edge method) |
| `fig4b_profile_tsw=300s_y=4500ppm_dry.csv` | Fig. 4b, black squares, 300 s, 4500 ppm | as above | 5 | z = 0.050 between a triangle and a diamond: the mid-point of the two possible centres (247/261 °C), ±7 K; z = 0.116 hidden (edge method) |
| `fig6b_profile_begin_tsw=300s_y=5400ppm_w=37000ppm.csv` | Fig. 6b, light grey diamonds (beginning of the half-cycle), 5400 ppm, 37000 ppm H₂O, 300 s | z 0–0.4 m, T 0–600 °C | 4 | the diamond at z = 0.2 is hidden behind the square; not used |
| `fig6b_profile_middle_tsw=300s_y=5400ppm_w=37000ppm.csv` | Fig. 6b, dark grey squares (middle) | as above | 5 | z = 0.200 and 0.284 partly hidden by the triangles (edge method) |
| `fig6b_profile_end_tsw=300s_y=5400ppm_w=37000ppm.csv` | Fig. 6b, black triangles (end) | as above | 5 | |
| `fig7a_stability_dry.csv` | Fig. 7a: each experiment, filled (stable) or open (unstable) diamond, no water | t_sw 0–700 s, y 0–7500 ppm | 14 | three columns: switching time [s], feed [ppm], stable (1/0). Feeds are rounded to 100 ppm: the digitised levels are 1784, 2690, 3595, 4474, 5379 ppm (the 1800–5400 ppm design, scale off by 0.6–0.9 %) and one point at 3776 ppm (→ 3800) at 300 s. Fig. 4a gives 3600 ppm for the 300 s run that the map places at 3800 ppm |

Fig. 6a (an extinguishing run, not at a pseudo-steady state) and the paper's
model lines in Figs. 5–7 are not digitised. Fig. 7b did not render in the manuscript
(a blank panel).
