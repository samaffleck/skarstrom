# Data: Nguyen et al. (2023)

Measured column pressure over one cycle at cyclic steady state (CSS) from the
Supporting Information of Nguyen, Shimizu, Rajendran, *CO₂/N₂ separation by
vacuum swing adsorption using a metal-organic framework, CALF-20:
multi-objective optimization and experimental validation*, Chemical
Engineering Journal 452 (2023) 139550,
doi:[10.1016/j.cej.2022.139550](https://doi.org/10.1016/j.cej.2022.139550).
The paper test `Nguyen2023Test.*` compares the decks `Nguyen2023_Exp_*` with
these files. Each deck also carries its own file as bound experimental data
(`observable`: pressure at the top end, last logged cycle, y in bar).

## Files

| File | Figure | Experiment | Cycle | Time axis | Points |
|---|---|---|---|---|---|
| `Exp_I/pressure_FigS1c.csv` | SI Fig. S1 (c) | I | four-step | 0–300 s | 64 |
| `Exp_II/pressure_FigS2c.csv` | SI Fig. S2 (c) | II | four-step | 0–300 s | 82 |
| `Exp_III/pressure_FigS3c.csv` | SI Fig. S3 (c) | III | four-step | 0–300 s | 72 |
| `Exp_IV/pressure_FigS4c.csv` | SI Fig. S4 (c) | IV | four-step | 0–280 s | 64 |
| `Exp_V/pressure_FigS5c.csv` | SI Fig. S5 (c) | V | four-step | 0–280 s | 64 |
| `Exp_VI/pressure_FigS6c.csv` | SI Fig. S6 (c) | VI | four-step with LPP | 0–300 s | 75 |
| `Exp_VII/pressure_FigS7c.csv` | SI Fig. S7 (c) | VII (VII.a) | four-step with LPP | 0–350 s | 59 |
| `Exp_VIII/pressure_FigS8c.csv` | SI Fig. S8 (c) | VIII | four-step with LPP | 0–300 s | 76 |
| `Exp_IX/pressure_FigS9c.csv` | SI Fig. S9 (c) | IX | four-step with LPP | 0–300 s | 65 |

- Columns: `Time [s]` from the start of the cycle (the first step of the
  figure: adsorption for I–V, "LPP donor" for VI–IX) and `Pressure [bar]`.
- The SI has no figure for Exp. X.
- Only the measured markers (open circles) are digitised. The paper's model
  (solid line) is not digitised.

## Method (`digitise_figures.py`)

The SI PDF holds each figure as one JPEG (about 1430 × 1400 px). The script
reads the JPEG of page *n* + 1 for Fig. S*n*.

1. **Axes.** The frame of panel (c) and its tick marks were located in each
   JPEG (the long dark rows and columns of the frame, the short dark marks
   outside it). The top frame line is 1.0 bar and the bottom frame line is
   0.0 bar. The left frame line is 0 s. The right frame line is 300 s, 280 s
   (S4, S5) or 350 s (S7). The tick labels were read from the image.
2. **Markers.** Normalised cross-correlation with a ring template (radius 6.6,
   7.2 and 7.8 px), threshold 0.28, one peak in each 9 × 9 px window.
3. **Rejections.**
    - Peaks inside the boxes of the rotated step labels ("Adsorption",
      "Blowdown", ...). A box is a column of thick strokes taller than 70 px.
    - Peaks without dark arcs on the left and the right of the centre (dashed
      step lines and ticks).
    - Peaks that are not part of a chain of at least 5 markers within 24 px
      (single letters).
4. **Units.** Pixel to time and pressure by linear interpolation between the
   frame lines.

Limits:

- Where markers overlap (the end of blowdown, the evacuation plateau), the
  template finds only some of them. The files are a sample of the markers, not
  all of them.
- A few points lie on the paper's model line near a marker, not on the marker
  (where the line passes through a ring). Their error is less than about
  0.05 bar.
- The pixel resolution is about 0.003 bar and 0.5 s. The marker position
  uncertainty (about ±2 px) is about ±0.007 bar and ±1.2 s.
- The figures do not give the thermocouple positions or the step times in
  numbers. The temperature panels (a, b) and the flow and composition panels
  (d–f) are not digitised.

## Provenance

- Source: the SI file `mmc1.pdf` of doi:10.1016/j.cej.2022.139550, from the
  publisher's open supplementary-material host. Do not commit the PDF or the
  JPEGs.
- Digitised on 2026-12-18 with `digitise_figures.py` (numpy, scipy, Pillow,
  pypdf). A rerun on the same PDF gives these files byte for byte.
