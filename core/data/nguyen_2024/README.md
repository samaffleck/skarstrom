# Data: Nguyen et al. (2025)

Measured column pressure over one cycle at cyclic steady state (CSS) for the
dry cases A0 and B0 of Nguyen, Shimizu, Rajendran, *Experimental demonstration
of humid post-combustion CO₂ capture by vacuum swing adsorption using
CALF-20*, Adsorption 31 (2025) 45,
doi:[10.1007/s10450-025-00600-z](https://doi.org/10.1007/s10450-025-00600-z).
The data come from the Supporting Information (SI, open access on the
publisher's supplementary-material host). The paper test `Nguyen2024Test.*`
compares the decks `Nguyen2024_A0` and `Nguyen2024_B0` with these files. Each
deck also carries its own file as bound experimental data (`observable`:
pressure at the top end, last logged cycle, y in bar).

## Files

| File | Figure | Case | Time axis | Points |
|---|---|---|---|---|
| `Case_A0/pressure_FigA2b.csv` | SI Fig. A.2 (b), P1 | A0 (Case study 1, 0 % RH) | 0–518 s (one cycle) | 285 |
| `Case_B0/pressure_FigA7b.csv` | SI Fig. A.7 (b), P1 | B0 (Case study 2, 0 % RH) | 0–504 s (one cycle) | 303 |
| `snapshot/Case_A0_FigA2b.csv` | SI Fig. A.2 (b), P1 | A0 | 32 013–33 185 s (whole panel) | 1373 |
| `snapshot/Case_B0_FigA7b.csv` | SI Fig. A.7 (b), P1 | B0 | 40 022–41 976 s (whole panel) | 1636 |

- Columns: `Time [s]` and `Pressure [bar]` (converted from psi, 1 psi =
  6894.757 Pa).
- The `Case_*` files hold the last complete cycle of the panel. The cycle
  starts where the column pressure starts to fall from its hold level (near
  15 psi) into the LPP donor dip, the first step of the deck (`Feed 1`). The
  time is from that start.
- The `snapshot/` files hold the whole panel, with the run time of the
  figure. They show the cycle-to-cycle spread: the A0 panel has cycles of
  560.7 and 518.3 s, the B0 panel cycles of 509.2, 523.9 and 504.3 s. The
  paper test does not load them.
- The panels show two traces, P1 (black) and P2 (grey), with the same shape
  and timing. The SI does not say where P1 and P2 are measured (the main text
  was not read). Only P1 is digitised.
- The humid cases (SI Figs. A.3–A.6, A.8–A.11) are not digitised: the engine
  does not reproduce the humid cases yet.

## Method (`digitise_figures.py`)

The SI PDF holds each figure as one JPEG (about 1430 × 1400–1560 px, 220 dpi).
The script reads the JPEG of page 5 (Fig. A.2) and page 10 (Fig. A.7).

1. **Axes.** The left and right frame lines of panel (b) are the long dark
   columns. The P1 axis ticks are the short dark marks outside the frame
   (0, 4, 8, 12, 16 psi; 16 px per psi in Fig. A.2, 12 px per psi in
   Fig. A.7). The bottom time ticks give 32.0 and 33.2 × 10³ s (Fig. A.2) and
   40.0 and 42.0 × 10³ s (Fig. A.7).
2. **Trace.** In each pixel column inside the P1 axes (14 px kept clear of each
   frame line), the pixels darker than grey level 110 are the line. A short run
   gives one sample at its centre. A run longer than 4 px (a fast pressure
   change) gives its two ends, ordered from the previous sample.
3. **Cycle.** The start of each LPP donor dip is the last sample at or above
   14.3 psi before the pressure falls below 13.0 psi. The last complete cycle
   is written, thinned to about one sample per 2 s on the plateaus (every
   sample of a fast change is kept).

Limits:

- The line is about 3 px thick. The pixel resolution is about 0.06 psi
  (0.004 bar) and 1.0 s (Fig. A.2) or 0.08 psi (0.006 bar) and 1.6 s
  (Fig. A.7).
- In Fig. A.7 the donor peak reaches the top of the axes (16 psi). Its maximum
  can be clipped by the plot.

## Step times read from the figures

The paper ends blowdown, evacuation and pressurisation on pressure triggers.
The SI prints no step times. These times are read from the `Case_*` files
with the rules below. They are used only by the attribution runs (5) and (6)
of `../../test/papers/nguyen_2024/README.md`. The decks keep the step times
of the Nguyen 2023 Exp. VII deck until the main text gives the schedule.

| Interval | Rule | A0 [s] | B0 [s] |
|---|---|---|---|
| LPP donor (`Feed 1`) | cycle start to the step down to the feed plateau after the donor peak | 15.0 | 71.8 |
| Feed (`Feed 1` + `Feed 2`) | cycle start to the end of the feed plateau (fall below 0.85 bar) | 180.0 | 153.0 |
| Blowdown | end of the feed plateau to P_I (Table 1) | 24.8 | 75.1 |
| Evacuation | P_I to the pressure minimum | 58.8 | 13.0 |
| Pressurisation | pressure minimum to P_H = 0.96 bar | 17.0 | 63.7 |
| Idle (column closed) | P_H to the end of the cycle | 237.0 | 199.1 |
| Cycle | | 517.6 | 503.9 |

Levels read from the same files: feed plateau 0.965 bar (A0) and 0.945 bar
(B0), against P_H = 0.96 bar; donor minimum 0.847 and 0.827 bar; pressure
minimum 0.037 bar in both (P_L = 0.032 and 0.031 bar); hold level 1.021 and
1.052 bar.

The feed interval of the figure (180.0 and 153.0 s) agrees with t_ads of
Table 1 (180 and 157 s) within 4 s. The attribution runs use t_ads of
Table 1 for the feed and add the difference to the idle step.

## Not digitised

- Publisher correction doi:[10.1007/s10450-025-00628-1](https://doi.org/10.1007/s10450-025-00628-1)
  (free to read): Fig. 3 (temperatures at 1, 8 and 19 cm) and Fig. 4 (CO₂
  mole fraction in the adsorption, blowdown and evacuation steps). In both,
  the 0 % RH trace of Case study 1 is mostly hidden under the humid traces,
  and the temperature panels show only the first 20 cycles and the end of the
  humid runs. Fig. 4 (b) gives at the end of the dry B0 run about 0.016 (ADS),
  0.06 (BD) and 0.955 (Evac). The Evac value is above B0's Table 1 purity
  (92.4 %), so Fig. 4 is not the product purity of Eq. 2. Its definition is in
  the main text. It is not compared.

## Provenance

- Source: the SI file `10450_2025_600_MOESM1_ESM.pdf` of
  doi:10.1007/s10450-025-00600-z. Do not commit the PDF or the JPEGs.
- Digitised on 2026-12-19 with `digitise_figures.py` (numpy, Pillow, pypdf). A
  rerun on the same PDF gives these files byte for byte.
