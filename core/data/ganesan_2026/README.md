# Digitised data: Ganesan & Grande (2026)

Pressure and temperature histories read from Fig. 2 of S. Ganesan, C.A. Grande,
*Impact of pressure equalization direction on product purity in Pressure Swing
Adsorption (PSA) process*, Adsorption 32 (2026) 36,
doi:[10.1007/s10450-026-00702-2](https://doi.org/10.1007/s10450-026-00702-2)
(open access, CC BY-NC-ND). The validation case is in
`core/test/papers/ganesan_2026/`.

**These are figure points read from the paper, not data files.** The paper and its
supplementary information print no pressure or temperature history. If the authors
publish or send the measurements, they replace these files (protocol step 4 in
`core/test/papers/README.md`).

| File | Content | Figure | Points |
|---|---|---|---|
| `fig2a_pressure_exp.csv` | measured bed pressure [bar] over one cycle, top-to-top equalisation | Fig. 2a | 129 |
| `fig2a_pressure_model.csv` | the same, simulation of the authors | Fig. 2a | 175 |
| `fig2b_temperature_x015_exp.csv` | measured temperature [K] at x/L = 0.15 | Fig. 2b | 74 |
| `fig2b_temperature_x040_exp.csv` | the same at x/L = 0.40 | Fig. 2b | 60 |
| `fig2b_temperature_x0625_exp.csv` | the same at x/L = 0.625 | Fig. 2b | 107 |

The time is in seconds from the start of the adsorption step.

## Method

- The figure is a bitmap in the PDF (2056 × 883 pixels, 300 dpi). A script selected the
  pixels of each colour and took the centre of each column of pixels. No point was read
  by eye.
- The axes were calibrated on the grid lines. Fig. 2a: 0 and 3.5 bar at the pixel rows
  624 and 113, 0 and 560 s at the columns 133.5 and 964. Fig. 2b: 290 and 306 K at the
  rows 620 and 96, 0 and 560 s at the columns 1160.5 and 1971.
- Read uncertainty: 0.02 bar, 0.2 K and 1 s.
- Where one curve covers another, the hidden part has no points. Thus the temperature
  at x/L = 0.40 has gaps, for example at its minimum.
- The points were drawn on the figure again to examine them.

## Evacuation curve

The test imposes the measured pressure of the evacuation step (280 to 400 s). A fit of
`fig2a_pressure_exp.csv` with t from the start of the step gives

P = 0.1595 + (P₀ − 0.1595) exp(−0.288 t) [bar, s]

with an RMS error of 0.0095 bar. P₀ is the pressure at the end of D2.
