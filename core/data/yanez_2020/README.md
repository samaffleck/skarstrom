# Digitised data: Yáñez et al. (2020)

Breakthrough curves on zeolite 5A read from the figures of M. Yáñez, PhD thesis,
Universidad de Cantabria (2019), Chapter 4: the open-access source of M. Yáñez,
F. Relvas, A. Ortiz, D. Gorri, A. Mendes, I. Ortiz, *PSA purification of waste
hydrogen from ammonia plants to fuel cell grade*, Sep. Purif. Technol. 240 (2020)
116334, doi:[10.1016/j.seppur.2019.116334](https://doi.org/10.1016/j.seppur.2019.116334).
The thesis has the licence CC BY-NC-SA. The validation cases are in
`core/test/papers/yanez_2020/`.

**These are figure points read from the thesis, not data files.** If the authors
publish or send the measurements, they replace these files (protocol step 4 in
`core/test/papers/README.md`). The numbers that the thesis prints (Tables 4.10 and
4.12) are in `core/test/papers/yanez_2020/reference_values.csv`, not here.

| Folder | Content | Figure |
|---|---|---|
| `fig4_15/` | one gas in He: H₂ 20 %, Ar 2 %, N₂ 25 %, CH₄ 15 %; 0.5 LN/min, 1 bar, 40 °C | Fig. 4.15 |
| `fig4_16/` | the mixture He/H₂/N₂/Ar/CH₄ 38/20/25/2/15, the same conditions | Fig. 4.16 |
| `fig4_13_4p5bar/` | one gas in He, 2.75 LN/min, 4.5 bar, 40 °C | Fig. 4.13 |

- `y_<gas>_measured.csv`, `y_<gas>_model.csv`: outlet mole fraction. The model is the
  author's Aspen Adsorption simulation. Fig. 4.13 has no model curve.
- `T_<bottom|top>_<gas>_measured.csv`, `..._model.csv`: temperature [°C] of the two
  thermocouples, 2.5 cm from the ends of the bed.

## Method

- The figures are vector graphics. The paths were read from the page and calibrated
  on the axis ticks, so no point was read by eye. The error of the reading is much
  smaller than the width of a line.
- The curves were sampled at fixed times: 5 s for the mole fractions (2 s for H₂ at
  4.5 bar) and 10 s for the temperatures. A file stops at the last point of its curve.
- The two model curves of the bottom temperature in Fig. 4.15 have the same style. It
  is not certain which one is N₂ and which one is CH₄, so they are not in the data.
