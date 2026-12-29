# Digitised data: Ferreira et al. (2015)

One pressure history read from D. Ferreira, *High-purity oxygen production by VPSA*,
PhD thesis, Universidade do Porto (2016), Chapter IV: the open-access source of
D. Ferreira, P. Bárcia, R. D. Whitley, A. Mendes, *Single-Stage Vacuum Pressure Swing
Adsorption for Producing High-Purity Oxygen from Air*, Ind. Eng. Chem. Res. 54 (2015)
9591–9604, doi:[10.1021/acs.iecr.5b02151](https://doi.org/10.1021/acs.iecr.5b02151).
The repository of the university gives the thesis as open access and names no reuse
licence. The validation cases are in `core/test/papers/ferreira_2015/`.

**These are figure points read from the thesis, not data files.** If the authors
publish or send the measurements, they replace these files (protocol step 4 in
`core/test/papers/README.md`). The numbers that the thesis prints are in
`core/test/papers/ferreira_2015/reference_values.csv`, not here.

| File | Content | Figure |
|---|---|---|
| `fig4_4/P_column1_measured.csv` | measured pressure of column 1, run 31 | Fig. 4.4, red diamonds |
| `fig4_4/P_storage_measured.csv` | measured pressure of the storage column, run 31 | Fig. 4.4, black circles |

- Columns: time [s] on the axis of the figure, pressure [bar]. The figure shows 1.5
  cycles at cyclic steady state. Column 1 starts its equalisation at 13 s.
- Method: the figure is a bitmap (1040 × 589 pixels). A template of the open symbol
  was matched to the pixels of its colour at each sample time (one symbol each
  0.625 s), and the position was calibrated on the axis ticks. Estimated uncertainty:
  0.01 bar and 0.05 s.
- The dashed lines of the figure give a half cycle of 16 s. The nominal half cycle of
  run 31 is 16.2 s (4 + 1.2 + 5 + 6 s). The test stretches the time by 16.2/16.
