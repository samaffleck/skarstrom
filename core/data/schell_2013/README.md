# Digitised data: Schell et al. (2013)

Curves read from the figures of J. Schell, N. Casas, D. Marx, M. Mazzotti,
*Precombustion CO2 Capture by Pressure Swing Adsorption (PSA): Comparison of
Laboratory PSA Experiments and Simulations*, Ind. Eng. Chem. Res. 52 (2013)
8311–8322, doi:[10.1021/ie3026532](https://doi.org/10.1021/ie3026532).
CO₂/H₂ (50/50) PSA on AP3-60 activated carbon, two 1.2 m columns.
The ETH Research Collection gives the paper as "In Copyright – Non-Commercial Use
Permitted".
The validation cases are in `core/test/papers/schell_2013/`.

**These are figure points read from the paper, not data files.** The paper and
its supporting information have no tabulated transients. If the authors publish
or send the measurements, they replace these files (protocol step 4 in
`core/test/papers/README.md`). The numbers that the paper prints (Table 2) are in
`core/test/papers/schell_2013/reference_values.csv`, not here.

| Folder | Content | Figure | Measured or model |
|---|---|---|---|
| `fig6_30bar/` | bed temperature at 5 heights, 30 bar, t_ads 35 s | Fig. 6a | measured (symbols) |
| `fig6_20bar/` | the same, 20 bar, t_ads 40 s | Fig. 6b | measured (symbols) |
| `fig6_10bar/` | the same, 10 bar, t_ads 40 s | Fig. 6c | measured (symbols) |
| `fig7/p_peq_experiment.csv` | pressure at the end of the equalisation | Fig. 7 | measured (asterisks) |
| `fig7/p_peq_model.csv` | the same | Fig. 7 | the paper's simulation (circles) |
| `fig9_model/` | purity and recovery against t_ads at 20 bar | Fig. 9 | the paper's simulation (lines) |

## Fig. 6

- `T_zNNNcm.csv`: thermocouple at NNN cm from the bottom (10, 35, 60, 85 and
  110 cm; "Experimental Setup"). Columns: time [s], temperature [°C].
- Time is the axis of the figure: one cycle at cyclic steady state that starts at
  the idle step before the pressurisation (at 10 bar this idle step has no length).
- Method: the symbols were detected in the rendered page by colour and shape, and
  the positions were calibrated on the axis ticks. An overlay of the detected
  points on the figure was checked by eye for the three panels: each point is on a
  symbol. Symbols that overlap or are below a line are missing, so the points are
  not evenly spaced.
- The axis stops at 0 °C, and symbols are clipped there. 34 points on that
  edge were removed, because their value is not known (≤ 0 °C). All of them are at
  10 cm: 17 at 20 bar and 17 at 30 bar. The RMSE at that position thus does not
  include the coldest part of the cycle.

## Fig. 7

The figure is a bitmap. At 20 and 30 bar, the centre of each symbol was read from
the pixels. At 10 bar, the two symbols touch each other and the grid; their centres
were read by eye from the pixel map. Estimated uncertainty: 0.05 bar (0.1 bar at
10 bar).

## Fig. 9

The figure is a 1200 dpi bitmap. The four lines were traced and read at
t_ads = 20, 30, …, 100 s (also at 110 s for one line). Check: the CO₂ purity and recovery that follow from the
H₂ values by a mass balance (the feed is 50/50) agree with the traced CO₂ lines to
0.3 percentage points.
