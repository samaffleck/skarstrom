### Changed — the example decks with condensed water run `weno_scaled`
- `Illustrative_Humid_DAC_TVSA_Holdup`, `Illustrative_Humid_DAC_TVSA_Wall_Film`
  and the script that builds them now use the default advection scheme. They
  were on `weno` because of #576, which is fixed. The CSS cycles stay the same
  (17 and 12). The CO2 purity moves from 5.476 to 5.472 % (hold-up) and from
  13.8855 to 13.8857 % (wall film), and the CO2 recovery from 91.054 to
  91.048 % and from 76.969 to 76.974 %. The largest local hold-up moves from 35
  to 41 mol/m3 of bed. It is sensitive to the grid: on 80 cells it is 77 mol/m3
  with `weno` and 76 mol/m3 with `weno_scaled`.
