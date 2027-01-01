### Added — product dew point and water content (ppmv)
- KPIs for the gas at the product endpoints of a deck with water:
  `product_water_ppmv`, and the dew point of the mixed product
  (`product_dew_point`), its time average (`dew_point_mean`) and its maximum
  (`dew_point_max`), each at the line pressure and at 1 atm (`_atm`). Below
  0.01 °C the value is the frost point.
- Stream variables `water_ppmv`, `dew_point` and `dew_point_atm`, and the step
  summary fields `max_product_dew_point` and `max_product_water_ppmv` of
  `sim.operating_limits()`.
- Optimiser limits `dew_point` [K] and `water_ppmv` on the wettest product gas.
- A note in the run log when a deck with water condensation (liquid hold-up or
  wall film) reaches a gas temperature below 0 °C: those models use the curve of
  liquid water. See `docs/performance-metrics.md`. Existing results are
  unchanged.
