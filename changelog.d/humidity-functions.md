### Added — humidity conversions for water in a gas
- `adsim/objects/humidity.h` and the Python module `skarstrom.humidity` convert
  between the mole fraction of water and the relative humidity, dew point, frost
  point, ppmv and g of water per kg of dry gas. The frost point uses the IAPWS
  sublimation equation (doi:10.1063/1.3657937). The condensation models and all
  results are unchanged. See `docs/humidity.md`.
