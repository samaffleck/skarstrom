### Added — heater on a buffer-tank inlet
- `endpoint[ID].buffer_tank.heater` (off by default) heats or cools the gas that
  an inlet draws from a buffer tank to the inlet's own temperature, or to its
  ramp. It works for set-flow, valve, pump and pressure inlets, upstream of a
  compressor. Python: `inlet.buffer_tank.heater` and
  `inlet.set_buffer_tank(source, heater=True)`.
- The duty of the heater: the stream variable `heater_duty` [W], and its heat in
  the `thermal_energy` (heating) and `cooling_duty` (cooling) KPIs and their
  values per step. C++: `InletHeaterDuty`, `EndpointIntegrals::heater_heat_in` and
  `heater_heat_out`, `StepHeatDuty::inlet_heater_heat_in` and
  `inlet_heater_heat_out`.
- The documentation now states which temperature applies to a buffer-tank inlet.
  With the heater off, the tank's temperature applies and the inlet's own is
  the first-cycle assumption only, as before (#581).

### Changed — deck file format version 6
- Every save writes deck file format version 6 (schema
  `docs/schema/deck-v6.json`). Skarstrom 0.28 wrote version 3. Version 6 adds
  optional keys: `cycle.lines`, the `line` of an endpoint, the `name` of a
  pressure boundary and the `heater` of an inlet's `buffer_tank`. It does not
  have the capacity-factor modes `none` and `fixed`.
- Decks of earlier versions load as before, but a deck with one of these two
  modes gives different results (see the entry on the removal of the modes).
  Skarstrom 0.28 and earlier cannot load a deck that this version saves.
- Versions 4 and 5 were only in development versions.
