### Added
- `step.set_heating_medium(temperature, heat_transfer_coefficient=, exchanger_area_per_volume=, exchanger_heat_transfer_coefficient=, enabled=True)` in the Python builder, and the `deck_builder` op `SetHeatingMedium`. The medium temperature can be a ramp (`sk.linear`, `sk.exponential`, `sk.log_linear`, `sk.double_exponential`) as well as a constant.
- `sk.to_script(sim)` writes a step's heating medium, including a temperature ramp, so the generated script rebuilds the deck.
