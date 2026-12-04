### Added — steps that end on a pressure: the end cell, a run-health warning
- A step's end condition can watch the pressure of the packed cell at its bed end instead of the face: `step[ID].end_condition.point` = `face` (the default) or `end_cell`; Python `Step.end_on_pressure(..., point="end_cell")`, written by `to_script`. Decks with a face condition, or none, save and load unchanged.
- Run-health warning `END_PRESSURE_NOT_REACHED`: a step that ends on a pressure ran to its maximum time without reaching its end pressure. Switch `settings.warn_end_pressure_not_reached` (on by default).

### Changed — checks for steps that end on a pressure
- A cycle in `fraction` step-time mode refuses a step with an end condition at its checks (the step times would no longer be shares of the cycle time).
- The deck edit refuses to connect an endpoint of a step that ends on a pressure (`ConnectEndpoints`), as the checks already refused such a deck.
