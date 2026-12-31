### Changed — the example decks name their sources and sinks
- All 74 example decks are deck file format version 5 files. Before, 71 of them
  were version 1 files. Version 1 still loads.
- Every example deck has named sources and sinks (`cycle.lines`), for example
  *Feed*, *Vent*, *CO2 product* and *O2 product*. The results of the decks do not
  change.
- A script that loads an example deck and sets the temperature, the composition
  or the valve pressure of a stream must set them on its source or sink:
  `sim.lines["Feed"].temperature`, not `sim.steps["Feed"].bottom.temperature`.
  The old form raises an error that names the new place.
