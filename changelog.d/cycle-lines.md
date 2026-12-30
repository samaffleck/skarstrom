### Added — lines: named sources and sinks of a cycle
- A cycle can hold **lines**: named sources and sinks with one pressure,
  temperature and composition (`line[N].pressure`, `line[N].temperature`,
  `line[N].y[<component>]`). An endpoint that refers to a line takes its
  temperature and composition from it, a valve its outside pressure, and a pump
  its suction pressure (inlet) or discharge pressure (outlet). A ramp keeps its
  shape and ends at the value of the line. A pressure boundary keeps its own
  pressure. The registry then lists these values at the line only.
- The results of a deck do not change with lines. A deck without lines has the
  same behaviour as before.
- C++: `adsim::Line`, `Cycle::lines_` and, in `adsim/objects/deck_edit.h`,
  `AddLine`, `RemoveLine`, `RenameLine`, `SetEndpointLine`, `PruneLines` and
  `MakeLinesFromDeck` (it groups the equal endpoints of a deck). Builder:
  `build::AddLine`, `build::SetLine`.
- Python: `sim.add_line`, `sim.lines`, `endpoint.set_line`, `endpoint.line`, and
  `sim.edit.make_lines`, `rename_line`, `remove_line`, `set_endpoint_line` and
  `prune_lines`.
- A pressure boundary can have a name, for views and messages only
  (`SetPressureBoundaryName`, `sim.edit.set_pressure_boundary_name`).
- Deck view: `lines`, the `line` of each stream and pressure end, and the `name`
  of a pressure end.

### Changed — deck file format version 4
- Every save writes deck file format version 4 (schema
  `docs/schema/deck-v4.json`). It adds optional keys only: `cycle.lines`, the
  `line` of an endpoint and the `name` of a pressure boundary. Decks of
  versions 1 to 3 load as before. Skarstrom 0.28 and earlier cannot load a deck
  that this version saves.
