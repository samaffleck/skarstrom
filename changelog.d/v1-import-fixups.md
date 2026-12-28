### Fixed — a version 1 deck and its version 2 save load to the same deck
- The import of a version 1 deck now ends with the same fix-ups as the load of a version 2 deck. Thus the first save of an imported deck reads back to its own bytes. Before, the reload could add `fluid.adsorbed_heat_capacity` (zeros), change the order of `cycle.connections`, or write a user variable's number in another form. Results do not change.
- `DeckLoadReport::notes` now also lists the values that the import of a version 1 deck added or removed (`ApplyDeckFixUps`).
