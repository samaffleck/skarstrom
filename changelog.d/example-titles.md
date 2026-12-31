### Changed — the example decks have titles that tell what they are
- The title of each example deck gives the process, the adsorbent, the case and
  the source, for example *CO2 capture 4-step VSA, 13X, config. A (Perez, 2019)*
  (before: *Config A*). The file names, and thus `skarstrom.examples.<name>` and
  the names on the command line, do not change.

### Added — the application of each example deck
- `skarstrom.example_manifest()` and `ExampleDeckManifest` give an `application`
  for each example deck (*CO2 capture*, *Breakthrough*, *Oxygen from air*, ...).
  A front end can group the decks by it.
