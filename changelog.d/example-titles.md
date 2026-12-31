### Changed — the example decks have titles that tell what they are
- The title of each example deck gives the separation, the process and the
  source, for example *CO2 capture 4-step VSA (Perez, 2019)* (before:
  *Config A*). The adsorbent or the case is in the title only where it tells two
  decks apart. The file names, and thus `skarstrom.examples.<name>` and the names
  on the command line, do not change.

### Added — the application of each example deck
- `skarstrom.example_manifest()` and `ExampleDeckManifest` give an `application`
  for each example deck (*CO2 capture*, *Breakthrough*, *Oxygen from air*, ...).
  A front end can group the decks by it.

### Added — `variant_of` in the example manifest
- `skarstrom.example_manifest()` and `ExampleDeckManifest` give a `variant_of`
  for each example deck: the name of the deck that it repeats with other
  operating conditions, or `""`. 35 decks are variants, for example
  `Ward2022_Q50ccm` of `Ward2022_Q100ccm`. A front end can thus list only the
  distinct examples. All decks stay available by name.
