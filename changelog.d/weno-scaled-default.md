### Changed — `weno_scaled` is the default advection scheme
- The default of `settings.advection_scheme` is `weno_scaled` (it was `weno`),
  in C++ (`IDASettings::advection_scheme_`), in Python and in every new deck.
  Results move. In the grid study of `docs/numerics.md` both schemes converge
  to the same KPIs; `weno_scaled` has the smaller recovery error on 19 of 20
  decks and takes 14 % fewer steps per cycle on average. The largest KPI change
  on the decks' own grids is 1×10⁻³ (relative) with 20 cells or more and 2×10⁻³
  with 10 cells. Set `settings.advection_scheme` to `weno` to get the earlier
  results. A deck that stores a scheme keeps it.
- The bundled example decks, and the example scripts that build them, run
  `weno_scaled`, except `Illustrative_Humid_DAC_TVSA_Holdup` and
  `Illustrative_Humid_DAC_TVSA_Wall_Film`. With condensed water (hold-up or
  wall film), `weno_scaled` can fail to reach cyclic steady state, so these two
  decks stay on `weno` (#576). Select `weno` for such decks.
- Deck file format version 3: the layout of version 2 with the new default. A
  version 2 file that leaves `settings.advection_scheme` out loads as `weno`,
  as before, with a note in the load report. Earlier engines refuse a version 3
  file. Version 3 also covers the gas conductivity keys of this release
  (`fluid.thermal_conductivity_mode`, `fluid.thermal_conductivity`). The schema
  is `docs/schema/deck-v3.json`; `deck-v2.json` stays for version 2 files. In
  C++, `kDeckFormatSchemaUrl` replaces
  `kDeckFormatV2SchemaUrl`.
