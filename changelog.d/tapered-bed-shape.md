### Added — tapered bed shape
- `tapered` is a new bed shape: a circular cone with `bed.bottom_diameter` and
  `bed.top_diameter` [m]. The diameter is linear from the bottom end to the top
  end of the packed bed. The balances, the wall, the adsorbent mass and the KPIs
  use the area of each cell face and the volume of each cell. A tapered bed holds
  packed layers only. The vessel cost uses the lateral area of the cone and a
  head of each end's diameter. Python: `sim.bed.set_shape("tapered", bottom_diameter=...,
  top_diameter=...)`. C++: `adsim::TaperedBed`.
- The deck view gives the volume and the adsorbent mass of the packed bed
  (`bed.derived`: `bed_volume`, `adsorbent_mass`) for every shape. C++:
  `Bed::GetPackedVolume`, `Bed::GetLength`.

### Changed — deck file format version 6
- Every save writes deck file format version 6 (schema
  `docs/schema/deck-v6.json`). It adds the bed shape kind `tapered`. Decks of
  versions 1 to 5 load as before. The example decks are version 6 files.
  Skarstrom 0.29 and earlier cannot load a deck that this version saves.
