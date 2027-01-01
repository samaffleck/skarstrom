### Added — radial annulus bed shape
- `radial_annulus` is a new bed shape for radial-flow beds: the gas crosses a ring of
  packing between `bed.inner_radius` and the outer radius, over `bed.height` [m].
  The layer lengths are radial depths, and the outer radius is the inner radius plus
  their sum. `bed.flow_direction` (`inward`, the default, or `outward`) is the direction
  from the bottom end to the top end. The balances, the adsorbent mass and the KPIs use
  the area of each cell face and the volume of each cell. The wall is the outer shell:
  one temperature, coupled to the outermost cell. The wall design and the vessel cost
  are those of the shell. The deck checks refuse a structured layer, a bed-to-wall
  correlation in the outermost layer and a fixed wall end temperature. Python:
  `sim.bed.set_shape("radial_annulus", inner_radius=..., height=..., flow_direction=...)`.
  C++: `adsim::RadialAnnulusBed`.
- The results give the radius of each position of a radial annulus bed. Python:
  `profile(...).radius`, `sim.radii`, `sim.face_radii`. C++: `AxialProfile::radius`,
  `Simulation::Radii`, `Simulation::FaceRadii`. The deck view gives `outer_radius` in
  `bed.derived`.

### Changed — deck file format version 8
- Every save writes deck file format version 8 (schema `docs/schema/deck-v8.json`). It
  adds the bed shape kind `radial_annulus`. Decks of versions 1 to 7 load as before. The
  example decks are version 8 files. Skarstrom 0.29 and earlier cannot load a deck that
  this version saves.
- C++: `adsim::GetArea(shape, bed_length)` and `adsim::GetHydraulicDiameter(shape,
  bed_length)` take the length of the packed bed. `Bed::GetArea` and
  `Bed::GetHydraulicDiameter` do not change.
