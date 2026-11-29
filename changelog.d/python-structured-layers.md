### Added — Python: monolith and laminate layers
- `Layer.set_kind("packed" | "monolith" | "laminate", channel_shape=, **geometry)`, `Layer.set_channel_shape("square" | "circular")` and the `kind=` and `channel_shape=` arguments of `Simulation.add_layer` set what a layer is packed with. They wrap the engine's `SetLayerKind` and `SetChannelShape`.
- `Layer` declares the structured-geometry fields with their units: `channel_shape`, `cell_density`, `wall_thickness`, `sheet_thickness`, `gap`, `washcoat_thickness` and `entrance_effects`.
- `build_kinds()` lists the `layer` and `channel_shape` kinds, and `describe()` gives each layer's `kind` and `channel_shape`.
- `to_script` writes a structured layer: a packed `add_layer(...)` with the packed-bed values that the layer keeps, then `set_kind(...)` with the geometry. Structured decks round-trip.
- Example deck `Fernandez2015_RFR_Dry`: the bench reverse-flow reactor of Fernández et al. (2015) at Fig. 4b, with three monolith layers.
