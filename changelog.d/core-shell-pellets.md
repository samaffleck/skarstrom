### Added — core-shell pellets
- A packed layer of spheres can have pellets with an inert, non-porous core:
  `layer[L].core_radius_ratio` (core radius / pellet radius, 0 = no core),
  `core_density` and `core_heat_capacity`. The adsorbent is the shell. The
  macropore and surface terms of the rate coefficient use the factor of the
  shell in place of 15, the film term the shell volume, and the density, heat
  capacity and particle void fraction are those of the whole pellet. Loadings
  stay per kg of shell; `productivity_mass` is per kg of whole pellet. Decks
  without a core run and save exactly as before; an engine before 0.32 refuses
  a deck with a core. See *Core-shell pellets* in `docs/kinetic-models.md`.
- C++: `MixedAdsorbentLayer::GetAdsorbentBulkDensity` and
  `DomainVectors::adsorbent_bulk_density` are the adsorbent mass per bed volume.
  `GetBulkDensity` and `bulk_density` include the cores. `CalculateComponentAccumulation_Mass`
  (`adsim/solver/kpis.h`) uses the new one. The two are equal without a core.
