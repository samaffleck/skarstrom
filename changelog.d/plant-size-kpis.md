### Added — plant size from a column run

- Eight KPIs scale the simulated bed to a plant: `plant_trains` (a real number, for optimisation), `plant_trains_installed`, `plant_vessel_diameter`, `plant_vessels`, `plant_bed_volume`, `plant_adsorbent_mass`, `plant_inert_mass` and `plant_footprint`. They assume the velocity and the bed length of the simulated column.
- The inputs are `kpi.plant.feed_flow`, `kpi.plant.max_diameter`, `kpi.plant.min_length_to_diameter` and `kpi.plant.beds_per_train` (Python: `sim.kpi_settings.plant`). All are optional. Without them, the results, the KPI lists and the deck file do not change.
