# Changelog

All notable changes to Skarstrom are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/). The single source of the version is
`ADSIM_PROJECT_VERSION` (plus `ADSIM_VERSION_SUFFIX` for pre-releases) in the
root `CMakeLists.txt`.

## [Unreleased]

## [0.31.0] — 2027-01-02

### Added — a heatless air dryer example
- The example deck `Illustrative_Heatless_Dryer`: a twin-tower pressure swing
  (Skarstrom cycle) dryer for compressed air at 7 bar and 35 °C on the library
  activated alumina, with a dry-product purge at 1 bar. It is illustrative, not
  a validation. `examples/illustrative_heatless_dryer.py` builds it.
- The docs page *Heatless Air Dryer*: the cycle, the source of each value, and
  the product dew point and delivered air against the purge ratio.

### Added — water isotherm for desiccants and an activated alumina
- `toth_ad` is a new isotherm kind: the Toth isotherm with the multilayer factor of
  Aranovich and Donohue, for water on a desiccant with capillary condensation (Santos
  et al. 2026, doi:10.1021/acs.iecr.6c00750). Parameters: `q_m`, `T_0`, `b2_0`, `Q2`,
  `f0`, `alpha`, `b3_0`, `Q3`, `n`. It works with IAST, and `fit_isotherm` fits it.
- The library entry `activated_alumina_santos2026` (material `activated-alumina`):
  water and hydrogen on activated alumina beads, 20-40 C, from the same paper. Below
  approximately 1 % relative humidity the water loading is an extrapolation. The entry
  has no rate constants, and the paper gives no heat capacity.

### Added — product dew point and water content (ppmv)
- KPIs for the gas at the product endpoints of a deck with water:
  `product_water_ppmv`, and the dew point of the mixed product
  (`product_dew_point`), its time average (`dew_point_mean`) and its maximum
  (`dew_point_max`), each at the line pressure and at 1 atm (`_atm`). Below
  0.01 °C the value is the frost point.
- Stream variables `water_ppmv`, `dew_point` and `dew_point_atm`, and the step
  summary fields `max_product_dew_point` and `max_product_water_ppmv` of
  `sim.operating_limits()`.
- Optimiser limits `dew_point` [K] and `water_ppmv` on the wettest product gas.
- A note in the run log when a deck with water condensation (liquid hold-up or
  wall film) reaches a gas temperature below 0 °C: those models use the curve of
  liquid water. See `docs/performance-metrics.md`. Existing results are
  unchanged.

### Added — humidity conversions for water in a gas
- `adsim/objects/humidity.h` and the Python module `skarstrom.humidity` convert
  between the mole fraction of water and the relative humidity, dew point, frost
  point, ppmv and g of water per kg of dry gas. The frost point uses the IAPWS
  sublimation equation (doi:10.1063/1.3657937). The condensation models and all
  results are unchanged. See `docs/humidity.md`.

### Added — multi-site Langmuir isotherm
- `multi_site_langmuir_p` and the competitive `extended_multi_site_langmuir_p` are new
  isotherm kinds (Nitta et al. 1984, doi:10.1252/jcej.17.45): one molecule occupies `a`
  sites. Parameters: `q_max`, `K0`, `dH`, `a`. With `a` = 1 they are the single-site and
  extended single-site Langmuir. Both work with IAST (pure limit); `fit_isotherm` fits
  the pure kind.
- A deck whose components on the competitive kind have different `a` `q_max` (not
  thermodynamically consistent) runs, with a warning.

### Deprecated — the external heat transfer kind `holman`
- `holman` is a legacy kind. `build_kinds()` and
  `build::ExternalHeatTransferKinds()` do not list it, and its entry in
  `model_kinds()` has `legacy` set to true. Use `churchill_bernstein` for air
  that crosses the column.
- The default constants, Nu = 0.027 Re^0.8 Pr^(1/3), are the form for turbulent
  flow in a pipe, not for a cylinder in cross-flow. They give a heat loss that is
  too low for a small column.
- Decks that use `holman` load, run and give the same results.
  `layer.set_external_heat_transfer("holman", ...)` continues to accept the kind,
  for example for a power law with your own constants.

### Added — library entry for the carbon molecular sieve MSC CT-350
- The library entry `cms_ct350_marcinek2021`: Shirasagi MSC CT-350 (O2 and N2,
  20-60 C, 0-20 bar) from Marcinek et al. (2021), Adsorption 27, 1149. It has
  the temperature-dependent Sips fits (`sips_2`) with IAST, the 135 tabulated
  isotherm points, isosteric heats derived from those points, and the printed
  heat capacity, conductivity, voidage and particle size. The fit is good only
  above approximately 0.9 bar of a pure gas. The entry has no rate constants.

### Changed — the recommended carbon molecular sieve library entry
- `cms_ct350_marcinek2021` is now the recommended entry of the material
  `carbon-molecular-sieve`. Thus `sim.add_library_adsorbent("carbon-molecular-sieve")`
  adds MSC CT-350 (O2 and N2), not CMS-3KT. For CMS-3KT (CH4, O2 and N2 at
  308 K), use the key `cms_3kt_zhang2021`. The label of that entry is now
  "Carbon molecular sieve (CMS-3KT, CH4/O2/N2 at 308 K)".

## [0.30.0] — 2027-01-01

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

### Added — validation against a measured four-bed biogas PSA (Ganesan & Grande 2026)
- CH₄/CO₂ 60/40 on the carbon molecular sieve KP-407, a kinetic separation, in which only the direction of the two pressure equalisations changes (`core/test/papers/ganesan_2026/`). The engine predicts the change of the CH₄ purity with the direction to 0.14 percentage points. The purity itself is 4.5 to 4.7 points too low with the parameters that the paper prints; the README has the attribution.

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

### Changed — deck file format version 7
- Every save writes deck file format version 7 (schema
  `docs/schema/deck-v7.json`). It adds the bed shape kind `tapered`. Decks of
  versions 1 to 6 load as before. The example decks are version 7 files.
  Skarstrom 0.29 and earlier cannot load a deck that this version saves.

### Fixed — Ferreira 2015 run 25 fails on Windows
- The bound of the O₂ purity of run 25 against the author's model
  (`Ferreira2015Vpsa.LabUnit/Run25`) is now 0.05 points (it was 0.04). The
  converged error is 0.0404 points. Round-off alone moves the error between 0.035
  and 0.044 points, because the Anderson acceleration amplifies it and the run
  stops at a different cycle. The paper README has the measured spread. No result
  changes.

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

### Removed — the capacity-factor modes `none` (K = 1) and `fixed`
- `capacity_factor_mode` has the values `slope` and `secant`. The modes `none`
  and `fixed`, and the parameter `capacity_factor`, are gone (C++:
  `CapacityFactorMode::NONE` and `FIXED`). K = 1 says that a particle holds only
  the gas of its own volume. This is not true for an adsorbent, and it makes the
  film and macropore terms too fast by the factor K. One number is correct for a
  linear isotherm only, and there `slope` gives it.
- The default is `slope`, K = ε_p + ρ_p ∂q\*/∂c. This includes the presets
  `macropore`, `macropore_knudsen` and `haynes`, which had `none`: a script that
  uses them gives different results.
- **An existing deck with `none` or `fixed` gives different results.** It loads
  with `slope`. `DeckLoadReport::warnings` names the coefficients, and each run
  logs the warning at its start.
- For a published rate without a capacity factor, write the lumped coefficient
  `k` as an expression of T and P. The deck `Ferreira2015_O2_VPSA_run31` now does
  this for Eq. 4.5 of the thesis.
- The numbers of the modes in C++ and in `set` by number are now 0 (`slope`) and
  1 (`secant`). The names do not change.
- The library entries Zeolite 13X (Perez 2019), CALF-20 (Nguyen 2022 and 2023)
  and Activated Carbon (Ward 2022) had K = 1 and now have `slope`. The example
  decks `Illustrative_TSA_13X` and `Illustrative_Diluted_Bed` change with them.
  The other example decks keep the form of their paper.

### Changed — deck file format version 6
- Every save writes deck file format version 6 (schema
  `docs/schema/deck-v6.json`). It is version 5 without the capacity-factor modes
  `none` and `fixed`. Skarstrom 0.29 and earlier cannot load a deck that this
  version saves.
- Decks of earlier versions load. A deck with one of the two modes gives
  different results (see above).
- All 74 example decks are deck file format version 6 files.

### Changed — the example decks with condensed water run `weno_scaled`
- `Illustrative_Humid_DAC_TVSA_Holdup`, `Illustrative_Humid_DAC_TVSA_Wall_Film`
  and the script that builds them now use the default advection scheme. They
  were on `weno` because of #576, which is fixed. The CSS cycles stay the same
  (17 and 12). The CO2 purity moves from 5.476 to 5.472 % (hold-up) and from
  13.8855 to 13.8857 % (wall film), and the CO2 recovery from 91.054 to
  91.048 % and from 76.969 to 76.974 %. The largest local hold-up moves from 35
  to 41 mol/m3 of bed. It is sensitive to the grid: on 80 cells it is 77 mol/m3
  with `weno` and 76 mol/m3 with `weno_scaled`.

### Changed — the capacity factor includes the gas in the macropores
- The `slope` and `secant` capacity factors of the film and macropore terms are
  now K = ε_p + ρ_p ∂q\*/∂c and K = ε_p + ρ_p q\*/c, from the balance of the
  particle at local equilibrium. Before, they were max(ρ_p ∂q\*/∂c, 1) and
  max(ρ_p q\*/c, 1); the limit of 1 had no physical basis. This includes the
  `macropore_capacity` preset. The modes `none` and `fixed` do not change.
- The results of the example decks change very little. CO₂ purity changes by at
  most 0.01 percentage points, recovery by at most 0.05 points and energy by at
  most 0.1 % (Haghpanah 2013, Perez 2019, Ward & Pini 2022). The outlet mole
  fractions of the Nguyen 2022 breakthrough decks change by at most 0.0003.
- The Nguyen 2023 and 2024 decks now use the secant capacity factor, as in Nguyen
  2023 (SI Table S2). They had K = 1, which was a transcription error.
- The per-component balance of the CSS test now skips a component when the cycle
  supplies less than 1e-9 of the moles fed (before, 1e-12). With an
  isotherm-based capacity factor, a component that is in the deck but is not fed
  gets numerical noise of up to 4e-11 of the feed, and its balance error of
  order 1 went into `balance_error`.
- With the film term on and the macropore term off, these modes list
  `macropore_void_fraction` as a parameter, and the deck check needs it in (0, 1].

## [0.29.0] — 2026-12-31

### Changed — the example decks name their sources and sinks
- All 74 example decks are deck file format version 5 files. Before, 71 of them
  were version 1 files. Version 1 still loads.
- Every example deck has named sources and sinks (`cycle.lines`), for example
  *Feed*, *Vent*, *CO2 product* and *O2 product*. The results of the decks do not
  change.
- A script that loads an example deck and sets the temperature, the composition
  or the valve pressure of a stream must set them on its source or sink:
  `sim.lines["Feed"].temperature`, not `sim.steps["Feed"].bottom.temperature`.
  The old form raises an error that names the new place.

### Fixed — Taylor–Aris dispersion in square channels
- A monolith with square channels now uses the Taylor–Aris coefficient of a square duct, κ = 119.382 in `D_ax = D_m + u_ch² D_h² / (κ D_m)`. Before, it used the coefficient of a circular tube, 192, which made the velocity term 38 % too small. The docs said that the difference was a few per cent. The constant is Aris's theory on the laminar profile of the square duct. `StructuredTransfer.TaylorArisCoefficientIsTaylorsAndArissResult` calculates it independently.
- Results change only for a deck with a monolith layer that has `square` channels (the default shape) and `taylor_aris` dispersion. Circular channels (192) and laminates (840) do not change.
- In the paper replications that use square channels (Fernández 2015, Ferru 2026), the compared results change by 0.06 % or less.

### Added — heater on a buffer-tank inlet
- `endpoint[ID].buffer_tank.heater` (off by default) heats or cools the gas that
  an inlet draws from a buffer tank to the inlet's own temperature, or to its
  ramp. It works for set-flow, valve, pump and pressure inlets, upstream of a
  compressor. Python: `inlet.buffer_tank.heater` and
  `inlet.set_buffer_tank(source, heater=True)`.
- The duty of the heater: the stream variable `heater_duty` [W], and its heat in
  the `thermal_energy` (heating) and `cooling_duty` (cooling) KPIs and their
  values per step. C++: `InletHeaterDuty`, `EndpointIntegrals::heater_heat_in` and
  `heater_heat_out`, `StepHeatDuty::inlet_heater_heat_in` and
  `inlet_heater_heat_out`.
- The documentation now states which temperature applies to a buffer-tank inlet.
  With the heater off, the tank's temperature applies and the inlet's own is
  the first-cycle assumption only, as before (#581).

### Changed — deck file format version 5
- Every save writes deck file format version 5 (schema
  `docs/schema/deck-v5.json`). Skarstrom 0.28 wrote version 3. Version 5 adds
  optional keys only: `cycle.lines`, the `line` of an endpoint, the `name` of a
  pressure boundary and the `heater` of an inlet's `buffer_tank`.
- Decks of earlier versions load as before. Skarstrom 0.28 and earlier cannot
  load a deck that this version saves.
- Version 4 was only in development versions, without the `heater`.

### Fixed — decks with condensed water can fail to reach CSS
- The end-of-cycle state test read the integrator noise of a dry bed or wall as
  a change of the liquid hold-up or the wall liquid film. A deck with condensed
  water could thus fail to reach CSS, or stop many cycles late, with
  `weno_scaled` or Upwind although its KPIs were constant. For these two fields
  only the change above the absolute tolerance of the solver (1e-6 mol/m3 or
  mol/m2) now counts. The CSS tolerances are unchanged, and the bundled decks
  keep their CSS cycle and KPIs (#576).

### Fixed — repeated runs of a deck with CSS acceleration can differ
- The CSS acceleration (Aitken, Anderson, Newton-Krylov) added the loadings of
  the components in the order of their memory addresses. With three or more
  loadings, two runs of the same binary could thus differ in the last printed
  digits. The loadings are now added in a fixed order, and repeated runs are
  bit-identical. Decks without CSS acceleration, or with fewer than three
  loadings, are not affected (#584).

### Added — a Newton method for cyclic steady state with the full cycle Jacobian
- `settings.acceleration_method = "newton"` (value 4, in the deck file, the CLI
  and Python) solves for the cyclic steady state with the whole Jacobian of the
  cycle. Four slow VSA decks without connected streams reach the same cyclic
  steady state 3 to 11 times faster than with Anderson. Decks with connected
  streams, and decks that need few cycles, gain little (0.5 to 2 times). The default stays `none`.
- `CycleJacobian` (`adsim/solver/cycle_jacobian.h`, internal, C++ only) computes
  that Jacobian along one cycle, from the solver's own coloured matrices. It
  works across the step switches of a PSA cycle, and through connected streams
  and buffer tanks. A deck with a step that ends on a pressure uses finite
  differences instead.
- `docs/cyclic-steady-state.md`, "Newton with the whole cycle Jacobian": the
  method, the timings and the limits.
- `bench_css_sweep` takes the acceleration method as a variant (`acc=N`).

### Added — the deck view shows which end of a connected set-flow pair sets the flow
- The `connection` of a stream in the deck view has the field `flow_role`. When the two ends of the connection are set-flow streams, it is `"sets"` on the stream that uses its own flow in each cycle and `"replays"` on the stream that replays it. It is `null` when one end is a valve stream, a pump stream or a pressure boundary. The view and the solver use one rule (`FlowRoleInConnection`), which the view evaluates with the directions of the boundaries. Thus the field is correct immediately after a load or an edit. No result changes.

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

## [0.28.0] — 2026-12-30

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

### Fixed — duty of a heating jacket on a square or rectangular column
- The logged heating-medium duty (`thermal_energy`, `cooling_duty`, `StepHeatDuty::medium_heat_in` and `medium_heat_out`) took the outer wall area $\pi d_o \Delta z$ for every bed shape. It now takes the outer area of the wall balance, $4 d_o V/d_i^2$, so the duty closes the energy balance for a `square` and a `rectangle` bed also. The old duty of the jacket was too low by a factor $\pi/4$ for a square column. Results for a `cylinder` do not change. The temperatures and the cycle energy balance were correct (#580).

### Changed — the balances hold the area of each cell face
- C++: the finite-volume balances, the masses, the KPI inventories and the grid remap can take a cross-section that varies along the bed (`DomainVectors::face_area`, `Bed::GetLayerMeanArea`). No bed shape of a deck has one, and the results of all decks are the same bit for bit. The only way to set one is the verification hook `Bed::area_profile_`.

### Fixed — a warm start keeps the old flow of a connected set-flow pair
- A connection can join two set-flow streams, for example a light-reflux draw and a light-reflux inlet. A change of the flow of such a pair now takes effect in a run that starts from an earlier cycle state. This applies to `sim.run(initial_state=...)`, `set_initial_state`, `run_cycle`, the warm-started optimiser and studies, and Newton–Krylov acceleration. Before, each stream replayed the log of the other, so no cycle after the first read the flow of the deck. A warm start kept the old flow, reached CSS and gave the old KPIs with no warning.

### Changed — the outlet sets the flow of a connected set-flow pair
- The outlet of such a pair uses its own flow in each cycle, and the inlet replays it (`BoundaryStream::SetsConnectedFlow`, and `docs/connecting-beds.md`, "Two set-flow streams"). Before, the step that ran first in the first cycle set the flow. Two kinds of deck give different results:
    - decks with the inlet step before the outlet step and different flows on the two streams. The flow of the outlet now applies.
    - decks with a velocity or a volumetric flow on the pair. The flow now follows the gas at the bed end in each cycle. Before, the moles of the first cycle stayed.
- The replay options `max_pressure` and `non_negative` on the inlet no longer reduce the draw of the outlet in the next cycles. The gas that the inlet does not take is lost from the pair, as the documentation says.
- Connections with a valve stream, a pump stream or a pressure boundary on one end do not change. No result of a bundled example deck changes.

### Changed — digitised reference values and isotherm points are allowed
- A paper's `reference_values.csv` can hold a value read off a figure when the paper prints no number for it. The value is digitised with a tool calibrated on the axis ticks (never by eye), its `source` names the figure and ends `(digitised)`, and its `note` gives the tool, the axis calibration and the read uncertainty. The paper-test fixture fails a digitised value without a figure or a note. A printed number still replaces a digitised one.
- Adsorbent-library isotherms can store points digitised from a figure of measured data when the source gives no table: `source_points` of kind `digitised`, with the data quality `measured_digitised` (ranked between `measured_tabulated` and `measured_fit`). The `ref` must name the figure and the `note` must say that the points are digitised. `scripts/docs/gen_adsorbent_library.py`, the resolved-library schema and the `AdsorbentLibrary` tests accept the new kind and quality.

### Added — Henrotin 2024 VPSA pilot validation and the MIL-160(Al) pellet adsorbent
- The library entry `mil_160_al_henrotin2024`: MIL-160(Al) pellets (MOF Technologies) from Henrotin et al. (2024), Carbon Capture Sci. Technol. 12, 100224. It has the single-site Langmuir fits of CO2 and N2 (SI Table S1) with IAST, the pellet density and the heats of adsorption. It is now the recommended MIL-160(Al) entry. The Ferré 2026 entry becomes the variant "CO2/CH4 to 8 bar, refit".
- The paper case `core/test/papers/henrotin_2024/` (`Henrotin2024Test`) checks the IAST numbers of Table 3, the two breakthroughs of Section 3.1 and five pilot runs of the 3-bed 6-step dual-reflux VPSA (Table 4: zeolite 13X experiments 3 and 23, MIL-160(Al) experiments 3, 27 and 36) against the measured purity and recovery. It also compares the CO2 isotherm of zeolite 13X (Fig. 4), the breakthrough curves (Fig. 5) and one cycle of experiments 23 and 27 (Figs. S4, S5: the column pressure and two thermocouples), digitised into `core/data/henrotin_2024/` with the script that digitises them.
- The decks carry fitted values for what the source does not give. The CO2 isotherm of zeolite 13X is a refit to the paper's own measurements (Figs. 4 and 5), not the fit that the paper prints: the printed fit loses too much loading above 40 °C. The gas-to-wall coefficient, the axial heat dispersion and the heat capacity are fitted to the breakthroughs. The effective vacuum pump speed (a Pump stream with a pressure setpoint), a dead volume at each end and the CO2 rate coefficients are fitted to the purity and recovery of 16 pilot runs, and checked on the other 54 runs of SI Tables S2 and S3 (`python examples/henrotin_2024.py --doe 13X`, `--doe MIL160`): RMSE 4.1 points in purity, 5.4 in recovery. The MIL-160(Al) breakthrough and cycle decks have different CO2 rate coefficients: one value does not describe both.
- Four example decks: `Henrotin2024_13X_Breakthrough`, `Henrotin2024_MIL160_Breakthrough`, `Henrotin2024_13X_Exp23` and `Henrotin2024_MIL160_Exp27`, built by `examples/henrotin_2024.py`. The MIL-160(Al) decks use the library entry.

### Changed — the recommended MIL-160(Al) library entry
- The material id `mil-160-al` now resolves to `mil_160_al_henrotin2024` (CO2/N2, measured on a commercial pellet), not to `mil_160_al_ferre2026` (CO2/CH4, a refit of another group's data). Code that adds MIL-160(Al) for CO2/CH4 by the material id must now name the key `mil_160_al_ferre2026`. The label of the Ferré entry is now "MIL-160(Al) (CO2/CH4 to 8 bar, refit)".

### Added — pressure setpoint on a pump stream
- A Pump stream can hold the bed-end pressure at a setpoint, as a PID control
  valve in front of a pilot-plant vacuum pump does. Turn it on with
  `endpoint[N].use_setpoint`. The setpoint is a pressure profile (`pressure`
  or `pressure_<kind>_<field>`, as on a valve stream). The pump's flow (power,
  speed and ultimate pressure) is scaled by a smooth proportional valve over
  `endpoint[N].proportional_band` (default 1 % of the setpoint, at least
  100 Pa), so a pump that cannot keep up runs at its full flow and the bed
  stays above the setpoint. The logged power is scaled with the flow.
  Builder: `build::SetPumpSetpoint(data, endpoint, profile)` (`"none"` turns
  it off). Python: `sk.PumpStream(..., setpoint=..., proportional_band=...)`.
  The deck format version 2 writes the setpoint as the stream's `pressure`.
  `PumpBoundaryStream` is at class version 4; older decks load with the
  setpoint off.

### Fixed — deck schema: a buffer tank on a valve or pump inlet
- The deck file schema (`docs/schema/deck-v2.json`) allowed `buffer_tank` on a set-flow stream only, so it rejected decks that the engine writes and reads with a valve or pump inlet on a buffer tank. The decks themselves were correct.

### Added — validation against a measured O₂ VPSA (Ferreira et al. 2015)
- 99 % oxygen from air in one stage on AgLiLSX: purity and recovery against the experiment and the author's model, the pressure history and breakthrough times (`core/test/papers/ferreira_2015/`). The purity agrees to 0.15 points in 34 runs; the recovery is 0.89 times the measured value.
- Example deck `Ferreira2015_O2_VPSA_run31`: a two-bed O₂ VPSA with vacuum purge, pressure equalisation and product backfill.

### Added — constant gas thermal conductivity
- `fluid.thermal_conductivity_mode` (`polynomial`, `constant`) and `fluid.thermal_conductivity` [W/(m K)]: one mixture conductivity for every cell, as `fluid.viscosity_mode` does for the viscosity. A paper that prints one conductivity for its wall heat-transfer correlation can now be reproduced. The default is unchanged.

### Fixed — title of an example deck in deck file format version 2
- The example deck list (`skarstrom.examples`, the example deck manifest) read the title and description of version 1 files only.

### Added — validation against a measured H₂ PSA (Schell et al. 2013)
- CO₂/H₂ (50/50) on AP3-60 activated carbon at 10, 20 and 30 bar: purity and recovery, bed temperatures and equalisation pressures against the experiment and against the paper's own simulations (`core/test/papers/schell_2013/`).
- Example deck `Schell2013_20bar_40s`: a two-bed H₂ PSA with pressure equalisation (the first example deck in deck file format version 2).

### Added — validation against a measured four-bed H₂ PSA (Yáñez et al. 2020)
- Hydrogen purification from ammonia purge gas (H₂/N₂/CH₄/Ar) on zeolite 5A at 7 to 9 bar: breakthrough curves against the experiment and the author's model, and recovery and purity against the experiment (`core/test/papers/yanez_2020/`). The trends agree; the H₂ recovery is 9 points too low, with a probable cause in the README.
- Example deck `Yanez2020_H2_PSA_8bar`: an H₂ PSA with product purge, pressure equalisation and product backfill.

### Fixed — Glover et al. (2026) citation
- The full citation of arXiv:2606.21523 now gives the authors' initials as on the paper: A. Glover, M. M. Papathanasiou, R. Pini (it said T. Glover, T. Papathanasiou). Fixed in `core/test/papers/papers.json` (and so in the generated `docs/validation.md`), `core/test/papers/haghpanah_2013/README.md` and `examples/haghpanah_2013.py`.

## [0.27.0] — 2026-12-29

### Added — a grid study of `weno_scaled` against WENO
- `scripts/verification/advection_scheme_study.py`: runs the example decks with
  two advection schemes on a sequence of grids and reports the KPI errors at
  cyclic steady state, the observed orders, the cost at equal error and the CPU
  time.
- `docs/numerics.md`, "Grid study: `weno_scaled` against WENO": 21 cyclic decks,
  six breakthrough decks and the paper tests. Both schemes converge to the same
  KPIs. `weno_scaled` has the smaller recovery error on 19 of 20 decks and takes
  14 % fewer steps per cycle on average (up to 40 %). The section recommends it
  as the default. No default changes.

### Added — full runs to CSS with a lower step-growth threshold
- `bench_css_sweep` (`core/bench/`): runs one deck to cyclic steady state with
  one solver variant and writes the counters, the KPIs of each cycle and the end
  state. `css_sweep_report.py` compares the runs of two variants.
- `docs/numerics.md`, "Step-growth threshold: full runs to CSS": thresholds of
  1.2, 1.35 and 1.5 on all example decks and the paper tests. They take 18-24 %
  fewer steps and about 10 % less time. If the default changes, 1.5 is the value
  to use. No default changes.

### Fixed — a version 1 deck and its version 2 save load to the same deck
- The import of a version 1 deck now ends with the same fix-ups as the load of a version 2 deck. Thus the first save of an imported deck reads back to its own bytes. Before, the reload could add `fluid.adsorbed_heat_capacity` (zeros), change the order of `cycle.connections`, or write a user variable's number in another form. Results do not change.
- `DeckLoadReport::notes` now also lists the values that the import of a version 1 deck added or removed (`ApplyDeckFixUps`).

### Added — why the start of a cycle step costs so many integrator steps
- `bench_step_start` (`core/bench/`): records every attempted IDA step after a
  cycle-step switch (size, order, limiting unknown and cell, failures) and
  compares restart and step-growth variants at cyclic steady state against a
  tight-tolerance reference. The library carries no instrumentation.
- `IDASettings::step_growth_threshold_` (C++ only, off by default, not stored in
  a deck): the ratio from which IDA grows its step, in place of SUNDIALS' 2. A
  threshold of 1.2 takes 21-34 % fewer steps per cycle on five example decks.
- `docs/numerics.md`, "The start of a cycle step": the diagnosis, the measured
  remedies and a recommendation. No default changes.

## [0.26.1] — 2026-12-21

### Fixed — a save after a structural edit loads again
- Removing a component (`RemoveComponentFromDeck`, `sim.remove_component`) now also removes its entry from the KPI configuration. Before, the version 2 save wrote `kpi.components.<removed component>` and the load refused the file ("'Nitrogen' is not a component of this deck").
- Moving a step (`MoveStep`, `sim.edit.move_step`) now renumbers the connection pair IDs in order of first appearance, as a load does. Before, a save after the move reloaded to a deck that saved to other bytes (the connections in another order).
- An adsorbent that a cascade puts into a layer (`SeedLayerComposition` after `RemoveAdsorbentFromDeck`, and `AddSolidToLayer`) now gets default physics for each component that it has none for, as on a load. Before, an adsorbent with no isotherms saved with empty maps and reloaded with defaults, so the reloaded deck saved to other bytes.

## [0.26.0] — 2026-12-20

### Changed — every save writes deck file format version 2
- Every save writes deck file format version 2, the registry-keyed format (`docs/deck-file-format.md`): `adsim::SaveDeck` (new; `SaveDeckV2` stays as an alias), `SaveToJson`, `SaveToString`, `Simulation::Save`, `Simulation::ToJson`, `Simulation::SaveText`, and in Python `sim.save()` and `sim.to_json()` (no change of the Python API). An engine before 0.24 cannot read the file.
- Version 1 (the cereal archive) is import only: every load still reads it exactly as before, and the reader stays for at least 12 months. Open and save a version 1 deck to convert it. The bundled example decks and cycle templates stay version 1 files for now.
- A save does not modify the deck, and two saves of one deck give the same bytes: the save counter (`SimulationInfo::sim_version`, `System_Information.Version` in version 1) is removed; a version 1 load reads and drops it.
- A save after a run writes the deck itself, the same bytes as a save before the run. It no longer writes the run's copy of the deck (endpoint cycle summaries, resolved step times, the run's fix-ups); the run's results stay in the `Simulation`.
- `adsim::SaveToJson` now throws `std::runtime_error` when the file cannot be written (it did nothing before).
- Contributors: a new parameter goes to the parameter registry only. The cereal `serialize` functions read version 1 decks and are frozen.

## [0.25.0] — 2026-12-19

### Changed — Nguyen 2025 example decks
- The `Nguyen2024_A0` and `Nguyen2024_B0` decks (Nguyen et al., Adsorption 31 (2025) 45, the dry cases) get the three changes of the Nguyen 2023 decks: a molar feed (the moles of the paper's feed velocity at 0.96 bar and 22 °C), check valves on the raffinate vents, and gas in the bed voids only (`particle_void_fraction` 0). B0's CO₂ recovery excess falls from 11.0 to 7.7 pp; A0's stays at about 10.4 pp. B0 reaches CSS in 189 cycles instead of 326.
- The decks carry the measured column pressure over one CSS cycle (SI Figs. A.2 (b) and A.7 (b), digitised; `core/data/nguyen_2024/`) as bound experimental data, and the paper test compares it. All eight metrics of the two cases are now asserted as regression bounds.

### Changed — Nguyen 2023 example decks
- The `Nguyen2023_Exp_*` decks feed a molar flow (the moles of the paper's feed velocity at 1 bar and 293 K) instead of a velocity, because the rig meters its feed. The vents of the light-product-pressurisation decks (VI–X) have a check valve: without it, the Feed 1 vent back-fed ambient N₂ for more than half of the light product, and the CO₂ recovery was 6–8 pp above the experiments (now 2.9–5.7 pp). The decks hold the gas in the bed voids only (`particle_void_fraction` 0), as the paper's balances do (SI Table S2); the macropore rate keeps its particle voidage. CSS comes in fewer cycles (Exp. X: 422 instead of 1558).
- The decks carry the measured column pressure over the CSS cycle (SI Figs. S1–S9 (c), digitised; `core/data/nguyen_2023/`) as bound experimental data, and the paper test compares it.

### Changed — Nguyen 2022 example decks re-validated
- The six `Nguyen2022_*` decks now follow the paper's solver and its open sources (the first author's thesis, Chapter 2, and the paper's SI): the wall ends are held at ambient (was zero flux), the particle diameter is 1.2 mm, the Sauter diameter of the SI's 1.0 mm × 1–3 mm extrudates (was an assumed 1.5 mm), and the gas viscosity is the paper's constant 1.812 × 10⁻⁵ Pa s. The Fig. 4 thermocouple peaks drop from 3.6–6.8 K to 0.7–3.7 K above the measurement and agree with the paper's model within 1.8 K. The CO₂ fronts move 1.6–3.2 % later.
- The paper test also compares the thermocouple with the paper's model curves, the peak temperatures, and the isotherm with the measured CO₂ loading of each run. Every tolerance is reset from the measured error.

### Added — pore-flux closure of the macropore term
- The generic mass-transfer coefficient (`series_resistance`) has a new leaf `pore_flux_closure` while molecular diffusion is on: `dilute` (the default, the form of earlier versions: 1/D_i = 1/D_K,i + 1/D_m,i) or `stagnant` (the other components have zero net flux: 1/D_i = 1/D_K,i + S_i/D_m,i, with S_i the sum of the other components' mole fractions). The stagnant closure also applies to a constant `molecular_diffusion_coefficient`. S_i has a smooth floor, the new leaf `stagnant_fraction_floor` (default 0.01, listed only with `stagnant`). `slow_` leaves for a dual-rate slow site. The display equation, the kind descriptor and its manifest (`pore_flux_closures`), the Python `Kinetics` attributes and `to_script` have the closure.
- A deck warning when the stagnant closure is on without Knudsen diffusion (D_i grows to D_m,i / floor for a pure component), and a deck error for a floor that is not positive.
- A dusty-gas reference test (`test_pore_flux_closure_dgm.cpp`): a binary steady-slab dusty-gas solve that gives the error of each scalar closure over pore radius, pressure and composition. `docs/kinetic-models.md` ("Pore-flux closure") quotes the error map.

### Changed — deck format
- A version 1 save of a `series_resistance` model writes `Pore_Flux_Closure` and `Stagnant_Fraction_Floor` only when they are not the defaults, so decks that do not use the closure save unchanged (no class-version change); a deck without them loads with `dilute`. A version 2 file has the registry leaves; the JSON Schema has the new keys.

### Fixed — Vysyaraju 2024 validation record
- The Vysyaraju 2024 PSA case (`Vysyaraju2024_PSA_exp1`) is not bistable and no longer depends on the platform. Eight starts and solver settings (He or feed gas at 1 bar, N₂ at P_H, `reltol` 1e-5 and 1e-7, `max_step` 1 s, a coarser log) all reach He purity 99.9536-99.9537 % and recovery 63.139-63.142 %, and the case passes on Linux, macOS and Windows. The earlier platform dependence was the step-restart defect fixed in 0.4.0. The paper README said otherwise; it is corrected.
- The He recovery, about twice the paper's (63.1 % against 31.3 %), is attributed to the deck's ADS feed velocity (0.005 m/s), which has no source in the paper. It is not caused by modelling 3 beds with one bed: at cyclic steady state the equalisation conserves moles. One-factor runs are in the paper README.
- The tolerances of the case are reset from the measured errors (purity 2.4 → 1.98 and 0.084 → 0.074 pp, recovery 36 → 33.1 and 35 → 32.4 pp, DCB loading 0.049 → 0.044 and 0.029 → 0.021, peak temperature 0.56 → 0.25 K). The deck and the results are unchanged.

### Added — surface diffusion in the macropore term
- The generic mass-transfer coefficient (`series_resistance`) has a new switch `surface` under `macropore`: surface diffusion of the adsorbed phase in parallel with the pore diffusion. The macropore term becomes K τ R² / (c (ε_p D + τ K D_s)), i.e. k_macro = (c/R²)(ε_p D/(τ K) + D_s), with c = 15 (sphere), 8 (cylinder) or 3 (slab) and K the capacity factor of the model's mode. D_s = D_s0 exp(−E_s/(R T)) is one effective surface diffusivity, with the new leaves `surface_diffusivity` and `surface_activation_energy` (and `slow_` for a dual-rate slow site). The display equation and the deck view show the parallel form.
- A deck warning when `surface` is on with the capacity-factor mode `none` (the surface term needs K), and a deck error for a negative `surface_diffusivity`.

### Changed — deck format
- `MassTransferResistances` and `MassTransferCoefficientSeriesResistance` are at cereal version 3. Decks from earlier versions load with `surface` off and the default surface leaves, so their results do not change; with `surface` on and D_s0 = 0 the coefficient is the same double as with it off. A version 1 save of a `series_resistance` model writes the new `Surface` switch and the `Surface_Diffusivity` and `Surface_Activation_Energy` values. A version 2 file writes `resistances.surface`, and `surface_diffusivity` and `surface_activation_energy` while the switch is on, and the version 2 reader reads them back; the JSON Schema has the new keys. A version 2 file without `resistances.surface` loads with the switch off. The example decks and adsorbent library files are re-saved with the new keys at their defaults; no value changes.

## [0.24.0] — 2026-12-18

### Added — deck file format version 2: the reader, format detection and the migration chain
- `adsim::LoadDeck(data, text, report)` reads every supported deck format: a version 2 document (or an older version 2+ document, upgraded by the migration chain `adsim::DeckMigrations()`, empty while version 2 is current) or a version 1 cereal archive (`value0` or `simulation` root, read exactly as before). `DeckLoadReport` says which format was read and what the load changed. A failed load leaves the deck unchanged. Every load goes through it (`LoadDeckFlexible`, `LoadFromJson`, `LoadFromString`, `Simulation::Load`/`LoadJson`/`FromJson`), so Python's `skarstrom.Simulation(path | text)` and `from_json` read version 2 too; `LoadFromString` now also accepts the `value0` root.
- The version 2 reader builds the structure with the deck builder, sets every value through the parameter registry at its registry path, evaluates the expressions and applies `ApplyDeckFixUps`. It refuses, with the JSON pointer of the value at fault (`adsim::DeckLoadError::Pointer()`): an unknown key (with a "did you mean" for a near miss), an unknown kind or choice, a reference to an id that does not exist, a value of the wrong type or dimension, and an expression that does not evaluate. A deck of a newer format is refused: "this deck was saved by a newer Skarstrom (format N); this engine reads formats up to M". Text that is not a deck: "not a Skarstrom deck: ...".
- Every save still writes version 1; `adsim::SaveDeckV2` writes version 2 on request.

### Changed — a run keeps its run data in a solver-owned `State` (C++ API)
- New `adsim::State` (`core/include/adsim/solver/state.h`), owned by the run's integrator (`SolverData::State`, `CoupledSolver::GetRunState`). It holds what a run writes that is not part of the deck: the endpoint logs and cycle summaries by endpoint ID (`State::endpoints`), the pressure-ramp start values (`State::step_values`, `RampStart`), the running step's index, the per-cell degradation activities of a warm start (`State::activity`), the IAST warm starts (`State::iast_psi`) and the reaction-solve warm starts (`State::reactions`). `RunState` is now an alias of `State`. Equations reach it through `Equations::Run()` and the equation updates through `RunContext::State()`. New: `Simulation::LastRunState()`.
- The deck objects of the run's model hold no run history any more. Removed: `IBoundaryStream::stream_data_` and `PressureBoundaryCondition::stream_data_`; `Connection::stream_` (now `Connection::partner_`, a link to the partner's endpoint ID, with `PartnerEndpointId()` and `PartnerHistory(const State&)`); `BufferTankSource::summary_` (now `Summary(const State&)`, with the source's `source_endpoint_id_`); the runtime fields of the pressure ramps (`IBoundaryValue::GetValue(time, const RampStart*)` is `const`; `InitialiseStartValue` and `InitialiseStepTime` are removed); the per-cell activities and IAST warm starts of `AdsorptionSource` (`Activity`, `CapacityFactor`, `ScaleByActivity` and `HasActivity` take the run's `State` and the adsorbent ID; `SetCellActivity`, `ClearCellActivity` and `CellActivity` are removed).
- Functions that read or write the logs take the run's `State`: `Step::ClearOutletConditions`, `UpdateCycleSummary`, `ClearCycleSummary`, `LoggedEndpoints`, `IBoundaryCondition::ClearLog`, `BoundaryLog::LogEndOfStep`, `GetAllBoundaryStreams(const Step&, State&)`, `DistributeKpiQuadratures`, the stream-side `InletTemperature` / `InletMoleFraction` / `BackflowComposition`, `IBoundaryStream::GetPower`, `SelectInletTemperature` / `SelectInletMoleFraction`, and `CheckOperatingLimits` (an optional `const State*`).
- `ApplyCycleState(const CycleState&, UserData&, Equations&)` replaces `ApplyCycleStateDAE`, `ApplyCycleStateActivity` and `ApplyCycleStateHistories`. It writes into the run's equations and `State` only, and both solvers call it once, after the run's equations are built. `CaptureCycleState` reads the `State`. The `CycleState` struct, its Python view and the warm-start behaviour are unchanged.
- The deck's `cycle_summary_` fields are now a pass-through of the loaded values; a save after a run writes the run's summaries from the `State`, so `load → run → save` gives the same bytes as before. Results are bit-identical on every example deck.

## [0.23.0] — 2026-12-17

### Changed
- `Simulation.describe()` now reports `"flow"` where it reported `"stream"` for a set-flow stream, matching the deck view and the builder.

### Added — deck file format version 2 (in preparation): the writer and its schema
- `adsim::SaveDeckV2` and `adsim::WriteDeckFileV2` write a deck as a version 2 document: plain JSON keyed on the parameter registry, every value as text exactly as written (numbers in the shortest form that gives the same double), model objects as `{"kind": <tag>, ...}`, references by id, measured data inline. Only active values are written; display units, the save counter, id counters, run results and caches are left out. On the example decks a file is about one seventh of the version 1 size. Saves still write version 1, and reading version 2 comes later.
- `adsim::DeckFileSchema()` emits the format's JSON Schema (draft 4): kind unions from the engine's kind descriptors, keys from the registry. The repository keeps a checked copy in `docs/schema/deck-v2.json`. Python: `skarstrom._core.deck_file_schema()` and `Simulation._sim.deck_file_v2()` (raw bindings until the format is final).
- docs: the new page "Deck File Format".

### Fixed — example decks built on arm64 differ in the last bit
- `skarstrom.ideal_gas_heat_capacity` and the seed of the constant gas heat capacity are now evaluated without floating-point contraction (`Fluid::DeckIdealGasHeatCapacity`), so a builder writes the same deck bits on arm64 (Linux aarch64, macOS) as on x86-64. Before, the inline polynomial was contracted into fused multiply-adds on arm64, and `streb_2021.build('A6')` and `build('A7')` differed from the committed decks in `/Fluid/Gas_Heat_Capacity`. The solver is unchanged.

## [0.22.0] — 2026-12-17

### Fixed — cycle and process documentation
- `docs/cycles.md`, `boundary-conditions.md`, `connecting-beds.md`, `light-product-pressurization.md`, `pressure-equalization.md`, `light-reflux-recycle.md`, `cyclic-steady-state.md`, `tsa-regeneration.md` and `steam-regeneration-validation.md` were checked against the engine and rewritten in Simplified Technical English. Each page now starts with its scope, and most have a source-file table and a symbol table.
- Corrected: the cycle templates in `data/cycles/` have no connections (the LPP and reflux pages said they did); a connected valve ignores its check valve; the engine does not refuse two endpoints of the same step in one connection; the CSS mass-balance test includes the moles that reactions make; the TSA tutorial's results on the current engine (CSS at cycle 24, 10.94 MJ/kg) and the jacket-only rows, which need the exchanger off in both media; the CATSO isotherm, which the engine now has; and many defaults, bounds and parameter paths.

### Fixed — the "using the engine" pages of the documentation
- `docs/python.md`, `docs/solver-settings.md`, `docs/cpp-library.md`: `run(cycles=N)` and `RunOptions::cycles` limit one run and no longer stay in the deck (changed in 0.21). The pages said that they set the number of cycles of the deck. `cpp-library.md` has a new section, "A run does not write the deck", for `adsim::Model`, `Simulation::LastModel()`, `SaveText()` and the `min_cycles` and `reltol` run overrides. The C++ example uses `RunOptions::cycles`, and `find_package` asks for 0.21.
- `docs/solver-settings.md`: the settings table now has the registry entries `settings.trace_tolerance_factor`, `max_iters_per_step`, `valve_bed_pressure`, `acceleration_method` and `max_log_points_per_step`, and the advection scheme `weno_scaled`. `max_num_steps` is the limit of one IDA call (`IDASetMaxNumSteps`), not of the run. The warnings table has `settings.warn_channel_reynolds`. The heading "Running, stopping and monitoring" and the "Solver settings" heading are correct Markdown again.
- `docs/run-health.md`: the Python `RunHealthWarning` has no `reaction` field (only the C++ struct and the message name the reaction; #537). The `REACTION_STIFF` row of the threshold table said that no example deck has a reaction. The page now has a table of the warning fields and a table of symbols.
- `docs/deck-view.md`: the root fields `engine_version`, `fluid`, `initial_conditions`, `condensation` and `reaction_kpi`, the KPI-manifest fields `reaction` and `lifetime` and its families, and the warning-manifest field `code` are now documented.
- `docs/python.md`: the `RunResult` table has `healthy`, `warnings` and `return_code`. The warm-start example gives the cycle counts of the current engine (24, 9 and 16). The printed endpoint lists CO2 before N2, as the engine prints it. The CLI synopsis has `optimise` and `lifetime`, and the `--json` field list is complete. `sk.ValveStream` has `opening_start`, `opening_ramp_time` and `law`. The notebooks list has the five notebooks.
- `docs/getting-started.md`: the Ward 2022 front is at 1277 s, 5 % after the measured front (the Validation page). The test suite has more than 1000 tests. The fast test tier is documented.
- `docs/examples.md`: the table lists `perez_2019_case_study_optimise.py`.
- The eight pages are rewritten in ASD-STE100 Simplified Technical English, and each page starts with a paragraph that tells what it covers and what to read first.

### Added — pressure cap and forward-only replay on connected and buffer-tank inflows
- A connected set-flow stream has two opt-in replay options: `endpoint[N].connection.max_pressure` (Pa, 0 = no cap) and `endpoint[N].connection.non_negative` (forward only). A set-flow inlet fed from a buffer tank has `endpoint[N].buffer_tank.max_pressure`. Python: `sim.connect(a, b, max_pressure=..., non_negative=True)`, `endpoint.set_buffer_tank(source, max_pressure=...)` and `endpoint.connection`.
- With `max_pressure`, the replayed or tank inflow is scaled by a C1 weight of the receiving bed-end face pressure (1 below the cap minus a band, 0 at the cap; the band is 0.1 % of the cap, at least 10 Pa). The face is held at the cap and the inflow drops to what the bed takes there. The gas not delivered stays in the donor's log (connection) or in the tank (buffer tank).
- With `non_negative`, the replay flows only in the stream's own direction: a donor's back-flow is clipped to zero and does not drain the receiving bed.
- Both options give up the mole balance of the pair on request: the donor's run is not changed. The moles the donor gave beyond the cap leave the pair, and the moles it drew back through the connection enter it from outside. See "Limiting a replayed inflow" in the connecting-beds docs.
- The options are saved only when set, so decks without them save byte for byte as before and give the same results. The deck view gives each connected stream a `connection` node (`pair`, `partner_endpoint`, `values`). Valve and pump streams refuse the options.

### Fixed — sorption documentation
- `docs/isotherms.md`, `docs/isotherm-fitting.md`, `docs/kinetic-models.md` and `docs/transport-correlations.md` were checked against the engine and rewritten in Simplified Technical English. Each page now starts with its scope, a source-file table and a symbol table, and gives the kind tags of every model.
- Corrected: the liquid molecular diffusivity (Wilke–Chang, or `fluid.solute_diffusivity`) that the solver uses on a liquid deck; the start values that `set_rate_model` gives each rate preset; the `slow_` leaves of a dual-rate model; the isotherm kinds that the fitter has a default set-up for (`toth_catso` included); condensation, which a deck can now model outside the isotherm; and several version notes and threshold values.

### Fixed — documentation style guide for contributors
- `AGENTS.md` has a "Documentation voice" section. The repository includes the MIT-licensed `asd-ste100` skill in `.claude/skills/asd-ste100/` for writing the docs. The wheel and the sdist do not include it.

### Fixed — study and KPI documentation checked against the engine
- `docs/global-variables.md`: the expression reference lists every muparser function and constant (`rnd`, `_pi`, `_e` and the logical operators were missing). It says that `sim.add_variable` refuses a built-in name, and that the registry checks the dimension of an inline unit. It explains that unit symbols come from the LLNL units library, with the process-engineering overrides (`C`, `F`, `A`, `ccm`, `SCCM`, `SCFM`, `Nm^3`, `ppm`). The table of state-dependent fields now includes the reaction and degradation rate expressions and their per-component names (`p_<C>`, `c_<C>`, `y_<C>`, `q_<C>`, `theta_<C>`, `theta_free`, `a`). Before, it said that only the lumped mass-transfer coefficient read the local state.
- `docs/parameterisation.md`: the suggested bounds `p.bounds` are the registry's typical range for each parameter, widened to include the current value (0.1 to 10 times for a global variable). Before, the page said ±50 %. ParEGO normalises each objective from the ideal point to the nadir of the current front. A call-level variable must be used by an assignment or by an entry of `settings`. The NSGA-II example uses the End-of-cycle state CSS check (the per-component check is deprecated) and states the defaults of `examples/optimise_nsga2.py`. The page names `OptimisationRun` as the one optimisation driver. It adds option tables for `skarstrom optimise`, `skarstrom calibrate`, the problem JSON and `calibrate` (`max_iterations`, `fd_step`).
- `docs/sensitivity.md`: two "New in NEXT" placeholders are removed (the features shipped in 0.9). The page adds tables of the `sa.Study` arguments and the `skarstrom sensitivity` options, and the columns of `Propagation.table()`. It says that the command line has no `--threads` option.
- `docs/performance-metrics.md`: the productivity, production rate, space-time yield and net removal rate divide by the measured cycle time when a step ends on a pressure. The heat duty uses the logged step duration. Feed and recycle endpoints count net moles. The record of `sim.step_end_pressures()` also has `duration` and `triggered`. The TSA tutorial example is 10.87 MJ/kg from the heating medium (the page said 6.07 MJ/kg from a heater). `BoundaryLog::GetStepBalance` is in `adsim/solver/log.h`. `ncrc_cumulative` includes the year-0 emission in its net removal. The NCRC is also undefined when the cost estimate is undefined. Which lifetime KPIs are undefined without product is now stated. `kpis.csv` numbers its cycles from 1.
- The four pages are rewritten in ASD-STE100 Simplified Technical English, with symbol tables and option tables. Version notes for releases older than 0.20 are removed. No heading or anchor changed.

### Fixed — validation and case-study pages
- Verification: the `ctest -R` filter now matches every test suite in `core/test/validation/` (it missed 36 suites), and the file table lists the 16 test files that it did not list. The table gives the real directory of `test_cubic_eos.cpp`, `test_fugacity_basis.cpp` (unit) and `test_real_gas_equivalence.cpp` (integration).
- Arora 2021 tutorial: the purge stream is named "Product purge", so its path is `step[Purge].top[Product purge].molar_flow`. The page also shows `Layer.set_composition` to change the adsorbent.
- Perez 2019 tutorial: the rate model is the `macropore_capacity` preset of the series-resistance coefficient, and the 0.35 is its macropore void fraction (the particle void fraction of the deck is 0). The library link gives the label of the entry. The Python package has no wrapper for `DisconnectPair`.
- CO₂ VSA case study: `variable[p_feed_header]` is in the four-step deck only. The defaults of the optimisation script are given.
- The prose of these pages follows ASD-STE100 Simplified Technical English. No number from a paper or a run changed.

### Fixed — documentation of reactions, sorbent degradation, mixed layers and wall design
- `docs/reactions.md`: the key reactant of the `thiele` and `dusty_gas` modes must be given and must be a reactant (the deck checks refuse an empty key); the pages now list the reaction registry leaves with units, defaults, search ranges and tunable flags, the deck errors and warnings, and the source files. On a liquid deck the Thiele modulus has no Knudsen term.
- `docs/degradation.md`: a positive order for a gas that is not in the deck is a warning (the mechanism is inactive), not an error; lifetime runs exist (the page said a later release would add them); the lifetime result lists the net CO₂ removal KPIs and yearly columns, `cooling_J`, `operating_years`, `emissions`, and the `--log` option of `skarstrom lifetime`.
- `docs/wall-design.md`: the operating-limit warnings table lists all eight limits and their `settings.warn_*` switches; the design inputs have their defaults and ranges; the `WallDesignResult` fields, the cases that give no valid design, the 0.01 K temperature margin and the faces that the fluidisation check skips are documented.
- `docs/mixed-layers.md`: a broken link to the inert isotherm is fixed, and the mixing rules name the functions that implement them.
- The four pages are rewritten in Simplified Technical English for agents, and the "New in" notes of releases two minor versions old are removed.

### Fixed — model equation pages match the engine
- The governing-equation pages (`equations`, `mass-balance`, `momentum-balance`, `energy-balance`, `wall-energy-balance`, `equation-of-state`, `model-conventions`, `numerics`) were checked against the code and rewritten in Simplified Technical English. Corrections include: which of pressure and concentration is a differential unknown for each equation of state; the heat-of-adsorption convention also applies to heats from the isotherm; the `isosteric_rt_sensible` convention; the explicit-root boundary residual applies only to Ergun faces; the wall-film mass-transfer coefficient (about 1.1 h/(ρ c_p), not 0.94); the cylinder hold-up area 4(1-ε)/d_p; the step retry and band-width logic of the integrator; the four advection schemes; and the heating-medium Python call (`set_heating_medium`). The pages now give registry paths, defaults and bounds.

## [0.21.0] — 2026-12-16

### Added — test for the compressor and vacuum pump on a real gas
- Unit test `PumpRealGas`: with a Peng–Robinson EOS, `SuctionCompressibility` equals the cubic's Z at the suction state, and the power and the molar flow of the compressor and the vacuum pump scale with Z1 against the ideal-gas result. Z1 = 1 without a cubic.

### Added — real-gas documentation
- The real-gas pages are complete: a "Matching Another Model" section on the ideal gas and the real gas (and the heat of adsorption on each isotherm basis), the real-gas and fugacity-basis tests in the verification page, the compressor and vacuum-pump power with the suction compressibility in the boundary-conditions page, and a performance note for the cubic equation of state.

### Added — isotherms on the fugacity basis
- New deck parameter `adsorbent[ID].isotherm_pressure_basis[C]`: `partial_pressure` (default) or `fugacity`. On the fugacity basis the isotherm reads `f_i = phi_i y_i P` in place of `p_i = y_i P` (and the concentration kinds `f_i / (R T)`), with `phi_i` from the deck's cubic equation of state at the cell's gas state. IAST works in the basis variable of each component (`f_i = x_i f_i°`, exact in the fugacity). The stored heat of adsorption and the `isotherm` heat mode are on the isotherm's own basis, and the energy balance releases `q_st,f + h_bar_i^R` per mole adsorbed on the fugacity basis (`Z_bar_i q_st,p` on the partial-pressure basis, as before). Python: `ads.isotherm_pressure_basis["CarbonDioxide"] = "fugacity"`. With the ideal gas (`phi = 1`) the two bases give the same results, bit for bit. A deck saves the basis only for its fugacity-basis components, so no existing deck changes. See docs/isotherms.md.
- `skarstrom.fit_isotherm(..., basis="fugacity", equation_of_state=...)` fits an isotherm to the fugacity of the pure component (`phi` at each point's temperature and partial pressure), and `skarstrom.pure_fugacity_coefficient(component, T, P)` gives that `phi`. C++: `isofit::FitOptions::basis`, `isofit::FugacityBasisPoints`, `isofit::PureFugacityCoefficient`.

### Changed — a run integrates a compiled copy of the deck
- C++ API: `adsim::Model` (`adsim/solver/model.h`). `Model::Compile(const UserData&)` copies the deck, evaluates every expression on the copy, runs the checks and, when they pass, the `Initialise` fix-ups and the deck-side caches (layer cells, fluid cache, binary-diffusion table). The deck passed in is not changed. `Simulation::Run` and `Simulation::Start` compile the deck once per run and integrate the copy, so a run no longer writes the deck (`Simulation::Data()`). `Simulation::LastModel()` gives the model of the last run.
- C++ API: `UserData::Clone()`, an exact copy of a deck (a binary cereal round trip; its connections and buffer-tank sources point into the copy), and `ApplyDeckFixUps(UserData&)`, the fix-ups a run makes on the deck before it starts, as one function.
- `Simulation::Save`, `Simulation::ToJson` and the new `Simulation::SaveText()` (the saved bytes, without counting a save) write the run's copy after a run, while the deck is unchanged since that run, so a load, a run and a save give the same file as before.
- `RunOptions::cycles` no longer stays set in the deck after the run. In Python, `sim.run(cycles=N)` no longer leaves the deck at N cycles: a later `to_json()`, `optimise`, sensitivity study or `calibrate` uses the deck's own number of cycles. Set `cycle.number_of_cycles` to get the old effect. New run overrides `RunOptions::min_cycles` and `RunOptions::reltol` (C++: `RunOverrides`, `CoupledSolver::SetOverrides`). A warm start and the Newton-Krylov scratch cycles use these overrides; they no longer write the deck's `css.min_cycles` or `settings.reltol`. `CycleJacobianVector` takes its `reltol` option as an override too (`SolverData::SetRelativeTolerance`).
- C++ API: the CSS accelerator's run data (its histories, the Anderson pairs, the Newton-Krylov records and the cycle map) moved from `AccelerateCyclicSteadyState`, which keeps only the deck's settings, to the new `CSSAccelerator` that the solver owns (`CoupledSolver::Accelerator()`, `CoupledSolverChuncked::Accelerator()`). `AccelerateCyclicSteadyState::Accelerate`, `SetCycleMap`, `ResetRun` and `NewtonRecords` are removed: use `CSSAccelerator`, or `Simulation::NewtonKrylovRecords()` after a run. `Simulation::CSSHistory()` is unchanged.
- No result, default or deck format changes.

### Changed — the solver owns the run's equations
- C++ API: the run's equations (`adsim::Equations`) belong to the solver, not to the deck. `UserData` has no `state` member. `CoupledSolver::GetEquations()` and `CoupledSolverChuncked::GetEquations()` give them, and `RunContext::Eq()` gives them to the residuals. `Simulation::RunEquations()` gives the equations of the last run (read-only; `nullptr` before a run and after `Load`).
- C++ API: `UserData::Initialise(Equations&)` builds the equations into the object you give. The functions that read or wrote `data.state` take the equations: `SolverData` (`Initialise`, `Reinitialise`, `BindRunContext`, `ValidateAndCommitReseed`, `ArmEndCondition`, `Unpack`, `UnpackInterpolated`, `WidenBand`), `CaptureCycleState`, `ApplyCycleStateDAE`, `ApplyCycleStateActivity`, `CycleStateLayoutMismatch`, `EquationLog::Initialise`, `RunHealthMonitor::OnCycle` and `OnShortStep`, `KpiQuadratureLayout::For` and `ForSize`, `EvaluateKpiQuadratureIntegrands`, `ColumnInventory`, `ColumnStoredEnergy`, `RecordStepEnergy` and `CycleMapEvaluator::Begin`. `RemapCycleState` builds the deck's layout in equations of its own.
- No result, default or saved byte changes. The deck format is unchanged.

### Removed — the `UserData` overloads of the degradation layout
- C++ API: `DegradationQuadratureLayout::For(const UserData&)` and `DegradationCellMasses(const UserData&, adsorbent)`. Use `DegradationQuadratureLayout::For(const Simulation&)` and `DegradationCellMasses(const RunLayout&, adsorbent)` after a run, or the `For(adsorbents, domain, n_cells)` builder.

### Fixed — expression values differ in the last bits on macOS arm64
- The expression evaluator (muparser and the engine's expression parameters) now compiles with `-ffp-contract=off` on GCC and Clang. Apple clang fused `a*b + c` into one multiply-add on arm64. So an expression such as the `omega` variable of `Dolat2025_DFM_Cycle` evaluated to different last bits on macOS than on Linux and Windows, and a load and save of that deck did not give the file. Values on Linux x86-64 and Windows do not change. The solver keeps the compiler's default.

### Added — real gas with a cubic equation of state
- New deck parameter `fluid.equation_of_state`: `ideal_gas` (default), `peng_robinson` or `soave_redlich_kwong`, and `fluid.binary_interaction[A][B]` (the `k_ij` of each pair, symmetric, default 0). Python: `sim.fluid.equation_of_state`, `sim.fluid.binary_interaction["CO2", "N2"]`. With a cubic the engine is exact for the real gas: the overall and component balances in conservative form with the concentration as a differential unknown and a pressure-explicit EOS residual, one vapour-root face concentration per face, the energy balances (LTE and LTNE) with `T beta`, the flow work `u (1 - T beta) dP/dz` (Joule–Thomson cooling) and `C c_p = rho Cp0 + C c_p^R`, the heat of adsorption released as `Z_bar_i q_st`, the heat of reaction with `sum nu_i h_bar_i^R`, flows at actual conditions, compressor and vacuum-pump power with `Z_1`, the initial state, the macropore concentrations `c_i = y_i C`, and the KPI inventories and closures (stored gas energy with `h^R`, endpoint enthalpy `h^ig + h_bar^R`). The isotherms, condensation and reaction activities stay on the partial-pressure basis, and the transport correlations stay low-density. See docs/equation-of-state.md.
- The run-health check `SUPERSATURATION` also reports a gas that leaves the vapour branch of the cubic (a metastable vapour, or no vapour root).
- An ideal-gas deck saves no equation-of-state block and runs the same arithmetic as before: no result or saved byte changes.

### Added — the last run's layout without the deck
- C++ API: `Simulation::RunModel()` gives the layout of the last run as an `adsim::RunLayout` (`adsim/solver/run_layout.h`): the number of cells (ghost cells included), the domain vectors, the adsorbents packed in each cell and the void cells. The run's solver keeps it, so it stays the layout of that run when the deck is edited or replaced after the run. It is empty before the first run and after `Load`. Read it after a run instead of `Data().state`.
- C++ API: `DegradationQuadratureLayout::For(const Simulation&)` and `DegradationCellMasses(const RunLayout&, adsorbent)` build the degradation layout and the cell masses from the last run's layout. After a run of an unchanged deck they give the same values as the `UserData` overloads, which stay. `Simulation::Degradation` and the `degradation_rate` series now use them. No result or saved byte changes.

### Added — cubic equation of state (C++ library)
- New `adsim::CubicEOS` (`adsim/equations/equation_of_state.h`): the general cubic equation of state, Peng–Robinson and Soave–Redlich–Kwong in one code path, with binary interaction parameters `k_ij` (default 0). It gives the pressure, `(dP/dT)_v`, `(dP/dv)_T`, `T beta`, the residual enthalpy and heat capacities from `(T, v, y)`, and the vapour-root compressibility factor, concentration, `ln phi_i`, partial molar residual enthalpies and partial molar volumes from `(T, P, y)`, plus mechanical-stability and metastable-vapour checks. The balances, decks and isotherms do not use it yet: no result or saved byte changes.
- `ComponentProperties::acentric`: the acentric factor of each component, from the same pinned CoolProp fluid files (`scripts/gen_component_properties.py`).

### Changed — the integrator owns its run state
- New `adsim::RunState` (`adsim/solver/run_state.h`): the values the integrator writes while it runs and that are not part of the deck. The integrator owns it (`SolverData::State()`), and the equations reach it through the run's `RunContext` (`RunContext::State()`). No result or saved byte changes.
- C++ API: these `UserData` fields move to `RunState`: `step_start_time_` (now `step_start_time`), `residual_time_` (`residual_time`), `residual_error_` and `TakeResidualError()` (`residual_error`, `TakeResidualError()`), `profile_` (`profile`) and `jacobian_` (`jacobian`). `CoupledSolver::GetRunState()` and `CoupledSolverChuncked::GetRunState()` give the run state of a solver after a run.
- C++ API: the wall-clock solver profile is a run option. Set `RunOptions::profile = true` (or `CoupledSolver::SetProfiling(true)`) instead of `UserData::profile_.enabled`, and read the result with `Simulation::LastProfile()` or `CoupledSolver::GetProfile()`.
- C++ API: the manufactured-solution verification hook moves from `UserData::manufactured_sources_` to `ModelOptions::manufactured_sources` (`UserData::model_options_.manufactured_sources`).

### Changed — equation updates take a RunContext
- New `adsim::RunContext` (`adsim/solver/run_context.h`): what the equations of one run read and write while the integrator evaluates them. At present it refers to the run's `UserData` (`Data()`). No result or saved byte changes.
- C++ API: `update_fun`, the equation update functions of `adsim/equations/adsorbent_equations.h` (`UpdatePressure`, `UpdateMoleFraction`, ...), `Equations::UpdateDifferentialEquations`, `UpdateIndependentEquations`, `UpdateDiagnosticEquations`, `UpdateBoundaryConditions` and `ScaleTraceTolerances`, and the `BandedJacobian` evaluation functions take a `RunContext&` instead of a `UserData*`. IDA's user data pointer, and so the `void* user_data` of `UpdateResiduals`, is the run's `RunContext` (`SolverData::BindRunContext`). `JacobianEvaluationView::udata` is replaced by `JacobianEvaluationView::context`. Code that called these functions makes a `RunContext context(data);` and passes `context`.
- Every equation function is registered through one helper, `ADSIM_EQUATION_UPDATE(fn)(args...)`; a field that has no update uses `NoUpdate()`.

### Added — opt-in parallel batches in the optimiser and the sensitivity study
- `SimulationOptimizerSettings::parallel_batches` and `threads` (problem JSON `options.parallel_batches`, `options.threads`; Python `workers=` in `skarstrom.optimisation.optimise` and `pareto`): the candidates that do not depend on each other's results run as one batch on several threads. These are the seed points, MaxLIPO's start (the middle of the box and random points until the search holds max(3, number of variables) evaluations), the seed points and Latin hypercube start of the multi-objective search, and the cold re-runs of its front. Every candidate of a batch warm-starts from the state cache as it was when the batch began, and the batch's final states are cached after it in evaluation order, so any number of threads gives bit-identical results. Off by default: each candidate then warm-starts from every earlier one, as before, and existing results do not change. WebAssembly builds without threads run a batch on the calling thread.
- `GlobalSearch::IndependentPoints` and `GlobalSearch::AskBatch`: the points the MaxLIPO search chooses without using any cost, asked for at once.
- `sensitivity::EvaluateSamples` (Python `sa.Study(..., threads=k)`): a batch of samples on several threads with the same snapshot rule, so the samples are the same for any number of threads. A parameter sweep or grid study can run its grid points through it. The Python study's `workers=` (processes) is unchanged; `workers` and `threads` do not combine.

### Fixed — per-run test switches and a dangling Jacobian pointer
- The dispersion-closure, reaction-increment and Jacobian-observer test switches are no longer process-wide. They are fields of a new `ModelOptions` (`adsim/objects/model_options.h`, `UserData::model_options_`, not saved), and each run reads them from its own deck, so runs on several threads no longer race on them. The free functions `SetDispersionClosureForTesting`, `GetDispersionClosureForTesting`, `SetDispersionDriftCorrectionForTesting` and the static `BandedJacobian::SetReactionIncrementForTesting` and `BandedJacobian::SetEvaluationObserverForTesting` are replaced by the setters of `ModelOptions`. `BandedJacobian::EvaluationView` is now an alias of `JacobianEvaluationView`.
- The unit-category memo of the deck view is per thread, so deck views can be built on several threads at once.
- `UserData::jacobian_` is reset when the integrator that owns the Jacobian is freed, instead of pointing to freed memory.
- Removed the unused `OutletConditions` class.
- A new test pins, for every example deck, the bytes that a load, a one-cycle run and a save give, and which parts of the deck the run writes (`test/fixtures/run_save_baseline/`).

### Fixed — remaining CSS tables
- `docs/cyclic-steady-state.md`: the tables of "What the defaults deliver", "Estimated distance to CSS", "Accelerating the approach to CSS" and the warm-start sections, and the Anderson, Haghpanah 2013 Fig. 5 and Nguyen 2023 X rows of the Newton–Krylov table, are measured again on the shipped grids with End-of-cycle state and the rule that a rising state change does not pass. "What the defaults deliver" now uses the shipped decks (the Perez2019 decks from their N₂-saturated start); the old single-cycle balance rule stops 10 to 180 cycles early with 10 to 1000 times the error. Anderson stops `Nguyen2023_Exp_X` at cycle 94 (the Newton–Krylov table said 190), and the plain-run rows of that table now give the logged cycles as cycle equivalents (54, 167, 913, 96). Warm-started optimisation and screening need 1.7–3.2 times fewer cycles per run.

### Added — every lifetime KPI as an optimisation term
- The optimiser (`OptimizeSimulation`, `OptimizeSimulationFront`, `OptimisationRun`, `skarstrom.optimisation.optimise` / `pareto` / `optimise_problem` and `skarstrom optimise --problem`) now also accepts the lifetime KPIs `productivity_life`, `energy_per_kg_life`, `thermal_per_kg_life`, `product_kg` and `sorbent_used_kg` as objectives and constraints, by their key or as `life:<key>` (new `KPIType` values, appended). The KPI manifest lists them as lifetime KPIs, and `opt.LIFETIME_KPIS` names them. `replacements`, `operating_years`, `cycles` and `mean_capacity_at_replacement` stay out: a count, the horizon, the horizon over the cycle time, and a value with no better direction.
- Each metric of `OptimisationProblemManifest()` now says which way is `better` (`higher`, `lower` or `none`).

### Fixed — Jacobian accuracy and Newton failures (docs)
- `docs/numerics.md`, "The linear solver and the Jacobian": a new subsection records a measurement on seven example decks. A centred difference-quotient Jacobian (truncation error of order h² instead of h) changes the Newton convergence failures by −5.6 % to +2.3 % and does not reduce the wall time. The failures come from the lagged iteration matrix and step-size changes, not from the quotient's error.

### Fixed — CI: Windows compiler cache and macOS jobs without a runner
- CI: the Windows C++ jobs failed at the "Compiler cache" step (exit code 127) on the windows-2022 runner image from 20261207, which has no `unzip`. CI now uses `hendrikmuhs/ccache-action@v1.2.28`, which extracts ccache with `tar.exe`.
- CI: GitHub cancels a job that no hosted runner takes within about 15 minutes; this happened to the macOS arm64 all-tiers jobs on several nights. The new workflow `ci-runner-retry.yml` re-runs only these jobs (never a job that ran and failed), up to two times, and fails with the names of the jobs that still got no runner.

### Fixed — CSS verification tables
- `docs/cyclic-steady-state.md`: the long-reference, start-independence, grid-sequencing and Newton–Krylov tables are measured again on the shipped grids, with End-of-cycle state and the rule that a rising state change does not pass. The plain stops of `Perez2019_A`, `Perez2019_E` and `Ward2024` are now 53, 166 and 159 (47, 163 and 150 before), and all distances from the reference stay far inside the bound (largest c 26, `Perez2019_E`). The page also gives what the slow-tier tests measure at half the cells, and it names the stop rule of `FiveStepProductPurge` correctly (End-of-cycle state, not the per-component balance).
- `docs/validation.md` (Luberti & Wright 2026): isothermal Run 26 now stops at cycle 23, after its plateau at cycles 4-6. The text said it stopped at cycle 7 and that the suite required 40 cycles.

### Added — one optimisation driver, operating limits and the problem JSON
- `OptimisationRun` (`adsim/solver/optimisation_driver.h`): the optimisation of a deck in cooperative chunks (`Start` / `Advance(ms)` / `Stop`, as `Simulation` and the lifetime driver), so a host that must yield runs the same search, warm starts, cold confirmation and result as the blocking calls. `OptimizeSimulation`, `OptimizeSimulationFront`, `skarstrom.optimisation.optimise` / `pareto` and `skarstrom optimise` now run this driver; with the same settings their candidates and results do not change.
- The optimisation problem as JSON: `ParseOptimisationProblem` (variables, objectives, constraints, operating limits and options), `OptimisationEvaluationJson` (one progress row per candidate) and `OptimisationResultJson`; its fields are in `OptimisationProblemManifest()` (Python `skarstrom.optimisation.problem_manifest()`). Python `skarstrom.optimisation.optimise_problem(sim, problem)` and `skarstrom optimise deck.json --problem FILE` run a problem file.
- Operating limits as optimisation constraints: `fluidisation`, `min_pressure`, `pressure_drop` and `healthy_css` (`OptimizationCostFunction::AddLimit`, Python `limits=[opt.limit(...)]`, CLI `--limit KIND=TARGET[:PENALTY]`). The pressure limits count the violation relative to the target. Every evaluation now reports its operating-limit measures, its run-health warnings, whether it is feasible, and the KPIs of every tracked component. A lifetime candidate's measures are those of its lifetime run's first CSS solve (the fresh sorbent), which `LifetimeResult` now records (`first_solve_limits`, `first_solve_health`, `first_solve_css`).
- `StepOperatingSummary::max_pressure_drop_per_metre` (Python `sim.operating_limits().steps[i].max_pressure_drop_per_metre`): the largest bed pressure drop per metre between the end cells of the column over the step's logged times.
- The reaction KPIs (`conversion`, `selectivity`, `reaction_yield`, `space_time_yield`, `peak_temperature`) as optimisation objectives and constraints; a lifetime KPI can also be written `life:<key>`.
- `GlobalSearch` (the MaxLIPO / trust-region search of `GlobalOptimizer` as ask/tell) and `ParetoSearch::Next` (the multi-objective search as ask/tell).

### Added — End-of-cycle state CSS method
- New CSS method **End-of-cycle state** (`css.method` `end_of_cycle_state`, stored as 4). It stops when the end-of-cycle bed state changes by at most `css.state_tolerance` on `css.consecutive_cycles` cycles in a row, after `css.min_cycles`, with the rule that a rising state change does not count. It does not use the cycle mole balance.
- Every CSS record now has `balance_error`: the per-component cycle mole balance, recorded for every method as a diagnostic (`sim.css_history()`, the CLI `css` entries and `css.csv`). The state change is also recorded for every method.

### Changed — default CSS method and balance-only mass-balance methods
- End-of-cycle state is the default CSS method of a new deck (it was None). A deck built in Python (`skarstrom.Simulation.new()`) or C++ from the defaults now stops at CSS unless it sets `css.method` to `"none"`; set it explicitly to run a fixed number of cycles. Saved decks keep the method they store.
- The `error` and `tolerance` of a CSS record are the stopping method's own measure: the state change and `css.state_tolerance` for End-of-cycle state, the balance and `css.mass_balance_tolerance` for the mass-balance methods, the profile change for Molar Profile. `state_change` is recorded for every method; `state_tolerance` is 0 for the methods that do not stop on it.
- Mass Balance (Total) and Mass Balance (Per-Component) are balance-only: they stop on `css.mass_balance_tolerance` alone, with the consecutive and minimum cycles. Before, they also required the state test when `css.state_tolerance` was positive. A deck saved before this change with a mass-balance method and a positive state tolerance loads as End-of-cycle state, with the same tolerance, consecutive cycles and minimum cycles; it stops on the same cycle, because the state test decided. A mass-balance deck with state tolerance 0, and decks with None or Molar Profile, load unchanged. The bundled example decks are re-saved in the new form.

### Deprecated — Molar Profile and the mass-balance CSS methods
- `molar_profile`, `mass_balance_total` and `mass_balance_component` are deprecated. A run with one of them logs one warning at its start. The balance alone stops far too early: on the Yancy-Caballero 2020 C1 cycle it stopped at cycle 7 with the CO₂ recovery 1.5 points from its CSS value, because the balance crosses zero while the bed's inventory changes direction. Molar Profile sees only the total gas concentration: on `Perez2019_A` it stops with 20 times the recovery error of the state test.

### Fixed — CSS declared while the bed state is moving away
- The CSS check no longer declares cyclic steady state while the end-of-cycle state change is rising. Inside the consecutive-cycles window, a cycle whose state change is more than 1.5 times the previous cycle's (and above the noise floor, max(1e-6, `css.state_tolerance` / 4)) does not count as passing. A bed that starts near a quasi-stationary state can give a few small changes before a slow mode develops; the old rule stopped on that plateau. On the isothermal Luberti & Wright (2026) Run 26 deck it stopped at cycle 6 with 57.0 % Kr recovery, 6.2 points above the CSS value of 50.8 %. Runs whose state change decreases through the window stop where they did before.

### Changed — test suite runtime
- The slow CSS verification tests (`CSSReference`, `CSSStartIndependence`, `GridSequencing`, and the Newton–Krylov comparisons on Perez 2019 A and Nguyen 2023 X) run their decks at half the shipped cells per layer. The stops and the measured distances from the CSS stay within a few percent of those on the shipped grids; `ADSIM_CSS_CELL_FRACTION=1` runs the shipped grids.
- The Perez 2019 "paper protocol" re-run (report only) runs only with `ADSIM_PEREZ_PAPER_PROTOCOL` set, and `CycleSensitivity.MeasureCostAndAccuracy` times each case once unless `ADSIM_SENSITIVITY_TIMING_REPEATS` is set.
- Value-parameterized tests get ctest names without the `# GetParam() = ...` comment, so ctest keeps their durations and starts the slowest tests first.
- CI: the all-tiers run (main, nightly, manual) runs in two jobs per platform, the paper suites (`-L paper`) and the rest (`-LE paper`). Pull requests still run one fast-tier job per platform.

## [0.20.0] — 2026-12-07

### Fixed — lifetime runs: no drift of the interval replacements
- With `lifetime.replacement_rule = interval`, the k-th replacement is now at the cycle nearest to k × `cost.adsorbent_replacement_years`. Before, the later lives were copies of the first life, which is a whole number of cycles, so the schedule drifted by k × (rounded life − interval). A long run could count one fill too many, put two replacements in one year, and give a lifetime cost with steps (about 6 % in `Illustrative_DAC_TVSA_Degradation`). A replacement at the horizon, within one cycle, is not counted. Each replacement is in the year that contains it. Lives can differ by one cycle.

### Added — the adsorbent price is a registry path for every adsorbent
- `cost.adsorbent[A].cost_per_kg` is listed for every adsorbent of the deck, unset (`NaN`) until given, as the `emissions.adsorbent[A]` factors are. A write (`sim["cost.adsorbent[1].cost_per_kg"] = 7.42`, `--set`) adds the price entry; an unset price is not saved in the deck. Before, the path existed only when the deck had a price entry. *New in 0.20.*

### Added — sorbent degradation: cost and net removal in the DAC TVSA example
- `docs/degradation.md` extends the DAC TVSA worked example with the lifetime cost and the net CO₂ removal at cooling end temperatures of 85 °C and 47 °C, with the sorbent price, interest, plant life and emission factors of Snackers et al. (2026) and stated assumptions (the heat-pump and cooling COPs, the plant scale). With a fresh sorbent the hot cycle has the lower NCRC; over 20 years the cooler cycle is 3–4 % cheaper per kg captured and 2–3 % cheaper per kg removed. A short block runs the degradation-aware optimisation of the cooling end temperature.
- `examples/illustrative_dac_tvsa_degradation.py` has `with_economics(sim)` (these settings; the shipped deck does not change) and `--lifetime`. The slow test `DacTvsaDegradationSlow.CoolerCycleRemovesCo2MoreCheaplyOverTheLife` checks the orderings.

### Added — lifetime objectives in the optimiser
- The lifetime KPIs (`cost_per_kg_life`, `cost_per_kg_life_undiscounted`,
  `net_removed_kg_life`, `net_removal_efficiency_life`, `ncrc_life`,
  `ncrc_life_undiscounted`) are accepted as objectives and constraints of
  `skarstrom.optimisation.optimise` and `pareto`, `skarstrom optimise` and
  `OptimizeSimulation` / `OptimizeSimulationFront`. Each candidate is then a
  lifetime run, cold at its start; per-cycle terms of the same problem read
  the first epoch (the fresh sorbent); there is no cold re-run of the optimum.
  Without a lifetime term the optimiser is unchanged.
- The optimum's `LifetimeResult` is kept: `result.lifetime` in Python
  (`front[i]["lifetime"]` for a front point), `SimulationOptimizationResult::lifetime`
  and `OptimizationEvaluation::lifetime` in C++.
- `lifetime=` options of `optimise` and `pareto` (replacement rule,
  integrator, `max_activity_change`, ...), `SimulationOptimizerSettings::lifetime`,
  and `skarstrom optimise --replacement`.
- `cost.adsorbent_replacement_years` (interval rule) and
  `lifetime.capacity_threshold` (threshold rule) can be decision variables of
  a lifetime problem; a variable that does not match the replacement rule is
  an error.
- `IsLifetimeOptimization` and `LifetimeKPIKey` (`adsim/solver/optimisation.h`),
  and `skarstrom.optimisation.LIFETIME_KPIS`. The optimiser's Python KPI list
  also accepts `net_removal_efficiency`, `net_removal_rate` and `ncrc`.

### Added — life-cycle emissions and net CO2 removal
- New optional deck block `Emissions` with the registry paths `emissions.electricity`, `emissions.heat`, `emissions.cooling` (kg CO2e/kWh), `emissions.adsorbent[A]` (kg CO2e/kg bought), `emissions.construction` (kg CO2e, once) and `emissions.transport_storage` (kg CO2e/kg CO2), category `emissions`, all tunable. Every factor is unset (NaN) by default and the engine ships no values; an explicit 0 is data. The block is written only when a factor is set. Python: `sim.emissions`.
- New per-cycle KPIs of the CarbonDioxide record: `net_removal_efficiency` (m_net/m), `net_removal_rate` [kg/s] and `ncrc`, the net CO2 removal cost (the static LCOC with the net removal in place of the capture). They are defined only when every factor the process uses is set (electricity for nonzero electrical energy, heat for heat supplied, cooling for cooling duty, the factor of each priced adsorbent); otherwise NaN, and the record names the unset factors (`emissions_missing`). The unset boundary terms `construction` and `transport_storage` count 0 and are listed in `emissions_excluded`. Columns of `kpis.csv` (appended), sensitivity outputs and optimiser objectives.
- A lifetime run gives the net removal year by year (`yearly.net_removal_kg`, the first fill and the construction term as a year-0 emission) and the cumulative NCRC (`ncrc_cumulative`, `ncrc_cumulative_undiscounted`), and the lifetime KPIs `net_removed_kg_life`, `net_removal_efficiency_life`, `ncrc_life` (discounted, as `cost_per_kg_life`) and `ncrc_life_undiscounted` (total cost / total net removal). `life.emissions` gives the missing factors, the excluded terms and the year-0 emission; the CLI prints them. The yearly columns also gain `cooling_J`.
- `KPIType` gains `NET_REMOVAL_EFFICIENCY`, `NET_REMOVAL_RATE`, `NCRC` and the lifetime `NET_REMOVED_KG_LIFE`, `NET_REMOVAL_EFFICIENCY_LIFE`, `NCRC_LIFE`, `NCRC_LIFE_UNDISCOUNTED` (an optimiser objective on a lifetime KPI is refused). New unit-manifest category `emission_factor` (emissions per energy, SI kg/J).
- C++: `adsim/solver/emissions.h` (`EmissionFactors`, `ComputeCycleNetRemoval`, `ApplyNetRemovalKPIs`, `CalculateLifetimeEmissionBasis`, `ComputeLifetimeEmissions`) and `CostEstimator::CalculateCostFromRates`.

### Added — sorbent degradation: a DAC TVSA example
- Example deck `Illustrative_DAC_TVSA_Degradation` (script `examples/illustrative_dac_tvsa_degradation.py`): a temperature-vacuum swing cycle for direct air capture on Lewatit VP OC 1065 with 21 % O₂ in the dry feed air and the library entry's oxidative degradation mechanism. Air pressurisation and adsorption (5.63 h), blowdown to 0.01 bar, heating (250 s) and desorption (4.84 h) at 100 °C, then closed, oxygen-free cooling with the medium ramped down to the cooling end temperature (deck variable `T_cool_end`, 85 °C) before air is let in again. Illustrative, not a reproduction: it follows the cycle of Snackers et al. (2026) qualitatively. It reaches the CSS in 5 cycles (about 1 s).
- `docs/degradation.md` has a worked example: the per-cycle loss and lifetime runs at cooling end temperatures of 85 °C and 47 °C, from Python and the CLI. The oxidation peaks at the first air contact after cooling. Cooling to 47 °C cuts the loss per cycle by a third and keeps more capacity over the life, at the cost of a longer cooling step and more cooling duty. The test `DacTvsaDegradation` (fast tier) and `DacTvsaDegradationSlow` (lifetime runs, slow tier) check these orderings.

### Added — sorbent degradation: lifetime cost
- A lifetime run now costs the plant year by year from its own schedule: the falling production, the electrical energy of each year and the sorbent fills bought at each replacement event (only the adsorbents the run replaces; the others keep the static charge `fill cost / cost.adsorbent_replacement_years`). The annualised CAPEX, maintenance, overhead and labour are as in the static estimator.
- New lifetime KPIs `cost_per_kg_life` (discounted levelised cost, `sum C_y d_y / sum m_y d_y` with `d_y = (1 + cost.discount_rate)^-y`) and `cost_per_kg_life_undiscounted` (total cost / total product), per tracked component as `"<component>.<name>"`; NaN without product. With no degradation both equal the static LCOC.
- New yearly columns `cost`, `cost_per_kg_cumulative` and `cost_per_kg_cumulative_undiscounted` (the cumulative-average cost against time) in `LifetimeYearly`, `life.yearly`, the results file and `skarstrom lifetime --json`; the CLI prints the two KPIs.
- `KPIType::COST_PER_KG_LIFE` and `COST_PER_KG_LIFE_UNDISCOUNTED` are appended to the KPI list (an optimiser objective on them is refused: they need a lifetime run), and the KPI manifest lists them with the new flag `lifetime: true` (not KPIRecord fields, not in `kpis.csv`). Their unit is `1/kg` in the deck's currency, in the new unit-manifest category `specific_cost` (cost per mass).
- C++: `CostEstimator::CalculateLifetimeCostBasis`, `CalculateTotalCapex`, `CalculateFixedAnnualOpex`, the now public `CalculateCRF`, `CalculateAdsorbentFillCost(bed, dir, &ids)` for some adsorbents only, and `adsim::ComputeLifetimeCost`.

### Fixed — cost estimator with a zero discount rate
- The capital recovery factor is `1 / cost.plant_life_years` when `cost.discount_rate` is 0 (it was 0/0, so the LCOC was NaN).

### Fixed — lifetime runs: interval replacements at the horizon and year boundaries
- With the interval rule a life is a whole number of cycles, so the copied lives drifted from the nominal replacement times. A replacement within one cycle of the horizon is no longer counted, a replacement within one cycle before a year boundary is in the new year of `yearly.replacements` (and its fill is charged there), and the last life ends at the horizon (#490).

### Added — oxidative degradation of Lewatit VP OC 1065 in the adsorbent library
- The library entry `lewatit_vp_oc_1065_low2023` now carries an oxidative degradation mechanism (target CO2, power law in the oxygen partial pressure, `E_A` = 61.5 kJ/mol, `A` = 1364.97 1/s at 0.21 × 1.01325 bar O2) from Snackers et al. (RSC Sustainability 2026, doi:10.1039/d6su00583g, Table 1). The activity stays 1 unless a deck sets it, so existing runs are unchanged. Importing the entry into a deck re-saves the deck with the block (`Illustrative_DAC_Breakthrough`).

### Changed — a degradation order on a gas that is not in the deck is a warning
- A degradation mechanism with a positive power-law or LHHW order on a gas that is not a component of the deck (for example oxygen in a deck without O2) no longer fails the deck check. The check passes with a warning that names the adsorbent, the mechanism and the gas. The mechanism is inactive in that deck (partial pressure 0, rate 0, activity stays 1). A negative order on an absent gas, and every other degradation check, stay errors.

### Added — sorbent degradation: lifetime runs
- `adsim::RunLifetime(sim)` and the stepping class `adsim::Lifetime` (`Start`, `Advance(ms)`, `Stop`, `ProgressPercent`, `Result`; `solver/lifetime.h`) advance the degradation activity over the plant life (`cost.plant_life_years` of operation, `cost.operating_days_per_year`), many cycles per epoch between warm CSS solves. The epoch length keeps every cell's activity change within `lifetime.max_activity_change` and each epoch within `lifetime.max_epoch_years`; the default Heun integrator re-solves the CSS at the predicted activity, averages the loss of both ends and halves a rejected epoch (`lifetime.integrator` `explicit`: one solve per epoch).
- Replacement rules (`lifetime.replacement_rule`): `interval` (every `cost.adsorbent_replacement_years`; later lives are copied from the first), `threshold` (when the bed-mean activity of any target falls below `lifetime.capacity_threshold`) or `none`. Only adsorbents with degradation mechanisms are replaced.
- The result has per epoch the activity profile, the CSS KPIs, the loss per cycle by cell, step and mechanism, the cycle time and the integrator's diagnostics; the replacements; a yearly table (product, electrical and thermal energy, replacements, mean activity); and lifetime KPIs `productivity_life`, `energy_per_kg_life`, `thermal_per_kg_life`, `product_kg`, `sorbent_used_kg`, `replacements` and `mean_capacity_at_replacement`.
- The deck's optional `Lifetime` block (registry `lifetime.*`) is written only when it differs from the default; decks without it save as before.
- Python `sim.run_lifetime(replacement=...)` returns a `LifetimeResult` (`activity()`, `yearly`, `epoch_table` DataFrames, `kpis`, `to_json()`); CLI `skarstrom lifetime deck.json [--out life.json] [--json]`.

### Added — fitting sorbent-degradation parameters to ageing data
- `adsim::degfit::Fit` (`solver/degradation_fit.h`) fits one degradation mechanism (power law, irreversible LHHW or expression) to the remaining capacity fraction a(t) measured at constant states (TGA or oven ageing; one or more series of temperature and partial pressures), without a bed run. Each point is `ActivityAtConstantState`. The free parameters are any of the pre-exponential factor, activation energy, orders and activity order, with bounds; a pre-exponential factor is searched as ln k at a reference temperature, so A and E are well conditioned. The result gives the deck's values, standard errors, covariance and correlation, ln k_ref, residuals per series, RMSE, R² and the convergence status. Bad data (an activity that is not a fraction, an empty series, mismatched lengths) and parameters the data cannot identify (E from one temperature, an order from one partial pressure) are refused with a message.
- Python: `skarstrom.calibration.fit_degradation`, `evaluate_degradation` and `DegradationSeries` (pint quantities accepted); `DegradationFitResult.apply(sim, adsorbent)` writes the fitted mechanism into a deck. Documented in "Isotherm Fitting".

### Added — sorbent degradation: activity lost per cycle
- The KPI quadratures integrate, for a deck whose adsorbents carry degradation mechanisms, the activity each cell loses in each step with the activity frozen at the value the run holds, `da_j = ∫ Σ_m r_m(T_j, p_j, q_j) a_j^n_m dt`, and the solid-mass-weighted bed mean of each mechanism. Error control stays off, so the solution does not change; a deck without mechanisms has no new states and its results are bit for bit as before.
- `Simulation::Degradation(cycle)` / `DegradationCycles()` (Python `sim.degradation()`, a `DegradationResult` with pandas tables `summary`, `by_step`, `by_mechanism`, `loss_per_cell`, `loss_by_step`, `peak_rate`) give per target the loss per cell and per step, the bed mean and its split by step and mechanism, and the peak logged rate with its cell, step and time.
- The series `degradation_rate` [1/s] (Series / Profile, per adsorbent and target) gives the rate at the logged rows.
- `skarstrom run --degradation` prints the per-cycle result and adds it to `--json`, `run.json` and `--csv` (`degradation.csv`, `degradation_cells.csv`).

### Added — sorbent degradation: editing
- The degradation block of an adsorbent can be edited everywhere the engine edits decks. Registry paths `adsorbent[A].degradation[M].*` (category `degradation`: `basis`, `activity_order`, `rate.pre_exp_factor`, `rate.activation_energy`, `rate.order[C]`, the LHHW denominators and the expression) and `adsorbent[A].degradation.initial_activity[T]`. The pre-exponential factor carries its literature unit text unchecked; it and the activation energy are tunable.
- Deck-edit cascades (`deck_edit.h`): `AddDegradationMechanism`, `RemoveDegradationMechanism`, `RenameDegradationMechanism`, `SetDegradationRateKind` (power_law, lhhw, expression), `SetDegradationTarget` (`"*"` or a component the adsorbent has an isotherm for), `SetDegradationOrder` / `RemoveDegradationOrder`, the LHHW denominators and terms, and `SetDegradationInitialActivity` / `RemoveDegradationInitialActivity`. `RemoveComponentFromDeck` removes the mechanisms that target the component and erases it from the orders, LHHW exponents and initial activities.
- Builder (`deck_builder.h`): `DegradationRateKinds()` (`power_law`, `lhhw`, `expression`), `AddDegradationMechanism`, `SetDegradationKind`, `SetDegradationTarget`, `SetDegradationOrders`, `SetInitialActivity`, `RemoveDegradationMechanism`.
- Deck view: an adsorbent with a degradation block has a `degradation` node (mechanisms with id, name, target, kind, basis, LHHW denominators and values; initial activities). Decks without one have the same view and registry listing as before.
- Python: `Adsorbent.add_degradation(name, target=, kind=, pre_exp_factor=, activation_energy=, orders=, ...)`, `remove_degradation`, `rename_degradation`, `set_degradation_kind`, `set_degradation_target`, `set_degradation_order`, `set_initial_activity`, `remove_initial_activity` and the `degradation` node (`ads.degradation.mechanisms[name].rate.pre_exp_factor`, `ads.degradation.initial_activity[target]`, `describe()`); `sim.edit.add_degradation`, `remove_degradation`, `rename_degradation`, `set_degradation_kind`, `set_degradation_target`, `set_degradation_order`, `remove_degradation_order`, the LHHW operations, `set_initial_activity`, `remove_initial_activity` and `degradation_mechanisms`; `skarstrom.build_kinds()["degradation_rate"]`; `sk.to_script` writes the block.
- New docs page: Sorbent Degradation (`docs/degradation.md`).
- A degradation order may name a gas the deck does not have (a library mechanism may name one); the edit is accepted and the deck checks report it.

### Added — sorbent degradation: data model and capacity factor (engine)
- An adsorbent can carry a `Degradation` block (`objects/degradation.h`): a list of mechanisms, each a rate law (power law, irreversible LHHW or expression, with no stoichiometry) that lowers an activity a in [0, 1] of a target, the whole adsorbent (`"*"`) or one component, as `da/dt = -r(T, p, q) a^n_a`. Mechanisms with the same target add. An expression rate reads `T`, `P`, `c`, `p_<C>`, `c_<C>`, `y_<C>`, `q_<C>` (the loading on this adsorbent) and `a`.
- The activity scales the equilibrium loading of its target: component i sees `a_* a_i`, per cell, after the isotherm (every isotherm kind is linear in its capacity, so the factor is exact), on each pure isotherm before an IAST solve (new `PureIsotherm::scale`), after the hysteresis branch choice, and in the mass-transfer models that evaluate the isotherm themselves. A run holds the activity constant: it comes from the adsorbent's initial activity, or per cell from the new `CycleState::activity` (captured at the end of a run, remapped with the grid, empty = fresh).
- `ActivityAtConstantState` gives the activity after a time at a constant state (closed form for one activity order, RK4 otherwise), and `DegradationChecks` checks the block.
- Decks and library files without degradation save and load as before, byte for byte. A deck with a `Degradation` block cannot be loaded by an older engine.

### Added — Reproduced Figures docs page
- The docs have a new page, **Validation > Reproduced Figures**
  (`docs/validation-figures.md`). It plots simulated outlet compositions,
  thermocouple temperatures and outlet flows next to the digitised
  measurements and the papers' own model curves, with a parity plot of the
  published scalar values. It shows only papers whose validation is complete
  (a `showcase` record in `core/test/papers/papers.json`): Ward & Pini
  2022, Streb & Mazzotti 2021 (calibrated, labelled) and Estupiñan Perez et
  al. 2019.
- The paper tests record the plotted curves (`CaseReport::AddPanel` in
  `core/test/fixtures/validation_metrics.h`). `scripts/docs/gen_validation_page.py`
  merges them into `core/test/papers/validation_figures.json` and draws the
  plots, and CI checks that the page and the plots are up to date.
  `--merge` now replaces only the cases that have files in the directory
  (`--prune PAPER/CASE` removes a case no test writes any more).

### Fixed — Ward 2022 and Streb 2021 validation data were partly the papers' model lines
- The digitised "experimental" curves of Ward & Pini 2022 traced the
  paper's fitted-model lines (Fig. 2), and those of Streb & Mazzotti 2021
  followed the model lines wherever symbols and lines separate. Both are now
  digitised from the measured symbols, with re-runnable scripts in
  `core/data/ward_2022/` and `core/data/streb_2021/`; the Ward model lines
  are kept in `core/data/ward_2022/paper_model/`. The bundled Ward 2022 and
  Streb 2021 example decks embed the measurements.
- Against the measurements: Ward fronts 2.8-5.6 % late, thermocouple RMSE
  0.9-1.5 K (previously reported 0.02-0.4 %, 0.2-1.4 K against the model
  lines); Streb CO2 fronts within 3 %, CH4 fronts 3-17 % late,
  thermocouples 7-16 K. The decks are unchanged; both READMEs list the
  open items.

### Changed — Ward 2022 decks use the paper's values and model forms
- The `Ward2022_Q50ccm`, `_Q100ccm` and `_Q200ccm` decks no longer carry
  the 2026-11 calibration (it had been fitted to the paper's model lines).
  They use the paper's values (q_s,2 6.04 mol/kg, the factor 4 on Eq. 4,
  Table 6 h_in) and forms: the LDF coefficient of Eqs. 6-7 and the axial
  conductivity of Eqs. 8-10 with Table 1's constants, Blake-Kozeny, and
  -dU + RT at the local temperature (`isosteric_rt`). The ambient and
  wall-end temperature stays 293 K, labelled as an assumption. Against the
  measurements the front is 4.1-4.5 % late and the thermocouple RMSE
  0.9-1.4 K. `examples/ward_2022.py` builds the new decks.

### Changed — Streb 2021 decks re-calibrated on the measured A3 data
- The A3 calibration is re-fitted to the data re-digitised from the measured
  symbols. CO2 LDF coefficient 0.0592 → 0.0670 1/s, wall-to-thermofluid
  coefficient 49.7 → 44.2 W/(m² K), sampling-line volume 0.142 → 0.0431 L.
  The CH4 LDF coefficient is now the paper's 0.2 1/s (it was 0.137): A3
  cannot determine it.
- Each case's flow factor now comes from the time of its outlet CO2 front,
  not from the speed of its CO2 thermal front, which against the measured
  symbols gave fronts 2-9 % early. Flow factors 0.889-1.059 (A3 1.033).
- Against the measurements: CH4 fronts better in seven of nine cases (A2
  15 → 9 %, A3 11 → 5 %, A5 13 → 6.5 % late), CH4 NRMSE 0.15-0.62 →
  0.04-0.50, thermocouple RMSE unchanged on average (7.6-16.6 K). The CO2
  front times now match by construction. `streb_calibration.py` has the
  new `calibrate` stage and the outlet rule; `examples/streb_2021.py` builds
  the new decks.

### Changed — Perez 2019 decks: ambient and wall ends at 298 K
- The `Perez2019_*` decks hold the ambient and the column wall ends at
  298 K instead of 293 K, which had no recorded source; the paper does not
  print T_a, and the rig's thermocouples (Figs. 6b, 7b) start at 24.9 °C
  and settle near 26 °C. The thermocouple RMSE falls from 9.3 / 5.4 K to
  5.8 / 4.4 K (C1 / D1). Table 3 agreement improves for the LPP cycles
  (D1, E, F) and is slightly worse for the 4-step ones (A recovery 1.6 pp,
  C1 purity 0.8 pp against the experiment).
- The C1 and D1 tests compare the measured cycle profiles of Figs. 6 and 7:
  purity per cycle, the thermocouples, the pressure over one cycle, and the
  outlet flow and composition of each step (`core/data/perez_2019/`).

### Changed — Perez 2019 decks: N2-saturated start, measured adsorption pressure
- The `Perez2019_*` decks start from a bed saturated with pure N2, as the
  experiments did, instead of a feed-loaded bed. The CO2 purity of the first
  cycle is 48 % (C1) and 64 % (D1) against 34 % and 42 % measured (was near
  100 %); the cyclic steady state is the same, reached after 67 to 1015
  cycles (A to F) instead of 49 to 517.
- The adsorption-step pressure is the rig's measured plateau: 95.3 kPa for
  the 4-step decks (A, B, C1) and 98.6 kPa for the LPP decks (D1, E, F),
  instead of 100 kPa. C1's pressure RMSE falls from 4.1 to 2.5 kPa.

### Added — heat-of-adsorption convention `isosteric_rt_sensible`
- `fluid.heat_of_adsorption_convention = isosteric_rt_sensible`: the heat
  released per mole adsorbed is -dU + R T + (Cp_gas - Cp_ads) T, with
  Cp_gas the molar heat capacity of the local gas mixture and Cp_ads that of
  the adsorbed component. It is the term Ward & Pini (2022, Eq. A4) carry by
  writing the gas enthalpy as omega_g C_p,g T; in a light carrier gas such
  as helium it lowers the heat released at the front.
- The `Ward2022_*` decks use it. They now reproduce the paper's own model
  lines to 0.35-0.5 K at the thermocouple (was up to 3 K); against the
  measurements the front is 4.7-5.9 % late and the thermocouple RMSE
  0.65-1.0 K. They keep Table 1's printed D_m (0.605e-5 m2/s), which the
  paper's simulations used.

### Changed — CSS of decks with steps that end on a pressure
- On a deck with a step that ends on a pressure, the cyclic-steady-state test also needs the step durations to settle: the largest relative cycle-to-cycle change of a step's duration is part of the end-of-cycle state change (mass-balance methods) and is tested against the state tolerance by Molar Profile (`CyclicSteadyState::StepDurationChange`, `CSSResult::duration_change`). Decks without an end condition run as before.

### Added — multi-objective optimisation and seed points
- `skarstrom.optimisation.pareto` returns the Pareto front of two or more
  objectives: the non-dominated set of the feasible evaluations, each point
  with its decision variables, objective KPIs and KPIs (`.front`,
  `.front_table()`), plus every evaluation (`.table()`). The search is
  ParEGO-style: each iteration scores the points with a random augmented
  Chebyshev weighting of the normalised objectives, and the engine's
  MaxLIPO / trust-region search proposes the next point. This finds a front
  in tens of runs, including its non-convex parts. Constraints are a
  feasibility rule. Warm starts, assignments, log-scale variables,
  cancellation and the progress callback work as in `optimise`.
  `rerun_cold=True` re-runs each front point cold.
- Seed points: `seeds=` in `optimise` and `pareto` gives points that run
  first (a published operating point, an earlier optimum); the search builds
  on them. Without seeds, `optimise` gives the same results as before.
- `skarstrom optimise --front`, `--seed-point VAR=VALUE[,...]`,
  `--random-seed` and `--rerun-cold`.
- C++: `OptimizeSimulationFront`, `SimulationParetoResult`,
  `SimulationOptimizerSettings::seed_points`, `random_seed` and
  `rerun_front_cold`, `OptimizationEvaluation::objectives` and `violation`,
  `GlobalOptimizer::SetInitialEvaluations`, and `ParetoSearch`,
  `NonDominated`, `Hypervolume2D` (`adsim/solver/pareto.h`).

### Changed — Newton-Krylov CSS starts later and caps its scratch cycles (#471)
- The first Newton-Krylov solve now waits until the natural cycle-to-cycle
  change (the CSS state test's norm) has fallen to 0.05 or less, still after
  the fourth cycle at the earliest. Further from the CSS the Newton steps do
  not pay for their extra cycles.
- One solve now runs at most 40 scratch cycles (G(x0), the Krylov vectors
  and the line search together). Near the cap GMRES stops early and leaves
  one cycle for the step; the solve then ends with the outcome
  `cycle limit` and the run jumps to its best iterate. A capped solve counts
  as not converged, as before (Anderson cycles, then a tighter solve).
- Total cycles (logged + scratch), none / Newton-Krylov before / after:
  `Haghpanah2013_Fig5Benchmark` 96 / 97 / 40, `Nguyen2023_Exp_X`
  913 / 129 / 94; `Perez2019_A` (48 / 34) and `Perez2019_E` (164 / 47) are
  unchanged. Runs that do not use Newton-Krylov are unchanged.

### Added — steps that end on a pressure: the end cell, a run-health warning
- A step's end condition can watch the pressure of the packed cell at its bed end instead of the face: `step[ID].end_condition.point` = `face` (the default) or `end_cell`; Python `Step.end_on_pressure(..., point="end_cell")`, written by `to_script`. Decks with a face condition, or none, save and load unchanged.
- Run-health warning `END_PRESSURE_NOT_REACHED`: a step that ends on a pressure ran to its maximum time without reaching its end pressure. Switch `settings.warn_end_pressure_not_reached` (on by default).

### Changed — checks for steps that end on a pressure
- A cycle in `fraction` step-time mode refuses a step with an end condition at its checks (the step times would no longer be shares of the cycle time).
- The deck edit refuses to connect an endpoint of a step that ends on a pressure (`ConnectEndpoints`), as the checks already refused such a deck.

### Added — derived and log-scale decision variables in the optimiser
- `skarstrom.optimisation.optimise` takes call-level variables: a key of
  `variables` that is a bare name (`"feed_per_cycle"`) is not in the deck,
  and the new `assign=` (path -> expression) writes the dependent values
  from it for every candidate, e.g.
  `assign={"variable[t_feed]": "feed_per_cycle / feed_velocity"}`. The
  bounds are on the derived variable; `result.x`, the new
  `result.assigned` and `result.table()` report both. The deck is not
  changed. An assignment to a global variable sets its formula.
- Log-scale variables: `(lower, upper, "log")` or
  `opt.bounds(lower, upper, scale="log")` search log10 of the value (the
  warm-start distances too).
- `skarstrom optimise` runs the optimiser from the command line (`--var`,
  `--assign`, `--maximise`/`--minimise`, `--at-least`/`--at-most`,
  `--json`, `--save`, `--out`).
- C++: `OptimizationVariable::log_scale`,
  `SimulationOptimizerSettings::assign`, `OptimizationEvaluation::assigned`
  and `IsCallLevelVariable` (`adsim/solver/optimisation.h`).
- Docs: the feed-per-cycle recipe (in the deck with `variable[<name>]`
  paths, or at the call) in Parametric Studies and the VSA case study.
  Existing optimisations give the same results.

### Changed — every KPI states its unit
- The KPI tables of the performance-metrics page have a Unit column, with a table of every KPI field and its unit, taken from the KPI manifest.
- The `KPIRecord` fields have docstrings that give the unit (for example `recovery` is `[mol/mol]`).
- A test checks the docs tables and the docstrings against the manifest, so a new KPI needs a unit.

### Fixed — CSS acceleration took more cycles than none on Haghpanah 2013 (#466)
- Aitken and Anderson now fit their jump in the norm of the CSS state test:
  the mole fractions absolute and every loading scaled by the RMS total
  loading (at least 1e-8 mol/kg). Before, each field was scaled by its own
  RMS, so a component absent at the end of the cycle (N2 after the
  evacuation of a CO2 VSA cycle: round-off values of 1e-11 and 1e-14
  mol/kg) outweighed the bed's real change, and the jumps fitted the
  round-off instead of moving towards the CSS.
- Newton-Krylov's damping (Glover) no longer lets an entry that is already
  within the solve tolerance of zero limit the step; the projection clips
  it. Before, such round-off entries limited every Newton step to about
  1e-7 of its length, so the solves stalled and their scratch cycles were
  wasted.
- No acceleration method jumps after a cycle that passed the CSS method's
  single-cycle test: the stopping rule is then counting quiet cycles, and a
  jump only restarted the count.
- `Haghpanah2013_Fig5Benchmark`, CSS stop (0-based) with none / Aitken /
  Anderson / Newton-Krylov: before 86 / 87 / 249 / 165 (+692 scratch
  cycles), now 86 / 44 / 35 / 13 (+72), each at least as close to the CSS
  as the plain stop. The plain run (method none) is unchanged.

### Fixed — the `internal_energy` heat-of-adsorption convention released too little heat
- `fluid.heat_of_adsorption_convention = "internal_energy"` now releases $\Delta H + (C_{p} - C_{pa})\,T$ per mole adsorbed, with $C_p$ the component's fluid-phase molar heat capacity. It released $\Delta H - C_{pa}\,T$. Haghpanah et al. (2013, Eq. A.8) write a $-C_{pa} T \sum \partial q/\partial t$ term, but their gas balance carries the matching $+C_{p,g} T \sum \partial q/\partial t$ through $\partial P/\partial t$. The engine's gas balance is in temperature form, so the old source counted the adsorbed-phase term without its partner: about 9 kJ/mol too little heat at 300 K. With $C_{pa} = C_p$, the choice of every shipped deck that uses the convention, it now gives the same result as `isosteric`.
- Effect: with $\Delta H = 0$ and $C_{pa} = C_p$, an adiabatic breakthrough no longer cools the bed (it cooled it by about 90 K). The Haghpanah 2013 Sect. 5 breakthrough front moves from 606 s to 533 s (paper: about 520 s; SwingPy 1.0.0: 533.5 s). The decks `Haghpanah2013_*`, `WardPini2022_*`, `Ward2024` and `Ferre2026_NaYF` change, and so do their paper validations:
  - Haghpanah 2013 and Ward & Pini 2022: CO₂ recovery falls by 0.6–2.2 pp and productivity by 1.1–2.7 %; purity rises by 0.3–0.7 pp.
  - Ward & Pini 2024: purity and recovery come closer to the paper.
  - Ferré 2026: CH₄ recovery comes 3–4 pp closer to the paper; CO₂ recovery moves 1.6–6.3 pp further away.
  - The regression bounds are reset to the new measured errors. Each paper README has a before/after table.
  - The `Haghpanah2013_*` cycle cap is now 600 (Sect. 6.1 reaches CSS at about cycle 520).
- New verification tests `InternalEnergyConvention.*`.

### Added — parameter symbols from the docs
- Each model-kind parameter has a `symbol`: its LaTeX symbol (no `$`), as the symbol table of its kind in the docs gives it (`q_{sat}`, `\Delta H_0`, `\eta_1`), or `""` where the docs give none. The deck view's values, the model-kind manifest's parameters (`ModelKindManifest()`, `sk.model_kinds()`), the registry (`ParameterInfo::symbol`) and `sim.parameters()` carry it. `ParameterSymbol(family, kind, parameter)` looks one up.
- `scripts/docs/gen_parameter_symbols.py` generates the table (`core/src/objects/parameter_symbols.inc`) from the docs; a test checks that every symbol occurs in its doc.

### Changed — triamine-grafted alumina library entry uses CATSO
- The adsorbent library entry `triamine_alumina_grossmann2025` (Grossmann et al., *Ind. Eng. Chem. Res.* 64 (2025) 7165) now gives CO₂ the `toth_catso` isotherm with the paper's Table 4 and Table 6 (CATSO column) values, the model the authors recommend for this sorbent. It used the WADST fit before. The WADST values stay in the entry's notes. No bundled example deck uses the entry.

### Fixed — Toth, Toth 2, `toth_wadst` and `toth_catso` hold an absent component at zero mole fraction
- The `toth`, `toth_2`, `toth_wadst` and `toth_catso` isotherms now use the mole fraction itself in their numerator and the smoothed mole fraction only inside the Toth power, as `toth_humid` does. Their loading is exactly 0 at y = 0. Before, it was the loading at y = τ ln 2 ≈ 6.9e-7, so a component absent from the cycle took up and released loading as the pressure and temperature swung: in a four-step PSA with an absent Toth component its gas mole fraction reached −1.3e-5 and its loading 1e-6 mol/kg; now both stay below 1e-13. Results above y = 4e-5 are unchanged. Of the bundled decks only Illustrative_DAC_Breakthrough moves (first-cycle CO2 recovery 0.8209 → 0.8110, last cycle 0.99973 → 0.99972); the Ferru 2026 validations stay within their bounds.

### Added — optional thinning of the result log
- `settings.thin_log` (off by default) keeps one to two times
  `settings.max_log_points_per_step` rows per step in the in-memory result
  log, plus geometrically spaced rows over the transient at each step start
  and the step's first and last row, instead of every solver step. The
  largest step of a cycle drops from 4,278 rows (272 MB) to 382 (24 MB) on
  `Casas2012_Fig4_50_50_15bar_25C` and by 2.7 to 3 times on the PSA decks.
  The CSS check, the KPIs and the step integrals are unchanged to the last
  bit; series, profiles and the peaks read from the rows are sampled more
  coarsely (see "Thinning the result log" in the Solver Settings page).
  Saved with the deck only when it is on, so decks with it off are
  unchanged; older decks load with it off.

### Added — deck view: choice labels, unit categories, layer groups; isotherm kinds in the C++ manifest
- Each choice of an enumerated deck-view value has a `label` (`ChoiceLabel(path, name)`): the model kind's descriptor label, the layer choice's label or a fixed label, else the name with spaces for underscores.
- Each deck-view value has `unit_category`, the key of its unit's category in the unit manifest (`custom` when no category describes it, `""` without a unit; `UnitCategoryKeys()` lists the keys), and `unit_display`. The unit manifest gains the categories of the remaining registry units: `inverse_temperature`, `inverse_length`, `inverse_area`, `surface_concentration` and `adsorption_rate`.
- Each layer value has a `group` for the layer panel: `geometry`, `composition`, `momentum`, `film`, or the closure family (`dispersion`, `heat_dispersion`, `internal_heat_transfer`, `external_heat_transfer`) whose current kind has the parameter.
- `ModelKindManifest()` lists the isotherm kinds (`isotherm`) with their labels, parameters and the flags `competitive`, `water_coupled`, `fittable`, `iast` and `paired`. `sk.model_kinds()` takes the list from the engine and now also gives `legacy` for each isotherm kind.

### Added — isotherm hysteresis: a desorption branch per step
- A step selects the isotherm branch its cells use: `step[ID].isotherm_branch` = `adsorption` (the default) or `desorption`. An adsorbent stores, per component, the isotherm parameters that differ on the desorption branch (`adsorbent[ID].desorption[C].<name>`; Python `Adsorbent.set_desorption`, C++ `build::SetDesorptionParameters`). Scanning curves are not modelled, and the IAST mixing rule rejects desorption parameters. Decks without them save and load unchanged.
- The adsorbent library entry `calf_20_nguyen2024_humid` now stores the desorption branch of its water isotherm (Nguyen et al., preprint Table 2).

### Fixed — trace creep through connected streams
- The logged composition of a stream, which a connected inlet replays as its gas, keeps the sign of trace mole fractions. It used to clip negative values at zero, so the receiving bed took in only the positive half of the solver noise of an absent component and the trace crept up from cycle to cycle. A logged mole fraction can now be slightly negative at the tolerance level.

### Added — CATSO isotherm for CO2 with water on amine sorbents
- New isotherm kind `toth_catso`: the Collaborative Adsorption Toth with Site Obstruction model of Grossmann et al., *Ind. Eng. Chem. Res.* 64 (2025) 7165 (Eqs. 14–18). Water obstructs part of the dry CO₂ sites and creates new sites in proportion to its monolayer coverage. The kind reads the gas relative humidity of the `Water` component in the same cell. The defaults are the paper's triamine-grafted alumina values (Tables 4 and 6). The IAST mixing rule and liquid decks refuse the kind.
- `skarstrom.evaluate_isotherm` and `skarstrom.fit_isotherm` take `relative_humidity=` (a fraction) for this kind. The fitter fits the dry site from dry points and the wet site from humid points, and holds the water parameters.

### Fixed — the mass-balance CSS check no longer depends on the rows the result log keeps
- The flux through the two bed faces, which the Mass Balance (Total and
  Per-Component) CSS checks integrate, is now accumulated as the result log
  is written, at every logged point, with the same face reconstruction and
  trapezoid rule as before (`Log::face_flux`, `EquationLog::FaceMolesIn`,
  `EquationLog::FaceComponentMolesIn`). Before, it was rebuilt from the
  stored rows, so a step whose rows were thinned to the memory budget got a
  coarser balance. Results do not change: on 12 gas decks over 15 cycles the
  CSS errors, state changes and KPIs are identical to the last bit. The old
  row-based integrals remain as `TrapezoidTotalMolesIn` and
  `TrapezoidTotalComponentMolesIn` (`kpis.h`) for checks.

### Fixed — Perez 2019 paper README figures
- `core/test/papers/perez_2019/README.md` lists the CSS stop counts and the error ranges that a current build gives for the six Perez 2019 cases. The validation summary and `docs/validation.md` already carried these numbers.
- The Perez2019_D1 example deck is re-saved as the paper test writes it (connection pair id 2 to 3).

### Added — boundary-profile samples for front ends
- `SampleProfile(data, endpoint, target, n, start_pressure)` (`adsim/objects/profile_samples.h`) and `sim.profile_samples(endpoint, target="pressure", n=101, start_pressure=None)` give `n` samples of an endpoint's pressure, flow or inlet-temperature profile over its step. The engine evaluates a copy of the profile as a run does (a pressure ramp starts from the given bed pressure, else from the initial pressure), so a front end can draw the profile a user edits without a copy of the profile shapes. The deck is not changed.

### Fixed — IAST: unbounded dilute loading of Freundlich and dual-site Sips
- Under the IAST mixing rule, a Freundlich term (`freundlich`, `freundlich_c`) or a dual-site Sips site with exponent n < 1 had an infinite Henry slope. The infinite-dilution loading of an absent component (y ≤ 0 ahead of a front) then diverged at the edge of a bed that starts in an inert gas. Below 1e-4 of the total pressure, each dual-site Sips site with n < 1 now takes the same continuation as the Sips family. A Freundlich term takes a Langmuir-plus-Henry continuation that keeps the spreading pressure exact. IAST loadings are unchanged for every component with y ≥ 1e-4. (#281)

### Changed — IAST refuses a Freundlich exponent below 0.2
- The deck checks reject a Freundlich exponent n < 0.2 (`freundlich` with v > 5, `freundlich_c` with n < 0.2) under the IAST mixing rule. Its continuation would need a Henry slope too steep to integrate. Use a Sips isotherm or the mixing rule `none`.

### Fixed
- The parameter registry (`sim.parameters()`, `skarstrom params`) and `deck_view()` list component-keyed values (mole fractions, heats of adsorption, rate models, isotherm parameters) in the fluid's component order. The order used to follow the hash order of the maps behind them, so it could change after a reload or between platforms.

### Added — unit manifest: parameter unit categories and display forms
- The unit manifest (`UnitManifest()`, `sk.unit_manifest()`) lists the categories of the isotherm, rate-model and KPI units that are not user-variable categories: `inverse_pressure` (1/Pa), `henry_coefficient` (mol/(kg·Pa)), `molar_volume` (m³/mol), `ldf2_rate_constant` (kg/(mol·s)), `molar_heat_capacity` (J/(mol·K)), `power` (W), `productivity_mass` (kg/(kg·s)) and `productivity_volume` (kg/(m³·s)), each with suggested units. A category has `variable_category` (false for these) and `si_display`. `CheckUnit` / `sk.check_unit` places a unit of their dimension in them.
- Each unit of the manifest has `display`, its form for display (`m³/s`, `W/(m²·K)`, `°C`, `µm`). `UnitDisplay(text)` / `sk.unit_display(text)` gives it for any unit text.

### Added
- `step.set_heating_medium(temperature, heat_transfer_coefficient=, exchanger_area_per_volume=, exchanger_heat_transfer_coefficient=, enabled=True)` in the Python builder, and the `deck_builder` op `SetHeatingMedium`. The medium temperature can be a ramp (`sk.linear`, `sk.exponential`, `sk.log_linear`, `sk.double_exponential`) as well as a constant.
- `sk.to_script(sim)` writes a step's heating medium, including a temperature ramp, so the generated script rebuilds the deck.

### Added — gas-to-catalyst film of a reaction
- A reaction can evaluate its rate at the catalyst surface behind a gas film: the leaf `adsorbent[A].reaction[R].external_film` (`none`, the default, or `correlation`; Python `rx.external_film`). The surface concentration of the key reactant balances the film flux `k_f a_v (C_A,b - C_A,s)` against the consumption, with `k_f = Sh D_m,A / l` from the layer's film Sherwood number; the effectiveness factor is evaluated at the surface, so film and pore diffusion act in series. Gas decks only. Decks that do not set it are unchanged.

### Added — deck view and model kinds: packed-layer geometry, packed-only closures
- A packed layer's `derived` list in the deck view gives its bed void fraction (`open_frontal_area`), hydraulic diameter (4 eb / a_v), particle surface per bed volume (`specific_surface`) and particle radius (`diffusion_length`), from the code the solver uses. Before, the list was empty for a packed layer.
- The model-kind manifest (`ModelKindManifest()`, `sk.model_kinds()`) gives `layer_kinds: ["packed"]` on the momentum kinds, which a structured layer does not use, and a `film_correlation` entry: the packed film correlations with their labels and `layer_kinds`. A front end can filter all its layer pickers from the engine.

## [0.19.0] — 2026-12-03

### Fixed
- A deck loaded twice in one process now saves the same connection `Pair_ID`s. The load used to give each connection a new id from a process-wide counter; it now keeps the stored id (and new connections never reuse a kept id). A load followed by a save is now byte-stable apart from `System_Information.Version`, the save counter (`deck_io.h` documents this).
- The average mole fractions of the stored cycle-endpoint summaries are saved in key order, as the other maps are. Their order used to change from one save to the next.

### Added — pump stall warning
- End-of-run operating-limit warning `pump_stall` (`settings.warn_pump_stall`, on by default): in the last cycle, a pump stream whose power at the bed-end pressure is zero or negative for more than 5 % of its step, so it moves no gas then. A power that unloads at the discharge pressure, W_max (1 − P/p_atm), does this while the bed end is above p_atm. The setting is written to a deck only when it is off, so existing decks save unchanged and a deck without it loads the warning on.
- `docs/case-study-vsa.md` states that the case-study vacuum pump moves no gas while the bed end is above p_atm, when this happens and how to avoid it.

### Fixed — Lewatit VP OC 1065 and Purolite A110 water isotherms above their fit range
- The adsorbent library entry `lewatit_vp_oc_1065_low2023` now states that its water fit (`gab_young`, Low et al. 2023, Table 9; measured at 288–308 K) is not suitable for steam regeneration or other humid service above that range. Its GAB constant K reaches 1 at 334 K (61 °C), so the water loading has no upper bound as the relative humidity goes to 1 (for example 161 mol/kg at 70 °C and 99 % relative humidity). The range note, the entry notes and the generated library page give the limit and the loadings. The parameters do not change.
- `purolite_a110_low2023` (the same Low et al. 2023 `gab_young` form) gets the same note: its K reaches 1 at 353 K (80 °C), with 264 mol/kg at 80 °C and 99 % relative humidity.
- A new library test checks that every GAB water fit keeps K at or below the engine's continuation limit (0.95) over its own stated temperature range.

### Added — deck view and model kinds: packed-layer geometry, packed-only closures
- A packed layer's `derived` list in the deck view gives its bed void fraction (`open_frontal_area`), hydraulic diameter (4 eb / a_v), particle surface per bed volume (`specific_surface`) and particle radius (`diffusion_length`), from the code the solver uses. Before, the list was empty for a packed layer.
- The model-kind manifest (`ModelKindManifest()`, `sk.model_kinds()`) gives `layer_kinds: ["packed"]` on the momentum kinds, which a structured layer does not use, and a `film_correlation` entry: the packed film correlations with their labels and `layer_kinds`. A front end can filter all its layer pickers from the engine.

### Added — condensation after the column
- `sim.outlet_condensation(step, stream, component="Water", pressure=None, temperature=298.15, cycle=-1)` (C++ `adsim::OutletCondensation`, `adsim/solver/outlet_condensation.h`): the dew point of the gas that leaves the bed through one logged endpoint, at the line pressure and at a knock-out pressure, and the vapour that a knock-out at that pressure and temperature removes from it (an equilibrium flash; only the condensing component forms a liquid). Without a pressure the knock-out is at the discharge pressure of the endpoint's vacuum pump when one is in use, else at 101325 Pa. It reports the moles condensed and the gas leaving the knock-out per component over the step, with the per-point series. This covers humid VSA and TVSA, where water-rich gas that is dry at vacuum condenses after the pump. It is post-processing only: runs and decks are unchanged.
- `skarstrom.dew_point(component, partial_pressure)` (C++ `adsim::DewPoint`): the dew point of a component at its partial pressure.

### Added — pumping speed of a vacuum pump stream
- A vacuum pump stream (a *Pump* stream on an outlet) takes a pumping speed, `endpoint[N].pump.speed` [m3/s]: the largest suction volume flow the pump displaces. The suction flow is the smooth minimum of the power-driven flow and the speed (rounded over 2 % of the speed), so a constant-power pump opened on a bed at about its discharge pressure is held to its speed instead of the near-unbounded flow of the regularised head factor. The logged power is the power for the delivered flow. With a large power the stream is a speed-driven pump, which also starts when the bed end is above the discharge pressure. The default, 0, turns it off; results without a speed are unchanged. `PumpBoundaryStream` is at cereal version 3 (older decks load with no speed). Python: `sk.Pump("vacuum_pump", speed=...)`.

### Fixed
- The example scripts (`examples/<family>.py`) now build their decks to the last bit. Several gave a value one ulp from the shipped deck (wall thicknesses, feed flows, mole fractions, Streb 2021 isotherm `B1` values), because a unit conversion or a different order of arithmetic rounded differently. A one-ulp input difference can change the integrator's step sequence on another platform. The builder test now compares exactly.

### Added — deck view: the stored sensitivity study's inputs and outputs
- The deck view's `sensitivity` node gives the stored study's `inputs` (registry path, distribution and its numbers), `outputs` (`Component.kpi` names) and `settings` (the registry text sets applied to every run), next to its registry `values`. The schema (`DeckViewSchema()`) describes them (`SensitivityStudy`, `SensitivityInput`, `SensitivitySetting`). A front end can show the study from the view alone.

### Fixed — Perez 2019 figures in the docs
- `docs/cyclic-steady-state.md` and `docs/perez-2019-vpsa.md` quote the stops, distances and KPI errors that a current build gives for the Perez 2019 A, D1 and E decks.

### Added — KPI manifest: the better direction of each KPI
- The KPI manifest (`KpiManifest()`, `sk.kpi_manifest()`) gives a `better` field for each KPI: `higher` (purity, recovery, productivity, yield), `lower` (energy per product, carbon use rate, peak temperature) or `none` (positions, times, balance terms). A `trapezoid_*` diagnostic has the direction of its KPI. Study plots and Pareto fronts can read the direction from the engine.

### Fixed — `toth_humid` holds CO2 at zero mole fraction
- The `toth_humid` isotherm now uses the mole fraction itself in its numerator and the smoothed mole fraction only inside the Toth power. Its loading is exactly 0 at y = 0, where before it was the loading at y = τ ln 2 ≈ 6.9e-7 (about 0.009 mol/kg for APDES-NFC at 1 bar). The regenerated bed no longer pulls the outlet CO2 below zero, and a long adsorption step no longer reports a CO2 recovery above 1 (Illustrative_Humid_DAC_TVSA with a 2 h step: 1.0009 before, 0.9981 now). Results above y = 4e-5 are unchanged; other isotherm kinds are unchanged.

### Changed — IAST with Toth and Redlich–Peterson isotherms is about 10× faster
- The Toth and Toth 2 spreading pressure is now an incomplete-beta series instead of a 48-node quadrature. It is accurate to a few units in the last place. The former quadrature lost up to 1e-6 at high loadings, where it took the isotherm as linear below 1e-10 P.
- Inside one IAST solve, a Redlich–Peterson spreading pressure is integrated from the last point it evaluated. The full quadrature is no longer redone at every Newton step. The result is the same to round-off.
- Perez 2019 A with Toth isotherms under IAST: 0.70 ms per residual evaluation instead of about 8.6 ms. One IAST solve with two Toth components: 5 µs instead of 47 µs. The loadings agree with the former code to 1e-13 relative in the usual range. (#162)

### Fixed
- `AddComponentToDeck` (Python `sim.add_component`) with a component the deck already has no longer changes the deck. It used to re-initialise every adsorbent and fill missing adsorbed-phase heat capacities and mass-transfer models, so a load → add → save round trip could change the saved deck. A new test checks that each documented no-op edit leaves the saved deck byte for byte the same on every bundled deck.

### Added — steps that end on a pressure
- A step can end when the pressure at a bed end reaches a set value (a blowdown or evacuation to a vacuum level, a pressurisation to the feed pressure), not after a fixed time. The new `StepEndCondition` on `Step` (`end_condition_`) has the bed end (`bottom` or `top`, its face pressure), the end pressure and the crossing direction (`auto`, `rising` or `falling`). The step time is then the step's maximum time. The solver finds the crossing with IDA's root finder, so the step ends at the crossing to the integrator's tolerance. Registry: `step[ID].end_condition.enabled|bed_end|direction|pressure`. Python: `sim.steps[...].end_on_pressure(pressure, location=, direction=, max_time=)`; `skarstrom.to_script` writes it.
- The step lengths and the cycle time are results: `StepEndPressure` (`sim.step_end_pressures()`, the CLI's `step_end_pressures`) has `duration` and `triggered`, and on a deck with an end condition the productivity, the production rate and the space-time yield divide by the measured cycle time.
- A deck carries the condition only when it is set, so decks without one save and load unchanged. The deck checks refuse an end pressure that is not positive and a step with an end pressure that has a connected stream. The forward cycle-sensitivity prototype refuses decks with an end pressure.

### Fixed — experimental data refused the reaction KPIs
- A dataset can now be bound to `conversion`, `selectivity`, `reaction_yield`, `space_time_yield` and `peak_temperature`, so measured conversion can be fitted with `calibrate`. Before, `sk.Observable("conversion", ...)` was accepted but the binding failed with "unknown KPI". The space-time yield takes the unit of the deck's basis (kg/(kg s) or kg/(m3 s)).
- The KPI names of the sensitivity outputs and of the experimental-data observables now come from one list (`KPIFields()`, `adsim/solver/kpi_history.h`), so they cannot differ again.

### Fixed — Halabi (2011) validation: early CO2 breakthrough documented
- The Halabi (2011) SE-SMR suite README now records why the sorption-enhanced runs break through early: the sorbent's low-pressure CO2 capacity (an input-data uncertainty), not the uptake rate or the engine. It lists the data that would allow the rows to be asserted. No engine change.

### Fixed — the cause of the WENO and van Leer stalls on steep reaction fronts
- The advection-schemes section of `numerics.md` explained the product ripples behind a fast reaction front, under WENO and van Leer, as different weights per component. That was wrong: the two schemes depend on cell differences only, so the reactant and the product get the same weights. The cause is a linear instability of the steady front. Linearised about the exponential reactant profile, the face value weights the downwind cell so much (w_d + |w_u| = 0.62 for van Leer and 0.52 for WENO, more than 1/2) that the advection of a perturbation is anti-dissipative. The reactant is damped by its sink, but the product has no sink, so its perturbations grow into a limit cycle that the integrator must resolve. `weno_scaled` stays near the linear weights there (0.495) and is still the scheme to use for a fast reaction. A new test, `ReactionFrontAdvection.LinearisedFaceIsAntiDissipativeOnTheSteadyFront`, checks this mechanism. No result changes.
- Under `weno` or `van_leer`, the hint of the `STEP_RETRIES` run-health warning now also suggests `settings.advection_scheme = weno_scaled` for a deck with a fast reaction.

### Changed — internal heat exchanger in structured layers
- Under local thermal non-equilibrium, a step's internal heat exchanger now puts all of its heat into the solid of a structured layer (monolith, laminate), as the column-wall flux already does: the exchanger surface is part of, or bonded to, the channel walls. Before, the gas took the open-frontal-area share. The bed balances, the logged medium duty (`StepHeatDuty::exchanger_heat_in`/`_out`) and the cycle energy balance's exchanger term change together. Packed beds keep the ε_b / (1 − ε_b) split, bit for bit, and runs under local thermal equilibrium do not change. No bundled deck has a structured layer with an exchanger, so no example result changes.

### Fixed — SUPERSATURATION fires in every run that condenses
- The `SUPERSATURATION` run-health check no longer fires for a component whose condensation is modelled (`condensation.holdup.enabled[...]` or `condensation.wall_film.enabled[...]` on for it). The hold-up and the wall film condense at a finite rate, so the gas passes saturation wherever liquid forms; the warning said "no liquid forms" in every condensing run, `Illustrative_Humid_DAC_TVSA_Holdup` included. Such a component is now judged on the relative saturation in the gas at the end of each step instead, against 1.05: a gas still supersaturated then means that the condensation rate does not keep up. Components whose condensation is not modelled, and decks with condensation off, are judged as before. The start-of-run warning skips the inlets and the initial gas of a condensing component in the same way.
- `sim.run_health().cycles` has the new measure `supersaturation_step_end`; `supersaturation_gas` and `supersaturation_wall` still cover every component.

### Fixed — registry defaults outside their own bounds
- The default of the `sips_2` isotherm parameter `B1` is now `3.6e-9` 1/Pa. The old value `3.6e-4` was a 1/bar number in a 1/Pa field, outside the bounds `1e-13`..`1e-5`.
- The constant axial dispersion, constant axial heat dispersion and constant internal and external heat transfer coefficients keep the default 0 (no dispersion, adiabatic wall). Their lower bound is now 0, so a new kind starts inside its bounds.
- A test checks that every kind parameter default lies within its own bounds.

### Fixed — humid Toth citation
- The docs and code comments for the `toth_humid` isotherm now credit the correct authors (Stampi-Bombelli, van der Spek and Mazzotti, *Adsorption* 26 (2020) 1183, doi:10.1007/s10450-020-00249-w) and the correct paper title.

### Fixed
- The reaction placeholder state (a rate expression evaluated outside a run) now takes the gas constant from `kIdealGasConstant` instead of a typed literal. The value is the same double, so results do not change.

### Changed — Python 3.10 is no longer supported
- The package now requires Python 3.11 or newer (`requires-python = ">=3.11"`). The release builds wheels for CPython 3.11–3.15 only, which cuts the files of each release from 31 to 26. CPython 3.10 is past end of life.

### Fixed — liquid decks: Jacobian activity floor and stored energy
- On a liquid deck, the banded Jacobian's floor for a reaction column with a negative power now uses the liquid equation of state: kMin v, the floor the residual clips the liquid concentration at. It used the gas law, kMin R T / P, which is about 1400 times larger at 1 bar and 298 K. Gas decks are unchanged.
- The stored energy of a liquid in the cycle energy balance (ENERGY_BALANCE) uses the exact enthalpy of the weakly compressible liquid, h = ∫Cp dT + v0 [(1 − aP T0)(P − P0) − bT (P − P0)² / 2]. The earlier form, v (1 − aP T)(P − P0), was first order only: a closed water bed heated by 20 K (115 bar) closed to 1.4e-4, and now closes to 1e-9. Gas decks are unchanged.

### Fixed — the CSS mass balance of trace solutes on liquid decks
- On a liquid deck, the per-component CSS mass balance (Mass Balance (Per-Component)) now tests a trace solute against its own scale. It skipped a component whose supply over the cycle was below 1e-12 of the moles fed, so a 1 ng/L solute was never tested and the solvent's balance alone declared CSS. Now a component with a trace reference mole fraction x_ref is skipped only below 1e-6 · x_ref · (the moles of all components fed), if that is smaller: the same floor as the run-health cycle balance. Gas decks, and liquid decks with trace scaling off, are unchanged, bit for bit.

### Added — experimental data can be bound to the liquid breakthrough KPIs
- A dataset can now be bound to `bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate`, so a calibration can fit them. Before, binding one was refused with "unknown KPI".

### Fixed — the cycle mole balance of trace solutes on liquid decks
- On a liquid deck, the per-component cycle mole balance (the `mass_balance_error` KPI diagnostic and `MASS_BALANCE_STUCK`) now checks a trace solute against its own scale. A component's balance is skipped as round-off when its supply is below 1e-12 of the column inventory. A 1 ng/L solute is far below that, so its balance was never computed. Now a component with a trace reference mole fraction x_ref is skipped only below 1e-6 · x_ref · (the moles of all components that entered over the cycle), if that is smaller. Gas decks, and liquid decks with trace scaling off, are unchanged, bit for bit.

### Added — reorder the components and choose the solvent
- `sim.edit.move_component(name, index)` moves a component to another position of the component list, and `sim.edit.set_solvent(name)` makes a component the solvent (the first component) of a liquid deck (`MoveComponent` and `SetSolvent` in `deck_edit.h`). Every setting of each component is kept, because the deck stores them by name; the KPI configuration follows the new order. A user component cannot become the solvent, and `set_solvent` is refused on a gas deck.

### Added — liquid breakthrough KPIs as outputs
- `bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate` are first-class KPIs: they are in `sensitivity::KPINames()` (so study outputs such as `Component.bv50`), in the optimiser (`KPIType::BED_VOLUMES_TREATED`, `BV10`, `BV50`, `CARBON_USE_RATE`, appended at the end; objectives and constraints by name in Python) and in `ComputeKPIRMSE` (`KPIVariableType`). `kpis.csv` gains four columns, appended after the existing KPI columns and before the reaction and diagnostic columns; they are empty on a gas deck. `trapezoid_bed_volumes_treated` stays a diagnostic.
- `sk.ValveStream(..., law="liquid_isa")` sets the valve flow law in the Python builder; `sk.to_script` writes it.

### Fixed — trace-solute equation on the equation-of-state page
- `docs/equation-of-state.md` had TAB and BEL characters where `\thinspace`, `\text`, `\approx` and `\times` belong, so the math in the "Trace solutes" paragraph rendered wrong. The LaTeX is restored. A new docs check (`scripts/docs/check_control_chars.py`, part of the "Docs checks" action) fails on control characters in `docs/**/*.md` and `AGENTS.md`.

### Fixed — cyclic steady state of trace solutes on liquid decks
- On a liquid deck, the CSS state test (`css.state_tolerance`) now measures each trace component's end-of-cycle change against its own scale: its mole fraction against its largest inlet or initial mole fraction, and its loadings against the loading in equilibrium with that. Before, mole fractions had weight 1 and loadings the total loading, so a 1 ng/L solute looked converged at the first cycle. Now a 1 ng/L and a 1 mg/L feed reach CSS at the same cycle. The Newton–Krylov acceleration uses the same weights. Gas decks are unchanged, bit for bit.

### Added — liquid decks: user components, trace solutes and mass units
- User components on liquid decks: solutes that the component table does not have (PFAS, phenol, dyes), with a molar mass, an optional formula, and a molar volume or a constant diffusivity (`sim.add_user_component`, `sim.edit.edit_user_component`, `fluid.user_component[<name>].*`; `DefineUserComponent` and `EditUserComponent` in `deck_edit.h`). The fluid is cereal version 8; older decks load with none.
- `fluid.solute_diffusivity[<component>]`: a constant diffusivity in the solvent that replaces Wilke–Chang for any component of a liquid deck.
- Trace solutes: a liquid deck scales the absolute tolerances of each component's mole fraction and loadings to its largest inlet or initial mole fraction (`settings.trace_tolerance_factor`, default 1e-4; `fluid.component_abstol[<component>]` overrides). Gas decks keep the scalar tolerances, bit for bit.
- Mass-concentration units (g/L, mg/L, ug/L, ng/L) for the inlet and initial compositions of a liquid deck, converted at the EOS reference state; the unit category `mass_concentration`; the series `mass_concentration` and `mass_loading` on liquid decks.

### Added — liquid valves, pumps and breakthrough KPIs
- A valve law, `endpoint[ID].valve.law` (`linear`, the default, or `liquid_isa`). The `liquid_isa` law is the ISA (IEC 60534) flow of an incompressible liquid, Q = N Cv f(dp) / sqrt(SG p_u), with the specific gravity from the liquid EOS at the upstream state and the square root smoothed over 10 Pa (with a check valve, no reverse flow and a continuous slope at zero). Build op `set_valve_law`, kinds `build_kinds()["valve_law"]`.
- A liquid pump, pump kind `liquid_pump` (`PumpType::LIQUID_PUMP`): the power W = Q dp / eta with Q from the liquid EOS at the suction state and the pressure rise smoothed to zero, so there is no power without a rise. It logs the power of a set-flow stream or a pressure end; it does not heat the liquid.
- Breakthrough KPIs of a liquid deck: `bed_volumes_treated` (with `trapezoid_bed_volumes_treated`), `bv10`, `bv50` and `carbon_use_rate`, and the KPI setting `kpi.breakthrough_fraction` (default 0.1). They are NaN on a gas deck.

### Changed — liquid deck checks
- A liquid deck accepts a valve on the `liquid_isa` law and a liquid pump on a set-flow stream or a pressure end. It refuses the `linear` valve law, the compressor and the vacuum pump; a gas deck refuses `liquid_isa` and the liquid pump. A stream driven by a pump power stays refused on a liquid deck.
- The Valve class is at cereal version 3 (older decks load the `linear` law) and the KPI configuration at version 5 (older decks load the default breakthrough fraction).

### Changed — Fernandez 2015 stability map runs one test per point
- The dry stability-map case of the Fernandez 2015 paper suite (`RFR_Stability_Dry`) is split into one test per map point (`Fernandez2015StabilityDryPoint`, 14 tests) and a cheap aggregate test (`Fernandez2015StabilityDry.Classification`) that reads the point results and keeps the same classification bound (at most 3 of 14 misclassified) and the same validation report. ctest runs the points in parallel, and each stays well under the per-test limit. Physics, deck, numerics and switching times are unchanged.

### Fixed — liquid-property header check compares numbers, not text
- `scripts/gen_liquid_properties.py --check` now compares the committed header with the regenerated one token by token. Text must be identical. Numbers must agree to a relative tolerance of 1e-5 (absolute floor 1e-12). A last-digit rounding flip of a fitted coefficient between runners no longer fails the check. A missing or extra fluid, a changed list length or a changed comment still fails, and the differences are printed. The generated header is unchanged.

### Added — liquid decks: reactions, IAST, capacity factors and Freundlich in concentration
- The isotherm kind `freundlich_c`, q = K_f c^n (with c = P y / (R T) on a gas and x C on a liquid), with IAST over it. `isofit::ConcentrationBasisPoints` turns concentration data into fitter points for the kinds a liquid accepts.
- On a liquid deck (`fluid.phase = liquid`): reactions on the concentration basis, with a Thiele effectiveness that leaves out the Knudsen term and a Kirchhoff heat of reaction on the solvent's liquid heat capacity; the IAST mixing rule on the concentration basis; and the slope and secant capacity factors of the mass-transfer resistances. The deck checks still refuse the partial-pressure rate basis, the dusty-gas effectiveness and Knudsen diffusion on a liquid.
- A solver-log warning for each step of a liquid deck that closes both bed ends and heats the bed. It gives the pressure rise, dP = (aP / bT) dT.

### Changed — KPIs of a liquid deck
- The column inventory, the stored energy and the boundary flows rebuilt from the logged state use the liquid equation of state on a liquid deck.

### Added — liquid fluid phase
- `fluid.phase` (`gas`, the default, or `liquid`). A liquid deck uses a weakly compressible liquid equation of state, v = v0 [1 + aP (T - T0) - bT (P - P0)], in the balances, the boundary conditions and the initial state, in place of the ideal-gas law. Its constants are fluid parameters (`fluid.liquid_reference_temperature`, `fluid.liquid_reference_pressure`, `fluid.liquid_molar_volume`, `fluid.liquid_expansivity`, `fluid.liquid_compressibility`); 0 takes them from the liquid data of the solvent, the first component.
- On a liquid deck the heat capacity, viscosity and thermal conductivity are the solvent's liquid values, and the diffusivity is Wilke–Chang (`fluid.liquid_association_factor`, `fluid.solute_molar_volume[<component>]`).
- On a liquid deck the `henry`, `sips`, `sips_2`, `toth`, `toth_2` and `redlich_peterson` isotherms read the concentration x_i C in place of the partial pressure, so their affinity is per concentration. The deck checks refuse the kinds that read a partial pressure or a vapour state, IAST, isotherm heats, `isosteric_rt`, Knudsen and isotherm capacity factors in the mass transfer, reactions, valves, pumps and compressors, and condensation. The solver log warns when a liquid deck uses a gas heat-transfer correlation.

### Changed — equation of state
- The Fluid class is at cereal version 7. Older decks load as a gas.

### Changed — liquid compressibility and expansivity fits
- The generated saturated-liquid isothermal compressibility β_T and isobaric expansivity α_P (`adsim/objects/liquid_properties.gen.h`, `LiquidCompressibility`, `LiquidExpansivity`) are now fits of ln β_T (degree 6) and ln α_P (degree 12) to CoolProp's saturated-liquid values, with the same accessor signatures. For water the maximum relative error of β_T falls from 16 % to 0.07 % (11 % to 0.03 % at 298 K), and α_P is no longer 20 % low at 298 K (the derivative of the density ancillary): it is within 0.9 % of CoolProp where α_P is at least 2 % of its maximum (water: T ≥ 283.5 K). The pressure rise α_P/β_T of a closed heated water bed at 298 K is 5.7 bar/K, within 0.5 % of CoolProp. `max_rel_error` has a sixth entry for α_P. Nothing in the solver reads these values yet, so no results change.

### Added — test reference for the effectiveness factor
- A test-support reference solver for the steady, isothermal catalyst pellet with the full dusty-gas model (`core/test/fixtures/pellet_reference.h`): finite volumes on a graded grid, Newton with continuation, Richardson extrapolation, every reaction of the solid at once, with the full, isobaric and B0 = 0 transport variants. It is not part of the library. Tests check it against the closed-form first-order effectiveness of each shape, its mass closure and the `thiele` mode for linear kinetics.
- docs/reactions.md, "Accuracy of the effectiveness models": the error of `thiele`, `thiele` with the Bosanquet diffusivity and `dusty_gas` against the reference over four reaction sets, five pore radii, three pressures, four compositions, five moduli and three shapes. The slow test `PelletReferenceMap.FullGrid` writes the raw grid.

### Added — cycle energy balance
- The engine now closes the cycle energy balance of the column (bed plus wall), beside the cycle mole balance. It compares the enthalpy that the endpoints carry in and out (relative to 298.15 K, with the energy balance's gas heat capacity), the heat that the column exchanges (energy sources, the heating medium's jacket and internal exchanger, the surroundings, conduction through the wall ends) and the heats of adsorption and condensation released in the column, against the change of the energy stored in the gas, the solid, the adsorbed phase, the wall and the liquid (wall film and hold-up). The time integrals are new KPI quadratures; the trapezoid over the logged endpoint samples is kept beside them. The energy balances are solved in temperature form, so the closure measures how far the discretised balances are from conserving energy: it falls with the grid, and a heat source that the closure does not see keeps it open.
- New KPI fields, the same on every record of a cycle: `energy_balance_error` and `trapezoid_energy_balance_error` [-], and the terms `energy_in`, `energy_out`, `heat_exchanged`, `energy_conversion` and `energy_stored_change` [J]. They are NaN without the KPI quadratures, in an isothermal run and for a deck with reactions (the heat of reaction needs formation enthalpies). In C++, `ComputeCycleEnergyBalance` (kpi_history.h) gives the terms in detail, and `StepBalance` (kpi_quadrature.h) the terms of each step.
- New run-health warning `ENERGY_BALANCE` (`settings.warn_energy_balance`): the cycle energy balance stays above 1 % for five cycles and no longer falls while the end-of-cycle state has settled (the rule of `MASS_BALANCE_STUCK`). `sim.run_health().cycles` has `energy_balance_error`.
- Python: the new KPI fields and `sim.settings.warn_energy_balance`.

### Changed — deck format
- `WarningSettings` is now cereal version 8 (the energy-balance warning switch). Older decks load with the warning on. Every saved deck carries the new field; no result of an existing deck changes.

### Changed — one equation-of-state object for the balances
- The ideal-gas law of the overall and component balances, the energy
  balance's pressure-work term and the concentration isotherms now comes from
  one equation-of-state object, `IdealGasEOS`
  (`core/include/adsim/equations/equation_of_state.h`): the concentration
  C(T, P), d ln C / dP, -d ln C / dT, the pressure-work coefficient and the
  face-to-cell concentration ratio of the fluxes. This prepares for a second
  EOS. No result changes: every expression keeps its order of operations, so
  the results are the same to the last bit. The docs list what a second EOS
  must give ("The EOS object and what a second EOS must give").

### Added — dusty-gas effectiveness factor
- New effectiveness mode `dusty_gas` (`EffectivenessMode::DustyGas = 2`; Python `rx.set_effectiveness("dusty_gas", key_component=...)`). The effective diffusivity of the key reactant comes from the dusty-gas model (molecular, Knudsen and viscous flux) along the real composition path inside the particle: with the flux ratios N_j = (nu_j / nu_A) N_A of one reaction, the path dp_i/dp_A = H_i / H_A is integrated with fixed-step RK4 from the surface state, together with the generalised modulus phi = L R_A,s / sqrt(2 integral D_eff,A R_A dC_A). It removes the equal-diffusivity, equimolar assumption of `thiele`. Limitations: isothermal particle, one mean pore radius, no surface diffusion, no binary friction model, each reaction treated alone (a deck warning names reactions of one solid that share components).
- New solid leaves `adsorbent[ID].pore_structure.tortuosity` (default 3) and `adsorbent[ID].pore_structure.permeability` (effective B0 in m2; default 0 = (eps_p / tau) r^2 / 8), shown while a reaction of the solid uses `dusty_gas`. New reaction leaf `adsorbent[ID].reaction[ID].viscous_flow` (default on; off is the isobaric limit). The first switch to `dusty_gas` sets a pore radius of 10 nm on a solid without one. New deck errors: a `dusty_gas` reaction without a key reactant or a pore radius, a negative or non-finite permeability, a component without a molar mass or Lennard-Jones parameters. New deck warnings: shared components, mixed `viscous_flow` on one solid, and an isobaric reaction where B0 P / (mu D_K) > 1.
- PoreStructure cereal version 2 and EffectivenessModel cereal version 2; older decks load with the defaults and run bit-identically. An older engine reads the mode `dusty_gas` as unknown and runs the constant effectiveness factor (default 1) without an error.

### Changed — Thiele effectiveness takes the shape of the layer
- The `thiele` effectiveness factor now uses the particle shape of the cell's layer, on the Aris length L = V_p / S_x: a sphere (L = R/3, as before), a cylinder (L = R/2, eta = I1(2 phi) / (phi I0(2 phi))) or, in a monolith or laminate, a slab of the layer's diffusion length (eta = tanh(phi) / phi). Results in layers of packed spheres are unchanged bit for bit; layers of packed cylinders and structured layers change.
- A rate that reads the loading (`q_<C>`, `theta_<C>`, `theta_free`) can no longer take the `thiele` effectiveness (an edit refusal, and a deck error); it keeps `constant`, as a reaction with an adsorbed species already did.

### Added — validation: steam regeneration and condensation on the solid
- New paper validation `core/test/papers/ferru_2026/` (Ferru, Antunes Morgado, Bardow, Mazzotti, *Chem. Eng. J.* 535 (2026) 175574, doi:10.1016/j.cej.2026.175574). It is a model-to-model comparison: every reference value is the paper's own simulation. The condensation model (the immobile liquid hold-up on the solid) is not validated against measured in-bed condensation, because no open dataset with measured in-bed condensate is known.
- What the comparison shows: steam onto a cold amine-alumina monolith above the paper's condensation threshold leaves a persistent condensate film of 5.8 % of the solid pore volume (paper: about 6 %), with the bed behind the front at the saturation temperature (57.80 °C, paper 57.8 °C) and a CO₂ pulse of 163 mbar (paper: about 160). Below the threshold no condensate is left, as in the paper.
- What it does not show: the paper's transient condensate pulse below the threshold, and the full steam-heated cycle's CO₂. The engine has no CATSO isotherm (#164): with WADST the CO₂ stays on the sorbent under steam, and with the dry Toth site the CO₂ is 31 % low while the water loss agrees.
- New page *Steam regeneration* (`docs/steam-regeneration-validation.md`).

### Fixed — merged adsorbent library out of date
- Regenerated `data/adsorbents/library.merged.json` so it carries the `Pore_Structure` block of the serialised adsorbent (cereal class version 6). The "Docs and generated pages" check passes again.

### Changed — validation: the Fernández 2015 reverse-flow cases are grid-converged
- The reverse-flow cases of `core/test/papers/fernandez_2015/` and the example deck `Fernandez2015_RFR_Dry` now use the `weno_scaled` advection scheme on 64 cells (they used Upwind). The result is grid-converged within about 7 K of peak; Upwind on 64 cells was 40–130 K low.
- With the numerical dispersion removed, the agreement with the measured profiles is better for Fig. 4a (45.8 → 31.6 K RMSE) and worse for the other cases (Fig. 3a 20.2 → 33.8 K, Fig. 3b 53.8 → 108.9 K, Fig. 4b 44.7 → 64.1 K, wet Fig. 6b 92.7 → 148.4 K). The stability map classifies 11 of 14 experiments correctly (was 12). The bounds are reset to these values. The README states that the earlier agreement was partly numerical, and it attributes the remaining gap to the model-form gaps already listed (the tube estimate, the transport closures, the film mass transfer).
- The wet case no longer needs its `MASS_BALANCE_STUCK` exception. It switches off `SUPERSATURATION` instead: the paper's feed (37000 ppm H₂O at 20 °C) is above saturation as printed.

### Fixed — liquid-property header check no longer depends on the runner
- `scripts/gen_liquid_properties.py` writes the fitted polynomial coefficients with 6 significant digits (it was 10). The change of the values is about 5e-7 (relative), far below the recorded fit errors (at least 9e-5). The 10th digit changed with the numpy and BLAS build, so `--check` failed on some runners. The CI step also sets `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`.

### Added — Knudsen diffusion in the Thiele effectiveness factor
- New adsorbent leaf `adsorbent[ID].pore_structure.pore_radius` (m, default 0 = not set; Python `adsorbent.pore_structure.pore_radius`, or `pore_radius=` in `add_adsorbent`). When it is above 0, the diffusivity of the key reactant in the Thiele modulus is the Bosanquet mean of the Knudsen and molecular values, 1/D = 1/D_K + 1/D_m with D_K = (2/3) r sqrt(8 R T / (pi M)), in each cell. Pores of 5–50 nm are partly Knudsen, so the molecular value alone gives an effectiveness factor that is too high. Unset, results are identical to before. A negative pore radius is a deck error.
- Adsorbent cereal version 6 (new `Pore_Structure` entry); an older engine ignores the new key.

### Fixed — the cycle mole balance of a reaction product fed only as a trace
- The per-component cycle mole balance now divides by what the cycle supplied of the component: the moles that entered plus the moles the reactions made. Before, it divided by the moles that entered alone. A product fed only as a trace (for example the 1 ppm CO₂ seed of the reverse-flow combustion decks) was measured against the trace, so the small quadrature error of its generation read about a thousand times too large. It raised a false `MASS_BALANCE_STUCK` warning, and the **Mass Balance (Per-Component)** CSS test could not pass. This applies to the `mass_balance_error` KPI diagnostics, to `MASS_BALANCE_STUCK` and to the CSS test. A reactant's scale stays its inflow. A product that is never fed now gets a balance (it was skipped).

### Added — validation of reactions of the adsorbed phase: CO2 capture and methanation on a dual-function material
- Paper validation of Dolat et al. (2025), cyclic CO2 capture and methanation on a NiRu-Ca/Al dual-function material. The paper's coverage kinetics are reactions with adsorbed species on a solid with inert isotherms, and the per-step reaction scope switches them by step. The suite compares the model with the authors' measured data: the CO2 breakthrough at 380 C, and the CH4, H2O and CO2 outlet of the hydrogenation step at 220, 300 and 380 C. It also compares the coverage at the start of hydrogenation with the paper's purge model (`core/test/papers/dolat_2025/`, the validation page).
- Example deck `Dolat2025_DFM_Cycle`: the chained adsorption, purge and hydrogenation cycle at 380 C, with the kinetic constants and a temperature-dependent capacity as user variables.

### Added — dusty-gas model kernel
- `adsim/equations/dusty_gas.h`: a header-only kernel for the dusty-gas model of a multicomponent ideal gas in a porous solid (Knudsen, molecular and viscous transport). It gives partial-pressure gradients from fluxes, fluxes from gradients, the flux-ratio coefficients for a reacting particle, and the Knudsen diffusivity. It has an isobaric limit. Nothing in the solver calls it yet.

### Fixed — rate-model entries of a reaction-only loading
- The parameter registry no longer lists `adsorbent[ID].kinetics[C].*` for a reaction-only loading (an `inert` isotherm whose adsorbed species a reaction of the solid names). The engine ignores that rate model, and the deck view already hid these entries. The registry and the deck view now agree, and the entries no longer appear in `skarstrom params`, sweeps or `--set` (#370).

### Fixed — generated liquid-property header is platform independent
- `scripts/gen_liquid_properties.py` no longer writes round-off. The recorded fit errors are rounded to 3 significant digits and floored at 1e-9, and the Vogel constant `C` is 0 when its search ends at the lower limit (it was about 1e-13 and changed with the BLAS path). `--check` gives the same result on every runner. The data are the same to the printed digits.

### Added — condensation on the solid (liquid hold-up)
- One component can condense on the solid as an immobile liquid hold-up per m³ of bed (`condensation.holdup.enabled[Component]`, off by default). The hold-up of each packed cell is a new differential unknown, logged as the bulk series `liquid_holdup`, with the initial value `initial.liquid_holdup`. It uses the wall film's rate law and smooth switch, with the film coefficient `k_c = f_c Sh D / l` (l = d_p packed, the hydraulic diameter structured) over the gas–solid area `a_v`, and the supersaturation at the solid temperature (`condensation.holdup.rate_multiplier`, `condensation.holdup.evaporation_holdup`). The hold-up takes its moles from the gas of its cell (component and overall balances; with the wall film on as well the two sinks add), releases the latent heat in the bed (LTE) or on the solid (LTNE), and adds the liquid heat capacity there. The KPI and cycle mole balances count it, and CSS acceleration moves it with the other slow fields. It does not drain, reduce the gas void, block adsorption or dissolve gases; the isotherms read the adsorbed loading only. Not validated against measured in-bed condensation.
- New run-health warning `LIQUID_HOLDUP` (`settings.warn_liquid_holdup`): the hold-up passes `condensation.holdup.max_holdup` (0 = auto, the pore volume the adsorbed phase does not fill), or the liquid fills more than 1 % of the bed's void. `sim.run_health().cycles` has `liquid_holdup_ratio` and `liquid_volume_fraction`.
- Python: `sim.condensation.holdup` (`enabled[...]`, `rate_multiplier`, `evaporation_holdup`, `max_holdup`), `sim.initial_conditions.liquid_holdup` and `sim.settings.warn_liquid_holdup`.
- New example deck `Illustrative_Humid_DAC_TVSA_Holdup`: the humid DAC TVSA cycle with a chilled-water (8 °C) adsorption step and water condensing on the solid (the wall film off): the hold-up builds to about 35 mol/m³ near the feed end during adsorption and evaporates on heating.
- Deck checks refuse a second condensing component, a component without a saturation curve or liquid data, a wall film and a hold-up on different components, a non-positive rate multiplier or evaporation hold-up, and a negative maximum or initial hold-up.

### Changed — deck format
- `Fluid` is now cereal version 6, `InitialConditions` version 5 and `WarningSettings` version 7 (the hold-up settings and its warning switch). Older decks load with the hold-up off and the warning on. Every saved deck carries the new fields; no result of an existing deck changes.

### Fixed — expression rates that read a component outside the stoichiometry
- An `expression` reaction rate can name `p_<C>`, `c_<C>` or `y_<C>` of a deck component that is not in the reaction's stoichiometry, for example a rate proportional to `c_Hydrogen` for `CarbonDioxide* -> CarbonDioxide`. Setting or loading such a formula used to fail with "Unexpected token", although a run binds every component of the gas. The parse check outside a run now binds the gas names the formula uses. A name that is not a component of the deck is a deck error, and the component cannot be removed while a formula reads it (#366).

### Added — advection scheme for steep reaction fronts
- New advection scheme `weno_scaled` (`AdvectionScheme::WENOScaled`,
  deck value 3): WENO whose ε is relative to the scale of the profile, so the
  weights stay near the dissipative linear weights where a profile is nearly
  flat. On a steep reaction front, WENO and van Leer leave undamped ripples on
  the products and can stall with "too much work" (#356). WENOScaled runs such a
  front in about 2 times the steps of Upwind (WENO: 66 times) and runs
  `Fernandez2015_RFR_Dry` on 32, 64 and 128 cells. It overshoots a moderate
  step front by about 5 % of the jump. The default stays WENO, and no existing
  deck changes. Select it with `settings.advection_scheme = "weno_scaled"`.

### Added — condensation on the wall (static liquid film)
- One component can condense on the inner column wall as a static liquid film (`condensation.wall_film.enabled[Component]`, off by default). The film hold-up per m² of wall is a new differential unknown, logged as the bulk series `wall_liquid_film`, with the initial value `initial.wall_liquid_film`. The rate is the Chilton–Colburn analogy on the bed-to-wall heat-transfer coefficient times the supersaturation at the wall temperature, with a smooth switch that allows evaporation only while a film is present (`condensation.wall_film.rate_multiplier`, `condensation.wall_film.evaporation_holdup`). The film takes its moles from the gas of the adjacent cell (component and overall balances), releases the latent heat of the vapour-pressure curve into the wall, and adds its liquid heat capacity to the wall. The KPI and cycle mole balances count the film, and CSS acceleration moves it with the other slow fields. The film does not drain, does not reduce the gas void and does not conduct heat; other gases do not dissolve in it.
- Python: `sim.condensation.wall_film` (`enabled[...]`, `rate_multiplier`, `evaporation_holdup`) and `sim.initial_conditions.wall_liquid_film`.
- New example deck `Illustrative_Humid_DAC_TVSA_Wall_Film`: the humid DAC TVSA cycle with water condensing on the cold wall in the cooling step.
- Deck checks refuse a second condensing component, a component without a saturation curve or liquid data, and a non-positive rate multiplier or evaporation hold-up.

### Changed — deck format
- `Fluid` is now cereal version 5 and `InitialConditions` version 4 (the wall film settings). Older decks load with the film off. Every saved deck carries the new fields; no result of an existing deck changes.

### Added — per-step scope of reactions
- A reaction can run in some steps of the cycle only. `StepScope::All` (the default) keeps it active in every step; `StepScope::Listed` activates it in the steps whose IDs are in `Reaction::steps_`. Outside its scope a reaction has rate 0 for every rate kind, so it adds no generation, heat or loading source there; the logged rate is 0. A cycle can now switch rate expressions by step, for example CO2 uptake in adsorption only and a hydrogen-assisted release in the hydrogenation step only.
- Edit cascades `SetReactionStepScope` and `SetReactionStepActive`. `RemoveStep` drops the step's ID from every scope, `DuplicateStep` adds the copy wherever the original is listed, and `MoveStep` or a rename change nothing because scopes hold step IDs.
- A new deck warning for a reaction that is listed in no step. The deck view gives each reaction `step_scope` (`"all"` or `"listed"`) and `steps` (step IDs).
- Python: `reaction.set_steps(["Adsorption", ...])` (names, IDs or step objects; `None` for every step), `reaction.steps`, `sim.edit.set_reaction_step_scope` and `set_reaction_step_active`; `to_script` and `describe()` include the scope.

### Changed — deck format
- `Reaction` archive version 2 adds `Step_Scope` and `Steps`. Older decks load with every step. An older engine drops the scope and runs the reaction in every step.

### Added — reactions on the adsorbed phase
- A reaction can consume and produce the adsorbed phase of its own solid: a species key `"<Component>*"` (for example `"CarbonDioxide*"`) in the stoichiometry is a source `R` in the solid's loading balance, `dq/dt = J + R`. The gas source of a component is now its net generation over both phases, so the reaction KPIs, the reaction generation and the mass-balance CSS tests count what the reactions put on the solid.
- A pair with an inert isotherm that a reaction names is a reaction-only loading: an unknown with no transfer flux. With another isotherm the transfer flux and the reaction add.
- The rate kinds read the coverage `theta = q / q_ref` as the activity of an adsorbed species. The `expression` kind binds `q_<C>`, `theta_<C>` and `theta_free` for the solid's adsorbed species.
- Reference capacities `adsorbent[ID].reference_capacity[C]` (mol/kg, tunable), seeded when the first reaction of the solid names the species and removed with the last one.
- The heat of adsorption multiplies the transfer flux only, so a reaction on the adsorbed phase is not charged it twice. Under `kirchhoff` an adsorbed species takes the adsorbed-phase heat capacity.
- A reaction with an adsorbed species takes a constant effectiveness only. New deck checks (adsorbed species of an absent component, Thiele, non-positive reference capacity, an expression naming an absent adsorbed species) and a warning for parallel adsorption paths.
- `SetStoichiometricCoefficient(..., Phase)`; the deck view writes each entry's `phase`. The run logs `"<C> Reaction Loading Source (<solid>)"`.
- Python: `"<C>*"` keys in `add_reaction` and `set_stoichiometry`, `sim.edit.set_stoichiometric_coefficient(..., phase="adsorbed")`, `adsorbent.reference_capacity[...]`, `sim.coverage(adsorbent, component)`; `to_script` and `describe()` include them.

### Changed — deck format
- `ReactionSource` archive version 2 stores the reference capacities; a stoichiometry entry may have `Phase` 1 (adsorbed). Older decks load unchanged. An older engine refuses a deck with an adsorbed entry.

### Fixed — van Leer: Newton failures on fast reaction fronts
- The van Leer limiter is now smooth for differences below 10⁻⁶, a hundred
  times the absolute tolerance of a mole fraction (the ratio's δ is 10⁻¹²,
  was 10⁻²⁴). Before, trace components (a 1 ppm product, the reactant slip
  behind a fast reaction front) toggled the limiter's kink between Newton
  iterations: a reverse-flow catalytic combustor (`Fernandez2015_RFR_Dry`
  under van Leer) took 730 Newton convergence failures in 6 cycles, and now
  takes 6 (Upwind: 3). No bundled deck uses van Leer, so no example result
  changes. This does not cure the stall of #348: on a steep reaction front
  WENO and van Leer still take 20 to 60 times the steps of Upwind, from
  ripples on the product behind the front (#356).

### Added — liquid film and dispersion correlations
- Packed-bed film correlation `wilson_geankoplis` (Wilson and Geankoplis 1966) and axial dispersion kind `chung_wen` (Chung and Wen 1968), the standard liquid-phase correlations. Valid choices on any deck; no default changes.
- `WilkeChangDiffusivity` (Wilke and Chang 1955), a pure function for the diffusivity of a solute in a liquid. The solver does not call it yet.

### Added — validation: steam-assisted TVSA for direct air capture
- New paper validation `core/test/papers/stampi_bombelli_2020/` (Stampi-Bombelli, van der Spek, Mazzotti, *Adsorption* 26 (2020) 1183–1197, doi:10.1007/s10450-020-00249-w, with its correction doi:10.1007/s10450-021-00351-7). It is the first validation of a steam purge and of the humid Toth and GAB isotherms in a cycle: a four-step temperature–vacuum swing cycle on APDES-NFC with (cycle A) and without (cycle B) a steam purge at 50 mbar. The cases compare the CO₂ capacity reached at the column exit, the heating-step criteria and the paper's comparison of the peak production and specific thermal energy of the two cycles. The steam step stays below water saturation, so the `SUPERSATURATION` check is silent there.

### Added — liquid properties and latent heat of vaporisation
- `adsim/objects/liquid_properties.h` has the latent heat of vaporisation (`LatentHeatOfVaporisation`, `DLogSaturationPressureDT`: Clausius–Clapeyron on the existing vapour-pressure ancillary, analytic) and saturated-liquid properties of the table components that have a saturation curve (molar volume, expansivity, compressibility, heat capacity, viscosity, thermal conductivity). The data are generated by `scripts/gen_liquid_properties.py` from CoolProp. No solver path uses them yet, and no result changes.

### Added — reaction KPIs as sensitivity outputs
- `sensitivity::KPINames()` and `skarstrom.sensitivity.kpi_names()` list `conversion`, `selectivity`, `reaction_yield`, `space_time_yield` and `peak_temperature`. A study can watch them as `Component.kpi` outputs (`--output Butane.conversion`). The value is the `KPIRecord` field of that component: conversion and peak temperature on the key reactant, selectivity, yield and space-time yield on each product of the deck's reaction KPI configuration. Any other component gives NaN, as does a deck without reactions. The default outputs do not change.

### Added — Python: monolith and laminate layers
- `Layer.set_kind("packed" | "monolith" | "laminate", channel_shape=, **geometry)`, `Layer.set_channel_shape("square" | "circular")` and the `kind=` and `channel_shape=` arguments of `Simulation.add_layer` set what a layer is packed with. They wrap the engine's `SetLayerKind` and `SetChannelShape`.
- `Layer` declares the structured-geometry fields with their units: `channel_shape`, `cell_density`, `wall_thickness`, `sheet_thickness`, `gap`, `washcoat_thickness` and `entrance_effects`.
- `build_kinds()` lists the `layer` and `channel_shape` kinds, and `describe()` gives each layer's `kind` and `channel_shape`.
- `to_script` writes a structured layer: a packed `add_layer(...)` with the packed-bed values that the layer keeps, then `set_kind(...)` with the geometry. Structured decks round-trip.
- Example deck `Fernandez2015_RFR_Dry`: the bench reverse-flow reactor of Fernández et al. (2015) at Fig. 4b, with three monolith layers.

### Added — validation: reverse-flow catalytic oxidation of lean methane
- New paper validation `core/test/papers/fernandez_2015/` (Fernández, Marín, Díez, Ordóñez, *Fuel Processing Technology* 133 (2015) 202–209, doi:10.1016/j.fuproc.2015.02.005). It is the first validation of the reaction models against measurements. The cases are the isothermal light-off of the Pd/Al₂O₃ monolith catalyst (Fig. 2), the mid-cycle temperature profiles of the bench reverse-flow reactor (Figs. 3, 4, 6b) and the ignition/extinction map (Fig. 7a). The digitised curves are in `core/data/fernandez_2015/`.
- Example deck `Fernandez2015_LightOff` (a steady isothermal catalytic bed).

### Changed — heat of reaction is tunable
- `adsorbent[ID].reaction[ID].heat_of_reaction` is now a tunable parameter, so parametric studies, sensitivity analysis and optimisation can vary it.

## [0.18.0] — 2026-11-27

### Added — edit cascades for reactions
- `adsim/objects/deck_edit.h` has edit cascades for the reactions of a solid: `AddReaction`, `RemoveReaction`, `RenameReaction`, `SetReactionKind`, `SetStoichiometricCoefficient` (one stoichiometry entry at a time; 0 removes it), `SetReactionBasis`, `SetReactionEffectiveness`, `AddReactionDenominator`, `RemoveReactionDenominator`, `AddReactionAdsorptionTerm` and `RemoveReactionAdsorptionTerm`. Each takes simple arguments and refuses bad input with a message, leaving the deck unchanged. Python: the matching `sim.edit.*` methods.

## [0.17.0] — 2026-11-20

### Added — bed-to-wall heat transfer: Li–Finlayson and Martin–Nilles
- Two new packed-bed internal (bed-to-wall) heat transfer kinds, `li_finlayson` and `martin_nilles`. Each gives the wall coefficient h_w of a 2-D model and lumps it into the 1-D h_i with the bed radial conductivity, as `dixon` does (1/h_i = 1/h_w + D/(6 k_e) (Bi + 3)/(Bi + 4)). `li_finlayson`: h_w d_p/k_g = 0.17 Re^0.79 (spheres) or 0.16 Re^0.93 (cylinders, from the layer's particle shape), with Dixon's k_e; it has no stagnant term, so h_i = 0 in still gas. `martin_nilles`: Nu_w = (1.3 + 5 d_p/D) k_0/k_g + 0.19 Re^0.75 Pr^(1/3), with the Zehner–Schlünder k_0 and k_e = k_0 + k_g Re Pr / K_r. The deck checks refuse both on structured layers.

### Changed — the `dixon` lumping is a shared step
- The 1-D lumping of `dixon` is now a shared function (`LumpedWallHeatTransferCoefficient`), with Dixon's wall coefficient and radial conductivity as separate functions. `dixon` decks load unchanged and give the same results, bit for bit.

### Added — axial heat dispersion as a stagnant term plus a dynamic term
- Two new packed-bed heat dispersion kinds, `krupiczka` and `zehner_schlunder`: lambda = k0 + c k_g Pr Re. The kind chooses the stagnant term k0: the Krupiczka-type term of Yagi and Kunii's correlation, or Zehner–Schlünder (Zehner and Schlünder 1970, shape factor C = 1.25). The new parameter `dynamic_coefficient` gives c. Literature values: 0.75 Yagi–Kunii (default of `krupiczka`), 0.5 Wakao–Kaguei (default of `zehner_schlunder`), 1/K_ax Bauer–Schlünder. The Zehner–Schlünder term is also available to other correlations as `ZehnerSchlunderConductivityRatio`; near kappa = B it uses a series form instead of the closed form.

### Changed — `yagi_kunii` heat dispersion is legacy
- `yagi_kunii` is `krupiczka` at `dynamic_coefficient` 0.75. Decks that use it load and give the same results, bit for bit. The builder still accepts it, but the kind lists and the manifest no longer offer it (`legacy`).

### Added — mixed natural and forced convection from the column wall
- Two new wall-to-ambient heat transfer kinds, `mixed_convection_vertical` and `mixed_convection_horizontal`, for a column in slow-moving air: h = (h_F^n + h_N^n)^(1/n) (Churchill 1977). h_N is the natural-convection coefficient of the orientation (Yang's vertical cylinder, or Churchill and Chu's horizontal cylinder). h_F is the Churchill–Bernstein crossflow coefficient at `external_velocity`, without its constant 0.3, so the stagnant conduction limit counts once and no wind gives the natural-convection kind exactly. The exponent is `mixed_convection_exponent` (default 3, bounds 1–6). For a 1 m column 30 mm across, 10 K above air at 300 K crossing it at 0.1 m/s, h = 6.85 W/(m² K).

### Added — forced convection from a column in crossflow (Churchill and Bernstein 1977)
- A new wall-to-ambient heat transfer kind, `churchill_bernstein`: air at `external_velocity` crosses the column, a cylinder of the external diameter, with Churchill and Bernstein's correlation Nu = 0.3 + 0.62 Re^(1/2) Pr^(1/3) / [1 + (0.4/Pr)^(2/3)]^(1/4) [1 + (Re/282 000)^(5/8)]^(4/5). The air properties are at the film temperature, as for the other wall-to-ambient kinds. Valid for Re Pr > 0.2. The `holman` kind keeps its default pipe-flow form; switching between the two kinds keeps the external velocity.

### Added — validation of the dispersion drift correction
- `test_per_component_dispersion.cpp` check 6 runs a 50/50 H2/CO2 front through an inert N2 bed, then closes both ends, with the drift correction of the per-component dispersive flux on and off (`SetDispersionDriftCorrectionForTesting`, for tests only). With Fick's law per component the mole fractions stop summing to 1 by 4–7 %, by more on finer grids, and the bed keeps a deficit of about 0.2 % once closed; with the correction the sum stays at 1 to round-off.

## [0.16.0] — 2026-11-18

### Fixed — molecular diffusivity of a pure component with three or more components
- In a cell of pure component i, in a fluid of three or more components, the mixture rule for D_m,i (Wilke's equation) is 0 / 0, and the engine gave D_m,i = 0. Every diffusion-based mass-transfer coefficient of i (macropore, film) was then 0, so i did not adsorb in that cell, for example in a bed that starts filled with pure N2. Wilke's equation now uses a smooth floor on the partner mole fractions, ½ (y_j + √(y_j² + δ²)) with δ = 1e-6. In a pure cell, D_m,i is the harmonic mean of the D_ij. D_m,i always lies between the smallest and the largest D_ij, and it is a smooth function of the mole fractions, which the solver's difference-quotient Jacobian resolves. Where every partner has y_j ≥ 1e-3, the value equals the plain equation to 2e-7.
- The unused function `MulticomponentDiffusionCorrection` (an arithmetic-mean rule, never called) is removed.

### Changed — unrounded Chapman–Enskog constant
- The binary diffusivity uses the unrounded constant 2.6635246e-7 (from the exact SI k_B and N_A) instead of the textbook 2.66e-7. Every computed D_ij, and every computed D_m,i, is 0.13 % higher. Results of decks that compute D_m (the per-component dispersion models Ruthven, Taylor–Aris, Edwards–Richardson and Wakao–Funazkri; macropore and film resistances with no constant D_m) change slightly; the example decks are updated.
- The molecular diffusivities are tested against Cantera with the engine's Lennard-Jones parameters (`scripts/gen_cantera_diffusion_reference.py`): the binary D_ij of all 528 component pairs agree to 0.26 % (mean −0.05 %) from 200 K to 650 K, and the mixture-averaged values to 0.2 %.

### Added — viscous macropore flow check
- A start-of-run warning when viscous (Poiseuille) flow in the macropores could matter: the ratio of viscous to Knudsen pore transport, 3 r P / (16 mu v), is above 0.1 for a component whose macropore term has Knudsen diffusion on (r is the `pore_radius`, P the highest pressure of the deck, mu the gas viscosity of the initial state, v the mean molecular speed). Viscous flow is still not modelled: an additive term would over-predict the uptake of an isobaric step. The upper bound of `pore_radius` is now 10 µm (before: 1 µm), because real macropores can be larger than 1 µm. No results change. See docs/kinetic-models.md.

### Added — humid DAC TVSA example deck that crosses saturation
- A new illustrative example deck `Illustrative_Humid_DAC_TVSA` (not validated) and its builder `examples/illustrative_humid_dac_tvsa.py`: a five-step temperature-vacuum swing cycle for direct air capture on the APDES-NFC library adsorbent with humid air feed (400 ppm CO2, 49 % RH at 20 °C), evacuation to 0.2 bar, heating with a 95 °C medium, closed cooling with 20 °C water and feed pressurisation. In the cooling step the water-rich gas passes its saturation pressure at the cold wall (up to 2.6 times; 1.4 at cyclic steady state, cycle 12), so the `SUPERSATURATION` run-health warning fires. The gas itself stays just below saturation (0.91 to 1.00). Condensation is not modelled. See "A humid cycle that crosses saturation" in docs/tsa-regeneration.md. No existing deck or result changes.

### Fixed — the mixture diffusivity rule is named after Wilke
- The docs called the effective molecular diffusivity of a component in a mixture, D_i,m = (1 − y_i) / Σ_j≠i (y_j / D_ij), "Blanc's law". Its usual name is Wilke's equation (Wilke 1950); Blanc's law (1908) is its trace limit. The docs, code comments and paper READMEs now say Wilke's equation, and the code names follow: `adsim::WilkeMixtureDiffusivity` and `kWilkeMoleFractionFloor` (`binary_diffusion_model.h`), and the cell update `UpdateWilkeMixtureDiffusivity`. The values do not change.

### Added — Edwards–Richardson and Wakao–Funazkri axial dispersion
- Two packed-bed dispersion kinds, each per component on the mixture-averaged D_m,i: `edwards_richardson`, D_ax,i = 0.73 D_m,i + 0.5 u_i d_p / (1 + 9.49 D_m,i / (u_i d_p)) (Edwards and Richardson 1968), which blends from the molecular limit to Pe = 2; and `wakao_funazkri`, D_ax,i = 20 D_m,i / ε_b + 0.5 u_i d_p (Wakao and Funazkri 1978), the dispersion of the default film correlation's data, whose u → 0 limit is about 70 times the molecular one. Builder `set_dispersion("edwards_richardson" | "wakao_funazkri")`, deck-edit kind switches and the deck view list them; the deck checks refuse them on a structured layer. The commented-out Wakao–Funazkri model is removed.

### Added — supersaturation warning
- A run-health check `SUPERSATURATION` warns when a component's partial pressure passes its saturation pressure (the engine's vapour-pressure ancillary), which the model does not handle: there is no condensation, the gas keeps the supersaturated mole fraction and no heat of condensation is released. It measures the relative saturation y P / p_sat(T) in every cell, at the gas temperature and at the wall temperature (a cold wall), for the components below their critical temperature, and names the component, cell, step, cycle and time. At the start of a run the same switch, `settings.warn_supersaturation` (on by default; `WarningSettings` cereal version 6, older decks load with it on), also warns about supersaturated inlet streams and initial gas. `sim.run_health().cycles` gives the measures of every cycle (`supersaturation_gas`, `supersaturation_wall`). No results change. See docs/run-health.md.

## [0.15.0] — 2026-11-17

### Changed — axial dispersion with a coefficient per component
- The Ruthven and Taylor–Aris dispersion models give each component its own coefficient D_ax,i, built on the component's mixture-averaged molecular diffusivity D_m,i (Chapman–Enskog binary diffusivities with Blanc's law, as the macropore resistance uses; it varies as T^1.5 / P). They no longer take a molecular diffusivity: the input `layer[ID].molecular_diffusion_coefficient` (Python `Layer.molecular_diffusion_coefficient`, `set_dispersion("ruthven", molecular_diffusion_coefficient=...)`) is removed. Decks that stored one (`DispersionModelRuthven` and `DispersionModelTaylorAris` cereal versions 1 and 2) load, and the value is dropped. Use the Constant model to impose a fitted or published coefficient.
- With different coefficients, the component balance takes the self-consistent dispersive flux of Ramshaw (1990), written for the molar-average velocity: J_i = −ε_b C (D_ax,i ∂y_i/∂z − y_i Σ_j D_ax,j ∂y_j/∂z). The fluxes sum to zero through every face to round-off, so the total moles are conserved and the overall balance keeps no dispersion term. The logged axial dispersion coefficient is Σ_i y_i D_ax,i.
- Results of decks that use Ruthven or Taylor–Aris dispersion change. The example decks and the paper validation tolerances are updated.

### Changed — styled comparison plots in the breakthrough examples
- `examples/ward_2022.py`, `streb_2021.py` and `nguyen_2022.py` now save one two-panel figure per case (outlet composition and thermocouple temperature) in a shared publication style: measured markers, Skarstrom lines, the paper's model dashed for Nguyen 2022, the case conditions and metrics in the header, and a plain statement of what is calibrated. No deck, data or result changes.

### Added — LHHW rates with several denominators
- An `lhhw` reaction rate takes a list of denominators, one per kind of site, each with its own exponent and adsorption terms: r = k f(p) / Π_k DEN_k^m_k. A two-site Langmuir–Hinshelwood rate (a metal and a support site) is written as two denominators instead of one denominator of every cross term. Registry paths `adsorbent[A].reaction[R].rate.denominator[k].exponent` and `...rate.denominator[k].adsorption[j].{pre_exp_factor,energy,exponent[C]}`; builder `build::AddDenominator`, `build::RemoveDenominator` and a `denominator` argument on `AddAdsorptionTerm` / `RemoveAdsorptionTerm`; Python `rx.add_denominator()`, `rx.remove_denominator(k)`, `rx.add_adsorption_term(denominator=)` and `add_reaction(..., denominators=[4, 2])`; `sim.describe()` lists each reaction's `denominators`; the deck view gives each reaction a `denominators` list (`index`, `values` with the exponent, `terms`).

### Changed — LHHW denominator paths
- The LHHW denominator values are listed as `rate.denominator[1].exponent` and `rate.denominator[1].adsorption[j].*`. The former paths `rate.denominator_exponent` and `rate.adsorption[j].*` still resolve to denominator 1 (registry lookup, `sim[...]`, Python `rx.rate.adsorption[j]`), and decks saved with one denominator (`LhhwRate` cereal version 1) load unchanged and give the same rates bit for bit.

## [0.14.0] — 2026-11-16

### Added — heat of adsorption from the isotherm
- A heat of adsorption mode for each component of each adsorbent, `adsorbent[<id>].heat_of_adsorption_mode[<component>]`: `constant` (the default; the stored `heat_of_adsorption[<component>]`, as before) or `isotherm`. With `isotherm`, the energy balance takes the isosteric heat q_st = R T² (∂ln p/∂T)_q of the component's isotherm at each cell's temperature, pressure and mole fraction, so the heat follows the loading (dual-site Langmuir, GAB water, the humid amine kinds) and the temperature. Below 10⁻³ Pa the value at 10⁻³ Pa (the Henry-limit heat) is used; where the derivative is not finite, the stored constant is used.
- Run-start warnings when a component takes its heat from an isotherm that does not depend on temperature (q_st = 0), when the isosteric heat cannot be evaluated, and when the fluid's heat of adsorption convention is not isosteric (the convention applies only to constant heats).
- Decks from earlier versions load with every component in the constant mode, and their results do not change.

### Changed — transport-correlation source notes
- The film-correlation and structured-layer source notes now say which equation numbers, tables and validity ranges are not confirmed against the original texts, instead of "to be confirmed".

### Added — Ward & Pini (2022) PVSA validation
- A paper-validation suite for Ward & Pini, *Efficient Bayesian optimization of industrial-scale pressure-vacuum swing adsorption processes for CO2 capture*, Ind. Eng. Chem. Res. 61 (2022) 13650 (`core/test/papers/ward_pini_2022/`, `WardPini2022Test.*`, label `paper`). It runs the ten cost-optimal designs of the paper's SI Tables S2 and S3 (four-step CO2/N2 PVSA with feed pressurisation on zeolite 13X and ZIF-36-FRL, p_L = 0.02–0.1 bar) and compares purity, recovery, productivity and specific energy with the paper's model. Purity agrees within 0.61 percentage points in all ten designs. Recovery agrees within 1.8 pp and productivity within 2.1 % in eight. The energy is 13–37 % below the paper where feed compression dominates; this is open and documented in the suite's README.
- Two example decks: `WardPini2022_13X_PL003` and `WardPini2022_ZIF36FRL_PL007`, the minimum-capture-cost designs of the paper's Table 7.

### Added — natural convection from a slender vertical column (Yang 1985)
- A new wall-to-ambient heat transfer kind, `yang_vertical_cylinder`: natural convection from a vertical cylinder of the bed height and the outer wall diameter, valid at any height-to-diameter ratio. It is Churchill and Chu's plate correlation with the conduction term replaced by 0.36 L/d, so a slender laboratory column loses more heat than the vertical-plate kind gives (about 44 % more for a 1 m column 30 mm across). It has no parameters.
- The slender-column warning of `churchill_chu_vertical` now names this kind.

### Changed — the Holman wall-to-ambient correlation uses temperature-dependent air properties
- `holman` evaluates the air viscosity, conductivity, density and Prandtl number at the film temperature of each cell (Sutherland's law and the ideal gas at 1 atm, `adsim/equations/ambient_air.h`) instead of fixed values at about 20 °C. Results of decks that use `holman` change slightly: the Ward 2022 decks move in the 6th significant figure.

### Added — natural convection from the column wall (Churchill and Chu 1975)
- Two new wall-to-ambient heat transfer kinds: `churchill_chu_vertical` (the column as a vertical plate of the bed height) and `churchill_chu_horizontal` (a horizontal cylinder of the outer wall diameter). They compute h_o from Churchill and Chu's (1975) natural-convection correlations in each cell, from that cell's wall temperature and the ambient temperature, with the air properties at the film temperature. They have no parameters.
- A run-start warning when a column with the vertical kind is too slender to be a vertical plate (D/L < 35/Gr_L^(1/4) for a wall 10 K above ambient). The plate correlation then under-predicts the heat loss.

### Removed — Air
- Air is no longer a component. It was a lumped pseudo-component left over from CoolProp: one isotherm and one set of kinetics for N₂ and O₂ together, no element formula and no CAS number, and a heat-capacity polynomial mixed from the N₂, O₂ and Ar entries of TM-4513. A gas separation needs the real species of air, and an inert carrier is better modelled as Nitrogen. No example deck, adsorbent library entry or cycle template used it.
- With it go its rows in the generated component table, the ideal-gas heat-capacity, viscosity and conductivity tables, and its CoolProp reference values in the tests.

### Changed — decks with Air load with Nitrogen
- A deck, adsorbent or cycle file that has Air loads with Nitrogen in its place: the fluid's component list, every component map (mole fractions, isotherms, kinetics, heats of adsorption, heat capacities, KPI and reaction entries), the component name fields and the parameter paths (`adsorbent[1].isotherm[Air].b` becomes `adsorbent[1].isotherm[Nitrogen].b`). Stream and endpoint names are not changed. The physics follow the Nitrogen properties (molar mass, transport, heat capacity) from then on, so results move slightly.
- If the deck already has Nitrogen, Air's mole fractions are added to Nitrogen's and Air's other entries are dropped, so Nitrogen keeps its own isotherm and kinetics.
- New: `Components::renamedComponents` (`fluid.h`) and `MigrateRenamedComponents` (`adsim/objects/component_migration.h`), which every load function runs on the JSON text before it reads it. New tests: `ComponentMigration.*`.

### Changed — gas viscosity and conductivity from NASA CEA data where CoolProp has no model
- The pure-gas viscosity of CarbonMonoxide, Ethylene, Fluorine, Krypton, Neon, NitrousOxide, SulfurDioxide and Xenon, and their conductivity and that of HydrogenSulfide, now come from the transport database of NASA CEA (Svehla, NASA TM-4647, 1995; Bich et al. 1990 for the noble gases). Before, the viscosity was a Chapman–Enskog estimate and the conductivity the Eucken relation. Over 250–650 K the conductivity changes most: Ethylene up to +26 % (at 650 K), NitrousOxide up to +19 %, SulfurDioxide −8 % to +8 %, HydrogenSulfide −7 % to +4 %, Fluorine +4 % to +7 %, CarbonMonoxide about +5 %. The viscosities change by −1 % to +4 %. Results of decks with these components change. No bundled deck has them.
- The viscosity and conductivity tables are now generated by `scripts/gen_transport_coefficients.py`, which downloads the CEA data file pinned by commit and SHA-256. CI runs it with `--check`. The rows fitted to CoolProp are unchanged; each row now names its primary source (the CoolProp correlation, or the NASA species and its data). The Cyclohexane conductivity (Eucken) now uses the engine's NASA-7 heat capacity; it changes by less than 2 % above 250 K.
- The display name of the default viscosity mode (`fluid.viscosity_mode` = `polynomial`) is now "Polynomial", not "CoolProp", because not every row comes from CoolProp. The registry name is unchanged, so decks and scripts are not affected.

### Added — bootstrap intervals for calibration
- `skarstrom.calibrate(..., uncertainty="bootstrap")` (and `Options::uncertainty = Uncertainty::Bootstrap` in `adsim/solver/calibration.h`, `--bootstrap N` on `skarstrom calibrate`) adds a residual bootstrap after the fit: `bootstrap_samples` refits (default 100, each at most `bootstrap_max_iterations` iterations from the estimate, warm-started) to the fitted curve plus residuals resampled within each dataset. Each estimate gets a bootstrap standard error, a percentile interval at `interval_level` (default 0.95) and the share of refits that ended at a bound; the result has the refitted values and their correlation. The draws are seeded (`bootstrap_seed`, `--seed`), so the intervals are reproducible. The Jacobian standard errors stay the default and do not change. The guide explains when the two disagree (a parameter at a bound, strongly correlated parameters).
- `ADSIM_SANITIZE` (CMake, e.g. `-DADSIM_SANITIZE=thread`) builds the engine, its dependencies and the tests with a sanitizer. CI runs the threaded calibration and warm-start tests under ThreadSanitizer.

## [0.13.0] — 2026-11-15

### Added — switch the profile kind of a step's heating-medium temperature
- `SetHeatingMediumProfileKind(data, step_id, kind, error)` in `adsim/objects/deck_edit.h` switches a step's heating-medium temperature between constant, linear, exponential, log-linear and double-exponential. The current medium temperature is kept as the constant or the ramp's start and end. The call refuses an unknown step, a step without an enabled medium or an unknown kind, and leaves the deck unchanged.

### Added — look up a step's endpoint summary by endpoint ID
- `Step::FindSummaryForEndpoint(size_t endpoint_id)` finds a stream's or pressure boundary's cycle summary by its stable endpoint ID, which does not change when a stream is renamed. The name overload is unchanged.

### Added — structured-layer geometry and closure layer kinds for front ends
- The deck view of a structured (monolith or laminate) layer has a read-only `derived` list: the open frontal area, the hydraulic diameter, the wall area per bed volume, the diffusion length, the channel count (monolith) and the washcoat fraction, each as `{key, label, unit, value}` from `LayerGeometrySummary`. The list is empty for a packed layer.
- `ModelKindManifest()` (`sk.model_kinds()`) gives `layer_kinds` for each kind of the layer closure families (dispersion, heat dispersion, internal and external heat transfer): the layer kinds the deck checks accept the kind on. `LayerClosureFamily` and `KindAcceptsLayer` (`model_kinds.h`) give the same in C++. A unit test keeps the table equal to `Bed::PerformChecks` for each closure and layer kind.

### Fixed — dispersion and conduction not conservative at layer interfaces
- The dispersive flux of the component balance and the conductive fluxes of the gas energy balance (LTE and the gas of LTNE) and of the wall are now one value per face: the two half cells in series (the cell-width-weighted harmonic mean of the coefficient) over the distance between the cell centres. Before, each cell divided the face gradient by its own width, the component balance also took the cell's own bed voidage and the gas conduction the arithmetic mean of the two conductivities, so where the cell width or the voidage changed (a layer interface, a void region) one cell lost a different amount of a species or of heat from what its neighbour gained. A uniform layer is unchanged bit for bit when its conductivity is uniform; a layer whose conductivity varies along it (a flow- or temperature-dependent heat dispersion model) now uses the harmonic instead of the arithmetic face mean, a second-order change. Gas conduction no longer crosses the face between a void region and the bed (the void has no conductivity), as dispersion already did not.
- New tests: `ConservativeFaceFluxes.*` (exact face-flux cancellation in every balance, and species and energy closure of a closed two-layer column with different cell widths and voidages) and `ManufacturedSolutions.NonUniformGridOrder` (the observed order across a jump of the cell width).

### Fixed — the model equations in the docs now match the engine
- An audit of every docs equation against the residual and closure code. The docs said second-order LDF was k (q* − q)²; the engine uses the sign-preserving k (q* − q)|q* − q|. Competitive isotherm sums run only over the components of the same adsorbent with the same kind, not over every adsorbing component. Ruthven and Taylor–Aris dispersion use the entered molecular diffusivity, not the Chapman–Enskog value. Connections read the partner's most recent run, which is less than one cycle behind when the partner step comes earlier in the cycle. The GAB high-loading heat, the Holman constants, the exchanger split in structured layers and the stale ASME section of the wall page are corrected.
- Equations that were missing are now written out: the mass balances with the per-solid sums and the reaction source; the LTNE gas and solid energy balances; the heat of reaction (negative for exothermic, Kirchhoff by default); Chapman–Enskog binary diffusion with the Neufeld collision integral and Blanc's law for mixtures of three or more components; the Leva coefficient; the softplus floor on the mole fraction in nine isotherm kinds; the reaction constants, Thiele effectiveness factor and irreversible LHHW; the pump work law, flow-type conversions, stream mixing and buffer-tank averages.

## [0.12.1] — 2026-11-14

### Fixed — example streams without a name
- Every flow stream in the example decks now has a name. Before, the Arora 2021 (PSA and PVSA), Ferre 2026 and Vysyaraju 2024 decks had streams with an empty name, so front ends showed a blank stream name. The example scripts that build these decks set the same names.

## [0.12.0] — 2026-11-13

### Fixed — per-component CSS test with an absent component
- The Mass Balance (Per-Component) CSS test now skips a component whose inflow over the cycle is below 10⁻¹² times the moles of all components fed in the cycle (before: below 10⁻³⁰ mol). Under the IAST mixing rule, a component that is in the deck but never fed takes round-off loadings, so its flows were round-off-sized but not zero, its relative balance error was O(1) on about half the cycles, and runs reached CSS only by chance or went to the cycle cap. Such a run now stops where the same deck without the component stops. The solver logs each skipped component once per run ("negligible throughput, mass balance not tested"). Fed components are tested exactly as before.

### Added — water on CALF-20: a type V water isotherm and water factors on the dual-site Langmuir kinds
- New isotherm kind `cubic_langmuir`: the type V (Cubic-Langmuir) water isotherm of Nguyen et al., Ind. Eng. Chem. Res. 63 (2024) 3265–3281, in the gas concentration, with one energy for the three cooperative coefficients and one for the Langmuir term. The defaults are the paper's adsorption-branch values for CALF-20. It has a closed IAST spreading pressure, a fitter set-up, and a deck check that its denominator stays positive up to saturation at the deck's temperatures. The loading is held at 0 where a negative first coefficient would make it negative.
- The dual-site Langmuir kinds (`dual_site_langmuir_p`/`_c` and their extended forms) take four optional water factors: per-site capacity factors 1/(1 + λ_k q_w^λ3) (`lambda1`, `lambda2`, `lambda3`) and an affinity factor exp(−γ2 q_w) (`gamma2`), with q_w the adsorbed water loading of the same adsorbent. All default to 0, which is the dry isotherm exactly. The fields are written to a deck only when set, so existing decks and their results do not change. On an extended kind, the other components keep the shared denominator. With a factor set, the IAST mixing rule rejects the isotherm. `skarstrom.evaluate_isotherm(..., water_loading=)` and `fit_isotherm(..., water_loading=)` support the factors.

### Added — molecular diffusion has its own switch in the macropore term
- The resistance model has a new switch, `molecular` (registry leaf
  `kinetics[C].resistances.molecular`), that refines the macropore term next to
  `knudsen`. The pore diffusivity is D_m (molecular only), D_K (Knudsen only) or
  the Bosanquet mean 1/D = 1/D_K + 1/D_m (both). One of the two stays on while
  macropore is on; switching macropore on with neither on switches molecular on.
- `molecular_diffusion_coefficient` belongs to the `molecular` switch.
- `MassTransferResistances` is at cereal version 2. A deck from an earlier version
  loads with `molecular` on wherever `macropore` is on, so its results do not change.
- Python: `set_rate_model(resistances=[...])` keeps molecular diffusion on with
  macropore; switch it off with `set_rate_resistance(component, "molecular", False)`.
  The deck-to-script writer does this for a Knudsen-only site.

### Changed — the coefficient's display equation has one definition per line
- `MassTransferEquationLatex` puts each definition on its own line, aligned on
  the equals sign (it joined them on one line before). The Bosanquet mean and
  D_K are separate lines.
- With the film term on in a packed layer, the deck view's `equation` also shows
  the Sherwood number of the layer's film correlation (Wakao–Funazkri, Gunn or
  Ranz–Marshall) and the Reynolds and Schmidt numbers it uses
  (`FilmCorrelationLatex`).
- The model-kind manifest's resistances have `needs_child` (true for macropore).

### Added — warm starts for the chunked run
- `Simulation::Start` (the chunked run driven with `Advance`) can start from a cycle state: a new `initial_state` argument, or the `SetInitialState` state. As for a blocking run, the state is adapted to the deck first, its cycles count towards the CSS minimum number of cycles, and a state that does not fit makes `Start` return false with the reason.
- A chunked run that completes or reaches cyclic steady state now keeps its `FinalState()`, so a caller that steps the run itself can use the state cache (`adsim/solver/state_cache.h` describes the pattern).
- A run without a start state gives the same results as before.

### Fixed — Nguyen 2022: compare with the measured data, not the paper's model
- The files in `core/data/nguyen_2022/Fig4/` and `Fig5/` were the paper's model curves, digitised; the paper test and the `Nguyen2022_Fig4` and `Nguyen2022_Fig5` decks used them as the experiment. They are now `core/data/nguyen_2022/paper_model/` (the test's "vs paper model" check). The measured markers are re-digitised from the paper's figures (`core/data/nguyen_2022/digitise_figures.py`), including the outlet N2 of Fig. 5.
- The decks follow the paper and the author's thesis (Table A2.1): Fig. 5 feeds CO2 in nitrogen (the decks fed CO2 in helium), each run has its own temperature and pressure, and the decks use the constant gas heat capacities of Table 2, the capacity-factor LDF of Eq. 5 with D_m = 1.496e-5 m2/s, Eq. 6 dispersion with the same D_m, the Blake–Kozeny pressure drop and no gas holdup in the pores.
- The measured thermocouple 1.82 cm from the outlet is now compared too.
- Nothing is fitted. Against the measurement, the CO2 fronts are within 3–11 % (the paper's own model: 5–15 %). The Fig. 5 thermocouple RMSE is 1.0–2.7 K. The Fig. 4 temperature peaks are 6–8 K too high; this is an open item. `core/test/papers/nguyen_2022/README.md` has the provenance, the attribution and the open items.

### Added — Nguyen 2022: all six breakthrough runs as example decks
- `Nguyen2022_Fig4_50pct`, `Nguyen2022_Fig4_100pct`, `Nguyen2022_Fig5_5pct` and `Nguyen2022_Fig5_30pct` join `Nguyen2022_Fig4` (70 % CO2) and `Nguyen2022_Fig5` (15 % CO2). `examples/nguyen_2022.py` builds all six.
- The test cases are renamed `Nguyen2022Test.Fig4_100pct` … `Fig5_5pct`.

### Fixed — registry coverage test across map entries
- `RegistryCoverage` intersects its three passes per map entry (one component's value at a time), not per generic path. A deck whose adsorbent mixed a capacity-factor component with a lumped one was reported as uncovered, although each value is covered in one of the passes.

### Added — Streb 2021: all nine breakthrough experiments as example decks
- `Streb2021_A2`, `Streb2021_A4` … `Streb2021_A7`, `Streb2021_B1` and `Streb2021_B2` join `Streb2021_A1` and `Streb2021_A3`. Each deck is the paper test's case: the calibration on A3, the experiment's flow factor and its digitised data, bound to the deck.
- `examples/streb_2021.py` builds all nine, including the ternary H2/CO2/CH4 cases. It runs A1 and A3 by default; `--case` selects the others.

### Added — calibration examples
- `examples/calibrate_ward_2022.py` fits the three Ward 2022 breakthrough runs together with
  `skarstrom.calibrate` (shared q_s,2 and dispersion factor, one inside heat transfer coefficient
  per flow, the hand calibration's weights) and reproduces the calibration of the shipped decks;
  `--quick` runs it in seconds. `examples/notebooks/calibrate_ward_2022.ipynb` goes through it
  step by step with the overlay and residual plots.
- `examples/calibrate_cycle_kpis.py` fits two parameters of `Perez2019_A` to per-cycle CO₂ purity
  and recovery (datasets bound to KPI observables): a twin experiment that recovers the values that
  made the data.

### Changed — Streb 2021 decks calibrated on experiment A3
- The `Streb2021_A1` and `Streb2021_A3` decks, and the paper test's nine cases, are calibrated on the reference experiment A3 alone:
  - the CO2 and CH4 LDF coefficients: 0.0592 and 0.137 1/s (Table 4 gives 0.06 and 0.2, also fitted to A3);
  - the wall-to-thermofluid coefficient: 49.7 W/(m² K) (the paper takes 220 from a reference);
  - the sampling line to the mass spectrometer: 0.142 L of gas at column pressure. It is an inert, nearly empty layer above the bed (bed voidage 0.99, 40 cells), so the line carries the outlet gas as plug flow. A void region is one well-mixed cell and smears the CH4 front.
- Each case's feed flow is its Table 2 set point times a flow factor, fitted to the speed of its own CO2 temperature front between the thermocouples (A1 1.051, A3 1.020). The paper also fits the feed velocity per experiment. Six of the nine factors are more than 2 % from the set point (up to −11.3 % for B2).
- The other eight cases are predictions. Their CO2 fronts are now within 1.4 % of the measurement (before: 0.3–11 %) and their CH4 fronts within 2.4 %, except B1 at 4.7 % (before: 0.2–18 %). The thermocouple RMSE is now 5.5–11.4 K (before: 8.7–28.5 K). `core/test/papers/streb_2021/README.md`, "Calibration on A3", has the fit, the flow factors, the result held to 2 % of the set point and the limits. `streb_calibration.py` in the same folder repeats the calibration.
- `CellVariableAt` (test fixture `validation_metrics.h`) takes the log index of the layer's first cell, for beds of more than one layer.

### Added — calibration against measured data from Python and the command line
- `skarstrom.calibrate(cases, parameters, ...)` and `Simulation.calibrate(parameters, datasets=None, ...)`
  fit deck parameters to the measured datasets stored in one or more decks, with the engine's
  calibration object (`adsim/solver/calibration.h`). A case is a Simulation, a
  `(Simulation, [dataset names], weight)` tuple or a `skarstrom.calibration.Case`; a parameter is a
  registry path (bounds from the registry) or a `skarstrom.calibration.Parameter` with bounds, a
  linear or log scale, a start and shared or per-case values. Bounds and starts take units like the
  rest of the package. Least squares (the default) or the global search, central or forward
  differences, a run budget, threads, a progress callback, Ctrl-C and a `CancelToken`.
- `CalibrationResult`: the estimates with standard errors and bound flags, the correlation matrix,
  the fit of each dataset (RMSE, NRMSE, maximum error, residuals, the simulated series), the
  objective trace, the runs, why it stopped, `table()`, `apply()`, `calibrated()`, `plot()` and a
  JSON round trip (`to_json()` / `from_json()`).
- `skarstrom calibrate deck.json --param PATH[:LO:HI[:log]] --dataset NAME[:WEIGHT] [--case OTHER.json]
  [--method least_squares|global] [--threads N] [--max-simulations N] [--out FILE] [--json FILE]`.
- The "Fitting parameters to measured data" guide (`docs/parameterisation.md`) is rewritten around
  the calibration API; `AGENTS.md` points agents to it.

### Added — calibration against measured data (C++)
- `adsim/solver/calibration.h`: fit model parameters to the datasets stored in one or more decks.
  A problem is a set of cases (a deck, the bound datasets to reproduce, a run policy) and a set of
  parameters (registry paths with bounds, a linear or log scale, and shared across cases or one
  value per case), validated against every deck.
- The objective is a weighted least-squares sum over every measured point, scaled by the point's
  uncertainty or the dataset's range and by the dataset's weight per point. The default solver is a
  bounded Levenberg–Marquardt method with a finite-difference Jacobian whose columns run in
  parallel threads (warm-started from cached cyclic steady states where the deck has them); the
  global MaxLIPO search is also available, optionally refined by least squares. Progress and cancel
  callbacks; a failed run is counted, never thrown.
- The result gives each estimate with its standard error and whether it is at a bound, the
  correlation matrix, per-dataset RMSE, NRMSE, maximum error, residuals and simulated series, the
  objective trace, the runs made, why the solver stopped, and a calibrated deck per case.
- `RunFromState` (`adsim/solver/state_cache.h`): the run half of `RunWithStateCache`, for callers
  that choose the warm start and cache the final state themselves.

## [0.11.0] — 2026-11-12

### Added — experimental datasets record what they measure
- A dataset stored in a deck can now name the simulated quantity it measures (its observable): a
  bulk or component variable at the top, the bottom or a position, over one cycle, or a per-cycle
  KPI of a tracked component. The binding also gives the units the points are in (a time unit for
  x; any unit of the observable's dimension for y, offsets such as degC included), an optional
  per-point uncertainty and a weight. Decks saved before load with their datasets unbound.
- Python: `sk.Observable`; `sim.experimental_data.add(..., observable=, x_unit=, y_unit=,
  uncertainty=, weight=)` and the same in `load_csv` (plus `uncertainty_column=`); writable
  `dataset.observable`, `x_unit`, `y_unit`, `uncertainty`, `weight`; `dataset.simulated(sim)` (the
  simulated counterpart in the dataset's units) and `dataset.compare(sim)` (RMSE, NRMSE, maximum
  error, points compared and the weighted sum of squares). `compare(x, y)` is unchanged.
- C++: `XYData::observable` (`adsim/solver/experimental_data.h`), `SimulatedSeries` and
  `CompareWithSimulation` (`adsim/solver/parameterisation.h`), and the edits `AddExperimentalData`,
  `SetExperimentalDataBinding` and `RemoveExperimentalData` (`adsim/objects/deck_edit.h`, also
  `sim.edit` operations).
- The deck view has a root `experimental_data` list with each dataset's points and binding.
- The bundled decks with data (Ward 2022, Streb 2021, Nguyen 2022, the diluted-bed example) are bound.

## [0.10.0] — 2026-11-12

### Changed — Ward 2022 decks calibrated against the experiment
- The `Ward2022_Q50ccm`, `Ward2022_Q100ccm` and `Ward2022_Q200ccm` decks are calibrated against the digitised outlet and thermocouple curves of all three flows together. The calibrated values are the ambient and wall-end temperature (293 K; Table 1 gives 291.4 K, but the measured thermocouple settles at 293 K after the front), the site-2 capacity q_s,2 (5.89 mol/kg; Table 2 gives 6.04, inside the paper's 95 % interval), the factor on the paper's dispersion correlation (3.75; the paper fits 4) and the inside heat transfer coefficient (97.3 / 81.5 / 69.0 W/(m² K); the paper fits 77.5 / 57.9 / 45.2). The decks also now use Table 1's particle density, ρ_b / (1 − ε) = 799.6 kg/m³ (799 before).
- The adsorbent library entry `activated_carbon_ward2022` keeps the published Table 2 isotherm and is no longer deck-checked against `Ward2022_Q50ccm`.
- The CO2 front time (y = 0.5) is now within 0.4 % of the measurement at all three flows (it was 1.7-4.5 % late), the outlet-curve NRMSE is 2.7-3.9 % (it was 14-35 %) and the thermocouple RMSE 0.18-1.40 K (it was 1.15-2.56 K). See `core/test/papers/ward_2022/README.md`, "Calibration". `examples/ward_2022.py` builds the calibrated decks.

### Changed — heat capacity seeds
- A component's constant gas heat capacity (`fluid.gas_heat_capacity[<component>]`, used in the `constant` mode) now starts at its ideal-gas heat capacity at 25 °C, from its NASA polynomial at 298.15 K rounded to 0.01 J/(mol·K), for example 37.14 for CO2 and 29.12 for N2. It was 29.1 J/(mol·K) (7/2 R) for every component. `Fluid::DefaultGasHeatCapacity(component)` gives the seed. The example decks in the `ideal_gas` mode carry the new seeds. Their results do not change, because that mode does not use the constants.
- A component added with `add_component` (`AddComponentToDeck`, which the web workspace also uses) now starts with the same value as its adsorbed-phase heat capacity (`fluid.adsorbed_heat_capacity[<component>]`). It was 0. In the default `constant` adsorbed mode this changes the results of a new deck that does not set the value. A deck that has no value for a component still uses 0, so a saved deck gives the same results as before. The `arora_2021` and `illustrative_dac_breakthrough` example scripts now set their 0 values explicitly.
- Both values stay editable.

### Removed — six adsorbent library entries
- The adsorbent library no longer ships these entries: `cms_3k` (Carbon molecular sieve, CMS-3K, source unknown), `aluminium_ho1972`, `ceramic_fibre_paper_headley2019`, `cordierite_robie1995`, `stainless_steel_304l_kim1975` and `stainless_steel_316l_kim1975`. Their blobs, their library records, the materials `aluminium`, `ceramic-fibre-paper`, `cordierite`, `stainless-steel-304l` and `stainless-steel-316l`, and the sources only they cited are gone. `sim.add_library_adsorbent("cordierite")` (and the others) now fails with an unknown-material error. A deck that already holds one of these adsorbents keeps it, because a deck stores its adsorbents in full.
- The library now has no `support` material. The `support` family and its validation rules stay, so a new support solid can be added later. The `test_support_solids` integration test is removed, because it had no entries to run.
- `cms_3kt_zhang2021` is now the only carbon molecular sieve entry. Its label is now `Carbon molecular sieve`, and it has no variant. Its blob and its isotherm data do not change.
- The wall-material presets (`ss316l`, `ss304l`, `aluminium_6061` and the others) are not library entries and do not change.

### Fixed — Anderson deck test failed on macOS arm64
- `CSSAndersonDecks` (slow tier) now holds the Anderson stop to the plain stop's KPI distance from
  the reference (the larger of the purity and recovery errors), not to each KPI. The stop rule
  bounds the bed state, not each KPI, and the split between purity and recovery at an Anderson stop
  changes with the compiler and CPU. On macOS arm64 the Perez2019_E case stopped at cycle 42 with a
  recovery error of 5.8e-5 (allowance 5e-5) while its distance stayed inside the plain stop's 6.6e-5.
  No engine change.

### Added — Nguyen et al. (2025) dry VSA cases on CALF-20
- A paper validation suite `core/test/papers/nguyen_2024/` (`Nguyen2024Test.CaseA0`, `CaseB0`) for the two dry cases of Table 1 of Nguyen, Shimizu & Rajendran, Adsorption 31 (2025) 45 (doi:10.1007/s10450-025-00600-z). The decks are the `Nguyen2023_Exp_VII` four-step light-product-pressurisation deck at this paper's conditions (0.96 bar, 22 °C, each case's adsorption time, feed velocity and blowdown and evacuation pressures); the light-product connection is unchanged. The suite asserts the purity of both cases and the productivity of B0, and records the recovery, which the engine over-predicts (README).
- Two example decks, `Nguyen2024_A0` and `Nguyen2024_B0`, saved by the suite.
- The humid cases of the paper are not reproduced: the paper prints no water isotherm for CALF-20, and the engine has no competitive CO₂/H₂O kind for a physisorbent.

### Removed — CoolProp from the build
- The engine no longer builds or links CoolProp: the `external/CoolProp` submodule, its `add_subdirectory` and cache settings, the `FMT_CONSTEVAL=` definition, the CoolProp link, include and install rules, and the `Adsim::CoolProp` imported target of the installed CMake package are gone. The component constants come from the generated table `component_properties.h` (since the previous release), so no result changes. A clean Release build of `adsim` (GCC 13, 4 jobs) drops from 3 min 50 s / 881 CPU-s to 2 min 45 s / 632 CPU-s, and a WebAssembly build no longer compiles CoolProp's fluid data and backends into the module.
- `CMAKE_POLICY_VERSION_MINIMUM` is no longer set: it was there for CoolProp's `cmake_minimum_required` calls, and every remaining dependency configures with CMake 4 without it.
- For C++ consumers: `Adsim::adsim` no longer carries `FMT_CONSTEVAL=` or the CoolProp include path, and the install tree has no `libCoolProp.a`, CoolProp headers or fmt. A program that used CoolProp through the engine must now bring its own.
- `scripts/gen_component_properties.py` reads the CoolProp fluid files it is pinned to (CoolProp 6.7.0, commit `e84ec7a8ab16`, each file by SHA-256): it downloads them, or reads a local `dev/fluids` directory with `--fluids`.

### Changed — component constants come from a generated table
- The engine no longer calls CoolProp at run time. The molar mass, formula, CAS number and aliases of each component, and the critical point, triple point and vapour-pressure equation that give the saturation pressure of the GAB isotherms, are in the generated table `core/include/adsim/objects/component_properties.h`. `scripts/gen_component_properties.py` writes it from the CoolProp fluid files (`--check` fails when the committed table differs; CI runs it). The values are the ones CoolProp gave, so no result changes.
- `fluid.h` and the precompiled header no longer include `CoolProp.h` (and CoolProp's fmt). CoolProp is still built and linked in this release.
- The component manifest's `properties_source` names the table ("CoolProp 6.7.0 fluid files (generated table)") instead of "CoolProp". Its `heat_capacity_held` field is always false; it stays for one release.

### Removed — Hexane
- Hexane is no longer a component. It was the only component without an ideal-gas heat capacity polynomial (NASA TM-4513), so its heat capacity was CoolProp's value held at the initial conditions. No example deck, adsorbent library entry or cycle template used it. A deck that has Hexane does not load: the error names the component and says that it was removed.
- With it go the held heat-capacity path (`GetGasHeatCapacity`, `Fluid::ComponentsWithHeldHeatCapacity`), the `gas_heat_capacity` run-start warning, and the unused `GetHeatCapacity`, `GetViscosity` and `GetThermalConductivity` CoolProp getters of `fluid.h`. `skarstrom.components_with_held_heat_capacity()` now returns an empty list.

### Fixed — light-product decks amplified a trace component through the vent
- When a step draws gas from a bed end through one stream (for example a light-product draw to
  another step) and another stream at the same end flows back in (a vent valve), the streams that
  leave now carry a mix: the bed's net outflow at the bed-end composition, plus the back-fed gas at
  the vent's own composition (its `y`, normalised). Before, the back-fed gas took the bed-end
  composition, so the draw carried about twice the gas that left the bed, all at the top composition.
  In `Nguyen2023_Exp_VI`–`X`, a component present only at round-off (for example water added to the
  deck) grew about 1.9 times per cycle and changed the cyclic steady state (#270). A vent whose `y`
  is all zero keeps the old behaviour.
- The vents of the light-product decks (`Nguyen2023_Exp_VI`–`X`, `Perez2019_D1`/`E`/`F`,
  `FiveStepProductPurge`, `Perez2019_CaseStudy_Base_LPP`) now carry N2, the feed's inert, as their
  backflow composition. Their results change slightly (see the pull request).

## [0.9.1] — 2026-11-10

### Fixed — the Ward 2022 example builds its decks to the last bit
- `examples/ward_2022.py` computed the paper's dispersion coefficient with `math.pi` and rounded it to 15 digits. The shipped decks use the engine's 15-digit pi at full precision. So the 100 and 200 ccm cases differed from their decks in the last bit. This changed IDA's step sequence, and `test_example_runs_like_its_deck[Ward2022_Q100ccm]` failed on macOS (the v0.9.0 release run). The builder now uses the same formula as the deck, so each built case runs bit for bit like its deck. A new test checks every registry value of the three cases exactly.

## [0.9.0] — 2026-11-10

### Fixed — the Daily release workflow failed with exit code 120 while writing the job summary
- CI: `release.py notes | head -n 200` made Python fail with `BrokenPipeError` once `head` closed the pipe, and `pipefail` stopped the step before the release commit was pushed. The workflow now writes the notes and the release commit stat to files and runs `head` on the files, and `scripts/release.py` restores the default `SIGPIPE` handling so a closed pipe ends it quietly.

### Added — vacuum pump ultimate pressure and step-end pressures
- A vacuum pump stream (a *Pump* device on an outlet) takes an ultimate (blank-off) pressure,
  `endpoint[N].pump.ultimate_pressure` [Pa] (`sk.Pump(..., ultimate_pressure=...)` on a `sk.PumpStream`).
  The flow from the power is multiplied by the rotary-pump speed factor `1 - p_ult/P1`, rounded to a C1
  zero at `p_ult`, so the bed pressure approaches the ultimate pressure from above and is held there.
  The default, 0, is off: no shipped deck changes its results. `PumpBoundaryStream` class version 2.
- The pressure each step ends at: `Simulation::StepEndPressures(cycle)` / `sim.step_end_pressures(cycle)`,
  one record per step with the bed-end pressures (`bottom`, `top`, the last value of the step's bed-end
  series) and `bed_min`, `bed_mean`, `bed_max` over the packed cells. Recorded with the KPIs when each
  cycle completes, so every cycle of a run is available; the CLI's `--json` output lists the last cycle's
  as `step_end_pressures`.
- Sensitivity studies and the optimiser read them through a step reference in place of a component:
  outputs `step[<ID or name>].end_pressure_bottom` (`_top`, `_min`, `_mean`, `_max`;
  `sa.step_output_names()`), and objective and constraint terms such as
  `opt.at_least("step[Evacuation]", "end_pressure_bottom", 1e4)` (C++ `KPIType::END_PRESSURE_*`, appended
  to the enum).

### Fixed — IAST with steep Sips terms and vanishing mole fractions
- The IAST mixing rule failed at the start of a breakthrough into a bed of inert gas. Two causes, both fixed in the IAST solve:
  - The integrator's decaying front toes reach subnormal mole fractions (about 5 × 10⁻³²¹). There the spreading pressure underflowed and the solve returned NaN loadings. Mole fractions at or below 10⁻¹⁵⁰ now take IAST's first-order dilute limit.
  - A Sips-family term with exponent n < 1 has an infinite Henry slope, so the dilute loading of an absent component diverged (−1.3 × 10⁷ mol/kg at y = −10⁻¹⁴ in the Streb 2021 CO₂/CH₄ decks). Inside the IAST solve, such a term is now continued below 10⁻⁴ of the total pressure by a monotone C¹ form whose spreading pressure is exact there. So IAST is unchanged for every component with a mole fraction of 10⁻⁴ or more.
- No bundled deck uses IAST, so no example deck changes.

### Added — validation: Streb (2021) under IAST
- Every Streb 2021 breakthrough case is also run under IAST over the pure Sips terms of the same parameters, and recorded without assertion (`Experiment<case>_IAST` on the Validation page). This is the competition model the paper prefers.
- IAST moves every CO₂ front 0.4–14 % later and every CH₄ front 1–3 % earlier. It is better on 14 of the 47 asserted metrics and worse on 33. Extended Sips therefore stays the decks' model, and no bound changes. The suite's README has the table and the attribution.

### Fixed — NSGA-II example uses the double-exponential evacuation pressure
- `examples/optimise_nsga2.py` and the `skarstrom.optimisation` docstring varied `pressure_exponential_end`, which the evacuation step of `Perez2019_A` no longer has. They now vary `pressure_double_exponential_end`. The Python wheel CI job installs `pymoo`, so this example test runs there too.

### Added — valve opening ramp, and the case study's pressurisation valves open on it
- Valve streams take an opening ramp (`endpoint[ID].valve.opening_start`,
  `endpoint[ID].valve.opening_ramp_time`; Python `sk.ValveStream(..., opening_start=,
  opening_ramp_time=)` and `endpoint.valve.opening_start`; deck `"Opening_Start"`,
  `"Opening_Ramp_Time"`). The valve law's flow is multiplied by an opening fraction that rises
  from the start opening to 1 over the ramp time from the start of the step, along a cubic with a
  zero slope at both ends (no kink for the solver's Newton iteration). It applies to connected
  valves too. The defaults (1 and 0 s) give a valve that is fully open for the whole step, so
  existing decks keep their results; older decks load with the defaults (`Valve` version 2).
- The case-study decks `Perez2019_CaseStudy_Base` and `_Base_LPP` open their pressurisation valves
  on a ramp (variables `valve_ramp_start`, `valve_ramp_time`: 0.1 over 20 s for the feed-header
  valve, 0.2 over 8 s for both ends of the LPP valve). The four-step deck's approach to
  fluidisation at pressurisation falls from 3.6 to 0.95. The vacuum pump power and blowdown share
  were solved again, so the step-end pressures still match the validated decks to 2 %.
- `examples/perez_2019_case_study_optimise.py` searches the two ramp variables, and its
  `--summary DIR` option writes the fronts, the cost of each practical constraint and the
  comparison with the paper from a results file (committed under `examples/case_study_results/`).
  A new notebook, `examples/notebooks/case_study_vsa.ipynb`, runs the base case, reads the
  operating-limit and KPI reports, runs a small optimisation and plots the three fronts.

### Changed — CI: Windows all-tiers job has a longer time limit
- The C++ job on Windows now has a 240-minute limit (Linux and macOS keep 150). The all-tiers run on Windows took more than 100 minutes of tests after a 47-minute cold build, and the old 150-minute limit cancelled it before it finished. Pull-request fast-tier runs are not affected.

### Added — integrator statistics for chunked runs
- `CoupledSolverChuncked::GetStatistics()` returns the integrator counters of a run in slices (steps,
  residual evaluations, error-test and convergence failures, Jacobian evaluations and `recovered_steps`).
  They are the same counters, from the same code, that a blocking run reports in `RunResult::stats`.

### Fixed — Halabi (2011) paper test fails on the start-up REACTION_STIFF warning
- `Halabi2011Test.SorptionEnhanced_RecordOnly` failed its `healthy` check since the `REACTION_STIFF` run-health code was added: five of its twelve runs start from a gas whose CO₂ is replaced by Ar, out of reaction equilibrium,, and the integrator's step collapses in the first 3 ms. The Halabi tests now print every run-health warning (code, cycle, step, value, message, hint) and accept `REACTION_STIFF` only when all steps shorter than 1e-4 s end by t = 0.1 s; any other code, or short steps later in the run, still fails. The results and the tolerances are unchanged (#255).

### Changed — Perez 2019 tutorial shows the current numbers
- The Perez 2019 tutorial now states the results of the current engine for `Perez2019_D1`: CSS at cycle 92, CO₂ purity 94.08 % and recovery 89.48 %, and the Aitken comparison (CSS at cycle 36). Docs only: no result moves.

### Changed
- A sensitivity study that names no outputs now also watches `Component.thermal_energy` (heat supplied per kg of product, listed last) when the deck supplies heat: a step has an enabled energy source with positive power or an enabled heating medium. PSA and VSA decks keep the four defaults (purity, recovery, productivity_mass, energy_consumption). `adsim::sensitivity::DeckSuppliesHeat` exposes the rule.

### Fixed
- The slow test `NewtonKrylovCSSReference.ConvergesBelowTheNoiseFloor` no longer fails on Windows: it accepts a solve that stops at the integrator noise floor (about 1e-8) without reaching the 1e-8 Newton tolerance, and it measures contraction factors only clear of that floor.

### Fixed — automatic releases skipped because main's CI runs were cancelled
- Every push to `main` now gets its own CI run (they no longer share one concurrency group, where GitHub cancelled all but one pending run). The *Daily release* workflow decides "is main green?" from the newest completed CI run for main's newest non-release commit, or else for an ancestor of it from the last 36 hours, and ignores cancelled runs. See `RELEASING.md`.

### Added — re-optimising the CO₂ VSA case study under plant constraints
- `examples/perez_2019_case_study_optimise.py`: NSGA-II (pymoo) over the device settings and schedule of `Perez2019_CaseStudy_Base` and `_Base_LPP` (feed time, blower flow, vacuum-pump power, blowdown share, valve coefficients, the LPP feed share), each candidate run to cyclic steady state in a process pool and warm-started from the nearest cyclic steady state its worker has (`skarstrom.optimisation.run_warm`). Two objective sets: specific electrical energy (kWh per tonne CO₂) against productivity, subject to the purity and recovery targets and the plant limits; and purity against recovery, with or without the plant limits, for the comparison with the paper. Constraints, as NSGA-II constraint violations normalised by their bounds: purity and recovery targets, approach to fluidisation ≤ 1 and bed pressure drop per metre (operating-limit report and the pressure profile, every step), the lowest blowdown and evacuation pressure ≥ `variable[p_evac_floor]`, at least 1 % CO₂ recovery (a run that makes nothing is not a design), cyclic steady state reached with a healthy run, and optionally no backflow through an unconnected outlet. The pump power and the valve coefficients are searched in log10. Every evaluation is appended to `results.csv` (variables, objectives, each constraint's value and margin, CSS cycle, cycles run, warm start, wall time); running the same command again resumes the search from the file.
- "Re-optimising under constraints" in the case-study documentation: how to run it, what each constraint does, and the constrained, unconstrained and paper fronts.

### Added — Perez 2019 case-study base decks
- Example decks `Perez2019_CaseStudy_Base` (four-step cycle of configuration A) and `Perez2019_CaseStudy_Base_LPP` (configuration D1 with light-product pressurisation), built by `examples/perez_2019_case_study.py`. They run the paper's cycles the way a plant runs them: an n-bed schedule in fraction step-time mode (continuous feed and vacuum pump; the step fractions are expressions of `variable[n_beds]`), a feed blower, a vent valve, pressurisation through a valve (from the feed header, or from the partner bed for LPP) and one vacuum pump with a pressure-dependent power and efficiency curve for blowdown and evacuation, with the Ergun momentum balance. Every device setting and the case-study constraint values (evacuation floor, purity and recovery targets) are user variables. The devices reach the validated decks' step-end pressures to within 1.3 %, and purity, recovery and specific energy agree to within 1.3 points and 3 %. See docs/case-study-vsa.md.

### Added — connection pressure warning
- A new end-of-run warning, `connection_pressure` (`settings.warn_connection_pressure`, on by
  default), reports gas that enters a bed through a connection while that bed's end pressure is
  more than 1 kPa above the partner's logged pressure (more than 0.1 % of the cycle feed in one
  step, last cycle; pump streams are not checked). It is a diagnostic: a connected endpoint still
  replays its partner's previous run and does not enforce the order of the pressures. (A cap on
  connected pressure profiles and a pressure-difference scaling of replayed flows were tried and
  withdrawn before release: they made the light-product decks settle more slowly and noisily.)

### Fixed — saved decks and library files list their entries in a fixed order
- Saving a deck or an adsorbent file wrote the entries of every internal hash map (components, isotherms, mass-transfer models, heat capacities, adsorbents) in hash-table order. The order depended on the standard library, so the same deck gave different files on different platforms and the test suite re-saved the committed example decks with spurious differences. These maps are now written in key order. The file format is unchanged and files in either order load. The containers are unchanged, so no result changes.

### Changed — specific surface area of a cylindrical packed layer
- The specific surface area of a packed layer follows the particle shape: `6 (1 - eb) / d_p` for spheres (unchanged) and `4 (1 - eb) / d_p` for cylinders, in the solver (gas–solid heat transfer) and in `MixedAdsorbentLayer::GetSpecificSurfaceArea()` / `LayerGeometrySummary`, with the hydraulic diameter `4 eb / a_v`. Both use one shape factor. The film correlations keep `d_p` as the Reynolds and Sherwood length. Decks with spheres give the same results bit for bit.

### Changed — the log keeps one cycle by default
- `settings.max_cycles_to_keep` defaults to 1 (was 10), and every example deck keeps 1. The log stores
  every solver step of each kept cycle, and with 10 cycles some example decks (Arora2021_LiLSX_PSA,
  Ferre2026_NaYF) ran out of the 2 GB that the web solver has. The KPIs and the CSS history still cover
  every cycle, and the log still keeps the cycles the CSS check reads. Raise the setting only to plot the
  series or profiles of earlier cycles.
- There is no run-health warning when the log keeps fewer cycles than the run: the `HISTORY_TRUNCATED`
  check and its switch were removed before release. `WarningSettings` is class version 5; a deck saved
  with that switch (version 2, 3 or 4) still loads, and the value is ignored.

### Fixed — fast reactions started from a product-free bed
- A reaction that relaxes far faster than the flow, started from a bed that holds none of its products (a steam-reforming catalyst fed methane into a bed of steam and argon), no longer holds the integrator at the reaction's microsecond time scale and fails with "too much work". The cause was the difference-quotient Jacobian: the mole fractions of the reaction's components sat far below their perturbation (the error weight, about 1e-8), so a falling one was perturbed below zero, where the rate law clips the activity, and a power below 1 (H2 at -2.5 in steam-reforming kinetics) was differenced across a secant far flatter than its tangent; the Newton iteration lost the reaction's coupling. The mole-fraction column of every component a reaction in the cell involves is now perturbed away from zero, and by 1e-4 of its own value (or of the activity floor) when the rate raises it to a power below 1. On a Xu-Froment reformer from a steam/argon bed, 1200 s of feed take 0.7 s instead of 52 s (509 steps instead of 11,600) and give the same outlet conversion as a bed started at equilibrium. Decks without reactions are unchanged bit for bit; decks with reactions move by about the integrator tolerance (the reaction tests pass unchanged).

### Added — `REACTION_STIFF` run-health warning
- A new run-health code, `REACTION_STIFF`: in one cycle step, 100 accepted steps shorter than 1e-4 s with the largest local error at a reacting cell (or a failed step after such steps). The warning names the reaction and the component whose near-zero mole fraction drives it, and points to docs/reactions.md, "Start-up of fast reactions". It is counted within the step and also reported for a run that then fails. Switch: `settings.warn_reaction_stiff` (on by default; `WarningSettings` cereal version 4).
- `IReactionRate::MinExponent(component, nu)`: the smallest nonzero power to which a rate law raises a component's activity, and `ActivityFloorMoleFraction(basis, T, P)`.

### Changed — deck view stream types are the stream kind tags
- The deck view (`DeckView`, `sim.deck_view()`) now reports a set-flow stream's `type` as `"flow"`, not `"stream"`. Every stream `type` is now its tag in the `stream` kind list (`flow`, `valve`, `pump`), the tag that `set_stream_kind` takes, so a front end can show the device with the kind list and need not translate. The schema enumerations of a stream `type` and an end `kind` now come from the same kind tables as the edit ops. `kDeckViewVersion` is now 2. `sim.describe()` is unchanged.

### Added — validation: Halabi (2011), sorption-enhanced steam methane reforming
- New paper suite `Halabi2011Test` (`core/test/papers/halabi_2011/`, ctest label
  `paper`): Rh/Ce0.6Zr0.4O2 catalyst mixed with K2CO3-promoted hydrotalcite
  (M. H. Halabi, PhD thesis, TU Eindhoven 2011, doi:10.6100/IR709035). The
  decks are built in C++ from kind names. The thesis's rate model goes into
  three `lhhw` reactions; its two site balances are expanded exactly into one
  denominator of 14 terms.
- Asserted: with an inert sorbent, the outlet CH₄ conversion matches the
  equilibria the thesis prints (Fig. 7 within 0.46 points, bound 1; Table 6
  within 1.95 points, bound 2.5).
- Recorded only: the twelve sorption-enhanced runs of Table 6. CO₂ breaks
  through after 1.6–3.4 min in the model against 4–15 min in the thesis, and
  the conversion has no plateau before breakthrough. The open question is the
  sorbent capacity below 0.05 bar (#245). See the suite's README and the
  Validation page.

### Added — reactions in the Python builder
- `Adsorbent.add_reaction(name, nu, kind=, basis=, effectiveness=, key_component=, adsorption_terms=, **values)` creates a reaction on an adsorbent, and `Adsorbent.reactions` / `remove_reaction` read and remove them. The returned `Reaction` has `set_kind`, `set_stoichiometry`, `set_basis`, `set_effectiveness`, `add_adsorption_term` and `remove_adsorption_term`, and its values (`rx.rate.pre_exp_factor`, `rx.rate.order[C]`, `heat_of_reaction`...) are fields. The `Simulation.build` operations gain `set_reaction_kind`, `set_reaction_stoichiometry`, `set_effectiveness`, `add_adsorption_term`, `remove_adsorption_term` and `remove_reaction`; `skarstrom.build_kinds()` lists `reaction_rate`, `reaction_basis` and `effectiveness`.
- `sim.describe()` lists the reactions of each adsorbent, and `skarstrom.to_script` reproduces them, so a catalytic or sorption-enhanced deck can be built, saved as a script and rebuilt without writing deck JSON. New docs page: Reactions.

### Added — check valve on valve streams, and a warning for backflow through an outlet
- Valve streams take an opt-in check valve (`endpoint[ID].valve.check_valve`, Python
  `sk.ValveStream(..., check_valve=True)`, deck `"Check_Valve"`). An outlet then passes gas only out
  of the bed and an inlet only into it. The closure is smoothed over 10 Pa, so the boundary residual
  stays differentiable as the flow decays through zero. It applies to unconnected streams only;
  connected valves (pressure equalisation, light-product pressurisation) still carry flow both ways.
  Off by default: existing decks keep their results.
- A new end-of-run warning, `outlet_backflow` (`settings.warn_outlet_backflow`, on by default), is
  given when gas flows back into the bed through an outlet with no connection to another step. It
  fires when more than 0.1 % of the cycle feed flows back in through one outlet in one step of the
  last logged cycle. That gas carries the bed-end composition, not the stream's. The warning names
  the step, the endpoint, the moles and the fraction of the feed, and suggests the check valve.

### Fixed — the docs said an outlet's `y` and temperature enter on backflow
- `docs/python.md` said that gas flowing back in through an outlet takes the outlet's `y` and
  temperature. It takes the bed-end composition and temperature (an outlet is zero-gradient), as
  `docs/boundary-conditions.md` says.

### Added — uncounted-inflow diagnostic on the KPI records
- Each per-component KPI record now has `uncounted_inflow` (moles of the component that entered the bed in the cycle through unconnected endpoints that are neither feed nor recycle endpoints of it, from the gross inflow of the KPI quadratures) and `uncounted_inflow_fraction` (that amount over the counted feed). It shows gas that purity and recovery do not count, for example a vent valve that backflows or a stream left out of the feed set. Connected endpoints (pressure equalisation, every connection) are excluded. The fields are in `sim.kpis()`, `sim.kpi_table()`, the `--json` output of `skarstrom run`, and, as `uncounted inflow fraction [mol/mol]`, in a new last column of `kpis.csv`. No existing KPI value changes.

### Fixed — paper fixtures no longer rewrite example decks in the legacy form
- The paper test fixtures build the generic mass-transfer coefficient model, so the full test tier no longer rewrites the example decks in the legacy form.

### Added — cylindrical particles (extrudates, fibres) in packed layers
- A packed layer has a particle shape: `sphere` (the default, and the shape of every existing deck) or
  `cylinder`, an extrudate or fibre of diameter `particle_diameter` = 2 r_f, taken as infinitely long.
  The linear-driving-force diffusion geometry follows the shape: an LDF constant of 8 on the radius
  (k = 8 D / r_f^2) and V/S = r_f / 2 for the film term, from Glueckauf's parabolic profile. The film,
  macropore, Knudsen and capacity-factor forms of the generic coefficient model use it; the micropore
  term stays that of a spherical crystal. Pressure drop, dispersion, the film correlations and the
  specific surface area keep d_p as an equivalent-sphere diameter.
- Registry leaf `layer[L].particle_shape`, deck edit `SetParticleShape` (Python `Layer.particle_shape`,
  `sim.edit` op `set_particle_shape`, `build_kinds()["particle_shape"]`), deck-view layer field
  `particle_shape`, and the `cylinder` LaTeX fragments of the resistance descriptors (the display
  equation takes the layer's shape). `MixedAdsorbentLayer` is at class version 7; older decks load
  as spheres and give bitwise the same results.

### Added — resolved adsorbent library metadata
- `data/adsorbents/library.resolved.json`: the adsorbent library with the engine's own resolution applied (isotherm kind tags and labels, parameters in engine order with units, source points in SI with a summary, completeness, property units and provenance, mass-transfer parameters, DOI URLs). `scripts/docs/gen_adsorbent_library.py` generates it and checks it against `library.resolved.schema.json`; a front end can embed it as it is. `library.merged.json` is unchanged.

### Changed — README: get started with the web interface or an AI agent
- The README's *Get started* section points people to the web interface and AI agents to the repository, with a one-line example prompt.

### Added — registry leaves, descriptors and a display equation for the mass-transfer resistances
- Each resistance of the coefficient model is a Boolean registry leaf,
  `adsorbent[A].kinetics[C].resistances.<tag>` (`film`, `macropore`, `knudsen` while macropore is on,
  `micropore`, `lumped`), and the capacity-factor mode is the leaf `kinetics[C].capacity_factor_mode`
  (`none`, `slope`, `secant`, `fixed`; while film or macropore is on). Setting them by path goes through
  `SetMassTransferResistance` and `SetCapacityFactorMode`, with their rules. A dual-rate slow site has
  `slow_resistances.<tag>` and `slow_capacity_factor_mode`.
- The parameters keep their flat names (`kinetics[C].k`, `.tortuosity`, `.slow_k`, ...) and are listed only
  while their resistance (or mode) is on. The former arrhenius leaf `kinetics[C].pre_exp_factor`
  (`slow_pre_exp_factor`) still resolves: it is the lumped `k` (`slow_k`).
- The `series_resistance` kind descriptor lists the resistances (tag, label, parent, whether the capacity
  factor scales it, parameters, LaTeX fragments for spheres and slabs, sources), the capacity-factor modes
  and the presets; the six former kinds are marked `legacy`. `ModelKindManifest()` emits the model kinds
  as JSON (also `skarstrom.model_kinds()`); `build::RateCoefficientPresets()` and
  `build_kinds()["rate_coefficient_preset"]` list the preset tags.
- `MassTransferEquationLatex(model, shape)` composes the coefficient's equation from the descriptor's
  fragments. The deck view's kinetics entries have `resistances`, `capacity_factor_mode`, `preset` (the
  derived preset tag, or `custom`), `equation` and `equation_slab`, and the same with `slow_` for a
  dual-rate slow site.
- Python: `set_rate_model(..., resistances=[...], capacity_factor_mode=...)`,
  `Adsorbent.set_rate_resistance(component, tag, on, site="fast")`, and the edits
  `sim.edit.set_mass_transfer_resistance` and `sim.edit.set_capacity_factor_mode`. `to_script` writes the
  switches of a custom model.

### Changed — the coefficient kind is always series_resistance
- A coefficient model reports the kind `series_resistance` (the deck view's `rate_coefficient`,
  `describe()`, `build::RateCoefficientKinds()`); the preset it matches is a separate, derived value.
  The former kind tags are still accepted by the builder, `set_rate_model` and `SetMassTransferKind`.
- A model created from the tag `series_resistance` has the class defaults (the lumped term only,
  k = 0.5 1/s); its terms no longer switch on when a parameter becomes non-zero. Set the switches instead
  (`resistances=` or the registry leaves). `SetMassTransferKind(..., series_resistance)` on an existing
  model keeps its switches, mode and values. Version-1 decks load with the switches their zero
  parameters meant, and their results do not change.

### Changed — example decks and library entries stored on the generic mass-transfer coefficient model
- The bundled example decks and the adsorbent library entries (`data/adsorbents/*.json`, `library.merged.json`) now store their mass-transfer coefficients in the `series_resistance` form (explicit resistance switches, capacity-factor mode, every parameter present) instead of the old fixed-combination classes. The file format changes only; results are unchanged, bit for bit. A new test checks this for every example deck.

### Added — water and humid CO2 parameters for three more library entries
- Lewatit VP OC 1065 and Purolite A110 (Low et al. 2023) now include water: the Young-type GAB isotherm (`gab_young`, Table 9, Eqs. 17-22), the limiting water heat of adsorption (Table 10) and the measured water isotherm points (288.25, 298.15 and 308.15 K).
- Triamine-grafted alumina (Grossmann et al. 2025) now includes the GAB water isotherm (Table 5), the water heat of adsorption and the CO2 weighted-average dual-site Toth (`toth_wadst`, Tables 4 and 6, referenced to T0 = 308 K).

### Changed — Lewatit VP OC 1065 CO2 isotherm is now the humid WADST fit
- The CO2 isotherm of `lewatit_vp_oc_1065_low2023` is the `toth_wadst` fit of Young et al. (2021) instead of the dry td-Toth fit of Low et al. (2023). At zero water loading it is the dry site of that fit, which differs from the earlier dry isotherm. The dry td-Toth parameters stay in the entry notes.

### Fixed — removing a component left an empty isotherm object
- Removing a component from an adsorbent (including loading a library adsorbent into a deck that lacks one of its components) now also drops an isotherm object that no component uses any more. Before, a library adsorbent with a Water isotherm loaded into a deck without Water left an empty isotherm in the deck, which the deck-to-script round trip could not reproduce. Results do not change: the empty isotherm was never evaluated.

### Changed — one mass-transfer coefficient model with a switch per resistance
- The `series_resistance` coefficient (`MassTransferCoefficientSeriesResistance`, cereal version 2) is now
  the one coefficient model: external film, macropore (with a Knudsen sub-switch), micropore and a lumped
  fitted coefficient (k with an optional activation energy), each switched on or off explicitly and added in
  series, and an explicit capacity-factor mode (`none`, `slope`, `secant`, `fixed`). Every parameter is kept
  whatever its switch, so switching a term off and on restores it.
- The older kinds (`constant`, `arrhenius`, `macropore`, `macropore_knudsen`, `haynes`, `macropore_capacity`)
  are presets of it. Decks and library entries that store them still load (the old classes are kept as
  load-only types) and are converted on load; each preset is evaluated in the old class's operation order,
  so results are bit for bit those of the old kind. Every old tag is still accepted by the builder,
  `set_rate_model` and `SetMassTransferKind`, and the reported kind is the preset the switches match.
  Version-1 `series_resistance` archives load with the switches their zero sentinels meant.
- New deck edits `SetMassTransferResistance` (one switch, fast or slow site; the last term cannot be
  switched off, Knudsen needs macropore) and `SetCapacityFactorMode`. Each dual-rate site has its own
  switches.
- New deck checks: no resistance on, or an enabled term with a parameter out of range, is an error; a film
  term with a zero film resistance factor, or a second-order LDF with a physical resistance, is a run-start
  warning.

### Changed — Lennard-Jones parameters cited to NASA TR R-132
- The Lennard-Jones parameters are now cited to Svehla (1962), NASA TR R-132, Table I(a). The values of all other components do not change. Octane (452.09 K, 6.362 Å) and toluene (472 K, 5.240 Å) take CoolProp's viscosity-fit pairs. Isopentane uses the n-pentane row (estimate). Octane D_m rises about 11 %, toluene about 2 %.
- C++: `ComponentData::source` (`LJSource`) and `Components::LennardJonesCitation(name)`.

### Added — Newton–Krylov cyclic steady state
- New CSS acceleration method `newton_krylov` (`settings.acceleration_method`, `AccelerationMethod::NEWTON_KRYLOV`): Newton's method on G(x) − x = 0 over the bed's differential state, with GMRES and a finite-difference product of the cycle map's Jacobian (one plain cycle per Krylov vector, run in a scratch copy so the logged run is untouched). Damped by the Glover rule, inexact (Eisenstat–Walker forcing), with a fallback to Anderson cycles when a Newton step does not reduce the residual. It reaches a CSS well below the stopping rule's tolerance, and from a warm start it needs one or two Newton steps. Off by default; the other methods' results are unchanged.
- `sim.css_history()` / `CSSRecord` report each Newton–Krylov solve: `newton_iterations`, `newton_cycles` (cycle equivalents), `newton_residuals`, `newton_krylov_vectors`, `floquet_multiplier` (the dominant Floquet multiplier estimated from the Krylov basis) and `newton_outcome`; the solver log at level *medium* prints the same.

### Changed — automatic releases
- Releases are automatic: the new *Daily release* workflow (`.github/workflows/daily-release.yml`) releases `main` once a day when it has changelog fragments and its CI is green. It cuts the changelog, commits "Release X.Y.Z" to `main` and starts the *Release* workflow, which tags, creates the GitHub Release and publishes to PyPI. The *Prepare release* workflow and its "Release X.Y.Z" pull request on `bot/release` are retired; a hand-picked bump or pre-release is now a manual run of *Daily release* (`bump`, `suffix`, `dry_run`). Releases can be paused with the repository variable `AUTO_RELEASE=false`. *Release* accepts a `ref` input (a commit on `main` to release) and never releases a development version. See `RELEASING.md`.

### Added — honest development versions
- Between releases `main` carries a PEP 440 development version, the next patch with `.dev0` (0.8.1.dev0 now, 0.9.1.dev0 after 0.9.0), so a source build never reports a released version. A development build from a git checkout also names its commit: `skarstrom --version`, `skarstrom.__version__` and `adsim::kVersionString` read e.g. `0.9.1.dev0+g0a19084` (new `ADSIM_VERSION_LOCAL` in `adsim/version.h`; read when CMake configures). Release builds are unchanged (`0.9.0`). New `scripts/release.py develop` and `check-dev`; CI fails if `main` has an already-tagged version without a dev marker.

### Changed — reported KPIs on the exact integrals
- The reported KPIs (purity, recovery, productivity, specific electrical energy, production rate, `mass_balance_error`, and the moles fed behind the reaction KPIs) now use the KPI quadratures the solver integrates alongside the solution, not the trapezoid over the logged samples. Reported KPIs move in about the fourth significant figure or below (1e-7 to 2e-5 relative on Perez 2019 A–C). The trapezoid values are the new `trapezoid_*` fields of `KPIRecord` (Python `sim.kpis()`, `kpi_table()`, CLI `--json`, the KPI manifest). They replace the `quadrature_*` fields and `quadrature_mass_balance_error` (renamed `trapezoid_mass_balance_error`) added in this release's KPI quadratures entry, which never shipped. An endpoint without quadratures (turned off, or a failed step) falls back to the trapezoid. `KPIParams::integration_` now defaults to `KPIIntegration::QUADRATURE`.
- At an outlet, an endpoint's component flow, logged and integrated, is its molar flow times the bed-end face mole fraction the species balance convects, not the bed-end average (#171). Gas leaving through an inlet (a back-flow) is counted the same way. The cycle component balance now closes to 1e-7 to 3e-7 on Perez 2019 A–C, the same as the face fluxes (9e-6 to 2e-5 before). The logged stream composition keeps the bed-end sampling, so connected streams are unchanged. A buffer tank's average composition is built from the component flows, so it moves by the same small amount.
- `productivity_volume` and the bed-volume space-time yield divide by the packed cells' volume, without the two ghost cells (and without void end cells) (#201). `productivity_volume` rises by (N+2)/N for N cells.

### Added — humid DAC breakthrough example
- Example deck `Illustrative_Humid_DAC_Breakthrough`: a non-isothermal breakthrough of 400 ppm CO₂ in humid
  N₂ (y_H₂O = 0.0115, 49 % RH at 20 °C, 1 bar) on the APDES-NFC library adsorbent, with the GAB water
  isotherm, the humid Toth CO₂ isotherm that reads the adsorbed water loading, LDF kinetics and the water
  heat of sorption. An integration test checks that the run is healthy and the mole balances of all three
  components close, that water breaks through first and the outlet loadings reach the GAB and humid Toth
  values at the local state, that a dry feed reaches the lower dry CO₂ capacity, and that the temperature
  peaks before the CO₂ front.
- `docs/isotherms.md` evaluates the APDES-NFC dry and humid loadings at the feed state; the TSA tutorial
  (`docs/tsa-regeneration.md`) has a "Humid feeds" section.

### Added — reaction KPIs and reaction-rate series
- Reaction KPIs, configured by a key reactant, the products to report and a space-time-yield basis (`kpi.reaction.key_reactant`, `kpi.reaction.product[C]`, `kpi.reaction.basis`; `build::SetReactionKPI`; Python `sim.kpi.track_reaction(...)`). Per cycle, from the moles the reactions made in the bed and the key reactant's moles fed: `conversion` X_A = -G_A / F_A,in on the key reactant's record; `selectivity` G_P / (-G_A), `reaction_yield` G_P / F_A,in and `space_time_yield` (kg per kg of catalyst, or per m3 of bed, per second) on each product's record; the cycle's `peak_temperature` with its position and time, and `reaction_generation`, on both. Selectivity and yield are plain molar ratios, without stoichiometric normalisation. The key reactant's moles fed are its KPI feed endpoints, or every endpoint's inflow of it when it has none. The new `KPIRecord` fields are in `Simulation::KPIs()`, `sim.kpis()`, `kpi_table()`, the CLI's `--json` and `kpis.csv`, and the KPI manifest (flagged `reaction`); records of a deck without reactions are unchanged, and so is its `kpis.csv`. The deck view gains an optional `reaction_kpi` section (view version unchanged). A component removed from the deck leaves the reaction KPIs.
- The rate of each reaction is reachable like the other logged series: `Simulation::Series` / `Profile` take a `reaction` (name or ID, with `adsorbent` to pick the solid), Python `sim.series("reaction_rate", reaction="SMR")` / `sim.profile(..., reaction=...)`, `sim.series_reactions()` and `skarstrom.reaction_variables()`.

### Added — water and humid parameters in the adsorbent library
- The APDES-NFC library entry (`apdes_nfc_stampi2020`) now includes water: the GAB isotherm of Stampi-Bombelli et al. (2020), the water rate constant and heat of adsorption, and the humid modified Toth for CO2 (`toth_humid`) with the corrected γ and β of the 2022 correction. At zero water loading it reduces to the dry fit.

### Added — mixed adsorbent layers documented, with an example deck
- New documentation page [Mixed Adsorbent Layers](https://samaffleck.github.io/skarstrom/mixed-layers/): how a layer's composition is stored and checked, the mixing rules with their equations, the shared-temperature assumption, mixture versus thin layers, per-solid results, and how to set a composition from Python and the CLI (`layer[ID].mass_fraction[ID]`).
- New bundled deck `Illustrative_Diluted_Bed`: the Ward 2022 100 ccm CO2 breakthrough on activated carbon diluted with 30 % glass beads by mass in a mixed layer (illustrative, not a validated reproduction).

### Added — reactions enter the balances
- The heterogeneous reactions on a solid (`adsorbent[ID].reaction[ID].*`) now act in a run. Per cell, each reaction's rate (at the gas composition and pressure and the catalyst temperature: the gas's in LTE and isothermal runs, the solid's in LTNE) times its effectiveness factor and the solid's bulk density gives the component sources S_i = sum nu_i rho_b eta r, which enter the component balances; their sum enters the total balance, so a reaction that changes the number of moles moves the velocity field. The heat of reaction (Kirchhoff by default) enters the bed energy balance in LTE and the solid's in LTNE; an isothermal run has no heat term. Reactions add no unknowns, and a deck without reactions gives the same results as before.
- New logged series, only for a deck with reactions: `reaction_heat` (bulk, W/m3), `reaction_source` (per component, mol/(m3 s)) and the rate of each reaction on each solid (`"<reaction> Rate (<solid>)"`, mol/(kg s), `EquationLog::GetReactionRate`), listed in `SeriesManifest()` (`reaction_variables` for the rates). The adsorption source series `component_mass_source` and `energy_source` are unchanged.
- The Thiele effectiveness model is evaluated: the generalised (Aris-Bischoff) modulus of the key reactant for a spherical, isothermal particle (radius from the layer's particle diameter, the solid's density, D_eff = eps_p / tau times the cell's molecular diffusivity), integrated along the stoichiometry with an 8-point Gauss-Legendre rule down to the equilibrium concentration of a reversible rate. For a first-order rate it is eta = 3 / phi^2 (phi coth phi - 1).
- The mass-balance CSS methods, the cycle mole-balance diagnostic and its run-health check count the moles the reactions make, |in + G - out| / in, so a reactive deck can reach cyclic steady state. The reaction warnings are written to the run-start log.

### Changed — inert loadings are no longer solved
- The loading of a component on a solid where its isotherm is Inert is no longer a DAE unknown: it is held at exactly 0 (logged, in the KPIs and the per-adsorbent series as before). A pure catalyst or support solid no longer adds a loading unknown per component per cell. Decks with inert components solve a smaller system, so their results move by about the integrator tolerance (the re-saved example decks' embedded numbers change in the last digits), and a cycle state saved from such a deck before this change no longer fits its layout.

### Added
- Agent guide at the top of the "Using Skarstrom" half of `AGENTS.md`: check `skarstrom --version` and read the matching docs, prefer the wheel, run a few cycles first, treat run-health warnings as wrong answers, read "Matching Another Model" before comparing with another model, and where the machine-readable pointers are.
- The docs site publishes `llms.txt` (an index of the pages by nav section) and `llms-full.txt` (every page's Markdown in nav order), generated from the MkDocs nav by `scripts/docs/llms_txt_hook.py`. URLs follow `site_url`, so the released root and `/dev/` each point at themselves.

### Changed — documentation site shows the latest release
- The GitHub Pages root is built from the latest `v<semver>` tag with that tag's own configuration, so it
  describes the installable wheel. `main` is previewed under `/dev/` with a "not on PyPI yet" announcement bar.
  The site is rebuilt on every push to `main` and after every release.
- Convention: documented new names carry a "New in X.Y" note (AGENTS.md); applied to the run-health page and
  the `recovered_steps` statistic.

### Added — per-adsorbent series for mixed layers
- In a bed with a layer of several solids, the solver log now also holds each solid's own adsorbed loading, equilibrium loading, mass-transfer coefficient and (with dual-rate LDF) slow-site loading, per kg of that solid, named `"<component> Adsorbed Concentration (<adsorbent>)"`. The mass-weighted aggregate series are unchanged. Beds without a mixed layer log nothing new.
- `Simulation::Series` / `Profile` take an `adsorbent` (a name or deck ID); Python `sim.series(..., adsorbent=)` and `sim.profile(..., adsorbent=)` take a name, a deck ID or an adsorbent object. For a bed without a mixed layer the per-adsorbent series are read off the aggregate. `sim.series_adsorbents()` lists the adsorbents, `skarstrom.per_adsorbent_variables()` the variables. `save_logs` and the CLI's `--csv` logs write them as extra CSV files.
- `SeriesManifest()` (`skarstrom.series_manifest()`) lists every bed series variable with its log name pattern, unit and whether it is also logged per adsorbent.

### Added — documentation code blocks run in CI
- `scripts/docs/run_doc_blocks.py` executes every Python and shell code block of `docs/*.md` and
  `AGENTS.md` against the installed package and reports each block's file, line, result and time; CI runs
  it in the Python wheel job (about 35 s, each run capped at 3 cycles). `--full` runs the uncapped set,
  including blocks marked `<!-- long -->`, for a nightly run. `<!-- no-run -->` excludes a block and a
  hidden `<!-- doc-setup -->` block defines what a fragment assumes; the convention is in AGENTS.md.

### Fixed — documentation examples the engine rejected
- A call to `sim.edit.set_pump_kind` on a valve stream, `sim.stream_series` with a wrong argument list and
  an `evaluate_iast` call with a pressure array (AGENTS.md); a `fit_isotherm` example whose data were
  overwritten by the example before it, and one that wrote a fit of one isotherm kind into a deck of
  another (isotherm fitting); `enumerate(sim.steps)` formatted as a name (TSA regeneration); a variable
  and pressure path the example deck does not have (global variables); the evacuation pressure path of the
  NSGA-II example (parameterisation, Perez 2019); and several fragments that used
  names no earlier block defined.

### Changed — recovered integrator failures are quiet and counted
- SUNDIALS error messages go to the engine log instead of stderr: the solver replaces the SUNDIALS
  context's default error handler, so nothing from IDA is printed directly any more. Every IDA message
  appears in the log at level *high* (`IDA: ...`).
- A step that IDA fails but the engine's retry recovers is logged at *medium* as a "recovered step" with
  IDA's message (the chunked solver now logs these too). Only a step whose retries run out is logged at
  *low*, with IDA's last message. Results and retry behaviour are unchanged.

### Added — `recovered_steps` run statistic
- `IntegrationStats::recovered_steps` (C++ `RunResult.stats`), `result.stats["recovered_steps"]` (Python)
  and `stats.recovered_steps` in the CLI `--json` summary and `run.json`: the integrator failures the
  engine recovered by retrying. The run-health `STEP_RETRIES` measure reads the same count.
- Docs: starting a flow inlet into a bed at low pressure (ramp it over about 1 s) and what a recovered step
  means in the log (*Boundary conditions*).

### Changed — every cycle's KPIs and CSS record are kept
- `settings.max_cycles_to_keep` now limits only the logged series and profiles (the memory-heavy data).
  `sim.kpis()`, `sim.kpi_table()`, `sim.css_history()` and the CLI's `kpis.csv` / `css.csv` cover every
  cycle of the run: the solver records each cycle's CSS check (`CSSHistory`, `GetCSSHistory()`) when the
  cycle completes, as it already did for the KPIs. One record is about 200 bytes, so a 2000-cycle run adds
  well under 1 MB. Results are unchanged.

### Added — DAC breakthrough example and kinetics documentation
- Example deck `Illustrative_DAC_Breakthrough` (script `examples/illustrative_dac_breakthrough.py`): an
  isothermal 400 ppm CO₂ breakthrough on the Lewatit VP OC 1065 library adsorbent using the dual-rate LDF
  and the series-resistance coefficient together. An integration test checks its mole balances, the early
  front and slow tail, and that split = 1 with unit capacity factor and no micropore term reproduces the
  LDF + Haynes run bit for bit.
- `docs/kinetic-models.md` has a "Which to use for direct air capture" section and one notation for both
  kinetic sections; `docs/python.md` and the deck-builder kind list name `dual_rate_ldf`,
  `series_resistance` and `macropore_capacity`.

### Added — series-resistance LDF coefficient
- A **series-resistance (Glueckauf) LDF coefficient** (`MassTransferCoefficientSeriesResistance`,
  kind `series_resistance`): 1/k = f K r_p/(3 k_f) + K τ r_p²/(15 ε_p D_m) + r_c²/(15 D_c), external
  film (k_f from the layer's film correlation, as `haynes`), macropore and micropore resistances in
  series, with the local capacity factor K = ρ_p ∂q*/∂c from the isotherm slope (secant where the
  slope is not positive, floored at 1; or a fixed `capacity_factor`) and an Arrhenius micropore
  diffusivity D_c = D_c0 exp(−E_a/RT). Each term is switched off by its parameter. With the
  micropore term off and K = 1 it equals `haynes` bit for bit. Defined once in `model_kinds`, so the
  registry (`kinetics[C].crystal_radius`, `.micropore_diffusivity`, ...), the builder and Python
  `model_kinds()` pick it up. Existing decks are unchanged.

### Added — run-health warnings
- Cheap checks after every cycle flag a run that completes but should not be trusted, as structured
  warnings `{code, value, threshold, cycle, step, suspects, hint}`: `MOLE_FRACTION_SUM` (the gas mole
  fractions drift from summing to 1), `MASS_BALANCE_STUCK` (a component's cycle mole balance stays open
  while the end-of-cycle state has settled: a model error, not slow CSS) and `STEP_RETRIES` (many rejected
  integrator attempts per accepted step). Thresholds leave every example deck and paper case silent
  with margin; the measured distribution is in the new docs page *Run health*.
- `RunResult.healthy` and `RunResult.health_warnings` (C++), `result.healthy` and `result.warnings`
  (Python), `Simulation::RunHealth()` / `sim.run_health()` with the per-cycle measures. The run status,
  exit code and results are unchanged. The solver logs the warnings once at the end of the run (LOW).
- CLI: the `--json` summary has `healthy` and `run_health` (structured; their messages are also appended
  to `warnings`), the text summary a `Health:` line, and run-health warnings go to stderr even with `-q`.
- Switches `settings.warn_mole_fraction_sum`, `warn_mass_balance_stuck` and `warn_step_retries` (on by
  default; `WarningSettings` class version 2), listed in the warning
  manifest with their `code`.

### Added — dual-rate LDF rate model
- New rate model `dual_rate_ldf`: two parallel LDF sites share the component's equilibrium loading. The fast site holds the fraction `split` of q*, the slow site the rest, and each site has its own coefficient model of the same kind (registry leaves `adsorbent[A].kinetics[C].split` and `slow_<name>`, e.g. `slow_k`). The slow-site loading is a new state variable. It has its own initial condition, it is part of the CSS state test and the warm-start remap, and it is logged as `slow_adsorbed_concentration`. With `split = 1` the model is the first-order LDF exactly, with no extra unknown. Use it for the slow uptake tails of direct-air-capture breakthroughs (Stampi-Bombelli et al. 2024, doi:10.1021/acs.iecr.4c01392). Decks that do not use the new model load and run unchanged.

### Changed — the Python package takes component formulas from the engine's component manifest
- The formula → CoolProp name table behind `sim.steps[0].bottom.y["CO2"]` and the other typed mappings is read from the component manifest (once per process) instead of a copy in `model.py`. More formulas and CoolProp aliases are accepted than before.

### Added — `skarstrom.component_aliases()` and reference-client tests
- `skarstrom.component_aliases()` returns the formula and alias → CoolProp name table.
- Tests that act as a reference client of the engine's views: for every bundled deck the deck view validates against its schema and every value sets back by its path; every `sim.edit` cascade and kind (read from `model_kinds()`) leaves a deck that passes `check()` and round-trips; the manifests are non-empty and consistent.
- Docs: "Views and manifests" in the Python guide.

### Changed — one definition per model kind
- The kind descriptors of `adsim/objects/model_kinds.h` are now the single source for each model kind. They provide the builder's kind lists, the registry's entries for each kind's parameters (units, bounds, labels, tunable flag), the isotherm kind tags and flags (`IsothermKindString`, `IsCompetitiveIsothermKind`, `IsWaterCoupledIsothermKind`, `PairedIsothermKind`), the IAST family table and the isotherm fitter's kind list. A test checks that the descriptors agree with the model classes (names, order, defaults), the registry and the fitter's default parameters.
- The registry output of every example deck is unchanged. The one visible difference is a display label: the ramp time of an exponential temperature or flow profile is now named "exponential ramp time", as it already was for pressure profiles.

### Added — KPI diagnostics and Cp provenance in the display manifests
- The KPI manifest lists the `KPIRecord` diagnostics (`quadrature_*` KPIs, `mass_balance_error`, `quadrature_mass_balance_error`) after the reported KPIs, with `diagnostic: true`. The reported set and `sensitivity::KPINames()` are unchanged, and the CLI tables and `kpis.csv` leave the diagnostics out.
- The component manifest gives each component's `cp_species` and `cp_source` and a top-level `cp_reference`. **Changed:** `ComponentManifest()` / `skarstrom.component_manifest()` now return `{cp_reference, components}` instead of a bare list.

### Added — registry paths for the cost estimate, the sensitivity study and KPI tracking
- `kpi[Component].tracked`, `cost.*` (plant, finance and operating values, `cost.vessel.*`, `cost.heat_exchanger.*`, `cost.compressor[N].*`, `cost.vacuum_pump[N].*`, `cost.adsorbent[ID].cost_per_kg`) and `sensitivity.*` (the stored study's seed, Morris and Monte Carlo settings). Python: `sim.kpi_tracked`, `sim.cost`, `sim.study_settings`.
- A test checks, leaf by leaf, that every editable value of every example deck and of a deck with every reaction kind has a registry path; the leaves that are structure (set through `deck_edit.h` / the builder), values of a variant not in use, legacy fields or run results are listed in the test with their reason.

### Added — complete deck-editing API
- `adsim/objects/deck_edit.h` covers every structural edit a front end makes, each with its cascade: `AddLayer` / `RemoveLayer` / `MoveLayer`, `AddStep` / `RemoveStep` / `DuplicateStep` / `MoveStep`, `AddStream` / `RemoveStream`, `ConnectEndpoints`, and kind switches that keep every parameter the old and new kinds share (same name and unit): `SetIsothermKind`, `SetMassTransferKind`, `SetDispersionKind`, `SetHeatDispersionKind`, `SetInternalHeatTransferKind`, `SetExternalHeatTransferKind`, `SetParticleHeatTransferKind`, `SetBoundaryConditionKind`, `SetStreamKind`, `SetFlowKind`, `SetProfileKind`, `SetPumpKind`, `SetPumpEfficiencyKind`, `SetPumpPowerKind`. Also `EnsureIds` (stable IDs by first appearance, connection pair ids 1..N), `RepairConnections`, `PruneBufferTanks`, `SyncKpiConfigToComponents` / `PruneKpiConfig` and `FillDeckGaps`.
- `adsim/objects/model_kinds.h`: one descriptor per model kind (tag, label, ordered parameters with unit, default, bounds and tunable flag; isotherms also carry their IAST family and fitter flags) and `ModelFields`, which binds a live model's parameters to the descriptor names.
- Python: `sim.edit` (`skarstrom.Editor`) exposes the cascades by kind tag, and `skarstrom.model_kinds()` lists the descriptors.

### Changed
- The builder's `Connect` gives a new connection a pair id no other connection of the deck uses.

### Changed — one definition of the gas constant and the standard atmosphere
- `kIdealGasConstant` and the new `kStandardAtmosphere` (101325 Pa) in `adsim/math/constants.h` replace the literals in the expression parser, the boundary-condition defaults and the initial-condition pressure default. Results are unchanged.

### Added — merged adsorbent library file
- `scripts/docs/gen_adsorbent_library.py` also writes `data/adsorbents/library.merged.json`, the validated catalogue with every entry's provenance and serialised adsorbent in one file, in the order of the docs page; `--check` (run in CI) fails when it is out of date.

### Added — deck view, view schema and display manifests for integrators
- `adsim::DeckView` (`adsim/objects/deck_view.h`; Python `Simulation.deck_view()`): a read-only JSON view of a deck's structure. Each node carries the parameter-registry entries that belong to it (path, value, text, unit, bounds, choices, label). `DeckViewSchema()` (Python `skarstrom.deck_view_schema()`) is its JSON Schema, with the builder's kind names as enumerations.
- Display manifests in `adsim/objects/manifests.h` and the Python package: KPIs (`kpi_manifest`), unit categories with suggested units resolved by the unit parser, plus `check_unit` (`unit_manifest`, `check_unit`), advisory warnings (`warning_manifest`), example decks (`example_manifest`, declared in `examples/example_decks.json`) and components (`component_manifest`). The unit parser exposes `UnitCategoryOf` and `UnitOverrideSymbols`.
- Docs page "Deck View and Manifests".

### Changed — CLI reads KPI columns and example families from the engine
- The `run` KPI table and `kpis.csv` take their columns from the KPI manifest. The `kpis.csv` headers and order are unchanged; the terminal table now shows production rate before the energies. `skarstrom examples --json` takes each deck's family from the example manifest.

### Changed — one ideal-gas heat capacity set per component, to 1000 K
- Each component's ideal-gas heat capacity polynomial (`ideal_gas_heat_capacity.h`) now holds one NASA TM-4513 coefficient set, the low-temperature one, valid to 1000 K. The 1000–6000 K set is dropped: adsorption processes stay well below 1000 K. Above 1000 K the value at 1000 K is used (as below the lower limit). Results do not change below 1000 K.
- C++: `NasaPolynomial` is `{t_min, t_max, a}` (a0..a6); `t_mid`, `low` and `high` are gone.
- The display name of the default gas heat capacity mode is now "Ideal gas" (was "Ideal gas Cp(T)"); the registry name is unchanged (`ideal_gas`).

### Changed — paper decks hold gas in the bed voids only
- The Perez 2019 and Ward & Pini 2024 decks hold the gas in the bed voids only, as the papers do (Perez et al. 2019, SI Eqs. S1, S2, S6; Ward & Pini 2022, Eqs. A1, A2, A4): the adsorbent's `particle_void_fraction` is 0, and the particle voidage stays in the Perez decks' macropore LDF coefficient, so the rate is unchanged. Results move by up to 1.1 pp (Perez F purity 75.65 → 76.78 %); five Perez bounds are loosened to the new measured errors.

### Added — provenance of the ideal-gas heat-capacity table as data
- `NasaPolynomial` gains `species` (the TM-4513 species label) and `source` (its data-source code, or Air's mixing note); new `kIdealGasHeatCapacityReference`. No numeric change.
- Python: `skarstrom.ideal_gas_heat_capacity_reference()`, `ideal_gas_heat_capacity_source(component)` and `components_with_held_heat_capacity()`.

### Fixed — slow-tier CSS tests on the Perez 2019 decks
- `CSSAndersonDecks` and `CSSDistanceDecks.Perez2019EReportsTheRemainingDistance`
  use stops and reference KPIs re-measured on the current `Perez2019_A` and
  `Perez2019_E` decks. The decks' constant gas heat capacity moved the plain
  stops (A: 48 → 47, E: 205 → 206) and the long-run reference KPIs, so the
  tests' earlier constants no longer matched. No tolerance changed.

### Added — KPI quadratures
- The solver integrates each endpoint's molar flow in and out per component, its pump or compressor power, the buffer-tank summary integrals and the species flux through the bed faces as IDAS quadrature states alongside the solution. KPIs from these integrals are reported beside the trapezoid KPIs (which stay the reported values) as `quadrature_purity`, `quadrature_recovery`, `quadrature_productivity_mass`, `quadrature_productivity_volume`, `quadrature_energy_consumption` and `quadrature_production_rate`, with the cycle mole-balance error from either (`mass_balance_error`, `quadrature_mass_balance_error`), in `sim.kpis()`, `kpi_table()` and `--json`. Quadrature error control is off, so runs and reported results are unchanged.
- Per-step mole balance (column inventory change against the integrated endpoint and face flows; for a step with one open end, the inventory-difference cross-check of its flow), in the solver log at the High level and in `BoundaryLog::GetStepBalance`.

### Added — CO2 isotherms that depend on adsorbed water
- Two isotherm kinds for CO2 on sorbents where adsorbed water raises the CO2 capacity. In both, the CO2 loading depends on the adsorbed loading of the component named `Water` on the same adsorbent, in the same cell. Water keeps its own isotherm (for example `gab` or `gab_young`) and its own rate model.
  - `toth_wadst` is the weighted-average dual-site Toth of Young et al. (2021, Energy Environ. Sci. 14, 5377), a dry and a wet temperature-dependent Toth site weighted by exp(-A / q_w).
  - `toth_humid` is the humid Toth of Stampi-Bombelli, Storione and Mazzotti (2020, Adsorption 26, 1183; corrected 2022): Toth 2, with the capacity divided by (1 - gamma q_w) and the affinity multiplied by (1 + beta q_w).
  - The defaults are the papers' Lewatit VP OC 1065 and APDES-NFC values. With no water adsorbed, or no `Water` component, each kind is its dry Toth exactly.
- Isotherms can read the adsorbent's actual loadings (`IsothermUpdateParams::q_map`); only the new kinds use them.
- At the start of a run, a deck with these kinds takes one more equilibrium pass, so CO2 starts in equilibrium with the initial water loading.
- The IAST mixing rule rejects these kinds with a deck-check error. A deck that uses them without a `Water` component gets a warning.
- The isotherm fitter supports both kinds. A point's water loading is `isofit::Point::q_w`, or `water_loading=` in `skarstrom.fit_isotherm`. Dry points fit the dry Toth and humid points fit the water terms; a block the data cannot identify is held.
- `skarstrom.evaluate_isotherm` takes `water_loading=`, and `adsim::EvalIsotherm` and `IsostericHeat` take `q_water`.
- Existing kinds and decks are unchanged.

### Changed — the engine links IDAS instead of IDA
- The `adsim` library now links SUNDIALS IDAS only (it was linked against IDA and IDAS, with IDA's copies of the shared entry points winning). IDAS has every IDA entry point, so runs are unchanged (the end state and the integrator counters of six example decks are bit-identical), and its forward sensitivities can act on the solver's own integrator.

### Added — prototype: cycle-map Jacobian-vector products by forward sensitivities
- Internal, experimental `CycleJacobianVector` (`adsim/solver/cycle_sensitivity.h`): one cycle of a single-bed deck without connections with IDAS forward sensitivities along given directions of the initial differential state, returning the end-of-cycle state and Φ_x·v. The sensitivities restart with the integrator at every step switch. `SolverData` gains a re-initialisation observer for it (null by default). Not exposed in Python. The measured cost and accuracy, and where it fails (across the step switches of a PSA cycle), are in the Cyclic Steady State page, "Cycle-map Jacobian by forward sensitivities".

### Added — Haghpanah et al. (2013) four-step 13X PVSA validation
- New paper suite `Haghpanah2013Test` (`core/test/papers/haghpanah_2013/`) and seven bundled decks with their example script `examples/haghpanah_2013.py`: the four-step CO₂/N₂ PVSA on zeolite 13X of Haghpanah et al. (2013, doi:10.1021/ie302658y), with the paper's loading-dependent LDF coefficient, exponential pressure profiles and compressor/vacuum-pump energy. Cases: the Sect. 6.1 reference design, the five minimum-energy designs of Table 6 (compared with Haghpanah's energies and with Glover et al. 2026, arXiv:2606.21523, Table 4), and Glover's CSS benchmark design (dominant multiplier 0.9513 against 0.9509).
- Purity, recovery and productivity of the Table 6 designs agree with Glover's runs within 1.6 pp and 3.4 %; the specific energy is 12 % above Table 6 at evacuation pressures of 0.02–0.03 bar and the Sect. 6.1 purity 9 pp below the paper (open; attribution in the paper README).

### Changed — paper decks use their paper's gas heat capacity
- The Casas 2012, Ferré 2026, Nguyen 2023, Estupiñan Perez 2019, Vysyaraju 2024, Ward & Pini 2022 and Ward & Pini 2024 decks now use the constant gas heat capacity mode with the paper's value: the printed constant where there is one (30.7 J/(mol K); per-kilogram NIST values converted with each component's molar mass; Ward & Pini 2022's single 840 J/(kg K) given to each component per kilogram, so every CO₂/He mixture has 840 J/(kg K)), and the mean of the ideal-gas Cp0 over 298–373 K for Casas 2012, which states that window but prints no value. Nguyen 2023 also takes the adsorbed-phase heat capacity from the gas, as the paper does. Arora & Hasan 2021 and Nguyen 2022 keep the default. The per-paper table is in `core/test/papers/README.md`.
- **Results move** slightly for these decks (at most 0.06 pp in a purity or recovery); every validation bound holds. The example decks and the example scripts are updated.

### Added — packed-bed film correlations
- Each packed layer has one gas-particle film correlation, `layer[ID].film_correlation` (Python `layer.film_correlation`, builder `set_film_correlation`): `wakao_funazkri` (default), `gunn` (Gunn 1978) or `ranz_marshall` (Ranz and Marshall 1952). By the heat-mass analogy the same correlation gives the particle Nusselt number of the Film gas-solid heat transfer model and the Sherwood number of the Haynes rate coefficient's film resistance. The default is the Sherwood number used before, so existing decks give the same results bit for bit. Ranz-Marshall is a single-sphere correlation and the run log warns when a layer selects it. Sources, validity ranges and the points still to be confirmed are in docs/transport-correlations.md.

### Changed — deck format
- `MixedAdsorbentLayer` is at cereal class version 6 (the film correlation); older decks load with the default, Wakao-Funazkri. The packed path of the Film gas-solid heat model now evaluates the Wakao-Kaguei-Funazkri cube root as the Sherwood number always has (`pow(Pr, 0.3333333)`), a relative change below 1e-7.

### Added — warm-started optimisation and sensitivity studies
- `CycleStateCache` and `RunWithStateCache` (`adsim/solver/state_cache.h`): a cache of cyclic steady states keyed by the decision vector, owned by the caller. Each run starts from the state of the **nearest** point evaluated so far (Euclidean distance in the variables scaled to [0, 1] by their bounds), through the ordinary warm-start path (grid remap, stretched histories). A state that does not fit the deck (another structure) is skipped with a note, a warm-started run that fails is repeated cold, and only runs that reached CSS are cached, so decks without a CSS check and fixed-cycle studies run cold as before. Python: `skarstrom.StateCache` and `skarstrom.optimisation.run_warm`.
- `OptimizeSimulation` (`adsim/solver/optimisation.h`) and `skarstrom.optimisation.optimise`: the whole single-objective loop over registry paths (`GlobalOptimizer`, MaxLIPO with a trust region), the cost from the candidates' KPIs. Candidates are warm-started from the cache by default (`warm_start=False` turns it off); the optimum is re-run from the deck's initial conditions and that cold value is the reported cost, next to the search's own value (`search_cost`). Every evaluation reports whether it was warm, its cycles and wall time. `GlobalOptimizer` also takes plain bounds and an objective of the candidate vector, and exposes `CurrentPoint()` and `GetBestValue()`.
- Sensitivity studies warm-start each run from the nearest earlier run's CSS, keyed by the run's probability coordinates (`sa::EvaluateSample` overload with a cache; Python `Study(warm_start=True)` by default, one cache per worker process; CLI `skarstrom sensitivity --no-warm-start`). Samples report `warm`, `cycles_run`, `css_reached` and `note`.
- Measured savings and the agreement with cold runs are in the cyclic-steady-state documentation (*Warm-started optimisation and studies*). Runs outside optimisation and studies are unchanged.

### Changed — the gas heat capacity is the ideal-gas Cp0(T) at the local temperature
- The default gas heat capacity is now each component's ideal-gas heat capacity C_p0,i(T), evaluated at the local gas temperature in every cell. It comes from the NASA 7-coefficient polynomials of McBride, Gordon and Reno (1993, NASA TM-4513), with the source of every species in `ideal_gas_heat_capacity.h`. It replaces CoolProp's value evaluated once at the initial-condition pressure and temperature and held for the run. The initial temperature is now only a start: editing it no longer changes the cyclic steady state (#145), and a TSA cycle's gas heat capacity follows its temperature.
- The polynomials cover 33 of the engine's 34 components; Air is built from N2, O2 and Ar at CoolProp's air composition. Each one agrees with CoolProp's ideal-gas Cp0 within 1 % (light and permanent gases) or 2 % (others) from 200 to 800 K; the table is in the Equation of State page. Hexane, which has no TM-4513 entry, keeps the held CoolProp value, and a run-start warning says so.
- **Results move** for every deck in the default mode. The example decks are re-saved.
- The registry name of the mode is now `ideal_gas` (`fluid.gas_heat_capacity_mode`: `ideal_gas`, `constant`); `coolprop` is still accepted as its former name. In C++, `GasHeatCapacityMode::IDEAL_GAS`, with `COOLPROP` kept as an alias.
- The *Gas phase* adsorbed-phase heat capacity follows the adsorbed phase's temperature. Kirchhoff heats of reaction integrate the heat capacities exactly.
- `Fluid::MolarHeatCapacity`, `MixtureHeatCapacity` and `AdsorbedPhaseHeatCapacity` take the temperature; new `MolarEnthalpyChange`, `HeatCapacityPolynomial` and `ComponentsWithHeldHeatCapacity`. Python: `skarstrom.ideal_gas_heat_capacity(component, T)`.
- `CSSStartIndependence` gains hot-deck and cold-deck starts: the deck's own initial temperatures edited by ±40 K.

### Added — estimated distance to cyclic steady state
- Every CSS check now estimates how far the run still is from the cyclic steady state: the convergence rate ρ from the decay of the last few end-of-cycle state changes, and the remaining distance ≈ last change × ρ/(1−ρ), in the norm of `css.state_tolerance` and as a multiple of it. It is reported in the solver's CSS log lines, as `distance_estimated`, `convergence_rate`, `distance`, `distance_ratio` and `distance_note` on `sim.css_history()` records, in the `css` entries of `skarstrom run --json` and in `css.csv`. The cycles right after an acceleration jump, and windows that are not a monotone decay, report "not estimated" with the reason.
- A run that stops at CSS more than 100 state tolerances from it (by this estimate) logs a warning. The stopping rule is unchanged: no result moves.

### Added — a layer's mass fractions can be expressions
- A layer's mass fractions are expressions over the deck variables, like other deck values: a two-solid blend can be written as `x` and `1 - x` with a deck variable `x`, and a sweep or a sensitivity study varies `variable[x]`. The registry path `layer[ID].mass_fraction[ID]` is now an Expression parameter, so `--set`, `sim[...] = "1 - x"` and `layer.set_composition({"13X": "x", "Glass beads": "1 - x"})` accept text. The composition check uses the evaluated fractions, shows the formulas with their values when the sum is off, and reports a fraction whose formula does not evaluate. The blend edits (`AddSolidToLayer`, `SetLayerMassFraction`, `RemoveSolidFromLayer`) refuse a layer whose fractions include a formula, with nothing changed.
- `MixedAdsorbentLayer` archive version 5: the fractions are written as expressions. Older decks load with their numbers unchanged, bit for bit.

## [0.8.0] — 2026-11-07

### Added — CSS stops verified against a long reference
- A slow-tier test (`CSSReference`) checks plain, Aitken and Anderson stops
  and a perturbed warm start against a long reference run, on eight example
  decks. It compares the full end-of-cycle state (loadings, mole fractions,
  temperatures and pressure), the endpoint histories and the KPIs. Every
  distance must be within c times the stop's state tolerance, with one bound
  (c <= 100) for all decks and methods. The measured c is at most 37.
- `docs/cyclic-steady-state.md` tabulates c per deck and method, gives the
  reference drift, and lists the decks left out and why.

### Added — CSS start independence verified
- A slow-tier test (`CSSStartIndependence`) runs eight example decks to CSS
  from the shipped start, a clean bed, a feed-saturated bed, a hot and a
  cold bed (+-40 K, through the warm-start API) and, where one exists, a
  neighbouring deck's CSS. Every start must reach the shipped start's CSS
  within c <= 100 times the state tolerance, in the full state, the
  histories and the KPIs. The measured c is at most 74 (Perez 2019 E), and
  no deck has a second steady state.
- `docs/cyclic-steady-state.md` tabulates the result, and explains why the
  hot and cold starts do not edit the initial temperature: with CoolProp
  gas heat capacities that also changes the model for the whole run.

### Added — grid sequencing benchmark
- A slow-tier test (`GridSequencing`) compares three ways of reaching a
  fine-grid cyclic steady state on six example decks: the fine grid from
  cold, a coarse grid to CSS followed by a warm-started fine grid, and three
  levels (N/4, N/2, N cells). It asserts that every path reaches the same CSS
  within the CSS reference bound and that the warm-started fine level needs
  fewer cycles than the cold run; timings are printed, not asserted.
- `docs/cyclic-steady-state.md` tabulates cycles and wall time per path and
  recommends when sequencing pays: 1.4-2.1x on the slower VSA decks, nothing
  on a fast TSA deck or the PSA deck; a grid-refinement study should always
  warm-start each level from the previous level's CSS.

### Changed — TSA tutorial heated by a heating medium
- The illustrative TSA deck (`Illustrative_TSA_13X`) and its tutorial now
  heat with a 150 C medium (steam or hot oil) and cool with 25 C water.
  Both pass through a jacket on the wall and an internal heat exchanger in
  the packing, replacing the 30 W heater and the -12 W cooler. The deck's
  results change: CSS at cycle 27, CO2 purity 86.3 %, recovery 96.0 %,
  thermal energy 10.9 MJ/kg, all of it from the medium duty.
- The tutorial explains the choice, with a table showing that a 100 C
  jacket alone is limited by the bed-to-wall heat transfer on this column.

### Added — heating-medium verification
- Analytic heat-up tests against closed forms: the jacket heating the wall
  alone, the jacket heating wall and bed (exact two-node solution), and the
  internal exchanger heating the bed alone.
- `sk.to_script` writes a step's heating medium (its temperature, jacket
  coefficient and internal exchanger). A ramped medium temperature is left
  as a comment, since the builder cannot create the ramp yet.

### Added — inert support solids in the adsorbent library
- Five non-adsorbing support solids for structured contactors, each a
  library material of the new family `support`: cordierite (dense crystal),
  pure aluminium, stainless steel 304L and 316L, and alumina-silica ceramic
  fibre paper. Mix one by mass with a sorbent in a monolith or laminate
  layer's composition (`sim.add_library_adsorbent("cordierite")`). Every
  value is cited (USGS Bulletin 2131 and Open-File Report 88-690, Ho, Powell
  and Liley 1972, ANL-75-55, Headley et al. 2019); the ceramic paper's
  thermal conductivity has no citable value at adsorption temperatures and
  keeps the engine default, as its entry says.
- Library catalogue: a property may carry a `temperature_table` (values
  against temperature, transcribed from the source); the engine uses the
  constant value at 300 K. Support entries need density, heat capacity and
  thermal conductivity instead of a particle size, and their particle
  voidage is 0 by convention (provenance `convention`).

### Added — heat in monolith and laminate layers
- Heat-dispersion model `channel` for structured layers: the gas conducts over the open frontal area, λ_f = OFA·k_g, under LTNE; under LTE the single temperature sees OFA·k_g + (1 − OFA)·k_s.
- Axial conduction through the solid of a structured layer under LTNE, λ_s = (1 − OFA)·k_s, with the face conductance of the two half cells in series. It is zero on faces that touch a packed layer or a void and at the bed ends; packed beds are unchanged.
- Verification tests `StructuredHeat.*`: wall-to-solid and gas-to-solid relaxation against the analytic exponentials, steady Fourier conduction through the solid, energy closure, and packed beds free of solid conduction.

### Changed — structured layers take the column-wall flux through the solid
- Under LTNE, the whole bed-to-wall flux of a structured layer goes into the solid; the gas share is 0 instead of the open frontal area. Packed layers keep the ε_b split.
- The deck checks refuse Ruthven and Yagi–Kunii heat dispersion and Dixon and Leva wall coefficients on a structured layer, and the `channel` model on a packed one. The structured-layer warning about these closures is gone; the LTE warning stays.
- `build::SetLayerKind` to a structured kind installs `channel` heat dispersion and a constant h_i (replacing Dixon or Leva; a constant coefficient keeps its value). Switching back to packed restores constant heat dispersion.
- New run-start warning: a structured layer whose constant h_i is 0 while the column wall exchanges heat (h_o > 0 or a correlation, a fixed-temperature wall end, or a heating medium) is cut off from the wall; the warning names `layer[ID].internal_htc`.

### Added — structured layers: monolith and laminate geometry
- A layer can now be a monolith (square or circular channels) or a laminate
  (sheets with a gap) as well as a packed bed: `MixedAdsorbentLayer::kind_`
  with `StructuredGeometry` (cell density, wall thickness, sheet thickness,
  gap, washcoat thickness). Builder: `build::SetLayerKind`,
  `build::SetChannelShape`, `build::LayerKinds`, `build::ChannelShapeKinds`.
- The flow in a structured layer is laminar Hagen-Poiseuille,
  `K = OFA D_h^2 / (2 fRe)` with fRe 14.23 (square), 16 (circle), 24 (plates),
  and no inertial term; the layer's momentum model is not used. The open
  frontal area takes the bed void fraction's place (gas holdup, bulk density,
  dispersion area, heat split).
- Derived geometry for front ends: `LayerGeometrySummary` (open fraction,
  hydraulic diameter, specific surface, diffusion length, channel count,
  washcoat fraction).
- Parameter registry: a structured layer lists its kind's fields
  (`channel_shape`, `cell_density`, `wall_thickness` for a monolith;
  `sheet_thickness`, `gap` for a laminate; `washcoat_thickness`) and keeps
  `particle_diameter` while the packed-bed transfer closures still read it;
  `bed_void_fraction` and `momentum_model` are not listed for it.
- Deck checks refuse a geometry without an open channel. Run-start warnings:
  LTE with a structured layer (LTNE recommended), and the packed-bed closures
  a structured layer still uses.
- `MixedAdsorbentLayer` is serialised at version 4 (`Kind`,
  `Structured_Geometry`), `StructuredGeometry` at version 1. Older decks load
  as packed beds with unchanged results.

### Removed
- The unused `StructuredLayer` class.

### Added — structured layers: channel heat and mass transfer
- Reynolds number of a structured layer on the channel velocity and hydraulic
  diameter, `rho (|u| / OFA) D_h / mu`.
- Channel film coefficients: the fully developed laminar Nu = Sh of Shah and
  London (2.976 square, 3.657 circle, 7.541 plates), or Hawthorn's
  developing-flow form over the layer length with the new per-layer switch
  `layer[ID].entrance_effects` (`StructuredGeometry` v2).
- The macropore rate coefficients use Glueckauf's slab LDF `3 D_eff / l^2`
  (half the wall or sheet, or the washcoat) on a structured layer; Haynes uses
  the slab's film and pore resistances with the channel Sh. Packed beds keep
  `60 D_eff / d_p^2`, unchanged.
- New gas-solid model `film` (bed-wide): Wakao-Funazkri on packed layers,
  the channel Nu on structured layers. The constant model uses the layer's
  specific surface (`6 (1 - eb) / dp` for packed beds, unchanged).
- New dispersion model `taylor_aris`: `D_m + u_ch^2 D_h^2 / (kappa D_m)`,
  kappa 192 (circle; square as an approximation) and 840 (plates).
- `build::SetLayerKind` installs Taylor-Aris and `film` for a structured
  layer and restores the packed defaults when switching back.
- Deck checks reject Ruthven dispersion on a structured layer and Taylor-Aris
  on a packed one.
- Operating limits: a warning when a structured layer's channel Reynolds
  number passes 2000 (`settings.warn_channel_reynolds`, `WarningSettings` v1).
- Verification tests `StructuredTransfer.*` against each source's own result
  and a parallel-passage breakthrough against the LDF moment analysis.

### Added — packed and structured layers give the same breakthrough
- Verification tests `StructuredMetamorphic.*`: a packed Kozeny–Carman layer, a laminate and a square monolith with the same open fraction (bed void), sorbent mass, constant dispersion, constant LDF coefficient and matched permeability give the same breakthrough curve, isothermal (Henry) and non-isothermal under LTE (Langmuir with a heat of adsorption and wall exchange).

## [0.7.0] — 2026-11-06

### Added — Anderson acceleration of the approach to cyclic steady state
- New CSS acceleration method *Anderson* (`AccelerationMethod::ANDERSON`).
  It moves the slow fields (loadings, solid and wall temperatures, mole
  fractions) along a combination of up to four earlier cycle-to-cycle steps,
  so it can remove several slowly decaying modes in one jump, where Aitken
  removes one. It uses the same projection and the same re-seed check as
  Aitken. Measured CSS stops (plain / Aitken / Anderson): Perez 2019 E
  205 / 65 / 45, Nguyen 2023 X over 800 / 548 / 190, Perez 2019 A 48 / 32 / 35,
  at KPIs as close to a long reference run as the plain stop's. Decks that do
  not select it are unchanged.

### Changed — hint for varying a blend fraction
- The error for layer mass fractions that do not sum to 1 now also says how to
  vary one solid's fraction in a study: change the others with it (for two
  solids, x and 1 - x together at each point). A mass fraction is a number, not
  an expression. `docs/model-conventions.md` gives a Python loop and the CLI
  form, and says that a sensitivity study cannot vary a blend fraction yet.

### Changed — cycle counts in the CSS acceleration docs
- The Numerics, Cyclic Steady State and Perez 2019 tutorial pages now give
  the stopping cycles and KPI differences of the current engine. Among them:
  Nguyen 2023 X on 20 cells reaches CSS at cycle 84 with Aitken instead of
  349, and the accelerated test cycle stops 28 cycles before the plain rule.
  The counts for a clean bed and for the old upwind 30-cell deck are removed.

### Changed — faster builds: only the dlib sources the engine uses
- The build compiles 6 of dlib's ~50 sources: the ones behind
  `dlib::find_min_global` (the global optimiser, its thread pool and dlib's
  build-consistency check), not the
  whole library. A cold dlib build needs about a seventh of the CPU time it did.
  The `dlib::dlib` target, the installed `Adsim::dlib` export and the
  installed dlib headers are unchanged (`cmake/dlib_minimal.cmake`).

### Changed — shorter pull-request CI: the JS-exceptions Emscripten build runs nightly
- The "Engine with Emscripten" CI job builds the engine with native
  WebAssembly exceptions (the default) on every pull request. The second build,
  with JavaScript-based exceptions (`ADSIM_EMSCRIPTEN_EXCEPTIONS=js`), now runs
  only on pushes to main, the nightly run and manual runs.

### Changed — face temperature follows the advection scheme
- The energy balance's convective face temperature is now reconstructed with
  the selected advection scheme (WENO or van Leer), with the same stencils and
  the same upwind faces (bed ends, void cells) as the mole fractions. It used
  to be the upwind value whatever the scheme, which kept the temperature first
  order. In the manufactured-solution test the temperature now converges at
  order 2 with WENO and van Leer, and the other fields of a thermal run keep
  their second order on fine grids. Upwind runs are unchanged. Results of
  thermal runs with WENO (the default) or van Leer move; the re-saved example
  decks and the paper comparisons record by how much.

### Changed — energy KPI documentation
- The performance metrics page lists the three energy figures (electrical
  energy, thermal energy, cooling duty) in one table and shows how to convert
  J/kg to MJ/kg, GJ/t and kWh/t, and says that the thermal energy and cooling
  duty count the energy sources only: a heating medium's duty is not logged
  yet. The TSA tutorial reads the heater's thermal
  energy (6.07 MJ per kg of CO₂) and the cooling duty from the KPIs instead
  of working them out by hand, and changes the cooler power through the
  parameter registry.
- A closed-bed test checks that the logged heat duty of a step equals the
  analytic power × time, for heating and for cooling. Results do not change.

### Fixed — memory grows without bound when a step takes very many solver steps
- The result log records a full snapshot of every variable at every accepted
  solver step (about 100 kB per solver step at 320 cells), so a stalled or
  very stiff step could exhaust memory before it failed. Each (cycle, step)
  now has a memory budget of 2 GiB, sized from the row size: when a step
  reaches it, every other interior row of that step is dropped (the first
  row and the newest row are always kept, so the end-of-step state used by
  the CSS check is exact), and the solver log says so once at the LOW level.
  The budget is above every bundled deck (the largest, Streb2021_A1, logs
  about 1.07 GB in its one step), so no result changes.
- The `max_log_points_per_step` setting is now documented as what it does:
  it decimates the profile CSV files and adds fill-in points in long solver
  steps; it does not limit the in-memory log.

### Fixed — GAB fit set-up and its test
- The default fit set-up for the GAB kinds keeps K between 0.3 and 1.2 and
  the monolayer capacity below ten times the largest loading, the physical
  range for water, so the search stays out of the near-linear corner
  (K -> 0 with a very large q_m) where the parameters are not identifiable.
- The `gab_young` fit test used a non-physical target (K = 0.14 at 298 K),
  where the fit is ill-conditioned and ended in a different corner on macOS
  arm64; it now uses the consistent Young et al. (2021) Lewatit set, and a
  new test checks that the GAB fits recover the same parameters for every
  global-search budget and a last-digit perturbation of the data.

### Added — heating-medium duty
- Each step's log records the heat its heating medium passed into the wall
  and took back out over the step (`StepHeatDuty::medium_heat_in` and
  `medium_heat_out`, J). It is integrated with the trapezoidal rule over
  every logged point, separately from the energy-source powers.
- The thermal-energy and cooling-duty KPIs, total and per step, now include
  the medium's heat in and heat out. `CalculateStepThermalDuty` also reports
  the medium's share (`medium_heating`, `medium_cooling`). Results do not
  change for decks without a medium.

### Added — heating medium on the wall's outer face
- Each step can heat or cool the column through a jacket: a heating medium
  at a set temperature (constant, or a ramp with the inlet-temperature
  profiles) and a heat transfer coefficient on the wall's outer face. While
  the step runs they replace the ambient temperature and every layer's
  external heat transfer coefficient; steps without a medium keep the
  ambient exchange. The medium temperature is set, not solved.
- Registry parameters `step[ID].medium.enabled`, `.temperature` (or
  `.temperature_linear_start`, `_end`, `_time`, ... for a ramp) and
  `.heat_transfer_coefficient`, listed for every step, so a medium can be
  switched on from the CLI (`--set`), swept, optimised and used in
  sensitivity studies; in Python, `sim.steps["Heat"].medium`.
- `Step` is at class version 6 and carries a new `HeatingMedium` (class
  version 0). Older decks load with no medium and give the same results;
  re-saved decks gain a disabled `Heating_Medium` in every step.

### Added — internal heat exchanger
- A step's heating medium can also heat or cool the bed directly, through an
  internal heat exchanger: `a_x h_x (T_m - T)` per bed volume in every bed
  cell, at the same medium temperature as the jacket. Under LTNE the gas
  takes the `eb` share and the solid the `1 - eb` share. It is off by default
  (`a_x = 0`).
- Registry parameters `step[ID].medium.exchanger_area_per_volume` (m2/m3)
  and `step[ID].medium.exchanger_heat_transfer_coefficient` (W/(m2 K)).
- The exchanger's heat is part of the logged medium duty
  (`StepHeatDuty::medium_heat_in` / `medium_heat_out`), and so of the
  thermal-energy and cooling-duty KPIs. Its share is also logged on its own
  (`exchanger_heat_in` / `exchanger_heat_out`).
- `HeatingMedium` is at class version 1. Older decks load with no exchanger
  and give the same results. Re-saved decks gain the two exchanger fields.

### Changed — layer compositions are checked
- **Behaviour change:** a deck whose layer mass fractions do not sum to 1 now
  fails the deck checks instead of running with scaled properties. The
  message names the layer, the sum and the fix, e.g. `Layer "Bottom": mass
  fractions sum to 0.8; they must sum to 1`. No bundled deck is affected.
- A layer whose mass fractions do not sum to 1 (within 1e-6), or that holds a
  negative fraction, is now refused by the deck checks, with a message naming
  the layer and the sum. Every property of a layer's solid scales with the
  sum, so a sum of 0.8 used to mean 80 % of the solid without notice. The
  fractions are never renormalised.
- A solid at mass fraction 0 is allowed but reported as a warning (it takes no
  part in the run).
- The rules live in one engine function, `CheckLayerComposition`
  (`porous_media.h`), which the deck checks (C++ runs, Python `sim.check()`),
  `LayerCompositionWarnings` (`deck_warnings.h`) and front ends share.
- `RemoveAdsorbentFromDeck` refuses to remove a solid that is part of a blend
  (a layer that also holds another solid) and says which layers use it, like
  removing a component that a reaction uses. A layer that holds only that
  solid is still re-seeded with another one. New checked overload
  `RemoveAdsorbentFromDeck(data, id, err)` and `AdsorbentInUseByMixtures`.
- New blend edits in `deck_edit.h` that keep a layer's fractions summing to 1
  (the other solids are rescaled in proportion): `AddSolidToLayer`,
  `SetLayerMassFraction`, `RemoveSolidFromLayer`. `SeedLayerComposition` no
  longer adds a second solid at 1.0 to a layer that already holds one.
- The solver logs the composition warnings at the start of a run, with the
  other deck warnings.

### Added — verification of mixed-layer edges
- `MixedLayers.*`: a solid at mass fraction 0 changes nothing; a layer of an
  inert solid alone holds nothing and balances; splitting a layer into two of
  the same blend gives the same solution bit for bit; the mole balance closes
  across the interface between two layers of different blends.

### Changed — faster test builds: a precompiled header for the test target
- `AdsorptionSimulatorTests` gets its own precompiled header (the engine's
  `core/src/pch.h` plus GoogleTest), so its ~130 sources no longer parse
  cereal, Eigen, CoolProp, SUNDIALS and GoogleTest from scratch.
  `_USE_MATH_DEFINES` becomes a definition on the test target, since a
  `#define` above `<cmath>` in a source file no longer reaches a header that
  the precompiled header already includes.

### Added — thermal energy and cooling duty KPIs
- Two KPIs from the step energy sources, per kg of net product (J/kg),
  defined and undefined exactly as the electrical energy:
  `thermal_energy`, the heat supplied over the cycle (sources with a
  positive power), and `cooling_duty`, the heat removed (negative power),
  reported as a positive magnitude and not subtracted from the thermal
  energy. Each `KPIRecord` also has `step_thermal_energy` and
  `step_cooling_duty`, every step's share in the deck's step order. They are
  in `KPIRecord` (C++ and Python), `as_dict()`, `kpi_table()`, the CLI's
  `--json` and its printed table, two columns appended to `kpis.csv`, the
  sensitivity outputs (`Component.thermal_energy`, `Component.cooling_duty`)
  and the `KPIType` / `KPIVariableType` enumerators `THERMAL_ENERGY` and
  `COOLING_DUTY`, appended so no stored index moves.
- They use the power the solver applied in each step, logged once per step
  with the step's log (`Log::heat_duty`, evicted with its cycle): a disabled
  source, or one left on a removed layer, counts nothing, and both are 0 in an
  isothermal run. Results do not change.

### Fixed — Ward 2022 outlet-flow label and paper README links
- The outlet volumetric flow files of the Ward & Pini (2022) breakthrough data
  (`core/data/ward_2022/Qin=*/outlet_volumetric_flowrate_*.csv`) now carry
  the unit of their values, `[m3/s]`, instead of `[ccm]`; the values are
  unchanged. The bundled `Ward2022_Q50ccm`, `Ward2022_Q100ccm` and
  `Ward2022_Q200ccm` decks show the corrected label. Results do not change.
- The data README records the source figure as "Fig. 2 or 3, to be checked"
  rather than asserting either, and the Nguyen 2022 test README no longer
  links a `reference_values.csv` that does not exist (that suite compares
  only with digitised curves).

### Added — warm starts after an edit
- `RunOptions::initial_state` / Python `run(initial_state=state)` start one
  run from a previous run's state, for example its `final_state()`. A state
  set with `SetInitialState` is used for every later run.
- A state now starts a run after the step times change, where it was refused
  before. Each changed step's logged histories are stretched onto the new
  duration, and its buffer-tank summary moles are scaled with it
  (`ResampleCycleStateHistories`).
- `PrepareCycleState` / `Simulation::PrepareState` / Python
  `prepare_state()` return the state as a run would start from it (remapped
  onto other cells per layer, histories stretched) with a note of what was
  done. The run logs the same note. Other components, layers, void regions or
  step structure are still refused with the reason.
- Fewer cycles to the new CSS after typical edits (a step time, a feed
  composition, the cell count), with the same purity and recovery as a cold
  start. The table is in `docs/cyclic-steady-state.md`.

### Fixed — grid remap overshot the pressure at temperature fronts
- `RemapCycleState` now remaps the fluid temperature weighted by the gas
  concentration. The remapped pressure is then the plain cell average of the
  old pressure. Before, it could overshoot both neighbours where the
  temperature changed sharply (by 20 Pa on the TSA example, 30 → 45 cells),
  and the consistent-initial-condition solve then failed.

## [0.6.0] — 2026-11-06

### Added — regression test for CSS acceleration on a thermal cycle
- A slow-tier test checks that Aitken acceleration shortens the approach to
  cyclic steady state on the thermal four-step LPP cycle (87 cycles without
  it, 39 with it) and that both runs stop at the same KPIs. The jump limit
  that replaced the `|mu| <= 5` cap already gives the reduction; earlier,
  both runs took the same number of cycles.

### Fixed — library re-saves under `ctest --parallel`
- The tests that re-save `data/adsorbents/*.json` now write through the
  suite's atomic-write helper (`test::SaveAdsorbentToJsonAtomically`): the
  rename over the target is retried while a reader holds the file open
  (Windows), and a failed write throws instead of leaving the old file in
  place unnoticed. The library files are unchanged.

### Fixed — flaky tests reading example decks under `ctest --parallel`
- The tests that re-save `examples/decks/*.json` now write each deck to a
  temporary file in the same directory and rename it over the deck, so a test
  loading the deck at the same time always reads a complete file instead of
  truncated JSON (`rapidjson internal assertion failure: IsObject()`). On
  Windows, where the replace fails while a reader holds the file open, the
  rename is retried for up to about 5 s. The deck contents are unchanged.

### Fixed — class versions visible wherever a deck is saved or loaded
- Every serialised engine class now declares its `CEREAL_CLASS_VERSION` in the
  header that holds its inline `serialize` template, not in its `.cpp`. A
  translation unit that saved or loaded a deck without seeing the declaration
  used version 0, so which version a save wrote (and which branch a load took)
  depended on which instantiation the linker kept. Saved decks do not change.
  A new unit test (`CerealClassVersions.*`) pins the version each class writes.

### Fixed — class versions of the fluid, connections and CSS acceleration
- `adsim::Fluid`, `adsim::Connection` and `adsim::AccelerateCyclicSteadyState`
  now declare their `CEREAL_CLASS_VERSION` in their headers too, so every
  serialised engine class does. Saved decks do not change; the
  `CerealClassVersions.*` test now pins these three classes.

### Changed — changelog entries are fragments in `changelog.d/`
- A pull request adds its changelog entry as a new file
  `changelog.d/<topic>.md` instead of editing `CHANGELOG.md`, so pull
  requests in flight together no longer conflict on the top of *Unreleased*
  (GitHub ignores the union merge driver). `scripts/release.py` reads the
  fragments as part of *Unreleased*; the release pull request moves them into
  `CHANGELOG.md` and deletes them. New commands: `release.py fragments`
  (check) and `release.py collect`. CONTRIBUTING.md, RELEASING.md and the pull
  request template describe it.

### Added — cycle state: restart, warm start and one-cycle runs
- New public header `adsim/solver/cycle_state.h`: `CycleState`, the full state
  at a cycle boundary. It holds the DAE unknowns and their derivatives in the
  solver's order, a field map, and the differential entries as a flat vector
  (`Differential` / `SetDifferential`). It also holds every endpoint's logged
  history, which connected inlets replay, and the buffer-tank summaries. It
  records the deck structure it belongs to: components, layers with cell
  counts, steps, endpoints, step times and the number of cycles behind it.
- `Simulation::FinalState()` is the state at the end of the last completed
  run. `RunCycle(state)` runs exactly one cycle from a state, so `FinalState()`
  then gives the cycle map applied to it; `RunCycle()` with no state steps on
  from the last final state. `SetInitialState(state)` sets a warm start that
  later runs start from instead of the initial conditions. `CheckState(state)`
  gives the reason a state cannot start the deck: other components, layers or
  cell counts, another step structure, a changed state layout, or changed step
  times when connections or buffer tanks read the histories. A warm-started
  run counts the state's cycles towards the CSS minimum number of cycles.
- Python: `skarstrom.CycleState`; `Simulation.final_state()`, `run_cycle()`,
  `set_initial_state()`, `warm_start()`, `clear_initial_state()`,
  `initial_state` and `check_state()`.
- The state is kept for the session only and is never written to the deck
  file. Runs without a state are unchanged.

### Added — moving a cycle state to another grid
- `RemapCycleState` (`adsim/solver/cycle_state.h`) and
  `Simulation::RemapState` transfer a `CycleState` onto a deck with other
  cells per layer. Inside each layer, every per-cell field is remapped by
  overlap-weighted cell averages. The gas is remapped as component
  concentrations, so every component's gas and adsorbed inventory in every
  layer is kept to rounding. Connection histories and buffer-tank summaries
  are carried over unchanged. Refining by a whole-number ratio and coarsening
  back gives the original state.
- A warm start or `RunCycle` from a state on another grid now remaps it,
  where it was refused before. Different components, layers, void regions or
  step structure are still refused with the reason.

### Added — electrical energy KPI
- The specific energy KPI is now also reported under its explicit name,
  `electrical_energy` (compressor and vacuum-pump work over the cycle per kg
  of net product, J/kg): a `KPIRecord` field and Python attribute, a key of
  `KPIRecord.as_dict()` / `kpi_table()` / the CLI's `--json` KPIs, a
  sensitivity output (`Component.electrical_energy`), an appended
  `electrical energy [J/kg]` column of the CLI's `kpis.csv`, and the
  `ELECTRICAL_ENERGY` enumerator of `KPIType` and `KPIVariableType` (the
  same enumerator as `ENERGY_CONSUMPTION`). The KPI's display label is now
  "Electrical Energy", and `skarstrom run` prints it as
  `electrical energy [J/kg]`.

### Changed — `energy_consumption` is documented as the electrical energy
- `energy_consumption` keeps its name, value and meaning in KPI records,
  sensitivity outputs (still the default), optimiser objectives, the cost
  estimate and the existing `kpis.csv` columns; it is documented as the
  specific electrical energy. Step energy sources (heaters, coolers) are
  still not included. Results do not change.

### Fixed — extended Langmuir–Freundlich trace loadings
- `extended_langmuir_freundlich` no longer multiplies each competitive term by
  the smooth step y² / (y² + 1e-10) (with a softplus on y). That step biased
  trace loadings by about 1e-10 / y²: 1e-4 at y = 1e-3, 1 % at 1e-4, about
  50 % at 1e-5. The power (P y / P_ref)^n is now continued below y = 1e-5 by
  the same C1 quadratic the competitive Sips kinds use, so the isotherm is
  exact for y ≥ 1e-5 in both the solver and the single-component evaluation,
  with a finite Henry slope below and exactly zero loading at y = 0. Results
  of runs with trace components on this kind move; no bundled deck uses it.

### Fixed — energy-balance docs equation
- The LTE energy-balance equation in the docs now matches the engine: the adsorption heat term no longer carries a stray $RT/P$ factor, its sign follows the stored heat of adsorption (positive for exothermic adsorption, so adsorption heats the bed), and the equation now shows the adsorbed-phase heat capacity in the accumulation term and the step energy source.

### Added — GAB and BET water isotherms
- Two isotherm kinds for water and other condensable vapours, in the relative
  pressure x = p_i / p_sat(T): `gab` (Guggenheim-Anderson-de Boer with
  C = C0 exp(dH_C/RT), K = K0 exp(dH_K/RT), q_m = q_m0 exp(dH_m/RT); BET is
  K0 = 1, dH_K = 0) and `gab_young` (the layer-energy form of Young et al.
  2021 and Low et al. 2023, with the papers' own parameters). The saturation
  pressure comes from CoolProp's saturation ancillary (water: within 0.02 % of
  IAPWS-95). The loading is exact for 0 <= x <= min(1, 0.95/K) and continued
  smoothly beyond (the Henry line for x < 0, the tangent above), so it stays
  finite at and above saturation. Not competitive: water adsorbs on its own.
- `adsim::IsostericHeat(isotherm, component, T, P, y)`: the isosteric heat
  implied by any isotherm's temperature dependence, to help choose the
  constant heat of adsorption the energy balance uses.
- The GAB kinds work under the IAST mixing rule (closed-form spreading
  pressure).

### Fixed — IAST with an isotherm kind it does not know
- An isotherm kind without an IAST form now raises an error instead of being
  treated as inert (which silently gave that component zero loading).

### Added — grid convergence analysis in the engine
- New public header `adsim/solver/grid_convergence.h`: observed order of
  accuracy, Richardson extrapolation, Roache's grid convergence index and the
  cell count for a target error, for a result (a cycle KPI, say) on three or
  more grids at any constant refinement ratio. It reports whether the grids
  are in the asymptotic range: monotone, oscillatory (no order reported),
  divergent, grid independent or too few levels. The cycle-KPI grid
  convergence test now uses it (same numbers).

### Added — dense finite-difference check of the solver Jacobian
- New integration test `JacobianDenseCheck`: at states in the middle of each
  step of real decks, the Jacobian IDA receives (coloured, and the band
  evaluations that learn and audit its pattern) is compared entry by entry
  with a dense forward difference over the whole matrix, with no colouring
  and no band assumption. It covers upwind, WENO and van Leer, thermal and
  isothermal runs, Kozeny-Carman and Ergun momentum, a wall energy balance,
  a breakthrough, a PSA and a TSA cycle, and each deck's grid as well as 10
  and 20 cells. Every entry agrees to rounding (relative error about 2e-16);
  a guard case shows that the comparison detects an incomplete pattern.
- `BandedJacobian::SetEvaluationObserverForTesting`: a read-only test hook
  that sees every assembled Jacobian and its column increments.

### Fixed — macOS builds in CI and releases
- The macOS arm64 CI job and the macOS arm64 wheel build ran on GitHub's `macos-14` runner, which GitHub has retired ("The configuration 'macos-14-arm64-us-default' is not supported"), so the job was cancelled before it started and a release could not build the macOS arm64 wheel. Both now run on `macos-15`. The wheels still target macOS 13.3 and later (`MACOSX_DEPLOYMENT_TARGET`).

### Added — verification of mixed adsorbent layers
- `core/test/validation/test_mixed_layers.cpp` (`MixedLayers.*`): solved tests for
  layers packed with several solids at set mass fractions. A blend of an adsorbent
  and an identical copy equals the pure layer, and a blend with an inert solid
  equals the pure adsorbent at the blend's density, voidage, conductivity and heat
  capacity, field by field in LTE and LTNE. The stoichiometric breakthrough time of
  a two-adsorbent layer on linear isotherms matches its mass-weighted capacity, and
  the mole and energy balances close on mixed beds. No defect was found.

### Added — documentation for matching another model
- New docs page *Matching Another Model* (`docs/model-conventions.md`): what `solid_density` is and how the bulk density follows from it, the total voidage and how to set it equal to the bed voidage, the heat-of-adsorption sign with a worked example, which composition the capacity-factor rate uses, the formula of every boundary-value profile (including the pressure-ramp start value, ramp time and exponential factor), how velocity feeds are converted to moles, where profile values sit, and a checklist of the settings that most often differ between codes. Linked from the mass- and energy-balance pages.

### Added — GAB isotherms from Python for any vapour
- `skarstrom.evaluate_isotherm`, `fit_isotherm` (`component=`) and
  `evaluate_iast` (`components=`) name the vapour whose saturation pressure
  the GAB kinds use (a CoolProp name; default water). `isotherm_kinds()` now
  lists `gab` and `gab_young`, and the fitter has default set-ups for both
  (`gab`: q_m0, C0, K0, with dH_C and dH_K at several temperatures;
  `gab_young`: q_m, C_E, F, with G at several temperatures). In C++,
  `isofit::FitOptions::component` and `isofit::Evaluate(..., component)`.

### Added — reactions on a catalyst solid (data model and API)
- A solid (adsorbent) can carry heterogeneous reactions
  (`Adsorbent::reaction_source_`, `adsim/objects/reaction.h`): stoichiometry,
  a rate law per kg of the solid, a rate basis (partial pressure in bar, or
  concentration), a heat of reaction (constant, or Kirchhoff with the gas
  heat capacities the energy balance uses) and an effectiveness factor.
  A catalyst mixed into a layer with a sorbent makes a sorption-enhanced
  reactor. The reactions do not enter the balances of a run yet.
- Rate kinds (`adsim/equations/reaction_kinds.h`): `power_law`,
  `reversible_power_law`, `lhhw` (Langmuir-Hinshelwood-Hougen-Watson with any
  number of adsorption terms; reproduces the Xu and Froment steam-reforming
  rates) and `expression` (a formula of T, P and each component's `p_<C>`,
  `c_<C>`, `y_<C>`, which expressions can now use).
- Element formulas for the built-in components and an element-balance check
  of every reaction.
- Builder: `AddReaction`, `SetReactionKind`, `SetReactionStoichiometry`,
  `SetReactionBasis`, `SetEffectiveness`, `AddAdsorptionTerm`,
  `RemoveAdsorptionTerm`, `RemoveReaction`, `ReactionRateKinds`. Registry
  paths `adsorbent[ID].reaction[ID].*` (category `reaction`).
- Deck checks (`ReactionChecks`) and warnings (`ReactionWarnings`).
- `RemoveComponentFromDeck(data, name, err)` refuses to remove a component a
  reaction uses.

### Changed — adsorbent archive version 5
- `Adsorbent` is saved at cereal version 5 with a `Reaction_Source` node.
  Decks and library files at version 4 load unchanged, with no reactions.
- The library files in `data/adsorbents/` and `examples/decks/Illustrative_TSA_13X.json`
  are re-saved by the test suite at version 5 (version stamp and an empty
  `Reaction_Source` only).

### Fixed — saving an adsorbent file fails silently
- `SaveAdsorbentToJSON` now throws `std::runtime_error` naming the file and
  the reason when it cannot write it (missing or read-only directory, full
  disk, a rename that keeps failing), instead of returning without a file.
  The temporary file is removed and the target is left as it was. The
  rename is retried for about 5 s, as on Windows it fails while another
  process has the target open.

### Changed — shorter energy-balance option labels
- The energy-balance and thermal-equilibrium option labels (`EnergyBalanceModeList`, `ThermalEquilibriumModeList`) drop their bracketed notes: **Non-isothermal**, **Isothermal**, **Local thermal equilibrium** and **Local thermal non-equilibrium**. Only the displayed text changes; the stored values are the same.

### Added — Skarstrom-cycle equilibrium-theory verification
- `test_skarstrom_cycle_equilibrium_theory.cpp` checks a full four-step
  Skarstrom cycle (pressurisation with light product, feed, blowdown, purge)
  on linear isotherms against the Knaebel-Hill equilibrium theory: light-product
  purity 1, the closed-form recovery at two purge-to-feed ratios and the
  heavy-product composition. A slow-tier test refines the grid and the LDF
  rate and shows the gap falling at first order and extrapolating to the theory.

### Added — paper-validation protocol and data provenance
- `core/test/papers/README.md` now holds the seven-step validation protocol every paper goes through (source, provenance audit, model-form audit, data, metrics, attribution, report) and a provenance-table template with a filled example.
- `core/data/<paper>/README.md` for every experimental data set (Nguyen et al. 2022, Streb & Mazzotti 2021, Ward & Pini 2022): source figure, points and data range of each file, how it was obtained (all three are digitised figures) and known caveats, with facts the repository does not record marked "not recorded".

### Fixed — gas heat capacity of condensable components
- In the CoolProp gas heat capacity mode, a component that is condensed in its
  pure state at the initial pressure and temperature (water, ethanol, hexane,
  toluene, ... at 1 bar and 298 K) now takes its ideal-gas heat capacity
  instead of CoolProp's liquid value: water vapour is about 1865 J/(kg·K),
  where the liquid's 4181 J/(kg·K) was used before. Components in a gas or
  supercritical state, including the permanent gases, are unchanged, as is
  the user-defined heat capacity mode. Viscosity and thermal conductivity
  already used vapour-phase fits. No bundled example deck has a condensable
  component, so their results do not change.

## [0.5.0] — 2026-11-05

### Changed — WENO is the default advection scheme; example decks on grid-converged cell counts
- `IDASettings::advection_scheme_` (`settings.advection_scheme`) now defaults to
  `AdvectionScheme::WENO` instead of `Upwind`. A grid study of every example
  deck (10-160 cells, Richardson extrapolation) found that recovery within
  0.1 percentage point of its grid limit needs 200-600 or more upwind cells on
  the cyclic decks but 25-110 WENO cells; a WENO run costs about 1.5x an
  upwind run on the same grid, so at equal accuracy it is 3-10x cheaper (see
  `docs/numerics.md`, "Advection schemes"). Upwind and van Leer remain
  options. Decks keep the scheme they were saved with; a deck saved before the
  setting existed (`Solver_Settings` version < 2) still loads as Upwind.
- The example and paper decks now run WENO on grid-converged cell counts:
  Perez2019 A-F, Nguyen2023 I-X (was 100), Vysyaraju2024 and
  FiveStepProductPurge 80; Ward2024 and Arora2021 PVSA 100; Ferre2026 120;
  Arora2021 PSA, Casas2012 and Streb2021 160 (Ward2022 60, Nguyen2022 and
  Illustrative_TSA_13X 30 unchanged). The Python example scripts build the
  same decks.
- The Perez2019 and Nguyen2023 decks start from a feed-loaded bed (the feed gas,
  15 % CO2, with the loadings in equilibrium with it) instead of a clean N2
  bed. The cyclic steady state is the same (Perez2019_F: 75.65 / 97.69 % after
  517 cycles from the feed-loaded bed, 75.58 / 97.69 % after 2276 from a clean
  one), reached in far fewer cycles: Perez2019 A-F after 49, 57, 65, 94, 207 and
  517 cycles, Nguyen2023 I-X after 37-50 (I-V), 80, 326, 447, 1166 and 1558.
  Cycle caps are about 30 % above those (Perez2019 E 270, F 680; Nguyen2023
  VI-X 110, 430, 590, 1520, 2030; the others keep 250). Nguyen2023 X stays slow
  from any start (slowest mode 0.997 per cycle, from the deck's
  composition-only coupling of the light-product pressurisation).
- Every paper metric was re-measured and the moved bounds re-set from the
  grid-converged errors (34 bounds: loosened where the error grew past the
  bound, tightened where it fell well below it), with before/after tables in
  each paper README ("Grid and advection scheme"). Most VSA recoveries rose by
  0.15-2.6 pp; that moves some comparisons towards the reference (Perez B and
  C1, Ferre, Casas Fig. 4 and 25/75 H2 times, the Ward2022 temperature rises,
  Vysyaraju vs the paper model) and some away (Perez A, D1, E, F recovery,
  Ward2024 recovery, Arora PSA purity, Casas 75/25 H2 time, Ward2022 Q200
  outlet NRMSE).
- The Perez2019 D1, E and F tests also re-run each deck under the paper's own
  stopping rule (each species' balance within 1 % over 5 consecutive cycles, no
  state test) and print the result next to the CSS one, report only: they stop
  after 44, 84 and 152 cycles, with recoveries about 0.1 pp and F's purity
  0.5 pp above the CSS values (`core/test/papers/perez_2019/README.md`).
- Tests whose reference is the upwind discretisation (first-order order of
  accuracy, numerical dispersion u dz/2 in an analytic reference, tanks in
  series, the upwind Jacobian band), or whose tolerance is upwind's
  round-off-level monotonicity, now set `AdvectionScheme::Upwind` explicitly,
  each with the WENO number in a comment; `CSSRobustDeck` keeps the 30-cell,
  clean-start upwind form of Perez2019_A its converged KPIs were measured on.
- Run time, measured on the same quiet 4-core machine before and after: paper
  suites (outside CI) 1016 s summed / 512 s wall at -j2 before, 2850 s /
  1431 s after (Ferre2026 66 -> 826 s, Nguyen2023 743 -> 1295 s, Perez2019
  149 -> 403 s including the paper-protocol re-runs). With the CI tiers:
  the fast tier (`ctest -LE "paper|slow"`, 878 tests) takes 98 s summed / 32 s
  wall at -j3 and the slow tier (25 tests) 163 s / 64 s; the facade and
  sensitivity tests that run Perez2019_A / Arora2021_LiLSX_PSA pin a small grid.

### Fixed — Aitken CSS acceleration stopped with WENO / van Leer
- `AccelerateCyclicSteadyState::Accelerate` skipped every three-cycle window
  whose fitted jump exceeded five natural steps (|mu| > 5, a decay rate above
  0.83). Once a run settled on a slow mode (mu about -28 at a rate of 0.965,
  -140 at 0.993) no window passed again: with WENO or van Leer the
  acceleration test cycle got two jumps and reached CSS at the same cycle as a
  plain run. The jump is now limited to twenty steps instead
  (`AccelerateCyclicSteadyState::kMaxStepMultiple`); a limited jump undershoots
  the fixed point along a contracting mode.
- A window whose coefficient has the wrong sign for a geometric decay (mu > 0
  with steps that point the same way, typically a drifting front) is skipped:
  it used to be applied and moved the state backwards along its trajectory.
- Skipped windows are logged as "CSS acceleration skipped (reason)" (MEDIUM),
  like rejected re-seeds, and each window's fit at HIGH; `Accelerate` takes an
  optional `AccelerationNote*` that carries them.
- Effect: the test cycle reaches CSS in 24-26 cycles instead of 39 with every
  scheme (`CSSAcceleration.ReducesCyclesToCSS{Upwind,Weno,VanLeer}`); Perez
  2019 D1 at cycle 144 instead of 189 (upwind, 30 cells; 179 before the fix)
  and 198 instead of 237 with WENO on 80 cells (250 before); Nguyen 2023 X on
  20 cells (one slow mode of rate 0.985) at 111 instead of 435 (435 before;
  `CSSAcceleration.SlowGeometricModeReachesCssSooner`). Purity and recovery
  agree with the plain run's within 3e-5. `CSSConvergence` is unchanged.

### Changed — fast CI: smaller smoke tests and a slow tier
- Tests are in three tiers, set by ctest labels in `core/test/CMakeLists.txt`:
  the fast tier (no label), `paper` (the paper replications) and `slow`
  (verification that needs fine grids or many cycles: the cycle-KPI study of
  the higher-order schemes, the CSS-acceleration studies
  (`ReducesCyclesToCSS*`, `SlowGeometricModeReachesCssSooner`) and slow-CSS
  studies, the Perez2019_A stopping-rule check, the fine-grid and long-run
  regressions and the cross-code comparisons). Pull-request CI runs the fast tier
  (`ctest -LE "paper|slow"`) on Linux, macOS and Windows; pushes to main, the
  nightly run and manual runs run every tier. Linux and macOS no longer run
  the paper suites on pull requests.
- Smoke and behaviour tests run on smaller grids and fewer cycles: the biogas
  8-step cycle (5 cycles on 25 cells), the four-step LPP family (10 or 20
  cycles; the mass-balance CSS tests isothermal), the map-order round trip
  (15 cells), the coloured-Jacobian checks (30 cells), the robustness fuzz test
  (32 decks; 96 on main and nightly). Verification tests lost only waste: the
  Langmuir shock moment test runs on 30 cells (its first moment is a mass
  balance; the tolerance went from 3 % to 0.5 %), the dispersion CSS balance
  12 cycles instead of 60, the equalisation tests 12 cycles instead of 30, the
  advection "less diffusive" tests two grids instead of three, the cycle
  rotation test 20 cells. The mass-balance CSS tests now count the cycles run
  from the last cycle index (the size of the log's cycle set is capped by
  `max_cycles_to_keep`, so their bound was vacuous) and assert that CSS was
  reached.
- Build: CI sets `CCACHE_SLOPPINESS=pch_defines,time_macros`, so ccache caches
  the engine sources built with the precompiled header (before, every engine
  source was recompiled on every run), and Clang builds the precompiled header
  without its timestamp (`-Xclang -fno-pch-timestamp`), which a cached PCH
  needs.

## [0.4.0] — 2026-11-05

### Added — automatic releases
- Merging a version change into `main` now releases it: `release.yml` runs on
  a push to `main` that changes the version in `CMakeLists.txt`, creates the
  tag `v<version>` itself, uses the version's CHANGELOG section as the
  GitHub Release notes and publishes to PyPI (TestPyPI for pre-releases). Before,
  only a hand-pushed tag released, and 0.2.0 and 0.3.0 were never tagged or
  published. A pushed tag still works. A final version is published only if
  CHANGELOG.md has its section with nothing left under Unreleased, and
  CITATION.cff carries it.
- New workflow `prepare-release.yml` keeps one "Release X.Y.Z" pull request
  open (branch `bot/release`) whenever Unreleased has entries, rebuilt from
  `main` on every changelog change. The next version comes from the Unreleased
  subsections: Added, Changed, Removed or Deprecated give a minor release,
  Fixed or Security alone a patch release; major releases and pre-releases are
  chosen by hand (Run workflow with `bump` / `suffix`).
- `scripts/release.py` (`current`, `next`, `prepare`, `check`, `notes`) does the
  version arithmetic and the three-file release change, with tests in
  `scripts/test_release.py` (run by CI's docs job). The version on `main` is
  now the last released version; it is no longer bumped for development.
  RELEASING.md and CONTRIBUTING.md describe the new flow.

### Added — KPIs of every cycle (KPIHistory)
- The solvers record the KPIs of every tracked component when each cycle
  completes (`adsim::KPIHistory`, `adsim/solver/kpi_history.h`;
  `CoupledSolver::GetKPIHistory`, `CoupledSolverChuncked::GetKPIHistory`), so a
  run's KPIs cover all its cycles, not only the last
  `settings.max_cycles_to_keep` the logs hold. `Simulation::KPIs()` (Python
  `sim.kpis()`, the CLI's `kpis` and `kpis.csv`) now lists every cycle:
  cycles still in the log are computed from it as before, evicted ones come
  from the history. New: `Simulation::KPICycles()`,
  `Simulation::KPIHistoryRecords()`, and `adsim::ComputeCycleKPIs`, the
  per-cycle computation both use. `KPIRecord` moved from `simulation.h` to
  `kpi_history.h` (which `simulation.h` includes).

### Fixed — WENO / van Leer slow when a component is absent
- The WENO and van Leer interior face mole fractions were clamped to
  [0, 1]. A component absent from the feed and the bed holds only round-off
  around zero, and the clamp zeroed the face (and its derivative) of every
  cell marginally below zero: negative round-off could not leave the bed,
  the component drifted to about -6e-10, and the Newton iteration kept
  failing to converge. WENO took 25 to 80 times longer than Upwind on such
  decks, van Leer 4 to 15 times (run with each scheme,
  `UserDataTest.IsothermalMassSource`: Upwind 0.08 s, WENO 6.1 s, van Leer
  0.52 s;
  `ClosedBedEnergyTest.OpenSystemEnergyBalanceConvergesUnderGridRefinement`:
  0.34 s, 27 s, 5.5 s). The face is now bounded to [0, 1] widened to the
  values of the two cells that share it: identical for cells inside [0, 1],
  and round-off is carried along and out of the bed as under Upwind. Both
  tests now take Upwind's steps with either scheme (WENO 0.09 s and 0.64 s,
  van Leer 0.09 s and 0.51 s). Upwind is untouched. With WENO or van Leer, results of decks
  move at the solver-tolerance level (KPIs by up to 1e-6 relative on ten
  example decks), and an absent component no longer leaks a spurious trace
  out of the bed (9e-7 to 1e-24 mol-fraction seconds on `Nguyen2022_Fig4`).
  Test: `AdvectionSchemeRobustness.AnAbsentComponentCostsNoExtraSteps`.

### Added — own ramp time for pressure ramps; exponential factor
- Linear, exponential and log-linear pressure profiles (pressure boundaries
  and valve streams) take an optional ramp time of their own:
  `use_step_time_` (deck field `Use_Step_Time`, default on) keeps the ramp
  over the whole step as before; off, the profile's `ramp_time_` /
  `step_time_` is used and must not exceed the step time
  (`CheckPressureProfile`, run by `Cycle::PerformChecks`). Registry:
  `endpoint[i].pressure_<kind>_use_step_time`, and `pressure_<kind>_time` when
  it is off. Python: `sk.linear(end, time=10)` for a pressure.
- The exponential profile's factor is a parameter: `factor_` (deck field
  `Factor`, registry `<head>_exponential_factor`, Python
  `sk.exponential(..., factor=)`), v(t) = v1 + (v0 - v1) F^(-t / t_r).
  The default 100 is the old fixed value (99 % at the ramp time); F must be
  greater than 1 (`CheckProfileFactor`).
- Class versions: `LinearBoundaryValue` 4, `ExponentialBoundaryValue` 4,
  `LogLinearBoundaryValue` 2. Older decks load with the step time and F = 100,
  so their results are unchanged.

### Added — method-of-manufactured-solutions hook and order test
- Verification hook `UserData::manufactured_sources_`
  (`adsim/equations/manufactured_sources.h`): source terms, functions of z
  and t, for the overall balance, each component balance, each loading's
  rate law, the momentum faces (a pressure-gradient source on Darcy faces
  and interior Ergun faces) and the LTE energy balance, added to the
  residuals in the scaling of the neighbouring physical terms. Testing only:
  not serialised and not reachable from decks, the parameter registry,
  Python or the web. With no source set the results are bit-identical
  (`bench_solver` logs of two example decks are byte-identical to the
  previous residual code) and the residual cost is unchanged.
  `UpdateResiduals` records the integrator time in `UserData::residual_time_`
  for it.
- `core/test/validation/test_manufactured_solutions.cpp`: a smooth,
  time-dependent manufactured solution with dispersion, LDF kinetics on a
  Langmuir isotherm, Kozeny-Carman flow and (thermal case) the energy
  balance, sources derived by hand and checked by finite differences.
  Observed orders on 20-160 cells: upwind 1.0 in every field; WENO and
  van Leer 2 (WENO interior 2.5-2.8 before the second-order central terms
  take over); with the energy balance the temperature is first order for
  every scheme (the convective face temperature is always upwind). About 4 s.

### Fixed — the CSS state test never passed for an inert bed
- For a bed of inert packing (an adsorbent with no isotherm) the adsorbed
  loadings are round-off, 1e-26 to 1e-22 mol/kg of either sign. The state
  test of the mass-balance CSS methods
  (`CyclicSteadyState::EndOfCycleStateChange`) scales the loading change by
  the RMS total loading and skipped the field only when that scale was below
  1e-300, so it divided noise by noise and reported a change of 0.77 to 51
  on a bed whose state repeats: a mass-balance method with the state test on
  (the default) never stopped.
  The loading scale is now floored at the solver's absolute tolerance on the
  loading unknowns (1e-8 mol/kg); a loading below it is not resolved. Every
  adsorbing deck has an RMS loading far above the floor, so its state change
  is unchanged to the last bit. Test:
  `CyclicSteadyState.InertBedReachesCSSUnderTheStateTest` (the shared PSA
  cycle with inert packing stops at the minimum-cycle floor, cycle 4). Found
  by the dynamic-tank CSS test of the verification programme (WP19-E2a).

### Added — convergence verification of cycle results (grid, integrator tolerance, CSS)
- `CycleKpiGridConvergence` (`core/test/validation/test_grid_convergence.cpp`):
  purity, recovery and specific energy of the shared PSA cycle at cyclic
  steady state on 10, 20, 40 and 80 cells, for each advection scheme.
  Convergence is monotone; the observed order (Richardson, three finest grids)
  is 1.55 for upwind (inside the `[1, 2]` its error expansion allows) and 2.4
  to 2.5 for WENO and van Leer; Roache's GCI of the 80-cell upwind KPIs is
  0.06 to 0.12 % and contains the higher-order solutions.
- `IntegratorTolerance` (`test_integrator_tolerance.cpp`): the error falls with
  reltol at slope 0.68 (breakthrough) and 0.77 (cycle state), inside the
  `[0.5, 1]` of BDF error-per-step control, and floors at the absolute
  tolerance; `max_step` changes results by less than the tolerance error. The
  KPIs converge with reltol at slope 0.42, because the boundary flows are
  integrated over the logged points and the flow transient after a pressure
  switch (~2e-5 s) is resolved only by the integrator's own steps.
- `CSSConvergence` (`test_css_convergence.cpp`): the approach to CSS is
  geometric (rate 0.106 isothermal, 0.966 with the energy balance), the KPIs
  follow it, the error the stopping rule leaves is `g Delta rho / (1 - rho)`
  (measured 6.11e-5 in recovery at the default state tolerance, 6.21e-5
  predicted), and Aitken acceleration stops 25 cycles earlier on the same KPIs.
- `scripts/verification/grid_convergence.py` writes the grid study of the
  example decks (observed order, GCI, extrapolated KPIs); the table and the grid
  each studied deck needs are on the Numerics page ("Convergence of the
  results").

### Added — extended Langmuir-Freundlich isotherm (toPSAil form)
- New competitive isotherm kind `extended_langmuir_freundlich`
  (`IsothermType::EXTENDED_LANGMUIR_FREUNDLICH`,
  `ExtendedLangmuirFreundlichIsotherm`): q_i = (k1 + k2 T) z_i / (1 + sum z_j),
  z_i = k3 exp(k4 / T) (P y_i / P_ref)^{n_i}, 1/n_i = k5 + k6 / T (Yang 1987,
  toPSAil's `calcIsothermExtLangFreu.m`; P_ref = 1e5 Pa keeps toPSAil's
  bar-based k3). No existing kind maps it unless k2 = k6 = 0. Registry,
  Python `isotherm_kinds()`, IAST (an exact Sips term) and the docs know it;
  the fitter does not offer it yet. Near y = 0 each term is regularised with a
  step at 1e-5 (loading changed by 1e-10 / y^2: 1e-4 at y = 1e-3).

### Fixed — competitive Sips kinds no longer suppress trace-component loadings
- `extended_sips_2` and `arrhenius_sips` multiplied every competitive term
  z_i = (b_i P y_i)^{s_i} by y_i^2 / (y_i^2 + 1e-6) in the solver only, to
  keep the slope of y^s (s < 1) finite at y = 0. That halved a component's
  equilibrium loading at y = 1e-3, cut it by 1 % at 1e-2 and by 99 % at 1e-4
  (a trace-impurity front on these kinds travelled about twice as fast as the
  published isotherm gives), while `evaluate_isotherm` and the fitter used
  the unregularised form. Below y0 = 1e-5 the power is now continued by the
  quadratic in y that is zero at y = 0 and matches the power's value and
  slope at y0; above y0 the published isotherm is used exactly. The
  continuation is concave (no inflection), has a finite Henry slope, and the
  single-component evaluation (`IsothermFunction::ExtendedSips2`, new, and
  `IsothermFunction::ArrheniusSips`, so `EvalIsotherm`, Python
  `evaluate_isotherm` and the fitter) uses the same function. Documented in
  `docs/isotherms.md` ("Competitive Sips kinds near zero mole fraction"),
  which also gains the missing Arrhenius Sips section.
- Paper cases move little (the fronts' plateaux are unchanged): Casas 2012
  CO2 breakthrough times (y > 0.002) are 0.6-0.8 s later (errors against
  Table 5: 0.92 → 0.73 %, 0.64 → 0.45 %, 9.81 → 9.99 %); every Streb 2021
  metric stays within its bound, the largest change being the ternary CH4
  fronts (B1 2.13 → 2.38 %, B2 13.7 → 14.0 %). The breakthrough decks take
  10-40 % more integrator steps because the front's toe is now a shock down
  to y = 0 (wall time still under 1 s for A3 and Casas); the 20-cycle biogas
  PSA, also from a CO2-free bed, takes 2-3 % more steps and needs no step
  retries. Tests: `CompetitiveSipsTraceLoading.*`,
  `CompetitiveSipsBelowThreshold.*` and
  `CompetitiveSipsTraceBreakthrough.FirstMomentMatchesPublishedIsotherm`.

### Fixed — breakthrough decks no longer stall on fine grids
- `Ward2022_Q50ccm` ran on 10-160 cells but failed on 320 with every
  advection scheme ("too much work": 50 000 steps, 24 000 Newton convergence
  failures, 72 000 Jacobians) as the CO2 front left the column. The
  difference-quotient Jacobian perturbed the pressure by IDA's increment
  floor reltol |P| + abstol (0.1 Pa at 1 bar). A pressure outlet imposes the
  outlet-face velocity as the explicit Ergun root of the end-cell pressure
  drop, which is linear only over A² / (4B), a pressure scale proportional to
  the cell width (0.12 Pa on 60 cells, 0.02 Pa on 320): the 0.1 Pa secant
  was half the true slope there, and the modified Newton iteration diverged
  unless the step was tiny. The pressure columns of the `BandDQ`, `Coloured`
  and `ColouredCheck` Jacobians now use sqrt(eps) max(|P|, |h P'|) floored at
  the pressure's absolute tolerance (1.5e-3 Pa at 1 bar); every other column
  keeps IDA's increment. The deck now runs on 320 cells in 2 169 steps with
  24 convergence failures (3 s), and on 640 cells in 2 047 steps. Results of
  every deck move at integrator-tolerance level, since the Jacobian's
  pressure columns change in the last digits: across the paper validation
  metrics, front times by at most 2e-5 relative and curve RMSEs by at most
  1e-5 absolute, and every paper test still passes.
  `JacobianMode::IdaInternal` (IDA's own Jacobian) is unchanged. Test:
  `FineGridBreakthrough.Ward2022Q50ccmConvergesTo320Cells`.

### Fixed — WENO / van Leer outlet-cell mole-fraction sum drifts during fast outflow
- With `AdvectionScheme::WENO` or `VanLeer` the cell at a bed end that gas
  leaves through could see its mole fractions drift from summing to one
  while the outflow lasted (a valve surge, a blowdown): 5.0e-4 with WENO and
  4.5e-4 with van Leer in `ErgunValveSurgeTest` (Kozeny-Carman), against
  1.1e-5 with upwind. The schemes clamped every face mole fraction to [0, 1], the bed-end faces
  included; those take the upwind cell's value and are not rescaled to its
  sum, so an end cell holding pure nitrogen at y = 1 + 1e-9 sent out a face
  that summed to one instead of the cell's sum, and the cell's departure from
  one was no longer carried out of the bed. Only the reconstructed values are
  clamped now; the upwind faces are left as they are, as under Upwind. The
  same clamp made the logged balances disagree with the solver (the stream
  logs integrate the end cell's value, the solver used the clamped face):
  the DAC charge with WENO had its total mole balance off by 3.45e-2 mol
  (now 2.7e-5, the upwind value) and the outlet cell's sum by 4.0e-5 (now
  9e-15); the temperature purge with van Leer logged 2.4e-5 mol of a
  nitrogen that is in neither the feed nor the bed (now 1.3e-8). The drift
  also reached 1.6e-6 (WENO) in the steep-front breakthrough of
  `AdvectionSchemeConservation` at reltol 1e-8; every scheme now keeps about
  1e-12 there. Upwind is unchanged (its faces were never clamped). Tests:
  `AdvectionSchemeConservation.EveryFaceSumsToItsUpwindCellSum` (the
  discrete identity, face by face); the valve-surge test run with every
  scheme (`ErgunValveSurgeTest.*WENO`, `*VanLeer`), which bounds the outlet
  cell's sum at the end of each feed step by reltol; `UserDataTest.DAC` and
  `TemperaturePurge` run with every scheme (`*WENO`, `*VanLeer`), with their
  logged balances bounded at the upwind level; and the steep-front sum
  check, now at reltol 1e-8 with a 1e-9 bound. Found by the WENO-everywhere
  experiment of the verification programme (WP20-E1).

### Fixed — the ColouredCheck Jacobian diagnostic no longer changes the run
- In `JacobianMode::ColouredCheck` the band evaluation built for the
  comparison learned every coupling it found into the pattern without
  recolouring, and its count was discarded: a coupling the coloured pattern
  missed stayed missing from the coloured Jacobian for the rest of the run,
  no audit ever counted it (`NumMisses()` stayed 0), and the check run took a
  different path from the Coloured run it was meant to observe. The
  comparison now only observes (no learning, and no residual-call,
  out-of-band or pattern counts, and a failed comparison evaluation does not
  fail the step), so a ColouredCheck run is the Coloured run exactly and
  reports a missed coupling until an audit adds it. Test:
  `ColouredJacobian.ColouredCheckObservesTheColouredRun` (it starts from a
  pattern learned from one evaluation, the new testing switch
  `IDASettings::jacobian_learn_once_for_testing_`).
- With the WENO and van Leer schemes the pattern learned in the first cycle
  missed couplings of the columns in the three cells at each end (e.g. the
  first cell's mole fractions on the inlet ghost cell's other mole
  fractions); the audits added them later. Those columns now also take the
  interior pattern, so the coloured Jacobian equals the band DQ Jacobian entry
  for entry for all three schemes (`ColouredJacobian.MatchesBandDQ_*_WENO` /
  `_VanLeer`). Results of WENO / van Leer runs in the default Coloured mode
  move at integrator-tolerance level (they are now bit-identical to BandDQ
  runs); upwind runs are unchanged, bit for bit.

### Added — constant gas heat capacity and viscosity; heat of adsorption as −ΔU + RT
- **`fluid.gas_heat_capacity_mode`**: `coolprop` (default, unchanged) or
  `constant`, with a molar value per component in
  `fluid.gas_heat_capacity[<component>]` [J/(mol·K)] (a new component starts
  at 29.1, 7R/2). The constants replace the CoolProp values that
  `Fluid::Initialise` caches; the molar mixing rule is unchanged, so equal
  values give that heat capacity at every composition. The *Gas phase*
  adsorbed-phase heat capacity follows them.
- **`fluid.viscosity_mode`**: `polynomial` (default, unchanged) or `constant`,
  with one mixture viscosity `fluid.viscosity` [Pa·s] in every cell.
- **`fluid.heat_of_adsorption_convention = "isosteric_rt"`**: the stored heat
  of adsorption is −ΔU, the internal energy of adsorption, and the heat
  released per mole adsorbed is −ΔU + R·T at the local adsorbed-phase
  temperature (LTE bed or LTNE solid temperature). This is the source term
  of Yancy-Caballero et al. (2020) / PEESEgroup PSA, −(ΔU − RT); a constant
  isosteric value fixes it at one temperature.
- With the three switches a deck reproduces models that use fixed gas
  properties (C_p,g = 30.7 J/(mol·K), μ = 1.72e-5 Pa·s in Yancy-Caballero
  2020 and Haghpanah 2013). Defaults are unchanged, so every example deck
  and validation result is unchanged. `Fluid` is class version 4; older
  decks load with the defaults. Non-positive constants fail the deck
  checks. Registry, Python (`sim.fluid.gas_heat_capacity_mode`,
  `gas_heat_capacity[...]`, `viscosity_mode`, `viscosity`) and the script
  export carry the new fields. Docs: `equation-of-state.md` (constant gas
  properties), `energy-balance.md` (heat-of-adsorption conventions). Tests:
  `FluidPropertyModes*` and the `IsostericRT` cases of
  `ComponentEnergySourceLog`.

### Added — valves can read the bed at the end cell
- Solver setting `settings.valve_bed_pressure` (`IDASettings::valve_bed_pressure_`,
  `"Valve_Bed_Pressure"`; `IDASettings` cereal version 7): `face` (the default,
  unchanged behaviour) evaluates the bed side of every valve stream's linear
  law at the bed-end face, `end_cell` at the last cell, as toPSAil does. A
  connected valve then reads its partner's end-cell pressure, which every
  stream and pressure boundary now logs (`StreamData::GetEndCellPressure`).
  Decks from before load with `face`.

### Added — sensitivity studies saved with the deck
- A deck now saves its sensitivity study's set-up (`UserData::sensitivity_study`,
  `Sensitivity_Study` in the file; `UserData` cereal version 4): inputs and their
  distributions, outputs, run policy, seed, and the screening and propagation
  sizes. Results are not saved. Decks from before load with no study.
- `adsim/solver/sensitivity_study.h` holds `Distribution`, `Input`, `RunPolicy`
  (moved from `sensitivity.h`, which includes it; the API is unchanged) and the
  new `Study`. `sensitivity.h` adds `StudyOutputs` and `CheckStudy(deck, study)`.
- Python: `Study.from_deck(sim, **overrides)`, `Study.save_to(sim)` and
  `Study.setup()`; the study's sizes are constructor arguments, the defaults of
  `screen()`, `propagate()` and `Screening.important()`.
- CLI: `skarstrom sensitivity deck.json` without `--input` runs the deck's
  saved study; options given override it.

### Added — cross-code regression against the PEESE model and toPSAil
- `core/test/crosscode/`: twelve single-column breakthrough and purge cases
  (CO2/N2 on 13X with concentration- and pressure-form Langmuir and Henry
  isotherms, 1-50 % feeds, purge, adiabatic, a 25 % Ergun pressure drop,
  CO2/CH4 on LiX, a steel wall with ambient loss) run in the PEESEgroup/PSA
  column model (MIT) and in toPSAil (GPL-3.0; numerical outputs only), frozen
  as data with their decks and replayed by `CrossCodePeese.*` and
  `CrossCodeToPSAil.*` (about 15 s). Bounds come from the measured, attributed
  differences: isothermal cases agree within 0.6 s on t50 at the same grid;
  the adiabatic offsets (up to 14.5 s) are the CoolProp gas heat capacity and
  the constant heat of adsorption. The folder README has the attribution.

### Fixed — a connection replays a bottom pressure boundary's outflow with the right sign
- `PressureBoundaryCondition::Log` did not record the bed end it logged at,
  so a pressure boundary's `StreamData` always said TOP. For a pressure
  boundary at the BOTTOM of its bed, `StreamData::GetOutflow` then returned
  gas leaving the bed as a negative outflow, and a no-valve stream connected
  to it (e.g. a rinse or heavy-reflux inlet fed from a blowdown or evacuation)
  drew that gas out of its own bed instead of taking it in: the connection
  destroyed twice the transferred moles, and with a step-change blowdown IDA
  failed at the start of the receiving step. The log now records the
  boundary's location, as a stream's log does. A TOP pressure boundary was not
  affected, and no bundled deck, cycle template or paper case connects a
  stream to a BOTTOM pressure boundary, so no published result moves. Tests:
  `ConnectedStreamTest.PressureBoundaryDonorLogRecordsItsBedEnd`,
  `ConnectionSign.*`.

### Added — verification: extreme operating corners
- `core/test/validation/test_extreme_conditions.cpp`: very high and very low
  pressure ratios, near-zero flow, very short and very long steps and high
  temperatures each converge or fail cleanly, with finite and physical states.

### Added — verification: thermodynamic bound on the separation energy
- `core/test/validation/test_thermodynamic_bound.cpp`: at cyclic steady state
  the logged pump energy of a vacuum-swing and a pressure-swing cycle exceeds
  the reversible pump work, the bed's exergy change and the minimum work of
  separation of the products, in that order.

### Added — verification: parameter limits and degenerate mixtures
- `core/test/validation/test_parameter_limits.cpp`: the rate at which the
  model reaches its limits (LDF k to infinity and to zero, heat of adsorption
  to zero, wall heat capacity and bed-wall coefficient to infinity, Langmuir b
  to zero, pressure ratio to one, trace feed), and two degenerate mixtures
  (identical components keep their feed ratio; zero affinity is inert).

### Added — verification: metamorphic relations
- `core/test/validation/test_metamorphic_relations.cpp`: equivalent decks must
  give the same solution to within the integrator's measured error, for the
  component order, a packing split into identical layers, a step cut in two,
  inputs written in other units, and the step a cyclic steady state is started
  from (with a connection whose lag changes under the rotation).
  `BreakthroughCase` gains `n_layers`.

### Added — verification: evacuation, pressure equalisation and buffer tank
- `core/test/validation/test_unit_operations.cpp` checks constant-speed
  evacuation (`P = P0 exp(-S t / V a R T)`), two-bed pressure equalisation
  through connected valve steps at the cyclic steady state (mole balance and
  the `exp(-2 cv t / 1e5 V a)` decay of the pressure difference; with a
  Langmuir isotherm, conservation of the two beds' inventory), and a
  buffer-tank fill (it delivers the set percentage of the vented moles), each
  without and with Henry adsorption.

### Added — verification: thermal fronts
- `core/test/validation/test_thermal_fronts.cpp` checks the speed of an
  inert-bed thermal front against the energy-balance jump condition
  (including the gas heat-capacity term), and the steady exponential axial
  temperature profile of a flowing bed losing heat through the wall, with
  first-order convergence to it.

### Added — verification: blowdown composition path
- `core/test/validation/test_blowdown_composition_path.cpp` checks that a
  binary on linear isotherms follows the equilibrium-theory (Knaebel-Hill)
  composition path `y(P)` during a valve blowdown, with the departure from
  the path equal to the LDF lag (it halves when `k` doubles).

### Added — verification: binary competitive Langmuir fronts
- `core/test/validation/test_competitive_langmuir_fronts.cpp` compares a
  binary extended-Langmuir breakthrough (constant separation factor) with
  equilibrium theory: the roll-up plateau of the weaker component from the
  coherence condition, and the times of both fronts from the jump conditions.

### Added — verification: Langmuir desorption simple wave
- `core/test/validation/test_desorption_simple_wave.cpp` checks that a
  Langmuir desorption front spreads as the equilibrium-theory simple wave:
  the outlet times of three levels inside the wave converge at first order to
  the method-of-characteristics times, and their Richardson extrapolation
  agrees to 0.1 %.

### Added — verification: LDF-limited front against the Thomas solution
- `core/test/validation/test_ldf_thomas.cpp` compares the whole outlet curve of
  a Henry-isotherm, LDF-limited, dispersion-free front with the
  Anzelius/Thomas closed form, and checks that the grid error is exactly the
  upwind scheme's: the variance minus `L dx R^2/u^2` is the Thomas variance,
  the curve error falls at first order and, after the closed-form `O(dx)`
  correction, at second order.

### Changed — CI skips the builds for docs-only pull requests
- A new `changes` job lists a pull request's files. The C++ (Linux, macOS,
  Windows), Python wheel, Emscripten and subproject jobs run only if one of
  them is code: anything except Markdown, `docs/`, `mkdocs.yml`,
  `requirements-docs.txt`, `.gitattributes`, `CITATION.cff` and issue
  templates. `docs/python.md` (its example is run by `python/tests`),
  `python/README.md`, `THIRD_PARTY_NOTICES.md`, `LICENSE` and `NOTICE` count as
  code. The docs and workflow-lint jobs always run, and pushes to `main`,
  nightly and manual runs build everything.
- `.gitattributes`: `CHANGELOG.md` uses git's union merge driver, so two
  pull requests adding entries at the top of Unreleased no longer conflict in
  local merges.

### Fixed — connected streams conserve moles when the donor's flow reverses
- A connected no-valve stream (e.g. a velocity-0 equalisation consumer)
  replayed the magnitude of the connected stream's logged flow. When the
  donor's flow reversed (a valve outlet drawing gas back into its bed), the
  backflow reached the receiving step as more inflow and the connection
  created gas. The replay now keeps the sign: what left the donor's bed enters
  the receiver and what flowed back into it is drawn out (`StreamData::GetOutflow`;
  the log records the bed end it was taken at). Test:
  `ConnectedStreamTest.ReplayKeepsTheSignOfTheDonorFlow`.
- Vysyaraju 2024 `PSA_Exp1` was the one case affected: PER took in 29 % more
  gas than PED released, so the conservation-based He recovery read 17 % (product
  He / fed He was 69 %). With the fix the two recovery measures agree (63.1 %),
  He purity is 99.36 %, and the tolerances are re-measured (see the paper's
  README); the deck's step cap is 0.5 s. The case still fails on macOS and
  Windows (it did before the fix too): its single-bed equalisation lags PER's
  pressure by one cycle, and which state the cycle settles in depends on
  round-off. Linux passes.
- CI: one run per pull request (pushes to feature branches no longer start a
  second run), superseded runs are cancelled, the paper replications run on
  pull requests (full suite on Linux and macOS, fast subset on Windows), Windows
  builds with Ninja + ccache (`windows-ninja-release` preset), the Emscripten
  builds use ccache, and ctest's per-test timings are cached so the longest
  tests start first.

### Fixed — face values of logged cell variables on non-uniform meshes
- **`EquationLog::GetFaceVariable` / `GetComponentFaceVariable` interpolate
  with the right weights.** The cell-centre-to-face interpolation weighted
  each neighbour by its own width, `(y_L dx_L + y_R dx_R) / (dx_L + dx_R)`,
  which biases the face value towards the larger cell. It is now
  `(y_L dx_R + y_R dx_L) / (dx_L + dx_R)`, exact for a linear profile, so a
  face between cells of different widths (between layers with different cell
  sizes, or between a void cell and the bed) sits where it should. The two
  boundary faces now take the plain mean of the ghost and end cells. That is
  the face value the boundary conditions impose (`P_face = (P_0 + P_1) / 2`),
  and it matters because the ghost cell copies the width of the first or last
  *bed* cell, not of a void end cell. A uniform mesh is unchanged: every
  example deck, the paper validation and `docs/validation.md` are unaffected.
  Tests: `EquationLogFaces.*` (hand-built log, non-uniform mesh, linear
  profile exact at every interior face) and
  `VoidRegionSolverTest.FaceReconstructedBoundaryMolesMatchTheStreamLogs`
  (with voids, the face-rebuilt boundary moles now equal the stream logs to
  round-off; they were 1e-5 to 2e-5 off).
  **What moves:** the feed/product KPIs (purity, recovery, productivity,
  energy) do not use these face values and do not change. The total
  mass-balance CSS check (`css.method` 2), which reads the boundary-face
  pressure and temperature, changes for beds with void regions. Its error had
  a spurious floor. On Perez 2019 case A with both voids enabled (1e-4 m³,
  void cell 0.124 m against 0.01 m bed cells), the floor was about 3.46e-3
  (tolerance 5e-3) and is now 2.4e-5, the same order as without voids
  (1.9e-5); CSS is still reached at cycle 75. With 3e-4 m³ voids the old
  floor of 1.26e-2 never passed the tolerance (no CSS in 200 cycles); CSS is
  now reached at cycle 198. Face profiles plotted by front ends also move at
  layer and void interfaces.

### Fixed — every cycle step starts the integrator afresh
- **A step can no longer step over a short pulse at its start.** Cycle steps
  ran back to back on one IDA history, so the first internal step of a step
  inherited the size of the previous step's last, `tstop`-clipped, step. The
  boundary condition's algebraic jump is out of the error test
  (`suppress_alg_`) and an implicit step samples the forcing only at its end,
  so a step whose forcing is a pulse shorter than that inherited step was
  integrated as if the pulse were not there. On `Vysyaraju2024_PSA_exp1` the
  PER step replays the PED blowdown (2.8 mol/s decaying in about 0.1 s): when
  BLO happened to end on a 0.2 s remainder instead of a 0.015 s one, PER's
  first step jumped the whole pulse, the bed missed its equalisation gas and
  the run restarted its approach to cyclic steady state (PRES uptake
  0.1497 → 0.284 → −0.002 → 0.071 mol …). Which cycle tripped hung on
  round-off: natively at cycle 3 (and at cycle 48 with a reltol 1e-4 away),
  in the WebAssembly build at cycle 51, so the web solver disagreed with the
  native one at the last cycle (relative error 0.72). The engine before
  #36/#37 tripped too, but early (cycle 6 natively), and had re-converged by
  cycle 60. Now
  `SolverData::RestartForNewStep`, called by the blocking and the chunked
  solver at the start of every cycle step, restarts IDA from a consistent
  initial condition at the new boundary conditions with fresh history and
  `hin = init_step` (falling back to the unchanged end-of-step point if the
  consistent IC fails). Native and WebAssembly runs of the deck now agree to
  3e-5 per cycle, and native runs no longer depend on the reltol's last
  digits. The run's IDA statistics stay cumulative across re-initialisations
  (they used to restart from zero at each retry restart). Tests:
  `StepBoundaryRestart.*`. Costs about 6 % run time on the deck. Other
  decks' endpoint totals move by at most 3.4e-4 relative (Nguyen 2023 VII);
  Vysyaraju 2024's PRES uptake at cycle 60 by 1.2e-3.

### Fixed — gas-mixture heat capacity mixed on the molar basis
- **The gas heat capacity of a mixture is mass-consistent.** `UpdateHeatCapacity`
  mixed the per-kilogram pure-component heat capacities that `Fluid` caches
  from CoolProp by mole fraction, `C_p,g = Σ y_i C_p,i`, which is right only
  when every component has the same molar mass. It now uses
  `C_p,g = Σ y_i M_i C_p,i / Σ y_i M_i` [J/(kg·K)] (the molar mixture heat
  capacity over the mixture molar mass), so `ρ_g C_p,g = C Σ y_i M_i C_p,i`.
  For 50/50 H₂/CO₂ the gas heat capacity was about 174 J/(mol·K) and is now
  about 33; for CO₂/N₂ 15/85 it was 1.3 % high. Every user of the gas heat
  capacity takes this one value: the LTE and LTNE energy balances, the
  convective enthalpy terms, the thermal dispersion and heat-transfer
  correlations, and the logged heat capacity. The rule lives in
  `Fluid::MixtureHeatCapacity` / `Fluid::MixtureHeatCapacityFromSums`, with
  `Fluid::MolarHeatCapacity` (`C_p,i M_i`) and
  `Fluid::AdsorbedPhaseHeatCapacity` (the *Gas phase* adsorbed-phase option,
  which was already per component and is unchanged) replacing the two copies
  in the equations. A single-component gas, or a mixture with all but one
  mole fraction zero, is unchanged. The stream "enthalpy flows" and the pump
  and compressor energy do not use the gas heat capacity (they are molar flow
  × temperature and polytropic relations) and are unchanged. Tests:
  `GasHeatCapacityTest.*` and `GasHeatCapacitySolverTest.*`.
  **Results move for decks with light components**: Casas 2012 (H₂/CO₂)
  breakthrough times fall by 0.2–2.2 % (Fig. 4 50/50: H₂ 87.98 → 87.40 s,
  CO₂ 445.1 → 436.0 s; Fig. 6 75/25: H₂ 133.2 → 131.5 s, CO₂ 359.3 →
  351.4 s), the Streb 2021 He-carrier breakthroughs move (thermocouple RMSE
  down 2–18 %, the A-series outlet and front-time errors up), Nguyen 2022
  front times fall by up to 1.5 %, Vysyaraju 2024 He recovery rises from
  17.54 to 17.91 %; CO₂/N₂ and O₂/N₂ cycles move in the fourth digit.

### Fixed — bed-variable results at the right positions and boundary values
- **`Simulation::Series` / `sim.series` and `Simulation::Profile` /
  `sim.profile` read the log at the right places.** They mapped the raw cell
  rows, ghost cells included, onto the face positions, so every profile and
  every `z` query sat half a cell downstream, `bottom` returned the inlet ghost
  cell and `top` the last cell. In an adiabatic CO2/N2 breakthrough (feed
  313.15 K, 30 cells, t = 500 s) `series("temperature", location="bottom")`
  read 281.3 K, the ghost's 2 T_feed − T_1 (as low as 269 K during the run),
  and `top` pressure read 100004 Pa against the 100000 Pa set pressure. Now:
  - cell variables are at the cell centres and face variables (velocity,
    volumetric and molar flow rate, approach to fluidisation) at the faces;
    profiles leave out the ghost cells (`AxialProfile::faces` / `prof.faces`
    says which grid `z` is). `Simulation::Positions` / `sim.positions` are
    the cell centres, as documented; the new `FacePositions` /
    `sim.face_positions` are the faces.
  - `top` and `bottom` are the physical boundary values. Pressure,
    temperature and mole fraction are the logged values of the step's
    endpoint at that end, identical to `stream_series` (several streams are
    mixed by flow): at an inlet the value the boundary imposes (feed
    composition, feed temperature after any compressor, set pressure), at an
    outlet the bed-end face value. A closed end, and every other variable,
    gives the face value (the mean of the ghost and the end cell; a mole
    fraction's ghost, which is the face value itself; the nearest packed cell
    for adsorbent-only variables). A `z` between a bed end and the first cell
    centre interpolates between the two. The time base is unchanged.
  - The same logic is the new public header `adsim/solver/bed_series.h`
    (`ExtractBedTimeSeries`, `CellCentrePositions`, `IsFaceRow`);
    `ExtractBulkTimeSeries` / `ExtractComponentTimeSeries`
    (`parameterisation.h`) use it and take an optional `BedBoundarySources`
    (boundary log and steps) for the endpoint values. Front ends that fit to
    or plot these series move with it.
- **`stream_series(..., "pressure")`**: the bed-end face pressure of an
  endpoint (a pressure boundary's set value) is now readable
  (`BoundaryVariableType::PRESSURE`, appended to `kBoundaryVariableTypeList`),
  and `BoundaryLog::GetStreamData` returns an endpoint's logged data.
- Fitted or validated numbers that compared bed-end or `z` series (the
  example scripts' outlet curves and thermocouples) move slightly: outlet
  compositions and temperatures were already the end cell, so mainly
  thermocouple positions (half a cell) and inlet-end series change.

### Fixed — component mass balance with axial dispersion (Danckwerts inlets)
- **Inlet faces are Danckwerts.** With non-zero axial dispersion the component
  balance did not close at cyclic steady state: the species residual let a
  dispersive flux eb·D·C·(y₁ − y_in)/Δz cross the inlet face on top of the
  convective u·C·y_in, because the inlet ghost cell holds the feed composition.
  Totals still balanced (the dispersive fluxes sum to zero over components) but
  each component did not, by an amount proportional to D and nearly independent
  of the grid, and the stream logs, KPIs and the CSS mass-balance check never
  saw the extra species (reported: CO₂ out/in 1.0035 at D = 3.1e-4 m²/s and
  1.032 at 3e-3 m²/s). No dispersive flux now crosses the two boundary faces of
  the bed (`UpdateMoleFraction`), so an inlet face carries exactly u·C·y_in and
  the first cell may differ from the feed; at outlets and closed ends the ghost
  mirrors the first cell, so nothing changes there. The energy balance had the
  same defect: conduction across the inlet face, and an upwind value at the
  inlet face equal to the mirrored ghost temperature 2·T_in − T₁ rather than
  T_in. Both are fixed (`UpdateTemperature`, `UpdateFluidTemperature`). The WENO
  and van Leer reconstructions take the ghost value at the boundary faces
  (they averaged ghost and first cell, which at an inlet is not the feed).
  `GetTotalComponentMolesIn` (CSS mass-balance check, mass-balance panels)
  reconstructs the boundary flux without the dispersive term, matching the
  residual.
- **Flow boundaries on Darcy layers (Kozeny–Carman, Blake–Kozeny) deliver exactly the stream flow.**
  `FlowBoundaryCondition::Apply` computed the boundary-face flow of a Darcy
  layer with the ghost cell's mobility alone, K/(μ_ghost·Δz), while the face
  velocity that carries the gas into the bed obeys the face's Darcy law with
  the two half-cells in series. Whenever the ghost and first-cell viscosities
  differ (feed composition vs the bed gas, or the mirrored ghost temperature)
  the bed took in a different flow from the one the stream logs record (≈1 %
  in the new test; several per cent in the Streb 2021 decks, whose beds start
  in helium). The condition now matches the stream flow against the face's own
  velocity unknown, as Ergun faces (and the momentum-balance docs) already did.
- New regression tests `DispersionMassBalance.*`
  (`core/test/validation/test_dispersion_mass_balance.cpp`): a dispersive
  (D = 3e-3 m²/s) single-bed cycle with a flow-condition inlet at the bottom and
  a pressure-condition inlet at the top. Per step and component, the moles the
  stream logs record entering the bed equal the bed's inventory change (before
  the fix: errors of 0.4–50 %), and at cyclic steady state out/in of every
  component is 1 within 5e-4, the log quadrature error (before: O₂ 1.053, N₂ 0.983).
- Verification tests adjusted: `OpenSystemEnergyBalanceConvergesUnderGridRefinement`
  asserted first-order convergence of an energy closure error that came from the
  inlet ghost upwinding; the error is now 1.5e-3 → 6.6e-5 over the four grids
  (at least first order is asserted, and < 2e-4 on the finest grid instead of
  < 5e-3). `EndOfCycleProfileConverges` allows an absolute 2e-4 mol/m³ wobble at
  the ~1e-3 mol/m³ floor the gaps level off at.
- **Validation numbers that moved** (example decks re-saved; tolerances
  re-measured where they no longer held, each documented in the paper's
  README):
  - Ward 2022 (species fix; the bed had taken in ~2 % more CO₂ than fed): CO₂
    front time vs experiment +1.9/+1.7/+0.1 % → +4.2/+3.3/+1.5 % at 50/100/200
    cm³/min, outlet-curve NRMSE 0.18/0.13/0.029 → 0.33/0.24/0.12; thermocouple
    RMSE 1.19/2.06/4.01 → 1.18/1.18/2.76 K.
  - Streb 2021 (flow-face fix): CH₄ fronts ~3 % earlier; CH₄ front-time error
    A2 7.6 → 10.5 %, A3 0.3 → 3.1 %, A5 12.1 → 14.2 %, A6 8.7 → 11.7 %,
    A7 7.3 → 10.2 %, B1 0.7 → 2.1 %; A3 y_CH₄ NRMSE 0.21 → 0.50; A6 y_CO₂ NRMSE
    0.048 → 0.10; A2 thermocouple RMSE 14.1 → 18.6 K.
  - Nguyen 2023: CO₂ recovery of IX and X no longer exceeds 100 %
    (100.35/100.78 → 98.27/97.64 %); purity X 80.84 → 79.67 %, IX 84.69 →
    84.28 %; VIII productivity 0.1566 → 0.1545 (−1.4 %).
  - Within their bounds: Perez 2019 A–F recovery down by up to 1.1 pp
    (purity ≤ 0.2 pp); Arora 2021 O₂ recovery at cycle 50 4.24 → 4.53 % (PSA)
    and 19.88 → 20.74 % (PVSA); Ferré 2026 CH₄ recovery up by up to 0.75 pp;
    Casas 2012 H₂ breakthrough times ≤ 1.2 % earlier; Nguyen 2022 outlet-curve
    NRMSE improves (Fig. 4 50 %: 0.061 → 0.042); Vysyaraju 2024 He recovery
    17.32 → 17.54 %; Ward & Pini 2024 ≤ 0.2 %. `docs/validation.md` and
    `validation_summary.json` are regenerated.

### Changed
- **Cyclic steady state: the mass-balance methods no longer stop by accident.**
  On the way to CSS the per-cycle balance error swings through zero (a bed
  alternately gaining and losing a component), so the old single-cycle test
  with its 0.5 % band passed early: on the Yancy-Caballero (2020) 13X cycle at
  10 cells it stopped at the fifth cycle with purity and recovery 4–13 × 10⁻³
  from their converged values, and on `Perez2019_A`…`_F` 26 to 166 cycles
  early (KPIs up to 1.8 × 10⁻³ off). *Mass Balance (Total)* and *Mass Balance
  (Per-Component)* now also require the **end-of-cycle bed state** to have
  stopped changing: the largest relative RMS change since the previous cycle
  of the component loadings (scaled by the total loading), the mole fractions
  and the fluid, solid and wall temperatures
  (`CyclicSteadyState::EndOfCycleStateChange`) must be within the new
  **`css.state_tolerance`** (default 2 × 10⁻⁵; 0 switches it off). Every
  method's test must now hold on **`css.consecutive_cycles`** cycles in a row
  (default 3) before CSS is declared. The balance tolerance is unchanged: a
  tighter one cannot be relied on, because the balance carries a small
  systematic error of its own (up to 1 × 10⁻⁴ at CSS on `Perez2019_E`).
  With the defaults the Yancy cycle stops at cycles 59 and 100 (C1, C2,
  0-based) instead of 4, within 1.4 × 10⁻⁵ of the 150-cycle KPIs, and the
  example decks within 4.7 × 10⁻⁵ of their converged KPIs (`Perez2019_F`, which
  closes only ~1.5 % of its gap per cycle, 1.3 × 10⁻⁴); the stopping cycles
  and errors of 14 decks are tabulated in `docs/cyclic-steady-state.md`.
  `CyclicSteadyState` is class version 2: decks saved before it load with the
  defaults, so **existing decks that use a mass-balance method run longer and
  report converged (different) purity and recovery**, and Molar Profile decks
  stop at least two cycles later. `css.state_tolerance = 0` with
  `css.consecutive_cycles = 1` restores the old test. The solver's logs keep at
  least the cycles the check reads (one more than `consecutive_cycles`), even
  when `settings.max_cycles_to_keep` is smaller. `CSSResult`, `CSSRecord` and
  Python's `sim.css_history()` gain `state_change`, `state_tolerance`,
  `passing_cycles` and `required_cycles`; the solver log at level *medium*
  prints them after every cycle. Every paper case that runs to CSS moved
  (`docs/validation.md`): Perez 2019 A–F by up to 0.17 pp (A's recovery
  against the experiment crossed its bound, 0.294 → 0.417 pp; the bound is now
  0.5, see the Perez README), Nguyen 2023 I–X by up to 0.22 pp, Ferre 2026 by
  up to 0.32 pp, Ward & Pini 2024 by 0.04 pp and Vysyaraju 2024's He recovery
  by 0.64 pp (17.32 → 16.69 %); all within their bounds. Every bundled deck is
  re-saved with the two new fields, and the CSS decks with their new results.
- **Adsorbent library: one recommended entry per material** (catalogue schema 3).
  `library.json` groups its entries into 22 `materials` (id, name, family,
  `recommended` entry and why, `aliases`). A material's other entries are
  *variants*, each naming the product, form or data range that sets it apart;
  labels are the material name plus the variant ("Zeolite 13X (Zeochem Z10-02,
  CO2/N2 to 1 bar)") instead of "Material (Author year)". Each isotherm records
  its `data_quality` (measured with tabulated data, measured fit only, refit of
  other authors' data, copied from an earlier paper, not yet checked). The
  validator, the native library tests and the generated docs page (now grouped
  by material) enforce it. `family` moved from the entry to its material.
- `AddLibraryAdsorbent`, `Simulation.add_library_adsorbent` and
  `skarstrom.adsorbent_path` accept a material id (e.g. `"zeolite-13x"`) and add
  or return that material's recommended entry; `AdsorbentLibrary` gains
  `materials`, `FindMaterial`, `Resolve` and `Variants`. Entry keys are unchanged.

### Fixed
- **WENO and van Leer advection** (`advection_scheme = weno | van_leer`) are fixed; Upwind (the
  default, and every bundled deck) is unchanged. Compared line by line with the WENO of
  Haghpanah et al. (2013) / Yancy-Caballero et al. (2020) (PEESEgroup/PSA `CycleSteps/WENO.m`):
  (1) WENO's upwind-side candidate was the face value one face upstream, `(y[n-1] + y[n])/2`,
  instead of the extrapolation `3/2 y[n] - 1/2 y[n-1]`, which made the scheme first order;
  (2) both schemes gave the bed-end faces the average of the ghost and the first cell, but the
  ghost holds the inlet composition itself, so the bed received `(y_feed + y_1)/2` while the
  stream logs, KPIs and cycle mass balance counted `y_feed` (CO2 balance 0.94-0.98 on the
  Yancy-Caballero 13X cycle at 10 cells with dispersion off, where upwind closes to 1.0000);
  (3) built component by component, the limited faces did not sum to the cell sum, and
  linearised about a steep front they weight the downwind cell, so a departure of the cell sum
  of mole fractions from one grew without bound (van Leer reached a sum of 90 in a CO2/N2
  breakthrough). Now the bed-end faces take the upwind value; the first interior face next to
  an inlet extrapolates from the inlet value half a cell away (`2 y_1 - y_0`, as the reference;
  van Leer doubles that slope likewise); void cells are treated as well mixed; WENO uses the
  cell widths on non-uniform grids; and the interior faces are rescaled so their mole fractions
  sum to the upwind cell's sum, which couples the mole fractions two cells apart, so the
  Jacobian half-bandwidth for these schemes grows from `2 neq` to `2 neq + components - 1`.
  On the Yancy-Caballero 13X cycle at 10 cells, WENO now gives a CO2 recovery of 90.0 % for
  the minimum-energy case (PSASimulator.jl WENO reference 89.7 %; was 77.5 %), and its CO2
  balance with dispersion off closes to 1e-5 at every grid. Tests:
  `AdvectionSchemeConservation.EachSpeciesIsConservedThroughTheBedEnds` and
  `AdvectionSchemeConservation.CellMoleFractionsKeepSummingToOneAtASteepFront`.
- `CreateBoundaryValue` and `CreateInletTemperatureProfile` know the double-exponential
  profile. The web document layer builds profiles through the first factory, so a deck
  with a double-exponential pressure boundary (the Perez 2019 decks) lost it to a null
  profile, i.e. a constant 1 bar, in the browser. A unit test now checks every listed
  kind has a factory entry.

### Added
- A **Blake–Kozeny** momentum model (`MomentumModel::BlakeKozeny` = 2, builder kind and
  registry choice `blake_kozeny`, Python `layer.set_momentum("blake_kozeny")` /
  `add_layer(..., momentum="blake_kozeny")`, display name "Darcy (Blake-Kozeny)"):
  Darcy's law with K = ε³ d_p² / (150 (1 − ε)²), i.e. Ergun's viscous term without the
  inertial one. It is the pressure-drop law of Haghpanah et al. (2013) and Estupiñan
  Perez et al. (2019, SI Eq. S5). It takes the Darcy face path everywhere, like
  Kozeny–Carman. The stored values 0 (Kozeny–Carman) and 1 (Ergun) are unchanged, so
  existing decks load as before; a deck that uses the new value needs this engine.
- An optional **constant molecular diffusivity** for the macropore LDF coefficients
  (`macropore`, `macropore_capacity`, `macropore_knudsen`): registry leaf
  `adsorbent[...].kinetics[<component>].molecular_diffusion_coefficient` [m2/s], Python
  `set_rate_model(..., molecular_diffusion_coefficient=1.6e-5)` / `kinetics[c].molecular_diffusion_coefficient`.
  Above 0 it replaces the binary-diffusion D_m computed from T and P (which scales as
  1/P, so at 3-10 kPa evacuation pressures the coefficient was 10-33 times the value
  of the papers that use a constant D_m, e.g. Haghpanah et al. 2013 and Estupiñan Perez
  et al. 2019, Table 1). The default 0 keeps the previous behaviour bit for bit. Class
  versions bumped (macropore and macropore + Knudsen to 3, capacity factor to 2); older
  decks load with 0. Haynes is unchanged: its film term uses D_m with the Sherwood
  correlation, so a constant there is not a drop-in.
- **Ideal Adsorbed Solution Theory (IAST)** as a per-adsorbent **mixing rule**
  (`AdsorptionSource::mixing_rule_`, `MixingRule::None|IAST`; registry
  `adsorbent[<id>].mixing_rule` with choices `none`, `iast`; builder
  `SetMixingRule` and kind list `MixingRuleKinds()`; Python `ads.mixing_rule`,
  `ads.set_mixing_rule(kind)`). Under `iast` the mixture loadings come from the
  components' pure isotherms (any kinds, mixed freely), solved per cell by a
  bracketed Newton iteration on the reduced spreading pressure, warm-started
  from the cell's last solve. Closed-form spreading pressures for most kinds,
  Gauss–Legendre quadrature for Toth, Toth 2 and Redlich–Peterson. Absent
  components (y ≤ 0) take the infinite-dilution limit, so the loading is
  smooth through zero mole fraction. The evaluation functions are public in
  `adsim/equations/iast.h` and in Python as `skarstrom.evaluate_iast`. The
  solver log warns when IAST is combined with an extended (competitive) kind.
  The capacity-factor macropore coefficient (`macropore_capacity`), which
  evaluates q\* itself, takes the IAST mixture loading under the IAST rule.
  `AdsorptionSource` is at cereal version 1; older decks load with `none` and
  run exactly as before. Docs: the isotherms page.
- `IsCompetitiveIsothermKind(type)` and `PairedIsothermKind(type, out)` in
  `adsim/equations/isotherm_kinds.h`: which kinds couple components through a
  shared denominator, and each one's pure counterpart with the same parameters
  (and back). The IAST warning uses them and names the pure kind to switch to.
- A **double exponential** profile (`DoubleExponentialBoundaryValue`,
  `BoundaryValueType::DOUBLE_EXPONENTIAL`, builder kind `double_exponential`, Python
  `sk.double_exponential(end, rate_1, rate_2, weight, start=)`): a two-term decay
  towards the end value, v(t) = v1 + (v0 − v1)[w e^(−r1 t) + (1 − w) e^(−r2 t)], the
  form Estupiñan Perez et al. (2019) fitted to their rig's evacuation pressure. The
  rates are entered in 1/s. Registry leaves `<head>_double_exponential_start/_end/
  _rate_1/_rate_2/_weight` and `pressure_double_exponential_end/_rate_1/_rate_2/_weight`.
- A **capacity-factor macropore LDF coefficient** (`MassTransferCoefficientMacroporeCapacity`,
  kind `macropore_capacity`): k = (15 ε_p D_m / (τ r_p²)) · c / (ρ_p q\*), the
  Haghpanah et al. (2013) form the Rajendran-group papers use. The ratio is evaluated
  from the isotherm at max(c, c_floor), with the isotherm re-evaluated at the floored
  concentration, so it stays finite where c and q\* both vanish; capped at 1. The plain
  `macropore` kind is unchanged (it never applied the factor; its `ratio = 1.0` stub is
  gone).

### Changed
- **Native WebAssembly exceptions by default.** A new CMake option, `ADSIM_EMSCRIPTEN_EXCEPTIONS`, chooses the C++
  exception scheme of an Emscripten build: `wasm` (the new default, `-fwasm-exceptions`) or `js` (`-fexceptions`,
  the previous behaviour). The whole engine tree is compiled with the chosen flag, and `Adsim::adsim` now passes it to
  the consumer's compile and link. On the Skarstrom web solver, native exceptions ran 10 % faster on six example decks
  (4–17 %) with a 12 % smaller `.wasm`; they need Chrome 95, Firefox 100, Safari 15.2 or Node 17. **Consumers:** drop
  your own exception flags. `-sNO_DISABLE_EXCEPTION_CATCHING=1` is rejected by Emscripten together with
  `-fwasm-exceptions`; keep the old scheme with `-DADSIM_EMSCRIPTEN_EXCEPTIONS=js`. The subproject consumer test now
  checks that an exception thrown inside the engine reaches the consumer's catch, and CI runs it with each scheme.
- CI builds the Emscripten consumer with Emscripten 6.0.13 (was 4.0.10).
- **Perez 2019 example decks** (`Perez2019_A/B/C1/D1/E/F`) now use the paper's model
  forms, after an audit of the deck against the paper and its SI
  (`core/test/papers/perez_2019/README.md`, provenance and attribution tables): the
  two-term exponential evacuation pressure of Sect. 4.3 (0.019 and 0.101 1/s; the split
  of the terms is not printed and an equal split is used, chosen on A), wall ends at
  ambient (SI Table S2) and the capacity-factor LDF of SI Eq. S4. The four-step
  recoveries, 8-10 pp above the experiments before, are now within 0.7-1.1 pp for A and
  B; the attribution shows the evacuation pressure history was the cause. The decks keep
  Kozeny-Carman: the paper calls the pressure drop negligible, Ergun is worth 0.3 pp, and
  it fails the initial-condition calculation of the fast-feed connected configuration in
  `ConfigD1_ConnectedBC` (an open engine item). `examples/perez_2019.py` builds the same
  decks.

### Changed
- **Ward 2022 example decks** (`Ward2022_Q50ccm/Q100ccm/Q200ccm`) now use the
  paper's model forms, after an audit of the deck against the paper text
  (`core/test/papers/ward_2022/README.md`, provenance and attribution tables):
  helium as the carrier (the CO2/He experiment), the paper's dispersion
  coefficient (Eq. 4 with D_m = 0.605e-5 m2/s, times the factor 4 the paper
  fitted), -dU_1 + RT as the heat of adsorption (32.4 kJ/mol), the wall ends
  held at ambient (Table 4) and the Ergun pressure drop. The CO2 front now
  arrives 0.1-1.9 % late instead of 4-6 % early, the curve NRMSE is 3-18 %
  instead of 34-38 %, and the temperature rise is within 0.9-2.9 K of the
  measurement (it was 8-11 K high). The Ward test's temperature-rise
  indicator follows the paper's Table 9 (against the feed temperature).
  `examples/ward_2022.py` builds the same decks.

### Added
- A **log-linear** profile (`LogLinearBoundaryValue`, `BoundaryValueType::LOG_LINEAR`,
  builder kind `log_linear`, Python `sk.log_linear(end, start=, time=)`) for pressures,
  flows and inlet temperatures: v(t) = v0 (v1 / v0)^(t / t_r), a geometric ramp whose
  relative rate of rise d(ln v)/dt is constant. A pressurisation from vacuum with a
  linear ramp puts most of the relative pressure rise, and with it the inlet pressure
  gradient and approach to fluidisation, in the first seconds; the log-linear ramp
  spreads it over the step. It holds its end value after the ramp, and ramps linearly
  when the start or end value is zero or negative. Registry leaves
  `<head>_log_linear_start/_end/_time` and `pressure_log_linear_end`.

### Changed
- Solver residual, byte-identical: the competitive concentration-based
  Langmuir isotherms (`ExtendedLangmuirIsotherm_Concentration`,
  `ExtendedDualSiteLangmuirIsotherm_Concentration`, the kinds most example
  decks use) gain the single-pass `UpdateAll` the pressure-based ones had, so
  their shared denominators and exponentials are computed once per cell
  instead of once per component (Illustrative TSA: 17% fewer instructions for
  the run, the isotherm 2.6x cheaper). Every competitive isotherm's
  per-component `Update` is now that pass for one component, which also
  serves the capacity-factor MTC that re-runs the isotherm. The binary
  diffusion model memoises the Neufield collision integral and `T^1.5` per
  cell on the exact temperature bits (`TemperatureCache`), since most residual
  evaluations repeat the previous temperature in most cells (15% fewer
  instructions in that model).
- Solver residual, byte-identical: the Langmuir and dual-site Langmuir isotherm
  functions (and their concentration-based variants) compute each `exp(q/(R T))`
  factor once instead of twice (GCC's default `-fmath-errno` does not merge the
  duplicate calls, so Linux builds paid 4 `exp` per cell per component), and a
  constant mass-transfer coefficient is evaluated once per layer instead of once
  per cell (`ExpressionParam::IsRunConstant()`). -17% instructions per residual
  call on FiveStepProductPurge; CSV output identical on six example decks.
- Solver: two settings are now on by default (`IDASettings`, transient):
  - `suppress_alg_` with `pressure_differential_`: the pressure is tagged a
    differential unknown (its residual carries dP/dt) and IDA's local error
    test leaves out the algebraic entries, i.e. the ghost cells (mirror
    relations with no time derivative) and the face velocity. Their jumps at
    a boundary-condition switch used to fail the error test and force tiny
    restart steps; the cyclic example decks now take 40-60% fewer steps
    (1.3-2.1x wall) at the same accuracy against a reltol = 1e-8 reference.
  - `alias_lte_solid_temperature_` and `derived_concentration_`: with local
    thermal equilibrium the solid temperature is a copy of the fluid
    temperature instead of an unknown, and the gas concentration is derived
    from P and T (C = P / RT; no residual reads dC/dt). Two unknowns per cell
    fewer, a narrower band, one colour fewer (1.1-1.25x).
  The equations solved are unchanged; the integration path is not, so
  results move in their last digits (the example decks are re-saved). The
  per-step boundary/outlet logs have fewer points than before, so a value read
  from them at an exact time is interpolated over a longer step. Set the
  switches to `false` for the previous behaviour.

### Changed
- Solver: the banded Jacobian matrix is sized from the coupling reach a
  difference-quotient probe measures at the initial state (12 / 16 instead of
  2 neq = 20 / 20 diagonals at ten equations per cell), about 45% less LU
  work; results are byte-identical. If a Jacobian audit later finds a
  coupling outside the band, the solver widens it to the full reach and
  restarts from the current point (logged at medium level).
  `IDASettings::band_from_probe_` switches it off.

### Added
- Transient (not serialised) `IDASettings` switches for solver experiments,
  all off by default: `alias_lte_solid_temperature_` and
  `derived_concentration_` (drop Ts and C from the DAE unknowns),
  `suppress_alg_` (`IDASetSuppressAlg`), `delta_cj_lsetup_`
  (`IDASetDeltaCjLSetup`) and `pressure_differential_` (tag P as a
  differential unknown). `bench_solver` gets `--unknowns`, `--band`,
  `--suppress-alg`, `--dcj`, `--p-diff` and `--reltol`; its report adds the
  band widths, out-of-band count and whether the band was widened.
- **Engine internals de-duplicated** (no behaviour or deck-format change): the
  twenty concrete isotherm classes share one `ParamIsotherm<Params, kType>` base and
  only declare their `Update` (archives are byte-identical: the parameter map keeps
  its name and each class its `cereal_class_version`); the four flow boundary value
  kinds keep their `profile_` and serialisation in `IFlowBoundaryValue`; the
  per-stream `GetComponentMolarFlow` / `GetEnthalpyFlow`, which were copied into
  every stream kind, live once in `IBoundaryStream` with a `BedInletTemperature`
  hook for the pump-driven kinds' compression heating; `EquationLog` / `BoundaryLog`
  getters and face interpolation, the KPI bed-accumulation integrals and the
  compressor / vacuum-pump cost structs each have a single implementation. The
  unused `CalculateAccumulation_Volume` is gone. Test fixtures that were copied
  across files (the validation PSA cycle, the feed/hold integration deck, the
  Ogata-Banks solution) are shared headers now.

## [0.3.0] — 2026-10-25

### Added
- Wall pressure design (`adsim/objects/wall_design.h`): the minimum wall
  thickness of a cylindrical column for ASME BPVC VIII-1 UG-27 (with
  Appendix 1-2 for thick shells) or ASME B31.3 304.1.2, with a corrosion
  allowance, and for full vacuum by the formula method of ASME Code Case
  2286 (VIII-2 4.4.5.1). New `BedWall` fields `design_code_` and
  `corrosion_allowance_`; registry paths `wall.design_code`,
  `wall.design_pressure`, `wall.design_temperature`,
  `wall.weld_joint_efficiency`, `wall.corrosion_allowance`,
  `wall.vacuum_service`. Elastic moduli of the wall materials
  (`GetElasticModulus`). Python: `sim.wall_design()`.
- Operating-limit warnings (`adsim/solver/operating_limits.h`): at the end of
  a completed run the solver checks the last logged cycle and warns, per step,
  when the pressure passes the wall's design pressure or goes below
  atmospheric without vacuum service, when the wall passes its design
  temperature, and when the approach to fluidisation passes 1 (with where and
  when). At the start of a run it warns when the wall is thinner than its
  design requires (`WallDesignWarnings`). Python: `sim.operating_limits()`;
  CLI: `warnings` in `skarstrom run --json`. Docs: `docs/wall-design.md`.
- Warning switches (`adsim/solver/warning_settings.h`, `IDASettings::warnings_`,
  cereal version 6): each advisory warning (pressure step change, wall
  thickness, design pressure, vacuum, design temperature, fluidisation) can be
  switched off in the deck; registry paths `settings.warn_<name>`. Docs: the
  Warnings section of `docs/solver-settings.md`.

### Changed
- Inlet mole fractions (pressure boundaries and every stream kind) and the
  initial-condition mole fractions are expressions (`ExpressionMap`, a
  component-keyed map of `ExpressionParam`s in `adsim/math/expression_map.h`)
  instead of plain numbers, so a composition can use global variables
  (`y_feed`, `1 - y_feed`) or a fraction unit (`21 [%]`, `400 [ppm]`). The
  registry lists `endpoint[ID].y[C]` and `initial.y[C]` as Expression
  parameters (a plain number stays tunable). The sum-to-1 checks use the
  evaluated values. Archive versions: `IBoundaryStream` 5,
  `PressureBoundaryCondition` 5, `InitialConditions` 3; older decks, whose
  mole fractions are numbers, still load. A deck saved by this version does
  not load in 0.2.0 or earlier.
- Vacuum service no longer sizes the wall with 1 atm as an internal pressure
  in UG-27 (not conservative: buckling governs) and no longer ignores the
  design pressure; the larger of the internal and the external requirement
  is used.
- `BedWall` cereal version 4. Its version was declared in `wall.cpp`, where
  no archive saw it, so decks carry version 0 for the wall; they load
  unchanged. The declaration is now in `wall.h`.

### Removed
- `CalculateAsmeMinWallThickness`, `AsmeWallThicknessResult` and
  `BedWall::CalculateMinThickness`; use `DesignWall` / `DesignBedWall`.

## [0.2.0] — 2026-10-24

### Added
- Sensitivity analysis and KPI error bars (`adsim/solver/sensitivity.h`):
  Morris screening (which inputs move the KPIs) and Monte Carlo propagation
  with Latin hypercube sampling (median, 5-95 % band with bootstrap
  intervals, a convergence check, and each input's share of the spread from
  a rank regression). Inputs are registry paths with uniform, triangular or
  normal distributions; plans are seeded and reproducible on every platform.
  The engine plans and analyses; callers run the samples
  (`EvaluateSample`), which must reach cyclic steady state by default.
  Python: `skarstrom.sensitivity` (`Study.screen`, `Study.propagate`,
  parallel `workers`); CLI: `skarstrom sensitivity`. Docs:
  `docs/sensitivity.md`.

### Changed
- `examples/notebooks/sensitivity_analysis.ipynb` now runs the two-stage
  study instead of one-at-a-time finite differences.
- The solver log no longer ends a run with the IDA statistics line
  ("Statistics: N steps, N residual evals, ..."); the completion line with
  the wall time is the summary. The counters stay available through
  `CoupledSolver::PrintStatistics()` and `SolverData::GetStatistics()`.

### Removed
- The unsourced legacy adsorbent library entry `zeolite_13x` ("Zeolite 13X,
  CO2/CH4 (legacy)") and its blob `data/adsorbents/zeolite_13x.json`. The
  sourced 13X entries (`zeolite_13x_ferre2026`, `zeolite_13x_perez2019`,
  `zeolite_13x_streb2021`) remain.
- The `bulk_density` property from `data/adsorbents/library.json`: the bed
  (bulk) density depends on how a layer is packed, so it is a layer property,
  not a property of the adsorbent material. The layer's bed voidage and the
  particle density determine it.

### Fixed
- The polynomial pump efficiency model had no P^2 term: it evaluated
  eta = a + b P + c P^3 + d P^4 + e P^5. It is now the full fifth-degree
  polynomial eta = a + b P + c P^2 + d P^3 + e P^4 + f P^5, with a new
  coefficient `f` (registry and Python `poly_f`). `PolyPumpEfficiencyModel`
  is now class version 3; a version-2 deck's c, d, e load as d, e, f with
  c = 0, so its efficiency and results are unchanged.
- `AddComponentToDeck` now seeds a 0 adsorbed-phase heat capacity for the new
  component (and `RemoveComponentFromDeck` drops it), as the Python
  `AddComponent` already did. A front end that lists the map's entries showed
  no heat-capacity field for a component added through the shared cascade
  until the deck had been run once.

### Security
- Release wheels build with cibuildwheel v4.3.4 (was v4.3.1), whose pip,
  certifi and manylinux images no longer trust the compromised
  eMudhra/emSign certificate authority (October 2026). Every CI job now
  upgrades pip before installing from PyPI. The 0.1.0 files on PyPI were
  checked (hashes, RECORD files, no `.pth` files, Python sources identical
  to the tag) and are unaffected.

## [0.1.0] — 2026-10-20

First public release of the Skarstrom engine under the Apache License 2.0.

### Changed (units)
- Unit strings are parsed and converted with the LLNL units library
  (BSD-3-Clause, new submodule `external/units`, compiled into the engine)
  instead of a hand-kept table. Any unit LLNL units knows works, with SI
  prefixes, and typos are still errors (strict parsing). The engineering
  conventions are kept: everything after `/` is in the denominator
  (`W/m2-K` = W/(m²·K)), a lone `degC` is absolute, `C`, `F` and `A` are
  °C, °F and the ångström, and `ccm`, `SCCM`, `SCFM` and `Nm3` are gas-flow
  units at 0 °C and 1 atm. Only units of length, mass, time, temperature and
  amount of substance are accepted. `LookupUnitSymbol` is removed.
- An inline `[unit]` now gets the unit category of its dimension: heat
  transfer coefficients and viscosities were Custom before.
- Python: pint is a dependency, and `skarstrom.ureg` / `skarstrom.Quantity`
  give its application registry. Scripts set values with pint quantities
  (`sim.wall.thickness = 3.1 * u.mm`) or a number and its unit
  (`node.set("thickness", 3.1, "mm")`); every example script and the docs
  now do, instead of unit strings. Strings still accept deck-syntax
  quantities (`"2 [min]"`) and expressions.

### Added (Python)
- Pump-driven streams, whose flow follows from a shaft power (constant, or a
  polynomial of the boundary pressure): `sk.PumpStream(name, power=, pump=)`,
  `adsim::build::AddPumpStream`, and registry entries `endpoint[N].power`,
  `power_poly_a..f` and the pump's settings.
- Buffer tanks: `inlet.set_buffer_tank(source, percentage=)`,
  `adsim::build::SetBufferTank`, `endpoint[N].buffer_tank.percentage` [%].
- Experimental data stored in the deck: `sim.experimental_data` (`add`,
  `load_csv`, `remove`, `clear`, `[name].compare(x, y)` for RMSE / NRMSE).
- `to_script` and `describe()` cover pump-driven streams and buffer tanks.

### Added (KPIs)
- A **recycle** role in the KPI configuration (`Recycle_Endpoints` in the
  deck, `recycle=` in `sim.kpi.track` and `adsim::build::SetKPI`): inlets that
  return product to the bed (a purge or a light-product pressurisation fed
  from the product). Recovery, productivity, production rate and specific
  energy use the net product (product minus recycle); purity stays the purity
  of the collected product. Before, a recycle inlet could only be ticked as
  product, which subtracted it from the purity as well.

### Changed
- Python: `skarstrom.Pump` is now the pump specification the builder takes
  (`sk.Pump("vacuum_pump", efficiency=0.7)`); the deck object behind
  `endpoint.pump` is `skarstrom.model.Pump`.
- Contact is through LinkedIn instead of email (README "Get involved",
  SECURITY.md, CODE_OF_CONDUCT.md); the README and docs gain the logo, a
  "Why Skarstrom" introduction and a call for steering-committee members.
- README: a "Browser interface" section introducing the Skarstrom website
  (https://www.skarstrom.co.uk/), the browser front end built on this engine.

### Fixed (registry)
- `layer[ID].heat_dispersion_coefficient` (constant model) was declared in
  m²/s; it is the energy balance's effective axial thermal conductivity, in
  W/(m·K). Its unit, name and suggested bounds are corrected (values are
  unchanged).
- The extended-Sips `B1` parameter was declared in 1/bar; the isotherm
  multiplies it by the pressure in Pa, so it is 1/Pa (unit and bounds fixed,
  values unchanged). A value written with a unit, e.g. Table 3's
  `"1.129e-4 1/bar"`, now converts correctly.

### Added (choices)
- Model and mode switches are named: the registry lists `choices` for
  enum-valued integers (`css.method`, `settings.acceleration_method`,
  `settings.advection_scheme`, `energy_balance.energy_balance_mode`,
  `cycle.step_time_mode`, `bed.thermal_equilibrium_mode`, the fluid modes,
  `layer[ID].momentum_model`); `SetText` (Python strings, `--set`) accepts the
  name, e.g. `sim.css.method = "mass_balance_component"`, and the Python
  object layer reads names back. Numbers still work; out-of-range numbers are
  rejected.

### Removed
- `adsim/tools/eigenlldb.py`, Eigen's LLDB pretty-printer (unused).
- Example decks renamed so every name is a Python identifier:
  `Ward_2022_Q=50[ccm]` → `Ward2022_Q50ccm` (and `Q100ccm`, `Q200ccm`),
  `Nguyen_2022_Fig4`/`Fig5` → `Nguyen2022_Fig4`/`Fig5`, `streb_2021_A1`/`A3`
  → `Streb2021_A1`/`A3`. The shell-safe-name allowlist is now empty.
- Python: `Simulation.steps` is a collection of step objects (names:
  `sim.steps.names`); `skarstrom.examples()`, `example_path()` and
  `copy_example()` are replaced by the `skarstrom.examples` module; the CLI's
  `examples` command lists names without `.json`.

### Fixed
- Ergun layers no longer fail at a step switch that opens a flow boundary
  whose streams follow the face pressure (a vent valve, a pump) on a bed the
  previous step left away from the streams' pressure: the Perez 2019 D1 cycle
  with a 0.2 m/s feed, the light product vented through a Cv = 10 valve at
  1 bar and recycled through a connection to a 150 s pressurisation ending at
  101325 Pa failed IDA's corrector at the start of every feed step and the
  consistent-IC restart in the third cycle ("convergence test failure (may
  indicate initial condition calculation failure)"). The face velocity has to
  jump from a standstill to several m/s, and the implicit Ergun residual's
  slope in it changes by an order of magnitude across the jump. The flow
  boundary of an Ergun layer now solves its face problem (the streams' flow
  law and the Ergun law) for the face velocity and ghost pressure inside the
  residual and imposes the root, so the two unknowns' Jacobian block is the
  identity (`FlowBoundaryCondition::ImposeFlowFace`). Results of Ergun decks
  change only within the solver tolerance; Darcy (Kozeny-Carman) faces are
  untouched. Regression test `ErgunValveSurgeTest`;
  `Perez2019Test.ConfigD1_ConnectedBC` is back on Ergun.
- Ergun layers no longer fail at a step switch that moves the boundary
  pressure by a large factor (a constant-pressure feed re-pressurising an
  evacuated bed, 0.05 -> 1 bar, failed IDA's corrector at the start of every
  pressurisation step; the restart from a consistent initial condition that
  rescued it gave out after about ten cycles, and sooner with a bottom void).
  The boundary faces' Ergun coefficients used the ghost cell's density and
  viscosity, a mirror construct (P = 2 Pf - P1) that jumps with the boundary
  pressure; they now use the interior neighbour's. Results of Ergun decks move
  by less than 0.1 % (the density change over half a cell); Darcy
  (Kozeny-Carman) results are unchanged. Regression test
  `ErgunPressureSwitchTest`.
- The KPI configurations of the light-product-pressurisation decks
  (Perez2019_E, _F, Nguyen2023_Exp_VI–X) listed the pressurisation inlet as
  product. That stream is N2-rich gas moving within the cycle, not CO2
  product, and its negative contribution made the CO2 purity NaN. The product
  is now the evacuation stream alone, as in Perez2019_D1 and the papers
  (a defined CO2 purity instead of NaN). The validation numbers were already
  computed this way and do not change.
- Perez2019_E, _F and Nguyen2023_Exp_VIII–X stopped at their 250-cycle cap
  before reaching cyclic steady state. Their CO2 inventory settles slowly:
  the per-component mass balance closes to 0.5 % only after about 450 (E),
  1000 (F) and 300–500 (VIII–X) cycles, long after the gas profiles stop
  changing. The caps are now 1500 (Perez E/F) and 1000 (Nguyen LPP), so the
  decks and the validation report results at CSS. Perez E/F agree better
  with the experiments (CO2 purity 1.9 and 2.3 pp low instead of 5.0 and
  8.9 pp); their tolerances are tightened accordingly.
- A value with an inline unit of the wrong dimension (`step time = "2 [bar]"`)
  was converted silently (to 200 000 s); it is now rejected.
- Competitive isotherms summed their per-component terms in `std::unordered_map`
  order, which depends on the order of the entries in the deck file and on the
  standard library. A deck and its re-saved copy could therefore run to
  slightly different numbers (seen on macOS arm64, where FMA contraction makes
  even a two-component sum order-dependent). Isotherm parameters are now kept
  in key order (`std::map`); the deck format is unchanged.
- CI: the "example decks unchanged" check no longer uses `A && B || C`
  (shellcheck SC2015) and also fails when the test suite deletes a file.

### Added
- The solver log warns, once at the start of a run, about a step whose
  constant pressure boundary differs by more than 25 % from the pressure the
  step is expected to start at (the end value of the previous pressure
  boundary, or the initial pressure for the first step): the bed end then
  sees an instantaneous pressure change the integrator has to resolve, and a
  linear or exponential ramp avoids it. Ramps never trigger it
  (`BoundaryPressureStepChangeWarnings`, `adsim/solver/deck_warnings.h`).
- Building a simulation from scratch. In the engine, `adsim/objects/deck_builder.h`
  creates components, adsorbents (isotherms by kind, rate models), the bed
  shape, wall, layers and their models, steps, pressure and flow boundaries,
  streams and valve streams, profiles, pumps, connections, energy sources,
  KPI endpoints and user variables, each model chosen by a snake_case kind
  name. In Python, `Simulation.new()`, `add_variable`, `add_component`,
  `add_adsorbent`, `add_layer`, `add_step`, `connect`, `set_isotherm`,
  `set_rate_model`, `set_shape`,
  `set_material`, `step.bottom.set_streams` / `set_pressure` / `set_closed`,
  `add_energy_source`, `sim.kpi.track`, with `skarstrom.velocity`,
  `molar_flow`, `linear`, `exponential`, `Stream`, `ValveStream`, `Pump`;
  `skarstrom.build_kinds()`, `sim.describe()` and `skarstrom.to_script(sim)`,
  which writes the builder code for any deck; a test checks that this round
  trip reproduces all 33 example decks and that five run to identical results.
- Every example script (`examples/*.py`) builds its cases from scratch in
  code, every value explicit with its unit, instead of loading a deck;
  `build(case)` returns the simulation and a test checks it reproduces the
  shipped deck.
- Parameter registry: every value of the example decks is now settable —
  initial conditions (`initial.*`), `fluid.*` (adsorbed-phase heat
  capacities), `layer[ID].cells` and `mass_fraction[...]`, profile ramps of
  inlet temperatures and flows, valve coefficients, the other pump
  efficiency models, energy sources (`step[ID].energy[layer].power`), void
  regions, particle heat transfer, `cycle.step_time_mode`, and inlet and
  backflow compositions of every endpoint.
- Python: deck objects held in variables (a step, a layer, `sim.bed`) follow
  structural edits instead of going stale.
- Python: the deck as typed objects (`skarstrom.model`). `sim.steps["Feed"].time`,
  `sim.steps[0].bottom.temperature`, `sim.steps["Feed"].bottom.y["CO2"]`,
  `sim.layers[0].length`, `sim.adsorbents["13X"].isotherm["CO2"].b1`,
  `sim.variables[...]`, `sim.cycle`, `sim.bed`, `sim.wall`, `sim.settings`,
  `sim.css`, `sim.energy_balance`, `sim.info`. They are views onto the
  parameter registry (string paths keep working); misspelt or absent fields
  raise `AttributeError` with suggestions; editors complete the fields and
  show their SI units. A test checks every registry parameter of every
  example deck is reachable this way.
- Python: `skarstrom.examples`, one attribute per bundled deck
  (`skarstrom.examples.Perez2019_A.load()`, `.path`, `.title`, `.copy_to()`),
  generated from `examples/decks/` by `scripts/gen_examples_module.py`
  (checked in CI).
- Units. A bare number is SI, as before; a value can now carry its unit as a
  string (`"2 min"`, `"25 degC"`, `"35 kJ/mol"`, also `"2 [min]"`), as a pint
  Quantity, or with `unit=`; `get(..., unit=...)` reads in any unit;
  `Simulation(deck, require_units=True)` rejects bare numbers for dimensional
  values; `skarstrom.units.convert()`. In the engine: `ParseUnitExpression`
  reads compound units (`W/(m^2*K)`, `W/m2-K`, `kJ/(kg-K)`, `1/bar`,
  `Nm3/h`...), `ConvertUnit` and `SplitQuantity`; `Parameter::SetText` (and
  so the CLI's `--set`) takes `"<number> <unit>"` and checks the unit's
  dimension against the parameter's. `ParseUnitSuffix` falls back to unit
  expressions for symbols missing from its dictionary.
- `DeckRoundTrip` tests: every example deck's numbers parse exactly and
  survive save/reload bit for bit, and a run is unchanged when every map in
  the deck is listed in reverse order.

### Added
- The `adsim` C++20 simulation engine: 1D finite-volume packed-bed model
  (mass, momentum, energy and wall energy balances; 20 isotherm models;
  linear driving force kinetics with several coefficient correlations;
  dispersion and heat-transfer correlations; CoolProp fluid properties),
  multi-step and multi-bed cycles with valves, pumps, buffer tanks and step
  connections, SUNDIALS IDA integration, cyclic-steady-state detection and
  Aitken acceleration, KPIs, a parameter registry and a dlib optimiser.
- Public headers for front ends: `adsim/objects/deck_io.h` (load decks with
  either cereal root), `adsim/objects/deck_edit.h` (component, adsorbent and
  connection edits that keep a deck consistent),
  `adsim/equations/isotherm_kinds.h` (isotherm kind tags, parameter access,
  evaluation) and `adsim/solver/isotherm_fit.h` (the isotherm fitter).
- CMake build with presets for Linux, macOS and Windows; `find_package(Adsim)`
  install/export; use as a subproject (`add_subdirectory`) with front-end
  friendly defaults; builds with Emscripten.
- GoogleTest suite (~670 tests): unit, integration, analytic verification and
  quantitative validation against ten published studies.
- The `skarstrom` Python package (scikit-build-core + pybind11) and CLI
  (`run`, `params`, `examples list|run|path|copy`, JSON output), bundling all
  example decks and the adsorbent library; structural edits from Python
  (`add_component`, `remove_component`, `add_library_adsorbent`).
- 33 example decks, a runnable Python script per deck family in `examples/`,
  and three executed notebooks.
- A curated, cited adsorbent library (`data/adsorbents/`) and cycle templates
  (`data/cycles/`).
- MkDocs documentation with generated validation and adsorbent-library pages.
- GitHub Actions: CI on Linux, macOS and Windows, the Python wheel, the
  Emscripten build and the docs; release workflow with cibuildwheel wheels (CPython 3.10–3.15),
  sdist, source tarball and gated (Test)PyPI trusted publishing; docs
  deployment to GitHub Pages.
