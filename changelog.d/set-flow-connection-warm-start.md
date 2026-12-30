### Fixed — a warm start keeps the old flow of a connected set-flow pair
- A connection can join two set-flow streams, for example a light-reflux draw and a light-reflux inlet. A change of the flow of such a pair now takes effect in a run that starts from an earlier cycle state. This applies to `sim.run(initial_state=...)`, `set_initial_state`, `run_cycle`, the warm-started optimiser and studies, and Newton–Krylov acceleration. Before, each stream replayed the log of the other, so no cycle after the first read the flow of the deck. A warm start kept the old flow, reached CSS and gave the old KPIs with no warning.

### Changed — the outlet sets the flow of a connected set-flow pair
- The outlet of such a pair uses its own flow in each cycle, and the inlet replays it (`BoundaryStream::SetsConnectedFlow`, and `docs/connecting-beds.md`, "Two set-flow streams"). Before, the step that ran first in the first cycle set the flow. Two kinds of deck give different results:
    - decks with the inlet step before the outlet step and different flows on the two streams. The flow of the outlet now applies.
    - decks with a velocity or a volumetric flow on the pair. The flow now follows the gas at the bed end in each cycle. Before, the moles of the first cycle stayed.
- The replay options `max_pressure` and `non_negative` on the inlet no longer reduce the draw of the outlet in the next cycles. The gas that the inlet does not take is lost from the pair, as the documentation says.
- Connections with a valve stream, a pump stream or a pressure boundary on one end do not change. No result of a bundled example deck changes.
