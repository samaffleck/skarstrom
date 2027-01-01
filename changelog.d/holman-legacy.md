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
