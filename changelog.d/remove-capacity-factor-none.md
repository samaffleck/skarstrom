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
