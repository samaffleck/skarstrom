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
