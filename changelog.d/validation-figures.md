### Added — Reproduced Figures docs page
- The docs have a new page, **Validation > Reproduced Figures**
  (`docs/validation-figures.md`). It plots the simulated outlet mole fractions,
  thermocouple temperatures and bed temperature profiles next to the digitised
  experiments and the papers' own model curves (Ward & Pini 2022, Nguyen et al.
  2022, Streb & Mazzotti 2021, Fernández et al. 2015), and adds a parity plot of
  the published scalar values (purity, recovery, productivity, energy, front
  times) for every validated paper.
- The paper tests record the plotted curves (`CaseReport::AddPanel` in
  `core/test/fixtures/validation_metrics.h`). `scripts/docs/gen_validation_page.py`
  merges them into `core/test/papers/validation_figures.json` and draws the
  plots, so the page always shows the last validation run. CI checks that the
  page and the plots are up to date.
- `gen_validation_page.py --merge` now replaces only the papers that have files
  in the directory, so one paper suite can be re-run on its own.
