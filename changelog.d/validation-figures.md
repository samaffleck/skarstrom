### Added — Reproduced Figures docs page
- The docs have a new page, **Validation > Reproduced Figures**
  (`docs/validation-figures.md`). It plots the simulated outlet mole fractions
  and thermocouple temperatures next to the digitised experiments, with a
  parity plot of the published scalar values. It shows only the papers whose
  validation is complete (a `showcase` record in `core/test/papers/papers.json`):
  for now Ward & Pini 2022 and Streb & Mazzotti 2021, both labelled as
  calibrated on the data they are shown against. The other papers stay on the
  Validation page until their open items are closed.
- The Nguyen et al. 2022 and Fernández et al. 2015 tests also record their
  curves, so their figures appear once those papers are re-validated.
- The paper tests record the plotted curves (`CaseReport::AddPanel` in
  `core/test/fixtures/validation_metrics.h`). `scripts/docs/gen_validation_page.py`
  merges them into `core/test/papers/validation_figures.json` and draws the
  plots, so the page always shows the last validation run. CI checks that the
  page and the plots are up to date.
- `gen_validation_page.py --merge` now replaces only the papers that have files
  in the directory, so one paper suite can be re-run on its own.
