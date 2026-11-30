### Added — Reproduced Figures docs page
- The docs have a new page, **Validation > Reproduced Figures**
  (`docs/validation-figures.md`). It plots simulated outlet compositions,
  thermocouple temperatures and outlet flows next to the digitised
  measurements and the papers' own model curves, with a parity plot of the
  published scalar values. It shows only papers whose validation is complete
  (a `showcase` record in `core/test/papers/papers.json`); none is complete
  yet, and the page says so.
- The paper tests record the plotted curves (`CaseReport::AddPanel` in
  `core/test/fixtures/validation_metrics.h`). `scripts/docs/gen_validation_page.py`
  merges them into `core/test/papers/validation_figures.json` and draws the
  plots, and CI checks that the page and the plots are up to date.
  `--merge` now replaces only the papers that have files in the directory.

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
