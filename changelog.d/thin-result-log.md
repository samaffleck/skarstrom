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
