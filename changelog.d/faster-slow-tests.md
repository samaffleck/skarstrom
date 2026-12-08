### Changed — test suite runtime
- The slow CSS verification tests (`CSSReference`, `CSSStartIndependence`, `GridSequencing`, and the Newton–Krylov comparisons on Perez 2019 A and Nguyen 2023 X) run their decks at half the shipped cells per layer. The stops and the measured distances from the CSS stay within a few percent of those on the shipped grids; `ADSIM_CSS_CELL_FRACTION=1` runs the shipped grids.
- The Perez 2019 "paper protocol" re-run (report only) runs only with `ADSIM_PEREZ_PAPER_PROTOCOL` set, and `CycleSensitivity.MeasureCostAndAccuracy` times each case once unless `ADSIM_SENSITIVITY_TIMING_REPEATS` is set.
- Value-parameterized tests get ctest names without the `# GetParam() = ...` comment, so ctest keeps their durations and starts the slowest tests first.
- CI: the all-tiers run (main, nightly, manual) runs in two jobs per platform, the paper suites (`-L paper`) and the rest (`-LE paper`). Pull requests still run one fast-tier job per platform.
