### Fixed — validation and case-study pages
- Verification: the `ctest -R` filter now matches every test suite in `core/test/validation/` (it missed 36 suites), and the file table lists the 16 test files that it did not list. The table gives the real directory of `test_cubic_eos.cpp`, `test_fugacity_basis.cpp` (unit) and `test_real_gas_equivalence.cpp` (integration).
- Arora 2021 tutorial: the purge stream is named "Product purge", so its path is `step[Purge].top[Product purge].molar_flow`. The page also shows `Layer.set_composition` to change the adsorbent.
- Perez 2019 tutorial: the rate model is the `macropore_capacity` preset of the series-resistance coefficient, and the 0.35 is its macropore void fraction (the particle void fraction of the deck is 0). The library link gives the label of the entry. The Python package has no wrapper for `DisconnectPair`.
- CO₂ VSA case study: `variable[p_feed_header]` is in the four-step deck only. The defaults of the optimisation script are given.
- The prose of these pages follows ASD-STE100 Simplified Technical English. No number from a paper or a run changed.
