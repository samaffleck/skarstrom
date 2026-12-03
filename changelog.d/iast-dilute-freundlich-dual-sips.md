### Fixed — IAST: unbounded dilute loading of Freundlich and dual-site Sips
- Under the IAST mixing rule, a Freundlich term (`freundlich`, `freundlich_c`) or a dual-site Sips site with exponent n < 1 had an infinite Henry slope. The infinite-dilution loading of an absent component (y ≤ 0 ahead of a front) then diverged at the edge of a bed that starts in an inert gas. Below 1e-4 of the total pressure, each dual-site Sips site with n < 1 now takes the same continuation as the Sips family. A Freundlich term takes a Langmuir-plus-Henry continuation that keeps the spreading pressure exact. IAST loadings are unchanged for every component with y ≥ 1e-4. (#281)

### Changed — IAST refuses a Freundlich exponent below 0.2
- The deck checks reject a Freundlich exponent n < 0.2 (`freundlich` with v > 5, `freundlich_c` with n < 0.2) under the IAST mixing rule. Its continuation would need a Henry slope too steep to integrate. Use a Sips isotherm or the mixing rule `none`.
