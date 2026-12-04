### Changed — Newton-Krylov CSS starts later and caps its scratch cycles (#471)
- The first Newton-Krylov solve now waits until the natural cycle-to-cycle
  change (the CSS state test's norm) has fallen to 0.05 or less, still after
  the fourth cycle at the earliest. Further from the CSS the Newton steps do
  not pay for their extra cycles.
- One solve now runs at most 40 scratch cycles (G(x0), the Krylov vectors
  and the line search together). Near the cap GMRES stops early and leaves
  one cycle for the step; the solve then ends with the outcome
  `cycle limit` and the run jumps to its best iterate. A capped solve counts
  as not converged, as before (Anderson cycles, then a tighter solve).
- Total cycles (logged + scratch), none / Newton-Krylov before / after:
  `Haghpanah2013_Fig5Benchmark` 96 / 97 / 40, `Nguyen2023_Exp_X`
  913 / 129 / 94; `Perez2019_A` (48 / 34) and `Perez2019_E` (164 / 47) are
  unchanged. Runs that do not use Newton-Krylov are unchanged.
