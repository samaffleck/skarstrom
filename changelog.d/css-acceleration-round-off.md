### Fixed — CSS acceleration took more cycles than none on Haghpanah 2013 (#466)
- Aitken and Anderson now fit their jump in the norm of the CSS state test:
  the mole fractions absolute and every loading scaled by the RMS total
  loading (at least 1e-8 mol/kg). Before, each field was scaled by its own
  RMS, so a component absent at the end of the cycle (N2 after the
  evacuation of a CO2 VSA cycle: round-off values of 1e-11 and 1e-14
  mol/kg) outweighed the bed's real change, and the jumps fitted the
  round-off instead of moving towards the CSS.
- Newton-Krylov's damping (Glover) no longer lets an entry that is already
  within the solve tolerance of zero limit the step; the projection clips
  it. Before, such round-off entries limited every Newton step to about
  1e-7 of its length, so the solves stalled and their scratch cycles were
  wasted.
- No acceleration method jumps after a cycle that passed the CSS method's
  single-cycle test: the stopping rule is then counting quiet cycles, and a
  jump only restarted the count.
- `Haghpanah2013_Fig5Benchmark`, CSS stop (0-based) with none / Aitken /
  Anderson / Newton-Krylov: before 86 / 87 / 249 / 165 (+692 scratch
  cycles), now 86 / 44 / 35 / 13 (+72), each at least as close to the CSS
  as the plain stop. The plain run (method none) is unchanged.
