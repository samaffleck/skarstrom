### Fixed — van Leer: Newton failures on fast reaction fronts
- The van Leer limiter is now smooth for differences below 10⁻⁶, a hundred
  times the absolute tolerance of a mole fraction (the ratio's δ is 10⁻¹²,
  was 10⁻²⁴). Before, trace components (a 1 ppm product, the reactant slip
  behind a fast reaction front) toggled the limiter's kink between Newton
  iterations: a reverse-flow catalytic combustor (`Fernandez2015_RFR_Dry`
  under van Leer) took 730 Newton convergence failures in 6 cycles, and now
  takes 6 (Upwind: 3). No bundled deck uses van Leer, so no example result
  changes. This does not cure the stall of #348: on a steep reaction front
  WENO and van Leer still take 20 to 60 times the steps of Upwind, from
  ripples on the product behind the front (#356).
