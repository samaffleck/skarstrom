### Added — advection scheme for steep reaction fronts
- New advection scheme `weno_scaled` (`AdvectionScheme::WENOScaled`,
  deck value 3): WENO whose ε is relative to the scale of the profile, so the
  weights stay near the dissipative linear weights where a profile is nearly
  flat. On a steep reaction front, WENO and van Leer leave undamped ripples on
  the products and can stall with "too much work" (#356). WENOScaled runs such a
  front in about 2 times the steps of Upwind (WENO: 66 times) and runs
  `Fernandez2015_RFR_Dry` on 32, 64 and 128 cells. It overshoots a moderate
  step front by about 5 % of the jump. The default stays WENO, and no existing
  deck changes. Select it with `settings.advection_scheme = "weno_scaled"`.
