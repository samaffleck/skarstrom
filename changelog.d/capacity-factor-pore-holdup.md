### Changed — the capacity factor includes the gas in the macropores
- The `slope` and `secant` capacity factors of the film and macropore terms are
  now K = ε_p + ρ_p ∂q\*/∂c and K = ε_p + ρ_p q\*/c, from the balance of the
  particle at local equilibrium. Before, they were max(ρ_p ∂q\*/∂c, 1) and
  max(ρ_p q\*/c, 1); the limit of 1 had no physical basis. This includes the
  `macropore_capacity` preset. The modes `none` and `fixed` do not change.
- The results of the example decks change very little. CO₂ purity changes by at
  most 0.01 percentage points, recovery by at most 0.05 points and energy by at
  most 0.1 % (Haghpanah 2013, Perez 2019, Ward & Pini 2022). The outlet mole
  fractions of the Nguyen 2022 breakthrough decks change by at most 0.0003.
- The Nguyen 2023 and 2024 decks now use the secant capacity factor, as in Nguyen
  2023 (SI Table S2). They had K = 1, which was a transcription error.
- With the film term on and the macropore term off, these modes list
  `macropore_void_fraction` as a parameter, and the deck check needs it in (0, 1].
