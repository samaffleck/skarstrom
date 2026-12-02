### Fixed — the `internal_energy` heat-of-adsorption convention released too little heat
- `fluid.heat_of_adsorption_convention = "internal_energy"` now releases $\Delta H + (C_{p} - C_{pa})\,T$ per mole adsorbed, with $C_p$ the component's fluid-phase molar heat capacity. It released $\Delta H - C_{pa}\,T$. Haghpanah et al. (2013, Eq. A.8) write a $-C_{pa} T \sum \partial q/\partial t$ term, but their gas balance carries the matching $+C_{p,g} T \sum \partial q/\partial t$ through $\partial P/\partial t$. The engine's gas balance is in temperature form, so the old source counted the adsorbed-phase term without its partner: about 9 kJ/mol too little heat at 300 K. With $C_{pa} = C_p$, the choice of every shipped deck that uses the convention, it now gives the same result as `isosteric`.
- Effect: with $\Delta H = 0$ and $C_{pa} = C_p$, an adiabatic breakthrough no longer cools the bed (it cooled it by about 90 K). The Haghpanah 2013 Sect. 5 breakthrough front moves from 606 s to 533 s (paper: about 520 s; SwingPy 1.0.0: 533.5 s). The decks `Haghpanah2013_*`, `WardPini2022_*`, `Ward2024` and `Ferre2026_NaYF` change, and so do their paper validations:
  - Haghpanah 2013 and Ward & Pini 2022: CO₂ recovery falls by 0.6–2.2 pp and productivity by 1.1–2.7 %; purity rises by 0.3–0.7 pp.
  - Ward & Pini 2024: purity and recovery come closer to the paper.
  - Ferré 2026: CH₄ recovery comes 3–4 pp closer to the paper; CO₂ recovery moves 1.6–6.3 pp further away.
  - The regression bounds are reset to the new measured errors. Each paper README has a before/after table.
  - The `Haghpanah2013_*` cycle cap is now 600 (Sect. 6.1 reaches CSS at about cycle 520).
- New verification tests `InternalEnergyConvention.*`.
