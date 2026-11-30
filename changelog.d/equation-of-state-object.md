### Changed — one equation-of-state object for the balances
- The ideal-gas law of the overall and component balances, the energy
  balance's pressure-work term and the concentration isotherms now comes from
  one equation-of-state object, `IdealGasEOS`
  (`core/include/adsim/equations/equation_of_state.h`): the concentration
  C(T, P), d ln C / dP, -d ln C / dT, the pressure-work coefficient and the
  face-to-cell concentration ratio of the fluxes. This prepares for a second
  EOS. No result changes: every expression keeps its order of operations, so
  the results are the same to the last bit. The docs list what a second EOS
  must give ("The EOS object and what a second EOS must give").
