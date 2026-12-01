### Added — liquid fluid phase
- `fluid.phase` (`gas`, the default, or `liquid`). A liquid deck uses a weakly compressible liquid equation of state, v = v0 [1 + aP (T - T0) - bT (P - P0)], in the balances, the boundary conditions and the initial state, in place of the ideal-gas law. Its constants are fluid parameters (`fluid.liquid_reference_temperature`, `fluid.liquid_reference_pressure`, `fluid.liquid_molar_volume`, `fluid.liquid_expansivity`, `fluid.liquid_compressibility`); 0 takes them from the liquid data of the solvent, the first component.
- On a liquid deck the heat capacity, viscosity and thermal conductivity are the solvent's liquid values, and the diffusivity is Wilke–Chang (`fluid.liquid_association_factor`, `fluid.solute_molar_volume[<component>]`).
- On a liquid deck the `henry`, `sips`, `sips_2`, `toth`, `toth_2` and `redlich_peterson` isotherms read the concentration x_i C in place of the partial pressure, so their affinity is per concentration. The deck checks refuse the kinds that read a partial pressure or a vapour state, IAST, isotherm heats, `isosteric_rt`, Knudsen and isotherm capacity factors in the mass transfer, reactions, valves, pumps and compressors, and condensation. The solver log warns when a liquid deck uses a gas heat-transfer correlation.

### Changed — equation of state
- The Fluid class is at cereal version 7. Older decks load as a gas.
