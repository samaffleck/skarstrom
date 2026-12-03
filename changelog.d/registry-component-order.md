### Fixed
- The parameter registry (`sim.parameters()`, `skarstrom params`) and `deck_view()` list component-keyed values (mole fractions, heats of adsorption, rate models, isotherm parameters) in the fluid's component order. The order used to follow the hash order of the maps behind them, so it could change after a reload or between platforms.
