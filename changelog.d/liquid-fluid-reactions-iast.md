### Added — liquid decks: reactions, IAST, capacity factors and Freundlich in concentration
- The isotherm kind `freundlich_c`, q = K_f c^n (with c = P y / (R T) on a gas and x C on a liquid), with IAST over it. `isofit::ConcentrationBasisPoints` turns concentration data into fitter points for the kinds a liquid accepts.
- On a liquid deck (`fluid.phase = liquid`): reactions on the concentration basis, with a Thiele effectiveness that leaves out the Knudsen term and a Kirchhoff heat of reaction on the solvent's liquid heat capacity; the IAST mixing rule on the concentration basis; and the slope and secant capacity factors of the mass-transfer resistances. The deck checks still refuse the partial-pressure rate basis, the dusty-gas effectiveness and Knudsen diffusion on a liquid.
- A solver-log warning for each step of a liquid deck that closes both bed ends and heats the bed. It gives the pressure rise, dP = (aP / bT) dT.

### Changed — KPIs of a liquid deck
- The column inventory, the stored energy and the boundary flows rebuilt from the logged state use the liquid equation of state on a liquid deck.
