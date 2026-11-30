### Added — reactions on the adsorbed phase
- A reaction can consume and produce the adsorbed phase of its own solid: a species key `"<Component>*"` (for example `"CarbonDioxide*"`) in the stoichiometry is a source `R` in the solid's loading balance, `dq/dt = J + R`. The gas source of a component is now its net generation over both phases, so the reaction KPIs, the reaction generation and the mass-balance CSS tests count what the reactions put on the solid.
- A pair with an inert isotherm that a reaction names is a reaction-only loading: an unknown with no transfer flux. With another isotherm the transfer flux and the reaction add.
- The rate kinds read the coverage `theta = q / q_ref` as the activity of an adsorbed species. The `expression` kind binds `q_<C>`, `theta_<C>` and `theta_free` for the solid's adsorbed species.
- Reference capacities `adsorbent[ID].reference_capacity[C]` (mol/kg, tunable), seeded when the first reaction of the solid names the species and removed with the last one.
- The heat of adsorption multiplies the transfer flux only, so a reaction on the adsorbed phase is not charged it twice. Under `kirchhoff` an adsorbed species takes the adsorbed-phase heat capacity.
- A reaction with an adsorbed species takes a constant effectiveness only. New deck checks (adsorbed species of an absent component, Thiele, non-positive reference capacity, an expression naming an absent adsorbed species) and a warning for parallel adsorption paths.
- `SetStoichiometricCoefficient(..., Phase)`; the deck view writes each entry's `phase`. The run logs `"<C> Reaction Loading Source (<solid>)"`.
- Python: `"<C>*"` keys in `add_reaction` and `set_stoichiometry`, `sim.edit.set_stoichiometric_coefficient(..., phase="adsorbed")`, `adsorbent.reference_capacity[...]`, `sim.coverage(adsorbent, component)`; `to_script` and `describe()` include them.

### Changed — deck format
- `ReactionSource` archive version 2 stores the reference capacities; a stoichiometry entry may have `Phase` 1 (adsorbed). Older decks load unchanged. An older engine refuses a deck with an adsorbed entry.
