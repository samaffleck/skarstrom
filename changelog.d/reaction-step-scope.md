### Added — per-step scope of reactions
- A reaction can run in some steps of the cycle only. `StepScope::All` (the default) keeps it active in every step; `StepScope::Listed` activates it in the steps whose IDs are in `Reaction::steps_`. Outside its scope a reaction has rate 0 for every rate kind, so it adds no generation, heat or loading source there; the logged rate is 0. A cycle can now switch rate expressions by step, for example CO2 uptake in adsorption only and a hydrogen-assisted release in the hydrogenation step only.
- Edit cascades `SetReactionStepScope` and `SetReactionStepActive`. `RemoveStep` drops the step's ID from every scope, `DuplicateStep` adds the copy wherever the original is listed, and `MoveStep` or a rename change nothing because scopes hold step IDs.
- A new deck warning for a reaction that is listed in no step. The deck view gives each reaction `step_scope` (`"all"` or `"listed"`) and `steps` (step IDs).
- Python: `reaction.set_steps(["Adsorption", ...])` (names, IDs or step objects; `None` for every step), `reaction.steps`, `sim.edit.set_reaction_step_scope` and `set_reaction_step_active`; `to_script` and `describe()` include the scope.

### Changed — deck format
- `Reaction` archive version 2 adds `Step_Scope` and `Steps`. Older decks load with every step. An older engine drops the scope and runs the reaction in every step.
