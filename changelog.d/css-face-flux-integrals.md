### Fixed — the mass-balance CSS check no longer depends on the rows the result log keeps
- The flux through the two bed faces, which the Mass Balance (Total and
  Per-Component) CSS checks integrate, is now accumulated as the result log
  is written, at every logged point, with the same face reconstruction and
  trapezoid rule as before (`Log::face_flux`, `EquationLog::FaceMolesIn`,
  `EquationLog::FaceComponentMolesIn`). Before, it was rebuilt from the
  stored rows, so a step whose rows were thinned to the memory budget got a
  coarser balance. Results do not change: on 12 gas decks over 15 cycles the
  CSS errors, state changes and KPIs are identical to the last bit. The old
  row-based integrals remain as `TrapezoidTotalMolesIn` and
  `TrapezoidTotalComponentMolesIn` (`kpis.h`) for checks.
