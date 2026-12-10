### Added — End-of-cycle state CSS method
- New CSS method **End-of-cycle state** (`css.method` `end_of_cycle_state`, stored as 4). It stops when the end-of-cycle bed state changes by at most `css.state_tolerance` on `css.consecutive_cycles` cycles in a row, after `css.min_cycles`, with the rule that a rising state change does not count. It does not use the cycle mole balance.
- Every CSS record now has `balance_error`: the per-component cycle mole balance, recorded for every method as a diagnostic (`sim.css_history()`, the CLI `css` entries and `css.csv`). The state change is also recorded for every method.

### Changed — default CSS method and balance-only mass-balance methods
- End-of-cycle state is the default CSS method of a new deck (it was None).
- Mass Balance (Total) and Mass Balance (Per-Component) are balance-only: they stop on `css.mass_balance_tolerance` alone, with the consecutive and minimum cycles. Before, they also required the state test when `css.state_tolerance` was positive. A deck saved before this change with a mass-balance method and a positive state tolerance loads as End-of-cycle state, with the same tolerance, consecutive cycles and minimum cycles; it stops on the same cycle, because the state test decided. A mass-balance deck with state tolerance 0, and decks with None or Molar Profile, load unchanged. The bundled example decks are re-saved in the new form.

### Deprecated — Molar Profile and the mass-balance CSS methods
- `molar_profile`, `mass_balance_total` and `mass_balance_component` are deprecated. A run with one of them logs one warning at its start. The balance alone stops far too early: on the Yancy-Caballero 2020 C1 cycle it stopped at cycle 7 with the CO₂ recovery 1.5 points from its CSS value, because the balance crosses zero while the bed's inventory changes direction. Molar Profile sees only the total gas concentration: on `Perez2019_A` it stops with 20 times the recovery error of the state test.
