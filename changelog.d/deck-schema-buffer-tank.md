### Fixed — deck schema: a buffer tank on a valve or pump inlet
- The deck file schema (`docs/schema/deck-v2.json`) allowed `buffer_tank` on a set-flow stream only, so it rejected decks that the engine writes and reads with a valve or pump inlet on a buffer tank. The decks themselves were correct.
