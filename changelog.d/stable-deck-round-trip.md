### Fixed
- A deck loaded twice in one process now saves the same connection `Pair_ID`s. The load used to give each connection a new id from a process-wide counter; it now keeps the stored id (and new connections never reuse a kept id). A load followed by a save is now byte-stable apart from `System_Information.Version`, the save counter (`deck_io.h` documents this).
- The average mole fractions of the stored cycle-endpoint summaries are saved in key order, as the other maps are. Their order used to change from one save to the next.
