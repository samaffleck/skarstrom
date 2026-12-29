## What and why

<!-- What does this change, and why? Link the issue it fixes. -->

## Checklist

- [ ] Commits are signed off (`git commit -s`, see CONTRIBUTING.md)
- [ ] Tests added or updated; `ctest -LE "paper|slow"` (the fast tier) at least and `pytest python/tests` pass
- [ ] Physics changes are checked against a derived or published reference, not recorded output
- [ ] New parameters go to the parameter registry and the deck file format version 2 layout only (not to a cereal `serialize`, which reads version 1 decks); a change of the version 2 layout bumps `kDeckFormatVersion` with a migration; old decks still load
- [ ] Adsorbent/validation data: every value cited; generated pages regenerated (`scripts/docs/`), not hand-edited
- [ ] Regenerated example decks (`examples/decks/`) committed if the tests changed them
- [ ] Docs (`docs/`) updated; changelog entry added as `changelog.d/<topic>.md` (not an edit to `CHANGELOG.md`)
- [ ] `core/Results/` not committed
