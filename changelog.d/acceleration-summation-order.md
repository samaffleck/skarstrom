### Fixed — repeated runs of a deck with CSS acceleration can differ
- The CSS acceleration (Aitken, Anderson, Newton-Krylov) added the loadings of
  the components in the order of their memory addresses. With three or more
  loadings, two runs of the same binary could thus differ in the last printed
  digits. The loadings are now added in a fixed order, and repeated runs are
  bit-identical. Decks without CSS acceleration, or with fewer than three
  loadings, are not affected (#584).
