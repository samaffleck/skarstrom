### Fixed — Ferreira 2015 run 25 fails on Windows
- The bound of the O₂ purity of run 25 against the author's model
  (`Ferreira2015Vpsa.LabUnit/Run25`) is now 0.05 points (it was 0.04). The
  converged error is 0.0404 points. Round-off alone moves the error between 0.035
  and 0.044 points, because the Anderson acceleration amplifies it and the run
  stops at a different cycle. The paper README has the measured spread. No result
  changes.
