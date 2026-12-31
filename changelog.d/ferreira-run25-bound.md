### Fixed — Ferreira 2015 run 25 fails on some Windows CI runs
- The bound of the O₂ purity of run 25 against the author's model
  (`Ferreira2015Vpsa.LabUnit/Run25`) is now 0.05 points (it was 0.04). Round-off
  alone moves this error between 0.034 and 0.044 points on Linux, macOS and Windows, because
  the Anderson acceleration amplifies it and the run stops at a different cycle.
  The random failures came from the address-dependent sum of #584. The paper
  README has the measured spread. No result changes.
