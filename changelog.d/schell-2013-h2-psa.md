### Added — constant gas thermal conductivity
- `fluid.thermal_conductivity_mode` (`polynomial`, `constant`) and `fluid.thermal_conductivity` [W/(m K)]: one mixture conductivity for every cell, as `fluid.viscosity_mode` does for the viscosity. A paper that prints one conductivity for its wall heat-transfer correlation can now be reproduced. The default is unchanged.

### Fixed — title of an example deck in deck file format version 2
- The example deck list (`skarstrom.examples`, the example deck manifest) read the title and description of version 1 files only.

### Added — validation against a measured H₂ PSA (Schell et al. 2013)
- CO₂/H₂ (50/50) on AP3-60 activated carbon at 10, 20 and 30 bar: purity and recovery, bed temperatures and equalisation pressures against the experiment and against the paper's own simulations (`core/test/papers/schell_2013/`).
- Example deck `Schell2013_20bar_40s`: a two-bed H₂ PSA with pressure equalisation (the first example deck in deck file format version 2).
