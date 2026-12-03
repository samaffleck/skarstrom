### Fixed — registry defaults outside their own bounds
- The default of the `sips_2` isotherm parameter `B1` is now `3.6e-9` 1/Pa. The old value `3.6e-4` was a 1/bar number in a 1/Pa field, outside the bounds `1e-13`..`1e-5`.
- The constant axial dispersion, constant axial heat dispersion and constant internal and external heat transfer coefficients keep the default 0 (no dispersion, adiabatic wall). Their lower bound is now 0, so a new kind starts inside its bounds.
- A test checks that every kind parameter default lies within its own bounds.
