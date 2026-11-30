### Added — liquid film and dispersion correlations
- Packed-bed film correlation `wilson_geankoplis` (Wilson and Geankoplis 1966) and axial dispersion kind `chung_wen` (Chung and Wen 1968), the standard liquid-phase correlations. Valid choices on any deck; no default changes.
- `WilkeChangDiffusivity` (Wilke and Chang 1955), a pure function for the diffusivity of a solute in a liquid. The solver does not call it yet.
