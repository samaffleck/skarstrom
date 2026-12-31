### Added — library entry for the carbon molecular sieve MSC CT-350
- The library entry `cms_ct350_marcinek2021`: Shirasagi MSC CT-350 (O2 and N2,
  20-60 C, 0-20 bar) from Marcinek et al. (2021), Adsorption 27, 1149. It has
  the temperature-dependent Sips fits (`sips_2`) with IAST, the 135 tabulated
  isotherm points, isosteric heats derived from those points, and the printed
  heat capacity, conductivity, voidage and particle size. The fit is good only
  above approximately 0.9 bar of a pure gas. The entry has no rate constants.

### Changed — the recommended carbon molecular sieve library entry
- `cms_ct350_marcinek2021` is now the recommended entry of the material
  `carbon-molecular-sieve`. Thus `sim.add_library_adsorbent("carbon-molecular-sieve")`
  adds MSC CT-350 (O2 and N2), not CMS-3KT. For CMS-3KT (CH4, O2 and N2 at
  308 K), use the key `cms_3kt_zhang2021`. The label of that entry is now
  "Carbon molecular sieve (CMS-3KT, CH4/O2/N2 at 308 K)".
