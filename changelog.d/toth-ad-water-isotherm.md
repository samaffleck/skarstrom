### Added — water isotherm for desiccants and an activated alumina
- `toth_ad` is a new isotherm kind: the Toth isotherm with the multilayer factor of
  Aranovich and Donohue, for water on a desiccant with capillary condensation (Santos
  et al. 2026, doi:10.1021/acs.iecr.6c00750). Parameters: `q_m`, `T_0`, `b2_0`, `Q2`,
  `f0`, `alpha`, `b3_0`, `Q3`, `n`. It works with IAST, and `fit_isotherm` fits it.
- The library entry `activated_alumina_santos2026` (material `activated-alumina`):
  water and hydrogen on activated alumina beads, 20-40 C, from the same paper. Below
  approximately 1 % relative humidity the water loading is an extrapolation. The entry
  has no rate constants, and the paper gives no heat capacity.
