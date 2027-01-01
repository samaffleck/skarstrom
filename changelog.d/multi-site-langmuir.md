### Added — multi-site Langmuir isotherm
- `multi_site_langmuir_p` and the competitive `extended_multi_site_langmuir_p` are new
  isotherm kinds (Nitta et al. 1984, doi:10.1252/jcej.17.45): one molecule occupies `a`
  sites. Parameters: `q_max`, `K0`, `dH`, `a`. With `a` = 1 they are the single-site and
  extended single-site Langmuir. Both work with IAST (pure limit); `fit_isotherm` fits
  the pure kind.
- A deck whose components on the competitive kind have different `a` `q_max` (not
  thermodynamically consistent) runs, with a warning.
