### Changed — every KPI states its unit
- The KPI tables of the performance-metrics page have a Unit column, with a table of every KPI field and its unit, taken from the KPI manifest.
- The `KPIRecord` fields have docstrings that give the unit (for example `recovery` is `[mol/mol]`).
- A test checks the docs tables and the docstrings against the manifest, so a new KPI needs a unit.
