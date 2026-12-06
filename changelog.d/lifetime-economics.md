### Added — sorbent degradation: lifetime cost
- A lifetime run now costs the plant year by year from its own schedule: the falling production, the electrical energy of each year and the sorbent fills bought at each replacement event (only the adsorbents the run replaces; the others keep the static charge `fill cost / cost.adsorbent_replacement_years`). The annualised CAPEX, maintenance, overhead and labour are as in the static estimator.
- New lifetime KPIs `cost_per_kg_life` (discounted levelised cost, `sum C_y d_y / sum m_y d_y` with `d_y = (1 + cost.discount_rate)^-y`) and `cost_per_kg_life_undiscounted` (total cost / total product), per tracked component as `"<component>.<name>"`; NaN without product. With no degradation both equal the static LCOC.
- New yearly columns `cost`, `cost_per_kg_cumulative` and `cost_per_kg_cumulative_undiscounted` (the cumulative-average cost against time) in `LifetimeYearly`, `life.yearly`, the results file and `skarstrom lifetime --json`; the CLI prints the two KPIs.
- `KPIType::COST_PER_KG_LIFE` and `COST_PER_KG_LIFE_UNDISCOUNTED` are appended to the KPI list (an optimiser objective on them is refused: they need a lifetime run), and the KPI manifest lists them with the new flag `lifetime: true` (not KPIRecord fields, not in `kpis.csv`). Their unit is `1/kg` in the deck's currency, in the new unit-manifest category `specific_cost` (cost per mass).
- C++: `CostEstimator::CalculateLifetimeCostBasis`, `CalculateTotalCapex`, `CalculateFixedAnnualOpex`, the now public `CalculateCRF`, `CalculateAdsorbentFillCost(bed, dir, &ids)` for some adsorbents only, and `adsim::ComputeLifetimeCost`.

### Fixed — cost estimator with a zero discount rate
- The capital recovery factor is `1 / cost.plant_life_years` when `cost.discount_rate` is 0 (it was 0/0, so the LCOC was NaN).

### Fixed — lifetime runs: interval replacements at the horizon and year boundaries
- With the interval rule a life is a whole number of cycles, so the copied lives drifted from the nominal replacement times. A replacement within one cycle of the horizon is no longer counted, a replacement within one cycle before a year boundary is in the new year of `yearly.replacements` (and its fill is charged there), and the last life ends at the horizon (#490).
