### Fixed — experimental data refused the reaction KPIs
- A dataset can now be bound to `conversion`, `selectivity`, `reaction_yield`, `space_time_yield` and `peak_temperature`, so measured conversion can be fitted with `calibrate`. Before, `sk.Observable("conversion", ...)` was accepted but the binding failed with "unknown KPI". The space-time yield takes the unit of the deck's basis (kg/(kg s) or kg/(m3 s)).
- The KPI names of the sensitivity outputs and of the experimental-data observables now come from one list (`KPIFields()`, `adsim/solver/kpi_history.h`), so they cannot differ again.
