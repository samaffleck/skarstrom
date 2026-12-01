### Added — liquid valves, pumps and breakthrough KPIs
- A valve law, `endpoint[ID].valve.law` (`linear`, the default, or `liquid_isa`). The `liquid_isa` law is the ISA (IEC 60534) flow of an incompressible liquid, Q = N Cv f(dp) / sqrt(SG p_u), with the specific gravity from the liquid EOS at the upstream state and the square root smoothed over 10 Pa (with a check valve, no reverse flow and a continuous slope at zero). Build op `set_valve_law`, kinds `build_kinds()["valve_law"]`.
- A liquid pump, pump kind `liquid_pump` (`PumpType::LIQUID_PUMP`): the power W = Q dp / eta with Q from the liquid EOS at the suction state and the pressure rise smoothed to zero, so there is no power without a rise. It logs the power of a set-flow stream or a pressure end; it does not heat the liquid.
- Breakthrough KPIs of a liquid deck: `bed_volumes_treated` (with `trapezoid_bed_volumes_treated`), `bv10`, `bv50` and `carbon_use_rate`, and the KPI setting `kpi.breakthrough_fraction` (default 0.1). They are NaN on a gas deck.

### Changed — liquid deck checks
- A liquid deck accepts a valve on the `liquid_isa` law and a liquid pump on a set-flow stream or a pressure end. It refuses the `linear` valve law, the compressor and the vacuum pump; a gas deck refuses `liquid_isa` and the liquid pump. A stream driven by a pump power stays refused on a liquid deck.
- The Valve class is at cereal version 3 (older decks load the `linear` law) and the KPI configuration at version 5 (older decks load the default breakthrough fraction).
