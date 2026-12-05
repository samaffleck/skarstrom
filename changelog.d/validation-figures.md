### Added — Reproduced Figures docs page
- The docs have a new page, **Validation > Reproduced Figures**
  (`docs/validation-figures.md`). It plots simulated outlet compositions,
  thermocouple temperatures and outlet flows next to the digitised
  measurements and the papers' own model curves, with a parity plot of the
  published scalar values. It shows only papers whose validation is complete
  (a `showcase` record in `core/test/papers/papers.json`): Ward & Pini
  2022, Streb & Mazzotti 2021 (calibrated, labelled) and Estupiñan Perez et
  al. 2019.
- The paper tests record the plotted curves (`CaseReport::AddPanel` in
  `core/test/fixtures/validation_metrics.h`). `scripts/docs/gen_validation_page.py`
  merges them into `core/test/papers/validation_figures.json` and draws the
  plots, and CI checks that the page and the plots are up to date.
  `--merge` now replaces only the cases that have files in the directory
  (`--prune PAPER/CASE` removes a case no test writes any more).

### Fixed — Ward 2022 and Streb 2021 validation data were partly the papers' model lines
- The digitised "experimental" curves of Ward & Pini 2022 traced the
  paper's fitted-model lines (Fig. 2), and those of Streb & Mazzotti 2021
  followed the model lines wherever symbols and lines separate. Both are now
  digitised from the measured symbols, with re-runnable scripts in
  `core/data/ward_2022/` and `core/data/streb_2021/`; the Ward model lines
  are kept in `core/data/ward_2022/paper_model/`. The bundled Ward 2022 and
  Streb 2021 example decks embed the measurements.
- Against the measurements: Ward fronts 2.8-5.6 % late, thermocouple RMSE
  0.9-1.5 K (previously reported 0.02-0.4 %, 0.2-1.4 K against the model
  lines); Streb CO2 fronts within 3 %, CH4 fronts 3-17 % late,
  thermocouples 7-16 K. The decks are unchanged; both READMEs list the
  open items.

### Changed — Ward 2022 decks use the paper's values and model forms
- The `Ward2022_Q50ccm`, `_Q100ccm` and `_Q200ccm` decks no longer carry
  the 2026-11 calibration (it had been fitted to the paper's model lines).
  They use the paper's values (q_s,2 6.04 mol/kg, the factor 4 on Eq. 4,
  Table 6 h_in) and forms: the LDF coefficient of Eqs. 6-7 and the axial
  conductivity of Eqs. 8-10 with Table 1's constants, Blake-Kozeny, and
  -dU + RT at the local temperature (`isosteric_rt`). The ambient and
  wall-end temperature stays 293 K, labelled as an assumption. Against the
  measurements the front is 4.1-4.5 % late and the thermocouple RMSE
  0.9-1.4 K. `examples/ward_2022.py` builds the new decks.

### Changed — Streb 2021 decks re-calibrated on the measured A3 data
- The A3 calibration is re-fitted to the data re-digitised from the measured
  symbols. CO2 LDF coefficient 0.0592 → 0.0670 1/s, wall-to-thermofluid
  coefficient 49.7 → 44.2 W/(m² K), sampling-line volume 0.142 → 0.0431 L.
  The CH4 LDF coefficient is now the paper's 0.2 1/s (it was 0.137): A3
  cannot determine it.
- Each case's flow factor now comes from the time of its outlet CO2 front,
  not from the speed of its CO2 thermal front, which against the measured
  symbols gave fronts 2-9 % early. Flow factors 0.889-1.059 (A3 1.033).
- Against the measurements: CH4 fronts better in seven of nine cases (A2
  15 → 9 %, A3 11 → 5 %, A5 13 → 6.5 % late), CH4 NRMSE 0.15-0.62 →
  0.04-0.50, thermocouple RMSE unchanged on average (7.6-16.6 K). The CO2
  front times now match by construction. `streb_calibration.py` has the
  new `calibrate` stage and the outlet rule; `examples/streb_2021.py` builds
  the new decks.

### Changed — Perez 2019 decks: ambient and wall ends at 298 K
- The `Perez2019_*` decks hold the ambient and the column wall ends at
  298 K instead of 293 K, which had no recorded source; the paper does not
  print T_a, and the rig's thermocouples (Figs. 6b, 7b) start at 24.9 °C
  and settle near 26 °C. The thermocouple RMSE falls from 9.3 / 5.4 K to
  5.8 / 4.4 K (C1 / D1). Table 3 agreement improves for the LPP cycles
  (D1, E, F) and is slightly worse for the 4-step ones (A recovery 1.6 pp,
  C1 purity 0.8 pp against the experiment).
- The C1 and D1 tests compare the measured cycle profiles of Figs. 6 and 7:
  purity per cycle, the thermocouples, the pressure over one cycle, and the
  outlet flow and composition of each step (`core/data/perez_2019/`).

### Changed — Perez 2019 decks: N2-saturated start, measured adsorption pressure
- The `Perez2019_*` decks start from a bed saturated with pure N2, as the
  experiments did, instead of a feed-loaded bed. The CO2 purity of the first
  cycle is 48 % (C1) and 64 % (D1) against 34 % and 42 % measured (was near
  100 %); the cyclic steady state is the same, reached after 67 to 1015
  cycles (A to F) instead of 49 to 517.
- The adsorption-step pressure is the rig's measured plateau: 95.3 kPa for
  the 4-step decks (A, B, C1) and 98.6 kPa for the LPP decks (D1, E, F),
  instead of 100 kPa. C1's pressure RMSE falls from 4.1 to 2.5 kPa.

### Added — heat-of-adsorption convention `isosteric_rt_sensible`
- `fluid.heat_of_adsorption_convention = isosteric_rt_sensible`: the heat
  released per mole adsorbed is -dU + R T + (Cp_gas - Cp_ads) T, with
  Cp_gas the molar heat capacity of the local gas mixture and Cp_ads that of
  the adsorbed component. It is the term Ward & Pini (2022, Eq. A4) carry by
  writing the gas enthalpy as omega_g C_p,g T; in a light carrier gas such
  as helium it lowers the heat released at the front.
- The `Ward2022_*` decks use it. They now reproduce the paper's own model
  lines to 0.35-0.5 K at the thermocouple (was up to 3 K); against the
  measurements the front is 4.7-5.9 % late and the thermocouple RMSE
  0.65-1.0 K. They keep Table 1's printed D_m (0.605e-5 m2/s), which the
  paper's simulations used.
