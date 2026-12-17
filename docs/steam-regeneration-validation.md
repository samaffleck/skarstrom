# Steam regeneration

This page sums up the comparisons of the engine for steam regeneration of direct-air-capture (DAC) sorbents. The process is a steam purge or direct steam heating onto a bed. In these cases, water condenses on the solid as an immobile liquid hold-up ([Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up)). Read that section first for the model. The measured errors of each case are on the [validation page](validation.md).

!!! warning "Not validated against measured in-bed condensation"
    The condensation model is **not validated against measured in-bed condensation**. We know of no open dataset with measured in-bed condensate. The comparisons below are model to model (Ferru et al. 2026), or they have no in-bed condensation (Stampi-Bombelli et al. 2020). Use the hold-up to see where and when condensate can form. Do not use it to predict the quantity of condensate.

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $x_\text{loss}$ | Heat loss of the paper, as extra heat capacity of the solid. The deck multiplies the solid heat capacity by $1 + x_\text{loss}$ | - |
| RH | Relative humidity of the feed | - |
| $T_{D,\max}$ | Largest desorption temperature of the cycle | °C |

## What each source shows

| Source | Kind | Condensation | What it tests |
|---|---|---|---|
| Ferru et al. (2026), [`core/test/papers/ferru_2026`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers/ferru_2026) | model to model (the simulations of the paper) | yes: condensation on the solid surface in a 1-D monolith model (Sect. 4) | the condensation threshold, the persistent condensate film above it, the saturation temperature behind the steam front, and a full steam-heated cycle (water balance, peak temperature) |
| Stampi-Bombelli et al. (2020), [`core/test/papers/stampi_bombelli_2020`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers/stampi_bombelli_2020) | model to model | none: superheated steam onto a hot bed | a steam purge without condensation |
| Schellevis & Brilman (2024), doi:10.1039/d3re00460k | measured, pilot S-TVSA on Lewatit VP OC 1065 | none in the bed (the steam stays above its boiling point, and traps collect the condensate) | not compared yet: we could not read the full text of the paper for this work |

Ferru et al. (2026) is not Ferré et al. (2026). Ferré et al. (2026) is the biogas PVSA study in `core/test/papers/ferre_2026`.

## Ferru et al. (2026): direct steam heating and its condensation threshold

N. Ferru, N. Antunes Morgado, A. Bardow, M. Mazzotti, *Leveraging the phase change of water for energy efficient direct air capture*, Chem. Eng. J. 535 (2026) 175574, [doi:10.1016/j.cej.2026.175574](https://doi.org/10.1016/j.cej.2026.175574).

The paper heats an amine-alumina monolith with steam at 300 mbar. It cools the monolith by vacuum water desorption (the LH-TVSA cycle). A second model of the paper has condensation on the solid surface. This model shows a threshold in the heat loss. Below the threshold, all condensate is transient: the process regulates itself.

**Steam onto a cold monolith (Sect. 4.2.2).** The paper models the heat loss $x_\text{loss}$ as extra heat capacity of the solid. The deck multiplies the solid heat capacity by $1 + x_\text{loss}$.

| Quantity | Engine | Paper |
|---|---|---|
| x_loss 2.0: condensate film left across the depth | 5.8 % of the solid pore volume | about 6 % |
| x_loss 2.0: condensate peak near the inlet | 8.4 % | about 12 % |
| bed temperature behind the front | 57.80 °C | 57.8 °C (saturated steam at 180 mbar) |
| x_loss 2.0: CO₂ pulse | 163 mbar, 90.5 % of the gas | about 160 mbar, about 89 % |
| x_loss 0.5: condensate left at the end | none | none |
| x_loss 0.5: transient condensate pulse | none | about 4 % |

- **Above the threshold, the heat balance sets the film.** The condensation rate (`condensation.holdup.rate_multiplier` from 0.13 to 10) changes the film by less than 0.1 pp. The heat of adsorption of water, which the paper does not give, changes the film by approximately 2.6 pp per 10 kJ/mol.
- **The threshold** of the engine is between x_loss 0.5 and 1.0.
- **The transient pulse below the threshold** forms in the engine only when the water uptake is slower than the transport coefficients of the paper give. The paper condenses water on the outer surface of the wall in parallel with a pore-diffusion-limited uptake. The hold-up of the engine condenses only when the gas at the solid temperature is supersaturated.

**The full cycle (Sect. 2.3, Table 2).** The paper uses the CATSO CO₂ isotherm. The engine has this isotherm as the kind `toth_catso` (see [CO2 with the gas humidity](isotherms.md#co2-with-the-gas-humidity-toth-catso)). But the `ferru_2026` suite does not use it yet (issue #460). The suite uses the WADST form or the dry Toth site:

- With the WADST form of the engine, the CO₂ stays on the sorbent under steam (94 % low).
- With the dry Toth site alone, the CO₂ is 31 % low, the specific water loss agrees to 1.2 %, and $T_{D,\max}$ is 6 K low.
- At 50 % RH, the hold-up stays at zero, as the paper assumes.
- At 90 % RH, the engine leaves a small hold-up (48 mol per m³ of bed) at the end of desorption. The paper reports none.

The provenance table, the audit of the model forms and the attribution runs are in the [README](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ferru_2026/README.md) of the suite. The measured errors are on the [validation page](validation.md).

## Run health with condensation

The hold-up increases only while the gas is supersaturated at the solid temperature. Thus, for a component whose condensation the deck models, the [`SUPERSATURATION`](run-health.md#components-that-condense) check does not examine the peak in the gas or at the wall. It examines the gas at the end of each step instead, against a relative saturation of 1.05 (`kSupersaturationCondensing` in `run_health.h`). If the gas is still supersaturated at that time, the condensation rate does not keep up. The Ferru cases stay below 1.05.

[`LIQUID_HOLDUP`](run-health.md#liquid_holdup) fires in two conditions. The liquid fills more than 1 % of the void of the bed, or the hold-up is more than its limit `condensation.holdup.max_holdup`. The Ferru x_loss 2.0 case is above the threshold on purpose, and it gives the warning (1.2 % of the void).
