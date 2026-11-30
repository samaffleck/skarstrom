# Steam regeneration

!!! note "New in 0.19"
    The paper suite `ferru_2026` and the example deck `Illustrative_Steam_DAC_TVSA`.

This page sums up what the engine has been compared with for steam
regeneration of direct-air-capture (DAC) sorbents: a steam purge or direct
steam heating onto a bed, with water condensing on the solid as an immobile
liquid hold-up ([Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up)).

!!! warning "Not validated against measured in-bed condensation"
    The condensation model is **not validated against measured in-bed
    condensation**. No open dataset with measured in-bed condensate is known.
    The comparisons below are model to model (Ferru et al. 2026) or without
    in-bed condensation (Stampi-Bombelli et al. 2020). Use the hold-up to see
    where and when condensate can form, not to predict its amount.

## What each source shows

| Source | Kind | Condensation | What it tests |
|---|---|---|---|
| Ferru et al. (2026), [`core/test/papers/ferru_2026`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers/ferru_2026) | model to model (the paper's own simulations) | yes: condensation on the solid surface in a 1-D monolith model (Sect. 4) | the condensation threshold, the persistent condensate film above it, the saturation temperature behind the steam front, and a full steam-heated cycle (water balance, peak temperature) |
| Stampi-Bombelli et al. (2020), [`core/test/papers/stampi_bombelli_2020`](https://github.com/samaffleck/skarstrom/tree/main/core/test/papers/stampi_bombelli_2020) | model to model | none: superheated steam onto a hot bed | a steam purge without condensation |
| Schellevis & Brilman (2024), doi:10.1039/d3re00460k | measured, pilot S-TVSA on Lewatit VP OC 1065 | none in the bed (the steam is kept above its boiling point; condensate is collected in traps) | not yet compared: the paper's full text could not be read for this work |

Ferru et al. (2026) is not Ferré et al. (2026), the biogas PVSA study in
`core/test/papers/ferre_2026`.

## Ferru et al. (2026): direct steam heating and its condensation threshold

N. Ferru, N. Antunes Morgado, A. Bardow, M. Mazzotti, *Leveraging the phase
change of water for energy efficient direct air capture*, Chem. Eng. J. 535
(2026) 175574, [doi:10.1016/j.cej.2026.175574](https://doi.org/10.1016/j.cej.2026.175574).
The paper heats an amine-alumina monolith with steam at 300 mbar and cools it
by vacuum water desorption (the LH-TVSA cycle). A second model, with
condensation on the solid surface, shows a threshold in the heat loss below
which any condensate is transient: the process self-regulates.

**Steam onto a cold monolith (Sect. 4.2.2).** The paper models the heat loss
x_loss as extra heat capacity of the solid. The deck multiplies the solid
heat capacity by 1 + x_loss.

| Quantity | Engine | Paper |
|---|---|---|
| x_loss 2.0: condensate film left across the depth | 5.8 % of the solid pore volume | about 6 % |
| x_loss 2.0: condensate peak near the inlet | 8.4 % | about 12 % |
| bed temperature behind the front | 57.80 °C | 57.8 °C (saturated steam at 180 mbar) |
| x_loss 2.0: CO₂ pulse | 163 mbar, 90.5 % of the gas | about 160 mbar, about 89 % |
| x_loss 0.5: condensate left at the end | none | none |
| x_loss 0.5: transient condensate pulse | none | about 4 % |

Above the threshold the film is set by the heat balance: the condensation
rate (`condensation.holdup.rate_multiplier` from 0.13 to 10) moves it by less
than 0.1 pp, and the water heat of adsorption, which the paper does not
print, moves it by about 2.6 pp per 10 kJ/mol. The engine's threshold lies
between x_loss 0.5 and 1.0. The transient pulse below the threshold forms in
the engine only when the water uptake is slower than the paper's transport
coefficients give. The paper condenses on the outer surface of the wall in
parallel with a pore-diffusion-limited uptake. The engine's hold-up condenses
only when the gas at the solid temperature is supersaturated.

**The full cycle (Sect. 2.3, Table 2).** The paper uses the CATSO CO₂
isotherm, which the engine does not have (issue #164). With the engine's
WADST form the CO₂ stays on the sorbent under steam (94 % low). With the dry
Toth site alone the CO₂ is 31 % low, the specific water loss agrees to
1.2 %, and the largest desorption temperature is 6 K low. The hold-up stays
at zero at 50 % RH, as the paper assumes. At 90 % RH the engine leaves a
small hold-up (48 mol per m³ of bed) at the end of desorption; the paper
reports none.

The provenance table, the model-form audit and the attribution runs are in
the suite's
[README](https://github.com/samaffleck/skarstrom/blob/main/core/test/papers/ferru_2026/README.md);
the measured errors are on the [validation page](validation.md).

## Run health with condensation

The hold-up grows only while the gas is supersaturated at the solid
temperature. The [`SUPERSATURATION`](run-health.md#supersaturation) check
fires above a relative saturation of 1, so a run that condenses raises it at
the condensation front. In the Ferru cases and in the example deck the
largest value is at the instant the steam meets the cold bed. On a column
whose wall is decoupled from the bed (an adiabatic paper column), the wall
measure fires too: the wall stays cold.

[`LIQUID_HOLDUP`](run-health.md) fires when the liquid fills more than 1 % of
the bed's void. The Ferru x_loss 2.0 case, above the threshold on purpose,
raises it (1.2 %).

## The example deck

`Illustrative_Steam_DAC_TVSA` is a steam-assisted temperature-vacuum swing
cycle on APDES-NFC. It is illustrative: the step times, pressures, steam and
jacket are round numbers, not values from a paper.

1. Adsorption, 4 h: humid air (20 °C, 50 % RH) in at the bottom.
2. Evacuation, 2 min, to 0.3 bar.
3. Steam purge, 20 min: steam at 0.3 bar and 80 °C (dew point 69 °C) onto
   the bed, which starts near 28 °C. The sorbent takes up water slowly, so at
   the steam front water condenses on the solid (up to 70 mol per m³ of bed,
   0.13 % of the void) and evaporates again as the hot steam behind the front
   reaches it. No hold-up is left at the end of the step.
4. Drying, 20 min, at 50 mbar.
5. Pressurisation, 2 min, with humid air.

A 75 °C jacket from evacuation to pressurisation keeps the wall above the
dew point of the steam, so the steam condenses on the bed only. The deck
raises `SUPERSATURATION` at the condensation front (2.3 in the first cell,
for a fraction of a second) and not `LIQUID_HOLDUP`. It reaches cyclic
steady state in 57 cycles, about a minute.

```bash
skarstrom examples run Illustrative_Steam_DAC_TVSA --cycles 3 --json -q > steam.json
```

```python
import skarstrom

sim = skarstrom.examples.Illustrative_Steam_DAC_TVSA.load()
result = sim.run(cycles=3)
cycle = sim.run_health().cycles[-1]
holdup = sim.profile("liquid_holdup", cycle=-1, step=2)   # the steam purge
print(result.status, [w.code for w in result.warnings])
print(f"largest hold-up {holdup.values.max():.1f} mol/m3, at the end of the step {holdup.values[-1].max():.2e}")
print(f"gas relative saturation {cycle.supersaturation_gas:.2f}, wall {cycle.supersaturation_wall:.2f}")
```
