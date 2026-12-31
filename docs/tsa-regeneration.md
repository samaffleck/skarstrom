# Tutorial: TSA regeneration (illustrative)

This tutorial runs a four-step temperature swing adsorption (TSA) cycle with a heating medium, then reads its KPIs, temperatures and product quality. Sections 6 and 7 add a humid feed. Read [Cycles](cycles.md), [Boundary Conditions](boundary-conditions.md) and the [heating medium](wall-energy-balance.md#heating-medium-jacket) first.

!!! warning "Illustrative deck, not a validated reproduction"
    The engine has no bundled temperature swing experiment yet. Thus this tutorial uses a deck that we made for the documentation. The adsorbent is a cited [library entry](adsorbent-library.md#zeolite-13x-perez2019), and the column is the column of the Perez (2019) experiments. But we selected round numbers for the operating conditions (feed velocity, step times, medium temperatures and heat transfer coefficients). The heating step also takes the isotherm above its fit range of 298–348 K. Use the deck to learn the workflow. Do not use it as design data.

**Goal.** Capture CO₂ from a flue gas of 15 % CO₂ and 85 % N₂ with a four-step, indirectly heated TSA cycle:

1. Adsorb at low temperature.
2. Heat the bed to release CO₂.
3. Cool the bed.
4. Pressurise the bed again.

A **heating medium** on each step heats and cools the column: steam or hot oil at 150 °C, then cooling water at 25 °C. The medium flows through a jacket on the wall and through an internal heat exchanger in the packing. You run the deck to cyclic steady state. You then read the purity, the recovery, and the thermal energy and the cooling duty for each kilogram of CO₂. You also see why a jacket at 100 °C alone does not work on this column.

**Numbers on this page.** The values come from a run of a development build after release 0.21.0, on Linux x86-64. A different platform can give small differences in the last digits and in the CSS cycle.

---

## 1. Load the deck

```python
import skarstrom

sim = skarstrom.examples.Illustrative_TSA_13X.load()
print(sim.steps.names)  # ['Adsorption', 'Heating', 'Cooling', 'Pressurisation']
```

The test `IllustrativeTSA13X` in `core/test/integration/test_tsa_example.cpp` makes the deck. The test builds the deck in code, saves it again to `examples/decks/` and makes sure that it still runs. It is the clearest example of a heating medium in C++. The script `examples/tsa_illustrative.py` builds the same deck in Python, runs it and plots the bed temperatures.

## 2. Walk through the setup

**Fluid.** *CarbonDioxide* and *Nitrogen*.

**Adsorbents.** One material, *Zeolite 13X (Perez 2019)*. The deck adds it unchanged from the curated library with `AddLibraryAdsorbent` in C++. `skarstrom.adsorbent_path("zeolite_13x_perez2019")` gives the file. The entry has these models:

- The competitive dual-site Langmuir isotherm (concentration form) from Table 2 of Estupiñan Perez et al. (2019).
- A macropore-controlled linear driving force with tortuosity 3.
- Heats of adsorption of 30.85 kJ/mol (CO₂) and 15.93 kJ/mol (N₂).

The library entry gives the fit range of the isotherm as 298–348 K and 0–1 bar.

**Column.**

- *Geometry.* A cylinder of 0.032 m diameter. Ambient temperature 298 K. One layer, *13X*:
    - Length 0.30 m, 30 cells. With the default advection scheme (`weno_scaled`), the recovery is grid-converged at approximately 20 cells.
    - Bed void fraction 0.41, particle diameter 1.5 mm.
    - Momentum model *Ergun* (`layer[1].momentum_model` = `ergun`), the default for a new layer. The Perez2019 decks use *Darcy (Kozeny–Carman)*. See [What to try next](#5-what-to-try-next).
- *Energy balance.* Non-isothermal, local thermal equilibrium, adsorbed-phase heat capacity 30.7 J mol⁻¹ K⁻¹. The layer has the same values as the Perez2019 decks:
    - Constant internal (bed-to-wall) heat transfer coefficient 8.6 W m⁻² K⁻¹.
    - Constant external (wall-to-ambient) heat transfer coefficient 10 W m⁻² K⁻¹.
    - Axial thermal conductivity 0.0903 W m⁻¹ K⁻¹.
- *Wall.* Material *SS316L*, 3.1 mm thick. The density, heat capacity and conductivity come from the [wall material library](wall-energy-balance.md#wall-materials). This is approximately 0.8 kg of steel, with a heat capacity of approximately 400 J/K. That is more than the 0.16 kg of zeolite in the column.

**Cycle.** Four steps, 2430 s for each cycle:

| Step | Time | Bottom (feed end) | Top | Heating medium |
|------|------|-------------------|-----|----------------|
| Adsorption | 600 s | **Flow** inlet *Flue gas*: 0.05 m/s superficial, 15 % CO₂, 298 K | **Pressure** outlet, 1 bar | none (ambient) |
| Heating | 900 s | **Pressure** outlet, 1 bar: CO₂ product | **Closed** | 150 °C |
| Cooling | 900 s | **Closed** | **Closed** | 25 °C |
| Pressurisation | 30 s | **Pressure** inlet, linear ramp to 1 bar, feed gas at 298 K | **Closed** | none (ambient) |

The *Heating* and *Cooling* steps each have a [heating medium](wall-energy-balance.md#heating-medium-jacket). The medium is a fluid at a set temperature. It reaches the column in two ways:

- **Jacket** on the outer face of the wall, with $h_m$ = 500 W m⁻² K⁻¹. This is a usual value for condensing steam or a pumped liquid in a jacket. While the step runs, the jacket replaces the ambient exchange. The heat must still go through the wall and then through the bed-to-wall coefficient of 8.6 W m⁻² K⁻¹. That coefficient limits the heat flow.
- **Internal heat exchanger**: tubes in the packing, with $a_x$ = 50 m² of surface for each m³ of bed and $h_x$ = 40 W m⁻² K⁻¹.
    - 50 m²/m³ is approximately one 10 mm tube for each 8 cm² of cross-section.
    - 40 W m⁻² K⁻¹ is in the usual range of 20–100 W m⁻² K⁻¹ for a gas-filled packed bed on an immersed surface.
    - Together, $a_x h_x$ = 2000 W m⁻³ K⁻¹ heats the bed with a time constant of approximately five minutes.
    - The model includes the heat transfer of the tubes, but not the volume that they take.

In Python, these values are the `medium` fields of the step: `sim.steps["Heating"].medium.temperature`, `.heat_transfer_coefficient`, `.exchanger_area_per_volume` and `.exchanger_heat_transfer_coefficient`. Their parameter paths are `step[Heating].medium.*` (by ID, `step[2].medium.*`).

A medium is not a fixed duty. Its heat flow is proportional to the difference between the medium temperature and the column temperature. Thus the bed approaches 150 °C and never goes above it. An [energy source](energy-balance.md#energy-source-heating-cooling) is different: it adds a fixed power for the full step, independent of the bed temperature.

The Heating step vents the bed counter-currently, through the feed end. Thus the CO₂ comes out where its concentration is highest, and the top of the bed stays clean for the next adsorption step. The Cooling step has both ends closed. The pressure falls as the gas cools and the CO₂ adsorbs again. The Pressurisation step then fills the bed with feed.

**Cyclic steady state.** *End-of-cycle state* (`css.method` = 4), state tolerance 2×10⁻⁵ on 3 cycles in sequence, minimum 5 cycles, maximum 60 cycles (`cycle.number_of_cycles`).

**KPI configuration.** The deck tracks CO₂.

- **Feed**: the *Flue gas* stream of Adsorption and the pressure inlet of Pressurisation.
- **Product**: the pressure outlet of Heating.

## 3. Run

```python
result = sim.run()
print(result.status, result.css_cycle + 1, f"{result.wall_time_s:.1f} s")
# reached_css 24 5.8 s
```

The run reaches CSS at cycle 24, with no step retries, in approximately 6 s.

## 4. Interpret the results

**KPIs.** At cycle 23 (the twenty-fourth cycle, counted from 0):

```python
k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
```

| KPI | Value |
|---|---|
| CO₂ purity | 86.19 % |
| CO₂ recovery | 95.45 % |
| Production rate | 6.02 × 10⁻⁵ mol/s |
| Productivity (mass) | 1.63 × 10⁻⁵ kg CO₂ per kg adsorbent per second |
| Electrical energy | 0 |
| Thermal energy | 10.94 MJ per kg CO₂ |
| Cooling duty | 10.80 MJ per kg CO₂ |

```python
print(k.electrical_energy, k.thermal_energy, k.cooling_duty)    # J/kg
print(k.step_thermal_energy, k.step_cooling_duty)                # each step's share
```

The **electrical energy** counts the work of compressors and vacuum pumps. Thus it is zero here.

The **thermal energy** is the heat that the medium put into the column: the logged [medium duty](wall-energy-balance.md#medium-duty). Over the Heating step, this is 70.3 kJ for each cycle. The CO₂ product is 6.02 × 10⁻⁵ mol/s × 2430 s = 0.146 mol (6.43 g). This gives **10.94 MJ per kg of CO₂** (10.94 GJ/t, see [energy units](performance-metrics.md#energy-the-three-figures-and-their-units)).

The **cooling duty** is the heat that the cooling water took out during Cooling: 69.4 kJ for each cycle, or 10.80 MJ/kg. The KPIs report it separately. They do not subtract it from the thermal energy. In a real plant, the cooling duty is an additional cost. `step_thermal_energy` puts all the heat on *Heating*, and `step_cooling_duty` puts all the cooling on *Cooling*.

Of the 70.3 kJ, only 13.9 kJ goes in through the internal exchanger. The other 56.4 kJ goes in through the jacket. Most of the jacket heat goes into the steel wall, from approximately 300 K to 423 K (400 J/K × 123 K ≈ 49 kJ). The cooling water then removes this heat in the next step. On a small laboratory column, the temperature cycle of the wall costs more energy than the bed itself. In C++, the split is on the log of each step (`StepHeatDuty::exchanger_heat_in`, see [medium duty](wall-energy-balance.md#medium-duty)).

**Why 150 °C, and why the exchanger.** We first tried the medium at 100 °C. With 13X at 1 bar, the bed must get well above 373 K to release its CO₂. Through a jacket, the bed cannot go above the medium temperature, and the bed-to-wall coefficient of 8.6 W m⁻² K⁻¹ slows its approach. This table gives the same cycle with other media. Each row has 25 °C cooling water and the Ergun model, and gives the last cycle. In the jacket-only rows, the exchanger is off in both Heating and Cooling.

| Heating medium | Purity | Recovery | Thermal energy | Hottest bed temperature |
|---|---|---|---|---|
| 100 °C, jacket only ($h_m$ = 500) | 52 % | 13 % | 44 MJ/kg | 354 K |
| 100 °C, jacket + exchanger | 76 % | 44 % | 14.7 MJ/kg | 370 K |
| 150 °C, jacket only | 79 % | 51 % | 18.8 MJ/kg | 388 K |
| **150 °C, jacket + exchanger (deck)** | **86 %** | **95 %** | **10.9 MJ/kg** | **421 K** |

A jacket at 100 °C alone mostly heats and cools the wall. The bed reaches only 354 K. It recovers little CO₂ and costs 44 MJ for each kilogram. A larger $h_m$ does not help, because the bed-to-wall coefficient limits the heat flow, not the jacket. The internal exchanger heats the bed directly. The hotter medium lets the bed reach 421 K, where 13X releases most of its CO₂.

**Temperatures.** The axial temperature profile at the end of each step of the last cycle:

```python
for i, name in enumerate(sim.steps.names):
    T = sim.profile("temperature", cycle=-1, step=i)
    print(f"{name:15s} {T.values[-1].min():6.1f} - {T.values[-1].max():6.1f} K")
```

- At the end of **Adsorption**, the bed is at 299 K at the feed end and up to 327 K near the top. The heat of adsorption moves ahead of the CO₂ front.
- At the end of **Heating**, the bed is at 413–421 K, just below the 423 K of the medium. The wall is at 423 K.
- At the end of **Cooling**, the bed is at 300 K, near the 298 K of the cooling water.

`sim.series("temperature", z=0.15)` gives the temperature at one position over the last cycle. To see the bed settle into the same loop in each cycle, increase `settings.max_cycles_to_keep` (default 1) before the run. Then read `cycle=0`, `1`, …

**Product quality.** The CO₂ mole fraction that leaves the bottom during *Heating* (step index 1):

```python
y = sim.stream_series(1, "Heating Pressure Boundary Bottom", "mole_fraction", "CarbonDioxide")
F = sim.stream_series(1, "Heating Pressure Boundary Bottom", "molar_flow_rate")
```

- The first gas out of the bed is the feed gas in the voids, with 15 % CO₂.
- The CO₂ fraction of the outlet then increases as the bed heats:
    - 76 % after 150 s and 96 % after 300 s.
    - 98 % after 450 s and 98.5 % after 600 s.
    - 99 % at the end of the step.
- The overall purity is 86 %, although most of the CO₂ leaves at more than 95 %. The cause is the diluted gas from the start of the step.
- The molar flow on the same stream increases as desorption becomes faster, to a maximum near 300 s. It then decreases to approximately a quarter of the maximum at the end of the step.

## 5. What to try next

- **Change the medium.** The temperature and the coefficients of the medium are registry parameters: `sim.steps["Heating"].medium.temperature = u.Quantity(120, "degC")` in Python, or `--set "step[Heating].medium.temperature=393.15"` on the command line. The thermal energy KPI changes with them.
    - To get the jacket-only rows of the table above, set `exchanger_area_per_volume` to 0 on both media: `step[Heating].medium.exchanger_area_per_volume` and `step[Cooling].medium.exchanger_area_per_volume`.
    - To use the exchanger alone, set the jacket coefficient `step[Heating].medium.heat_transfer_coefficient` to 0. The temperature of the wall then no longer changes by 125 K in each cycle.
- **Use an electric heater.** Disable the media (`step[Heating].medium.enabled` and `step[Cooling].medium.enabled` = `false`). Then give each step an [energy source](energy-balance.md#energy-source-heating-cooling) on the *13X* layer: `sim.steps["Heating"].add_energy_source("13X", power=30)`, and a negative power on *Cooling*. A source puts in a fixed power, independent of the bed temperature. Thus the bed continues to heat for the full step. With +30 W and −12 W, the run gives 84 % purity, 67 % recovery and 6.1 MJ/kg. A fixed duty puts its heat directly into the bed. Under LTE (this deck), it heats the bed. Under LTNE, it heats the gas (see [Energy Balance](energy-balance.md#local-thermal-non-equilibrium-ltne)). It does not change the temperature of the wall. Thus it costs less heat for each kilogram, but it has no upper temperature limit.
- **Discard the diluted start of the heating step.** Divide *Heating* into two steps, for example 150 s and 750 s, each with the 150 °C medium. In the KPI configuration, give the product role only to the outlet of the second step, so that the first step vents its gas. The purity then increases and the recovery decreases. To divide a step, edit the deck (see the C++ test that builds this deck, or `sim.edit`). To estimate the effect from Python without an edit, integrate the Heating outlet flows from 150 s in the stream logs.
- **Heat with a hot purge.** Disable the Heating medium. Give the step a top **Flow** inlet of N₂ with a linear inlet temperature profile from 298 K to 423 K (see [inlet temperature profiles](boundary-conditions.md#inlet-temperature-profile)). The purge removes the CO₂ faster, but it dilutes the product.
- **Add a vacuum.** Decrease the outlet pressure of Heating (`step[Heating].bottom.pressure`) for a temperature–vacuum swing. Give that boundary a vacuum pump with a power calculation, so that the electrical energy KPI includes the pump work.
- **Use a direct air capture sorbent.** The library entry [APDES-NFC](adsorbent-library.md#apdes-nfc-stampi2020) is an amine sorbent with a temperature-dependent Toth isotherm for CO₂ from Stampi-Bombelli et al. (2020). Its rate constant is 2 × 10⁻⁴ s⁻¹. Thus its adsorption steps take hours, not minutes.
- **Compare the momentum models.** Set the momentum model of the layer (`layer[13X].momentum_model`) to `kozeny_carman` (*Darcy (Kozeny–Carman)*), as in the Perez2019 decks. At 0.05 m/s through 1.5 mm particles, the inertial (Burke–Plummer) term of Ergun is small. Thus the results almost do not change. The run again reaches CSS at cycle 24, with a CO₂ purity of 86.19 % and a recovery of 95.45 %. Both models go through the abrupt step changes of this cycle without a solver retry.
- **Sweep the heating time** (`step[Heating].time`) in a [parametric study](parameterisation.md). Plot the recovery against the thermal energy (`k.thermal_energy`).

## 6. Humid feeds

Ambient air contains much more water than CO₂: at 20 °C and 49 % relative humidity, $y_{H_2O} = 0.0115$, against 400 ppm of CO₂. On amine sorbents, the water also adsorbs. It releases its heat of sorption and increases the CO₂ capacity. To model a humid feed:

- **Add water as a component.** Its fluid name is `Water` (`sim.add_component("Water")`). Give it a mole fraction in the feed and in the initial conditions. The gas heat capacity of water uses its ideal-gas value of the vapour phase. Thus a humid feed carries the right sensible heat, also below the boiling point.
- **Give the sorbent a water isotherm.** Use `gab` (or `gab_young`), which uses the relative humidity with $p_{sat}(T)$ from CoolProp ([GAB and BET](isotherms.md#gab-and-bet-water-and-other-vapours)). Also give water a rate model.
- **Select a coupled kind for CO₂.** `toth_humid` or `toth_wadst` read the water that is adsorbed in the same cell ([CO₂ with adsorbed water](isotherms.md#co2-with-adsorbed-water-toth-wadst-and-humid-toth)). Keep the mixing rule `none`.
- **Energy balance.** Water needs its own `heat_of_adsorption["Water"]`, usually near the heat of condensation plus a few kJ/mol. The feed has 30 times more water than CO₂. Thus the water heat controls the temperature trace of the adsorption step. During heating, the water also desorbs, and the thermal energy KPI includes that heat.

The library entry [APDES-NFC](adsorbent-library.md#apdes-nfc-stampi2020) has all of these items. The illustrative deck `Illustrative_Humid_DAC_Breakthrough` uses it. The test `core/test/integration/test_humid_dac_breakthrough.cpp` builds this deck. The deck is **not a validated reproduction**. It feeds humid air at the 0.01 m/s of the paper for 33 h. The column of APDES-NFC is 0.2 m long and 8 cm in diameter:

- Water leaves the bed first. Half of the feed water is at the outlet after approximately 45 min.
- The middle of the bed becomes approximately 7 K warmer as the water front goes through. It is back at ambient temperature long before the CO₂ breakthrough (50 % after approximately 25 h).
- Behind the fronts, the CO₂ loading is the humid value of 2.07 mol/kg.
- The same deck with a dry feed holds 0.82 mol/kg, and the CO₂ breakthrough (50 %) occurs after approximately 9.8 h.

```python
import skarstrom

sim = skarstrom.examples.Illustrative_Humid_DAC_Breakthrough.load()
result = sim.run()
print(result.status, result.healthy)
for component in ("Water", "CarbonDioxide"):
    y = sim.series("mole_fraction", component, location="top")
    print(f"{component}: outlet y = {y.values[-1]:.3g} at t = {y.time[-1] / 3600:.0f} h")
T = sim.series("temperature", z=0.1)
print(f"mid-bed temperature peak {T.values.max():.1f} K at {T.time[T.values.argmax()] / 60:.0f} min")
# completed True
# Water: outlet y = 0.0115 at t = 33 h
# CarbonDioxide: outlet y = 0.000399 at t = 33 h
# mid-bed temperature peak 300.1 K at 11 min
```

To try the dry case, set the water of the source *Humid air* to zero and the nitrogen to the balance: `sim.lines["Humid air"].y["Water"] = 0` and `sim.lines["Humid air"].y["Nitrogen"] = 0.9996`.

## 7. A humid cycle that crosses saturation

The deck `Illustrative_Humid_DAC_TVSA` puts the humid feed of [§6](#6-humid-feeds) through a temperature–vacuum swing cycle. The script `examples/illustrative_humid_dac_tvsa.py` builds the deck. The deck is **illustrative, not validated**. It uses the same APDES-NFC library adsorbent in a column 0.1 m long and 8 cm in diameter:

1. **Adsorption**, 4 h: humid air (400 ppm CO₂, 49 % RH at 20 °C) at 0.01 m/s.
2. **Evacuation**, 2 min: the top is closed, and the bottom pressure decreases to 0.2 bar.
3. **Heating**, 30 min: a 95 °C medium in a jacket and an internal exchanger heats the bed at 0.2 bar. Water and CO₂ leave through the bottom as the product.
4. **Cooling**, 20 min: both ends are closed, with 20 °C water in the same jacket and exchanger.
5. **Pressurisation**, 2 min: humid air fills the bed to 1 bar through the bottom.

The feed, the column diameter and the wall heat transfer are the values of the breakthrough deck of §6. The step times, the vacuum level and the media are round numbers for the example, not values from a paper. The heating step also takes the CO₂ isotherm above its fit range of 296–343 K.

The cycle shows the [`SUPERSATURATION`](run-health.md#supersaturation) run-health warning on a realistic cycle:

- The heating step leaves water-rich gas in the bed.
- In the cooling step, the jacket cools the thin steel wall faster than the packing releases its heat. Thus the water partial pressure becomes more than the saturation pressure at the wall temperature. The ratio is up to 2.6 at the top of the column in the first cycles, and 1.4 at cyclic steady state (at cycle 12).
- The gas itself comes near to saturation but stays just below it: 0.96 to 1.00 in the first cycles, and 0.91 at steady state. The gas value is highest in the pressurisation step, where the feed compresses the vapour that stays in the bed.
- Adsorption on the GAB water isotherm keeps the gas just below saturation. The sorbent takes the water back as the bed cools and as the feed compresses the gas.

**This deck does not model condensation.** The condensation models (`condensation.holdup.enabled[Water]` and `condensation.wall_film.enabled[Water]`, see [Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up) and [Condensation on the wall](mass-balance.md#condensation-on-the-wall)) are off. Thus no liquid forms on the wall or in the bed, no heat of condensation is released, and the GAB isotherm continues smoothly past saturation. The warning tells you that the run is outside the range of the model. The results after the crossing are not physical, for example the cooling energy and the water that the next adsorption step takes. The run status stays `completed`. Thus you must examine the warnings yourself:

```python
import skarstrom

sim = skarstrom.examples.Illustrative_Humid_DAC_TVSA.load()
result = sim.run(cycles=3)
print(result.status, result.healthy)
for w in result.warnings:
    if w.code == "SUPERSATURATION":
        print(w.component, w.step_name, round(w.value, 2))
for c in sim.run_health().cycles:
    print(c.cycle, round(c.supersaturation_gas, 3), round(c.supersaturation_wall, 3))
# completed False
# Water Cooling 2.6
# 0 1.0 2.12
# 1 0.983 2.374
# 2 0.963 2.598
```

To keep the wall above its dew point, cool through the internal exchanger alone. Set `step[Cooling].medium.heat_transfer_coefficient` to 0. The wall then cools slowly with the bed. In our run, no warning fired (wall 0.49, gas 0.89 at steady state). A warmer cooling medium is not sufficient:

- At 35 °C, the wall still reaches 1.58 times saturation in the cooling step.
- At 50 °C, the wall reaches 1.13 in the pressurisation step of the first cycle. There, the feed compresses the warm vapour that stays in the bed.

If a cycle must cross saturation, enable a condensation model for water before you trust its results. The decks `Illustrative_Humid_DAC_TVSA_Wall_Film` (water condenses on the inner wall) and `Illustrative_Humid_DAC_TVSA_Holdup` (water condenses on the solid) run this cycle with condensation on (see [Examples](examples.md)). With condensation on, the run-health checks change (see [Steam regeneration](steam-regeneration-validation.md#run-health-with-condensation)).
