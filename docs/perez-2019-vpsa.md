# Tutorial: CO₂ VPSA with light-product pressurisation (Perez 2019)

Reference: [Estupiñan Perez, L., Sarkar, P., Rajendran, A. Experimental validation of multi-objective optimization techniques for design of vacuum swing adsorption processes. *Separation and Purification Technology* 224, 553–563 (2019).](https://doi.org/10.1016/j.seppur.2019.05.039)

This tutorial runs the bundled deck `Perez2019_D1` and explains its setup and its results. Read [Getting Started](getting-started.md) and [Cycles](cycles.md) first. [Connecting Beds](connecting-beds.md) and [Cyclic Steady State](cyclic-steady-state.md) give more data on the two main topics.

**Goal.** Do these tasks:

1. Run a four-step vacuum swing adsorption (VPSA) cycle with light-product pressurisation that captures CO₂ from a 15 % CO₂ / 85 % N₂ flue gas on zeolite 13X.
2. Examine how a step connection makes the **light-product pressurisation** (LPP).
3. Run the cycle to **cyclic steady state** (CSS).
4. Compare the purity and the recovery with the experiment.

The deck is experiment D1 of Table 3 in the paper.

<!-- Figures in this tutorial: the shipped Perez2019_D1 deck run to CSS on main at 89f1cf5 (plain and Aitken runs, 2026-12-03). The generated validation page can lag until the paper tests are re-merged. -->
**What you will get.** CSS after 83 cycles, a CO₂ purity of 94.1 % and a recovery of 88.8 %, against 97.1 % and 86.1 % measured. See [Validation](validation.md#perez-2019) for all six Perez experiments.

---

## 1. Load the deck

```python
import skarstrom

sim = skarstrom.examples.Perez2019_D1.load()
print(sim.components, sim.steps.names)
# ['CarbonDioxide', 'Nitrogen'] ['Feed 1', 'Feed 2', 'Blowdown', 'Evacuation', 'Pressurisation']
```

*Perez2019_E* and *Perez2019_F* use the same LPP cycle with other step times and pressures. *Perez2019_A*, *Perez2019_B* and *Perez2019_C1* use the basic four-step cycle without LPP. `examples/perez_2019.py` runs all six decks and compares them with the paper.

## 2. Walk through the setup

**Fluid.** *CarbonDioxide* and *Nitrogen*.

**Adsorbents.** The adsorbent *13X* has these models:

- the competitive (extended) dual-site Langmuir isotherm of the paper, in concentration form (`extended_dual_site_langmuir_c`);
- a linear driving force whose coefficient is the macropore term divided by the capacity factor K = ε_p + ρ_p q\*/c (the paper's model has ρ_p q\*/c; the `macropore_capacity` preset of the series-resistance coefficient, tortuosity 3, macropore void fraction 0.35; see [Kinetic Rate Models](kinetic-models.md));
- heats of adsorption of 30.85 kJ/mol (CO₂) and 15.93 kJ/mol (N₂).

The particle void fraction of the adsorbent is 0. The model of the paper holds gas in the bed voids only, so the macropore void fraction 0.35 enters the rate coefficient only. The library has the same parameters as [Zeolite 13X (Zeochem Z10-02, CO2/N2 to 1 bar)](adsorbent-library.md#zeolite-13x-perez2019).

**Column.** The deck models the laboratory column:

- 0.30 m long, 0.032 m diameter, with a 3.1 mm steel wall.
- The wall ends have a fixed temperature of 298 K, the ambient temperature. This is the wall boundary condition of the paper. The paper does not give the ambient temperature. The thermocouples of the rig start near 25 °C.
- The layer *13X* has 80 cells with `weno_scaled` advection (the default). On this grid, the recovery is within 0.1 point of its grid-converged value (see [Numerics](numerics.md#advection-schemes)).
- The bed void fraction is 0.41, the particle diameter is 1.5 mm, and the momentum model is *Darcy (Kozeny–Carman)*.
- Dispersion uses the Ruthven correlation.
- Heat transfer uses constant coefficients of 8.6 W m⁻² K⁻¹ (bed to wall) and 10 W m⁻² K⁻¹ (wall to ambient), with an axial thermal conductivity of 0.0903 W m⁻¹ K⁻¹.

**Initial Conditions.** Pure N₂ at 98.6 kPa and 298 K. The loadings are in equilibrium with this gas (the solver calculates them from the initial gas). The experiments started from a column saturated with N₂. Thus you can compare the purity of the first cycles with Fig. 7a of the paper. A start with the feed gas (15 % CO₂) reaches the same cyclic steady state in fewer cycles (87 instead of 197 for this deck). To try it, set `initial.y[CarbonDioxide]` to 0.15 and `initial.y[Nitrogen]` to 0.85.

**Cycle.** Five steps (the feed step is in two parts), 360 s per cycle (`skarstrom params Perez2019_D1.json` lists the step times, flows and pressures with their parameter paths):

| Step | Time | Bottom (feed end) | Top (light end) |
|------|------|-------------------|-----------------|
| Feed 1 | 27.5 s | **Flow** inlet *Feed 1 inlet*: 15 % CO₂, 0.0328 m/s superficial, 298 K | **Flow** outlet with two streams: a **Valve** to 98.6 kPa (C<sub>v</sub> = 10) and the *LPP Stream*, connected to Pressurisation |
| Feed 2 | 117 s | **Flow** inlet *Feed 2 inlet*, as Feed 1 | **Flow** outlet: the valve to 98.6 kPa only |
| Blowdown | 21 s | **Closed** | **Pressure** outlet, exponential ramp to 7.2 kPa |
| Evacuation | 167 s | **Pressure** outlet, the paper's two-term exponential decay to 3 kPa (rates 0.019 and 0.101 s⁻¹, equal weights): the CO₂ product | **Closed** |
| Pressurisation | 27.5 s | **Closed** | **Pressure** inlet, linear ramp to 98.6 kPa, connected to Feed 1 |

Blowdown removes N₂ from the light end at an intermediate vacuum. Thus the evacuation product has a high CO₂ concentration. The CO₂ product leaves from the feed end, where the bed is most saturated.

**Connections.** One connection, between the *LPP Stream* on the top of Feed 1 and the top pressure boundary of Pressurisation. This is the light-product pressurisation:

- The **Pressurisation** inlet takes its composition and temperature from the gas that leaves the top of the bed during Feed 1. Thus the N₂-rich product pressurises the bed, not the placeholder composition of the step.
- The **LPP Stream** on Feed 1 removes, at each instant, the molar flow that the Pressurisation step drew. Thus the pressurisation gas comes out of the product.

The two steps represent two beds that operate at the same time. Thus they have the same duration, 27.5 s. The coupling is one cycle late: each side uses the result of its partner from the previous cycle. In the first cycle, the values of the deck (pure N₂, zero LPP flow) are used. See [Connecting Beds](connecting-beds.md) and [Light Product Pressurisation](light-product-pressurization.md).

**Cyclic steady state.** The method is *End-of-cycle state* (`css.method` = 4). The run stops when the change of the bed state at the end of the cycle, from the previous cycle, is less than 2×10⁻⁵ (`css.state_tolerance`) on three sequential cycles (`css.consecutive_cycles`). Up to version 0.20, the deck used *Mass Balance (Per-Component)* with that state test and a balance tolerance of 0.005. The state test decided, so the run stops on the same cycle. The minimum is 5 cycles (`css.min_cycles`). The cycle limit is 260 (`cycle.number_of_cycles`). See [Cyclic Steady State](cyclic-steady-state.md#state-test).

**KPI configuration.** CO₂ is tracked. **Feed**: *Feed 1 inlet* and *Feed 2 inlet*. **Product**: *Evacuation Pressure Boundary Bottom*.

## 3. Run

```python
result = sim.run()
print(result.status, result.css_cycle + 1, f"{result.wall_time_s:.0f} s")
# reached_css 197 86 s
```

The run stops at cyclic steady state, at cycle 197. It took approximately 86 s natively on one core of a busy shared 4-core Linux machine, on 80 cells. The deck used 30 upwind cells before. These cells used less time for each cycle, but the recovery was 1.3 points below its grid-converged value. `skarstrom run Perez2019_D1.json` does the same from the command line.

## 4. Interpret the results

**KPIs.** `sim.kpis(cycle=-1)` gives the last logged cycle, 196 (the 197th cycle, numbered from 0):

```python
k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
print(k.purity, k.recovery, k.production_rate, k.productivity_mass)
```

| KPI | Simulated | Experiment D1 | Repeat D2 | Paper's model |
|---|---|---|---|---|
| CO₂ purity | 94.31 % | 97.1 % | 94.5 % | 96.1 % |
| CO₂ recovery | 88.63 % | 86.1 % | 83.4 % | 86.8 % |

The production rate is 5.61 × 10⁻⁵ mol/s. The mass productivity is 1.52 × 10⁻⁵ kg CO₂ per kg adsorbent per second. The energy KPI is 0 because no pump has the power calculation on (see below).

Against D1, the purity of the model is 2.8 points low and the recovery is 2.5 points high. Against the repeat D2, they are within 0.2 and 5.2 points. The deck uses the model forms of the paper. The test README gives the source of each value and the causes of the remaining error. For the four-step cycles A and B, the same model is within 0.7 points of purity and 0.9 point of recovery of the experiments. The remaining LPP difference comes from the composition-coupled light-product connection. This item is open.

**Approach to CSS.** Plot the KPI against the cycle number. The engine keeps the KPIs and the CSS history for all cycles, but it logs only the last `settings.max_cycles_to_keep` cycles:

```python
import matplotlib.pyplot as plt
rows = [k for k in sim.kpis() if k.component == "CarbonDioxide"]
plt.plot([k.cycle + 1 for k in rows], [k.purity for k in rows], "o-")
print(sim.css_history()[-1])        # the CSS check of the last cycle
```

**Pressure history.** The axial pressure profile at the end of each step of the last cycle:

```python
for i, name in enumerate(sim.steps.names):
    p = sim.profile("pressure", cycle=-1, step=i)       # p.values: (time, z)
    print(f"{name:15s} {p.values[-1].min() / 1e3:7.2f} - {p.values[-1].max() / 1e3:7.2f} kPa")
```

In our run, the bed pressure was:

- 98.6–98.7 kPa during the feed steps (the measured plateau of the rig, Fig. 7c);
- 8.1–8.2 kPa at the end of Blowdown (the exponential ramp goes to 7.2 kPa, but it does not get there in 21 s);
- approximately 3.1 kPa at the end of Evacuation (the slow term of the two-term decay is still 2 % above its end value);
- 98.6 kPa again after Pressurisation.

The pressure of the rig also decreases to 83 kPa at the start of Feed 1, while the bed supplies the LPP gas. The deck does not show this decrease, because its Feed 1 vent supplies N₂ by backflow.

**Fronts.** `sim.profile("mole_fraction", "CarbonDioxide", cycle=-1, step=1)` holds the CO₂ profile through Feed 2. `values[i]` is the profile at `time[i]`. Plot some rows to see how far the CO₂ front moves towards the top of the bed. Then do the same for Evacuation (`step=3`) to see how the bed empties through the feed end.

## 5. What to try next

- **Accelerate CSS.** Set the Aitken (Graves-Morris) extrapolation: `sim["settings.acceleration_method"] = 1`. In our run, CSS came at cycle 150 instead of 197. The purity was within 3.6×10⁻⁶ and the recovery within 1.1×10⁻⁵ of the values of the plain run. See [Numerics](numerics.md#cyclic-steady-state-detection-and-acceleration).
- **Add the vacuum pump energy.** The engine calculates the pump power on boundaries that have a pump model. The registry gives the pump settings of boundaries that already have a pump (`endpoint[N].pump.*`). To set the power calculation on for the Evacuation and Blowdown boundaries, edit the deck (in C++, or in the deck JSON). On an earlier version of this deck (ambient 293 K, start with the feed gas, 1 bar feed), the specific energy was approximately **0.51 MJ per kg of CO₂**. That run used a discharge pressure of 1 bar, the default constant efficiency of 0.7 and a polytropic constant of 1.4. The purity and the recovery do not change, because the power calculation is only post-processing.
- **Remove the LPP.** Disconnect the pair with `adsim::DisconnectPair` (`adsim/objects/deck_edit.h`). The Python `sim.edit` has no wrapper for this function. Compare the result with the four-step decks *Perez2019_A* to *Perez2019_C1*.
- **Map the trade-off.** Sweep the Feed 2 time (`step[Feed 2].time`) or the evacuation end pressure (`step[Evacuation].bottom.pressure_double_exponential_end`) in a [parametric study](parameterisation.md). Or [optimise](parameterisation.md#optimisation) the recovery with the constraint purity ≥ 0.95, as the paper does with its multi-objective optimiser.
