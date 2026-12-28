# Tutorial: O₂ PSA (Arora 2021)

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Arora2021_LiLSX_PSA.load()
production, purge, pressurization = sim.steps["Production"], sim.steps["Purge"], sim.steps["Pressurization"]
-->

Reference: [Arora, A., Hasan, M.M.F. Flexible oxygen concentrators for medical applications. *Scientific Reports* 11, 14317 (2021).](https://doi.org/10.1038/s41598-021-93796-3)

This tutorial runs the bundled deck `Arora2021_LiLSX_PSA` and explains its setup and its results. Read [Getting Started](getting-started.md) and [Cycles](cycles.md) first. [Performance Metrics](performance-metrics.md) defines the purity and the recovery.

**Goal.** Do these tasks:

1. Run a four-step Skarstrom cycle that makes oxygen from air on a LiLSX zeolite.
2. Examine the boundary conditions of each step.
3. Calculate the purity and the recovery correctly when the cycle sends part of the product back into the bed.

The deck models the PSA column of Table 4 in the paper (the case with at least 5 L/min and at least 85 % O₂).

**What you will see.** The O₂ purity of the production step is 90.1 %. The paper gives 84.7 %. The net O₂ recovery is 7.3 %. The paper gives 30.1 %. This recovery difference is an open disagreement. The [Validation](validation.md#arora-hasan-2021) page records it. This tutorial shows the cause of the difference and the settings that change it.

---

## 1. Load the deck

```python
import skarstrom

sim = skarstrom.examples.Arora2021_LiLSX_PSA.load()
print(sim.components, sim.steps.names)
# ['Oxygen', 'Nitrogen'] ['Production', 'Depressurization', 'Purge', 'Pressurization']
```

The companion deck *Arora2021_LiLSX_PVSA* is the vacuum version of the same cycle (desorption at 0.5 bar instead of 1 bar). `examples/arora_2021.py` runs the two decks and compares them with the paper.

## 2. Walk through the setup

**Fluid.** Two components: *Oxygen* and *Nitrogen*. The feed is air at 21 % O₂.

**Adsorbents.** The deck has three materials from Table 2 of the paper: *LiX Zeolite*, *LiLSX Zeolite* and *Zeolite 5A*. Only *LiLSX Zeolite* is in the column. The other two are in the deck so that you can use them in the layer. *LiLSX Zeolite* has:

- a non-competitive **Dual Site Langmuir** isotherm for each component, in partial-pressure form. Nitrogen has the larger site energies. Thus nitrogen is the strongly adsorbed component, and oxygen leaves as the light product;
- a **Linear Driving Force** rate model with constant coefficients: 104.07 s⁻¹ for O₂ and 42.84 s⁻¹ for N₂;
- heats of adsorption of 14.66 kJ/mol (O₂) and 25.45 kJ/mol (N₂).

The same material is also in the curated [adsorbent library](adsorbent-library.md#lilsx-arora2021) with its citations.

**Column.** A cylinder of 0.1 m diameter with one layer, *LiLSX Zeolite*:

- The layer is 0.127 m long and has 160 cells with `weno_scaled` advection (the default). The small net recovery needs a fine grid (see [Numerics](numerics.md#advection-schemes)).
- The bed void fraction is 0.35. It comes from the bulk density of 672.75 kg/m³ and the particle density of 1035 kg/m³ of the paper.
- The particle diameter is 0.035 m, as the SI of the paper prints it.
- The momentum model is *Darcy (Kozeny–Carman)*, because this deck is older than the Ergun option.
- Heat transfer to the wall uses constant coefficients of 70 W m⁻² K⁻¹ inside and outside, with an axial thermal conductivity of 0.29 W m⁻¹ K⁻¹ (from the SI of the paper).
- The energy balance is non-isothermal, with local thermal equilibrium.

**Cycle.** Four steps, 6.4 s per cycle, 50 cycles (`skarstrom params Arora2021_LiLSX_PSA.json` lists the flows and pressures with their parameter paths):

| Step | Time | Bottom (z = 0, feed end) | Top (z = L, product end) |
|------|------|--------------------------|--------------------------|
| Production | 3.0 s | **Flow** inlet: air (21 % O₂), 0.23 mol/s, 298 K | **Pressure** outlet at 3.5 bar: O₂ product |
| Depressurization | 1.0 s | **Pressure** outlet, linear ramp to 1 bar: N₂-rich vent | **Closed** |
| Purge | 1.4 s | **Pressure** outlet at 1 bar: waste | **Flow** inlet: 0.129 mol/s of 85 % O₂ product |
| Pressurization | 1.0 s | **Closed** | **Pressure** inlet, linear ramp to 3.5 bar with 85 % O₂ |

The purge flow is the purge-to-feed velocity ratio of the paper (1.97), converted to a molar flow: 1.97 × 0.23 mol/s × (1 bar / 3.5 bar). The purge gas and the pressurisation gas have a fixed composition of 85 % O₂, the product specification. They are not connected to the production step. Thus the deck does not check that the product actually reaches that purity.

**Initial Conditions.** Air at 3.5 bar and 298 K.

**Cyclic steady state.** The method is *None* (`css.method` = 0). Thus the run always does all 50 cycles.

**KPI configuration.** The KPIs track oxygen. The feed is the air stream of Production. The product is the Production outlet. The Purge and Pressurization inlets are **recycle** endpoints:

- For the recovery, the engine subtracts the O₂ that these inlets send back into the bed from the product. This gives the net recovery that the paper reports.
- The purity stays the purity of the oxygen collected at the Production outlet.

`examples/arora_2021.py` sets the configuration as follows:

```python
sim.kpi.track("Oxygen", feed=[production.bottom[0]], product=[production.top],
              recycle=[purge.top[0], pressurization.top])
```

**Solver.** The deck limits the integrator step to 0.01 s (`settings.max_step`). This value comes from the validation test.

## 3. Run

```python
result = sim.run()
print(result.status, result.cycles_run, f"{result.wall_time_s:.0f} s")
# completed 50 106 s
```

The 50 cycles take approximately 2 minutes natively on 160 cells. On the 30 upwind cells that the deck used before, they took approximately 6 s. For a quick run, set `sim["layer[LiLSX Zeolite].cells"]` to a lower value.

## 4. Interpret the results

The KPIs of the last logged cycle are those of cycle **49**. The solver numbers cycles from 0, so cycle 49 is the 50th cycle. With the KPI configuration of the deck:

```python
k = next(k for k in sim.kpis(cycle=-1) if k.component == "Oxygen")
print(k.purity, k.recovery, k.production_rate)      # 0.9008 0.0725 0.00164
```

| KPI (cycle 49) | Value |
|---|---|
| Purity | 90.08 % |
| Recovery | 7.25 % |
| Production rate | 1.64 × 10⁻³ mol/s |

The purity is that of the oxygen collected at the Production outlet: 90.08 %, against 84.72 % in the paper. The recovery and the production rate are net of the recycled oxygen, as the paper defines them. The Validation page uses these two numbers.

**Why recycle is a separate role.** If you set the purge and pressurisation inlets as *product*, the net recovery is the same, because the engine adds product endpoints as net outflow. But the engine then also subtracts the recycled gas from the purity. More gas goes back into the bed through those inlets than leaves through the Production outlet. Thus the net total product is negative, and the "purity" is not defined (above 100 % in the PVSA deck).

**Is it converged?** Not fully. The net recovery was 7.97 % at cycle 39 and 7.25 % at cycle 49. It still decreases by approximately 0.07 points for each cycle:

```python
rec = [(k.cycle, k.recovery) for k in sim.kpis() if k.component == "Oxygen"]
```

To run to CSS, set a [cyclic steady state](cyclic-steady-state.md) method (`css.method`) and a larger number of cycles (`cycle.number_of_cycles`).

**Product quality inside a step.** The O₂ mole fraction at the product end during *Production*:

```python
y = sim.stream_series(0, "Production Pressure Boundary Top", "mole_fraction", "Oxygen")
```

In the last cycle, the product starts at 85 % O₂ and increases to 93 % after approximately 2.9 s. It then decreases to 80 % at the end of the 3 s step, when the nitrogen front reaches the top.

**Where the recovery goes.** Each cycle feeds 0.23 mol/s × 3 s × 21 % ≈ 0.145 mol of O₂. The purge alone returns 0.129 mol/s × 1.4 s × 85 % ≈ 0.154 mol of O₂. This is more than the feed supplies, before the pressurisation is added. With the purge flow fixed at the value from Table 4, the regeneration of the bed uses almost all of the oxygen produced. Thus the net recovery is low. The model of the paper reaches 30 %. The cause of the difference is not known. The README of the test lists the input uncertainties, for example the production time t₁ = 3.0 s, which was not legible in the source table.

## 5. What to try next

- **Halve the purge.** Change the molar flow of the purge stream from 0.1295 to 0.0647 mol/s: `sim["step[Purge].top[Product purge].molar_flow"] = 0.0647`. The ID path is `endpoint[5].molar_flow`. In our runs (50 cycles, no other change to the deck), the net recovery increased from 7.3 % to **33.9 %**, and the production purity decreased from 90.1 % to **73.1 %**. This is the usual purity–recovery trade-off. Sweep the purge flow in a [parametric study](parameterisation.md) to map the whole curve, or [optimise](parameterisation.md#optimisation) recovery subject to purity ≥ 0.85.
- **Shorten production.** Stop the step before the nitrogen front breaks through, and examine the purity of the production step.
- **Connect the recycle streams.** Replace the fixed 85 % O₂ purge and pressurisation gas with [connections](connecting-beds.md) to the production outlet. The [light reflux](light-reflux-recycle.md) and [light product pressurisation](light-product-pressurization.md) pages show the procedure. Then the recycled gas has the composition that the bed really produces.
- **Change the adsorbent.** Change the composition of the layer to *LiX Zeolite* or *Zeolite 5A* and compare. In Python: `sim.layers["LiLSX Zeolite"].set_composition({"LiX Zeolite": 1.0})`. In C++, the field is `MixedAdsorbentLayer::composition_`.
- **Try the vacuum cycle.** *Arora2021_LiLSX_PVSA* desorbs at 0.5 bar. The validation test reports a production purity of 93.84 % and a net recovery of 18.94 % for it (100 cells), against 89.97 % and 65.51 % in the paper.
