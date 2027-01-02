# Mixed Adsorbent Layers

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Illustrative_Diluted_Bed.load()
-->

This page describes a layer that holds more than one solid. It gives the composition, the checks, the mixing rules and the assumptions. It also gives the per-solid results and the Python and CLI calls. Read [Mass Balance](mass-balance.md), [Energy Balance](energy-balance.md) and [Kinetic Models](kinetic-models.md) first.

A **layer** of the bed holds one solid *or several solids*. The solids are well mixed, in fixed **mass fractions**. Use a mixed layer for these cases:

- a blend of two adsorbents.
- an adsorbent diluted with inert balls (lab breakthrough beds use this to decrease the temperature rise).
- a catalyst mixed with a sorbent (refer to [Reactions](reactions.md)).

A layer of one solid is the special case with one fraction of 1.

The implementation is `MixedAdsorbentLayer` in `core/include/adsim/objects/porous_media.h` and `core/src/objects/porous_media.cpp`.

## What a mixed layer is

The layer stores its **composition**: a map from each adsorbent to its mass fraction $w_k$. $w_k$ is the mass of solid $k$ per mass of solid in the layer:

$$
\sum_k w_k = 1, \qquad 0 \le w_k \le 1 .
$$

A fraction is a number or an expression of the [global variables](global-variables.md) of the deck, for example `"x"` and `"1 - x"`. Use expressions to change the share of one solid in a study. The engine examines the evaluated values at the start of the run (`CheckLayerComposition`). The engine never rescales the fractions.

| Layer composition | Result of `CheckLayerComposition` |
|---|---|
| The fractions sum to 1 (to within $10^{-6}$, `kCompositionSumTolerance`), and each fraction is 0 or more | Accepted. A fraction of 0 also gives the warning below. |
| The sum is not 1 | **Error**: "mass fractions … sum to …; they must sum to 1". The run does not start. |
| A negative or NaN fraction | **Error**: "Mass fractions must be between 0 and 1" |
| A solid at mass fraction 0 | **Warning**: the solid takes no part in the run. Remove it from the composition. |
| No solid | **Error** |
| An adsorbent ID that is not in the deck | **Error** |
| A fraction expression that does not evaluate | **Error**, with the evaluation message |
| Each solid is inert (a layer that is all inert) | **Accepted**: the layer is a spacer. It holds gas and heat, but it adsorbs nothing. |

An **inert solid** is an ordinary adsorbent whose components all have the `inert` isotherm: the loading stays at zero (refer to [Isotherms](isotherms.md)). A new adsorbent starts with the `inert` isotherm for each component. Thus `sim.add_adsorbent("Glass beads", solid_density=2500, heat_capacity=840, thermal_conductivity=1.0, particle_void_fraction=0.0)` is an inert solid until you give it an isotherm. Its density, heat capacity and conductivity go into the mixing rules below. Thus an inert solid dilutes the bed and adds thermal mass.

## Mixing rules

| Symbol | Description | Unit |
|---|---|---|
| $w_k$ | Mass fraction of solid $k$ in the layer | – |
| $\phi_k$ | Solid volume fraction of solid $k$ | – |
| $\rho_k$ | `solid_density` of solid $k$ | kg m⁻³ |
| $\varepsilon_{p,k}$ | `particle_void_fraction` of solid $k$ | – |
| $\lambda_k$ | `thermal_conductivity` of solid $k$ | W m⁻¹ K⁻¹ |
| $C_{ps,k}$ | `heat_capacity` of solid $k$ | J kg⁻¹ K⁻¹ |
| $\varepsilon_b$ | Bed void fraction of the layer | – |
| $\rho_b$, $\rho_{b,k}$ | Bulk density of the layer, and of solid $k$ in the layer | kg m⁻³ |
| $q_{i,k}$ | Loading of component $i$ on solid $k$ | mol kg⁻¹ |

The layer packs the solids at the **solid volume fractions**

$$
\phi_k = \frac{w_k / \rho_k}{\sum_j w_j / \rho_j}, \qquad \sum_k \phi_k = 1 .
$$

The effective properties of the solid are:

$$
\rho_{mix} = \sum_k \phi_k \rho_k = \left(\sum_k \frac{w_k}{\rho_k}\right)^{-1}
\qquad
\varepsilon_p = \sum_k \phi_k\, \varepsilon_{p,k}
\qquad
\lambda_s = \sum_k \phi_k\, \lambda_k
\qquad
C_{ps} = \sum_k w_k\, C_{ps,k} .
$$

| Property | Rule | Function |
|---|---|---|
| Solid density | Harmonic mean, weighted by mass fraction | `GetMixtureSolidDensity` |
| Particle voidage | Mean weighted by solid volume | `GetEffectiveParticleVoidFraction` |
| Solid conductivity | Mean weighted by solid volume | `GetEffectiveThermalConductivity` |
| Heat capacity (a property per mass) | Mean weighted by mass fraction | `GetEffectiveHeatCapacity` |

The conductivity is a plain volume average. This value is an upper bound for a random packing of beads. Thus be careful with the axial heat conduction of a blend whose conductivities are very different. Only the solids of the composition go into the conductivity. In a structured layer, a substrate that is not in the composition adds nothing to the solid conductivity.

With [core-shell pellets](kinetic-models.md#core-shell-pellets) *(new in 0.32)*, the solids of the composition form the shell, and the mass fractions are per kg of shell. The rules above give the shell material. The engine then adds the core to the density, the heat capacity and the particle voidage. All the pellets of a layer have the same core: a layer cannot mix core-shell pellets with plain beads.

These items belong to the **layer**, not to a solid: the bed voidage $\varepsilon_b$, the particle diameter, the core of the pellets, and the models for pressure drop, dispersion and heat transfer. A mixture has one of each. The bulk density of the layer, and of each solid in it (the mass of solid $k$ per bed volume, `GetAdsorbentBulkDensities`), are

$$
\rho_b = (1-\varepsilon_b)\,\rho_{mix}, \qquad \rho_{b,k} = w_k\,\rho_b, \qquad \sum_k \rho_{b,k} = \rho_b .
$$

With a core of volume fraction $\phi = \kappa^3$ in each pellet, $\rho_{b,k} = (1-\varepsilon_b)\,(1-\phi)\,w_k\,\rho_{mix}$. The sum of these is the shell only. $\rho_b$ also includes the cores.

Each solid has its **own loading** $q_{i,k}$ (mol per kg of solid $k$) in each cell. Its own isotherm and its own [rate model](kinetic-models.md) control this loading. The balances sum over the solids, each solid at its own bulk density:

| Balance | Term |
|---|---|
| [Mass balance](mass-balance.md), adsorbed phase | $\sum_k \rho_{b,k}\,\partial q_{i,k}/\partial t$ |
| [Energy balance](energy-balance.md), heat capacity of the loading | $\sum_k \rho_{b,k}\sum_i C_{pa,i}\,q_{i,k}$ |
| Energy balance, heat of adsorption | $\sum_k \rho_{b,k}\sum_i \Delta H^{\mathrm{eff}}_{i,k}\,\partial q_{i,k}/\partial t$ |

$\Delta H^{\mathrm{eff}}_{i,k}$ is the stored heat of adsorption of solid $k$ for component $i$, converted by the [heat of adsorption convention](energy-balance.md#heat-of-adsorption-convention). For the default isosteric convention, it is the stored value.

The isotherm and the rate model of each solid see only the loadings of that solid:

- A competitive isotherm, for example an extended Langmuir isotherm, divides by a denominator over the components on that one solid. Thus the solids do not compete with each other for adsorption sites. They interact only through the shared gas.
- A rate model that reads the solid density, for example the capacity-factor macropore rate ([Matching Another Model](model-conventions.md#composition-used-by-the-rate-models)), uses the `solid_density` of that solid and the equilibrium loading of that solid.
- An inert solid has $q_{i,k} = 0$. It adds thermal mass ($w_k C_{ps,k}$ in $C_{ps}$) and it dilutes the bed (a smaller $\rho_{b,k}$ for the active solid). It has no other effect.

!!! note "Volume fractions"
    Experimental papers on diluted beds frequently give the *volume* share of the diluent. The engine stores *mass* fractions. With $\phi_k$ the solid volume share of solid $k$ and $\rho_k$ its `solid_density`:

    $$
    w_k = \frac{\phi_k\,\rho_k}{\sum_j \phi_j\,\rho_j} .
    $$

    The conversion depends on two items: what volume the paper uses (the solids only, or the packed bed with the voids between the particles), and which particle density the paper uses. Compare the conversion with the paper before you use it.

## Assumptions: one temperature, one gas

- In a cell, all the solids have **one solid temperature**. Under local thermal equilibrium this is the fluid temperature. Under [LTNE](energy-balance.md#local-thermal-non-equilibrium-ltne) it is the single solid temperature.
- Each solid takes up gas from the **same interparticle gas**: the same pressure, the same composition and the same film conditions at the particle diameter of the layer.
- The solids do not exchange heat with each other as separate bodies. A hot adsorbent and a cold inert solid in the same cell are at one temperature.
- A catalyst in the blend releases the heat of a [reaction](reactions.md) at that one solid temperature ([Energy Balance](energy-balance.md#heat-of-reaction)).

These assumptions are accurate for a well-mixed bed of particles of similar size. For a diluent whose heat must cross a poor contact, the model can give too much temperature damping.

## Mixture or thin alternating layers

Use a **mixture** when all these conditions are true:

- the solids are mixed at the particle scale.
- one particle size describes the packing.
- you want the average behaviour (a blended bed, or beads mixed through a bed).

Use **separate layers** (one composition for each layer, stacked along $z$) when one of these conditions is true:

- the solids are in separate regions.
- the solids have different particle sizes, bed voidages or pressure-drop behaviour.
- the axial arrangement is the question (a guard layer, or a bed of desiccant and sorbent in layers).

Many thin alternating layers are approximately a mixture only when each layer has a few cells and the cost of the extra interfaces is acceptable. Thin layers do not make a pair of layers have one temperature or one gas. Thus, for a well-mixed bed, the mixture is simpler and it costs less.

## Results for each solid

The solver log always holds the aggregate series, for example `CarbonDioxide Adsorbed Concentration`. The aggregate is a **sum over the solids weighted by mass**, $\sum_k w_k\, q_{i,k}$, per kg of solid in the layer. For a layer of one solid, it is the loading of that solid.

When a layer holds more than one solid, the log also holds the series of each solid, in mol per kg of that solid: `<component> Adsorbed Concentration (<adsorbent>)`. The log has the same per-solid series for the equilibrium loading, the mass-transfer coefficient and, with a dual-rate model, the loading of the slow sites. `skarstrom.per_adsorbent_variables()` gives the list. In a cell that does not hold the solid, its series is 0.

```python
result = sim.run(cycles=1)
sim.series_adsorbents()      # [{'id': 1, 'label': 'Activated Carbon', 'logged': True}, {'id': 2, 'label': 'Glass beads', ...}]
total = sim.series("adsorbed_concentration", "CarbonDioxide", z=0.1)                          # sum weighted by mass
carbon = sim.series("adsorbed_concentration", "CarbonDioxide", z=0.1, adsorbent="Activated Carbon")
beads = sim.series("adsorbed_concentration", "CarbonDioxide", z=0.1, adsorbent="Glass beads")  # all 0: inert
print(carbon.values[-1], 0.7 * carbon.values[-1], total.values[-1], beads.values[-1])
```

The `adsorbent` argument takes one of these values:

- a label from `sim.series_adsorbents()`: the name, with ` #<id>` added when two adsorbents have the same name.
- a deck ID.
- an adsorbent object, for example `sim.adsorbents["Glass beads"]`.

`sim.profile(..., adsorbent=)` accepts the same values. For a bed without a mixed layer, the engine logs nothing more, and it reads the per-solid series from the aggregate. `skarstrom.series_manifest()` lists each bed series variable, its log-name pattern, its unit, and whether the engine also logs it for each adsorbent.

```python
import skarstrom
per = [v["adsorbent_name"] for v in skarstrom.series_manifest()["variables"] if v["per_adsorbent"]]
print(per[0])
```

The CLI option `--csv out/` writes one file for each series into `out/logs/`. The per-solid files have the log name, for example `CarbonDioxide_Adsorbed_Concentration__Activated_Carbon_.csv` and `CarbonDioxide_Adsorbed_Concentration__Glass_beads_.csv`.

## Setting a composition

In Python, give the composition when you make the layer, or replace it on an existing layer. Give the adsorbents by name, ID or object. A fraction is a number or an expression.

```python
beads = sim.adsorbents["Glass beads"]
layer = sim.layers[0]
print(dict(layer.composition))                          # adsorbent name -> mass fraction
layer.set_composition({"Activated Carbon": 0.5, "Glass beads": 0.5})
print(sim.get("layer[1].mass_fraction[2]"))             # the same value by its registry path
sim["layer[1].mass_fraction[2]"] = 0.3                  # one fraction: set the others to match before running
sim["layer[1].mass_fraction[1]"] = 0.7
```

When you make the layer, `sim.add_layer("Bed", composition={"13X": 0.7, "Beads": 0.3}, ...)` does the same. For a sweep, write the fractions as expressions of one variable, so that they sum to 1 for each value:

```python
sim.add_variable("w_carbon", 0.7, category="dimensionless")
layer.set_composition({"Activated Carbon": "w_carbon", "Glass beads": "1 - w_carbon"})
sim["variable[w_carbon]"] = 0.6
```

On the command line, each fraction is the registry path `layer[<layer ID>].mass_fraction[<adsorbent ID>]`. Give one `--set` for each solid. The fractions must sum to 1 when the run starts.

```bash
skarstrom examples run Illustrative_Diluted_Bed -q --json --set "layer[1].mass_fraction[1]=0.5" --set "layer[1].mass_fraction[2]=0.5"
```

## Example deck

`Illustrative_Diluted_Bed` is the [Ward 2022](examples.md) 100 ccm CO₂/He breakthrough on activated carbon. In this deck, 30 % glass beads by mass dilute the adsorbent in a single mixed layer. The other bed values are the values of the paper.

- The deck does not use the calibration of the `Ward2022_*` decks. It uses an ambient temperature of 291.4 K, $q_{s,2}$ = 6.04 mol/kg, and the dispersion and inside heat transfer coefficient of the paper.
- The deck is not a validated reproduction. The density (2500 kg m⁻³), heat capacity (840 J kg⁻¹ K⁻¹) and conductivity (1.0 W m⁻¹ K⁻¹) of the beads are nominal values for soda-lime glass.
- The run takes approximately one second.

Results:

- The carbon holds the same loading per kg as in the deck without dilution. The aggregate loading is 0.7 times as large.
- The beads hold no loading.
- The breakthrough comes earlier, because the bed holds 12 % less carbon per bed volume.
