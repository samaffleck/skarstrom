# Heatless Air Dryer

!!! note "New in 0.31"
    The example deck `Illustrative_Heatless_Dryer` and the script `examples/illustrative_heatless_dryer.py`.

This page describes the example deck `Illustrative_Heatless_Dryer` and gives a study of its purge ratio. The deck is a heatless twin-tower air dryer: a pressure swing cycle with two beds of activated alumina and no heater (the Skarstrom cycle). Read [Connecting Beds](connecting-beds.md) and [Drying KPIs](performance-metrics.md#drying-kpis) first.

!!! warning "Illustrative, not a validation"
    The deck does not reproduce an experiment or a published simulation. Its water isotherm is from one paper, its design values are from a second paper, and its mass-transfer coefficient is an estimate. Do not use its dew points as a prediction for a real dryer.

## Run the deck

<!-- long: 54 cycles to CSS -->
```python
import skarstrom

sim = skarstrom.examples.Illustrative_Heatless_Dryer.load()
result = sim.run()
k = sim.kpis(cycle=-1)[0]                 # the dry gas, Nitrogen
print(result.status, result.healthy)
print(k.product_water_ppmv)               # ppmv of water in the product of the cycle
print(k.product_dew_point - 273.15)       # frost point at the line pressure [°C]
print(k.product_dew_point_atm - 273.15)   # frost point at 1 atm [°C]
print(k.recovery)                         # dry air delivered / dry air fed
```

The start state has 200 ppmv of water in the gas. The run gets to cyclic steady state (CSS) in 54 cycles, in about 12 s on one core. It gives no run-health warning. The deck uses the Anderson [acceleration](cyclic-steady-state.md#accelerating-the-approach-to-css) of CSS, because the water profile settles slowly. Without it, the run takes 172 cycles.

## The cycle

The engine solves one tower. The [connections](connecting-beds.md) give it the gas of the other tower, which does the same cycle half a cycle later. Thus the adsorption has three parts, one for each step of the other tower.

| Step | Time [s] | Bottom (feed end) | Top (product end) | Other tower |
|---|---|---|---|---|
| Adsorption 1 | 30 | Humid air in | Dry air out | Blowdown |
| Adsorption 2 | 240 | Humid air in | Dry air out, and the purge supply | Purge |
| Adsorption 3 | 30 | Humid air in | Dry air out, and the pressurisation supply | Pressurisation |
| Blowdown | 30 | Out, to 1 bar | Closed | Adsorption 1 |
| Purge | 240 | Out, at 1 bar | Dry air in, from Adsorption 2 | Adsorption 2 |
| Pressurisation | 30 | Closed | Dry air in to 7 bar, from Adsorption 3 | Adsorption 3 |

The user variables of the deck set the design:

| Variable | Meaning | Value |
|---|---|---|
| `purge_ratio` | Volumetric purge-to-feed ratio | 2 |
| `v_feed` | Superficial velocity of the feed | 0.25 m s⁻¹ |
| `P_feed`, `P_purge` | Pressure of the product line and of the purge | 7 bar, 1 bar |
| `t_blowdown`, `t_purge`, `t_pressurisation` | Step times, also of the three adsorption steps | 30 s, 240 s, 30 s |

The purge ratio is $\alpha = v_\text{purge} / v_\text{feed}$. Each velocity is at the pressure of its own flow. The purge thus takes a fraction of about $\alpha\thinspace P_\text{purge} / P_\text{feed}$ of the feed moles while it flows.

## Sources and assumptions

| Item | Value | Source |
|---|---|---|
| Bed radius, feed velocity, purge ratio | 0.1 m, 0.25 m s⁻¹, 2 | Chihara and Suzuki (1983a), Table 1: a simulation of an air dryer with activated alumina at 5.07 bar and 30 °C |
| Half-cycle | 5 min | Chihara and Suzuki (1983a), Table 2: 9 min (case 1) and 4.5 min (case 5) |
| Range of the purge ratio | 1 to 2.5 | Chihara and Suzuki (1983a): 1 to 2. Chihara and Suzuki (1983b), Table 1, experiments on silica gel: 0.75 to 2.1 |
| Bed length | 1.5 m | A choice. The paper has 1 m |
| Feed | 7 bar, 35 °C, 60 % relative humidity (4825 ppmv of water) | A choice: air from a cooler and water separator at about 26 °C |
| Water isotherm, heat of adsorption, density | `toth_ad`, 46.17 kJ mol⁻¹, 1315.7 kg m⁻³ | The library entry [activated alumina](adsorbent-library.md), Santos et al. (2026) |
| Solid heat capacity | 1260 J kg⁻¹ K⁻¹ | Chihara and Suzuki (1983a), Table 1. The value of the library entry is an engine default |
| Bead diameter | 2 mm | A choice, in the range of the 5 to 10 mesh beads of Chihara and Suzuki (1983b) |
| Water rate | LDF, preset `macropore_capacity` | A Glueckauf estimate (below) |
| Wall, heat transfer to the wall and the room | 4 mm of steel, 40 and 10 W m⁻² K⁻¹ | Estimates |

- **Chihara and Suzuki (1983a):** "Simulation of nonisothermal pressure swing adsorption", *J. Chem. Eng. Japan* 16, 53–61, [doi:10.1252/jcej.16.53](https://doi.org/10.1252/jcej.16.53).
- **Chihara and Suzuki (1983b):** "Air drying by pressure swing adsorption", *J. Chem. Eng. Japan* 16, 293–299, [doi:10.1252/jcej.16.293](https://doi.org/10.1252/jcej.16.293).

**Dry air is nitrogen.** The library entry has data for water and hydrogen only. The deck thus has no O₂, and N₂ does not adsorb. The adsorption of air on the alumina would change the blowdown and pressurisation losses a little.

**The mass-transfer coefficient is an estimate.** Santos et al. give no coefficient. The deck uses the Glueckauf form for diffusion in the macropores ([Kinetic Models](kinetic-models.md#presets)):

$$
k = \frac{15\thinspace \varepsilon_p D_m}{\tau\thinspace r_p^2\thinspace K}, \qquad K = \varepsilon_p + \frac{\rho_p\thinspace q^*}{c}
$$

- The engine calculates the molecular diffusivity $D_m$. It changes as $1/P$, so the purge step is faster than the adsorption step. The tortuosity (3) and the macropore void fraction (0.35) are estimates.
- At the feed end of the bed at CSS, this gives about 9 × 10⁻⁴ s⁻¹ at 7 bar and 4 × 10⁻³ s⁻¹ at 1 bar.
- Chihara and Suzuki (1983a, Table 1) use $K_s a_v$ = 0.2 kg m⁻³ s⁻¹ at 5.07 bar and 1.0 at 1.01 bar. Divided by their bed density of 720 kg m⁻³, this is 2.8 × 10⁻⁴ and 1.4 × 10⁻³ s⁻¹: about a third of the values of this deck. Chihara and Suzuki (1983b) needed coefficients two to three times those of a batch measurement to agree with their silica gel dryer.
- The product dew point is sensitive to this coefficient. Fit it to measured data before you use the deck for a design.

**The dry end is an extrapolation.** The measured isotherm points do not reach the ppm range ([limits of the alumina parameters](isotherms.md)).

**No condensation.** The purge cools the feed end of the bed to about 28 °C. Feed air that is saturated at 35 °C passes its saturation pressure there, and the [`SUPERSATURATION`](run-health.md#supersaturation) warning fires. To model such a feed, switch on a [condensation model](mass-balance.md#condensation-on-the-solid-liquid-hold-up).

## Purge ratio and dew point

The purge ratio is the main design choice of a heatless dryer. More purge gives a drier product and delivers less air. Each row is the deck with a different `purge_ratio`, run to CSS. The row in bold is the deck.

<!-- BEGIN study table: written by --write-docs -->
| Purge ratio [-] | Purge, % of the feed | Dry air delivered, % of the feed | Product water [ppmv] | Frost or dew point at line pressure [°C] | Highest in the cycle [°C] | Frost point at 1 atm [°C] |
|---|---|---|---|---|---|---|
| 1 | 11.4 | 87.5 | 991 | 1.8 | 4.0 | −20.3 |
| 1.25 | 14.2 | 84.7 | 391 | −9.3 | −8.1 | −29.6 |
| 1.5 | 17.1 | 81.8 | 162 | −19.0 | −18.1 | −37.8 |
| 1.75 | 19.9 | 79.0 | 73 | −27.1 | −26.4 | −44.8 |
| **2** | **22.7** | **76.1** | **35.5** | **−34.0** | **−33.4** | **−50.7** |
| 2.5 | 28.4 | 70.4 | 10.7 | −44.7 | −44.2 | −60.0 |
<!-- END study table -->

![Product frost point and delivered dry air against the purge ratio](assets/heatless-dryer/purge-ratio-light.svg#only-light)
![Product frost point and delivered dry air against the purge ratio](assets/heatless-dryer/purge-ratio-dark.svg#only-dark)

- **Columns.** The ppmv and the two dew points are those of the mixed product of the cycle (`product_water_ppmv`, `product_dew_point`, `product_dew_point_atm`). The highest dew point is `dew_point_max`, at line pressure. Below 0 °C, the value is the frost point.
- **Air that is not delivered.** It is the purge and the gas that pressurises the tower, which the blowdown releases. The second part is about 1 % of the feed.
- **Solver grid.** The deck has 30 cells. With 60 cells, the frost point at line pressure changes by about 0.2 °C.

To make the table and the plot again:

<!-- no-run: six runs to CSS, and it writes this page -->
```bash
python examples/illustrative_heatless_dryer.py --study --write-docs
```

To change the purge ratio of the deck:

```bash
skarstrom examples run Illustrative_Heatless_Dryer --cycles 2 --set "variable[purge_ratio]=1.5" --json -q
```
