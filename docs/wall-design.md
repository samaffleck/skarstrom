# Wall Design and Operating Limits

This page describes two items. The first item is the minimum wall thickness of a cylindrical column from a design code. The second item is the operating-limit warnings that the solver gives at the end of a run. Read [Wall Energy Balance](wall-energy-balance.md) first for the wall material and the wall properties.

| Item | Source file and function |
|---|---|
| Wall thickness from a design code | `core/include/adsim/objects/wall_design.h`: `DesignWall`, `DesignBedWall`, `AllowableExternalPressure`, `MaxAllowableInternalPressure` |
| Design fields of the wall, yield strength | `core/include/adsim/objects/wall.h`: `BedWall`, `YieldStrengthLowerBound` |
| Run checks | `core/include/adsim/solver/operating_limits.h`: `CheckOperatingLimits` |

!!! warning "Preliminary sizing"
    The calculation is for preliminary sizing only. It does not replace a design to the edition of the code in force, and a qualified engineer must check the design. The calculation does not include heads, nozzles, supports, stiffening rings, fatigue from pressure cycles or local loads.

## Design inputs

| Symbol | Input | Registry path | Unit | Default | Search range |
|---|---|---|---|---|---|
| – | Design code: `asme_viii_1` (ASME BPVC VIII-1, pressure vessel shell) or `asme_b31_3` (ASME B31.3, process piping, for tube and pipe columns) | `wall.design_code` | – | `asme_viii_1` | – |
| $P$ | Design pressure: the maximum internal pressure, gauge | `wall.design_pressure` | Pa | 0 | 0 to $10^7$ |
| $T_d$ | Design temperature. The engine reads the allowable stress $S$ (and, for vacuum, the elastic modulus $E_y$) at this temperature. | `wall.design_temperature` | K | 293 | 273 to 873 |
| $E$ | Weld joint efficiency: 1.0 for a seamless or fully radiographed wall, 0.85 for spot radiography, 0.70 for no radiography | `wall.weld_joint_efficiency` | – | 1.0 | 0.5 to 1.0 |
| $c$ | Corrosion allowance. The engine adds it to the thickness that the pressure needs. | `wall.corrosion_allowance` | m | 0 | 0 to 0.006 |
| – | Vacuum service: also design for full vacuum (101 325 Pa outside) | `wall.vacuum_service` | – | off | – |

Other symbols on this page:

| Symbol | Description | Unit |
|---|---|---|
| $S$ | Allowable stress of the wall material at $T_d$ (ASME II-D) | Pa |
| $S_y$ | Lower bound of the yield strength at $T_d$ | Pa |
| $E_y$ | Elastic modulus at $T_d$ | Pa |
| $d$, $d_i$ | Inside diameter of the column | m |
| $R$ | Inside radius in the corroded condition, $R = d_i/2 + c$ | m |
| $D_o$, $R_o$ | Outside diameter and outside radius | m |
| $t$ | Wall thickness | m |
| $L$ | Packed length of the column: the sum of the layer lengths | m |

Conditions and limits:

- The material is the wall material (`sim.wall.set_material(kind)`). The kinds (`skarstrom.build_kinds()["wall_material"]`) are `ss316l`, `ss304`, `ss304l`, `carbon_steel_a106`, `carbon_steel_a53`, `hastelloy_c276`, `inconel_625`, `aluminium_6061`, `titanium_gr2` and `custom`. The allowable stress $S$ comes from the ASME II-D tables of the listed materials. Thus the engine cannot size a `custom` wall.
- The formulas are for cylindrical columns only. For a `square`, `rectangle` or `tapered` bed, the design is not valid.
- *New in 0.30.* For a [`radial_annulus` bed](deck-file-format.md#radial-annulus-bed-shape-version-8), the design is for the outer shell: $d_i$ is two times the outer radius of the packing, and $L$ is `bed.height`.
- The design is **in use** when the design pressure is above 0 or vacuum service is on (`BedWall::DesignInUse`). The design checks of a run occur only when the design is in use.

How to size the wall:

1. Set the design inputs through the registry, for example `sim["wall.design_pressure"] = 5e5`.
2. Call `sim.wall_design()`. The result is a `WallDesignResult`.
3. Examine `valid`. If `valid` is false, `message` gives the reason.
4. Set the wall thickness to `required_thickness`: `sim.wall.thickness = sim.wall_design().required_thickness`. In the front end, **Column Properties → Wall → Pressure design → Calculate** does the same.

| `WallDesignResult` field | Description |
|---|---|
| `valid`, `message` | False with the reason when the engine cannot calculate the thickness |
| `notes` | The assumptions and limits of the result |
| `allowable_stress` | $S$ [Pa] |
| `internal_thickness` | The nominal thickness for the design pressure, $c$ included [m]. 0 without a design pressure. |
| `external_thickness` | The nominal thickness for full vacuum, $c$ included [m]. 0 without vacuum service. |
| `required_thickness` | The larger of the two [m] |
| `external_governs` | True when the vacuum requirement is the larger |
| `thick_shell` | True when the engine used VIII-1 Appendix 1-2 |

`DesignWall` gives `valid` false for these inputs:

- a `custom` wall material.
- an inside diameter that is not above 0.
- a joint efficiency outside (0, 1].
- a negative corrosion allowance.
- no design pressure and no vacuum service.
- a design pressure that is not below $S E$.
- a B31.3 design outside the limits of 304.1.2(b) (refer to [Internal pressure](#internal-pressure)).
- vacuum service with no layer (the length is 0), or no wall thinner than the column diameter that holds full vacuum.

## Internal pressure

**ASME BPVC VIII-1, UG-27(c)(1)** (circumferential stress):

$$
t = \frac{P R}{S E - 0.6 P} + c
$$

When $P > 0.385\,S E$ (a thick shell), the engine uses the rule of **Appendix 1-2(a)(1)**:

$$
t = R\left(\sqrt{Z} - 1\right) + c, \qquad Z = \frac{S E + P}{S E - P}
$$

**ASME B31.3, 304.1.2** eq. (3b), with the inside diameter $d$, $Y = 0.4$ and the weld strength reduction factor $W = 1$:

$$
t = \frac{P\,(d + 2c)}{2\left(S E W - P(1 - Y)\right)} + c
$$

Notes on B31.3:

- With $Y = 0.4$, this formula gives the same result as UG-27 for a thin wall.
- B31.3 has no thick-wall formula. The calculation stops when $P/(SE) > 0.385$ or when the pressure thickness $t$ (without $c$) is not below $D/6$ (304.1.2(b)). $D$ is the outside diameter.
- The engine uses the ASME II-D allowable stresses for the two codes. The Table A-1 stresses of B31.3 are equal for the austenitic steels and higher for carbon steel. Thus the result is conservative for carbon steel.
- Above 427 °C (carbon steel) or 510 °C (other materials), B31.3 requires $W < 1$. The engine does not apply it. The result gives a note.

## External pressure (vacuum service)

Under vacuum, a wall fails by buckling, not by hoop stress. Thus UG-27 with 1 atm as an internal pressure gives a wall that is much too thin. The engine calculates the allowable external pressure $P_a$ by the formula method of **ASME Code Case 2286**. This method uses the same rules as **VIII-2 4.4.5.1**, and it gives the result of UG-28 without the charts. With the corroded thickness $t$:

$$
M_x = \frac{L}{\sqrt{R_o t}}, \qquad F_{he} = 1.6\,C_h\,E_y\,\frac{t}{D_o}
$$

$$
C_h = \begin{cases}
0.55\,t/D_o & M_x \ge 2\,(D_o/t)^{0.94} \\
1.12\,M_x^{-1.058} & 13 < M_x < 2\,(D_o/t)^{0.94} \\
0.92/(M_x - 0.579) & 1.5 < M_x \le 13 \\
1 & M_x \le 1.5
\end{cases}
$$

The elastic buckling stress $F_{he}$ gives the predicted buckling stress $F_{ic}$:

| Condition | $F_{ic}$ |
|---|---|
| $F_{he}/S_y \ge 2.439$ | $S_y$ |
| $0.552 < F_{he}/S_y < 2.439$ | $0.7\,S_y\,(F_{he}/S_y)^{0.4}$ |
| $F_{he}/S_y \le 0.552$ | $F_{he}$ |

| Condition | Design factor $FS$ |
|---|---|
| $F_{ic} \le 0.55\,S_y$ | 2.0 |
| $0.55\,S_y < F_{ic} < S_y$ | $2.407 - 0.741\,F_{ic}/S_y$ |
| $F_{ic} = S_y$ | 1.667 |

Then

$$
P_a = 2\,\frac{F_{ic}}{FS}\,\frac{t}{D_o}
$$

The required thickness is the smallest nominal thickness with $P_a \ge 101\,325$ Pa. The engine finds it by bisection, and the result includes $c$. With vacuum service, the required thickness is the larger of the internal and the external requirements.

- $E_y$ is approximately the value of ASME II-D Tables TM-1, TM-2, TM-4 and TM-5 at the design temperature.
- $S_y$ is a lower bound of the yield strength at the design temperature, calculated from the allowable stress. II-D limits $S$ to $\tfrac{2}{3}S_y$, or to $0.9\,S_y$ for austenitic steels and nickel alloys. Thus $S_y \ge 1.5\,S$, or $S_y \ge S/0.9$. A lower $S_y$ gives a lower $P_a$, so the result is conservative.
- $L$ is the packed length of the column. The engine does not model the heads (UG-28 adds one third of the depth of each head) or stiffening rings.

For an SS316L column at 20 °C, full vacuum needs these thicknesses:

| Column (diameter × length) | Thickness for full vacuum | UG-27 at 1 atm internal |
|---|---|---|
| 100 mm × 1 m | 0.79 mm | 0.04 mm |
| 300 mm × 1 m | 1.50 mm | 0.13 mm |
| 300 mm × 2 m | 2.01 mm | 0.13 mm |

## Operating-limit warnings

At the end of a run that completes, the solver examines the **last logged cycle** step by step (`CheckOperatingLimits`). It logs one warning for each step and limit. Python: `sim.operating_limits(cycle=-1)`. CLI: the `warnings` field of `skarstrom run --json`.

| Limit (`OperatingWarning.limit`) | The engine gives the warning when | Checked | Switch |
|---|---|---|---|
| `design_pressure` | The highest pressure in the column (packed and void cells), less 101 325 Pa, is more than the design pressure | design in use | `settings.warn_design_pressure` |
| `vacuum` | The pressure is less than 101 325 Pa and the wall is not in vacuum service | design in use | `settings.warn_vacuum` |
| `design_temperature` | The wall temperature is more than the design temperature | design in use | `settings.warn_design_temperature` |
| `fluidisation` | The approach to fluidisation is more than 1 | always | `settings.warn_fluidisation` |
| `channel_reynolds` | The channel Reynolds number of a structured layer is more than 2000 (the laminar closures stop) | always | `settings.warn_channel_reynolds` |
| `outlet_backflow` | Gas flows back into the bed through an outlet with no connection, more than $10^{-3}$ of the cycle feed in one step | always | `settings.warn_outlet_backflow` |
| `connection_pressure` | Gas flows through a connection from the lower to the higher pressure, more than $10^{-3}$ of the cycle feed in one step | always | `settings.warn_connection_pressure` |
| `pump_stall` | The power of a pump stream at the bed-end pressure is 0 or less for more than 5 % of its step | always | `settings.warn_pump_stall` |

This page describes the first four limits. For all the switches, refer to [Warnings](solver-settings.md#warnings).

Rules of the checks:

- A pressure limit counts as passed only by more than 2 kPa, because many decks use 1 bar (1.3 kPa less than 101 325 Pa) as atmospheric pressure. A temperature limit counts as passed only by more than 0.01 K.
- The wall temperature is taken over the packed cells.
- Each warning gives the step and the cycle. The fluidisation warning also gives the height above the bottom of the bed and the time into the step at which the approach to fluidisation is largest.
- Before a run, the solver also gives a warning when the wall is thinner than its design requires (for example, after you increase the diameter), or when the engine cannot calculate the requirement (`settings.warn_wall_thickness`).

The **approach to fluidisation** is the upward pressure gradient divided by the weight of the packing less the gas:

$$
\frac{-\partial P/\partial z}{\left(\rho_b - \rho_g\right) g}
$$

| Symbol | Description | Unit |
|---|---|---|
| $\rho_b$ | Bulk density of the layer | kg m⁻³ |
| $\rho_g$ | Gas density | kg m⁻³ |
| $g$ | Acceleration of gravity | m s⁻² |

- The result variable is **Approach To Fluidisation**.
- Above 1, the pressure drop of an upward flow is more than the weight of the bed, and a bed that is not held down lifts. This occurs in feed steps that flow from the bottom, and frequently in pressurisation from the bottom or blowdown through the top, where the flow is fastest.
- The engine calculates the value on the faces between packed cells. It does not examine a face that touches a void cell, a ghost cell or a structured layer (monolith or laminate): the solid of a structured layer is fixed and cannot lift.
- Downward flow pushes the bed down and gives negative values.
- If the bed is held down (a hold-down plate or a spring), set `settings.warn_fluidisation` to off. If not, decrease the flow, make the pressure change slower, or reverse the flow direction of the step.

Each step summary in `sim.operating_limits().steps` (`StepOperatingSummary`) has these fields: `step`, `step_name`, `max_pressure`, `min_pressure` (absolute, Pa), `max_wall_temperature` (K), `max_approach_to_fluidisation`, `fluidisation_position` (m from the bottom of the bed), `fluidisation_time` (s into the step), `max_pressure_drop_per_metre`, `max_product_dew_point` (K) and `max_product_water_ppmv`.

`max_pressure_drop_per_metre` (Pa/m, *New in 0.21.*) is the largest bed pressure drop per metre over the logged times of the step:

$$
\frac{\lvert P(z_\text{last}) - P(z_\text{first})\rvert}{z_\text{last} - z_\text{first}}
$$

$z_\text{first}$ and $z_\text{last}$ are the centres of the first and the last cell of the column (packed and void cells: the end points of `sim.profile("pressure")`). This value gives no warning. The `pressure_drop` limit of the optimiser bounds it ([Operating limits and the optimisation problem](parameterisation.md#operating-limits-and-the-optimisation-problem)).

`max_product_dew_point` (at the line pressure) and `max_product_water_ppmv` (*New in 0.31.*) are the highest values of the product gas over the step, for the product endpoints of all tracked components other than water. They are `nan` for a step without a product endpoint and for a gas without water. They give no warning. The `dew_point` and `water_ppmv` limits of the optimiser bound them. Refer to [Drying KPIs](performance-metrics.md#drying-kpis).

Limits of the checks:

- The values are the values at the logged times. The checks do not see a peak between two logged points.
- The first logged point of a step is the state at the end of the step before. An extreme that a step reaches only at that point is in the step summary, but it gives no warning, because the step before reports it.
