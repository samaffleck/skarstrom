## Wall Energy Balance

This page gives the energy balance of the column wall: the governing equation, the liquid film on the inner wall, the conditions at the wall ends, the heating medium (jacket and internal heat exchanger) and the wall materials. Read [Energy Balance](energy-balance.md) first. The bed side of each exchange is on that page.

The wall is a separate thermal body with its own temperature $T_w(z,t)$. It stores heat and conducts it along the column. It exchanges heat with the bed on the inner face and with the surroundings on the outer face. The code is:

| Item | Location |
|---|---|
| Wall residual | `UpdateWallTemperature` in `core/src/equations/adsorbent_equations.cpp` |
| Wall data and material presets | `core/include/adsim/objects/wall.h` |
| End conditions | `core/src/equations/wall_temperature_boundary_condition.cpp` |
| Medium coefficient on the outer face | `UpdateExternalHeatTransferCoefficient` in `adsorbent_equations.cpp` |
| Logged medium duty | `HeatingMediumHeatFlow` in `core/src/solver/log.cpp` |

### Governing equation

All terms are per unit volume of wall. An annular wall of inner diameter $d_i$ and outer diameter $d_o$ has, for a slice of length $\Delta z$:

- the volume $\tfrac{\pi}{4}(d_o^2 - d_i^2)\thinspace \Delta z$;
- the inner area $\pi d_i \Delta z$;
- the outer area $\pi d_o \Delta z$.

With local thermal equilibrium (LTE) in the bed, the balance is

$$
\rho_w C_{p,w}\frac{\partial T_w}{\partial t}
= k_w\frac{\partial^2 T_w}{\partial z^2}
{}+ \frac{4\thinspace d_i\thinspace h_i}{d_o^2 - d_i^2}\left(T - T_w\right)
{}- \frac{4\thinspace d_o\thinspace h_o}{d_o^2 - d_i^2}\left(T_w - T_{amb}\right)
$$

With local thermal non-equilibrium (LTNE), the bed side of the exchange is divided between the gas and the solid. The gas takes the share $g$:

$$
\frac{4\thinspace d_i\thinspace h_i}{d_o^2 - d_i^2}\Big[g\left(T - T_w\right) + \left(1-g\right)\left(T_s - T_w\right)\Big]
$$

- In a packed bed, $g = \varepsilon_b$ (in proportion to the bed voidage).
- In a structured layer (monolith or laminate), $g = 0$. The gas flows in channels whose walls touch the column wall, so all of the exchange goes through the solid.
- The gas and solid equations of the [energy balance](energy-balance.md#local-thermal-non-equilibrium-ltne) have the bed side of the same split.

The bed [energy balance](energy-balance.md) has the same exchange with the opposite sign, as $\tfrac{4 h_i}{d_i}(T - T_w)$ per unit bed volume. The two terms are the same heat flow through the same area. Thus the heat that the wall absorbs is equal to the heat that the bed loses.

| Symbol           | Description                                             | Unit           | Parameter path (bounds) |
|------------------|---------------------------------------------------------|----------------|-----------------|
| $T_w$            | Wall temperature                                        | K              | initial value: `initial.wall_temperature` (200 to 800 K) |
| $T$, $T_s$       | Gas temperature of the bed (and, in LTNE, the solid temperature) | K     | – |
| $T_{amb}$        | Ambient temperature                                     | K              | `bed.ambient_temperature` (273 to 373 K) |
| $\rho_w$         | Wall density                                            | kg m⁻³         | `wall.density` (1000 to 10 000) |
| $C_{p,w}$        | Wall heat capacity                                      | J kg⁻¹ K⁻¹     | `wall.heat_capacity` (100 to 2000) |
| $k_w$            | Axial thermal conductivity of the wall                  | W m⁻¹ K⁻¹      | `wall.thermal_conductivity` (0.1 to 100) |
| $t_w$            | Wall thickness                                          | m              | `wall.thickness` (0.001 to 0.1), or calculated from a design pressure ([Wall Design](wall-design.md)) |
| $d_i$            | Inner diameter: the column diameter                     | m              | bed geometry |
| $d_o$            | Outer diameter, $d_i + 2\thinspace t_w$                 | m              | – |
| $h_i$            | Bed-to-wall (internal) heat transfer coefficient        | W m⁻² K⁻¹      | internal heat transfer model of the layer |
| $h_o$            | Wall-to-ambient (external) heat transfer coefficient    | W m⁻² K⁻¹      | external heat transfer model of the layer |
| $\varepsilon_b$  | Bed voidage                                             | –              | `layer[ID].bed_void_fraction` |
| $g$              | Gas share of the wall exchange under LTNE: $\varepsilon_b$ packed, 0 structured | – | layer kind |

Notes:

- **Non-circular columns.** For a square or rectangular column, $d_i$ is the hydraulic diameter of the cross-section and $d_o = d_i + 2\thinspace t_w$. The wall terms keep the form above. Per unit length of column, the bed-side term $\tfrac{4 h_i}{d_i}(T - T_w)$ times the cross-section area is the true perimeter of the cross-section times $h_i (T - T_w)$. The logged [medium duty](#medium-duty) uses the outer area $\pi d_o \Delta z$. This area is exact for a circular column only.
- **Tapered columns.** *New in 0.30.* In a [tapered bed](deck-file-format.md#tapered-bed-shape-version-7), $d_i$ of a cell is the diameter of its mean area, and $d_o = d_i + 2\thinspace t_w$. The inner area, the outer area and the volume of the wall of the cell are multiplied by the slant $\sqrt{1 + ((D_t - D_b)/(2L))^2}$ of the cone. The conduction along the wall uses the area of the wall ring at each face.
- **Coefficients.** $h_i$ and $h_o$ are constants, or they come from the [transport correlations](transport-correlations.md#internal-heat-transfer-coefficient). The engine calculates them in each cell of the layer. The kinds are:
    - internal: `constant`, `dixon`, `leva`, `li_finlayson`, `martin_nilles` (all except `constant` are for packed layers only);
    - external: `constant`, `churchill_bernstein`, `churchill_chu_vertical`, `churchill_chu_horizontal`, `yang_vertical_cylinder`, `mixed_convection_vertical`, `mixed_convection_horizontal`. `holman` is [legacy](transport-correlations.md#holman-2008): use `churchill_bernstein`.
- **Void regions.** In a [void region](getting-started.md), $h_i$ and $h_o$ are zero. The wall there exchanges no heat with the gas or the surroundings. It only conducts along the column.
- **Adiabatic or decoupled wall.** $h_o = 0$ makes the column adiabatic to the surroundings. $h_i = 0$ removes all coupling between the wall and the bed.
- **Axial conduction.** The engine discretises it with central differences on the same cells as the bed. Each face has one flux: the two half cells in series over the distance between the cell centres ([Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes)). Thus heat is conserved along the wall also where the cell width changes (a layer interface, a void region).
- **Thin wall.** The engine puts a small lower limit on $d_o^2 - d_i^2$ (`constants::kMinDenomWallArea`). Thus a wall of almost zero thickness does not give a division by zero. The limit has no effect for a physical wall.
- **Isothermal run.** In an [isothermal run](energy-balance.md#isothermal-mode), the wall stays at the isothermal temperature and the engine does not solve this equation.

### Radial annulus beds

!!! note "New in 0.30"
    The bed shape `radial_annulus`.

The wall of a [radial annulus bed](deck-file-format.md#radial-annulus-bed-shape-version-8) is its outer shell. The shell has one temperature. It exchanges heat with the outermost cell of the packing only.

| Quantity | Value |
|---|---|
| $d_i$, $d_o$ | $2 r_o$, $2(r_o + t_w)$ |
| Inner area, outer area | $2\pi r_o H$, $2\pi (r_o + t_w) H$ |
| Wall volume | $\pi\left((r_o + t_w)^2 - r_o^2\right) H$ |

- The outermost cell is the first cell of an `inward` bed and the last cell of an `outward` bed.
- In all other cells, $h_i$ and $h_o$ are 0. These cells have no wall. There is no conduction along the wall.
- The engine uses the heat transfer models of the outermost layer. The models of the other layers have no effect.
- $h_i$ must be `constant`. It is an overall coefficient: it includes the gas gap and the screen between the packing and the shell.
- All the kinds of $h_o$ apply. Their height is $H$ and their diameter is $d_o$. A [heating medium](#medium-duty) on the outer face applies to the shell.
- $h_o = 0$ makes the vessel adiabatic to the surroundings.
- When a void region is between the packing and the shell, the shell exchanges heat with the packing, not with the gas in the void region.
- The heat loss uses the mean temperature of the outermost cell. Thus it changes with the cell size where the temperature gradient there is steep.
- Heat loss through the two heads and the heat capacity of the screens are not in the model.
- In the results, the series `wall_temperature` is the temperature of the shell at each location. The profile `wall_temperature` has this value in the outermost cell and NaN in the other cells.

### Liquid film on the inner wall

!!! note "New in 0.19"
    The heat of the wall liquid film.

A component can condense on the wall ([Condensation on the wall](mass-balance.md#condensation-on-the-wall)). The film then releases its heat of condensation on the inner face of the wall. It also adds its heat capacity to the wall. Per unit volume of wall, with the same area factor as the inner exchange:

$$
\left(\rho_w C_{p,w} + \frac{4\thinspace d_i}{d_o^2 - d_i^2}\,L_w C_{p,L}\right)\frac{\partial T_w}{\partial t}
= \dots + \frac{4\thinspace d_i}{d_o^2 - d_i^2}\left[\Delta h_v(T_w) + \int_{T_w}^{T} C_{p,v}\,dT\right]\frac{\partial L_w}{\partial t}
$$

| Symbol | Description | Unit |
|--------|-------------|------|
| $L_w$ | Liquid film on the inner wall, per m² of wall | mol m⁻² |
| $C_{p,L}$ | Heat capacity of the saturated liquid at $T_w$ ([liquid properties](equation-of-state.md#liquid-properties-and-latent-heat)) | J mol⁻¹ K⁻¹ |
| $\Delta h_v$ | Latent heat of vaporisation at $T_w$ | J mol⁻¹ |
| $C_{p,v}$ | Molar heat capacity of the vapour: the gas heat capacity of the [energy balance](energy-balance.md) (ideal-gas $C_{p0}(T)$, or the constant value) | J mol⁻¹ K⁻¹ |

- The dots are the terms of the governing equation above.
- $\Delta h_v(T_w) = R T_w^2\,\mathrm{d}\ln p_{sat}/\mathrm{d}T$ is the latent heat on the vapour-pressure curve that sets the saturation (Clausius–Clapeyron, `LatentHeatOfVaporisation` in `adsim/objects/liquid_properties.h`). Thus the condensation equilibrium and its heat agree.
- The integral is the sensible heat of the vapour between the gas temperature $T$, at which it leaves the gas, and the wall temperature, at which it condenses.
- The gas side needs no more terms. The gas energy balance is in temperature form, and a sink at the gas temperature does not change it.
- Thus the energy of the gas, the solid, the wall and the film is conserved. The film is a liquid of enthalpy $h_v(T_w) - \Delta h_v(T_w)$. The verification test `test_wall_liquid_film.cpp` checks this to $2\times10^{-3}$ of the latent heat.
- Evaporation is the same term with $\partial L_w/\partial t < 0$. It makes the wall colder.
- Above the critical temperature, the film releases no latent heat.
- In an [isothermal run](energy-balance.md#isothermal-mode), the film continues to take and give back moles at the isothermal temperature. There is no wall energy balance.

### Boundary conditions at the column ends

The wall has two ends, at $z = 0$ and $z = L$. The wall temperature boundary condition sets what occurs there (Python: `sim.wall.set_boundary("zero_flux")`, or `sim.wall.set_boundary("fixed", fixed_temperature=T)`):

| Kind | Condition | Implementation |
|---|---|---|
| `zero_flux` (default) | No heat goes out through the wall ends: $\partial T_w/\partial z = 0$ at $z = 0$ and $z = L$ | Each ghost cell is equal to its end cell. |
| `fixed` | The wall temperature at the two ends is $T_{w,bc}$ (`wall.fixed_temperature`, 273 to 473 K) | The mean of the end cell and its ghost cell is $T_{w,bc}$. |

$$
\text{Zero flux: } \left.\frac{\partial T_w}{\partial z}\right|_{z=0,\thinspace L} = 0
\qquad\qquad
\text{Fixed: } \left.T_w\right|_{z=0,\thinspace L} = T_{w,bc}
$$

Use `fixed` when a large mass of pipework or a temperature-controlled jacket holds the column flanges at a known temperature. This condition is for the ends of the wall only. The heat loss through the side of the column comes from $h_o$ and $T_{amb}$. During a step that has a [heating medium](#heating-medium-jacket), it comes from the medium.

### Heating medium (jacket)

A temperature swing or direct air capture column often has a jacket with a fluid around it (steam, hot oil or cooling water). The fluid heats and cools the column. Each step can have such a **heating medium** on the outer face of the wall. While the step runs, the outer-face term of the wall balance becomes

$$
-\frac{4\thinspace d_o\thinspace h_m}{d_o^2 - d_i^2}\left(T_w - T_m(t)\right)
$$

Thus the heat transfer coefficient $h_m$ of the medium replaces the $h_o$ of all layers. The medium temperature $T_m$ replaces $T_{amb}$. This applies over the full length of the column: there is one jacket for each bed. A [void region](getting-started.md) continues to exchange no heat. Heat gets to the bed through the wall. Thus the heat capacity of the wall and $h_i$ set how fast the bed follows the medium.

| Symbol  | Description | Unit | Parameter path (bounds) |
|---------|-------------|------|----------------|
| –       | The step has a medium (off by default) | – | `step[ID].medium.enabled` |
| $T_m$   | Medium temperature: a constant, or a ramp over the step | K | `step[ID].medium.temperature` (200 to 773 K); for a ramp, `.temperature_linear_start`, `_end`, `_time`, ... |
| $h_m$   | Heat transfer coefficient from the medium to the outer surface of the wall | W m⁻² K⁻¹ | `step[ID].medium.heat_transfer_coefficient` (0 to 5000) |

- $T_m$ takes the same profiles as an [inlet temperature](boundary-conditions.md#inlet-temperature-profile): constant, linear, exponential, log-linear or double exponential. $t$ is the time since the start of the step.
- The engine sets the medium temperature. It does not solve it: the medium has no energy balance. Thus the jacket operates as if its flow were large enough to hold $T_m$.
- A step without a medium keeps the ambient exchange. This is the default, and it applies to all decks saved before media existed.
- Each step has its own medium. Thus a heating step and a cooling step can use different fluids. A step without a medium goes back to $h_o$ and $T_{amb}$.
- The logged *External Heat Transfer Coefficient* shows $h_m$ during a step with a medium.
- $h_m = 0$ makes the step adiabatic to the outside, whatever the $h_o$ of the layers.
- All values are registry parameters. Thus you can set them from the command line (`--set "step[Heat].medium.enabled=true"`), sweep them, optimise them and use them in [sensitivity studies](sensitivity.md).
- In Python, use `sim.steps["Heat"].set_heating_medium(393.15, heat_transfer_coefficient=100)`, or the path: `sim["step[Heat].medium.temperature"] = 393.15`. `set_heating_medium` also accepts a profile (`sk.linear(...)`, `sk.exponential(...)`, `sk.log_linear(...)`, `sk.double_exponential(...)`) and `enabled=False`.

#### Internal heat exchanger

The same medium can also flow through an internal heat exchanger: tubes or plates in the packing that heat or cool the bed directly, not through the wall. In each bed cell, the exchanger adds a volumetric source to the [energy balance](energy-balance.md) of the bed:

$$
q_x = a_x\thinspace h_x\left(T_m(t) - T\right) \quad \left[\text{W m}^{-3}\right]
$$

| Symbol  | Description | Unit | Parameter path (bounds) |
|---------|-------------|------|----------------|
| $a_x$   | Heat-transfer area of the exchanger per bed volume (0, the default, turns it off) | m² m⁻³ | `step[ID].medium.exchanger_area_per_volume` (0 to 500) |
| $h_x$   | Heat transfer coefficient of the exchanger | W m⁻² K⁻¹ | `step[ID].medium.exchanger_heat_transfer_coefficient` (0 to 5000) |
| $T_m$   | Medium temperature, the same as for the jacket | K | `step[ID].medium.temperature` |

- **LTNE.** The exchanger heat is divided as for the wall exchange. The gas takes the share $g$, $g\thinspace a_x h_x (T_m - T)$. The solid takes the rest, $(1-g)\thinspace a_x h_x (T_m - T_s)$. In a packed layer $g = \varepsilon_b$. In a structured layer (monolith, laminate) $g = 0$: the tubes or plates of the exchanger are part of the channel walls, or bonded to them. Thus all of its heat goes into the solid, as all of the column-wall flux does. The gas then gets that heat only through the channel walls.
- **Void region.** There is no exchanger in a void region.
- **Medium required.** The exchanger needs the medium of the step to be enabled. It operates together with the jacket. For an exchanger without a jacket, set $h_m = 0$. The wall is then adiabatic on the outside during the step.
- **Volume.** The exchanger models only the heat transfer, not the volume of its tubes. If this volume is important, make the bed voidage or the bed volume smaller yourself.

#### Medium duty

For each step, the solver logs the heat that the medium gives to the column and the heat that it takes back, integrated over the step. For the jacket:

$$
Q_{m,\text{in}} = \int_{\text{step}} \sum_i \max\left(0,\thinspace q_i\right) dt,
\qquad
Q_{m,\text{out}} = \int_{\text{step}} \sum_i \max\left(0,\thinspace -q_i\right) dt,
\qquad
q_i = \pi\thinspace d_o\thinspace \Delta z_i\thinspace h_m\left(T_m(t) - T_{w,i}\right)
$$

- $q_i$ is the outer-face flow of cell $i$. It is the same term that the wall balance uses.
- An internal exchanger adds its flow in each bed cell, $a_x h_x \Delta V_i (T_m - T_i)$, to the same two totals, with the same split by sign. Under LTNE, $T_i$ is the $g$ / $1-g$ mix of the gas and solid temperatures: $\varepsilon_b$ / $1-\varepsilon_b$ in a packed layer, the solid temperature only in a structured layer.
- The integral uses the trapezoidal rule over all logged points of the step: each accepted solver step and each fill-in point. The engine adds to it as it writes the log. Thus if you keep fewer stored rows, the value does not change.
- The two values are zero for a step without a medium and in an isothermal run.

Where to read the values:

- C++: `StepHeatDuty::medium_heat_in` and `medium_heat_out` [J] (`adsim/solver/log.h`), on the log of each step (`EquationLog::GetLog(cycle, step).heat_duty`). The same struct has the `heating_power` and `cooling_power` of the energy sources, so you can read the two contributions separately. `exchanger_heat_in` and `exchanger_heat_out` hold the share of the internal exchanger.
- KPIs: the thermal-energy and cooling-duty KPIs (total and per step) add $Q_{m,\text{in}}$ to the heat supplied and $Q_{m,\text{out}}$ to the heat removed. `CalculateStepThermalDuty` (`adsim/solver/kpis.h`) also gives the share of the medium (`medium_heating`, `medium_cooling`).

For a closed bed with insulated wall ends, $Q_{m,\text{in}} - Q_{m,\text{out}}$ is equal to the change of the internal energy of the bed and the wall over the step. The tests `HeatingMediumDutyTest.LoggedDutyClosesTheEnergyBalance` (jacket) and `HeatingMediumDutyTest.ExchangerDutyClosesTheEnergyBalance` (exchanger alone, and with the jacket) check this. The measured difference is less than $10^{-4}$ of the change.

#### Verification

`core/test/validation/test_heating_medium_analytic.cpp` compares the heat-up by a medium at constant $T_m$ with closed-form solutions. Each case uses a closed bed without adsorption and with insulated wall ends. Thus all cells obey the same linear equations. The comparison covers the full step.

| Case | Model | Exact solution | Measured error (of $T_m - T_0$) |
|------|-------|----------------|---------------------------------|
| Jacket heats the wall only ($h_i = 0$) | $\rho_w C_{p,w}\thinspace \dot T_w = K_o (T_m - T_w)$, $K_o = \frac{4 d_o h_m}{d_o^2 - d_i^2}$ | exponential approach to $T_m$, time constant $\rho_w C_{p,w}/K_o$ | $5\times10^{-6}$ |
| Jacket heats wall and bed | wall as above plus $K_i (T - T_w)$, $K_i = \frac{4 d_i h_i}{d_o^2 - d_i^2}$; bed $C_b \dot T = \frac{4 h_i}{d_i}(T_w - T)$ | $2\times2$ matrix exponential | $5\times10^{-7}$ |
| Internal exchanger heats the bed only | $C_b \dot T = a_x h_x (T_m - T)$ | exponential, time constant $C_b/(a_x h_x)$ | $8\times10^{-8}$ |

$C_b = \varepsilon_t C c_v + \rho_b C_{p,s}$ is the heat capacity of the bed per volume at constant volume. $C$ is the molar gas concentration and $c_v$ is its molar heat capacity at constant volume. The test cases use $\varepsilon_p = 0$, so $\varepsilon_t = \varepsilon_b$. In a closed bed, the work term $\varepsilon_t\thinspace\partial P/\partial t$ of the energy balance changes the gas $c_p$ into $c_v$.

### Wall materials

A preset **material** sets the density, the heat capacity and the thermal conductivity of the wall. These three values are then read-only. The `custom` material lets you set all three. In Python, use `sim.wall.set_material("ss316l")`. The presets are reference values at approximately 20 °C (`GetWallMaterialProperties` in `wall.h`; the source comment cites the ASM Handbook, ASME B31.3 and MatWeb):

| Material | Builder kind | Density [kg m⁻³] | Heat capacity [J kg⁻¹ K⁻¹] | Thermal conductivity [W m⁻¹ K⁻¹] |
|---|---|---|---|---|
| SS316L | `ss316l` | 7990 | 500 | 16.3 |
| SS304 | `ss304` | 7900 | 500 | 16.2 |
| SS304L | `ss304l` | 7900 | 500 | 16.2 |
| Carbon Steel (A106) | `carbon_steel_a106` | 7850 | 490 | 51.9 |
| Carbon Steel (A53) | `carbon_steel_a53` | 7850 | 490 | 51.9 |
| Hastelloy C-276 | `hastelloy_c276` | 8890 | 427 | 10.2 |
| Inconel 625 | `inconel_625` | 8440 | 410 | 9.8 |
| Aluminium 6061 | `aluminium_6061` | 2700 | 896 | 167 |
| Titanium Gr.2 | `titanium_gr2` | 4510 | 520 | 16.4 |

The heat capacity of the wall is frequently not small. For example, in the Perez (2019) laboratory column, the 3.1 mm steel wall (approximately 0.8 kg) can store approximately 400 J K⁻¹. The 162 g of zeolite in the column store approximately 150 J K⁻¹.

### Minimum wall thickness

The engine can calculate the wall thickness from a design pressure (ASME BPVC VIII-1 or ASME B31.3, with a full-vacuum buckling check). Refer to [Wall Design and Operating Limits](wall-design.md).
