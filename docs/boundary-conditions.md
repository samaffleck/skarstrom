# Boundary Conditions

This page gives the boundary conditions of a step. It covers the three boundary kinds, the flow direction, the stream kinds (set flow, valve and pump) and the time profiles. It also covers the valve laws, the pump models and the buffer tank. It gives the equations, the parameter paths, the defaults and the bounds. Read [Cycles and Initial Conditions](cycles.md) first. Connections between beds are on [Connecting Beds](connecting-beds.md).

Each [step](cycles.md) has two boundary conditions: one at the **Top** ($z = L$) and one at the **Bottom** ($z = 0$). The boundary condition sets whether gas enters, leaves or cannot pass at that bed end, and what drives the flow. The first choice for each end is the **boundary kind**: Pressure, Flow or Closed.

**Source files.**

| Item | File and function |
|---|---|
| Boundary kinds: Pressure, Flow, Closed (residuals, logs, checks) | `core/include/adsim/boundary_conditions/boundary_conditions.h`, `core/src/boundary_conditions/boundary_conditions.cpp` (`PressureBoundaryCondition`, `FlowBoundaryCondition`, `ClosedBoundaryCondition`) |
| Stream kinds (set flow, valve, pump), pressure cap weight, ultimate pressure and speed of a vacuum pump, pump pressure setpoint | `core/include/adsim/boundary_conditions/boundary_stream.h`, `core/src/boundary_conditions/boundary_stream.cpp` (`BoundaryStream`, `ValveBoundaryStream`, `PumpBoundaryStream`, `InflowPressureCapWeight`, `UltimatePressureFactor`, `SpeedLimitedFlow`, `PumpSetpointWeight`) |
| Flow types (velocity, volumetric, molar, mass) | `core/include/adsim/boundary_conditions/flow_boundary_value.h`, `core/src/boundary_conditions/flow_boundary_value.cpp` |
| Time profiles and their checks | `core/include/adsim/boundary_conditions/boundary_value.h` (`CheckProfileFactor`, `CheckPressureProfile`), `core/src/boundary_conditions/boundary_value.cpp` |
| Valve laws, check valve, opening ramp | `core/include/adsim/objects/valve.h`, `core/src/objects/valve.cpp` (`Valve`) |
| Compressor, vacuum pump, liquid pump, efficiency and power models | `core/include/adsim/objects/compressor.h`, `core/src/objects/compressor.cpp` |
| Buffer tank, inlet temperature and composition source | `core/include/adsim/boundary_conditions/buffer_tank_source.h`, `core/src/boundary_conditions/buffer_tank_source.cpp` (`SelectInletTemperature`, `SelectInletMoleFraction`) |
| Lines (named sources and sinks) | `core/include/adsim/boundary_conditions/line.h` (`Line`), `core/src/solver/cycle.cpp` (`Cycle::LineTargets`, `Cycle::ApplyLines`), `core/include/adsim/objects/deck_edit.h` (`AddLine`, `SetEndpointLine`, `MakeLinesFromDeck`) |
| Connection and its replay options | `core/include/adsim/boundary_conditions/connection.h`, `core/src/boundary_conditions/connection.cpp` |
| Step checks (two inlets, profile ramp times, factors) | `core/src/solver/cycle.cpp` (`Cycle::PerformChecks`) |
| Outlet backflow warning | `core/src/solver/operating_limits.cpp`, `kOutletBackflowFraction` in `core/include/adsim/solver/operating_limits.h` |
| Parameter paths, units and bounds | `core/src/parameters/parameter_registry.cpp` (`AddBoundary`, `AddStream`, `AddProfile`, `AddPressureProfile`, `AddPump`, `AddBufferTank`, `AddConnectionReplay`, `AddLine`). Kind tags: `core/src/objects/model_kinds.cpp` |

### Symbols

| Symbol | Description | Unit |
|---|---|---|
| $z$, $L$ | Axial position, bed length | m |
| $A_c$ | Column cross-section at the bed end | m² |
| $P_g$, $T_g$ | Pressure and temperature of the ghost cell (outside the bed end) | Pa, K |
| $P_1$, $T_1$ | Pressure and temperature of the end cell (the first cell inside the bed end) | Pa, K |
| $P_f$, $T_f$ | Bed-end face pressure and temperature, the mean of the ghost cell and the end cell | Pa, K |
| $C_f$ | Gas concentration at the bed-end face | mol m⁻³ |
| $\dot n$ | Molar flow of a stream | mol s⁻¹ |
| $y_{i,k}$, $T_k$ | Mole fraction of component $i$ and temperature of stream $k$ | -, K |
| $M_g$ | Molar mass of the ghost-cell gas | kg mol⁻¹ |
| $v_0$, $v_1$ | Start value and final value of a profile | unit of the value |
| $t$ | Time since the start of the step | s |
| $t_r$ | Ramp time of a profile | s |
| $F$ | Exponential factor of a profile | - |
| $C_v$ | Valve flow coefficient | mol s⁻¹ bar⁻¹ (linear law) |
| $f_0$ | Opening start of a valve | - |
| $W$ | Shaft power of a pump | W |
| $\eta$ | Pump efficiency | - |
| $n$ | Polytropic constant | - |
| $P_1$, $P_2$ (pumps) | Suction and discharge pressure of a pump | Pa |
| $Q_1$ | Suction volumetric flow of a pump | m³ s⁻¹ |
| $Z_1$ | Compressibility factor of the suction gas | - |
| $R$ | Ideal gas constant, 8.31446261815324 | J mol⁻¹ K⁻¹ |

In the pump sections, $P_1$ and $T_1$ are the suction state of the pump. Everywhere else they are the end cell.

---

## Boundary condition types

The boundary kind tags are `pressure`, `flow` and `closed` (`skarstrom.model_kinds()`, family `boundary`). In Python, `step.top.set_pressure(...)`, `step.top.set_streams(...)` and `step.top.set_closed()` set the kind.

### Pressure

A Pressure boundary sets the **pressure** at the bed-end face. Use it for a step that a pressure level controls: pressurisation, blowdown or a product outlet at constant pressure. The residual sets $P_f = \tfrac12(P_g + P_1)$ to the profile value.

- **Inlet.** You also set the inlet **Temperature** and **Composition**. The ghost cell holds the inlet composition and the temperature $2T_{in} - T_1$. Gas enters at the set pressure.
- **Outlet.** The temperature and the composition have zero gradient at the face: the gas that leaves is the bed-end gas. If the bed pressure falls below the set pressure, gas flows back into the bed through the outlet. This gas has the bed-end temperature and composition. The run warns about it at the end (see [Backflow through an outlet](#backflow-through-an-outlet)).

The pressure follows a profile over the step (see [Time-varying profiles](#time-varying-profiles)). The default is a constant 101325 Pa. You can attach a **pump** (a compressor or a vacuum pump). The pump then calculates the compression power and, at an inlet, the compression heating (see [Pumps](#pumps-compressors-and-vacuum-pumps)).

### Flow

A Flow boundary sets the **molar flow** at the face through one or more **streams**. Use it for a feed step and for a purge or product step that a flow controls.

A Flow boundary holds a list of streams (**Add Stream**). The flow through the face is the sum of the stream flows. The engine refuses a Flow boundary without a stream. Each stream has:

- a **Boundary Device Type** (stream kind).

    | Device | Kind tag | Python | The flow follows from |
    |---|---|---|---|
    | **None** (a **set-flow stream**) | `flow` (label "Set flow") | `sk.Stream` | the flow type and its profile ([Specifying inlet flow](#specifying-inlet-flow)) |
    | **Valve** | `valve` | `sk.ValveStream` | the valve law and the pressure difference ([Valves](#valves)) |
    | **Pump** | `pump` | `sk.PumpStream` | the shaft power of the pump ([Pumps](#pumps-compressors-and-vacuum-pumps)) |

- for a set-flow stream, a **Flow Type** and a flow profile.
- at an inlet, its own **Temperature** and **Composition**.

Several streams on one face can mix, for example, a fresh feed and a recycle stream.

### Closed

A Closed boundary is a sealed end. No gas enters or leaves. The pressure, the temperature and the composition have zero gradient at the face, and the face velocity is zero. Use it for the closed end of a blowdown or an equalisation step. A Closed boundary has no other settings.

---

## Flow direction

Each Pressure or Flow boundary has a **Flow direction**:

- **Inlet**: gas flows into the bed. You set what enters: the temperature, the composition and, for a Flow boundary, the flow.
- **Outlet**: gas flows out of the bed. The gas that leaves has the local temperature and composition of the bed end.

The two ends of a step cannot both be inlets. `Cycle::PerformChecks` refuses the deck with the message "Both boundary conditions are of type 'INLET'".

## Specifying inlet flow

The **Flow Type** of a set-flow stream sets the quantity of its profile. The engine changes each quantity to a molar flow $\dot n$ with the column cross-section $A_c$ and the gas concentration $C_f$ at the **bed-end face**:

| Flow Type | Kind tag and registry leaf | Quantity | Default | Registry bounds | Molar flow |
|-----------|---|----------|---|---|------------|
| **Velocity** | `velocity` | Superficial velocity $v$ [m s⁻¹] | 0.1 | 0 to 10 | $\dot n = v\thinspace A_c\thinspace C_f$ |
| **Volumetric Flow Rate** | `volumetric_flow` | Volumetric flow $Q$ [m³ s⁻¹] | 1e-5 | 0 to 1 | $\dot n = Q\thinspace C_f$ |
| **Molar Flow Rate** | `molar_flow` | Molar flow [mol s⁻¹] | 1 | 0 to 100 | $\dot n$ as given |
| **Mass Flow Rate** | `mass_flow` | Mass flow $\dot m$ [kg s⁻¹] | 1e-3 | 0 to 10 | $\dot n = \dot m / M_g$ |

$$
C_f = \frac{P_f}{R\thinspace T_f}, \qquad P_f = \tfrac12\left(P_g + P_1\right), \qquad T_f = \tfrac12\left(T_g + T_1\right)
$$

$P_g$ and $T_g$ are the values of the ghost cell. $P_1$ and $T_1$ are the values of the end cell. Thus a velocity or a volumetric flow is at the actual pressure of the bed end and at the face temperature, not at standard conditions. While gas flows in, the face temperature is near the inlet temperature. $M_g = \sum_i y_{i,g} M_i$ is the molar mass of the ghost cell. While gas flows in, the ghost cell holds the inlet composition.

The direction sets the sign of the flow of a set-flow stream. The stream always flows into the bed at an inlet and out of the bed at an outlet. The sign of the value that you enter has no effect.

*New in 0.21:* with a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state), $C_f$ is the vapour root of the cubic. The engine evaluates it at $P_f$, $T_f$ and the normalised mean composition of the ghost cell and the end cell. This is the same face rule as the balances use ([Mass balance](mass-balance.md#real-gas-cubic-equation-of-state)). A velocity or a volumetric flow is then at the actual conditions of the real gas.

## Inlet composition and temperature

At an inlet you set the **Temperature** and the **Composition**. The temperature path is `endpoint[N].temperature` (default 293 K, registry bounds 273 to 473 K). The composition is a mole fraction for each component (`endpoint[N].y[Component]`). The mole fractions of an inlet must have a sum of 1 (tolerance 1e-10), or the engine refuses the run.

An outlet does not use these fields for the gas that leaves: that gas is the bed-end gas. When the flow through an outlet reverses, the gas that flows back into the bed has the bed-end composition and temperature (zero gradient). The registry lists the fields of an outlet as the "backflow temperature" and the "backflow mole fraction". The engine uses the composition of an outlet in one case only. This case is a backflow that feeds another stream that leaves through the same bed end (see [Backflow through an outlet](#backflow-through-an-outlet)).

**Several streams on one inlet.** The streams of a Flow inlet mix before they enter the bed. $\dot n_k$ is the molar flow of stream $k$, $y_{i,k}$ its composition and $T_k$ its temperature. For a stream with a pump, $T_k$ includes the compression heating. The gas that enters has

$$
y_{i,in} = \frac{\sum_k \dot n_k\thinspace y_{i,k}}{\sum_k \dot n_k}, \qquad T_{in} = \frac{\sum_k \dot n_k\thinspace T_k}{\sum_k \dot n_k}
$$

The engine selects the composition and the temperature of each inlet stream in this order (`SelectInletTemperature`, `SelectInletMoleFraction`):

1. A stream with a [buffer tank](#drawing-gas-from-another-step-buffer-tank) takes the tank values after the first run of the source step. With the [heater](#heater-on-a-buffer-tank-inlet) of the tank on, it takes only the composition of the tank. Its temperature is the value that you entered.
2. A [connected](connecting-beds.md) stream takes the logged values of its partner after the first run of the partner.
3. In all other cases, the stream takes the values that you entered. These values are also the first-cycle assumption of a tank or a connection.

**Blend at zero flow.** The boundary flow can go through zero. The ghost cell of a Flow inlet then does not change abruptly between the stream values and the end-cell values. It takes the blend

$$
y_{i,g} = w\thinspace y_{i,in} + (1-w)\thinspace y_{i,1}, \qquad w = \tanh\left(\left(\frac{F}{F_s}\right)^2\right), \qquad F_s = C_f\thinspace A_c\thinspace u_s
$$

$F = \sum_k \dot n_k$ is the total flow of the streams and $u_s = 10^{-6}$ m s⁻¹ (`kUpwindSmoothingVelocity`). The temperature target $T_{in}$ blends with $T_1$ in the same way. $w = 1$ for $\lvert F\rvert \ge 5 F_s$ (`detail::InflowWeight`). The weight depends on $F^2$, so it does not depend on the direction of the flow. A **Pressure** inlet has no blend. Its ghost cell always holds the inlet composition and the temperature $2T_{in} - T_1$. When gas leaves through a Pressure inlet, the upwind face takes the bed gas.

### Inlet temperature profile

The inlet temperature of a stream, or of a Pressure inlet, can change during the step. For example, a TSA feed or regeneration gas can go from cold to hot in one step. Select a **Temperature Profile**:

- **Constant**: the default. The single **Temperature** above applies for the full step. A deck saved before temperature profiles existed loads as Constant, with no change.
- **Linear**: from the **Start Temperature** $T_0$ to the **Final Temperature** $T_1$ over the **Ramp Time** $t_r$. After the ramp the temperature stays at $T_1$. The profile does not extrapolate past the end of the ramp:

$$
T_{\text{in}}(t) = T_0 + \left(T_1 - T_0\right)\frac{\min(t,\thinspace t_r)}{t_r}
$$

- **Exponential**: a first-order approach from $T_0$ to $T_1$. After the ramp time $t_r$, the change that remains is $1/F$ of the initial change. $F$ is the **Exponential Factor**. With the default $F = 100$, the profile covers 99 % of the change at $t_r$:

$$
T_{\text{in}}(t) = T_1 + \left(T_0 - T_1\right)F^{-t/t_r} = T_1 + \left(T_0 - T_1\right)e^{-\ln(F)\thinspace t/t_r}
$$

- **Log-linear**: a geometric ramp from $T_0$ to $T_1$ over the ramp time. After the ramp the temperature stays at $T_1$ (see [Time-varying profiles](#time-varying-profiles)).
- **Double exponential**: the two-term decay of [Time-varying profiles](#time-varying-profiles). When you select it, its rates are $\ln(100)/t$ and $5 \ln(100)/t$ with $t$ the step time, and its weight is 0.5.

$t$ is the time since the start of the step. Thus the ramp starts again each time the step runs. A ramp time of zero gives an immediate change to $T_1$. A ramp that is longer than the step stops part of the way. You can change the kind from Constant with `sim.edit` or the GUI. The start and final temperatures then both have the current value, and the ramp time is the step time (`CreateInletTemperatureProfile`).

The registry paths of a ramp are `endpoint[N].temperature_<kind>_<field>`, for example `endpoint[N].temperature_linear_start`, `_end` and `_time` (see [Profile parameter paths](#profile-parameter-paths)).

The profile replaces only the temperature that you entered. When a [buffer tank](#drawing-gas-from-another-step-buffer-tank) or a connected stream feeds the inlet, the gas keeps the temperature of that source. The profile is then the first-cycle assumption. The [heater](#heater-on-a-buffer-tank-inlet) of a buffer tank changes this: the profile then applies in every cycle. In an [isothermal](energy-balance.md#isothermal-mode) run, the inlet temperatures have no effect: all stream gas is at the isothermal temperature.

### Heating and cooling the column

A step can also heat or cool the column through a [heating medium](wall-energy-balance.md#heating-medium-jacket). The medium is a fluid at a set temperature $T_m$. $T_m$ is a constant, or a ramp with the same profiles as an inlet temperature.

- **Jacket.** The medium flows over the outer face of the wall with the heat transfer coefficient $h_m$. While the step runs, the jacket replaces the ambient heat exchange.
- **Internal heat exchanger** (optional). The same medium also flows through tubes or plates in the packing and heats the bed directly: $a_x h_x (T_m - T)$ per bed volume. $a_x$ is the exchanger area per bed volume (see [internal heat exchanger](wall-energy-balance.md#internal-heat-exchanger)).
- A step without a medium keeps the ambient heat exchange.
- The engine logs the heat that the medium supplies and removes in each step. The thermal-energy and cooling-duty [KPIs](performance-metrics.md) count it.
- The values are parameters of the step, with these registry bounds:
    - `step[ID].medium.enabled`.
    - `step[ID].medium.temperature`, 200 to 773 K.
    - `step[ID].medium.heat_transfer_coefficient`, 0 to 5000 W m⁻² K⁻¹.
    - `step[ID].medium.exchanger_area_per_volume`, 0 to 500 m⁻¹.
    - `step[ID].medium.exchanger_heat_transfer_coefficient`, 0 to 5000 W m⁻² K⁻¹.
- A medium is different from an [energy source](energy-balance.md#energy-source-heating-cooling). An energy source puts a fixed power into a layer at all temperatures. The heat flow of a medium depends on the difference between the column temperature and $T_m$. Thus it stops when the column reaches $T_m$.

---

## Time-varying profiles

A flow, a pressure (of a Pressure boundary or a valve) and an [inlet temperature](#inlet-temperature-profile) can change during a step. The **Profile Type** (for a flow) or the **Pressure-Time Profile** (for a pressure) has these kinds. The kind tags are the `profile` family of `skarstrom.model_kinds()`.

| Kind | Tag | Fields (registry leaf) | Defaults |
|---|---|---|---|
| **Constant** | `constant` | value | flow: see [Specifying inlet flow](#specifying-inlet-flow). Pressure: 101325 Pa. |
| **Linear** | `linear` | `start`, `end`, `time` | 1, 1e5, 1 s |
| **Exponential** | `exponential` | `start`, `end`, `time`, `factor` | 1, 1e5, 1 s, 100 |
| **Log-linear** | `log_linear` | `start`, `end`, `time` | 1, 1e5, 1 s |
| **Double exponential** | `double_exponential` | `start`, `end`, `rate_1`, `rate_2`, `weight` | 1, 1e5, 0.02 s⁻¹, 0.1 s⁻¹, 0.5 |

- **Constant**: one value for the full step.
- **Linear**: a linear ramp from the **Start Value** $v_0$ to the **Final Value** $v_1$ over the **Ramp Time** $t_r$. After the ramp the value stays at $v_1$. A ramp time of zero or less gives $v_1$ at once.
- **Exponential**: an approach from $v_0$ to $v_1$ with a first-order response. After the ramp time $t_r$, the change that remains is $1/F$ of the initial change. $F$ is the **Exponential Factor** (default 100: 99 % of the change at $t_r$). $F$ must be greater than 1, or `CheckProfileFactor` refuses the run. The registry bounds are 1.01 to 1e6. The curve continues to approach $v_1$ after $t_r$:

$$
v(t) = v_1 + \left(v_0 - v_1\right)F^{-t/t_r}
$$

- **Log-linear**: a geometric ramp from $v_0$ to $v_1$ over the ramp time $t_r$. After the ramp the value stays at $v_1$. The value increases by the same factor each second, so $\ln v$ increases linearly:

$$
v(t) = v_0\left(\frac{v_1}{v_0}\right)^{\min(t,\thinspace t_r)/t_r},
\qquad
\frac{d\ln v}{dt} = \frac{\ln(v_1/v_0)}{t_r}
$$

- **Double exponential**: a two-term decay to the **Final Value**. A share $w$ of the initial excess decays at **Rate 1** $r_1$ and the remainder at **Rate 2** $r_2$. Both rates are in s⁻¹ and you enter them as fitted values, not as a 99 % time. The engine clamps the rates to $\ge 0$ and $w$ to $[0, 1]$. A rate of zero keeps its term at the start value:

$$
v(t) = v_1 + (v_0 - v_1)\left[w\thinspace e^{-r_1 t} + (1 - w)\thinspace e^{-r_2 t}\right]
$$

Estupiñan Perez et al. (2019) fitted this form to the evacuation pressure of their VSA rig. One term is fast (the column gas) and one is slow (the pump and the piping), with $r_1 = 0.019$ and $r_2 = 0.101$ s⁻¹. A single exponential did not agree with the measured curve.

A geometric ramp cannot start from zero or go through zero. When the start value or the final value is zero or negative, the log-linear profile is a linear ramp. An example is a flow ramp that starts from zero.

**Pressure ramps.** A pressure ramp (a Pressure boundary or a valve) starts from the bed-end face pressure at the start of the step. Thus it has no Start Value, and the registry does not list `start`. This also applies to the double exponential. By default (**Use Step Time** on, `pressure_<kind>_use_step_time = true`) a linear, exponential or log-linear ramp lasts the full step. Set it off to give the ramp its own **Ramp Time** (`pressure_<kind>_time`). For example, pressurise in the first 10 s of a 30 s step, then keep the final pressure. The ramp time must be zero or more and not longer than the step. `CheckPressureProfile` refuses the run otherwise. A deck saved before this option existed ramps over the step time.

A ramp is the usual way to model a gradual pressurisation or blowdown.

> All numeric fields accept [expressions and units](global-variables.md), for example `2 [bar]` or a reference to a user variable.

### Profile parameter paths

The registry lists a profile under the head of the profiled value (`AddProfile`, `AddPressureProfile`):

| Profiled value | Constant | Ramp | Unit and bounds of the value |
|---|---|---|---|
| Pressure of a Pressure boundary or a valve, or the [setpoint of a pump](#pressure-setpoint-of-a-pump) | `endpoint[N].pressure` | `endpoint[N].pressure_<kind>_<field>`, with no `start`. The registry lists `pressure_<kind>_time` only while `pressure_<kind>_use_step_time` is off. | Pa, 1e4 to 1e6 (wider when the current value is outside) |
| Flow of a set-flow stream | `endpoint[N].<flow>` (for example `endpoint[N].velocity`) | `endpoint[N].<flow>_<kind>_<field>` (for example `velocity_linear_end`) | see [Specifying inlet flow](#specifying-inlet-flow) |
| Inlet temperature | `endpoint[N].temperature` | `endpoint[N].temperature_<kind>_<field>` | K, 273 to 473 |
| Heating medium temperature | `step[ID].medium.temperature` | `step[ID].medium.temperature_<kind>_<field>` | K, 200 to 773 |

The ramp time fields have the registry bounds 0 to 1e4 s. The rates of the double exponential have 0 to 10 s⁻¹. In Python, `sk.constant`, `sk.linear(end, start=, time=)`, `sk.exponential(end, start=, time=, factor=)`, `sk.log_linear(end, start=, time=)` and `sk.double_exponential(end, rate_1, rate_2, weight, start=)` make the profiles. For a pressure, do not give `start`. Give `time` only for a ramp that is shorter than the step.

### Choosing a pressurisation ramp

In upward flow, the pressure gradient at the bed inlet is approximately proportional to $d\ln P/dt$. This is the rate of increase of the boundary pressure, relative to the pressure. In the viscous regime, $-\partial P/\partial z \propto \mu R T N / (K P)$. The molar flux $N$ that fills the bed is proportional to $dP/dt$.

| Ramp from 3 kPa to 4.6 bar in 20 s | $d\ln P/dt$ at the start | $d\ln P/dt$ at the end |
|---|---|---|
| **Linear** | 7.6 s⁻¹ | 0.05 s⁻¹ |
| **Exponential** ($F = 100$) | 35 s⁻¹ | lower |
| **Log-linear** | 0.25 s⁻¹ ($\ln(P_1/P_0)/t_r$) | 0.25 s⁻¹ |

- A **linear** ramp from vacuum has its largest relative increase in the first seconds. A peak in the approach to fluidisation occurs there.
- An **exponential** ramp puts even more of the increase at the start.
- A **log-linear** ramp keeps $d\ln P/dt$ constant for the full step, so it spreads the gradient evenly. But the bed stays at low pressure for longer: at half of the ramp the pressure is only $\sqrt{P_0 P_1}$. Also, the pressure increases fastest in absolute terms at the end of the step. Thus, examine the approach to fluidisation at the end too, and examine the performance of the cycle.

### Starting a flow inlet into a bed at low pressure

A constant flow inlet that starts with the step, into a bed at low pressure, is a step change at the boundary. Examples are a feed or a pressurisation step immediately after an evacuation or a blowdown. The first cell gets the full molar flux at once while its gas density is low. Thus the pressure and the velocity at the inlet increase suddenly. The integrator often fails its first attempts at such a step, and the engine recovers with retries (see below).

To remove the sudden change and the failed attempts, ramp the flow from zero over approximately 1 s. Use a **Linear** profile with Start Value 0 and Ramp Time 1 s, or `sk.linear(v, start=0, time=1)` in Python. This changes the fed amount by only the flow of half a second. For a pressure boundary, use a short pressure ramp instead of a constant value.

### Recovered steps in the log

IDA can fail an integration step with a recoverable code. The recoverable codes are repeated error-test failures, repeated convergence failures, repeated recoverable residual errors, a linear-solver failure and too much work. The engine then tries the step again, a maximum of four times (`kMaxStepRetries`, `core/src/solver/coupled_solver.cpp`). It continues from a smaller step or, at the step-size floor, from a consistent restart at the last accepted point. A failure that a retry removes is a **recovered step**:

- It does not stop the run. It does not change the results by more than the integration tolerance.
- The log shows it at level *medium* as `Step "<name>" recovered step: IDA failure (code <n>) at t=...; retry k/4 ...`, followed by the IDA message.
- The run statistics count it as `recovered_steps`: `result.stats["recovered_steps"]` in Python and `stats.recovered_steps` in the CLI `--json` summary. The [run-health](run-health.md) `STEP_RETRIES` measure reads the same count.

A step fails only when the retries are all used, or when the code is not recoverable. The log then shows the failure at level *low* with the last IDA message, and the run stops. IDA messages never go to stderr. At level *high*, the log shows all of them (`IDA: ...`).

---

## Valves

A valve stream (Boundary Device Type **Valve**) has a flow that the **pressure difference** drives. You give a **Valve Flow Coefficient (Cv)** and a pressure profile. The pressure difference between the set pressure of the valve and the bed drives the flow. The default law, `linear`, is linear in the pressure difference (`Valve::GetMolarFlowRate` in `core/src/objects/valve.cpp`):

$$
\dot n = f(t)\thinspace C_v\thinspace \frac{P_{\text{up}} - P_{\text{down}}}{10^{5}\ \text{Pa}}
$$

Thus $C_v$ is in mol s⁻¹ bar⁻¹: a valve with $C_v = 10$ passes 10 mol/s for a difference of 1 bar. $f(t)$ is the [opening fraction](#opening-ramp) (1 by default). Gas flows from the higher to the lower pressure. If the pressures cross, the flow reverses.

| Parameter | Path | Unit | Default | Registry bounds |
|---|---|---|---|---|
| Flow coefficient $C_v$ | `endpoint[N].valve.cv` | mol s⁻¹ bar⁻¹ (linear law), US gal min⁻¹ psi⁻⁰·⁵ (liquid law) | 100 | 1e-3 to 1e3 |
| Pressure-drop ratio factor $x_T$ | `endpoint[N].valve.xt` | - | 0.53 | 0.1 to 1 |
| Set pressure | `endpoint[N].pressure` or `pressure_<kind>_<field>` | Pa | 101325 | 1e4 to 1e6 |
| Check valve | `endpoint[N].valve.check_valve` | - | off | - |
| Opening start $f_0$ | `endpoint[N].valve.opening_start` | - | 1 | 1e-3 to 1 |
| Opening ramp time $t_r$ | `endpoint[N].valve.opening_ramp_time` | s | 0 | 0 to 600 |
| Valve law | `endpoint[N].valve.law` | - | `linear` | `linear`, `liquid_isa` |

The engine stores $x_T$, but no valve law uses it.

**Bed side of the law.** By default, the bed side of the law is the pressure at the bed-end face: the mean of the ghost cell and the end cell. The solver setting `settings.valve_bed_pressure` can select the pressure of the end cell instead. Its values are `face` (0, the default) and `end_cell` (1). The deck field is `"Valve_Bed_Pressure"` (`IDASettings::valve_bed_pressure_`). The setting applies to the two valve laws. The end cell is the last cell at that end of the bed. Models that treat the column as a series of well-mixed cells use this pressure (toPSAil attaches its valves to the last cell). A connected valve then also reads the end cell of its partner. The two readings differ by the pressure drop over half a cell, and they agree as the grid becomes finer. Use `end_cell` only to compare with such a model.

Valves are the mechanism of [pressure equalisation](pressure-equalization.md). Put a valve on each bed and connect the two valves. Gas then flows from the bed at high pressure to the bed at low pressure, at a rate that $C_v$ sets.

### Liquid valve law

On a [liquid deck](equation-of-state.md#liquid-fluid), a valve uses the ISA (IEC 60534) law for an incompressible liquid. Set `endpoint[N].valve.law` to `liquid_isa` (in Python, `sk.ValveStream(..., law="liquid_isa")` or the build op `set_valve_law`). The flow is

$$
Q = N\thinspace C_v\thinspace \frac{f(\Delta P)}{\sqrt{SG\thinspace p_u}}, \qquad \dot n = Q\thinspace C(T_\text{up}, P_\text{up}), \qquad SG = \frac{C(T_\text{up}, P_\text{up})\thinspace M}{\rho_\text{ref}}
$$

- $C_v$ is in US gal min⁻¹ psi⁻⁰·⁵.
- $N = 6.309 \times 10^{-5}$ m³ s⁻¹ (1 US gal/min, `Valve::kIsaFlowUnit`).
- $p_u = 6894.757$ Pa (1 psi, `kIsaPressureUnit`).
- $\rho_\text{ref} = 999$ kg m⁻³ (water at 60 °F, `kIsaReferenceDensity`).
- $C$ is the liquid EOS at the upstream state. $M$ is the molar mass of the bed-end liquid.
- $\Delta P = P_\text{up} - P_\text{down}$. The flow reverses with $\Delta P$.

The engine smooths the square root near zero. A bare $\sqrt{\lvert\Delta P\rvert}$ has an infinite slope at zero, and the Newton iteration of the solver fails when the flow goes through zero (`Valve::IsaPressureFactor`):

$$
f(g) = \frac{g}{(g^2 + \delta^2)^{1/4}}, \qquad \delta = 10\ \text{Pa}
$$

$f$ is odd, and its slope at zero is $\delta^{-1/2}$. For $\lvert g\rvert \ge 1$ kPa, $f$ is $\operatorname{sign}(g)\sqrt{\lvert g\rvert}$ to better than $3 \times 10^{-5}$. Without a check valve, $g = \Delta P$. With a [check valve](#check-valve), $g$ is the smoothed drop $s(\Delta P)$ of the check valve. Thus the flow is zero for $\Delta P \le 0$, and its slope is continuous at zero. The opening ramp multiplies the flow, as for the gas law.

| Symbol | Description | Unit |
|---|---|---|
| $Q$ | Volumetric flow | m³ s⁻¹ |
| $C_v$ | Valve flow coefficient | US gal min⁻¹ psi⁻⁰·⁵ |
| $SG$ | Specific gravity of the upstream liquid | - |
| $C$ | Molar concentration of the liquid (EOS) | mol m⁻³ |
| $\Delta P$ | Upstream pressure minus downstream pressure | Pa |

A liquid deck refuses a valve on the `linear` law. A gas deck refuses `liquid_isa`.

### Check valve

Set the **Check Valve** of a valve stream on to stop reverse flow. The path is `endpoint[N].valve.check_valve`. In Python, use `sk.ValveStream(..., check_valve=True)` or `endpoint.valve.check_valve = True`. An outlet then passes gas only out of the bed, and an inlet only into it. While the valve is shut, the stream has no flow, so the end is a closed end for that stream. The closure is smooth. The valve law uses the pressure difference $\Delta P$ in the direction of the stream, replaced by

$$
s(\Delta P) =
\begin{cases}
0 & \Delta P \le 0 \\
\Delta P\left(2 x - x^2\right),\ x = \Delta P / \delta & 0 < \Delta P < \delta \\
\Delta P & \Delta P \ge \delta
\end{cases}
$$

with $\delta = 10$ Pa (`Valve::kCheckValveBand`, `Valve::CheckValvePressureDrop`). Above 10 Pa, this is the usual valve law. A hard cut-off would put a kink in the boundary residual where the flow decays through zero. The Newton iteration of the solver would then not converge there.

The check valve is off by default, so a deck keeps its results. It applies only to an **unconnected** stream. A [connected](pressure-equalization.md) valve ignores it, because a connection must pass flow in both directions (pressure equalisation, light-product pressurisation).

### Opening ramp

A real valve opens over a time. A valve stream that opens at once onto a bed at a very different pressure passes its largest flow in the first instant. This can lift the bed at the end that the valve feeds: the [approach to fluidisation](wall-design.md) becomes large. The **opening ramp** opens the valve from a part opening to fully open over a set time from the start of the step. The engine multiplies the flow of the valve law by the opening fraction (`Valve::OpeningFraction`)

$$
f(t) =
\begin{cases}
f_0 & t \le 0 \\
f_0 + (1 - f_0)\left(3 x^2 - 2 x^3\right),\ x = t / t_r & 0 < t < t_r \\
1 & t \ge t_r
\end{cases}
$$

$f_0$ is the **Opening Start** (`endpoint[N].valve.opening_start`). The engine refuses a value outside $(0, 1]$. $t_r$ is the **Opening Ramp Time** (`endpoint[N].valve.opening_ramp_time`, s). The engine refuses a negative value. The cubic has a zero slope at the two ends of the ramp, so the flow has no kink there. A kink would stop the Newton iteration of the solver, as for the check valve. The effective coefficient is $f(t)\thinspace C_v$: it starts at $f_0 C_v$ and reaches $C_v$ at $t_r$.

The defaults, $f_0 = 1$ and $t_r = 0$, give a valve that is fully open for the full step. Thus a deck saved before this option existed keeps its results. The ramp also applies to connected valves. A valve between two beds has two ends (pressure equalisation, light-product pressurisation). Give the two ends the same ramp, because each end is one side of the same valve.

In Python:

```python
import skarstrom as sk

valve = sk.ValveStream("Feed header", pressure=1e5, cv=0.006, opening_start=0.05, opening_ramp_time=20)
print(valve.opening_start, valve.opening_ramp_time)
```

On a loaded deck, set `endpoint.valve.opening_start` and `endpoint.valve.opening_ramp_time`, or the registry paths above. The two fields accept [expressions](global-variables.md), for example a user variable that the two ends of a connected valve share.

### Backflow through an outlet

An outlet has zero gradient in composition and temperature, in both flow directions. Gas flows back into the bed through an outlet in two cases:

- The bed of a valve outlet falls below the downstream pressure.
- The set pressure of a pressure outlet increases above the bed pressure.

This gas has the bed-end composition and temperature, not the `y` and the temperature of the outlet. The [KPIs](performance-metrics.md) do not count it as feed.

**A backflow that feeds another stream.** The same step can also draw gas from that end, for example a light-product draw to another step. The backflow can then feed that draw instead of the bed (`FlowBoundaryCondition::Mixing`). The streams that leave through that end then carry a mix of two gases:

1. The net outflow of the bed, at the bed-end composition.
2. The back-fed gas, at the composition of the back-feeding outlet (its `y`, normalised).

Thus the engine conserves each component at the bed end. The draw does not carry a copy of bed gas that the bed did not supply. An outlet with all `y` equal to zero has no composition of its own: its back-fed gas takes the bed-end composition. The light-product decks give their vents the inert of the feed (N2). The mix applies to the composition only. The temperature of the leaving streams is the bed-end temperature.

**The warning.** At the end of a run, the solver warns about gas that flows back in through an outlet without a connection to another step. The warning is **Outlet backflow** (`settings.warn_outlet_backflow`). The check uses the last logged cycle. It warns when the gross moles that enter through one such outlet in one step are more than 0.1 % of the cycle feed (`kOutletBackflowFraction` = 1e-3). The cycle feed is the gross moles that enter through all unconnected inlets. The warning gives the step, the endpoint, the moles and the fraction of the feed. For a valve without a check valve, it tells you to set the check valve on. For another outlet, it tells you to use a valve stream with a check valve, or a boundary pressure that stays below the bed pressure. The check does not examine connected endpoints.

## Pumps: compressors and vacuum pumps

A **Pump** stream, or a pump on a Pressure boundary or a set-flow stream, models a mechanical compression:

- an **inlet** uses a **compressor** (pump kind `compressor`) with a **Suction Pressure** (`pump.suction_pressure`).
- an **outlet** uses a **vacuum pump** (pump kind `vacuum_pump`) with a **Discharge Pressure** (`pump.discharge_pressure`).

On a gas deck, the pump kind follows the direction. The engine refuses a Pump stream with the wrong kind for its direction.

| Setting | Options | Path | Default | Registry bounds |
|---|---|---|---|---|
| Suction pressure (compressor) | - | `endpoint[N].pump.suction_pressure` | 1e5 Pa | 1e3 to 1e7 Pa |
| Discharge pressure (vacuum pump) | - | `endpoint[N].pump.discharge_pressure` | 1e5 Pa | 1e3 to 1e7 Pa |
| **Efficiency Model** | `constant` (`efficiency`), `vacuum_pump` (`eta_max`, `alpha`), `polynomial` (`poly_a` to `poly_f`) | `endpoint[N].pump.<field>` | `constant`, 0.7 | `efficiency`: 0.01 to 1 |
| **Polytropic Constant** $n$ | must be greater than 1 | `endpoint[N].pump.polytropic_index` | 1.4 | 1 to 1.7 |
| **Energy Model** | `isothermal`, `adiabatic` | a kind, set with `sk.Pump(energy=...)` | `isothermal` | - |

The engine refuses an efficiency outside $0 < \eta \le 1$ (`IPump::CheckEfficiency`) and $n \le 1$. The engine evaluates the efficiency at the suction pressure $P_1$ of the pump (in Pa). The polynomial has six terms:

$$
\eta(P_1) = a + b\,P_1 + c\,P_1^{2} + d\,P_1^{3} + e\,P_1^{4} + f\,P_1^{5}
$$

The **vacuum-pump curve** is

$$
\eta(P_1) = \frac{\eta_{max}\thinspace \alpha\thinspace (P_1/10^5)}{1 + \alpha\thinspace (P_1/10^5)}
$$

with the defaults $\eta_{max} = 0.8$ and $\alpha = 19.55$. The work is the polytropic compression work of the suction volumetric flow $Q_1$:

$$
W = \max\left(0,\ \frac{1}{\eta}\thinspace \frac{n}{n-1}\thinspace P_1\thinspace Q_1\left[\left(\frac{P_2}{P_1}\right)^{(n-1)/n} - 1\right]\right),
\qquad Q_1 = \frac{R\thinspace T_1\thinspace \lvert\dot n\rvert}{P_1}
$$

With a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state), $Q_1$ includes the compressibility factor $Z_1$ (see [Compressors and vacuum pumps with a real gas](#compressors-and-vacuum-pumps-with-a-real-gas)). The engine applies the efficiency to this polytropic work, although the field of the constant model has the name isentropic efficiency.

The **Energy Model** sets the temperature of the compressed gas. **Isothermal** gives $T_2 = T_1$. **Adiabatic** gives

$$
T_2 = T_1 \left(\frac{P_2}{P_1}\right)^{(n-1)/n}
$$

with the same polytropic $n$ and no efficiency. At an inlet, $T_2$ is the temperature of the gas that enters the bed. An [isothermal](energy-balance.md#isothermal-mode) run has no compression heating.

| Pump | Suction pressure $P_1$ | Suction temperature $T_1$ | Discharge pressure $P_2$ |
|---|---|---|---|
| Compressor (inlet) | the **Suction Pressure**. For a connected Pump stream, the logged pressure of the partner. | the inlet temperature of the stream (buffer tank or partner first, see [Inlet composition and temperature](#inlet-composition-and-temperature)). For a connected Pump stream, the logged temperature of the partner. | the bed-end face pressure |
| Vacuum pump (outlet) | the bed-end face pressure | the bed-end face temperature (Pump stream, Pressure boundary). For the logged power of a set-flow stream, the temperature entered on the stream. | the **Discharge Pressure**. For a connected Pump stream, the logged pressure of the partner. |

| Symbol | Description | Unit |
|---|---|---|
| $W$ | Shaft power | W |
| $\eta$ | Efficiency | - |
| $n$ | Polytropic constant | - |
| $P_1$, $P_2$ | Suction and discharge pressure | Pa |
| $T_1$, $T_2$ | Suction and discharge temperature | K |
| $Q_1$ | Suction volumetric flow | m³ s⁻¹ |
| $\dot n$ | Molar flow | mol s⁻¹ |

A pump has two different uses:

1. **Flow from a power.** A Pump stream (`sk.PumpStream`) sets the molar flow from a shaft power. The power is a constant (`endpoint[N].power`, W, 0 to 1e6). Or it is the polynomial $W(P) = a + bP + cP^2 + dP^3 + eP^4 + fP^5$ of the bed-end face pressure $P$ [Pa]. The polynomial paths are `endpoint[N].power_poly_a` to `power_poly_f` (Python `sk.polynomial_power`). The engine uses $\max(W, 0)$. The flow is the inverse of the work equation:

    $$
    \dot n = \max\left(0,\ \frac{\eta\thinspace (n-1)}{n}\thinspace \frac{W}{R\thinspace T_1\thinspace g(x)}\right),
    \qquad x = \left(\frac{P_2}{P_1}\right)^{(n-1)/n} - 1
    $$

    The head factor $g(x)$ has a smooth floor, so a fixed power never gives an infinite flow. With $x_0 = 1.001^{(n-1)/n} - 1$ (a pressure ratio of 1.001):

    - $g(x) = x$ for $x \ge x_0$.
    - $g(x) = x_0/2 + x^2/(2x_0)$ for $0 < x < x_0$.
    - $g(x) = x_0/2$ for $x \le 0$.

    This use changes the simulation. The setting `settings.warn_pump_stall` warns when the power of a Pump stream is zero or negative for more than 5 % of its step (see [Solver Settings](solver-settings.md)).
2. **Power for the results only.** Set **Calculate pump power** on a Pressure boundary or a set-flow stream (Python: `pump=sk.Pump(...)` on `sk.Stream`, or `endpoint.set_pump(sk.Pump(...))`). The engine calculates the compression power for the results. The power does not change the flow that the boundary sets. The power is $W$ above with the molar flow of the boundary. At an inlet, $T_2$ of the energy model still sets the temperature of the gas that enters. The [energy-consumption KPI](performance-metrics.md) uses the logged power.

### Compressors and vacuum pumps with a real gas

!!! note "New in 0.21"
    This applies when `fluid.equation_of_state` is a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state).

With a real gas, the suction volumetric flow of a compressor or a vacuum pump is

$$
Q_1 = \frac{Z_1\thinspace R\thinspace T_1\thinspace \lvert\dot n\rvert}{P_1}
$$

$Z_1$ is the compressibility factor of the suction gas at $P_1$, $T_1$ and the composition of the suction gas (`IPump::SuctionCompressibility`). For a compressor, the composition is that of the inlet stream. For a vacuum pump, it is the composition at the bed-end face. The work $W$ above uses this $Q_1$. The inverse equation of a flow from a power divides by $Z_1$ in the same way: $\dot n = \max\left(0,\ \eta\thinspace (n-1)/n \cdot W/(Z_1 R T_1 g(x))\right)$. Thus at the same power, a gas with $Z_1 < 1$ has a higher molar flow.

- The temperature $T_2$ of the Adiabatic energy model does not change. The polytropic constant $n$ is an input. The engine does not calculate it from the equation of state.
- The valve laws do not change.
- With the ideal gas, or a cubic with $\Omega_a = \Omega_b = 0$, $Z_1 = 1$ and the equations of the section above apply.

### Liquid pump

On a [liquid deck](equation-of-state.md#liquid-fluid), a pump is a **liquid pump** (pump kind `liquid_pump`, `PumpType::LIQUID_PUMP`). Its shaft power is the hydraulic power divided by the efficiency (`LiquidPump::Power`):

$$
W = \frac{Q\thinspace \Delta p}{\eta}, \qquad Q = \lvert\dot n\rvert\thinspace v(T_\text{in}, P_\text{in}), \qquad \Delta p = s(P_\text{out} - P_\text{in})
$$

- $v$ is the molar volume of the liquid EOS at the suction state.
- $\eta$ is the efficiency model at the suction pressure.
- $s$ is the smoothed closure of the [check valve](#check-valve). $s = 0$ when the pressure does not increase, so the pump uses no power then. The power has a continuous slope where the pressure increase starts.

| End | $P_\text{in}$ | $P_\text{out}$ |
|---|---|---|
| Inlet (the pump feeds the bed) | the **Suction Pressure** (`endpoint[N].pump.suction_pressure`, default 1e5 Pa) | the bed-end face pressure |
| Outlet (the pump draws from the bed) | the bed-end face pressure | the **Discharge Pressure** (`endpoint[N].pump.discharge_pressure`, default 1e5 Pa) |

The suction temperature is the same as for the power of a gas pump in the table above.

The liquid pump logs the power of a set-flow stream or a pressure end, as **Calculate pump power** does for a gas. The [energy-consumption KPI](performance-metrics.md) uses this power. The pump does not heat the liquid: the outlet temperature is the inlet temperature (version 1 has no viscous heating). The liquid pump does not use the polytropic constant or the energy model.

A liquid deck refuses a compressor and a vacuum pump. A gas deck refuses a liquid pump. A liquid deck also refuses a Pump stream, which sets its flow from a power. The flow of a fixed power is $\eta W / \Delta p$. This flow has no limit as the pressure increase goes to zero.

```python
import skarstrom as sk
kinds = sk.build_kinds()
print(kinds["pump"], kinds["valve_law"])
```

### Ultimate pressure of a vacuum pump

A real vacuum pump cannot pull below its **ultimate (blank-off) pressure** $p_{ult}$. A Pump stream on an outlet (a vacuum pump stream) takes it as `endpoint[N].pump.ultimate_pressure` [Pa] (alias `step[<step>].<end>[<stream>].pump.ultimate_pressure`, registry bounds 0 to 5e4 Pa). The engine multiplies the flow of the power by the effective-speed factor of a rotary pump (`UltimatePressureFactor`):

$$
f = 1 - \frac{p_{ult}}{P_1},
$$

with $P_1$ the bed-end (suction) pressure. Near the ultimate pressure ($u = 1 - p_{ult}/P_1 < d$, $d = 0.02$), the engine rounds the factor to $2u^2/d - u^3/d^2$. Thus it falls to zero with a zero slope, and the residual stays smooth for the integrator. At and below $p_{ult}$ the pump moves no gas. Thus the bed pressure approaches $p_{ult}$ from above and stays there. The shaft power does not change (the pump continues to run at blank-off), so the energy KPIs still count it.

The default, 0, sets the factor off. A deck saved before 0.9 loads with the factor off. The engine refuses a negative value. An inlet (compressor) stream has no ultimate pressure.

```python
import skarstrom as sk
from skarstrom import ureg as u

sim = sk.examples.Perez2019_A.load()
evac = sim.steps["Evacuation"]
evac.bottom.set_streams("outlet", [sk.PumpStream("Vacuum pump", power=10,
                                                 pump=sk.Pump("vacuum_pump", efficiency_model="vacuum_pump",
                                                              discharge_pressure=1e5, ultimate_pressure=10 * u.kPa))])
sim.run(cycles=1)
end = next(r for r in sim.step_end_pressures() if r.step_name == "Evacuation")
print(end.bottom)   # >= 1e4 Pa
```

To set a limit on the pressure at the end of an evacuation in a study or an optimisation, use the [step-end pressure](performance-metrics.md#step-end-pressures) outputs.

### Pumping speed of a vacuum pump

A fixed shaft power drives a flow $\propto W / (P_1\thinspace x)$ that has no limit as the pressure ratio goes to 1. A vacuum pump can open on a bed at approximately its discharge pressure. It then draws the capped flow of the head factor floor $g(x)$ for the first instants. An example is the start of a blowdown from 1 bar. On a 0.3 m column, this flow is several hundred times the usual flow of the step. The approach to fluidisation can then be more than 30. A real positive-displacement vacuum pump cannot do this. Its **pumping speed** $S$ limits the flow. $S$ is the volume that the pump moves per second at the suction state, the value on a vendor datasheet.

A Pump stream on an outlet (a vacuum pump stream) takes the speed as `endpoint[N].pump.speed` [m³/s] (alias `step[<step>].<end>[<stream>].pump.speed`, registry bounds 0 to 1 m³/s). The suction volumetric flow is the smaller of the flow $Q_W$ that the power drives (the work equation above) and the speed:

$$
Q_1 = \min(Q_W,\ S), \qquad \dot n = Q_1\thinspace C_f(P_1, T_1)\thinspace f,
$$

$C_f(P_1, T_1)$ is the gas concentration at the bed-end face: $P_1/(R T_1)$ for an ideal gas. $f$ is the [ultimate-pressure](#ultimate-pressure-of-a-vacuum-pump) factor. Where $Q_W$ and $S$ are within $d = 0.02\thinspace S$ of each other, the engine rounds the minimum to $(Q_W + S)/2 - (Q_W - S)^2/(4d) - d/4$ (`SpeedLimitedFlow`). Thus the residual stays smooth for the integrator.

The logged shaft power is the power for the flow that the pump moves: $W\thinspace Q_1 / Q_W$. It is $W$ while the power limits the flow. It is less while the speed limits the flow. It is near zero while the bed end is at or above the discharge pressure, where the pump moves gas without compression. The energy KPIs count this power.

Two uses:

- **A pump with a power limit and a speed limit.** Give the motor power and the speed of the pump. The pump runs at its speed near the atmospheric pressure, and at its power at low suction pressure.
- **A pump that its speed drives.** Give the speed and a power much larger than the pump uses (for example 10 times). The flow is then $S\thinspace P_1 / (R T_1)$ at all pressures, and the power follows from the flow. A power that unloads at the discharge pressure, $W_{max}(1 - P/p_{atm})$, does not start when the bed end is above the discharge pressure. This pump also starts then.

The default, 0, sets the speed off: the flow follows the power only. A deck saved before 0.19 loads with the speed off. The engine refuses a negative value. An inlet (compressor) stream has no speed.

```python
import skarstrom as sk

sim = sk.examples.Perez2019_A.load()
evac = sim.steps["Evacuation"]
evac.bottom.set_streams("outlet", [sk.PumpStream("Vacuum pump", power=100,
                                                 pump=sk.Pump("vacuum_pump", efficiency_model="vacuum_pump",
                                                              discharge_pressure=1e5, speed=2e-4))])
sim.run(cycles=1)
flow = sim.stream_series(2, "Vacuum pump", "molar_flow_rate")   # step 2: Evacuation
print(abs(flow.values).max())   # mol/s, at most S P1 / (R T1)
```

### Pressure setpoint of a pump

!!! note "New in 0.28"

A pilot plant usually puts a control valve between the bed and the vacuum pump. A PID controller opens and shuts the valve to hold the bed pressure at a **setpoint**. The pump runs at full speed behind the valve. A valve stream gives the pressure, but not the limit of the pump. A pump stream gives the limit, but not the setpoint. A pump stream with a pressure setpoint gives the two.

Set `endpoint[N].use_setpoint` (alias `step[<step>].<end>[<stream>].use_setpoint`) on a Pump stream. The registry then lists the setpoint as a pressure profile, with the same leaves as the pressure of a valve: `endpoint[N].pressure` for a constant, or `pressure_<kind>_<field>` for a ramp (refer to [Profile parameter paths](#profile-parameter-paths)). A ramp starts from the bed-end pressure at the start of the step. `SetProfileKind` with the pressure target (Python: `sim.edit.set_profile_kind(endpoint, "pressure", kind)`) changes the kind.

The engine models the controller as a proportional valve. It multiplies the flow of the pump (the power, the [speed](#pumping-speed-of-a-vacuum-pump) and the [ultimate pressure](#ultimate-pressure-of-a-vacuum-pump), as above) by the valve opening $w$ (`PumpSetpointWeight`):

$$
w = x^2 (3 - 2x), \qquad x = \operatorname{clamp}\left(\frac{P_1 - p_{set}(t)}{b}, 0, 1\right)
$$

for a vacuum pump (an outlet), and $x = (p_{set} - P_1)/b$ for a compressor (an inlet). $P_1$ is the bed-end face pressure. $b$ is the **proportional band** `endpoint[N].proportional_band` [Pa]. The valve is fully open when the bed is $b$ or more from the setpoint on the side of the pump (above it for a vacuum pump). It is shut at the setpoint. The smoothstep keeps the residual smooth for the integrator. The default band, 0, is 1 % of the setpoint, at least 100 Pa.

Thus:

- **A pump that can keep up** takes the bed to the setpoint. The bed then stays in the band, $p_{set} \le P_1 \le p_{set} + b$ for a vacuum pump.
- **A pump that cannot keep up** runs fully open, at its power or speed. The bed then stays above the setpoint, and the flow is the same as without a setpoint.

The logged shaft power is $w$ times the power of the pump [as above](#pumping-speed-of-a-vacuum-pump): the pump moves the gas that passes the valve at the same pressures and efficiency. The engine takes the suction of the pump at the bed-end pressure. Thus it does not charge the pressure drop over the control valve to the pump.

The setpoint is off by default (`use_setpoint = false`), and a deck saved before 0.28 loads with it off. The engine refuses a negative band and a setpoint (a constant, or the end of a ramp) that is not more than 0.

```python
import skarstrom as sk

sim = sk.examples.Perez2019_A.load()
evac = sim.steps["Evacuation"]
evac.bottom.set_streams("outlet", [sk.PumpStream("Vacuum pump", power=100, setpoint=5e3,
                                                 pump=sk.Pump("vacuum_pump", efficiency_model="vacuum_pump",
                                                              discharge_pressure=1e5, speed=2e-4))])
sim.run(cycles=1)
```

---

## Lines: named sources and sinks

!!! note "New in 0.29"
    Lines (`line[N].*`, `sim.lines`, `sim.add_line`, `endpoint.set_line`, `sim.edit.make_lines`) and
    the name of a pressure boundary (`sim.edit.set_pressure_boundary_name`).

A **line** is a named place outside the beds: the feed gas, a vent, a vacuum header. It has one pressure, one temperature and one composition. The steps that use the same line then use the same values, and you set each value one time. A **source** feeds inlets. A **sink** takes the gas of outlets.

A line has no volume and no dynamics. Before each run, the engine copies its values to the endpoints that refer to it. A deck with lines thus gives the same results as a deck with the same values at each endpoint.

| Parameter | Path | Unit | Default |
|---|---|---|---|
| Pressure | `line[N].pressure` | Pa | 100000 |
| Temperature | `line[N].temperature` | K | 293 |
| Composition | `line[N].y[<component>]` | - | the first component pure (`build::AddLine`, `sim.add_line`: 0) |

The line sets these values of an endpoint:

| Endpoint | From the pressure of the line | From the temperature and the composition of the line |
|---|---|---|
| Set-flow stream | nothing | temperature, composition |
| Valve stream | the pressure outside the valve | temperature, composition |
| Pump stream, or a boundary with a pump | the suction pressure (inlet) or the discharge pressure (outlet) | temperature, composition |
| Pressure boundary | nothing: the boundary keeps its own pressure at the bed end | temperature, composition |

- **Ramps.** A ramp keeps its shape and its ramp time on the endpoint. The line gives its final value.
- **Setpoint.** A [pump setpoint](#pressure-setpoint-of-a-pump) is a pressure of the bed end, so it stays on the endpoint.
- **Registry.** The registry lists a value that the line gives at the line only. For example, a feed valve with a line has no `endpoint[N].temperature`.
- **Sinks.** Gas that flows back into the bed has the state of the bed end, not that of the sink. Only a backflow that feeds another stream of the same end uses the composition of the sink (see [Backflow through an outlet](#backflow-through-an-outlet)).
- **Limits.** An inlet takes a source and an outlet takes a sink. An endpoint with a connection or a [buffer tank](#drawing-gas-from-another-step-buffer-tank) gets its gas from another step, so it cannot also have a line. The deck checks refuse these cases.

```python
import skarstrom as sk
from skarstrom import ureg as u

sim = sk.examples.Perez2019_A.load()
print(sim.lines)                              # the example decks name their sources and sinks
for line in sim.lines:
    print(line.name, line.kind, line.pressure, [e.name for e in line.endpoints])

stack = sim.add_line("Stack", "sink", pressure=1.013 * u.bar, y={"N2": 1.0})
print(stack.id, sim.get("line[Stack].pressure"))
```

To make the lines of a deck that has none, call `sim.edit.make_lines()`. It groups the endpoints of one direction that have the same outside pressure, temperature and composition. Two values are the same when they are the same number or the same expression text. Thus `1 [bar]` and `100000` give two lines. A line takes the name of its first stream that has a name. An endpoint with a connection or a buffer tank stays as it is. The results of the deck do not change. A deck from an earlier release has no lines until you make them.

A pressure boundary has no stream name. Give it a name with `sim.edit.set_pressure_boundary_name(endpoint, "Product end")`. The name is a label for the views and the messages. The logs, the KPIs and the references do not use it.

---

## Drawing gas from another step (buffer tank)

An inlet can take the gas that *another step produced*, instead of values that you enter. Set **Use buffer tank from another step** under **Inlet Source**. Then select the source step and endpoint, and set the percentage of the moles of that step to draw (`endpoint[N].buffer_tank.percentage`, 0 to 100 %, default 100). In Python, use `inlet.set_buffer_tank(source, percentage=)`. An endpoint with a connection cannot have a buffer tank.

The averaged [light reflux and recycle](light-reflux-recycle.md) use the buffer tank. That page gives the averaging equations. Before the first run of the source step, the inlet uses its own temperature, composition and flow (the first-cycle assumption). After that run, the gas enters at the temperature of the tank, and `endpoint[N].temperature` has no effect. To bring the gas to `endpoint[N].temperature`, set the [heater](#heater-on-a-buffer-tank-inlet) to on.

| Inlet | Takes from the tank |
|---|---|
| Set-flow stream | the flow, the temperature and the composition |
| Valve stream, Pump stream or Pressure inlet | the temperature and the composition only. The flow follows the valve law, the pump power or the boundary pressure. |

### Heater on a buffer-tank inlet

!!! note "New in 0.29"
    `endpoint[N].buffer_tank.heater`, the `heater` argument of `set_buffer_tank`, and the stream variable `heater_duty`.

A heater between the tank and the inlet brings the gas of the tank to the set temperature of the inlet. For example, it heats the gas of a cooling step before that gas regenerates the bed. Set `endpoint[N].buffer_tank.heater` to `true` (default `false`).

- **Temperature.** The gas enters at `endpoint[N].temperature`, or at its [profile](#inlet-temperature-profile), in every cycle. The composition and the flow come from the tank as before.
- **Cooling.** If the set temperature is below the temperature of the tank, the heater is a cooler.
- **Inlets.** The heater operates on a set-flow stream, a valve stream, a pump stream and a Pressure inlet. It is upstream of the valve and of the compressor. A compressor then draws the gas at the set temperature.

The duty is the change of the enthalpy of the gas that enters the bed:

$$
\dot Q = \sum_i \dot n_i \left[h_i(T_\text{set}) - h_i(T_\text{tank})\right]
$$

| Symbol | Meaning | Unit |
|---|---|---|
| $\dot Q$ | duty, positive when the heater heats the gas (`InletHeaterDuty` in `core/src/solver/kpi_quadrature.cpp`) | W |
| $\dot n_i$ | molar flow of component $i$ into the bed | mol/s |
| $h_i$ | molar enthalpy of the energy balance. A real gas adds its residual enthalpy at the bed-end pressure. | J/mol |
| $T_\text{set}$ | temperature of the inlet | K |
| $T_\text{tank}$ | mean temperature of the source endpoint in its last run | K |

The duty is 0 in these conditions:

- The source step has not run. There is no tank temperature. The gas enters at the set temperature and the engine does not count its heat.
- Gas leaves the bed through the inlet.
- The run is [isothermal](energy-balance.md#isothermal-mode).

The engine reports the duty in these places:

- `sim.stream_series(step, stream, "heater_duty")`: the duty in W against time.
- The KPIs [`thermal_energy` and `cooling_duty`](performance-metrics.md#energy-the-three-figures-and-their-units), and their values for each step.
- C++: `EndpointIntegrals::heater_heat_in` and `heater_heat_out` [J] for each endpoint, `StepHeatDuty::inlet_heater_heat_in` and `inlet_heater_heat_out` [J] for each step, and `StepThermalDuty::inlet_heater_heating` and `inlet_heater_cooling` [J].

The heater has no power limit, no efficiency and no pressure drop.

```python
import skarstrom as sk

sim = sk.Simulation.new(title="heated tank gas")
sim.add_component("Nitrogen")
cool = sim.add_step("Cool", time=20)
cool.top.set_streams("outlet", [sk.Stream("Warm gas", flow=sk.velocity(0.02))])
regenerate = sim.add_step("Regenerate", time=20)
regenerate.top.set_streams("inlet", [sk.Stream("Hot gas", flow=sk.velocity(0.02), y={"Nitrogen": 1.0}, temperature=353.15)])
inlet = regenerate.top["Hot gas"]
inlet.set_buffer_tank(cool.top["Warm gas"], heater=True)
print(inlet.buffer_tank.heater, inlet.temperature)   # True 353.15
```

### Pressure cap on a buffer-tank inlet

!!! note "New in 0.22"
    `endpoint[N].buffer_tank.max_pressure` and the `max_pressure` argument of `set_buffer_tank`.

A set-flow stream that draws from a buffer tank supplies the tank flow at all bed pressures. Set `max_pressure` (Pa, 0 = no cap, registry bounds 0 to 1e7 Pa) to stop the inflow at a bed-end pressure:

1. The stream supplies the tank flow until the bed-end face pressure reaches the cap.
2. The face then stays at the cap. The inflow decreases to the flow that the bed takes at that pressure.

The closure is the smooth weight `InflowPressureCapWeight` of a [connected replay with a cap](connecting-beds.md#limiting-a-replayed-inflow). The weight is 1 below the cap minus a band and 0 at the cap. Between the two it is the C1 step $x^2(3 - 2x)$ with $x = (p_{max} - P_f)/\text{band}$. The band is 0.1 % of the cap, and at least 10 Pa. The gas that the stream does not supply stays in the tank. The cap also applies to the first-cycle assumption, before the first run of the source step.

Valve and Pump streams refuse the cap. The registry does not list the cap for a Pressure inlet, and a Pressure inlet does not use it. The engine refuses a negative or non-finite cap.

```python
import skarstrom as sk
from skarstrom import ureg as u

sim = sk.Simulation.new(title="buffer tank cap")
sim.add_component("Nitrogen")
produce = sim.add_step("Produce", time=20)
produce.top.set_streams("outlet", [sk.Stream("Product", flow=sk.velocity(0.02))])
lpp = sim.add_step("LPP", time=20)
lpp.top.set_streams("inlet", [sk.Stream("LPP in", flow=sk.velocity(0.0), y={"Nitrogen": 1.0}, temperature=298)])
inlet = lpp.top["LPP in"]
inlet.set_buffer_tank(produce.top["Product"], percentage=50, max_pressure=1.02 * u.bar)
print(inlet.buffer_tank.max_pressure)   # Pa
```

---

Next, read how to couple two beds in [Connecting Beds](connecting-beds.md).
