# Light Reflux & Recycle

This page shows two ways to model a recycle of gas in a cycle. One way is a direct [connection](connecting-beds.md). The other way is a buffer tank that time-averages the gas. It also tells how the KPIs count recycled gas. Read [Connecting Beds](connecting-beds.md) first.

A recycle sends gas from one step back into a bed in another step. It makes a separation sharper, or it increases the purity or the recovery. The most common recycle is **light reflux** (a light-product purge). Part of the purified light product flows back through a bed during its low-pressure purge step and removes the heavy component. The engine has two models for a recycle. Select the model from the answer to this question: is the *timing* of the recycled stream important?

**Source files.**

| Item | File and function |
|---|---|
| Buffer tank source, percentage, pressure cap | `core/include/adsim/boundary_conditions/buffer_tank_source.h` (`BufferTankSource`), `core/src/boundary_conditions/buffer_tank_source.cpp` |
| Summary of the source endpoint over its last run | `core/src/boundary_conditions/cycle_endpoint_summary.cpp` (`ComputeSummary`) |
| Source of the inlet temperature and composition | `buffer_tank_source.h` (`SelectInletTemperature`, `SelectInletMoleFraction`) |
| Parameter paths | `core/src/parameters/parameter_registry.cpp` (`AddBufferTank`) |

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $p$ | Percentage of the source moles that the inlet takes (`endpoint[N].buffer_tank.percentage`) | % |
| $t_\text{src}$ | Duration of the last run of the source step | s |
| $t_\text{step}$ | Duration of the consumer step | s |
| $\dot n(t)$ | Axial molar flow at the source endpoint | mol s⁻¹ |
| $\dot n_i(t)$ | Axial molar flow of component $i$ at the source endpoint | mol s⁻¹ |
| $T(t)$ | Temperature at the source endpoint | K |
| $N$ | Net moles through the source endpoint over its last run | mol |
| $\dot n_\text{in}$, $T_\text{in}$, $y_{i,\text{in}}$ | Molar flow, temperature and mole fraction that the consumer inlet receives | mol s⁻¹, K, - |

## Direct light reflux (connection)

To model reflux, [connect](connecting-beds.md) a producing step to a purge step. The purge inlet then follows the producing stream at each time in the step. It uses the most recent run of the producing step (see [the lag rule](connecting-beds.md#how-multi-bed-processes-are-represented)). The example deck `FiveStepProductPurge` connects the stream `Purge Stream` of step `Feed2` to the stream `Purge stream` of step `Purge` in this way.

1. Give the two steps the **same step time**.
2. **Producing step.** On the light-product end, set a **Flow** boundary with direction **outlet**. Add a stream for the product to reflux, for example a *None* stream with a set molar flow. This flow is the reflux flow in each cycle (see [Two set-flow streams](connecting-beds.md#two-set-flow-streams)).
3. **Purge (reflux) step.** On the same end of the bed that you purge, set a **Flow** boundary with direction **inlet**. Add a stream. Set the light-product composition as the first-cycle assumption. The flow of a *None* stream here is also only a first-cycle assumption.
4. Connect the two streams (see [Making a connection](connecting-beds.md#making-a-connection)).

The connected purge inlet then copies the **molar flow, temperature and composition** of the producing stream. Thus the engine refluxes the bed with the real product gas. The copied flow keeps its sign. Gas that flowed back into the producing bed comes out of the purged bed. Thus the connection conserves moles when the logs of the two steps agree. This occurs at cyclic steady state.

Use a connection when the change of the reflux stream through the step is important. This is usually true for the sharp fronts of a purge step.

## Buffer-tank averaging

An inlet can also draw from a **buffer tank**. The buffer tank is a model of a well-mixed surge tank. The tank collects the gas from an endpoint of another step and feeds it back **time-averaged**. Use a buffer tank when a buffer vessel is between the beds. Also use it when only the mean recycled quantity is important, not its profile in time.

To set a buffer tank on an inlet:

- Python: `inlet.set_buffer_tank(source, percentage=40 * u.percent)`. `source` is the producing endpoint, for example `sim.steps["Feed"].top`. `set_buffer_tank(None)` removes the tank. See [the Python guide](python.md#pump-driven-streams-and-buffer-tanks).
- Parameters: `endpoint[N].buffer_tank.percentage` (%, 0 to 100, default 100) and `endpoint[N].buffer_tank.max_pressure` (Pa, 0 = no cap, default 0). The registry lists the paths only for an endpoint that has an active tank, and `max_pressure` only on a set-flow stream.
- Front ends: the inlet source settings of the endpoint (source step, source endpoint and percentage).

The inlet then receives that percentage of the total moles of the source, spread uniformly over the consumer step. The gas has the **mean temperature and the mean composition** of the last completed run of the source. Over that run:

$$
\dot n_\text{in} = \frac{p}{100}\thinspace \frac{\lvert N\rvert}{t_\text{step}}, \qquad N = \int_0^{t_\text{src}} \dot n\thinspace dt,
\qquad
T_\text{in} = \frac{\int_0^{t_\text{src}} \lvert\dot n\rvert\thinspace T\thinspace dt}{\int_0^{t_\text{src}} \lvert\dot n\rvert\thinspace dt},
\qquad
y_{i,\text{in}} = \frac{\int_0^{t_\text{src}} \dot n_i\thinspace dt}{N}
$$

- $N$ is the **net** quantity. The engine subtracts gas that flowed back in through the source endpoint.
- The engine sets a negative $y_{i,\text{in}}$ to zero, then normalises the mole fractions to a sum of 1.
- Only a *None* (set-flow) stream takes its flow from the tank. A *valve* stream, a *pump* stream and a pressure inlet take only the temperature and the composition of the tank (see [Boundary Conditions](boundary-conditions.md#drawing-gas-from-another-step-buffer-tank)).
- With `max_pressure`, the tank inflow of a set-flow inlet stops at that bed-end pressure. The gas that the tank does not deliver stays in the tank. See [Limiting a replayed inflow](connecting-beds.md#limiting-a-replayed-inflow) for the weight. *New in 0.22.*
- With `endpoint[N].buffer_tank.heater`, the gas enters at the temperature that you set on the inlet, not at $T_\text{in}$. The engine reports the duty. See [Heater on a buffer-tank inlet](boundary-conditions.md#heater-on-a-buffer-tank-inlet). *New in 0.29.*

!!! warning "Limits of the buffer tank"
    - The buffer tank is a **time-averaged re-injection model**. It is not a vessel with its own volume or pressure dynamics.
    - An endpoint can have a buffer tank or a [connection](connecting-beds.md), not both.
    - Until the source step completes a run, the inlet uses the temperature, the composition and the flow that you set on it (the first-cycle assumption).

## Accounting for recycle in KPIs

Recycled gas is not net product. In the [KPI configuration](performance-metrics.md#configuring-kpis), give the inlets that receive recycled product the **recycle** role: `sim.kpi.track(..., recycle=[...])` in Python. The recovery is then $(\text{product} - \text{recycled product}) / \text{feed}$. The purity stays the purity of the collected product. Do not also give a recycle inlet the product role. See [Performance Metrics](performance-metrics.md) for the exact definitions.
