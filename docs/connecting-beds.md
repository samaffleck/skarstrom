# Connecting Beds

This page describes **connections** between steps. It tells how the engine models a multi-bed process with one bed and what a connected endpoint reads from its partner. It also gives the limits of the lagged coupling and the replay options of a set-flow inflow. Read [Cycles](cycles.md) and [Boundary Conditions](boundary-conditions.md) first. The pages [Pressure Equalisation](pressure-equalization.md), [Light Product Pressurisation](light-product-pressurization.md) and [Light Reflux & Recycle](light-reflux-recycle.md) apply connections to specific steps.

A PSA or TSA plant has several beds. One bed produces while another bed regenerates, and the beds exchange gas (equalisation, product pressurisation, reflux). The engine models these exchanges with **connections** between steps.

**Source files.**

| Item | File and function |
|---|---|
| Connection, pair id, replay options | `core/include/adsim/boundary_conditions/connection.h` (`Connection`, `MakeMutualConnection`) |
| Replay of a connected set-flow stream, flow of a set-flow pair, pressure cap | `core/src/boundary_conditions/boundary_stream.cpp` (`BoundaryStream::GetMolarFlow`, `BoundaryStream::SetsConnectedFlow`), `core/include/adsim/boundary_conditions/boundary_stream.h` (`InflowPressureCapWeight`, `InflowPressureCapBand`) |
| Connected valve and pump streams | `core/src/boundary_conditions/boundary_stream.cpp` (`ValveBoundaryStream`, `PumpBoundaryStream`) |
| Connect and disconnect in a deck | `core/include/adsim/objects/deck_edit.h` (`ConnectEndpoints`, `DisconnectPair`, `RepairConnections`) |
| Checks before a run | `core/src/solver/cycle.cpp` (`Cycle::PerformChecks`, `CheckConnectionPartners`), `core/src/boundary_conditions/boundary_stream.cpp` (`NoReplayOptions`) |
| Connection pressure warning | `core/src/solver/operating_limits.cpp`, `core/include/adsim/solver/operating_limits.h` (`kConnectionPressureMargin`, `kConnectionReverseFlowFraction`) |
| Parameter paths | `core/src/parameters/parameter_registry.cpp` (`AddConnectionReplay`) |

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $P$ | Bed-end face pressure of the receiving bed | Pa |
| $P_\text{max}$ | Pressure cap of a replayed inflow (`endpoint[N].connection.max_pressure`) | Pa |
| $\Delta P_\text{band}$ | Width of the cap band, $\max(10\ \text{Pa},\ 10^{-3} P_\text{max})$ | Pa |
| $x$ | Scaled distance to the cap, $(P_\text{max} - P)/\Delta P_\text{band}$ | - |
| $w$ | Weight on the replayed inflow | - |

## How multi-bed processes are represented

The engine solves **one bed** in detail. It moves a single column through its sequence of [steps](cycles.md). To model a multi-bed process, put all the related steps on **one timeline** and **connect** the steps that exchange gas. A connection lets the boundary of one step read the gas that the *other* step makes.

The two steps of a connection are a pair. For example, a pressurisation step receives gas, and a feed step supplies it. The engine gets the coupled behaviour of the two beds without a simultaneous solution of the two columns.

!!! warning "The coupling is lagged"
    A connected boundary reads the log of its partner from the **most recent run** of the partner. The engine interpolates the log linearly at the same time from the start of the step. Each step clears its own log when it starts. Thus the lag depends on the order of the two steps in the cycle:

    - If the partner step comes **later** in the cycle, its most recent run is from the previous cycle. The lag is one cycle.
    - If the partner step comes **earlier** in the cycle, its most recent run is from the current cycle.

    Before the partner runs once, the partner has no log. That side then uses the values of its own boundary (the *first-cycle assumptions*). This occurs only in the first cycle, and only on the side whose partner comes later.

    One endpoint does not read a flow from its partner: the outlet of a [set-flow pair](#two-set-flow-streams). It uses its own flow in each cycle.

    At cyclic steady state, each run is the same as the previous run. Thus the lagged coupling gives the coupled solution. The first one or two cycles are approximate. The solution becomes self-consistent as the run approaches [cyclic steady state](cyclic-steady-state.md).

!!! warning "Moles are conserved across a connection only at cyclic steady state"
    Each side calculates its own flow from the log of the other side, not from the current state of the other bed.

    - A connected valve calculates its flow from the logged pressure of its partner. The two valves of a pair give equal and opposite flows only when the logs agree with the current runs.
    - A connected pressure inlet takes only the temperature and the composition from its partner. Its flow follows its own pressure profile, not the outflow of the partner.
    - A connected *None* (set-flow) stream copies the logged flow of its partner. This flow is equal to the current flow of the partner only when the runs repeat. If the two ends are set-flow streams, only the inlet copies (see [Two set-flow streams](#two-set-flow-streams)).
    - The optional [replay options](#limiting-a-replayed-inflow) change the copied flow on purpose. With them, the moles do not balance, also at cyclic steady state.

    Before cyclic steady state, the gas that enters one bed through a connection is in general not the gas that left the other bed.

### Pressure order through a connection

A connected endpoint replays the previous run of its partner. A flow stream replays the flow of its partner, or sets the flow of a [set-flow pair](#two-set-flow-streams). A pressure boundary follows its own profile. Neither endpoint compares the pressures of the two beds. Thus gas can flow from the lower to the higher pressure. For example, a feed bed can fall below the pressure of the bed that its light product pressurises. The engine reports this flow but does not prevent it.

The warning **Connection pressure** (`settings.warn_connection_pressure`, on by default) examines the last cycle at the end of a run. It reports a connected endpoint when both of these conditions are true:

1. Gas enters the bed through the endpoint while the bed-end pressure is more than 1 kPa (`kConnectionPressureMargin`) above the logged partner pressure at the same time.
2. The moles of that gas in one step are more than 0.1 % (`kConnectionReverseFlowFraction`) of the cycle feed.

The warning does not examine pump streams, because a pump raises the pressure by design. A valve stream on a connection calculates its flow from the pressure difference. Thus a valve passes gas from the higher to the lower pressure by its own law.

**A set-flow connection is a replayed flow, not a pressure-driven flow.** The usual [light-product pressurisation](light-product-pressurization.md) connects a *None* stream to a pressure inlet. The *None* stream takes from its bed the gas that the receiving step took in during its last run. It takes the gas at the same time in the step. The draw does not depend on the pressure of the donor bed. Thus the draw continues when the donor pressure falls below the receiver pressure.

Ambient gas can hide this effect. For example, an unchecked vent valve on the same end of the donor lets ambient gas flow back into the donor. The [`outlet_backflow`](solver-settings.md) warning reports that gas. With the [check valve](boundary-conditions.md#check-valve) of the vent on, the donor must supply the draw from its own gas. Its pressure can then fall far below the receiver pressure. Example: on `Perez2019_D1` with both vents checked (`endpoint[2]` and `endpoint[5]`), the top pressure of Feed 1 falls from 1.013 to 0.53 bar at cyclic steady state. About 30 % of the LPP gas then flows from the lower to the higher pressure.

When the **Connection pressure** warning reports such a flow, the results of that connection are not physical. Use a pressure-driven connection for the transfer: a [valve stream on each side](pressure-equalization.md), as in `Perez2019_CaseStudy_Base_LPP`. Each valve then passes gas from the higher to the lower pressure by its own law, and the flow stops when the pressures are equal.

### Two set-flow streams

In most connections, one end gets its flow from a pressure: a valve stream, a pump stream or a pressure boundary. A set-flow (*None*) stream on the other end replays that flow. When the two ends are set-flow streams, no pressure sets the flow. The deck sets it, on one end:

- **The outlet sets the flow of the pair.** It uses its own flow (`endpoint[N].molar_flow`, `endpoint[N].velocity`, and so on) in each cycle. It does not read the log of the inlet.
- **The inlet replays the logged flow of the outlet.** The engine uses the flow of the inlet only as the first-cycle assumption, before the outlet runs once.
- If the two streams have the same direction, the stream with the lower endpoint ID sets the flow. The other stream replays it.

The [deck view](deck-view.md#stream-connections) gives this for each connected stream: its `connection.flow_role` is `sets` or `replays`. *New in 0.29.*

Thus, to change the flow, change the flow of the outlet. A change of the flow of the inlet does not change the cyclic steady state. To keep the two values equal, use one [user variable](python.md) in the two flows.

The engine evaluates the flow of the outlet at each time. A velocity or a volumetric flow thus follows the gas at the bed end of the outlet. A run from an earlier [cycle state](cyclic-steady-state.md#warm-starts-after-an-edit) uses the flow of the deck, not the flow of the run that made the state.

!!! note "Changed in 0.28"
    Before, each end replayed the log of the other end. The step that ran first in the first cycle set the flow, and no later cycle read the flow of the deck. This had three effects:

    - A warm-started run kept the flow of the earlier run after an edit.
    - A velocity or a volumetric flow stayed at the moles of the first cycle.
    - If the inlet step came before the outlet step, the flow of the inlet set the flow of the pair. The results of such a deck change if the two flows are different.

### Limiting a replayed inflow

!!! note "New in 0.22"
    The replay options `endpoint[N].connection.max_pressure` and `endpoint[N].connection.non_negative`, and the `max_pressure` and `non_negative` arguments of `sim.connect`.

A connected set-flow (*None*) stream replays the logged flow of its partner without change, in the two directions. (The outlet of a [set-flow pair](#two-set-flow-streams) replays nothing, so the options have no effect on it.) Two options limit the gas that the replay delivers into the bed of the stream. The two options are off by default. With the two options off, the replay does not change.

| Option | Parameter path | Unit | Default | Suggested bounds |
|---|---|---|---|---|
| Pressure cap | `endpoint[N].connection.max_pressure` | Pa | 0 (no cap) | 0 to 10⁷ |
| Forward only | `endpoint[N].connection.non_negative` | - | `false` | - |

The registry lists these paths only for a connected endpoint.

- **`max_pressure`.** The replay delivers the inflow until the bed-end face pressure $P$ reaches the cap $P_\text{max}$. The face then stays at the cap, and the inflow falls to the flow that the bed takes at that pressure. The engine multiplies the inflow by a smooth weight:

    $$
    w = \begin{cases} 1 & x \ge 1 \\ x^2 (3 - 2x) & 0 < x < 1 \\ 0 & x \le 0 \end{cases}
    \qquad x = \frac{P_\text{max} - P}{\Delta P_\text{band}}, \quad \Delta P_\text{band} = \max(10\ \text{Pa},\ 10^{-3} P_\text{max})
    $$

    The weight is C¹. A closed bed settles inside the band $[P_\text{max} - \Delta P_\text{band},\ P_\text{max}]$. The cap acts only on gas that enters the bed. It does not change a replayed back-flow, which takes gas out of the bed. In the first cycle, the cap also acts on the first-cycle assumption of a connected inlet stream. Other codes call this model a pressure-capped buffer inlet (for example `BufferInlet(record, max_pressure=P_H)`).
- **`non_negative`** (forward only). The replay flows only in the direction of the stream: into the bed for an inlet stream, out of the bed for an outlet stream. The engine sets a partner flow in the other direction to zero. Example: a donor valve draws gas back after the beds equalise. With `non_negative`, this back-flow does not drain the receiving bed.

The two options act only on a set-flow stream. A valve stream or a pump stream calculates its flow from the pressures. The checks before a run refuse the options on such a stream.

**The options give up the mole balance of the pair.** The run of the partner does not read the options. Thus its log does not change:

- With `max_pressure`, the gas that the partner logged as delivered, but that this bed did not take, is not delivered. The gas stays in the log of the partner: it left the partner bed and enters no bed. The pair loses this gas, as through a vent.
- With `non_negative`, the gas that the partner drew back into its bed through the connection does not come from this bed. The pair gets this gas from outside.

Each column still conserves its own moles. Thus the cycle mole balance of the bed (`mass_balance_error` in the KPIs) and the run-health checks do not show the loss or gain. The engine gives no warning for it. To measure it, use the stream logs of the two endpoints:

1. Integrate the moles that leave the partner bed over the step.
2. Integrate the moles that enter this bed over the step.
3. Subtract the second value from the first value.

At cyclic steady state, a positive difference is the gas that the options remove in each cycle. A negative difference is the gas that the options add.

For a cap that does not lose gas, use a [buffer tank](boundary-conditions.md#drawing-gas-from-another-step-buffer-tank) with `max_pressure`. The gas that the tank does not deliver then stays in the tank.

<!-- doc-setup
import skarstrom as sk
sim = sk.examples.Vysyaraju2024_PSA_exp1.load()
sim["layer[1].cells"] = 10
-->

```python
import numpy as np
from skarstrom import ureg as u

# PER takes in, through its top, the gas that PED gives: its top is a set-flow stream.
receiver = sim.steps["PER"].top
receiver.connection.max_pressure = 3 * u.bar
receiver.connection.non_negative = True
sim.run(cycles=2)

def moles_out_of_bed(step):
    """Moles that leave the bed through the top endpoint of `step` over the step [mol]."""
    s = next(s for s in sim.streams() if s["step_name"] == step and s["location"] == "top")
    f = sim.stream_series(s["step"], s["name"], "molar_flow_rate")
    return float(np.trapezoid(f.values, f.time))   # the series is positive upwards: out through the top

given = moles_out_of_bed("PED")
taken = -moles_out_of_bed("PER")
print(f"given {given:.4g} mol, taken {taken:.4g} mol, not conserved {given - taken:.3g} mol")
```

You can also set the options when you make the pair: `sim.connect(a, b, max_pressure=1.02 * u.bar, non_negative=True)` sets them on each set-flow stream of the pair. If the pair has no set-flow stream, `sim.connect` raises a `ValueError`. On the command line, use the paths: `--set "endpoint[N].connection.max_pressure=1.02 [bar]"`.

### Composition through a connection

The connected inlet takes in the gas that its partner logged. This is the bed-end composition of the partner outlet at the same time from the start of the step. The logged mole fractions keep their sign. At a bed end, a component that is absent from the cycle can have a small value of either sign (solver noise). The component flow of the partner keeps that signed value.

Before 0.19, the log set negative values to zero. The receiving bed then took in only the positive half of the noise. Thus an absent component increased from cycle to cycle, at the level of the integrator tolerance. Thus a logged mole fraction can be slightly negative, at the level of round-off or of the tolerance.

## Making a connection

The deck stores the connections with the cycle. Each connected endpoint has a pair id. To connect two endpoints:

1. Give each of the two steps a boundary of the correct kind. For example, put a valve stream on each step, or put a *None* stream on one step and a pressure inlet on the other step.
2. Connect the two endpoints:
    - Python: `sim.connect(a, b)` or `sim.edit.connect(a, b)`. Each argument is an endpoint, a step end with one endpoint, or an endpoint ID.
    - C++: `ConnectEndpoints(data, endpoint_a, endpoint_b, err)` in `adsim/objects/deck_edit.h`, or `MakeMutualConnection` in `connection.h`.
3. To remove a pair in C++, call `DisconnectPair` (`deck_edit.h`). It disconnects the two endpoints together. In Python, `sim.edit.remove_stream` removes a stream with its connection.

What passes through the connection depends on the kind of the endpoint:

| Connected endpoint | Reads from its partner |
|--------------------|------------------------|
| Flow stream (*None*, no device) | Molar flow (with its sign, or capped or forward only: see [Limiting a replayed inflow](#limiting-a-replayed-inflow)), temperature and composition |
| Flow stream (*None*, no device), outlet whose partner is also a flow stream (*None*) | No flow: it sets the flow of the pair (see [Two set-flow streams](#two-set-flow-streams)) |
| Valve stream | The pressure of the partner, as the driving pressure: the bed-end face pressure, or the end-cell pressure with `settings.valve_bed_pressure` = `end_cell`. At an inlet, also the temperature and the composition |
| Pump stream | The face pressure of the partner, as the suction or discharge pressure. At an inlet, also the temperature and the composition |
| Pressure boundary | Inlet temperature and composition |

### Rules

`ConnectEndpoints` and `Cycle::PerformChecks` apply these rules:

- **Connected steps must have the same step time** (tolerance 0.01 s). Two connected steps are two beds that operate at the same time.
- A pressure boundary can connect to a flow, valve or pump stream. **Two pressure boundaries cannot connect to each other.** One side must set the flow.
- An endpoint cannot connect to itself.
- An endpoint can have only one partner.
- An endpoint can be part of a connection **or** use a [buffer-tank source](light-reflux-recycle.md#buffer-tank-averaging). It cannot do both.
- A step that [ends on a pressure](cycles.md#ending-a-step-on-a-pressure) cannot have a connected endpoint.
- The replay options are only for a set-flow stream.
- Each connected endpoint must have exactly one valid partner. If you remove or replace the partner, disconnect the endpoint and connect it again. `sim.edit.repair_connections()` disconnects each endpoint that has no partner.

The engine ignores the [check valve](boundary-conditions.md#check-valve) of a connected valve stream. The check valve acts only on an unconnected stream.

## Two ways to couple

The engine has two coupling mechanisms for different purposes:

- **Connections between steps** (this page) give the *instantaneous* profile of the partner stream through the step. They use the time series of the most recent run of the partner. Use a connection when the timing of the exchange is important: equalisation, direct product pressurisation, direct reflux.
- **Buffer-tank sources** feed an inlet with the *time-averaged* gas of an endpoint of another step over its last run. This gas has the total moles, the mean temperature and the mean composition of that run. This models a well-mixed surge tank between the two beds. See [Light Reflux & Recycle](light-reflux-recycle.md).

---

These pages apply connections to specific process steps:

- [Pressure Equalisation](pressure-equalization.md)
- [Light Product Pressurisation](light-product-pressurization.md)
- [Light Reflux & Recycle](light-reflux-recycle.md)
