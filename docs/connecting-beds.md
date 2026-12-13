# Connecting Beds

Real PSA/TSA processes use several beds so that one can produce while another regenerates, and beds exchange gas with each other (equalisation, product pressurisation, reflux). Skarstrom captures these multi-bed interactions through **connections** between steps.

## How multi-bed processes are represented

Skarstrom solves **one bed** in detail, marching a single column through its sequence of [steps](cycles.md). A multi-bed process is modelled by laying all the relevant steps out on **one timeline** and **connecting** the steps that exchange gas. Each connection lets one step's boundary read the gas the *other* step produces.

Because the interacting steps are connected as a pair, a step that receives gas (say a pressurisation step) is linked to the step that supplies it (a producing step), and the simulator reproduces the coupled behaviour of the two beds without solving both columns simultaneously.

> **The coupling is lagged.** A connected boundary reads its partner's log from the partner's **most recent run**, linearly interpolated at the same time since the start of the step. Each step clears its own log when it starts. So the lag depends on the order of the two steps in the cycle: when the partner step comes **later** in the cycle, its most recent run is from the previous cycle (a lag of one cycle); when it comes **earlier**, its most recent run is from the current cycle. Until the partner has run once, there is no logged partner data, so that side falls back to the values you entered (the *first-cycle assumptions*); this happens only in the first cycle, and only for the side whose partner comes later. At cyclic steady state each run repeats the previous one, so the lagged coupling gives the coupled solution. Expect the first cycle or two to be approximate; the solution becomes self-consistent as it approaches [cyclic steady state](cyclic-steady-state.md).
>
> **Moles are conserved across a connection only at cyclic steady state.** Each side computes its own flow from the other side's log, not from the other bed's current state. A connected valve's flow uses the partner's logged pressure, and the two valves of a pair give equal and opposite flows only when the logs agree with the current runs. A Pressure inlet takes only the temperature and composition from its partner: its flow follows its own pressure profile, not the partner's outflow. A *None* stream copies the partner's logged flow, which equals the partner's current flow only when the runs repeat. The opt-in [replay options](#limiting-a-replayed-inflow) change the copied flow on purpose, and the moles then do not balance even at cyclic steady state. Before cyclic steady state, the gas that enters one bed through a connection is in general not the gas that left the other.

!!! note "New in 0.9"
    The warning `settings.warn_connection_pressure` reports gas that passes through a connection from the lower to the higher pressure.

### Pressure order through a connection

A connected endpoint replays its partner's previous run: a flow stream replays the partner's flow, and a pressure boundary follows its own profile. Neither checks the pressures of the two beds, so gas can pass from the lower to the higher pressure, for example when a producing bed falls below the bed that its light product pressurises. The engine reports this but does not prevent it.

At the end of a run, the warning **Connection pressure** (`settings.warn_connection_pressure`) reports gas that enters a bed through a connection while that bed's end pressure is more than 1 kPa above the partner's logged pressure at the same instant, by more than 0.1 % of the cycle feed in one step, in the last cycle. Pump streams are not checked. A valve stream on a connection sets its flow from the pressure difference, so it passes gas from the higher to the lower pressure by its own law.

**A set-flow connection is a replayed flow, not a pressure-driven one.** A *None* stream connected to a Pressure inlet (the usual [light-product pressurisation](light-product-pressurization.md)) draws from its bed what the receiving step took in during its last run, at the same time in the step. Nothing in the donor bed depends on its own pressure, so the draw goes on when the donor has fallen below the receiver. This is hidden while ambient gas can back-feed the donor's end, for example through an unchecked vent valve on the same end (the [`outlet_backflow`](solver-settings.md) warning reports that gas). With the vent's [check valve](boundary-conditions.md#check-valve) on, the donor must supply the draw from its own gas, and its pressure can fall far below the receiver's. On `Perez2019_D1` with both vents checked (`endpoint[2]` and `endpoint[5]`), the Feed 1 top falls from 1.013 to 0.53 bar at cyclic steady state, and about 30 % of the LPP gas passes from the lower to the higher pressure.

When the **Connection pressure** warning reports such flow, the results of that connection are not physical. Model the transfer with a pressure-driven connection instead: a [valve stream on each side](pressure-equalization.md), as in `Perez2019_CaseStudy_Base_LPP`. Each valve then passes gas from the higher to the lower pressure by its own law, and the flow stops when the pressures meet.

### Limiting a replayed inflow

!!! note "New in 0.21"
    The replay options `endpoint[N].connection.max_pressure` and `endpoint[N].connection.non_negative`, and the `max_pressure` and `non_negative` arguments of `sim.connect`.

A set-flow (*None*) stream that is connected replays its partner's logged flow as it is, in both directions. Two options limit what the replay delivers into the stream's own bed. They are off by default, and with both off the replay is unchanged.

- **`max_pressure`** (Pa; 0 = no cap). The replayed inflow is delivered until the bed-end face pressure reaches the cap. Then the face is held at the cap and the inflow drops to what the bed takes at that pressure. The closure is a smooth weight on the inflow: 1 below `max_pressure` minus a band, 0 at `max_pressure`, and a C1 step between them. The band is 0.1 % of the cap, at least 10 Pa. A closed bed settles inside the band. The cap acts only on gas that enters the bed. A replayed back-flow, which draws gas out of the bed, is not changed by it. This is the pressure-capped buffer inlet of other codes (for example `BufferInlet(record, max_pressure=P_H)`).
- **`non_negative`** (forward only). The replay flows only in the stream's own direction: into the bed for an inlet stream, out of it for an outlet stream. A partner's flow in the other direction (for example a donor valve that draws gas back after the beds have equalised) is clipped to zero, so it does not drain the receiving bed.

Both options act on a set-flow stream only. A valve or pump stream sets its flow from the pressures, and the checks refuse the options on one.

**The options give up the mole balance of the pair.** The partner's run does not read them, so its log is not changed:

- With `max_pressure`, the gas that the partner logged as given but this bed did not take is not delivered. It stays in the partner's log: it left the partner's bed and enters no bed. The pair loses it, as through a vent.
- With `non_negative`, the gas that the partner drew back into its bed through the connection is not taken from this bed. The pair gains it from outside.

Each column still conserves its own moles, so the cycle mole balance of the bed (`mass_balance_error` in the KPIs) and the run-health checks do not show this; the engine gives no warning for it. Measure it from the two endpoints' stream logs: the moles that leave the partner's bed minus the moles that enter this bed, over the step. At cyclic steady state the difference is the gas that the option removed (positive) or added (negative) in each cycle.

For a cap that does not lose gas, use a [buffer tank](boundary-conditions.md#drawing-gas-from-another-step-buffer-tank) with `max_pressure`: there the gas that is not delivered stays in the tank.

<!-- doc-setup
import skarstrom as sk
sim = sk.examples.Vysyaraju2024_PSA_exp1.load()
sim["layer[1].cells"] = 10
-->

```python
import numpy as np
from skarstrom import ureg as u

# PER takes in, through its top, the gas that PED gives; "PER in" is its set-flow stream.
per_in = sim.steps["PER"].top
print([s.name for s in per_in.streams])
receiver = per_in.streams[0]
receiver.connection.max_pressure = 3 * u.bar
receiver.connection.non_negative = True
sim.run(cycles=2)

def moles_out_of_bed(step, name):
    """Moles that leave the bed through one endpoint over the step [mol]."""
    s = next(s for s in sim.streams() if s["step_name"] == step and s["name"] == name)
    f = sim.stream_series(s["step"], name, "molar_flow_rate")
    sign = 1.0 if s["location"] == "top" else -1.0   # the series is positive upwards
    return float(np.trapezoid(sign * f.values, f.time))

donor = sim.steps["PED"].top.streams[0].name
given = moles_out_of_bed("PED", donor)
taken = -moles_out_of_bed("PER", receiver.name)
print(f"given {given:.4g} mol, taken {taken:.4g} mol, not conserved {given - taken:.3g} mol")
```

The same options are set when the pair is made: `sim.connect(a, b, max_pressure=1.02 * u.bar, non_negative=True)` sets them on each set-flow stream of the pair. On the command line, use the paths: `--set "endpoint[N].connection.max_pressure=1.02 [bar]"`.

### Composition through a connection

The connected inlet takes in the gas that its partner logged: the bed-end composition of the partner's outlet at the same step-relative time. The logged mole fractions keep their sign. A component that is absent from the cycle can sit at solver noise of either sign at a bed end, and the partner's component flow keeps that signed value. Before 0.19 the log clipped negative values at zero, so the receiving bed took in only the positive half of the noise and an absent component crept up from cycle to cycle, at the level of the integrator tolerance. A logged mole fraction can therefore be slightly negative, at round-off or tolerance level.

## Making a connection

Connections are stored in the deck with the cycle (each connected endpoint carries a pair id).

1. Give each of the two steps a boundary of the right kind (for example a valve stream on each, or a producing stream on one and a matching inlet on the other).
2. Connect the **From** step and endpoint to the **To** step and endpoint (in C++, `MakeMutualConnection`; front ends offer a connection editor; `adsim/objects/deck_edit.h` has the helpers that disconnect a pair cleanly).
3. Press **Connect**. The pair now appears under **Connected Endpoints**, where you can **Disconnect** it.

What passes through the connection depends on the endpoint types:

| Connected endpoint | Reads from its partner |
|--------------------|------------------------|
| Flow stream (no device) | Molar flow (with its sign; optionally capped or forward only, see [Limiting a replayed inflow](#limiting-a-replayed-inflow)), temperature and composition |
| Valve stream | The partner's pressure, used as the driving pressure (the bed-end face pressure, or the end-cell pressure with `settings.valve_bed_pressure` = `end_cell`); temperature and composition at an inlet |
| Pump stream | The partner's pressure (suction/discharge); temperature and composition at an inlet |
| Pressure boundary | Inlet temperature and composition |

### Rules

- **Interacting steps must have equal step time.** Two connected steps represent two beds acting at the same time, so their durations must match.
- A pressure boundary can connect to a flow/valve/pump stream, but **two pressure boundaries cannot be connected to each other** — one side must set the flow.
- An endpoint cannot connect to itself or to another endpoint of the same step.
- An endpoint can either be part of a live connection **or** use a [buffer-tank source](light-reflux-recycle.md#buffer-tank-averaging) — not both.

## Two ways to couple

Skarstrom offers two coupling mechanisms, suited to different purposes:

- **Interacting-step connections** (this page) reproduce the *instantaneous* profile of the partner stream through the step, using the time series of the partner's most recent run. Use these when the timing of the exchange matters — equalisation, direct product pressurisation, direct reflux.
- **Buffer-tank sources** feed an inlet with the *time-averaged* gas (total moles, average temperature and composition) produced by another step's endpoint over its last run. This models a well-mixed surge tank between the two beds. See [Light Reflux & Recycle](light-reflux-recycle.md).

---

The following pages show these tools applied to specific process steps:

- [Pressure Equalisation](pressure-equalization.md)
- [Light Product Pressurisation](light-product-pressurization.md)
- [Light Reflux & Recycle](light-reflux-recycle.md)
