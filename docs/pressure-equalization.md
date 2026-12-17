# Pressure Equalisation

This page shows how to model a pressure equalisation with two connected valve streams. Read [Connecting Beds](connecting-beds.md) first for the lag and the mole balance of a connection, and [Valves](boundary-conditions.md#valves) for the valve law.

A pressure equalisation connects a bed at the end of a high-pressure step to a bed at low pressure. Gas flows from the first bed to the second bed until their pressures come near to each other. An equalisation increases the recovery and decreases the compression work. Most multi-bed PSA cycles have one or more equalisations.

The engine has no separate equalisation object. Put a **valve stream on each bed** and [connect](connecting-beds.md) the two valves. The valves make the exchange pressure-driven: gas flows from the endpoint at the higher pressure to the endpoint at the lower pressure. The valve coefficient sets the rate. `Perez2019_CaseStudy_Base_LPP` uses the same valve-to-valve connection for a light product pressurisation.

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $\dot n_\text{out}$ | Molar flow out of the bed that releases gas | mol s⁻¹ |
| $C_v$ | Valve coefficient (`endpoint[N].valve.cv`, default 100). For the linear law, the flow in mol/s at a pressure difference of 1 bar | mol s⁻¹ bar⁻¹ |
| $P_\text{own}(t)$ | Bed-end pressure of this bed | Pa |
| $P_\text{partner}(t)$ | Logged bed-end pressure of the partner at the same time from the start of the step | Pa |
| $f(t)$ | Opening fraction of the valve ([opening ramp](boundary-conditions.md#opening-ramp)), 1 without a ramp | - |

## Setting it up

You need two steps with the **same step time**. The two steps are the two beds that equalise at the same time.

**Equalisation-down step** (the bed that releases gas):

1. On the end that connects to the other bed, set a **Flow** boundary with direction **outlet**. Add a **valve** stream.
2. Set the **valve coefficient** ($C_v$) and a downstream pressure. The engine uses this pressure only until the partner step runs once (the first-cycle assumption). After that, the valve uses the logged pressure of the partner.
3. Set the other end to **closed**.

**Equalisation-up step** (the bed that receives gas):

1. On the connecting end, set a **Flow** boundary with direction **inlet**. Add a **valve** stream.
2. Set the valve coefficient and an upstream pressure, temperature and composition as the first-cycle assumption.
3. Set the other end to **closed**.

**Connect them.** Connect the two valve endpoints (`sim.connect(a, b)`, see [Making a connection](connecting-beds.md#making-a-connection)). Each valve then uses the pressure of the *other* bed as its driving pressure. Thus gas flows from the higher to the lower pressure. Each side calculates the [valve law](boundary-conditions.md#valves) with the logged bed-end pressure of its partner, $P_\text{partner}(t)$. For the bed that releases gas, the linear (gas) law is:

$$
\dot n_\text{out} = f(t)\thinspace C_v\thinspace \frac{P_\text{own}(t) - P_\text{partner}(t)}{10^5\ \text{Pa}}
$$

For the bed that receives gas, the law is the same with the two pressures interchanged. A liquid deck must use the liquid (ISA) law instead (`endpoint[N].valve.law` = `liquid_isa`, see [Valves](boundary-conditions.md#valves)).

- **Pressure point.** The bed-end pressure is the face pressure by default. With `settings.valve_bed_pressure` = `end_cell`, the two sides use the pressure of the packed end cell.
- **Check valve.** The engine ignores the check valve of a connected valve stream. A connected valve passes gas in the two directions.
- **Mole balance.** Each side calculates its own flow. Thus the two flows are equal and opposite only when the logs agree with the current runs, which occurs at [cyclic steady state](cyclic-steady-state.md). Before that, the moles that leave one bed are in general not the moles that enter the other bed (see [Connecting Beds](connecting-beds.md#how-multi-bed-processes-are-represented)).

## Tuning

- The **valve coefficient** sets the rate of the equalisation. A small $C_v$ decreases the flow, and the pressures come near to each other slowly over the step. A large $C_v$ equalises the pressures almost immediately. Select $C_v$ together with the step time, so that the beds reach the necessary intermediate pressure at the end of the step.
- For more than one equalisation stage, add more step pairs. Each pair equalises to a lower pressure level.

!!! warning "The coupling is lagged"
    The coupling has a [lag](connecting-beds.md#how-multi-bed-processes-are-represented) of up to one cycle. The lag depends on the order of the two steps. The two beds move towards the shared equalisation pressure as the run approaches [cyclic steady state](cyclic-steady-state.md), not in the first cycle.
