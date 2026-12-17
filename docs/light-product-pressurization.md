# Light Product Pressurisation

This page shows how to model light product pressurisation (LPP) with a [connection](connecting-beds.md) between two steps. It gives two set-ups: a pressure-driven inlet, and a flow-driven inlet with a pressure cap. Read [Connecting Beds](connecting-beds.md) first, because the lag and the mole balance of a connection apply here.

Light product pressurisation increases the pressure of a bed with purified **light product** (the weakly adsorbed gas) from a bed that produces. The pressurisation gas is already clean. Thus LPP gives a higher product purity than pressurisation from the feed end. LPP also recovers product gas that the process would otherwise use for pressurisation.

To model LPP, connect a **producing step** to a **pressurisation step**. The engine has no separate LPP object.

**Example decks.** `Perez2019_D1` connects the *None* stream `LPP Stream` of `Feed 1` to the top pressure inlet of `Pressurisation`. `FiveStepProductPurge` connects `Feed 1` to the pressure inlet of `Press` in the same way. `Perez2019_CaseStudy_Base_LPP` connects a valve stream on each side (a pressure-driven LPP). The cycle templates in `data/cycles/` (`4_step_vpsa_lpp.json`, `6_step_vpsa_rinse.json`) have no connection: their LPP step is a set-velocity inlet of pure light product.

## Setting it up

1. Give the two steps the **same step time**. The checks before a run refuse a connection between steps with different times.
2. **Producing step.** On the light-product end (usually the top), set a **Flow** boundary with direction **outlet**. Add a *None* (set-flow) stream for the LPP gas. This stream takes the gas out of the producing bed. If the same end also has the product stream, keep them as two streams.
3. **Pressurisation step.** On the same end of the receiving bed, set a **Pressure** boundary with direction **inlet**.
4. Give the pressure inlet a profile that increases from the low to the high pressure over the step. Use a linear, exponential or log-linear profile (see [Time-varying profiles](boundary-conditions.md#time-varying-profiles)). This profile drives the pressurisation.
5. Set a temperature and a composition on the pressure inlet. The engine uses them only as the [first-cycle assumption](connecting-beds.md#how-multi-bed-processes-are-represented), until the producing step runs once.
6. Connect the producing outlet to the pressure inlet: `sim.connect(feed.top["LPP out"], press.top)` in Python (see [Making a connection](connecting-beds.md#making-a-connection)).

After you connect them, the pressure inlet takes its **temperature and composition from the producing stream**. Thus the engine pressurises the bed with the light product, not with the first-cycle composition.

## A flow-driven LPP with a pressure cap

!!! note "New in 0.22"
    `max_pressure` and `non_negative` on a connected set-flow stream and on a buffer-tank inlet.

The pressure-ramp set-up above takes the flow that the ramp needs. Another common model sends the light product of the producing bed into the receiving bed until the receiving bed reaches the high pressure. The flow then stops. To make this model:

1. On the pressurisation step, use a **Flow** inlet with a *None* stream, not a pressure inlet. Set velocity 0 as the first-cycle assumption.
2. Connect it to the producing outlet with the [replay options](connecting-beds.md#limiting-a-replayed-inflow):
    - `max_pressure` = the high pressure. The replayed light product fills the bed until the bed-end pressure reaches the cap. The inflow then falls to the flow that the bed takes at the cap.
    - `non_negative` = `True`. The engine does not replay a back-flow in the log of the producing step as a negative inflow. Thus the receiving bed does not drain. This prevents a failure in which the back-flow of a producing valve empties a receiving column near vacuum.

```python
import skarstrom as sk
from skarstrom import ureg as u

sim = sk.Simulation.new(title="LPP with a cap")
sim.add_component("Nitrogen")
sim.add_component("CarbonDioxide")
produce = sim.add_step("Produce", time=20)
produce.top.set_streams("outlet", [sk.Stream("LPP out", flow=sk.velocity(0.02))])
lpp = sim.add_step("LPP", time=20)
lpp.top.set_streams("inlet", [sk.Stream("LPP in", flow=sk.velocity(0.0), y={"Nitrogen": 1.0}, temperature=298)])
sim.connect(produce.top["LPP out"], lpp.top["LPP in"], max_pressure=1.02 * u.bar, non_negative=True)
print(lpp.top["LPP in"].connection.max_pressure)   # Pa
```

The receiving bed does not take all of the gas that the producing step logged. The engine does not deliver the remainder, so the moles through the connection do not balance (see [Limiting a replayed inflow](connecting-beds.md#limiting-a-replayed-inflow)). To keep that gas, draw the light product from a [buffer tank](boundary-conditions.md#drawing-gas-from-another-step-buffer-tank) with `set_buffer_tank(source, max_pressure=...)`. The gas that the tank does not deliver then stays in the tank.

## Notes

- **Pressure and gas quality.** In the pressure-ramp set-up, the receiving bed follows the **pressure profile** that you set. The connection supplies the *quality* of the gas (composition and temperature). The pressure profile supplies the *driving force*. Make the profile reach the high pressure at the end of the step.
- **Mole balance.** The pressure inlet takes the flow that its profile needs. A producing *None* stream that is connected to it replays that flow, with a lag of one run. Thus the moles balance through the connection at cyclic steady state. To check the balance, compare the moles that leave the producing step with the moles that enter the LPP step in the stream logs (`sim.stream_series`).
- **Pressure order.** The replayed draw does not depend on the pressure of the producing bed. If the producing bed falls below the bed that it pressurises, gas flows from the lower to the higher pressure. The **Connection pressure** warning reports this flow. This occurs when nothing else feeds the producing end, for example when the vent on that end has a check valve. For a pressure-driven LPP, use a valve stream on each side (see [Pressure order through a connection](connecting-beds.md#pressure-order-through-a-connection)).
- **KPIs.** Give the product role only to the endpoints whose gas leaves the process (see [Configuring KPIs](performance-metrics.md#configuring-kpis)). If a product endpoint also carries the LPP gas, give the LPP inlet the recycle role (`sim.kpi.track(..., recycle=[...])`). The recovery is then net of the LPP gas.
