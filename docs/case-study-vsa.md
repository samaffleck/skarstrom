# Case Study: a CO₂ VSA Under Plant Constraints (Base Decks)

!!! note "New in 0.9"
    The decks `Perez2019_CaseStudy_Base` and `Perez2019_CaseStudy_Base_LPP` and the builder script `examples/perez_2019_case_study.py`.

This case study starts from the validated design of one CO₂/N₂ VSA paper, [Estupiñan Perez et al. (2019)](perez-2019-vpsa.md). It adds the engineering constraints that a real plant must meet, and it optimises the process again under these constraints. The first part of the page describes the **base decks**. The second part describes the constrained optimisation and its results. Read the [Perez 2019 tutorial](perez-2019-vpsa.md) first, then [Global Variables](global-variables.md) and [Parametric Studies and Parameterisation](parameterisation.md).

The base decks run the cycles of the paper at the operating points of the paper, but they run them as a plant does:

- **Devices drive the steps, not imposed profiles.** A blower supplies the feed. The light product leaves through a valve. A valve that opens on a ramp pressurises the bed. One vacuum pump does the blowdown and the evacuation.
- **The cycle is an n-bed schedule.** Each step time is a fraction of one cycle time. Thus the feed and the vacuum pump both operate without a break.
- **Each constraint is one parameter.** Each device setting and each constraint value is a [global variable](global-variables.md). A [study](sensitivity.md) or an [optimiser](parameterisation.md#optimisation) can change it through its registry path.

| Deck | Starts from | Cycle |
|---|---|---|
| `Perez2019_CaseStudy_Base` | `Perez2019_A` (four-step cycle) | Feed, Blowdown, Evacuation, Pressurisation from the feed header |
| `Perez2019_CaseStudy_Base_LPP` | `Perez2019_D1` (light-product pressurisation) | Feed 1, Feed 2, Blowdown, Evacuation, Pressurisation (LPP), Idle |

The column, the adsorbent, the heat transfer, the initial state and the solver settings are those of the validated decks (`examples/perez_2019.py`). The momentum balance is Ergun. The validated decks use Kozeny–Carman. With Ergun, the blower and the pump operate against the full pressure drop.

```python
import skarstrom

sim = skarstrom.examples.Perez2019_CaseStudy_Base.load()
print(sim.steps.names, sim.cycle.total_time)
result = sim.run(cycles=3)
print(result.status, result.healthy)
```

`python examples/perez_2019_case_study.py` runs both decks to cyclic steady state and prints the comparison below.

---

## The schedule

The decks use the fraction step-time mode: `cycle.total_time` and one fraction for each step ([Cycles](cycles.md#step-timing)). The fractions are expressions of the variable `n_beds`. Thus the schedule follows the number of beds:

| Rule | Four-step deck | LPP deck |
|---|---|---|
| Continuous feed: the feed takes 1/n of the cycle | Feed: `1 / n_beds` | Feed 1: `feed1_share / n_beds`, Feed 2: `(1 - feed1_share) / n_beds` |
| Continuous vacuum pump: one bed is always in blowdown or evacuation | Blowdown: `blowdown_share / n_beds`, Evacuation: `(1 - blowdown_share) / n_beds` | the same |
| The LPP step is as long as the partner's first feed step | — | Pressurisation: `feed1_share / n_beds` |
| The rest of the cycle | Pressurisation: `1 - 2 / n_beds` | Idle (both ends closed): `1 - (2 + feed1_share) / n_beds` |

The cycle time is `n_beds * t_feed`. The feed time and the feed velocity are those of the paper. Thus with `n_beds` = 3 the cycle is 297 s (four-step) and 433.5 s (LPP). With fewer than three beds, no time is left for pressurisation.

**Where the single-bed model is an approximation.** Skarstrom solves one bed. [Connections](connecting-beds.md) represent the partner beds:

- The LPP valve connects the top of Feed 1 with the top of Pressurisation. Each side reads the pressure of the other bed from the previous cycle. Thus the two flows agree only at cyclic steady state.
- The feed header has a fixed pressure (`p_feed_header`). In a plant, the blower also supplies the pressurisation gas while it feeds another bed. In these decks, the feed flow does not change because of that extra draw.
- The vacuum pump operates at all times, but the pump model has no inertia and no shared suction header. In this schedule, the blowdown and the evacuation of different beds never overlap. Thus the model is exact for this schedule, but not for a pump that serves two beds at the same time.
- The Idle step of the LPP deck is a closed bed. In a plant, it is the bed that waits for its feed slot.
- The vent valves have no check valve. With a larger LPP valve, the LPP draw is more than the feed bed produces, and gas flows back in through the Feed 1 vent. (The validated `Perez2019_D1` deck draws 6 % of its feed back in this way.) The value of `cv_lpp` is just below that point. The check valve (`endpoint[N].valve.check_valve`) in this single-bed model needs a feed that is a molar flow, not a velocity at the bed pressure. The optimisation step does not use the check valve.

## The devices

| Step | Device | Model |
|---|---|---|
| Feed | Positive-displacement blower | A set feed velocity (`feed_velocity`), with the [compressor power](boundary-conditions.md#pumps-compressors-and-vacuum-pumps) calculated from the bed inlet pressure over the suction pressure `p_atm` (efficiency `blower_efficiency`) |
| Feed (top) | Vent valve to the atmosphere | A [valve stream](boundary-conditions.md#valves) to `p_atm`, C<sub>v</sub> = `cv_vent` |
| Blowdown (top), Evacuation (bottom) | One vacuum pump | A pump stream that discharges to `p_atm`. Its shaft power falls linearly with the suction pressure P, W = W<sub>max</sub> (1 − P / p<sub>atm</sub>), with W<sub>max</sub> = `vacuum_pump_power`. The efficiency curve is η = η<sub>max</sub> α p / (1 + α p), p in bar (`vp_eta_max`, `vp_alpha`) |
| Pressurisation (four-step) | Valve from the feed header | A valve stream from `p_feed_header`, C<sub>v</sub> = `cv_pressurisation`, that opens on a ramp (`valve_ramp_start`, `valve_ramp_time`; below) |
| Pressurisation (LPP) | Valve between the beds | A valve stream at each end, C<sub>v</sub> = `cv_lpp`, connected so that each reads the other bed's pressure. Both ends open on the same ramp |

The power decreases to zero when the pressure ratio goes to 1. Thus, near the atmospheric pressure, the pump moves a finite volume flow, as a constant-speed pump does. With a constant power, the flow at the start of blowdown has no limit: the pressure ratio is 1, so the power can move any flow. With a constant power, the approach to fluidisation was 19–31 at the start of blowdown. With the power curve, it stays below 1 in blowdown and evacuation.

The power curve is zero at P = p<sub>atm</sub> and negative above it. The engine uses zero for a negative power. Thus **the pump moves no gas while the bed end is above p<sub>atm</sub>**. Each feed step ends at about 100.5 kPa (the blower's pressure drop and the Ergun pressure drop), above p<sub>atm</sub> = 100 kPa. Thus the pump starts only when the bed end decreases below p<sub>atm</sub>. In these decks, this occurs because the evacuated bed adsorbs CO₂. From the initial state of the decks, the pump stalls for the first cycles:

- In cycle 0 of the Base deck, the blowdown and the evacuation move no gas.
- In cycle 0 of the LPP deck, the blowdown moves no gas, and the evacuation starts after 11 % of its step.
- From approximately cycle 4, the pump starts within 0.05 s. At cyclic steady state, it starts within a fraction of a second. Thus the stall has no effect on the results below.

A variant can stall for longer, or for all cycles. Examples are a feed that ends further above p<sub>atm</sub> (a larger vent-valve pressure drop, a higher feed velocity), a saturated bed with little uptake, or an optimiser candidate. The end-of-run warning **Pump stall** (`settings.warn_pump_stall`) reports a pump stream whose power is zero or negative for more than 5 % of its step in the last cycle (`kPumpStallFraction` in `adsim/solver/operating_limits.h`). To remove the stall, do one of these:

1. Increase the reference pressure of the curve above the feed-end pressure, for example W<sub>max</sub> (1 − P / (1.02 p<sub>atm</sub>)). Then match the step pressures again.
2. Use a constant power with a pumping speed (`endpoint[N].pump.speed`, see [Pumps](boundary-conditions.md#pumps-compressors-and-vacuum-pumps)). This pump moves gas at all suction pressures.

### The ramped valve opening

!!! note "New in 0.9"
    The [valve opening ramp](boundary-conditions.md#opening-ramp) and the variables `valve_ramp_start` and `valve_ramp_time` of both decks.

A pressurisation valve that opens fully at the start of the step has its largest pressure difference at that time: the header is at 1 bar and the bed is at 4 kPa after the evacuation. Thus its flow is largest in that first instant. The flow enters a bed of low-density gas, so the pressure gradient at the feed end is steep. When the valve of the four-step deck opens fully at once, the approach to fluidisation is 3.6 at the feed end for a short time. A smaller valve is not a solution: the approach decreases below 1 only for C<sub>v</sub> below approximately 0.001, and that valve cannot pressurise the bed in its step. An earlier search of 844 runs without the ramp found no design that meets the fluidisation constraint and also pressurises the bed.

A plant valve does not open in an instant. Actuated valves have a stroke time. Pressurisation valves often open slowly to protect the bed. The decks model this with the [opening ramp](boundary-conditions.md#opening-ramp) of the valve. The valve opens from the fraction `valve_ramp_start` of its C<sub>v</sub> to fully open, over the time `valve_ramp_time` from the start of the step, along a smooth cubic. Thus the valve is small in the first instant. The full valve operates only after the bed pressure, and with it the gas density at the feed end, increases.

| Deck | Valve | `valve_ramp_start` | `valve_ramp_time` | Effect at the base point |
|---|---|---|---|---|
| Four-step | Feed header | 0.1 | 20 s | Approach to fluidisation in pressurisation 3.62 → 0.95. Pressure drop 14.1 → 3.7 kPa m⁻¹. The bed still comes within 2 % of 1 bar after 31.7 s of its 99 s step |
| LPP | Both ends of the LPP valve | 0.2 | 8 s | Pressure drop in the LPP step 16.2 → 5.7 kPa m⁻¹ (its approach to fluidisation was already 0.3: the LPP enters from the top). The bed ends the step at 99.86 kPa, 1.4 % below the validated deck |

The start opening sets the peak approach to fluidisation. At the base C<sub>v</sub>, an opening of 0.1 gives 0.95 and an opening of 0.2 gives 1.39, for all ramp times from 20 to 30 s. The ramp time sets how quickly the bed fills. Both are decision variables of the optimisation.

## Matching the paper's operating points

The device settings make the device-driven steps reach the pressures that the validated decks reach at cyclic steady state. These pressures are not the nominal end values of the imposed profiles of the validated decks, because those profiles do not reach their end values in the step time. The procedure was:

1. Solve the pump power and the blowdown share together for the two vacuum pressures.
2. Select the pressurisation valve that reaches 1 bar within the 30 s of the paper.
3. Add the opening ramp of the valve. Solve the pump power and the blowdown share again with the ramp.
4. Select the vent valve that keeps the feed step within 0.7 kPa of 1 bar.

The tolerance on the step-end pressures is 2 %.

| Setting | Four-step | LPP | Why |
|---|---|---|---|
| `vacuum_pump_power` (W<sub>max</sub>) | 10.2 W | 5.85 W | Blowdown and evacuation end pressures (solved with the share) |
| `blowdown_share` | 0.205 | 0.233 | as above |
| `vp_eta_max`, `vp_alpha` | 0.8, 19.55 | 0.8, 19.55 | The engine's default vacuum-pump curve |
| `cv_vent` | 0.5 mol s⁻¹ bar⁻¹ | 0.5 | Feed-step pressure within 0.7 kPa of 1 bar |
| `cv_pressurisation` | 0.006 mol s⁻¹ bar⁻¹ | — | 1 bar within the paper's 30 s |
| `cv_lpp` | — | 0.008 mol s⁻¹ bar⁻¹ | The largest valve that does not draw gas back in through the Feed 1 vent |
| `valve_ramp_start`, `valve_ramp_time` | 0.1, 20 s | 0.2, 8 s | Approach to fluidisation about 1 or less and a lower pressure drop, with the bed still pressurised in the step (above) |
| `blower_efficiency` | 0.7 | 0.7 | Typical. The blower uses less than 1 % of the energy |

At cyclic steady state (this engine version, 80 cells; specific energy = vacuum-pump and blower work per kg of CO₂, with the same pump curve added to the validated decks for comparison):

| Quantity | `Perez2019_A` | Base | `Perez2019_D1` | Base LPP |
|---|---|---|---|---|
| Cycle time | 205 s | 297 s | 360 s | 433.5 s |
| Blowdown: time / end pressure | 19 s / 7.21 kPa | 20.3 s / 7.19 kPa (−0.2 %) | 21 s / 8.16 kPa | 33.7 s / 7.94 kPa (−2.7 %) |
| Evacuation: time / end pressure | 57 s / 4.00 kPa | 78.7 s / 3.99 kPa (−0.2 %) | 167 s / 3.11 kPa | 110.8 s / 3.14 kPa (+0.8 %) |
| Pressurisation: time / end pressure | 30 s / 99.98 kPa | 99 s / 100.00 kPa (within 2 % after 31.8 s) | 27.5 s / 101.30 kPa | 27.5 s / 99.86 kPa (−1.4 %, within 2 % after 19.4 s) |
| CO₂ purity | 99.55 % | 99.52 % | 94.08 % | 94.50 % |
| CO₂ recovery | 60.1 % | 59.3 % | 89.5 % | 88.7 % |
| Productivity, 10⁻⁵ kg kg⁻¹ s⁻¹ | 3.68 | 2.52 | 1.56 | 1.29 |
| Specific energy, MJ kg⁻¹ | 0.752 | 0.746 | 0.821 | 0.817 |
| Cyclic steady state | cycle 48 | cycle 49, 39 s | cycle 92 | cycle 94, 56 s |

Purity, recovery and specific energy agree with the validated decks to within 0.9 points and 0.8 %. On this engine version, the LPP blowdown ends at 7.94 kPa. This is 2.7 % below the validated deck and outside the 2 % tolerance of the device settings (above). The settings were solved on an earlier engine version, and nobody solved them again. The productivity is lower because the n-bed schedule makes the cycle longer. The feed time is that of the paper, but the evacuation and the pressurisation each get a full third of the cycle. The LPP pressurisation ends just below the pressure of the feed bed, at 99.9 kPa. The validated deck pressurises to 1 atm while its feed vents to 1 bar.

## The constraint parameters

These registry paths are the settings the case study varies:

| Path | Meaning | Base value |
|---|---|---|
| `variable[n_beds]` | Beds in the schedule | 3 |
| `variable[t_feed]` | Feed time, 1/n of the cycle | 99 s / 144.5 s |
| `variable[feed_velocity]` | Blower flow, as a superficial velocity | 0.0849 / 0.0328 m s⁻¹ |
| `variable[blowdown_share]` | Share of the pump's time spent in blowdown | above |
| `variable[vacuum_pump_power]` | Pump power at full vacuum, W | above |
| `variable[vp_eta_max]`, `variable[vp_alpha]` | Pump efficiency curve | 0.8, 19.55 |
| `variable[blower_efficiency]` | Blower efficiency | 0.7 |
| `variable[cv_vent]`, `variable[cv_pressurisation]`, `variable[cv_lpp]` | Valve coefficients, mol s⁻¹ bar⁻¹ | above |
| `variable[valve_ramp_start]`, `variable[valve_ramp_time]` | Pressurisation valve opening ramp: share of C<sub>v</sub> open at the start of the step, time to open fully | 0.1, 20 s / 0.2, 8 s |
| `variable[p_atm]`, `variable[p_feed_header]` | Atmosphere and feed-header pressure. `p_feed_header` is in the four-step deck only | 1 bar |
| `variable[feed1_share]` | Share of the feed time in Feed 1, the LPP supply (LPP deck) | 0.190 |
| `variable[p_evac_floor]` | Constraint: lowest allowed evacuation pressure | 10 kPa |
| `variable[purity_target]`, `variable[recovery_target]` | Constraint: CO₂ purity and recovery targets | 0.95, 0.90 |

The last three rows are constraint values. The run does not use them. The base decks reproduce the paper, and the evacuation of the paper goes below a 10 kPa floor. The optimisation step of the case study checks these values.

```python
sim = skarstrom.examples.Perez2019_CaseStudy_Base_LPP.load()
for name in ("n_beds", "vacuum_pump_power", "cv_lpp", "p_evac_floor"):
    print(name, sim.get(f"variable[{name}]"))
sim["variable[n_beds]"] = 4          # a four-bed schedule: every fraction follows
print([round(s.fraction, 4) for s in sim.steps], sim.cycle.total_time)
```

The same from the command line:

```bash
skarstrom examples run Perez2019_CaseStudy_Base --json -q > base.json
```

---

## Re-optimising under constraints

!!! note "New in 0.9"
    The script `examples/perez_2019_case_study_optimise.py`.

`examples/perez_2019_case_study_optimise.py` searches the device settings and the schedule of the two base decks with NSGA-II ([pymoo](https://pymoo.org), `pip install pymoo`). It uses the method of `examples/optimise_nsga2.py` ([Optimisation](parameterisation.md#multi-objective-optimisation-with-nsga-ii)). Each candidate is one run to cyclic steady state. The candidates of a generation run in parallel processes. Without options, the script searches both decks with the `energy` objectives, a population of 12 (`--pop`) and 5 generations (`--gen`).

<!-- no-run: needs a repository checkout and pymoo; each generation takes minutes -->
```bash
pip install pymoo
python examples/perez_2019_case_study_optimise.py --deck Base --base-only        # the base deck's own point
python examples/perez_2019_case_study_optimise.py                                 # energy vs productivity, both decks
python examples/perez_2019_case_study_optimise.py --objectives purity             # purity vs recovery, plant limits
python examples/perez_2019_case_study_optimise.py --objectives purity --unconstrained
python examples/perez_2019_case_study_optimise.py --pop 24 --gen 20 --workers 8 --seed 2 --out runs/
```

### Decision variables

The variables are registry paths of the [global variables](global-variables.md) of the decks. The bounds are in `VARIABLES` at the top of the script, with the reason for each bound. The value of `n_beds` stays at 3. Thus `variable[t_feed]` sets the cycle time (`n_beds * t_feed`).

| Variable | Four-step deck | LPP deck |
|---|---|---|
| `variable[t_feed]` | 40–200 s | 60–250 s |
| `variable[feed_velocity]` (blower flow, superficial) | 0.02–0.15 m s⁻¹ | 0.015–0.1 m s⁻¹ |
| `variable[vacuum_pump_power]` (W<sub>max</sub>) | 1–30 W | 0.5–20 W |
| `variable[blowdown_share]` | 0.08–0.6 | 0.08–0.6 |
| `variable[cv_pressurisation]` | 0.0003–0.02 mol s⁻¹ bar⁻¹ | — |
| `variable[cv_lpp]`, `variable[feed1_share]` | — | 0.002–0.016, 0.08–0.5 |
| `variable[valve_ramp_start]` (pressurisation valve) | 0.02–1 | 0.02–1 |
| `variable[valve_ramp_time]` | 1–60 s | 1–30 s |
| `variable[cv_vent]` | 0.05–2 mol s⁻¹ bar⁻¹ | 0.05–2 |

The base decks have no pressure set points. The pump power and the blowdown share set the blowdown and evacuation pressures. The valves set the feed and pressurisation pressures. The script searches the pump power, the valve coefficients and the start opening of the valve in log10 (`LOG_SCALE`). Each of these variables spans one to two decades. The plant constraints are satisfied only near the small end, and a uniform search of a few generations seldom samples that end.

#### Feed per cycle as a decision variable

!!! note "New in 0.20"
    Call-level variables and `assign=` in `skarstrom.optimisation.optimise`, and `skarstrom optimise`.

The feed that enters a bed in one cycle is `feed_velocity × t_feed` (m of superficial feed per cycle). This value sets how far the CO₂ front moves. Thus it has the largest effect on purity and recovery. A search over `t_feed` and `feed_velocity` as independent variables follows a ridge on which only their product is important. To search the product directly, keep `feed_velocity` and replace `t_feed` with the feed per cycle. This does not change the deck. `feed_per_cycle` is a call-level variable, and the optimiser calculates `t_feed` from it for each candidate:

<!-- long: 20 cycle simulations to cyclic steady state -->
```python
import skarstrom
from skarstrom import optimisation as opt

sim = skarstrom.examples.Perez2019_CaseStudy_Base.load()      # feed per cycle 0.0849 m/s x 99 s = 8.4 m
result = opt.optimise(
    sim,
    {"feed_per_cycle": (3, 15), "variable[feed_velocity]": (0.02, 0.15),
     "variable[vacuum_pump_power]": (1, 30, "log")},
    assign={"variable[t_feed]": "feed_per_cycle / feed_velocity"},
    objectives=[opt.maximise("CarbonDioxide", "recovery")],
    constraints=[opt.at_least("CarbonDioxide", "purity", 0.95, penalty=10)],
    evaluations=20,
)
result.x, result.assigned["variable[t_feed]"]
```

To do the same in a deck:

1. Add `feed_per_cycle` as a global variable.
2. Give `t_feed` the formula `feed_per_cycle / feed_velocity`.
3. Optimise over `variable[feed_per_cycle]`.

Refer to [Derived decision variables](parameterisation.md#derived-decision-variables). The NSGA-II script of this page searches `t_feed` directly.

### Objectives

The script has two objective sets (`--objectives`). Each set is a separate run, because the two sets answer different questions. With all four objectives in one run, the front is a four-dimensional surface that a small population cannot cover. Also, the purity and recovery targets would be objectives and constraints at the same time.

- `energy` (default): minimise the specific electrical energy, in kWh per tonne of CO₂, and maximise the productivity, in kg of CO₂ per tonne of adsorbent per hour. The energy is the `electrical_energy` KPI (vacuum-pump and blower work per kg of CO₂) divided by 3600. All the constraints below apply. This is the design question.
- `purity`: maximise CO₂ purity and recovery. The plant constraints apply, but the purity and recovery targets do not. The paper optimised this front. With `--unconstrained`, the only requirements are cyclic steady state and a healthy run. This is the search of the paper with the devices of the case study.

### Constraints

A candidate is feasible when each margin is zero or more. The script divides each margin by its bound. NSGA-II ranks infeasible candidates by the sum of their violations. Thus the search moves towards the feasible region before it finds that region.

| Constraint | Value checked | Source |
|---|---|---|
| Purity ≥ `variable[purity_target]` (0.95) | CO₂ purity of the last cycle | KPI record (`energy` only) |
| Recovery ≥ `variable[recovery_target]` (0.90) | CO₂ recovery of the last cycle | KPI record (`energy` only) |
| No fluidisation | The largest approach to fluidisation, every packed face, every step, ≤ 1 | `sim.operating_limits()` |
| Bed pressure drop | The largest \|P<sub>top</sub> − P<sub>bottom</sub>\| / L over the logged times of every step ≤ `--max-dp-per-m` (10 kPa m⁻¹) | `sim.profile("pressure", ...)` |
| Evacuation floor | The lowest pressure in the column in blowdown and evacuation ≥ `variable[p_evac_floor]` (10 kPa) | `sim.operating_limits()` (`min_pressure`) |
| Product | CO₂ recovery ≥ 1 %. Without it a weak pump that evacuates nothing meets every plant limit, and NSGA-II, which ranks any feasible candidate above any infeasible one, fills its population with runs that make nothing | KPI record |
| Converged | The run reached cyclic steady state and `result.healthy` is true | `RunResult` |
| No outlet backflow (`--backflow-constraint`) | Gas in through an unconnected outlet ≤ 0.1 % of the cycle feed | `sim.operating_limits()` (`outlet_backflow` warning) |

The operating-limit values are those at the logged times. The script does not see a peak between two log points. The script always records the backflow. By default, it does not apply the backflow constraint. The reason is that the LPP base deck itself draws 12.3 % of its cycle feed back in through the Feed 1 vent at cyclic steady state, so all LPP candidates would be infeasible. A vent without a check valve supplies the light-product draw by backflow (see [Connecting Beds](connecting-beds.md#pressure-order-through-a-connection)). With a check valve on the vent, the draw must come from the producing bed. The vacuum floor is a constraint on the result, not a limit of the pump model.

The base points are infeasible. The table gives their values (`--base-only`):

| Constraint | `Perez2019_CaseStudy_Base` | `Perez2019_CaseStudy_Base_LPP` |
|---|---|---|
| Purity ≥ 95 % | 99.5 % | 94.5 % (fails) |
| Recovery ≥ 90 % | 59.3 % (fails) | 88.7 % (fails) |
| Approach to fluidisation ≤ 1 | 0.98, evacuation (0.95 in pressurisation; 3.62 without the ramp) | 0.33, evacuation |
| Pressure drop ≤ 10 kPa m⁻¹ | 3.8 kPa m⁻¹, pressurisation (14.1 without the ramp) | 5.8 kPa m⁻¹, LPP from the top (16.2 without the ramp) |
| Lowest vacuum pressure ≥ 10 kPa | 3.9 kPa (fails) | 3.1 kPa (fails) |
| Outlet backflow (recorded) | 0 | 12.3 % of the feed |

In the feed step, the pressure drop is approximately 0.6 kPa m⁻¹. The pressure-drop bound applies to the pressurisation transients, where a valve opens onto an evacuated bed. With the opening ramps, both base points meet the fluidisation and pressure-drop constraints. They do not meet the vacuum floor and the targets.

### Warm starts, parallel runs and resuming

- **Warm starts.** Each worker process keeps a `skarstrom.optimisation.StateCache`. Each candidate starts from the cyclic steady state of the nearest candidate that the worker ran before (`skarstrom.optimisation.run_warm`). The distance is measured in the variables, scaled by their bounds. The runs below give the saving. `--no-warm-start` runs each candidate from the initial state of the deck.
- **Seeds.** The first population is the base deck's own point and a uniform sample of the box from `--seed`. NSGA-II uses the same seed.
- **The results file.** The script adds each evaluation to `results.csv` in `--out` (default `examples/output/case_study/`). Each row has the deck, the study, the variables, the status, the CSS cycle, the cycles run, the run-health codes, the warm-start flag, the wall time, the four KPIs, the value of each constraint, each margin and `feasible`.
- **Resuming.** Run the same command again. The script reads back the candidates that are already in the file and does not run them again. With the same seed, NSGA-II proposes the same candidates. Thus the search continues from where it stopped. A larger `--gen` continues a finished search.

### The three fronts

The six studies ran on a 4-core machine (seed 1, warm starts on), with the opening ramps as decision variables:

| Study | Population | Generations |
|---|---|---|
| `purity` | 24 | 25 |
| `energy` | 24 | 20 |
| `purity --unconstrained` | 16 | 15 |

This gives 1320 runs for each deck, three times the 844 runs of an earlier search without the ramps. The four-step studies ran on 2026-11-09. The LPP studies ran again on 2026-12-03 (`--deck Base_LPP`). Before that run, the vents of the LPP deck got N₂ as their backflow gas, and its Feed 1 top node started to mix the back-fed gas into the LPP valve. Of the 1320 LPP runs, 1270 reached cyclic steady state. They used 9.1 hours of run time on 4 workers. Each front below includes all converged evaluations of the deck, from all studies, that satisfy the named constraints (`--summary`). The searches are shorter than the 4800 evaluations for each front of the paper. Thus the fronts are lower bounds on what is possible.

| Front (purity / recovery, %) | Four-step | LPP |
|---|---|---|
| Paper (Table 3, the paper's model) | A 99.3 / 60.0, B 95.2 / 64.1, C1 83.4 / 68.2 | D1 96.1 / 86.8, E 90.4 / 91.1, F 79.9 / 94.6 |
| Unconstrained (CSS and run health only) | 99.6 / 80.2, 98.0 / 88.4, 97.1 / 90.3, 93.0 / 93.4, 84.8 / 96.0 | 99.8 / 85.6, 99.3 / 91.1, 98.8 / 92.5, 88.4 / 93.9, 80.8 / 96.0 |
| Plant limits (fluidisation, pressure drop, 10 kPa floor) | 80.1 / 21.8, 72.9 / 26.0, 56.6 / 33.8, 45.1 / 39.2 | 90.0 / 19.0, 80.2 / 30.1, 57.3 / 68.7, 54.8 / 87.7 |
| Earlier search without the ramps, plant limits | 83.1 / 8.5, 57.4 / 13.8, 47.2 / 14.5 | 84.1 / 11.5, 80.5 / 47.8, 53.1 / 57.4 |

At the purity of each paper point, the best recovery on each front:

| Paper point | Paper recovery | Unconstrained | Plant limits |
|---|---|---|---|
| A (99.3 %) | 60.0 % | 83.7 % | not reached |
| B (95.2 %) | 64.1 % | 91.3 % | not reached |
| C1 (83.4 %) | 68.2 % | 96.0 % | not reached |
| D1 (96.1 %) | 86.8 % | 92.5 % | not reached |
| E (90.4 %) | 91.1 % | 92.5 % | not reached |
| F (79.9 %) | 94.6 % | 96.0 % | 30.1 % |

The cost of each practical constraint, alone and together, over the same evaluations (`constraint_cost.csv`):

| Constraints applied | Four-step: best recovery at 95 % purity | Four-step: best purity at 90 % recovery | LPP: best recovery at 95 % purity | LPP: best purity at 90 % recovery |
|---|---|---|---|---|
| None | 91.3 % | 97.1 % | 92.5 % | 99.3 % |
| Approach to fluidisation ≤ 1 | 84.2 % | 83.9 % | 90.0 % | 95.2 % |
| Pressure drop ≤ 10 kPa m⁻¹ | 89.7 % | 94.4 % | 92.5 % | 99.3 % |
| Evacuation ≥ 10 kPa | none reaches 95 % | none reaches 90 % | none reaches 95 % | 44.8 % |
| All three | none reaches 95 % | none reaches 90 % | none reaches 95 % | 44.8 % |

- **Without constraints, the devices pass all paper points.** The three-bed schedule gives the evacuation a full third of the cycle. Both decks meet both targets. The four-step deck reaches 97.1 % purity at 90.3 % recovery. It evacuates to approximately 1 kPa, and its pumps lift the bed (approach to fluidisation 4.3). The LPP deck reaches 99.3 % purity at 91.1 % recovery, and 98.8 / 92.5. It evacuates to approximately 1.5 kPa, at an approach to fluidisation of 1.2.
- **With the plant limits, no design meets 95 % purity and 90 % recovery.** The study has 832 evaluations that meet all practical constraints (364 four-step, 468 LPP). None of them reaches both targets. Thus the `energy` studies have no feasible point. Their output is the candidate nearest to the targets: four-step 79.5 / 22.5 at 155 kWh t⁻¹, LPP 54.8 / 87.7 at 121 kWh t⁻¹.
- **With the ramps, the fluidisation and pressure-drop constraints cost little.** With the opening ramp, the two constraints cost a maximum of 7 points of recovery on the four-step deck (its fluidisation, at 95 % purity). On the LPP deck, they cost a maximum of 2.5 points (its fluidisation). Its pressure drop costs nothing. The plant-limit fronts moved up from the earlier search: four-step from 57.4 / 13.8 to 72.9 / 26.0 and 80.1 / 21.8, LPP from 53.1 / 57.4 to 54.8 / 87.7 and 57.3 / 68.7. The four-step designs on the plant-limit front open the feed-header valve from 2–7 % of its C<sub>v</sub>. Most LPP designs on the plant-limit front also open the LPP valve slowly, from approximately 5 % of its C<sub>v</sub> over approximately 8 s.
- **The 10 kPa floor is the constraint that decides the result.** Each point of the plant-limit fronts ends its evacuation within 1.8 kPa of the floor. At 10 kPa, 13X still holds much of its CO₂. Thus the working capacity becomes very small, and the evacuation does not remove the N₂ that the bed co-adsorbs in the feed step. The floor alone removes all designs at 95 % purity on both decks.

### What the laboratory column cannot reach

With the practical constraints, the laboratory column of this case study (0.3 m of 13X, one vacuum pump, three beds on a 3-bed schedule) does not reach 95 % purity and 90 % recovery together. The best constrained designs are approximately 90 % purity at 19 % recovery and 55 % purity at 88 % recovery. Slow-opening valves meet the fluidisation and pressure-drop limits at little cost. They do not meet the vacuum floor. The purity–recovery targets need an evacuation to 1–3 kPa. The paper and the search without constraints use such an evacuation.

These directions could change the result. They are not results of this study:

- **A lower vacuum floor.** The floor is a constraint value (`variable[p_evac_floor]`), not a device limit. The fronts without constraints show the effect of a pump that holds 1–3 kPa at the column. The open question is whether a plant can hold that pressure at scale, with pipe losses and the real curve of a pump.
- **Pilot scale.** A longer column, a larger diameter and a real header change the ratio of the void and pipe volumes to the bed, the heat transfer through the wall and the pressure drop per metre. All three change the trade-off between the floor and the working capacity.
- **More beds or more steps.** A heavy reflux, a pressure equalisation or a second stage increases the CO₂ concentration without a deeper vacuum. The LPP cycle of the paper is one such step. Two-stage processes are the usual solution for 95/90 at a moderate vacuum.

The summary tables are in [`examples/case_study_results/`](https://github.com/samaffleck/skarstrom/tree/main/examples/case_study_results): `fronts.csv` (the paper points and the two fronts, with the decision variables), `constraint_cost.csv`, `paper.csv`, `best.csv` and `counts.csv`. The repository does not contain the full results files (1320 rows for each deck, 1.4 MB together). The LPP rows of the summary tables come from the run of 2026-12-03, written with `--summary` from its own results file. The four-step rows are those of 2026-11-09. The notebook [`examples/notebooks/case_study_vsa.ipynb`](https://github.com/samaffleck/skarstrom/blob/main/examples/notebooks/case_study_vsa.ipynb) plots the three fronts from `fronts.csv`.

The warm starts decreased the work by approximately half. On average, a warm-started candidate ran 38 cycles to CSS, and a cold-started candidate ran 68 cycles (23 s and 50 s of wall time).

To repeat the runs:

<!-- no-run: needs a repository checkout and pymoo; about five hours on 4 cores -->
```bash
cd examples
python perez_2019_case_study_optimise.py --objectives purity --pop 24 --gen 25 --out runs/
python perez_2019_case_study_optimise.py --objectives energy --pop 24 --gen 20 --out runs/
python perez_2019_case_study_optimise.py --objectives purity --unconstrained --pop 16 --gen 15 --out runs/
python perez_2019_case_study_optimise.py --out runs/ --summary case_study_results/
```
