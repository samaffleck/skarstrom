"""Illustrative DAC TVSA with oxidative degradation: Lewatit VP OC 1065 in air with oxygen.

Not a reproduction of a paper: a temperature-vacuum swing cycle for direct air capture on
the library adsorbent "Lewatit VP OC 1065", whose library entry carries the oxidative
degradation mechanism of Snackers et al. (RSC Sustainability 2026, doi:10.1039/d6su00583g,
Table 1: first order in O2 and in the CO2 activity, E = 61.5 kJ/mol, A = 1364.97 1/s at
21 % O2 and 1.01325 bar). The steps follow the paper's cycle qualitatively:

1. Pressurisation (1 min): dry air (21 % O2, 400 ppm CO2, N2) back into the evacuated bed
   through the bottom. This is the first air contact after the cooling step.
2. Adsorption (5.63 h): air in at the bottom at 1.01325 bar, CO2-lean air out of the top.
3. Blowdown (2 min): the top closed, a vacuum pump pulls the bottom down to 0.01 bar.
   No oxygen enters from now until the next pressurisation.
4. Heating (250 s): a 100 C medium in a jacket and an internal exchanger heats the bed at
   0.01 bar; CO2 leaves the bottom (the product).
5. Desorption (4.84 h): as heating, at 100 C and 0.01 bar.
6. Cooling: both ends closed (no oxygen); the medium ramps from 100 C down to the cooling
   end temperature ``T_cool_end`` at ``cool_rate``, then holds for ``t_cool_hold``. The
   engine has no temperature-ended step, so the step time is the ramp time plus the hold,
   ``(T_des - T_cool_end) / cool_rate + t_cool_hold``: a cooler end temperature costs
   cycle time.

The oxidation is fastest where hot sorbent meets oxygen: in the pressurisation step and at
the start of adsorption, before the feed has cooled the bed. Cooling further before air is
let in (the "Cool47" case: 47 C, near the degradation-aware optimum of 46.81 C reported by
Snackers et al.) cuts the loss per cycle, at the cost of a longer cycle and more heat.

The flow, the bed length, the exchanger and the CO2 rate constant are round numbers chosen
for the example, not values from the paper; the grid is coarse (10 cells, as in the paper).
The feed is dry: the CO2 isotherm of the entry then reduces to its dry site.

    python examples/illustrative_dac_tvsa_degradation.py

``build()`` returns the configured simulation without running it
(python/tests/test_examples_build.py checks it against examples/decks/).
"""

from __future__ import annotations

import sys

import _common as c
import skarstrom as sk
from skarstrom import ureg as u

P_ATM = 1.01325 * u.bar
P_VACUUM = 0.01 * u.bar
T_AMBIENT = 298.15 * u.K
FEED = {"Nitrogen": 1 - 0.21 - 400e-6, "Oxygen": 0.21, "CarbonDioxide": 400e-6}   # dry air


def build(case: str = "TVSA") -> sk.Simulation:
    """The illustrative DAC TVSA with oxidative degradation, ready to run (one case, "TVSA": cooling to 85 C)."""
    if case not in DECKS:
        raise ValueError(f"unknown case {case!r}; choose from {sorted(DECKS)}")
    sim = sk.Simulation.new(
        title="Illustrative DAC TVSA with oxidative degradation - Lewatit VP OC 1065",
        description="ILLUSTRATIVE, not a validated reproduction. Temperature-vacuum swing cycle for direct air "
                    "capture on the library adsorbent Lewatit VP OC 1065 with its oxidative degradation mechanism "
                    "(Snackers et al. 2026: first order in O2 and in the CO2 activity). Dry air (21 % O2, 400 ppm "
                    "CO2) pressurisation and adsorption (5.63 h), blowdown to 0.01 bar, heating (250 s) and "
                    "desorption (4.84 h) with a 100 C medium at 0.01 bar, closed oxygen-free cooling with the "
                    "medium ramped down to the cooling end temperature (variable T_cool_end, 85 C) before air is "
                    "let in again. The oxidation peaks at the first air contact after cooling. Flow, bed and "
                    "exchanger are round numbers for the example.",
        author="Skarstrom examples",
    )
    for component in ("Nitrogen", "Oxygen", "CarbonDioxide"):
        sim.add_component(component)

    # ---- user variables: the cooling end temperature drives the study ------------------------
    sim.add_variable("T_des", u.Quantity(100, "degC"), category="temperature")
    sim.add_variable("T_cool_end", u.Quantity(85, "degC"), category="temperature")
    sim.add_variable("cool_rate", 0.02, category="custom", description="medium cooling rate [K/s]")
    sim.add_variable("t_cool_hold", 5 * u.min, category="time")

    # ---- adsorbent: the library entry with its oxidative mechanism ---------------------------
    ads_id = sim.add_library_adsorbent("lewatit_vp_oc_1065_low2023")
    ads = sim.adsorbents.by_id(ads_id)
    ads.set_rate_model("Nitrogen", "ldf", "constant", k=0.1 / u.s)
    ads.set_rate_model("CarbonDioxide", "ldf", "constant", k=2e-3 / u.s)

    # ---- column ------------------------------------------------------------------------------
    sim.bed.set_shape("cylinder", diameter=10 * u.cm)
    sim.bed.ambient_temperature = T_AMBIENT
    sim.wall.set_material("ss316l")
    sim.wall.thickness = 2 * u.mm
    layer = sim.add_layer("Lewatit", composition={ads.name: 1.0}, momentum="ergun", length=5 * u.cm, cells=10,
                          bed_void_fraction=0.4, particle_diameter=0.6 * u.mm)
    layer.set_internal_heat_transfer("constant", internal_htc=20 * u.W / (u.m**2 * u.K))
    layer.set_external_heat_transfer("constant", external_htc=10 * u.W / (u.m**2 * u.K))
    sim.energy_balance.energy_balance_mode = "non_isothermal"

    sim.initial_conditions.pressure = P_ATM
    sim.initial_conditions.temperature = T_AMBIENT
    sim.initial_conditions.wall_temperature = T_AMBIENT
    sim.initial_conditions.velocity = 0 * u.m / u.s
    sim.initial_conditions.y["Nitrogen"] = 0.79
    sim.initial_conditions.y["Oxygen"] = 0.21
    sim.initial_conditions.y["CarbonDioxide"] = 0.0

    # ---- cycle -------------------------------------------------------------------------------
    sim.cycle.number_of_cycles = 30

    pressurisation = sim.add_step("Pressurisation", time=1 * u.min)
    pressurisation.bottom.set_pressure("inlet", sk.log_linear(P_ATM), y=FEED, temperature=T_AMBIENT)
    pressurisation.top.set_closed()

    adsorption = sim.add_step("Adsorption", time=5.63 * u.h)
    adsorption.bottom.set_streams("inlet", [
        sk.Stream("Air", flow=sk.velocity(0.05 * u.m / u.s), y=FEED, temperature=T_AMBIENT)])
    adsorption.top.set_pressure("outlet", P_ATM)

    vacuum_pump = sk.Pump("vacuum_pump", "isothermal", "constant", efficiency=0.7, discharge_pressure=P_ATM)
    blowdown = sim.add_step("Blowdown", time=2 * u.min)
    blowdown.bottom.set_pressure("outlet", sk.exponential(P_VACUUM), pump=vacuum_pump)
    blowdown.top.set_closed()

    exchanger = dict(heat_transfer_coefficient=500 * u.W / (u.m**2 * u.K),
                     exchanger_area_per_volume=200 * u.m**2 / u.m**3,
                     exchanger_heat_transfer_coefficient=50 * u.W / (u.m**2 * u.K))
    heating = sim.add_step("Heating", time=250 * u.s)
    heating.bottom.set_pressure("outlet", P_VACUUM, pump=vacuum_pump)
    heating.top.set_closed()
    heating.set_heating_medium("T_des", **exchanger)

    desorption = sim.add_step("Desorption", time=4.84 * u.h)
    desorption.bottom.set_pressure("outlet", P_VACUUM, pump=vacuum_pump)
    desorption.top.set_closed()
    desorption.set_heating_medium("T_des", **exchanger)

    cooling = sim.add_step("Cooling", time="(T_des - T_cool_end) / cool_rate + t_cool_hold")
    cooling.bottom.set_closed()
    cooling.top.set_closed()
    cooling.set_heating_medium(sk.linear("T_cool_end", start="T_des", time="(T_des - T_cool_end) / cool_rate"),
                               **exchanger)

    sim.kpi.track("CarbonDioxide", feed=[pressurisation.bottom, adsorption.bottom],
                  product=[heating.bottom, desorption.bottom])

    sim.settings.max_cycles_to_keep = 1
    sim.css.method = "mass_balance_component"
    sim.css.min_cycles = 3
    sim.css.molar_absolute_tolerance = 1e-4
    sim.css.molar_relative_tolerance = 1e-4
    sim.css.mass_balance_tolerance = 0.005
    return sim


DECKS = {"TVSA": "Illustrative_DAC_TVSA_Degradation"}       # the shipped deck


def main(argv=None) -> int:
    args = c.parser(__doc__.splitlines()[0], list(DECKS)).parse_args(argv)
    for t_end in (85.0, 47.0):
        sim = build()
        sim["variable[T_cool_end]"] = u.Quantity(t_end, "degC")
        if args.cycles is not None:
            sim.cycle.number_of_cycles = int(args.cycles)
        c.run(sim, f"Illustrative DAC TVSA, cooling to {t_end:.0f} C", args.quiet)
        print(f"  {c.css_status(sim)}")
        c.print_kpis(sim)
        t = sim.degradation().as_dict()["targets"][0]   # as_dict: no pandas needed
        peak = t["peak"]
        print(f"  CO2 capacity lost per cycle {t['mean_loss']:.3e}; peak rate {peak['rate']:.3e} 1/s "
              f"in {peak['step_name']} at {peak['time']:.0f} s from the cycle start")
        for row in t["by_step"]:
            print(f"    {row['step_name']:15s} {row['mean_loss']:.3e} ({row['mean_loss'] / t['mean_loss']:6.1%})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
