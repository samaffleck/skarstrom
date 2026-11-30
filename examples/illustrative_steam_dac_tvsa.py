"""Illustrative steam-regenerated DAC TVSA: steam condenses on a cold bed and evaporates again.

Not a reproduction of a paper: a five-step steam-assisted temperature-vacuum swing cycle for
direct air capture on the library adsorbent "APDES-NFC" (amine-functionalised nanofibrillated
cellulose; GAB water isotherm, humid Toth CO2 isotherm), fed with humid air at 20 C and 50 % RH:

1. Adsorption (4 h): humid air in at the bottom, CO2- and water-lean air out of the top.
2. Evacuation (2 min): the bottom closed, the top pulled down to 0.3 bar.
3. Steam purge (20 min): superheated steam (0.3 bar, 80 C; dew point 69 C) in at the bottom,
   the product (CO2 and water) out of the top at 0.3 bar. The bed starts near 28 C, far below
   the dew point of the steam. The sorbent takes up water slowly (k = 2e-3 1/s), so at the steam
   front the gas passes saturation at the bed temperature and water condenses on the solid as
   an immobile liquid hold-up (up to 70 mol per m3 of bed, 0.13 % of the void, at the feed end).
   The latent heat and the heat of water sorption warm the bed, and the hold-up evaporates
   again as the hot steam behind the front reaches it: none is left at the end of the step.
4. Drying (20 min): the steam off, the top pulled down to 50 mbar.
5. Pressurisation (2 min): humid air back to 1 bar through the bottom.

A trace-heated jacket (75 C, above the dew point of the steam) is on from the evacuation step to
the end of pressurisation, so the steam meets a hot wall and condenses on the bed only (the wall
film is off).

The hold-up is not validated against measured in-bed condensation: no open dataset with
measured in-bed condensate is known. The deck shows the model working on a steam purge, not a
predicted condensate amount (docs/steam-regeneration-validation.md).

Run health: the hold-up grows only while the gas is supersaturated at the bed temperature, so
the SUPERSATURATION check (threshold 1) fires at the moving condensation front, at 2.3 in the
first cell for a fraction of a second as the steam meets the cold bed (S > 1 for about 40 s
of the step). LIQUID_HOLDUP stays silent.

The column, the feed and the bed-to-wall and wall-to-ambient coefficients are those of the
Illustrative_Humid_DAC_TVSA deck. The step times, pressures, steam temperature and flow and
the jacket are round numbers chosen for the example, not values from a paper. The steam step
takes the CO2 isotherm above its 296-343 K fit range.

    python examples/illustrative_steam_dac_tvsa.py

``build()`` returns the configured simulation without running it
(python/tests/test_examples_build.py checks it against examples/decks/).
"""

from __future__ import annotations

import sys

import _common as c
import skarstrom as sk
from skarstrom import ureg as u

T_AMBIENT = 293.15 * u.K                                   # 20 C
Y_WATER = 0.5 * 2339.0 / 1.0e5                             # 50 % RH at 20 C, 1 bar (p_sat 2339 Pa)
FEED = {"Nitrogen": 1 - 400e-6 - Y_WATER, "CarbonDioxide": 400e-6, "Water": Y_WATER}
P_STEAM = 0.3 * u.bar                                      # water boils at 69.1 C
T_STEAM = u.Quantity(80, "degC")
P_DRY = 0.05 * u.bar                                       # water boils at 32.9 C
AIR_VELOCITY = 0.01 * u.m / u.s
STEAM_VELOCITY = 0.02 * u.m / u.s                         # 0.21 mmol/s at the inlet
T_JACKET = u.Quantity(75, "degC")                          # above the 69 C dew point of the steam


def build(case: str = "Steam") -> sk.Simulation:
    """The illustrative steam-regenerated DAC TVSA cycle, ready to run."""
    if case not in DECKS:
        raise ValueError(f"unknown case {case!r}; choose from {sorted(DECKS)}")
    sim = sk.Simulation.new(
        title="Illustrative steam DAC TVSA - APDES-NFC, condensation on a cold bed",
        description="ILLUSTRATIVE, not a validated reproduction, and the condensation model is not validated "
                    "against measured in-bed condensation. Five-step steam-assisted temperature-vacuum swing "
                    "cycle for direct air capture on the library adsorbent APDES-NFC: humid air (400 ppm CO2, "
                    "50 % RH at 20 C) adsorption, evacuation to 0.3 bar, a purge of steam at 0.3 bar and 80 C "
                    "onto the bed that starts near 28 C (below the 69 C dew point): at the steam front water "
                    "condenses on the solid as an immobile liquid hold-up and evaporates again behind it. Then "
                    "drying at 50 mbar and feed pressurisation. A 75 C jacket keeps the wall above the dew point "
                    "from evacuation to pressurisation. The SUPERSATURATION warning fires at the condensation "
                    "front. Step times, pressures, the steam and the jacket are round numbers for the example.",
        author="Skarstrom examples",
    )
    for component in ("Nitrogen", "CarbonDioxide", "Water"):
        sim.add_component(component)

    # ---- adsorbent: the library entry, unchanged ---------------------------------------------
    ads_id = sim.add_library_adsorbent("apdes_nfc_stampi2020")
    ads = sim.adsorbents.by_id(ads_id)
    ads.set_rate_model("Nitrogen", "ldf", "constant", k=0.1 / u.s)

    # ---- column ------------------------------------------------------------------------------
    sim.bed.set_shape("cylinder", diameter=8 * u.cm)
    sim.bed.ambient_temperature = T_AMBIENT
    sim.wall.set_material("ss316l")
    sim.wall.thickness = 2 * u.mm
    layer = sim.add_layer("APDES-NFC", composition={ads.name: 1.0}, momentum="ergun", length=0.1 * u.m, cells=20,
                          bed_void_fraction=0.4, particle_diameter=7.5 * u.mm)
    layer.set_internal_heat_transfer("constant", internal_htc=3 * u.W / (u.m**2 * u.K))
    layer.set_external_heat_transfer("constant", external_htc=26 * u.W / (u.m**2 * u.K))
    sim.energy_balance.energy_balance_mode = "non_isothermal"

    sim.initial_conditions.pressure = 1 * u.bar
    sim.initial_conditions.temperature = T_AMBIENT
    sim.initial_conditions.wall_temperature = T_AMBIENT
    sim.initial_conditions.velocity = 0 * u.m / u.s
    sim.initial_conditions.y["Nitrogen"] = 1.0
    sim.initial_conditions.y["CarbonDioxide"] = 0.0
    sim.initial_conditions.y["Water"] = 0.0

    # ---- condensation: on the solid and on the wall --------------------------------------------
    sim.condensation.holdup.enabled["Water"] = True

    # ---- cycle -------------------------------------------------------------------------------
    sim.cycle.number_of_cycles = 80

    adsorption = sim.add_step("Adsorption", time=4 * u.h)
    adsorption.bottom.set_streams("inlet", [
        sk.Stream("Humid air", flow=sk.velocity(AIR_VELOCITY), y=FEED, temperature=T_AMBIENT)])
    adsorption.top.set_pressure("outlet", 1 * u.bar)

    evacuation = sim.add_step("Evacuation", time=2 * u.min)
    evacuation.bottom.set_closed()
    evacuation.top.set_pressure("outlet", sk.linear(P_STEAM))

    steam = sim.add_step("Steam purge", time=20 * u.min)
    steam.bottom.set_streams("inlet", [
        sk.Stream("Steam", flow=sk.velocity(STEAM_VELOCITY), y={"Water": 1.0}, temperature=T_STEAM)])
    steam.top.set_pressure("outlet", P_STEAM)

    drying = sim.add_step("Drying", time=20 * u.min)
    drying.bottom.set_closed()
    drying.top.set_pressure("outlet", sk.linear(P_DRY))

    pressurisation = sim.add_step("Pressurisation", time=2 * u.min)
    pressurisation.bottom.set_pressure("inlet", sk.linear(1 * u.bar), y=FEED, temperature=T_AMBIENT)
    pressurisation.top.set_closed()

    # A trace-heated jacket keeps the wall above the dew point of the steam (69 C) from the evacuation step to
    # the end of pressurisation: the steam meets a hot wall and condenses on the bed only, and the wall stays
    # warmer than the wet gas until the humid air flushes the bed. Off in adsorption.
    for step in (evacuation, steam, drying, pressurisation):
        step.medium.enabled = True
        step.medium.temperature = T_JACKET
        step.medium.heat_transfer_coefficient = 500 * u.W / (u.m**2 * u.K)

    sim.kpi.track("CarbonDioxide", feed=[adsorption.bottom, pressurisation.bottom],
                  product=[evacuation.top, steam.top, drying.top])

    sim.settings.max_cycles_to_keep = 1
    sim.css.method = "mass_balance_component"
    sim.css.min_cycles = 5
    sim.css.molar_absolute_tolerance = 1e-4
    sim.css.molar_relative_tolerance = 1e-4
    sim.css.mass_balance_tolerance = 0.005
    return sim


DECKS = {"Steam": "Illustrative_Steam_DAC_TVSA"}   # the shipped deck


def main(argv=None) -> int:
    args = c.parser(__doc__.splitlines()[0], list(DECKS)).parse_args(argv)
    for case in c.selected(args):
        sim = build(case)
        if args.cycles is not None:
            sim.cycle.number_of_cycles = int(args.cycles)
        result = c.run(sim, f"Illustrative steam DAC TVSA ({case})", args.quiet)
        print(f"  {c.css_status(sim)}")
        c.print_kpis(sim)
        for w in result.warnings:
            if w.code in ("SUPERSATURATION", "LIQUID_HOLDUP"):
                print(f"  {w.code}: {w.message}")
        cycle = sim.run_health().cycles[-1]
        print(f"  last cycle: max relative saturation {cycle.supersaturation_gas:.2f} in the gas, "
              f"{cycle.supersaturation_wall:.2f} at the wall; liquid hold-up up to "
              f"{cycle.liquid_volume_fraction:.2%} of the void")
    return 0


if __name__ == "__main__":
    sys.exit(main())
