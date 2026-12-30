"""Illustrative humid DAC TVSA: a cycle on APDES-NFC that crosses water saturation.

Not a reproduction of a paper: a five-step temperature-vacuum swing cycle for
direct air capture on the library adsorbent "APDES-NFC" (amine-functionalised
nanofibrillated cellulose; GAB water isotherm, humid Toth CO2 isotherm), fed
with humid air at 20 C and 49 % RH:

1. Adsorption (4 h): humid air in at the bottom, CO2- and water-lean air out of the top.
2. Evacuation: the top closed, the bottom pulled down to 0.2 bar.
3. Heating: a 95 C medium in a jacket and an internal exchanger heats the bed at
   0.2 bar; water and CO2 leave the bottom (the product).
4. Cooling: both ends closed, 20 C water in the same jacket and exchanger.
5. Pressurisation: humid air back to 1 bar through the bottom.

The heating step leaves water-rich gas in the bed. In the cooling step the jacket cools
the steel wall faster than the packing gives up its heat, and the water partial pressure
of the gas passes the saturation pressure at the wall temperature: the run-health check
SUPERSATURATION warns (the cold-wall measure, up to 2.6 times saturation). The gas itself
comes close but stays just below saturation (0.96 to 1.00 in the first cycles, highest
when the feed compresses the remaining vapour in the pressurisation step), because the
sorbent takes the water back up. The engine does not model condensation, so the warning
says that the run has left the model's range; the deck exists to show that warning on a
realistic cycle.

The "WallFilm" case is the same cycle with water condensing on the inner wall as a
static liquid film (condensation.wall_film): the film takes the excess vapour in the
cooling step and gives it back when the wall warms, the latent heat goes into the wall,
and the wall measure of SUPERSATURATION falls towards 1.

The "Holdup" case is the same cycle with water condensing on the solid instead, as an
immobile liquid hold-up per m3 of bed (condensation.holdup; the wall film is off), and
with chilled water (8 C) in the jacket and the internal exchanger during the adsorption
step. The 20 C humid air (p_w = 1.15 kPa) meets a bed held near 8 C (p_sat = 1.07 kPa):
once the sorbent near the feed end is loaded, the excess vapour condenses there as a
hold-up (about 35 mol/m3 at CSS, 0.06 % of the void), and it evaporates again early in
the heating step. It is not validated against measured in-bed condensation.

The feed, the column diameter and the bed-to-wall and wall-to-ambient
coefficients are those of the Illustrative_Humid_DAC_Breakthrough deck. The step
times, the vacuum level, the medium temperatures and the exchanger are round
numbers chosen for the example, not values from a paper. The heating step takes
the CO2 isotherm above its 296-343 K fit range.

    python examples/illustrative_humid_dac_tvsa.py

``build()`` returns the configured simulation without running it
(python/tests/test_examples_build.py checks it against examples/decks/).
"""

from __future__ import annotations

import sys

import _common as c
import skarstrom as sk
from skarstrom import ureg as u

T_AMBIENT = 293.15 * u.K                                   # 20 C
FEED = {"Nitrogen": 1 - 400e-6 - 0.0115, "CarbonDioxide": 400e-6, "Water": 0.0115}   # 49 % RH at 20 C, 1 bar
P_VACUUM = 0.2 * u.bar


def build(case: str = "TVSA") -> sk.Simulation:
    """The illustrative humid DAC TVSA cycle, ready to run: "TVSA", "WallFilm" with condensation on the wall, or
    "Holdup" with condensation on the solid (a liquid hold-up)."""
    if case not in DECKS:
        raise ValueError(f"unknown case {case!r}; choose from {sorted(DECKS)}")
    if case == "WallFilm":
        return _with_wall_film(build("TVSA"))
    if case == "Holdup":
        return _with_holdup(build("TVSA"))
    sim = sk.Simulation.new(
        title="Illustrative humid DAC TVSA - APDES-NFC, crossing water saturation",
        description="ILLUSTRATIVE, not a validated reproduction. Five-step temperature-vacuum swing cycle for direct "
                    "air capture on the library adsorbent APDES-NFC (GAB water, humid Toth CO2): humid air "
                    "(400 ppm CO2, 49 % RH at 20 C) adsorption, evacuation to 0.2 bar, heating with a 95 C medium "
                    "at 0.2 bar (water and CO2 product at the feed end), closed cooling with 20 C water, feed "
                    "pressurisation. Step times, vacuum and medium are round numbers for the example. On cooling, "
                    "the water-rich gas left by the heating step passes its saturation pressure at the cold wall: "
                    "condensation is not modelled, and the SUPERSATURATION run-health warning says so.",
        author="Skarstrom examples",
    )
    for component in ("Nitrogen", "CarbonDioxide", "Water"):
        sim.add_component(component)

    # ---- adsorbent: the library entry, unchanged (N2 is inert on it) ----------------------
    ads_id = sim.add_library_adsorbent("apdes_nfc_stampi2020")
    ads = sim.adsorbents.by_id(ads_id)
    ads.set_rate_model("Nitrogen", "ldf", "constant", k=0.1 / u.s)

    # ---- column: the humid breakthrough deck's, with a shorter bed -------------------------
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

    # ---- cycle -------------------------------------------------------------------------------
    sim.cycle.number_of_cycles = 60

    adsorption = sim.add_step("Adsorption", time=4 * u.h)
    adsorption.bottom.set_streams("inlet", [
        sk.Stream("Humid air", flow=sk.velocity(0.01 * u.m / u.s), y=FEED, temperature=T_AMBIENT)])
    adsorption.top.set_pressure("outlet", 1 * u.bar)

    evacuation = sim.add_step("Evacuation", time=2 * u.min)
    evacuation.bottom.set_pressure("outlet", sk.linear(P_VACUUM))
    evacuation.top.set_closed()

    heating = sim.add_step("Heating", time=30 * u.min)
    heating.bottom.set_pressure("outlet", P_VACUUM)
    heating.top.set_closed()

    cooling = sim.add_step("Cooling", time=20 * u.min)
    cooling.bottom.set_closed()
    cooling.top.set_closed()

    # Heating and cooling media in a jacket on the wall and an internal exchanger in the packing
    # (50 m2 of tube per m3 of bed, 40 W/(m2 K) on the bed side), as in the Illustrative_TSA_13X deck.
    for step, medium_temperature in ((heating, u.Quantity(95, "degC")), (cooling, u.Quantity(20, "degC"))):
        step.medium.enabled = True
        step.medium.temperature = medium_temperature
        step.medium.heat_transfer_coefficient = 500 * u.W / (u.m**2 * u.K)
        step.medium.exchanger_area_per_volume = 50 * u.m**2 / u.m**3
        step.medium.exchanger_heat_transfer_coefficient = 40 * u.W / (u.m**2 * u.K)

    pressurisation = sim.add_step("Pressurisation", time=2 * u.min)
    pressurisation.bottom.set_pressure("inlet", sk.linear(1 * u.bar), y=FEED, temperature=T_AMBIENT)
    pressurisation.top.set_closed()

    sim.kpi.track("CarbonDioxide", feed=[adsorption.bottom, pressurisation.bottom],
                  product=[evacuation.bottom, heating.bottom])

    sim.settings.max_cycles_to_keep = 1
    sim.css.method = "end_of_cycle_state"
    sim.css.min_cycles = 5
    sim.css.molar_absolute_tolerance = 1e-4
    sim.css.molar_relative_tolerance = 1e-4
    sim.css.mass_balance_tolerance = 0.005
    return sim


def _with_wall_film(sim: sk.Simulation) -> sk.Simulation:
    """The TVSA cycle with water condensing on the inner wall (a static liquid film)."""
    sim.info.title = "Illustrative humid DAC TVSA with a wall film - APDES-NFC, condensation on the wall"
    sim.info.description = (
        "ILLUSTRATIVE, not a validated reproduction. The Illustrative_Humid_DAC_TVSA cycle (humid air adsorption "
        "on APDES-NFC, evacuation, heating with a 95 C medium, closed cooling with 20 C water, feed "
        "pressurisation) with water condensing on the inner wall as a static liquid film: the film takes the "
        "vapour that passes its saturation pressure at the cold wall in the cooling step, releases its latent "
        "heat into the wall, and evaporates again as the wall warms.")
    sim.condensation.wall_film.enabled["Water"] = True
    # With condensed water, "weno_scaled" (the default) can fail to settle to cyclic steady state
    # (https://github.com/samaffleck/skarstrom/issues/576).
    sim.settings.advection_scheme = "weno"
    return sim


def _with_holdup(sim: sk.Simulation) -> sk.Simulation:
    """The TVSA cycle with water condensing on the solid (an immobile liquid hold-up; the wall film is off) and a
    chilled-water (8 C) adsorption step, so that the bed condenses near the feed end."""
    sim.info.title = "Illustrative humid DAC TVSA with a liquid hold-up - APDES-NFC, condensation on the solid"
    sim.info.description = (
        "ILLUSTRATIVE, not a validated reproduction, and the hold-up model is not validated against measured "
        "in-bed condensation. The Illustrative_Humid_DAC_TVSA cycle (humid air adsorption on APDES-NFC, "
        "evacuation, heating with a 95 C medium, closed cooling with 20 C water, feed pressurisation) with water "
        "condensing on the solid as an immobile liquid hold-up, and chilled water (8 C) in the jacket and the "
        "internal exchanger during adsorption: the 20 C humid air is supersaturated against the cold bed, so "
        "once the sorbent near the feed end is loaded the excess vapour condenses there (about 35 mol/m3 at "
        "CSS), releasing its latent heat in the bed, and the hold-up evaporates again in the heating step. The "
        "wall film is off.")
    sim.condensation.holdup.enabled["Water"] = True
    # With condensed water, "weno_scaled" (the default) can fail to settle to cyclic steady state
    # (https://github.com/samaffleck/skarstrom/issues/576).
    sim.settings.advection_scheme = "weno"
    adsorption = sim.steps["Adsorption"]
    adsorption.medium.enabled = True
    adsorption.medium.temperature = u.Quantity(8, "degC")
    adsorption.medium.heat_transfer_coefficient = 500 * u.W / (u.m**2 * u.K)
    adsorption.medium.exchanger_area_per_volume = 50 * u.m**2 / u.m**3
    adsorption.medium.exchanger_heat_transfer_coefficient = 40 * u.W / (u.m**2 * u.K)
    return sim


DECKS = {"TVSA": "Illustrative_Humid_DAC_TVSA",              # the shipped decks
         "WallFilm": "Illustrative_Humid_DAC_TVSA_Wall_Film",
         "Holdup": "Illustrative_Humid_DAC_TVSA_Holdup"}


def main(argv=None) -> int:
    args = c.parser(__doc__.splitlines()[0], list(DECKS)).parse_args(argv)
    for case in c.selected(args):
        sim = build(case)
        if args.cycles is not None:
            sim.cycle.number_of_cycles = int(args.cycles)
        result = c.run(sim, f"Illustrative humid DAC TVSA ({case})", args.quiet)
        print(f"  {c.css_status(sim)}")
        c.print_kpis(sim)
        for w in result.warnings:
            if w.code in ("SUPERSATURATION", "LIQUID_HOLDUP"):
                print(f"  {w.code}: {w.message}")
        cycle = sim.run_health().cycles[-1]
        print(f"  last cycle: max relative saturation {cycle.supersaturation_gas:.2f} in the gas, "
              f"{cycle.supersaturation_wall:.2f} at the wall")
    return 0


if __name__ == "__main__":
    sys.exit(main())
