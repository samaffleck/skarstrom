"""Illustrative heatless twin-tower air dryer (the Skarstrom cycle) on activated alumina.

Not a reproduction of a paper, and not a validation: a pressure swing dryer for
compressed air at 7 bar and 35 C on the library adsorbent "Activated alumina"
(Santos 2026, Toth-Aranovich-Donohue water isotherm). One tower dries while the
other tower loses its pressure, is purged with a part of the dry product at 1 bar
and is pressurised again with dry product. The engine solves one tower, and
connections give it the gas of the other tower:

1. Adsorption 1 (30 s): humid air in at the bottom, dry air out of the top.
   The other tower is in Blowdown.
2. Adsorption 2 (240 s): the same, and a part of the dry air purges the other tower.
3. Adsorption 3 (30 s): the same, and a part of the dry air pressurises the other tower.
4. Blowdown (30 s): to 1 bar through the bottom.
5. Purge (240 s): dry air of Adsorption 2 in at the top, out of the bottom at 1 bar.
6. Pressurisation (30 s): to 7 bar with dry air of Adsorption 3 through the top.

Source of the design: Chihara and Suzuki, "Simulation of nonisothermal pressure
swing adsorption", J. Chem. Eng. Japan 16 (1983) 53-61, doi:10.1252/jcej.16.53,
a simulation of an air dryer with activated alumina. Their case 1 (Table 1) has a 1 m
bed of 0.1 m radius, a feed velocity of 0.25 m/s at 5.07 bar and 30 C, a half-cycle of
9 min, and a volumetric purge-to-feed ratio of 2. Case 5 halves the half-cycle to
4.5 min, and case 6 has a ratio of 1. This deck keeps the radius, the feed velocity and
the ratio of 2. It has a half-cycle of 5 min and a 1.5 m bed. The purge ratio here is the
same quantity: the volumetric flow of the purge at the purge pressure, divided by the
volumetric flow of the feed at the feed pressure.

Assumptions:

- The feed is at 60 % relative humidity: air from a cooler and separator at about 26 C that
  is at 35 C at the dryer. Air that is saturated at 35 C passes its saturation pressure at
  the bed inlet, which the purge leaves at less than 35 C, and the deck has no condensation.
- Dry air is N2. The library entry has no N2 or O2 data, so N2 is inert on the alumina.
- The water rate is a Glueckauf estimate for diffusion in the macropores (the source of
  the isotherm gives no mass-transfer coefficient). The molecular diffusivity is the
  value that the engine calculates; the tortuosity (3) and the macropore void fraction
  (0.35) are estimates. The 2 mm beads are a choice, in the 5 to 10 mesh range of the
  silica gel dryer of Chihara and Suzuki, J. Chem. Eng. Japan 16 (1983) 293-299,
  doi:10.1252/jcej.16.293.
- The solid heat capacity is the value of Chihara and Suzuki (1260 J/(kg K)), because
  that of the library entry is only an engine default.
- The isotherm is an extrapolation at the trace water of the dry end.
- The column has a steel wall and loses heat to the room through it (estimated coefficients).

    python examples/illustrative_heatless_dryer.py                  # the deck, to CSS
    python examples/illustrative_heatless_dryer.py --study          # the purge-ratio study
    python examples/illustrative_heatless_dryer.py --study --write-docs   # and its results in docs/heatless-dryer.md
    python examples/illustrative_heatless_dryer.py --save-decks     # rewrite examples/decks/

``build()`` returns the configured simulation without running it
(python/tests/test_examples_build.py checks it against examples/decks/).
"""

from __future__ import annotations

import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import _common as c
import skarstrom as sk
from skarstrom import humidity
from skarstrom import ureg as u

P_FEED = 7e5                      # Pa
P_PURGE = 1e5                     # Pa
T_FEED = 308.15                   # K, 35 C
RELATIVE_HUMIDITY = 0.6           # of the feed at 35 C and 7 bar
PURGE_RATIO = 2.0                 # volumetric purge-to-feed ratio, each flow at its own pressure

STUDY = (1.0, 1.25, 1.5, 1.75, 2.0, 2.5)     # the purge ratios of --study
DOCS_PAGE = c.REPO / "docs" / "heatless-dryer.md"
DOCS_ASSETS = c.REPO / "docs" / "assets" / "heatless-dryer"


def build(case: str = "Dryer") -> sk.Simulation:
    """The illustrative heatless dryer, ready to run (there is one case, "Dryer")."""
    sim = sk.Simulation.new(
        title="Air drying 2-bed heatless PSA, activated alumina (illustrative)",
        description="ILLUSTRATIVE, not a validated reproduction. A heatless twin-tower (Skarstrom cycle) dryer for "
                    "compressed air at 7 bar, 35 C and 60 % relative humidity on the library activated alumina "
                    "(Santos 2026): adsorption, blowdown to 1 bar, purge with dry product at 1 bar, and "
                    "pressurisation with dry product. One bed is solved, and connections give it the gas of the "
                    "other tower. The volumetric purge-to-feed ratio of 2, the feed velocity, the bed radius and the "
                    "minutes-long half-cycle (5 min) follow the alumina air dryer simulation of Chihara and Suzuki, "
                    "J. Chem. Eng. Japan 16 (1983) 53-61, doi:10.1252/jcej.16.53. Dry air is N2, inert on the "
                    "alumina (the source of the isotherm has no air data). The water rate is a Glueckauf estimate "
                    "for macropore diffusion in 2 mm beads, not a measured value.",
        author="Skarstrom examples",
    )
    sim.add_component("Nitrogen")
    sim.add_component("Water")

    # ---- adsorbent: the library entry, with a rate model and a sourced heat capacity ---------
    ads_id = sim.add_library_adsorbent("activated_alumina_santos2026")
    ads = sim.adsorbents.by_id(ads_id)
    ads.heat_capacity = 1260 * u.J / (u.kg * u.K)
    ads.set_rate_model("Water", "ldf", "macropore_capacity", tortuosity=3.0, macropore_void_fraction=0.35)

    # ---- column --------------------------------------------------------------------------------
    sim.bed.set_shape("cylinder", diameter=0.2 * u.m)
    sim.bed.ambient_temperature = 298.15 * u.K
    sim.wall.set_material("ss316l")
    sim.wall.thickness = 4 * u.mm
    layer = sim.add_layer("Activated alumina", composition={ads.name: 1.0}, momentum="ergun", length=1.5 * u.m,
                          cells=30, bed_void_fraction=0.4, particle_diameter=2 * u.mm)
    layer.set_internal_heat_transfer("constant", internal_htc=40 * u.W / (u.m**2 * u.K))
    layer.set_external_heat_transfer("constant", external_htc=10 * u.W / (u.m**2 * u.K))
    sim.energy_balance.energy_balance_mode = "non_isothermal"

    # ---- initial state: N2 with 200 ppmv of water at the feed pressure ---------------
    # A start near the cyclic mean of the bed: a dry start needs about 1.5 times the cycles to CSS--
    sim.initial_conditions.pressure = P_FEED
    sim.initial_conditions.temperature = T_FEED
    sim.initial_conditions.wall_temperature = T_FEED
    sim.initial_conditions.velocity = 0 * u.m / u.s
    sim.initial_conditions.y["Nitrogen"] = 0.9998
    sim.initial_conditions.y["Water"] = 0.0002

    # ---- design variables --------------------------------------------------------------------------
    sim.add_variable("P_feed", P_FEED * u.Pa, category="pressure")
    sim.add_variable("P_purge", P_PURGE * u.Pa, category="pressure")
    sim.add_variable("v_feed", 0.25 * u.m / u.s, category="velocity")
    sim.add_variable("purge_ratio", PURGE_RATIO)
    sim.add_variable("t_blowdown", 30 * u.s, category="time")
    sim.add_variable("t_purge", 240 * u.s, category="time")
    sim.add_variable("t_pressurisation", 30 * u.s, category="time")

    y_water = round(humidity.mole_fraction_from_relative_humidity(RELATIVE_HUMIDITY, T_FEED, P_FEED), 6)
    feed_gas = {"Nitrogen": 1 - y_water, "Water": y_water}
    dry = {"Nitrogen": 1.0, "Water": 0.0}

    # ---- cycle ---------------------------------------------------------------------------------------
    sim.cycle.number_of_cycles = 400
    sim.cycle.step_time_mode = "time"

    def adsorption(n: int, time: str, draw=None) -> sk.Step:
        """Humid air in at the bottom; dry air to the product line, and a draw for the other tower."""
        step = sim.add_step(f"Adsorption {n}", time=time)
        step.bottom.set_streams("inlet", [
            sk.Stream("Humid air", flow=sk.velocity("v_feed"), y=feed_gas, temperature=T_FEED)])
        streams = [sk.ValveStream("Dry air", pressure="P_feed", cv=50.0, xt=0.7, y=dry, temperature=T_FEED,
                                  check_valve=True)]
        step.top.set_streams("outlet", streams + ([draw] if draw else []))
        return step

    adsorption_1 = adsorption(1, "t_blowdown")
    adsorption_2 = adsorption(2, "t_purge", sk.Stream(
        "Purge supply", flow=sk.velocity("purge_ratio * v_feed * P_purge / P_feed"), y=dry, temperature=T_FEED))
    adsorption_3 = adsorption(3, "t_pressurisation", sk.Stream(
        "Pressurisation supply", flow=sk.velocity(0 * u.m / u.s), y=dry, temperature=T_FEED))

    blowdown = sim.add_step("Blowdown", time="t_blowdown")
    blowdown.bottom.set_pressure("outlet", sk.exponential("P_purge"), y=dry, temperature=T_FEED)
    blowdown.top.set_closed()

    purge = sim.add_step("Purge", time="t_purge")
    purge.top.set_streams("inlet", [
        sk.Stream("Purge air", flow=sk.velocity("purge_ratio * v_feed"), y=dry, temperature=T_FEED)])
    purge.bottom.set_pressure("outlet", "P_purge", y=dry, temperature=T_FEED)

    pressurisation = sim.add_step("Pressurisation", time="t_pressurisation")
    pressurisation.bottom.set_closed()
    pressurisation.top.set_pressure("inlet", sk.linear("P_feed"), y=dry, temperature=T_FEED)

    sim.connect(adsorption_2.top["Purge supply"], purge.top["Purge air"])
    sim.connect(adsorption_3.top["Pressurisation supply"], pressurisation.top)

    steps = (adsorption_1, adsorption_2, adsorption_3)
    sim.kpi.track("Nitrogen", feed=[s.bottom["Humid air"] for s in steps], product=[s.top["Dry air"] for s in steps])

    sim.settings.max_cycles_to_keep = 1
    sim.css.method = "end_of_cycle_state"
    sim.css.min_cycles = 5
    sim.settings.acceleration_method = "anderson"          # the water profile settles slowly: about 1/3 of the cycles
    return sim


DECKS = {"Dryer": "Illustrative_Heatless_Dryer"}       # the shipped deck


def results(sim: sk.Simulation) -> dict:
    """The drying KPIs at the last cycle, with the dew points in C (a frost point below 0 C)."""
    k = c.kpi(sim, "Nitrogen")
    feed = sum(c.endpoint_moles(sim, step, "bottom") for step in (0, 1, 2))
    purge = c.endpoint_moles(sim, 4, "top")
    return {
        "purge_ratio": sim.get("variable[purge_ratio]"),
        "purge_percent": 100 * purge / feed,
        "recovery": 100 * k.recovery,
        "ppmv": k.product_water_ppmv,
        "dew_point": k.product_dew_point - 273.15,
        "dew_point_max": k.dew_point_max - 273.15,
        "dew_point_atm": k.product_dew_point_atm - 273.15,
    }


def run_ratio(purge_ratio: float, cycles=None) -> dict:
    """One point of the study: the deck with another purge ratio, run to CSS."""
    sim = build()
    sim["variable[purge_ratio]"] = purge_ratio
    t0 = time.perf_counter()
    result = sim.run(cycles=cycles)
    wall = time.perf_counter() - t0
    if not result.ok or (cycles is None and not result.css_reached):
        raise RuntimeError(f"purge ratio {purge_ratio}: {result.status}: {result.message}")
    codes = [w.code for w in result.warnings]
    return {**results(sim), "cycles": result.cycles_run, "warnings": codes, "wall": wall}


def study(cycles=None, workers: int = 4) -> list:
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(partial(run_ratio, cycles=cycles), STUDY))


def study_table(rows) -> str:
    """The study as a Markdown table."""
    out = ["| Purge ratio [-] | Purge, % of the feed | Dry air delivered, % of the feed | Product water [ppmv] "
           "| Frost or dew point at line pressure [°C] | Highest in the cycle [°C] | Frost point at 1 atm [°C] |",
           "|---|---|---|---|---|---|---|"]
    for r in rows:
        bold = "**" if r["purge_ratio"] == PURGE_RATIO else ""
        cells = [f"{r['purge_ratio']:g}", f"{r['purge_percent']:.1f}", f"{r['recovery']:.1f}", f"{r['ppmv']:.3g}",
                 f"{r['dew_point']:.1f}", f"{r['dew_point_max']:.1f}", f"{r['dew_point_atm']:.1f}"]
        out.append("| " + " | ".join(bold + x.replace("-", "−") + bold for x in cells) + " |")
    return "\n".join(out)


def write_docs(rows) -> None:
    """Put the table in docs/heatless-dryer.md (between its markers) and draw the plot in docs/assets/."""
    sys.path.insert(0, str(c.REPO / "scripts" / "docs"))
    import _svgplot

    x = [r["purge_ratio"] for r in rows]
    panels = [
        {"title": "Product frost or dew point", "x_label": "purge ratio [-]", "y_label": "temperature [°C]",
         "series": [{"label": label, "kind": kind, "x": x, "y": [r[key] for r in rows]}
                    for label, key in (("7 bar", "dew_point"), ("1 atm", "dew_point_atm"))
                    for kind in ("simulation", "point")]},
        {"title": "Dry air delivered", "x_label": "purge ratio [-]", "y_label": "% of the feed",
         "series": [{"label": "recovery", "kind": kind, "x": x, "y": [r["recovery"] for r in rows]}
                    for kind in ("simulation", "point")]},
    ]
    DOCS_ASSETS.mkdir(parents=True, exist_ok=True)
    for theme in ("light", "dark"):
        svg = _svgplot.render_figure(panels, theme, "Purge ratio of the heatless dryer", "heatless-dryer")
        (DOCS_ASSETS / f"purge-ratio-{theme}.svg").write_text(svg, encoding="utf-8", newline="\n")
    begin, end = "<!-- BEGIN study table: written by --write-docs -->", "<!-- END study table -->"
    page = DOCS_PAGE.read_text(encoding="utf-8")
    head, rest = page.split(begin)
    DOCS_PAGE.write_text(f"{head}{begin}\n{study_table(rows)}\n{end}{rest.split(end)[1]}", encoding="utf-8",
                         newline="\n")


def main(argv=None) -> int:
    ap = c.parser(__doc__.splitlines()[0], list(DECKS))
    ap.add_argument("--study", action="store_true", help=f"run the purge ratios {STUDY}, each to CSS")
    ap.add_argument("--write-docs", action="store_true", help="with --study: write the table and the plot in docs/")
    ap.add_argument("--workers", type=int, default=4, help="processes of --study (default 4)")
    ap.add_argument("--save-decks", action="store_true", help="write the deck to examples/decks/ and stop")
    args = ap.parse_args(argv)
    if args.write_docs and (not args.study or args.cycles is not None):
        ap.error("--write-docs needs --study, without --cycles")
    if args.save_decks:
        print(c.save_deck(build(), DECKS["Dryer"]))
        return 0
    if args.study:
        rows = study(args.cycles, args.workers)
        print(study_table(rows))
        for r in rows:
            print(f"  purge ratio {r['purge_ratio']:g}: {r['cycles']} cycles in {r['wall']:.0f} s, "
                  f"warnings: {', '.join(r['warnings']) or 'none'}")
        if args.write_docs:
            write_docs(rows)
        return 0
    sim = build()
    if args.cycles is not None:
        sim.cycle.number_of_cycles = int(args.cycles)
    result = c.run(sim, "Illustrative heatless dryer", args.quiet)
    print(f"  {c.css_status(sim)}")
    r = results(sim)
    print(f"  product: {r['ppmv']:.1f} ppmv of water, frost or dew point {r['dew_point']:.1f} C at line pressure "
          f"({r['dew_point_max']:.1f} C at its highest), {r['dew_point_atm']:.1f} C at 1 atm")
    print(f"  dry air delivered: {r['recovery']:.1f} % of the feed; purge: {r['purge_percent']:.1f} % of the feed")
    for w in result.warnings:
        print(f"  {w.code}: {w.message}")
    plt = c.pyplot(args)
    if plt:
        fig, ax = plt.subplots(figsize=(6, 4))
        for step, name in ((2, "Adsorption 3"), (4, "Purge")):
            q = sim.profile("adsorbed_concentration", "Water", cycle=-1, step=step)
            ax.plot(q.z, q.values[-1], label=f"end of {name}")
        ax.set(xlabel="distance from the feed end [m]", ylabel="adsorbed water [mol/kg]")
        ax.legend(fontsize=7)
        c.save(fig, "illustrative_heatless_dryer.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
