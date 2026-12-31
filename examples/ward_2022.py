"""Ward & Pini (2022): CO2 breakthrough on activated carbon at 50, 100 and 200 ccm.

Builds each breakthrough experiment from scratch in code (pure CO2 fed into a
bed initially full of helium): the fluid, the activated carbon and its isotherm
and rate model, the column and its heat transfer, the single feed step and the
solver settings. Every value is set explicitly, with its unit, so this file is
also a template for a breakthrough simulation of your own.

Each case is run and the outlet CO2 mole fraction and the thermocouple at
z = 0.0715 m are compared with the measured circles of Fig. 2 (core/data/ward_2022/).
The breakthrough time (outlet y_CO2 = 0.5) is set against the 95 % credibility
interval of the paper's own model (Table 10).

The decks use the paper's model forms and values; nothing is fitted. The one
assumption is the ambient and wall-end temperature, 293 K (Table 1 prints 291.4 K;
core/test/papers/ward_2022/README.md).

    python examples/ward_2022.py                 # all three flow rates
    python examples/ward_2022.py --case 100      # the fastest single case

``build("100")`` returns the configured simulation without running it
(python/tests/test_examples_build.py checks it against examples/decks/).

Reference: A. Ward, R. Pini, Adsorption 28 (2022) 161-183.
doi:10.1007/s10450-022-00361-z
"""

from __future__ import annotations

import math
import sys

import _common as c
import skarstrom as sk
from skarstrom import ureg as u  # pint units: 3.2 * u.cm, 40.98 * u.kJ / u.mol

# The three experiments differ only in the CO2 feed flow and in the quantities that
# depend on it: the bed-to-wall heat transfer coefficient the paper fitted for each
# flow (Table 6), its LDF coefficient (Eqs. 6-7), its axial thermal conductivity
# (Eqs. 8-10) and its dispersion coefficient (Eq. 4). The LDF coefficient and the
# conductivity are the paper's formulas evaluated with the constants of Table 1, to
# 4 significant figures (core/test/papers/ward_2022/ward_2022.cpp checks them).
AMBIENT = 293.0 * u.K           # assumption: T_a and the wall ends; Table 1 prints 291.4 K (README)
SITE2_CAPACITY = 6.04           # q_s,2 [mol/kg], Table 2
DISPERSION_FACTOR = 4.0         # multiplies Eq. 4, Sect. 3.2
FLOW_RATES = {
    "50":  dict(feed_flow=50 * u.cm**3 / u.min,  internal_htc=77.5 * u.W / (u.m**2 * u.K),
                ldf=4.930 / u.s, axial_conductivity=0.09363 * u.W / (u.m * u.K)),
    "100": dict(feed_flow=100 * u.cm**3 / u.min, internal_htc=57.9 * u.W / (u.m**2 * u.K),
                ldf=5.257 / u.s, axial_conductivity=0.1038 * u.W / (u.m * u.K)),
    "200": dict(feed_flow=200 * u.cm**3 / u.min, internal_htc=45.2 * u.W / (u.m**2 * u.K),
                ldf=5.635 / u.s, axial_conductivity=0.1240 * u.W / (u.m * u.K)),
}
DECKS = {q: f"Ward2022_Q{q}ccm" for q in FLOW_RATES}   # the shipped deck of each case
Z_TC = 0.0715  # thermocouple position [m]

SPEED = {"50": "low", "100": "medium", "200": "high"}


def paper_dispersion(feed_flow) -> float:
    """Ward & Pini's dispersion coefficient [m2/s] for one feed flow:
    DISPERSION_FACTOR x (0.7 D_m + v_F r_p) (Eq. 4 and Sect. 3.2)."""
    Dm, rp, Di, eb = 0.605e-5, 1.5e-3, 0.0189, 0.456  # D_m as Table 1 prints it (see the C++ test)
    # Computed exactly as the paper test that writes the shipped decks does (PaperDispersion in
    # core/test/papers/ward_2022/ward_2022.cpp): the engine's pi (adsim::constants::kPI, 15 digits,
    # not math.pi) and the same operation order. A built case then has the deck's dispersion to the
    # last bit and runs bit for bit like it on every platform; a 1-ulp difference changes IDA's
    # step sequence and moves the logged thermal front by more than the comparison allows.
    pi = 3.14159265358979
    q = feed_flow.to("m**3/s").magnitude
    vF = q / (pi / 4.0 * Di * Di) / eb
    return DISPERSION_FACTOR * (0.7 * Dm + vF * rp)


def add_activated_carbon(sim: sk.Simulation, ldf) -> sk.Adsorbent:
    """The activated carbon of the lab-scale rig (Tables 1, 2 and 6 of the paper)."""
    ads = sim.add_adsorbent(
        "Activated Carbon",
        solid_density=435.0 / 0.544 * u.kg / u.m**3,           # particle density rho_b / (1 - eps), Table 1
        heat_capacity=1040 * u.J / (u.kg * u.K),
        thermal_conductivity=0.63 * u.W / (u.m * u.K),
        particle_void_fraction=0.0,
    )
    # Dual-site Langmuir in concentration form for CO2; helium does not adsorb.
    ads.set_isotherm("dual_site_langmuir_c", {
        "CarbonDioxide": {"m1": 0.418 * u.mol / u.kg, "b1": 2.05e-6 * u.m**3 / u.mol, "q1": 29.98 * u.kJ / u.mol,
                          "m2": SITE2_CAPACITY * u.mol / u.kg,  "b2": 3.32e-6 * u.m**3 / u.mol, "q2": 20.367 * u.kJ / u.mol},
    }, components=["CarbonDioxide"])
    ads.set_isotherm("inert", components=["Helium"])
    # Linear driving force; the paper's CO2 coefficient (Eqs. 6-7: film and macropore resistances).
    ads.set_rate_model("CarbonDioxide", "ldf", "constant", k=ldf)
    ads.set_rate_model("Helium", "ldf", "constant", k=0 / u.s)
    # -dU_1 of Table 2; with the isosteric_rt_sensible convention the engine releases
    # -dU + R T + (Cp_gas - Cp_ads) T at the local state, as the paper's energy balance does (Eq. A4).
    ads.heat_of_adsorption["CarbonDioxide"] = 29980.0 * u.J / u.mol
    ads.heat_of_adsorption["Helium"] = 0 * u.J / u.mol
    return ads


def build(case: str) -> sk.Simulation:
    """The breakthrough experiment at one feed flow ("50", "100" or "200" ccm), ready to run."""
    cfg = FLOW_RATES[case]
    sim = sk.Simulation.new(
        title=f"CO2/He breakthrough{'' if str(case) == '100' else f', {case} ccm'} (Ward, 2022)",
        description=f"CO2 breakthrough on activated carbon (Ward & Pini 2022), {SPEED[case]} flow rate "
                    f"({case} ccm): pure CO2 fed into a bed initially full of helium.",
        author="Skarstrom examples",
    )

    # ---- fluid ---------------------------------------------------------------------
    sim.add_component("CarbonDioxide")
    sim.add_component("Helium")                                # the CO2/He experiment (Sect. 2)
    sim.fluid.adsorbed_heat_capacity_mode = "constant"
    sim.fluid.heat_of_adsorption_convention = "isosteric_rt_sensible"
    sim.fluid.adsorbed_heat_capacity["CarbonDioxide"] = 36.96 * u.J / (u.mol * u.K)
    sim.fluid.adsorbed_heat_capacity["Helium"] = 0 * u.J / (u.mol * u.K)
    # Table 1: one constant 840 J/(kg K) for the gas, given to each component per mole with its
    # own molar mass, so that every CO2/He mixture has 840 J/(kg K).
    sim.fluid.gas_heat_capacity_mode = "constant"
    sim.fluid.gas_heat_capacity["CarbonDioxide"] = 840.0 * 44.0098e-3 * u.J / (u.mol * u.K)
    sim.fluid.gas_heat_capacity["Helium"] = 840.0 * 4.002602e-3 * u.J / (u.mol * u.K)

    # ---- adsorbent -------------------------------------------------------------------
    add_activated_carbon(sim, cfg["ldf"])

    # ---- column: 0.286 m x 18.9 mm tube ---------------------------------------------------
    sim.bed.set_shape("cylinder", diameter=18.9 * u.mm)
    sim.bed.ambient_temperature = AMBIENT                       # assumption (Table 1: 291.4 K)
    sim.bed.set_thermal_equilibrium("lte")                     # gas and solid at one temperature
    sim.bed.set_particle_heat_transfer("constant", particle_htc=100 * u.W / (u.m**2 * u.K))
    for void in (sim.bed.bottom_void, sim.bed.top_void):       # no dead volume at the column ends
        void.enabled = False
        void.volume = 1e-4 * u.m**3
        void.resistance_coefficient = 0 * u.Pa * u.s / u.m
    # Aluminium tube: pure aluminium's properties (not a preset alloy), so a custom material.
    sim.wall.set_material("custom", density=2700 * u.kg / u.m**3, heat_capacity=902 * u.J / (u.kg * u.K),
                          thermal_conductivity=205 * u.W / (u.m * u.K))
    sim.wall.thickness = 0.00325   # 3.25 mm, in m as the deck stores it (3.25 * u.mm converts to 0.0032500000000000003)
    sim.wall.set_boundary("fixed", fixed_temperature=AMBIENT)       # Table 4: wall ends at T_a

    layer = sim.add_layer("Activated Carbon", composition={"Activated Carbon": 1.0}, momentum="blake_kozeny",
                          length=0.286 * u.m, cells=60, bed_void_fraction=0.456, particle_diameter=3 * u.mm)
    # The paper's dispersion: Eq. 4, D_L = 0.7 D_m + v_F r_p (D_m = 0.605e-5 m2/s, Table 1), times the
    # factor 4 fitted to the outlet composition (Sect. 3.2); a constant per flow rate.
    layer.set_dispersion("constant", dispersion_coefficient=paper_dispersion(cfg["feed_flow"]) * u.m**2 / u.s)
    layer.set_heat_dispersion("constant", heat_dispersion_coefficient=cfg["axial_conductivity"])  # Eqs. 8-10
    layer.set_internal_heat_transfer("constant", internal_htc=cfg["internal_htc"])
    # Wall to ambient by natural convection, Holman correlation Nu = c Re^m Pr^n.
    layer.set_external_heat_transfer("holman", holman_c=0.027, holman_m=0.8, holman_n=1 / 3,
                                     external_velocity=0.5 * u.m / u.s)

    # ---- initial state: the bed full of helium at 1 bar and Table 1's 291.4 K -------------
    sim.initial_conditions.pressure = 1 * u.bar
    sim.initial_conditions.temperature = 291.4 * u.K
    sim.initial_conditions.wall_temperature = 291.4 * u.K
    sim.initial_conditions.velocity = 0 * u.m / u.s
    sim.initial_conditions.y["Helium"] = 1.0
    sim.initial_conditions.y["CarbonDioxide"] = 0.0

    # ---- one feed step: pure CO2 in at the bottom, the top open at 1 bar -------------------
    sim.cycle.number_of_cycles = 1
    sim.cycle.step_time_mode = "time"
    feed = sim.add_step("Feed", time=3000 * u.s)
    feed.bottom.set_streams("inlet", [
        sk.Stream("CO2 Inlet", flow=sk.volumetric_flow(cfg["feed_flow"]), y={"Helium": 0.0, "CarbonDioxide": 1.0},
                  temperature=293 * u.K),
    ])
    feed.top.set_pressure("outlet", 1 * u.bar, y={"CarbonDioxide": 0.0, "Helium": 1.0}, temperature=293 * u.K)

    # ---- solver (SUNDIALS IDA), cyclic steady state, energy balance ----------------------
    sim.settings.init_step = 1e-10 * u.s
    sim.settings.min_step = 1e-15 * u.s
    sim.settings.max_step = 0 * u.s                              # no limit on the integrator step
    sim.settings.reltol = 1e-6
    sim.settings.nonlin_conv_coef = 0.1
    sim.settings.max_order = 5
    sim.settings.max_nonlin_iters = 15
    sim.settings.max_conv_fails = 200
    sim.settings.max_err_test_fails = 40
    sim.settings.max_num_steps = 100000
    sim.settings.max_iters_per_step = 50000
    sim.settings.advection_scheme = "weno_scaled"
    sim.settings.max_cycles_to_keep = 1
    sim.settings.max_log_points_per_step = 200
    sim.settings.acceleration_method = "none"
    sim.css.method = "none"                                    # a single breakthrough, no cycles
    sim.css.min_cycles = 5
    sim.css.molar_absolute_tolerance = 1e-4
    sim.css.molar_relative_tolerance = 1e-4
    sim.css.mass_balance_tolerance = 0.005
    sim.energy_balance.energy_balance_mode = "non_isothermal"
    sim.energy_balance.isothermal_use_initial_temperature = True
    sim.energy_balance.isothermal_temperature = 298.15 * u.K
    return sim


def main(argv=None) -> int:
    args = c.parser(__doc__.splitlines()[0], list(FLOW_RATES)).parse_args(argv)
    plt = c.pyplot(args)
    rows = []
    for q in c.selected(args):
        sim = build(q)
        if args.cycles is not None:
            sim.cycle.number_of_cycles = int(args.cycles)
        c.run(sim, f"Ward 2022, {q} ccm", args.quiet)
        y = sim.series("mole_fraction", "CarbonDioxide", location="top", cycle=0)
        T = sim.series("temperature", z=Z_TC, cycle=0)
        t_br = c.crossing_time(y.time, y.values, 0.5)
        lo = c.reference("ward_2022", f"Q{q}ccm", "breakthrough_time_CI_low")
        hi = c.reference("ward_2022", f"Q{q}ccm", "breakthrough_time_CI_high")
        row = [f"{q} ccm", c.fmt(t_br), "-" if lo is None else f"[{lo:g}, {hi:g}]", "-", "-"]
        data_dir = c.DATA / "ward_2022" / f"Qin={q}"
        data_y = data_T = None
        t_meas = math.nan
        if data_dir.is_dir():
            t_e, y_e = c.load_csv(data_dir / f"outlet_CO2_mole_fraction[-]_Qin={q}[ccm].csv")
            tT_e, T_e = c.load_csv(data_dir / f"temperature[K]_z=0.0715[m]_Qin={q}[ccm].csv")
            row[3] = c.fmt(c.nrmse(y.time, y.values, t_e, y_e))  # feed is pure CO2: already normalised
            row[4] = c.fmt(c.nrmse(T.time, T.values, tT_e, T_e))
            data_y, data_T = (t_e, y_e), (tT_e, T_e)
            t_meas = c.crossing_time(t_e, y_e, 0.5)
        rows.append(row)
        front = f"front time (y = 0.5): simulated {c.fmt(t_br, 4)} s"
        if not math.isnan(t_meas):
            front += f", measured {c.fmt(t_meas, 4)} s"
        if lo is not None:
            front += f", paper-model 95% CI [{lo:g}, {hi:g}] s"
        c.breakthrough_figure(
            plt, f"ward_2022_{q}ccm.png",
            f"Ward & Pini 2022: CO2 breakthrough on activated carbon, {q} cm3/min",
            "pure CO2 into a helium-filled column, 1 bar, 293 K",
            f"{front}; curve NRMSE {row[3]}; thermocouple RMSE {row[4]} K",
            "Calibrated: the model is fitted to these same curves, so this is a fit, not a validation.",
            outlet=[c.Trace("outlet CO2", (y.time, y.values), data_y)],
            temperature=[c.Trace(f"z = {Z_TC} m", (T.time, T.values), data_T)],
            ylabel_outlet="outlet CO2 mole fraction [-]",
            ylabel_temperature=f"temperature at z = {Z_TC} m [K]")
    print()
    c.table(rows, ["case", "t_br (y=0.5) [s]", "paper model 95% CI [s]", "NRMSE y_CO2", "RMSE T [K]"])
    if not c.have_reference_data():
        print("(run from a repository checkout to compare with the digitised data)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
