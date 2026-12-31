"""Henrotin et al. (2024): CO2/N2 VPSA pilot with zeolite 13X and MIL-160(Al).

Builds each case from scratch in code: the fluid, the adsorbent (the authors'
own isotherm fits with IAST), the UMONS pilot column, the steps and their
devices, the KPI definition and the solver settings. The MIL-160(Al) decks
load the library entry mil_160_al_henrotin2024 (data/adsorbents/library.json);
the 13X adsorbent is set here. Every value is set explicitly, with its unit;
values the paper does not state are marked ASSUMPTION
(core/test/papers/henrotin_2024/README.md lists them).

Cases:

    Breakthrough_13X, Breakthrough_MIL160
        Section 3.1: one column, 1 Nm3/h of 15/85 CO2/N2 into a clean bed.
    13X_Exp23, MIL160_Exp27
        The 3-bed 6-step dual-reflux cycle (Fig. 2) at the conditions of
        experiment 23 (13X, best recovery) and 27 (MIL-160(Al), purity and
        recovery > 90 %), the two runs of Figs. S4 and S5. The other Table 4
        experiments (13X 3, MIL-160 3 and 36) use the same decks with other
        values of the user variables (EXPERIMENTS below).

The cycle: adsorption (2 bar), heavy reflux (HR), co-current evacuation,
counter-current evacuation (0.1 bar, the CO2 product), light reflux (LR) and
light product pressurisation (LPP). One bed is solved; the beds that run at
the same time are represented by connections between the simultaneous steps:

    Ads-1 (t_LR)  | Ads-2 (t_LPP) | HR (t_LR) | Co-evac (t_co) | Cn-evac (t_cn) | LR (t_LR) | LPP (t_LPP)

    Ads-1 top "LR draw"       -> LR top "LR in"         (light reflux gas, Q_LR)
    Ads-2 top "LPP valve out" <-> LPP top "LPP valve in" (light product pressurisation)
    LR bottom "LR pump"       -> HR bottom "HR in"      (heavy reflux gas, compressed to the bed)

Some values of the pilot are not in the source. They are fitted to the pilot's own
measurements (BED and CALIBRATION below; the paper README, "Calibration"):

  - the CO2 isotherm of 13X (our refit, not SI Table S1), the bed-to-wall coefficient,
    the axial heat dispersion and the heat capacity: from the isotherm points (Fig. 4)
    and the breakthroughs (Fig. 5);
  - the CO2 rate coefficients, the effective speed of the vacuum pump at the bed and the
    dead volumes at the two ends of the column: from 16 of the 70 cycle runs.

    python examples/henrotin_2024.py                      # the two breakthroughs and the five Table 4 runs
    python examples/henrotin_2024.py --case 13X_Exp23
    python examples/henrotin_2024.py --doe 13X --workers 4  # every run of SI Table S2 (13X) or S3 (MIL160)
    python examples/henrotin_2024.py --calibrate --workers 4  # fit CALIBRATION and k_co2 to the training runs
    python examples/henrotin_2024.py --save-decks         # rewrite examples/decks/

``build("13X_Exp23")`` returns the configured simulation without running it
(python/tests/test_examples_build.py checks it against examples/decks/).

Reference: A. Henrotin, N. Heymans, M.E. Duprez, G. Mouchaham, C. Serre,
D. Wong, R. Robinson, D. Mulrooney, J. Casaban, G. De Weireld, Carbon Capture
Science & Technology 12 (2024) 100224. doi:10.1016/j.ccst.2024.100224
"""

from __future__ import annotations

import csv
import json
import math
import multiprocessing
import pathlib
import sys

import numpy as np

import _common as c
import skarstrom as sk
from skarstrom import calibration as cal
from skarstrom import ureg as u

PAPER = "henrotin_2024"
FEED = {"CarbonDioxide": 0.15, "Nitrogen": 0.85}       # Section 2.2: 15/85 %vol CO2/N2
N2 = {"CarbonDioxide": 0.0, "Nitrogen": 1.0}
NO_GAS = {"CarbonDioxide": 0.0, "Nitrogen": 0.0}
NM3H = 1.0 / 0.0224141 / 3600.0                        # mol/s per Nm3/h (0 C, 1 atm)
P_ATM = 1.01325e5                                      # Pa

# ---- the two adsorbents -------------------------------------------------------------------
# Table 2 (pellets) and SI Table S1 (isotherms: q_s [mmol/g], b0 [1/bar], dH [kJ/mol], form
# q_s b0 exp(dH/(R T)) p / (1 + b0 exp(dH/(R T)) p)). Mixtures by IAST (Section 2.3).
#
# The CO2 isotherm of 13X is OUR REFIT, not SI Table S1. The Table S1 fit loses too much
# capacity above 40 C: at 0.2 bar it keeps 52 % of its 20 C loading at 60 C, where published
# isotherms of 13X keep 60-68 %. The bed reaches 92 C in the breakthrough; with the Table S1
# fit the simulated front is early and too cold. The refit uses the digitised points of Fig. 4 (20, 30, 40 C)
# and the breakthrough of Fig. 5 together (the paper README, "Calibration"). TABLE_S1_13X_CO2
# keeps the authors' fit; the paper test compares it with the authors' IAST numbers.
TABLE_S1_13X_CO2 = dict(m1=2.53, b1=1.84e-7, q1=42.45, m2=1.71, b2=1.89e-8, q2=56.64)
ADSORBENTS = {
    "13X": dict(
        name="Zeolite 13X (Henrotin 2024)", label="Zeolite 13X",
        pellet_density=1178.83,              # kg/m3, Table 2
        bed_void=0.41,                       # Table 2, bed porosity
        pellet_d=1.61e-3, pellet_l=4.50e-3,  # m, Table 2, mean diameter and length (cylinders)
        mass=0.8002,                         # kg per column, Table 2
        # ASSUMPTION: not stated in the source. Particle voidage 0.35 as for 13X pellets in
        # Estupinan Perez et al. (2019), Table 1.
        particle_voidage=0.35,
        co2=("dual_site_langmuir_p", dict(m1=2.175, b1=2.095e-7, q1=40.85, m2=2.225, b2=3.102e-4, q2=30.67)),  # REFIT
        n2=("single_site_langmuir_p", dict(m1=2.81, b1=1.23e-5, q1=22.67)),
        hoa_co2=41.21,                       # kJ/mol, Table 3
        hoa_n2=22.67,                        # kJ/mol, Table S1 (Langmuir dH of N2)
    ),
    "MIL160": dict(
        # The library entry: pellet density 554.65 kg/m3 (Table 2), the Table S1 Langmuir fits
        # with IAST, the heats of adsorption of Table 3 and Table S1. ASSUMPTION (in the entry):
        # particle voidage 0.35 is not stated in the source; it is the MIL-160(Al) value of
        # Ferre et al. (2026), Table 2. The entry's heat capacity (1070 J/(kg K), the same
        # source) is replaced by the fitted one of BED.
        library="mil_160_al_henrotin2024", label="MIL-160(Al)",
        particle_voidage=0.35,
        bed_void=0.30,
        pellet_d=2.07e-3, pellet_l=4.20e-3,
        mass=0.446,
    ),
}

# ---- the bed: transport and heat, fitted (the paper README, "Calibration") -------------------
# Constant closures, fitted to the breakthrough of each adsorbent (Fig. 5: the outlet CO2 and
# the two thermocouples). The axial mass dispersion is not fitted: it is the Ruthven correlation.
#   internal_htc: gas to wall [W/(m2 K)]; heat_dispersion: axial [W/(m K)];
#   heat_capacity: of the pellets [J/(kg K)], an effective value (the paper gives none);
#   k_co2: linear-driving-force coefficient of CO2 [1/s], fitted to the cycle runs. One value
#       serves the 13X breakthrough and cycles. The MIL-160(Al) breakthrough needs a value 2.4
#       times that of its cycles (k_co2_breakthrough): an open mismatch of the model.
#   k_n2: N2 is fast; the results do not depend on it at 1 1/s.
BED = {
    "13X": dict(internal_htc=3.16, heat_dispersion=0.206, heat_capacity=792.0, k_co2=0.0131, k_n2=1.0),
    "MIL160": dict(internal_htc=3.43, heat_dispersion=0.384, heat_capacity=1145.0, k_co2=0.0198,
                   k_co2_breakthrough=0.047, k_n2=1.0),
}

# ---- the pilot (Section 2.1) ----------------------------------------------------------------
LENGTH = 0.30            # m
THERMOCOUPLES = (0.05, 0.25)   # m above the bottom of the bed (column 1, Section 2.1)
DIAMETER = 0.0701        # m
CELLS = 30

# ---- the cycle experiments (SI Tables S2 and S3; the Table 4 runs) ---------------------------
# t_ads, t_LR, t_co [s], Q_LR [Nm3/h], P_ads, p_co, p_cn [bar].
EXPERIMENTS = {
    "13X_Exp3":     dict(adsorbent="13X", t_ads=147, t_LR=100, t_co=26, Q_LR=0.22, p_ads=2, p_co=0.6, p_cn=0.1),
    "13X_Exp23":    dict(adsorbent="13X", t_ads=128, t_LR=40, t_co=24, Q_LR=0.3, p_ads=2, p_co=0.6, p_cn=0.1),
    "MIL160_Exp3":  dict(adsorbent="MIL160", t_ads=160, t_LR=100, t_co=20, Q_LR=0.2, p_ads=2, p_co=0.5, p_cn=0.1),
    "MIL160_Exp27": dict(adsorbent="MIL160", t_ads=130, t_LR=75, t_co=20, Q_LR=0.15, p_ads=2, p_co=0.6, p_cn=0.1),
    "MIL160_Exp36": dict(adsorbent="MIL160", t_ads=100, t_LR=40, t_co=20, Q_LR=0.3, p_ads=2, p_co=0.6, p_cn=0.1),
}
# The deck of each adsorbent; the other experiments change only these user variables.
CYCLE_DECK_CASE = {"13X": "13X_Exp23", "MIL160": "MIL160_Exp27"}
EXPERIMENT_VARIABLES = ("t_ads", "t_LR", "t_co", "Q_LR", "p_co")

# ---- the breakthroughs (Section 3.1) ---------------------------------------------------------
# 1 Nm3/h of CO2/N2; the feed composition (15/85 on 13X, 15.4/84.6 on MIL-160(Al)) and the
# inlet pressure of the run, at which the authors evaluate IAST. T_start is the thermocouple
# reading of Fig. 5 at time 0. The feed and the ambient temperature are not stated; T_feed and
# T_amb are fitted with BED.
BREAKTHROUGHS = {
    "Breakthrough_13X": dict(adsorbent="13X", y_co2=0.150, p_in=1.39e5, T_start=297.0, T_feed=301.0, T_amb=302.1,
                             time=9000.0),
    "Breakthrough_MIL160": dict(adsorbent="MIL160", y_co2=0.154, p_in=1.38e5, T_start=298.1, T_feed=296.0,
                                T_amb=293.0, time=5000.0),
}

# ---- calibration (the paper README, "Calibration") ------------------------------------------
# Three values of the pilot that the source does not give, fitted together with the two CO2 rate
# coefficients of BED to the measured purity and recovery of 16 training runs (SI Tables S2 and
# S3), and checked on the pressure of SI Figs. S4 and S5 and on the other 54 runs. One pump and
# one set of columns serve both adsorbents, so these three values are shared.
#   vacuum_pump_speed: the effective pumping speed at the bed [m3/h at suction]. The HiScroll 6
#       is rated 6.1 m3/h at atmospheric pressure; the flow meter, the Pirani gauge, the PID
#       valve and the lines are in series with it (Section 2.1).
#   feed_end_volume, product_end_volume: well-mixed dead volumes at the bottom and at the top of
#       each column [L]: the filters, the plenums and the lines to the valves (Section 2.1; not
#       stated).
CALIBRATION = {"vacuum_pump_speed": 3.57, "feed_end_volume": 0.38, "product_end_volume": 0.95}

# ASSUMPTION (not stated in the source): the temperature of the feed, the ambient and the
# initial bed during the cycle experiments. Figs. S4 and S5 show the beds at 13-21 C at the
# end of LPP and at 13-33 C over the cycle; 20 C is also the lowest isotherm temperature.
T_CYCLE = 293.15

DECKS = {
    "Breakthrough_13X": "Henrotin2024_13X_Breakthrough",
    "Breakthrough_MIL160": "Henrotin2024_MIL160_Breakthrough",
    "13X_Exp23": "Henrotin2024_13X_Exp23",
    "MIL160_Exp27": "Henrotin2024_MIL160_Exp27",
}


def equivalent_sphere_diameter(d: float, length: float) -> float:
    """6 V / S of a cylinder pellet of diameter d and length `length` (the Ergun particle size)."""
    volume = math.pi * d * d / 4 * length
    surface = math.pi * d * length + 2 * math.pi * d * d / 4
    return 6 * volume / surface


def add_adsorbent(sim: sk.Simulation, key: str) -> str:
    a = ADSORBENTS[key]
    if "library" in a:
        sim.add_library_adsorbent(a["library"])
        with open(sk.adsorbent_path(a["library"]), encoding="utf-8") as f:
            name = json.load(f)["value0"]["Name"]
        sim.adsorbents[name].heat_capacity = BED[key]["heat_capacity"] * u.J / (u.kg * u.K)
        return name
    ads = sim.add_adsorbent(
        a["name"],
        solid_density=a["pellet_density"] * u.kg / u.m**3,
        heat_capacity=BED[key]["heat_capacity"] * u.J / (u.kg * u.K),
        thermal_conductivity=0.5 * u.W / (u.m * u.K),   # ASSUMPTION: engine default (no effect in LTE)
        particle_void_fraction=a["particle_voidage"],
    )
    for comp, (kind, p) in (("CarbonDioxide", a["co2"]), ("Nitrogen", a["n2"])):
        params = {"m1": p["m1"] * u.mol / u.kg, "b1": p["b1"] / u.bar, "q1": p["q1"] * u.kJ / u.mol}
        if "m2" in p:
            params.update({"m2": p["m2"] * u.mol / u.kg, "b2": p["b2"] / u.bar, "q2": p["q2"] * u.kJ / u.mol})
        ads.set_isotherm(kind, {comp: params}, components=[comp])
    ads.set_mixing_rule("iast")
    ads.heat_of_adsorption["CarbonDioxide"] = a["hoa_co2"] * u.kJ / u.mol
    ads.heat_of_adsorption["Nitrogen"] = a["hoa_n2"] * u.kJ / u.mol
    return a["name"]


def set_rate_model(ads, k_co2, k_n2: float) -> None:
    """Linear driving force with constant coefficients [1/s] (BED). ``k_co2`` can be the name of a user variable."""
    ads.set_rate_model("CarbonDioxide", "ldf", "constant", k=k_co2 if isinstance(k_co2, str) else k_co2 / u.s)
    ads.set_rate_model("Nitrogen", "ldf", "constant", k=k_n2 / u.s)


def column(sim: sk.Simulation, key: str, T_amb: float, k_co2: float) -> None:
    """The UMONS pilot column, 30 cm x 7.01 cm (Section 2.1), filled with one adsorbent (Table 2)."""
    a, bed = ADSORBENTS[key], BED[key]
    name = add_adsorbent(sim, key)
    sim.bed.set_shape("cylinder", diameter=DIAMETER * u.m)
    sim.bed.ambient_temperature = T_amb * u.K
    sim.bed.set_thermal_equilibrium("lte")
    sim.bed.set_particle_heat_transfer("constant", particle_htc=100 * u.W / (u.m**2 * u.K))
    # CALIBRATION: the dead volumes at the two ends.
    for void, volume in ((sim.bed.bottom_void, "feed_end_volume"), (sim.bed.top_void, "product_end_volume")):
        void.enabled = True
        void.volume = CALIBRATION[volume] / 1000.0 * u.m**3   # L -> m3
        void.resistance_coefficient = 0 * u.Pa * u.s / u.m
    # ASSUMPTION: the wall is not described. A 3 mm stainless-steel tube in still air, with no
    # heat flow through its two ends.
    sim.wall.set_material("ss316l", density=7800 * u.kg / u.m**3, heat_capacity=502 * u.J / (u.kg * u.K),
                          thermal_conductivity=16 * u.W / (u.m * u.K))
    sim.wall.thickness = 3 * u.mm
    sim.wall.set_boundary("zero_flux")
    d_p = equivalent_sphere_diameter(a["pellet_d"], a["pellet_l"])
    layer = sim.add_layer("Adsorbent", composition={name: 1.0}, momentum="ergun", length=LENGTH * u.m,
                          cells=CELLS, bed_void_fraction=a["bed_void"], particle_diameter=d_p * u.m)
    set_rate_model(sim.adsorbents[name], k_co2, bed["k_n2"])
    layer.set_dispersion("ruthven")
    layer.set_heat_dispersion("constant", heat_dispersion_coefficient=bed["heat_dispersion"] * u.W / (u.m * u.K))
    layer.set_internal_heat_transfer("constant", internal_htc=bed["internal_htc"] * u.W / (u.m**2 * u.K))
    # ASSUMPTION: not in the source. Wall to the still ambient air 10 W/(m2 K).
    layer.set_external_heat_transfer("constant", external_htc=10 * u.W / (u.m**2 * u.K))


def solver_settings(sim: sk.Simulation) -> None:
    s = sim.settings
    s.init_step = 1e-10 * u.s
    s.min_step = 1e-15 * u.s
    s.max_step = 2 * u.s
    s.reltol = 1e-6
    s.max_conv_fails = 200
    s.max_err_test_fails = 40
    s.max_num_steps = 100000
    s.advection_scheme = "weno_scaled"
    s.max_cycles_to_keep = 1
    s.max_log_points_per_step = 200
    sim.energy_balance.energy_balance_mode = "non_isothermal"


def short_label(adsorbent: dict) -> str:
    """The adsorbent as the deck titles write it ("13X", "MIL-160(Al)")."""
    return adsorbent["label"].removeprefix("Zeolite ")


def new(title: str, description: str) -> sk.Simulation:
    sim = sk.Simulation.new(title=title, description=description, author="Henrotin et al. (2024)")
    sim.add_component("CarbonDioxide")
    sim.add_component("Nitrogen")
    return sim


# ---- breakthrough ---------------------------------------------------------------------------

def isotherm_note(key: str) -> str:
    """What the deck's description says about the isotherms and the fitted values."""
    iso = ("Isotherms: N2 from the authors' fit (SI Table S1); CO2 is OUR REFIT to the measured isotherm points "
           "(Fig. 4) and the breakthrough (Fig. 5), not SI Table S1." if key == "13X" else
           "Isotherms: the authors' fits (SI Table S1).")
    return (iso + " Mixtures by IAST. Heat transfer, heat capacity, CO2 rate coefficient, vacuum pump speed and dead "
            "volumes are fitted to the pilot's measurements; the axial dispersion is the Ruthven correlation.")


def build_breakthrough(case: str) -> sk.Simulation:
    b = BREAKTHROUGHS[case]
    a, bed = ADSORBENTS[b["adsorbent"]], BED[b["adsorbent"]]
    feed = {"CarbonDioxide": b["y_co2"], "Nitrogen": 1.0 - b["y_co2"]}
    percent = 100.0 * b["y_co2"]
    sim = new(f"CO2/N2 breakthrough, {short_label(a)} (Henrotin, 2024)",
              f"Breakthrough of 1 Nm3/h of {percent:g}/{100.0 - percent:g} CO2/N2 through one column of the UMONS VPSA "
              "pilot (30 cm x 7.01 cm), Henrotin et al. (2024), Section 3.1. The bed starts clean, full of N2 "
              "at the run pressure. " + isotherm_note(b["adsorbent"]))
    column(sim, b["adsorbent"], b["T_amb"], bed.get("k_co2_breakthrough", bed["k_co2"]))
    sim.initial_conditions.pressure = b["p_in"] * u.Pa
    sim.initial_conditions.temperature = b["T_start"] * u.K
    sim.initial_conditions.wall_temperature = b["T_start"] * u.K
    sim.initial_conditions.velocity = 0 * u.m / u.s
    sim.initial_conditions.y["Nitrogen"] = 1.0
    sim.initial_conditions.y["CarbonDioxide"] = 0.0
    sim.cycle.step_time_mode = "time"
    sim.cycle.number_of_cycles = 1
    step = sim.add_step("Breakthrough", time=b["time"] * u.s)
    step.bottom.set_streams("inlet", [
        sk.Stream("Feed", flow=sk.molar_flow(1.0 * NM3H * u.mol / u.s), y=feed, temperature=b["T_feed"] * u.K)])
    # The authors report the inlet pressure; the outlet is held there (the Ergun drop is ~1 kPa).
    step.top.set_pressure("outlet", b["p_in"] * u.Pa, y=feed, temperature=b["T_feed"] * u.K)
    solver_settings(sim)
    sim.css.method = "none"
    return sim


# ---- the 3-bed 6-step cycle ------------------------------------------------------------------

def compressor(efficiency: str) -> sk.Pump:
    """Eq. 6: adiabatic compression from 1 atm, efficiency 0.85. ASSUMPTION: gamma = 1.4."""
    return sk.Pump("compressor", "isothermal", "constant", efficiency=efficiency, suction_pressure="p_atm",
                   polytropic_index=1.4)


def vacuum_pump(speed: str | None = None) -> sk.Pump:
    """Eq. 6: adiabatic compression to 1 atm, efficiency 0.75. ASSUMPTION: gamma = 1.4."""
    extra = {"speed": speed} if speed else {}
    return sk.Pump("vacuum_pump", "isothermal", "constant", efficiency="eta_vp", discharge_pressure="p_atm",
                   polytropic_index=1.4, **extra)


def pilot_vacuum_pump(name: str, T) -> sk.PumpStream:
    """The pilot's vacuum line (Section 2.1): the PID valve holds the bed end at p_cn while the
    pump can keep up; below that the pump runs open at its effective speed S_vp (CALIBRATION).
    The shaft-power limit is set high, so that the speed sets the flow."""
    return sk.PumpStream(name, power=5 * u.kW, setpoint=sk.exponential("p_cn", time=5 * u.s),
                         pump=vacuum_pump(speed="S_vp"), y=FEED, temperature=T)


def build_cycle(case: str) -> sk.Simulation:
    e = EXPERIMENTS[case]
    a = ADSORBENTS[e["adsorbent"]]
    # The experiments that are not example decks have their number in the title.
    number = "" if case in DECKS else f", exp. {case.split('Exp')[1]}"
    sim = new(f"CO2 capture 6-step dual-reflux PVSA, {short_label(a)}{number} (Henrotin, 2024)",
              "3-bed 6-step dual-reflux VPSA of the UMONS pilot, Henrotin et al. (2024), Fig. 2: adsorption, "
              "heavy reflux (HR), co-current evacuation, counter-current evacuation (the CO2 product), light "
              "reflux (LR), light product pressurisation (LPP). 1 Nm3/h of 15/85 CO2/N2 at 2 bar, evacuation to "
              "0.1 bar. One bed is solved; the steps that run at the same time in the other two beds are linked "
              "by connections. Adsorption is split into Ads-1 (with another bed's LR) and Ads-2 (with another "
              "bed's LPP). The experiment's settings are the user variables t_ads, t_LR, t_co, Q_LR and p_co "
              "(SI Tables S2 and S3). " + isotherm_note(e["adsorbent"]))
    column(sim, e["adsorbent"], T_CYCLE, BED[e["adsorbent"]]["k_co2"])
    sim.initial_conditions.pressure = e["p_ads"] * u.bar
    sim.initial_conditions.temperature = T_CYCLE * u.K
    sim.initial_conditions.wall_temperature = T_CYCLE * u.K
    sim.initial_conditions.velocity = 0 * u.m / u.s
    sim.initial_conditions.y["Nitrogen"] = 1.0
    sim.initial_conditions.y["CarbonDioxide"] = 0.0

    V = sim.add_variable
    V("t_ads", e["t_ads"] * u.s, category="time", description="adsorption time = t_LR + t_LPP (one third of the cycle)")
    V("t_LR", e["t_LR"] * u.s, category="time", description="light reflux time = heavy reflux time")
    V("t_co", e["t_co"] * u.s, category="time", description="co-current evacuation time")
    V("t_LPP", formula="t_ads - t_LR", category="time", description="LPP time (Eq. 1)")
    V("t_cn", formula="t_ads - t_LR - t_co", category="time", description="counter-current evacuation time (Eq. 2)")
    V("p_ads", e["p_ads"] * u.bar, category="pressure", description="adsorption pressure (the N2 tank back-pressure controller)")
    V("p_co", e["p_co"] * u.bar, category="pressure", description="co-current evacuation pressure")
    V("p_cn", e["p_cn"] * u.bar, category="pressure", description="counter-current evacuation and light reflux pressure")
    V("p_atm", P_ATM * u.Pa, category="pressure", description="compressor suction and vacuum pump discharge")
    V("nm3h", NM3H * u.mol / u.s, category="custom", description="1 Nm3/h (0 C, 1 atm) as a molar flow")
    V("Q_feed", 1.0, description="feed flow [Nm3/h]")
    V("Q_LR", e["Q_LR"], description="light reflux flow [Nm3/h]")
    V("q_feed", formula="Q_feed * nm3h", category="custom", description="feed molar flow")
    V("q_LR", formula="Q_LR * nm3h", category="custom", description="light reflux molar flow")
    # ASSUMPTION: the valve coefficients are not in the source. cv_prod holds the bed at the N2
    # tank pressure (a back-pressure controller); cv_lpp brings the LPP bed close to p_ads within
    # the step, as Figs. S4 and S5 show.
    V("cv_prod", 1.0, category="custom", description="light product line to the N2 tank [mol/(s bar)]")
    V("cv_lpp", 0.01, category="custom", description="LPP valve between the adsorbing and the pressurising bed [mol/(s bar)]")
    V("eta_comp", 0.85, description="compressor efficiency (Eq. 6)")
    V("eta_vp", 0.75, description="vacuum pump efficiency (Eq. 6)")
    V("S_vp", CALIBRATION["vacuum_pump_speed"] / 3600.0, category="custom",
      description="effective vacuum pump speed at the bed [m3/s] (fitted; the paper README, Calibration)")

    sim.cycle.step_time_mode = "time"

    T = T_CYCLE * u.K
    feed_stream = lambda name: sk.Stream(name, flow=sk.molar_flow("q_feed"), y=FEED, temperature=T,
                                         pump=compressor("eta_comp"))
    # The light product goes to the 500 L N2 tank, whose back-pressure controller sets the
    # adsorption pressure (Section 2.1). The check valve stops tank gas from flowing back.
    product_valve = lambda name: sk.ValveStream(name, pressure="p_ads", cv="cv_prod", xt=0.53, y=N2,
                                                temperature=T, check_valve=True)

    ads1 = sim.add_step("Ads-1", time="t_LR")
    ads1.bottom.set_streams("inlet", [feed_stream("Feed 1")])
    ads1.top.set_streams("outlet", [
        product_valve("Light product 1"),
        sk.Stream("LR draw", flow=sk.molar_flow("q_LR"), y=NO_GAS, temperature=T),
    ])
    ads2 = sim.add_step("Ads-2", time="t_LPP")
    ads2.bottom.set_streams("inlet", [feed_stream("Feed 2")])
    ads2.top.set_streams("outlet", [
        product_valve("Light product 2"),
        sk.ValveStream("LPP valve out", pressure="p_ads", cv="cv_lpp", xt=0.53, y=NO_GAS, temperature=T),
    ])
    # HR: the LR bed's vacuum-pump discharge, through the reflux mass-flow controller and the KNF
    # compressor, into the bottom (Section 2.1); top to the N2 tank.
    hr = sim.add_step("HR", time="t_LR")
    hr.bottom.set_streams("inlet", [
        sk.Stream("HR in", flow=sk.molar_flow("q_LR"), y=FEED, temperature=T, pump=compressor("eta_comp"))])
    hr.top.set_streams("outlet", [product_valve("Light product HR")])
    # Co-evac: vented to the atmosphere, then pumped down to p_co (Section 2.1); bottom closed.
    co = sim.add_step("Co-evac", time="t_co")
    co.bottom.set_closed()
    co.top.set_pressure("outlet", sk.exponential("p_co"), y=N2, temperature=T, pump=vacuum_pump())
    # Cn-evac: the CO2 product to the CO2 tank through the vacuum pump; top closed.
    cn = sim.add_step("Cn-evac", time="t_cn")
    cn.top.set_closed()
    cn.bottom.set_streams("outlet", [pilot_vacuum_pump("Cn pump", T)])
    # LR: light product in at the top through the reflux flow controller; bottom to the vacuum
    # pump, whose discharge goes to the HR bed.
    lr = sim.add_step("LR", time="t_LR")
    lr.top.set_streams("inlet", [sk.Stream("LR in", flow=sk.molar_flow("q_LR"), y=N2, temperature=T)])
    lr.bottom.set_streams("outlet", [pilot_vacuum_pump("LR pump", T)])
    # LPP: light product in at the top through the LPP valve from the bed in Ads-2; bottom closed.
    lpp = sim.add_step("LPP", time="t_LPP")
    lpp.bottom.set_closed()
    lpp.top.set_streams("inlet", [
        sk.ValveStream("LPP valve in", pressure="p_ads", cv="cv_lpp", xt=0.53, y=N2, temperature=T)])

    sim.connect(ads1.top["LR draw"], lr.top["LR in"])
    sim.connect(ads2.top["LPP valve out"], lpp.top["LPP valve in"])
    sim.connect(lr.bottom["LR pump"], hr.bottom["HR in"])

    # Eqs. 3-4: the product is the counter-current evacuation gas (the CO2 tank); the feed is
    # the fresh feed of both adsorption steps.
    sim.kpi.track("CarbonDioxide", feed=[ads1.bottom["Feed 1"], ads2.bottom["Feed 2"]], product=[cn.bottom["Cn pump"]])

    solver_settings(sim)
    # Section 2.2: the authors stop a run when purity and recovery change by less than 0.1 %
    # per cycle (30 to 40 cycles).
    sim.css.method = "end_of_cycle_state"
    # The 13X decks approach the CSS slowly (thermal): 269 cycles plain, 102 with Aitken, at
    # the same KPIs to 0.01 percentage points.
    sim.settings.acceleration_method = "aitken"
    sim.cycle.number_of_cycles = 300
    sim.css.min_cycles = 5
    sim.css.molar_absolute_tolerance = 1e-4
    sim.css.molar_relative_tolerance = 1e-4
    sim.css.mass_balance_tolerance = 0.005
    return sim


def build(case: str) -> sk.Simulation:
    """The simulation of one case (a breakthrough, or any experiment of EXPERIMENTS), ready to run."""
    if case in BREAKTHROUGHS:
        return build_breakthrough(case)
    if case in EXPERIMENTS:
        return build_cycle(case)
    raise KeyError(f"no case {case!r}; cases: {', '.join([*BREAKTHROUGHS, *EXPERIMENTS])}")


def for_experiment(sim: sk.Simulation, case: str) -> sk.Simulation:
    """Set the user variables of experiment `case` on a cycle deck of the same adsorbent."""
    e = EXPERIMENTS[case]
    for name in EXPERIMENT_VARIABLES:
        value = e[name] * (1e5 if name.startswith("p_") else 1.0)
        sim.set(f"variable[{name}]", value)
    return sim


# ---- the design of experiments (SI Tables S2 and S3) -----------------------------------------

DOE_SETTINGS = ("t_ads", "t_LR", "t_co", "Q_LR", "p_ads", "p_co", "p_cn")


def doe(adsorbent: str) -> list[dict]:
    """The runs of SI Table S2 (13X) or S3 (MIL160): core/data/henrotin_2024/doe_<adsorbent>.csv."""
    path = c.DATA / "henrotin_2024" / f"doe_{adsorbent}.csv"
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    names = {"experiment": "n", "t_ads [s]": "t_ads", "t_LR [s]": "t_LR", "t_co [s]": "t_co",
             "Q_LR [Nm3/h]": "Q_LR", "p_ads [bar]": "p_ads", "p_co [bar]": "p_co", "p_cn [bar]": "p_cn",
             "purity [%]": "purity", "purity uncertainty [%]": "purity_u", "recovery [%]": "recovery",
             "recovery uncertainty [%]": "recovery_u", "energy [kWh/t]": "energy"}
    return [{names[k]: float(v) for k, v in r.items() if k in names} for r in rows]


def run_doe_case(args: tuple[str, dict]) -> dict:
    """Run one DOE experiment to CSS; return its settings, the measured and the simulated KPIs."""
    adsorbent, row = args
    case = f"{adsorbent}_Exp{int(row['n'])}"
    EXPERIMENTS.setdefault(case, dict(adsorbent=adsorbent, **{k: row[k] for k in DOE_SETTINGS}))
    sim = build_cycle(case)
    result = sim.run()
    k = sim.kpis(cycle=-1)[0]
    return dict(row, case=case, ok=result.ok, css=result.css_reached, sim_purity=100 * k.purity,
                sim_recovery=100 * k.recovery, sim_energy=k.energy_consumption / 3600.0)


def run_doe(adsorbent: str, workers: int) -> list[dict]:
    jobs = [(adsorbent, row) for row in doe(adsorbent)]
    with multiprocessing.get_context("spawn").Pool(workers) as pool:
        results = pool.map(run_doe_case, jobs, chunksize=1)
    c.table([(r["case"], f"{r['purity']:.1f}", f"{r['sim_purity']:.1f}", f"{r['recovery']:.1f}",
              f"{r['sim_recovery']:.1f}", "yes" if r["css"] else "no") for r in results],
            ["case", "purity pilot", "purity sim", "recovery pilot", "recovery sim", "CSS"])
    for key in ("purity", "recovery"):
        err = np.array([r[f"sim_{key}"] - r[key] for r in results])
        print(f"  {key}: RMSE {np.sqrt(np.mean(err ** 2)):.2f} points, mean error {err.mean():+.2f}, "
              f"largest {err[np.argmax(np.abs(err))]:+.2f}")
    return results


# ---- the calibration (the paper README, "Calibration") ----------------------------------------
# The training runs: 8 per adsorbent, spread over the factor ranges of SI Tables S2 and S3. The
# other 54 runs are the validation. MIL-160(Al) run 11 is not used: its measured energy
# (176 kWh/t) is half that of its neighbours while its recovery is 30 points lower, which
# suggests a fault in the measured product flow.
TRAINING = {"13X": (1, 3, 4, 7, 13, 19, 23, 26), "MIL160": (3, 6, 12, 18, 27, 31, 33, 36)}
# The five values: the shared ones of CALIBRATION, and one CO2 rate coefficient per adsorbent.
# A calibration parameter is one path in every deck, so each training deck carries both rate
# coefficients as user variables, and its adsorbent reads its own.
CALIBRATED = {  # value: (registry path, lower, upper, search scale, factor from the SI unit)
    "vacuum_pump_speed": ("variable[S_vp]", 1.5 / 3600.0, 6.1 / 3600.0, "log", 3600.0),       # m3/s; m3/h
    "feed_end_volume": ("bed.bottom_void.volume", 0.05e-3, 1.5e-3, "log", 1e3),              # m3; L
    "product_end_volume": ("bed.top_void.volume", 0.05e-3, 3e-3, "log", 1e3),
    "k_co2 13X": ("variable[k_13X]", 0.003, 0.3, "log", 1.0),                                # 1/s
    "k_co2 MIL160": ("variable[k_MIL160]", 0.003, 0.3, "log", 1.0),
}
STEADY = 10_000   # a cycle number beyond every run: the fit compares the cyclic steady state


def calibration_case(adsorbent: str, row: dict) -> cal.Case:
    """One training run: the cycle deck at the run's settings, with the measured purity and
    recovery bound to the CO2 KPIs at the cyclic steady state."""
    case = f"{adsorbent}_Exp{int(row['n'])}"
    EXPERIMENTS.setdefault(case, dict(adsorbent=adsorbent, **{k: row[k] for k in DOE_SETTINGS}))
    sim = build_cycle(case)
    for key in ADSORBENTS:
        sim.add_variable(f"k_{key}", BED[key]["k_co2"])
    set_rate_model(next(iter(sim.adsorbents)), f"k_{adsorbent}", BED[adsorbent]["k_n2"])
    for kpi in ("purity", "recovery"):
        sim.experimental_data.add(f"CO2_{kpi}", [STEADY], [row[kpi] / 100.0], x_label="cycle",
                                  y_label=f"{kpi} [-]", observable=sk.Observable(kpi, "CarbonDioxide"),
                                  x_unit="cycle", uncertainty=[row[f"{kpi}_u"] / 100.0])
    return cal.Case(sim, ["CO2_purity", "CO2_recovery"], name=case)


def calibrate(threads: int | None) -> "cal.CalibrationResult":
    """Fit the values of CALIBRATED to the training runs with skarstrom.calibrate; print the estimates."""
    cases = [calibration_case(a, row) for a, runs in TRAINING.items() for row in doe(a) if int(row["n"]) in runs]
    start = {**CALIBRATION, **{f"k_co2 {key}": BED[key]["k_co2"] for key in BED}}
    params = [cal.Parameter(path, lo, hi, scale=scale, start=start[key] / factor)
              for key, (path, lo, hi, scale, factor) in CALIBRATED.items()]

    def progress(info):
        print(f"  iteration {info['iteration']}: S = {info['objective']:.4g} ({info['simulations']} runs)", flush=True)

    result = sk.calibrate(cases, params, threads=threads, progress=progress, max_simulations=400)
    print(result.table())
    for key, (path, _, _, _, factor) in CALIBRATED.items():
        p = next(p for p in result.parameters if p.path == path)
        print(f"  {key}: {p.value * factor:.4g} +/- {p.std_error * factor:.2g}")
    print(f"  stop: {result.stop_reason}")
    return result


# ---- results ---------------------------------------------------------------------------------

def bed_z(sim: sk.Simulation, z: float) -> float:
    """The series position [m] of a point z above the bottom of the packing. A void region is a
    cell of the column's diameter (docs/python.md, Positions), so the positions start at the
    bottom of the feed-end void."""
    if not sim.get("bed.bottom_void.enabled"):
        return z
    return z + sim.get("bed.bottom_void.volume") / (math.pi / 4.0 * sim.get("bed.diameter") ** 2)


def breakthrough_results(sim: sk.Simulation, case: str) -> dict:
    """Eq. 7 loading [mmol/g], the front time [s] (outlet y_CO2 = 7.5 %) and the peak temperature [C]
    at the immersion-sleeve thermocouples (5 cm and 25 cm above the bottom of the bed, Section 2.1)."""
    b = BREAKTHROUGHS[case]
    a = ADSORBENTS[b["adsorbent"]]
    y = sim.series("mole_fraction", "CarbonDioxide", location="top")
    t, yo = np.asarray(y.time), np.asarray(y.values)
    loading = 1.0 * NM3H * float(np.trapezoid(b["y_co2"] - yo, t)) / a["mass"]   # mol/kg = mmol/g
    peaks = {z: float(np.max(sim.series("temperature", z=bed_z(sim, z)).values)) - 273.15 for z in THERMOCOUPLES}
    return {"loading": loading, "front_time": c.crossing_time(t, yo, 0.075),
            **{f"T_max_{round(100 * z)}cm_C": v for z, v in peaks.items()}}


def main(argv=None) -> int:
    ap = c.parser(__doc__.splitlines()[0], [*BREAKTHROUGHS, *EXPERIMENTS])
    ap.add_argument("--save-decks", action="store_true", help="write the decks to examples/decks/ and stop")
    ap.add_argument("--doe", choices=("13X", "MIL160"), help="run every experiment of SI Table S2 (13X) or S3 (MIL160)")
    ap.add_argument("--workers", type=int, default=1, help="parallel runs for --doe and --calibrate")
    ap.add_argument("--calibrate", action="store_true", help="fit CALIBRATION and the CO2 rate coefficients to the TRAINING runs")
    args = ap.parse_args(argv)
    if args.calibrate:
        result = calibrate(args.workers)
        return 0 if all(math.isfinite(p.value) for p in result.parameters) else 1
    if args.doe:
        run_doe(args.doe, args.workers)
        return 0
    if args.save_decks:
        for case, deck in DECKS.items():
            print(f"wrote {c.save_deck(build(case), deck)}")
        return 0
    for case in c.selected(args):
        sim = build(case)
        if args.cycles and case in EXPERIMENTS:
            sim.cycle.number_of_cycles = args.cycles
        c.run(sim, case)
        if case in BREAKTHROUGHS:
            print(f"  {breakthrough_results(sim, case)}")
        else:
            c.print_kpis(sim)
    return 0


if __name__ == "__main__":
    sys.exit(main())
