#!/usr/bin/env python3
# Skarstrom - pressure and temperature swing adsorption simulator
# Copyright (c) 2024-2026 Sam Affleck and contributors
# Licensed under the terms in the LICENSE file at the repository root.
"""Print the CoolProp reference values of test_cubic_eos.cpp (kGolden, kJouleThomson).

Development-time only: the engine does not build, link or call CoolProp. To
regenerate the tables, run

    pip install CoolProp==8.1.0
    python core/test/unit/cubic_eos_coolprop_golden.py

and paste the output over the tables in test_cubic_eos.cpp.

The states are those of the tests. The critical constants and acentric factors
are those of CoolProp's own cubic library (get_fluid_constant on the PR / SRK
backend), and the test builds its CubicEOS from the same printed constants, so
the comparison is like for like. Every k_ij is set to 0. The gas branch is
forced (specify_phase(iphase_gas)).
"""
import CoolProp
import CoolProp.CoolProp as CP
from CoolProp import AbstractState

CASES = [
    # (label, CoolProp names, y, T [K], P [Pa])
    ("Kr 9 bar", ["Krypton"], [1.0], 303.15, 9e5),
    ("Kr/Xe 93/7 9 bar", ["Krypton", "Xenon"], [0.93, 0.07], 303.15, 9e5),
    ("CO2 10 bar", ["CO2"], [1.0], 303.15, 10e5),
    ("CO2/N2 10/90 10 bar", ["CO2", "Nitrogen"], [0.10, 0.90], 303.15, 10e5),
    ("CO2/N2 50/50 30 bar", ["CO2", "Nitrogen"], [0.5, 0.5], 313.15, 30e5),
    ("H2/CH4/CO2 70/20/10 30 bar", ["Hydrogen", "Methane", "CO2"], [0.7, 0.2, 0.1], 300.0, 30e5),
]
JT_CASES = [0, 2, 4]  # rows of CASES for the Joule-Thomson coefficient (PR)


def state(model, comps, y, T, P):
    st = AbstractState(model, "&".join(comps))
    for i in range(len(comps)):
        for j in range(i + 1, len(comps)):
            st.set_binary_interaction_double(i, j, "kij", 0.0)
    if len(comps) > 1:
        st.set_mole_fractions(y)
    st.specify_phase(CP.iphase_gas)
    st.update(CP.PT_INPUTS, P, T)
    return st


def arr(xs):
    return "{" + ", ".join(repr(float(x)) for x in xs) + "}"


def main():
    print(f"// CoolProp {CoolProp.__version__}, R = {AbstractState('PR', 'CO2').gas_constant()!r} J/(mol K)")
    for model in ("PR", "SRK"):
        for label, comps, y, T, P in CASES:
            st = state(model, comps, y, T, P)
            n = len(comps)
            Tc = [st.get_fluid_constant(i, CP.iT_critical) for i in range(n)]
            Pc = [st.get_fluid_constant(i, CP.iP_critical) for i in range(n)]
            w = [st.get_fluid_constant(i, CP.iacentric_factor) for i in range(n)]
            lnphi = [__import__("math").log(st.fugacity_coefficient(i)) for i in range(n)]
            print(f'    {{"{model} {label}", CubicModel::{"PengRobinson" if model == "PR" else "SoaveRedlichKwong"}, '
                  f"{n}, {arr(Tc)}, {arr(Pc)}, {arr(w)}, {arr(y)}, {T!r}, {P!r},\n"
                  f"     {st.compressibility_factor()!r}, {T * st.isobaric_expansion_coefficient()!r}, "
                  f"{st.hmolar_residual()!r}, {st.cpmolar() - st.cp0molar()!r}, {arr(lnphi)}}},")
    print("// Joule-Thomson (PR): label, cp0 [J/(mol K)], (dT/dP)_h [K/Pa]")
    for k in JT_CASES:
        label, comps, y, T, P = CASES[k]
        st = state("PR", comps, y, T, P)
        print(f'    {{"PR {label}", {st.cp0molar()!r}, {st.first_partial_deriv(CP.iT, CP.iP, CP.iHmolar)!r}}},')


if __name__ == "__main__":
    main()
