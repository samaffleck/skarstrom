# Ward & Pini (2024) — CO₂/N₂ PSA on Mg-MOF-74 / activated carbon

## Citation

> Ward & Pini (2024), *Ind. Eng. Chem. Res.*
> DOI: [10.1021/acs.iecr.4c01345](https://doi.org/10.1021/acs.iecr.4c01345)


> **Re-validation pending (2026-12):** the seven-step re-validation of this paper waits for its main text and SI (CC BY, not reachable from the validation environment); nothing below was re-checked against them.

## Files

| File | Purpose |
|------|---------|
| `ward_pini_2024.cpp` | `WardPini2024Test` fixture + reproduced cycle |

## Reproduced cases

| Test (`WardPini2024Test.*`) | Notes |
|-----------------------------|-------|
| `FourStepPSA` | Four-step PSA for CO₂/N₂ separation, Mg-MOF-74 + activated carbon layers |

## Key parameters

- Adsorbent: Mg-MOF-74 (single-adsorbent case of Table 4), extended
  (competitive) dual-site Langmuir (Table 1; non-competitive until the
  validation change). The activated-carbon material is defined but not used.
- Setup is inline in the test body.

## Provenance

| Deck value | Value | Source | Note |
|---|---|---|---|
| Gas holdup | bed voids only, ε_t = ε_b = 0.52 | the balances of the model the paper builds on (Ward & Pini 2022, Adsorption, Eqs. A1, A2, A4) use ρ_b/ε; the nomenclature has no total voidage | `adsorbent[Mg-MOF-74].particle_void_fraction` = 0 (and the unused activated carbon); total voidage 0.688 before 2026-11-07 |

## Related unit tests

The Table 1 isotherm parameters are also exercised as serialization roundtrip
unit tests in `core/test/unit/test_adsorbents.cpp`:
`AdsorbentTest.MgMOF74`, `AdsorbentTest.ActivatedCarbon`.

## Validation

The tests compare the simulation with the paper using the helpers in
`../../fixtures/validation_metrics.h`; the published numbers they use are in
[`reference_values.csv`](reference_values.csv) (each with its table / figure /
page). Every tolerance is the measured error rounded up, with the measured
value in a comment next to it. Results of the last run:
[validation page](../../../../docs/validation.md#ward-pini-2024)
(generated from `../validation_summary.json`).

- CO2 purity within 1.2 pp, recovery within 0.8 pp and productivity within 3.8 % of Table 4 (WENO, 100 cells, gas held in the bed voids only; heat-of-adsorption fix of 0.19.1; see below).
- The deck now uses the extended (competitive) DSL the paper states (Sect. 2.1). Energy is not compared (no pump model in the deck).

### Heat-of-adsorption convention fixed (2026-12, 0.19.1)

The deck uses the `internal_energy` heat-of-adsorption convention. Before 0.19.1 the engine released ΔH − C_p,a T per mole adsorbed under it, about 9.2 kJ/mol less than the paper's energy balance at 298 K. In that balance (Haghpanah et al. 2013, Eq. A.8, which the 2024 model builds on), the −C_p,a T Σ ∂q/∂t term is cancelled by the +C_p,g T ∂q/∂t that the gas carries through ∂p/∂t. With C_p,a = C_p,g, the net heat is therefore the stored ΔH. The engine now releases ΔH + (C_p,g − C_p,a) T, which is ΔH here ([energy balance](../../../../docs/energy-balance.md)). A thermally neutral adsorption now keeps an adiabatic bed at the feed temperature (`InternalEnergyConvention` tests). The independent SwingPy code and Haghpanah's Sect. 5 breakthrough front confirm the fix (see [../haghpanah_2013/README.md](../haghpanah_2013/README.md)).

Effect: CO2 purity rises by 1.18 pp, recovery falls by 3.34 pp and productivity by 5.3 %. Purity and recovery move closer to Table 4 (error 2.32 → 1.14 pp and 2.64 → 0.70 pp). Productivity moves from 1.6 % above to 3.8 % below. The bounds are reset to the new measured errors, rounded up (bold: changed bound).

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| FourStepPSA | CO2 productivity | 0.828 | 0.8412 | 0.7966 | 0.0159 → 0.0379 | **0.027 → 0.048** |
| FourStepPSA | CO2 purity | 98.50 | 96.18 | 97.36 | 2.32 → 1.14 | **2.7 → 1.5** |
| FourStepPSA | CO2 recovery | 89.00 | 91.64 | 88.30 | 2.64 → 0.70 | **3.4 → 0.88** |

### Gas heat capacity as in the paper (2026-11)

Table 2 gives a constant 30.7 J/(mol K) for the gas and the adsorbed phase. The deck now uses the constant gas heat capacity mode with 30.7 J/(mol K) for CO₂ and N₂ (before: the default ideal-gas C_p0 at the local temperature). CO₂ purity error 2.406 → 2.391 pp (bound 2.7), productivity error 2.13 → 2.12 %. No bound changed. All papers' settings: [../README.md](../README.md#gas-heat-capacity-per-paper).

### Grid and advection scheme (2026-11-04)

The deck ran first-order upwind advection on 30 cells. A grid study (10-160
cells, Richardson extrapolation; [Numerics](../../../../docs/numerics.md#advection-schemes))
put its CO2 recovery 0.9 pp below the grid limit there; 0.1 pp needs about
360 upwind or 94 WENO cells. The deck now runs WENO, the engine's default then (`weno_scaled`
since 0.28), on
100 cells (CSS after 155 cycles).

Before: upwind, 30 cells; after: WENO, 100 cells, both at CSS (bold: changed
bound). Recovery rose by 0.86 pp and productivity by 1.3 %, both further above
the paper's model values, past their bounds (recovery 2.1 → 3.4 pp,
productivity 0.018 → 0.027): part of the earlier agreement was the upwind
scheme's numerical dispersion.

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| FourStepPSA | CO2 purity | 98.50 | 96.21 | 96.08 | 2.29 → 2.42 | 2.7 |
| FourStepPSA | CO2 recovery | 89.00 | 90.97 | 91.83 | 1.97 → 2.83 | **2.1 → 3.4** |
| FourStepPSA | CO2 productivity | 0.828 | 0.8358 | 0.8465 | 0.009377 → 0.02229 | **0.018 → 0.027** |

### Gas holdup in the bed voids only (2026-11-07)

The 2024 model builds on Ward & Pini (2022), whose balances (Adsorption 2022,
Eqs. A1, A2, A4) hold the gas in the bed voids only (ρ_b/ε); the nomenclature
has no particle or total voidage. The deck held gas in the total voidage
ε_t = ε_b + (1 − ε_b) ε_p = 0.688
([model conventions](../../../../docs/model-conventions.md#total-voidage)). It
now sets `particle_void_fraction` to 0 (ε_t = ε_b = 0.52); the LDF coefficient
is a constant 1 s⁻¹, so the rate is unchanged. Every metric moves by at most
0.07 pp (productivity by 0.25 %); no bound changed.

| Case | Quantity | Reference | Before | After | Error before → after | Bound before → after |
|---|---|---|---|---|---|---|
| FourStepPSA | CO2 purity | 98.50 | 96.11 | 96.16 | 2.391 → 2.337 | 2.7 |
| FourStepPSA | CO2 recovery | 89.00 | 91.76 | 91.83 | 2.759 → 2.827 | 3.4 |
| FourStepPSA | CO2 productivity | 0.8280 | 0.8455 | 0.8434 | 0.021 → 0.019 | 0.027 |
