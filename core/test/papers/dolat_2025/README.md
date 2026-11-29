# Dolat et al. (2025): cyclic CO₂ capture and methanation on a NiRu–Ca/Al dual-function material

> **Draft.** No deck or test exists yet. Steps 1, 2 and 4 of the
> [validation protocol](../README.md#validation-protocol) are done. Step 3 is
> done as far as it can be without a deck, and it found model-form gaps that
> the engine cannot represent today (below). Steps 5–7 are **open**.

## Citation

> M. Dolat, A.D. Wright, S. Bahrami Gharamaleki, L.-P. Merkouri, M.S. Duyar,
> M. Short, *Kinetic modelling of the CO₂ capture and utilisation on NiRu-Ca/Al
> dual function material via parameter estimation*, Computers & Chemical
> Engineering (2025).
> DOI: [10.1016/j.compchemeng.2025.109537](https://doi.org/10.1016/j.compchemeng.2025.109537) (Crossref-checked).
> Preprint: arXiv:2510.12439, DOI [10.48550/arXiv.2510.12439](https://doi.org/10.48550/arXiv.2510.12439) (CC BY-NC-ND 4.0).
> Code and data: Zenodo DOI [10.5281/zenodo.15678772](https://doi.org/10.5281/zenodo.15678772) (CC BY 4.0).

## System

A dual-function material (DFM) holds a sorbent and a catalyst on one support:
15 wt% Ni, 1 wt% Ru and 10 wt% Ca(O) on 1 mm alumina spheres. One cycle in a
fixed bed has three steps:

1. **Adsorption:** 12.2 vol% CO₂ in N₂. CaO is carbonated.
2. **Purge:** N₂. Weakly bound carbonate decomposes.
3. **Hydrogenation:** 10 vol% H₂ in N₂. H₂ spillover decomposes the stored carbonate, and the CO₂ that it releases is methanated on Ni/Ru (Sabatier).

The cycle is isothermal at 220, 300 or 380 °C and 1 atm.

## Validation status

| Step | Status | Where |
|---|---|---|
| 1. Source | **done** for the preprint (full text read) and the Zenodo code and data. The journal version of record was not read; the preprint is used. | [Source](#1-source) |
| 2. Provenance audit | **done** for the paper's values. Deck paths are open (no deck yet). | [Provenance](#2-provenance-audit) |
| 3. Model-form audit | **done, with blocking gaps:** the paper's rates act on the adsorbed phase. The engine has no reaction of the adsorbed phase. | [Model form](#3-model-form-audit) |
| 4. Data | **done**: measured data from the authors' repository, transcribed to `core/data/dolat_2025/` | [Data](#4-data) |
| 5. Metrics | **open** | [Metrics](#5-metrics-open) |
| 6. Attribution | **open** | |
| 7. Report | **open** (no test, no `papers.json` entry, no validation page yet) | |

## 1. Source

- **Text.** The full text of the arXiv preprint (v1, 14 Oct 2025, 32 pages, 3 tables, 10 figures) was read. It was kept locally and not committed. The journal version of record is behind a paywall and was not read. Its values could differ from the preprint.
- **Code and data.** The Zenodo record (`MeshkatD/DFM_Kinetics_PE` v1.0, commit `116ba74`) contains two scripts and the measured outlet data:
  - `Adsorption_PE.py` fits the adsorption stage.
  - `Purge_Hydrogenation_PE.py` fits purge and hydrogenation together.
  - The scripts are the paper's model as it was run. Where they differ from the printed text, both values are recorded below.
- **SI.** The preprint has no supplementary information.

## 2. Provenance audit

There is no deck yet, so the registry-path column is open. The values are what
a deck will use. Bold marks a disagreement between the paper's text and its own
code, which must be decided before the deck is built.

### Bed and operation

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 2.0 g DFM | open | Table 1 (W_DFM); Sect. 2.3 | |
| 1.0 cm bed length | open (`layer[1].length`) | Table 1 (L) | The tube is 20 cm long; the bed is held to 1 cm "to approximate differential reactor conditions" (Sect. 2.3). |
| 2.216 cm inside diameter | open (`bed.diameter`) | Table 1 (D_i); Sect. 2.2 (22.16 mm ID) | |
| 0.35 bed voidage | open (`layer[1].bed_void_fraction`) | Table 1 (ε) | Eq. 3 puts the gas in the bed voids only (ε ∂C/∂t), so the deck needs zero particle porosity to match. |
| 518.6 kg/m³ bulk density | open (derived) | Table 1 | derived: ρ_b = 2.0 g / (π/4 · 2.216² cm² · 1.0 cm) = 2.0 / 3.8568 = 0.5186 g/cm³. The scripts use π ≈ 3.14, giving 0.5188 g/cm³. With ε = 0.35, the solid density is 518.6 / 0.65 = 797.8 kg/m³. |
| 1 mm particle diameter | open (`layer[1].particle_diameter`) | Sect. 2.1 | Unused by the paper's model: there is no pressure drop and no film or intraparticle resistance. |
| 0.16 cm²/s axial dispersion | open | Table 1 (D) | The same constant for every component and temperature. |
| 202 mL/min at 293 K, 1 atm | open (step stream flows) | Table 1 (F_total, T_amb) | derived superficial velocity: 3.367 cm³/s / 3.857 cm² = 0.873 cm/s at 293 K, times T/293: 1.946 cm/s (653 K), 1.707 (573 K), 1.469 (493 K). The scripts use 1.95, 1.71 and 1.47 cm/s. |
| 1 atm in every step | open | Table 1 (P) | No pressure drop (Sect. 3.1.1). |
| 653, 573, 493 K, isothermal | open | Table 1 note 2; Sect. 2.3 | No energy balance in the paper. |
| Adsorption: 12.2 % CO₂ / N₂, 1200 s | open | Table 1; Sect. 2.3; Sect. 4.1 | Table 1 says "> 1200 s". Sect. 2.3 says that the step was extended to saturation. The scripts and Sect. 4.1 use 1200 s. |
| Purge: N₂, 900 s | open | Table 1; Sect. 2.3; Sect. 4.1 | Table 1 says "> 900 s". |
| Hydrogenation: 10 % H₂ / N₂, 1800 s | open | Table 1; Sect. 4.1; scripts | **Sect. 2.3 and Fig. 3 say 20 min. Table 1 ("> 1800 s"), Sect. 4.1 and the scripts say 1800 s. The repository README says 30 min.** The data run to about 1920 s. |
| Danckwerts inlet, zero-gradient outlet | open | Eqs. 5, 6 | |
| Initial state of each step = final state of the step before | open | Sect. 3.1.1 | **The scripts do not chain the stages.** The purge starts from θ_CO₂ = 1, θ_H₂O = 0 and C_CO₂ = 12.2 %. The hydrogenation starts from θ_H₂O = 0 and the purge-end θ_CO₂, constrained to a window per temperature. A cyclic deck would chain them, which differs from the fit. |

### Kinetics

Units as printed: C in mmol/cm³, P in atm, rates in mmol g⁻¹ s⁻¹, E in J/mmol
(= kJ/mol).

| Value | Deck parameter | Source | Note |
|---|---|---|---|
| k1 = 60 cm³ s⁻¹ g⁻¹ | open | Table 2 | Adsorption, Eq. 7. Script default 60. |
| k2 = 20 cm³ s⁻¹ g⁻¹ | open | Table 2 | **`Purge_Hydrogenation_PE.py` uses k2 = 12.** |
| k3 = 1.0 cm³ s⁻¹ g⁻¹ | open | Table 2 | **`Purge_Hydrogenation_PE.py` uses k3 = 20. The adsorption fit bounds k3 to 19–20. Sect. 3.1.2 expects k3 "considerably lower than k1".** |
| k4 = 0.012 mmol g⁻¹ s⁻¹, E4 = 34 J/mmol, α = 0.5 | open | Table 2; Eq. 10 | **The forms differ.** Eq. 10 is k4·exp(−E4/RT)·exp(1 − αθ)·θ. The script uses k4·exp(−(E4/RT)(1 − αθ))·θ, a Temkin activation energy that falls with coverage, with a comment that it changed the printed form. Table 2 is the fit of the script's form. |
| k5 = 43.96 × 10³ mmol g⁻¹ s⁻¹ atm⁻⁵ⁿ, E5 = 65 J/mmol | open | Table 2; Eq. 11 | **Sect. 4.3 gives k5 = 58.5 × 10³ for the same fit.** |
| n = 0.14 | open | Table 2 (note 1: fixed from Lunde & Kester) | |
| K_eq(T) | open | **not printed** (Eq. 11 names it only) | The scripts use Lunde & Kester: K_eq = exp(0.5032·(56000/T² + 34633/T − 16.4 ln T + 0.00557 T) + 33.165), in atm⁻². |
| Regularisation of Eq. 11 near equilibrium | open | Sect. 3.2.2 (no numbers printed) | Script: for \|Δ\| ≤ 10⁻⁶ atm⁵, \|Δ\|ⁿ becomes (268851.797 − 1.2430782 × 10¹¹ \|Δ\|)\|Δ\|, keeping the sign. |
| k6 = 38 cm³ s⁻¹ g⁻¹, E6 = 14 J/mmol | open | Table 2; Eq. 12 | H₂-assisted carbonate decomposition, k6·exp(−E6/RT)·θ_CO₂·C_H₂. |
| k7 = 144 cm³ s⁻¹ g⁻¹, E7 = 10 J/mmol, k8 = 0.003 | open | Table 2; Eq. 13 | **Table 2 gives k8 in cm³ s⁻¹ g⁻¹, but k8·θ_H₂O is a rate, so mmol g⁻¹ s⁻¹ is meant.** |
| Ω_CO₂ = 0.665, 0.550, 0.448 mmol/g at 220, 300, 380 °C | open | Table 3 | Measured capacity. The paper uses Ω in place of the Langmuir form of Eq. 9 above 6–8 vol% CO₂ (Sect. 3.1.2). The scripts use the same Ω for the H₂O sites. |
| θ_CO₂ at the start of hydrogenation: 0.85, 0.79, 0.68 | reference value (not an input) | Table 3 | Model output of the paper's purge stage, so a code-to-code reference for the purge. |
| Analyser filter: τ_rise = 182.9 s, ζ_rise = 0.76 | test post-processing | Fig. 4a; scripts | |
| Analyser filter: τ_fall = 229.4 s, ζ_fall = 0.80 | test post-processing | Fig. 4b | **The scripts use τ_fall = 222.4 s, ζ_fall = 0.78.** |

### Assumptions (not stated in the paper)

- **Gas properties.** Unused by the paper: there is no momentum or energy balance. The deck keeps the engine defaults.
- **Carrier and initial gas.** N₂ (Sect. 2.3). The bed starts clean and reduced: θ = 0 after the reduction and the N₂ flush (Sect. 2.3).

## 3. Model-form audit

| Item | Paper | Engine today | Status |
|---|---|---|---|
| Gas balance | axially dispersed plug flow, constant u, gas in the bed voids only (Eq. 3) | yes: constant-velocity momentum, constant dispersion, zero particle porosity | can match |
| Pressure drop, energy | none, isothermal | isothermal option | can match |
| Uptake (adsorption step) | k1·C_CO₂(1 − θ_CO₂ − θ_H₂O) + k2·C_CO₂·θ_H₂O (Eq. 7): kinetic, irreversible, no equilibrium term | rate models drive the loading toward an isotherm (LDF-type) | **gap**: the rate is a function of C and the coverage, with no isotherm. An LDF with a Langmuir isotherm is a different form. |
| Desorption (purge step) | Temkin-type rate of the coverage only (Eq. 10; the script's form differs, above) | rate toward the isotherm | **gap**: the same as uptake. |
| Stage-dependent rates | Eq. 7 in adsorption, Eq. 10 in purge, Eqs. 11–13 in hydrogenation, each fitted separately. The adsorption rate has no desorption term, and the purge rate has no adsorption term. | one rate model for every step | **gap**: a step-independent model needs the merged expressions to be small outside their stage, or the engine needs a step indicator. |
| H₂-assisted carbonate decomposition | k6·exp(−E6/RT)·θ_CO₂·C_H₂ (Eq. 12): consumes ADSORBED CO₂ and releases gas CO₂ in the presence of gas H₂ | reaction rates see only gas variables (T, P, c, p_/c_/y_<C>), and reactions change only gas components | **gap, blocking**: this is the paper's main finding (decomposition limits the rate, Sect. 4.3). LDF desorption cannot depend on H₂. |
| H₂O on the CaO sites | coverage balance with CO₂/H₂O exchange (Eqs. 8, 13) | two adsorbed components on one isotherm | **gap**: the same kind as uptake. |
| Sabatier rate | Lunde–Kester approach to equilibrium, gas phase (Eq. 11) | `expression` rate (supports `abs` and `sign`; the regularisation is a conditional expression) | can match |
| CO | measured in traces, not modelled (Sect. 2.3) | | can match (left out) |
| Analyser lag | second-order filter on the outlet (Eq. 16) | none in the engine | can match in the test, applied to the simulated outlet; this is not an engine change |
| Grid | 5 nodes, backward Euler, upwind (Eq. 14; Table 1) | finite volume, adaptive BDF | note: the paper's 5-node grid adds numerical dispersion, which matters for a code-to-code comparison |

**What the engine would need** (to be decided before steps 5–7):

1. Reactions that consume or produce the **loading** of a component on the
   solid that carries the reaction (an adsorbed species in the stoichiometry),
   with the reaction source entering the solid balance.
2. The loading `q_<C>` (and the coverage q/Ω) as variables of the
   `expression` rate.

With these, Eqs. 7, 8, 10, 12 and 13 are reactions between gas and adsorbed
species, the solid needs no isotherm, and Eq. 11 is a gas reaction. The stage
dependence (row "Stage-dependent rates") stays an open question: a step
indicator variable, or a deviation recorded in the provenance table.

## 4. Data

Measured outlet mole fractions from the authors' Zenodo repository (CC BY 4.0).
They are transcribed without changing any point. The per-file provenance is in
[`core/data/dolat_2025/README.md`](../../../data/dolat_2025/README.md).

- **Adsorption, 380 °C:** CO₂, delagged by the authors (193 points, 0–1094 s).
- **Hydrogenation, 220 / 300 / 380 °C:** CH₄, CO₂ and H₂O, raw analyser signal (283–340 points each, 0–1692 to 0–1932 s, t = 0 at the H₂ switch).
- **Not available:** purge data, adsorption at 220 and 300 °C, and the CO trace.

The paper prints no tabulated values of the outlet curves. Its printed scalars
are:
- the measured capacities Ω and the start-of-hydrogenation coverages θ (Table 3);
- the CO amounts (Sect. 2.3): 21.3 and 10.5 μmol/g in adsorption at 380 and 300 °C, and 15.0 and 1.5 μmol/g in hydrogenation.

The CH₄ yields of Fig. 10 are a bar chart without printed numbers. The test
can integrate them from the CH₄ data (Eq. 2) instead of reading the chart.

## 5. Metrics (open)

Planned, for each temperature: CH₄, H₂O and CO₂ outlet NRMSE in the
hydrogenation step against the measured data, after the paper's analyser
filter; the CH₄ yield (Eq. 2) against the yield integrated from the data;
the start-of-hydrogenation coverage against Table 3 (code-to-code); the 380 °C
adsorption CO₂ breakthrough against the delagged data.
