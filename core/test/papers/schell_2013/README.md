# Schell et al. (2013): H₂ PSA from CO₂/H₂ on activated carbon

A measured two-column pressure swing adsorption (PSA) cycle: an equimolar CO₂/H₂
feed on AP3-60 activated carbon at 10, 20 and 30 bar, 25 °C, regenerated at 1 bar.
The paper gives the purity and recovery, the temperatures inside the column and
the equalisation pressures, and it compares each with its own model.

> J. Schell, N. Casas, D. Marx, M. Mazzotti, *Precombustion CO2 Capture by
> Pressure Swing Adsorption (PSA): Comparison of Laboratory PSA Experiments and
> Simulations*, Ind. Eng. Chem. Res. 52 (2013) 8311–8322.
> DOI: [10.1021/ie3026532](https://doi.org/10.1021/ie3026532). Free to read in the
> [ETH Research Collection](https://doi.org/10.3929/ethz-b-000069065)
> ("In Copyright – Non-Commercial Use Permitted"). The supporting information (SI)
> is on figshare (CC BY-NC 4.0).

The paper and the SI were read in full. They are not in this repository. The
digitised curves are in `core/data/schell_2013/` (refer to its README).

## Reproduced cases

| Test | Conditions | Compared with |
|---|---|---|
| `Schell2013Test.Fig6a_30bar` | 30 bar, t_ads 35 s | five thermocouples (Fig. 6a), equalisation pressure (Fig. 7) |
| `Schell2013Test.Fig6b_20bar` | 20 bar, t_ads 40 s | Fig. 6b, Fig. 7. Writes the example deck `Schell2013_20bar_40s` |
| `Schell2013Test.Fig6c_10bar` | 10 bar, t_ads 40 s | Fig. 6c, Fig. 7 |
| `Schell2013Performance.Table2/20bar_{20,40,60,100}s` | 20 bar, t_ads 20 to 100 s | Table 2 (experiment), Fig. 9 (the paper's model) |

The paper measured no purity or recovery at 10 and 30 bar. The example deck is a
deck file format version 3 file: version 1 cannot hold the constant gas conductivity.

## Results

Purity and recovery at 20 bar [%]. The printed uncertainty of the experiment is in
brackets.

| t_ads | Quantity | Engine | Paper's model | Experiment |
|---|---|---|---|---|
| 20 s | H₂ purity / recovery | 92.2 / 56.3 | 92.3 / 53.9 | 95.2 (1.5) / 62.0 (5.8) |
| | CO₂ purity / recovery | 68.6 / 95.3 | 67.3 / 95.2 | 71.9 (4.3) / 96.9 (5.8) |
| 40 s | H₂ | 92.2 / 76.9 | 92.0 / 77.2 | 93.4 (1.5) / 74.4 (5.7) |
| | CO₂ | 80.2 / 93.5 | 80.4 / 93.3 | 78.7 (4.7) / 94.8 (5.7) |
| 60 s | H₂ | 90.1 / 86.9 | 88.7 / 86.6 | 88.5 (1.5) / 93.0 (5.5) |
| | CO₂ | 87.4 / 90.4 | 86.9 / 89.0 | 92.6 (5.7) / 88.0 (5.4) |
| 100 s | H₂ | 75.0 / 91.8 | 75.2 / 91.2 | 71.8 (1.5) / 93.8 (3.5); repeat 72.5 / 95.4 |
| | CO₂ | 89.4 / 69.4 | 88.9 / 70.0 | 91.1 (5.1) / 63.1 (3.5); repeat 93.4 / 63.9 |

The paper calculates the CO₂ values from the H₂ values by difference ("Determination
of Process Performance"). Thus each run has two independent numbers, not four.

| | 10 bar | 20 bar | 30 bar |
|---|---|---|---|
| Pressure after the equalisation: engine [bar] | 4.96 | 8.60 | 12.13 |
| Paper's model (Fig. 7) | 5.00 | 8.69 | 12.21 |
| Experiment (Fig. 7) | 5.51 | 9.50 | 13.61 |
| Bed temperature, pooled RMSE [K] | 2.3 | 3.4 | 4.0 |
| Largest RMSE at one thermocouple [K] | 3.9 (60 cm) | 4.6 (110 cm) | 6.0 (110 cm) |

What this shows:

- **Code to code, the engine gives the paper's model.** The largest differences are
  2.4 points (H₂ recovery at 20 s) and 1.4 points (H₂ purity and CO₂ recovery at
  60 s). All the others are 1.3 points or less.
- **Against the experiment, the two models have the same errors.** The measured H₂
  purity falls from 95 % to 72 % between 20 and 100 s; the models give 92 % to 75 %.
  Three of the four H₂ purities are outside the printed ±1.5 points (at 60 s by
  0.1 point), and one H₂ recovery (60 s) is outside its ±5.5 points. The paper says
  that the mass spectrometer reads 1–2 % too much H₂ near 95 % purity, which is in
  the direction of the difference at 20 s.
- **The measured equalisation pressure is 0.5 to 1.5 bar higher** than in the two
  models, and the difference increases with the pressure. No factor in the
  attribution table below closes it.
- **The temperatures** have the correct levels, front times and order. The
  experiment is colder at 10 cm during the regeneration (below 0 °C at 20 and
  30 bar; those points are not in the data) and warmer at the top of the column.

**What is a prediction and what is not.** The authors selected four inputs with these
same PSA experiments: ΔH_CO₂ (21 kJ/mol), Leva's original constants in place of
their breakthrough fit, the blowdown rate ξ, and the 10 bar feed flow. The deck uses
their values. The temperature comparison is thus not an independent prediction. The
isotherms, the mass-transfer coefficients and h_w come from separate experiments.
Nothing was fitted here.

## Cycle and how it is modelled

One bed is simulated. The steps are in the order of Fig. 6, so the cycle time is
the time axis of the figure.

| Step | Time (10 / 20 / 30 bar) [s] | Bottom | Top |
|---|---|---|---|
| Idle 2 | 0 / 26 / 27 | closed | closed |
| Pressurisation | 30 / 24 / 28 | feed, linear in time to p_high | closed |
| Adsorption | 40 / 20–100 / 35 | feed, 20 cm³/s at the column conditions | H₂ product at p_high |
| Peq down | 3 | valve to the other bed | closed |
| Blowdown | 30 / 50 / 55 | p = p_low + (p_peq − p_low) exp(−0.28 t) | closed |
| Purge | 15 | open at p_low | feed gas, 50 cm³/s at 1 bar |
| Idle 1 | t_ads − 15 | closed | closed |
| Peq up | 3 | valve from the other bed | closed |

- The idle times follow from the two-column schedule: Idle 2 = t_blow − t_press and
  Idle 1 = t_ads − t_purge. At 10 bar, Idle 2 has no length and the deck omits it.
- The equalisation is a connected pair of valve streams. The bed that fills gets the
  gas that the other bed gave in the cycle before. At cyclic steady state, the gas is
  conserved.
- H₂ recovery: the H₂ in the adsorption product divided by the H₂ in all the feed.
  The feed includes the pressurisation and the purge, because the purge gas is feed
  gas ("Determination of Process Performance"). The CO₂ product is the blowdown and
  purge outlet.

## Provenance

`[C]` is a component, `[1]` is the only layer or adsorbent.

| Value | Deck parameter (registry path) | Source | Note |
|---|---|---|---|
| 1.2 m | `layer[1].length` | Table 1 | |
| 0.025 m | `bed.diameter` | Table 1, R_i = 0.0125 m | |
| 0.0075 m | `wall.thickness` | Table 1, R_o = 0.02 m | derived: R_o − R_i. The lumped wall of the paper, not the steel thickness |
| 8000 kg/m³, 500 J/(kg K) | `wall.density`, `wall.heat_capacity` | Table 1, C_w = 4×10⁶ J/(m³ K) | derived: only the product has an effect |
| 0 | `wall.thermal_conductivity` | SI, wall energy balance | the paper's wall has no axial conduction |
| 0.4353 | `layer[1].bed_void_fraction` | Table 1, ρ_b 480, ρ_p 850 kg/m³ | derived: 1 − 480/850 |
| 0.5674 | `adsorbent[1].particle_void_fraction` | Table 1, ρ_p 850, ρ_M 1965 kg/m³ | derived: 1 − 850/1965 |
| 850 kg/m³ | `adsorbent[1].solid_density` | Table 1 | particle density |
| 3 mm | `layer[1].particle_diameter` | Table 1 | |
| 1000 J/(kg K) | `adsorbent[1].heat_capacity` | Table 1 | |
| 42.5, 29.0 J/(mol K) | `fluid.gas_heat_capacity[C]` (`constant`) | Table 3 | CO₂, H₂ |
| gas phase | `fluid.adsorbed_heat_capacity_mode` | SI | adsorbed-phase C_p = gas C_p |
| 1.46×10⁻⁵ Pa s | `fluid.viscosity` (`constant`) | Table 3 | |
| 0.04 W/(m K) | `fluid.thermal_conductivity` (`constant`) | Table 3 | the option was added for this paper |
| 0.813, 0.9, 6 | `layer[1].leva_eta1`, `leva_eta2`, `leva_exp_coeff` | Table 3; SI (Leva equation) | |
| 5 W/(m² K) | `layer[1].external_htc` | Table 3 | on the outer area, as in the SI |
| 0.15, 1.0 s⁻¹ | `adsorbent[1].kinetics[C].k` | Table 3 | CO₂, H₂; constant LDF |
| 21 000, 9800 J/mol | `adsorbent[1].heat_of_adsorption[C]` | SI Table 3 | CO₂, H₂. **CO₂ value selected by the authors for these PSA experiments** (26 000 in their breakthrough study) |
| n∞, k, s | `adsorbent[1].isotherm[C].*` | SI Table 3 | exact values in `schell_2013.cpp`. The paper's exponent is 0.072 atan(0.106 (T − 329)) + 0.83; the engine's amplitude is for (2/π) atan, thus c_amp = 0.072 π/2 |
| 0 | `layer[1].dispersion_coefficient`, `heat_dispersion_coefficient` | SI | the paper sets the two to zero |
| 25 °C | `bed.ambient_temperature`, feeds, initial state | "Experimental Procedure"; SI | |
| 0.5 / 0.5 | feed compositions | "Experimental Procedure" | |
| p_high, p_low = 1 bar | step pressures | Table 2 | |
| step times | `step[*].time` | Table 2 | |
| 20 cm³/s | `step[Adsorption].bottom[Feed].volumetric_flow` | "Experimental Procedure" | at the column pressure and temperature |
| 17 cm³/s at 10 bar | the same | "Temperature Profiles" | **fitted by the authors**: the experiment was set to 20 cm³/s; they reduced the value in the simulation to match the measured temperatures, and suspect the mass flow controllers |
| 50 cm³/s | `step[Purge].top[Purge feed].volumetric_flow` | "Experimental Procedure" | at 1 bar |
| 0.28 s⁻¹ | `step[Blowdown].bottom.pressure_double_exponential_rate_1`, `_2` | "Experimental Results" | the paper fitted it to the measured pressure; two equal terms give one exponential |
| **0.1 mol/(s bar)** | `step[Peq *].bottom[*].valve.cv` | not stated | **assumption**: large enough that the beds equalise in 3 s. The paper has no valve: refer to the model-form audit |
| 1 bar feed gas | `initial.*` | not stated | **assumption**: no effect at cyclic steady state |
| 60 cells | `layer[1].cells` | – | numerical; refer to the attribution table |

## Model-form audit

| Item | Paper (SI) | Deck | Same? |
|---|---|---|---|
| Isotherm | Sips with Arrhenius n∞, k and an arctangent exponent; competitive sum | `arrhenius_sips` | yes |
| Rate | LDF, constant k_i | `ldf`, `constant` | yes |
| Gas | ideal | ideal | yes |
| Pressure drop | Ergun | `ergun` | yes |
| Dispersion, axial conduction | none | 0 | yes |
| Energy balance | gas and solid at one temperature, isosteric form, ∂p/∂t term | LTE, `isosteric` | yes |
| Wall | lumped, no axial conduction, h_L inside, h_w outside | the same | yes |
| **h_L in the idle steps** | constant 20 W/(m² K) in steps without flow | Leva at the local velocity, thus near 0 | **no** |
| **Velocity in h_L** | the inlet or outlet velocity: changes in time, not along the bed | the local velocity | **no** |
| **Equalisation** | one column; the common pressure p_peq is iterated until the gas is conserved | valves between the beds; the end pressures agree to 0.1 bar | **no** |
| Piping and analyser | separate model (Table 4) for the concentration curves of Fig. 8 | not modelled, Fig. 8 not compared | not used |

No value in the deck was tuned to hide these three differences. The run with
h_L = 20 W/(m² K) in all the steps (below) shows the size of the first two.

## Attribution runs

One change at a time from the 20 bar, 40 s case (30 cells). To repeat one, set
`SCHELL_OPT`, for example `SCHELL_OPT="cells=30 k_gas=0"` (the bounds then do not
apply). T is the pooled RMSE of the five thermocouples. The table was made with `weno`,
the engine's default before 0.28.

| Change | H₂ purity [%] | H₂ recovery [%] | p after equalisation [bar] | T [K] |
|---|---|---|---|---|
| **Base (30 cells)** | 92.21 | 76.94 | 8.60 | 3.27 |
| 60 cells (the test) | 92.22 | 76.94 | 8.60 | 3.39 |
| 120 cells | 92.22 | 76.93 | 8.60 | 3.49 |
| Gas conductivity from the engine's mixture rule (about 0.1 W/(m K)) | 92.06 | 74.39 | 8.82 | 4.37 |
| h_L = 20 W/(m² K) in all the steps | 92.08 | 78.32 | 8.63 | 6.38 |
| h_w 2.5 (from 5) | 92.13 | 77.20 | 8.62 | 3.45 |
| h_w 10 | 92.24 | 76.82 | 8.59 | 4.04 |
| ΔH_CO₂ 26 kJ/mol (from 21) | 91.79 | 78.98 | 8.47 | 4.11 |
| k_CO₂ 0.30 s⁻¹ (from 0.15) | 93.38 | 77.79 | 8.67 | 3.33 |
| Feed flow + 5 % | 92.15 | 78.35 | 8.57 | 3.11 |
| Feed flow − 5 % | 92.25 | 75.45 | 8.64 | 3.48 |
| Dispersion 10⁻⁵ m²/s (from 0) | 92.20 | 76.94 | 8.60 | 3.27 |
| Equalisation valve 0.03 (from 0.1) | 92.76 | 76.01 | 8.61 | 3.09 |
| Equalisation valve 0.3 | 92.02 | 77.15 | 8.61 | 3.32 |
| Blowdown rate 0.14 s⁻¹ (from 0.28) | 92.24 | 76.91 | 8.60 | 3.49 |
| Blowdown rate 0.56 s⁻¹ | 92.16 | 76.97 | 8.60 | 3.54 |

At 10 bar, the set-point flow (20 cm³/s) in place of 17 cm³/s moves the H₂
recovery from 65.5 to 70.1 % and the temperature RMSE from 2.27 to 2.12 K. At 20 bar
and 100 s, + 5 % feed moves the H₂ purity from 74.9 to 73.7 %.

Reading of the table:

- **The gas conductivity is the largest closure effect.** With it from the mixture
  rule, the H₂ recovery is 2.8 points below the paper's model; with the printed
  value, 0.3 points.
- **The steep fall of the measured H₂ purity** with t_ads is not explained by one
  factor here. A feed flow 5 % higher gives one third of the difference at 100 s, and
  it makes the short runs no better. The paper's model has the same difference.
- **The experimental recoveries** depend strongly on the feed amount (1.5 points for
  5 % of flow), which agrees with the printed uncertainty.

## Bounds

Each tolerance is the measured error of the 60-cell run, rounded up (a regression
bound, not a target). The pressures of Fig. 7 at 10 bar were read by eye.

## Open items

- h_L in the idle steps and the bed-end velocity in h_L (model-form audit).
- The concentration curves of Fig. 8 need the paper's piping and analyser model.
- The measured equalisation pressure is higher than in the engine and in the paper's
  model.

Because of the open items, the case has no `showcase` record in `papers.json`.
