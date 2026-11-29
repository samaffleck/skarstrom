# Experimental data: Dolat et al. (2025)

Outlet gas compositions of a cyclic CO₂ capture and methanation experiment on a
dual-function material (15 wt% Ni, 1 wt% Ru, 10 wt% Ca(O) on 1 mm alumina
spheres, "NiRu–Ca/Al"), from

> M. Dolat, A.D. Wright, S. Bahrami Gharamaleki, L.-P. Merkouri, M.S. Duyar,
> M. Short, *Kinetic modelling of the CO₂ capture and utilisation on NiRu-Ca/Al
> dual function material via parameter estimation*, Computers & Chemical
> Engineering (2025), doi:[10.1016/j.compchemeng.2025.109537](https://doi.org/10.1016/j.compchemeng.2025.109537).
> Preprint: arXiv:2510.12439, doi:[10.48550/arXiv.2510.12439](https://doi.org/10.48550/arXiv.2510.12439).

**These are measured data supplied by the authors, not digitised figure
points.** Protocol step 4 (`core/test/papers/README.md`) prefers them over
digitised curves.

## Source and licence

| Item | Record |
|---|---|
| Repository | Zenodo record 15678772, *MeshkatD/DFM_Kinetics_PE: Initial Release of DFM PE Framework*, doi:[10.5281/zenodo.15678772](https://doi.org/10.5281/zenodo.15678772) (mirror: GitHub `MeshkatD/DFM_Kinetics_PE`, commit `116ba74`) |
| Archive | `MeshkatD/DFM_Kinetics_PE-v1.0.zip`, SHA-256 `7a53b0dccbc79761dfccc75d71439aa801fb65016eac8c2d36f1fcf161a08085` |
| Licence | Creative Commons Attribution 4.0 International (CC BY 4.0), as the Zenodo record metadata and the repository README state |
| Attribution | Data © M. Dolat, A.D. Wright, S. Bahrami Gharamaleki, L.-P. Merkouri, M.S. Duyar, M. Short (University of Surrey), CC BY 4.0. Changed from the original: converted from `.xlsx` to CSV, blank rows removed, percent converted to mole fraction (see below). |
| Retrieved | 2026-11-29 |

## Experiment

From the paper (Sect. 2.2–2.3, Table 1) and the repository scripts:

| Item | Value |
|---|---|
| Bed | 2.0 g DFM over 1.0 cm of a 22.16 mm ID horizontal stainless-steel tube, voidage 0.35 |
| Total flow | 202 mL/min at 293 K, 1 atm, every step |
| Adsorption | 12.2 vol% CO₂ in N₂, 1200 s (Fig. 3: 20 min; Table 1: "> 1200 s") |
| Purge | N₂, 900 s |
| Hydrogenation | 10 vol% H₂ in N₂, 1800 s in the scripts (Fig. 3: 20 min; Table 1: "> 1800 s") |
| Temperatures | 220, 300 and 380 °C (493, 573, 653 K), isothermal |
| Analyser | FT-IR (CO₂, CH₄, H₂O, CO; not H₂) behind a condenser and a desiccant trap. The paper models the tubing and analyser lag as a second-order response (Eq. 16, Fig. 4). |

## Files

Every file has two comma-separated columns: time in s and the mole fraction
of the component in the header. The transcription:

- reads the first sheet of each workbook, with the header row `Time (s)`, `<C> (%)`;
- drops rows where the time or the value is blank;
- divides the value by 100 (vol% to mole fraction);
- writes the time to 6 significant figures, which removes the floating-point
  noise of the spreadsheet (`1931.9999999999936` becomes `1932`).

No point was moved, added or smoothed. No file has negative values or points
out of time order.

| File | Source (Zenodo `data/`) | Points | Time range [s] | Data range [-] | Note |
|---|---|---|---|---|---|
| `adsorption_380C_mole_fraction_CO2_delagged.csv` | `Adsorption_Data_delagged.xlsx`, sheet `Ads` | 193 | 0–1094 | 0–0.1226 | 380 °C adsorption step, t = 0 at the CO₂ switch. **Processed by the authors:** the file name says "delagged", i.e. the analyser lag was removed before publication. The adsorption script loads the file with u = 1.95 cm/s, Ω = 0.448 mmol/g and T = 653 K, which identifies it as the 380 °C run. |
| `hydrogenation_220C_mole_fraction_CH4.csv` | `CH4-220.xlsx`, sheet `Hyd-220` | 324 | 0–1919 | 0–0.0049 | 11 blank rows dropped |
| `hydrogenation_220C_mole_fraction_CO2.csv` | `CO2-220.xlsx`, sheet `CO2-220` | 283 | 0–1692 | 0–0.0009 | 54 blank rows dropped |
| `hydrogenation_220C_mole_fraction_H2O.csv` | `H2O-220.xlsx`, sheet `H2O-220` | 283 | 0–1692 | 0–0.0091 | 54 blank rows dropped |
| `hydrogenation_300C_mole_fraction_CH4.csv` | `CH4-300.xlsx`, sheet `Hyd-300` | 338 | 0–1919 | 0–0.0079 | 11 blank rows dropped |
| `hydrogenation_300C_mole_fraction_CO2.csv` | `CO2-300.xlsx`, sheet `CO2-300` | 338 | 0–1919 | 0–0.0008 | |
| `hydrogenation_300C_mole_fraction_H2O.csv` | `H2O-300.xlsx`, sheet `H2O-300` | 338 | 0–1919 | 0–0.0091 | |
| `hydrogenation_380C_mole_fraction_CH4.csv` | `CH4-380.xlsx`, sheet `Hyd-380` | 340 | 0–1932 | 0–0.0066 | |
| `hydrogenation_380C_mole_fraction_CO2.csv` | `CO2-380.xlsx`, sheet `Hyd-380` | 340 | 0–1932 | 0–0.0019 | |
| `hydrogenation_380C_mole_fraction_H2O.csv` | `H2O-380.xlsx`, sheet `H2O-380` | 340 | 0–1932 | 0–0.0082 | 1384 blank rows dropped (the sheet has empty rows after the data) |

How to read the hydrogenation files:

- **Time origin.** t = 0 is the switch to H₂. The script `Purge_Hydrogenation_PE.py` simulates the hydrogenation from t = 0 to 1800 s and compares it with these files directly.
- **Raw analyser signal.** These files are not delagged. The paper compares them with the simulated outlet only after the second-order analyser filter (Eq. 16), with τ_rise = 182.9 s, ζ_rise = 0.76 (Fig. 4a and the scripts). The falling-transition constants differ between the paper and the scripts: Fig. 4b gives τ_fall = 229.4 s, ζ_fall = 0.80, while the scripts use 222.4 s and 0.78.
- **CO₂ near the noise floor.** The hydrogenation CO₂ signal stays below 0.2 vol%. The paper says that it is near the FT-IR detection limit (Sect. 4.1), and its fit gives CO₂ a weight of 0.5 (0.2 at 220 °C) against 1.0 for CH₄.

## Not in the repository

- The adsorption step at 220 and 300 °C.
- The purge step at any temperature.
- The full-cycle trace of Fig. 3.
- The CO signal. The paper gives only the integrated CO amounts (Sect. 2.3).
- The blank-test step responses of Fig. 4.
