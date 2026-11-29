# Digitised curves: Ward & Pini (2022)

Curves for the three single-component CO₂ adsorption runs of Ward & Pini,
*Integrated uncertainty quantification and sensitivity analysis of
single-component dynamic column breakthrough experiments*, Adsorption
28:161–183 (2022), doi:[10.1007/s10450-022-00361-z](https://doi.org/10.1007/s10450-022-00361-z)
(CC BY 4.0). The runs are those of the paper's ref. [5] (Pini, Joss, Hejazi
2021): pure CO₂ fed at 50, 100 and 200 cm³/min into a column of activated
carbon that starts under helium. The figure shows the outlet CO₂ mole
fraction, the outlet volumetric flow and one thermocouple at z = L/4 = 0.0715 m.

**These files are the paper's MODEL curves, not the measurements.** The
2026-11-29 check against the paper (below) found that every file traces the
solid lines of Fig. 2, which are "predictions by the fitted 1D DCB model"
(caption of Fig. 2). The measurements are the open circles of the same
panels. They were never digitised. A comparison with these files is
therefore code to code (the engine against the paper's own model), not a
validation against the experiment. The original measurements of ref. [5]
are not available here: the paper's data-availability statement points only
to example MATLAB code for the isotherm analysis.

## Source figure (checked 2026-11-29)

| Item | Record |
|---|---|
| Figure | Fig. 2, p. 167, left column ("Adsorption:"). Its right column holds the desorption runs (100, 150, 250 ccm), which are not digitised. Fig. 3 is the posterior distributions of the isotherm parameters; the label "Fig. 3" in `ward_2022.cpp` is wrong. |
| What was digitised | The solid lines (the paper's fitted model). Checked by overlaying every file on the figure image: each point sits on the solid line of its colour, within about one pixel. The open circles (measurements) differ visibly. Examples: 200 ccm thermocouple peak, circles about 314 K at about 180 s, file 313.3 K at 152 s; 100 ccm peak, circles about 307.8 K, file 306.1 K; 50 ccm outlet, a circle at about (2520 s, 0.58), file 0.18 at 2513 s. These circle values are read off the figure for this check only. They are not reference values. |
| Panel per file | `outlet_CO2_mole_fraction`: top panel, y₁,out [-]. `temperature[K]_z=0.0715[m]`: middle panel, T_tc [K]. `outlet_volumetric_flowrate`: bottom panel, f_out [ccm], converted to m³/s. |
| Colour per flow | black 50 ccm, blue 100 ccm, red 200 ccm (caption). |
| Axis ranges | Time 0–3000 s on all three panels. y₁,out 0–1 (ticks 0, 0.5, 1). T_tc 290–320 K (ticks every 10 K). f_out 0–200 ccm (ticks every 100 ccm). |
| Digitising tool and operator | Not recorded. The files predate the repository history, which starts with the open-source release (2026-10-17). The values sit on a regular grid (for example time steps of 1.953 s, that is 1000/512 s, in the temperature files), so a pixel-based digitiser on an enlarged image is likely. |
| Measured data | None in the paper or its data repository. The raw data of ref. [5] would replace these files (protocol step 4 in `core/test/papers/README.md`). |

One folder per feed flow (`Qin=50`, `Qin=100`, `Qin=200` cm³/min).

## Files

Every file has two comma-separated columns: time in s and the quantity in
the header. *Points* counts data rows. *Time range* and *Data range* are the
minimum and maximum of the points in the file.

| File | Quantity (header) | Points | Time range [s] | Data range | Note |
|---|---|---|---|---|---|
| `Qin=50/outlet_CO2_mole_fraction[-]_Qin=50[ccm].csv` | `Time [s], y_CO2 [-]` | 27 | 0–2994 | 0–0.9961 | |
| `Qin=50/outlet_volumetric_flowrate_Qin=50[ccm].csv` | `Time [s], Outlet volumetric flowrate [m3/s]` | 23 | 0–2998 | 2.163e-08–8.323e-07 | plateau 8.323e-07 m³/s = 49.9 ccm |
| `Qin=50/temperature[K]_z=0.0715[m]_Qin=50[ccm].csv` | `Time [s], Temperature [K]` | 31 | 0–3000 | 291.7–299.4 | peak 299.41 K at 619 s |
| `Qin=100/outlet_CO2_mole_fraction[-]_Qin=100[ccm].csv` | `Time [s], y_CO2 [-]` | 29 | 0–3000 | 0–0.9961 | |
| `Qin=100/outlet_volumetric_flowrate_Qin=100[ccm].csv` | `Time [s], Outlet volumetric flowrate [m3/s]` | 26 | 0–3002 | 3.025e-08–1.686e-06 | plateau 1.686e-06 m³/s = 101.2 ccm |
| `Qin=100/temperature[K]_z=0.0715[m]_Qin=100[ccm].csv` | `Time [s], Temperature [K]` | 37 | 0–2996 | 291.4–306.1 | peak 306.05 K at 320 s |
| `Qin=200/outlet_CO2_mole_fraction[-]_Qin=200[ccm].csv` | `Time [s], y_CO2 [-]` | 28 | 0–2992 | 0–0.9974 | |
| `Qin=200/outlet_volumetric_flowrate_Qin=200[ccm].csv` | `Time [s], Outlet volumetric flowrate [m3/s]` | 30 | 0–2998 | 8.2e-08–3.333e-06 | plateau 3.333e-06 m³/s = 200 ccm |
| `Qin=200/temperature[K]_z=0.0715[m]_Qin=200[ccm].csv` | `Time [s], Temperature [K]` | 42 | 0–3008 | 291.7–313.3 | peak 313.28 K at 152 s |

## Use

- `core/test/papers/ward_2022/ward_2022.cpp`: outlet CO₂ curve NRMSE, front
  time at y_out = 0.5 (Table 9's t_br) and thermocouple RMSE. The outlet-flow
  files are not compared yet.
- Embedded as experimental data in the bundled `Ward2022_Q50ccm`,
  `Ward2022_Q100ccm` and `Ward2022_Q200ccm` decks (`examples/decks/`), all
  three series per folder. The decks call them experimental data; they are
  the paper's model curves.
- The 2026-11 calibration of the decks was fitted to these files
  (`core/test/papers/ward_2022/README.md`, "Calibration").

## Known caveats

- **Model curves, not measurements** (above). The peaks and front times of
  the measurements differ from these files by up to about 2 K and 50 s.
- **Outlet-flow unit.** Fig. 2 gives f_out in ccm. The files hold the same
  values converted to m³/s (× 1.6667 × 10⁻⁸). The header said `[ccm]` until
  2026-11-06 and now says `[m3/s]`; only the label changed. The
  experimental-data loader does not parse units from headers. The `[ccm]` in
  the file names is the feed flow `Qin`.
- **Outlet-flow reference conditions.** The paper does not say at which
  temperature and pressure its ccm are counted, for f_in or f_out. On the
  plateau the model line equals f_in, and the outlet gas is pure CO₂ at
  1 bar (Table 4) and about 293 K (the feed temperature). So f_out is the
  volumetric flow at the outlet, and on the plateau that is the flow at feed
  conditions.
- **Small outlet flow before breakthrough** (1.3–1.8, 1.8–3.4 and
  4.9–6.0 ccm at 50, 100 and 200 ccm). These are not only digitising
  offsets: the model line itself lies slightly above zero there. The front
  pushes out the helium in the bed voids, about 1.6 % of the feed flow by a
  hold-up estimate (ε c / (ε c + ρ_b q*), with q* = 2.62 mol/kg from Table 2
  at 1 bar and 293 K), and the heating bed expands the gas. One pixel of the
  panel is about 0.75 ccm.
- **Flow at t = 0.** The figure shows a short outlet-flow spike at t = 0
  (circles at about 42, 80 and 60 ccm; the model line falls from a high value
  within a few seconds). The files start at about zero and miss it.
- **Front timing.** A digitised point on the steep part of a front carries
  a time uncertainty of a few seconds.
