# Data contracts and reproducibility

The main article event is PSP Encounter 7 on 2021-01-17, 13:00–15:00 UTC. Other encounter branches and auxiliary imaging experiments remain in the repository. Changing a TOML date does not update every hardcoded interval or slit.

## PSP inputs

Place historical CDF products directly under `<psp_data_root>/Encounter N/`. The event overview requires FIELDS MAG RTN v02, SWEAP SPC L3 v02, SPI L3 instrument moments v03, and SPE PAD v03. For the principal interval, use the 2021011712 magnetic-field file and daily plasma/electron files. Keep UTC event selections separate from JSOC TAI filename timestamps.

| Product | Variables read by the main event script |
| --- | --- |
| FIELDS | `epoch_mag_RTN`, `psp_fld_l2_mag_RTN` |
| SPC | `Epoch`, `general_flag`, `vp_moment_RTN`, `np_moment`, `wp_moment`, `carr_latitude`, `carr_longitude`, `sc_pos_HCI`, `sc_vel_HCI` |
| SPI | `Epoch`, `VEL`, `ROTMAT_SC_INST`, `DENS`, `TEMP` |
| SPE | `Epoch`, `PITCHANGLE`, `ENERGY_VALS`, `EFLUX_VS_PA_E` |

The scripts keep their historical interpolation and quality thresholds. Review the selected instrument and reference frame before interpreting normal velocities. MVA normals have a sign ambiguity; published direction conventions and selected intervals matter.

## Intermediate products and manual steps

- `diag_flapping_type.m` reads `<work_root>/Encounter 7/e_LMN.csv` as a 3-row matrix: columns 1–5 are the five L vectors, 6–10 the M vectors, and 11–15 the N vectors. `e_LMN_mean.csv` is a 3 × 3 matrix with L, M, N as columns.
- The corresponding `csvwrite` statements in `analyse_flapping_events.m` and `get_mean_LMN.m` are commented out. Export the intended frames explicitly after reviewing the relevant mean/local settings; running the producers without edits will not create these files.
- `plot_two_step_backmapping.m` reads `<work_root>/Encounter 7/flapping_events/20210117/aia.png` and plots the fixed footpoint (101.4285°, −27.1552°). The complete producer of the two-step footpoint is not supplied as an automatic pipeline.
- `plot_slit_observation.m` expects the January 17 image sequence under `<helioviewer_data_root>/20210117/171images/`, with its retained image count, image dimensions and three slit rectangles. These are historical image-sequence assumptions, not generic AIA FITS ingestion.
- `plot_current_sheet.m` requires PSI/model files under configured paths and PSP orbit data. It reads `<legacy_work_root>/20210117/{longitude,latitude,Br}.csv` and `<psi_data_root>/20210117/{br002,bt002,bp002}.h5` (datasets `/scales1`, `/scales2`, `/scales3`, `/datas`). Inspect its selected filenames and grid dimensions; the distributed FDIPS examples alone do not supply every required model input.
- Python model/imaging inputs use the keys in `config.example.toml`. The default FDIPS plot expects `fdips_field_360_720.out`; pass `--input` for a differently named output. SHARP downloads require a fresh JSOC export URL template.

## Existing result archive

The author's external `RESULT` archive contains both `Encounter 7/` and a separate `20210117/` collection, plus other encounters and image-processing experiments. It remains in place and is not mirrored into GitHub. Point configuration at the appropriate archive or copy only the specific inputs needed; historical layouts may require manual alignment with the relative paths above.

## Validation record (2026-11-18)

All seven maintained Python helper tests passed. The installed NumPy 1.26.4 lies outside the range requested by the installed historical SciPy and emits a warning; dependency pins in `pyproject.toml` should be installed in a separate Python 3.10 environment. Documentation and publication assets were checked independently of the scientific pipeline. No full event rerun, MATLAB numerical validation, or reproduction of the published figures was performed for this update.

The five README images were extracted from the published PDF; their provenance is recorded in `figures/README.md`. The article PDF is preserved unchanged. Mission archives, local settings and complete generated results are excluded from new publication files.
