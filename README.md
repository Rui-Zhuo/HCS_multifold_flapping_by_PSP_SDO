# Multifold HCS Flapping Observed by PSP and SDO

![PSP trajectory across a latitude-colored current sheet with local folds, flapping phases, solar EUV imagery and PSP with deployed solar arrays at the end of its orbit segment](figures/hcs_flapping_overview.png)

*The white curve follows PSP from 16 to 19 January, with the spacecraft at the 19 January endpoint. The outlined point locates the five-crossing event on 17 January. Color gives the heliographic latitude of the illustrative HCS. Translucent copies show the folded patch displaced in latitude. A nearly radial bundle of open field lines illustrates a possible connection between the flare region and the sheet near PSP.*

MATLAB and Python research code for studying the morphology and dynamics of the inner heliospheric current sheet (HCS), combining Parker Solar Probe (PSP) in situ observations with SDO solar imaging and magnetic-field models. Five successive HCS crossings on **2021 January 17, during Encounter 7**, reveal small-scale folds accompanied by upward and downward flapping; magnetic connectivity and coronal-loop observations suggest a link to activity in the solar source region.

Associated article: **Rui Zhuo et al., “Flapping of Multifold Heliospheric Current Sheet Observed by Parker Solar Probe,” The Astrophysical Journal 1000, 243 (2026).** [Open-access PDF](paper/Zhuo_et_al_2026_ApJ_HCS_flapping.pdf) · [DOI: 10.3847/1538-4357/ae40ff](https://doi.org/10.3847/1538-4357/ae40ff)

## Scientific workflow

1. **Identify successive HCS crossings.** Select the PSP encounter and time intervals; inspect FIELDS magnetic field, SWEAP proton moments, and strahl pitch-angle distributions. The principal case covers 13:00–15:00 UTC on 2021 January 17 and contains five crossings.
2. **Recover local and mean current-sheet geometry.** Apply minimum variance analysis (MVA) to the selected magnetic-field intervals and examine the eigenvalue separation. Compare local LMN normals with a smoothed mean-sheet frame, accounting for the sign ambiguity of MVA eigenvectors.
3. **Diagnose discontinuities and flapping.** Examine magnetic and velocity changes, perform Smith/discontinuity diagnostics, and estimate the normal motion from the crossing geometry and plasma velocity. Compare the sequence with static folds, steady flapping, and kink-like flapping; the published normal speeds range from several to hundreds of km/s.
4. **Connect PSP to its solar source.** Use source-surface fields and the Parker solar-wind solution to interpret magnetic connectivity. Locate the prescribed backmapped footpoint near AR12796, and examine AIA 171 Å slit observations for flare-associated coronal-loop oscillations.
5. **Place the event in a global context.** Compare HMI/GONG magnetograms, PFSS/FDIPS or external PSI products, and a schematic three-dimensional HCS. Assess the source-region interpretation alongside the local Kelvin–Helmholtz scenario discussed in the paper; the exact origin of the folds remains unresolved.

## Repository layout

```text
HCS_multifold_flapping_by_PSP_SDO/     # Local checkout: CODE/
├── analyse_flapping_events.m         # Event overview, MVA and diagnostics
├── get_mean_LMN.m                    # Smoothed mean/local sheet frames
├── calculate_flapping_velocity.m     # Normal-motion estimates
├── diag_flapping_type.m              # Normal/sign-based classification
├── plot_*.m, CalcParkerSolution.m     # Geometry, imaging and Parker solution
├── *.py                             # Downloads, field models and figures
├── hcs_flapping/                     # Shared Python configuration/utilities
├── Corona_image_process/             # Image enhancement and slit analysis
│   └── MGN/                         # Retained external MGN/tomography code
├── FDIPS/                           # External solver, pinned Git submodule
├── FDIPS_SWMF/                      # Historical solver settings and products
├── figures/                         # Study schematic, five article figures and provenance
├── paper/                           # Open-access article PDF and provenance
├── references/paper.bib              # BibTeX citation
├── CITATION.cff                     # GitHub citation metadata
├── config.example.toml               # Python configuration template
├── hcs_config_local_template.m       # MATLAB path template
├── docs/                            # Reproducibility and external-code guide
├── tests/                           # Data-independent Python helper tests
└── .github/workflows/ci.yml          # Compilation and helper-test CI
```

Historical source filenames are retained so existing analysis paths remain recognizable. Local `config.toml`, `hcs_config_local.m`, mission data under `data/`, and generated `outputs/` are ignored; `PSI-master/` is a local external dependency and is not distributed. The complete external `RESULT` archive is not uploaded.

## Requirements

- **Python 3.10** is the reference environment; the package declares Python ≥3.10 and <3.13, but its historical dependency pins are intended for 3.10. See [pyproject.toml](pyproject.toml) for NumPy, SciPy, Matplotlib, Astropy, SunPy, sunkit-image, pfsspy, SpacePy, OpenCV, Requests, and TOMLI versions.
- **MATLAB**, with the NASA SPDF CDF reader (`spdfcdfinfo`, `spdfcdfread`) on the path. Image enhancement in `plot_slit_observation.m` additionally uses Image Processing Toolbox functions; the moving-mean branch in `get_mean_LMN.m` uses `padarray` from Image Processing Toolbox. The retained scripts have not been certified against a minimum MATLAB release.
- Access to the appropriate PSP CDF, solar FITS/images, and derived model products for data-dependent analysis. Optional FDIPS compilation and legacy MGN/tomography dependencies are described in [the external-code guide](docs/EXTERNAL_CODE.md).

```powershell
# Run from the repository root (CODE locally), using Python 3.10
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
Copy-Item config.example.toml config.toml
```

To obtain the external solver source after cloning:

```powershell
git submodule update --init FDIPS
```

## Data and configuration

| Input | Source / expected use |
| --- | --- |
| PSP FIELDS L2 MAG RTN | [NASA SPDF PSP archive](https://spdf.gsfc.nasa.gov/pub/data/psp/); `psp_fld_l2_mag_rtn_YYYYMMDDHH_v02.cdf` |
| PSP SWEAP SPC L3 | `psp_swp_spc_l3i_YYYYMMDD_v02.cdf`; orbit, spacecraft velocity and proton moments |
| PSP SWEAP SPI L3 moments | `psp_swp_spi_sf00_l3_mom_inst_YYYYMMDD_v03.cdf`; instrument-frame velocity, rotation matrix, density and temperature |
| PSP SWEAP electron PAD | `psp_swp_spe_sf0_l3_pad_YYYYMMDD_v03.cdf`; strahl pitch-angle distributions |
| SDO/HMI | [JSOC](http://jsoc.stanford.edu/); full-disk LOS, SHARP CEA components, and CR2239 synoptic radial field |
| SDO/AIA and coronagraph images | [Helioviewer](https://helioviewer.org/); AIA event images for the paper, LASCO/STEREO sequences for auxiliary processing |
| GONG maps | [NSO/GONG](https://gong.nso.edu/); synoptic-field context and model inputs |
| PSI and FDIPS products | [Predictive Science MHDweb](https://www.predsci.com/mhdweb/data_access.php) and external solver outputs; supply the files required by each model plot |

Preserve the historical product versions when following the scripts. The MATLAB event analysis reads both SPC and SPI products before selecting the plasma instrument, and also needs electron PAD data. Raw mission archives are obtained separately; historical FDIPS examples already in `FDIPS_SWMF/output/` are retained.

**Python.** Edit `[paths]` in `config.toml`; paths are interpreted relative to the current working directory, not the configuration file location. Set `[jsoc].email` to your registered JSOC address for full-disk downloads. The SHARP downloader uses a previously submitted export: replace its historical temporary `--url-template` with a current export URL. `[project].event_date` records context; individual scripts retain their own date defaults and do not all switch event automatically.

```powershell
python download_HMI_full_disk_fits.py --help
python plot_HMI_full_disk_field.py --help
python pfss.py --help
python plot_situations_for_successive_crossings_revised.py --save outputs/hcs_scenarios.png
```

**MATLAB.** Copy `hcs_config_local_template.m` to `hcs_config_local.m`, rename its function to `hcs_config_local`, and edit its path values. Alternatively, with no local override file present:

```matlab
setenv('HCS_PSP_DATA_ROOT', 'D:\data\PSP');
setenv('HCS_WORK_ROOT', 'D:\results\HCS_flapping');
setenv('HCS_LEGACY_WORK_ROOT', 'D:\results\HCS_flapping_legacy');
setenv('HCS_PSI_DATA_ROOT', 'D:\data\PSI');
setenv('HCS_HELIOVIEWER_DATA_ROOT', 'D:\data\HelioViewer');
cfg = hcs_config();
```

Local override fields take precedence over environment variables. Arrange PSP data as `<psp_data_root>/Encounter 7/` for the principal event, then review `encounter`, crossing intervals, `which_cross`, `mean_or_local`, and saving switches in each script.

```matlab
run('analyse_flapping_events.m')
run('get_mean_LMN.m')
run('calculate_flapping_velocity.m')
```

These are separate interactive analyses, not an automatic end-to-end pipeline. In particular, the CSV exports for `e_LMN.csv` and `e_LMN_mean.csv` are commented out in the retained producers; prepare them explicitly before running `diag_flapping_type.m`. `plot_two_step_backmapping.m` displays a hardcoded footpoint rather than computing the two-step mapping. See [data contracts and reproducibility limits](docs/DATA_AND_REPRODUCIBILITY.md).

### Validation

```powershell
python -m unittest discover -s tests -v
python -m compileall -q -x '(FDIPS|FDIPS_SWMF|PSI-master|Corona_image_process/MGN)' .
```

Seven Python helper tests passed during the November 2026 organization. The local environment reports a NumPy/SciPy version compatibility warning; use the pinned Python 3.10 environment for reproducible setup. These tests cover configuration, cadence, and image helpers, not the published numerical results. Full mission-data analysis and MATLAB figure regeneration were not performed for this documentation update. No stochastic procedure is used in the maintained entry points; the recorded seed is reserved for future extensions.

## Code functionality

Each entry describes the retained implementation, including inputs that must be supplied separately.

### PSP analysis and MATLAB figures

| File | Functionality |
| --- | --- |
| [analyse_flapping_events.m](analyse_flapping_events.m) | Loads PSP magnetic field, proton moments, spacecraft state, and electron PAD for selected crossings in Encounters 5–8. It derives local LMN frames and magnetic/plasma diagnostics and plots event or crossing views using the selected switches. |
| [get_mean_LMN.m](get_mean_LMN.m) | Smooths the event magnetic field and applies MVA to establish a mean or selected local LMN frame. It compares the original and smoothed series and rotates the field into the resulting frame; the mean-frame CSV export is commented out. |
| [calculate_flapping_velocity.m](calculate_flapping_velocity.m) | Combines spacecraft motion, proton velocities, and prescribed crossing normals to estimate current-sheet normal motion. The principal retained branch targets Encounter 7, and the script keeps the event-specific selections and plotting conventions. |
| [diag_flapping_type.m](diag_flapping_type.m) | Reads local and mean LMN CSV matrices and projects crossing normals onto the mean M and N directions. It combines their signs with the prescribed magnetic reversals to compute a flapping classification sign sequence. |
| [CalcParkerSolution.m](CalcParkerSolution.m) | Numerically follows field-line coordinates with a Parker solar-wind solution and latitude-dependent solar rotation. It returns Cartesian paths and accumulated travel time using the retained physical parameters. |
| [plot_current_sheet.m](plot_current_sheet.m) | Extracts and smooths the source-surface neutral line, constructs a Parker-solution-based HCS, and overlays the PSP orbit. It also reads external three-dimensional magnetic-field products to provide global field-line context. |
| [plot_situations_for_successive_crossings.m](plot_situations_for_successive_crossings.m) | Builds idealized three-dimensional current sheets and spacecraft paths for alternative crossing scenarios. It illustrates the distinction between folds and motion without using mission measurements. |
| [plot_relative_position.m](plot_relative_position.m) | Reads PSP spacecraft coordinates and plots its position relative to Earth and STEREO-A. Earth and STEREO reference positions are prescribed in the script and must be updated when changing the date. |
| [plot_two_step_backmapping.m](plot_two_step_backmapping.m) | Displays a CR2239 AIA image with a prescribed Carrington footpoint. It visualizes the mapping result used in the source-region interpretation; it does not calculate that footpoint from PSP data. |
| [plot_slit_observation.m](plot_slit_observation.m) | Extracts three narrow regions from the 2021 January 17 AIA image sequence and constructs time-distance views. It compares saturation and image-enhancement choices and marks the flare interval for interpreting coronal-loop motions. |
| [hcs_config.m](hcs_config.m) | Supplies project-relative MATLAB data/output paths and accepts `HCS_*` environment overrides. If present, the ignored local configuration function replaces matching fields. |
| [hcs_config_local_template.m](hcs_config_local_template.m) | Provides example MATLAB paths for a machine-specific configuration. Copy and rename both the file and function before using it locally. |

### Python downloads, field models and schematics

| File | Functionality |
| --- | --- |
| [download_HMI_full_disk_fits.py](download_HMI_full_disk_fits.py) | Requests 720-second HMI full-disk LOS magnetograms through SunPy/JSOC for a configurable interval and cadence. It stores downloaded FITS files in the configured directory and requires a valid JSOC email. |
| [download_SHARP_fits.py](download_SHARP_fits.py) | Downloads SHARP CEA vector-field components from a pre-exported JSOC URL template. It skips existing files unless overwrite is requested; a fresh export URL is needed when the historical URL expires. |
| [plot_HMI_full_disk_field.py](plot_HMI_full_disk_field.py) | Finds HMI full-disk FITS files and plots the selected region around a Carrington footpoint. It uses configurable active-region, field-of-view, and footpoint values and writes magnetogram views. |
| [plot_SHARP_field.py](plot_SHARP_field.py) | Reads SHARP CEA field components and plots the selected active-region magnetograms. It requires matching component FITS files and uses the configured input/output directories. |
| [pfss.py](pfss.py) | Prepares an HMI or GONG magnetogram and computes a PFSS model with pfsspy. It visualizes the source-surface field and traced coronal field lines with the prescribed PSP track. |
| [plot_FDIPS_output.py](plot_FDIPS_output.py) | Reads an FDIPS IDL-format field output through SpacePy and plots a radial slice of Br. Its radius index and color limits are configurable, while the displayed PSP track is prescribed. |
| [get_Earth_position.py](get_Earth_position.py) | Computes Earth's position at a supplied UTC time using SunPy ephemerides. It prints heliocentric inertial coordinates for the relative-position workflow. |
| [plot_situations_for_successive_crossings_revised.py](plot_situations_for_successive_crossings_revised.py) | Draws four two-dimensional folding/flapping scenarios with spacecraft trajectories, sheet normals, and motion arrows. It can save a schematic without loading any observations. |

### Coronal imaging

Paths below are relative to `Corona_image_process/`. The older sequence-processing scripts execute at module level; inspect their event settings before running them and do not import them as libraries.

| File | Functionality |
| --- | --- |
| [download_helioviewer.py](Corona_image_process/download_helioviewer.py) | Downloads near-simultaneous LASCO images from Helioviewer and VSO for one requested time. It compares the products in a figure; its retained 2011 example is an auxiliary demonstration. |
| [multiscale_gaussian_normalization_for_fits.py](Corona_image_process/multiscale_gaussian_normalization_for_fits.py) | Applies multiscale Gaussian normalization (MGN) to solar FITS maps through a reusable command-line entry point. It selects instrument parameters and masks the LASCO C2 occulted region where applicable. |
| [multiscale_gaussian_normalization_for_jp2.py](Corona_image_process/multiscale_gaussian_normalization_for_jp2.py) | Processes the retained LASCO C2 JP2 sequence with MGN and marks selected slits. It assembles time-distance images using event-specific slit geometry and date defaults. |
| [multiscale_gaussian_normalization_for_png.py](Corona_image_process/multiscale_gaussian_normalization_for_png.py) | Enhances STEREO/COR2 PNG sequences with MGN. It samples a circular slit and constructs a time-distance representation with optional output saving. |
| [a_trous_wavelet_for_jp2.py](Corona_image_process/a_trous_wavelet_for_jp2.py) | Processes JP2 images with the à trous transform and compares enhanced views with MGN. It retains an auxiliary coronagraph event and writes products when its saving switch is enabled. |
| [slit_observation.py](Corona_image_process/slit_observation.py) | Samples an image sequence along a prescribed radial slit and builds a time-distance map. It includes gap handling and spectral filtering for exploratory coronagraph analysis. |
| [CoronaImageProcess_utils.py](Corona_image_process/CoronaImageProcess_utils.py) | Implements à trous kernels/decomposition, slit interpolation, radial coordinates, and NaN gap insertion. These reusable numerical helpers are covered in part by the portable tests. |
| [plot_GOES_image.py](Corona_image_process/plot_GOES_image.py) | Downloads and plots a GOES/SUVI FITS image with SunPy. The retained 2023 example is an auxiliary imaging demonstration, separate from the 2021 PSP event. |
| [A_Trous_wavelet_2D.ipynb](Corona_image_process/A_Trous_wavelet_2D.ipynb) | Preserves exploratory two-dimensional wavelet processing and its saved outputs. Treat its cells as an interactive method demonstration with local input paths. |
| [A_Trous_wavelet_2D-Copy1.ipynb](Corona_image_process/A_Trous_wavelet_2D-Copy1.ipynb) | Retains a second historical version of the wavelet experiment. It supports comparison of the exploratory work and is not an additional pipeline stage. |
| [__init__.py](Corona_image_process/__init__.py) | Marks the image-processing directory as a Python package. It adds no event-analysis execution. |

The January 17 AIA slit workflow is implemented in `plot_slit_observation.m`; the October 2021 LASCO and 2023 GOES defaults belong to auxiliary experiments.

### Shared utilities and tests

| File | Functionality |
| --- | --- |
| [hcs_flapping/config.py](hcs_flapping/config.py) | Loads TOML settings into `ProjectConfig` and provides nested values and normalized paths. A missing file returns empty configuration so scripts can use their own defaults. |
| [hcs_flapping/constants.py](hcs_flapping/constants.py) | Centralizes physical/observational constants, MGN settings, and plotting context. It reduces repeated parameter definitions across maintained Python scripts. |
| [hcs_flapping/utils.py](hcs_flapping/utils.py) | Creates output directories, checks required files/directories, and iterates positive time cadences. These helpers give download and plotting scripts consistent input handling. |
| [hcs_flapping/__init__.py](hcs_flapping/__init__.py) | Exposes the configuration interface at package level. Importing it does not load mission data or start an analysis. |
| [tests/test_config.py](tests/test_config.py) | Checks TOML path loading and missing-file defaults. It requires no external observations. |
| [tests/test_utils.py](tests/test_utils.py) | Checks inclusive cadence iteration and rejection of nonpositive steps. It protects download-loop boundary behavior. |
| [tests/test_corona_utils.py](tests/test_corona_utils.py) | Checks wavelet-kernel normalization, zero-length slit rejection, and nonmutating gap insertion. It validates helper behavior rather than complete enhanced-image sequences. |

External `MGN/` files, demonstrations and tests are cataloged individually in [External code](docs/EXTERNAL_CODE.md). FDIPS is maintained in its own repository; existing SWMF products are inputs and examples rather than independent analysis scripts.

## Related publication and citation

[Public repository PDF](paper/Zhuo_et_al_2026_ApJ_HCS_flapping.pdf) · [Publisher PDF](https://iopscience.iop.org/article/10.3847/1538-4357/ae40ff/pdf) · [DOI](https://doi.org/10.3847/1538-4357/ae40ff) · [BibTeX file](references/paper.bib) · [GitHub citation metadata](CITATION.cff)

Please cite the associated article when using this work.

**MLA**

Zhuo, Rui, et al. “Flapping of Multifold Heliospheric Current Sheet Observed by Parker Solar Probe.” *The Astrophysical Journal*, vol. 1000, no. 2, 2026, article 243. https://doi.org/10.3847/1538-4357/ae40ff.

**BibTeX**

```bibtex
@article{Zhuo2026HCSFlapping,
  author  = {Zhuo, Rui and He, Jiansen and Duan, Die and Wu, Ziqi and Hou, Chuanpeng},
  title   = {Flapping of Multifold Heliospheric Current Sheet Observed by Parker Solar Probe},
  journal = {The Astrophysical Journal},
  year    = {2026},
  volume  = {1000},
  number  = {2},
  pages   = {243},
  doi     = {10.3847/1538-4357/ae40ff},
  url     = {https://doi.org/10.3847/1538-4357/ae40ff}
}
```

The article and extracted figures are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as stated in the publication. Attribution: Rui Zhuo, Jiansen He, Die Duan, Ziqi Wu, and Chuanpeng Hou; article title, journal citation, and DOI above. No project-wide software license has been assigned; the publication license does not automatically apply to the analysis code or bundled external components.

## Acknowledgments

We thank the Parker Solar Probe mission and the FIELDS and SWEAP teams, the SDO/AIA and HMI teams, and the Helioviewer project for observations and data access. We acknowledge Predictive Science Inc. for heliospheric simulation products and NSO/NISP–GONG for synoptic data. The paper acknowledges support for the Peking University work from NSFC, NKRDC, and CNSA under grants 42241118, 42530105, 2021YFA0718600, 2022YFF0503800, 42150105, D010301, D050106, and D050103.

We also acknowledge the developers of SunPy, Astropy, pfsspy, SpacePy, sunkit-image, FDIPS/SWMF, and the retained MGN/tomography tools. Use of MGN should cite Morgan and Druckmüller (2014), *Solar Physics*, 289, 2945–2955, [doi:10.1007/s11207-014-0523-9](https://doi.org/10.1007/s11207-014-0523-9), as requested in the bundled MGN notice.

## Key figures

The following **five published figures** were extracted from the open-access article. They are reference results, not figures regenerated during repository organization; see [figure provenance and attribution](figures/README.md).

**Figure 1 — Five successive HCS crossings.** Magnetic field, proton moments, and electron pitch-angle distributions establish the event context and local LMN geometry.

![Published Figure 1: PSP event overview](figures/figure_01_event_overview.jpg)

**Figure 2 — Distinguishing folding from flapping.** Four schematic configurations separate intrinsic morphology from current-sheet motion.

![Published Figure 2: crossing and flapping scenarios](figures/figure_02_crossing_scenarios.jpg)

**Figure 3 — Solar magnetic connectivity.** The backmapped footpoint lies near AR12796 in the CR2239 AIA 193 Å global image.

![Published Figure 3: magnetic footpoint](figures/figure_03_magnetic_footpoint.jpg)

**Figure 4 — Coronal-loop dynamics.** AIA 171 Å slit observations show loop motions before and after the source-region flare.

![Published Figure 4: coronal-loop slit observations](figures/figure_04_coronal_loop_dynamics.jpg)

**Figure 5 — Global HCS structure.** The source-surface neutral line and a Parker-solution-based sketch put the PSP trajectory in context; the global model does not resolve all local folds.

![Published Figure 5: source-surface field and three-dimensional HCS](figures/figure_05_global_hcs_structure.jpg)
