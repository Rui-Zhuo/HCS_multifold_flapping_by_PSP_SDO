# External code and retained experiments

## FDIPS and SWMF

`FDIPS/` is pinned to commit `4bb1b17a303d6aa74b4ec705fba31c5799c56e70` of [Rui-Zhuo/FDIPS](https://github.com/Rui-Zhuo/FDIPS), with [SWMFsoftware/FDIPS](https://github.com/SWMFsoftware/FDIPS) as the local upstream. The added root `.gitmodules` records the existing gitlink URL so clones can initialize it. Follow its README for Fortran/compiler and build requirements; no solver build was performed in this update.

`FDIPS_SWMF/` retains an existing executable, input settings, field outputs and example images. These are historical products, not a guarantee of cross-platform binary compatibility. `PSI-master/` is ignored and remains a separately obtained dependency.

## MGN and tomography

The files below are retained external/legacy work, attributed in-file and in the [MGN notice](../Corona_image_process/MGN/READ%20ME%20MGN.txt). MGN use should cite Morgan and Druckmüller (2014), [doi:10.1007/s11207-014-0523-9](https://doi.org/10.1007/s11207-014-0523-9). Existing notices and files are preserved; this documentation does not relicense them.

The project helper tests exclude these legacy demonstrations. Several require external `stereo_spice`, calibration/mission modules, local archives, or IDL; the root Python dependency list does not provide a complete tomography environment.

| File | Functionality |
| --- | --- |
| [bin_ndarray.py](../Corona_image_process/MGN/bin_ndarray.py) | Rebins an array by summing or averaging blocks. It supports reduced-resolution preprocessing. |
| [constants_huw.py](../Corona_image_process/MGN/constants_huw.py) | Returns physical constants and solar-unit conversions. It supports the legacy numerical routines. |
| [coordinates_huw.py](../Corona_image_process/MGN/coordinates_huw.py) | Provides Cartesian, polar and spherical coordinate transforms and grid construction. It supplies the geometry used by image and tomography experiments. |
| [cor2_warp_hu.py](../Corona_image_process/MGN/cor2_warp_hu.py) | Warps COR2 image data using bilinear interpolation and metadata. It is an exploratory preprocessing component. |
| [files_huw.py](../Corona_image_process/MGN/files_huw.py) | Parses observation timestamps from legacy filenames. It supplies date handling for file collections. |
| [filters_huw.py](../Corona_image_process/MGN/filters_huw.py) | Implements point, region-size and sliding-window filters. It provides noise and outlier processing for image and time-series experiments. |
| [functions_huw.py](../Corona_image_process/MGN/functions_huw.py) | Builds two-dimensional Gaussian kernels and spherical harmonics. It supplies numerical basis functions for filtering and reconstruction. |
| [general_huw.py](../Corona_image_process/MGN/general_huw.py) | Provides resampling, padding, wrapping and array-shape helpers. It supports the legacy image-processing modules. |
| [main.py](../Corona_image_process/MGN/main.py) | Retains a small standalone legacy entry script. It is not called by the maintained PSP analysis. |
| [MGN_examples.pro](../Corona_image_process/MGN/MGN_examples.pro) | Demonstrates application of the IDL MGN implementation. It is a usage example rather than a PSP event analysis. |
| [MGN_programs.pro](../Corona_image_process/MGN/MGN_programs.pro) | Implements the retained IDL MGN processing and supporting image routines. Preserve all embedded copyright notices, including the Exelis notice. |
| [test_cartesian2polar.py](../Corona_image_process/MGN/test_cartesian2polar.py) | Demonstrates or exercises the legacy cartesian2polar routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_constants.py](../Corona_image_process/MGN/test_constants.py) | Demonstrates or exercises the legacy constants routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_coordinates.py](../Corona_image_process/MGN/test_coordinates.py) | Demonstrates or exercises the legacy coordinates routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_files_huw.py](../Corona_image_process/MGN/test_files_huw.py) | Demonstrates or exercises the legacy files huw routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_filter_1d.py](../Corona_image_process/MGN/test_filter_1d.py) | Demonstrates or exercises the legacy filter 1d routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_filter_2d.py](../Corona_image_process/MGN/test_filter_2d.py) | Demonstrates or exercises the legacy filter 2d routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_pb_calibrate_secchi.py](../Corona_image_process/MGN/test_pb_calibrate_secchi.py) | Demonstrates or exercises the legacy pb calibrate secchi routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_spacecraft_coordinates.py](../Corona_image_process/MGN/test_spacecraft_coordinates.py) | Demonstrates or exercises the legacy spacecraft coordinates routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_thomsonscattering.py](../Corona_image_process/MGN/test_thomsonscattering.py) | Demonstrates or exercises the legacy thomsonscattering routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_tikhonov_tomo.py](../Corona_image_process/MGN/test_tikhonov_tomo.py) | Demonstrates or exercises the legacy tikhonov tomo routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_time_huw.py](../Corona_image_process/MGN/test_time_huw.py) | Demonstrates or exercises the legacy time huw routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_tomo.py](../Corona_image_process/MGN/test_tomo.py) | Demonstrates or exercises the legacy tomo routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_tomo_data_2021.py](../Corona_image_process/MGN/test_tomo_data_2021.py) | Demonstrates or exercises the legacy tomo data 2021 routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [test_tomo_huw.py](../Corona_image_process/MGN/test_tomo_huw.py) | Demonstrates or exercises the legacy tomo huw routines. It may read local observations or display plots and is outside the portable helper-test suite. |
| [thomsonscattering_huw.py](../Corona_image_process/MGN/thomsonscattering_huw.py) | Calculates Thomson-scattering geometry and brightness kernels. It supports the coronagraph tomography experiments. |
| [time_huw.py](../Corona_image_process/MGN/time_huw.py) | Converts legacy time formats and constructs time grids. It is used by the filename and data-cube helpers. |
| [timerange2datacube_20211202.py](../Corona_image_process/MGN/timerange2datacube_20211202.py) | Preserves an alternate historical time-range-to-data-cube implementation. It requires external imagery and local preprocessing conventions. |
| [tomo_data_2021.py](../Corona_image_process/MGN/tomo_data_2021.py) | Prepares observation collections and orchestrates the legacy tomography workflow. It retains unresolved external helper imports and is not a portable packaged pipeline. |
| [tomo_huw.py](../Corona_image_process/MGN/tomo_huw.py) | Implements data preparation, geometry matrices and regularized tomographic reconstruction. It requires additional mission-specific modules and observation archives beyond the maintained Python dependencies. |

The accompanying `.png` files are retained demonstration outputs; `CORTOM_schedule.xlsx` is a historical planning artifact. They are not needed to view the article results.
