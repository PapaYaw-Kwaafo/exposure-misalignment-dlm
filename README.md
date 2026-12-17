# Distributed lag distortion under spatiotemporal exposure misalignment

Code and selected output tables for the manuscript *Distributed lag distortion under spatiotemporal exposure misalignment: a finite window decomposition with application to satellite sea surface temperature* (Yaw Kwaafo Awuah-Mensah, Edith Cowan University; manuscript under preparation).

The manuscript studies what happens to an estimated distributed lag curve when a gridded product replaces the exposure measured where the response occurs. It characterises the lag distortion operator under spatial and temporal exposure misalignment, separates the distortion in a finite window into interior redistribution and boundary folding, estimates both from 77 reef subsites in Western Australia where in situ loggers are paired with three satellite sea surface temperature products (NOAA OISST, NOAA Coral Reef Watch CoralTemp and NASA MUR), and examines which distortions persist under spline lag models in semisynthetic experiments.

## Contents

`code/` holds the 24 scripts. Each script defines its paths and settings at the top. Some scripts require outputs from earlier stages or additional function calls, as described below.

| Scripts | Purpose |
|---|---|
| `d00a`, `d00b` | Build the local OISST archive: cropped yearly downloads from NOAA ERDDAP, then the years served incompletely there rebuilt from NOAA NCEI daily files |
| `d01`, `d02` | Download the AIMS logger archive; reduce it to daily night means for Western Australia |
| `d03`, `d03b`, `d03c`, `d03d`, `d03e` | Extract OISST, CoralTemp and MUR at the logger sites (`d03b` is a MUR access test) |
| `d04`, `d04b`, `d04c`, `d04d`, `d04e` | Error characterisation, site operators, bootstrap, pooled operator and its decomposition |
| `d05` | Monthly operator |
| `d06` | Semisynthetic simulation |
| `d15` | Check that the pooled operators are not centrosymmetric (Supplement S5) |
| `d16` | Diagnostic of AIMS records excluded by quality control below 16 °C (Supplement S4.1); needs the AIMS download |
| `d17` | Figures 1 to 5 and Supplementary Figures S1 to S3, as in the manuscript |
| `pop_bias_operator_v1`, `v2A_column_sums_check`, `v2A2_full_operator_check`, `v2B_spatial_support_check`, `v2C_temporal_smoothing_check` | Numerical checks of the theoretical results (Supplement S1 to S3) |

`output/` holds only the tables that support the manuscript figures and results, the manuscript figures (`output/figures_submission/`), plus a few small diagnostic tables and figures cited in the supplement. Where available, the included `sessionInfo.txt` files record the package versions used when the results were produced. Everything else in `output/`, and the folders `raw/` and `processed/`, are created when the scripts run.

## Setting up

The scripts use R (version 4.6.1 was used) and the packages `data.table`, `ggplot2`, `patchwork`, `maps`, `mapdata`, `scales`, `dlnm`, `ncdf4`, `httr2` and `jsonlite`. Versions are recorded in `renv.lock`; `renv::restore()` installs them. The figures were drawn later than the analyses, and the package versions used for them are in `output/figures_submission/sessionInfo.txt`.

Two environment variables set the folders:

| Variable | Meaning | Default |
|---|---|---|
| `EXPOSURE_PROJECT_DIR` | Root of this repository | `"."` (the working directory) |
| `EXPOSURE_OISST_DIR` | Folder holding the local OISST archive (see Data) | `raw/noaa_oisst` under the project root |

Either start R in the repository root, or set the variables in your user `.Renviron`, for example `EXPOSURE_PROJECT_DIR="/path/to/repository"`.

## Reproduction levels

**Level 1, figures from outputs.** Run `code/d17_submission_figures.R`. It redraws Figures 1 to 5 and Supplementary Figures S1 to S3 from the committed tables into `output/figures_submission/` and prints the plotted values for comparison with Table 2, Section 5.2 and Tables S7.5 and S8.2. `code/d15_centrosymmetry_check.R` reproduces the symmetry check of Supplement S5 from the committed pooled operator. No data are downloaded. Rendering can differ slightly between machines; the plotted values do not.

**Level 2, theory checks.** Run `pop_bias_operator_v1.R` first, then `v2A_column_sums_check.R` (which reads its output), `v2A2_full_operator_check.R`, `v2B_spatial_support_check.R` and `v2C_temporal_smoothing_check.R`. These are fully synthetic and need no data.

**Level 3, full pipeline.** Run `d00a` and `d00b` (see item 4 below), then `d01`, `d02`, `d03`, `d03c`, `d03d`, `d03e`, `d04`, `d04b`, `d04c`, `d04d`, `d04e`, `d05`, `d06`, `d15`, `d16` and `d17`, in that order. This requires:

1. the AIMS logger download (over 1 GB), fetched by `d01`;
2. access to NOAA ERDDAP servers for CoralTemp, used by `d03`;
3. a free NASA Earthdata login for MUR: create a token at https://urs.earthdata.nasa.gov and save it as `earthdata_token.txt` in the repository root (the file is ignored by git and must never be committed);
4. **the OISST archive**, built in `EXPOSURE_OISST_DIR` by `d00a_download_oisst.R` (run `run_oisst()`) and then `d00b_patch_oisst_ncei.R` (run `patch_years()`, then `grid_check()` and `na_day_report()`). `patch_years()` continues past failed daily downloads, which leave days filled entirely with NA, so `na_day_report()` must return "No all-NA days"; any days it lists must be repaired with `topup_years()` and `na_day_report()` run again until it does. Because `d00a` accepts a yearly file with up to five missing days, the archive must then pass a final check: source `d00a_download_oisst.R` again and run `check_complete()`, which runs `verify_all()` and `gap_report()`. Proceed to `d01` only when it reports all 44 years complete with no missing day. It holds one NetCDF file per year, `oisst_YYYY.nc` (1982 to 2025), variable `sst` (dimensions longitude, latitude, a single `zlev`, time), on the native 0.25° grid cropped to 108.125° to 130.625° E and 36.375° to 9.875° S. The archive used here was built on 4 and 5 August 2026 from NOAA OISST v2.1 final (AVHRR-only, product version v02r01; doi:10.25921/RE9P-PT57). The years 1982 to 1991 and 1999 to 2020 were downloaded as cropped subsets from the NOAA CoastWatch ERDDAP dataset `ncdcOisst21Agg`. The years 1992 to 1998 and 2021 to 2025 were rebuilt from the NOAA NCEI daily files (`oisst-avhrr-v02r01.YYYYMMDD.nc`) on the same grid, to address incomplete ERDDAP coverage encountered during archive construction. Every year is complete, with no missing or duplicate days. The two routes share the product version and grid; their numerical equivalence has not been tested. A rebuild today may differ if NOAA has since changed what either service provides.

Results from a full rerun can differ slightly from the tables if a provider has reprocessed a product since the access dates given in the manuscript's data references.

## Data

The repository contains no raw or processed data.

Derived quantities in `output/` (covariances, operators, summary metrics and figures) are computed from the sources below and are shared under their terms: AIMS data under Creative Commons Attribution 3.0 Australia, with attribution; NOAA OISST and CoralTemp, which NOAA provides openly with a request for citation and credit; and MUR, which PO.DAAC shares without restriction, with a request for citation.

- **In situ temperature.** Australian Institute of Marine Science (AIMS) (2017). AIMS Sea Water Temperature Observing System (AIMS Temperature Logger Program). Licensed under Creative Commons Attribution 3.0 Australia.
- **NOAA OISST v2.1.** Huang, B., Liu, C., Banzon, V. F., Freeman, E., Graham, G., Hankins, W., Smith, T. M. and Zhang, H.-M. (2020). NOAA 0.25-degree Daily Optimum Interpolation Sea Surface Temperature (OISST), Version 2.1. NOAA National Centers for Environmental Information, doi:10.25921/RE9P-PT57. Huang, B., Liu, C., Banzon, V., Freeman, E., Graham, G., Hankins, B., Smith, T. and Zhang, H.-M. (2021). Improvements of the Daily Optimum Interpolation Sea Surface Temperature (DOISST) Version 2.1. *Journal of Climate* 34, 2923–2939.
- **NOAA Coral Reef Watch CoralTemp v3.1.** Skirving, W., Marsh, B., De La Cour, J., Liu, G., Harris, A., Maturi, E., Geiger, E. and Eakin, C. M. (2020). CoralTemp and the Coral Reef Watch Coral Bleaching Heat Stress Product Suite Version 3.1. *Remote Sensing* 12, 3856. Credit: NOAA Coral Reef Watch.
- **MUR v4.1.** JPL MUR MEaSUREs Project (2015). GHRSST Level 4 MUR Global Foundation Sea Surface Temperature Analysis (v4.1). PO.DAAC, doi:10.5067/GHGMR-4FJ04. Chin, T. M., Vazquez-Cuervo, J. and Armstrong, E. M. (2017). A multi-scale high-resolution analysis of global sea surface temperature. *Remote Sensing of Environment* 200, 154–169.

## Licence and citation

The code is released under the MIT licence (`LICENSE`). If you use it, please cite the manuscript; `CITATION.cff` gives the details, and the archived release will carry a Zenodo DOI.
