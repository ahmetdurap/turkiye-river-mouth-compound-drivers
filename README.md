# River discharge and coastal water level at the river mouths of Türkiye: code and derived data

Code and derived data of the accompanying article, under review. Author details will be added after the review. Please use the
issue tracker of this repository for questions. To cite the repository: "the accompanying article, under review".

The study covers 59 river mouths from 1980 to 2024. Discharge (Q) is a naturalised reconstruction routed from MERRA-2 runoff
on the HydroRIVERS network, with an ERA5-forced member. The coastal level is taken from GTSM v3: daily maximum surge (S) and
detrended total water level (TWLd). The analysis has three stages: P2 (dependence, with three nulls that keep the season), P3
(marginals, copulas and joint return periods) and P4 (validation).

## Contents

| folder | content |
|---|---|
| `code/` | analysis library `p2lib` with tests; drivers 79 (P2), 80 (P3), 81 (P4), 82 (synthetic bench); builders 67 to 78; configuration `p2_config.py`; compute plan `p2_compute_plan_g1_v5_2026-09-25.json`; figure and table scripts; soil covariate tests (109 to 113) |
| `code/reconstruction/` | frozen copy of the routing and calibration code of the discharge reconstruction |
| `code/supplement_analyses/` | scripts r1 to r3, r6 and r7 (supplementary analyses) and two figure scripts |
| `code/download/` | download scripts for GTSM and GloFAS |
| `data/mouths/` | river mouth table (77 sea outlets; 59 in set A, flags for sets B and C) |
| `data/discharge/` | daily discharge at the mouths (CSV.gz); MERRA-2 rows cover 1980 to 2024 with values from 1980-12-31, ERA5 member 1996-12-31 to 2024-07-31; naturalised: no reservoirs, no lake storage |
| `data/water_level/` | level term, tide predictions, sample years |
| `data/series/` | one NumPy archive with all daily series at the mouths (input of the drivers) |
| `data/events/` | cluster peaks, joint events with dates and lags, conditional samples (configuration S00) |
| `data/results/` | result tables of the main run (dependence, sensitivities, validation) and the values behind the figures listed below |
| `data/basemap/` | land border of Türkiye from Natural Earth (1:10 million, public domain), shown in the maps of the article |
| `tools/` | workspace preparation; regeneration of CSV files and event tables |
| `checks/` | verification script |

All columns, arrays and units are described in `data/DATA_DICTIONARY.md`.

## Figures and tables of the paper

Paths: `IJC/` means `data/results/tables_IJC/` (a layout label of the figure scripts), `T/` means
`data/results/tables/`, `SUP/` means `data/results/supplement/`. The numbers in file names are working labels. Figures are written
to `figures/` when the scripts are run. Scripts 97, 102 to 106 and 116 in `code/` do not draw figures of the article in its present form.

The maps of the article also show the land border of Türkiye (`data/basemap/turkiye_land_border_naturalearth_10m.geojson`); the scripts listed
here draw the maps without it. The table lists the figures whose scripts are part of this repository. The other figures and the tables of the
article are not drawn from it.

| item | script | released numbers |
|---|---|---|
| Figure 2 (study area) | `code/89_p2_ijc_fig01_study_area.py` | none in this repository |
| Figure 3 (water level components) | `code/90_p2_ijc_fig02_water_level_components.py` | `IJC/figvalues/p2_fig02_*` |
| Figure 4 (seasonal timing) | `code/91_p2_ijc_fig03_seasonal_timing.py` | `IJC/figvalues/p2_fig03_*` |
| Figure 6 (joint counts by month) | `code/98_p2_ijc_fig05_monthly_joint_counts.py` | `IJC/figvalues/p2_fig05_*` |
| Figure 8 (lags) | `code/99_p2_ijc_fig06_lags.py` | `IJC/figvalues/p2_fig06_*` |
| Figure 9 (tail dependence) | `code/100_p2_ijc_fig07_tail_dependence.py` | `IJC/figvalues/p2_fig07_*` |
| Figure 16 (consistency checks) | `code/92_p2_ijc_fig13_validation.py` | `IJC/figvalues/p2_fig13_*` |
| Figure S1 (pairing and screen) | `code/94_p2_ijc_figS02_pairing_and_screen.py` | `IJC/figvalues/p2_figS02_*` |
| Figure S2 (reconstruction) | `code/supplement_analyses/f_figS02_reconstruction_r1.py` | `SUP/out/f_figS02_*` |
| Figure S6 (surge seasonal cycle) | `code/supplement_analyses/f_figsS5_S8.py` | `SUP/out/r7_*` |

Symbols: E is the ratio of joint events to their mean under the seasonal null N1, E_N3 and E_N3b the ratios under the within-year nulls
N3 and N3b. In the files, columns with `E_storm` hold E_N3 and columns with `E_storm_N3b` or `E_storm_b` hold E_N3b
(`data/DATA_DICTIONARY.md`).

## Main number and where it is

| quantity | value (90 % band) | file, row and column |
|---|---|---|
| Pooled excess ratio E, 59 mouths, null N1 | 1.40 (1.32 to 1.57) | `T/p2_dependence_sea_v1.csv`, `config_id` S00, `scope` national, `E_pooled` |

To recompute it: the joint events with `tools/derive_from_series.py` (minutes), E and its band with driver 79.

## How to run

### Environment

Python 3.14.7 with the versions in `requirements.txt` (or `environment.yml`). The thread variables `OMP_NUM_THREADS`,
`OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` were set to 1. The runs were made on Windows 11, on a laptop with an Intel Core
Ultra 7 155H processor (22 logical processors) and about 34 GB of memory, with 2 worker processes. The figure scripts use the
Arial font files of Windows.

### Paths

All paths are relative to the repository root. `P2_ROOT` overrides the root. Third-party and companion inputs are looked for
under `external/`; the variables `P1_ROOT`, `DAO_ROOT`, `UC_ROOT`, `ADANA_ROOT`, `ERA5_GRIB_DIR`, `M2L_ROOT`, `DOWNLOAD_DIR`,
`ECCODES_HOME` and `EXTERNAL_ROOT` override the individual folders (see `code/p2_config.py`). The names are folder labels only.

### Quick checks and what runs from this repository alone

    python checks/verify_repository.py
    python tools/derive_from_series.py --out data_regenerated        # CSV files and event tables from the series file
    python tools/prepare_workspace.py --hydrorivers <HydroRIVERS_v10_eu.dbf>
    python -m pytest code/p2lib/tests/test_events.py -q              # 36 tests, about 1.5 min

`derive_from_series.py` checks its joint-event counts against the released dependence table (equal at all 59 mouths). The full test suite takes about 50 minutes. After
running any script that writes into `data/`, `checks/verify_repository.py` will report changed files.

### Order of the stages

1. Inputs: download (next section), then the reconstruction (`code/reconstruction/`, numbered in order).
2. Series and caches: `code/67` to `code/78`. The released series file replaces this step.
3. Validation (P4), then dependence (P2), then joint return periods (P3):

       python code/81_p2_run_validation.py --series cache/p2_mouth_series_v2.npz --radius-km 10,25 --n-chance 1000 --B-perm 999 --paper1-submitted 2026-09-11
       python code/79_p2_run_dependence.py --series cache/p2_mouth_series_v2.npz --config all --power --workers 2 --chunk 100 --resume --paper1-submitted 2026-09-11
       python code/80_p2_run_jrp.py --series cache/p2_mouth_series_v2.npz --p2-tables tables --p2-cache cache --config S00 --sens S29,S30,S10,S11 --B-inner-boot 1000 --workers 2 --chunk 100 --resume --paper1-submitted 2026-09-11 --g2-decision GO

   `--paper1-submitted` is a date gate of the run protocol and must be given for real data. The drivers write into `tables/`
   and `cache/`; existing result files copied there by `prepare_workspace.py` should be moved away before a full rerun. The
   P4 driver also needs the flood catalogue, the GESLA gauge files and the GloFAS extraction.
   P3 (driver 80) fits the marginal models and the event levels. The joint return period tables it writes belong to an earlier
   estimator; they are not used in the article and not distributed. The joint return periods of the article are estimated in a
   later step that is not part of this repository.
4. Supplementary analyses: `code/supplement_analyses/r1_*.py` to `r3_*.py`, `r6_*.py` and `r7_*.py`.
5. Figures: the scripts in the table above.

Run times from the run logs: P4 a few seconds; P2 about 22 hours; P3 about 9 hours in two resumed parts. Random seed:
`master_seed` 20260911, with replicate seeds derived from it, so that replicate results do not depend on the number of
workers.

## Third-party inputs to be obtained by the user

Licences and required attributions are in `LICENSE-DATA.md`: GTSM, ERA5, GloFAS, Global Dam Watch and EMODnet under CC BY 4.0 or the
Copernicus licence, MERRA-2 from NASA, HydroSHEDS under its own licence, Natural Earth in the public domain.

| input | source | script |
|---|---|---|
| GTSM v3 surge, total water level, tide (CDS `sis-water-level-change-timeseries-cmip6`) | https://doi.org/10.24381/cds.a6d42d60 | `code/download/64`, `65`, `66` (needs your own CDS key in your home folder) |
| GloFAS v4 historical discharge | https://doi.org/10.24381/cds.a4fdd6b9 | `code/download/02_glofas_download.py` |
| ERA5 runoff (GRIB) | https://doi.org/10.24381/cds.adbb2d47 | none |
| MERRA-2 M2T1NXLND | https://doi.org/10.5067/RKPHT8KC1Y1T (NASA GES DISC) | none |
| HydroRIVERS, HydroBASINS | https://www.hydrosheds.org | none |
| Global Dam Watch | https://www.globaldamwatch.org | none |
| GESLA tide gauges | https://gesla787883612.wordpress.com | none |
| Gauged daily discharge, DSİ (General Directorate of State Hydraulic Works, Türkiye) | flow yearbooks and public flow portal of DSİ | none |
| Turkey Flood Data Inventory | https://github.com/uihilab/Flood-Event-Data-Specification | none |
| FAO/UNESCO Digital Soil Map of the World | FAO | none |
| EMODnet Bathymetry, GEBCO | https://emodnet.ec.europa.eu , https://www.gebco.net | none |

The land border of Türkiye needs no download. `data/basemap/` holds the lines used, from Natural Earth (1:10 million, Admin 0 boundary lines,
land, version 3.0.0, https://www.naturalearthdata.com). Natural Earth is in the public domain and asks for no attribution; it is named here
for transparency.

## Included and not included

Included: analysis and reconstruction code, derived daily series at the mouths, event tables, result tables of the main run, the
numbers behind the figures listed above, and the land border of Türkiye from Natural Earth.

Not included, with reasons:

- HydroSHEDS geometry and attribute tables (upland area, long-term discharge, downstream links) are not redistributed under
  their licence. Reaches are identified by `HYRIV_ID`; join attributes from your own copy
  (`tools/prepare_workspace.py --hydrorivers`). Columns derived from those attributes (for example the degree of regulation) are
  left out for the same reason. Mouth coordinates (ends of the mouth reaches) are given.
- GESLA gauge series (licence terms of the contributors).
- DSİ discharge records, any file from which a daily series could be rebuilt, and statistics of single gauges: the source states no terms of
  use.
- Raw third-party grids and archives (size and licence).
- Bootstrap and null replicate caches (size; regenerated by drivers 79 and 80 with the stated seeds).
- Later steps of the analysis (joint return periods on one event set, null calibration, excess by lag, gauge check) and the figures and
  tables drawn from them.
- Figures, manuscript files, manuscript-building scripts, superseded results and script versions, and run logs.

Limits of reproducibility: many scripts read third-party downloads, files of the reconstruction run or provenance records that
are not part of the repository, so they are released for inspection and need those inputs to run. Several figure and table scripts check the SHA-256 of their input tables against the original files and stop when given the
released copies, which differ by the removed HydroSHEDS columns and neutralised names. Hashes recorded inside
`_meta.json` files refer to the files as they were at run time, before folder names and notes were neutralised for this
release. Comments in the code refer to internal design documents that are not included.

The largest released file is `data/series/p2_mouth_series_v2.npz` (36 MB): the reconstructed discharge and the water level series that every
analysis reads.

## Licence

Code: MIT (`LICENSE`). Data: CC BY 4.0 with the third-party attributions in `LICENSE-DATA.md`. The border file in `data/basemap/` is
public domain material of Natural Earth.
