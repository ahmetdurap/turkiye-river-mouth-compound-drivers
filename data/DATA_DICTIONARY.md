# Data dictionary

Units are SI unless stated. Dates are calendar days (UTC) in the form YYYY-MM-DD. Missing values are empty fields or NaN.
HydroSHEDS attributes (upland area, long-term discharge, next downstream reach) are not included; join them by `HYRIV_ID`
from HydroRIVERS v1.0 (`HydroRIVERS_v10_eu`, fields `UPLAND_SKM`, `DIS_AV_CMS`, `NEXT_DOWN`), for example with
`python tools/prepare_workspace.py --hydrorivers <path to HydroRIVERS_v10_eu.dbf>`.

## Symbols and column names

The article writes E for the excess ratio against the seasonal null N1, E_N3 for the ratio against the within-year null N3 (shift
within the water year) and E_N3b for the ratio against N3b (swap of half-months). The column names of the tables were kept as the scripts write them:

| name in files | symbol |
|---|---|
| `E`, `E_pooled`, `E_N1` | E |
| `E_storm`, `E_storm_N3`, `E_storm_pooled`, `pooled_E_storm`, `logE_storm` (with `y_` or `res_` before it) | E_N3 (`log`: its natural logarithm) |
| `E_storm_N3b`, `E_storm_b_pooled` | E_N3b |

## Discharge (`data/discharge/`)

Daily mean discharge at the river mouths in m3/s, reconstructed by routing runoff on the HydroRIVERS network.
**Naturalised: no reservoirs, no lake storage.** First column `date`; the other 77 column names are `HYRIV_ID` (set A, B and C flags in the mouth table).

| file | member | days |
|---|---|---|
| `discharge_merra2_1980_2024.csv.gz` | MERRA-2 runoff (primary) | 16,437 rows (1980-01-01 to 2024-12-31); values from 1980-12-31, the first 365 days are empty |
| `discharge_era5_member.csv.gz` | ERA5 forced member | 10,075 (1996-12-31 to 2024-07-31) |
| `sample_discharge_merra2_2000_01.csv` | MERRA-2, readable sample | January 2000 |

## Water level (`data/water_level/`)

Derived from the Copernicus GTSM v3 product (CC BY 4.0; see LICENSE-DATA.md). Values in metres. The full daily series at
the mouths are arrays `S_p1` (daily maximum surge) and `TWLd_p1` (daily maximum total water level with the annual mean-level
term replaced by its reference) in the series file; the files below are sample years and supporting series.

| file | content |
|---|---|
| `sample_surge_dmax_2000.csv`, `sample_twld_dmax_2000.csv` | year 2000 of `S_p1` and `TWLd_p1`; columns `date`, then `HYRIV_ID` (m) |
| `level_term_by_water_year.csv` | `water_year` (1 September to 31 August, labelled by starting year), `hyriv`, `station_index`, `level_term_m` (annual mean-level term L_y), `reference_level_m` (L_ref) |
| `tide_predictions_paired_stations.npz` | `station_index`, `lon`, `lat`, `sea`, `dates`, `tide_dmax_utide_plain` and `tide_dmax` (daily maximum predicted tide, days x stations, m), `coef_mean` (m). Two P2 stations (6475, 27606) have no tide prediction |

## Events (`data/events/`), configuration S00, set A

| file | columns |
|---|---|
| `cluster_peaks_S00.csv` | `hyriv`; `variable` (Q, S or TWLd); `peak_date`; `peak_value` (m3/s for Q, m for S and TWLd); `threshold` (same unit). Discharge peaks are listed once |
| `joint_events_S00.csv` | `hyriv`; `pair` (Q_S or Q_TWLd); `date_level_peak`; `date_discharge_peak`; `lag_days` (discharge day minus level day); `level_peak_m`; `discharge_peak_m3s` |
| `conditional_samples_S00.csv` | `hyriv`; `pair`; `sample` (S_H: level peak with the discharge maximum in days -3 to +10; S_Q: discharge peak with the level maximum in days -10 to +3); `peak_date`; `own_peak_value`; `other_window_max` |

## Series file (`data/series/p2_mouth_series_v2.npz`)

Compressed NumPy archive, plain arrays (load with `allow_pickle=False`). Rows are days (16,437); mouth columns follow `hyriv` (77).

| array | shape | type | meaning |
|---|---|---|---|
| `meta` | scalar | U | JSON text: provenance and settings |
| `dates` | 16437 | datetime64[D] | day |
| `calendar_year` | 16437 | int16 | index or label array used by the drivers (name as written by script 71) |
| `month` | 16437 | int8 | index or label array used by the drivers (name as written by script 71) |
| `day` | 16437 | int8 | index or label array used by the drivers (name as written by script 71) |
| `doy` | 16437 | int16 | index or label array used by the drivers (name as written by script 71) |
| `water_year` | 16437 | int16 | index or label array used by the drivers (name as written by script 71) |
| `wy_day` | 16437 | int16 | index or label array used by the drivers (name as written by script 71) |
| `is_feb29` | 16437 | bool | index or label array used by the drivers (name as written by script 71) |
| `w1` | 16437 | bool | day is in window W1 |
| `w2` | 16437 | bool | day is in window W2 |
| `hyriv` | 77 | int64 | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `p1_outlet_row` | 77 | int32 | index or label array used by the drivers (name as written by script 71) |
| `river_basin_name` | 77 | U | basin name of the outlet (empty for unnamed outlets) |
| `sea_r2` | 77 | U | index or label array used by the drivers (name as written by script 71) |
| `sea_dao` | 77 | U | index or label array used by the drivers (name as written by script 71) |
| `upland_km2` | 77 | float64 | blank (NaN): HydroSHEDS attribute, join by HYRIV_ID |
| `in_turkiye` | 77 | bool | 1 if the mouth is in Türkiye |
| `set_a_pre_g1` | 77 | bool | index or label array used by the drivers (name as written by script 71) |
| `set_b` | 77 | bool | index or label array used by the drivers (name as written by script 71) |
| `set_c` | 77 | bool | index or label array used by the drivers (name as written by script 71) |
| `dam_flag` | 77 | bool | 1 if a regulating reservoir is upstream |
| `incomplete_basin_flag` | 77 | bool | 1 if part of the catchment is outside the routed domain |
| `lagoon_flag_pre_g1` | 77 | bool | lagoon flag from the automatic screen |
| `distant_pairing_flag` | 77 | bool | 1 if the pairing is distant |
| `glofas_paired` | 77 | bool | 1 if a GloFAS cell is paired |
| `glofas_npy_row` | 77 | int64 | row in the GloFAS extraction (-1 none) |
| `p1_station` | 77 | int32 | index of the primary paired GTSM station (P1) |
| `p2_station` | 77 | int32 | second pairing (P2) station index |
| `p1_tide_available` | 77 | bool | 1 if tide predictions exist at P1 |
| `p2_tide_available` | 77 | bool | 1 if tide predictions exist at P2 |
| `p3_station_list` | 522 | int32 | index or label array used by the drivers (name as written by script 71) |
| `p3_station_ptr` | 78 | int32 | index or label array used by the drivers (name as written by script 71) |
| `m2_cell_i` | 77 | int32 | index or label array used by the drivers (name as written by script 71) |
| `m2_cell_j` | 77 | int32 | index or label array used by the drivers (name as written by script 71) |
| `block_set_c` | 77 | int16 | coastal block number within the named set |
| `block_set_b` | 77 | int16 | coastal block number within the named set |
| `block_set_a_pre_g1` | 77 | int16 | coastal block number within the named set |
| `Q_merra2` | 16437x77 | float32 | discharge, MERRA-2 member (m3/s) |
| `Q_era5` | 16437x77 | float32 | discharge, ERA5 member (m3/s) |
| `Q_glofas` | 16437x77 | float32 | GloFAS v4 discharge at the paired cell (m3/s; CEMS licence) |
| `detected_dates` | 2 | U | record of the values removed by the spike screen |
| `detected_day_index` | 2 | int32 | record of the values removed by the spike screen |
| `screen_date_mask` | 16437 | bool | days removed by the spike screen |
| `det_variable` | 24 | U | record of the values removed by the spike screen |
| `det_station` | 24 | int32 | record of the values removed by the spike screen |
| `det_date` | 24 | U | record of the values removed by the spike screen |
| `det_value_m` | 24 | float32 | record of the values removed by the spike screen |
| `det_p99_m` | 24 | float32 | record of the values removed by the spike screen |
| `det_prev_m` | 24 | float32 | record of the values removed by the spike screen |
| `det_next_m` | 24 | float32 | record of the values removed by the spike screen |
| `level_years` | 44 | int16 | water years of the level term |
| `level_year_convention` | scalar | U | index or label array used by the drivers (name as written by script 71) |
| `level_row_of_day` | 16437 | int16 | index or label array used by the drivers (name as written by script 71) |
| `level_station_index` | 381 | int32 | stations of the level term (381) |
| `level_term_plain_m` | 44x381 | float32 | annual mean-level term or its reference (m) |
| `level_term_corr_m` | 44x381 | float32 | annual mean-level term or its reference (m) |
| `level_ref_plain_m` | 381 | float32 | annual mean-level term or its reference (m) |
| `level_ref_corr_m` | 381 | float32 | annual mean-level term or its reference (m) |
| `L_p1_plain_m` | 44x77 | float32 | annual mean-level term or its reference (m) |
| `Lref_p1_plain_m` | 77 | float32 | annual mean-level term or its reference (m) |
| `L_p2_plain_m` | 44x77 | float32 | annual mean-level term or its reference (m) |
| `Lref_p2_plain_m` | 77 | float32 | annual mean-level term or its reference (m) |
| `S_p1` | 16437x77 | float32 | daily maximum surge, pairing p1 (m) |
| `S_p1_stationonly_on_detected` | 2x77 | float32 | daily maximum surge, pairing p1, station-only values on screened days (m) |
| `S_p1_stationonly_flag` | 2x77 | bool | daily maximum surge, pairing p1, flag of those values (m) |
| `TWL_p1` | 16437x77 | float32 | daily maximum total water level, pairing p1 (m) |
| `TWL_p1_stationonly_on_detected` | 2x77 | float32 | daily maximum total water level, pairing p1, station-only values on screened days (m) |
| `TWL_p1_stationonly_flag` | 2x77 | bool | daily maximum total water level, pairing p1, flag of those values (m) |
| `TWLd_p1` | 16437x77 | float32 | detrended total water level, pairing p1 (m) |
| `TWLd_p1_stationonly_on_detected` | 2x77 | float32 | detrended total water level, pairing p1, station-only values on screened days (m) |
| `TWLd_p1_stationonly_flag` | 2x77 | bool | detrended total water level, pairing p1, flag of those values (m) |
| `ST_p1` | 16437x77 | float32 | surge plus tide level, pairing p1 (m) |
| `ST_p1_stationonly_on_detected` | 2x77 | float32 | surge plus tide level, pairing p1, station-only values on screened days (m) |
| `ST_p1_stationonly_flag` | 2x77 | bool | surge plus tide level, pairing p1, flag of those values (m) |
| `STcorr_p1` | 16437x77 | float32 | corrected surge plus tide level, pairing p1 (m) |
| `STcorr_p1_stationonly_on_detected` | 2x77 | float32 | corrected surge plus tide level, pairing p1, station-only values on screened days (m) |
| `STcorr_p1_stationonly_flag` | 2x77 | bool | corrected surge plus tide level, pairing p1, flag of those values (m) |
| `S_p2` | 16437x77 | float32 | daily maximum surge, pairing p2 (m) |
| `S_p2_stationonly_on_detected` | 2x77 | float32 | daily maximum surge, pairing p2, station-only values on screened days (m) |
| `S_p2_stationonly_flag` | 2x77 | bool | daily maximum surge, pairing p2, flag of those values (m) |
| `TWLd_p2` | 16437x77 | float32 | detrended total water level, pairing p2 (m) |
| `TWLd_p2_stationonly_on_detected` | 2x77 | float32 | detrended total water level, pairing p2, station-only values on screened days (m) |
| `TWLd_p2_stationonly_flag` | 2x77 | bool | detrended total water level, pairing p2, flag of those values (m) |
| `S_p3` | 16437x77 | float32 | daily maximum surge, pairing p3 (m) |
| `S_p3_stationonly_on_detected` | 2x77 | float32 | daily maximum surge, pairing p3, station-only values on screened days (m) |
| `S_p3_stationonly_flag` | 2x77 | bool | daily maximum surge, pairing p3, flag of those values (m) |
| `TWLd_p3` | 16437x77 | float32 | detrended total water level, pairing p3 (m) |
| `TWLd_p3_stationonly_on_detected` | 2x77 | float32 | detrended total water level, pairing p3, station-only values on screened days (m) |
| `TWLd_p3_stationonly_flag` | 2x77 | bool | detrended total water level, pairing p3, flag of those values (m) |

`data/results/supplement/out/r6_lag_bootstrap_reps.npz` holds the bootstrap replicates of the lag statistics.

## Base map (`data/basemap/`)

`turkiye_land_border_naturalearth_10m.geojson`: land border of Türkiye as drawn in the maps. GeoJSON feature collection with 8 features (lines of
one or several parts, 1,020 vertices), longitude and latitude in degrees (WGS 84). Properties: `FID_ne_10m` (feature number of the source),
`adm0_a3_l` and `adm0_a3_r` (country codes on the left and right side of the line: TUR with GRC, BGR, GEO, ARM, AZE, IRN, IRQ and SYR). The
members `source`, `version`, `licence` and `content` at the top of the file name the source: Natural Earth, 1:10 million, Admin 0 boundary lines
(land), version 3.0.0, public domain. The coordinates are those of the source. In the maps of the article the features are joined into two
lines whose four ends are fitted to the coastline of the map.

## Tables (`data/mouths/`, `data/results/`)

Each CSV is listed with its columns. `_meta.json` files beside a table record settings, input hashes (of the original,
uncleaned files) and further column notes. `tables_IJC/figvalues` and `supplement/tables/figvalues` hold the numbers drawn in the figures and
printed in the tables in long form (typical columns: `panel`, `element`, `hyriv`, `value`, `lo`, `hi`, `unit`, `source`).

### `data/mouths/river_mouths.csv` (77 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `river_basin_name` | basin name of the outlet (empty for unnamed outlets) |
| `display_name` | name used in figures and tables |
| `lon_mouth` | longitude of the downstream end of the mouth reach (degrees east) |
| `lat_mouth` | latitude of the downstream end of the mouth reach (degrees north) |
| `in_turkiye` | 1 if the mouth is in Türkiye |
| `set_A` | 1 if in set A (primary set, 59 mouths) |
| `set_B` | 1 if in set B (all Turkish sea mouths) |
| `set_C` | 1 if in set C (all sea-like outlets) |
| `set_A_exclusion_reason` | why a mouth is not in set A |
| `set_a_sens_lagoon_excluded` | 1 if in set A of the lagoon sensitivity variant |
| `lagoon_sens_excluded_from_set_a` | 1 for the mouths removed from set A in that variant |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `sea_alternative_label` | second sea labelling rule, for comparison |
| `alternative_label_point_km` | distance to the reference point of the second rule (km) |
| `sea_labels_agree` | 1 if both labelling rules agree |
| `complete_basin` | 1 if the whole catchment is inside the routed domain |
| `incomplete_basin_flag` | 1 if part of the catchment is outside the routed domain |
| `dam_flag` | 1 if a regulating reservoir is upstream |
| `lake_on_stem_flag_set_A` | lake on the main stem (set A), from Table S2 |
| `dam_down` | dam near the downstream end |
| `in_reservoir` | mouth reach inside a reservoir |
| `dams_ge_0p3_up_n` | number of upstream dams with capacity of at least 0.3 km3 (GDW) |
| `dams_ge_0p3_up_max_km3` | largest such capacity (km3) |
| `dam_flag_bbox_rule` | dam flag from the bounding-box rule |
| `reservoirs_up_n` | upstream reservoirs (GDW), count |
| `reservoirs_up_no_capacity_n` | of which without stated capacity |
| `reservoir_capacity_up_km3` | total upstream reservoir capacity (km3, GDW) |
| `lagoon_flag_pre_g1` | lagoon flag from the automatic screen |
| `lagoon_candidate_p1c` | lagoon candidate after the mask screen |
| `lagoon_decision_g1` | final lagoon decision |
| `glofas_paired` | 1 if a GloFAS cell is paired |
| `glofas_npy_row` | row in the GloFAS extraction (-1 none) |
| `glofas_cell_i` | GloFAS cell index i |
| `glofas_cell_j` | GloFAS cell index j |
| `glofas_cell_lat` | latitude of the GloFAS cell |
| `glofas_cell_lon` | longitude of the GloFAS cell |
| `glofas_uparea_km2` | upstream area of the GloFAS cell (km2, GloFAS auxiliary field) |
| `glofas_dist_km` | distance mouth to GloFAS cell (km) |
| `glofas_relaxed` | 1 if the relaxed pairing rule was used |
| `wb_mouth_open_sea_km` | distance to open sea on the water mask (km) |
| `gtsm_n_within_25km` | GTSM stations within 25 km |
| `gtsm_n_qualifying_within_25km` | qualifying GTSM stations within 25 km |
| `p1_station` | index of the primary paired GTSM station (P1) |
| `p1_station_nc_id` | station id in the GTSM netCDF files |
| `p1_lon` | longitude of P1 |
| `p1_lat` | latitude of P1 |
| `p1_km` | distance mouth to P1 (km) |
| `p1_water_path_km` | distance over water (km) |
| `p1_sea_r2` | sea label of P1 |
| `p1_tide_available` | 1 if tide predictions exist at P1 |
| `p2_station` | second pairing (P2) station index |
| `p2_station_nc_id` | station id in the GTSM netCDF files |
| `p2_km` | distance (km) |
| `p2_water_path_km` | distance over water (km) |
| `p2_sea_r2` | sea label of P2 |
| `p2_tide_available` | 1 if tide predictions exist at P2 |
| `p3_maxsurge_station` | third pairing (largest surge) station index |
| `p3_maxsurge_km` | distance (km) |
| `p3_maxsurge_surge_p99_m` | 99th percentile surge at that station (m) |
| `p3_maxsurge_share_days` | share of days on which it is the largest |
| `p3_qualifying_stations` | station indices of the third pairing |
| `distant_pairing_flag` | 1 if the pairing is distant |
| `raw_nearest_station` | nearest station before the water-body rule |
| `raw_nearest_km` | its distance (km) |
| `raw_nearest_qualifies` | 1 if it passes the water-body rule |
| `coastal_block_set_A` | coastal block of the mouth (set A) |

### `data/results/supplement/out/f_figS02_values_v2.csv` (59 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `glofas_paired` | 1 if a GloFAS cell is paired |
| `ratio_raw_w1` | value named `ratio_raw_w1`, as written by the producing script |
| `ratio_merra2_w1` | value named `ratio_merra2_w1`, as written by the producing script |
| `ratio_era5_w2` | value named `ratio_era5_w2`, as written by the producing script |
| `ratio_glofas_w2` | value named `ratio_glofas_w2`, as written by the producing script |
| `q95_over_mean_raw` | value named `q95_over_mean_raw`, as written by the producing script |
| `q95_over_mean_merra2` | value named `q95_over_mean_merra2`, as written by the producing script |
| `q95_over_mean_era5` | value named `q95_over_mean_era5`, as written by the producing script |
| `overlap_raw_vs_merra2_w1` | value named `overlap_raw_vs_merra2_w1`, as written by the producing script |
| `overlap_era5_vs_merra2_w2` | value named `overlap_era5_vs_merra2_w2`, as written by the producing script |
| `overlap_glofas_vs_merra2_w2` | value named `overlap_glofas_vs_merra2_w2`, as written by the producing script |
| `sen_amax_merra2_pct_decade_w2` | value named `sen_amax_merra2_pct_decade_w2`, as written by the producing script |
| `sen_amax_era5_pct_decade_w2` | value named `sen_amax_era5_pct_decade_w2`, as written by the producing script |
| `trend_sign_agree` | flag or decision (1/0 or True/False) for the named test or rule |

### `data/results/supplement/out/r1_chain_check.csv` (59 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `NJ_chain` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `lc_chain` | common lag or search lag between the drivers (days) |
| `tau_adj_lc_chain` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `n_H` | count of the named items |
| `n_Q` | count of the named items |
| `NJ_table` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `lc_table` | common lag or search lag between the drivers (days) |
| `tau_adj_lc_table` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `N1_mean_table` | value named `N1_mean_table`, as written by the producing script |
| `E_table` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |

### `data/results/supplement/out/r2_lag_curves_S00.csv` (1239 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `lag` | lag in days (discharge peak day minus level peak day) |
| `tau_raw` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_adj` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |

### `data/results/supplement/out/r2_lag_estimators_S00.csv` (59 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `name` | value named `name`, as written by the producing script |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `block` | coastal block label |
| `dam_flag` | 1 if a regulating reservoir is upstream |
| `glofas_paired` | 1 if a GloFAS cell is paired |
| `p1_station` | index of the primary paired GTSM station (P1) |
| `c_m3_p10` | catchment share of soil class m3_p10 (0 to 1) |
| `c_m10_p10` | catchment share of soil class m10_p10 (0 to 1) |
| `c_m5_p5` | catchment share of soil class m5_p5 (0 to 1) |
| `c_m3_p3` | catchment share of soil class m3_p3 (0 to 1) |
| `c_m10_p3` | catchment share of soil class m10_p3 (0 to 1) |
| `lstar_m10_p10` | common lag or search lag between the drivers (days) |
| `lstar_m3_p10` | common lag or search lag between the drivers (days) |
| `peak_lag_median` | value named `peak_lag_median`, as written by the producing script (median) |
| `peak_lag_mean` | value named `peak_lag_mean`, as written by the producing script |
| `peak_share_pos` | value named `peak_share_pos`, as written by the producing script |
| `peak_share_0` | value named `peak_share_0`, as written by the producing script |
| `peak_share_neg` | value named `peak_share_neg`, as written by the producing script |
| `NJ` | number of joint events (one-to-one matching) |
| `lc_published` | common lag or search lag between the drivers (days) |
| `lc_unrounded` | common lag or search lag between the drivers (days) |

### `data/results/supplement/out/r2_lag_synthetic.csv` (20 rows)

| column | description |
|---|---|
| `k_true` | value named `k_true`, as written by the producing script |
| `recession_d` | value named `recession_d`, as written by the producing script [days] |
| `c_m3_p10` | catchment share of soil class m3_p10 (0 to 1) |
| `c_m10_p10` | catchment share of soil class m10_p10 (0 to 1) |
| `c_m5_p5` | catchment share of soil class m5_p5 (0 to 1) |
| `lstar` | common lag or search lag between the drivers (days) |
| `peak_lag_median` | value named `peak_lag_median`, as written by the producing script (median) |
| `peak_lag_mean` | value named `peak_lag_mean`, as written by the producing script |
| `NJ` | number of joint events (one-to-one matching) |

### `data/results/supplement/out/r3_absolute_joint_frequencies.csv` (59 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `NJ` | number of joint events (one-to-one matching) |
| `NJ_per_wy` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `N1_mean_per_wy` | value named `N1_mean_per_wy`, as written by the producing script |
| `E` | excess ratio of joint events against the seasonal null |
| `n_same_day` | count of the named items |
| `n_within_1d` | count of the named items |
| `n_within_3d` | count of the named items |
| `n_Q_after_4_to_10d` | count of the named items |
| `n_Q_before` | count of the named items |
| `n_H_clusters` | cluster peaks of the coastal level |
| `n_Q_clusters` | cluster peaks of discharge |

### `data/results/supplement/out/r3_pooled_E_subsets.csv` (25 rows)

| column | description |
|---|---|
| `subset` | value named `subset`, as written by the producing script |
| `scope` | sea or all seas |
| `n_mouths` | number of mouths |
| `E_pooled` | excess ratio of joint events against the seasonal null; pooled value |
| `E_lo` | excess ratio of joint events against the seasonal null; lower limit of the 95 percent interval |
| `E_hi` | excess ratio of joint events against the seasonal null; upper limit of the 95 percent interval |
| `band_above_1` | value named `band_above_1`, as written by the producing script |

### `data/results/supplement/out/r3_rotation_leave_one_block_out.csv` (39 rows)

| column | description |
|---|---|
| `dropped_block` | value named `dropped_block`, as written by the producing script |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `logE_block` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `p_rotation` | test statistic or p-value of the named test |
| `stat` | value named `stat`, as written by the producing script |
| `n_blocks` | number of coastal blocks |

### `data/results/supplement/out/r3_subperiod_E.csv` (10 rows)

| column | description |
|---|---|
| `scope` | sea or all seas |
| `period` | value named `period`, as written by the producing script |
| `n_mouths` | number of mouths |
| `E_pooled` | excess ratio of joint events against the seasonal null; pooled value |
| `NJ_per_wy` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `null_per_wy` | value named `null_per_wy`, as written by the producing script |

### `data/results/supplement/out/r6_lag_bootstrap_bands.csv` (59 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `name` | value named `name`, as written by the producing script |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `block` | coastal block label |
| `dam_flag` | 1 if a regulating reservoir is upstream |
| `glofas_paired` | 1 if a GloFAS cell is paired |
| `p1_station` | index of the primary paired GTSM station (P1) |
| `peak_lag_median_lo` | value named `peak_lag_median_lo`, as written by the producing script (lower limit of the 95 percent interval) |
| `peak_lag_median_hi` | value named `peak_lag_median_hi`, as written by the producing script (upper limit of the 95 percent interval) |
| `peak_lag_median_boot_median` | value named `peak_lag_median_boot_median`, as written by the producing script (median) |
| `peak_lag_mean_lo` | value named `peak_lag_mean_lo`, as written by the producing script (lower limit of the 95 percent interval) |
| `peak_lag_mean_hi` | value named `peak_lag_mean_hi`, as written by the producing script (upper limit of the 95 percent interval) |
| `peak_lag_mean_boot_median` | value named `peak_lag_mean_boot_median`, as written by the producing script (median) |
| `c_m10_p10_lo` | catchment share of soil class m10_p10_lo (0 to 1) (lower limit of the 95 percent interval) |
| `c_m10_p10_hi` | catchment share of soil class m10_p10_hi (0 to 1) (upper limit of the 95 percent interval) |
| `c_m10_p10_boot_median` | catchment share of soil class m10_p10_boot_median (0 to 1) (median) |
| `c_m3_p10_lo` | catchment share of soil class m3_p10_lo (0 to 1) (lower limit of the 95 percent interval) |
| `c_m3_p10_hi` | catchment share of soil class m3_p10_hi (0 to 1) (upper limit of the 95 percent interval) |
| `c_m3_p10_boot_median` | catchment share of soil class m3_p10_boot_median (0 to 1) (median) |

### `data/results/supplement/out/r7_surge_climatology.csv` (96 rows)

| column | description |
|---|---|
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `variable` | value named `variable`, as written by the producing script |
| `month` | value named `month`, as written by the producing script |
| `mean_dmax_cm` | value named `mean_dmax_cm`, as written by the producing script [cm] |
| `share_days_above_p95` | value named `share_days_above_p95`, as written by the producing script |
| `all_year_share` | value named `all_year_share`, as written by the producing script |
| `n_mouths` | number of mouths |

### `data/results/supplement/out/r7_surge_events_by_month.csv` (48 rows)

| column | description |
|---|---|
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `month` | value named `month`, as written by the producing script |
| `n_events` | count of the named items |
| `n_joint` | count of the named items |
| `mean_value_cm` | value named `mean_value_cm`, as written by the producing script [cm] |
| `joint_share` | value named `joint_share`, as written by the producing script |

### `data/results/tables/p2_catchment_soil_v1.csv` (77 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `river_basin_name` | basin name of the outlet (empty for unnamed outlets) |
| `sea_r2` | value named `sea_r2`, as written by the producing script |
| `set_a` | value named `set_a`, as written by the producing script |
| `set_b` | value named `set_b`, as written by the producing script |
| `set_c` | value named `set_c`, as written by the producing script |
| `in_turkiye` | 1 if the mouth is in Türkiye |
| `complete_basin` | 1 if the whole catchment is inside the routed domain |
| `lon_mouth` | longitude of the downstream end of the mouth reach (degrees east) |
| `lat_mouth` | latitude of the downstream end of the mouth reach (degrees north) |
| `anchor_rule` | value named `anchor_rule`, as written by the producing script |
| `anchor_units` | value named `anchor_units`, as written by the producing script |
| `terminal_unit` | value named `terminal_unit`, as written by the producing script |
| `n_units` | count of the named items |
| `n_endo_skipped` | count of the named items |
| `n_added_lake_units` | count of the named items |
| `added_lake_units` | value named `added_lake_units`, as written by the producing script |
| `sub_area_sum_km2` | catchment delineation or soil raster diagnostic [km2] |
| `raster_area_km2` | catchment delineation or soil raster diagnostic [km2] |
| `reach_recall` | catchment delineation or soil raster diagnostic |
| `reach_commission` | catchment delineation or soil raster diagnostic |
| `reach_commission_raw` | catchment delineation or soil raster diagnostic |
| `reach_unresolved_share` | catchment delineation or soil raster diagnostic |
| `gated` | value named `gated`, as written by the producing script |
| `gate_area_ok` | flag or decision (1/0 or True/False) for the named test or rule |
| `gate_recall_ok` | flag or decision (1/0 or True/False) for the named test or rule |
| `gate_commission_ok` | flag or decision (1/0 or True/False) for the named test or rule |
| `nodata_filled_share` | catchment delineation or soil raster diagnostic |
| `speckle_reassigned_share` | catchment delineation or soil raster diagnostic |
| `cleaning_flag` | flag or decision (1/0 or True/False) for the named test or rule |
| `lake_share` | catchment delineation or soil raster diagnostic |
| `nonsoil_share` | catchment delineation or soil raster diagnostic |
| `soil_area_km2` | catchment delineation or soil raster diagnostic [km2] |
| `c_d_shallow` | catchment share of soil class d_shallow (0 to 1) |
| `c_d_impeded` | catchment share of soil class d_impeded (0 to 1) |
| `c_dry` | catchment share of soil class dry (0 to 1) |
| `c_other_soil` | catchment share of soil class other_soil (0 to 1) |
| `c_lake` | catchment share of soil class lake (0 to 1) |
| `c_non_soil` | catchment share of soil class non_soil (0 to 1) |
| `f_D` | catchment fraction D: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_dry` | catchment fraction dry: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_shallow` | catchment fraction shallow: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_D_impeded` | catchment fraction D_impeded: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_other` | catchment fraction other: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `dominant_group` | catchment delineation or soil raster diagnostic |
| `dominant_share` | catchment delineation or soil raster diagnostic |
| `f_D_uncleaned` | catchment fraction D_uncleaned: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_dry_uncleaned` | catchment fraction dry_uncleaned: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_shallow_uncleaned` | catchment fraction shallow_uncleaned: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `uncleaned_nodata_share` | value named `uncleaned_nodata_share`, as written by the producing script |
| `f_D_reach` | catchment fraction D_reach: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_dry_reach` | catchment fraction dry_reach: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_shallow_reach` | catchment fraction shallow_reach: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `n_reaches_up_box` | count of the named items |
| `reach_catch_up_box_km2` | catchment delineation or soil raster diagnostic [km2] |
| `g_acrisols` | share of the catchment in FAO soil group acrisols (0 to 1) |
| `g_andosols` | share of the catchment in FAO soil group andosols (0 to 1) |
| `g_arenosols` | share of the catchment in FAO soil group arenosols (0 to 1) |
| `g_cambisols` | share of the catchment in FAO soil group cambisols (0 to 1) |
| `g_chernozems` | share of the catchment in FAO soil group chernozems (0 to 1) |
| `g_ferralsols` | share of the catchment in FAO soil group ferralsols (0 to 1) |
| `g_fluvisols` | share of the catchment in FAO soil group fluvisols (0 to 1) |
| `g_glaciers` | share of the catchment in FAO soil group glaciers (0 to 1) |
| `g_gleysols` | share of the catchment in FAO soil group gleysols (0 to 1) |
| `g_greyzems` | share of the catchment in FAO soil group greyzems (0 to 1) |
| `g_histosols` | share of the catchment in FAO soil group histosols (0 to 1) |
| `g_kastanozems` | share of the catchment in FAO soil group kastanozems (0 to 1) |
| `g_lithosols` | share of the catchment in FAO soil group lithosols (0 to 1) |
| `g_luvisols` | share of the catchment in FAO soil group luvisols (0 to 1) |
| `g_nitosols` | share of the catchment in FAO soil group nitosols (0 to 1) |
| `g_phaeozems` | share of the catchment in FAO soil group phaeozems (0 to 1) |
| `g_planosols` | share of the catchment in FAO soil group planosols (0 to 1) |
| `g_podzols` | share of the catchment in FAO soil group podzols (0 to 1) |
| `g_podzoluvisols` | share of the catchment in FAO soil group podzoluvisols (0 to 1) |
| `g_rankers` | share of the catchment in FAO soil group rankers (0 to 1) |
| `g_regosols` | share of the catchment in FAO soil group regosols (0 to 1) |
| `g_rendzinas` | share of the catchment in FAO soil group rendzinas (0 to 1) |
| `g_rock_debris` | share of the catchment in FAO soil group rock_debris (0 to 1) |
| `g_salt_flats` | share of the catchment in FAO soil group salt_flats (0 to 1) |
| `g_solonchaks` | share of the catchment in FAO soil group solonchaks (0 to 1) |
| `g_solonetz` | share of the catchment in FAO soil group solonetz (0 to 1) |
| `g_vertisols` | share of the catchment in FAO soil group vertisols (0 to 1) |
| `g_water_bodies` | share of the catchment in FAO soil group water_bodies (0 to 1) |
| `g_xerosols` | share of the catchment in FAO soil group xerosols (0 to 1) |
| `g_yermosols` | share of the catchment in FAO soil group yermosols (0 to 1) |
| `f_fine_era5` | catchment fraction fine_era5: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `era5_valid_share` | value named `era5_valid_share`, as written by the producing script |
| `era5_changed_2023_share` | value named `era5_changed_2023_share`, as written by the producing script |
| `slope_mean_deg` | trend slope; the unit is part of the name [degrees] |
| `gebco_cover_share` | value named `gebco_cover_share`, as written by the producing script |
| `gebco_land_share` | value named `gebco_land_share`, as written by the producing script |
| `flags` | value named `flags`, as written by the producing script |

### `data/results/tables/p2_dependence_field_v1.csv` (2520 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `scope` | sea or all seas |
| `null` | value named `null`, as written by the producing script |
| `statistic` | statistic of the row: in p2_sensitivity_v1.csv a sea summary of the materiality rule of spec 4.8 (pooled_E, pooled_tau_adj, bh_share_N1, pooled_E_storm, bh_share_N3 in P2; median_A_null in P3; OPEN_DEFAULTS sensitivity_statistics); in p2_dependence_field_v1.csv the field-tested statistic |
| `bh_global` | flag or decision (1/0 or True/False) for the named test or rule |
| `K_obs` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `K_null_median` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant (median) |
| `p_field_count` | test statistic or p-value of the named test |
| `p_min_obs` | test statistic or p-value of the named test |
| `p_walker_ensemble` | test statistic or p-value of the named test |
| `p_walker_analytic` | test statistic or p-value of the named test |
| `wald_chi2` | test statistic or p-value of the named test |
| `wald_df` | test statistic or p-value of the named test |
| `wald_p` | test statistic or p-value of the named test (p-value or probability level) |
| `c_BS_AE` | catchment share of soil class BS_AE (0 to 1) |
| `c_BS_AE_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_BS_AE |
| `c_BS_AE_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_BS_AE |
| `c_BS_MED` | catchment share of soil class BS_MED (0 to 1) |
| `c_BS_MED_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_BS_MED |
| `c_BS_MED_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_BS_MED |
| `c_AE_MED` | catchment share of soil class AE_MED (0 to 1) |
| `c_AE_MED_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_AE_MED |
| `c_AE_MED_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_AE_MED |
| `rotation_p` | value named `rotation_p`, as written by the producing script (p-value or probability level) |
| `n_rotations` | count of the named items |
| `p_field_count_midp` | test statistic or p-value of the named test |
| `p_field_count_rand` | test statistic or p-value of the named test |
| `p_walker_ensemble_midp` | test statistic or p-value of the named test |
| `p_walker_ensemble_rand` | test statistic or p-value of the named test |
| `walker_analytic_applicable` | value named `walker_analytic_applicable`, as written by the producing script |
| `m` | value named `m`, as written by the producing script |
| `B` | number of bootstrap, permutation or simulation replicates |
| `n_boot` | count of the named items |
| `rotation_exact` | value named `rotation_exact`, as written by the producing script |
| `n_blocks_rotation` | count of the named items |
| `c_BS_MAR` | catchment share of soil class BS_MAR (0 to 1) |
| `c_BS_MAR_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_BS_MAR |
| `c_BS_MAR_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_BS_MAR |
| `c_AE_MAR` | catchment share of soil class AE_MAR (0 to 1) |
| `c_AE_MAR_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_AE_MAR |
| `c_AE_MAR_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_AE_MAR |
| `c_MED_MAR` | catchment share of soil class MED_MAR (0 to 1) |
| `c_MED_MAR_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_MED_MAR |
| `c_MED_MAR_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of c_MED_MAR |

### `data/results/tables/p2_dependence_lag_v1.csv` (103 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `row_type` | kind of record in a multi-part table |
| `block` | coastal block label |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `lc_block` | common lag or search lag between the drivers (days) |
| `log_area_block` | value named `log_area_block`, as written by the producing script |
| `travel_time_d_block` | value named `travel_time_d_block`, as written by the producing script |
| `spearman_area` | correlation, explained variance or agreement statistic |
| `p_perm_area` | test statistic or p-value of the named test |
| `spearman_travel` | correlation, explained variance or agreement statistic |
| `p_perm_travel` | test statistic or p-value of the named test |
| `n_blocks` | number of coastal blocks |
| `B_perm` | number of bootstrap, permutation or simulation replicates |
| `hyriv` | HydroRIVERS id of the mouth |
| `lc_merra2` | common lag or search lag between the drivers (days) |
| `lc_merra2_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_merra2 |
| `lc_merra2_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_merra2 |
| `lc_era5` | common lag or search lag between the drivers (days) |
| `lc_era5_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_era5 |
| `lc_era5_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_era5 |
| `lc_glofas` | common lag or search lag between the drivers (days) |
| `lc_glofas_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_glofas |
| `lc_glofas_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_glofas |
| `lc_diff_merra2_glofas` | common lag or search lag between the drivers (days) |
| `lc_diff_merra2_glofas_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_diff_merra2_glofas |
| `lc_diff_merra2_glofas_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc_diff_merra2_glofas |
| `travel_time_source` | value named `travel_time_source`, as written by the producing script |

### `data/results/tables/p2_dependence_month_v1.csv` (300 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `scope` | sea or all seas |
| `month` | value named `month`, as written by the producing script |
| `NJ_obs` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `NJ_N1_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of NJ_N1 |
| `NJ_N1_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of NJ_N1 |
| `NJ_N1_median` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant (median) |

### `data/results/tables/p2_dependence_mouth_v1.csv` (3412 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `hyriv` | HydroRIVERS id of the mouth |
| `river_basin_name` | basin name of the outlet (empty for unnamed outlets) |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `block` | coastal block label |
| `dam_flag` | 1 if a regulating reservoir is upstream |
| `dor` | degree of regulation (capacity / annual flow); needs the HydroRIVERS join |
| `glofas_paired` | 1 if a GloFAS cell is paired |
| `n_days` | days used |
| `n_wy` | water years used |
| `p` | value named `p`, as written by the producing script |
| `u_Q` | discharge threshold (m3/s) |
| `u_H` | level threshold (m) |
| `n_H_clusters` | cluster peaks of the coastal level |
| `n_Q_clusters` | cluster peaks of discharge |
| `theta_Q` | extremal index of discharge exceedances |
| `theta_Q_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of theta_Q |
| `theta_Q_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of theta_Q |
| `NJ` | one-to-one joint events N_J(p) (spec 4.1) |
| `NSH` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `N1_mean` | mean joint count under the seasonal null |
| `N1_p` | local mid-p of T against N1 (spec 4.3) |
| `N1_bh` | Benjamini-Hochberg significant at alpha_FDR 0.10 (1) or not (0) |
| `N3_mean` | mean joint count under the within-year null N3 |
| `N3_p` | value named `N3_p`, as written by the producing script (p-value or probability level) |
| `N3_bh` | value named `N3_bh`, as written by the producing script (Benjamini-Hochberg decision or adjusted value) |
| `E` | excess ratio (N_obs + 0.5) / (mean N1 + 0.5) |
| `E_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E |
| `E_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E |
| `E_storm` | excess ratio E_N3, against the within-year null N3 |
| `E_storm_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E_N3 |
| `E_storm_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E_N3 |
| `E_interannual` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `lc` | centroid lag rounded (days, positive when Q follows H) |
| `lc_unrounded` | common lag or search lag between the drivers (days) |
| `lc_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc |
| `lc_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of lc |
| `lstar` | common lag or search lag between the drivers (days) |
| `tau_raw_lc` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_adj_lc` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_adj_lc_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of tau_adj_lc |
| `tau_adj_lc_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of tau_adj_lc |
| `tau_adj_N1_p` | local mid-p against the N1 null (spec 4.3) of tau_adj |
| `tau_wy_H` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_wy_Q` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_SH` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_SQ` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) |
| `tau_SH_N1_p` | local mid-p against the N1 null (spec 4.3) of tau_SH |
| `tau_SQ_N1_p` | local mid-p against the N1 null (spec 4.3) of tau_SQ |
| `CEP_QH` | conditional exceedance probability (QH) |
| `Pbase_all_Q` | base exceedance probability of Q (all days or month matched) |
| `Pbase_mon_Q` | base exceedance probability of Q (mon days or month matched) |
| `LMF_QH` | likelihood multiplication factor (QH); suffix N1/N3 p = p-value against that null |
| `LMF_QH_N1_p` | local mid-p against the N1 null (spec 4.3) of LMF_QH |
| `LMF_QH_N3_p` | local mid-p against the N3 null (spec 4.3) of LMF_QH |
| `CEP_HQ` | conditional exceedance probability (HQ) |
| `Pbase_all_H` | base exceedance probability of H (all days or month matched) |
| `Pbase_mon_H` | base exceedance probability of H (mon days or month matched) |
| `LMF_HQ` | likelihood multiplication factor (HQ); suffix N1/N3 p = p-value against that null |
| `LMF_HQ_N1_p` | local mid-p against the N1 null (spec 4.3) of LMF_HQ |
| `LMF_HQ_N3_p` | local mid-p against the N3 null (spec 4.3) of LMF_HQ |
| `chi_090_raw` | tail dependence measure chi at quantile 090 (percent/100), raw series |
| `chi_090_raw_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_090_raw |
| `chi_090_raw_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_090_raw |
| `chi_095_raw` | tail dependence measure chi at quantile 095 (percent/100), raw series |
| `chi_095_raw_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_095_raw |
| `chi_095_raw_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_095_raw |
| `chi_098_raw` | tail dependence measure chi at quantile 098 (percent/100), raw series |
| `chi_098_raw_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_098_raw |
| `chi_098_raw_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_098_raw |
| `chi_090_adj` | tail dependence measure chi at quantile 090 (percent/100), adj series |
| `chi_090_adj_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_090_adj |
| `chi_090_adj_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_090_adj |
| `chi_095_adj` | tail dependence measure chi at quantile 095 (percent/100), adj series |
| `chi_095_adj_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_095_adj |
| `chi_095_adj_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_095_adj |
| `chi_095_adj_N1_p` | local mid-p against the N1 null (spec 4.3) of chi_095_adj |
| `chi_098_adj` | tail dependence measure chi at quantile 098 (percent/100), adj series |
| `chi_098_adj_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_098_adj |
| `chi_098_adj_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chi_098_adj |
| `chibar_090_raw` | tail dependence measure chi-bar at quantile 090 (percent/100), raw series |
| `chibar_090_raw_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_090_raw |
| `chibar_090_raw_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_090_raw |
| `chibar_095_raw` | tail dependence measure chi-bar at quantile 095 (percent/100), raw series |
| `chibar_095_raw_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_095_raw |
| `chibar_095_raw_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_095_raw |
| `chibar_098_raw` | tail dependence measure chi-bar at quantile 098 (percent/100), raw series |
| `chibar_098_raw_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_098_raw |
| `chibar_098_raw_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_098_raw |
| `chibar_090_adj` | tail dependence measure chi-bar at quantile 090 (percent/100), adj series |
| `chibar_090_adj_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_090_adj |
| `chibar_090_adj_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_090_adj |
| `chibar_095_adj` | tail dependence measure chi-bar at quantile 095 (percent/100), adj series |
| `chibar_095_adj_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_095_adj |
| `chibar_095_adj_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_095_adj |
| `chibar_098_adj` | tail dependence measure chi-bar at quantile 098 (percent/100), adj series |
| `chibar_098_adj_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_098_adj |
| `chibar_098_adj_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of chibar_098_adj |
| `n_block_pairs` | count of the named items |
| `B_null_primary` | number of bootstrap, permutation or simulation replicates |
| `B_null_secondary` | number of bootstrap, permutation or simulation replicates |
| `B_boot` | number of bootstrap, permutation or simulation replicates |
| `screened` | flag or decision (1/0 or True/False) for the named test or rule |
| `rerun` | value named `rerun`, as written by the producing script |
| `dropped_reason` | value named `dropped_reason`, as written by the producing script |
| `null_primary_kind` | value named `null_primary_kind`, as written by the producing script |
| `null_storm_kind` | kind of the within-year null: N3 (shift) or N3b (swap of half-months) |

### `data/results/tables/p2_dependence_rq5_v1.csv` (3 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `row_type` | kind of record in a multi-part table |
| `comparison` | value named `comparison`, as written by the producing script |
| `kappa` | correlation, explained variance or agreement statistic |
| `kappa_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of kappa |
| `kappa_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of kappa |
| `spearman_logE` | correlation, explained variance or agreement statistic |
| `spearman_chi095` | correlation, explained variance or agreement statistic |
| `n_paired` | count of the named items |
| `delta_flagged_mean` | flag or decision (1/0 or True/False) for the named test or rule |
| `delta_unflagged_mean` | value named `delta_unflagged_mean`, as written by the producing script |
| `did_coef` | value named `did_coef`, as written by the producing script |
| `did_p_perm` | value named `did_p_perm`, as written by the producing script |
| `n_flagged` | count of the named items |
| `n_unflagged` | count of the named items |
| `strata` | value named `strata`, as written by the producing script |
| `B_kappa` | number of bootstrap, permutation or simulation replicates |
| `did_p_perm_two_sided` | value named `did_p_perm_two_sided`, as written by the producing script |
| `did_scheme` | value named `did_scheme`, as written by the producing script |
| `B_perm` | number of bootstrap, permutation or simulation replicates |

### `data/results/tables/p2_dependence_sea_v1.csv` (300 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `scope` | sea or all seas |
| `n_mouths` | number of mouths |
| `n_blocks` | number of coastal blocks |
| `n_eff` | count of the named items |
| `E_pooled` | excess ratio of joint events against the seasonal null; pooled value |
| `E_pooled_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E_pooled |
| `E_pooled_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E_pooled |
| `E_pooled_N1_p` | local mid-p against the N1 null (spec 4.3) of E_pooled |
| `E_pooled_inner_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E_pooled_inner |
| `E_pooled_inner_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of E_pooled_inner |
| `E_storm_pooled` | excess ratio E_N3 against the within-year null N3; pooled value |
| `E_storm_pooled_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of the pooled E_N3 |
| `E_storm_pooled_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of the pooled E_N3 |
| `E_storm_pooled_N3_p` | local mid-p against the N3 null (spec 4.3) of the pooled E_N3 |
| `tau_raw_pooled` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) (pooled value) |
| `tau_adj_pooled` | Kendall rank correlation; suffix: raw, adj (season adjusted), lc (at the common lag), wy (water-year maxima), SH/SQ (conditional sample) (pooled value) |
| `tau_adj_pooled_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of tau_adj_pooled |
| `tau_adj_pooled_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of tau_adj_pooled |
| `CEP_QH_pooled` | conditional exceedance probability (QH) (pooled value) |
| `Pbase_mon_Q_pooled` | base exceedance probability of Q (mon days or month matched) (pooled value) |
| `LMF_QH_pooled` | likelihood multiplication factor (QH); suffix N1/N3 p = p-value against that null (pooled value) |
| `chi_095_raw_median` | tail dependence measure chi at quantile 095 (percent/100), raw series (median) |
| `chi_095_adj_median` | tail dependence measure chi at quantile 095 (percent/100), adj series (median) |
| `chibar_095_adj_median` | tail dependence measure chi-bar at quantile 095 (percent/100), adj series (median) |
| `bh_share_N1` | flag or decision (1/0 or True/False) for the named test or rule |
| `bh_share_N3` | flag or decision (1/0 or True/False) for the named test or rule |
| `E_pooled_bias_logE` | joint-event count, excess ratio E or its logarithm (see paper Section 3); suffix gives the variant |
| `E_storm_pooled_inner_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of the pooled E_N3 with an inner null |
| `E_storm_pooled_inner_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of the pooled E_N3 with an inner null |

### `data/results/tables/p2_dependence_trend_v1.csv` (372 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `row_type` | kind of record in a multi-part table |
| `hyriv` | HydroRIVERS id of the mouth |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `slope_NJ_per_decade` | trend slope; the unit is part of the name |
| `slope_NJ_p_perm` | trend slope; the unit is part of the name |
| `slope_NJ_bh` | trend slope; the unit is part of the name (Benjamini-Hochberg decision or adjusted value) |
| `slope_LMF_per_decade` | trend slope; the unit is part of the name |
| `slope_LMF_p_perm` | trend slope; the unit is part of the name |
| `mk_block_p` | test statistic or p-value of the named test (p-value or probability level) |
| `mk_hamed_rao_p` | test statistic or p-value of the named test (p-value or probability level) |
| `split_p` | value named `split_p`, as written by the producing script (p-value or probability level) |
| `h4b_slope_TWL` | value named `h4b_slope_TWL`, as written by the producing script |
| `h4b_slope_TWLd` | value named `h4b_slope_TWLd`, as written by the producing script |
| `h4b_diff` | value named `h4b_diff`, as written by the producing script |
| `h4b_diff_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of h4b_diff |
| `h4b_diff_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of h4b_diff |
| `h4a_diff_NJ` | value named `h4a_diff_NJ`, as written by the producing script |
| `h4a_diff_NJ_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of h4a_diff_NJ |
| `h4a_diff_NJ_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of h4a_diff_NJ |
| `h4a_diff_chi` | value named `h4a_diff_chi`, as written by the producing script |
| `h4a_diff_chi_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of h4a_diff_chi |
| `h4a_diff_chi_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of h4a_diff_chi |
| `tide_p99_m` | value named `tide_p99_m`, as written by the producing script [m] |
| `tide_p99_ge_0p15m` | value named `tide_p99_ge_0p15m`, as written by the producing script |
| `window_start_wy` | first water year of a descriptive 20-water-year moving window (spec 4.7; row_type moving_window) |
| `window_end_wy` | last water year of that window |
| `window_width_wy` | width of the moving window in water years |
| `nj_mean_20wy` | block-weighted mean of the annual joint count N_J over the window, per scope (descriptive, spec 4.7) |
| `lmf_mean_20wy` | block-weighted mean of the annual likelihood multiplication factor over the window (descriptive, spec 4.7) |
| `p_field_count` | test statistic or p-value of the named test |
| `sign_agree_members_W2` | flag or decision (1/0 or True/False) for the named test or rule |
| `sign_agree_windows_merra2` | flag or decision (1/0 or True/False) for the named test or rule |
| `trend_reportable` | value named `trend_reportable`, as written by the producing script |
| `n_mouths` | number of mouths |
| `slope_NJ_merra2_W2` | trend slope; the unit is part of the name |
| `slope_NJ_era5_W2` | trend slope; the unit is part of the name |

### `data/results/tables/p2_gesla_gauges_v1.csv` (18 rows)

| column | description |
|---|---|
| `gesla_file` | file name in Coastal Flooding/gesla_turkey (GESLA-4 naming) |
| `site_name` | header SITE NAME |
| `site_code` | header SITE CODE |
| `country` | header COUNTRY |
| `contributor` | header CONTRIBUTOR |
| `originator` | header ORGINATOR (spelling of the GESLA header) |
| `lat` | header LATITUDE (degrees north) |
| `lon` | header LONGITUDE (degrees east) |
| `sea_r2` | r2 sea label of the gauge (spec 2.4 rule) |
| `header_start` | header START DATE/TIME |
| `header_end` | header END DATE/TIME |
| `header_number_of_years` | header NUMBER OF YEARS |
| `datum_information` | header DATUM INFORMATION |
| `instrument` | header INSTRUMENT |
| `gauge_type` | header GAUGE TYPE |
| `overall_record_quality` | header OVERALL RECORD QUALITY |
| `n_data_rows` | data rows in the file |
| `n_valid_hourly` | rows with use flag 1 and level between -9 and 99 m (DAO parse rule) |
| `first_valid_time` | first valid time (UTC, time zone hours 0) |
| `last_valid_time` | last valid time |
| `valid_span_years` | last minus first valid time (years of 365.25 days) |
| `n_valid_days` | days with at least 12 valid hourly values (DAO daily rule), whole record |
| `valid_days_years` | n_valid_days / 365.25 |
| `first_valid_day` | first valid day |
| `last_valid_day` | last valid day |
| `n_valid_days_1980_2024` | valid days inside the GTSM period 1980-01-01 to 2024-12-31 |
| `valid_years_1980_2024` | n_valid_days_1980_2024 / 365.25 |
| `n_valid_days_w1` | valid days inside W1 (1981-09-01 to 2024-08-31) |
| `in_dao_extraction` | 1 if surge_gesla_v2.json holds the gauge |
| `dao_skip_reason_replicated` | reason the DAO rules skip the gauge (replicated here) |
| `dao_run_log_text` | the DAO run log line for the gauge (run_final_gesla.txt) |
| `dao_paired_days_replicated` | valid days paired with the DAO series (day in paired_coastal_series and finite rain and wave at the DAO point) |
| `dao_n_hours` | surge_gesla_v2.json n_hours |
| `dao_n_days` | surge_gesla_v2.json n_days (daily residuals paired with the DAO series) |
| `dao_span_start` | surge_gesla_v2.json span start |
| `dao_span_end` | surge_gesla_v2.json span end |
| `dao_daily_first_day` | first day of the stored daily residuals (surge_gesla_v2.npz) |
| `dao_daily_last_day` | last day |
| `dao_basin` | DAO basin label of the nearest DAO point |
| `dao_ntr_p99_m` | surge_gesla_v2.json ntr_p99 (m): 99th percentile of the daily maximum non-tidal residual |
| `dao_ntr_max_m` | surge_gesla_v2.json ntr_max (m) |
| `dao_skill_n_days` | surge_gtsm_v2.json gesla_check n: days with both GTSM surge and GESLA residual |
| `dao_skill_pearson_r` | surge_gtsm_v2.json gesla_check pearson_r: GTSM daily maximum surge at dao_gtsm_station against the GESLA daily maximum residual |
| `dao_skill_kendall_tau` | surge_gtsm_v2.json gesla_check tau |
| `dao_point_index` | nearest of the 99 DAO points by the DAO planar metric (longitude scaled by cos 40 degrees) |
| `dao_point_lon` | its longitude |
| `dao_point_lat` | its latitude |
| `dao_point_km` | gauge to DAO point (km) |
| `dao_gtsm_station` | GTSM station of that DAO point (gtsm_at_points.npz; 0-based netCDF index) |
| `dao_gtsm_station_km` | gauge to that station (km) |
| `nearest_mouth_hyriv` | nearest set C mouth |
| `nearest_mouth_name` | its basin name |
| `nearest_mouth_km` | gauge to that mouth (km) |
| `nearest_mouth_set_a_pre_g1` | 1 if that mouth is in set A before G1 |
| `nearest_mouth_in_turkiye` | 1 if that mouth is in Türkiye |
| `nearest_set_a_mouth_hyriv` | nearest set-A mouth |
| `nearest_set_a_mouth_name` | its basin name |
| `nearest_set_a_mouth_km` | gauge to that mouth (km) |
| `nearest_set_a_mouth_sea_r2` | its r2 sea label |
| `gauge_and_nearest_set_a_mouth_same_sea_r2` | 1 if gauge and that mouth share the r2 label |
| `n_set_a_mouths_within_25km` | set-A mouths within 25 km of the gauge |
| `set_a_mouths_within_25km` | those mouths as hyriv:km, nearest first |
| `within_25km_of_set_a` | 1 if at least one set-A mouth lies within 25 km |
| `p1_station_of_nearest_set_a_mouth` | P1 station of the nearest set-A mouth (the paired station for P4 surge skill) |
| `gauge_to_that_p1_station_km` | gauge to that P1 station (km) |
| `dao_gtsm_station_equals_that_p1_station` | 1 if the DAO skill station is that P1 station |
| `nearest_gtsm_station` | nearest of all 43,119 GTSM stations to the gauge |
| `nearest_gtsm_station_lon` | its longitude |
| `nearest_gtsm_station_lat` | its latitude |
| `nearest_gtsm_station_km` | gauge to that station (km) |
| `nearest_gtsm_station_sea_r2` | its r2 sea label |
| `nearest_gtsm_station_in_cache67` | 1 if it is one of the 379 cached stations |
| `listed_spec_5_3` | 1 if within 25 km of a set-A mouth and with valid days in 1980 to 2024 (the spec 5.3 list) |

### `data/results/tables/p2_jrp_nonstationary_v1.csv` (118 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `hyriv` | HydroRIVERS id of the mouth |
| `river_basin_name` | basin name of the outlet (empty for unnamed outlets) |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `block` | coastal block label |
| `dam_flag` | 1 if a regulating reservoir is upstream |
| `dor` | degree of regulation (capacity / annual flow); needs the HydroRIVERS join |
| `glofas_paired` | 1 if a GloFAS cell is paired |
| `variable` | value named `variable`, as written by the producing script |
| `applied` | value named `applied`, as written by the producing script |
| `threshold_slope_per_decade` | value named `threshold_slope_per_decade`, as written by the producing script |
| `scale_slope_per_decade` | value named `scale_slope_per_decade`, as written by the producing script |
| `xi` | peaks-over-threshold parameter: threshold u, scale sigma, shape xi, rate lambda (per year); Q discharge (m3/s), H level (m) |
| `lr_stat` | test statistic or p-value of the named test |
| `lr_p` | test statistic or p-value of the named test (p-value or probability level) |
| `qr_method` | solver of the quantile-regression threshold of the nonstationary POT check (profile, or lp for the exact linear programme of jrp.nonstationary_pot) |
| `reason` | value named `reason`, as written by the producing script |

### `data/results/tables/p2_lagoon_candidates_v1.csv` (131 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS HYRIV_ID of the outlet reach |
| `river_basin_name` | basin name stored by companion reconstruction |
| `lon_mouth` | mouth longitude (master table v1) |
| `lat_mouth` | mouth latitude |
| `in_turkiye` | 1 if in Türkiye |
| `set_a_pre_g1` | 1 if in set A before the G1 lagoon decision |
| `set_b` | 1 if in set B |
| `sea_r2` | r2 sea label |
| `lagoon_flag_pre_g1` | master table v1: 1 for Köyceğiz only |
| `spec_named_delta` | 1 for the mouths named in spec 3.5 (Köyceğiz, Göksu, Seyhan, Ceyhan, Gediz, Büyük Menderes, Kızılırmak, Yeşilırmak) |
| `lagoon_candidate_p1c` | D21 result on the project mask: 1 if the last 10 km of the main stem cross an enclosed body (lagoon or lake) |
| `row_type` | crossed: body crossed by the stem section; beside: body within 5 km of the stem section, not crossed; none_within_5km: mouth with neither (one row) |
| `body_id` | label of the enclosed body in the project mask (2 x 2 block component; deterministic for the cached mask) |
| `body_type` | lagoon_body (connected to the open sea only through water narrower than 2 pixels) or lake_body (no water connection) |
| `body_area_km2` | body area (km2, pixel areas on the sphere of scripts 67 and 68) |
| `body_pixels` | body pixels |
| `body_centroid_lon` | mean pixel longitude |
| `body_centroid_lat` | mean pixel latitude |
| `body_lon_min` | westernmost pixel centre |
| `body_lon_max` | easternmost pixel centre |
| `body_lat_min` | southernmost pixel centre |
| `body_lat_max` | northernmost pixel centre |
| `body_mouth_km` | distance from the mouth pixel to the nearest body pixel (km, pixel centres) |
| `body_stem_km` | distance from the stem section to the nearest body pixel (km, pixel centres; 0 when crossed) |
| `stem_km_inside_body` | stem length inside the body within the last 10 km (km) |
| `stem_pixels_inside_body` | distinct mask pixels of the body on which stem points fall (a crossing on 1 or 2 pixels rests on the mask edge) |
| `stem_first_entry_km` | stem distance from the mouth to the first point inside the body (km) |
| `stem_traced_km` | main-stem length traced (km; below 10 only where the network ends) |
| `stem_complete` | 1 if 10 km were traced |
| `stem_n_reaches` | HydroRIVERS reaches in the stem section |
| `stem_reaches` | their HYRIV_IDs from the mouth upstream |
| `stem_upstream_end_lon` | longitude of the upstream end of the stem section |
| `stem_upstream_end_lat` | its latitude |
| `stem_km_land` | stem length on land pixels (km) |
| `stem_km_open_sea` | on open-sea pixels (km) |
| `stem_km_lagoon_body` | on lagoon-body pixels (km) |
| `stem_km_lake_body` | on lake-body pixels (km) |
| `stem_km_narrow_water_sea_connected` | on narrow water connected to the open sea (km) |
| `stem_km_narrow_water_isolated` | on narrow water without a connection (km) |
| `mouth_pixel_class` | class of the pixel holding the mouth point |
| `mouth_nearest_water_class` | class of the water pixel nearest to the mouth pixel (the mouth pixel itself if water) |
| `mouth_nearest_water_km` | distance to that water pixel (km, pixel centres) |
| `nearest_body_id` | nearest enclosed body within 25 km of the mouth |
| `nearest_body_type` | its type |
| `nearest_body_area_km2` | its area (km2) |
| `nearest_body_mouth_km` | its distance from the mouth (km) |
| `nearest_body_stem_km` | its distance from the stem section (km) |
| `e230_candidate` | sensitivity on the native EMODnet DTM 230 m grid (3 x 3 blocks): 1 if the stem section crosses an enclosed body |
| `e230_crossed_n` | bodies crossed on the 230 m grid |
| `e230_crossed_types` | their types |
| `e230_crossed_max_area_km2` | largest crossed body within the window (km2) |
| `e230_crossed_touch_window_edge` | 1 if a crossed body reaches the window edge (area and type then refer to the window only) |
| `e230_stem_km_land` | 230 m grid: stem length on land (km) |
| `e230_stem_km_open_sea` | on open sea (km) |
| `e230_stem_km_bodies` | on enclosed bodies (km) |
| `e230_stem_km_narrow_water` | on narrow water (km) |
| `e230_nearest_body_stem_km` | 230 m grid: nearest body to the stem section within the window (km) |
| `e230_nearest_body_type` | its type |
| `e230_nearest_body_area_km2` | its area within the window (km2) |
| `e230_nearest_body_touches_window_edge` | 1 if it reaches the window edge |
| `e230_bodies_beside_n` | 230 m grid: bodies within 5 km of the stem section, not crossed |
| `e230_window_clipped` | 1 if the 30 km window extends beyond the EMODnet tile |
| `e230_nan_pixels` | NaN pixels in the window (counted as land) |

### `data/results/tables/p2_mean_level_check_v1.csv` (87 rows)

| column | description |
|---|---|
| `row_type` | mouth: one row per set C outlet at its P1 station; sea_p1_set_a: distinct P1 stations of set-A mouths per sea; sea_all_stations: all 379 cached stations by their r2 label |
| `sea_r2` | r2 sea label of the mouth, or the sea summarised (All seas for the national row) |
| `hyriv` | mouth rows: HydroRIVERS HYRIV_ID |
| `river_basin_name` | mouth rows: basin name stored by companion reconstruction |
| `in_turkiye` | mouth rows: 1 if in Türkiye |
| `set_a_pre_g1` | mouth rows: 1 if in set A before the G1 lagoon decision |
| `set_b` | mouth rows: 1 if in set B |
| `p1_station` | mouth rows: P1 station (0-based netCDF index) |
| `n_stations` | stations summarised (1 for mouth rows) |
| `n_mouths` | sea_p1_set_a rows: set-A mouths behind the stations |
| `n_days_used` | days of 1980 to 2024 used per station (the two spec 3.1 dates are missing) |
| `d_mean_m` | mean of D over all days used (m); sea rows: median over stations |
| `d_median_m` | median of D over all days used (m); sea rows: median over stations |
| `clim_median_range_m` | range (max minus min) of the 12 monthly medians of D (m); sea rows: range of the sea climatology (median over stations of the station monthly medians) |
| `clim_median_month_max` | calendar month of the largest monthly median (sea rows: of the sea climatology) |
| `clim_median_month_min` | calendar month of the smallest monthly median (sea rows: of the sea climatology) |
| `clim_median_range_below_1cm` | spec 3.2 (a) criterion, range of monthly medians below 0.01 m: mouth rows 1 or 0; sea rows number of stations meeting it |
| `clim_median_range_station_min_m` | sea rows: smallest station range of monthly medians (m) |
| `clim_median_range_station_median_m` | sea rows: median station range of monthly medians (m) |
| `clim_median_range_station_max_m` | sea rows: largest station range of monthly medians (m) |
| `clim_mean_range_m` | range of the 12 monthly means of D (m); sea rows: of the sea climatology of means (median over stations) |
| `clim_mean_month_max` | calendar month of the largest monthly mean |
| `clim_mean_month_min` | calendar month of the smallest monthly mean |
| `annual_harmonic_amp_m` | amplitude of the annual harmonic of the 12 monthly means (m); sea rows: of the sea climatology of means |
| `annual_harmonic_peak_month` | month of the annual harmonic maximum (0.5 to 12.5; 1.0 = mid January) |
| `semiannual_harmonic_amp_m` | amplitude of the semi-annual harmonic of the 12 monthly means (m) |
| `clim_median_minus_ly_range_m` | range of the 12 monthly medians of D - L_y (L_y = annual median of D of the same year) (m); sea rows: of the sea climatology |
| `clim_median_minus_ly_month_max` | calendar month of the largest monthly median of D - L_y |
| `clim_median_minus_ly_month_min` | calendar month of the smallest monthly median of D - L_y |
| `clim_median_minus_ly_range_below_1cm` | the 1 cm criterion on D - L_y: mouth rows 1 or 0; sea rows number of stations |
| `trend_annual_mean_mm_yr_1980_2024` | least-squares slope of the annual means of D, 1980 to 2024 (mm per year); sea rows: median over stations |
| `trend_annual_mean_mm_yr_1980_1992` | the same, 1980 to 1992 |
| `trend_annual_mean_mm_yr_1993_2024` | the same, 1993 to 2024 |
| `trend_annual_median_mm_yr_1980_2024` | least-squares slope of the annual medians of D (L_y), 1980 to 2024 (mm per year); sea rows: median over stations |
| `trend_annual_median_mm_yr_1980_1992` | the same, 1980 to 1992 |
| `trend_annual_median_mm_yr_1993_2024` | the same, 1993 to 2024 |
| `ly_1980_m` | L_1980, annual median of D in 1980 (m); sea rows: median over stations |
| `ly_2014_m` | L_2014 (m) |
| `ly_2024_m` | L_2024 (m) |
| `ly_change_1980_2024_m` | L_2024 - L_1980 (m); sea rows: median over stations |
| `stored_offset_max_abs_diff_mm` | largest absolute difference over the 45 years between L_y and the stored v3_level_offset_annual_m (corrected tide) (mm); sea rows: maximum over stations |
| `m01_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m02_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m03_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m04_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m05_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m06_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m07_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m08_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m09_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m10_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m11_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m12_mean_m` | monthly mean of D (m); sea rows: median over stations |
| `m01_median_m` | monthly median of D (m); sea rows: median over stations |
| `m02_median_m` | monthly median of D (m); sea rows: median over stations |
| `m03_median_m` | monthly median of D (m); sea rows: median over stations |
| `m04_median_m` | monthly median of D (m); sea rows: median over stations |
| `m05_median_m` | monthly median of D (m); sea rows: median over stations |
| `m06_median_m` | monthly median of D (m); sea rows: median over stations |
| `m07_median_m` | monthly median of D (m); sea rows: median over stations |
| `m08_median_m` | monthly median of D (m); sea rows: median over stations |
| `m09_median_m` | monthly median of D (m); sea rows: median over stations |
| `m10_median_m` | monthly median of D (m); sea rows: median over stations |
| `m11_median_m` | monthly median of D (m); sea rows: median over stations |
| `m12_median_m` | monthly median of D (m); sea rows: median over stations |
| `m01_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m02_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m03_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m04_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m05_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m06_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m07_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m08_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m09_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m10_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m11_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `m12_median_minus_ly_m` | monthly median of D - L_y (m); sea rows: median over stations |
| `y1980_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1981_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1982_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1983_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1984_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1985_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1986_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1987_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1988_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1989_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1990_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1991_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1992_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1993_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1994_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1995_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1996_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1997_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1998_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1999_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2000_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2001_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2002_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2003_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2004_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2005_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2006_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2007_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2008_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2009_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2010_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2011_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2012_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2013_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2014_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2015_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2016_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2017_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2018_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2019_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2020_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2021_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2022_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2023_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y2024_mean_m` | annual mean of D (m); sea rows: median over stations |
| `y1980_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1981_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1982_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1983_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1984_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1985_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1986_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1987_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1988_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1989_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1990_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1991_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1992_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1993_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1994_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1995_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1996_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1997_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1998_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y1999_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2000_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2001_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2002_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2003_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2004_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2005_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2006_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2007_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2008_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2009_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2010_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2011_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2012_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2013_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2014_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2015_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2016_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2017_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2018_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2019_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2020_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2021_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2022_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2023_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `y2024_median_m` | annual median of D, L_y (m); sea rows: median over stations |
| `note` | missing-value reason |

### `data/results/tables/p2_power_v1.csv` (75 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `effect_tau` | value named `effect_tau`, as written by the producing script |
| `scope` | sea or all seas |
| `n_injections` | count of the named items |
| `achieved_tau_mean` | value named `achieved_tau_mean`, as written by the producing script |
| `achieved_tau_sd` | value named `achieved_tau_sd`, as written by the producing script |
| `det_bh_global` | value named `det_bh_global`, as written by the producing script |
| `det_count_test` | value named `det_count_test`, as written by the producing script |
| `det_pooled_E` | value named `det_pooled_E`, as written by the producing script |
| `det_g2_a` | value named `det_g2_a`, as written by the producing script |
| `verification` | value named `verification`, as written by the producing script |
| `B_null` | number of bootstrap, permutation or simulation replicates |
| `verification_n` | value named `verification_n`, as written by the producing script |
| `det_g2_a_full` | value named `det_g2_a_full`, as written by the producing script |
| `B_null_full` | number of bootstrap, permutation or simulation replicates |

### `data/results/tables/p2_sensitivity_v1.csv` (1476 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `factor` | value named `factor`, as written by the producing script |
| `level` | evaluation level 1yr, 2yr, u095, u098, 10yr, 50yr (spec 4.6) |
| `statistic` | statistic of the row: in p2_sensitivity_v1.csv a sea summary of the materiality rule of spec 4.8 (pooled_E, pooled_tau_adj, bh_share_N1, pooled_E_storm, bh_share_N3 in P2; median_A_null in P3; OPEN_DEFAULTS sensitivity_statistics); in p2_dependence_field_v1.csv the field-tested statistic |
| `scope` | sea or all seas |
| `primary` | sensitivity comparison: primary value, sensitivity value, difference |
| `sensitivity` | sensitivity comparison: primary value, sensitivity value, difference |
| `diff` | sensitivity comparison: primary value, sensitivity value, difference |
| `diff_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of diff |
| `diff_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of diff |
| `rule` | materiality rule applied |
| `material` | materiality verdict of spec 4.8 (1 material) |
| `B_used` | replicates used for the verdict |
| `rerun` | value named `rerun`, as written by the producing script |
| `diff_scale` | value named `diff_scale`, as written by the producing script |
| `paired` | sensitivity comparison: primary value, sensitivity value, difference |
| `B_common` | number of bootstrap, permutation or simulation replicates |
| `null_kind` | null whose replicates the sensitivity statistic of the row uses (N1, N2, N3 or N3b; empty for pooled_tau_adj) |
| `n3_variant` | N3 reading of the configuration: per_replicate (spec 4.3, one shift per replicate) or per_water_year (S42) |

### `data/results/tables/p2_sensitivity_v1_r2.csv` (1476 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `factor` | value named `factor`, as written by the producing script |
| `level` | evaluation level 1yr, 2yr, u095, u098, 10yr, 50yr (spec 4.6) |
| `statistic` | statistic of the row: in p2_sensitivity_v1.csv a sea summary of the materiality rule of spec 4.8 (pooled_E, pooled_tau_adj, bh_share_N1, pooled_E_storm, bh_share_N3 in P2; median_A_null in P3; OPEN_DEFAULTS sensitivity_statistics); in p2_dependence_field_v1.csv the field-tested statistic |
| `scope` | sea or all seas |
| `primary` | sensitivity comparison: primary value, sensitivity value, difference |
| `sensitivity` | sensitivity comparison: primary value, sensitivity value, difference |
| `diff` | sensitivity comparison: primary value, sensitivity value, difference |
| `diff_lo` | lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of diff |
| `diff_hi` | upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts) of diff |
| `rule` | materiality rule applied |
| `material` | materiality verdict of spec 4.8 (1 material) |
| `B_used` | replicates used for the verdict |
| `rerun` | value named `rerun`, as written by the producing script |
| `diff_scale` | value named `diff_scale`, as written by the producing script |
| `paired` | sensitivity comparison: primary value, sensitivity value, difference |
| `B_common` | number of bootstrap, permutation or simulation replicates |
| `null_kind` | null whose replicates the sensitivity statistic of the row uses (N1, N2, N3 or N3b; empty for pooled_tau_adj) |
| `n3_variant` | N3 reading of the configuration: per_replicate (spec 4.3, one shift per replicate) or per_water_year (S42) |

### `data/results/tables/p2_soil_analysis_review_v1.csv` (230 rows)

| column | description |
|---|---|
| `row_type` | kind of record in a multi-part table |
| `analysis` | value named `analysis`, as written by the producing script |
| `sensitivity` | sensitivity comparison: primary value, sensitivity value, difference |
| `config_id` | configuration of the sensitivity grid (S00 primary) |
| `family` | selected copula family |
| `covariate` | value named `covariate`, as written by the producing script |
| `response` | value named `response`, as written by the producing script |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `strata` | value named `strata`, as written by the producing script |
| `n_blocks` | number of coastal blocks |
| `k_controls` | value named `k_controls`, as written by the producing script |
| `rho_p` | correlation, explained variance or agreement statistic (p-value or probability level) |
| `delta_R2` | correlation, explained variance or agreement statistic |
| `fisher_lo` | value named `fisher_lo`, as written by the producing script (lower limit of the 95 percent interval) |
| `fisher_hi` | value named `fisher_hi`, as written by the producing script (upper limit of the 95 percent interval) |
| `p_FL` | test statistic or p-value of the named test |
| `q_BH` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `p_rot` | test statistic or p-value of the named test |
| `n_rot` | count of the named items |
| `q_rot` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `B` | number of bootstrap, permutation or simulation replicates |
| `check` | value named `check`, as written by the producing script |
| `ok` | value named `ok`, as written by the producing script |
| `detail` | value named `detail`, as written by the producing script |
| `detected_rot_bh` | flag or decision (1/0 or True/False) for the named test or rule (Benjamini-Hochberg decision or adjusted value) |
| `note` | value named `note`, as written by the producing script |
| `fisher_excludes_0` | flag or decision (1/0 or True/False) for the named test or rule |
| `band_lo` | limit of the interval (lower limit of the 95 percent interval) |
| `band_hi` | limit of the interval (upper limit of the 95 percent interval) |
| `n_boot` | count of the named items |
| `replicate_median` | value named `replicate_median`, as written by the producing script (median) |
| `observed_percentile` | value named `observed_percentile`, as written by the producing script |
| `basic_lo` | limit of the interval (lower limit of the 95 percent interval) |
| `basic_hi` | limit of the interval (upper limit of the 95 percent interval) |
| `centred_lo` | value named `centred_lo`, as written by the producing script (lower limit of the 95 percent interval) |
| `centred_hi` | value named `centred_hi`, as written by the producing script (upper limit of the 95 percent interval) |
| `basic_excludes_0` | flag or decision (1/0 or True/False) for the named test or rule |
| `band_contains_estimate` | value named `band_contains_estimate`, as written by the producing script |
| `detected_v1` | flag or decision (1/0 or True/False) for the named test or rule |
| `detected_with_basic_band` | flag or decision (1/0 or True/False) for the named test or rule |
| `bias_mean` | value named `bias_mean`, as written by the producing script |
| `bias_min` | value named `bias_min`, as written by the producing script |
| `bias_max` | value named `bias_max`, as written by the producing script |
| `lambda_rel` | peaks-over-threshold parameter: threshold u, scale sigma, shape xi, rate lambda (per year); Q discharge (m3/s), H level (m) |
| `mde_a05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_att_a05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `informative` | flag or decision (1/0 or True/False) for the named test or rule |
| `cov_share` | value named `cov_share`, as written by the producing script |
| `r_within` | correlation, explained variance or agreement statistic |
| `slope` | value named `slope`, as written by the producing script |
| `x_min` | value named `x_min`, as written by the producing script |
| `x_max` | value named `x_max`, as written by the producing script |
| `cov_share_reportable` | value named `cov_share_reportable`, as written by the producing script |
| `n_zero_fD` | count of the named items |
| `seed_entropy` | value named `seed_entropy`, as written by the producing script |
| `r_crit_a05` | correlation, explained variance or agreement statistic |
| `rho_primary` | correlation, explained variance or agreement statistic |
| `changes_reading_v1` | value named `changes_reading_v1`, as written by the producing script |
| `sign_change` | value named `sign_change`, as written by the producing script |
| `negligible_both` | value named `negligible_both`, as written by the producing script |
| `verdict_change` | value named `verdict_change`, as written by the producing script |
| `substantive_change` | value named `substantive_change`, as written by the producing script |
| `detected_q_rot` | flag or decision (1/0 or True/False) for the named test or rule |
| `shift_east_px` | value named `shift_east_px`, as written by the producing script |
| `shift_north_px` | value named `shift_north_px`, as written by the producing script |
| `n_mouths_changed` | count of the named items |
| `max_abs_dfD` | value named `max_abs_dfD`, as written by the producing script |
| `median_abs_dfD` | value named `median_abs_dfD`, as written by the producing script |
| `speckle_min_px` | catchment delineation or soil raster diagnostic |
| `reassigned_share_box` | catchment delineation or soil raster diagnostic |
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `river_basin_name` | basin name of the outlet (empty for unnamed outlets) |
| `f_D_mouth` | catchment fraction D_mouth: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `n_m2_cells` | count of the named items |
| `dominant_m2_cell` | catchment delineation or soil raster diagnostic |
| `dominant_share` | catchment delineation or soil raster diagnostic |
| `small` | value named `small`, as written by the producing script |
| `hyriv_2` | value named `hyriv_2`, as written by the producing script |
| `f_D_mouth_2` | catchment fraction D_mouth_2: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `abs_dfD` | value named `abs_dfD`, as written by the producing script |

### `data/results/tables/p2_soil_analysis_v1.csv` (105 rows)

| column | description |
|---|---|
| `row_type` | kind of record in a multi-part table |
| `analysis` | value named `analysis`, as written by the producing script |
| `config_id` | configuration of the sensitivity grid (S00 primary) |
| `mouth_set` | set of mouths used |
| `family` | selected copula family |
| `covariate` | value named `covariate`, as written by the producing script |
| `response` | value named `response`, as written by the producing script |
| `response_label` | value named `response_label`, as written by the producing script |
| `strata` | value named `strata`, as written by the producing script |
| `n_blocks` | number of coastal blocks |
| `k_controls` | value named `k_controls`, as written by the producing script |
| `rho_p` | correlation, explained variance or agreement statistic (p-value or probability level) |
| `delta_R2` | correlation, explained variance or agreement statistic |
| `R2_reduced` | correlation, explained variance or agreement statistic |
| `R2_full` | correlation, explained variance or agreement statistic |
| `tested` | flag or decision (1/0 or True/False) for the named test or rule |
| `p_FL` | test statistic or p-value of the named test |
| `q_BH` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `bh_flag` | flag or decision (1/0 or True/False) for the named test or rule |
| `bh_threshold` | flag or decision (1/0 or True/False) for the named test or rule |
| `p_rot` | test statistic or p-value of the named test |
| `n_rot` | count of the named items |
| `band_lo` | limit of the interval (lower limit of the 95 percent interval) |
| `band_hi` | limit of the interval (upper limit of the 95 percent interval) |
| `band_excludes_0` | flag or decision (1/0 or True/False) for the named test or rule |
| `n_boot` | count of the named items |
| `n_boot_dropped` | count of the named items |
| `lambda_rel` | peaks-over-threshold parameter: threshold u, scale sigma, shape xi, rate lambda (per year); Q discharge (m3/s), H level (m) |
| `mde_a05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_a025` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_att_a05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_att_a025` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `r_crit_a05` | correlation, explained variance or agreement statistic |
| `r_crit_a025` | correlation, explained variance or agreement statistic |
| `detected` | flag or decision (1/0 or True/False) for the named test or rule |
| `material` | flag or decision (1/0 or True/False) for the named test or rule |
| `detected_q_rot` | flag or decision (1/0 or True/False) for the named test or rule |
| `outcome` | value named `outcome`, as written by the producing script |
| `sign_change` | value named `sign_change`, as written by the producing script |
| `changes_reading` | value named `changes_reading`, as written by the producing script |
| `sensitivity` | sensitivity comparison: primary value, sensitivity value, difference |
| `B` | number of bootstrap, permutation or simulation replicates |
| `seed_entropy` | value named `seed_entropy`, as written by the producing script |
| `seed_spawn_key` | value named `seed_spawn_key`, as written by the producing script |
| `check` | value named `check`, as written by the producing script |
| `ok` | value named `ok`, as written by the producing script |
| `detail` | value named `detail`, as written by the producing script |
| `spearman_log_area` | correlation, explained variance or agreement statistic |
| `R2_s` | correlation, explained variance or agreement statistic |
| `vif` | value named `vif`, as written by the producing script |
| `n_ge_share` | count of the named items |
| `gate_share` | flag or decision (1/0 or True/False) for the named test or rule |
| `gate_min_blocks` | flag or decision (1/0 or True/False) for the named test or rule |
| `gate_vif_max` | flag or decision (1/0 or True/False) for the named test or rule |
| `testable` | flag or decision (1/0 or True/False) for the named test or rule |
| `role` | value named `role`, as written by the producing script |
| `detected_rule` | flag or decision (1/0 or True/False) for the named test or rule |
| `expected_sign` | value named `expected_sign`, as written by the producing script |
| `analysed` | flag or decision (1/0 or True/False) for the named test or rule |
| `block` | coastal block label |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `n_mouths` | number of mouths |
| `hyriv_list` | value named `hyriv_list`, as written by the producing script |
| `lon_block` | value named `lon_block`, as written by the producing script |
| `lat_block` | value named `lat_block`, as written by the producing script |
| `log_area_block` | value named `log_area_block`, as written by the producing script |
| `coast_position` | value named `coast_position`, as written by the producing script |
| `f_D` | catchment fraction D: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_dry` | catchment fraction dry: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_shallow` | catchment fraction shallow: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_D_uncleaned` | catchment fraction D_uncleaned: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_D_reach` | catchment fraction D_reach: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `slope_mean_deg` | trend slope; the unit is part of the name [degrees] |
| `c_d_shallow` | catchment share of soil class d_shallow (0 to 1) |
| `c_d_impeded` | catchment share of soil class d_impeded (0 to 1) |
| `c_dry` | catchment share of soil class dry (0 to 1) |
| `c_other_soil` | catchment share of soil class other_soil (0 to 1) |
| `c_lake` | catchment share of soil class lake (0 to 1) |
| `c_non_soil` | catchment share of soil class non_soil (0 to 1) |
| `y_logE` | residual or response value of the named covariate test |
| `y_logE_storm` | log E_N3, response value of the covariate test |
| `y_tau_adj_lc` | residual or response value of the named covariate test |
| `y_lc` | residual or response value of the named covariate test |
| `y_theta_Q` | residual or response value of the named covariate test |
| `res_theta_Q` | residual or response value of the named covariate test |
| `res_logE` | residual or response value of the named covariate test |
| `res_f_D` | residual or response value of the named covariate test |
| `res_logE_storm` | residual of log E_N3 in the covariate test |
| `res_tau_adj_lc` | residual or response value of the named covariate test |
| `res_lc` | residual or response value of the named covariate test |
| `res_f_dry` | residual or response value of the named covariate test |
| `phi` | value named `phi`, as written by the producing script |
| `n_series` | count of the named items |
| `size_FL_05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `size_FL_10` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `size_rot_05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `size_rot_10` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `liberal_flag` | flag or decision (1/0 or True/False) for the named test or rule |

### `data/results/tables/p2_soil_analysis_v2.csv` (162 rows)

| column | description |
|---|---|
| `row_type` | kind of record in a multi-part table |
| `analysis` | value named `analysis`, as written by the producing script |
| `config_id` | configuration of the sensitivity grid (S00 primary) |
| `mouth_set` | set of mouths used |
| `family` | selected copula family |
| `covariate` | value named `covariate`, as written by the producing script |
| `response` | value named `response`, as written by the producing script |
| `response_label` | value named `response_label`, as written by the producing script |
| `strata` | value named `strata`, as written by the producing script |
| `n_blocks` | number of coastal blocks |
| `k_controls` | value named `k_controls`, as written by the producing script |
| `rho_p` | correlation, explained variance or agreement statistic (p-value or probability level) |
| `delta_R2` | correlation, explained variance or agreement statistic |
| `R2_reduced` | correlation, explained variance or agreement statistic |
| `R2_full` | correlation, explained variance or agreement statistic |
| `tested` | flag or decision (1/0 or True/False) for the named test or rule |
| `p_FL` | test statistic or p-value of the named test |
| `q_BH` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `bh_flag` | flag or decision (1/0 or True/False) for the named test or rule |
| `bh_threshold` | flag or decision (1/0 or True/False) for the named test or rule |
| `p_rot` | test statistic or p-value of the named test |
| `n_rot` | count of the named items |
| `band_lo` | limit of the interval (lower limit of the 95 percent interval) |
| `band_hi` | limit of the interval (upper limit of the 95 percent interval) |
| `band_excludes_0` | flag or decision (1/0 or True/False) for the named test or rule |
| `n_boot` | count of the named items |
| `n_boot_dropped` | count of the named items |
| `lambda_rel` | peaks-over-threshold parameter: threshold u, scale sigma, shape xi, rate lambda (per year); Q discharge (m3/s), H level (m) |
| `mde_a05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_a025` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_att_a05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `mde_att_a025` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `r_crit_a05` | correlation, explained variance or agreement statistic |
| `r_crit_a025` | correlation, explained variance or agreement statistic |
| `detected` | flag or decision (1/0 or True/False) for the named test or rule |
| `material` | flag or decision (1/0 or True/False) for the named test or rule |
| `detected_q_rot` | flag or decision (1/0 or True/False) for the named test or rule |
| `outcome` | value named `outcome`, as written by the producing script |
| `sign_change` | value named `sign_change`, as written by the producing script |
| `changes_reading` | value named `changes_reading`, as written by the producing script |
| `sensitivity` | sensitivity comparison: primary value, sensitivity value, difference |
| `B` | number of bootstrap, permutation or simulation replicates |
| `seed_entropy` | value named `seed_entropy`, as written by the producing script |
| `seed_spawn_key` | value named `seed_spawn_key`, as written by the producing script |
| `check` | value named `check`, as written by the producing script |
| `ok` | value named `ok`, as written by the producing script |
| `detail` | value named `detail`, as written by the producing script |
| `spearman_log_area` | correlation, explained variance or agreement statistic |
| `R2_s` | correlation, explained variance or agreement statistic |
| `vif` | value named `vif`, as written by the producing script |
| `n_ge_share` | count of the named items |
| `gate_share` | flag or decision (1/0 or True/False) for the named test or rule |
| `gate_min_blocks` | flag or decision (1/0 or True/False) for the named test or rule |
| `gate_vif_max` | flag or decision (1/0 or True/False) for the named test or rule |
| `testable` | flag or decision (1/0 or True/False) for the named test or rule |
| `role` | value named `role`, as written by the producing script |
| `detected_rule` | flag or decision (1/0 or True/False) for the named test or rule |
| `expected_sign` | value named `expected_sign`, as written by the producing script |
| `analysed` | flag or decision (1/0 or True/False) for the named test or rule |
| `block` | coastal block label |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `n_mouths` | number of mouths |
| `hyriv_list` | value named `hyriv_list`, as written by the producing script |
| `lon_block` | value named `lon_block`, as written by the producing script |
| `lat_block` | value named `lat_block`, as written by the producing script |
| `log_area_block` | value named `log_area_block`, as written by the producing script |
| `coast_position` | value named `coast_position`, as written by the producing script |
| `f_D` | catchment fraction D: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_dry` | catchment fraction dry: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_shallow` | catchment fraction shallow: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_D_uncleaned` | catchment fraction D_uncleaned: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `f_D_reach` | catchment fraction D_reach: D = shallow or impeded drainage, dry = arid soils (0 to 1; suffix uncleaned or reach = variant) |
| `slope_mean_deg` | trend slope; the unit is part of the name [degrees] |
| `c_d_shallow` | catchment share of soil class d_shallow (0 to 1) |
| `c_d_impeded` | catchment share of soil class d_impeded (0 to 1) |
| `c_dry` | catchment share of soil class dry (0 to 1) |
| `c_other_soil` | catchment share of soil class other_soil (0 to 1) |
| `c_lake` | catchment share of soil class lake (0 to 1) |
| `c_non_soil` | catchment share of soil class non_soil (0 to 1) |
| `y_logE` | residual or response value of the named covariate test |
| `y_logE_storm` | log E_N3, response value of the covariate test |
| `y_tau_adj_lc` | residual or response value of the named covariate test |
| `y_lc` | residual or response value of the named covariate test |
| `y_theta_Q` | residual or response value of the named covariate test |
| `res_theta_Q` | residual or response value of the named covariate test |
| `res_logE` | residual or response value of the named covariate test |
| `res_f_D` | residual or response value of the named covariate test |
| `res_logE_storm` | residual of log E_N3 in the covariate test |
| `res_tau_adj_lc` | residual or response value of the named covariate test |
| `res_lc` | residual or response value of the named covariate test |
| `res_f_dry` | residual or response value of the named covariate test |
| `phi` | value named `phi`, as written by the producing script |
| `n_series` | count of the named items |
| `size_FL_05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `size_FL_10` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `size_rot_05` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `size_rot_10` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `liberal_flag` | flag or decision (1/0 or True/False) for the named test or rule |
| `stage` | value named `stage`, as written by the producing script |
| `pair` | driver pair (Q_S or Q_TWLd) |
| `level` | quantile level or factor level |
| `sample` | conditional sample (S_H or S_Q) |
| `q_rot` | test calibration quantity (minimum detectable effect, critical value, size or q-value) |
| `fisher_lo` | value named `fisher_lo`, as written by the producing script (lower limit of the 95 percent interval) |
| `fisher_hi` | value named `fisher_hi`, as written by the producing script (upper limit of the 95 percent interval) |
| `hyriv` | HydroRIVERS v1.0 HYRIV_ID of the mouth reach (join key) |
| `river_basin_name` | basin name of the outlet (empty for unnamed outlets) |
| `extrapolation_flag` | flag or decision (1/0 or True/False) for the named test or rule |
| `kept` | flag or decision (1/0 or True/False) for the named test or rule |
| `drop_reason` | value named `drop_reason`, as written by the producing script |
| `band_source` | value named `band_source`, as written by the producing script |
| `fisher_excludes_0` | flag or decision (1/0 or True/False) for the named test or rule |
| `lambda_nonpositive` | peaks-over-threshold parameter: threshold u, scale sigma, shape xi, rate lambda (per year); Q discharge (m3/s), H level (m) |
| `noise_to_signal` | value named `noise_to_signal`, as written by the producing script |
| `replicate_median` | value named `replicate_median`, as written by the producing script (median) |
| `observed_percentile` | value named `observed_percentile`, as written by the producing script |
| `basic_lo` | limit of the interval (lower limit of the 95 percent interval) |
| `basic_hi` | limit of the interval (upper limit of the 95 percent interval) |
| `basic_excludes_0` | flag or decision (1/0 or True/False) for the named test or rule |
| `band_contains_estimate` | value named `band_contains_estimate`, as written by the producing script |
| `detected_with_basic_band` | flag or decision (1/0 or True/False) for the named test or rule |
| `note` | value named `note`, as written by the producing script |
| `informative` | flag or decision (1/0 or True/False) for the named test or rule |
| `detected_rot_bh` | flag or decision (1/0 or True/False) for the named test or rule (Benjamini-Hochberg decision or adjusted value) |
| `cov_share` | value named `cov_share`, as written by the producing script |
| `r_within` | correlation, explained variance or agreement statistic |
| `slope` | value named `slope`, as written by the producing script |
| `x_min` | value named `x_min`, as written by the producing script |
| `x_max` | value named `x_max`, as written by the producing script |
| `cov_share_reportable` | value named `cov_share_reportable`, as written by the producing script |
| `n_zero_fD` | count of the named items |
| `n_mouths_set_a` | count of the named items |
| `n_mouths_dropped` | count of the named items |
| `meets_block_rule` | flag or decision (1/0 or True/False) for the named test or rule |
| `blocks_per_sea` | value named `blocks_per_sea`, as written by the producing script |
| `negligible_both` | value named `negligible_both`, as written by the producing script |
| `substantive_change` | value named `substantive_change`, as written by the producing script |

### `data/results/tables/p2_tide_p99_v1.csv` (92 rows)

| column | description |
|---|---|
| `row_type` | mouth: one row per set C outlet; sea_summary: one row per set and sea |
| `scope` | sea_summary rows: set_a_pre_g1, set_b or set_c (master table v1 flags) |
| `sea_r2` | r2 sea label of the mouth (mouth rows) or the sea summarised (All seas for the national row) |
| `hyriv` | mouth rows: HydroRIVERS HYRIV_ID of the outlet reach |
| `river_basin_name` | mouth rows: basin name stored by companion reconstruction (empty for unnamed outlets) |
| `in_turkiye` | mouth rows: 1 if in Türkiye |
| `set_a_pre_g1` | mouth rows: 1 if in set A before the G1 lagoon decision |
| `set_b` | mouth rows: 1 if in set B |
| `p1_station` | mouth rows: P1 station (0-based netCDF station index, master table v1) |
| `p1_km` | mouth rows: straight distance mouth to P1 (km) |
| `tide_p99_m` | mouth rows: tide p99 at the P1 station (m); the this study definition |
| `tide_p99_ge_0p15m` | mouth rows: 1 if tide_p99_m >= 0.15 (unrounded value); empty if the tide is missing |
| `p2_station` | mouth rows: P2 station (sensitivity pairing) |
| `p2_tide_p99_m` | mouth rows: tide p99 at the P2 station (m) |
| `n_mouths` | sea_summary rows: mouths in the scope and sea |
| `n_mouths_with_tide` | sea_summary rows: of which with a P1 tide |
| `n_p1_stations` | sea_summary rows: distinct P1 stations of those mouths (the summary is over these stations) |
| `median_m` | sea_summary rows: median of tide p99 over the distinct P1 stations (m) |
| `max_m` | sea_summary rows: maximum over the distinct P1 stations (m) |
| `min_m` | sea_summary rows: minimum over the distinct P1 stations (m) |
| `max_station` | sea_summary rows: station holding the maximum |
| `max_hyriv` | sea_summary rows: mouths paired (P1) with that station, semicolon separated |
| `max_river_basin_name` | sea_summary rows: their basin names |
| `n_mouths_ge_0p15m` | sea_summary rows: mouths with tide_p99_m >= 0.15 |
| `n_p1_stations_ge_0p15m` | sea_summary rows: distinct P1 stations with tide p99 >= 0.15 m |
| `note` | missing-value reason |

### `data/results/tables/p2_val_consistency_v1_r2.csv` (298 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `row_type` | kind of record in a multi-part table |
| `radius_km` | value named `radius_km`, as written by the producing script [km] |
| `period` | value named `period`, as written by the producing script |
| `variable` | value named `variable`, as written by the producing script |
| `episode_id` | value named `episode_id`, as written by the producing script |
| `n_events` | count of the named items |
| `date` | date (YYYY-MM-DD) |
| `mouth_hyriv` | value named `mouth_hyriv`, as written by the producing script |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `pct_Q` | value named `pct_Q`, as written by the producing script |
| `pct_S` | value named `pct_S`, as written by the producing script |
| `pct_TWLd` | value named `pct_TWLd`, as written by the producing script |
| `hit_Q` | value named `hit_Q`, as written by the producing script |
| `hit_S` | value named `hit_S`, as written by the producing script |
| `hit_TWLd` | value named `hit_TWLd`, as written by the producing script |
| `joint_hit_S` | value named `joint_hit_S`, as written by the producing script |
| `joint_hit_TWLd` | value named `joint_hit_TWLd`, as written by the producing script |
| `chance_S` | value named `chance_S`, as written by the producing script |
| `chance_TWLd` | value named `chance_TWLd`, as written by the producing script |
| `n_episodes` | count of the named items |
| `hit_rate` | value named `hit_rate`, as written by the producing script |
| `chance_rate` | value named `chance_rate`, as written by the producing script |
| `poisson_binomial_expectation` | value named `poisson_binomial_expectation`, as written by the producing script |
| `p_perm` | test statistic or p-value of the named test |
| `km_to_mouth` | value named `km_to_mouth`, as written by the producing script |
| `event_ids` | value named `event_ids`, as written by the producing script |
| `p_poisson_binomial` | test statistic or p-value of the named test |
| `n_joint_hits` | count of the named items |
| `B_perm` | number of bootstrap, permutation or simulation replicates |

### `data/results/tables/p2_val_glofas_v1_r2.csv` (34 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `hyriv` | HydroRIVERS id of the mouth |
| `r_daily` | correlation, explained variance or agreement statistic |
| `xcorr_lag_d` | value named `xcorr_lag_d`, as written by the producing script [days] |
| `wy_max_day_diff_median` | value named `wy_max_day_diff_median`, as written by the producing script (median) |
| `dam_flag` | 1 if a regulating reservoir is upstream |
| `n_days` | days used |
| `r_at_lag` | correlation, explained variance or agreement statistic |

### `data/results/tables/p2_val_surge_skill_v1_r2.csv` (9 rows)

| column | description |
|---|---|
| `config_id` | configuration of the sensitivity grid (S00 primary; spec 4.8) |
| `member` | discharge member (merra2, era5, glofas) |
| `window` | W1 (water years 1981 to 2023) or W2 (1997 to 2022) |
| `mouth_set` | set_a, set_b, set_c, set_a_lagoon_sens, regulated, unregulated, glofas_paired |
| `resampling_unit` | water (water years) or calendar (S05) |
| `station` | p1, p2 or p3 pairing |
| `level_var` | water-level variable of the dependence analysis (S primary) |
| `gauge` | value named `gauge`, as written by the producing script |
| `station` | p1, p2 or p3 pairing |
| `km` | value named `km`, as written by the producing script |
| `n_days` | days used |
| `r_daily` | correlation, explained variance or agreement statistic |
| `peak_timing_median_d` | value named `peak_timing_median_d`, as written by the producing script [days] |
| `p95_hit_rate` | value named `p95_hit_rate`, as written by the producing script |
| `mouth_hyriv` | value named `mouth_hyriv`, as written by the producing script |
| `n_gauge_peaks` | count of the named items |
| `note` | value named `note`, as written by the producing script |

### `data/results/tables/tide_harmonics_skill_2014_r2.csv` (379 rows)

| column | description |
|---|---|
| `station_index` | value named `station_index`, as written by the producing script |
| `lon` | value named `lon`, as written by the producing script |
| `lat` | value named `lat`, as written by the producing script |
| `sea` | sea label (Black, Marmara, Aegean, Mediterranean) |
| `tide_std_2014_m` | value named `tide_std_2014_m`, as written by the producing script [m] |
| `tide_range_2014_m` | value named `tide_range_2014_m`, as written by the producing script [m] |
| `mean_2014_m` | value named `mean_2014_m`, as written by the producing script [m] |
| `n_const` | count of the named items |
| `M2_amp_m` | tidal constituent amplitude (m) or phase (degrees) [m] |
| `M2_phase_deg` | tidal constituent amplitude (m) or phase (degrees) [degrees] |
| `S2_amp_m` | tidal constituent amplitude (m) or phase (degrees) [m] |
| `S2_phase_deg` | tidal constituent amplitude (m) or phase (degrees) [degrees] |
| `N2_amp_m` | tidal constituent amplitude (m) or phase (degrees) [m] |
| `N2_phase_deg` | tidal constituent amplitude (m) or phase (degrees) [degrees] |
| `K1_amp_m` | tidal constituent amplitude (m) or phase (degrees) [m] |
| `K1_phase_deg` | tidal constituent amplitude (m) or phase (degrees) [degrees] |
| `O1_amp_m` | tidal constituent amplitude (m) or phase (degrees) [m] |
| `O1_phase_deg` | tidal constituent amplitude (m) or phase (degrees) [degrees] |
| `form_factor` | value named `form_factor`, as written by the producing script |
| `insample_rmse_10min_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `insample_expl_var` | tide prediction skill, in sample or out of sample; unit is the suffix |
| `insample_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `insample_dmax_bias_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `insample_dmax_rmse_lpcorr_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `insample_dmax_bias_lpcorr_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_h1_to_h2_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_h2_to_h1_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_h1_to_h2_rmse_10min_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_h2_to_h1_rmse_10min_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `n_const_h1` | count of the named items |
| `n_const_h2` | count of the named items |
| `oos_infer_h1_to_h2_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_infer_h2_to_h1_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `oos_infer_dmax_rmse_m` | tide prediction skill, in sample or out of sample; unit is the suffix [m] |
| `pred2014_vs_insample_maxabs_m` | value named `pred2014_vs_insample_maxabs_m`, as written by the producing script [m] |
| `engine_vs_utide_check_year_dmax_maxabs_m` | value named `engine_vs_utide_check_year_dmax_maxabs_m`, as written by the producing script [m] |
| `engine_plain_vs_prev_file_maxabs_m` | value named `engine_plain_vs_prev_file_maxabs_m`, as written by the producing script [m] |
| `lp_MF_amp_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `lp_MM_amp_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `lp_nodal_corr_dmax_maxabs_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `lp_nodal_corr_dmax_rms_high_node_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `lp_nodal_corr_dmax_maxabs_2014_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `v3_corr_1980_2024` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_corr_2014` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_corr_2014_rawtide` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_corr_1980_2024_annual_means_removed` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_corr_1980_2024_annual_means_removed_utide_plain` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_1980_2024` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_2014` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_2014_rawtide` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_2014_mean_level_only` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_2014_shift7d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_2014_zero_mean_tide` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_bound_informative` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_offset_median_1980_2024_m` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [m] |
| `v3_offset_median_2014_m` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [m] |
| `v3_offset_median_2014_zero_mean_tide_m` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [m] |
| `v3_level_trend_mm_per_yr` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [years] |
| `v3_level_proxy_trend_mm_per_yr` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [years] |
| `v3_level_trend_proxy_minus_offset_mm_per_yr` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [years] |
| `v3_level_proxy_annual_corr` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_1980_2024_level_adjusted` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_share_bound_1980_2024_level_adjusted_proxy_trend` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_peak_lag_raw_d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [days] |
| `v3_peak_lag_annual_means_removed_d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [days] |
| `v3_peak_lag_first_difference_d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [days] |
| `v3_peak_lag_2014_rawtide_d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [days] |
| `v3_peak_lag_2014_predicted_d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [days] |
| `v3_corr_first_difference_lag0` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_corr_first_difference_peak` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_timing_flag` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `tide_to_surge_ratio` | value named `tide_to_surge_ratio`, as written by the producing script |
| `surge_day_to_day_std_m` | value named `surge_day_to_day_std_m`, as written by the producing script [m] |
| `surge_on_tide_slope` | value named `surge_on_tide_slope`, as written by the producing script |
| `v3_corr_calm_days` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_calm_day_share` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_corr_low_surge_days` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `msf_amp_ratio_surge_to_tide` | tide solution diagnostic (long-period constituents, node modulation) |
| `msf_amp_ratio_resid_to_tide` | tide solution diagnostic (long-period constituents, node modulation) |
| `msf_lag_resid_days` | tide solution diagnostic (long-period constituents, node modulation) |
| `v3_disagreement_flag` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_disagreement_reason` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `dmax_mod_MSf_amp_m` | value named `dmax_mod_MSf_amp_m`, as written by the producing script [m] |
| `dmax_mod_Mf_amp_m` | value named `dmax_mod_Mf_amp_m`, as written by the producing script [m] |
| `dmax_mod_Mm_amp_m` | value named `dmax_mod_Mm_amp_m`, as written by the producing script [m] |
| `dmax_mod_dominant` | value named `dmax_mod_dominant`, as written by the producing script |
| `dmax_mod_peak_period_d` | value named `dmax_mod_peak_period_d`, as written by the producing script [days] |
| `v3_resid_mod_dominant` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix |
| `v3_resid_mod_peak_period_d` | comparison of the GTSM water level with surge plus tide (mean-level check); unit is the suffix [days] |
| `mf_node_ratio_tide` | tide solution diagnostic (long-period constituents, node modulation) |
| `mf_node_ratio_tide_utide_plain` | tide solution diagnostic (long-period constituents, node modulation) |
| `mf_node_ratio_v3_resid` | tide solution diagnostic (long-period constituents, node modulation) |
| `mf_band_amp_low_node_tide_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `mf_band_amp_low_node_v3_resid_m` | tide solution diagnostic (long-period constituents, node modulation) [m] |
| `mf_node_v3_closer_to_corrected` | tide solution diagnostic (long-period constituents, node modulation) |

### `data/results/tables_IJC/figvalues/p2_fig02_water_level_components_ijc_values_v10.csv` (9767 rows)

Columns: `panel`, `quantity`, `sea_r2`, `p1_station`, `hyriv`, `water_year`, `value`, `unit`, `n`, `lon`, `lat`.

### `data/results/tables_IJC/figvalues/p2_fig03_seasonal_timing_ijc_values_v3.csv` (10453 rows)

Columns: `panel`, `quantity`, `config_id`, `member`, `window`, `mouth_set`, `variable`, `sea_r2`, `hyriv`, `river`, `name_tr`, `month`, `wy_pos`, `value`, `unit`, `n`, `date_label`, `heat_row`, `y_row`, `lon_mouth`, `lat_mouth`.

### `data/results/tables_IJC/figvalues/p2_fig04_dependence_maps_ijc_values_v1.csv` (688 rows)

Columns: `panel`, `quantity`, `scope`, `null`, `hyriv`, `name`, `sea`, `lon`, `lat`, `lon_drawn`, `lat_drawn`, `value`, `lo`, `hi`, `p_local`, `bh`, `unit`, `flag`, `drawn`, `source_table`, `source_columns`, `synthetic_values_from_hyriv`.

### `data/results/tables_IJC/figvalues/p2_fig05_monthly_joint_counts_ijc_values_v1.csv` (265 rows)

Columns: `panel`, `quantity`, `config_id`, `member`, `window`, `mouth_set`, `level_var`, `scope`, `sea_display`, `month`, `wy_pos`, `value`, `unit`, `n_mouths`, `B_band`.

### `data/results/tables_IJC/figvalues/p2_fig06_lags_ijc_values_v1.csv` (550 rows)

Columns: `panel`, `quantity`, `config_id`, `member`, `window`, `sea_r2`, `hyriv`, `river`, `name_tr`, `block`, `x_quantity`, `x_value`, `x_drawn`, `x_unit`, `value`, `y_drawn`, `lo`, `hi`, `band_source`, `band_drawn`, `lo_lag_table`, `hi_lag_table`, `log_area_block`, `unit`, `n`, `drawn`.

### `data/results/tables_IJC/figvalues/p2_fig07_tail_dependence_ijc_values_v1.csv` (2484 rows)

Columns: `panel`, `measure`, `kind`, `u`, `x_drawn`, `sea`, `sea_label`, `quantity`, `column`, `hyriv`, `river`, `value`, `unit`, `n`, `drawn`.

### `data/results/tables_IJC/figvalues/p2_fig13_validation_ijc_values_v9.csv` (367 rows)

Columns: `panel`, `item`, `radius_km`, `period`, `member`, `sea`, `dam_class`, `hyriv`, `gauge`, `quantity`, `value`, `unit`, `n`, `drawn`, `source`.

### `data/results/tables_IJC/figvalues/p2_figS02_pairing_and_screen_ijc_values_v4.csv` (574 rows)

Columns: `panel`, `element`, `quantity`, `date`, `hyriv`, `station`, `sea_r2`, `day_offset`, `lon`, `lat`, `value`, `unit`, `label`, `colour`, `drawn_as`.

### `data/results/tables_IJC/figvalues/p2_figS03_robustness_matrix_ijc_values_v3.csv` (906 rows)

Columns: `row_index`, `config_id`, `factor`, `factor_drawn`, `level`, `level_drawn`, `phase`, `row_state`, `row_text`, `row_reason_table`, `row_reason_key`, `row_reason_evidence`, `B_row`, `B_row_table`, `B_row_source`, `paired`, `group`, `scope`, `scope_display`, `cell_state`, `col_index`, `x_cm`, `y_cm`, `primary`, `sensitivity`, `diff`, `diff_lo`, `diff_hi`, `diff_scale`, `threshold`, `x`, `colour_class`, `colour_hex`, `excludes_zero`, `exceeds_threshold`, `material_table`, `material_recomputed`, `marker`, `rerun`, `B_used`, `B_common`, `B_interval`, `n_mouths_primary`, `n_mouths_sensitivity`, `null_kind`, `n3_variant`, `source`, `rule`.

### `data/results/tables_IJC/figvalues/p2_table02_mouths_by_sea_values_v4.csv` (620 rows)

Columns: `key`, `block`, `label`, `set`, `sea_r2`, `column`, `statistic`, `value`, `unit`, `n_basis`, `display`, `shown_in_table`, `source`.

### `data/results/tables_IJC/p2_mouth_display_names_v1.csv` (3 rows)

| column | description |
|---|---|
| `hyriv` | HydroRIVERS identifier of the mouth reach (an identifier, not a number; printed 'HYRIV <id>') |
| `label` | display name without the identifier; scripts that print a headline label add ' (HYRIV <id>)' |
| `mouth_set` | A or B (set A is a subset of set B in the master table; B means set B only) |
| `date` | date of the naming decision (ISO) |
| `source` | where the name comes from |

### `data/results/tables_IJC/table02_mouths_by_sea_v4.csv` (29 rows)

| column | description |
|---|---|
| `row_type` | kind of record in a multi-part table |
| `key` | value named `key`, as written by the producing script |
| `label` | value named `label`, as written by the producing script |
| `Black Sea` | value for that sea, formatted as printed in the paper |
| `Sea of Marmara` | value named `Sea of Marmara`, as written by the producing script |
| `Aegean Sea` | value for that sea, formatted as printed in the paper |
| `Mediterranean Sea` | value for that sea, formatted as printed in the paper |
| `All seas` | value for that sea, formatted as printed in the paper |

