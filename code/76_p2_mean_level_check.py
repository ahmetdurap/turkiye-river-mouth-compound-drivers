"""76_p2_mean_level_check.py  Mean-level climatology check of the GTSM v3 water level (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  The P1 check (a) of design spec r3 section 3.2 (task P1c). For every cached GTSM station and UTC day of 1980 to 2024 it forms
      D = twl_dmax - surge_dmax - (tide_dmax_utide_plain - coef_mean)      (m)
  that is total water level minus surge minus the default plain tide (the quantity whose annual median is the level term L_y of spec 3.2;
  D also holds the non-coincidence of the three daily maxima). The two spec 3.1 artefact dates are set missing at all stations
  (whole-date exclusion, D11); missing days are left out of every mean and median. Per mouth (at its P1 station) and per sea it reports:
    seasonal cycle  monthly climatology of D (mean and median by calendar month over 1980 to 2024), its range and months of maximum and
                    minimum, the spec 3.2 criterion (range of monthly medians below 1 cm), the annual and semi-annual harmonic amplitudes
                    and the annual peak month of the monthly means, and the monthly medians of D - L_y (L_y removed year by year);
    trend           annual mean and annual median of D per calendar year (the annual median is L_y recomputed with the plain tide) and
                    ordinary least-squares slopes of both for 1980 to 2024, 1980 to 1992 and 1993 to 2024 (the periods of spec 3.2).
  Sea rows summarise the distinct P1 stations of set-A mouths and, separately, all 379 cached stations by their r2 label. Checks against the
  stored v3_level_offset_annual_m (computed with the nodally corrected tide), the spec 3.2 planning values and the README level-term values
  go to the meta. The script writes no level-term cache (L_y for TWLd is written by the series build) and takes no decision on the
  criterion: the author decides at G1 whether a monthly mean sea level climatology enters as sensitivity (spec 3.2).

Inputs (paths from p2_config.py)
  cache/gtsm_mouth_stations_daily_1980_2024.npz   twl_dmax, surge_dmax (16,437 days x 379 stations), station_index, dates
  cache/gtsm_tide_dmax_1980_2024_r2.npz           tide_dmax_utide_plain (default key, asserted), tide_dmax (check only), coef_mean,
                                                  level_years, v3_level_offset_annual_m (check only), sea (r2 station labels)
  tables/p2_outlets_master_v1.csv                 sets, r2 sea labels, P1 stations

Outputs
  tables/p2_mean_level_check_v1.csv               row_type mouth (77 rows), sea_p1_set_a and sea_all_stations (four seas and all seas)
  tables/p2_mean_level_check_v1_meta.json         definitions, aggregation rules, checks, spec comparison, criterion counts, columns
  logs/76_p2_mean_level_check.log                 timestamped log (appended)

Usage
  python code/76_p2_mean_level_check.py           final run into tables/ (never overwrites: p2_config.fresh gives a free _rN name)
  python code/76_p2_mean_level_check.py --trial   every output into the scratch folder t76_trial

Decisions
  G0 (11 September 2026): D1 to D21 of spec r3 accepted; D3 (TWLd for return periods), D11 (whole-date exclusion), D9 (P1 only).

Created 11 September 2026 (task P1c).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys
import csv
import json
import time
import argparse

import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here if os.path.basename(_here) == "code" else _P2 + "/code")
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t76_trial")
A = ap.parse_args()

if A.trial:
    OUTDIR = C.SCRATCH + "/t76_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_CSV = OUTDIR + "/p2_mean_level_check_v1.csv"
    LOGFILE = OUTDIR + "/76_p2_mean_level_check.log"
else:
    OUT_CSV = C.TABLES + "/p2_mean_level_check_v1.csv"
    LOGFILE = C.LOGS + "/76_p2_mean_level_check.log"
OUT_CSV = C.fresh(OUT_CSV)
OUT_META = os.path.splitext(OUT_CSV)[0] + "_meta.json"
assert not os.path.exists(OUT_META), OUT_META
log = C.logger(LOGFILE)
MASTER_V1 = C.OUTPUTS["OUTLETS_MASTER"]

CRIT_M = 0.01                                            # spec 3.2 (a): range of monthly medians below 1 cm
PERIODS = ((1980, 2024), (1980, 1992), (1993, 2024))     # spec 3.2 trend periods
YEARS = np.arange(1980, 2025)
SPEC = {"trend_median_mm_yr": {"1980_2024": 2.24, "1980_1992": 1.64, "1993_2024": 2.81}, "surge_trend_mm_yr": 0.23,
        "plain_tide_trend_mm_yr": 0.00, "level_term_total_cm": 10.6, "level_term_cm": {"1980": -3.5, "2014": 2.8, "2024": 7.2},
        "tide_series_max_diff_mm": 5.0}


def fmt(x, nd):
    if x is None:
        return ""
    if isinstance(x, (bool, np.bool_)):
        return str(int(x))
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    xf = float(x)
    return "" if not np.isfinite(xf) else ("%.*f" % (nd, xf))


def ols_slope(Y, x):
    """Least-squares slope of each column of Y (rows = x) against x; NaN-free input."""
    xc = x - x.mean()
    return (xc[:, None] * (Y - Y.mean(0))).sum(0) / (xc ** 2).sum()


def harmonics(clim):
    """Annual and semi-annual amplitude of 12 monthly values (rows) and the annual peak month (0.5 to 12.5, 1 = mid January)."""
    ang = 2 * np.pi * (np.arange(12) + 0.5) / 12
    a1 = (2 / 12) * (clim * np.cos(ang)[:, None]).sum(0); b1 = (2 / 12) * (clim * np.sin(ang)[:, None]).sum(0)
    a2 = (2 / 12) * (clim * np.cos(2 * ang)[:, None]).sum(0); b2 = (2 / 12) * (clim * np.sin(2 * ang)[:, None]).sum(0)
    peak = (np.degrees(np.arctan2(b1, a1)) % 360.0) / 30.0 + 0.5
    return np.hypot(a1, b1), peak, np.hypot(a2, b2)


t_start = time.time()
log("=== start 76_p2_mean_level_check%s" % (" (TRIAL: outputs in %s)" % OUTDIR if A.trial else ""))
C.require("CACHE67", "TIDE_R2")
assert os.path.isfile(MASTER_V1), MASTER_V1
checks = {}

# ------------------------------------------------------------------------------------------------ 1. inputs and D
c67 = np.load(C.CACHE67, allow_pickle=True)
z = np.load(C.TIDE_R2, allow_pickle=True)
KEY = C.TIDE_KEY_DEFAULT
assert KEY == "tide_dmax_utide_plain" and KEY in z.files, KEY          # spec 2.1: the loader asserts the key name
S379 = c67["station_index"].astype(np.int64)
assert np.array_equal(S379, z["station_index"].astype(np.int64))
dates = c67["dates"].astype("datetime64[D]")
assert np.array_equal(dates, z["dates"].astype("datetime64[D]")) and dates.size == 16437
assert str(dates[0]) == C.DATES_GTSM[0] and str(dates[-1]) == C.DATES_GTSM[1]
assert np.array_equal(z["level_years"].astype(int), YEARS)
NS = S379.size
twl = c67["twl_dmax"].astype(np.float64)
sur = c67["surge_dmax"].astype(np.float64)
tpl = z[KEY].astype(np.float64)
cmean = z["coef_mean"].astype(np.float64)
for a in (twl, sur, tpl):
    assert np.isfinite(a).all() and a.shape == (16437, NS)
SEA379 = z["sea"].astype(str)
assert np.array_equal(SEA379, np.array([C.sea_r2(float(la), float(lo)) for la, lo in zip(c67["lat"], c67["lon"])]))
D = twl - sur - (tpl - cmean[None, :])
spike = np.isin(dates.astype(str), np.array(C.SPIKE_DATES))
assert int(spike.sum()) == 2
D[spike] = np.nan
yr = dates.astype("datetime64[Y]").astype(int) + 1970
mo = dates.astype("datetime64[M]").astype(int) % 12 + 1
n_used = int((~spike).sum())
log("D = twl_dmax - surge_dmax - (%s - coef_mean): %d days x %d stations, %d days used (spec 3.1 dates %s set missing at all stations)" % (
    KEY, D.shape[0], NS, n_used, ", ".join(C.SPIKE_DATES)))

# ------------------------------------------------------------------------------------------------ 2. per-station statistics
ann_mean = np.vstack([np.nanmean(D[yr == y], axis=0) for y in YEARS])        # 45 x NS
ann_med = np.vstack([np.nanmedian(D[yr == y], axis=0) for y in YEARS])       # L_y with the plain tide
mon_mean = np.vstack([np.nanmean(D[mo == m], axis=0) for m in range(1, 13)])  # 12 x NS
mon_med = np.vstack([np.nanmedian(D[mo == m], axis=0) for m in range(1, 13)])
Dly = D - ann_med[yr - 1980]
mon_med_ly = np.vstack([np.nanmedian(Dly[mo == m], axis=0) for m in range(1, 13)])
del Dly
ST = {
    "d_mean": np.nanmean(D, axis=0), "d_median": np.nanmedian(D, axis=0),
    "clim_med_range": mon_med.max(0) - mon_med.min(0), "clim_med_mmax": mon_med.argmax(0) + 1, "clim_med_mmin": mon_med.argmin(0) + 1,
    "clim_mean_range": mon_mean.max(0) - mon_mean.min(0), "clim_mean_mmax": mon_mean.argmax(0) + 1, "clim_mean_mmin": mon_mean.argmin(0) + 1,
    "climly_med_range": mon_med_ly.max(0) - mon_med_ly.min(0), "climly_med_mmax": mon_med_ly.argmax(0) + 1,
    "climly_med_mmin": mon_med_ly.argmin(0) + 1,
    "ly1980": ann_med[0], "ly2014": ann_med[2014 - 1980], "ly2024": ann_med[-1], "ly_change": ann_med[-1] - ann_med[0],
}
ST["h1_amp"], ST["h1_peak"], ST["h2_amp"] = harmonics(mon_mean)
for a, b in PERIODS:
    sel = (YEARS >= a) & (YEARS <= b)
    ST["tr_mean_%d_%d" % (a, b)] = ols_slope(ann_mean[sel], YEARS[sel].astype(float)) * 1000.0
    ST["tr_med_%d_%d" % (a, b)] = ols_slope(ann_med[sel], YEARS[sel].astype(float)) * 1000.0

# check: the stored offsets are the corrected-tide annual medians without the spike exclusion
tco = z[C.TIDE_KEY_SENSITIVITY].astype(np.float64)
Dc = twl - sur - (tco - cmean[None, :])
ann_med_corr = np.vstack([np.median(Dc[yr == y], axis=0) for y in YEARS])
stored = z["v3_level_offset_annual_m"].astype(np.float64)
checks["stored_offsets_reproduced_corrected_tide_max_abs_mm"] = float("%.6f" % (np.abs(ann_med_corr - stored).max() * 1000))
assert checks["stored_offsets_reproduced_corrected_tide_max_abs_mm"] < 0.001
ST["stored_diff_mm"] = np.abs(ann_med - stored).max(0) * 1000.0
checks["plain_tide_level_term_minus_stored_offsets_max_abs_mm"] = round(float(ST["stored_diff_mm"].max()), 3)
checks["plain_minus_corrected_tide_daily_max_abs_mm"] = round(float(np.abs(tpl - tco).max() * 1000), 3)
Dn = twl - sur - (tpl - cmean[None, :])
ann_med_nomask = np.vstack([np.median(Dn[yr == y], axis=0) for y in YEARS])
checks["whole_date_exclusion_changes_level_term_max_abs_mm"] = round(float(np.abs(ann_med_nomask - ann_med).max() * 1000), 4)
del Dc, Dn, tco
sur_med = np.vstack([np.median(sur[yr == y], axis=0) for y in YEARS])
tpl_med = np.vstack([np.median(tpl[yr == y], axis=0) for y in YEARS])
spec_cmp = [
    dict(item="median over 379 stations of the L_y trend 1980 to 2024 (mm/yr)", spec=SPEC["trend_median_mm_yr"]["1980_2024"],
         this_run=round(float(np.median(ST["tr_med_1980_2024"])), 3)),
    dict(item="median over 379 stations of the L_y trend 1980 to 1992 (mm/yr)", spec=SPEC["trend_median_mm_yr"]["1980_1992"],
         this_run=round(float(np.median(ST["tr_med_1980_1992"])), 3)),
    dict(item="median over 379 stations of the L_y trend 1993 to 2024 (mm/yr)", spec=SPEC["trend_median_mm_yr"]["1993_2024"],
         this_run=round(float(np.median(ST["tr_med_1993_2024"])), 3)),
    dict(item="median over 379 stations of the annual-median surge trend 1980 to 2024 (mm/yr, no exclusion)", spec=SPEC["surge_trend_mm_yr"],
         this_run=round(float(np.median(ols_slope(sur_med, YEARS.astype(float)) * 1000)), 3)),
    dict(item="median over 379 stations of the annual-median plain tide trend 1980 to 2024 (mm/yr)", spec=SPEC["plain_tide_trend_mm_yr"],
         this_run=round(float(np.median(ols_slope(tpl_med, YEARS.astype(float)) * 1000)), 3)),
    dict(item="median over 379 stations of L_2024 - L_1980 (cm)", spec=SPEC["level_term_total_cm"], this_run=round(float(np.median(ST["ly_change"]) * 100), 2)),
    dict(item="median over 379 stations of L_1980 (cm)", spec=SPEC["level_term_cm"]["1980"], this_run=round(float(np.median(ST["ly1980"]) * 100), 2)),
    dict(item="median over 379 stations of L_2014 (cm)", spec=SPEC["level_term_cm"]["2014"], this_run=round(float(np.median(ST["ly2014"]) * 100), 2)),
    dict(item="median over 379 stations of L_2024 (cm)", spec=SPEC["level_term_cm"]["2024"], this_run=round(float(np.median(ST["ly2024"]) * 100), 2)),
    dict(item="plain minus corrected daily maximum tide, max abs (mm)", spec=SPEC["tide_series_max_diff_mm"],
         this_run=checks["plain_minus_corrected_tide_daily_max_abs_mm"]),
]
for s in spec_cmp:
    nd = 1 if "(cm)" in s["item"] or "tide, max abs" in s["item"] else 2
    s["agrees_at_spec_precision"] = bool(round(s["this_run"], nd) == round(s["spec"], nd))
    log("spec check: %s: spec %s, this run %s%s" % (s["item"], s["spec"], s["this_run"], "" if s["agrees_at_spec_precision"] else "  (DIFFERS)"))
checks["spec_comparison"] = spec_cmp
log("checks: stored offsets reproduced with the corrected tide to %.6f mm; plain-tide L_y differs from them by at most %.3f mm; "
    "the whole-date exclusion changes L_y by at most %.4f mm" % (checks["stored_offsets_reproduced_corrected_tide_max_abs_mm"],
                                                                 checks["plain_tide_level_term_minus_stored_offsets_max_abs_mm"],
                                                                 checks["whole_date_exclusion_changes_level_term_max_abs_mm"]))

# cross-check with the level term of the series build (task P1b, script 71), only when its cache exists at run time
MS = C.OUTPUTS["MOUTH_SERIES"]
if os.path.isfile(MS):
    try:
        ms = np.load(MS, allow_pickle=True)
        lsi = ms["level_station_index"].astype(np.int64)
        lt = ms["level_term_plain_m"].astype(np.float64)
        if not (np.array_equal(lsi[:NS], S379) and lt.shape[0] == YEARS.size):
            raise ValueError("station or year order differs")
        checks["series_build_level_term_plain_max_abs_mm"] = round(float(np.abs(lt[:, :NS] - ann_med).max() * 1000), 4)
    except Exception as e:  # noqa: BLE001  (the check is informative only; the table does not depend on it)
        checks["series_build_level_term_plain_max_abs_mm"] = "not compared: %s: %s" % (type(e).__name__, e)
    checks["series_build_file"] = MS
else:
    checks["series_build_level_term_plain_max_abs_mm"] = "not compared: %s did not exist at run time" % MS
log("cross-check with the series build level term (plain tide): %s" % checks["series_build_level_term_plain_max_abs_mm"])

# ------------------------------------------------------------------------------------------------ 3. rows
with open(MASTER_V1, encoding="utf-8") as f:
    M = list(csv.DictReader(f))
assert len(M) == 77
pos = {int(k): j for j, k in enumerate(S379)}

MONTH_COLS = ["m%02d_mean_m" % m for m in range(1, 13)] + ["m%02d_median_m" % m for m in range(1, 13)] + \
             ["m%02d_median_minus_ly_m" % m for m in range(1, 13)]
YEAR_COLS = ["y%d_mean_m" % y for y in YEARS] + ["y%d_median_m" % y for y in YEARS]
COLS = [
    ("row_type", "mouth: one row per set C outlet at its P1 station; sea_p1_set_a: distinct P1 stations of set-A mouths per sea; "
                 "sea_all_stations: all 379 cached stations by their r2 label"),
    ("sea_r2", "r2 sea label of the mouth, or the sea summarised (All seas for the national row)"),
    ("hyriv", "mouth rows: HydroRIVERS HYRIV_ID"),
    ("river_basin_name", "mouth rows: basin name stored by companion reconstruction"),
    ("in_turkiye", "mouth rows: 1 if in Türkiye"),
    ("set_a_pre_g1", "mouth rows: 1 if in set A before the G1 lagoon decision"),
    ("set_b", "mouth rows: 1 if in set B"),
    ("p1_station", "mouth rows: P1 station (0-based netCDF index)"),
    ("n_stations", "stations summarised (1 for mouth rows)"),
    ("n_mouths", "sea_p1_set_a rows: set-A mouths behind the stations"),
    ("n_days_used", "days of 1980 to 2024 used per station (the two spec 3.1 dates are missing)"),
    ("d_mean_m", "mean of D over all days used (m); sea rows: median over stations"),
    ("d_median_m", "median of D over all days used (m); sea rows: median over stations"),
    ("clim_median_range_m", "range (max minus min) of the 12 monthly medians of D (m); sea rows: range of the sea climatology (median over "
                            "stations of the station monthly medians)"),
    ("clim_median_month_max", "calendar month of the largest monthly median (sea rows: of the sea climatology)"),
    ("clim_median_month_min", "calendar month of the smallest monthly median (sea rows: of the sea climatology)"),
    ("clim_median_range_below_1cm", "spec 3.2 (a) criterion, range of monthly medians below 0.01 m: mouth rows 1 or 0; sea rows number of "
                                    "stations meeting it"),
    ("clim_median_range_station_min_m", "sea rows: smallest station range of monthly medians (m)"),
    ("clim_median_range_station_median_m", "sea rows: median station range of monthly medians (m)"),
    ("clim_median_range_station_max_m", "sea rows: largest station range of monthly medians (m)"),
    ("clim_mean_range_m", "range of the 12 monthly means of D (m); sea rows: of the sea climatology of means (median over stations)"),
    ("clim_mean_month_max", "calendar month of the largest monthly mean"),
    ("clim_mean_month_min", "calendar month of the smallest monthly mean"),
    ("annual_harmonic_amp_m", "amplitude of the annual harmonic of the 12 monthly means (m); sea rows: of the sea climatology of means"),
    ("annual_harmonic_peak_month", "month of the annual harmonic maximum (0.5 to 12.5; 1.0 = mid January)"),
    ("semiannual_harmonic_amp_m", "amplitude of the semi-annual harmonic of the 12 monthly means (m)"),
    ("clim_median_minus_ly_range_m", "range of the 12 monthly medians of D - L_y (L_y = annual median of D of the same year) (m); sea rows: "
                                     "of the sea climatology"),
    ("clim_median_minus_ly_month_max", "calendar month of the largest monthly median of D - L_y"),
    ("clim_median_minus_ly_month_min", "calendar month of the smallest monthly median of D - L_y"),
    ("clim_median_minus_ly_range_below_1cm", "the 1 cm criterion on D - L_y: mouth rows 1 or 0; sea rows number of stations"),
    ("trend_annual_mean_mm_yr_1980_2024", "least-squares slope of the annual means of D, 1980 to 2024 (mm per year); sea rows: median over stations"),
    ("trend_annual_mean_mm_yr_1980_1992", "the same, 1980 to 1992"),
    ("trend_annual_mean_mm_yr_1993_2024", "the same, 1993 to 2024"),
    ("trend_annual_median_mm_yr_1980_2024", "least-squares slope of the annual medians of D (L_y), 1980 to 2024 (mm per year); sea rows: median over stations"),
    ("trend_annual_median_mm_yr_1980_1992", "the same, 1980 to 1992"),
    ("trend_annual_median_mm_yr_1993_2024", "the same, 1993 to 2024"),
    ("ly_1980_m", "L_1980, annual median of D in 1980 (m); sea rows: median over stations"),
    ("ly_2014_m", "L_2014 (m)"),
    ("ly_2024_m", "L_2024 (m)"),
    ("ly_change_1980_2024_m", "L_2024 - L_1980 (m); sea rows: median over stations"),
    ("stored_offset_max_abs_diff_mm", "largest absolute difference over the 45 years between L_y and the stored v3_level_offset_annual_m "
                                      "(corrected tide) (mm); sea rows: maximum over stations"),
] + [(c, "monthly mean of D (m); sea rows: median over stations" if c.endswith("_mean_m") and c.startswith("m") else
         "monthly median of D - L_y (m); sea rows: median over stations" if "minus_ly" in c else
         "monthly median of D (m); sea rows: median over stations") for c in MONTH_COLS] + \
    [(c, "annual mean of D (m); sea rows: median over stations" if c.endswith("_mean_m") else
         "annual median of D, L_y (m); sea rows: median over stations") for c in YEAR_COLS] + \
    [("note", "missing-value reason")]
NAMES = [c for c, _ in COLS]


def station_values(j):
    s = {k: v[j] for k, v in ST.items()}
    row = {
        "n_stations": 1, "n_days_used": n_used, "d_mean_m": fmt(s["d_mean"], 4), "d_median_m": fmt(s["d_median"], 4),
        "clim_median_range_m": fmt(s["clim_med_range"], 4), "clim_median_month_max": int(s["clim_med_mmax"]),
        "clim_median_month_min": int(s["clim_med_mmin"]), "clim_median_range_below_1cm": int(s["clim_med_range"] < CRIT_M),
        "clim_mean_range_m": fmt(s["clim_mean_range"], 4), "clim_mean_month_max": int(s["clim_mean_mmax"]), "clim_mean_month_min": int(s["clim_mean_mmin"]),
        "annual_harmonic_amp_m": fmt(s["h1_amp"], 4), "annual_harmonic_peak_month": fmt(s["h1_peak"], 2), "semiannual_harmonic_amp_m": fmt(s["h2_amp"], 4),
        "clim_median_minus_ly_range_m": fmt(s["climly_med_range"], 4), "clim_median_minus_ly_month_max": int(s["climly_med_mmax"]),
        "clim_median_minus_ly_month_min": int(s["climly_med_mmin"]), "clim_median_minus_ly_range_below_1cm": int(s["climly_med_range"] < CRIT_M),
        "ly_1980_m": fmt(s["ly1980"], 4), "ly_2014_m": fmt(s["ly2014"], 4), "ly_2024_m": fmt(s["ly2024"], 4), "ly_change_1980_2024_m": fmt(s["ly_change"], 4),
        "stored_offset_max_abs_diff_mm": fmt(s["stored_diff_mm"], 3),
    }
    for a, b in PERIODS:
        row["trend_annual_mean_mm_yr_%d_%d" % (a, b)] = fmt(s["tr_mean_%d_%d" % (a, b)], 3)
        row["trend_annual_median_mm_yr_%d_%d" % (a, b)] = fmt(s["tr_med_%d_%d" % (a, b)], 3)
    for m in range(12):
        row["m%02d_mean_m" % (m + 1)] = fmt(mon_mean[m, j], 4)
        row["m%02d_median_m" % (m + 1)] = fmt(mon_med[m, j], 4)
        row["m%02d_median_minus_ly_m" % (m + 1)] = fmt(mon_med_ly[m, j], 4)
    for i, y in enumerate(YEARS):
        row["y%d_mean_m" % y] = fmt(ann_mean[i, j], 4)
        row["y%d_median_m" % y] = fmt(ann_med[i, j], 4)
    return row


def sea_values(js):
    js = np.asarray(sorted(js), int)
    med = lambda a: float(np.median(a[js]))  # noqa: E731
    cmed = np.median(mon_med[:, js], axis=1)
    cmean = np.median(mon_mean[:, js], axis=1)
    cly = np.median(mon_med_ly[:, js], axis=1)
    h1, p1, h2 = harmonics(cmean[:, None])
    row = {
        "n_stations": int(js.size), "n_days_used": n_used, "d_mean_m": fmt(med(ST["d_mean"]), 4), "d_median_m": fmt(med(ST["d_median"]), 4),
        "clim_median_range_m": fmt(cmed.max() - cmed.min(), 4), "clim_median_month_max": int(cmed.argmax() + 1),
        "clim_median_month_min": int(cmed.argmin() + 1), "clim_median_range_below_1cm": int((ST["clim_med_range"][js] < CRIT_M).sum()),
        "clim_median_range_station_min_m": fmt(ST["clim_med_range"][js].min(), 4), "clim_median_range_station_median_m": fmt(med(ST["clim_med_range"]), 4),
        "clim_median_range_station_max_m": fmt(ST["clim_med_range"][js].max(), 4),
        "clim_mean_range_m": fmt(cmean.max() - cmean.min(), 4), "clim_mean_month_max": int(cmean.argmax() + 1), "clim_mean_month_min": int(cmean.argmin() + 1),
        "annual_harmonic_amp_m": fmt(h1[0], 4), "annual_harmonic_peak_month": fmt(p1[0], 2), "semiannual_harmonic_amp_m": fmt(h2[0], 4),
        "clim_median_minus_ly_range_m": fmt(cly.max() - cly.min(), 4), "clim_median_minus_ly_month_max": int(cly.argmax() + 1),
        "clim_median_minus_ly_month_min": int(cly.argmin() + 1),
        "clim_median_minus_ly_range_below_1cm": int((ST["climly_med_range"][js] < CRIT_M).sum()),
        "ly_1980_m": fmt(med(ST["ly1980"]), 4), "ly_2014_m": fmt(med(ST["ly2014"]), 4), "ly_2024_m": fmt(med(ST["ly2024"]), 4),
        "ly_change_1980_2024_m": fmt(med(ST["ly_change"]), 4), "stored_offset_max_abs_diff_mm": fmt(ST["stored_diff_mm"][js].max(), 3),
    }
    for a, b in PERIODS:
        row["trend_annual_mean_mm_yr_%d_%d" % (a, b)] = fmt(med(ST["tr_mean_%d_%d" % (a, b)]), 3)
        row["trend_annual_median_mm_yr_%d_%d" % (a, b)] = fmt(med(ST["tr_med_%d_%d" % (a, b)]), 3)
    for m in range(12):
        row["m%02d_mean_m" % (m + 1)] = fmt(cmean[m], 4)
        row["m%02d_median_m" % (m + 1)] = fmt(cmed[m], 4)
        row["m%02d_median_minus_ly_m" % (m + 1)] = fmt(cly[m], 4)
    for i, y in enumerate(YEARS):
        row["y%d_mean_m" % y] = fmt(np.median(ann_mean[i, js]), 4)
        row["y%d_median_m" % y] = fmt(np.median(ann_med[i, js]), 4)
    return row


out = []
for r in M:
    k = int(r["p1_station"])
    base = {"row_type": "mouth", "sea_r2": r["sea_r2"], "hyriv": r["hyriv"], "river_basin_name": r["river_basin_name"], "in_turkiye": r["in_turkiye"],
            "set_a_pre_g1": r["set_a_pre_g1"], "set_b": r["set_b"], "p1_station": k}
    if k in pos:
        base.update(station_values(pos[k]))
    else:
        base.update({"n_stations": 0, "note": "P1 station %d has no plain tide (not in the r2 tide cache; master table v1 p1_tide_available 0)" % k})
    out.append(base)

crit = {}
for scope in ("sea_p1_set_a", "sea_all_stations"):
    for sea in C.SEAS + ("All seas",):
        if scope == "sea_p1_set_a":
            rows = [r for r in M if r["set_a_pre_g1"] == "1" and (sea == "All seas" or r["sea_r2"] == sea)]
            ks = sorted({int(r["p1_station"]) for r in rows})
            assert all(k in pos for k in ks)
            js = [pos[k] for k in ks]
            nm = len(rows)
        else:
            js = [j for j in range(NS) if sea == "All seas" or SEA379[j] == sea]
            nm = ""
        row = {"row_type": scope, "sea_r2": sea, "n_mouths": nm}
        row.update(sea_values(js))
        out.append(row)
        crit["%s | %s" % (scope, sea)] = {"stations": len(js), "range_of_monthly_medians_below_1cm": row["clim_median_range_below_1cm"],
                                          "station_range_min_m": row["clim_median_range_station_min_m"],
                                          "station_range_median_m": row["clim_median_range_station_median_m"],
                                          "station_range_max_m": row["clim_median_range_station_max_m"],
                                          "sea_climatology_range_m": row["clim_median_range_m"], "sea_climatology_month_max": row["clim_median_month_max"],
                                          "sea_climatology_month_min": row["clim_median_month_min"],
                                          "d_minus_ly_below_1cm": row["clim_median_minus_ly_range_below_1cm"],
                                          "trend_annual_median_mm_yr_1980_2024": row["trend_annual_median_mm_yr_1980_2024"]}
        log("%-16s %-13s stations %3d: range of monthly medians below 1 cm at %3d (station median %s m, max %s m); sea climatology range %s m, "
            "max month %d, min month %d; L_y trend median %s mm/yr" % (scope, sea, len(js), row["clim_median_range_below_1cm"],
                                                                       row["clim_median_range_station_median_m"], row["clim_median_range_station_max_m"],
                                                                       row["clim_median_range_m"], row["clim_median_month_max"], row["clim_median_month_min"],
                                                                       row["trend_annual_median_mm_yr_1980_2024"]))

with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=NAMES)
    w.writeheader()
    for row in out:
        w.writerow({k: row.get(k, "") for k in NAMES})

mouth_ok = [r for r in out if r["row_type"] == "mouth" and r.get("n_stations") == 1]
meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/76_p2_mean_level_check.py", "task": "P1c", "trial": bool(A.trial), "g0": C.G0,
    "definition": "D = twl_dmax - surge_dmax - (tide_dmax_utide_plain - coef_mean) per station and UTC day, 1980 to 2024 (m); the spec 3.1 "
                  "dates are missing at all stations; means and medians skip missing days",
    "criterion": "spec r3 3.2 (a): range of the 12 monthly medians of D below 0.01 m (per station)",
    "aggregation": "mouth rows: the P1 station. Sea rows: stations summarised by the median over stations, except the climatology shape columns "
                   "(range, months of maximum and minimum, harmonics), which are computed on the sea climatology (median over stations of the "
                   "station monthly values), the station-range columns (minimum, median, maximum and the count below 1 cm) and "
                   "stored_offset_max_abs_diff_mm (maximum over stations).",
    "trend_method": "ordinary least squares of annual values on calendar year, slope in mm per year",
    "tide_key": KEY, "tide_key_asserted": True,
    "inputs": {"stations": C.CACHE67, "tide": C.TIDE_R2, "master_table": MASTER_V1},
    "outputs": {"csv": OUT_CSV, "meta": OUT_META, "log": LOGFILE},
    "checks": checks,
    "criterion_counts": crit,
    "mouth_rows": {"total": 77, "with_values": len(mouth_ok), "without_values": [r["hyriv"] for r in out if r["row_type"] == "mouth" and r.get("n_stations") == 0],
                   "set_a_with_range_below_1cm": sum(1 for r in mouth_ok if r["set_a_pre_g1"] == "1" and r["clim_median_range_below_1cm"] == 1),
                   "set_a_with_values": sum(1 for r in mouth_ok if r["set_a_pre_g1"] == "1")},
    "columns": dict(COLS),
    "notes": [
        "D is formed from daily maxima, so it contains the level term and the difference between the daily maximum of the sum and the sum of "
        "the daily maxima of tide and surge (definition note; the v3 bound is discussed in the r2 tide meta).",
        "The spec does not state whether the 1 cm criterion is read per station, per sea or nationally; the table gives it per station (mouth "
        "rows) with station counts per sea.",
        "No level-term cache is written here; L_y for TWLd is the series build's file (spec 3.2 rule).",
        "Numbers in the csv have no thousands separators, so the file stays machine-readable.",
        "No P2 or later analysis is run (schedule D9).",
    ],
    "runtime_s": round(time.time() - t_start, 1),
}
with open(OUT_META, "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=1, ensure_ascii=False)
log("wrote %s (%d rows, %d columns) and %s in %.1f s" % (OUT_CSV, len(out), len(NAMES), OUT_META, time.time() - t_start))
