"""71_p2_mouth_series.py  Screened daily mouth series of this study (task P1b of 11 September 2026; spec r3 sections 2.5, 3.1 to 3.3, 3.6
and 3.7; decisions D3, D4, D11 and D16, with D1 and D2 through the master table of task P1a, all accepted at G0).

Purpose
  One file with the daily series that later phases read at the 77 mouths of set C, 1980-01-01 to 2024-12-31 (16,437 UTC days):
  discharge Q from MERRA-2, ERA5 and GloFAS v4 (paired mouths only), water levels at the paired stations with the spike screen of spec
  3.1 (whole-date exclusion as the primary series, station-only rule kept as a sensitivity), the water-year index with the W1 and W2
  masks (spec 2.5), the level term L_y recomputed with the plain tide (spec 3.2) and the spatial blocks of spec 3.7. No threshold,
  dependence statistic, null, copula or return period is computed here (schedule D9).

Inputs (paths from code/p2_config.py; all read only)
  tables/p2_outlets_master_v1.csv (task P1a): sets, labels, flags, P1 and P2 stations, P3 qualifying stations, series file, GloFAS row.
  cache/gtsm_mouth_stations_daily_1980_2024.npz (script 67): surge_dmax and twl_dmax at 379 stations.
  cache/p2_extra_stations_daily_1980_2024_v1.npz (task P1a): surge_dmax and twl_dmax at stations 6475 and 27606 (İzmit P2 and P1).
  cache/gtsm_tide_dmax_1980_2024_r2.npz (script 68 r2): tide_dmax_utide_plain (default tide, key asserted), tide_dmax (nodally
    corrected, sensitivity), coef_mean, level_years and v3_level_offset_annual_m (used only for a reproduction check).
  companion reconstruction: cache/outlets_daily_merra2_v1d3.npz, cache/outlets_daily_era5_v1d3.npz, cache/glofas_paired_v1.npy and its _index.npz,
    cache/reach_table.npz (m2_i, only for a block-rule variant in the meta).

Method
  1. Calendar (D16): water year wy = calendar year if month >= 9, else calendar year - 1 (water year y runs from 1 September y to
     31 August y + 1). W1 = water years 1981 to 2023 (asserted 15,706 days), W2 = 1997 to 2022 (asserted 9,496 days).
  2. Spike detection (spec 3.1 step 1), per station s and variable x in (surge_dmax, twl_dmax) at the 379 cached and the 2 extra
     stations: p99_s = 99th percentile of x_s over 1980 to 2024 (numpy linear); day t is flagged if x_s(t) > max(5 p99_s, 0.5 m) and
     x_s(t - 1) < 2 p99_s and x_s(t + 1) < 2 p99_s. A neighbour outside the record or missing counts as below 2 p99_s (missing days are
     non-exceedances, spec 3.1); the variant that never flags the first or last day is compared in the meta. Detected dates are the
     union over stations and both variables.
  3. Whole-date exclusion (spec 3.1 step 2, primary, D11): every detected date is missing at every station in every water-level
     variable (S, TWL, TWLd, ST, ST_corr, extra stations). Station-only rule (sensitivity): only the flagged station-days are missing,
     surge flags for S, ST and ST_corr, total water level flags for TWL and TWLd. Caches stay unchanged; Q is not screened.
  4. Level term (spec 3.2; year convention G1-4, option --level-years): L_y(s) = median over level year y of
     twl_dmax - surge_dmax - (tide - coef_mean), on the screened series (detected dates left out), with tide_dmax_utide_plain (primary)
     and with tide_dmax (only for ST_corr). A median uses only the days of its own level year.
     water (default, G1-4): level years = the complete water years 1980 to 2023 (1 September 1980 to 31 August 2024); each date takes the
       L_y of its water year, and the dates of the partial water years 1979 (1980-01-01 to 1980-08-31) and 2024 (2024-09-01 to
       2024-12-31), outside W1 and W2, take the L_y of 1980 and 2023; L_ref(s) = mean of L_y over water years 2020 to 2023 (the complete
       water years inside the reference period 2020 to 2024). L_y steps on 1 September.
     calendar (series v1): level years = calendar years 1980 to 2024 (level_years of script 68); L_ref(s) = mean of L_y over 2020 to
       2024; L_y steps on 1 January.
     Checks: the corrected tide on all days per calendar year reproduces the stored v3_level_offset_annual_m; screened against all-day
     L_y difference; L_y changes only on the step day of consecutive level years; with water years, the calendar-year term, its 1 January
     step and alternative reference years are recorded as diagnostics.
  5. Station variables (spec 3.2, 3.3; D3): S = surge_dmax; TWL = twl_dmax; TWLd = twl_dmax - L_y + L_ref;
     ST = (tide_dmax_utide_plain - coef_mean) + surge_dmax + L_y; ST_corr = (tide_dmax - coef_mean) + surge_dmax + L_y,corr (tide
     sensitivity). A station without tide (the 2 extra stations) has TWLd, ST and ST_corr missing.
  6. Mouth series (spec 2.4, 4.8): P1 nearest qualifying station (primary): S, TWL, TWLd, ST, ST_corr. P2 second-nearest: S, TWLd.
     P3 daily maximum over the qualifying stations within 25 km: S, TWLd (daily maximum of the station series; missing where no
     station qualifies, İzmit). Station-only values on the detected dates: for P3 the maximum over the stations not flagged.
  7. G1 assertions (spec 3.1), each raising AssertionError: (a) detection returns exactly 1997-04-22 and 2001-01-27; (b) the masked
     station-days (missing after the screen, present before) are identical across variables, at the stations and in the mouth
     series, and equal the detected dates at every column with data; values on other days are unchanged; (c) no screened station or
     mouth series has its 1980 to 2024 maximum on a detected date; (d) detection rerun on the screened surge_dmax and twl_dmax finds
     no new date (no flagged station-day at all).
  8. Discharge (D4, spec 2.2, 3.6): companion reconstruction rows by p1_outlet_row (hyriv asserted in both member files); days before the first valid
     day (spin-up flag) or outside the stored record are missing; dates as stored. GloFAS v4 by glofas_npy_row (hyriv asserted), days
     whose filled flag is False are missing. Asserted: no missing day for MERRA-2 in W1, ERA5 in W2, GloFAS in W1 and W2 at paired
     mouths; no negative Q. The lag window of spec 3.6 (-3 to +10 d) is recorded in the meta, not applied.
  9. Spatial blocks (spec 3.7): mouths sharing the P1 station or the MERRA-2 cell of the mouth (nearest cell centre of the 0.5 by
     0.625 degree grid at the reach downstream end) form one block (connected components), computed within set C, set B and set A
     before G1. This rule reproduces the reviewer diagnostic of 47 blocks in set B (18, 5, 9, 15) and 43 in set A.

Outputs (never overwritten: an existing name gets a free _r2, _r3 ... variant from p2_config.fresh)
  cache/p2_mouth_series_v2.npz (compressed) and cache/p2_mouth_series_v2_meta.json (the same meta as the npz key "meta"), water years
    (default, G1-4); with --level-years calendar the v1 name family cache/p2_mouth_series_v1.npz (a free _rN name; v1 itself is kept).
    Arrays of series are days x mouths (16,437 x 77, float32), mouths in master-table order; m for water levels, m3 s-1 for Q.
    Calendar: dates, calendar_year, month, day, doy, water_year, wy_day (0 on 1 September), is_feb29, w1, w2.
    Mouths: hyriv, p1_outlet_row, river_basin_name, sea_r2, sea_dao, upland_km2, in_turkiye, set_a_pre_g1, set_b, set_c, dam_flag,
      incomplete_basin_flag, lagoon_flag_pre_g1, distant_pairing_flag, glofas_paired, glofas_npy_row (-1 if unpaired), p1_station,
      p2_station, p1_tide_available, p2_tide_available, p3_station_list with p3_station_ptr (stations of mouth i are
      p3_station_list[p3_station_ptr[i]:p3_station_ptr[i + 1]]), m2_cell_i, m2_cell_j, block_set_c, block_set_b, block_set_a_pre_g1
      (-1 outside the set).
    Discharge: Q_merra2, Q_era5, Q_glofas.
    Water levels, whole-date exclusion: S_p1, TWL_p1, TWLd_p1, ST_p1, STcorr_p1, S_p2, TWLd_p2, S_p3, TWLd_p3.
    Screen: detected_dates, detected_day_index, screen_date_mask (16,437); for every water-level series V: V_stationonly_on_detected
      (detected dates x mouths, the value under the station-only rule) and V_stationonly_flag (True where that rule sets it missing);
      det_variable, det_station, det_date, det_value_m, det_p99_m, det_prev_m, det_next_m (one entry per flagged station-day).
    Level term: level_years (water years 1980 to 2023, 44; calendar years 1980 to 2024, 45), level_year_convention, level_row_of_day
      (16,437), level_station_index (381: 379 cached then 2 extra), level_term_plain_m and level_term_corr_m (level years x 381),
      level_ref_plain_m and level_ref_corr_m (381), L_p1_plain_m (level years x 77), Lref_p1_plain_m (77), L_p2_plain_m, Lref_p2_plain_m.
    meta: JSON (G0 and G1 records, decisions applied, conventions, key dictionary, detection, assertions, checks, level term with the
      year-convention diagnostics, NaN counts, blocks, byte comparison with series v1, set A after G1 from master v3 when present).
  logs/71_p2_mouth_series.log (timestamped). With --trial every output goes to the scratch folder t71_trial instead.

Usage
  python code/71_p2_mouth_series.py [--trial] [--level-years water|calendar]     (default water: cache/p2_mouth_series_v2.npz)
  Reading the station-only sensitivity of a series V:
    z = np.load(path); V_so = z["S_p1"].copy(); V_so[z["detected_day_index"]] = z["S_p1_stationonly_on_detected"]

Revised 11 September 2026 (G1 decisions, G1-4, author reply "accept"; previous version
code/_prev/71_p2_mouth_series_pre_g1decisions_2026-09-11.py): option --level-years with water years from 1 September as the new default
(level years = complete water years 1980 to 2023, L_ref over water years 2020 to 2023, the partial water years 1979 and 2024 take the
adjacent complete year) and calendar years still selectable; output cache/p2_mouth_series_v2.npz for water years (calendar years keep the
v1 name family with a free _rN); new keys level_year_convention and level_row_of_day; the meta records G1, the year-convention
diagnostics, the byte comparison with series v1 and set A after G1 (master v3). Spike screen, the four G1 assertions, discharge and every
series that does not use the level term are unchanged; with calendar years every array equals series v1 byte for byte.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys
import csv
import json
import time
import argparse
import datetime as dt

import numpy as np

CODE_DIR = _P2 + "/code"
sys.path.insert(0, CODE_DIR)
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t71_trial")
ap.add_argument("--level-years", choices=("water", "calendar"), default="water",
                help="year convention of the level term L_y: water years from 1 September (default, G1-4) or calendar years (series v1)")
A = ap.parse_args()
WATER = A.level_years == "water"
BASE_NPZ = C.OUTPUTS["MOUTH_SERIES_V2"] if WATER else C.OUTPUTS["MOUTH_SERIES"]   # calendar years keep the v1 name family (free _rN)

if A.trial:
    OUTDIR = C.SCRATCH + "/t71_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_NPZ = C.fresh(OUTDIR + "/" + os.path.basename(BASE_NPZ))
    LOGFILE = OUTDIR + "/71_p2_mouth_series.log"
else:
    OUT_NPZ = C.fresh(BASE_NPZ)
    LOGFILE = C.LOGS + "/71_p2_mouth_series.log"
OUT_META = os.path.splitext(OUT_NPZ)[0] + "_meta.json"
assert not os.path.exists(OUT_META), "meta sidecar exists already: %s" % OUT_META
log = C.logger(LOGFILE)
T0 = time.time()

EXPECTED_DATES = ["1997-04-22", "2001-01-27"]          # spec 3.1
W1_YEARS, W2_YEARS = (1981, 2023), (1997, 2022)        # spec 2.5
W1_DAYS, W2_DAYS = 15706, 9496
N_DAYS = 16437
LREF_YEARS = (2020, 2024)                              # spec 3.2
LAG_WINDOW_D = (-3, 10)                                # spec 3.6 and 4.1, recorded only
M2_DLAT, M2_DLON = 0.5, 0.625                          # MERRA-2 grid (spec 3.7 block rule)
D0 = np.datetime64("1980-01-01")


def fmtn(n):
    return "{:,}".format(int(n))


def file_info(p):
    st = os.stat(p)
    return {"path": p, "bytes": st.st_size, "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime))}


def as_days(strings):
    return np.array([np.datetime64(s[:10]) for s in strings], dtype="datetime64[D]")


log("=== 71_p2_mouth_series start (%s; level years %s); output %s" % ("trial" if A.trial else "project", A.level_years, OUT_NPZ))
C.require("CACHE67", "TIDE_R2", "P1_OUTLETS_MERRA2", "P1_OUTLETS_ERA5", "P1_GLOFAS_NPY", "P1_GLOFAS_INDEX", "P1_REACH_TABLE")
for p in (C.OUTPUTS["OUTLETS_MASTER"], C.OUTPUTS["OUTLETS_MASTER_META"], C.OUTPUTS["EXTRA_STATIONS"]):
    assert os.path.isfile(p), "missing P1a output %s" % p

# ------------------------------------------------------------------------------------------------ 1. master table
rows = list(csv.DictReader(open(C.OUTPUTS["OUTLETS_MASTER"], encoding="utf-8")))
NM = len(rows)
assert NM == 77, NM


def col(name, typ=str, missing=None):
    out = []
    for r in rows:
        v = r[name]
        out.append(missing if v == "" else typ(v))
    return out


hyriv = np.array(col("hyriv", int), dtype=np.int64)
p1_outlet_row = np.array(col("p1_outlet_row", int), dtype=np.int32)
basin = np.array(col("river_basin_name", str, ""), dtype="<U24")
sea_r2 = np.array(col("sea_r2"), dtype="<U13")
sea_dao = np.array(col("sea_dao"), dtype="<U13")
upland = np.array(col("upland_km2", float), dtype=np.float64)
lon_m = np.array(col("lon_mouth", float)); lat_m = np.array(col("lat_mouth", float))
flag = {k: np.array(col(k, int), dtype=bool) for k in ("in_turkiye", "set_a_pre_g1", "set_b", "set_c", "dam_flag", "incomplete_basin_flag",
                                                       "lagoon_flag_pre_g1", "distant_pairing_flag", "glofas_paired", "p1_tide_available",
                                                       "p2_tide_available")}
glofas_row = np.array(col("glofas_npy_row", lambda v: int(float(v)), -1), dtype=np.int64)
p1_st = np.array(col("p1_station", int), dtype=np.int32)
p2_st = np.array(col("p2_station", int), dtype=np.int32)
p1_file = col("p1_series_file"); p2_file = col("p2_series_file")
p3_sets = [[int(s) for s in r["p3_qualifying_stations"].split(";")] if r["p3_qualifying_stations"] else [] for r in rows]
assert flag["set_c"].sum() == 77 and flag["set_b"].sum() == 63 and flag["set_a_pre_g1"].sum() == 59
assert (flag["glofas_paired"] == (glofas_row >= 0)).all()
log("master table: %d mouths (set C %d, set B %d, set A before G1 %d), GloFAS paired %d" % (
    NM, flag["set_c"].sum(), flag["set_b"].sum(), flag["set_a_pre_g1"].sum(), flag["glofas_paired"].sum()))

# ------------------------------------------------------------------------------------------------ 2. calendar and windows
dates = D0 + np.arange(N_DAYS).astype("timedelta64[D]")
assert str(dates[-1]) == "2024-12-31"
cal_year = dates.astype("datetime64[Y]").astype(int) + 1970
month = dates.astype("datetime64[M]").astype(int) % 12 + 1
day = (dates - dates.astype("datetime64[M]")).astype(int) + 1
doy = (dates - dates.astype("datetime64[Y]")).astype(int) + 1
water_year = np.where(month >= 9, cal_year, cal_year - 1)
wy_start = np.array([np.datetime64("%04d-09-01" % y) for y in water_year], dtype="datetime64[D]")
wy_day = (dates - wy_start).astype(int)
is_feb29 = (month == 2) & (day == 29)
w1 = (water_year >= W1_YEARS[0]) & (water_year <= W1_YEARS[1])
w2 = (water_year >= W2_YEARS[0]) & (water_year <= W2_YEARS[1])
assert w1.sum() == W1_DAYS and w2.sum() == W2_DAYS, (w1.sum(), w2.sum())
assert str(dates[w1][0]) == "1981-09-01" and str(dates[w1][-1]) == "2024-08-31"
assert str(dates[w2][0]) == "1997-09-01" and str(dates[w2][-1]) == "2023-08-31"
assert wy_day.min() == 0 and wy_day.max() == 365
log("calendar: %s days; W1 %s days (%s to %s), W2 %s days (%s to %s)" % (fmtn(N_DAYS), fmtn(w1.sum()), dates[w1][0], dates[w1][-1],
                                                                     fmtn(w2.sum()), dates[w2][0], dates[w2][-1]))

ASSERTIONS = []


def g1_assert(name, cond, detail):
    """G1 assertion of spec 3.1: record, log and raise AssertionError when it fails (works under python -O too)."""
    ASSERTIONS.append({"assertion": name, "ok": bool(cond), "detail": detail})
    log("G1 assertion %-58s %s  %s" % (name, "PASS" if cond else "FAIL", json.dumps(detail, ensure_ascii=False)))
    if not cond:
        raise AssertionError("G1 assertion failed: %s: %s" % (name, detail))


CHECKS = {}


def check(name, cond, detail):
    """Input or consistency check (not a G1 assertion); raises AssertionError when it fails."""
    CHECKS[name] = {"ok": bool(cond), "detail": detail}
    log("check %-64s %s  %s" % (name, "ok" if cond else "FAILED", json.dumps(detail, ensure_ascii=False)))
    if not cond:
        raise AssertionError("check failed: %s: %s" % (name, detail))


# ------------------------------------------------------------------------------------------------ 3. station caches and tide
z67 = np.load(C.CACHE67, allow_pickle=True)
zx = np.load(C.OUTPUTS["EXTRA_STATIONS"], allow_pickle=True)
zt = np.load(C.TIDE_R2, allow_pickle=True)
check("dates equal in cache 67, extra cache and tide r2", all(np.array_equal(z["dates"].astype("datetime64[D]"), dates) for z in (z67, zx, zt)),
      {"days": N_DAYS, "first": str(dates[0]), "last": str(dates[-1])})
st67 = z67["station_index"].astype(np.int64); stx = zx["station_index"].astype(np.int64)
check("tide r2 stations and coordinates equal cache 67", np.array_equal(zt["station_index"], z67["station_index"]) and np.array_equal(zt["lon"], z67["lon"])
      and np.array_equal(zt["lat"], z67["lat"]), {"stations": int(st67.size)})
check("extra stations not in cache 67", not (set(st67.tolist()) & set(stx.tolist())), {"extra": stx.tolist()})
st_all = np.concatenate([st67, stx]); NS = st_all.size; N67 = st67.size
col_of = {int(s): i for i, s in enumerate(st_all)}
TIDE_KEY, TIDE_KEY_SENS = C.TIDE_KEY_DEFAULT, C.TIDE_KEY_SENSITIVITY
check("tide keys read by explicit name (spec 2.1, 3.3)", TIDE_KEY == "tide_dmax_utide_plain" and TIDE_KEY_SENS == "tide_dmax" and TIDE_KEY in zt.files
      and TIDE_KEY_SENS in zt.files, {"default": TIDE_KEY, "sensitivity": TIDE_KEY_SENS})
surge = np.hstack([z67["surge_dmax"], zx["surge_dmax"]]).astype(np.float64)
twl = np.hstack([z67["twl_dmax"], zx["twl_dmax"]]).astype(np.float64)
tide_p = np.full((N_DAYS, NS), np.nan); tide_p[:, :N67] = zt[TIDE_KEY]
tide_c = np.full((N_DAYS, NS), np.nan); tide_c[:, :N67] = zt[TIDE_KEY_SENS]
cm = np.full(NS, np.nan); cm[:N67] = zt["coef_mean"]
has_tide = np.zeros(NS, bool); has_tide[:N67] = True
check("no missing input value (surge, total water level, both tides at the 379)", np.isfinite(surge).all() and np.isfinite(twl).all()
      and np.isfinite(tide_p[:, :N67]).all() and np.isfinite(tide_c[:, :N67]).all() and np.isfinite(cm[:N67]).all(), {"stations": NS})
mismatch = []
for i in range(NM):
    for st, fl, ta, role in ((p1_st[i], p1_file[i], flag["p1_tide_available"][i], "P1"), (p2_st[i], p2_file[i], flag["p2_tide_available"][i], "P2")):
        in67 = int(st) in set(st67.tolist())
        if int(st) not in col_of or in67 != fl.endswith("gtsm_mouth_stations_daily_1980_2024.npz") or bool(ta) != bool(has_tide[col_of[int(st)]]):
            mismatch.append((int(hyriv[i]), role, int(st)))
    for st in p3_sets[i]:
        if st not in set(st67.tolist()):
            mismatch.append((int(hyriv[i]), "P3", st))
check("P1, P2 and P3 stations found in the caches named by the master table, tide flags agree", not mismatch, {"mismatches": mismatch})

# ------------------------------------------------------------------------------------------------ 4. spike detection (spec 3.1 step 1)


def detect(x, flag_edges=True):
    """Station rule of spec 3.1 on days x stations (NaN allowed): flag t if x(t) > max(5 p99, 0.5 m) and both neighbours < 2 p99.
    A neighbour outside the record or missing counts as below 2 p99. Returns (flags, p99)."""
    p99 = np.nanpercentile(x, 99, axis=0)
    thr = np.maximum(5.0 * p99, 0.5); lim = 2.0 * p99
    prev = np.full_like(x, -np.inf); prev[1:] = x[:-1]
    nxt = np.full_like(x, -np.inf); nxt[:-1] = x[1:]
    prev[np.isnan(prev)] = -np.inf; nxt[np.isnan(nxt)] = -np.inf
    with np.errstate(invalid="ignore"):
        f = (x > thr) & (prev < lim) & (nxt < lim)
    if not flag_edges:
        f[0] = False; f[-1] = False
    return f, p99


raw_in = {"surge_dmax": surge, "twl_dmax": twl}
FLAGS, P99, DET = {}, {}, []
detection = {}
for var, x in raw_in.items():
    f, p99 = detect(x)
    f_noedge, _ = detect(x, flag_edges=False)
    FLAGS[var], P99[var] = f, p99
    t, s = np.nonzero(f)
    for ti, si in zip(t.tolist(), s.tolist()):
        DET.append({"variable": var, "station": int(st_all[si]), "date": str(dates[ti]), "value_m": round(float(x[ti, si]), 4),
                    "p99_m": round(float(p99[si]), 4), "prev_m": round(float(x[ti - 1, si]), 4) if ti > 0 else None,
                    "next_m": round(float(x[ti + 1, si]), 4) if ti < N_DAYS - 1 else None, "extra_station": bool(si >= N67)})
    detection[var] = {"flagged_station_days_381": int(f.sum()), "flagged_station_days_379_cached": int(f[:, :N67].sum()),
                      "flagged_station_days_2_extra": int(f[:, N67:].sum()), "dates": sorted(set(str(d) for d in dates[t])),
                      "stations": sorted(set(int(st_all[si]) for si in s)), "edge_variant_equal": bool(np.array_equal(f, f_noedge))}
    log("detection %s: %d flagged station-days (%d at the 379 cached, %d at the 2 extra) on %s; edge variant equal %s" % (
        var, f.sum(), f[:, :N67].sum(), f[:, N67:].sum(), detection[var]["dates"], detection[var]["edge_variant_equal"]))
det_dates = sorted(set(d["date"] for d in DET))
check("spec 3.1 counts at the 379 cached stations (15 surge, 9 total water level station-days)",
      detection["surge_dmax"]["flagged_station_days_379_cached"] == 15 and detection["twl_dmax"]["flagged_station_days_379_cached"] == 9,
      {"surge": detection["surge_dmax"]["flagged_station_days_379_cached"], "twl": detection["twl_dmax"]["flagged_station_days_379_cached"]})
g1_assert("(a) detection returns exactly the two dates", det_dates == EXPECTED_DATES, {"detected": det_dates, "expected": EXPECTED_DATES})
det_idx = np.array([int(np.where(dates == np.datetime64(d))[0][0]) for d in det_dates], dtype=np.int32)
screen = np.zeros(N_DAYS, bool); screen[det_idx] = True
ND = det_idx.size
for var in FLAGS:
    check("flags of %s only on detected dates" % var, not FLAGS[var][~screen].any(), {"flags_off_dates": int(FLAGS[var][~screen].sum())})

# ------------------------------------------------------------------------------------------------ 5. level term (spec 3.2)
uy = np.arange(1980, 2025)
check("tide r2 level_years are calendar years 1980 to 2024", np.array_equal(zt["level_years"].astype(int), uy), {"n": int(uy.size)})
yidx = cal_year - 1980
# year convention of the level term (G1-4): water years from 1 September (default) or calendar years (series v1)
WY_LEVEL = np.arange(1980, 2024)                               # complete water years of the record: 1 September 1980 to 31 August 2024
if WATER:
    LY, DAY_YEAR = WY_LEVEL, water_year
    LROW = np.clip(water_year - 1980, 0, WY_LEVEL.size - 1)    # partial water years 1979 and 2024 take the adjacent complete water year
    LREF_Y = (2020, 2023)                                      # the complete water years inside the reference period 2020 to 2024
else:
    LY, DAY_YEAR, LROW, LREF_Y = uy, cal_year, yidx, LREF_YEARS
check("level-year rows cover every day; every level year is complete", bool((LROW >= 0).all() and (LROW < LY.size).all())
      and all(int((DAY_YEAR == y).sum()) >= 365 for y in LY.tolist()),
      {"convention": A.level_years, "level_years": [int(LY[0]), int(LY[-1])], "reference_years": list(LREF_Y),
       "days_taking_an_adjacent_year": int((DAY_YEAR != LY[LROW]).sum())})


def level_term(tide, screened, years=None, day_year=None):
    """Median per station over each level year of twl_dmax - surge_dmax - (tide - coef_mean); detected dates left out when screened.
    years: the level years (rows, default LY); day_year: the year of each day under that convention (default DAY_YEAR). A median uses
    only the days of its own year."""
    years = LY if years is None else years
    day_year = DAY_YEAR if day_year is None else day_year
    L = np.full((years.size, NS), np.nan)
    resid = twl[:, :N67] - surge[:, :N67] - (tide[:, :N67] - cm[None, :N67])
    if screened:
        resid[screen] = np.nan
    for k, y in enumerate(years.tolist()):
        L[k, :N67] = np.nanmedian(resid[day_year == y], axis=0)
    return L


L_plain = level_term(tide_p, True); L_corr = level_term(tide_c, True)
L_plain_all = level_term(tide_p, False)
L_corr_all = level_term(tide_c, False, uy, cal_year)           # calendar years: the stored offsets are per calendar year (input check)
stored = zt["v3_level_offset_annual_m"].astype(np.float64)
d_rep = float(np.abs(L_corr_all[:, :N67] - stored).max())
check("corrected tide on all days reproduces the stored v3_level_offset_annual_m", d_rep < 1e-6, {"max_abs_diff_m": d_rep})
ry = (LY >= LREF_Y[0]) & (LY <= LREF_Y[1])
Lref_plain = L_plain[ry].mean(0); Lref_corr = L_corr[ry].mean(0)


def trend_mm(L, years):
    return np.polyfit(years.astype(float), L, 1)[0] * 1000.0


TR = "%d_%d" % (LY[0], LY[-1])
STEP_DAY = "1_september" if WATER else "1_january"
steps = np.abs(np.diff(L_plain[:, :N67], axis=0))
Ld_day = L_plain[LROW][:, :N67]
chg = np.any(Ld_day[1:] != Ld_day[:-1], axis=1)
del Ld_day
chg_dates = dates[1:][chg]
md_ok = (month[1:][chg] == (9 if WATER else 1)) & (day[1:][chg] == 1)
check("L_y changes only on %s, once per change of level year" % STEP_DAY.replace("_", " "), int(chg.sum()) == LY.size - 1 and bool(md_ok.all()),
      {"days_with_a_change": int(chg.sum()), "expected": int(LY.size - 1), "first": str(chg_dates[0]), "last": str(chg_dates[-1])})


def q3(a):
    return {"median": float(np.median(a)), "p95": float(np.percentile(a, 95)), "max": float(np.max(a))}


level_checks = {
    "year_convention": "water years from 1 September (G1-4)" if WATER else "calendar years (series v1 convention)",
    "level_years_first_last_n": [int(LY[0]), int(LY[-1]), int(LY.size)],
    "partial_years_rule": ("days of the partial water years 1979 (1980-01-01 to 1980-08-31) and 2024 (2024-09-01 to 2024-12-31) take L_y of "
                           "the adjacent complete water year (1980 and 2023); both lie outside W1 and W2" if WATER else "none: calendar years 1980 to 2024 are complete"),
    "L_ref_years": list(LREF_Y),
    "stored_corrected_reproduced_max_abs_diff_m": d_rep,
    "plain_minus_corrected_screened_max_abs_m": float(np.abs(L_plain - L_corr)[:, :N67].max()),
    "screened_minus_all_days_plain_max_abs_m": float(np.abs(L_plain - L_plain_all)[:, :N67].max()),
    "screened_minus_all_days_plain_station_years_changed": int((np.abs(L_plain - L_plain_all)[:, :N67] > 0).sum()),
    "trend_mm_per_yr_plain_" + TR: {"median": float(np.median(trend_mm(L_plain[:, :N67], LY))), "min": float(trend_mm(L_plain[:, :N67], LY).min()),
                                    "max": float(trend_mm(L_plain[:, :N67], LY).max())},
    "trend_mm_per_yr_stored_corrected": float(np.median(trend_mm(stored, uy))),
    "trend_mm_per_yr_plain_1980_1992": float(np.median(trend_mm(L_plain[LY <= 1992, :N67], LY[LY <= 1992]))),
    "trend_mm_per_yr_plain_1993_%d" % LY[-1]: float(np.median(trend_mm(L_plain[LY >= 1993, :N67], LY[LY >= 1993]))),
    "median_over_stations_m": {str(y): float(np.median(L_plain[y - int(LY[0]), :N67])) for y in (1980, 2014, int(LY[-1]))},
    "L_ref_plain_m": {"median": float(np.median(Lref_plain[:N67])), "min": float(Lref_plain[:N67].min()), "max": float(Lref_plain[:N67].max())},
    "year_to_year_step_abs_m_at_" + STEP_DAY: q3(steps),
    "year_to_year_steps_n": int(steps.size),
    "days_on_which_L_changes": {"n": int(chg.sum()), "first": str(chg_dates[0]), "last": str(chg_dates[-1])},
}
if WATER:
    Lp_cal = level_term(tide_p, True, uy, cal_year)
    st_cal = np.abs(np.diff(Lp_cal[:, :N67], axis=0))
    dif = np.abs(Lp_cal[yidx[w1]][:, :N67] - L_plain[LROW[w1]][:, :N67])
    rc = (uy >= LREF_YEARS[0]) & (uy <= LREF_YEARS[1])
    alt = L_plain[(LY >= 2019) & (LY <= 2023)].mean(0)
    level_checks["year_convention_diagnostics_mm"] = {
        "calendar_year_step_abs_at_1_january": q3(st_cal * 1000),
        "w1_daily_abs_difference_calendar_minus_water_year_L": q3(dif * 1000),
        "L_ref_abs_difference_water_years_2019_2023_minus_2020_2023": q3(np.abs(alt - Lref_plain)[:N67] * 1000),
        "L_ref_abs_difference_calendar_2020_2024_minus_water_years_2020_2023": q3(np.abs(Lp_cal[rc].mean(0) - Lref_plain)[:N67] * 1000),
        "note": "diagnostics of the year convention only (calendar-year term as in series v1, alternative reference years); the series use the water-year term"}
    del Lp_cal, dif
log("level term: %s" % json.dumps(level_checks))

# ------------------------------------------------------------------------------------------------ 6. station variables, screen and G1 (b) to (d)
Ld_p = L_plain[LROW]; Ld_c = L_corr[LROW]                     # level term of each date under the year convention
RAW = {"S": surge, "TWL": twl, "TWLd": twl - Ld_p + Lref_plain[None, :], "ST": (tide_p - cm[None, :]) + surge + Ld_p,
       "STcorr": (tide_c - cm[None, :]) + surge + Ld_c}
del Ld_p, Ld_c
FLAG_OF = {"S": "surge_dmax", "TWL": "twl_dmax", "TWLd": "twl_dmax", "ST": "surge_dmax", "STcorr": "surge_dmax"}
SCR = {}
for v, r in RAW.items():
    s = r.copy(); s[screen] = np.nan; SCR[v] = s
HAS = {v: np.isfinite(r).all(axis=0) for v, r in RAW.items()}
for v, r in RAW.items():
    check("%s: every station column complete or entirely missing" % v, bool((np.isfinite(r).all(axis=0) | np.isnan(r).all(axis=0)).all()),
          {"columns_with_data": int(HAS[v].sum())})

masked, detail_b = {}, {}
for v in RAW:
    m = np.isnan(SCR[v]) & ~np.isnan(RAW[v])
    unchanged = np.array_equal(SCR[v][~screen], RAW[v][~screen], equal_nan=True)
    expect = screen[:, None] & HAS[v][None, :]
    masked[v] = m
    detail_b[v] = {"masked_station_days": int(m.sum()), "columns_with_data": int(HAS[v].sum()), "equals_detected_dates_x_columns": bool(np.array_equal(m, expect)),
                   "other_days_unchanged": bool(unchanged)}
common = np.logical_and.reduce([HAS[v] for v in RAW])
same_common = all(np.array_equal(masked[v][:, common], masked["S"][:, common]) for v in RAW)
same_extra = np.array_equal(masked["S"][:, ~common], masked["TWL"][:, ~common])
g1_assert("(b) masked station-days identical across variables (stations)",
          same_common and same_extra and all(d["equals_detected_dates_x_columns"] and d["other_days_unchanged"] for d in detail_b.values()),
          {"variables": detail_b, "common_columns": int(common.sum()), "identical_on_common_columns": bool(same_common),
           "extra_columns_S_equals_TWL": bool(same_extra)})

on_det = {}
for v in RAW:
    s = SCR[v]; cols = np.where(HAS[v])[0]
    am = np.nanargmax(s[:, cols], axis=0)
    on_det[v] = int(np.isin(am, det_idx).sum())
g1_assert("(c) no screened station series has its maximum on a detected date", all(n == 0 for n in on_det.values()),
          {"station_series_with_max_on_detected_date": on_det, "columns_checked": {v: int(HAS[v].sum()) for v in RAW}})

rerun = {}
for var, v in (("surge_dmax", "S"), ("twl_dmax", "TWL")):
    f2, _ = detect(SCR[v])
    t2 = np.nonzero(f2)[0]
    rerun[var] = {"flagged_station_days": int(f2.sum()), "dates": sorted(set(str(d) for d in dates[t2]))}
g1_assert("(d) detection rerun on screened series finds no new date", all(r["flagged_station_days"] == 0 for r in rerun.values()), rerun)

# station-only rule (sensitivity): information on maxima that the rule leaves on detected dates
so_info = {}
for v in RAW:
    fl = FLAGS[FLAG_OF[v]]
    x = RAW[v].copy(); x[fl] = np.nan
    cols = np.where(HAS[v])[0]
    am = np.nanargmax(x[:, cols], axis=0)
    hit = np.isin(am, det_idx)
    so_info[v] = {"station_days_missing": int((fl[:, cols]).sum()),
                  "stations_with_max_on_detected_date": {d: int((am[hit] == k).sum()) for d, k in zip(det_dates, det_idx.tolist())},
                  "cached_379_with_max_on_detected_date": {d: int((am[(cols < N67)] == k).sum()) for d, k in zip(det_dates, det_idx.tolist())}}
log("station-only rule (sensitivity): %s" % json.dumps(so_info))

del tide_p, tide_c

# ------------------------------------------------------------------------------------------------ 7. mouth series (P1, P2, P3) and G1 (b), (c) at the mouths
SERIES_DEF = [("S_p1", "S", "p1"), ("TWL_p1", "TWL", "p1"), ("TWLd_p1", "TWLd", "p1"), ("ST_p1", "ST", "p1"), ("STcorr_p1", "STcorr", "p1"),
              ("S_p2", "S", "p2"), ("TWLd_p2", "TWLd", "p2"), ("S_p3", "S", "p3"), ("TWLd_p3", "TWLd", "p3")]
cols_p1 = np.array([col_of[int(s)] for s in p1_st]); cols_p2 = np.array([col_of[int(s)] for s in p2_st])
cols_p3 = [np.array([col_of[s] for s in lst], dtype=int) for lst in p3_sets]
SER, SER_RAW, SO_VAL, SO_FLAG = {}, {}, {}, {}
for name, v, role in SERIES_DEF:
    fl = FLAGS[FLAG_OF[v]]
    raw_m = np.full((N_DAYS, NM), np.nan); scr_m = np.full((N_DAYS, NM), np.nan)
    so_v = np.full((ND, NM), np.nan); so_f = np.zeros((ND, NM), bool)
    for i in range(NM):
        cs = [cols_p1[i]] if role == "p1" else ([cols_p2[i]] if role == "p2" else cols_p3[i].tolist())
        if not cs:
            continue
        r = RAW[v][:, cs]; s = SCR[v][:, cs]
        raw_m[:, i] = r.max(axis=1); scr_m[:, i] = s.max(axis=1)          # one column for P1 and P2; daily maximum for P3
        xr = r[det_idx].copy(); fr = fl[det_idx][:, cs]
        xr[fr] = np.nan
        with np.errstate(invalid="ignore"):
            allnan = np.isnan(xr).all(axis=1)
            so_v[:, i] = np.where(allnan, np.nan, np.nanmax(np.where(np.isnan(xr), -np.inf, xr), axis=1))
        so_f[:, i] = fr.any(axis=1)
    SER[name], SER_RAW[name], SO_VAL[name], SO_FLAG[name] = scr_m, raw_m, so_v, so_f

mdetail, mhas = {}, {}
for name in SER:
    r, s = SER_RAW[name], SER[name]
    has = np.isfinite(r).all(axis=0); mhas[name] = has
    m = np.isnan(s) & ~np.isnan(r)
    mdetail[name] = {"masked_mouth_days": int(m.sum()), "mouths_with_data": int(has.sum()),
                     "equals_detected_dates_x_mouths": bool(np.array_equal(m, screen[:, None] & has[None, :])),
                     "other_days_unchanged": bool(np.array_equal(s[~screen], r[~screen], equal_nan=True)),
                     "mouths_partly_missing": int((~has & ~np.isnan(r).all(axis=0)).sum())}
mcommon = np.logical_and.reduce([mhas[n] for n in SER])
mm0 = np.isnan(SER["S_p1"]) & ~np.isnan(SER_RAW["S_p1"])
msame = all(np.array_equal((np.isnan(SER[n]) & ~np.isnan(SER_RAW[n]))[:, mcommon], mm0[:, mcommon]) for n in SER)
g1_assert("(b) masked station-days identical across variables (mouth series)",
          msame and all(d["equals_detected_dates_x_mouths"] and d["other_days_unchanged"] and d["mouths_partly_missing"] == 0 for d in mdetail.values()),
          {"series": mdetail, "mouths_with_all_series": int(mcommon.sum()), "identical_on_common_mouths": bool(msame)})
mon_det = {}
for name in SER:
    cols = np.where(mhas[name])[0]
    mon_det[name] = int(np.isin(np.nanargmax(SER[name][:, cols], axis=0), det_idx).sum())
g1_assert("(c) no screened mouth series has its maximum on a detected date", all(n == 0 for n in mon_det.values()),
          {"mouth_series_with_max_on_detected_date": mon_det})
so_mouth = {}
for name in SER:
    cols = np.where(mhas[name])[0]
    x = SER[name].copy(); x[det_idx] = SO_VAL[name]
    am = np.nanargmax(x[:, cols], axis=0)
    top = []
    for k, d in enumerate(det_dates):
        vals = SER_RAW[name][det_idx[k]]
        j = int(np.nanargmax(np.where(np.isfinite(vals), vals, -np.inf)))
        top.append({"date": d, "raw_max_m": round(float(vals[j]), 4), "hyriv": int(hyriv[j]), "basin": str(basin[j])})
    so_mouth[name] = {"mouths_flagged_by_station_rule": {d: int(SO_FLAG[name][k].sum()) for k, d in enumerate(det_dates)},
                      "mouths_with_max_on_detected_date_under_station_only_rule": int(np.isin(am, det_idx).sum()),
                      "largest_unscreened_value_on_detected_dates": top}
log("mouth series, station-only rule information: %s" % json.dumps(so_mouth, ensure_ascii=False))
del RAW, SCR

# ------------------------------------------------------------------------------------------------ 8. discharge (D4)
disch = {}


def member_q(path, member):
    z = np.load(path, allow_pickle=True)
    check("%s outlet order: hyriv at p1_outlet_row equals the master table" % member, np.array_equal(z["hyriv"][p1_outlet_row], hyriv), {"mouths": NM})
    d = as_days(z["dates"]); sp = z["spinup"].astype(bool)
    check("%s dates continuous" % member, bool((np.diff(d).astype(int) == 1).all()), {"first": str(d[0]), "last": str(d[-1])})
    k = (d - D0).astype(int); ok = (k >= 0) & (k < N_DAYS) & ~sp
    Q = np.full((N_DAYS, NM), np.nan)
    Q[k[ok]] = z["Q"][p1_outlet_row][:, ok].T
    disch[member] = {"file": file_info(path), "stored_first": str(d[0]), "stored_last": str(d[-1]), "first_valid_day": str(d[~sp][0]),
                     "spinup_days": int(sp.sum()), "days_filled_in_1980_2024": int(ok.sum()), "units": json.loads(str(z["meta"])).get("units")}
    return Q


Q_m = member_q(C.P1_OUTLETS_MERRA2, "merra2")
Q_e = member_q(C.P1_OUTLETS_ERA5, "era5")
gi = np.load(C.P1_GLOFAS_INDEX, allow_pickle=True)
gmeta = json.loads(str(gi["meta_json"]))
gd = as_days(gi["dates"]); filled = gi["filled"].astype(bool)
kg = (gd - D0).astype(int); selg = (kg >= 0) & (kg < N_DAYS)
check("GloFAS axis covers 1980 to 2024 day by day", np.array_equal(kg[selg], np.arange(N_DAYS)), {"axis_first": str(gd[0]), "axis_last": str(gd[-1])})
garr = np.load(C.P1_GLOFAS_NPY, mmap_mode="r")
Q_g = np.full((N_DAYS, NM), np.nan)
paired = np.where(flag["glofas_paired"])[0]
check("GloFAS index hyriv at glofas_npy_row equals the master table", all(int(gi["hyriv"][glofas_row[i]]) == int(hyriv[i]) for i in paired), {"paired": int(paired.size)})
for i in paired:
    vals = np.asarray(garr[glofas_row[i], np.where(selg)[0][0]:np.where(selg)[0][-1] + 1], dtype=np.float64)
    vals[~filled[selg]] = np.nan
    Q_g[:, i] = vals
del garr
disch["glofas_v4"] = {"file": file_info(C.P1_GLOFAS_NPY), "index": file_info(C.P1_GLOFAS_INDEX), "date_convention": gmeta.get("date_convention"),
                      "units": gmeta.get("units"), "days_not_filled_in_1980_2024": [str(d) for d in gd[selg][~filled[selg]]],
                      "paired_mouths": int(paired.size)}
unp = np.where(~flag["glofas_paired"])[0]
check("MERRA-2 complete in W1 at all 77 mouths", bool(np.isfinite(Q_m[w1]).all()), {"nan_in_w1": int(np.isnan(Q_m[w1]).sum())})
check("ERA5 complete in W2 at all 77 mouths", bool(np.isfinite(Q_e[w2]).all()), {"nan_in_w2": int(np.isnan(Q_e[w2]).sum())})
check("GloFAS complete in W1 and W2 at paired mouths, missing at unpaired", bool(np.isfinite(Q_g[w1][:, paired]).all() and np.isnan(Q_g[:, unp]).all()),
      {"nan_in_w1_paired": int(np.isnan(Q_g[w1][:, paired]).sum()), "nan_in_w2_paired": int(np.isnan(Q_g[w2][:, paired]).sum())})
check("no negative discharge", bool(np.nanmin(Q_m) >= 0 and np.nanmin(Q_e) >= 0 and np.nanmin(Q_g[:, paired]) >= 0),
      {"min_merra2": float(np.nanmin(Q_m)), "min_era5": float(np.nanmin(Q_e)), "min_glofas": float(np.nanmin(Q_g[:, paired]))})

# ------------------------------------------------------------------------------------------------ 9. spatial blocks (spec 3.7)
m2i = np.round((lat_m + 90.0) / M2_DLAT).astype(np.int32); m2j = np.round((lon_m + 180.0) / M2_DLON).astype(np.int32)


def blocks(mask, cell, station):
    idx = np.where(mask)[0]; parent = {int(i): int(i) for i in idx}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for a in idx:
        for b in idx:
            if a < b and (cell[a] == cell[b] or station[a] == station[b]):
                ra, rb = find(int(a)), find(int(b))
                if ra != rb:
                    parent[max(ra, rb)] = min(ra, rb)
    lab = np.full(NM, -1, dtype=np.int16); ids = {}
    for i in idx:
        r = find(int(i)); ids.setdefault(r, len(ids)); lab[i] = ids[r]
    by_sea = {s: len({int(lab[i]) for i in idx if sea_r2[i] == s}) for s in C.SEAS}
    spans = sum(1 for b in set(lab[idx].tolist()) if len({sea_r2[i] for i in idx if lab[i] == b}) > 1)
    return lab, {"blocks": len(ids), "by_sea": by_sea, "blocks_spanning_two_seas": spans, "mouths": int(idx.size)}


cell_nc = m2i.astype(np.int64) * 1000 + m2j
blk = {}
lab_c, blk["set_c"] = blocks(flag["set_c"], cell_nc, p1_st)
lab_b, blk["set_b"] = blocks(flag["set_b"], cell_nc, p1_st)
lab_a, blk["set_a_pre_g1"] = blocks(flag["set_a_pre_g1"], cell_nc, p1_st)
rt = np.load(C.P1_REACH_TABLE, allow_pickle=True)
rpos = {h: i for i, h in enumerate(rt["hyriv"].tolist())}
m2_p1 = rt["m2_i"][[rpos[int(h)] for h in hyriv]].astype(np.int64)
blk["variant_paper1_m2_i_set_b"] = blocks(flag["set_b"], m2_p1, p1_st)[1]
blk["variant_paper1_m2_i_set_a_pre_g1"] = blocks(flag["set_a_pre_g1"], m2_p1, p1_st)[1]
blk["reviewer_diagnostic_set_b"] = {"blocks": 47, "by_sea": {"Black Sea": 18, "Marmara": 5, "Aegean": 9, "Mediterranean": 15},
                                    "agrees": blk["set_b"]["blocks"] == 47 and blk["set_b"]["by_sea"] == {"Black Sea": 18, "Marmara": 5, "Aegean": 9, "Mediterranean": 15}}
blk["spec_set_a_about_43"] = {"this_run": blk["set_a_pre_g1"]["blocks"]}
log("blocks: %s" % json.dumps(blk))

# ------------------------------------------------------------------------------------------------ 10. missing-value counts
SETS = (("set_c", flag["set_c"]), ("set_b", flag["set_b"]), ("set_a_pre_g1", flag["set_a_pre_g1"]))


def nan_counts(arr):
    out = {}
    for sname, sm in SETS:
        a = arr[:, sm]
        out[sname] = {"mouth_days": int(a.size), "nan_all_days": int(np.isnan(a).sum()), "nan_w1": int(np.isnan(a[w1]).sum()),
                      "nan_w2": int(np.isnan(a[w2]).sum()), "nan_on_detected_dates": int(np.isnan(a[screen]).sum()),
                      "mouths_entirely_missing": [int(h) for h in hyriv[sm][np.isnan(a).all(axis=0)]]}
    return out


NAN = {"Q_merra2": nan_counts(Q_m), "Q_era5": nan_counts(Q_e), "Q_glofas": nan_counts(Q_g)}
for name in SER:
    NAN[name] = nan_counts(SER[name])
for name, c in NAN.items():
    log("NaN %-10s set C %s of %s mouth-days (W1 %s, W2 %s, on detected dates %s); entirely missing mouths %s" % (
        name, fmtn(c["set_c"]["nan_all_days"]), fmtn(c["set_c"]["mouth_days"]), fmtn(c["set_c"]["nan_w1"]), fmtn(c["set_c"]["nan_w2"]),
        fmtn(c["set_c"]["nan_on_detected_dates"]), c["set_c"]["mouths_entirely_missing"] or "none"))
screen_windows = {d: {"water_year": int(water_year[k]), "in_w1": bool(w1[k]), "in_w2": bool(w2[k])} for d, k in zip(det_dates, det_idx.tolist())}

# ------------------------------------------------------------------------------------------------ 11. outputs
f32 = np.float32
ptr = np.concatenate([[0], np.cumsum([len(s) for s in p3_sets])]).astype(np.int32)
arrays = dict(
    dates=dates, calendar_year=cal_year.astype(np.int16), month=month.astype(np.int8), day=day.astype(np.int8), doy=doy.astype(np.int16),
    water_year=water_year.astype(np.int16), wy_day=wy_day.astype(np.int16), is_feb29=is_feb29, w1=w1, w2=w2,
    hyriv=hyriv, p1_outlet_row=p1_outlet_row, river_basin_name=basin, sea_r2=sea_r2, sea_dao=sea_dao, upland_km2=upland,
    in_turkiye=flag["in_turkiye"], set_a_pre_g1=flag["set_a_pre_g1"], set_b=flag["set_b"], set_c=flag["set_c"], dam_flag=flag["dam_flag"],
    incomplete_basin_flag=flag["incomplete_basin_flag"], lagoon_flag_pre_g1=flag["lagoon_flag_pre_g1"], distant_pairing_flag=flag["distant_pairing_flag"],
    glofas_paired=flag["glofas_paired"], glofas_npy_row=glofas_row, p1_station=p1_st, p2_station=p2_st,
    p1_tide_available=flag["p1_tide_available"], p2_tide_available=flag["p2_tide_available"],
    p3_station_list=np.array([s for lst in p3_sets for s in lst], dtype=np.int32), p3_station_ptr=ptr,
    m2_cell_i=m2i, m2_cell_j=m2j, block_set_c=lab_c, block_set_b=lab_b, block_set_a_pre_g1=lab_a,
    Q_merra2=Q_m.astype(f32), Q_era5=Q_e.astype(f32), Q_glofas=Q_g.astype(f32),
    detected_dates=np.array(det_dates), detected_day_index=det_idx, screen_date_mask=screen,
    det_variable=np.array([d["variable"] for d in DET]), det_station=np.array([d["station"] for d in DET], dtype=np.int32),
    det_date=np.array([d["date"] for d in DET]), det_value_m=np.array([d["value_m"] for d in DET], dtype=f32),
    det_p99_m=np.array([d["p99_m"] for d in DET], dtype=f32),
    det_prev_m=np.array([np.nan if d["prev_m"] is None else d["prev_m"] for d in DET], dtype=f32),
    det_next_m=np.array([np.nan if d["next_m"] is None else d["next_m"] for d in DET], dtype=f32),
    level_years=LY.astype(np.int16), level_year_convention=np.array(A.level_years), level_row_of_day=LROW.astype(np.int16),
    level_station_index=st_all.astype(np.int32), level_term_plain_m=L_plain.astype(f32),
    level_term_corr_m=L_corr.astype(f32), level_ref_plain_m=Lref_plain.astype(f32), level_ref_corr_m=Lref_corr.astype(f32),
    L_p1_plain_m=L_plain[:, cols_p1].astype(f32), Lref_p1_plain_m=Lref_plain[cols_p1].astype(f32),
    L_p2_plain_m=L_plain[:, cols_p2].astype(f32), Lref_p2_plain_m=Lref_plain[cols_p2].astype(f32),
)
for name in SER:
    arrays[name] = SER[name].astype(f32)
    arrays[name + "_stationonly_on_detected"] = SO_VAL[name].astype(f32)
    arrays[name + "_stationonly_flag"] = SO_FLAG[name]

KEYS = {
    "dates": "UTC days 1980-01-01 to 2024-12-31 (datetime64[D], 16,437)",
    "calendar_year, month, day, doy": "calendar fields of dates (doy 1 on 1 January)",
    "water_year": "water year y from 1 September y to 31 August y + 1 (D16); 1979 for January to August 1980",
    "wy_day": "day of the water year, 0 on 1 September (365 on 31 August of a leap water year)",
    "is_feb29": "True on 29 February (spec 4.3 N1 drops or copies it where leap status differs)",
    "w1, w2": "window masks: W1 water years 1981 to 2023 (15,706 days), W2 1997 to 2022 (9,496 days) (spec 2.5)",
    "hyriv, p1_outlet_row, river_basin_name, sea_r2, sea_dao, upland_km2, in_turkiye, set_a_pre_g1, set_b, set_c, dam_flag, incomplete_basin_flag, "
    "lagoon_flag_pre_g1, distant_pairing_flag, glofas_paired, glofas_npy_row, p1_station, p2_station, p1_tide_available, p2_tide_available":
        "per-mouth fields copied from tables/p2_outlets_master_v1.csv (same names, master-table order); glofas_npy_row -1 when unpaired",
    "p3_station_list, p3_station_ptr": "P3 qualifying stations within 25 km: mouth i uses p3_station_list[p3_station_ptr[i]:p3_station_ptr[i + 1]]",
    "m2_cell_i, m2_cell_j": "MERRA-2 cell of the mouth: round((lat + 90) / 0.5), round((lon + 180) / 0.625)",
    "block_set_c, block_set_b, block_set_a_pre_g1": "spatial block id (spec 3.7: shared P1 station or MERRA-2 cell, connected components) within the set, -1 outside",
    "Q_merra2": "companion reconstruction v1d3 MERRA-2 daily mean discharge at the mouth (m3 s-1), days x mouths; missing before 1980-12-31 (spin-up)",
    "Q_era5": "companion reconstruction v1d3 ERA5 daily mean discharge (m3 s-1); missing before 1996-12-31 (spin-up) and after 2024-07-31",
    "Q_glofas": "GloFAS v4 avg_dis at the companion reconstruction paired cell (m3 s-1); missing at unpaired mouths and on days with filled False (2024-12-31)",
    "S_p1": "surge_dmax at P1 (m), whole-date exclusion",
    "TWL_p1": "twl_dmax at P1 (m), whole-date exclusion; H4b only (D3)",
    "TWLd_p1": "twl_dmax - L_y + L_ref at P1 (m), plain-tide level term, whole-date exclusion; return-period variable (D3)",
    "ST_p1": "(tide_dmax_utide_plain - coef_mean) + surge_dmax + L_y at P1 (m), whole-date exclusion; tide sensitivity only",
    "STcorr_p1": "(tide_dmax - coef_mean) + surge_dmax + L_y,corr at P1 (m), whole-date exclusion; ST with the corrected tide",
    "S_p2, TWLd_p2": "as S_p1 and TWLd_p1 at P2 (station sensitivity)",
    "S_p3, TWLd_p3": "daily maximum over the P3 qualifying stations of the station S or TWLd (station sensitivity); missing where none qualifies",
    "<series>_stationonly_on_detected": "values of the series on detected_day_index under the station-only rule (detected dates x mouths)",
    "<series>_stationonly_flag": "True where the station-only rule sets the value missing (P3: any qualifying station flagged)",
    "detected_dates, detected_day_index, screen_date_mask": "dates found by the station rule and set missing in every water-level series",
    "det_*": "one entry per flagged station-day of the detection on the raw caches (variable, station, date, value, p99, neighbours)",
    "level_years, level_station_index": ("level years of the rows of the level arrays: " + (
        "water years 1980 to 2023 (1 September 1980 to 31 August 2024; the partial water years 1979 and 2024 use the rows of 1980 and 2023)"
        if WATER else "calendar years 1980 to 2024") + "; station columns of the level arrays (379 cached, then 6475 and 27606)"),
    "level_year_convention, level_row_of_day": "year convention of L_y ('water': water years from 1 September, G1-4; 'calendar': series v1); "
                                               "row of level_years used by each date (16,437)",
    "level_term_plain_m, level_term_corr_m": "L_y (level years x stations, m) with the plain or corrected tide, screened days; NaN at the 2 extra stations",
    "level_ref_plain_m, level_ref_corr_m": "L_ref = mean L_y over the level years %d to %d (m)" % LREF_Y,
    "L_p1_plain_m, Lref_p1_plain_m, L_p2_plain_m, Lref_p2_plain_m": "level term and reference of the P1 and P2 station of each mouth",
}
missing_doc = [k for k in arrays if not any(k in key.replace(" ", "").split(",") or k == key for key in KEYS)
               and not k.endswith(("_stationonly_on_detected", "_stationonly_flag")) and not k.startswith("det_")
               and k not in ("calendar_year", "month", "day", "doy", "w1", "w2", "p3_station_list", "p3_station_ptr", "m2_cell_i", "m2_cell_j")]
meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/71_p2_mouth_series.py", "task": "P1b", "trial": bool(A.trial),
    "g0": C.G0,
    "g1": C.G1,
    "level_year_convention": A.level_years,
    "scope": "P1 data preparation only (D9): no threshold, dependence statistic, null, copula or return period is computed",
    "decisions_applied": {
        "D1": "series for all 77 mouths of set C; set A before G1 (59), set B (63) and set C flags carried from the P1a master table",
        "D2": "water levels at the P1 station of the master table (nearest station passing the r2 label and water-body check); P2 and P3 as station sensitivity; r2 and DAO labels stored",
        "D3": "S for dependence, nulls and contrasts; TWLd (with Q) for marginals, copulas and joint return periods; ST (plain and corrected tide) and TWL (H4b only) as sensitivity series",
        "D4": "MERRA-2 (W1), ERA5 (W2) and GloFAS v4 at the paired mouths (benchmark, not a member) stored on the common daily axis",
        "D11": "station rule for detection; whole-date exclusion at all stations in every water-level variable as the primary series; station-only rule kept as sensitivity values on the detected dates",
        "D16": "water years from 1 September; W1 and W2 masks; 29 February flagged for the N1 null",
        "G1-4": ("level term L_y per water year (1 September to 31 August; complete water years 1980 to 2023, L_ref over water years 2020 to 2023) "
                 "in a new series file, v1 kept; same spike screen and the same four G1 assertions" if WATER
                 else "not applied in this run: --level-years calendar reproduces the series v1 convention"),
    },
    "spec_rules": {
        "2.5": "W1 water years 1981 to 2023 (15,706 days), W2 1997 to 2022 (9,496 days); GTSM daily maxima are UTC days, discharge dates as stored",
        "3.1": "flag t if x_s(t) > max(5 p99_s, 0.5 m) and x_s(t - 1), x_s(t + 1) < 2 p99_s, p99_s over 1980 to 2024 (numpy linear percentile); neighbours outside the record or missing count as below; detected dates missing everywhere",
        "3.2": (("L_y = water-year median (1 September to 31 August, complete water years 1980 to 2023; G1-4) of twl_dmax - surge_dmax - (tide - coef_mean) "
                 "on screened days; days of the partial water years 1979 and 2024 take L_y of 1980 and 2023; L_ref = mean L_y over water years 2020 to 2023" if WATER
                 else "L_y = calendar-year median of twl_dmax - surge_dmax - (tide - coef_mean) on screened days; L_ref = mean L_y 2020 to 2024")
                + "; TWLd = twl_dmax - L_y + L_ref; ST = (tide_dmax_utide_plain - coef_mean) + surge_dmax + L_y"),
        "3.3": "default tide tide_dmax_utide_plain (key asserted); tide_dmax only in STcorr and level_term_corr_m",
        "3.6": {"lag_window_d": list(LAG_WINDOW_D), "note": "recorded only; discharge dates used as stored, GloFAS date = valid_time - 1 day (companion reconstruction index meta)"},
        "3.7": "blocks: mouths sharing the P1 station or the MERRA-2 cell of the mouth, connected components within each set",
    },
    "conventions": {"orientation": "series arrays are days x mouths, mouths in master-table order", "units": "m for water levels, m3 s-1 for discharge",
                    "dtype": "float32, NaN for missing", "station_numbers": "0-based netCDF station indices (script 67 convention)",
                    "level_year_step": ("L_y changes on 1 September of 1981 to 2023 (step statistics in level_term.year_to_year_step_abs_m_at_1_september)" if WATER
                                        else "L_y changes at 1 January (step statistics in level_term.year_to_year_step_abs_m_at_1_january)"),
                    "station_only_level_term": "the station-only sensitivity values use the same (screened) L_y and L_ref as the primary series",
                    "p3": "daily maximum over the qualifying stations of each station variable (spec 2.4); the single maximum-surge station of the master table is not extracted"},
    "key_dictionary": KEYS,
    "inputs": {k: file_info(p) for k, p in (("master_table", C.OUTPUTS["OUTLETS_MASTER"]), ("master_meta", C.OUTPUTS["OUTLETS_MASTER_META"]),
                                          ("cache67", C.CACHE67), ("extra_stations", C.OUTPUTS["EXTRA_STATIONS"]), ("tide_r2", C.TIDE_R2),
                                          ("reach_table", C.P1_REACH_TABLE))},
    "detection": {"per_variable": detection, "station_days": DET, "detected_dates": det_dates, "windows": screen_windows,
                  "stations_scanned": {"cached": int(N67), "extra": stx.tolist()}},
    "g1_assertions": ASSERTIONS,
    "checks": CHECKS,
    "rerun_detection_on_screened": rerun,
    "station_only_rule_information": {"stations": so_info, "mouth_series": so_mouth},
    "level_term": level_checks,
    "tide_missing": {"stations": stx.tolist(), "mouths_affected": [int(h) for h in hyriv[~flag["p1_tide_available"] | ~flag["p2_tide_available"]]],
                     "effect": "TWLd, ST, STcorr and L missing at the P1 and P2 series of these mouths (see master meta tide_status_extra_stations)"},
    "discharge": disch,
    "blocks": blk,
    "nan_counts": NAN,
}
# ------------------------------------------------------------------------------------------------ 12. comparison with series v1 (G1-4) and set A after G1
PREV = C.OUTPUTS["MOUTH_SERIES"]
LEVEL_FAMILY = ("TWLd_", "ST_", "STcorr_", "level_", "L_p1_", "Lref_p1_", "L_p2_", "Lref_p2_")
MUST_EQUAL = [k for k in arrays if k.startswith(("S_", "TWL_", "Q_"))]


def mm3(a, b, mask=None):
    """Absolute differences in mm between two series (days x mouths) over the mouth-days finite in both; NaN positions compared."""
    x = np.asarray(a, dtype=np.float64); y = np.asarray(b, dtype=np.float64)
    nan_eq = bool(np.array_equal(np.isnan(x), np.isnan(y)))
    if mask is not None:
        x, y = x[mask], y[mask]
    ok = np.isfinite(x) & np.isfinite(y)
    d = np.abs(x[ok] - y[ok]) * 1000.0
    return {"mouth_days": int(d.size), "nonzero": int((d > 0).sum()), "median_mm": float(np.median(d)), "p95_mm": float(np.percentile(d, 95)),
            "max_mm": float(d.max()), "nan_positions_equal": nan_eq}


def compare_with_v1(get_new, keys_new):
    """Byte identity of every stored array against series v1, and the differences of the level-dependent series."""
    zp = np.load(PREV, allow_pickle=False)
    ident = {}
    for k in keys_new:
        a = np.asarray(get_new(k))
        if k not in zp.files:
            ident[k] = "new key"
            continue
        b = zp[k]
        ident[k] = bool(a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes())
    out = {"previous": file_info(PREV), "keys_only_in_previous": sorted(set(zp.files) - set(keys_new) - {"meta"}),
           "byte_identical": sorted(k for k, v in ident.items() if v is True), "different": sorted(k for k, v in ident.items() if v is False),
           "new_keys": sorted(k for k, v in ident.items() if v == "new key"), "differences": {}}
    sa = flag["set_a_pre_g1"]
    for n in ("TWLd_p1", "ST_p1", "STcorr_p1", "TWLd_p2", "TWLd_p3"):
        a, b = np.asarray(get_new(n)), zp[n]
        out["differences"][n] = {"all_mouth_days": mm3(a, b), "w1_set_a": mm3(a, b, w1[:, None] & sa[None, :])}
    zp.close()
    return out


CMP1 = None
if os.path.isfile(PREV):
    CMP1 = compare_with_v1(arrays.__getitem__, list(arrays))
    check("S, TWL and discharge series byte-identical to series v1", all(k in CMP1["byte_identical"] for k in MUST_EQUAL), {"keys": MUST_EQUAL})
    outside = [k for k in CMP1["different"] if not k.startswith(LEVEL_FAMILY)]
    check("keys differing from series v1 depend on the level term only (calendar years: no key differs)",
          (not outside and not CMP1["keys_only_in_previous"]) if WATER else (not CMP1["different"] and not CMP1["keys_only_in_previous"]),
          {"different": CMP1["different"], "outside_level_family": outside, "new_keys": CMP1["new_keys"], "keys_only_in_previous": CMP1["keys_only_in_previous"]})
    log("comparison with series v1 (absolute differences): %s" % json.dumps(CMP1["differences"]))
    meta["comparison_with_series_v1"] = CMP1
M3 = C.OUTPUTS["OUTLETS_MASTER_V3"]
if os.path.isfile(M3):
    r3 = {int(r["hyriv"]): r for r in csv.DictReader(open(M3, encoding="utf-8"))}
    same = len(r3) == NM and all(int(r3[int(h)]["set_a_pre_g1"]) == int(a) and int(r3[int(h)]["set_b"]) == int(b) and int(r3[int(h)]["set_c"]) == int(c_)
                                 for h, a, b, c_ in zip(hyriv, flag["set_a_pre_g1"], flag["set_b"], flag["set_c"]))
    sens = np.array([r3[int(h)]["set_a_sens_lagoon_excluded"] == "1" for h in hyriv])
    check("master v3 (G1-1): set membership equals master v1, so set_a_pre_g1 of this file is also set A after G1", same,
          {"set_a_after_g1": int(flag["set_a_pre_g1"].sum()), "set_a_lagoon_sensitivity": int(sens.sum())})
    meta["set_a_after_g1"] = {"master_v3": file_info(M3), "set_a_pre_g1_equals_set_a_after_g1": bool(same), "n": int(flag["set_a_pre_g1"].sum()),
                              "lagoon_sensitivity_column": "set_a_sens_lagoon_excluded of tables/p2_outlets_master_v3.csv (%d mouths)" % int(sens.sum())}
check("every stored key documented in key_dictionary", not missing_doc, {"undocumented": missing_doc})
meta["runtime_min"] = round((time.time() - T0) / 60.0, 2)
mj = json.dumps(meta, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
for ch in ("\u2013", "\u2014"):
    assert ch not in mj, "dash character in meta"
assert not os.path.exists(OUT_NPZ) and not os.path.exists(OUT_META)
np.savez_compressed(OUT_NPZ, meta=np.array(mj), **arrays)
with open(OUT_META, "w", encoding="utf-8") as f:
    f.write(mj)
zr = np.load(OUT_NPZ, allow_pickle=False)
check("written file reloads with every key and equal series", set(zr.files) == set(arrays) | {"meta"}
      and all(np.array_equal(zr[n], arrays[n], equal_nan=True) for n in ("S_p1", "TWLd_p1", "Q_merra2", "Q_glofas", "S_p3_stationonly_on_detected")),
      {"keys": len(zr.files)})
log("written %s (%.1f MB, %d keys) and %s" % (OUT_NPZ, os.path.getsize(OUT_NPZ) / 1e6, len(zr.files), OUT_META))
if CMP1 is not None:
    zr2 = np.load(OUT_NPZ, allow_pickle=False)
    CMP2 = compare_with_v1(zr2.__getitem__, [k for k in zr2.files if k != "meta"])
    zr2.close()
    check("written file against series v1: identical keys, differing keys and differences equal the in-memory comparison",
          CMP2["byte_identical"] == CMP1["byte_identical"] and CMP2["different"] == CMP1["different"] and CMP2["new_keys"] == CMP1["new_keys"]
          and CMP2["differences"] == CMP1["differences"],
          {"byte_identical_keys": len(CMP2["byte_identical"]), "different_keys": CMP2["different"], "new_keys": CMP2["new_keys"]})
log("=== 71_p2_mouth_series done in %.2f min; level years %s; G1 assertions %d of %d passed" % (
    (time.time() - T0) / 60.0, A.level_years, sum(a["ok"] for a in ASSERTIONS), len(ASSERTIONS)))
