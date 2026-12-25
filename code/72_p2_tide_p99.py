"""72_p2_tide_p99.py  Tide p99 per river mouth from the default plain tide (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  Writes the single tide p99 table of this study (design spec r3, section 3.3; task P1c). Definition, used once and nowhere else: the 99th
  percentile over 1980 to 2024 (all 16,437 UTC days, numpy linear interpolation) of tide_dmax_utide_plain - coef_mean per GTSM station,
  in metres. The tide key is read explicitly and asserted (spec 2.1). Per mouth the value is that of its P1 station (nearest qualifying
  station, master table v1) and, for the P2 sensitivity pairing, of its P2 station; the flag tide_p99_ge_0p15m marks the H4a and skew-surge
  threshold (spec 1 RQ4, 3.2 b). Per sea the spec summary is the median and the maximum over the distinct P1 stations of set-A mouths; the
  same summary is added for set B and set C. H4a, Table 2 and the figures quote only this table (spec 3.3). No spike screen is applied:
  the tide is a harmonic prediction, and the meta records that excluding the two spec 3.1 dates changes no p99 by more than 0.01 mm.

Inputs (paths from p2_config.py)
  cache/gtsm_tide_dmax_1980_2024_r2.npz   tide_dmax_utide_plain (default key, asserted), tide_dmax (corrected, check only), coef_mean,
                                          station_index, dates
  tables/p2_outlets_master_v1.csv         sets, r2 sea labels, P1 and P2 stations, stored script 67 nearest station (check only)

Outputs
  tables/p2_tide_p99_v1.csv               row_type "mouth" (77 rows, set C) and row_type "sea_summary" (sets A, B, C by sea and all seas)
  tables/p2_tide_p99_v1_meta.json         definition, checks, planning-value comparison, column dictionary
                                          (a rerun never overwrites: p2_config.fresh gives the next free name, so the G1 fix run
                                          writes tables/p2_tide_p99_v1_r2.csv and tables/p2_tide_p99_v1_r2_meta.json)
  logs/72_p2_tide_p99.log                 timestamped log (appended)

Usage
  python code/72_p2_tide_p99.py            final run into tables/ (never overwrites: p2_config.fresh gives a free _rN name)
  python code/72_p2_tide_p99.py --trial    every output into the scratch folder t72_trial

Decisions
  G0 (11 September 2026): D1 to D21 of spec r3 accepted; D3 (tide sensitivity only through ST), D9 (P1 only) recorded in the meta.

Created 11 September 2026 (task P1c).
Revised 11 September 2026 (G1 fix round; previous version code/_prev/72_p2_tide_p99_pre_float32check_2026-09-11.py): the meta check
tide_p99_recomputed_float32_input_equals was a constant True. It is now computed: p99 is recomputed from the stored tide in its stored
dtype (float32 arithmetic) and compared with the float64 definition; the key is true when no station differs by 0.05 mm or more (half the
last digit of the table), and the maximum difference and the number of stations equal at 4 decimals are stored beside it. The table
definition and values are unchanged.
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if os.path.basename(os.path.dirname(os.path.abspath(__file__))) == "code"
                else _P2 + "/code")
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t72_trial")
A = ap.parse_args()

if A.trial:
    OUTDIR = C.SCRATCH + "/t72_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_CSV = OUTDIR + "/p2_tide_p99_v1.csv"
    LOGFILE = OUTDIR + "/72_p2_tide_p99.log"
else:
    OUT_CSV = C.OUTPUTS["TIDE_P99"]
    LOGFILE = C.LOGS + "/72_p2_tide_p99.log"
OUT_CSV = C.fresh(OUT_CSV)
OUT_META = os.path.splitext(OUT_CSV)[0] + "_meta.json"
assert not os.path.exists(OUT_META), OUT_META
log = C.logger(LOGFILE)

MASTER_V1 = C.OUTPUTS["OUTLETS_MASTER"]
H4A_M = 0.15                                        # spec r3 RQ4 H4a and 3.2 (b): tide p99 of at least 0.15 m
PLANNING_MAX = {"Black Sea": (0.070, "Fırtına"), "Marmara": (0.012, None), "Aegean": (0.208, None), "Mediterranean": (0.256, "Ceyhan")}
SCOPES = (("set_a_pre_g1", "set A before G1"), ("set_b", "set B"), ("set_c", "set C"))


def fmt(x, nd):
    if x is None:
        return ""
    if isinstance(x, (bool, np.bool_)):
        return str(int(x))
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    xf = float(x)
    return "" if not np.isfinite(xf) else ("%.*f" % (nd, xf))


t_start = time.time()
log("=== start 72_p2_tide_p99%s" % (" (TRIAL: outputs in %s)" % OUTDIR if A.trial else ""))
C.require("TIDE_R2", "CACHE67")
assert os.path.isfile(MASTER_V1), MASTER_V1
checks, notes = {}, []

# ------------------------------------------------------------------------------------------------ 1. tide, definition
z = np.load(C.TIDE_R2, allow_pickle=True)
KEY = C.TIDE_KEY_DEFAULT
assert KEY == "tide_dmax_utide_plain", KEY                      # spec 2.1: the loader asserts the key name
assert KEY in z.files and C.TIDE_KEY_SENSITIVITY in z.files
S379 = z["station_index"].astype(np.int64)
dates = z["dates"].astype("datetime64[D]")
assert dates.size == 16437 and str(dates[0]) == C.DATES_GTSM[0] and str(dates[-1]) == C.DATES_GTSM[1]
assert np.array_equal(np.diff(dates).astype(int), np.ones(dates.size - 1, int))
c67 = np.load(C.CACHE67, allow_pickle=True)
assert np.array_equal(c67["station_index"].astype(np.int64), S379)
cmean = z["coef_mean"].astype(np.float64)
tide = z[KEY].astype(np.float64)
assert tide.shape == (16437, S379.size) and np.isfinite(tide).all()
anom = tide - cmean[None, :]
P99 = np.percentile(anom, 99, axis=0)                             # the definition (numpy default: linear interpolation)
pos = {int(k): j for j, k in enumerate(S379)}
log("tide %s: %d days x %d stations, coef_mean %.4f to %.4f m; tide p99 over stations %.4f to %.4f m" % (
    KEY, anom.shape[0], anom.shape[1], cmean.min(), cmean.max(), P99.min(), P99.max()))

# checks that do not enter the table
p99_corr = np.percentile(z[C.TIDE_KEY_SENSITIVITY].astype(np.float64) - cmean[None, :], 99, axis=0)
keep = ~np.isin(dates.astype(str), np.array(C.SPIKE_DATES))
assert int((~keep).sum()) == 2
p99_nospike = np.percentile(anom[keep], 99, axis=0)
checks["corrected_tide_p99_minus_plain_max_abs_mm"] = round(float(np.abs(p99_corr - P99).max() * 1000), 3)
checks["spike_dates_excluded_p99_change_max_abs_mm"] = round(float(np.abs(p99_nospike - P99).max() * 1000), 4)
assert checks["spike_dates_excluded_p99_change_max_abs_mm"] < 0.01
tide_stored = z[KEY]                                              # recompute p99 in the stored dtype (float32) and compare with the definition
p99_stored = np.percentile(tide_stored - cmean.astype(tide_stored.dtype)[None, :], 99, axis=0).astype(np.float64)
d_stored = np.abs(p99_stored - P99)
checks["tide_stored_dtype"] = str(tide_stored.dtype)
checks["tide_p99_float32_recompute_max_abs_diff_mm"] = round(float(d_stored.max() * 1000), 6)
checks["tide_p99_float32_recompute_stations_equal_at_4_decimals"] = int(np.sum(np.round(p99_stored, 4) == np.round(P99, 4)))
checks["tide_p99_recomputed_float32_input_equals"] = bool(d_stored.max() < 5e-5)
del tide_stored, p99_stored
log("checks: corrected tide p99 differs by at most %.3f mm (not used); excluding the spec 3.1 dates changes p99 by at most %.4f mm; p99 recomputed "
    "in the stored dtype %s differs by at most %.6f mm (equal at 4 decimals at %d of %d stations; within 0.05 mm: %s)" % (
        checks["corrected_tide_p99_minus_plain_max_abs_mm"], checks["spike_dates_excluded_p99_change_max_abs_mm"], checks["tide_stored_dtype"],
        checks["tide_p99_float32_recompute_max_abs_diff_mm"], checks["tide_p99_float32_recompute_stations_equal_at_4_decimals"], S379.size,
        checks["tide_p99_recomputed_float32_input_equals"]))

# ------------------------------------------------------------------------------------------------ 2. mouths
with open(MASTER_V1, encoding="utf-8") as f:
    M = list(csv.DictReader(f))
assert len(M) == 77 and all(r["set_c"] == "1" for r in M)


def tp(k):
    return float(P99[pos[k]]) if k in pos else float("nan")


mouth_rows = []
for r in M:
    k1, k2 = int(r["p1_station"]), int(r["p2_station"])
    v1, v2 = tp(k1), tp(k2)
    assert (k1 in pos) == (r["p1_tide_available"] == "1") and (k2 in pos) == (r["p2_tide_available"] == "1"), r["hyriv"]
    note = "" if np.isfinite(v1) else "P1 station %d is not in the r2 tide cache (master table v1 p1_tide_available 0)" % k1
    mouth_rows.append(dict(r=r, k1=k1, k2=k2, v1=v1, v2=v2, note=note))
missing = [int(m["r"]["hyriv"]) for m in mouth_rows if not np.isfinite(m["v1"])]
checks["mouths_without_p1_tide"] = missing
log("mouths: %d (set C); P1 tide p99 missing at %s" % (len(mouth_rows), missing))


# ------------------------------------------------------------------------------------------------ 3. sea summaries
def summary(scope, sea):
    rows = [m for m in mouth_rows if m["r"][scope] == "1" and (sea == "All seas" or m["r"]["sea_r2"] == sea)]
    have = [m for m in rows if np.isfinite(m["v1"])]
    st = {}
    for m in have:
        st.setdefault(m["k1"], []).append(m)
    ks = sorted(st)
    v = np.array([tp(k) for k in ks])
    out = dict(scope=scope, sea=sea, n_mouths=len(rows), n_mouths_with_tide=len(have), n_p1_stations=len(ks),
               n_mouths_ge=sum(1 for m in have if m["v1"] >= H4A_M), n_stations_ge=int((v >= H4A_M).sum()) if v.size else 0)
    if v.size:
        jmax, jmin = int(np.argmax(v)), int(np.argmin(v))
        kmax = ks[jmax]
        out.update(median=float(np.median(v)), max=float(v[jmax]), min=float(v[jmin]), max_station=kmax,
                   max_hyriv=";".join(m["r"]["hyriv"] for m in st[kmax]),
                   max_names=";".join(m["r"]["river_basin_name"] for m in st[kmax]),
                   median_over_mouths=float(np.median([m["v1"] for m in have])))
    return out


summ = [summary(s, sea) for s, _ in SCOPES for sea in C.SEAS + ("All seas",)]
for s in summ:
    if s["n_p1_stations"]:
        log("%-13s %-13s mouths %2d (tide %2d), P1 stations %2d: median %.4f m, max %.4f m (station %d, %s), mouths >= 0.15 m: %d" % (
            s["scope"], s["sea"], s["n_mouths"], s["n_mouths_with_tide"], s["n_p1_stations"], s["median"], s["max"], s["max_station"],
            s["max_hyriv"], s["n_mouths_ge"]))

# planning values of spec r3 3.3 (maxima over the P1 stations of set-A mouths)
plan = []
for sea, (val, name) in PLANNING_MAX.items():
    s = next(x for x in summ if x["scope"] == "set_a_pre_g1" and x["sea"] == sea)
    plan.append(dict(sea=sea, spec_max_m=val, spec_named=name, this_run_max_m=round(s["max"], 4), this_run_station=s["max_station"],
                     this_run_mouths=s["max_hyriv"], this_run_names=s["max_names"], agrees_at_3_decimals=bool(round(s["max"], 3) == val)))
# the same maximum with the stored script 67 nearest station instead of P1 (pairing before the P1a water-body check)
for p in plan:
    rows = [m for m in mouth_rows if m["r"]["set_a_pre_g1"] == "1" and m["r"]["sea_r2"] == p["sea"]]
    ks = sorted({int(m["r"]["cache67_nearest_station"]) for m in rows})
    vv = np.array([tp(k) for k in ks])
    j = int(np.argmax(vv))
    p["max_with_stored_script67_nearest_m"] = round(float(vv[j]), 4)
    p["max_with_stored_script67_nearest_station"] = ks[j]
    p["stored_agrees_at_3_decimals"] = bool(round(float(vv[j]), 3) == p["spec_max_m"])
checks["spec_planning_maxima"] = plan
for p in plan:
    log("planning check %-13s spec %.3f m; this run %.4f m (station %d, %s); with the stored script 67 nearest station %.4f m (station %d)" % (
        p["sea"], p["spec_max_m"], p["this_run_max_m"], p["this_run_station"], p["this_run_names"] or p["this_run_mouths"],
        p["max_with_stored_script67_nearest_m"], p["max_with_stored_script67_nearest_station"]))

# ------------------------------------------------------------------------------------------------ 4. write
COLS = [
    ("row_type", "mouth: one row per set C outlet; sea_summary: one row per set and sea"),
    ("scope", "sea_summary rows: set_a_pre_g1, set_b or set_c (master table v1 flags)"),
    ("sea_r2", "r2 sea label of the mouth (mouth rows) or the sea summarised (All seas for the national row)"),
    ("hyriv", "mouth rows: HydroRIVERS HYRIV_ID of the outlet reach"),
    ("river_basin_name", "mouth rows: basin name stored by companion reconstruction (empty for unnamed outlets)"),
    ("in_turkiye", "mouth rows: 1 if in Türkiye"),
    ("set_a_pre_g1", "mouth rows: 1 if in set A before the G1 lagoon decision"),
    ("set_b", "mouth rows: 1 if in set B"),
    ("p1_station", "mouth rows: P1 station (0-based netCDF station index, master table v1)"),
    ("p1_km", "mouth rows: straight distance mouth to P1 (km)"),
    ("tide_p99_m", "mouth rows: tide p99 at the P1 station (m); the this study definition"),
    ("tide_p99_ge_0p15m", "mouth rows: 1 if tide_p99_m >= 0.15 (unrounded value); empty if the tide is missing"),
    ("p2_station", "mouth rows: P2 station (sensitivity pairing)"),
    ("p2_tide_p99_m", "mouth rows: tide p99 at the P2 station (m)"),
    ("n_mouths", "sea_summary rows: mouths in the scope and sea"),
    ("n_mouths_with_tide", "sea_summary rows: of which with a P1 tide"),
    ("n_p1_stations", "sea_summary rows: distinct P1 stations of those mouths (the summary is over these stations)"),
    ("median_m", "sea_summary rows: median of tide p99 over the distinct P1 stations (m)"),
    ("max_m", "sea_summary rows: maximum over the distinct P1 stations (m)"),
    ("min_m", "sea_summary rows: minimum over the distinct P1 stations (m)"),
    ("max_station", "sea_summary rows: station holding the maximum"),
    ("max_hyriv", "sea_summary rows: mouths paired (P1) with that station, semicolon separated"),
    ("max_river_basin_name", "sea_summary rows: their basin names"),
    ("n_mouths_ge_0p15m", "sea_summary rows: mouths with tide_p99_m >= 0.15"),
    ("n_p1_stations_ge_0p15m", "sea_summary rows: distinct P1 stations with tide p99 >= 0.15 m"),
    ("note", "missing-value reason"),
]
names = [c for c, _ in COLS]
out = []
for m in mouth_rows:
    r = m["r"]
    out.append({"row_type": "mouth", "scope": "", "sea_r2": r["sea_r2"], "hyriv": r["hyriv"], "river_basin_name": r["river_basin_name"],
                "in_turkiye": r["in_turkiye"], "set_a_pre_g1": r["set_a_pre_g1"], "set_b": r["set_b"], "p1_station": m["k1"], "p1_km": r["p1_km"],
                "tide_p99_m": fmt(m["v1"], 4), "tide_p99_ge_0p15m": "" if not np.isfinite(m["v1"]) else str(int(m["v1"] >= H4A_M)),
                "p2_station": m["k2"], "p2_tide_p99_m": fmt(m["v2"], 4), "note": m["note"]})
for s in summ:
    out.append({"row_type": "sea_summary", "scope": s["scope"], "sea_r2": s["sea"], "n_mouths": s["n_mouths"], "n_mouths_with_tide": s["n_mouths_with_tide"],
                "n_p1_stations": s["n_p1_stations"], "median_m": fmt(s.get("median"), 4), "max_m": fmt(s.get("max"), 4), "min_m": fmt(s.get("min"), 4),
                "max_station": s.get("max_station", ""), "max_hyriv": s.get("max_hyriv", ""), "max_river_basin_name": s.get("max_names", ""),
                "n_mouths_ge_0p15m": s["n_mouths_ge"], "n_p1_stations_ge_0p15m": s["n_stations_ge"], "note": ""})
with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=names)
    w.writeheader()
    for row in out:
        w.writerow({k: row.get(k, "") for k in names})

summ_json = []
for s in summ:
    d = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()}
    summ_json.append(d)
meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/72_p2_tide_p99.py", "task": "P1c", "trial": bool(A.trial), "g0": C.G0,
    "definition": "tide p99 = 99th percentile over 1980-01-01 to 2024-12-31 (16,437 UTC days) of tide_dmax_utide_plain - coef_mean per GTSM "
                  "station (m), numpy.percentile linear interpolation on float64; per mouth at the P1 station; per sea median and maximum over "
                  "the distinct P1 stations of the mouths of the scope (spec r3 3.3: set A before G1)",
    "tide_key": KEY, "tide_key_asserted": True, "h4a_threshold_m": H4A_M,
    "inputs": {"tide": C.TIDE_R2, "master_table": MASTER_V1},
    "outputs": {"csv": OUT_CSV, "meta": OUT_META, "log": LOGFILE},
    "columns": dict(COLS),
    "checks": checks,
    "sea_summaries": summ_json,
    "notes": [
        "Station numbers are 0-based netCDF station indices (convention of the script 67 cache and master table v1).",
        "The per-sea median is over distinct P1 stations, as spec r3 3.3 words it; median_over_mouths in sea_summaries of this meta gives the "
        "mouth-weighted median for comparison only (not in the csv).",
        "The corrected tide (tide_dmax) and the spike-date exclusion enter only the checks, not the table.",
        "checks.tide_p99_recomputed_float32_input_equals: p99 recomputed from the stored tide in its stored dtype (float32 arithmetic) differs "
        "from the float64 definition by less than 0.05 mm at every station (computed since the G1 fix round; in p2_tide_p99_v1_meta.json it "
        "was a constant True).",
        "Numbers in the csv have no thousands separators, so the file stays machine-readable.",
        "No P2 or later analysis is run (schedule D9).",
    ] + notes,
    "runtime_s": round(time.time() - t_start, 1),
}
with open(OUT_META, "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=1, ensure_ascii=False)
log("wrote %s (%d rows) and %s in %.1f s" % (OUT_CSV, len(out), OUT_META, time.time() - t_start))
