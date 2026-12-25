"""74_p2_gesla_gauges.py  GESLA tide gauges on disk: record length, pairing and the DAO surge skill (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  The gauge list of design spec r3 section 5.3 (decision D7, task P1c). One row per GESLA file in the DAO extraction folder
  (Coastal Flooding/gesla_turkey; the GESLA 4.1 archive on disk is checked to hold the same Turkish files and no others):
    header    site name and code, contributor, coordinates, stated start, end and number of years, datum, gauge type, record quality;
    record    hourly values usable by the DAO parse rule (use flag 1, level between -9 and 99 m), first and last valid time, valid days (at
              least 12 valid hourly values, the DAO daily rule) in the whole record, in the GTSM period 1980 to 2024 and in W1
              (1 September 1981 to 31 August 2024);
    DAO       whether surge_gesla_v2 kept the gauge and, if not, why (DAO rules replicated and its run log quoted); its hours, days, span,
              basin, residual p99 and maximum; the surge skill already computed there (surge_gtsm_v2.json gesla_check: n, Pearson r and
              Kendall tau of the GTSM daily maximum surge against the GESLA daily maximum non-tidal residual) and the pairing behind it
              (nearest of the 99 DAO points by the DAO planar metric, and that point's GTSM station);
    pairing   nearest mouth (set C), nearest set-A mouth, all set-A mouths within 25 km, the P1 station of the nearest set-A mouth and its
              distance from the gauge, the nearest of all 43,119 GTSM stations; haversine distances and r2 sea labels (no water-path check).
  listed_spec_5_3 = 1 marks the gauges spec 5.3 asks P1 to list: within 25 km of a set-A mouth, with valid days in 1980 to 2024.
  No new skill is computed (daily r, peak timing and the p95 hit rate of S at the paired station are P4 work) and nothing is downloaded (D7).

Inputs (paths from p2_config.py; DAO files read only)
  Coastal Flooding/gesla_turkey/*                       GESLA-4 hourly files (header and data)
  Coastal Flooding/GESLA4.1_ALL.zip                     member list and CRC only (archive check)
  Coastal Flooding/outputs/dao/surge_gesla_v2.json, .npz, run_final_gesla.txt   DAO extraction, daily residuals, run log
  Coastal Flooding/outputs/dao/surge_gtsm_v2.json       DAO surge skill (gesla_check)
  Coastal Flooding/outputs/dao/paired_coastal_series.npz, gtsm_at_points.npz    DAO points, days, rain and wave (pairing rule), stations
  data/gtsm/twl_dmax_1980.zip                           coordinates of all 43,119 GTSM stations (first monthly member)
  cache/gtsm_mouth_stations_daily_1980_2024.npz         the 379 cached stations
  tables/p2_outlets_master_v1.csv                       mouths, sets, sea labels, P1 stations

Outputs
  tables/p2_gesla_gauges_v1.csv          one row per gauge file (18)
  tables/p2_gesla_gauges_v1_meta.json    definitions, checks, spec 5.3 comparison, column dictionary
  logs/74_p2_gesla_gauges.log            timestamped log (appended)

Usage
  python code/74_p2_gesla_gauges.py            final run into tables/ (never overwrites: p2_config.fresh gives a free _rN name)
  python code/74_p2_gesla_gauges.py --trial    every output into the scratch folder t74_trial

Decisions
  G0 (11 September 2026): D1 to D21 of spec r3 accepted; D7 (GESLA as surge skill only, no download), D9 (P1 only).

Created 11 September 2026 (task P1c).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import csv
import glob
import json
import time
import zlib
import zipfile
import argparse

import numpy as np
import netCDF4

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here if os.path.basename(_here) == "code" else _P2 + "/code")
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t74_trial")
A = ap.parse_args()

if A.trial:
    OUTDIR = C.SCRATCH + "/t74_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_CSV = OUTDIR + "/p2_gesla_gauges_v1.csv"
    LOGFILE = OUTDIR + "/74_p2_gesla_gauges.log"
else:
    OUT_CSV = C.OUTPUTS["GESLA_GAUGES"]
    LOGFILE = C.LOGS + "/74_p2_gesla_gauges.log"
OUT_CSV = C.fresh(OUT_CSV)
OUT_META = os.path.splitext(OUT_CSV)[0] + "_meta.json"
assert not os.path.exists(OUT_META), OUT_META
log = C.logger(LOGFILE)
MASTER_V1 = C.OUTPUTS["OUTLETS_MASTER"]
DAO_RUN_LOG = C.DAO_OUT + "/run_final_gesla.txt"
W1 = ("1981-09-01", "2024-08-31")
MIN_HOURS_DAO = 24 * 365            # surge_gesla_v2.py: records with fewer valid hourly values are skipped
MIN_PAIRED_DAYS_DAO = 300           # surge_gesla_v2.py: gauges with fewer paired days are skipped
MIN_HOURS_PER_DAY = 12              # surge_gesla_v2.py: a daily maximum needs at least 12 valid hourly values
KX_DAO = np.cos(np.deg2rad(40.0))   # DAO planar metric for the nearest point
HDR_KEYS = ("SITE NAME", "SITE CODE", "COUNTRY", "CONTRIBUTOR", "CONTRIBUTOR WEBSITE", "CONTRIBUTOR CONTACT", "ORGINATOR", "ORIGINATOR",
            "ORIGINATOR WEBSITE", "ORIGINATOR CONTACT", "LATITUDE", "LONGITUDE", "COORDINATE SYSTEM", "START DATE/TIME", "END DATE/TIME",
            "NUMBER OF YEARS", "TIME ZONE HOURS", "DATUM INFORMATION", "INSTRUMENT", "PRECISION", "NULL VALUE", "GAUGE TYPE",
            "OVERALL RECORD QUALITY", "CREATION DATE UTC")


def hav(lon1, lat1, lon2, lat2):
    p = np.pi / 180
    a = np.sin((lat2 - lat1) * p / 2) ** 2 + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin((lon2 - lon1) * p / 2) ** 2
    return C.EARTH_DIAMETER_KM * np.arcsin(np.sqrt(a))


def fmt(x, nd):
    if x is None:
        return ""
    if isinstance(x, (bool, np.bool_)):
        return str(int(x))
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, str):
        return x
    xf = float(x)
    return "" if not np.isfinite(xf) else ("%.*f" % (nd, xf))


def parse_gesla(path):
    """Header dict and the DAO-rule valid hourly records (date strings yyyy/mm/dd, times, levels)."""
    hdr, n_rows, days, first, last, n_valid = {}, 0, {}, None, None, 0
    keys = sorted(HDR_KEYS, key=len, reverse=True)
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("#"):
                s = line[1:].strip()
                for k in keys:
                    if s == k or s.startswith(k + " "):
                        hdr.setdefault(k, s[len(k):].strip())
                        break
                continue
            p = line.split()
            if len(p) < 5:
                continue
            n_rows += 1
            if p[4] != "1":
                continue
            lev = float(p[2])
            if lev < -9 or lev > 99:
                continue
            n_valid += 1
            t = p[0] + " " + p[1]
            if first is None:
                first = t
            last = t
            days[p[0]] = days.get(p[0], 0) + 1
    return hdr, n_rows, n_valid, first, last, days


t_start = time.time()
log("=== start 74_p2_gesla_gauges%s" % (" (TRIAL: outputs in %s)" % OUTDIR if A.trial else ""))
C.require("DAO_GESLA_NPZ", "DAO_GESLA_JSON", "DAO_SURGE_GTSM_JSON", "DAO_GESLA_TURKEY", "DAO_GESLA_ALL_ZIP", "DAO_PAIRED_SERIES",
          "DAO_GTSM_AT_POINTS", "CACHE67")
assert os.path.isfile(C.twl_zip(1980)) and os.path.isfile(MASTER_V1) and os.path.isfile(DAO_RUN_LOG)
checks, notes = {}, []

# ------------------------------------------------------------------------------------------------ 1. inputs
GJ = json.load(open(C.DAO_GESLA_JSON, encoding="utf-8"))
GA = np.load(C.DAO_GESLA_NPZ, allow_pickle=True)
SK = json.load(open(C.DAO_SURGE_GTSM_JSON, encoding="utf-8"))["gesla_check"]
dao = np.load(C.DAO_PAIRED_SERIES, allow_pickle=True)
PTS = dao["pts"].astype(float)
DAO_DAYS = dao["days"].astype(str)
DAY_INDEX = {s: i for i, s in enumerate(DAO_DAYS)}
TP = dao["tp"]
SWH = dao["swh"]
GP = np.load(C.DAO_GTSM_AT_POINTS, allow_pickle=True)
assert PTS.shape == (99, 2) and GP["st_lon"].shape == (99,)
run_log = {}
with open(DAO_RUN_LOG, encoding="utf-8", errors="ignore") as f:
    for line in f:
        mm = re.match(r"^(\S+-tur-\S+)\s+(.*)$", line.rstrip())
        if mm:
            run_log[mm.group(1)] = mm.group(2).strip()

with zipfile.ZipFile(C.twl_zip(1980)) as zf:
    first_nc = sorted(n for n in zf.namelist() if n.endswith(".nc"))[0]
    ds = netCDF4.Dataset("coords.nc", memory=zf.read(first_nc))
    SX = np.asarray(ds["station_x_coordinate"][:], float)
    SY = np.asarray(ds["station_y_coordinate"][:], float)
    ds.close()
assert SX.size == C.N_STATIONS_GTSM
S379 = set(np.load(C.CACHE67, allow_pickle=True)["station_index"].astype(int).tolist())

with open(MASTER_V1, encoding="utf-8") as f:
    M = list(csv.DictReader(f))
assert len(M) == 77
MX = np.array([float(r["lon_mouth"]) for r in M])
MY = np.array([float(r["lat_mouth"]) for r in M])
SETA = np.array([r["set_a_pre_g1"] == "1" for r in M])
assert int(SETA.sum()) == 59

files = sorted(glob.glob(C.DAO_GESLA_TURKEY + "/*"))
files = [p for p in files if os.path.isfile(p)]
names = [os.path.basename(p) for p in files]
log("GESLA files in %s: %d; DAO extraction kept %d; DAO skill entries %d" % (C.DAO_GESLA_TURKEY, len(files), len(GJ),
                                                                            len([k for k in SK if k != "summary"])))

# archive check: the GESLA 4.1 zip on disk holds the same Turkish files with the same content
with zipfile.ZipFile(C.DAO_GESLA_ALL_ZIP) as zf:                 # GESLA names: site-code-country-contributor; country field "tur"
    zinfo = {i.filename: i for i in zf.infolist() if len(i.filename.split("-")) >= 4 and i.filename.split("-")[-2].lower() == "tur"}
arch = {"turkish_members": sorted(zinfo), "same_names_as_folder": sorted(zinfo) == sorted(names)}
crc_ok = []
for p in files:
    nm = os.path.basename(p)
    if nm in zinfo:
        with open(p, "rb") as f:
            crc = zlib.crc32(f.read()) & 0xFFFFFFFF
        crc_ok.append(bool(crc == zinfo[nm].CRC and os.path.getsize(p) == zinfo[nm].file_size))
arch["all_folder_files_identical_to_archive_members"] = bool(crc_ok and all(crc_ok) and arch["same_names_as_folder"])
checks["gesla41_archive"] = arch
log("GESLA 4.1 archive: %d Turkish members, same names as the folder %s, identical content %s" % (
    len(zinfo), arch["same_names_as_folder"], arch["all_folder_files_identical_to_archive_members"]))

# ------------------------------------------------------------------------------------------------ 2. gauges
rows, dao_checks = [], []
for p in files:
    nm = os.path.basename(p)
    hdr, n_rows, n_valid, first, last, days = parse_gesla(p)
    lat, lon = float(hdr["LATITUDE"]), float(hdr["LONGITUDE"])
    vdays = np.array(sorted(d.replace("/", "-") for d, c in days.items() if c >= MIN_HOURS_PER_DAY), dtype="datetime64[D]")
    in_gtsm = (vdays >= np.datetime64(C.DATES_GTSM[0])) & (vdays <= np.datetime64(C.DATES_GTSM[1]))
    in_w1 = (vdays >= np.datetime64(W1[0])) & (vdays <= np.datetime64(W1[1]))
    t_first = np.datetime64(first.replace("/", "-").replace(" ", "T")) if first else None
    t_last = np.datetime64(last.replace("/", "-").replace(" ", "T")) if last else None
    span_years = (t_last - t_first).astype("timedelta64[s]").astype(float) / (365.25 * 86400) if first else float("nan")

    # DAO pairing rule and replication of its extraction filter
    ip = int(np.argmin(np.hypot((PTS[:, 0] - lon) * KX_DAO, PTS[:, 1] - lat)))
    ymd = [str(d).replace("-", "") for d in vdays]
    rr = np.array([DAY_INDEX.get(s, -1) for s in ymd], int)
    ok = rr >= 0
    ok[ok] = np.isfinite(TP[rr[ok], ip]) & np.isfinite(SWH[rr[ok], ip])
    paired_days = int(ok.sum())
    if n_valid < MIN_HOURS_DAO:
        dao_rule = "fewer than 8,760 valid hourly values (%s)" % format(n_valid, ",")
    elif paired_days < MIN_PAIRED_DAYS_DAO:
        dao_rule = "fewer than 300 valid days paired with the DAO series (%s)" % format(paired_days, ",")
    else:
        dao_rule = ""
    in_dao = nm in GJ
    assert in_dao == (dao_rule == ""), (nm, in_dao, dao_rule)
    g = GJ.get(nm, {})
    sk = SK.get(nm, {})
    st_lon, st_lat = float(GP["st_lon"][ip]), float(GP["st_lat"][ip])
    kd = np.where((SX == st_lon) & (SY == st_lat))[0]
    if kd.size != 1:
        kd = np.array([int(np.argmin(hav(st_lon, st_lat, SX, SY)))])
        assert hav(st_lon, st_lat, SX[kd[0]], SY[kd[0]]) < 0.01, nm
    kdao = int(kd[0])
    if in_dao:
        dd = GA[nm + "_daily_days"].astype(str)
        dao_checks.append({"gauge": nm, "json_n_hours_equals_parse": int(g["n_hours"]) == n_valid, "json_n_days_equals_replicated_paired_days":
                           int(g["n_days"]) == paired_days, "npz_daily_days_equals_json_n_days": int(dd.size) == int(g["n_days"]),
                           "json_span_equals_first_last_valid_day": g["span"] == [first[:10], last[:10]],
                           "json_lat_lon_equal_header": abs(g["lat"] - lat) < 1e-9 and abs(g["lon"] - lon) < 1e-9,
                           "skill_n_le_json_n_days": (int(sk["n"]) <= int(g["n_days"])) if sk else None})
    # mouths and stations
    dm = hav(lon, lat, MX, MY)
    i_all = int(np.argmin(dm))
    ia = np.where(SETA)[0]
    i_a = int(ia[np.argmin(dm[ia])])
    within = [int(i) for i in ia[np.argsort(dm[ia], kind="stable")] if dm[i] <= C.PAIR_RADIUS_KM]
    ra = M[i_a]
    k1 = int(ra["p1_station"])
    ds_ = hav(lon, lat, SX, SY)
    kn = int(np.argmin(ds_))
    sea_g = C.sea_r2(lat, lon)
    listed = bool(within) and int(in_gtsm.sum()) > 0
    rows.append({
        "gesla_file": nm, "site_name": hdr.get("SITE NAME", ""), "site_code": hdr.get("SITE CODE", ""), "country": hdr.get("COUNTRY", ""),
        "contributor": hdr.get("CONTRIBUTOR", ""), "originator": hdr.get("ORGINATOR", hdr.get("ORIGINATOR", "")),
        "lat": fmt(lat, 6), "lon": fmt(lon, 6), "sea_r2": sea_g,
        "header_start": hdr.get("START DATE/TIME", ""), "header_end": hdr.get("END DATE/TIME", ""),
        "header_number_of_years": hdr.get("NUMBER OF YEARS", ""), "datum_information": hdr.get("DATUM INFORMATION", ""),
        "instrument": hdr.get("INSTRUMENT", ""), "gauge_type": hdr.get("GAUGE TYPE", ""), "overall_record_quality": hdr.get("OVERALL RECORD QUALITY", ""),
        "n_data_rows": n_rows, "n_valid_hourly": n_valid, "first_valid_time": first or "", "last_valid_time": last or "",
        "valid_span_years": fmt(span_years, 2), "n_valid_days": int(vdays.size), "valid_days_years": fmt(vdays.size / 365.25, 2),
        "first_valid_day": str(vdays[0]) if vdays.size else "", "last_valid_day": str(vdays[-1]) if vdays.size else "",
        "n_valid_days_1980_2024": int(in_gtsm.sum()), "valid_years_1980_2024": fmt(in_gtsm.sum() / 365.25, 2),
        "n_valid_days_w1": int(in_w1.sum()),
        "in_dao_extraction": int(in_dao), "dao_skip_reason_replicated": dao_rule, "dao_run_log_text": run_log.get(nm, ""),
        "dao_paired_days_replicated": paired_days,
        "dao_n_hours": g.get("n_hours", ""), "dao_n_days": g.get("n_days", ""), "dao_span_start": (g.get("span") or ["", ""])[0],
        "dao_span_end": (g.get("span") or ["", ""])[1],
        "dao_daily_first_day": str(GA[nm + "_daily_days"][0]) if in_dao else "", "dao_daily_last_day": str(GA[nm + "_daily_days"][-1]) if in_dao else "",
        "dao_basin": g.get("basin", ""), "dao_ntr_p99_m": fmt(g.get("ntr_p99"), 4), "dao_ntr_max_m": fmt(g.get("ntr_max"), 4),
        "dao_skill_n_days": sk.get("n", ""), "dao_skill_pearson_r": fmt(sk.get("pearson_r"), 3), "dao_skill_kendall_tau": fmt(sk.get("tau"), 3),
        "dao_point_index": ip, "dao_point_lon": fmt(PTS[ip, 0], 4), "dao_point_lat": fmt(PTS[ip, 1], 4),
        "dao_point_km": fmt(hav(lon, lat, PTS[ip, 0], PTS[ip, 1]), 2),
        "dao_gtsm_station": kdao, "dao_gtsm_station_km": fmt(hav(lon, lat, SX[kdao], SY[kdao]), 2),
        "nearest_mouth_hyriv": M[i_all]["hyriv"], "nearest_mouth_name": M[i_all]["river_basin_name"], "nearest_mouth_km": fmt(dm[i_all], 2),
        "nearest_mouth_set_a_pre_g1": M[i_all]["set_a_pre_g1"], "nearest_mouth_in_turkiye": M[i_all]["in_turkiye"],
        "nearest_set_a_mouth_hyriv": ra["hyriv"], "nearest_set_a_mouth_name": ra["river_basin_name"], "nearest_set_a_mouth_km": fmt(dm[i_a], 2),
        "nearest_set_a_mouth_sea_r2": ra["sea_r2"], "gauge_and_nearest_set_a_mouth_same_sea_r2": int(ra["sea_r2"] == sea_g),
        "n_set_a_mouths_within_25km": len(within),
        "set_a_mouths_within_25km": ";".join("%s:%.2f" % (M[i]["hyriv"], dm[i]) for i in within),
        "within_25km_of_set_a": int(bool(within)),
        "p1_station_of_nearest_set_a_mouth": k1, "gauge_to_that_p1_station_km": fmt(hav(lon, lat, float(ra["p1_lon"]), float(ra["p1_lat"])), 2),
        "dao_gtsm_station_equals_that_p1_station": int(kdao == k1),
        "nearest_gtsm_station": kn, "nearest_gtsm_station_lon": fmt(SX[kn], 4), "nearest_gtsm_station_lat": fmt(SY[kn], 4),
        "nearest_gtsm_station_km": fmt(ds_[kn], 2), "nearest_gtsm_station_sea_r2": C.sea_r2(SY[kn], SX[kn]),
        "nearest_gtsm_station_in_cache67": int(kn in S379),
        "listed_spec_5_3": int(listed),
    })
    log("%-26s %-11s %8.4f N %8.4f E  valid days %5d (1980 to 2024: %5d)  DAO %s  skill r %s  nearest set-A mouth %s %s at %s km  "
        "within 25 km: %d  listed %d" % (nm, hdr.get("SITE NAME", ""), lat, lon, vdays.size, in_gtsm.sum(), "kept" if in_dao else "skipped (%s)" % dao_rule,
                                         rows[-1]["dao_skill_pearson_r"] or "-", ra["hyriv"], ra["river_basin_name"], rows[-1]["nearest_set_a_mouth_km"],
                                         len(within), listed))

checks["dao_extraction_consistency"] = dao_checks
bad = [c for c in dao_checks if not all(v for k, v in c.items() if k != "gauge" and v is not None)]
checks["dao_extraction_inconsistent_gauges"] = [c["gauge"] for c in bad]
checks["dao_skip_reasons_agree_with_run_log"] = {r["gesla_file"]: r["dao_run_log_text"] for r in rows if not r["in_dao_extraction"]}
log("DAO extraction replicated: %d kept gauges checked, inconsistent: %s" % (len(dao_checks), checks["dao_extraction_inconsistent_gauges"]))

# ------------------------------------------------------------------------------------------------ 3. spec 5.3 statements
kept = [r for r in rows if r["in_dao_extraction"]]
nd = np.array([int(r["dao_n_days"]) for r in kept])
starts = sorted(r["dao_daily_first_day"] for r in kept)
longest = sorted(kept, key=lambda r: -int(r["dao_n_days"]))[:2]
spec53 = {
    "kept_gauges": len(kept),
    "daily_record_years_min_max": [round(float(nd.min() / 365.25), 2), round(float(nd.max() / 365.25), 2)],
    "spec_statement_years": "1.3 to 5.4",
    "gauges_starting_2019_11_27_to_2021_01_18": sum(1 for s in starts if "20191127" <= s <= "20210118"),
    "spec_statement_start": "13 of 15 gauges start between 27 November 2019 and 18 January 2021",
    "two_longest": [{"gesla_file": r["gesla_file"], "site_name": r["site_name"], "lat": r["lat"], "lon": r["lon"], "sea_r2": r["sea_r2"],
                     "dao_n_days": r["dao_n_days"]} for r in longest],
    "spec_statement_longest": "only Mersin (1,900 days) and Sinop (1,967 days) approach 5 years",
    "max_valid_years_1980_2024_any_file": max(float(r["valid_years_1980_2024"]) for r in rows),
    "gauges_with_10_or_more_valid_years_1980_2024": sum(1 for r in rows if float(r["valid_years_1980_2024"]) >= 10),
    "listed_spec_5_3": [r["gesla_file"] for r in rows if r["listed_spec_5_3"]],
    "within_25km_of_set_a_but_no_1980_2024_days": [r["gesla_file"] for r in rows if r["within_25km_of_set_a"] and not r["listed_spec_5_3"]],
}
g1900 = [r for r in kept if int(r["dao_n_days"]) == 1900]
if g1900:
    spec53["gauge_with_1900_days"] = {"gesla_file": g1900[0]["gesla_file"], "site_name": g1900[0]["site_name"], "lat": g1900[0]["lat"],
                                      "lon": g1900[0]["lon"], "sea_r2": g1900[0]["sea_r2"]}
    if g1900[0]["sea_r2"] != "Mediterranean":
        notes.append("Spec r3 5.3 names the 1,900-day gauge Mersin; the file with 1,900 DAO days is %s (site name %s, %s N, %s E, r2 label %s), "
                     "not a Mediterranean gauge." % (g1900[0]["gesla_file"], g1900[0]["site_name"], g1900[0]["lat"], g1900[0]["lon"], g1900[0]["sea_r2"]))
checks["spec_5_3"] = spec53
log("spec 5.3: DAO daily records %.2f to %.2f years; %d of %d start 2019-11-27 to 2021-01-18; two longest %s; listed gauges %d" % (
    spec53["daily_record_years_min_max"][0], spec53["daily_record_years_min_max"][1], spec53["gauges_starting_2019_11_27_to_2021_01_18"], len(kept),
    [(x["gesla_file"], x["dao_n_days"], x["sea_r2"]) for x in spec53["two_longest"]], len(spec53["listed_spec_5_3"])))

# ------------------------------------------------------------------------------------------------ 4. write
COLS = [
    ("gesla_file", "file name in Coastal Flooding/gesla_turkey (GESLA-4 naming)"),
    ("site_name", "header SITE NAME"), ("site_code", "header SITE CODE"), ("country", "header COUNTRY"),
    ("contributor", "header CONTRIBUTOR"), ("originator", "header ORGINATOR (spelling of the GESLA header)"),
    ("lat", "header LATITUDE (degrees north)"), ("lon", "header LONGITUDE (degrees east)"), ("sea_r2", "r2 sea label of the gauge (spec 2.4 rule)"),
    ("header_start", "header START DATE/TIME"), ("header_end", "header END DATE/TIME"), ("header_number_of_years", "header NUMBER OF YEARS"),
    ("datum_information", "header DATUM INFORMATION"), ("instrument", "header INSTRUMENT"), ("gauge_type", "header GAUGE TYPE"),
    ("overall_record_quality", "header OVERALL RECORD QUALITY"),
    ("n_data_rows", "data rows in the file"),
    ("n_valid_hourly", "rows with use flag 1 and level between -9 and 99 m (DAO parse rule)"),
    ("first_valid_time", "first valid time (UTC, time zone hours 0)"), ("last_valid_time", "last valid time"),
    ("valid_span_years", "last minus first valid time (years of 365.25 days)"),
    ("n_valid_days", "days with at least 12 valid hourly values (DAO daily rule), whole record"),
    ("valid_days_years", "n_valid_days / 365.25"),
    ("first_valid_day", "first valid day"), ("last_valid_day", "last valid day"),
    ("n_valid_days_1980_2024", "valid days inside the GTSM period 1980-01-01 to 2024-12-31"),
    ("valid_years_1980_2024", "n_valid_days_1980_2024 / 365.25"),
    ("n_valid_days_w1", "valid days inside W1 (1981-09-01 to 2024-08-31)"),
    ("in_dao_extraction", "1 if surge_gesla_v2.json holds the gauge"),
    ("dao_skip_reason_replicated", "reason the DAO rules skip the gauge (replicated here)"),
    ("dao_run_log_text", "the DAO run log line for the gauge (run_final_gesla.txt)"),
    ("dao_paired_days_replicated", "valid days paired with the DAO series (day in paired_coastal_series and finite rain and wave at the DAO point)"),
    ("dao_n_hours", "surge_gesla_v2.json n_hours"), ("dao_n_days", "surge_gesla_v2.json n_days (daily residuals paired with the DAO series)"),
    ("dao_span_start", "surge_gesla_v2.json span start"), ("dao_span_end", "surge_gesla_v2.json span end"),
    ("dao_daily_first_day", "first day of the stored daily residuals (surge_gesla_v2.npz)"), ("dao_daily_last_day", "last day"),
    ("dao_basin", "DAO basin label of the nearest DAO point"),
    ("dao_ntr_p99_m", "surge_gesla_v2.json ntr_p99 (m): 99th percentile of the daily maximum non-tidal residual"),
    ("dao_ntr_max_m", "surge_gesla_v2.json ntr_max (m)"),
    ("dao_skill_n_days", "surge_gtsm_v2.json gesla_check n: days with both GTSM surge and GESLA residual"),
    ("dao_skill_pearson_r", "surge_gtsm_v2.json gesla_check pearson_r: GTSM daily maximum surge at dao_gtsm_station against the GESLA daily maximum residual"),
    ("dao_skill_kendall_tau", "surge_gtsm_v2.json gesla_check tau"),
    ("dao_point_index", "nearest of the 99 DAO points by the DAO planar metric (longitude scaled by cos 40 degrees)"),
    ("dao_point_lon", "its longitude"), ("dao_point_lat", "its latitude"), ("dao_point_km", "gauge to DAO point (km)"),
    ("dao_gtsm_station", "GTSM station of that DAO point (gtsm_at_points.npz; 0-based netCDF index)"),
    ("dao_gtsm_station_km", "gauge to that station (km)"),
    ("nearest_mouth_hyriv", "nearest set C mouth"), ("nearest_mouth_name", "its basin name"), ("nearest_mouth_km", "gauge to that mouth (km)"),
    ("nearest_mouth_set_a_pre_g1", "1 if that mouth is in set A before G1"), ("nearest_mouth_in_turkiye", "1 if that mouth is in Türkiye"),
    ("nearest_set_a_mouth_hyriv", "nearest set-A mouth"), ("nearest_set_a_mouth_name", "its basin name"),
    ("nearest_set_a_mouth_km", "gauge to that mouth (km)"), ("nearest_set_a_mouth_sea_r2", "its r2 sea label"),
    ("gauge_and_nearest_set_a_mouth_same_sea_r2", "1 if gauge and that mouth share the r2 label"),
    ("n_set_a_mouths_within_25km", "set-A mouths within 25 km of the gauge"),
    ("set_a_mouths_within_25km", "those mouths as hyriv:km, nearest first"),
    ("within_25km_of_set_a", "1 if at least one set-A mouth lies within 25 km"),
    ("p1_station_of_nearest_set_a_mouth", "P1 station of the nearest set-A mouth (the paired station for P4 surge skill)"),
    ("gauge_to_that_p1_station_km", "gauge to that P1 station (km)"),
    ("dao_gtsm_station_equals_that_p1_station", "1 if the DAO skill station is that P1 station"),
    ("nearest_gtsm_station", "nearest of all 43,119 GTSM stations to the gauge"), ("nearest_gtsm_station_lon", "its longitude"),
    ("nearest_gtsm_station_lat", "its latitude"), ("nearest_gtsm_station_km", "gauge to that station (km)"),
    ("nearest_gtsm_station_sea_r2", "its r2 sea label"), ("nearest_gtsm_station_in_cache67", "1 if it is one of the 379 cached stations"),
    ("listed_spec_5_3", "1 if within 25 km of a set-A mouth and with valid days in 1980 to 2024 (the spec 5.3 list)"),
]
NAMES = [c for c, _ in COLS]
with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=NAMES)
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in NAMES})

meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/74_p2_gesla_gauges.py", "task": "P1c", "trial": bool(A.trial), "g0": C.G0,
    "scope": "every GESLA file of the DAO extraction folder; the DAO surge skill is quoted, not recomputed; no download (D7)",
    "rules": {"valid_hourly": "use flag 1 and -9 < level < 99 m", "valid_day": "at least 12 valid hourly values", "dao_min_hours": MIN_HOURS_DAO,
              "dao_min_paired_days": MIN_PAIRED_DAYS_DAO, "dao_point_metric": "hypot((lon_point - lon) cos 40 deg, lat_point - lat)",
              "distances": "haversine with the Earth diameter of scripts 67 and 68", "radius_km": C.PAIR_RADIUS_KM, "w1": W1,
              "dao_skill": "Pearson r and Kendall tau between the GTSM daily maximum surge at the station of the nearest DAO point and the GESLA daily "
                           "maximum non-tidal residual (harmonic regression on the whole record with M2 S2 N2 K2 K1 O1 P1 Q1, annual and semi-annual "
                           "terms and a mean), over the days held by both series in 2006 to 2024 (surge_gtsm_v2.py)"},
    "inputs": {"gesla_folder": C.DAO_GESLA_TURKEY, "gesla41_zip": C.DAO_GESLA_ALL_ZIP, "dao_gesla_json": C.DAO_GESLA_JSON, "dao_gesla_npz": C.DAO_GESLA_NPZ,
               "dao_run_log": DAO_RUN_LOG, "dao_surge_gtsm_json": C.DAO_SURGE_GTSM_JSON, "dao_paired_series": C.DAO_PAIRED_SERIES,
               "dao_gtsm_at_points": C.DAO_GTSM_AT_POINTS, "gtsm_coordinates": C.twl_zip(1980) + " (" + first_nc + ")", "cache67": C.CACHE67,
               "master_table": MASTER_V1},
    "outputs": {"csv": OUT_CSV, "meta": OUT_META, "log": LOGFILE},
    "counts": {"files": len(rows), "in_dao_extraction": len(kept), "skipped_by_dao": [r["gesla_file"] for r in rows if not r["in_dao_extraction"]],
               "within_25km_of_set_a": sum(r["within_25km_of_set_a"] for r in rows), "listed_spec_5_3": sum(r["listed_spec_5_3"] for r in rows),
               "listed_with_dao_skill": sum(1 for r in rows if r["listed_spec_5_3"] and r["dao_skill_pearson_r"] != "")},
    "checks": checks,
    "columns": dict(COLS),
    "notes": [
        "Station numbers are 0-based netCDF station indices (convention of the script 67 cache and master table v1).",
        "Distances are straight (haversine); no water-path or water-body check is applied between gauges, mouths and stations.",
        "The DAO skill station is chosen through the DAO points and is not always the station nearest to the gauge or the P1 station of a mouth.",
        "No joint statistic is computed: the records on disk are far shorter than the 10 years spec 5.3 requires.",
        "Numbers in the csv have no thousands separators, so the file stays machine-readable.",
        "No P2 or later analysis is run (schedule D9).",
    ] + notes,
    "runtime_s": round(time.time() - t_start, 1),
}
with open(OUT_META, "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=1, ensure_ascii=False)
log("wrote %s (%d rows) and %s in %.1f s" % (OUT_CSV, len(rows), OUT_META, time.time() - t_start))
