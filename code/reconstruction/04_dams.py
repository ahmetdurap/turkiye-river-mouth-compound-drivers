"""04_dams.py - dam and reservoir layer for Turkiye from Global Dam Watch v1.0
with a small Wikipedia supplement for large dams that GDW lacks or leaves unnamed.

Primary source: GDW v1.0 (Lehner et al. 2024, Sci. Data 11:1069), figshare DOI
10.6084/m9.figshare.25988293, file GDW_v1_0_shp.zip (downloaded with curl from
https://ndownloader.figshare.com/files/47913754 into data/dams/, unzipped to
data/dams/GDW_v1_0_shp/). Barrier points carry DAM_NAME, RIVER, YEAR_DAM,
CAP_MCM, DAM_HGT_M, POWER_MW, CATCH_SKM and GDW's own snapped HYRIV_ID.
569 of the 715 Turkish barriers are unnamed satellite-derived entries
(GOODD / JRC-GSW / GROD) whose capacity, if any, is a surface-area estimate.

Supplement: dams with reservoir >= 0.3 km3 or >= 100 MW (or named in the task)
that are absent from GDW or present only as an unnamed barrier. Name, river,
year, height, capacity, power and coordinates are the values printed on the
Wikipedia page given in source_url (no fabricated numbers; blanks = not on the
page). A supplement within MERGE_KM of a GDW barrier is merged into that GDW
record (gdw_id kept, blanks filled, Wikipedia capacity preferred over the
satellite estimate which is kept in capacity_gdw_km3); otherwise it is added
as a new row with source = Wikipedia.

Outputs (all new files):
  data/dams/dams_tr.csv               barriers in Turkey (GDW + supplement)
  data/dams/dams_bbox.csv             all barriers in the reach bbox (incl. neighbours)
  data/dams/reaches_in_reservoirs.csv reaches with an endpoint inside a GDW reservoir polygon
  tables/04_dams_summary.json         key numbers
  logs/04_dams.log                    run log

Reach matching:
  reach_hyriv      task rule: nearest reach with upland >= 200 km2 within 5 km
                   (cKDTree on points densified along each reach chord at 1 km)
  reach_hyriv_best GDW's own snapped HYRIV_ID when that reach is in the npz,
                   has upland >= 200 km2 and lies within 5 km; else reach_hyriv
  gdw_hyriv        GDW's snapped HydroRIVERS id as delivered
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import sys
import csv
import json
import math
import time

import numpy as np
import shapefile
from scipy.spatial import cKDTree
from matplotlib.path import Path as MplPath

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = _P1
DAMDIR = ROOT + "/data/dams"
SHPDIR = DAMDIR + "/GDW_v1_0_shp"
BAR_SHP = SHPDIR + "/GDW_barriers_v1_0.shp"
RES_SHP = SHPDIR + "/GDW_reservoirs_v1_0.shp"
NPZ = ROOT + "/reaches_tr_bbox.npz"
LOG = ROOT + "/logs/04_dams.log"
SRC_URL = "https://doi.org/10.6084/m9.figshare.25988293"

BBOX = (25.0, 35.5, 45.5, 42.5)  # lon_min, lat_min, lon_max, lat_max
UPLAND_MIN = 200.0  # km2
MAX_DIST_KM = 5.0
MERGE_KM = 1.5
LAT0 = 39.0
BIG_CAP_KM3 = 0.3
BIG_MW = 100.0

# Wikipedia supplement: (name, river, year, cap_km3, height_m, power_mw, lon, lat, url, note)
WIKI = [
    ("Yusufeli", "Coruh", 2022, 2.130, 270, 540, 41.64528, 40.81722, "https://en.wikipedia.org/wiki/Yusufeli_Dam", ""),
    ("Berke", "Ceyhan", 1999, 0.427, 201, 510, 36.461347, 37.373256, "https://en.wikipedia.org/wiki/Berke_Dam", "HEPP 2001"),
    ("Muratli", "Coruh", 2005, 0.075, 44, 115, 41.71333, 41.46833, "https://en.wikipedia.org/wiki/Muratl%C4%B1_Dam", ""),
    ("Cetin", "Botan", 2020, 0.615, 165, 420, 42.37833, 37.97417, "https://en.wikipedia.org/wiki/%C3%87etin_Dam", "height 165 m foundation / 143 m thalweg"),
    ("Artvin", "Coruh", 2016, 0.167, 135, 340, 41.76975, 40.933833, "https://en.wikipedia.org/wiki/Artvin_Dam", ""),
    ("Alkumru", "Botan", 2011, "", 134, 265.5, 42.09278, 37.95917, "https://en.wikipedia.org/wiki/Alkumru_Dam", "capacity not on page; GDW spelling Alkmuru"),
    ("Beyhan I", "Murat", 2015, 0.369, 97, 582, 40.1357722, 38.7519333, "https://en.wikipedia.org/wiki/Beyhan_I_Dam", ""),
    ("Arkun", "Coruh", 2014, "", 140, 236.92, 41.2891917, 40.6761806, "https://en.wikipedia.org/wiki/Arkun_Dam", "capacity not on page"),
    ("Alpaslan II", "Murat", 2021, 2.431, 116, 280, 41.51833, 39.03528, "https://en.wikipedia.org/wiki/Alpaslan-2_Dam", ""),
    ("Kavsak Bendi", "Seyhan", 2014, 0.030, 88, 177, 35.5294, 37.5625778, "https://en.wikipedia.org/wiki/Kav%C5%9Fak_Bendi_Dam", ""),
    ("Bagistas 1", "Karasu (Euphrates)", 2015, "", 50, 140.4, 38.5229472, 39.4493167, "https://en.wikipedia.org/wiki/Ba%C4%9F%C4%B1%C5%9Fta%C5%9F_1_Dam", "capacity not on page"),
    ("Kopru", "Goksu (Seyhan)", 2012, 0.0932, 109, 148, 35.6136306, 37.6202, "https://en.wikipedia.org/wiki/K%C3%B6pr%C3%BC_Dam", ""),
    ("Gezende", "Ermenek", 1990, 0.092, 75, 159, 33.1906, 36.534, "https://en.wikipedia.org/wiki/Gezende_Dam", ""),
    ("Yamula", "Kizilirmak", 2005, 3.476, 115, 52, 35.26639, 38.8925, "https://en.wikipedia.org/wiki/Yamula_Dam_and_Hydroelectric_Plant", ""),
    ("Lower Kalekoy", "Murat", "", 0.5165, 115, 500, 40.709361, 38.83075, "https://en.wikipedia.org/wiki/Lower_Kalek%C3%B6y_Dam", "page status 'planned'; operator reports commissioning 2021"),
    ("Camlidere", "Bayindir", 1985, 1.226, 106, "", 32.38222, 40.38806, "https://tr.wikipedia.org/wiki/%C3%87aml%C4%B1dere_Baraj%C4%B1", "water supply"),
    ("Derbent", "Kizilirmak", 1990, 0.213, 33, 58, 35.84167, 41.46111, "https://en.wikipedia.org/wiki/Derbent_Dam", "named in task, below thresholds"),
    ("Alibey", "Alibey Creek", 1983, 0.0668, 30, "", 28.92026, 41.10138, "https://en.wikipedia.org/wiki/Alibey_Dam", "named in task, below thresholds"),
]

t0 = time.time()
logf = open(LOG, "w", encoding="utf-8")


def log(msg):
    line = "[%7.1fs] %s" % (time.time() - t0, msg)
    print(line)
    logf.write(line + "\n")
    logf.flush()


def nz(v, missing=-99):
    if v is None:
        return None
    try:
        if float(v) == missing:
            return None
    except (TypeError, ValueError):
        return None
    return v


def to_km(lon, lat):
    lon = np.asarray(lon, dtype=np.float64)
    lat = np.asarray(lat, dtype=np.float64)
    return (lon - 35.0) * 111.32 * math.cos(math.radians(LAT0)), (lat - LAT0) * 110.574


# ---------------------------------------------------------------- reaches ----
log("loading reaches npz")
z = np.load(NPZ)
hyriv = z["hyriv"]
upland = z["upland"].astype(np.float32)
rlen = z["length"].astype(np.float32)
x0 = z["x0"]; y0 = z["y0"]; x1 = z["x1"]; y1 = z["y1"]
del z
N = hyriv.size
hyriv_to_idx = {int(h): i for i, h in enumerate(hyriv)}
cand = np.where(upland >= UPLAND_MIN)[0]
log("reaches: %d, candidates with upland >= %.0f km2: %d" % (N, UPLAND_MIN, cand.size))

px, py, pidx = [], [], []
for i in cand:
    n = int(min(60, max(2, math.ceil(float(rlen[i])) + 1)))
    t = np.linspace(0.0, 1.0, n)
    px.append(x0[i] + (x1[i] - x0[i]) * t)
    py.append(y0[i] + (y1[i] - y0[i]) * t)
    pidx.append(np.full(n, i, dtype=np.int64))
px = np.concatenate(px); py = np.concatenate(py); pidx = np.concatenate(pidx)
kx, ky = to_km(px, py)
tree = cKDTree(np.column_stack([kx, ky]))
log("KD-tree built on %d points" % px.size)


def match_reach(lon, lat, gdw_idx=None):
    """Return (nearest_idx, dist_km, best_idx); None entries when no reach within 5 km."""
    qx, qy = to_km(lon, lat)
    q = np.array([float(qx), float(qy)])
    d, j = tree.query(q, k=1, distance_upper_bound=MAX_DIST_KM)
    if not np.isfinite(d):
        return None, None, None
    near = int(pidx[j])
    best = near
    if gdw_idx is not None and upland[gdw_idx] >= UPLAND_MIN:
        ids = tree.query_ball_point(q, r=MAX_DIST_KM)
        if gdw_idx in set(int(v) for v in pidx[ids]):
            best = int(gdw_idx)
    return near, float(d), best


# ---------------------------------------------------------------- barriers ---
log("reading GDW barriers in bbox")
rdr = shapefile.Reader(BAR_SHP, encoding="utf-8")
fields = [f[0] for f in rdr.fields[1:]]
rows = []
for sr in rdr.iterShapeRecords(bbox=list(BBOX)):
    rec = dict(zip(fields, list(sr.record)))
    pt = sr.shape.points[0]
    rec["_lon"] = float(pt[0]); rec["_lat"] = float(pt[1])
    rows.append(rec)
log("GDW barriers in bbox: %d" % len(rows))
dxy = max(abs(r["_lon"] - float(r["LONG_RIV"])) + abs(r["_lat"] - float(r["LAT_RIV"])) for r in rows)
log("max |shape point - LONG_RIV/LAT_RIV| = %.6f deg" % dxy)


def is_turkey(rec):
    return "turk" in (rec.get("COUNTRY") or "").lower() or "turk" in (rec.get("SEC_CNTRY") or "").lower()


out_cols = ["gdw_id", "name", "res_name", "alt_name", "river", "country", "sec_country",
            "admin_unit", "dam_type", "instream", "year_completed", "capacity_km3", "capacity_gdw_km3", "capacity_max_km3",
            "area_km2", "height_m", "length_m", "power_mw", "catch_gdw_km2", "dis_avg_m3s", "dor_pc",
            "main_use", "quality", "lon", "lat", "lon_dam", "lat_dam", "source", "source_url", "gdw_url",
            "orig_src", "grand_id", "gdw_hyriv", "gdw_hyriv_upland", "hylak_id",
            "reach_hyriv", "reach_upland", "reach_dist_km", "reach_hyriv_best", "reach_upland_best",
            "hyriv_agree", "big", "note"]


def fnum(v):
    return "" if v is None else float(v)


def isbig(cap, pw):
    return int((cap != "" and float(cap) >= BIG_CAP_KM3) or (pw != "" and float(pw) >= BIG_MW))


def reach_fields(near, d, best):
    return {
        "reach_hyriv": int(hyriv[near]) if near is not None else "",
        "reach_upland": float(upland[near]) if near is not None else "",
        "reach_dist_km": round(d, 3) if d is not None else "",
        "reach_hyriv_best": int(hyriv[best]) if best is not None else "",
        "reach_upland_best": float(upland[best]) if best is not None else "",
    }


records = []
for rec in rows:
    name = rec["DAM_NAME"] or rec["RES_NAME"] or ("GDW_%d" % rec["GDW_ID"])
    cap = nz(rec["CAP_MCM"], -99.0); capmax = nz(rec["CAP_MAX"], -99.0)
    hgt = nz(rec["DAM_HGT_M"]); yr = nz(rec["YEAR_DAM"]); pw = nz(rec["POWER_MW"])
    catch = nz(rec["CATCH_SKM"]); dis = nz(rec["DIS_AVG_LS"]); area = nz(rec["AREA_SKM"], -99.0)
    dor = nz(rec["DOR_PC"], -99.0)
    ghy = int(rec["HYRIV_ID"]) if rec["HYRIV_ID"] not in (None, "", 0, -99) else None
    gidx = hyriv_to_idx.get(ghy) if ghy is not None else None
    gup = float(upland[gidx]) if gidx is not None else None
    near, d, best = match_reach(rec["_lon"], rec["_lat"], gidx)
    londam = nz(rec["LONG_DAM"], 0.0); latdam = nz(rec["LAT_DAM"], 0.0)
    capk = round(float(cap) / 1000.0, 4) if cap is not None else ""
    pwv = float(pw) if pw is not None else ""
    r = {
        "gdw_id": int(rec["GDW_ID"]), "name": name,
        "res_name": rec["RES_NAME"] or "", "alt_name": rec["ALT_NAME"] or "", "river": rec["RIVER"] or "",
        "country": rec["COUNTRY"] or "", "sec_country": rec["SEC_CNTRY"] or "",
        "admin_unit": rec["ADMIN_UNIT"] or "", "dam_type": rec["DAM_TYPE"] or "", "instream": rec["INSTREAM"] or "",
        "year_completed": int(yr) if yr is not None else "",
        "capacity_km3": capk, "capacity_gdw_km3": capk,
        "capacity_max_km3": round(float(capmax) / 1000.0, 4) if capmax is not None else "",
        "area_km2": round(float(area), 3) if area is not None else "",
        "height_m": fnum(hgt), "length_m": fnum(nz(rec["DAM_LEN_M"])), "power_mw": pwv,
        "catch_gdw_km2": fnum(catch),
        "dis_avg_m3s": round(float(dis) / 1000.0, 3) if dis is not None else "",
        "dor_pc": fnum(dor), "main_use": rec["MAIN_USE"] or "", "quality": rec["QUALITY"] or "",
        "lon": round(rec["_lon"], 6), "lat": round(rec["_lat"], 6),
        "lon_dam": round(float(londam), 6) if londam is not None else "",
        "lat_dam": round(float(latdam), 6) if latdam is not None else "",
        "source": "GDW_v1_0", "source_url": SRC_URL, "gdw_url": rec["URL"] or "", "orig_src": rec["ORIG_SRC"] or "",
        "grand_id": int(rec["GRAND_ID"]) if nz(rec["GRAND_ID"]) not in (None, 0) else "",
        "gdw_hyriv": ghy if ghy is not None else "", "gdw_hyriv_upland": gup if gup is not None else "",
        "hylak_id": int(rec["HYLAK_ID"]) if nz(rec["HYLAK_ID"]) not in (None, 0) else "",
        "hyriv_agree": int(near is not None and ghy is not None and int(hyriv[near]) == ghy),
        "big": isbig(capk, pwv), "note": "", "_tr": is_turkey(rec),
    }
    r.update(reach_fields(near, d, best))
    records.append(r)

# ------------------------------------------------------------ supplement -----
glon = np.array([r["lon"] for r in records]); glat = np.array([r["lat"] for r in records])
gx, gy = to_km(glon, glat)
gtree = cKDTree(np.column_stack([gx, gy]))
n_merged = 0; n_added = 0
for (name, river, yr, cap, hgt, pw, lon, lat, url, note) in WIKI:
    qx, qy = to_km(lon, lat)
    dd, jj = gtree.query([float(qx), float(qy)], k=1)
    if dd < MERGE_KM:
        r = records[jj]
        old = r["name"]
        r["name"] = name
        if old and not old.startswith("GDW_") and old != name:
            r["alt_name"] = old
        if not r["river"]:
            r["river"] = river
        gdw_year = r["year_completed"]
        if yr != "":
            r["year_completed"] = yr
            if gdw_year != "" and gdw_year != yr:
                note = ("GDW year %s; " % gdw_year) + note
        if cap != "":
            r["capacity_km3"] = cap
        if r["height_m"] == "" and hgt != "":
            r["height_m"] = hgt
        if r["power_mw"] == "" and pw != "":
            r["power_mw"] = pw
        r["source"] = "GDW_v1_0+Wikipedia"
        r["source_url"] = url
        r["note"] = ("merged with unnamed GDW barrier %s at %.2f km; " % (old, dd)) + note
        r["big"] = isbig(r["capacity_km3"], r["power_mw"])
        r["_tr"] = True
        n_merged += 1
        log("  MERGED %-14s into GDW %s (%s, %.2f km): cap gdw %s -> %s, reach %s" % (
            name, r["gdw_id"], old, dd, r["capacity_gdw_km3"], r["capacity_km3"], r["reach_hyriv_best"]))
        continue
    near, d, best = match_reach(lon, lat, None)
    r = {
        "gdw_id": "", "name": name, "res_name": "", "alt_name": "", "river": river, "country": "Turkey", "sec_country": "",
        "admin_unit": "", "dam_type": "Dam", "instream": "", "year_completed": yr, "capacity_km3": cap, "capacity_gdw_km3": "",
        "capacity_max_km3": "", "area_km2": "", "height_m": hgt, "length_m": "", "power_mw": pw, "catch_gdw_km2": "",
        "dis_avg_m3s": "", "dor_pc": "", "main_use": "", "quality": "", "lon": lon, "lat": lat, "lon_dam": "", "lat_dam": "",
        "source": "Wikipedia", "source_url": url, "gdw_url": "", "orig_src": "Wikipedia", "grand_id": "",
        "gdw_hyriv": "", "gdw_hyriv_upland": "", "hylak_id": "", "hyriv_agree": "",
        "big": isbig(cap, pw), "note": ("nearest GDW barrier %.1f km; " % dd) + note, "_tr": True,
    }
    r.update(reach_fields(near, d, best))
    records.append(r)
    n_added += 1
    log("  ADDED  %-14s lon %.5f lat %.5f (nearest GDW %.1f km) -> reach %s upland %s dist %s" % (
        name, lon, lat, dd, r["reach_hyriv"], r["reach_upland"], r["reach_dist_km"]))
log("supplement: %d merged into unnamed GDW barriers, %d added as new rows" % (n_merged, n_added))


def capkey(r):
    return -(float(r["capacity_km3"]) if r["capacity_km3"] != "" else -1)


def write_csv(path, recs):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=out_cols, extrasaction="ignore")
        w.writeheader()
        for r in recs:
            w.writerow(r)


records.sort(key=capkey)
tr = [r for r in records if r["_tr"]]
write_csv(DAMDIR + "/dams_bbox.csv", records)
write_csv(DAMDIR + "/dams_tr.csv", tr)
log("wrote dams_bbox.csv (%d) and dams_tr.csv (%d)" % (len(records), len(tr)))

# ---------------------------------------------------------------- reservoirs -
log("reading GDW reservoir polygons in bbox and testing reach endpoints")
rres = shapefile.Reader(RES_SHP, encoding="utf-8")
pts0 = np.column_stack([x0, y0]); pts1 = np.column_stack([x1, y1])
inres = {}
n_poly = 0
for sr in rres.iterShapeRecords(bbox=list(BBOX)):
    n_poly += 1
    rec = sr.record
    gid = int(rec["GDW_ID"]); nm = rec["DAM_NAME"] or rec["RES_NAME"] or ""
    sh = sr.shape; bb = sh.bbox
    pre = ((x0 >= bb[0]) & (x0 <= bb[2]) & (y0 >= bb[1]) & (y0 <= bb[3])) | \
          ((x1 >= bb[0]) & (x1 <= bb[2]) & (y1 >= bb[1]) & (y1 <= bb[3]))
    sel = np.where(pre)[0]
    if sel.size == 0:
        continue
    parts = list(sh.parts) + [len(sh.points)]
    pts = np.asarray(sh.points, dtype=np.float64)
    hit0 = np.zeros(sel.size, dtype=bool); hit1 = np.zeros(sel.size, dtype=bool)
    for a, b in zip(parts[:-1], parts[1:]):
        ring = pts[a:b]
        if ring.shape[0] < 4:
            continue
        pth = MplPath(ring)
        hit0 ^= pth.contains_points(pts0[sel])
        hit1 ^= pth.contains_points(pts1[sel])
    for m, i in enumerate(sel):
        if hit0[m] or hit1[m]:
            h = int(hyriv[i])
            tag = ("start" if hit0[m] else "") + ("+" if (hit0[m] and hit1[m]) else "") + ("end" if hit1[m] else "")
            if h not in inres:
                inres[h] = (gid, nm, tag, float(upland[i]))
log("reservoir polygons in bbox: %d; reaches with an endpoint inside a reservoir: %d" % (n_poly, len(inres)))
with open(DAMDIR + "/reaches_in_reservoirs.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["hyriv", "upland_km2", "gdw_id", "dam_name", "endpoint_inside"])
    for h in sorted(inres):
        gid, nm, tag, up = inres[h]
        w.writerow([h, up, gid, nm, tag])

# ---------------------------------------------------------------- summary ----
def top10(recs):
    return [{"name": r["name"], "river": r["river"], "capacity_km3": r["capacity_km3"], "year": r["year_completed"],
             "source": r["source"], "reach_hyriv": r["reach_hyriv"], "reach_upland": r["reach_upland"],
             "reach_hyriv_best": r["reach_hyriv_best"]} for r in recs[:10]]


tr_gdw = [r for r in tr if r["source"].startswith("GDW")]
tr_wiki_only = [r for r in tr if r["source"] == "Wikipedia"]
tr_merged = [r for r in tr if r["source"] == "GDW_v1_0+Wikipedia"]
tr_matched = [r for r in tr if r["reach_hyriv"] != ""]
big = [r for r in tr if r["big"] == 1]
years = [r["year_completed"] for r in tr if r["year_completed"] != ""]
summary = {
    "source": "Global Dam Watch database v1.0 (Lehner et al. 2024), figshare DOI 10.6084/m9.figshare.25988293, "
              "GDW_v1_0_shp.zip (barrier points + reservoir polygons); Wikipedia supplement: %d dams merged into unnamed "
              "GDW barriers, %d added" % (len(tr_merged), len(tr_wiki_only)),
    "download_url": "https://ndownloader.figshare.com/files/47913754",
    "bbox": BBOX,
    "n_barriers_bbox_total": len(records),
    "n_dams_turkey_total": len(tr),
    "n_dams_turkey_from_gdw": len(tr_gdw),
    "n_dams_turkey_gdw_named": sum(1 for r in tr_gdw if not r["name"].startswith("GDW_")),
    "n_dams_turkey_gdw_unnamed": sum(1 for r in tr_gdw if r["name"].startswith("GDW_")),
    "n_dams_turkey_wikipedia_merged": len(tr_merged),
    "n_dams_turkey_wikipedia_added": len(tr_wiki_only),
    "n_dams_turkey_matched_reach": len(tr_matched),
    "n_dams_turkey_unmatched_on_small_streams": sum(1 for r in tr if r["reach_hyriv"] == "" and r["gdw_hyriv_upland"] != "" and float(r["gdw_hyriv_upland"]) < UPLAND_MIN),
    "n_dams_turkey_hyriv_nearest_agrees_gdw": sum(1 for r in tr_gdw if r["hyriv_agree"] == 1),
    "n_dams_turkey_big": len(big),
    "n_big_matched_reach": sum(1 for r in big if r["reach_hyriv"] != ""),
    "n_dams_turkey_with_capacity": sum(1 for r in tr if r["capacity_km3"] != ""),
    "n_dams_turkey_with_year": len(years),
    "year_range_turkey": [min(years), max(years)] if years else None,
    "total_capacity_turkey_km3": round(sum(float(r["capacity_km3"]) for r in tr if r["capacity_km3"] != ""), 1),
    "n_reservoir_polygons_bbox": n_poly,
    "n_reaches_endpoint_in_reservoir": len(inres),
    "largest10_turkey_by_capacity": top10(tr),
    "matching_rule": "reach_hyriv: nearest reach with upland >= 200 km2 within 5 km; reach_hyriv_best: GDW HYRIV_ID when "
                     "it qualifies (in npz, upland >= 200, within 5 km), else reach_hyriv",
}
with open(ROOT + "/tables/04_dams_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=1, ensure_ascii=False)
log(json.dumps(summary, indent=1, ensure_ascii=False))

unm = [r for r in big if r["reach_hyriv"] == ""]
log("big dams not matched to a reach: %d" % len(unm))
for r in unm:
    log("  UNMATCHED %s | %s | cap %s | %s MW | lon %.4f lat %.4f" % (r["name"], r["river"], r["capacity_km3"], r["power_mw"], r["lon"], r["lat"]))
dis = [r for r in big if r["reach_hyriv"] != "" and r["reach_hyriv_best"] != r["reach_hyriv"]]
log("big dams where reach_hyriv_best (GDW snap) differs from nearest: %d" % len(dis))
for r in dis:
    log("  DIFF %s | nearest %s (upland %s, %s km) | best %s (upland %s) | gdw catch %s" % (
        r["name"], r["reach_hyriv"], r["reach_upland"], r["reach_dist_km"], r["reach_hyriv_best"], r["reach_upland_best"], r["catch_gdw_km2"]))
log("big dams in Turkey (cap >= %.1f km3 or >= %.0f MW): %d" % (BIG_CAP_KM3, BIG_MW, len(big)))
for r in big:
    log("  BIG %-22s %-14s cap %-7s MW %-6s yr %-5s src %-20s reach_best %s upland %s" % (
        r["name"][:22], r["river"][:14], r["capacity_km3"], r["power_mw"], r["year_completed"], r["source"], r["reach_hyriv_best"], r["reach_upland_best"]))
log("done")
logf.close()
