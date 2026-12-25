"""70_p2_outlets_master.py  Outlet master table of this study (task P1a of 11 September 2026; spec r3 sections 2.3, 2.4, 3.4 and 3.5;
decisions D1, D2, D5 and D21 accepted at G0).

Purpose
  One row per sea-like outlet of set C (77 outlets): identity, mouth coordinates, upland area, in Türkiye, set A, B and C membership,
  sea labels (r2 coordinate rule and DAO nearest-point labels), dam flag and degree of regulation, incomplete basin flag, lagoon columns
  (the candidate column is left empty for task P1c), GloFAS v4 paired cell and distance, and the GTSM station pairing on the full
  43,119-station set with a water-body check: nearest (P1) and second-nearest (P2) qualifying station and the maximum-surge qualifying
  station within 25 km (P3), with distances. P1 or P2 stations that are not among the 379 stations of the script 67 cache are extracted
  from the raw zips (daily maximum surge and total water level, 1980 to 2024) into a new cache. Their tide is recorded as missing when
  script 68 cannot produce it without edits or overwriting (checked on the script text at run time).

Inputs (paths from code/p2_config.py; all read only)
  companion reconstruction: cache/outlets_daily_merra2_v1d3.npz and outlets_daily_era5_v1d3.npz (outlet order check), cache/glofas_paired_v1_index.npz
    and tables/glofas_pairs_v1_v4.csv, data/dams/dams_bbox.csv, dams_tr.csv and reaches_in_reservoirs.csv, cache/reach_table.npz
    (idx_down network), hydrorivers_tr_bbox_attrs.csv (DIS_AV_CMS, NEXT_DOWN), cache/products/floodfreq_merra2_v1d3.npz (companion reconstruction dam flag).
  this study: cache/gtsm_mouth_stations_daily_1980_2024.npz (script 67), cache/gtsm_tide_dmax_1980_2024_r2.npz (station labels, tide
    availability), data/gtsm/surge_dmax_1980..2005.zip and twl_dmax_1980..2024.zip, code/68_tide_harmonics.py (text only).
  DAO: gtsm/surge_dmax_2006..2024.zip; outputs/dao/paired_coastal_series.npz (pts, basins_v2).
  MERRA2_LND: cache_coastmask.npz (EMODnet 230 m land mask over GEBCO on the GEBCO 15 arcsec grid, read directly so coastmask.py never
    rebuilds or rewrites its cache) and coastmask.check_straits.

Method
  1. Sea-like outlets (script 67 rule recomputed): companion reconstruction export outlets (upland >= 500 km2), not endorheic, nearest GTSM station within
     50 km over all 43,119 stations (haversine, Earth diameter 12,742 km). Asserted equal (order included) to the script 67 cache.
  2. Station coordinates from the first member of twl_dmax_1980.zip, asserted identical to surge_dmax_1980.zip (this study) and
     surge_dmax_2006.zip (DAO). Station numbers are 0-based indices into the netCDF stations dimension (as in the script 67 cache);
     the netCDF variable "stations" is stored beside them (it differs from the index above about 27,000).
  3. Completeness of the 379-station cache: every station within 25 km of each of the 77 outlets must be in it (asserted).
  4. Water-body check (spec 2.4, D2) on the land mask: water pixels are labelled into 8-connected components; the largest component is
     the open sea (asserted to contain test points in the Black Sea, Marmara, Aegean and Mediterranean; Bosphorus and Dardanelles open).
     In a window of --window-km around each mouth, the mouth and every candidate station (straight distance <= --cand-km) are snapped to
     the nearest open-sea pixel, and the water-path length between them is the Dijkstra shortest path over 8-connected open-sea pixels
     (edge length from the pixel spacing at each row). A station qualifies when its r2 sea label equals the mouth's r2 label and its
     water path is at most --wb-factor x straight distance + --wb-add-km (defaults 2 and 10 km). A station across a peninsula or isthmus
     fails through the detour: 158 to 190 km at Saros (Marmara side of Gallipoli) and 115 to 169 km for the Black Sea-side stations near
     İzmit. The additive 10 km (not 2 km) keeps stations on the same open coast of a delta mouth whose open-sea snap sits behind a spit:
     with 2 km, Büyük Menderes station 2196 (4.26 km straight, 15.0 km water path, same Aegean shore) was rejected.
  5. Pairing: P1 = nearest qualifying station, P2 = second-nearest qualifying station, P3 = the qualifying station within 25 km with the
     largest 99th percentile of daily maximum surge over 1980 to 2024 (script 67 cache, the two artefact dates of spec 3.1 excluded; the
     spike screen itself is not applied to any series here). Also stored: raw nearest station over all 43,119 regardless of the check,
     and the stored script 67 pairing for comparison. Distant pairing flag: P1 farther than 25 km.
  6. Sea labels: r2 rule (spec 2.4) on the mouth coordinates; DAO label = basins_v2 of the nearest of the 99 DAO points (the 60 km
     fallback variant of the r1 pairing check is compared in the meta); r2 label of the P1 station.
  7. Flags and sets (D1): incomplete basin = companion reconstruction complete is False; lagoon flag before G1 = Köyceğiz 20680532 only (draft spec 3.5
     "the known case"; r3 set A count of 59 before the G1 lagoon decision); lagoon candidate column empty (task P1c, D21); G1 decision
     column empty. Set C = 77; set B = in Türkiye; set A = set B without incomplete, lagoon (pre-G1) or distant flag.
  8. Dams (spec 3.4, D5): dam_flag, dam_down, in_reservoir, count and largest capacity of dams >= 0.3 km3 upstream from companion reconstruction
     (floodfreq_merra2_v1d3.npz, dams_tr.csv rule), asserted reproduced here. Upstream reservoir capacity: sum of capacity_km3 of the
     dams_bbox.csv dams snapped to a reach (reach_hyriv_best, companion reconstruction script 04 rule) at or upstream of the mouth reach along idx_down
     of cache/reach_table.npz; dams without capacity are counted apart; unsnapped dams (small streams) cannot be placed. DOR = capacity /
     (DIS_AV_CMS x 31,557,600 s / 10^9) as a fraction. A check column applies the companion reconstruction flag rule to dams_bbox.csv instead of dams_tr.csv.
  9. GloFAS v4 (companion reconstruction pairing, penalised rule): row in glofas_paired_v1.npy, cell i, j, lat, lon, upstream area, area ratio, distance,
     relaxed bit; the index is asserted equal to tables/glofas_pairs_v1_v4.csv for the paired outlets.
  10. Extra stations: P1 and P2 stations outside the 379-station cache are read member by member (netCDF4 in memory) for surge 1980 to
      2024 (this study zips to 2005, DAO archive from 2006) and total water level 1980 to 2024; control stations from the cache are read the
      same way and compared with the cache. An existing extra cache with the same stations and passing checks is reused.

Outputs (never overwritten: an existing name gets a free _r2, _r3 ... variant)
  tables/p2_outlets_master_v1.csv          one row per outlet of set C, column dictionary in the meta
  tables/p2_outlets_master_v1_meta.json    rules, G0 record, parameters, checks, counts, distance statistics, spec comparisons, İzmit record
  cache/p2_extra_stations_daily_1980_2024_v1.npz   station_index, station_nc_id, lon, lat, sea_r2, dates, surge_dmax, twl_dmax
                                           (days x stations, float32, m), roles, meta (written only when such stations exist)
  logs/70_p2_outlets_master.log            timestamped log
  With --trial every output goes to the scratch folder t70_trial instead (the project folders are not written).

Usage
  python code/70_p2_outlets_master.py [--window-km 100] [--cand-km 90] [--wb-factor 2.0] [--wb-add-km 10.0] [--path-limit-km 300] [--trial]

Revised 11 September 2026 (G1 fix round; previous version code/_prev/70_p2_outlets_master_pre_usagefix_2026-09-11.py): the usage line
showed --wb-add-km 2.0, while the default and the final run use 10 km. Docstring only; no code change.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import csv
import json
import time
import zipfile
import argparse
import datetime as dt

import numpy as np
import netCDF4
from scipy import ndimage, sparse
from scipy.sparse.csgraph import dijkstra

CODE_DIR = _P2 + "/code"
sys.path.insert(0, CODE_DIR)
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--window-km", type=float, default=100.0, help="half-size of the mask window around a mouth (km)")
ap.add_argument("--cand-km", type=float, default=90.0, help="straight-distance limit of candidate stations (km)")
ap.add_argument("--wb-factor", type=float, default=2.0, help="water path <= factor x straight distance + add")
ap.add_argument("--wb-add-km", type=float, default=10.0, help="additive detour allowance (km); see the docstring for why 10 km")
ap.add_argument("--path-limit-km", type=float, default=300.0, help="Dijkstra search limit (km)")
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t70_trial")
A = ap.parse_args()

if A.trial:
    OUTDIR = C.SCRATCH + "/t70_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_CSV = OUTDIR + "/p2_outlets_master_v1.csv"
    OUT_META = OUTDIR + "/p2_outlets_master_v1_meta.json"
    OUT_EXTRA = OUTDIR + "/p2_extra_stations_daily_1980_2024_v1.npz"
    LOGFILE = OUTDIR + "/70_p2_outlets_master.log"
else:
    OUT_CSV = C.OUTPUTS["OUTLETS_MASTER"]
    OUT_META = C.OUTPUTS["OUTLETS_MASTER_META"]
    OUT_EXTRA = C.OUTPUTS["EXTRA_STATIONS"]
    LOGFILE = C.LOGS + "/70_p2_outlets_master.log"
log = C.logger(LOGFILE)

KOYCEGIZ, IZMIT, SAROS = 20680532, 20597551, 20600865
LAGOON_PRE_G1 = {KOYCEGIZ: "Köyceğiz: lake mouth, the known case of draft spec 3.5; excluded from set A before the G1 lagoon decision (r3 2.3)"}
RES_DEG = 1.0 / 240.0                                 # GEBCO 15 arcsec
KM_PER_DEG = C.EARTH_DIAMETER_KM / 2.0 * np.pi / 180.0  # 111.195 km
YEAR_S = 365.25 * 86400.0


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
    xf = float(x)
    return "" if not np.isfinite(xf) else ("%.*f" % (nd, xf))


def stats(v):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    if v.size == 0:
        return {"n": 0}
    return {"n": int(v.size), "le_8km": int((v <= 8).sum()), "le_25km": int((v <= 25).sum()), "min_km": round(float(v.min()), 3),
            "median_km": round(float(np.median(v)), 3), "mean_km": round(float(v.mean()), 3), "p90_km": round(float(np.percentile(v, 90)), 3),
            "max_km": round(float(v.max()), 3)}


t_start = time.time()
log("=== start 70_p2_outlets_master (window %.0f km, candidates %.0f km, water path <= %.2f x straight + %.1f km)%s" % (
    A.window_km, A.cand_km, A.wb_factor, A.wb_add_km, ", TRIAL: all outputs in " + C.SCRATCH + "/t70_trial" if A.trial else ""))
C.require("P1_OUTLETS_MERRA2", "P1_OUTLETS_ERA5", "P1_GLOFAS_INDEX", "P1_GLOFAS_PAIRS_CSV", "P1_DAMS_BBOX", "P1_DAMS_TR",
          "P1_RESERVOIR_REACHES", "P1_REACH_TABLE", "P1_HYRIV_ATTRS", "P1_FLOODFREQ_MERRA2", "CACHE67", "TIDE_R2", "SCRIPT68",
          "DAO_PAIRED_SERIES", "M2L_COASTMASK_PY", "M2L_COASTMASK_CACHE", "GTSM_SURGE_ZIP_P2", "GTSM_SURGE_ZIP_DAO", "GTSM_TWL_ZIP")
checks = {}
notes = []

# ------------------------------------------------------------------------------------------------ 1. outlets and station coordinates
m2 = np.load(C.P1_OUTLETS_MERRA2, allow_pickle=True)
e5 = np.load(C.P1_OUTLETS_ERA5, allow_pickle=True)
checks["era5_outlet_order_equals_merra2"] = bool(np.array_equal(m2["hyriv"], e5["hyriv"]))
assert checks["era5_outlet_order_equals_merra2"]
HY = m2["hyriv"].astype(np.int64); OX = m2["x_dn"].astype(float); OY = m2["y_dn"].astype(float)
ENDO = m2["endorheic"].astype(bool); INTR = m2["in_tr"].astype(bool); COMPLETE = m2["complete"].astype(bool)
UPL = m2["upland"].astype(float); BNAME = m2["basin_name"]; DAMF = m2["dam_flag"].astype(int)


def member_coords(zpath):
    with zipfile.ZipFile(zpath) as z:
        first = sorted(n for n in z.namelist() if n.endswith(".nc"))[0]
        ds = netCDF4.Dataset("coords.nc", memory=z.read(first))
        try:
            return (np.asarray(ds["station_x_coordinate"][:], float), np.asarray(ds["station_y_coordinate"][:], float),
                    np.asarray(ds["stations"][:]).astype(np.int64))
        finally:
            ds.close()


SX, SY, SNC = member_coords(C.twl_zip(1980))
for zp in (C.surge_zip(1980), C.surge_zip(2006)):
    x2, y2, n2 = member_coords(zp)
    assert np.array_equal(SX, x2) and np.array_equal(SY, y2) and np.array_equal(SNC, n2), "station coordinates differ in %s" % zp
checks["station_coordinates_identical_twl1980_surge1980_surge2006"] = True
NST = SX.size
assert NST == C.N_STATIONS_GTSM, NST
log("stations: %s in the files, coordinates identical in twl_dmax_1980, surge_dmax_1980 and surge_dmax_2006 (DAO)" % format(NST, ","))

D = hav(OX[:, None], OY[:, None], SX[None, :], SY[None, :])
sea_like = (~ENDO) & (D.min(1) <= C.SEA_LIKE_MAX_KM)
IDX = np.where(sea_like)[0]
c67 = np.load(C.CACHE67, allow_pickle=True)
S379 = c67["station_index"].astype(np.int64)
checks["sea_like_outlets"] = int(IDX.size)
checks["sea_like_order_equals_cache67"] = bool(np.array_equal(HY[IDX], c67["outlet_hyriv"].astype(np.int64)))
assert IDX.size == 77 and checks["sea_like_order_equals_cache67"], (IDX.size,)
assert np.array_equal(INTR[IDX], c67["outlet_in_tr"].astype(bool))
set379 = set(S379.tolist())
miss25 = {int(HY[i]): [int(k) for k in np.where(D[i] <= C.PAIR_RADIUS_KM)[0] if int(k) not in set379] for i in IDX}
miss25 = {h: v for h, v in miss25.items() if v}
checks["cache67_complete_within_25km"] = {"outlets_checked": int(IDX.size), "stations_within_25km_total": int(sum((D[i] <= 25).sum() for i in IDX)),
                                          "missing": miss25}
assert not miss25, miss25
assert np.array_equal(c67["lon"], SX[S379].astype(np.float32)) and np.array_equal(c67["lat"], SY[S379].astype(np.float32))
log("sea-like outlets: %d (in Türkiye %d), order equal to the script 67 cache; all %s station-outlet pairs within 25 km are in the 379-station cache" % (
    IDX.size, int(INTR[IDX].sum()), format(checks["cache67_complete_within_25km"]["stations_within_25km_total"], ",")))

tide = np.load(C.TIDE_R2, allow_pickle=True)
assert np.array_equal(tide["station_index"].astype(np.int64), S379)
sea_st379 = np.array([C.sea_r2(SY[k], SX[k]) for k in S379])
checks["r2_rule_reproduces_tide_r2_station_labels"] = bool(np.array_equal(sea_st379, tide["sea"].astype(str)))
assert checks["r2_rule_reproduces_tide_r2_station_labels"]
TIDE_SET = set(S379.tolist())

# ------------------------------------------------------------------------------------------------ 2. land mask and open sea
sys.path.insert(0, C.M2L)
from coastmask import check_straits  # noqa: E402  (pure function; load_mask is not called, so the MERRA2_LND cache is never rewritten)
cm = np.load(C.M2L_COASTMASK_CACHE, allow_pickle=True)
key = "{west}_{east}_{south}_{north}".format(**C.COASTMASK_BBOX)
assert str(cm["key"]) == key, (str(cm["key"]), key)
GLAT, GLON, LAND = cm["glat"].astype(float), cm["glon"].astype(float), cm["land"].astype(bool)
assert np.allclose(np.diff(GLAT), RES_DEG) and np.allclose(np.diff(GLON), RES_DEG)
check_straits(LAND, GLAT, GLON)
lab, ncomp = ndimage.label(~LAND, structure=np.ones((3, 3), bool))
sizes = np.bincount(lab.ravel()); sizes[0] = 0; big = int(np.argmax(sizes))
OPEN = lab == big
tests = {"Black Sea 43.0 N 34.0 E": (43.0, 34.0), "Marmara 40.8 N 28.0 E": (40.8, 28.0), "Aegean 39.0 N 25.5 E": (39.0, 25.5),
         "Mediterranean 34.5 N 30.0 E": (34.5, 30.0)}
tres = {k: bool(OPEN[np.abs(GLAT - la).argmin(), np.abs(GLON - lo).argmin()]) for k, (la, lo) in tests.items()}
checks["open_sea_component"] = {"water_components": int(ncomp), "open_sea_pixels": int(sizes[big]), "test_points_in_open_sea": tres,
                                "straits_open": True}
assert all(tres.values()), tres
del lab
log("land mask %s (key %s): %s water components, open sea %s pixels, test points %s, Bosphorus and Dardanelles open" % (
    "x".join(map(str, LAND.shape)), key, format(int(ncomp), ","), format(int(sizes[big]), ","), json.dumps(tres)))


def water_paths(i):
    """Snap the mouth and candidate stations to open-sea pixels and return candidate rows with water-path lengths."""
    la, lo = OY[i], OX[i]
    dlat = A.window_km / KM_PER_DEG; dlon = A.window_km / (KM_PER_DEG * np.cos(np.radians(la)))
    j0, j1 = int(np.searchsorted(GLAT, la - dlat)), int(np.searchsorted(GLAT, la + dlat))
    i0, i1 = int(np.searchsorted(GLON, lo - dlon)), int(np.searchsorted(GLON, lo + dlon))
    W = OPEN[j0:j1, i0:i1]; wl = GLAT[j0:j1]; wo = GLON[i0:i1]; ny, nx = W.shape
    dy = KM_PER_DEG * RES_DEG; dxr = KM_PER_DEG * RES_DEG * np.cos(np.radians(wl))
    node = -np.ones(W.shape, np.int64); node[W] = np.arange(int(W.sum()))
    ea, eb, ew = [], [], []

    def add(sa, sb, w):
        a = node[sa]; b = node[sb]; m = (a >= 0) & (b >= 0)
        ea.append(a[m]); eb.append(b[m]); ew.append(np.broadcast_to(w, a.shape)[m])
    add((slice(0, ny), slice(0, nx - 1)), (slice(0, ny), slice(1, nx)), dxr[:, None])
    add((slice(0, ny - 1), slice(0, nx)), (slice(1, ny), slice(0, nx)), np.full((ny - 1, 1), dy))
    diag = np.sqrt(((dxr[:-1] + dxr[1:]) / 2) ** 2 + dy ** 2)[:, None]
    add((slice(0, ny - 1), slice(0, nx - 1)), (slice(1, ny), slice(1, nx)), diag)
    add((slice(0, ny - 1), slice(1, nx)), (slice(1, ny), slice(0, nx - 1)), diag)
    nn = int(W.sum())
    G = sparse.coo_matrix((np.concatenate(ew), (np.concatenate(ea), np.concatenate(eb))), shape=(nn, nn)).tocsr()
    _, (ri, ci) = ndimage.distance_transform_edt(~W, sampling=(dy, KM_PER_DEG * RES_DEG * np.cos(np.radians(la))), return_indices=True)

    def snap(lat, lon):
        r = int(np.clip(np.floor((lat - wl[0]) / RES_DEG + 0.5), 0, ny - 1)); c = int(np.clip(np.floor((lon - wo[0]) / RES_DEG + 0.5), 0, nx - 1))
        rr, cc = int(ri[r, c]), int(ci[r, c])
        return int(node[rr, cc]), float(hav(lon, lat, wo[cc], wl[rr]))
    src, src_km = snap(la, lo)
    dist = dijkstra(G, directed=False, indices=src, limit=A.path_limit_km)
    cand = np.where(D[i] <= A.cand_km)[0]
    cand = cand[np.argsort(D[i, cand], kind="stable")]
    rows = []
    for k in cand:
        inside = wl[0] <= SY[k] <= wl[-1] and wo[0] <= SX[k] <= wo[-1]
        if not inside:
            continue
        nk, snap_km = snap(SY[k], SX[k])
        wp = float(dist[nk])
        sea_k = C.sea_r2(SY[k], SX[k])
        ok = bool(sea_k == C.sea_r2(la, lo) and np.isfinite(wp) and wp <= A.wb_factor * D[i, k] + A.wb_add_km)
        rows.append(dict(k=int(k), km=float(D[i, k]), sea=sea_k, path=wp, snap=snap_km, ok=ok))
    return rows, src_km


# ------------------------------------------------------------------------------------------------ 3. pairing per outlet
dates67 = c67["dates"].astype("datetime64[D]")
keep_days = ~np.isin(dates67.astype(str), np.array(C.SPIKE_DATES))
assert int((~keep_days).sum()) == 2
S67 = c67["surge_dmax"]
p99_screen = np.percentile(S67[keep_days], 99, axis=0)
p99_raw = np.percentile(S67, 99, axis=0)
pos379 = {int(k): j for j, k in enumerate(S379)}

PAIR = {}
t0 = time.time()
for n_, i in enumerate(IDX):
    rows, src_km = water_paths(i)
    q = [r for r in rows if r["ok"]]
    within = [r for r in q if r["km"] <= C.PAIR_RADIUS_KM]
    p3 = None; p3_raw_same = None; p3_share = None
    if within:
        cols = [pos379[r["k"]] for r in within]
        j = int(np.argmax(p99_screen[cols])); p3 = within[j]
        p3_raw_same = bool(int(np.argmax(p99_raw[cols])) == j)
        mx = np.argmax(S67[keep_days][:, cols], axis=1)
        p3_share = float((mx == j).mean())
    kraw = np.argsort(D[i], kind="stable")[:2]
    j67n, j67s = int(c67["outlet_nearest"][n_]), int(c67["outlet_second"][n_])
    PAIR[int(HY[i])] = dict(rows=rows, src_km=src_km, p1=q[0] if len(q) > 0 else None, p2=q[1] if len(q) > 1 else None, within=within,
                            p3=p3, p3_raw_same=p3_raw_same, p3_share=p3_share, n_all25=int((D[i] <= C.PAIR_RADIUS_KM).sum()),
                            raw1=int(kraw[0]), raw1_km=float(D[i, kraw[0]]), raw2=int(kraw[1]), raw2_km=float(D[i, kraw[1]]),
                            c67n=int(S379[j67n]), c67n_km=float(c67["outlet_nearest_km"][n_]), c67s=int(S379[j67s]), c67s_km=float(c67["outlet_second_km"][n_]))
    raw_rows = {r["k"]: r for r in rows}
    PAIR[int(HY[i])]["raw1_ok"] = raw_rows[int(kraw[0])]["ok"] if int(kraw[0]) in raw_rows else None
log("water-body check and pairing for %d outlets done in %.1f s" % (IDX.size, time.time() - t0))

# stored script 67 nearest equals raw nearest wherever the raw nearest lies within 25 km
bad67 = [h for h, p in PAIR.items() if p["raw1_km"] <= 25 and (p["raw1"] != p["c67n"] or abs(p["raw1_km"] - p["c67n_km"]) > 0.01)]
checks["cache67_nearest_equals_raw_nearest_within_25km"] = {"mismatches": bad67}
assert not bad67, bad67

# ------------------------------------------------------------------------------------------------ 4. sea labels
dao = np.load(C.DAO_PAIRED_SERIES, allow_pickle=True)
PTS, PB = dao["pts"].astype(float), dao["basins_v2"].astype(str)
dao_name = {"BlackSea": "Black Sea", "Marmara": "Marmara", "Aegean": "Aegean", "Mediterranean": "Mediterranean"}
SEA_R2, SEA_DAO, SEA_DAO_KM, SEA_DAO60 = {}, {}, {}, {}
for i in IDX:
    h = int(HY[i])
    SEA_R2[h] = C.sea_r2(OY[i], OX[i])
    d = hav(OX[i], OY[i], PTS[:, 0], PTS[:, 1]); j = int(np.argmin(d))
    SEA_DAO[h] = dao_name[PB[j]]; SEA_DAO_KM[h] = float(d[j])
    if d[j] < 60:
        b = PB[j]
    elif OY[i] >= 41.3 and OX[i] >= 27.4:
        b = "BlackSea"
    elif OY[i] < 36.9 and OX[i] > 29:
        b = "Mediterranean"
    else:
        b = "Aegean"
    SEA_DAO60[h] = dao_name[b]

# ------------------------------------------------------------------------------------------------ 5. dams and degree of regulation
ff = np.load(C.P1_FLOODFREQ_MERRA2, allow_pickle=True)
fpos = {int(h): j for j, h in enumerate(ff["hyriv"])}
rt = np.load(C.P1_REACH_TABLE, allow_pickle=True)
rpos = {int(h): j for j, h in enumerate(rt["hyriv"])}
idx_down = rt["idx_down"].astype(np.int64)
nr = idx_down.size


def upstream_dams(path_csv):
    n_cap = np.zeros(nr, np.int32); s_cap = np.zeros(nr); n_nocap = np.zeros(nr, np.int32)
    n_big = np.zeros(nr, np.int32); max_big = np.zeros(nr); n_rows = 0; n_unsnapped = 0; n_big_unsnapped = 0
    with open(path_csv, encoding="utf-8") as f:
        for d in csv.DictReader(f):
            n_rows += 1
            try:
                cap = float(d.get("capacity_km3") or "nan")
            except ValueError:
                cap = np.nan
            try:
                j = rpos[int(float(d.get("reach_hyriv_best") or ""))]
            except Exception:
                n_unsnapped += 1; n_big_unsnapped += int(cap >= 0.3); continue
            steps = 0
            while j != -1 and steps < 20000:
                if np.isfinite(cap):
                    n_cap[j] += 1; s_cap[j] += cap
                else:
                    n_nocap[j] += 1
                if cap >= 0.3:
                    n_big[j] += 1; max_big[j] = max(max_big[j], cap)
                j = int(idx_down[j]); steps += 1
    return dict(n_cap=n_cap, s_cap=s_cap, n_nocap=n_nocap, n_big=n_big, max_big=max_big, rows=n_rows, unsnapped=n_unsnapped, big_unsnapped=n_big_unsnapped)


DB = upstream_dams(C.P1_DAMS_BBOX)
DT = upstream_dams(C.P1_DAMS_TR)
in_res_set = set()
with open(C.P1_RESERVOIR_REACHES, encoding="utf-8") as f:
    for d in csv.DictReader(f):
        try:
            in_res_set.add(int(float(d["hyriv"])))
        except Exception:
            pass
ATTR = {}
want = set(int(HY[i]) for i in IDX)
with open(C.P1_HYRIV_ATTRS, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        h = int(r["HYRIV_ID"])
        if h in want:
            ATTR[h] = dict(dis=float(r["DIS_AV_CMS"]), upland=float(r["UPLAND_SKM"]), next_down=int(r["NEXT_DOWN"]), endo=int(r["ENDORHEIC"]))
assert len(ATTR) == 77
DAM = {}
bad_dam = []
for i in IDX:
    h = int(HY[i]); j = rpos[h]; k = fpos[h]
    p1_flag = int(ff["dam_flag"][k]); p1_down = int(ff["dam_down"][k]); p1_inres = int(ff["in_res"][k])
    rep_down = int(DT["n_big"][j] > 0); rep_inres = int(h in in_res_set)
    if (p1_flag != DAMF[i] or p1_down != rep_down or p1_inres != rep_inres or int(ff["dam_n_up"][k]) != int(DT["n_big"][j])
            or abs(float(ff["dam_cap_up_km3"][k]) - float(DT["max_big"][j])) > 1e-6 or abs(ATTR[h]["upland"] - UPL[i]) > 1e-6):
        bad_dam.append(h)
    vol = ATTR[h]["dis"] * YEAR_S / 1e9
    DAM[h] = dict(flag=p1_flag, down=p1_down, inres=p1_inres, n_big=int(ff["dam_n_up"][k]), max_big=float(ff["dam_cap_up_km3"][k]),
                  res_n=int(DB["n_cap"][j]), res_nocap=int(DB["n_nocap"][j]), res_cap=float(DB["s_cap"][j]), dis=ATTR[h]["dis"], vol=vol,
                  dor=(float(DB["s_cap"][j]) / vol) if vol > 0 else np.nan, flag_bbox=int((DB["n_big"][j] > 0) or rep_inres),
                  n_big_bbox=int(DB["n_big"][j]), next_down=ATTR[h]["next_down"])
checks["paper1_dam_flag_reproduced_with_dams_tr"] = {"mismatches": bad_dam}
assert not bad_dam, bad_dam
checks["dams_bbox"] = {"rows": DB["rows"], "unsnapped": DB["unsnapped"], "unsnapped_ge_0p3_km3": DB["big_unsnapped"]}
checks["dams_tr"] = {"rows": DT["rows"], "unsnapped": DT["unsnapped"], "unsnapped_ge_0p3_km3": DT["big_unsnapped"]}
log("dams: companion reconstruction flag reproduced at all 77 outlets from dams_tr.csv; dams_bbox.csv %s rows, %s not snapped to a reach (%d of them >= 0.3 km3)" % (
    format(DB["rows"], ","), format(DB["unsnapped"], ","), DB["big_unsnapped"]))

# ------------------------------------------------------------------------------------------------ 6. GloFAS v4 pairing
g = np.load(C.P1_GLOFAS_INDEX, allow_pickle=True)
gpos = {int(h): j for j, h in enumerate(g["hyriv"])}
gmeta = json.loads(str(g["meta_json"]))
relaxed_bit = int(gmeta["flag_bits"]["relaxed"])
PCSV = {}
with open(C.P1_GLOFAS_PAIRS_CSV, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        PCSV[int(r["hyriv"])] = r
GL = {}
bad_gl = []
for i in IDX:
    h = int(HY[i])
    if h not in gpos:
        GL[h] = None
        continue
    j = gpos[h]; r = PCSV.get(h)
    rec = dict(row=j, ci=int(g["cell_i"][j]), cj=int(g["cell_j"][j]), lat=float(g["cell_lat"][j]), lon=float(g["cell_lon"][j]),
               up=float(g["uparea"][j]), ratio=float(g["ratio"][j]), dist=float(g["dist_km"][j]), relaxed=int((int(g["flags"][j]) >> relaxed_bit) & 1))
    if (r is None or r["paired"] != "1" or int(r["cell_i"]) != rec["ci"] or int(r["cell_j"]) != rec["cj"]
            or abs(float(r["dist_km"]) - rec["dist"]) > 1e-3 or abs(float(r["uparea_km2"]) - rec["up"]) > 1e-3):
        bad_gl.append(h)
    GL[h] = rec
checks["glofas_index_equals_pairs_v1_v4_csv"] = {"paired_outlets": int(sum(1 for v in GL.values() if v)), "mismatches": bad_gl}
assert not bad_gl, bad_gl

# ------------------------------------------------------------------------------------------------ 7. flags and sets
REC = {}
for i in IDX:
    h = int(HY[i]); p = PAIR[h]
    distant = p["p1"] is None or p["p1"]["km"] > C.PAIR_RADIUS_KM
    lag = h in LAGOON_PRE_G1
    reasons = []
    if not INTR[i]:
        reasons.append("outside Türkiye")
    if not COMPLETE[i]:
        reasons.append("incomplete basin")
    if lag:
        reasons.append("lagoon flag before G1")
    if distant:
        reasons.append("distant pairing")
    set_b = bool(INTR[i]); set_a = bool(INTR[i] and COMPLETE[i] and not lag and not distant)
    REC[h] = dict(i=int(i), distant=distant, lagoon=lag, set_a=set_a, set_b=set_b, reasons="; ".join(reasons) if not set_a else "")

# ------------------------------------------------------------------------------------------------ 8. extra stations (P1 or P2 outside the 379 cache)
roles = {}
for h, p in PAIR.items():
    for role in ("p1", "p2"):
        if p[role] is not None and p[role]["k"] not in set379:
            roles.setdefault(p[role]["k"], []).append("%s of %d" % (role.upper(), h))
EXTRA = sorted(roles)
controls = [k for k in (6711, 6433) if k in set379]
extra_info = {"stations": EXTRA, "roles": {str(k): v for k, v in roles.items()}}


def time_of(ds):
    tv = ds["time"]; m = re.match(r"days since (\d{4}-\d{2}-\d{2})", tv.units)
    assert m and getattr(tv, "calendar", "proleptic_gregorian") in ("proleptic_gregorian", "gregorian", "standard"), (tv.units,)
    return np.datetime64(m.group(1), "D") + np.asarray(tv[:], np.int64).astype("timedelta64[D]")


def read_series(stations):
    cols = np.array(sorted(stations), np.int64)
    out = {}
    for var, zipper in (("surge", C.surge_zip), ("waterlevel", C.twl_zip)):
        ds_, vs_, srcs = [], [], []
        for y in range(1980, 2025):
            zp = zipper(y); srcs.append(zp)
            with zipfile.ZipFile(zp) as z:
                names = sorted(n for n in z.namelist() if n.endswith(".nc"))
                assert len(names) == 12, (zp, len(names))
                for nm in names:
                    ds = netCDF4.Dataset("m.nc", memory=z.read(nm))
                    try:
                        ds_.append(time_of(ds))
                        v = ds[var][:, cols]
                        vs_.append(np.ma.filled(v.astype(np.float64), np.nan).astype(np.float32))
                    finally:
                        ds.close()
        out[var] = (np.concatenate(ds_), np.concatenate(vs_, axis=0), cols, srcs)
    return out


expect = np.arange(np.datetime64(C.DATES_GTSM[0]), np.datetime64(C.DATES_GTSM[1]) + np.timedelta64(1, "D"), dtype="datetime64[D]")
extra_path_used = None
tide_note = None
if EXTRA:
    reuse = None
    for cand in [OUT_EXTRA] + sorted(p for p in (OUT_EXTRA[:-4] + "_r%d.npz" % k for k in range(2, 20)) if os.path.exists(p)):
        if os.path.exists(cand):
            with np.load(cand, allow_pickle=True) as z:
                mt = json.loads(str(z["meta"]))
                if np.array_equal(z["station_index"].astype(np.int64), np.array(EXTRA)) and mt.get("checks", {}).get("ok"):
                    reuse = cand; break
    if reuse:
        extra_path_used = reuse
        log("extra stations %s: reused %s" % (EXTRA, reuse))
    else:
        t1 = time.time()
        R = read_series(EXTRA + controls)
        dS, vS, cols, srcS = R["surge"]; dT, vT, _, srcT = R["waterlevel"]
        ck = {"days_expected": int(expect.size), "surge_dates_continuous": bool(dS.size == expect.size and np.array_equal(dS, expect)),
              "twl_dates_continuous": bool(dT.size == expect.size and np.array_equal(dT, expect))}
        ce = [list(cols).index(k) for k in EXTRA]; cc = [list(cols).index(k) for k in controls]
        ck["surge_nan"] = int(np.isnan(vS[:, ce]).sum()); ck["twl_nan"] = int(np.isnan(vT[:, ce]).sum())
        ctrl = {}
        for k, j in zip(controls, cc):
            a67s = S67[:, pos379[k]]; a67t = c67["twl_dmax"][:, pos379[k]]
            ctrl[str(k)] = {"surge_max_abs_diff_m": float(np.max(np.abs(vS[:, j] - a67s))), "twl_max_abs_diff_m": float(np.max(np.abs(vT[:, j] - a67t))),
                            "surge_exact_equal_days": int((vS[:, j] == a67s).sum()), "twl_exact_equal_days": int((vT[:, j] == a67t).sum())}
        ck["control_stations_against_cache67"] = ctrl
        ck["ok"] = bool(ck["surge_dates_continuous"] and ck["twl_dates_continuous"] and ck["surge_nan"] == 0 and ck["twl_nan"] == 0
                        and all(v["surge_max_abs_diff_m"] < 1e-6 and v["twl_max_abs_diff_m"] < 1e-6 for v in ctrl.values()))
        log("extra stations read in %.1f min: %s" % ((time.time() - t1) / 60, json.dumps(ck)))
        assert ck["ok"], ck
        spike_vals = {}
        for dstr in C.SPIKE_DATES:
            t = int(np.where(expect.astype(str) == dstr)[0][0])
            spike_vals[dstr] = {str(k): {"surge_m": round(float(vS[t, j]), 3), "twl_m": round(float(vT[t, j]), 3)} for k, j in zip(EXTRA, ce)}
        meta_x = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/70_p2_outlets_master.py", "task": "P1a", "g0": C.G0,
                  "content": "raw daily maximum surge (surge_dmax) and total water level (twl_dmax) of GTSM v3 at this study P1 or P2 stations outside cache/gtsm_mouth_stations_daily_1980_2024.npz; not spike-screened (spec 3.1 applies the whole-date mask in the analysis series)",
                  "station_index": "0-based index into the 43,119 netCDF stations dimension (as in the script 67 cache)",
                  "roles": extra_info["roles"],
                  "sources": {"surge_1980_2005": C.GTSM_SURGE_ZIP_P2, "surge_2006_2024": C.GTSM_SURGE_ZIP_DAO, "twl_1980_2024": C.GTSM_TWL_ZIP},
                  "reading": "netCDF4 in memory, auto mask and scale (int16 x 0.001 m), float64 then float32, fill values to NaN",
                  "checks": ck, "values_on_spec_3_1_artefact_dates": spike_vals, "tide": "see tide_status in the master table meta"}
        extra_path_used = C.fresh(OUT_EXTRA)
        np.savez_compressed(extra_path_used, station_index=np.array(EXTRA, np.int32), station_nc_id=SNC[EXTRA].astype(np.int32),
                            lon=SX[EXTRA].astype(np.float32), lat=SY[EXTRA].astype(np.float32), sea_r2=np.array([C.sea_r2(SY[k], SX[k]) for k in EXTRA]),
                            dates=expect, surge_dmax=vS[:, ce], twl_dmax=vT[:, ce], meta=json.dumps(meta_x, ensure_ascii=False))
        log("wrote %s (%s days x %d stations)" % (extra_path_used, format(expect.size, ","), len(EXTRA)))
    # tide: can script 68 produce these stations without edits or overwriting?
    txt = open(C.SCRIPT68, encoding="utf-8").read()
    sig_set = 'assert not missing, "stations not in the set: %s" % missing' in txt
    sig_c67 = 'assert np.array_equal(sel, c["station_index"].astype(np.int64)), "station_index differs from the script 67 cache"' in txt
    sig_trial = 'SCRATCH + "/t68_trial_r2/cache"' in txt
    radius_needed = max(PAIR[h]["p1"]["km"] if PAIR[h]["p1"] else 0 for h in PAIR)
    tide_note = {"available": False, "stations": EXTRA,
                 "reason": ("script 68 cannot produce these stations without an edit: --stations accepts only indices inside the station set that it "
                            "recomputes with the script 67 rule (stations within --radius-km, default 25 km, of a sea-like outlet; assert 'stations not in the set'); "
                            "the extra stations lie farther than 25 km from every sea-like outlet, and a larger --radius-km changes that set, which the script "
                            "asserts equal to the script 67 cache ('station_index differs from the script 67 cache'); trial runs also write only to the scratch folder. "
                            "The tide (and hence TWLd, ST and the level term) of these stations is therefore missing until an approved new version of the tide script exists."),
                 "script68_text_checks": {"stations_must_be_in_rule_set": sig_set, "rule_set_asserted_equal_to_cache67": sig_c67, "trial_outputs_in_scratch": sig_trial},
                 "farthest_P1_distance_km": round(float(radius_needed), 3)}
    assert sig_set and sig_c67, "script 68 text changed; recheck whether it now supports the extra stations"
    log("tide for extra stations %s: missing (%s)" % (EXTRA, "script 68 restricts --stations to the 25 km rule set asserted equal to the script 67 cache"))
else:
    log("no P1 or P2 station outside the 379-station cache; no extra cache written")

# ------------------------------------------------------------------------------------------------ 9. table
COLS = [
    ("hyriv", "HydroRIVERS HYRIV_ID of the outlet (mouth) reach"),
    ("p1_outlet_row", "row of the outlet in companion reconstruction outlets_daily_merra2_v1d3.npz and outlets_daily_era5_v1d3.npz (same order)"),
    ("river_basin_name", "basin_name as stored by companion reconstruction (empty for unnamed outlets)"),
    ("lon_mouth", "longitude of the downstream end of the outlet reach (companion reconstruction x_dn, degrees east)"),
    ("lat_mouth", "latitude of the downstream end of the outlet reach (companion reconstruction y_dn, degrees north)"),
    ("upland_km2", "upstream area UPLAND_SKM (km2)"),
    ("in_turkiye", "1 if companion reconstruction in_tr"),
    ("set_a_pre_g1", "1 if in set A (primary) before the G1 lagoon decision: in Türkiye, complete basin, no lagoon flag before G1, P1 within 25 km"),
    ("set_b", "1 if in set B (all Turkish sea mouths)"),
    ("set_c", "1 for all sea-like outlets (set C)"),
    ("set_a_exclusion", "reasons for not being in set A (semicolon separated)"),
    ("sea_r2", "sea label of the mouth by the r2 coordinate rule (spec 2.4, D2)"),
    ("sea_dao", "sea label of the nearest of the 99 DAO points (basins_v2), sensitivity (D2)"),
    ("dao_point_km", "distance from the mouth to that DAO point (km)"),
    ("sea_labels_agree", "1 if sea_r2 equals sea_dao"),
    ("complete_basin", "companion reconstruction complete flag (1 complete, 0 incomplete)"),
    ("incomplete_basin_flag", "1 if the basin lacks upstream area outside the domain"),
    ("hyriv_next_down", "HydroRIVERS NEXT_DOWN of the outlet reach (0 for a sink)"),
    ("dam_flag", "companion reconstruction dam flag: at or downstream of a GDW dam >= 0.3 km3 of dams_tr.csv, or endpoint inside a reservoir polygon"),
    ("dam_down", "companion reconstruction: at or downstream of a dam >= 0.3 km3 (dams_tr.csv)"),
    ("in_reservoir", "companion reconstruction: outlet reach endpoint inside a reservoir polygon"),
    ("dams_ge_0p3_up_n", "companion reconstruction: number of dams >= 0.3 km3 at or upstream (dams_tr.csv)"),
    ("dams_ge_0p3_up_max_km3", "companion reconstruction: largest capacity among them (km3)"),
    ("dam_flag_bbox_rule", "check: the companion reconstruction flag rule applied to dams_bbox.csv (dams outside Türkiye included)"),
    ("reservoirs_up_n", "dams of dams_bbox.csv with capacity, snapped to a reach at or upstream of the mouth"),
    ("reservoirs_up_no_capacity_n", "snapped dams at or upstream without capacity (not in the capacity sum)"),
    ("reservoir_capacity_up_km3", "sum of capacity_km3 of reservoirs_up_n (km3)"),
    ("dis_av_cms", "HydroRIVERS DIS_AV_CMS of the outlet reach (m3 s-1, long-term naturalised mean)"),
    ("annual_flow_km3", "DIS_AV_CMS x 31,557,600 s / 10^9 (km3 per year)"),
    ("dor", "degree of regulation: reservoir_capacity_up_km3 / annual_flow_km3 (fraction)"),
    ("lagoon_flag_pre_g1", "1 for Köyceğiz only (draft spec 3.5 known case), excluded from set A before G1"),
    ("lagoon_candidate_p1c", "empty here; filled by task P1c with the D21 EMODnet enclosed-water rule"),
    ("lagoon_decision_g1", "empty; the author's per-mouth decision at G1 with reason"),
    ("glofas_paired", "1 if paired with a GloFAS v4 cell by companion reconstruction (reaches >= 1,000 km2)"),
    ("glofas_npy_row", "row of the pair in companion reconstruction cache/glofas_paired_v1.npy and its index"),
    ("glofas_cell_i", "GloFAS cell row index in the companion reconstruction subset grid"),
    ("glofas_cell_j", "GloFAS cell column index in the companion reconstruction subset grid"),
    ("glofas_cell_lat", "GloFAS cell centre latitude"),
    ("glofas_cell_lon", "GloFAS cell centre longitude"),
    ("glofas_uparea_km2", "GloFAS upstream area of the cell (km2)"),
    ("glofas_area_ratio", "GloFAS upstream area / UPLAND_SKM"),
    ("glofas_dist_km", "distance from the reach downstream end to the cell centre (km)"),
    ("glofas_relaxed", "1 if paired by the relaxed search"),
    ("wb_mouth_open_sea_km", "distance from the mouth to its nearest open-sea pixel of the land mask (km)"),
    ("gtsm_n_within_25km", "GTSM stations within 25 km of the mouth (all 43,119 considered)"),
    ("gtsm_n_qualifying_within_25km", "of which qualifying (same r2 label, water path rule)"),
    ("p1_station", "P1: nearest qualifying station (0-based netCDF station index)"),
    ("p1_station_nc_id", "value of the netCDF variable stations for P1"),
    ("p1_lon", "P1 station longitude"),
    ("p1_lat", "P1 station latitude"),
    ("p1_km", "straight distance mouth to P1 (km)"),
    ("p1_water_path_km", "water-path length between the open-sea snaps of mouth and P1 (km)"),
    ("p1_sea_r2", "r2 label of the P1 station"),
    ("p1_in_cache67", "1 if P1 is among the 379 stations of the script 67 cache"),
    ("p1_series_file", "cache file holding the P1 surge and total water level series"),
    ("p1_tide_available", "1 if P1 is in cache/gtsm_tide_dmax_1980_2024_r2.npz"),
    ("p2_station", "P2: second-nearest qualifying station"),
    ("p2_station_nc_id", "value of the netCDF variable stations for P2"),
    ("p2_km", "straight distance mouth to P2 (km)"),
    ("p2_water_path_km", "water-path length mouth to P2 (km)"),
    ("p2_sea_r2", "r2 label of the P2 station"),
    ("p2_in_cache67", "1 if P2 is among the 379 cached stations"),
    ("p2_series_file", "cache file holding the P2 series"),
    ("p2_tide_available", "1 if P2 is in the r2 tide cache"),
    ("p3_maxsurge_station", "qualifying station within 25 km with the largest surge p99 1980 to 2024 (artefact dates of spec 3.1 excluded)"),
    ("p3_maxsurge_km", "straight distance mouth to that station (km)"),
    ("p3_maxsurge_surge_p99_m", "its surge_dmax 99th percentile (m)"),
    ("p3_maxsurge_share_days", "share of days on which it has the highest surge_dmax among the qualifying stations within 25 km"),
    ("p3_qualifying_stations", "qualifying station indices within 25 km (semicolon separated), the P3 daily maximum set"),
    ("distant_pairing_flag", "1 if no qualifying station lies within 25 km (P1 farther than 25 km)"),
    ("raw_nearest_station", "nearest station over all 43,119 without the water-body check"),
    ("raw_nearest_km", "its distance (km)"),
    ("raw_nearest_qualifies", "1 if it passes the water-body check"),
    ("cache67_nearest_station", "nearest station stored by script 67 (searched among the 379 stations only)"),
    ("cache67_nearest_km", "its stored distance (km)"),
    ("cache67_second_station", "second-nearest station stored by script 67"),
    ("cache67_second_km", "its stored distance (km)"),
    ("p1_equals_cache67_nearest", "1 if P1 equals the stored script 67 nearest station"),
]
header = [c for c, _ in COLS]
rel = lambda p: p.replace(C.P2 + "/", "") if p else ""
series_file_67 = rel(C.CACHE67)
series_file_x = rel(extra_path_used) if extra_path_used else ""
rows_out = []
for i in IDX:
    h = int(HY[i]); p = PAIR[h]; r = REC[h]; dm = DAM[h]; gl = GL[h]
    p1, p2, p3 = p["p1"], p["p2"], p["p3"]
    row = {
        "hyriv": h, "p1_outlet_row": int(i), "river_basin_name": str(BNAME[i]), "lon_mouth": fmt(OX[i], 6), "lat_mouth": fmt(OY[i], 6),
        "upland_km2": fmt(UPL[i], 1), "in_turkiye": int(INTR[i]), "set_a_pre_g1": int(r["set_a"]), "set_b": int(r["set_b"]), "set_c": 1,
        "set_a_exclusion": r["reasons"], "sea_r2": SEA_R2[h], "sea_dao": SEA_DAO[h], "dao_point_km": fmt(SEA_DAO_KM[h], 3),
        "sea_labels_agree": int(SEA_R2[h] == SEA_DAO[h]), "complete_basin": int(COMPLETE[i]), "incomplete_basin_flag": int(not COMPLETE[i]),
        "hyriv_next_down": dm["next_down"], "dam_flag": dm["flag"], "dam_down": dm["down"], "in_reservoir": dm["inres"],
        "dams_ge_0p3_up_n": dm["n_big"], "dams_ge_0p3_up_max_km3": fmt(dm["max_big"], 4), "dam_flag_bbox_rule": dm["flag_bbox"],
        "reservoirs_up_n": dm["res_n"], "reservoirs_up_no_capacity_n": dm["res_nocap"], "reservoir_capacity_up_km3": fmt(dm["res_cap"], 4),
        "dis_av_cms": fmt(dm["dis"], 3), "annual_flow_km3": fmt(dm["vol"], 4), "dor": fmt(dm["dor"], 4),
        "lagoon_flag_pre_g1": int(r["lagoon"]), "lagoon_candidate_p1c": "", "lagoon_decision_g1": "",
        "glofas_paired": int(gl is not None), "glofas_npy_row": gl["row"] if gl else "", "glofas_cell_i": gl["ci"] if gl else "",
        "glofas_cell_j": gl["cj"] if gl else "", "glofas_cell_lat": fmt(gl["lat"], 4) if gl else "", "glofas_cell_lon": fmt(gl["lon"], 4) if gl else "",
        "glofas_uparea_km2": fmt(gl["up"], 1) if gl else "", "glofas_area_ratio": fmt(gl["ratio"], 4) if gl else "",
        "glofas_dist_km": fmt(gl["dist"], 3) if gl else "", "glofas_relaxed": gl["relaxed"] if gl else "",
        "wb_mouth_open_sea_km": fmt(p["src_km"], 3), "gtsm_n_within_25km": p["n_all25"], "gtsm_n_qualifying_within_25km": len(p["within"]),
        "distant_pairing_flag": int(r["distant"]),
        "raw_nearest_station": p["raw1"], "raw_nearest_km": fmt(p["raw1_km"], 3),
        "raw_nearest_qualifies": "" if p["raw1_ok"] is None else int(p["raw1_ok"]),
        "cache67_nearest_station": p["c67n"], "cache67_nearest_km": fmt(p["c67n_km"], 3), "cache67_second_station": p["c67s"],
        "cache67_second_km": fmt(p["c67s_km"], 3), "p1_equals_cache67_nearest": int(p1 is not None and p1["k"] == p["c67n"]),
    }
    for tag, q in (("p1", p1), ("p2", p2)):
        if q is None:
            for c in ("station", "station_nc_id", "km", "water_path_km", "sea_r2", "in_cache67", "series_file", "tide_available"):
                row["%s_%s" % (tag, c)] = ""
            if tag == "p1":
                row["p1_lon"] = row["p1_lat"] = ""
            continue
        row["%s_station" % tag] = q["k"]; row["%s_station_nc_id" % tag] = int(SNC[q["k"]])
        row["%s_km" % tag] = fmt(q["km"], 3); row["%s_water_path_km" % tag] = fmt(q["path"], 3); row["%s_sea_r2" % tag] = q["sea"]
        row["%s_in_cache67" % tag] = int(q["k"] in set379)
        row["%s_series_file" % tag] = series_file_67 if q["k"] in set379 else series_file_x
        row["%s_tide_available" % tag] = int(q["k"] in TIDE_SET)
        if tag == "p1":
            row["p1_lon"] = fmt(SX[q["k"]], 3); row["p1_lat"] = fmt(SY[q["k"]], 3)
    if p3 is None:
        row.update({"p3_maxsurge_station": "", "p3_maxsurge_km": "", "p3_maxsurge_surge_p99_m": "", "p3_maxsurge_share_days": "", "p3_qualifying_stations": ""})
    else:
        row.update({"p3_maxsurge_station": p3["k"], "p3_maxsurge_km": fmt(p3["km"], 3), "p3_maxsurge_surge_p99_m": fmt(p99_screen[pos379[p3["k"]]], 4),
                    "p3_maxsurge_share_days": fmt(p["p3_share"], 4), "p3_qualifying_stations": ";".join(str(w["k"]) for w in p["within"])})
    rows_out.append(row)
assert all(set(r_) == set(header) for r_ in rows_out)

# ------------------------------------------------------------------------------------------------ 10. summaries and spec comparison
def cnt(pred, seas=True):
    hs = [h for h in PAIR if pred(h)]
    return {"n": len(hs), **({s: sum(1 for h in hs if SEA_R2[h] == s) for s in C.SEAS} if seas else {})}


def cnt_dao(pred):
    hs = [h for h in PAIR if pred(h)]
    return {"n": len(hs), **{s: sum(1 for h in hs if SEA_DAO[h] == s) for s in C.SEAS}}


inA = lambda h: REC[h]["set_a"]; inB = lambda h: REC[h]["set_b"]
summary = {
    "set_c": cnt(lambda h: True), "set_b": cnt(inB), "set_a_pre_g1": cnt(inA), "set_b_dao_labels": cnt_dao(inB), "set_a_dao_labels": cnt_dao(inA),
    "dam_flagged_set_b": cnt(lambda h: inB(h) and DAM[h]["flag"]), "dam_flagged_set_a": cnt(lambda h: inA(h) and DAM[h]["flag"]),
    "glofas_paired_set_b": cnt(lambda h: inB(h) and GL[h] is not None), "glofas_paired_set_a": cnt(lambda h: inA(h) and GL[h] is not None),
    "glofas_paired_dam_flagged_set_b": cnt(lambda h: inB(h) and GL[h] is not None and DAM[h]["flag"]),
    "glofas_paired_dam_flagged_set_a": cnt(lambda h: inA(h) and GL[h] is not None and DAM[h]["flag"]),
    "incomplete_set_b": [h for h in PAIR if inB(h) and not COMPLETE[REC[h]["i"]]],
    "largest_unpaired_glofas_set_b_km2": round(max(float(UPL[REC[h]["i"]]) for h in PAIR if inB(h) and GL[h] is None), 1),
    "upland_set_b_km2": {"min": round(float(min(UPL[REC[h]["i"]] for h in PAIR if inB(h))), 1), "median": round(float(np.median([UPL[REC[h]["i"]] for h in PAIR if inB(h)])), 1),
                         "max": round(float(max(UPL[REC[h]["i"]] for h in PAIR if inB(h))), 1)},
    "twelve_largest_set_b_dam_flagged": int(sum(DAM[h]["flag"] for h in sorted([h for h in PAIR if inB(h)], key=lambda h: -UPL[REC[h]["i"]])[:12])),
    "dam_flag_bbox_rule_differs": [h for h in PAIR if DAM[h]["flag"] != DAM[h]["flag_bbox"]],
    "dao_label_60km_fallback_differs_from_nearest_point": [h for h in PAIR if SEA_DAO60[h] != SEA_DAO[h]],
    "next_down_nonzero": [h for h in PAIR if DAM[h]["next_down"] != 0],
}
for nm, pred in (("set_b", inB), ("set_a_pre_g1", inA), ("set_c", lambda h: True)):
    hs = [h for h in PAIR if pred(h)]
    summary["distances_%s" % nm] = {
        "p1": stats([PAIR[h]["p1"]["km"] if PAIR[h]["p1"] else np.nan for h in hs]),
        "p1_distinct_stations": len(set(PAIR[h]["p1"]["k"] for h in hs if PAIR[h]["p1"])),
        "p1_water_path": stats([PAIR[h]["p1"]["path"] if PAIR[h]["p1"] else np.nan for h in hs]),
        "p2": stats([PAIR[h]["p2"]["km"] if PAIR[h]["p2"] else np.nan for h in hs]),
        "p3_maxsurge": stats([PAIR[h]["p3"]["km"] if PAIR[h]["p3"] else np.nan for h in hs]),
        "p3_qualifying_stations_per_mouth": {"min": int(min(len(PAIR[h]["within"]) for h in hs)), "median": float(np.median([len(PAIR[h]["within"]) for h in hs])),
                                             "max": int(max(len(PAIR[h]["within"]) for h in hs)), "mouths_with_none": [h for h in hs if not PAIR[h]["within"]]},
        "p3_maxsurge_equals_p1": int(sum(1 for h in hs if PAIR[h]["p3"] and PAIR[h]["p1"] and PAIR[h]["p3"]["k"] == PAIR[h]["p1"]["k"])),
        "p3_argmax_changes_without_artefact_exclusion": [h for h in hs if PAIR[h]["p3_raw_same"] is False],
        "cache67_nearest": stats([PAIR[h]["c67n_km"] for h in hs]),
        "cache67_nearest_distinct_stations": len(set(PAIR[h]["c67n"] for h in hs)),
        "cache67_second": stats([PAIR[h]["c67s_km"] for h in hs]),
        "p1_differs_from_cache67_nearest": [h for h in hs if not (PAIR[h]["p1"] and PAIR[h]["p1"]["k"] == PAIR[h]["c67n"])],
        "raw_nearest_fails_check": [h for h in hs if PAIR[h]["raw1_ok"] is False],
        "p1_label_differs_from_mouth_r2": [h for h in hs if PAIR[h]["p1"] and PAIR[h]["p1"]["sea"] != SEA_R2[h]],
        "cache67_nearest_label_differs_from_mouth_r2": [h for h in hs if C.sea_r2(SY[PAIR[h]["c67n"]], SX[PAIR[h]["c67n"]]) != SEA_R2[h]],
    }

SPEC = {  # spec r3 numbers (sections 1, 2.3, 2.4, 3.4, 3.5, 11)
    "set_c": 77, "set_b": 63, "set_a_pre_g1": 59,
    "set_b_r2": {"Black Sea": 28, "Marmara": 6, "Aegean": 11, "Mediterranean": 18},
    "set_b_dao": {"Black Sea": 28, "Marmara": 7, "Aegean": 11, "Mediterranean": 17},
    "set_a_r2": {"Black Sea": 28, "Marmara": 5, "Aegean": 10, "Mediterranean": 16},
    "dam_flagged_set_b": 14, "dam_flagged_set_a": 14, "glofas_paired_set_b": 37, "glofas_paired_set_a": 34,
    "glofas_paired_set_a_by_sea": {"Black Sea": 13, "Marmara": 4, "Aegean": 5, "Mediterranean": 12}, "glofas_paired_dam_flagged": 12,
    "incomplete_set_b": [20597827, 20692476], "twelve_largest_dam_flagged": 9,
    "stored_p1_set_b": {"le_8km": 58, "le_25km": 62, "median_km": 3.47, "distinct": 60}, "stored_p2_median_77_km": 7.36,
    "izmit_stored": {"station": 6711, "km": 63.1}, "izmit_true_nearest_km": 37.8,
    "saros_stored": {"station": 6443, "km": 10.0}, "saros_alternative": {"station": 6433, "km": 10.1},
    "upland_set_b": {"min": 506.9, "max": 75678.6, "median": 1231}, "largest_unpaired_glofas_km2": 1127.7,
}
cmp = []


def comp(name, got, exp, tol=0.0):
    if isinstance(exp, dict):
        ok = all(abs(float(got.get(k, np.nan)) - float(v)) <= tol for k, v in exp.items())
    elif isinstance(exp, list):
        ok = sorted(got) == sorted(exp)
    else:
        ok = abs(float(got) - float(exp)) <= tol
    cmp.append({"item": name, "spec": exp, "this_run": got, "agrees": bool(ok)})


sb = summary["distances_set_b"]
comp("set C size", summary["set_c"]["n"], SPEC["set_c"]); comp("set B size", summary["set_b"]["n"], SPEC["set_b"])
comp("set A size before G1", summary["set_a_pre_g1"]["n"], SPEC["set_a_pre_g1"])
comp("set B by sea, r2 rule", {s: summary["set_b"][s] for s in C.SEAS}, SPEC["set_b_r2"])
comp("set B by sea, DAO labels", {s: summary["set_b_dao_labels"][s] for s in C.SEAS}, SPEC["set_b_dao"])
comp("set A by sea, r2 rule", {s: summary["set_a_pre_g1"][s] for s in C.SEAS}, SPEC["set_a_r2"])
comp("dam-flagged, set B", summary["dam_flagged_set_b"]["n"], SPEC["dam_flagged_set_b"])
comp("dam-flagged, set A", summary["dam_flagged_set_a"]["n"], SPEC["dam_flagged_set_a"])
comp("GloFAS paired, set B", summary["glofas_paired_set_b"]["n"], SPEC["glofas_paired_set_b"])
comp("GloFAS paired, set A", summary["glofas_paired_set_a"]["n"], SPEC["glofas_paired_set_a"])
comp("GloFAS paired, set A by sea", {s: summary["glofas_paired_set_a"][s] for s in C.SEAS}, SPEC["glofas_paired_set_a_by_sea"])
comp("GloFAS paired dam-flagged, set A", summary["glofas_paired_dam_flagged_set_a"]["n"], SPEC["glofas_paired_dam_flagged"])
comp("GloFAS paired dam-flagged, set B", summary["glofas_paired_dam_flagged_set_b"]["n"], SPEC["glofas_paired_dam_flagged"])
comp("incomplete basins, set B", summary["incomplete_set_b"], SPEC["incomplete_set_b"])
comp("dam-flagged among the 12 largest, set B", summary["twelve_largest_set_b_dam_flagged"], SPEC["twelve_largest_dam_flagged"])
comp("stored script 67 nearest, set B (le 8 km, le 25 km, median, distinct)",
     {"le_8km": sb["cache67_nearest"]["le_8km"], "le_25km": sb["cache67_nearest"]["le_25km"], "median_km": sb["cache67_nearest"]["median_km"],
      "distinct": sb["cache67_nearest_distinct_stations"]}, SPEC["stored_p1_set_b"], tol=0.005)
comp("P1 after the water-body check, set B (le 8 km, le 25 km, median, distinct)",
     {"le_8km": sb["p1"]["le_8km"], "le_25km": sb["p1"]["le_25km"], "median_km": sb["p1"]["median_km"], "distinct": sb["p1_distinct_stations"]},
     SPEC["stored_p1_set_b"], tol=0.005)
comp("stored script 67 second-nearest median over the 77 (km)", summary["distances_set_c"]["cache67_second"]["median_km"], SPEC["stored_p2_median_77_km"], tol=0.005)
comp("P2 after the water-body check, median over the 77 (km)", summary["distances_set_c"]["p2"]["median_km"], SPEC["stored_p2_median_77_km"], tol=0.005)
comp("upland set B (min, median, max km2)", summary["upland_set_b_km2"], SPEC["upland_set_b"], tol=0.5)
comp("largest GloFAS-unpaired mouth, set B (km2)", summary["largest_unpaired_glofas_set_b_km2"], SPEC["largest_unpaired_glofas_km2"], tol=0.05)

# İzmit and Saros records
def station_rec(q):
    if q is None:
        return None
    k = q["k"]
    return {"station": k, "station_nc_id": int(SNC[k]), "lon": round(float(SX[k]), 3), "lat": round(float(SY[k]), 3), "km": round(q["km"], 3),
            "water_path_km": round(q["path"], 3), "sea_r2": q["sea"], "in_cache67": bool(k in set379)}


def ns_width_km(lat, lon):
    """North-south extent (km) of the contiguous water run through the open-sea pixel nearest to (lat, lon) along its meridian."""
    c = int(np.abs(GLON - lon).argmin()); r = int(np.abs(GLAT - lat).argmin()); col = OPEN[:, c]
    if not col[r]:
        rr = np.where(col[max(r - 40, 0):r + 40])[0]
        if rr.size == 0:
            return None
        r = max(r - 40, 0) + int(rr[np.argmin(np.abs(rr - min(r, 40)))])
    up = r
    while up + 1 < col.size and col[up + 1]:
        up += 1
    dn = r
    while dn - 1 >= 0 and col[dn - 1]:
        dn -= 1
    return {"lat_from": round(float(GLAT[dn]), 3), "lat_to": round(float(GLAT[up]), 3), "width_km": round((up - dn + 1) * RES_DEG * KM_PER_DEG, 1)}


pz = PAIR[IZMIT]
izmit = {"hyriv": IZMIT, "mouth_lon_lat": [round(float(OX[REC[IZMIT]["i"]]), 3), round(float(OY[REC[IZMIT]["i"]]), 3)],
         "sea_r2": SEA_R2[IZMIT], "sea_dao": SEA_DAO[IZMIT],
         "stored_cache67": {"station": pz["c67n"], "km": round(pz["c67n_km"], 3), "sea_r2": C.sea_r2(SY[pz["c67n"]], SX[pz["c67n"]]),
                            "second": pz["c67s"], "second_km": round(pz["c67s_km"], 3)},
         "raw_nearest_full_set": {"station": pz["raw1"], "km": round(pz["raw1_km"], 3), "in_cache67": bool(pz["raw1"] in set379)},
         "P1": station_rec(pz["p1"]), "P2": station_rec(pz["p2"]),
         "candidates_within_60km": [{"station": r_["k"], "km": round(r_["km"], 2), "sea_r2": r_["sea"], "water_path_km": (round(r_["path"], 2) if np.isfinite(r_["path"]) else None),
                                     "qualifies": r_["ok"]} for r_ in pz["rows"] if r_["km"] <= 60],
         "inside_izmit_bay_check": None, "inside_izmit_bay": None, "distant_pairing_flag": bool(REC[IZMIT]["distant"]), "set_a_pre_g1": bool(REC[IZMIT]["set_a"]),
         "extra_cache": rel(extra_path_used) if extra_path_used else None, "tide": tide_note}
if pz["p1"] is not None:
    k = pz["p1"]["k"]
    izmit["inside_izmit_bay_check"] = {
        "rule": "P1 lies east of 29.30 E (west of it the gulf opens to the Sea of Marmara between Tuzla and Yalova; the conclusion holds for any entrance meridian between about 29.25 and 29.45 E), is connected to the bay head by open-sea pixels with a water path close to the straight distance, and the north-south water width along its meridian is that of the gulf, not of the open Marmara",
        "station_lon": round(float(SX[k]), 3), "east_of_29p30E": bool(SX[k] > 29.30),
        "water_path_over_straight": round(pz["p1"]["path"] / pz["p1"]["km"], 3),
        "ns_water_width_at_station": ns_width_km(SY[k], SX[k]), "ns_water_width_at_29p00E_open_marmara_reference": ns_width_km(40.75, 29.00)}
    izmit["inside_izmit_bay"] = bool(SX[k] > 29.30 and izmit["inside_izmit_bay_check"]["water_path_over_straight"] < 1.25
                                      and (izmit["inside_izmit_bay_check"]["ns_water_width_at_station"] or {}).get("width_km", 99) < 15)
ps = PAIR[SAROS]
saros = {"hyriv": SAROS, "sea_r2": SEA_R2[SAROS], "sea_dao": SEA_DAO[SAROS], "stored_cache67": {"station": ps["c67n"], "km": round(ps["c67n_km"], 3)},
         "P1": station_rec(ps["p1"]), "P2": station_rec(ps["p2"]),
         "candidates_within_20km": [{"station": r_["k"], "km": round(r_["km"], 2), "sea_r2": r_["sea"], "water_path_km": (round(r_["path"], 2) if np.isfinite(r_["path"]) else None),
                                     "qualifies": r_["ok"]} for r_ in ps["rows"] if r_["km"] <= 20]}

# membership differences against the rule used for the spec rechecks (exclusions Meriç, Asi, Köyceğiz, İzmit)
spec_excl = {20597827, 20692476, KOYCEGIZ, IZMIT}
spec_A = set(h for h in PAIR if REC[h]["set_b"] and h not in spec_excl)
this_A = set(h for h in PAIR if REC[h]["set_a"])
membership_diff = {"in_this_run_not_in_spec_rule": sorted(this_A - spec_A), "in_spec_rule_not_in_this_run": sorted(spec_A - this_A)}
label_diff_b = [{"hyriv": h, "name": str(BNAME[REC[h]["i"]]), "sea_r2": SEA_R2[h], "sea_dao": SEA_DAO[h]} for h in PAIR if REC[h]["set_b"] and SEA_R2[h] != SEA_DAO[h]]
label_diff_c_outside = [{"hyriv": h, "name": str(BNAME[REC[h]["i"]]), "sea_r2": SEA_R2[h], "sea_dao": SEA_DAO[h]} for h in PAIR if not REC[h]["set_b"] and SEA_R2[h] != SEA_DAO[h]]

# ------------------------------------------------------------------------------------------------ 11. write
out_csv = C.fresh(OUT_CSV)
with open(out_csv, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=header)
    w.writeheader()
    for r_ in rows_out:
        w.writerow(r_)
meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/70_p2_outlets_master.py", "task": "P1a", "trial": bool(A.trial), "g0": C.G0,
    "decisions_applied": {
        "D1": "set A primary (59 before the G1 lagoon decision), set B = 63 Turkish sea mouths, set C = 77 sea-like outlets; İzmit re-paired from the raw zips and flagged distant; no re-export below 500 km2",
        "D2": "r2 coordinate rule with the water-body check (station and mouth share the r2 label and a water path on the EMODnet land mask); DAO nearest-point labels as sensitivity",
        "D5": "dam-regulated mouths kept; companion reconstruction dam flag plus upstream reservoir capacity and DOR from DIS_AV_CMS",
        "D21": "lagoon candidates by the EMODnet enclosed-water rule are task P1c (column left empty); per-mouth author decision at G1 (column left empty); before G1 only Köyceğiz carries the lagoon flag"},
    "parameters": {"window_km": A.window_km, "cand_km": A.cand_km, "wb_factor": A.wb_factor, "wb_add_km": A.wb_add_km, "path_limit_km": A.path_limit_km,
                   "pair_radius_km": C.PAIR_RADIUS_KM, "sea_like_max_km": C.SEA_LIKE_MAX_KM, "artefact_dates_excluded_for_p3_ranking": list(C.SPIKE_DATES)},
    "outputs": {"csv": out_csv, "meta": None, "extra_cache": extra_path_used, "log": LOGFILE},
    "columns": {c: d for c, d in COLS},
    "checks": checks, "summary": summary, "spec_comparison": cmp,
    "membership_differences_from_spec_recheck_rule": membership_diff,
    "sea_label_differences_r2_vs_dao_set_b": label_diff_b, "sea_label_differences_r2_vs_dao_outside_turkiye": label_diff_c_outside,
    "izmit": izmit, "saros": saros, "tide_status_extra_stations": tide_note,
    "notes": ["Numbers in the csv are plain (no thousands separators) for machine reading.",
              "Station numbers are 0-based indices into the netCDF stations dimension, the convention of the script 67 cache and the spec (station 6711, 6443, 6433).",
              "The spike screen of spec 3.1 is not applied to any stored series; the two artefact dates are excluded only when ranking stations for P3.",
              "Unsnapped dams of dams_bbox.csv (small streams) are not in the upstream capacity; DOR uses capacity_km3 (Wikipedia value preferred by companion reconstruction script 04).",
              "Lagoon candidate and G1 decision columns are placeholders for task P1c and gate G1.",
              "Water-body rule: water path <= 2 x straight distance + 10 km. A trial with + 2 km rejected Büyük Menderes station 2196 (4.26 km straight, 15.0 km water path), which lies on the same open Aegean shore south of the mouth; the mouth's open-sea snap sits north of a delta spit. That trial failed only 3 station-mouth pairs within 25 km, all at Büyük Menderes (detours 10.7, 25.2 and 28.4 km), whereas the separations the check targets have detours of 158 to 190 km (Saros, Marmara side of Gallipoli) and 115 to 169 km (Black Sea-side stations near İzmit)."],
    "runtime_min": None,
}
out_meta = C.fresh(OUT_META)
meta["outputs"]["meta"] = out_meta
meta["runtime_min"] = round((time.time() - t_start) / 60, 2)
with open(out_meta, "w", encoding="utf-8") as f:
    json.dump(meta, f, ensure_ascii=False, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
for c_ in cmp:
    log("spec check %-72s %s  spec %s  this run %s" % (c_["item"], "agrees" if c_["agrees"] else "DIFFERS", json.dumps(c_["spec"], ensure_ascii=False), json.dumps(c_["this_run"], ensure_ascii=False, default=str)))
log("set A before G1: %s; set B: %s; set C: %s" % (json.dumps(summary["set_a_pre_g1"]), json.dumps(summary["set_b"]), json.dumps(summary["set_c"])))
log("P1 distances set B: %s; distinct stations %d" % (json.dumps(sb["p1"]), sb["p1_distinct_stations"]))
log("İzmit: %s" % json.dumps({k: izmit[k] for k in ("stored_cache67", "raw_nearest_full_set", "P1", "P2", "inside_izmit_bay", "distant_pairing_flag")}, ensure_ascii=False))
log("membership differences from the spec recheck rule: %s; r2 against DAO label differences in set B: %s" % (json.dumps(membership_diff), json.dumps(label_diff_b, ensure_ascii=False)))
log("=== done: %s (%d rows), %s, extra cache %s, %.1f min" % (out_csv, len(rows_out), out_meta, extra_path_used, meta["runtime_min"]))
