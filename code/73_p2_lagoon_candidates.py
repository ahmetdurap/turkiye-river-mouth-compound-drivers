"""73_p2_lagoon_candidates.py  Lake and lagoon mouth candidates by the D21 rule, and master table v2 (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  Applies the lagoon flag rule of design spec r3 section 3.5 (decision D21, task P1c) to all 77 sea-like outlets, writes the candidate
  table for the author's per-mouth decision at gate G1, and writes a new master table version with lagoon_candidate_p1c filled.
  Rule as implemented (reproducible from files on disk):
    1 Mask. MERRA2_LND cache_coastmask.npz, the land mask of script 70 and of the house figures (EMODnet DTM 230 m, land where elevation
      >= 0, over GEBCO, on the GEBCO 15 arcsec grid). Water = not land.
    2 Inlet width at mask resolution. A pixel is 463 m north-south and about 340 to 380 m east-west at the mouths (35.5 to 42.5 N), so a
      passage narrower than 500 m is one pixel wide. Water reached from the open sea by 2 x 2 blocks of water moving in the four grid
      directions is open sea; a passage one pixel wide stops the blocks. Seeds are the four sea test points of script 70 (Black Sea, Sea
      of Marmara, Aegean, Mediterranean).
    3 Enclosed water body. A connected set of 2 x 2 water blocks that the open sea does not reach (so a body holds at least one block,
      about 0.46 by 0.37 km per pixel), minus pixels shared with the open sea. Lagoon: connected to the open sea through narrower water
      (8-connected water pixels, the script 70 convention). Lake: no water connection at mask resolution. Water pixels in no block
      (channels, fringes, inlets one pixel wide) are narrow water, not bodies.
    4 Main stem. From the HydroRIVERS outlet reach upstream, at each confluence the upstream reach with the largest UPLAND_SKM, along the
      HydroRIVERS polylines densified to 50 m steps, cut at 10 km from the mouth (downstream end of the outlet reach). Each densified point
      takes the class of the mask pixel it falls in; lengths use trapezoid weights.
    5 Candidate (lagoon_candidate_p1c = 1): at least one point of the last 10 km of the main stem lies on an enclosed body (lagoon or lake).
      HydroLAKES is not on disk and GDW polygons do not cover coastal lagoons, so neither is used (spec 3.5).
  Candidate table: per mouth, the bodies crossed (row_type crossed) and the bodies with a pixel within 5 km of the stem section that are not
  crossed (row_type beside), with geometry; a mouth with neither gets one row (row_type none_within_5km). Every row repeats the mouth
  summary: stem length by pixel class, class of the mouth pixel and of its nearest water pixel, the nearest body within 25 km, and a
  sensitivity at the source resolution: the same rule on the native EMODnet DTM 230 m grid (land where elevation >= 0) in a 30 km window
  around the mouth, where 3 x 3 blocks stop passages of one or two pixels (463 m north-south, 340 to 380 m east-west) and pass three
  pixels (695 m north-south, 510 to 570 m east-west), seeded by native water pixels at least 3 km inside the open sea of step 2.
  The sensitivity does not enter the master table. The author decides per mouth at G1 with a recorded reason (a mouth leaves set A only
  when its main stem passes through the water body); this script changes no set membership and leaves lagoon_decision_g1 empty.

Inputs (paths from p2_config.py; all read only)
  <M2L_ROOT>/cache_coastmask.npz, coastmask.py (check_straits)     project land mask
  <EXTERNAL_ROOT>/bathymetry/emodnet/data/emodnet_dtm_230m.tif                   native EMODnet DTM (sensitivity)
  HydroSHEDS/HydroRIVERS_v10_eu_shp/HydroRIVERS_v10_eu.shp (.shx, .dbf)   main-stem polylines (record index = HYRIV_ID - 20,000,001)
  HydroSHEDS/cache/reach_table.npz                                         network topology, UPLAND_SKM, downstream ends
  tables/p2_outlets_master_v1.csv and _meta.json                          outlets, sets, column dictionary

Outputs
  tables/p2_lagoon_candidates_v1.csv, tables/p2_lagoon_candidates_v1_meta.json
  tables/p2_outlets_master_v2.csv        master table v1 with lagoon_candidate_p1c filled (1 or 0); every other cell identical to v1
  tables/p2_outlets_master_v2_meta.json  change record, identity check, updated column dictionary
  logs/73_p2_lagoon_candidates.log       timestamped log (appended)

Usage
  python code/73_p2_lagoon_candidates.py            final run into tables/ (never overwrites: p2_config.fresh gives a free _rN name)
  python code/73_p2_lagoon_candidates.py --trial    every output into the scratch folder t73_trial
  options: --stem-km 10 --beside-km 5 --nearest-km 25 --window-km 30 --seed-inside-km 3 --step-km 0.05

Decisions
  G0 (11 September 2026): D1 to D21 of spec r3 accepted; D21 (this rule, candidate list at G1, per-mouth author decision), D9 (P1 only).

Created 11 September 2026 (task P1c).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import io
import os
import sys
import csv
import json
import time
import hashlib
import argparse

import numpy as np
from scipy import ndimage
import shapefile
import rasterio
from rasterio.windows import Window

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here if os.path.basename(_here) == "code" else _P2 + "/code")
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t73_trial")
ap.add_argument("--stem-km", type=float, default=10.0, help="main-stem length tested upstream of the mouth (km, spec 3.5)")
ap.add_argument("--beside-km", type=float, default=5.0, help="bodies with a pixel this close to the stem section are listed as beside (km)")
ap.add_argument("--nearest-km", type=float, default=25.0, help="radius of the nearest-body search around the mouth (km)")
ap.add_argument("--window-km", type=float, default=30.0, help="half-size of the local window around a mouth (km)")
ap.add_argument("--seed-inside-km", type=float, default=3.0, help="230 m sensitivity: seed pixels lie this far inside the project open sea (km)")
ap.add_argument("--step-km", type=float, default=0.05, help="densification step of the stem polylines (km)")
A = ap.parse_args()
assert A.stem_km + A.beside_km < A.window_km and A.nearest_km < A.window_km

if A.trial:
    OUTDIR = C.SCRATCH + "/t73_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_CSV = OUTDIR + "/p2_lagoon_candidates_v1.csv"
    OUT_V2 = OUTDIR + "/p2_outlets_master_v2.csv"
    LOGFILE = OUTDIR + "/73_p2_lagoon_candidates.log"
else:
    OUT_CSV = C.OUTPUTS["LAGOON_CANDIDATES"]
    OUT_V2 = C.TABLES + "/p2_outlets_master_v2.csv"
    LOGFILE = C.LOGS + "/73_p2_lagoon_candidates.log"
OUT_CSV = C.fresh(OUT_CSV)
OUT_V2 = C.fresh(OUT_V2)
OUT_META = os.path.splitext(OUT_CSV)[0] + "_meta.json"
OUT_V2_META = os.path.splitext(OUT_V2)[0] + "_meta.json"
assert not os.path.exists(OUT_META) and not os.path.exists(OUT_V2_META)
log = C.logger(LOGFILE)
MASTER_V1 = C.OUTPUTS["OUTLETS_MASTER"]
MASTER_V1_META = C.OUTPUTS["OUTLETS_MASTER_META"]

RES = 1.0 / 240.0                                        # GEBCO 15 arcsec
KPD = C.EARTH_DIAMETER_KM / 2.0 * np.pi / 180.0          # 111.195 km per degree
HYRIV_BASE = 20000001                                    # HydroRIVERS Europe tile: record index = HYRIV_ID - 20,000,001
SEEDS = {"Black Sea 43.0 N 34.0 E": (43.0, 34.0), "Marmara 40.8 N 28.0 E": (40.8, 28.0), "Aegean 39.0 N 25.5 E": (39.0, 25.5),
         "Mediterranean 34.5 N 30.0 E": (34.5, 30.0)}
SPEC_NAMED = {20680532: "Koycegiz", 20688755: "Goksu", 20681925: "Seyhan", 20684612: "Ceyhan", 20644244: "Gediz",
              20666197: "Buyuk Menderes", 20576932: "Kizilirmak", 20583911: "Yesilirmak"}
CLASS = ("land", "open_sea", "lagoon_body", "lake_body", "narrow_water_sea_connected", "narrow_water_isolated")
CROSS = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool)
EIGHT = np.ones((3, 3), bool)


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


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def blocks(water, b):
    """Top-left positions of b x b all-water blocks."""
    ny, nx = water.shape
    out = np.ones((ny - b + 1, nx - b + 1), bool)
    for dj in range(b):
        for di in range(b):
            out &= water[dj:ny - b + 1 + dj, di:nx - b + 1 + di]
    return out


def cover(blk, shape, b, values=None):
    """Pixels covered by the blocks marked in blk; with values, the largest block value per pixel."""
    out = np.zeros(shape, bool if values is None else np.int32)
    h, w = blk.shape
    for dj in range(b):
        for di in range(b):
            v = out[dj:dj + h, di:di + w]
            if values is None:
                v |= blk
            else:
                np.maximum(v, np.where(blk, values, 0).astype(np.int32), out=v)
    return out


def classify(water, b, seed_pix):
    """Open sea reached by b x b blocks from the seed pixels, and enclosed bodies (int32 labels, 0 elsewhere)."""
    blk = blocks(water, b)
    labb, nb = ndimage.label(blk, structure=CROSS)
    seeded = np.zeros(blk.shape, bool)
    h, w = blk.shape
    for dj in range(b):
        for di in range(b):
            seeded |= seed_pix[dj:dj + h, di:di + w]
    openlabs = np.unique(labb[blk & seeded])
    openlabs = openlabs[openlabs > 0]
    ob = np.isin(labb, openlabs)
    reach = cover(ob, water.shape, b)
    body = cover(blk & ~ob, water.shape, b, values=labb)
    body[reach] = 0
    return reach, body, int(nb), openlabs


t_start = time.time()
log("=== start 73_p2_lagoon_candidates (stem %.1f km, beside %.1f km, nearest %.1f km, window %.1f km, 230 m seeds %.1f km inside, step %.3f km)%s" % (
    A.stem_km, A.beside_km, A.nearest_km, A.window_km, A.seed_inside_km, A.step_km, " TRIAL: outputs in %s" % OUTDIR if A.trial else ""))
C.require("M2L_COASTMASK_CACHE", "M2L_COASTMASK_PY", "COASTMASK_EMODNET_TIF", "P1_HYRIV_SHP", "P1_HYRIV_SHX", "P1_HYRIV_DBF", "P1_REACH_TABLE")
assert os.path.isfile(MASTER_V1) and os.path.isfile(MASTER_V1_META)
v1_sha_before = sha256(MASTER_V1)
checks, notes = {}, []

# ------------------------------------------------------------------------------------------------ 1. project mask, open sea, bodies
sys.path.insert(0, C.M2L)
from coastmask import check_straits  # noqa: E402  (pure function; load_mask is not called, so the MERRA2_LND cache is never rewritten)
cm = np.load(C.M2L_COASTMASK_CACHE, allow_pickle=True)
key = "{west}_{east}_{south}_{north}".format(**C.COASTMASK_BBOX)
assert str(cm["key"]) == key, (str(cm["key"]), key)
GLAT, GLON, LAND = cm["glat"].astype(float), cm["glon"].astype(float), cm["land"].astype(bool)
assert np.allclose(np.diff(GLAT), RES) and np.allclose(np.diff(GLON), RES)
check_straits(LAND, GLAT, GLON)
NY, NX = LAND.shape
WAT = ~LAND
lab8, n8 = ndimage.label(WAT, structure=EIGHT)
sz = np.bincount(lab8.ravel())
sz[0] = 0
CONN8 = lab8 == int(np.argmax(sz))
del lab8
seed15 = np.zeros(LAND.shape, bool)
for nm, (la, lo) in SEEDS.items():
    j, i = int(np.abs(GLAT - la).argmin()), int(np.abs(GLON - lo).argmin())
    assert WAT[j, i] and CONN8[j, i], nm
    seed15[j, i] = True
REACH, BODY, NB15, OPENLABS15 = classify(WAT, 2, seed15)
assert REACH[seed15].all()
ids = np.unique(BODY)
ids = ids[ids > 0]
objs = ndimage.find_objects(BODY)
row_area = (RES * KPD) ** 2 * np.cos(np.radians(GLAT))               # km2 per pixel by row
BT = np.zeros(int(BODY.max()) + 1, np.int8)
BG = {}
mixed = []
for b in ids:
    sl = objs[b - 1]
    m = BODY[sl] == b
    rr, cc = np.nonzero(m)
    rr = rr + sl[0].start
    cc = cc + sl[1].start
    conn = CONN8[rr, cc]
    if conn.any() and not conn.all():
        mixed.append(int(b))
    t = 2 if conn.all() else 3
    BT[b] = t
    BG[int(b)] = dict(type=CLASS[t], npx=int(rr.size), area=float(row_area[rr].sum()), lon=float(GLON[cc].mean()), lat=float(GLAT[rr].mean()),
                      lon_min=float(GLON[cc].min()), lon_max=float(GLON[cc].max()), lat_min=float(GLAT[rr].min()), lat_max=float(GLAT[rr].max()))
checks["body_type_consistent"] = {"mixed_bodies": mixed}
assert not mixed, mixed
CLS = np.zeros(LAND.shape, np.int8)
CLS[WAT & CONN8] = 4
CLS[WAT & ~CONN8] = 5
CLS[REACH] = 1
nzb = BODY > 0
CLS[nzb] = BT[BODY[nzb]]
del nzb
n_lag = sum(1 for g in BG.values() if g["type"] == "lagoon_body")
n_lake = len(BG) - n_lag
checks["project_mask"] = {"key": key, "shape": [NY, NX], "water_components_8_connected": int(n8), "block_components_2x2": NB15,
                          "open_sea_block_components": [int(x) for x in OPENLABS15], "open_sea_pixels": int(REACH.sum()),
                          "enclosed_bodies": len(BG), "lagoon_bodies": n_lag, "lake_bodies": n_lake, "straits_open": True,
                          "seed_points_in_open_sea": True}
lat_mouths = (35.5, 42.5)
checks["pixel_size_m"] = {"project_15_arcsec": {"north_south": round(RES * KPD * 1000, 1), "east_west_at_35.5N": round(RES * KPD * 1000 * np.cos(np.radians(35.5)), 1),
                                                "east_west_at_42.5N": round(RES * KPD * 1000 * np.cos(np.radians(42.5)), 1)}}
log("project mask %dx%d: %s water components, %s 2x2 block components, open sea %s pixels in %d block components; enclosed bodies %d "
    "(lagoon %d, lake %d)" % (NY, NX, format(int(n8), ","), format(NB15, ","), format(int(REACH.sum()), ","), len(OPENLABS15), len(BG), n_lag, n_lake))

# ------------------------------------------------------------------------------------------------ 2. main stems
rt = np.load(C.P1_REACH_TABLE, allow_pickle=True)
RHY = rt["hyriv"].astype(np.int64)
RND = rt["next_down"].astype(np.int64)
RUP = rt["upland"].astype(float)
RXD, RYD = rt["x_dn"].astype(float), rt["y_dn"].astype(float)
RPOS = {int(h): k for k, h in enumerate(RHY)}
KIDS = {}
for k, d in enumerate(RND):
    if d != 0:
        KIDS.setdefault(int(d), []).append(k)
SF = shapefile.Reader(C.P1_HYRIV_SHP)
stem_checks = {"record_id_mismatch": [], "mouth_vertex_mismatch": [], "junction_mismatch": [], "short_stems": []}


def geom(h):
    r = h - HYRIV_BASE
    rec = SF.record(r)
    if int(rec[0]) != h:
        stem_checks["record_id_mismatch"].append(h)
        raise AssertionError("HydroRIVERS record %d holds %s, not %d" % (r, rec[0], h))
    return np.asarray(SF.shape(r).points, float)


def stem(h, L):
    """Main-stem polyline from the mouth upstream (lon, lat), traced length (km) and reaches."""
    pts, tot, cur, reaches = [], 0.0, h, []
    while True:
        g = geom(cur)[::-1]                                      # HydroRIVERS lines run downstream; reverse to go upstream
        k = RPOS[cur]
        if not (abs(g[0, 0] - RXD[k]) < 1e-6 and abs(g[0, 1] - RYD[k]) < 1e-6):
            stem_checks["mouth_vertex_mismatch"].append(cur)
        reaches.append(cur)
        if pts:
            if not np.allclose(g[0], pts[-1], atol=1e-6):
                stem_checks["junction_mismatch"].append(cur)
            g = g[1:]
        for p in g:
            if pts:
                d = float(hav(pts[-1][0], pts[-1][1], p[0], p[1]))
                if tot + d >= L:
                    f = (L - tot) / d
                    q = np.asarray(pts[-1]) + f * (p - np.asarray(pts[-1]))
                    pts.append((float(q[0]), float(q[1])))
                    return np.asarray(pts), L, reaches
                tot += d
            pts.append((float(p[0]), float(p[1])))
        ch = KIDS.get(cur)
        if not ch:
            return np.asarray(pts), tot, reaches
        cur = int(RHY[max(ch, key=lambda c: RUP[c])])


def densify(P, step):
    out = [P[0]]
    for a, b in zip(P[:-1], P[1:]):
        n = max(1, int(np.ceil(float(hav(a[0], a[1], b[0], b[1])) / step)))
        for t in np.arange(1, n + 1) / n:
            out.append(a + t * (b - a))
    return np.asarray(out)


# ------------------------------------------------------------------------------------------------ 3. per mouth
with open(MASTER_V1, encoding="utf-8") as f:
    M = list(csv.DictReader(f))
assert len(M) == 77
for h, nm in SPEC_NAMED.items():
    r = next(x for x in M if int(x["hyriv"]) == h)
    assert r["river_basin_name"] == nm, (h, r["river_basin_name"], nm)
TIF = rasterio.open(C.COASTMASK_EMODNET_TIF)
TT = TIF.transform
TRES = float(TT.a)
assert abs(TT.e + TRES) < 1e-12 and abs(TT.b) < 1e-12 and abs(TT.d) < 1e-12
TLEFT, TTOP = float(TT.c), float(TT.f)
checks["pixel_size_m"]["native_emodnet_230m"] = {"north_south": round(TRES * KPD * 1000, 1),
                                                 "east_west_at_35.5N": round(TRES * KPD * 1000 * np.cos(np.radians(35.5)), 1),
                                                 "east_west_at_42.5N": round(TRES * KPD * 1000 * np.cos(np.radians(42.5)), 1)}


def win15(lat0, lon0, half):
    dlat = half / KPD
    dlon = half / (KPD * np.cos(np.radians(lat0)))
    return (max(0, int(np.searchsorted(GLAT, lat0 - dlat))), min(NY, int(np.searchsorted(GLAT, lat0 + dlat)) + 1),
            max(0, int(np.searchsorted(GLON, lon0 - dlon))), min(NX, int(np.searchsorted(GLON, lon0 + dlon)) + 1))


def pix15(lat, lon):
    return (np.clip(np.floor((np.asarray(lat) - GLAT[0]) / RES + 0.5).astype(int), 0, NY - 1),
            np.clip(np.floor((np.asarray(lon) - GLON[0]) / RES + 0.5).astype(int), 0, NX - 1))


def native(lat0, lon0, S, w):
    """230 m sensitivity for one mouth: returns a dict of mouth-level results."""
    half = A.window_km
    dlat = half / KPD
    dlon = half / (KPD * np.cos(np.radians(lat0)))
    c0 = int(np.floor((lon0 - dlon - TLEFT) / TRES)); c1 = int(np.ceil((lon0 + dlon - TLEFT) / TRES))
    r0 = int(np.floor((TTOP - (lat0 + dlat)) / TRES)); r1 = int(np.ceil((TTOP - (lat0 - dlat)) / TRES))
    clipped = c0 < 0 or r0 < 0 or c1 > TIF.width or r1 > TIF.height
    c0, r0, c1, r1 = max(c0, 0), max(r0, 0), min(c1, TIF.width), min(r1, TIF.height)
    a = TIF.read(1, window=Window(c0, r0, c1 - c0, r1 - r0))
    lons = TLEFT + (np.arange(c0, c1) + 0.5) * TRES
    lats = TTOP - (np.arange(r0, r1) + 0.5) * TRES
    n_nan = int(np.isnan(a).sum())
    water = a < 0                                                    # coastmask.py: land = elevation >= 0 (NaN counts as land here)
    # seeds: native water pixels at least seed_inside_km inside the project open sea
    j0, j1, i0, i1 = win15(lat0, lon0, half + 2.0)
    dsea = ndimage.distance_transform_edt(REACH[j0:j1, i0:i1], sampling=(RES * KPD, RES * KPD * np.cos(np.radians(lat0))))
    J, _ = pix15(lats, np.full(lats.shape, lon0))
    _, I = pix15(np.full(lons.shape, lat0), lons)
    J = np.clip(J - j0, 0, j1 - j0 - 1)
    I = np.clip(I - i0, 0, i1 - i0 - 1)
    seed = water & (dsea[np.ix_(J, I)] >= A.seed_inside_km)
    reach, body, nb, openlabs = classify(water, 3, seed)
    lab8w, _ = ndimage.label(water, structure=EIGHT)
    sc = np.unique(lab8w[seed])
    conn = np.isin(lab8w, sc[sc > 0])
    ny, nx = water.shape
    rr = np.floor((TTOP - S[:, 1]) / TRES).astype(int) - r0
    cc = np.floor((S[:, 0] - TLEFT) / TRES).astype(int) - c0
    ins = (rr >= 0) & (rr < ny) & (cc >= 0) & (cc < nx)
    bl = np.zeros(S.shape[0], np.int32)
    bl[ins] = body[rr[ins], cc[ins]]
    wat_s = np.zeros(S.shape[0], bool); wat_s[ins] = water[rr[ins], cc[ins]]
    rea_s = np.zeros(S.shape[0], bool); rea_s[ins] = reach[rr[ins], cc[ins]]
    km_body = float(w[bl > 0].sum())
    km_open = float(w[rea_s].sum())
    km_land = float(w[~wat_s].sum())
    km_narrow = float(w[wat_s & ~rea_s & (bl == 0)].sum())
    dy, dx = TRES * KPD, TRES * KPD * np.cos(np.radians(lat0))
    sm = np.ones(water.shape, bool)
    sm[rr[ins], cc[ins]] = False
    dstem = ndimage.distance_transform_edt(sm, sampling=(dy, dx))
    bid = np.unique(body[body > 0])
    res = dict(window_clipped=int(clipped), nan_pixels=n_nan, seed_pixels=int(seed.sum()), stem_km_land=km_land, stem_km_open_sea=km_open,
               stem_km_bodies=km_body, stem_km_narrow=km_narrow, crossed_n=0, crossed_types="", crossed_max_area=None, candidate=0,
               nearest_stem_km=None, nearest_type="", nearest_area=None, beside_n=0, nearest_touches_edge=None, crossed_touch_edge=None,
               stem_outside_window_km=float(w[~ins].sum()))
    if bid.size:
        area = ndimage.sum_labels((dy * dx) * np.cos(np.radians(lats))[:, None] / np.cos(np.radians(lat0)) * np.ones((1, nx)), body, bid)
        dmin = ndimage.minimum(dstem, body, bid)
        edge = np.isin(bid, np.unique(np.concatenate([body[0], body[-1], body[:, 0], body[:, -1]])))
        crossed = np.unique(bl[bl > 0])
        typ = {int(b): ("lagoon_body" if conn[body == b].all() else "lake_body") for b in set(crossed.tolist()) | {int(bid[int(np.argmin(dmin))])}}
        if crossed.size:
            ci = np.isin(bid, crossed)
            res.update(candidate=1, crossed_n=int(crossed.size), crossed_types=";".join(sorted({typ[int(b)] for b in crossed})),
                       crossed_max_area=float(area[ci].max()), crossed_touch_edge=int(edge[ci].any()))
        k = int(np.argmin(dmin))
        res.update(nearest_stem_km=float(dmin[k]), nearest_type=typ[int(bid[k])], nearest_area=float(area[k]), nearest_touches_edge=int(edge[k]),
                   beside_n=int(((dmin <= A.beside_km) & ~np.isin(bid, crossed)).sum()))
    return res


out_rows, summary = [], {}
cand = {}
t0 = time.time()
for r in M:
    h = int(r["hyriv"])
    lo, la = float(r["lon_mouth"]), float(r["lat_mouth"])
    k = RPOS[h]
    assert abs(RXD[k] - lo) < 1e-5 and abs(RYD[k] - la) < 1e-5, h
    P, traced, reaches = stem(h, A.stem_km)
    if traced < A.stem_km - 1e-9:
        stem_checks["short_stems"].append({"hyriv": h, "traced_km": round(traced, 3)})
    S = densify(P, A.step_km)
    d = hav(S[:-1, 0], S[:-1, 1], S[1:, 0], S[1:, 1])
    w = np.zeros(S.shape[0])
    w[:-1] += d / 2
    w[1:] += d / 2
    cum = np.r_[0.0, np.cumsum(d)]
    jj, ii = pix15(S[:, 1], S[:, 0])
    cls = CLS[jj, ii]
    bl = BODY[jj, ii]
    km_cls = np.bincount(cls, weights=w, minlength=len(CLASS))
    crossed = [int(b) for b in np.unique(bl[bl > 0])]
    is_cand = bool(crossed)
    cand[h] = int(is_cand)
    # local window: distances of bodies to the stem section and to the mouth
    j0, j1, i0, i1 = win15(la, lo, A.window_km)
    samp = (RES * KPD, RES * KPD * np.cos(np.radians(la)))
    ins = (jj >= j0) & (jj < j1) & (ii >= i0) & (ii < i1)
    assert ins.all(), h
    sm = np.ones((j1 - j0, i1 - i0), bool)
    sm[jj - j0, ii - i0] = False
    dist_stem = ndimage.distance_transform_edt(sm, sampling=samp)
    jm, im = pix15(la, lo)
    mm = np.ones_like(sm)
    mm[int(jm) - j0, int(im) - i0] = False
    dist_mouth = ndimage.distance_transform_edt(mm, sampling=samp)
    dwat, (wr, wc) = ndimage.distance_transform_edt(LAND[j0:j1, i0:i1], sampling=samp, return_indices=True)
    nw_r, nw_c = int(wr[int(jm) - j0, int(im) - i0]) + j0, int(wc[int(jm) - j0, int(im) - i0]) + i0
    bsub = BODY[j0:j1, i0:i1]
    bid = np.unique(bsub[bsub > 0])
    dstem = dict(zip(bid.tolist(), ndimage.minimum(dist_stem, bsub, bid))) if bid.size else {}
    dmouth = dict(zip(bid.tolist(), ndimage.minimum(dist_mouth, bsub, bid))) if bid.size else {}
    beside = sorted([b for b in bid.tolist() if dstem[b] <= A.beside_km and b not in crossed], key=lambda b: dstem[b])
    near = [b for b in bid.tolist() if dmouth[b] <= A.nearest_km]
    nb_ = min(near, key=lambda b: dmouth[b]) if near else None
    nat = native(la, lo, S, w)
    base = {
        "hyriv": h, "river_basin_name": r["river_basin_name"], "lon_mouth": r["lon_mouth"], "lat_mouth": r["lat_mouth"], "upland_km2": r["upland_km2"],
        "in_turkiye": r["in_turkiye"], "set_a_pre_g1": r["set_a_pre_g1"], "set_b": r["set_b"], "sea_r2": r["sea_r2"],
        "lagoon_flag_pre_g1": r["lagoon_flag_pre_g1"], "spec_named_delta": int(h in SPEC_NAMED), "lagoon_candidate_p1c": int(is_cand),
        "stem_traced_km": fmt(traced, 3), "stem_complete": int(traced >= A.stem_km - 1e-9), "stem_n_reaches": len(reaches),
        "stem_reaches": ";".join(str(x) for x in reaches), "stem_upstream_end_lon": fmt(P[-1, 0], 5), "stem_upstream_end_lat": fmt(P[-1, 1], 5),
        "stem_km_land": fmt(km_cls[0], 3), "stem_km_open_sea": fmt(km_cls[1], 3), "stem_km_lagoon_body": fmt(km_cls[2], 3),
        "stem_km_lake_body": fmt(km_cls[3], 3), "stem_km_narrow_water_sea_connected": fmt(km_cls[4], 3),
        "stem_km_narrow_water_isolated": fmt(km_cls[5], 3),
        "mouth_pixel_class": CLASS[int(CLS[jm, im])], "mouth_nearest_water_class": CLASS[int(CLS[nw_r, nw_c])],
        "mouth_nearest_water_km": fmt(dwat[int(jm) - j0, int(im) - i0], 3),
        "nearest_body_id": nb_ if nb_ is not None else "", "nearest_body_type": BG[nb_]["type"] if nb_ is not None else "",
        "nearest_body_area_km2": fmt(BG[nb_]["area"], 3) if nb_ is not None else "",
        "nearest_body_mouth_km": fmt(dmouth[nb_], 3) if nb_ is not None else "", "nearest_body_stem_km": fmt(dstem[nb_], 3) if nb_ is not None else "",
        "e230_candidate": nat["candidate"], "e230_crossed_n": nat["crossed_n"], "e230_crossed_types": nat["crossed_types"],
        "e230_crossed_max_area_km2": fmt(nat["crossed_max_area"], 3), "e230_crossed_touch_window_edge": fmt(nat["crossed_touch_edge"], 0),
        "e230_stem_km_land": fmt(nat["stem_km_land"], 3), "e230_stem_km_open_sea": fmt(nat["stem_km_open_sea"], 3),
        "e230_stem_km_bodies": fmt(nat["stem_km_bodies"], 3), "e230_stem_km_narrow_water": fmt(nat["stem_km_narrow"], 3),
        "e230_nearest_body_stem_km": fmt(nat["nearest_stem_km"], 3), "e230_nearest_body_type": nat["nearest_type"],
        "e230_nearest_body_area_km2": fmt(nat["nearest_area"], 3), "e230_nearest_body_touches_window_edge": fmt(nat["nearest_touches_edge"], 0),
        "e230_bodies_beside_n": nat["beside_n"], "e230_window_clipped": nat["window_clipped"], "e230_nan_pixels": nat["nan_pixels"],
    }
    assert nat["stem_outside_window_km"] == 0.0, h

    def body_cols(b, kind):
        g = BG[b]
        inside = bl == b
        return {"row_type": kind, "body_id": b, "body_type": g["type"], "body_area_km2": fmt(g["area"], 3), "body_pixels": g["npx"],
                "body_centroid_lon": fmt(g["lon"], 5), "body_centroid_lat": fmt(g["lat"], 5), "body_lon_min": fmt(g["lon_min"], 5),
                "body_lon_max": fmt(g["lon_max"], 5), "body_lat_min": fmt(g["lat_min"], 5), "body_lat_max": fmt(g["lat_max"], 5),
                "body_mouth_km": fmt(dmouth[b], 3), "body_stem_km": fmt(dstem[b], 3),
                "stem_km_inside_body": fmt(w[inside].sum(), 3) if inside.any() else fmt(0.0, 3),
                "stem_pixels_inside_body": len(set(zip(jj[inside].tolist(), ii[inside].tolist()))),
                "stem_first_entry_km": fmt(cum[inside].min(), 3) if inside.any() else ""}
    rows_m = [dict(base, **body_cols(b, "crossed")) for b in sorted(crossed, key=lambda b: cum[bl == b].min())]
    rows_m += [dict(base, **body_cols(b, "beside")) for b in beside]
    if not rows_m:
        rows_m = [dict(base, row_type="none_within_%gkm" % A.beside_km)]
    out_rows += rows_m
    summary[h] = dict(name=r["river_basin_name"], set_a=r["set_a_pre_g1"], set_b=r["set_b"], candidate=int(is_cand),
                      crossed=[{"id": b, "type": BG[b]["type"], "area_km2": round(BG[b]["area"], 3), "stem_km_inside": round(float(w[bl == b].sum()), 3),
                                "first_entry_km": round(float(cum[bl == b].min()), 3)} for b in crossed],
                      beside=[{"id": b, "type": BG[b]["type"], "area_km2": round(BG[b]["area"], 3), "stem_km": round(float(dstem[b]), 3)} for b in beside],
                      nearest=None if nb_ is None else {"id": nb_, "type": BG[nb_]["type"], "area_km2": round(BG[nb_]["area"], 3),
                                                        "mouth_km": round(float(dmouth[nb_]), 3), "stem_km": round(float(dstem[nb_]), 3)},
                      mouth_pixel=base["mouth_pixel_class"], mouth_nearest_water=base["mouth_nearest_water_class"],
                      e230={k2: (round(v, 3) if isinstance(v, float) else v) for k2, v in nat.items()})
    if is_cand or h in SPEC_NAMED or beside or nat["candidate"]:
        log("%-9d %-15s set A %s set B %s  candidate %d  crossed %s  beside %s  nearest %s  | 230 m candidate %d (crossed %d, %s)" % (
            h, r["river_basin_name"] or "-", r["set_a_pre_g1"], r["set_b"], int(is_cand),
            [(b, BG[b]["type"][:6], round(BG[b]["area"], 2), round(float(w[bl == b].sum()), 2)) for b in crossed],
            [(b, BG[b]["type"][:6], round(BG[b]["area"], 2), round(float(dstem[b]), 2)) for b in beside],
            None if nb_ is None else (nb_, round(BG[nb_]["area"], 2), round(float(dmouth[nb_]), 2)), nat["candidate"], nat["crossed_n"], nat["crossed_types"]))
TIF.close()
log("stems and windows for %d mouths done in %.1f s" % (len(M), time.time() - t0))
checks["main_stems"] = stem_checks
assert not stem_checks["record_id_mismatch"] and not stem_checks["mouth_vertex_mismatch"] and not stem_checks["junction_mismatch"]

# ------------------------------------------------------------------------------------------------ 4. candidate table
COLS = [
    ("hyriv", "HydroRIVERS HYRIV_ID of the outlet reach"), ("river_basin_name", "basin name stored by companion reconstruction"),
    ("lon_mouth", "mouth longitude (master table v1)"), ("lat_mouth", "mouth latitude"), ("upland_km2", "UPLAND_SKM (km2)"),
    ("in_turkiye", "1 if in Türkiye"), ("set_a_pre_g1", "1 if in set A before the G1 lagoon decision"), ("set_b", "1 if in set B"),
    ("sea_r2", "r2 sea label"), ("lagoon_flag_pre_g1", "master table v1: 1 for Köyceğiz only"),
    ("spec_named_delta", "1 for the mouths named in spec 3.5 (Köyceğiz, Göksu, Seyhan, Ceyhan, Gediz, Büyük Menderes, Kızılırmak, Yeşilırmak)"),
    ("lagoon_candidate_p1c", "D21 result on the project mask: 1 if the last 10 km of the main stem cross an enclosed body (lagoon or lake)"),
    ("row_type", "crossed: body crossed by the stem section; beside: body within 5 km of the stem section, not crossed; "
                 "none_within_5km: mouth with neither (one row)"),
    ("body_id", "label of the enclosed body in the project mask (2 x 2 block component; deterministic for the cached mask)"),
    ("body_type", "lagoon_body (connected to the open sea only through water narrower than 2 pixels) or lake_body (no water connection)"),
    ("body_area_km2", "body area (km2, pixel areas on the sphere of scripts 67 and 68)"), ("body_pixels", "body pixels"),
    ("body_centroid_lon", "mean pixel longitude"), ("body_centroid_lat", "mean pixel latitude"),
    ("body_lon_min", "westernmost pixel centre"), ("body_lon_max", "easternmost pixel centre"),
    ("body_lat_min", "southernmost pixel centre"), ("body_lat_max", "northernmost pixel centre"),
    ("body_mouth_km", "distance from the mouth pixel to the nearest body pixel (km, pixel centres)"),
    ("body_stem_km", "distance from the stem section to the nearest body pixel (km, pixel centres; 0 when crossed)"),
    ("stem_km_inside_body", "stem length inside the body within the last 10 km (km)"),
    ("stem_pixels_inside_body", "distinct mask pixels of the body on which stem points fall (a crossing on 1 or 2 pixels rests on the mask edge)"),
    ("stem_first_entry_km", "stem distance from the mouth to the first point inside the body (km)"),
    ("stem_traced_km", "main-stem length traced (km; below 10 only where the network ends)"), ("stem_complete", "1 if 10 km were traced"),
    ("stem_n_reaches", "HydroRIVERS reaches in the stem section"), ("stem_reaches", "their HYRIV_IDs from the mouth upstream"),
    ("stem_upstream_end_lon", "longitude of the upstream end of the stem section"), ("stem_upstream_end_lat", "its latitude"),
    ("stem_km_land", "stem length on land pixels (km)"), ("stem_km_open_sea", "on open-sea pixels (km)"),
    ("stem_km_lagoon_body", "on lagoon-body pixels (km)"), ("stem_km_lake_body", "on lake-body pixels (km)"),
    ("stem_km_narrow_water_sea_connected", "on narrow water connected to the open sea (km)"),
    ("stem_km_narrow_water_isolated", "on narrow water without a connection (km)"),
    ("mouth_pixel_class", "class of the pixel holding the mouth point"),
    ("mouth_nearest_water_class", "class of the water pixel nearest to the mouth pixel (the mouth pixel itself if water)"),
    ("mouth_nearest_water_km", "distance to that water pixel (km, pixel centres)"),
    ("nearest_body_id", "nearest enclosed body within 25 km of the mouth"), ("nearest_body_type", "its type"),
    ("nearest_body_area_km2", "its area (km2)"), ("nearest_body_mouth_km", "its distance from the mouth (km)"),
    ("nearest_body_stem_km", "its distance from the stem section (km)"),
    ("e230_candidate", "sensitivity on the native EMODnet DTM 230 m grid (3 x 3 blocks): 1 if the stem section crosses an enclosed body"),
    ("e230_crossed_n", "bodies crossed on the 230 m grid"), ("e230_crossed_types", "their types"),
    ("e230_crossed_max_area_km2", "largest crossed body within the window (km2)"),
    ("e230_crossed_touch_window_edge", "1 if a crossed body reaches the window edge (area and type then refer to the window only)"),
    ("e230_stem_km_land", "230 m grid: stem length on land (km)"), ("e230_stem_km_open_sea", "on open sea (km)"),
    ("e230_stem_km_bodies", "on enclosed bodies (km)"), ("e230_stem_km_narrow_water", "on narrow water (km)"),
    ("e230_nearest_body_stem_km", "230 m grid: nearest body to the stem section within the window (km)"),
    ("e230_nearest_body_type", "its type"), ("e230_nearest_body_area_km2", "its area within the window (km2)"),
    ("e230_nearest_body_touches_window_edge", "1 if it reaches the window edge"),
    ("e230_bodies_beside_n", "230 m grid: bodies within 5 km of the stem section, not crossed"),
    ("e230_window_clipped", "1 if the 30 km window extends beyond the EMODnet tile"), ("e230_nan_pixels", "NaN pixels in the window (counted as land)"),
]
NAMES = [c for c, _ in COLS]
with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
    wr_ = csv.DictWriter(f, fieldnames=NAMES)
    wr_.writeheader()
    for row in out_rows:
        wr_.writerow({k: row.get(k, "") for k in NAMES})

# ------------------------------------------------------------------------------------------------ 5. master table v2
with open(MASTER_V1, encoding="utf-8", newline="") as f:
    raw_v1 = f.read()
V1 = list(csv.reader(io.StringIO(raw_v1, newline="")))
buf = io.StringIO(newline="")
csv.writer(buf).writerows(V1)
checks["csv_writer_reproduces_v1_bytes"] = buf.getvalue() == raw_v1
assert checks["csv_writer_reproduces_v1_bytes"]
hdr = V1[0]
jc, jh = hdr.index("lagoon_candidate_p1c"), hdr.index("hyriv")
assert all(row[jc] == "" for row in V1[1:])
V2 = [list(row) for row in V1]
for row in V2[1:]:
    row[jc] = str(cand[int(row[jh])])
with open(OUT_V2, "w", encoding="utf-8", newline="") as f:
    csv.writer(f).writerows(V2)
with open(OUT_V2, encoding="utf-8", newline="") as f:
    R2 = list(csv.reader(f))
diff = [(i, j) for i in range(len(V1)) for j in range(len(hdr)) if V1[i][j] != R2[i][j]]
checks["master_v2_identity"] = {"rows": len(R2) - 1, "columns": len(hdr), "cells_changed": len(diff),
                                "changed_only_lagoon_candidate_p1c": all(j == jc for _, j in diff), "header_identical": R2[0] == hdr}
assert checks["master_v2_identity"]["changed_only_lagoon_candidate_p1c"] and len(diff) == len(V1) - 1 and R2[0] == hdr
assert sha256(MASTER_V1) == v1_sha_before
v1_meta = json.load(open(MASTER_V1_META, encoding="utf-8"))
cols_v2 = dict(v1_meta["columns"])
cols_v2["lagoon_candidate_p1c"] = ("D21 lagoon candidate from task P1c (code/73_p2_lagoon_candidates.py): 1 if the last 10 km of the HydroRIVERS main "
                                   "stem cross an enclosed water body (lagoon or lake) of the EMODnet land mask at mask resolution; details in "
                                   "tables/p2_lagoon_candidates_v1.csv. A candidate stays in its sets until the author's G1 decision")

sets = {"set_c": M, "set_b": [r for r in M if r["set_b"] == "1"], "set_a_pre_g1": [r for r in M if r["set_a_pre_g1"] == "1"]}
cand_lists = {k: [{"hyriv": int(r["hyriv"]), "name": r["river_basin_name"], "sea_r2": r["sea_r2"]} for r in v if cand[int(r["hyriv"])]] for k, v in sets.items()}
e230_lists = {k: [{"hyriv": int(r["hyriv"]), "name": r["river_basin_name"]} for r in v if summary[int(r["hyriv"])]["e230"]["candidate"]] for k, v in sets.items()}
v2_meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/73_p2_lagoon_candidates.py", "task": "P1c", "trial": bool(A.trial), "g0": C.G0,
    "source": {"csv": MASTER_V1, "sha256": v1_sha_before, "meta": MASTER_V1_META},
    "changes_from_v1": ["lagoon_candidate_p1c filled with 1 or 0 at all 77 outlets (D21 rule, project mask); every other cell identical to v1"],
    "unchanged": "set membership (set_a_pre_g1 and set_a_exclusion), lagoon_flag_pre_g1 (Köyceğiz only) and lagoon_decision_g1 (empty until G1)",
    "lagoon_candidates": cand_lists,
    "checks": {"identity": checks["master_v2_identity"], "csv_writer_reproduces_v1_bytes": True, "v1_unchanged_sha256": True},
    "outputs": {"csv": OUT_V2, "meta": OUT_V2_META, "candidates": OUT_CSV},
    "columns": cols_v2,
}
with open(OUT_V2_META, "w", encoding="utf-8") as f:
    json.dump(v2_meta, f, indent=1, ensure_ascii=False)

meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/73_p2_lagoon_candidates.py", "task": "P1c", "trial": bool(A.trial), "g0": C.G0,
    "rule": "D21 (spec r3 3.5): lagoon_candidate_p1c = 1 when a densified point of the last %g km of the HydroRIVERS main stem lies on an enclosed "
            "water body of the project land mask; enclosed = not reached from the open sea by 2 x 2 water blocks (passages one pixel wide, "
            "narrower than 500 m at 15 arcsec, stop them), at least one 2 x 2 block; lagoon if 8-connected to the open sea, lake otherwise" % A.stem_km,
    "parameters": vars(A),
    "implementation_choices_for_g1_review": [
        "The 500 m inlet rule is applied at mask resolution: at 15 arcsec a passage below 500 m is one pixel wide and a passage of two pixels is "
        "690 to 926 m wide, so passages between 500 and about 690 m cannot be represented (all are two pixels or more, so they pass).",
        "A body must hold a 2 x 2 block of water (about 0.7 km2 or more); narrower water (river channels resolved in the mask, fringes, inlets) "
        "is not a body. This separates water bodies from channels; it is not stated in the spec.",
        "Main stem = upstream reach with the largest UPLAND_SKM at each confluence (HydroRIVERS has no main-stem attribute); the 10 km are "
        "measured along the HydroRIVERS polylines from the downstream end of the outlet reach, without extension to the mask coastline.",
        "A crossing of any length counts; the crossing length is reported so that the author can judge short crossings.",
        "'Beside' uses a 5 km distance from the stem section and 'nearest' a 25 km radius around the mouth; both only describe geometry.",
        "The 230 m sensitivity uses 3 x 3 blocks (passages up to 463 m north-south and 340 to 380 m east-west stop them; three pixels pass) in "
        "a 30 km window, seeded 3 km inside the project open sea; bodies that reach the window edge are flagged.",
    ],
    "inputs": {"mask": C.M2L_COASTMASK_CACHE, "emodnet_tif": C.COASTMASK_EMODNET_TIF, "hydrorivers": C.P1_HYRIV_SHP, "reach_table": C.P1_REACH_TABLE,
               "master_table": MASTER_V1},
    "outputs": {"csv": OUT_CSV, "meta": OUT_META, "master_v2": OUT_V2, "master_v2_meta": OUT_V2_META, "log": LOGFILE},
    "checks": checks,
    "counts": {"rows": len(out_rows), "candidates": {k: len(v) for k, v in cand_lists.items()},
               "e230_candidates": {k: len(v) for k, v in e230_lists.items()}},
    "candidates": cand_lists,
    "e230_candidates": e230_lists,
    "e230_differs_from_project_mask": [{"hyriv": h, "name": s["name"], "project": s["candidate"], "e230": s["e230"]["candidate"]}
                                       for h, s in summary.items() if s["candidate"] != s["e230"]["candidate"]],
    "spec_named_deltas": {"%d %s" % (h, SPEC_NAMED[h]): summary[h] for h in SPEC_NAMED},
    "mouths_with_bodies_beside": {"%d %s" % (h, s["name"]): s["beside"] for h, s in summary.items() if s["beside"]},
    "mouths_whose_nearest_water_pixel_is_a_body": [{"hyriv": h, "name": s["name"], "mouth_pixel": s["mouth_pixel"], "nearest_water": s["mouth_nearest_water"]}
                                                   for h, s in summary.items() if s["mouth_nearest_water"] in ("lagoon_body", "lake_body")],
    "per_mouth": {str(h): s for h, s in summary.items()},
    "columns": dict(COLS),
    "notes": [
        "HydroLAKES is not on disk and GDW reservoir polygons do not cover coastal lagoons, so neither is used (spec 3.5).",
        "In the land mask, water is elevation below 0 m; lakes and lagoons whose DTM surface lies at or above 0 m are land, and narrow lagoon "
        "strips below two pixels are narrow water.",
        "The candidate flag changes no set membership. The author decides per mouth at G1, with a recorded reason; a mouth leaves set A only "
        "when its main stem passes through the water body (spec 3.5).",
        "Numbers in the csv have no thousands separators, so the file stays machine-readable.",
        "No P2 or later analysis is run (schedule D9).",
    ] + notes,
    "runtime_s": round(time.time() - t_start, 1),
}
with open(OUT_META, "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=1, ensure_ascii=False)
log("candidates (project mask): set C %d, set B %d, set A before G1 %d: %s" % (len(cand_lists["set_c"]), len(cand_lists["set_b"]), len(cand_lists["set_a_pre_g1"]),
                                                                              [(x["hyriv"], x["name"]) for x in cand_lists["set_b"]]))
log("230 m sensitivity candidates: set C %d, set B %d, set A %d: %s" % (len(e230_lists["set_c"]), len(e230_lists["set_b"]), len(e230_lists["set_a_pre_g1"]),
                                                                        [(x["hyriv"], x["name"]) for x in e230_lists["set_b"]]))
log("wrote %s (%d rows), %s, %s (lagoon_candidate_p1c filled; %d cells changed) and %s in %.1f s" % (
    OUT_CSV, len(out_rows), OUT_META, OUT_V2, len(diff), OUT_V2_META, time.time() - t_start))
