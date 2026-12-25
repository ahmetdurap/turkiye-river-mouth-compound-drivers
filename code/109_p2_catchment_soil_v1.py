"""109_p2_catchment_soil_v1.py  this study (compound flood drivers at the river mouths of Türkiye), soil covariate step 1: copies of the
soil and catchment inputs, the upstream catchment of every master-table mouth, the cleaned FAO/UNESCO DSMW soil classes, the
pre-registered soil covariates, the terrain attribute and the ERA5 texture check.

Version
  v1 (26 September 2026). Implements review/soil_covariate_design_2026-09-25.md (proposed spec section 12 for r12), sections 12.2 to
  12.4 and product lists 1 to 3 of 12.8. Author decision of 25 September 2026: soil type enters this study as a catchment covariate.

Response blind
  This script reads NO dependence, lag, joint-return-period or other response table and no P2 or P3 cache. Its inputs are the soil and
  catchment copies in data/soil/, the master table tables/p2_outlets_master_v4.csv and the GEBCO subset of data/landmask/. The table it
  writes is frozen once its SHA-256 is recorded (spec r12); script 110 refuses any other covariate file.

What it does
  1. Copies (shutil.copy2, never a move, hash verified after the copy; an existing copy is verified, never overwritten) of the global
     DSMW raster, its legend json, the NRLL poster zip (provenance only), the HydroBASINS lake-edition zip and the companion reconstruction reach table
     into data/soil/, plus a derived ERA5 soil-type extract (keys slt, lat, lon of the companion reconstruction ERA5 runoff caches of 1996 and 2023).
     data/soil/MANIFEST.csv with the columns of data/landmask/MANIFEST.csv plus date_copied (member hashes of the lev12 shp, shx, dbf
     and prj of the zip as extra rows).
  2. Catchments (12.3): HydroBASINS lake-edition level 12 polygons read from the zip copy in memory. Anchor: the lake-edition unit with
     the HYBAS_L12 id of the mouth reach (reach table, standard edition) or, failing that, its split parts (ids equal after dropping the
     last digit), then NEXT_DOWN to the terminal unit; point in polygon only as a set C fallback; area never decides the anchor.
     Upstream set through NEXT_DOWN, skipping every child with ENDO > 0 with its branch. Coastal lake rule: a unit with LAKE > 0 is
     added when it holds midpoints of reaches upstream of the mouth, their CATCH_SKM is at least 0.5 of its SUB_AREA and exceeds the
     CATCH_SKM of other rivers' reaches in it. Rasterised with rasterio.features.rasterize (all_touched False) on a grid aligned at
     multiples of 1/240 degree, WGS84 ellipsoid cell areas.
  3. Gates (a failed gate stops the script before any table is written): for every set A and set B mouth, raster area within 0.5 % of
     the master upland_km2, reach recall at least 0.98 and commission at most 0.03; no overlap between two set A or two set B catchments.
     Commission counts in-mask reaches whose downstream path ends at another outlet of the companion reconstruction box; in-mask reaches whose path leaves
     the truncated companion reconstruction box cannot be assigned to a river and are reported separately (reach_unresolved_share), together with the
     raw commission of the scout definition. Set C-only mouths (outside Türkiye) are flagged, not gated.
  4. Soil (12.4): value -> first legend entry -> major group -> class (lookup table below, PROPOSED D23). Edge speckle: a pixel whose
     8-connected patch of identical raster value inside the window 22 to 48 E and 33 to 46 N has fewer than 25 pixels is speckle;
     speckle pixels and nodata pixels inside a catchment take the class of the nearest valid pixel (land or lake, not speckle;
     scipy.ndimage.distance_transform_edt with return_indices). Each 15 arc-second cell centre takes the DSMW pixel that contains it.
  5. Covariates over A_soil = area in the classes D, dry and other soil (lake and non-soil excluded): f_D (confirmatory), f_dry
     (exploratory), f_shallow (encoding sensitivity); uncleaned versions (sensitivity R5) and reach-midpoint versions (sensitivity R6,
     each upstream reach of the companion reconstruction box takes the cleaned class at its midpoint, weighted by CATCH_SKM); all group shares; the
     dominant group.
  6. Checks: ERA5 fine-texture share f_fine_ERA5 (classes 3 to 5 over 1 to 5 of the 1996 slt array, each 15 arc-second cell in its
     nearest 0.25 degree cell) and its Spearman correlation with f_D over the set A mouths; GEBCO 2026 catchment mean slope (central
     differences on the ellipsoid, land cells elevation >= 0, cell-area weights), computed for every catchment inside the GEBCO subset.

Outputs (never overwritten; the script refuses when a table or cache output exists)
  data/soil/ copies and MANIFEST.csv
  cache/p2_catchment_masks_v1.npz with _meta.json   per mouth: unit list, anchor rule, added lake units, terminal unit, mask as row and
                                                    column indices of the global 1/240 degree grid (row 0 at 90 N, column 0 at 180 W)
                                                    with ellipsoid cell areas in km2
  tables/p2_catchment_soil_v1.csv with _meta.json   77 rows (set C)
  logs/109_p2_catchment_soil_v1.log
  With --scratch every table and cache output goes to <scratch>/soil_impl/ instead (test runs; data/soil copies are made either way).

Usage (from <P2_ROOT>, OMP, OpenBLAS and MKL threads 1)
  python -B code/109_p2_catchment_soil_v1.py [--scratch]
  Exit codes: 0 done; 1 a gate or check failed (no table written); 2 refused (an output exists).

Needs Python 3.14, numpy, pandas, scipy, rasterio, affine, pyshp (shapefile), matplotlib (Path), netCDF4; p2_config (paths).
Created 26 September 2026.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_UC = (_os.environ.get("UC_ROOT") or _P2 + "/external/catalogue").replace("\\", "/")
_DL = (_os.environ.get("DOWNLOAD_DIR") or _P2 + "/external/downloads").replace("\\", "/")
import os
import sys

sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import io              # noqa: E402
import csv             # noqa: E402
import json            # noqa: E402
import time            # noqa: E402
import shutil          # noqa: E402
import hashlib         # noqa: E402
import zipfile         # noqa: E402
import argparse        # noqa: E402
import datetime        # noqa: E402

CODE_DIR = _P2 + "/code"
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import numpy as np                     # noqa: E402
import pandas as pd                    # noqa: E402
import p2_config as C                  # noqa: E402

SCRIPT = "code/109_p2_catchment_soil_v1.py"
VERSION = "v1 (26 September 2026)"
DESIGN_NOTE = "review/soil_covariate_design_2026-09-25.md"
DATE_COPIED = datetime.date.today().isoformat()

# ------------------------------------------------------------------------------------------------ configuration (all settings live here)
SOIL_DIR = C.P2 + "/data/soil"
MASTER = C.TABLES + "/p2_outlets_master_v4.csv"
GEBCO = C.P2 + "/data/landmask/gebco_2026_n48.678_s33.64_w23.741_e45.92.nc"
GEBCO_SHA256 = "91c3bc62939955472ed1bc2586c864c65a9e1eb86283eb7efd5dd80d41607938"
OUT_TABLE = C.TABLES + "/p2_catchment_soil_v1.csv"
OUT_MASKS = C.CACHE + "/p2_catchment_masks_v1.npz"
LOGFILE = C.LOGS + "/109_p2_catchment_soil_v1.log"

# (source, copy relative to data/soil, bytes, SHA-256 of the source, role, read_by); values of the design note 12.2
COPIES = [
    (_DL + "/DSMW_soil_equirect_16384x8192.tif", "dsmw/DSMW_soil_equirect_16384x8192.tif", 3415963,
     "301c9915957868cb35a47a48581fcb3e0164be69407bd355ab61a16956f0d79e",
     "primary soil raster: FAO-UNESCO DSMW rendered from the NRLL November 2007 poster, 16,384 x 8,192 uint8, EPSG:4326, 360/16,384 "
     "degree, nodata 0; value = palette index of the dominant soil unit colour", SCRIPT),
    (_UC + "/data/dsmw_legend.json", "dsmw/dsmw_legend.json", 18047,
     "3c1a4ef3b187a58bf600abcc91a87c42c5f79aba6dd0dee94b9e32fd53325eb3",
     "legend of the raster: 135 entries (value v, unit code, name, colour, major group grp); first entry per value used", SCRIPT),
    (_DL + "/SoilMap_hires.zip", "dsmw/SoilMap_hires.zip", 28595456,
     "2c1429b79c1d2c004f168c614578dfc1e51a58ad2c21af151b100b313ab6236c",
     "provenance only: NRLL poster PDF of 22 November 2007 from which the raster was rendered", "none (provenance only; not read at run time)"),
    (_DL + "/hybas_lake_eu_lev01-12_v1c.zip", "hydrobasins/hybas_lake_eu_lev01-12_v1c.zip", 408142886,
     "771149ddab61d1335a7c11d9c56a7b2f7f92c90876e5339a425851bd8df9a54f",
     "catchment polygons: HydroBASINS lake edition v1c, level 12 (shp, shx, dbf, prj read from the zip in memory)",
     SCRIPT + " (members hybas_lake_eu_lev12_v1c.shp, .shx, .dbf, .prj read in memory)"),
    (_P1 + "/cache/reach_table.npz", "paper1/reach_table.npz", 3929616,
     "9571611854313d697b3e9965bacb1ffb11a16b90a367c490bb91d6443cac9f57",
     "companion reconstruction HydroRIVERS topology in the companion reconstruction box (idx_down, next_down, catch, upland, hybas_l12, reach midpoints): anchors, recall, "
     "commission and reach-midpoint sensitivity", SCRIPT),
]
ERA5_SRC = [(_P1 + "/cache/era5_sro/era5_sro_daily_1996.npz", 8416399,
             "3f8ef1b0264f28ac2ebfab92598b88073d0640aa69d9f3cc0a161eba86fc6e4b"),
            (_P1 + "/cache/era5_sro/era5_sro_daily_2023.npz", 8251160,
             "68a93b9631d78793fcc9c46caae172815f8a1060a3ce8eaaafa70621a5af6326")]
ERA5_COPY = "era5_slt/era5_slt_v1.npz"
LEV12_MEMBERS = ("shp", "shx", "dbf", "prj")
LEV12_STEM = "hybas_lake_eu_lev12_v1c"

RES = 1.0 / 240.0                                 # catchment grid (15 arc-seconds), cells aligned at multiples of RES
NROW_G, NCOL_G = 180 * 240, 360 * 240             # global grid of the mask indices: row 0 at 90 N, column 0 at 180 W
SPECKLE_WINDOW = (22.0, 33.0, 48.0, 46.0)         # (W, S, E, N) degrees; patches labelled inside this window
SPECKLE_MIN_PX = 25                               # patch of identical value with fewer pixels = speckle (PROPOSED D23)
PLANNING_BOX = (26.0, 35.8, 44.8, 42.1)           # box of the design note checks (W, S, E, N), cos-latitude weights
CLEAN_FLAG_SHARE = 0.15                           # reassigned + filled share above this flags a catchment (not dropped)
GATE_AREA_REL = 0.005
GATE_RECALL_MIN = 0.98
GATE_COMMISSION_MAX = 0.03
LAKE_RULE_MIN_SHARE = 0.5
ERA5_FINE = (3, 4, 5)                             # medium fine, fine, very fine
ERA5_VALID = (1, 2, 3, 4, 5)                      # coarse to very fine (organic 6 and 7 and sea 0 excluded)
ERA5_LAT0, ERA5_LON0, ERA5_STEP = 47.75, 23.5, 0.25

# group -> class lookup (pre-registered, design note 12.4, PROPOSED D23)
CLASS_OF_GROUP = {
    "LITHOSOLS": "D_shallow", "RENDZINAS": "D_shallow", "RANKERS": "D_shallow",
    "VERTISOLS": "D_impeded", "PLANOSOLS": "D_impeded", "SOLONETZ": "D_impeded", "GLEYSOLS": "D_impeded", "HISTOSOLS": "D_impeded",
    "XEROSOLS": "dry", "YERMOSOLS": "dry", "KASTANOZEMS": "dry",
    "CAMBISOLS": "other_soil", "LUVISOLS": "other_soil", "ACRISOLS": "other_soil", "FLUVISOLS": "other_soil", "REGOSOLS": "other_soil",
    "SOLONCHAKS": "other_soil", "CHERNOZEMS": "other_soil", "PHAEOZEMS": "other_soil", "ANDOSOLS": "other_soil", "ARENOSOLS": "other_soil",
    "FERRALSOLS": "other_soil", "NITOSOLS": "other_soil", "PODZOLS": "other_soil", "PODZOLUVISOLS": "other_soil", "GREYZEMS": "other_soil",
}
NONSOIL_GROUP = "Non-soil / miscellaneous"
CLASS_OF_MISC_CODE = {"RK": "D_shallow", "WA": "lake", "ST": "non_soil", "GL": "non_soil", "DS": "non_soil"}
MISC_NAME = {"RK": "ROCK_DEBRIS", "WA": "WATER_BODIES", "ST": "SALT_FLATS", "GL": "GLACIERS", "DS": "DUNES"}
CLASSES = ("D_shallow", "D_impeded", "dry", "other_soil", "lake", "non_soil")
SOIL_CLASSES = ("D_shallow", "D_impeded", "dry", "other_soil")
CLASS_DEFINITION = {
    "D_shallow": "hydrologic soil group D criterion by shallowness: Lithosols (continuous hard rock within 10 cm), Rendzinas (mollic A "
                 "horizon directly over highly calcareous material), Rankers (thin umbric A horizon over rock), rock debris (miscellaneous "
                 "land unit, no soil)",
    "D_impeded": "hydrologic soil group D criterion by impeded water movement: Vertisols (at least 30 % clay to 50 cm, swelling and cracking), "
                 "Planosols (slowly permeable horizon under an albic E horizon), Solonetz (natric B horizon), Gleysols (hydromorphic "
                 "properties within 50 cm), Histosols (thick organic horizon)",
    "dry": "aridic or semi-arid moisture regime: Xerosols and Yermosols (aridic, weak or very weak ochric A horizon), Kastanozems (mollic A "
           "horizon of the semi-arid steppe with calcic or gypsic accumulations)",
    "other_soil": "deep or moderately deep soils without a group D criterion at group level (Cambisols, Luvisols, Acrisols, Fluvisols, "
                  "Regosols, Solonchaks, Chernozems, Phaeozems, Andosols including value 64, Arenosols, Ferralsols, Nitosols, Podzols, "
                  "Podzoluvisols, Greyzems)",
    "lake": "water bodies (unit WA, value 77): open water, excluded from A_soil and reported as the lake share",
    "non_soil": "salt flats (ST), glaciers (GL), dunes (DS; merged into value 64 by the first-entry rule): miscellaneous land without soil "
                "cover, excluded from A_soil",
}
CATALOGUE_GROUPS = ("LITHOSOLS", "XEROSOLS", "CAMBISOLS", "LUVISOLS", "KASTANOZEMS", "ACRISOLS", "VERTISOLS", "FLUVISOLS",
                        "REGOSOLS", "RENDZINAS", "SOLONCHAKS", "CHERNOZEMS", "PHAEOZEMS")
LOOKUP_SOURCE = ("value to unit and major group: dsmw_legend.json, first entry per raster value (rule of catalogue study "
                 "code/19_fig10_soil.py); group to class: diagnostic definitions of the FAO-74 major groups (FAO-UNESCO 1974, Soil Map of "
                 "the World, Volume I, Legend) set against the hydrologic soil group D criteria of USDA NRCS (2009, National Engineering "
                 "Handbook Part 630, Chapter 7); both references to be verified before citing; the definitions are short paraphrases")


# ------------------------------------------------------------------------------------------------ helpers
def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def mtime_text(path):
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(path)))


def cell_area_km2(lat_c, dlat, dlon):
    """WGS84 ellipsoid area of cells centred at lat_c (degrees) of size dlat x dlon degrees (authalic formula)."""
    a = 6378137.0
    f = 1 / 298.257223563
    e2 = f * (2 - f)
    e = np.sqrt(e2)

    def q(phi):
        s = np.sin(phi)
        return (1 - e2) * (s / (1 - e2 * s * s) - np.log((1 - e * s) / (1 + e * s)) / (2 * e))
    lat_c = np.asarray(lat_c, np.float64)
    return a * a / 2 * np.abs(q(np.radians(lat_c + dlat / 2)) - q(np.radians(lat_c - dlat / 2))) * np.radians(dlon) / 1e6


def json_safe(o):
    if isinstance(o, dict):
        return {str(k): json_safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.ndarray):
        return json_safe(o.tolist())
    return o


class GateFailure(Exception):
    pass


# ------------------------------------------------------------------------------------------------ step 1: copies and MANIFEST
def do_copies(log):
    os.makedirs(SOIL_DIR, exist_ok=True)
    rows = []
    for src, rel, nbytes, sha_exp, role, read_by in COPIES:
        dst = SOIL_DIR + "/" + rel
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        assert os.path.isfile(src), "source missing: %s" % src
        b_src = os.path.getsize(src)
        sha_src = sha256_file(src)
        if b_src != nbytes or sha_src != sha_exp:
            raise GateFailure("source %s differs from the design note (bytes %d vs %d, SHA-256 %s vs %s)" % (src, b_src, nbytes, sha_src, sha_exp))
        if os.path.exists(dst):
            sha_dst = sha256_file(dst)
            if sha_dst != sha_src:
                raise GateFailure("copy %s exists with another SHA-256 (%s); never overwritten" % (dst, sha_dst))
            log("copy exists and verified: %s" % dst)
        else:
            shutil.copy2(src, dst)
            sha_dst = sha256_file(dst)
            if sha_dst != sha_src:
                raise GateFailure("copy %s: SHA-256 after copy %s differs from the source %s" % (dst, sha_dst, sha_src))
            log("copied %s -> %s (%s bytes, SHA-256 verified)" % (src, dst, format(b_src, ",")))
        rows.append(dict(source_path=src, copy_path=dst, bytes_source=b_src, bytes_copy=os.path.getsize(dst), sha256_source=sha_src,
                         sha256_copy=sha_dst, identical="yes", mtime_source=mtime_text(src), mtime_copy=mtime_text(dst), role=role,
                         read_by=read_by, date_copied=DATE_COPIED))
        if rel.endswith(".zip") and "hydrobasins" in rel:
            with zipfile.ZipFile(dst) as z:
                for ext in LEV12_MEMBERS:
                    name = "%s.%s" % (LEV12_STEM, ext)
                    data = z.read(name)
                    sh = sha256_bytes(data)
                    with zipfile.ZipFile(src) as zs:
                        sh_src = sha256_bytes(zs.read(name))
                    if sh != sh_src:
                        raise GateFailure("zip member %s differs between source and copy" % name)
                    rows.append(dict(source_path=src + "::" + name, copy_path=dst + "::" + name, bytes_source=len(data), bytes_copy=len(data),
                                     sha256_source=sh_src, sha256_copy=sh, identical="yes", mtime_source=mtime_text(src), mtime_copy=mtime_text(dst),
                                     role="zip member (level 12 %s), read in memory" % ext, read_by=SCRIPT, date_copied=DATE_COPIED))
    # derived ERA5 soil-type extract
    arrs = {}
    for src, nbytes, sha_exp in ERA5_SRC:
        b_src = os.path.getsize(src)
        sha_src = sha256_file(src)
        if b_src != nbytes or sha_src != sha_exp:
            raise GateFailure("ERA5 source %s differs from the design note" % src)
        z = np.load(src)
        arrs[src] = dict(slt=z["slt"].copy(), lat=z["lat"].copy(), lon=z["lon"].copy(), sha=sha_src, bytes=b_src)
    a96, a23 = arrs[ERA5_SRC[0][0]], arrs[ERA5_SRC[1][0]]
    assert np.array_equal(a96["lat"], a23["lat"]) and np.array_equal(a96["lon"], a23["lon"])
    diff = a96["slt"] != a23["slt"]
    dst = SOIL_DIR + "/" + ERA5_COPY
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst):
        z = np.load(dst)
        same = all(np.array_equal(z[k], v) for k, v in (("slt", a96["slt"]), ("lat", a96["lat"]), ("lon", a96["lon"]), ("slt_2023", a23["slt"])))
        if not same:
            raise GateFailure("derived ERA5 extract %s exists with other arrays; never overwritten" % dst)
        log("derived ERA5 extract exists and holds the same arrays: %s" % dst)
    else:
        np.savez_compressed(dst, slt=a96["slt"], lat=a96["lat"], lon=a96["lon"], slt_2023=a23["slt"], differs_2023=diff,
                            source_1996=ERA5_SRC[0][0], source_2023=ERA5_SRC[1][0], sha256_1996=a96["sha"], sha256_2023=a23["sha"],
                            note="key slt of the 1996 companion reconstruction ERA5 runoff cache (used); slt_2023 and differs_2023 record the cells that change from 2023")
        log("derived ERA5 extract written: %s (%d cells differ between 1996 and 2023)" % (dst, int(diff.sum())))
    sha_d = sha256_file(dst)
    for src, nbytes, sha_exp in ERA5_SRC:
        rows.append(dict(source_path=src, copy_path=dst, bytes_source=nbytes, bytes_copy=os.path.getsize(dst), sha256_source=sha_exp,
                         sha256_copy=sha_d, identical="no (extracted keys slt, lat, lon)", mtime_source=mtime_text(src), mtime_copy=mtime_text(dst),
                         role=("ERA5 soil type class on the 0.25 degree grid (34.0 to 47.75 N, 23.5 to 45.5 E); the 1996 array is used as a check "
                               "variable, not a covariate" if "1996" in src else
                               "ERA5 soil type of 2023, kept only to record the %d cells that differ from 1996" % int(diff.sum())),
                         read_by=SCRIPT, date_copied=DATE_COPIED))
    cols = ["source_path", "copy_path", "bytes_source", "bytes_copy", "sha256_source", "sha256_copy", "identical", "mtime_source",
            "mtime_copy", "role", "read_by", "date_copied"]
    man = SOIL_DIR + "/MANIFEST.csv"
    df = pd.DataFrame(rows, columns=cols)
    key = ["source_path", "copy_path", "sha256_source", "sha256_copy"]
    if os.path.exists(man):
        old = pd.read_csv(man, dtype=str)
        if old[key].astype(str).values.tolist() == df[key].astype(str).values.tolist():
            log("MANIFEST exists with the same files and hashes: %s (kept)" % man)
        else:
            man = C.fresh(man)
            df.to_csv(man, index=False, lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
            log("MANIFEST differs from the existing one; new MANIFEST written: %s" % man)
    else:
        df.to_csv(man, index=False, lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
        log("MANIFEST written: %s (%d rows)" % (man, len(df)))
    return dict(manifest=man.replace("\\", "/"), rows=rows, era5=dict(slt=a96["slt"], lat=a96["lat"], lon=a96["lon"], differs_2023=diff))


# ------------------------------------------------------------------------------------------------ step 2: HydroBASINS and reach table
class Basins:
    def __init__(self, zpath, log):
        import shapefile
        t0 = time.time()
        z = zipfile.ZipFile(zpath)
        b = {e: io.BytesIO(z.read("%s.%s" % (LEV12_STEM, e))) for e in ("shp", "shx", "dbf")}
        self.prj = z.read("%s.prj" % LEV12_STEM).decode("utf-8", "replace")
        r = shapefile.Reader(shp=b["shp"], shx=b["shx"], dbf=b["dbf"])
        fn = [f[0] for f in r.fields[1:]]
        R = r.records()
        A = {k: np.array([rec[fn.index(k)] for rec in R]) for k in ("HYBAS_ID", "NEXT_DOWN", "SUB_AREA", "UP_AREA", "COAST", "LAKE", "ENDO")}
        self.r = r
        self.A = A
        self.hid = A["HYBAS_ID"].astype(np.int64)
        self.nd = A["NEXT_DOWN"].astype(np.int64)
        self.endo = A["ENDO"].astype(int)
        self.lake = A["LAKE"].astype(int)
        self.sub = A["SUB_AREA"].astype(np.float64)
        self.hpos = {int(h): i for i, h in enumerate(self.hid)}
        self.down = np.array([self.hpos.get(int(v), -1) for v in self.nd])
        hh = self.down >= 0
        o2 = np.argsort(self.down[hh], kind="stable")
        self.src = np.nonzero(hh)[0][o2]
        dst = self.down[hh][o2]
        self.ptr = np.searchsorted(dst, np.arange(len(self.hid) + 1))
        self.bb = np.array([s.bbox for s in r.iterShapes()])
        self.n = len(self.hid)
        log("HydroBASINS lake edition level 12: %s units read from %s in %.1f s" % (format(self.n, ","), zpath, time.time() - t0))

    def children(self, k):
        return self.src[self.ptr[k]:self.ptr[k + 1]]

    def upstream(self, k):
        """Non-endorheic upstream set of unit k (k included); children with ENDO > 0 are skipped with their branch."""
        out = [k]
        q = 0
        n_skip = 0
        while q < len(out):
            c = self.children(out[q])
            n_skip += int((self.endo[c] > 0).sum())
            out.extend(c[self.endo[c] == 0].tolist())
            q += 1
        return np.array(out, np.int64), n_skip

    def terminal(self, k):
        seen = 0
        while self.down[k] >= 0 and seen < 100000:
            k = self.down[k]
            seen += 1
        return int(k)

    def contains(self, k, x, y):
        from matplotlib.path import Path as MPath
        s = self.r.shape(int(k))
        parts = list(s.parts) + [len(s.points)]
        inside = np.zeros(len(x), bool)
        pts = np.column_stack([x, y])
        for a_, b_ in zip(parts[:-1], parts[1:]):
            inside ^= MPath(np.asarray(s.points[a_:b_])).contains_points(pts)
        return inside

    def units_at(self, x, y):
        cand = np.nonzero((self.bb[:, 0] <= x) & (self.bb[:, 2] >= x) & (self.bb[:, 1] <= y) & (self.bb[:, 3] >= y))[0]
        return [int(k) for k in cand if self.contains(k, np.array([x]), np.array([y]))[0]]

    def geom(self, k):
        return self.r.shape(int(k)).__geo_interface__


class Reaches:
    def __init__(self, path):
        rt = np.load(path)
        self.hy = rt["hyriv"]
        self.idn = rt["idx_down"]
        self.nd = rt["next_down"]
        self.catch = rt["catch"].astype(np.float64)
        self.upl = rt["upland"]
        self.xm = rt["xm"]
        self.ym = rt["ym"]
        self.xdn, self.ydn, self.xup, self.yup = rt["x_dn"], rt["y_dn"], rt["x_up"], rt["y_up"]
        self.l12 = rt["hybas_l12"]
        self.n = len(self.hy)
        self.pos = {int(h): i for i, h in enumerate(self.hy)}
        has = self.idn >= 0
        order = np.argsort(self.idn[has], kind="stable")
        self.ch_src = np.nonzero(has)[0][order]
        ch_dst = self.idn[has][order]
        self.ptr = np.searchsorted(ch_dst, np.arange(self.n + 1))
        # terminal reach of every reach (upland-ascending order is topological: process from the largest upland down)
        term = np.arange(self.n)
        order_desc = np.argsort(-self.upl, kind="stable")
        for i in order_desc:
            d = self.idn[i]
            if d >= 0:
                term[i] = term[d]
        self.term = term
        self.term_resolved = self.nd[term] == 0            # path ends at a real outlet (coast or sink), not at the box edge

    def kids(self, j):
        return self.ch_src[self.ptr[j]:self.ptr[j + 1]]

    def upstream(self, i):
        out = [i]
        k = 0
        while k < len(out):
            out.extend(self.kids(out[k]).tolist())
            k += 1
        return np.array(out, np.int64)


def window_of(bbs):
    x0 = np.floor(bbs[:, 0].min() / RES) * RES
    x1 = np.ceil(bbs[:, 2].max() / RES) * RES
    y0 = np.floor(bbs[:, 1].min() / RES) * RES
    y1 = np.ceil(bbs[:, 3].max() / RES) * RES
    return x0, y0, x1, y1


def rasterise(B, units, win):
    from rasterio import features
    from affine import Affine
    x0, y0, x1, y1 = win
    W = int(round((x1 - x0) / RES))
    H = int(round((y1 - y0) / RES))
    tr = Affine(RES, 0, x0, 0, -RES, y1)
    geoms = (B.geom(q) for q in units)
    mask = features.rasterize(((g, 1) for g in geoms), out_shape=(H, W), transform=tr, fill=0, all_touched=False, dtype="uint8").astype(bool)
    return mask


def in_mask(mask, win, x, y):
    x0, y0, x1, y1 = win
    H, W = mask.shape
    ri = np.floor((y1 - y) / RES).astype(int)
    cj = np.floor((x - x0) / RES).astype(int)
    ok = (ri >= 0) & (ri < H) & (cj >= 0) & (cj < W)
    out = np.zeros(len(x), bool)
    out[ok] = mask[ri[ok], cj[ok]]
    return out


def build_catchment(B, Rch, mrow, log):
    h = int(mrow["hyriv"])
    set_c_only = int(mrow["set_a_pre_g1"]) == 0 and int(mrow["set_b"]) == 0
    i = Rch.pos[h]
    std = int(Rch.l12[i])
    rule, anchor_units = None, []
    if std in B.hpos:
        rule, anchor_units = "id_exact", [B.hpos[std]]
    else:
        parts = np.nonzero((B.hid // 10 == std // 10) & (B.hid != std))[0]
        if len(parts):
            rule, anchor_units = "id_split", [int(k) for k in parts]
    terms = sorted(set(B.terminal(k) for k in anchor_units))
    note = ""
    if len(terms) > 1:
        # several split parts reaching different terminals: take the terminal reached by the split part with the lowest HYBAS_ID
        # (deterministic, area-free); recorded
        k0 = min(anchor_units, key=lambda k: int(B.hid[k]))
        note = "split parts reach %d terminals %s; terminal of the lowest split id %d used" % (len(terms), [int(B.hid[t]) for t in terms], int(B.hid[k0]))
        terms = [B.terminal(k0)]
        rule = "id_split_multi"
    if not terms:
        if not set_c_only:
            raise GateFailure("mouth %d (set A or B): no lake-edition unit with the HYBAS_L12 id %d or its split parts" % (h, std))
        cands = B.units_at(0.5 * (Rch.xdn[i] + Rch.xm[i]), 0.5 * (Rch.ydn[i] + Rch.ym[i])) or B.units_at(Rch.xm[i], Rch.ym[i])
        if not cands:
            raise GateFailure("mouth %d (set C): anchor not found by id or point in polygon" % h)
        rule, anchor_units = "pip_setC", cands[:1]
        terms = [B.terminal(cands[0])]
    t_ = terms[0]
    units, n_skip = B.upstream(t_)
    up = Rch.upstream(i)
    isup = np.zeros(Rch.n, bool)
    isup[up] = True
    win = window_of(B.bb[units])
    mask = rasterise(B, units, win)
    inm = in_mask(mask, win, Rch.xm, Rch.ym)
    # coastal lake rule
    added = []
    miss = np.nonzero(isup & ~inm)[0]
    byk = {}
    uset = set(units.tolist())
    for i2 in miss:
        for k2 in B.units_at(Rch.xm[i2], Rch.ym[i2]):
            if k2 not in uset:
                byk.setdefault(k2, []).append(int(i2))
    for k2 in sorted(byk):
        bb = B.bb[k2]
        sel = np.nonzero((Rch.xm >= bb[0]) & (Rch.xm <= bb[2]) & (Rch.ym >= bb[1]) & (Rch.ym <= bb[3]))[0]
        ink = np.zeros(Rch.n, bool)
        ink[sel] = B.contains(k2, Rch.xm[sel], Rch.ym[sel])
        c_up = float(Rch.catch[ink & isup].sum())
        c_other = float(Rch.catch[ink & ~isup].sum())
        rec = dict(unit=int(B.hid[k2]), sub_area_km2=float(B.sub[k2]), lake=int(B.lake[k2]), catch_up_km2=round(c_up, 3),
                   catch_other_km2=round(c_other, 3))
        if B.lake[k2] > 0 and c_up >= LAKE_RULE_MIN_SHARE * B.sub[k2] and c_up > c_other:
            added.append(rec)
    if added:
        units_all = np.concatenate([units, np.array([B.hpos[a["unit"]] for a in added], np.int64)])
        win = window_of(B.bb[units_all])
        mask = rasterise(B, units_all, win)
        inm = in_mask(mask, win, Rch.xm, Rch.ym)
    else:
        units_all = units
    x0, y0, x1, y1 = win
    rr, cc = np.nonzero(mask)
    lat = y1 - (rr + 0.5) * RES
    lon = x0 + (cc + 0.5) * RES
    area = cell_area_km2(lat, RES, RES)
    grow = int(round((90.0 - y1) / RES)) + rr
    gcol = int(round((x0 + 180.0) / RES)) + cc
    recall = float(Rch.catch[isup & inm].sum() / Rch.catch[isup].sum())
    other = inm & ~isup
    c_in = float(Rch.catch[inm].sum())
    commission_raw = float(Rch.catch[other].sum() / c_in) if c_in > 0 else np.nan
    commission = float(Rch.catch[other & Rch.term_resolved].sum() / c_in) if c_in > 0 else np.nan
    unresolved = float(Rch.catch[other & ~Rch.term_resolved].sum() / c_in) if c_in > 0 else np.nan
    return dict(hyriv=h, anchor_rule=rule, anchor_note=note, anchor_units=[int(B.hid[k]) for k in anchor_units], terminal_unit=int(B.hid[t_]),
                units=[int(B.hid[k]) for k in units_all], n_units=int(len(units_all)), n_endo_skipped=int(n_skip), added=added,
                win=win, mask=mask, rows=grow.astype(np.int32), cols=gcol.astype(np.int32), lat=lat, lon=lon, area=area,
                raster_area=float(area.sum()), recall=recall, commission=commission, commission_raw=commission_raw, unresolved=unresolved,
                up_reaches=up, sub_area_sum=float(B.sub[units_all].sum()))


# ------------------------------------------------------------------------------------------------ step 4: DSMW classes and cleaning
class Soil:
    def __init__(self, tif, legend_path, log):
        import rasterio
        from rasterio.windows import from_bounds
        from scipy import ndimage
        t0 = time.time()
        self.legend = json.load(open(legend_path, encoding="utf-8"))
        first = {}
        for e in self.legend:
            first.setdefault(int(e["v"]), e)
        self.first = first
        with rasterio.open(tif) as r:
            self.tags = r.tags()
            self.gtr = r.transform
            self.nodata = r.nodata
            W_, S_, E_, N_ = SPECKLE_WINDOW
            w = from_bounds(W_, S_, E_, N_, r.transform).round_offsets().round_lengths()
            a = r.read(1, window=w)
            tr = r.window_transform(w)
        self.a = a
        self.tr = tr
        self.row0 = int(round((self.gtr.f - tr.f) / -self.gtr.e))
        self.col0 = int(round((tr.c - self.gtr.c) / self.gtr.a))
        vals = np.unique(a)
        unknown = [int(v) for v in vals if v != 0 and int(v) not in first]
        if unknown:
            raise GateFailure("raster values without a legend entry in the window: %s" % unknown)
        # value -> class and group name
        self.val_class = np.full(256, "", dtype=object)
        self.val_group = np.full(256, "", dtype=object)
        self.val_code = np.full(256, "", dtype=object)
        self.val_name = np.full(256, "", dtype=object)
        for v, e in first.items():
            g = e["grp"]
            if g == NONSOIL_GROUP:
                code = e["code"]
                if code not in CLASS_OF_MISC_CODE:
                    raise GateFailure("miscellaneous unit %s (value %d) has no class" % (code, v))
                self.val_class[v] = CLASS_OF_MISC_CODE[code]
                self.val_group[v] = MISC_NAME[code]
            else:
                if g not in CLASS_OF_GROUP:
                    raise GateFailure("major group %s (value %d) has no class" % (g, v))
                self.val_class[v] = CLASS_OF_GROUP[g]
                self.val_group[v] = g
            self.val_code[v] = e["code"]
            self.val_name[v] = e["name"]
        self.class_index = {c: k for k, c in enumerate(CLASSES)}
        self.val_ci = np.full(256, -1, np.int16)
        for v in first:
            self.val_ci[v] = self.class_index[self.val_class[v]]
        self.groups = sorted(set(g for g in self.val_group if g))
        self.group_index = {g: k for k, g in enumerate(self.groups)}
        self.val_gi = np.full(256, -1, np.int16)
        for v in first:
            self.val_gi[v] = self.group_index[self.val_group[v]]
        # speckle: 8-connected patches of identical value
        st8 = np.ones((3, 3), bool)
        comp = np.zeros(a.shape, np.int64)
        for v in vals:
            if v == 0:
                continue
            m = a == v
            lab, n = ndimage.label(m, structure=st8)
            s = np.bincount(lab.ravel())
            comp[m] = s[lab[m]]
        self.comp = comp
        self.speckle = (a != 0) & (comp < SPECKLE_MIN_PX)
        valid = (a != 0) & ~self.speckle
        _, (ri, ci) = ndimage.distance_transform_edt(~valid, return_indices=True)
        self.clean = a[ri, ci]
        self.clean[valid] = a[valid]
        self.valid = valid
        # planning-box statistics (cos-latitude weights), as in the design note check
        lat = tr.f + (np.arange(a.shape[0]) + 0.5) * tr.e
        lon = tr.c + (np.arange(a.shape[1]) + 0.5) * tr.a
        LAT, LON = np.meshgrid(lat, lon, indexing="ij")
        bw, bs, be, bn = PLANNING_BOX
        box = (LON >= bw) & (LON <= be) & (LAT >= bs) & (LAT <= bn) & (a != 0)
        cw = np.cos(np.radians(LAT))
        tot = float((cw * box).sum())
        G_raw = self.val_group[a]
        self.box_stats = dict(box=PLANNING_BOX, reassigned_share_of_land=float((cw * (box & self.speckle)).sum() / tot), groups={})
        for g in self.groups:
            mk = box & (G_raw == g)
            s = float((cw * mk).sum())
            if s == 0:
                continue
            mk2 = box & (self.val_group[self.clean] == g)
            self.box_stats["groups"][g] = dict(share_of_land_raw=s / tot, removed_share=float((cw * (mk & self.speckle)).sum()) / s,
                                               share_of_land_cleaned=float((cw * mk2).sum()) / tot)
        self.box_stats["value_pixels_in_box"] = {str(v): int(((a == v) & box).sum()) for v in (21, 64, 77, 99, 106)}
        self.box_stats["distinct_values_in_window"] = int(len(vals) - (1 if 0 in vals else 0))
        self.box_stats["distinct_values_in_legend"] = int(len(first))
        self.box_stats["shared_values_in_legend"] = int(sum(1 for v in first if sum(1 for e in self.legend if int(e["v"]) == v) > 1))
        log("DSMW window %s: %d x %d pixels, %d distinct values, speckle rule (patch < %d pixels) reassigns %.2f %% of the land of the "
            "planning box; %.1f s" % (SPECKLE_WINDOW, a.shape[1], a.shape[0], self.box_stats["distinct_values_in_window"], SPECKLE_MIN_PX,
                                       100 * self.box_stats["reassigned_share_of_land"], time.time() - t0))

    def pix(self, lat, lon):
        """Window row and column of the DSMW pixel containing each point (floor index); -1 outside the window."""
        r = np.floor((lat - self.gtr.f) / self.gtr.e).astype(np.int64) - self.row0
        c = np.floor((lon - self.gtr.c) / self.gtr.a).astype(np.int64) - self.col0
        ok = (r >= 0) & (r < self.a.shape[0]) & (c >= 0) & (c < self.a.shape[1])
        return np.where(ok, r, -1), np.where(ok, c, -1), ok


def shares_from(ci, gi, w, n_groups):
    """Class areas (km2) by class index, group areas by group index."""
    ca = np.bincount(ci[ci >= 0], weights=w[ci >= 0], minlength=len(CLASSES))
    ga = np.bincount(gi[gi >= 0], weights=w[gi >= 0], minlength=n_groups)
    return ca, ga


def covariates(ca):
    A_soil = ca[[CLASSES.index(c) for c in SOIL_CLASSES]].sum()
    if A_soil <= 0:
        return dict(A_soil=0.0, f_D=np.nan, f_dry=np.nan, f_shallow=np.nan, f_D_impeded=np.nan, f_other=np.nan)
    d_s, d_i, dry, oth = (ca[CLASSES.index(c)] for c in SOIL_CLASSES)
    return dict(A_soil=float(A_soil), f_D=float((d_s + d_i) / A_soil), f_dry=float(dry / A_soil), f_shallow=float(d_s / A_soil),
                f_D_impeded=float(d_i / A_soil), f_other=float(oth / A_soil))


# ------------------------------------------------------------------------------------------------ terrain and ERA5
def gebco_slope(log):
    import netCDF4
    t0 = time.time()
    with netCDF4.Dataset(GEBCO) as d:
        lat = np.asarray(d["lat"][:], np.float64)
        lon = np.asarray(d["lon"][:], np.float64)
        z = np.asarray(d["elevation"][:], np.float32)
    a = 6378137.0
    f = 1 / 298.257223563
    e2 = f * (2 - f)
    phi = np.radians(lat)
    s2 = np.sin(phi) ** 2
    Mr = a * (1 - e2) / (1 - e2 * s2) ** 1.5
    Nr = a / np.sqrt(1 - e2 * s2)
    dlat = np.radians(np.median(np.diff(lat)))
    dlon = np.radians(np.median(np.diff(lon)))
    dy = (Mr * dlat).astype(np.float32)[:, None]
    dx = (Nr * np.cos(phi) * dlon).astype(np.float32)[:, None]
    gy = np.full(z.shape, np.nan, np.float32)
    gx = np.full(z.shape, np.nan, np.float32)
    gy[1:-1, :] = (z[2:, :] - z[:-2, :]) / (2 * dy[1:-1])
    gx[:, 1:-1] = (z[:, 2:] - z[:, :-2]) / (2 * dx)
    slope = np.degrees(np.arctan(np.sqrt(gx * gx + gy * gy))).astype(np.float32)
    del gx, gy
    land = z >= 0
    k_lat0 = int(round(lat[0] * 240 - 0.5))
    k_lon0 = int(round(lon[0] * 240 - 0.5))
    assert abs(lat[0] * 240 - 0.5 - k_lat0) < 1e-6 and abs(lon[0] * 240 - 0.5 - k_lon0) < 1e-6, "GEBCO grid not aligned at 1/240 degree"
    log("GEBCO slope: %d x %d cells, lat %.5f to %.5f, lon %.5f to %.5f; %.1f s" % (len(lon), len(lat), lat[0], lat[-1], lon[0], lon[-1], time.time() - t0))
    return dict(slope=slope, land=land, k_lat0=k_lat0, k_lon0=k_lon0, nlat=len(lat), nlon=len(lon), sha=sha256_file(GEBCO))


def catchment_slope(G, rows, cols, area):
    # global row i has centre latitude 90 - (i + 0.5) / 240 = (k + 0.5) / 240 with k = 21599 - i (GEBCO index k counts from 0 N);
    # global column j has centre longitude -180 + (j + 0.5) / 240 = (k' + 0.5) / 240 with k' = j - 43200
    k_lat = 21599 - rows.astype(np.int64)
    k_lon = cols.astype(np.int64) - 43200
    ri = k_lat - G["k_lat0"]
    ci = k_lon - G["k_lon0"]
    ok = (ri >= 0) & (ri < G["nlat"]) & (ci >= 0) & (ci < G["nlon"])
    cover = float(area[ok].sum() / area.sum())
    if not ok.all():
        return np.nan, cover, np.nan
    s = G["slope"][ri, ci]
    ld = G["land"][ri, ci] & np.isfinite(s)
    land_share = float(area[ld].sum() / area.sum())
    return float((s[ld] * area[ld]).sum() / area[ld].sum()), cover, land_share


def era5_fine(E5, lat, lon, area):
    i = np.rint((ERA5_LAT0 - lat) / ERA5_STEP).astype(np.int64)
    j = np.rint((lon - ERA5_LON0) / ERA5_STEP).astype(np.int64)
    slt, dif = E5["slt"], E5["differs_2023"]
    ok = (i >= 0) & (i < slt.shape[0]) & (j >= 0) & (j < slt.shape[1])
    v = np.zeros(len(lat), np.int64)
    ch = np.zeros(len(lat), bool)
    v[ok] = np.rint(slt[i[ok], j[ok]]).astype(np.int64)
    ch[ok] = dif[i[ok], j[ok]]
    valid = np.isin(v, ERA5_VALID)
    fine = np.isin(v, ERA5_FINE)
    A = float(area.sum())
    av = float(area[valid].sum())
    return (float(area[fine].sum() / av) if av > 0 else np.nan), av / A, float(area[ch].sum() / A)


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study soil covariate step 1: copies, catchments, DSMW classes and covariates (response blind)")
    ap.add_argument("--scratch", action="store_true", help="write table and cache outputs to <scratch>/soil_impl/ (test run)")
    args = ap.parse_args(argv)
    if args.scratch:
        out_dir = C.SCRATCH + "/soil_impl"
        os.makedirs(out_dir, exist_ok=True)
        out_table = C.fresh(out_dir + "/p2_catchment_soil_v1.csv")
        out_masks = out_table.replace("p2_catchment_soil_v1", "p2_catchment_masks_v1").replace(".csv", ".npz")
        logfile = out_dir + "/109_p2_catchment_soil_v1_scratch.log"
    else:
        out_table, out_masks, logfile = OUT_TABLE, OUT_MASKS, LOGFILE
        for p in (out_table, out_table.replace(".csv", "_meta.json"), out_masks, out_masks.replace(".npz", "_meta.json")):
            if os.path.exists(p):
                print("REFUSED: output exists (the covariate table is frozen; a change is _v2): %s" % p, file=sys.stderr)
                return 2
    log = C.logger(logfile)
    t_start = time.time()
    log("=== %s %s%s" % (SCRIPT, VERSION, " (scratch test run)" if args.scratch else ""))
    try:
        cp = do_copies(log)
        man_rows = cp["rows"]
        master = pd.read_csv(MASTER)
        assert len(master) == 77 and int(master.set_a_pre_g1.sum()) == 59 and int(master.set_b.sum()) == 63 and int(master.set_c.sum()) == 77, \
            "master table counts differ from 77 / 59 / 63 / 77"
        B = Basins(SOIL_DIR + "/hydrobasins/hybas_lake_eu_lev01-12_v1c.zip", log)
        Rch = Reaches(SOIL_DIR + "/paper1/reach_table.npz")
        S = Soil(SOIL_DIR + "/dsmw/DSMW_soil_equirect_16384x8192.tif", SOIL_DIR + "/dsmw/dsmw_legend.json", log)
        G = gebco_slope(log)
        if G["sha"] != GEBCO_SHA256:
            raise GateFailure("GEBCO subset SHA-256 %s differs from the design note" % G["sha"])
        E5 = cp["era5"]
        t1 = time.time()
        recs = []
        for _, mr in master.iterrows():
            c = build_catchment(B, Rch, mr, log)
            # soil sampling at the cell centres
            pr, pc, ok = S.pix(c["lat"], c["lon"])
            if not ok.all():
                raise GateFailure("mouth %d: %d catchment cells outside the DSMW window %s" % (c["hyriv"], int((~ok).sum()), SPECKLE_WINDOW))
            raw = S.a[pr, pc]
            cln = S.clean[pr, pc]
            spk = S.speckle[pr, pc]
            nod = raw == 0
            w = c["area"]
            A = w.sum()
            ca, ga = shares_from(S.val_ci[cln].astype(np.int64), S.val_gi[cln].astype(np.int64), w, len(S.groups))
            ca_u, _ = shares_from(np.where(nod, -1, S.val_ci[raw]).astype(np.int64), np.where(nod, -1, S.val_gi[raw]).astype(np.int64), w, len(S.groups))
            cov = covariates(ca)
            cov_u = covariates(ca_u)
            # reach-midpoint sampling over the upstream reaches of the companion reconstruction box (cleaned classes, CATCH_SKM weights)
            up = c["up_reaches"]
            rr_, rc_, rok = S.pix(Rch.ym[up], Rch.xm[up])
            vci = np.full(len(up), -1, np.int64)
            vci[rok] = S.val_ci[S.clean[rr_[rok], rc_[rok]]]
            ca_r = np.bincount(vci[vci >= 0], weights=Rch.catch[up][vci >= 0], minlength=len(CLASSES))
            cov_r = covariates(ca_r)
            soil_groups_area = {g: ga[S.group_index[g]] for g in S.groups if g in CLASS_OF_GROUP}
            dom = max(soil_groups_area, key=lambda g: soil_groups_area[g]) if soil_groups_area else ""
            slope, gcover, land_share = catchment_slope(G, c["rows"], c["cols"], w)
            ffine, e5cov, e5chg = era5_fine(E5, c["lat"], c["lon"], w)
            c.update(dict(ca=ca, ga=ga, cov=cov, cov_u=cov_u, cov_r=cov_r, A=float(A), filled=float(w[nod].sum() / A), reassigned=float(w[spk].sum() / A),
                          nodata_uncleaned=float(w[nod].sum() / A), dominant=dom,
                          dominant_share=float(soil_groups_area[dom] / cov["A_soil"]) if dom and cov["A_soil"] > 0 else np.nan,
                          slope=slope, gebco_cover=gcover, gebco_land=land_share, f_fine=ffine, e5_cover=e5cov, e5_changed=e5chg,
                          n_up_reaches=int(len(up)), up_catch=float(Rch.catch[up].sum()), mrow=mr))
            recs.append(c)
        log("catchments, soil, slope and ERA5 for %d mouths in %.1f s" % (len(recs), time.time() - t1))

        # ------------------------------------------------------------------ gates
        gate_rows = []
        fails = []
        for c in recs:
            mr = c["mrow"]
            in_ab = int(mr["set_a_pre_g1"]) == 1 or int(mr["set_b"]) == 1
            ratio = c["raster_area"] / float(mr["upland_km2"])
            g_area = abs(ratio - 1) <= GATE_AREA_REL
            g_rec = c["recall"] >= GATE_RECALL_MIN
            g_com = c["commission"] <= GATE_COMMISSION_MAX
            c.update(ratio=ratio, g_area=g_area, g_rec=g_rec, g_com=g_com, gated=in_ab)
            if in_ab and not (g_area and g_rec and g_com):
                fails.append("mouth %d (%s): area ratio %.4f, recall %.4f, commission %.4f (raw %.4f, unresolved %.4f)" % (
                    c["hyriv"], mr["river_basin_name"], ratio, c["recall"], c["commission"], c["commission_raw"], c["unresolved"]))
        # overlaps
        def keys(c):
            return c["rows"].astype(np.int64) * NCOL_G + c["cols"].astype(np.int64)
        overlap = {}
        for lab, col in (("set A", "set_a_pre_g1"), ("set B", "set_b"), ("set C", "set_c")):
            sel = [c for c in recs if int(c["mrow"][col]) == 1]
            allk = np.concatenate([keys(c) for c in sel])
            owner = np.concatenate([np.full(len(c["rows"]), j) for j, c in enumerate(sel)])
            order = np.argsort(allk, kind="stable")
            ks, ow = allk[order], owner[order]
            dup = np.nonzero(ks[1:] == ks[:-1])[0]
            pairs = {}
            for d in dup:
                p = tuple(sorted((int(sel[ow[d]]["hyriv"]), int(sel[ow[d + 1]]["hyriv"]))))
                pairs[p] = pairs.get(p, 0) + 1
            overlap[lab] = {"%d-%d" % p: n for p, n in pairs.items()}
        for lab in ("set A", "set B"):
            if overlap[lab]:
                fails.append("overlap between %s catchments: %s" % (lab, overlap[lab]))
        log("overlaps (15 arc-second cells): %s" % overlap)
        sa = [c for c in recs if int(c["mrow"]["set_a_pre_g1"]) == 1]
        sb = [c for c in recs if int(c["mrow"]["set_b"]) == 1]
        gate_summary = {}
        for lab, sel in (("set A", sa), ("set B", sb), ("set C", recs)):
            gate_summary[lab] = dict(n=len(sel), area_ratio_min=min(c["ratio"] for c in sel), area_ratio_max=max(c["ratio"] for c in sel),
                                     recall_min=min(c["recall"] for c in sel), commission_max=max(c["commission"] for c in sel),
                                     commission_raw_max=max(c["commission_raw"] for c in sel), unresolved_max=max(c["unresolved"] for c in sel),
                                     anchor_rules={r: sum(1 for c in sel if c["anchor_rule"] == r) for r in sorted(set(c["anchor_rule"] for c in sel))},
                                     n_with_added_lake_units=sum(1 for c in sel if c["added"]))
            log("gates %s: %s" % (lab, json.dumps(json_safe(gate_summary[lab]))))
        for c in recs:
            if c["anchor_note"]:
                log("anchor note %d: %s" % (c["hyriv"], c["anchor_note"]))
            if c["added"]:
                log("coastal lake rule %d: added %s" % (c["hyriv"], c["added"]))
        if fails:
            for f_ in fails:
                log("GATE FAIL " + f_)
            raise GateFailure("%d gate failures (no table written)" % len(fails))
        log("all gates passed for the %d set A and set B mouths" % len(set(c["hyriv"] for c in sa + sb)))

        # ------------------------------------------------------------------ table
        grp_cols = []
        for g in S.groups:
            grp_cols.append((g, "g_" + g.lower()))
        rows = []
        for c in recs:
            mr = c["mrow"]
            A = c["A"]
            flags = []
            if int(mr["in_turkiye"]) == 0:
                flags.append("mouth outside Türkiye (set C only; not gated)")
            for p in overlap["set C"]:
                if str(c["hyriv"]) in p.split("-"):
                    flags.append("overlapping set C catchment %s (%d cells)" % (p, overlap["set C"][p]))
            if not c["gated"] and not (c["g_area"] and c["g_rec"] and c["g_com"]):
                flags.append("gate values outside the limits (set C only, flag): area ratio %.4f, recall %.4f, commission %.4f" % (
                    c["ratio"], c["recall"], c["commission"]))
            if c["filled"] + c["reassigned"] > CLEAN_FLAG_SHARE:
                flags.append("cleaning share %.3f above %.2f" % (c["filled"] + c["reassigned"], CLEAN_FLAG_SHARE))
            if not np.isfinite(c["slope"]):
                flags.append("catchment leaves the GEBCO subset (%.3f covered); no slope" % c["gebco_cover"])
            if c["commission_raw"] > GATE_COMMISSION_MAX:
                flags.append("raw commission %.4f includes reaches whose path leaves the companion reconstruction box (%.4f unresolved)" % (c["commission_raw"], c["unresolved"]))
            if int(mr.get("complete_basin", 1)) == 0:
                flags.append("reach table truncated by the companion reconstruction box (recall, commission and reach-midpoint values cover the box part only)")
            row = dict(hyriv=c["hyriv"], river_basin_name=("" if pd.isna(mr["river_basin_name"]) else mr["river_basin_name"]), sea_r2=mr["sea_r2"],
                       set_a=int(mr["set_a_pre_g1"]), set_b=int(mr["set_b"]), set_c=int(mr["set_c"]), in_turkiye=int(mr["in_turkiye"]),
                       complete_basin=int(mr["complete_basin"]), upland_km2=float(mr["upland_km2"]), lon_mouth=float(mr["lon_mouth"]),
                       lat_mouth=float(mr["lat_mouth"]),
                       anchor_rule=c["anchor_rule"], anchor_units=" ".join(str(u) for u in c["anchor_units"]), terminal_unit=c["terminal_unit"],
                       n_units=c["n_units"], n_endo_skipped=c["n_endo_skipped"], n_added_lake_units=len(c["added"]),
                       added_lake_units=json.dumps(c["added"]), sub_area_sum_km2=c["sub_area_sum"],
                       raster_area_km2=c["raster_area"], area_ratio=c["ratio"], reach_recall=c["recall"], reach_commission=c["commission"],
                       reach_commission_raw=c["commission_raw"], reach_unresolved_share=c["unresolved"], gated=int(c["gated"]),
                       gate_area_ok=int(c["g_area"]), gate_recall_ok=int(c["g_rec"]), gate_commission_ok=int(c["g_com"]),
                       nodata_filled_share=c["filled"], speckle_reassigned_share=c["reassigned"],
                       cleaning_flag=int(c["filled"] + c["reassigned"] > CLEAN_FLAG_SHARE),
                       lake_share=float(c["ca"][CLASSES.index("lake")] / A), nonsoil_share=float(c["ca"][CLASSES.index("non_soil")] / A),
                       soil_area_km2=c["cov"]["A_soil"])
            for cl in CLASSES:
                row["c_" + cl.lower()] = float(c["ca"][CLASSES.index(cl)] / A)
            for k in ("f_D", "f_dry", "f_shallow", "f_D_impeded", "f_other"):
                row[k] = c["cov"][k]
            row["dominant_group"] = c["dominant"]
            row["dominant_share"] = c["dominant_share"]
            for k in ("f_D", "f_dry", "f_shallow"):
                row[k + "_uncleaned"] = c["cov_u"][k]
            row["uncleaned_nodata_share"] = c["nodata_uncleaned"]
            for k in ("f_D", "f_dry", "f_shallow"):
                row[k + "_reach"] = c["cov_r"][k]
            row["n_reaches_up_box"] = c["n_up_reaches"]
            row["reach_catch_up_box_km2"] = c["up_catch"]
            for g, col in grp_cols:
                row[col] = float(c["ga"][S.group_index[g]] / A)
            row["f_fine_era5"] = c["f_fine"]
            row["era5_valid_share"] = c["e5_cover"]
            row["era5_changed_2023_share"] = c["e5_changed"]
            row["slope_mean_deg"] = c["slope"]
            row["gebco_cover_share"] = c["gebco_cover"]
            row["gebco_land_share"] = c["gebco_land"]
            row["flags"] = "; ".join(flags)
            rows.append(row)
        T = pd.DataFrame(rows)
        # checks on the table
        gs = T[[col for _, col in grp_cols]].sum(axis=1)
        cs = T[["c_" + cl.lower() for cl in CLASSES]].sum(axis=1)
        assert np.allclose(gs, 1.0, atol=1e-9) and np.allclose(cs, 1.0, atol=1e-9), "shares do not sum to 1"
        assert len(T) == 77 and T.hyriv.is_unique and int(T.set_a.sum()) == 59 and int(T.set_b.sum()) == 63
        assert np.allclose(T.f_D, T.f_shallow + T.f_D_impeded, atol=1e-12)
        text = T.to_csv(index=False, float_format="%.10g", lineterminator="\n")
        for bad in ("\u2013", "\u2014"):
            assert bad not in text
        data = text.encode("utf-8")
        with open(out_table, "xb") as f:
            f.write(data)
        sha_table = sha256_bytes(data)
        log("table written: %s (%d rows, %d columns, SHA-256 %s)" % (out_table, len(T), T.shape[1], sha_table))

        # ------------------------------------------------------------------ masks cache
        off = np.cumsum([0] + [len(c["rows"]) for c in recs]).astype(np.int64)
        uoff = np.cumsum([0] + [len(c["units"]) for c in recs]).astype(np.int64)
        np.savez_compressed(out_masks, hyriv=np.array([c["hyriv"] for c in recs], np.int64), offsets=off,
                            row=np.concatenate([c["rows"] for c in recs]).astype(np.int32),
                            col=np.concatenate([c["cols"] for c in recs]).astype(np.int32),
                            area_km2=np.concatenate([c["area"] for c in recs]).astype(np.float64),
                            unit_offsets=uoff, units=np.concatenate([np.array(c["units"], np.int64) for c in recs]),
                            anchor_rule=np.array([c["anchor_rule"] for c in recs]), terminal_unit=np.array([c["terminal_unit"] for c in recs], np.int64),
                            added_lake_units=np.array([json.dumps(c["added"]) for c in recs]),
                            grid=np.array("global 1/240 degree grid: row i has centre latitude 90 - (i + 0.5)/240, column j centre longitude "
                                          "-180 + (j + 0.5)/240; area_km2 WGS84 ellipsoid cell area"))
        sha_masks = sha256_file(out_masks)
        mmeta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, version=VERSION, design_note=DESIGN_NOTE, file=out_masks,
                     sha256=sha_masks, n_mouths=len(recs), n_cells=int(off[-1]), resolution_deg=RES,
                     grid="row i: centre latitude 90 - (i + 0.5)/240; column j: centre longitude -180 + (j + 0.5)/240; cells aligned at "
                          "multiples of 1/240 degree; rasterio.features.rasterize with all_touched False on each catchment window",
                     keys=dict(hyriv="mouth HYRIV_ID (master order)", offsets="cells of mouth m are row[offsets[m]:offsets[m+1]]",
                               row="global row index", col="global column index", area_km2="WGS84 ellipsoid cell area (km2)",
                               unit_offsets="units of mouth m are units[unit_offsets[m]:unit_offsets[m+1]]",
                               units="HydroBASINS lake-edition level 12 HYBAS_ID of the catchment (upstream set plus added lake units)",
                               anchor_rule="id_exact, id_split, id_split_multi or pip_setC", terminal_unit="terminal HYBAS_ID (NEXT_DOWN 0)",
                               added_lake_units="json list of the units added by the coastal lake rule"),
                     inputs={"hydrobasins_zip": SOIL_DIR + "/hydrobasins/hybas_lake_eu_lev01-12_v1c.zip", "reach_table": SOIL_DIR + "/paper1/reach_table.npz",
                             "master": MASTER}, serves="script 110, Figure S4 (script 111), the P3 extension (script 112) and any later covariate")
        with open(out_masks.replace(".npz", "_meta.json"), "x", encoding="utf-8") as f:
            f.write(json.dumps(json_safe(mmeta), indent=1, ensure_ascii=False))
        log("masks cache written: %s (%s cells, SHA-256 %s)" % (out_masks, format(int(off[-1]), ","), sha_masks))

        # ------------------------------------------------------------------ meta
        from scipy import stats
        A_ = T[T.set_a == 1]
        rho_fine = stats.spearmanr(A_.f_D, A_.f_fine_era5, nan_policy="omit")
        rho_fine_s = stats.spearmanr(A_.f_shallow, A_.f_fine_era5, nan_policy="omit")
        by_sea = {}
        for lab, D in (("set A", A_), ("set B", T[T.set_b == 1])):
            by_sea[lab] = {}
            for sea in list(C.SEAS) + ["all"]:
                d = D if sea == "all" else D[D.sea_r2 == sea]
                by_sea[lab][sea] = {k: dict(n=int(d[k].notna().sum()), median=float(d[k].median()), q25=float(d[k].quantile(0.25)),
                                            q75=float(d[k].quantile(0.75)), min=float(d[k].min()), max=float(d[k].max()),
                                            n_ge_0p05=int((d[k] >= 0.05).sum()))
                                    for k in ("f_D", "f_dry", "f_shallow", "lake_share", "slope_mean_deg", "f_fine_era5")}
        lookup_values = []
        for v in sorted(S.first):
            e = S.first[v]
            n_all = sum(1 for x in S.legend if int(x["v"]) == v)
            lookup_values.append(dict(value=v, unit_code=e["code"], unit_name=e["name"], group=S.val_group[v], class_=S.val_class[v],
                                      legend_entries_with_value=n_all, pixels_in_window=int((S.a == v).sum()),
                                      speckle_pixels_in_window=int(((S.a == v) & S.speckle).sum())))
        group_table = []
        for g in sorted(CLASS_OF_GROUP):
            group_table.append(dict(group=g, class_=CLASS_OF_GROUP[g], catalogue_group=(g if g in CATALOGUE_GROUPS else "other")))
        for code, cl in CLASS_OF_MISC_CODE.items():
            group_table.append(dict(group="%s (%s)" % (MISC_NAME[code], code), class_=cl, catalogue_group="water" if code == "WA" else "other"))
        speckle_per_mouth = {str(r.hyriv): dict(reassigned=r.speckle_reassigned_share, filled=r.nodata_filled_share) for r in T.itertuples()}
        definitions = {
            "identity": "hyriv, river_basin_name, sea_r2, set flags (set_a = set_a_pre_g1 of the master table), in_turkiye, complete_basin, "
                        "upland_km2 (master; areas quoted anywhere come from here), mouth coordinates",
            "anchor_rule": "id_exact: lake-edition unit with the HYBAS_L12 id of the mouth reach; id_split: its split parts (id equal after "
                           "dropping the last digit), all reaching one terminal; id_split_multi: split parts reaching several terminals (the "
                           "lowest split id decides; recorded); pip_setC: point in polygon fallback, set C only",
            "raster_area_km2": "sum of WGS84 ellipsoid cell areas of the 15 arc-second mask (gate only; about 0.1 % above the HydroSHEDS "
                               "area convention)",
            "area_ratio": "raster_area_km2 / upland_km2 (gate: within 0.005 of 1 for set A and set B)",
            "reach_recall": "share of the CATCH_SKM of the reaches upstream of the mouth (companion reconstruction reach table) whose midpoints fall in the "
                            "mask (gate at least 0.98)",
            "reach_commission": "share of the in-mask CATCH_SKM from reaches of other rivers, i.e. in-mask reaches not upstream of the mouth "
                                "whose downstream path ends at another outlet of the companion reconstruction box (gate at most 0.03)",
            "reach_commission_raw": "share of the in-mask CATCH_SKM from all reaches not upstream of the mouth (scout definition), including "
                                    "reaches whose downstream path leaves the truncated companion reconstruction box and cannot be assigned to a river",
            "reach_unresolved_share": "share of the in-mask CATCH_SKM from reaches not upstream of the mouth whose path leaves the companion reconstruction box",
            "nodata_filled_share": "share of the catchment area whose DSMW pixel is nodata (0) and takes the nearest valid class",
            "speckle_reassigned_share": "share of the catchment area whose DSMW pixel is speckle (8-connected patch of identical value under "
                                        "25 pixels in the window 22 to 48 E, 33 to 46 N) and takes the nearest valid class",
            "cleaning_flag": "1 when nodata_filled_share + speckle_reassigned_share > 0.15 (flag, not dropped)",
            "c_<class>": "cleaned class area over the catchment raster area (classes D_shallow, D_impeded, dry, other_soil, lake, non_soil; sum 1)",
            "A_soil": "soil_area_km2: area in the classes D_shallow, D_impeded, dry and other_soil (lake and non-soil excluded)",
            "f_D": "SOIL-1, confirmatory: (D_shallow + D_impeded) / A_soil, cleaned classes, ellipsoid cell areas",
            "f_dry": "SOIL-2, exploratory: dry / A_soil (Xerosols, Yermosols, Kastanozems)",
            "f_shallow": "SOIL-3, encoding sensitivity R4: D_shallow / A_soil (Lithosols, Rendzinas, Rankers, rock debris)",
            "f_D_impeded": "D_impeded / A_soil (f_D minus f_shallow; descriptive)",
            "f_other": "other_soil / A_soil (descriptive)",
            "dominant_group": "FAO-74 major group with the largest cleaned area (soil groups only); dominant_share its share of A_soil",
            "<cov>_uncleaned": "sensitivity R5: raw DSMW classes, nodata cells left out of every class",
            "<cov>_reach": "sensitivity R6: each upstream reach of the companion reconstruction box takes the cleaned class at its midpoint, weighted by CATCH_SKM",
            "g_<group>": "cleaned major-group area over the catchment raster area (miscellaneous units by name; sum 1); descriptive only",
            "f_fine_era5": "check variable: area share in ERA5 soil type classes 3 to 5 over classes 1 to 5 (1996 array), each 15 arc-second "
                           "cell in its nearest 0.25 degree cell; era5_valid_share the covered share, era5_changed_2023_share the share in "
                           "cells whose class changes from 2023",
            "slope_mean_deg": "catchment mean slope from GEBCO 2026 (15 arc-second cells, central differences on the ellipsoid, land cells "
                              "elevation >= 0, cell-area weights); empty when the catchment leaves the GEBCO subset (gebco_cover_share < 1)",
            "flags": "facts that do not stop the script (outside Türkiye, overlaps of set C catchments, gate values of set C-only mouths, "
                     "cleaning share, GEBCO coverage, raw commission, companion reconstruction box truncation)",
        }
        meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, script_sha256=sha256_file(os.path.abspath(__file__)), version=VERSION,
                    design_note=DESIGN_NOTE, author_decision="25 September 2026: soil type enters this study as a catchment covariate (FAO/UNESCO DSMW)",
                    status=("PROPOSED defaults of D22 and D23 applied as written in the design note; the author has not yet accepted or amended "
                            "D22 to D26. Response blind: no response table was read."),
                    table=out_table, sha256=sha_table, n_rows=int(len(T)), columns=list(T.columns), definitions=definitions,
                    counts=dict(n_mouths=int(len(T)), set_a=int(T.set_a.sum()), set_b=int(T.set_b.sum()), set_c=int(T.set_c.sum()),
                                set_a_by_sea={k: int(v) for k, v in A_.sea_r2.value_counts().items()},
                                set_a_below_1000_km2=int((A_.upland_km2 < 1000).sum())),
                    lookup=dict(source=LOOKUP_SOURCE, rule="each raster value takes the first legend entry with that value; its major group "
                                "(field grp) is used; miscellaneous units by unit code", classes=CLASS_DEFINITION, group_to_class=group_table,
                                values=lookup_values),
                    speckle=dict(rule="8-connected patch of identical raster value with fewer than %d pixels inside the window %s is speckle; "
                                      "speckle pixels and nodata pixels inside a catchment take the class of the nearest valid pixel (Euclidean "
                                      "distance in pixel space; valid = land or lake and not speckle)" % (SPECKLE_MIN_PX, SPECKLE_WINDOW),
                                 min_patch_pixels=SPECKLE_MIN_PX, window=SPECKLE_WINDOW, planning_box_check=S.box_stats,
                                 flag_share=CLEAN_FLAG_SHARE, per_mouth=speckle_per_mouth),
                    gates=dict(limits=dict(area_rel=GATE_AREA_REL, recall_min=GATE_RECALL_MIN, commission_max=GATE_COMMISSION_MAX,
                                           scope="every set A and set B mouth; no overlap within set A or within set B; set C-only mouths flagged"),
                               summary=gate_summary, overlaps=overlap, all_passed=True),
                    covariate_summaries_by_sea=by_sea,
                    era5_check=dict(spearman_f_D_vs_f_fine_era5_set_a=float(rho_fine.statistic), p=float(rho_fine.pvalue), n=int(A_.f_fine_era5.notna().sum()),
                                    spearman_f_shallow_vs_f_fine_era5_set_a=float(rho_fine_s.statistic),
                                    cells_changed_2023=int(E5["differs_2023"].sum()),
                                    classes="ERA5 slt 1 coarse, 2 medium, 3 medium fine, 4 fine, 5 very fine, 6 organic, 7 tropical organic; 0 sea",
                                    note="ECMWF derives the ERA5 soil type from the texture of the FAO/UNESCO DSMW (reference to verify); an external "
                                         "consistency check of the DSMW classes, not a covariate"),
                    terrain=dict(source=GEBCO, sha256=G["sha"], method="central differences on the WGS84 ellipsoid (meridional radius M and "
                                 "prime vertical radius N), land cells elevation >= 0, cell-area weights over the catchment mask"),
                    inputs=dict(manifest=cp["manifest"], files={r["copy_path"]: dict(sha256=r["sha256_copy"], bytes=r["bytes_copy"]) for r in man_rows},
                                master=dict(path=MASTER, sha256=sha256_file(MASTER)), gebco=dict(path=GEBCO, sha256=G["sha"])),
                    dsmw_tags=S.tags, hydrobasins_prj=B.prj, runtime_s=round(time.time() - t_start, 1),
                    python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__)
        mtext = json.dumps(json_safe(meta), indent=1, ensure_ascii=False)
        for bad in ("\u2013", "\u2014"):
            assert bad not in mtext
        with open(out_table.replace(".csv", "_meta.json"), "x", encoding="utf-8") as f:
            f.write(mtext)
        log("meta written: %s" % out_table.replace(".csv", "_meta.json"))
        log("summary: set A f_D median %.3f (%d of 59 mouths >= 0.05), f_dry median %.3f (%d >= 0.05), f_shallow median %.3f; Spearman f_D vs "
            "f_fine_ERA5 %.3f (n %d)" % (A_.f_D.median(), int((A_.f_D >= 0.05).sum()), A_.f_dry.median(), int((A_.f_dry >= 0.05).sum()),
                                        A_.f_shallow.median(), rho_fine.statistic, int(A_.f_fine_era5.notna().sum())))
        log("=== done in %.1f s; covariate table SHA-256 %s" % (time.time() - t_start, sha_table))
        print("COVARIATE_TABLE_SHA256", sha_table)
        return 0
    except GateFailure as e:
        log("STOPPED: %s" % e)
        return 1


if __name__ == "__main__":
    sys.exit(main())
