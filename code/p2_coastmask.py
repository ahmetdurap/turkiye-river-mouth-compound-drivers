"""p2_coastmask.py  Land mask and coastline loader of this study, reading the two inputs named by code/p2_config.py.

Purpose
  Adapted copy of <M2L_ROOT>/coastmask.py (SHA-256 of the original in data/landmask/MANIFEST.csv), approved by the author on
  11 September 2026 (G1 decisions, land-mask copy). The mask rule and the arithmetic are unchanged:
    land = EMODnet elevation >= 0      inside the EMODnet tile  (24.9 to 43.0 E, 33.85 to 47.2 N)
    land = GEBCO   elevation >= 0      elsewhere (Azov north of 47.2 N, east of 43 E, west of 24.9 E)
  delivered on the GEBCO 15 arcsec grid, full resolution, no smoothing filter (the Bosphorus closes under any filter). Coastline = 0.5
  contour of the mask, fragments below 15 km dropped.
  Adaptations, nothing else:
    1. The GEBCO_2026 subset and the EMODnet DTM 230 m mosaic are read from the paths registered in p2_config (house rule: paths come from
       one configuration file), not from names built inside this module. p2_config.landmask_paths(source) resolves them: source
       "original" (default, p2_config.LANDMASK_SOURCE_DEFAULT) gives the two files that MERRA2_LND/coastmask.py reads, source "copy" the
       byte copies in data/landmask. The two are byte-identical (data/landmask/MANIFEST.csv), so the mask does not depend on the source.
    2. No cache is written next to the module. load_mask builds the mask unless cache_path is given: an existing cache file with the same
       bbox key is read, a missing one is written once, and an existing file is never overwritten.
    3. The GEBCO dataset is opened in a with block (closed after reading); values and dtypes are as in the original.

Inputs (read only; paths from p2_config)
  COASTMASK_GEBCO_NC / COASTMASK_GEBCO_NC_COPY        GEBCO_2026 subset (elevation, lat, lon)
  COASTMASK_EMODNET_TIF / COASTMASK_EMODNET_TIF_COPY  EMODnet DTM 230 m mosaic (float32, EPSG:4326)

Outputs
  None, unless load_mask(..., cache_path=...) names a new cache file.

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2_config as C
  from p2_coastmask import load_mask, coast_segments, check_straits
  glat, glon, land = load_mask(C.COASTMASK_BBOX)                  # or load_mask(C.COASTMASK_BBOX, source="copy")

Created 11 September 2026 (G1 decisions round); verified against the original module by code/78_p2_landmask_copy.py.
Revised 11 September 2026 (G1 re-check fixes; previous version code/_prev/p2_coastmask_pre_g1recheck_2026-09-11.py): both input paths come
from p2_config through landmask_paths(), with the source argument; the default source is the registered originals, so the byte copies in
data/landmask are the archive. Rechecked in data/landmask/landmask_checks_v2.json: both sources give the land mask of the original module
and of its cache for the this study box. The default-mode check of script 78, "p2_coastmask reads the copies in data/landmask", describes the
state before this revision and is superseded by that file.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys
from pathlib import Path

import numpy as np
import xarray as xr

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here if os.path.basename(_here) == "code" else _P2 + "/code")
import p2_config as C  # noqa: E402

LANDMASK_DIR = Path(C.LANDMASK_DIR)                                    # archive folder of the byte copies
SOURCE_DEFAULT = C.LANDMASK_SOURCE_DEFAULT
GEBCO_ORIGINAL, EMODNET_ORIGINAL = Path(C.COASTMASK_GEBCO_NC), Path(C.COASTMASK_EMODNET_TIF)
GEBCO_COPY, EMODNET_COPY = Path(C.COASTMASK_GEBCO_NC_COPY), Path(C.COASTMASK_EMODNET_TIF_COPY)
GEBCO, EMODNET = Path(C.landmask_paths()[1]), Path(C.landmask_paths()[2])   # files of the default source


def inputs(source=None):
    """(source, gebco_nc, emodnet_tif) as Path objects, from the p2_config registry (source 'original' by default, or 'copy')."""
    s, g_nc, e_tif = C.landmask_paths(source)
    return s, Path(g_nc), Path(e_tif)


def load_mask(bbox, cache_path=None, source=None):
    """Return (glat, glon, land[bool, lat x lon]) on the GEBCO grid clipped to bbox, built from the inputs of the given source."""
    key = "{west}_{east}_{south}_{north}".format(**bbox)
    if cache_path is not None and Path(cache_path).exists():
        z = np.load(cache_path, allow_pickle=True)
        if str(z["key"]) == key:
            return z["glat"], z["glon"], z["land"]
        raise ValueError("cache %s holds key %s, not %s (never overwritten)" % (cache_path, str(z["key"]), key))
    _, gebco_nc, emodnet_tif = inputs(source)
    with xr.open_dataset(gebco_nc) as g:
        glat, glon = g.lat.values, g.lon.values
        sl = (glat >= bbox["south"]) & (glat <= bbox["north"]); so = (glon >= bbox["west"]) & (glon <= bbox["east"])
        glat, glon = glat[sl], glon[so]
        land = g.elevation.values[np.ix_(sl, so)] >= 0
    # EMODnet override where available
    import rasterio
    with rasterio.open(emodnet_tif) as r:
        b = r.bounds
        x0, x1 = max(bbox["west"], b.left), min(bbox["east"], b.right)
        y0, y1 = max(bbox["south"], b.bottom), min(bbox["north"], b.top)
        if x1 > x0 and y1 > y0:
            w = r.window(x0, y0, x1, y1)
            a = r.read(1, window=w)
            tr = r.window_transform(w)
            eland = a >= 0
            jj = np.where((glat >= y0) & (glat <= y1))[0]; ii = np.where((glon >= x0) & (glon <= x1))[0]
            rows = np.clip(((tr.f - glat[jj]) / -tr.e).astype(int), 0, a.shape[0] - 1)     # tr.e is negative (north-up)
            cols = np.clip(((glon[ii] - tr.c) / tr.a).astype(int), 0, a.shape[1] - 1)
            land[np.ix_(jj, ii)] = eland[np.ix_(rows, cols)]
    if cache_path is not None:
        assert not Path(cache_path).exists(), "never overwrite %s" % cache_path
        np.savez_compressed(cache_path, key=key, glat=glat, glon=glon, land=land)
    return glat, glon, land


def coast_segments(land, glat, glon, min_km=15):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    f0, a0 = plt.subplots(); cs = a0.contour(glon, glat, land.astype(float), levels=[0.5]); plt.close(f0)
    out = []
    for p in cs.get_paths():
        for poly in p.to_polygons(closed_only=False):
            v = np.asarray(poly)
            if len(v) < 3:
                continue
            dx = np.diff(v[:, 0]) * 111.32 * np.cos(np.deg2rad(v[:-1, 1].mean())); dy = np.diff(v[:, 1]) * 111.32
            if np.hypot(dx, dy).sum() >= min_km:
                out.append(v)
    return out


def check_straits(land, glat, glon):
    """Assert the Bosphorus and Dardanelles are open (sea pixels on E-W transects)."""
    for name, la, lo0, lo1 in [("Bosphorus N", 41.20, 29.05, 29.15), ("Bosphorus mid", 41.08, 29.02, 29.10),
                               ("Bosphorus S", 41.00, 28.98, 29.06), ("Dardanelles", 40.20, 26.35, 26.50)]:
        j = np.abs(glat - la).argmin(); i0, i1 = np.searchsorted(glon, [lo0, lo1])
        n = int((~land[j, i0:i1]).sum())
        assert n > 0, f"{name} closed in land mask"
    return True
