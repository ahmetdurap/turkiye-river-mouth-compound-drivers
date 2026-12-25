"""67_cache_gtsm_mouth_stations.py  Daily-maximum GTSM storm surge and total water level, 1980 to 2024, at the stations near the river mouths
(this study input; 10 Sep 2026).
Stations: GTSM version 3 stations within --radius-km (default 25 km) of any sea-like outlet of cache/outlets_daily_merra2_v1d3.npz, a
sea-like outlet being a non-endorheic outlet whose nearest GTSM station lies within 50 km (77 outlets, 63 in Türkiye, 379 stations at 25 km
when scoped on 10 Sep 2026). Surge, tide (v1) and total water level (v3) share the same 43,119 stations with identical coordinates, so the
station index is common to all three products.
Sources: surge_dmax_YYYY.zip in data/gtsm (1980 to 2005) and in <EXTERNAL_ROOT>/Coastal Flooding/gtsm (2006 to 2024); twl_dmax_YYYY.zip in
data/gtsm (1980 to 2024); each zip holds 12 monthly netCDF files (variables surge and waterlevel).
Output (never overwritten; a fresh _rN name is used if the file exists): cache/gtsm_mouth_stations_daily_1980_2024.npz with station_index,
lon, lat, dates (datetime64[D]), surge_dmax and twl_dmax (days x stations, float32, m), and per sea-like outlet: hyriv, in_tr, nearest and
second-nearest station index (into the station arrays) and distance in km; meta holds the selection rule and the checks (continuous daily
dates, no duplicates, NaN counts).
Usage: python code/67_cache_gtsm_mouth_stations.py [--radius-km 25]
Moved to Paper2_RiverMouths on 11 Sep 2026; paths updated (backup in code/_prev)."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_DAO = (_os.environ.get("DAO_ROOT") or _P2 + "/external/surge_archive").replace("\\", "/")
import os, sys, json, time, zipfile, tempfile, argparse
import numpy as np, xarray as xr

ROOT = _P1; P2 = _P2; LOG = P2 + "/logs/67_cache_gtsm_mouth_stations.log"
SURGE_DIRS = [(1980, 2005, P2 + "/data/gtsm"), (2006, 2024, _DAO + "/gtsm")]
TWL_DIR = P2 + "/data/gtsm"
ap = argparse.ArgumentParser(); ap.add_argument("--radius-km", type=float, default=25.0); A = ap.parse_args()


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg); print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f: f.write(line + "\n")


def hav(lon1, lat1, lon2, lat2):
    p = np.pi / 180; a = np.sin((lat2 - lat1) * p / 2) ** 2 + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin((lon2 - lon1) * p / 2) ** 2
    return 12742.0 * np.arcsin(np.sqrt(a))


def fresh(path):
    stem, ext = os.path.splitext(path); k = 2
    while os.path.exists(path): path = "%s_r%d%s" % (stem, k, ext); k += 1
    return path


def read_year(zpath, var, idx, tmpdir):
    """Concatenate the 12 monthly files of one yearly zip at the selected stations -> (dates, values)."""
    dates, vals = [], []
    with zipfile.ZipFile(zpath) as z:
        names = sorted(n for n in z.namelist() if n.endswith(".nc"))
        assert len(names) == 12, (zpath, len(names))
        for n in names:
            p = os.path.join(tmpdir, "m.nc"); open(p, "wb").write(z.read(n))
            with xr.open_dataset(p) as ds:
                dates.append(ds.time.values.astype("datetime64[D]")); vals.append(ds[var].isel(stations=idx).values.astype("float32"))
    return np.concatenate(dates), np.concatenate(vals)


log("=== start: radius %.1f km" % A.radius_km)
o = np.load(ROOT + "/cache/outlets_daily_merra2_v1d3.npz", allow_pickle=True)
ox, oy = o["x_dn"].astype(float), o["y_dn"].astype(float); endo = o["endorheic"].astype(bool)
tmp = tempfile.mkdtemp(prefix="gtsm67_")
with zipfile.ZipFile(TWL_DIR + "/twl_dmax_1980.zip") as z:
    first = sorted(n for n in z.namelist() if n.endswith(".nc"))[0]; open(os.path.join(tmp, "c.nc"), "wb").write(z.read(first))
with xr.open_dataset(os.path.join(tmp, "c.nc")) as ds:
    sx = ds["station_x_coordinate"].values.astype(float); sy = ds["station_y_coordinate"].values.astype(float)
D = hav(ox[:, None], oy[:, None], sx[None, :], sy[None, :])
sea = (~endo) & (D.min(1) <= 50.0)
sel = np.unique(np.where(D[sea] <= A.radius_km)[1])
log("outlets %d, sea-like %d (in Türkiye %d), stations within %.0f km: %d" % (len(ox), sea.sum(), (sea & o["in_tr"].astype(bool)).sum(), A.radius_km, sel.size))
Ds = D[sea][:, sel]; order = np.argsort(Ds, axis=1)
near, second = order[:, 0], order[:, 1]
rows = np.arange(Ds.shape[0])

sd, sv, td, tv = [], [], [], []
for y0, y1, d in SURGE_DIRS:
    for y in range(y0, y1 + 1):
        a, b = read_year("%s/surge_dmax_%d.zip" % (d, y), "surge", sel, tmp); sd.append(a); sv.append(b)
    log("surge %d to %d read" % (y0, y1))
for y in range(1980, 2025):
    a, b = read_year("%s/twl_dmax_%d.zip" % (TWL_DIR, y), "waterlevel", sel, tmp); td.append(a); tv.append(b)
log("total water level 1980 to 2024 read")
sd, sv, td, tv = np.concatenate(sd), np.concatenate(sv), np.concatenate(td), np.concatenate(tv)
expect = np.arange(np.datetime64("1980-01-01"), np.datetime64("2025-01-01"), dtype="datetime64[D]")
checks = {"days_expected": int(expect.size), "surge_dates_continuous": bool(sd.size == expect.size and (sd == expect).all()),
          "twl_dates_continuous": bool(td.size == expect.size and (td == expect).all()),
          "surge_nan": int(np.isnan(sv).sum()), "twl_nan": int(np.isnan(tv).sum()),
          "surge_range_m": [float(np.nanmin(sv)), float(np.nanmax(sv))], "twl_range_m": [float(np.nanmin(tv)), float(np.nanmax(tv))]}
log("checks: %s" % json.dumps(checks))
assert checks["surge_dates_continuous"] and checks["twl_dates_continuous"], checks
out = fresh(P2 + "/cache/gtsm_mouth_stations_daily_1980_2024.npz")
meta = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "radius_km": A.radius_km,
        "selection": "GTSM stations within radius of a sea-like outlet (non-endorheic, nearest station within 50 km) of outlets_daily_merra2_v1d3.npz",
        "sources": {"surge": [d for _, _, d in SURGE_DIRS], "twl": TWL_DIR}, "checks": checks}
np.savez_compressed(out, station_index=sel.astype("int32"), lon=sx[sel].astype("float32"), lat=sy[sel].astype("float32"), dates=expect,
                    surge_dmax=sv, twl_dmax=tv, outlet_hyriv=o["hyriv"][sea], outlet_in_tr=o["in_tr"][sea].astype(bool),
                    outlet_nearest=near.astype("int32"), outlet_nearest_km=Ds[rows, near].astype("float32"),
                    outlet_second=second.astype("int32"), outlet_second_km=Ds[rows, second].astype("float32"), meta=json.dumps(meta))
log("=== done: %s (%d days x %d stations, %d sea-like outlets)" % (out, expect.size, sel.size, int(sea.sum())))
