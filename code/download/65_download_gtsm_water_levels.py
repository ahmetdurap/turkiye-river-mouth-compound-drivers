"""65_download_gtsm_water_levels.py  GTSM-ERA5 version 3 total water level and tidal elevation from the Copernicus Climate Data Store,
to go with the storm-surge archive (64_download_gtsm_surge.py plus <EXTERNAL_ROOT>/Coastal Flooding/gtsm) in the river-mouth compound
analysis (this study); 10 Sep 2026, user request "download tides and total water level".
Same dataset (sis-water-level-change-timeseries-cmip6, experiment reanalysis, version v3) and the same file checks as script 64; one request
per variable and year with all 12 months. The variable and aggregation combinations were confirmed against the CDS constraints service
before the run. File names: <prefix>_<agg>_YYYY.zip in data/gtsm, prefix twl (total_water_level), tide (tidal_elevation), msl
(mean_sea_level), surge (storm_surge_residual); agg dmax (daily_maximum). A year is downloaded as .part and renamed only after the zip
passes testzip() and holds 12 netCDF members of that year; a valid existing zip is skipped, an invalid one is kept as .bad<k>.
Usage: python code/65_download_gtsm_water_levels.py [--variables total_water_level tidal_elevation] [--aggregation daily_maximum]
       [--y0 1980] [--y1 2024] [--workers 4]
Credentials come from the user's ~/.cdsapirc through cdsapi; nothing from it is read or printed here.
Moved to Paper2_RiverMouths on 11 Sep 2026; paths updated (backup in code/_prev)."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import os, sys, time, zipfile, argparse, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import cdsapi

ROOT = _P1; P2 = _P2; OUT = P2 + "/data/gtsm"; LOG = P2 + "/logs/65_download_gtsm_water_levels.log"
DATASET = "sis-water-level-change-timeseries-cmip6"
PREFIX = {"total_water_level": "twl", "tidal_elevation": "tide", "mean_sea_level": "msl", "storm_surge_residual": "surge"}
AGG = {"daily_maximum": "dmax", "hourly": "hourly", "10_min": "10min"}
ap = argparse.ArgumentParser()
ap.add_argument("--variables", nargs="+", default=["total_water_level", "tidal_elevation"], choices=sorted(PREFIX))
ap.add_argument("--aggregation", default="daily_maximum", choices=sorted(AGG))
ap.add_argument("--y0", type=int, default=1980); ap.add_argument("--y1", type=int, default=2024); ap.add_argument("--workers", type=int, default=4)
A = ap.parse_args(); os.makedirs(OUT, exist_ok=True)
_lock = threading.Lock()


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    with _lock:
        print(line, flush=True)
        with open(LOG, "a", encoding="utf-8") as f: f.write(line + "\n")


def target(var, year): return "%s/%s_%s_%d.zip" % (OUT, PREFIX[var], AGG[A.aggregation], year)


def check(path, year):
    """(ok, number of netCDF members): the zip opens, testzip finds no corrupt member, 12 members all of this year."""
    try:
        with zipfile.ZipFile(path) as z:
            names = [n for n in z.namelist() if n.endswith(".nc")]
            bad = z.testzip()
        return len(names) == 12 and bad is None and all(("_%d_" % year) in n for n in names), len(names)
    except Exception:
        return False, 0


def fetch(var, year):
    dst = target(var, year); tag = "%s %d" % (PREFIX[var], year)
    if os.path.exists(dst):
        ok, n = check(dst, year)
        if ok: log("%s present and valid (%d members), skipped" % (tag, n)); return var, year, "skipped"
        k = 1
        while os.path.exists("%s.bad%d" % (dst, k)): k += 1
        os.rename(dst, "%s.bad%d" % (dst, k)); log("%s existing zip invalid, kept as %s.bad%d" % (tag, os.path.basename(dst), k))
    part = dst + ".part"; t0 = time.time()
    req = {"variable": [var], "experiment": "reanalysis", "temporal_aggregation": [A.aggregation],
           "year": [str(year)], "month": ["%02d" % m for m in range(1, 13)], "version": ["v3"]}
    for attempt in range(1, 4):
        try:
            log("%s submitted (attempt %d)" % (tag, attempt))
            cdsapi.Client(quiet=True, progress=False).retrieve(DATASET, req, part)
            ok, n = check(part, year)
            if not ok: raise RuntimeError("zip check failed: %d netCDF members" % n)
            os.replace(part, dst)
            log("%s done: %.1f MB, %d members, %.0f s" % (tag, os.path.getsize(dst) / 1e6, n, time.time() - t0)); return var, year, "done"
        except Exception as e:
            log("%s attempt %d failed: %s" % (tag, attempt, repr(e)[:300])); time.sleep(60 * attempt)
    return var, year, "failed"


years = list(range(A.y0, A.y1 + 1)); jobs = [(v, y) for v in A.variables for y in years]
log("=== start: %s, %s %s v3, years %d to %d (%d requests), %d workers, output %s" % (DATASET, "+".join(A.variables), A.aggregation, A.y0, A.y1, len(jobs), A.workers, OUT))
res = {}
with ThreadPoolExecutor(max_workers=A.workers) as ex:
    for fut in as_completed([ex.submit(fetch, v, y) for v, y in jobs]):
        v, y, st = fut.result(); res[(v, y)] = st
failed = sorted("%s %d" % (PREFIX[v], y) for (v, y), s in res.items() if s == "failed")
have = [(v, y) for v, y in jobs if os.path.exists(target(v, y))]
log("=== done: %d of %d files valid, %.0f MB in %s, failed: %s" % (len(have), len(jobs), sum(os.path.getsize(target(v, y)) for v, y in have) / 1e6, OUT, failed or "none"))
sys.exit(1 if failed else 0)
