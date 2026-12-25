"""64_download_gtsm_surge.py  GTSM-ERA5 daily-maximum storm-surge residual (version 3) from the Copernicus Climate Data Store for the
years before the existing 2006 to 2024 archive, so that the river-mouth compound analysis (this study) can use the MERRA-2 record from
water year 1981 (10 Sep 2026).
Dataset sis-water-level-change-timeseries-cmip6; inputs as listed by the CDS process description (api/retrieve/v1/processes/...):
variable storm_surge_residual, experiment reanalysis, temporal_aggregation daily_maximum, version v3, one request per year with all
12 months. Files keep the naming of the existing archive in <EXTERNAL_ROOT>/Coastal Flooding/gtsm: surge_dmax_YYYY.zip holding 12 monthly
reanalysis_surge_dailymax_YYYY_MM_v3.nc. A year is downloaded as .part and renamed only after the zip passes testzip() and holds 12 netCDF
members of that year; a valid existing zip is skipped, an invalid one is kept as .bad.
Usage: python code/64_download_gtsm_surge.py [--y0 1980] [--y1 2005] [--workers 3]
Credentials come from the user's ~/.cdsapirc through cdsapi; nothing from it is read or printed here.
Moved to Paper2_RiverMouths on 11 Sep 2026; paths updated (backup in code/_prev)."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import os, sys, time, zipfile, argparse, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import cdsapi

ROOT = _P1; P2 = _P2; OUT = P2 + "/data/gtsm"; LOG = P2 + "/logs/64_download_gtsm_surge.log"
DATASET = "sis-water-level-change-timeseries-cmip6"
ap = argparse.ArgumentParser()
ap.add_argument("--y0", type=int, default=1980); ap.add_argument("--y1", type=int, default=2005); ap.add_argument("--workers", type=int, default=3)
A = ap.parse_args(); os.makedirs(OUT, exist_ok=True)
_lock = threading.Lock()


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    with _lock:
        print(line, flush=True)
        with open(LOG, "a", encoding="utf-8") as f: f.write(line + "\n")


def check(path, year):
    """(ok, number of netCDF members): the zip opens, testzip finds no corrupt member, 12 members all of this year."""
    try:
        with zipfile.ZipFile(path) as z:
            names = [n for n in z.namelist() if n.endswith(".nc")]
            bad = z.testzip()
        return len(names) == 12 and bad is None and all(("_%d_" % year) in n for n in names), len(names)
    except Exception:
        return False, 0


def fetch(year):
    dst = "%s/surge_dmax_%d.zip" % (OUT, year)
    if os.path.exists(dst):
        ok, n = check(dst, year)
        if ok: log("%d present and valid (%d members), skipped" % (year, n)); return year, "skipped"
        k = 1
        while os.path.exists("%s.bad%d" % (dst, k)): k += 1
        os.rename(dst, "%s.bad%d" % (dst, k)); log("%d existing zip invalid, kept as %s.bad%d" % (year, os.path.basename(dst), k))
    part = dst + ".part"; t0 = time.time()
    req = {"variable": ["storm_surge_residual"], "experiment": "reanalysis", "temporal_aggregation": ["daily_maximum"],
           "year": [str(year)], "month": ["%02d" % m for m in range(1, 13)], "version": ["v3"]}
    for attempt in range(1, 4):
        try:
            log("%d submitted (attempt %d)" % (year, attempt))
            cdsapi.Client(quiet=True, progress=False).retrieve(DATASET, req, part)
            ok, n = check(part, year)
            if not ok: raise RuntimeError("zip check failed: %d netCDF members" % n)
            os.replace(part, dst)
            log("%d done: %.1f MB, %d members, %.0f s" % (year, os.path.getsize(dst) / 1e6, n, time.time() - t0)); return year, "done"
        except Exception as e:
            log("%d attempt %d failed: %s" % (year, attempt, repr(e)[:300])); time.sleep(60 * attempt)
    return year, "failed"


years = list(range(A.y0, A.y1 + 1))
log("=== start: %s, storm_surge_residual daily_maximum v3, years %d to %d (%d requests), %d workers, output %s" % (DATASET, A.y0, A.y1, len(years), A.workers, OUT))
res = {}
with ThreadPoolExecutor(max_workers=A.workers) as ex:
    for fut in as_completed([ex.submit(fetch, y) for y in years]):
        y, st = fut.result(); res[y] = st
failed = sorted(y for y, s in res.items() if s == "failed")
have = [y for y in years if os.path.exists("%s/surge_dmax_%d.zip" % (OUT, y))]
log("=== done: %d of %d years valid, %.0f MB in %s, failed: %s" % (len(have), len(years), sum(os.path.getsize("%s/surge_dmax_%d.zip" % (OUT, y)) for y in have) / 1e6, OUT, failed or "none"))
sys.exit(1 if failed else 0)
