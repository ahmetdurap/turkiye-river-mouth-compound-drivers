"""66_download_gtsm_tides_10min.py  GTSM 10-minute tidal elevation for one year, month by month, as input to a harmonic analysis that
predicts the daily maximum tide at the river-mouth stations for 1980 to 2024 (this study); 10 Sep 2026, user choice "one year of 10-minute
tides plus harmonics". The CDS offers tides only in this form: dataset sis-water-level-change-timeseries-cmip6, variable tidal_elevation,
experiment historical (1950 to 2014) or future (2015 to 2050), temporal_aggregation 10_min, version v1, no model (checked with the CDS
constraints service on 10 Sep 2026).
One request per month; files tide_10min_YYYY_MM.zip in data/gtsm/tide_10min. A month is downloaded as .part and renamed only after the zip
passes testzip() and holds at least one netCDF member; a valid existing zip is skipped, an invalid one is kept as .bad<k>.
The first month is fetched alone and the size of the whole request is projected from it; if the projection exceeds --max-gb (default 10 GB,
the "few GB" the user approved) the script stops before the other months. --test stops after the first month in any case.
Usage: python code/66_download_gtsm_tides_10min.py --year 2014 [--experiment historical] [--months 1-12] [--max-gb 10] [--test] [--workers 3]
Credentials come from the user's ~/.cdsapirc through cdsapi; nothing from it is read or printed here.
Moved to Paper2_RiverMouths on 11 Sep 2026; paths updated (backup in code/_prev)."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import os, sys, time, zipfile, argparse, threading
from concurrent.futures import ThreadPoolExecutor, as_completed
import cdsapi

ROOT = _P1; P2 = _P2; OUT = P2 + "/data/gtsm/tide_10min"; LOG = P2 + "/logs/66_download_gtsm_tides.log"
DATASET = "sis-water-level-change-timeseries-cmip6"
ap = argparse.ArgumentParser()
ap.add_argument("--year", type=int, required=True); ap.add_argument("--experiment", default="historical", choices=["historical", "future"])
ap.add_argument("--months", default="1-12"); ap.add_argument("--max-gb", type=float, default=10.0)
ap.add_argument("--test", action="store_true"); ap.add_argument("--workers", type=int, default=3)
A = ap.parse_args(); os.makedirs(OUT, exist_ok=True)
a_, _, b_ = A.months.partition("-"); MONTHS = list(range(int(a_), int(b_ or a_) + 1))
_lock = threading.Lock()


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    with _lock:
        print(line, flush=True)
        with open(LOG, "a", encoding="utf-8") as f: f.write(line + "\n")


def target(m): return "%s/tide_10min_%d_%02d.zip" % (OUT, A.year, m)


def check(path):
    """(ok, netCDF member names): the zip opens, testzip finds no corrupt member, at least one netCDF member."""
    try:
        with zipfile.ZipFile(path) as z:
            names = [n for n in z.namelist() if n.endswith(".nc")]
            bad = z.testzip()
        return len(names) >= 1 and bad is None, names
    except Exception:
        return False, []


def fetch(m):
    dst = target(m); tag = "tide %d-%02d" % (A.year, m)
    if os.path.exists(dst):
        ok, names = check(dst)
        if ok: log("%s present and valid (%s), skipped" % (tag, ", ".join(names))); return m, "skipped"
        k = 1
        while os.path.exists("%s.bad%d" % (dst, k)): k += 1
        os.rename(dst, "%s.bad%d" % (dst, k)); log("%s existing zip invalid, kept as .bad%d" % (tag, k))
    part = dst + ".part"; t0 = time.time()
    req = {"variable": ["tidal_elevation"], "experiment": A.experiment, "temporal_aggregation": ["10_min"],
           "year": [str(A.year)], "month": ["%02d" % m], "version": ["v1"]}
    for attempt in range(1, 4):
        try:
            log("%s submitted (attempt %d)" % (tag, attempt))
            cdsapi.Client(quiet=True, progress=False).retrieve(DATASET, req, part)
            ok, names = check(part)
            if not ok: raise RuntimeError("zip check failed: members %s" % names)
            os.replace(part, dst)
            log("%s done: %.1f MB, members %s, %.0f s" % (tag, os.path.getsize(dst) / 1e6, ", ".join(names), time.time() - t0)); return m, "done"
        except Exception as e:
            log("%s attempt %d failed: %s" % (tag, attempt, repr(e)[:300])); time.sleep(60 * attempt)
    return m, "failed"


log("=== start: %s tidal_elevation 10_min v1 %s, year %d, months %s, limit %.1f GB%s, output %s" % (DATASET, A.experiment, A.year, A.months, A.max_gb, ", test" if A.test else "", OUT))
first = MONTHS[0]; _, st = fetch(first)
if st == "failed": log("=== stopped: first month failed"); sys.exit(1)
mb = os.path.getsize(target(first)) / 1e6; proj = mb * len(MONTHS) / 1e3
log("=== size check: month %02d is %.1f MB; projected %.1f GB for %d months (limit %.1f GB)" % (first, mb, proj, len(MONTHS), A.max_gb))
if A.test: log("=== test run: stopping after the first month"); sys.exit(0)
if proj > A.max_gb: log("=== stopped: projection %.1f GB exceeds the approved limit %.1f GB; ask the user before continuing" % (proj, A.max_gb)); sys.exit(3)
res = {first: st}
with ThreadPoolExecutor(max_workers=A.workers) as ex:
    for fut in as_completed([ex.submit(fetch, m) for m in MONTHS[1:]]):
        m, s = fut.result(); res[m] = s
failed = sorted(m for m, s in res.items() if s == "failed")
have = [m for m in MONTHS if os.path.exists(target(m))]
log("=== done: %d of %d months valid, %.2f GB in %s, failed months: %s" % (len(have), len(MONTHS), sum(os.path.getsize(target(m)) for m in have) / 1e9, OUT, failed or "none"))
sys.exit(1 if failed else 0)
