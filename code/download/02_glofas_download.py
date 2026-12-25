# -*- coding: utf-8 -*-
"""
02_glofas_download.py
GloFAS-ERA5 v4.0 historical river discharge benchmark (CDS dataset
"cems-glofas-historical") for the Turkiye box N42.5 W25.0 S35.5 E45.5.

One request per year 1979..2025 (all months, all days), saved as
data/glofas/glofas_v4_YYYY.nc.  Safe to re-run: existing files larger than
1 MB are skipped.  If a year fails with product_type "consolidated", it is
retried with "intermediate" (recent months are only available as
intermediate).

NOTES (Sept 2026):
- The dataset is served by the Early Warning Data Store
  (https://ewds.climate.copernicus.eu), NOT the CDS: the CDS URL answers
  "dataset cems-glofas-historical not found".  The same ECMWF key works.
- Before the first run the user must log in to EWDS and accept, on the
  dataset Download tab, the "Terms of use of the CEMS Early Warning Data
  Store" and the "CEMS-FLOODS datasets licence"; otherwise the API answers
  403 "user didn't accept all required site policies".
- Request keys per EWDS form/constraints: system_version version_4_0
  (still served, labelled Operational; version_5_0 is Pre-operational),
  timespan time_mean, variable average_river_discharge_in_the_last_24_hours,
  year/month/day.  v4.0 consolidated covers 1979-2025 completely.

Usage (system python):
    python 02_glofas_download.py --test        # one-month test request only
    python 02_glofas_download.py               # test request, then full loop
    python 02_glofas_download.py --no-test     # full loop, skip the test
    python 02_glofas_download.py --inspect FILE  # describe a downloaded file
    optional: --start 1979 --end 2025
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import os
import sys
import time
import argparse
import datetime

OUT_DIR = _P1 + "/data/glofas"
LOG_DIR = _P1 + "/logs"
LOG = os.path.join(LOG_DIR, "glofas_download.log")

DATASET = "cems-glofas-historical"
SYSTEM_VERSION = "version_4_0"          # 0.05 deg grid, matches uparea_glofas_v4_0.nc
VARIABLE = "average_river_discharge_in_the_last_24_hours"

# CEMS datasets live on the Early Warning Data Store, not on the CDS.
# The ECMWF personal access token in ~/.cdsapirc is valid for both stores,
# but the API URL differs (the CDS answers "dataset not found").
EWDS_URL = "https://ewds.climate.copernicus.eu/api"


def make_client():
    """cdsapi client pointed at EWDS, key taken from ~/.cdsapirc (or env)."""
    import cdsapi
    url = os.environ.get("EWDS_URL", EWDS_URL)
    key = os.environ.get("CDSAPI_KEY")
    if not key:
        rc = os.path.join(os.path.expanduser("~"), ".cdsapirc")
        with open(rc, encoding="utf-8") as f:
            for line in f:
                if line.strip().lower().startswith("key:"):
                    key = line.split(":", 1)[1].strip()
    if not key:
        raise RuntimeError("no API key found in ~/.cdsapirc or CDSAPI_KEY")
    return cdsapi.Client(url=url, key=key)
YEARS = list(range(1979, 2026))

# N, W, S, E - same box as reaches_tr_bbox.npz
AREA = [42.5, 25.0, 35.5, 45.5]

MONTHS = [f"{m:02d}" for m in range(1, 13)]
DAYS = [f"{d:02d}" for d in range(1, 32)]
MIN_BYTES = 1_000_000

LICENCE_HINTS = ("licence", "license", "terms")


def log(msg):
    stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    os.makedirs(LOG_DIR, exist_ok=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def build_request(year, product_type, months=None, days=None):
    # Keys follow the EWDS form (form.json / constraints.json, Sept 2026):
    # year/month/day (not hyear/hmonth/hday), variable
    # average_river_discharge_in_the_last_24_hours, timespan time_mean.
    return {
        "system_version": [SYSTEM_VERSION],
        "hydrological_model": ["lisflood"],
        "product_type": [product_type],
        "timespan": ["time_mean"],
        "variable": [VARIABLE],
        "year": [str(year)],
        "month": months if months is not None else MONTHS,
        "day": days if days is not None else DAYS,
        "area": AREA,
        "data_format": "netcdf",
        "download_format": "unarchived",
    }


def describe(path):
    """Return a short multi-line description of a netCDF file (or an error)."""
    import netCDF4
    import numpy as np

    lines = []
    with open(path, "rb") as f:
        magic = f.read(4)
    if magic[:2] == b"PK":
        return f"{path}: is a ZIP archive, not netCDF (magic {magic!r})"
    try:
        ds = netCDF4.Dataset(path)
    except Exception as exc:
        return f"{path}: cannot open with netCDF4: {exc}"
    try:
        lines.append(f"file: {path} ({os.path.getsize(path) / 1e6:.1f} MB)")
        lines.append("dims: " + ", ".join(f"{k}={len(v)}" for k, v in ds.dimensions.items()))
        for name, var in ds.variables.items():
            attrs = {a: var.getncattr(a) for a in var.ncattrs()
                     if a in ("units", "long_name", "standard_name", "_FillValue", "missing_value")}
            lines.append(f"var {name}: dims={var.dimensions} dtype={var.dtype} shape={var.shape} {attrs}")
        for cname in ("latitude", "lat", "y"):
            if cname in ds.variables:
                c = ds.variables[cname][:]
                lines.append(f"{cname}: n={c.size} first={float(c[0]):.4f} last={float(c[-1]):.4f} "
                             f"step={float(c[1] - c[0]) if c.size > 1 else float('nan'):.4f}")
                break
        for cname in ("longitude", "lon", "x"):
            if cname in ds.variables:
                c = ds.variables[cname][:]
                lines.append(f"{cname}: n={c.size} first={float(c[0]):.4f} last={float(c[-1]):.4f} "
                             f"step={float(c[1] - c[0]) if c.size > 1 else float('nan'):.4f}")
                break
        for tname in ("valid_time", "time"):
            if tname in ds.variables:
                tv = ds.variables[tname]
                units = getattr(tv, "units", "")
                cal = getattr(tv, "calendar", "standard")
                t = tv[:]
                try:
                    dts = netCDF4.num2date(t, units, cal)
                    lines.append(f"{tname}: n={t.size} units='{units}' first={dts[0]} last={dts[-1]}")
                except Exception:
                    lines.append(f"{tname}: n={t.size} units='{units}' raw first={t[0]} last={t[-1]}")
                break
        # discharge variable summary
        for vname in ("dis24", "dis06", "rivo"):
            if vname in ds.variables:
                v = ds.variables[vname]
                idx = tuple(0 if d in ("time", "valid_time") else slice(None) for d in v.dimensions)
                arr = np.ma.filled(v[idx].astype("float32"), np.nan)
                ok = np.isfinite(arr)
                lines.append(f"{vname}[first step]: finite={ok.sum()}/{arr.size} "
                             f"min={np.nanmin(arr):.3f} max={np.nanmax(arr):.1f} "
                             f"mean={np.nanmean(arr):.3f} units={getattr(v, 'units', '')}")
                break
    finally:
        ds.close()
    return "\n".join(lines)


def is_licence_error(exc):
    text = str(exc).lower()
    return any(h in text for h in LICENCE_HINTS) and ("accept" in text or "required" in text)


def retrieve(client, request, target, label):
    """Run one retrieve; returns (ok, exc)."""
    t0 = time.time()
    log(f"{label}: submitting request {request['system_version']} {request['product_type']} "
        f"year={request['year']} months={len(request['month'])} days={len(request['day'])}")
    try:
        client.retrieve(DATASET, request, target)
    except Exception as exc:
        log(f"{label}: FAILED after {time.time() - t0:.0f} s: {exc}")
        if os.path.exists(target):
            try:
                os.remove(target)
            except OSError:
                pass
        return False, exc
    mb = os.path.getsize(target) / 1e6
    log(f"{label}: done, {mb:.1f} MB in {time.time() - t0:.0f} s")
    return True, None


def run_test(client):
    """Single small request: January 2010, consolidated. Returns True on success."""
    target = os.path.join(OUT_DIR, "glofas_v4_test_2010_01.nc")
    if os.path.exists(target) and os.path.getsize(target) > 100_000:
        log(f"TEST: {target} already exists ({os.path.getsize(target) / 1e6:.1f} MB), reusing")
        log("TEST file description:\n" + describe(target))
        return True
    req = build_request(2010, "consolidated", months=["01"])
    ok, exc = retrieve(client, req, target, "TEST 2010-01")
    if not ok:
        if is_licence_error(exc):
            log("TEST: LICENCE NOT ACCEPTED - log in at https://ewds.climate.copernicus.eu , open "
                "https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=download , "
                "accept the required licences at the bottom of the Download tab (Terms of use of the "
                "CEMS Early Warning Data Store + CEMS-FLOODS datasets licence), then re-run.")
        else:
            log("TEST: request rejected - check parameters. Exact error above.")
        return False
    log("TEST file description:\n" + describe(target))
    return True


def download_year(client, year):
    target = os.path.join(OUT_DIR, f"glofas_v4_{year}.nc")
    if os.path.exists(target) and os.path.getsize(target) > MIN_BYTES:
        log(f"{year}: exists ({os.path.getsize(target) / 1e6:.1f} MB), skipping")
        return True
    ok, exc = retrieve(client, build_request(year, "consolidated"), target, f"{year}")
    if not ok:
        if is_licence_error(exc):
            log(f"{year}: licence error - stopping loop")
            raise RuntimeError("licence not accepted")
        log(f"{year}: retrying with product_type=intermediate")
        ok, exc = retrieve(client, build_request(year, "intermediate"), target, f"{year} intermediate")
    if ok:
        desc = describe(target)
        log(f"{year}: " + desc.replace("\n", " | "))
        # for the most recent year, consolidated may stop mid-year: fetch the
        # intermediate product as a complementary file (best effort)
        if year == YEARS[-1]:
            ntime = None
            for line in desc.split("\n"):
                if line.startswith(("valid_time", "time")) and " n=" in line:
                    try:
                        ntime = int(line.split(" n=")[1].split()[0])
                    except ValueError:
                        ntime = None
            if ntime is not None and ntime < 360:
                comp = os.path.join(OUT_DIR, f"glofas_v4_{year}_intermediate.nc")
                if not (os.path.exists(comp) and os.path.getsize(comp) > MIN_BYTES):
                    log(f"{year}: consolidated has only {ntime} days, fetching intermediate complement")
                    retrieve(client, build_request(year, "intermediate"), comp,
                             f"{year} intermediate complement")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true", help="run only the one-month test request")
    ap.add_argument("--no-test", action="store_true", help="skip the test request")
    ap.add_argument("--inspect", metavar="FILE", help="describe a netCDF file and exit")
    ap.add_argument("--start", type=int, default=YEARS[0])
    ap.add_argument("--end", type=int, default=YEARS[-1])
    args = ap.parse_args()

    if args.inspect:
        print(describe(args.inspect))
        return

    os.makedirs(OUT_DIR, exist_ok=True)
    client = make_client()
    log(f"=== start: dataset={DATASET} url={client.url} years={args.start}-{args.end} area={AREA} "
        f"test={'only' if args.test else ('skip' if args.no_test else 'first')} ===")

    if not args.no_test:
        if not run_test(client):
            log("TEST FAILED - not starting the yearly loop")
            sys.exit(2)
        if args.test:
            log("TEST OK")
            return

    failed = []
    years = [y for y in YEARS if args.start <= y <= args.end]
    for year in years:
        try:
            ok = download_year(client, year)
        except RuntimeError as exc:
            log(f"stopping: {exc}")
            failed.append(year)
            break
        except Exception as exc:  # anything unexpected (network, netCDF)
            log(f"{year}: unexpected error: {exc}")
            ok = False
        if not ok:
            failed.append(year)

    done = sorted(int(f[10:14]) for f in os.listdir(OUT_DIR)
                  if f.startswith("glofas_v4_") and f[10:14].isdigit() and f.endswith(".nc")
                  and "_intermediate" not in f and os.path.getsize(os.path.join(OUT_DIR, f)) > MIN_BYTES)
    log(f"years on disk (> 1 MB): {len(done)} -> {done[0] if done else None}..{done[-1] if done else None}")
    if failed:
        log(f"finished with failures: {failed} (re-run the script to retry)")
        sys.exit(1)
    log("all years complete")


if __name__ == "__main__":
    main()
