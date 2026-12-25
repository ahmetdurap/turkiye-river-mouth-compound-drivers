"""Build the daily ERA5 SURFACE RUNOFF cache (and evaporation if present) for the river-flood model.

Source : yearly ERA5 hourly GRIB zips  "<EXTERNAL_ROOT>/30 years/*.zip"  (each holds data.grib,
         0.25 deg, 23.375-45.625E / 33.875-47.875N = 89 x 56 grid).  shortName "sro" (paramId 8, hourly accumulation, m).
Output : <P1_ROOT>/cache/era5_sro/era5_sro_daily_YYYY.npz
         keys: sro   float32 [day, lat, lon]  mm/day  (sum of the 24 hourly accumulations; the accumulation valid at
                     time t is assigned to the day of t - 1 h, exactly as in the tp cache of catalogue)
               e     float32 [day, lat, lon]  mm/day  evaporation, sign as in ERA5 (negative = evaporation), if present
               dates ISO strings, lat, lon, slt (ERA5 soil type, 0 = water -> land mask), hours_per_day int16 [day]
Logic reproduced from ".../catalogue/code/00_era5_daily_tp.py":
  - dedupe duplicated messages by (shortName, valid time): keep the FIRST occurrence (2013 zip has 521 duplicates)
  - skip the GEBCO zip; skip any file whose sro/e/tp grid is not 56 rows x 89 columns (the f478b1 2024-26 file is 54 x 84)
  - if the same year appears in two zips of the right grid, merge by date (keep the first)
  - resume-safe: a manifest (manifest.json) records the zips already processed; years already cached are merged, not redone
  - memory: hourly fields are accumulated straight into daily arrays (float64 accumulators, ~15 MB/yr), never stored hourly
Run:  python "<P1_ROOT>/code/00_era5_daily_sro.py"     (log: logs/era5_sro.log)
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_ERA5 = (_os.environ.get("ERA5_GRIB_DIR") or _P2 + "/external/era5_grib").replace("\\", "/")
_ECC = (_os.environ.get("ECCODES_HOME") or _P2 + "/external/eccodes").replace("\\", "/")
import os, sys, json, glob, zipfile, datetime as dt, time, gc
os.environ["ECCODES_HOME"] = _ECC
import numpy as np
import eccodes as ec

SRC = _ERA5
ROOT = _P1
OUT = ROOT + "/cache/era5_sro"
TMP = ROOT + "/cache/tmp"
LOG = ROOT + "/logs/era5_sro.log"
MANIFEST = OUT + "/manifest.json"
NY, NX = 56, 89                      # required grid (rows, cols)
WANT = ("sro", "e")                  # accumulated fields to cache (sro mandatory, e optional)
GRIDCHECK = ("sro", "e", "tp")       # any of these on a wrong grid -> skip the file
for d in (OUT, TMP, os.path.dirname(LOG)):
    os.makedirs(d, exist_ok=True)


def log(m):
    line = f"{dt.datetime.now():%Y-%m-%d %H:%M:%S} {m}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def valid_time(h):
    d = ec.codes_get(h, "dataDate"); t = ec.codes_get(h, "dataTime")
    step = ec.codes_get(h, "step") if ec.codes_is_defined(h, "step") else 0
    return dt.datetime.strptime(f"{d}{t:04d}", "%Y%m%d%H%M") + dt.timedelta(hours=int(step))


def load_manifest():
    if os.path.exists(MANIFEST):
        with open(MANIFEST, encoding="utf-8") as f:
            return json.load(f)
    return {}


def save_manifest(man):
    with open(MANIFEST, "w", encoding="utf-8") as f:
        json.dump(man, f, indent=1)


def peek(zpath, member, nbytes=40 << 20, nmsg=800):
    """Stream the first `nbytes` of the grib member and inspect up to `nmsg` messages.
    Returns (first valid year, grid_ok or None if no sro/e/tp seen)."""
    tmp = TMP + "/era5_sro_peek_" + os.path.basename(zpath)[:8] + ".grib"
    with zipfile.ZipFile(zpath) as zz, zz.open(member) as src, open(tmp, "wb") as dst:
        dst.write(src.read(nbytes))
    year = None; grid_ok = None; n = 0
    try:
        f = open(tmp, "rb")
        try:
            while n < nmsg:
                try:
                    h = ec.codes_grib_new_from_file(f)
                except Exception:
                    break                      # truncated last message of the partial file
                if h is None:
                    break
                try:
                    if year is None:
                        year = valid_time(h).year
                    sn = ec.codes_get(h, "shortName")
                    if sn in GRIDCHECK and grid_ok is None:
                        grid_ok = (ec.codes_get(h, "Nj") == NY and ec.codes_get(h, "Ni") == NX)
                        if not grid_ok:
                            log(f"    grid of {sn}: Nj={ec.codes_get(h, 'Nj')} Ni={ec.codes_get(h, 'Ni')}")
                finally:
                    ec.codes_release(h)
                n += 1
        finally:
            f.close()
            del f                              # CFFI keeps a dup'ed FILE* alive while the Python object exists
            gc.collect()
    finally:
        try: os.remove(tmp)
        except OSError as ex: log(f"    could not remove peek temp {tmp}: {ex}")
    return year, grid_ok


def extract(zpath, member):
    tmp = TMP + "/era5_sro_" + os.path.basename(zpath)[:8] + ".grib"
    t0 = time.time()
    with zipfile.ZipFile(zpath) as zz, zz.open(member) as src, open(tmp, "wb") as dst:
        while True:
            b = src.read(1 << 24)
            if not b: break
            dst.write(b)
    log(f"    extracted {os.path.getsize(tmp)/1e6:.0f} MB in {time.time()-t0:.0f} s")
    return tmp


def scan(grib_path):
    """Accumulate sro / e hourly accumulations into daily arrays (keyed by the day of valid time - 1 h).
    Returns dict(field -> {date: float64 array}), set of valid-time dates, lat, lon, slt, stats."""
    daily = {k: {} for k in WANT}
    hours = {k: {} for k in WANT}
    seen = {k: {} for k in WANT}         # (field, valid time) -> sum of values, for duplicate detection
    valid_dates = set()
    lat = lon = slt = None
    ndup = 0; ndup_diff = 0; nmsg = 0; nread = 0; bad_grid = False
    t0 = time.time()
    with open(grib_path, "rb") as f:
        while True:
            h = ec.codes_grib_new_from_file(f)
            if h is None: break
            nmsg += 1
            try:
                sn = ec.codes_get(h, "shortName")
                if sn in GRIDCHECK:
                    if ec.codes_get(h, "Nj") != NY or ec.codes_get(h, "Ni") != NX:
                        log(f"    BAD GRID in {sn}: Nj={ec.codes_get(h, 'Nj')} Ni={ec.codes_get(h, 'Ni')} -> file skipped")
                        bad_grid = True
                        break
                if sn in WANT:
                    t = valid_time(h)
                    if lat is None:
                        lat = ec.codes_get_array(h, "distinctLatitudes"); lon = ec.codes_get_array(h, "distinctLongitudes")
                    vals = ec.codes_get_values(h).reshape(NY, NX) * 1000.0     # m -> mm
                    s = float(vals.sum())
                    if t in seen[sn]:
                        ndup += 1
                        if abs(seen[sn][t] - s) > 1e-6 * max(1.0, abs(s)):
                            ndup_diff += 1
                        continue                                            # keep the first occurrence
                    seen[sn][t] = s
                    nread += 1
                    valid_dates.add(t.date())
                    d = (t - dt.timedelta(hours=1)).date()
                    if d in daily[sn]:
                        daily[sn][d] += vals; hours[sn][d] += 1
                    else:
                        daily[sn][d] = vals.copy(); hours[sn][d] = 1
                elif sn == "slt" and slt is None:
                    if ec.codes_get(h, "Nj") == NY and ec.codes_get(h, "Ni") == NX:
                        slt = ec.codes_get_values(h).reshape(NY, NX).astype("float32")
            finally:
                ec.codes_release(h)
            if nmsg % 20000 == 0:
                log(f"    ... {nmsg} messages, {nread} sro/e fields read, {time.time()-t0:.0f} s")
    stats = dict(nmsg=nmsg, nread=nread, ndup=ndup, ndup_diff=ndup_diff, secs=time.time() - t0, bad_grid=bad_grid)
    return daily, hours, valid_dates, lat, lon, slt, stats


def save_year(year, days, daily, hours, lat, lon, slt, tag):
    """Write/merge one year: era5_sro_daily_YYYY.npz. Existing dates are kept (first wins)."""
    out = f"{OUT}/era5_sro_daily_{year}.npz"
    have_e = bool(daily["e"])
    new = {
        "sro": np.stack([daily["sro"][d] for d in days]).astype("float32"),
        "dates": np.array([d.isoformat() for d in days]),
        "hours_per_day": np.array([hours["sro"][d] for d in days], dtype="int16"),
    }
    if have_e:
        new["e"] = np.stack([daily["e"].get(d, np.full((NY, NX), np.nan)) for d in days]).astype("float32")
    if os.path.exists(out):
        old = np.load(out)
        o_sro = old["sro"]; o_dates = old["dates"]; o_hpd = old["hours_per_day"] if "hours_per_day" in old.files else np.full(len(o_dates), -1, "int16")
        o_e = old["e"] if "e" in old.files else None
        o_lat = old["lat"]; o_lon = old["lon"]; o_slt = old["slt"] if "slt" in old.files else None
        old.close()
        if o_sro.shape[1:] != (NY, NX) or not np.allclose(o_lat, lat) or not np.allclose(o_lon, lon):
            log(f"    existing {os.path.basename(out)} has a different grid, cannot merge; new data for {year} NOT written")
            return None
        merged = {d: i for i, d in enumerate(o_dates)}
        add = [i for i, d in enumerate(new["dates"]) if d not in merged]
        if not add:
            log(f"    {os.path.basename(out)} already has all {len(days)} dates, nothing to merge")
            return len(o_dates), 0
        all_dates = np.concatenate([o_dates, new["dates"][add]])
        order = np.argsort(all_dates)
        sro = np.concatenate([o_sro, new["sro"][add]])[order]
        hpd = np.concatenate([o_hpd, new["hours_per_day"][add]])[order]
        e = None
        if o_e is not None or have_e:
            oe = o_e if o_e is not None else np.full_like(o_sro, np.nan)
            ne = new["e"][add] if have_e else np.full((len(add), NY, NX), np.nan, "float32")
            e = np.concatenate([oe, ne])[order]
        slt = slt if slt is not None else o_slt
        payload = dict(sro=sro, dates=all_dates[order], hours_per_day=hpd, lat=lat, lon=lon)
        if e is not None: payload["e"] = e
        if slt is not None: payload["slt"] = slt
        np.savez_compressed(out, **payload)
        log(f"    merged {len(add)} new dates into {os.path.basename(out)} -> {len(all_dates)} days (kept existing dates)")
        return len(all_dates), len(add)
    payload = dict(new, lat=lat, lon=lon)
    if slt is not None: payload["slt"] = slt
    np.savez_compressed(out, **payload)
    nd = len(days)
    dm = float(np.mean([daily["sro"][d].mean() for d in days]))
    log(f"    saved {os.path.basename(out)}: {nd} days, domain-mean sro {dm*nd:.1f} mm ({dm*365:.0f} mm/yr-equiv)"
        + (f", e {float(np.mean([daily['e'][d].mean() for d in days if d in daily['e']]))*365:.0f} mm/yr-equiv" if have_e else ", no e"))
    return nd, nd


def main():
    man = load_manifest()
    zips = sorted(glob.glob(SRC + "/*.zip"))
    log(f"=== start: {len(zips)} zips, {len(man)} already in manifest ===")
    for z in zips:
        name = os.path.basename(z)
        if "GEBCO" in name:
            continue
        if name in man and man[name].get("status") in ("done", "skipped_grid", "no_sro"):
            log(f"{name}: already processed ({man[name]['status']}, years {man[name].get('years')}), skip")
            continue
        tmp = None
        try:
            with zipfile.ZipFile(z) as zz:
                members = [n for n in zz.namelist() if n.endswith(".grib")]
            if not members:
                man[name] = dict(status="no_grib"); save_manifest(man); continue
            member = members[0]
            year0, grid_ok = peek(z, member)
            log(f"{name}: first valid year {year0}, peek grid_ok={grid_ok}")
            if grid_ok is False:
                man[name] = dict(status="skipped_grid", years=[year0]); save_manifest(man)
                log(f"  SKIPPED (grid is not {NY}x{NX})")
                continue
            tmp = extract(z, member)
            daily, hours, valid_dates, lat, lon, slt, st = scan(tmp)
            log(f"    scanned {st['nmsg']} messages in {st['secs']:.0f} s: {st['nread']} sro/e fields, "
                f"{st['ndup']} duplicates dropped ({st['ndup_diff']} with different values)")
            if st["bad_grid"]:
                man[name] = dict(status="skipped_grid", years=[year0]); save_manifest(man)
                continue
            if not daily["sro"]:
                man[name] = dict(status="no_sro", years=[year0]); save_manifest(man)
                log("  no sro messages, skipped")
                continue
            # days = dates of valid times (template logic): drops the accumulation valid 00:00 on 1 Jan (belongs to
            # 31 Dec of the previous year); the last day of the file therefore has 23 hourly steps.
            days = sorted(d for d in daily["sro"] if d in valid_dates)
            years = sorted({d.year for d in days})
            written = {}
            for y in years:
                dy = [d for d in days if d.year == y]
                r = save_year(y, dy, daily, hours, lat, lon, slt, name[:6])
                written[str(y)] = r
            man[name] = dict(status="done", years=years, days={k: v for k, v in written.items()},
                             nmsg=st["nmsg"], nread=st["nread"], ndup=st["ndup"], ndup_diff=st["ndup_diff"],
                             has_e=bool(daily["e"]))
            save_manifest(man)
            del daily, hours
        except Exception as ex:
            log(f"  FAILED {name}: {type(ex).__name__}: {ex}")
            man[name] = dict(status="failed", error=str(ex)); save_manifest(man)
        finally:
            if tmp and os.path.exists(tmp):
                try: os.remove(tmp)
                except OSError as ex: log(f"    could not remove temp {tmp}: {ex}")
    log("=== done ===")


if __name__ == "__main__":
    main()
