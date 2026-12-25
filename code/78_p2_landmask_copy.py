"""78_p2_landmask_copy.py  Copy of the land-mask inputs into Paper2_RiverMouths and verification of the this study loader (G1 decisions round).

Purpose
  Applies the author's approval of 11 September 2026 (non-destructive, with the G1 decisions): copy (never move) the two input files that
  <M2L_ROOT>/coastmask.py loads, the EMODnet DTM 230 m mosaic and the GEBCO_2026 subset (stored in
  <EXTERNAL_ROOT>/bathymetry/gebco/_to_delete/_pylibs), into data/landmask; record SHA-256 of originals and copies; verify that the adapted loader
  code/p2_coastmask.py returns arrays identical to the original module for the this study box (p2_config.COASTMASK_BBOX). A second mode runs
  after p2_config.py points at the this study loader and confirms that scripts 70 and 73 still import p2_config without change of results.
  No original is moved or edited; nothing outside Paper2_RiverMouths is written except files in the session scratch folder.

Inputs (read only)
  <M2L_ROOT>/coastmask.py (module constants GEBCO and EMODNET name the originals), <M2L_ROOT>/cache_coastmask.npz
  the two originals named by coastmask.py; code/p2_coastmask.py; code/70_p2_outlets_master.py and code/73_p2_lagoon_candidates.py (text)
  tables/p2_lagoon_candidates_v1.csv with meta and tables/p2_outlets_master_v2.csv with meta (comparison in --verify-config)

Method, default mode (before p2_config points at the loader)
  1. Sources = coastmask.GEBCO and coastmask.EMODNET, asserted equal to the paths registered in p2_config. SHA-256, bytes and mtime of
     each original before and after copying; shutil.copy2 into data/landmask (an existing destination is never overwritten: it must
     already be identical); SHA-256 of each copy equal to its original.
  2. MANIFEST.csv: one row per copied file and one row for coastmask.py against its adapted copy code/p2_coastmask.py (not identical by
     design; the unified diff goes to the log). Dash scan: U+2013 and U+2014 in the text files; the byte triples E2 80 93 and E2 80 94
     in the binary copies, with their position against the TIFF ASCII tags.
  3. Loader check on the this study box: (a) the original module with its cache (key asserted first, so the cache is only read);
     (b) the original module rebuilt from the originals with its cache path redirected to the scratch folder (the MERRA2_LND cache is
     asserted unchanged by SHA-256 and mtime); (c) code/p2_coastmask.load_mask from the copies. glat, glon and land must be equal in
     shape, dtype and value (c against a, c against b); SHA-256 of the array bytes recorded. Bosphorus and Dardanelles open in (c).
Method, --verify-config (after the p2_config edit)
  4. p2_config keys: COASTMASK_PY is code/p2_coastmask.py, COASTMASK_GEBCO_NC and COASTMASK_EMODNET_TIF are the copies, the *_ORIGINAL
     keys are the originals, the loader paths equal the keys; p2_config.load_landmask() equals the arrays of step 3.
  5. Script 70: every p2_config attribute named in its text exists; its require list passes; its mask-loading lines (land mask from the
     MERRA2_LND cache, check_straits) run under the new p2_config and give the mask hash of step 3.
  6. Script 73: every p2_config attribute named in its text exists; python -B code/73_p2_lagoon_candidates.py --trial writes into the
     scratch folder t73_trial; its candidate csv and master v2 csv must equal the project tables byte for byte, and its two metas must
     equal the project metas apart from run fields (created, trial, runtime_s, outputs, input paths). Project tables are asserted
     unchanged (SHA-256 before and after).
  7. python -B code/p2_config.py path check: exit code 0.

Outputs (never overwritten: an existing name gets a free _rN variant)
  data/landmask/gebco_2026_n48.678_s33.64_w23.741_e45.92.nc, data/landmask/emodnet_dtm_230m.tif (byte copies)
  data/landmask/MANIFEST.csv; data/landmask/landmask_checks_v1.json (default mode), data/landmask/landmask_checks_config_v1.json
  logs/78_p2_landmask_copy.log (timestamped, appended)
  Scratch only: <scratch>/g1d_landmask/cache_coastmask_original_rebuild.npz (step 3b); <scratch>/t73_trial (step 6)

Usage
  python -B code/78_p2_landmask_copy.py                    copy, manifest and loader check
  python -B code/78_p2_landmask_copy.py --verify-config    after p2_config.py points at code/p2_coastmask.py
  (-B keeps Python from writing bytecode next to the MERRA2_LND module and in code/__pycache__)

Decisions
  G1 decisions of 11 September 2026 (author reply "accept"), land-mask copy approved as non-destructive; D9 (no P2 analysis).

Created 11 September 2026 (G1 decisions round).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import csv
import json
import time
import shutil
import difflib
import hashlib
import argparse
import subprocess
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

CODE_DIR = _P2 + "/code"
sys.path.insert(0, CODE_DIR)
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--verify-config", action="store_true", help="run the checks after p2_config.py points at code/p2_coastmask.py")
A = ap.parse_args()

DEST = C.DATA + "/landmask"
LOGFILE = C.LOGS + "/78_p2_landmask_copy.log"
log = C.logger(LOGFILE)
T0 = time.time()
BBOX = dict(C.COASTMASK_BBOX)
LOADER = C.CODE + "/p2_coastmask.py"
SCR = C.SCRATCH + "/g1d_landmask"


def norm(p):
    return os.path.normcase(os.path.abspath(str(p)))


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def finfo(path):
    st = os.stat(path)
    return {"path": str(path).replace("\\", "/"), "bytes": st.st_size, "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime)),
            "mtime_ns": st.st_mtime_ns, "sha256": sha256(path)}


def arr_hash(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.tobytes()).hexdigest()


def arrays_record(glat, glon, land):
    return {"glat": {"shape": list(glat.shape), "dtype": str(glat.dtype), "sha256": arr_hash(glat)},
            "glon": {"shape": list(glon.shape), "dtype": str(glon.dtype), "sha256": arr_hash(glon)},
            "land": {"shape": list(land.shape), "dtype": str(land.dtype), "sha256": arr_hash(land), "land_pixels": int(land.sum())}}


def same_arrays(x, y):
    return all(a.shape == b.shape and a.dtype == b.dtype and np.array_equal(a, b) for a, b in zip(x, y))


CHECKS = {}


def check(name, cond, detail):
    CHECKS[name] = {"ok": bool(cond), "detail": detail}
    log("check %-78s %s  %s" % (name, "ok" if cond else "FAILED", json.dumps(detail, ensure_ascii=False)))
    if not cond:
        raise AssertionError("check failed: %s: %s" % (name, detail))


def dash_text(path):
    t = open(path, encoding="utf-8").read()
    return {"U+2013": t.count("\u2013"), "U+2014": t.count("\u2014")}


def tiff_ascii_ranges(b):
    import struct
    bo = "<" if b[:2] == b"II" else ">"
    if struct.unpack(bo + "H", b[2:4])[0] != 42:
        return []
    out, ifd = [], struct.unpack(bo + "I", b[4:8])[0]
    while ifd:
        n = struct.unpack(bo + "H", b[ifd:ifd + 2])[0]
        for k in range(n):
            tag, typ, cnt, val = struct.unpack(bo + "HHII", b[ifd + 2 + 12 * k: ifd + 14 + 12 * k])
            if typ == 2:
                out.append((tag, val, val + cnt) if cnt > 4 else (tag, ifd + 10 + 12 * k, ifd + 10 + 12 * k + cnt))
        ifd = struct.unpack(bo + "I", b[ifd + 2 + 12 * n: ifd + 6 + 12 * n])[0]
    return out


def dash_binary(path):
    b = open(path, "rb").read()
    offs = [m.start() for m in re.finditer(b"\xe2\x80[\x93\x94]", b)]
    rec = {"E2_80_93": b.count(b"\xe2\x80\x93"), "E2_80_94": b.count(b"\xe2\x80\x94")}
    if b[:4] in (b"II*\x00", b"MM\x00*"):
        rng = tiff_ascii_ranges(b)
        rec["tiff_ascii_tags"] = [{"tag": t, "offset": a, "length": c - a} for t, a, c in rng]
        rec["triples_inside_tiff_ascii_tags"] = sum(1 for o in offs if any(a <= o < c for _, a, c in rng))
        rec["note"] = "byte triples outside the TIFF ASCII tags lie in the deflate-compressed raster tiles (binary data, not text characters)"
    else:
        rec["note"] = "netCDF binary file"
    return rec


def original_module():
    sys.path.insert(0, C.M2L)
    import coastmask as cmo
    return cmo


# ================================================================================================ default mode
def copy_and_verify():
    log("=== start 78_p2_landmask_copy (copy and loader check); destination %s" % DEST)
    cmo = original_module()
    src = {"gebco": Path(cmo.GEBCO), "emodnet": Path(cmo.EMODNET)}
    reg_gebco = getattr(C, "COASTMASK_GEBCO_NC_ORIGINAL", C.COASTMASK_GEBCO_NC)
    reg_emod = getattr(C, "COASTMASK_EMODNET_TIF_ORIGINAL", C.COASTMASK_EMODNET_TIF)
    check("coastmask.py sources equal the paths registered in p2_config", norm(src["gebco"]) == norm(reg_gebco) and norm(src["emodnet"]) == norm(reg_emod),
          {"GEBCO": str(src["gebco"]).replace("\\", "/"), "EMODNET": str(src["emodnet"]).replace("\\", "/")})
    m2l_py, m2l_cache = C.M2L_COASTMASK_PY, C.M2L_COASTMASK_CACHE
    before = {k: finfo(p) for k, p in (("gebco", src["gebco"]), ("emodnet", src["emodnet"]), ("coastmask_py", m2l_py), ("coastmask_cache", m2l_cache))}
    for k, v in before.items():
        log("original %-16s %s  %s bytes  mtime %s  sha256 %s" % (k, v["path"], format(v["bytes"], ","), v["mtime"], v["sha256"]))
    os.makedirs(DEST, exist_ok=True)
    copies = {}
    for k in ("gebco", "emodnet"):
        dst = DEST + "/" + src[k].name
        if os.path.exists(dst):
            action = "present before this run"
            check("existing copy %s identical to its original (never overwritten)" % src[k].name, sha256(dst) == before[k]["sha256"], {"copy": dst})
        else:
            shutil.copy2(src[k], dst)
            action = "copied with shutil.copy2 (original left in place)"
        copies[k] = finfo(dst)
        copies[k]["action"] = action
        log("copy %-8s %s  %s bytes  sha256 %s  (%s)" % (k, dst, format(copies[k]["bytes"], ","), copies[k]["sha256"], action))
    after = {k: finfo(p) for k, p in (("gebco", src["gebco"]), ("emodnet", src["emodnet"]), ("coastmask_py", m2l_py), ("coastmask_cache", m2l_cache))}
    for k in ("gebco", "emodnet"):
        check("%s copy SHA-256 and size equal the original" % k, copies[k]["sha256"] == before[k]["sha256"] and copies[k]["bytes"] == before[k]["bytes"],
              {"sha256": copies[k]["sha256"], "bytes": copies[k]["bytes"]})
    check("originals still in place and unchanged (SHA-256, size, mtime)", all(after[k] == before[k] for k in before),
          {k: {"sha256_equal": after[k]["sha256"] == before[k]["sha256"], "mtime_equal": after[k]["mtime_ns"] == before[k]["mtime_ns"]} for k in before})

    loader = finfo(LOADER)
    diff = list(difflib.unified_diff(open(m2l_py, encoding="utf-8").read().splitlines(), open(LOADER, encoding="utf-8").read().splitlines(),
                                     fromfile="MERRA2_LND/coastmask.py", tofile="code/p2_coastmask.py", lineterm="", n=0))
    log("unified diff coastmask.py -> p2_coastmask.py (%d lines):" % len(diff))
    for line in diff:
        log("  | " + line)
    body_orig = open(m2l_py, encoding="utf-8").read()
    body_p2 = open(LOADER, encoding="utf-8").read()
    fn_equal = {}
    for fn in ("coast_segments", "check_straits"):
        pat = re.compile(r"^def %s\(.*?(?=^def |\Z)" % fn, re.S | re.M)
        fn_equal[fn] = pat.search(body_orig).group(0).rstrip() == pat.search(body_p2).group(0).rstrip()
    check("coast_segments and check_straits copied unchanged into p2_coastmask.py", all(fn_equal.values()), fn_equal)

    dashes = {"code/p2_coastmask.py": dash_text(LOADER), "gebco copy": dash_binary(copies["gebco"]["path"]), "emodnet copy": dash_binary(copies["emodnet"]["path"])}
    check("no U+2013 or U+2014 in p2_coastmask.py", sum(dashes["code/p2_coastmask.py"].values()) == 0, dashes["code/p2_coastmask.py"])
    log("dash scan of the binary copies (byte triples, not text): %s" % json.dumps({k: v for k, v in dashes.items() if k != "code/p2_coastmask.py"}))

    man = C.fresh(DEST + "/MANIFEST.csv")
    rows = []
    for k, role in (("gebco", "GEBCO_2026 subset (15 arcsec, n48.678 s33.64 w23.741 e45.92) loaded by coastmask.py as GEBCO; land where elevation >= 0 outside the EMODnet tile"),
                    ("emodnet", "EMODnet DTM 230 m mosaic (8,688 x 6,408 float32, EPSG:4326, 24.9 to 43.0 E, 33.85 to 47.2 N) loaded by coastmask.py as EMODNET; land where elevation >= 0 inside the tile")):
        rows.append({"source_path": before[k]["path"], "copy_path": copies[k]["path"], "bytes_source": before[k]["bytes"], "bytes_copy": copies[k]["bytes"],
                     "sha256_source": before[k]["sha256"], "sha256_copy": copies[k]["sha256"], "identical": "yes", "mtime_source": before[k]["mtime"],
                     "mtime_copy": copies[k]["mtime"], "role": role, "read_by": "code/p2_coastmask.py (load_mask)"})
    rows.append({"source_path": before["coastmask_py"]["path"], "copy_path": loader["path"], "bytes_source": before["coastmask_py"]["bytes"],
                 "bytes_copy": loader["bytes"], "sha256_source": before["coastmask_py"]["sha256"], "sha256_copy": loader["sha256"],
                 "identical": "no (adapted: input paths to data/landmask, no cache next to the module, dataset closed after reading; unified diff in logs/78_p2_landmask_copy.log)",
                 "mtime_source": before["coastmask_py"]["mtime"], "mtime_copy": loader["mtime"],
                 "role": "land mask and coastline module; mask rule and arithmetic unchanged", "read_by": "p2_config.load_landmask"})
    with open(man, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    check("MANIFEST.csv written without U+2013 or U+2014", sum(dash_text(man).values()) == 0, {"manifest": man, "rows": len(rows)})

    # ---------------------------------------------------------------- loader check on the this study box
    key = "{west}_{east}_{south}_{north}".format(**BBOX)
    zc = np.load(m2l_cache, allow_pickle=True)
    check("MERRA2_LND cache key equals the this study box key (so the original load_mask only reads its cache)", str(zc["key"]) == key, {"key": key})
    del zc
    t = time.time()
    a_orig_cache = cmo.load_mask(BBOX)
    log("(a) original module, cached mask: %s in %.1f s" % (json.dumps(arrays_record(*a_orig_cache)), time.time() - t))
    os.makedirs(SCR, exist_ok=True)
    reb = C.fresh(SCR + "/cache_coastmask_original_rebuild.npz")
    cmo._CACHE = Path(reb)
    t = time.time()
    b_orig_build = cmo.load_mask(BBOX, use_cache=False)
    log("(b) original module rebuilt from the originals (cache redirected to %s): %s in %.1f s" % (reb, json.dumps(arrays_record(*b_orig_build)), time.time() - t))
    cache_after = finfo(m2l_cache)
    check("MERRA2_LND cache unchanged after (a) and (b)", cache_after["sha256"] == before["coastmask_cache"]["sha256"] and cache_after["mtime_ns"] == before["coastmask_cache"]["mtime_ns"],
          {"sha256": cache_after["sha256"], "mtime": cache_after["mtime"]})
    check("original module: rebuild equals its cache", same_arrays(a_orig_cache, b_orig_build), {"land_pixels": int(b_orig_build[2].sum())})
    del b_orig_build
    import p2_coastmask as P2M
    check("p2_coastmask reads the copies in data/landmask", norm(P2M.GEBCO) == norm(copies["gebco"]["path"]) and norm(P2M.EMODNET) == norm(copies["emodnet"]["path"]),
          {"GEBCO": str(P2M.GEBCO).replace("\\", "/"), "EMODNET": str(P2M.EMODNET).replace("\\", "/")})
    t = time.time()
    c_p2 = P2M.load_mask(BBOX)
    rec_c = arrays_record(*c_p2)
    log("(c) code/p2_coastmask.load_mask from the copies: %s in %.1f s" % (json.dumps(rec_c), time.time() - t))
    check("P2 loader equals the original module (cached mask): glat, glon, land shape, dtype and values", same_arrays(c_p2, a_orig_cache), rec_c)
    check("P2 loader equals the original module rebuilt from the originals", rec_c == arrays_record(*a_orig_cache), {"sha256_land": rec_c["land"]["sha256"]})
    P2M.check_straits(c_p2[2], c_p2[0], c_p2[1])
    check("Bosphorus and Dardanelles open in the P2 loader mask", True, {"transects": 4})
    files_written = [c["path"] for c in copies.values()] + [man, reb.replace("\\", "/")]
    out = C.fresh(DEST + "/landmask_checks_v1.json")
    rec = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/78_p2_landmask_copy.py", "mode": "copy and loader check",
           "approval": "author, 11 September 2026, with the G1 decisions: copy (never move) the land-mask input files of MERRA2_LND/coastmask.py into data/landmask",
           "g0": C.G0, "bbox": BBOX, "originals_before": before, "originals_after": after, "copies": copies, "loader": loader,
           "loader_diff_lines": diff, "dash_scan": dashes, "arrays": {"original_cached": arrays_record(*a_orig_cache), "p2_loader": rec_c},
           "checks": CHECKS, "manifest": man, "files_written": files_written + [out], "runtime_s": round(time.time() - T0, 1)}
    js = json.dumps(rec, indent=1, ensure_ascii=False)
    assert "\u2013" not in js and "\u2014" not in js
    with open(out, "w", encoding="utf-8") as f:
        f.write(js)
    log("=== done 78_p2_landmask_copy (copy and loader check) in %.1f s; %d checks ok; record %s" % (time.time() - T0, len(CHECKS), out))


# ================================================================================================ --verify-config
def verify_config():
    log("=== start 78_p2_landmask_copy --verify-config")
    rec0 = json.load(open(DEST + "/landmask_checks_v1.json", encoding="utf-8"))
    cmo = original_module()
    keys = {"COASTMASK_PY": LOADER, "COASTMASK_GEBCO_NC": DEST + "/gebco_2026_n48.678_s33.64_w23.741_e45.92.nc",
            "COASTMASK_EMODNET_TIF": DEST + "/emodnet_dtm_230m.tif", "COASTMASK_GEBCO_NC_ORIGINAL": str(cmo.GEBCO), "COASTMASK_EMODNET_TIF_ORIGINAL": str(cmo.EMODNET),
            "LANDMASK_DIR": DEST, "LANDMASK_MANIFEST": DEST + "/MANIFEST.csv"}
    check("p2_config keys point at the this study loader, the copies and the recorded originals",
          all(hasattr(C, k) and norm(getattr(C, k)) == norm(v) for k, v in keys.items()) and callable(getattr(C, "load_landmask", None)),
          {k: str(getattr(C, k, "missing")).replace("\\", "/") for k in keys})
    import p2_coastmask as P2M
    check("loader paths equal the p2_config keys", norm(P2M.GEBCO) == norm(C.COASTMASK_GEBCO_NC) and norm(P2M.EMODNET) == norm(C.COASTMASK_EMODNET_TIF), {})
    ref = rec0["arrays"]["p2_loader"]
    lm = C.load_landmask()
    check("p2_config.load_landmask() equals the loader arrays of the default mode", arrays_record(*lm) == ref, {"sha256_land": ref["land"]["sha256"]})
    del lm
    for k in ("gebco", "emodnet"):
        check("copy %s unchanged since the default mode" % k, sha256(rec0["copies"][k]["path"]) == rec0["copies"][k]["sha256"], {})

    # ---------------------------------------------------------------- script 70
    txt70 = open(C.CODE + "/70_p2_outlets_master.py", encoding="utf-8").read()
    names70 = sorted(set(re.findall(r"\bC\.([A-Za-z_][A-Za-z0-9_]*)", txt70)))
    check("script 70: every p2_config attribute it names exists", all(hasattr(C, n) for n in names70), {"names": names70})
    req70 = re.search(r"C\.require\((.*?)\)\n", txt70, re.S).group(1)
    req70 = re.findall(r'"([A-Z0-9_]+)"', req70)
    C.require(*req70)
    check("script 70: its C.require list passes under the new p2_config", True, {"names": req70})
    RES_DEG = 1.0 / 240.0
    sys.path.insert(0, C.M2L)
    from coastmask import check_straits
    cm = np.load(C.M2L_COASTMASK_CACHE, allow_pickle=True)
    key = "{west}_{east}_{south}_{north}".format(**C.COASTMASK_BBOX)
    assert str(cm["key"]) == key, (str(cm["key"]), key)
    GLAT, GLON, LAND = cm["glat"].astype(float), cm["glon"].astype(float), cm["land"].astype(bool)
    assert np.allclose(np.diff(GLAT), RES_DEG) and np.allclose(np.diff(GLON), RES_DEG)
    check_straits(LAND, GLAT, GLON)
    h70 = arrays_record(GLAT, GLON, LAND)
    check("script 70 mask-loading lines under the new p2_config give the recorded mask hash (before the edit and P2 loader)",
          h70 == rec0["arrays"]["original_cached"] == ref, {"sha256_land": h70["land"]["sha256"], "sha256_glat": h70["glat"]["sha256"], "sha256_glon": h70["glon"]["sha256"]})
    del GLAT, GLON, LAND, cm

    # ---------------------------------------------------------------- script 73
    txt73 = open(C.CODE + "/73_p2_lagoon_candidates.py", encoding="utf-8").read()
    names73 = sorted(set(re.findall(r"\bC\.([A-Za-z_][A-Za-z0-9_]*)", txt73)))
    check("script 73: every p2_config attribute it names exists", all(hasattr(C, n) for n in names73), {"names": names73})
    proj = {"candidates": C.OUTPUTS["LAGOON_CANDIDATES"], "candidates_meta": os.path.splitext(C.OUTPUTS["LAGOON_CANDIDATES"])[0] + "_meta.json",
            "master_v2": C.OUTPUTS["OUTLETS_MASTER_V2"], "master_v2_meta": C.OUTPUTS["OUTLETS_MASTER_V2_META"]}
    sha_proj = {k: sha256(p) for k, p in proj.items()}
    tables_before = sorted(os.listdir(C.TABLES))
    tdir = C.SCRATCH + "/t73_trial"
    os.makedirs(tdir, exist_ok=True)
    listing_before = set(os.listdir(tdir))
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1")
    t = time.time()
    run = subprocess.run([sys.executable, "-B", C.CODE + "/73_p2_lagoon_candidates.py", "--trial"], cwd=C.P2_ROOT, env=env, capture_output=True, text=True, encoding="utf-8")
    log("script 73 --trial: exit %d in %.1f s; last lines: %s" % (run.returncode, time.time() - t, " | ".join(run.stdout.strip().splitlines()[-3:])))
    check("script 73 --trial ran (exit code 0)", run.returncode == 0, {"stderr_tail": run.stderr[-600:]})
    new = sorted(set(os.listdir(tdir)) - listing_before)
    check("script 73 --trial wrote four new files into the scratch folder", len([n for n in new if not n.endswith(".log")]) == 4, {"new": new})
    tri = {"candidates": [n for n in new if n.startswith("p2_lagoon_candidates") and n.endswith(".csv")],
           "candidates_meta": [n for n in new if n.startswith("p2_lagoon_candidates") and n.endswith("_meta.json")],
           "master_v2": [n for n in new if n.startswith("p2_outlets_master_v2") and n.endswith(".csv")],
           "master_v2_meta": [n for n in new if n.startswith("p2_outlets_master_v2") and n.endswith("_meta.json")]}
    assert all(len(v) == 1 for v in tri.values()), tri
    tri = {k: tdir + "/" + v[0] for k, v in tri.items()}
    for k in ("candidates", "master_v2"):
        check("script 73 trial %s csv byte-identical to the project table" % k, sha256(tri[k]) == sha_proj[k], {"trial": tri[k], "project": proj[k], "sha256": sha_proj[k]})
    RUN_FIELDS = {"created", "trial", "runtime_s", "outputs"}
    for k in ("candidates_meta", "master_v2_meta"):
        mt, mp = json.load(open(tri[k], encoding="utf-8")), json.load(open(proj[k], encoding="utf-8"))
        for m_ in (mt, mp):
            if isinstance(m_.get("parameters"), dict):
                m_["parameters"] = {x: y for x, y in m_["parameters"].items() if x != "trial"}     # the --trial switch itself
        diff_keys = sorted(x for x in set(mt) | set(mp) if mt.get(x) != mp.get(x))
        inp_t, inp_p = mt.get("inputs"), mp.get("inputs")
        inp_diff = {x: {"trial": inp_t[x], "project": inp_p[x]} for x in (inp_t or {}) if inp_p and inp_t[x] != inp_p.get(x)} if inp_t else {}
        ok = set(diff_keys) <= RUN_FIELDS | {"inputs"} and set(inp_diff) <= {"emodnet_tif"}
        check("script 73 trial %s equal to the project meta apart from run fields and the EMODnet input path" % k, ok,
              {"differing_keys": diff_keys, "input_paths_differing": inp_diff})
    check("project tables unchanged by the trial run", {k: sha256(p) for k, p in proj.items()} == sha_proj and sorted(os.listdir(C.TABLES)) == tables_before,
          {"files_in_tables": len(tables_before)})

    # ---------------------------------------------------------------- path check
    pc = subprocess.run([sys.executable, "-B", C.CODE + "/p2_config.py"], cwd=C.P2_ROOT, env=env, capture_output=True, text=True, encoding="utf-8")
    last = pc.stdout.strip().splitlines()[-1] if pc.stdout.strip() else ""
    check("p2_config.py path check exit code 0", pc.returncode == 0, {"last_line": last})
    out = C.fresh(DEST + "/landmask_checks_config_v1.json")
    rec = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/78_p2_landmask_copy.py", "mode": "--verify-config", "g0": C.G0,
           "script73_trial_outputs": tri, "project_tables_sha256": sha_proj, "checks": CHECKS, "runtime_s": round(time.time() - T0, 1)}
    js = json.dumps(rec, indent=1, ensure_ascii=False)
    assert "\u2013" not in js and "\u2014" not in js
    with open(out, "w", encoding="utf-8") as f:
        f.write(js)
    log("=== done 78_p2_landmask_copy --verify-config in %.1f s; %d checks ok; record %s" % (time.time() - T0, len(CHECKS), out))


if A.verify_config:
    verify_config()
else:
    copy_and_verify()
