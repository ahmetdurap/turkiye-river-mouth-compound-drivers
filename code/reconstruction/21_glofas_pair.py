"""21_glofas_pair.py - pair the stored HydroRIVERS reaches (upland >= 1,000 km2) with GloFAS-ERA5 v4 cells and extract
the daily GloFAS series at the paired cells (design spec section 3 item 2 and section 2.3).

python "<P1_ROOT>/code/21_glofas_pair.py" [--stage pair|extract|all] [--member merra2 --tag v1s2]
       [--min-upland 1000 --radius 3 --tol 0.25] [--name v1] [--wait-min 60 --poll-s 60] [--nyears-check 3 --seed 0]

Stage "pair" (fast, read-only)
 1. static upstream area data/glofas/uparea_glofas_v4_0.nc (global 0.05 deg, m2) -> km2, subset by coordinates to the box
    of the yearly files (lat 42.475..35.525, lon 25.025..45.475) and checked against the yearly grid to 1e-6 deg.
 2. for every stored reach of the <member>_<tag> store with upland >= min_upland (incomplete and non-Turkish reaches
    included, flagged): the GloFAS cell within `radius` cells of the reach downstream endpoint (reach_table x_dn, y_dn =
    HydroRIVERS last vertex) whose upstream area is within `tol` (25 %) of UPLAND_SKM.  Among the candidates inside the
    tolerance the cell is chosen by --select: "penalised" (default) minimises |log(uparea / upland)| + lam x distance_km
    (lam 0.01: a farther cell must improve the area agreement by 1 % per km; the strict smallest-|log ratio| rule walked
    5 to 20 km along the stem for a 2 % area gain in 71 % of the pairs and landed more than 10 km away in 1,225 cases
    although a cell inside the tolerance lay under 5 km), "logratio" = the smallest |log ratio| with distance as the
    tie-break, "nearest" = the nearest cell inside the tolerance (the design-spec wording).  All three choices are kept
    in the table (columns *_logratio, *_nearest, *_penalised).  Unpaired reaches are counted by size class with the best
    ratio found in the window (almost all are endorheic systems, Urmiye, Konya Carsamba, Tuz, Van, where the two
    drainage definitions differ).
    The 17 named systems (outlet = stored reach with the largest upland, tables/national_<tag>_outlets.csv) are paired
    with the same rule; an outlet that fails it gets a relaxed search (radius + 2, tol 0.40) flagged `relaxed`.
    -> tables/glofas_pairs_<name>.csv (one row per target reach, paired or not)
Stage "extract" (waits until all 47 yearly files 1979..2025 open with >= 364 time steps, polling every poll_s seconds
for at most wait_min minutes, then gives up and reports)
 3. daily avg_dis at every paired cell, one yearly file at a time, into float32 [n_pairs, n_days] on the full daily axis
    1979-01-01..2025-12-31 with the convention date = valid_time - 1 day (valid_time is the end of the 24-hour averaging
    window); days absent from the files stay NaN and are listed.  Written to cache/glofas_paired_<name>.npy (temp file +
    os.replace; an existing name gets a _v2, _v3 ... suffix, nothing is overwritten) with cache/glofas_paired_<name>_index.npz
    (hyriv, row in the store, cell i / j, cell lat / lon, uparea, ratio, dist, dates as ISO strings, flags, meta).
    Verification: one cell (the Kizilirmak outlet when paired) against a direct netCDF read for nyears_check random years,
    plus 3 random pairs for one random year (exact float32 equality expected).
 4. quick look at the 17 named outlets: GloFAS mean 1981-2024 vs WaterGAP dis and vs the scaled MERRA-2 mean (same window),
    Pearson r of the daily series and of the calendar-year maxima -> tables/glofas_outlets17.csv,
    tables/glofas_pairing_summary.json.
Log: logs/21_glofas_pair.log (appended).  GloFAS is a model too (LISFLOOD on ERA5, calibrated to gauges): model-to-model.
"""
import os, sys, json, time, csv, glob, argparse, datetime as dt
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import netCDF4 as nc
import route as R

BASE = R.BASE
GLOFAS_DIR = BASE + "/data/glofas"
UPAREA_NC = GLOFAS_DIR + "/uparea_glofas_v4_0.nc"
REACH_TABLE = BASE + "/cache/reach_table.npz"
RES_CSV = BASE + "/data/dams/reaches_in_reservoirs.csv"
DAMS_CSV = BASE + "/data/dams/dams_tr.csv"
YEARS = list(range(1979, 2026))
DAY0, DAY1 = np.datetime64("1979-01-01", "D"), np.datetime64("2025-12-31", "D")
NAMED17 = [(20791150, "Firat-Dicle"), (20576932, "Kizilirmak"), (20589050, "Sakarya"), (20583911, "Yesilirmak"), (20629151, "Aras"),
           (20578041, "Coruh"), (20605822, "Susurluk"), (20666197, "Buyuk Menderes"), (20684612, "Ceyhan"), (20681925, "Seyhan"),
           (20644244, "Gediz"), (20579031, "Filyos"), (20688755, "Goksu"), (20597827, "Meric"), (20692476, "Asi"),
           (20682231, "Dalaman"), (20679511, "Aksu Antalya")]
SIZE_CLASSES = [(1000.0, 5000.0, "1000-5000"), (5000.0, 20000.0, "5000-20000"), (20000.0, np.inf, "ge20000")]
FLAG_NAMES = ["in_tr", "complete", "in_reservoir", "dam_reach", "named_outlet", "relaxed", "edge"]

ap = argparse.ArgumentParser()
ap.add_argument("--stage", default="all", choices=["pair", "extract", "all"])
ap.add_argument("--member", default="merra2"); ap.add_argument("--tag", default="v1s2"); ap.add_argument("--raw-tag", default="v1raw")
ap.add_argument("--min-upland", type=float, default=1000.0)
ap.add_argument("--radius", type=int, default=3); ap.add_argument("--tol", type=float, default=0.25)
ap.add_argument("--relax-radius", type=int, default=5); ap.add_argument("--relax-tol", type=float, default=0.40)
ap.add_argument("--select", default="penalised", choices=["penalised", "logratio", "nearest"],
                help="cell choice among the candidates inside the tolerance: penalised = |log ratio| + lam x distance (default), "
                     "logratio = smallest |log ratio| (distance breaks ties), nearest = nearest cell")
ap.add_argument("--lam", type=float, default=0.01, help="distance penalty of the penalised rule, per km (0.01 = 1 %% of area per km)")
ap.add_argument("--name", default="v1")
ap.add_argument("--wait-min", type=float, default=60.0); ap.add_argument("--poll-s", type=float, default=60.0)
ap.add_argument("--nyears-check", type=int, default=3); ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--start", default="1981-01-01"); ap.add_argument("--end", default="2024-12-31")
args = ap.parse_args()

T0 = time.time()
for d in ("logs", "tables", "cache"):
    os.makedirs(BASE + "/" + d, exist_ok=True)
LOG = open(BASE + "/logs/21_glofas_pair.log", "a", encoding="utf-8")
LOG.write("\n=== %s  %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), " ".join(sys.argv)))


def log(msg):
    line = time.strftime("%H:%M:%S ") + str(msg)
    print(line, flush=True); LOG.write(line + "\n"); LOG.flush()


def fresh_path(p):
    """p if it does not exist, else p with _v2, _v3 ... before the extension (nothing is ever overwritten)."""
    if not os.path.exists(p):
        return p
    root, ext = os.path.splitext(p); k = 2
    while os.path.exists("%s_v%d%s" % (root, k, ext)):
        k += 1
    return "%s_v%d%s" % (root, k, ext)


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    return o


def haversine_km(lon1, lat1, lon2, lat2):
    p = np.pi / 180.0
    dlat = (lat2 - lat1) * p; dlon = (lon2 - lon1) * p
    a = np.sin(dlat / 2) ** 2 + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin(dlon / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def size_class(up):
    for lo, hi, nm in SIZE_CLASSES:
        if lo <= up < hi:
            return nm
    return "lt1000"


def pct(a, q=(5, 25, 50, 75, 95)):
    a = np.asarray(a, dtype=np.float64); a = a[np.isfinite(a)]
    if a.size == 0:
        return {}
    return {"p%d" % k: float(v) for k, v in zip(q, np.percentile(a, q))}


# ------------------------------------------------------------------------------------------ 1. static upstream area
def load_static_and_grid():
    """box subset of the GloFAS static upstream area (km2, NaN where missing) and the box grid; checked against a yearly file."""
    ref = None
    for y in YEARS:
        p = "%s/glofas_v4_%d.nc" % (GLOFAS_DIR, y)
        if os.path.exists(p):
            try:
                d = nc.Dataset(p); lat_y = d.variables["latitude"][:].astype(np.float64); lon_y = d.variables["longitude"][:].astype(np.float64); d.close()
                ref = (y, lat_y, lon_y); break
            except Exception:
                continue
    if ref is None:
        raise FileNotFoundError("no readable yearly GloFAS file to take the grid from")
    yref, lat_y, lon_y = ref
    d = nc.Dataset(UPAREA_NC); d.set_auto_mask(False)
    latg = d.variables["latitude"][:].astype(np.float64); long_ = d.variables["longitude"][:].astype(np.float64)
    units = getattr(d.variables["uparea"], "units", "m2")
    fill = getattr(d.variables["uparea"], "_FillValue", None)
    i0 = int(np.argmin(np.abs(latg - lat_y[0]))); i1 = int(np.argmin(np.abs(latg - lat_y[-1])))
    j0 = int(np.argmin(np.abs(long_ - lon_y[0]))); j1 = int(np.argmin(np.abs(long_ - lon_y[-1])))
    lat_s = latg[i0:i1 + 1]; lon_s = long_[j0:j1 + 1]
    if lat_s.shape != lat_y.shape or lon_s.shape != lon_y.shape:
        raise ValueError("static subset shape %s x %s != yearly grid %s x %s" % (lat_s.shape, lon_s.shape, lat_y.shape, lon_y.shape))
    dlat = float(np.max(np.abs(lat_s - lat_y))); dlon = float(np.max(np.abs(lon_s - lon_y)))
    if dlat > 1e-6 or dlon > 1e-6:
        raise ValueError("static grid differs from the yearly grid: max |dlat| %.2e, |dlon| %.2e" % (dlat, dlon))
    up = d.variables["uparea"][i0:i1 + 1, j0:j1 + 1].astype(np.float64)
    d.close()
    bad = ~np.isfinite(up)
    if fill is not None:
        bad |= np.isclose(up, float(fill), rtol=1e-6) | (up <= 0)
    else:
        bad |= up <= 0
    up[bad] = np.nan
    u = units.strip().lower()
    if u in ("m2", "m^2", "m**2", "meter2"):
        up_km2 = up / 1e6
    elif u in ("km2", "km^2", "km**2"):
        up_km2 = up
    else:
        raise ValueError("unexpected uparea units %r" % units)
    info = dict(static_file=UPAREA_NC, units_in=units, grid_ref_year=yref, i0=i0, i1=i1, j0=j0, j1=j1,
                n_lat=len(lat_s), n_lon=len(lon_s), lat_first=float(lat_s[0]), lat_last=float(lat_s[-1]),
                lon_first=float(lon_s[0]), lon_last=float(lon_s[-1]), max_dlat=dlat, max_dlon=dlon,
                n_valid_cells=int(np.isfinite(up_km2).sum()), n_cells=int(up_km2.size),
                uparea_km2_max=float(np.nanmax(up_km2)), uparea_km2_median=float(np.nanmedian(up_km2)))
    log("static uparea: %s (%s) subset [%d:%d, %d:%d] -> %d x %d, grid vs %d file max |dlat| %.1e |dlon| %.1e, %d of %d cells valid, max %.0f km2" % (
        os.path.basename(UPAREA_NC), units, i0, i1 + 1, j0, j1 + 1, len(lat_s), len(lon_s), yref, dlat, dlon,
        info["n_valid_cells"], info["n_cells"], info["uparea_km2_max"]))
    return up_km2, lat_s, lon_s, info


# ------------------------------------------------------------------------------------------ 2. pairing
def pair_targets(xd, yd, upl, up_km2, lat_s, lon_s, radius, tol):
    """for every target (endpoint xd, yd and upland upl): best cell within `radius` cells with |ratio - 1| <= tol.
    Returns dict of arrays: i, j (-1 when unpaired), ratio, dist_km, n_cand, best_ratio_any (closest-to-1 ratio in the window
    regardless of tol), i_near, j_near, ratio_near, dist_near (nearest cell inside the tolerance, for comparison), edge."""
    n = len(xd)
    dl = float(lat_s[0] - lat_s[1]); dn = float(lon_s[1] - lon_s[0])
    ic = np.round((lat_s[0] - yd) / dl).astype(np.int64); jc = np.round((xd - lon_s[0]) / dn).astype(np.int64)
    edge = (ic < 1) | (ic > len(lat_s) - 2) | (jc < 1) | (jc > len(lon_s) - 2)
    offs = np.arange(-radius, radius + 1)
    di, dj = np.meshgrid(offs, offs, indexing="ij"); di = di.ravel(); dj = dj.ravel()
    ii = ic[:, None] + di[None, :]; jj = jc[:, None] + dj[None, :]
    inside = (ii >= 0) & (ii < len(lat_s)) & (jj >= 0) & (jj < len(lon_s))
    iic = np.clip(ii, 0, len(lat_s) - 1); jjc = np.clip(jj, 0, len(lon_s) - 1)
    ua = up_km2[iic, jjc]
    ua = np.where(inside, ua, np.nan)
    ratio = ua / upl[:, None]
    logr = np.abs(np.log(ratio))
    dist = haversine_km(xd[:, None], yd[:, None], lon_s[jjc], lat_s[iic])
    ok = np.isfinite(ratio) & (np.abs(ratio - 1.0) <= tol)
    ar = np.arange(n)
    scores = {"logratio": logr + 1e-6 * dist,                     # smallest |log ratio|, distance breaks ties (task rule)
              "nearest": dist + 1e-6 * logr,                      # nearest cell inside the tolerance (design spec rule)
              "penalised": logr + args.lam * dist}                # |log ratio| + lam per km: a farther cell must earn its distance
    out = dict(n_cand=ok.sum(axis=1), edge=edge, ic=ic, jc=jc)
    for nm, sc in scores.items():
        s = np.where(ok, sc, np.inf); k = np.argmin(s, axis=1); p = np.isfinite(s[ar, k])
        out[nm] = dict(i=np.where(p, iic[ar, k], -1), j=np.where(p, jjc[ar, k], -1),
                       ratio=np.where(p, ratio[ar, k], np.nan), dist_km=np.where(p, dist[ar, k], np.nan))
    any_score = np.where(np.isfinite(logr), logr, np.inf); ka = np.argmin(any_score, axis=1)
    out["best_ratio_any"] = np.where(np.isfinite(any_score[ar, ka]), ratio[ar, ka], np.nan)
    out["best_dist_any"] = np.where(np.isfinite(any_score[ar, ka]), dist[ar, ka], np.nan)
    prim = out[args.select]
    for key in ("i", "j", "ratio", "dist_km"):
        out[key] = prim[key].copy()
    return out


def build_pairs():
    up_km2, lat_s, lon_s, sinfo = load_static_and_grid()
    Q, idx = R.load_routed(args.member, args.tag)
    del Q
    t = np.load(REACH_TABLE)
    rt = {k: t[k] for k in ("hyriv", "x_dn", "y_dn", "in_tr", "complete", "dis", "main_riv", "basin_name", "hybas6", "upland", "catch")}
    t.close()
    rows = idx["row"]
    if not np.array_equal(rt["hyriv"][rows], idx["hyriv"]):
        raise ValueError("reach_table rows do not match the store index")
    sel = np.where(idx["upland"] >= args.min_upland)[0]
    hy = idx["hyriv"][sel]; row = rows[sel]; upl = idx["upland"][sel].astype(np.float64)
    xd = rt["x_dn"][row].astype(np.float64); yd = rt["y_dn"][row].astype(np.float64)
    in_tr = rt["in_tr"][row].astype(bool); comp = idx["complete"][sel].astype(bool)
    dis = rt["dis"][row].astype(np.float64); main_riv = idx["main_riv"][sel]; bname = rt["basin_name"][row]; hyb = rt["hybas6"][row]
    # flags from the dam layer
    res_ids = set()
    with open(RES_CSV, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            res_ids.add(int(r["hyriv"]))
    dam_ids = set()
    with open(DAMS_CSV, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            v = r.get("reach_hyriv_best", "")
            if v not in ("", "nan"):
                try:
                    dam_ids.add(int(float(v)))
                except ValueError:
                    pass
    in_res = np.array([int(h) in res_ids for h in hy]); dam_reach = np.array([int(h) in dam_ids for h in hy])
    # the 17 named outlets from the national table of this tag (outlet = stored reach with the largest upland of the system)
    outlets_csv = BASE + "/tables/national_%s_outlets.csv" % args.tag
    named = {}
    with open(outlets_csv, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            named[int(r["main_riv"])] = r
    named_hy = {}
    for mr, nm in NAMED17:
        if mr in named:
            named_hy[int(named[mr]["outlet_hyriv"])] = (mr, nm, named[mr])
        else:
            log("WARNING named system %s (%d) not in %s" % (nm, mr, outlets_csv))
    is_named = np.array([int(h) in named_hy for h in hy])
    log("targets: %d stored reaches with upland >= %.0f km2 (%d complete, %d in Turkiye, %d both; %d in reservoirs, %d dam reaches, %d named outlets)" % (
        len(sel), args.min_upland, int(comp.sum()), int(in_tr.sum()), int((comp & in_tr).sum()), int(in_res.sum()), int(dam_reach.sum()), int(is_named.sum())))
    P = pair_targets(xd, yd, upl, up_km2, lat_s, lon_s, args.radius, args.tol)
    relaxed = np.zeros(len(sel), dtype=bool)
    unp_named = np.where(is_named & (P["i"] < 0))[0]
    if len(unp_named):
        P2 = pair_targets(xd[unp_named], yd[unp_named], upl[unp_named], up_km2, lat_s, lon_s, args.relax_radius, args.relax_tol)
        for q, k in enumerate(unp_named):
            if P2["i"][q] >= 0:
                for key in ("i", "j", "ratio", "dist_km", "n_cand"):
                    P[key][k] = P2[key][q]
                for nm in ("logratio", "nearest", "penalised"):
                    for key in ("i", "j", "ratio", "dist_km"):
                        P[nm][key][k] = P2[nm][key][q]
                relaxed[k] = True
                log("  named outlet %s (%d) paired with the relaxed rule: ratio %.3f, %.1f km" % (named_hy[int(hy[k])][1], hy[k], P2["ratio"][q], P2["dist_km"][q]))
    paired = P["i"] >= 0
    flags = np.zeros(len(sel), dtype=np.int16)
    for b, arr in enumerate([in_tr, comp, in_res, dam_reach, is_named, relaxed, P["edge"]]):
        flags |= (arr.astype(np.int16) << b)
    # pairing table
    tab = dict(hyriv=hy, row=row, upland_km2=upl, x_dn=xd, y_dn=yd, in_tr=in_tr, complete=comp, in_reservoir=in_res, dam_reach=dam_reach,
               named_outlet=is_named, relaxed=relaxed, edge=P["edge"], main_riv=main_riv, basin_name=bname, hybas6=hyb, watergap_dis=dis,
               paired=paired, cell_i=P["i"], cell_j=P["j"], cell_lat=np.where(paired, lat_s[np.clip(P["i"], 0, None)], np.nan),
               cell_lon=np.where(paired, lon_s[np.clip(P["j"], 0, None)], np.nan),
               uparea_km2=np.where(paired, P["ratio"] * upl, np.nan), ratio=P["ratio"], abs_log_ratio=np.abs(np.log(P["ratio"])),
               dist_km=P["dist_km"], n_cand=P["n_cand"], best_ratio_any=P["best_ratio_any"], best_dist_any=P["best_dist_any"],
               rule=np.array([args.select] * len(sel)),
               i_logratio=P["logratio"]["i"], j_logratio=P["logratio"]["j"], ratio_logratio=P["logratio"]["ratio"], dist_logratio=P["logratio"]["dist_km"],
               i_nearest=P["nearest"]["i"], j_nearest=P["nearest"]["j"], ratio_nearest=P["nearest"]["ratio"], dist_nearest=P["nearest"]["dist_km"],
               i_penalised=P["penalised"]["i"], j_penalised=P["penalised"]["j"], ratio_penalised=P["penalised"]["ratio"], dist_penalised=P["penalised"]["dist_km"],
               same_as_logratio=(P["i"] == P["logratio"]["i"]) & (P["j"] == P["logratio"]["j"]) & paired,
               same_as_nearest=(P["i"] == P["nearest"]["i"]) & (P["j"] == P["nearest"]["j"]) & paired, flags=flags,
               size_class=np.array([size_class(u) for u in upl]))
    csv_path = fresh_path(BASE + "/tables/glofas_pairs_%s.csv" % args.name)
    keys = list(tab.keys())
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(keys)
        for k in range(len(sel)):
            rowv = []
            for key in keys:
                v = tab[key][k]
                if isinstance(v, (np.floating, float)):
                    rowv.append("" if not np.isfinite(v) else ("%.4f" % v if key not in ("x_dn", "y_dn", "cell_lat", "cell_lon") else "%.6f" % v))
                elif isinstance(v, (np.bool_, bool)):
                    rowv.append(int(v))
                else:
                    rowv.append(v)
            w.writerow(rowv)
    # statistics
    rules = {}
    for nm in ("logratio", "nearest", "penalised"):
        pi = P[nm]["i"] >= 0; dd = P[nm]["dist_km"]; rr = P[nm]["ratio"]; dn = P["nearest"]["dist_km"]
        rules[nm] = dict(n_paired=int(pi.sum()), ratio=pct(rr[pi]), abs_log_ratio=pct(np.abs(np.log(rr[pi]))), dist_km=pct(dd[pi]),
                         dist_km_mean=float(np.nanmean(dd[pi])), n_same_as_nearest=int(((P[nm]["i"] == P["nearest"]["i"]) & (P[nm]["j"] == P["nearest"]["j"]) & pi).sum()),
                         n_farther_than_nearest_by_5km=int((pi & (dd - dn > 5)).sum()), n_suspect_gt10km_while_nearest_lt5km=int((pi & (dd > 10) & (dn < 5)).sum()),
                         n_unique_cells=int(len(set(zip(P[nm]["i"][pi].tolist(), P[nm]["j"][pi].tolist())))))
        log("  rule %-9s paired %d, |log ratio| median %.3f, distance median %.1f km (mean %.1f, p90 %.1f), same cell as nearest %d, farther than nearest by >5 km %d, >10 km while nearest <5 km %d, unique cells %d" % (
            nm, rules[nm]["n_paired"], rules[nm]["abs_log_ratio"]["p50"], rules[nm]["dist_km"]["p50"], rules[nm]["dist_km_mean"], rules[nm]["dist_km"]["p95"],
            rules[nm]["n_same_as_nearest"], rules[nm]["n_farther_than_nearest_by_5km"], rules[nm]["n_suspect_gt10km_while_nearest_lt5km"], rules[nm]["n_unique_cells"]))
    st = dict(n_targets=int(len(sel)), n_paired=int(paired.sum()), n_relaxed=int(relaxed.sum()), share_paired=float(paired.mean()),
              n_unique_cells=int(len(set(zip(P["i"][paired].tolist(), P["j"][paired].tolist())))),
              rule=args.select, lam_per_km=args.lam, rules=rules,
              n_paired_same_as_nearest_ok=int(tab["same_as_nearest"].sum()), n_paired_same_as_logratio=int(tab["same_as_logratio"].sum()),
              radius_cells=args.radius, tol=args.tol, relax_radius=args.relax_radius, relax_tol=args.relax_tol,
              ratio=pct(P["ratio"][paired]), abs_log_ratio=pct(np.abs(np.log(P["ratio"][paired]))), dist_km=pct(P["dist_km"][paired]),
              dist_km_mean=float(np.nanmean(P["dist_km"][paired])), ratio_mean=float(np.nanmean(P["ratio"][paired])),
              ratio_hist=dict(lt0_9=int((P["ratio"][paired] < 0.9).sum()), r0_9_1_1=int(((P["ratio"][paired] >= 0.9) & (P["ratio"][paired] <= 1.1)).sum()),
                              gt1_1=int((P["ratio"][paired] > 1.1).sum())),
              by_class={}, by_flag={}, unpaired_by_class={})
    for lo, hi, nm in SIZE_CLASSES:
        m = (upl >= lo) & (upl < hi)
        st["by_class"][nm] = dict(n=int(m.sum()), paired=int((m & paired).sum()), share=float((m & paired).sum() / max(m.sum(), 1)),
                                  paired_tr_complete=int((m & paired & in_tr & comp).sum()), n_tr_complete=int((m & in_tr & comp).sum()),
                                  ratio=pct(P["ratio"][m & paired]), dist_km=pct(P["dist_km"][m & paired]))
        mu = m & ~paired
        st["unpaired_by_class"][nm] = dict(n=int(mu.sum()), in_tr=int((mu & in_tr).sum()), complete=int((mu & comp).sum()),
                                           tr_complete=int((mu & in_tr & comp).sum()), best_ratio_any=pct(P["best_ratio_any"][mu]),
                                           n_best_ratio_lt_0_5=int((P["best_ratio_any"][mu] < 0.5).sum()), n_best_ratio_gt_2=int((P["best_ratio_any"][mu] > 2).sum()),
                                           n_no_river_cell=int((~np.isfinite(P["best_ratio_any"][mu])).sum()))
    for nm, arr in (("in_tr", in_tr), ("not_in_tr", ~in_tr), ("complete", comp), ("incomplete", ~comp), ("tr_complete", in_tr & comp),
                    ("in_reservoir", in_res), ("dam_reach", dam_reach), ("edge", P["edge"])):
        st["by_flag"][nm] = dict(n=int(arr.sum()), paired=int((arr & paired).sum()), share=float((arr & paired).sum() / max(arr.sum(), 1)))
    log("rule %s (lam %.3f/km): paired %d of %d targets (%.1f %%), %d unique cells, %d relaxed; ratio p5/p50/p95 %.3f/%.3f/%.3f, |log ratio| median %.3f, distance median %.1f km (mean %.1f); same cell as the logratio rule %d, as the nearest rule %d" % (
        args.select, args.lam, st["n_paired"], st["n_targets"], 100 * st["share_paired"], st["n_unique_cells"], st["n_relaxed"], st["ratio"]["p5"], st["ratio"]["p50"],
        st["ratio"]["p95"], st["abs_log_ratio"]["p50"], st["dist_km"]["p50"], st["dist_km_mean"], st["n_paired_same_as_logratio"], st["n_paired_same_as_nearest_ok"]))
    for nm in st["by_class"]:
        c = st["by_class"][nm]; u = st["unpaired_by_class"][nm]
        log("  class %-11s n %5d paired %5d (%.1f %%), TR complete %d of %d; unpaired %d (TR complete %d; best ratio in window median %s, <0.5: %d, >2: %d, no river cell: %d)" % (
            nm, c["n"], c["paired"], 100 * c["share"], c["paired_tr_complete"], c["n_tr_complete"], u["n"], u["tr_complete"],
            ("%.2f" % u["best_ratio_any"]["p50"]) if u["best_ratio_any"] else "n/a", u["n_best_ratio_lt_0_5"], u["n_best_ratio_gt_2"], u["n_no_river_cell"]))
    for nm in st["by_flag"]:
        b = st["by_flag"][nm]; log("  flag %-12s n %5d paired %5d (%.1f %%)" % (nm, b["n"], b["paired"], 100 * b["share"]))
    # named outlets
    named_rows = []
    log("named outlets (uparea ratio = GloFAS uparea / UPLAND_SKM):")
    for mr, nm in NAMED17:
        if mr not in named:
            named_rows.append(dict(name=nm, main_riv=mr, found=False)); continue
        oh = int(named[mr]["outlet_hyriv"]); k = np.where(hy == oh)[0]
        if len(k) == 0:
            named_rows.append(dict(name=nm, main_riv=mr, outlet_hyriv=oh, found=False)); log("  %-15s outlet %d not among the targets" % (nm, oh)); continue
        k = int(k[0])
        d = dict(name=nm, main_riv=mr, outlet_hyriv=oh, found=True, k=k, upland_km2=float(upl[k]), complete=bool(comp[k]), in_tr=bool(in_tr[k]),
                 paired=bool(paired[k]), relaxed=bool(relaxed[k]), cell_i=int(P["i"][k]), cell_j=int(P["j"][k]),
                 cell_lat=float(tab["cell_lat"][k]), cell_lon=float(tab["cell_lon"][k]), uparea_km2=float(tab["uparea_km2"][k]),
                 ratio=float(P["ratio"][k]), dist_km=float(P["dist_km"][k]), best_ratio_any=float(P["best_ratio_any"][k]),
                 best_dist_any=float(P["best_dist_any"][k]), n_cand=int(P["n_cand"][k]), watergap_dis=float(dis[k]),
                 scaled_mean_national=float(named[mr].get("scaled_mean_m3s", "nan") or "nan"),
                 raw_mean_national=float(named[mr].get("raw_mean_m3s", "nan") or "nan"), x_dn=float(xd[k]), y_dn=float(yd[k]))
        named_rows.append(d)
        log("  %-15s outlet %d upland %9.0f km2 %s: %s ratio %s, uparea %s km2, dist %s km, candidates %d (best ratio in window %.3f at %.1f km)" % (
            nm, oh, upl[k], "complete" if comp[k] else "INCOMPLETE", "paired" + (" (relaxed)" if relaxed[k] else "") if paired[k] else "UNPAIRED",
            "%.3f" % P["ratio"][k] if paired[k] else "n/a", "%.0f" % tab["uparea_km2"][k] if paired[k] else "n/a",
            "%.1f" % P["dist_km"][k] if paired[k] else "n/a", P["n_cand"][k], P["best_ratio_any"][k], P["best_dist_any"][k]))
    return dict(tab=tab, stats=st, static=sinfo, named=named_rows, csv=csv_path, lat=lat_s, lon=lon_s, up_km2=up_km2)


# ------------------------------------------------------------------------------------------ 3. files and extraction
def readable_years():
    ready = {}
    for y in YEARS:
        p = "%s/glofas_v4_%d.nc" % (GLOFAS_DIR, y)
        if not os.path.exists(p) or os.path.getsize(p) < 1e6:
            continue
        try:
            d = nc.Dataset(p); nt = d.dimensions["valid_time"].size; d.close()
        except Exception:
            continue
        if nt >= 364:
            ready[y] = int(nt)
    return ready


def wait_for_files():
    t0 = time.time(); last = -1
    while True:
        ready = readable_years()
        if len(ready) != last:
            miss = [y for y in YEARS if y not in ready]
            log("yearly files readable: %d of %d%s" % (len(ready), len(YEARS), (", missing " + ", ".join(map(str, miss))) if miss else ""))
            last = len(ready)
        if len(ready) == len(YEARS):
            return ready, True
        if time.time() - t0 > args.wait_min * 60:
            miss = [y for y in YEARS if y not in ready]
            log("GIVING UP after %.0f min: %d files still missing or unreadable: %s" % (args.wait_min, len(miss), miss))
            return ready, False
        time.sleep(args.poll_s)


def extract(pairs, ready):
    tab = pairs["tab"]; lat_s = pairs["lat"]; lon_s = pairs["lon"]
    paired = tab["paired"]; sel = np.where(paired)[0]
    ii = tab["cell_i"][sel].astype(np.int64); jj = tab["cell_j"][sel].astype(np.int64)
    dates = np.arange(DAY0, DAY1 + np.timedelta64(1, "D"), dtype="datetime64[D]")
    n_days = len(dates); n_pairs = len(sel)
    log("extracting %d paired cells x %d days (%s .. %s), %.0f MB float32" % (n_pairs, n_days, dates[0], dates[-1], n_pairs * n_days * 4 / 2 ** 20))
    G = np.full((n_pairs, n_days), np.nan, dtype=np.float32)
    filled = np.zeros(n_days, dtype=bool); files = []
    for y in sorted(ready):
        p = "%s/glofas_v4_%d.nc" % (GLOFAS_DIR, y); t1 = time.time()
        d = nc.Dataset(p); d.set_auto_mask(False)
        la = d.variables["latitude"][:].astype(np.float64); lo = d.variables["longitude"][:].astype(np.float64)
        if la.shape != lat_s.shape or lo.shape != lon_s.shape or np.max(np.abs(la - lat_s)) > 1e-6 or np.max(np.abs(lo - lon_s)) > 1e-6:
            d.close(); raise ValueError("grid of %s differs from the static grid" % p)
        vt = d.variables["valid_time"]; units = vt.units
        secs = np.asarray(vt[:], dtype=np.int64)
        if not units.startswith("seconds since 1970-01-01"):
            raise ValueError("unexpected time units %r in %s" % (units, p))
        vdates = (np.datetime64("1970-01-01T00:00:00", "s") + secs.astype("timedelta64[s]")).astype("datetime64[D]")
        ddates = vdates - np.timedelta64(1, "D")                      # date = valid_time - 1 day
        cols = (ddates - DAY0).astype(np.int64)
        okc = (cols >= 0) & (cols < n_days)
        a = d.variables["avg_dis"][:]                                # [nt, 140, 410] float32, one year in memory
        d.close()
        v = a[:, ii, jj]                                              # [nt, n_pairs]
        del a
        G[:, cols[okc]] = v[okc].T
        filled[cols[okc]] = True
        n_nan = int(np.isnan(v[okc]).sum())
        files.append(dict(year=y, file=os.path.basename(p), n_steps=int(len(secs)), first_date=str(ddates[0]), last_date=str(ddates[-1]),
                          n_outside_axis=int((~okc).sum()), n_nan_values=n_nan, seconds=round(time.time() - t1, 1)))
        log("  %d: %d steps, dates %s .. %s, %d NaN values at paired cells, %.1f s, RSS %s MB" % (
            y, len(secs), ddates[0], ddates[-1], n_nan, time.time() - t1, "%.0f" % R.rss_mb() if R.rss_mb() else "n/a"))
        del v
    missing_days = dates[~filled]
    log("axis filled %d of %d days; missing days: %s" % (int(filled.sum()), n_days, ", ".join(map(str, missing_days[:20])) + (" ..." if len(missing_days) > 20 else "")))
    # write (nothing overwritten)
    npy_path = fresh_path(BASE + "/cache/glofas_paired_%s.npy" % args.name)
    tmp = npy_path + ".tmp"
    with open(tmp, "wb") as fh:
        np.lib.format.write_array(fh, G)
    os.replace(tmp, npy_path)
    idx_path = os.path.splitext(npy_path)[0] + "_index.npz"
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), member=args.member, tag=args.tag, min_upland=args.min_upland, radius=args.radius,
                tol=args.tol, relax_radius=args.relax_radius, relax_tol=args.relax_tol, rule=args.select, lam_per_km=args.lam, date_convention="date = valid_time - 1 day (valid_time is the end of the 24 h averaging window)",
                units="m3/s (GloFAS-ERA5 v4.0 avg_dis, 24-hour mean)", axis="full daily axis %s .. %s, NaN where absent from the files" % (dates[0], dates[-1]),
                flag_bits={nm: b for b, nm in enumerate(FLAG_NAMES)}, static=pairs["static"], files=files, n_missing_days=int((~filled).sum()),
                missing_days=[str(x) for x in missing_days], pairs_csv=pairs["csv"], row_note="row = row in cache/routed/Q_%s_%s.npy" % (args.member, args.tag))
    np.savez(idx_path, hyriv=tab["hyriv"][sel], row=tab["row"][sel], upland=tab["upland_km2"][sel], cell_i=ii, cell_j=jj,
             cell_lat=lat_s[ii], cell_lon=lon_s[jj], uparea=tab["uparea_km2"][sel], ratio=tab["ratio"][sel], dist_km=tab["dist_km"][sel],
             flags=tab["flags"][sel], in_tr=tab["in_tr"][sel], complete=tab["complete"][sel], in_reservoir=tab["in_reservoir"][sel],
             dam_reach=tab["dam_reach"][sel], named_outlet=tab["named_outlet"][sel], relaxed=tab["relaxed"][sel], edge=tab["edge"][sel],
             main_riv=tab["main_riv"][sel], hybas6=tab["hybas6"][sel], watergap_dis=tab["watergap_dis"][sel],
             dates=dates.astype(str), filled=filled, flag_names=np.array(FLAG_NAMES), meta_json=json.dumps(jsonable(meta)))
    log("wrote %s (%.0f MB) and %s" % (npy_path, os.path.getsize(npy_path) / 2 ** 20, idx_path))
    # verification against direct netCDF reads
    rng = np.random.default_rng(args.seed)
    ver = []
    kiz = [k for k in range(n_pairs) if int(tab["hyriv"][sel][k]) == 20576932]
    kv = int(kiz[0]) if kiz else int(rng.integers(n_pairs))
    yrs = sorted(rng.choice(sorted(ready), size=min(args.nyears_check, len(ready)), replace=False).tolist())
    Gm = np.load(npy_path, mmap_mode="r")
    for y in yrs:
        d = nc.Dataset("%s/glofas_v4_%d.nc" % (GLOFAS_DIR, y)); d.set_auto_mask(False)
        secs = np.asarray(d.variables["valid_time"][:], dtype=np.int64)
        ddates = (np.datetime64("1970-01-01T00:00:00", "s") + secs.astype("timedelta64[s]")).astype("datetime64[D]") - np.timedelta64(1, "D")
        cols = (ddates - DAY0).astype(np.int64); okc = (cols >= 0) & (cols < n_days)
        direct = d.variables["avg_dis"][:, int(ii[kv]), int(jj[kv])].astype(np.float32); d.close()
        stored = np.asarray(Gm[kv, cols[okc]])
        diff = float(np.nanmax(np.abs(direct[okc] - stored))) if okc.any() else 0.0
        nan_ok = bool(np.array_equal(np.isnan(direct[okc]), np.isnan(stored)))
        ver.append(dict(kind="one cell, one year", hyriv=int(tab["hyriv"][sel][kv]), year=int(y), cell_i=int(ii[kv]), cell_j=int(jj[kv]),
                        n=int(okc.sum()), max_abs_diff=diff, nan_pattern_equal=nan_ok, direct_mean=float(np.nanmean(direct[okc])), stored_mean=float(np.nanmean(stored))))
        log("  verify hyriv %d cell (%d, %d) year %d: %d days, max |diff| %.3g, NaN pattern equal %s, mean %.2f" % (
            tab["hyriv"][sel][kv], ii[kv], jj[kv], y, okc.sum(), diff, nan_ok, np.nanmean(direct[okc])))
    y = int(rng.choice(sorted(ready))); ks = rng.choice(n_pairs, size=min(3, n_pairs), replace=False)
    d = nc.Dataset("%s/glofas_v4_%d.nc" % (GLOFAS_DIR, y)); d.set_auto_mask(False)
    secs = np.asarray(d.variables["valid_time"][:], dtype=np.int64)
    ddates = (np.datetime64("1970-01-01T00:00:00", "s") + secs.astype("timedelta64[s]")).astype("datetime64[D]") - np.timedelta64(1, "D")
    cols = (ddates - DAY0).astype(np.int64); okc = (cols >= 0) & (cols < n_days)
    for k in ks:
        direct = d.variables["avg_dis"][:, int(ii[k]), int(jj[k])].astype(np.float32)
        stored = np.asarray(Gm[int(k), cols[okc]])
        diff = float(np.nanmax(np.abs(direct[okc] - stored)))
        ver.append(dict(kind="random pair, one year", hyriv=int(tab["hyriv"][sel][k]), year=y, cell_i=int(ii[k]), cell_j=int(jj[k]), n=int(okc.sum()),
                        max_abs_diff=diff, nan_pattern_equal=bool(np.array_equal(np.isnan(direct[okc]), np.isnan(stored)))))
        log("  verify random pair hyriv %d cell (%d, %d) year %d: max |diff| %.3g" % (tab["hyriv"][sel][k], ii[k], jj[k], y, diff))
    d.close()
    del Gm
    all_ok = all(v["max_abs_diff"] == 0.0 and v["nan_pattern_equal"] for v in ver)
    log("verification %s" % ("PASSED (exact)" if all_ok else "FAILED"))
    # NaN share per pair inside the analysis window
    w = (dates >= np.datetime64(args.start)) & (dates <= np.datetime64(args.end))
    nan_share = np.isnan(G[:, w]).mean(axis=1)
    all_nan = int((nan_share >= 1.0).sum())
    log("paired series inside %s..%s: %d pairs all NaN, %d pairs with any NaN beyond the missing days, NaN share max %.4f" % (
        args.start, args.end, all_nan, int((nan_share > (~filled[w]).mean() + 1e-9).sum()), float(nan_share.max())))
    return dict(npy=npy_path, index=idx_path, n_pairs=n_pairs, n_days=n_days, files=files, missing_days=[str(x) for x in missing_days],
                verification=ver, verification_passed=all_ok, n_pairs_all_nan_window=all_nan, G=G, dates=dates, sel=sel)


# ------------------------------------------------------------------------------------------ 4. quick look at the 17 outlets
def outlets_quicklook(pairs, ex):
    tab = pairs["tab"]; G = ex["G"]; dates = ex["dates"]; sel = ex["sel"]
    pos_in_G = {int(tab["hyriv"][k]): q for q, k in enumerate(sel)}
    w = (dates >= np.datetime64(args.start)) & (dates <= np.datetime64(args.end))
    Qs, idx = R.load_routed(args.member, args.tag)
    try:
        Qr, idxr = R.load_routed(args.member, args.raw_tag)
    except Exception as e:
        log("raw store not read: %s" % e); Qr = None
    sd = idx["dates"]; ws = (sd >= np.datetime64(args.start)) & (sd <= np.datetime64(args.end))
    # common days
    common = np.intersect1d(dates[w], sd[ws])
    ig = np.searchsorted(dates, common); im = np.searchsorted(sd, common)
    years = common.astype("datetime64[Y]").astype(int) + 1970
    rows_out = []
    log("named outlets, %s..%s (%d common days): GloFAS mean vs WaterGAP vs %s scaled mean; daily r; annual-max r" % (args.start, args.end, len(common), args.tag))
    for d in pairs["named"]:
        if not d.get("found"):
            rows_out.append(dict(name=d["name"], main_riv=d["main_riv"], found=0)); continue
        k = d["k"]; hyv = int(tab["hyriv"][k]); rowq = int(tab["row"][k])
        kk = np.where(idx["row"] == rowq)[0]; kk = int(kk[0])
        qs = np.asarray(Qs[kk], dtype=np.float64)
        qs_mean = float(qs[ws].mean())
        qr_mean = float(np.asarray(Qr[kk], dtype=np.float64)[ws].mean()) if Qr is not None else np.nan
        rec = dict(name=d["name"], main_riv=d["main_riv"], outlet_hyriv=hyv, found=1, upland_km2=d["upland_km2"], complete=int(d["complete"]), in_tr=int(d["in_tr"]),
                   paired=int(d["paired"]), relaxed=int(d["relaxed"]), cell_i=d["cell_i"], cell_j=d["cell_j"], cell_lat=d["cell_lat"], cell_lon=d["cell_lon"],
                   uparea_km2=d["uparea_km2"], uparea_ratio=d["ratio"], dist_km=d["dist_km"], best_ratio_in_window=d["best_ratio_any"],
                   watergap_dis_m3s=d["watergap_dis"], scaled_mean_m3s=qs_mean, raw_mean_m3s=qr_mean, glofas_mean_m3s=np.nan,
                   ratio_glofas_watergap=np.nan, ratio_scaled_glofas=np.nan, ratio_scaled_watergap=qs_mean / d["watergap_dis"] if d["watergap_dis"] > 0 else np.nan,
                   ratio_std_scaled_glofas=np.nan, r_daily=np.nan, r_daily_log=np.nan, r_annual_max=np.nan, n_days=0, n_years=0, glofas_nan_share=np.nan)
        if d["paired"] and hyv in pos_in_G:
            g = np.asarray(G[pos_in_G[hyv]], dtype=np.float64)
            gc = g[ig]; mc = qs[im]; fin = np.isfinite(gc)
            rec["glofas_nan_share"] = float(1 - fin.mean()); rec["n_days"] = int(fin.sum())
            if fin.sum() > 30:
                gm = float(gc[fin].mean()); rec["glofas_mean_m3s"] = gm
                rec["ratio_glofas_watergap"] = gm / d["watergap_dis"] if d["watergap_dis"] > 0 else np.nan
                rec["ratio_scaled_glofas"] = float(mc[fin].mean()) / gm if gm > 0 else np.nan
                rec["ratio_std_scaled_glofas"] = float(mc[fin].std() / gc[fin].std()) if gc[fin].std() > 0 else np.nan
                rec["r_daily"] = float(np.corrcoef(gc[fin], mc[fin])[0, 1])
                eps = 0.01 * max(gm, 1e-6)
                rec["r_daily_log"] = float(np.corrcoef(np.log(gc[fin] + eps), np.log(mc[fin] + eps))[0, 1])
                ymax_g = []; ymax_m = []
                for yv in np.unique(years):
                    my = (years == yv) & fin
                    if my.sum() >= 300:
                        ymax_g.append(gc[my].max()); ymax_m.append(mc[my].max())
                rec["n_years"] = len(ymax_g)
                if len(ymax_g) >= 5:
                    rec["r_annual_max"] = float(np.corrcoef(ymax_g, ymax_m)[0, 1])
        rows_out.append(rec)
        log("  %-15s %s ratio %s | GloFAS %8s WaterGAP %8.1f scaled %8.1f raw %7.1f | G/WG %s scaled/G %s | r %s r_log %s r_amax %s" % (
            rec["name"], "paired" if rec["paired"] else "UNPAIR", "%.3f" % rec["uparea_ratio"] if rec["paired"] else " n/a ",
            "%.1f" % rec["glofas_mean_m3s"] if np.isfinite(rec["glofas_mean_m3s"]) else "n/a", rec["watergap_dis_m3s"], rec["scaled_mean_m3s"], rec["raw_mean_m3s"],
            "%.2f" % rec["ratio_glofas_watergap"] if np.isfinite(rec["ratio_glofas_watergap"]) else "n/a",
            "%.2f" % rec["ratio_scaled_glofas"] if np.isfinite(rec["ratio_scaled_glofas"]) else "n/a",
            "%.2f" % rec["r_daily"] if np.isfinite(rec["r_daily"]) else "n/a", "%.2f" % rec["r_daily_log"] if np.isfinite(rec["r_daily_log"]) else "n/a",
            "%.2f" % rec["r_annual_max"] if np.isfinite(rec["r_annual_max"]) else "n/a"))
    del Qs, Qr
    csv_path = fresh_path(BASE + "/tables/glofas_outlets17.csv")
    keys = list(rows_out[0].keys())
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
        for r in rows_out:
            w.writerow({k: ("" if isinstance(v, float) and not np.isfinite(v) else (round(v, 4) if isinstance(v, float) else v)) for k, v in r.items()})
    log("wrote " + csv_path)
    fin = [r for r in rows_out if r.get("paired") and np.isfinite(r.get("r_daily", np.nan))]
    summ = dict(n_named=len(rows_out), n_paired=sum(1 for r in rows_out if r.get("paired")), n_with_series=len(fin),
                r_daily_median=float(np.median([r["r_daily"] for r in fin])) if fin else None,
                r_daily_log_median=float(np.median([r["r_daily_log"] for r in fin])) if fin else None,
                r_annual_max_median=float(np.nanmedian([r["r_annual_max"] for r in fin])) if fin else None,
                ratio_glofas_watergap_median=float(np.median([r["ratio_glofas_watergap"] for r in fin])) if fin else None,
                ratio_scaled_glofas_median=float(np.median([r["ratio_scaled_glofas"] for r in fin])) if fin else None,
                window=[args.start, args.end], n_common_days=int(len(common)), csv=csv_path)
    return rows_out, summ


# ------------------------------------------------------------------------------------------ main
pairs = build_pairs()
summary = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), argv=sys.argv[1:], member=args.member, tag=args.tag, static=pairs["static"],
               pairing=pairs["stats"], named_outlets_pairing=[{k: v for k, v in d.items() if k != "k"} for d in pairs["named"]], pairs_csv=pairs["csv"])
if args.stage in ("extract", "all"):
    ready, complete = wait_for_files()
    summary["files_ready"] = dict(n=len(ready), complete=complete, years=sorted(ready), steps={str(k): v for k, v in sorted(ready.items())})
    if not complete:
        summary["status"] = "files incomplete, extraction not run"
        p = fresh_path(BASE + "/tables/glofas_pairing_summary.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(jsonable(summary), f, indent=1)
        log("wrote %s; extraction NOT run (files incomplete)" % p)
        LOG.close(); sys.exit(2)
    ex = extract(pairs, ready)
    rows_out, osum = outlets_quicklook(pairs, ex)
    summary["extraction"] = {k: v for k, v in ex.items() if k not in ("G", "dates", "sel")}
    summary["outlets17"] = dict(rows=rows_out, summary=osum)
    summary["status"] = "done"
else:
    summary["status"] = "pairing only"
summary["seconds"] = round(time.time() - T0, 1); summary["peak_rss_mb"] = R.peak_rss_mb()
p = fresh_path(BASE + "/tables/glofas_pairing_summary.json")
with open(p, "w", encoding="utf-8") as f:
    json.dump(jsonable(summary), f, indent=1)
log("wrote %s; %.1f s, peak RSS %s MB" % (p, time.time() - T0, "%.0f" % summary["peak_rss_mb"] if summary["peak_rss_mb"] else "n/a"))
LOG.close()
