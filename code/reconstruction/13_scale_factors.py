"""13_scale_factors.py - WaterGAP-anchored scale factors per HydroBASINS level-6 basin from the raw national run.

python "<P1_ROOT>/code/13_scale_factors.py" [--member merra2 --tag v1raw --out-tag v1b]
       [--start 1981-01-01 --end 2025-12-31] [--smin 0.5 --smax 12] [--ym-min 0.05 --min-reaches 5]
       ERA5 member (8 Sep 2026): --member era5 --tag v1raw --out-tag era5_v1b --start 1997-01-01 --end 2023-12-31
       --ref-csv tables/scale_factors_lev6_v1b.csv   (window = the member's full years after the 1996 spin-up; the
       reference columns s_ref / log2_s_over_ref of the csv then hold the MERRA-2 v1b factor of the same basin)
       [--edge-frac 0.15 --ext-dis-frac 0.5 --min-miss 1.0 | --no-ext-correction --edge-frac 0.03 (the v1 rule)]
       [--ref-csv tables/scale_factors_lev6_v1.csv] [--chunk 250] [--no-fig]

Method (design spec section 2)
  basin b   = reaches with hybas6 == b (cache/reach_table.npz: standard-edition lev06 point-in-polygon at the reach
              midpoint, nearest-neighbour fill where unassigned)
  outflow(b) = reaches in b whose idx_down is -1 (outlet, or NEXT_DOWN outside the box) or points to another basin
  inflow(b)  = reaches outside b whose idx_down points into b (every basin-crossing reach is an outflow of its own
               basin and an inflow of the downstream one)
  Y_wg(b) = sum dis(outflow) - sum dis(inflow)         WaterGAP local yield, m3/s; identical to the telescoping sum of
                                                       the local WaterGAP increments dis_i - sum_children dis over b
  Y_m(b)  = the same difference from the raw routed means over the window (1981-2025) at reaches that are stored
            (upland >= store_min_upland), else from the direct accumulation of the member's local-inflow means through
            the sub-tree (q = ro_mean(cell) * catch * 1e6/1000/86400 with the cache in mm/day, summed along
            next_down in post-order); the two agree at every stored reach up to the storage shifted across the window
            edges (reported), so every basin gets a value
  Edge rule v1b (scale_rules.basin_factors; fix of the Phase 1b review finding 1, 8 Sep 2026).  At the box edge the
  WaterGAP dis of a reach carries the flow of the upstream area outside the file while the raw run does not, so
  Y_wg / Y_m is biased high there.  The external WaterGAP inflow is estimated explicitly at every "cut" reach
  (upland > catch + upland of its children in the file by more than min_miss km2):  ext_dis_i = dis_i x miss_i / upland_i
  (scale_rules.external_inflow_estimate), summed per basin and subtracted:  Y_wg_corr = Y_wg - ext_dis.
  s_b = clip(Y_wg_corr / Y_m, smin, smax) for the VALID basins: Y_m >= ym_min, at least min_reaches reaches,
        Y_wg_corr > 0, out-of-box upstream area (telescoped upland - cacc over outflow minus inflow reaches) at most
        edge_frac (0.15) of the basin area, and estimated external inflow at most ext_dis_frac (0.5) of Y_wg.  The other
        basins inherit the area-weighted median s of the valid basins of their MAIN_RIV system (dominant system by catch
        area), or the national area-weighted median if the system has none.
  The v1 rule (inherit above a 3 % area share, no subtraction) is reproduced with --edge-frac 0.03 --no-ext-correction;
  it gave the Sanliurfa plain basin 2060726560 (5 % out of box, own ratio 0.40) the Firat median 5.49 and the Kars-Igdir
  Aras basins (own ratios 5.6-5.9) the Aras median 2.05.
Outputs (nothing is ever overwritten: an existing name gets a _v2, _v3 ... suffix)
  cache/scale_factors_<out-tag>.npz         hyriv (network row order), s float32 (reach inherits its basin), f float32
                                            ones (fast fraction placeholder), hybas6 int64, meta json; keys s / f /
                                            hyriv are what route.load_scale reads, so the file can be passed to
                                            10_run_routing.py --scale-file
  tables/scale_factors_lev6_<out-tag>.csv   one row per level-6 basin (v1 columns, then ext_dis_est_m3s, Y_wg_corr_m3s,
                                            n_cut_reaches, s_own, corrected, s_ref, log2_s_over_ref)
  tables/scale_factors_lev6_<out-tag>_summary.json
  figures/fig_scale_factors_lev6_<out-tag>.png   level-6 polygons (pyshp) coloured by log2 s, inherited basins hatched
Log: logs/13_scale_factors_<out-tag>.log
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_UC = (_os.environ.get("UC_ROOT") or _P2 + "/external/catalogue").replace("\\", "/")
_ADANA = (_os.environ.get("ADANA_ROOT") or _P2 + "/external/hydrobasins_src").replace("\\", "/")
_DL = (_os.environ.get("DOWNLOAD_DIR") or _P2 + "/external/downloads").replace("\\", "/")
import os, sys, json, time, csv, argparse
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.spatial import cKDTree
import route as R
import scale_rules as SR

BASE = R.BASE
HYBAS_SHP = _ADANA + "/data/hydrobasins/hybas_eu_lev06_v1c.shp"
NE_DIR = _DL + "/emodnet/ne"
NE_LAND = NE_DIR + "/ne_10m_land.shp"
NE_BORDERS = NE_DIR + "/ne_10m_admin_0_boundary_lines_land.shp"
GADM_TUR = _UC + "/data/gadm/gadm41_TUR_0.shp"

ap = argparse.ArgumentParser()
ap.add_argument("--member", default="merra2"); ap.add_argument("--tag", default="v1raw"); ap.add_argument("--out-tag", default="v1")
ap.add_argument("--start", default="1981-01-01"); ap.add_argument("--end", default="2025-12-31")
ap.add_argument("--window", default="", help="YYYY-YYYY: full calendar years, shorthand for --start YYYY-01-01 --end YYYY-12-31 (ERA5: 1997-2023)")
ap.add_argument("--smin", type=float, default=0.5); ap.add_argument("--smax", type=float, default=12.0)
ap.add_argument("--ym-min", type=float, default=0.05); ap.add_argument("--min-reaches", type=int, default=5)
ap.add_argument("--edge-frac", type=float, default=SR.EDGE_FRAC_DEFAULT,
                help="inherit when the out-of-box upstream area exceeds this share of the basin area (v1: 0.03, v1b: 0.15)")
ap.add_argument("--ext-dis-frac", type=float, default=SR.EXT_DIS_FRAC_DEFAULT,
                help="inherit when the estimated external WaterGAP inflow exceeds this share of Y_wg")
ap.add_argument("--min-miss", type=float, default=SR.MIN_MISS_KM2, help="km2 of missing upstream area above which a reach counts as cut")
ap.add_argument("--no-ext-correction", action="store_true", help="v1 behaviour: no explicit subtraction of the external inflow")
ap.add_argument("--ref-csv", default=BASE + "/tables/scale_factors_lev6_v1.csv", help="reference level-6 table to report the changes against ('' = none)")
ap.add_argument("--chunk", type=int, default=250)
ap.add_argument("--no-fig", action="store_true")
ap.add_argument("--fig-only", action="store_true", help="recompute but write only the figure (no npz / csv / summary)")
args = ap.parse_args()
if args.window:
    _y0, _y1 = args.window.split("-"); args.start, args.end = "%s-01-01" % _y0, "%s-12-31" % _y1

T0 = time.time()
for d in ("logs", "tables", "figures", "cache"):
    os.makedirs(BASE + "/" + d, exist_ok=True)
LOG = open(BASE + "/logs/13_scale_factors_%s.log" % args.out_tag, "a")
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
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def wmedian(v, w):
    """weighted median: smallest v at which the cumulative weight reaches half of the total."""
    v = np.asarray(v, dtype=np.float64); w = np.asarray(w, dtype=np.float64)
    o = np.argsort(v); v = v[o]; w = w[o]
    cw = np.cumsum(w)
    return float(v[min(int(np.searchsorted(cw, 0.5 * cw[-1])), len(v) - 1)])


def dist(x, w=None):
    x = np.asarray(x, dtype=np.float64)
    d = dict(n=int(x.size), min=float(x.min()), p10=float(np.percentile(x, 10)), median=float(np.median(x)),
             p90=float(np.percentile(x, 90)), max=float(x.max()), mean=float(x.mean()))
    if w is not None:
        d["area_weighted_median"] = wmedian(x, w); d["area_weighted_mean"] = float(np.sum(x * w) / np.sum(w))
    return d


# ------------------------------------------------------------------------------------------ 1. network + reach table
net = R.load_network()                                   # topology (idx_down) derived from HYRIV_ID / NEXT_DOWN
n = net.n
rt = np.load(R.REACH_TABLE)
assert np.array_equal(rt["hyriv"], net.hyriv), "reach_table row order differs from the network"
hyb = rt["hybas6"].astype(np.int64); pf = rt["pfaf6"].astype(np.int64); bname = rt["basin_name"]
xm = rt["xm"].astype(np.float64); ym = rt["ym"].astype(np.float64); in_tr = rt["in_tr"].astype(bool)
hyb_area = rt["hybas6_area_km2"].astype(np.float64); rt_cacc = rt["catch_acc_km2"].astype(np.float64)
rt_idx_down = rt["idx_down"].astype(np.int64)
del rt
idx_down = net.idx_down; catch = net.catch; upland = net.upland; dis = net.dis.astype(np.float64); main_riv = net.main_riv
assert np.array_equal(idx_down, rt_idx_down), "idx_down derived here differs from reach_table"
log("network: %d reaches, %d outlets / out-of-box drains, hybas6 assigned %d (%d distinct), reach_table idx_down identical" % (
    n, int((idx_down < 0).sum()), int((hyb > 0).sum()), len(np.unique(hyb[hyb > 0]))))

# ------------------------------------------------------------------------------------------ 2. routed means (window)
name = "Q_%s_%s" % (args.member, args.tag)
QPATH = R.OUT_DIR + "/" + name + ".npy"
Q, idx = R.load_routed(args.member, args.tag)
n_store, n_days = Q.shape
assert isinstance(Q, np.memmap) and Q.mode == "r"
del Q
dates = idx["dates"]; rows_s = idx["row"].astype(np.int64)
assert np.array_equal(net.hyriv[rows_s], idx["hyriv"]), "index rows do not match the network"
pj = json.loads(str(idx["params_json"]))
d0, d1 = np.datetime64(args.start, "D"), np.datetime64(args.end, "D")
per = (dates >= d0) & (dates <= d1); p0 = int(np.argmax(per)); p1 = p0 + int(per.sum())
assert per[p0:p1].all() and per.sum() == p1 - p0 and p1 > p0
log("%s: %d stored rows x %d days, window %s .. %s (%d days), store_min_upland %s km2" % (
    name, n_store, n_days, dates[p0], dates[p1 - 1], p1 - p0, pj.get("store_min_upland")))
t1 = time.time()
mean_s = np.zeros(n_store)
for a in range(0, n_store, args.chunk):
    b = min(n_store, a + args.chunk)
    mm = np.load(QPATH, mmap_mode="r")                 # re-opened per chunk: touched pages leave the working set
    X = np.array(mm[a:b, p0:p1], dtype=np.float32); del mm
    mean_s[a:b] = X.mean(1, dtype=np.float64); del X
routed_mean = np.full(n, np.nan); routed_mean[rows_s] = mean_s
stored = np.zeros(n, dtype=bool); stored[rows_s] = True
log("store pass: %d rows in %.1f s, RSS %.0f MB" % (n_store, time.time() - t1, R.rss_mb() or -1))

# ------------------------------------------------------------------------------------------ 3. member local means, accumulation
t2 = time.time()
if args.member == "merra2":                              # MERRA-2 path unchanged (bitwise the v1 / v1b factors)
    zm = np.load(R.MERRA2_PATH)
    mdates = zm["dates"].astype("datetime64[D]"); mlat = zm["lat"]; mlon = zm["lon"]
    ro = zm["RUNOFF"]; ro += zm["BASEFLOW"]              # [day, lat, lon] mm/day, each key read once
    del zm
    assert np.array_equal(mdates, dates), "member dates differ from the routed dates"
    land = np.isfinite(ro[0])
    np.nan_to_num(ro, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    cm = ro[p0:p1].mean(axis=0, dtype=np.float64)[land]  # window mean per land cell, mm/day
    del ro
    LO, LA = np.meshgrid(mlon, mlat)
    tree = cKDTree(np.c_[LO[land], LA[land]])
    cell = tree.query(np.c_[xm, ym])[1].astype(np.int64) # nearest land cell of the reach midpoint (as in route.py)
    n_land = int(land.sum()); member_label = "MERRA-2"
else:                                                    # ERA5 (8 Sep 2026): the member itself, so the land cells, the
    mem = R.load_member(args.member, verbose=True)       # cKDTree and the dates are exactly those of the routing
    assert np.array_equal(mem.dates, dates), "member dates differ from the routed dates"
    cm = mem.ro[:, p0:p1].mean(axis=1, dtype=np.float64) # window mean per land cell, mm/day
    cell = mem.cells_for(xm, ym)
    n_land = int(mem.ro.shape[0]); member_label = {"era5": "ERA5"}.get(args.member, args.member)
    del mem
cell_agree = float(np.mean(cell[rows_s] == idx["cell"].astype(np.int64)))
fac = 1e6 / 1000.0 / 86400.0
qloc = cm[cell] * catch * fac                             # local-inflow mean, m3/s
order, depth = R.postorder(net)
acc = qloc.copy(); cacc = catch.copy()
for i in order.tolist():                                  # children before parents: acc[i] is final when visited
    j = int(idx_down[i])
    if j >= 0:
        acc[j] += acc[i]; cacc[j] += cacc[i]
rel = routed_mean[rows_s] / np.where(acc[rows_s] > 0, acc[rows_s], np.nan) - 1.0
rel_abs = np.abs(rel[np.isfinite(rel)])
cacc_ok = bool(np.allclose(cacc, rt_cacc, rtol=1e-6, atol=1e-3)) and bool(np.allclose(cacc[rows_s], idx["cacc"], rtol=1e-6, atol=1e-3))
agree = dict(n_stored=int(n_store), n_compared=int(rel_abs.size), max_abs_rel_diff=float(rel_abs.max()),
             median_abs_rel_diff=float(np.median(rel_abs)), p99_abs_rel_diff=float(np.percentile(rel_abs, 99)),
             n_above_1e3=int((rel_abs > 1e-3).sum()), cell_assignment_agreement=cell_agree, cacc_matches_reach_table_and_index=cacc_ok,
             note="routed mean over the window vs direct accumulation of the %s local-inflow means through the sub-tree; " % member_label +
                  "unit-gain reservoirs conserve mass, the residual is the volume shifted across the window edges")
log("%s local means: land cells %d, cell agreement with the index %.4f, accumulation %d reaches; routed vs accumulated mean at "
    "stored reaches: |rel| max %.2e median %.2e p99 %.2e (%d above 1e-3), cacc matches %s, %.1f s" % (
        member_label, n_land, cell_agree, n, rel_abs.max(), np.median(rel_abs), np.percentile(rel_abs, 99), agree["n_above_1e3"], cacc_ok, time.time() - t2))

# external WaterGAP inflow at cut reaches (edge rule v1b): dis x missing upstream area / upland
est_r, cut_r, miss_r = SR.external_inflow_estimate(net, dis, min_miss_km2=args.min_miss)
log("cut reaches (missing upstream area > %.1f km2): %d, missing area %.0f km2, WaterGAP dis at them %.1f m3/s, proportional "
    "external-inflow estimate %.1f m3/s (%s)" % (args.min_miss, int(cut_r.sum()), miss_r[cut_r].sum(), dis[cut_r].sum(), est_r.sum(),
                                                 "subtracted from Y_wg" if not args.no_ext_correction else "NOT subtracted, v1 rule"))

# ------------------------------------------------------------------------------------------ 4. basin balances
ub, inv = np.unique(hyb, return_inverse=True); nb = len(ub)
down_b = np.where(idx_down >= 0, inv[np.clip(idx_down, 0, n - 1)], -1)
is_out = (idx_down < 0) | (down_b != inv)                 # outflow reach of its own basin
cross = is_out & (idx_down >= 0)                          # ... and inflow reach of the downstream basin


def balance(x):
    """sum x(outflow) - sum x(inflow) per basin."""
    return np.bincount(inv[is_out], weights=x[is_out], minlength=nb) - np.bincount(down_b[cross], weights=x[cross], minlength=nb)


x_m = np.where(stored, routed_mean, acc)                  # routed mean where stored, accumulated local means elsewhere
Y_wg = balance(dis); Y_m = balance(x_m); Y_m_acc = balance(acc)
ext = balance(upland - cacc)                              # out-of-box upstream area entering the basin directly, km2
b_ext_dis = np.bincount(inv, weights=est_r, minlength=nb)  # estimated external WaterGAP inflow per basin, m3/s
b_miss = np.bincount(inv, weights=np.where(cut_r, miss_r, 0.0), minlength=nb)
n_cut = np.bincount(inv, weights=cut_r.astype(float), minlength=nb).astype(int)
n_reach = np.bincount(inv, minlength=nb); area = np.bincount(inv, weights=catch, minlength=nb)
n_out = np.bincount(inv[is_out], minlength=nb); n_in = np.bincount(down_b[cross], minlength=nb)
n_used_stored = np.bincount(inv[is_out], weights=stored[is_out].astype(float), minlength=nb) + \
    np.bincount(down_b[cross], weights=stored[cross].astype(float), minlength=nb)
n_used = n_out + n_in
tr_share = np.bincount(inv, weights=catch * in_tr, minlength=nb) / np.where(area > 0, area, 1.0)
# dominant MAIN_RIV system of each basin (largest catch sum) and its name
key = inv.astype(np.int64) * 10 ** 8 + main_riv.astype(np.int64)
uk, kinv = np.unique(key, return_inverse=True)
wsum = np.bincount(kinv, weights=catch)
b_of = uk // 10 ** 8; mr_of = uk % 10 ** 8
o = np.lexsort((-wsum, b_of)); first = np.unique(b_of[o], return_index=True)[1]
b_main = np.zeros(nb, dtype=np.int64); b_main[b_of[o][first]] = mr_of[o][first]
names = {}
for m, nm in zip(main_riv.tolist(), bname.tolist()):
    if nm and m not in names:
        names[m] = nm
b_name = np.array([names.get(int(m), "") for m in b_main], dtype="U24")
b_pf = np.zeros(nb, dtype=np.int64); b_pf[inv] = pf
b_shp_area = np.zeros(nb); b_shp_area[inv] = hyb_area
ym_rel = np.abs(Y_m / np.where(np.abs(Y_m_acc) > 1e-9, Y_m_acc, np.nan) - 1.0)
log("basins: %d level-6 basins, reaches per basin min %d median %d max %d, area km2 min %.0f median %.0f max %.0f; "
    "Y_m (mixed) vs Y_m (accumulated only): |rel| max %.2e median %.2e" % (
        nb, n_reach.min(), np.median(n_reach), n_reach.max(), area.min(), np.median(area), area.max(),
        np.nanmax(ym_rel), np.nanmedian(ym_rel)))

# ------------------------------------------------------------------------------------------ 5. scale factors
ext_on = not args.no_ext_correction
dec = SR.basin_factors(Y_wg, Y_m, area, ext, b_ext_dis, n_reach, b_main, smin=args.smin, smax=args.smax, ym_min=args.ym_min,
                       min_reaches=args.min_reaches, edge_frac=args.edge_frac, ext_dis_frac=args.ext_dis_frac, ext_correction=ext_on)
few, small, nonpos, edge, extflow = dec["few"], dec["small"], dec["nonpos"], dec["edge"], dec["extflow"]
valid, inherited, inherited_from, reason = dec["valid"], dec["inherited"], dec["inherited_from"], dec["reason"]
s, s_raw, s_own, Y_wg_corr = dec["s"], dec["s_raw"], dec["s_own"], dec["Y_wg_corr"]
clip_lo, clip_hi, corrected, s_nat, sys_med = dec["clip_lo"], dec["clip_hi"], dec["corrected"], dec["s_nat"], dec["sys_med"]
rule_name = "v1b (explicit subtraction, edge_frac %.2f, ext_dis_frac %.2f)" % (args.edge_frac, args.ext_dis_frac) if ext_on else \
    "v1 (no subtraction, edge_frac %.2f)" % args.edge_frac
assert np.isfinite(s).all() and (s >= args.smin).all() and (s <= args.smax).all()
s_reach = s[inv].astype(np.float32); f_reach = np.ones(n, dtype=np.float32)
log("scale factors, edge rule %s: %d valid (%d with the external inflow subtracted), %d inherited (%d few reaches, %d Y_m < %.2f, "
    "%d Y_wg%s <= 0, %d edge, %d ext_flow; %d from system, %d national), clipped at %.1f: %d, at %.0f: %d; national area-weighted median s %.3f" % (
        rule_name, valid.sum(), corrected.sum(), inherited.sum(), few.sum(), small.sum(), args.ym_min, nonpos.sum(), "_corr" if ext_on else "",
        edge.sum(), extflow.sum(), (inherited_from == "system").sum(), (inherited_from == "national").sum(), args.smin, clip_lo.sum(),
        args.smax, clip_hi.sum(), s_nat))
# reference table (v1) for the change report
s_ref = np.full(nb, np.nan); ref_status = np.array(["" for _ in range(nb)], dtype="U9"); ref_rows = {}
if args.ref_csv and os.path.exists(args.ref_csv):
    with open(args.ref_csv, newline="") as fr:
        for r in csv.DictReader(fr):
            ref_rows[int(r["hybas6"])] = r
    for k in range(nb):
        r = ref_rows.get(int(ub[k]))
        if r is not None:
            s_ref[k] = float(r["s"]); ref_status[k] = "clipped" if int(r["clipped"]) else ("inherited" if int(r["inherited"]) else "valid")
    log("reference table %s: %d of %d basins matched" % (args.ref_csv, int(np.isfinite(s_ref).sum()), nb))
status = np.where(clip_lo | clip_hi, "clipped", np.where(inherited, "inherited", "valid")).astype("U9")

# ------------------------------------------------------------------------------------------ 6. outputs: npz + csv
meta = dict(member=args.member, tag=args.tag, out_tag=args.out_tag, window=[str(dates[p0]), str(dates[p1 - 1])],
            smin=args.smin, smax=args.smax, ym_min=args.ym_min, min_reaches=args.min_reaches, edge_frac=args.edge_frac,
            ext_dis_frac=args.ext_dis_frac, min_miss_km2=args.min_miss, ext_correction=ext_on, edge_rule=rule_name,
            n_basins=int(nb), n_inherited=int(inherited.sum()), n_corrected=int(corrected.sum()), s_national=s_nat,
            created=time.strftime("%Y-%m-%d %H:%M:%S"),
            note="s per reach = s of its level-6 basin (hybas6); f = fast fraction placeholder (ones: purely multiplicative correction, "
                 "slow reservoir inactive until the GloFAS shape calibration); keys s and f are read by route.load_scale")
npz_path = csv_path = None
if not args.fig_only:
    npz_path = fresh_path(BASE + "/cache/scale_factors_%s.npz" % args.out_tag)
    np.savez(npz_path, hyriv=net.hyriv, s=s_reach, f=f_reach, hybas6=hyb, meta=json.dumps(meta))
    chk = R.load_scale(npz_path, net)                    # (s, f, info) in the current route.py; a bare array in older versions
    chk = chk[0] if isinstance(chk, tuple) else chk
    assert np.allclose(chk, s_reach), "route.load_scale does not read the file back"
    log("wrote %s (hyriv, s, f, hybas6, meta; route.load_scale reads it back)" % npz_path)
    csv_path = fresh_path(BASE + "/tables/scale_factors_lev6_%s.csv" % args.out_tag)
o = np.argsort(ub)
with (open(csv_path, "w", newline="") if csv_path else open(os.devnull, "w")) as fcsv:
    w = csv.writer(fcsv)
    w.writerow(["hybas6", "pfaf6", "basin_name", "main_riv", "area_km2", "hybas6_area_km2", "n_reaches", "n_outflow", "n_inflow",
                "n_boundary_stored", "in_tr_area_share", "Y_wg_m3s", "Y_m_m3s", "Y_m_acc_m3s", "ext_area_km2", "s_raw", "s", "clipped",
                "inherited", "reason", "inherited_from",
                "ext_dis_est_m3s", "Y_wg_corr_m3s", "n_cut_reaches", "s_own", "corrected", "s_ref", "log2_s_over_ref"])
    for k in o:
        w.writerow([int(ub[k]), int(b_pf[k]), b_name[k], int(b_main[k]), round(float(area[k]), 1), round(float(b_shp_area[k]), 1),
                    int(n_reach[k]), int(n_out[k]), int(n_in[k]), int(n_used_stored[k]), round(float(tr_share[k]), 3),
                    round(float(Y_wg[k]), 4), round(float(Y_m[k]), 4), round(float(Y_m_acc[k]), 4), round(float(ext[k]), 1),
                    (round(float(s_raw[k]), 4) if np.isfinite(s_raw[k]) else ""), round(float(s[k]), 4),
                    int(clip_lo[k] or clip_hi[k]), int(inherited[k]), reason[k], inherited_from[k],
                    round(float(b_ext_dis[k]), 4), round(float(Y_wg_corr[k]), 4), int(n_cut[k]),
                    (round(float(s_own[k]), 4) if np.isfinite(s_own[k]) else ""), int(corrected[k]),
                    (round(float(s_ref[k]), 4) if np.isfinite(s_ref[k]) else ""),
                    (round(float(np.log2(s[k] / s_ref[k])), 4) if np.isfinite(s_ref[k]) else "")])
log("wrote %s (%d basins)" % (csv_path, nb) if csv_path else "fig-only run: npz / csv / summary not written")

# ------------------------------------------------------------------------------------------ 7. report numbers
sys_area = {}
for m in np.unique(b_main):
    k = b_main == m
    sys_area[int(m)] = float(area[k].sum())
top = sorted(sys_area.items(), key=lambda kv: -kv[1])[:10]
top_rows = []
for m, A in top:
    k = b_main == m
    kv = k & valid
    top_rows.append(dict(main_riv=int(m), basin_name=names.get(int(m), ""), area_km2=A, n_basins=int(k.sum()), n_inherited=int((k & inherited).sum()),
                         s_area_weighted_mean=float(np.sum(s[k] * area[k]) / area[k].sum()), s_area_weighted_median=wmedian(s[k], area[k]),
                         s_min=float(s[k].min()), s_max=float(s[k].max()),
                         sum_Y_wg_valid=float(Y_wg[kv].sum()), sum_Y_m_valid=float(Y_m[kv].sum()),
                         ratio_sum_valid=(float(Y_wg[kv].sum() / Y_m[kv].sum()) if kv.any() and Y_m[kv].sum() > 0 else None)))
clip_rows = [dict(hybas6=int(ub[k]), basin_name=b_name[k], area_km2=float(area[k]), Y_wg=float(Y_wg[k]), Y_m=float(Y_m[k]), s_raw=float(s_raw[k]),
                  s=float(s[k]), bound=("smin" if clip_lo[k] else "smax")) for k in np.flatnonzero(clip_lo | clip_hi)]
border = edge | extflow | (b_ext_dis > 0) | (ext > 1.0)
edge_rows = [dict(hybas6=int(ub[k]), basin_name=b_name[k], area_km2=float(area[k]), in_tr_share=float(tr_share[k]), ext_area_km2=float(ext[k]),
                  ext_share=float(ext[k] / area[k]) if area[k] > 0 else None, n_cut_reaches=int(n_cut[k]), ext_dis_est=float(b_ext_dis[k]),
                  ext_dis_share_of_Ywg=float(b_ext_dis[k] / Y_wg[k]) if Y_wg[k] > 0 else None, Y_wg=float(Y_wg[k]), Y_wg_corr=float(Y_wg_corr[k]),
                  Y_m=float(Y_m[k]), s_would_be=float(Y_wg[k] / Y_m[k]) if Y_m[k] > 0 else None,
                  s_own_corr=float(s_own[k]) if np.isfinite(s_own[k]) else None, s=float(s[k]), status=str(status[k]), reason=str(reason[k]),
                  inherited_from=str(inherited_from[k]), s_ref=float(s_ref[k]) if np.isfinite(s_ref[k]) else None) for k in np.flatnonzero(border)]
corr_rows = [e for e in edge_rows if corrected[np.searchsorted(ub, e["hybas6"])]]
chg = np.isfinite(s_ref) & (np.abs(np.log2(np.where(np.isfinite(s_ref) & (s_ref > 0), s / np.where(s_ref > 0, s_ref, 1.0), 1.0))) > 1e-3)
change_rows = sorted([dict(hybas6=int(ub[k]), basin_name=b_name[k], main_riv=int(b_main[k]), area_km2=float(area[k]), in_tr_share=float(tr_share[k]),
                           s_ref=float(s_ref[k]), status_ref=str(ref_status[k]), s=float(s[k]), status=str(status[k]), reason=str(reason[k]),
                           ratio_s_over_ref=float(s[k] / s_ref[k]), Y_wg=float(Y_wg[k]), Y_wg_corr=float(Y_wg_corr[k]), Y_m=float(Y_m[k]),
                           ext_share=float(ext[k] / area[k]) if area[k] > 0 else None) for k in np.flatnonzero(chg)],
                     key=lambda e: -abs(np.log2(e["ratio_s_over_ref"])) * e["area_km2"])
report = dict(n_basins=int(nb), n_valid=int(valid.sum()), n_inherited=int(inherited.sum()), share_inherited=float(inherited.mean()),
              share_inherited_area=float(area[inherited].sum() / area.sum()), n_corrected=int(corrected.sum()),
              edge_rule=dict(name=rule_name, ext_correction=ext_on, edge_frac=args.edge_frac, ext_dis_frac=args.ext_dis_frac, min_miss_km2=args.min_miss,
                             n_cut_reaches=int(cut_r.sum()), ext_dis_est_total_m3s=float(est_r.sum()), missing_area_total_km2=float(miss_r[cut_r].sum()),
                             n_border_basins=len(edge_rows), n_corrected=int(corrected.sum()),
                             sum_ext_dis_subtracted_valid=float(b_ext_dis[valid].sum()) if ext_on else 0.0),
              corrected_basins=corr_rows,
              changes_vs_reference=dict(reference=args.ref_csv if ref_rows else "", n_changed=len(change_rows),
                                        n_changed_in_tr=int(sum(1 for e in change_rows if e["in_tr_share"] > 0)),
                                        area_changed_km2=float(sum(e["area_km2"] for e in change_rows)),
                                        area_changed_in_tr_km2=float(sum(e["area_km2"] * e["in_tr_share"] for e in change_rows)),
                                        s_reach_in_tr_mean_ref=float(np.nansum(s_ref[inv][in_tr] * catch[in_tr]) / catch[in_tr].sum()) if ref_rows else None,
                                        s_reach_in_tr_mean=float(np.sum(s_reach[in_tr] * catch[in_tr]) / catch[in_tr].sum()),
                                        rows=change_rows),
              inherit_reasons=dict(few_reaches=int(few.sum()), ym_small=int(small.sum()), ywg_nonpos=int(nonpos.sum()), edge=int(edge.sum()),
                                   ext_flow=int(extflow.sum())),
              inherited_from=dict(system=int((inherited_from == "system").sum()), national=int((inherited_from == "national").sum())),
              s_all_basins=dist(s, area), s_valid_basins=dist(s[valid], area[valid]), s_raw_valid_basins=dist(s_raw[valid], area[valid]),
              s_per_reach_in_tr=dist(s_reach[in_tr].astype(np.float64), catch[in_tr]), s_national_area_weighted_median=s_nat,
              n_clipped=dict(smin=int(clip_lo.sum()), smax=int(clip_hi.sum())), clipped_basins=clip_rows, edge_basins=edge_rows,
              top10_systems=top_rows, agreement_routed_vs_accumulated=agree,
              basin_Ym_mixed_vs_accumulated=dict(max_abs_rel=float(np.nanmax(ym_rel)), median_abs_rel=float(np.nanmedian(ym_rel))),
              n_boundary_reaches=int(is_out.sum()), n_boundary_stored=int(stored[is_out].sum()),
              share_basin_Ym_from_routed_only=float(np.mean(n_used_stored == n_used)))
log("s over all basins: min %.3f p10 %.3f median %.3f p90 %.3f max %.3f (area-weighted median %.3f); valid only: median %.3f" % (
    report["s_all_basins"]["min"], report["s_all_basins"]["p10"], report["s_all_basins"]["median"], report["s_all_basins"]["p90"],
    report["s_all_basins"]["max"], report["s_all_basins"]["area_weighted_median"], report["s_valid_basins"]["median"]))
for r in top_rows:
    log("  %-12s %d area %8.0f km2, %2d basins (%d inherited), s area-weighted mean %.3f median %.3f, range %.2f-%.2f, sum ratio %s" % (
        r["basin_name"] or "(unnamed)", r["main_riv"], r["area_km2"], r["n_basins"], r["n_inherited"], r["s_area_weighted_mean"],
        r["s_area_weighted_median"], r["s_min"], r["s_max"], "%.3f" % r["ratio_sum_valid"] if r["ratio_sum_valid"] else "n/a"))
for r in clip_rows:
    log("  clipped %s: %s %s area %.0f km2, Y_wg %.3f Y_m %.3f, s_raw %.3f -> %.2f" % (
        r["bound"], r["hybas6"], r["basin_name"] or "(unnamed)", r["area_km2"], r["Y_wg"], r["Y_m"], r["s_raw"], r["s"]))
log("border basins (%d with out-of-box upstream area or cut reaches):" % len(edge_rows))
for r in edge_rows:
    log("  %s %-16s area %6.0f km2 (TR %.2f), out-of-box %6.0f km2 = %5.1f %%, ext inflow est %6.2f of Y_wg %7.2f -> Y_wg_corr %7.2f, Y_m %6.2f; "
        "s uncorrected %s, own corrected %s -> %s %.3f%s%s" % (
            r["hybas6"], (r["basin_name"] or "(unnamed)")[:16], r["area_km2"], r["in_tr_share"], r["ext_area_km2"], 100 * (r["ext_share"] or 0),
            r["ext_dis_est"], r["Y_wg"], r["Y_wg_corr"], r["Y_m"], "%.2f" % r["s_would_be"] if r["s_would_be"] is not None else "n/a",
            "%.2f" % r["s_own_corr"] if r["s_own_corr"] is not None else "n/a", r["status"], r["s"],
            " (%s)" % r["reason"] if r["reason"] else "", " [v1 %.3f]" % r["s_ref"] if r["s_ref"] is not None else ""))
if ref_rows:
    cr = report["changes_vs_reference"]
    log("changes vs %s: %d basins changed (%d touching Turkey, %.0f km2 of which %.0f km2 in Turkey); catch-weighted mean s of the reaches "
        "inside Turkey %.3f -> %.3f" % (os.path.basename(args.ref_csv), cr["n_changed"], cr["n_changed_in_tr"], cr["area_changed_km2"],
                                       cr["area_changed_in_tr_km2"], cr["s_reach_in_tr_mean_ref"], cr["s_reach_in_tr_mean"]))
    for e in change_rows:
        log("  %s %-16s %6.0f km2 TR %.2f: s %.3f (%s) -> %.3f (%s%s), ratio %.2f" % (
            e["hybas6"], (e["basin_name"] or "(unnamed)")[:16], e["area_km2"], e["in_tr_share"], e["s_ref"], e["status_ref"], e["s"], e["status"],
            " " + e["reason"] if e["reason"] else "", e["ratio_s_over_ref"]))

# ------------------------------------------------------------------------------------------ 8. figure
fig_path = None
if not args.no_fig:
    import shapefile
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection, LineCollection, PathCollection
    from matplotlib.patches import Rectangle
    from matplotlib.path import Path
    from matplotlib.ticker import FuncFormatter
    from matplotlib.colors import Normalize
    from matplotlib import cm as mcm
    W, E, S, N = 25.0, 45.5, 35.5, 42.5

    def rings_in_box(path):
        rd = shapefile.Reader(path); out = []
        for sh in rd.iterShapes():
            bx = sh.bbox
            if bx[2] < W or bx[0] > E or bx[3] < S or bx[1] > N:
                continue
            pts = np.asarray(sh.points, dtype=np.float64); parts = list(sh.parts) + [len(pts)]
            for a, b in zip(parts[:-1], parts[1:]):
                r = pts[a:b]
                if len(r) < 2 or r[:, 0].max() < W or r[:, 0].min() > E or r[:, 1].max() < S or r[:, 1].min() > N:
                    continue
                out.append(r)
        return out

    t3 = time.time()
    land_rings = rings_in_box(NE_LAND) if os.path.exists(NE_LAND) else []
    border_lines = rings_in_box(NE_BORDERS) if os.path.exists(NE_BORDERS) else []
    tur_rings = rings_in_box(GADM_TUR) if os.path.exists(GADM_TUR) else []
    sgn = [0.5 * np.sum(r[:, 0] * np.roll(r[:, 1], -1) - np.roll(r[:, 0], -1) * r[:, 1]) for r in land_rings]
    outer = [r for r, s_ in zip(land_rings, sgn) if s_ <= 0]; holes = [r for r, s_ in zip(land_rings, sgn) if s_ > 0]
    # level-6 polygons of the basins in the table (pyshp; every ring kept, holes handled by the nonzero winding rule)
    sf = shapefile.Reader(HYBAS_SHP)
    fields = [f_[0] for f_ in sf.fields[1:]]; ih = fields.index("HYBAS_ID")
    want = {int(b): k for k, b in enumerate(ub)}
    paths = []; pval = []; pinh = []; pcor = []; found = set()
    for r_i, rec in enumerate(sf.iterRecords()):
        hid = int(rec[ih])
        if hid not in want:
            continue
        sh = sf.shape(r_i)
        pts = np.asarray(sh.points, dtype=np.float64); parts = list(sh.parts) + [len(pts)]
        verts = []; codes = []
        for a, b in zip(parts[:-1], parts[1:]):
            ring = pts[a:b]
            if len(ring) < 3:
                continue
            verts.append(ring); c = np.full(len(ring), Path.LINETO); c[0] = Path.MOVETO; codes.append(c)
        if not verts:
            continue
        k = want[hid]; found.add(hid)
        paths.append(Path(np.vstack(verts), np.concatenate(codes))); pval.append(np.log2(s[k])); pinh.append(bool(inherited[k]))
        pcor.append(bool(corrected[k]))
    missing = [int(b) for b in ub if int(b) not in found]
    log("map: %d land rings (%d holes), %d border lines, %d GADM rings, %d of %d basin polygons found (%d missing), %.1f s" % (
        len(land_rings), len(holes), len(border_lines), len(tur_rings), len(paths), nb, len(missing), time.time() - t3))
    pval = np.array(pval); pinh = np.array(pinh); pcor = np.array(pcor)
    SEA, LAND, COAST = "#dfe9f2", "#f3f0e8", "#8c8c8c"
    asp = 1.0 / np.cos(np.radians(39.0))
    fig = plt.figure(figsize=(9.6, 4.75), dpi=160)
    ax = fig.add_axes([0.055, 0.075, 0.93, 0.86])
    ax.set_facecolor(SEA)
    if outer:
        ax.add_collection(PolyCollection(outer, facecolors=LAND, edgecolors=COAST, linewidths=0.5, zorder=1))
    if holes:
        ax.add_collection(PolyCollection(holes, facecolors=SEA, edgecolors=COAST, linewidths=0.4, zorder=1.1))
    norm = Normalize(np.log2(args.smin), np.log2(args.smax)); cmap = plt.get_cmap("viridis")
    pc = PathCollection(paths, array=pval, cmap=cmap, norm=norm, edgecolors="#555555", linewidths=0.25, alpha=0.9, zorder=2)
    ax.add_collection(pc)
    if pinh.any():
        ax.add_collection(PathCollection([p for p, h in zip(paths, pinh) if h], facecolors="none", edgecolors="#222222",
                                         linewidths=0.0, hatch="////", zorder=2.2))
    if pcor.any():
        ax.add_collection(PathCollection([p for p, h in zip(paths, pcor) if h], facecolors="none", edgecolors="#222222",
                                         linewidths=0.0, hatch="..", zorder=2.2))
    if border_lines:
        ax.add_collection(LineCollection(border_lines, colors="#a0a0a0", linewidths=0.45, zorder=2.5))
    if tur_rings:
        big = [r for r in tur_rings if len(r) >= 200]
        ax.add_collection(LineCollection(big, colors="#1a1a1a", linewidths=0.7, zorder=2.6))
    if holes:                                             # lakes on top of the basin fill
        ax.add_collection(PolyCollection(holes, facecolors=SEA, edgecolors=COAST, linewidths=0.3, zorder=2.4))
    ax.set_xlim(W, E); ax.set_ylim(S, N); ax.set_aspect(asp)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: "%d E" % v)); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: "%d N" % v))
    ax.set_xticks(np.arange(26, 46, 2)); ax.set_yticks(np.arange(36, 43, 1))
    ax.tick_params(labelsize=7, length=2.5, pad=1.5)
    for s_ in ax.spines.values():
        s_.set_linewidth(0.9); s_.set_color("black")
    ax.set_title("WaterGAP-anchored scale factor s per level-6 basin, %s raw run, %s-%s, edge rule %s" % (
        member_label, str(dates[p0])[:4], str(dates[p1 - 1])[:4], "v1b" if ext_on else "v1"),
                 fontsize=9, pad=4)
    # one legend box on land (Syria / Iraq / SE Turkey, lower right): colour bar, counts, hatch keys
    ax.add_patch(Rectangle((0.615, 0.035), 0.365, 0.285, transform=ax.transAxes, facecolor="white", edgecolor="#333333",
                           linewidth=0.6, alpha=0.92, zorder=4))
    cax = ax.inset_axes([0.64, 0.075, 0.315, 0.033], zorder=5)
    cb = fig.colorbar(mcm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    tk = np.array([0.5, 1, 2, 4, 8, 12]); cb.set_ticks(np.log2(tk)); cb.set_ticklabels(["%g" % t for t in tk])
    cb.ax.tick_params(labelsize=6.5, length=2, pad=1.5); cb.outline.set_linewidth(0.5)
    ax.text(0.7975, 0.29, "s = Y WaterGAP / Y %s (log scale)" % member_label, transform=ax.transAxes, ha="center", va="center", fontsize=7, zorder=6)
    ax.text(0.7975, 0.252, "%d basins, %d valid, median s %.2f, clip %g to %g" % (nb, int(valid.sum()), float(np.median(s)), args.smin, args.smax),
            transform=ax.transAxes, ha="center", va="center", fontsize=6.5, zorder=6)
    ax.add_patch(Rectangle((0.665, 0.195), 0.035, 0.036, transform=ax.transAxes, facecolor="#dddddd", edgecolor="#222222",
                           linewidth=0.4, hatch="////", zorder=6))
    ax.text(0.71, 0.213, "inherited (%d), black line: Turkey" % int(inherited.sum()), transform=ax.transAxes, ha="left", va="center",
            fontsize=6.5, zorder=6)
    ax.add_patch(Rectangle((0.665, 0.145), 0.035, 0.036, transform=ax.transAxes, facecolor="#dddddd", edgecolor="#222222",
                           linewidth=0.4, hatch="..", zorder=6))
    ax.text(0.71, 0.163, "own s, cross-border inflow subtracted (%d)" % int(corrected.sum()), transform=ax.transAxes, ha="left", va="center",
            fontsize=6.5, zorder=6)
    fig_path = fresh_path(BASE + "/figures/fig_scale_factors_lev6_%s.png" % args.out_tag)
    fig.savefig(fig_path, dpi=160); plt.close(fig)
    log("figure: %d basin polygons -> %s" % (len(paths), fig_path))
    report["figure"] = dict(path=fig_path, n_polygons=len(paths), missing_polygons=missing)

# ------------------------------------------------------------------------------------------ 9. summary json
summary = dict(member=args.member, tag=args.tag, out_tag=args.out_tag, created=time.strftime("%Y-%m-%d %H:%M:%S"),
               window=dict(start=str(dates[p0]), end=str(dates[p1 - 1]), n_days=int(p1 - p0)),
               params=dict(smin=args.smin, smax=args.smax, ym_min=args.ym_min, min_reaches=args.min_reaches, edge_frac=args.edge_frac,
                           ext_dis_frac=args.ext_dis_frac, min_miss_km2=args.min_miss, ext_correction=ext_on, edge_rule=rule_name,
                           store_min_upland=pj.get("store_min_upland")),
               report=report, outputs=dict(npz=npz_path, csv=csv_path, figure=fig_path),
               run=dict(seconds=round(time.time() - T0, 1), peak_rss_mb=R.peak_rss_mb()))
if not args.fig_only:
    json_path = fresh_path(BASE + "/tables/scale_factors_lev6_%s_summary.json" % args.out_tag)
    with open(json_path, "w") as f:
        json.dump(jsonable(summary), f, indent=1)
    log("summary -> %s; %.1f s, peak RSS %.0f MB" % (json_path, time.time() - T0, R.peak_rss_mb() or -1))
else:
    log("done (fig-only); %.1f s, peak RSS %.0f MB" % (time.time() - T0, R.peak_rss_mb() or -1))
key = dict(n_basins=int(nb), n_inherited=int(inherited.sum()), share_inherited=round(float(inherited.mean()), 4),
           s_min=report["s_all_basins"]["min"], s_p10=report["s_all_basins"]["p10"], s_median=report["s_all_basins"]["median"],
           s_p90=report["s_all_basins"]["p90"], s_max=report["s_all_basins"]["max"], s_national_wmedian=s_nat,
           n_clip_smin=int(clip_lo.sum()), n_clip_smax=int(clip_hi.sum()), n_edge=int(edge.sum()), n_ext_flow=int(extflow.sum()),
           n_corrected=int(corrected.sum()), edge_rule=rule_name, n_changed_vs_ref=len(change_rows),
           agree_max_rel=agree["max_abs_rel_diff"], peak_rss_mb=R.peak_rss_mb())
print("KEY " + json.dumps(jsonable(key)), flush=True)
LOG.close()
