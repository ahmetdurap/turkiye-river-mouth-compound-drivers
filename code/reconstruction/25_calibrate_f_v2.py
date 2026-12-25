"""25_calibrate_f_v2.py - calibration v2 of the fast fraction f and the slow residence time k_gw per HydroBASINS level-6
basin on the OWN-BASIN LOCAL series against GloFAS-ERA5 v4 (design spec section 2.4, 9 Sep 2026; supersedes
22_calibrate_f.py, whose outputs are kept).

python "<P1_ROOT>/code/25_calibrate_f_v2.py" --member merra2|era5 [--raw-tag v1raw]
       [--scale-file cache/scale_factors_v1b.npz --scale-csv tables/scale_factors_lev6_v1b.csv --window 1981-2024]   (MERRA-2 defaults)
       [--scale-file cache/scale_factors_era5_v1b.npz --scale-csv tables/scale_factors_lev6_era5_v1b.csv --window 1997-2023]  (ERA5 defaults)
       [--kgw-grid 45,90,180] [--fmin 0.2 --fmax 1.0 --fstep 0.05] [--floor 1e-3] [--min-local-mean 1.0] [--min-local-share 0.30]
       [--small-outflow-share 0.05|NONE] [--dam-cap 0.3] [--dams-csv data/dams/dams_bbox.csv] [--reservoir-csv data/dams/reaches_in_reservoirs.csv]
       [--no-reservoir-screen] [--dam-upstream] [--kgw-diag 360,720] [--allow-unpaired-big-inflow] [--glofas-name v1]
       [--out-name <member>_v1d2] [--table-suffix v3] [--no-fig]

Revision 2 (9 Sep 2026, fixer after the calibration-v2 reviews; the previous script is code/_prev/25_calibrate_f_v2_pre_v1d2_2026-09-09.py,
its outputs *_v1d / *_v2.csv are kept).  Default outputs now carry the names <member>_v1d2 (npz, curves, figure) and _v3 (csv, summary).
  * Reservoir screen (review finding 1, an implementation of the spec 2.4 dam rule): a paired outflow reach with an endpoint inside the
    reservoir polygon of a dam >= --dam-cap km3 (data/dams/reaches_in_reservoirs.csv, capacity by gdw_id from --dams-csv) is
    GloFAS-regulated even when the dam itself sits in another basin (Karakaya, Ilisu, Kilickaya cases); reason 'outflow_in_reservoir'.
  * The dam rule reads --dams-csv = dams_bbox.csv (every barrier in the box, any country) instead of dams_tr.csv (Turkey only).
  * The 5 % small-outflow rule is not in spec 2.4 (finding 4) but is KEPT (default --small-outflow-share 0.05) as a representativeness
    rule: a sensitivity pass with the rule replaced by a note (--small-outflow-share NONE; outputs *_v1d2relax / *_v3relax, kept) calibrated
    six more basins, among them the eastern Black Sea coastal basin 2060004290 on its Harsit outflow (f 0.30, k_gw 180 d) although 61 %
    of that basin's yield leaves through small coastal streams; the Rize and Artvin flash floods of 2021 then fell from p97.7 to p65.8.
    The share is reported as small_outflow_share with the flag small_outflow_note (>= 0.05) and the coverage block states what the
    calibrated basins cover.
  * --dam-upstream (finding 2, NOT applied by default because it extends the spec rule 'within the basin' to the whole upstream tree):
    a dam >= --dam-cap anywhere upstream of a used outflow reach makes the basin inherit (reason 'dam_upstream_of_outflow').  The
    capacity upstream of the outflow reaches is always reported (dam_upstream_capacity_km3) so the effect can be read off the table.
  * k_gw bound diagnostics (finding 3, the grid is NOT extended): for every calibrated basin the objective is also evaluated at the
    diagnostic residence times --kgw-diag (default 360, 720 d) over the f grid and, for basins at f = fmin, at f = fmin - fstep; the
    summary reports the share of basins at a k_gw grid end and how many of those at the upper end would still improve (kgw_bounds).
  * Coverage block in the summary (finding 4): share of the Turkish reaches, of their catchment area and of the stored Turkish reaches
    >= 1,000 km2 whose level-6 basin carries a calibrated f; basins with > 50 % of their area in Turkey calibrated / total.

Method (design spec 2.4)
 1. Own-basin local series on BOTH sides.  For a level-6 basin b: outflow reaches = reaches of b whose downstream reach is
    absent or outside b; inflow reaches = reaches outside b whose downstream reach is inside b.  The model local series is
        L_m = sum_{outflow, paired} Q_raw - sum_{inflow, paired} Q_raw        (raw routed store Q_<member>_<raw-tag>, rows by hyriv)
    and the GloFAS local series the same sums on the paired cells (cache/glofas_paired_v1.npy, rows by hyriv).  Every paired
    reach has upland >= 1,000 km2.  Rules: an outflow reach that is unpaired but >= 1,000 km2 makes the basin uncalibrable;
    outflow reaches < 1,000 km2 are skipped on both sides when together they carry less than --small-outflow-share of the
    basin's WaterGAP local yield (sum DIS_AV_CMS over all outflow reaches minus all inflow reaches), else the basin inherits;
    unpaired inflows < 1,000 km2 stay inside "local" on both sides (they are part of the outflow on both sides); an unpaired
    inflow >= 1,000 km2 makes the basin uncalibrable unless --allow-unpaired-big-inflow (symmetric with the outflow rule: a
    reach that large has no GloFAS counterpart, and its water would carry another basin's parameters into the fit).  Negative
    days of the local series (routing lag of the inflow through the basin) are set to zero before anything else.
 2. Eligibility: local mean >= --min-local-mean m3/s (GloFAS local and s_b x raw model local), local mean >= --min-local-share
    x outflow mean on both sides, every used outflow reach complete (reach_table), no dam of >= --dam-cap km3 whose
    reach_hyriv_best lies in the basin (covers "on the basin's own reaches or upstream on the calibration stem inside the
    basin"; GloFAS simulates the operation, the product is naturalised).  Every non-calibrated basin gets a reason string.
 3. Grid: f = fmin..fmax step fstep x k_gw in --kgw-grid (45, 90, 180 d); corrected local  c = s_b [ f L + (1 - f) R_slow(L; k_gw) ]
    with R_slow the daily-mean linear reservoir spun up over the full record; exceedance quantiles Q5, Q50, Q95 over the common
    window (MERRA-2 1981-2024, ERA5 1997-2023, GloFAS-finite days), floored at --floor x mean; objective
        J = [log(Q5/Q50)_c - log(Q5/Q50)_g]^2 + [log(Q50/Q95)_c - log(Q50/Q95)_g]^2 ;
    ties (within 1e-12) go to the larger f, then the smaller k_gw.  The ratios are invariant to s_b.
 4. Inheritance: area-weighted median f and k_gw of the calibrated basins of the basin's MAIN_RIV system, else national.
Outputs (nothing overwritten; an existing name gets a suffix)
  cache/scale_factors_<out-name>.npz            hyriv (network row order), s (copied from the v1b file), f, kgw, hybas6, meta (rules)
  cache/calibration_f_curves_<out-name>.npz     objective [basin, kgw, f] and the log ratios per node
  tables/calibration_f_lev6_<member>_v2.csv     one row per level-6 basin (reach sets, reasons, means, ratios, fit, inheritance)
  tables/calibration_f_lev6_<member>_v2_summary.json
  figures/fig_f_calibration_<member>_v1d.png    (a) f per level-6 polygon with k_gw as hatching and the calibration reaches marked
                                                (colour bar in the Syrian strip south of 36.55 N, keys in the Georgian corner: legends on
                                                land, never over Turkish territory); (b, c) local flow-duration ratios before / after vs
                                                GloFAS.  (--fig-name to choose the name; --fig-only re-renders without rewriting the data)
                                                r3 figure (9 Sep 2026, final pass A, review item 8): no blank band above the map, markers on the
                                                frame line nudged inside; previous script in code/_prev/25_calibrate_f_v2_pre_finalpassA_2026-09-09.py.
                                                r4 figure (10 Sep 2026, figure polish R1 to R9; previous script in code/_prev/25_calibrate_f_v2_pre_polish_2026-09-10.py):
                                                authored at the print size 7.48 x 7.51 in (fonts >= 6.5 pt there; 160 dpi PNG plus vector PDF); short
                                                titles with mathtext f, k_gw, Q5/Q50 and Q50/Q95, statistics moved to the caption (log line 'caption
                                                notes'), no run tags. The r3 colour bar box (Syrian strip 38.5 to 44.45 E) covered calibrated Khabur and
                                                Tigris basins and hid 5 calibration reaches, so the legend is split into three compact keys on
                                                non-Turkish land that cover inherited basins only: vertical f colour bar in the Syrian strip at 37.62 to
                                                38.50 E (the calibrated basins reach 36.54 N at 38.5 E), k_gw hatching in the Greek and Bulgarian corner
                                                west of 26.2 E, inherited basin and calibration reach in Georgia north of 41.72 N. Each key is sized
                                                from its measured text and checked against its R1 zone, Turkish territory, calibrated basins,
                                                calibration markers and land (log lines 'key ...'). Calibration reaches drawn white with a black edge
                                                (colour-blind safe on viridis); panel letters in a box 3 pt above the upper-left corner of each panel;
                                                scatter legends in the first corner that covers no point and does not cross the 1:1 line; checks of
                                                font size, forbidden tokens, dashes, separators, title length, overlaps and key text containment in the
                                                log line 'figure checks'.
                                                r5 figure (10 Sep 2026, the one correction pass after viewing r4): the r4 k_gw key reached 26.21 E
                                                (zone limit 26.2 E); narrower, taller hatch swatches bring it to 26.14 E. r4 files are kept.
                                                r6 figure (10 Sep 2026, fix round of the figure verifier; previous script in
                                                code/_prev/25_calibrate_f_v2_pre_fixround_2026-09-10.py): the three keys covered filled basins of
                                                Bulgaria, Georgia and Syria, so the basin fills, hatching and outlines are masked (clip path) under each
                                                key box plus its margin, and the key boxes are opaque; the inherited-basin swatch is a neutral pale
                                                swatch with the dashed outline labelled "inherited (drawn paler)" (a fixed pale green matched no basin
                                                of the ERA5 map, whose inherited basins are paler versions of their own f colour).
Log: logs/25_calibrate_f_v2_<member>.log (appended)
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_ADANA = (_os.environ.get("ADANA_ROOT") or _P2 + "/external/hydrobasins_src").replace("\\", "/")
import os, sys, json, time, csv, argparse
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.signal import lfilter
import route as R
import scale_rules as SR

BASE = R.BASE
REACH_TABLE = BASE + "/cache/reach_table.npz"
DAMS_CSV = BASE + "/data/dams/dams_bbox.csv"
RESERVOIR_CSV = BASE + "/data/dams/reaches_in_reservoirs.csv"
HYBAS_SHP = _ADANA + "/data/hydrobasins/hybas_eu_lev06_v1c.shp"
MEMBER_DEFAULTS = {
    "merra2": dict(scale_file=BASE + "/cache/scale_factors_v1b.npz", scale_csv=BASE + "/tables/scale_factors_lev6_v1b.csv",
                   window="1981-2024", label="MERRA-2"),
    "era5": dict(scale_file=BASE + "/cache/scale_factors_era5_v1b.npz", scale_csv=BASE + "/tables/scale_factors_lev6_era5_v1b.csv",
                 window="1997-2023", label="ERA5"),
}

ap = argparse.ArgumentParser(description="calibration v2 (own-basin local series) of f and k_gw per level-6 basin against GloFAS flow-duration ratios")
ap.add_argument("--member", default="merra2", choices=["merra2", "era5"])
ap.add_argument("--raw-tag", default="v1raw")
ap.add_argument("--scale-file", default=None); ap.add_argument("--scale-csv", default=None); ap.add_argument("--window", default=None)
ap.add_argument("--kgw-grid", default="45,90,180"); ap.add_argument("--kgw-default", type=float, default=45.0, help="k_gw of the reaches outside the table and of the f-only comparison")
ap.add_argument("--fmin", type=float, default=0.20); ap.add_argument("--fmax", type=float, default=1.00); ap.add_argument("--fstep", type=float, default=0.05)
ap.add_argument("--floor", type=float, default=1e-3, help="quantile floor as a fraction of the series mean")
ap.add_argument("--min-local-mean", type=float, default=1.0, help="m3/s, GloFAS local and corrected model local")
ap.add_argument("--min-local-share", type=float, default=0.30, help="local mean / outflow mean, both sides")
ap.add_argument("--small-outflow-share", default="0.05", help="basins whose small unpaired outflows carry at least this share of the local WaterGAP yield inherit (representativeness rule, default 0.05 as before the revision); NONE = note only (sensitivity variant *relax)")
ap.add_argument("--min-upland-paired", type=float, default=1000.0)
ap.add_argument("--dam-cap", type=float, default=0.3, help="km3")
ap.add_argument("--dams-csv", default=DAMS_CSV, help="barrier table with reach_hyriv_best and capacity_km3 (default dams_bbox.csv: every barrier in the box, any country)")
ap.add_argument("--reservoir-csv", default=RESERVOIR_CSV, help="reaches with an endpoint inside a reservoir polygon (hyriv, gdw_id)")
ap.add_argument("--no-reservoir-screen", action="store_true", help="do not reject basins whose outflow reach lies inside a reservoir >= dam-cap")
ap.add_argument("--dam-upstream", action="store_true", help="also reject basins with a dam >= dam-cap anywhere upstream of a used outflow reach (extends the spec rule beyond the basin; off by default)")
ap.add_argument("--kgw-diag", default="360,720", help="diagnostic k_gw values (days) evaluated after the fit, not part of the grid")
ap.add_argument("--allow-unpaired-big-inflow", action="store_true", help="keep basins with an unpaired inflow >= 1,000 km2 (its water then stays in 'local' on both sides)")
ap.add_argument("--min-days", type=int, default=300)
ap.add_argument("--glofas-name", default="v1")
ap.add_argument("--out-name", default=None, help="default <member>_v1d2")
ap.add_argument("--table-suffix", default="v3", help="suffix of tables/calibration_f_lev6_<member>_<suffix>.csv and its summary json")
ap.add_argument("--chunk", type=int, default=500)
ap.add_argument("--no-fig", action="store_true")
ap.add_argument("--fig-only", action="store_true", help="recompute everything but write only the figure (no npz / curves / csv / json)")
ap.add_argument("--fig-name", default=None, help="figure file name (default fig_f_calibration_<out-name>.png; an existing name gets a suffix)")
args = ap.parse_args()
MD = MEMBER_DEFAULTS[args.member]
scale_file = args.scale_file or MD["scale_file"]; scale_csv = args.scale_csv or MD["scale_csv"]
window = args.window or MD["window"]; out_name = args.out_name or ("%s_v1d2" % args.member)
member_label = MD["label"]
small_share = None if str(args.small_outflow_share).strip().upper() in ("NONE", "OFF", "") else float(args.small_outflow_share)
SMALL_NOTE = 0.05
kgw_diag = np.array(sorted(float(v) for v in args.kgw_diag.split(",") if v.strip()), dtype=np.float64)
y0, y1 = [int(v) for v in window.split("-")]
W0, W1 = np.datetime64("%d-01-01" % y0, "D"), np.datetime64("%d-12-31" % y1, "D")
kgw_grid = np.array(sorted(float(v) for v in args.kgw_grid.split(",") if v.strip()), dtype=np.float64)
f_grid = np.round(np.arange(args.fmin, args.fmax + 1e-9, args.fstep), 6)
nf, nk = len(f_grid), len(kgw_grid)
j_f1 = int(np.argmin(np.abs(f_grid - 1.0))); k_def = int(np.argmin(np.abs(kgw_grid - args.kgw_default)))
T0 = time.time()
for d in ("logs", "tables", "cache", "figures"):
    os.makedirs(BASE + "/" + d, exist_ok=True)
LOG = open(BASE + "/logs/25_calibrate_f_v2_%s.log" % args.member, "a", encoding="utf-8")
LOG.write("\n=== %s  %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), " ".join(sys.argv)))


def log(msg):
    line = time.strftime("%H:%M:%S ") + str(msg)
    print(line, flush=True); LOG.write(line + "\n"); LOG.flush()


def fresh_path(p, suffix="_v"):
    if not os.path.exists(p):
        return p
    root, ext = os.path.splitext(p); k = 2
    while os.path.exists("%s%s%d%s" % (root, suffix, k, ext)):
        k += 1
    return "%s%s%d%s" % (root, suffix, k, ext)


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


def dist(a):
    a = np.asarray(a, dtype=np.float64); a = a[np.isfinite(a)]
    if a.size == 0:
        return dict(n=0)
    return dict(n=int(a.size), min=float(a.min()), p10=float(np.percentile(a, 10)), median=float(np.median(a)),
                mean=float(a.mean()), p90=float(np.percentile(a, 90)), max=float(a.max()))


def read_rows(path, rows, chunk=500):
    """rows of a large float32 .npy store as float64 [len(rows), n_days]; the memmap is re-opened per chunk of at most `chunk`
    sorted rows and released again, so the working set stays at one chunk (design rule for the 1.27 GB stores)."""
    rows = np.asarray(rows, dtype=np.int64)
    order = np.argsort(rows); out = None
    for a in range(0, len(rows), chunk):
        sel = order[a:a + chunk]
        M = np.load(path, mmap_mode="r")
        if out is None:
            out = np.empty((len(rows), M.shape[1]), dtype=np.float64)
        out[sel] = np.asarray(M[rows[sel]], dtype=np.float64)
        del M
    return out


# ------------------------------------------------------------------------------------------ 1. inputs
t = np.load(REACH_TABLE)
rt = {k: t[k] for k in ("hyriv", "hybas6", "idx_down", "upland", "catch", "main_riv", "in_tr", "complete", "basin_name", "pfaf6", "dis",
                        "x_dn", "y_dn", "hybas6_area_km2")}
t.close()
n = len(rt["hyriv"]); hyb = rt["hybas6"]; idn = rt["idx_down"]; upl = rt["upland"]; dis = rt["dis"]; comp = rt["complete"].astype(bool)
net_pos = {int(h): i for i, h in enumerate(rt["hyriv"])}
z = np.load(scale_file)
sf = {k: z[k] for k in z.files}; z.close()
if not np.array_equal(sf["hyriv"], rt["hyriv"]):
    raise ValueError("scale file %s is not in reach_table row order" % scale_file)
s_reach = np.asarray(sf["s"], dtype=np.float64)
sf_meta = json.loads(str(sf["meta"])) if "meta" in sf else {}
log("scale file %s: %d reaches, s mean %.3f, window %s (s copied; f and k_gw recalibrated here)" % (os.path.basename(scale_file), n, s_reach.mean(), sf_meta.get("window")))
brows = []
with open(scale_csv, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        brows.append(r)
brows.sort(key=lambda r: int(r["hybas6"]))
nb = len(brows)
ub = np.array([int(r["hybas6"]) for r in brows], dtype=np.int64)
b_pf = np.array([int(r["pfaf6"]) for r in brows], dtype=np.int64)
b_name = np.array([r["basin_name"] for r in brows])
b_main = np.array([int(r["main_riv"]) for r in brows], dtype=np.int64)
b_area = np.array([float(r["area_km2"]) for r in brows])
b_s = np.array([float(r["s"]) for r in brows])
b_s_inh = np.array([int(r["inherited"]) for r in brows]); b_s_clip = np.array([int(r["clipped"]) for r in brows])
b_trshare = np.array([float(r["in_tr_area_share"]) for r in brows])
b_ywg_csv = np.array([float(r["Y_wg_m3s"]) for r in brows])
bpos = {int(b): k for k, b in enumerate(ub)}
missing_b = set(np.unique(hyb).tolist()) - set(ub.tolist())
if missing_b:
    log("WARNING %d reach basins are not in %s" % (len(missing_b), scale_csv))
log("level-6 table %s: %d basins (%d with inherited s, %d clipped)" % (os.path.basename(scale_csv), nb, int(b_s_inh.sum()), int(b_s_clip.sum())))
# raw routed store (rows read later, chunked)
q_path = BASE + "/cache/routed/Q_%s_%s.npy" % (args.member, args.raw_tag)
zi = np.load(BASE + "/cache/routed/Q_%s_%s_index.npz" % (args.member, args.raw_tag))
idx = {k: zi[k] for k in ("hyriv", "row", "upland", "complete", "dates", "params_json")}; zi.close()
ds = idx["dates"].astype("datetime64[D]"); n_days = len(ds)
spos = {int(h): k for k, h in enumerate(idx["hyriv"])}
pj = json.loads(str(idx["params_json"]))
if pj.get("scale_file"):
    raise ValueError("raw tag %s was run with a scale file (%s): the calibration needs the raw run" % (args.raw_tag, pj.get("scale_file")))
log("raw store Q_%s_%s: %d reaches x %d days (%s .. %s), v %.2f m/s, k_loc %.2f d" % (
    args.member, args.raw_tag, len(idx["hyriv"]), n_days, ds[0], ds[-1], pj.get("v", np.nan), pj.get("k_loc", np.nan)))
# GloFAS paired cache (rows read later, chunked)
g_path = BASE + "/cache/glofas_paired_%s.npy" % args.glofas_name
gz = np.load(BASE + "/cache/glofas_paired_%s_index.npz" % args.glofas_name)
gi = {k: gz[k] for k in ("hyriv", "row", "upland", "uparea", "ratio", "dist_km", "cell_i", "cell_j", "in_tr", "complete", "dates")}
gmeta = json.loads(str(gz["meta_json"])); gz.close()
dg = gi["dates"].astype("datetime64[D]")
gpos = {int(h): q for q, h in enumerate(gi["hyriv"])}
if not np.array_equal(rt["hyriv"][gi["row"]], gi["hyriv"]):
    raise ValueError("GloFAS index rows are not reach_table rows")
paired = np.zeros(n, dtype=bool); paired[gi["row"]] = True
log("GloFAS paired cache %s: %d pairs x %d days (%s .. %s), rule %s, paired upland min %.0f km2, %d distinct cells" % (
    args.glofas_name, len(gi["hyriv"]), len(dg), dg[0], dg[-1], gmeta.get("rule"), float(gi["upland"].min()),
    len(np.unique(gi["cell_i"] * 100000 + gi["cell_j"]))))
ws = (ds >= W0) & (ds <= W1); wg = (dg >= W0) & (dg <= W1)
common = np.intersect1d(ds[ws], dg[wg])
i_s = np.searchsorted(ds, common); i_g = np.searchsorted(dg, common)
if common.size < args.min_days:
    raise ValueError("window %s: only %d common days between the store and GloFAS" % (window, common.size))
slow_coef = [R.reservoir_coefficients(float(k)) for k in kgw_grid]
diag_coef = [R.reservoir_coefficients(float(k)) for k in kgw_diag]
log("window %s: %d common days (%s .. %s); f grid %.2f .. %.2f step %.2f (%d nodes); k_gw grid %s d (diagnostic %s d, not fitted); floor %g x mean; local mean >= %.1f m3/s and >= %.2f x outflow mean; "
    "small outflow share rule %s (note flag at >= %.2f); dams >= %.1f km3 from %s; reservoir screen %s; upstream-dam rule %s; unpaired inflow >= %.0f km2 %s" % (
        window, common.size, common[0], common[-1], args.fmin, args.fmax, args.fstep, nf, ", ".join("%g" % k for k in kgw_grid), ", ".join("%g" % k for k in kgw_diag), args.floor,
        args.min_local_mean, args.min_local_share, ("off" if small_share is None else "< %.2f" % small_share), SMALL_NOTE, args.dam_cap, os.path.basename(args.dams_csv),
        "off" if args.no_reservoir_screen else "on", "ON (extends spec 2.4 beyond the basin)" if args.dam_upstream else "off (spec 2.4 as written)", args.min_upland_paired,
        "allowed (stays in local)" if args.allow_unpaired_big_inflow else "makes the basin uncalibrable"))
# dams >= dam_cap with a network reach: basin of the reach; downstream walk (dam-affected reaches, capacity upstream); capacity by gdw_id
dam_b = {}; n_dam_big = 0; n_dam_unmatched = 0; dam_cap_by_id = {}; dam_name_by_id = {}; n_dam_foreign = 0
dam_aff = np.zeros(n, dtype=bool); cap_up = np.zeros(n); n_dam_up = np.zeros(n, dtype=np.int32)
with open(args.dams_csv, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        try:
            cap = float(r.get("capacity_km3") or "nan")
        except ValueError:
            cap = np.nan
        if np.isfinite(cap):
            dam_cap_by_id[str(r.get("gdw_id", "")).strip()] = cap; dam_name_by_id[str(r.get("gdw_id", "")).strip()] = r.get("name", "")
        if not (np.isfinite(cap) and cap >= args.dam_cap):
            continue
        v = r.get("reach_hyriv_best", "")
        if v in ("", "nan") or int(float(v)) not in net_pos:
            n_dam_unmatched += 1; continue
        n_dam_big += 1
        if "turk" not in (str(r.get("country", "")) + str(r.get("sec_country", ""))).lower():
            n_dam_foreign += 1
        i = net_pos[int(float(v))]
        dam_b.setdefault(int(hyb[i]), []).append((r["name"], cap, int(float(v)), bool(upl[i] >= args.min_upland_paired)))
        j = i; steps = 0
        while j >= 0 and steps < 100000:
            dam_aff[j] = True; cap_up[j] += cap; n_dam_up[j] += 1
            j = int(idn[j]); steps += 1
log("dams >= %.1f km3 (%s): %d snapped to a network reach (%d without; %d outside Turkiye), in %d level-6 basins; %d network reaches at or downstream of one" % (
    args.dam_cap, os.path.basename(args.dams_csv), n_dam_big, n_dam_unmatched, n_dam_foreign, len(dam_b), int(dam_aff.sum())))
# reaches with an endpoint inside the reservoir polygon of a dam >= dam_cap (spec 2.1 'reservoir' flag): GloFAS regulated at that cell
res_cap = np.zeros(n); res_name = np.array([""] * n, dtype="U120"); n_res_rows = 0; n_res_big = 0
if os.path.exists(args.reservoir_csv):
    with open(args.reservoir_csv, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            n_res_rows += 1
            h = int(float(r["hyriv"])); gid = str(r.get("gdw_id", "")).strip()
            cap = dam_cap_by_id.get(gid, np.nan)
            if h in net_pos and np.isfinite(cap) and cap >= args.dam_cap:
                i = net_pos[h]; n_res_big += 1
                if cap > res_cap[i]:
                    res_cap[i] = cap; res_name[i] = "%s %.2f" % (r.get("dam_name") or dam_name_by_id.get(gid, gid), cap)
else:
    log("WARNING reservoir table %s not found: reservoir screen inactive" % args.reservoir_csv)
log("reservoir polygons: %d reach rows in %s, %d of them inside a reservoir >= %.1f km3 (%d distinct reaches)" % (
    n_res_rows, os.path.basename(args.reservoir_csv), n_res_big, args.dam_cap, int((res_cap > 0).sum())))

# ------------------------------------------------------------------------------------------ 2. reach sets per basin
down_hyb = np.where(idn >= 0, hyb[np.clip(idn, 0, n - 1)], -1)
is_out = (idn < 0) | (down_hyb != hyb)
cross = is_out & (idn >= 0)                                   # outflow of hyb[j], inflow of down_hyb[j]
order_b = np.argsort(hyb, kind="stable"); hyb_sorted = hyb[order_b]
starts = np.searchsorted(hyb_sorted, ub); ends = np.searchsorted(hyb_sorted, ub, side="right")
cross_rows = np.flatnonzero(cross); cross_to = down_hyb[cross_rows]
oc = np.argsort(cross_to, kind="stable"); cross_rows_s = cross_rows[oc]; cross_to_s = cross_to[oc]
c_start = np.searchsorted(cross_to_s, ub); c_end = np.searchsorted(cross_to_s, ub, side="right")
big = upl >= args.min_upland_paired
S = dict(out_paired=[], out_small=[], out_unp_big=[], in_all=[], in_paired=[], in_unp_big=[], in_unp_small=[])
B = dict(n_out=np.zeros(nb, int), n_out_paired=np.zeros(nb, int), n_out_small=np.zeros(nb, int), n_out_unp_big=np.zeros(nb, int),
         n_in=np.zeros(nb, int), n_in_paired=np.zeros(nb, int), n_in_unp_big=np.zeros(nb, int), n_in_unp_small=np.zeros(nb, int),
         ywg_local=np.full(nb, np.nan), small_out_dis=np.zeros(nb), small_out_share=np.full(nb, np.nan), unp_in_upland=np.zeros(nb),
         unp_in_big_upland=np.zeros(nb), out_complete=np.ones(nb, bool), n_dams=np.zeros(nb, int), dam_cap=np.zeros(nb), dam_names=np.array([""] * nb, dtype="U200"),
         out_in_res=np.zeros(nb, int), res_names=np.array([""] * nb, dtype="U300"), dam_up_cap=np.full(nb, np.nan), n_dam_up_out=np.zeros(nb, int), small_note=np.zeros(nb, bool))
reason = [[] for _ in range(nb)]
for k in range(nb):
    rows = order_b[starts[k]:ends[k]]
    out = rows[is_out[rows]]
    infl = cross_rows_s[c_start[k]:c_end[k]]
    op = out[paired[out]]; ou = out[~paired[out]]
    osm = ou[~big[ou]]; oub = ou[big[ou]]
    ip = infl[paired[infl]]; iu = infl[~paired[infl]]; iub = iu[big[iu]]; ius = iu[~big[iu]]
    for key, arr in (("out_paired", op), ("out_small", osm), ("out_unp_big", oub), ("in_all", infl), ("in_paired", ip), ("in_unp_big", iub), ("in_unp_small", ius)):
        S[key].append(arr)
    B["n_out"][k] = len(out); B["n_out_paired"][k] = len(op); B["n_out_small"][k] = len(osm); B["n_out_unp_big"][k] = len(oub)
    B["n_in"][k] = len(infl); B["n_in_paired"][k] = len(ip); B["n_in_unp_big"][k] = len(iub); B["n_in_unp_small"][k] = len(ius)
    yw = float(dis[out].sum() - dis[infl].sum()); B["ywg_local"][k] = yw
    B["small_out_dis"][k] = float(dis[osm].sum()); B["small_out_share"][k] = (B["small_out_dis"][k] / yw) if yw > 0 else np.inf
    B["unp_in_upland"][k] = float(upl[iu].sum()); B["unp_in_big_upland"][k] = float(upl[iub].sum())
    B["out_complete"][k] = bool(comp[op].all()) if len(op) else True
    dl = dam_b.get(int(ub[k]), [])
    B["n_dams"][k] = len(dl); B["dam_cap"][k] = float(sum(d[1] for d in dl)); B["dam_names"][k] = "; ".join("%s %.2f" % (d[0], d[1]) for d in dl)
    orv = op[res_cap[op] > 0] if len(op) else op
    B["out_in_res"][k] = len(orv); B["res_names"][k] = "; ".join("%d in %s" % (int(rt["hyriv"][r]), res_name[r]) for r in orv)
    if len(op):
        B["dam_up_cap"][k] = float(cap_up[op].sum()); B["n_dam_up_out"][k] = int(n_dam_up[op].sum())
    B["small_note"][k] = bool(len(osm) and not (B["small_out_share"][k] < SMALL_NOTE))
    if len(op) == 0:
        reason[k].append("no_paired_outflow")
    if len(oub):
        reason[k].append("outflow_unpaired_ge1000")
    if small_share is not None and len(osm) and not (B["small_out_share"][k] < small_share):
        reason[k].append("small_outflow_share_ge%d%%" % round(100 * small_share))
    if len(iub) and not args.allow_unpaired_big_inflow:
        reason[k].append("inflow_unpaired_ge1000")
    if len(op) and not B["out_complete"][k]:
        reason[k].append("outflow_incomplete")
    if dl:
        reason[k].append("dam_in_basin")
    if len(orv) and not args.no_reservoir_screen:
        reason[k].append("outflow_in_reservoir")
    if args.dam_upstream and len(op) and B["n_dam_up_out"][k] > 0:
        reason[k].append("dam_upstream_of_outflow")
pre_ok = np.array([len(r) == 0 for r in reason])
n_small_note_pass = int(np.sum(pre_ok & B["small_note"]))
log("small unpaired outflows carry >= %.2f of the local WaterGAP yield in %d basins (%d of them pass the other topology / dam rules and are calibrated on their paired outflow with the note)" % (
    SMALL_NOTE, int(B["small_note"].sum()), n_small_note_pass))
log("reservoir screen: outflow reach inside a reservoir >= %.1f km3 in %d basins: %s" % (
    args.dam_cap, int((B["out_in_res"] > 0).sum()), "; ".join("%d %s [%s]" % (ub[k], b_name[k][:14], B["res_names"][k]) for k in np.flatnonzero(B["out_in_res"] > 0))))
_up_basins = [k for k in range(nb) if B["n_out_paired"][k] and B["n_dam_up_out"][k] > 0 and not (dam_b.get(int(ub[k])) or B["out_in_res"][k])]
log("dams upstream of the outflow reaches but outside the basin (reported, rule %s): %d basins: %s" % (
    "applied" if args.dam_upstream else "not applied", len(_up_basins), "; ".join("%d %s %.2f km3" % (ub[k], b_name[k][:14], B["dam_up_cap"][k]) for k in _up_basins)))
log("reach sets: %d basins; outflow reaches %d (paired %d, small skipped candidates %d, unpaired >= 1,000 km2 %d); inflow reaches %d (paired %d, unpaired >= 1,000 km2 %d, "
    "unpaired small %d); %d basins pass the topology / dam rules, %d fail: %s" % (
        nb, B["n_out"].sum(), B["n_out_paired"].sum(), B["n_out_small"].sum(), B["n_out_unp_big"].sum(), B["n_in"].sum(), B["n_in_paired"].sum(),
        B["n_in_unp_big"].sum(), B["n_in_unp_small"].sum(), int(pre_ok.sum()), int((~pre_ok).sum()),
        json.dumps({r_: int(sum(1 for k in range(nb) if r_ in reason[k])) for r_ in sorted(set(x for rr in reason for x in rr))})))
chk = np.abs(B["ywg_local"] - b_ywg_csv); log("WaterGAP local yield check vs the v1b table: max |diff| %.4f m3/s (%d basins differ by > 0.01)" % (float(np.nanmax(chk)), int((chk > 0.01).sum())))

# ------------------------------------------------------------------------------------------ 3. series of the needed reaches (read once, chunked)
need = sorted(set(int(rt["hyriv"][r]) for k in np.flatnonzero(pre_ok) for r in np.r_[S["out_paired"][k], S["in_paired"][k]]))
srow = np.array([spos[h] for h in need], dtype=np.int64); grow = np.array([gpos[h] for h in need], dtype=np.int64)
t1 = time.time()
QM = read_rows(q_path, srow, args.chunk)            # [n_need, n_days] raw routed
QG = read_rows(g_path, grow, args.chunk)            # [n_need, n_days_glofas]
mpos = {h: i for i, h in enumerate(need)}
log("read %d reach series from the raw store and the GloFAS cache in %.1f s (%.0f MB), peak RSS %.0f MB" % (
    len(need), time.time() - t1, (QM.nbytes + QG.nbytes) / 2 ** 20, R.peak_rss_mb() or -1))


def local_series(k):
    """(model local full record, GloFAS local full record, model outflow sum, GloFAS outflow sum), unclipped."""
    om = np.array([mpos[int(rt["hyriv"][r])] for r in S["out_paired"][k]]); im = np.array([mpos[int(rt["hyriv"][r])] for r in S["in_paired"][k]], dtype=int)
    out_m = QM[om].sum(0); out_g = QG[om].sum(0)
    in_m = QM[im].sum(0) if len(im) else 0.0; in_g = QG[im].sum(0) if len(im) else 0.0
    return out_m - in_m, out_g - in_g, out_m, out_g


# ------------------------------------------------------------------------------------------ 4. eligibility and grid search
keys = ["f", "kgw", "J1", "Jb", "f_k45", "J_k45", "r1g", "r2g", "r1c1", "r2c1", "r1c", "r2c", "q5g", "q50g", "q95g", "mg", "q5c", "q50c", "q95c", "mc", "q95c1",
        "dry1", "dryb", "dryg", "mean_out_m", "mean_loc_m", "share_m", "mean_out_g", "mean_loc_g", "share_g", "mean_loc_c", "neg_m", "neg_g", "J_fbelow"]
res = {k_: np.full(nb, np.nan) for k_ in keys}
for kd in kgw_diag:
    res["J_kd%g" % kd] = np.full(nb, np.nan); res["f_kd%g" % kd] = np.full(nb, np.nan)
res["n_days"] = np.zeros(nb, int); res["g_floor95"] = np.zeros(nb, bool); res["c_floor95"] = np.zeros(nb, bool); res["g_floor50"] = np.zeros(nb, bool)
res["kmax_falling"] = np.zeros(nb, bool); res["fmin_falling"] = np.zeros(nb, bool)
J = np.full((nb, nk, nf), np.nan); R1 = np.full((nb, nk, nf), np.nan); R2 = np.full((nb, nk, nf), np.nan)
calibrated = np.zeros(nb, bool)
t2 = time.time()
for k in np.flatnonzero(pre_ok):
    Lm_full, Lg_full, Om_full, Og_full = local_series(k)
    Lm_w = Lm_full[i_s]; Om_w = Om_full[i_s]; Lg_w = Lg_full[i_g]; Og_w = Og_full[i_g]
    fin = np.isfinite(Lg_w) & np.isfinite(Og_w)
    res["n_days"][k] = int(fin.sum())
    if fin.sum() < args.min_days:
        reason[k].append("too_few_days"); continue
    s_b = float(b_s[k])
    res["mean_out_m"][k] = Om_w[fin].mean(); res["mean_loc_m"][k] = Lm_w[fin].mean()
    res["mean_out_g"][k] = Og_w[fin].mean(); res["mean_loc_g"][k] = Lg_w[fin].mean()
    res["share_m"][k] = res["mean_loc_m"][k] / res["mean_out_m"][k] if res["mean_out_m"][k] > 0 else np.nan
    res["share_g"][k] = res["mean_loc_g"][k] / res["mean_out_g"][k] if res["mean_out_g"][k] > 0 else np.nan
    res["mean_loc_c"][k] = s_b * res["mean_loc_m"][k]
    res["neg_m"][k] = float(np.mean(Lm_w[fin] < 0)); res["neg_g"][k] = float(np.mean(Lg_w[fin] < 0))
    if not (res["mean_loc_g"][k] >= args.min_local_mean and res["mean_loc_c"][k] >= args.min_local_mean):
        reason[k].append("local_mean_lt%g" % args.min_local_mean)
    if not (res["share_m"][k] >= args.min_local_share):
        reason[k].append("local_share_model_lt%.2f" % args.min_local_share)
    if not (res["share_g"][k] >= args.min_local_share):
        reason[k].append("local_share_glofas_lt%.2f" % args.min_local_share)
    if reason[k]:
        continue
    # clipped local series; slow responses spun up over the full record
    Lm = np.clip(Lm_full, 0.0, None); Lg = np.clip(Lg_w[fin], 0.0, None); Lmw = Lm[i_s][fin]
    q5g, q50g, q95g, mg, fl95, fl50 = SR.fdc_quantiles(Lg, args.floor)
    r1g = np.log(q5g / q50g); r2g = np.log(q50g / q95g)
    res["q5g"][k], res["q50g"][k], res["q95g"][k], res["mg"][k] = q5g, q50g, q95g, mg
    res["g_floor95"][k] = fl95; res["g_floor50"][k] = fl50; res["r1g"][k] = np.exp(r1g); res["r2g"][k] = np.exp(r2g)
    res["dryg"][k] = float(np.mean(Lg <= 0.01 * mg))
    slow_w = []
    for kk in range(nk):
        b0s, b1s, a_s = slow_coef[kk]
        slow_w.append(lfilter([b0s, b1s], [1.0, -a_s], Lm)[i_s][fin])
    Jk, R1k, R2k = SR.joint_objective(Lmw, slow_w, None, s_b, f_grid, kgw_grid, r1g, r2g, args.floor, use_q50q95=True)
    J[k] = Jk; R1[k] = R1k; R2[k] = R2k
    cand = np.argwhere(Jk <= np.nanmin(Jk) + 1e-12)
    o = np.lexsort((kgw_grid[cand[:, 0]], -f_grid[cand[:, 1]], Jk[cand[:, 0], cand[:, 1]]))       # J, then larger f, then smaller k_gw
    kb, jb = int(cand[o[0]][0]), int(cand[o[0]][1])
    fb, kgb = float(f_grid[jb]), float(kgw_grid[kb])
    j45 = int(np.flatnonzero(Jk[k_def] <= np.nanmin(Jk[k_def]) + 1e-12)[-1])
    res["f_k45"][k] = float(f_grid[j45]); res["J_k45"][k] = float(Jk[k_def, j45])
    c = s_b * (fb * Lmw + (1.0 - fb) * slow_w[kb]); c1 = s_b * Lmw
    q5c, q50c, q95c, mc, cfl95, _ = SR.fdc_quantiles(c, args.floor)
    res["f"][k] = fb; res["kgw"][k] = kgb; res["J1"][k] = Jk[k_def, j_f1]; res["Jb"][k] = Jk[kb, jb]
    res["r1c1"][k] = np.exp(R1k[k_def, j_f1]); res["r2c1"][k] = np.exp(R2k[k_def, j_f1]); res["r1c"][k] = np.exp(R1k[kb, jb]); res["r2c"][k] = np.exp(R2k[kb, jb])
    res["q5c"][k], res["q50c"][k], res["q95c"][k], res["mc"][k] = q5c, q50c, q95c, mc
    res["q95c1"][k] = SR.fdc_quantiles(c1, args.floor)[2]; res["c_floor95"][k] = cfl95
    res["dry1"][k] = float(np.mean(c1 <= 0.01 * c1.mean())); res["dryb"][k] = float(np.mean(c <= 0.01 * mc))
    calibrated[k] = True
    # diagnostics beyond the grid (finding 3; the fit itself stays on the grid): objective at the diagnostic k_gw values over the f grid,
    # and at f = fmin - fstep on the fitted k_gw row when f sits at fmin
    if len(kgw_diag):
        slow_d = [lfilter([b0, b1], [1.0, -a_], Lm)[i_s][fin] for (b0, b1, a_) in diag_coef]
        Jd, _, _ = SR.joint_objective(Lmw, slow_d, None, s_b, f_grid, kgw_diag, r1g, r2g, args.floor, use_q50q95=True)
        for kd_i, kd in enumerate(kgw_diag):
            jj = int(np.flatnonzero(Jd[kd_i] <= np.nanmin(Jd[kd_i]) + 1e-12)[-1])
            res["J_kd%g" % kd][k] = float(Jd[kd_i, jj]); res["f_kd%g" % kd][k] = float(f_grid[jj])
        if kgb >= kgw_grid.max() - 1e-9:
            res["kmax_falling"][k] = bool(np.nanmin(Jd) < res["Jb"][k] - 1e-9)
    if fb <= args.fmin + 1e-9 and args.fmin - args.fstep > 0:
        fbelow = args.fmin - args.fstep
        cb_ = s_b * (fbelow * Lmw + (1.0 - fbelow) * slow_w[kb])
        r1b_, r2b_ = SR.fdc_log_ratios(cb_, args.floor)
        res["J_fbelow"][k] = (r1b_ - r1g) ** 2 + (r2b_ - r2g) ** 2
        res["fmin_falling"][k] = bool(res["J_fbelow"][k] < res["Jb"][k] - 1e-9)
reason_str = np.array([",".join(r) for r in reason], dtype="U200")
log("grid search: %d basins calibrated in %.1f s; reasons of the %d others: %s" % (
    int(calibrated.sum()), time.time() - t2, int((~calibrated).sum()),
    json.dumps({r_: int(sum(1 for k in range(nb) if r_ in reason[k])) for r_ in sorted(set(x for rr in reason for x in rr))})))

# ------------------------------------------------------------------------------------------ 5. inheritance
f_b = res["f"].copy(); k_b = res["kgw"].copy()
f_nat = SR.wmedian(f_b[calibrated], b_area[calibrated]) if calibrated.any() else 1.0
k_nat = SR.wmedian(k_b[calibrated], b_area[calibrated]) if calibrated.any() else float(args.kgw_default)
sys_med = {}
for m in np.unique(b_main[calibrated]):
    kk_ = calibrated & (b_main == m)
    sys_med[int(m)] = (SR.wmedian(f_b[kk_], b_area[kk_]), SR.wmedian(k_b[kk_], b_area[kk_]), int(kk_.sum()))
inherited = ~calibrated; inherited_from = np.array([""] * nb, dtype="U8")
for k in np.flatnonzero(inherited):
    m = int(b_main[k])
    if m in sys_med:
        f_b[k], k_b[k] = sys_med[m][0], sys_med[m][1]; inherited_from[k] = "system"
    else:
        f_b[k], k_b[k] = f_nat, k_nat; inherited_from[k] = "national"
at_lo = calibrated & (f_b <= args.fmin + 1e-9); at_hi = calibrated & (f_b >= args.fmax - 1e-9)
k_lo = calibrated & (k_b <= kgw_grid.min() + 1e-9); k_hi = calibrated & (k_b >= kgw_grid.max() - 1e-9)
share_bound = float((at_lo.sum() + at_hi.sum()) / max(int(calibrated.sum()), 1))
share_kbound = float((k_lo.sum() + k_hi.sum()) / max(int(calibrated.sum()), 1))
k_hi_fall = calibrated & k_hi & res["kmax_falling"]; f_lo_fall = calibrated & at_lo & res["fmin_falling"]
const_base = calibrated & k_hi & res["kmax_falling"] & (f_b >= 0.95 - 1e-9)
log("inheritance: national area-weighted median f %.2f, k_gw %.0f d; %d basins inherit (%d system, %d national); f at %.2f: %d, at %.2f: %d (share at an f bound %.1f %%%s); "
    "k_gw at %g d: %d, at %g d: %d (share at a k_gw grid end %.1f %%%s); of those at %g d the objective would still fall at %s d in %d (f >= 0.95 in %d: the constant-baseflow limit of the two-store form); "
    "of those at f = %.2f the objective would still fall at f = %.2f in %d" % (
        f_nat, k_nat, int(inherited.sum()), int((inherited_from == "system").sum()), int((inherited_from == "national").sum()),
        args.fmin, int(at_lo.sum()), args.fmax, int(at_hi.sum()), 100 * share_bound, "; above 25 %: say so in the paper, do not extend the grid" if share_bound > 0.25 else "",
        kgw_grid.min(), int(k_lo.sum()), kgw_grid.max(), int(k_hi.sum()), 100 * share_kbound, "; above 25 %: say so in the paper, do not extend the grid" if share_kbound > 0.25 else "",
        kgw_grid.max(), "/".join("%g" % v for v in kgw_diag), int(k_hi_fall.sum()), int(const_base.sum()), args.fmin, args.fmin - args.fstep, int(f_lo_fall.sum())))
for k in np.flatnonzero(k_hi_fall):
    log("  k_gw end %d %-18s f %.2f k_gw %3.0f J %.4f -> %s" % (ub[k], b_name[k][:18] or "(unnamed)", f_b[k], k_b[k], res["Jb"][k],
                                                            ", ".join("%g d: %.4f (f %.2f)" % (kd, res["J_kd%g" % kd][k], res["f_kd%g" % kd][k]) for kd in kgw_diag)))
for k in np.flatnonzero(f_lo_fall):
    log("  f end   %d %-18s f %.2f k_gw %3.0f J %.4f -> f %.2f: %.4f" % (ub[k], b_name[k][:18] or "(unnamed)", f_b[k], k_b[k], res["Jb"][k], args.fmin - args.fstep, res["J_fbelow"][k]))
f_reach = np.ones(n); kgw_reach = np.full(n, float(args.kgw_default))
fmap = {int(b): (float(f_b[k]), float(k_b[k])) for k, b in enumerate(ub)}
miss_b = 0
for i in range(n):
    v = fmap.get(int(hyb[i]))
    if v is None:
        miss_b += 1
    else:
        f_reach[i], kgw_reach[i] = v
if miss_b:
    log("WARNING %d reaches in basins outside the table keep f = 1, k_gw %.0f d" % (miss_b, args.kgw_default))
tr = rt["in_tr"].astype(bool)
# coverage of the calibrated basins (finding 4): reaches, catchment area and stored reaches >= 1,000 km2 inside Turkiye whose basin carries a calibrated f
calib_set = set(int(b) for b in ub[calibrated]); reach_cal = np.array([int(h) in calib_set for h in hyb])
stored_tr = tr & (upl >= 100.0); big_tr = tr & (upl >= args.min_upland_paired)
tr_majority = b_trshare > 0.5
coverage = dict(share_tr_reaches_calibrated=float(reach_cal[tr].mean()) if tr.any() else None, n_tr_reaches=int(tr.sum()),
                share_tr_catch_area_calibrated=float(rt["catch"][tr & reach_cal].sum() / max(rt["catch"][tr].sum(), 1e-9)),
                share_tr_stored_reaches_calibrated=float(reach_cal[stored_tr].mean()) if stored_tr.any() else None, n_tr_stored=int(stored_tr.sum()),
                share_tr_reaches_ge1000_calibrated=float(reach_cal[big_tr].mean()) if big_tr.any() else None, n_tr_reaches_ge1000=int(big_tr.sum()),
                n_basins_majority_tr=int(tr_majority.sum()), n_basins_majority_tr_calibrated=int((tr_majority & calibrated).sum()),
                n_calibrated_with_paired_inflow=int((calibrated & (B["n_in_paired"] > 0)).sum()), n_calibrated_with_small_outflow_note=int((calibrated & B["small_note"]).sum()),
                note="calibrated basins are those with a paired outflow and no regulated stem; the others inherit the system median, so the calibrated f covers this share of the Turkish network")
log("coverage: Turkish reaches in calibrated basins %.1f %% (of %d), catchment area %.1f %%, stored reaches >= 100 km2 %.1f %%, reaches >= 1,000 km2 %.1f %% (of %d); basins with > 50 %% of their area in Turkiye calibrated %d of %d; "
    "calibrated with a paired inflow %d, with the small-outflow note %d" % (
        100 * coverage["share_tr_reaches_calibrated"], coverage["n_tr_reaches"], 100 * coverage["share_tr_catch_area_calibrated"], 100 * coverage["share_tr_stored_reaches_calibrated"],
        100 * coverage["share_tr_reaches_ge1000_calibrated"], coverage["n_tr_reaches_ge1000"], coverage["n_basins_majority_tr_calibrated"], coverage["n_basins_majority_tr"],
        coverage["n_calibrated_with_paired_inflow"], coverage["n_calibrated_with_small_outflow_note"]))
hist = {("%.2f" % fv): int(np.sum(np.abs(f_b[calibrated] - fv) < 1e-6)) for fv in f_grid}
khist = {("%g" % kv): int(np.sum(np.abs(k_b[calibrated] - kv) < 1e-6)) for kv in kgw_grid}
log("per reach: f mean %.3f (Turkey %.3f), catch-weighted %.3f, %d of %d reaches with f < 1; k_gw catch-weighted mean %.0f d, median %.0f d" % (
    f_reach.mean(), f_reach[tr].mean(), float(np.average(f_reach, weights=rt["catch"])), int((f_reach < 1).sum()), n,
    float(np.average(kgw_reach, weights=rt["catch"])), float(np.median(kgw_reach))))
log("f of the calibrated basins: %s; histogram %s" % (json.dumps(jsonable(dist(f_b[calibrated]))), ", ".join("%s: %d" % kv for kv in hist.items() if kv[1])))
log("k_gw of the calibrated basins: %s; histogram %s" % (json.dumps(jsonable(dist(k_b[calibrated]))), ", ".join("%s d: %d" % kv for kv in khist.items() if kv[1])))
log("objective: median J before (f = 1) %.3f, after %.3f; f-only at %.0f d median %.3f (joint better in %d of %d); median |log error| Q5/Q50 %.3f -> %.3f, Q50/Q95 %.3f -> %.3f" % (
    float(np.nanmedian(res["J1"])), float(np.nanmedian(res["Jb"])), args.kgw_default, float(np.nanmedian(res["J_k45"])),
    int(np.sum(calibrated & (res["Jb"] < res["J_k45"] - 1e-12))), int(calibrated.sum()),
    float(np.nanmedian(np.abs(np.log(res["r1c1"] / res["r1g"])))), float(np.nanmedian(np.abs(np.log(res["r1c"] / res["r1g"])))),
    float(np.nanmedian(np.abs(np.log(res["r2c1"] / res["r2g"])))), float(np.nanmedian(np.abs(np.log(res["r2c"] / res["r2g"]))))))
log("local series of the calibrated basins: model local share of the outflow %s; GloFAS local share %s; negative (clipped) days model %s, GloFAS %s; GloFAS Q95 at the floor in %d, Q50 in %d; "
    "dry-day share (<= 1 %% of the mean): f = 1 median %.3f, calibrated %.3f, GloFAS %.3f" % (
        json.dumps(jsonable(dist(res["share_m"][calibrated]))), json.dumps(jsonable(dist(res["share_g"][calibrated]))),
        json.dumps(jsonable(dist(res["neg_m"][calibrated]))), json.dumps(jsonable(dist(res["neg_g"][calibrated]))),
        int((calibrated & res["g_floor95"]).sum()), int((calibrated & res["g_floor50"]).sum()),
        float(np.nanmedian(res["dry1"][calibrated])), float(np.nanmedian(res["dryb"][calibrated])), float(np.nanmedian(res["dryg"][calibrated]))))
log("mean of the corrected local / GloFAS local at the calibrated basins (diagnostic, not calibrated): %s" % json.dumps(jsonable(dist((res["mean_loc_c"] / res["mean_loc_g"])[calibrated]))))
for k in np.flatnonzero(at_lo | at_hi):
    log("  bound  %d %-18s f %.2f k_gw %3.0f  ratios GloFAS %.2f / %.2f, before %.2f / %.2f, after %.2f / %.2f, J %.3f -> %.3f; local share %.2f / %.2f; %d outflow, %d inflow reaches" % (
        ub[k], b_name[k][:18] or "(unnamed)", f_b[k], k_b[k], res["r1g"][k], res["r2g"][k], res["r1c1"][k], res["r2c1"][k], res["r1c"][k], res["r2c"][k], res["J1"][k], res["Jb"][k],
        res["share_m"][k], res["share_g"][k], B["n_out_paired"][k], B["n_in_paired"][k]))
for k in np.flatnonzero(inherited):
    log("  inherit %d %-18s f %.2f k_gw %3.0f from %s (%d): %s%s" % (ub[k], b_name[k][:18] or "(unnamed)", f_b[k], k_b[k], inherited_from[k], b_main[k], reason_str[k],
                                                                  (" [" + B["dam_names"][k] + "]") if B["dam_names"][k] else ""))
sys_rows = []
for m in np.unique(b_main):
    kk_ = calibrated & (b_main == m)
    if kk_.any():
        nm = b_name[kk_][np.argmax(b_area[kk_])]
        sys_rows.append((int(m), nm, int(kk_.sum()), sys_med[int(m)][0], float(f_b[kk_].min()), float(f_b[kk_].max()), sys_med[int(m)][1], float(k_b[kk_].min()), float(k_b[kk_].max())))
sys_rows.sort(key=lambda r: -r[2])
log("systems (calibrated basins: area-weighted median f [min-max], median k_gw [min-max]): " + "; ".join(
    "%s(%d) %.2f [%.2f-%.2f] %.0f d [%.0f-%.0f]" % (r[1][:14], r[2], r[3], r[4], r[5], r[6], r[7], r[8]) for r in sys_rows[:20]))

# ------------------------------------------------------------------------------------------ 6. outputs
rules = dict(local_series="model: sum of the raw routed series at the basin's paired outflow reaches minus the sum at its paired inflow reaches; GloFAS: the same sums on the paired cells; "
                          "negative days set to zero; outflow reaches < %.0f km2 are skipped on both sides (their share of the local WaterGAP yield is reported as small_outflow_share, note flag at >= %.2f%s)" % (
                              args.min_upland_paired, SMALL_NOTE, "" if small_share is None else "; basins at or above %.2f inherit" % small_share),
             uncalibrable="no paired outflow; an unpaired outflow >= %.0f km2; %s%s; a used outflow reach incomplete; a dam >= %.1f km3 (%s, any country) on the basin's reaches; "
                          "a used outflow reach with an endpoint inside the reservoir polygon of a dam >= %.1f km3 (%s)%s; "
                          "local mean < %g m3/s (GloFAS local or s_b x model local); local mean < %.2f x outflow mean on either side; fewer than %d common days" % (
                              args.min_upland_paired, "" if small_share is None else "small outflows >= %.2f of the local yield; " % small_share,
                              "an unpaired inflow >= %.0f km2 (allowed by flag)" % args.min_upland_paired if args.allow_unpaired_big_inflow else "an unpaired inflow >= %.0f km2" % args.min_upland_paired,
                              args.dam_cap, os.path.basename(args.dams_csv), args.dam_cap, "screen off" if args.no_reservoir_screen else "reservoir screen, spec 2.1 flag",
                              "; a dam >= %.1f km3 anywhere upstream of a used outflow reach (--dam-upstream, beyond spec 2.4)" % args.dam_cap if args.dam_upstream else "",
                              args.min_local_mean, args.min_local_share, args.min_days),
             objective="sum of squared log errors of Q5/Q50 and Q50/Q95 (exceedance quantiles floored at %g x mean) of s_b [f L + (1 - f) R_slow(L; k_gw)] vs the GloFAS local series over %s "
                       "(GloFAS-finite days); grid f %.2f..%.2f step %.2f x k_gw %s d; ties to the larger f, then the smaller k_gw" % (
                           args.floor, window, args.fmin, args.fmax, args.fstep, ", ".join("%g" % v for v in kgw_grid)),
             inheritance="area-weighted median f and k_gw of the calibrated basins of the MAIN_RIV system, else national")
meta = dict(member=args.member, raw_tag=args.raw_tag, out_name=out_name, scale_file=scale_file, scale_csv=scale_csv, window=[str(W0), str(W1)], n_common_days=int(common.size),
            kgw_grid=[float(v) for v in kgw_grid], kgw_default=float(args.kgw_default), f_grid=[float(v) for v in f_grid], floor_frac=args.floor, glofas_cache=args.glofas_name,
            min_local_mean=args.min_local_mean, min_local_share=args.min_local_share, small_outflow_share=(None if small_share is None else small_share), small_outflow_note=SMALL_NOTE,
            dam_cap_km3=args.dam_cap, dams_csv=args.dams_csv, reservoir_csv=args.reservoir_csv, reservoir_screen=not args.no_reservoir_screen, dam_upstream_rule=bool(args.dam_upstream),
            kgw_diag=[float(v) for v in kgw_diag],
            allow_unpaired_big_inflow=bool(args.allow_unpaired_big_inflow), n_basins=int(nb), n_calibrated=int(calibrated.sum()), n_inherited=int(inherited.sum()),
            n_at_fmin=int(at_lo.sum()), n_at_fmax=int(at_hi.sum()), share_at_f_bound=share_bound, n_kgw_at_min=int(k_lo.sum()), n_kgw_at_max=int(k_hi.sum()), share_at_kgw_bound=share_kbound,
            f_national_wmedian=float(f_nat), kgw_national_wmedian=float(k_nat), s_meta=sf_meta, rules=rules,
            calibration="v2 revision 2 (design spec 2.4, own-basin local series; 9 Sep 2026 fixer: reservoir screen, dams of the whole box, small-outflow rule replaced by a note, k_gw bound diagnostics)",
            engine_slow_path="R_slow(R_fast(q)): slow store fed by the fast response (route.local_corrected)", created=time.strftime("%Y-%m-%d %H:%M:%S"),
            note="s per reach copied from the v1b file; f and kgw per reach = calibrated (or inherited) fast fraction and slow residence time of its level-6 basin; keys s, f, kgw, hyriv are read by route.load_scale")
npz_path = curves_path = csv_path = json_path = None
if not args.fig_only:
    npz_path = fresh_path(BASE + "/cache/scale_factors_%s.npz" % out_name)
    np.savez(npz_path, hyriv=rt["hyriv"], s=s_reach, f=f_reach, kgw=kgw_reach, hybas6=hyb, meta=json.dumps(jsonable(meta)))
    net = R.load_network()
    s_chk, f_chk, info_chk = R.load_scale(npz_path, net)
    assert np.allclose(s_chk, s_reach) and np.allclose(f_chk, f_reach) and np.allclose(info_chk["kgw_reach"], kgw_reach), "route.load_scale does not read the file back"
    log("wrote %s (hyriv, s, f, kgw, hybas6, meta): load_scale reads it back, %d matched, f mean %.3f, %d reaches with f < 1, kgw on %d reaches" % (
        npz_path, info_chk["n_matched"], info_chk["f_mean_net"], info_chk["n_f_lt1_net"], info_chk["n_kgw_reach"]))
    del net
    curves_path = fresh_path(BASE + "/cache/calibration_f_curves_%s.npz" % out_name)
    np.savez(curves_path, hybas6=ub, f_grid=f_grid, kgw_grid=kgw_grid, objective=J, ratio1=R1, ratio2=R2, calibrated=calibrated, f=f_b, kgw=k_b)
    log("wrote %s" % curves_path)
    csv_path = fresh_path(BASE + "/tables/calibration_f_lev6_%s_%s.csv" % (args.member, args.table_suffix))
else:
    log("fig-only run: npz / curves / csv / summary not written")
diag_cols = []
for kd in kgw_diag:
    diag_cols += ["objective_kgw%g" % kd, "f_kgw%g" % kd]
cols = ["hybas6", "pfaf6", "basin_name", "main_riv", "area_km2", "in_tr_area_share", "s_v1b", "s_inherited", "s_clipped",
        "calibrated", "reason", "inherited_from", "f", "kgw", "at_bound", "at_fmin", "at_fmax", "kgw_at_grid_end", "kgw_max_still_falling", "fmin_still_falling", "objective_f_below_fmin"] + diag_cols + [
        "f_kgw45", "objective_kgw45",
        "n_outflow", "n_outflow_paired", "n_outflow_small", "small_outflow_dis_m3s", "small_outflow_share", "small_outflow_note", "n_outflow_unpaired_ge1000",
        "n_inflow", "n_inflow_paired", "n_inflow_unpaired_ge1000", "n_inflow_unpaired_small", "unpaired_inflow_upland_km2", "unpaired_inflow_big_upland_km2",
        "outflow_complete", "n_dams_ge_cap", "dam_capacity_km3", "dams", "n_outflow_in_reservoir", "reservoirs", "n_dams_upstream_of_outflow", "dam_upstream_capacity_km3",
        "outflow_hyriv", "inflow_hyriv", "Y_wg_local_m3s", "n_days",
        "mean_outflow_model_raw", "mean_local_model_raw", "local_share_model", "mean_outflow_glofas", "mean_local_glofas", "local_share_glofas", "mean_local_corrected",
        "neg_day_share_model", "neg_day_share_glofas",
        "Q5_Q50_glofas", "Q50_Q95_glofas", "Q5_Q50_f1", "Q50_Q95_f1", "Q5_Q50_calib", "Q50_Q95_calib", "objective_f1", "objective_calib",
        "Q5_glofas", "Q50_glofas", "Q95_glofas", "mean_glofas_local_clipped", "Q5_calib", "Q50_calib", "Q95_calib", "mean_calib", "Q95_f1",
        "dry_share_f1", "dry_share_calib", "dry_share_glofas", "glofas_q95_floor_hit", "glofas_q50_floor_hit", "calib_q95_floor_hit"]


def fmt(v, nd=4):
    if isinstance(v, (np.bool_, bool)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        return "" if not np.isfinite(v) else round(float(v), nd)
    if isinstance(v, np.integer):
        return int(v)
    return v


with (open(csv_path, "w", newline="", encoding="utf-8") if csv_path else open(os.devnull, "w")) as f:
    w = csv.writer(f); w.writerow(cols)
    for k in range(nb):
        w.writerow([fmt(v) for v in [
            ub[k], b_pf[k], b_name[k], b_main[k], round(b_area[k], 1), b_trshare[k], b_s[k], b_s_inh[k], b_s_clip[k],
            calibrated[k], reason_str[k], inherited_from[k], f_b[k], k_b[k], (at_lo[k] or at_hi[k]), at_lo[k], at_hi[k], (k_lo[k] or k_hi[k]), res["kmax_falling"][k], res["fmin_falling"][k], res["J_fbelow"][k]]
            + [v for kd in kgw_diag for v in (res["J_kd%g" % kd][k], res["f_kd%g" % kd][k])] + [
            res["f_k45"][k], res["J_k45"][k],
            B["n_out"][k], B["n_out_paired"][k], B["n_out_small"][k], B["small_out_dis"][k], B["small_out_share"][k], B["small_note"][k], B["n_out_unp_big"][k],
            B["n_in"][k], B["n_in_paired"][k], B["n_in_unp_big"][k], B["n_in_unp_small"][k], B["unp_in_upland"][k], B["unp_in_big_upland"][k],
            B["out_complete"][k], B["n_dams"][k], B["dam_cap"][k], B["dam_names"][k], B["out_in_res"][k], B["res_names"][k], B["n_dam_up_out"][k], B["dam_up_cap"][k],
            ";".join(str(int(rt["hyriv"][r])) for r in S["out_paired"][k]), ";".join(str(int(rt["hyriv"][r])) for r in S["in_paired"][k]), B["ywg_local"][k], res["n_days"][k],
            res["mean_out_m"][k], res["mean_loc_m"][k], res["share_m"][k], res["mean_out_g"][k], res["mean_loc_g"][k], res["share_g"][k], res["mean_loc_c"][k],
            res["neg_m"][k], res["neg_g"][k],
            res["r1g"][k], res["r2g"][k], res["r1c1"][k], res["r2c1"][k], res["r1c"][k], res["r2c"][k], res["J1"][k], res["Jb"][k],
            res["q5g"][k], res["q50g"][k], res["q95g"][k], res["mg"][k], res["q5c"][k], res["q50c"][k], res["q95c"][k], res["mc"][k], res["q95c1"][k],
            res["dry1"][k], res["dryb"][k], res["dryg"][k], res["g_floor95"][k], res["g_floor50"][k], res["c_floor95"][k]]])
if csv_path:
    log("wrote %s (%d basins)" % (csv_path, nb))

# ------------------------------------------------------------------------------------------ 7. figure
fig_path = None
caption_notes = None
if not args.no_fig:
    import re
    import shapefile
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection, PathCollection, LineCollection
    from matplotlib.patches import Rectangle
    from matplotlib.path import Path
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    from matplotlib.text import Text
    from matplotlib.transforms import ScaledTranslation
    from matplotlib import cm as mcm
    import map_helpers as MH
    MH.apply_paper_style()
    t3 = time.time()
    sfh = shapefile.Reader(HYBAS_SHP)
    fields = [f_[0] for f_ in sfh.fields[1:]]; ih = fields.index("HYBAS_ID")
    paths = []; pk = []
    for r_i, rec in enumerate(sfh.iterRecords()):
        hid = int(rec[ih])
        if hid not in bpos:
            continue
        sh = sfh.shape(r_i)
        pts = np.asarray(sh.points, dtype=np.float64); parts = list(sh.parts) + [len(pts)]
        verts = []; codes = []
        for a_, b_ in zip(parts[:-1], parts[1:]):
            ring = pts[a_:b_]
            if len(ring) < 3:
                continue
            verts.append(ring); c_ = np.full(len(ring), Path.LINETO); c_[0] = Path.MOVETO; codes.append(c_)
        if not verts:
            continue
        paths.append(Path(np.vstack(verts), np.concatenate(codes))); pk.append(bpos[hid])
    pk = np.array(pk); pval = f_b[pk]; pkg = k_b[pk]; pinh = inherited[pk]; pcal = calibrated[pk]
    log("map: %d of %d basin polygons found, %.1f s" % (len(paths), nb, time.time() - t3))
    land_rings = MH.rings_in_box(MH.NE_LAND) if os.path.exists(MH.NE_LAND) else []
    sgn = [0.5 * np.sum(r[:, 0] * np.roll(r[:, 1], -1) - np.roll(r[:, 0], -1) * r[:, 1]) for r in land_rings]
    land_outer = [r for r, s_ in zip(land_rings, sgn) if s_ <= 0]
    holes = [r for r, s_ in zip(land_rings, sgn) if s_ > 0]
    tur_rings = MH.rings_in_box(MH.GADM_TUR) if os.path.exists(MH.GADM_TUR) else []
    # r4 figure (10 Sep 2026, figure polish): authored at the print size (7.48 in wide, double column); denser hatching for the smaller basins
    HATCH = {}
    for kv, hch in zip(kgw_grid, ["", "///", "xxx", "+++", "ooo"]):
        HATCH[float(kv)] = hch
    FIG_W = 7.48
    MAP_L, MAP_W = 0.40, 6.94                                           # inches; the map height follows from the fixed aspect at 39 N
    MAP_H = MAP_W * ((MH.N - MH.S) / (MH.E - MH.W)) / np.cos(np.radians(39.0))
    TOP_PAD, LET_ROW, TICK_ROW, GAP_ROW = 0.10, 0.30, 0.17, 0.10
    SC_L, SC_W, SC_GAP, SC_H, SC_BOT, BOT_PAD = 0.60, 3.00, 0.70, 3.00, 0.42, 0.07
    FIG_H = TOP_PAD + LET_ROW + MAP_H + TICK_ROW + GAP_ROW + LET_ROW + SC_H + SC_BOT + BOT_PAD
    IN_LON = MAP_W / (MH.E - MH.W); IN_LAT = MAP_H / (MH.N - MH.S)      # inches per degree on the printed map
    fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=160)
    renderer = fig.canvas.get_renderer()
    ax = fig.add_axes([MAP_L / FIG_W, (FIG_H - TOP_PAD - LET_ROW - MAP_H) / FIG_H, MAP_W / FIG_W, MAP_H / FIG_H])
    MH.draw_basemap(ax)
    norm = Normalize(args.fmin, args.fmax); cmap = plt.get_cmap("viridis")
    ax.add_collection(PathCollection(paths, array=pval, cmap=cmap, norm=norm, edgecolors="#555555", linewidths=0.3, alpha=0.9, zorder=2))
    for kv, hch in HATCH.items():
        sel_ = [p for p, kg_ in zip(paths, pkg) if abs(kg_ - kv) < 1e-6]
        if sel_ and hch:
            ax.add_collection(PathCollection(sel_, facecolors="none", edgecolors="#1a1a1a", linewidths=0.0, hatch=hch, zorder=2.2))
    if pinh.any():
        ax.add_collection(PathCollection([p for p, h in zip(paths, pinh) if h], facecolors="white", edgecolors="#333333", linewidths=0.5, linestyles="dashed", alpha=0.45, zorder=2.3))
    if holes:
        ax.add_collection(PolyCollection(holes, facecolors=MH.SEA, edgecolors=MH.COAST, linewidths=0.3, zorder=2.4))
    if tur_rings:
        ax.add_collection(LineCollection([r for r in tur_rings if len(r) >= 200], colors="#1a1a1a", linewidths=0.7, zorder=2.6))
    cal_rows = [r for k in np.flatnonzero(calibrated) for r in S["out_paired"][k]]
    cx = np.array([rt["x_dn"][r] for r in cal_rows]); cy = np.array([rt["y_dn"][r] for r in cal_rows])
    cy_pl = np.clip(cy, MH.S + 0.07, MH.N - 0.07); nudged = np.flatnonzero(cy_pl != cy)
    if len(nudged):
        log("calibration reach markers nudged inside the frame: %d (%s)" % (len(nudged), ", ".join("%d at %.3f N drawn at %.2f N" % (int(rt["hyriv"][cal_rows[j]]), cy[j], cy_pl[j]) for j in nudged)))
    MK_S = 9.0                                                          # marker area (pt^2): 3 pt wide at print size
    ax.scatter(cx, cy_pl, s=MK_S, marker="o", facecolors="white", edgecolors="black", linewidths=0.6, zorder=3.5)
    ax.set_title("Fast fraction $f$ and slow residence time $k_{gw}$, %s" % member_label, fontsize=MH.FS_TITLE, pad=6)
    MH.box_panel(ax)

    def letter_above(ax_, txt):
        """boxed panel letter just above the upper-left corner of a panel: the box (pad 0.25 x 9 pt) starts at the left spine and its
        lower edge sits 3 pt above the top spine, so it touches neither the panel nor what is drawn in it."""
        pad_pt = 0.25 * MH.FS_TITLE
        tr = ax_.transAxes + ScaledTranslation(pad_pt / 72.0, (pad_pt + 3.0) / 72.0, fig.dpi_scale_trans)
        return ax_.text(0.0, 1.0, txt, transform=tr, ha="left", va="bottom", fontsize=MH.FS_TITLE, fontweight="bold", zorder=8,
                        bbox=dict(boxstyle="square,pad=0.25", facecolor="white", edgecolor="#333333", linewidth=0.6))

    letters = [letter_above(ax, "(a)")]

    def text_w_in(t):
        return t.get_window_extent(renderer).width / fig.dpi

    # three compact keys on non-Turkish land (R1 zones of 10 Sep 2026): each is sized from its measured text, drawn opaque and
    # checked against the zone, Turkish territory, the calibrated basins, the calibration markers and land (log lines 'key ...')
    KEY_ZONES = {"syria_iraq_strip": [(37.6, 35.5, 45.3, 36.55)],
                 "georgia_armenia_corner": [(41.9, 41.65, 43.0, 42.5), (43.3, 41.25, 45.5, 42.5), tuple(MH.LEGEND_ZONES_DEG["georgia_north_of_border"])],
                 "greece_west_of_26.2E": [(25.0, 41.0, 26.2, 42.5)]}
    KEY_MARGIN_IN = 0.025
    PAD_IN, SW_W_IN, SW_H_IN, GAP_IN, ROW_IN = 0.035, 0.14, 0.085, 0.035, 0.125
    key_items = {}
    # (1) f colour bar, vertical, in the Syrian strip west of the calibrated Khabur and Tigris basins (they reach 36.54 N at 38.5 E)
    tmp_ = ax.text(0, 0, "0.6", fontsize=MH.FS_LEGEND); lab_w = text_w_in(tmp_); tmp_.remove()
    BAR_W_IN, TICK_IN = 0.075, (2.0 + 1.2) / 72.0
    KF_W = PAD_IN + BAR_W_IN + TICK_IN + lab_w + 0.02
    KEY_F = (37.62, 35.54, 37.62 + KF_W / IN_LON, 36.46)
    MH.deg_box(ax, *KEY_F, zorder=5, alpha=1.0)
    bar_x0 = KEY_F[0] + PAD_IN / IN_LON; bar_w = BAR_W_IN / IN_LON
    bar_y0 = KEY_F[1] + 0.068 / IN_LAT; bar_y1 = KEY_F[3] - 0.125 / IN_LAT
    cax = ax.inset_axes([bar_x0, bar_y0, bar_w, bar_y1 - bar_y0], transform=ax.transData, zorder=6)
    cb = fig.colorbar(mcm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="vertical")
    cb.set_ticks([0.2, 0.6, 1.0]); cb.set_ticks([0.4, 0.8], minor=True)
    cb.ax.tick_params(which="major", labelsize=MH.FS_LEGEND, length=2.0, width=0.5, pad=1.2)
    cb.ax.tick_params(which="minor", length=1.3, width=0.4)
    cb.outline.set_linewidth(0.5)
    t_f = ax.text(bar_x0 + bar_w / 2, KEY_F[3] - (0.025 + 0.044) / IN_LAT, "$f$", ha="center", va="center", fontsize=MH.FS_LEGEND, zorder=6)
    key_items["f"] = dict(box=KEY_F, zone="syria_iraq_strip", texts=[t_f], colorbar=cb)
    # (2) k_gw hatching in the Greek and Bulgarian corner west of 26.2 E (only the residence times that occur)
    present = [kv for kv in HATCH if np.any(np.abs(k_b - kv) < 1e-6)]
    t_h = ax.text(0, 0, "$k_{gw}$ (d)", ha="center", va="center", fontsize=MH.FS_LEGEND, zorder=6)
    t_rows = [ax.text(0, 0, "%g" % kv, ha="left", va="center", fontsize=MH.FS_LEGEND, zorder=6) for kv in present]
    # r5: narrower and taller swatches, smaller right pad (the r4 key reached 26.21 E, the zone ends at 26.2 E; taller swatches show more hatch lines)
    KW_SW_W, KW_SW_H, KW_GAP, KW_ROW, KW_RPAD = 0.13, 0.10, 0.03, 0.14, 0.02
    KK_W = max(PAD_IN + KW_SW_W + KW_GAP + max(text_w_in(t) for t in t_rows) + KW_RPAD, text_w_in(t_h) + 2 * PAD_IN)
    KK_H = 0.19 + KW_ROW * (len(present) - 1) + KW_SW_H / 2 + 0.03
    KEY_K = (25.06, 42.44 - KK_H / IN_LAT, 25.06 + KK_W / IN_LON, 42.44)
    MH.deg_box(ax, *KEY_K, zorder=5, alpha=1.0)
    t_h.set_position(((KEY_K[0] + KEY_K[2]) / 2, KEY_K[3] - (0.025 + 0.05) / IN_LAT))
    for q_, (kv, t_) in enumerate(zip(present, t_rows)):
        yc = KEY_K[3] - (0.19 + KW_ROW * q_) / IN_LAT
        ax.add_patch(Rectangle((KEY_K[0] + PAD_IN / IN_LON, yc - KW_SW_H / IN_LAT / 2), KW_SW_W / IN_LON, KW_SW_H / IN_LAT, facecolor="#dddddd", edgecolor="#1a1a1a",
                               linewidth=0.4, hatch=HATCH[kv], zorder=6))
        t_.set_position((KEY_K[0] + (PAD_IN + KW_SW_W + KW_GAP) / IN_LON, yc))
    key_items["kgw"] = dict(box=KEY_K, zone="greece_west_of_26.2E", texts=[t_h] + t_rows)
    # (3) inherited basin and calibration reach in Georgia north of 41.72 N
    t_i = ax.text(0, 0, "inherited (drawn paler)", ha="left", va="center", fontsize=MH.FS_LEGEND, zorder=6.3)   # fix round 10 Sep 2026
    t_c = ax.text(0, 0, "calibration reach", ha="left", va="center", fontsize=MH.FS_LEGEND, zorder=6.3)
    KI_W = PAD_IN + SW_W_IN + GAP_IN + max(text_w_in(t_i), text_w_in(t_c)) + 0.03
    KI_H = 0.0725 + ROW_IN + SW_H_IN / 2 + 0.03
    KEY_I = (45.43 - KI_W / IN_LON, 42.44 - KI_H / IN_LAT, 45.43, 42.44)
    MH.deg_box(ax, *KEY_I, zorder=5, alpha=1.0)
    sx0 = KEY_I[0] + PAD_IN / IN_LON; y_a = KEY_I[3] - 0.0725 / IN_LAT; y_b = y_a - ROW_IN / IN_LAT
    # fix round 10 Sep 2026: a neutral pale swatch with the dashed outline of the inherited basins (their fill is their own f colour drawn
    # paler, so a coloured swatch matched no basin on the ERA5 map); the label says how they are drawn
    ax.add_patch(Rectangle((sx0, y_a - SW_H_IN / IN_LAT / 2), SW_W_IN / IN_LON, SW_H_IN / IN_LAT, facecolor="#f0f0f0", edgecolor="#333333", linewidth=0.5,
                           linestyle="dashed", zorder=6.1))
    ax.scatter([sx0 + SW_W_IN / IN_LON / 2], [y_b], s=MK_S, marker="o", facecolors="white", edgecolors="black", linewidths=0.6, zorder=6.2)
    t_i.set_position((sx0 + (SW_W_IN + GAP_IN) / IN_LON, y_a)); t_c.set_position((sx0 + (SW_W_IN + GAP_IN) / IN_LON, y_b))
    key_items["inherited"] = dict(box=KEY_I, zone="georgia_armenia_corner", texts=[t_i, t_c])
    # fix round 10 Sep 2026: basin fills, k_gw hatching and the inherited overlay are masked (clip path) under every key box plus its margin
    from matplotlib.patches import PathPatch
    _sq = [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY]
    _v = [(MH.W - 5, MH.S - 5), (MH.E + 5, MH.S - 5), (MH.E + 5, MH.N + 5), (MH.W - 5, MH.N + 5), (MH.W - 5, MH.S - 5)]; _c = list(_sq)
    for _b in (KEY_F, KEY_K, KEY_I):
        _mx, _my = KEY_MARGIN_IN / IN_LON, KEY_MARGIN_IN / IN_LAT
        _x0, _y0, _x1, _y1 = _b[0] - _mx, _b[1] - _my, _b[2] + _mx, _b[3] + _my
        _v += [(_x0, _y0), (_x0, _y1), (_x1, _y1), (_x1, _y0), (_x0, _y0)]; _c += _sq           # holes run clockwise
    key_clip = PathPatch(Path(_v, _c), transform=ax.transData, facecolor="none", edgecolor="none")
    n_masked = 0
    for c_ in ax.collections:
        if isinstance(c_, PathCollection) and 1.9 < c_.get_zorder() < 2.35:
            c_.set_clip_path(key_clip); n_masked += 1
    log("key masks: %d basin collections (fill, hatching, inherited overlay) clipped out under the 3 key boxes plus %.3f in" % (n_masked, KEY_MARGIN_IN))
    cal_paths = [p for p, c_ in zip(paths, pcal) if c_]

    def key_check(name, box, zone):
        lon0, lat0, lon1, lat1 = box
        in_zone = any(z[0] - 1e-9 <= lon0 and lon1 <= z[2] + 1e-9 and z[1] - 1e-9 <= lat0 and lat1 <= z[3] + 1e-9 for z in KEY_ZONES[zone])
        mx, my = KEY_MARGIN_IN / IN_LON, KEY_MARGIN_IN / IN_LAT
        eb = (lon0 - mx, lat0 - my, lon1 + mx, lat1 + my)
        gx, gy = np.meshgrid(np.linspace(eb[0], eb[2], 60), np.linspace(eb[1], eb[3], 40))
        g = np.column_stack([gx.ravel(), gy.ravel()])

        def hit(items, as_path=False):
            h = np.zeros(len(g), bool)
            for it in items:
                v = it.vertices if as_path else it
                if v[:, 0].max() < eb[0] or v[:, 0].min() > eb[2] or v[:, 1].max() < eb[1] or v[:, 1].min() > eb[3]:
                    continue
                h |= (it if as_path else Path(it)).contains_points(g)
            return h
        inside = (g[:, 0] >= lon0) & (g[:, 0] <= lon1) & (g[:, 1] >= lat0) & (g[:, 1] <= lat1)
        n_tur = int(hit(tur_rings).sum()); n_cal = int(hit(cal_paths, True).sum())
        land = hit(land_outer) & ~hit(holes); land_share = float(land[inside].mean())
        rad = (np.sqrt(MK_S) / 2.0 + 0.6) / 72.0
        n_mk = int(np.sum((cx >= lon0 - mx - rad / IN_LON) & (cx <= lon1 + mx + rad / IN_LON) & (cy_pl >= lat0 - my - rad / IN_LAT) & (cy_pl <= lat1 + my + rad / IN_LAT)))
        ok = bool(in_zone and n_tur == 0 and n_cal == 0 and n_mk == 0 and land_share >= 0.999)
        log("key %-9s box %.2f-%.2f E, %.2f-%.2f N (%.2f x %.2f in): inside zone %s %s; within %.3f in of the box: Turkish territory %d, calibrated basins %d of %d grid points, "
            "calibration markers %d; land share inside %.3f -> %s" % (name, lon0, lon1, lat0, lat1, (lon1 - lon0) * IN_LON, (lat1 - lat0) * IN_LAT, zone, "yes" if in_zone else "NO",
                                                                   KEY_MARGIN_IN, n_tur, n_cal, len(g), n_mk, land_share, "pass" if ok else "FAIL"))
        return ok

    key_ok = {nm: key_check(nm, it["box"], it["zone"]) for nm, it in key_items.items()}

    # (b, c) flow-duration ratios; the legend goes to the first corner where it covers no point and does not cross the 1:1 line
    SC_S = 14.0
    sc_axes = []; sc_stats = []; legend_log = []
    for p_i, (key_g, key_1, key_b, lab, lab_plain) in enumerate((("r1g", "r1c1", "r1c", "$Q_{5}/Q_{50}$", "Q5/Q50"), ("r2g", "r2c1", "r2c", "$Q_{50}/Q_{95}$", "Q50/Q95"))):
        axs = fig.add_axes([(SC_L + p_i * (SC_W + SC_GAP)) / FIG_W, (BOT_PAD + SC_BOT) / FIG_H, SC_W / FIG_W, SC_H / FIG_H])
        xg = res[key_g][calibrated]; y1_ = res[key_1][calibrated]; yb = res[key_b][calibrated]
        lo = float(min(np.nanmin(xg), np.nanmin(y1_), np.nanmin(yb))) * 0.8; hi = float(max(np.nanmax(xg), np.nanmax(y1_), np.nanmax(yb))) * 1.25
        axs.plot([lo, hi], [lo, hi], color="#888888", lw=0.8, zorder=1)
        axs.scatter(xg, y1_, s=SC_S, facecolors="none", edgecolors="#6e6e6e", linewidths=0.7, zorder=2)
        axs.scatter(xg, yb, s=SC_S, c=f_b[calibrated], cmap=cmap, norm=norm, edgecolors="#1a1a1a", linewidths=0.4, zorder=3)
        axs.set_xscale("log"); axs.set_yscale("log"); axs.set_xlim(lo, hi); axs.set_ylim(lo, hi)
        axs.set_xlabel("GloFAS local " + lab); axs.set_ylabel("%s local %s" % (member_label, lab))
        axs.set_title(lab + " of the own-basin local series", fontsize=MH.FS_TITLE, pad=6)
        MH.box_panel(axs); letters.append(letter_above(axs, "(%s)" % "bc"[p_i]))
        e1 = np.abs(np.log(y1_ / xg)); eb_ = np.abs(np.log(yb / xg))
        sc_stats.append((lab_plain, float(np.nanmedian(e1)), float(np.nanmedian(eb_))))
        ms_ = np.sqrt(SC_S)
        handles = [Line2D([], [], ls="none", marker="o", ms=ms_, mfc="none", mec="#6e6e6e", mew=0.7, label="before calibration ($f$ = 1)"),
                   Line2D([], [], ls="none", marker="o", ms=ms_, mfc=cmap(norm(0.6)), mec="#1a1a1a", mew=0.4, label="after calibration (colour: $f$)")]
        pts_d = axs.transData.transform(np.column_stack([np.r_[xg, xg], np.r_[y1_, yb]]))
        rad_px = (ms_ / 2.0 + 0.7) * fig.dpi / 72.0 + 1.0
        l_d = axs.transData.transform(np.array([[lo, lo], [hi, hi]]))
        best = None
        for loc in ("lower right", "upper left", "center right", "lower center", "upper center", "center left", "lower left", "upper right"):
            leg = axs.legend(handles=handles, loc=loc, frameon=True, framealpha=1.0, fancybox=False, edgecolor="#333333", borderaxespad=0.5, borderpad=0.45,
                             handletextpad=0.3, labelspacing=0.35)
            leg.get_frame().set_linewidth(0.6)
            bb = leg.get_window_extent(renderer)
            n_in = int(np.sum((pts_d[:, 0] >= bb.x0 - rad_px) & (pts_d[:, 0] <= bb.x1 + rad_px) & (pts_d[:, 1] >= bb.y0 - rad_px) & (pts_d[:, 1] <= bb.y1 + rad_px)))
            cor = np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x0, bb.y1], [bb.x1, bb.y1]])
            dx_, dy_ = l_d[1] - l_d[0]
            dd = (dx_ * (cor[:, 1] - l_d[0, 1]) - dy_ * (cor[:, 0] - l_d[0, 0])) / np.hypot(dx_, dy_)
            line_hit = not (dd.min() > 3.0 or dd.max() < -3.0)
            score = n_in + (1000 if line_hit else 0)
            if best is None or score < best[0]:
                best = (score, loc, n_in, line_hit)
            if score == 0:
                break
        leg = axs.legend(handles=handles, loc=best[1], frameon=True, framealpha=1.0, fancybox=False, edgecolor="#333333", borderaxespad=0.5, borderpad=0.45,
                         handletextpad=0.3, labelspacing=0.35)
        leg.get_frame().set_linewidth(0.6)
        legend_log.append("(%s) %s: %d points under it, 1:1 line %s" % ("bc"[p_i], best[1], best[2], "CROSSED" if best[3] else "clear"))
        sc_axes.append(axs)
    MH.outer_frame(fig)

    # final checks on the drawn figure: font sizes, forbidden tokens, dashes, separators, overlaps, key text containment, letter clearance
    fig.canvas.draw(); renderer = fig.canvas.get_renderer()
    texts = [t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    min_fs = min(t.get_fontsize() for t in texts)
    BAD = re.compile(r"v1d3|v1d2|v1s2|v1c|v1b|_r\d|\btag\b|route\.py|\.py\b|KGE_b1|k_loc|k_gw|s_b\b|\bamax\b|\bWY\b|\bdoy\b|hit_top1|r_amax|\bmerra2\b|\bera5\b|\bJ1\b|\bJb\b")
    bad_tok = sorted(set(t.get_text() for t in texts if BAD.search(t.get_text())))
    dashes = sorted(set(t.get_text() for t in texts if (chr(0x2013) in t.get_text() or chr(0x2014) in t.get_text())))
    no_sep = sorted(set(t.get_text() for t in texts if [m for m in re.findall(r"(?<![\d.,{^])\d{4,}(?![\d,])", t.get_text()) if not (1900 <= int(m) <= 2100)]))
    long_titles = [a_.get_title() for a_ in [ax] + sc_axes if len(re.sub(r"[${}_\\]", "", a_.get_title())) > 60]
    furn = {}
    for t in letters:
        furn["letter " + t.get_text()] = t.get_bbox_patch().get_window_extent(renderer)
    for nm, a_ in zip("abc", [ax] + sc_axes):
        furn["title (%s)" % nm] = a_.title.get_window_extent(renderer)
        if nm != "a":
            furn["legend (%s)" % nm] = a_.get_legend().get_window_extent(renderer)
            furn["xlabel (%s)" % nm] = a_.xaxis.label.get_window_extent(renderer)
            furn["ylabel (%s)" % nm] = a_.yaxis.label.get_window_extent(renderer)
    for nm, it in key_items.items():
        (x0_, y0_), (x1_, y1b_) = ax.transData.transform([[it["box"][0], it["box"][1]], [it["box"][2], it["box"][3]]])
        furn["key " + nm] = matplotlib.transforms.Bbox([[x0_, y0_], [x1_, y1b_]])
    nms = list(furn); overlaps = []
    for i_ in range(len(nms)):
        for j_ in range(i_ + 1, len(nms)):
            a_b, b_b = furn[nms[i_]], furn[nms[j_]]
            if a_b.x0 < b_b.x1 and b_b.x0 < a_b.x1 and a_b.y0 < b_b.y1 and b_b.y0 < a_b.y1:
                overlaps.append("%s / %s" % (nms[i_], nms[j_]))
    let_clear = []
    for t, a_ in zip(letters, [ax] + sc_axes):
        lb = t.get_bbox_patch().get_window_extent(renderer); ab = a_.get_window_extent(renderer)
        others = [o.get_window_extent(renderer) for o in [ax] + sc_axes]
        touch = [k_ for k_, o in enumerate(others) if lb.x0 < o.x1 + 1 and o.x0 - 1 < lb.x1 and lb.y0 < o.y1 + 1 and o.y0 - 1 < lb.y1]
        let_clear.append("%s %.1f px above its panel%s" % (t.get_text(), lb.y0 - ab.y1, "" if not touch else " TOUCHES a panel"))
    frame_px = (MH.FRAME_LW / 2.0) / 72.0 * fig.dpi
    fb = fig.bbox
    let_frame = min(min(t.get_bbox_patch().get_window_extent(renderer).y0 - (fb.y0 + 0.005 * fb.height + frame_px), (fb.y0 + 0.995 * fb.height - frame_px) - t.get_bbox_patch().get_window_extent(renderer).y1)
                    for t in letters)
    contain = []
    for nm, it in key_items.items():
        kb = furn["key " + nm]
        tl = list(it["texts"]) + (list(it["colorbar"].ax.get_yticklabels()) if "colorbar" in it else [])
        for t in tl:
            if not t.get_text().strip():
                continue
            b_ = t.get_window_extent(renderer)
            if not (b_.x0 >= kb.x0 + 1 and b_.x1 <= kb.x1 - 1 and b_.y0 >= kb.y0 + 1 and b_.y1 <= kb.y1 - 1):
                contain.append("%s '%s'" % (nm, t.get_text()))
    log("figure checks: size %.2f x %.2f in (print size, 160 dpi); minimum font %.1f pt over %d texts; forbidden tokens %s; en/em dashes %s; numbers >= 1,000 without separator %s; "
        "titles over 60 characters %s; overlaps among letters, titles, legends, axis labels and keys %s; letters: %s; smallest letter clearance to the outer frame %.1f px; "
        "key texts outside their box %s; keys %s; legends: %s" % (
            FIG_W, FIG_H, min_fs, len(texts), bad_tok or "none", dashes or "none", no_sep or "none", long_titles or "none", overlaps or "none", "; ".join(let_clear), let_frame,
            contain or "none", ", ".join("%s %s" % (k_, "pass" if v_ else "FAIL") for k_, v_ in key_ok.items()), "; ".join(legend_log)))
    kcount = [(kv, int(np.sum(np.abs(k_b - kv) < 1e-6))) for kv in present]
    caption_notes = ("%s member, own-basin local flow-duration calibration against GloFAS-ERA5 over %d-%d. (a) Fast fraction f per level-6 basin (colour) and slow residence time k_gw "
                     "(hatching: %s); %d of %d basins are calibrated (median f %.2f), the other %d inherit the area-weighted median f and k_gw of the calibrated basins of their river "
                     "system, else the national median (drawn paler with a dashed outline); white circles mark the %d calibration reaches. (b) Q5/Q50 and (c) Q50/Q95 of the own-basin "
                     "local series, model against GloFAS, before the calibration (f = 1, open grey circles) and after it (filled, colour = f), grey line 1:1; median absolute log error "
                     "%s %.2f before and %.2f after, %s %.2f before and %.2f after." % (
                         member_label, y0, y1, ", ".join("%g d in %d basins" % (kv, c_) for kv, c_ in kcount), int(calibrated.sum()), nb, float(np.median(f_b[calibrated])),
                         int(inherited.sum()), len(cx), sc_stats[0][0], sc_stats[0][1], sc_stats[0][2], sc_stats[1][0], sc_stats[1][1], sc_stats[1][2]))
    log("caption notes: " + caption_notes)
    fig_path = fresh_path(BASE + "/figures/" + (args.fig_name or ("fig_f_calibration_%s.png" % out_name)), suffix="_r")
    while os.path.exists(os.path.splitext(fig_path)[0] + ".pdf"):        # figure rule (9 Sep 2026): PNG plus PDF under one free stem, nothing overwritten
        fig_path = fresh_path(os.path.splitext(fig_path)[0] + "_r.png", suffix="_r")
    fig.savefig(fig_path, dpi=160); fig.savefig(os.path.splitext(fig_path)[0] + ".pdf"); plt.close(fig)
    log("figure -> %s (+ .pdf)" % fig_path)

# ------------------------------------------------------------------------------------------ 8. summary json
reasons_hist = {r_: int(sum(1 for k in range(nb) if r_ in reason[k])) for r_ in sorted(set(x for rr in reason for x in rr))}
summary = dict(meta=meta, outputs=dict(npz=npz_path, curves=curves_path, csv=csv_path, figure=fig_path),
               n_calibrated=int(calibrated.sum()), n_inherited=int(inherited.sum()), reasons=reasons_hist,
               reasons_first=dict((r_, int(sum(1 for k in range(nb) if reason[k] and reason[k][0] == r_))) for r_ in reasons_hist),
               f_calibrated=dist(f_b[calibrated]), kgw_calibrated=dist(k_b[calibrated]), f_all=dist(f_b), f_histogram=hist, kgw_histogram=khist,
               f_area_wmedian_all=float(SR.wmedian(f_b, b_area)), f_turkey_touching_median=float(np.median(f_b[b_trshare > 0])),
               f_reach=dict(mean=float(f_reach.mean()), mean_tr=float(f_reach[tr].mean()), catch_weighted=float(np.average(f_reach, weights=rt["catch"])),
                            n_lt1=int((f_reach < 1).sum()), kgw_catch_weighted=float(np.average(kgw_reach, weights=rt["catch"]))),
               bounds=dict(n_at_fmin=int(at_lo.sum()), n_at_fmax=int(at_hi.sum()), share_at_f_bound=share_bound, above_25pct=bool(share_bound > 0.25),
                           n_kgw_at_min=int(k_lo.sum()), n_kgw_at_max=int(k_hi.sum()), share_at_kgw_bound=share_kbound, kgw_above_25pct=bool(share_kbound > 0.25),
                           n_fmin_still_falling=int(f_lo_fall.sum()), fmin_still_falling=[dict(hybas6=int(ub[k]), name=b_name[k], kgw=float(k_b[k]), J=float(res["Jb"][k]), J_f_below=float(res["J_fbelow"][k])) for k in np.flatnonzero(f_lo_fall)],
                           turkey_area_share_at_fmin=float((b_area * b_trshare)[at_lo].sum() / max((b_area * b_trshare)[calibrated].sum(), 1e-9))),
               kgw_bounds=dict(grid=[float(v) for v in kgw_grid], diagnostic=[float(v) for v in kgw_diag], n_calibrated=int(calibrated.sum()), n_at_kgw_min=int(k_lo.sum()), n_at_kgw_max=int(k_hi.sum()),
                               share_at_kgw_grid_end=share_kbound, n_kgw_max_still_falling=int(k_hi_fall.sum()),
                               share_kgw_max_still_falling=float(k_hi_fall.sum() / max(int(k_hi.sum()), 1)),
                               n_constant_baseflow_limit=int(const_base.sum()),
                               constant_baseflow_limit=[dict(hybas6=int(ub[k]), name=b_name[k], f=float(f_b[k]), J=float(res["Jb"][k]), **{"J_kgw%g" % kd: float(res["J_kd%g" % kd][k]) for kd in kgw_diag}) for k in np.flatnonzero(const_base)],
                               still_falling=[dict(hybas6=int(ub[k]), name=b_name[k], f=float(f_b[k]), J=float(res["Jb"][k]), **{"J_kgw%g" % kd: float(res["J_kd%g" % kd][k]) for kd in kgw_diag}) for k in np.flatnonzero(k_hi_fall)],
                               paper_note="%d of the %d calibrated basins (%.0f %%) sit at a k_gw grid end (%d at %g d, %d at %g d); where %g d binds the objective would still fall at a longer residence time in %d basins, "
                                          "%d of them at f >= 0.95, the constant-baseflow limit of the two-store form (f -> 1, k_gw -> infinity). The grid is not extended (design spec 2.4)." % (
                                              int(k_lo.sum() + k_hi.sum()), int(calibrated.sum()), 100 * share_kbound, int(k_lo.sum()), kgw_grid.min(), int(k_hi.sum()), kgw_grid.max(), kgw_grid.max(),
                                              int(k_hi_fall.sum()), int(const_base.sum()))),
               coverage=coverage,
               screens=dict(n_outflow_in_reservoir_basins=int((B["out_in_res"] > 0).sum()),
                            outflow_in_reservoir=[dict(hybas6=int(ub[k]), name=b_name[k], reservoirs=B["res_names"][k], only_reason=bool(reason[k] == ["outflow_in_reservoir"]), reason=reason_str[k])
                                                  for k in np.flatnonzero(B["out_in_res"] > 0)],
                            n_dam_upstream_outside_basin=len(_up_basins),
                            dam_upstream_outside_basin=[dict(hybas6=int(ub[k]), name=b_name[k], capacity_km3=float(B["dam_up_cap"][k]), n_dams=int(B["n_dam_up_out"][k]), calibrated=bool(calibrated[k]), f=float(f_b[k]), kgw=float(k_b[k]),
                                                             own_share_model=(None if not np.isfinite(res["share_m"][k]) else float(res["share_m"][k]))) for k in _up_basins],
                            dam_upstream_rule_applied=bool(args.dam_upstream),
                            n_small_outflow_note_calibrated=int((calibrated & B["small_note"]).sum()),
                            small_outflow_note_calibrated=[dict(hybas6=int(ub[k]), name=b_name[k], small_share=float(B["small_out_share"][k]), f=float(f_b[k]), kgw=float(k_b[k])) for k in np.flatnonzero(calibrated & B["small_note"])]),
               objective=dict(J_before=dist(res["J1"][calibrated]), J_after=dist(res["Jb"][calibrated]), J_fixed_kgw45=dist(res["J_k45"][calibrated]),
                              n_joint_better_than_fixed=int(np.sum(calibrated & (res["Jb"] < res["J_k45"] - 1e-12))),
                              abs_log_err_q5q50_before=dist(np.abs(np.log(res["r1c1"] / res["r1g"]))[calibrated]), abs_log_err_q5q50_after=dist(np.abs(np.log(res["r1c"] / res["r1g"]))[calibrated]),
                              abs_log_err_q50q95_before=dist(np.abs(np.log(res["r2c1"] / res["r2g"]))[calibrated]), abs_log_err_q50q95_after=dist(np.abs(np.log(res["r2c"] / res["r2g"]))[calibrated])),
               local_series=dict(share_model=dist(res["share_m"][calibrated]), share_glofas=dist(res["share_g"][calibrated]), neg_day_share_model=dist(res["neg_m"][calibrated]),
                                 neg_day_share_glofas=dist(res["neg_g"][calibrated]), n_glofas_q95_floor=int((calibrated & res["g_floor95"]).sum()), n_glofas_q50_floor=int((calibrated & res["g_floor50"]).sum()),
                                 n_outflow_reaches_used=int(B["n_out_paired"][calibrated].sum()), n_inflow_reaches_used=int(B["n_in_paired"][calibrated].sum()),
                                 n_small_outflow_skipped=int(B["n_out_small"][calibrated].sum()), unpaired_small_inflow_upland_km2=dist(B["unp_in_upland"][calibrated][B["unp_in_upland"][calibrated] > 0])),
               dry_share=dict(f1=dist(res["dry1"][calibrated]), calibrated=dist(res["dryb"][calibrated]), glofas=dist(res["dryg"][calibrated])),
               mean_ratio_corrected_local_over_glofas=dist((res["mean_loc_c"] / res["mean_loc_g"])[calibrated]),
               at_bounds=[dict(hybas6=int(ub[k]), name=b_name[k], f=float(f_b[k]), kgw=float(k_b[k]), J_before=float(res["J1"][k]), J_after=float(res["Jb"][k]),
                               share_model=float(res["share_m"][k]), share_glofas=float(res["share_g"][k])) for k in np.flatnonzero(at_lo | at_hi)],
               inherited=[dict(hybas6=int(ub[k]), name=b_name[k], f=float(f_b[k]), kgw=float(k_b[k]), source=inherited_from[k], main_riv=int(b_main[k]), reason=reason_str[k], dams=B["dam_names"][k])
                          for k in np.flatnonzero(inherited)],
               systems=[dict(main_riv=r[0], name=r[1], n_calibrated=r[2], f_wmedian=r[3], f_min=r[4], f_max=r[5], kgw_wmedian=r[6], kgw_min=r[7], kgw_max=r[8]) for r in sys_rows],
               run=dict(seconds=round(time.time() - T0, 1), peak_rss_mb=R.peak_rss_mb()))
if not args.fig_only:
    json_path = fresh_path(BASE + "/tables/calibration_f_lev6_%s_%s_summary.json" % (args.member, args.table_suffix))
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(jsonable(summary), f, indent=1)
    log("summary -> %s; %.1f s, peak RSS %.0f MB" % (json_path, time.time() - T0, R.peak_rss_mb() or -1))
else:
    log("done (fig-only); %.1f s, peak RSS %.0f MB" % (time.time() - T0, R.peak_rss_mb() or -1))
key = dict(member=args.member, out_name=out_name, n_basins=int(nb), n_calibrated=int(calibrated.sum()), n_inherited=int(inherited.sum()), reasons=reasons_hist,
           n_at_fmin=int(at_lo.sum()), n_at_fmax=int(at_hi.sum()), share_at_bound=round(share_bound, 3), share_at_kgw_bound=round(share_kbound, 3),
           n_kgw_max_still_falling=int(k_hi_fall.sum()), n_constant_baseflow_limit=int(const_base.sum()), coverage=coverage, f_median_calibrated=float(np.median(f_b[calibrated])),
           f_p10=summary["f_calibrated"].get("p10"), f_p90=summary["f_calibrated"].get("p90"), kgw_histogram=khist, f_histogram=hist, f_national_wmedian=float(f_nat),
           kgw_national_wmedian=float(k_nat), J_median_before=summary["objective"]["J_before"].get("median"), J_median_after=summary["objective"]["J_after"].get("median"),
           npz=npz_path, csv=csv_path, figure=fig_path, summary=json_path)
print("KEY " + json.dumps(jsonable(key)), flush=True)
LOG.close()
