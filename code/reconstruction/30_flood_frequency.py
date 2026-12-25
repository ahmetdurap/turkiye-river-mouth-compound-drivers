#!/usr/bin/env python
"""30_flood_frequency.py  --  flood-frequency, seasonality and trend products per stored reach (Phase 3, design spec section 4).

Reads   cache/routed/Q_<member>_<tag>.npy (float32 [n_store, n_days], rows in DFS post-order) with its _index.npz,
        cache/reach_table.npz, data/dams/dams_tr.csv, data/dams/reaches_in_reservoirs.csv.
Writes  cache/products/floodfreq_<member>_<tag>.npz          all arrays keyed by hyriv, annual-maximum matrix and dates
        tables/floodfreq_<member>_<tag>.csv                   one row per stored reach
        tables/floodfreq_outlets17_<member>_<tag>.csv         17 named outlets
        tables/floodfreq_summary_<member>_<tag>.json          distributions, trend shares, notes
        cache/outlets_daily_<member>_<tag>.npz                daily series of every outlet reach with upland >= 500 km2
        figures/fig_q100_specific_<member>_<tag>.png, fig_flashiness_..., fig_trends_..., fig_gev_diagnostics_...
        logs/30_flood_frequency_<member>_<tag>.log
Nothing is ever overwritten: existing names get _v2, _v3 ... (fresh_path).

Method
  Annual maxima: water years Oct-Sep, WY 1981 (Oct 1980 - Sep 1981) .. WY 2025, 45 values and their dates. The first 365
  days of the store are spin-up; WY 1981 contains 91 spin-up days (1 Oct - 30 Dec 1980) and is kept and flagged.
  GEV by L-moments (Hosking 1990): c = 2/(3 + tau3) - ln2/ln3, kappa = 7.8590 c + 2.9554 c^2 (kappa > 0 = bounded upper
  tail, Hosking sign, same as scipy genextreme c), alpha = L2 kappa / ((1 - 2^-kappa) Gamma(1 + kappa)),
  xi = L1 - alpha (1 - Gamma(1 + kappa)) / kappa. Gumbel by L-moments: alpha = L2 / ln2, xi = L1 - 0.5772 alpha.
  Return levels T = 2, 5, 10, 20, 50, 100. Parametric bootstrap: 500 samples of 45 drawn from the fitted GEV, refitted by
  L-moments, 5-95 % band of Q2, Q10, Q100. Anderson-Darling A2 against the fitted GEV; "rejected" = A2 > 2.492 (asymptotic
  5 % value for a fully specified distribution; with parameters estimated from the same sample this under-rejects).
  Seasonality: month of the maximum of the 31-day smoothed daily climatology; circular mean date and concentration R of
  the 45 annual-maximum dates (Burn 1997); share of annual maxima per season.
  Trends 1981-2025: Mann-Kendall S, Z, p with the Hamed-Rao (1998) lag-1 variance correction when the lag-1
  autocorrelation of the ranks of the Sen-detrended series is significant at 5 %; Sen slope in % of the mean per decade;
  timing trend = OLS of the day-of-year unwrapped around the circular mean vs year (days per decade, p from the t-test);
  Benjamini-Hochberg FDR at 10 % over reaches inside Turkiye (reaches outside get -1). Same MK/Sen for the annual mean
  flow and the annual 7-day minimum.
  7-day minimum (revision r2, 9 Sep 2026): the rolling 7-day mean is a direct float64 7-term sum (the earlier difference of
  float64 cumulative sums over the whole 17,014-day row had a rounding floor far above the MERRA-2 recession tails, so 28 %
  of the stored minima were exact zeros and the min7 trend statistics were rounding artefacts). Before the Mann-Kendall
  test the minima are censored at a floor max(min7_floor_abs, min7_floor_rel x qmean) (defaults 1e-3 m3/s, 0.1 % of the
  mean flow): values below the floor are set to the floor and act as ties; reaches with fewer than min7_min_uncensored
  (default 30) uncensored years are not tested (fdr_sig_min7 = -1, min7_tested = 0). The stored wy_min7 is uncensored.
  Dam flag: reach downstream of (or carrying) a GDW dam with capacity >= 0.3 km3, or with an endpoint inside a reservoir.
  --suffix adds a revision suffix (e.g. _r2) to every output name; fresh_path still protects existing files.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_UC = (_os.environ.get("UC_ROOT") or _P2 + "/external/catalogue").replace("\\", "/")
_DL = (_os.environ.get("DOWNLOAD_DIR") or _P2 + "/external/downloads").replace("\\", "/")
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
import sys, json, time, csv, argparse, math, collections
import numpy as np
from scipy import stats, special

BASE = _P1
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import route as R
    peak_rss_mb = R.peak_rss_mb
except Exception:
    peak_rss_mb = lambda: None

NE_DIR = _DL + "/emodnet/ne"
NE_LAND = NE_DIR + "/ne_10m_land.shp"
NE_BORDERS = NE_DIR + "/ne_10m_admin_0_boundary_lines_land.shp"
GADM_TUR = _UC + "/data/gadm/gadm41_TUR_0.shp"
DAMS = BASE + "/data/dams/dams_tr.csv"
RESV = BASE + "/data/dams/reaches_in_reservoirs.csv"
OUTLETS17 = [("Firat-Dicle", 20791150), ("Aras", 20629151), ("Coruh", 20578041), ("Kizilirmak", 20576932),
             ("Sakarya", 20589050), ("Yesilirmak", 20583911), ("Seyhan", 20681925), ("Ceyhan", 20684612),
             ("Goksu", 20688755), ("Gediz", 20644244), ("Buyuk Menderes", 20666197), ("Susurluk", 20605822),
             ("Filyos", 20579031), ("Meric", 20597827), ("Asi", 20692476), ("Dalaman", 20682231), ("Aksu Antalya", 20679511)]
T_RET = np.array([2, 5, 10, 20, 50, 100], dtype=np.float64)
F_RET = 1.0 - 1.0 / T_RET
AD_CRIT = 2.492          # asymptotic 5 % critical value, fully specified distribution (Anderson-Darling 1954)
AD_CRIT_EST = 0.752      # Stephens (1974) 5 % value with location and scale estimated (normal case), indicative only
SIZE_CLASSES = [("100-500", 100.0, 500.0), ("500-2000", 500.0, 2000.0), ("2000-10000", 2000.0, 10000.0), (">10000", 10000.0, 1e12)]

ap = argparse.ArgumentParser()
ap.add_argument("--tag", default="v1s2"); ap.add_argument("--member", default="merra2")
ap.add_argument("--wy0", type=int, default=1981); ap.add_argument("--wy1", type=int, default=2025)
ap.add_argument("--chunk", type=int, default=500); ap.add_argument("--nboot", type=int, default=500)
ap.add_argument("--boot-chunk", type=int, default=200); ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--fdr-q", type=float, default=0.10); ap.add_argument("--no-fig", action="store_true")
ap.add_argument("--suffix", default="", help="revision suffix added to every output name, e.g. _r2")
ap.add_argument("--min7-floor-abs", type=float, default=1e-3, help="censoring floor of the 7-day minimum, m3/s")
ap.add_argument("--min7-floor-rel", type=float, default=1e-3, help="censoring floor of the 7-day minimum as a fraction of qmean")
ap.add_argument("--min7-min-uncensored", type=int, default=30, help="minimum number of uncensored years for the min7 trend test")
args = ap.parse_args()
T0 = time.time()
SFX = args.suffix

QPATH = BASE + "/cache/routed/Q_%s_%s.npy" % (args.member, args.tag)
IPATH = BASE + "/cache/routed/Q_%s_%s_index.npz" % (args.member, args.tag)
for d in ("cache/products", "tables", "figures", "logs"):
    os.makedirs(BASE + "/" + d, exist_ok=True)


def fresh_path(p):
    """p if it does not exist, else p with _v2, _v3 ... before the extension (nothing is ever overwritten)."""
    if not os.path.exists(p):
        return p
    root, ext = os.path.splitext(p); k = 2
    while os.path.exists("%s_v%d%s" % (root, k, ext)):
        k += 1
    return "%s_v%d%s" % (root, k, ext)


LOG_PATH = fresh_path(BASE + "/logs/30_flood_frequency_%s_%s%s.log" % (args.member, args.tag, SFX))
_logf = open(LOG_PATH, "w", encoding="utf-8")


def log(msg):
    s = "[%7.1f s] %s" % (time.time() - T0, msg)
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def fmt(v, nd=3):
    if v is None:
        return ""
    if isinstance(v, (str, np.str_)):
        return str(v)
    if isinstance(v, (bool, np.bool_)):
        return str(int(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if not np.isfinite(v):
        return ""
    return ("%%.%df" % nd) % v


log("30_flood_frequency.py member=%s tag=%s suffix='%s' store=%s; min7 floor max(%.0e m3/s, %.1e x qmean), min uncensored years %d" % (
    args.member, args.tag, SFX, QPATH, args.min7_floor_abs, args.min7_floor_rel, args.min7_min_uncensored))

# ------------------------------------------------------------------------------------------ 1. index, reach table, dates
idx = np.load(IPATH, allow_pickle=True)
hy_s = idx["hyriv"].astype(np.int64); row_s = idx["row"].astype(np.int64); up_s = idx["upland"].astype(np.float64)
catch_s = idx["catch"].astype(np.float64); comp_s = idx["complete"].astype(bool); dates_str = idx["dates"]
spin = idx["spinup"].astype(bool); spin_days = int(idx["spinup_days"])
main_s = idx["main_riv"].astype(np.int64)
n_store = len(hy_s); n_days = len(dates_str)
del idx
rt = np.load(BASE + "/cache/reach_table.npz", allow_pickle=True)
hy_net = rt["hyriv"].astype(np.int64); idx_down = rt["idx_down"].astype(np.int64)
in_tr = rt["in_tr"][row_s].astype(np.int8); hybas6 = rt["hybas6"][row_s].astype(np.int64)
bname = rt["basin_name"][row_s].astype(str); xm = rt["xm"][row_s]; ym = rt["ym"][row_s]
x_dn = rt["x_dn"][row_s]; y_dn = rt["y_dn"][row_s]; ordr = rt["ord"][row_s].astype(np.int32)
is_outlet = rt["is_outlet"][row_s].astype(np.int8); endo = rt["endorheic"][row_s].astype(np.int8)
assert np.array_equal(hy_net[row_s], hy_s), "index rows do not match the reach table"
pos_net = {int(h): i for i, h in enumerate(hy_net)}
pos_store = {int(h): i for i, h in enumerate(hy_s)}
net_to_store = np.full(len(hy_net), -1, np.int64); net_to_store[row_s] = np.arange(n_store)
del rt
log("store %d reaches x %d days (%s .. %s), in_tr %d, complete %d, spin-up %d days" % (
    n_store, n_days, dates_str[0], dates_str[-1], int(in_tr.sum()), int(comp_s.sum()), spin_days))

dates = np.array(dates_str, dtype="datetime64[D]")
yr = dates.astype("datetime64[Y]").astype(int) + 1970
mo = dates.astype("datetime64[M]").astype(int) % 12 + 1
doy = (dates - dates.astype("datetime64[Y]")).astype(int) + 1
ylen = np.where((yr % 4 == 0) & ((yr % 100 != 0) | (yr % 400 == 0)), 366, 365)
wy = yr + (mo >= 10)
WY = np.arange(args.wy0, args.wy1 + 1); n_wy = len(WY)
wy_sl = []
for y in WY:
    s = int(np.searchsorted(wy, y, "left")); e = int(np.searchsorted(wy, y, "right"))
    assert e - s >= 365, "water year %d incomplete in the store" % y
    wy_sl.append((s, e))
p0, p1 = wy_sl[0][0], wy_sl[-1][1]
n_spin_wy0 = int(spin[p0:p1].sum())
log("water years %d..%d (%d), period %s .. %s (%d days); spin-up days inside WY %d: %d" % (
    WY[0], WY[-1], n_wy, dates_str[p0], dates_str[p1 - 1], p1 - p0, WY[0], n_spin_wy0))
# day-of-year index for the climatology (0..364, 31 Dec of leap years merged with 30 Dec)
dix = np.minimum(doy - 1, 364)
M = np.zeros((p1 - p0, 365), np.float32)
M[np.arange(p1 - p0), dix[p0:p1]] = 1.0
M /= M.sum(0, keepdims=True)
MONTH_OF_DOY = np.repeat(np.arange(1, 13, dtype=np.int32), [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
assert len(MONTH_OF_DOY) == 365

# ------------------------------------------------------------------------------------------ 2. dams
dam_cap_net = np.zeros(len(hy_net)); dam_n_net = np.zeros(len(hy_net), np.int32); n_big = 0; n_snap_fail = 0
for d in csv.DictReader(open(DAMS, encoding="utf-8")):
    try:
        cap = float(d.get("capacity_km3") or "nan")
    except ValueError:
        cap = np.nan
    if not (cap >= 0.3):
        continue
    try:
        i = pos_net[int(float(d.get("reach_hyriv_best") or ""))]
    except Exception:
        n_snap_fail += 1; continue
    n_big += 1; steps = 0
    while i != -1 and steps < 20000:
        dam_n_net[i] += 1; dam_cap_net[i] = max(dam_cap_net[i], cap); i = int(idx_down[i]); steps += 1
in_res_net = np.zeros(len(hy_net), np.int8); n_res_rows = 0
for d in csv.DictReader(open(RESV, encoding="utf-8")):
    try:
        in_res_net[pos_net[int(float(d["hyriv"]))]] = 1; n_res_rows += 1
    except Exception:
        pass
dam_down = (dam_n_net[row_s] > 0).astype(np.int8); dam_cap_up = dam_cap_net[row_s]; dam_n_up = dam_n_net[row_s]
in_res = in_res_net[row_s]; dam_flag = ((dam_down == 1) | (in_res == 1)).astype(np.int8)
log("dams >= 0.3 km3 snapped: %d (%d not snapped); stored reaches downstream of one: %d; endpoint in a reservoir: %d (%d rows); dam flag: %d" % (
    n_big, n_snap_fail, int(dam_down.sum()), int(in_res.sum()), n_res_rows, int(dam_flag.sum())))

# ------------------------------------------------------------------------------------------ 3. one pass over the store
amax = np.zeros((n_store, n_wy), np.float32); aidx = np.zeros((n_store, n_wy), np.int32)
wmean = np.zeros((n_store, n_wy), np.float32); wmin7 = np.zeros((n_store, n_wy), np.float32)
qmean = np.zeros(n_store); clim = np.zeros((n_store, 365), np.float32)
out_sel = np.flatnonzero((is_outlet == 1) & (up_s >= 500.0)); out_pos = {int(k): j for j, k in enumerate(out_sel)}
out_Q = np.zeros((len(out_sel), n_days), np.float32)
mm = np.load(QPATH, mmap_mode="r")
assert mm.shape == (n_store, n_days), mm.shape
del mm
t1 = time.time()
for a in range(0, n_store, args.chunk):
    b = min(n_store, a + args.chunk)
    mm = np.load(QPATH, mmap_mode="r")            # re-opened per chunk so that mapped pages are released (working set)
    X = np.array(mm[a:b], dtype=np.float32)
    del mm
    for k, (s, e) in enumerate(wy_sl):
        seg = X[:, s:e]
        amax[a:b, k] = seg.max(1); aidx[a:b, k] = s + seg.argmax(1); wmean[a:b, k] = seg.mean(1, dtype=np.float64)
    # 7-day rolling mean by a direct float64 7-term sum (r2 fix: no cumulative-sum difference, whose rounding floor of
    # ~1e-9 x the row total swamps the MERRA-2 recession tails); r7[:, j] = mean of days j .. j+6
    X64 = X.astype(np.float64); r7 = X64[:, :n_days - 6].copy()
    for k7 in range(1, 7):
        r7 += X64[:, k7:n_days - 6 + k7]
    r7 /= 7.0
    del X64
    for k, (s, e) in enumerate(wy_sl):
        wmin7[a:b, k] = r7[:, s:e - 6].min(1)
    # in-pass regression check (fix 1): rows a, a+250 against np.convolve on the float64 row; genuine zeros only
    for i_chk in (a, min(b - 1, a + 250)):
        r7_ref = np.convolve(X[i_chk - a].astype(np.float64), np.ones(7) / 7.0, mode="valid")
        d_chk = np.abs(r7[i_chk - a] - r7_ref) / np.maximum(np.abs(r7_ref), 1e-300)
        d_chk[r7_ref == 0] = np.abs(r7[i_chk - a][r7_ref == 0])
        assert d_chk.max() < 1e-9, "min7 regression check failed at row %d: max rel diff %.2e" % (i_chk, d_chk.max())
    del r7
    qmean[a:b] = X[:, p0:p1].mean(1, dtype=np.float64)
    clim[a:b] = np.ascontiguousarray(X[:, p0:p1]) @ M
    for i in range(a, b):
        j = out_pos.get(i)
        if j is not None:
            out_Q[j] = X[i - a]
    del X
    if (a // args.chunk) % 8 == 0:
        log("  pass rows %d-%d, %.1f s, RSS %.0f MB" % (a, b, time.time() - t1, peak_rss_mb() or -1))
log("pass over the store done in %.1f s; peak RSS %.0f MB" % (time.time() - t1, peak_rss_mb() or -1))
n_min7_zero = int((wmin7 == 0).sum())
log("7-day minima (direct float64 sum, stored float32): exact zeros %d of %d values (genuine 7-day windows of zero flow); median over reaches of the "
    "median over years %.3g m3/s; median < 1e-3 m3/s in %d reaches, < 1e-6 in %d" % (
        n_min7_zero, wmin7.size, float(np.median(np.median(wmin7, axis=1))), int((np.median(wmin7, axis=1) < 1e-3).sum()), int((np.median(wmin7, axis=1) < 1e-6).sum())))
amax64 = amax.astype(np.float64)
amax_date = dates[aidx]
amax_in_spin = spin[aidx]                                     # annual maximum found on a spin-up day
wy0_in_spin = amax_in_spin[:, 0].astype(np.int8)
n_zero_amax = int((amax64.max(1) <= 0).sum())
log("annual maxima: %d reaches, %d with all-zero maxima; WY %d maximum on a spin-up day: %d reaches (%.1f %%)" % (
    n_store, n_zero_amax, WY[0], int(wy0_in_spin.sum()), 100.0 * wy0_in_spin.mean()))

# ------------------------------------------------------------------------------------------ 4. L-moments, GEV, Gumbel
LN2, LN3, EUL = math.log(2.0), math.log(3.0), 0.5772156649015329


def pwm_lmoments(x):
    """L-moments L1, L2, L3, L4 from probability-weighted moments (unbiased PWM estimators), along the last axis."""
    xs = np.sort(x, axis=-1); n = xs.shape[-1]; j = np.arange(n, dtype=np.float64)
    w1 = j / (n - 1); w2 = j * (j - 1) / ((n - 1) * (n - 2)); w3 = j * (j - 1) * (j - 2) / ((n - 1) * (n - 2) * (n - 3))
    b0 = xs.mean(-1); b1 = (xs * w1).sum(-1) / n; b2 = (xs * w2).sum(-1) / n; b3 = (xs * w3).sum(-1) / n
    L1 = b0; L2 = 2 * b1 - b0; L3 = 6 * b2 - 6 * b1 + b0; L4 = 20 * b3 - 30 * b2 + 12 * b1 - b0
    return L1, L2, L3, L4


def gev_from_lmom(L1, L2, L3):
    """GEV (Hosking 1990 approximation): returns kappa, alpha, xi; nan where L2 <= 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        tau3 = np.where(L2 > 0, L3 / L2, np.nan)
        c = 2.0 / (3.0 + tau3) - LN2 / LN3
        k = 7.8590 * c + 2.9554 * c ** 2
        small = np.abs(k) < 1e-7
        kk = np.where(small, 1e-7, k)
        g = special.gamma(1.0 + kk)
        alpha = np.where(small, L2 / LN2, L2 * kk / ((1.0 - 2.0 ** (-kk)) * g))
        xi = np.where(small, L1 - EUL * alpha, L1 - alpha * (1.0 - g) / kk)
        bad = ~(L2 > 0) | ~np.isfinite(alpha) | ~np.isfinite(xi) | (alpha <= 0)
        k = np.where(bad, np.nan, k); alpha = np.where(bad, np.nan, alpha); xi = np.where(bad, np.nan, xi)
    return k, alpha, xi, tau3


def gev_quantile(k, alpha, xi, F):
    """x(F); k, alpha, xi arrays broadcast against F (add trailing axes on the parameters as needed)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        y = -np.log(F)
        small = np.abs(k) < 1e-7
        kk = np.where(small, 1e-7, k)
        return np.where(small, xi - alpha * np.log(y), xi + alpha * (1.0 - y ** kk) / kk)


def gev_cdf(k, alpha, xi, x):
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        z = (x - xi) / alpha
        small = np.abs(k) < 1e-7
        kk = np.where(small, 1e-7, k)
        t = 1.0 - kk * z
        yy = np.where(small, np.exp(-z), np.where(t > 0, t ** (1.0 / kk), np.where(kk > 0, 0.0, np.inf)))
        return np.exp(-yy)


def gev_draw(k, alpha, xi, U):
    return gev_quantile(k, alpha, xi, U)


L1, L2, L3, L4 = pwm_lmoments(amax64)
with np.errstate(divide="ignore", invalid="ignore"):
    tau4 = np.where(L2 > 0, L4 / L2, np.nan)
gk, ga, gx, tau3 = gev_from_lmom(L1, L2, L3)
valid = np.isfinite(gk) & (amax64.max(1) > 0)
gum_a = np.where(L2 > 0, L2 / LN2, np.nan); gum_x = L1 - EUL * gum_a
Q_gev = gev_quantile(gk[:, None], ga[:, None], gx[:, None], F_RET[None, :])
Q_gum = gum_x[:, None] - gum_a[:, None] * np.log(-np.log(F_RET[None, :]))
Q_gev[~valid] = np.nan; Q_gum[~valid] = np.nan
log("GEV by L-moments: %d valid fits of %d; shape kappa median %.3f (p10 %.3f, p90 %.3f); tau3 outside [-0.5, 0.6]: %d" % (
    int(valid.sum()), n_store, np.nanmedian(gk), np.nanpercentile(gk, 10), np.nanpercentile(gk, 90),
    int(((tau3 < -0.5) | (tau3 > 0.6)).sum())))

# Anderson-Darling against the fitted GEV
xs_sorted = np.sort(amax64, axis=1)
Fs = gev_cdf(gk[:, None], ga[:, None], gx[:, None], xs_sorted)
Fs = np.clip(Fs, 1e-12, 1.0 - 1e-12)
ii = np.arange(1, n_wy + 1, dtype=np.float64)
AD = -n_wy - ((2 * ii - 1)[None, :] * (np.log(Fs) + np.log(1.0 - Fs[:, ::-1]))).sum(1) / n_wy
AD[~valid] = np.nan
ad_reject = (AD > AD_CRIT).astype(np.int8); ad_reject[~valid] = -1
n_above_ub = int(((gk > 0) & (xs_sorted[:, -1] > gx + ga / np.where(gk > 0, gk, 1.0))).sum())
log("Anderson-Darling vs fitted GEV: median A2 %.3f; A2 > %.3f (asymptotic 5 %%, fully specified): %d (%.1f %%); "
    "A2 > %.3f (indicative, estimated parameters): %d (%.1f %%); sample maximum above the fitted upper bound: %d" % (
    np.nanmedian(AD), AD_CRIT, int((ad_reject == 1).sum()), 100.0 * (ad_reject == 1).sum() / max(1, valid.sum()),
    AD_CRIT_EST, int((AD > AD_CRIT_EST).sum()), 100.0 * (AD > AD_CRIT_EST).sum() / max(1, valid.sum()), n_above_ub))

# ------------------------------------------------------------------------------------------ 5. parametric bootstrap
rng = np.random.default_rng(args.seed)
F_B = np.array([0.5, 0.9, 0.99]); B_LAB = ["Q2", "Q10", "Q100"]
Qb_lo = np.full((n_store, 3), np.nan); Qb_hi = np.full((n_store, 3), np.nan); Qb_med = np.full((n_store, 3), np.nan)
t1 = time.time(); n_bad_draw = 0
for a in range(0, n_store, args.boot_chunk):
    b = min(n_store, a + args.boot_chunk)
    kk = gk[a:b]; aa = ga[a:b]; xx = gx[a:b]; ok = valid[a:b]
    if not ok.any():
        continue
    U = rng.random((b - a, args.nboot, n_wy))
    Xb = gev_draw(kk[:, None, None], aa[:, None, None], xx[:, None, None], U)
    del U
    l1, l2, l3, _ = pwm_lmoments(Xb)
    del Xb
    kb, ab, xb, _ = gev_from_lmom(l1, l2, l3)
    n_bad_draw += int((~np.isfinite(kb)[ok]).sum())
    Qb = gev_quantile(kb[:, :, None], ab[:, :, None], xb[:, :, None], F_B[None, None, :])     # (nb, nboot, 3)
    with np.errstate(invalid="ignore"):
        pc = np.nanpercentile(Qb, [5, 50, 95], axis=1)                                        # (3, nb, 3)
    Qb_lo[a:b] = np.where(ok[:, None], pc[0], np.nan); Qb_med[a:b] = np.where(ok[:, None], pc[1], np.nan)
    Qb_hi[a:b] = np.where(ok[:, None], pc[2], np.nan)
    del Qb, pc
log("parametric bootstrap %d draws x %d reaches done in %.1f s (%d degenerate refits of %d); RSS %.0f MB" % (
    args.nboot, n_store, time.time() - t1, n_bad_draw, args.nboot * int(valid.sum()), peak_rss_mb() or -1))
Q100 = Q_gev[:, 5]; Q10 = Q_gev[:, 2]; Q2 = Q_gev[:, 0]
with np.errstate(divide="ignore", invalid="ignore"):
    q100_spec = Q100 / up_s
    flash = np.where(qmean > 0, Q100 / qmean, np.nan)
    band100_rel = (Qb_hi[:, 2] - Qb_lo[:, 2]) / Q100
    band10_rel = (Qb_hi[:, 1] - Qb_lo[:, 1]) / Q10
amax_mean = amax64.mean(1); amax_med = np.median(amax64, axis=1)
amax_max = amax64.max(1); amax_argmax = amax64.argmax(1)
amax_max_date = amax_date[np.arange(n_store), amax_argmax]
log("Q100: median %.1f m3/s, specific Q100 median %.4f m3/s/km2, flashiness median %.2f, relative 5-95 band of Q100 median %.2f" % (
    np.nanmedian(Q100), np.nanmedian(q100_spec), np.nanmedian(flash), np.nanmedian(band100_rel)))

# ------------------------------------------------------------------------------------------ 6. seasonality
# 31-day circular running mean of the daily climatology
pad = 15
cp = np.concatenate([clim[:, -pad:], clim, clim[:, :pad]], axis=1).astype(np.float64)
cc = np.zeros((n_store, cp.shape[1] + 1)); np.cumsum(cp, axis=1, out=cc[:, 1:])
clim_s = ((cc[:, 31:] - cc[:, :-31]) / 31.0).astype(np.float32)          # (n_store, 365)
del cp, cc
peak_doy_clim = clim_s.argmax(1) + 1
peak_month_clim = MONTH_OF_DOY[peak_doy_clim - 1]
peak_month_clim = np.where(clim_s.max(1) > 0, peak_month_clim, 0).astype(np.int8)
# circular statistics of the annual-maximum dates (Burn 1997)
doy_a = doy[aidx].astype(np.float64); L_a = ylen[aidx].astype(np.float64); mo_a = mo[aidx]
theta = 2.0 * np.pi * (doy_a - 0.5) / L_a
xb_ = np.cos(theta).mean(1); yb_ = np.sin(theta).mean(1)
Rc = np.sqrt(xb_ ** 2 + yb_ ** 2)
th_bar = np.arctan2(yb_, xb_) % (2.0 * np.pi)
circ_doy = th_bar / (2.0 * np.pi) * 365.0 + 0.5
circ_doy_i = np.clip(np.round(circ_doy).astype(int), 1, 365)
circ_month = MONTH_OF_DOY[circ_doy_i - 1]
seas = {"DJF": (12, 1, 2), "MAM": (3, 4, 5), "JJA": (6, 7, 8), "SON": (9, 10, 11)}
share = {s: np.isin(mo_a, m).mean(1) for s, m in seas.items()}
season_of_month = np.zeros(13, dtype=object)
for s, ms in seas.items():
    for m_ in ms:
        season_of_month[m_] = s
log("seasonality: peak month (climatology) histogram %s; circular R median %.2f" % (
    {m: int((peak_month_clim == m).sum()) for m in range(1, 13)}, np.nanmedian(Rc)))

# ------------------------------------------------------------------------------------------ 7. trends
IU = np.triu_indices(n_wy, 1); LAG = (IU[1] - IU[0]).astype(np.float64)
tt = np.arange(n_wy, dtype=np.float64)
Z95 = stats.norm.ppf(0.975)


def tie_term(Y):
    """sum t (t-1)(2t+5) over tie groups, per row."""
    out = np.zeros(Y.shape[0])
    ys = np.sort(Y, axis=1)
    for i in range(Y.shape[0]):
        _, cnt = np.unique(ys[i], return_counts=True)
        cnt = cnt[cnt > 1]
        if cnt.size:
            out[i] = (cnt * (cnt - 1) * (2 * cnt + 5)).sum()
    return out


def mann_kendall(Y, hr=True, block=3000):
    """Y (m, n). Returns dict with S, Z, p (HR-corrected when hr and lag-1 significant), p_raw, rho1, hr_applied,
    sen (units per year), var0. Pairwise differences are formed in row blocks to bound memory."""
    m, n = Y.shape
    S = np.zeros(m); sen = np.zeros(m)
    for a in range(0, m, block):
        b = min(m, a + block)
        D = Y[a:b, IU[1]] - Y[a:b, IU[0]]
        S[a:b] = np.sign(D).sum(1)
        D /= LAG[None, :]
        sen[a:b] = np.median(D, axis=1)
        del D
    var0 = n * (n - 1) * (2 * n + 5) / 18.0 - tie_term(Y) / 18.0
    detr = Y - sen[:, None] * tt[None, :]
    rk = stats.rankdata(detr, axis=1)
    rc = rk - rk.mean(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        rho1 = (rc[:, :-1] * rc[:, 1:]).sum(1) / (rc ** 2).sum(1)
    lo_b = (-1.0 - Z95 * math.sqrt(n - 2)) / (n - 1); hi_b = (-1.0 + Z95 * math.sqrt(n - 2)) / (n - 1)
    sig = np.isfinite(rho1) & ((rho1 < lo_b) | (rho1 > hi_b))
    corr = np.where(sig & hr, 1.0 + 2.0 * (n - 3) * rho1 / n, 1.0)
    corr = np.clip(corr, 0.1, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        def zp(var):
            z = np.where(S > 0, (S - 1) / np.sqrt(var), np.where(S < 0, (S + 1) / np.sqrt(var), 0.0))
            z = np.where(var > 0, z, 0.0)
            return z, 2.0 * stats.norm.sf(np.abs(z))
        Z0, p0_ = zp(var0); Zc, pc_ = zp(var0 * corr)
    return dict(S=S, Z=Zc, p=pc_, Z_raw=Z0, p_raw=p0_, rho1=rho1, hr_applied=(sig & hr).astype(np.int8), sen=sen, var0=var0)


def bh_fdr(p, mask, q):
    """Benjamini-Hochberg over p[mask]; returns int8 flag: 1 significant, 0 not, -1 not tested; and the p threshold."""
    flag = np.full(len(p), -1, np.int8)
    sel = np.flatnonzero(mask & np.isfinite(p))
    if sel.size == 0:
        return flag, np.nan
    ps = p[sel]; order = np.argsort(ps); m = ps.size
    thr_line = q * np.arange(1, m + 1) / m
    ok = ps[order] <= thr_line
    if ok.any():
        kmax = np.flatnonzero(ok).max(); thr = ps[order][kmax]
    else:
        thr = -1.0
    flag[sel] = 0
    flag[sel[ps <= thr]] = 1
    return flag, (thr if thr >= 0 else 0.0)


t1 = time.time()
mk_a = mann_kendall(amax64)
mk_m = mann_kendall(wmean.astype(np.float64))
# 7-day minimum: censor below the floor (ties), test only reaches with enough uncensored years (fix 1, r2)
min7_floor = np.maximum(args.min7_floor_abs, args.min7_floor_rel * qmean)
wmin7_c = np.maximum(wmin7.astype(np.float64), min7_floor[:, None])
min7_n_cens = (wmin7.astype(np.float64) < min7_floor[:, None]).sum(1).astype(np.int8)
min7_tested = (n_wy - min7_n_cens >= args.min7_min_uncensored)
mk_7 = mann_kendall(wmin7_c)
with np.errstate(divide="ignore", invalid="ignore"):
    sen_a_pct = np.where(amax_mean > 0, mk_a["sen"] / amax_mean * 1000.0, np.nan)      # % of mean per decade
    mean_w = wmean.mean(1, dtype=np.float64); min7_w = wmin7_c.mean(1)
    sen_m_pct = np.where(mean_w > 0, mk_m["sen"] / mean_w * 1000.0, np.nan)
    sen_7_pct = np.where(min7_tested & (min7_w > 0), mk_7["sen"] / min7_w * 1000.0, np.nan)
for mk in (mk_a, mk_m, mk_7):
    for kname in ("p", "p_raw"):
        mk[kname] = np.where(np.isfinite(mk[kname]), mk[kname], np.nan)
mk_a["p"][~valid] = np.nan; mk_a["p_raw"][~valid] = np.nan
mk_7["p"][~min7_tested] = np.nan; mk_7["p_raw"][~min7_tested] = np.nan
log("min7 censoring: floor median %.3g m3/s; censored years per reach median %d (all 45 censored in %d reaches); reaches testable (>= %d uncensored years) %d of %d, in Turkiye %d of %d" % (
    float(np.median(min7_floor)), int(np.median(min7_n_cens)), int((min7_n_cens == n_wy).sum()), args.min7_min_uncensored, int(min7_tested.sum()), n_store,
    int((min7_tested & (in_tr == 1)).sum()), int((in_tr == 1).sum())))
# timing trend: OLS of the day-of-year unwrapped around the circular mean vs water year
dd = ((doy_a - circ_doy[:, None] + 182.5) % 365.0) - 182.5
tc = tt - tt.mean()
Sxx = (tc ** 2).sum()
b_t = (dd * tc[None, :]).sum(1) / Sxx
res = dd - dd.mean(1, keepdims=True) - b_t[:, None] * tc[None, :]
with np.errstate(divide="ignore", invalid="ignore"):
    se_t = np.sqrt((res ** 2).sum(1) / (n_wy - 2) / Sxx)
    tstat = b_t / se_t
tim_p = 2.0 * stats.t.sf(np.abs(tstat), n_wy - 2)
tim_p = np.where(np.isfinite(tim_p), tim_p, np.nan)
tim_slope_dec = b_t * 10.0
tr_mask = (in_tr == 1) & valid
fdr_a, thr_a = bh_fdr(mk_a["p"], tr_mask, args.fdr_q)
fdr_m, thr_m = bh_fdr(mk_m["p"], tr_mask, args.fdr_q)
tr_mask7 = tr_mask & min7_tested
fdr_7, thr_7 = bh_fdr(mk_7["p"], tr_mask7, args.fdr_q)
fdr_t, thr_t = bh_fdr(tim_p, tr_mask, args.fdr_q)


def trend_shares(mk, sen_pct, fdr, p_, mask=None):
    m = (tr_mask if mask is None else mask) & np.isfinite(p_)
    n = int(m.sum())
    up = m & (mk["S"] > 0); dn = m & (mk["S"] < 0)
    return dict(n_tested=n,
                share_p05_up=float((up & (p_ < 0.05)).sum() / max(1, n)), share_p05_down=float((dn & (p_ < 0.05)).sum() / max(1, n)),
                share_p10_up=float((up & (p_ < 0.10)).sum() / max(1, n)), share_p10_down=float((dn & (p_ < 0.10)).sum() / max(1, n)),
                n_fdr_up=int((up & (fdr == 1)).sum()), n_fdr_down=int((dn & (fdr == 1)).sum()),
                share_fdr_up=float((up & (fdr == 1)).sum() / max(1, n)), share_fdr_down=float((dn & (fdr == 1)).sum() / max(1, n)),
                share_hr_applied=float(mk["hr_applied"][m].mean()) if n else None,
                sen_pct_per_decade=dict(median=float(np.nanmedian(sen_pct[m])), p10=float(np.nanpercentile(sen_pct[m], 10)),
                                        p90=float(np.nanpercentile(sen_pct[m], 90)), mean=float(np.nanmean(sen_pct[m]))) if n else None,
                share_sen_positive=float((sen_pct[m] > 0).mean()) if n else None)


tr_summary = dict(annual_maximum=trend_shares(mk_a, sen_a_pct, fdr_a, mk_a["p"]),
                  annual_maximum_uncorrected=trend_shares(mk_a, sen_a_pct, fdr_a, mk_a["p_raw"]),
                  annual_mean=trend_shares(mk_m, sen_m_pct, fdr_m, mk_m["p"]),
                  min7=trend_shares(mk_7, sen_7_pct, fdr_7, mk_7["p"], tr_mask7))
tr_summary["min7"].update(dict(
    method="direct float64 7-day rolling mean (r2); censored at max(%.0e m3/s, %.1e x qmean) before MK, ties; tested only with >= %d uncensored years" % (
        args.min7_floor_abs, args.min7_floor_rel, args.min7_min_uncensored),
    n_in_tr=int(tr_mask.sum()), n_not_tested_in_tr=int((tr_mask & ~min7_tested).sum()),
    share_values_censored_in_tr=float(min7_n_cens[tr_mask].sum() / (n_wy * max(1, tr_mask.sum()))),
    n_reaches_all_years_censored_in_tr=int((tr_mask & (min7_n_cens == n_wy)).sum()),
    n_reaches_no_year_censored_in_tr=int((tr_mask & (min7_n_cens == 0)).sum()),
    note="for the MERRA-2 member the 7-day minima are recession tails of the linear-reservoir router (median over reaches below 1e-3 m3/s in most reaches); "
         "only reaches with a real low-flow signal are tested, and the earlier v1s2 min7 block (cumsum rounding artefact) is superseded"))
mt = tr_mask & np.isfinite(tim_p)
tr_summary["timing"] = dict(n_tested=int(mt.sum()),
                            share_p05_later=float(((tim_slope_dec > 0) & (tim_p < 0.05) & mt).sum() / max(1, mt.sum())),
                            share_p05_earlier=float(((tim_slope_dec < 0) & (tim_p < 0.05) & mt).sum() / max(1, mt.sum())),
                            n_fdr_later=int(((tim_slope_dec > 0) & (fdr_t == 1)).sum()), n_fdr_earlier=int(((tim_slope_dec < 0) & (fdr_t == 1)).sum()),
                            days_per_decade=dict(median=float(np.nanmedian(tim_slope_dec[mt])), p10=float(np.nanpercentile(tim_slope_dec[mt], 10)),
                                                 p90=float(np.nanpercentile(tim_slope_dec[mt], 90))))
tr_summary["fdr_thresholds_p"] = dict(annual_maximum=thr_a, annual_mean=thr_m, min7=thr_7, timing=thr_t, q=args.fdr_q, n_reaches=int(tr_mask.sum()), n_reaches_min7=int(tr_mask7.sum()))
log("trends (in_tr, %d reaches): annual max p<0.05 up %.1f %% / down %.1f %% (HR applied %.1f %%), FDR %d %% up %d / down %d; "
    "Sen median %+.1f %%/decade; timing FDR later %d / earlier %d; mean flow FDR up %d / down %d; min7 (censored, %d tested) FDR up %d / down %d, p<0.05 up %.1f %% / down %.1f %%; %.1f s" % (
    tr_summary["annual_maximum"]["n_tested"], 100 * tr_summary["annual_maximum"]["share_p05_up"], 100 * tr_summary["annual_maximum"]["share_p05_down"],
    100 * tr_summary["annual_maximum"]["share_hr_applied"], int(100 * args.fdr_q), tr_summary["annual_maximum"]["n_fdr_up"],
    tr_summary["annual_maximum"]["n_fdr_down"], tr_summary["annual_maximum"]["sen_pct_per_decade"]["median"],
    tr_summary["timing"]["n_fdr_later"], tr_summary["timing"]["n_fdr_earlier"], tr_summary["annual_mean"]["n_fdr_up"],
    tr_summary["annual_mean"]["n_fdr_down"], tr_summary["min7"]["n_tested"], tr_summary["min7"]["n_fdr_up"], tr_summary["min7"]["n_fdr_down"],
    100 * tr_summary["min7"]["share_p05_up"], 100 * tr_summary["min7"]["share_p05_down"], time.time() - t1))

# ------------------------------------------------------------------------------------------ 8. products npz
prod_path = fresh_path(BASE + "/cache/products/floodfreq_%s_%s%s.npz" % (args.member, args.tag, SFX))
meta = dict(script="30_flood_frequency.py", member=args.member, tag=args.tag, suffix=SFX, store=QPATH, created=time.strftime("%Y-%m-%d %H:%M:%S"),
            revision="r2 (9 Sep 2026): 7-day minimum by a direct float64 7-term sum; MK on minima censored at max(%.0e m3/s, %.1e x qmean), tested only with >= %d uncensored years (min7_tested); "
                     "the v1s2 min7 columns of the first run (cumulative-sum rounding) are superseded" % (args.min7_floor_abs, args.min7_floor_rel, args.min7_min_uncensored),
            min7=dict(floor_abs_m3s=args.min7_floor_abs, floor_rel_of_qmean=args.min7_floor_rel, min_uncensored_years=args.min7_min_uncensored,
                      stored="wy_min7 uncensored float32 of the float64 rolling minimum; min7_floor, min7_n_censored, min7_tested per reach"),
            water_years="%d..%d Oct-Sep, WY %d has %d spin-up days (kept, flagged in wy0_in_spinup)" % (WY[0], WY[-1], WY[0], n_spin_wy0),
            gev="L-moments, Hosking (1990) approximation, kappa > 0 = bounded upper tail (same sign as scipy genextreme c)",
            gumbel="L-moments", return_periods=T_RET.tolist(), bootstrap="parametric, %d draws, refit by L-moments, 5-95 %% band, seed %d" % (args.nboot, args.seed),
            anderson_darling="A2 vs fitted GEV; ad_reject = A2 > %.3f (asymptotic 5 %%, fully specified; under-rejects with estimated parameters)" % AD_CRIT,
            seasonality="peak_month_clim from the 31-day smoothed daily climatology %s..%s; circular mean date and R of the annual-maximum dates (Burn 1997)" % (dates_str[p0], dates_str[p1 - 1]),
            trends="Mann-Kendall with Hamed-Rao lag-1 correction when significant at 5 %%; Sen slope in %% of mean per decade; timing = OLS of unwrapped day-of-year; BH FDR q=%.2f over in_tr reaches (flag -1 = not tested)" % args.fdr_q,
            dams="dam_down = downstream of (or at) a GDW dam >= 0.3 km3 (%d dams); in_res = endpoint inside a reservoir; dam_flag = either" % n_big,
            qmean="mean over the 45 water years", units="Q m3/s; q100_spec m3/s per km2; sen_*_pct per decade; timing days per decade")
np.savez_compressed(prod_path, hyriv=hy_s, row=row_s, upland=up_s, catch=catch_s, complete=comp_s, in_tr=in_tr, hybas6=hybas6,
                    basin_name=bname, xm=xm, ym=ym, x_dn=x_dn, y_dn=y_dn, ord=ordr, is_outlet=is_outlet, endorheic=endo,
                    dam_flag=dam_flag, dam_down=dam_down, in_res=in_res, dam_cap_up_km3=dam_cap_up, dam_n_up=dam_n_up,
                    water_years=WY, amax=amax, amax_date=amax_date, amax_day_index=aidx, amax_in_spinup=amax_in_spin, wy0_in_spinup=wy0_in_spin,
                    wy_mean=wmean, wy_min7=wmin7, qmean=qmean, clim365=clim, clim365_smooth=clim_s,
                    L1=L1, L2=L2, L3=L3, L4=L4, tau3=tau3, tau4=tau4, gev_shape=gk, gev_scale=ga, gev_loc=gx, gum_scale=gum_a, gum_loc=gum_x,
                    valid_fit=valid, return_periods=T_RET, Q_gev=Q_gev, Q_gum=Q_gum, boot_levels=np.array(B_LAB), Qb_lo=Qb_lo, Qb_hi=Qb_hi, Qb_med=Qb_med,
                    AD=AD, ad_reject=ad_reject, q100_spec=q100_spec, flashiness=flash, amax_mean=amax_mean, amax_median=amax_med,
                    amax_max=amax_max, amax_max_date=amax_max_date,
                    peak_month_clim=peak_month_clim, peak_doy_clim=peak_doy_clim, circ_mean_doy=circ_doy, circ_mean_month=circ_month, circ_R=Rc,
                    share_DJF=share["DJF"], share_MAM=share["MAM"], share_JJA=share["JJA"], share_SON=share["SON"],
                    mk_S=mk_a["S"], mk_Z=mk_a["Z"], mk_p=mk_a["p"], mk_p_raw=mk_a["p_raw"], mk_rho1=mk_a["rho1"], mk_hr_applied=mk_a["hr_applied"],
                    sen_amax_m3s_yr=mk_a["sen"], sen_amax_pct_dec=sen_a_pct, fdr_sig_amax=fdr_a,
                    timing_slope_days_dec=tim_slope_dec, timing_p=tim_p, fdr_sig_timing=fdr_t,
                    mk_mean_S=mk_m["S"], mk_mean_p=mk_m["p"], sen_mean_pct_dec=sen_m_pct, fdr_sig_mean=fdr_m,
                    mk_min7_S=mk_7["S"], mk_min7_p=mk_7["p"], sen_min7_pct_dec=sen_7_pct, fdr_sig_min7=fdr_7,
                    min7_floor=min7_floor, min7_n_censored=min7_n_cens, min7_tested=min7_tested,
                    meta=json.dumps(meta))
log("products -> %s (%.1f MB)" % (prod_path, os.path.getsize(prod_path) / 2 ** 20))

# outlets daily
out_path = fresh_path(BASE + "/cache/outlets_daily_%s_%s%s.npz" % (args.member, args.tag, SFX))
np.savez(out_path, hyriv=hy_s[out_sel], x_dn=x_dn[out_sel], y_dn=y_dn[out_sel], upland=up_s[out_sel], basin_name=bname[out_sel],
         in_tr=in_tr[out_sel], complete=comp_s[out_sel], main_riv=main_s[out_sel], endorheic=endo[out_sel], dam_flag=dam_flag[out_sel],
         dates=dates_str, Q=out_Q, spinup=spin,
         meta=json.dumps(dict(member=args.member, tag=args.tag, store=QPATH, selection="is_outlet == 1 and upland >= 500 km2", units="m3/s daily mean")))
log("outlets daily -> %s: %d outlets (in_tr %d), Q %s float32" % (out_path, len(out_sel), int(in_tr[out_sel].sum()), out_Q.shape))

# ------------------------------------------------------------------------------------------ 9. reach table csv
csv_path = fresh_path(BASE + "/tables/floodfreq_%s_%s%s.csv" % (args.member, args.tag, SFX))
cols = ["hyriv", "row", "in_tr", "complete", "basin_name", "hybas6", "xm", "ym", "x_dn", "y_dn", "upland_km2", "catch_km2", "ord", "is_outlet", "endorheic",
        "dam_flag", "dam_down", "in_res", "dam_cap_up_km3", "dam_n_up", "qmean_m3s", "amax_mean_m3s", "amax_median_m3s", "amax_max_m3s", "amax_max_date", "wy0_in_spinup",
        "L1", "L2", "tau3", "tau4", "gev_shape", "gev_scale", "gev_loc", "gum_scale", "gum_loc", "valid_fit",
        "Q2_gev", "Q5_gev", "Q10_gev", "Q20_gev", "Q50_gev", "Q100_gev", "Q2_gum", "Q5_gum", "Q10_gum", "Q20_gum", "Q50_gum", "Q100_gum",
        "Q2_lo", "Q2_hi", "Q10_lo", "Q10_hi", "Q100_lo", "Q100_hi", "Q100_band_rel", "AD", "ad_reject", "q100_spec_m3s_km2", "flashiness",
        "peak_month_clim", "peak_doy_clim", "circ_mean_doy", "circ_mean_month", "circ_R", "share_DJF", "share_MAM", "share_JJA", "share_SON",
        "mk_S", "mk_Z", "mk_p", "mk_p_raw", "mk_rho1", "mk_hr_applied", "sen_amax_pct_dec", "fdr_sig_amax",
        "timing_days_dec", "timing_p", "fdr_sig_timing", "mk_mean_p", "sen_mean_pct_dec", "fdr_sig_mean", "mk_min7_p", "sen_min7_pct_dec", "fdr_sig_min7",
        "min7_median_m3s", "min7_floor_m3s", "min7_n_censored", "min7_tested"]
with open(csv_path, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(cols)
    for i in range(n_store):
        w.writerow([int(hy_s[i]), int(row_s[i]), int(in_tr[i]), int(comp_s[i]), bname[i], int(hybas6[i]), fmt(xm[i], 4), fmt(ym[i], 4), fmt(x_dn[i], 4), fmt(y_dn[i], 4),
                    fmt(up_s[i], 1), fmt(catch_s[i], 2), int(ordr[i]), int(is_outlet[i]), int(endo[i]),
                    int(dam_flag[i]), int(dam_down[i]), int(in_res[i]), fmt(dam_cap_up[i], 3), int(dam_n_up[i]),
                    fmt(qmean[i], 3), fmt(amax_mean[i], 2), fmt(amax_med[i], 2), fmt(amax_max[i], 2), str(amax_max_date[i]), int(wy0_in_spin[i]),
                    fmt(L1[i], 3), fmt(L2[i], 3), fmt(tau3[i], 4), fmt(tau4[i], 4), fmt(gk[i], 4), fmt(ga[i], 3), fmt(gx[i], 3), fmt(gum_a[i], 3), fmt(gum_x[i], 3), int(valid[i])]
                   + [fmt(v, 2) for v in Q_gev[i]] + [fmt(v, 2) for v in Q_gum[i]]
                   + [fmt(Qb_lo[i, 0], 2), fmt(Qb_hi[i, 0], 2), fmt(Qb_lo[i, 1], 2), fmt(Qb_hi[i, 1], 2), fmt(Qb_lo[i, 2], 2), fmt(Qb_hi[i, 2], 2), fmt(band100_rel[i], 3),
                      fmt(AD[i], 3), int(ad_reject[i]), fmt(q100_spec[i], 5), fmt(flash[i], 3),
                      int(peak_month_clim[i]), int(peak_doy_clim[i]), fmt(circ_doy[i], 1), int(circ_month[i]), fmt(Rc[i], 3),
                      fmt(share["DJF"][i], 3), fmt(share["MAM"][i], 3), fmt(share["JJA"][i], 3), fmt(share["SON"][i], 3),
                      int(mk_a["S"][i]), fmt(mk_a["Z"][i], 3), fmt(mk_a["p"][i], 4), fmt(mk_a["p_raw"][i], 4), fmt(mk_a["rho1"][i], 3), int(mk_a["hr_applied"][i]),
                      fmt(sen_a_pct[i], 2), int(fdr_a[i]), fmt(tim_slope_dec[i], 2), fmt(tim_p[i], 4), int(fdr_t[i]),
                      fmt(mk_m["p"][i], 4), fmt(sen_m_pct[i], 2), int(fdr_m[i]), fmt(mk_7["p"][i], 4), fmt(sen_7_pct[i], 2), int(fdr_7[i]),
                      "%.4g" % float(np.median(wmin7[i])), "%.4g" % float(min7_floor[i]), int(min7_n_cens[i]), int(min7_tested[i])])
log("reach table -> %s (%d rows)" % (csv_path, n_store))

# ------------------------------------------------------------------------------------------ 10. outlets17 csv
MON = ["", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
ref_file = BASE + "/tables/verify_hydrology_%s_outlets17.csv" % args.tag
ref_outlet = {}
if os.path.exists(ref_file):
    for d in csv.DictReader(open(ref_file, encoding="utf-8")):
        try:
            ref_outlet[int(d["main_riv"])] = int(d["outlet_hyriv"])
        except Exception:
            pass
o17_rows = []
for nm, mr in OUTLETS17:
    ks = np.flatnonzero(main_s == mr)
    if ks.size == 0:
        o17_rows.append(dict(name=nm, main_riv=mr, hyriv="", note="no stored reach")); continue
    k = int(ks[np.argmax(up_s[ks])])
    note = ""
    if mr in ref_outlet and ref_outlet[mr] != int(hy_s[k]):
        note = "largest-upland reach differs from verify_hydrology outlet %d" % ref_outlet[mr]
    o17_rows.append(dict(name=nm, main_riv=mr, hyriv=int(hy_s[k]), upland_km2=round(float(up_s[k]), 1), in_tr=int(in_tr[k]), complete=int(comp_s[k]),
                         dam_flag=int(dam_flag[k]), dam_cap_up_km3=round(float(dam_cap_up[k]), 2), qmean_m3s=round(float(qmean[k]), 2),
                         amax_mean_m3s=round(float(amax_mean[k]), 1), amax_median_m3s=round(float(amax_med[k]), 1),
                         Q2=round(float(Q2[k]), 1), Q2_lo=round(float(Qb_lo[k, 0]), 1), Q2_hi=round(float(Qb_hi[k, 0]), 1),
                         Q10=round(float(Q10[k]), 1), Q10_lo=round(float(Qb_lo[k, 1]), 1), Q10_hi=round(float(Qb_hi[k, 1]), 1),
                         Q100=round(float(Q100[k]), 1), Q100_lo=round(float(Qb_lo[k, 2]), 1), Q100_hi=round(float(Qb_hi[k, 2]), 1),
                         Q100_gumbel=round(float(Q_gum[k, 5]), 1), gev_shape=round(float(gk[k]), 3), tau3=round(float(tau3[k]), 3), AD=round(float(AD[k]), 3),
                         ad_reject=int(ad_reject[k]), q100_spec=round(float(q100_spec[k]), 4), flashiness=round(float(flash[k]), 2),
                         peak_month_clim=MON[int(peak_month_clim[k])], circ_mean_month=MON[int(circ_month[k])], circ_mean_doy=round(float(circ_doy[k]), 1),
                         R=round(float(Rc[k]), 3), share_DJF=round(float(share["DJF"][k]), 2), share_MAM=round(float(share["MAM"][k]), 2),
                         share_JJA=round(float(share["JJA"][k]), 2), share_SON=round(float(share["SON"][k]), 2),
                         mk_S=int(mk_a["S"][k]), mk_p=round(float(mk_a["p"][k]), 4), hr_applied=int(mk_a["hr_applied"][k]),
                         sen_pct_dec=round(float(sen_a_pct[k]), 2), fdr_sig=int(fdr_a[k]), timing_days_dec=round(float(tim_slope_dec[k]), 2),
                         timing_p=round(float(tim_p[k]), 4), mean_sen_pct_dec=round(float(sen_m_pct[k]), 2), mean_p=round(float(mk_m["p"][k]), 4),
                         amax_max_m3s=round(float(amax_max[k]), 1), amax_max_date=str(amax_max_date[k]), note=note))
o17_path = fresh_path(BASE + "/tables/floodfreq_outlets17_%s_%s%s.csv" % (args.member, args.tag, SFX))
o17_cols = list(o17_rows[0].keys())
for r_ in o17_rows:
    o17_cols += [c for c in r_.keys() if c not in o17_cols]
with open(o17_path, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=o17_cols); w.writeheader()
    for r_ in o17_rows:
        w.writerow({c: r_.get(c, "") for c in o17_cols})
log("outlets17 -> %s" % o17_path)
for r_ in o17_rows:
    if r_.get("hyriv") == "":
        log("  %-15s no stored reach" % r_["name"]); continue
    log("  %-15s hy=%d up=%8.0f  Q2 %7.0f  Q10 %7.0f (%6.0f-%6.0f)  Q100 %7.0f (%6.0f-%6.0f)  k=%+.3f AD=%.2f  peak %s  circ %s R=%.2f  Sen %+6.1f %%/dec p=%.3f fdr=%d  timing %+5.1f d/dec p=%.2f  dam=%d %s" % (
        r_["name"], r_["hyriv"], r_["upland_km2"], r_["Q2"], r_["Q10"], r_["Q10_lo"], r_["Q10_hi"], r_["Q100"], r_["Q100_lo"], r_["Q100_hi"], r_["gev_shape"], r_["AD"],
        r_["peak_month_clim"], r_["circ_mean_month"], r_["R"], r_["sen_pct_dec"], r_["mk_p"], r_["fdr_sig"], r_["timing_days_dec"], r_["timing_p"], r_["dam_flag"], r_["note"]))

# ------------------------------------------------------------------------------------------ 11. summary json


def dist(v, m):
    v = np.asarray(v, dtype=np.float64)[m]; v = v[np.isfinite(v)]
    if v.size == 0:
        return dict(n=0)
    return dict(n=int(v.size), mean=float(v.mean()), p5=float(np.percentile(v, 5)), p10=float(np.percentile(v, 10)), p25=float(np.percentile(v, 25)),
                median=float(np.median(v)), p75=float(np.percentile(v, 75)), p90=float(np.percentile(v, 90)), p95=float(np.percentile(v, 95)))


core = valid & comp_s & (in_tr == 1)
by_size = {}
for lab, lo, hi in SIZE_CLASSES:
    m = core & (up_s >= lo) & (up_s < hi)
    pmc = peak_month_clim[m]
    by_size[lab] = dict(n=int(m.sum()), n_dam_flag=int(dam_flag[m].sum()),
                        q100_spec=dist(q100_spec, m), flashiness=dist(flash, m), Q100=dist(Q100, m), Q100_over_Q2=dist(Q100 / Q2, m),
                        gev_shape=dist(gk, m), Q100_band_rel=dist(band100_rel, m), Q10_band_rel=dist(band10_rel, m), AD=dist(AD, m),
                        ad_reject_share=float((ad_reject[m] == 1).mean()) if m.any() else None,
                        circ_R=dist(Rc, m), sen_amax_pct_dec=dist(sen_a_pct, m),
                        share_p05_up=float(((mk_a["p"] < 0.05) & (mk_a["S"] > 0))[m].mean()) if m.any() else None,
                        share_p05_down=float(((mk_a["p"] < 0.05) & (mk_a["S"] < 0))[m].mean()) if m.any() else None,
                        n_fdr_up=int(((fdr_a == 1) & (mk_a["S"] > 0))[m].sum()), n_fdr_down=int(((fdr_a == 1) & (mk_a["S"] < 0))[m].sum()),
                        peak_month_season_share={s: float(np.isin(pmc, ms).mean()) for s, ms in seas.items()} if m.any() else None,
                        amax_season_share={s: float(share[s][m].mean()) for s in seas} if m.any() else None)
peak_hist_tr = {MON[mth]: int((peak_month_clim[core] == mth).sum()) for mth in range(1, 13)}
peak_season_tr = {s: float(np.isin(peak_month_clim[core], ms).mean()) for s, ms in seas.items()}
circ_season_tr = {s: float(np.isin(circ_month[core], ms).mean()) for s, ms in seas.items()}
gev_shape_all = dist(gk, valid); gev_shape_tr = dist(gk, core)
summary = dict(
    script="30_flood_frequency.py", member=args.member, tag=args.tag, suffix=SFX, store=QPATH, created=time.strftime("%Y-%m-%d %H:%M:%S"),
    revision=meta["revision"], method=meta, n_store=int(n_store), n_in_tr=int(in_tr.sum()), n_complete=int(comp_s.sum()), n_core_complete_in_tr_valid=int(core.sum()),
    n_valid_fit=int(valid.sum()), n_zero_amax=n_zero_amax,
    water_years=dict(first=int(WY[0]), last=int(WY[-1]), n=int(n_wy), period=[str(dates_str[p0]), str(dates_str[p1 - 1])],
                     spinup_days_in_wy0=n_spin_wy0, n_reaches_wy0_max_in_spinup=int(wy0_in_spin.sum()), share_wy0_max_in_spinup=float(wy0_in_spin.mean()),
                     note="WY %d begins inside the 365-day spin-up (Oct-Dec 1980); kept as designed and flagged per reach (wy0_in_spinup)" % WY[0]),
    dams=dict(n_dams_ge_0p3km3=n_big, n_not_snapped=n_snap_fail, n_reaches_dam_down=int(dam_down.sum()), n_reaches_in_reservoir=int(in_res.sum()),
              n_reaches_dam_flag=int(dam_flag.sum()), n_in_tr_dam_flag=int(dam_flag[in_tr == 1].sum()), share_in_tr_dam_flag=float(dam_flag[in_tr == 1].mean())),
    gev=dict(shape_all_valid=gev_shape_all, shape_core=gev_shape_tr,
             share_shape_negative_core=float((gk[core] < 0).mean()), share_shape_below_m0p5_core=float((gk[core] < -0.5).mean()),
             share_shape_above_0p5_core=float((gk[core] > 0.5).mean()), tau3_core=dist(tau3, core), tau4_core=dist(tau4, core),
             n_tau3_outside_hosking_range=int(((tau3 < -0.5) | (tau3 > 0.6))[valid].sum()),
             n_sample_max_above_fitted_upper_bound=n_above_ub,
             Q100_over_Q100_gumbel_core=dist(Q100 / Q_gum[:, 5], core),
             note="Hosking (1990) approximation of kappa from tau3 is accurate for -0.5 <= tau3 <= 0.5 roughly; kappa < 0 = heavy upper tail (Frechet type), kappa > 0 = bounded"),
    anderson_darling=dict(critical_value=AD_CRIT, share_rejected_all_valid=float((ad_reject[valid] == 1).mean()), share_rejected_core=float((ad_reject[core] == 1).mean()),
                          A2_core=dist(AD, core), indicative_threshold=AD_CRIT_EST,
                          share_above_indicative_core=float((AD[core] > AD_CRIT_EST).mean()),
                          note="A2 > %.3f uses the asymptotic 5 %% critical value for a fully specified distribution; with GEV parameters estimated from the same "
                               "45 values the true 5 %% value is lower (Stephens-type tables), so this share is a lower bound of rejections; the %.3f threshold "
                               "(Stephens 1974, estimated location and scale, normal case) is only indicative" % (AD_CRIT, AD_CRIT_EST)),
    bootstrap=dict(n_draws=args.nboot, seed=args.seed, n_degenerate_refits=n_bad_draw, Q100_band_rel_core=dist(band100_rel, core), Q10_band_rel_core=dist(band10_rel, core)),
    flood_frequency_core=dict(q100_spec=dist(q100_spec, core), flashiness=dist(flash, core), Q100=dist(Q100, core), Q2=dist(Q2, core),
                              amax_mean=dist(amax_mean, core), amax_median=dist(amax_med, core), amax_median_over_qmean=dist(amax_med / np.where(qmean > 0, qmean, np.nan), core)),
    by_size_class=by_size,
    seasonality_core=dict(peak_month_clim_hist=peak_hist_tr, peak_month_season_share=peak_season_tr, circ_mean_month_season_share=circ_season_tr,
                          circ_R=dist(Rc, core), share_R_above_0p6=float((Rc[core] > 0.6).mean()),
                          amax_season_share_mean={s: float(share[s][core].mean()) for s in seas}),
    trends_in_tr=tr_summary,
    trends_note="the reaches are nested along rivers, so the FDR treats spatially correlated tests as independent; treat the number of FDR-significant reaches as an upper bound on independent detections",
    outlets17=o17_rows,
    outlets_daily=dict(path=out_path, n=int(len(out_sel)), n_in_tr=int(in_tr[out_sel].sum()), selection="is_outlet == 1 and upland >= 500 km2"),
    outputs=dict(products=prod_path, reach_csv=csv_path, outlets17_csv=o17_path, log=LOG_PATH),
    runtime=dict(seconds=round(time.time() - T0, 1), peak_rss_mb=peak_rss_mb(), chunk=args.chunk, boot_chunk=args.boot_chunk))

# ------------------------------------------------------------------------------------------ 12. figures
fig_paths = {}
if not args.no_fig:
    import shapefile
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection, LineCollection
    from matplotlib.patches import Rectangle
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

    land_rings = rings_in_box(NE_LAND) if os.path.exists(NE_LAND) else []
    border_lines = rings_in_box(NE_BORDERS) if os.path.exists(NE_BORDERS) else []
    tur_rings = rings_in_box(GADM_TUR) if os.path.exists(GADM_TUR) else []
    sgn = [0.5 * np.sum(r[:, 0] * np.roll(r[:, 1], -1) - np.roll(r[:, 0], -1) * r[:, 1]) for r in land_rings]
    outer = [r for r, s in zip(land_rings, sgn) if s <= 0]; holes = [r for r, s in zip(land_rings, sgn) if s > 0]
    log("map: %d land rings (%d holes), %d border lines, %d GADM rings" % (len(land_rings), len(holes), len(border_lines), len(tur_rings)))
    SEA, LAND, COAST = "#dfe9f2", "#f3f0e8", "#8c8c8c"
    asp = 1.0 / np.cos(np.radians(39.0))
    size_of = lambda lu_: 1.6 + 8.0 * np.clip(lu_ - 2.0, 0, 3.5)

    def base_map(title):
        fig = plt.figure(figsize=(9.6, 4.75), dpi=160)
        ax = fig.add_axes([0.055, 0.075, 0.93, 0.86])
        ax.set_facecolor(SEA)
        if outer:
            ax.add_collection(PolyCollection(outer, facecolors=LAND, edgecolors=COAST, linewidths=0.5, zorder=1))
        if holes:
            ax.add_collection(PolyCollection(holes, facecolors=SEA, edgecolors=COAST, linewidths=0.4, zorder=1.1))
        if border_lines:
            ax.add_collection(LineCollection(border_lines, colors="#a0a0a0", linewidths=0.45, zorder=1.2))
        if tur_rings:
            ax.add_collection(LineCollection([r for r in tur_rings if len(r) >= 200], colors="#4d4d4d", linewidths=0.55, zorder=1.3))
        ax.set_xlim(W, E); ax.set_ylim(S, N); ax.set_aspect(asp)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: "%d E" % v)); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: "%d N" % v))
        ax.set_xticks(np.arange(26, 46, 2)); ax.set_yticks(np.arange(36, 43, 1))
        ax.tick_params(labelsize=7, length=2.5, pad=1.5)
        for s_ in ax.spines.values():
            s_.set_linewidth(0.9); s_.set_color("black")
        ax.set_title(title, fontsize=9, pad=4)
        return fig, ax

    def size_legend(ax, x0=0.012, y0=0.70):
        ax.add_patch(Rectangle((x0, y0), 0.215, 0.275, transform=ax.transAxes, facecolor="white", edgecolor="#333333", linewidth=0.6, alpha=0.92, zorder=4))
        ax.text(x0 + 0.108, y0 + 0.245, "Upland area (km2)", transform=ax.transAxes, ha="center", va="center", fontsize=7, zorder=6)
        for j, (u, lab) in enumerate([(100, "100"), (1000, "1,000"), (10000, "10,000"), (100000, "100,000")]):
            yy = y0 + 0.195 - 0.05 * j
            ax.scatter([x0 + 0.033], [yy], s=size_of(np.log10(u)), transform=ax.transAxes, c="#bbbbbb", edgecolors="#333333", linewidths=0.3, zorder=6, clip_on=False)
            ax.text(x0 + 0.068, yy, lab, transform=ax.transAxes, ha="left", va="center", fontsize=6.5, zorder=6)

    def colour_legend(fig, ax, norm, cmap, ticks, ticklabels, label, sub, x0=0.615, y0=0.035):
        ax.add_patch(Rectangle((x0, y0), 0.365, 0.19, transform=ax.transAxes, facecolor="white", edgecolor="#333333", linewidth=0.6, alpha=0.92, zorder=4))
        cax = ax.inset_axes([x0 + 0.025, y0 + 0.05, 0.315, 0.035], zorder=5)
        cb = fig.colorbar(mcm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
        cb.set_ticks(ticks); cb.set_ticklabels(ticklabels); cb.ax.tick_params(labelsize=6.5, length=2, pad=1.5); cb.outline.set_linewidth(0.5)
        ax.text(x0 + 0.1825, y0 + 0.15, label, transform=ax.transAxes, ha="center", va="center", fontsize=7, zorder=6)
        ax.text(x0 + 0.1825, y0 + 0.115, sub, transform=ax.transAxes, ha="center", va="center", fontsize=6.5, zorder=6)

    def log_ticks(lo, hi):
        cand = np.array([0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000])
        tk = cand[(cand >= lo * 0.999) & (cand <= hi * 1.001)]
        return np.log10(tk), ["%g" % t for t in tk]

    pm = comp_s & valid & np.isfinite(q100_spec) & (q100_spec > 0)
    kk_ = np.flatnonzero(pm)[np.argsort(up_s[pm])]
    lu = np.log10(up_s[kk_])
    # (a) specific Q100
    v = np.log10(q100_spec[kk_]); lo_, hi_ = np.percentile(v, [2, 98])
    lo_ = np.floor(lo_ * 2) / 2; hi_ = np.ceil(hi_ * 2) / 2
    norm = Normalize(lo_, hi_); cmap = plt.get_cmap("YlOrRd")
    fig, ax = base_map("GEV Q100 specific discharge (m3/s per km2), water years %d-%d, complete catchments >= 100 km2, %s %s" % (WY[0], WY[-1], args.member, args.tag))
    ax.scatter(xm[kk_], ym[kk_], c=v, s=size_of(lu), cmap=cmap, norm=norm, linewidths=0.15, edgecolors="#333333", alpha=0.9, zorder=3)
    tk, tl = log_ticks(10 ** lo_, 10 ** hi_)
    colour_legend(fig, ax, norm, cmap, tk, tl, "Q100 / upland area (m3/s per km2, log scale)", "n = %s reaches, median %.3f" % (format(int(pm.sum()), ","), float(np.median(q100_spec[kk_]))))
    size_legend(ax)
    p_ = fresh_path(BASE + "/figures/fig_q100_specific_%s_%s%s.png" % (args.member, args.tag, SFX)); fig.savefig(p_, dpi=160); plt.close(fig); fig_paths["q100_specific"] = p_
    # (b) flashiness
    pm2 = pm & np.isfinite(flash) & (flash > 0)
    kk2 = np.flatnonzero(pm2)[np.argsort(up_s[pm2])]
    v = np.log10(flash[kk2]); lo_, hi_ = np.percentile(v, [2, 98]); lo_ = np.floor(lo_ * 2) / 2; hi_ = np.ceil(hi_ * 2) / 2
    norm = Normalize(lo_, hi_); cmap = plt.get_cmap("PuBu")
    fig, ax = base_map("Flashiness index Q100 / mean flow, water years %d-%d, complete catchments >= 100 km2, %s %s" % (WY[0], WY[-1], args.member, args.tag))
    ax.scatter(xm[kk2], ym[kk2], c=v, s=size_of(np.log10(up_s[kk2])), cmap=cmap, norm=norm, linewidths=0.15, edgecolors="#333333", alpha=0.9, zorder=3)
    tk, tl = log_ticks(10 ** lo_, 10 ** hi_)
    colour_legend(fig, ax, norm, cmap, tk, tl, "Q100 / Qmean (log scale)", "n = %s reaches, median %.1f" % (format(int(pm2.sum()), ","), float(np.median(flash[kk2]))))
    size_legend(ax)
    p_ = fresh_path(BASE + "/figures/fig_flashiness_%s_%s%s.png" % (args.member, args.tag, SFX)); fig.savefig(p_, dpi=160); plt.close(fig); fig_paths["flashiness"] = p_
    # (c) trends: Sen slope of the annual maximum, FDR-significant reaches emphasised, histogram inset on land
    pm3 = comp_s & valid & np.isfinite(sen_a_pct)
    kk3 = np.flatnonzero(pm3)[np.argsort(up_s[pm3])]
    vmax = float(min(50.0, max(10.0, np.ceil(np.nanpercentile(np.abs(sen_a_pct[kk3]), 95) / 5.0) * 5.0)))
    norm = Normalize(-vmax, vmax); cmap = plt.get_cmap("RdBu_r")
    fig, ax = base_map("Trend of the annual maximum %d-%d, Sen slope in %% of the mean per decade, FDR %d %% significant reaches outlined, %s %s" % (
        WY[0], WY[-1], int(100 * args.fdr_q), args.member, args.tag))
    sig3 = fdr_a[kk3] == 1
    ax.scatter(xm[kk3][~sig3], ym[kk3][~sig3], c=sen_a_pct[kk3][~sig3], s=size_of(np.log10(up_s[kk3][~sig3])) * 0.8, cmap=cmap, norm=norm,
               linewidths=0.1, edgecolors="#777777", alpha=0.6, zorder=3)
    if sig3.any():
        ax.scatter(xm[kk3][sig3], ym[kk3][sig3], c=sen_a_pct[kk3][sig3], s=size_of(np.log10(up_s[kk3][sig3])) * 1.6 + 6, cmap=cmap, norm=norm,
                   linewidths=0.7, edgecolors="black", alpha=1.0, zorder=4)
    x0, y0 = 0.012, 0.70
    ax.add_patch(Rectangle((x0, y0), 0.215, 0.275, transform=ax.transAxes, facecolor="white", edgecolor="#333333", linewidth=0.6, alpha=0.92, zorder=4))
    cax = ax.inset_axes([x0 + 0.02, y0 + 0.16, 0.175, 0.035], zorder=5)
    cb = fig.colorbar(mcm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    tk = np.linspace(-vmax, vmax, 5); cb.set_ticks(tk); cb.set_ticklabels(["%+g" % t for t in tk]); cb.ax.tick_params(labelsize=6.5, length=2, pad=1.5); cb.outline.set_linewidth(0.5)
    ax.text(x0 + 0.108, y0 + 0.245, "Sen slope (% of mean per decade)", transform=ax.transAxes, ha="center", va="center", fontsize=7, zorder=6)
    ax.scatter([x0 + 0.03], [y0 + 0.095], s=22, transform=ax.transAxes, c="#dddddd", edgecolors="black", linewidths=0.7, zorder=6, clip_on=False)
    ax.text(x0 + 0.06, y0 + 0.095, "FDR significant (n = %d)" % int(sig3.sum()), transform=ax.transAxes, ha="left", va="center", fontsize=6.5, zorder=6)
    ax.scatter([x0 + 0.03], [y0 + 0.045], s=10, transform=ax.transAxes, c="#dddddd", edgecolors="#777777", linewidths=0.3, alpha=0.7, zorder=6, clip_on=False)
    ax.text(x0 + 0.06, y0 + 0.045, "not significant, size = upland", transform=ax.transAxes, ha="left", va="center", fontsize=6.5, zorder=6)
    # histogram inset over land (Syria / Iraq)
    hx0, hy0 = 0.615, 0.035
    ax.add_patch(Rectangle((hx0, hy0), 0.365, 0.23, transform=ax.transAxes, facecolor="white", edgecolor="#333333", linewidth=0.6, alpha=0.92, zorder=4))
    hax = ax.inset_axes([hx0 + 0.04, hy0 + 0.06, 0.30, 0.13], zorder=5)
    vh = sen_a_pct[tr_mask & np.isfinite(sen_a_pct)]
    bins = np.linspace(-vmax, vmax, 33)
    hax.hist(np.clip(vh, -vmax + 1e-6, vmax - 1e-6), bins=bins, color="#9ecae1", edgecolor="#333333", linewidth=0.3)
    hax.axvline(0, color="#333333", linewidth=0.6)
    hax.axvline(np.nanmedian(vh), color="#b2182b", linewidth=0.9)
    hax.set_xlim(-vmax, vmax); hax.tick_params(labelsize=5.5, length=2, pad=1); hax.set_yticks([])
    for s_ in hax.spines.values():
        s_.set_linewidth(0.5)
    hax.set_facecolor("white")
    ax.text(hx0 + 0.1825, hy0 + 0.205, "Reaches inside Turkiye, n = %s, median %+.1f %% per decade" % (format(int(vh.size), ","), float(np.nanmedian(vh))),
            transform=ax.transAxes, ha="center", va="center", fontsize=6.5, zorder=6)
    ax.text(hx0 + 0.1825, hy0 + 0.02, "p < 0.05: up %.0f %%, down %.0f %%; FDR: up %d, down %d" % (
        100 * tr_summary["annual_maximum"]["share_p05_up"], 100 * tr_summary["annual_maximum"]["share_p05_down"],
        tr_summary["annual_maximum"]["n_fdr_up"], tr_summary["annual_maximum"]["n_fdr_down"]), transform=ax.transAxes, ha="center", va="center", fontsize=6.2, zorder=6)
    p_ = fresh_path(BASE + "/figures/fig_trends_%s_%s%s.png" % (args.member, args.tag, SFX)); fig.savefig(p_, dpi=160); plt.close(fig); fig_paths["trends"] = p_
    # (d) GEV diagnostics
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.4), dpi=160)
    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.17, top=0.86, wspace=0.28)
    a0, a1, a2 = axs
    kc = gk[core]; kc = kc[np.isfinite(kc)]
    bins = np.linspace(-1.0, 1.0, 41)
    a0.hist(np.clip(gk[valid & comp_s], -0.999, 0.999), bins=bins, color="#d9d9d9", edgecolor="#555555", linewidth=0.3, label="all complete (n = %s)" % format(int((valid & comp_s).sum()), ","))
    a0.hist(np.clip(kc, -0.999, 0.999), bins=bins, color="#9ecae1", edgecolor="#333333", linewidth=0.3, alpha=0.9, label="inside Turkiye (n = %s)" % format(int(kc.size), ","))
    a0.axvline(0, color="#333333", linewidth=0.7); a0.axvline(np.median(kc), color="#b2182b", linewidth=0.9)
    a0.set_xlabel("GEV shape kappa (L-moments)", fontsize=8); a0.set_ylabel("Reaches", fontsize=8)
    a0.set_title("(a) Shape, median %.3f, kappa < 0 in %.0f %%" % (np.median(kc), 100 * (kc < 0).mean()), fontsize=8.5)
    a0.legend(fontsize=6.5, frameon=False, loc="upper left")
    m1 = core & np.isfinite(band100_rel)
    a1.scatter(up_s[m1], band100_rel[m1], s=2.5, c="#9ecae1", edgecolors="none", alpha=0.5, rasterized=True)
    ub = np.array([100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 200000], dtype=float)
    med_b = []; ctr = []
    for lo, hi in zip(ub[:-1], ub[1:]):
        mm_ = m1 & (up_s >= lo) & (up_s < hi)
        if mm_.sum() >= 5:
            med_b.append(np.median(band100_rel[mm_])); ctr.append(np.sqrt(lo * hi))
    a1.plot(ctr, med_b, "-o", color="#b2182b", markersize=3.5, linewidth=1.2, label="median by size bin")
    a1.set_xscale("log"); a1.set_ylim(0, min(3.0, float(np.nanpercentile(band100_rel[m1], 99)) * 1.05 if m1.any() else 3.0))
    a1.set_xlabel("Upland area (km2)", fontsize=8); a1.set_ylabel("(Q100 p95 - p5) / Q100", fontsize=8)
    a1.set_title("(b) Bootstrap band width of Q100, median %.2f" % np.nanmedian(band100_rel[m1]), fontsize=8.5)
    a1.legend(fontsize=6.5, frameon=False, loc="upper right")
    adc = AD[core]; adc = adc[np.isfinite(adc)]
    bins = np.linspace(0, 5, 51)
    a2.hist(np.clip(adc, 0, 4.999), bins=bins, color="#9ecae1", edgecolor="#333333", linewidth=0.3)
    a2.axvline(AD_CRIT, color="#b2182b", linewidth=0.9); a2.axvline(AD_CRIT_EST, color="#b2182b", linewidth=0.7, linestyle="--")
    a2.text(AD_CRIT + 0.05, 0.95, "2.492 (asymptotic 5 %%)\nrejected %.1f %%" % (100 * (adc > AD_CRIT).mean()), transform=a2.get_xaxis_transform(), fontsize=6.5, va="top", ha="left")
    a2.text(AD_CRIT_EST + 0.05, 0.62, "0.752 indicative\n%.0f %% above" % (100 * (adc > AD_CRIT_EST).mean()), transform=a2.get_xaxis_transform(), fontsize=6.5, va="top", ha="left")
    a2.set_xlabel("Anderson-Darling A2 vs fitted GEV", fontsize=8); a2.set_ylabel("Reaches", fontsize=8)
    a2.set_title("(c) Goodness of fit, median A2 %.2f" % np.median(adc), fontsize=8.5)
    for a_ in axs:
        a_.tick_params(labelsize=7, length=2.5)
        for s_ in a_.spines.values():
            s_.set_linewidth(0.8); s_.set_color("black")
    fig.suptitle("GEV diagnostics, %d water years, complete reaches inside Turkiye, %s %s" % (n_wy, args.member, args.tag), fontsize=9, y=0.975)
    p_ = fresh_path(BASE + "/figures/fig_gev_diagnostics_%s_%s%s.png" % (args.member, args.tag, SFX)); fig.savefig(p_, dpi=160); plt.close(fig); fig_paths["gev_diagnostics"] = p_
    log("figures -> %s" % fig_paths)

summary["outputs"]["figures"] = fig_paths
summary["runtime"] = dict(seconds=round(time.time() - T0, 1), peak_rss_mb=peak_rss_mb(), chunk=args.chunk, boot_chunk=args.boot_chunk)
json_path = fresh_path(BASE + "/tables/floodfreq_summary_%s_%s%s.json" % (args.member, args.tag, SFX))
with open(json_path, "w", encoding="utf-8") as f:
    json.dump(jsonable(summary), f, indent=1)
summary["outputs"]["summary_json"] = json_path
log("summary -> %s; total %.1f s, peak RSS %.0f MB" % (json_path, time.time() - T0, peak_rss_mb() or -1))
_logf.close()
