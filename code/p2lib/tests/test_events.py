"""test_events.py  Independent tests of p2lib/events.py (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  The synthetic tests of the code design v1 (review/p2_code_design_v1.md, section 3, "synthetic_tests" of module events) plus the
  checks the tester judged necessary for the spec definitions the module implements (design_spec_paper2_2026-09-11_r6.md sections
  3.6, 4.1, 4.2, 4.3 chain; D17). Every test compares against a KNOWN truth that is computed here independently of the module:
  hand-worked cases, brute-force pure-Python definitions, scipy.stats.kendalltau on block pairs built here, a primal linear
  programme for the quantile regression, closed-form copula values, or Monte Carlo sizes with stated tolerances.

Spec sections covered
  4.1 thresholds, declustering (runs, intervals, e-folding), extremal index, window maxima, one-to-one joint events, N_SH,
  conditional samples, PIT and z-score adjustment, time-varying threshold; 4.2 items 1 to 5; 4.3 the per-replicate chain;
  design 2.3 (missing values), 2.4 (thresholds); house rules (no U+2013 or U+2014).

Inputs
  None from disk (synthetic arrays only, because a test needs a known truth; D9 itself is met from 11 September 2026, p2_config.D9).
  The real series are never opened here (wording of the records round, 14 September 2026; previous version in code/_prev).

Outputs
  Log: logs/p2lib_tests_events.log (one line per check with its truth and result, through p2_config.logger).

Usage
  cd <P2_ROOT>
  python -m pytest code/p2lib/tests/test_events.py -q          (pytest)
  python code/p2lib/tests/test_events.py                        (standalone fallback runner when pytest is absent)

Created 11 September 2026 (P2 code build, independent test of module events).
Revised 11 September 2026 after the review of module events (copy before the edit: code/_prev/p2lib_tests_test_events_pre_reviewfix_2026-09-11.py):
  block_series b0 checked against the brute-force definition (b0 = 0 when lo >= 0); lag_search checked at the S18 window [0, 0];
  ChainOptions rejection of windows without lag 0; the S17 bootstrap covariate (drawn source years) checked; the chi and chi-bar
  tolerances restated as Monte Carlo sampling errors of the rank-based estimator (chi-bar(0.95) under independence 0.02 -> 0.03,
  which is 3 sd; chi(0.98) under independence 0.1 -> 0.02, about 6 sd of 0.003), recorded in review/p2_code_design_v1.md 3.2.
Revised 11 September 2026 for events v1.2 (copy before the edit: code/_prev/p2lib_tests_test_events_pre_kernelguard_2026-09-11.py):
  test_window_max_refuses_window_without_zero also calls the private kernel E._winmax directly (windows (2, 5) and (-6, -2), an
  undersized pad, and a valid window against the brute-force maximum); the independence sd of chi-bar in test_chi_chibar_truths is
  stated as the first-order delta method (0.0062, 0.0100, 0.0198) beside the simulated values (0.0063, 0.0103, 0.0204) and the Gumbel
  chi sd as the empirical copula process variance (0.0094 at u = 0.98, n = 100,000); no tolerance changes.
"""
import os
import sys
import time

import numpy as np
from scipy import optimize, stats

_CODE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402
import p2lib  # noqa: E402
from p2lib import events as E  # noqa: E402
from p2lib.common_events import Calendar, ChainOptions, chain_options, resampled_calendar  # noqa: E402

LOGFILE = C.LOGS + "/p2lib_tests_events.log"
_log = C.logger(LOGFILE)
_log("test_events start: %s; numpy %s, scipy %s" % (E.__version__, np.__version__, __import__("scipy").__version__))


# ================================================================================================ helpers (truths built here)
def report(name, truth, result, ok, tol=None):
    """Log one check with its truth and result, then assert."""
    _log("%-58s truth=%s result=%s%s -> %s" % (name, truth, result, "" if tol is None else " tol=%s" % tol, "ok" if ok else "FAIL"))
    assert ok, "%s: truth %s, result %s" % (name, truth, result)


def make_calendar(ny, start_year=1981):
    """Water-year calendar (1 September to 31 August) of ny years from start_year; returns (Calendar, dates)."""
    d0 = np.datetime64("%d-09-01" % start_year)
    d1 = np.datetime64("%d-09-01" % (start_year + ny))
    dates = np.arange(d0, d1)
    Y = dates.astype("datetime64[Y]").astype(np.int64) + 1970
    M = dates.astype("datetime64[M]").astype(np.int64) % 12 + 1
    D = (dates - dates.astype("datetime64[M]")).astype(np.int64) + 1
    wy = np.where(M >= 9, Y, Y - 1)
    return Calendar(wy, M, D), dates


def doy_frac(cal):
    """Day of year as a fraction of the year, from the leap-calendar index."""
    return cal.didx / 366.0


def gumbel_copula_sample(n, theta, rng):
    """Bivariate Gumbel copula sample by the Marshall and Olkin algorithm with a positive stable variate (Chambers, Mallows and
    Stuck); theta = 1 gives independence. Truth for chi = 2 - 2^(1/theta) and tau = 1 - 1/theta."""
    alpha = 1.0 / theta
    if alpha >= 1.0:
        return rng.uniform(size=(n, 2))
    U = rng.uniform(0.0, np.pi, n)
    W = rng.exponential(1.0, n)
    V = (np.sin(alpha * U) / np.sin(U) ** (1.0 / alpha)) * (np.sin((1.0 - alpha) * U) / W) ** ((1.0 - alpha) / alpha)
    Ex = rng.exponential(1.0, (n, 2))
    return np.exp(-(Ex / V[:, None]) ** (1.0 / theta))


def winmax_naive(x, lo, hi):
    """Brute-force window maximum over the valid days t + lo .. t + hi inside the record, -inf where none is valid."""
    x = np.asarray(x, np.float64)
    n = x.size
    out = np.full(n, -np.inf)
    for t in range(n):
        seg = x[max(0, t + lo):min(n, t + hi + 1)]
        v = seg[np.isfinite(seg)]
        if v.size:
            out[t] = v.max()
    return out


def runs_naive(x, u, r):
    """Runs declustering written from the spec definition: exceedances separated by fewer than r non-exceedance days share a cluster;
    the peak is the first day of the cluster maximum."""
    ex = [t for t in range(len(x)) if x[t] > u]      # NaN > u is False
    clusters = []
    for t in ex:
        if clusters and (t - clusters[-1][-1] - 1) < r:
            clusters[-1].append(t)
        else:
            clusters.append([t])
    peaks = []
    for c in clusters:
        vals = [x[t] for t in c]
        peaks.append(c[int(np.argmax(vals))])
    return peaks


def intervals_naive(x, u):
    """Intervals declustering written from Ferro and Segers (2003) as fixed in spec 4.1 and the module's OPEN_DEFAULTS."""
    ex = [t for t in range(len(x)) if x[t] > u]
    N = len(ex)
    if N == 0:
        return [], np.nan, 0
    if N == 1:
        return ex, 1.0, 0
    T = np.diff(ex).astype(np.float64)
    if T.max() <= 2:
        th = 2.0 * T.sum() ** 2 / ((N - 1) * (T ** 2).sum())
    else:
        den = ((T - 1) * (T - 2)).sum()
        th = 2.0 * (T - 1).sum() ** 2 / ((N - 1) * den) if den > 0 else 1.0
    th = min(th, 1.0)
    Cn = min(int(np.floor(th * N)) + 1, N)
    thr = 0 if Cn >= N else int(np.sort(T)[::-1][Cn - 1])
    clusters = [[ex[0]]]
    for i in range(1, N):
        if T[i - 1] > thr:
            clusters.append([ex[i]])
        else:
            clusters[-1].append(ex[i])
    peaks = [c[int(np.argmax([x[t] for t in c]))] for c in clusters]
    return peaks, th, thr


def match_naive(hp, hv, qp, qv, lo, hi):
    """One-to-one matching written from spec 4.1: H peaks in descending H, each takes the unused Q peak with lag in [lo, hi],
    ties to the smaller absolute lag then to the larger Q. Returns the list of (t_H, t_Q, lag)."""
    order = sorted(range(len(hp)), key=lambda i: (-hv[i], hp[i]))
    used = set()
    pairs = []
    for i in order:
        cands = [(abs(qp[j] - hp[i]), -qv[j], j) for j in range(len(qp)) if lo <= qp[j] - hp[i] <= hi and j not in used]
        if cands:
            j = min(cands)[2]
            used.add(j)
            pairs.append((hp[i], qp[j], qp[j] - hp[i]))
    return pairs


def pit_naive(X, didx, half):
    """Brute-force PIT of spec 4.1: mid-rank of x(t) among the valid values within +-half days of the same leap-calendar day of year
    (circular on 366) across all years, divided by (n + 1)."""
    X = np.asarray(X, np.float64)
    nd, nm = X.shape
    A = np.full((nd, nm), np.nan)
    d = np.asarray(didx)
    dist = np.minimum((d[:, None] - d[None, :]) % 366, (d[None, :] - d[:, None]) % 366)
    near = dist <= half
    for m in range(nm):
        for t in range(nd):
            v = X[t, m]
            if not np.isfinite(v):
                continue
            pool = X[near[t], m]
            pool = pool[np.isfinite(pool)]
            less = np.count_nonzero(pool < v)
            eq = np.count_nonzero(pool == v)
            A[t, m] = (less + (eq + 1) / 2.0) / (pool.size + 1.0)
    return A


def zscore_naive(X, didx, half, ddof=1):
    X = np.asarray(X, np.float64)
    nd, nm = X.shape
    Z = np.full((nd, nm), np.nan)
    d = np.asarray(didx)
    dist = np.minimum((d[:, None] - d[None, :]) % 366, (d[None, :] - d[:, None]) % 366)
    near = dist <= half
    for m in range(nm):
        for t in range(nd):
            v = X[t, m]
            if not np.isfinite(v):
                continue
            pool = X[near[t], m]
            pool = pool[np.isfinite(pool)]
            if pool.size < 2:
                continue
            sd = pool.std(ddof=ddof)
            if sd > 0:
                Z[t, m] = (v - pool.mean()) / sd
    return Z


def block_pairs_naive(q, h, b0, nbk, lag):
    """Aligned 3-day block pairs of one mouth at one lag, built here: H block maximum over the valid days of 3b .. 3b + 2 (NaN if
    none), Q block maximum over 3b + lag .. 3b + lag + 2; returns (h3, q3, valid)."""
    s = 3 * np.arange(b0, b0 + nbk)
    h3 = np.array([np.nanmax(h[a:a + 3]) if np.isfinite(h[a:a + 3]).any() else np.nan for a in s])
    q3 = np.array([np.nanmax(q[a + lag:a + lag + 3]) if np.isfinite(q[a + lag:a + lag + 3]).any() else np.nan for a in s])
    return h3, q3, np.isfinite(h3) & np.isfinite(q3)


def chi_naive(h3, q3, u):
    n = h3.size
    U = stats.rankdata(h3) / (n + 1.0)
    V = stats.rankdata(q3) / (n + 1.0)
    Cn = np.mean((U <= u) & (V <= u))
    return 2.0 - np.log(Cn) / np.log(u), 2.0 * np.log(1.0 - u) / np.log(1.0 - 2.0 * u + Cn) - 1.0


def cep_naive(Q, H, uQ, uH, hp, qp, month, lo, hi):
    """CEP, baselines and LMF written from spec 4.2 item 4."""
    qwin = winmax_naive(Q, lo, hi)
    hwin = winmax_naive(H, -hi, -lo)
    month = np.asarray(month)
    out = {}
    for tag, win, u, peaks in (("QH", qwin, uQ, hp), ("HQ", hwin, uH, qp)):
        ex = win > u
        cep = np.mean(ex[peaks]) if len(peaks) else np.nan
        pall = np.mean(ex)
        pmon = 0.0
        if len(peaks):
            for mo in range(1, 13):
                w = np.mean(month[peaks] == mo)
                sel = month == mo
                if sel.any():
                    pmon += w * np.mean(ex[sel])
        else:
            pmon = np.nan
        out["CEP_" + tag] = cep
        out["Pbase_all_" + tag[0]] = pall
        out["Pbase_mon_" + tag[0]] = pmon
        out["LMF_" + tag] = cep / pmon if (len(peaks) and pmon > 0) else np.nan
    return out


def primal_quantile_regression(y, x, p):
    """Primal LP of the linear quantile regression (Koenker check loss): variables a, b (free), u+, u- >= 0."""
    n = y.size
    c = np.r_[0.0, 0.0, np.full(n, p), np.full(n, 1.0 - p)]
    A_eq = np.hstack([np.ones((n, 1)), x[:, None], np.eye(n), -np.eye(n)])
    res = optimize.linprog(c, A_eq=A_eq, b_eq=y, bounds=[(None, None), (None, None)] + [(0, None)] * (2 * n), method="highs")
    assert res.status == 0, res.message
    return res.x[0], res.x[1], res.fun


def check_loss(y, x, a, b, p):
    r = y - a - b * x
    return float(np.sum(np.where(r >= 0, p * r, (p - 1.0) * r)))


def nan_equal(a, b, tol=0.0):
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    if a.shape != b.shape:
        return False
    na, nb = np.isnan(a), np.isnan(b)
    if not np.array_equal(na, nb):
        return False
    return bool(np.all(np.abs(a[~na] - b[~nb]) <= tol))


# ================================================================================================ constants and hygiene
def test_constants_match_spec_and_package():
    """Spec 3.6, 4.1, 4.2: window [-3, +10], p 0.95, r_H 3, +-15 d, chi levels, e-folding bounds; common_events equals p2lib."""
    truth = (-3, 10, 0.95, 3, 15, (0.90, 0.95, 0.98), 0.01, 3, 10)
    result = (E.LAG_LO, E.LAG_HI, E.P_DEP, E.R_H, E.HALF_PIT, tuple(float(u) for u in E.US_CHI), E.Q_EPS, E.EFOLD_LO, E.EFOLD_HI)
    report("constants vs spec", truth, result, truth == result)
    pkg = (p2lib.LAG_LO, p2lib.LAG_HI, p2lib.P_DEP, p2lib.R_H, p2lib.HALF_PIT, tuple(p2lib.US_CHI), p2lib.Q_EPS, p2lib.EFOLD_LO, p2lib.EFOLD_HI)
    report("constants vs p2lib package", truth, pkg, truth == pkg)
    d = ChainOptions()
    prim = (d.p, d.lag_lo, d.lag_hi, d.r_H, d.q_decluster, d.q_threshold, d.joint_count, d.adjustment, d.half_window)
    truth_prim = (0.95, -3, 10, 3, "intervals", "fixed", "NJ", "pit", 15)
    report("ChainOptions primary defaults (4.8 S00)", truth_prim, prim, prim == truth_prim)


def test_no_dashes_in_module_files():
    """House rule: no U+2013 or U+2014 in events.py, common_events.py, this file."""
    here = os.path.dirname(os.path.abspath(__file__))
    files = [os.path.join(_CODE, "p2lib", "events.py"), os.path.join(_CODE, "p2lib", "common_events.py"), os.path.abspath(__file__),
             os.path.join(here, "__init__.py")]
    bad = []
    for f in files:
        txt = open(f, encoding="utf-8").read()
        if "\u2013" in txt or "\u2014" in txt:
            bad.append(os.path.basename(f))
    report("no U+2013/U+2014 in module and test files", [], bad, not bad)


# ================================================================================================ thresholds (4.1, design 2.4)
def test_col_quantile_and_dependence_thresholds():
    rng = np.random.default_rng(1)
    X = rng.lognormal(size=(2000, 6))
    X[rng.uniform(size=X.shape) < 0.05] = np.nan
    X[:, 5] = np.nan
    for p in (0.90, 0.95, 0.99):
        truth = np.nanquantile(X[:, :5], p, axis=0)
        got = E.col_quantile(X, p)
        report("col_quantile p=%.2f equals nanquantile (linear)" % p, "diff<=1e-12", float(np.max(np.abs(got[:5] - truth))),
               np.allclose(got[:5], truth, atol=1e-12, rtol=0) and np.isnan(got[5]))
    uQ, uH = E.dependence_thresholds(X[:, :3], X[:, 2:5], 0.95)
    ok = np.allclose(uQ, np.nanquantile(X[:, :3], 0.95, axis=0)) and np.allclose(uH, np.nanquantile(X[:, 2:5], 0.95, axis=0))
    report("dependence_thresholds = per-column p-quantile", True, ok, ok)
    one = E.col_quantile(np.array([[3.0], [1.0], [2.0], [np.nan]]), 0.5)
    report("col_quantile median of (3,1,2,NaN)", 2.0, float(one[0]), abs(one[0] - 2.0) < 1e-12)


def test_q_transform():
    Q = np.array([[1.0, 10.0], [3.0, np.nan], [2.0, 30.0]])
    truth = np.log(Q + 0.01 * np.array([2.0, 20.0])[None, :])
    got = E.q_transform(Q)
    report("q_transform = log(Q + 0.01 Q_mean) with nanmean", "exact", float(np.nanmax(np.abs(got - truth))), nan_equal(got, truth, 1e-12))


# ================================================================================================ declustering (4.1, D17)
def test_runs_hand_cases():
    x = np.array([5.0, 0, 0, 5, 0, 0, 0, 5])
    out = np.empty(8, np.int64)
    k = E.runs_peaks(x, 1.0, 3, out)
    report("runs r=3 on [5,0,0,5,0,0,0,5]: peaks (first of tie)", [0, 7], out[:k].tolist(), out[:k].tolist() == [0, 7])
    k = E.runs_peaks(x, 1.0, 2, out)
    report("runs r=2 on the same series", [0, 3, 7], out[:k].tolist(), out[:k].tolist() == [0, 3, 7])
    x2 = np.array([2.0, np.nan, np.nan, 3.0, 1.0, 4.0])
    k = E.runs_peaks(x2, 1.5, 3, out)
    report("runs: NaN is a non-exceedance, max in cluster", [5], out[:k].tolist(), out[:k].tolist() == [5])
    k = E.runs_peaks(x2, 1.5, 1, out)
    report("runs r=1: only consecutive exceedances join (day 4 separates 3 and 5)", [0, 3, 5], out[:k].tolist(), out[:k].tolist() == [0, 3, 5])
    k = E.runs_peaks(x2, 1.5, 2, out)
    report("runs r=2: 2 NaN days split 0 and 3; 3 and 5 join", [0, 5], out[:k].tolist(), out[:k].tolist() == [0, 5])
    c = E.decluster(np.full(20, np.nan), 0.0, "runs", r=3)
    report("runs on all-NaN series: 0 clusters", 0, c.n, c.n == 0)


def test_intervals_hand_cases():
    """Ferro and Segers theta by hand: exceedances 0..4 and 50..54 (N = 10): gaps 1,1,1,1,46,1,1,1,1; theta = 2 * 45^2 / (9 * 45 * 44)
    = 0.22727; C = floor(2.27) + 1 = 3; third largest gap 1; only the gap 46 separates: 2 clusters."""
    x = np.zeros(60)
    x[[0, 1, 2, 3, 4]] = [1, 3, 2, 3, 1]
    x[[50, 51, 52, 53, 54]] = [2, 2, 5, 5, 1]
    out = np.empty(60, np.int64)
    exc = np.empty(60, np.int64)
    gaps = np.empty(60, np.int64)
    k, th, gap = E.intervals_peaks(x, 0.5, out, exc, gaps)
    truth_th = 2.0 * 45.0 ** 2 / (9.0 * 45.0 * 44.0)
    report("intervals: theta by hand", round(truth_th, 6), round(th, 6), abs(th - truth_th) < 1e-12)
    report("intervals: clusters, gap, peaks", (2, 1, [1, 52]), (k, gap, out[:k].tolist()), k == 2 and gap == 1 and out[:k].tolist() == [1, 52])
    # largest gap <= 2: exceedances 0,1,2,4,5: theta = 2 * 5^2 / (4 * 7) = 1.79 -> capped 1; C = 6 -> N; thr 0; 5 clusters
    x = np.zeros(10)
    x[[0, 1, 2, 4, 5]] = [1, 2, 3, 4, 5]
    k, th, gap = E.intervals_peaks(x, 0.5, out, exc, gaps)
    report("intervals: max gap <= 2 form, theta capped at 1, N clusters", (5, 1.0, 0), (k, th, gap), k == 5 and th == 1.0 and gap == 0)
    k, th, gap = E.intervals_peaks(np.zeros(10), 0.5, out, exc, gaps)
    report("intervals: no exceedance", (0, "nan", 0), (k, th, gap), k == 0 and np.isnan(th) and gap == 0)
    x = np.zeros(10)
    x[4] = 1
    k, th, gap = E.intervals_peaks(x, 0.5, out, exc, gaps)
    report("intervals: one exceedance", (1, 1.0, [4]), (k, th, out[:k].tolist()), k == 1 and th == 1.0 and out[:1].tolist() == [4])


def test_declustering_against_naive_definitions():
    """Design test 1: 200 random series with ties, NaN runs and exceedances at both ends; runs_peaks equals the naive spec definition
    (and ref_runs); intervals_peaks equals the naive Ferro and Segers definition (and ref_intervals); decluster agrees."""
    rng = np.random.default_rng(20260911)
    bad_runs = bad_int = bad_disp = 0
    n_int_checked = 0
    for it in range(200):
        n = int(rng.integers(30, 400))
        x = np.round(rng.exponential(1.0, n) * rng.integers(1, 4), 1)     # ties
        if rng.uniform() < 0.7:
            a = int(rng.integers(0, n))
            x[a:a + int(rng.integers(1, 15))] = np.nan
        x[0] = 9.0
        x[-1] = 9.0
        u = float(np.nanquantile(x, rng.choice([0.5, 0.8, 0.9])))
        out = np.empty(n, np.int64)
        exc = np.empty(n, np.int64)
        gaps = np.empty(n, np.int64)
        for r in (1, 3, 5):
            k = E.runs_peaks(x, u, r, out)
            if out[:k].tolist() != runs_naive(x, u, r) or out[:k].tolist() != E.ref_runs(x, u, r):
                bad_runs += 1
            if E.decluster(x, u, "runs", r=r).peaks.tolist() != runs_naive(x, u, r):
                bad_disp += 1
        k, th, gap = E.intervals_peaks(x, u, out, exc, gaps)
        pk, th2, thr2 = intervals_naive(x, u)
        n_int_checked += 1
        if out[:k].tolist() != pk or not (np.isclose(th, th2) or (np.isnan(th) and np.isnan(th2))) or gap != thr2:
            bad_int += 1
        if out[:k].tolist() != E.ref_intervals(x, u):
            bad_int += 1
        c = E.decluster(x, u, "intervals")
        if c.peaks.tolist() != pk or c.n != len(pk) or not np.allclose(c.values, x[c.peaks]):
            bad_disp += 1
    report("runs_peaks vs naive/ref on 200 series x 3 r (mismatches)", 0, bad_runs, bad_runs == 0)
    report("intervals_peaks vs naive/ref on 200 series (mismatches)", 0, bad_int, bad_int == 0)
    report("decluster dispatcher agrees (mismatches)", 0, bad_disp, bad_disp == 0)


def test_efolding_run_length():
    """S23 truths: AR(1) phi 0.8 has r_k = 0.8^k, first below 1/e at k = 5; phi 0.5 gives k = 2 bounded to 3; white noise 3;
    phi 0.95 gives k = 20 bounded to 10. n = 60,000 so the sampling error of r_k (about 0.009 at phi 0.8) is far below the margins."""
    r = E.autocorrelation(np.array([1.0, 2.0, 3.0, 4.0]), 2)
    report("autocorrelation of 1,2,3,4 at lags 1, 2", (0.25, -0.3), tuple(np.round(r, 12)), np.allclose(r, [0.25, -0.3]))
    rng = np.random.default_rng(5)
    n = 60000
    res = {}
    for phi, truth in ((0.8, 5), (0.5, 3), (0.0, 3), (0.95, 10)):
        e = rng.normal(size=n)
        x = np.empty(n)
        x[0] = e[0]
        for t in range(1, n):
            x[t] = phi * x[t - 1] + e[t]
        res[phi] = (E.efolding_run_length(x), truth)
    ok = all(v[0] == v[1] for v in res.values())
    report("efolding_run_length AR(1) phi 0.8/0.5/0/0.95", {k: v[1] for k, v in res.items()}, {k: v[0] for k, v in res.items()}, ok)
    # decluster(method="efolding") uses r from x_adj and equals runs with that r
    e = rng.normal(size=5000)
    x = np.empty(5000)
    x[0] = e[0]
    for t in range(1, 5000):
        x[t] = 0.8 * x[t - 1] + e[t]
    c = E.decluster(x, 1.5, "efolding", x_adj=x)
    truth = runs_naive(x, 1.5, 5)
    report("decluster efolding = runs with r = 5", (5, len(truth)), (c.r, c.n), c.r == 5 and c.peaks.tolist() == truth)
    x_nan = x.copy()
    x_nan[100:200] = np.nan
    report("autocorrelation with NaN gaps is finite", True, bool(np.all(np.isfinite(E.autocorrelation(x_nan, 10)))),
           bool(np.all(np.isfinite(E.autocorrelation(x_nan, 10)))))


def test_extremal_index_recovery():
    """Design test 2: X_t = max(Z_t, Z_t-1), Z iid unit Frechet, theta = 1/2; the intervals estimator at the 0.95 quantile over 50
    series of about 15,000 days: median within 0.05 of 0.5; the 90 % water-year bootstrap band covers 0.5 in at least 75 % of series
    (binomial 3.5 sd below 0.90 at 50 series). iid Z gives theta above 0.95."""
    cal, _ = make_calendar(41, 1981)      # 14,975 days
    rng = np.random.default_rng(77)
    ths, cover = [], []
    th_iid = []
    for s in range(50):
        Z = -1.0 / np.log(rng.uniform(size=cal.nd + 1))
        X = np.maximum(Z[1:], Z[:-1])
        u = np.quantile(X, 0.95)
        th, lo, hi = E.extremal_index(X, u, cal, rng, B=199)
        ths.append(th)
        cover.append(lo <= 0.5 <= hi)
        Xi = -1.0 / np.log(rng.uniform(size=cal.nd))
        th2, _, _ = E.extremal_index(Xi, np.quantile(Xi, 0.95), cal, rng, B=9)
        th_iid.append(th2)
    med = float(np.median(ths))
    cov = float(np.mean(cover))
    report("extremal index median (theta = 0.5)", 0.5, round(med, 4), abs(med - 0.5) < 0.05, 0.05)
    report("bootstrap 90 % band covers 0.5 (share of 50)", ">=0.75 (about 0.90)", round(cov, 3), cov >= 0.75)
    report("iid Frechet: median theta", ">0.95", round(float(np.median(th_iid)), 4), np.median(th_iid) > 0.95)
    # p given: threshold recomputed per replicate; the point estimate is unchanged
    th3, lo3, hi3 = E.extremal_index(X, u, cal, np.random.default_rng(1), B=49, p=0.95)
    report("extremal_index(p=0.95) point estimate equals fixed-u estimate", round(th, 6), round(th3, 6), abs(th3 - th) < 1e-12)


# ================================================================================================ window maxima, matching, samples (4.1)
def test_window_max_vs_naive():
    rng = np.random.default_rng(3)
    x = rng.normal(size=500)
    x[:5] = np.nan
    x[100:130] = np.nan
    x[-3:] = np.nan
    bad = 0
    for lo, hi in ((-3, 10), (-10, 3), (0, 0), (-3, 3), (-5, 0), (0, 4)):
        got = E.window_max(x, lo, hi)
        if not np.array_equal(got, winmax_naive(x, lo, hi)):
            bad += 1
    report("window_max equals naive on 6 windows containing 0, NaN edges (mismatches)", 0, bad, bad == 0)
    X = np.column_stack([x, rng.normal(size=500)])
    got = E.window_max(X, -3, 10)
    ok = np.array_equal(got[:, 0], winmax_naive(x, -3, 10)) and np.array_equal(got[:, 1], winmax_naive(X[:, 1], -3, 10))
    report("window_max 2-D per column", True, ok, ok)
    allnan = E.window_max(np.full(20, np.nan), -3, 10)
    report("window_max of all-NaN series is -inf", True, bool(np.all(np.isneginf(allnan))), bool(np.all(np.isneginf(allnan))))


def test_window_max_refuses_window_without_zero():
    """The kernel _winmax indexes pad[t - lo] in a buffer of n + w entries, which is inside the buffer only when lo <= 0 <= hi (all
    spec windows contain 0). A window on one side of 0 must be refused with an exception, not corrupt memory (observed: Windows
    fatal exception 0xc0000374 for (-6, -2)) or wrap to wrong values (lo > 0). Run in a subprocess so that a crash cannot kill
    the suite; truth: the child prints 'refused' for both windows. The private kernel E._winmax is also called directly: it must
    refuse (2, 5) and (-6, -2) with correctly sized buffers and (-3, 10) with a pad of n instead of n + 14 entries, and return the
    brute-force maximum on (-3, 10) with correct buffers (events v1.2)."""
    import subprocess
    code = "\n".join([
        "import sys; sys.path.insert(0, %r); import numpy as np; from p2lib import events as E" % _CODE,
        "x = np.arange(200.0)",
        "for lo, hi in ((2, 5), (-6, -2)):",
        "    try:",
        "        out = E.window_max(x, lo, hi)",
        "        ref = np.array([np.max(x[max(0, t + lo):min(200, t + hi + 1)]) if min(200, t + hi + 1) > max(0, t + lo) else -np.inf for t in range(200)])",
        "        print('returned', lo, hi, np.array_equal(out, ref))",
        "    except (ValueError, AssertionError, NotImplementedError):",
        "        print('refused', lo, hi)",
        "for lo, hi, npad in ((2, 5, 204), (-6, -2, 205), (-3, 10, 200)):",
        "    try:",
        "        E._winmax(x, lo, hi, np.empty(200), np.empty(npad), np.empty(npad), np.empty(npad))",
        "        print('kernel returned', lo, hi, npad)",
        "    except ValueError:",
        "        print('kernel refused', lo, hi, npad)",
        "o = np.empty(200); E._winmax(x, -3, 10, o, np.empty(214), np.empty(214), np.empty(214))",
        "print('kernel valid', bool(np.array_equal(o, np.array([np.max(x[max(0, t - 3):min(200, t + 11)]) for t in range(200)]))))",
    ])
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300, env=dict(os.environ, PYTHONIOENCODING="utf-8"))
    lines = [ln for ln in r.stdout.splitlines() if ln.startswith(("refused", "returned", "kernel"))]
    truth = ["refused 2 5", "refused -6 -2", "kernel refused 2 5 204", "kernel refused -6 -2 205", "kernel refused -3 10 200",
             "kernel valid True"]
    ok = r.returncode == 0 and lines == truth
    report("window_max and kernel _winmax refuse windows without 0 and short buffers (subprocess)", truth, (r.returncode, lines), ok)


def test_match_pairs_hand_cases():
    # descending H priority: H(0)=2, H(5)=3 share the Q peak at 4; the larger H (t=5) takes it
    p = E.match_pairs([0, 5], [2.0, 3.0], [4], [1.0], -3, 10)
    report("matching: larger H first", [[5, 4, -1]], p.tolist(), p.tolist() == [[5, 4, -1]])
    # equal absolute lag: larger Q wins
    p = E.match_pairs([10], [1.0], [8, 12], [5.0, 7.0], -3, 10)
    report("matching: equal |lag| goes to the larger Q", [[10, 12, 2]], p.tolist(), p.tolist() == [[10, 12, 2]])
    # smaller |lag| beats larger Q
    p = E.match_pairs([10], [1.0], [9, 12], [1.0, 100.0], -3, 10)
    report("matching: smaller |lag| beats larger Q", [[10, 9, -1]], p.tolist(), p.tolist() == [[10, 9, -1]])
    # window edges: -3 and +10 included, -4 and +11 excluded
    inc = [E.match_pairs([20], [1.0], [20 + l], [1.0], -3, 10).shape[0] for l in (-3, 10)]
    exc = [E.match_pairs([20], [1.0], [20 + l], [1.0], -3, 10).shape[0] for l in (-4, 11)]
    report("matching: edges -3,+10 included, -4,+11 excluded", ([1, 1], [0, 0]), (inc, exc), inc == [1, 1] and exc == [0, 0])
    # one Q cluster inside two H windows: matched once; count_nsh counts both
    Q = np.zeros(40)
    Q[15] = 9.0
    p = E.match_pairs([10, 14], [3.0, 2.0], [15], [9.0], -3, 10)
    nsh = E.count_nsh([10, 14], E.window_max(Q, -3, 10), 1.0)
    report("one Q cluster in two H windows: N_J 1, N_SH 2", (1, 2), (p.shape[0], nsh), p.shape[0] == 1 and nsh == 2)
    # unsorted Q peaks are accepted
    p = E.match_pairs([10], [1.0], [12, 9], [7.0, 5.0], -3, 10)
    report("matching accepts unsorted Q peaks", [[10, 9, -1]], p.tolist(), p.tolist() == [[10, 9, -1]])
    p = E.match_pairs([], [], [1, 2], [1.0, 2.0])
    report("matching with no H peaks", (0, 3), p.shape, p.shape == (0, 3))


def test_match_pairs_random_vs_naive():
    """Design test 3: 500 random peak sets; match_pairs equals the naive spec definition, ref_match and match_count; one-to-one;
    lags inside the window; N_J <= min(n_H, n_Q)."""
    rng = np.random.default_rng(11)
    bad = 0
    for it in range(500):
        nd = int(rng.integers(50, 600))
        lo, hi = (-3, 10) if it % 4 else (int(rng.integers(-5, 1)), int(rng.integers(0, 12)))
        hp = np.sort(rng.choice(nd, int(rng.integers(0, 25)), replace=False))
        qp = np.sort(rng.choice(nd, int(rng.integers(0, 25)), replace=False))
        hv = rng.integers(1, 6, hp.size).astype(np.float64)     # ties in H and Q values
        qv = rng.integers(1, 6, qp.size).astype(np.float64)
        pairs = E.match_pairs(hp, hv, qp, qv, lo, hi)
        truth = match_naive(hp.tolist(), hv.tolist(), qp.tolist(), qv.tolist(), lo, hi)
        x_h = np.zeros(nd)
        x_h[hp] = hv
        x_q = np.zeros(nd)
        x_q[qp] = qv
        ref = E.ref_match(hp.tolist(), x_h, qp.tolist(), x_q, lo, hi)
        used = np.empty(max(qp.size, 1), np.bool_)
        cnt = E.match_count(hp.astype(np.int64), hv, qp.astype(np.int64), qv, lo, hi, used)
        ok = (sorted(map(tuple, pairs.tolist())) == sorted(truth) and pairs.shape[0] == ref == cnt
              and pairs.shape[0] <= min(hp.size, qp.size))
        if pairs.shape[0]:
            ok = ok and len(set(pairs[:, 0])) == pairs.shape[0] and len(set(pairs[:, 1])) == pairs.shape[0]
            ok = ok and np.all(pairs[:, 2] == pairs[:, 1] - pairs[:, 0]) and np.all((pairs[:, 2] >= lo) & (pairs[:, 2] <= hi))
        bad += not ok
    report("match_pairs vs naive, ref_match, match_count on 500 sets (mismatches)", 0, bad, bad == 0)


def test_conditional_samples_and_count_nsh():
    Q = np.arange(30, dtype=np.float64)
    H = 100.0 - np.arange(30)
    H[3] = np.nan
    SH, SQ = E.conditional_samples(Q, H, [5, 20], [12], -3, 10)
    # S_H: H peak day t with max Q over t-3..t+10 -> Q is increasing so max = Q[min(t+10, 29)]
    truth_SH = [[5, 95.0, 15.0], [20, 80.0, 29.0]]
    truth_SQ = [[12, 12.0, 98.0]]      # max H over 2..15, H[3] NaN -> H[2] = 98
    report("conditional_samples S_H (day, H peak, Q_win)", truth_SH, SH.tolist(), SH.tolist() == truth_SH)
    report("conditional_samples S_Q (day, Q peak, H_win)", truth_SQ, SQ.tolist(), SQ.tolist() == truth_SQ)
    H2 = np.full(30, np.nan)
    _, SQ2 = E.conditional_samples(Q, H2, [], [12], -3, 10)
    report("S_Q with no valid H window gives NaN in column 2", True, bool(np.isnan(SQ2[0, 2])), bool(np.isnan(SQ2[0, 2])))
    nsh = E.count_nsh([5, 20, 25], E.window_max(Q, -3, 10), 28.5)
    report("count_nsh: Q_win > u at peaks 20 (29) and 25 (29), not 5 (15)", 2, nsh, nsh == 2)
    report("count_nsh with no H peaks", 0, E.count_nsh([], E.window_max(Q, -3, 10), 0.0), E.count_nsh([], E.window_max(Q, -3, 10), 0.0) == 0)


# ================================================================================================ seasonal adjustment (4.1, D17, S25)
def test_pit_brute_force():
    """PIT against the brute-force definition on 2 water years (with 29 February 2020) and half = 3, ties and NaN; exact."""
    cal, _ = make_calendar(2, 2019)
    rng = np.random.default_rng(9)
    X = np.round(rng.normal(size=(cal.nd, 3)), 1)
    X[rng.uniform(size=X.shape) < 0.1] = np.nan
    X[:, 2] = np.round(np.sin(2 * np.pi * doy_frac(cal)), 1)   # a seasonal, tied column
    got = E.pit_adjust(X, cal.didx, 3)
    truth = pit_naive(X, cal.didx, 3)
    report("pit_adjust equals brute-force mid-rank PIT (half 3, leap year, NaN, ties)", "exact", float(np.nanmax(np.abs(got - truth))),
           nan_equal(got, truth, 1e-12))
    # 29 February present: didx 59 exists and its pool works; NaN in -> NaN out
    feb29 = np.flatnonzero(cal.didx == 59)
    report("29 February has index 59 and a finite PIT", (1, True), (feb29.size, bool(np.isfinite(got[feb29[0], 2]))),
           feb29.size == 1 and np.isfinite(got[feb29[0], 2]))
    report("PIT NaN pattern equals input", True, np.array_equal(np.isnan(got), np.isnan(X)), np.array_equal(np.isnan(got), np.isnan(X)))
    # invariance to the monotone q_transform
    Q = np.exp(rng.normal(size=(cal.nd, 2)))
    a1 = E.pit_adjust(Q, cal.didx, 15)
    a2 = E.pit_adjust(E.q_transform(Q), cal.didx, 15)
    report("PIT invariant to q_transform", "exact", float(np.max(np.abs(a1 - a2))), np.array_equal(a1, a2))


def test_pit_statistical_properties():
    """Design test 4: sinusoid plus iid noise over 43 water years: KS uniformity at 0.01 per day of year passes in at least 95 % of
    days of year; lag-1 autocorrelation of a(t) within 0.03 of 0 (sd 0.008); mean by day of year within 0.1 of 0.5 everywhere;
    integer-valued (tied) series: overall mid-rank mean within 0.01 of 0.5 and tau-b on a(t) equals tau-b on x(t) exactly for the
    values of one day of year (the pool is shared, so ranks are monotone there)."""
    cal, _ = make_calendar(43, 1981)
    rng = np.random.default_rng(2024)
    f = doy_frac(cal)
    x = 3.0 * np.sin(2 * np.pi * f) + rng.normal(size=cal.nd)
    a = E.pit_adjust(x, cal.didx, 15)[:, 0]
    passed = 0
    ndoy = 0
    for d in range(366):
        sel = cal.didx == d
        if sel.sum() < 20:
            continue
        ndoy += 1
        passed += stats.kstest(a[sel], "uniform").pvalue > 0.01
    share = passed / ndoy
    report("PIT KS uniformity per day of year at 0.01 (share passing)", ">=0.95", round(share, 4), share >= 0.95)
    r1 = float(np.corrcoef(a[:-1], a[1:])[0, 1])
    report("PIT lag-1 autocorrelation (iid noise)", "|r1|<0.03", round(r1, 4), abs(r1) < 0.03)
    means = np.array([a[cal.didx == d].mean() for d in range(366) if (cal.didx == d).sum() >= 20])
    sd = np.sqrt(1.0 / 12.0 / 43.0)     # sd of the mean of 43 uniforms = 0.044; the maximum over 366 days reaches about 3.5 sd
    zmax = float(np.max(np.abs(means - 0.5)) / sd)
    report("PIT mean by day of year: max |dev| in units of its sd 0.044", "<4.5", round(zmax, 2), zmax < 4.5)
    report("PIT mean by day of year: average deviation from 0.5", "|.|<0.02", round(float(np.mean(means - 0.5)), 4), abs(np.mean(means - 0.5)) < 0.02)
    xi = np.round(x).astype(np.float64)           # tied series
    yi = np.round(3.0 * np.sin(2 * np.pi * f + 0.3) + rng.normal(size=cal.nd))
    A = E.pit_adjust(np.column_stack([xi, yi]), cal.didx, 15)
    report("tied series: overall mid-rank mean", "0.5+-0.01", round(float(A[:, 0].mean()), 4), abs(A[:, 0].mean() - 0.5) < 0.01)
    bad = 0
    for d in (10, 100, 200, 300):
        sel = cal.didx == d
        t1 = stats.kendalltau(A[sel, 0], A[sel, 1]).statistic
        t2 = stats.kendalltau(xi[sel], yi[sel]).statistic
        bad += not np.isclose(t1, t2, atol=1e-12)
    report("tau-b on a(t) equals tau-b on x(t) within a day of year (4 doys, mismatches)", 0, bad, bad == 0)


def test_zscore_brute_force():
    cal, _ = make_calendar(2, 2019)
    rng = np.random.default_rng(10)
    X = rng.normal(size=(cal.nd, 2)) + np.sin(2 * np.pi * doy_frac(cal))[:, None]
    X[rng.uniform(size=X.shape) < 0.1] = np.nan
    got = E.zscore_adjust(X, cal.didx, 4)
    truth = zscore_naive(X, cal.didx, 4)
    report("zscore_adjust equals brute force (half 4, ddof 1, NaN)", "max diff<=1e-9", float(np.nanmax(np.abs(got - truth))),
           nan_equal(got, truth, 1e-9))
    cal43, _ = make_calendar(43, 1981)
    x = 2.0 * np.sin(2 * np.pi * doy_frac(cal43)) + rng.normal(size=cal43.nd)
    z = E.zscore_adjust(x, cal43.didx, 15)[:, 0]
    means = np.array([z[cal43.didx == d].mean() for d in range(366) if (cal43.didx == d).sum() >= 20])
    report("z-score removes the seasonal mean (max |mean by doy|, sd about 0.15)", "<0.5", round(float(np.max(np.abs(means))), 3),
           float(np.max(np.abs(means))) < 0.5)
    report("z-score overall sd near 1", "1+-0.05", round(float(z.std()), 4), abs(z.std() - 1.0) < 0.05)


# ================================================================================================ CEP and LMF (4.2 item 4)
def test_cep_lmf_exact_and_worlds():
    """Exact: cep_lmf equals the spec definitions written here. Design test 8: 200 worlds of independent H and Q with the same
    winter-peaked seasonal cycle (20 water years): mean LMF within 0.03 of 1, CEP_Q|H > P_base,all in at least 90 % of worlds;
    injected lag-2 dependence gives LMF > 1 in every world."""
    cal, _ = make_calendar(20, 1990)
    rng = np.random.default_rng(31)
    f = doy_frac(cal)
    cyc = np.cos(2 * np.pi * (f - 15.0 / 366))
    lmfs, cep_gt = [], []
    lmf_dep = []
    exact_bad = 0
    for w in range(200):
        H = 1.0 * cyc + rng.normal(size=cal.nd)
        Qi = np.exp(0.8 * cyc + 0.5 * rng.normal(size=cal.nd))
        uH = np.quantile(H, 0.95)
        uQ = np.quantile(Qi, 0.95)
        hp = E.decluster(H, uH, "runs", r=3).peaks
        qp = E.decluster(Qi, uQ, "intervals").peaks
        r = E.cep_lmf(Qi, H, uQ, uH, hp, qp, cal.month, -3, 10)
        if w < 20:
            t = cep_naive(Qi, H, uQ, uH, hp, qp, cal.month, -3, 10)
            for k in t:
                if not (np.isclose(r[k], t[k], atol=1e-12) or (np.isnan(r[k]) and np.isnan(t[k]))):
                    exact_bad += 1
        lmfs.append(r["LMF_QH"])
        cep_gt.append(r["CEP_QH"] > r["Pbase_all_Q"])
        if w < 50:
            Hs = np.r_[H[:2], H[:-2]]
            Qd = np.exp(0.8 * cyc + 0.5 * rng.normal(size=cal.nd) + 0.8 * Hs)
            uQd = np.quantile(Qd, 0.95)
            qpd = E.decluster(Qd, uQd, "intervals").peaks
            lmf_dep.append(E.cep_lmf(Qd, H, uQd, uH, hp, qpd, cal.month, -3, 10)["LMF_QH"])
    report("cep_lmf equals the direct definitions (20 worlds, mismatches)", 0, exact_bad, exact_bad == 0)
    m = float(np.mean(lmfs))
    report("independent H, Q with a shared cycle: mean LMF over 200 worlds", "1+-0.03", round(m, 4), abs(m - 1.0) < 0.03, 0.03)
    report("CEP_Q|H > P_base,all (share of worlds)", ">=0.90", round(float(np.mean(cep_gt)), 3), np.mean(cep_gt) >= 0.90)
    report("injected lag-2 dependence: LMF > 1 (min over 50 worlds)", ">1", round(float(np.min(lmf_dep)), 3), np.min(lmf_dep) > 1.0)
    # empty cluster sets
    r0 = E.cep_lmf(Qi, H, uQ, uH, [], [], cal.month)
    ok = np.isnan(r0["CEP_QH"]) and np.isnan(r0["LMF_QH"]) and np.isnan(r0["CEP_HQ"]) and np.isfinite(r0["Pbase_all_Q"])
    report("cep_lmf with no clusters: CEP and LMF NaN, P_base,all finite", True, ok, ok)
    # time-varying threshold form: Q_win of the excess series against 0 equals the fixed form when u is constant
    ru = E.cep_lmf(Qi, H, np.full(cal.nd, uQ), uH, hp, qp, cal.month)
    ok = all(np.isclose(ru[k], r[k]) for k in ("CEP_QH", "Pbase_all_Q", "Pbase_mon_Q", "LMF_QH"))
    report("cep_lmf with a constant per-day threshold equals the scalar form", True, ok, ok)


# ================================================================================================ lag search, tau, centroid (4.2 item 1)
def test_block_series_bounds():
    for nd, lo, hi in ((4000, -3, 10), (4000, 0, 0), (4001, -3, 3), (3999, -1, 1)):
        Q = np.zeros((nd, 1))
        h3, q3, b0, nbk = E.block_series(Q, Q, lo, hi)
        last = 3 * (b0 + nbk - 1)
        ok = (3 * b0 + lo >= 0 and last + hi + 2 <= nd - 1 and 3 * (b0 + nbk) + hi + 2 > nd - 1 and h3.shape == (nbk, 1)
              and q3.shape == (nd, 1))
        report("block_series bounds nd=%d [%d,%d]: every lagged Q block inside, nbk maximal" % (nd, lo, hi), True, ok, ok)
    # b0 and nbk against the brute-force definition: the blocks 3b (b >= 0) whose lagged Q blocks 3b + l, l in [lo, hi], all lie
    # inside the record; b0 the smallest such b (0 when lo >= 0, 1 for the primary window), nbk their number
    for nd, lo, hi in ((100, 0, 0), (100, -3, 10), (4000, -1, 1), (4000, -3, 3)):
        Q = np.zeros((nd, 1))
        _, _, b0, nbk = E.block_series(Q, Q, lo, hi)
        valid = [b for b in range(nd) if 3 * b + lo >= 0 and 3 * b + hi + 2 <= nd - 1]
        truth = (valid[0], len(valid))
        report("block_series b0, nbk vs brute force nd=%d [%d,%d]" % (nd, lo, hi), truth, (b0, nbk), (b0, nbk) == truth)
    H = np.arange(30, dtype=np.float64).reshape(-1, 1)
    H[[6, 7, 8], 0] = np.nan
    h3, q3, b0, nbk = E.block_series(H, H, -3, 3)
    report("block_series: block without a valid day is NaN, others are maxima", (True, 5.0), (bool(np.isnan(h3[1, 0])), float(h3[0, 0])),
           bool(np.isnan(h3[1, 0])) and h3[0, 0] == 5.0)


def test_lag_search_vs_scipy():
    """Design tests 5 and 9: 4,000-day tied series (rounded), lag_search equals scipy.stats.kendalltau on block pairs built here at
    every lag of [-3, +10] within 1e-12; with H blocks made missing it equals scipy on the pairwise-complete pairs and reports the
    pair counts; an all-NaN column gives NaN and 0 pairs; two mouths at once."""
    rng = np.random.default_rng(4000)
    nd = 4000
    H = np.round(rng.normal(size=(nd, 3)), 1)
    Q = np.round(np.r_[np.zeros(4), H[:-4, 0]] + 0.8 * rng.normal(size=nd), 1)
    Q = np.column_stack([Q, np.round(rng.normal(size=nd), 0), np.round(rng.normal(size=nd), 1)])
    H[rng.choice(nd, 40, replace=False), 1] = np.nan       # scattered NaN days in mouth 1
    H[300:330, 1] = np.nan                                   # 10 whole blocks missing
    H[:, 2] = np.nan                                         # all-missing mouth
    tau, b0, nbk, npairs = E.lag_search(Q, H, -3, 10)
    bad = 0
    maxdiff = 0.0
    for m in (0, 1):
        for li, lag in enumerate(range(-3, 11)):
            h3, q3, v = block_pairs_naive(Q[:, m], H[:, m], b0, nbk, lag)
            t = stats.kendalltau(h3[v], q3[v]).statistic
            maxdiff = max(maxdiff, abs(t - tau[m, li]))
            if abs(t - tau[m, li]) > 1e-12 or npairs[m, li] != v.sum():
                bad += 1
    report("lag_search vs scipy tau-b at 14 lags x 2 mouths, ties and missing blocks (mismatches)", 0, bad, bad == 0, "1e-12")
    _log("info: max |tau diff| = %.2e; pairs mouth 1 at lag 0 = %d of %d blocks" % (maxdiff, npairs[1, 3], nbk))
    ok = bool(np.all(np.isnan(tau[2])) and np.all(npairs[2] == 0))
    report("all-NaN H column: NaN tau and 0 pairs", True, ok, ok)
    report("mouth 1 reports fewer pairs than blocks", True, bool(np.all(npairs[1] < nbk)), bool(np.all(npairs[1] < nbk)))
    # S18 window [0, 0]: the block layout starts at day 0 (b0 = 0) and tau equals scipy on the blocks 0, 3, 6, ...
    tau0, b0z, nbkz, np0 = E.lag_search(Q[:, :2], H[:, :2], 0, 0)
    valid = [b for b in range(nd) if 3 * b + 2 <= nd - 1]
    bad = 0
    for m in (0, 1):
        h3, q3, v = block_pairs_naive(Q[:, m], H[:, m], 0, len(valid), 0)
        if abs(stats.kendalltau(h3[v], q3[v]).statistic - tau0[m, 0]) > 1e-12 or np0[m, 0] != v.sum():
            bad += 1
    report("lag_search at the S18 window [0, 0]: b0 = 0, nbk brute force, tau vs scipy (mismatches)", (0, len(valid), 0), (b0z, nbkz, bad),
           b0z == 0 and nbkz == len(valid) and bad == 0)
    # adjusted tau of an integer-valued series equals scipy tau-b (PIT of tied data keeps ties)
    cal, _ = make_calendar(11, 1990)
    Xi = np.round(rng.normal(size=(cal.nd, 1)) * 2)
    Yi = np.round(Xi + rng.normal(size=(cal.nd, 1)) * 2)
    aX = E.pit_adjust(Xi, cal.didx)
    aY = E.pit_adjust(Yi, cal.didx)
    tau_a, b0, nbk, _ = E.lag_search(aY, aX, -3, 10)
    bad = 0
    for li, lag in enumerate(range(-3, 11)):
        h3, q3, v = block_pairs_naive(aY[:, 0], aX[:, 0], b0, nbk, lag)
        if abs(stats.kendalltau(h3[v], q3[v]).statistic - tau_a[0, li]) > 1e-12:
            bad += 1
    report("adjusted tau of integer-valued series equals scipy tau-b (14 lags, mismatches)", 0, bad, bad == 0)


def test_raw_vs_adjusted_tau_without_cycle():
    """Design test 9 (second part): without a seasonal cycle raw and adjusted tau agree; not exactly, because the PIT re-ranks each
    value within its +-15 d day-of-year pool, so the adjusted ranks are pool-wise rather than global. The difference is not a
    Monte Carlo sampling error but this re-ranking effect: max |diff| over the 14 lags was 0.0007 to 0.0027 over 12 seeds (mean
    0.0018) on 43 water years; tolerance 0.03 (more than ten times the observed maximum), recorded in review/p2_code_design_v1.md 3.2."""
    cal, _ = make_calendar(43, 1981)
    rng = np.random.default_rng(8)
    H = rng.normal(size=(cal.nd, 1))
    Q = np.r_[np.zeros((4, 1)), H[:-4]] + rng.normal(size=(cal.nd, 1))
    tr, _, _, _ = E.lag_search(Q, H)
    ta, _, _, _ = E.lag_search(E.pit_adjust(Q, cal.didx), E.pit_adjust(H, cal.didx))
    d = float(np.max(np.abs(tr - ta)))
    report("raw vs adjusted tau without a cycle (max |diff| over lags)", "<0.03", round(d, 4), d < 0.03, 0.03)


def test_centroid_lag_and_lag_of_max():
    lags = np.arange(-3, 11)
    ta = np.zeros(14)
    ta[lags == 3] = 0.25
    ta[lags == 4] = 0.25
    ta[lags == -2] = -0.5          # negative tau ignored
    lc_i, lc_f, flag = E.centroid_lag(ta, -3, 10)
    truth = (3 * 0.25 + 4 * 0.25) / 0.5     # 3.5 exactly in binary -> 4 (half away from zero, OPEN_DEFAULTS)
    report("centroid_lag of taus 0.25@3, 0.25@4 (unrounded 3.5, rounded, flag)", (3.5, 4, False), (float(lc_f[0]), int(lc_i[0]), bool(flag[0])),
           lc_f[0] == truth and lc_i[0] == 4 and not flag[0])
    ta5 = np.zeros(14)
    ta5[lags == 2] = 0.1
    ta5[lags == 4] = 0.3           # 1.4 / 0.4 = 3.4999999999999996 in floating point: rounds to 3, the unrounded value is reported
    lc_i5, lc_f5, _ = E.centroid_lag(ta5, -3, 10)
    report("centroid_lag of taus 0.1@2, 0.3@4 (floating point 3.4999.. -> 3)", (3.5, 3), (round(float(lc_f5[0]), 6), int(lc_i5[0])),
           abs(lc_f5[0] - 3.5) < 1e-12 and lc_i5[0] == 3)
    ta2 = np.full(14, -0.1)
    lc_i, lc_f, flag = E.centroid_lag(ta2, -3, 10)
    report("centroid_lag with no positive tau: 0 with flag, NaN unrounded", (0, True, True), (int(lc_i[0]), bool(flag[0]), bool(np.isnan(lc_f[0]))),
           lc_i[0] == 0 and flag[0] and np.isnan(lc_f[0]))
    ta3 = np.full(14, np.nan)
    ta3[lags == -3] = 0.2
    ta3[lags == -1] = 0.2       # centroid -2.0
    lc_i, lc_f, flag = E.centroid_lag(ta3, -3, 10)
    report("centroid_lag: NaN as 0, negative centroid -2", (-2.0, -2), (float(lc_f[0]), int(lc_i[0])), lc_f[0] == -2.0 and lc_i[0] == -2)
    ta4 = np.zeros(14)
    ta4[lags == 1] = 0.3
    ta4[lags == 2] = 0.1        # 1.25 -> 1
    lc_i, lc_f, _ = E.centroid_lag(ta4, -3, 10)
    report("centroid_lag 1.25 rounds to 1", (1.25, 1), (round(float(lc_f[0]), 6), int(lc_i[0])), abs(lc_f[0] - 1.25) < 1e-12 and lc_i[0] == 1)
    # 2-D input, one row per mouth
    lc_i, lc_f, flag = E.centroid_lag(np.vstack([ta, ta2, ta3, ta4]), -3, 10)
    report("centroid_lag 2-D rows", [4, 0, -2, 1], lc_i.tolist(), lc_i.tolist() == [4, 0, -2, 1])
    ls = E.lag_of_max_tau(np.vstack([ta, ta2, np.full(14, np.nan), np.r_[0.5, 0.5, np.zeros(12)], ta5]), -3, 10)
    ok = ls[0] == 3 and ls[1] == -3 and np.isnan(ls[2]) and ls[3] == -3 and ls[4] == 4
    report("lag_of_max_tau: first of tie (3, 4), all-negative max, all-NaN, first on ties, max", [3, -3, "nan", -3, 4],
           [float(ls[0]), float(ls[1]), "nan" if np.isnan(ls[2]) else float(ls[2]), float(ls[3]), float(ls[4])], ok)


def test_lag_recovery():
    """Design test 6: Q = H shifted by +4 d plus noise, with a shared seasonal cycle so that the adjustment matters; 100 replicates of
    43 water years as 100 mouths: l* = 4 and |l_c - 4| <= 1 in at least 95 %; the 90 % water-year bootstrap band of l_c (B = 99) of
    one replicate covers 4."""
    cal, _ = make_calendar(43, 1981)
    rng = np.random.default_rng(44)
    f = doy_frac(cal)[:, None]
    cyc = np.sin(2 * np.pi * f)
    H = cyc + rng.normal(size=(cal.nd, 100))
    Q = np.r_[np.zeros((4, 100)), H[:-4]] + 0.8 * rng.normal(size=(cal.nd, 100))
    aH = E.pit_adjust(H, cal.didx)
    aQ = E.pit_adjust(Q, cal.didx)
    ta, b0, nbk, _ = E.lag_search(aQ, aH)
    lstar = E.lag_of_max_tau(ta)
    lc_i, lc_f, flag = E.centroid_lag(ta)
    s1 = float(np.mean(lstar == 4))
    s2 = float(np.mean(np.abs(lc_i - 4) <= 1))
    report("lag recovery: l* = 4 (share of 100)", ">=0.95", s1, s1 >= 0.95)
    report("lag recovery: |l_c - 4| <= 1 (share of 100)", ">=0.95", s2, s2 >= 0.95)
    _log("info: median unrounded l_c = %.3f; raw-tau centroid median = %.3f" % (np.median(lc_f), np.median(E.centroid_lag(E.lag_search(Q, H)[0])[1])))
    lcs = []
    for b in range(99):
        idx, ys = cal.boot_index(rng)
        cb = resampled_calendar(cal, idx, ys)
        tb, _, _, _ = E.lag_search(E.pit_adjust(Q[idx, :1], cb.didx), E.pit_adjust(H[idx, :1], cb.didx))
        lcs.append(E.centroid_lag(tb)[1][0])
    lo, hi = np.quantile(lcs, [0.05, 0.95])
    report("bootstrap 90 % band of l_c covers 4", True, (round(float(lo), 3), round(float(hi), 3)), lo <= 4 <= hi)


# ================================================================================================ tau on small samples (4.2 items 2, 3)
def test_kendall_tau_b_and_tau_peaks():
    rng = np.random.default_rng(12)
    x = np.round(rng.normal(size=60), 0)
    y = np.round(x + rng.normal(size=60), 0)
    x[3] = np.nan
    y[7] = np.nan
    v = np.isfinite(x) & np.isfinite(y)
    truth = stats.kendalltau(x[v], y[v]).statistic
    got = E.kendall_tau_b(x, y)
    report("kendall_tau_b drops NaN pairs and equals scipy tau-b", round(truth, 12), round(got, 12), abs(got - truth) < 1e-12)
    report("kendall_tau_b below 2 pairs is NaN", True, bool(np.isnan(E.kendall_tau_b([1.0, np.nan], [2.0, 3.0]))),
           bool(np.isnan(E.kendall_tau_b([1.0, np.nan], [2.0, 3.0]))))
    SH = np.column_stack([np.arange(60.0), x, y])
    t3 = E.tau_peaks(SH, SH[:, 1:])
    report("tau_peaks on (n,3) and (n,2) inputs", (round(truth, 12),) * 2, tuple(round(t, 12) for t in t3), all(abs(t - truth) < 1e-12 for t in t3))
    t0 = E.tau_peaks(np.empty((0, 3)), np.empty((0, 2)))
    report("tau_peaks on empty samples", ("nan", "nan"), t0, all(np.isnan(t) for t in t0))


def test_water_year_maxima_pairs():
    """Hand case on 3 water years: the pair of each year is (max H of the year on day t, max Q over t-3..t+10) and the Q side likewise;
    a year without valid H is dropped; tau equals scipy on the pairs."""
    cal, _ = make_calendar(3, 2001)
    rng = np.random.default_rng(13)
    H = rng.normal(size=cal.nd)
    Q = rng.normal(size=cal.nd)
    H[cal.start[1]:cal.start[1] + cal.length[1]] = np.nan     # year 2 has no valid H
    ph, pq = E.water_year_maxima_pairs(Q, H, cal, -3, 10)
    truth_h, truth_q = [], []
    for y in range(3):
        a, b = cal.start[y], cal.start[y] + cal.length[y]
        hs = H[a:b]
        if np.isfinite(hs).any():
            t = a + int(np.nanargmax(hs))
            truth_h.append((H[t], winmax_naive(Q, -3, 10)[t]))
        t = a + int(np.argmax(Q[a:b]))
        hw = winmax_naive(H, -10, 3)[t]
        if np.isfinite(hw):
            truth_q.append((Q[t], hw))
    ok = ph.shape == (2, 2) and np.allclose(ph, truth_h) and pq.shape[0] == len(truth_q) and np.allclose(pq, truth_q)
    report("water_year_maxima_pairs hand case (year without H dropped)", (2, len(truth_q)), (ph.shape[0], pq.shape[0]), ok)
    cal2, _ = make_calendar(30, 1990)
    H2 = rng.normal(size=(cal2.nd, 2))
    Q2 = np.r_[np.zeros((2, 2)), H2[:-2]] + rng.normal(size=(cal2.nd, 2))
    th, tq = E.tau_water_year_maxima(Q2, H2, cal2)
    bad = 0
    for m in range(2):
        ph, pq = E.water_year_maxima_pairs(Q2[:, m], H2[:, m], cal2)
        bad += ph.shape[0] != 30 or abs(stats.kendalltau(ph[:, 0], ph[:, 1]).statistic - th[m]) > 1e-12
        bad += abs(stats.kendalltau(pq[:, 0], pq[:, 1]).statistic - tq[m]) > 1e-12
    report("tau_water_year_maxima: one pair per year, tau equals scipy (mismatches)", 0, bad, bad == 0)


# ================================================================================================ chi and chi-bar (4.2 item 5)
def _daily_from_pairs(U, lag):
    """Daily series whose 3-day block maxima (blocks 3b, Q at 3b + lag) equal the copula sample U (n, 2)."""
    n = U.shape[0]
    nd = 3 * n + max(lag, 0) + 3
    H = np.full(nd, -1.0)
    Q = np.full(nd, -1.0)
    s = 3 * np.arange(n)
    H[s] = U[:, 0]
    Q[s + lag] = U[:, 1]
    return Q, H, n


def test_chi_chibar_truths():
    """Design test 7 with the Monte Carlo tolerances recorded in review/p2_code_design_v1.md 3.2 (rank-based estimator: U, V are
    ranks / (n + 1), so the margins are fixed and the variance of C_n(u, u) is hypergeometric, u^2 (1 - u)^2 / n under independence,
    not the binomial C (1 - C) / n). Gumbel theta = 2 has C(u, u) = u^(2^(1/theta)) so chi(u) = 2 - sqrt 2 = 0.5858 at every u:
    sample chi(0.98) within 0.03 at n = 100,000 (3 sd; simulated sd 0.010 over 100 replicates; the delta method on the variance of
    the empirical copula process with estimated margins, C (1 - C) + 2 C_1^2 u (1 - u) - 4 C_1 C (1 - u) + 2 C_1^2 (C - u^2) with
    C_1 = C / (sqrt 2 u), gives 0.0094, whereas the binomial C (1 - C) / n of known margins gives 0.027) and at n = 400,000 (sd
    0.005, 6 sd); chi(0.95) within 0.03 (sd 0.006 at 1e5, 5 sd). Independence at n = 1e5: chi-bar(u) sd = u (1 - u) /
    (2 |log(1 - u)| (1 - u)^2 sqrt n) = 0.0062, 0.0100, 0.0198 at u = 0.90, 0.95, 0.98 by the first-order delta method, and 0.0063,
    0.0103, 0.0204 over 200 simulated replicates (2 to 3 % above the delta method), so the 3-sd tolerances are 0.02, 0.03, 0.06 (the
    design's 0.02 is 3.2 sd at 0.90, 1.9 sd at 0.95 and 1.0 sd at 0.98); chi(0.98) has sd 0.003 (mean -0.0003 over 200 replicates),
    tolerance 0.02 (about 6 sd). Comonotone: chi-bar = 1 exactly."""
    rng = np.random.default_rng(2)
    truth = 2.0 - np.sqrt(2.0)
    for n in (100000, 400000):
        U = gumbel_copula_sample(n, 2.0, rng)
        tau_s = stats.kendalltau(U[:1000, 0], U[:1000, 1]).statistic
        Q, H, nb = _daily_from_pairs(U, 0)
        chi, chib = E.chi_chibar(Q, H, np.array([0]), 0, nb, (0.90, 0.95, 0.98))
        report("Gumbel theta 2, n=%d: chi(0.98) vs 2 - sqrt 2" % n, round(truth, 4), round(float(chi[0, 2]), 4), abs(chi[0, 2] - truth) < 0.03, 0.03)
        report("Gumbel theta 2, n=%d: chi(0.95)" % n, round(truth, 4), round(float(chi[0, 1]), 4), abs(chi[0, 1] - truth) < 0.03, 0.03)
        _log("info: Gumbel sample tau on 1,000 pairs = %.3f (truth 0.5); chi-bar(0.98) = %.3f" % (tau_s, chib[0, 2]))
    U = rng.uniform(size=(100000, 2))
    Q, H, nb = _daily_from_pairs(U, 0)
    chi, chib = E.chi_chibar(Q, H, np.array([0]), 0, nb, (0.90, 0.95, 0.98))
    report("independence: chi-bar(0.90) within 0.02 (3 sd of 0.0063)", 0.0, round(float(chib[0, 0]), 4), abs(chib[0, 0]) < 0.02, 0.02)
    report("independence: chi-bar(0.95) within 0.03 (3 sd of 0.0103)", 0.0, round(float(chib[0, 1]), 4), abs(chib[0, 1]) < 0.03, 0.03)
    report("independence: chi-bar(0.98) within 0.06 (3 sd of 0.0204)", 0.0, round(float(chib[0, 2]), 4), abs(chib[0, 2]) < 0.06, 0.06)
    report("independence: chi(0.98) within 0.02 (about 6 sd of 0.003)", 0.0, round(float(chi[0, 2]), 4), abs(chi[0, 2]) < 0.02, 0.02)
    Uc = np.column_stack([U[:, 0], U[:, 0]])
    Q, H, nb = _daily_from_pairs(Uc, 0)
    chi, chib = E.chi_chibar(Q, H, np.array([0]), 0, nb, (0.90, 0.95, 0.98))
    report("comonotone: chi-bar = 1 and chi = 1 at all levels", 1.0, (np.round(chib[0], 4).tolist(), np.round(chi[0], 4).tolist()),
           np.allclose(chib[0], 1.0, atol=1e-9) and np.allclose(chi[0], 1.0, atol=1e-9))


def test_chi_chibar_alignment_missing_and_formula():
    rng = np.random.default_rng(21)
    cal, _ = make_calendar(12, 1990)
    H = rng.normal(size=(cal.nd, 2))
    Q0 = H + 0.5 * rng.normal(size=(cal.nd, 2))
    Q4 = np.r_[np.zeros((4, 2)), Q0[:-4]]
    _, _, b0, nbk = E.block_series(Q0, H)
    c0, cb0 = E.chi_chibar(Q0, H, np.array([0, 0]), b0, nbk)
    c4, cb4 = E.chi_chibar(Q4, H, np.array([4, 4]), b0, nbk)
    report("chi aligned at the true lag 4 equals lag 0 of the unshifted series", "exact", float(np.max(np.abs(c4 - c0))),
           np.array_equal(c4, c0) and np.array_equal(cb4, cb0))
    Hm = H.copy()
    Hm[600:660, 0] = np.nan            # 20 blocks missing
    Hm[rng.choice(cal.nd, 50, replace=False), 1] = np.nan
    cm, cbm = E.chi_chibar(Q4, Hm, np.array([4, 4]), b0, nbk)
    bad = 0
    for m in range(2):
        h3, q3, v = block_pairs_naive(Q4[:, m], Hm[:, m], b0, nbk, 4)
        for k, u in enumerate((0.90, 0.95, 0.98)):
            t_chi, t_chib = chi_naive(h3[v], q3[v], u)
            bad += not (np.isclose(cm[m, k], t_chi, atol=1e-12) and np.isclose(cbm[m, k], t_chib, atol=1e-12))
    report("chi with missing blocks equals the formula on valid pairs with mid-ranks (mismatches)", 0, bad, bad == 0)
    report("missing blocks change chi(0.95) by under 0.05", "<0.05", round(float(np.max(np.abs(cm[:, 1] - c4[:, 1]))), 4),
           float(np.max(np.abs(cm[:, 1] - c4[:, 1]))) < 0.05)
    cn, _ = E.chi_chibar(Q4, np.full_like(H, np.nan), np.array([4, 4]), b0, nbk)
    report("all-NaN H gives NaN chi", True, bool(np.all(np.isnan(cn))), bool(np.all(np.isnan(cn))))


# ================================================================================================ time-varying threshold (4.1, S17)
def test_time_varying_threshold_exact_lp_and_recovery():
    """Exact: the dual LP line reaches the primal LP optimum of the check loss (relative 1e-9) on 10 series of 300 days. Design test
    10: Q = 50 + 1.5 (y - 21) + N(0, 10^2) over 43 water years; true 0.95 quantile slope 1.5 per year (se about 0.02): recovered
    within 10 %; positive residuals between n(1 - p) - 2 and n(1 - p) (Koenker), the per-year exceedance share within 4 binomial sd
    of 0.05 in every year."""
    rng = np.random.default_rng(17)
    worst = 0.0
    for it in range(10):
        n = 300
        x = np.repeat(np.arange(10.0), 30)
        y = 10.0 + 0.5 * x + rng.standard_t(3, n) * 3
        u, par = E.time_varying_threshold_q(y, x, 0.95, return_params=True)
        a, b = par[0]
        loss_dual = check_loss(y, x - x.mean(), a, b, 0.95)
        _, _, loss_primal = primal_quantile_regression(y, x - x.mean(), 0.95)
        worst = max(worst, abs(loss_dual - loss_primal) / loss_primal)
    report("quantile regression: dual LP check loss vs primal LP optimum (max rel diff, 10 series)", "<=1e-9", "%.2e" % worst, worst <= 1e-9)
    cal, _ = make_calendar(43, 1981)
    yrs = cal.yi.astype(np.float64)
    Q = 50.0 + 1.5 * (yrs - yrs.mean())[:, None] + 10.0 * rng.normal(size=(cal.nd, 3))
    u, par = E.time_varying_threshold_q(Q, cal.yi, 0.95, return_params=True)
    slopes = par[:, 1]
    report("time-varying u_Q: slope of the true 0.95 quantile (1.5 per year) within 10 %, 3 mouths", 1.5, np.round(slopes, 4).tolist(),
           bool(np.all(np.abs(slopes - 1.5) < 0.15)), "10 %")
    npos = (Q > u).sum(axis=0)
    # Koenker: N+ <= n(1 - p) <= N+ + N0 with N0 = 2 support points; the line passes through them to 1e-14, so under the strict
    # inequality a support point may count either way: N+ in [n(1 - p) - 2, n(1 - p) + 2]
    lo_b, hi_b = cal.nd * 0.05 - 2, cal.nd * 0.05 + 2
    report("positive residuals in [n(1-p) - 2, n(1-p) + 2] (2 support points)", (round(lo_b, 1), round(hi_b, 1)), npos.tolist(),
           bool(np.all((npos >= lo_b - 1e-9) & (npos <= hi_b + 1e-9))))
    r0 = np.sort(np.abs(Q[:, 0] - u[:, 0]))[:2]
    report("the two support points lie on the line (|residual| <= 1e-10)", "<=1e-10", ["%.1e" % v for v in r0], bool(np.all(r0 <= 1e-10)))
    shares = np.array([[(Q[cal.start[y]:cal.start[y] + cal.length[y], m] > u[cal.start[y]:cal.start[y] + cal.length[y], m]).mean()
                        for y in range(cal.ny)] for m in range(3)])
    sd = np.sqrt(0.05 * 0.95 / 365.0)
    worst_z = float(np.max(np.abs(shares - 0.05)) / sd)
    report("per-year exceedance share within 4 binomial sd of 0.05 (worst |z| over 129 years)", "<4", round(worst_z, 2), worst_z < 4)
    report("threshold constant within a water year", True, bool(all(np.ptp(u[cal.start[y]:cal.start[y] + cal.length[y], 0]) == 0 for y in range(cal.ny))),
           bool(all(np.ptp(u[cal.start[y]:cal.start[y] + cal.length[y], 0]) == 0 for y in range(cal.ny))))


# ================================================================================================ counts by year and month (4.7, Figure 4)
def test_joint_counts_by_year_and_month():
    cal, _ = make_calendar(3, 2001)
    pairs = np.array([[0, 2, 2], [10, 8, -2], [cal.start[2] + 5, cal.start[2] + 6, 1]])
    ay = E.annual_joint_counts(pairs, cal)
    report("annual_joint_counts by water year of t_H", [2, 0, 1], ay.tolist(), ay.tolist() == [2, 0, 1])
    mo = E.monthly_joint_counts(pairs, cal.month)
    truth = np.bincount(cal.month[pairs[:, 0]] - 1, minlength=12).tolist()     # days 0 and 10 are September, start[2]+5 is September
    report("monthly_joint_counts by month of t_H", truth, mo.tolist(), mo.tolist() == truth and mo[8] == 3)
    e = E.annual_joint_counts(np.empty((0, 3), np.int64), cal)
    report("annual_joint_counts with no pairs", [0, 0, 0], e.tolist(), e.tolist() == [0, 0, 0])


# ================================================================================================ calendar helpers, options, result container
def test_resampled_calendar_and_indices():
    cal, _ = make_calendar(10, 1990)
    rng = np.random.default_rng(6)
    idx, ys = cal.boot_index(rng)
    cb = resampled_calendar(cal, idx, ys)
    ok = (cb.nd == idx.size and cb.ny == 10 and np.array_equal(cb.length, cal.length[ys]) and np.array_equal(cb.didx, cal.didx[idx])
          and np.array_equal(cb.month, cal.month[idx]) and np.array_equal(cb.yi, np.repeat(np.arange(10), cal.length[ys]))
          and np.array_equal(cb.start, np.r_[0, np.cumsum(cal.length[ys])[:-1]]))
    report("resampled_calendar follows the drawn years", True, ok, ok)
    cb2 = resampled_calendar(cal, idx)
    report("resampled_calendar recovers the drawn years from the index", ys.tolist(), cb2.years_drawn.tolist(), np.array_equal(cb2.years_drawn, ys))
    n1 = cal.n1_index(rng)
    src = cal.yi[n1]
    ok = (np.all(src != cal.yi) and np.array_equal(np.unique(src), np.arange(10)) and n1.size == cal.nd
          and bool(np.all((cal.didx[n1] == cal.didx) | ((cal.didx == 59) & (cal.didx[n1] == 58)))))
    report("n1_index: derangement, every day to its day of year (or 28 February)", True, ok, ok)
    report("Calendar of 43 water years from 1981 has 15,706 days (W1)", 15706, make_calendar(43, 1981)[0].nd, make_calendar(43, 1981)[0].nd == 15706)


def test_chain_options():
    o = chain_options({"q_decluster": "E-folding", "q_threshold": "Time-Varying", "joint_count": "nsh", "adjustment": "Z-score", "p": 0.9})
    got = (o.q_decluster, o.q_threshold, o.joint_count, o.adjustment, o.p)
    truth = ("efolding", "time_varying", "NSH", "zscore", 0.9)
    report("chain_options normalises spellings from a dict", truth, got, got == truth)

    class Cfg:
        lag_lo, lag_hi, r_H = -1, 1, 5
    o = chain_options(Cfg())
    report("chain_options from an object keeps other defaults", (-1, 1, 5, "intervals"), (o.lag_lo, o.lag_hi, o.r_H, o.q_decluster),
           (o.lag_lo, o.lag_hi, o.r_H, o.q_decluster) == (-1, 1, 5, "intervals"))
    rejected = False
    try:
        chain_options({"q_decluster": "peaks"})
    except AssertionError:
        rejected = True
    report("chain_options rejects an unknown declustering", True, rejected, rejected)
    report("chain_options(None) is the primary", True, chain_options(None) == ChainOptions(), chain_options(None) == ChainOptions())
    # windows that do not contain lag 0 are refused before any kernel runs (the window maxima kernel is valid only for lo <= 0 <= hi)
    refused = []
    for lo, hi in ((1, 5), (-6, -2), (2, 2)):
        try:
            ChainOptions(lag_lo=lo, lag_hi=hi)
            refused.append(False)
        except AssertionError:
            refused.append(True)
    report("ChainOptions refuses windows without lag 0: (1,5), (-6,-2), (2,2)", [True] * 3, refused, refused == [True] * 3)
    accepted = all(isinstance(ChainOptions(lag_lo=lo, lag_hi=hi), ChainOptions) for lo, hi in ((-3, 10), (0, 0), (-1, 1), (-3, 3)))
    report("ChainOptions accepts the spec windows S00, S18, S19, S20", True, accepted, accepted)


def test_replicate_result_pack_unpack():
    cols = E.ReplicateResult.columns(-3, 10, 43)
    w = E.ReplicateResult.width(-3, 10, 43)
    truth_w = len(E.SCALARS) + 3 * 14 + 4 * 3 + 12 + 43
    report("ReplicateResult width = scalars + 3 x 14 lags + 4 x 3 levels + 12 + 43", truth_w, (w, len(cols)), w == len(cols) == truth_w)
    report("ReplicateResult column names unique", True, len(set(cols)) == len(cols), len(set(cols)) == len(cols))
    rng = np.random.default_rng(1)
    r = E.ReplicateResult(5, -3, 10, 43)
    r.scalars[:] = rng.normal(size=r.scalars.shape)
    r.tau_adj[:] = rng.normal(size=r.tau_adj.shape)
    r.nj_year[:] = rng.integers(0, 5, r.nj_year.shape)
    arr = r.pack()
    r2 = E.ReplicateResult.unpack(arr, -3, 10, 43)
    ok = arr.shape == (5, w) and nan_equal(r2.scalars, r.scalars) and nan_equal(r2.tau_adj, r.tau_adj) and nan_equal(r2.nj_year, r.nj_year) \
        and nan_equal(r2.chi_raw, r.chi_raw) and r2["NJ"].shape == (5,)
    report("ReplicateResult pack/unpack round trip", True, ok, ok)
    st = np.stack([E.ReplicateResult(5, -3, 10, 43).pack() for _ in range(3)])
    report("replicates stack to (B, mouths, width)", (3, 5, w), st.shape, st.shape == (3, 5, w))


# ================================================================================================ the chain (4.3)
def _world(ny=12, nm=4, seed=99, tau_lag=2, link=0.8):
    """Synthetic mouths: H with a winter cycle and AR(1); Q lognormal with a spring cycle, AR(1), linked to H at lag tau_lag in the
    first half of the mouths; the last mouth of H all NaN."""
    cal, _ = make_calendar(ny, 1990)
    rng = np.random.default_rng(seed)
    f = doy_frac(cal)[:, None]
    H = np.cos(2 * np.pi * (f - 15 / 366.0)) + rng.normal(size=(cal.nd, nm))
    for t in range(1, cal.nd):
        H[t] += 0.5 * (H[t - 1] - np.cos(2 * np.pi * (f[t - 1] - 15 / 366.0)))
    eps = rng.normal(size=(cal.nd, nm))
    for t in range(1, cal.nd):
        eps[t] += 0.7 * eps[t - 1]
    Hs = np.r_[np.zeros((tau_lag, nm)), H[:-tau_lag]] if tau_lag > 0 else H
    lk = np.zeros(nm)
    lk[:nm // 2] = link
    Q = np.exp(0.8 * np.cos(2 * np.pi * (f - 100 / 366.0)) + 0.5 * eps + lk[None, :] * Hs)
    H[:, -1] = np.nan
    H[cal.start[3] + 40, :] = np.nan        # a screened date
    return cal, Q, H


def test_mouth_chain_consistency():
    """Recomputation truth: the chain's N_J, n_H, n_Q, theta, N_SH, CEP and tau_adj_lc equal the same quantities rebuilt here from the
    module's building blocks; nj depth equals full depth on the shared statistics and leaves the rest NaN; an all-NaN H mouth gives 0
    clusters without error; annual and monthly counts sum to N_J; N_SH >= N_J; CEP_QH = N_SH / n_H; deterministic."""
    cal, Q, H = _world()
    full = E.mouth_chain(Q, H, cal, None, "full")
    nj = E.mouth_chain(Q, H, cal, None, "nj")
    again = E.mouth_chain(Q, H, cal, None, "full")
    report("mouth_chain deterministic", True, nan_equal(full.pack(), again.pack()), nan_equal(full.pack(), again.pack()))
    shared = ("NJ", "T", "n_H", "n_Q", "theta_Q", "gap_Q", "u_Q", "u_H")
    ok = all(nan_equal(full[k], nj[k]) for k in shared)
    report("nj depth equals full depth on the shared scalars", True, ok, ok)
    rest = [k for k in E.SCALARS if k not in shared + ("r_Q", "NSH")]
    ok = all(np.all(np.isnan(nj[k])) for k in rest) and np.all(np.isnan(nj.tau_adj)) and np.all(np.isnan(nj.nj_year)) and np.all(np.isnan(nj["NSH"]))
    report("nj depth leaves the secondary statistics NaN", True, ok, ok)
    bad = 0
    for m in range(Q.shape[1]):
        uQ = np.nanquantile(Q[:, m], 0.95)
        uH = np.nanquantile(H[:, m], 0.95) if np.isfinite(H[:, m]).any() else np.nan
        hp = runs_naive(H[:, m], uH, 3) if np.isfinite(uH) else []
        qp, th, gap = intervals_naive(Q[:, m], uQ)
        pairs = match_naive(hp, [H[t, m] for t in hp], qp, [Q[t, m] for t in qp], -3, 10)
        qwin = winmax_naive(Q[:, m], -3, 10)
        nsh = int(np.sum(qwin[hp] > uQ)) if hp else 0
        bad += full["NJ"][m] != len(pairs) or full["n_H"][m] != len(hp) or full["n_Q"][m] != len(qp) or full["NSH"][m] != nsh
        bad += not (np.isclose(full["theta_Q"][m], th) and full["gap_Q"][m] == gap and np.isclose(full["u_Q"][m], uQ))
        bad += not (np.isclose(full["u_H"][m], uH) or (np.isnan(uH) and np.isnan(full["u_H"][m])))
        bad += sorted(map(tuple, full.pairs[m].tolist())) != sorted(pairs)
        bad += full.nj_year[m].sum() != len(pairs) or full.nj_month[m].sum() != len(pairs)
        cep = cep_naive(Q[:, m], H[:, m], uQ, uH, hp, qp, cal.month, -3, 10)
        for k in ("CEP_QH", "Pbase_all_Q", "Pbase_mon_Q", "LMF_QH", "CEP_HQ", "Pbase_all_H", "Pbase_mon_H", "LMF_HQ"):
            bad += not (np.isclose(full[k][m], cep[k], atol=1e-12) or (np.isnan(cep[k]) and np.isnan(full[k][m])))
        if hp:
            bad += not np.isclose(full["CEP_QH"][m], nsh / len(hp))
        bad += full["n_SH"][m] != len(hp) or full["n_SQ"][m] != len(qp)
    report("chain N_J, n_H, n_Q, theta, gap, N_SH, pairs, CEP family vs rebuilt truths (mismatches)", 0, bad, bad == 0)
    m_nan = Q.shape[1] - 1
    ok = full["n_H"][m_nan] == 0 and full["NJ"][m_nan] == 0 and np.isnan(full["u_H"][m_nan]) and np.isnan(full["tau_SH"][m_nan]) \
        and np.all(np.isnan(full.tau_raw[m_nan])) and full["lc_flag"][m_nan] == 1 and full["lc"][m_nan] == 0
    report("all-NaN H mouth: 0 clusters, NaN statistics, flagged l_c = 0", True, ok, ok)
    report("N_SH >= N_J at every mouth", True, bool(np.all(full["NSH"] >= full["NJ"])), bool(np.all(full["NSH"] >= full["NJ"])))
    # lag search block: tau_adj_lc, n_block_pairs_lc and l* are read at the centroid column; chi arrays are at l_c
    lo = -3
    j = np.arange(Q.shape[1])
    li = full["lc"].astype(int) - lo
    ok = nan_equal(full["tau_adj_lc"], full.tau_adj[j, li]) and nan_equal(full["n_block_pairs_lc"], full.npairs[j, li]) \
        and nan_equal(full["tau_raw_lc"], full.tau_raw[j, li])
    report("tau_adj_lc, tau_raw_lc, n_block_pairs_lc read at l_c", True, ok, ok)
    aQ = E.pit_adjust(E.q_transform(Q), cal.didx)
    aH = E.pit_adjust(H, cal.didx)
    ta, b0, nbk, npa = E.lag_search(aQ, aH)
    lc_i, lc_f, flag = E.centroid_lag(ta)
    chi_a, chib_a = E.chi_chibar(aQ, aH, lc_i, b0, nbk)
    ok = nan_equal(full.tau_adj, ta) and nan_equal(full.npairs, npa) and nan_equal(full["lc"], lc_i) and nan_equal(full.chi_adj, chi_a) \
        and nan_equal(full.chibar_adj, chib_a) and nan_equal(full["lstar"], E.lag_of_max_tau(ta))
    report("chain lag search, centroid, l*, adjusted chi equal the direct calls", True, ok, ok)
    th, tq = E.tau_water_year_maxima(Q, H, cal)
    ok = nan_equal(full["tau_wy_H"], th) and nan_equal(full["tau_wy_Q"], tq)
    report("chain tau on water-year maxima equals the direct call", True, ok, ok)
    ok = all(np.isclose(full["tau_SH"][m], E.tau_peaks(full.SH[m], full.SQ[m])[0]) or np.isnan(full["tau_SH"][m]) for m in range(Q.shape[1]))
    report("chain tau_SH equals tau_peaks on the stored samples", True, ok, ok)
    # detection: linked mouths have N_J above every N1 replicate; unlinked ones do not stand out
    rng = np.random.default_rng(5)
    nulls = np.array([E.mouth_chain(Q, H[cal.n1_index(rng)], cal, None, "nj")["NJ"] for _ in range(20)])
    nm = Q.shape[1]
    linked = [full["NJ"][m] > nulls[:, m].max() for m in range(nm // 2)]
    report("linked mouths: N_J above 20 N1 replicates", [True] * (nm // 2), linked, all(linked))
    _log("info: N_J obs %s; N1 mean %s" % (full["NJ"].tolist(), np.round(nulls.mean(axis=0), 2).tolist()))


def test_mouth_chain_null_and_bootstrap_replicates():
    cal, Q, H = _world()
    rng = np.random.default_rng(3)
    obs = E.mouth_chain(Q, H, cal, None, "full")
    n1 = E.mouth_chain(Q, H[cal.n1_index(rng)], cal, None, "full")
    ok = all(nan_equal(obs[k], n1[k]) for k in ("n_Q", "theta_Q", "gap_Q", "u_Q", "n_SQ", "n_wy_Q"))
    report("N1 replicate leaves the Q side unchanged", True, ok, ok)
    s_idx, s = cal.n3_index(rng)
    n3 = E.mouth_chain(Q, H[s_idx], cal, None, "full")
    ok = all(nan_equal(obs[k], n3[k]) for k in ("n_Q", "theta_Q", "u_Q")) and 15 <= abs(s) <= 45
    report("N3 replicate: Q side unchanged, shift in [15, 45]", True, (ok, s), ok)
    idx, ys = cal.boot_index(rng)
    cb = resampled_calendar(cal, idx, ys)
    bt = E.mouth_chain(Q[idx], H[idx], cb, None, "full")
    ok = bt.nj_year.shape == (Q.shape[1], cal.ny) and np.all(bt.nj_year.sum(axis=1) == bt["NJ"]) and np.all(np.isfinite(bt["NJ"]))
    report("bootstrap replicate runs with the resampled calendar; annual counts sum to N_J", True, ok, ok)
    # S17 in a bootstrap replicate: the quantile regression runs on the resampled days with the drawn SOURCE water years as the
    # covariate (pairs-bootstrap reading, OPEN_DEFAULTS "time_varying_threshold"); truth: the chain's reported u_Q equals the mean
    # over days of the line fitted here on cb.years_drawn[cb.yi], and differs from the line on the drawn-year position cb.yi
    btv = E.mouth_chain(Q[idx], H[idx], cb, {"q_threshold": "time_varying"}, "nj")
    _, par_obs = E.time_varying_threshold_q(Q, cal.yi, 0.95, return_params=True)
    u_pos, par_pos = E.time_varying_threshold_q(Q[idx], cb.yi, 0.95, return_params=True)
    u_src, par_src = E.time_varying_threshold_q(Q[idx], cb.years_drawn[cb.yi], 0.95, return_params=True)
    report("S17 bootstrap replicate runs (nj depth)", True, bool(np.all(np.isfinite(btv["NJ"]))), bool(np.all(np.isfinite(btv["NJ"]))))
    ok_src = bool(np.allclose(btv["u_Q"], u_src.mean(axis=0), rtol=0, atol=1e-9))
    differs = bool(np.max(np.abs(u_src.mean(axis=0) - u_pos.mean(axis=0))) > 1e-6)
    report("S17 bootstrap covariate = drawn source years (u_Q equals the source-year line, not the position line)", (True, True),
           (ok_src, differs), ok_src and differs)
    _log("info: S17 slopes per year, mouth 0: observed %.4f, replicate on drawn-year position %.4f, on source year %.4f"
         % (par_obs[0, 1], par_pos[0, 1], par_src[0, 1]))
    # a calendar without years_drawn (the observed calendar, N1 and N3 replicates) keeps cal.yi as the covariate
    obs_tv = E.mouth_chain(Q, H, cal, {"q_threshold": "time_varying"}, "nj")
    u_obs, _ = E.time_varying_threshold_q(Q, cal.yi, 0.95, return_params=True)
    ok_obs = bool(np.allclose(obs_tv["u_Q"], u_obs.mean(axis=0), rtol=0, atol=1e-9))
    report("S17 on the observed calendar: covariate cal.yi", True, ok_obs, ok_obs)


def test_mouth_chain_option_variants():
    cal, Q, H = _world(nm=3)
    # N_SH as the configured count at nj depth
    r = E.mouth_chain(Q, H, cal, {"joint_count": "NSH"}, "nj")
    ok = nan_equal(r["T"], r["NSH"]) and np.all(np.isfinite(r["NSH"]))
    report("joint_count NSH: T = N_SH at nj depth", True, ok, ok)
    r0 = E.mouth_chain(Q, H, cal, None, "nj")
    report("joint_count NJ: T = N_J", True, nan_equal(r0["T"], r0["NJ"]), nan_equal(r0["T"], r0["NJ"]))
    # runs declustering of Q with r_Q_runs, e-folding, z-score, other windows and p
    for cfg in ({"q_decluster": "runs", "r_Q_runs": 5}, {"q_decluster": "efolding"}, {"adjustment": "zscore"}, {"lag_lo": 0, "lag_hi": 0},
                {"lag_lo": -3, "lag_hi": 3}, {"p": 0.90}, {"r_H": 5}):
        r = E.mouth_chain(Q, H, cal, cfg, "full")
        o = chain_options(cfg)
        ok = r.pack().shape == (3, E.ReplicateResult.width(o.lag_lo, o.lag_hi, cal.ny)) and np.all(np.isfinite(r["NJ"]))
        if "q_decluster" in cfg:
            ok = ok and np.all(np.isnan(r["theta_Q"])) and np.all(np.isfinite(r["r_Q"]))
            if cfg["q_decluster"] == "runs":
                ok = ok and np.all(r["r_Q"] == 5)
            else:
                ok = ok and np.all((r["r_Q"] >= 3) & (r["r_Q"] <= 10))
        if "lag_hi" in cfg:
            ok = ok and np.all((r["lc"] >= cfg["lag_lo"]) & (r["lc"] <= cfg["lag_hi"]))
        report("mouth_chain variant %s runs and is consistent" % cfg, True, ok, ok)
    # runs declustering of Q equals the naive runs rule
    r = E.mouth_chain(Q, H, cal, {"q_decluster": "runs", "r_Q_runs": 5}, "full")
    truth = [len(runs_naive(Q[:, m], np.quantile(Q[:, m], 0.95), 5)) for m in range(3)]
    report("Q runs declustering in the chain equals the naive rule (n_Q)", truth, r["n_Q"].astype(int).tolist(), r["n_Q"].astype(int).tolist() == truth)
    # time-varying threshold: precomputed uQ_t equals recomputed; the excess series has about 5 % exceedances per year; u_Q reported
    # as the mean of u_Q(t); Q peaks keep physical values in S_Q
    t1 = time.time()
    rtv = E.mouth_chain(Q, H, cal, {"q_threshold": "time_varying"}, "full")
    dt = time.time() - t1
    uQt = E.time_varying_threshold_q(Q, cal.yi, 0.95)
    rtv2 = E.mouth_chain(Q, H, cal, {"q_threshold": "time_varying"}, "full", uQ_t=uQt)
    report("time-varying chain with and without precomputed uQ_t identical", True, nan_equal(rtv.pack(), rtv2.pack()), nan_equal(rtv.pack(), rtv2.pack()))
    report("time-varying u_Q reported as the mean of u_Q(t)", True, np.allclose(rtv["u_Q"], uQt.mean(axis=0)), np.allclose(rtv["u_Q"], uQt.mean(axis=0)))
    share = np.mean([(Q[cal.start[y]:cal.start[y] + cal.length[y], 0] > uQt[cal.start[y]:cal.start[y] + cal.length[y], 0]).mean() for y in range(cal.ny)])
    report("time-varying: mean per-year exceedance share", "0.05+-0.005", round(float(share), 4), abs(share - 0.05) < 0.005)
    ok = all(np.allclose(rtv.SQ[m][:, 1], Q[rtv.SQ[m][:, 0].astype(int), m]) for m in range(3))
    report("time-varying: S_Q keeps physical Q peaks", True, ok, ok)
    _log("info: time-varying chain on %d days x 3 mouths took %.2f s" % (cal.nd, dt))


def test_mouth_chain_timing_at_real_size():
    """K1 unit costs (compute trial v2): a full replicate at 15,706 days x 59 mouths in a few seconds, an nj replicate well under 1 s."""
    cal, _ = make_calendar(43, 1981)
    rng = np.random.default_rng(1)
    f = doy_frac(cal)[:, None]
    H = np.cos(2 * np.pi * f) + rng.normal(size=(cal.nd, 59))
    Q = np.exp(0.5 * np.cos(2 * np.pi * (f - 0.3)) + 0.5 * rng.normal(size=(cal.nd, 59)))
    t0 = time.time()
    E.mouth_chain(Q, H, cal, None, "nj")
    t_nj = time.time() - t0
    t0 = time.time()
    E.mouth_chain(Q, H, cal, None, "full")
    t_full = time.time() - t0
    report("timing 15,706 x 59: nj < 2 s, full < 15 s (measured)", "(<2, <15)", (round(t_nj, 2), round(t_full, 2)), t_nj < 2 and t_full < 15)


# ================================================================================================ standalone runner (when pytest is absent)
if __name__ == "__main__":
    names = [k for k in list(globals()) if k.startswith("test_")]
    failed = []
    for k in names:
        try:
            globals()[k]()
            print("PASS", k)
        except Exception as ex:      # noqa: BLE001
            failed.append(k)
            print("FAIL", k, repr(ex))
    _log("standalone run: %d tests, %d failed %s" % (len(names), len(failed), failed))
    sys.exit(1 if failed else 0)
