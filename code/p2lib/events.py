"""events.py  Events, thresholds, declustering, joint events, seasonal adjustment and dependence measures (p2lib, this study).

Purpose
  Library module of the P2 code design v1 (review/p2_code_design_v1.md, section 3): the per-mouth event chain that every null and
  bootstrap replicate repeats, and the dependence measures of spec 4.2. this study: compound flood drivers at the river mouths of Türkiye
  (earlier layout). Nothing here opens a file; the module computes on the arrays it is given.

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  4.1  dependence thresholds u_X(p) (dependence_thresholds, col_quantile); runs declustering of H with r_H (runs_peaks); intervals
       declustering of Q, Ferro and Segers (2003) (intervals_peaks); the e-folding run length, sensitivity S23 (efolding_run_length);
       the dispatcher (decluster); the extremal index with a water-year bootstrap band (extremal_index); window maxima Q_win and H_win
       (window_max); one-to-one joint events N_J (match_pairs, match_count); N_SH (count_nsh); conditional samples S_H and S_Q
       (conditional_samples); the day-of-year PIT adjustment (pit_adjust) and its z-score sensitivity S25 (zscore_adjust) on
       x = log(Q + 0.01 Q_mean) (q_transform); the time-varying discharge threshold, sensitivity S17 (time_varying_threshold_q).
  4.2  item 1 Kendall tau-b on 3-day block maxima at every lag (block_series, lag_search), centroid lag l_c (centroid_lag) and l*
       (lag_of_max_tau); item 2 tau on water-year maxima (tau_water_year_maxima); item 3 tau on peaks (tau_peaks, kendall_tau_b);
       item 4 CEP with the all-days and month-matched baselines and LMF (cep_lmf); item 5 chi and chi-bar (chi_chibar).
  4.3  the per-replicate chain at depth nj or full (mouth_chain, ReplicateResult) with annual and monthly N_J (annual_joint_counts,
       monthly_joint_counts) for 4.7 and Figure 4.
  3.6  lag window [-3, +10] d; D17 events, declustering and thresholds; design 2.3 (missing values) and 2.4 (thresholds).

Inputs
  Arrays days x mouths (any float dtype; converted to float64 here), already restricted to the window's contiguous days (design 2.2),
  and a calendar object with the attributes of common_events.CALENDAR_ATTRS (nd, ny, yi, start, length, didx, month), for example
  common_events.Calendar or the runner's Calendar. NaN is a non-exceedance everywhere (2.3); the loader guarantees Q has no NaN.

Outputs
  Return values only. Log: logs/p2lib_events.log through p2_config.logger (one line per import, one per logged decision).

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  from p2lib import events as E
  uQ, uH = E.dependence_thresholds(Q, H, 0.95)
  res = E.mouth_chain(Q, H, cal, cfg, depth="full")            # ReplicateResult; res.pack() -> float64 (mouths x width)
  cols = E.ReplicateResult.columns(lo, hi, ny)                    # column names of the packed array

Schedule D9: the drivers (79 to 82) hold the gate that keeps the real series out of every function here unless the run is started
with --paper1-submitted; this module never reads a file. D9 itself is met from 11 September 2026, the date the author reported the
companion reconstruction submission (spec r7; record p2_config.D9), so the gate is a flag check and no longer a block on the schedule.

Copied kernels (sources never edited): code/75_p2_compute_trial.py v2 gives col_quantile, runs_peaks, intervals_peaks, match_count,
_winmax, _pit_from_order and pit (pit_adjust), block_series, _tau_from_orders and lag_search, centroid_lag, chi_at_lag (chi_chibar),
the CEP counts of event_chain_full (_cep_kernel), and the pure-Python references ref_runs, ref_intervals, ref_match (kept for the
tests). Every copy names its source and its extension in the docstring: NaN-aware quantile of an all-missing column, missing-block
exclusion with pair counts in the lag search and in chi, pairs instead of a count in the matching, the unrounded centroid with a
flag, and dense-rank tie handling as scipy.stats.kendalltau. No manuscript prose, no interpretation (earlier layout AI policy, D14).

Open definitions fixed in this module (design section 9; recorded in OPEN_DEFAULTS for the metas)
  see OPEN_DEFAULTS below.

Created 11 September 2026 (P2 code build, module events).
Revised 11 September 2026 (review fixes; the copy before the edit is code/_prev/p2lib_events_pre_reviewfix_2026-09-11.py):
  1. window_max and mouth_chain refuse a window that does not contain lag 0 (ValueError; the copied _winmax kernel writes
     pad[t - lo] into a buffer of n + w entries and is valid only for lo <= 0 <= hi); common_events.ChainOptions asserts the same.
  2. Under the time-varying threshold (S17) a bootstrap replicate regresses Q on the drawn source water years (cal.years_drawn[cal.yi])
     instead of the drawn-year position (OPEN_DEFAULTS "time_varying_threshold"; the design owner is to confirm the covariate).
  3. block_series starts the block search at b0 = 0, so block 0 is kept when lo >= 0 (S18); the primary window keeps b0 = 1.
Revised 11 September 2026 (kernel guard; the copy before the edit is code/_prev/p2lib_events_pre_kernelguard_2026-09-11.py):
  4. the window maxima kernel _winmax itself raises ValueError for a window without lag 0 and for work buffers shorter than
     n + hi - lo + 1 (out shorter than n), so a direct call of the private kernel cannot write outside its buffers either; values on
     valid windows unchanged (identical on the windows [-3, +10], [-10, +3], [0, 0], [-1, +1]).
"""
import os
import sys
from dataclasses import dataclass

_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy import optimize, stats  # noqa: E402
import numba  # noqa: E402
from numba import njit  # noqa: E402

from p2lib.common_events import (LAG_LO, LAG_HI, P_DEP, R_H, HALF_PIT, US_CHI, Q_EPS, EFOLD_LO, EFOLD_HI, ChainOptions,  # noqa: E402,F401
                                 chain_options, Calendar, SimpleCalendar, resampled_calendar)

__version__ = "events v1.2 (11 September 2026, review fixes and kernel guard)"
SPEC = "design_spec_paper2_2026-09-11_r6.md sections 3.6, 4.1, 4.2, 4.3 (chain), D17"

OPEN_DEFAULTS = {
    "runs_gap": "exceedances separated by fewer than r non-exceedance days share a cluster; NaN is a non-exceedance; the peak is the "
                "first day of the cluster maximum (4.1; script 75 kernel)",
    "intervals_ties": "C = floor(theta N) + 1 clusters, clusters separated by inter-exceedance gaps strictly greater than the C-th largest "
                      "gap (tied gaps may give fewer clusters; the count is returned), theta capped at 1, the (T - 1)(T - 2) form when "
                      "the largest gap exceeds 2 (Ferro and Segers 2003; script 75 kernel)",
    "missing_blocks": "a 3-day block with no valid day is missing and excluded pairwise from tau and chi; the pair count is returned per "
                      "lag (design 2.3)",
    "centroid_lag": "rounded half away from zero to the nearest integer for alignment; the unrounded value returned beside; l_c = 0 with "
                    "flag_none_positive where no adjusted tau is positive; NaN tau counts as 0 (4.2 item 1)",
    "lag_of_max_tau": "first lag of the maximum adjusted tau on ties; NaN where no lag has a finite tau",
    "pit_pool": "+-half days of the same leap-calendar day-of-year index (29 February = 59) across all years of the window; mid-ranks "
                "over the valid values; denominator n + 1; NaN in, NaN out (4.1; script 75 kernel)",
    "zscore_pool": "the same +-half day-of-year pool; sample standard deviation with ddof = 1; NaN where the pool has fewer than 2 "
                   "valid values or zero variance (S25)",
    "q_transform": "x = log(Q + 0.01 Q_mean), Q_mean the mean over the valid days of the window per mouth (4.1)",
    "time_varying_threshold": "u_Q(p, y) = a + b (y - mean y) by linear quantile regression of Q on the water-year index of each day "
                              "(Koenker check loss), solved exactly as the dual linear programme (max y.d, sum d = 0, sum x d = 0, "
                              "p - 1 <= d <= p) with scipy HiGHS, the line read from the equality multipliers; evaluated on each "
                              "day's water year (S17; Northrop and Jonathan 2011; Kyselý et al. 2010). In the chain the exceedance "
                              "series is Q - u_Q(t) against 0; peak values and conditional samples keep physical Q. Covariate in a "
                              "bootstrap replicate (a calendar with years_drawn, common_events.resampled_calendar): the drawn SOURCE "
                              "water year of every day, years_drawn[yi] (pairs-bootstrap reading: the year covariate stays with its "
                              "drawn year, so the replicate keeps the observed trend along the year axis; the drawn-year position "
                              "would remove any trend and give a near-constant threshold); on the observed calendar and in the N1 and "
                              "N3 nulls the covariate is cal.yi. PROVISIONAL: the design owner is to confirm which covariate the S17 "
                              "bootstrap band carries (review of module events, 11 September 2026)",
    "window_zero": "window_max, conditional_samples, cep_lmf, water_year_maxima_pairs and mouth_chain accept only windows with "
                   "lo <= 0 <= hi (every spec window: [-3, +10], [-10, +3], S18 [0, 0], S19 [-1, +1], S20 [-3, +3]); a window on one "
                   "side of 0 raises ValueError, because the copied _winmax kernel is valid only there; ChainOptions asserts the same; "
                   "the kernel _winmax itself refuses such a window and work buffers shorter than n + hi - lo + 1 (ValueError)",
    "block_layout": "H blocks start at day 3b for b = b0 .. b0 + nbk - 1, b0 the smallest block index whose lagged Q blocks 3b + l, "
                    "l in [lo, hi], lie inside the record (b0 = 0 when lo >= 0, b0 = 1 for the primary window) and nbk maximal so that "
                    "the last lagged Q block ends inside the record (4.2 item 1; script 75 block_series with the b0 = 0 start)",
    "efolding": "r_Q = first lag k in 1..hi at which the sample autocorrelation (global mean and variance, pairwise-complete) of the "
                "seasonally adjusted log discharge falls below 1/e, bounded to [3, 10] d; hi where no lag falls below (S23)",
    "extremal_index_band": "intervals estimator on the observed series; 90 % percentile band from B water-year bootstrap replicates "
                           "(cal.boot_index), the threshold held at u unless p is given, in which case the p-quantile is recomputed "
                           "in every replicate (4.1)",
    "window_max": "maximum over the valid days t + lo .. t + hi inside the record, NaN as -inf; -inf where no day is valid (4.1)",
    "conditional_samples": "columns (peak day, own peak value, window maximum of the other variable); a window with no valid day gives "
                           "NaN in column 2 and the row is kept for the caller to drop (4.1)",
    "cep_baselines": "P_base,all over all days of the window (NaN days of H_win count as non-exceedances); P_base,mon with w_m the "
                     "share of clusters in month m and P(. | m) over the days of month m; LMF = CEP / P_base,mon, NaN where the "
                     "denominator is 0 or there is no cluster (4.2 item 4; script 75 event_chain_full)",
    "chi_ranks": "U, V = mid-ranks / (n + 1) over the valid aligned block pairs; C_n(u, u) = mean(U <= u and V <= u); chi = 2 - "
                 "log C_n / log u; chi-bar = 2 log(1 - u) / log(1 - 2u + C_n) - 1; -inf or NaN where C_n makes the log undefined "
                 "(4.2 item 5; script 75 chi_at_lag)",
    "wy_maxima_pairs": "the water-year maximum of H on day t (first day on ties, valid days only) paired with max Q over t - 3 .. "
                       "t + 10; the water-year maximum of Q paired with max H over t - 10 .. t + 3; years without a valid maximum or "
                       "with an empty window are dropped; both conditioning directions returned, H first (4.2 item 2)",
    "kendall_tau_b": "scipy.stats.kendalltau (tau-b) on the pairs with both values finite; NaN below 2 pairs",
    "chain_depths": "nj: thresholds, declustering, matching (N_J, n_H, n_Q, theta; N_SH when it is the configured count); full: "
                    "also N_SH, CEP and baselines, PIT (or z-score) of H and Q, raw and adjusted lag search, l_c, l*, chi and chi-bar "
                    "raw and adjusted, tau on peaks and water-year maxima, monthly and annual N_J (4.3, K1 lever p2_secondary_b199)",
    "chain_uQ_report": "u_Q reported per mouth; under the time-varying threshold the mean of u_Q(t) over the replicate's days",
}

_log = C.logger(C.LOGS + "/p2lib_events.log")
_log("p2lib.events loaded: %s; numpy %s, scipy %s, numba %s; %s" % (__version__, np.__version__, scipy.__version__, numba.__version__, SPEC))


def _f64(X):
    """float64, 2-D (days x mouths), C-contiguous; a 1-D input becomes one column."""
    X = np.ascontiguousarray(X, np.float64)
    return X[:, None] if X.ndim == 1 else X


def _i64(x):
    return np.ascontiguousarray(x, np.int64)


# ------------------------------------------------------------------------------------------------ thresholds (4.1)
def col_quantile(X, p):
    """Per-column empirical p-quantile, numpy linear interpolation over the valid days, NaN ignored (spec 4.1). X days x mouths.
    Copied from code/75_p2_compute_trial.py v2 (col_quantile); extension: a column without a valid day gives NaN."""
    X = _f64(X)
    Xs = np.sort(X, axis=0)
    nv = (~np.isnan(X)).sum(axis=0)
    pos = p * np.maximum(nv - 1, 0)
    lo = np.floor(pos).astype(np.int64)
    hi = np.minimum(lo + 1, np.maximum(nv - 1, 0))
    fr = pos - lo
    j = np.arange(X.shape[1])
    out = Xs[lo, j] * (1 - fr) + Xs[hi, j] * fr
    out[nv == 0] = np.nan
    return out


def dependence_thresholds(Q, H, p=P_DEP):
    """u_X(p) = empirical p-quantile over all valid days of the window, the same p at every mouth, no per-mouth switching (spec 4.1,
    D17; p in {0.90, 0.95 primary, 0.99}); recomputed inside every replicate by mouth_chain. Returns (u_Q[m], u_H[m])."""
    assert 0.0 < p < 1.0, "p must lie in (0, 1)"
    return col_quantile(Q, p), col_quantile(H, p)


def _qreg_line(y, x, p):
    """Linear quantile regression y ~ a + b x at probability p (Koenker check loss) by the dual linear programme
    max y.d subject to sum d = 0, sum x d = 0, p - 1 <= d_i <= p (scipy HiGHS); (a, b) are the multipliers of the two equalities
    (the objective's sensitivity to their right-hand sides, sign reversed because linprog minimises -y.d)."""
    n = y.size
    A = np.vstack([np.ones(n), x])
    res = optimize.linprog(-y, A_eq=A, b_eq=np.zeros(2), bounds=(p - 1.0, p), method="highs")
    if res.status != 0:
        _log("time_varying_threshold_q: HiGHS status %d (%s) on n = %s" % (res.status, res.message, format(n, ",")))
        raise RuntimeError("quantile regression LP failed: %s" % res.message)
    a, b = -res.eqlin.marginals
    return float(a), float(b)


def time_varying_threshold_q(Q, wy_index, p=P_DEP, return_params=False):
    """Sensitivity S17 (spec 4.1): u_Q(p, y) by linear quantile regression of Q on the water year (Koenker check loss; Northrop and
    Jonathan 2011; Kyselý et al. 2010), one line per mouth, solved exactly as a linear programme with scipy HiGHS (OPEN_DEFAULTS
    "time_varying_threshold"), evaluated on each day's water year. wy_index: the water-year covariate of every day (cal.yi on the
    observed calendar; in a bootstrap replicate mouth_chain passes the drawn source years cal.years_drawn[cal.yi]). Returns
    u (days x mouths); with return_params also (a, b) per mouth on the centred covariate."""
    assert 0.0 < p < 1.0
    Q = _f64(Q)
    yi = np.asarray(wy_index, np.float64)
    assert yi.size == Q.shape[0]
    xc = yi - yi.mean()
    nd, nm = Q.shape
    out = np.full((nd, nm), np.nan)
    par = np.full((nm, 2), np.nan)
    for m in range(nm):
        v = np.isfinite(Q[:, m])
        if v.sum() < 2:
            continue
        a, b = _qreg_line(Q[v, m], xc[v], p)
        par[m] = a, b
        out[:, m] = a + b * xc
    return (out, par) if return_params else out


def q_transform(Q):
    """x = log(Q + 0.01 Q_mean), Q_mean the mean over the valid days of the window per mouth (spec 4.1); monotone, so the PIT is
    invariant to it; the z-score sensitivity uses it. NaN in, NaN out."""
    Q = _f64(Q)
    with np.errstate(invalid="ignore"):
        qm = np.nanmean(Q, axis=0)
        return np.log(Q + Q_EPS * qm[None, :])


# ------------------------------------------------------------------------------------------------ seasonal adjustment (4.1, D17)
@njit(cache=True)
def _pit_from_order(X, order, didx, half):
    """a(t) = mid-rank of x(t) among the valid values within +-half days of its day of year (all years of the series) / (n + 1).
    order: ascending argsort of each column (NaN last). Sliding sorted pool, one merge per day of year.
    Copied from code/75_p2_compute_trial.py v2 (_pit_from_order)."""
    nd, nm = X.shape
    G = 366
    A = np.empty((nd, nm), np.float64)
    gstart = np.zeros(G + 1, np.int64)
    for t in range(nd):
        gstart[didx[t] + 1] += 1
    for g in range(G):
        gstart[g + 1] += gstart[g]
    gv = np.empty(nd, np.float64)
    gi = np.empty(nd, np.int64)
    gn = np.zeros(G, np.int64)
    bufA = np.empty(nd, np.float64)
    bufB = np.empty(nd, np.float64)
    for m in range(nm):
        for g in range(G):
            gn[g] = 0
        for q in range(nd):
            t = order[q, m]
            v = X[t, m]
            if v != v:
                A[t, m] = np.nan
                continue
            g = didx[t]
            p = gstart[g] + gn[g]
            gv[p] = v
            gi[p] = t
            gn[g] += 1
        pool = bufA
        tmp = bufB
        npool = 0
        for off in range(-half, half + 1):
            g = (off + G) % G
            s = gstart[g]
            n2 = gn[g]
            k = 0
            a = 0
            b = 0
            while a < npool and b < n2:
                if pool[a] <= gv[s + b]:
                    tmp[k] = pool[a]
                    a += 1
                else:
                    tmp[k] = gv[s + b]
                    b += 1
                k += 1
            while a < npool:
                tmp[k] = pool[a]
                a += 1
                k += 1
            while b < n2:
                tmp[k] = gv[s + b]
                b += 1
                k += 1
            npool = k
            sw = pool
            pool = tmp
            tmp = sw
        for d in range(G):
            s = gstart[d]
            p = 0
            for q in range(gn[d]):
                v = gv[s + q]
                while p < npool and pool[p] < v:
                    p += 1
                e = p
                while e < npool and pool[e] == v:
                    e += 1
                A[gi[s + q], m] = (p + (e - p + 1) / 2.0) / (npool + 1.0)
            if d == G - 1:
                break
            gr = (d - half + G) % G
            ga = (d + half + 1) % G
            rs = gstart[gr]
            nr = gn[gr]
            as_ = gstart[ga]
            na = gn[ga]
            k = 0
            j = 0
            a = 0
            for i in range(npool):
                v = pool[i]
                if j < nr and v == gv[rs + j]:
                    j += 1
                    continue
                while a < na and gv[as_ + a] < v:
                    tmp[k] = gv[as_ + a]
                    k += 1
                    a += 1
                tmp[k] = v
                k += 1
            while a < na:
                tmp[k] = gv[as_ + a]
                k += 1
                a += 1
            npool = k
            sw = pool
            pool = tmp
            tmp = sw
    return A


def pit_adjust(X, didx, half=HALF_PIT):
    """Day-of-year probability integral transform (spec 4.1, D17): a(t) = mid-rank of x(t) among the valid values within +-half days
    of the same leap-calendar day of year across the window's years, divided by (n + 1); NaN in, NaN out. X days x mouths (or 1-D),
    didx the calendar's day-of-year index (29 February = 59). Copied from code/75_p2_compute_trial.py v2 (pit, _pit_from_order)."""
    X = _f64(X)
    didx = _i64(didx)
    assert didx.size == X.shape[0] and 0 <= half <= 182
    assert didx.min() >= 0 and didx.max() <= 365
    return _pit_from_order(X, np.argsort(X, axis=0), didx, int(half))


def zscore_adjust(X, didx, half=HALF_PIT, ddof=1):
    """Sensitivity S25 (draft 4.1): (x - mean) / sd over the same +-half day-of-year pool as the PIT, x = q_transform(Q) or H (the
    caller applies q_transform). Sample sd with ddof (OPEN_DEFAULTS "zscore_pool"); NaN in, NaN out; NaN where the pool has fewer
    than 2 valid values or zero variance."""
    X = _f64(X)
    didx = _i64(didx)
    assert didx.size == X.shape[0]
    G = 366
    nd, nm = X.shape
    out = np.full((nd, nm), np.nan)
    ring = np.r_[np.arange(G), np.arange(G), np.arange(G)]        # circular index for the window sums
    for m in range(nm):
        v = np.isfinite(X[:, m])
        n_g = np.bincount(didx[v], minlength=G).astype(np.float64)
        s1_g = np.bincount(didx[v], weights=X[v, m], minlength=G)
        s2_g = np.bincount(didx[v], weights=X[v, m] ** 2, minlength=G)
        k = np.ones(2 * half + 1)
        n_w = np.convolve(n_g[ring], k, mode="same")[G:2 * G]
        s1_w = np.convolve(s1_g[ring], k, mode="same")[G:2 * G]
        s2_w = np.convolve(s2_g[ring], k, mode="same")[G:2 * G]
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = s1_w / n_w
            var = (s2_w - n_w * mean ** 2) / np.maximum(n_w - ddof, 0)
            sd = np.sqrt(np.where(var > 0, var, np.nan))
            z = (X[:, m] - mean[didx]) / sd[didx]
        out[:, m] = np.where(v, z, np.nan)
    return out


# ------------------------------------------------------------------------------------------------ declustering (4.1, D17)
@njit(cache=True)
def runs_peaks(x, u, r, out):
    """Runs declustering (spec 4.1): exceedances x > u separated by fewer than r non-exceedance days share a cluster, represented by
    its peak day (first day of the maximum on ties); NaN is a non-exceedance. r_H = 3 d primary, 1 and 5 d sensitivities.
    Peak day indices into out (int64, size >= x.size); returns the number of clusters. Copied from code/75_p2_compute_trial.py v2."""
    n = x.size
    k = 0
    in_cl = False
    last = -1
    best = -1
    bestv = -np.inf
    for t in range(n):
        v = x[t]
        if v > u:
            if in_cl and (t - last - 1) < r:
                if v > bestv:
                    bestv = v
                    best = t
            else:
                if in_cl:
                    out[k] = best
                    k += 1
                in_cl = True
                best = t
                bestv = v
            last = t
    if in_cl:
        out[k] = best
        k += 1
    return k


@njit(cache=True)
def intervals_peaks(x, u, out, exc, gaps):
    """Intervals declustering of Q (spec 4.1, D17; Ferro and Segers 2003): theta from the inter-exceedance times (the (T - 1)(T - 2)
    form when the largest gap exceeds 2), C = floor(theta N) + 1 clusters, the C - 1 largest gaps separate clusters (gaps strictly
    greater than the C-th largest), peak per cluster (first day of the maximum on ties); NaN is a non-exceedance. Work arrays out,
    exc, gaps (int64, size >= x.size). Returns (clusters, theta, separating gap). Copied from code/75_p2_compute_trial.py v2."""
    n = x.size
    N = 0
    for t in range(n):
        if x[t] > u:
            exc[N] = t
            N += 1
    if N == 0:
        return 0, np.nan, 0
    if N == 1:
        out[0] = exc[0]
        return 1, 1.0, 0
    s1 = 0.0
    s2 = 0.0
    s1m = 0.0
    s2m = 0.0
    tmax = 0
    for i in range(N - 1):
        g = exc[i + 1] - exc[i]
        gaps[i] = g
        s1 += g
        s2 += g * g
        s1m += g - 1
        s2m += (g - 1) * (g - 2)
        if g > tmax:
            tmax = g
    if tmax <= 2:
        th = 2.0 * s1 * s1 / ((N - 1) * s2)
    else:
        th = 2.0 * s1m * s1m / ((N - 1) * s2m) if s2m > 0 else 1.0
    if th > 1.0:
        th = 1.0
    Cn = int(np.floor(th * N)) + 1
    if Cn > N:
        Cn = N
    if Cn >= N:
        thr = 0
    else:
        gs = np.sort(gaps[:N - 1])[::-1]
        thr = gs[Cn - 1]
    k = 0
    best = exc[0]
    bestv = x[exc[0]]
    for i in range(1, N):
        t = exc[i]
        if gaps[i - 1] > thr:
            out[k] = best
            k += 1
            best = t
            bestv = x[t]
        elif x[t] > bestv:
            best = t
            bestv = x[t]
    out[k] = best
    k += 1
    return k, th, thr


def autocorrelation(x, max_lag):
    """Sample autocorrelation r_1 .. r_max_lag of a 1-D series with the global mean and variance of the valid values, pairs restricted
    to both-valid days (NaN pairs dropped). Returns an array of max_lag values (NaN where no pair exists)."""
    x = np.asarray(x, np.float64)
    v = np.isfinite(x)
    xc = np.where(v, x - x[v].mean(), 0.0) if v.any() else np.zeros_like(x)
    den = float((xc[v] ** 2).sum())
    out = np.full(max_lag, np.nan)
    if den <= 0:
        return out
    for k in range(1, max_lag + 1):
        both = v[:-k] & v[k:]
        if both.any():
            out[k - 1] = float((xc[:-k][both] * xc[k:][both]).sum()) / den
    return out


def efolding_run_length(x_adj, u=None, lo=EFOLD_LO, hi=EFOLD_HI):
    """Sensitivity S23 (draft 4.1): r_Q = e-folding time of the autocorrelation of the seasonally adjusted log discharge x_adj (the
    first lag at which the sample autocorrelation falls below 1/e), bounded to [lo, hi] d; the caller then runs runs_peaks (see
    decluster). u is accepted for signature symmetry with the other rules and is not used: the run length depends on the series
    only. OPEN_DEFAULTS "efolding"."""
    r = autocorrelation(x_adj, int(hi))
    below = np.flatnonzero(r < np.exp(-1.0))
    k = int(below[0]) + 1 if below.size else int(hi)
    return int(min(max(k, lo), hi))


@dataclass(frozen=True)
class Clusters:
    """Declustering result of one series: peak day indices (ascending), the values at the peaks, the count, the extremal index theta
    (intervals only, NaN otherwise), the separating gap (intervals: the C-th largest inter-exceedance time; runs: the run length),
    the method and the run length r used (NaN for intervals)."""
    peaks: np.ndarray
    values: np.ndarray
    n: int
    theta: float
    gap: int
    method: str
    r: float


def decluster(x, u, method="intervals", r=None, x_adj=None):
    """Dispatcher over the declustering rules of spec 4.1 for one series x (1-D) above threshold u: "runs" (H, r = r_H; a Q
    sensitivity), "intervals" (Q primary; Ferro and Segers 2003) and "efolding" (Q sensitivity S23: r from efolding_run_length on
    x_adj, the seasonally adjusted log discharge, or on x when x_adj is None; an explicit r overrides). Returns Clusters."""
    x = np.ascontiguousarray(x, np.float64)
    n = x.size
    out = np.empty(max(n, 1), np.int64)
    u = float(u)
    if method == "intervals":
        exc = np.empty(max(n, 1), np.int64)
        gaps = np.empty(max(n, 1), np.int64)
        k, th, gap = intervals_peaks(x, u, out, exc, gaps)
        rr = np.nan
    elif method in ("runs", "efolding"):
        if r is None:
            if method == "runs":
                raise ValueError("decluster(method='runs') needs r")
            r = efolding_run_length(x if x_adj is None else x_adj, u)
        k = runs_peaks(x, u, int(r), out)
        th, gap, rr = np.nan, int(r), float(r)
    else:
        raise ValueError("unknown declustering method %r" % method)
    peaks = out[:k].copy()
    return Clusters(peaks=peaks, values=x[peaks], n=int(k), theta=float(th), gap=int(gap), method=method, r=rr)


def extremal_index(x, u, cal, rng, B=199, p=None, level=0.90):
    """theta by the intervals estimator (Ferro and Segers 2003) with a water-year bootstrap percentile band (spec 4.1; reported per
    mouth in the supplement). x 1-D over the window's days; cal supplies boot_index (common_events.Calendar or the runner's Calendar);
    rng a numpy Generator (replicate-level seeding by the caller). The threshold stays at u unless p is given (then the p-quantile of
    every replicate; OPEN_DEFAULTS "extremal_index_band"). Returns (theta, lo, hi); NaN where no replicate has 2 exceedances."""
    x = np.ascontiguousarray(x, np.float64)
    n = x.size
    out = np.empty(n, np.int64)
    exc = np.empty(n, np.int64)
    gaps = np.empty(n, np.int64)
    u0 = float(u) if p is None else float(col_quantile(x, p)[0])
    _, th, _ = intervals_peaks(x, u0, out, exc, gaps)
    ths = np.empty(B)
    for b in range(B):
        idx, _ = cal.boot_index(rng)
        xb = np.ascontiguousarray(x[idx])
        ub = u0 if p is None else float(col_quantile(xb, p)[0])
        _, ths[b], _ = intervals_peaks(xb, ub, out, exc, gaps)
    ok = np.isfinite(ths)
    if not ok.any():
        return float(th), np.nan, np.nan
    a = (1.0 - level) / 2.0
    lo, hi = np.quantile(ths[ok], [a, 1.0 - a])
    return float(th), float(lo), float(hi)


# ------------------------------------------------------------------------------------------------ window maxima and joint events (4.1)
@njit(cache=True)
def _winmax(x, lo, hi, out, pad, g, h):
    """out[t] = max x[t + lo .. t + hi] within the record (van Herk and Gil-Werman), NaN as -inf.
    Copied from code/75_p2_compute_trial.py v2; extension: raises ValueError unless lo <= 0 <= hi and pad, g, h hold at least
    n + hi - lo + 1 entries and out at least n, because the kernel writes pad[t - lo] and numba has no bounds check (a window on one
    side of 0 would write past the buffer or wrap to wrong values; OPEN_DEFAULTS "window_zero")."""
    n = x.size
    w = hi - lo + 1
    L = n + w
    if lo > 0 or hi < 0:
        raise ValueError("_winmax: the window must contain lag 0 (lo <= 0 <= hi)")
    if pad.size < L or g.size < L or h.size < L or out.size < n:
        raise ValueError("_winmax: work buffers too small (pad, g, h need n + hi - lo + 1 entries, out n)")
    for i in range(L):
        pad[i] = -np.inf
    for t in range(n):
        v = x[t]
        pad[t - lo] = v if v == v else -np.inf
    for i in range(L):
        if i % w == 0:
            g[i] = pad[i]
        else:
            g[i] = pad[i] if pad[i] > g[i - 1] else g[i - 1]
    for i in range(L - 1, -1, -1):
        if i == L - 1 or (i + 1) % w == 0:
            h[i] = pad[i]
        else:
            h[i] = pad[i] if pad[i] > h[i + 1] else h[i + 1]
    for t in range(n):
        a = h[t]
        b = g[t + w - 1]
        out[t] = a if a > b else b


def _check_window(lo, hi):
    """The window maxima kernel _winmax (copied from script 75) writes pad[t - lo] into a buffer of n + w entries, which lies inside
    the buffer only when lo <= 0 <= hi; for hi < 0 it would write past the buffer (numba has no bounds check) and for lo > 0 the
    negative index would wrap to wrong values. Every spec window contains 0; any other window is refused (OPEN_DEFAULTS
    "window_zero")."""
    if not (lo <= 0 <= hi):
        raise ValueError("window [%d, %d] must contain lag 0 (lo <= 0 <= hi): the window maxima kernel is valid only there" % (lo, hi))


def window_max(x, lo, hi):
    """out[t] = max over the valid days t + lo .. t + hi inside the record, NaN as -inf; -inf where no day of the window is valid
    (spec 4.1; script 75 _winmax). Q_win uses (lo, hi) = (-3, +10), H_win (-10, +3). 1-D or days x mouths. Raises ValueError unless
    lo <= 0 <= hi (OPEN_DEFAULTS "window_zero")."""
    lo, hi = int(lo), int(hi)
    assert lo <= hi
    _check_window(lo, hi)
    X = np.asarray(x, np.float64)
    one = X.ndim == 1
    X = _f64(X)
    nd, nm = X.shape
    w = hi - lo + 1
    out = np.empty((nd, nm))
    pad = np.empty(nd + w)
    g = np.empty(nd + w)
    h = np.empty(nd + w)
    for m in range(nm):
        col = np.ascontiguousarray(X[:, m])
        o = np.empty(nd)
        _winmax(col, lo, hi, o, pad, g, h)
        out[:, m] = o
    return out[:, 0] if one else out


@njit(cache=True)
def match_count(hp, hv, qp, qv, lo, hi, used):
    """One-to-one joint events, count only (spec 4.1): H peaks in descending H; each takes the unused Q peak with t_Q - t_H in
    [lo, hi], smaller absolute lag first, then larger Q. qp ascending; used a bool work array (size >= qp.size). Returns N_J.
    Copied from code/75_p2_compute_trial.py v2; kept for the nj depth."""
    nh = hp.size
    nq = qp.size
    for j in range(nq):
        used[j] = False
    order = np.argsort(-hv, kind="mergesort")
    cnt = 0
    for ii in range(nh):
        i = order[ii]
        th = hp[i]
        a = np.searchsorted(qp, th + lo)
        best = -1
        bl = 0
        j = a
        while j < nq and qp[j] - th <= hi:
            if not used[j]:
                lag = abs(qp[j] - th)
                if best < 0 or lag < bl or (lag == bl and qv[j] > qv[best]):
                    best = j
                    bl = lag
            j += 1
        if best >= 0:
            used[best] = True
            cnt += 1
    return cnt


@njit(cache=True)
def _match_pairs(hp, hv, qp, qv, lo, hi, used, out):
    """As match_count, writing (t_H, t_Q, lag) of every matched pair into out (rows in matching order, descending H); returns the
    number of pairs. Extension of the script 75 kernel."""
    nh = hp.size
    nq = qp.size
    for j in range(nq):
        used[j] = False
    order = np.argsort(-hv, kind="mergesort")
    cnt = 0
    for ii in range(nh):
        i = order[ii]
        th = hp[i]
        a = np.searchsorted(qp, th + lo)
        best = -1
        bl = 0
        j = a
        while j < nq and qp[j] - th <= hi:
            if not used[j]:
                lag = abs(qp[j] - th)
                if best < 0 or lag < bl or (lag == bl and qv[j] > qv[best]):
                    best = j
                    bl = lag
            j += 1
        if best >= 0:
            used[best] = True
            out[cnt, 0] = th
            out[cnt, 1] = qp[best]
            out[cnt, 2] = qp[best] - th
            cnt += 1
    return cnt


def match_pairs(hp, hv, qp, qv, lo=LAG_LO, hi=LAG_HI):
    """One-to-one joint events (spec 4.1, D17): H cluster peaks above u_H(p) in descending order of H; each takes the unused Q cluster
    peak with t_Q - t_H in [lo, hi], ties to the smaller absolute lag, then to the larger Q. Returns an int64 array (n_pairs, 3) of
    (t_H, t_Q, lag) in matching order; N_J = number of rows. Extends script 75 match_count (kept for the nj depth)."""
    hp = _i64(hp)
    qp = _i64(qp)
    hv = np.ascontiguousarray(hv, np.float64)
    qv = np.ascontiguousarray(qv, np.float64)
    assert hp.size == hv.size and qp.size == qv.size
    if qp.size > 1 and np.any(np.diff(qp) < 0):
        o = np.argsort(qp, kind="stable")
        qp, qv = qp[o], qv[o]
    out = np.empty((max(hp.size, 1), 3), np.int64)
    used = np.empty(max(qp.size, 1), np.bool_)
    n = _match_pairs(hp, hv, qp, qv, int(lo), int(hi), used, out)
    return out[:n].copy()


def count_nsh(hp, qwin, uQ):
    """N_SH(p) (spec 4.1, secondary): the H clusters whose 14-day Q window maximum (Q_win at the peak day) exceeds u_Q(p); one long
    flood may serve several storms. hp peak days, qwin = window_max(Q, -3, +10), uQ a scalar; under the time-varying threshold
    pass qwin = window_max(Q - u_Q(t), -3, +10) and uQ = 0, as mouth_chain does."""
    hp = _i64(hp)
    if hp.size == 0:
        return 0
    return int(np.count_nonzero(np.asarray(qwin, np.float64)[hp] > float(uQ)))


def conditional_samples(Q, H, hp, qp, lo=LAG_LO, hi=LAG_HI):
    """Conditional samples for the copulas (spec 4.1): S_H pairs each H cluster peak above u_H(p) on day t with max Q over t - 3 to
    t + 10 (Q_win); S_Q pairs each Q cluster peak above u_Q(p) with max H over t - 10 to t + 3. Q, H 1-D. Returns (SH, SQ), each a
    float64 array (n, 3) with columns (peak day, own peak value, window maximum of the other variable); SH[:, 1:] and SQ[:, 1:] are
    the (n, 2) pairs. NaN in column 2 where the window has no valid day (OPEN_DEFAULTS "conditional_samples")."""
    Q = np.asarray(Q, np.float64)
    H = np.asarray(H, np.float64)
    hp = _i64(hp)
    qp = _i64(qp)
    qwin = window_max(Q, lo, hi)
    hwin = window_max(H, -hi, -lo)
    SH = np.column_stack([hp.astype(np.float64), H[hp], qwin[hp]]) if hp.size else np.empty((0, 3))
    SQ = np.column_stack([qp.astype(np.float64), Q[qp], hwin[qp]]) if qp.size else np.empty((0, 3))
    SH[np.isneginf(SH[:, 2]), 2] = np.nan
    SQ[np.isneginf(SQ[:, 2]), 2] = np.nan
    return SH, SQ


# ------------------------------------------------------------------------------------------------ CEP and LMF (4.2 item 4)
@njit(cache=True)
def _cep_kernel(qwin, hwin, uq, uh, hp, qp, month):
    """Counts of spec 4.2 item 4 for one mouth: (H clusters with Q_win > u_Q, Q clusters with H_win > u_H, P_base,all(Q_win),
    P_base,mon(Q_win), P_base,all(H_win), P_base,mon(H_win)). month 1..12 per day. Copied from the CEP block of script 75
    event_chain_full."""
    nd = qwin.size
    kh = hp.size
    kq = qp.size
    exq_m = np.zeros(13)
    exh_m = np.zeros(13)
    nd_m = np.zeros(13)
    for t in range(nd):
        mo = month[t]
        nd_m[mo] += 1
        if qwin[t] > uq:
            exq_m[mo] += 1
        if hwin[t] > uh:
            exh_m[mo] += 1
    wH = np.zeros(13)
    wQ = np.zeros(13)
    cqh = 0
    for i in range(kh):
        wH[month[hp[i]]] += 1
        if qwin[hp[i]] > uq:
            cqh += 1
    chq = 0
    for i in range(kq):
        wQ[month[qp[i]]] += 1
        if hwin[qp[i]] > uh:
            chq += 1
    pq_mon = 0.0
    ph_mon = 0.0
    for mo in range(1, 13):
        if nd_m[mo] > 0:
            if kh > 0:
                pq_mon += (wH[mo] / kh) * exq_m[mo] / nd_m[mo]
            if kq > 0:
                ph_mon += (wQ[mo] / kq) * exh_m[mo] / nd_m[mo]
    return cqh, chq, exq_m.sum() / nd, pq_mon, exh_m.sum() / nd, ph_mon


def _cep_dict(cqh, chq, pall_q, pmon_q, pall_h, pmon_h, kh, kq):
    with np.errstate(invalid="ignore", divide="ignore"):
        cep_qh = cqh / kh if kh > 0 else np.nan
        cep_hq = chq / kq if kq > 0 else np.nan
        lmf_qh = cep_qh / pmon_q if (kh > 0 and pmon_q > 0) else np.nan
        lmf_hq = cep_hq / pmon_h if (kq > 0 and pmon_h > 0) else np.nan
    return {"n_H": int(kh), "n_Q": int(kq), "count_QH": int(cqh), "count_HQ": int(chq),
            "CEP_QH": float(cep_qh), "Pbase_all_Q": float(pall_q), "Pbase_mon_Q": float(pmon_q) if kh > 0 else np.nan, "LMF_QH": float(lmf_qh),
            "CEP_HQ": float(cep_hq), "Pbase_all_H": float(pall_h), "Pbase_mon_H": float(pmon_h) if kq > 0 else np.nan, "LMF_HQ": float(lmf_hq)}


def cep_lmf(Q, H, uQ, uH, hp, qp, month, lo=LAG_LO, hi=LAG_HI):
    """Spec 4.2 item 4 for one mouth (Q, H 1-D): CEP_Q|H = share of H clusters (peak days hp) with Q_win > u_Q; P_base,all =
    P(Q_win > u_Q) over all days; P_base,mon = sum_m w_m P(Q_win > u_Q | month m), w_m the share of H clusters in month m;
    LMF = CEP_Q|H / P_base,mon (Zscheischler and Seneviratne 2017; Ridder et al. 2020); CEP_H|Q, its baselines and LMF likewise with
    H_win over t - 10 .. t + 3 and the Q clusters qp. uQ scalar, or an array over days for the time-varying threshold (then the
    comparison is Q_win of the excess series Q - u_Q(t) against 0). Returns a dict (keys in _cep_dict). From script 75 event_chain_full."""
    Q = np.asarray(Q, np.float64)
    H = np.asarray(H, np.float64)
    u = np.asarray(uQ, np.float64)
    if u.ndim == 1 and u.size == Q.size:
        qwin = window_max(Q - u, lo, hi)
        uq = 0.0
    else:
        qwin = window_max(Q, lo, hi)
        uq = float(u)
    hwin = window_max(H, -hi, -lo)
    r = _cep_kernel(qwin, hwin, uq, float(uH), _i64(hp), _i64(qp), _i64(month))
    return _cep_dict(*r, kh=len(hp), kq=len(qp))


# ------------------------------------------------------------------------------------------------ vectorised lag search (4.2 item 1)
def _fmax3(a, b, c):
    return np.fmax(np.fmax(a, b), c)


def block_series(Q, H, lo=LAG_LO, hi=LAG_HI):
    """H 3-day block maxima on blocks starting at day 3b (b = b0 .. b0 + nbk - 1, b0 the smallest block index so that every lagged Q
    block 3b + l, l in [lo, hi], lies inside the record: b0 = 0 when lo >= 0, b0 = 1 for the primary window [-3, +10]) and Q 3-day
    forward maxima on every day (spec 4.2 item 1); maxima over the valid days of a block, NaN where a block has no valid day (the
    validity flag: ~isnan). Returns (h3 [nbk x m], q3 [days x m], b0, nbk). Copied from script 75 block_series, extended with the NaN
    validity flag (design 2.3) and the b0 = 0 start of the search (OPEN_DEFAULTS "block_layout"; script 75 starts at 1, which drops
    block 0 when lo >= 0)."""
    Q = _f64(Q)
    H = _f64(H)
    nd = H.shape[0]
    assert Q.shape[0] == nd
    nb = (nd - 3 - hi) // 3
    while 3 * nb + hi + 2 > nd - 1:
        nb -= 1
    b0 = 0
    while 3 * b0 + lo < 0:
        b0 += 1
    s = 3 * np.arange(b0, nb + 1)
    h3 = _fmax3(H[s], H[s + 1], H[s + 2])
    q3 = Q.copy()
    q3[:-2] = _fmax3(Q[:-2], Q[1:-1], Q[2:])
    q3[-2] = np.fmax(Q[-2], Q[-1])
    return np.ascontiguousarray(h3), np.ascontiguousarray(q3), b0, nb - b0 + 1


@njit(cache=True)
def _tau_from_orders(h3, ox, q3, oq, b0, lo, hi):
    """Kendall tau-b for all mouths and lags from the rank orders: pairs visited in the global Q order within the day residue class of
    the lag, discordant pairs counted with a Fenwick tree over the dense H ranks, ties handled as in scipy.stats.kendalltau. Missing
    blocks (NaN in h3 or q3) are excluded pairwise; the number of valid pairs per lag is returned. Copied from script 75
    _tau_from_orders, extended with the missing-block exclusion and pair counts."""
    nbk, nm = h3.shape
    nd = q3.shape[0]
    nl = hi - lo + 1
    tau = np.full((nm, nl), np.nan)
    npairs = np.zeros((nm, nl), np.int64)
    xr = np.empty(nbk, np.int64)
    sel = np.empty(nbk, np.int64)
    cls = np.empty((3, nd), np.int64)
    ncls = np.zeros(3, np.int64)
    for m in range(nm):
        r = 0
        i = 0
        while i < nbk:
            k = i
            v = h3[ox[i, m], m]
            if v != v:
                while k < nbk:
                    xr[ox[k, m]] = -1
                    k += 1
                break
            r += 1
            while k < nbk and h3[ox[k, m], m] == v:
                xr[ox[k, m]] = r
                k += 1
            i = k
        sup = r + 1
        arr = np.zeros(sup, np.int64)
        cnt_r = np.zeros(sup, np.int64)
        ncls[0] = 0
        ncls[1] = 0
        ncls[2] = 0
        for i in range(nd):
            t = oq[i, m]
            c = t % 3
            cls[c, ncls[c]] = t
            ncls[c] += 1
        for li in range(nl):
            l = lo + li
            c = ((l % 3) + 3) % 3
            nc = ncls[c]
            for q in range(sup):
                arr[q] = 0
                cnt_r[q] = 0
            inserted = 0
            dis = 0
            ytie = 0
            ntie = 0
            i = 0
            while i < nc:
                v = q3[cls[c, i], m]
                if v != v:
                    break
                k = i
                ns = 0
                while k < nc and q3[cls[c, k], m] == v:
                    s = cls[c, k] - l
                    b = s // 3 - b0
                    if s >= 3 * b0 and b < nbk:
                        if xr[b] >= 0:
                            sel[ns] = xr[b]
                            ns += 1
                    k += 1
                for a in range(ns):
                    idx = sel[a]
                    cnt = 0
                    while idx != 0:
                        cnt += arr[idx]
                        idx = idx & (idx - 1)
                    dis += inserted - cnt
                if ns > 1:
                    ytie += ns * (ns - 1) // 2
                    for a in range(ns):
                        for cc in range(a + 1, ns):
                            if sel[a] == sel[cc]:
                                ntie += 1
                for a in range(ns):
                    idx = sel[a]
                    cnt_r[idx] += 1
                    while idx < sup:
                        arr[idx] += 1
                        idx += idx & (-idx)
                inserted += ns
                i = k
            n = inserted
            xtie = 0
            for q in range(1, sup):
                xtie += cnt_r[q] * (cnt_r[q] - 1) // 2
            tot = n * (n - 1) // 2
            npairs[m, li] = n
            num = tot - xtie - ytie + ntie - 2 * dis
            den = np.sqrt(float(tot - xtie)) * np.sqrt(float(tot - ytie))
            tau[m, li] = num / den if den > 0 else np.nan
    return tau, npairs


def lag_search(Q, H, lo=LAG_LO, hi=LAG_HI):
    """Kendall tau-b on 3-day block maxima at every lag in [lo, hi] d for all mouths at once (spec 4.2 item 1, 4.9, D19): rank orders
    once, tau from the sorted ranks with a Fenwick tree, ties as scipy.stats.kendalltau; on raw and on adjusted series alike (pass
    the adjusted arrays). Missing blocks excluded pairwise (design 2.3). Returns (tau [m x lags], b0, nbk, npairs [m x lags]).
    Copied from script 75 lag_search, extended with the pair counts."""
    h3, q3, b0, nbk = block_series(Q, H, lo, hi)
    tau, npairs = _tau_from_orders(h3, np.argsort(h3, axis=0, kind="stable"), q3, np.argsort(q3, axis=0, kind="stable"), b0, int(lo), int(hi))
    return tau, b0, nbk, npairs


def centroid_lag(tau_adj, lo=LAG_LO, hi=LAG_HI):
    """Tau-weighted centroid lag over the lags with positive adjusted tau, l_c = sum_l l tau_l^+ / sum_l tau_l^+ (spec 4.2 item 1),
    rounded half away from zero to the nearest integer for alignment, with the unrounded value beside; l_c = 0 with a flag where no
    adjusted tau is positive (NaN counts as 0). Returns (lc_int [m] int64, lc_float [m] float64 with NaN where flagged,
    flag_none_positive [m] bool). The bootstrap band comes from the replicates. From script 75 centroid_lag."""
    ta = np.asarray(tau_adj, np.float64)
    ta = ta[None, :] if ta.ndim == 1 else ta
    tp = np.clip(np.nan_to_num(ta, nan=0.0), 0, None)
    w = tp.sum(axis=1)
    lags = np.arange(lo, hi + 1)
    assert lags.size == ta.shape[1], "tau_adj must have one column per lag of [lo, hi]"
    flag = ~(w > 0)
    lc_f = np.where(flag, np.nan, (tp * lags).sum(axis=1) / np.where(flag, 1.0, w))
    lc_i = np.where(flag, 0, np.sign(lc_f) * np.floor(np.abs(np.nan_to_num(lc_f)) + 0.5)).astype(np.int64)
    return lc_i, lc_f, flag


def lag_of_max_tau(tau, lo=LAG_LO, hi=LAG_HI):
    """l*, the lag of maximum (adjusted) tau (spec 4.2 item 1, secondary); first lag on ties; NaN where no lag has a finite tau.
    Returns float64 [m]."""
    ta = np.asarray(tau, np.float64)
    ta = ta[None, :] if ta.ndim == 1 else ta
    lags = np.arange(lo, hi + 1)
    assert lags.size == ta.shape[1]
    fin = np.isfinite(ta).any(axis=1)
    filled = np.where(np.isfinite(ta), ta, -np.inf)
    out = lags[np.argmax(filled, axis=1)].astype(np.float64)
    out[~fin] = np.nan
    return out


# ------------------------------------------------------------------------------------------------ tau on small samples (4.2 items 2, 3)
def kendall_tau_b(x, y):
    """Kendall tau-b with tie corrections as scipy.stats.kendalltau, for small samples (peaks, water-year maxima); pairs with a
    non-finite value dropped; NaN below 2 pairs or when a variable is constant."""
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    v = np.isfinite(x) & np.isfinite(y)
    if v.sum() < 2:
        return np.nan
    with np.errstate(invalid="ignore", divide="ignore"):
        return float(stats.kendalltau(x[v], y[v]).statistic)


def water_year_maxima_pairs(Q, H, cal, lo=LAG_LO, hi=LAG_HI):
    """The pairs behind spec 4.2 item 2 for one mouth (Q, H 1-D): per water year the day t of the maximum of H (valid days, first on
    ties) paired with max Q over t + lo .. t + hi, and the day of the maximum of Q paired with max H over t - hi .. t - lo. Returns
    (pairs_H [n x 2], pairs_Q [n x 2]); years without a valid maximum or with an empty window are dropped."""
    Q = np.asarray(Q, np.float64)
    H = np.asarray(H, np.float64)
    qwin = window_max(Q, lo, hi)
    hwin = window_max(H, -hi, -lo)
    ph, pq = [], []
    for y in range(cal.ny):
        a = int(cal.start[y])
        b = a + int(cal.length[y])
        hs = H[a:b]
        if np.isfinite(hs).any():
            t = a + int(np.nanargmax(hs))
            if np.isfinite(qwin[t]):
                ph.append((H[t], qwin[t]))
        qs = Q[a:b]
        if np.isfinite(qs).any():
            t = a + int(np.nanargmax(qs))
            if np.isfinite(hwin[t]):
                pq.append((Q[t], hwin[t]))
    return (np.array(ph, np.float64).reshape(-1, 2), np.array(pq, np.float64).reshape(-1, 2))


def tau_water_year_maxima(Q, H, cal, lo=LAG_LO, hi=LAG_HI):
    """Spec 4.2 item 2 (secondary, n = water years): tau_H pairs each water-year maximum of H (day t) with max Q over t - 3 to t + 10;
    tau_Q pairs each water-year maximum of Q with max H over t - 10 to t + 3; Kendall tau-b on the pairs. Q, H days x mouths (or
    1-D); cal with ny, start, length. Returns (tau_H [m], tau_Q [m]); water_year_maxima_pairs gives the pairs and their counts."""
    Q = _f64(Q)
    H = _f64(H)
    nm = Q.shape[1]
    th = np.full(nm, np.nan)
    tq = np.full(nm, np.nan)
    for m in range(nm):
        ph, pq = water_year_maxima_pairs(Q[:, m], H[:, m], cal, lo, hi)
        th[m] = kendall_tau_b(ph[:, 0], ph[:, 1]) if ph.shape[0] else np.nan
        tq[m] = kendall_tau_b(pq[:, 0], pq[:, 1]) if pq.shape[0] else np.nan
    return th, tq


def tau_peaks(SH, SQ):
    """Spec 4.2 item 3: Kendall tau-b on the pairs of S_H and of S_Q (the (n, 3) arrays of conditional_samples, or (n, 2) pairs).
    Returns (tau_SH, tau_SQ)."""
    def _t(S):
        S = np.asarray(S, np.float64).reshape(-1, S.shape[-1]) if np.asarray(S).size else np.empty((0, 2))
        return kendall_tau_b(S[:, -2], S[:, -1]) if S.shape[0] else np.nan
    return _t(SH), _t(SQ)


# ------------------------------------------------------------------------------------------------ chi and chi-bar (4.2 item 5)
def chi_chibar(Q, H, lag, b0, nbk, us=US_CHI):
    """chi(u) and chi-bar(u) (Coles et al. 1999) on 3-day block maxima aligned at lag[m] (spec 4.2 item 5): U, V = mid-ranks /
    (n + 1) over the valid aligned block pairs; C_n(u, u) = mean(U <= u and V <= u); chi(u) = 2 - log C_n(u, u) / log u;
    chi-bar(u) = 2 log(1 - u) / log(1 - 2u + C_n(u, u)) - 1; raw or adjusted according to the arrays passed. b0, nbk from block_series
    or lag_search; lag an int array per mouth (l_c). Returns (chi [m x len(us)], chibar [m x len(us)]); NaN where no pair is valid.
    From script 75 chi_at_lag, with the missing-block exclusion."""
    Q = _f64(Q)
    H = _f64(H)
    us = np.asarray(us, np.float64)
    nm = H.shape[1]
    lag = np.broadcast_to(np.asarray(lag, np.int64), (nm,))
    s = 3 * np.arange(b0, b0 + nbk)
    j = np.arange(nm)
    h3 = _fmax3(H[s], H[s + 1], H[s + 2])
    sl = s[:, None] + lag[None, :]
    assert sl.min() >= 0 and sl.max() + 2 < Q.shape[0], "lagged Q blocks must lie inside the record"
    q3 = _fmax3(Q[sl, j], Q[sl + 1, j], Q[sl + 2, j])
    chi = np.full((nm, us.size), np.nan)
    chib = np.full((nm, us.size), np.nan)
    for m in range(nm):
        v = np.isfinite(h3[:, m]) & np.isfinite(q3[:, m])
        n = int(v.sum())
        if n == 0:
            continue
        U = stats.rankdata(h3[v, m]) / (n + 1.0)
        V = stats.rankdata(q3[v, m]) / (n + 1.0)
        for k, u in enumerate(us):
            Cn = np.mean((U <= u) & (V <= u))
            with np.errstate(divide="ignore", invalid="ignore"):
                chi[m, k] = 2.0 - np.log(Cn) / np.log(u)
                chib[m, k] = 2.0 * np.log(1.0 - u) / np.log(1.0 - 2.0 * u + Cn) - 1.0
    return chi, chib


# ------------------------------------------------------------------------------------------------ joint counts by year and month (4.7, Figure 4)
def annual_joint_counts(pairs, cal):
    """N_J per water year, the water year of t_H (spec 4.7, Figure 4). pairs (n, 3) from match_pairs; cal with yi and ny.
    Returns int64 [ny]."""
    p = np.asarray(pairs, np.int64).reshape(-1, 3)
    return np.bincount(np.asarray(cal.yi)[p[:, 0]], minlength=int(cal.ny)).astype(np.int64)


def monthly_joint_counts(pairs, month):
    """N_J per calendar month of t_H (Figure 4). month 1..12 per day. Returns int64 [12] (January first)."""
    p = np.asarray(pairs, np.int64).reshape(-1, 3)
    return np.bincount(np.asarray(month, np.int64)[p[:, 0]] - 1, minlength=12).astype(np.int64)


# ------------------------------------------------------------------------------------------------ the replicate chain (4.3, K1 levers)
SCALARS = ("NJ", "NSH", "T", "n_H", "n_Q", "theta_Q", "gap_Q", "r_Q", "u_Q", "u_H",
           "CEP_QH", "Pbase_all_Q", "Pbase_mon_Q", "LMF_QH", "CEP_HQ", "Pbase_all_H", "Pbase_mon_H", "LMF_HQ",
           "lc", "lc_unrounded", "lc_flag", "lstar", "tau_raw_lc", "tau_adj_lc", "n_block_pairs_lc",
           "tau_SH", "tau_SQ", "n_SH", "n_SQ", "tau_wy_H", "tau_wy_Q", "n_wy_H", "n_wy_Q")
DEPTHS = ("nj", "full")


class ReplicateResult:
    """The result of one replicate of the event chain for all mouths (spec 4.3): fixed-width float64 arrays per mouth, NaN where a
    statistic is undefined or not computed at the replicate's depth, so that replicates concatenate. Blocks: scalars (SCALARS),
    tau_raw, tau_adj and npairs per lag, chi_raw, chibar_raw, chi_adj, chibar_adj per level of us_chi, nj_month (12) and nj_year (ny).
    pack() -> (mouths x width); columns(lo, hi, ny, us) names the packed columns; unpack() rebuilds the object."""

    def __init__(self, nm, lo, hi, ny, us=(0.90, 0.95, 0.98), depth="full"):
        assert depth in DEPTHS
        self.nm, self.lo, self.hi, self.ny, self.us, self.depth = int(nm), int(lo), int(hi), int(ny), tuple(float(u) for u in us), depth
        nl = self.hi - self.lo + 1
        nu = len(self.us)
        self.scalars = np.full((nm, len(SCALARS)), np.nan)
        self.tau_raw = np.full((nm, nl), np.nan)
        self.tau_adj = np.full((nm, nl), np.nan)
        self.npairs = np.full((nm, nl), np.nan)
        self.chi_raw = np.full((nm, nu), np.nan)
        self.chibar_raw = np.full((nm, nu), np.nan)
        self.chi_adj = np.full((nm, nu), np.nan)
        self.chibar_adj = np.full((nm, nu), np.nan)
        self.nj_month = np.full((nm, 12), np.nan)
        self.nj_year = np.full((nm, ny), np.nan)
        self.pairs = None                      # list of (n, 3) arrays per mouth at full depth (not packed)
        self.SH = None                         # list of (n, 3) conditional samples per mouth at full depth (not packed)
        self.SQ = None

    def __getitem__(self, name):
        return self.scalars[:, SCALARS.index(name)]

    def set(self, name, m, value):
        self.scalars[m, SCALARS.index(name)] = value

    @staticmethod
    def columns(lo, hi, ny, us=(0.90, 0.95, 0.98)):
        lags = ["%+d" % l for l in range(int(lo), int(hi) + 1)]
        uu = ["%03d" % round(100 * float(u)) for u in us]
        cols = list(SCALARS)
        for pre in ("tau_raw_", "tau_adj_", "npairs_"):
            cols += [pre + l for l in lags]
        for pre in ("chi_raw_", "chibar_raw_", "chi_adj_", "chibar_adj_"):
            cols += [pre + u for u in uu]
        cols += ["nj_month_%02d" % k for k in range(1, 13)]
        cols += ["nj_year_%03d" % k for k in range(int(ny))]
        return cols

    @staticmethod
    def width(lo, hi, ny, us=(0.90, 0.95, 0.98)):
        return len(SCALARS) + 3 * (int(hi) - int(lo) + 1) + 4 * len(us) + 12 + int(ny)

    def pack(self):
        return np.ascontiguousarray(np.concatenate([self.scalars, self.tau_raw, self.tau_adj, self.npairs, self.chi_raw, self.chibar_raw,
                                                    self.chi_adj, self.chibar_adj, self.nj_month, self.nj_year], axis=1))

    @classmethod
    def unpack(cls, arr, lo, hi, ny, us=(0.90, 0.95, 0.98), depth="full"):
        arr = np.asarray(arr, np.float64)
        arr = arr[None, :] if arr.ndim == 1 else arr
        r = cls(arr.shape[0], lo, hi, ny, us, depth)
        assert arr.shape[1] == cls.width(lo, hi, ny, us), "packed width mismatch"
        nl = int(hi) - int(lo) + 1
        nu = len(us)
        k = 0
        for name, w in (("scalars", len(SCALARS)), ("tau_raw", nl), ("tau_adj", nl), ("npairs", nl), ("chi_raw", nu), ("chibar_raw", nu),
                        ("chi_adj", nu), ("chibar_adj", nu), ("nj_month", 12), ("nj_year", int(ny))):
            setattr(r, name, arr[:, k:k + w].copy())
            k += w
        return r


def _adjust(X, didx, opt):
    return pit_adjust(X, didx, opt.half_window) if opt.adjustment == "pit" else zscore_adjust(X, didx, opt.half_window)


def mouth_chain(Q, H, cal, cfg=None, depth="full", uQ_t=None):
    """The per-replicate chain of every null and bootstrap (spec 4.3, K1 lever p2_secondary_b199). depth "nj": thresholds,
    declustering, matching (N_J, n_H, n_Q, theta_Q; N_SH when it is the configured joint count); depth "full": also N_SH, CEP with
    baselines and LMF, PIT (or z-score) of H and Q, raw and adjusted lag search, l_c and l*, chi and chi-bar raw and adjusted, tau
    on peaks and on water-year maxima, monthly and annual N_J. Q, H days x mouths over the replicate's days (the caller applies the
    null or bootstrap index to H, or to both, before the call); cal with the attributes of common_events.CALENDAR_ATTRS over the same
    days (resampled_calendar for a bootstrap replicate); cfg any object with the fields of common_events.ChainOptions (None = the
    primary configuration; the lag window must contain 0, OPEN_DEFAULTS "window_zero"). uQ_t (days x mouths): a precomputed
    time-varying threshold for q_threshold == "time_varying", so that the N1 and N3 nulls, which leave Q unchanged, reuse the observed
    quantile regression instead of solving 59 linear programmes per replicate; a bootstrap replicate must pass None: the regression is
    then recomputed on the resampled days with the drawn source water years cal.years_drawn[cal.yi] as the covariate (a calendar
    without years_drawn uses cal.yi; OPEN_DEFAULTS "time_varying_threshold"). Returns ReplicateResult (T = the configured joint
    count, the local test statistic of 4.3)."""
    opt = chain_options(cfg)
    assert depth in DEPTHS, depth
    Q = _f64(Q)
    H = _f64(H)
    nd, nm = Q.shape
    assert H.shape == (nd, nm), "Q and H must be days x mouths of equal shape"
    if hasattr(cal, "nd"):
        assert int(cal.nd) == nd, "calendar and arrays must cover the same days"
    lo, hi = opt.lag_lo, opt.lag_hi
    _check_window(lo, hi)                      # the direct _winmax calls below need lo <= 0 <= hi (ChainOptions asserts it too)
    didx = _i64(cal.didx)
    month = _i64(cal.month)
    ny = int(cal.ny)
    assert didx.size == nd and month.size == nd
    full = depth == "full"
    res = ReplicateResult(nm, lo, hi, ny, opt.us_chi, depth)

    # thresholds (4.1, design 2.4): recomputed in every replicate
    uH = col_quantile(H, opt.p)
    if opt.q_threshold == "fixed":
        uQ = col_quantile(Q, opt.p)
        Qexc = Q
        uq_dec = uQ
        uQ_report = uQ
    else:
        if uQ_t is None:
            years_drawn = getattr(cal, "years_drawn", None)
            wy_cov = np.asarray(years_drawn)[np.asarray(cal.yi)] if years_drawn is not None else np.asarray(cal.yi)
            uQt = time_varying_threshold_q(Q, wy_cov, opt.p)
        else:
            uQt = _f64(uQ_t)
            assert uQt.shape == (nd, nm), "uQ_t must be days x mouths of the replicate"
        Qexc = np.ascontiguousarray(Q - uQt)
        uq_dec = np.zeros(nm)
        uQ_report = uQt.mean(axis=0)

    # seasonally adjusted series (needed at full depth, and at nj depth for the e-folding rule)
    aQ = aH = None
    if full or opt.q_decluster == "efolding":
        aQ = _adjust(q_transform(Q), didx, opt)
    if full:
        aH = _adjust(H, didx, opt)

    hbuf = np.empty(nd, np.int64)
    qbuf = np.empty(nd, np.int64)
    exc = np.empty(nd, np.int64)
    gaps = np.empty(nd, np.int64)
    used = np.empty(nd, np.bool_)
    pairs_out = np.empty((nd, 3), np.int64)
    pad = np.empty(nd + hi - lo + 1)
    g = np.empty(nd + hi - lo + 1)
    h = np.empty(nd + hi - lo + 1)
    qwin_exc = np.empty(nd)
    hwin = np.empty(nd)
    need_win = full or opt.joint_count == "NSH"
    res.pairs, res.SH, res.SQ = ([None] * nm, [None] * nm, [None] * nm) if full else (None, None, None)

    for m in range(nm):
        xh = np.ascontiguousarray(H[:, m])
        xq = np.ascontiguousarray(Qexc[:, m])
        kh = runs_peaks(xh, float(uH[m]), int(opt.r_H), hbuf)
        hp = hbuf[:kh].copy()
        hv = xh[hp]
        if opt.q_decluster == "intervals":
            kq, th, gap = intervals_peaks(xq, float(uq_dec[m]), qbuf, exc, gaps)
            rq = np.nan
        else:
            rq = opt.r_Q_runs if opt.q_decluster == "runs" else efolding_run_length(aQ[:, m], None, EFOLD_LO, EFOLD_HI)
            kq = runs_peaks(xq, float(uq_dec[m]), int(rq), qbuf)
            th, gap = np.nan, int(rq)
        qp = qbuf[:kq].copy()
        qv = Q[qp, m]
        if full:
            npair = _match_pairs(hp, hv, qp, qv, lo, hi, used, pairs_out)
            pairs = pairs_out[:npair].copy()
            res.pairs[m] = pairs
            nj = npair
        else:
            nj = match_count(hp, hv, qp, qv, lo, hi, used)
        res.set("NJ", m, nj)
        res.set("n_H", m, kh)
        res.set("n_Q", m, kq)
        res.set("theta_Q", m, th)
        res.set("gap_Q", m, gap)
        res.set("r_Q", m, rq)
        res.set("u_Q", m, uQ_report[m])
        res.set("u_H", m, uH[m])
        if need_win:
            _winmax(xq, lo, hi, qwin_exc, pad, g, h)
            nsh = int(np.count_nonzero(qwin_exc[hp] > uq_dec[m])) if kh else 0
            res.set("NSH", m, nsh)
        res.set("T", m, nj if opt.joint_count == "NJ" else nsh)
        if not full:
            continue
        _winmax(xh, -hi, -lo, hwin, pad, g, h)
        cep = _cep_dict(*_cep_kernel(qwin_exc, hwin, float(uq_dec[m]), float(uH[m]), hp, qp, month), kh=kh, kq=kq)
        for key in ("CEP_QH", "Pbase_all_Q", "Pbase_mon_Q", "LMF_QH", "CEP_HQ", "Pbase_all_H", "Pbase_mon_H", "LMF_HQ"):
            res.set(key, m, cep[key])
        SH, SQ = conditional_samples(Q[:, m], xh, hp, qp, lo, hi)
        res.SH[m], res.SQ[m] = SH, SQ
        tsh, tsq = tau_peaks(SH, SQ)
        res.set("tau_SH", m, tsh)
        res.set("tau_SQ", m, tsq)
        res.set("n_SH", m, SH.shape[0])
        res.set("n_SQ", m, SQ.shape[0])
        res.nj_year[m] = annual_joint_counts(pairs, cal)
        res.nj_month[m] = monthly_joint_counts(pairs, month)

    if not full:
        return res

    # lag search raw and adjusted, centroid lag, l*, chi and chi-bar (4.2 items 1 and 5)
    tau_r, b0, nbk, np_r = lag_search(Q, H, lo, hi)
    tau_a, _, _, np_a = lag_search(aQ, aH, lo, hi)
    lc_i, lc_f, flag = centroid_lag(tau_a, lo, hi)
    lstar = lag_of_max_tau(tau_a, lo, hi)
    res.tau_raw[:] = tau_r
    res.tau_adj[:] = tau_a
    res.npairs[:] = np_a
    res.chi_raw[:], res.chibar_raw[:] = chi_chibar(Q, H, lc_i, b0, nbk, np.asarray(opt.us_chi))
    res.chi_adj[:], res.chibar_adj[:] = chi_chibar(aQ, aH, lc_i, b0, nbk, np.asarray(opt.us_chi))
    j = np.arange(nm)
    li = lc_i - lo
    res.scalars[:, SCALARS.index("lc")] = lc_i
    res.scalars[:, SCALARS.index("lc_unrounded")] = lc_f
    res.scalars[:, SCALARS.index("lc_flag")] = flag
    res.scalars[:, SCALARS.index("lstar")] = lstar
    res.scalars[:, SCALARS.index("tau_raw_lc")] = tau_r[j, li]
    res.scalars[:, SCALARS.index("tau_adj_lc")] = tau_a[j, li]
    res.scalars[:, SCALARS.index("n_block_pairs_lc")] = np_a[j, li]
    # tau on water-year maxima (4.2 item 2)
    twh, twq = tau_water_year_maxima(Q, H, cal, lo, hi)
    res.scalars[:, SCALARS.index("tau_wy_H")] = twh
    res.scalars[:, SCALARS.index("tau_wy_Q")] = twq
    for m in range(nm):
        ph, pq = water_year_maxima_pairs(Q[:, m], H[:, m], cal, lo, hi)
        res.set("n_wy_H", m, ph.shape[0])
        res.set("n_wy_Q", m, pq.shape[0])
    return res


# ------------------------------------------------------------------------------------------------ pure Python references (tests only)
def ref_runs(x, u, r):
    """Reference runs declustering; copied from script 75 (checks only)."""
    ex = [t for t in range(len(x)) if x[t] == x[t] and x[t] > u]
    cl = []
    for t in ex:
        if cl and t - cl[-1][-1] - 1 < r:
            cl[-1].append(t)
        else:
            cl.append([t])
    return [max(c, key=lambda t: (x[t], -t)) for c in cl]


def ref_intervals(x, u):
    """Reference intervals declustering; copied from script 75 (checks only)."""
    ex = [t for t in range(len(x)) if x[t] > u]
    N = len(ex)
    if N < 2:
        return ex
    T = np.diff(ex).astype(float)
    if T.max() <= 2:
        th = 2 * T.sum() ** 2 / ((N - 1) * (T ** 2).sum())
    else:
        th = 2 * (T - 1).sum() ** 2 / ((N - 1) * ((T - 1) * (T - 2)).sum())
    th = min(1.0, th)
    Cn = min(int(np.floor(th * N)) + 1, N)
    thr = 0 if Cn >= N else sorted(T, reverse=True)[Cn - 1]
    cl = [[ex[0]]]
    for i in range(1, N):
        if T[i - 1] > thr:
            cl.append([ex[i]])
        else:
            cl[-1].append(ex[i])
    return [max(c, key=lambda t: (x[t], -t)) for c in cl]


def ref_match(hp, x_h, qp, x_q, lo=LAG_LO, hi=LAG_HI):
    """Reference one-to-one matching count; copied from script 75 (checks only)."""
    order = sorted(range(len(hp)), key=lambda i: -x_h[hp[i]])
    used = set()
    n = 0
    for i in order:
        cands = [(abs(q - hp[i]), -x_q[q], j) for j, q in enumerate(qp) if lo <= q - hp[i] <= hi and j not in used]
        if cands:
            used.add(min(cands)[2])
            n += 1
    return n


def ref_blocks(Q, H, m, lag, lo=LAG_LO, hi=LAG_HI):
    """Reference aligned block pair series of mouth m at one lag (checks only); copied from script 75."""
    h3, q3, b0, nbk = block_series(Q[:, [m]], H[:, [m]], lo, hi)
    s = 3 * np.arange(b0, b0 + nbk)
    return h3[:, 0], q3[s + lag, 0]
