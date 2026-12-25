"""75_p2_compute_trial.py  Compute trial and wall-time projection for P2 plus P3 (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  Task P1d (design spec r3, section 4.9, decision D19, gate G1 criterion). Times on this machine, for the primary configuration (MERRA-2
  discharge, surge S at the P1 station, set A before G1 with 59 mouths, window W1 with 15,706 days and 43 water years, p95):
    (1) the vectorised lag search (Kendall tau-b on 3-day block maxima at the 14 lags of -3 to +10 d, raw and PIT adjusted; ranks once per
        replicate, tau from the sorted ranks),
    (2) 10 replicates of the N1 null (water-year derangement) and 10 of the N3 null (circular shift within water years by 15 to 45 d) for the
        joint event count N_J(0.95), each repeating thresholds, declustering, one-to-one matching, the PIT adjustment, the lag search and
        the secondary statistics (CEP with baselines, centroid lag, chi and chi-bar),
    (3) 10 water-year bootstrap replicates of the same chain (spec 4.9 names the bootstrap in the trial),
  then times the P3 compute kernels on SYNTHETIC samples (no this study data enter them), measures the speed-up of parallel worker processes,
  and projects the wall time of P2 plus P3 at the replicate counts of spec D12, 4.3, 4.6, 4.8 and 4.9 against the 48 h G1 limit.
  Every number written is a timing trial number. Statistic values computed inside the timed replicates are discarded: no dependence
  result, null distribution, copula or return period is stored, printed or logged (schedule D9: P2 and P3 do not start before companion reconstruction is
  submitted). Checks report only mismatch counts and absolute differences against reference implementations.

Inputs (paths from p2_config.py)
  cache/p2_mouth_series_v1.npz     S_p1, TWLd_p1, Q_merra2, Q_era5, calendar keys, w1, w2, set flags, glofas_paired (script 71, task P1b)
  tables/p2_tide_p99_v1.csv        number of set-A mouths with tide p99 >= 0.15 m (skew-surge sensitivity size, spec 3.2 b)

Method (timing only; definitions follow spec 4.1 to 4.3 as far as the cost depends on them)
  Thresholds: empirical p-quantile over all valid days of the window (numpy linear). H declustering: runs, r_H = 3 d. Q declustering:
  intervals estimator of the extremal index (Ferro and Segers 2003), C = floor(theta N) + 1 clusters, the C - 1 largest inter-exceedance
  times separate clusters. N_J: H cluster peaks in descending H, each matched to the unused Q cluster peak with lag in [-3, +10] d, smaller
  absolute lag first, then larger Q. PIT: mid-rank within +-15 d of the day of year over the window's years, divided by (n + 1). Missing
  (screened) days are non-exceedances and travel with H. N1: 29 February copied from 28 February where the source water year has none.
  Everything is recomputed in every replicate, including quantities that N1 and N3 leave unchanged (the Q side), so the P2 unit costs are
  conservative. Kernels run single threaded (BLAS threads set to 1); parallel throughput is measured separately with worker processes.

Outputs (version v2, G1 fix round; the v1 outputs of the first run stay unchanged)
  logs/p2_compute_trial_v2.log            timestamped trial record and projection (spec 4.9 product; never overwritten, p2_config.fresh)
  tables/p2_compute_trial_v2.csv          one row per timing record: machine, inputs, checks, trial replicates and summaries, kernel rounds
                                          and kernels, scaling checks, repeated parallel throughput and its summary, projection items and
                                          totals, projection variants (v1 and v2 kernels, grids, worker counts), levers, sensitivity
                                          configuration hours, illustrative combinations, G1 status rows and previous runs
  tables/p2_compute_trial_v2_meta.json    definitions, replicate counts, projection assumptions, lever definitions, column dictionary
  logs/75_p2_compute_trial.log            run log (appended; the same lines as the product log)

Usage
  python code/75_p2_compute_trial.py                     final run (outputs above)
  python code/75_p2_compute_trial.py --trial             every output into the scratch folder t75_trial
  options: --reps 10 (replicates per kind), --kernel-rounds 3, --workers 2,3,4,5,6 (counts that do not fit the 80 % memory rule at the
           RAM available are skipped and recorded), --par-rounds 3, --par-tasks 6 (P2 tasks per worker per round; P3 bundles three times
           this), --skip-parallel

Decisions
  G0 (11 September 2026): D1 to D21 of spec r3 accepted. D9 (only P0 and P1 now), D12 (replicate counts), D16 (water years, N1, N3),
  D17 (events and declustering), D19 (compute plan) are recorded in the meta. Under D19 the choice between fewer sensitivities, reduced B
  for secondary statistics and a parallel plan with a fixed worker count is the author's; this script times and projects only.

Created 11 September 2026 (task P1d).
Revised 11 September 2026 (G1 fix round, v2; previous version code/_prev/75_p2_compute_trial_pre_g1fix_2026-09-11.py). The G1 checker
found the 48 h criterion unmet single process (199.6 h; 258.1 h on a rerun), a projection that reproduced only narrowly because the
synthetic cross-validation threshold kernel dominated P3 (71 to 81 % of P3 hours, 1.51 times between runs), and an 8-worker plan resting
on unstable speed-ups that failed the 80 % memory rule at the RAM free during the rerun. Changes:
  (1) Cross-validation threshold kernel v2: the steps of the v1 cost proxy (per candidate a GPD maximum likelihood fit, the Hessian, the
      normal-approximation draws, one likelihood pass per draw and the leave-one-out importance-sampling predictive log density) compiled
      with numba: Newton iterations with the analytic gradient and Hessian, and one pass over draws and exceedances without temporaries
      (fastmath inner loop). The v1 kernel is still timed. A check compares v2 with the v1 proxy on the same draws (synthetic samples:
      relative score difference and selected candidate). Spec 4.1 fixes only the range p = 0.90 to 0.995, so v2 is timed at the trial
      assumption (20 candidates, 1,000 draws) and at 10 candidates and 500 draws; the author fixes the grid.
  (2) Kendall function K_C of the t copula v2: the v1 bisection with the inner quadrature quantiles computed once (identical values,
      checked).
  (3) Kernels are timed in --kernel-rounds rounds; projections use the median over rounds and, as a variant, the slowest round.
  (4) Parallel throughput in --par-rounds rounds at --workers worker counts, each round with its own single-worker baseline; the RAM
      available is read before every pool, and a worker count runs only when its expected memory fits in 80 % of it. The P3 task is a
      bundle of three v2 CV selections, one six-family fit and two v2 K_C evaluations. Projections use the minimum and the median
      speed-up over the rounds; the memory rule uses the largest measured peak and the lowest RAM available.
  (5) Levers for the D19 decision applied alone to the v2 central projection, hours per sensitivity configuration, and illustrative
      combinations. No lever, grid or worker count is chosen here.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if os.path.basename(os.path.dirname(os.path.abspath(__file__))) == "code"
                else _P2 + "/code")
import p2_config as C  # noqa: E402

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"                                      # single-threaded kernels: serial unit costs per worker process

import csv  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
import ctypes  # noqa: E402
import ctypes.wintypes as wt  # noqa: E402
import platform  # noqa: E402
import argparse  # noqa: E402
import subprocess  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy import optimize, special, stats  # noqa: E402
import numba  # noqa: E402
from numba import njit  # noqa: E402

# ------------------------------------------------------------------------------------------------ constants (spec r3)
LAG_LO, LAG_HI = -3, 10                 # 3.6, 4.1: lag window
P_DEP = 0.95                            # 4.1: primary dependence threshold
R_H = 3                                 # 4.1, D17: runs declustering of H
HALF_PIT = 15                           # 4.1: +-15 d day-of-year window
US_CHI = np.array([0.90, 0.95, 0.98])   # 4.2 item 5
B_NULL, B_BOOT, B_SCREEN, B_TNULL, B_PCVM, N_INJ, N_INNER = 999, 1000, 199, 199, 500, 100, 99     # D12, 4.3, 4.6
N_EFFECT, INJ_VERIFY, N_HEADLINE = 3, 10, 8                                                         # 4.3 power study, 4.5 headline rivers
CV_CANDIDATES, CV_DRAWS, M_MULT = 20, 1000, 1000                                                    # 4.1 CV thresholds; 4.5 multiplier test
G1_LIMIT_H = 48.0                                                                                    # 4.9, D19
SEED = 20260911
LABEL = "timing trial"
GL_X, GL_W = np.polynomial.legendre.leggauss(96)
KC_X, KC_W = np.polynomial.legendre.leggauss(64)                                                    # K_C nodes (v2 kernel)
CV_GRIDS = ((20, 1000), (10, 1000), (20, 500), (10, 500))    # v2 CV kernel timed at (candidates, draws); (20, 1,000) is the trial assumption
PEAK_PRIOR_GB = 0.30                                         # expected peak working set per worker before one is measured (v1 trial: 298 MB)
G1FIX = "G1 fix round of 11 September 2026 (version v2)"


# ------------------------------------------------------------------------------------------------ thresholds
def col_quantile(X, p):
    """Per-column empirical p-quantile (numpy linear interpolation), NaN ignored. X days x mouths."""
    Xs = np.sort(X, axis=0)
    nv = (~np.isnan(X)).sum(axis=0)
    pos = p * (nv - 1)
    lo = np.floor(pos).astype(np.int64)
    hi = np.minimum(lo + 1, nv - 1)
    fr = pos - lo
    j = np.arange(X.shape[1])
    return Xs[lo, j] * (1 - fr) + Xs[hi, j] * fr


# ------------------------------------------------------------------------------------------------ declustering and matching (numba)
@njit(cache=False)
def runs_peaks(x, u, r, out):
    """Runs declustering: exceedances x > u separated by fewer than r non-exceedances share a cluster; NaN is a non-exceedance.
    Peak day indices into out; returns the number of clusters."""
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


@njit(cache=False)
def intervals_peaks(x, u, out, exc, gaps):
    """Intervals declustering (Ferro and Segers 2003). Returns (clusters, theta, separating inter-exceedance time)."""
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


@njit(cache=False)
def match_count(hp, hv, qp, qv, lo, hi, used):
    """One-to-one joint events (spec 4.1): H peaks in descending H; each takes the unused Q peak with t_Q - t_H in [lo, hi], smaller
    absolute lag first, then larger Q. qp ascending. Returns N_J."""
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


@njit(cache=False)
def event_chain(Q, H, uq, uh, rH, lo, hi):
    """N_J only: H runs declustering, Q intervals declustering, matching. Returns (N_J, H clusters, Q clusters) per mouth."""
    nd, nm = H.shape
    NJ = np.zeros(nm, np.int64)
    nH = np.zeros(nm, np.int64)
    nQ = np.zeros(nm, np.int64)
    hbuf = np.empty(nd, np.int64)
    qbuf = np.empty(nd, np.int64)
    exc = np.empty(nd, np.int64)
    gaps = np.empty(nd, np.int64)
    used = np.empty(nd, np.bool_)
    xh = np.empty(nd, np.float64)
    xq = np.empty(nd, np.float64)
    for m in range(nm):
        for t in range(nd):
            xh[t] = H[t, m]
            xq[t] = Q[t, m]
        kh = runs_peaks(xh, uh[m], rH, hbuf)
        kq, th, thr = intervals_peaks(xq, uq[m], qbuf, exc, gaps)
        hp = hbuf[:kh].copy()
        hv = np.empty(kh, np.float64)
        for i in range(kh):
            hv[i] = xh[hp[i]]
        qp = qbuf[:kq].copy()
        qv = np.empty(kq, np.float64)
        for i in range(kq):
            qv[i] = xq[qp[i]]
        NJ[m] = match_count(hp, hv, qp, qv, lo, hi, used)
        nH[m] = kh
        nQ[m] = kq
    return NJ, nH, nQ


@njit(cache=False)
def _winmax(x, lo, hi, out, pad, g, h):
    """out[t] = max x[t + lo .. t + hi] within the record (van Herk and Gil-Werman), NaN as -inf."""
    n = x.size
    w = hi - lo + 1
    L = n + w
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


@njit(cache=False)
def event_chain_full(Q, H, uq, uh, rH, lo, hi, month):
    """N_J per mouth plus CEP_Q|H and CEP_H|Q numerators with all-day and month-matched baselines (spec 4.2 item 4).
    Columns: N_J, H clusters, Q clusters, CEP_Q|H count, CEP_H|Q count, P_base,all(Q_win), P_base,mon(Q_win), P_base,all(H_win),
    P_base,mon(H_win). Values are discarded by the trial."""
    nd, nm = H.shape
    out = np.zeros((nm, 9), np.float64)
    hbuf = np.empty(nd, np.int64)
    qbuf = np.empty(nd, np.int64)
    exc = np.empty(nd, np.int64)
    gaps = np.empty(nd, np.int64)
    used = np.empty(nd, np.bool_)
    xh = np.empty(nd, np.float64)
    xq = np.empty(nd, np.float64)
    qwin = np.empty(nd, np.float64)
    hwin = np.empty(nd, np.float64)
    pad = np.empty(nd + hi - lo + 1, np.float64)
    g = np.empty(nd + hi - lo + 1, np.float64)
    h = np.empty(nd + hi - lo + 1, np.float64)
    for m in range(nm):
        for t in range(nd):
            xh[t] = H[t, m]
            xq[t] = Q[t, m]
        kh = runs_peaks(xh, uh[m], rH, hbuf)
        kq, th, thr = intervals_peaks(xq, uq[m], qbuf, exc, gaps)
        hp = hbuf[:kh].copy()
        hv = np.empty(kh, np.float64)
        for i in range(kh):
            hv[i] = xh[hp[i]]
        qp = qbuf[:kq].copy()
        qv = np.empty(kq, np.float64)
        for i in range(kq):
            qv[i] = xq[qp[i]]
        nj = match_count(hp, hv, qp, qv, lo, hi, used)
        _winmax(xq, lo, hi, qwin, pad, g, h)
        _winmax(xh, -hi, -lo, hwin, pad, g, h)
        exq_m = np.zeros(13)
        exh_m = np.zeros(13)
        nd_m = np.zeros(13)
        for t in range(nd):
            mo = month[t]
            nd_m[mo] += 1
            if qwin[t] > uq[m]:
                exq_m[mo] += 1
            if hwin[t] > uh[m]:
                exh_m[mo] += 1
        wH = np.zeros(13)
        wQ = np.zeros(13)
        cqh = 0
        for i in range(kh):
            wH[month[hp[i]]] += 1
            if qwin[hp[i]] > uq[m]:
                cqh += 1
        chq = 0
        for i in range(kq):
            wQ[month[qp[i]]] += 1
            if hwin[qp[i]] > uh[m]:
                chq += 1
        pq_mon = 0.0
        ph_mon = 0.0
        for mo in range(1, 13):
            if nd_m[mo] > 0:
                if kh > 0:
                    pq_mon += (wH[mo] / kh) * exq_m[mo] / nd_m[mo]
                if kq > 0:
                    ph_mon += (wQ[mo] / kq) * exh_m[mo] / nd_m[mo]
        out[m, 0] = nj
        out[m, 1] = kh
        out[m, 2] = kq
        out[m, 3] = cqh
        out[m, 4] = chq
        out[m, 5] = exq_m.sum() / nd
        out[m, 6] = pq_mon
        out[m, 7] = exh_m.sum() / nd
        out[m, 8] = ph_mon
    return out


# ------------------------------------------------------------------------------------------------ PIT adjustment
@njit(cache=False)
def _pit_from_order(X, order, didx, half):
    """a(t) = mid-rank of x(t) among the valid values within +-half days of its day of year (all years of the series) / (n + 1).
    order: ascending argsort of each column (NaN last). Sliding sorted pool, one merge per day of year."""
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


def pit(X, didx, half=HALF_PIT):
    return _pit_from_order(X, np.argsort(X, axis=0), didx, half)


# ------------------------------------------------------------------------------------------------ vectorised lag search
def block_series(Q, H, lo, hi):
    """H 3-day block maxima on blocks starting at day 3b (b = b0..nb) and Q 3-day forward maxima on every day (numpy, all mouths)."""
    nd = H.shape[0]
    nb = (nd - 3 - hi) // 3
    while 3 * nb + hi + 2 > nd - 1:
        nb -= 1
    b0 = 1
    while 3 * b0 + lo < 0:
        b0 += 1
    s = 3 * np.arange(b0, nb + 1)
    Hn = np.where(np.isnan(H), -np.inf, H)
    h3 = np.maximum(np.maximum(Hn[s], Hn[s + 1]), Hn[s + 2])
    q3 = Q.copy()
    q3[:-2] = np.maximum(np.maximum(Q[:-2], Q[1:-1]), Q[2:])
    return np.ascontiguousarray(h3), np.ascontiguousarray(q3), b0, nb - b0 + 1


@njit(cache=False)
def _tau_from_orders(h3, ox, q3, oq, b0, lo, hi):
    """Kendall tau-b for all mouths and lags from the rank orders: pairs visited in the global Q order within the day residue class of the
    lag, discordant pairs counted with a Fenwick tree over the dense H ranks, ties handled as in scipy.stats.kendalltau."""
    nbk, nm = h3.shape
    nd = q3.shape[0]
    nl = hi - lo + 1
    tau = np.empty((nm, nl), np.float64)
    xr = np.empty(nbk, np.int64)
    sel = np.empty(nbk, np.int64)
    cls = np.empty((3, nd), np.int64)
    ncls = np.zeros(3, np.int64)
    tot = nbk * (nbk - 1) // 2
    for m in range(nm):
        r = 0
        xtie = 0
        i = 0
        while i < nbk:
            k = i
            r += 1
            v = h3[ox[i, m], m]
            while k < nbk and h3[ox[k, m], m] == v:
                xr[ox[k, m]] = r
                k += 1
            xtie += (k - i) * (k - i - 1) // 2
            i = k
        sup = r + 1
        arr = np.zeros(sup, np.int64)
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
            inserted = 0
            dis = 0
            ytie = 0
            ntie = 0
            i = 0
            while i < nc:
                v = q3[cls[c, i], m]
                k = i
                ns = 0
                while k < nc and q3[cls[c, k], m] == v:
                    s = cls[c, k] - l
                    b = s // 3 - b0
                    if s >= 3 * b0 and b < nbk:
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
                    while idx < sup:
                        arr[idx] += 1
                        idx += idx & (-idx)
                inserted += ns
                i = k
            num = tot - xtie - ytie + ntie - 2 * dis
            den = np.sqrt(float(tot - xtie)) * np.sqrt(float(tot - ytie))
            tau[m, li] = num / den if den > 0 else np.nan
    return tau


def lag_search(Q, H, lo=LAG_LO, hi=LAG_HI):
    """Vectorised lag search (spec 4.9): block series and rank orders once for all mouths, tau-b at every lag from the sorted ranks.
    Returns tau (mouths x lags), first block index b0 and the number of block pairs."""
    h3, q3, b0, nbk = block_series(Q, H, lo, hi)
    return _tau_from_orders(h3, np.argsort(h3, axis=0), q3, np.argsort(q3, axis=0), b0, lo, hi), b0, nbk


def centroid_lag(tau_adj, lo=LAG_LO, hi=LAG_HI):
    """tau-weighted centroid lag over lags with positive adjusted tau (spec 4.2), rounded for alignment; 0 where none is positive."""
    tp = np.clip(np.nan_to_num(tau_adj), 0, None)
    w = tp.sum(axis=1)
    lags = np.arange(lo, hi + 1)
    return np.where(w > 0, np.round((tp * lags).sum(axis=1) / np.maximum(w, 1e-12)), 0).astype(np.int64)


def chi_at_lag(Q, H, lag, b0, nbk, us=US_CHI):
    """chi(u) and chi-bar(u) (Coles et al. 1999) on 3-day block maxima aligned at lag[m] (numpy, all mouths)."""
    nm = H.shape[1]
    s = 3 * np.arange(b0, b0 + nbk)
    Hn = np.where(np.isnan(H), -np.inf, H)
    j = np.arange(nm)
    h3 = np.maximum(np.maximum(Hn[s], Hn[s + 1]), Hn[s + 2])
    sl = s[:, None] + lag[None, :]
    q3 = np.maximum(np.maximum(Q[sl, j], Q[sl + 1, j]), Q[sl + 2, j])
    U = np.empty_like(h3)
    V = np.empty_like(q3)
    ranks = np.arange(1, nbk + 1)[:, None] / (nbk + 1.0)
    np.put_along_axis(U, np.argsort(h3, axis=0, kind="stable"), np.broadcast_to(ranks, h3.shape), axis=0)
    np.put_along_axis(V, np.argsort(q3, axis=0, kind="stable"), np.broadcast_to(ranks, q3.shape), axis=0)
    chi = np.empty((nm, us.size))
    chib = np.empty((nm, us.size))
    for k, u in enumerate(us):
        Cn = np.mean((U <= u) & (V <= u), axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            chi[:, k] = 2 - np.log(Cn) / np.log(u)
            chib[:, k] = 2 * np.log(1 - u) / np.log(1 - 2 * u + Cn) - 1
    return chi, chib


# ------------------------------------------------------------------------------------------------ calendar and replicate indices
CUM_LEAP = np.array([0, 31, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335], np.int64)


class Calendar:
    """Window calendar: water years (1 September), day of the water year, leap-calendar day-of-year index (29 February = 59)."""

    def __init__(self, water_year, month, day):
        self.wy = np.asarray(water_year, np.int64)
        self.month = np.asarray(month, np.int64)
        self.day = np.asarray(day, np.int64)
        self.nd = self.wy.size
        self.years = np.unique(self.wy)
        self.ny = self.years.size
        self.yi = np.searchsorted(self.years, self.wy)
        assert np.all(np.diff(self.yi) >= 0)
        self.didx = CUM_LEAP[self.month - 1] + self.day - 1
        self.start = np.searchsorted(self.yi, np.arange(self.ny))
        self.length = np.diff(np.r_[self.start, self.nd])
        self.pos = np.arange(self.nd) - self.start[self.yi]
        self.lut = -np.ones((self.ny, 366), np.int64)
        self.lut[self.yi, self.didx] = np.arange(self.nd)

    def n1_index(self, rng):
        """N1 (spec 4.3): random derangement of the water years of H; 29 February copied from 28 February where the source lacks it,
        a source 29 February without a target is dropped."""
        while True:
            perm = rng.permutation(self.ny)
            if not np.any(perm == np.arange(self.ny)):
                break
        src = perm[self.yi]
        idx = self.lut[src, self.didx]
        miss = idx < 0
        if miss.any():
            idx[miss] = self.lut[src[miss], 58]
        return idx

    def n3_index(self, rng):
        """N3 (spec 4.3): one shift s drawn uniformly from the integers of [-45, -15] and [15, 45], circular within each water year."""
        s = int(rng.choice(np.r_[np.arange(-45, -14), np.arange(15, 46)]))
        return self.start[self.yi] + np.mod(self.pos - s, self.length[self.yi]), s

    def boot_index(self, rng):
        """Water-year bootstrap (spec 4.2): all water years drawn with replacement and concatenated."""
        ys = rng.integers(0, self.ny, self.ny)
        return np.concatenate([np.arange(self.start[y], self.start[y] + self.length[y]) for y in ys]), ys


# ------------------------------------------------------------------------------------------------ one replicate (values discarded)
COMPONENTS = ("index_gather", "thresholds", "event_chain", "pit_H", "pit_Q", "lag_search_raw", "lag_search_adjusted", "secondary")
COMPONENTS_NJ = ("index_gather", "thresholds", "event_chain_nj")


def _draw(kind, Q, H, cal, rng):
    if kind == "N1":
        idx = cal.n1_index(rng)
        return Q, np.ascontiguousarray(H[idx]), cal.didx, cal.month
    if kind == "N3":
        idx, _ = cal.n3_index(rng)
        return Q, np.ascontiguousarray(H[idx]), cal.didx, cal.month
    if kind == "BOOT":
        idx, _ = cal.boot_index(rng)
        return np.ascontiguousarray(Q[idx]), np.ascontiguousarray(H[idx]), cal.didx[idx], cal.month[idx]
    return Q, H, cal.didx, cal.month


def full_replicate(kind, Q, H, cal, rng):
    """One replicate of the full P2 chain (N1, N3, BOOT or OBS). Returns component seconds and the count of non-finite tau values.
    Statistic values are dropped on return."""
    t = {}
    c0 = time.perf_counter()
    Qr, Hr, dd, mo = _draw(kind, Q, H, cal, rng)
    c1 = time.perf_counter()
    t["index_gather"] = c1 - c0
    uq = col_quantile(Qr, P_DEP)
    uh = col_quantile(Hr, P_DEP)
    c2 = time.perf_counter()
    t["thresholds"] = c2 - c1
    ev = event_chain_full(Qr, Hr, uq, uh, R_H, LAG_LO, LAG_HI, mo)
    c3 = time.perf_counter()
    t["event_chain"] = c3 - c2
    aH = pit(Hr, dd)
    c4 = time.perf_counter()
    t["pit_H"] = c4 - c3
    aQ = pit(Qr, dd)
    c5 = time.perf_counter()
    t["pit_Q"] = c5 - c4
    tr, b0, nbk = lag_search(Qr, Hr)
    c6 = time.perf_counter()
    t["lag_search_raw"] = c6 - c5
    ta, _, _ = lag_search(aQ, aH)
    c7 = time.perf_counter()
    t["lag_search_adjusted"] = c7 - c6
    lc = centroid_lag(ta)
    ch1 = chi_at_lag(Qr, Hr, lc, b0, nbk)
    ch2 = chi_at_lag(aQ, aH, lc, b0, nbk)
    c8 = time.perf_counter()
    t["secondary"] = c8 - c7
    t["total"] = c8 - c0
    nonfinite = int((~np.isfinite(tr)).sum() + (~np.isfinite(ta)).sum() + (~np.isfinite(ev[:, 0])).sum())
    del ev, tr, ta, ch1, ch2, aH, aQ
    return t, nonfinite


def nj_replicate(kind, Q, H, cal, rng):
    """N_J-only replicate (inner nulls of spec 4.3): index, thresholds, declustering and matching."""
    t = {}
    c0 = time.perf_counter()
    Qr, Hr, dd, mo = _draw(kind, Q, H, cal, rng)
    c1 = time.perf_counter()
    t["index_gather"] = c1 - c0
    uq = col_quantile(Qr, P_DEP)
    uh = col_quantile(Hr, P_DEP)
    c2 = time.perf_counter()
    t["thresholds"] = c2 - c1
    nj = event_chain(Qr, Hr, uq, uh, R_H, LAG_LO, LAG_HI)
    c3 = time.perf_counter()
    t["event_chain_nj"] = c3 - c2
    t["total"] = c3 - c0
    del nj
    return t


# ------------------------------------------------------------------------------------------------ pure Python references (checks only)
def ref_runs(x, u, r):
    ex = [t for t in range(len(x)) if x[t] == x[t] and x[t] > u]
    cl = []
    for t in ex:
        if cl and t - cl[-1][-1] - 1 < r:
            cl[-1].append(t)
        else:
            cl.append([t])
    return [max(c, key=lambda t: (x[t], -t)) for c in cl]


def ref_intervals(x, u):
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
    h3, q3, b0, nbk = block_series(Q[:, [m]], H[:, [m]], lo, hi)
    s = 3 * np.arange(b0, b0 + nbk)
    return h3[:, 0], q3[s + lag, 0]


# ------------------------------------------------------------------------------------------------ P3 kernels on SYNTHETIC samples
def synth_gumbel_copula(n, theta, rng):
    """Marshall-Olkin sample of a Gumbel copula (positive stable frailty)."""
    a = 1.0 / theta
    U = rng.uniform(0, np.pi, n)
    W = rng.exponential(1.0, n)
    S = (np.sin(a * U) / np.sin(U) ** (1 / a)) * (np.sin((1 - a) * U) / W) ** ((1 - a) / a)
    E = rng.exponential(1.0, (n, 2))
    return np.exp(-(E / S[:, None]) ** a)


def pseudo_obs(X, rng):
    """mid-ranks with random tie-breaking, divided by n + 1 (spec 4.5)"""
    n = X.shape[0]
    out = np.empty(X.shape, float)
    for j in range(X.shape[1]):
        o = np.lexsort((rng.random(n), X[:, j]))
        r = np.empty(n)
        r[o] = np.arange(1, n + 1)
        out[:, j] = r / (n + 1)
    return out


def gpd_nll(p, y):
    ls, xi = p
    s = np.exp(ls)
    z = 1 + xi * y / s
    if np.any(z <= 0):
        return 1e10
    if abs(xi) < 1e-8:
        return y.size * ls + y.sum() / s
    return y.size * ls + (1 + 1 / xi) * np.log(z).sum()


def gpd_fit(y):
    m, v = y.mean(), y.var()
    xi0 = 0.5 * (1 - m * m / v)
    s0 = max(m * (1 - xi0), 1e-3)
    r = optimize.minimize(gpd_nll, [np.log(s0), xi0], args=(y,), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=2000))
    return r.x, r.fun


def cv_threshold_select(x, probs, nsim, rng):
    """Cost proxy of the cross-validation threshold selection (Northrop et al. 2017) for one mouth and variable: for each candidate a
    GPD fit, a numerical Hessian, nsim posterior draws (normal approximation), one likelihood pass over the draws (sampling proxy) and a
    leave-one-out importance-sampling predictive log density over the candidate's exceedances. x: cluster peaks above the lowest candidate."""
    xs = np.sort(x)
    p0 = probs[0]
    scores = []
    eye = np.eye(2)
    for p in probs:
        u = np.quantile(xs, 1 - (1 - p) / (1 - p0)) if p > p0 else xs[0] - 1e-9
        y = xs[xs > u] - u
        if y.size < 10:
            scores.append(np.nan)
            continue
        th, _ = gpd_fit(y)
        eps = 1e-4
        Hm = np.empty((2, 2))
        for i in range(2):
            for j in range(2):
                ei, ej = eye[i] * eps, eye[j] * eps
                Hm[i, j] = (gpd_nll(th + ei + ej, y) - gpd_nll(th + ei - ej, y) - gpd_nll(th - ei + ej, y) + gpd_nll(th - ei - ej, y)) / (4 * eps * eps)
        try:
            L = np.linalg.cholesky(np.linalg.inv(Hm) + 1e-12 * eye)
        except np.linalg.LinAlgError:
            L = eye * 1e-3
        draws = th[None, :] + rng.standard_normal((nsim, 2)) @ L.T
        s = np.exp(draws[:, 0])[:, None]
        xi = draws[:, 1][:, None]
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            z = 1 + xi * y[None, :] / s
            _ = np.sum(np.log(np.maximum(z, 1e-300)), axis=1)
            logf = -np.log(s) - (1 + 1 / xi) * np.log(np.maximum(z, 1e-300))
            loo = -np.log(np.mean(np.exp(-np.clip(logf, -700, 700)), axis=0))
        scores.append(loo.sum() + (xs.size - y.size) * np.log(max(1 - y.size / xs.size, 1e-12)))
    return np.array(scores)


def cv_threshold_select_ref(x, probs, Z):
    """The v1 cost proxy with the standard normal draws supplied (Z: candidates x nsim x 2); reference for the v2 kernel check only."""
    xs = np.sort(x)
    p0 = probs[0]
    scores = []
    eye = np.eye(2)
    for c, p in enumerate(probs):
        u = np.quantile(xs, 1 - (1 - p) / (1 - p0)) if p > p0 else xs[0] - 1e-9
        y = xs[xs > u] - u
        if y.size < 10:
            scores.append(np.nan)
            continue
        th, _ = gpd_fit(y)
        eps = 1e-4
        Hm = np.empty((2, 2))
        for i in range(2):
            for j in range(2):
                ei, ej = eye[i] * eps, eye[j] * eps
                Hm[i, j] = (gpd_nll(th + ei + ej, y) - gpd_nll(th + ei - ej, y) - gpd_nll(th - ei + ej, y) + gpd_nll(th - ei - ej, y)) / (4 * eps * eps)
        try:
            L = np.linalg.cholesky(np.linalg.inv(Hm) + 1e-12 * eye)
        except np.linalg.LinAlgError:
            L = eye * 1e-3
        draws = th[None, :] + Z[c] @ L.T
        s = np.exp(draws[:, 0])[:, None]
        xi = draws[:, 1][:, None]
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            z = 1 + xi * y[None, :] / s
            _ = np.sum(np.log(np.maximum(z, 1e-300)), axis=1)
            logf = -np.log(s) - (1 + 1 / xi) * np.log(np.maximum(z, 1e-300))
            loo = -np.log(np.mean(np.exp(-np.clip(logf, -700, 700)), axis=0))
        scores.append(loo.sum() + (xs.size - y.size) * np.log(max(1 - y.size / xs.size, 1e-12)))
    return np.array(scores)


@njit(cache=False)
def gpd_terms(ls, xi, y, lo):
    """GPD negative log-likelihood of y[lo:] (exceedances) in (log sigma, xi) with the analytic gradient and Hessian:
    (nll, g_ls, g_xi, h_ls_ls, h_ls_xi, h_xi_xi); nll is inf where 1 + xi y / sigma <= 0; series form for |xi| < 1e-6."""
    n = y.size - lo
    s = np.exp(ls)
    A = 0.0
    B = 0.0
    Cc = 0.0
    S1 = 0.0
    S2 = 0.0
    S3 = 0.0
    for i in range(lo, y.size):
        w = y[i] / s
        z = 1.0 + xi * w
        if z <= 0.0:
            return np.inf, 0.0, 0.0, 0.0, 0.0, 0.0
        A += np.log(z)
        q = w / z
        B += q
        Cc += q * q
        S1 += w
        S2 += w * w
        S3 += w * w * w
    g0 = n - (xi + 1.0) * B
    h00 = (xi + 1.0) * (B - xi * Cc)
    h01 = -B + (xi + 1.0) * Cc
    if abs(xi) < 1e-6:
        nll = n * ls + S1 + xi * (S1 - 0.5 * S2)
        g1 = S1 - 0.5 * S2
        h11 = 2.0 * S3 / 3.0 - S2
    else:
        nll = n * ls + (1.0 + 1.0 / xi) * A
        g1 = -A / (xi * xi) + (1.0 + 1.0 / xi) * B
        h11 = 2.0 * A / (xi * xi * xi) - 2.0 * B / (xi * xi) - (1.0 + 1.0 / xi) * Cc
    return nll, g0, g1, h00, h01, h11


@njit(cache=False)
def gpd_mle_newton(y, lo, ls, xi):
    """Damped Newton maximum likelihood of the GPD in (log sigma, xi), xi kept above -0.95, gradient steps where the Hessian is not positive
    definite; returns (ls, xi, h00, h01, h11) at the optimum."""
    f, g0, g1, h00, h01, h11 = gpd_terms(ls, xi, y, lo)
    if not np.isfinite(f):
        xi = 0.1
        f, g0, g1, h00, h01, h11 = gpd_terms(ls, xi, y, lo)
    for _ in range(100):
        det = h00 * h11 - h01 * h01
        if h00 > 0.0 and det > 0.0:
            d0 = -(h11 * g0 - h01 * g1) / det
            d1 = -(-h01 * g0 + h00 * g1) / det
        else:
            d0 = -g0 / max(abs(h00), 1.0)
            d1 = -g1 / max(abs(h11), 1.0)
        step = 1.0
        moved = False
        for _k in range(40):
            nls = ls + step * d0
            nxi = xi + step * d1
            if nxi > -0.95:
                nf, a0, a1, b00, b01, b11 = gpd_terms(nls, nxi, y, lo)
                if nf < f:
                    ls, xi, f, g0, g1, h00, h01, h11 = nls, nxi, nf, a0, a1, b00, b01, b11
                    moved = True
                    break
            step *= 0.5
        if (not moved) or (abs(step * d0) < 1e-12 and abs(step * d1) < 1e-12):
            break
    return ls, xi, h00, h01, h11


@njit(cache=False, fastmath=True)
def _loo_inner(y, lo, dls, dxi, acc):
    """One posterior draw: likelihood pass (sampling proxy, shared) and accumulation of 1 / f(y_i) for the importance-sampling estimate."""
    s = np.exp(dls)
    e = 1.0 + 1.0 / dxi
    ll = 0.0
    for i in range(lo, y.size):
        z = 1.0 + dxi * y[i] / s
        lz = np.log(max(z, 1e-300))
        ll += lz
        logf = min(max(-dls - e * lz, -700.0), 700.0)
        acc[i - lo] += np.exp(-logf)
    return ll


@njit(cache=False)
def _cv_scores(xs, starts, us, Z, out):
    """numba core of the v2 CV kernel: xs sorted cluster peaks, starts[c] first index above candidate threshold us[c], Z candidates x nsim x 2."""
    n_all = xs.size
    nsim = Z.shape[1]
    for c in range(starts.size):
        lo = starts[c]
        ny = n_all - lo
        if ny < 10:
            out[c] = np.nan
            continue
        y = xs - us[c]
        m = 0.0
        v = 0.0
        for i in range(lo, n_all):
            m += y[i]
        m /= ny
        for i in range(lo, n_all):
            v += (y[i] - m) ** 2
        v /= ny
        xi0 = 0.5 * (1.0 - m * m / v)
        s0 = max(m * (1.0 - xi0), 1e-3)
        ls, xi, h00, h01, h11 = gpd_mle_newton(y, lo, np.log(s0), xi0)
        det = h00 * h11 - h01 * h01
        L00, L10, L11 = 1e-3, 0.0, 1e-3
        if det > 0.0:
            c00 = h11 / det + 1e-12
            c01 = -h01 / det
            c11 = h00 / det + 1e-12
            if c00 > 0.0:
                a = np.sqrt(c00)
                b = c01 / a
                q = c11 - b * b
                if q > 0.0:
                    L00, L10, L11 = a, b, np.sqrt(q)
        acc = np.zeros(ny)
        for d in range(nsim):
            _loo_inner(y, lo, ls + L00 * Z[c, d, 0], xi + L10 * Z[c, d, 0] + L11 * Z[c, d, 1], acc)
        sc = 0.0
        for i in range(ny):
            sc += -np.log(acc[i] / nsim)
        out[c] = sc + (n_all - ny) * np.log(max(1.0 - ny / n_all, 1e-12))


def cv_threshold_select_v2(x, probs, nsim, rng, Z=None):
    """v2 CV threshold kernel (G1 fix round): the steps of cv_threshold_select compiled with numba; Z may be supplied for the check."""
    xs = np.sort(np.asarray(x, np.float64))
    p0 = probs[0]
    q = np.where(probs > p0, 1 - (1 - probs) / (1 - p0), 0.0)
    us = np.where(probs > p0, np.quantile(xs, q), xs[0] - 1e-9)
    starts = np.searchsorted(xs, us, side="right").astype(np.int64)
    if Z is None:
        Z = rng.standard_normal((probs.size, nsim, 2))
    out = np.empty(probs.size)
    _cv_scores(xs, starts, us.astype(np.float64), Z, out)
    return out


def ll_gumbel_point(th, u, v):
    x, y = -np.log(u), -np.log(v)
    A = (x ** th + y ** th) ** (1 / th)
    return -A + (th - 1) * (np.log(x) + np.log(y)) + np.log(A + th - 1) - (2 - 1 / th) * np.log(x ** th + y ** th) + x + y


def ll_clayton(th, u, v):
    return np.sum(np.log1p(th) - (1 + th) * (np.log(u) + np.log(v)) - (2 + 1 / th) * np.log(u ** -th + v ** -th - 1))


def ll_frank(th, u, v):
    e = np.expm1(-th)
    return np.sum(np.log(np.abs(-th * e * np.exp(-th * (u + v)))) - 2 * np.log(np.abs(e + np.expm1(-th * u) * np.expm1(-th * v))))


def ll_gauss(r, x, y):
    return np.sum(-0.5 * np.log(1 - r * r) - (r * r * (x * x + y * y) - 2 * r * x * y) / (2 * (1 - r * r)))


def ll_t(r, nu, u, v):
    x = special.stdtrit(nu, u)
    y = special.stdtrit(nu, v)
    q = (x * x + y * y - 2 * r * x * y) / (1 - r * r)
    lc = special.gammaln((nu + 2) / 2) + special.gammaln(nu / 2) - 2 * special.gammaln((nu + 1) / 2) - 0.5 * np.log(1 - r * r)
    return np.sum(lc - (nu + 2) / 2 * np.log1p(q / nu) + (nu + 1) / 2 * (np.log1p(x * x / nu) + np.log1p(y * y / nu)))


def fit_families(U):
    """Maximum pseudo-likelihood fits of independence, Gumbel, survival Clayton, Frank, Gaussian and Student t (spec 4.5); AIC."""
    u, v = U[:, 0], U[:, 1]
    aic = {"independence": 0.0}
    aic["gumbel"] = 2 + 2 * optimize.minimize_scalar(lambda t: -np.sum(ll_gumbel_point(t, u, v)), bounds=(1.0001, 20), method="bounded").fun
    aic["survival_clayton"] = 2 + 2 * optimize.minimize_scalar(lambda t: -ll_clayton(t, 1 - u, 1 - v), bounds=(1e-4, 30), method="bounded").fun
    aic["frank"] = 2 + 2 * optimize.minimize_scalar(lambda t: -ll_frank(t, u, v), bounds=(1e-4, 40), method="bounded").fun
    x, y = special.ndtri(u), special.ndtri(v)
    aic["gaussian"] = 2 + 2 * optimize.minimize_scalar(lambda t: -ll_gauss(t, x, y), bounds=(-0.98, 0.98), method="bounded").fun
    rt = optimize.minimize(lambda p: -ll_t(np.tanh(p[0]), 2 + np.exp(p[1]), u, v), [np.arctanh(0.2), np.log(8.0)], method="Nelder-Mead",
                           options=dict(xatol=1e-4, fatol=1e-6, maxiter=400))
    aic["student_t"] = 4 + 2 * rt.fun
    return aic, (float(np.tanh(rt.x[0])), float(2 + np.exp(rt.x[1])))


def t_joint_survival(u, v, r, nu):
    """P(U > u, V > v) under the t copula by deterministic Gauss-Legendre quadrature (96 nodes) of the conditional t (spec 4.5)."""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    w = u[:, None] + (1 - u[:, None]) * (GL_X[None, :] + 1) / 2
    s = special.stdtrit(nu, w)
    y = special.stdtrit(nu, v)[:, None]
    z = (y - r * s) / np.sqrt((1 - r * r) * (nu + s * s) / (nu + 1))
    return (1 - u) / 2 * (special.stdtr(nu + 1, -z) * GL_W[None, :]).sum(axis=1)


def t_cdf(u, v, r, nu):
    return np.asarray(u, float) + np.asarray(v, float) - 1 + t_joint_survival(u, v, r, nu)


def kendall_KC_t(t0, r, nu, nodes=64, iters=40):
    """Kendall distribution function K_C(t0) = t0 + integral over (t0, 1) of dC/du at C(u, v) = t0 (vectorised bisection)."""
    x, wts = np.polynomial.legendre.leggauss(nodes)
    uu = t0 + (1 - t0) * (x + 1) / 2
    lo = np.full(nodes, t0)
    hi = np.ones(nodes)
    for _ in range(iters):
        mid = (lo + hi) / 2
        big = t_cdf(uu, mid, r, nu) > t0
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    vt = (lo + hi) / 2
    xs = special.stdtrit(nu, uu)
    ys = special.stdtrit(nu, vt)
    dcu = special.stdtr(nu + 1, (ys - r * xs) / np.sqrt((1 - r * r) * (nu + xs * xs) / (nu + 1)))
    return float(t0 + (1 - t0) / 2 * np.sum(wts * dcu))


def kendall_KC_t_v2(t0, r, nu, iters=40):
    """K_C of the t copula with the v1 bisection (64 nodes, 40 steps); the quantiles of the inner 96-node quadrature are computed once
    instead of in every bisection step (G1 fix round; identical arithmetic)."""
    uu = t0 + (1 - t0) * (KC_X + 1) / 2
    W = uu[:, None] + (1 - uu[:, None]) * (GL_X[None, :] + 1) / 2
    S = special.stdtrit(nu, W)
    rS = r * S
    den = np.sqrt((1 - r * r) * (nu + S * S) / (nu + 1))
    half = (1 - uu) / 2
    lo = np.full(uu.size, t0)
    hi = np.ones(uu.size)
    for _ in range(iters):
        mid = (lo + hi) / 2
        y = special.stdtrit(nu, mid)[:, None]
        cdf = uu + mid - 1 + half * (special.stdtr(nu + 1, -((y - rS) / den)) * GL_W[None, :]).sum(axis=1)
        big = cdf > t0
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    vt = (lo + hi) / 2
    xs = special.stdtrit(nu, uu)
    ys = special.stdtrit(nu, vt)
    dcu = special.stdtr(nu + 1, (ys - r * xs) / np.sqrt((1 - r * r) * (nu + xs * xs) / (nu + 1)))
    return float(t0 + (1 - t0) / 2 * np.sum(KC_W * dcu))


def multiplier_cvm_gumbel(U, th, M, rng):
    """Multiplier Cramér-von Mises test (Kojadinovic et al. 2011) for a one-parameter family (Gumbel shown); returns an approximate p."""
    u, v = U[:, 0], U[:, 1]
    n = u.size

    def Cg(t, a, b):
        return np.exp(-((-np.log(a)) ** t + (-np.log(b)) ** t) ** (1 / t))
    B1 = ((u[None, :] <= u[:, None]) & (v[None, :] <= v[:, None])).astype(float)
    Sn = np.sum((B1.mean(axis=1) - Cg(th, u, v)) ** 2)
    h = 1e-5
    C1 = (Cg(th, np.minimum(u + h, 1 - 1e-12), v) - Cg(th, u - h, v)) / (2 * h)
    C2 = (Cg(th, u, np.minimum(v + h, 1 - 1e-12)) - Cg(th, u, v - h)) / (2 * h)
    Cth = (Cg(th + h, u, v) - Cg(th - h, u, v)) / (2 * h)
    D = B1 - C1[:, None] * (u[None, :] <= u[:, None]) - C2[:, None] * (v[None, :] <= v[:, None])
    score = (ll_gumbel_point(th + h, u, v) - ll_gumbel_point(th - h, u, v)) / (2 * h)
    J = score / np.mean(score ** 2)
    Z = rng.standard_normal((M, n))
    G = (Z @ D.T) / np.sqrt(n) - np.outer(Z @ J / np.sqrt(n), Cth)
    return (np.sum(np.sum(G * G, axis=1) / n >= Sn) + 0.5) / (M + 1)


def parametric_cvm_replicate_t(n, r, nu, rng):
    """One parametric bootstrap replicate (Genest et al. 2009) for the t family: simulate, pseudo-observations, refit, S_n."""
    g = rng.chisquare(nu, n) / nu
    Zs = rng.multivariate_normal([0, 0], [[1, r], [r, 1]], n) / np.sqrt(g)[:, None]
    U = pseudo_obs(stats.t.cdf(Zs, nu), rng)
    rt = optimize.minimize(lambda p: -ll_t(np.tanh(p[0]), 2 + np.exp(p[1]), U[:, 0], U[:, 1]), [np.arctanh(r), np.log(nu - 2)],
                           method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=400))
    Cn = np.mean((U[None, :, 0] <= U[:, None, 0]) & (U[None, :, 1] <= U[:, None, 1]), axis=1)
    return np.sum((Cn - t_cdf(U[:, 0], U[:, 1], np.tanh(rt.x[0]), 2 + np.exp(rt.x[1]))) ** 2)


def eta_ledford_tawn(U, q=0.9, nprof=20):
    """Ledford and Tawn eta: GPD on T = min of unit Fréchet margins above its q quantile, with a profile likelihood grid."""
    T = (-1 / np.log(U)).min(axis=1)
    u = np.quantile(T, q)
    y = T[T > u] - u
    (ls, xi), _ = gpd_fit(y)
    prof = [optimize.minimize_scalar(lambda s: gpd_nll([s, e], y), bounds=(ls - 5, ls + 5), method="bounded").fun
            for e in np.linspace(max(xi - 0.4, 0.05), xi + 0.4, nprof)]
    return xi, np.array(prof)


def heffernan_tawn_fit(U, q=0.9):
    """Heffernan and Tawn (2004) on Laplace margins: X | Y = y > u as alpha y + y^beta Z, normal pseudo-likelihood (4 parameters)."""
    L = np.where(U < 0.5, np.log(2 * U), -np.log(2 * (1 - U)))
    y, x = L[:, 1], L[:, 0]
    u = np.quantile(y, q)
    ys, xs = y[y > u], x[y > u]

    def nll(p):
        a, b, mu, ls = p
        if not (-1 < a < 1 and b < 1):
            return 1e10
        sd = ys ** b * np.exp(ls)
        return np.sum(np.log(sd) + 0.5 * ((xs - a * ys - ys ** b * mu) / sd) ** 2)
    return optimize.minimize(nll, [0.2, 0.2, 0.0, 0.0], method="Nelder-Mead", options=dict(maxiter=2000)).x


def poisson_slopes(Y, x, iters=8):
    """Vectorised Poisson IRLS slopes of annual counts Y (series x years) on centred water year x (quasi-Poisson point estimate, 4.7)."""
    X = np.stack([np.ones_like(x), x], axis=1)
    beta = np.zeros((Y.shape[0], 2))
    beta[:, 0] = np.log(np.maximum(Y.mean(axis=1), 0.1))
    for _ in range(iters):
        eta = beta @ X.T
        mu = np.exp(eta)
        z = eta + (Y - mu) / mu
        XtWX = np.einsum("sy,yi,yj->sij", mu, X, X)
        XtWz = np.einsum("sy,yi,sy->si", mu, X, z)
        beta = np.linalg.solve(XtWX, XtWz[..., None])[..., 0]
    return beta[:, 1]


# ------------------------------------------------------------------------------------------------ system helpers
class _PMC(ctypes.Structure):
    _fields_ = [("cb", wt.DWORD), ("PageFaultCount", wt.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]


class _MEM(ctypes.Structure):
    _fields_ = [("dwLength", wt.DWORD), ("dwMemoryLoad", wt.DWORD), ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong), ("ullTotalVirtual", ctypes.c_ulonglong),
                ("ullAvailVirtual", ctypes.c_ulonglong), ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]


def peak_mb():
    """peak working set of this process (MB); NaN where the Windows call is unavailable"""
    try:
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        k32.GetCurrentProcess.restype = wt.HANDLE
        k32.K32GetProcessMemoryInfo.argtypes = [wt.HANDLE, ctypes.POINTER(_PMC), wt.DWORD]
        k32.K32GetProcessMemoryInfo.restype = wt.BOOL
        c = _PMC()
        c.cb = ctypes.sizeof(_PMC)
        return c.PeakWorkingSetSize / 2 ** 20 if k32.K32GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(c), c.cb) else float("nan")
    except (OSError, AttributeError):
        return float("nan")


def ram_gb():
    """(total, available) physical memory in GB"""
    try:
        m = _MEM()
        m.dwLength = ctypes.sizeof(_MEM)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullTotalPhys / 2 ** 30, m.ullAvailPhys / 2 ** 30
    except (OSError, AttributeError):
        return float("nan"), float("nan")


def machine_info():
    info = {"platform": platform.platform(), "python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
            "numba": numba.__version__, "logical_processors": os.cpu_count()}
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as k:
            info["cpu"] = winreg.QueryValueEx(k, "ProcessorNameString")[0].strip()
    except OSError:
        info["cpu"] = platform.processor()
    try:
        out = subprocess.run(["powershell", "-NoProfile", "-Command", "(Get-CimInstance Win32_Processor | Measure-Object -Property NumberOfCores -Sum).Sum"],
                             capture_output=True, text=True, timeout=30)
        info["physical_cores"] = int(out.stdout.strip())
    except (OSError, ValueError, subprocess.SubprocessError):
        info["physical_cores"] = None
    tot, avail = ram_gb()
    info["ram_total_gb"] = round(tot, 2)
    info["ram_available_gb_at_start"] = round(avail, 2)
    return info


def file_info(p):
    st = os.stat(p)
    return {"path": p, "bytes": st.st_size, "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime))}


def load_config(npz, level_key, q_key, window_key, set_key="set_a_pre_g1", mouth_mask=None):
    """days x mouths float64 arrays of Q and the water level for one configuration, with its calendar"""
    w = npz[window_key]
    mk = npz[set_key].copy() if mouth_mask is None else mouth_mask
    Q = np.ascontiguousarray(npz[q_key][w][:, mk].astype(np.float64))
    H = np.ascontiguousarray(npz[level_key][w][:, mk].astype(np.float64))
    return Q, H, Calendar(npz["water_year"][w], npz["month"][w], npz["day"][w])


# ------------------------------------------------------------------------------------------------ parallel worker (module level for spawn)
_W = {}


def _worker_init(npz_path, n_cv, n_cop):
    z = np.load(npz_path, allow_pickle=True)
    Q, H, cal = load_config(z, "S_p1", "Q_merra2", "w1")
    rk = np.random.default_rng(7)
    _W.update(Q=Q, H=H, cal=cal, n_cv=n_cv, U=pseudo_obs(synth_gumbel_copula(n_cop, 1.3, rk), rk), probs=np.linspace(0.90, 0.995, CV_CANDIDATES))
    full_replicate("N1", Q, H, cal, np.random.default_rng(1))                        # warm-up (compilation), not timed
    _p3_bundle(np.random.default_rng(2))


def _p3_bundle(rng):
    """P3 parallel task (v2): three CV threshold selections with the v2 kernel (Q, TWLd and S), one six-family fit, two v2 K_C evaluations."""
    with np.errstate(all="ignore"):
        for _ in range(3):
            cv_threshold_select_v2(stats.genpareto.rvs(0.1, scale=1.0, size=_W["n_cv"], random_state=rng), _W["probs"], CV_DRAWS, rng)
        _, (r, nu) = fit_families(_W["U"])
        kendall_KC_t_v2(0.9, r, nu)
        kendall_KC_t_v2(0.95, r, nu)


def _worker_task(args):
    kind, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.perf_counter()
    if kind == "p2":
        full_replicate("N1", _W["Q"], _W["H"], _W["cal"], rng)
    else:
        _p3_bundle(rng)
    return time.perf_counter() - t0, peak_mb()


def _worker_ping(_):
    time.sleep(0.3)
    return os.getpid()


# ------------------------------------------------------------------------------------------------ projection model
def units_from_summary(mean, drop=()):
    """replicate unit costs (s) from mean component times; components in drop are left out (share analysis)"""
    def tot(kind):
        return sum(mean[(kind, c)] for c in COMPONENTS if c not in drop)
    u = {"full_N1": tot("N1"), "full_N3": tot("N3"), "full_BOOT": tot("BOOT"),
         "nj_N1": sum(mean[("NJ_N1", c)] for c in COMPONENTS_NJ), "nj_N3": sum(mean[("NJ_N3", c)] for c in COMPONENTS_NJ),
         "idx_N1": mean[("N1", "index_gather")], "idx_BOOT": mean[("BOOT", "index_gather")],
         "thr": np.mean([mean[(k, "thresholds")] for k in ("N1", "N3", "BOOT")]),
         "chain": np.mean([mean[(k, "event_chain")] for k in ("N1", "N3", "BOOT")]),
         "pit": 0.0 if "pit_H" in drop else np.mean([mean[(k, c)] for k in ("N1", "N3", "BOOT") for c in ("pit_H", "pit_Q")]),
         "lag_adj": 0.0 if "lag_search_adjusted" in drop else np.mean([mean[(k, "lag_search_adjusted")] for k in ("N1", "N3", "BOOT")])}
    return u


def build_items(u, k, sz, cv_factor=1.0, kc_factor=1.0):
    """Projection line items. Each: phase, item, spec, unit text, ptype (parallel class), scale, and per scenario (count, unit seconds)."""
    M = 59.0
    sW2 = sz["days_w2"] / sz["days_w1"]
    sG = sz["glofas_a"] / M
    samp = u["idx_N1"] + u["thr"] + u["chain"]
    samp_boot = u["idx_BOOT"] + u["thr"] + u["chain"]
    fit_cop = M * 2 * 2 * (k["fam"] + k["tjs4"])          # pairs (Q, TWLd) and (Q, S), samples S_H and S_Q
    fit_cop1 = M * 2 * (k["fam"] + k["tjs4"])             # pair (Q, TWLd) only
    kc_all = M * 2 * 2 * 2 * k["KC"] * kc_factor          # T_K at the 1-year and 2-year pairs
    cv_all = M * 3 * (k["cv"] * cv_factor + k["gpd"])     # thresholds for Q, TWLd and S
    cv_2 = M * 2 * (k["cv"] * cv_factor + k["gpd"])       # thresholds for Q and TWLd
    boot_p3 = 2 * samp_boot + cv_all + fit_cop + kc_all
    boot_p3_lo = 2 * samp_boot + cv_all + fit_cop + 0.25 * kc_all
    boot_p3_sens = samp_boot + cv_2 + fit_cop1            # screening replicate: (Q, TWLd), no T_K (materiality uses median log A_null)
    tnull = 2 * samp + fit_cop
    tnull_sens = samp + fit_cop1
    inj = u["full_BOOT"] + u["pit"] + 10 * u["lag_adj"] / 14
    screen3 = u["full_N1"] + u["full_N3"] + u["full_BOOT"]
    rerun3 = (B_NULL - B_SCREEN) * (u["full_N1"] + u["full_N3"]) + (B_BOOT - B_SCREEN) * u["full_BOOT"]
    I = []

    def add(phase, item, spec, unit, ptype, scale, lo, c, hi):
        I.append(dict(phase=phase, item=item, spec=spec, unit=unit, ptype=ptype, scale=scale, lo=lo, c=c, hi=hi))

    same = lambda n, s: ((n, s), (n, s), (n, s))  # noqa: E731
    # ---- P2
    add("P2", "observed statistics, primary configuration", "4.1, 4.2", "full chain on the observed series", "p2", 1.0, *same(1, u["full_BOOT"]))
    add("P2", "N1 null, primary (B = 999)", "4.3, D12", "full replicate N1", "p2", 1.0, *same(B_NULL, u["full_N1"]))
    add("P2", "N3 null, primary (B = 999)", "4.3, D12", "full replicate N3", "p2", 1.0, *same(B_NULL, u["full_N3"]))
    add("P2", "water-year bootstrap, primary (B = 1,000)", "4.2, D12", "full replicate BOOT", "p2", 1.0, *same(B_BOOT, u["full_BOOT"]))
    add("P2", "inner N1 null for headline pooled E (99 per bootstrap replicate)", "4.3", "N_J-only replicate N1 (upper: full)", "p2", 1.0,
        (B_BOOT * N_INNER, u["nj_N1"]), (B_BOOT * N_INNER, u["nj_N1"]), (B_BOOT * N_INNER, u["full_N1"]))
    add("P2", "inner N3 null for headline E_storm (99 per bootstrap replicate)", "4.3, H1s", "N_J-only replicate N3 (upper: full)", "p2", 1.0,
        (0, u["nj_N3"]), (B_BOOT * N_INNER, u["nj_N3"]), (B_BOOT * N_INNER, u["full_N3"]))
    add("P2", "N2 null sensitivity (B = 199)", "4.3, 4.9", "full replicate (N1 cost)", "p2", 1.0, *same(B_SCREEN, u["full_N1"]))
    add("P2", "N3b null sensitivity (B = 199)", "4.3, 4.9", "full replicate (N3 cost)", "p2", 1.0, *same(B_SCREEN, u["full_N3"]))
    members = (("MERRA-2 W2", sW2, (199, 199, 999), (199, 199, 999), (199, 199, 1000)),
               ("ERA5 W2", sW2, (199, 999, 999), (199, 199, 999), (199, 1000, 1000)),
               ("GloFAS v4 W1 (34 paired set-A mouths)", sG, (999, 999, 999), (0, 199, 999), (199, 1000, 1000)),
               ("GloFAS v4 W2 (34 paired set-A mouths)", sG * sW2, (199, 999, 999), (0, 199, 999), (199, 1000, 1000)))
    for name, s, n1, n3, bt in members:
        add("P2", "member and window %s: N1" % name, "4.8, D4, H5a", "full replicate N1", "p2", s, (n1[0], u["full_N1"]), (n1[1], u["full_N1"]), (n1[2], u["full_N1"]))
        add("P2", "member and window %s: N3" % name, "4.8, D4", "full replicate N3", "p2", s, (n3[0], u["full_N3"]), (n3[1], u["full_N3"]), (n3[2], u["full_N3"]))
        add("P2", "member and window %s: bootstrap" % name, "4.8, D4, H5a", "full replicate BOOT", "p2", s, (bt[0], u["full_BOOT"]), (bt[1], u["full_BOOT"]), (bt[2], u["full_BOOT"]))
    sens = (("calendar-year resampling", 1.0), ("station P2", 1.0), ("station P3", 1.0), ("TWLd for dependence", 1.0), ("ST plain tide", 1.0),
            ("ST corrected tide", 1.0), ("skew surge (tide p99 >= 0.15 m)", sz["skew_a"] / M), ("threshold p90", 1.0), ("threshold p99", 1.0),
            ("time-varying u_Q", 1.0), ("lag window 0 d", 1.0), ("lag window -1 to +1 d", 1.0), ("lag window -3 to +3 d", 1.0),
            ("r_H 1 d", 1.0), ("r_H 5 d", 1.0), ("Q e-folding declustering", 1.0), ("joint count N_SH", 1.0), ("z-score adjustment", 1.0),
            ("station-only screen", 1.0), ("set B", sz["set_b"] / M), ("set C", sz["set_c"] / M))
    for name, s in sens:
        add("P2", "sensitivity %s: N1, N3 and bootstrap screened (B = 199 each)" % name, "4.8, 4.9", "one N1 + one N3 + one BOOT replicate", "p2", s,
            *same(B_SCREEN, screen3))
    ssum = sum(s for _, s in sens)
    add("P2", "reruns of screened P2 sensitivities at B = 999 and 1,000", "4.9", "800 N1 + 800 N3 + 801 BOOT per sensitivity (mouth-weighted share)",
        "p2", 1.0, (0.0, rerun3), (0.2 * ssum, rerun3), (1.0 * ssum, rerun3))
    add("P2", "H4a paired bootstrap of TWLd at B = 1,000 (beyond screening)", "1 H4a", "full replicate BOOT", "p2", 1.0, *same(B_BOOT - B_SCREEN, u["full_BOOT"]))
    for name, s in (("MERRA-2 W1", 1.0), ("MERRA-2 W2", sW2), ("ERA5 W2", sW2)):
        add("P2", "power study injections %s (100 per effect size, 3 effect sizes)" % name, "4.3", "injection + full chain", "p2", s,
            *same(N_INJ * N_EFFECT, inj))
    add("P2", "power study verification with full N1 nulls (10 injections per effect size)", "4.3", "full replicate N1 (lower: N_J only)", "p2", 1.0,
        (INJ_VERIFY * N_EFFECT * B_NULL, u["nj_N1"]), (INJ_VERIFY * N_EFFECT * B_NULL, u["full_N1"]),
        (INJ_VERIFY * N_EFFECT * B_NULL * (1 + 2 * sW2), u["full_N1"]))
    add("P2", "local p, Benjamini-Hochberg and field tests from null ensembles", "4.3", "ranks of a 999 x 59 ensemble", "p2", 1.0, *same(1000, k["rank_ens"]))
    add("P2", "trend tests with water-year permutations (4.7)", "4.7", "Poisson IRLS on 58,941 series x 43 years", "p2", 1.0, *same(12, k["poisson"]))
    # ---- P3
    add("P3", "observed marginals: CV thresholds, GPD profile likelihood, GEV check", "4.1, 4.4", "59 x 3 variables x (CV + 80 GPD fits)", "p3", 1.0,
        *same(1, M * 3 * (k["cv"] * cv_factor + 80 * k["gpd"])))
    add("P3", "copula admissibility: N1 null of sample tau (B = 999)", "4.5", "sample chain + 236 small Kendall tau", "p2", 1.0,
        *same(B_NULL, samp + M * 2 * 2 * k["tau_small"]))
    add("P3", "observed copula fits, tail class and multiplier goodness of fit", "4.5", "236 samples x (6 families + eta + 2 multiplier tests)", "p3", 1.0,
        *same(1, M * 2 * 2 * (k["fam"] + k["eta"] + 2 * k["mcvm"])))
    add("P3", "parametric bootstrap Cramér-von Mises at 8 headline rivers (B = 500)", "4.5, D12", "one replicate (t family)", "p3", 1.0,
        *same(N_HEADLINE * 2 * 2 * B_PCVM, k["pcvm"]))
    add("P3", "T_AND,null median from 199 N1 replicates", "4.6, D12", "2 sample chains + 236 family fits and T evaluations", "p3", 1.0,
        *same(B_TNULL, tnull))
    add("P3", "water-year bootstrap of T and A bands (B = 1,000)", "4.6, D12", "2 sample chains + 177 CV selections + 236 fits + 472 K_C", "p3", 1.0,
        (B_BOOT, boot_p3_lo), (B_BOOT, boot_p3), (B_BOOT, boot_p3))
    add("P3", "Heffernan and Tawn at 8 headline rivers (observed + 1,000 bootstrap)", "4.5", "one fit", "p3", 1.0, *same(1001 * N_HEADLINE * 2, k["ht"]))
    add("P3", "isolines at 8 headline rivers (10,000 grid points, 4 levels, 2 samples)", "4.6", "t joint survival on 10,000 points", "p3", 1.0,
        *same(N_HEADLINE * 2 * 4, k["iso"]))
    sens3 = (("MERRA-2 W2", sW2), ("ERA5 W2", sW2), ("GloFAS v4 W1", sG), ("calendar-year resampling", 1.0), ("station P2", 1.0),
             ("station P3", 1.0), ("ST plain tide", 1.0), ("ST corrected tide", 1.0), ("skew surge", sz["skew_a"] / M),
             ("TWLd plus monthly mean sea level", 1.0), ("threshold p90", 1.0), ("threshold p99", 1.0), ("time-varying u_Q", 1.0),
             ("lag window 0 d", 1.0), ("lag window -1 to +1 d", 1.0), ("lag window -3 to +3 d", 1.0), ("r_H 1 d", 1.0), ("r_H 5 d", 1.0),
             ("Q e-folding declustering", 1.0), ("station-only screen", 1.0), ("set B", sz["set_b"] / M), ("set C", sz["set_c"] / M))
    for name, s in sens3:
        add("P3", "sensitivity %s: bootstrap and T_AND,null screened (B = 199 each)" % name, "4.8, 4.9",
            "one bootstrap + one T_AND,null replicate for (Q, TWLd) without T_K (upper: both pairs with T_K)",
            "p3", s, (B_SCREEN, boot_p3_sens + tnull_sens), (B_SCREEN, boot_p3_sens + tnull_sens), (B_SCREEN, boot_p3 + tnull))
    for name in ("tail-dependent families only", "tail-independent families only"):
        add("P3", "copula sensitivity %s (refits on stored samples)" % name, "4.8", "118 family fits and T evaluations (upper: 236)", "p3", 1.0,
            (2 * B_SCREEN, fit_cop1), (2 * B_SCREEN, fit_cop1), (2 * B_SCREEN, fit_cop))
    s3sum = sum(s for _, s in sens3)
    add("P3", "reruns of screened P3 sensitivities at B = 1,000", "4.9", "801 bootstrap replicates per sensitivity (share; upper: both pairs with T_K)",
        "p3", 1.0, (0.0, (B_BOOT - B_SCREEN) * boot_p3_sens), (0.2 * s3sum, (B_BOOT - B_SCREEN) * boot_p3_sens),
        (1.0 * s3sum, (B_BOOT - B_SCREEN) * boot_p3))
    for it in I:
        for sc in ("lo", "c", "hi"):
            n, s = it[sc]
            it["h_" + sc] = n * s * it["scale"] / 3600.0
    return I


def totals(items, speed=None):
    """hours per phase and scenario; speed maps ptype to a speed-up factor (parallel projection)"""
    out = {}
    for sc in ("lo", "c", "hi"):
        for ph in ("P2", "P3"):
            out[(ph, sc)] = sum(it["h_" + sc] / (speed[it["ptype"]] if speed else 1.0) for it in items if it["phase"] == ph)
        out[("P2+P3", sc)] = out[("P2", sc)] + out[("P3", sc)]
    return out


def recalc(it):
    """hours of a projection item from its (count, unit seconds) per scenario and its scale"""
    for sc in ("lo", "c", "hi"):
        n, s = it[sc]
        it["h_" + sc] = n * s * it["scale"] / 3600.0
    return it


LEVERS = {
    "p2_secondary_b199": "P2: secondary statistics (adjusted tau, chi, chi-bar, CEP and LMF, lags) at B = 199, while T = N_J(0.95) keeps B = 999 and "
                         "1,000 through N_J-only replicates (primary nulls and bootstrap, member and window runs at full B, reruns)",
    "p3_qs_b199": "P3: the (Q, S) pair of the primary water-year bootstrap at B = 199 (A for (Q, S) is reported beside (Q, TWLd), D3); (Q, TWLd) keeps "
                  "B = 1,000",
    "p3_tk_b199": "P3: the Kendall return period T_K in 199 of the primary bootstrap replicates (T_AND, T_OR, AEP and A keep B = 1,000)",
    "no_reruns": "P2 and P3: no reruns of screened sensitivities at full B (the lower-scenario assumption; the central scenario reruns 20 %)",
}


def apply_levers(items, levers, u, k):
    """Copy of the projection items with levers (keys of LEVERS) applied to the central scenario; a changed item carries its central value in all
    three scenarios. The key "_identity" routes the P3 bootstrap through the lever formula at full replicate counts (model check)."""
    M = 59.0
    nj_boot = u["nj_N1"] - u["idx_N1"] + u["idx_BOOT"]
    nj = {"N1": u["nj_N1"], "N3": u["nj_N3"], "BOOT": nj_boot, "bootstrap": nj_boot}
    full = {"N1": u["full_N1"], "N3": u["full_N3"], "BOOT": u["full_BOOT"], "bootstrap": u["full_BOOT"]}
    samp_boot = u["idx_BOOT"] + u["thr"] + u["chain"]
    cv1 = M * (k["cv"] + k["gpd"])                    # threshold selection for one variable at all mouths
    fit1 = M * 2 * (k["fam"] + k["tjs4"])             # one pair: six families on S_H and S_Q
    kc_pair = M * 2 * 2 * k["KC"]                     # one pair: T_K at the 1-year and 2-year pairs, two samples
    lv = set(levers)
    out = []
    for it0 in items:
        it = dict(it0)
        name = it["item"]
        n, s = it["c"]
        new = None
        if "p2_secondary_b199" in lv and it["phase"] == "P2":
            kind = None
            if name.startswith("N1 null, primary"):
                kind = "N1"
            elif name.startswith("N3 null, primary"):
                kind = "N3"
            elif name.startswith("water-year bootstrap, primary"):
                kind = "BOOT"
            elif name.startswith("member and window"):
                kind = name.rsplit(": ", 1)[1]
            if kind in nj and n > B_SCREEN:
                new = (1.0, n * nj[kind] + B_SCREEN * full[kind], "N_J-only replicates at B = %d plus the full chain at B = %d (lever)" % (n, B_SCREEN))
            if name.startswith("reruns of screened P2"):
                new = (n, (B_NULL - B_SCREEN) * (u["nj_N1"] + u["nj_N3"]) + (B_BOOT - B_SCREEN) * nj_boot, "N_J-only reruns (lever)")
        if it["phase"] == "P3" and name.startswith("water-year bootstrap of T and A bands") and ({"p3_qs_b199", "p3_tk_b199", "_identity"} & lv):
            b_qs = B_SCREEN if "p3_qs_b199" in lv else B_BOOT
            b_tk = B_SCREEN if "p3_tk_b199" in lv else B_BOOT
            units = (B_BOOT * (samp_boot + 2 * cv1 + fit1) + b_qs * (samp_boot + cv1 + fit1) + min(B_BOOT, b_tk) * kc_pair + min(b_qs, b_tk) * kc_pair)
            new = (1.0, units, "(Q, TWLd) at B = 1,000; (Q, S) at B = %d; T_K at B = %d (lever model)" % (b_qs, b_tk))
        if "no_reruns" in lv and name.startswith("reruns of screened"):
            new = (0.0, new[1] if new else s, "no reruns (lever)")
        if new:
            it["lo"] = it["c"] = it["hi"] = (new[0], new[1])
            it["unit"] = new[2]
            recalc(it)
        out.append(it)
    return out


# ------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t75_trial")
    ap.add_argument("--reps", type=int, default=10, help="replicates per kind in the timed trial (spec 4.9: 10)")
    ap.add_argument("--kernel-rounds", type=int, default=3, help="rounds of the synthetic kernel timings (G1 fix round)")
    ap.add_argument("--workers", default="2,3,4,5,6", help="worker counts for the repeated parallel throughput trial; a count whose expected "
                    "memory exceeds 80 %% of the RAM available at that moment is skipped and recorded")
    ap.add_argument("--par-rounds", type=int, default=3, help="repeated rounds of the parallel throughput trial")
    ap.add_argument("--par-tasks", type=int, default=6, help="P2 tasks per worker per round (P3 bundles: three times this)")
    ap.add_argument("--skip-parallel", action="store_true")
    A = ap.parse_args()

    if A.trial:
        outdir = C.SCRATCH + "/t75_trial"
        os.makedirs(outdir, exist_ok=True)
        out_log, out_csv, run_log = outdir + "/p2_compute_trial_v2.log", outdir + "/p2_compute_trial_v2.csv", outdir + "/75_p2_compute_trial.log"
    else:
        out_log = C.OUTPUTS.get("COMPUTE_TRIAL_LOG_V2", C.LOGS + "/p2_compute_trial_v2.log")
        out_csv = C.OUTPUTS.get("COMPUTE_TRIAL_V2", C.TABLES + "/p2_compute_trial_v2.csv")
        run_log = C.LOGS + "/75_p2_compute_trial.log"
    out_log = C.fresh(out_log)
    out_csv = C.fresh(out_csv)
    out_meta = os.path.splitext(out_csv)[0] + "_meta.json"
    assert not os.path.exists(out_meta), out_meta

    def log(msg):
        line = "[%s] timing trial: %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
        print(line, flush=True)
        for f in (out_log, run_log):
            with open(f, "a", encoding="utf-8") as fh:
                fh.write(line + "\n")

    rows = []

    def row(**kw):
        kw.setdefault("label", LABEL)
        rows.append(kw)

    t_start = time.time()
    log("=== start 75_p2_compute_trial v2%s (task P1d, %s; spec r3 4.9, D19, G1 criterion)" % (" (TRIAL: outputs in %s)" % outdir if A.trial else "", G1FIX))
    log("scope: every number below is a timing trial number; statistic values computed inside replicates are discarded, no dependence "
        "result, null distribution, copula or return period is stored (schedule D9)")
    try:
        from threadpoolctl import threadpool_limits
        tpl = threadpool_limits(1)
    except ImportError:
        tpl = None
    mi = machine_info()
    log("machine: %s, %s logical processors, %s physical cores, RAM %.1f GB (available %.1f GB); Python %s, numpy %s, scipy %s, numba %s" % (
        mi["cpu"], mi["logical_processors"], mi["physical_cores"], mi["ram_total_gb"], mi["ram_available_gb_at_start"], mi["python"], mi["numpy"],
        mi["scipy"], mi["numba"]))
    for kk, vv in mi.items():
        row(record_type="machine", item=kk, value=vv)

    # ---- inputs
    npz_path = C.OUTPUTS["MOUTH_SERIES"]
    tide_csv = C.OUTPUTS["TIDE_P99"]
    assert os.path.isfile(npz_path) and os.path.isfile(tide_csv)
    inputs = {"mouth_series": file_info(npz_path), "tide_p99": file_info(tide_csv)}
    for kk, vv in inputs.items():
        row(record_type="input", item=kk, value=vv["path"], note="bytes %d, mtime %s" % (vv["bytes"], vv["mtime"]))
    z = np.load(npz_path, allow_pickle=True)
    Q, H, cal = load_config(z, "S_p1", "Q_merra2", "w1")
    with open(tide_csv, encoding="utf-8") as f:
        skew_a = sum(1 for r in csv.DictReader(f) if r["row_type"] == "mouth" and r["set_a_pre_g1"] == "1" and r["tide_p99_ge_0p15m"] == "1")
    sz = dict(days_w1=int(z["w1"].sum()), days_w2=int(z["w2"].sum()), set_a=int(z["set_a_pre_g1"].sum()), set_b=int(z["set_b"].sum()),
              set_c=int(z["set_c"].sum()), glofas_a=int((z["glofas_paired"] & z["set_a_pre_g1"]).sum()), skew_a=skew_a)
    assert Q.shape == (15706, 59) and H.shape == Q.shape and cal.ny == 43 and int((cal.length == 366).sum()) == 11, (Q.shape, cal.ny)
    assert int(np.isnan(H).sum()) == 118 and int(np.isnan(Q).sum()) == 0
    assert sz == dict(days_w1=15706, days_w2=9496, set_a=59, set_b=63, set_c=77, glofas_a=34, skew_a=sz["skew_a"]), sz
    log("primary configuration: MERRA-2 Q and S at P1, set A before G1 %d mouths, W1 %s days in %d water years (%d leap), %d screened "
        "mouth-days; sizes for scaling: W2 %s days, set B %d, set C %d, GloFAS-paired set A %d, set A with tide p99 >= 0.15 m %d" % (
            Q.shape[1], "{:,}".format(Q.shape[0]), cal.ny, int((cal.length == 366).sum()), int(np.isnan(H).sum()), "{:,}".format(sz["days_w2"]),
            sz["set_b"], sz["set_c"], sz["glofas_a"], sz["skew_a"]))

    # ---- compilation (not part of the unit costs)
    c0 = time.perf_counter()
    full_replicate("OBS", Q, H, cal, np.random.default_rng(0))
    nj_replicate("N1", Q, H, cal, np.random.default_rng(0))
    compile_s = time.perf_counter() - c0
    log("numba compilation and first call: %.1f s (excluded from unit costs)" % compile_s)
    row(record_type="trial_summary", section="setup", item="numba compilation and first call", value=round(compile_s, 3), unit="s")

    # ---- checks against reference implementations (only mismatch counts and differences are reported)
    checks = []

    def check(name, ok, value, unit, detail=""):
        checks.append(dict(check=name, ok=bool(ok), value=value, unit=unit, detail=detail))
        row(record_type="check", item=name, value=value, unit=unit, note=("ok" if ok else "FAILED") + ("; " + detail if detail else ""))
        log("check %s: %s (%s %s)%s" % ("ok" if ok else "FAILED", name, value, unit, "; " + detail if detail else ""))

    uq0, uh0 = col_quantile(Q, P_DEP), col_quantile(H, P_DEP)
    d = float(max(np.abs(uh0 - np.nanquantile(H, P_DEP, axis=0)).max(), np.abs(uq0 - np.quantile(Q, P_DEP, axis=0)).max()))
    check("thresholds equal numpy nanquantile", d < 1e-12, d, "m or m3 s-1 max abs difference")
    ss = np.random.SeedSequence(SEED + 1).generate_state(4)
    mism, nser = 0, 0
    for kind, sd in (("OBS", 0), ("N1", ss[0]), ("N3", ss[1])):
        Qr, Hr, dd, mo = _draw(kind, Q, H, cal, np.random.default_rng(sd))
        uq, uh = col_quantile(Qr, P_DEP), col_quantile(Hr, P_DEP)
        NJ, nH, nQ = event_chain(Qr, Hr, uq, uh, R_H, LAG_LO, LAG_HI)
        evf = event_chain_full(Qr, Hr, uq, uh, R_H, LAG_LO, LAG_HI, mo)
        mism += int(np.sum(evf[:, 0].astype(np.int64) != NJ))
        for m in range(Qr.shape[1]):
            hp = ref_runs(Hr[:, m], uh[m], R_H)
            qp = ref_intervals(Qr[:, m], uq[m])
            mism += int(len(hp) != nH[m]) + int(len(qp) != nQ[m]) + int(ref_match(hp, Hr[:, m], qp, Qr[:, m]) != NJ[m])
            nser += 1
        del NJ, nH, nQ, evf
    check("event chain (runs, intervals, one-to-one matching) equals the pure Python reference", mism == 0, mism, "mismatches",
          "observed series, one N1 and one N3 replicate, %d mouth series, 4 quantities each" % nser)
    aH0, aQ0 = pit(H, cal.didx), pit(Q, cal.didx)
    mx, nchk = 0.0, 0
    for kind, sd in (("OBS", 0), ("BOOT", ss[2])):
        Qr, Hr, dd, mo = _draw(kind, Q, H, cal, np.random.default_rng(sd))
        aHr, aQr = (aH0, aQ0) if kind == "OBS" else (pit(Hr, dd), pit(Qr, dd))
        tr, _, _ = lag_search(Qr, Hr)
        ta, _, _ = lag_search(aQr, aHr)
        for m in range(0, 59, 4):
            for li, lag in enumerate(range(LAG_LO, LAG_HI + 1)):
                for X, Y, T in ((Qr, Hr, tr), (aQr, aHr, ta)):
                    h3, q3 = ref_blocks(X, Y, m, lag)
                    mx = max(mx, abs(float(stats.kendalltau(h3, q3).statistic) - float(T[m, li])))
                    nchk += 1
        del tr, ta
    check("vectorised Kendall tau-b equals scipy.stats.kendalltau", mx < 1e-12, mx, "max abs difference",
          "%d series: 15 mouths x 14 lags x raw and adjusted, observed and one bootstrap replicate" % nchk)
    mx, nchk = 0.0, 0
    circ = lambda a, b: np.minimum(np.abs(a - b), 366 - np.abs(a - b))  # noqa: E731
    rs = np.random.default_rng(ss[3])
    for m in (0, 17, 45):
        for X, AX in ((H, aH0), (Q, aQ0)):
            for t in rs.choice(X.shape[0], 400, replace=False):
                if np.isnan(X[t, m]):
                    mx = max(mx, 0.0 if np.isnan(AX[t, m]) else 1.0)
                    continue
                pool = X[(circ(cal.didx, cal.didx[t]) <= HALF_PIT) & ~np.isnan(X[:, m]), m]
                r = (pool < X[t, m]).sum() + ((pool == X[t, m]).sum() + 1) / 2.0
                mx = max(mx, abs(r / (pool.size + 1) - AX[t, m]))
                nchk += 1
    check("PIT equals the direct definition (mid-rank within +-15 d of the day of year)", mx < 1e-12, mx, "max abs difference",
          "%d day values at 3 mouths, S and Q" % nchk)
    evo = event_chain_full(Q, H, uq0, uh0, R_H, LAG_LO, LAG_HI, cal.month)
    m = 5
    hp = np.array(ref_runs(H[:, m], uh0[m], R_H))
    qwin = np.array([Q[max(0, t + LAG_LO):t + LAG_HI + 1, m].max() for t in range(Q.shape[0])])
    ok = int((qwin[hp] > uq0[m]).sum()) == int(evo[m, 3]) and abs(float((qwin > uq0[m]).mean()) - float(evo[m, 5])) < 1e-12
    check("CEP numerator and all-day baseline equal a direct computation (one mouth)", ok, int(not ok), "mismatches")
    h3, q3 = ref_blocks(Q, H, 9, 0)
    chi_k, _ = chi_at_lag(Q, H, np.zeros(59, np.int64), 1, h3.size)
    Uo, Vo = stats.rankdata(h3, "ordinal") / (h3.size + 1), stats.rankdata(q3, "ordinal") / (q3.size + 1)
    dchi = abs(2 - np.log(np.mean((Uo <= 0.95) & (Vo <= 0.95))) / np.log(0.95) - chi_k[9, 1])
    check("chi(0.95) equals a direct computation (one mouth)", dchi < 1e-12, float(dchi), "abs difference")
    del evo, hp, qwin, chi_k, aH0, aQ0
    rc = np.random.default_rng(SEED + 2)
    i1 = cal.n1_index(rc)
    ok1 = bool(np.all(cal.yi[i1] != cal.yi) and np.all((cal.didx[i1] == cal.didx) | ((cal.didx == 59) & (cal.didx[i1] == 58))))
    i3, s3 = cal.n3_index(rc)
    ok3 = bool(np.all(cal.yi[i3] == cal.yi) and np.array_equal(np.sort(i3), np.arange(cal.nd)) and 15 <= abs(s3) <= 45)
    ib, ys = cal.boot_index(rc)
    okb = bool(ys.size == cal.ny and ib.size == int(cal.length[ys].sum()))
    check("replicate indices: N1 derangement with the 29 February rule, N3 shift within water years, bootstrap of 43 water years",
          ok1 and ok3 and okb, int(not ok1) + int(not ok3) + int(not okb), "failures")
    # synthetic P3 kernel sanity (no this study data)
    rk = np.random.default_rng(SEED + 3)
    g = rk.chisquare(6.0, 400000) / 6.0
    Zs = rk.multivariate_normal([0, 0], [[1, 0.4], [0.4, 1]], 400000) / np.sqrt(g)[:, None]
    Um = stats.t.cdf(Zs, 6.0)
    d1 = abs(float(t_joint_survival(0.95, 0.9, 0.4, 6.0)[0]) - float(np.mean((Um[:, 0] > 0.95) & (Um[:, 1] > 0.9))))
    Cs = t_cdf(Um[:4000, 0], Um[:4000, 1], 0.4, 6.0)
    d2 = abs(kendall_KC_t(0.9, 0.4, 6.0) - float(np.mean(Cs <= 0.9)))
    check("synthetic kernels: t joint survival by quadrature against 400,000 simulated pairs", d1 < 0.002, round(d1, 5), "abs difference")
    check("synthetic kernels: K_C of the t copula against 4,000 simulated pairs", d2 < 0.02, round(d2, 5), "abs difference")
    del Um, Zs, g, Cs

    # ---- timed trial
    reps = A.reps
    seeds = np.random.SeedSequence(SEED).generate_state(5 * reps + 12)
    si = iter(seeds.tolist())
    times = {}
    nonfinite = 0
    for kind in ("N1", "N3", "BOOT"):
        for i in range(reps):
            sd = next(si)
            t, nf = full_replicate(kind, Q, H, cal, np.random.default_rng(sd))
            nonfinite += nf
            for comp, v in t.items():
                times.setdefault((kind, comp), []).append(v)
                row(record_type="trial_replicate", section="P2 chain", kind=kind, replicate=i + 1, seed=sd, component=comp, n_mouths=59,
                    n_days=15706, value=round(v, 5), unit="s")
        log("%s: %d full replicates, mean %.3f s, median %.3f s, max %.3f s per replicate (59 mouths, W1)" % (
            kind, reps, np.mean(times[(kind, "total")]), np.median(times[(kind, "total")]), np.max(times[(kind, "total")])))
    for kind in ("N1", "N3"):
        for i in range(reps):
            sd = next(si)
            t = nj_replicate(kind, Q, H, cal, np.random.default_rng(sd))
            for comp, v in t.items():
                times.setdefault(("NJ_" + kind, comp), []).append(v)
                row(record_type="trial_replicate", section="N_J-only chain", kind="NJ_" + kind, replicate=i + 1, seed=sd, component=comp,
                    n_mouths=59, n_days=15706, value=round(v, 5), unit="s")
        log("NJ_%s: %d N_J-only replicates, mean %.4f s per replicate" % (kind, reps, np.mean(times[("NJ_" + kind, "total")])))
    check("timed replicates produced finite statistics", nonfinite == 0, nonfinite, "non-finite values", "values themselves discarded")
    aHo, aQo = pit(H, cal.didx), pit(Q, cal.didx)
    lag_raw, lag_adj = [], []
    for i in range(reps):
        c0 = time.perf_counter()
        r1 = lag_search(Q, H)
        c1 = time.perf_counter()
        r2 = lag_search(aQo, aHo)
        c2 = time.perf_counter()
        lag_raw.append(c1 - c0)
        lag_adj.append(c2 - c1)
        del r1, r2
    h3a, q3a, b0a, nbka = block_series(Q, H, LAG_LO, LAG_HI)
    sb = 3 * np.arange(b0a, b0a + nbka)
    c0 = time.perf_counter()
    for m in range(59):
        for lag in range(LAG_LO, LAG_HI + 1):
            stats.kendalltau(h3a[:, m], q3a[sb + lag, m])
    unvec = time.perf_counter() - c0
    for nm_, arr in (("vectorised lag search, raw (826 tau)", lag_raw), ("vectorised lag search, adjusted (826 tau)", lag_adj)):
        row(record_type="trial_summary", section="lag search", item=nm_, value=round(float(np.mean(arr)), 5), unit="s mean", n_mouths=59,
            n_days=15706, note="%d repeats on the observed series; %d block pairs per tau" % (reps, nbka))
    row(record_type="trial_summary", section="lag search", item="unvectorised reference: scipy.stats.kendalltau loop, raw (826 tau)",
        value=round(unvec, 4), unit="s", n_mouths=59, n_days=15706, note="one pass")
    log("vectorised lag search: raw %.3f s, adjusted %.3f s per replicate (59 mouths x 14 lags, %s block pairs); scipy.stats.kendalltau loop "
        "%.2f s for the raw set alone (speed-up %.1f)" % (np.mean(lag_raw), np.mean(lag_adj), "{:,}".format(nbka), unvec, unvec / np.mean(lag_raw)))
    mean = {kc: float(np.mean(v)) for kc, v in times.items()}
    for (kind, comp), v in sorted(times.items()):
        row(record_type="trial_summary", section="P2 chain" if not kind.startswith("NJ") else "N_J-only chain", kind=kind, component=comp,
            value=round(float(np.mean(v)), 5), unit="s mean", n_mouths=59, n_days=15706,
            note="median %.5f, max %.5f, %d replicates" % (np.median(v), np.max(v), len(v)))
    for kind in ("N1", "N3", "BOOT"):
        log("%s components (mean s): %s" % (kind, ", ".join("%s %.3f" % (c, mean[(kind, c)]) for c in COMPONENTS)))

    # ---- scaling checks
    u_full = units_from_summary(mean)
    scal = []
    for name, lvl, qk, win, mask, pred in (
            ("ERA5 W2", "S_p1", "Q_era5", "w2", None, u_full["full_N1"] * sz["days_w2"] / sz["days_w1"]),
            ("TWLd at P1, W1", "TWLd_p1", "Q_merra2", "w1", None, u_full["full_N1"]),
            ("GloFAS v4 W1, 34 paired set-A mouths", "S_p1", "Q_glofas", "w1", z["set_a_pre_g1"] & z["glofas_paired"], u_full["full_N1"] * 34 / 59)):
        Qs, Hs, cals = load_config(z, lvl, qk, win, mouth_mask=mask)
        assert int(np.isnan(Qs).sum()) == 0
        tt = [full_replicate("N1", Qs, Hs, cals, np.random.default_rng(next(si)))[0]["total"] for _ in range(3)]
        ratio = float(np.mean(tt)) / pred
        scal.append(dict(config=name, mouths=Qs.shape[1], days=Qs.shape[0], measured_s=float(np.mean(tt)), predicted_s=pred, ratio=ratio))
        row(record_type="scaling_check", item=name, n_mouths=Qs.shape[1], n_days=Qs.shape[0], value=round(float(np.mean(tt)), 4), unit="s mean N1",
            note="predicted by linear mouth and day scaling %.4f s, ratio %.2f, 3 replicates" % (pred, ratio))
        log("scaling check %s (%d mouths, %s days): %.3f s per N1 replicate against %.3f s predicted (ratio %.2f)" % (
            name, Qs.shape[1], "{:,}".format(Qs.shape[0]), np.mean(tt), pred, ratio))
        del Qs, Hs

    # ---- P3 kernels on synthetic samples (G1 fix round: v2 kernels, timing in rounds)
    _, nH95, nQ95 = event_chain(Q, H, uq0, uh0, R_H, LAG_LO, LAG_HI)
    uq90, uh90 = col_quantile(Q, 0.90), col_quantile(H, 0.90)
    _, nH90, nQ90 = event_chain(Q, H, uq90, uh90, R_H, LAG_LO, LAG_HI)
    n_cop = int(max(nH95.max(), nQ95.max()))
    n_cv = int(max(nH90.max(), nQ90.max()))
    log("kernel sizes (timing inputs, marginal cluster counts only): conditional sample n = %d (largest cluster count above p95 over set A), "
        "CV sample n = %d (largest cluster count above p90)" % (n_cop, n_cv))
    rk = np.random.default_rng(SEED + 4)
    Ucop = pseudo_obs(synth_gumbel_copula(n_cop, 1.3, rk), rk)
    ygpd = stats.genpareto.rvs(0.1, scale=1.0, size=n_cop, random_state=rk)
    xcv = stats.genpareto.rvs(0.1, scale=1.0, size=n_cv, random_state=rk)
    probs = np.linspace(0.90, 0.995, CV_CANDIDATES)
    rt, nut = fit_families(Ucop)[1]
    uu = np.array([0.95, 0.98, 0.99, 0.995])
    ug = rk.uniform(0.5, 0.999, (10000, 2))
    Ens = rk.random((B_NULL, 59))
    Yp = rk.poisson(3.0, (59 * B_NULL, 43)).astype(float)
    xp = np.arange(43) - 21.0
    # v2 kernels against v1 on synthetic samples (no this study data)
    rc2 = np.random.default_rng(SEED + 5)
    worst_reg, worst_all, n_small, same_sel, nsamp = 0.0, 0.0, 0, 0, 20
    with np.errstate(all="ignore"):
        for _ in range(nsamp):
            xs_ = stats.genpareto.rvs(float(rc2.uniform(-0.1, 0.3)), scale=1.0, size=int(rc2.integers(150, n_cv + 1)), random_state=rc2)
            Zc = rc2.standard_normal((CV_CANDIDATES, CV_DRAWS, 2))
            a_ = cv_threshold_select_ref(xs_, probs, Zc)
            b_ = cv_threshold_select_v2(xs_, probs, CV_DRAWS, None, Z=Zc)
            srt = np.sort(xs_)
            q_ = np.where(probs > probs[0], 1 - (1 - probs) / (1 - probs[0]), 0.0)
            n_exc = srt.size - np.searchsorted(srt, np.where(probs > probs[0], np.quantile(srt, q_), srt[0] - 1e-9), side="right")
            okf = np.isfinite(a_) & np.isfinite(b_)
            rel_ = np.abs(a_ - b_) / np.maximum(1.0, np.abs(a_))
            reg = okf & (n_exc >= 30)
            worst_reg = max(worst_reg, float(np.max(rel_[reg])) if reg.any() else 0.0)
            worst_all = max(worst_all, float(np.max(rel_[okf])))
            n_small += int(np.sum(okf & (n_exc < 30)))
            same_sel += int(np.array_equal(np.isfinite(a_), np.isfinite(b_)) and int(np.nanargmax(a_)) == int(np.nanargmax(b_)))
    check("CV threshold kernel v2 equals the v1 cost proxy on the same draws", worst_reg < 1e-4 and same_sel == nsamp, round(worst_reg, 9),
          "max relative score difference at candidates with at least 30 exceedances",
          "%d synthetic GPD samples of 150 to %d peaks, %d candidates, %s draws; same selected candidate in %d of %d; including the %d finite "
          "candidates with fewer than 30 exceedances the maximum is %.3g (at such small candidates v1 Nelder-Mead can reach xi below -1, where the "
          "GPD likelihood is unbounded, and its numerical Hessian then touches the infeasible penalty; v2 keeps xi above -0.95)" % (
              nsamp, n_cv, CV_CANDIDATES, "{:,}".format(CV_DRAWS), same_sel, nsamp, n_small, worst_all))
    dkc = max(abs(kendall_KC_t(t_, r_, nu_) - kendall_KC_t_v2(t_, r_, nu_)) for t_, r_, nu_ in ((0.9, 0.4, 6.0), (0.5, 0.2, 3.0), (0.97, 0.7, 12.0), (0.9, rt, nut)))
    check("K_C of the t copula v2 equals v1", dkc < 1e-12, float(dkc), "max abs difference", "4 parameter sets, one from the synthetic t fit")
    kern_defs = [("gpd", "GPD maximum likelihood fit", n_cop, 15, lambda: gpd_fit(ygpd)),
                 ("cv", "CV threshold selection v1 proxy, %d candidates, %s draws" % (CV_CANDIDATES, "{:,}".format(CV_DRAWS)), n_cv, 5,
                  lambda: cv_threshold_select(xcv, probs, CV_DRAWS, rk))]
    kern_defs += [("cv2_%d_%d" % (nc, nd), "CV threshold selection v2 kernel, %d candidates, %s draws" % (nc, "{:,}".format(nd)), n_cv, 7,
                   (lambda nc=nc, nd=nd: cv_threshold_select_v2(xcv, np.linspace(0.90, 0.995, nc), nd, rk))) for nc, nd in CV_GRIDS]
    kern_defs += [("fam", "six copula families by maximum pseudo-likelihood", n_cop, 5, lambda: fit_families(Ucop)),
                  ("tjs4", "t joint survival by quadrature at 4 points", 4, 15, lambda: t_joint_survival(uu, uu, rt, nut)),
                  ("iso", "t joint survival by quadrature at 10,000 points", 10000, 3, lambda: t_joint_survival(ug[:, 0], ug[:, 1], rt, nut)),
                  ("KC", "Kendall function K_C of the t copula v1 (64 nodes, 40 bisection steps)", 64, 5, lambda: kendall_KC_t(0.9, rt, nut)),
                  ("KC2", "Kendall function K_C of the t copula v2 (quadrature quantiles computed once)", 64, 7, lambda: kendall_KC_t_v2(0.9, rt, nut)),
                  ("mcvm", "multiplier Cramér-von Mises, M = 1,000", n_cop, 5, lambda: multiplier_cvm_gumbel(Ucop, 1.3, M_MULT, rk)),
                  ("pcvm", "parametric Cramér-von Mises replicate, t family", n_cop, 5, lambda: parametric_cvm_replicate_t(n_cop, 0.4, 6.0, rk)),
                  ("eta", "Ledford and Tawn eta with profile grid", n_cop, 5, lambda: eta_ledford_tawn(Ucop)),
                  ("ht", "Heffernan and Tawn fit", n_cop, 5, lambda: heffernan_tawn_fit(Ucop)),
                  ("tau_small", "scipy.stats.kendalltau on a conditional sample", n_cop, 15, lambda: stats.kendalltau(Ucop[:, 0], Ucop[:, 1])),
                  ("rank_ens", "ranks of a 999 x 59 null ensemble (count test)", B_NULL * 59, 15, lambda: np.argsort(np.argsort(Ens, axis=0), axis=0)),
                  ("poisson", "Poisson IRLS slopes, 58,941 series x 43 years", 59 * B_NULL, 3, lambda: poisson_slopes(Yp, xp))]
    kern_r = {}
    with np.errstate(all="ignore"):
        for rd in range(A.kernel_rounds):
            for key, desc, n, nrep, fn in kern_defs:
                if rd == 0:
                    fn()
                ts = []
                for _ in range(nrep):
                    c0 = time.perf_counter()
                    fn()
                    ts.append(time.perf_counter() - c0)
                kern_r.setdefault(key, []).append(float(np.median(ts)))
                row(record_type="kernel_round", section="P3 synthetic kernel" if key not in ("rank_ens", "poisson") else "P2 synthetic kernel", item=desc,
                    component=key, round=rd + 1, n_mouths=1, n_days="", value=round(kern_r[key][-1], 6), unit="s median",
                    note="sample size %s, %d repeats, synthetic data" % (n, nrep))
            log("kernel round %d of %d (s, median of the repeats): %s" % (rd + 1, A.kernel_rounds, ", ".join("%s %.4f" % (kk, vv[-1]) for kk, vv in kern_r.items())))
    kern = {kk: float(np.median(vv)) for kk, vv in kern_r.items()}
    kern_slow = {kk: float(np.max(vv)) for kk, vv in kern_r.items()}
    for key, desc, n, nrep, fn in kern_defs:
        vv = kern_r[key]
        row(record_type="kernel", section="P3 synthetic kernel" if key not in ("rank_ens", "poisson") else "P2 synthetic kernel", item=desc, component=key,
            n_mouths=1, n_days="", value=round(kern[key], 6), unit="s median over rounds",
            note="round medians %s; slowest round %.6f s; slowest over fastest %.2f; sample size %s, %d repeats per round, synthetic data" % (
                ", ".join("%.6f" % x for x in vv), kern_slow[key], max(vv) / min(vv), n, nrep))
        log("kernel %-12s %.5f s median over %d rounds (slowest %.5f s, slowest over fastest %.2f; %s, n = %s)" % (
            key, kern[key], len(vv), kern_slow[key], max(vv) / min(vv), desc, "{:,}".format(n)))
    log("v2 kernels on this machine (medians over rounds): CV threshold selection %.1f times faster than the v1 proxy at the trial grid; K_C %.1f "
        "times faster" % (kern["cv"] / kern["cv2_20_1000"], kern["KC"] / kern["KC2"]))
    del Yp, Ens

    # ---- parallel throughput in repeated rounds (G1 fix round)
    par_rows, ram_log, par_sum = [], [], {}
    if not A.skip_parallel:
        import multiprocessing as mp
        ctx = mp.get_context("spawn")
        Ws = [int(w) for w in A.workers.split(",") if w.strip()]
        peak_gb = PEAK_PRIOR_GB
        for rd in range(A.par_rounds):
            order = [1] + Ws[rd % len(Ws):] + Ws[:rd % len(Ws)]
            base = {}
            for W in order:
                avail = ram_gb()[1]
                need = W * peak_gb
                ram_log.append(dict(round=rd + 1, workers=W, ram_available_gb=round(avail, 3), expected_memory_gb=round(need, 3)))
                if W > 1 and need > 0.8 * avail:
                    why = "expected worker memory %.2f GB exceeds 80 %% of the %.2f GB available" % (need, avail)
                    for kind in ("p2", "p3"):
                        par_rows.append(dict(round=rd + 1, workers=W, kind=kind, skipped=True, reason=why))
                        row(record_type="parallel_repeat", section="round %d" % (rd + 1), item="workers %d" % W, component=kind, round=rd + 1, workers=W,
                            value="", unit="speed-up", note="skipped: " + why)
                    log("parallel round %d, %d workers: skipped (%s)" % (rd + 1, W, why))
                    continue
                with ctx.Pool(W, initializer=_worker_init, initargs=(npz_path, n_cv, n_cop)) as pool:
                    seen = set()
                    for _ in range(200):                      # wait until every worker has finished its initialiser (compilation)
                        seen.update(pool.map(_worker_ping, range(2 * W), chunksize=1))
                        if len(seen) >= W:
                            break
                    for kind, per in (("p2", A.par_tasks), ("p3", 3 * A.par_tasks)):
                        tasks = [(kind, 100000 * (rd + 1) + 1000 * W + i) for i in range(W * per)]
                        c0 = time.perf_counter()
                        res = pool.map(_worker_task, tasks, chunksize=1)
                        wall = time.perf_counter() - c0
                        thr = len(tasks) / wall
                        if W == 1:
                            base[kind] = thr
                        spd = thr / base[kind]
                        peak = float(np.nanmax([r_[1] for r_ in res]))
                        if np.isfinite(peak):
                            peak_gb = max(peak_gb, peak / 1024)
                        after = ram_gb()[1]
                        mt = float(np.mean([r_[0] for r_ in res]))
                        par_rows.append(dict(round=rd + 1, workers=W, kind=kind, skipped=False, wall_s=wall, tasks=len(tasks), throughput=thr, speedup=spd,
                                             peak_mb=peak, mean_task_s=mt, ram_before_gb=avail, ram_after_gb=after, all_ready=len(seen) >= W))
                        row(record_type="parallel_repeat", section="round %d" % (rd + 1), item="workers %d" % W, component=kind, round=rd + 1, workers=W,
                            value=round(spd, 3), unit="speed-up", note="tasks %d, wall %.2f s, %.3f tasks per s, mean task %.3f s, peak worker working set "
                            "%.0f MB, RAM available %.2f GB before the pool and %.2f GB after the batch, all workers ready: %s" % (
                                len(tasks), wall, thr, mt, peak, avail, after, "yes" if len(seen) >= W else "no"))
                        log("parallel round %d, %s: %d workers, %d tasks in %.2f s (mean task %.3f s), speed-up %.2f, peak worker %.0f MB, RAM available "
                            "%.2f GB before the pool, %.2f GB after the batch" % (rd + 1, kind, W, len(tasks), wall, mt, spd, peak, avail, after))
        ram_min = min(x["ram_available_gb"] for x in ram_log)
        peak_max = max([p["peak_mb"] for p in par_rows if not p["skipped"] and np.isfinite(p["peak_mb"])], default=PEAK_PRIOR_GB * 1024)
        for W in sorted({p["workers"] for p in par_rows if p["workers"] > 1}):
            d = {}
            for kind in ("p2", "p3"):
                v = [p["speedup"] for p in par_rows if p["workers"] == W and p["kind"] == kind and not p["skipped"]]
                d[kind] = dict(n=len(v), min=float(min(v)) if v else float("nan"), median=float(np.median(v)) if v else float("nan"),
                               max=float(max(v)) if v else float("nan"))
            need_gb = W * peak_max / 1024
            d.update(memory_gb=need_gb, ram_min_gb=ram_min, peak_worker_mb=peak_max, fits=bool(need_gb <= 0.8 * ram_min), rounds_run=d["p2"]["n"])
            par_sum[W] = d
            row(record_type="parallel_summary", section="workers %d" % W, item="speed-up over %d rounds" % d["p2"]["n"], workers=W,
                value="P2 %.2f to %.2f (median %.2f); P3 %.2f to %.2f (median %.2f)" % (d["p2"]["min"], d["p2"]["max"], d["p2"]["median"], d["p3"]["min"],
                                                                                      d["p3"]["max"], d["p3"]["median"]), unit="speed-up",
                note="memory %.2f GB (%d x largest peak %.0f MB) against 80 %% of the lowest RAM available %.2f GB: %s" % (
                    need_gb, W, peak_max, ram_min, "fits" if d["fits"] else "does not fit"))
            log("parallel summary %d workers over %d rounds: speed-up P2 min %.2f, median %.2f, max %.2f; P3 min %.2f, median %.2f, max %.2f; memory "
                "%.2f GB against 80 %% of the lowest RAM available %.2f GB: %s" % (W, d["p2"]["n"], d["p2"]["min"], d["p2"]["median"], d["p2"]["max"],
                                                                                 d["p3"]["min"], d["p3"]["median"], d["p3"]["max"], need_gb, ram_min,
                                                                                 "fits" if d["fits"] else "does not fit"))
    else:
        ram_min = ram_gb()[1]
    ram_before = ram_min

    # ---- projection (primary: v2 kernels at the trial grid; v1 kernels for comparison)
    k_v1 = dict(kern)
    k_v2 = dict(kern, cv=kern["cv2_20_1000"], KC=kern["KC2"])
    k_v2_slow = dict(kern_slow, cv=kern_slow["cv2_20_1000"], KC=kern_slow["KC2"])
    items = build_items(u_full, k_v2, sz)
    ser = totals(items)
    for it in items:
        row(record_type="projection_item", section=it["phase"], item=it["item"], spec_reference=it["spec"], unit=it["unit"], parallel_type=it["ptype"],
            scale=float(it["scale"]), count_lower=float(it["lo"][0]), count_central=float(it["c"][0]), count_upper=float(it["hi"][0]),
            unit_seconds_lower=float(it["lo"][1]), unit_seconds_central=float(it["c"][1]), unit_seconds_upper=float(it["hi"][1]),
            hours_lower=float(it["h_lo"]), hours_central=float(it["h_c"]), hours_upper=float(it["h_hi"]), note="v2 kernels, trial grid")
    ident = totals(apply_levers(items, ("_identity",), u_full, k_v2))
    dmax = max(abs(ident[(ph, "c")] - ser[(ph, "c")]) for ph in ("P2", "P3", "P2+P3"))
    check("lever model at full replicate counts reproduces the central projection", dmax < 1e-6, float(dmax), "hours max abs difference")
    no_cv = totals(build_items(u_full, k_v2, sz, cv_factor=0.0))
    no_kc = totals(build_items(u_full, k_v2, sz, kc_factor=0.0))
    u_nolag = units_from_summary(mean, drop=("lag_search_raw", "lag_search_adjusted", "pit_H", "pit_Q"))
    no_lag = totals(build_items(u_nolag, k_v2, sz))

    def hsum(phase, prefixes):
        return sum(it["h_c"] for it in items if it["phase"] == phase and it["item"].startswith(prefixes))
    shares = {"cv_threshold_kernel_share_of_p3_central": 1 - no_cv[("P3", "c")] / ser[("P3", "c")],
              "cv_threshold_kernel_share_of_total_central": 1 - no_cv[("P2+P3", "c")] / ser[("P2+P3", "c")],
              "kendall_function_kernel_share_of_total_central": 1 - no_kc[("P2+P3", "c")] / ser[("P2+P3", "c")],
              "lag_search_and_pit_share_of_p2_central": 1 - no_lag[("P2", "c")] / ser[("P2", "c")],
              "p2_sensitivity_screening_and_reruns_share_of_p2_central": hsum("P2", ("sensitivity", "reruns")) / ser[("P2", "c")],
              "p2_power_study_share_of_p2_central": hsum("P2", ("power study",)) / ser[("P2", "c")],
              "p2_inner_nulls_share_of_p2_central": hsum("P2", ("inner",)) / ser[("P2", "c")],
              "p3_primary_bootstrap_share_of_p3_central": hsum("P3", ("water-year bootstrap",)) / ser[("P3", "c")],
              "p3_sensitivity_screening_and_reruns_share_of_p3_central": hsum("P3", ("sensitivity", "reruns", "copula sensitivity")) / ser[("P3", "c")]}
    for ph in ("P2", "P3", "P2+P3"):
        row(record_type="projection_total", section="single process, v2 kernels", item=ph, workers=1, hours_lower=round(ser[(ph, "lo")], 3),
            hours_central=round(ser[(ph, "c")], 3), hours_upper=round(ser[(ph, "hi")], 3), unit="wall hours")
        log("projection single process, v2 kernels %-6s lower %s h, central %s h, upper %s h" % (
            ph, "{:,.1f}".format(ser[(ph, "lo")]), "{:,.1f}".format(ser[(ph, "c")]), "{:,.1f}".format(ser[(ph, "hi")])))
    for kk, vv in shares.items():
        row(record_type="projection_total", section="share, v2 kernels", item=kk, value=round(vv, 4), unit="fraction of central hours")
        log("share (v2 kernels) %s: %.1f %%" % (kk, 100 * vv))
    for it in sorted(items, key=lambda x: -x["h_c"])[:10]:
        log("largest central item (single process, v2 kernels): %s h, %s: %s" % ("{:,.1f}".format(it["h_c"]), it["phase"], it["item"]))
    log("assumptions: CV threshold selection with %d candidate thresholds and %s posterior draws per mouth and variable (v2 kernel of the cost proxy "
        "of Northrop et al. 2017; spec 4.1 fixes only the range); 20 %% of the screened sensitivity cost rerun at full B in the central scenario; P3 "
        "kernels on synthetic samples; all assumptions in the meta" % (CV_CANDIDATES, "{:,}".format(CV_DRAWS)))
    variants = [("v1", "v1 kernels (first-run model: CV v1 proxy, K_C v1), medians over kernel rounds", k_v1),
                ("v2", "v2 kernels, trial grid (20 candidates, 1,000 draws), medians over kernel rounds", k_v2),
                ("v2_slowest", "v2 kernels, trial grid, slowest kernel round", k_v2_slow),
                ("v2_cv10_1000", "v2 kernels, 10 candidates and 1,000 draws", dict(k_v2, cv=kern["cv2_10_1000"])),
                ("v2_cv20_500", "v2 kernels, 20 candidates and 500 draws", dict(k_v2, cv=kern["cv2_20_500"])),
                ("v2_cv10_500", "v2 kernels, 10 candidates and 500 draws", dict(k_v2, cv=kern["cv2_10_500"]))]
    var_items = {key: build_items(u_full, kk, sz) for key, _, kk in variants}
    var_tot = {key: totals(v) for key, v in var_items.items()}
    for key, desc, _ in variants:
        t_ = var_tot[key]
        row(record_type="projection_variant", section="single process", item=desc, component=key, workers=1, hours_lower=round(t_[("P2+P3", "lo")], 3),
            hours_central=round(t_[("P2+P3", "c")], 3), hours_upper=round(t_[("P2+P3", "hi")], 3), unit="wall hours",
            note="P2 %.1f h, P3 %.1f h (central)" % (t_[("P2", "c")], t_[("P3", "c")]))
        log("projection single process, %-12s P2+P3 lower %s h, central %s h, upper %s h (central P2 %.1f h, P3 %.1f h): %s" % (
            key, "{:,.1f}".format(t_[("P2+P3", "lo")]), "{:,.1f}".format(t_[("P2+P3", "c")]), "{:,.1f}".format(t_[("P2+P3", "hi")]), t_[("P2", "c")],
            t_[("P3", "c")], desc))
    par_proj = {}
    for W, d in sorted(par_sum.items()):
        for stat in ("min", "median"):
            spd = {"p2": d["p2"][stat], "p3": d["p3"][stat]}
            if not (np.isfinite(spd["p2"]) and np.isfinite(spd["p3"])):
                continue
            for key, desc, _ in variants:
                pt = totals(var_items[key], spd)
                par_proj[(W, stat, key)] = pt
                row(record_type="projection_variant", section="%d workers, %s speed-up over rounds" % (W, stat), item=desc, component=key, workers=W,
                    hours_lower=round(pt[("P2+P3", "lo")], 3), hours_central=round(pt[("P2+P3", "c")], 3), hours_upper=round(pt[("P2+P3", "hi")], 3),
                    unit="wall hours", note="speed-up P2 %.2f, P3 %.2f; P2 %.1f h, P3 %.1f h (central); memory %.2f GB against 80 %% of the lowest RAM "
                    "available %.2f GB: %s" % (spd["p2"], spd["p3"], pt[("P2", "c")], pt[("P3", "c")], d["memory_gb"], d["ram_min_gb"],
                                             "fits" if d["fits"] else "does not fit"))
            log("projection %d workers, %s speed-up (P2 %.2f, P3 %.2f; memory rule %s): central v1 kernels %.1f h; v2 %.1f h (lower %.1f h, upper %.1f h); "
                "v2 slowest kernel round %.1f h; v2 with 10 candidates and 500 draws %.1f h" % (
                    W, stat, spd["p2"], spd["p3"], "met" if d["fits"] else "not met", par_proj[(W, stat, "v1")][("P2+P3", "c")],
                    par_proj[(W, stat, "v2")][("P2+P3", "c")], par_proj[(W, stat, "v2")][("P2+P3", "lo")], par_proj[(W, stat, "v2")][("P2+P3", "hi")],
                    par_proj[(W, stat, "v2_slowest")][("P2+P3", "c")], par_proj[(W, stat, "v2_cv10_500")][("P2+P3", "c")]))

    def par_totals(its):
        out = {}
        for W_, d_ in sorted(par_sum.items()):
            for st_ in ("min", "median"):
                sp_ = {"p2": d_["p2"][st_], "p3": d_["p3"][st_]}
                if np.isfinite(sp_["p2"]) and np.isfinite(sp_["p3"]):
                    out["%d|%s" % (W_, st_)] = totals(its, sp_)[("P2+P3", "c")]
        return out

    lever_res = {}
    base_par = par_totals(items)
    for lv, desc in LEVERS.items():
        li = apply_levers(items, (lv,), u_full, k_v2)
        tl = totals(li)
        pl = par_totals(li)
        lever_res[lv] = {"description": desc, "single_process_central_h": tl[("P2+P3", "c")], "saved_single_process_h": ser[("P2+P3", "c")] - tl[("P2+P3", "c")],
                         "P2_central_h": tl[("P2", "c")], "P3_central_h": tl[("P3", "c")], "parallel_central_h": pl,
                         "saved_parallel_h": {kk: base_par[kk] - vv for kk, vv in pl.items()}}
        row(record_type="lever", section="alone, v2 kernels, central", item=desc, component=lv, workers=1, hours_central=round(tl[("P2+P3", "c")], 3),
            value=round(ser[("P2+P3", "c")] - tl[("P2+P3", "c")], 3), unit="hours saved single process",
            note="P2 %.1f h, P3 %.1f h; %s" % (tl[("P2", "c")], tl[("P3", "c")], "; ".join("%s workers, %s speed-up: %.1f h (saves %.1f h)" % (
                kk.split("|")[0], kk.split("|")[1], vv, base_par[kk] - vv) for kk, vv in pl.items())))
        log("lever %s alone: single process central %.1f h (saves %.1f h); %s" % (lv, tl[("P2+P3", "c")], ser[("P2+P3", "c")] - tl[("P2+P3", "c")],
                                                                                 ", ".join("%s workers %s %.1f h" % (kk.split("|")[0], kk.split("|")[1], vv)
                                                                                           for kk, vv in pl.items())))
    conf_hours = {}
    for ph in ("P2", "P3"):
        rr_it = next(it for it in items if it["phase"] == ph and it["item"].startswith("reruns of screened"))
        conf = [it for it in items if it["phase"] == ph and it["item"].startswith("sensitivity ")]
        conf_hours[ph] = {}
        for it in conf:
            rer = 0.2 * it["scale"] * rr_it["c"][1] / 3600.0
            conf_hours[ph][it["item"]] = {"screening_h": it["h_c"], "with_rerun_share_h": it["h_c"] + rer}
            row(record_type="sensitivity_configuration", section=ph, item=it["item"], workers=1, hours_central=round(it["h_c"], 4), value=round(it["h_c"] + rer, 4),
                unit="wall hours single process, v2 kernels: hours_central is the screening, value adds its 20 % rerun share")
        hs = np.array([v["with_rerun_share_h"] for v in conf_hours[ph].values()])
        log("%s sensitivity configurations: %d; hours each with the 20 %% rerun share (single process, central, v2 kernels) median %.2f h, range %.2f "
            "to %.2f h, total %.1f h" % (ph, hs.size, np.median(hs), hs.min(), hs.max(), hs.sum()))
    sec_levers = ("p2_secondary_b199", "p3_qs_b199", "p3_tk_b199")
    combos = [("K0", "v2 kernels, trial grid, spec replicate counts", k_v2, ()),
              ("K1", "K0 with reduced B for secondary statistics (levers p2_secondary_b199, p3_qs_b199, p3_tk_b199)", k_v2, sec_levers),
              ("K2", "K1 without reruns of screened sensitivities (lever no_reruns)", k_v2, sec_levers + ("no_reruns",)),
              ("K3", "K0 with 10 candidates and 500 draws in the CV threshold kernel", dict(k_v2, cv=kern["cv2_10_500"]), ()),
              ("K4", "K1 with 10 candidates and 500 draws in the CV threshold kernel", dict(k_v2, cv=kern["cv2_10_500"]), sec_levers)]
    combo_res = {}
    for key, desc, kk, lv in combos:
        ci = apply_levers(build_items(u_full, kk, sz), lv, u_full, kk)
        tc = totals(ci)
        pc = par_totals(ci)
        within = {"single": bool(tc[("P2+P3", "c")] <= G1_LIMIT_H)}
        within.update({kk_: bool(vv <= G1_LIMIT_H) for kk_, vv in pc.items()})
        combo_res[key] = {"description": desc, "levers": list(lv), "single_process_central_h": tc[("P2+P3", "c")], "P2_central_h": tc[("P2", "c")],
                          "P3_central_h": tc[("P3", "c")], "parallel_central_h": pc, "within_48h": within,
                          "memory_rule_met": {str(W_): d_["fits"] for W_, d_ in par_sum.items()}}
        row(record_type="combination", section="illustrative, not a decision", item="%s: %s" % (key, desc), component=key, workers=1,
            hours_central=round(tc[("P2+P3", "c")], 3), unit="wall hours single process",
            note="P2 %.1f h, P3 %.1f h; %s" % (tc[("P2", "c")], tc[("P3", "c")], "; ".join("%s workers, %s speed-up: %.1f h%s" % (
                kk_.split("|")[0], kk_.split("|")[1], vv, "" if par_sum[int(kk_.split("|")[0])]["fits"] else " (memory rule not met)") for kk_, vv in pc.items())))
        log("combination %s (illustrative, not a decision): single process %.1f h; %s; %s" % (key, tc[("P2+P3", "c")], ", ".join(
            "%s workers %s %.1f h" % (kk_.split("|")[0], kk_.split("|")[1], vv) for kk_, vv in pc.items()), desc))
    status = {"limit_h": G1_LIMIT_H, "single_process_v2_central_h": ser[("P2+P3", "c")], "single_process_v2_lower_h": ser[("P2+P3", "lo")],
              "single_process_v2_upper_h": ser[("P2+P3", "hi")], "single_process_v2_within_limit": bool(ser[("P2+P3", "c")] <= G1_LIMIT_H),
              "single_process_v1_central_h": var_tot["v1"][("P2+P3", "c")],
              "parallel_v2_central_h": {"%d|%s" % (W_, st_): par_proj[(W_, st_, k_)][("P2+P3", "c")] for (W_, st_, k_) in par_proj if k_ == "v2"},
              "worker_counts_within_limit_at_min_speedup_with_memory_rule_met": [W_ for W_ in sorted(par_sum) if (W_, "min", "v2") in par_proj and
                                                                                   par_proj[(W_, "min", "v2")][("P2+P3", "c")] <= G1_LIMIT_H and par_sum[W_]["fits"]],
              "note": "status only: under D19 the author chooses between fewer sensitivities, reduced B for secondary statistics and a parallel plan "
                      "with a fixed worker count before P2"}
    row(record_type="g1_status", section="single process", item="P2+P3 central projection (v2 kernels) within the 48 h G1 limit",
        value="yes" if status["single_process_v2_within_limit"] else "no", workers=1, hours_lower=round(ser[("P2+P3", "lo")], 2),
        hours_central=round(ser[("P2+P3", "c")], 2), hours_upper=round(ser[("P2+P3", "hi")], 2), unit="wall hours", note=status["note"])
    log("G1 status (spec 4.9): single process P2+P3 central projection with v2 kernels %s h: %s the 48 h limit (lower %s h, upper %s h); with v1 "
        "kernels %s h" % ("{:,.1f}".format(ser[("P2+P3", "c")]), "within" if status["single_process_v2_within_limit"] else "EXCEEDS",
                          "{:,.1f}".format(ser[("P2+P3", "lo")]), "{:,.1f}".format(ser[("P2+P3", "hi")]), "{:,.1f}".format(var_tot["v1"][("P2+P3", "c")])))
    for W, d in sorted(par_sum.items()):
        if (W, "min", "v2") not in par_proj:
            continue
        pmin, pmed = par_proj[(W, "min", "v2")], par_proj[(W, "median", "v2")]
        row(record_type="g1_status", section="%d workers" % W, item="P2+P3 central projection (v2 kernels) within the 48 h G1 limit at the minimum speed-up",
            value="yes" if pmin[("P2+P3", "c")] <= G1_LIMIT_H else "no", workers=W, hours_lower=round(pmin[("P2+P3", "lo")], 2),
            hours_central=round(pmin[("P2+P3", "c")], 2), hours_upper=round(pmin[("P2+P3", "hi")], 2), unit="wall hours",
            note="minimum speed-up over %d rounds P2 %.2f, P3 %.2f; at the median speed-up %.1f h; memory rule %s; %s" % (
                d["rounds_run"], d["p2"]["min"], d["p3"]["min"], pmed[("P2+P3", "c")], "met" if d["fits"] else "not met", status["note"]))
        log("G1 status %d workers (minimum speed-up over %d rounds: P2 %.2f, P3 %.2f): v2 central %.1f h (%s the 48 h limit; upper %.1f h); at the "
            "median speed-up %.1f h; memory rule %s" % (W, d["rounds_run"], d["p2"]["min"], d["p3"]["min"], pmin[("P2+P3", "c")],
                                                        "within" if pmin[("P2+P3", "c")] <= G1_LIMIT_H else "above", pmin[("P2+P3", "hi")],
                                                        pmed[("P2+P3", "c")], "met" if d["fits"] else "not met"))
    prev = {}
    for tag, pth in (("v1_first_run", C.TABLES + "/p2_compute_trial_v1_meta.json"), ("g1_checker_rerun", C.SCRATCH + "/t75_trial/p2_compute_trial_v1_r3_meta.json")):
        try:
            with open(pth, encoding="utf-8") as fh:
                mm = json.load(fh)
            prev[tag] = {"path": pth, "single_process_central_h": float(mm["projection"]["single_process"]["P2+P3|c"]),
                         "kernels_s": {kk: mm["kernels_s"].get(kk) for kk in ("cv", "KC")}, "parallel": mm.get("parallel"),
                         "ram_available_gb_before_parallel": mm.get("ram_available_gb_before_parallel"), "verdict": mm["projection"].get("verdict")}
            row(record_type="previous_run", section=tag, item=pth, workers=1, hours_central=round(prev[tag]["single_process_central_h"], 3),
                unit="wall hours single process", note="CV kernel %.5f s, K_C kernel %.5f s; RAM available before the parallel trial %.2f GB" % (
                    prev[tag]["kernels_s"]["cv"], prev[tag]["kernels_s"]["KC"], prev[tag]["ram_available_gb_before_parallel"]))
        except (OSError, KeyError, ValueError, TypeError) as exc:
            prev[tag] = {"path": pth, "error": repr(exc)}
    log("previous runs for comparison: %s" % "; ".join(
        "%s single process central %.1f h, CV kernel %.3f s" % (kk, vv["single_process_central_h"], vv["kernels_s"]["cv"]) if "error" not in vv
        else "%s not read (%s)" % (kk, vv["error"]) for kk, vv in prev.items()))

    # ---- outputs
    COLS = [
        ("record_type", "machine, input, check, trial_replicate, trial_summary, scaling_check, kernel_round, kernel, parallel_repeat, parallel_summary, "
                        "projection_item, projection_total, projection_variant, lever, sensitivity_configuration, combination, g1_status, previous_run"),
        ("label", "always 'timing trial': no row holds a dependence, copula or return-period result"),
        ("section", "group within the record type (P2 chain, N_J-only chain, lag search, round, workers, single process, share, lever scope)"),
        ("item", "name of the record"), ("kind", "replicate kind: N1, N3, BOOT, NJ_N1, NJ_N3"), ("replicate", "replicate number (1-based)"),
        ("round", "kernel or parallel round (1-based)"), ("workers", "worker processes of a parallel or projection row (1: single process)"),
        ("seed", "numpy default_rng seed of the replicate"), ("component", "timed component, kernel key, parallel task class, variant, lever or combination key"),
        ("n_mouths", "mouths in the timed arrays"), ("n_days", "days in the timed arrays"),
        ("value", "measured value, speed-up, hours saved or yes and no (see unit)"), ("unit", "unit of value or hours"),
        ("spec_reference", "spec r3 section or decision behind a projection item"),
        ("parallel_type", "p2 (numba chains) or p3 (numpy, scipy and numba P3 kernels) speed-up class"),
        ("scale", "mouth and day scaling factor relative to the 59 x 15,706 primary arrays"),
        ("count_lower", "replicate or task count, lower scenario"), ("count_central", "count, central scenario"), ("count_upper", "count, upper scenario"),
        ("unit_seconds_lower", "seconds per counted unit, lower"), ("unit_seconds_central", "seconds per unit, central"), ("unit_seconds_upper", "seconds per unit, upper"),
        ("hours_lower", "count x unit seconds x scale / 3,600, lower"), ("hours_central", "central"), ("hours_upper", "upper"), ("note", "detail")]
    names = [c for c, _ in COLS]

    def fmt(v):
        if v is None:
            return ""
        if isinstance(v, (bool, np.bool_)):
            return "yes" if v else "no"
        if isinstance(v, (int, np.integer)):
            return str(int(v))
        if isinstance(v, (float, np.floating)):
            return "" if not np.isfinite(v) else ("%.6g" % v)
        return str(v)
    with open(out_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=names)
        w.writeheader()
        for r in rows:
            w.writerow({kk: fmt(r.get(kk)) for kk in names})
    meta = {
        "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/75_p2_compute_trial.py", "version": "v2", "revision": G1FIX, "task": "P1d",
        "trial": bool(A.trial), "label": LABEL, "g0": C.G0,
        "scope": "compute trial only (spec r3 4.9, D19, G1 criterion); statistic values computed inside timed replicates are discarded; no dependence "
                 "statistic, null distribution, copula or return period is stored; P3 kernels run on synthetic samples (D9)",
        "g1_issue": "G1 checker, major: the 48 h criterion was not met single process (199.6 h; 258.1 h on a rerun); the projection reproduced only "
                    "narrowly, driven by the synthetic CV threshold kernel (71 to 81 % of P3 hours, 1.51 times between runs); the 8-worker plan rested on "
                    "unstable speed-ups (P2 4.15 to 8.34) and failed the 80 % memory rule at the RAM free during the rerun (2.61 GB)",
        "changes_from_v1": ["CV threshold kernel v2 (numba, the steps of the v1 proxy; checked against v1 on the same draws)",
                            "K_C of the t copula v2 (inner quadrature quantiles computed once; identical values)",
                            "kernels timed in rounds; projections at the median over rounds and at the slowest round",
                            "parallel throughput in repeated rounds (default 2 to 6 workers; a count that does not fit the 80 % memory rule at the RAM "
                            "available is skipped and recorded) with per-round single-worker baselines and the RAM read before every pool",
                            "levers, sensitivity configuration hours and illustrative combinations for the author's D19 decision; no choice is made"],
        "decisions_applied": {"D9": "only P0 and P1: no P2 or P3 result is produced", "D12": "replicate counts B = 999 (N1, N2, N3), 1,000 (bootstraps), 199 "
                              "(T_AND,null median and sensitivity screening), 500 (parametric Cramér-von Mises), 100 injections per effect size",
                              "D16": "water years from 1 September; N1 derangement, N3 shift of 15 to 45 d", "D17": "one-to-one N_J, runs r_H 3 d, Q intervals "
                              "declustering, day-of-year PIT", "D19": "vectorised lag search, 10-replicate trial, 48 h wall-time limit, screening at B = 199; "
                              "the D19 choice itself is the author's"},
        "machine": mi, "inputs": inputs, "sizes": sz, "compile_s": compile_s,
        "timed_configuration": "MERRA-2 Q_merra2 and S_p1, set A before G1 (59 mouths), W1 (15,706 days, 43 water years), p95, lags -3 to +10 d",
        "replicates_per_kind": reps, "seed": SEED, "checks": checks,
        "component_means_s": {"%s|%s" % kc: v for kc, v in mean.items()}, "unit_costs_s": u_full,
        "kernels_s": kern, "kernels_slowest_round_s": kern_slow, "kernel_round_medians_s": kern_r, "kernel_rounds": A.kernel_rounds,
        "cv_kernel": {"v1": "cost proxy of Northrop et al. (2017) in numpy and scipy: Nelder-Mead GPD fit, numerical Hessian, normal-approximation draws, "
                            "a separate likelihood pass, leave-one-out importance-sampling predictive density",
                      "v2": "the same steps in numba: Newton iterations with the analytic gradient and Hessian, one pass over draws and exceedances "
                            "(fastmath inner loop) with the likelihood pass shared",
                      "grid_assumption": "20 candidate thresholds p = 0.90 to 0.995 in steps of 0.005 and 1,000 draws; spec 4.1 fixes only the range; the "
                                         "author fixes the grid and the number of draws",
                      "timed_grids_candidates_draws": [list(g) for g in CV_GRIDS], "v2_over_v1_speedup_trial_grid": kern["cv"] / kern["cv2_20_1000"],
                      "kc_v2_over_v1_speedup": kern["KC"] / kern["KC2"]},
        "kernel_sizes": {"conditional_sample_n": n_cop, "cv_sample_n": n_cv, "note": "largest marginal cluster counts over set A (timing inputs only)"},
        "lag_search": {"vectorised_raw_s": float(np.mean(lag_raw)), "vectorised_adjusted_s": float(np.mean(lag_adj)), "scipy_loop_raw_s": unvec, "block_pairs": nbka},
        "scaling_checks": scal,
        "parallel": {"rounds": par_rows, "summary": {str(W): d for W, d in par_sum.items()}, "ram_log": ram_log, "workers": A.workers,
                     "par_rounds": A.par_rounds, "tasks_per_worker": {"p2": A.par_tasks, "p3": 3 * A.par_tasks},
                     "p2_task": "one full N1 replicate of the primary configuration",
                     "p3_task": "three v2 CV threshold selections (CV sample size), one six-family fit and two v2 K_C evaluations",
                     "memory_rule": "workers x the largest measured peak worker working set <= 80 % of the lowest RAM available read before a pool; within a "
                                    "round a worker count runs only when workers x the largest peak seen so far fits in 80 % of the RAM available at that moment"},
        "ram_available_gb_before_parallel": ram_before,
        "projection": {"primary_variant": "v2 (v2 kernels at the trial grid, medians over kernel rounds)",
                       "single_process": {"%s|%s" % kc: v for kc, v in ser.items()}, "shares": shares,
                       "variants": {key: {"description": desc, "totals": {"%s|%s" % kc: v for kc, v in var_tot[key].items()}} for key, desc, _ in variants},
                       "parallel": {"%d|%s|%s" % kk: {"%s|%s" % kc: v for kc, v in vv.items()} for kk, vv in par_proj.items()},
                       "levers": LEVERS, "lever_results": lever_res, "sensitivity_configuration_hours": conf_hours, "combinations": combo_res,
                       "g1_status": status,
                       "scenarios": {
                           "central": "spec replicate counts; every null and bootstrap replicate repeats the full chain including PIT, lag search and secondary "
                                      "statistics; inner nulls of headline pooled E and E_storm count N_J only; ERA5 W2 and GloFAS v4 W1 and W2 at B = 999 "
                                      "(N1) and 1,000 (bootstrap) for H5a, N3 screened at 199; MERRA-2 W2 screened; 20 % of screened sensitivity cost rerun at "
                                      "full B; power verification with full N1 nulls on MERRA-2 W1; P3 primary bootstrap with T_K from K_C for every sample; P3 "
                                      "sensitivities screened for (Q, TWLd) without T_K",
                           "lower": "as central but no reruns, no inner N3 null, power verification counting N_J only, ERA5 W2 and GloFAS W2 screened, "
                                    "GloFAS W1 N1 at 999 with a screened bootstrap and no N3, P3 K_C at 25 % of its cost",
                           "upper": "as central but inner nulls repeat the full chain, every member and window at full B for N1, N3 and bootstrap, every "
                                    "screened sensitivity rerun at full B, power verification for MERRA-2 W1, MERRA-2 W2 and ERA5 W2, P3 sensitivities and reruns "
                                    "with both pairs and T_K"},
                       "assumptions": [
                           "Unit costs are means of the timed replicates on this machine, single threaded; the Q side is recomputed although N1 and N3 leave it unchanged.",
                           "Costs scale linearly with mouths and days (checked by the scaling_check rows); a TWLd replicate costs 3 to 10 % more than an S "
                           "replicate (fewer ties), which the items on TWLd do not add.",
                           "P3 costs come from kernels on synthetic samples sized by the largest set-A cluster counts; P3 code does not exist yet (spec 4.5 new "
                           "code), so the P3 projection is an implementation-dependent estimate. The CV threshold kernel is a cost proxy of Northrop et al. "
                           "(2017) in its v2 form; spec 4.1 fixes only the range p = 0.90 to 0.995, so the primary projection assumes 20 candidates and "
                           "1,000 posterior draws and the variants give 10 candidates and 500 draws.",
                           "P3 bootstrap replicates reselect thresholds for Q, TWLd and S (A is also reported for (Q, S)), refit six families on S_H and S_Q "
                           "for both pairs and evaluate T_AND, T_OR, AEP and T_K at the 1-year and 2-year pairs.",
                           "P3 sensitivities: 22 configurations screened with 199 bootstrap and 199 T_AND,null replicates each (median log A_null enters the "
                           "materiality rule), plus two copula-only configurations; in the lower and central scenarios these replicates cover (Q, TWLd) "
                           "without T_K, in the upper scenario both pairs with T_K.",
                           "Parallel projections divide item hours by the speed-up measured for the same number of worker processes, as the minimum and "
                           "the median over repeated rounds of short tasks with per-round single-worker baselines; long runs on this laptop may throttle "
                           "further. The memory rule compares workers x the largest measured peak worker working set with 80 % of the lowest RAM "
                           "available read before a pool.",
                           "Levers are applied alone to the v2 central scenario; combinations illustrate the D19 options and are not a choice.",
                           "Not included: author and review time, figure and table production (P5 onwards), the P4 consistency check, reruns after code fixes."]},
        "previous_runs": prev,
        "outputs": {"log": out_log, "csv": out_csv, "meta": out_meta, "run_log": run_log},
        "columns": dict(COLS),
        "notes": ["Numbers in the csv carry no thousands separators so the file stays machine-readable; the log uses them.",
                  "Station and mouth order follow the mouth series npz (master table order).",
                  "The v1 outputs (tables/p2_compute_trial_v1.csv, its meta and logs/p2_compute_trial_v1.log) are kept unchanged.",
                  "No P2 or later analysis was started (schedule D9)."],
        "runtime_s": round(time.time() - t_start, 1),
    }
    with open(out_meta, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    for pth in (out_csv, out_meta, out_log):
        with open(pth, encoding="utf-8") as fh:
            txt_ = fh.read()
        assert chr(0x2013) not in txt_ and chr(0x2014) not in txt_, pth
    if tpl is not None:
        tpl.unregister() if hasattr(tpl, "unregister") else None
    log("wrote %s (%s rows), %s and %s in %.1f min" % (out_csv, "{:,}".format(len(rows)), out_meta, out_log, (time.time() - t_start) / 60))


if __name__ == "__main__":
    main()
