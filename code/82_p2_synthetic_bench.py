"""82_p2_synthetic_bench.py  Synthetic mouth generator with known truth and the end-to-end bench of the P2 to P4 drivers (this study,
compound flood drivers at the river mouths of Türkiye).

Purpose
  The code of phases P2 to P4 is tested on synthetic data with a known truth, because a check of recovery needs one. (Schedule D9 is
  met from 11 September 2026, the date the author reported the companion reconstruction submission (spec r7, recorded again in r8; record
  p2_config.D9); the gate of the drivers stays a flag check, and the bench still asserts its refusals.) This script
  (a) generates a synthetic mouth set with the keys, dtypes and column headers of the real inputs and a recorded truth, and (b) runs
  the drivers 79, 80 and 81 end to end on it and checks: the structure against the real file (opened for structure only), the D9 gate
  refusals, recovery of the injected dependence and the false-discovery proportion at the non-injected mouths, recovery of the
  centroid lag l_c (design 8.4), recovery of the known copula parameters inside their bootstrap bands, checkpoint resume and
  1-worker against 2-worker identity (byte-identical tables and chunk arrays), the bench runtime scaled to the real problem against
  compute plan K1, and that no file under tables/ was written.

Generator (design review/p2_code_design_v2.md section 8.4, adapted to about 20 mouths)
  Dates 1980-01-01 to 2024-12-31 (16,437 days, 43 water years in W1) and 20 mouths with sea labels, set flags (set A 15, set B 18, set
  C 20), a dam stratum, GloFAS pairings, shared P1 stations (13 set-A blocks), an İzmit-like mouth without TWLd, ST, STcorr, S_p3 and
  TWLd_p3, and the two screened dates with their station-only arrays. Water level: a sea-wide storm field (AR(1), Student t
  innovations) with a winter-peaked seasonal cycle plus a local part, a fortnightly tide term per sea, a level term rising 2.2 mm per
  year (TWL), TWLd at the reference level, ST and STcorr. Discharge: a spring-peaked seasonal cycle, AR(1) persistence with a
  mouth-specific e-folding time, independent pulses with a seasonal rate, and at the injected mouths storm-triggered pulses at a known
  lag whose size is linked to the storm intensity by a Gumbel copula (moderate: pi 0.5, theta 1.5; strong: pi 0.8, theta 2.5). At two
  mouths the S_H sample carries a known Gumbel copula by construction (isolated 3-day storms every 40 +- 5 days, the H peak a GPD
  quantile of V, the Q pulse at the lag a quantile of U, no tide term). ERA5 and GloFAS members follow the NaN pattern of series v2;
  GloFAS at the dam-flagged mouths is a 30-day mean (regulated), which lowers its tail dependence.

Spec sections and rules
  Schedule D9 and section 8 (the gate refusals are part of the bench), 4.8 and 4.9 with plan K1 (the runtime check), sections 0 and 6
  (the table names the drivers write). Synthetic outputs go only to the synthetic roots (p2_config.BENCH by default, SCRATCH/p2bench
  with --scratch); the bench asserts that tables/ is untouched.

Inputs
  Only the column headers (first line) of the real tables and the structure of cache/p2_mouth_series_v2.npz through
  p2lib.runner.inspect_structure. No real value is read.

Outputs (in --out, default p2_config.BENCH/bench_<seed>_<timestamp> inside the workspace, which survives the session; with
--scratch, SCRATCH/p2bench/bench_<seed>_<timestamp> in the session scratch folder, which does not)
  input/synthetic_series_<seed>.npz and truth_<seed>.json with the companion csv files; p2/, p3/, p4/ with the driver tables; id_w2/,
  id_w1/, id_resume/ for the identity and resume runs; bench_report_<seed>.json. Log: logs/82_p2_synthetic_bench.log.

Usage
  cd <P2_ROOT>
  PYTHONIOENCODING=utf-8 python -B code/82_p2_synthetic_bench.py [--seed 20260911] [--out <dir>] [--scratch] [--workers 2] [--B 199]
      [--B-secondary 99] [--N-inner 19] [--B-screen 99] [--n-inj 10] [--B-p3-boot 99] [--B-tnull 49] [--B-p3-secondary 49]
      [--B-inner-boot 5] [--generate-only] [--skip-p3] [--skip-identity] [--input <input folder>]
  A later session: the command above as it stands (the durable root needs no session folder); to write into that session's own
  scratch folder instead, set P2_SCRATCH=<that folder> (outside the workspace) and add --scratch. --durable is still accepted and is
  the default.

Truth and tolerance of the l_c recovery check (design 8.4)
  Truth: at an injected mouth the generator starts a Q pulse lag_true days after each triggering storm peak (lag_true 0, 1, 2 or 5 d
  in set A, recorded in truth_<seed>.json) and lets it recede exponentially (e-folding 4 d over 30 days for the moderate and strong
  mouths, 1.5 d over 12 days for the two known-copula mouths). The tau-weighted centroid lag l_c of spec 4.2 therefore lies after
  the onset by construction, and its rank order over the mouths follows lag_true. Tolerance: at least 4 injected set-A mouths with a
  finite l_c, a finite Spearman correlation of l_c with lag_true of at least 0.5 (V5: a NaN correlation, from a constant l_c or a
  single injected lag, fails the check; v4 passed it), and the median of l_c minus lag_true inside [0, 5] d (lc_recovery_verdict).
  Basis: the integration review measured a Spearman correlation of 0.729 with an offset of about 2.4 d, and the bench of 12 September
  2026 measured 0.775 with a median offset of 2.55 d (single offsets 0.60 to 3.66 d); the band keeps a margin of about 2.5 d on both
  sides of that median and fails a centroid before the onset or drifted towards the +10 d edge of the lag window.

Truth and tolerance of the false-discovery check (V5, 14 September 2026; fdr_count_verdict)
  Truth: Benjamini-Hochberg at q = 0.10 flags a mouth only when its local p is at most q R / m <= q (R the number flagged, m the
  set-A mouths), so a non-injected mouth with a valid local p is flagged with probability at most q, and with independent tests the
  number of flagged non-injected mouths X is at most Binomial(m0, q) in distribution (m0 non-injected set-A mouths, 5 in the
  generator). Rule: X <= k_max, the smallest k with P(Binomial(m0, q) > k) <= 0.01; for m0 = 5 that is k_max = 2, with a per-run
  failure probability of 0.0086 under independence. The non-injected mouths of the generator share station groups and the sea-wide
  storm field, and the N1 local p is a mid-p, so the independence figure is indicative; the bound that needs no independence (Markov,
  P(X >= 3) <= m0 q / 3) is 0.167. The realised false discovery proportion is reported beside the count and is not the criterion: a
  single run has FDP 1/11 = 0.091 with one flagged null among 11 flagged mouths, and v4, which required FDP <= 0.10, would fail on one
  more false flag although BH controls only the expected proportion.

Audit fix round (12 September 2026; previous version code/_prev/82_p2_synthetic_bench_pre_auditfix_2026-09-12.py)
  A16 The catalogue draw of the generator comes from the recorded seed path rng_for(seed, PHASE['BENCH'], 0, KIND['PERM'], k, 7)
      instead of default_rng(seed + k), which was deterministic but off the spawn-key scheme of spec 4.9.
  A17 --durable writes the run folder under the durable bench root p2_config.BENCH (bench/ inside the workspace) instead of the
      session root SCRATCH/p2bench, so a bench run and its synthetic series survive the session; --out still accepts either root.

Blocking-item round (12 September 2026; previous version code/_prev/82_p2_synthetic_bench_pre_blockingfix_2026-09-12.py)
  B7a The l_c recovery check of design 8.4 was missing and is added (rank agreement with the injected onset lag plus a band on the
      median offset; the generator's recession puts the centroid a few days later by construction, so no equality is asserted).
  B7b The default run root is the durable bench root when the session scratch folder no longer exists, so a later session can rerun
      the bench without --durable and without a writable session folder (runner.BENCH_ROOT_DEFAULT).
  B6  Schedule D9 is met from 11 September 2026 (spec r7; record p2_config.D9). The bench still runs on synthetic data only, because
      its checks need a known truth, and it keeps asserting the gate refusals and that tables/ is untouched.

Records round (14 September 2026; previous version code/_prev/82_p2_synthetic_bench_pre_r8records_2026-09-14.py)
  R2  The run root is chosen by bench_run_root: the durable root p2_config.BENCH inside the workspace by default, so a later session
      reruns the bench with the plain command; the session root SCRATCH/p2bench only with --scratch, refused with a message when that
      folder does not exist (a later session names its own through P2_SCRATCH). B7b, which fell back to the durable root only when
      the session folder was gone, is superseded. The usage line lost the --quick option, which the parser never had.
  R4  The truth and the tolerance of the l_c recovery check are documented above; the check itself is unchanged.

Verification-fix round (14 September 2026; previous version code/_prev/82_p2_synthetic_bench_pre_verifyfix_2026-09-14.py)
  V5 Acceptance rules. The l_c recovery check required rho >= 0.5 only when the Spearman correlation was finite, so a NaN passed; it
     now requires a finite correlation. The false-discovery check tested one realised FDP against alpha_FDR, which fails on a single
     extra false flag by chance; it now tests the flagged non-injected count against the binomial bound above and reports the FDP.
     Both rules are functions (lc_recovery_verdict, fdr_count_verdict) with unit checks in test_runner.py.
  V6 Two checks for the driver fixes of the round: every P2 sensitivity configuration of the bench carries the storm-scale rows
     pooled_E_storm and bh_share_N3 (driver 79 v4, spec r9 reading of 4.8), and the sensitivity table of driver 80 says
     sensitivity_rows_complete true only with the P2 rows it read (n_rows_p2_read equal to the rows of the P2 table) and P3 rows
     written (driver 80 v5). The tau null files reused by driver 79 are listed in the report details (tau_null_reused).

Created 12 September 2026 (P2 code build, drivers).
"""
import os
import sys

sys.dont_write_bytecode = True                                # audit fix: no .pyc inside the workspace
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")         # inherited by the driver subprocesses and their workers

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse  # noqa: E402
import csv  # noqa: E402
import datetime  # noqa: E402
import glob  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import subprocess  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

_CODE = os.path.dirname(os.path.abspath(__file__))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402
from scipy.signal import lfilter  # noqa: E402

import p2_config as C  # noqa: E402
from p2lib import runner as R  # noqa: E402
from p2lib import common_jrp as CJ  # noqa: E402

SCRIPT = "code/82_p2_synthetic_bench.py"
VERSION = "82_p2_synthetic_bench v5 (14 September 2026, verification-fix round: finite l_c correlation, binomial FDR rule)"
LOGFILE = C.LOGS + "/82_p2_synthetic_bench.log"

# index, sea, in_turkiye, set_a, set_b, set_a_exclusion, dam_flag, glofas_paired, station group, kind, pi, theta, lag, tide amplitude (m)
MOUTHS = [
    (0, "Black Sea", 0, 0, 0, "outside Türkiye", 1, 1, 0, "null", 0.0, 1.0, 0, 0.05),
    (1, "Black Sea", 0, 0, 0, "outside Türkiye; incomplete basin", 0, 0, 1, "null", 0.0, 1.0, 0, 0.05),
    (2, "Black Sea", 1, 0, 1, "incomplete basin", 0, 1, 2, "moderate", 0.5, 1.5, 2, 0.05),
    (3, "Black Sea", 1, 1, 1, "", 0, 1, 3, "null", 0.0, 1.0, 0, 0.05),
    (4, "Black Sea", 1, 1, 1, "", 1, 0, 4, "moderate", 0.5, 1.5, 2, 0.05),
    (5, "Black Sea", 1, 1, 1, "", 0, 1, 5, "known", 1.0, 2.0, 2, 0.0),
    (6, "Black Sea", 1, 1, 1, "", 0, 1, 6, "strong", 0.8, 2.5, 0, 0.05),
    (7, "Black Sea", 1, 1, 1, "", 0, 0, 6, "strong", 0.8, 2.5, 5, 0.05),
    (8, "Marmara", 1, 0, 1, "distant pairing", 0, 0, 8, "null", 0.0, 1.0, 0, 0.01),
    (9, "Marmara", 1, 1, 1, "", 0, 1, 9, "null", 0.0, 1.0, 0, 0.01),
    (10, "Aegean", 1, 0, 1, "lagoon flag before G1", 0, 0, 10, "null", 0.0, 1.0, 0, 0.18),
    (11, "Aegean", 1, 1, 1, "", 0, 1, 11, "null", 0.0, 1.0, 0, 0.18),
    (12, "Aegean", 1, 1, 1, "", 1, 1, 12, "moderate", 0.5, 1.5, 2, 0.18),
    (13, "Aegean", 1, 1, 1, "", 0, 0, 13, "strong", 0.8, 2.5, 0, 0.18),
    (14, "Mediterranean", 1, 1, 1, "", 0, 1, 14, "null", 0.0, 1.0, 0, 0.22),
    (15, "Mediterranean", 1, 1, 1, "", 1, 1, 15, "strong", 0.8, 2.5, 2, 0.22),
    (16, "Mediterranean", 1, 1, 1, "", 0, 1, 15, "moderate", 0.5, 1.5, 5, 0.22),
    (17, "Mediterranean", 1, 1, 1, "", 1, 1, 17, "known", 1.0, 3.0, 1, 0.0),
    (18, "Mediterranean", 1, 1, 1, "", 0, 0, 18, "null", 0.0, 1.0, 0, 0.22),
    (19, "Mediterranean", 1, 1, 1, "", 0, 0, 19, "moderate", 0.5, 1.5, 2, 0.22),
]
LAGOON_SENS = (13, 19)
IZMIT_LIKE = 8
INCOMPLETE = (1, 2)
LAGOON_FLAG = (10,)
DISTANT = (8,)
SEA_DAO_DIFF = {11: "Marmara"}
DETECTED = ("1997-04-22", "2001-01-27")
FLAGGED_STATION_ONLY = {0: (6, 7), 1: (15, 16)}
COAST = {0: (41.55, 41.60), 1: (41.40, 40.90), 2: (41.10, 40.10), 3: (41.08, 37.20), 4: (41.72, 35.90), 5: (41.99, 34.00),
         6: (41.20, 30.60), 7: (41.22, 30.66), 8: (40.76, 29.95), 9: (40.45, 28.10), 10: (39.80, 26.30), 11: (38.95, 26.95),
         12: (38.20, 26.85), 13: (37.60, 27.20), 14: (36.40, 29.30), 15: (36.85, 30.80), 16: (36.83, 30.86), 17: (36.30, 33.90),
         18: (36.60, 34.95), 19: (36.80, 35.60)}
SERIES_KEYS = ("S_p1", "TWL_p1", "TWLd_p1", "ST_p1", "STcorr_p1", "S_p2", "TWLd_p2", "S_p3", "TWLd_p3")
PERIOD = ("2006-07-02", "2023-11-26")
_LOG = None


def log(msg):
    global _LOG
    if _LOG is None:
        _LOG = C.logger(LOGFILE)
    _LOG(msg)


# ================================================================================================ generator
def ar1(rng, n, phi, scale=1.0, dist="normal", df=5):
    e = rng.standard_t(df, n) / math.sqrt(df / (df - 2.0)) if dist == "t" else rng.standard_normal(n)
    return scale * lfilter([math.sqrt(1.0 - phi * phi)], [1.0, -phi], e)


def header_of(path):
    with open(path, encoding="utf-8", newline="") as f:
        return next(csv.reader(f))


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(h, "") for h in header])


def _offset(lat, lon, km, bearing_deg):
    d = km / 6371.0
    b = math.radians(bearing_deg)
    la, lo = math.radians(lat), math.radians(lon)
    la2 = math.asin(math.sin(la) * math.cos(d) + math.cos(la) * math.sin(d) * math.cos(b))
    lo2 = lo + math.atan2(math.sin(b) * math.sin(d) * math.cos(la), math.cos(d) - math.sin(la) * math.sin(la2))
    return math.degrees(la2), math.degrees(lo2)


def _blocks(station, member):
    """Connected components of the mouths sharing a P1 station within a set (spec 3.7), numbered in mouth order, -1 outside."""
    out = np.full(len(station), -1, np.int16)
    seen, k = {}, 0
    for i in range(len(station)):
        if not member[i]:
            continue
        s = int(station[i])
        if s in seen:
            out[i] = seen[s]
        else:
            seen[s] = k
            out[i] = k
            k += 1
    return out


def generate(seed, out_dir):
    """Write the synthetic series (the keys, dtypes and ndim of cache/p2_mouth_series_v2.npz with 20 mouths), the companion csv files
    with the column headers of the real tables, the GESLA residuals, the catalogue and truth_<seed>.json into out_dir."""
    rng = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(9, 0, 7, 0, 0)))
    os.makedirs(out_dir, exist_ok=True)
    dates = np.arange(np.datetime64("1980-01-01"), np.datetime64("2025-01-01"))
    nd = dates.size
    Y = dates.astype("datetime64[Y]").astype(int) + 1970
    Mo = (dates.astype("datetime64[M]").astype(int) % 12) + 1
    Dd = (dates - dates.astype("datetime64[M]")).astype(int) + 1
    doy = (dates - dates.astype("datetime64[Y]")).astype(int) + 1
    wy = np.where(Mo >= 9, Y, Y - 1)
    wy_day = (dates - np.array(["%d-09-01" % y for y in wy], dtype="datetime64[D]")).astype(int)
    m = len(MOUTHS)
    t = np.arange(nd)
    groups = sorted({r[8] for r in MOUTHS})
    st_sea = {r[8]: r[1] for r in MOUTHS}
    known_groups = {r[8] for r in MOUTHS if r[9] == "known"}
    det_idx = np.array([int((np.datetime64(d) - dates[0]).astype(int)) for d in DETECTED], np.int32)
    gumbel = CJ.get_copula("gumbel")
    # ---------------------------------------------------------------- surge per station group
    sea_field = {s: ar1(rng, nd, 0.75, 1.0, "t") for s in C.SEAS}
    S_st, storms, known_uv = {}, {}, {}
    for g in groups:
        if g in known_groups:
            H = 0.03 * np.cos(2 * np.pi * (doy - 20) / 365.25) + 0.01 * rng.standard_normal(nd)
            peaks, k = [], 20
            while k < nd - 2:
                peaks.append(k)
                k += 40 + int(rng.integers(-5, 6))
            peaks = np.array(peaks, np.int64)
            theta = [r[11] for r in MOUTHS if r[8] == g][0]
            U = gumbel.sample(theta, peaks.size, rng)
            H[peaks] = 0.35 + stats.genpareto.ppf(U[:, 1], 0.1, scale=0.15)
            H[np.clip(peaks - 1, 0, nd - 1)] = 0.25 + 0.02 * rng.random(peaks.size)
            H[np.clip(peaks + 1, 0, nd - 1)] = 0.25 + 0.02 * rng.random(peaks.size)
            S_st[g], known_uv[g] = H, U
            storms[g] = {"days": peaks, "intensity": H[peaks]}
            continue
        anom = 0.12 * sea_field[st_sea[g]] + 0.07 * ar1(rng, nd, 0.5, 1.0)
        S_st[g] = 0.06 * np.cos(2 * np.pi * (doy - 20) / 365.25) + anom
        thr = np.quantile(anom, 0.97)
        keep = np.array([d for d in np.flatnonzero(anom > thr) if anom[d] == anom[max(0, d - 3):min(nd, d + 4)].max()], np.int64)
        storms[g] = {"days": keep, "intensity": anom[keep]}
    # ---------------------------------------------------------------- discharge per mouth
    Qm = np.empty((nd, m))
    upland = np.empty(m)
    tau_e_all = np.full(m, np.nan)
    for r in MOUTHS:
        i, g, kind, pi, theta, lag = r[0], r[8], r[9], r[10], r[11], r[12]
        upland[i] = float(np.exp(rng.uniform(np.log(600.0), np.log(30000.0))))
        qmean = upland[i] * 0.012
        if kind == "known":
            # a deterministic base flow far below the pulses keeps the rank structure of the injected copula exact, so the S_H sample
            # of (Q_win, TWLd) carries the Gumbel copula of theta up to the sampling error of the fit
            base = 0.5 + 0.05 * np.cos(2 * np.pi * (doy - 105) / 365.25)
            days = storms[g]["days"]
            mag = 200.0 * np.exp(1.5 + 0.8 * stats.norm.ppf(known_uv[g][:, 0]))
            q = base.copy()
            for d, a in zip(days, mag):
                s = d + lag
                if s < nd:
                    e = min(nd, s + 12)
                    q[s:e] += a * np.exp(-np.arange(e - s) / 1.5)
            Qm[:, i] = q
            continue
        tau_e_all[i] = float(rng.uniform(5.0, 40.0))
        base = qmean * 0.6 * np.exp(float(rng.uniform(0.4, 0.9)) * np.cos(2 * np.pi * (doy - 105) / 365.25) +
                                    ar1(rng, nd, math.exp(-1.0 / tau_e_all[i]), 0.35))
        q = base.copy()
        lam_t = (10.0 / 365.25) * (1.0 + 0.8 * np.cos(2 * np.pi * (doy - 60) / 365.25))
        starts = np.flatnonzero(rng.random(nd) < lam_t)
        mags = qmean * np.exp(0.3 + 0.7 * rng.standard_normal(starts.size))
        if kind in ("moderate", "strong"):
            sd, inten = storms[g]["days"], storms[g]["intensity"]
            trig = rng.random(sd.size) < pi
            sd, inten = sd[trig], inten[trig]
            U = gumbel.sample(theta, sd.size, rng)
            u_for = np.empty(sd.size)
            u_for[np.argsort(inten)] = U[np.argsort(U[:, 1]), 0]
            starts = np.r_[starts, sd + lag]
            mags = np.r_[mags, qmean * np.exp(0.6 + 0.9 * stats.norm.ppf(u_for))]
        for s, a in zip(starts, mags):
            if s < nd:
                e = min(nd, s + 30)
                q[s:e] += a * np.exp(-np.arange(e - s) / 4.0)
        Qm[:, i] = q
    dam = np.array([r[6] for r in MOUTHS], bool)
    gpaired = np.array([r[7] for r in MOUTHS], bool)
    Qe = Qm * np.exp(np.column_stack([ar1(rng, nd, 0.9, 0.10) for _ in range(m)]))
    Qg = np.full((nd, m), np.nan)
    for i in range(m):
        if not gpaired[i]:
            continue
        if dam[i]:
            k = 30
            cs = np.cumsum(np.r_[0.0, Qm[:, i]])
            ma = np.empty(nd)
            ma[k - 1:] = (cs[k:] - cs[:-k]) / k
            ma[:k - 1] = cs[1:k] / np.arange(1, k)
            Qg[:, i] = ma * np.exp(ar1(rng, nd, 0.9, 0.10))
        else:
            Qg[1:, i] = Qm[:-1, i] * np.exp(ar1(rng, nd - 1, 0.9, 0.15))
            Qg[0, i] = Qm[0, i]
    Qm[dates < np.datetime64("1980-12-31"), :] = np.nan
    Qe[(dates < np.datetime64("1996-12-31")) | (dates > np.datetime64("2024-07-31")), :] = np.nan
    Qg[dates == np.datetime64("2024-12-31"), :] = np.nan
    # ---------------------------------------------------------------- level term, tide and the water-level variables
    level_years = np.arange(1980, 2024, dtype=np.int16)
    row_of_day = np.clip(wy - 1980, 0, 43).astype(np.int16)
    st_ids = {g: 30000 + g for g in groups}
    level_station = [st_ids[g] for g in groups] + [39998, 39999]
    nst = len(level_station)
    Ly = np.full((44, nst), np.nan)
    Lc = np.full((44, nst), np.nan)
    for j in range(len(groups)):
        Ly[:, j] = -0.035 + 0.0022 * (level_years - 1980) + 0.002 * rng.standard_normal(44)
        Lc[:, j] = Ly[:, j] + 0.0005 * np.sin(2 * np.pi * (level_years - 1980) / 18.6)
    Lref = np.where(np.isfinite(Ly[40:44]).all(axis=0), Ly[40:44].mean(axis=0), np.nan)
    Lref_c = np.where(np.isfinite(Lc[40:44]).all(axis=0), Lc[40:44].mean(axis=0), np.nan)
    ser, unscreened = {}, {}
    for k in SERIES_KEYS:
        unscreened[k] = np.full((nd, m), np.nan)
    for r in MOUTHS:
        i, g, amp = r[0], r[8], r[13]
        j = groups.index(g)
        S = S_st[g]
        tide = amp * (0.75 + 0.25 * np.cos(2 * np.pi * t / 14.765))
        Lday, Lcday = Ly[row_of_day, j], Lc[row_of_day, j]
        n2 = np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(9, 0, 7, 1, g))).standard_normal((nd, 2))
        vals = {"S_p1": S, "TWL_p1": S + tide + Lday, "TWLd_p1": S + tide + Lref[j], "ST_p1": tide + S + Lday,
                "STcorr_p1": tide * 1.01 + S + Lcday, "S_p2": S + 0.005 * n2[:, 0], "TWLd_p2": S + tide + Lref[j] + 0.005 * n2[:, 1]}
        vals["S_p3"] = np.maximum(vals["S_p1"], vals["S_p2"])
        vals["TWLd_p3"] = np.maximum(vals["TWLd_p1"], vals["TWLd_p2"])
        if i == IZMIT_LIKE:
            for k in ("TWLd_p1", "ST_p1", "STcorr_p1", "S_p3", "TWLd_p3"):
                vals[k] = np.full(nd, np.nan)
        for k in SERIES_KEYS:
            unscreened[k][:, i] = vals[k]
    for k in SERIES_KEYS:
        u = unscreened[k]
        for jd, cols in FLAGGED_STATION_ONLY.items():
            for c in cols:
                if np.isfinite(u[det_idx[jd], c]):
                    u[det_idx[jd], c] += 1.2 + 0.3 * jd
        s = u.copy()
        s[det_idx, :] = np.nan
        ser[k] = s
    # ---------------------------------------------------------------- mouth fields and blocks
    in_tr = np.array([r[2] for r in MOUTHS], bool)
    set_a = np.array([r[3] for r in MOUTHS], bool)
    set_b = in_tr.copy()
    set_c = np.ones(m, bool)
    p1_station = np.array([st_ids[r[8]] for r in MOUTHS], np.int32)
    p2_station = np.array([40000 + r[0] for r in MOUTHS], np.int32)
    hyriv = np.array([90000003 + 100 * r[0] for r in MOUTHS], np.int64)
    names = np.array(["Synthetic %02d" % r[0] for r in MOUTHS])
    sea_r2 = np.array([r[1] for r in MOUTHS])
    sea_dao = np.array([SEA_DAO_DIFF.get(r[0], r[1]) for r in MOUTHS])
    glofas_row = np.where(gpaired, np.cumsum(gpaired) - 1, -1).astype(np.int64)
    p3_list, p3_ptr = [], [0]
    for i in range(m):
        if i != IZMIT_LIKE:
            p3_list += [int(p1_station[i]), int(p2_station[i])]
        p3_ptr.append(len(p3_list))
    lat = np.array([COAST[i][0] for i in range(m)])
    lon = np.array([COAST[i][1] for i in range(m)])
    meta = {"synthetic": True, "seed": int(seed), "script": SCRIPT, "created": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "level_year_convention": "water",
            "key_dictionary": {"note": "SYNTHETIC series: the keys, dtypes and ndim of cache/p2_mouth_series_v2.npz with %d mouths and "
                                       "synthetic values; no real value enters this file" % m,
                               "dates": "UTC days 1980-01-01 to 2024-12-31", "water_year": "water year from 1 September",
                               "w1, w2": "window masks of spec 2.5", "Q_merra2, Q_era5, Q_glofas": "synthetic discharge (m3 s-1) with the "
                               "NaN pattern of series v2", "S_p1 ... TWLd_p3": "synthetic water levels (m); the two detected dates are "
                               "missing in every water-level series"}}
    for k in ("blocks", "checks", "comparison_with_series_v1", "conventions", "decisions_applied", "detection", "discharge", "g0", "g1",
              "g1_assertions", "inputs", "level_term", "nan_counts", "rerun_detection_on_screened", "runtime_min", "scope",
              "set_a_after_g1", "spec_rules", "station_only_rule_information", "task", "tide_missing", "trial"):
        meta.setdefault(k, "synthetic placeholder")
    det_rows = []
    for jd, cols in FLAGGED_STATION_ONLY.items():
        for c in cols:
            for var in ("surge_dmax", "twl_dmax"):
                det_rows.append((var, int(p1_station[c]), DETECTED[jd], float(unscreened["S_p1"][det_idx[jd], c])))
    arrays = {
        "meta": np.array(json.dumps(meta, ensure_ascii=False)), "dates": dates, "calendar_year": Y.astype(np.int16),
        "month": Mo.astype(np.int8), "day": Dd.astype(np.int8), "doy": doy.astype(np.int16), "water_year": wy.astype(np.int16),
        "wy_day": wy_day.astype(np.int16), "is_feb29": (Mo == 2) & (Dd == 29), "w1": (wy >= 1981) & (wy <= 2023),
        "w2": (wy >= 1997) & (wy <= 2022), "hyriv": hyriv, "p1_outlet_row": np.arange(m, dtype=np.int32),
        "river_basin_name": names.astype("<U24"), "sea_r2": sea_r2.astype("<U13"), "sea_dao": sea_dao.astype("<U13"),
        "upland_km2": upland.astype(np.float64), "in_turkiye": in_tr, "set_a_pre_g1": set_a, "set_b": set_b, "set_c": set_c,
        "dam_flag": dam, "incomplete_basin_flag": np.isin(np.arange(m), INCOMPLETE), "lagoon_flag_pre_g1": np.isin(np.arange(m), LAGOON_FLAG),
        "distant_pairing_flag": np.isin(np.arange(m), DISTANT), "glofas_paired": gpaired, "glofas_npy_row": glofas_row,
        "p1_station": p1_station, "p2_station": p2_station, "p1_tide_available": np.arange(m) != IZMIT_LIKE,
        "p2_tide_available": np.arange(m) != IZMIT_LIKE, "p3_station_list": np.array(p3_list, np.int32),
        "p3_station_ptr": np.array(p3_ptr, np.int32), "m2_cell_i": np.round((lat + 90) / 0.5).astype(np.int32),
        "m2_cell_j": np.round((lon + 180) / 0.625).astype(np.int32), "block_set_c": _blocks(p1_station, set_c),
        "block_set_b": _blocks(p1_station, set_b), "block_set_a_pre_g1": _blocks(p1_station, set_a), "Q_merra2": Qm.astype(np.float32),
        "Q_era5": Qe.astype(np.float32), "Q_glofas": Qg.astype(np.float32), "detected_dates": np.array(DETECTED, "<U10"),
        "detected_day_index": det_idx, "screen_date_mask": np.isin(np.arange(nd), det_idx),
        "det_variable": np.array([d[0] for d in det_rows], "<U10"), "det_station": np.array([d[1] for d in det_rows], np.int32),
        "det_date": np.array([d[2] for d in det_rows], "<U10"), "det_value_m": np.array([d[3] for d in det_rows], np.float32),
        "det_p99_m": np.full(len(det_rows), 0.2, np.float32), "det_prev_m": np.full(len(det_rows), 0.01, np.float32),
        "det_next_m": np.full(len(det_rows), 0.02, np.float32), "level_years": level_years,
        "level_year_convention": np.array("water", "<U5"), "level_row_of_day": row_of_day,
        "level_station_index": np.array(level_station, np.int32), "level_term_plain_m": Ly.astype(np.float32),
        "level_term_corr_m": Lc.astype(np.float32), "level_ref_plain_m": Lref.astype(np.float32),
        "level_ref_corr_m": Lref_c.astype(np.float32),
        "L_p1_plain_m": np.column_stack([Ly[:, groups.index(r[8])] for r in MOUTHS]).astype(np.float32),
        "Lref_p1_plain_m": np.array([Lref[groups.index(r[8])] for r in MOUTHS], np.float32),
        "L_p2_plain_m": np.column_stack([Ly[:, groups.index(r[8])] for r in MOUTHS]).astype(np.float32),
        "Lref_p2_plain_m": np.array([Lref[groups.index(r[8])] for r in MOUTHS], np.float32)}
    for k in SERIES_KEYS:
        arrays[k] = ser[k].astype(np.float32)
        on = unscreened[k][det_idx, :].astype(np.float32)
        flag = np.zeros((2, m), bool)
        for jd, cols in FLAGGED_STATION_ONLY.items():
            for c in cols:
                flag[jd, c] = bool(np.isfinite(on[jd, c]))
        arrays[k + "_stationonly_on_detected"] = on
        arrays[k + "_stationonly_flag"] = flag
    order = ["meta", "dates", "calendar_year", "month", "day", "doy", "water_year", "wy_day", "is_feb29", "w1", "w2", "hyriv",
             "p1_outlet_row", "river_basin_name", "sea_r2", "sea_dao", "upland_km2", "in_turkiye", "set_a_pre_g1", "set_b", "set_c",
             "dam_flag", "incomplete_basin_flag", "lagoon_flag_pre_g1", "distant_pairing_flag", "glofas_paired", "glofas_npy_row",
             "p1_station", "p2_station", "p1_tide_available", "p2_tide_available", "p3_station_list", "p3_station_ptr", "m2_cell_i",
             "m2_cell_j", "block_set_c", "block_set_b", "block_set_a_pre_g1", "Q_merra2", "Q_era5", "Q_glofas", "detected_dates",
             "detected_day_index", "screen_date_mask", "det_variable", "det_station", "det_date", "det_value_m", "det_p99_m",
             "det_prev_m", "det_next_m", "level_years", "level_year_convention", "level_row_of_day", "level_station_index",
             "level_term_plain_m", "level_term_corr_m", "level_ref_plain_m", "level_ref_corr_m", "L_p1_plain_m", "Lref_p1_plain_m",
             "L_p2_plain_m", "Lref_p2_plain_m"]
    for k in SERIES_KEYS:
        order += [k, k + "_stationonly_on_detected", k + "_stationonly_flag"]
    series_path = os.path.join(out_dir, "synthetic_series_%d.npz" % seed)
    np.savez_compressed(series_path, **{k: arrays[k] for k in order})
    # ---------------------------------------------------------------- companion csv files (the headers of the real tables)
    dor = np.where(dam, rng.uniform(0.2, 1.5, m), 0.0)
    mrows = []
    for r in MOUTHS:
        i = r[0]
        mrows.append({"hyriv": int(hyriv[i]), "p1_outlet_row": i, "river_basin_name": names[i], "lon_mouth": "%.6f" % lon[i],
                      "lat_mouth": "%.6f" % lat[i], "upland_km2": "%.1f" % upland[i], "in_turkiye": int(in_tr[i]),
                      "set_a_pre_g1": int(set_a[i]), "set_b": int(set_b[i]), "set_c": 1, "set_a_exclusion": r[5],
                      "set_a_sens_lagoon_excluded": int(set_a[i] and i not in LAGOON_SENS),
                      "lagoon_sens_excluded_from_set_a": int(i in LAGOON_SENS), "sea_r2": sea_r2[i], "sea_dao": sea_dao[i],
                      "sea_labels_agree": int(sea_r2[i] == sea_dao[i]), "complete_basin": int(i not in INCOMPLETE),
                      "incomplete_basin_flag": int(i in INCOMPLETE), "dam_flag": int(dam[i]), "dor": "%.4f" % dor[i],
                      "dis_av_cms": "%.3f" % (upland[i] * 0.012), "lagoon_flag_pre_g1": int(i in LAGOON_FLAG),
                      "lagoon_decision_g1": "keep", "glofas_paired": int(gpaired[i]),
                      "glofas_npy_row": "" if glofas_row[i] < 0 else int(glofas_row[i]), "p1_station": int(p1_station[i]),
                      "p1_lon": "%.3f" % lon[i], "p1_lat": "%.3f" % lat[i], "p1_km": "3.000", "p1_sea_r2": sea_r2[i],
                      "p1_tide_available": int(i != IZMIT_LIKE), "p2_station": int(p2_station[i]), "p2_km": "7.000",
                      "p2_sea_r2": sea_r2[i], "p2_tide_available": int(i != IZMIT_LIKE), "distant_pairing_flag": int(i in DISTANT)})
    write_csv(os.path.join(out_dir, "p2_outlets_master_v4.csv"), header_of(C.OUTPUTS["OUTLETS_MASTER_V4"]), mrows)
    write_csv(os.path.join(out_dir, "p2_tide_p99_v1.csv"), header_of(C.OUTPUTS["TIDE_P99"]),
              [{"row_type": "mouth", "sea_r2": sea_r2[r[0]], "hyriv": int(hyriv[r[0]]), "river_basin_name": names[r[0]],
                "in_turkiye": int(in_tr[r[0]]), "set_a_pre_g1": int(set_a[r[0]]), "set_b": int(set_b[r[0]]),
                "p1_station": int(p1_station[r[0]]), "p1_km": "3.000",
                "tide_p99_m": "" if r[0] == IZMIT_LIKE else "%.4f" % r[13],
                "tide_p99_ge_0p15m": "" if r[0] == IZMIT_LIKE else int(r[13] >= 0.15), "p2_station": int(p2_station[r[0]]),
                "p2_tide_p99_m": "" if r[0] == IZMIT_LIKE else "%.4f" % r[13]} for r in MOUTHS])
    write_csv(os.path.join(out_dir, "p2_mean_level_check_v1.csv"), header_of(C.OUTPUTS["MEAN_LEVEL_CHECK"]),
              [{"row_type": "mouth", "sea_r2": sea_r2[i], "hyriv": int(hyriv[i]), "river_basin_name": names[i],
                "in_turkiye": int(in_tr[i]), "set_a_pre_g1": int(set_a[i]), "set_b": int(set_b[i]), "p1_station": int(p1_station[i]),
                "clim_median_range_below_1cm": int(sea_r2[i] in ("Aegean", "Mediterranean"))} for i in range(m)])
    write_csv(os.path.join(out_dir, "hydrorivers_tr_bbox_attrs.csv"), header_of(C.P1_HYRIV_ATTRS),
              [{"HYRIV_ID": int(hyriv[i]), "NEXT_DOWN": 0, "MAIN_RIV": int(hyriv[i]), "LENGTH_KM": "2.5",
                "DIST_UP_KM": "%.2f" % (2.2 * math.sqrt(upland[i])), "UPLAND_SKM": "%.1f" % upland[i], "ENDORHEIC": 0,
                "DIS_AV_CMS": "%.3f" % (upland[i] * 0.012)} for i in range(m)])
    # GESLA gauges and daily residuals (spec 5.3)
    gauges = [("synth_ga-sga-tur-cmems", 5, 3.0, 1), ("synth_gb-sgb-tur-cmems", 13, 8.0, 1), ("synth_gc-sgc-tur-cmems", 15, 2.0, 1),
              ("synth_gd-sgd-tur-cmems", 9, 60.0, 0)]
    grows, gnpz = [], {}
    gdays = np.arange(np.datetime64("2019-12-01"), np.datetime64("2023-12-01"))
    for name, mi, km, within in gauges:
        la, lo = _offset(lat[mi], lon[mi], km, 200.0)
        grows.append({"gesla_file": name, "site_name": name.split("-")[0].upper(), "site_code": name.split("-")[1].upper(),
                      "country": "TUR", "lat": "%.6f" % la, "lon": "%.6f" % lo, "sea_r2": sea_r2[mi], "in_dao_extraction": 1,
                      "n_valid_days": int(gdays.size), "nearest_set_a_mouth_hyriv": int(hyriv[mi]), "nearest_set_a_mouth_name": names[mi],
                      "nearest_set_a_mouth_km": "%.2f" % km, "nearest_set_a_mouth_sea_r2": sea_r2[mi],
                      "n_set_a_mouths_within_25km": within, "within_25km_of_set_a": within,
                      "p1_station_of_nearest_set_a_mouth": int(p1_station[mi]), "gauge_to_that_p1_station_km": "%.2f" % km,
                      "listed_spec_5_3": within})
        idx = (gdays - dates[0]).astype(int)
        keep = rng.random(idx.size) > 0.08
        gnpz[name + "_daily_days"] = np.array([str(d).replace("-", "") for d in gdays[keep]], "<U8")
        gnpz[name + "_daily_ntr"] = (unscreened["S_p1"][idx[keep], mi] + 0.03 * rng.standard_normal(int(keep.sum())) + 0.01).astype(np.float64)
        nb = max(int(keep.sum()) // 3, 1)
        gnpz[name + "_ntr"] = rng.standard_normal(nb).astype(np.float64)
        gnpz[name + "_rain"] = rng.random(nb).astype(np.float32)
        gnpz[name + "_wave"] = rng.random(nb).astype(np.float32)
    write_csv(os.path.join(out_dir, "p2_gesla_gauges_v1.csv"), header_of(C.OUTPUTS["GESLA_GAUGES"]), grows)
    np.savez_compressed(os.path.join(out_dir, "surge_gesla_v2.npz"), **gnpz)
    # catalogue events (spec 5.2): planted joint days, other days within 10 km, events at 10 to 25 km and inland events
    period = (dates >= np.datetime64(PERIOD[0])) & (dates <= np.datetime64(PERIOD[1]))
    events, truth_events, eid = [], [], 5000

    def month_pct(x, d):
        pool = x[(Mo == Mo[d]) & np.isfinite(x)]
        seg = x[max(0, d - 1):min(nd, d + 2)]
        seg = seg[np.isfinite(seg)]
        return float(np.mean(pool <= seg.max())) if seg.size and pool.size else np.nan

    set_a_idx = np.flatnonzero(set_a)
    for k in range(26):
        mi = int(set_a_idx[k % set_a_idx.size])
        if k < 12:
            gk = R.rng_for(int(seed), R.PHASE["BENCH"], 0, R.KIND["PERM"], int(k), 7)   # audit fix A16: recorded seed path
            cand = gk.permutation(np.flatnonzero(period & np.isfinite(ser["S_p1"][:, mi])))
            day, joint = None, False
            for d in cand[:3000]:
                if month_pct(Qm[:, mi], int(d)) >= 0.95 and month_pct(ser["S_p1"][:, mi], int(d)) >= 0.95:
                    day, joint = int(d), True
                    break
            day = int(cand[0]) if day is None else day
            cls = "compound coastal"
        else:
            day, joint = int(rng.choice(np.flatnonzero(period))), False
            cls = ["pluvial", "unclassified", "fluvial", "marine"][k % 4]
        la, lo = _offset(lat[mi], lon[mi], float(rng.uniform(0.5, 9.0)), float(rng.uniform(0, 360)))
        events.append((str(eid), str(dates[day]), la, lo, cls))
        truth_events.append({"event_id": str(eid), "mouth_index": mi, "day": day, "planted_joint": joint, "km_band": "within 10 km"})
        eid += 1
    joints = [e for e in truth_events if e["planted_joint"]]
    if joints:
        e0 = joints[0]
        la, lo = _offset(lat[e0["mouth_index"]], lon[e0["mouth_index"]], 20.0, 90.0)
        events.append((str(eid), str(dates[e0["day"] + 1]), la, lo, "compound coastal"))
        truth_events.append({"event_id": str(eid), "mouth_index": e0["mouth_index"], "day": e0["day"] + 1, "planted_joint": False,
                             "km_band": "10 to 25 km, same episode as event %s" % e0["event_id"]})
        eid += 1
    for k in range(10):
        mi = int(set_a_idx[(3 * k) % set_a_idx.size])
        day = int(rng.choice(np.flatnonzero(period)))
        la, lo = _offset(lat[mi], lon[mi], float(rng.uniform(12.0, 24.0)), float(rng.uniform(0, 360)))
        events.append((str(eid), str(dates[day]), la, lo, "pluvial"))
        truth_events.append({"event_id": str(eid), "mouth_index": mi, "day": day, "planted_joint": False, "km_band": "10 to 25 km"})
        eid += 1
    for k in range(8):
        day = int(rng.integers(0, nd))
        events.append((str(eid), str(dates[day]), 39.0 + 0.1 * k, 33.0 + 0.2 * k, "fluvial"))
        truth_events.append({"event_id": str(eid), "mouth_index": -1, "day": day, "planted_joint": False, "km_band": "inland"})
        eid += 1
    write_csv(os.path.join(out_dir, "events_reaches.csv"), header_of(C.P1_EVENTS_REACHES),
              [{"event_id": e[0], "date": e[1], "lat": "%.4f" % e[2], "lon": "%.4f" % e[3], "province": "Synthetic", "class": e[4],
                "headline": 0} for e in events])
    truth = {"seed": int(seed), "n_mouths": m, "series": os.path.basename(series_path), "generator": SCRIPT, "mouths": [],
             "known_copula": [], "events": truth_events, "gesla_gauges": [g[0] for g in gauges], "detected_dates": list(DETECTED),
             "definitions": {
                 "null": "Q pulses independent of the water level (seasonal pulse rate peaking in late February, spring-peaked base flow)",
                 "moderate": "each storm peak of the mouth's station (0.97 quantile of the storm anomaly, local maximum) triggers a Q pulse "
                             "at lag_true with probability pi = 0.5, its size linked to the storm intensity by a Gumbel copula theta 1.5",
                 "strong": "as moderate with pi = 0.8 and theta 2.5",
                 "known": "isolated 3-day storms every 40 +- 5 days; the H peak is 0.35 plus the GPD(0.15, 0.1) quantile of V and the Q pulse "
                          "at lag_true is 200 exp(1.5 + 0.8 Phi^-1(U)) with (U, V) from a Gumbel copula of theta, on a deterministic base "
                          "flow of about 0.5 m3 s-1; no tide term, so the S_H sample of (Q_win, TWLd) carries that Gumbel copula by "
                          "construction (the ranks of Q_win are the ranks of the pulse sizes)"}}
    for r in MOUTHS:
        i = r[0]
        truth["mouths"].append({"index": i, "hyriv": int(hyriv[i]), "sea": r[1], "in_turkiye": r[2], "set_a": r[3],
                                "set_b": int(set_b[i]), "dam_flag": r[6], "glofas_paired": r[7], "station_group": r[8],
                                "p1_station": int(p1_station[i]), "kind": r[9], "pi": r[10], "theta": r[11],
                                "tau_copula": (1.0 - 1.0 / r[11]) if r[11] > 1 else 0.0, "lag_true": r[12], "tide_amplitude_m": r[13],
                                "injected": r[9] in ("moderate", "strong", "known"), "upland_km2": float(upland[i]),
                                "lagoon_sens_excluded": i in LAGOON_SENS, "n_storms": int(storms[r[8]]["days"].size),
                                "q_efolding_d": None if not np.isfinite(tau_e_all[i]) else float(tau_e_all[i])})
        if r[9] == "known":
            truth["known_copula"].append({"index": i, "hyriv": int(hyriv[i]), "family": "gumbel", "theta": r[11],
                                          "tau": 1.0 - 1.0 / r[11], "lag_true": r[12], "pair": "Q_TWLd", "sample": "S_H",
                                          "n_storms": int(storms[r[8]]["days"].size)})
    truth_path = os.path.join(out_dir, "truth_%d.json" % seed)
    with open(truth_path, "w", encoding="utf-8") as f:
        json.dump(truth, f, indent=1, ensure_ascii=False)
    log("generated %s (%d mouths, %d days) and %s" % (series_path, m, nd, os.path.basename(truth_path)))
    return series_path, truth_path


# ================================================================================================ bench helpers
def snapshot(folder):
    out = {}
    for p in sorted(glob.glob(os.path.join(folder, "*"))):
        if os.path.isfile(p):
            st = os.stat(p)
            h = hashlib.sha256()
            with open(p, "rb") as f:
                for blk in iter(lambda: f.read(1 << 20), b""):
                    h.update(blk)
            out[os.path.basename(p)] = {"bytes": st.st_size, "mtime": st.st_mtime, "sha256": h.hexdigest()}
    return out


def snapshot_diff(a, b):
    added = sorted(set(b) - set(a))
    removed = sorted(set(a) - set(b))
    changed = sorted(k for k in set(a) & set(b) if a[k]["sha256"] != b[k]["sha256"] or a[k]["mtime"] != b[k]["mtime"])
    return {"added": added, "removed": removed, "changed": changed}


def run_driver(args_list, tag, timeout=None):
    t0 = time.time()
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    p = subprocess.run([sys.executable] + args_list, capture_output=True, text=True, env=env, cwd=C.P2, timeout=timeout)
    dt = time.time() - t0
    log("%s: exit %d in %.1f s" % (tag, p.returncode, dt))
    if p.returncode not in (0, 2, 3):
        log("%s stderr tail: %s" % (tag, (p.stderr or "")[-2000:]))
    return {"tag": tag, "returncode": p.returncode, "seconds": dt, "stdout_tail": (p.stdout or "")[-1500:],
            "stderr_tail": (p.stderr or "")[-1500:], "command": " ".join(args_list)}


def table(root, name):
    files = sorted(glob.glob(os.path.join(root, name.replace("_v1.csv", "_v1*.csv"))))
    if not files:
        return []
    with open(files[-1], encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def table_bytes(root):
    out = {}
    for p in sorted(glob.glob(os.path.join(root, "*.csv"))):
        with open(p, "rb") as f:
            out[os.path.basename(p)] = f.read()
    return out


def chunk_arrays(cache):
    out = {}
    for p in sorted(glob.glob(os.path.join(cache, "*_v1.npz"))):
        with np.load(p, allow_pickle=False) as z:
            if "data" in z.files:
                out[os.path.basename(p)] = z["data"].tobytes()
    return out


def timings(cache, label):
    """Seconds per replicate index from the chunk timing files of one engine label."""
    out = {}
    for p in sorted(glob.glob(os.path.join(cache, "*_%s_chunk*_timing.json" % label))):
        with open(p, encoding="utf-8") as f:
            d = json.load(f)
        for k, s in enumerate(d["seconds"]):
            out[d["b0"] + k] = float(s)
    return out


def _f(v, d=np.nan):
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


# ================================================================================================ K1 runtime projection
def k1_projection(units, plan):
    """Compute plan K1 rebuilt from the projection items of tables/p2_compute_trial_v2.csv with the bench unit costs (spec 4.9, G1-5):
    every item keeps the trial's implicit scale (its hours divided by count x unit), the K1 levers are applied to the primary nulls and
    bootstraps (199 replicates at depth full, the rest at depth nj) and to the P3 bootstrap (T_K and the second pair in b < 199), and the
    mapped unit costs are replaced by the bench measurements scaled to 59 mouths and 15,706 days. The same formulas with the trial's own
    units reproduce the plan totals (method check)."""
    rows = [r for r in csv.DictReader(open(C.OUTPUTS["COMPUTE_TRIAL_V2"], encoding="utf-8")) if r["record_type"] == "projection_item"]
    out = {"items": [], "P2_hours": 0.0, "P3_hours": 0.0, "P2_hours_trial_units": 0.0, "P3_hours_trial_units": 0.0}
    for r in rows:
        sec, item = r["section"], r["item"]
        count, u_t, h_t = float(r["count_central"]), float(r["unit_seconds_central"]), float(r["hours_central"])
        scale = h_t * 3600.0 / (count * u_t) if count * u_t > 0 else 1.0
        low = item.lower()

        def hours(u_full, u_nj, u_other=None, mode="plain"):
            if mode == "lever":
                s = 199 * u_full + max(count - 199, 0) * u_nj
            elif mode == "triple":
                s = count * 3 * u_full
            elif mode == "rerun":
                s = count * (3 * 199 * u_full + (999 + 999 + 1000 - 3 * 199) * u_nj)
            elif mode == "p3lever":
                s = 199 * u_full + max(count - 199, 0) * u_nj
            else:
                s = count * (u_other if u_other is not None else u_full)
            return scale * s / 3600.0

        mapped, mode, u_new, u_old = True, "plain", None, u_t
        if sec == "P2":
            # the items with a rule of their own are tested before the lever rule, which would otherwise capture the power
            # verification (unit above 1 s at 29,970 replicates)
            if "verification with full n1 nulls" in low or "h4a" in low:
                # the H4a bootstrap beyond replicate 199 and the power verification nulls run at depth nj in this implementation, a
                # saving the plan does not take: the bench path uses the nj unit, the method check keeps the plan's full-chain unit
                mode, u_new, u_old = "plain", (None, None, units["p2_nj"]), (None, None, u_t)
            elif abs(u_t - 1.9018) < 0.01:
                mode, u_new, u_old = "plain", (None, None, units["p2_inject"]), (None, None, u_t)
            elif u_t > 1.0 and count >= 999:
                mode, u_new, u_old = "lever", (units["p2_full"], units["p2_nj"]), (u_t, 0.0605605)
            elif abs(u_t - 4.17308) < 0.01:
                mode, u_new, u_old = "triple", (units["p2_full"], None), (u_t / 3.0, None)
            elif abs(u_t - 3339.86) < 1.0:
                mode, u_new, u_old = "rerun", (units["p2_full"], units["p2_nj"]), (1.39404, 0.0605605)
            elif u_t < 0.1 and "inner" in low:
                mode, u_new, u_old = "plain", (None, None, units["p2_nj"]), (None, None, u_t)
            elif u_t > 1.0:
                mode, u_new, u_old = "plain", (None, None, units["p2_full"]), (None, None, u_t)
            else:
                mapped = False
        else:
            if "observed marginals" in low:
                mode, u_new, u_old = "plain", (None, None, units["p3_observed"]), (None, None, u_t)
            elif "n1 null of sample tau" in low:
                mode, u_new, u_old = "plain", (None, None, units["p2_tau"]), (None, None, u_t)
            elif "t_and,null median" in low:
                mode, u_new, u_old = "plain", (None, None, units["p3_tnull"]), (None, None, u_t)
            elif "water-year bootstrap of t and a bands" in low:
                mode, u_new, u_old = "p3lever", (units["p3_full"], units["p3_reduced"]), (u_t, u_t * 0.35)
            elif "bootstrap and t_and,null screened" in low:
                mode = "plain"
                u_new = (None, None, units["p3_reduced"] + units["p3_tnull"])
                u_old = (None, None, u_t)
            else:
                mapped = False
        if not mapped:
            h_new, h_check = h_t, h_t
        else:
            if mode in ("lever", "p3lever", "rerun"):
                h_new = hours(u_new[0], u_new[1], mode=mode)
                h_check = hours(u_old[0], u_old[1], mode=mode)
            elif mode == "triple":
                h_new = hours(u_new[0], None, mode=mode)
                h_check = hours(u_old[0], None, mode=mode)
            else:
                h_new = hours(None, None, u_new[2], "plain")
                h_check = hours(None, None, u_old[2], "plain")
        out["items"].append({"section": sec, "item": item, "count": count, "hours_trial": h_t, "hours_bench_units": h_new,
                             "hours_trial_units_k1": h_check, "mapped": mapped, "mode": mode})
        out["%s_hours" % sec] += h_new
        out["%s_hours_trial_units" % sec] += h_check
    sp = plan["speedup_min"]
    out["total_hours"] = out["P2_hours"] + out["P3_hours"]
    out["total_hours_trial_units"] = out["P2_hours_trial_units"] + out["P3_hours_trial_units"]
    out["total_hours_2_workers"] = out["P2_hours"] / sp["P2"] + out["P3_hours"] / sp["P3"]
    out["total_hours_2_workers_trial_units"] = out["P2_hours_trial_units"] / sp["P2"] + out["P3_hours_trial_units"] / sp["P3"]
    out["plan_single_process_h"] = plan["projected_wall_hours"]["single_process_central"]["P2_plus_P3"]
    out["plan_2_workers_h"] = plan["projected_wall_hours"]["two_workers_min_speedup_central"]
    out["ratio_2_workers"] = out["total_hours_2_workers"] / out["plan_2_workers_h"]
    out["ratio_single"] = out["total_hours"] / out["plan_single_process_h"]
    out["method_check_ratio_2_workers"] = out["total_hours_2_workers_trial_units"] / out["plan_2_workers_h"]
    return out


def bench_units(p2_root, p3_root, n_mouths, n_days, args):
    """Bench unit costs scaled to the real problem (59 set-A mouths, 15,706 days of W1)."""
    u = {}
    sm = json.load(open(sorted(glob.glob(os.path.join(p2_root, "cache", "p2_run_summary_v1*.json")))[-1], encoding="utf-8"))
    eng = sm["engine"]
    fm = 59.0 / n_mouths
    fd = 15706.0 / n_days
    n1 = [v for k, v in eng.items() if k.startswith("S00_N1_")][0]
    u["p2_full"] = n1["mean_s_depth1"] * fm * fd
    nj = n1["mean_s_depth0"] or (n1["mean_s_depth1"] * 0.05)
    u["p2_nj"] = nj * fm * fd
    tau = [v for k, v in eng.items() if "N1tau" in k]
    u["p2_tau"] = (tau[0]["mean_s_depth1"] if tau else n1["mean_s_depth1"] * 0.1) * fm * fd
    pw = [v for k, v in eng.items() if "POWER" in k]
    u["p2_inject"] = (pw[0]["mean_s_depth0"] or pw[0]["mean_s_depth1"]) * fm * fd if pw else 1.9018
    u["p2_inner_per_replicate"] = ([v for k, v in eng.items() if "INNER" in k][0]["mean_s_depth0"] * fm * fd) if any("INNER" in k for k in eng) else np.nan
    if p3_root and os.path.isdir(os.path.join(p3_root, "cache")):
        js = sorted(glob.glob(os.path.join(p3_root, "cache", "p2_jrp_run_summary_v1*.json")))
        sm3 = json.load(open(js[-1], encoding="utf-8"))
        e3 = sm3["engine"]
        tn = [v for k, v in e3.items() if "TNULL" in k][0]
        u["p3_tnull"] = tn["mean_s_depth1"] * 59.0 / max(sm3["B"]["TNULL"], 1)
        bt = timings(os.path.join(p3_root, "cache"), "BOOT")
        bsec = sm3["B"]["B_secondary"]
        binner = sm3["B"]["B_inner_boot"]
        full = [s for b, s in bt.items() if binner <= b < bsec] or [s for b, s in bt.items() if b < bsec]
        red = [s for b, s in bt.items() if b >= bsec]
        u["p3_full"] = float(np.mean(full)) * fm if full else np.nan
        u["p3_reduced"] = float(np.mean(red)) * fm if red else u["p3_full"] * 0.5
        u["p3_inner_replicate"] = float(np.mean([s for b, s in bt.items() if b < binner])) * fm if binner else np.nan
        u["p3_observed"] = sm3["timing"].get("observed_S00_s", np.nan) * fm
    return u


# ================================================================================================ bench
class BenchRootError(Exception):
    """The requested bench root cannot be used (R2, 14 September 2026)."""


def bench_run_root(args):
    """Run folder of a bench run (R2, 14 September 2026): --out as given; with --scratch a new folder under the session root
    SCRATCH/p2bench, refused (BenchRootError) when the scratch folder does not exist or when --durable is given as well; otherwise
    a new folder under the durable root p2_config.BENCH inside the workspace (the default, so a later session reruns the bench)."""
    stamp = "bench_%d_%s" % (args.seed, time.strftime("%Y%m%d_%H%M%S"))
    if args.out:
        return args.out
    if getattr(args, "scratch", False):
        if getattr(args, "durable", False):
            raise BenchRootError("--scratch and --durable name two different roots; give one of them")
        if not os.path.isdir(C.SCRATCH):
            raise BenchRootError("--scratch: the session scratch folder %s does not exist (source %s); set P2_SCRATCH to this "
                                 "session's scratch folder, or drop --scratch to use the durable root %s"
                                 % (C.SCRATCH, C.SCRATCH_SOURCE, R.BENCH_ROOT_DURABLE))
        return R.BENCH_ROOT + "/" + stamp
    return R.BENCH_ROOT_DURABLE + "/" + stamp


def lc_recovery_verdict(lag_true, lc, min_mouths=4, rho_min=0.5, offset_band=(0.0, 5.0)):
    """V5: the l_c recovery rule of design 8.4 (docstring section 'Truth and tolerance of the l_c recovery check'). lag_true and lc
    are the injected onset lags and the centroid lags of the injected set-A mouths with a finite value. ok needs at least min_mouths
    mouths, a FINITE Spearman correlation of at least rho_min and a median offset lc - lag_true inside offset_band."""
    lt = np.asarray(lag_true, float)
    lcv = np.asarray(lc, float)
    keep = np.isfinite(lt) & np.isfinite(lcv)
    lt, lcv = lt[keep], lcv[keep]
    n = int(lt.size)
    rho = np.nan
    if n >= 2 and np.unique(lt).size > 1 and np.unique(lcv).size > 1:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rho = float(stats.spearmanr(lt, lcv).statistic)
    off = lcv - lt
    med = float(np.median(off)) if n else np.nan
    ok = bool(n >= min_mouths and np.isfinite(rho) and rho >= rho_min and np.isfinite(med) and offset_band[0] <= med <= offset_band[1])
    reason = ("ok" if ok else "; ".join(r for r, bad in (("fewer than %d mouths" % min_mouths, n < min_mouths),
                                                          ("Spearman correlation not finite", not np.isfinite(rho)),
                                                          ("Spearman correlation below %.2f" % rho_min, np.isfinite(rho) and rho < rho_min),
                                                          ("median offset outside [%.1f, %.1f] d" % offset_band,
                                                           not (np.isfinite(med) and offset_band[0] <= med <= offset_band[1])))
                                    if bad))
    return {"ok": ok, "n": n, "rho": rho, "median_offset": med, "min_offset": float(np.min(off)) if n else np.nan,
            "max_offset": float(np.max(off)) if n else np.nan, "reason": reason}


def fdr_count_verdict(n_null, n_flagged_null, n_flagged, q=0.10, max_fail_prob=0.01):
    """V5: the false-discovery rule of the bench (docstring section 'Truth and tolerance of the false-discovery check'): the number of
    flagged non-injected mouths against the binomial bound k_max, the smallest k with P(Binomial(n_null, q) > k) <= max_fail_prob.
    Returns ok, k_max, the per-run failure probability under independence, the Markov bound without independence and the FDP."""
    n_null, n_flagged_null, n_flagged = int(n_null), int(n_flagged_null), int(n_flagged)
    k_max = 0
    while k_max < n_null and stats.binom.sf(k_max, n_null, q) > max_fail_prob:
        k_max += 1
    p_fail = float(stats.binom.sf(k_max, n_null, q))
    markov = float(min(1.0, n_null * q / (k_max + 1))) if n_null else 0.0
    fdp = n_flagged_null / n_flagged if n_flagged else 0.0
    return {"ok": bool(n_flagged_null <= k_max), "k_max": int(k_max), "n_null": n_null, "n_flagged_null": n_flagged_null,
            "n_flagged": n_flagged, "q": float(q), "fail_prob_independent": p_fail, "fail_bound_markov": markov, "fdp": float(fdp)}


def check(report, name, truth, result, ok, **extra):
    row = {"check": name, "truth": truth, "result": result, "ok": bool(ok)}
    row.update(extra)
    report["checks"].append(row)
    log("CHECK %-52s %s | truth: %s | result: %s" % (name, "ok" if ok else "FAIL", truth, result))
    return row


def main(argv=None):
    t_start = time.time()
    ap = argparse.ArgumentParser(description="synthetic mouth generator and end-to-end bench of the drivers 79, 80 and 81")
    ap.add_argument("--seed", type=int, default=20260911)
    ap.add_argument("--out", default=None)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--B", type=int, default=199, help="P2 nulls and bootstrap")
    ap.add_argument("--B-secondary", type=int, default=99)
    ap.add_argument("--B-screen", type=int, default=99)
    ap.add_argument("--N-inner", type=int, default=19)
    ap.add_argument("--B-perm", type=int, default=999)
    ap.add_argument("--n-inj", type=int, default=10)
    ap.add_argument("--n-full", type=int, default=2)
    ap.add_argument("--B-power-full", type=int, default=49)
    ap.add_argument("--B-p3-boot", type=int, default=99)
    ap.add_argument("--B-tnull", type=int, default=49)
    ap.add_argument("--B-p3-secondary", type=int, default=49)
    ap.add_argument("--B-inner-boot", type=int, default=5)
    ap.add_argument("--B-pcvm", type=int, default=49)
    ap.add_argument("--chunk", type=int, default=50)
    ap.add_argument("--id-B", type=int, default=49, help="replicates of the identity and resume runs")
    ap.add_argument("--configs", default="S00,S01,S02,S03,S04,S15")
    ap.add_argument("--generate-only", action="store_true")
    ap.add_argument("--skip-p3", action="store_true")
    ap.add_argument("--skip-identity", action="store_true")
    ap.add_argument("--input", default=None, help="an existing input folder (skips the generation)")
    ap.add_argument("--durable", action="store_true", help="the default since 14 September 2026 (kept so that older commands run): "
                                                            "the run folder under the durable bench root p2_config.BENCH")
    ap.add_argument("--scratch", action="store_true", help="write the run folder under the session root SCRATCH/p2bench instead "
                                                            "(p2_config.SCRATCH, named by P2_SCRATCH in a later session)")
    args = ap.parse_args(sys.argv[1:] if argv is None else argv)
    try:
        run = bench_run_root(args)
    except BenchRootError as exc:
        log("refused: %s" % exc)
        print(str(exc), file=sys.stderr)
        return 2
    os.makedirs(run, exist_ok=True)
    log("=== %s start: seed %d, run folder %s (root rule: %s; scratch source %s)"
        % (VERSION, args.seed, run, "--out" if args.out else ("--scratch" if args.scratch else "durable default"), C.SCRATCH_SOURCE))
    report = {"script": SCRIPT, "version": VERSION, "seed": args.seed, "created": time.strftime("%Y-%m-%d %H:%M:%S"), "run_folder": run,
              "arguments": vars(args), "checks": [], "runs": [], "details": {}, "master_seed": R.MASTER_SEED,
              "root_rule": {"out": args.out, "scratch": bool(args.scratch), "scratch_folder": C.SCRATCH,
                            "scratch_source": C.SCRATCH_SOURCE, "durable_root": R.BENCH_ROOT_DURABLE},
              "note": "synthetic data only (the checks need a known truth; D9 itself is met from 11 September 2026, p2_config.D9); "
                      "no real value is read and no file under tables/ is written"}
    tables_before = snapshot(C.TABLES)
    if args.input:
        series = sorted(glob.glob(os.path.join(args.input, "synthetic_series_*.npz")))[-1]
        truth_path = sorted(glob.glob(os.path.join(args.input, "truth_*.json")))[-1]
    else:
        series, truth_path = generate(args.seed, os.path.join(run, "input"))
    truth = json.load(open(truth_path, encoding="utf-8"))
    report["details"]["series"] = series
    report["details"]["truth"] = truth_path
    if args.generate_only:
        json.dump(report, open(os.path.join(run, "bench_report_%d.json" % args.seed), "w", encoding="utf-8"), indent=1)
        return 0
    # ---------------------------------------------------------------- structure against the real file (structure only)
    real = R.inspect_structure(R.REAL_SERIES[0])
    syn = R.inspect_structure(series)
    cmp = R.compare_structure(real, syn, 77, truth["n_mouths"])
    check(report, "structure of the synthetic series", "the keys, dtypes and ndim of cache/p2_mouth_series_v2.npz (mouth axis aside)",
          "%d keys against %d, %d mismatches" % (cmp["n_keys_other"], cmp["n_keys_reference"], len(cmp["mismatches"])), cmp["ok"],
          mismatches=cmp["mismatches"])
    for name, path in (("master table", "p2_outlets_master_v4.csv"), ("tide p99 table", "p2_tide_p99_v1.csv"),
                       ("GESLA gauge list", "p2_gesla_gauges_v1.csv"), ("catalogue", "events_reaches.csv")):
        real_path = {"p2_outlets_master_v4.csv": C.OUTPUTS["OUTLETS_MASTER_V4"], "p2_tide_p99_v1.csv": C.OUTPUTS["TIDE_P99"],
                     "p2_gesla_gauges_v1.csv": C.OUTPUTS["GESLA_GAUGES"], "events_reaches.csv": C.P1_EVENTS_REACHES}[path]
        a, b = header_of(real_path), header_of(os.path.join(os.path.dirname(series), path))
        check(report, "columns of the synthetic %s" % name, "the columns of %s" % os.path.basename(real_path),
              "%d columns, equal %s" % (len(b), a == b), a == b)
    # ---------------------------------------------------------------- D9 gate refusals
    gate_runs = []
    for script, extra in (("79_p2_run_dependence.py", []), ("80_p2_run_jrp.py", ["--p2-root", run]), ("81_p2_run_validation.py", [])):
        gate_runs.append(run_driver([C.CODE + "/" + script, "--series", R.REAL_SERIES[0], "--out-root", run + "/refused"] + extra,
                                    "gate refusal %s" % script))
    gate_runs.append(run_driver([C.CODE + "/79_p2_run_dependence.py", "--series", series, "--out-root", C.TABLES],
                                "output root refusal (tables/)"))
    report["runs"] += gate_runs
    check(report, "D9 gate refusals", "the drivers refuse the real series without --paper1-submitted and refuse tables/ for a synthetic "
          "input (exit code 2)", {g["tag"]: g["returncode"] for g in gate_runs}, all(g["returncode"] == 2 for g in gate_runs))
    # ---------------------------------------------------------------- P2, P3, P4
    p2_root, p3_root, p4_root = run + "/p2", run + "/p3", run + "/p4"
    cmd79 = [C.CODE + "/79_p2_run_dependence.py", "--series", series, "--out-root", p2_root, "--config", args.configs,
             "--B-null", str(args.B), "--B-boot", str(args.B), "--B-secondary", str(args.B_secondary), "--B-screen", str(args.B_screen),
             "--N-inner", str(args.N_inner), "--B-perm", str(args.B_perm), "--workers", str(args.workers), "--chunk", str(args.chunk),
             "--power", "--n-inj", str(args.n_inj), "--n-full", str(args.n_full), "--B-power-full", str(args.B_power_full)]
    r79 = run_driver(cmd79, "P2 (79) main run")
    report["runs"].append(r79)
    r80 = r81 = None
    if not args.skip_p3 and r79["returncode"] == 0:
        cmd80 = [C.CODE + "/80_p2_run_jrp.py", "--series", series, "--p2-root", p2_root, "--out-root", p3_root, "--config", "S00",
                 "--B-boot", str(args.B_p3_boot), "--B-tnull", str(args.B_tnull), "--B-secondary", str(args.B_p3_secondary),
                 "--B-inner-boot", str(args.B_inner_boot), "--B-pcvm", str(args.B_pcvm), "--workers", str(args.workers),
                 "--chunk", str(args.chunk)]
        r80 = run_driver(cmd80, "P3 (80) run")
        report["runs"].append(r80)
    cmd81 = [C.CODE + "/81_p2_run_validation.py", "--series", series, "--out-root", p4_root, "--radius-km", "10,25",
             "--n-chance", "1000", "--B-perm", str(min(args.B_perm, 999))]
    r81 = run_driver(cmd81, "P4 (81) run")
    report["runs"].append(r81)
    check(report, "drivers run end to end on the synthetic set", "exit code 0 from 79, 80 and 81",
          {x["tag"]: x["returncode"] for x in (r79, r80, r81) if x}, all(x["returncode"] == 0 for x in (r79, r80, r81) if x))
    # ---------------------------------------------------------------- recovery of the injected dependence
    mouth = [r for r in table(p2_root, "p2_dependence_mouth_v1.csv") if r.get("config_id") == "S00"]
    by_hy = {int(r["hyriv"]): r for r in mouth if r.get("hyriv")}
    inj = [t for t in truth["mouths"] if t["set_a"] and t["injected"]]
    nul = [t for t in truth["mouths"] if t["set_a"] and not t["injected"]]
    det = [(t["hyriv"], by_hy.get(t["hyriv"], {}).get("N1_bh"), _f(by_hy.get(t["hyriv"], {}).get("E")), t["kind"], t["lag_true"],
            _f(by_hy.get(t["hyriv"], {}).get("lc_unrounded"))) for t in inj]
    share = float(np.mean([d[1] == "1" for d in det])) if det else np.nan
    e_ok = all(d[2] > 1 for d in det if np.isfinite(d[2]))
    check(report, "injected dependence recovered", "at least 80 % of the injected set-A mouths Benjamini-Hochberg significant under N1 "
          "and every one with E > 1", "%d of %d flagged (share %.2f), E > 1 at every injected mouth %s" % (sum(d[1] == "1" for d in det),
                                                                                                          len(det), share, e_ok),
          share >= 0.8 and e_ok, per_mouth=[{"hyriv": d[0], "bh": d[1], "E": d[2], "kind": d[3], "lag_true": d[4], "lc": d[5]} for d in det])
    # ---------------------------------------------------------------- centroid lag l_c recovery (design 8.4)
    # The generator convolves a recession after the onset, so the tau-weighted centroid lag sits a few days after lag_true by
    # construction and an equality check on lag_true would fail by design (integration review). The testable form is therefore the
    # rank agreement of l_c with the injected onset lag over the injected set-A mouths plus a band on the median offset.
    lc_rows = [{"hyriv": d[0], "kind": d[3], "lag_true": _f(d[4]), "lc": d[5]} for d in det
               if np.isfinite(_f(d[4])) and np.isfinite(d[5])]
    lcv_ = lc_recovery_verdict([r["lag_true"] for r in lc_rows], [r["lc"] for r in lc_rows])
    check(report, "centroid lag l_c recovery", "over the injected set-A mouths (at least 4) the Spearman correlation of l_c with the "
          "injected onset lag is finite and at least 0.5, and the median of l_c minus lag_true lies in 0 to 5 d (the recession after "
          "the onset moves the centroid later by construction, so no equality with lag_true is asserted; V5: a NaN correlation fails)",
          "%d mouths, Spearman %.3f, median offset %.2f d, offsets %.2f to %.2f d (%s)"
          % (lcv_["n"], lcv_["rho"], lcv_["median_offset"], lcv_["min_offset"], lcv_["max_offset"], lcv_["reason"]), lcv_["ok"],
          per_mouth=lc_rows, verdict=lcv_)
    flagged_null = [t["hyriv"] for t in nul if by_hy.get(t["hyriv"], {}).get("N1_bh") == "1"]
    n_flagged = sum(1 for t in truth["mouths"] if t["set_a"] and by_hy.get(t["hyriv"], {}).get("N1_bh") == "1")
    fv = fdr_count_verdict(len(nul), len(flagged_null), n_flagged, q=0.10)
    check(report, "non-injected mouths not flagged beyond the FDR level", "the number of flagged non-injected set-A mouths is at most "
          "k_max, the smallest k with P(Binomial(m0, 0.10) > k) <= 0.01 (m0 the non-injected set-A mouths; per-run failure "
          "probability under independence stated in the result; V5, replaces FDP <= 0.10 of a single run)",
          "%d of %d non-injected mouths flagged, k_max %d (failure probability %.4f under independence, Markov bound %.3f); FDP %.3f "
          "(%d of %d flagged mouths are null, reported only)" % (fv["n_flagged_null"], fv["n_null"], fv["k_max"],
                                                                 fv["fail_prob_independent"], fv["fail_bound_markov"], fv["fdp"],
                                                                 fv["n_flagged_null"], fv["n_flagged"]), fv["ok"],
          flagged_null=flagged_null, n_null=len(nul), verdict=fv)
    # ---------------------------------------------------------------- known copula parameters
    if r80 and r80["returncode"] == 0:
        jrp = table(p3_root, "p2_jrp_v1.csv")
        cop = table(p3_root, "p2_jrp_copula_v1.csv")
        rows_k = []
        for k in truth["known_copula"]:
            j = [r for r in jrp if int(_f(r["hyriv"], -1)) == k["hyriv"] and r["pair"] == k["pair"] and r["sample"] == k["sample"] and
                 r["level"] == "1yr"]
            c = [r for r in cop if int(_f(r["hyriv"], -1)) == k["hyriv"] and r["pair"] == k["pair"] and r["sample"] == k["sample"]]
            if not j or not c:
                rows_k.append({"hyriv": k["hyriv"], "note": "no fitted row"})
                continue
            j, c = j[0], c[0]
            th, lo, hi = _f(j.get("theta")), _f(j.get("theta_lo")), _f(j.get("theta_hi"))
            fam_ok = c["selected"] == "gumbel" or c.get("alternative") == "gumbel"
            inside = np.isfinite(lo) and np.isfinite(hi) and lo <= k["theta"] <= hi
            # the sampling error of the maximum pseudo-likelihood Gumbel fit at theta_true and this sample size, by simulation: a
            # 90 % bootstrap band is centred on the estimate and therefore misses theta_true in about one realisation in ten, so
            # band coverage at two mouths is reported but is not the pass criterion (it would fail about 19 % of runs by construction)
            from p2lib import marginals_copulas as MC
            n_s = int(_f(c.get("n"), 0))
            g = R.rng_for(R.MASTER_SEED, R.PHASE["BENCH"], 0, R.KIND["CVM"], k["hyriv"] % 1000, 0)
            sims = []
            for _ in range(200):
                Ub = MC.pseudo_observations(CJ.get_copula("gumbel").sample(k["theta"], max(n_s, 30), g), g)
                sims.append(float(MC.family("gumbel").fit(Ub)[0][0]))
            sd = float(np.std(sims, ddof=1))
            z = (th - k["theta"]) / sd if sd > 0 else np.nan
            rows_k.append({"hyriv": k["hyriv"], "theta_true": k["theta"], "theta": th, "theta_lo": lo, "theta_hi": hi,
                           "selected": c["selected"], "alternative": c.get("alternative"), "tau": _f(c.get("tau")),
                           "tau_true": k["tau"], "family_ok": fam_ok, "theta_in_band": bool(inside), "n": n_s,
                           "sd_simulated": sd, "z_against_theta_true": z, "within_3_sd": bool(abs(z) <= 3.0) if np.isfinite(z) else False,
                           "relative_error": (th - k["theta"]) / k["theta"] if k["theta"] else np.nan})
        ok = bool(rows_k) and all(r.get("family_ok") and r.get("within_3_sd") for r in rows_k)
        check(report, "known copula parameters recovered", "at the two known mouths the S_H fit of (Q, TWLd) selects the Gumbel family "
              "(or names it in the structural range) and the fitted theta lies within 3 standard errors of theta_true, the standard "
              "error taken from 200 simulated Gumbel samples of the same size; the 90 % water-year bootstrap band is reported beside",
              rows_k, ok, detail=rows_k)
    # ---------------------------------------------------------------- sensitivity table records (V6: driver 79 v4 and driver 80 v5)
    sens2 = table(p2_root, "p2_sensitivity_v1.csv")
    cfg_ids = sorted({r["config_id"] for r in sens2 if r.get("statistic") not in (None, "", "all")})
    storm_missing = [c for c in cfg_ids
                     if not ({"pooled_E_storm", "bh_share_N3"} <= {r["statistic"] for r in sens2 if r["config_id"] == c})]
    check(report, "storm-scale sensitivity rows written", "every P2 sensitivity configuration of the bench carries pooled_E_storm and "
          "bh_share_N3 rows (driver 79 v4; spec r9 reading of the statistic list of 4.8)",
          "%d configurations (%s), missing in %s" % (len(cfg_ids), ", ".join(cfg_ids), storm_missing or "none"),
          bool(cfg_ids) and not storm_missing)
    summ79 = sorted(glob.glob(os.path.join(p2_root, "cache", "p2_run_summary_v1*.json")))
    report["details"]["tau_null_reused"] = json.load(open(summ79[-1], encoding="utf-8")).get("tau_null_reused") if summ79 else None
    report["details"]["tau_null_files"] = sorted(os.path.basename(x) for x in glob.glob(os.path.join(p2_root, "cache",
                                                                                                  "p2_p3_tau_null_*.npz")))
    if r80 and r80["returncode"] == 0:
        metas80 = sorted(glob.glob(os.path.join(p3_root, "p2_sensitivity_v1*_meta.json")))
        m80 = json.load(open(metas80[-1], encoding="utf-8")) if metas80 else {}
        ok_c = (m80.get("sensitivity_rows_complete") is True and m80.get("n_rows_p2_read") == len(sens2) and
                int(m80.get("n_rows_p3_written") or 0) > 0 and len(table(p3_root, "p2_sensitivity_v1.csv")) ==
                len(sens2) + int(m80.get("n_rows_p3_written") or 0))
        check(report, "P3 sensitivity table complete from the rows read", "driver 80 meta: sensitivity_rows_complete true, "
              "n_rows_p2_read equal to the rows of the P2 table, P3 rows written, and the table holds both (driver 80 v5)",
              "complete %s, P2 rows read %s of %d, P3 rows %s, table rows %d" % (m80.get("sensitivity_rows_complete"),
                                                                             m80.get("n_rows_p2_read"), len(sens2),
                                                                             m80.get("n_rows_p3_written"),
                                                                             len(table(p3_root, "p2_sensitivity_v1.csv"))), ok_c)
    # ---------------------------------------------------------------- identity and resume
    if not args.skip_identity:
        base = [C.CODE + "/79_p2_run_dependence.py", "--series", series, "--config", "S00", "--B-null", str(args.id_B), "--B-boot",
                str(args.id_B), "--B-secondary", str(max(args.id_B // 2, 1)), "--N-inner", "0", "--no-h4a", "--B-perm", "199",
                "--chunk", str(max(args.id_B // 3, 5))]
        i2 = run_driver(base + ["--out-root", run + "/id_w2", "--workers", "2"], "identity run, 2 workers")
        i1 = run_driver(base + ["--out-root", run + "/id_w1", "--workers", "1"], "identity run, 1 worker")
        ir0 = run_driver(base + ["--out-root", run + "/id_resume", "--workers", "2", "--stop-after-chunks", "2"],
                         "interrupted run (test hook)")
        ir1 = run_driver(base + ["--out-root", run + "/id_resume", "--workers", "2", "--resume"], "resumed run")
        report["runs"] += [i2, i1, ir0, ir1]
        t2, t1, tr = table_bytes(run + "/id_w2"), table_bytes(run + "/id_w1"), table_bytes(run + "/id_resume")
        same_w = t2 and t2.keys() == t1.keys() and all(t2[k] == t1[k] for k in t2)
        same_r = t2 and t2.keys() == tr.keys() and all(t2[k] == tr[k] for k in t2)
        c2, cr = chunk_arrays(run + "/id_w2/cache"), chunk_arrays(run + "/id_resume/cache")
        c1 = chunk_arrays(run + "/id_w1/cache")
        same_chunk_w = c2 and c2.keys() == c1.keys() and all(c2[k] == c1[k] for k in c2)
        same_chunk_r = c2 and c2.keys() == cr.keys() and all(c2[k] == cr[k] for k in c2)
        check(report, "1-worker against 2-worker identity", "byte-identical tables and chunk arrays",
              "%d tables equal %s, %d chunk arrays equal %s" % (len(t2), same_w, len(c2), same_chunk_w), bool(same_w and same_chunk_w))
        check(report, "checkpoint resume identity", "an interrupted run (exit 3) resumed gives the tables and chunk arrays of the "
              "uninterrupted run", "interrupt exit %d, resume exit %d, tables equal %s, chunk arrays equal %s" %
              (ir0["returncode"], ir1["returncode"], same_r, same_chunk_r),
              bool(same_r and same_chunk_r and ir0["returncode"] == 3 and ir1["returncode"] == 0))
    # ---------------------------------------------------------------- runtime against plan K1
    try:
        n_m = len([t for t in truth["mouths"] if t["set_a"]])
        units = bench_units(p2_root, p3_root if (r80 and r80["returncode"] == 0) else None, n_m, 15706, args)
        plan = R.load_plan()
        proj = k1_projection(units, plan)
        report["details"]["bench_units_scaled_s"] = units
        report["details"]["k1_projection"] = {k: v for k, v in proj.items() if k != "items"}
        report["details"]["k1_projection_items"] = proj["items"]
        ok = 0.5 <= proj["ratio_2_workers"] <= 2.0
        check(report, "bench runtime scaled to the real problem against plan K1", "the K1 projection rebuilt with the bench unit costs "
              "lies within a factor of 2 of the plan (37.31 h at 2 workers, 72.32 h single process)",
              "%.1f h at 2 workers (ratio %.2f), %.1f h single process (ratio %.2f); the same formulas with the trial units give %.1f h "
              "(ratio %.2f)" % (proj["total_hours_2_workers"], proj["ratio_2_workers"], proj["total_hours"], proj["ratio_single"],
                                proj["total_hours_2_workers_trial_units"], proj["method_check_ratio_2_workers"]), ok)
    except Exception as exc:
        check(report, "bench runtime scaled to the real problem against plan K1", "a projection from the bench unit costs",
              "not computed: %s: %s" % (type(exc).__name__, exc), False)
    # ---------------------------------------------------------------- tables/ untouched
    tables_after = snapshot(C.TABLES)
    diff = snapshot_diff(tables_before, tables_after)
    ours = [f for f in diff["added"] + diff["changed"] if f.startswith(("p2_dependence", "p2_jrp", "p2_power", "p2_sensitivity", "p2_val"))]
    check(report, "no file written under tables/", "no result table of this bench in tables/ (the folder is left as it was)",
          "added %s, changed %s, removed %s" % (diff["added"], diff["changed"], diff["removed"]), not ours and not diff["removed"],
          detail=diff)
    # ---------------------------------------------------------------- informative summaries
    sea = [r for r in table(p2_root, "p2_dependence_sea_v1.csv") if r.get("config_id") == "S00"]
    report["details"]["sea_summary"] = [{k: r[k] for k in ("scope", "n_mouths", "n_blocks", "E_pooled", "E_pooled_lo", "E_pooled_hi",
                                                           "E_pooled_N1_p", "bh_share_N1")} for r in sea]
    pw = table(p2_root, "p2_power_v1.csv")
    report["details"]["power"] = [{k: r[k] for k in ("effect_tau", "scope", "achieved_tau_mean", "det_g2_a", "verification")}
                                  for r in pw if r.get("scope") == "national"]
    val = [r for r in table(p4_root, "p2_val_consistency_v1.csv") if r.get("row_type") == "summary"]
    report["details"]["validation"] = [{k: r[k] for k in ("radius_km", "period", "variable", "n_episodes", "hit_rate", "chance_rate",
                                                          "p_perm")} for r in val]
    sens = table(p2_root, "p2_sensitivity_v1.csv")
    report["details"]["sensitivity_rows"] = len(sens)
    report["details"]["sensitivity_material"] = [{k: r[k] for k in ("config_id", "statistic", "scope", "material", "rerun")}
                                                 for r in sens if r.get("material") == "1"]
    if r80 and r80["returncode"] == 0:
        jr = table(p3_root, "p2_jrp_v1.csv")
        report["details"]["headline_rivers"] = sorted({r["hyriv"] for r in jr if r.get("headline") == "1"})
        report["details"]["jrp_rows"] = len(jr)
    report["runtime_s"] = time.time() - t_start
    report["all_checks_ok"] = all(c["ok"] for c in report["checks"])
    path = os.path.join(run, "bench_report_%d.json" % args.seed)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(R._json_safe(report), f, indent=1, ensure_ascii=False)
    log("=== %s done in %.1f s: %d checks, %d failed; report %s" % (VERSION, report["runtime_s"], len(report["checks"]),
                                                                    sum(1 for c in report["checks"] if not c["ok"]), path))
    return 0 if report["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
