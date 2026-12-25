"""test_inference.py  Independent tests of p2lib/inference.py, version 2 (this study, compound flood drivers at the river mouths of
Türkiye).

Purpose
  The synthetic tests of the code design v1 for module inference (review/p2_code_design_v1.md, section 4, "synthetic_tests") and the
  checks the tester judged necessary for the spec definitions the module implements (design_spec_paper2_2026-09-11_r6.md, sections
  4.2 lag physics, 4.3, 4.7, 4.8, RQ4 and RQ5 of section 1, 5.2; D12, D16). Every check compares the module against a KNOWN truth
  computed here independently: hand-worked cases, brute-force definitions, closed forms, scipy references, the source definitions the
  module copies (compiled from their scripts with ast), or Monte Carlo sizes and coverages with stated tolerances (3 binomial standard
  errors unless stated otherwise). The module author is not trusted.

Spec sections covered
  4.3: Calendar indices (N1, N2, N3, N3b, water-year bootstrap), local p, replicate p, excess ratios, block weights, pooled E with its
  null test and bands, Benjamini-Hochberg, field tests (hand formulas, the Walker granularity, sizes at the scope sizes of the paper),
  Wald sea contrasts, rotation permutation, n_eff, injection and power study; 4.8 paired differences and materiality; 4.7 count trends,
  shared permutation, Mann-Kendall checks, annual LMF, split test, moving windows, sea summaries, member agreement, H4b; RQ5 kappa and
  difference in differences; 4.2 lag physics; 5.2 episodes, hit rule, chance, Poisson binomial, episode p; design sections 2.2, 2.5,
  2.8, 4 and 9; sizes of N1, N3 and N3b through the event chain (p2lib.events.mouth_chain) and recovery of injected dependence.

Inputs
  Synthetic arrays only (a test needs a known truth; D9 itself is met, p2_config.D9); the real series are never opened (wording of the records round, 14 September 2026; previous version in code/_prev). Source text read for the copy checks: code/75_p2_compute_trial.py
  and the companion reconstruction script code/30_flood_frequency.py (p2_config P1), parsed with ast; only the copied definitions are compiled, the
  scripts are never run. p2lib.events is imported inside the event-chain tests only.

Outputs
  logs/p2lib_tests_inference.log: one line per check with truth, result and verdict, plus info lines (p2_config.logger). The module
  appends its own power_study lines to logs/p2lib_inference.log. No other file is written.

Usage
  cd <P2_ROOT>
  python -m pytest code/p2lib/tests/test_inference.py -q        (pytest)
  python code/p2lib/tests/test_inference.py                      (standalone runner of the same test functions)
  P2_FAST=1 skips the event-chain tests and shrinks the Monte Carlo sizes; P2_FULL=1 runs the event-chain tests at the design sizes.

Version
  v2, 11 September 2026. v1 of this file (written earlier the same day) is kept as
  code/_prev/p2lib_tests_test_inference_pre_retest_2026-09-11.py. v2 corrects the v1 truths that were wrong (a random dispersion flag
  asserted as fixed, a raw-scale tau compared with an adjusted-scale target, a tolerance that ignored the within-world correlation of a
  shared factor, block bootstrap and N3 expectations without the exact conditions under which they hold) and adds the copy checks, the
  field-test sizes by scope size, the Walker floor, the pooled E world with shared resampled years, the uniform-chance construction,
  the N3 and N3b sizes and the materiality boundary enumeration.
  v3, 11 September 2026, after the fix round of the module (inference v2); v2 of this file kept as
  code/_prev/p2lib_tests_test_inference_pre_testerfix_2026-09-11.py. Checks that encoded v1 module choices replaced by the fix round
  are corrected, each with its reason in the test docstring: the primary field-test p values are the inclusive forms of spec 4.3 (b)
  and design 4.3 (c) (mid-p forms under _midp keys, randomised tie-break forms checked by formula and size); Calendar.n3_index draws
  one shift per water year (the script 75 single shift compared through per_year=False); the block bootstrap Mann-Kendall defaults to
  moving blocks (the non-overlapping reproduction names its scheme, the moving-block replicates are reproduced from the seed); the
  design's nominal N3 size is replaced, with its derivation, by agreement with the per-year reference on the same worlds.
  v5, 14 September 2026, verification-fix round; v4 of this file kept as
  code/_prev/p2lib_tests_test_inference_pre_verifyfix_2026-09-14.py. (1) The event-chain N3 test checked only the per-water-year
  draw (Calendar.n3_index with its parameter default per_year=True), which since the blocking-item round is the sensitivity S42,
  and its log line still called that draw the module's reading; no chain-level test covered the primary N3 of spec 4.3 (one shift
  per replicate, per_year=False). The test now runs both draws under explicit names (N3_primary, N3_S42), checks the mean E_storm of
  the primary within 0.02 of 1 in world S and above 1 in world P, and logs its rejection share against the recorded 0.0925.
  (2) The Mann-Kendall size checks run at W = 2000 under P2_FULL (the calibration W), and every mode checks the paired difference in
  rejection between the default and the design-rule reading at Gaussian AR(1) 0.4 against the calibrated paired difference of
  review/p2_mann_kendall_calibration_v2.md (-0.0325, SE 0.0046), which separates the estimators more sharply than the size band;
  under P2_FULL the difference must also lie below 0 by three standard errors.
"""
import ast
import itertools
import math
import os
import re
import subprocess
import sys
import time

import numpy as np
from scipy import signal, stats

_HERE = os.path.dirname(os.path.abspath(__file__))
_CODE = os.path.dirname(os.path.dirname(_HERE))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402
from p2lib import inference as I  # noqa: E402

LOGFILE = C.LOGS + "/p2lib_tests_inference.log"
_log = C.logger(LOGFILE)
FAST = os.environ.get("P2_FAST", "") == "1"
FULL = os.environ.get("P2_FULL", "") == "1" and not FAST
SRC75 = C.CODE + "/75_p2_compute_trial.py"
SRC30 = C.P1 + "/code/30_flood_frequency.py"
N3_SHIFTS_SPEC = np.r_[np.arange(-45, -14), np.arange(15, 46)]
_log("test_inference v3 start: %s; numpy %s, scipy %s; mode %s" % (I.__version__, np.__version__, __import__("scipy").__version__,
                                                                   "fast" if FAST else ("full" if FULL else "default")))


# ================================================================================================ check collector and helpers
class Checks:
    """Collect the checks of one test: log each with its truth and result, raise once at the end listing every failed check."""

    def __init__(self, test):
        self.test, self.fails, self.n = test, [], 0

    def __call__(self, name, truth, result, ok, tol=None):
        self.n += 1
        ok = bool(ok)
        _log("[%s] %s | truth=%s | result=%s%s | %s" % (self.test, name, truth, result, "" if tol is None else " | tol=%s" % tol,
                                                       "ok" if ok else "FAIL"))
        if not ok:
            self.fails.append("%s: truth %s, result %s" % (name, truth, result))
        return ok

    def info(self, msg):
        _log("[%s] info: %s" % (self.test, msg))

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        if et is None:
            assert not self.fails, "%d of %d checks failed in %s: %s" % (len(self.fails), self.n, self.test, self.fails)
        return False


def size_bound(W, alpha=0.05, k=3.0):
    """Upper Monte Carlo bound of a valid rejection rate: alpha plus k binomial standard errors over W independent worlds."""
    return alpha + k * math.sqrt(alpha * (1.0 - alpha) / W)


def nan_equal(a, b, tol=0.0):
    a = np.asarray(a, np.float64)
    b = np.asarray(b, np.float64)
    if a.shape != b.shape:
        return False
    na, nb = np.isnan(a), np.isnan(b)
    return bool(np.array_equal(na, nb) and np.all(np.abs(a[~na] - b[~nb]) <= tol))


def make_calendar(ny, start_year=1981):
    """Water-year calendar (1 September to 31 August) of ny years from start_year; returns (Calendar, dates, calendar year, month)."""
    dates = np.arange(np.datetime64("%d-09-01" % start_year), np.datetime64("%d-09-01" % (start_year + ny)))
    Y = dates.astype("datetime64[Y]").astype(np.int64) + 1970
    M = dates.astype("datetime64[M]").astype(np.int64) % 12 + 1
    D = (dates - dates.astype("datetime64[M]")).astype(np.int64) + 1
    wy = np.where(M >= 9, Y, Y - 1)
    return I.Calendar(wy, M, D), dates, Y, M


def calendar_year_arrays(y0, y1):
    """Daily arrays for the validation helpers: dates from 1 January y0 to 31 December y1 with calendar year and month per day."""
    dates = np.arange(np.datetime64("%d-01-01" % y0), np.datetime64("%d-01-01" % (y1 + 1)))
    Y = dates.astype("datetime64[Y]").astype(np.int64) + 1970
    M = dates.astype("datetime64[M]").astype(np.int64) % 12 + 1
    return dates, Y, M


def ar1(e, phi):
    """AR(1) filter along axis 0: x_t = phi x_{t-1} + e_t."""
    return signal.lfilter([1.0], [1.0, -phi], np.asarray(e, np.float64), axis=0)


def own_pit(x, didx, half=15):
    """Day-of-year probability integral transform written here (spec 4.1, D17): mid-rank of x(t) among the valid values within a
    circular +-half days of the same leap-calendar day of year across all years, divided by n + 1; NaN in, NaN out."""
    x = np.asarray(x, np.float64)
    one = x.ndim == 1
    X = x[:, None] if one else x
    a = np.full(X.shape, np.nan)
    for d in range(366):
        sel = didx == d
        if not sel.any():
            continue
        dist = np.abs(didx - d)
        pool_mask = np.minimum(dist, 366 - dist) <= half
        for j in range(X.shape[1]):
            pool = np.sort(X[pool_mask, j][np.isfinite(X[pool_mask, j])])
            v = X[sel, j]
            ok = np.isfinite(v)
            out = np.full(v.size, np.nan)
            out[ok] = (np.searchsorted(pool, v[ok], "left") + np.searchsorted(pool, v[ok], "right") + 1) / 2.0 / (pool.size + 1.0)
            a[sel, j] = out
    return a[:, 0] if one else a


def block_layout(nd, lo=-3, hi=10):
    """First and last block (b0, nb) of the 3-day block layout of script 75 block_series (H block at day 3b, Q block at 3b + l)."""
    nb = (nd - 3 - hi) // 3
    while 3 * nb + hi + 2 > nd - 1:
        nb -= 1
    b0 = 1
    while 3 * b0 + lo < 0:
        b0 += 1
    return b0, nb


def own_tau_aligned(x, y, lag, lo=-3, hi=10):
    """Kendall tau-b (scipy) on 3-day block maxima of x and y at blocks 3b + lag, NaN-aware, blocks without a valid day dropped."""
    x = np.asarray(x, np.float64)
    y = np.asarray(y, np.float64)
    b0, nb = block_layout(x.size, lo, hi)
    s = 3 * np.arange(b0, nb + 1) + int(lag)
    xb = np.fmax(np.fmax(x[s], x[s + 1]), x[s + 2])
    yb = np.fmax(np.fmax(y[s], y[s + 1]), y[s + 2])
    ok = np.isfinite(xb) & np.isfinite(yb)
    return float(stats.kendalltau(xb[ok], yb[ok]).statistic), int(ok.sum())


def gumbel_copula_sample(n, theta, rng):
    """Bivariate Gumbel copula sample (Marshall and Olkin with a positive stable variate by Chambers, Mallows and Stuck); tau = 1 - 1/theta."""
    alpha = 1.0 / theta
    if alpha >= 1.0:
        return rng.uniform(size=(n, 2))
    U = rng.uniform(0.0, np.pi, n)
    W = rng.exponential(1.0, n)
    V = (np.sin(alpha * U) / np.sin(U) ** (1.0 / alpha)) * (np.sin((1.0 - alpha) * U) / W) ** ((1.0 - alpha) / alpha)
    E1, E2 = rng.exponential(1.0, n), rng.exponential(1.0, n)
    return np.column_stack([np.exp(-(E1 / V) ** alpha), np.exp(-(E2 / V) ** alpha)])


def own_bh(p, q):
    """Benjamini-Hochberg step-up written here: reject the k smallest p with k the largest index whose p_(k) <= k q / m."""
    p = np.asarray(p, np.float64)
    m = p.size
    order = np.argsort(p)
    below = np.flatnonzero(p[order] <= q * np.arange(1, m + 1) / m)
    flag = np.zeros(m, bool)
    if below.size:
        flag[order[:below.max() + 1]] = True
    return flag


def own_poisson_fit(y, x, iters=60):
    """Poisson regression of y on (1, x) by Newton-Raphson to convergence (independent of the module's IRLS)."""
    y = np.asarray(y, np.float64)
    x = np.asarray(x, np.float64)
    ok = np.isfinite(y)
    y, x = y[ok], x[ok]
    X = np.stack([np.ones_like(x), x], axis=1)
    beta = np.array([math.log(max(y.mean(), 0.1)), 0.0])
    for _ in range(iters):
        mu = np.exp(X @ beta)
        step = np.linalg.solve(X.T @ (mu[:, None] * X), X.T @ (y - mu))
        beta = beta + step
        if np.max(np.abs(step)) < 1e-14:
            break
    return beta, np.exp(X @ beta)


def own_nb2_fit(y, x, alpha, iters=100):
    """NB2 (log link) regression of y on (1, x) at fixed dispersion alpha by Newton-Raphson on the observed information:
    score sum x (y - mu) / (1 + alpha mu), information sum x x' mu (1 + alpha y) / (1 + alpha mu)^2."""
    ok = np.isfinite(y)
    y, x = np.asarray(y, np.float64)[ok], np.asarray(x, np.float64)[ok]
    X = np.stack([np.ones_like(x), x], axis=1)
    beta = np.array([math.log(max(y.mean(), 0.1)), 0.0])
    for _ in range(iters):
        mu = np.exp(X @ beta)
        g = X.T @ ((y - mu) / (1.0 + alpha * mu))
        Hs = X.T @ ((mu * (1.0 + alpha * y) / (1.0 + alpha * mu) ** 2)[:, None] * X)
        step = np.linalg.solve(Hs, g)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-14:
            break
    return beta


def own_ensemble_p(T_all):
    """Mid-p of every member of an ensemble (rows; member 0 the observed field) against the other members, denominator the ensemble
    size: the exchangeable reading used for the exact conditional size of the local mid-p rule (row 0 equals the spec local p)."""
    T_all = np.asarray(T_all, np.float64)
    n, m = T_all.shape
    P = np.empty((n, m))
    for i in range(m):
        s = np.sort(T_all[:, i])
        r = np.searchsorted(s, T_all[:, i], "right")
        left = np.searchsorted(s, T_all[:, i], "left")
        P[:, i] = (1.0 + (n - r) + 0.5 * (r - left - 1)) / n
    return P


def own_mk_S(y):
    """Mann-Kendall S = sum over pairs i < j of sign(y_j - y_i)."""
    iu = np.triu_indices(y.size, 1)
    return float(np.sign(y[iu[1]] - y[iu[0]]).sum())


def own_derangement(rng, n):
    while True:
        p = rng.permutation(n)
        if not np.any(p == np.arange(n)):
            return p


def extract_definitions(path, names, namespace):
    """Compile only the top-level definitions and assignments named in `names` from a script (ast); the script itself is never run."""
    tree = ast.parse(open(path, encoding="utf-8").read(), filename=path)
    found = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in names:
            found.append(node.name)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in names for t in node.targets):
            found.extend(t.id for t in node.targets if isinstance(t, ast.Name))
        else:
            continue
        exec(compile(ast.Module(body=[node], type_ignores=[]), path, "exec"), namespace)
    return found


def events_module():
    """p2lib.events imported at call time (event-chain tests only); None when it cannot be imported."""
    try:
        from p2lib import events as E  # noqa: WPS433
        return E
    except Exception as exc:  # noqa: BLE001
        _log("info: p2lib.events not importable (%r); event-chain tests skipped" % (exc,))
        return None


def seasonal_world(cal, nm, rng, phi_h=0.6, phi_q=0.8, sd_q=0.5, amp_h=1.0, amp_q=0.6, shared=0.0, phase_q=0.25, seasonal_h=True):
    """Independent H and Q: H = AR(1) noise (innovations with correlation `shared` across mouths, a common storm field) plus
    amp_h cos(2 pi f) when seasonal_h; Q = exp(amp_q cos(2 pi (f - phase_q)) + AR(1) log noise); f = day-of-year index / 366."""
    f = cal.didx / 366.0
    eh = rng.normal(size=(cal.nd, nm))
    if shared > 0:
        eh = shared * rng.normal(size=(cal.nd, 1)) + math.sqrt(1.0 - shared ** 2) * eh
    H = ar1(eh, phi_h)
    if seasonal_h:
        H = H + amp_h * np.cos(2 * np.pi * f)[:, None]
    Q = np.exp(amp_q * np.cos(2 * np.pi * (f - phase_q))[:, None] + ar1(sd_q * rng.normal(size=(cal.nd, nm)), phi_q))
    return Q, H


# ================================================================================================ hygiene and provenance
def test_hygiene_module_text():
    """House rules and interface: no U+2013 or U+2014 in the module or in this file, no e-mail address, British spelling (no American
    -ize, -yze or -or forms in the module text), every name of __all__ exists and every public callable names a spec or design section,
    MASTER_SEED 20260911 (design 2.5), N3 shifts the 62 integers of [-45, -15] and [15, 45] (4.3), OPEN_DEFAULTS a dict of strings, and
    importing p2lib.inference loads none of the modules built in parallel (events, marginals_copulas, jrp, runner)."""
    with Checks("hygiene") as ck:
        src = open(I.__file__, encoding="utf-8").read()
        bad = [hex(ord(c)) for c in ("\u2013", "\u2014") if c in src]
        ck("no U+2013 or U+2014 in inference.py", [], bad, not bad)
        here = open(os.path.abspath(__file__), encoding="utf-8").read()
        bad2 = [hex(ord(c)) for c in ("\u2013", "\u2014") if c in here]
        ck("no U+2013 or U+2014 in test_inference.py", [], bad2, not bad2)
        mail = re.search(r"[\w.+-]+@[\w-]+\.[\w.]+", src)
        ck("no e-mail address in inference.py", None, mail.group(0) if mail else None, mail is None)
        us = sorted(set(m.group(0).lower() for m in re.finditer(
            r"\b\w*(?:randomiz|normaliz|summariz|organiz|optimiz|minimiz|maximiz|vectoriz|parametriz|characteriz|stabiliz|initializ|analyz|"
            r"behavior|neighbor|favor|modeling|labeled|centered)\w*|\b(?:color|center)\b", src, re.I)))
        ck("British spelling: no American forms in inference.py", [], us, not us)
        missing = [n for n in I.__all__ if not hasattr(I, n)]
        ck("every name of __all__ exists", [], missing, not missing)
        nodoc = [n for n in I.__all__ if callable(getattr(I, n)) and
                 not re.search(r"(\d\.\d+|RQ\d|H\d[ab]|D\d\d|design)", getattr(I, n).__doc__ or "")]
        ck("every public callable names a spec or design section", [], nodoc, not nodoc)
        ck("MASTER_SEED 20260911 (design 2.5)", 20260911, I.MASTER_SEED, I.MASTER_SEED == 20260911)
        ok_s = np.array_equal(np.sort(I.N3_SHIFTS), N3_SHIFTS_SPEC)
        ck("N3 shifts are the 62 integers of [-45, -15] and [15, 45]", 62, int(I.N3_SHIFTS.size), ok_s)
        ok_d = isinstance(I.OPEN_DEFAULTS, dict) and all(isinstance(v, str) for v in I.OPEN_DEFAULTS.values())
        ck("OPEN_DEFAULTS is a dict of strings for the meta", True, ok_d, ok_d)
        code = ("import sys; sys.path.insert(0, %r); import p2lib.inference; "
                "print('LOADED=' + ','.join(sorted(k for k in sys.modules if k.startswith('p2lib'))))" % _CODE)
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)
        lines = [ln for ln in out.stdout.splitlines() if ln.startswith("LOADED=")]
        loaded = lines[-1][7:].split(",") if lines else ["import failed: %s" % out.stderr[-300:]]
        ck("importing p2lib.inference loads only p2lib and p2lib.inference", ["p2lib", "p2lib.inference"], loaded,
           loaded == ["p2lib", "p2lib.inference"])


def test_copied_functions_equal_their_sources():
    """Provenance (module docstring): Calendar (constructor, n1_index, n3_index with per_year=False since the fix round, boot_index)
    and poisson_slopes copied from
    code/75_p2_compute_trial.py v2; bh_fdr, tie_term and mann_kendall from companion reconstruction script 30. The source definitions are compiled from
    the scripts with ast (the scripts are not run) and must give identical outputs on the same inputs and seeds."""
    with Checks("copies") as ck:
        ns75 = {"np": np}
        f75 = extract_definitions(SRC75, {"Calendar", "poisson_slopes", "CUM_LEAP"}, ns75)
        ck("script 75 definitions found", ["CUM_LEAP", "Calendar", "poisson_slopes"], sorted(f75),
           sorted(f75) == ["CUM_LEAP", "Calendar", "poisson_slopes"])
        cal, _, _, _ = make_calendar(43, 1981)
        ref = ns75["Calendar"](cal.wy, cal.month, cal.day)
        same_attr = all(np.array_equal(getattr(ref, k), getattr(cal, k)) for k in ("years", "yi", "didx", "start", "length", "pos", "lut"))
        ck("Calendar attributes equal script 75 (yi, didx, start, length, pos, lut)", True, same_attr, same_attr)
        ok1 = ok3 = okb = True
        for s in range(25):
            ok1 &= bool(np.array_equal(ref.n1_index(np.random.default_rng(s)), cal.n1_index(np.random.default_rng(s))))
            a, sa = ref.n3_index(np.random.default_rng(s))
            b, sb = cal.n3_index(np.random.default_rng(s), per_year=False)
            ok3 &= bool(np.array_equal(a, b) and sa == sb)
            a, ya = ref.boot_index(np.random.default_rng(s))
            b, yb = cal.boot_index(np.random.default_rng(s))
            okb &= bool(np.array_equal(a, b) and np.array_equal(ya, yb))
        ck("n1_index identical to script 75 on 25 seeds", True, ok1, ok1)
        ck("n3_index(per_year=False) identical to script 75 on 25 seeds (the default draws one shift per water year)", True, ok3, ok3)
        ck("boot_index identical to script 75 on 25 seeds", True, okb, okb)
        rng = np.random.default_rng(1)
        Y = rng.poisson(8, (40, 43)).astype(np.float64)
        x = np.arange(43.0) - 21.0
        okp = np.array_equal(ns75["poisson_slopes"](Y, x), I.poisson_slopes(Y, x))
        ck("poisson_slopes identical to script 75", True, okp, okp)
        n = 43
        IU = np.triu_indices(n, 1)
        ns30 = {"np": np, "stats": stats, "math": math, "IU": IU, "LAG": (IU[1] - IU[0]).astype(np.float64),
                "tt": np.arange(n, dtype=np.float64), "Z95": stats.norm.ppf(0.975)}
        f30 = extract_definitions(SRC30, {"tie_term", "mann_kendall", "bh_fdr"}, ns30)
        ck("companion reconstruction script 30 definitions found", ["bh_fdr", "mann_kendall", "tie_term"], sorted(f30),
           sorted(f30) == ["bh_fdr", "mann_kendall", "tie_term"])
        Yn = np.round(rng.normal(size=(30, n)), 1)
        Yn[0] = np.arange(n)
        Yn[1] = ar1(rng.normal(size=n), 0.7)
        a = ns30["mann_kendall"](Yn)
        b = I.mann_kendall(Yn)
        okm = sorted(a) == sorted(b) and all(np.array_equal(a[k], b[k], equal_nan=True) for k in a)
        ck("mann_kendall identical to companion reconstruction script 30 (every key, 30 series with ties)", True, okm, okm)
        p = rng.random(50) ** 2
        p[4] = np.nan
        mask = rng.random(50) < 0.8
        fa, ta = ns30["bh_fdr"](p, mask, 0.10)
        fb, tb = I.bh_fdr(p, mask, 0.10)
        okb2 = bool(np.array_equal(fa, fb) and ta == tb)
        ck("bh_fdr identical to companion reconstruction script 30 (flags and threshold)", True, okb2, okb2)


# ================================================================================================ Calendar and replicate indices (4.3)
def test_calendar_n1_index_properties():
    """N1 (spec 4.3): derangement of the water years; every day mapped to the same day-of-year index or, for a missing 29 February,
    to 28 February of a non-leap source year; a source 29 February without a target is dropped; W1 and W2 calendars."""
    with Checks("n1_index") as ck:
        cal, _, _, _ = make_calendar(43, 1981)
        ck("W1 calendar: 15,706 days and 43 water years", (15706, 43), (cal.nd, cal.ny), cal.nd == 15706 and cal.ny == 43)
        cal2, _, _, _ = make_calendar(26, 1997)
        ck("W2 calendar: 9,496 days and 26 water years", (9496, 26), (cal2.nd, cal2.ny), cal2.nd == 9496 and cal2.ny == 26)
        for c, label in ((cal, "W1"), (cal2, "W2")):
            rng = np.random.default_rng(11)
            leap_year = np.array([c.lut[y, 59] >= 0 for y in range(c.ny)])
            n_der = n_bij = n_doy = n_drop = n_copy = 0
            reps = 30
            for _ in range(reps):
                idx = c.n1_index(rng)
                src = c.yi[idx]
                n_der += bool(np.all(src != c.yi))
                per_year = [np.unique(src[c.yi == y]) for y in range(c.ny)]
                n_bij += bool(all(u.size == 1 for u in per_year) and np.array_equal(np.sort(np.concatenate(per_year)), np.arange(c.ny)))
                same = c.didx[idx] == c.didx
                copy = (c.didx == 59) & (c.didx[idx] == 58)
                n_doy += bool(np.all(same | copy))
                n_copy += bool(np.all(~leap_year[src[copy]]))
                ok = True
                for y in np.flatnonzero(~leap_year):
                    sy = per_year[y][0]
                    if leap_year[sy]:
                        ok &= c.lut[sy, 59] not in set(idx[c.yi == y].tolist())
                n_drop += bool(ok)
            ck("%s derangement: every day takes another water year (30 draws)" % label, reps, n_der, n_der == reps)
            ck("%s bijection: one source year per target year, all years used" % label, reps, n_bij, n_bij == reps)
            ck("%s same day-of-year index, or 28 February for a missing 29 February" % label, reps, n_doy, n_doy == reps)
            ck("%s 28 February copied only from non-leap source years" % label, reps, n_copy, n_copy == reps)
            ck("%s source 29 February dropped where the target lacks it" % label, reps, n_drop, n_drop == reps)
        ck("leap days in W1 (1984 to 2024: 11)", 11, int(sum(cal.lut[y, 59] >= 0 for y in range(cal.ny))),
           sum(cal.lut[y, 59] >= 0 for y in range(cal.ny)) == 11)


def test_calendar_n2_index_blocks():
    """N2 (spec 4.3, design section 9): consecutive blocks of 11 (W1) or 9 (W2) water years, the remainder as the last block, a one-year
    remainder merged into the previous block; derangement inside every block; day of year kept."""
    with Checks("n2_index") as ck:
        truth = {(43, 11): [11, 11, 11, 10], (26, 9): [9, 9, 8], (23, 11): [11, 12], (22, 11): [11, 11], (12, 11): [12], (11, 11): [11],
                 (5, 11): [5], (42, 11): [11, 11, 11, 9], (25, 9): [9, 9, 7], (19, 9): [9, 10]}
        for (ny, bl), sizes in truth.items():
            got = I.Calendar.n2_block_sizes(ny, bl)
            ck("n2 block sizes ny=%d block=%d" % (ny, bl), sizes, list(got), list(got) == sizes)
        for ny, bl in ((43, 11), (26, 9)):
            cal, _, _, _ = make_calendar(ny, 1981)
            sizes = I.Calendar.n2_block_sizes(ny, bl)
            block_of_year = np.repeat(np.arange(len(sizes)), sizes)
            rng = np.random.default_rng(12)
            ok_block = ok_der = ok_doy = True
            for _ in range(20):
                idx = cal.n2_index(rng, bl)
                src = cal.yi[idx]
                ok_block &= bool(np.all(block_of_year[src] == block_of_year[cal.yi]))
                ok_der &= bool(np.all(src != cal.yi))
                ok_doy &= bool(np.all((cal.didx[idx] == cal.didx) | ((cal.didx == 59) & (cal.didx[idx] == 58))))
            ck("n2 ny=%d: source year inside the block of the target year" % ny, True, ok_block, ok_block)
            ck("n2 ny=%d: deranged within blocks" % ny, True, ok_der, ok_der)
            ck("n2 ny=%d: day of year kept (28 February rule)" % ny, True, ok_doy, ok_doy)


def test_calendar_n3_and_n3b_index():
    """N3 (spec 4.3; fix round of inference v2): one s per water year in [-45, -15] or [15, 45], uniform over the 62 integers, one index
    shared by all mouths, circular shift within each water year by that year's s, equal to the tester's construction
    rng.choice(62 integers, ny) on the same seed; per_year=False: one s for all water years (script 75 formula); N3b: the two
    halves of every calendar month swapped (days 16 to month end first, then 1 to 15), every day staying in its month and water year;
    the random-group variant swaps each (water year, month) group with probability one half."""
    with Checks("n3_n3b") as ck:
        cal, _, _, _ = make_calendar(26, 1997)
        rng = np.random.default_rng(13)
        shifts = []
        ok_formula = ok_perm = True
        ok_ref = ok_vary = ok_single = True
        for k in range(3100):
            idx, s = cal.n3_index(rng)
            shifts.append(s)
            if k < 150:
                ok_formula &= bool(s.shape == (cal.ny,) and np.array_equal(idx, cal.start[cal.yi] + np.mod(cal.pos - s[cal.yi], cal.length[cal.yi])))
                ok_vary &= bool(np.unique(s).size > 1)
                for y in range(cal.ny):
                    sl = slice(cal.start[y], cal.start[y] + cal.length[y])
                    ok_perm &= bool(np.array_equal(np.sort(idx[sl]), np.arange(cal.start[y], cal.start[y] + cal.length[y])))
        for seed in range(30):
            s_ref = np.random.default_rng(seed).choice(N3_SHIFTS_SPEC, cal.ny)
            idx, s = cal.n3_index(np.random.default_rng(seed))
            ok_ref &= bool(np.array_equal(s, s_ref) and np.array_equal(idx, cal.start[cal.yi] + np.mod(cal.pos - s_ref[cal.yi], cal.length[cal.yi])))
            idx0, s0 = cal.n3_index(np.random.default_rng(seed), per_year=False)
            ok_single &= bool(isinstance(s0, int) and s0 in set(N3_SHIFTS_SPEC.tolist())
                              and np.array_equal(idx0, cal.start[cal.yi] + np.mod(cal.pos - s0, cal.length[cal.yi])))
        shifts = np.concatenate(shifts)
        ok_s = bool(np.all(np.isin(shifts, N3_SHIFTS_SPEC)))
        ck("n3: s always one of the 62 allowed integers (3,100 draws x 26 water years)", True, ok_s, ok_s)
        counts = np.array([(shifts == s).sum() for s in N3_SHIFTS_SPEC])
        chi = stats.chisquare(counts).pvalue
        ck("n3: s uniform over the 62 integers (chi-square p > 0.001)", "> 0.001", round(float(chi), 4), chi > 0.001)
        ck("n3: index equals start + (pos - s[water year]) mod length", True, ok_formula, ok_formula)
        ck("n3: shifts differ between water years (150 draws)", True, ok_vary, ok_vary)
        ck("n3: equals the tester's per-year construction rng.choice(62 integers, ny) on 30 seeds", True, ok_ref, ok_ref)
        ck("n3: a permutation within every water year", True, ok_perm, ok_perm)
        ck("n3 per_year=False: one allowed s for all water years, script 75 formula (30 seeds)", True, ok_single, ok_single)
        idx = cal.n3b_index()
        key = cal.yi * 13 + cal.month
        ok_group = ok_order = True
        for g in np.unique(key):
            days = np.flatnonzero(key == g)
            d = cal.day[days]
            ok_group &= bool(np.array_equal(np.sort(idx[days]), days))
            ok_order &= bool(np.array_equal(idx[days], np.r_[days[d >= 16], days[d <= 15]]))
        ck("n3b deterministic: every day stays in its (water year, month) group", True, ok_group, ok_group)
        ck("n3b deterministic: days 16 to month end first, then 1 to 15", True, ok_order, ok_order)
        idx_r = cal.n3b_index(np.random.default_rng(5), random_groups=True)
        n_swap = n_id = n_other = 0
        for g in np.unique(key):
            days = np.flatnonzero(key == g)
            d = cal.day[days]
            if np.array_equal(idx_r[days], days):
                n_id += 1
            elif np.array_equal(idx_r[days], np.r_[days[d >= 16], days[d <= 15]]):
                n_swap += 1
            else:
                n_other += 1
        ng = n_swap + n_id + n_other
        ck("n3b random: every group identity or swapped (%d groups)" % ng, 0, n_other, n_other == 0)
        lo, hi = 0.5 * ng - 3 * math.sqrt(0.25 * ng), 0.5 * ng + 3 * math.sqrt(0.25 * ng)
        ck("n3b random: swapped share about one half (3 SE)", "%.0f to %.0f" % (lo, hi), n_swap, lo <= n_swap <= hi)
        try:
            cal.n3b_index(None, random_groups=True)
            raised = False
        except ValueError:
            raised = True
        ck("n3b random without a Generator raises", True, raised, raised)


def test_calendar_boot_split_daymask_counts():
    """Water-year bootstrap (spec 4.2, 4.3): ny years with replacement, concatenated, the same draw for every mouth; split halves 21 and
    22 in W1 and 13 and 13 in W2 (4.7); day_mask; counts_per_year."""
    with Checks("boot_split") as ck:
        cal, _, _, _ = make_calendar(43, 1981)
        rng = np.random.default_rng(14)
        ok_len = ok_concat = ok_range = True
        for _ in range(50):
            idx, ys = cal.boot_index(rng)
            ok_range &= bool(ys.size == cal.ny and ys.min() >= 0 and ys.max() < cal.ny)
            ok_len &= bool(idx.size == cal.length[ys].sum())
            ok_concat &= bool(np.array_equal(idx, np.concatenate([np.arange(cal.start[y], cal.start[y] + cal.length[y]) for y in ys])))
        ck("boot: ny years drawn in [0, ny)", True, ok_range, ok_range)
        ck("boot: index length equals the summed year lengths", True, ok_len, ok_len)
        ck("boot: index is the concatenation of the drawn years", True, ok_concat, ok_concat)
        first, last = cal.split_halves()
        ck("split halves W1: 21 and 22 water years", (21, 22), (int(first.sum()), int(last.sum())), first.sum() == 21 and last.sum() == 22)
        ok_c = bool(np.all(first[:21]) and np.all(last[21:]) and not np.any(first & last))
        ck("split halves are complementary and ordered", True, ok_c, ok_c)
        cal2, _, _, _ = make_calendar(26, 1997)
        f2, l2 = cal2.split_halves()
        ck("split halves W2: 13 and 13 water years", (13, 13), (int(f2.sum()), int(l2.sum())), f2.sum() == 13 and l2.sum() == 13)
        dm = cal.day_mask(first)
        ok_dm = dm.sum() == cal.length[:21].sum() and np.all(dm[:cal.start[21]]) and not np.any(dm[cal.start[21]:])
        ck("day_mask of the first half has the days of the first 21 years", int(cal.length[:21].sum()), int(dm.sum()), ok_dm)
        day_index = np.array([0, 1, cal.start[1], cal.start[1] + 5, cal.nd - 1])
        cnt = I.counts_per_year(day_index, cal)
        truth = np.zeros(cal.ny)
        truth[0], truth[1], truth[-1] = 2, 2, 1
        ck("counts_per_year hand case", truth[[0, 1, 42]].tolist(), cnt[[0, 1, 42]].tolist(), np.array_equal(cnt, truth))
        cntw = I.counts_per_year(day_index, cal, weights=np.array([0.5, 0.5, 2.0, 1.0, 0.25]))
        ck("counts_per_year with weights", [1.0, 3.0, 0.25], cntw[[0, 1, 42]].tolist(), np.allclose(cntw[[0, 1, 42]], [1.0, 3.0, 0.25]))


# ================================================================================================ local p, excess, weights, pooling (4.3)
def test_local_p_and_replicate_p_formulas():
    """Spec 4.3: local p = [1 + #{T_b > T_obs} + 0.5 #{T_b = T_obs}] / (B + 1); the count-test replicate p by brute force in both
    readings (design formula with B - 1 comparators over B; ensemble reading with the observed field among the comparators over B + 1)."""
    with Checks("local_p") as ck:
        T_null = np.array([1, 2, 3, 3, 4, 5, 3], np.float64)
        p = I.local_p(np.array([3.0]), T_null[:, None])[0]
        ck("local_p hand ties (1 + 2 + 1.5) / 8", 4.5 / 8, p, abs(p - 4.5 / 8) < 1e-12)
        pa = I.local_p([6.0], T_null[:, None])[0]
        ck("local_p above every replicate = 1 / (B + 1)", 1 / 8, pa, abs(pa - 1 / 8) < 1e-12)
        pb = I.local_p([0.0], T_null[:, None])[0]
        ck("local_p below every replicate = 1", 1.0, pb, abs(pb - 1.0) < 1e-12)
        p2 = I.local_p([3.0, 3.0], np.array([[1, 2], [2, np.nan], [np.nan, 5], [5, 3]], np.float64))
        ck("local_p leaves NaN replicates out of B", [0.5, 2.5 / 4], p2.tolist(), np.allclose(p2, [0.5, 2.5 / 4]))
        pn = I.local_p([np.nan], T_null[:, None])[0]
        ck("local_p NaN observed gives NaN", True, bool(np.isnan(pn)), np.isnan(pn))
        p1 = I.local_p(3.0, T_null)[0]
        ck("local_p accepts a 1-D null column", 4.5 / 8, p1, abs(p1 - 4.5 / 8) < 1e-12)
        rng = np.random.default_rng(15)
        T = rng.poisson(6, (40, 5)).astype(np.float64)
        T_obs = rng.poisson(6, 5).astype(np.float64)
        B, m = T.shape
        lit = np.empty((B, m))
        ens = np.empty((B, m))
        for b in range(B):
            for i in range(m):
                others = np.delete(T[:, i], b)
                lit[b, i] = (1 + (others > T[b, i]).sum() + 0.5 * (others == T[b, i]).sum()) / B
                oth2 = np.r_[others, T_obs[i]]
                ens[b, i] = (1 + (oth2 > T[b, i]).sum() + 0.5 * (oth2 == T[b, i]).sum()) / (B + 1)
        ok_l = nan_equal(lit, I.replicate_p(T), 1e-12)
        ck("replicate_p literal design formula (B - 1 comparators over B)", True, ok_l, ok_l)
        ok_e = nan_equal(ens, I.replicate_p(T, T_obs), 1e-12)
        ck("replicate_p ensemble reading (observed among comparators over B + 1)", True, ok_e, ok_e)
        own0 = own_ensemble_p(np.vstack([T_obs, T]))
        ok_o = nan_equal(own0[0], I.local_p(T_obs, T), 1e-12) and nan_equal(own0[1:], ens, 1e-12)
        ck("tester's ensemble p: row 0 equals local_p, other rows equal the ensemble replicate p", True, ok_o, ok_o)
        Tn = T.copy()
        Tn[3, 2] = np.nan
        P = I.replicate_p(Tn, T_obs)
        col = np.delete(Tn[:, 2], 3)
        truth = np.array([(1 + (np.r_[np.delete(col, k), T_obs[2]] > col[k]).sum() + 0.5 * (np.r_[np.delete(col, k), T_obs[2]] == col[k]).sum())
                          / (col.size + 1) for k in range(col.size)])
        ok_n = bool(np.isnan(P[3, 2]) and np.allclose(np.delete(P[:, 2], 3), truth))
        ck("replicate_p: NaN replicate left out of its column, NaN returned there", True, ok_n, ok_n)


def test_excess_interannual_block_weights():
    """Spec 4.3: E = (N_obs + 0.5) / (mean null + 0.5); E_interannual = median N3 / median N1 (design section 9); w_i = 1 / (mouths in
    the block of i) within the run's set (3.7)."""
    with Checks("excess") as ck:
        E = I.excess_ratio([4.0], np.zeros((10, 1)))
        ck("excess_ratio with a zero null mean = (N + 0.5) / 0.5", 9.0, float(E[0]), abs(E[0] - 9.0) < 1e-12)
        E2 = I.excess_ratio([3, 0], np.array([[1, 0], [3, 0], [2, 0]], np.float64))
        ck("excess_ratio hand [3.5/2.5, 0.5/0.5]", [1.4, 1.0], E2.tolist(), np.allclose(E2, [1.4, 1.0]))
        E3 = I.excess_ratio([3, 0], np.array([[1, 0], [np.nan, 0], [3, 0]], np.float64))
        ck("excess_ratio ignores NaN replicates in the mean", [1.4, 1.0], E3.tolist(), np.allclose(E3, [1.4, 1.0]))
        r = I.interannual_ratio(np.array([[2, 8], [4, 6], [6, 1]], np.float64), np.array([[1, 4], [2, 2], [10, 3]], np.float64))
        ck("interannual_ratio = median N3 / median N1", [2.0, 2.0], r.tolist(), np.allclose(r, [2.0, 2.0]))
        w = I.block_weights(np.array([0, 0, 1, 2, 2, 2]))
        ck("block_weights int labels", [0.5, 0.5, 1, 1 / 3, 1 / 3, 1 / 3], np.round(w, 6).tolist(), np.allclose(w, [0.5, 0.5, 1, 1 / 3, 1 / 3, 1 / 3]))
        w2 = I.block_weights(np.array(["a", "b", "a", "c", "c"]))
        ck("block_weights string labels", [0.5, 1, 0.5, 0.5, 0.5], w2.tolist(), np.allclose(w2, [0.5, 1, 0.5, 0.5, 0.5]))
        w3 = I.block_weights(np.array([0.0, 0.0, np.nan, 1.0]))
        ck("block_weights NaN label = weight 1 (outside every block)", [0.5, 0.5, 1, 1], w3.tolist(), np.allclose(w3, [0.5, 0.5, 1, 1]))
        w4 = I.block_weights(np.array([-1, -1, 3, 3]))
        ck("block_weights negative int label = weight 1", [1, 1, 0.5, 0.5], w4.tolist(), np.allclose(w4, [1, 1, 0.5, 0.5]))
        ck("block weights sum to the number of blocks", 3.0, float(w.sum()), abs(w.sum() - 3.0) < 1e-12)


def test_pooled_excess_hand_null_p_and_bands():
    """Spec 4.3: E_scope = sum w N_obs / sum w mean null; the null test recomputes E in every replicate against the null mean (mid-p);
    the bias-safe band: 90 % percentiles of log E over the bootstrap with the null mean fixed and +0.5 offsets, bias reported; the
    inner-null band with the replicate's own null mean."""
    with Checks("pooled") as ck:
        N_obs = np.array([4, 2, 6, 0], np.float64)
        null_mean = np.array([2, 2, 3, 1], np.float64)
        w = np.array([1, 0.5, 0.5, 1])
        mask = np.array([True, True, True, False])
        truth = (4 + 1 + 3) / (2 + 1 + 1.5)
        got = I.pooled_excess(N_obs, null_mean, w, mask)
        ck("pooled_excess hand (scope mask)", truth, got, abs(got - truth) < 1e-12)
        truth_off = (8 + 0.5) / (4.5 + 0.5)
        got = I.pooled_excess(N_obs, null_mean, w, mask, 0.5)
        ck("pooled_excess with +0.5 offsets", truth_off, got, abs(got - truth_off) < 1e-12)
        got = I.pooled_excess(np.array([4, np.nan, 6, 0.0]), null_mean, w, mask)
        ck("pooled_excess NaN mouth left out", 7 / 3.5, got, abs(got - 7 / 3.5) < 1e-12)
        got = I.pooled_excess([1, 1], [0, 0], [1, 1])
        ck("pooled_excess zero denominator gives NaN", True, bool(np.isnan(got)), np.isnan(got))
        rng = np.random.default_rng(16)
        N_null = rng.poisson(null_mean, (50, 4)).astype(np.float64)
        p, E_null = I.pooled_excess_null_p(N_obs, N_null, w, mask)
        nm = N_null.mean(axis=0)
        E_truth = np.array([(w[mask] * N_null[b, mask]).sum() / (w[mask] * nm[mask]).sum() for b in range(50)])
        E_o = (w[mask] * N_obs[mask]).sum() / (w[mask] * nm[mask]).sum()
        p_truth = (1 + (E_truth > E_o).sum() + 0.5 * (E_truth == E_o).sum()) / 51
        ck("pooled_excess_null_p: replicate E against the null mean", True, bool(np.allclose(E_null, E_truth)), np.allclose(E_null, E_truth))
        ck("pooled_excess_null_p: mid-p of the observed pooled E", p_truth, p, abs(p - p_truth) < 1e-12)
        N_boot = rng.poisson(null_mean * 1.5, (200, 4)).astype(np.float64)
        band = I.pooled_excess_band(N_boot, null_mean, w, mask, N_obs)
        logE = np.log(np.array([((w[mask] * N_boot[b, mask]).sum() + 0.5) / ((w[mask] * null_mean[mask]).sum() + 0.5) for b in range(200)]))
        lo_t, hi_t = float(np.percentile(logE, 5)), float(np.percentile(logE, 95))
        ck("band: 90 % percentiles of log E over the bootstrap", (round(lo_t, 6), round(hi_t, 6)), (round(band["logE_lo"], 6), round(band["logE_hi"], 6)),
           abs(band["logE_lo"] - lo_t) < 1e-12 and abs(band["logE_hi"] - hi_t) < 1e-12)
        ok_exp = abs(band["E_lo"] - math.exp(band["logE_lo"])) < 1e-12 and abs(band["E_hi"] - math.exp(band["logE_hi"])) < 1e-12
        ck("band: E_lo, E_hi are the exponentials", True, ok_exp, ok_exp)
        ck("band: E_spec is the offset-free spec form", truth, band["E_spec"], abs(band["E_spec"] - truth) < 1e-12)
        ck("band: point estimate with the +0.5 offsets", truth_off, band["E"], abs(band["E"] - truth_off) < 1e-12)
        bias_t = float(logE.mean() - math.log(truth_off))
        ck("band: bias = mean replicate log E minus observed log E (reported, not subtracted)", round(bias_t, 8), round(band["bias_logE"], 8),
           abs(band["bias_logE"] - bias_t) < 1e-12)
        ck("band: null mean flagged fixed, level 0.90, offset 0.5", (True, 0.9, 0.5), (band["null_mean_fixed"], band["level"], band["offset"]),
           band["null_mean_fixed"] is True and band["level"] == 0.9 and band["offset"] == 0.5)
        N_inner = rng.poisson(null_mean, (200, 4)).astype(np.float64) + 0.3
        lo, hi = I.pooled_excess_inner(N_boot, N_inner, w, mask)
        logI = np.log(np.array([((w[mask] * N_boot[b, mask]).sum() + 0.5) / ((w[mask] * N_inner[b, mask]).sum() + 0.5) for b in range(200)]))
        lo_i, hi_i = math.exp(np.percentile(logI, 5)), math.exp(np.percentile(logI, 95))
        ck("inner band: replicate denominator, percentiles exponentiated", (round(lo_i, 6), round(hi_i, 6)), (round(lo, 6), round(hi, 6)),
           abs(lo - lo_i) < 1e-12 and abs(hi - hi_i) < 1e-12)
        band0 = I.pooled_excess_band(np.zeros((5, 4)), null_mean, w, mask)
        ck("band: a replicate with no joint event keeps a finite log E", True, bool(np.isfinite(band0["logE_lo"])), np.isfinite(band0["logE_lo"]))


def test_bh_local_hand_and_reference():
    """Spec 4.3 local rule: Benjamini-Hochberg at 0.10; hand case and 300 random vectors against an independent step-up."""
    with Checks("bh") as ck:
        p = np.array([0.01, 0.04, 0.03, 0.2, 0.5])
        f = I.bh_local(p, 0.10)
        ck("bh_local hand: three smallest significant at 0.10", [True, True, True, False, False], f.tolist(), f.tolist() == [True, True, True, False, False])
        ck("bh_local default alpha is 0.10", True, bool(np.array_equal(I.bh_local(p), f)), np.array_equal(I.bh_local(p), f))
        ck("bh_local NaN p never significant", [False], I.bh_local(np.array([np.nan])).tolist(), I.bh_local(np.array([np.nan])).tolist() == [False])
        nsig = int(I.bh_local(np.array([0.3, 0.5, 0.9])).sum())
        ck("bh_local none significant", 0, nsig, nsig == 0)
        rng = np.random.default_rng(17)
        bad = 0
        for _ in range(300):
            m = int(rng.integers(1, 60))
            pv = np.where(rng.random(m) < 0.3, rng.random(m) * 0.05, rng.random(m))
            if not np.array_equal(I.bh_local(pv, 0.10), own_bh(pv, 0.10)):
                bad += 1
        ck("bh_local equals an independent step-up on 300 random vectors (mismatches)", 0, bad, bad == 0)
        _, thr = I.bh_fdr(p, np.ones(5, bool), 0.10)
        ck("bh_fdr returns the p threshold of the last rejection", 0.04, thr, abs(thr - 0.04) < 1e-12)


# ================================================================================================ field tests (4.3)
def test_field_tests_hand_formulas_and_walker_floor():
    """Spec 4.3 (a) to (c) recomputed by brute force from one ensemble: K_obs, K_b, p_field (primary: the spec's inclusive form; extra:
    the mid-p form and the randomised tie-break form), Walker ensemble p (primary: the design's inclusive form; extra: mid-p and
    randomised), the analytic Walker level 1 - (1 - alpha)^(1/m) and its applicability 1/(B + 1) <= level, NaN mouths excluded from m.
    Walker floor, a hand construction at the national size m = 59, B = 999: the observed field is the unique top at mouth 0,
    replicate i - 1 the unique top at mouth i, all other values tied: p_walker_ensemble = p_field_count = m/(B + 1) = 0.059 (inclusive),
    mid-p forms (1 + (m - 1)/2)/(B + 1) = 0.030, and the analytic check cannot reject because 1/(B + 1) > 1 - 0.95^(1/59).
    v3 correction (fix round): v2 asserted p_field_count and p_walker_ensemble to be the mid-p forms, the module choice of v1; spec 4.3 (b)
    defines p_field = [1 + #{b: K_b >= K_obs}] / (B + 1), the design fixes the inclusive Walker ensemble form, and the mid-p forms are not
    valid tests (sizes above alpha in test_field_test_sizes_by_scope and test_chain_n1 of v2), so the primary keys carry the inclusive
    forms and the mid-p forms are checked under the _midp keys."""
    with Checks("field_hand") as ck:
        rng = np.random.default_rng(18)
        B, m = 60, 7
        T_null = rng.poisson(8, (B, m)).astype(np.float64)
        T_obs = rng.poisson(8, m).astype(np.float64)
        T_obs[2] += 6
        T_obs[5] = np.nan
        ft = I.field_tests(T_obs, T_null, rng=np.random.default_rng(99))
        okm = np.isfinite(T_obs)
        p_obs = np.array([(1 + (T_null[:, i] > T_obs[i]).sum() + 0.5 * (T_null[:, i] == T_obs[i]).sum()) / (B + 1) if okm[i] else np.nan
                          for i in range(m)])
        ck("field: p_local equals the spec formula", True, nan_equal(p_obs, ft["p_local"], 1e-12), nan_equal(p_obs, ft["p_local"], 1e-12))
        ck("field: m excludes the NaN mouth", 6, ft["m"], ft["m"] == 6)
        bh = np.zeros(m, bool)
        bh[okm] = own_bh(p_obs[okm], 0.10)
        ck("field: BH flags at 0.10 and the global decision", (bh.tolist(), bool(bh.any())), (ft["bh_flag"].tolist(), ft["bh_global"]),
           np.array_equal(bh, ft["bh_flag"]) and ft["bh_global"] == bool(bh.any()))
        ck("field: n_bh and bh_share", (int(bh.sum()), bh.sum() / 6), (ft["n_bh"], ft["bh_share"]),
           ft["n_bh"] == bh.sum() and abs(ft["bh_share"] - bh.sum() / 6) < 1e-12)
        K_obs = int((p_obs[okm] <= 0.05).sum())
        P = np.empty((B, 6))
        Tm, To = T_null[:, okm], T_obs[okm]
        for b in range(B):
            for j in range(6):
                oth = np.r_[np.delete(Tm[:, j], b), To[j]]
                P[b, j] = (1 + (oth > Tm[b, j]).sum() + 0.5 * (oth == Tm[b, j]).sum()) / (B + 1)
        K = (P <= 0.05).sum(axis=1)
        p_field = (1 + (K > K_obs).sum() + 0.5 * (K == K_obs).sum()) / (B + 1)
        p_field_ge = (1 + (K >= K_obs).sum()) / (B + 1)
        ck("field: K_obs from the observed local p", K_obs, ft["K_obs"], ft["K_obs"] == K_obs)
        ck("field: K_null per replicate", True, bool(np.array_equal(K, ft["K_null"])), np.array_equal(K, ft["K_null"]))
        ck("field: p_field_count (primary, spec 4.3 b inclusive), p_field_count_ge (same) and p_field_count_midp (mid-p on K)",
           (p_field_ge, p_field_ge, p_field), (ft["p_field_count"], ft["p_field_count_ge"], ft["p_field_count_midp"]),
           abs(ft["p_field_count"] - p_field_ge) < 1e-12 and abs(ft["p_field_count_ge"] - p_field_ge) < 1e-12
           and abs(ft["p_field_count_midp"] - p_field) < 1e-12)
        u = np.random.default_rng(99).random(2)
        p_field_rand = ((K > K_obs).sum() + u[0] * (1 + (K == K_obs).sum())) / (B + 1)
        ck("field: p_field_count_rand = [#{K_b > K_obs} + U0 (1 + #{K_b = K_obs})] / (B + 1), (U0, U1) = rng.random(2)", p_field_rand,
           ft["p_field_count_rand"], abs(ft["p_field_count_rand"] - p_field_rand) < 1e-12)
        pmin_obs = p_obs[okm].min()
        pmin = P.min(axis=1)
        pw = (1 + (pmin < pmin_obs - 1e-12).sum() + 0.5 * (np.abs(pmin - pmin_obs) <= 1e-12).sum()) / (B + 1)
        pw_le = (1 + (pmin <= pmin_obs + 1e-12).sum()) / (B + 1)
        ck("field: p_walker_ensemble (primary, design inclusive form), p_walker_ensemble_le (same) and p_walker_ensemble_midp",
           (pw_le, pw_le, pw), (ft["p_walker_ensemble"], ft["p_walker_ensemble_le"], ft["p_walker_ensemble_midp"]),
           abs(ft["p_walker_ensemble"] - pw_le) < 1e-12 and abs(ft["p_walker_ensemble_le"] - pw_le) < 1e-12
           and abs(ft["p_walker_ensemble_midp"] - pw) < 1e-12)
        pw_rand = ((pmin < pmin_obs - 1e-12).sum() + u[1] * (1 + (np.abs(pmin - pmin_obs) <= 1e-12).sum())) / (B + 1)
        ck("field: p_walker_ensemble_rand = [#{min p_b < min p_obs} + U1 (1 + #{ties})] / (B + 1)", pw_rand, ft["p_walker_ensemble_rand"],
           abs(ft["p_walker_ensemble_rand"] - pw_rand) < 1e-12)
        level = 1 - (1 - 0.05) ** (1 / 6)
        ck("field: analytic Walker level 1 - (1 - 0.05)^(1/m)", level, ft["walker_level_analytic"], abs(ft["walker_level_analytic"] - level) < 1e-12)
        ck("field: analytic Walker rejection = p_min_obs <= level", pmin_obs <= level, ft["walker_analytic_reject"],
           ft["walker_analytic_reject"] == (pmin_obs <= level))
        ck("field: analytic check applicable where 1/(B + 1) <= level (m = 6, B = 60)", bool(1 / 61 <= level), ft["walker_analytic_applicable"],
           ft["walker_analytic_applicable"] == bool(1 / 61 <= level))
        ft1 = I.field_tests(np.array([12.0]), T_null[:, 0])
        ck("field: one mouth with a 1-D null column (m = 1, level = alpha)", (1, 0.05), (ft1["m"], ft1["walker_level_analytic"]),
           ft1["m"] == 1 and abs(ft1["walker_level_analytic"] - 0.05) < 1e-12)
        m, B = 59, 999
        Tn = np.full((B, m), 10.0)
        for i in range(1, m):
            Tn[i - 1, i] = 20.0
        To = np.full(m, 10.0)
        To[0] = 30.0
        fw = I.field_tests(To, Tn)
        ck("floor: p_min_obs = 1/(B + 1)", 0.001, fw["p_min_obs"], abs(fw["p_min_obs"] - 0.001) < 1e-12)
        ck("floor: K_obs = 1 and 58 replicates with K = 1", (1, 58), (fw["K_obs"], int((fw["K_null"] == 1).sum())),
           fw["K_obs"] == 1 and (fw["K_null"] == 1).sum() == 58 and fw["K_null"].max() == 1)
        ck("floor: p_walker_ensemble (primary, inclusive) = p_walker_ensemble_le = m/(B + 1) = 0.059", (0.059, 0.059),
           (round(fw["p_walker_ensemble"], 12), round(fw["p_walker_ensemble_le"], 12)),
           abs(fw["p_walker_ensemble"] - 0.059) < 1e-12 and abs(fw["p_walker_ensemble_le"] - 0.059) < 1e-12)
        ck("floor: p_walker_ensemble_midp = 30/1000", 0.030, round(fw["p_walker_ensemble_midp"], 12), abs(fw["p_walker_ensemble_midp"] - 0.030) < 1e-12)
        ck("floor: p_field_count (primary) = p_field_count_ge = 0.059, p_field_count_midp = 0.030", (0.059, 0.059, 0.030),
           (round(fw["p_field_count"], 12), round(fw["p_field_count_ge"], 12), round(fw["p_field_count_midp"], 12)),
           abs(fw["p_field_count"] - 0.059) < 1e-12 and abs(fw["p_field_count_ge"] - 0.059) < 1e-12 and abs(fw["p_field_count_midp"] - 0.030) < 1e-12)
        lev = 1 - 0.95 ** (1 / 59)
        ck("floor: analytic Walker level %.6f below the smallest local p 0.001: no rejection possible, flagged not applicable" % lev, (False, False),
           (fw["walker_analytic_reject"], fw["walker_analytic_applicable"]),
           fw["walker_analytic_reject"] is False and fw["walker_analytic_applicable"] is False and lev < 0.001)


def field_ensemble(rng, m, B, kind):
    """One ensemble of B + 1 exchangeable members (row 0 the observed field) under a global null: 'poisson' iid counts with mouth means
    5 to 30 (an N_J-like integer statistic); 'normal' iid continuous (a tau-like statistic); '*_block' adds a member-level sea factor and
    block factors (blocks of 1 to 3 mouths), the correlation a shared storm field and shared stations induce."""
    blk = np.repeat(np.arange(m), rng.integers(1, 4, m))[:m]
    nb = int(blk.max()) + 1
    if kind.startswith("poisson"):
        lam = rng.uniform(5.0, 30.0, m)
        if kind.endswith("block"):
            z = 0.3 * rng.normal(size=(B + 1, 1)) + 0.3 * rng.normal(size=(B + 1, nb))[:, blk]
            return rng.poisson(lam[None, :] * np.exp(z - 0.09)).astype(np.float64)
        return rng.poisson(lam, (B + 1, m)).astype(np.float64)
    if kind.endswith("block"):
        return 0.5 * rng.normal(size=(B + 1, 1)) + 0.4 * rng.normal(size=(B + 1, nb))[:, blk] + math.sqrt(0.59) * rng.normal(size=(B + 1, m))
    return rng.normal(size=(B + 1, m))


def test_field_local_p_uniform_and_exchangeable():
    """Design test (4.3): local p of an integer statistic against B = 199 exchangeable replicates, 20 mouths x 400 worlds: the rejection
    share at 0.05 equals the exact conditional size of the mid-p rule given each ensemble (computed from the pooled ensemble ranks, which
    accounts for ties) within 3 SE and lies within 0.05 +- 0.01 (design); local p uniform by KS at 0.01 over 4,000 mouth-worlds; the
    ensemble replicate p (replicate_p with T_obs) rejects at the same rate as the observed local p (exchangeability, 3 SE)."""
    with Checks("field_local") as ck:
        W = 150 if FAST else 400
        m, B = 20, 199
        rng = np.random.default_rng(19)
        pl, cond, pr = [], [], []
        for w in range(W):
            T = field_ensemble(rng, m, B, "poisson")
            pl.append(I.local_p(T[0], T[1:]))
            cond.append((own_ensemble_p(T) <= 0.05).mean(axis=0))
            if w < 40:
                pr.append(I.replicate_p(T[1:], T[0]).ravel())
        pl, cond, pr = np.concatenate(pl), np.concatenate(cond), np.concatenate(pr)
        share, exp_ = float((pl <= 0.05).mean()), float(cond.mean())
        se = math.sqrt(exp_ * (1 - exp_) / pl.size)
        ck("rejection share equals the exact conditional mid-p size (3 SE, %d mouth-worlds)" % pl.size, round(exp_, 4), round(share, 4),
           abs(share - exp_) <= 3 * se, tol=round(3 * se, 4))
        ck("rejection share within 0.05 +- 0.01 (design)", "0.05 +- 0.01", round(share, 4), abs(share - 0.05) <= 0.01)
        ks = stats.kstest(pl[:4000], "uniform").pvalue
        ck("local p uniform (KS p > 0.01, 4,000 mouth-worlds)", "> 0.01", round(float(ks), 4), ks > 0.01)
        sr = float((pr <= 0.05).mean())
        tol = 3 * math.sqrt(exp_ * (1 - exp_) / pr.size) + 3 * se
        ck("ensemble replicate p rejects at the observed rate (exchangeability)", round(share, 4), round(sr, 4), abs(sr - share) <= tol, tol=round(tol, 4))


def test_field_test_sizes_by_scope():
    """Design test (4.3): sizes of the field tests under a global null at the scope sizes of the paper (Aegean 10, Mediterranean 16,
    Black Sea 28 and national 59 set-A mouths) and at the screening and primary B (199, 999), for an integer statistic (N_J) and a
    continuous one (tau), with iid mouths and with sea and block factors shared within ensemble members. A valid test rejects at most
    alpha, so every rate must lie at or below 0.05 + 3 SE over W worlds: p_field_count (module primary since the fix round, the
    inclusive form), p_field_count_ge (the spec 4.3 (b) formula [1 + #{K_b >= K_obs}] / (B + 1)), p_walker_ensemble (module primary since
    the fix round, the inclusive form), p_walker_ensemble_le (the design formula) and the randomised tie-break extra columns
    p_field_count_rand and p_walker_ensemble_rand (U from a Generator passed as the TIEBREAK stream); the BH global decision at most 0.12
    (design). The mid-p extra columns of v1 are logged only: they are not valid tests (v2 of this test failed them at m = 16, B = 199)."""
    with Checks("field_sizes") as ck:
        grid = [(10, 999, 1500), (16, 199, 3000), (28, 999, 800), (59, 999, 800)]
        kinds = ("poisson", "normal", "poisson_block", "normal_block")
        scale = 0.2 if FAST else 1.0
        t0 = time.time()
        for m, B, W0 in grid:
            W = max(100, int(W0 * scale))
            bnd = size_bound(W)
            for kind in kinds:
                rng = np.random.default_rng(1000 * m + B + kinds.index(kind))
                c = np.zeros(9)
                rng_tb = np.random.default_rng((1000 * m + B + kinds.index(kind), 11))
                for _ in range(W):
                    T = field_ensemble(rng, m, B, kind)
                    ft = I.field_tests(T[0], T[1:], rng=rng_tb)
                    c += [ft["p_field_count"] <= 0.05, ft["p_field_count_ge"] <= 0.05, ft["p_walker_ensemble"] <= 0.05,
                          ft["p_walker_ensemble_le"] <= 0.05, ft["bh_global"], ft["p_field_count_rand"] <= 0.05,
                          ft["p_walker_ensemble_rand"] <= 0.05, ft["p_field_count_midp"] <= 0.05, ft["p_walker_ensemble_midp"] <= 0.05]
                r = c / W
                tag = "m=%d B=%d %s, %d worlds" % (m, B, kind, W)
                ck("%s: count test p_field_count (module primary, inclusive) size" % tag, "<= %.4f" % bnd, round(r[0], 4), r[0] <= bnd)
                ck("%s: count test p_field_count_ge (spec 4.3 b) size" % tag, "<= %.4f" % bnd, round(r[1], 4), r[1] <= bnd)
                ck("%s: Walker p_walker_ensemble (module primary, inclusive) size" % tag, "<= %.4f" % bnd, round(r[2], 4), r[2] <= bnd)
                ck("%s: Walker p_walker_ensemble_le (design) size" % tag, "<= %.4f" % bnd, round(r[3], 4), r[3] <= bnd)
                ck("%s: BH global false decision rate" % tag, "<= 0.12", round(r[4], 4), r[4] <= 0.12)
                ck("%s: count test p_field_count_rand (randomised tie-break, extra) size" % tag, "<= %.4f" % bnd, round(r[5], 4), r[5] <= bnd)
                ck("%s: Walker p_walker_ensemble_rand (randomised tie-break, extra) size" % tag, "<= %.4f" % bnd, round(r[6], 4), r[6] <= bnd)
                ck.info("%s: mid-p extra columns (not valid tests, logged only): count %.4f, Walker %.4f" % (tag, r[7], r[8]))
        ck.info("field sizes by scope: %.0f s" % (time.time() - t0))


def test_pooled_excess_null_p_uniform_and_band_coverage():
    """Design test (4.3): pooled E test and bands under independence (true pooled E = 1), two worlds.
    World S (the design's simple reading): Poisson annual counts, null replicates from the same law, inner null means drawn independently
    of the bootstrap counts: null p uniform (KS at 0.01), rejection at 0.05 at most 0.05 + 3 SE, the fixed-null 90 % band covers
    log E = 0 in 0.90 +- 3 SE of worlds, the inner-null band covers 1 in 0.90 +- 3 SE and is wider on average.
    World R (the structure of the real chain): H storms and Q floods per water year with independent interannual variability, joint
    counts Poisson(c n_H n_Q) per year, N1 replicates from deranged years, bootstrap and inner null on the same resampled years (inner
    null mean at its conditional expectation): null p uniform, rejection at most 0.05 + 3 SE, inner band coverage 0.90 +- 0.05
    (percentile band on 43 resampled years), fixed band coverage at least 0.90 - 3 SE (conservative, because the fixed null mean ignores
    the marginal variation the resampled years carry). The design statement that the inner band contains the fixed band holds only in
    world S; the containment share of world R is logged, not asserted."""
    with Checks("pooled_sizes") as ck:
        m, ny, B, Bb = 20, 43, 199, 300
        W = 120 if FAST else 300
        rng = np.random.default_rng(22)
        w = I.block_weights(rng.integers(0, 12, m))
        ps, cov_f, cov_i, wid_f, wid_i = [], [], [], [], []
        for _ in range(W):
            lam = rng.uniform(2.0, 15.0, m)
            annual = rng.poisson(lam[None, :] / ny, (ny, m))
            N_obs = annual.sum(axis=0).astype(np.float64)
            N_null = rng.poisson(lam, (B, m)).astype(np.float64)
            p, _ = I.pooled_excess_null_p(N_obs, N_null, w)
            ps.append(p)
            N_boot = annual[rng.integers(0, ny, (Bb, ny))].sum(axis=1).astype(np.float64)
            band = I.pooled_excess_band(N_boot, N_null.mean(axis=0), w, None, N_obs)
            cov_f.append(band["logE_lo"] <= 0.0 <= band["logE_hi"])
            wid_f.append(band["logE_hi"] - band["logE_lo"])
            lo, hi = I.pooled_excess_inner(N_boot, rng.poisson(lam, (Bb, 99, m)).mean(axis=1), w)
            cov_i.append(lo <= 1.0 <= hi)
            wid_i.append(math.log(hi) - math.log(lo))
        ps = np.array(ps)
        sec = 3 * math.sqrt(0.09 / W)
        ks = stats.kstest(ps, "uniform").pvalue
        ck("S: pooled E null p uniform (KS p > 0.01, %d worlds)" % W, "> 0.01", round(float(ks), 4), ks > 0.01)
        ck("S: pooled E rejection at 0.05", "<= %.4f" % size_bound(W), float((ps <= 0.05).mean()), (ps <= 0.05).mean() <= size_bound(W))
        ck("S: fixed-null band covers log E = 0", "0.90 +- %.3f" % sec, round(float(np.mean(cov_f)), 3), abs(np.mean(cov_f) - 0.90) <= sec)
        ck("S: inner-null band covers E = 1", "0.90 +- %.3f" % sec, round(float(np.mean(cov_i)), 3), abs(np.mean(cov_i) - 0.90) <= sec)
        ck("S: inner-null band wider on average", True, bool(np.mean(wid_i) > np.mean(wid_f)), np.mean(wid_i) > np.mean(wid_f))
        c = 14.0 / 365.0
        W2 = 150 if FAST else 400
        rng = np.random.default_rng(23)
        w = I.block_weights(rng.integers(0, 8, 12))
        ps, cov_f, cov_i, wid_f, wid_i, cont = [], [], [], [], [], []
        for _ in range(W2):
            lamH, lamQ = rng.uniform(3, 8, 12), rng.uniform(3, 8, 12)
            g = np.exp(0.4 * rng.normal(size=(ny, 1)) - 0.08)
            h = np.exp(0.4 * rng.normal(size=(ny, 1)) - 0.08)
            nH = rng.poisson(lamH[None, :] * g).astype(np.float64)
            nQ = rng.poisson(lamQ[None, :] * h).astype(np.float64)
            J = rng.poisson(c * nH * nQ).astype(np.float64)
            N_obs = J.sum(axis=0)
            N_null = np.array([rng.poisson(c * nH[own_derangement(rng, ny)] * nQ).sum(axis=0) for _ in range(B)], np.float64)
            p, _ = I.pooled_excess_null_p(N_obs, N_null, w)
            ps.append(p)
            ys = rng.integers(0, ny, (Bb, ny))
            N_boot = J[ys].sum(axis=1)
            inner = c * (nH[ys].sum(axis=1) * nQ[ys].sum(axis=1) - (nH[ys] * nQ[ys]).sum(axis=1)) / (ny - 1)
            band = I.pooled_excess_band(N_boot, N_null.mean(axis=0), w, None, N_obs)
            lo, hi = I.pooled_excess_inner(N_boot, inner, w)
            cov_f.append(band["logE_lo"] <= 0 <= band["logE_hi"])
            cov_i.append(lo <= 1 <= hi)
            wid_f.append(band["logE_hi"] - band["logE_lo"])
            wid_i.append(math.log(hi / lo))
            cont.append(math.log(lo) <= band["logE_lo"] and math.log(hi) >= band["logE_hi"])
        ps = np.array(ps)
        sec2 = 3 * math.sqrt(0.09 / W2)
        ks = stats.kstest(ps, "uniform").pvalue
        ck("R: pooled E null p uniform (KS p > 0.01, %d worlds)" % W2, "> 0.01", round(float(ks), 4), ks > 0.01)
        ck("R: pooled E rejection at 0.05", "<= %.4f" % size_bound(W2), float((ps <= 0.05).mean()), (ps <= 0.05).mean() <= size_bound(W2))
        ck("R: inner-null band covers E = 1", "0.90 +- 0.05", round(float(np.mean(cov_i)), 3), abs(np.mean(cov_i) - 0.90) <= 0.05)
        ck("R: fixed-null band coverage at least 0.90 - 3 SE (conservative)", ">= %.3f" % (0.90 - sec2), round(float(np.mean(cov_f)), 3),
           np.mean(cov_f) >= 0.90 - sec2)
        ck.info("R: mean log-width fixed %.3f, inner %.3f; inner band contains the fixed band in %.3f of worlds (design statement)"
                % (np.mean(wid_f), np.mean(wid_i), np.mean(cont)))


# ================================================================================================ sea contrasts (4.3, H2)
def test_wald_size_and_basis_invariance():
    """Design test: Wald size under equal sea means with correlated seas 0.05 +- 0.015 over 1,000 simulated bootstrap matrices; the
    statistic identical for the bases (BS - AE, BS - MED) and (BS - AE, AE - MED); chi-square(2) p; pairwise 95 % percentile intervals;
    four groups (S41) give df 3 and six pairs; NaN replicates dropped."""
    with Checks("wald") as ck:
        rng = np.random.default_rng(23)
        sd = np.array([0.2, 0.3, 0.25])
        R = np.array([[1, 0.6, 0.5], [0.6, 1, 0.4], [0.5, 0.4, 1]])
        Lc = np.linalg.cholesky(sd[:, None] * R * sd[None, :])
        worlds, Bb, rej = (300 if FAST else 1000), 400, 0
        for _ in range(worlds):
            obs = Lc @ rng.normal(size=3)
            rej += I.sea_contrasts_wald(obs[None, :] + rng.normal(size=(Bb, 3)) @ Lc.T, obs)["reject"]
        tol = 0.015 if worlds >= 1000 else 3 * math.sqrt(0.0475 / worlds)
        ck("Wald size at 0.05 under equal means, correlated seas (%d worlds)" % worlds, "0.05 +- %.3f" % tol, rej / worlds, abs(rej / worlds - 0.05) <= tol)
        obs = np.array([0.3, 0.1, -0.2])
        boot = obs[None, :] + rng.normal(size=(500, 3)) @ Lc.T
        r = I.sea_contrasts_wald(boot, obs)
        S = np.cov(boot, rowvar=False, ddof=1)
        for name, L in (("(BS-AE, BS-MED)", np.array([[1, -1, 0], [1, 0, -1.0]])), ("(BS-AE, AE-MED)", np.array([[1, -1, 0], [0, 1, -1.0]]))):
            d = L @ obs
            Wst = float(d @ np.linalg.solve(L @ S @ L.T, d))
            ck("Wald statistic in basis %s" % name, round(Wst, 9), round(r["wald_chi2"], 9), abs(Wst - r["wald_chi2"]) < 1e-9)
        ck("Wald p = chi-square(2) survival, df 2", (float(stats.chi2.sf(r["wald_chi2"], 2)), 2), (r["wald_p"], r["wald_df"]),
           abs(r["wald_p"] - stats.chi2.sf(r["wald_chi2"], 2)) < 1e-12 and r["wald_df"] == 2)
        pairs = r["pairs"]
        ck("pairwise keys BS_AE, BS_MED, AE_MED", ["BS_AE", "BS_MED", "AE_MED"], list(pairs), list(pairs) == ["BS_AE", "BS_MED", "AE_MED"])
        d01 = boot[:, 0] - boot[:, 1]
        ck("BS_AE: diff and 95 % percentile interval", (0.2, round(float(np.percentile(d01, 2.5)), 9), round(float(np.percentile(d01, 97.5)), 9)),
           (round(pairs["BS_AE"]["diff"], 9), round(pairs["BS_AE"]["lo"], 9), round(pairs["BS_AE"]["hi"], 9)),
           abs(pairs["BS_AE"]["diff"] - 0.2) < 1e-12 and abs(pairs["BS_AE"]["lo"] - np.percentile(d01, 2.5)) < 1e-12
           and abs(pairs["BS_AE"]["hi"] - np.percentile(d01, 97.5)) < 1e-12)
        d12 = boot[:, 1] - boot[:, 2]
        ez = bool(np.percentile(d12, 2.5) > 0 or np.percentile(d12, 97.5) < 0)
        ck("AE_MED: excludes_zero flag from the interval", ez, pairs["AE_MED"]["excludes_zero"], pairs["AE_MED"]["excludes_zero"] == ez)
        ck("n_boot counts the finite replicates", 500, r["n_boot"], r["n_boot"] == 500)
        r4 = I.sea_contrasts_wald(rng.normal(size=(300, 4)), np.zeros(4), seas=("Black Sea", "Aegean", "Mediterranean", "Marmara"))
        ck("S41 four groups: df 3 and six pairs", (3, 6), (r4["wald_df"], len(r4["pairs"])), r4["wald_df"] == 3 and len(r4["pairs"]) == 6)
        bn = boot.copy()
        bn[3, 1] = np.nan
        ck("a NaN replicate is dropped (n_boot 499)", 499, I.sea_contrasts_wald(bn, obs)["n_boot"], I.sea_contrasts_wald(bn, obs)["n_boot"] == 499)
        r2 = I.sea_contrasts_wald(boot[:2], obs)
        ck("fewer than 3 replicates: NaN statistic, no rejection", (True, False), (bool(np.isnan(r2["wald_chi2"])), r2["reject"]),
           np.isnan(r2["wald_chi2"]) and r2["reject"] is False)


def test_rotation_permutation_exact_random_size():
    """Design test (4.3): exact enumeration of the nb - 1 rotations when nb - 1 <= B, B random shifts otherwise; the statistic equals
    (k - 1) times the one-way F of scipy; blocks sorted by coastline position; Marmara excluded through `seas`; size under exchangeable
    blocks at most 0.05 + 3 SE (the smallest reachable p with 30 blocks is 1/30, so the expected size is 1/30)."""
    with Checks("rotation") as ck:
        seas = np.array(["Black Sea"] * 15 + ["Aegean"] * 6 + ["Mediterranean"] * 9)
        pos = np.arange(30)
        rng = np.random.default_rng(24)
        stat = rng.normal(size=30)
        r = I.rotation_permutation(stat, seas, pos, rng, B=999)
        ck("exact enumeration: 29 rotations, exact flag", (29, True), (r["n_rotations"], r["exact"]), r["n_rotations"] == 29 and r["exact"] is True)
        F = stats.f_oneway(stat[seas == "Black Sea"], stat[seas == "Aegean"], stat[seas == "Mediterranean"]).statistic
        ck("between-sea statistic = (k - 1) F of scipy", round(2 * F, 9), round(r["stat_obs"], 9), abs(r["stat_obs"] - 2 * F) < 1e-9)

        def own_stat(s, lab):
            groups = [s[lab == g] for g in np.unique(lab)]
            return (len(groups) - 1) * stats.f_oneway(*groups).statistic

        null = np.array([own_stat(stat, np.roll(seas, k)) for k in range(1, 30)])
        p_truth = (1 + (null >= r["stat_obs"] - 1e-12).sum()) / 30
        ck("rotation p from the enumerated shifts", p_truth, r["p"], abs(r["p"] - p_truth) < 1e-12 and np.allclose(np.sort(null), np.sort(r["stat_null"])))
        perm = rng.permutation(30)
        r_sh = I.rotation_permutation(stat[perm], seas[perm], pos[perm], rng, B=999)
        ck("blocks sorted by coast_order (shuffled input, same result)", (r["stat_obs"], r["p"]), (r_sh["stat_obs"], r_sh["p"]),
           abs(r_sh["stat_obs"] - r["stat_obs"]) < 1e-12 and abs(r_sh["p"] - r["p"]) < 1e-12)
        r10 = I.rotation_permutation(stat, seas, pos, np.random.default_rng(1), B=10)
        ck("random shifts when nb - 1 > B: 10 rotations, not exact", (10, False), (r10["n_rotations"], r10["exact"]),
           r10["n_rotations"] == 10 and r10["exact"] is False)
        r_m = I.rotation_permutation(np.r_[stat, [5, 5, 5, 5.0]], np.r_[seas, ["Marmara"] * 4], np.arange(34), rng, B=999,
                                     seas=("Black Sea", "Aegean", "Mediterranean"))
        ck("Marmara excluded through seas (nb 30, same statistic)", (30, round(r["stat_obs"], 9)), (r_m["nb"], round(r_m["stat_obs"], 9)),
           r_m["nb"] == 30 and abs(r_m["stat_obs"] - r["stat_obs"]) < 1e-12)
        rs = I.rotation_permutation(np.r_[rng.normal(size=15) + 10, rng.normal(size=6), rng.normal(size=9) - 10], seas, pos, rng, B=999)
        ck("strong sea differences: smallest reachable p = 1/30", 1 / 30, rs["p"], abs(rs["p"] - 1 / 30) < 1e-12)
        worlds = 300 if FAST else 1000
        rej = sum(I.rotation_permutation(rng.normal(size=30), seas, pos, rng, B=999)["p"] <= 0.05 for _ in range(worlds))
        ck("size under exchangeable blocks (%d worlds), expected 1/30" % worlds, "<= %.4f" % size_bound(worlds), rej / worlds, rej / worlds <= size_bound(worlds))
        ck("fewer than 3 blocks: NaN", True, bool(np.isnan(I.rotation_permutation(stat[:2], seas[:2], pos[:2], rng)["p"])),
           np.isnan(I.rotation_permutation(stat[:2], seas[:2], pos[:2], rng)["p"]))


def test_n_eff_from_bootstrap():
    """Design test (4.3): n_eff = n for independent mouths (within 0.6 of 12 at 2,000 replicates), 1 for identical mouths, and
    n / (1 + (n - 1) rho) = 1.818 for 10 equicorrelated mouths at rho = 0.5."""
    with Checks("n_eff") as ck:
        rng = np.random.default_rng(25)
        X = rng.normal(size=(2000, 12))
        ne = I.n_eff_from_bootstrap(X)
        ck("independent mouths: n_eff within 0.6 of 12", "12 +- 0.6", round(ne, 3), abs(ne - 12) <= 0.6)
        Xi = np.repeat(rng.normal(size=(500, 1)), 8, axis=1)
        ck("identical mouths: n_eff = 1", 1.0, round(I.n_eff_from_bootstrap(Xi), 9), abs(I.n_eff_from_bootstrap(Xi) - 1.0) < 1e-9)
        Xe = math.sqrt(0.5) * rng.normal(size=(5000, 1)) + math.sqrt(0.5) * rng.normal(size=(5000, 10))
        ne2, rbar = I.n_eff_from_bootstrap(Xe, return_rbar=True)
        ck("equicorrelated rho = 0.5, n = 10: n_eff = 1.818 (+- 0.15)", round(10 / 5.5, 3), round(ne2, 3), abs(ne2 - 10 / 5.5) <= 0.15)
        ck("rbar near 0.5", "0.5 +- 0.03", round(rbar, 3), abs(rbar - 0.5) <= 0.03)
        R = np.corrcoef(Xe, rowvar=False)
        rb = R[np.triu_indices(10, 1)].mean()
        ck("n_eff equals n / (1 + (n - 1) rbar) with rbar the mean pairwise correlation", round(10 / (1 + 9 * rb), 9), round(ne2, 9),
           abs(ne2 - 10 / (1 + 9 * rb)) < 1e-9)
        mask = np.zeros(12, bool)
        mask[:4] = True
        ck("scope mask restricts n", "4 +- 0.5", round(I.n_eff_from_bootstrap(X, mask), 3), abs(I.n_eff_from_bootstrap(X, mask) - 4) <= 0.5)
        Xn = X.copy()
        Xn[0, 0] = np.nan
        ck("a mouth with a NaN replicate is left out (n = 11)", "11 +- 0.6", round(I.n_eff_from_bootstrap(Xn), 3), abs(I.n_eff_from_bootstrap(Xn) - 11) <= 0.6)
        ck("one mouth: n_eff = 1", 1.0, I.n_eff_from_bootstrap(X[:, :1]), I.n_eff_from_bootstrap(X[:, :1]) == 1.0)


# ================================================================================================ paired differences and materiality (4.8)
def test_paired_difference_and_materiality():
    """Spec 4.8 and D12 (design 2.8): paired water-year bootstrap interval of (a - b); material when the 90 % interval excludes 0 and the
    point difference exceeds 20 % of the primary ratio or 0.05 in tau, or the BH-significant share moves by more than 10 percentage
    points. The share rule is enumerated at every pair of shares k1/m, k2/m for the scope sizes of the paper; the truth is the integer
    rule 10 |k2 - k1| > m (strictly more than 10 points)."""
    with Checks("materiality") as ck:
        rng = np.random.default_rng(26)
        a = rng.normal(1.0, 0.1, 400)
        b = rng.normal(0.5, 0.1, 400)
        band = I.paired_difference_band(a, b, 1.0, 0.5)
        d = a - b
        ck("paired band: diff and 5 and 95 percentiles of the replicate differences", (0.5, round(float(np.percentile(d, 5)), 9), round(float(np.percentile(d, 95)), 9)),
           (band["diff"], round(band["lo"], 9), round(band["hi"], 9)),
           abs(band["diff"] - 0.5) < 1e-12 and abs(band["lo"] - np.percentile(d, 5)) < 1e-12 and abs(band["hi"] - np.percentile(d, 95)) < 1e-12)
        ck("paired band: excludes zero, bias = mean(d) - diff", (True, round(float(d.mean() - 0.5), 9)), (band["excludes_zero"], round(band["bias"], 9)),
           band["excludes_zero"] is True and abs(band["bias"] - (d.mean() - 0.5)) < 1e-12)
        band0 = I.paired_difference_band(a, a + rng.normal(0, 0.1, 400), 1.0, 1.0)
        ck("paired band: no difference does not exclude zero", False, band0["excludes_zero"], band0["excludes_zero"] is False)
        noise = rng.normal(0, 0.05, 1000)
        prim = {"value": 1.2, "boot": 1.2 * np.exp(noise)}
        r = I.materiality(prim, {"value": 1.6, "boot": 1.6 * np.exp(noise + rng.normal(0, 0.03, 1000))}, "ratio")
        ck("ratio 1.2 to 1.6: material (diff 0.4 > 0.24, log band excludes 0)", True, r["material"], r["material"] is True)
        ck("ratio: threshold 0.2 x primary and diff", (0.24, 0.4), (round(r["threshold"], 6), round(r["diff"], 6)),
           abs(r["threshold"] - 0.24) < 1e-12 and abs(r["diff"] - 0.4) < 1e-12)
        sens = {"value": 1.6, "boot": 1.6 * np.exp(noise + rng.normal(0, 0.03, 1000))}
        r1 = I.materiality(prim, sens, "ratio")
        ld = np.log(sens["boot"]) - np.log(prim["boot"])
        ck("ratio: band on the paired log difference", (round(float(np.percentile(ld, 5)), 9), round(float(np.percentile(ld, 95)), 9)),
           (round(r1["lo"], 9), round(r1["hi"], 9)), abs(r1["lo"] - np.percentile(ld, 5)) < 1e-12 and abs(r1["hi"] - np.percentile(ld, 95)) < 1e-12)
        r2 = I.materiality(prim, {"value": 1.3, "boot": 1.3 * np.exp(noise + rng.normal(0, 0.01, 1000))}, "ratio")
        ck("ratio 1.2 to 1.3: not material (diff 0.1 < 0.24) although the band excludes 0", (False, True), (r2["material"], r2["excludes_zero"]),
           r2["material"] is False and r2["excludes_zero"] is True)
        r3 = I.materiality(prim, {"value": 1.6, "boot": 1.6 * np.exp(rng.normal(0, 0.5, 1000))}, "ratio")
        ck("ratio 1.2 to 1.6 with a wide band: not material (band includes 0)", (False, False), (r3["material"], r3["excludes_zero"]),
           r3["material"] is False and r3["excludes_zero"] is False)
        tp = {"value": 0.10, "boot": 0.10 + rng.normal(0, 0.01, 1000)}
        rt = I.materiality(tp, {"value": 0.13, "boot": tp["boot"] + 0.03 + rng.normal(0, 0.003, 1000)}, "tau")
        ck("tau +0.03: not material (below 0.05)", (False, False), (rt["material"], rt["exceeds_threshold"]), rt["material"] is False and rt["exceeds_threshold"] is False)
        rt2 = I.materiality(tp, {"value": 0.18, "boot": tp["boot"] + 0.08 + rng.normal(0, 0.003, 1000)}, "tau")
        ck("tau +0.08: material", True, rt2["material"], rt2["material"] is True)
        ck("BH share +15 percentage points: material", True, I.materiality({"value": 0.30}, {"value": 0.45}, "share")["material"],
           I.materiality({"value": 0.30}, {"value": 0.45}, "share")["material"] is True)
        ck("BH share +5 percentage points: not material", False, I.materiality({"value": 0.30}, {"value": 0.35}, "share")["material"],
           I.materiality({"value": 0.30}, {"value": 0.35}, "share")["material"] is False)
        for m in (10, 16, 20, 28, 59):
            bad = [(k1, k2) for k1 in range(m + 1) for k2 in range(m + 1)
                   if I.materiality({"value": k1 / m}, {"value": k2 / m}, "share")["material"] != (10 * abs(k2 - k1) > m)]
            ck("share rule at every pair of shares k/%d: material iff 10 |k2 - k1| > %d (mismatching pairs)" % (m, m), [], bad[:6], not bad)


# ================================================================================================ power study (4.3)
def test_shift_series_and_tau_at_lag_aligned():
    """Spec 4.3 helper semantics: a_shift[t] = a[t - lag] (lag positive when Q follows H, design 2.6); the aligned block tau equals scipy
    on the script 75 block layout with ties and missing blocks and, where events is importable, equals events.lag_search at every lag."""
    with Checks("tau_aligned") as ck:
        s = I.shift_series(np.arange(5.0), 2)
        ck("shift_series lag +2: [nan, nan, 0, 1, 2]", [np.nan, np.nan, 0, 1, 2], s.tolist(), nan_equal(s, [np.nan, np.nan, 0, 1, 2]))
        s2 = I.shift_series(np.arange(5.0), -1)
        ck("shift_series lag -1: [1, 2, 3, 4, nan]", [1, 2, 3, 4, np.nan], s2.tolist(), nan_equal(s2, [1, 2, 3, 4, np.nan]))
        ck("shift_series lag 0 identity", True, nan_equal(I.shift_series(np.arange(5.0), 0), np.arange(5.0)), nan_equal(I.shift_series(np.arange(5.0), 0), np.arange(5.0)))
        rng = np.random.default_rng(27)
        nd = 4000
        x = np.round(rng.normal(size=nd), 1)
        y = np.round(0.5 * x + rng.normal(size=nd), 1)
        x[100:109] = np.nan
        y[2000:2004] = np.nan
        bad = 0
        for lag in range(-3, 11):
            t_mod, n_mod = I.tau_at_lag_aligned(x, y, lag)
            t_own, n_own = own_tau_aligned(x, y, lag)
            bad += int(abs(t_mod - t_own) > 1e-12 or n_mod != n_own)
        ck("tau_at_lag_aligned equals scipy on the block pairs at 14 lags with ties and NaN blocks (mismatches)", 0, bad, bad == 0)
        E = events_module()
        if E is not None:
            Q = np.exp(rng.normal(size=(nd, 2)))
            H = rng.normal(size=(nd, 2)) + 0.4 * np.roll(np.log(Q), 3, axis=0)
            H[500:505, 0] = np.nan
            tau, b0, nbk, npairs = E.lag_search(Q, H)
            bad2 = 0
            for m in range(2):
                for lag in range(-3, 11):
                    t_mod, n_mod = I.tau_at_lag_aligned(Q[:, m], I.shift_series(H[:, m], lag), lag)
                    bad2 += int(abs(t_mod - tau[m, lag + 3]) > 1e-12 or n_mod != npairs[m, lag + 3])
            ck("tau_at_lag_aligned(Q, H shifted by l, l) equals events.lag_search at every lag (mismatches)", 0, bad2, bad2 == 0)
            bl = block_layout(nd)
            ck("block layout mirrors events (b0, nbk)", (int(b0), int(nbk)), (bl[0], bl[1] - bl[0] + 1), bl[0] == b0 and bl[1] - bl[0] + 1 == nbk)


def test_injection_reorder_targets_value_sets_thresholds():
    """Design test (4.3 power study): injection_reorder reaches the target adjusted tau (0.05, 0.10, 0.15) within 0.01, permutes days only
    inside the 31-day day-of-year bins so that the value set of every bin and the thresholds u_Q(p) are unchanged, reports the tau of the
    permuted anomalies (scipy on the block layout), is reproducible under the same seed and accepts one mouth. Zero mixing (target below
    the observed tau) must inject nothing: with tie-free anomalies and with PIT anomalies (mid-ranks tie within a bin) the returned series
    must be the observed one (truth: identity permutation, Q_inj = Q)."""
    with Checks("injection") as ck:
        cal, _, _, _ = make_calendar(43, 1981)
        rng = np.random.default_rng(28)
        Q, H = seasonal_world(cal, 3, rng)
        aQ = own_pit(np.log(Q), cal.didx)
        aH = own_pit(H, cal.didx)
        lc = np.array([2, 0, 5])
        aH_shift = np.stack([I.shift_series(aH[:, m], lc[m]) for m in range(3)], axis=1)
        tau0 = np.array([own_tau_aligned(aQ[:, m], aH_shift[:, m], lc[m])[0] for m in range(3)])
        ck("observed adjusted tau near 0 at every mouth (independent world)", "|tau| < 0.03", np.round(tau0, 4).tolist(), np.all(np.abs(tau0) < 0.03))
        bins = cal.didx // 31
        t0 = time.time()
        for target in (0.05, 0.10, 0.15):
            Q_inj, ach, mix, perm = I.injection_reorder(aQ, Q, aH_shift, cal.didx, target, lc, np.random.default_rng(100), return_perm=True)
            ck("target %.2f reached within 0.01 at every mouth" % target, target, np.round(ach, 4).tolist(), np.all(np.abs(ach - target) <= 0.01))
            ck("target %.2f: mixing weights strictly inside (0, 1)" % target, True, np.round(mix, 4).tolist(), np.all((mix > 0) & (mix < 1)))
            ok_perm = all(np.array_equal(np.sort(perm[:, m]), np.arange(cal.nd)) for m in range(3))
            ck("target %.2f: perm is a permutation of the days" % target, True, ok_perm, ok_perm)
            ok_bin = all(np.array_equal(bins[perm[:, m]], bins) for m in range(3))
            ck("target %.2f: permutation stays inside the 31-day bins" % target, True, ok_bin, ok_bin)
            ok_set = all(np.array_equal(np.sort(Q_inj[bins == b, m]), np.sort(Q[bins == b, m])) for b in np.unique(bins) for m in range(3))
            ck("target %.2f: value set of every bin unchanged" % target, True, ok_set, ok_set)
            ok_q = all(np.array_equal(Q_inj[:, m], Q[perm[:, m], m]) for m in range(3))
            ck("target %.2f: Q_inj = Q[perm]" % target, True, ok_q, ok_q)
            ok_u = all(np.array_equal(np.quantile(Q, pp, axis=0), np.quantile(Q_inj, pp, axis=0)) for pp in (0.90, 0.95, 0.99))
            ck("target %.2f: u_Q(0.90, 0.95, 0.99) unchanged" % target, True, ok_u, ok_u)
            own = np.array([own_tau_aligned(aQ[perm[:, m], m], aH_shift[:, m], lc[m])[0] for m in range(3)])
            ck("target %.2f: reported tau equals scipy tau of the permuted anomalies" % target, np.round(own, 6).tolist(), np.round(ach, 6).tolist(),
               np.allclose(own, ach, atol=1e-12))
        ck.info("injection_reorder on 15,706 days x 3 mouths, three targets: %.1f s" % (time.time() - t0))
        Q2, ach2, _ = I.injection_reorder(aQ, Q, aH_shift, cal.didx, 0.15, lc, np.random.default_rng(100))
        Q3, ach3, _ = I.injection_reorder(aQ, Q, aH_shift, cal.didx, 0.15, lc, np.random.default_rng(100))
        ok_r = bool(np.array_equal(Q2, Q3) and np.array_equal(ach2, ach3))
        ck("reproducible under the same seed", True, ok_r, ok_r)
        aQc = aQ + 1e-7 * rng.random(aQ.shape)
        tau0c = np.array([own_tau_aligned(aQc[:, m], aH_shift[:, m], lc[m])[0] for m in range(3)])
        Q4, ach4, mix4, perm4 = I.injection_reorder(aQc, Q, aH_shift, cal.didx, -0.5, lc, np.random.default_rng(3), return_perm=True)
        ok4 = bool(np.array_equal(Q4, Q) and np.all(mix4 == 0) and np.allclose(ach4, tau0c, atol=1e-12))
        ck("tie-free anomalies, zero mixing: identity, mixing 0, tau = observed", (True, [0.0, 0.0, 0.0]), (bool(np.array_equal(Q4, Q)), mix4.tolist()), ok4)
        n_tied = [int(sum(np.unique(aQ[bins == b, m]).size < (bins == b).sum() for b in np.unique(bins))) for m in range(3)]
        ck.info("PIT anomalies tie within bins: bins with ties per mouth %s of %d" % (n_tied, np.unique(bins).size))
        Q5, ach5, mix5, perm5 = I.injection_reorder(aQ, Q, aH_shift, cal.didx, -0.5, lc, np.random.default_rng(3), return_perm=True)
        ok5 = bool(np.all(mix5 == 0) and all(np.array_equal(aQ[perm5[:, m], m], aQ[:, m]) for m in range(3)) and np.allclose(ach5, tau0, atol=1e-12))
        ck("PIT anomalies, zero mixing: mixing 0, anomaly series unchanged, tau = observed", True, ok5, ok5)
        moved = [round(float((perm5[:, m] != np.arange(cal.nd)).mean()), 3) for m in range(3)]
        ck("PIT anomalies, zero mixing: identity (Q_inj = Q, no dependence injected)", "0 days moved", "share of days moved %s" % moved,
           np.array_equal(Q5, Q))
        Q6, ach6, _ = I.injection_reorder(aQ[:, 0], Q[:, 0], aH_shift[:, 0], cal.didx, 0.10, 2, np.random.default_rng(7))
        ck("1-D call (one mouth) works and reaches the target", 0.10, round(float(ach6[0]), 4), Q6.ndim == 1 and abs(ach6[0] - 0.10) <= 0.01)


def toy_chain(lag=2, p=0.95, aH_obs=None):
    """A transparent chain for the power study: N_J = days with Q above its p-quantile and H above its p-quantile exactly `lag` days
    earlier; with aH_obs, depth full also returns tau_adj_lc = tau of the recomputed PIT of Q against the observed H anomalies at lag."""
    def chain(Q, H, cal, cfg, depth):
        Q = np.asarray(Q, np.float64)
        H = np.asarray(H, np.float64)
        eq = Q > np.quantile(Q, p, axis=0)
        eh = H > np.quantile(H, p, axis=0)
        out = {"NJ": (eq[lag:] & eh[:-lag]).sum(axis=0).astype(np.float64)}
        if aH_obs is not None and depth == "full":
            aQ = own_pit(np.log(Q), cal.didx)
            out["tau_adj_lc"] = np.array([own_tau_aligned(aQ[:, m], I.shift_series(aH_obs[:, m], lag), lag)[0] for m in range(Q.shape[1])])
        return out
    return chain


def test_power_study_toy_chain():
    """Design test (power study, 4.3, 4.9, D12, design section 9) with a transparent chain: rows per (effect, scope) with the
    p2_power_v1.csv columns; the documented seed path (rng_path(INJECT, injection, effect index); rng_path(N1, b, 1000 (effect + 1) +
    injection) for the full nulls) reproduced here: achieved_tau_mean, the detection shares (BH global, count test p_field_count < 0.05,
    pooled E null p < 0.05, G2 (a) their conjunction against the observed N1 null), the full-null decisions and the verification
    agreement share equal the values recomputed by the tester; achieved tau within 0.01 of the 0.15 target; with the PIT recomputed on
    the injected Q (the chain's own adjusted tau) within 0.02; detection at 0.15 above detection at 0.0; deterministic."""
    with Checks("power_toy") as ck:
        cal, _, _, _ = make_calendar(20, 1981)
        rng = np.random.default_rng(29)
        Q, H = seasonal_world(cal, 3, rng)
        aQ = own_pit(np.log(Q), cal.didx)
        aH = own_pit(H, cal.didx)
        lc = np.array([2, 2, 2])
        w = np.ones(3)
        chain = toy_chain(2)
        B = 99
        null_T = np.array([chain(Q, H[cal.n1_index(np.random.default_rng(1000 + b))], cal, None, "nj")["NJ"] for b in range(B)])
        series = {"Q": Q, "H": H, "cal": cal, "aQ": aQ, "aH": aH, "lc": lc, "sea": np.array(["Black Sea"] * 3), "w": w,
                  "member": "merra2", "window": "W1"}

        def rng_path(kind, b, sub=0):
            return np.random.default_rng(np.random.SeedSequence(4242, spawn_key=(int(kind), int(b), int(sub))))

        targets, n_inj, n_full, B_full = (0.0, 0.15), 6, 2, 15
        t0 = time.time()
        rows = I.power_study(series, {}, null_T, targets=targets, n_inj=n_inj, n_full=n_full, rng_path=rng_path, chain=chain, B_full=B_full)
        rows2 = I.power_study(series, {}, null_T, targets=targets, n_inj=n_inj, n_full=n_full, rng_path=rng_path, chain=chain, B_full=B_full)
        cols = ["member", "window", "effect_tau", "scope", "n_injections", "achieved_tau_mean", "achieved_tau_sd", "det_bh_global", "det_count_test",
                "det_pooled_E", "det_g2_a", "verification", "B_null"]
        ck("rows: 2 effects x (national, Black Sea)", 4, len(rows), len(rows) == 4)
        missing = [c for c in cols if any(c not in r for r in rows)]
        ck("rows carry the p2_power_v1.csv columns", [], missing, not missing)
        aH_shift = np.stack([I.shift_series(aH[:, m], lc[m]) for m in range(3)], axis=1)

        def decide(T, null):
            ft = I.field_tests(T, null)
            dp = I.pooled_excess_null_p(T, null, w)[0] < 0.05
            return np.array([ft["bh_global"], ft["p_field_count"] < 0.05, dp, ft["bh_global"] and ft["p_field_count"] < 0.05 and dp], np.float64)

        for e, target in enumerate(targets):
            taus, dec, dec_full, agree = [], [], [], []
            for j in range(n_inj):
                Q_inj, ach, _ = I.injection_reorder(aQ, Q, aH_shift, cal.didx, target, lc, rng_path(I.KIND["INJECT"], j, e))
                taus.append(float(np.mean(ach)))
                T = chain(Q_inj, H, cal, None, "full")["NJ"]
                d = decide(T, null_T)
                dec.append(d)
                if j < n_full:
                    nf = np.array([chain(Q_inj, H[cal.n1_index(rng_path(I.KIND["N1"], b, 1000 * (e + 1) + j))], cal, None, "nj")["NJ"]
                                   for b in range(B_full)])
                    df = decide(T, nf)
                    dec_full.append(df)
                    agree.append(float(df[3] == d[3]))
            dec = np.array(dec)
            row = [r for r in rows if r["effect_tau"] == target and r["scope"] == "national"][0]
            got = (row["achieved_tau_mean"], row["det_bh_global"], row["det_count_test"], row["det_pooled_E"], row["det_g2_a"], row["verification"],
                   row["det_g2_a_full"])
            truth = (float(np.mean(taus)), *dec.mean(axis=0).tolist(), float(np.mean(agree)), float(np.mean(np.array(dec_full)[:, 3])))
            ok = all(abs(a - b) < 1e-12 for a, b in zip(got, truth))
            ck("effect %.2f national: achieved tau, detections, verification and full-null G2 (a) equal the tester's recomputation" % target,
               np.round(truth, 4).tolist(), np.round(got, 4).tolist(), ok)
        r0 = [r for r in rows if r["effect_tau"] == 0.0 and r["scope"] == "national"][0]
        r15 = [r for r in rows if r["effect_tau"] == 0.15 and r["scope"] == "national"][0]
        ck("effect 0.15: achieved tau within 0.01 of the target", "0.15 +- 0.01", round(r15["achieved_tau_mean"], 4), abs(r15["achieved_tau_mean"] - 0.15) <= 0.01)
        ck("effect 0.15: BH global, count test, pooled E and G2 (a) detect in every injection", (1.0, 1.0, 1.0, 1.0),
           (r15["det_bh_global"], r15["det_count_test"], r15["det_pooled_E"], r15["det_g2_a"]),
           r15["det_bh_global"] == 1.0 and r15["det_count_test"] == 1.0 and r15["det_pooled_E"] == 1.0 and r15["det_g2_a"] == 1.0)
        ck("detection at effect 0.0 not above detection at 0.15", "<= %.2f" % r15["det_g2_a"], r0["det_g2_a"], r0["det_g2_a"] <= r15["det_g2_a"])
        ck("verification_n = 2, B_null 99, B_null_full 15, member and window carried", (2, 99, 15, "merra2", "W1"),
           (r15["verification_n"], r15["B_null"], r15["B_null_full"], r15["member"], r15["window"]),
           r15["verification_n"] == 2 and r15["B_null"] == 99 and r15["B_null_full"] == 15 and r15["member"] == "merra2" and r15["window"] == "W1")
        same = all(all((rows[k][c] == rows2[k][c]) or (isinstance(rows[k][c], float) and np.isnan(rows[k][c]) and np.isnan(rows2[k][c])) for c in rows[k])
                   for k in range(4))
        ck("deterministic under the same rng_path", True, same, same)
        rows_t = I.power_study(series, {}, null_T, targets=(0.15,), n_inj=3, n_full=0, rng_path=rng_path, chain=toy_chain(2, aH_obs=aH), B_full=0)
        rt = [r for r in rows_t if r["scope"] == "national"][0]
        ck("chain with the PIT recomputed on the injected Q: achieved adjusted tau within 0.02 of 0.15", "0.15 +- 0.02", round(rt["achieved_tau_mean"], 4),
           abs(rt["achieved_tau_mean"] - 0.15) <= 0.02)
        ck.info("power_study toy chain: %.1f s" % (time.time() - t0))


def test_power_study_default_chain_integration():
    """Integration of the design's default (chain=None imports events.mouth_chain, whose ReplicateResult exposes NJ through __getitem__
    and tau_adj as an attribute): _chain_nj_tau must read N_J per mouth (truth res['NJ']) and the adjusted tau at l_c per mouth (truth
    res.tau_adj[m, l_c + 3]); power_study with chain=None must return rows with finite detections."""
    with Checks("power_default_chain") as ck:
        E = events_module()
        if E is None:
            ck("skipped: events not importable", "skip", "skip", True)
            return
        cal, _, _, _ = make_calendar(6, 1981)
        rng = np.random.default_rng(30)
        Q, H = seasonal_world(cal, 3, rng)
        aQ = own_pit(np.log(Q), cal.didx)
        aH = own_pit(H, cal.didx)
        lc = np.array([2, 0, 5])
        res = E.mouth_chain(Q, H, cal, None, "full")
        nj_obs = np.array(res["NJ"], np.float64)
        tl_obs = np.array([res.tau_adj[m, lc[m] + 3] for m in range(3)])
        tl_own = np.array(res["tau_adj_lc"], np.float64)
        try:
            nj, tl = I._chain_nj_tau(res, lc)
            got = (np.atleast_1d(nj).tolist(), np.round(np.atleast_1d(tl), 6).tolist())
            ok = bool(np.shape(nj) == (3,) and np.array_equal(nj, nj_obs) and np.shape(tl) == (3,)
                      and (np.allclose(tl, tl_obs, equal_nan=True) or np.allclose(tl, tl_own, equal_nan=True)))
        except Exception as exc:  # noqa: BLE001
            got, ok = "raised %r" % (exc,), False
        ck("_chain_nj_tau on a ReplicateResult: N_J per mouth and the adjusted tau per mouth (at the observed l_c or at the replicate's l_c)",
           (nj_obs.tolist(), "%s or %s" % (np.round(tl_obs, 6).tolist(), np.round(tl_own, 6).tolist())), got, ok)
        null_T = np.array([np.array(E.mouth_chain(Q, np.ascontiguousarray(H[cal.n1_index(np.random.default_rng(500 + b))]), cal, None, "nj")["NJ"],
                                    np.float64) for b in range(8)])
        series = {"Q": Q, "H": H, "cal": cal, "aQ": aQ, "aH": aH, "lc": lc, "sea": np.array(["Aegean"] * 3), "w": np.ones(3)}
        try:
            rows = I.power_study(series, None, null_T, targets=(0.10,), n_inj=2, n_full=1, chain=None, B_full=3)
            fin = bool(rows) and all(np.isfinite(r["det_g2_a"]) and np.isfinite(r["achieved_tau_mean"]) for r in rows)
            result = "rows %d, finite %s" % (len(rows), fin)
        except Exception as exc:  # noqa: BLE001
            fin, result = False, "raised %r" % (exc,)
        ck("power_study with chain=None (events.mouth_chain) returns rows with finite detections", "rows with finite detections", result, fin)


# ================================================================================================ count-based trends (4.7)
def test_count_trend_slopes_vs_converged_fit():
    """Design test (4.7): count_trend_slopes equals a Newton-Raphson Poisson fit to convergence within 1e-8 per decade (full rows and rows
    with missing years); the Pearson dispersion chi-square / (n - 2) and the NB2 moment estimate alpha = sum((y - mu)^2 - mu) / mu^2 / (n - 2)
    by hand; the negative binomial check applied exactly where the dispersion exceeds 1.5; on Poisson rows (mean 20, 43 years) the share
    with the check applied equals P(chi-square(41) > 61.5) = 0.021 within 3 SE; the NB slope equals an independent NB2 maximum
    likelihood fit at the same alpha within 1e-8 per decade."""
    with Checks("trend_slopes") as ck:
        rng = np.random.default_rng(31)
        years = np.arange(1981, 2024, dtype=np.float64)
        x = years - years.mean()
        m = 6
        beta1 = rng.uniform(-0.03, 0.03, m)
        Y = rng.poisson(np.exp(1.8 + beta1[:, None] * x[None, :])).astype(np.float64)
        got = I.count_trend_slopes(Y, years)
        truth = np.array([10 * own_poisson_fit(Y[i], x)[0][1] for i in range(m)])
        ck("slopes per decade equal the converged Poisson fit (max abs diff)", "< 1e-8", float(np.max(np.abs(got - truth))), np.max(np.abs(got - truth)) < 1e-8)
        Ym = Y.copy()
        Ym[1, [3, 10, 20]] = np.nan
        Ym[4, 40] = np.nan
        gotm = I.count_trend_slopes(Ym, years)
        truthm = np.array([10 * own_poisson_fit(Ym[i], x)[0][1] for i in range(m)])
        ck("missing years: per-row fit on the remaining years (max abs diff)", "< 1e-8", float(np.max(np.abs(gotm - truthm))), np.max(np.abs(gotm - truthm)) < 1e-8)
        det = I.count_trend_slopes(Ym, years, details=True)
        disp_t, alpha_t = [], []
        for i in range(m):
            _, mu = own_poisson_fit(Ym[i], x)
            y = Ym[i][np.isfinite(Ym[i])]
            disp_t.append(((y - mu) ** 2 / mu).sum() / (y.size - 2))
            alpha_t.append((((y - mu) ** 2 - mu) / mu ** 2).sum() / (y.size - 2))
        ck("details: Pearson dispersion by hand (max abs diff)", "< 1e-6", float(np.max(np.abs(det["dispersion"] - disp_t))), np.max(np.abs(det["dispersion"] - disp_t)) < 1e-6)
        ck("details: n_years counts the finite years", [43, 40, 43, 43, 42, 43], det["n_years"].tolist(), det["n_years"].tolist() == [43, 40, 43, 43, 42, 43])
        ck("details: nb_applied is exactly dispersion > 1.5", True, bool(np.array_equal(det["nb_applied"], det["dispersion"] > 1.5)),
           np.array_equal(det["nb_applied"], det["dispersion"] > 1.5))
        Yp = rng.poisson(20.0, (600, 43)).astype(np.float64)
        share = float(I.count_trend_slopes(Yp, years, details=True)["nb_applied"].mean())
        pt = float(stats.chi2.sf(1.5 * 41, 41))
        tol = 3 * math.sqrt(pt * (1 - pt) / 600)
        ck("Poisson rows: share with the NB check applied equals P(chi2(41) > 61.5)", round(pt, 4), round(share, 4), abs(share - pt) <= tol, tol=round(tol, 4))
        mu_t = np.exp(1.5 + 0.03 * x)
        Yo = rng.negative_binomial(2.0, 2.0 / (2.0 + mu_t), (4, 43)).astype(np.float64)
        deto = I.count_trend_slopes(Yo, years, details=True)
        ck("overdispersed NB2 counts (alpha 0.5): check applied at every row", True, deto["nb_applied"].tolist(), deto["nb_applied"].all())
        a_hand = []
        nb_t = []
        for i in range(4):
            _, mu = own_poisson_fit(Yo[i], x)
            a_hand.append((((Yo[i] - mu) ** 2 - mu) / mu ** 2).sum() / 41)
            nb_t.append(10 * own_nb2_fit(Yo[i], x, max(a_hand[-1], 1e-8))[1])
        ck("NB2 moment estimate of alpha by hand (max abs diff)", "< 1e-8", float(np.max(np.abs(deto["nb_alpha"] - a_hand))), np.max(np.abs(deto["nb_alpha"] - a_hand)) < 1e-8)
        ck("NB slope per decade equals an independent NB2 maximum likelihood fit at that alpha (max abs diff)", "< 1e-8",
           float(np.max(np.abs(deto["nb_slope_per_decade"] - nb_t))), np.max(np.abs(deto["nb_slope_per_decade"] - nb_t)) < 1e-8)
        ck("poisson_slopes (script 75 copy) equals the converged fit at full rows", "< 1e-8", float(np.max(np.abs(10 * I.poisson_slopes(Y, x) - truth))),
           np.max(np.abs(10 * I.poisson_slopes(Y, x) - truth)) < 1e-8)


def test_trend_permutation_size_power_and_sharing():
    """Spec 4.7: significance from the shared water-year permutation (the same permutation for every mouth); size at 0.05 under iid counts
    at most 0.05 + 3 SE (20 worlds x 30 mouths, B = 199), power above 0.9 for a 3 % per year trend, null slopes reproducible from the seed
    and the two-sided p formula."""
    with Checks("trend_perm") as ck:
        years = np.arange(1981, 2024, dtype=np.float64)
        rng = np.random.default_rng(32)
        rej = n = 0
        for _ in range(8 if FAST else 20):
            Y = rng.poisson(8.0, (30, 43)).astype(np.float64)
            p, _ = I.trend_permutation(Y, years, np.random.default_rng(int(rng.integers(1 << 30))), B=199)
            rej += int((p <= 0.05).sum())
            n += p.size
        ck("size at 0.05 under iid Poisson counts (%d mouth-worlds)" % n, "<= %.4f" % size_bound(n), round(rej / n, 4), rej / n <= size_bound(n))
        x = years - years.mean()
        Yt = rng.poisson(np.exp(2.0 + 0.03 * x), (30, 43)).astype(np.float64)
        pt, _ = I.trend_permutation(Yt, years, np.random.default_rng(3), B=199)
        ck("power: 3 % per year trend detected at 0.05 at more than 90 % of mouths", "> 0.9", round(float((pt <= 0.05).mean()), 3), (pt <= 0.05).mean() > 0.9)
        Y = rng.poisson(8.0, (4, 43)).astype(np.float64)
        p, null = I.trend_permutation(Y, years, np.random.default_rng(77), B=25)
        r2 = np.random.default_rng(77)
        truth = np.array([I.count_trend_slopes(Y[:, r2.permutation(43)], years) for _ in range(25)])
        ck("null slopes reproduce the shared permutation sequence of the seed", True, bool(np.allclose(null, truth)), np.allclose(null, truth))
        obs = I.count_trend_slopes(Y, years)
        p_truth = (1 + (np.abs(null) >= np.abs(obs)[None, :]).sum(axis=0)) / 26
        ck("two-sided p = [1 + #{|slope_b| >= |slope_obs|}] / (B + 1)", True, bool(np.allclose(p, p_truth)), np.allclose(p, p_truth))


# Calibrated sizes of the module default (moving blocks of 5 years, B = 199) on 43-year series, from the Monte Carlo calibration of
# 12 September 2026 (item B5): review/p2_mann_kendall_calibration_v1.md and review/p2_mann_kendall_calibration_v1.csv, seed
# 20260912, W = 2000 worlds per case. None means the nominal 0.05 is the truth: validity does hold for the iid case, and there the
# check keeps the one-sided bound 0.05 + 3 SE. For the autocorrelated cases no estimator of the family is nominal at these record
# lengths (the calibration measured 18 of them, including the stationary bootstrap), so the truth of the check is the measured size
# and the check is two-sided; a change of the estimator must therefore recalibrate rather than move a tolerance.
MK_CALIBRATION_W = 2000
MK_CALIBRATED_SIZE = {"iid Gaussian": None,                                   # calibrated 0.0590, nominal bound kept
                      "Gaussian AR(1) 0.2": 0.0640,
                      "Gaussian AR(1) 0.4": 0.0745,
                      "Poisson counts, AR(1) 0.4 log intensity": 0.0735}
# v5 (14 September 2026): paired difference in rejection at 0.05, module default (moving blocks of 5 years) minus the design-rule
# reading (non-overlapping blocks of 2 to 5 years), Gaussian AR(1) 0.4, 43 water years, on the same 2,000 worlds, with its standard
# error; review/p2_mann_kendall_calibration_v2.csv (row_type paired_difference). The Wilks (1997) adaptive length measured in the
# same calibration is not better than the default (paired difference -0.0070, SE 0.0039, at 43 water years).
MK_CALIBRATED_PAIRED_DIFF = {"Gaussian AR(1) 0.4": (-0.0325, 0.0046)}


def own_block_rule(y, lo=2, hi=5):
    """The design's block-length rule written here: smallest L in 2..5 whose non-overlapping block means have a lag-1 autocorrelation
    inside the Anderson 95 % bounds (-1 -+ 1.96 sqrt(nb - 2)) / (nb - 1); 5 when every length is significant."""
    n = y.size
    z = stats.norm.ppf(0.975)
    for L in range(lo, hi + 1):
        nb = n // L
        if nb < 4:
            return L
        c = y[:nb * L].reshape(nb, L).mean(axis=1)
        c = c - c.mean()
        den = (c ** 2).sum()
        if den <= 0:
            return L
        r1 = (c[:-1] * c[1:]).sum() / den
        if (-1 - z * math.sqrt(nb - 2)) / (nb - 1) <= r1 <= (-1 + z * math.sqrt(nb - 2)) / (nb - 1):
            return L
    return hi


def own_mbb_p(y, rng, B, L):
    """Moving-block bootstrap Mann-Kendall p written here (overlapping blocks of L years, B replicates), for the fix reference."""
    n = y.size
    need = int(math.ceil(n / L))
    S0 = own_mk_S(y)
    Sn = np.array([own_mk_S(np.concatenate([y[s:s + L] for s in rng.integers(0, n - L + 1, need)])[:n]) for _ in range(B)])
    return (1 + (np.abs(Sn) >= abs(S0)).sum()) / (B + 1)


def test_mann_kendall_and_block_bootstrap():
    """Spec 4.7 checks: S equals the pairwise sign sum, the tie-corrected variance, the Sen slope and the raw p by hand; the block bootstrap
    resampling reproduced from the seed for the module default (moving blocks since the fix round of inference v2: ceil(n / L) starts
    drawn from 0 to n - L per replicate, record length kept; truth own_mbb_p and the replicate S written here) and for
    scheme="nonoverlapping" (v1: non-overlapping blocks drawn with replacement); the block-length rule equals the design rule written
    here on 300 series; sizes at 0.05 of the module default block bootstrap on 43-year series (design: nominal on AR(1) counts), at most
    0.05 + 3 SE: iid, Gaussian AR(1) 0.2 and 0.4, Poisson counts with an AR(1) 0.4 log intensity; the sizes of the design rule reading
    (non-overlapping blocks of 2 to 5 years) and of Hamed and Rao are logged, with a moving-block reference.
    v3 correction: v2 reproduced the v1 default scheme (non-overlapping) and took the design rule as the size target; the fix round moved
    the default to moving blocks of MK_BLOCK_LEN_DEFAULT years (the design rule had size 0.1025 at AR(1) 0.4 in v2), so the reproduction
    check names its scheme and the size checks target the default.
    v4 correction (12 September 2026, item B5): the size checks of the three autocorrelated cases asserted exact validity (0.05 plus
    three standard errors), a property no block bootstrap Mann-Kendall has at 43 or 26 water years. The Monte Carlo calibration of
    review/p2_mann_kendall_calibration_v1.md (seed 20260912, W = 2000, B = 199, 18 estimators including the stationary bootstrap and
    the Kunsch length, 5 cases, both record lengths) measured every alternative: none is nominal at Gaussian AR(1) 0.4, the module
    default is at or near the best of the family, and the stationary bootstrap is worse. The estimator therefore stands and the
    truth of these checks is now the calibrated size (MK_CALIBRATED_SIZE, two-sided within three standard errors of the difference),
    while the iid case keeps the nominal one-sided bound because validity holds there. A further check asserts, in the same worlds,
    that the default stays below the design-rule reading and Hamed and Rao at Gaussian AR(1) 0.4, which is the reason for the
    default."""
    with Checks("mann_kendall") as ck:
        rng = np.random.default_rng(33)
        y = np.round(rng.normal(size=43), 0)
        n = y.size
        S = sum(np.sign(y[j] - y[i]) for i in range(n) for j in range(i + 1, n))
        mk = I.mann_kendall(y[None, :])
        ck("mann_kendall S equals the pairwise sign sum", S, float(mk["S"][0]), abs(mk["S"][0] - S) < 1e-12)
        _, cnt = np.unique(y, return_counts=True)
        var0 = n * (n - 1) * (2 * n + 5) / 18 - (cnt * (cnt - 1) * (2 * cnt + 5)).sum() / 18
        ck("tie-corrected variance", var0, float(mk["var0"][0]), abs(mk["var0"][0] - var0) < 1e-9)
        sen = np.median([(y[j] - y[i]) / (j - i) for i in range(n) for j in range(i + 1, n)])
        ck("Sen slope = median pairwise slope", sen, float(mk["sen"][0]), abs(mk["sen"][0] - sen) < 1e-12)
        z = (S - np.sign(S)) / math.sqrt(var0)
        ck("raw p = 2 sf(|Z|) with the continuity correction", round(2 * stats.norm.sf(abs(z)), 12), round(float(mk["p_raw"][0]), 12),
           abs(mk["p_raw"][0] - 2 * stats.norm.sf(abs(z))) < 1e-12)
        mono = np.arange(43.0)
        r = I.mann_kendall_block_bootstrap(mono, np.random.default_rng(1), B=99, block_len=3)
        ck("monotone series: S = 903, block length 3, p_block = 1/(B + 1)", (903.0, 3, 0.01), (r["S"], r["block_len"], r["p_block"]),
           r["S"] == 903.0 and r["block_len"] == 3 and abs(r["p_block"] - 0.01) < 1e-12)
        yb = rng.normal(size=43)
        rb = I.mann_kendall_block_bootstrap(yb, np.random.default_rng(5), B=60, block_len=3, scheme="nonoverlapping")
        rr = np.random.default_rng(5)
        blocks = yb[:42].reshape(14, 3)
        Sn = np.array([own_mk_S(blocks[rr.integers(0, 14, 15)].ravel()[:43]) for _ in range(60)])
        ok_s = bool(np.array_equal(Sn, rb["S_null"]) and abs(rb["p_block"] - (1 + (np.abs(Sn) >= abs(own_mk_S(yb))).sum()) / 61) < 1e-12)
        ck("non-overlapping scheme: replicates reproduced from the seed (14 blocks of 3 years, 15 drawn, 43 kept) and p formula", True, ok_s, ok_s)
        ym = np.random.default_rng(606).normal(size=43)
        Lm = int(I.MK_BLOCK_LEN_DEFAULT)
        rm = I.mann_kendall_block_bootstrap(ym, np.random.default_rng(6), B=60)
        rr6 = np.random.default_rng(6)
        Sm = np.array([own_mk_S(np.concatenate([ym[s:s + Lm] for s in rr6.integers(0, 43 - Lm + 1, int(math.ceil(43 / Lm)))])[:43]) for _ in range(60)])
        p_ref = own_mbb_p(ym, np.random.default_rng(6), 60, Lm)
        ok_m = bool(rm["scheme"] == "moving" and rm["block_len"] == Lm and np.array_equal(Sm, rm["S_null"]) and abs(rm["p_block"] - p_ref) < 1e-12)
        ck("module default: moving blocks of %d years, replicates and p reproduced from the seed (own_mbb_p)" % Lm, True, ok_m, ok_m)
        bad = sum(own_block_rule(v) != I._block_len_select(v) for v in (ar1(rng.normal(size=43), rng.uniform(0, 0.95)) for _ in range(300)))
        ck("block-length rule equals the design rule on 300 AR(1) series (mismatches)", 0, bad, bad == 0)
        W = 150 if FAST else (MK_CALIBRATION_W if FULL else 400)
        bnd = size_bound(W)
        t0 = time.time()
        sizes = {}
        paired = {}
        for label, gen in (("iid Gaussian", lambda: rng.normal(size=43)),
                           ("Gaussian AR(1) 0.2", lambda: ar1(rng.normal(size=93), 0.2)[50:]),
                           ("Gaussian AR(1) 0.4", lambda: ar1(rng.normal(size=93), 0.4)[50:]),
                           ("Poisson counts, AR(1) 0.4 log intensity", lambda: rng.poisson(8.0 * np.exp(ar1(0.3 * math.sqrt(0.84) * rng.normal(size=93), 0.4)[50:]))
                            .astype(np.float64))):
            rej = rej_hr = rej_rule = 0
            Ls = []
            d_rows = []
            for wld in range(W):
                v = gen()
                rv = I.mann_kendall_block_bootstrap(v, np.random.default_rng(wld), B=199)
                a_def = rv["p_block"] <= 0.05
                rej += a_def
                rej_hr += rv["p_hr"] <= 0.05
                Ls.append(rv["block_len_rule"])
                a_rule = I.mann_kendall_block_bootstrap(v, np.random.default_rng(wld), B=199, block_len="design_rule",
                                                        scheme="nonoverlapping")["p_block"] <= 0.05
                rej_rule += a_rule
                d_rows.append(float(a_def) - float(a_rule))
            sizes[label] = {"default": rej / W, "design_rule": rej_rule / W, "hamed_rao": rej_hr / W}
            paired[label] = (float(np.mean(d_rows)), float(np.std(d_rows, ddof=1)) / math.sqrt(W))
            cal = MK_CALIBRATED_SIZE[label]
            if cal is None:                                  # iid: validity holds, so the nominal bound stays the truth
                ck("block bootstrap size, %s, module default (moving blocks of %d years, %d series)"
                   % (label, I.MK_BLOCK_LEN_DEFAULT, W), "<= %.4f (nominal, 0.05 + 3 SE)" % bnd, round(rej / W, 4), rej / W <= bnd)
            else:                                            # autocorrelated: the truth is the calibrated size, two-sided
                tol = 3.0 * math.sqrt(cal * (1 - cal) / W + cal * (1 - cal) / MK_CALIBRATION_W)
                ck("block bootstrap size, %s, module default (moving blocks of %d years, %d series)"
                   % (label, I.MK_BLOCK_LEN_DEFAULT, W), "%.4f +- %.4f (calibrated at W = %d, not nominal)" % (cal, tol, MK_CALIBRATION_W),
                   round(rej / W, 4), abs(rej / W - cal) <= tol)
            ck.info("%s: design rule reading (non-overlapping, 2 to 5 years) size %.4f; Hamed and Rao size %.4f; rule lengths %s"
                    % (label, rej_rule / W, rej_hr / W, dict(zip(*[a.tolist() for a in np.unique(Ls, return_counts=True)]))))
        # the ordering that justifies keeping the moving 5-year block as the default (calibration section 5 item 4)
        s4 = sizes["Gaussian AR(1) 0.4"]
        ck("at Gaussian AR(1) 0.4 the module default is no worse than the design rule reading or Hamed and Rao (same worlds)",
           "default <= min(design rule, Hamed and Rao)", (round(s4["default"], 4), round(s4["design_rule"], 4), round(s4["hamed_rao"], 4)),
           s4["default"] <= min(s4["design_rule"], s4["hamed_rao"]) + 1e-12)
        # v5: the paired difference in rejection (default minus design rule, same worlds) against its calibrated value, a sharper
        # truth than the size band (calibration v2: -0.0325, SE 0.0046 at W = 2000)
        d_cal, se_cal = MK_CALIBRATED_PAIRED_DIFF["Gaussian AR(1) 0.4"]
        d_t, se_t = paired["Gaussian AR(1) 0.4"]
        tol_d = 3.0 * math.sqrt(se_t ** 2 + se_cal ** 2)
        ck("at Gaussian AR(1) 0.4 the paired difference in rejection, default minus design rule (%d worlds), equals the calibrated "
           "difference" % W, "%.4f +- %.4f (calibration v2, W = %d)" % (d_cal, tol_d, MK_CALIBRATION_W), "%.4f (SE %.4f)" % (d_t, se_t),
           abs(d_t - d_cal) <= tol_d)
        if FULL:
            ck("P2_FULL: the default rejects less often than the design rule at Gaussian AR(1) 0.4 (paired difference + 3 SE < 0)",
               "< 0", round(d_t + 3.0 * se_t, 4), d_t + 3.0 * se_t < 0)
        if not FAST:
            rej5 = sum(own_mbb_p(ar1(rng.normal(size=93), 0.4)[50:], np.random.default_rng(w5), 199, 5) <= 0.05 for w5 in range(W))
            ck.info("reference (not the module): moving-block bootstrap with 5-year blocks, Gaussian AR(1) 0.4: size %.4f" % (rej5 / W))
        ck.info("Mann-Kendall sizes: %.0f s" % (time.time() - t0))


def test_lmf_annual_split_moving_sea_member():
    """Spec 4.7: annual LMF = joint count over the month-matched expected count (hand case); the split test (permuting whole water years)
    detects a shift and keeps its size; moving windows; block-weighted sea slopes; the member-agreement truth table (D4)."""
    with Checks("lmf_split") as ck:
        cal, _, _, _ = make_calendar(2, 1981)
        rng = np.random.default_rng(34)
        qwin = rng.random(cal.nd)
        uQ = 0.9
        p_mon = np.array([np.nan] + [(qwin[cal.month == mo] > uQ).mean() for mo in range(1, 13)])
        hp = np.array([10, 40, 100, 400, 500, 700])
        pairs = np.array([[10, 12, 2], [100, 103, 3], [500, 498, -2]])
        truth = np.array([2, 1]) / np.array([p_mon[cal.month[hp[:3]]].sum(), p_mon[cal.month[hp[3:]]].sum()])
        got = I.lmf_annual(pairs, hp, qwin, uQ, cal.month, cal)
        ck("lmf_annual hand case (two water years)", np.round(truth, 6).tolist(), np.round(got, 6).tolist(), np.allclose(got, truth))
        ck("lmf_annual accepts the t_H array", True, bool(np.allclose(I.lmf_annual(pairs[:, 0], hp, qwin, uQ, cal.month, cal), truth)),
           np.allclose(I.lmf_annual(pairs[:, 0], hp, qwin, uQ, cal.month, cal), truth))
        got3 = I.lmf_annual(pairs, hp[:3], qwin, uQ, cal.month, cal)
        ck("lmf_annual NaN where the expected count is 0", True, bool(np.isnan(got3[1]) and abs(got3[0] - truth[0]) < 1e-12),
           np.isnan(got3[1]) and abs(got3[0] - truth[0]) < 1e-12)
        cal43, _, _, _ = make_calendar(43, 1981)
        halves = cal43.split_halves()
        s = np.r_[rng.normal(5, 1, 21), rng.normal(8, 1, 22)]
        p = I.split_test(s, halves, np.random.default_rng(2), B=999)
        ck("split test detects a shift of 3 sd (p <= 0.01)", "<= 0.01", p, p <= 0.01)
        worlds = 150 if FAST else 400
        rej = sum(I.split_test(rng.normal(size=43), halves, np.random.default_rng(wl), B=199) <= 0.05 for wl in range(worlds))
        ck("split test size at 0.05 (%d worlds)" % worlds, "<= %.4f" % size_bound(worlds), rej / worlds, rej / worlds <= size_bound(worlds))
        d_obs = s[21:].mean() - s[:21].mean()
        r2 = np.random.default_rng(9)
        lab = np.where(halves[1], 1, 0)
        null = []
        for _ in range(50):
            lp = lab[r2.permutation(43)]
            null.append(s[lp == 1].mean() - s[lp == 0].mean())
        p_truth = (1 + (np.abs(null) >= abs(d_obs)).sum()) / 51
        p9 = I.split_test(s, halves, np.random.default_rng(9), B=50)
        ck("split test p reproduces the permutation formula of the seed", p_truth, p9, abs(p9 - p_truth) < 1e-12)
        mw = I.moving_windows(np.array([1, 2, 3, 4, 5.0]), 3)
        ck("moving_windows hand [2, 3, 4]", [2, 3, 4], mw.tolist(), np.allclose(mw, [2, 3, 4]))
        mw2 = I.moving_windows(np.array([[1, np.nan, 3, 4.0]]), 2)
        ck("moving_windows nanmean and 2-D shape", [[1, 3, 3.5]], mw2.tolist(), np.allclose(mw2, [[1, 3, 3.5]]))
        ck("moving_windows: 43 years and width 20 give 24 windows; too short gives an empty axis", (24, 0),
           (I.moving_windows(np.arange(43.0), 20).size, I.moving_windows(np.arange(5.0), 20).size),
           I.moving_windows(np.arange(43.0), 20).size == 24 and I.moving_windows(np.arange(5.0), 20).size == 0)
        ss = I.sea_slope_summary(np.array([1, 2, 3, 4.0]), np.array([1, 1, 0.5, 0.5]), np.array(["Black Sea", "Black Sea", "Aegean", "Aegean"]))
        ck("sea_slope_summary block-weighted means", (1.5, 3.5, round(6.5 / 3, 9)), (ss["Black Sea"]["slope"], ss["Aegean"]["slope"], round(ss["national"]["slope"], 9)),
           abs(ss["Black Sea"]["slope"] - 1.5) < 1e-12 and abs(ss["Aegean"]["slope"] - 3.5) < 1e-12 and abs(ss["national"]["slope"] - 6.5 / 3) < 1e-12)
        bad = []
        vals = [-1.0, 0.0, 1.0, np.nan]
        for a, b, c in itertools.product(vals, vals, vals):
            r = I.member_agreement({"merra2_W1": a, "merra2_W2": b, "era5_W2": c})
            fin = all(np.isfinite(v) for v in (a, b, c))
            tm = fin and np.sign(b) == np.sign(c) != 0
            tw = fin and np.sign(a) == np.sign(b) != 0
            if r["sign_agree_members_W2"] != tm or r["sign_agree_windows_merra2"] != tw or r["trend_reportable"] != (tm and tw):
                bad.append((a, b, c))
        ck("member_agreement truth table over 64 sign combinations (mismatches)", [], bad, not bad)
        ra = I.member_agreement({"merra2_W1": np.array([1, -1]), "merra2_W2": np.array([1, -1]), "era5_W2": np.array([1, 1])})
        ck("member_agreement arrays", [True, False], ra["trend_reportable"].tolist(), ra["trend_reportable"].tolist() == [True, False])


def test_h4b_counts():
    """H4b (spec 4.7, RQ4): annual counts of H above u_H(0.95) on TWL and TWLd per water year; hand case with explicit thresholds and
    runs clusters; default thresholds the empirical 0.95 quantile over the valid days (numpy linear), NaN a non-exceedance."""
    with Checks("h4b") as ck:
        cal, _, _, _ = make_calendar(2, 1981)
        rng = np.random.default_rng(35)
        x = rng.random(cal.nd) * 0.1
        x[[10, 11, 12, 20, 23, 200]] = 5.0
        x[[400, 404, 410]] = 5.0
        y = np.zeros(cal.nd)
        y[[5, 500, 501]] = 5.0
        cA, cB = I.h4b_counts(x, y, uH=(1.0, 1.0), cal=cal)
        ck("h4b exceedance days per water year (hand)", ([6, 3], [1, 2]), (cA.tolist(), cB.tolist()), cA.tolist() == [6, 3] and cB.tolist() == [1, 2])
        cA3, cB3 = I.h4b_counts(x, y, uH=(1.0, 1.0), cal=cal, r_runs=3)
        ck("h4b runs clusters r = 3 (a gap of 2 merges, a gap of 3 separates)", ([3, 3], [1, 1]), (cA3.tolist(), cB3.tolist()), cA3.tolist() == [3, 3] and cB3.tolist() == [1, 1])
        cA4, _ = I.h4b_counts(x, y, uH=(1.0, 1.0), cal=cal, r_runs=4)
        ck("h4b runs clusters r = 4 (400 and 404 merge)", [3, 2], cA4.tolist(), cA4.tolist() == [3, 2])
        cs, _ = I.h4b_counts(x, y, uH=1.0, cal=cal)
        ck("single threshold applies to both series", [6, 3], cs.tolist(), cs.tolist() == [6, 3])
        X = rng.normal(size=(cal.nd, 2))
        X[50:60, 0] = np.nan
        dA, dB = I.h4b_counts(X, X + 1.0, cal=cal)
        tA = np.array([np.nansum(X[cal.yi == yy, 0] > np.nanquantile(X[:, 0], 0.95)) for yy in range(2)])
        tB = np.array([np.nansum(X[cal.yi == yy, 1] + 1.0 > np.nanquantile(X[:, 1] + 1.0, 0.95)) for yy in range(2)])
        ck("default thresholds: 0.95 quantile over the valid days per series, NaN a non-exceedance", (tA.tolist(), tB.tolist()), (dA[:, 0].tolist(), dB[:, 1].tolist()),
           np.array_equal(dA[:, 0], tA) and np.array_equal(dB[:, 1], tB))
        n_above = 729 - int(math.floor(0.95 * 729))
        ck("default thresholds: n - 1 - floor(0.95 (n - 1)) = 37 of 730 distinct values above the linear 0.95 quantile", n_above, int(dA[:, 1].sum()),
           dA[:, 1].sum() == n_above == 37)
        ck("2-D output water years x mouths", (2, 2), dA.shape, dA.shape == (2, 2))


# ================================================================================================ RQ5 and lag physics
def test_cohen_kappa_hand_and_bootstrap():
    """H5a (RQ5): kappa on the confusion matrix ((20, 5), (3, 6)) = (26/34 - 674/1156) / (1 - 674/1156) = 0.4357; symmetry and identities;
    the bootstrap interval recomputes the classes per replicate (BH at 0.10 on the local p against the fixed observed null)."""
    with Checks("kappa") as ck:
        a = np.array([True] * 25 + [False] * 9)
        b = np.array([True] * 20 + [False] * 5 + [True] * 3 + [False] * 6)
        po, pe = 26 / 34, 674 / 1156
        truth = (po - pe) / (1 - pe)
        ck("kappa hand ((20, 5), (3, 6))", round(truth, 6), round(I.cohen_kappa(a, b), 6), abs(I.cohen_kappa(a, b) - truth) < 1e-12)
        ck("kappa symmetric", True, I.cohen_kappa(a, b) == I.cohen_kappa(b, a), I.cohen_kappa(a, b) == I.cohen_kappa(b, a))
        ck("kappa identical = 1", 1.0, I.cohen_kappa(a, a), I.cohen_kappa(a, a) == 1.0)
        ck("kappa of the complement is negative", True, I.cohen_kappa(a, ~a) < 0, I.cohen_kappa(a, ~a) < 0)
        k1 = I.cohen_kappa(np.ones(5, bool), np.ones(5, bool))
        k0 = I.cohen_kappa(np.zeros(0, bool), np.zeros(0, bool))
        ck("kappa both constant and equal = 1; empty = NaN", (1.0, True), (k1, bool(np.isnan(k0))), k1 == 1.0 and np.isnan(k0))
        rng = np.random.default_rng(36)
        m, B, R = 34, 99, 25
        null_a = rng.poisson(10, (B, m)).astype(np.float64)
        null_b = rng.poisson(12, (B, m)).astype(np.float64)
        Ta = rng.poisson(np.r_[np.full(15, 16.0), np.full(19, 10.0)], (R, m)).astype(np.float64)
        Tb = rng.poisson(np.r_[np.full(15, 19.0), np.full(19, 12.0)], (R, m)).astype(np.float64)
        r = I.cohen_kappa_bootstrap(Ta, Tb, null_a, null_b)
        kb = []
        for k in range(R):
            pa = np.array([(1 + (null_a[:, i] > Ta[k, i]).sum() + 0.5 * (null_a[:, i] == Ta[k, i]).sum()) / (B + 1) for i in range(m)])
            pb = np.array([(1 + (null_b[:, i] > Tb[k, i]).sum() + 0.5 * (null_b[:, i] == Tb[k, i]).sum()) / (B + 1) for i in range(m)])
            ca, cb = own_bh(pa, 0.10), own_bh(pb, 0.10)
            poo = (ca == cb).mean()
            pee = ca.mean() * cb.mean() + (1 - ca.mean()) * (1 - cb.mean())
            kb.append((poo - pee) / (1 - pee) if pee < 1 else (1.0 if poo == 1 else np.nan))
        kb = np.array(kb)
        ck("kappa bootstrap: classes recomputed per replicate against the fixed null (brute force)", True, nan_equal(kb, r["kappa_boot"], 1e-12),
           nan_equal(kb, r["kappa_boot"], 1e-12))
        fin = kb[np.isfinite(kb)]
        ck("kappa bootstrap: 90 % percentile interval", (round(float(np.percentile(fin, 5)), 9), round(float(np.percentile(fin, 95)), 9)),
           (round(r["lo"], 9), round(r["hi"], 9)), abs(r["lo"] - np.percentile(fin, 5)) < 1e-12 and abs(r["hi"] - np.percentile(fin, 95)) < 1e-12)


def test_did_flag_permutation_size_and_power():
    """H5b (RQ5): the flag coefficient of Delta ~ 1 + flag + DOR by least squares; strata = terciles of log upland area among the paired
    mouths; lower-tail and two-sided permutation p from coef_null; size at 0.05 under no flag effect with DOR correlated with the flag
    (DOR > 0 only at flagged mouths, 12 of 34 mouths; 300 worlds, B = 199) at most 0.05 + 3 SE for the default Freedman and Lane scheme
    (design test); power above 0.9 for a -0.4 flag effect (sd 0.1); the literal flag-permutation scheme size is logged."""
    with Checks("did") as ck:
        rng = np.random.default_rng(37)
        n, nf = 34, 12
        flag = np.r_[np.ones(nf), np.zeros(n - nf)]
        upland = np.exp(rng.uniform(math.log(500), math.log(60000), n))
        dor = np.where(flag > 0, rng.uniform(0.1, 0.8, n), 0.0)
        delta = 0.3 * dor + rng.normal(0, 0.1, n)
        r = I.did_flag_permutation(delta, flag, upland, dor, np.random.default_rng(1), B=199)
        coef = np.linalg.lstsq(np.stack([np.ones(n), flag, dor], axis=1), delta, rcond=None)[0][1]
        ck("did_coef equals the least-squares flag coefficient", round(coef, 10), round(r["did_coef"], 10), abs(r["did_coef"] - coef) < 1e-10)
        ck("n_flagged, n_unflagged, n_strata", (12, 22, 3), (r["n_flagged"], r["n_unflagged"], r["n_strata"]),
           r["n_flagged"] == 12 and r["n_unflagged"] == 22 and r["n_strata"] == 3)
        lu = np.log(upland)
        q = np.quantile(lu, [1 / 3, 2 / 3])
        strata = (lu > q[0]).astype(int) + (lu > q[1]).astype(int)
        ck("strata are terciles of log upland area", strata.tolist(), r["strata"].tolist(), np.array_equal(strata, r["strata"]))
        ck("delta means by flag", (round(float(delta[:nf].mean()), 12), round(float(delta[nf:].mean()), 12)),
           (round(r["delta_flagged_mean"], 12), round(r["delta_unflagged_mean"], 12)),
           abs(r["delta_flagged_mean"] - delta[:nf].mean()) < 1e-12 and abs(r["delta_unflagged_mean"] - delta[nf:].mean()) < 1e-12)
        p_low = (1 + (r["coef_null"] <= r["did_coef"]).sum()) / 200
        p_two = (1 + (np.abs(r["coef_null"]) >= abs(r["did_coef"])).sum()) / 200
        ck("did_p_perm is the lower-tail p; lower-tail and two-sided p from coef_null", (p_low, p_low, p_two),
           (r["did_p_perm"], r["did_p_perm_lower"], r["did_p_perm_two_sided"]),
           abs(r["did_p_perm"] - p_low) < 1e-12 and abs(r["did_p_perm_lower"] - p_low) < 1e-12 and abs(r["did_p_perm_two_sided"] - p_two) < 1e-12)
        worlds = 120 if FAST else 300
        rej_fl = rej_flag = 0
        for wl in range(worlds):
            up = np.exp(rng.uniform(math.log(500), math.log(60000), n))
            dr = np.where(flag > 0, rng.uniform(0.1, 0.8, n), 0.0)
            dl = 0.3 * dr + rng.normal(0, 0.1, n)
            rej_fl += I.did_flag_permutation(dl, flag, up, dr, np.random.default_rng(wl), B=199)["did_p_perm"] <= 0.05
            rej_flag += I.did_flag_permutation(dl, flag, up, dr, np.random.default_rng(wl), B=199, scheme="flag")["did_p_perm"] <= 0.05
        ck("size at 0.05 under no flag effect, DOR correlated with the flag, Freedman-Lane (%d worlds)" % worlds, "<= %.4f" % size_bound(worlds),
           round(rej_fl / worlds, 4), rej_fl / worlds <= size_bound(worlds))
        ck.info("literal flag-permutation scheme (scheme='flag') size under the same worlds: %.3f" % (rej_flag / worlds))
        det = 0
        for wl in range(60):
            up = np.exp(rng.uniform(math.log(500), math.log(60000), n))
            dr = np.where(flag > 0, rng.uniform(0.1, 0.8, n), 0.0)
            dl = -0.4 * flag + rng.normal(0, 0.1, n)
            det += I.did_flag_permutation(dl, flag, up, dr, np.random.default_rng(wl), B=199)["did_p_perm"] <= 0.05
        ck("power for a -0.4 flag effect (sd 0.1) above 0.9 (60 worlds)", "> 0.9", round(det / 60, 3), det / 60 > 0.9)
        rl = I.did_flag_permutation(delta, flag, upland, dor, np.random.default_rng(1), B=99, scheme="flag")
        ck("scheme='flag' available and recorded", "flag", rl["scheme"], rl["scheme"] == "flag")


def test_spearman_block_permutation():
    """Lag physics (spec 4.2): rho equals scipy spearmanr on the blocks; a strong correlation gives the smallest p; NaN blocks dropped;
    size under independence at most 0.05 + 3 SE."""
    with Checks("spearman") as ck:
        rng = np.random.default_rng(38)
        x = rng.normal(size=40)
        y = x + rng.normal(0, 0.3, 40)
        r = I.spearman_block_permutation(x, y, np.random.default_rng(1), B=999)
        rho = float(stats.spearmanr(x, y).statistic)
        ck("rho equals scipy spearmanr", round(rho, 12), round(r["rho"], 12), abs(r["rho"] - rho) < 1e-12)
        ck("strong correlation: p = 1/(B + 1)", 0.001, r["p_perm"], abs(r["p_perm"] - 0.001) < 1e-12)
        ck("n_blocks and B recorded", (40, 999), (r["n_blocks"], r["B"]), r["n_blocks"] == 40 and r["B"] == 999)
        xn = x.copy()
        xn[3] = np.nan
        nbk = I.spearman_block_permutation(xn, y, np.random.default_rng(1), B=9)["n_blocks"]
        ck("NaN block dropped", 39, nbk, nbk == 39)
        worlds = 150 if FAST else 400
        rej = sum(I.spearman_block_permutation(rng.normal(size=30), rng.normal(size=30), np.random.default_rng(wl), B=199)["p_perm"] <= 0.05
                  for wl in range(worlds))
        ck("size at 0.05 under independence (%d worlds)" % worlds, "<= %.4f" % size_bound(worlds), rej / worlds, rej / worlds <= size_bound(worlds))
        ck("fewer than 4 blocks: NaN", True, bool(np.isnan(I.spearman_block_permutation([1, 2, 3], [1, 2, 3], rng)["rho"])),
           np.isnan(I.spearman_block_permutation([1, 2, 3], [1, 2, 3], rng)["rho"]))


# ================================================================================================ validation helpers (5.2)
def test_haversine_and_episodes():
    """Spec 5.2: episodes by single linkage within +-2 d and 50 km (hand list [0, 0, 0, 1, 2, 3], chain linkage, both boundaries);
    haversine against an independent formula with the Earth diameter 12,742 km of scripts 67 and 68."""
    with Checks("episodes") as ck:
        def own_hav(lat1, lon1, lat2, lon2):
            p1, p2 = math.radians(lat1), math.radians(lat2)
            a = math.sin(math.radians(lat2 - lat1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(math.radians(lon2 - lon1) / 2) ** 2
            return 12742.0 * math.asin(math.sqrt(a))
        d = float(I.haversine_km(41.0082, 28.9784, 39.9334, 32.8597))
        t = own_hav(41.0082, 28.9784, 39.9334, 32.8597)
        ck("haversine Istanbul to Ankara (km)", round(t, 6), round(d, 6), abs(d - t) < 1e-9)
        ck("haversine one degree of latitude = 111.19 km", round(12742.0 / 2 * math.pi / 180, 6), round(float(I.haversine_km(0, 0, 1, 0)), 6),
           abs(I.haversine_km(0, 0, 1, 0) - 12742.0 / 2 * math.pi / 180) < 1e-9)
        ev = {"day": [0, 1, 3, 10, 10, 13], "lat": [41.0, 41.1, 41.2, 41.0, 38.0, 38.0], "lon": [29.0, 29.2, 29.4, 29.0, 27.0, 27.0]}
        ids = I.episodes(ev)
        ck("episodes hand list (chain linkage within 2 d and 50 km)", [0, 0, 0, 1, 2, 3], ids.tolist(), ids.tolist() == [0, 0, 0, 1, 2, 3])
        arr = np.array([[0, 41.0, 29.0], [1, 41.1, 29.2], [3, 41.2, 29.4], [10, 41.0, 29.0], [10, 38.0, 27.0], [13, 38.0, 27.0]])
        ck("episodes accepts an n x 3 array", [0, 0, 0, 1, 2, 3], I.episodes(arr).tolist(), I.episodes(arr).tolist() == [0, 0, 0, 1, 2, 3])
        near = {"day": [0, 2], "lat": [40.0, 40.44], "lon": [30.0, 30.0]}
        far = {"day": [0, 2], "lat": [40.0, 40.46], "lon": [30.0, 30.0]}
        ck("boundary: 48.9 km and 2 d merge; 51.1 km does not", ([0, 0], [0, 1]), (I.episodes(near).tolist(), I.episodes(far).tolist()),
           I.episodes(near).tolist() == [0, 0] and I.episodes(far).tolist() == [0, 1])
        d3 = {"day": [0, 3], "lat": [40.0, 40.0], "lon": [30.0, 30.0]}
        ck("boundary: 3 d apart does not merge", [0, 1], I.episodes(d3).tolist(), I.episodes(d3).tolist() == [0, 1])
        e4 = I.episodes({"day": [0, 10, 1, 20], "lat": [40, 40, 40, 40], "lon": [30, 30, 30, 30]}).tolist()
        ck("ids numbered in order of first appearance", [0, 1, 0, 2], e4, e4 == [0, 1, 0, 2])


def test_poisson_binomial_and_episode_p():
    """Spec 5.2 checks: the Poisson binomial pmf equals the enumeration of all outcomes, expectation = sum p; the episode-level Monte Carlo
    p against the exact binomial and Poisson binomial tails (Monte Carlo tolerance 0.04 at B = 1,999)."""
    with Checks("poisson_binomial") as ck:
        p = np.array([0.1, 0.5, 0.9, 0.3])
        exp_, pmf = I.poisson_binomial_expectation(p)
        truth = np.zeros(5)
        for outcome in itertools.product([0, 1], repeat=4):
            truth[sum(outcome)] += np.prod([p[i] if o else 1 - p[i] for i, o in enumerate(outcome)])
        ck("Poisson binomial pmf by enumeration", np.round(truth, 10).tolist(), np.round(pmf, 10).tolist(), np.allclose(pmf, truth, atol=1e-12))
        ck("expectation = sum p", 1.8, exp_, abs(exp_ - 1.8) < 1e-12)
        e2, pmf2 = I.poisson_binomial_expectation([0.2, np.nan, 0.4])
        ck("NaN probabilities dropped", (0.6, 3), (round(e2, 12), pmf2.size), abs(e2 - 0.6) < 1e-12 and pmf2.size == 3)
        pv = I.episode_permutation_p(np.r_[np.ones(20), np.zeros(10)], np.full(30, 0.1), np.random.default_rng(1), B=999)
        ck("20 of 30 hits at chance 0.1: p = 1/(B + 1)", 0.001, pv, abs(pv - 0.001) < 1e-12)
        pv3 = I.episode_permutation_p(np.r_[np.ones(3), np.zeros(27)], np.full(30, 0.1), np.random.default_rng(2), B=1999)
        t3 = float(stats.binom.sf(2, 30, 0.1))
        ck("3 of 30 hits at chance 0.1: p within 0.04 of the exact binomial tail", round(t3, 4), round(pv3, 4), abs(pv3 - t3) <= 0.04)
        chance = np.r_[np.full(15, 0.05), np.full(15, 0.2)]
        _, pmf6 = I.poisson_binomial_expectation(chance)
        pv6 = I.episode_permutation_p(np.r_[np.ones(6), np.zeros(24)], chance, np.random.default_rng(3), B=1999)
        ck("6 of 30 hits at mixed chance: p within 0.04 of the Poisson binomial tail", round(float(pmf6[6:].sum()), 4), round(pv6, 4),
           abs(pv6 - pmf6[6:].sum()) <= 0.04)


def test_hit_rule_and_chance_random_dates():
    """Spec 5.2: month-conditional percentiles of the +-1 d window maximum and the joint hit at p95 against an independent
    reimplementation on random days; chance from random dates in the same calendar month within +-2 years (with replacement) against the
    exact mean over the candidate days (3 Monte Carlo SD); the candidate set excludes other years; p = 0 gives 1; design test: under a
    uniform hit probability q = 0.3 per date (window 0, Q = H = indicator of a random day set) the chance equals q within binomial and
    Monte Carlo error."""
    with Checks("hit_chance") as ck:
        dates, year, month = calendar_year_arrays(2005, 2015)
        nd = dates.size
        rng = np.random.default_rng(39)
        Q = rng.random(nd)
        H = rng.random(nd)

        def own_hit(Qs, Hs, t, p=0.95, window=1):
            mo = month[t]
            outs = []
            for s in (Qs, Hs):
                pool = s[(month == mo) & np.isfinite(s)]
                seg = s[max(0, t - window):min(nd, t + window + 1)]
                seg = seg[np.isfinite(seg)]
                v = seg.max() if seg.size else np.nan
                pct = np.mean(pool <= v) if np.isfinite(v) else np.nan
                outs.append((pct, bool(np.isfinite(pct) and pct >= p)))
            return outs[0][0], outs[0][1], outs[1][0], outs[1][1], outs[0][1] and outs[1][1]

        mp = {"month": month}
        bad = 0
        for t in rng.integers(1, nd - 1, 200):
            r = I.hit_rule(Q, {"S": H}, int(t), mp)
            tq, hq, th, hh, jh = own_hit(Q, H, int(t))
            bad += int(abs(r["pct_Q"] - tq) > 1e-12 or r["hit_Q"] != hq or abs(r["pct_S"] - th) > 1e-12 or r["hit_S"] != hh or r["joint_hit_S"] != jh)
        ck("hit_rule equals the independent reimplementation on 200 random days (mismatches)", 0, bad, bad == 0)
        ck("hit_rule caches the month pools", True, "Q" in mp["pools"] and "S" in mp["pools"], "Q" in mp["pools"] and "S" in mp["pools"])
        t_max = int(np.flatnonzero(month == 7)[np.argmax(Q[month == 7])])
        rq = I.hit_rule(Q, H, t_max, {"month": month})
        ck("the month maximum of Q is a hit with percentile 1", (1.0, True), (rq["pct_Q"], rq["hit_Q"]), rq["pct_Q"] == 1.0 and rq["hit_Q"] is True)
        Qn = Q.copy()
        Qn[t_max - 1:t_max + 2] = np.nan
        rn = I.hit_rule(Qn, H, t_max, {"month": month})
        ck("all-NaN window: NaN percentile, no hit", (True, False), (bool(np.isnan(rn["pct_Q"])), rn["hit_Q"]), np.isnan(rn["pct_Q"]) and rn["hit_Q"] is False)
        t_ep = int(np.flatnonzero((year == 2010) & (month == 7))[10])
        cand = np.flatnonzero((month == 7) & (np.abs(year - 2010) <= 2))
        truth = float(np.mean([own_hit(Q, H, int(t))[4] for t in cand]))
        n = 4000
        got = I.chance_random_dates({"day": t_ep}, np.random.default_rng(4), n=n, Q=Q, H=H, month=month, year=year)
        sd = math.sqrt(max(truth * (1 - truth), 1e-4) / n)
        ck("chance = exact mean over the candidate days within 3 Monte Carlo SD", round(truth, 4), round(got, 4), abs(got - truth) <= 3 * sd + 1e-9, tol=round(3 * sd, 4))
        ck("candidate days: 5 Julys of 2008 to 2012 (155 days)", 155, int(cand.size), cand.size == 155)
        Q2, H2 = Q.copy(), H.copy()
        far = (month == 7) & (np.abs(year - 2010) > 2)
        Q2[far], H2[far] = 100.0, 100.0
        got2 = I.chance_random_dates({"day": t_ep, "Q": Q2, "H": H2, "month": month, "year": year}, np.random.default_rng(5), n=2000)
        ck("candidate set excludes other years (far Julys raised to a certain hit; the correct set gives 0)", 0.0, got2, got2 == 0.0)
        got0 = I.chance_random_dates({"day": t_ep}, np.random.default_rng(6), n=200, Q=Q, H=H, month=month, year=year, p=0.0)
        ck("p = 0: every date is a joint hit (chance 1)", 1.0, got0, got0 == 1.0)
        g1 = I.chance_random_dates({"day": t_ep, "Q": Q, "H": H, "month": month, "year": year, "window": 1, "p": 0.95, "years": 2}, np.random.default_rng(7), n=500)
        g2 = I.chance_random_dates({"day": t_ep}, np.random.default_rng(7), n=500, Q=Q, H=H, month=month, year=year)
        ck("context from the episode dict or from keyword arguments gives the same draw", g1, g2, g1 == g2)
        qh = 0.3
        D = (rng.random(nd) < qh).astype(np.float64)
        exact = float(D[cand].mean())
        gq = I.chance_random_dates({"day": t_ep}, np.random.default_rng(8), n=n, Q=D, H=D.copy(), month=month, year=year, window=0)
        sdq = math.sqrt(exact * (1 - exact) / n)
        ck("uniform hit probability 0.3: chance equals the candidate-day share within 3 Monte Carlo SD", round(exact, 4), round(gq, 4),
           abs(gq - exact) <= 3 * sdq, tol=round(3 * sdq, 4))
        sdb = math.sqrt(qh * (1 - qh) / cand.size) + sdq
        ck("uniform hit probability 0.3: chance equals q within binomial and Monte Carlo error (3 SD)", qh, round(gq, 4), abs(gq - qh) <= 3 * sdb, tol=round(3 * sdb, 4))


# ================================================================================================ event-chain design tests (p2lib.events.mouth_chain)
def chain_null(E, Q, H, cal, B, seed, kind):
    """B replicates of T = N_J(0.95) (events.mouth_chain, depth nj) under a null index applied to H: N1; N3_primary (the spec 4.3
    reading of every run, one shift per replicate, Calendar.n3_index per_year=False); N3_S42 (the sensitivity S42, one shift per water
    year, per_year=True); N3b (random_groups=True); or N3y (the tester's per-year shift reference: one s per water year from the 62
    allowed integers, shared by all mouths). v5: the N3 draws are named explicitly (v4 called the per-year draw 'N3')."""
    out = np.empty((B, Q.shape[1]))
    for b in range(B):
        r = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(b,)))
        if kind == "N1":
            idx = cal.n1_index(r)
        elif kind == "N3_primary":
            idx = cal.n3_index(r, per_year=False)[0]
        elif kind == "N3_S42":
            idx = cal.n3_index(r, per_year=True)[0]
        elif kind == "N3b":
            idx = cal.n3b_index(r, random_groups=True)
        elif kind == "N3y":
            s = r.choice(N3_SHIFTS_SPEC, cal.ny)
            idx = cal.start[cal.yi] + np.mod(cal.pos - s[cal.yi], cal.length[cal.yi])
        else:
            raise ValueError("unknown null kind %r (N1, N3_primary, N3_S42, N3b, N3y)" % (kind,))
        out[b] =np.asarray(E.mouth_chain(Q, np.ascontiguousarray(H[idx]), cal, None, "nj")["NJ"], np.float64)
    return out


def test_chain_n1_type_i_error_under_independence():
    """Design test (4.3, D16): Type I error of N1 under independence with seasonal cycles in both series (Q peaking a quarter year after H)
    and AR(1) persistence, 20 mouths x 43 water years, B = 199, T = N_J(0.95) from p2lib.events.mouth_chain (depth nj); 40 worlds by
    default, 200 with P2_FULL (the design size); repeated with a storm field shared by all mouths (co-exceedance correlation of the H p95
    indicators 0.69 +- 0.08, design: about 0.7). Truths: local p rejection share at 0.05 equal to the exact conditional mid-p size of the
    pooled ensembles (3 SE; world-clustered SE with the shared field) and within 0.05 +- 0.01 at the design size (+- 3 SE otherwise); KS
    uniformity at 0.01 with independent mouths; BH global rate at most max(0.12, 0.10 + 3 SE) (under a complete null the BH false decision
    rate equals the FDR, at most alpha_FDR = 0.10 under positive dependence; 3 SE = 0.064 at 200 worlds); count test and Walker rates
    in both the module and the spec or design forms at most 0.05 + 3 SE; mean E within 0.02 of 1."""
    with Checks("chain_n1") as ck:
        if FAST:
            ck("skipped (P2_FAST=1)", "skip", "skip", True)
            return
        E = events_module()
        if E is None:
            ck("skipped: events not importable", "skip", "skip", True)
            return
        W = 200 if FULL else 40
        m, B = 20, 199
        cal, _, _, _ = make_calendar(43, 1981)
        t0 = time.time()
        for shared, label in ((0.0, "independent mouths"), (0.96, "shared storm field")):
            rng = np.random.default_rng(40 if shared == 0 else 41)
            P, CS, dec, Ew, rho = [], [], [], [], None
            for wld in range(W):
                Q, H = seasonal_world(cal, m, rng, shared=shared)
                if wld == 0 and shared > 0:
                    Rm = np.corrcoef((H > np.quantile(H, 0.95, axis=0)).astype(np.float64), rowvar=False)
                    rho = float(Rm[np.triu_indices(m, 1)].mean())
                T = np.asarray(E.mouth_chain(Q, H, cal, None, "nj")["NJ"], np.float64)
                null = chain_null(E, Q, H, cal, B, (int(round(shared * 100)), wld, 1), "N1")
                ft = I.field_tests(T, null)
                P.append(ft["p_local"])
                CS.append((own_ensemble_p(np.vstack([T, null])) <= 0.05).mean(axis=0))
                dec.append([ft["bh_global"], ft["p_field_count"] <= 0.05, ft["p_field_count_ge"] <= 0.05, ft["p_walker_ensemble"] <= 0.05,
                            ft["p_walker_ensemble_le"] <= 0.05])
                Ew.append(I.excess_ratio(T, null))
            P, CS, dec, Ew = np.array(P), np.array(CS), np.array(dec, np.float64), np.array(Ew)
            rej_w, cond_w = (P <= 0.05).mean(axis=1), CS.mean(axis=1)
            share, cond = float(rej_w.mean()), float(cond_w.mean())
            if shared == 0:
                se = math.sqrt(cond * (1 - cond) / P.size)
                tol_d = 0.01 if FULL else max(0.01, 3 * math.sqrt(0.0475 / P.size))
            else:
                se = max(float(np.std(rej_w - cond_w, ddof=1)) / math.sqrt(W), math.sqrt(cond * (1 - cond) / P.size))
                tol_d = max(0.01, 3 * float(np.std(rej_w, ddof=1)) / math.sqrt(W))
            ck("%s: rejection share equals the exact conditional mid-p size (%d worlds x %d mouths)" % (label, W, m), round(cond, 4), round(share, 4),
               abs(share - cond) <= 3 * se, tol=round(3 * se, 4))
            ck("%s: rejection share within 0.05 +- %.3f" % (label, tol_d), 0.05, round(share, 4), abs(share - 0.05) <= tol_d)
            if shared == 0:
                ks = stats.kstest(P.ravel(), "uniform").pvalue
                ck("independent mouths: local p uniform (KS p > 0.01)", "> 0.01", round(float(ks), 4), ks > 0.01)
            else:
                ck("shared storm field: co-exceedance correlation of H p95 indicators", "0.69 +- 0.08", round(rho, 3), abs(rho - 0.69) <= 0.08)
            r = dec.mean(axis=0)
            bnd = size_bound(W)
            bh_bnd = max(0.12, 0.10 + 3 * math.sqrt(0.09 / W))
            ck("%s: BH global false decision rate" % label, "<= %.3f" % bh_bnd, round(r[0], 4), r[0] <= bh_bnd)
            ck("%s: count test p_field_count (module) size" % label, "<= %.4f" % bnd, round(r[1], 4), r[1] <= bnd)
            ck("%s: count test p_field_count_ge (spec) size" % label, "<= %.4f" % bnd, round(r[2], 4), r[2] <= bnd)
            ck("%s: Walker p_walker_ensemble (module) size" % label, "<= %.4f" % bnd, round(r[3], 4), r[3] <= bnd)
            ck("%s: Walker p_walker_ensemble_le (design) size" % label, "<= %.4f" % bnd, round(r[4], 4), r[4] <= bnd)
            ck("%s: mean E within 0.02 of 1" % label, "1 +- 0.02", round(float(Ew.mean()), 4), abs(Ew.mean() - 1) <= 0.02)
        ck.info("chain N1 sizes: %d worlds x 2 fields x %d mouths x 43 water years, B = %d: %.0f s" % (W, m, B, time.time() - t0))


def test_chain_n3_n3b_under_independence():
    """Design test (4.3): N3 and N3b under independence. World S: H without a seasonal cycle and Q seasonal, so the shifted or swapped H
    keeps its distribution and every null member has the expected joint count of the observed pairing; 20 mouths x 25 water years,
    B = 199, T = N_J(0.95); 24 worlds by default, 100 with P2_FULL. Truths in world S: mean E_storm (N3) within 0.02 of 1; the rejection
    share of the module's N3 (one shift per water year since the fix round) equal to that of the tester's independent per-year reference
    N3y on the same worlds (independent seeds) within 3 SE of the paired per-world difference; N3b (random_groups=True, the B-replicate
    variant) mean E within 0.04 of 1 and rejection share at most 0.05 + 3 SE. World P (both series seasonal and in phase, half as many
    worlds): mean E_storm above 1, because shifting in-phase cycles by 15 to 45 d lowers the expected seasonal co-occurrence of every
    null member (the design expectation 'N3 does not reject under a shared seasonal cycle only' holds only where the seasonal cycles are
    flat over 45 d); its rejection share is logged.
    v3 truth correction (fix round): v2 required the N3 size to be nominal (design test 2), which does not hold for the spec's N3
    definition. Under independence let X_y(s) be the joint count of water year y with H shifted by s. The observed count uses s = 0, the
    null members use s in S = {+-15, ..., +-45}, and 0 is not in S. With Xbar_y the mean of X_y over S, E[(X_y(0) - Xbar_y)^2] =
    Var X + Var Xbar - 2 Cov(X(0), Xbar), whereas the null members spread about their mean by Var X - Var Xbar. Persistence makes
    Cov(X(s), X(s')) decrease in |s - s'|; pairs inside S include |s - s'| < 15 (and s = s'), while s = 0 lies at least 15 d from every
    member, so Var Xbar > Cov(X(0), Xbar) and the observed count is more dispersed than the null by the factor
    1 + 2 [Var Xbar - Cov(X(0), Xbar)] / [Var X - Var Xbar] > 1 in every water year and hence in the sum over years: the rejection share
    exceeds alpha for any record length. The single shift of v1 adds a second excess (about 6 effective null values; size 0.0925 at the
    full size); the per-year draw removes that one (per-year reference 0.073 against the bound 0.0667 at 100 worlds in v2). The corrected
    check compares the module with the per-year reference and logs the size against the nominal level; the author confirms N3.
    v5 (14 September 2026, verification-fix round): the blocking-item round made the single shift (per_year=False) the primary N3 of
    spec 4.3 and the per-water-year draw the sensitivity S42, but this test still ran only the per-water-year draw. Both now run on the
    same worlds under explicit names: N3_primary (one shift per replicate; truths: mean E_storm within 0.02 of 1 in world S, above 1 in
    world P; its rejection share is logged against the recorded 0.0925 with its standard error, because it is not nominal by
    construction) and N3_S42 (the checks of v4, relabelled). The seeds of the v4 draws are unchanged (N3_S42 3, N3b 4, N3y 5; the primary
    takes 6)."""
    with Checks("chain_n3") as ck:
        if FAST:
            ck("skipped (P2_FAST=1)", "skip", "skip", True)
            return
        E = events_module()
        if E is None:
            ck("skipped: events not importable", "skip", "skip", True)
            return
        W = 100 if FULL else 24
        m, B = 20, 199
        cal, _, _, _ = make_calendar(25, 1981)
        t0 = time.time()
        rng = np.random.default_rng(42)
        kinds = ("N3_S42", "N3b", "N3y", "N3_primary")      # v5: the v4 order and seeds kept for the first three, the primary added
        out = {k: {"p": [], "E": []} for k in kinds}
        for wld in range(W):
            Q, H = seasonal_world(cal, m, rng, seasonal_h=False)
            T = np.asarray(E.mouth_chain(Q, H, cal, None, "nj")["NJ"], np.float64)
            for code, k in enumerate(kinds):
                null = chain_null(E, Q, H, cal, B, (42, wld, 3 + code), k)
                out[k]["p"].append(I.local_p(T, null))
                out[k]["E"].append(I.excess_ratio(T, null))
        res = {}
        for k in out:
            p = np.array(out[k]["p"])
            rej_w = (p <= 0.05).mean(axis=1)
            share = float(rej_w.mean())
            se = max(float(np.std(rej_w, ddof=1)) / math.sqrt(W), math.sqrt(0.0475 / p.size))
            res[k] = (share, 0.05 + 3 * se, float(np.mean(out[k]["E"])))
        rw = {k: (np.array(out[k]["p"]) <= 0.05).mean(axis=1) for k in ("N3_S42", "N3y")}
        dpair = rw["N3_S42"] - rw["N3y"]
        se_d = max(float(np.std(dpair, ddof=1)) / math.sqrt(W), math.sqrt(2 * 0.07 * 0.93 / (W * m)))
        ck("world S: primary N3 (spec 4.3, one shift per replicate, per_year=False) mean E_storm within 0.02 of 1 (unbiased null mean)",
           "1 +- 0.02", round(res["N3_primary"][2], 4), abs(res["N3_primary"][2] - 1) <= 0.02)
        rej_p = (np.array(out["N3_primary"]["p"]) <= 0.05).mean(axis=1)
        se_p = max(float(np.std(rej_p, ddof=1)) / math.sqrt(W), math.sqrt(0.0925 * 0.9075 / (W * m)))
        ck.info("world S: primary N3 (one shift per replicate) rejection share %.4f (SE %.4f, %d worlds x %d mouths) against the recorded "
                "size 0.0925 of this reading (difference %.4f, %.1f SE) and the nominal 0.05; not nominal by construction (derivation in "
                "the docstring)" % (res["N3_primary"][0], se_p, W, m, res["N3_primary"][0] - 0.0925,
                                    (res["N3_primary"][0] - 0.0925) / se_p if se_p > 0 else float("nan")))
        ck("world S: S42 N3 (one shift per water year, per_year=True) mean E_storm within 0.02 of 1 (unbiased null mean)", "1 +- 0.02",
           round(res["N3_S42"][2], 4), abs(res["N3_S42"][2] - 1) <= 0.02)
        ck("world S: S42 N3 (one shift per water year, the sensitivity draw) rejection share equals the per-year reference N3y on the "
           "same worlds (%d worlds x %d mouths)" % (W, m), round(res["N3y"][0], 4), round(res["N3_S42"][0], 4),
           abs(float(dpair.mean())) <= 3 * se_d, tol=round(3 * se_d, 4))
        ck.info("world S: S42 N3 (sensitivity draw) rejection share %.4f against the nominal 0.05 (0.05 + 3 SE = %.4f); not nominal by "
                "construction (derivation in the docstring)" % (res["N3_S42"][0], res["N3_S42"][1]))
        ck("world S: N3b (random groups) mean E within 0.04 of 1", "1 +- 0.04", round(res["N3b"][2], 4), abs(res["N3b"][2] - 1) <= 0.04)
        ck("world S: N3b rejection share at 0.05", "<= %.4f" % res["N3b"][1], round(res["N3b"][0], 4), res["N3b"][0] <= res["N3b"][1])
        ck.info("world S reference (not the module): N3 with one shift per water year: rejection share %.4f (bound %.4f), mean E %.4f"
                % res["N3y"])
        Wp = max(8, W // 2)
        rng = np.random.default_rng(43)
        pp, Ep, pp1, Ep1 = [], [], [], []
        for wld in range(Wp):
            Q, H = seasonal_world(cal, m, rng, phase_q=0.0)
            T = np.asarray(E.mouth_chain(Q, H, cal, None, "nj")["NJ"], np.float64)
            null = chain_null(E, Q, H, cal, B, (43, wld, 3), "N3_S42")
            pp.append(I.local_p(T, null))
            Ep.append(I.excess_ratio(T, null))
            null1 = chain_null(E, Q, H, cal, B, (43, wld, 6), "N3_primary")
            pp1.append(I.local_p(T, null1))
            Ep1.append(I.excess_ratio(T, null1))
        ck("world P (in-phase seasonal cycles): primary N3 (one shift per replicate) mean E_storm above 1 (%d worlds)" % Wp, "> 1",
           round(float(np.mean(Ep1)), 4), np.mean(Ep1) > 1)
        ck("world P (in-phase seasonal cycles): S42 N3 (one shift per water year) mean E_storm above 1 (%d worlds)" % Wp, "> 1",
           round(float(np.mean(Ep)), 4), np.mean(Ep) > 1)
        ck.info("world P: rejection share at 0.05, primary N3 %.4f, S42 N3 %.4f; chain N3 tests %.0f s"
                % (float((np.array(pp1) <= 0.05).mean()), float((np.array(pp) <= 0.05).mean()), time.time() - t0))


def test_chain_injected_dependence_recovery():
    """Design test: Q innovations linked to H innovations at lag +2 d through a Gumbel copula (tau 0.15 at eight of twelve mouths, 0 at
    four), 43 water years, 8 worlds (20 with P2_FULL), N1 at B = 199, T = N_J(0.95): N_J above the N1 mean and E > 1 at injected mouths in
    at least 95 % of mouth-worlds, BH significant at more than 80 % of injected mouths and at most 10 % of null mouths (plus 3 SE), l_c
    within 1 of 2 at at least 75 % of injected mouths."""
    with Checks("chain_recovery") as ck:
        if FAST:
            ck("skipped (P2_FAST=1)", "skip", "skip", True)
            return
        E = events_module()
        if E is None:
            ck("skipped: events not importable", "skip", "skip", True)
            return
        cal, _, _, _ = make_calendar(43, 1981)
        rng = np.random.default_rng(41)
        f = cal.didx / 366.0
        nm, n_inj, B = 12, 8, 199
        worlds = 20 if FULL else 8
        theta = 1.0 / (1.0 - 0.15)
        t0 = time.time()
        above = gt1 = bh_inj = bh_null = lc_ok = 0
        for wl in range(worlds):
            eH = np.empty((cal.nd, nm))
            eQ = np.empty((cal.nd, nm))
            for mm in range(nm):
                if mm < n_inj:
                    uv = gumbel_copula_sample(cal.nd, theta, rng)
                    eH[:, mm] = stats.norm.ppf(uv[:, 0])
                    eQ[:, mm] = np.r_[rng.normal(size=2), stats.norm.ppf(uv[:, 1])[:-2]]
                else:
                    eH[:, mm] = rng.normal(size=cal.nd)
                    eQ[:, mm] = rng.normal(size=cal.nd)
            H = np.cos(2 * np.pi * f)[:, None] + ar1(eH, 0.6)
            Q = np.exp(0.6 * np.cos(2 * np.pi * (f - 0.25))[:, None] + ar1(0.5 * eQ, 0.7))
            obs = E.mouth_chain(Q, H, cal, None, "full")
            T = np.array(obs["NJ"], np.float64)
            lc = np.array(obs["lc"], np.float64)
            null = chain_null(E, Q, H, cal, B, (41, wl, 1), "N1")
            ft = I.field_tests(T, null)
            Ex = I.excess_ratio(T, null)
            above += int((T[:n_inj] > null.mean(axis=0)[:n_inj]).sum())
            gt1 += int((Ex[:n_inj] > 1).sum())
            bh_inj += int(ft["bh_flag"][:n_inj].sum())
            bh_null += int(ft["bh_flag"][n_inj:].sum())
            lc_ok += int((np.abs(lc[:n_inj] - 2) <= 1).sum())
        n_ij, n_nl = worlds * n_inj, worlds * (nm - n_inj)
        ck("N_J above the N1 mean at injected mouths (share of %d)" % n_ij, ">= 0.95", round(above / n_ij, 3), above / n_ij >= 0.95)
        ck("E > 1 at injected mouths (share of %d)" % n_ij, ">= 0.95", round(gt1 / n_ij, 3), gt1 / n_ij >= 0.95)
        ck("BH significant at injected mouths (share of %d)" % n_ij, "> 0.80", round(bh_inj / n_ij, 3), bh_inj / n_ij > 0.80)
        bnull = 0.10 + 3 * math.sqrt(0.09 / n_nl)
        ck("BH significant at null mouths (share of %d)" % n_nl, "<= %.3f" % bnull, round(bh_null / n_nl, 3), bh_null / n_nl <= bnull)
        ck("l_c within 1 of the injected lag 2 at injected mouths (share of %d)" % n_ij, ">= 0.75", round(lc_ok / n_ij, 3), lc_ok / n_ij >= 0.75)
        ck.info("chain recovery: %d worlds x 12 mouths x 43 water years, B = 199: %.0f s" % (worlds, time.time() - t0))


# ================================================================================================ standalone runner (when pytest is absent)
if __name__ == "__main__":
    names = [k for k in list(globals()) if k.startswith("test_") and callable(globals()[k])]
    only = [a for a in sys.argv[1:] if a.startswith("test_")]
    if only:
        names = [k for k in names if k in only]
    failed = []
    t_all = time.time()
    for k in names:
        t0 = time.time()
        try:
            globals()[k]()
            _log("PASS %s (%.1f s)" % (k, time.time() - t0))
        except Exception as ex:  # noqa: BLE001
            failed.append(k)
            _log("FAIL %s (%.1f s): %s" % (k, time.time() - t0, repr(ex)[:3000]))
    _log("standalone run (mode %s): %d tests, %d failed %s (%.0f s)" % ("fast" if FAST else ("full" if FULL else "default"), len(names), len(failed),
                                                                        failed, time.time() - t_all))
    sys.exit(1 if failed else 0)
