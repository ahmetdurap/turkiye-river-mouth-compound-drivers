"""test_jrp.py  Independent tests of p2lib/jrp.py and p2lib/common_jrp.py (this study, compound flood drivers at the river mouths of
Türkiye).

Purpose
  The synthetic tests of the code design v1 for module jrp (review/p2_code_design_v1.md, section 6, synthetic tests 1 to 11) and the
  checks the tester judged necessary for the spec definitions the module implements (design_spec_paper2_2026-09-11_r6.md section 4.6,
  the model-based part of 4.7, the headline-river rule of 4.5 and 4.6, D12, D18, the K1 levers p3_qs_b199 and p3_tk_b199), plus
  contract checks against genuine objects of marginals_copulas.py (MarginalModel, PairFit, Selection). Every check compares against a
  KNOWN truth computed here independently of the module: closed-form copula, Kendall-function and GPD expressions written in this file,
  the bivariate normal CDF by Owen's T function, scipy's multivariate t CDF, Monte Carlo counts with stated tolerances, hand-worked
  tables, or simulated worlds with known parameters. The module's copula, GPD and sample-building code is never used as a truth; the
  chain functions (t_and_null, jrp_replicate) run on a toolkit written here, so what they test is the assembly, the levers, the seed
  paths and the bands of jrp.

Spec sections covered
  4.6: T_AND per sample and combined, T_OR, T_K, AEP and design life, T_AND,ind, T_AND,season, T_AND,null, A_null, A_season, A_ind,
  evaluation levels, isolines, extrapolation flag with the joint-support rule, empirical N_J rate, bootstrap bands on log T and log A;
  4.5 (copulas fitted where n >= 30; admissibility; structural range) as read by jrp; 4.7 model-based (nonstationary POT); 4.5 and 4.6
  headline rivers; D12 (86 and 52 years, three events, 90 % bands, B = 199 for the null median, 99 inner); D18 (harmonic combination,
  references); K1 levers (T_K and the (Q, S) pair in b < 199); design 2.5 seed paths; house rules (no U+2013 or U+2014, docstrings,
  nothing written under tables/).

Inputs
  None from disk (synthetic arrays only, because a test needs a known truth; D9 itself is met, p2_config.D9). The real series are
  never opened (wording of the records round, 14 September 2026; previous version in code/_prev).

Outputs
  Log logs/p2lib_tests_jrp.log (one line per check with its truth and result, through p2_config.logger). Nothing under tables/.

Usage
  cd <P2_ROOT>
  PYTHONPATH=<SCRATCH of p2_config>/pytest_site python -m pytest code/p2lib/tests/test_jrp.py -q -rA
  python code/p2lib/tests/test_jrp.py [--quick] [-k substring]        (standalone runner)
  P2_JRP_QUICK=1 (or --quick) reduces the Monte Carlo counts for a smoke run; the reported run uses the design counts (5,000 years,
  10^6 pairs, 200 worlds, 100 worlds x B = 199, 200 series, 199 null replicates).

Version history
  v1 (11 September 2026, 20:34) is kept unchanged as code/_prev/p2lib_tests_test_jrp_pre_testerfix_2026-09-11.py.
  v2 (this file): truth corrections of v1 (A_null from T_null_fixed compared with a floating-point tolerance instead of bit equality;
  the callable seed-path expectation now includes the (Q, S) pair of the mouth without TWLd; seasonal-world tolerances from the Monte
  Carlo standard error with a conditional truth), GPD margins in the Poisson world, and new checks: joint survival of the six families
  against own truths, K_C of five families against 10^6 simulated pairs, the assembly of every jrp_replicate cell against own formulas,
  spy toolkits for the t_and_null and jrp_replicate definitions, the inner-null seed path, split contract tests with genuine
  marginals_copulas objects, the provisional-default text of the nonstationary POT, and a tables/ snapshot.

Created 11 September 2026 (P2 code build, independent test of module jrp).
"""
import dataclasses
import math
import os
import sys
import time

import numpy as np
from scipy import integrate, optimize, special, stats

_CODE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402
import p2lib  # noqa: E402
from p2lib import jrp as J  # noqa: E402
from p2lib import common_jrp as cj  # noqa: E402  (containers of the toolkit contract: MarginalLite, PairFitLite, SampleSet, ...)

LOGFILE = C.LOGS + "/p2lib_tests_jrp.log"
_log = C.logger(LOGFILE)
QUICK = os.environ.get("P2_JRP_QUICK", "0") == "1" or "--quick" in sys.argv
SEED = 20260911
TABLES = getattr(C, "TABLES", os.path.join(os.path.dirname(_CODE), "tables"))


def _snapshot(folder):
    out = {}
    for root, _, files in os.walk(folder):
        for f in files:
            p = os.path.join(root, f)
            try:
                st = os.stat(p)
                out[os.path.relpath(p, folder)] = (st.st_size, st.st_mtime_ns)
            except OSError:
                pass
    return out


_TABLES_AT_IMPORT = _snapshot(TABLES)
_log("test_jrp v2 start: %s; numpy %s, scipy %s; mode %s" % (J.__version__, np.__version__, __import__("scipy").__version__,
                                                             "quick" if QUICK else "design counts"))


# ================================================================================================ reporting
def report(name, truth, result, ok, tol=None):
    """Log one check with its truth and result, then assert."""
    _log("%-62s truth=%s result=%s%s -> %s" % (name, truth, result, "" if tol is None else " tol=%s" % tol, "ok" if ok else "FAIL"))
    assert ok, "%s: truth %s, result %s" % (name, truth, result)


def soft(fails, name, truth, result, ok, tol=None):
    """Log one check with its truth and result without stopping the test; the test asserts on the collected failures at its end, so
    that every finding of a contract test reaches the log."""
    _log("%-62s truth=%s result=%s%s -> %s" % (name, truth, result, "" if tol is None else " tol=%s" % tol, "ok" if ok else "FAIL"))
    if not ok:
        fails.append(name)


def r4(x):
    try:
        return round(float(x), 4)
    except Exception:
        return x


def nan_equal(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all((a == b) | (np.isnan(a) & np.isnan(b))))


def rel_diff(a, b):
    """Relative difference of two periods or probabilities; 0 when both are the same infinity or both NaN."""
    a, b = float(a), float(b)
    if (np.isnan(a) and np.isnan(b)) or (np.isinf(a) and np.isinf(b) and a == b):
        return 0.0
    if not (np.isfinite(a) and np.isfinite(b)):
        return np.inf
    return abs(a - b) / max(abs(b), 1e-300)


def unit_exp_cdf(x):
    return 1.0 - np.exp(-np.asarray(x, float))


# ================================================================================================ truths written here (copulas, K_C, GPD)
def C_gumbel(u, v, th):
    return np.exp(-((-np.log(u)) ** th + (-np.log(v)) ** th) ** (1.0 / th))


def C_frank(u, v, th):
    return -np.log1p(np.expm1(-th * u) * np.expm1(-th * v) / np.expm1(-th)) / th


def C_clayton(u, v, th):
    return (u ** (-th) + v ** (-th) - 1.0) ** (-1.0 / th)


def C_sclayton(u, v, th):
    return u + v - 1.0 + C_clayton(1.0 - u, 1.0 - v, th)


def C_gauss_owen(u, v, r):
    """Bivariate normal CDF at (Phi^-1(u), Phi^-1(v)) by Owen's T function (Owen 1956): Phi2(h, k; r) = [Phi(h) + Phi(k)]/2
    - T(h, a_h) - T(k, a_k) - beta, a_h = (k - r h)/(h sqrt(1 - r^2)), a_k = (h - r k)/(k sqrt(1 - r^2)), beta = 0 when h k > 0 or
    (h k = 0 and h + k >= 0), else 1/2. Exact up to scipy's owens_t; independent of any quadrature."""
    h = special.ndtri(np.asarray(u, float))
    k = special.ndtri(np.asarray(v, float))
    s = math.sqrt(1.0 - r * r)
    with np.errstate(divide="ignore", invalid="ignore"):
        ah = (k - r * h) / (h * s)
        ak = (h - r * k) / (k * s)
    beta = np.where((h * k > 0) | ((h * k == 0) & (h + k >= 0)), 0.0, 0.5)
    return 0.5 * special.ndtr(h) + 0.5 * special.ndtr(k) - special.owens_t(h, ah) - special.owens_t(k, ak) - beta


def C_gauss_scipy(u, v, r):
    mvn = stats.multivariate_normal([0.0, 0.0], [[1.0, r], [r, 1.0]])
    return float(mvn.cdf(np.array([special.ndtri(u), special.ndtri(v)])))


def C_t_scipy(u, v, r, nu):
    mvt = stats.multivariate_t([0.0, 0.0], [[1.0, r], [r, 1.0]], df=nu)
    return float(mvt.cdf(np.array([special.stdtrit(nu, u), special.stdtrit(nu, v)]), random_state=12345, maxpts=400000))


def own_theta(th):
    if th is None:
        return []
    if isinstance(th, (tuple, list, np.ndarray)):
        return [float(x) for x in np.atleast_1d(th)]
    return [float(th)]


def own_C(fam, th, u, v):
    """Copula CDF of a family by the formulas of this file (student_t by scipy's multivariate t, point by point)."""
    t = own_theta(th)
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    if fam == "independence":
        return u * v
    if fam == "gumbel":
        return C_gumbel(u, v, t[0])
    if fam == "frank":
        return C_frank(u, v, t[0])
    if fam == "survival_clayton":
        return C_sclayton(u, v, t[0])
    if fam == "gaussian":
        return C_gauss_owen(u, v, t[0])
    if fam == "student_t":
        uu, vv = np.broadcast_arrays(np.atleast_1d(u), np.atleast_1d(v))
        out = np.array([C_t_scipy(a, b, t[0], t[1]) for a, b in zip(uu, vv)])
        return out if (np.ndim(u) or np.ndim(v)) else float(out[0])
    raise ValueError(fam)


def own_surv(fam, th, u, v):
    """P(U > u, V > v) = 1 - u - v + C(u, v)."""
    return 1.0 - np.asarray(u, float) - np.asarray(v, float) + own_C(fam, th, u, v)


def K_own(fam, th, t):
    """Kendall distribution function K_C(t) = t - phi(t)/phi'(t) of the Archimedean families written here (None otherwise):
    independence phi = -log t; Gumbel phi = (-log t)^theta; Frank phi = -log[(e^(-theta t) - 1)/(e^(-theta) - 1)]."""
    t = float(t)
    if t <= 0.0:
        return 0.0
    if t >= 1.0:
        return 1.0
    a = own_theta(th)
    if fam == "independence":
        return t - t * math.log(t)
    if fam == "gumbel":
        return t - t * math.log(t) / a[0]
    if fam == "frank":
        th0 = a[0]
        phi = -math.log(math.expm1(-th0 * t) / math.expm1(-th0))
        dphi = th0 * math.exp(-th0 * t) / math.expm1(-th0 * t)
        return t - phi / dphi
    return None


def sample_gumbel(n, th, rng):
    """Marshall and Olkin construction with a positive stable frailty (Chambers, Mallows and Stuck); th = 1 is independence."""
    if th <= 1.0:
        return rng.random((n, 2))
    al = 1.0 / th
    U = rng.uniform(0.0, np.pi, n)
    W = rng.exponential(1.0, n)
    S = (np.sin(al * U) / np.sin(U) ** (1.0 / al)) * (np.sin((1.0 - al) * U) / W) ** ((1.0 - al) / al)
    E = rng.exponential(1.0, (n, 2))
    return np.exp(-(E / S[:, None]) ** al)


def sample_gauss(n, r, rng):
    z = rng.standard_normal((n, 2))
    z[:, 1] = r * z[:, 0] + math.sqrt(1.0 - r * r) * z[:, 1]
    return special.ndtr(z)


def sample_t(n, r, nu, rng):
    z = rng.standard_normal((n, 2))
    z[:, 1] = r * z[:, 0] + math.sqrt(1.0 - r * r) * z[:, 1]
    g = rng.chisquare(nu, n) / nu
    return special.stdtr(nu, z / np.sqrt(g)[:, None])


def sample_frank(n, th, rng):
    """Conditional inverse of dC/du = w: v = -(1/theta) log[1 + w (e^(-theta) - 1)/(w + (1 - w) e^(-theta u))]."""
    u = rng.random(n)
    w = rng.random(n)
    v = -np.log1p(w * np.expm1(-th) / (w + (1.0 - w) * np.exp(-th * u))) / th
    return np.column_stack([u, v])


def sample_sclayton(n, th, rng):
    """Clayton by the conditional inverse v = [u^(-theta) (w^(-theta/(1 + theta)) - 1) + 1]^(-1/theta), then rotated (1 - U, 1 - V)."""
    u = rng.random(n)
    w = rng.random(n)
    v = (u ** (-th) * (w ** (-th / (1.0 + th)) - 1.0) + 1.0) ** (-1.0 / th)
    return np.column_stack([1.0 - u, 1.0 - v])


def tau_frank(th):
    d1 = integrate.quad(lambda s: s / math.expm1(s) if s > 1e-12 else 1.0, 0.0, th)[0] / th
    return 1.0 - 4.0 / th * (1.0 - d1)


def gpd_S(x, u, s, xi):
    """P(X > x | X > u) of the GPD; 1 at and below u; 0 beyond a bounded end point."""
    y = np.maximum(np.asarray(x, float) - u, 0.0) / s
    if abs(xi) < 1e-12:
        return np.exp(-y)
    z = 1.0 + xi * y
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(z > 0, np.power(np.maximum(z, 1e-300), -1.0 / xi), 0.0)


def gpd_excess_quantile(p, s, xi):
    p = np.asarray(p, float)
    if abs(xi) < 1e-12:
        return -s * np.log1p(-p)
    return s / xi * (np.power(1.0 - p, -xi) - 1.0)


def x_T(u, s, xi, lam, T):
    """Return level x_T = u + (s/xi)[(lam T)^xi - 1] of spec 4.4."""
    if abs(xi) < 1e-12:
        return u + s * math.log(lam * T)
    return u + s / xi * ((lam * T) ** xi - 1.0)


def gpd_fit(y):
    """Own GPD maximum likelihood in (log sigma, xi) by Nelder-Mead from the moment start."""
    y = np.asarray(y, float)
    n = y.size

    def nll(p):
        ls, xi = p
        s = math.exp(ls)
        z = 1.0 + xi * y / s
        if np.any(z <= 0) or xi < -0.95:
            return 1e10
        if abs(xi) < 1e-8:
            return n * ls + y.sum() / s
        return n * ls + (1.0 + 1.0 / xi) * np.log(z).sum()
    m, v = y.mean(), y.var()
    xi0 = float(np.clip(0.5 * (1.0 - m * m / max(v, 1e-12)), -0.4, 0.5))
    s0 = max(m * (1.0 - xi0), 1e-3)
    r = optimize.minimize(nll, [math.log(s0), xi0], method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=4000))
    return math.exp(r.x[0]), float(r.x[1])


# ================================================================================================ own calendar, series tools, toolkit
class MiniCal:
    """Synthetic water-year calendar of ny years of 365 days: yi, start, length, pos, month (twelve 30 or 31 day blocks from the
    start of the water year), n1_index (random derangement of the years, day of year kept) and boot_index (years with replacement)."""

    def __init__(self, ny):
        self.ny = int(ny)
        self.nd = self.ny * 365
        self.yi = np.repeat(np.arange(self.ny), 365)
        self.pos = np.tile(np.arange(365), self.ny)
        self.start = np.arange(self.ny) * 365
        self.length = np.full(self.ny, 365)
        self.month = (1 + (self.pos * 12) // 365).astype(np.int64)
        self.didx = self.pos

    def n1_index(self, rng):
        while True:
            perm = rng.permutation(self.ny)
            if not np.any(perm == np.arange(self.ny)):
                break
        return self.start[perm[self.yi]] + self.pos

    def boot_index(self, rng):
        ys = rng.integers(0, self.ny, self.ny)
        return np.concatenate([self.start[y] + np.arange(365) for y in ys]), ys


def runs_peaks(x, u, r):
    """Own runs declustering: exceedances x > u separated by fewer than r non-exceedance days share a cluster; peak = first day of the
    cluster maximum; NaN is a non-exceedance. Returns sorted peak indices."""
    x = np.asarray(x, float)
    ex = np.flatnonzero(np.isfinite(x) & (x > u))
    if ex.size == 0:
        return ex
    new = np.r_[True, (np.diff(ex) - 1) >= r]
    cid = np.cumsum(new) - 1
    peaks = []
    for c in range(cid[-1] + 1):
        mem = ex[cid == c]
        peaks.append(mem[int(np.argmax(x[mem]))])
    return np.array(peaks, np.int64)


def winmax(x, lo, hi):
    """out[t] = max of x over days t + lo to t + hi inside the record, NaN as -inf."""
    v = np.where(np.isfinite(x), x, -np.inf)
    n = v.size
    out = np.full(n, -np.inf)
    for k in range(lo, hi + 1):
        if k >= 0:
            out[: n - k] = np.maximum(out[: n - k], v[k:])
        else:
            out[-k:] = np.maximum(out[-k:], v[:n + k])
    return out


def one_to_one_pairs(H, Q, hp, qp, lo, hi):
    """One-to-one joint events (spec 4.1): H peaks in descending H, each takes the unused Q peak with lag in [lo, hi], ties to the
    smaller absolute lag then the larger Q. Returns (n, 2) of (H value, Q value), the SampleSet contract of common_jrp."""
    used = np.zeros(qp.size, bool)
    out = []
    for i in np.argsort(-H[hp], kind="stable"):
        t = hp[i]
        lag = qp - t
        cand = np.flatnonzero((lag >= lo) & (lag <= hi) & ~used)
        if cand.size:
            j = cand[np.lexsort((-Q[qp[cand]], np.abs(lag[cand])))[0]]
            used[j] = True
            out.append((H[t], Q[qp[j]]))
    return np.array(out) if out else np.zeros((0, 2))


def semi_cdf(values, u, s, xi, truncate=None):
    """Own semi-parametric marginal (spec 4.4): empirical below u, GPD above with the sample's exceedance share; truncated GPD from
    truncate when given."""
    v = np.sort(np.asarray(values, float))
    v = v[np.isfinite(v)]
    n = v.size
    if truncate is not None:
        St = max(float(gpd_S(truncate, u, s, xi)), 1e-300)

        def F(x):
            return np.clip(1.0 - gpd_S(x, u, s, xi) / St, 0.0, 1.0)
        return F
    zeta = float(np.mean(v > u))

    def F(x):
        x = np.asarray(x, float)
        return np.where(x <= u, np.searchsorted(v, x, side="right") / n, 1.0 - zeta * gpd_S(x, u, s, xi))
    return F


def ll_gumbel(th, u, v):
    x, y = -np.log(u), -np.log(v)
    S = x ** th + y ** th
    A = S ** (1.0 / th)
    return float(np.sum(-A + x + y + (th - 1.0) * (np.log(x) + np.log(y)) + (1.0 / th - 2.0) * np.log(S) + np.log(A + th - 1.0)))


def ll_frank(th, u, v):
    a = -np.expm1(-th)
    den = a - np.expm1(-th * u) * np.expm1(-th * v)
    return float(np.sum(math.log(th) + math.log(a) - th * (u + v) - 2.0 * np.log(den)))


def ll_gauss(r, u, v):
    x, y = special.ndtri(u), special.ndtri(v)
    return float(np.sum(-0.5 * math.log(1.0 - r * r) - (r * r * (x * x + y * y) - 2.0 * r * x * y) / (2.0 * (1.0 - r * r))))


def pseudo_obs(X, rng):
    n = X.shape[0]
    rng = rng if rng is not None else np.random.default_rng(0)
    out = np.empty(X.shape)
    for j in range(X.shape[1]):
        o = np.lexsort((rng.random(n), X[:, j]))
        rk = np.empty(n)
        rk[o] = np.arange(1, n + 1)
        out[:, j] = rk / (n + 1.0)
    return out


class Cfg:
    """Run configuration read by jrp (rp_pair, window, q_decluster, r_H) and by the toolkit of this file (p, uQ, uH, lag, force_family)."""

    def __init__(self, **kw):
        self.rp_pair = "Q_TWLd"
        self.window = "SYN"                 # not W1 or W2: jrp then takes the record length from the calendar
        self.q_decluster = "intervals"      # the tag jrp passes for Q; the toolkit uses it to tell Q from H
        self.r_H = 3
        self.p = 0.95
        self.uQ = None
        self.uH = None
        self.lag = (-3, 10)
        self.force_family = None
        self.__dict__.update(kw)


def make_toolkit(cfg):
    """A JRPToolkit written here: fixed thresholds (cfg.uQ, cfg.uH, else the p-quantile of all valid days), runs declustering for
    both variables, own GPD fit, own conditional samples with window maxima and one-to-one pairs, own pair fit (pseudo-observations,
    tau against the N1 null or the iid test, candidates by the admissibility rule, AIC over independence, Gumbel, Frank, Gaussian
    with the independence rule and the structural range, semi-parametric marginals truncated at the threshold for a conditioning
    variable). cfg.force_family fixes the family (coverage test with the true family)."""
    lo, hi = cfg.lag

    def thresholds(Q, H):
        uQ = float(np.nanquantile(Q, cfg.p)) if cfg.uQ is None else float(cfg.uQ)
        uH = float(np.nanquantile(H, cfg.p)) if cfg.uH is None else float(cfg.uH)
        return uQ, uH

    def marginal_model(x, cal, method, rng):
        x = np.asarray(x, float)
        is_H = (method == "runs")
        u = (cfg.uH if is_H else cfg.uQ)
        u = float(np.nanquantile(x, cfg.p)) if u is None else float(u)
        pk = runs_peaks(x, u, cfg.r_H)
        s, xi = gpd_fit(x[pk] - u)
        return cj.MarginalLite(u=u, sigma=s, xi=xi, lam=pk.size / cal.ny, p=cfg.p, n_exc=int(pk.size), method=method)

    def build_samples(Q, H, cal, cfg_, rng):
        Q = np.asarray(Q, float)
        H = np.asarray(H, float)
        uQ, uH = thresholds(Q, H)
        hp = runs_peaks(H, uH, cfg.r_H)
        qp = runs_peaks(Q, uQ, cfg.r_H)
        Qw = winmax(Q, lo, hi)
        Hw = winmax(H, -hi, -lo)
        SH = np.column_stack([Qw[hp], H[hp]])
        SQ = np.column_stack([Q[qp], Hw[qp]])
        pairs = one_to_one_pairs(H, Q, hp, qp, lo, hi)
        return cj.SampleSet(SH=SH, SQ=SQ, lam_SH=hp.size / cal.ny, lam_SQ=qp.size / cal.ny, Q_win=Qw, month=cal.month,
                            sh_months=cal.month[hp], sq_months=cal.month[qp], H_win=Hw, pairs=pairs, uQ=uQ, uH=uH)

    def fit_pair(sample, marginals, tau_null, cfg_, rng, alpha=0.05):
        X = np.asarray(sample, float)
        X = X[np.all(np.isfinite(X), axis=1)]
        U = pseudo_obs(X, rng)
        u, v = U[:, 0], U[:, 1]
        tau = float(stats.kendalltau(u, v).statistic)
        if tau_null is not None and np.size(tau_null) > 5:
            tn = np.asarray(tau_null, float)
            tn = tn[np.isfinite(tn)]
            p = (1.0 + np.sum(tn > tau) + 0.5 * np.sum(tn == tau)) / (tn.size + 1.0)
        else:
            p = stats.kendalltau(u, v).pvalue / 2.0 if tau > 0 else 1.0
        sig = bool(p <= alpha)
        cands = ["independence", "gumbel", "frank", "gaussian"] if sig else ["independence", "frank", "gaussian"]
        if cfg.force_family:
            cands = [cfg.force_family]
        aic, par = {}, {}
        for nm in cands:
            if nm == "independence":
                aic[nm], par[nm] = 0.0, np.nan
            elif nm == "gumbel":
                r = optimize.minimize_scalar(lambda t: -ll_gumbel(t, u, v), bounds=(1.0001, 30.0), method="bounded")
                aic[nm], par[nm] = 2.0 + 2.0 * r.fun, float(r.x)
            elif nm == "frank":
                r = optimize.minimize_scalar(lambda t: -ll_frank(t, u, v), bounds=(0.01, 50.0), method="bounded")
                aic[nm], par[nm] = 2.0 + 2.0 * r.fun, float(r.x)
            else:
                r = optimize.minimize_scalar(lambda t: -ll_gauss(t, u, v), bounds=(-0.99, 0.99), method="bounded")
                aic[nm], par[nm] = 2.0 + 2.0 * r.fun, float(r.x)
        best = min(aic, key=aic.get)
        if not sig and "independence" in aic and best != "independence" and aic["independence"] - aic[best] <= 2.0:
            best = "independence"
        alt = None
        if sig and not cfg.force_family:
            ti = [k for k in aic if k != "gumbel"]
            bi = min(ti, key=aic.get)
            if best == "gumbel" and abs(aic["gumbel"] - aic[bi]) <= 2.0:
                alt = bi
            elif best != "gumbel" and abs(aic["gumbel"] - aic[best]) <= 2.0:
                alt = "gumbel"
        mQ, mH = marginals["Q"], marginals["H"]
        FQ = semi_cdf(X[:, 0], mQ.u, mQ.sigma, mQ.xi, truncate=(mQ.u if np.all(X[:, 0] > mQ.u) else None))
        FH = semi_cdf(X[:, 1], mH.u, mH.sigma, mH.xi, truncate=(mH.u if np.all(X[:, 1] > mH.u) else None))
        return cj.PairFitLite(family=best, theta=par[best], lam=np.nan, F_Q=FQ, F_H=FH, values=X, U=U, n=int(X.shape[0]), tau=tau,
                              tau_p=float(p), admissible=sig, family_alt=alt, theta_alt=(np.nan if alt is None else par[alt]),
                              delta_aic=(np.nan if alt is None else abs(aic[alt] - aic[best])), gof_p=np.nan, aic=aic)

    return cj.JRPToolkit(marginal_model=marginal_model, build_samples=build_samples, fit_pair=fit_pair, description="test_jrp toolkit")


def ar1(e, phi):
    """Stationary AR(1) with unit variance driven by standard normal innovations e."""
    from scipy.signal import lfilter
    return lfilter([math.sqrt(1.0 - phi * phi)], [1.0, -phi], e)


def storm_world(rng, ny, tau, phi_h=0.5, phi_q=0.8):
    """Own daily generator: winter-peaked H and spring-peaked Q seasonal cycles, AR(1) persistence, log-normal bodies, innovations
    linked at lag 0 through a Gumbel copula with Kendall tau (tau = 0: independent). Returns (Q, H) over ny x 365 days."""
    nd = ny * 365
    doy = np.tile(np.arange(365), ny)
    UV = sample_gumbel(nd, 1.0 / (1.0 - tau), rng) if tau > 0 else rng.random((nd, 2))
    h = ar1(special.ndtri(UV[:, 1]), phi_h)
    q = ar1(special.ndtri(UV[:, 0]), phi_q)
    sH = 0.6 * np.cos(2.0 * np.pi * (doy - 100) / 365.0)
    sQ = 0.8 * np.cos(2.0 * np.pi * (doy - 200) / 365.0)
    H = 0.3 * np.exp(0.6 * h + sH) - 0.2
    Q = 50.0 * np.exp(0.9 * q + sQ)
    return Q, H


class EventWorld:
    """Poisson-GPD event world with a known copula: events at rate lam per year on days spaced at least 14 days apart (and away
    from the year edges, so that no window of one event reaches another after a water-year bootstrap); at an event (U, V) from a
    Gumbel copula, H = uH + GPD^-1(V), Q = uQ + GPD^-1((U - 1 + share)/share) when U >= 1 - share else an event body value in
    [uQ/2, uQ); all other days carry body values below uQ/2 and below uH, so that the window maxima at an event return the event's own
    values and S_H is exactly the event population. Truth: P(Q > q, H > h | event) = 1 - F_Q(q) - F_H(h) + C(F_Q(q), F_H(h)) with
    F_Q(q) = 1 - share + share (1 - S_Q(q)) for q >= uQ and F_H(h) = 1 - S_H(h); T_AND,SH = 1 / (lam P). The S_Q sample (Q peaks above
    uQ) is a truncation of the same population; its H values all lie above the marginal threshold, so the spec 4.4 rule (GPD above the
    marginal threshold) gives the unconditional H tail rather than the law of H given Q > uQ; the S_Q row is reported, not asserted."""

    def __init__(self, rng, ny=43, lam=6.0, theta=2.0, uQ=100.0, sQ=40.0, xQ=0.15, uH=0.6, sH=0.25, xH=0.05, share=0.3):
        self.__dict__.update(ny=ny, lam=lam, theta=theta, uQ=uQ, sQ=sQ, xQ=xQ, uH=uH, sH=sH, xH=xH, share=share)
        nd = ny * 365
        Q = rng.uniform(0.0, uQ * 0.499, nd)
        H = rng.uniform(-0.5, uH * 0.999, nd)
        days = []
        for y in range(ny):
            k = rng.poisson(lam)
            if k:
                d = np.sort(rng.choice(np.arange(338 - 13 * (k - 1)), k, replace=False)) + 13 * np.arange(k) + 14
                assert d.max() <= 351 and (k < 2 or np.all(np.diff(d) >= 14))
                days.extend((y * 365 + d).tolist())
        ev = np.array(days, np.int64)
        UV = sample_gumbel(ev.size, theta, rng)
        Uq, Vh = UV[:, 0], UV[:, 1]
        Qe = np.where(Uq < 1.0 - share, uQ * (0.5 + 0.5 * Uq / (1.0 - share)),
                      uQ + gpd_excess_quantile(np.clip((Uq - (1.0 - share)) / share, 0, 1 - 1e-12), sQ, xQ))
        He = uH + gpd_excess_quantile(Vh, sH, xH)
        Q[ev] = Qe
        H[ev] = He
        self.Q, self.H, self.events = Q, H, ev

    def p_and(self, q, h):
        assert q >= self.uQ and h >= self.uH
        FQ = 1.0 - self.share + self.share * (1.0 - float(gpd_S(q, self.uQ, self.sQ, self.xQ)))
        FH = 1.0 - float(gpd_S(h, self.uH, self.sH, self.xH))
        return 1.0 - FQ - FH + float(C_gumbel(FQ, FH, self.theta))

    def T_and(self, q, h):
        return 1.0 / (self.lam * self.p_and(q, h))


def _small_world(seed=SEED + 9, ny=12, m=3):
    """m mouths of ny years: mouth 0 with injected dependence (tau 0.25), the others independent; S = 0.8 H + noise; the last mouth
    has no TWLd (all NaN, the G1-3 rule) but a valid S."""
    rng = np.random.default_rng(seed)
    Qs, Hs, Ss = [], [], []
    for i in range(m):
        Q, H = storm_world(rng, ny, 0.25 if i == 0 else 0.0)
        Qs.append(Q)
        Hs.append(H)
        Ss.append(0.8 * H + 0.05 * rng.standard_normal(H.size))
    Q, H, S = np.column_stack(Qs), np.column_stack(Hs), np.column_stack(Ss)
    H[:, m - 1] = np.nan
    return Q, H, S, MiniCal(ny)


def own_refs(win, month, ev_months, x):
    """Own reference probabilities: P_all(win > x) over the finite days, P_mon per calendar month, w_m the share of the sample's
    events per month and P_season = sum_m w_m P_mon,m (spec 4.6, D18)."""
    win = np.asarray(win, float)
    month = np.asarray(month)
    ok = np.isfinite(win)
    P_all = float(np.mean(win[ok] > x))
    em = np.asarray(ev_months, np.int64)
    w = np.bincount(em, minlength=13)[1:13] / float(em.size)
    P_mon = np.array([np.mean(win[ok & (month == mm)] > x) if np.any(ok & (month == mm)) else np.nan for mm in range(1, 13)])
    use = w > 0
    return P_all, float(np.sum(w[use] * P_mon[use]))


def _T(lam, p):
    return np.inf if p <= 0 else 1.0 / (lam * p)


# ================================================================================================ 0. the truths of this file
def test_truth_guards():
    """Guards the truths: own log densities equal the numerical mixed derivative of the own CDFs; Owen's T Gaussian CDF equals scipy's
    multivariate normal and the closed form at the median; own samplers give the known Kendall tau; own K_C closed forms agree with
    the definition K(t) = P(C(U, V) <= t) by simulation (checked in test 4)."""
    rng = np.random.default_rng(SEED)
    grid = [(0.2, 0.7), (0.5, 0.5), (0.85, 0.3), (0.95, 0.9)]
    worst = 0.0
    for ll, Cf, th, e in ((ll_gumbel, lambda a, b: C_gumbel(a, b, 2.0), 2.0, 1e-4), (ll_frank, lambda a, b: C_frank(a, b, 5.0), 5.0, 1e-4),
                          (ll_gauss, lambda a, b: C_gauss_scipy(a, b, 0.5), 0.5, 2e-3)):
        for u, v in grid:
            num = (Cf(u + e, v + e) - Cf(u + e, v - e) - Cf(u - e, v + e) + Cf(u - e, v - e)) / (4 * e * e)
            dens = math.exp(ll(th, np.array([u]), np.array([v])))
            worst = max(worst, abs(num - dens) / dens)
    report("own densities vs mixed derivative of own CDFs (rel)", "< 5e-3", r4(worst), worst < 5e-3)
    pts = [(a, b) for a in (0.2, 0.45, 0.9) for b in (0.3, 0.6, 0.95)]
    dg = max(abs(float(C_gauss_owen(a, b, r)) - C_gauss_scipy(a, b, r)) for a, b in pts for r in (-0.4, 0.5, 0.9))
    report("Owen's T bivariate normal vs scipy multivariate_normal (27 points)", "< 2e-5", dg, dg < 2e-5)
    d0 = max(abs(float(C_gauss_owen(0.5 + 1e-15, 0.5 + 1e-15, r)) - (0.25 + math.asin(r) / (2 * math.pi))) for r in (-0.6, 0.3, 0.8))
    report("Owen's T at the median equals 1/4 + arcsin(r)/(2 pi)", "< 1e-12", d0, d0 < 1e-12)
    n = 200000
    taus = [(stats.kendalltau(*sample_gumbel(n, 2.0, rng).T).statistic, 0.5), (stats.kendalltau(*sample_gauss(n, 0.5, rng).T).statistic, 1 / 3),
            (stats.kendalltau(*sample_t(n, 0.5, 5.0, rng).T).statistic, 1 / 3), (stats.kendalltau(*sample_frank(n, 5.0, rng).T).statistic, tau_frank(5.0)),
            (stats.kendalltau(*sample_sclayton(n, 1.5, rng).T).statistic, 1.5 / 3.5)]
    worst = max(abs(a - b) for a, b in taus)
    report("own samplers: Kendall tau of Gumbel 2, Gaussian 0.5, t(0.5, 5), Frank 5, survival Clayton 1.5", [r4(b) for _, b in taus],
           [r4(a) for a, _ in taus], worst < 0.006, "0.006 (sd about 0.0015)")


# ================================================================================================ 1. analytical T_AND and T_OR
def test_analytical_t_and_t_or_gumbel():
    """Design test 1: Gumbel theta = 2, unit exponential margins, lam_s = 5, (u, v) = (0.9, 0.9)."""
    th, lam, u = 2.0, 5.0, 0.9
    q = h = -math.log(1.0 - u)
    Cuv = math.exp(-math.sqrt(2.0) * (-math.log(u)))
    T_and_truth = 1.0 / (lam * (1.0 - 1.8 + Cuv))
    T_or_truth = 1.0 / (lam * (1.0 - Cuv))
    vals = np.random.default_rng(1).exponential(1.0, (200, 2))
    fit = cj.PairFitLite(family="gumbel", theta=th, lam=lam, F_Q=unit_exp_cdf, F_H=unit_exp_cdf, values=vals, n=200)
    T_and = J.t_and(lam, J.joint_survival(fit, q, h))
    report("T_AND Gumbel 2 at (0.9, 0.9), lam 5", T_and_truth, T_and, abs(T_and - T_and_truth) < 1e-10, "1e-10")
    m = cj.MarginalLite(u=0.0, sigma=1.0, xi=0.0, lam=lam)
    T_H, T_Q = J.t_marginal(m, h), J.t_marginal(m, q)
    report("T_H = T_Q = 1/(lam (1 - u)) = 2", 2.0, (T_H, T_Q), abs(T_H - 2.0) < 1e-12 and abs(T_Q - 2.0) < 1e-12)
    T_or = J.t_or(T_H, T_Q, T_and)
    report("T_OR by inclusion-exclusion = 1/(lam (1 - C)) when both marginal rates equal lam", T_or_truth, T_or, abs(T_or - T_or_truth) < 1e-10, "1e-10")
    T_k = J.t_kendall(lam, fit, q, h)
    K = Cuv - Cuv * math.log(Cuv) / th
    report("T_K Gumbel closed form K = t - t log t / theta at t = C(u, v)", 1.0 / (lam * (1.0 - K)), T_k, abs(T_k - 1.0 / (lam * (1.0 - K))) < 1e-10, "1e-10")
    report("ordering T_OR <= T_K <= T_AND (AND region inside the Kendall super-critical region inside the OR region; the design line "
           "'T_K >= T_AND' is reversed)", True, (r4(T_or), r4(T_k), r4(T_and)), T_or <= T_k <= T_and)


# ================================================================================================ 2. inclusion-exclusion; Poisson-GPD world
def test_inclusion_exclusion_identity_random():
    """Design test 2a: 1/T_OR + 1/T_AND = 1/T_H + 1/T_Q for random marginals and copulas (a flagged case returns NaN)."""
    rng = np.random.default_rng(SEED + 2)
    worst, n_flag = 0.0, 0
    for k in range(50):
        fam = ["gumbel", "frank", "survival_clayton", "gaussian", "independence"][k % 5]
        th = {"gumbel": rng.uniform(1.1, 4), "frank": rng.uniform(0.5, 8), "survival_clayton": rng.uniform(0.3, 4),
              "gaussian": rng.uniform(-0.5, 0.9), "independence": np.nan}[fam]
        lamQ, lamH, lam_s = rng.uniform(1, 8), rng.uniform(1, 8), rng.uniform(1, 8)
        mQ = cj.MarginalLite(u=rng.uniform(1, 5), sigma=rng.uniform(0.5, 3), xi=rng.uniform(-0.3, 0.4), lam=lamQ)
        mH = cj.MarginalLite(u=rng.uniform(0, 1), sigma=rng.uniform(0.1, 0.5), xi=rng.uniform(-0.3, 0.4), lam=lamH)
        q, h = x_T(mQ.u, mQ.sigma, mQ.xi, lamQ, rng.uniform(1, 5)), x_T(mH.u, mH.sigma, mH.xi, lamH, rng.uniform(1, 5))
        FQ = lambda x, m=mQ: 1.0 - gpd_S(x, m.u, m.sigma, m.xi)  # noqa: E731
        FH = lambda x, m=mH: 1.0 - gpd_S(x, m.u, m.sigma, m.xi)  # noqa: E731
        fit = cj.PairFitLite(family=fam, theta=th, lam=lam_s, F_Q=FQ, F_H=FH, values=np.ones((10, 2)), n=10)
        T_and = J.t_and(lam_s, J.joint_survival(fit, q, h))
        T_H, T_Q = J.t_marginal(mH, h), J.t_marginal(mQ, q)
        T_or, flag = J.t_or(T_H, T_Q, T_and, return_flag=True)
        if flag:
            n_flag += 1
            assert np.isnan(T_or) and 1 / T_H + 1 / T_Q - 1 / T_and <= 0
            continue
        worst = max(worst, abs(1 / T_or + 1 / T_and - 1 / T_H - 1 / T_Q))
    report("inclusion-exclusion identity on 50 random cases (max abs)", "< 1e-12", worst, worst < 1e-12)
    _log("info: %d of 50 random cases returned the NaN flag (rate not positive)" % n_flag)


def test_poisson_gpd_world_rates():
    """Design test 2b: a Poisson-GPD event world (rate 5 per year, GPD margins with xi 0.15 and -0.1 above their thresholds, Gumbel 2
    copula) over 5,000 years; the empirical AND, OR, H and Q rates at (q_2, h_3) match 1/T_AND, 1/T_OR, 1/T_H = 1/3 and 1/T_Q = 1/2
    within 3.5 standard errors of a Poisson count."""
    rng = np.random.default_rng(SEED + 3)
    years, lam, th = 5000, 5.0, 2.0
    n = rng.poisson(lam * years)
    UV = sample_gumbel(n, th, rng)
    mQ = cj.MarginalLite(u=100.0, sigma=40.0, xi=0.15, lam=lam)
    mH = cj.MarginalLite(u=0.6, sigma=0.25, xi=-0.1, lam=lam)
    Qe = mQ.u + gpd_excess_quantile(UV[:, 0], mQ.sigma, mQ.xi)
    He = mH.u + gpd_excess_quantile(UV[:, 1], mH.sigma, mH.xi)
    q, h = x_T(mQ.u, mQ.sigma, mQ.xi, lam, 2.0), x_T(mH.u, mH.sigma, mH.xi, lam, 3.0)
    FQ = lambda x: 1.0 - gpd_S(x, mQ.u, mQ.sigma, mQ.xi)  # noqa: E731
    FH = lambda x: 1.0 - gpd_S(x, mH.u, mH.sigma, mH.xi)  # noqa: E731
    fit = cj.PairFitLite(family="gumbel", theta=th, lam=lam, F_Q=FQ, F_H=FH, values=np.column_stack([Qe, He]), n=n)
    T_and = J.t_and(lam, J.joint_survival(fit, q, h))
    T_H, T_Q = J.t_marginal(mH, h), J.t_marginal(mQ, q)
    report("GPD margins: T_H(h_3) = 3 and T_Q(q_2) = 2", (3.0, 2.0), (r4(T_H), r4(T_Q)), abs(T_H - 3) < 1e-10 and abs(T_Q - 2) < 1e-10)
    T_or = J.t_or(T_H, T_Q, T_and)
    cnt = {"AND": int(np.sum((Qe > q) & (He > h))), "OR": int(np.sum((Qe > q) | (He > h))), "H": int(np.sum(He > h)), "Q": int(np.sum(Qe > q))}
    for name, T in (("AND", T_and), ("OR", T_or), ("H", T_H), ("Q", T_Q)):
        emp, se = cnt[name] / years, math.sqrt(cnt[name]) / years
        report("Poisson-GPD world 5,000 years: %s rate empirical vs 1/T" % name, r4(1.0 / T), r4(emp), abs(emp - 1.0 / T) < 3.5 * se,
               "3.5 SE = %s" % r4(3.5 * se))


# ================================================================================================ 3. independence and seasonal references
def test_independence_reference_and_seasonal_world():
    """Design test 3: under the independence copula with P_all equal to the sample probability T_AND,ind = T_AND and A_ind = 1. In a
    seasonal-only world (Q_win exponential with a month-dependent scale, H events in winter-peaked months, event days drawn uniformly
    within their month, so the event is independent of Q_win given the month) the conditional expectation of A_season is exactly 1 and
    that of A_ind is P_season / P_all (own computation per world); checked over 200 worlds within 3.5 Monte Carlo standard errors; the
    reference probabilities of the module equal the own ones exactly."""
    lam = 5.0
    q, h = -math.log(0.1), -math.log(0.2)
    fit = cj.PairFitLite(family="independence", theta=np.nan, lam=lam, F_Q=unit_exp_cdf, F_H=unit_exp_cdf, values=np.ones((10, 2)), n=10)
    T_and = J.t_and(lam, J.joint_survival(fit, q, h))
    A = J.amplification(J.t_and_independent(lam, unit_exp_cdf, h, 1.0 - unit_exp_cdf(q)), T_and)
    report("independence copula: T_AND = T_AND,ind = 10 and A_ind = 1", (10.0, 1.0), (T_and, A), abs(T_and - 10) < 1e-12 and abs(A - 1) < 1e-12)
    rng = np.random.default_rng(SEED + 4)
    n_worlds = 200 if not QUICK else 60
    ny, lam_e, qp = 43, 12.0, 0.90
    cal = MiniCal(ny)
    mo = cal.month
    days_by_m = [np.flatnonzero(mo == mm) for mm in range(1, 13)]
    s_m = 1.0 + 0.8 * np.cos(2 * np.pi * (np.arange(1, 13) - 3) / 12.0)
    w_true = 1.0 + 0.9 * np.cos(2 * np.pi * (np.arange(1, 13) - 2) / 12.0)
    w_true = w_true / w_true.sum()
    As, Ai, Ai_cond, Ai_pop, dref = [], [], [], [], 0.0
    for w in range(n_worlds):
        Qw = rng.exponential(s_m[mo - 1])
        q = float(np.quantile(Qw, qp))
        n_ev = rng.poisson(lam_e * ny)
        ev_month = rng.choice(np.arange(1, 13), n_ev, p=w_true)
        ev_day = np.array([days_by_m[mm - 1][rng.integers(days_by_m[mm - 1].size)] for mm in ev_month])
        P_cond = float(np.mean(Qw[ev_day] > q))
        rp = J.reference_probabilities(Qw, mo, ev_month, q)
        P_all_own, P_season_own = own_refs(Qw, mo, ev_month, q)
        dref = max(dref, abs(rp["P_all"] - P_all_own), abs(rp["P_season"] - P_season_own))
        lam_s, FH_h = n_ev / ny, 0.7
        T_and = J.t_and(lam_s, (1.0 - FH_h) * P_cond)
        As.append(J.amplification(J.t_and_season(lam_s, FH_h, 0.0, rp["P_mon"], rp["w_m"]), T_and))
        Ai.append(J.amplification(J.t_and_independent(lam_s, FH_h, 0.0, rp["P_all"]), T_and))
        Ai_cond.append(P_season_own / P_all_own)
        P_m = np.exp(-q / s_m)
        Ai_pop.append(float(np.sum(w_true * P_m) / np.mean(P_m[mo - 1])))
    As, Ai, Ai_cond = np.array(As), np.array(Ai), np.array(Ai_cond)
    report("reference_probabilities P_all and P_season equal own values (max abs over worlds)", "< 1e-12", dref, dref < 1e-12)
    se = As.std(ddof=1) / math.sqrt(n_worlds)
    report("seasonal-only world: mean A_season over %d worlds" % n_worlds, "1 +- 3.5 SE (%s)" % r4(3.5 * se), r4(As.mean()), abs(As.mean() - 1.0) < 3.5 * se)
    d = Ai - Ai_cond
    se_d = d.std(ddof=1) / math.sqrt(n_worlds)
    report("seasonal-only world: mean (A_ind - P_season/P_all)", "0 +- 3.5 SE (%s)" % r4(3.5 * se_d), r4(d.mean()), abs(d.mean()) < 3.5 * se_d)
    share = float(np.mean(Ai > 1.0))
    lim = 0.97 if not QUICK else 0.93
    report("seasonal-only world: share of worlds with A_ind > 1 (normal approximation of the expected share about 1.00)", "> %s" % lim, r4(share), share > lim)
    _log("info: seasonal-only world: mean A_ind %.3f, mean conditional truth %.3f, population truth %.3f" % (Ai.mean(), Ai_cond.mean(), np.mean(Ai_pop)))


def surv_t_quad(u, v, r, nu):
    """P(U > u, V > v) under the t copula by adaptive quadrature (scipy quad, epsrel 1e-12) of the t density times the conditional t
    survival, integration variable in x-space from t^-1(u) to infinity; independent of the fixed-node rule of the module."""
    xu, yv = float(special.stdtrit(nu, u)), float(special.stdtrit(nu, v))
    c = math.gamma((nu + 1) / 2) / (math.sqrt(nu * math.pi) * math.gamma(nu / 2))

    def f(x):
        return c * (1 + x * x / nu) ** (-(nu + 1) / 2) * special.stdtr(nu + 1, -(yv - r * x) / math.sqrt((1 - r * r) * (nu + x * x) / (nu + 1)))
    return integrate.quad(f, xu, np.inf, epsabs=1e-15, epsrel=1e-12, limit=500)[0]


def test_joint_survival_six_families_independent_truth():
    """joint_survival(fit, q, h) = 1 - F_Q(q) - F_H(h) + C(F_Q(q), F_H(h)) (spec 4.6) for the six families of spec 4.5 at six level
    pairs through GPD marginals, against own closed forms (independence, Gumbel, survival Clayton, Frank; absolute 1e-12), Owen's T
    (Gaussian) and adaptive quadrature (Student t). The elliptical families use a deterministic fixed-node rule in the module (spec 4.5
    asks for deterministic integration instead of a Monte Carlo diagonal with a standard error near 2e-4); the tolerance is relative,
    1e-3 of the probability (the scratch check found errors of 1e-6 to 3e-4 relative, Owen's T equal to quad within 1e-16). t_kendall
    against the own closed-form K_C of the Archimedean families."""
    mQ = cj.MarginalLite(u=10.0, sigma=5.0, xi=0.1, lam=4.0)
    mH = cj.MarginalLite(u=0.5, sigma=0.2, xi=-0.1, lam=6.0)
    FQ = lambda x: 1.0 - gpd_S(x, mQ.u, mQ.sigma, mQ.xi)  # noqa: E731
    FH = lambda x: 1.0 - gpd_S(x, mH.u, mH.sigma, mH.xi)  # noqa: E731
    lv = [(x_T(10, 5, 0.1, 4, a), x_T(0.5, 0.2, -0.1, 6, b)) for a, b in ((1, 1), (2, 5), (10, 3), (0.5, 20), (10, 10), (50, 50))]
    cases = [("independence", np.nan), ("gumbel", 2.0), ("gumbel", 1.2), ("survival_clayton", 1.5), ("frank", 5.0), ("frank", -3.0),
             ("gaussian", 0.6), ("gaussian", -0.3), ("student_t", (0.5, 5.0)), ("student_t", (-0.2, 8.0))]
    worst = {"closed": 0.0, "gaussian": 0.0, "student_t": 0.0}
    worst_k = 0.0
    for fam, th in cases:
        fit = cj.PairFitLite(family=fam, theta=th, lam=5.0, F_Q=FQ, F_H=FH, values=np.ones((10, 2)), n=10)
        for q, h in lv:
            u, v = float(FQ(q)), float(FH(h))
            p_mod = J.joint_survival(fit, q, h)
            if fam == "student_t":
                worst[fam] = max(worst[fam], rel_diff(p_mod, surv_t_quad(u, v, th[0], th[1])))
            elif fam == "gaussian":
                worst[fam] = max(worst[fam], rel_diff(p_mod, max(float(own_surv(fam, th, u, v)), 0.0)))
            else:
                worst["closed"] = max(worst["closed"], abs(p_mod - max(float(own_surv(fam, th, u, v)), 0.0)))
            Ko = K_own(fam, th, float(own_C(fam, th, u, v))) if fam != "student_t" else None
            if Ko is not None:
                worst_k = max(worst_k, rel_diff(J.t_kendall(5.0, fit, q, h), _T(5.0, 1.0 - Ko)))
    report("joint_survival closed-form families vs own formulas (max abs)", "< 1e-12", worst["closed"], worst["closed"] < 1e-12)
    report("joint_survival Gaussian vs Owen's T (max rel)", "< 1e-3", worst["gaussian"], worst["gaussian"] < 1e-3)
    report("joint_survival Student t vs adaptive quadrature (max rel)", "< 1e-3", worst["student_t"], worst["student_t"] < 1e-3)
    report("t_kendall vs own K_C closed forms (independence, Gumbel, Frank; max rel)", "< 1e-9", worst_k, worst_k < 1e-9)


# ================================================================================================ 4. T_K and K_C
def test_kendall_function_against_simulation():
    """Design test 4: K_C(t) of the module against 10^6 simulated pairs at t = 0.2, 0.5, 0.8: Gaussian (C(U, V) by Owen's T) and
    Student t (C(U, V) by the module's t CDF, itself checked against scipy at 25 random points) within 3 standard errors (design);
    Gumbel, Frank and survival Clayton (own closed-form C) within 3.5 standard errors (added families, multiplicity); the closed forms
    equal the own K_C; ordering T_OR <= T_K <= T_AND at a common pair for positive dependence in five families."""
    rng = np.random.default_rng(SEED + 5)
    n = 1000000 if not QUICK else 200000
    ct = cj.get_copula("student_t")
    r, nu = 0.5, 5.0
    pts = rng.uniform(0.02, 0.98, (25, 2))
    dt = max(abs(ct.cdf((r, nu), a, b) - C_t_scipy(a, b, r, nu)) for a, b in pts)
    report("module t CDF vs scipy multivariate_t (max abs, 25 points; scipy QMC)", "< 5e-5", dt, dt < 5e-5)
    fams = [("gaussian", 0.5, lambda k: sample_gauss(k, 0.5, rng), lambda a, b: C_gauss_owen(a, b, 0.5), 3.0),
            ("student_t", (r, nu), lambda k: sample_t(k, r, nu, rng), lambda a, b: np.asarray(ct.cdf((r, nu), a, b)), 3.0),
            ("gumbel", 2.0, lambda k: sample_gumbel(k, 2.0, rng), lambda a, b: C_gumbel(a, b, 2.0), 3.5),
            ("frank", 5.0, lambda k: sample_frank(k, 5.0, rng), lambda a, b: C_frank(a, b, 5.0), 3.5),
            ("survival_clayton", 1.5, lambda k: sample_sclayton(k, 1.5, rng), lambda a, b: C_sclayton(a, b, 1.5), 3.5)]
    for name, th, sampler, Cfun, zmax in fams:
        UV = np.clip(sampler(n), 1e-15, 1 - 1e-15)
        Cs = np.empty(n)
        for a in range(0, n, 20000):
            Cs[a:a + 20000] = Cfun(UV[a:a + 20000, 0], UV[a:a + 20000, 1])
        cop = cj.get_copula(name)
        worst, worst_cf = 0.0, 0.0
        for t in (0.2, 0.5, 0.8):
            K_hat = float(np.mean(Cs <= t))
            K_mod = float(cop.kendall_K(th, t))
            worst = max(worst, abs(K_hat - K_mod) / math.sqrt(K_hat * (1 - K_hat) / n))
            Ko = K_own(name, th, t)
            if Ko is not None:
                worst_cf = max(worst_cf, abs(Ko - K_mod))
            fit = cj.PairFitLite(family=name, theta=th, lam=5.0, F_Q=unit_exp_cdf, F_H=unit_exp_cdf, values=np.ones((10, 2)), n=10)
            assert abs(J.t_kendall(5.0, fit, 0.0, 0.0, t=t) - 1.0 / (5.0 * (1.0 - K_mod))) < 1e-12
        report("K_C %s vs %d simulated pairs (max |diff|/SE at t = 0.2, 0.5, 0.8)" % (name, n), "< %s" % zmax, r4(worst), worst < zmax)
        if K_own(name, th, 0.5) is not None:
            report("K_C %s equals the own closed form t - phi/phi' (max abs)" % name, "< 1e-12", worst_cf, worst_cf < 1e-12)
    bad = []
    for fam, th in (("gumbel", 2.0), ("frank", 5.0), ("gaussian", 0.6), ("student_t", (0.6, 4.0)), ("survival_clayton", 1.5)):
        fit = cj.PairFitLite(family=fam, theta=th, lam=5.0, F_Q=unit_exp_cdf, F_H=unit_exp_cdf, values=np.ones((10, 2)), n=10)
        q, h = -math.log(0.1), -math.log(0.15)
        m = cj.MarginalLite(u=0.0, sigma=1.0, xi=0.0, lam=5.0)
        T_and = J.t_and(5.0, J.joint_survival(fit, q, h))
        T_or = J.t_or(J.t_marginal(m, h), J.t_marginal(m, q), T_and)
        T_k = J.t_kendall(5.0, fit, q, h)
        if not (T_or <= T_k + 1e-9 and T_k <= T_and + 1e-9):
            bad.append((fam, r4(T_or), r4(T_k), r4(T_and)))
    report("T_OR <= T_K <= T_AND at a common pair, 5 families", [], bad, not bad)


# ================================================================================================ 5, 6, 8. AEP, flag, combined period
def test_aep_and_design_life():
    """Design test 5: T = 1 gives AEP = 1 - exp(-1) and P_L30 = 1 - exp(-30); monotone in T; inf and non-positive handling."""
    report("AEP(1) = 1 - exp(-1)", 1 - math.exp(-1), J.aep(1.0), abs(J.aep(1.0) - (1 - math.exp(-1))) < 1e-15)
    report("P_L30(1) = 1 - exp(-30)", 1 - math.exp(-30), J.design_life_probability(1.0), abs(J.design_life_probability(1.0) - (1 - math.exp(-30))) < 1e-15)
    T = np.array([0.5, 1, 2, 5, 10, 50, 86, 1000.0])
    a, p = J.aep(T), J.design_life_probability(T, 30)
    report("AEP and P_L30 strictly decreasing in T", True, True, bool(np.all(np.diff(a) < 0) and np.all(np.diff(p) < 0)))
    report("design life L = 30 in tables, (10, 50) in meta", (30, (10, 50)), (J.DESIGN_LIFE_TABLE, J.DESIGN_LIFE_META),
           J.DESIGN_LIFE_TABLE == 30 and tuple(J.DESIGN_LIFE_META) == (10, 50))
    L10 = J.design_life_probability(7.0, 10)
    report("P_L(T = 7, L = 10) = 1 - exp(-10/7)", 1 - math.exp(-10 / 7), L10, abs(L10 - (1 - math.exp(-10 / 7))) < 1e-15)
    report("AEP(inf) = 0, AEP(0) = NaN", (0.0, "nan"), (J.aep(np.inf), J.aep(0.0)), J.aep(np.inf) == 0.0 and np.isnan(J.aep(0.0)))


def test_extrapolation_flag_boundaries():
    """Design test 6: T = 86.0 and 86.1 in W1, 52.0 and 52.1 in W2; n_and_events 2 and 3; NaN; inf; numeric record."""
    cases = [((86.0, "W1", 5), False), ((86.1, "W1", 5), True), ((52.0, "W2", 5), False), ((52.1, "W2", 5), True),
             ((10.0, "W1", 2), True), ((10.0, "W1", 3), False), ((np.nan, "W1", 9), True), ((40.0, 20, 4), False),
             ((40.1, 20, 4), True), ((np.inf, "W1", 9), True)]
    got = [bool(J.extrapolation_flag(*c)) for c, _ in cases]
    want = [w for _, w in cases]
    report("extrapolation flag at the boundaries (86, 52, 3 events, NaN, inf, numeric record)", want, got, got == want)
    report("RECORD_YEARS W1 43, W2 26 and MIN_AND_EVENTS 3", ({"W1": 43, "W2": 26}, 3), (J.RECORD_YEARS, J.MIN_AND_EVENTS),
           J.RECORD_YEARS == {"W1": 43, "W2": 26} and J.MIN_AND_EVENTS == 3)


def test_t_and_combined():
    """Design test 8: equals each input when equal, lies between them otherwise (harmonic mean of the periods); NaN and inf."""
    report("t_and_combined(3, 3) = 3", 3.0, J.t_and_combined(3.0, 3.0), J.t_and_combined(3.0, 3.0) == 3.0)
    v = J.t_and_combined(2.0, 8.0)
    report("t_and_combined(2, 8) = 2/(1/2 + 1/8) = 3.2", 3.2, v, abs(v - 3.2) < 1e-12 and 2.0 < v < 8.0)
    rng = np.random.default_rng(SEED + 8)
    ok = all(min(a, b) - 1e-12 <= J.t_and_combined(a, b) <= max(a, b) + 1e-12 for a, b in rng.uniform(0.1, 500, (200, 2)))
    report("t_and_combined between its inputs on 200 random pairs", True, ok, ok)
    report("t_and_combined(NaN, 4) is NaN; (inf, 4) = 8", ("nan", 8.0), (J.t_and_combined(np.nan, 4.0), J.t_and_combined(np.inf, 4.0)),
           np.isnan(J.t_and_combined(np.nan, 4.0)) and J.t_and_combined(np.inf, 4.0) == 8.0)


# ================================================================================================ 11. headline rivers
def test_headline_rivers_hand_table():
    """Design test 11: a hand-made table with one exclusion of each kind per sea returns the expected eight, largest area first."""
    rows = [
        dict(hyriv=101, sea="Black Sea", upland_km2=5000, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=35),
        dict(hyriv=102, sea="Black Sea", upland_km2=8000, admissible=True, extrapolation_flag=False, gof_flag=False, n_SH=50, n_SQ=31),
        dict(hyriv=103, sea="Black Sea", upland_km2=9000, admissible=1, extrapolation_flag=1, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=201, sea="Aegean", upland_km2=3000, admissible="True", extrapolation_flag="False", gof_flag="False", n_SH=30, n_SQ=30),
        dict(hyriv=202, sea="Aegean", upland_km2=4000, admissible=1, extrapolation_flag=0, gof_flag=1, n_SH=40, n_SQ=40),
        dict(hyriv=203, sea="Aegean", upland_km2=2500, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=204, sea="Aegean", upland_km2=7000, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=20, n_SQ=40),
        dict(hyriv=301, sea="Mediterranean", upland_km2=6000, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=302, sea="Mediterranean", upland_km2=6500, admissible=0, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=303, sea="Mediterranean", upland_km2=1000, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=30),
        dict(hyriv=304, sea="Mediterranean", upland_km2=9000, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40, set_a=0),
        dict(hyriv=401, sea="Marmara", upland_km2=1500, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=402, sea="Marmara", upland_km2=1200, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=403, sea="Marmara", upland_km2=np.nan, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=40),
        dict(hyriv=404, sea="Marmara", upland_km2=1100, admissible=1, extrapolation_flag=0, gof_flag=0, n_SH=40, n_SQ=29),
    ]
    want = [102, 101, 201, 203, 301, 303, 401, 402]
    got = J.headline_rivers(rows)
    report("headline_rivers on the hand-made table (list of dicts)", want, got, got == want)
    cols = {k: np.array([r.get(k, 1 if k == "set_a" else np.nan) for r in rows], dtype=object) for k in
            ("hyriv", "sea", "upland_km2", "admissible", "extrapolation_flag", "gof_flag", "n_SH", "n_SQ", "set_a")}
    got2 = J.headline_rivers(cols)
    report("headline_rivers on the same table as columns", want, got2, got2 == want)
    got1 = J.headline_rivers(rows, n_per_sea=1)
    report("headline_rivers n_per_sea = 1", [102, 201, 301, 401], got1, got1 == [102, 201, 301, 401])
    got3 = J.headline_rivers(rows, seas=("Black Sea", "Aegean", "Mediterranean"))
    report("headline_rivers without the Marmara gives six", want[:6], got3, got3 == want[:6])


# ================================================================================================ definitions of 4.6 by hand
def test_t_marginal_closed_form():
    """T_X(x) = 1 / [lam_X (1 - F_X(x))]: x_T returns T; below u gives 1/lam; beyond a bounded end point inf; lam <= 0 NaN."""
    m = cj.MarginalLite(u=1.0, sigma=2.0, xi=0.2, lam=4.0)
    x7 = x_T(1.0, 2.0, 0.2, 4.0, 7.0)
    report("t_marginal at x_7 returns 7", 7.0, J.t_marginal(m, x7), abs(J.t_marginal(m, x7) - 7.0) < 1e-10, "1e-10")
    truth = 1.0 / (4.0 * (1.0 + 0.2 * (3.3 - 1.0) / 2.0) ** (-1.0 / 0.2))
    report("t_marginal closed form at x = 3.3", truth, J.t_marginal(m, 3.3), abs(J.t_marginal(m, 3.3) - truth) < 1e-12)
    report("t_marginal at and below u = 1/lam", (0.25, 0.25), (J.t_marginal(m, 1.0), J.t_marginal(m, -5.0)),
           J.t_marginal(m, 1.0) == 0.25 and J.t_marginal(m, -5.0) == 0.25)
    mb = cj.MarginalLite(u=1.0, sigma=2.0, xi=-0.3, lam=4.0)
    report("t_marginal beyond the end point u + sigma/|xi| = inf", "inf", J.t_marginal(mb, 1.0 + 2.0 / 0.3 + 1e-6),
           np.isinf(J.t_marginal(mb, 1.0 + 2.0 / 0.3 + 1e-6)))
    report("t_marginal with lam = 0 is NaN", "nan", J.t_marginal(cj.MarginalLite(u=1.0, sigma=2.0, xi=0.2, lam=0.0), 2.0),
           np.isnan(J.t_marginal(cj.MarginalLite(u=1.0, sigma=2.0, xi=0.2, lam=0.0), 2.0)))

    class M:  # noqa: D401
        threshold, scale, shape, rate = 1.0, 2.0, 0.2, 4.0
    report("t_marginal reads threshold/scale/shape/rate aliases", 7.0, J.t_marginal(M(), x7), abs(J.t_marginal(M(), x7) - 7.0) < 1e-10)


def test_undefined_level_gives_undefined_period():
    """An undefined level (NaN, e.g. a u-level whose physical value could not be computed) has no return period: t_marginal and t_and
    return NaN, never inf (inf is the period of a level beyond a bounded tail and would be read as a finite-support result)."""
    m = cj.MarginalLite(u=1.0, sigma=2.0, xi=0.2, lam=4.0)
    m0 = cj.MarginalLite(u=1.0, sigma=2.0, xi=0.0, lam=4.0)
    fit = cj.PairFitLite(family="gumbel", theta=2.0, lam=5.0, F_Q=unit_exp_cdf, F_H=unit_exp_cdf, values=np.ones((10, 2)), n=10)
    got = (J.t_marginal(m, np.nan), J.t_marginal(m0, np.nan), J.t_and(5.0, J.joint_survival(fit, np.nan, 1.0)))
    report("t_marginal(xi 0.2, NaN), t_marginal(xi 0, NaN) and t_and at a NaN level are NaN", ("nan", "nan", "nan"), got, all(np.isnan(g) for g in got))


def test_t_or_flag_amplification_rate_semantics():
    """t_or NaN with the flag when the rate is not positive; amplification A = T_ref / T with the inf and NaN rules; t_and edge cases."""
    v, f = J.t_or(2.0, 2.0, 0.5, return_flag=True)
    report("t_or(2, 2, 0.5): rate 1/2 + 1/2 - 2 < 0 -> NaN, flag True", ("nan", True), (v, f), np.isnan(v) and f is True)
    report("t_or(2, 2, inf) = 1 (rate 0 for inf)", 1.0, J.t_or(2.0, 2.0, np.inf), J.t_or(2.0, 2.0, np.inf) == 1.0)
    report("t_or(2, 4, 8) = 1/(1/2 + 1/4 - 1/8) = 1.6 without the flag", 1.6, J.t_or(2.0, 4.0, 8.0), abs(J.t_or(2.0, 4.0, 8.0) - 1.6) < 1e-15)
    got = (J.amplification(4.0, 2.0), J.amplification(np.inf, 1.0), J.amplification(2.0, np.inf), J.amplification(np.nan, 1.0), J.amplification(2.0, 0.0))
    report("amplification(4, 2) = 2; (inf, 1) = inf; (2, inf) NaN; (NaN, 1) NaN; (2, 0) NaN", (2.0, "inf", "nan", "nan", "nan"), got,
           got[0] == 2.0 and np.isinf(got[1]) and np.isnan(got[2]) and np.isnan(got[3]) and np.isnan(got[4]))
    got = (J.t_and(5.0, 0.0), J.t_and(0.0, 0.1), J.t_and(5.0, 0.04))
    report("t_and(5, 0) = inf; t_and(0, 0.1) NaN; t_and(5, 0.04) = 5", ("inf", "nan", 5.0), got,
           np.isinf(got[0]) and np.isnan(got[1]) and abs(got[2] - 5.0) < 1e-12)


def test_reference_probabilities_by_hand():
    """P_all, P_mon, w_m and P_season on a hand example; t_and_season and t_and_independent from them; the NaN month rule."""
    Qw = np.array([1, 2, 3, 4, 5, 6, 7, 8, np.nan], float)
    mo = np.array([1, 1, 1, 1, 2, 2, 2, 2, 3])
    rp = J.reference_probabilities(Qw, mo, [1, 2, 2], 4.5)
    ok = (abs(rp["P_all"] - 0.5) < 1e-15 and rp["P_mon"][0] == 0.0 and rp["P_mon"][1] == 1.0 and np.isnan(rp["P_mon"][2])
          and abs(rp["w_m"][0] - 1 / 3) < 1e-15 and abs(rp["w_m"][1] - 2 / 3) < 1e-15 and abs(rp["P_season"] - 2 / 3) < 1e-15)
    report("reference_probabilities hand example (P_all 0.5, P_mon (0, 1, nan), w (1/3, 2/3), P_season 2/3)", True,
           (r4(rp["P_all"]), r4(rp["P_mon"][0]), r4(rp["P_mon"][1]), r4(rp["w_m"][0]), r4(rp["P_season"])), ok)
    Ts = J.t_and_season(3.0, 0.9, 0.0, rp["P_mon"], rp["w_m"])
    Ti = J.t_and_independent(3.0, 0.9, 0.0, rp["P_all"])
    report("t_and_season = 1/(3 x 0.1 x 2/3) = 5; t_and_independent = 1/(3 x 0.1 x 0.5)", (5.0, 20 / 3), (Ts, Ti),
           abs(Ts - 5.0) < 1e-12 and abs(Ti - 20 / 3) < 1e-12)
    Ts2 = J.t_and_season(3.0, lambda hh: 0.9, 0.0, rp["P_mon"], np.array([1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0]))
    report("t_and_season renormalises unnormalised weights and accepts a callable F_H", 5.0, Ts2, abs(Ts2 - 5.0) < 1e-12)
    Tn = J.t_and_season(3.0, 0.9, 0.0, rp["P_mon"], np.array([0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0.0]))
    report("t_and_season NaN when a weighted month has no valid days", "nan", Tn, np.isnan(Tn))


def test_jrp_bands_truth_nan_inf():
    """90 % percentile bands on the log scale (spec 4.6): numpy's linear percentile on finite replicates; NaN dropped and +inf kept by
    the sorted-position rule; n_valid; log_scale False; all-NaN cells; stack_replicates; the K1 depth flags."""
    rng = np.random.default_rng(SEED + 6)
    R = np.exp(rng.normal(1.0, 0.7, 50))
    b = J.jrp_bands(R)
    lo, hi, med = (math.exp(np.percentile(np.log(R), p)) for p in (5, 95, 50))
    ok = abs(b["lo"] - lo) < 1e-12 * lo and abs(b["hi"] - hi) < 1e-12 * hi and abs(b["median"] - med) < 1e-12 * med and b["n_valid"] == 50
    report("jrp_bands on 50 finite replicates equals numpy percentiles of log T", (r4(lo), r4(hi), r4(med), 50),
           (r4(b["lo"]), r4(b["hi"]), r4(b["median"]), int(b["n_valid"])), ok)
    b2 = J.jrp_bands(np.array([1, 2, 3, 4, np.nan, np.inf, np.inf, -1, 0.0]))
    ok2 = abs(b2["lo"] - 2 ** 0.25) < 1e-12 and np.isinf(b2["hi"]) and abs(b2["median"] - math.sqrt(12)) < 1e-12 and b2["n_valid"] == 6
    report("jrp_bands with NaN, inf, 0 and negative: lo 2^0.25, hi inf, median sqrt(12), n_valid 6",
           (r4(2 ** 0.25), "inf", r4(math.sqrt(12)), 6), (r4(b2["lo"]), b2["hi"], r4(b2["median"]), int(b2["n_valid"])), ok2)
    b3 = J.jrp_bands(np.array([-2, -1, 0, 1, 2.0]), log_scale=False)
    report("jrp_bands log_scale False on signed values (lo -1.8, hi 1.8, median 0)", (-1.8, 1.8, 0.0), (r4(b3["lo"]), r4(b3["hi"]), r4(b3["median"])),
           abs(b3["lo"] + 1.8) < 1e-12 and abs(b3["hi"] - 1.8) < 1e-12 and b3["median"] == 0.0)
    M = np.column_stack([R, np.full(50, np.nan)])
    b4 = J.jrp_bands(M)
    report("jrp_bands 2-D: column bands and an all-NaN column (NaN, n_valid 0)", (r4(lo), "nan", 0), (r4(b4["lo"][0]), b4["lo"][1], int(b4["n_valid"][1])),
           abs(b4["lo"][0] - lo) < 1e-12 * lo and np.isnan(b4["lo"][1]) and b4["n_valid"][1] == 0)
    b5 = J.jrp_bands(M.T, axis=1)
    report("jrp_bands axis argument", True, True, nan_equal(b5["lo"], b4["lo"]) and nan_equal(b5["hi"], b4["hi"]))
    report("jrp_bands default level 0.90 on the log scale (spec 4.6)", (0.9, True), (b["level"], b["log_scale"]), b["level"] == 0.9 and b["log_scale"] is True)
    reps = [{"T_AND": np.array([1.0, 2.0]), "x": 3}, {"T_AND": np.array([3.0, np.inf])}, {"x": 1}]
    S = J.stack_replicates(reps, keys=["T_AND"])["T_AND"]
    report("stack_replicates: NaN row where a replicate lacks the key", [[1, 2], [3, "inf"], ["nan", "nan"]], S.tolist(),
           nan_equal(S, np.array([[1, 2], [3, np.inf], [np.nan, np.nan]])))
    d = (J.depth_for(198), J.depth_for(199), J.depth_for(0, headline=np.array([True, False]), inner=True))
    ok = d[0]["tk"] and d[0]["qs"] and not d[1]["tk"] and not d[1]["qs"] and d[2]["inner"] and d[2]["headline"][0] and J.B_SECONDARY == 199
    report("depth_for levers: tk and qs True at b = 198, False at b = 199 (K1 p3_tk_b199, p3_qs_b199)", True, True, ok)


def test_and_event_count_and_rate():
    """Joint-support rule (spec 4.6): events with both peaks above (q, h) from (H value, Q value) rows or from day indices with the series."""
    pairs = np.array([[1.0, 10.0], [2.0, 5.0], [3.0, 20.0], [0.5, 30.0]])
    report("and_event_count values form: H > 0.9 and Q > 8 -> 2", 2, J.and_event_count(pairs, 8.0, 0.9), J.and_event_count(pairs, 8.0, 0.9) == 2)
    Q = np.array([0, 10, 5, 20, 30, 0.0])
    H = np.array([1, 0, 2, 3, 0.5, 0.0])
    idx = np.array([[0, 1], [2, 2], [3, 3], [4, 4]])
    report("and_event_count index form with the series -> 2", 2, J.and_event_count(idx, 8.0, 0.9, Q=Q, H=H), J.and_event_count(idx, 8.0, 0.9, Q=Q, H=H) == 2)
    got = (J.empirical_joint_rate(pairs, 8.0, 0.9, 43), J.empirical_joint_rate(pairs, 8.0, 0.9, 0), J.empirical_joint_rate(None, 8.0, 0.9, 43))
    report("empirical_joint_rate = 2 / 43 water years; NaN with n_wy 0; 0 for no pairs", (r4(2 / 43), "nan", 0.0), got,
           abs(got[0] - 2 / 43) < 1e-15 and np.isnan(got[1]) and got[2] == 0.0)


def _gpd_fit_objects(rng):
    """A Gumbel 2 pair fit with pure GPD marginals (u_Q 10, sigma 5, xi 0.1; u_H 0.5, sigma 0.2, xi -0.1) and a sample for the bracket."""
    mQ = cj.MarginalLite(u=10.0, sigma=5.0, xi=0.1, lam=4.0)
    mH = cj.MarginalLite(u=0.5, sigma=0.2, xi=-0.1, lam=6.0)
    FQ = lambda x: 1.0 - gpd_S(x, mQ.u, mQ.sigma, mQ.xi)  # noqa: E731
    FH = lambda x: 1.0 - gpd_S(x, mH.u, mH.sigma, mH.xi)  # noqa: E731
    UV = sample_gumbel(300, 2.0, rng)
    vals = np.column_stack([mQ.u + gpd_excess_quantile(UV[:, 0], mQ.sigma, mQ.xi), mH.u + gpd_excess_quantile(UV[:, 1], mH.sigma, mH.xi)])
    return mQ, mH, cj.PairFitLite(family="gumbel", theta=2.0, lam=5.0, F_Q=FQ, F_H=FH, values=vals, U=UV, n=300)


def test_isolines_definition():
    """Every isoline point satisfies lam_s P_s(u, v) = 1/T (own Gumbel survival), maps to (q, h) with F_Q(q) = u and F_H(h) = v, runs
    monotonically, and carries the extrapolation flag by the T rule (T above twice the record)."""
    mQ, mH, fit = _gpd_fit_objects(np.random.default_rng(SEED + 7))
    iso = J.isolines(fit, {"Q": mQ, "H": mH}, T_list=(10, 50), n=60, record_years=43)
    worst_p, worst_f, worst_end, mono = 0.0, 0.0, 0.0, True
    eps = 1.0 / (fit.n + 1.0)
    for T in (10.0, 50.0):
        d = iso[T]
        rel = np.abs(5.0 * (1.0 - d["u"] - d["v"] + C_gumbel(d["u"], d["v"], 2.0)) - 1.0 / T) * T
        interior = d["u"] > 2.0 * eps
        worst_p = max(worst_p, float(np.max(rel[interior])))
        worst_end = max(worst_end, float(np.max(rel[~interior])) if np.any(~interior) else 0.0)
        worst_f = max(worst_f, float(np.max(np.abs(1.0 - gpd_S(d["q"], mQ.u, mQ.sigma, mQ.xi) - d["u"]))),
                      float(np.max(np.abs(1.0 - gpd_S(d["h"], mH.u, mH.sigma, mH.xi) - d["v"]))))
        mono = mono and bool(np.all(np.diff(d["v"]) > 0) and np.all(np.diff(d["u"]) <= 1e-12))
    report("isolines: lam P(u, v) T = 1 along the curve (max rel, points with u above twice the floor)", "< 1e-9", worst_p, worst_p < 1e-9)
    _log("info: isolines: max rel deviation at the floor end of the curve %.2e (u bounded below by 1/(n + 1))" % worst_end)
    report("isolines: F_Q(q) = u and F_H(h) = v (max abs)", "< 1e-7", worst_f, worst_f < 1e-7)
    report("isolines: v increasing, u non-increasing along the curve", True, mono, mono)
    flags = (iso[10.0]["extrapolation"], iso[50.0]["extrapolation"], J.isolines(fit, None, T_list=(50,), n=5, record_years=20)[50.0]["extrapolation"],
             J.isolines(fit, None, T_list=(10,), n=5, record_years="W2")[10.0]["extrapolation"], J.isolines(fit, None, T_list=(10,), n=5)[10.0]["extrapolation"])
    report("isolines extrapolation: (10, rec 43) F, (50, rec 43) F, (50, rec 20) T, (10, W2) F, (10, no record) T", (False, False, True, False, True),
           flags, flags == (False, False, True, False, True))
    report("isolines illustration flag True and lam read from the fit (lam None)", True, iso[10.0]["illustration"], iso[10.0]["illustration"] is True)
    empty = J.isolines(fit, None, T_list=(0.1,), n=5, record_years=43, lam=5.0)[0.1]
    report("isolines below 1/lam_s: empty curve flagged", (0, True), (empty["u"].size, empty["extrapolation"]), empty["u"].size == 0 and empty["extrapolation"])


def test_evaluation_levels_and_marginal_levels():
    """The 1-year and 2-year pairs are the marginal event levels x_T (T_H(h_1) = 1, T_Q(q_2) = 2); 10-year and 50-year only when
    headline; the u-levels carry 1 - 2u + C(u, u), the empirical share and the physical levels through the sample marginals."""
    mQ, mH, fit = _gpd_fit_objects(np.random.default_rng(SEED + 8))
    ev = J.evaluation_levels({"Q": mQ, "H": mH}, {"S_H": fit, "S_Q": fit})
    q1, h1 = ev["pairs"]["1yr"]
    q2, h2 = ev["pairs"]["2yr"]
    ok = (abs(q1 - x_T(mQ.u, mQ.sigma, mQ.xi, mQ.lam, 1)) < 1e-12 and abs(h1 - x_T(mH.u, mH.sigma, mH.xi, mH.lam, 1)) < 1e-12
          and abs(q2 - x_T(mQ.u, mQ.sigma, mQ.xi, mQ.lam, 2)) < 1e-12 and abs(h2 - x_T(mH.u, mH.sigma, mH.xi, mH.lam, 2)) < 1e-12)
    report("evaluation pairs equal the own x_T at T = 1 and 2", True, ok, ok)
    report("T_H(h_1yr) = 1 and T_Q(q_2yr) = 2 exactly", (1.0, 2.0), (J.t_marginal(mH, h1), J.t_marginal(mQ, q2)),
           abs(J.t_marginal(mH, h1) - 1.0) < 1e-10 and abs(J.t_marginal(mQ, q2) - 2.0) < 1e-10)
    full = J.marginal_levels(mQ, mH, headline=True)
    report("10yr and 50yr pairs only when headline", (False, True), ("10yr" in ev["pairs"], "10yr" in full),
           "10yr" not in ev["pairs"] and "50yr" not in ev["pairs"] and set(full) == {"1yr", "2yr", "10yr", "50yr"})
    report("headline 10yr level equals own x_10", x_T(mQ.u, mQ.sigma, mQ.xi, mQ.lam, 10), full["10yr"][0], abs(full["10yr"][0] - x_T(mQ.u, mQ.sigma, mQ.xi, mQ.lam, 10)) < 1e-12)
    worst = 0.0
    for lev, u in (("u095", 0.95), ("u098", 0.98)):
        d = ev["u_levels"][lev]["S_H"]
        q_u = mQ.u + gpd_excess_quantile(u, mQ.sigma, mQ.xi)
        h_u = mH.u + gpd_excess_quantile(u, mH.sigma, mH.xi)
        worst = max(worst, abs(d["p_fitted"] - (1.0 - 2 * u + float(C_gumbel(u, u, 2.0)))), abs(d["p_empirical"] - float(np.mean((fit.U[:, 0] > u) & (fit.U[:, 1] > u)))),
                    abs(d["t"] - C_gumbel(u, u, 2.0)), abs(d["q"] - q_u) / q_u, abs(d["h"] - h_u) / h_u)
    report("u-levels: p_fitted = 1 - 2u + C(u, u), empirical share, t = C(u, u), q_u and h_u by inversion (max abs or rel)", "< 1e-6", worst, worst < 1e-6)
    miss = J.evaluation_levels({"Q": mQ, "H": mH}, {"S_H": fit})["u_levels"]["u095"]["S_Q"]
    report("u-level of a missing sample is None", None, miss, miss is None)
    report("LEVELS order and codes", ("1yr", "2yr", "u095", "u098", "10yr", "50yr"), J.LEVELS, tuple(J.LEVELS) == ("1yr", "2yr", "u095", "u098", "10yr", "50yr")
           and J.LEVEL_U == {"u095": 0.95, "u098": 0.98} and J.LEVEL_T == {"1yr": 1.0, "2yr": 2.0, "10yr": 10.0, "50yr": 50.0})


# ================================================================================================ the replicate chain and T_AND,null
def test_jrp_replicate_structure_and_levers():
    """jrp_replicate on a small synthetic world: shapes; the mouth without TWLd dropped for the primary pair only (G1-3); the K1 levers
    (T_K and the (Q, S) pair only with depth b < 199, the primary pair unchanged by the lever); the headline gating of the 10-year and
    50-year levels; levels held fixed under levels_obs; apply_null_reference and the same A_null from T_null_fixed inside the replicate
    (floating-point tolerance); determinism; the documented seed path of a callable rng (CV sub 4 i for Q once per mouth, 4 i + 1 for
    H of the primary pair, 4 i + 3 for H of the (Q, S) pair, TIEBREAK 4 i + 2); the mouths argument."""
    Q, H, S, cal = _small_world()
    m = Q.shape[1]
    cfg = Cfg()
    tk = make_toolkit(cfg)
    sv = cj.SeriesView(Q=Q, H={"Q_TWLd": H, "Q_S": S}, cal=cal, month=cal.month)
    head = np.array([True, False, False])
    li = {lev: k for k, lev in enumerate(J.LEVELS)}
    out = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=tk, depth=J.depth_for(0, headline=head), keep_objects=True)
    nl = len(J.LEVELS)
    shapes_ok = all(out[k].shape == (m, 2, 3, nl) for k in J.STATS_LEVEL) and all(out[k].shape == (m, 2, 2) for k in J.STATS_SAMPLE) \
        and all(out[k].shape == (m, 2) for k in J.STATS_MARGINAL)
    report("jrp_replicate shapes (m, n_pairs, 3, 6), (m, n_pairs, 2), (m, n_pairs)", True, shapes_ok, shapes_ok)
    report("depth qs True: pairs (Q_TWLd, Q_S)", ["Q_TWLd", "Q_S"], out["pairs"], out["pairs"] == ["Q_TWLd", "Q_S"])
    ok_drop = (out["dropped"][2, 0] == 1.0 and np.all(np.isnan(out["T_AND"][2, 0])) and out["dropped"][0, 0] == 0.0
               and out["dropped"][2, 1] == 0.0 and np.isfinite(out["T_AND"][2, 1, 0, 0]))
    report("mouth with all-NaN TWLd dropped for the primary pair only; its (Q, S) pair still computed (G1-3)", True, ok_drop, ok_drop)
    T = out["T_AND"]
    ok_head = bool(np.isfinite(T[0, 0, :, li["10yr"]]).all() and np.isfinite(T[0, 0, :, li["50yr"]]).all()
                   and np.isnan(T[1, :, :, li["10yr"]]).all() and np.isnan(T[1, :, :, li["50yr"]]).all())
    report("10yr and 50yr rows finite only at the headline mouth (D18)", True, ok_head, ok_head)
    report("T_K finite with depth tk (1yr, both samples, both mouths)", True, bool(np.isfinite(out["T_K"][:2, 0, :2, li["1yr"]]).all()),
           bool(np.isfinite(out["T_K"][:2, 0, :2, li["1yr"]]).all()))
    report("A_null NaN without a null reference", True, bool(np.all(np.isnan(out["A_null"]))), bool(np.all(np.isnan(out["A_null"]))))
    ob2 = out["objects"][(0, "Q_S")]
    report("(Q, S) pair reuses the Q marginal of the mouth and has its own H marginal", True, True,
           ob2["mQ"] is out["objects"][(0, "Q_TWLd")]["mQ"] and ob2["mH"] is not out["objects"][(0, "Q_TWLd")]["mH"] and out["uQ"][0, 0] == out["uQ"][0, 1])
    out2 = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=tk, depth=J.depth_for(199, headline=head))
    report("depth b = 199: T_K all NaN and the (Q, S) pair absent", (True, ["Q_TWLd"]), (bool(np.all(np.isnan(out2["T_K"]))), out2["pairs"]),
           np.all(np.isnan(out2["T_K"])) and out2["pairs"] == ["Q_TWLd"] and out2["T_AND"].shape[1] == 1)
    same = nan_equal(out2["T_AND"][:, 0], out["T_AND"][:, 0]) and nan_equal(out2["T_OR"][:, 0], out["T_OR"][:, 0])
    report("primary pair identical between depth b = 0 and b = 199 runs (same draws; the lever removes columns only)", True, same, same)
    out3 = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=tk, depth=J.depth_for(0, headline=head))
    det = all(nan_equal(out3[k], out[k]) for k in J.STATS_LEVEL + J.STATS_SAMPLE + J.STATS_MARGINAL)
    report("rerun identity with the same Generator seed", True, det, det)
    mQ0 = out["objects"][(0, "Q_TWLd")]["mQ"]
    lv = {p: {lev: out["levels_qh"][p][lev] * 1.1 for lev in J.LEVEL_T} for p in ("Q_TWLd", "Q_S")}
    out4 = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=tk, levels_obs=lv, depth=J.depth_for(1, headline=head))
    ok4 = (abs(out4["q_level"][0, 0, 0, li["1yr"]] - lv["Q_TWLd"]["1yr"][0, 0]) < 1e-12 and abs(out4["h_level"][1, 0, 1, li["2yr"]] - lv["Q_TWLd"]["2yr"][1, 1]) < 1e-12
           and abs(out4["T_Q"][0, 0, 0, li["1yr"]] - J.t_marginal(mQ0, lv["Q_TWLd"]["1yr"][0, 0])) < 1e-9 and np.isfinite(out4["T_AND"][0, 0, 0, li["10yr"]]))
    report("levels_obs held fixed in a replicate (q_level, h_level, T_Q at the given pair; headline 10yr kept)", True, ok4, ok4)
    Tn = {"Q_TWLd": {lev: np.full((m, 3), 5.0) for lev in J.LEVELS}}
    J.apply_null_reference(out, Tn)
    fT = np.isfinite(T[:, 0])
    ok5 = np.allclose(out["A_null"][:, 0][fT], 5.0 / T[:, 0][fT], rtol=1e-14, atol=0) and np.all(out["T_AND_null"][:2, 0] == 5.0) and np.all(np.isnan(out["A_null"][:, 1]))
    report("apply_null_reference: T_AND_null filled, A_null = T_null / T_AND, second pair untouched", True, ok5, ok5)
    out5 = J.jrp_replicate(sv, cfg, None, Tn, np.random.default_rng(7), toolkit=tk, depth=J.depth_for(0, headline=head))
    a5, a0 = out5["A_null"][:, 0], out["A_null"][:, 0]
    f5 = np.isfinite(a0)
    rel5 = float(np.max(np.abs(a5[f5] - a0[f5]) / np.abs(a0[f5]))) if f5.any() else 0.0
    ok5b = bool(np.array_equal(np.isnan(a5), np.isnan(a0))) and rel5 < 1e-12
    report("T_null_fixed inside the replicate equals apply_null_reference (same NaN cells, max rel diff)", "< 1e-12", rel5, ok5b)
    calls = []

    def rng_cb(kind, sub):
        calls.append((kind, int(sub)))
        return np.random.default_rng([kind == "CV", int(sub)])
    J.jrp_replicate(sv, cfg, None, None, rng_cb, toolkit=tk, depth=J.depth_for(0))
    want = set()
    for pi, Hp in enumerate((H, S)):
        for i in range(m):
            if np.isfinite(Hp[:, i]).any():
                want |= {("CV", 4 * i), ("CV", 4 * i + 1 + (2 if pi else 0)), ("TIEBREAK", 4 * i + 2)}
    once = all(calls.count(("CV", 4 * i)) == 1 for i in range(m))
    report("callable rng: CV 4 i (Q, once per mouth), 4 i + 1 (H primary), 4 i + 3 (H of (Q, S)), TIEBREAK 4 i + 2", sorted(want), sorted(set(calls)),
           set(calls) == want and once)
    out6 = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=tk, depth=J.depth_for(0), mouths=np.array([False, True, False]))
    out7 = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=tk, depth=J.depth_for(0), mouths=[1])
    ok6 = np.all(np.isnan(out6["T_AND"][0])) and np.isfinite(out6["T_AND"][1, 0, 0, 0]) and nan_equal(out6["T_AND"], out7["T_AND"])
    report("mouths mask and index list restrict the computed rows identically", True, ok6, ok6)


def test_jrp_replicate_assembly_against_own_truths():
    """Every filled cell of an observed jrp_replicate result recomputed from the kept objects with own formulas (spec 4.6, D18): T_AND =
    1/[lam_s (1 - F_Q(q) - F_H(h) + C(F_Q(q), F_H(h)))] with own copula CDFs; T_H, T_Q by own GPD; T_OR by inclusion and exclusion;
    T_K with own closed-form K_C (independence, Gumbel, Frank); T_AND,ind and T_AND,season from own P_all, P_mon and month weights
    (S_H by the spec, S_Q mirrored as documented, combined row with the S_H references); A_season and A_ind; u-levels (1 - 2u + C(u, u)
    with F(q_u) = u); AEP and P_L30; the combined harmonic period; the joint-support count and the extrapolation flag. Four runs: the
    toolkit's own family selection and the family forced to Gumbel, Frank and Gaussian, so that parametric families enter every cell."""
    Q, H, S, cal = _small_world()
    sv = cj.SeriesView(Q=Q, H={"Q_TWLd": H, "Q_S": S}, cal=cal, month=cal.month)
    head = np.array([True, False, False])
    runs = []
    for force in (None, "gumbel", "frank", "gaussian"):
        cfg = Cfg(force_family=force)
        runs.append(J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(7), toolkit=make_toolkit(cfg), depth=J.depth_for(0, headline=head),
                                    keep_objects=True))
    li = {lev: k for k, lev in enumerate(J.LEVELS)}
    ny = cal.ny
    W = dict(T_AND=0.0, T_HQ=0.0, T_OR=0.0, T_K=0.0, refs=0.0, A=0.0, aep=0.0, comb=0.0)
    n_cells, bad_bracket, bad_flag, fams = 0, [], [], set()
    for out, (i, pair), ob in [(o, key, obj) for o in runs for key, obj in o["objects"].items()]:
        pi = out["pairs"].index(pair)
        smp, mQ, mH = ob["samples"], ob["mQ"], ob["mH"]
        lam = {"S_H": smp.lam_SH, "S_Q": smp.lam_SQ}
        for lev in J.LEVELS:
            k = li[lev]
            if lev in J.HEADLINE_ONLY and not head[i]:
                assert np.all(np.isnan(out["T_AND"][i, pi, :, k]))
                continue
            per = {}
            for j, s in enumerate(("S_H", "S_Q")):
                f = ob["fits"][s]
                if f is None:
                    continue
                fams.add(f.family)
                tol = 1e-3 if f.family in ("gaussian", "student_t") else 1e-9
                if lev in J.LEVEL_U:
                    u = J.LEVEL_U[lev]
                    q, h = out["q_level"][i, pi, j, k], out["h_level"][i, pi, j, k]
                    for F, x in ((f.F_Q, q), (f.F_H, h)):
                        dd = 1e-7 * max(1.0, abs(x))
                        if not (float(F(x - dd)) <= u + 1e-9 and float(F(x + dd)) >= u - 1e-9):
                            bad_bracket.append((i, pair, s, lev))
                    tc = float(own_C(f.family, f.theta, u, u))
                    p_own = max(1.0 - 2 * u + tc, 0.0)
                else:
                    q, h = out["levels_qh"][pair][lev][i]
                    uq, vh = float(f.F_Q(q)), float(f.F_H(h))
                    tc = float(own_C(f.family, f.theta, uq, vh))
                    p_own = max(1.0 - uq - vh + tc, 0.0)
                T_own = _T(lam[s], p_own)
                Tm = out["T_AND"][i, pi, j, k]
                W["T_AND"] = max(W["T_AND"], rel_diff(Tm, T_own) / (tol / 1e-9))
                TH, TQ = _T(mH.lam, float(gpd_S(h, mH.u, mH.sigma, mH.xi))), _T(mQ.lam, float(gpd_S(q, mQ.u, mQ.sigma, mQ.xi)))
                W["T_HQ"] = max(W["T_HQ"], rel_diff(out["T_H"][i, pi, j, k], TH), rel_diff(out["T_Q"][i, pi, j, k], TQ))
                r = 1 / TH + 1 / TQ - (0.0 if np.isinf(Tm) else 1 / Tm)
                W["T_OR"] = max(W["T_OR"], rel_diff(out["T_OR"][i, pi, j, k], 1 / r if r > 0 else np.nan))
                Ko = K_own(f.family, f.theta, tc)
                if Ko is not None:
                    W["T_K"] = max(W["T_K"], rel_diff(out["T_K"][i, pi, j, k], _T(lam[s], 1.0 - Ko)))
                if s == "S_H":
                    P_all, P_season = own_refs(smp.Q_win, smp.month, smp.sh_months, q)
                    Fc = min(max(float(f.F_H(h)), 0.0), 1.0)
                else:
                    P_all, P_season = own_refs(smp.H_win, smp.month, smp.sq_months, h)
                    Fc = min(max(float(f.F_Q(q)), 0.0), 1.0)
                Ti, Tse = _T(lam[s], (1.0 - Fc) * P_all), _T(lam[s], (1.0 - Fc) * P_season)
                W["refs"] = max(W["refs"], rel_diff(out["T_AND_ind"][i, pi, j, k], Ti), rel_diff(out["T_AND_season"][i, pi, j, k], Tse))
                if np.isfinite(Tm) and np.isfinite(Ti) and np.isfinite(Tse):
                    W["A"] = max(W["A"], rel_diff(out["A_ind"][i, pi, j, k], Ti / Tm), rel_diff(out["A_season"][i, pi, j, k], Tse / Tm))
                if np.isfinite(Tm):
                    W["aep"] = max(W["aep"], abs(out["AEP"][i, pi, j, k] + math.expm1(-1 / Tm)), abs(out["P_L30"][i, pi, j, k] + math.expm1(-30 / Tm)))
                nev = int(np.sum((smp.pairs[:, 0] > h) & (smp.pairs[:, 1] > q)))
                flag = (not np.isfinite(Tm)) or Tm > 2 * ny or nev < 3
                if out["n_and_events"][i, pi, j, k] != nev or bool(out["extrapolation_flag"][i, pi, j, k]) != flag:
                    bad_flag.append((i, pair, s, lev))
                per[s] = (Tm, nev, Ti, Tse)
                n_cells += 1
            if "S_H" in per and "S_Q" in per:
                ra = 0.0 if np.isinf(per["S_H"][0]) else 1 / per["S_H"][0]
                rb = 0.0 if np.isinf(per["S_Q"][0]) else 1 / per["S_Q"][0]
                Tc = out["T_AND"][i, pi, 2, k]
                W["comb"] = max(W["comb"], rel_diff(Tc, np.inf if ra + rb == 0 else 2.0 / (ra + rb)))
                nev_c = min(per["S_H"][1], per["S_Q"][1]) if lev in J.LEVEL_U else per["S_H"][1]
                flag_c = (not np.isfinite(Tc)) or Tc > 2 * ny or nev_c < 3
                if out["n_and_events"][i, pi, 2, k] != nev_c or bool(out["extrapolation_flag"][i, pi, 2, k]) != flag_c:
                    bad_flag.append((i, pair, "combined", lev))
                W["refs"] = max(W["refs"], rel_diff(out["T_AND_ind"][i, pi, 2, k], per["S_H"][2]))
    report("assembly: T_AND of %d cells vs own copula formulas (max rel; families %s)" % (n_cells, sorted(fams)), "< 1e-9 (elliptical families 1e-3)", W["T_AND"], W["T_AND"] < 1e-9)
    report("assembly: T_H and T_Q vs own GPD (max rel)", "< 1e-12", W["T_HQ"], W["T_HQ"] < 1e-12)
    report("assembly: T_OR by inclusion and exclusion (max rel)", "< 1e-8", W["T_OR"], W["T_OR"] < 1e-8)
    report("assembly: T_K vs own closed-form K_C (max rel)", "< 1e-8", W["T_K"], W["T_K"] < 1e-8)
    report("assembly: T_AND,ind and T_AND,season vs own P_all and month-matched P (S_H spec, S_Q mirrored, combined = S_H; max rel)", "< 1e-12", W["refs"], W["refs"] < 1e-12)
    report("assembly: A_ind and A_season ratios; AEP and P_L30 (max rel, max abs)", "< 1e-12", (W["A"], W["aep"]), W["A"] < 1e-12 and W["aep"] < 1e-12)
    report("assembly: combined row = harmonic mean of the S_H and S_Q periods (max rel)", "< 1e-12", W["comb"], W["comb"] < 1e-12)
    report("assembly: u-level physical levels satisfy F(q_u) = u in both sample marginals", [], bad_bracket, not bad_bracket)
    report("assembly: n_and_events from the one-to-one pairs and extrapolation flag (T > 2 x record or < 3 events) in every cell", [], bad_flag, not bad_flag)


def test_jrp_replicate_toolkit_calls_follow_spec():
    """Spy toolkit on jrp_replicate (spec 4.1, 4.5, 4.6): the Q marginal model is built once per mouth with the configured Q
    declustering (intervals) and the H marginal once per mouth and pair with runs declustering; fit_pair receives the sample built for
    that mouth and pair and the N1 tau-null row of that mouth and sample; a sample with n < 30 gets no copula (no fit_pair call, family
    code -1, T_AND NaN in its row and in the combined row) while the other sample keeps its periods."""
    Q, H, S, cal = _small_world()
    m = Q.shape[1]
    cfg = Cfg()
    base = make_toolkit(cfg)
    rng0 = np.random.default_rng(SEED + 23)
    tau_null = {p: {s: rng0.normal(0.0, 0.05, (m, 40)) for s in ("S_H", "S_Q")} for p in ("Q_TWLd", "Q_S")}
    Hp = {"Q_TWLd": H, "Q_S": S}
    rec = dict(mm=[], fit=[])
    small = 1

    def mm(x, cal_, method, rng_):
        mod = base.marginal_model(x, cal_, method, rng_)
        rec["mm"].append((np.array(x, copy=True), method, mod))
        return mod

    def build(Q_, H_, cal_, cfg_, rng_):
        smp = base.build_samples(Q_, H_, cal_, cfg_, rng_)
        if np.array_equal(Q_, Q[:, small]) and np.array_equal(H_, H[:, small], equal_nan=True):
            smp = dataclasses.replace(smp, SQ=smp.SQ[:20])
        return smp

    def fitp(sample, marg, tn, cfg_, rng_):
        rec["fit"].append((np.array(sample, copy=True), marg, None if tn is None else np.array(tn, copy=True)))
        return base.fit_pair(sample, marg, tn, cfg_, rng_)
    spy = cj.JRPToolkit(marginal_model=mm, build_samples=build, fit_pair=fitp)
    sv = cj.SeriesView(Q=Q, H=Hp, cal=cal, month=cal.month)
    out = J.jrp_replicate(sv, cfg, tau_null, None, np.random.default_rng(7), toolkit=spy, depth=J.depth_for(0))
    q_calls = [[k for k, (x, meth, _) in enumerate(rec["mm"]) if np.array_equal(x, Q[:, i])] for i in range(m)]
    ok_q = all(len(c) == 1 and rec["mm"][c[0]][1] == cfg.q_decluster for c in q_calls)
    report("Q marginal model once per mouth with the configured declustering (intervals)", [1] * m, [len(c) for c in q_calls], ok_q)
    h_ok = True
    for p in ("Q_TWLd", "Q_S"):
        for i in range(m):
            c = [k for k, (x, meth, _) in enumerate(rec["mm"]) if np.array_equal(x, Hp[p][:, i], equal_nan=True)]
            expect = 0 if not np.isfinite(Hp[p][:, i]).any() else 1
            h_ok = h_ok and len(c) == expect and all(rec["mm"][k][1] == "runs" for k in c)
    report("H marginal model once per computed mouth and pair with runs declustering, none for the mouth without TWLd", True, h_ok, h_ok)
    expected, matched = [], 0
    for p in ("Q_TWLd", "Q_S"):
        for i in range(m):
            if not np.isfinite(Hp[p][:, i]).any():
                continue
            own = build(Q[:, i], Hp[p][:, i], cal, cfg, None)
            for s, arr in (("S_H", own.SH), ("S_Q", own.SQ)):
                if arr.shape[0] >= J.MIN_SAMPLE:
                    expected.append((p, i, s, arr))
    for p, i, s, arr in expected:
        hits = [f for f in rec["fit"] if f[2] is not None and np.array_equal(f[2], tau_null[p][s][i]) and np.array_equal(f[0], arr)]
        matched += len(hits) == 1
    report("fit_pair called once per (mouth, pair, sample) with n >= 30, with its own sample and N1 tau-null row", (len(expected), len(expected)),
           (len(rec["fit"]), matched), len(rec["fit"]) == len(expected) and matched == len(expected))
    li1 = J.LEVELS.index("1yr")
    ok_small = (out["family"][small, 0, 1] == cj.FAMILY_CODE["none"] and out["n_sample"][small, 0, 1] == 20 and np.all(np.isnan(out["T_AND"][small, 0, 1]))
                and np.all(np.isnan(out["T_AND"][small, 0, 2])) and np.isfinite(out["T_AND"][small, 0, 0, li1]))
    report("S_Q with 20 events: no copula (family -1, n_sample 20), T_AND NaN in S_Q and combined rows, S_H row kept (spec 4.5)", True, ok_small, ok_small)


def test_t_and_null_follows_the_spec_definition():
    """Spy toolkit on t_and_null (spec 4.6): every replicate b rebuilds S_H and S_Q from the unchanged Q and H permuted by the N1
    derangement cal.n1_index(rng_path(b, 0)); the marginal models stay fixed (no marginal fit, the same objects reach fit_pair);
    admissibility is rerun against the N1 tau null of the sample (tau_null['S_H'] for S_H, ['S_Q'] for S_Q); T_AND of every replicate
    equals the own formula at the same (q, h) from the recorded fits; the medians are those of the valid replicates."""
    Q, H, S, cal = _small_world(ny=10, m=2)
    H[:, 1] = Q[::-1, 1] * 0.001                          # mouth 1 gets a valid H (the small world leaves its TWLd missing)
    cfg = Cfg()
    base = make_toolkit(cfg)
    sv = cj.SeriesView(Q=Q, H=H, cal=cal, month=cal.month)
    i = 1
    obs = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(3), toolkit=base, depth=J.depth_for(0), keep_objects=True, mouths=[i])
    ob = obs["objects"][(i, "Q_TWLd")]
    marg = {"Q": ob["mQ"], "H": ob["mH"]}
    q1, h1 = obs["levels_qh"]["Q_TWLd"]["1yr"][i]
    spec = {"1yr": (float(q1), float(h1)), "u095": ("u", 0.95)}
    rec = dict(build=[], fit=[], mm=0)

    def mm(*a):
        rec["mm"] += 1
        return base.marginal_model(*a)

    def build(Q_, H_, cal_, cfg_, rng_):
        smp = base.build_samples(Q_, H_, cal_, cfg_, rng_)
        rec["build"].append((np.array(Q_, copy=True), np.array(H_, copy=True), smp))
        return smp

    def fitp(sample, marginals, tn, cfg_, rng_):
        f = base.fit_pair(sample, marginals, tn, cfg_, rng_)
        rec["fit"].append((sample, marginals, tn, f))
        return f
    spy = cj.JRPToolkit(marginal_model=mm, build_samples=build, fit_pair=fitp)
    tn = {"S_H": np.linspace(-0.1, 0.1, 50), "S_Q": np.linspace(-0.05, 0.15, 50)}
    path = lambda b, sub: np.random.default_rng([SEED, 22, int(b), int(sub)])  # noqa: E731
    B = 12
    out, R = J.t_and_null(sv, cfg, marg, tn, path, B=B, levels=spec, toolkit=spy, mouth=i, return_replicates=True, quiet=True)
    ok_perm = len(rec["build"]) == B and all(np.array_equal(rec["build"][b][0], Q[:, i]) and np.array_equal(rec["build"][b][1], H[cal.n1_index(path(b, 0)), i])
                                             for b in range(B))
    report("t_and_null: Q unchanged, H permuted by cal.n1_index(rng_path(b, 0)) in each of B replicates", True, ok_perm, ok_perm)
    ok_fixed = rec["mm"] == 0 and all(f[1] is marg for f in rec["fit"])
    report("t_and_null: marginal models fixed (no marginal fit; the same objects passed to fit_pair)", True, ok_fixed, ok_fixed)
    ok_tn, fk = True, 0
    worst = {"closed": 0.0, "elliptical": 0.0, "combined": 0.0}
    fams = set()
    for b in range(B):
        smp = rec["build"][b][2]
        both = 0
        for j, (s, arr, lam) in enumerate((("S_H", smp.SH, smp.lam_SH), ("S_Q", smp.SQ, smp.lam_SQ))):
            if arr.shape[0] < J.MIN_SAMPLE:
                continue
            sample, _, tnr, f = rec["fit"][fk]
            fk += 1
            both += 1
            fams.add(f.family)
            ok_tn = ok_tn and sample is arr and tnr is tn[s]
            key = "elliptical" if f.family in ("gaussian", "student_t") else "closed"
            u, v = float(f.F_Q(q1)), float(f.F_H(h1))
            T1 = _T(lam, max(float(own_surv(f.family, f.theta, u, v)), 0.0))
            Tu = _T(lam, max(float(own_surv(f.family, f.theta, 0.95, 0.95)), 0.0))
            worst[key] = max(worst[key], rel_diff(R[b, 0, j], T1), rel_diff(R[b, 1, j], Tu))
        if both == 2:
            for li in range(2):
                ra = 0.0 if np.isinf(R[b, li, 0]) else 1.0 / R[b, li, 0]
                rb = 0.0 if np.isinf(R[b, li, 1]) else 1.0 / R[b, li, 1]
                worst["combined"] = max(worst["combined"], rel_diff(R[b, li, 2], np.inf if ra + rb == 0 else 2.0 / (ra + rb)))
    report("t_and_null: fit_pair gets its own sample and the N1 tau null of that sample", True, ok_tn and fk == len(rec["fit"]), ok_tn and fk == len(rec["fit"]))
    ok_w = worst["closed"] < 1e-9 and worst["elliptical"] < 1e-3 and worst["combined"] < 1e-12
    report("t_and_null: replicate T_AND at (q, h) and at u = 0.95 vs own formula (max rel: closed forms, elliptical, combined harmonic; families %s)"
           % sorted(fams), "< 1e-9, < 1e-3, < 1e-12", (worst["closed"], worst["elliptical"], worst["combined"]), ok_w)
    ok_med = True
    for li, lev in enumerate(spec):
        for j, s in enumerate(("S_H", "S_Q", "combined")):
            X = R[:, li, j]
            v = X[np.isfinite(X) | np.isposinf(X)]
            med = float(np.median(v)) if v.size else np.nan
            ok_med = ok_med and rel_diff(out[lev][s], med) < 1e-12 and out[lev]["n_valid"][j] == v.size
    report("t_and_null medians equal the median of the valid replicates; n_valid counts", True, ok_med, ok_med)


def test_t_and_null_determinism_and_seed_path():
    """t_and_null: identical output for the same rng path; the derangement draw is rng_path(b, 0) and the fit draw rng_path(b, 1 + mouth)
    for every b; a 1-D series view gives the 2-D result at mouth 0; B_TNULL 199 (D12) and MIN_SAMPLE 30 (4.5)."""
    Q, H, S, cal = _small_world(ny=10, m=2)
    cfg = Cfg()
    tk = make_toolkit(cfg)
    sv = cj.SeriesView(Q=Q, H=H, cal=cal, month=cal.month)
    obs = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(3), toolkit=tk, depth=J.depth_for(0), keep_objects=True, mouths=[0])
    lv = obs["levels_qh"]["Q_TWLd"]
    spec = {"1yr": tuple(lv["1yr"][0]), "2yr": tuple(lv["2yr"][0]), "u095": ("u", 0.95), "u098": ("u", 0.98)}
    marg = {"Q": obs["objects"][(0, "Q_TWLd")]["mQ"], "H": obs["objects"][(0, "Q_TWLd")]["mH"]}
    calls = []

    def path(b, sub):
        calls.append((int(b), int(sub)))
        return np.random.default_rng([SEED, 11, int(b), int(sub)])
    B = 25
    out, R = J.t_and_null(sv, cfg, marg, None, path, B=B, levels=spec, toolkit=tk, mouth=0, return_replicates=True, quiet=True)
    want = sorted([(b, 0) for b in range(B)] + [(b, 1) for b in range(B)])
    report("t_and_null seed path: rng_path(b, 0) derangement and rng_path(b, 1 + mouth) fits for every b", True, sorted(calls) == want, sorted(calls) == want)
    report("t_and_null replicate array shape (B, n_levels, 3)", (B, 4, 3), R.shape, R.shape == (B, 4, 3))
    out2 = J.t_and_null(sv, cfg, marg, None, path, B=B, levels=spec, toolkit=tk, mouth=0, quiet=True)
    same = all(rel_diff(out2[lev][s], out[lev][s]) == 0.0 for lev in spec for s in ("S_H", "S_Q", "combined"))
    report("t_and_null identical on rerun with the same rng path", True, same, same)
    out3 = J.t_and_null(cj.SeriesView(Q=Q[:, 0], H=H[:, 0], cal=cal, month=cal.month), cfg, marg, None, path, B=B, levels=spec, toolkit=tk, mouth=0, quiet=True)
    same3 = all(rel_diff(out3[lev][s], out[lev][s]) == 0.0 for lev in spec for s in ("S_H", "S_Q", "combined"))
    report("t_and_null on 1-D series equals the 2-D view at mouth 0", True, same3, same3)
    report("B_TNULL 199 (D12) and MIN_SAMPLE 30 (4.5)", (199, 30), (J.B_TNULL, J.MIN_SAMPLE), J.B_TNULL == 199 and J.MIN_SAMPLE == 30)


def test_inner_null_at_headline_mouth():
    """The inner N1 null of 99 (D12) runs only at headline mouths with depth inner and an inner rng path: A_null_inner finite there and
    NaN elsewhere; the inner path is called as (k, 0) for the derangement and (k, 1 + mouth) for the fits, k = 0 to 98 (the t_and_null
    seed path); no A_null_inner without depth inner."""
    Q, H, S, cal = _small_world(ny=10, m=2)
    H[:, 1] = Q[::-1, 1] * 0.001
    cfg = Cfg()
    tk = make_toolkit(cfg)
    sv = cj.SeriesView(Q=Q, H=H, cal=cal, month=cal.month)
    head = np.array([True, False])
    calls = []

    def path(b, sub):
        calls.append((int(b), int(sub)))
        return np.random.default_rng([SEED, 6, int(b), int(sub)])
    t0 = time.time()
    out = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(3), toolkit=tk, depth=J.depth_for(0, headline=head, inner=True), inner_rng_path=path)
    dt = time.time() - t0
    li = {lev: k for k, lev in enumerate(J.LEVELS)}
    ok = ("A_null_inner" in out and np.isfinite(out["A_null_inner"][0, 0, 0, li["1yr"]]) and np.isfinite(out["A_null_inner"][0, 0, 2, li["u095"]])
          and np.all(np.isnan(out["A_null_inner"][1])) and J.N_INNER == 99)
    report("A_null_inner finite at the headline mouth (S_H 1yr, combined u095) and NaN elsewhere; N_INNER 99", True, ok, ok)
    want = sorted([(k, 0) for k in range(99)] + [(k, 1) for k in range(99)])
    report("inner null seed path: (k, 0) and (k, 1 + mouth) for k = 0 to 98", True, sorted(calls) == want, sorted(calls) == want)
    with open(J.__file__, encoding="utf-8") as fh:
        n_stride = fh.read().count("INNER_SUB_STRIDE")
    _log("info: inner null of 99 at one headline mouth took %.1f s; INNER_SUB_STRIDE occurs %d time(s) in jrp.py (defined, not applied); the "
         "bootstrap replicate index is not part of the inner path, so the caller must curry it (design 2.5)" % (dt, n_stride))
    out2 = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng(3), toolkit=tk, depth=J.depth_for(0, headline=head, inner=False))
    report("no A_null_inner without depth inner", False, "A_null_inner" in out2, "A_null_inner" not in out2)


# ================================================================================================ contract with genuine marginals_copulas objects
_REAL = {}


def _real_objects():
    """Genuine marginals_copulas objects on synthetic data: MarginalModel of Q (intervals) and H (runs) at fixed 0.95 thresholds of a
    storm world; a PairFit of a strongly dependent S_H-like sample (Gumbel 2.5, n 250, tau null N(0, 0.03): significant); a PairFit
    of an independent sample tested against a null centred at 0.3 (not significant), with the independence Selection of
    marginals_copulas.select_family (theta = empty array) imposed when AIC chose another tail-independent family; a PairFit with a
    structural alternative built from genuine family fits (Gumbel selected, Gaussian alternative) and a multiplier-test record; a fixed
    SampleSet and a toolkit that returns these objects to jrp_replicate."""
    if _REAL:
        return _REAL
    from p2lib import marginals_copulas as MC
    rng = np.random.default_rng([SEED, 24, 0])
    ny = 30
    cal = MiniCal(ny)
    Q, H = storm_world(rng, ny, 0.3)
    uQ, uH = float(np.quantile(Q, 0.95)), float(np.quantile(H, 0.95))
    mQ = MC.marginal_model_at(Q, cal, "intervals", uQ, variable="Q", profile=False)
    mH = MC.marginal_model_at(H, cal, "runs", uH, variable="H", profile=False)
    n = 250
    UV = sample_gumbel(n, 2.5, rng)
    X = np.column_stack([np.quantile(Q, 0.5 + 0.5 * UV[:, 0]), uH + gpd_excess_quantile(UV[:, 1], mH.sigma, mH.xi)])
    fit_dep = MC.fit_pair(X, (mQ, mH), rng.normal(0.0, 0.03, 199), {"cond": "H"}, np.random.default_rng([SEED, 24, 1]))
    X0 = np.column_stack([np.quantile(Q, 0.5 + 0.5 * rng.random(n)), uH + gpd_excess_quantile(rng.random(n), mH.sigma, mH.xi)])
    fit_ind = MC.fit_pair(X0, (mQ, mH), rng.normal(0.3, 0.02, 199), {"cond": "H"}, np.random.default_rng([SEED, 24, 2]))
    if fit_ind.family != "independence":
        fit_ind = dataclasses.replace(fit_ind, selection=MC.select_family(fit_ind.U, ["independence"]))
    fg, fn = MC.family("gumbel"), MC.family("gaussian")
    th_g, ll_g, aic_g = fg.fit(fit_dep.U)
    th_n, ll_n, aic_n = fn.fit(fit_dep.U)
    sel = MC.Selection("gumbel", np.asarray(th_g, float), {"gumbel": aic_g, "gaussian": aic_n}, {"gumbel": ll_g, "gaussian": ll_n},
                       {"gumbel": np.asarray(th_g, float), "gaussian": np.asarray(th_n, float)}, "gaussian", float(abs(aic_g - aic_n)), True,
                       ["gumbel", "gaussian"], False, "gumbel", "gaussian")
    fit_alt = dataclasses.replace(fit_dep, selection=sel, cvm={"selected": {"family": "gumbel", "Sn": 0.02, "p": 0.37},
                                                                "alternative": {"family": "gaussian", "Sn": 0.03, "p": 0.21}})
    months = rng.integers(1, 13, n)
    smp = cj.SampleSet(SH=X, SQ=X.copy(), lam_SH=n / ny, lam_SQ=n / ny, Q_win=winmax(Q, -3, 10), month=cal.month, sh_months=months,
                       sq_months=months.copy(), H_win=winmax(H, -10, 3), pairs=X[:, ::-1].copy(), uQ=uQ, uH=uH)
    _REAL.update(MC=MC, cal=cal, Q=Q, H=H, mQ=mQ, mH=mH, X=X, fit_dep=fit_dep, fit_ind=fit_ind, fit_alt=fit_alt, th_n=np.asarray(th_n, float),
                 lam=n / ny, ny=ny, smp=smp)
    return _REAL


def _run_with_fit(fit):
    """jrp_replicate on the genuine objects: the toolkit returns the MarginalModels, the fixed SampleSet and the given PairFit for both
    samples."""
    R = _real_objects()
    tk = cj.JRPToolkit(marginal_model=lambda x, c, method, r: R["mH"] if method == "runs" else R["mQ"],
                       build_samples=lambda Q_, H_, c, cfg_, r: R["smp"], fit_pair=lambda s, marg, tn, cfg_, r: fit)
    sv = cj.SeriesView(Q=R["Q"][:, None], H=R["H"][:, None], cal=R["cal"], month=R["cal"].month)
    return J.jrp_replicate(sv, Cfg(), None, None, np.random.default_rng(1), toolkit=tk, depth=J.depth_for(0))


def test_contract_real_marginal_model_and_parametric_pairfit():
    """Genuine MarginalModel and a genuine parametric PairFit are read by jrp: marginal_params gives (u, sigma, xi, lam = clusters per
    water year); T_AND and T_K at the 1-year pair equal the own formulas with the fit's family, parameter and marginal CDFs."""
    R = _real_objects()
    mQ, fit = R["mQ"], R["fit_dep"]
    u, s, xi, lam = cj.marginal_params(mQ)
    report("marginal_params reads the genuine MarginalModel (u, sigma, xi, lam)", (r4(mQ.u), r4(mQ.fit.sigma), r4(mQ.fit.xi), r4(mQ.n_clusters / R["ny"])),
           (r4(u), r4(s), r4(xi), r4(lam)), u == mQ.u and s == mQ.fit.sigma and xi == mQ.fit.xi and abs(lam - mQ.n_clusters / R["ny"]) < 1e-12)
    q1, h1 = J.marginal_levels(mQ, R["mH"])["1yr"]
    uq, vh = float(fit.F_Q(q1)), float(fit.F_H(h1))
    T_own = _T(R["lam"], max(float(own_surv(fit.family, fit.theta, uq, vh)), 0.0))
    T_mod = J.t_and(R["lam"], J.joint_survival(fit, q1, h1))
    tol = 1e-3 if fit.family in ("gaussian", "student_t") else 1e-9
    report("genuine PairFit (%s, theta %s): T_AND at the 1yr pair vs own formula (rel)" % (fit.family, np.round(fit.theta, 4).tolist()), "< %g" % tol,
           rel_diff(T_mod, T_own), rel_diff(T_mod, T_own) < tol)
    Ko = K_own(fit.family, fit.theta, float(own_C(fit.family, fit.theta, uq, vh)))
    if Ko is not None:
        d = rel_diff(J.t_kendall(R["lam"], fit, q1, h1), _T(R["lam"], 1.0 - Ko))
        report("genuine PairFit: T_K at the 1yr pair vs own closed-form K_C (rel)", "< 1e-8", d, d < 1e-8)
    else:
        _log("info: genuine PairFit selected %s; T_K own closed form not available" % fit.family)


def test_contract_real_pairfit_independence_empty_theta():
    """A genuine PairFit that keeps independence carries theta = empty array (marginals_copulas.Independence.fit); jrp must evaluate it:
    joint_survival = (1 - F_Q(q))(1 - F_H(h)), T_K with K_C(t) = t - t log t, and jrp_replicate without an exception."""
    fails = []
    R = _real_objects()
    fit = R["fit_ind"]
    q1, h1 = J.marginal_levels(R["mQ"], R["mH"])["1yr"]
    truth = (1.0 - float(fit.F_Q(q1))) * (1.0 - float(fit.F_H(h1)))
    try:
        res = J.joint_survival(fit, q1, h1)
        ok = abs(res - truth) < 1e-12
    except Exception as ex:  # noqa: BLE001
        res, ok = repr(ex), False
    soft(fails, "genuine independence PairFit (theta %r): joint_survival = (1 - F_Q)(1 - F_H)" % (fit.theta,), r4(truth), res, ok)
    try:
        out = _run_with_fit(fit)
        res2 = r4(out["T_AND"][0, 0, 0, J.LEVELS.index("1yr")])
        ok2 = rel_diff(out["T_AND"][0, 0, 0, J.LEVELS.index("1yr")], _T(R["lam"], truth)) < 1e-12
    except Exception as ex:  # noqa: BLE001
        res2, ok2 = repr(ex), False
    soft(fails, "jrp_replicate with a genuine independence PairFit: T_AND at the 1yr pair", r4(_T(R["lam"], truth)), res2, ok2)
    assert not fails, "contract failures: %s" % fails


def test_contract_real_pairfit_quantile_levels_and_isolines():
    """The u = 0.95 and 0.98 rows and the isolines need the inverse of the sample marginals: a genuine PairFit carries
    SemiParametricCDF objects with a quantile method and no physical sample values; copula_scale_level must return finite (q_u, h_u)
    with F(q_u) = u, and isolines (lam given) must return finite (q, h) on the curve."""
    fails = []
    R = _real_objects()
    fit = R["fit_dep"]
    try:
        csl = J.copula_scale_level(fit, 0.95)
        res = (r4(csl["q"]), r4(csl["h"]))
        ok = np.isfinite(csl["q"]) and np.isfinite(csl["h"]) and abs(float(fit.F_Q(csl["q"])) - 0.95) < 1e-8 and abs(float(fit.F_H(csl["h"])) - 0.95) < 1e-8
    except Exception as ex:  # noqa: BLE001
        res, ok = repr(ex), False
    soft(fails, "genuine PairFit: copula_scale_level(0.95) physical levels finite with F(q_u) = F(h_u) = 0.95", True, res, ok)
    try:
        iso = J.isolines(fit, {"Q": R["mQ"], "H": R["mH"]}, T_list=(10,), n=20, record_years=43, lam=R["lam"])[10.0]
        res2 = (int(np.isfinite(iso["q"]).sum()), int(np.isfinite(iso["h"]).sum()))
        ok2 = bool(np.isfinite(iso["q"]).all() and np.isfinite(iso["h"]).all() and iso["q"].size == 20)
    except Exception as ex:  # noqa: BLE001
        res2, ok2 = repr(ex), False
    soft(fails, "genuine PairFit: isolines(T = 10, lam given) return 20 finite (q, h) points", (20, 20), res2, ok2)
    try:
        out = _run_with_fit(fit)
        k = J.LEVELS.index("u095")
        res3 = (r4(out["q_level"][0, 0, 0, k]), r4(out["T_H"][0, 0, 0, k]))
        ok3 = bool(np.isfinite(out["q_level"][0, 0, 0, k]) and np.isfinite(out["T_H"][0, 0, 0, k]) and np.isfinite(out["T_AND_ind"][0, 0, 0, k]))
    except Exception as ex:  # noqa: BLE001
        res3, ok3 = repr(ex), False
    soft(fails, "jrp_replicate with a genuine PairFit: u095 row carries q_level, T_H and T_AND_ind", True, res3, ok3)
    assert not fails, "contract failures: %s" % fails


def test_contract_real_pairfit_structural_alternative():
    """Spec 4.5: when the best tail-dependent and tail-independent families lie within 2 AIC units both enter the joint return periods.
    A genuine PairFit records it in selection.alternative and selection.params; jrp must read it: family_alt = Gaussian, theta_alt, and
    T_AND_alt at the 1-year pair = 1/[lam P_Gaussian(F_Q(q), F_H(h))] (Owen's T)."""
    fails = []
    R = _real_objects()
    fit = R["fit_alt"]
    q1, h1 = J.marginal_levels(R["mQ"], R["mH"])["1yr"]
    rho = float(R["th_n"][0])
    T_truth = _T(R["lam"], max(float(own_surv("gaussian", rho, float(fit.F_Q(q1)), float(fit.F_H(h1)))), 0.0))
    alt = cj.pair_alt(fit)
    soft(fails, "pair_alt of a genuine PairFit with selection.alternative = 'gaussian'", "gaussian", None if alt is None else cj.pair_family_name(alt),
           alt is not None and cj.pair_family_name(alt) == "gaussian")
    out = _run_with_fit(fit)
    k = J.LEVELS.index("1yr")
    res = (out["family_alt"][0, 0, 0], r4(out["theta_alt"][0, 0, 0]), r4(out["T_AND_alt"][0, 0, 0, k]))
    ok = out["family_alt"][0, 0, 0] == cj.FAMILY_CODE["gaussian"] and abs(out["theta_alt"][0, 0, 0] - rho) < 1e-12 and rel_diff(out["T_AND_alt"][0, 0, 0, k], T_truth) < 1e-3
    soft(fails, "jrp_replicate: family_alt, theta_alt and T_AND_alt of the structural range", (cj.FAMILY_CODE["gaussian"], r4(rho), r4(T_truth)), res, ok)
    assert not fails, "contract failures: %s" % fails


def test_contract_real_pairfit_sample_row_attributes():
    """The sample rows of p2_jrp_v1 and p2_jrp_copula_v1 and the headline-river rule read admissible (spec 4.5: sample tau significant
    against its N1 null at 0.05, i.e. tau_p <= 0.05), delta_aic (selection.delta_aic) and gof_p (the multiplier test p of the selected
    family, cvm['selected']['p']) from a genuine PairFit."""
    R = _real_objects()
    got, want = [], []
    # the not-significant fit carries a genuine one-parameter Frank selection on its own pseudo-observations, so that this check does
    # not depend on the empty-theta defect tested above
    fit_ns = dataclasses.replace(R["fit_ind"], selection=R["MC"].select_family(R["fit_ind"].U, ["frank"]))
    for fit in (R["fit_alt"], fit_ns):
        try:
            out = _run_with_fit(fit)
            got.append((out["admissible"][0, 0, 0], r4(out["delta_aic"][0, 0, 0]), r4(out["gof_p"][0, 0, 0])))
        except Exception as ex:  # noqa: BLE001
            got.append((repr(ex), np.nan, np.nan))
        want.append((float(fit.tau_p <= 0.05), r4(fit.selection.delta_aic),
                     r4(fit.cvm["selected"]["p"]) if isinstance(fit.cvm, dict) and "selected" in fit.cvm else r4(np.nan)))
    ok = all(g[0] == w[0] and (g[1] == w[1] or (np.isnan(g[1]) and np.isnan(w[1]))) and (g[2] == w[2] or (np.isnan(g[2]) and np.isnan(w[2])))
             for g, w in zip(got, want))
    report("sample rows from genuine PairFits (admissible, delta_aic, gof_p): parametric with alternative (tau significant), Frank on a sample not significant against its N1 null", want, got, ok)


# ================================================================================================ 9. nonstationary POT
def test_provisional_text_matches_nonstationary_implementation():
    """The provisional defaults are copied into every meta (design 2.10, 2.11) and must describe what the code does: nonstationary_pot
    compares both models on the common threshold max(u0, u(y)) and states that a censored comparison across the two thresholds is not
    used; PROVISIONAL['nonstationary_pot'] and the module docstring must not record the censored daily likelihood instead."""
    prov = str(J.PROVISIONAL.get("nonstationary_pot", ""))
    impl = J.nonstationary_pot.__doc__ or ""
    mod_doc = J.__doc__ or ""
    ok_impl = "common threshold" in impl
    ok_prov = "common threshold" in prov and "censored daily likelihood" not in prov
    ok_mod = "censored daily likelihood" not in mod_doc
    report("PROVISIONAL['nonstationary_pot'] and the module docstring describe the common-threshold comparison implemented", (True, True, True),
           (ok_impl, ok_prov, ok_mod), ok_impl and ok_prov and ok_mod)


def test_nonstationary_pot_api_and_permutation():
    """nonstationary_pot: fewer than 400 days refuses; lr_p = chi-square(2) survival of the statistic; the permutation p lies in
    [1/(n_perm + 1), 1]; qr_method recorded; LP and profile quantile regressions agree; the QR threshold leaves 1 - p of the days above."""
    rng = np.random.default_rng(SEED + 13)
    out = J.nonstationary_pot(rng.exponential(1.0, 300), np.repeat(np.arange(10), 30), 0.95, rng)
    report("nonstationary_pot with 300 days: applied False with a reason", False, (out["applied"], out.get("reason")), out["applied"] is False and "400" in out["reason"])
    ny = 10
    yrs = np.repeat(np.arange(ny), 365).astype(float)
    out = J.nonstationary_pot(rng.exponential(1.0, ny * 365), yrs, 0.95, np.random.default_rng(1), n_perm=19, qr_method="profile")
    ok = (out["applied"] and abs(out["lr_p"] - stats.chi2.sf(max(out["lr_stat"], 0.0), 2)) < 1e-15 and 1 / 20 <= out["lr_p_perm"] <= 1.0
          and out["n_perm_used"] <= 19 and out["qr_method"] == "profile" and out["n_days"] == ny * 365
          and all(k in out for k in ("u0", "threshold_slope_per_decade", "scale_slope_per_decade", "xi", "sigma0", "n_clusters_stationary")))
    report("nonstationary_pot: lr_p = chi2.sf(lr, 2), permutation p in [1/20, 1], keys and qr_method recorded", True, ok, ok)
    ny = 43
    yrs = np.repeat(np.arange(ny), 365).astype(float)
    x = np.exp(0.02 * (yrs - yrs.mean())) * rng.exponential(1.0, ny * 365)
    t0 = time.time()
    a = J.nonstationary_pot(x, yrs, 0.95, rng, qr_method="lp")
    t_lp = time.time() - t0
    b = J.nonstationary_pot(x, yrs, 0.95, rng, qr_method="profile")
    d = abs(a["threshold_slope_per_decade"] - b["threshold_slope_per_decade"]) / max(abs(a["threshold_slope_per_decade"]), 1e-9)
    report("LP and profile quantile regression thresholds agree (rel slope diff)", "< 1e-2", r4(d), d < 1e-2)
    _log("info: LP quantile regression on %d days took %.1f s" % (ny * 365, t_lp))
    ut = a["threshold_intercept"] + a["threshold_slope_per_decade"] / 10.0 * (yrs - yrs.mean())
    share = float(np.mean(x > ut))
    report("quantile-regression threshold: share of days above u(y) at p = 0.95", "0.05 +- 0.004", r4(share), abs(share - 0.05) < 0.004)


def test_nonstationary_pot_power_and_size():
    """Design test 9: a scale growing 2 % per year is detected at 0.05 in more than 80 % of 200 series of 43 years; stationary iid series
    reject in about 5 % (accepted band 0.01 to 0.09, about 2.6 binomial sd at n = 200). Reported, not asserted: size on 100 stationary
    series with AR(1) persistence (phi 0.8, exponential margins)."""
    rng = np.random.default_rng(SEED + 14)
    n_ser = 200 if not QUICK else 40
    ny = 43
    yrs = np.repeat(np.arange(ny), 365).astype(float)
    t0 = time.time()
    det = sum(J.nonstationary_pot(np.exp(0.02 * (yrs - yrs.mean())) * rng.exponential(1.0, ny * 365), yrs, 0.95, rng, qr_method="profile")["lr_p"] < 0.05
              for _ in range(n_ser))
    rej = sum(J.nonstationary_pot(rng.exponential(1.0, ny * 365), yrs, 0.95, rng, qr_method="profile")["lr_p"] < 0.05 for _ in range(n_ser))
    n_ar = 100 if not QUICK else 20
    rej_ar = sum(J.nonstationary_pot(-np.log1p(-special.ndtr(ar1(rng.standard_normal(ny * 365), 0.8))), yrs, 0.95, rng, qr_method="profile")["lr_p"] < 0.05
                 for _ in range(n_ar))
    _log("info: %d + %d + %d nonstationary_pot calls took %.0f s; AR(1) phi 0.8 stationary rejection share %.3f (reported)" % (
        n_ser, n_ser, n_ar, time.time() - t0, rej_ar / n_ar))
    report("nonstationary POT power: 2 %%/yr scale growth detected at 0.05 (%d series)" % n_ser, "> 0.80", r4(det / n_ser), det / n_ser > 0.80)
    report("nonstationary POT size on iid stationary series (%d series)" % n_ser, "0.05 (accept 0.01 to 0.09)", r4(rej / n_ser), 0.01 <= rej / n_ser <= 0.09)


# ================================================================================================ 10. A_null: seasonal-only and injected worlds
def test_a_null_seasonal_only_and_injected():
    """Design test 10: mouths with seasonal cycles only give A_null bands that include 1 at more than 85 % of mouths; injected storm-scale
    dependence at tau 0.2 gives A_null > 1 with the band above 1 at most injected mouths; the median T_AND,null over 199 N1 replicates
    changes by less than 5 % between two seed paths. A_null at the 1-year pair, S_H row and combined row (the single value of D18);
    N1 tau null 199, T_AND,null median 199 (D12), water-year bootstrap reduced to 99 replicates (stated) with T_AND,null held fixed."""
    n_null, n_inj = (30, 10) if not QUICK else (5, 3)
    B_null, B_boot, B_tau = (199, 99, 199) if not QUICK else (49, 29, 49)
    m = n_null + n_inj
    ny = 43
    rng = np.random.default_rng(SEED + 15)
    Qs, Hs = [], []
    for i in range(m):
        Q, H = storm_world(rng, ny, 0.0 if i < n_null else 0.2)
        Qs.append(Q)
        Hs.append(H)
    Q, H = np.column_stack(Qs), np.column_stack(Hs)
    cal = MiniCal(ny)
    cfg = Cfg()
    tk = make_toolkit(cfg)
    sv = cj.SeriesView(Q=Q, H=H, cal=cal, month=cal.month)
    t0 = time.time()
    tauH, tauQ = np.full((m, B_tau), np.nan), np.full((m, B_tau), np.nan)
    for b in range(B_tau):
        idx = cal.n1_index(np.random.default_rng([SEED, 15, 1, b]))
        for i in range(m):
            smp = tk.build_samples(Q[:, i], H[idx, i], cal, cfg, None)
            tauH[i, b] = stats.kendalltau(smp.SH[:, 0], smp.SH[:, 1]).statistic
            tauQ[i, b] = stats.kendalltau(smp.SQ[:, 0], smp.SQ[:, 1]).statistic
    tau_null = {"Q_TWLd": {"S_H": tauH, "S_Q": tauQ}}
    t1 = time.time()
    obs = J.jrp_replicate(sv, cfg, tau_null, None, np.random.default_rng([SEED, 15, 0]), toolkit=tk, depth=J.depth_for(0), keep_objects=True)
    adm = obs["admissible"][:, 0, 0]
    _log("info: admissible S_H copulas: null mouths %d of %d, injected %d of %d" % (int(adm[:n_null].sum()), n_null, int(adm[n_null:].sum()), n_inj))
    T_null = {"Q_TWLd": {lev: np.full((m, 3), np.nan) for lev in J.LEVELS}}
    for i in range(m):
        lv = obs["levels_qh"]["Q_TWLd"]
        spec = {"1yr": tuple(lv["1yr"][i]), "2yr": tuple(lv["2yr"][i]), "u095": ("u", 0.95), "u098": ("u", 0.98)}
        ob = obs["objects"][(i, "Q_TWLd")]
        tn = {"S_H": tauH[i], "S_Q": tauQ[i]}
        path = lambda b, sub: np.random.default_rng([SEED, 15, 2, int(b), int(sub)])  # noqa: E731
        out = J.t_and_null(sv, cfg, {"Q": ob["mQ"], "H": ob["mH"]}, tn, path, B=B_null, levels=spec, toolkit=tk, mouth=i, quiet=True)
        for lev in spec:
            T_null["Q_TWLd"][lev][i] = [out[lev]["S_H"], out[lev]["S_Q"], out[lev]["combined"]]
        if i in (0, n_null):
            path2 = lambda b, sub: np.random.default_rng([SEED, 16, 2, int(b), int(sub)])  # noqa: E731
            out2 = J.t_and_null(sv, cfg, {"Q": ob["mQ"], "H": ob["mH"]}, tn, path2, B=B_null, levels=spec, toolkit=tk, mouth=i, quiet=True)
            rel = abs(out2["1yr"]["S_H"] / out["1yr"]["S_H"] - 1.0)
            report("median T_AND,null (S_H, 1yr) over %d replicates between two seed paths, mouth %d (%s)" % (B_null, i, "null" if i < n_null else "injected"),
                   "< 0.05", r4(rel), rel < 0.05)
    t2 = time.time()
    J.apply_null_reference(obs, T_null)
    k1 = J.LEVELS.index("1yr")
    reps = []
    for b in range(B_boot):
        idx, _ = cal.boot_index(np.random.default_rng([SEED, 15, 5, b]))
        svb = cj.SeriesView(Q=Q[idx], H=H[idx], cal=MiniCal(ny), month=cal.month[idx])
        r = J.jrp_replicate(svb, cfg, tau_null, T_null, np.random.default_rng([SEED, 15, 6, b]), toolkit=tk, levels_obs=obs["levels_qh"], depth=J.depth_for(b))
        reps.append(r["A_null"][:, 0, :, k1])
    bands = J.jrp_bands(np.array(reps))
    _log("info: A_null test timings: tau null %.0f s, observed and T_null %.0f s, bootstrap %.0f s" % (t1 - t0, t2 - t1, time.time() - t2))
    for j, row in ((0, "S_H"), (2, "combined")):
        A_obs = obs["A_null"][:, 0, j, k1]
        lo, hi = bands["lo"][:, j], bands["hi"][:, j]
        _log("info: A_null %s row: null mouths %s; injected %s" % (row, np.round(A_obs[:n_null], 2).tolist(), np.round(A_obs[n_null:], 2).tolist()))
        cov_null = float(np.mean((lo[:n_null] <= 1.0) & (hi[:n_null] >= 1.0)))
        report("seasonal-only mouths: A_null 90 %% band includes 1 (%s row, share of %d mouths)" % (row, n_null), "> 0.85", r4(cov_null), cov_null > 0.85)
        inj_point = float(np.mean(A_obs[n_null:] > 1.0))
        report("injected tau 0.2 mouths: A_null > 1 (%s row, share of %d)" % (row, n_inj), "> 0.85", r4(inj_point), inj_point > 0.85)
        inj_band = float(np.mean(lo[n_null:] > 1.0))
        report("injected tau 0.2 mouths: band lower bound above 1 (%s row, share)" % row, "> 0.5", r4(inj_band), inj_band > 0.5)


# ================================================================================================ 7. bootstrap band coverage
def test_bootstrap_band_coverage():
    """Design test 7: 100 Poisson-GPD worlds with a Gumbel 2 copula and known GPD margins (EventWorld), B = 199 water-year bootstrap
    replicates through jrp_replicate (thresholds fixed at the generator's, GPD refitted, Gumbel refitted, levels held at the observed
    1-year pair): the 90 % band of log T_AND,SH covers the generator's T_AND(q_1, h_1) in 0.90 +- 0.05 of worlds (binomial sd 0.03
    at 100 worlds). The S_Q and combined rows are reported, not asserted (see EventWorld)."""
    n_worlds, B = (100, 199) if not QUICK else (12, 59)
    ny = 43
    cov = np.zeros((n_worlds, 3), bool)
    widths = []
    t0 = time.time()
    for w in range(n_worlds):
        rng = np.random.default_rng([SEED, 17, w])
        W = EventWorld(rng, ny=ny)
        cfg = Cfg(uQ=W.uQ, uH=W.uH, force_family="gumbel")
        tk = make_toolkit(cfg)
        cal = MiniCal(ny)
        sv = cj.SeriesView(Q=W.Q[:, None], H=W.H[:, None], cal=cal, month=cal.month)
        obs = J.jrp_replicate(sv, cfg, None, None, np.random.default_rng([SEED, 17, w, 0]), toolkit=tk, depth=J.depth_for(0))
        q1, h1 = obs["levels_qh"]["Q_TWLd"]["1yr"][0]
        T_true = W.T_and(q1, h1)
        reps = np.full((B, 3), np.nan)
        for b in range(B):
            rb = np.random.default_rng([SEED, 17, w, 1 + b])
            idx, _ = cal.boot_index(rb)
            svb = cj.SeriesView(Q=W.Q[idx][:, None], H=W.H[idx][:, None], cal=MiniCal(ny), month=cal.month[idx])
            r = J.jrp_replicate(svb, cfg, None, None, rb, toolkit=tk, levels_obs=obs["levels_qh"], depth=J.depth_for(b))
            reps[b] = r["T_AND"][0, 0, :, 0]
        bands = J.jrp_bands(reps)
        cov[w] = (bands["lo"] <= T_true) & (T_true <= bands["hi"])
        widths.append(float(np.log(bands["hi"][0] / bands["lo"][0])))
        if w == 0:
            _log("info: world 0: observed T_AND (S_H, S_Q, comb) %s, truth %.3f, band S_H (%.3f, %.3f), n_valid %s" % (
                np.round(obs["T_AND"][0, 0, :, 0], 3).tolist(), T_true, bands["lo"][0], bands["hi"][0], bands["n_valid"].tolist()))
    share = cov.mean(axis=0)
    _log("info: coverage test: %d worlds x B = %d in %.0f s; coverage S_H %.3f, S_Q %.3f, combined %.3f; median log band width %.3f"
         % (n_worlds, B, time.time() - t0, share[0], share[1], share[2], float(np.median(widths))))
    tol = 0.05 if not QUICK else 0.15
    report("bootstrap band coverage of log T_AND at the 1yr pair, S_H row (%d worlds, B = %d)" % (n_worlds, B), "0.90 +- %s" % tol, r4(share[0]),
           abs(share[0] - 0.90) <= tol)


# ================================================================================================ house rules
def test_house_rules_and_module_metadata():
    """No U+2013 or U+2014 in jrp.py, common_jrp.py and this file; docstring names purpose, spec sections, inputs, outputs, usage;
    version, SPEC and PROVISIONAL present; the K1 and D12 constants agree with the package."""
    here = os.path.dirname(os.path.abspath(__file__))
    files = [os.path.join(os.path.dirname(here), "jrp.py"), os.path.join(os.path.dirname(here), "common_jrp.py"), os.path.abspath(__file__)]
    bad = []
    for f in files:
        with open(f, encoding="utf-8") as fh:
            txt = fh.read()
        if chr(0x2013) in txt or chr(0x2014) in txt:
            bad.append(os.path.basename(f))
    report("no U+2013 or U+2014 in jrp.py, common_jrp.py, test_jrp.py", [], bad, not bad)
    doc = J.__doc__ or ""
    ok = all(w in doc for w in ("Purpose", "Spec sections", "Inputs", "Outputs", "Usage", "4.6", "4.7"))
    report("jrp docstring names purpose, spec sections, inputs, outputs, usage", True, ok, ok)
    ok2 = isinstance(J.__version__, str) and "4.6" in J.SPEC and isinstance(J.PROVISIONAL, dict) and "event_levels" in J.PROVISIONAL
    report("jrp __version__, SPEC and PROVISIONAL present", True, ok2, ok2)
    ok3 = J.B_TNULL == p2lib.B_TNULL == 199 and J.N_INNER == p2lib.N_INNER == 99 and J.B_SECONDARY == p2lib.B_SECONDARY == 199
    report("K1 and D12 counts agree with the package constants (199, 99, 199)", True, ok3, ok3)


def test_zz_tables_not_written_by_the_tests():
    """Nothing under tables/ with a P2 or P3 or P4 product name (p2_jrp, p2_dependence, p2_power, p2_sensitivity, p2_val) is created or
    changed while this module runs (house rule: synthetic outputs never go to tables/); other changes (other agents) are logged."""
    now = _snapshot(TABLES)
    changed = sorted(k for k in set(now) | set(_TABLES_AT_IMPORT) if now.get(k) != _TABLES_AT_IMPORT.get(k))
    prefixes = ("p2_jrp", "p2_dependence", "p2_power", "p2_sensitivity", "p2_val")
    ours = [k for k in changed if os.path.basename(k).startswith(prefixes)]
    if changed:
        _log("info: tables/ entries changed during the run by other processes: %s" % [k for k in changed if k not in ours])
    report("no P2 to P4 product table created or changed under tables/ during the tests", [], ours, not ours)


# ================================================================================================ standalone runner (when pytest is absent)
if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--quick"]
    pattern = args[args.index("-k") + 1] if "-k" in args else None
    names = [k for k in list(globals()) if k.startswith("test_") and (pattern is None or pattern in k)]
    failed = []
    t_all = time.time()
    for k in names:
        t0 = time.time()
        try:
            globals()[k]()
            print("PASS %-60s %.1f s" % (k, time.time() - t0))
        except Exception as ex:      # noqa: BLE001
            failed.append(k)
            print("FAIL %-60s %.1f s %r" % (k, time.time() - t0, ex))
            _log("FAIL %s: %r" % (k, ex))
    _log("standalone run (%s): %d tests, %d failed %s, %.0f s" % ("quick" if QUICK else "design counts", len(names), len(failed), failed, time.time() - t_all))
    sys.exit(1 if failed else 0)
