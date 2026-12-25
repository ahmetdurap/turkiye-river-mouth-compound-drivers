"""test_marginals_copulas.py  Independent tests of p2lib/marginals_copulas.py (this study, compound flood drivers at the river mouths of
Türkiye).

Purpose
  The synthetic tests of the code design v1 (review/p2_code_design_v1.md, section 5.2, items 1 to 11) plus the checks the tester
  judged necessary for the spec definitions the module implements (design_spec_paper2_2026-09-11_r6.md sections 4.1 marginal
  thresholds, 4.4 and 4.5; D12, D17; G1-5). Every test compares the module against a KNOWN truth computed here independently of the
  module: scipy.stats distributions (generalised Pareto, normal, t, multivariate normal and t), closed-form copula expressions written
  in this file, adaptive quadrature, own optimisers of own likelihoods, brute-force definitions, the read-only reference functions of
  the DAO module and of companion reconstruction script 30 (extracted from their source text with ast, never imported, never edited), hand-worked
  cases, or Monte Carlo counts with stated tolerances. The module's own samplers, likelihoods and CDFs are never the truth of
  themselves, except where spec 4.5 asks for an internal consistency check (density against the numerical mixed derivative of the
  CDF, K_C from simulated pairs).

Spec sections covered
  4.1 marginal GPD thresholds (cross-validation over 20 candidates, common validation threshold, floor of one cluster per water year,
  ties to the lower candidate, score test as a check); 4.4 GPD by maximum likelihood with the PWM fallback, return levels,
  profile-likelihood intervals, event levels, GEV check with the Langbein conversion, semi-parametric marginals; 4.5
  pseudo-observations, six copula families (densities, CDFs, survival functions, h-functions, Kendall tau, Kendall distribution
  functions, maximum pseudo-likelihood, samplers), tail class, admissibility against the N1 tau null, AIC selection with the
  independence rule and the structural range, multiplier and parametric Cramér-von Mises tests, Benjamini-Hochberg filter,
  Heffernan and Tawn, the pair chain fit_pair; house rules (no U+2013 or U+2014, docstrings, no sibling imports, no
  gumbel_ll_buggy in the module, tables/ untouched).

Inputs
  None from disk except the read-only source text of C.DAO_DEPENDENCE_V2 and of C.P1 + "/code/30_flood_frequency.py" (reference
  functions for the copy checks and the biased Gumbel likelihood of design test 6). Synthetic arrays only (a test needs a known truth; D9 itself is met, p2_config.D9): the
  real series are never opened here (wording of the records round, 14 September 2026; previous version in code/_prev).
  One exception since 26 September 2026 (test_id 46): the regression fixture fixtures/cv_degenerate_b448_mouth39_sub156_v1.npz holds
  the inputs of the CV kernel dumped from the replicate that stopped the real P3 run (139 cluster peaks of one bootstrap replicate at
  one mouth, 20 candidate thresholds, 1,000 standard normal pairs, and the scores the run recorded before the raise); its truth is
  the output of the v1.2 code in code/_prev/p2lib_marginals_copulas_pre_zerodivguard_2026-09-26.py (read and imported, never
  edited), not a known distribution. The real series file itself is still never opened.

Outputs
  Log: logs/p2lib_tests_marginals_copulas.log (one line per check with its truth, result and tolerance, through p2_config.logger).
  Nothing is written under tables/ (checked by fingerprint).

Usage
  cd <P2_ROOT>
  python -m pytest code/p2lib/tests/test_marginals_copulas.py -q                 (pytest)
  python code/p2lib/tests/test_marginals_copulas.py [--quick] [-k substring]      (standalone runner when pytest is absent)
  The environment variable P2_MC_QUICK=1 (or --quick) reduces the Monte Carlo counts for a smoke run; the reported run uses the
  design counts (or the larger counts stated in a test's docstring where the design count cannot resolve its own tolerance).

Seeds
  Every random draw comes from numpy default_rng(SeedSequence(20260911, spawn_key=(9, test_id, replicate, sub))), phase code 9 of
  design 2.5 (bench and tests); the test_id is the number given in each test docstring.

Created 11 September 2026 (P2 code build, independent test of module marginals_copulas).
Revised 26 September 2026 (zero-division guard of marginals_copulas v1.3; previous version
  code/_prev/p2lib_tests_test_marginals_copulas_pre_zerodivguard_2026-09-26.py): test_id 46,
  test_cv_kernel_degenerate_candidate_regression, replays the failing CV kernel input of the real P3 run (S00 bootstrap replicate
  b = 448, mouth index 39, Q, candidate 18) and checks that the guard excludes only the candidates where v1.2 raised (score NaN,
  n_valid 0, code per candidate), leaves every other score bit for bit as v1.2 computed it (numba and plain Python), and keeps the
  existing fallbacks of select_threshold, marginal_model and gpd_fit. No other test changed.
"""
import ast
import math
import os
import sys
import time
from types import SimpleNamespace

import numpy as np
from scipy import integrate, optimize, special, stats

_CODE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402
import p2lib  # noqa: E402
from p2lib import marginals_copulas as MC  # noqa: E402

LOGFILE = C.LOGS + "/p2lib_tests_marginals_copulas.log"
_log = C.logger(LOGFILE)
QUICK = os.environ.get("P2_MC_QUICK", "0") == "1" or "--quick" in sys.argv
SEED = 20260911
DAO_SRC = C.DAO_DEPENDENCE_V2
P1_SCRIPT30 = C.P1 + "/code/30_flood_frequency.py"
GRID9 = np.linspace(0.1, 0.9, 9)
_log("test_marginals_copulas start: %s; numpy %s, scipy %s; mode %s; seed %d spawn_key (9, test_id, rep, sub)" % (
    MC.__version__, np.__version__, __import__("scipy").__version__, "quick" if QUICK else "design counts", SEED))


def _tables_fingerprint():
    """Sorted (relative path, size, mtime_ns) of every file under tables/ (house rule: synthetic tests never write there)."""
    root = C.P2 + "/tables"
    out = []
    for dp, _dn, fn in os.walk(root):
        for f in fn:
            p = os.path.join(dp, f)
            st = os.stat(p)
            out.append((os.path.relpath(p, root).replace("\\", "/"), st.st_size, st.st_mtime_ns))
    return sorted(out)


TABLES_AT_IMPORT = _tables_fingerprint()


# ================================================================================================ reporting and seeds
def rng_for(test_id, rep=0, sub=0):
    """default_rng(SeedSequence(SEED, spawn_key=(9, test_id, rep, sub))): replicate-level seeding (design 2.5, phase 9)."""
    return np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(9, int(test_id), int(rep), int(sub))))


def reps(full, quick):
    """Monte Carlo count: design count, or the smoke count in quick mode."""
    return quick if QUICK else full


class Checks:
    """Collects the checks of one test: every check is logged with truth, result and tolerance; the test asserts at the end so that
    all checks of a failing test are still reported."""

    def __init__(self, test):
        self.test = test
        self.failed = []
        self.n = 0

    def __call__(self, name, truth, result, ok, tol=None):
        self.n += 1
        ok = bool(ok)
        _log("%-30s %-62s truth=%s result=%s%s -> %s" % (self.test, name, truth, result, "" if tol is None else " tol=%s" % tol,
                                                         "ok" if ok else "FAIL"))
        if not ok:
            self.failed.append(name)
        return ok

    def done(self):
        _log("%-30s %d checks, %d failed %s" % (self.test, self.n, len(self.failed), self.failed))
        assert not self.failed, "%s failed checks: %s" % (self.test, self.failed)


def r4(x):
    try:
        return round(float(x), 4)
    except Exception:
        return x


def se_binom(p, n):
    return math.sqrt(max(p * (1.0 - p), 1e-12) / n)


def ranks01(X):
    """Ranks / (n + 1) per column for continuous data without ties (own pseudo-observations)."""
    X = np.asarray(X, np.float64)
    return (np.argsort(np.argsort(X, axis=0), axis=0) + 1.0) / (X.shape[0] + 1.0)


# ================================================================================================ read-only reference sources (ast)
def extract_functions(path, names):
    """Execute only the named top-level function definitions (and the LN2, LN3, EUL constants) of a source file in a fresh namespace;
    the file is read as text, never imported and never edited."""
    src = open(path, encoding="utf-8").read()
    tree = ast.parse(src)
    ns = {"np": np, "math": math, "special": special, "stats": stats, "norm": stats.norm, "multivariate_normal": stats.multivariate_normal,
          "student_t": stats.t, "gammaln": special.gammaln, "kendalltau": stats.kendalltau}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            tn = []
            for t in node.targets:
                if isinstance(t, ast.Name):
                    tn.append(t.id)
                elif isinstance(t, ast.Tuple):
                    tn += [e.id for e in t.elts if isinstance(e, ast.Name)]
            if set(tn) & {"LN2", "LN3", "EUL"}:
                exec(compile(ast.Module(body=[node], type_ignores=[]), path, "exec"), ns)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name in names:
            exec(compile(ast.Module(body=[node], type_ignores=[]), path, "exec"), ns)
    missing = [n for n in names if n not in ns]
    assert not missing, "reference functions missing in %s: %s" % (path, missing)
    return ns


# ================================================================================================ GPD truths (scipy, own optimiser)
def own_gpd_nll(ls, xi, y):
    """GPD negative log-likelihood from scipy.stats.genpareto (c = xi, scale exp(ls)); inf outside the support."""
    val = -np.sum(stats.genpareto.logpdf(np.asarray(y, np.float64), xi, scale=math.exp(ls)))
    return float(val) if np.isfinite(val) else np.inf


def own_nll_grid(ls, xi, y):
    """Vectorised GPD negative log-likelihood over parameter vectors (ls, xi), written from the density formula; inf outside support."""
    ls = np.atleast_1d(np.asarray(ls, np.float64))[:, None]
    xi = np.atleast_1d(np.asarray(xi, np.float64))[:, None]
    y = np.asarray(y, np.float64)[None, :]
    s = np.exp(ls)
    z = 1.0 + xi * y / s
    small = np.abs(xi) < 1e-10
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(small, y / s, (1.0 + 1.0 / np.where(small, 1.0, xi)) * np.log(np.where(z > 0, z, 1.0)))
    val = y.shape[1] * ls[:, 0] + term.sum(axis=1)
    return np.where(np.any(z <= 0, axis=1), np.inf, val)


def own_gpd_mle(y):
    """Own GPD maximum likelihood: Nelder-Mead from three starts, then BFGS, on the own vectorised likelihood own_nll_grid (checked
    against scipy in test 3); xi above the floor -0.95."""
    y = np.asarray(y, np.float64)
    m = y.mean()

    def f(p):
        if p[1] <= MC.XI_FLOOR:
            return 1e300
        v = own_nll_grid(p[0], p[1], y)[0]
        return float(v) if np.isfinite(v) else 1e300
    best = None
    for s0 in ((math.log(m), 0.0), (math.log(m), 0.2), (math.log(0.8 * m), -0.2)):
        r = optimize.minimize(f, s0, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-11, maxiter=5000))
        if best is None or r.fun < best.fun:
            best = r
    r2 = optimize.minimize(f, best.x, method="BFGS", options=dict(gtol=1e-9))
    if r2.fun <= best.fun:
        return np.asarray(r2.x), float(r2.fun)
    return np.asarray(best.x), float(best.fun)


def num_grad(f, p, h=1e-3):
    """Richardson-extrapolated central-difference gradient."""
    p = np.asarray(p, np.float64)
    g = np.zeros(p.size)
    for i in range(p.size):
        e = np.zeros(p.size); e[i] = 1.0
        d = lambda hh: (f(p + hh * e) - f(p - hh * e)) / (2 * hh)  # noqa: E731
        g[i] = (4 * d(h / 2) - d(h)) / 3
    return g


def num_hess(f, p, h=1e-3):
    """Richardson-extrapolated central-difference Hessian."""
    p = np.asarray(p, np.float64)
    d = p.size
    H = np.zeros((d, d))
    for i in range(d):
        for j in range(i, d):
            ei = np.zeros(d); ei[i] = 1.0
            ej = np.zeros(d); ej[j] = 1.0
            D = lambda hh: (f(p + hh * ei + hh * ej) - f(p + hh * ei - hh * ej) - f(p - hh * ei + hh * ej)  # noqa: E731
                            + f(p - hh * ei - hh * ej)) / (4 * hh * hh)
            H[i, j] = H[j, i] = (4 * D(h / 2) - D(h)) / 3
    return H


def own_return_level(u, sigma, xi, lam, T):
    """x_T from lam T S(x_T - u) = 1 with the scipy GPD survival (scipy isf), lam T > 1."""
    return u + stats.genpareto.isf(1.0 / (lam * T), xi, scale=sigma)


def own_profile_interval(y, u, lam, T, level=0.95, xi_bounds=(MC.XI_FLOOR, 1.5)):
    """Own profile-likelihood interval of x_T (spec 4.4): sigma = (x_T - u) xi / ((lam T)^xi - 1), minimum over xi on a 491-point grid
    refined by bounded search, cut at chi-square(1, level)/2. Returns (lo, hi, x_hat, D) with D the deviance function minus the cut."""
    y = np.asarray(y, np.float64)
    L = math.log(lam * T)
    grid = np.linspace(xi_bounds[0], xi_bounds[1], 491)

    def g(xi):
        xi = np.atleast_1d(np.asarray(xi, np.float64))
        small = np.abs(xi) < 1e-10
        return np.where(small, L, np.expm1(xi * L) / np.where(small, 1.0, xi))

    def prof(xT):
        d = xT - u
        if d <= 0:
            return np.inf
        gv = g(grid)
        ok = gv > 0
        vals = np.full(grid.size, np.inf)
        vals[ok] = own_nll_grid(np.log(d / gv[ok]), grid[ok], y)
        k = int(np.argmin(vals))
        if not np.isfinite(vals[k]):
            return np.inf

        def fx(x):
            gx = g(x)[0]
            if gx <= 0:
                return 1e300
            v = own_nll_grid(math.log(d / gx), x, y)[0]
            return float(v) if np.isfinite(v) else 1e300
        r = optimize.minimize_scalar(fx, bounds=(grid[max(k - 1, 0)], grid[min(k + 1, grid.size - 1)]), method="bounded",
                                     options=dict(xatol=1e-10))
        return min(float(r.fun), float(vals[k]))
    (ls_hat, xi_hat), nll_hat = own_gpd_mle(y)
    xhat = u + math.exp(ls_hat) * float(g(xi_hat)[0])
    nll_min = min(nll_hat, prof(xhat))
    crit = stats.chi2.ppf(level, 1) / 2.0

    def D(x):
        return prof(x) - nll_min - crit
    ex = xhat - u
    lo, hi = np.nan, np.inf
    fac = 0.5
    for _ in range(60):
        xl = u + ex * fac
        if D(xl) > 0:
            lo = optimize.brentq(D, xl, xhat, xtol=1e-10 * ex)
            break
        fac *= 0.5
    fac = 2.0
    for _ in range(24):
        xh = u + ex * fac
        if D(xh) > 0:
            hi = optimize.brentq(D, xhat, xh, xtol=1e-10 * ex)
            break
        fac *= 2.0
    return lo, hi, xhat, D


def own_profile_xi_interval(y, level):
    """Own profile-likelihood interval of the GPD shape (profiled over log sigma), cut at chi-square(1, level)/2; lower end at the
    floor -0.95 when not reached, upper end inf when not reached below 5."""
    y = np.asarray(y, np.float64)
    (ls_hat, xi_hat), nll_hat = own_gpd_mle(y)
    crit = stats.chi2.ppf(level, 1) / 2.0

    def prof(xi):
        f = lambda s: float(min(own_nll_grid(s, xi, y)[0], 1e300))  # noqa: E731
        return float(optimize.minimize_scalar(f, bounds=(ls_hat - 8, ls_hat + 8), method="bounded", options=dict(xatol=1e-10)).fun)
    nll_min = min(nll_hat, prof(xi_hat))
    D = lambda xi: prof(xi) - nll_min - crit  # noqa: E731
    lo = MC.XI_FLOOR
    x = xi_hat
    while x - 0.02 > MC.XI_FLOOR:
        if D(x - 0.02) > 0:
            lo = optimize.brentq(D, x - 0.02, x, xtol=1e-9)
            break
        x -= 0.02
    else:
        if D(MC.XI_FLOOR) > 0:
            lo = optimize.brentq(D, MC.XI_FLOOR, x, xtol=1e-9)
    hi = np.inf
    x = xi_hat
    while x + 0.02 < 5.0:
        if D(x + 0.02) > 0:
            hi = optimize.brentq(D, x, x + 0.02, xtol=1e-9)
            break
        x += 0.02
    return lo, hi, xi_hat


# ================================================================================================ copula truths (closed forms written here)
def gumbel_C(u, v, th):
    x, y = -np.log(u), -np.log(v)
    return np.exp(-(x ** th + y ** th) ** (1.0 / th))


def gumbel_logc(u, v, th):
    x, y = -np.log(u), -np.log(v)
    S = x ** th + y ** th
    A = S ** (1.0 / th)
    return -A - np.log(u) - np.log(v) + (th - 1.0) * (np.log(x) + np.log(y)) + (1.0 / th - 2.0) * np.log(S) + np.log(A + th - 1.0)


def gumbel_h(u, v, th):
    x, y = -np.log(u), -np.log(v)
    S = x ** th + y ** th
    return gumbel_C(u, v, th) * S ** (1.0 / th - 1.0) * x ** (th - 1.0) / u


def clayton_C(a, b, th):
    return (a ** -th + b ** -th - 1.0) ** (-1.0 / th)


def clayton_logc(a, b, th):
    return np.log1p(th) - (1.0 + th) * (np.log(a) + np.log(b)) - (2.0 + 1.0 / th) * np.log(a ** -th + b ** -th - 1.0)


def clayton_h(a, b, th):
    return a ** (-th - 1.0) * (a ** -th + b ** -th - 1.0) ** (-1.0 / th - 1.0)


def sclayton_C(u, v, th):
    return u + v - 1.0 + clayton_C(1.0 - u, 1.0 - v, th)


def sclayton_logc(u, v, th):
    return clayton_logc(1.0 - u, 1.0 - v, th)


def sclayton_h(u, v, th):
    return 1.0 - clayton_h(1.0 - u, 1.0 - v, th)


def frank_C(u, v, th):
    return -np.log(1.0 + (np.exp(-th * u) - 1.0) * (np.exp(-th * v) - 1.0) / (np.exp(-th) - 1.0)) / th


def frank_logc(u, v, th):
    D = (1.0 - np.exp(-th)) - (1.0 - np.exp(-th * u)) * (1.0 - np.exp(-th * v))
    return np.log(th * (1.0 - np.exp(-th))) - th * (u + v) - 2.0 * np.log(np.abs(D))


def frank_h(u, v, th):
    return np.exp(-th * u) * (np.exp(-th * v) - 1.0) / ((np.exp(-th) - 1.0) + (np.exp(-th * u) - 1.0) * (np.exp(-th * v) - 1.0))


def gauss_logc(u, v, r):
    u, v = np.broadcast_arrays(np.asarray(u, np.float64), np.asarray(v, np.float64))
    X = np.column_stack([stats.norm.ppf(u.ravel()), stats.norm.ppf(v.ravel())])
    lc = stats.multivariate_normal(mean=[0, 0], cov=[[1, r], [r, 1]]).logpdf(X) - stats.norm.logpdf(X[:, 0]) - stats.norm.logpdf(X[:, 1])
    return np.asarray(lc).reshape(u.shape)


def gauss_h(u, v, r):
    return special.ndtr((special.ndtri(v) - r * special.ndtri(u)) / math.sqrt(1.0 - r * r))


def t_logc(u, v, r, nu):
    u, v = np.broadcast_arrays(np.asarray(u, np.float64), np.asarray(v, np.float64))
    X = np.column_stack([stats.t.ppf(u.ravel(), nu), stats.t.ppf(v.ravel(), nu)])
    lc = (stats.multivariate_t(loc=[0, 0], shape=[[1, r], [r, 1]], df=nu).logpdf(X) - stats.t.logpdf(X[:, 0], nu)
          - stats.t.logpdf(X[:, 1], nu))
    return np.asarray(lc).reshape(u.shape)


def t_h(u, v, r, nu):
    x = special.stdtrit(nu, u)
    y = special.stdtrit(nu, v)
    return special.stdtr(nu + 1.0, (y - r * x) / np.sqrt((1.0 - r * r) * (nu + x * x) / (nu + 1.0)))


def cdf_by_quad(hfun, u, v):
    """C(u, v) = integral over (0, u) of h(w, v) dw, h = P(V <= v | U = w), by adaptive Gauss-Kronrod quadrature."""
    val, _ = integrate.quad(lambda w: float(hfun(w, v)), 0.0, float(u), epsabs=1e-14, epsrel=1e-12, limit=400)
    return val


def frank_tau_quad(th):
    """Kendall tau of Frank from tau = 1 - 4 integral integral C_u C_v du dv (exchangeable: C_v(u, v) = h(v, u))."""
    val, _ = integrate.dblquad(lambda v, u: frank_h(u, v, th) * frank_h(v, u, th), 0.0, 1.0, 0.0, 1.0, epsabs=1e-11, epsrel=1e-10)
    return 1.0 - 4.0 * val


def K_gumbel(t, th):
    return t - t * math.log(t) / th


def K_frank(t, th):
    """K(t) = t - phi(t)/phi'(t), phi(t) = -log[(exp(-th t) - 1)/(exp(-th) - 1)], phi'(t) = th exp(-th t)/(exp(-th t) - 1)."""
    phi = -math.log((math.exp(-th * t) - 1.0) / (math.exp(-th) - 1.0))
    dphi = th * math.exp(-th * t) / (math.exp(-th * t) - 1.0)
    return t - phi / dphi


def sample_bisect(hfun, n, rng, iters=60):
    """Own sampler by conditional inversion: U uniform, V solves h(U, V) = W by bisection (h increasing in V)."""
    u = rng.random(n)
    w = rng.random(n)
    lo = np.zeros(n)
    hi = np.ones(n)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        big = hfun(u, mid) > w
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    return np.column_stack([u, 0.5 * (lo + hi)])


def sample_sclayton(th, n, rng):
    """Own survival Clayton sampler: Clayton by the closed-form conditional inverse, then (1 - a, 1 - b)."""
    a = rng.random(n)
    w = rng.random(n)
    b = ((w ** (-th / (1.0 + th)) - 1.0) * a ** (-th) + 1.0) ** (-1.0 / th)
    return np.column_stack([1.0 - a, 1.0 - b])


def sample_gauss(r, n, rng):
    return special.ndtr(stats.multivariate_normal(mean=[0, 0], cov=[[1, r], [r, 1]]).rvs(size=n, random_state=rng))


def sample_t(r, nu, n, rng):
    return special.stdtr(nu, stats.multivariate_t(loc=[0, 0], shape=[[1, r], [r, 1]], df=nu).rvs(size=n, random_state=rng))


TRUTH = {
    "gumbel": dict(params=([1.25], [2.0], [4.0]), C=lambda u, v, t: gumbel_C(u, v, t[0]), logc=lambda u, v, t: gumbel_logc(u, v, t[0]),
                   h=lambda u, v, t: gumbel_h(u, v, t[0]), tau=lambda t: 1.0 - 1.0 / t[0],
                   sample=lambda t, n, rng: sample_bisect(lambda a, b: gumbel_h(a, b, t[0]), n, rng)),
    "survival_clayton": dict(params=([0.5], [1.5], [4.0]), C=lambda u, v, t: sclayton_C(u, v, t[0]),
                             logc=lambda u, v, t: sclayton_logc(u, v, t[0]), h=lambda u, v, t: sclayton_h(u, v, t[0]),
                             tau=lambda t: t[0] / (t[0] + 2.0), sample=lambda t, n, rng: sample_sclayton(t[0], n, rng)),
    "frank": dict(params=([-4.0], [2.0], [10.0]), C=lambda u, v, t: frank_C(u, v, t[0]), logc=lambda u, v, t: frank_logc(u, v, t[0]),
                  h=lambda u, v, t: frank_h(u, v, t[0]), tau=lambda t: frank_tau_quad(t[0]),
                  sample=lambda t, n, rng: sample_bisect(lambda a, b: frank_h(a, b, t[0]), n, rng)),
    "gaussian": dict(params=([-0.6], [0.3], [0.85]), C=None, logc=lambda u, v, t: gauss_logc(u, v, t[0]),
                     h=lambda u, v, t: gauss_h(u, v, t[0]), tau=lambda t: 2.0 / math.pi * math.asin(t[0]),
                     sample=lambda t, n, rng: sample_gauss(t[0], n, rng)),
    "student_t": dict(params=([-0.4, 3.0], [0.5, 5.0], [0.8, 12.0]), C=None, logc=lambda u, v, t: t_logc(u, v, t[0], t[1]),
                      h=lambda u, v, t: t_h(u, v, t[0], t[1]), tau=lambda t: 2.0 / math.pi * math.asin(t[0]),
                      sample=lambda t, n, rng: sample_t(t[0], t[1], n, rng)),
}
RECOVERY = (("gumbel", [2.0]), ("survival_clayton", [1.5]), ("frank", [5.0]), ("gaussian", [0.5]), ("student_t", [0.5, 5.0]))


def truth_C(name, theta, u, v):
    """Own copula CDF: closed forms for the Archimedean families, adaptive quadrature of the conditional law for Gaussian and t."""
    T = TRUTH[name]
    if T["C"] is not None:
        return T["C"](np.asarray(u, np.float64), np.asarray(v, np.float64), theta)
    u = np.atleast_1d(np.asarray(u, np.float64))
    v = np.atleast_1d(np.asarray(v, np.float64))
    u, v = np.broadcast_arrays(u, v)
    return np.array([cdf_by_quad(lambda w, vv: T["h"](w, vv, theta), a, b) for a, b in zip(u.ravel(), v.ravel())]).reshape(u.shape)


# ================================================================================================ synthetic series with a known tail start
LAM_SPLICE = 0.25 * 0.2 * 365.0      # clusters above u* per water year of the spliced generator (18.25)


def splice_series(rng, n_wy=43, s_log=0.5, xi=0.2, sigma=None, nan_share=0.0):
    """Daily series (365 days per water year) with a known tail start u*: an active day every 4th day, so that every exceedance of any
    candidate is its own runs cluster at r = 3; active values log-normal (sdlog s_log) below u* = the log-normal 0.8 quantile and
    u* + GPD(sigma, xi) above it (probability 0.2); quiet days log-normal below the active median. Population facts: the all-days
    0.95 quantile is u*, the cluster peaks above u* are exactly GPD(sigma, xi), the cluster rate above u* is 18.25 per water year.
    sigma None matches the log-normal density at u* (density ratio 1); a smaller sigma gives a density jump of ratio
    (0.2/sigma)/f_LN(u*). nan_share of the quiet days are set missing. Returns (x, u*, sigma, density ratio)."""
    nd = 365 * n_wy
    x = np.empty(nd)
    act = np.zeros(nd, bool)
    act[::4] = True
    na = int(act.sum())
    ustar = math.exp(s_log * stats.norm.ppf(0.8))
    if sigma is None:
        sigma = 0.2 / stats.lognorm.pdf(ustar, s_log)
    W = rng.random(na)
    body = np.exp(s_log * stats.norm.ppf(np.minimum(W, 0.8 - 1e-12)))
    tail = ustar + stats.genpareto.ppf(np.clip((W - 0.8) / 0.2, 0.0, 1.0 - 1e-16), xi, scale=sigma)
    x[act] = np.where(W < 0.8, body, tail)
    quiet = np.flatnonzero(~act)
    x[quiet] = np.exp(s_log * stats.norm.ppf(0.5 * rng.random(quiet.size)))
    if nan_share > 0:
        x[rng.choice(quiet, int(nan_share * quiet.size), replace=False)] = np.nan
    ratio = (0.2 / sigma) / stats.lognorm.pdf(ustar, s_log)
    return x, ustar, float(sigma), float(ratio)


def splice_level(ustar, sigma, T, xi=0.2):
    """Generator return level with return period T years: u* + sigma/xi [(18.25 T)^xi - 1]."""
    return ustar + sigma / xi * ((LAM_SPLICE * T) ** xi - 1.0)


# ================================================================================================ own declustering references (spec 4.1)
def ref_runs_peaks(x, u, r):
    """Runs declustering written from the definition: exceedances x > u (NaN is not an exceedance) whose separation contains fewer
    than r non-exceedance days share a cluster; peak = first day of the cluster maximum."""
    x = np.asarray(x, np.float64)
    e = np.flatnonzero(x > u)
    if e.size == 0:
        return np.zeros(0, np.int64)
    gaps = np.diff(e) - 1
    starts = np.r_[0, np.flatnonzero(gaps >= r) + 1]
    ends = np.r_[starts[1:], e.size]
    return np.array([e[s + int(np.argmax(x[e[s:t]]))] for s, t in zip(starts, ends)], np.int64)


def ref_intervals_peaks(x, u):
    """Intervals declustering (Ferro and Segers 2003) written from the definition of design 9 item 2: theta from inter-exceedance
    times ((T - 1)(T - 2) form when the largest time exceeds 2), capped at 1; C = floor(theta N) + 1 clusters; times strictly greater
    than the C-th largest time separate clusters; peak = first day of the cluster maximum. Returns (peak days, theta)."""
    x = np.asarray(x, np.float64)
    e = np.flatnonzero(x > u)
    N = e.size
    if N == 0:
        return np.zeros(0, np.int64), np.nan
    if N == 1:
        return e.astype(np.int64), 1.0
    T = np.diff(e).astype(np.float64)
    if T.max() <= 2:
        th = 2.0 * T.sum() ** 2 / ((N - 1) * np.sum(T * T))
    else:
        den = np.sum((T - 1.0) * (T - 2.0))
        th = 2.0 * np.sum(T - 1.0) ** 2 / ((N - 1) * den) if den > 0 else 1.0
    th = min(th, 1.0)
    Cn = min(int(math.floor(th * N)) + 1, N)
    thr = 0.0 if Cn >= N else np.sort(T)[::-1][Cn - 1]
    starts = np.r_[0, np.flatnonzero(T > thr) + 1]
    ends = np.r_[starts[1:], N]
    return np.array([e[s + int(np.argmax(x[e[s:t]]))] for s, t in zip(starts, ends)], np.int64), float(th)


# ================================================================================================ reference: CV threshold score (4.1, 4.4)
def _own_gpd_mle_fast(y):
    """Own GPD MLE for the CV reference: Nelder-Mead then BFGS on the vectorised own likelihood."""
    m, var = y.mean(), y.var()
    xi0 = 0.5 * (1.0 - m * m / var)
    s0 = max(m * (1.0 - xi0), 1e-3)
    f = lambda p: float(min(own_nll_grid(p[0], p[1], y)[0], 1e300)) if p[1] > MC.XI_FLOOR else 1e300  # noqa: E731
    r = optimize.minimize(f, [math.log(s0), xi0], method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-13, maxiter=20000))
    r2 = optimize.minimize(f, r.x, method="BFGS", options=dict(gtol=1e-10))
    return np.asarray(r2.x if r2.fun <= r.fun else r.x)


def ref_cv_scores(peaks, us, Z, min_exc=10, literal=False):
    """Own implementation of the documented CV score (OPEN_DEFAULTS["cv_score"]; Northrop et al. 2017): population = the peaks above
    the lowest candidate (n_0), validation threshold v = the highest candidate; for candidate c, own GPD MLE above u_c, covariance =
    inverse numerical Hessian, draws (ls, xi) + Z[c] L' (L the lower Cholesky factor), draws whose upper endpoint lies below the
    largest excess dropped; a peak above v adds log p_c^(-i) + log[nv / sum_d 1/g_d(y_i)]; a peak in (u_c, v] adds
    log[1 - p_c^(-i) sum_d S_d(v)/g_d(y_i) / sum_d 1/g_d(y_i)]; a peak at or below u_c adds log[1 - n_c/(n_0 - 1) mean_d S_d(v)];
    p_c^(-i) = (n_c - 1)/(n_0 - 1) for exceedances. literal=True gives the design's first-written form instead (validation above
    the lowest candidate, sum over y_i > u_c of [log p_c + log p_LOO(y_i)] + (n_0 - n_c) log(1 - p_c), p_c = n_c/n_0)."""
    xs = np.sort(np.asarray(peaks, np.float64))
    n0 = xs.size
    v = us[-1]
    out = np.full(us.size, np.nan)
    for c in range(us.size):
        above = xs > us[c]
        nc = int(above.sum())
        if nc < min_exc:
            continue
        y = xs[above] - us[c]
        p = _own_gpd_mle_fast(y)
        H = num_hess(lambda q: float(min(own_nll_grid(q[0], q[1], y)[0], 1e300)), p, h=1e-4)
        L = np.linalg.cholesky(np.linalg.inv(H))
        d = p[None, :] + Z[c] @ L.T
        s = np.exp(d[:, 0])
        dxi = d[:, 1]
        valid = ~((dxi < 0) & (1.0 + dxi * y.max() / s <= 0))
        s, dxi = s[valid], dxi[valid]
        nv = int(valid.sum())
        z = 1.0 + dxi[:, None] * y[None, :] / s[:, None]
        small = np.abs(dxi[:, None]) < 1e-8
        logg = np.where(small, -np.log(s[:, None]) - y[None, :] / s[:, None],
                        -np.log(s[:, None]) - (1.0 + 1.0 / np.where(small, 1.0, dxi[:, None])) * np.log(np.maximum(z, 1e-300)))
        invg = np.exp(-logg)
        sum_inv = invg.sum(axis=0)
        if literal:
            pc = nc / n0
            sc = float(np.sum(math.log(pc) + np.log(nv / sum_inv)))
            if n0 - nc:
                sc += (n0 - nc) * math.log(1.0 - pc)
            out[c] = sc
            continue
        dv = v - us[c]
        zv = 1.0 + dxi * dv / s
        Sv = np.where(np.abs(dxi) < 1e-8, np.exp(-dv / s), np.where(zv > 0, np.maximum(zv, 1e-300) ** (-1.0 / np.where(np.abs(dxi) < 1e-8, 1.0, dxi)), 0.0))
        sum_S = (Sv[:, None] * invg).sum(axis=0)
        pm = (nc - 1.0) / (n0 - 1.0)
        sc = 0.0
        if n0 - nc:
            sc += (n0 - nc) * math.log(max(1.0 - nc / (n0 - 1.0) * Sv.mean(), 1e-300))
        yv = xs[above]
        for i in range(nc):
            if yv[i] > v:
                sc += math.log(pm) + math.log(nv / sum_inv[i])
            else:
                sc += math.log(max(1.0 - pm * sum_S[i] / sum_inv[i], 1e-300))
        out[c] = sc
    return out


# ================================================================================================ reference: score test (Northrop and Coleman 2014)
def ref_breakpoints(us, c, y, max_pieces=MC.SCORE_MAX_PIECES, min_per=MC.SCORE_MIN_PER_PIECE):
    """Breakpoints of the documented score-test rule (OPEN_DEFAULTS["score_test"]): higher distinct candidates, thinned evenly to at
    most max_pieces - 1 with the highest kept, pieces with fewer than min_per peaks merged downward, short top pieces dropped."""
    P = us.size
    higher = [k for k in range(c + 1, P) if us[k] > us[c] and (k == c + 1 or us[k] > us[k - 1])]
    if len(higher) > max_pieces - 1:
        sel = np.unique(np.round(np.linspace(0, len(higher) - 1, max_pieces - 1)).astype(int))
        higher = [higher[i] for i in sel]
    b = [us[c]]
    for k in higher:
        if us[k] > b[-1]:
            b.append(us[k])
    b = np.array(b)
    keep = [0]
    for j in range(1, b.size):
        top = b[j + 1] if j + 1 < b.size else np.inf
        if np.sum((y >= b[j]) & (y < top)) >= min_per:
            keep.append(j)
    b = b[keep]
    while b.size > 1 and np.sum(y >= b[-1]) < min_per:
        b = b[:-1]
    return b


def pw_logf(theta, y, b):
    """Own log density of the piecewise-constant-shape GPD with a continuous scale (scipy genpareto per piece): theta = (log sigma_0,
    xi_0 ... xi_m-1), breakpoints b; log f(y) = log S(b_j) + log g_j(y - b_j) on piece j."""
    m = b.size
    xis = np.asarray(theta[1:], np.float64)
    sig = np.empty(m)
    logS = np.zeros(m)
    sig[0] = math.exp(theta[0])
    for j in range(1, m):
        w = b[j] - b[j - 1]
        logS[j] = logS[j - 1] + stats.genpareto.logsf(w, xis[j - 1], scale=sig[j - 1])
        sig[j] = sig[j - 1] + xis[j - 1] * w
    piece = np.searchsorted(b, y, side="right") - 1
    return logS[piece] + stats.genpareto.logpdf(y - b[piece], xis[piece], scale=sig[piece])


def _pw_scores(theta, y, b, h=1e-5):
    d = theta.size
    S = np.empty((y.size, d))
    for k in range(d):
        e = np.zeros(d); e[k] = h
        S[:, k] = (pw_logf(theta + e, y, b) - pw_logf(theta - e, y, b)) / (2 * h)
    return S


def ref_score_statistics(y_all, us, c=0):
    """Own score statistics at candidate c: U = total score of the piecewise model at the null MLE (all shapes equal); observed
    information by a numerical Hessian (the module's choice) and expected information n E[s s'] under the fitted null GPD
    (Gauss-Legendre in probability per piece, Gauss-Laguerre in the top piece; Northrop and Coleman 2014). Returns
    (p_observed, p_expected, df)."""
    yy = np.sort(y_all[y_all > us[c]])
    b = ref_breakpoints(us, c, yy)
    if b.size < 2:
        return np.nan, np.nan, 0
    (ls, xi), _ = own_gpd_mle(yy - us[c])
    th0 = np.r_[ls, np.full(b.size, xi)]
    U = _pw_scores(th0, yy, b).sum(axis=0)
    f = lambda t: -float(np.sum(pw_logf(t, yy, b)))  # noqa: E731
    H = num_hess(f, th0, h=2e-4)
    df = b.size - 1
    s_obs = float(U @ np.linalg.pinv(H) @ U)
    sig = math.exp(ls)
    Fb = stats.genpareto.cdf(b - us[c], xi, scale=sig)
    gx, gw = special.roots_legendre(200)
    xs, ws = [], []
    for j in range(b.size - 1):
        a0, a1 = Fb[j], Fb[j + 1]
        xs.append(us[c] + stats.genpareto.ppf(a0 + (a1 - a0) * (gx + 1) / 2, xi, scale=sig))
        ws.append((a1 - a0) / 2 * gw)
    lx, lw = special.roots_laguerre(80)
    t0 = -math.log(1.0 - Fb[-1])
    xs.append(us[c] + stats.genpareto.isf(np.exp(-(t0 + lx)), xi, scale=sig))
    ws.append(math.exp(-t0) * lw)
    xq, wq = np.concatenate(xs), np.concatenate(ws)
    Sq = _pw_scores(th0, xq, b)
    ok = np.all(np.isfinite(Sq), axis=1)
    Ie = (Sq[ok] * wq[ok, None]).T @ Sq[ok]
    s_exp = float(U @ np.linalg.pinv(yy.size * Ie) @ U)
    return float(stats.chi2.sf(max(s_obs, 0.0), df)), float(stats.chi2.sf(max(s_exp, 0.0), df)), df


# ================================================================================================ reference: multiplier Cramér-von Mises (4.5)
def ref_multiplier(U, fam_name, theta, M, rng, wterms=False):
    """Own multiplier S_n test of Kojadinovic, Yan and Holmes (2011): the multiplier replicates of the CENTRED empirical copula process,
    G_m(U_i) = n^-1/2 sum_k Z_mk {[1(U_k <= U_i) - C_n(U_i)] - C_1(U_i)[1(u_k <= u_i) - F_n1(u_i)] - C_2(U_i)[1(v_k <= v_i) - F_n2(v_i)]}
    minus n^-1/2 sum_k Z_mk J(U_k)' grad_theta C(U_i), with J = I^-1 score (the influence used by the design; wterms=True adds the
    rank terms W1, W2 of Genest, Ghoudi and Rivest 1995). Z drawn first from rng as (M, n) standard normals. Returns (S_n, p)."""
    fam = MC.family(fam_name)
    th = np.atleast_1d(np.asarray(theta, np.float64))
    u, v = U[:, 0], U[:, 1]
    n = u.size
    le_u = (u[None, :] <= u[:, None]).astype(np.float64)
    le_v = (v[None, :] <= v[:, None]).astype(np.float64)
    B1 = le_u * le_v
    Cn = B1.mean(axis=1)
    Z = rng.standard_normal((M, n))
    Sn = float(np.sum((Cn - fam.cdf(th, u, v)) ** 2))
    h = 1e-5
    C1 = (fam.cdf(th, u + h, v) - fam.cdf(th, u - h, v)) / (2 * h)
    C2 = (fam.cdf(th, u, v + h) - fam.cdf(th, u, v - h)) / (2 * h)
    D = (B1 - Cn[:, None]) - C1[:, None] * (le_u - le_u.mean(axis=1)[:, None]) - C2[:, None] * (le_v - le_v.mean(axis=1)[:, None])
    G = Z @ D.T / math.sqrt(n)
    p = th.size
    if p:
        ht = 1e-5 * np.maximum(1.0, np.abs(th))
        dC = np.empty((n, p)); S = np.empty((n, p)); Su = np.empty((n, p)); Sv = np.empty((n, p))
        hu = 1e-4
        for k in range(p):
            e = np.zeros(p); e[k] = ht[k]
            dC[:, k] = (fam.cdf(th + e, u, v) - fam.cdf(th - e, u, v)) / (2 * ht[k])
            S[:, k] = (fam.logpdf(th + e, u, v) - fam.logpdf(th - e, u, v)) / (2 * ht[k])
            if wterms:
                Su[:, k] = ((fam.logpdf(th + e, u + hu, v) - fam.logpdf(th - e, u + hu, v))
                            - (fam.logpdf(th + e, u - hu, v) - fam.logpdf(th - e, u - hu, v))) / (4 * ht[k] * hu)
                Sv[:, k] = ((fam.logpdf(th + e, u, v + hu) - fam.logpdf(th - e, u, v + hu))
                            - (fam.logpdf(th + e, u, v - hu) - fam.logpdf(th - e, u, v - hu))) / (4 * ht[k] * hu)
        I = S.T @ S / n
        infl = S
        if wterms:
            infl = S + le_u.T @ Su / n + le_v.T @ Sv / n
            infl = infl - infl.mean(axis=0)
        J = infl @ np.linalg.inv(I)
        G = G - (Z @ J / math.sqrt(n)) @ dC.T
    Snm = (G * G).sum(axis=1) / n
    return Sn, float((np.sum(Snm >= Sn) + 0.5) / (M + 1))


def own_bh_reject(p, q):
    """Own Benjamini-Hochberg step-up over the finite p-values: reject p_(i) for i <= k_max, k_max = max{k: p_(k) <= q k / m}."""
    p = np.asarray(p, np.float64)
    fin = np.flatnonzero(np.isfinite(p))
    rej = np.zeros(p.size, bool)
    if fin.size == 0:
        return rej
    order = fin[np.argsort(p[fin])]
    m = fin.size
    ok = p[order] <= q * np.arange(1, m + 1) / m
    if ok.any():
        rej[order[:np.flatnonzero(ok).max() + 1]] = True
    return rej


# ================================================================================================ tests: declustering and GPD (4.1, 4.4)
def test_decluster_copies_against_definitions():
    """test_id 1. Spec 4.1: decluster_for_marginals (runs, r = 1, 3, 5; intervals) against the declustering written here from the
    definitions, on 100 random series with ties, NaN runs and exceedances at both ends. Truth: identical peak days, theta to 1e-12."""
    ck = Checks("decluster_copies")
    mism_runs = mism_int = 0
    th_err = 0.0
    for rep in range(100):
        rng = rng_for(1, rep)
        n = int(rng.integers(200, 600))
        x = np.round(rng.gamma(1.0, 1.0, n) * 4) / 4
        for _ in range(int(rng.integers(0, 4))):
            a = int(rng.integers(0, n - 10))
            x[a:a + int(rng.integers(1, 8))] = np.nan
        x[0] = x[-1] = 9.0
        u = float(np.nanquantile(x, rng.choice([0.7, 0.85, 0.95])))
        for r in (1, 3, 5):
            pk = MC.decluster_for_marginals(x, u, "runs", r)
            ref = ref_runs_peaks(x, u, r)
            if not (np.array_equal(pk.days, ref) and pk.n == ref.size and np.array_equal(pk.values, x[ref])):
                mism_runs += 1
        pk = MC.decluster_for_marginals(x, u, "intervals")
        ref, th = ref_intervals_peaks(x, u)
        if not np.array_equal(pk.days, ref):
            mism_int += 1
        th_err = max(th_err, abs(pk.theta - th) if np.isfinite(th) else 0.0)
    ck("runs peaks equal the definition (300 cases)", 0, mism_runs, mism_runs == 0)
    ck("intervals peaks equal the definition (100 cases)", 0, mism_int, mism_int == 0)
    ck("intervals theta equals the definition", 0.0, "%.1e" % th_err, th_err < 1e-12, 1e-12)
    try:
        MC.decluster_for_marginals(np.ones(10), 0.5, "efolding")
        raised = False
    except ValueError:
        raised = True
    ck("unknown declustering method refused", True, raised, raised)
    ck.done()


def test_gpd_functions_against_scipy():
    """test_id 2. Spec 4.4: gpd_cdf, gpd_survival, gpd_quantile, gpd_return_level against scipy.stats.genpareto (u = 2, sigma = 1.5;
    xi = -0.3, 1e-12, 0, 0.25), including values below u and beyond the upper endpoint. Truth: scipy to 1e-12; lam T S(x_T) = 1."""
    ck = Checks("gpd_functions")
    u, s = 2.0, 1.5
    x = np.linspace(0.5, 14.0, 55)
    p = np.r_[0.0, np.linspace(0.05, 0.95, 19), 0.99, 0.999]
    for xi in (-0.3, 1e-12, 0.0, 0.25):
        F = np.where(x < u, 0.0, stats.genpareto.cdf(x - u, xi, scale=s))
        e1 = np.max(np.abs(MC.gpd_cdf(x, u, s, xi) - F))
        e2 = np.max(np.abs(MC.gpd_survival(x, u, s, xi) - (1.0 - F)))
        e3 = np.max(np.abs(MC.gpd_quantile(p, u, s, xi) - (u + stats.genpareto.ppf(p, xi, scale=s))))
        lam = 5.0
        T = np.array([0.5, 1.0, 2.0, 10.0, 50.0])
        rl = np.array([MC.gpd_return_level(u, s, xi, lam, t) for t in T])
        e4 = np.max(np.abs(rl - own_return_level(u, s, xi, lam, T)))
        e5 = np.max(np.abs(lam * T * stats.genpareto.sf(rl - u, xi, scale=s) - 1.0))
        ck("xi %g cdf against scipy" % xi, 0, "%.1e" % e1, e1 < 1e-12, 1e-12)
        ck("xi %g survival against scipy" % xi, 0, "%.1e" % e2, e2 < 1e-12, 1e-12)
        # below |xi| = 1e-9 the module uses the exponential limit; the xi = 1e-12 law differs from it by about xi sigma L^2 / 2
        # (L = log(lam T) or -log(1 - p), up to 7 here), so the tolerance there is 1e-9 (tester correction after the first run)
        tq = 1e-9 if 0 < abs(xi) < 1e-9 else 1e-11
        ck("xi %g quantile against scipy" % xi, 0, "%.1e" % e3, e3 < tq, tq)
        ck("xi %g return level against scipy isf" % xi, 0, "%.1e" % e4, e4 < tq, tq)
        ck("xi %g lam T S(x_T) = 1" % xi, 0, "%.1e" % e5, e5 < tq, tq)
    ck.done()


def test_gpd_likelihood_gradient_hessian():
    """test_id 3. Spec 4.4 (script 75 kernels): gpd_nll and gpd_terms against the scipy likelihood, the analytic gradient and Hessian
    against Richardson numerical derivatives of the scipy likelihood, the series branch at xi = 5e-7 and 0, and inf outside the
    support. Truth: relative 1e-9 (likelihood), 1e-5 (derivatives)."""
    ck = Checks("gpd_likelihood")
    y = np.ascontiguousarray(stats.genpareto.rvs(0.2, scale=1.3, size=150, random_state=rng_for(3)))
    f = lambda q: own_gpd_nll(q[0], q[1], y)  # noqa: E731
    # the negative-shape point uses sigma = 0.4 max(y), so the upper endpoint 2 max(y) lies inside the support (tester correction)
    for ls, xi in ((math.log(1.3), 0.2), (math.log(0.4 * float(y.max())), -0.2), (math.log(1.1), 5e-7), (math.log(1.1), 0.0),
                   (math.log(2.0), 0.6)):
        tr = own_gpd_nll(ls, xi, y)
        og = float(own_nll_grid(ls, xi, y)[0])
        ck("own vectorised nll equals scipy (%.3f, %g)" % (ls, xi), r4(tr), r4(og), abs(og / tr - 1) < 1e-9, 1e-9)
        m1 = MC.gpd_nll(ls, xi, y)
        nll, g0, g1, h00, h01, h11 = MC.gpd_terms(ls, xi, y, 0)
        ck("nll (%.3f, %g) against scipy" % (ls, xi), r4(tr), r4(m1), abs(m1 / tr - 1) < 1e-9, 1e-9)
        ck("gpd_terms nll equals gpd_nll (%.3f, %g)" % (ls, xi), r4(m1), r4(nll), abs(nll / m1 - 1) < 1e-12, 1e-12)
        gn = num_grad(f, [ls, xi])
        Hn = num_hess(f, [ls, xi])
        eg = np.max(np.abs(np.array([g0, g1]) - gn) / np.maximum(1.0, np.abs(gn)))
        eh = np.max(np.abs(np.array([[h00, h01], [h01, h11]]) - Hn) / np.maximum(1.0, np.abs(Hn)))
        ck("gradient (%.3f, %g) against numerical" % (ls, xi), np.round(gn, 4).tolist(), [r4(g0), r4(g1)], eg < 1e-5, 1e-5)
        ck("Hessian (%.3f, %g) against numerical" % (ls, xi), np.round(Hn, 3).tolist(), "%.1e" % eh, eh < 1e-5, 1e-5)
    ys = np.array([1.0, 5.0, 9.0])
    m_bad = MC.gpd_nll(0.0, -0.5, ys)
    t_bad = MC.gpd_terms(0.0, -0.5, ys, 0)[0]
    ck("outside the support (1 - 0.5 y <= 0) gives inf", "inf", (m_bad, t_bad), np.isinf(m_bad) and np.isinf(t_bad))
    ck.done()


def test_gpd_mle_against_own_optimiser():
    """test_id 4. Spec 4.4: gpd_fit_mle (damped Newton) against an own Nelder-Mead maximum of the scipy likelihood on 18 samples
    (xi = -0.3, 0, 0.3; n = 50, 200; 3 each); observed information against the numerical Hessian; aic = 4 - 2 loglik.
    Truth: module nll not above the own optimum by more than 1e-7; parameters within 1e-4; information within relative 1e-5."""
    ck = Checks("gpd_mle")
    worst_nll = worst_par = worst_info = 0.0
    n_conv = n_all = 0
    for k, (xi, n) in enumerate([(a, b) for a in (-0.3, 0.0, 0.3) for b in (50, 200)]):
        for rep in range(3):
            y = stats.genpareto.rvs(xi, scale=1.0, size=n, random_state=rng_for(4, k, rep))
            fit = MC.gpd_fit_mle(y)
            (ls_o, xi_o), nll_o = own_gpd_mle(y)
            n_all += 1
            n_conv += fit.converged
            worst_nll = max(worst_nll, (-fit.loglik) - nll_o)
            worst_par = max(worst_par, abs(math.log(fit.sigma) - ls_o), abs(fit.xi - xi_o))
            Hn = num_hess(lambda q: own_gpd_nll(q[0], q[1], y), [math.log(fit.sigma), fit.xi], h=1e-4)
            worst_info = max(worst_info, float(np.max(np.abs(fit.info - Hn) / np.maximum(1.0, np.abs(Hn)))))
            if abs(fit.aic - (4.0 - 2.0 * fit.loglik)) > 1e-12:
                worst_info = np.inf
    ck("converged flags", n_all, n_conv, n_conv == n_all)
    ck("module nll minus own optimum (max)", "<= 1e-7", "%.2e" % worst_nll, worst_nll <= 1e-7, 1e-7)
    ck("parameter difference (log sigma, xi) (max)", "<= 1e-4", "%.2e" % worst_par, worst_par <= 1e-4, 1e-4)
    ck("observed information against numerical Hessian (max rel)", "<= 1e-5", "%.2e" % worst_info, worst_info <= 1e-5, 1e-5)
    ck.done()


def test_gpd_pwm_against_lmoments():
    """test_id 5. Spec 4.4 (Hosking and Wallis 1987): gpd_fit_pwm against the GPD L-moment estimators written here, xi = 2 - l1/l2,
    sigma = l1 (l1/l2 - 1) with unbiased sample L-moments; its loglik against the scipy likelihood. Truth: 1e-12 relative."""
    ck = Checks("gpd_pwm")
    worst = 0.0
    for k, xi in enumerate((-0.3, 0.0, 0.2, 0.45)):
        y = np.sort(stats.genpareto.rvs(xi, scale=2.0, size=137, random_state=rng_for(5, k)))
        n = y.size
        b0 = y.mean()
        b1 = np.sum(np.arange(n) / (n - 1.0) * y) / n
        l1, l2 = b0, 2 * b1 - b0
        xi_t = 2.0 - l1 / l2
        s_t = l1 * (l1 / l2 - 1.0)
        fit = MC.gpd_fit_pwm(y)
        worst = max(worst, abs(fit.xi - xi_t), abs(fit.sigma / s_t - 1.0))
        ll = -own_gpd_nll(math.log(fit.sigma), fit.xi, y)
        ok_ll = (not np.isfinite(ll) and not np.isfinite(fit.loglik)) or abs(fit.loglik - ll) < 1e-8 * max(1.0, abs(ll))
        ck("xi %g loglik of the PWM fit against scipy" % xi, r4(ll), r4(fit.loglik), ok_ll, 1e-8)
        ck("xi %g method and flag" % xi, ("pwm", True), (fit.method, fit.converged), fit.method == "pwm" and fit.converged)
    ck("PWM estimates equal the L-moment estimators (max)", 0, "%.1e" % worst, worst < 1e-12, 1e-12)
    ck.done()


def test_gpd_recovery_and_profile_coverage_design1():
    """test_id 6. Design test 1: sigma = 1, xi in {-0.2, 0, 0.3}, n = 200. MLE and PWM medians over 500 replicates: MLE within 5 % of
    sigma and 0.03 of xi, PWM within 10 % of sigma and 0.05 of xi (the design writes 10 %; 0.05 is the stated xi tolerance).
    Profile-interval coverage of x_T at T = 10, lam = 5 (x_T = (50^xi - 1)/xi) over 1,000 replicates per xi (the design's 500 would
    make +-0.02 only 2 standard errors): truth 0.95, tolerance max(0.02, 3 se) per xi and 0.02 pooled (3,000 intervals, 5 se)."""
    ck = Checks("gpd_recovery_design1")
    nmed, ncov = reps(500, 100), reps(1000, 150)
    cov_all = []
    for k, xi in enumerate((-0.2, 0.0, 0.3)):
        sm, xm, sp, xp, cov = [], [], [], [], []
        xT = math.log(50.0) if xi == 0 else (50.0 ** xi - 1.0) / xi
        for rep in range(max(nmed, ncov)):
            y = stats.genpareto.rvs(xi, scale=1.0, size=200, random_state=rng_for(6, k, rep))
            if rep < nmed:
                f = MC.gpd_fit_mle(y)
                g = MC.gpd_fit_pwm(y)
                sm.append(f.sigma); xm.append(f.xi); sp.append(g.sigma); xp.append(g.xi)
            if rep < ncov:
                lo, hi = MC.profile_interval_return_level(y, 0.0, 5.0, 10.0)
                cov.append(lo <= xT <= hi)
        ms, mx, ps, px = np.median(sm), np.median(xm), np.median(sp), np.median(xp)
        ck("xi %g MLE median sigma" % xi, 1.0, r4(ms), abs(ms - 1.0) <= 0.05, 0.05)
        ck("xi %g MLE median xi" % xi, xi, r4(mx), abs(mx - xi) <= 0.03, 0.03)
        ck("xi %g PWM median sigma" % xi, 1.0, r4(ps), abs(ps - 1.0) <= 0.10, 0.10)
        ck("xi %g PWM median xi" % xi, xi, r4(px), abs(px - xi) <= 0.05, 0.05)
        c = float(np.mean(cov))
        tol = max(0.02, 3 * se_binom(0.95, len(cov)))
        ck("xi %g profile coverage T = 10 (%d intervals)" % (xi, len(cov)), 0.95, r4(c), abs(c - 0.95) <= tol, r4(tol))
        cov_all += cov
    c = float(np.mean(cov_all))
    tol = max(0.02, 3 * se_binom(0.95, len(cov_all)))
    ck("pooled profile coverage (%d intervals)" % len(cov_all), 0.95, r4(c), abs(c - 0.95) <= tol, r4(tol))
    ck.done()


def test_gpd_fit_fallback_triggers():
    """test_id 7. Design open definition (PWM fallback): fewer than 10 exceedances -> PWM with the reason; exactly 10 -> no count
    fallback; a GPD sample with xi = -1.5 (no regular maximum, Newton at the floor -0.95) -> not converged and PWM with an mle reason."""
    ck = Checks("gpd_fallback")
    y9 = stats.genpareto.rvs(0.1, size=9, random_state=rng_for(7, 0))
    f9 = MC.gpd_fit(y9)
    ck("9 exceedances: PWM with the count reason", ("pwm", "fewer than 10 exceedances"), (f9.method, f9.fallback_reason),
       f9.method == "pwm" and f9.fallback_reason == "fewer than 10 exceedances")
    y10 = stats.expon.rvs(size=10, random_state=rng_for(7, 1))
    f10 = MC.gpd_fit(y10)
    ck("10 exceedances: no count fallback", "reason not 'fewer than'", f10.fallback_reason, not f10.fallback_reason.startswith("fewer"))
    yb = stats.genpareto.rvs(-1.5, scale=1.0, size=200, random_state=rng_for(7, 2))
    fm = MC.gpd_fit_mle(yb)
    fb = MC.gpd_fit(yb)
    ck("xi = -1.5 sample: MLE not converged", False, fm.converged, not fm.converged)
    ck("xi = -1.5 sample: PWM fallback with an mle reason", ("pwm", "mle: ..."), (fb.method, fb.fallback_reason),
       fb.method == "pwm" and fb.fallback_reason.startswith("mle:"))
    ck.done()


def test_profile_interval_against_own_profile():
    """test_id 8. Spec 4.4, D12: profile_interval_return_level against the own profile likelihood (491-point xi grid, own likelihood,
    own root finding) on four samples, and NaN when lam T <= 1. Truth: bounds within 2e-3 of the point excess; the own deviance at the
    module's bounds within 5e-3 of the chi-square(1, 0.95)/2 cut."""
    ck = Checks("profile_interval")
    cases = ((0.1, 150, 4.0, 10.0), (-0.2, 120, 6.0, 50.0), (0.3, 80, 2.0, 2.0), (0.0, 200, 5.0, 1.0))
    for k, (xi, n, lam, T) in enumerate(cases):
        y = stats.genpareto.rvs(xi, scale=1.0, size=n, random_state=rng_for(8, k))
        u = 3.0
        lo_m, hi_m = MC.profile_interval_return_level(y, u, lam, T)
        lo_o, hi_o, xhat, D = own_profile_interval(y, u, lam, T)
        ex = xhat - u
        ok_lo = abs(lo_m - lo_o) <= 2e-3 * ex
        ok_hi = (np.isinf(hi_m) and np.isinf(hi_o)) or abs(hi_m - hi_o) <= 2e-3 * ex
        ck("case %d lower bound" % k, r4(lo_o), r4(lo_m), ok_lo, "2e-3 x excess")
        ck("case %d upper bound" % k, r4(hi_o), r4(hi_m), ok_hi, "2e-3 x excess")
        d_lo = D(lo_m)
        d_hi = D(hi_m) if np.isfinite(hi_m) else 0.0
        ck("case %d own deviance at the module bounds" % k, 0.0, (r4(d_lo), r4(d_hi)), abs(d_lo) < 5e-3 and abs(d_hi) < 5e-3, 5e-3)
    y = stats.genpareto.rvs(0.1, size=100, random_state=rng_for(8, 9))
    lo, hi = MC.profile_interval_return_level(y, 0.0, 0.5, 2.0)
    ck("lam T = 1 gives NaN", "(nan, nan)", (lo, hi), np.isnan(lo) and np.isnan(hi))
    ck.done()


def test_event_levels_and_fixed_threshold_model():
    """test_id 9. Spec 4.4 and 4.6: marginal_model_at on a daily series of isolated Poisson-GPD exceedances (43 water years, 5 per
    year, xi = 0.15, u = 0): clusters, rate, GPD fit, return levels and event levels against formulas written here; the return period
    of the 1-year and 2-year event levels equals 1 and 2 years. The spec 4.4 wording "x_T at lam T = 1 and 2" would give x_T = u at
    lam T = 1; the module returns T = 1 and 2 years (lamT_1, lamT_2 beside), which the test records as the documented reading."""
    ck = Checks("event_levels")
    rng = rng_for(9)
    ny = 43
    x = np.zeros(365 * ny)
    for yv in range(ny):
        k = min(int(rng.poisson(5.0)), 91)
        slots = rng.choice(91, size=k, replace=False)
        x[yv * 365 + 4 * slots] = stats.genpareto.rvs(0.15, scale=1.0, size=k, random_state=rng) + 1e-9
    npos = int(np.sum(x > 0))
    mm = MC.marginal_model_at(x, ny, "runs", 0.0)
    ck("clusters equal the exceedance count", npos, mm.n_clusters, mm.n_clusters == npos)
    ck("rate = clusters / water years", r4(npos / ny), r4(mm.lam), abs(mm.lam - npos / ny) < 1e-12)
    fit = MC.gpd_fit(x[x > 0])
    ck("GPD fit equals gpd_fit of the excesses", (r4(fit.sigma), r4(fit.xi)), (r4(mm.sigma), r4(mm.xi)),
       abs(fit.sigma - mm.sigma) < 1e-12 and abs(fit.xi - mm.xi) < 1e-12)
    s, xi, lam = mm.sigma, mm.xi, mm.lam
    for T in (1.0, 2.0, 10.0, 50.0):
        tr = s / xi * ((lam * T) ** xi - 1.0)
        ck("return level T = %g" % T, r4(tr), r4(mm.return_levels[T]), abs(mm.return_levels[T] - tr) < 1e-10)
        lo, hi = mm.profile[T]
        ck("profile interval T = %g contains the point level" % T, True, (r4(lo), r4(hi)), lo < tr < hi)
    ev = MC.event_levels(mm.fit, lam)
    ck("event 1yr = x_T at T = 1 year", r4(s / xi * (lam ** xi - 1)), r4(ev["1yr"]), abs(ev["1yr"] - s / xi * (lam ** xi - 1)) < 1e-10)
    ck("event 2yr = x_T at T = 2 years", r4(s / xi * ((2 * lam) ** xi - 1)), r4(ev["2yr"]),
       abs(ev["2yr"] - s / xi * ((2 * lam) ** xi - 1)) < 1e-10)
    ck("literal lam T = 1 reading equals the threshold", 0.0, ev["lamT_1"], abs(ev["lamT_1"]) < 1e-12)
    ck("literal lam T = 2 reading", r4(s / xi * (2 ** xi - 1)), r4(ev["lamT_2"]), abs(ev["lamT_2"] - s / xi * (2 ** xi - 1)) < 1e-10)
    rp = (float(mm.return_period(ev["1yr"])), float(mm.return_period(ev["2yr"])))
    ck("return period of the event levels", (1.0, 2.0), (r4(rp[0]), r4(rp[1])), abs(rp[0] - 1) < 1e-9 and abs(rp[1] - 2) < 1e-9)
    xs = np.array([0.5, 2.0, 7.0])
    ck("MarginalModel cdf against scipy", "genpareto", "match",
       np.allclose(mm.cdf(xs), stats.genpareto.cdf(xs, xi, scale=s), atol=1e-12))
    ck("floor flag = clusters >= water years", npos >= ny, mm.floor_final_ok, mm.floor_final_ok == (npos >= ny))
    ck.done()


# ================================================================================================ tests: CV threshold selection and score test (4.1)
def _common_Z(test_id, rep, nsim, sub=1):
    return np.ascontiguousarray(np.broadcast_to(rng_for(test_id, rep, sub).standard_normal((nsim, 2)), (MC.CV_PROBS.size, nsim, 2)))


def test_cv_kernel_against_independent_reference():
    """test_id 10. Spec 4.1, 4.4 (design open definition cv_score as implemented, Northrop et al. 2017): cv_threshold_scores (numba
    kernel) against the own numpy implementation ref_cv_scores with the same draws, for common and candidate-specific draws, on
    spliced series (sigma = 0.30); the validation peaks equal the isolated exceedances; the rng path is reproducible and uses one
    (nsim, 2) draw shared by the 20 candidates. Truth: scores within 0.02 (scores of order 10^3; own MLE differs by about 1e-6), same
    argmax, byte-identical repeats."""
    ck = Checks("cv_kernel")
    nsim = reps(1000, 300)
    for rep in range(reps(2, 1)):
        x, ustar, sg, ratio = splice_series(rng_for(10, rep), sigma=0.30)
        us = np.quantile(x, MC.CV_PROBS)
        pk = MC.decluster_for_marginals(x, us[0], "runs", 3)
        peaks = np.sort(pk.values)
        iso = np.sort(x[x > us[0]])
        ck("rep %d validation peaks = isolated exceedances" % rep, iso.size, peaks.size, np.array_equal(peaks, iso))
        for label, Z in (("common", _common_Z(10, rep, nsim)), ("candidate-specific", rng_for(10, rep, 2).standard_normal((20, nsim, 2)))):
            sm = MC.cv_threshold_scores(peaks, MC.CV_PROBS, nsim, None, thresholds=us, Z=Z)
            so = ref_cv_scores(peaks, us, Z)
            d = float(np.nanmax(np.abs(sm - so)))
            ck("rep %d %s draws: scores equal the reference" % (rep, label), "max diff 0", "%.2e" % d, d <= 0.02, 0.02)
            ck("rep %d %s draws: same argmax" % (rep, label), int(np.nanargmax(so)), int(np.nanargmax(sm)),
               int(np.nanargmax(so)) == int(np.nanargmax(sm)))
        s1 = MC.cv_threshold_scores(peaks, MC.CV_PROBS, nsim, rng_for(10, rep, 3), thresholds=us)
        s2 = MC.cv_threshold_scores(peaks, MC.CV_PROBS, nsim, rng_for(10, rep, 3), thresholds=us)
        s3 = MC.cv_threshold_scores(peaks, MC.CV_PROBS, nsim, None, thresholds=us, Z=_common_Z(10, rep, nsim, sub=3))
        ck("rep %d same seed, identical scores" % rep, True, bool(np.array_equal(s1, s2, equal_nan=True)), np.array_equal(s1, s2, equal_nan=True))
        ck("rep %d rng path = one (nsim, 2) draw common to all candidates" % rep, True, bool(np.array_equal(s1, s3, equal_nan=True)),
           np.array_equal(s1, s3, equal_nan=True))
    ck.done()


def test_cv_scale_equivariance_and_design_literal_form():
    """test_id 11. Spec 4.1: a threshold choice must not depend on the unit of the data. Truth (analytic): under x -> k x every CV
    score of the implemented definition shifts by the same -n_v log k (n_v = peaks above the validation threshold), so the choice is
    unchanged; the design's first-written form (own implementation) shifts by -n_c log k, which depends on the candidate, so its
    choice changes with the unit (this is the reason for the recorded deviation OPEN_DEFAULTS["cv_score"])."""
    ck = Checks("cv_scale")
    nsim = reps(1000, 300)
    x, ustar, sg, ratio = splice_series(rng_for(11), sigma=0.30)
    us = np.quantile(x, MC.CV_PROBS)
    peaks = np.sort(x[x > us[0]])
    Z = _common_Z(11, 0, nsim)
    s1 = MC.cv_threshold_scores(peaks, MC.CV_PROBS, nsim, None, thresholds=us, Z=Z)
    n_v = int(np.sum(peaks > us[-1]))
    for k in (1e-3, 1e3):
        sk = MC.cv_threshold_scores(peaks * k, MC.CV_PROBS, nsim, None, thresholds=us * k, Z=Z)
        shift = -n_v * math.log(k)
        spread = float(np.nanmax(np.abs((sk - s1) - shift)))
        ck("unit x %g: every score shifts by -n_v log k" % k, r4(shift), "max dev %.2e" % spread, spread <= 1e-6 * np.nanmax(np.abs(s1)),
           "1e-6 relative")
        ck("unit x %g: same choice" % k, int(np.nanargmax(s1)), int(np.nanargmax(sk)), int(np.nanargmax(s1)) == int(np.nanargmax(sk)))
    l1 = ref_cv_scores(peaks, us, Z, literal=True)
    la = ref_cv_scores(peaks * 1e-3, us * 1e-3, Z, literal=True)
    lb = ref_cv_scores(peaks * 1e3, us * 1e3, Z, literal=True)
    n_c = np.array([np.sum(peaks > u) for u in us], np.float64)
    dev = float(np.nanmax(np.abs((la - l1) + n_c * math.log(1e-3))))
    ck("design literal form shifts by -n_c log k", 0, "%.2e" % dev, dev <= 1e-6 * np.nanmax(np.abs(l1)), "1e-6 relative")
    ck("design literal form: choice changes with the unit (x0.001, x1, x1000)", "not all equal",
       (int(np.nanargmax(la)), int(np.nanargmax(l1)), int(np.nanargmax(lb))), int(np.nanargmax(la)) != int(np.nanargmax(lb)))
    ck.done()


def test_select_threshold_rules():
    """test_id 12. Spec 4.1, D17, design 5: select_threshold with the score function replaced by a hand-made vector (restored after):
    the admissible candidates are those with a finite score and at least n_wy validation peaks above them (floor of one cluster per
    water year); the largest admissible score wins; ties go to the lower candidate; without an admissible candidate the lowest
    candidate is returned with floor_ok False. The script 75 threshold proxy (thresholds None) against its formula."""
    ck = Checks("select_threshold")
    probs = MC.CV_PROBS
    peaks = np.arange(1.0, 101.0)
    us = np.r_[0.5, 10.5, 20.5, 30.5, 40.5, np.linspace(90.5, 99.5, 15)]
    stub = np.r_[np.nan, 5.0, 7.0, 7.0, 3.0, np.full(15, 9.0)]
    n_exc = 100 - np.searchsorted(peaks, us, side="right")
    orig = MC.cv_threshold_scores
    try:
        MC.cv_threshold_scores = lambda *a, **k: stub.copy()
        ch = MC.select_threshold(peaks, probs, 43, 10, None, thresholds=us)
        ch0 = MC.select_threshold(peaks, probs, 101, 10, None, thresholds=us)
    finally:
        MC.cv_threshold_scores = orig
    adm = np.isfinite(stub) & (n_exc >= 43)
    ck("admissible mask", adm.astype(int).tolist(), ch.admissible.astype(int).tolist(), np.array_equal(ch.admissible, adm))
    ck("exceedance counts", n_exc.tolist()[:6], ch.n_exc.tolist()[:6], np.array_equal(ch.n_exc, n_exc))
    ck("largest admissible score, tie to the lower candidate", 2, ch.index, ch.index == 2)
    ck("chosen p and u", (probs[2], us[2]), (ch.p, ch.u), ch.p == probs[2] and ch.u == us[2])
    ck("tie count", 1, ch.n_ties, ch.n_ties == 1)
    ck("floor ok and validation count", (True, 100), (ch.floor_ok, ch.n_peaks_validation), ch.floor_ok and ch.n_peaks_validation == 100)
    ck("no admissible candidate: lowest, floor_ok False", (0, False), (ch0.index, ch0.floor_ok), ch0.index == 0 and not ch0.floor_ok)
    xs = np.sort(rng_for(12).gamma(2.0, 1.0, 300))
    q = 1 - (1 - probs[1:]) / (1 - probs[0])
    tr = np.r_[xs[0] - 1e-9, np.quantile(xs, q)]
    got = MC.candidate_thresholds(xs, probs)
    ck("proxy thresholds (quantiles of the peaks at 1 - (1 - p)/(1 - p0))", "formula", "max diff %.1e" % np.max(np.abs(got - tr)),
       np.max(np.abs(got - tr)) < 1e-12)
    ck.done()


def test_cv_recovery_design2():
    """test_id 13. Design test 2 on the spliced generator (splice_series; 43 water years; runs r = 3; 20 candidates; 1,000 draws; the
    generator's tail starts at the 0.95 quantile u*, peaks above u* exactly GPD with xi = 0.2 and 18.25 clusters per water year).
    (a) identifiable splice, sigma = 0.18 (density ratio 3.0 at u*), 150 series: CV choice within two candidates of 0.95 in at least
    80 % (design); floor never violated; generator 1-year and 10-year levels inside the profile intervals at the CV threshold in at
    least 0.95 - 3 se; score test at u* (0.95 candidate set to the tail start) rejecting at 0.05 in at most 0.05 + 3 se; selection
    byte-reproducible. (b) control at the known threshold (marginal_model_at at u*), 150 series: coverage at least 0.95 - 3 se.
    (c) recorded only: density-continuous splice (ratio 1) and ratio 1.81 splice, 60 series each (within-two share, coverage at the
    CV threshold); there the true tail start is not identifiable from the data, so the design criterion is not a truth."""
    ck = Checks("cv_recovery_design2")
    nA, nB, nC = reps(150, 20), reps(150, 20), reps(60, 10)
    idx, floor_bad, cov1, cov10, st_rej, st_n = [], 0, [], [], 0, 0
    ss_rej, ss_n = 0, 0   # score test at the sample 0.95 candidate (recorded)
    # tester correction: the sample 0.95 quantile lies below u* in about half the series, where body peaks across the density
    # jump make H0 false; the asserted check therefore evaluates the test with the 0.95 candidate set to the population u*
    repro = None
    for rep in range(nA):
        x, ustar, sg, ratio = splice_series(rng_for(13, rep), sigma=0.18)
        mm = MC.marginal_model(x, 43, "runs", rng=rng_for(13, rep, 1), T_levels=(1.0, 10.0))
        if rep == 0:
            mm2 = MC.marginal_model(x, 43, "runs", rng=rng_for(13, rep, 1), T_levels=(1.0, 10.0), profile=False, score_test=False)
            repro = bool(np.array_equal(mm.threshold.scores, mm2.threshold.scores, equal_nan=True) and mm.threshold.index == mm2.threshold.index)
        idx.append(mm.threshold.index)
        floor_bad += (not mm.floor_final_ok) or mm.threshold.n_exc[mm.threshold.index] < 43
        for T, store in ((1.0, cov1), (10.0, cov10)):
            lo, hi = mm.profile[T]
            store.append(lo <= splice_level(ustar, sg, T) <= hi)
        pv = mm.score_test["p_values"][10]
        if np.isfinite(pv):
            ss_n += 1
            ss_rej += pv <= 0.05
        xv = x[np.isfinite(x)]
        us_pop = np.quantile(xv, MC.CV_PROBS)
        us_pop[10] = ustar
        pv = MC.score_test_threshold(np.sort(xv[xv > us_pop[0]]), MC.CV_PROBS, thresholds=us_pop)[10]
        if np.isfinite(pv):
            st_n += 1
            st_rej += pv <= 0.05
    idx = np.array(idx)
    w2 = float(np.mean(np.abs(idx - 10) <= 2))
    ck("(a) choices histogram over candidates", "mode at index 10", np.bincount(idx, minlength=20).tolist(), True)
    ck("(a) CV choice within two candidates of 0.95 (%d series)" % nA, ">= 0.80", r4(w2), w2 >= 0.80, "design")
    ck("(a) floor never violated", 0, floor_bad, floor_bad == 0)
    lim = 0.95 - 3 * se_binom(0.95, nA)
    ck("(a) 1-year level inside the interval at the CV threshold", ">= %.3f" % lim, r4(np.mean(cov1)), np.mean(cov1) >= lim, "3 se")
    ck("(a) 10-year level inside the interval at the CV threshold", ">= %.3f" % lim, r4(np.mean(cov10)), np.mean(cov10) >= lim, "3 se")
    rej = st_rej / max(st_n, 1)
    lim_st = 0.05 + 3 * se_binom(0.05, max(st_n, 1))
    ck("(a) score test at u* rejects at 0.05 (%d series)" % st_n, "<= %.3f" % lim_st, r4(rej), rej <= lim_st, "3 se")
    ck("(a) recorded: score test at the sample 0.95 candidate", "not asserted", r4(ss_rej / max(ss_n, 1)), True)
    ck("(a) selection byte-reproducible under the same seed", True, repro, repro)
    c1b, c10b = [], []
    for rep in range(nB):
        x, ustar, sg, ratio = splice_series(rng_for(13, rep, 2), sigma=0.18)
        mm = MC.marginal_model_at(x, 43, "runs", ustar, T_levels=(1.0, 10.0))
        c1b.append(mm.profile[1.0][0] <= splice_level(ustar, sg, 1.0) <= mm.profile[1.0][1])
        c10b.append(mm.profile[10.0][0] <= splice_level(ustar, sg, 10.0) <= mm.profile[10.0][1])
    limB = 0.95 - 3 * se_binom(0.95, nB)
    ck("(b) known threshold: 1-year level coverage", ">= %.3f" % limB, r4(np.mean(c1b)), np.mean(c1b) >= limB, "3 se")
    ck("(b) known threshold: 10-year level coverage", ">= %.3f" % limB, r4(np.mean(c10b)), np.mean(c10b) >= limB, "3 se")
    for label, sgm in (("ratio 1 (density-continuous)", None), ("ratio 1.81", 0.30)):
        ic, cc1, cc10 = [], [], []
        for rep in range(nC):
            x, ustar, sg, ratio = splice_series(rng_for(13, rep, 3 if sgm is None else 4), sigma=sgm)
            mm = MC.marginal_model(x, 43, "runs", rng=rng_for(13, rep, 5), T_levels=(1.0, 10.0), score_test=False)
            ic.append(mm.threshold.index)
            cc1.append(mm.profile[1.0][0] <= splice_level(ustar, sg, 1.0) <= mm.profile[1.0][1])
            cc10.append(mm.profile[10.0][0] <= splice_level(ustar, sg, 10.0) <= mm.profile[10.0][1])
        ic = np.array(ic)
        ck("(c) recorded, %s: within two / coverage 1yr / 10yr" % label, "not asserted",
           (r4(np.mean(np.abs(ic - 10) <= 2)), r4(np.mean(cc1)), r4(np.mean(cc10)), np.bincount(ic, minlength=20).tolist()), True)
    ck.done()


def test_score_test_piecewise_likelihood():
    """test_id 14. Northrop and Coleman (2014) model of score_test_threshold: the piecewise-constant-shape GPD with a continuous scale.
    Truth: with equal shapes its likelihood equals the plain GPD likelihood above the first breakpoint; with unequal shapes it equals
    the own scipy piecewise density; the density integrates to 1 (adaptive quadrature)."""
    ck = Checks("score_piecewise")
    y = np.sort(3.0 + stats.genpareto.rvs(0.15, scale=1.2, size=300, random_state=rng_for(14)))
    b = np.array([3.0, 3.8, 4.9, 6.5])
    piece = np.searchsorted(b, y, side="right") - 1
    th_eq = np.r_[math.log(1.2), np.full(4, 0.15)]
    m = MC._piecewise_nll(th_eq, y, b, piece)
    t = MC.gpd_nll(math.log(1.2), 0.15, y - 3.0)
    ck("equal shapes: plain GPD likelihood", r4(t), r4(m), abs(m / t - 1) < 1e-10, 1e-10)
    th_un = np.r_[math.log(1.2), 0.1, -0.2, 0.35, 0.05]
    m2 = MC._piecewise_nll(th_un, y, b, piece)
    t2 = -float(np.sum(pw_logf(th_un, y, b)))
    ck("unequal shapes: own piecewise density", r4(t2), r4(m2), abs(m2 / t2 - 1) < 1e-10, 1e-10)
    dens = lambda z: float(np.exp(pw_logf(th_un, np.array([z]), b))[0])  # noqa: E731
    mass = sum(integrate.quad(dens, b[j], b[j + 1], epsabs=1e-12, limit=200)[0] for j in range(3))
    mass += integrate.quad(dens, b[3], np.inf, epsabs=1e-12, limit=400)[0]
    ck("piecewise density integrates to 1", 1.0, "%.10f" % mass, abs(mass - 1.0) < 1e-7, 1e-7)
    ck.done()


def test_score_test_definition_and_size_design3():
    """test_id 15. Design test 3 and the definition of score_test_threshold (Northrop and Coleman 2014). Samples of n = 300 GPD peaks
    (xi = 0.1), candidate thresholds by the proxy rule, the test at the lowest candidate (the population is exactly GPD, H0 true).
    Definition: module p against the own expected-information statistic on 10 samples, within 0.01 (Northrop and Coleman 2014; the
    module's documented choice since the review fix of 11 September 2026. Before that fix this check took the observed-information
    statistic as its truth because the module documented that choice; the observed-information difference is now recorded only;
    copy of the file before this correction: code/_prev/p2lib_tests_test_marginals_copulas_pre_expectedinfo_2026-09-11.py).
    Size (design): rejection at 0.05 over 400 samples, truth 0.05 +- 3 se. Reference: the same statistic with the expected information
    of Northrop and Coleman (2014), 200 samples, truth 0.05 +- 3 se (asserted as the check of the tester's own truth)."""
    ck = Checks("score_test_design3")
    probs = MC.CV_PROBS
    worst = worst_obs = 0.0
    for rep in range(reps(10, 3)):
        y = stats.genpareto.rvs(0.1, scale=1.0, size=300, random_state=rng_for(15, rep))
        us = MC.candidate_thresholds(y, probs)
        pm = MC.score_test_threshold(y, probs)[0]
        po, pe, df = ref_score_statistics(y, us, 0)
        worst = max(worst, abs(pm - pe))
        worst_obs = max(worst_obs, abs(pm - po))
    ck("module p = own expected-information p (max diff)", 0, "%.2e" % worst, worst <= 0.01, 0.01)
    ck("recorded: module p against own observed-information p (max diff)", "not asserted", "%.2e" % worst_obs, True)
    nS, nR = reps(400, 60), reps(200, 30)
    pm_all, pe_all = [], []
    for rep in range(nS):
        y = stats.genpareto.rvs(0.1, scale=1.0, size=300, random_state=rng_for(15, rep, 1))
        pm_all.append(MC.score_test_threshold(y, probs)[0])
        if rep < nR:
            us = MC.candidate_thresholds(y, probs)
            pe_all.append(ref_score_statistics(y, us, 0)[1])
    rm = float(np.mean(np.array(pm_all) <= 0.05))
    re = float(np.mean(np.array(pe_all) <= 0.05))
    tm, tr = 3 * se_binom(0.05, nS), 3 * se_binom(0.05, nR)
    ck("module size at 0.05, lowest candidate (%d samples)" % nS, "0.05 +- %.3f" % tm, r4(rm), abs(rm - 0.05) <= tm, "3 se")
    ck("reference with expected information, size (%d samples)" % nR, "0.05 +- %.3f" % tr, r4(re), abs(re - 0.05) <= tr, "3 se")
    ck.done()


# ================================================================================================ incident regression: v1.3 zero-division guard
FIXTURE_CV_DEGENERATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "cv_degenerate_b448_mouth39_sub156_v1.npz")
MC_PREV_ZERODIV = os.path.join(_CODE, "_prev", "p2lib_marginals_copulas_pre_zerodivguard_2026-09-26.py")
_MC_PREV = {}


def _mc_prev():
    """The v1.2 module (code/_prev copy made before the zero-division guard of 26 September 2026), imported once under its own name
    and never edited: the old code whose results the guard must leave unchanged. Its import line goes to the module log like any
    import of marginals_copulas."""
    if "mod" not in _MC_PREV:
        import importlib.util
        spec = importlib.util.spec_from_file_location("p2lib_marginals_copulas_pre_zerodivguard_2026_09_26", MC_PREV_ZERODIV)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _MC_PREV["mod"] = mod
        _log("info: v1.2 reference module loaded from %s (%s)" % (MC_PREV_ZERODIV, mod.__version__[:24]))
    return _MC_PREV["mod"]


class _FixedNormals:
    """Stand-in for a Generator whose standard_normal returns a fixed (nsim, 2) array: the common CV draws of select_threshold and
    marginal_model, so that a chosen draw can be set to an underflowing value."""

    def __init__(self, Z1):
        self.Z1 = np.ascontiguousarray(Z1, np.float64)

    def standard_normal(self, size):
        assert tuple(size) == self.Z1.shape, "unexpected draw shape %s" % (size,)
        return self.Z1.copy()


def _kernel_run(mod, xs, starts, us, Z, min_exc):
    """(out, n_valid, flag or None, exception or None) of mod._cv_scores_v4 (numba); out and n_valid start at -999 and -1, so the
    candidates finished before a raise are visible."""
    out = np.full(us.size, -999.0)
    nv = np.full(us.size, -1, np.int64)
    try:
        flag = mod._cv_scores_v4(xs, starts, us, Z, out, nv, int(min_exc))
        return out, nv, flag, None
    except ZeroDivisionError as exc:
        return out, nv, None, exc


def _kernel_run_py(mod, xs, starts, us, Z, min_exc, divide="ignore"):
    """The same as _kernel_run with _cv_scores_v4 and its nested kernels gpd_terms, gpd_mle_newton and _loo_inner_v4 run as plain
    Python (their py_func; the module attributes are restored afterwards). Numpy scalar arithmetic: under divide="ignore" a division
    by zero gives inf where numba raised; divide="raise" turns it into FloatingPointError at its source line."""
    names = ("gpd_terms", "gpd_mle_newton", "_loo_inner_v4")
    saved = {k: getattr(mod, k) for k in names}
    out = np.full(us.size, -999.0)
    nv = np.full(us.size, -1, np.int64)
    try:
        for k in names:
            setattr(mod, k, saved[k].py_func)
        with np.errstate(divide=divide, invalid="ignore", over="ignore", under="ignore"):
            try:
                mod._cv_scores_v4.py_func(xs, starts, us, Z, out, nv, int(min_exc))
                exc = None
            except (FloatingPointError, ZeroDivisionError) as e:
                exc = e
    finally:
        for k in names:
            setattr(mod, k, saved[k])
    return out, nv, exc


def _bits_equal(a, b):
    a = np.ascontiguousarray(a)
    b = np.ascontiguousarray(b)
    if a.dtype.kind == "f":
        return a.shape == b.shape and bool(np.array_equal(a.view(np.uint64), b.view(np.uint64)))
    return bool(np.array_equal(a, b))


def test_cv_kernel_degenerate_candidate_regression():
    """test_id 46. Incident regression of the real P3 run of 25 September 2026 (stopped 26 September 2026, 04:53, ZeroDivisionError in
    _cv_scores_v4) and of the v1.3 guard of marginals_copulas (G1 to G3, OPEN_DEFAULTS["cv_degenerate"]). Input: the fixture
    fixtures/cv_degenerate_b448_mouth39_sub156_v1.npz, the kernel inputs dumped from the failing replicate (S00 bootstrap b = 448,
    mouth index 39, Q; 139 cluster peaks, 20 candidates, 1,000 common normal pairs), whose candidate 18 (p = 0.990) drives the Newton
    line search to log sigma = -1022, where exp underflows to 0. Truth = the v1.2 code (the _prev copy, _mc_prev) and the scores the
    real run itself recorded for candidates 0 to 17 before the raise: (a) v1.2 raises on the fixture (numba) after finishing
    candidates 0 to 17; the guarded kernel does not raise, gives candidate 18 score NaN, n_valid 0 and code 1 (Newton), and equals bit
    for bit the real-run scores of candidates 0 to 17 and the v1.2 kernel run with starts[18] = n_all (its own exclusion branch) for
    every other candidate; (b) the same comparison in plain Python (py_func of both versions, 250 draws): v1.2 raises
    FloatingPointError under errstate divide raise, and every candidate other than 18 is bit for bit equal; (c) cv_threshold_scores
    reports the excluded candidate, select_threshold ignores it (the argmax rule of the v1.2 emulated scores), gpd_fit_mle on the
    candidate's exceedances returns not converged where v1.2 raised, and gpd_fit falls back to PWM; (d) draw guard: a draw
    Z[0, 0] = -1e6 makes s = exp(dls) = 0 for every candidate; v1.2 raises, the guarded kernel excludes every candidate with code 2,
    select_threshold takes its existing fallback (lowest candidate, floor_ok False) and marginal_model fits there exactly as
    marginal_model_at; (e) on three regular spliced series the guarded and the v1.2 kernels agree bit for bit (codes all 0)."""
    ck = Checks("cv_degenerate_guard")
    OLD = _mc_prev()
    ck("reference module is v1.2 and module is v1.3", ("v1.2", "v1.3"), (OLD.__version__[18:22], MC.__version__[18:22]),
       OLD.__version__.startswith("marginals_copulas v1.2") and MC.__version__.startswith("marginals_copulas v1.3"))
    with np.load(FIXTURE_CV_DEGENERATE, allow_pickle=False) as fz:
        f = {k: fz[k] for k in fz.files}
    xs, starts, us, me = f["xs"], f["starts"], f["us"], int(f["min_exc"])
    cdeg = int(f["degenerate_candidate"])
    Z = np.ascontiguousarray(np.broadcast_to(f["z_common"], (us.size,) + f["z_common"].shape))
    keep = np.arange(us.size) != cdeg
    # (a) numba kernels on the fixture
    o_old, n_old, _, e_old = _kernel_run(OLD, xs, starts, us, Z, me)
    fin = np.flatnonzero(n_old != -1).tolist()
    ck("v1.2 kernel raises ZeroDivisionError on the fixture", "ZeroDivisionError", type(e_old).__name__, isinstance(e_old, ZeroDivisionError))
    ck("v1.2 finished candidates 0 to 17 before the raise", list(range(cdeg)), fin, fin == list(range(cdeg)))
    o_new, n_new, flag, e_new = _kernel_run(MC, xs, starts, us, Z, me)
    ck("guarded kernel: no exception", None, e_new, e_new is None)
    fl = np.asarray(flag).tolist() if flag is not None else None
    fl_truth = [MC.CV_DEGENERATE_NEWTON if c == cdeg else 0 for c in range(us.size)]
    ck("candidate 18 excluded: score NaN, n_valid 0", ("nan", 0), (o_new[cdeg], int(n_new[cdeg])), np.isnan(o_new[cdeg]) and n_new[cdeg] == 0)
    ck("codes: 1 (Newton) at candidate 18, 0 elsewhere", fl_truth, fl, fl == fl_truth)
    ck("candidates 0 to 17 bit for bit the real-run v1.2 scores", "equal", "equal" if _bits_equal(o_new[:cdeg], f["out_ref"]) else "DIFFER",
       _bits_equal(o_new[:cdeg], f["out_ref"]))
    ck("candidates 0 to 17 valid draws as in the real run", f["n_valid_ref"].tolist(), n_new[:cdeg].tolist(),
       _bits_equal(n_new[:cdeg], f["n_valid_ref"]))
    st_emu = starts.copy()
    st_emu[cdeg] = xs.size
    o_emu, n_emu, _, e_emu = _kernel_run(OLD, xs, st_emu, us, Z, me)
    ck("v1.2 with starts[18] = n_all runs through", None, e_emu, e_emu is None)
    ck("every other candidate bit for bit v1.2 (incl. candidate 19)", "equal", "equal" if _bits_equal(o_new[keep], o_emu[keep]) else "DIFFER",
       _bits_equal(o_new[keep], o_emu[keep]) and _bits_equal(n_new[keep], n_emu[keep]))
    ck("same exclusion as the v1.2 branch (NaN, 0) at candidate 18", ("nan", 0), (o_emu[cdeg], int(n_emu[cdeg])),
       np.isnan(o_emu[cdeg]) and n_emu[cdeg] == 0)
    # (b) plain Python, fewer draws
    Zs = np.ascontiguousarray(Z[:, :250, :])
    _, _, e_raise = _kernel_run_py(OLD, xs, starts, us, Zs, me, divide="raise")
    ck("v1.2 py_func under errstate divide raise: FloatingPointError", "FloatingPointError", type(e_raise).__name__,
       isinstance(e_raise, FloatingPointError))
    po_old, pn_old, pe_old = _kernel_run_py(OLD, xs, starts, us, Zs, me)
    po_new, pn_new, pe_new = _kernel_run_py(MC, xs, starts, us, Zs, me)
    ck("py_func runs complete (numpy division semantics)", (None, None), (pe_old, pe_new), pe_old is None and pe_new is None)
    ck("py_func: every candidate but 18 bit for bit v1.2", "equal", "equal" if _bits_equal(po_new[keep], po_old[keep]) else "DIFFER",
       _bits_equal(po_new[keep], po_old[keep]) and _bits_equal(pn_new[keep], pn_old[keep]))
    ck("py_func: candidate 18 NaN and n_valid 0 (v1.2 py_func score %.4f, numpy inf rejected the trial)" % po_old[cdeg], ("nan", 0),
       (po_new[cdeg], int(pn_new[cdeg])), np.isnan(po_new[cdeg]) and pn_new[cdeg] == 0)
    # (c) the chain on the fixture
    info = {}
    sc = MC.cv_threshold_scores(xs, MC.CV_PROBS, Z.shape[1], None, thresholds=us, Z=Z, info=info, min_exc=me)
    ck("cv_threshold_scores: scores bit for bit the kernel output", "equal", "equal" if _bits_equal(sc, o_new) else "DIFFER",
       _bits_equal(sc, o_new))
    ck("cv_threshold_scores info: degenerate (18,), code (1,)", ((cdeg,), (1,)), (info.get("degenerate"), info.get("degenerate_code")),
       info.get("degenerate") == (cdeg,) and info.get("degenerate_code") == (1,) and _bits_equal(info["n_valid"], n_new))
    n_wy = int(f["n_wy"])
    ch = MC.select_threshold(xs, MC.CV_PROBS, n_wy, Z.shape[1], _FixedNormals(f["z_common"]), thresholds=us, min_exc=me)
    n_exc = xs.size - starts
    adm_t = np.isfinite(o_emu) & (n_exc >= n_wy)
    idx_t = int(np.argmax(np.where(adm_t, o_emu, -np.inf)))
    ck("select_threshold: the argmax rule on the v1.2 emulated scores", (idx_t, True), (ch.index, ch.floor_ok),
       ch.index == idx_t and ch.floor_ok and np.array_equal(ch.admissible, adm_t))
    ck("select_threshold: degenerate candidates recorded", (cdeg,), ch.degenerate, ch.degenerate == (cdeg,))
    y18 = xs[starts[cdeg]:] - us[cdeg]
    try:
        OLD.gpd_fit_mle(y18)
        e_fit = None
    except ZeroDivisionError as exc:
        e_fit = exc
    ck("v1.2 gpd_fit_mle raises on the candidate 18 exceedances", "ZeroDivisionError", type(e_fit).__name__, isinstance(e_fit, ZeroDivisionError))
    fm = MC.gpd_fit_mle(y18)
    ck("gpd_fit_mle: not converged with the degenerate reason", (False, "degenerate"), (fm.converged, fm.fallback_reason),
       (not fm.converged) and "degenerate" in fm.fallback_reason and np.isnan(fm.sigma))
    fg = MC.gpd_fit(y18)
    fp = MC.gpd_fit_pwm(y18)
    ck("gpd_fit: PWM fallback with an mle reason, equal to gpd_fit_pwm", ("pwm", "mle: ...", r4(fp.sigma), r4(fp.xi)),
       (fg.method, fg.fallback_reason[:4], r4(fg.sigma), r4(fg.xi)),
       fg.method == "pwm" and fg.fallback_reason.startswith("mle:") and fg.sigma == fp.sigma and fg.xi == fp.xi)
    # (d) draw guard: every candidate excluded, existing fallback of select_threshold and marginal_model
    nsim = 200
    x, ustar, sg, ratio = splice_series(rng_for(46, 0), sigma=0.30)
    usd = np.quantile(x, MC.CV_PROBS)
    pk = MC.decluster_for_marginals(x, usd[0], "runs", 3)
    peaks = np.sort(pk.values)
    Z1 = rng_for(46, 0, 1).standard_normal((nsim, 2))
    Z1[0, 0] = -1e6
    Zd = np.ascontiguousarray(np.broadcast_to(Z1, (usd.size, nsim, 2)))
    std = np.searchsorted(peaks, usd, side="right").astype(np.int64)
    big = (peaks.size - std) >= MC.PWM_MIN_EXC
    _, _, _, e_old_d = _kernel_run(OLD, peaks, std, usd, Zd, MC.PWM_MIN_EXC)
    ck("draw guard: v1.2 raises ZeroDivisionError", "ZeroDivisionError", type(e_old_d).__name__, isinstance(e_old_d, ZeroDivisionError))
    o_d, n_d, fl_d, e_d = _kernel_run(MC, peaks, std, usd, Zd, MC.PWM_MIN_EXC)
    fl_d = np.asarray(fl_d) if fl_d is not None else np.full(usd.size, -1)
    ck("draw guard: no exception, every score NaN, n_valid 0", (None, 0), (e_d, int(np.abs(n_d).max())),
       e_d is None and np.all(np.isnan(o_d)) and np.all(n_d == 0))
    ck("draw guard: code 2 where the kernel fits (n_exc >= 10), 0 elsewhere", np.where(big, 2, 0).tolist(), fl_d.tolist(),
       np.array_equal(fl_d, np.where(big, MC.CV_DEGENERATE_DRAW, 0)))
    try:
        OLD.marginal_model(x, 43, "runs", MC.CV_PROBS, nsim, _FixedNormals(Z1), r=3, profile=False, score_test=False)
        e_mm = None
    except ZeroDivisionError as exc:
        e_mm = exc
    ck("v1.2 marginal_model raises with the underflowing draw", "ZeroDivisionError", type(e_mm).__name__, isinstance(e_mm, ZeroDivisionError))
    mm = MC.marginal_model(x, 43, "runs", MC.CV_PROBS, nsim, _FixedNormals(Z1), r=3, profile=False, score_test=False)
    deg_t = tuple(int(c) for c in np.flatnonzero(big))
    ck("every candidate excluded: lowest candidate, floor_ok False", (0, False, deg_t[:3]), (mm.threshold.index, mm.threshold.floor_ok,
       mm.threshold.degenerate[:3]), mm.threshold.index == 0 and not mm.threshold.floor_ok and mm.threshold.degenerate == deg_t
       and not mm.threshold.admissible.any())
    mat = MC.marginal_model_at(x, 43, "runs", usd[0], r=3, profile=False)
    ck("marginal_model fits at the lowest candidate exactly as marginal_model_at", (r4(mat.u), r4(mat.sigma), r4(mat.xi), mat.fit.method),
       (r4(mm.u), r4(mm.sigma), r4(mm.xi), mm.fit.method),
       mm.u == mat.u and mm.sigma == mat.sigma and mm.xi == mat.xi and mm.n_clusters == mat.n_clusters and mm.fit.method == mat.fit.method)
    # (e) regular series: guarded kernel = v1.2 bit for bit
    for rep in range(3):
        x, ustar, sg, ratio = splice_series(rng_for(46, rep + 1), sigma=(0.30, 0.15, None)[rep])
        ur = np.quantile(x, MC.CV_PROBS)
        pr = np.sort(MC.decluster_for_marginals(x, ur[0], "runs", 3).values)
        sr = np.searchsorted(pr, ur, side="right").astype(np.int64)
        Zr = _common_Z(46, rep + 1, 1000, sub=2)
        oa, na, _, ea = _kernel_run(OLD, pr, sr, ur, Zr, MC.PWM_MIN_EXC)
        ob, nb, fb, eb = _kernel_run(MC, pr, sr, ur, Zr, MC.PWM_MIN_EXC)
        ok = ea is None and eb is None and _bits_equal(oa, ob) and _bits_equal(na, nb) and not np.any(fb)
        ck("regular series %d: scores, valid draws bit for bit v1.2, codes 0" % rep, "equal", "equal" if ok else "DIFFER", ok)
    ck.done()


def test_marginal_model_pipeline_definitions():
    """test_id 16. Spec 4.4 and design 2.4: marginal_model on a spliced series with 2 % missing quiet days. Truths written here:
    candidate thresholds = numpy linear quantiles of the valid days; validation peaks = own runs declustering at the lowest candidate;
    exceedance counts and admissibility; chosen threshold = the argmax rule; final peaks = own runs declustering at the chosen
    threshold; rate, GPD fit, return levels; score-test summary fields; cal as an object with ny; missing cal refused."""
    ck = Checks("marginal_model_pipeline")
    x, ustar, sg, ratio = splice_series(rng_for(16), sigma=0.30, nan_share=0.02)
    nsim = reps(300, 100)
    mm = MC.marginal_model(x, SimpleNamespace(ny=43), "runs", nsim=nsim, rng=rng_for(16, 0, 1))
    xv = x[np.isfinite(x)]
    us = np.quantile(xv, MC.CV_PROBS)
    ck("thresholds = quantiles of the valid days", "numpy linear", "max diff %.1e" % np.max(np.abs(mm.threshold.thresholds - us)),
       np.max(np.abs(mm.threshold.thresholds - us)) < 1e-12)
    v0 = x[ref_runs_peaks(x, us[0], 3)]
    ck("validation peaks = own runs peaks at the lowest candidate", v0.size, mm.threshold.n_peaks_validation,
       mm.threshold.n_peaks_validation == v0.size)
    n_exc = np.array([np.sum(v0 > u) for u in us])
    ck("exceedance counts per candidate", n_exc.tolist()[:5], mm.threshold.n_exc.tolist()[:5], np.array_equal(mm.threshold.n_exc, n_exc))
    sc = mm.threshold.scores
    adm = np.isfinite(sc) & (n_exc >= 43)
    k = int(np.argmax(np.where(adm, sc, -np.inf)))
    ck("chosen candidate = largest admissible score", k, mm.threshold.index, mm.threshold.index == k)
    u = us[k]
    pk = ref_runs_peaks(x, u, 3)
    ck("final peaks = own runs peaks at the chosen threshold", pk.size, mm.n_clusters, np.array_equal(np.sort(mm.peak_days), pk))
    ck("rate = clusters / 43", r4(pk.size / 43), r4(mm.lam), abs(mm.lam - pk.size / 43) < 1e-12)
    fit = MC.gpd_fit(x[pk] - u, u)
    ck("GPD fit of the excesses", (r4(fit.sigma), r4(fit.xi)), (r4(mm.sigma), r4(mm.xi)),
       abs(fit.sigma - mm.sigma) < 1e-12 and abs(fit.xi - mm.xi) < 1e-12)
    for T in (1.0, 2.0, 10.0, 50.0):
        tr = u + mm.sigma / mm.xi * ((mm.lam * T) ** mm.xi - 1)
        ck("return level T = %g" % T, r4(tr), r4(mm.return_levels[T]), abs(mm.return_levels[T] - tr) < 1e-10)
    ck("valid-day count", xv.size, mm.n_valid, mm.n_valid == xv.size)
    pv = mm.score_test["p_values"]
    okk = np.flatnonzero(np.isfinite(pv) & (pv > 0.05))
    exp_idx = int(okk[0]) if okk.size else -1
    ck("score-test summary: lowest candidate not rejected", exp_idx, mm.score_test["lowest_not_rejected_index"],
       mm.score_test["lowest_not_rejected_index"] == exp_idx)
    if okk.size:
        ck("score-test summary: agrees_cv = (that index <= CV index)", bool(exp_idx <= k), mm.score_test["agrees_cv"],
           mm.score_test["agrees_cv"] == bool(exp_idx <= k))
    try:
        MC.marginal_model(x, None, "runs", nsim=10)
        refused = False
    except ValueError:
        refused = True
    ck("missing calendar refused", True, refused, refused)
    ck.done()


# ================================================================================================ tests: GEV check (4.4)
def test_langbein_and_poisson_gpd_gev_identity():
    """test_id 17. Spec 4.4: langbein(T) = 1/[1 - exp(-1/T)] (Langbein 1949); for a Poisson(lam)-GPD(u, sigma, xi) process the annual
    maximum is GEV with Hosking kappa = -xi, alpha = sigma lam^xi, location u + sigma (lam^xi - 1)/xi (u + sigma log lam at xi = 0), so
    the GEV quantile at the Langbein-converted F = exp(-1/T) equals the POT return level x_T. Truth: 1e-12 and 1e-10 relative."""
    ck = Checks("langbein_identity")
    T = np.array([0.5, 1.0, 2.0, 10.0, 50.0, 1000.0])
    e = float(np.max(np.abs(MC.langbein(T) * (1 - np.exp(-1 / T)) - 1)))
    ck("langbein against 1/(1 - exp(-1/T))", 0, "%.1e" % e, e < 1e-12, 1e-12)
    ck("langbein(1)", 1.5819767068693265, float(MC.langbein(1.0)), abs(MC.langbein(1.0) - 1.5819767068693265) < 1e-13)
    worst = 0.0
    for (u, s, xi, lam) in ((0.0, 1.0, 0.1, 5.0), (2.0, 0.5, -0.2, 3.0), (1.0, 2.0, 0.0, 10.0), (0.3, 1.5, 0.35, 1.5)):
        if xi == 0:
            k, a, loc = 0.0, s, u + s * math.log(lam)
        else:
            k, a, loc = -xi, s * lam ** xi, u + s * (lam ** xi - 1) / xi
        for t in (2.0, 10.0, 50.0, 100.0):
            q = float(MC.gev_quantile(k, a, loc, math.exp(-1.0 / t)))
            x_t = float(MC.gpd_return_level(u, s, xi, lam, t))
            worst = max(worst, abs(q - x_t) / abs(x_t), abs(float(MC.gev_cdf(k, a, loc, x_t)) - math.exp(-1.0 / t)))
    ck("GEV quantile at exp(-1/T) = POT x_T; GEV cdf at x_T = exp(-1/T)", 0, "%.1e" % worst, worst < 1e-10, 1e-10)
    ck.done()


def test_gev_lmoments_copy_and_recovery():
    """test_id 18. Spec 4.4 (companion reconstruction script 30 copies): pwm_lmoments, gev_from_lmom, gev_quantile, gev_cdf, gev_draw and bh_fdr equal the
    script 30 functions (read from its source text) on random inputs; gev_lmoments on 20,000 Poisson-GPD annual maxima (lam = 5,
    sigma = 1, xi = 0.1, u = 0) recovers the exact GEV (kappa -0.1, alpha 5^0.1, location (5^0.1 - 1)/0.1). Truth: exact equality;
    recovery within 0.02 (kappa), 2 % (alpha), 0.02 (location), about 6 sampling sd."""
    ck = Checks("gev_lmoments")
    R = extract_functions(P1_SCRIPT30, ["pwm_lmoments", "gev_from_lmom", "gev_quantile", "gev_cdf", "gev_draw", "bh_fdr"])
    rng = rng_for(18)
    X = rng.gamma(2.0, 1.0, (7, 43))
    same = all(np.array_equal(a, b) for a, b in zip(MC.pwm_lmoments(X), R["pwm_lmoments"](X)))
    L1, L2, L3, _ = R["pwm_lmoments"](X)
    same &= all(np.array_equal(a, b, equal_nan=True) for a, b in zip(MC.gev_from_lmom(L1, L2, L3), R["gev_from_lmom"](L1, L2, L3)))
    k, a, xx, _ = R["gev_from_lmom"](L1, L2, L3)
    F = rng.random((7, 5))
    same &= np.array_equal(MC.gev_quantile(k[:, None], a[:, None], xx[:, None], F), R["gev_quantile"](k[:, None], a[:, None], xx[:, None], F), equal_nan=True)
    same &= np.array_equal(MC.gev_cdf(k[:, None], a[:, None], xx[:, None], X[:, :5]), R["gev_cdf"](k[:, None], a[:, None], xx[:, None], X[:, :5]), equal_nan=True)
    same &= np.array_equal(MC.gev_draw(k[:, None], a[:, None], xx[:, None], F), R["gev_draw"](k[:, None], a[:, None], xx[:, None], F), equal_nan=True)
    p = rng.random(40) ** 3
    mask = rng.random(40) > 0.2
    fm, tm = MC.bh_fdr(p, mask, 0.1)
    fr, tr = R["bh_fdr"](p, mask, 0.1)
    same &= np.array_equal(fm, fr) and tm == tr
    ck("copies equal companion reconstruction script 30", True, bool(same), same)
    ny = reps(20000, 5000)
    rng2 = rng_for(18, 1)
    N = rng2.poisson(5.0, ny)
    W = rng2.random(ny)
    amax = np.where(N > 0, stats.genpareto.ppf(W ** (1.0 / np.maximum(N, 1)), 0.1, scale=1.0), 0.0)
    kk, aa, loc = MC.gev_lmoments(amax)
    ck("kappa", -0.1, r4(kk), abs(kk + 0.1) <= 0.02, 0.02)
    ck("alpha", r4(5 ** 0.1), r4(aa), abs(aa / 5 ** 0.1 - 1) <= 0.02, "2 %")
    ck("location", r4((5 ** 0.1 - 1) / 0.1), r4(loc), abs(loc - (5 ** 0.1 - 1) / 0.1) <= 0.02, 0.02)
    ck("fewer than 4 maxima: NaN", "nan", MC.gev_lmoments([1.0, 2.0, 3.0]), all(np.isnan(MC.gev_lmoments([1.0, 2.0, 3.0]))))
    ck.done()


def _poisson_gpd_series(rng, ny=43, lam=5.0, xi=0.1, sigma=1.0):
    x = np.zeros(365 * ny)
    amax = np.zeros(ny)
    for yv in range(ny):
        k = min(int(rng.poisson(lam)), 91)
        slots = rng.choice(91, size=k, replace=False)
        vals = stats.genpareto.rvs(xi, scale=sigma, size=k, random_state=rng) + 1e-12 if k else np.zeros(0)
        x[yv * 365 + 4 * slots] = vals
        amax[yv] = vals.max() if k else 0.0
    return x, amax


def test_gev_check_logic_and_design4():
    """test_id 19. Spec 4.4 GEV check. Logic (hand-made marginal with set intervals): flagged exactly when a converted GEV level leaves
    the GPD interval at T = 10 or 50; NaN interval -> not flagged and not comparable; the levels are the GEV quantiles at exp(-1/T).
    Design test 4: 200 Poisson-GPD series (lam = 5, xi = 0.1, 43 water years), marginal at the true threshold: flag rate at most
    0.05 + 3 se (one-sided: under the correct model the GEV and GPD estimates share the largest peaks, so the rate may lie below 5 %).
    Sensitivity: annual maxima inflated by 50 % are flagged in at least 80 % of 20 series."""
    ck = Checks("gev_check")
    rng = rng_for(19)
    amax = stats.genextreme.rvs(-0.1, loc=10.0, scale=2.0, size=43, random_state=rng)
    k, a, loc = MC.gev_lmoments(amax)
    lev = {t: float(MC.gev_quantile(k, a, loc, math.exp(-1.0 / t))) for t in (10.0, 50.0)}
    mk = lambda iv: SimpleNamespace(profile=iv, return_levels={10.0: 0.0, 50.0: 0.0})  # noqa: E731
    g1 = MC.gev_check(amax, mk({10.0: (lev[10.0] - 1, lev[10.0] + 1), 50.0: (lev[50.0] - 1, lev[50.0] + 1)}), rng=rng_for(19, 0, 1), nboot=200)
    g2 = MC.gev_check(amax, mk({10.0: (lev[10.0] - 1, lev[10.0] + 1), 50.0: (lev[50.0] + 0.5, lev[50.0] + 1)}))
    g3 = MC.gev_check(amax, mk({10.0: (np.nan, np.nan), 50.0: (np.nan, np.nan)}))
    ck("levels = GEV quantiles at exp(-1/T)", (r4(lev[10.0]), r4(lev[50.0])), (r4(g1["levels"][10.0]), r4(g1["levels"][50.0])),
       abs(g1["levels"][10.0] - lev[10.0]) < 1e-12 and abs(g1["levels"][50.0] - lev[50.0]) < 1e-12)
    ck("inside both intervals: not flagged", False, g1["flagged"], not g1["flagged"] and g1["comparable"])
    ck("outside at T = 50: flagged", (False, True, True), (g2["flag"][10.0], g2["flag"][50.0], g2["flagged"]),
       (not g2["flag"][10.0]) and g2["flag"][50.0] and g2["flagged"])
    ck("NaN interval: not flagged, not comparable", (False, False), (g3["flagged"], g3["comparable"]), not g3["flagged"] and not g3["comparable"])
    blo, bhi = g1["band"][10.0]
    ck("bootstrap band brackets the level", True, (r4(blo), r4(bhi)), blo <= lev[10.0] <= bhi)
    ck("T_AM recorded", r4(MC.langbein(10.0)), r4(g1["T_AM"][10.0]), abs(g1["T_AM"][10.0] - MC.langbein(10.0)) < 1e-12)
    n = reps(200, 40)
    flags, in10, in50 = 0, 0, 0
    for rep in range(n):
        x, am = _poisson_gpd_series(rng_for(19, rep, 2))
        mm = MC.marginal_model_at(x, 43, "runs", 0.0, T_levels=(10.0, 50.0))
        g = MC.gev_check(am, mm)
        flags += g["flagged"]
        in10 += not g["flag"][10.0]
        in50 += not g["flag"][50.0]
    lim = 0.05 + 3 * se_binom(0.05, n)
    ck("design 4: flag rate (%d series)" % n, "<= %.3f (design: about 0.05)" % lim, r4(flags / n), flags / n <= lim, "3 se one-sided")
    ck("design 4: inside shares at T = 10 and 50 (recorded)", "about 0.95", (r4(in10 / n), r4(in50 / n)), True)
    nf = 0
    for rep in range(20):
        x, am = _poisson_gpd_series(rng_for(19, rep, 3))
        mm = MC.marginal_model_at(x, 43, "runs", 0.0, T_levels=(10.0, 50.0))
        nf += MC.gev_check(am * 1.5, mm)["flagged"]
    ck("sensitivity: maxima x 1.5 flagged", ">= 0.80", r4(nf / 20), nf / 20 >= 0.80)
    ck.done()


# ================================================================================================ tests: semi-parametric marginals (4.4)
def test_semi_parametric_cdf_mixed_form():
    """test_id 20. Design test 11, spec 4.4 (non-conditioning variable): F_s(x) = F_emp(x) for x <= u_m and 1 - zeta (1 + xi (x - u_m)
    /sigma)^(-1/xi) above, zeta = share of the sample above u_m. Truth: own empirical CDF and own GPD tail (scipy); continuity at u_m;
    monotone; the quantile is the generalised inverse (exact inverse in the tail); survival = 1 - F."""
    ck = Checks("semi_parametric_mixed")
    vals = rng_for(20).gamma(2.0, 1.0, 400)
    marg = SimpleNamespace(u=3.0, sigma=1.1, xi=0.15)
    F = MC.semi_parametric_cdf(vals, marg)
    zeta = float(np.mean(vals > 3.0))
    ck("mode mixed, zeta = sample share above u_m", ("mixed", r4(zeta)), (F.mode, r4(F.zeta)), F.mode == "mixed" and abs(F.zeta - zeta) < 1e-15)
    xb = np.linspace(-1.0, 3.0, 81)
    ecdf = np.array([np.mean(vals <= t) for t in xb])
    e1 = float(np.max(np.abs(F(xb) - ecdf)))
    ck("below u_m: empirical CDF of the sample", 0, "%.1e" % e1, e1 < 1e-15)
    xt = np.linspace(3.0 + 1e-9, 20.0, 60)
    e2 = float(np.max(np.abs(F(xt) - (1.0 - zeta * stats.genpareto.sf(xt - 3.0, 0.15, scale=1.1)))))
    ck("above u_m: 1 - zeta GPD survival", 0, "%.1e" % e2, e2 < 1e-12)
    jump = abs(float(F(3.0 + 1e-10)) - float(F(3.0)))
    ck("continuous at u_m, F(u_m) = 1 - zeta", 0, "jump %.1e" % jump, jump < 1e-9 and abs(float(F(3.0)) - (1.0 - zeta)) < 1e-15)
    grid = np.linspace(-1.0, 30.0, 2000)
    ck("monotone", True, bool(np.all(np.diff(F(grid)) >= -1e-15)), np.all(np.diff(F(grid)) >= -1e-15))
    p = np.linspace(0.01, 0.999, 300)
    q = F.quantile(p)
    gen = bool(np.all(F(q) >= p - 1e-12) and np.all(F(q - 1e-9) < p + 1e-12))
    ck("quantile = generalised inverse (smallest x with F(x) >= p)", True, gen, gen)
    pt = p[p > 1.0 - zeta]
    e3 = float(np.max(np.abs(F(F.quantile(pt)) - pt)))
    ck("tail quantile inverts F exactly", 0, "%.1e" % e3, e3 < 1e-10)
    ck("survival = 1 - F", True, bool(np.allclose(F.survival(grid), 1.0 - F(grid), atol=1e-15)), np.allclose(F.survival(grid), 1.0 - F(grid), atol=1e-15))
    ck.done()


def test_semi_parametric_cdf_truncated_form():
    """test_id 21. Design test 11 and open definition (conditioning variable): with a truncation point t >= u_m, F(x) = 1 - S(x - u_m) /
    S(t - u_m) (the GPD truncated at t); F(t) = 0, F(inf) = 1 and its density integrates to 1; quantile inverts F. Mode rules of the
    module: t < u_m -> mixed; no t and sample minimum above u_m -> truncated at the minimum; no t and minimum at or below u_m -> mixed."""
    ck = Checks("semi_parametric_truncated")
    rng = rng_for(21)
    marg = SimpleNamespace(u=2.0, sigma=0.8, xi=0.25)
    vals = 2.5 + rng.gamma(1.5, 1.0, 200)
    F = MC.semi_parametric_cdf(vals, marg, truncate_below=2.4)
    ck("mode truncated at t = 2.4", ("truncated", 2.4), (F.mode, F.t), F.mode == "truncated" and F.t == 2.4)
    x = np.linspace(2.4, 40.0, 120)
    tr = 1.0 - stats.genpareto.sf(x - 2.0, 0.25, scale=0.8) / stats.genpareto.sf(0.4, 0.25, scale=0.8)
    e = float(np.max(np.abs(F(x) - tr)))
    ck("truncated GPD formula", 0, "%.1e" % e, e < 1e-12)
    ck("F(t) = 0 and F(1e12) = 1", (0.0, 1.0), (float(F(2.4)), r4(float(F(1e12)))), float(F(2.4)) == 0.0 and abs(float(F(1e12)) - 1.0) < 1e-12)
    # the density is the central difference of F integrated over [t + h, inf) in segments, plus h f(t + h) for [t, t + h]; the first
    # run omitted that piece (mass f(t) h, the 1e-5 shortfall seen), tester correction; tolerance 1e-6
    h = 1e-5
    dens = lambda z: float((F(z + h) - F(z - h)) / (2 * h))  # noqa: E731
    cuts = [2.4 + h, 3.0, 5.0, 10.0, 30.0, 100.0, 1000.0, np.inf]
    mass = sum(integrate.quad(dens, a, b, epsabs=1e-13, limit=400)[0] for a, b in zip(cuts[:-1], cuts[1:])) + h * dens(2.4 + h)
    ck("density integrates to 1", 1.0, "%.9f" % mass, abs(mass - 1.0) < 1e-6, 1e-6)
    p = np.linspace(0.001, 0.999, 200)
    e2 = float(np.max(np.abs(F(F.quantile(p)) - p)))
    ck("quantile inverts F", 0, "%.1e" % e2, e2 < 1e-10)
    Fm = MC.semi_parametric_cdf(vals, marg, truncate_below=1.5)
    ck("t below u_m -> mixed", "mixed", Fm.mode, Fm.mode == "mixed")
    Fa = MC.semi_parametric_cdf(vals, marg)
    ck("no t, minimum above u_m -> truncated at the minimum", ("truncated", r4(vals.min())), (Fa.mode, r4(Fa.t)),
       Fa.mode == "truncated" and Fa.t == float(vals.min()))
    Fb = MC.semi_parametric_cdf(np.r_[vals, 1.0], marg)
    ck("no t, minimum at or below u_m -> mixed", "mixed", Fb.mode, Fb.mode == "mixed")
    ck.done()


# ================================================================================================ tests: pseudo-observations and copula families (4.5)
def test_pseudo_observations_with_ties_design10():
    """test_id 22. Design test 10, spec 4.5: pseudo-observations with random tie-breaking. Truth: every column is a permutation of
    1..n divided by n + 1; strict order of the data kept; mean exactly 0.5; same seed identical, another seed breaks ties differently;
    fairness: of two tied values the first gets the lower rank in 0.5 +- 3 se of 2,000 seeds."""
    ck = Checks("pseudo_observations")
    rng = rng_for(22)
    n = 150
    X = np.column_stack([np.repeat(np.arange(50.0), 3), rng.random(n)])
    X[::10, 1] = X[0, 1]
    U = MC.pseudo_observations(X, rng_for(22, 0, 1))
    perm = all(np.array_equal(np.sort(np.round(U[:, j] * (n + 1))), np.arange(1, n + 1)) for j in range(2))
    ck("columns are permutations of 1..n over n + 1", True, perm, perm)
    order_ok = True
    for j in range(2):
        less = X[:, j][:, None] < X[:, j][None, :]
        order_ok &= bool(np.all(U[:, j][:, None][less.nonzero()[0], 0] < U[:, j][less.nonzero()[1]]))
    ck("strict data order kept", True, order_ok, order_ok)
    ck("column means 0.5", (0.5, 0.5), tuple(r4(m) for m in U.mean(axis=0)), bool(np.all(np.abs(U.mean(axis=0) - 0.5) < 1e-15)))
    U2 = MC.pseudo_observations(X, rng_for(22, 0, 1))
    U3 = MC.pseudo_observations(X, rng_for(22, 0, 2))
    ck("same seed identical, other seed breaks ties differently", (True, False), (bool(np.array_equal(U, U2)), bool(np.array_equal(U, U3))),
       np.array_equal(U, U2) and not np.array_equal(U, U3))
    first_low = sum(MC.pseudo_observations(np.array([[1.0], [1.0]]), rng_for(22, s, 3))[0, 0] < 0.5 for s in range(2000))
    share = first_low / 2000.0
    ck("tie-break fairness", "0.5 +- %.3f" % (3 * se_binom(0.5, 2000)), r4(share), abs(share - 0.5) <= 3 * se_binom(0.5, 2000), "3 se")
    ck.done()


def _grid_uv():
    UU, VV = np.meshgrid(GRID9, GRID9)
    return UU.ravel(), VV.ravel()


def test_copula_logpdf_closed_forms_and_dao():
    """test_id 23. Spec 4.5: every family's log density against the closed forms written here (Gumbel, survival Clayton by rotation,
    Frank) and scipy's multivariate normal and t densities divided by their margins, three parameter values each, 9 x 9 grid; the
    pseudo-log-likelihoods against the DAO module's corrected likelihoods (gumbel_ll, clayton_ll rotated, frank_ll, gauss_nll,
    t_copula_nll; read from the source text). Truth: 1e-9 absolute on the log scale; 1e-10 relative on the sums."""
    ck = Checks("copula_logpdf")
    u, v = _grid_uv()
    for name, T in TRUTH.items():
        fam = MC.family(name)
        for th in T["params"]:
            e = float(np.max(np.abs(fam.logpdf(th, u, v) - T["logc"](u, v, th))))
            ck("%s %s log density" % (name, th), "closed form", "%.1e" % e, e < 1e-9, 1e-9)
    ck("independence log density 0", 0.0, float(np.max(np.abs(MC.family("independence").logpdf([], u, v)))),
       np.all(MC.family("independence").logpdf([], u, v) == 0))
    R = extract_functions(DAO_SRC, ["gumbel_ll", "clayton_ll", "frank_ll", "gauss_nll", "t_copula_nll"])
    U = np.column_stack([u, v])
    pairs = [("gumbel", [2.0], -R["gumbel_ll"](2.0, u, v)), ("gumbel", [4.0], -R["gumbel_ll"](4.0, u, v)),
             ("survival_clayton", [1.5], -R["clayton_ll"](1.5, 1 - u, 1 - v)), ("frank", [-4.0], -R["frank_ll"](-4.0, u, v)),
             ("frank", [10.0], -R["frank_ll"](10.0, u, v)), ("gaussian", [0.3], -R["gauss_nll"](0.3, u, v)),
             ("student_t", [0.5, 5.0], -R["t_copula_nll"]((0.5, 5.0), u, v))]
    for name, th, ll in pairs:
        m = MC.family(name).loglik(th, U)
        ck("%s %s loglik = DAO likelihood" % (name, th), r4(ll), r4(m), abs(m - ll) <= 1e-10 * max(1.0, abs(ll)), 1e-10)
    ck.done()


def test_copula_cdf_h_survival_truths():
    """test_id 24. Spec 4.5: CDFs, survival functions and h = dC/du of every family against own truths on the 9 x 9 grid, three
    parameter values: closed forms (Gumbel, survival Clayton, Frank), adaptive quadrature of the own conditional law (Gaussian, t), scipy's
    Genz bivariate normal CDF (Gaussian, 9 points), the DAO module's CDFs, and the base-class numerical h. Truth: 1e-12 (closed forms),
    1e-10 (quadrature), 1e-7 (scipy Genz), 1e-6 (numerical h)."""
    ck = Checks("copula_cdf_h_survival")
    u, v = _grid_uv()
    for name, T in TRUTH.items():
        fam = MC.family(name)
        tol = 1e-12 if T["C"] is not None else 1e-10
        for th in T["params"]:
            Ct = truth_C(name, th, u, v)
            ec = float(np.max(np.abs(fam.cdf(th, u, v) - Ct)))
            es = float(np.max(np.abs(fam.survival(th, u, v) - (1.0 - u - v + Ct))))
            eh = float(np.max(np.abs(fam.h(th, u, v) - T["h"](u, v, th))))
            ck("%s %s CDF" % (name, th), "own truth", "%.1e" % ec, ec < tol, tol)
            ck("%s %s survival" % (name, th), "1 - u - v + C", "%.1e" % es, es < tol, tol)
            ck("%s %s h = dC/du" % (name, th), "own formula", "%.1e" % eh, eh < 1e-12, 1e-12)
    ind = MC.family("independence")
    ck("independence C, h, survival", "uv, v, (1-u)(1-v)", "match",
       np.allclose(ind.cdf([], u, v), u * v, atol=1e-15) and np.allclose(ind.h([], u, v), v, atol=1e-15)
       and np.allclose(ind.survival([], u, v), (1 - u) * (1 - v), atol=1e-15))
    pts = np.column_stack([u, v])[::10]
    g = MC.family("gaussian").cdf([0.3], pts[:, 0], pts[:, 1])
    genz = np.array([stats.multivariate_normal(mean=[0, 0], cov=[[1, 0.3], [0.3, 1]]).cdf(stats.norm.ppf(p)) for p in pts])
    eg = float(np.max(np.abs(g - genz)))
    ck("Gaussian CDF against scipy Genz", 0, "%.1e" % eg, eg < 1e-7, 1e-7)
    R = extract_functions(DAO_SRC, ["gumbel_cdf", "clayton_cdf", "frank_cdf"])
    ed = max(float(np.max(np.abs(MC.family("gumbel").cdf([2.0], u, v) - R["gumbel_cdf"](u, v, 2.0)))),
             float(np.max(np.abs(MC.family("survival_clayton").cdf([1.5], u, v) - (u + v - 1 + R["clayton_cdf"](1 - u, 1 - v, 1.5))))),
             float(np.max(np.abs(MC.family("frank").cdf([5.0], u, v) - R["frank_cdf"](u, v, 5.0)))))
    ck("CDFs against the DAO module's gumbel_cdf, clayton_cdf (rotated), frank_cdf", 0, "%.1e" % ed, ed < 1e-13, 1e-13)
    hb = MC.CopulaFamily.h(MC.family("gumbel"), [2.0], u, v)
    ehb = float(np.max(np.abs(hb - gumbel_h(u, v, 2.0))))
    ck("base-class numerical h (Gumbel 2)", 0, "%.1e" % ehb, ehb < 1e-6, 1e-6)
    ck.done()


def mixed_derivative(Cfun, u, v, h=2e-3):
    """Richardson-extrapolated central mixed difference d2C/dudv."""
    D = lambda hh: (Cfun(u + hh, v + hh) - Cfun(u + hh, v - hh) - Cfun(u - hh, v + hh) + Cfun(u - hh, v - hh)) / (4 * hh * hh)  # noqa: E731
    return (4 * D(h / 2) - D(h)) / 3


def test_copula_density_mixed_derivative_spec():
    """test_id 25. Spec 4.5 unit test (design test 5, first part): every family's density against the numerical mixed derivative of its
    own CDF, three parameter values, 9 x 9 grid of (u, v). Truth: relative difference below 1e-5."""
    ck = Checks("copula_density_mixed")
    u, v = _grid_uv()
    for name, T in TRUTH.items():
        fam = MC.family(name)
        for th in T["params"]:
            num = mixed_derivative(lambda a, b: fam.cdf(th, a, b), u, v)
            dens = np.exp(fam.logpdf(th, u, v))
            rel = float(np.max(np.abs(num - dens) / dens))
            ck("%s %s density = mixed derivative of the CDF" % (name, th), "rel < 1e-5", "%.1e" % rel, rel < 1e-5, 1e-5)
    ind = MC.family("independence")
    num = mixed_derivative(lambda a, b: ind.cdf([], a, b), u, v)
    rel = float(np.max(np.abs(num - 1.0)))
    ck("independence density = mixed derivative", "rel < 1e-5", "%.1e" % rel, rel < 1e-5, 1e-5)
    ck.done()


def test_copula_tau_and_kendall_K_closed_forms():
    """test_id 26. Spec 4.5, 4.6: Kendall tau of every family against its formula (Frank against the own double integral
    tau = 1 - 4 int int C_u C_v); the Archimedean Kendall distribution functions K(t) = t - phi(t)/phi'(t) written here (Gumbel,
    Frank, independence) against the module's closed forms and against kendall_K_numeric; K(0) = 0 and K(1) = 1 for every family.
    Truth: 1e-9 (tau), 1e-7 (Frank tau by quadrature), 1e-12 (closed K), 1e-6 (numerical K)."""
    ck = Checks("copula_tau_K")
    for name, T in TRUTH.items():
        fam = MC.family(name)
        for th in T["params"]:
            tt = T["tau"](th)
            tol = 1e-7 if name == "frank" else 1e-9
            ck("%s %s tau" % (name, th), r4(tt), r4(fam.tau(th)), abs(fam.tau(th) - tt) < tol, tol)
    ts = (0.01, 0.1, 0.3, 0.6, 0.9, 0.99)
    ec = en = 0.0
    for t in ts:
        for th in (1.25, 2.0, 4.0):
            ec = max(ec, abs(MC.family("gumbel").kendall_K([th], t) - K_gumbel(t, th)))
            en = max(en, abs(MC.kendall_K_numeric(MC.family("gumbel"), [th], t) - K_gumbel(t, th)))
        for th in (-4.0, 2.0, 10.0):
            ec = max(ec, abs(MC.family("frank").kendall_K([th], t) - K_frank(t, th)))
            en = max(en, abs(MC.kendall_K_numeric(MC.family("frank"), [th], t) - K_frank(t, th)))
        ec = max(ec, abs(MC.family("independence").kendall_K([], t) - (t - t * math.log(t))))
        en = max(en, abs(MC.kendall_K_numeric(MC.family("independence"), [], t) - (t - t * math.log(t))))
    ck("closed-form K (Gumbel, Frank, independence)", 0, "%.1e" % ec, ec < 1e-12, 1e-12)
    ck("kendall_K_numeric against the closed forms", 0, "%.1e" % en, en < 1e-6, 1e-6)
    bnd = all(MC.family(nm).kendall_K(th, 0.0) == 0.0 and MC.family(nm).kendall_K(th, 1.0) == 1.0
              for nm, th in (("independence", []),) + RECOVERY)
    ck("K(0) = 0 and K(1) = 1", True, bnd, bnd)
    ck.done()


def test_copula_simulation_1e6_spec():
    """test_id 27. Spec 4.5 unit test (design test 5, second part): CDF, survival and K_C of every family against 10^6 pairs simulated
    by the OWN samplers (Gumbel 2, survival Clayton 1.5, Frank 5, Gaussian 0.5, t (0.5, 5), independence) at 5 points and 5 levels t;
    the module's samplers against the own CDFs at the same points, and their sample tau (first 20,000 pairs) against tau(theta).
    Truth: z = (empirical - model)/binomial se within 3 (spec) with a family-wise allowance for about 100 comparisons: every |z| <= 4
    and at most 1 % of the comparisons (at least 1) beyond 3; tau within 3 x the independence se of Kendall's tau."""
    ck = Checks("copula_simulation_1e6")
    N = reps(10 ** 6, 10 ** 5)
    pts = ((0.2, 0.3), (0.5, 0.5), (0.7, 0.8), (0.9, 0.9), (0.95, 0.85))
    tv = (0.05, 0.2, 0.4, 0.6, 0.85)
    zs = []
    for k, (name, th) in enumerate((("independence", []),) + RECOVERY):
        fam = MC.family(name)
        W = rng_for(27, k).random((N, 2)) if name == "independence" else TRUTH[name]["sample"](th, N, rng_for(27, k))
        zc, zsv, zk, zm = [], [], [], []
        for a, b in pts:
            Cm = float(np.atleast_1d(fam.cdf(th, a, b))[0])
            Sm = float(np.atleast_1d(fam.survival(th, a, b))[0])
            zc.append((np.mean((W[:, 0] <= a) & (W[:, 1] <= b)) - Cm) / se_binom(Cm, N))
            zsv.append((np.mean((W[:, 0] > a) & (W[:, 1] > b)) - Sm) / se_binom(Sm, N))
        Cv = fam.cdf(th, W[:, 0], W[:, 1])
        for t in tv:
            Km = fam.kendall_K(th, t)
            zk.append((np.mean(Cv <= t) - Km) / se_binom(Km, N))
        Wm = fam.sample(th, N, rng_for(27, k, 1))
        for a, b in pts:
            Ct = a * b if name == "independence" else float(np.atleast_1d(truth_C(name, th, a, b))[0])
            zm.append((np.mean((Wm[:, 0] <= a) & (Wm[:, 1] <= b)) - Ct) / se_binom(Ct, N))
        ns = min(20000, N)
        tau_s = float(stats.kendalltau(Wm[:ns, 0], Wm[:ns, 1]).statistic)
        tau_t = 0.0 if name == "independence" else TRUTH[name]["tau"](th)
        tol = 3 * math.sqrt(2 * (2 * ns + 5) / (9.0 * ns * (ns - 1)))
        ck("%s module sampler tau" % name, r4(tau_t), r4(tau_s), abs(tau_s - tau_t) <= tol, r4(tol))
        ck("%s z of CDF / survival / K_C / module sampler (max |z|)" % name, "|z| <= 4",
           (r4(np.max(np.abs(zc))), r4(np.max(np.abs(zsv))), r4(np.max(np.abs(zk))), r4(np.max(np.abs(zm)))), True)
        zs += zc + zsv + zk + zm
    zs = np.abs(np.array(zs))
    allow = max(1, int(math.ceil(0.01 * zs.size)))
    ck("all %d comparisons |z| <= 4" % zs.size, "<= 4", r4(zs.max()), zs.max() <= 4.0, 4)
    ck("comparisons with |z| > 3", "<= %d" % allow, int(np.sum(zs > 3)), int(np.sum(zs > 3)) <= allow, "1 %")
    ck.done()


def test_copula_fit_against_own_mle():
    """test_id 28. Spec 4.5: fit (maximum pseudo-likelihood) of every family against own maximisation of the own log density on
    ranks of a sample of 300 (own samplers); loglik and aic fields. Truth: module loglik not below the own maximum by more than 1e-6
    (1e-3 for t); parameters within 1e-4 relative (t: rho within 2e-3); aic = 2 k - 2 loglik; independence (empty, 0, 0)."""
    ck = Checks("copula_fit")
    for k, (name, th) in enumerate(RECOVERY):
        U = ranks01(TRUTH[name]["sample"](th, 300, rng_for(28, k)))
        fam = MC.family(name)
        thm, llm, aicm = fam.fit(U)
        lc = TRUTH[name]["logc"]
        nll = lambda t: -float(np.sum(lc(U[:, 0], U[:, 1], t)))  # noqa: E731
        if name == "student_t":
            best = None
            for nu0 in (4.0, 8.0, 20.0):
                r = optimize.minimize(lambda p: nll([math.tanh(p[0]), 2.0 + math.exp(p[1])]), [math.atanh(0.5), math.log(nu0 - 2)],
                                      method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=4000))
                if best is None or r.fun < best.fun:
                    best = r
            tho = np.array([math.tanh(best.x[0]), 2.0 + math.exp(best.x[1])])
            llo = -best.fun
            ok_p = abs(thm[0] - tho[0]) <= 2e-3
            tol_ll = 1e-3
        else:
            if name == "frank":
                cands = [optimize.minimize_scalar(lambda t: nll([t]), bounds=bd, method="bounded", options=dict(xatol=1e-10))
                         for bd in ((-40.0, -1e-3), (1e-3, 40.0))]
                r = min(cands, key=lambda z: z.fun)
            else:
                r = optimize.minimize_scalar(lambda t: nll([t]), bounds=fam.bounds[0], method="bounded", options=dict(xatol=1e-10))
            tho = np.array([r.x])
            llo = -r.fun
            ok_p = abs(thm[0] - tho[0]) <= 1e-4 * max(1.0, abs(tho[0]))
            tol_ll = 1e-6
        ck("%s loglik not below the own maximum" % name, r4(llo), r4(llm), llm >= llo - tol_ll, tol_ll)
        ck("%s parameters" % name, np.round(tho, 4).tolist(), np.round(thm, 4).tolist(), ok_p)
        ck("%s aic = 2k - 2 loglik; loglik field = loglik(theta)" % name, r4(2 * fam.n_params - 2 * llm), r4(aicm),
           abs(aicm - (2 * fam.n_params - 2 * llm)) < 1e-12 and abs(fam.loglik(thm, U) - llm) < 1e-8 * max(1, abs(llm)))
    th0, ll0, a0 = MC.family("independence").fit(ranks01(rng_for(28, 9).random((50, 2))))
    ck("independence fit", "(empty, 0, 0)", (th0.size, ll0, a0), th0.size == 0 and ll0 == 0.0 and a0 == 0.0)
    ck.done()


def test_parameter_recovery_and_buggy_gumbel_design6():
    """test_id 29. Design test 6 (parameter recovery): each family simulated by the own samplers at Gumbel 2, survival Clayton 1.5,
    Frank 5, Gaussian 0.5, t (0.5, 5), n = 200, 200 replicates, fitted on ranks: medians within 5 % (nu within 30 %). The DAO module's
    corrected gumbel_ll recovers theta = 2 within 5 % on the same samples, its gumbel_ll_buggy (read from the source text in this test
    only) is biased low (median below 0.95 x 2), and the module's Gumbel estimate equals the corrected DAO estimate (1e-4)."""
    ck = Checks("parameter_recovery_design6")
    R = extract_functions(DAO_SRC, ["gumbel_ll", "gumbel_ll_buggy"])
    nrep = reps(200, 40)
    for k, (name, th) in enumerate(RECOVERY):
        fam = MC.family(name)
        est, ok_dao, bug, dmax = [], [], [], 0.0
        for rep in range(nrep):
            U = ranks01(TRUTH[name]["sample"](th, 200, rng_for(29, k, rep)))
            e = fam.fit(U)[0]
            est.append(e)
            if name == "gumbel":
                a = optimize.minimize_scalar(lambda t: R["gumbel_ll"](t, U[:, 0], U[:, 1]), bounds=(1.0001, 20.0), method="bounded",
                                             options=dict(xatol=1e-8)).x
                b = optimize.minimize_scalar(lambda t: R["gumbel_ll_buggy"](t, U[:, 0], U[:, 1]), bounds=(1.0001, 20.0),
                                             method="bounded", options=dict(xatol=1e-8)).x
                ok_dao.append(a); bug.append(b)
                dmax = max(dmax, abs(e[0] - a))
        med = np.median(np.array(est), axis=0)
        ck("%s median estimate (%d reps)" % (name, nrep), th, np.round(med, 4).tolist(), abs(med[0] / th[0] - 1) <= 0.05, "5 %")
        if name == "student_t":
            ck("student_t median nu", th[1], r4(med[1]), abs(med[1] / th[1] - 1) <= 0.30, "30 %")
        if name == "gumbel":
            ck("DAO corrected gumbel_ll median", 2.0, r4(np.median(ok_dao)), abs(np.median(ok_dao) / 2 - 1) <= 0.05, "5 %")
            ck("DAO gumbel_ll_buggy biased low", "< 1.9", r4(np.median(bug)), np.median(bug) < 1.9)
            ck("module Gumbel estimate = corrected DAO estimate (max diff)", 0, "%.1e" % dmax, dmax <= 1e-4, 1e-4)
    ck.done()


def test_family_recovery_design6():
    """test_id 30. Design test 6 (family recovery): AIC over the six families selects the true family or names it as the structural
    alternative in at least 70 % of replicates at n = 200 (200 per family) and 90 % at n = 1,000 (100 per family), pooled over the
    five families (own samplers, ranks); per-family shares recorded."""
    ck = Checks("family_recovery_design6")
    for n, nrep, lim in ((200, reps(200, 30), 0.70), (1000, reps(100, 10), 0.90)):
        hits = tot = 0
        per = []
        for k, (name, th) in enumerate(RECOVERY):
            h = 0
            for rep in range(nrep):
                U = ranks01(TRUTH[name]["sample"](th, n, rng_for(30, k, rep * 10 + (n == 1000))))
                s = MC.select_family(U, list(MC.FAMILY_NAMES))
                h += (s.family == name) or (s.alternative == name)
            per.append((name, r4(h / nrep)))
            hits += h
            tot += nrep
        ck("n = %d per-family shares (recorded)" % n, "", per, True)
        ck("n = %d pooled share" % n, ">= %.2f" % lim, r4(hits / tot), hits / tot >= lim, "design")
    ck.done()


# ================================================================================================ tests: tail class (4.5)
def test_empirical_chi_chibar_formulas_and_known_values():
    """test_id 31. Spec 4.5 (Coles et al. 1999): empirical_chi_chibar against the formulas written here (C_n = share of pairs with both
    coordinates <= u; chi = 2 - log C_n/log u; chi-bar = 2 log(1 - u)/log(1 - 2u + C_n) - 1; delta-method se from the binomial variance
    C_n(1 - C_n)/n); tail_class bounds = estimate -+ z_0.95 se (90 %); large-sample truths on 10^6 pairs: Gumbel theta = 2 has
    chi(u) = 2 - 2^(1/2) at every u; independence chi = chi-bar = 0; Gaussian rho = 0.5 chi-bar(0.90) from the own quadrature CDF.
    Truth: formulas to 1e-12; large-sample values within 3 se."""
    ck = Checks("chi_chibar")
    U = ranks01(sample_gauss(0.6, 500, rng_for(31)))   # uniform margins (tester correction: a power transform broke them)
    n = U.shape[0]
    for u in (0.8, 0.9):
        chi, se, cb, secb, Cn = MC.empirical_chi_chibar(U, u)
        Ct = float(np.mean((U[:, 0] <= u) & (U[:, 1] <= u)))
        var = Ct * (1 - Ct) / n
        q = 1 - 2 * u + Ct
        tr = (2 - math.log(Ct) / math.log(u), math.sqrt(var) / (Ct * abs(math.log(u))), 2 * math.log(1 - u) / math.log(q) - 1,
              abs(2 * math.log(1 - u) / (q * math.log(q) ** 2)) * math.sqrt(var), Ct)
        e = max(abs(a - b) for a, b in zip((chi, se, cb, secb, Cn), tr))
        ck("u = %.2f chi, se, chi-bar, se, C_n" % u, tuple(r4(t) for t in tr), "max diff %.1e" % e, e < 1e-12, 1e-12)
    tc = MC.tail_class(U)
    z = stats.norm.ppf(0.95)
    chi, se, cb, secb, _ = MC.empirical_chi_chibar(U, 0.9)
    e = max(abs(tc["chi_090_lo"] - (chi - z * se)), abs(tc["chi_090_hi"] - (chi + z * se)), abs(tc["chibar_090_lo"] - (cb - z * secb)))
    ck("tail_class 90 % bounds = estimate -+ z se", 0, "%.1e" % e, e < 1e-12, 1e-12)
    N = reps(10 ** 6, 2 * 10 ** 5)
    W = TRUTH["gumbel"]["sample"]([2.0], N, rng_for(31, 1))
    for u in (0.8, 0.9):
        chi, se, _, _, _ = MC.empirical_chi_chibar(W, u)
        ck("Gumbel 2 chi(%.1f)" % u, r4(2 - math.sqrt(2)), r4(chi), abs(chi - (2 - math.sqrt(2))) <= 3 * se, "3 se = %.4f" % (3 * se))
    Wi = rng_for(31, 2).random((N, 2))
    chi, se, cb, secb, _ = MC.empirical_chi_chibar(Wi, 0.9)
    ck("independence chi(0.9), chi-bar(0.9)", (0, 0), (r4(chi), r4(cb)), abs(chi) <= 3 * se and abs(cb) <= 3 * secb, "3 se")
    Wg = sample_gauss(0.5, N, rng_for(31, 3))
    Cg = float(truth_C("gaussian", [0.5], 0.9, 0.9)[0])
    cbt = 2 * math.log(0.1) / math.log(1 - 1.8 + Cg) - 1
    _, _, cb, secb, _ = MC.empirical_chi_chibar(Wg, 0.9)
    ck("Gaussian 0.5 chi-bar(0.9)", r4(cbt), r4(cb), abs(cb - cbt) <= 3 * secb, "3 se = %.4f" % (3 * secb))
    ck.done()


def test_tail_class_eta_definition():
    """test_id 32. Spec 4.5, design open definition tail_class: eta = GPD shape of T = min(-1/log U, -1/log V) above its 0.80 quantile
    (own MLE), 90 % profile-likelihood interval (own profile over log sigma), admission = eta interval includes 1 and chi(0.90) lower
    bound above 0; below 20 exceedances eta undetermined and admission on the chi bound alone. Truth: eta within 1e-4, bounds within
    1e-3, rules exact."""
    ck = Checks("tail_class_eta")
    U = ranks01(sample_gauss(0.5, 1000, rng_for(32)))
    tc = MC.tail_class(U)
    T = np.minimum(-1.0 / np.log(U[:, 0]), -1.0 / np.log(U[:, 1]))
    uT = np.quantile(T, 0.8)
    y = T[T > uT] - uT
    ck("exceedance count", y.size, tc["n_exc"], tc["n_exc"] == y.size)
    lo, hi, xi_o = own_profile_xi_interval(y, 0.90)
    ck("eta = own GPD MLE shape", r4(xi_o), r4(tc["eta"]), abs(tc["eta"] - xi_o) <= 1e-4 and tc["eta_method"] == "mle", 1e-4)
    ok_b = abs(tc["eta_lo"] - lo) <= 1e-3 and ((np.isinf(hi) and np.isinf(tc["eta_hi"])) or abs(tc["eta_hi"] - hi) <= 1e-3)
    ck("eta 90 % profile interval", (r4(lo), r4(hi)), (r4(tc["eta_lo"]), r4(tc["eta_hi"])), ok_b, 1e-3)
    rule = bool(tc["eta_lo"] <= 1.0 <= tc["eta_hi"] and tc["chi_090_lo"] > 0)
    ck("admission rule", rule, tc["admit_tail_dependent"], tc["admit_tail_dependent"] == rule)
    U60 = ranks01(sample_gauss(0.5, 60, rng_for(32, 1)))
    t60 = MC.tail_class(U60)
    rule60 = bool(np.isfinite(t60["chi_090_lo"]) and t60["chi_090_lo"] > 0)
    ck("n = 60 (12 exceedances): eta undetermined, chi bound alone", (False, rule60), (t60["eta_determined"], t60["admit_tail_dependent"]),
       (not t60["eta_determined"]) and t60["admit_tail_dependent"] == rule60)
    ck.done()


def test_tail_class_design7():
    """test_id 33. Design test 7: Gumbel theta = 2 (chi = 0.586) at n = 300: tail-dependent families admitted (eta interval includes 1 and
    chi(0.90) lower bound above 0) in at least 90 % of 200 replicates; Gaussian rho = 0.5 (eta = 0.75) at n = 2,000: eta interval
    excludes 1 in at least 90 % of 200 replicates; the coverage of eta = 0.75 is recorded (nominal 90 %). Own samplers, ranks."""
    ck = Checks("tail_class_design7")
    nG, nN = reps(200, 40), reps(200, 40)
    adm = sum(MC.tail_class(ranks01(TRUTH["gumbel"]["sample"]([2.0], 300, rng_for(33, r))))["admit_tail_dependent"] for r in range(nG))
    ck("Gumbel 2, n = 300: admitted share", ">= 0.90", r4(adm / nG), adm / nG >= 0.90, "design")
    exc = cov = 0
    for r in range(nN):
        tc = MC.tail_class(ranks01(sample_gauss(0.5, 2000, rng_for(33, r, 1))))
        exc += not (tc["eta_lo"] <= 1.0 <= tc["eta_hi"])
        cov += tc["eta_lo"] <= 0.75 <= tc["eta_hi"]
    ck("Gaussian 0.5, n = 2,000: interval excludes 1", ">= 0.90", r4(exc / nN), exc / nN >= 0.90, "design")
    ck("Gaussian 0.5, n = 2,000: coverage of eta = 0.75 (recorded)", "about 0.90", r4(cov / nN), True)
    ck.done()


# ================================================================================================ tests: admissibility and selection (4.5)
def _perm_null(U, rng, B=199):
    """Permutation null of Kendall's tau of a sample (known null for an independent sample; stands in for the N1 replicates)."""
    return np.array([stats.kendalltau(U[:, 0], rng.permutation(U[:, 1])).statistic for _ in range(B)])


def test_tau_null_p_and_admissibility_design9():
    """test_id 34. Design test 9, spec 4.5: tau_null_p is the one-sided mid-p [1 + #(tau_b > tau) + 0.5 #(tau_b = tau)]/(B + 1) over the
    finite null values; an independent sample with its permutation null yields the restricted set (independence, Frank, Gaussian) and
    independence stays unless a family lowers AIC by more than 2; the share of independent samples called significant is 0.05 +- 3 se
    (200 samples); a tau 0.3 Gumbel sample yields the full set, reduced by the tail class when not admitted; no null -> full set."""
    ck = Checks("admissibility_design9")
    ck("mid-p by hand (0.2 against [0.1, 0.2, 0.3, 0.2, nan])", 0.6, MC.tau_null_p(0.2, [0.1, 0.2, 0.3, 0.2, np.nan]),
       abs(MC.tau_null_p(0.2, [0.1, 0.2, 0.3, 0.2, np.nan]) - 0.6) < 1e-15)
    ck("mid-p NaN cases", ("nan", "nan"), (MC.tau_null_p(np.nan, [0.1]), MC.tau_null_p(0.1, [])),
       np.isnan(MC.tau_null_p(np.nan, [0.1])) and np.isnan(MC.tau_null_p(0.1, [])))
    restricted = ["independence", "frank", "gaussian"]
    for j in range(20):   # scenario: the first seed whose independent sample is not significant (about 5 % of seeds are)
        Ui = ranks01(rng_for(34, j, 4).random((150, 2)))
        null_i = _perm_null(Ui, rng_for(34, j, 5))
        p_i = MC.tau_null_p(stats.kendalltau(Ui[:, 0], Ui[:, 1]).statistic, null_i)
        if p_i > 0.05:
            break
    ck("scenario: independent sample not significant (seed %d)" % j, "> 0.05", r4(p_i), p_i > 0.05)
    cands = MC.admissibility(Ui, null_i)
    ck("restricted candidate set", restricted, cands, cands == restricted)
    s = MC.select_family(Ui, cands)
    amin = min(a for k, a in s.aic.items() if k != "independence")
    exp = "independence" if amin > -2.0 else min(s.aic, key=s.aic.get)
    ck("independence stays unless AIC falls below -2", exp, s.family, s.family == exp)
    nS = reps(200, 50)
    sig = 0
    for r in range(nS):
        U = ranks01(rng_for(34, r, 2).random((150, 2)))
        sig += MC.admissibility(U, _perm_null(U, rng_for(34, r, 3))) != restricted
    ck("share significant under independence (%d samples)" % nS, "0.05 +- %.3f" % (3 * se_binom(0.05, nS)), r4(sig / nS),
       abs(sig / nS - 0.05) <= 3 * se_binom(0.05, nS), "3 se")
    Ug = ranks01(TRUTH["gumbel"]["sample"]([1.0 / 0.7], 300, rng_for(34, 1)))
    null_g = _perm_null(Ug, rng_for(34, 1, 1))
    p_g = MC.tau_null_p(stats.kendalltau(Ug[:, 0], Ug[:, 1]).statistic, null_g)
    ck("scenario: tau 0.3 Gumbel sample significant", "<= 0.05", r4(p_g), p_g <= 0.05)
    ck("full set without tail information", list(MC.FAMILY_NAMES), MC.admissibility(Ug, null_g), MC.admissibility(Ug, null_g) == list(MC.FAMILY_NAMES))
    tc = MC.tail_class(Ug)
    exp_t = list(MC.FAMILY_NAMES) if tc["admit_tail_dependent"] else restricted
    ck("full set subject to the tail class", exp_t, MC.admissibility(Ug, null_g, tail=tc), MC.admissibility(Ug, null_g, tail=tc) == exp_t)
    got = MC.admissibility(Ug, null_g, tail={"admit_tail_dependent": False})
    ck("tail-dependent families removed when not admitted", restricted, got, got == restricted)
    ck("no null given: full set", list(MC.FAMILY_NAMES), MC.admissibility(Ug, None), MC.admissibility(Ug, None) == list(MC.FAMILY_NAMES))
    ck.done()


def test_select_family_rules():
    """test_id 35. Spec 4.5 and the design's AIC rules as documented by the module: per candidate the AIC of its own fit; independence
    stays unless another family lowers AIC by more than 2; the structural range when the best tail-dependent and the best
    tail-independent candidates lie within 2 AIC units, the alternative being the best of the other class. 40 samples (Gaussian
    rho 0, 0.1, 0.2, 0.5; n = 150), restricted and full sets. Truth: the rules applied to the AIC values, exact."""
    ck = Checks("select_family_rules")
    mism = aic_err = 0
    for rep in range(reps(40, 12)):
        r = (0.0, 0.1, 0.2, 0.5)[rep % 4]
        U = ranks01(sample_gauss(r, 150, rng_for(35, rep)))
        for cands in (list(MC.RESTRICTED_CANDIDATES), list(MC.FAMILY_NAMES)):
            s = MC.select_family(U, cands)
            for nm in cands:
                aic_err += abs(s.aic[nm] - MC.family(nm).fit(U)[2]) > 1e-9
            aic = s.aic
            best = min(aic, key=aic.get)
            exp = "independence" if best != "independence" and aic[best] > aic["independence"] - 2.0 else best
            dep = {k: a for k, a in aic.items() if k in MC.TAIL_DEPENDENT}
            ind = {k: a for k, a in aic.items() if k in MC.TAIL_INDEPENDENT}
            structural = bool(dep and ind and abs(min(dep.values()) - min(ind.values())) <= 2.0)
            other = (min(ind, key=ind.get) if exp in MC.TAIL_DEPENDENT else min(dep, key=dep.get)) if (dep and ind) else None
            alt = other if structural and other != exp else None
            mism += (s.family != exp) or (s.alternative != alt) or (s.structural_range != structural) or not np.array_equal(s.theta, s.params[exp])
    ck("selections follow the documented rules", 0, mism, mism == 0)
    ck("AIC per candidate = fit AIC", 0, aic_err, aic_err == 0)
    ck.done()


def test_independence_kept_under_independence():
    """test_id 36. Spec 4.5 (not significant: independence stays unless another family lowers AIC by more than 2): under independence
    (n = 150, 200 samples) the restricted-set selection keeps independence with probability P(max of the Frank and Gaussian likelihood
    ratio statistics <= 4), between 0.909 and 0.954 for two chi-square(1) statistics; truth: share at least 0.909 - 3 se."""
    ck = Checks("independence_kept")
    n = reps(200, 50)
    kept = sum(MC.select_family(ranks01(rng_for(36, r).random((150, 2))), list(MC.RESTRICTED_CANDIDATES)).family == "independence"
               for r in range(n))
    lim = 0.909 - 3 * se_binom(0.909, n)
    ck("independence kept share", ">= %.3f" % lim, r4(kept / n), kept / n >= lim, "3 se")
    ck.done()


# ================================================================================================ tests: goodness of fit (4.5)
def test_cvm_statistic_and_gof_filter():
    """test_id 37. Spec 4.5: cvm_statistic = sum_i [C_n(U_i) - C_theta(U_i)]^2 by brute force (Genest et al. 2009); gof_filter =
    Benjamini-Hochberg at 0.05 over the finite p-values (own step-up), NaN never rejected; hand vector [0.001, 0.2, 0.01, 0.04, nan,
    0.03] -> rejected [T, F, T, T, F, T]. Truth: exact."""
    ck = Checks("cvm_statistic_gof_filter")
    U = ranks01(TRUTH["frank"]["sample"]([5.0], 60, rng_for(37)))
    brute = 0.0
    for i in range(60):
        Cn = np.mean((U[:, 0] <= U[i, 0]) & (U[:, 1] <= U[i, 1]))
        brute += (Cn - frank_C(U[i, 0], U[i, 1], 5.0)) ** 2
    m = MC.cvm_statistic(U, MC.family("frank"), [5.0])
    ck("S_n by brute force", r4(brute), r4(m), abs(m - brute) < 1e-12, 1e-12)
    p = np.array([0.001, 0.2, 0.01, 0.04, np.nan, 0.03])
    got = MC.gof_filter(p, 0.05).tolist()
    ck("hand vector", [True, False, True, True, False, True], got, got == [True, False, True, True, False, True])
    pr = rng_for(37, 1).random(80) ** 4
    pr[::13] = np.nan
    ck("random p-values against own step-up", True, "match", np.array_equal(MC.gof_filter(pr, 0.05), own_bh_reject(pr, 0.05)))
    ck.done()


def test_multiplier_process_definition():
    """test_id 38. Spec 4.5 (Kojadinovic, Yan and Holmes 2011): cvm_multiplier against the own multiplier test ref_multiplier with the
    same multipliers (Gumbel 2, Frank 5, Gaussian 0.5, t (0.5, 5); n = 150; M = 1,000; the design's score influence). The multiplier
    replicates must reproduce the CENTRED empirical copula process, n^-1/2 sum_k Z_k [1(U_k <= u) - C_n(u)] and likewise for the
    margins; without centring every replicate carries the extra variance of the mean terms and the p-values are inflated. Truth:
    S_n equal to cvm_statistic (1e-12) and p within 0.03 of the reference."""
    ck = Checks("multiplier_definition")
    for k, (name, th) in enumerate(RECOVERY[:1] + RECOVERY[2:]):
        U = ranks01(TRUTH[name]["sample"](th, 150, rng_for(38, k)))
        thf = MC.family(name).fit(U)[0]
        Sm, pm = MC.cvm_multiplier(U, name, thf, 1000, rng_for(38, k, 1))
        Sr, pr = ref_multiplier(U, name, thf, 1000, rng_for(38, k, 1))
        Sc = MC.cvm_statistic(U, MC.family(name), thf)
        ck("%s S_n = cvm_statistic" % name, r4(Sc), r4(Sm), abs(Sm - Sc) <= 1e-12 * max(1, Sc) and abs(Sr - Sc) <= 1e-12 * max(1, Sc))
        ck("%s p against the centred reference" % name, r4(pr), r4(pm), abs(pm - pr) <= 0.03, 0.03)
    ck.done()


def test_multiplier_size_power_design8():
    """test_id 39. Design test 8 (multiplier): size under the true family (n = 150, Gumbel 2 and t (0.5, 5), 200 replicates, M = 1,000):
    rejection at 0.05 within 0.05 +- 3 se, for the module and, as the check of the tester's truth, for the centred reference; power
    against a Clayton (theta = 2) sample fitted as Gumbel at n = 300 (100 replicates): at least 0.50."""
    ck = Checks("multiplier_design8")
    n = reps(200, 40)
    for k, (name, th) in enumerate((("gumbel", [2.0]), ("student_t", [0.5, 5.0]))):
        rm = rr = 0
        for r in range(n):
            U = ranks01(TRUTH[name]["sample"](th, 150, rng_for(39, k, r)))
            thf = MC.family(name).fit(U)[0]
            rm += MC.cvm_multiplier(U, name, thf, 1000, rng_for(39, k, r * 2 + 1))[1] <= 0.05
            rr += ref_multiplier(U, name, thf, 1000, rng_for(39, k, r * 2 + 1))[1] <= 0.05
        tol = 3 * se_binom(0.05, n)
        ck("%s module size (%d reps)" % (name, n), "0.05 +- %.3f" % tol, r4(rm / n), abs(rm / n - 0.05) <= tol, "3 se")
        ck("%s centred reference size (tester truth check)" % name, "0.05 +- %.3f" % tol, r4(rr / n), abs(rr / n - 0.05) <= tol, "3 se")
    npw = reps(100, 20)
    rej = 0
    for r in range(npw):
        U = ranks01(1.0 - sample_sclayton(2.0, 300, rng_for(39, 5, r)))
        thf = MC.family("gumbel").fit(U)[0]
        rej += MC.cvm_multiplier(U, "gumbel", thf, 1000, rng_for(39, 6, r))[1] <= 0.05
    ck("power: Clayton 2 fitted as Gumbel, n = 300", ">= 0.50", r4(rej / npw), rej / npw >= 0.50, "design")
    ck.done()


def test_parametric_cvm_size_design8():
    """test_id 40. Design test 8 (parametric bootstrap, Genest et al. 2009): Gumbel 2, n = 150, B = 100, 200 replicates: rejection at
    0.05 within 0.05 +- 3 se; every p-value on the grid (c + 0.5)/(B + 1)."""
    ck = Checks("parametric_cvm_design8")
    n, B = reps(200, 30), reps(100, 50)
    rej, grid_ok = 0, True
    for r in range(n):
        U = ranks01(TRUTH["gumbel"]["sample"]([2.0], 150, rng_for(40, r)))
        thf = MC.family("gumbel").fit(U)[0]
        p = MC.cvm_parametric(U, "gumbel", thf, B, rng_for(40, r, 1))
        c = p * (B + 1) - 0.5
        grid_ok &= abs(c - round(c)) < 1e-9
        rej += p <= 0.05
    tol = 3 * se_binom(0.05, n)
    ck("size (%d reps, B = %d)" % (n, B), "0.05 +- %.3f" % tol, r4(rej / n), abs(rej / n - 0.05) <= tol, "3 se")
    ck("p on the (c + 0.5)/(B + 1) grid", True, bool(grid_ok), grid_ok)
    ck.done()


# ================================================================================================ tests: Heffernan and Tawn (4.5)
def test_heffernan_tawn():
    """test_id 41. Spec 4.5 (Heffernan and Tawn 2004, Laplace margins). Definitions: Laplace transform; threshold = the q quantile of the
    conditioning column; residuals Z = (X - alpha Y)/Y^beta; the fitted normal pseudo-likelihood not improvable by an own optimiser by
    more than 1e-3; constraints. Joint survival on 50,000 Gumbel theta = 2 pairs against the analytic 1 - 2q + q^(2^(1/2)) at q = 0.95
    and 0.98 (tolerances 15 % and 20 %: an asymptotic model fitted above 0.90 plus sampling error, about 3 sd); below the model threshold
    the empirical part lies inside the result and the simulated part below 0.5 exp(-u_lap); q <= 0.5 refused."""
    ck = Checks("heffernan_tawn")
    Ut = np.array([0.01, 0.3, 0.5, 0.7, 0.99])
    Lt = np.where(Ut < 0.5, np.log(2 * Ut), -np.log(2 * (1 - Ut)))
    ck("Laplace transform", np.round(Lt, 4).tolist(), np.round(MC._laplace(Ut), 4).tolist(), np.allclose(MC._laplace(Ut), Lt, atol=1e-15))
    N = reps(50000, 20000)
    U = ranks01(TRUTH["gumbel"]["sample"]([2.0], N, rng_for(41)))
    f = MC.heffernan_tawn_fit(U, 0.90)
    L = np.where(U < 0.5, np.log(2 * U), -np.log(2 * (1 - U)))
    y, x = L[:, 1], L[:, 0]
    u = float(np.quantile(y, 0.9))
    sel = y > u
    Z = (x[sel] - f.alpha * y[sel]) / y[sel] ** f.beta
    ck("threshold and exceedances", (r4(u), int(sel.sum())), (r4(f.u_lap), f.n_exc), abs(f.u_lap - u) < 1e-12 and f.n_exc == int(sel.sum()))
    ck("residuals", 0, "%.1e" % float(np.max(np.abs(np.sort(Z) - np.sort(f.Z)))), np.allclose(np.sort(Z), np.sort(f.Z), atol=1e-12))
    ys, xs = y[sel], x[sel]

    def nll(p):
        a, b, mu, ls = p
        if not (-1 < a < 1 and b < 1):
            return 1e10
        sd = ys ** b * math.exp(ls)
        return float(np.sum(np.log(sd) + 0.5 * ((xs - a * ys - ys ** b * mu) / sd) ** 2))
    pm = [f.alpha, f.beta, f.mu, f.log_sigma]
    best = min((optimize.minimize(nll, s0, method="Nelder-Mead", options=dict(maxiter=8000, xatol=1e-8, fatol=1e-10))
                for s0 in (pm, [0.5, 0.3, 0.0, 0.0], [0.9, 0.0, 0.5, -0.5])), key=lambda r: r.fun)
    ck("pseudo-likelihood at the module's parameters", r4(best.fun), r4(nll(pm)), nll(pm) <= best.fun + 1e-3, 1e-3)
    ck("constraints -1 < alpha < 1, beta < 1", True, (r4(f.alpha), r4(f.beta)), -1 < f.alpha < 1 and f.beta < 1)
    for q, tol in ((0.95, 0.15), (0.98, 0.20)):
        truth = 1 - 2 * q + q ** (2 ** 0.5)
        est = MC.ht_joint_survival(f, U, q, q, 200000, rng_for(41, 0, 1))
        ck("joint survival at q = %.2f" % q, r4(truth), r4(est), abs(est / truth - 1) <= tol, "%d %%" % int(tol * 100))
    est2 = MC.ht_joint_survival(f, U, 0.85, 0.85, 50000, rng_for(41, 0, 2))
    between = float(np.mean((U[:, 1] > 0.85) & (U[:, 1] <= 0.90) & (U[:, 0] > 0.85)))
    ck("below the threshold: empirical part + simulated part", "[%.4f, %.4f]" % (between, between + 0.5 * math.exp(-f.u_lap)), r4(est2),
       between <= est2 <= between + 0.5 * math.exp(-f.u_lap))
    try:
        MC.ht_joint_survival(MC.heffernan_tawn_fit(U[:5000], 0.3), U[:5000], 0.9, 0.9, 1000, rng_for(41, 0, 3))
        refused = False
    except ValueError:
        refused = True
    ck("threshold below the Laplace median refused", True, refused, refused)
    ck.done()


# ================================================================================================ tests: pair chain (4.5, design 5)
def test_fit_pair_chain():
    """test_id 42. Design 5 fit_pair: rows with NaN dropped; U = ranks/(n + 1) (no ties); tau = Kendall tau of U; tau_p = own mid-p
    against the given null; tail class equal to tail_class(U); candidates = the admissibility rule; selected family among them with
    its parameters; F_H truncated at u_dep_H >= u_m, F_Q mixed; multiplier results for the selected family with S_n = cvm_statistic;
    joint_survival_uniform = the family survival; n = 29 not fitted with the reason, n = 30 fitted (spec 4.5: n >= 30)."""
    ck = Checks("fit_pair_chain")
    W = TRUTH["gumbel"]["sample"]([2.0], 400, rng_for(42))
    Q = stats.genpareto.ppf(W[:, 0], 0.1, scale=50.0) + 100.0
    H = stats.genpareto.ppf(W[:, 1], 0.05, scale=0.2) + 0.5
    X = np.column_stack([Q, H])
    Xn = np.vstack([X, [[np.nan, 1.0], [150.0, np.nan], [np.nan, np.nan]]])
    mQ = SimpleNamespace(u=float(np.quantile(Q, 0.3)), sigma=40.0, xi=0.1)
    mH = SimpleNamespace(u=0.45, sigma=0.2, xi=0.05)
    U0 = ranks01(X)
    null = _perm_null(U0, rng_for(42, 0, 1))
    pf = MC.fit_pair(Xn, (mQ, mH), null, dict(cond="H", u_dep_H=0.5, multiplier=True, M_mult=300), rng_for(42, 0, 2))
    ck("n after dropping NaN rows, fitted", (400, True), (pf.n, pf.fitted), pf.n == 400 and pf.fitted)
    ck("U = ranks / (n + 1)", True, bool(np.allclose(pf.U, U0, atol=1e-15)), np.allclose(pf.U, U0, atol=1e-15))
    tau = float(stats.kendalltau(U0[:, 0], U0[:, 1]).statistic)
    ck("tau and its mid-p", (r4(tau), r4(MC.tau_null_p(tau, null))), (r4(pf.tau), r4(pf.tau_p)),
       abs(pf.tau - tau) < 1e-12 and abs(pf.tau_p - MC.tau_null_p(tau, null)) < 1e-15 and pf.tau_tested)
    tc = MC.tail_class(U0)
    ck("tail class of U", (r4(tc["eta"]), tc["admit_tail_dependent"]), (r4(pf.tail["eta"]), pf.tail["admit_tail_dependent"]),
       abs(pf.tail["eta"] - tc["eta"]) < 1e-12 and pf.tail["admit_tail_dependent"] == tc["admit_tail_dependent"])
    exp_c = (list(MC.FAMILY_NAMES) if tc["admit_tail_dependent"] else ["independence", "frank", "gaussian"]) if pf.tau_p <= 0.05 \
        else ["independence", "frank", "gaussian"]
    ck("candidates", exp_c, pf.candidates, pf.candidates == exp_c)
    ck("selected family among the candidates, its parameters", True, (pf.family, np.round(pf.theta, 4).tolist()),
       pf.family in pf.candidates and np.array_equal(pf.theta, pf.selection.params[pf.family]))
    ck("F_H truncated at u_dep_H, F_Q mixed", ("truncated", 0.5, "mixed"), (pf.F_H.mode, pf.F_H.t, pf.F_Q.mode),
       pf.F_H.mode == "truncated" and pf.F_H.t == 0.5 and pf.F_Q.mode == "mixed")
    cv = pf.cvm["selected"]
    Sc = MC.cvm_statistic(pf.U, MC.family(pf.family), pf.theta)
    ck("multiplier result for the selected family", (pf.family, r4(Sc)), (cv["family"], r4(cv["Sn"])),
       cv["family"] == pf.family and abs(cv["Sn"] - Sc) < 1e-12 and 0 < cv["p"] < 1)
    js = float(np.atleast_1d(MC.family(pf.family).survival(pf.theta, 0.9, 0.9))[0])
    ck("joint_survival_uniform = family survival", r4(js), r4(pf.joint_survival_uniform(0.9, 0.9)), abs(pf.joint_survival_uniform(0.9, 0.9) - js) < 1e-15)
    p29 = MC.fit_pair(X[:29], (mQ, mH), null, None, rng_for(42, 0, 3))
    p30 = MC.fit_pair(X[:30], (mQ, mH), null, None, rng_for(42, 0, 4))
    ck("n = 29 refused, n = 30 fitted", (False, "n below 30", True), (p29.fitted, p29.reason, p30.fitted),
       (not p29.fitted) and p29.reason == "n below 30" and p29.U.shape == (0, 2) and p30.fitted)
    ck.done()


def test_fit_pair_tau_matches_n1_null_statistic_with_ties():
    """test_id 43. Spec 4.5 with 4.2 item 3: the sample tau tested against its N1 null must be the statistic of the null replicates,
    tau_SH or tau_SQ = Kendall tau-b on the (Q, H) pairs (events.tau_peaks, ties corrected). Conditioning samples carry ties in Q_win
    (one long flood serving several storms). Truth: PairFit.tau equals scipy tau-b of the raw sample within 1e-9 on a sample with
    tied Q values; the mid-p against a tau-b null is recorded for both statistics."""
    ck = Checks("fit_pair_tau_ties")
    W = sample_gauss(0.4, 200, rng_for(43))
    Q = 10.0 + np.round(stats.norm.ppf(W[:, 0]) * 3.0) / 3.0
    H = W[:, 1]
    X = np.column_stack([Q, H])
    tie_share = 1.0 - np.unique(Q).size / Q.size
    rngn = rng_for(43, 0, 1)
    null_b = np.array([stats.kendalltau(Q, rngn.permutation(H)).statistic for _ in range(199)])
    pf = MC.fit_pair(X, None, null_b, dict(cond="H"), rng_for(43, 0, 2))
    tau_b = float(stats.kendalltau(Q, H).statistic)
    ck("sample with ties in Q (share of tied values recorded)", "ties", r4(tie_share), tie_share > 0.5)
    ck("PairFit.tau = tau-b of the raw pairs (N1 statistic)", r4(tau_b), r4(pf.tau), abs(pf.tau - tau_b) <= 1e-9, 1e-9)
    ck("mid-p with tau-b / with the module tau (recorded)", r4(MC.tau_null_p(tau_b, null_b)), r4(pf.tau_p), True)
    ck.done()


def test_fit_pair_significant_case_lowest_aic_spec():
    """test_id 44. Spec 4.5: "If not significant at 0.05, candidates are independence, Frank and Gaussian, and independence stays unless
    another family lowers AIC by more than 2. Otherwise the candidates are independence, Gumbel, survival Clayton, Frank, Gaussian and
    Student t. Selection and fit: maximum pseudo-likelihood; lowest AIC." Scenario: tau significant against its null and the lowest
    candidate AIC between -2 and 0 (a weakly dependent Gaussian sample, n = 100, first seed found). Truth: the selected family is the
    candidate with the lowest AIC (independence at AIC 0 not preferred)."""
    ck = Checks("fit_pair_lowest_aic")
    null_sig = np.full(199, -0.9)
    found = None
    for k in range(3000):
        U0 = ranks01(sample_gauss(0.12, 100, rng_for(44, k)))
        pf = MC.fit_pair(U0, None, null_sig, dict(cond="H"), rng_for(44, k, 1))
        aic = {c: pf.selection.aic[c] for c in pf.candidates}
        low = min(aic, key=aic.get)
        if pf.tau_p <= 0.05 and low != "independence" and -2.0 < aic[low] < -0.2:
            found = (k, pf, aic, low)
            break
    ck("scenario found (significant tau, lowest AIC in (-2, 0))", True, None if found is None else (found[0], found[3], r4(found[2][found[3]])),
       found is not None)
    if found is not None:
        k, pf, aic, low = found
        ck("selected family = lowest AIC among the candidates", low, pf.family, pf.family == low)
    ck.done()


# ================================================================================================ house rules
def test_house_rules_and_constants():
    """test_id 45. House rules and the design constants: no U+2013 or U+2014 in the module or this file; module docstring names purpose,
    spec sections, inputs, outputs, usage, D9; every public top-level function and class of the module has a docstring; the module
    imports no sibling module (events, inference, jrp, runner, common_*); gumbel_ll_buggy never referenced by the module's code; no
    file opened by the module; constants of design 2 and D12; tables/ unchanged since the start of this test module."""
    ck = Checks("house_rules")
    src_m = open(MC.__file__, encoding="utf-8").read()
    src_t = open(os.path.abspath(__file__), encoding="utf-8").read()
    bad = [nm for nm, s in (("marginals_copulas.py", src_m), ("test_marginals_copulas.py", src_t)) if ("\u2013" in s or "\u2014" in s)]
    ck("no U+2013 or U+2014", [], bad, not bad)
    doc = MC.__doc__ or ""
    ok = all(w in doc for w in ("Purpose", "Spec sections", "Inputs", "Outputs", "Usage", "4.4", "4.5", "D9"))
    ck("module docstring sections", True, ok, ok)
    tree = ast.parse(src_m)
    nodoc = [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and not n.name.startswith("_")
             and not ast.get_docstring(n)]
    ck("public functions and classes with docstrings", [], nodoc, not nodoc)
    imports = []
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom):
            imports.append((n.module or "") + ":" + ",".join(a.name for a in n.names))
        elif isinstance(n, ast.Import):
            imports += [a.name for a in n.names]
    sib = [i for i in imports if any(s in i for s in ("events", "inference", "jrp", "runner", "common_"))]
    ck("no sibling imports", [], sib, not sib)
    refs = [n for n in ast.walk(tree) if (isinstance(n, ast.Name) and n.id == "gumbel_ll_buggy")
            or (isinstance(n, ast.Attribute) and n.attr == "gumbel_ll_buggy")]
    ck("gumbel_ll_buggy not referenced in code", 0, len(refs), not refs)
    opens = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Call) and ((isinstance(n.func, ast.Name) and n.func.id == "open")
             or (isinstance(n.func, ast.Attribute) and n.func.attr in ("load", "loadtxt", "genfromtxt", "read_csv")))]
    ck("no file opened by the module", [], opens, not opens)
    consts = dict(CV_DRAWS=(MC.CV_DRAWS, 1000), M_MULT=(MC.M_MULT, 1000), B_PCVM=(MC.B_PCVM, 500), PROFILE_LEVEL=(MC.PROFILE_LEVEL, 0.95),
                  ETA_LEVEL=(MC.ETA_LEVEL, 0.90), Q_TAIL=(MC.Q_TAIL, 0.80), MIN_EXC_TAIL=(MC.MIN_EXC_TAIL, 20),
                  MIN_N_COPULA=(MC.MIN_N_COPULA, 30), AIC_MARGIN=(MC.AIC_MARGIN, 2.0), PWM_MIN_EXC=(MC.PWM_MIN_EXC, 10),
                  XI_FLOOR=(MC.XI_FLOOR, -0.95), R_H=(MC.R_H, 3))
    badc = {k: v for k, v in consts.items() if v[0] != v[1]}
    ck("design constants", "as design 2 and D12", badc, not badc)
    probs_ok = MC.CV_PROBS.size == 20 and np.allclose(MC.CV_PROBS, np.round(0.90 + 0.005 * np.arange(20), 3)) and \
        np.allclose(MC.CV_PROBS, np.array(p2lib.CV_PROBS))
    ck("CV grid 0.900 to 0.995 step 0.005 (G1-5)", True, (MC.CV_PROBS[0], MC.CV_PROBS[-1], MC.CV_PROBS.size), probs_ok)
    now = _tables_fingerprint()
    ck("tables/ unchanged (%d files)" % len(now), len(TABLES_AT_IMPORT), "unchanged" if now == TABLES_AT_IMPORT else "CHANGED",
       now == TABLES_AT_IMPORT)
    ck.done()


# ================================================================================================ standalone runner (when pytest is absent)
if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--quick"]
    pattern = args[args.index("-k") + 1] if "-k" in args else None
    names = [k for k in list(globals()) if k.startswith("test_") and callable(globals()[k]) and (pattern is None or pattern in k)]
    failed = []
    t_all = time.time()
    for k in names:
        t0 = time.time()
        try:
            globals()[k]()
            print("PASS %-62s %.1f s" % (k, time.time() - t0))
        except Exception as ex:      # noqa: BLE001
            failed.append(k)
            print("FAIL %-62s %.1f s %r" % (k, time.time() - t0, ex))
            _log("FAIL %s: %r" % (k, ex))
    _log("standalone run (%s): %d tests, %d failed %s, %.0f s" % ("quick" if QUICK else "design counts", len(names), len(failed), failed,
                                                                  time.time() - t_all))
    sys.exit(1 if failed else 0)
