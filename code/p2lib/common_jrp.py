"""common_jrp.py  Shared helpers of the jrp module of p2lib (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  The definitions that code/p2lib/jrp.py needs and does not import from the sibling modules built in parallel (events, inference,
  marginals_copulas, runner): the seed path of design section 2.5, the GPD tail formulae of spec 4.4, reference copula families with
  deterministic CDFs, conditional CDFs, Kendall distribution functions K_C and samplers (spec 4.5), duck-typed accessors that read a
  marginal model or a pair fit whatever module produced it (including the marginals_copulas.PairFit record: selection, cvm, tau_p),
  the semi-parametric marginal CDF of spec 4.4 as a reference, a numerical inverse of a monotone CDF, a linear quantile regression
  (spec 4.7) and a runs declustering (spec 4.1). The reference copulas are the fallback when a pair fit names its family by a string
  (a PairFitLite, or the structural alternative of a PairFit); the CopulaFamily objects of marginals_copulas.py are used when a fit
  carries them (design section 5 and 6).

Spec sections implemented
  4.4 (GPD survival, CDF, quantile and return level x_T = u + (sigma/xi)[(lam T)^xi - 1]; semi-parametric marginals), 4.5 (families:
  independence, Gumbel, survival Clayton by rotation, Frank, Gaussian, Student t; deterministic CDFs: the Gaussian by Owen's T
  function, the Student t by Gauss-Legendre quadrature of the conditional distribution in log(1 - w), split at the conditional median;
  K_C closed form for the Archimedean families and numerical otherwise; the admissibility flag, AIC difference and goodness-of-fit p
  of a pair fit), 4.7 (quantile regression threshold), design 2.5 (rng_for), 4.1 (runs declustering, NaN a non-exceedance, peak = first
  day of the cluster maximum).

Inputs
  None from disk.

Outputs
  None; definitions only.

Usage
  from p2lib.common_jrp import rng_for, get_copula, marginal_params, pair_cdf, PairFitLite, MarginalLite, JRPToolkit
  C = get_copula("gumbel"); C.cdf(2.0, 0.9, 0.9); C.kendall_K(2.0, 0.5); U = C.sample(2.0, 1000, rng)
  pair_theta(fit); pair_alt(fit); pair_quantile(fit, "Q", 0.95); pair_admissible(fit); pair_delta_aic(fit); pair_gof_p(fit)

Copied code (sources never edited)
  rng_for: the definition of design section 2.5 (runner.rng_for): default_rng(SeedSequence(master, spawn_key=(phase, config_int,
    kind, b, sub))).
  gumbel_cdf, clayton_cdf, frank_cdf: <EXTERNAL_ROOT>/Coastal Flooding/outputs/dao/scripts/analysis_dependence_v2.py
    (gumbel_cdf, clayton_cdf, frank_cdf); never gumbel_ll_buggy, never t_copula_cdf_mc, never and_rp.
  t_joint_survival (kept unchanged as t_joint_survival_gl96, the reference of the design text; its conditional survival is the
    integrand of the v2 rule t_joint_survival), t_cdf, kendall_KC_t_v2 (as _kendall_K_t), synth_gumbel_copula (as the Gumbel
    sampler), gpd_nll: code/75_p2_compute_trial.py v2.
  runs declustering rule: code/75_p2_compute_trial.py v2 (runs_peaks, ref_runs), rewritten with numpy (no numba) for the single
    series of the nonstationary POT check.

Schedule D9: nothing here opens a data file; the drivers hold the gate.

Version history
  v1 (11 September 2026) is kept unchanged as code/_prev/p2lib_common_jrp_pre_reviewfix_2026-09-11.py.
  v2 (this file, review fix round of 11 September 2026): gpd_survival returns NaN at a NaN level (v1 returned 0, read as a level
  beyond a bounded tail); pair_theta and pair_alt return NaN for an empty parameter vector (the independence fit of marginals_copulas);
  pair_alt reads the structural alternative of a marginals_copulas.PairFit from selection.alternative and selection.params;
  pair_quantile uses the quantile method of the sample marginal CDF; new accessors pair_fitted, pair_admissible, pair_delta_aic and
  pair_gof_p; SampleSet fields Q_series and H_series (index-form joint events); JRPToolkit.fit_pair_context; the reference Gaussian
  joint survival and CDF by Owen's T function (the 96-node rule, kept as gauss_joint_survival_gl96, had relative errors up to 2.8e-4)
  and the Student t joint survival by the split quadrature in log(1 - w) (the single 96-node rule, kept as t_joint_survival_gl96, had
  relative errors up to 1.8e-4 at u = 0.5, v = 0.992, r = 0.6 and above 10 % where (u, 1) is wide and v extreme); both clipped to the
  Fréchet-Hoeffding bounds.

Created 11 September 2026 (P2 code build, module jrp).
"""
import math
from dataclasses import dataclass, field

import numpy as np
from scipy import optimize, special, stats
from scipy import sparse

try:                                                   # package constants (design section 2); fallbacks keep the module importable alone
    from p2lib import MASTER_SEED, PHASE, KIND, CV_PROBS, CV_DRAWS, B_TNULL, N_INNER, B_SECONDARY
except Exception:                                      # pragma: no cover
    MASTER_SEED = 20260911
    PHASE = {"P2": 2, "P3": 3, "P4": 4, "BENCH": 9}
    KIND = {"OBS": 0, "N1": 1, "N2": 2, "N3": 3, "N3b": 4, "BOOT": 5, "INNER": 6, "INJECT": 7, "CV": 8, "CVM": 9, "PERM": 10,
            "TIEBREAK": 11}
    CV_PROBS = tuple(round(0.90 + 0.005 * k, 3) for k in range(20))
    CV_DRAWS, B_TNULL, N_INNER, B_SECONDARY = 1000, 199, 99, 199

GL_X, GL_W = np.polynomial.legendre.leggauss(96)       # inner quadrature nodes (script 75, spec 4.5)
KC_X, KC_W = np.polynomial.legendre.leggauss(64)       # K_C nodes (script 75 v2 kernel)
FAMILIES = ("independence", "gumbel", "survival_clayton", "frank", "gaussian", "student_t")
FAMILY_CODE = {"none": -1, "independence": 0, "gumbel": 1, "survival_clayton": 2, "frank": 3, "gaussian": 4, "student_t": 5}
TAIL_DEPENDENT = ("gumbel", "survival_clayton", "student_t")
TAIL_INDEPENDENT = ("independence", "frank", "gaussian")
EPS_U = 1e-12
T_TAIL_SPAN = 36.0                                     # log(1 - w) span of the upper piece of t_joint_survival; remainder in closed form
ADMISSIBILITY_ALPHA = 0.05                             # spec 4.5: sample tau against its N1 null at 0.05
__version__ = "common_jrp v2 (review fix round, 11 September 2026)"


# ------------------------------------------------------------------------------------------------ seeds (design 2.5)
def rng_for(master, phase, config_int, kind, b, sub=0):
    """numpy Generator of one replicate draw: default_rng(SeedSequence(master, spawn_key=(phase, config_int, kind, b, sub))).
    Design section 2.5 (runner.rng_for); replicate-level seeding independent of worker scheduling (spec 4.9)."""
    return np.random.default_rng(np.random.SeedSequence(int(master), spawn_key=(int(phase), int(config_int), int(kind), int(b), int(sub))))


def make_rng_path(master, phase, config_int, kind):
    """Callable (b, sub) -> Generator on a fixed (master, phase, config_int, kind) prefix, the rng_path argument of jrp.t_and_null."""
    def path(b, sub=0):
        return rng_for(master, phase, config_int, kind, b, sub)
    path.prefix = (int(master), int(phase), int(config_int), int(kind))
    return path


# ------------------------------------------------------------------------------------------------ GPD tail (spec 4.4)
def gpd_survival(x, u, sigma, xi):
    """P(X > x | X > u) = (1 + xi (x - u)/sigma)^(-1/xi), 1 for x <= u, 0 beyond the upper end point when xi < 0; xi = 0 limit exp(-(x-u)/sigma).
    NaN at an undefined level x = NaN (v1 returned 0 there when xi != 0, which reads as a level beyond a bounded tail)."""
    x = np.asarray(x, float)
    y = np.maximum(x - u, 0.0) / sigma
    if abs(xi) < 1e-9:
        s = np.exp(-y)
    else:
        z = 1.0 + xi * y
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            s = np.where(z > 0, np.power(np.maximum(z, 1e-300), -1.0 / xi), 0.0)
    return np.where(np.isnan(x), np.nan, s)


def gpd_cdf(x, u, sigma, xi):
    """1 - gpd_survival."""
    return 1.0 - gpd_survival(x, u, sigma, xi)


def gpd_quantile(p, u, sigma, xi):
    """x with gpd_cdf(x) = p: u + (sigma/xi)[(1 - p)^(-xi) - 1]; xi = 0 limit u - sigma log(1 - p)."""
    p = np.asarray(p, float)
    if abs(xi) < 1e-9:
        return u - sigma * np.log1p(-p)
    return u + sigma / xi * (np.power(1.0 - p, -xi) - 1.0)


def gpd_return_level(u, sigma, xi, lam, T):
    """x_T = u + (sigma/xi)[(lam T)^xi - 1], lam = clusters per water year, T in years; xi = 0 limit u + sigma log(lam T) (spec 4.4)."""
    lt = float(lam) * np.asarray(T, float)
    if abs(xi) < 1e-9:
        return u + sigma * np.log(lt)
    return u + sigma / xi * (np.power(lt, xi) - 1.0)


def gpd_logpdf(y, sigma, xi):
    """log density of GPD excesses y >= 0; -inf outside the support."""
    y = np.asarray(y, float)
    sigma = np.asarray(sigma, float)
    if abs(xi) < 1e-9:
        return -np.log(sigma) - y / sigma
    z = 1.0 + xi * y / sigma
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(z > 0, -np.log(sigma) - (1.0 + 1.0 / xi) * np.log(np.maximum(z, 1e-300)), -np.inf)
    return out


def gpd_nll(p, y):
    """GPD negative log-likelihood in (log sigma, xi); copied from code/75_p2_compute_trial.py v2 (gpd_nll)."""
    ls, xi = p
    s = np.exp(ls)
    z = 1 + xi * y / s
    if np.any(z <= 0):
        return 1e10
    if abs(xi) < 1e-8:
        return y.size * ls + y.sum() / s
    return y.size * ls + (1 + 1 / xi) * np.log(z).sum()


def gpd_fit_nm(y):
    """Nelder-Mead maximum likelihood of the GPD (script 75 gpd_fit, moment start); returns (sigma, xi, nll). Reference use only."""
    y = np.asarray(y, float)
    m, v = y.mean(), y.var()
    xi0 = 0.5 * (1 - m * m / max(v, 1e-12))
    xi0 = float(np.clip(xi0, -0.4, 0.5))
    s0 = max(m * (1 - xi0), 1e-3)
    r = optimize.minimize(gpd_nll, [np.log(s0), xi0], args=(y,), method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-9, maxiter=4000))
    return float(np.exp(r.x[0])), float(r.x[1]), float(r.fun)


# ------------------------------------------------------------------------------------------------ reference copulas (spec 4.5)
def _clip_u(u):
    return np.clip(np.asarray(u, float), EPS_U, 1.0 - EPS_U)


def _scalarise(out, *args):
    """A Python float when every input was a scalar (the quadrature routines return 1-element arrays), else the array."""
    if all(np.ndim(a) == 0 for a in args):
        return float(np.asarray(out).reshape(-1)[0])
    return out


def gumbel_cdf(u, v, t):
    """Gumbel CDF; copied from the DAO module analysis_dependence_v2.py (gumbel_cdf)."""
    return np.exp(-(((-np.log(u)) ** t + (-np.log(v)) ** t) ** (1.0 / t)))


def clayton_cdf(u, v, t):
    """Clayton CDF; copied from the DAO module analysis_dependence_v2.py (clayton_cdf)."""
    return np.maximum(u ** -t + v ** -t - 1, 1e-300) ** (-1.0 / t)


def frank_cdf(u, v, t):
    """Frank CDF; copied from the DAO module analysis_dependence_v2.py (frank_cdf)."""
    return -1.0 / t * np.log(1 + (np.expm1(-t * u) * np.expm1(-t * v)) / np.expm1(-t))


def t_joint_survival_gl96(u, v, r, nu):
    """P(U > u, V > v) under the t copula by deterministic Gauss-Legendre quadrature (96 nodes) of the conditional t (spec 4.5);
    copied from code/75_p2_compute_trial.py v2 (t_joint_survival) and kept unchanged as the reference of the design text. Not used by
    the families since v2 (see t_joint_survival)."""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    w = u[:, None] + (1 - u[:, None]) * (GL_X[None, :] + 1) / 2
    s = special.stdtrit(nu, w)
    y = special.stdtrit(nu, v)[:, None]
    z = (y - r * s) / np.sqrt((1 - r * r) * (nu + s * s) / (nu + 1))
    return (1 - u) / 2 * (special.stdtr(nu + 1, -z) * GL_W[None, :]).sum(axis=1)


def _frechet_clip(p, u, v):
    """Clip a joint survival probability to the Fréchet-Hoeffding bounds max(0, 1 - u - v) <= P(U > u, V > v) <= min(1 - u, 1 - v)."""
    return np.minimum(np.maximum(p, np.maximum(0.0, 1.0 - u - v)), np.minimum(1.0 - u, 1.0 - v))


def t_joint_survival(u, v, r, nu):
    """P(U > u, V > v) under the t copula = integral over w in (u, 1) of P(V > v | U = w) dw (spec 4.5, deterministic quadrature), with
    the conditional survival of code/75_p2_compute_trial.py v2 (t_joint_survival): stdtr(nu + 1, -z), z = (y - r s)/sqrt((1 - r^2)
    (nu + s^2)/(nu + 1)), s = t_nu^-1(w), y = t_nu^-1(v). Integration variable tau = -log(1 - w) (dw = (1 - w) dtau; 1 - w formed without
    cancellation, s = -t_nu^-1(1 - w)); the range is split at the conditional median tau* = -log(t_nu(-y/r)) (z = 0) when it lies inside
    (tau_u, inf), with 96 Gauss-Legendre nodes on (tau_u, tau*) and on (tau*, tau* + 36) and the remainder beyond tau* + 36 in closed form
    from the limit stdtr(nu + 1, r sqrt(nu + 1)/sqrt(1 - r^2)) of the conditional survival; the result is clipped to the Fréchet-Hoeffding
    bounds. Review fix of v2: the single 96-node rule on (u, 1) (t_joint_survival_gl96) had relative errors up to 1.8e-4 at u = 0.5,
    v = 0.992, r = 0.6 and above 10 % where (u, 1) is wide and v extreme."""
    u, v = np.broadcast_arrays(np.atleast_1d(np.asarray(u, float)), np.atleast_1d(np.asarray(v, float)))
    r, nu = float(r), float(nu)
    y = special.stdtrit(nu, v)
    tu = -np.log1p(-u)
    if r != 0.0:
        with np.errstate(all="ignore"):
            qs = special.stdtr(nu, -y / r)                     # 1 - w* without cancellation
        inside = np.isfinite(qs) & (qs > 1e-300) & (qs < 1.0 - u)
        tc = np.where(inside, -np.log(np.where(inside, qs, 1.0)), tu)
    else:
        tc = tu.copy()
    den = math.sqrt((1.0 - r * r) / (nu + 1.0))

    def piece(a, b):
        tau = a[:, None] + (b - a)[:, None] * (GL_X[None, :] + 1) / 2
        q = np.exp(-tau)
        s = -special.stdtrit(nu, q)
        g = special.stdtr(nu + 1, -(y[:, None] - r * s) / (den * np.sqrt(nu + s * s)))
        return (b - a) / 2 * (g * q * GL_W[None, :]).sum(axis=1)
    g_inf = special.stdtr(nu + 1, r / den)
    out = piece(tu, tc) + piece(tc, tc + T_TAIL_SPAN) + g_inf * np.exp(-(tc + T_TAIL_SPAN))
    return _frechet_clip(out, u, v)


def t_cdf(u, v, r, nu):
    """t copula CDF u + v - 1 + survival; copied from code/75_p2_compute_trial.py v2 (t_cdf), with the v2 survival rule."""
    return np.asarray(u, float) + np.asarray(v, float) - 1 + t_joint_survival(u, v, r, nu)


def gauss_joint_survival_gl96(u, v, r):
    """P(U > u, V > v) under the Gaussian copula by the 96-node quadrature of the conditional normal (the t form of script 75 with
    nu -> infinity): integral over w in (u, 1) of 1 - Phi((Phi^-1(v) - r Phi^-1(w)) / sqrt(1 - r^2)). The rule of v1, kept as the
    reference of the design text; not used by the families since v2 (see gauss_joint_survival)."""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    w = u[:, None] + (1 - u[:, None]) * (GL_X[None, :] + 1) / 2
    s = special.ndtri(w)
    y = special.ndtri(v)[:, None]
    z = (y - r * s) / np.sqrt(1 - r * r)
    return (1 - u) / 2 * (special.ndtr(-z) * GL_W[None, :]).sum(axis=1)


def _bvn_lower(a, b, r):
    """Phi2(a, b; r) = P(X <= a, Y <= b) of the standard bivariate normal with correlation r by Owen's T function (Owen 1956;
    scipy.special.owens_t): [Phi(a) + Phi(b)]/2 - T(a, (b - r a)/(a s)) - T(b, (a - r b)/(b s)) - beta, s = sqrt(1 - r^2), beta = 1/2
    when a b < 0 or (a b = 0 and a + b < 0), else 0; at a = 0 the first T term is its limit sign(b)/4 (T(0, +-inf) = +-1/4), likewise at
    b = 0, and Phi2(0, 0; r) = 1/4 + arcsin(r)/(2 pi). a and b broadcast to 1-D arrays."""
    a, b = np.broadcast_arrays(np.atleast_1d(np.asarray(a, float)), np.atleast_1d(np.asarray(b, float)))
    r = float(r)
    s = math.sqrt((1.0 - r) * (1.0 + r))
    out = np.full(a.shape, 0.25 + math.asin(r) / (2.0 * math.pi))
    m = ~((a == 0) & (b == 0))
    A, Bv = a[m], b[m]
    with np.errstate(divide="ignore", invalid="ignore"):
        ta = np.where(A == 0, np.sign(Bv) * 0.25, special.owens_t(A, (Bv - r * A) / (np.where(A == 0, 1.0, A) * s)))
        tb = np.where(Bv == 0, np.sign(A) * 0.25, special.owens_t(Bv, (A - r * Bv) / (np.where(Bv == 0, 1.0, Bv) * s)))
    beta = np.where((A * Bv > 0) | ((A * Bv == 0) & (A + Bv >= 0)), 0.0, 0.5)
    out[m] = 0.5 * special.ndtr(A) + 0.5 * special.ndtr(Bv) - ta - tb - beta
    return out


def gauss_joint_survival(u, v, r):
    """P(U > u, V > v) under the Gaussian copula = Phi2(-Phi^-1(u), -Phi^-1(v); r) by Owen's T function (_bvn_lower, exact to rounding),
    clipped to the Fréchet-Hoeffding bounds. Review fix of v2: the 96-node Gauss-Legendre rule of v1 (gauss_joint_survival_gl96) had
    relative errors up to 2.8e-4 at u = 0.5, v = 0.992, r = 0.6."""
    u, v = np.broadcast_arrays(np.atleast_1d(np.asarray(u, float)), np.atleast_1d(np.asarray(v, float)))
    return _frechet_clip(_bvn_lower(-special.ndtri(u), -special.ndtri(v), r), u, v)


def gauss_cdf(u, v, r):
    """Gaussian copula CDF Phi2(Phi^-1(u), Phi^-1(v); r) by Owen's T function (no cancellation in the lower tail), clipped to the
    Fréchet-Hoeffding bounds max(0, u + v - 1) <= C(u, v) <= min(u, v)."""
    u, v = np.broadcast_arrays(np.atleast_1d(np.asarray(u, float)), np.atleast_1d(np.asarray(v, float)))
    c = _bvn_lower(special.ndtri(u), special.ndtri(v), r)
    return np.minimum(np.maximum(c, np.maximum(0.0, u + v - 1.0)), np.minimum(u, v))


def _kendall_K_numeric(cdf_uv, hfunc_uv, t0, iters=40):
    """K_C(t0) = t0 + integral over (t0, 1) of dC/du(u, v_t0(u)) du with v_t0(u) the solution of C(u, v) = t0 by bisection; the scheme
    of code/75_p2_compute_trial.py v2 (kendall_KC_t_v2) on 64 Gauss-Legendre nodes and 40 bisection steps, for any family with a
    vectorised CDF and conditional CDF."""
    t0 = float(t0)
    if t0 <= 0.0:
        return 0.0
    if t0 >= 1.0:
        return 1.0
    uu = t0 + (1 - t0) * (KC_X + 1) / 2
    lo = np.full(uu.size, t0)
    hi = np.ones(uu.size)
    for _ in range(iters):
        mid = (lo + hi) / 2
        big = cdf_uv(uu, mid) > t0
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    vt = (lo + hi) / 2
    return float(t0 + (1 - t0) / 2 * np.sum(KC_W * hfunc_uv(uu, vt)))


def _kendall_K_t(t0, r, nu, iters=40):
    """K_C of the t copula; copied from code/75_p2_compute_trial.py v2 (kendall_KC_t_v2): the inner quadrature quantiles computed once."""
    t0 = float(t0)
    if t0 <= 0.0:
        return 0.0
    if t0 >= 1.0:
        return 1.0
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


def _debye1(x):
    """Debye function D_1(x) = (1/x) integral_0^x t/(e^t - 1) dt by adaptive quadrature."""
    x = float(x)
    if abs(x) < 1e-12:
        return 1.0
    val, _ = __import__("scipy.integrate", fromlist=["quad"]).quad(lambda s: s / np.expm1(s), 0.0, x, limit=200)
    return val / x


class RefCopula:
    """Reference bivariate copula family (spec 4.5): cdf(theta, u, v), survival(theta, u, v), hfunc(theta, u, v) = dC/du, kendall_K(theta, t),
    tau(theta), sample(theta, n, rng), n_params. theta is a float, or (rho, nu) for the Student t. Survival Clayton by rotation:
    C_s(u, v) = u + v - 1 + C(1 - u, 1 - v)."""

    def __init__(self, name):
        if name not in FAMILIES:
            raise ValueError("unknown family %r" % name)
        self.name = name
        self.n_params = 0 if name == "independence" else (2 if name == "student_t" else 1)
        self.tail_dependent = name in TAIL_DEPENDENT

    @staticmethod
    def _th(theta):
        if theta is None:
            return np.nan, np.nan
        if isinstance(theta, (tuple, list, np.ndarray)):
            return float(theta[0]), (float(theta[1]) if len(theta) > 1 else np.nan)
        return float(theta), np.nan

    def cdf(self, theta, u, v):
        u0, v0 = u, v
        u, v = _clip_u(u), _clip_u(v)
        a, b = self._th(theta)
        n = self.name
        if n == "independence":
            out = u * v
        elif n == "gumbel":
            out = gumbel_cdf(u, v, a)
        elif n == "survival_clayton":
            out = u + v - 1 + clayton_cdf(1 - u, 1 - v, a)
        elif n == "frank":
            out = frank_cdf(u, v, a)
        elif n == "gaussian":
            out = gauss_cdf(u, v, a)
        else:
            out = t_cdf(u, v, a, b)
        return _scalarise(out, u0, v0)

    def survival(self, theta, u, v):
        """P(U > u, V > v); the direct quadrature for the elliptical families, 1 - u - v + C otherwise."""
        u0, v0 = u, v
        u, v = _clip_u(u), _clip_u(v)
        a, b = self._th(theta)
        n = self.name
        if n == "gaussian":
            out = gauss_joint_survival(u, v, a)
        elif n == "student_t":
            out = t_joint_survival(u, v, a, b)
        elif n == "survival_clayton":
            out = clayton_cdf(1 - u, 1 - v, a)
        else:
            out = 1.0 - u - v + np.asarray(self.cdf(theta, u, v))
        return _scalarise(out, u0, v0)

    def hfunc(self, theta, u, v):
        """Conditional CDF P(V <= v | U = u) = dC/du."""
        u0, v0 = u, v
        u, v = _clip_u(u), _clip_u(v)
        a, b = self._th(theta)
        n = self.name
        if n == "independence":
            out = v * np.ones_like(u)
        elif n == "gumbel":
            x, y = -np.log(u), -np.log(v)
            S = x ** a + y ** a
            out = gumbel_cdf(u, v, a) * x ** (a - 1) * S ** (1.0 / a - 1.0) / u
        elif n == "survival_clayton":
            p, q = 1 - u, 1 - v
            out = 1.0 - p ** (-a - 1) * np.maximum(p ** -a + q ** -a - 1, 1e-300) ** (-1.0 / a - 1.0)
        elif n == "frank":
            eu, ev = np.expm1(-a * u), np.expm1(-a * v)
            out = np.exp(-a * u) * ev / (np.expm1(-a) + eu * ev)
        elif n == "gaussian":
            x, y = special.ndtri(u), special.ndtri(v)
            out = special.ndtr((y - a * x) / np.sqrt(1 - a * a))
        else:
            x, y = special.stdtrit(b, u), special.stdtrit(b, v)
            out = special.stdtr(b + 1, (y - a * x) / np.sqrt((1 - a * a) * (b + x * x) / (b + 1)))
        return _scalarise(out, u0, v0)

    def kendall_K(self, theta, t):
        """Kendall distribution function K_C(t) = P(C(U, V) <= t): closed form t - phi(t)/phi'(t) for independence, Gumbel and Frank;
        numerical (script 75 scheme) for survival Clayton, Gaussian and Student t (spec 4.5, 4.6; Salvadori et al. 2011)."""
        t = float(t)
        if t <= 0.0:
            return 0.0
        if t >= 1.0:
            return 1.0
        a, b = self._th(theta)
        n = self.name
        if n == "independence":
            return t - t * np.log(t)
        if n == "gumbel":
            return t - t * np.log(t) / a
        if n == "frank":
            return t + np.log(np.expm1(-a * t) / np.expm1(-a)) * (1.0 - np.exp(a * t)) / a
        if n == "student_t":
            return _kendall_K_t(t, a, b)
        return _kendall_K_numeric(lambda uu, vv: self.cdf(theta, uu, vv), lambda uu, vv: self.hfunc(theta, uu, vv), t)

    def tau(self, theta):
        a, b = self._th(theta)
        n = self.name
        if n == "independence":
            return 0.0
        if n == "gumbel":
            return 1.0 - 1.0 / a
        if n == "survival_clayton":
            return a / (a + 2.0)
        if n == "frank":
            return 1.0 - 4.0 / a * (1.0 - _debye1(a))
        return 2.0 / np.pi * np.arcsin(a)

    def sample(self, theta, n, rng):
        """n pairs; Gumbel by the Marshall-Olkin construction copied from code/75_p2_compute_trial.py v2 (synth_gumbel_copula),
        Clayton and Frank by the conditional inverse, the elliptical families through their multivariate distributions."""
        a, b = self._th(theta)
        nm = self.name
        if nm == "independence":
            return rng.random((n, 2))
        if nm == "gumbel":
            al = 1.0 / a
            Ug = rng.uniform(0, np.pi, n)
            W = rng.exponential(1.0, n)
            S = (np.sin(al * Ug) / np.sin(Ug) ** (1 / al)) * (np.sin((1 - al) * Ug) / W) ** ((1 - al) / al)
            E = rng.exponential(1.0, (n, 2))
            return np.exp(-(E / S[:, None]) ** al)
        if nm == "survival_clayton":
            u = rng.random(n)
            w = rng.random(n)
            v = (u ** (-a) * (w ** (-a / (1.0 + a)) - 1.0) + 1.0) ** (-1.0 / a)
            return np.column_stack([1 - u, 1 - v])
        if nm == "frank":
            u = rng.random(n)
            w = rng.random(n)
            v = -np.log1p(-w * np.expm1(-a) / (w * np.expm1(-a * u) - np.exp(-a * u))) / a
            return np.column_stack([u, np.clip(v, EPS_U, 1 - EPS_U)])
        z = rng.standard_normal((n, 2))
        z[:, 1] = a * z[:, 0] + np.sqrt(1 - a * a) * z[:, 1]
        if nm == "gaussian":
            return special.ndtr(z)
        g = rng.chisquare(b, n) / b
        return special.stdtr(b, z / np.sqrt(g)[:, None])


_REF = {}


def get_copula(name):
    """The reference family object of a name (cached)."""
    key = str(name).lower().replace(" ", "_").replace("-", "_")
    aliases = {"indep": "independence", "ind": "independence", "surv_clayton": "survival_clayton", "sclayton": "survival_clayton",
               "gauss": "gaussian", "normal": "gaussian", "t": "student_t", "student": "student_t", "studentt": "student_t"}
    key = aliases.get(key, key)
    if key not in _REF:
        _REF[key] = RefCopula(key)
    return _REF[key]


# ------------------------------------------------------------------------------------------------ duck-typed accessors
def _attr(obj, names, default=None):
    """First attribute or dict key present among names."""
    for nm in names:
        if isinstance(obj, dict):
            if nm in obj:
                return obj[nm]
        elif hasattr(obj, nm):
            return getattr(obj, nm)
    return default


def marginal_params(m):
    """(u, sigma, xi, lam) of a marginal POT model by duck typing (attributes or keys u/threshold/u_m, sigma/scale, xi/shape,
    lam/lambda_/rate/lam_wy); lam = clusters per water year (spec 4.4). A 4-tuple or array of length 4 passes through."""
    if isinstance(m, (tuple, list, np.ndarray)) and len(m) == 4:
        return tuple(float(v) for v in m)
    u = _attr(m, ("u", "threshold", "u_m", "thr"))
    s = _attr(m, ("sigma", "scale"))
    x = _attr(m, ("xi", "shape"))
    lam = _attr(m, ("lam", "lambda_", "rate", "lam_wy", "lamb"))
    if u is None or s is None or x is None or lam is None:
        raise ValueError("marginal model must expose u, sigma, xi and lam (got %r)" % (type(m),))
    return float(u), float(s), float(x), float(lam)


def marginal_p(m):
    """The threshold probability p of a marginal model (attribute p or u_p), NaN when absent."""
    v = _attr(m, ("p", "u_p", "prob"), np.nan)
    try:
        return float(v)
    except Exception:
        return np.nan


def pair_lam(fit):
    """Events of the conditional sample per water year (attribute lam, lam_s or rate)."""
    v = _attr(fit, ("lam", "lam_s", "rate", "lambda_"))
    return np.nan if v is None else float(v)


def pair_n(fit):
    v = _attr(fit, ("n", "n_sample"))
    if v is None:
        val = pair_values(fit)
        return 0 if val is None else int(val.shape[0])
    return int(v)


def pair_family_name(fit):
    """Family name of the selected copula as a string ('none' when the fit carries none)."""
    fam = _attr(fit, ("family", "selected", "name"))
    if fam is None:
        cop = _attr(fit, ("copula", "family_obj", "model"))
        fam = _attr(cop, ("name",)) if cop is not None else None
    if fam is None:
        return "none"
    if isinstance(fam, str):
        return fam
    nm = _attr(fam, ("name",))
    return str(nm) if nm is not None else "none"


def _as_theta(th, th2=None, family_name=None):
    """A copula parameter as the families read it: a float, a tuple (rho, nu) for a 2-vector, NaN for None or an empty vector (the
    independence fit of marginals_copulas, theta = np.zeros(0)); a scalar th with a finite th2 gives (th, th2) for the Student t."""
    if th is None:
        return np.nan
    if isinstance(th, (tuple, list, np.ndarray)):
        try:
            vals = [float(x) for x in np.asarray(th, float).reshape(-1)]
        except (TypeError, ValueError):
            return np.nan
        if not vals:
            return np.nan
        return tuple(vals) if len(vals) > 1 else vals[0]
    try:
        t1 = float(th)
    except (TypeError, ValueError):
        return np.nan
    if th2 is not None and family_name == "student_t":
        try:
            t2 = float(th2)
        except (TypeError, ValueError):
            t2 = np.nan
        if np.isfinite(t2):
            return (t1, t2)
    return t1


def pair_theta(fit):
    """Copula parameter: a float, or (rho, nu) for the Student t (attributes theta and theta2 or nu, or a 2-vector theta); NaN when the
    fit carries no parameter (None or an empty vector: the independence fit of marginals_copulas)."""
    th = _attr(fit, ("theta", "params", "param"))
    th2 = _attr(fit, ("theta2", "nu"))
    return _as_theta(th, th2, pair_family_name(fit) if th2 is not None else None)


def _copula_object(fit):
    """A CopulaFamily-like object with cdf(theta, u, v): the fit's own (attributes copula, family_obj, model, or family when it is an
    object), else the reference family by name."""
    for nm in ("copula", "family_obj", "model", "family"):
        cop = _attr(fit, (nm,))
        if cop is not None and not isinstance(cop, str) and hasattr(cop, "cdf"):
            return cop
    return get_copula(pair_family_name(fit))


def pair_cdf(fit, u, v):
    """C(u, v) of the selected copula at its fitted parameter."""
    return _copula_object(fit).cdf(pair_theta(fit), u, v)


def pair_survival(fit, u, v):
    """P(U > u, V > v) of the selected copula: the family's survival method when it has one, else 1 - u - v + C(u, v)."""
    cop = _copula_object(fit)
    th = pair_theta(fit)
    if hasattr(cop, "survival"):
        return cop.survival(th, u, v)
    return 1.0 - np.asarray(u, float) - np.asarray(v, float) + cop.cdf(th, u, v)


def pair_kendall_K(fit, t):
    """K_C(t) of the selected copula (the family's kendall_K, closed form or numerical)."""
    cop = _copula_object(fit)
    th = pair_theta(fit)
    if hasattr(cop, "kendall_K"):
        return float(cop.kendall_K(th, t))
    if hasattr(cop, "hfunc"):
        return _kendall_K_numeric(lambda uu, vv: cop.cdf(th, uu, vv), lambda uu, vv: cop.hfunc(th, uu, vv), t)
    raise ValueError("copula object of family %r has no kendall_K or hfunc" % pair_family_name(fit))


def _is_none_name(x):
    return x is None or (isinstance(x, str) and x.strip() in ("", "none", "None")) or (isinstance(x, float) and np.isnan(x))


def pair_alt(fit):
    """A view of the structural alternative (spec 4.5: the best families of the two tail classes within 2 AIC units) sharing the marginals
    of fit, or None: the fit's own attributes (family_alt, theta_alt, theta2_alt; common_jrp.PairFitLite), else the selection record of a
    marginals_copulas.PairFit (selection.alternative with the parameters selection.params[alternative]; an empty vector gives NaN, a
    2-vector (rho, nu)). A view named by a string uses the reference families of this module."""
    fam = _attr(fit, ("family_alt", "alternative", "alt_family"))
    if not _is_none_name(fam):
        th = _attr(fit, ("theta_alt", "alt_theta"), np.nan)
        th2 = _attr(fit, ("theta2_alt", "alt_theta2", "nu_alt"), np.nan)
        name = fam if isinstance(fam, str) else str(_attr(fam, ("name",), ""))
        theta = _as_theta(th, th2, name)
    else:
        sel = _attr(fit, ("selection",))
        fam = _attr(sel, ("alternative",)) if sel is not None else None
        if _is_none_name(fam):
            return None
        name = fam if isinstance(fam, str) else str(_attr(fam, ("name",), ""))
        params = _attr(sel, ("params",))
        th = params.get(name) if isinstance(params, dict) else _attr(sel, ("theta_alt",))
        theta = _as_theta(th, None, name)
        fam = name
    return PairFitLite(family=fam, theta=theta, lam=pair_lam(fit), F_Q=pair_F(fit, "Q"), F_H=pair_F(fit, "H"), values=pair_values(fit),
                       U=pair_U(fit), n=pair_n(fit))


def _float_or_nan(v):
    try:
        if v is None or callable(v):
            return np.nan
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def pair_fitted(fit):
    """False when a pair fit carries no copula: None, a record with fitted False (a marginals_copulas.PairFit below n = 30 after the
    non-finite rows are dropped) or no family name."""
    if fit is None:
        return False
    f = _attr(fit, ("fitted",), True)
    if f is not None and not bool(f):
        return False
    return pair_family_name(fit) not in ("none", "None", "")


def pair_admissible(fit, alpha=ADMISSIBILITY_ALPHA):
    """Admissibility flag of spec 4.5 as 1.0, 0.0 or NaN: the fit's own attribute admissible when present (common_jrp.PairFitLite); else
    the sample tau test against its N1 null of a marginals_copulas.PairFit: 1.0 when tau_p <= alpha (the full candidate set), 0.0 when
    tested and not significant (a NaN p counts as not significant, as in marginals_copulas.admissibility), NaN when untested."""
    v = _attr(fit, ("admissible",))
    if v is not None:
        if isinstance(v, str):
            s = v.strip().lower()
            return 1.0 if s in ("1", "true", "yes", "y", "t") else (0.0 if s in ("0", "false", "no", "n", "f") else np.nan)
        fv = _float_or_nan(v)
        return np.nan if np.isnan(fv) else float(fv != 0.0)
    tested = _attr(fit, ("tau_tested",))
    p = _float_or_nan(_attr(fit, ("tau_p", "tau_N1_p")))
    if tested is not None and not bool(tested):
        return np.nan
    if tested is None and np.isnan(p):
        return np.nan
    return float(bool(np.isfinite(p) and p <= alpha))


def pair_delta_aic(fit):
    """AIC difference of the structural range (spec 4.5): the fit's own delta_aic when finite, else selection.delta_aic of a
    marginals_copulas.PairFit, NaN when neither exists."""
    v = _float_or_nan(_attr(fit, ("delta_aic",)))
    if np.isfinite(v):
        return v
    sel = _attr(fit, ("selection",))
    return _float_or_nan(_attr(sel, ("delta_aic",))) if sel is not None else np.nan


def pair_gof_p(fit):
    """Multiplier Cramér-von Mises p of the selected family (spec 4.5): the fit's own gof_p (or cvm_p_mult) when finite, else
    cvm['selected']['p'] of a marginals_copulas.PairFit (observed fits with the multiplier test), NaN otherwise."""
    v = _float_or_nan(_attr(fit, ("gof_p", "cvm_p_mult")))
    if np.isfinite(v):
        return v
    cvm = _attr(fit, ("cvm",))
    if isinstance(cvm, dict):
        sel = cvm.get("selected")
        if isinstance(sel, dict) and "p" in sel:
            return _float_or_nan(sel["p"])
    return np.nan


def pair_values(fit):
    """Physical sample values (n, 2) in the column order (Q, H), or None."""
    v = _attr(fit, ("values", "sample", "X", "xy"))
    return None if v is None else np.asarray(v, float)


def pair_U(fit):
    """Pseudo-observations (n, 2) in the column order (Q, H), or None."""
    v = _attr(fit, ("U", "pseudo", "pseudo_obs"))
    return None if v is None else np.asarray(v, float)


def pair_F(fit, which):
    """The semi-parametric marginal CDF of variable which ('Q' or 'H') of the conditional sample, as a callable."""
    names = {"Q": ("F_Q", "FQ", "cdf_Q", "F_q", "Fq"), "H": ("F_H", "FH", "cdf_H", "F_h", "Fh")}[which]
    f = _attr(fit, names)
    if f is None:
        margins = _attr(fit, ("margins", "marginals", "F"))
        if isinstance(margins, dict):
            f = margins.get(which)
    if f is None:
        raise ValueError("pair fit exposes no marginal CDF for %s" % which)
    return f


def pair_quantile(fit, which, p, bracket=None):
    """Inverse of the sample marginal CDF: the fit's own quantile function when present (quantile_Q, Q_inv, ...), else the quantile method
    of the sample marginal CDF (marginals_copulas.SemiParametricCDF.quantile), else the numerical inverse of pair_F over a bracket from
    the sample values (or the bracket given)."""
    names = {"Q": ("quantile_Q", "Q_inv", "invF_Q", "qf_Q"), "H": ("quantile_H", "H_inv", "invF_H", "qf_H")}[which]
    qf = _attr(fit, names)
    if qf is not None:
        return float(qf(p))
    F = pair_F(fit, which)
    qf = getattr(F, "quantile", None)
    if callable(qf):
        return float(np.asarray(qf(p), float).reshape(-1)[0])
    if bracket is None:
        vals = pair_values(fit)
        if vals is None:
            raise ValueError("no bracket for the numerical inverse of F_%s (the fit stores no values and its CDF has no quantile method)"
                             % which)
        col = vals[:, 0 if which == "Q" else 1]
        col = col[np.isfinite(col)]
        bracket = (float(col.min()), float(col.max()))
    return invert_monotone(F, p, bracket[0], bracket[1])


def invert_monotone(F, p, lo, hi, tol=1e-10, max_expand=80):
    """x with F(x) = p for a non-decreasing F on the reals: the bracket [lo, hi] is widened by doubling its span until it contains p,
    then 200 bisection steps (a step function returns a point of its jump)."""
    p = float(p)
    lo, hi = float(lo), float(hi)
    span = max(hi - lo, 1e-9)
    k = 0
    while float(F(hi)) < p and k < max_expand:
        hi += span
        span *= 2.0
        k += 1
    span = max(hi - lo, 1e-9)
    k = 0
    while float(F(lo)) > p and k < max_expand:
        lo -= span
        span *= 2.0
        k += 1
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if float(F(mid)) < p:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol * max(1.0, abs(mid)):
            break
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------------------------------------ light containers
@dataclass
class MarginalLite:
    """Minimal marginal POT model (spec 4.4): threshold u at probability p, GPD (sigma, xi), lam clusters per water year."""
    u: float
    sigma: float
    xi: float
    lam: float
    p: float = np.nan
    n_exc: int = 0
    method: str = ""

    def survival(self, x):
        return gpd_survival(x, self.u, self.sigma, self.xi)

    def return_level(self, T):
        return gpd_return_level(self.u, self.sigma, self.xi, self.lam, T)


def semi_parametric_cdf_ref(values, u_m, sigma, xi, truncate_below=None):
    """Reference of spec 4.4 (design marginals_copulas.semi_parametric_cdf): F_s(x) = F_emp(x) for x <= u_m and
    1 - zeta_s (1 + xi (x - u_m)/sigma)^(-1/xi) above, zeta_s the share of the sample above u_m; where the sample minimum lies above u_m
    (the conditioning variable) the truncated GPD F(x) = 1 - S(x)/S(t) with t = truncate_below (default the sample minimum)."""
    v = np.asarray(values, float)
    v = np.sort(v[np.isfinite(v)])
    n = v.size
    if n == 0:
        raise ValueError("empty sample")
    zeta = float(np.mean(v > u_m))
    if v[0] > u_m:
        t = float(v[0]) if truncate_below is None else float(truncate_below)
        St = float(gpd_survival(t, u_m, sigma, xi))
        St = max(St, 1e-300)

        def F(x):
            x = np.asarray(x, float)
            return np.clip(1.0 - gpd_survival(x, u_m, sigma, xi) / St, 0.0, 1.0)
        F.kind = "truncated_gpd"
        F.truncation = t
        return F

    def F(x):
        x = np.asarray(x, float)
        emp = np.searchsorted(v, x, side="right") / n
        tail = 1.0 - zeta * gpd_survival(x, u_m, sigma, xi)
        return np.where(x <= u_m, emp, tail)
    F.kind = "empirical_gpd"
    F.zeta = zeta
    return F


@dataclass
class PairFitLite:
    """Minimal pair fit (spec 4.5, 4.6): family name (or a CopulaFamily object), theta (float or (rho, nu)), lam events per water year,
    F_Q and F_H the semi-parametric marginal CDFs of the sample, values (n, 2) and U (n, 2) in the column order (Q, H)."""
    family: object
    theta: object
    lam: float
    F_Q: object
    F_H: object
    values: np.ndarray = None
    U: np.ndarray = None
    n: int = 0
    tau: float = np.nan
    tau_p: float = np.nan
    admissible: bool = True
    family_alt: object = None
    theta_alt: object = np.nan
    delta_aic: float = np.nan
    gof_p: float = np.nan
    aic: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.values is not None and self.n == 0:
            self.n = int(np.asarray(self.values).shape[0])


@dataclass
class SampleSet:
    """Conditional samples of one mouth and pair (spec 4.1, 4.5, 4.6), the contract of JRPToolkit.build_samples: SH and SQ are (n, 2)
    arrays in the column order (Q, H) with Q = Q_win at the H peak (S_H) and H = H_win at the Q peak (S_Q); lam_SH and lam_SQ events per
    water year; Q_win the 14-day forward window maximum of Q on every day (t - 3 to t + 10) and H_win the backward one (t - 10 to t + 3);
    month the calendar month per day (1 to 12); sh_months and sq_months per event; pairs the one-to-one joint events, either float rows
    (H value, Q value) or the int64 rows (t_H, t_Q, lag) of events.match_pairs, which need Q_series and H_series (the Q and H of the
    mouth in this replicate, one value per day); uQ and uH the dependence thresholds (passed to fit_pair as u_dep)."""
    SH: np.ndarray
    SQ: np.ndarray
    lam_SH: float
    lam_SQ: float
    Q_win: np.ndarray
    month: np.ndarray
    sh_months: np.ndarray
    sq_months: np.ndarray = None
    H_win: np.ndarray = None
    pairs: np.ndarray = None
    uQ: float = np.nan
    uH: float = np.nan
    Q_series: np.ndarray = None
    H_series: np.ndarray = None


@dataclass
class SeriesView:
    """One replicate's series as jrp.jrp_replicate reads them: Q (days x mouths), H a dict pair name -> (days x mouths) (an array
    is the primary pair Q_TWLd), cal a calendar with ny and n1_index(rng), month per day (1 to 12), hyriv per mouth."""
    Q: np.ndarray
    H: object
    cal: object
    month: np.ndarray
    hyriv: np.ndarray = None

    def H_of(self, pair):
        if isinstance(self.H, dict):
            return self.H[pair]
        return self.H


@dataclass
class JRPToolkit:
    """The callables of the sibling modules that jrp.jrp_replicate and jrp.t_and_null run (wired by driver 80; design section 6):
      marginal_model(x, cal, method, rng) -> marginal model with u, sigma, xi, lam (marginals_copulas.marginal_model with the CV grid),
      build_samples(Q, H, cal, cfg, rng) -> SampleSet (events: thresholds, declustering, one-to-one pairs, conditional samples),
      fit_pair(sample, marginals, tau_null, cfg, rng) -> pair fit (marginals_copulas.fit_pair with the marginals held fixed).
    fit_pair_context: True calls fit_pair(..., sample_label='S_H' or 'S_Q', u_dep=(uQ, uH)) so that the conditioning variable of each
    sample is set per call (jrp.context_fit_pair wraps marginals_copulas.fit_pair that way); False keeps the five-argument call; None
    (default) passes the context when fit_pair declares both keyword parameters by name."""
    marginal_model: object
    build_samples: object
    fit_pair: object
    description: str = ""
    fit_pair_context: object = None


# ------------------------------------------------------------------------------------------------ quantile regression (spec 4.7)
def quantile_regression_line(x, t, p, method="lp"):
    """Linear quantile regression of x on t at probability p (Koenker check loss): returns (a, b) with the line a + b t
    (spec 4.1 sensitivity S17 and 4.7; Northrop and Jonathan 2011; Kyselý et al. 2010). method 'lp' (default): the exact linear
    programme solved by scipy HiGHS (about 4 to 9 s at 15,706 days); 'profile': the convex profile over the slope with the inner
    intercept the p-quantile of x - b t, minimised by Brent (about 0.02 s; agrees with the LP to about 1e-4 in this project's
    checks), for permutation loops and tests. The LP falls back to the profile when it does not converge."""
    x = np.asarray(x, float)
    t = np.asarray(t, float)
    ok = np.isfinite(x) & np.isfinite(t)
    x, t = x[ok], t[ok]
    n = x.size
    if n < 3:
        raise ValueError("quantile regression needs at least 3 valid points")
    if method == "lp":
        try:
            c = np.r_[0.0, 0.0, np.full(n, p), np.full(n, 1.0 - p)]
            A = sparse.hstack([sparse.csc_matrix(np.column_stack([np.ones(n), t])), sparse.identity(n, format="csc"),
                               -sparse.identity(n, format="csc")]).tocsc()
            bounds = [(None, None), (None, None)] + [(0.0, None)] * (2 * n)
            res = optimize.linprog(c, A_eq=A, b_eq=x, bounds=bounds, method="highs")
            if res.success:
                return float(res.x[0]), float(res.x[1])
        except Exception:
            pass
    span = max(np.ptp(x), 1e-9) / max(np.ptp(t), 1e-9)

    def prof(b):
        r = x - b * t
        a = np.quantile(r, p)
        e = r - a
        return float(np.sum(np.where(e >= 0, p * e, (p - 1.0) * e)))
    r = optimize.minimize_scalar(prof, bounds=(-4 * span, 4 * span), method="bounded", options=dict(xatol=1e-10))
    b = float(r.x)
    return float(np.quantile(x - b * t, p)), b


# ------------------------------------------------------------------------------------------------ runs declustering (spec 4.1)
def runs_peaks_np(x, u, r):
    """Cluster peak days of exceedances x > u (u scalar or per-day array) with runs declustering: exceedances separated by fewer than r
    non-exceedance days share a cluster; NaN is a non-exceedance; peak = first day of the cluster maximum of x - u. numpy rewrite of the
    rule of code/75_p2_compute_trial.py v2 (runs_peaks, ref_runs); returns the sorted peak indices."""
    x = np.asarray(x, float)
    u = np.asarray(u, float)
    exc = x - u
    ex = np.flatnonzero(np.isfinite(exc) & (exc > 0))
    if ex.size == 0:
        return ex
    gaps = np.diff(ex) - 1
    cid = np.cumsum(np.r_[True, gaps >= r]) - 1
    vals = exc[ex]
    order = np.lexsort((ex, -vals, cid))
    first = np.r_[True, cid[order][1:] != cid[order][:-1]]
    return np.sort(ex[order][first])
