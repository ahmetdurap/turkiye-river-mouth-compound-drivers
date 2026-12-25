"""marginals_copulas.py  Marginal peaks-over-threshold models and bivariate copulas of p2lib (this study, compound flood drivers at the
river mouths of Türkiye).

Purpose
  The library module of spec sections 4.4 and 4.5 and of the marginal-threshold part of 4.1, as fixed in the code design v1
  (review/p2_code_design_v1.md, section 5): the generalised Pareto distribution (GPD) by maximum likelihood with a probability-weighted
  moments fallback, cluster rates, return levels with profile-likelihood intervals, event levels, cross-validation threshold selection
  with the score-test check and the floor of one cluster per water year, the GEV check on water-year maxima with the Langbein
  conversion, semi-parametric marginals for conditional samples, pseudo-observations, six copula families with deterministic CDFs and
  Kendall distribution functions, the tail class (Ledford and Tawn eta, chi and chi-bar), admissibility against the N1 tau null,
  family selection with the structural range, the multiplier and parametric Cramér-von Mises tests with the Benjamini-Hochberg filter,
  the Heffernan and Tawn conditional extremes model, and the per-sample chain fit_pair used by the P3 driver and its replicates.

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  4.1 marginal GPD thresholds: cross-validation over p = 0.90 to 0.995 in steps of 0.005 (20 candidates, 1,000 posterior draws, G1-5),
      score test of Northrop and Coleman (2014) as a check, floor of one cluster per water year, reselection in every replicate (D17).
  4.4 GPD by maximum likelihood (PWM fallback), rate lambda = clusters per water year, return level x_T = u + (sigma/xi)[(lambda T)^xi - 1]
      with profile-likelihood intervals (95 %, D12), event levels, semi-parametric marginals of conditional samples, GEV check with the
      Langbein (1949) conversion.
  4.5 pseudo-observations (mid-ranks, random tie-breaking), tail class, admissibility against the N1 null of tau, six families
      (independence, Gumbel with the corrected likelihood, survival Clayton by rotation, Frank, Gaussian, Student t), maximum
      pseudo-likelihood and AIC with the structural range, multiplier Cramér-von Mises test (Kojadinovic et al. 2011), parametric
      bootstrap version (Genest et al. 2009), goodness-of-fit filter with Benjamini-Hochberg, Heffernan and Tawn (2004).
  Open definitions fixed by the design (section 9 of the design): CV score with the complete binomial term, PWM fallback trigger,
  interval levels, semi-parametric truncation, tail-class thresholds, AIC ties, goodness-of-fit filter, headline-river parametric test.

Schedule D9
  This module computes nothing on its own and opens no file. Every driver refuses a real-data run without --paper1-submitted (the
  gate lives in runner.py); the functions here are built and tested on synthetic samples only.

Inputs
  Arrays only: daily series (float64, NaN = missing, a non-exceedance), cluster peaks, water-year maxima, samples of (Q, H) pairs, the N1
  null replicates of the sample tau (from the P2 run), a Calendar-like object (attribute ny) or the number of water years.

Outputs
  Dataclasses and dicts (GPDFit, ThresholdChoice, Peaks, MarginalModel, SemiParametricCDF, Selection, HTFit, PairFit) consumed by
  jrp.py and the P3 driver. Log lines (import, fallbacks, checks) appended to logs/p2lib_marginals_copulas.log through p2_config.logger
  when verbose is requested; the log carries counts, flags and durations only, never a value of a series.

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  from p2lib import marginals_copulas as MC
  mm = MC.marginal_model(x, cal, "runs", MC.CV_PROBS, MC.CV_DRAWS, rng, variable="H")
  pf = MC.fit_pair(sample, (mm_Q, mm_H), tau_null_N1, dict(cond="H", u_dep_H=uH), rng)

Copied code (sources never edited, cited per function)
  code/75_p2_compute_trial.py v2: runs_peaks, intervals_peaks, gpd_terms, gpd_mle_newton, the CV kernel (_loo_inner and _cv_scores,
    rewritten here as _cv_scores_v4 with the common validation threshold of Northrop et al. 2017, the truncation of the normal
    approximation to the GPD support and the count of valid draws), ll_gumbel_point, ll_clayton, ll_frank, ll_gauss, ll_t (pointwise here), t_joint_survival, t_cdf, kendall_KC_t_v2 (the
    generic numerical K_C below uses its algorithm), multiplier_cvm_gumbel (generalised to every family and to two parameters),
    parametric_cvm_replicate_t (generalised), eta_ledford_tawn, heffernan_tawn_fit, pseudo_obs, synth_gumbel_copula.
  <EXTERNAL_ROOT>/Coastal Flooding/outputs/dao/scripts/analysis_dependence_v2.py: gumbel_ll (corrected; the
    pointwise form of script 75 is algebraically identical), clayton_ll, frank_ll, gumbel_cdf, clayton_cdf, frank_cdf; never
    gumbel_ll_buggy, never t_copula_cdf_mc, never and_rp.
  <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction): pwm_lmoments, gev_from_lmom, gev_quantile, gev_cdf,
    gev_draw, the parametric bootstrap of its section 5 (as gev_band), bh_fdr (as gof_filter).

Conventions
  Samples of pairs are arrays (n, 2) with column 0 = Q and column 1 = H; pseudo-observations likewise. theta of a family is a 1-D array
  of its parameters (empty for independence, (rho, nu) for Student t). Rates are per water year; return periods T in years; levels
  named "1yr" and "2yr" are the levels with return period T = 1 and 2 years (see event_levels). British spelling; no dashes.

Audit fix (12 September 2026; previous version code/_prev/p2lib_marginals_copulas_pre_auditfix_2026-09-12.py)
  A7 marginal_model, cvm_multiplier, cvm_parametric, ht_joint_survival and fit_pair raise ValueError when rng is None instead of
     falling back to np.random.default_rng(0). No delivered call used the fallback, and the objection is the failure mode: a future
     wiring mistake would have seeded every replicate identically from 0 and broken the replicate-level seeding rule of spec 4.9
     without raising. Every caller passes a Generator of the recorded seed path (runner.rng_for).

Zero-division guard (26 September 2026, v1.3; previous version code/_prev/p2lib_marginals_copulas_pre_zerodivguard_2026-09-26.py)
  The real P3 run of 25 September 2026 (driver 80 v7) stopped on 26 September 2026 at 04:53 in the S00 bootstrap replicate b = 448
  (mouth index 39, variable Q, CV candidate 18, p = 0.990): after a nearly singular Hessian the damped Newton line search of
  gpd_mle_newton tried the point log sigma = -1022, exp(log sigma) underflowed to 0.0, and y / sigma in gpd_terms raised
  ZeroDivisionError (numba error model "python"). Changes:
  G1 gpd_mle_newton never evaluates a point with sigma = exp(log sigma) = 0.0; it returns (NaN, NaN, NaN, NaN, NaN), the degenerate
     flag, instead.
  G2 _cv_scores_v4 excludes a candidate whose Newton fit returns the flag, or one of whose posterior draws has s = exp(dls) = 0.0 (the
     latent sites of the draw loop and of _loo_inner_v4, never reached so far), as it already excludes a candidate with too few
     exceedances (score NaN, n_valid 0), and returns a code per candidate (CV_DEGENERATE_NEWTON 1, CV_DEGENERATE_DRAW 2, else 0).
     cv_threshold_scores logs the event and select_threshold lists the excluded candidates in ThresholdChoice.degenerate (a new field
     with the default (), not packed into any replicate output). With every candidate excluded, select_threshold keeps its existing
     fallback (the lowest candidate, floor_ok False) and marginal_model fits there.
  G3 gpd_fit_mle returns a not converged fit with the reason in the same case, so gpd_fit falls back to PWM (spec 4.4 fallback).
  The guards act only where v1.2 raised: every fit, score and replicate that completed under v1.2 is unchanged bit for bit (saved P3
  checkpoints recomputed; test_id 46 of the test module). OPEN_DEFAULTS["cv_degenerate"] records the rule.

Created 11 September 2026 (P2 code build, module marginals_copulas, code design v1).
Revised 11 September 2026, v1.1 after the module review (copy before the edits:
  code/_prev/p2lib_marginals_copulas_pre_multipliercentre_2026-09-11.py): cvm_multiplier builds the centred multiplier process of
  Kojadinovic, Yan and Holmes (2011); score_test_threshold uses the expected information of Northrop and Coleman (2014) instead of the
  observed information; fit_pair tests Kendall tau-b of the raw sample (the N1 statistic) through admissibility(tau_obs=...) and
  calls select_family(independence_rule = not significant), so the independence rule applies only in the not-significant case of
  spec 4.5. No spec definition changed.
"""
import os
import sys
import math
import time
from dataclasses import dataclass, field

_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402

import numpy as np  # noqa: E402
from scipy import optimize, special, stats, integrate  # noqa: E402
from numba import njit  # noqa: E402

try:  # shared constants of the package (design section 2); local fallback keeps the module importable on its own
    from p2lib import CV_PROBS as _CV_PROBS, CV_DRAWS as _CV_DRAWS, R_H as _R_H, M_MULT as _M_MULT, B_PCVM as _B_PCVM
except Exception:  # pragma: no cover
    _CV_PROBS = tuple(round(0.90 + 0.005 * k, 3) for k in range(20)); _CV_DRAWS = 1000; _R_H = 3; _M_MULT = 1000; _B_PCVM = 500

__version__ = "marginals_copulas v1.3 (code design v2, 11 September 2026, audit fix 12 September 2026: a missing Generator raises instead of falling back to default_rng(0); review fixes: centred multiplier process, expected-information score test, tau-b admissibility statistic, independence rule in the not-significant case only; zero-division guard 26 September 2026: a GPD point with sigma = exp(log sigma) = 0 excludes the CV candidate or fails the MLE instead of raising)"
SPEC = "design_spec_paper2_2026-09-11_r6.md"
LOGFILE = C.LOGS + "/p2lib_marginals_copulas.log"

# ------------------------------------------------------------------------------------------------ constants (spec 4.1, 4.4, 4.5; D12)
CV_PROBS = np.array(_CV_PROBS, np.float64)          # 20 candidates p = 0.900 ... 0.995 (G1-5)
CV_DRAWS = int(_CV_DRAWS)                           # 1,000 posterior draws per candidate (G1-5)
R_H = int(_R_H)                                     # runs declustering of H (4.1)
M_MULT = int(_M_MULT)                               # multipliers of the Cramér-von Mises test (4.5)
B_PCVM = int(_B_PCVM)                               # parametric bootstrap replicates at headline rivers (D12)
PROFILE_LEVEL = 0.95                                # profile-likelihood intervals (D12)
ETA_LEVEL = 0.90                                    # eta interval and chi bounds of the tail class (4.5)
T_LEVELS = (1.0, 2.0, 10.0, 50.0)                   # return periods of the marginal table (4.4, 4.6)
EVENT_T = (1.0, 2.0)                                # the 1-year and 2-year event levels (4.4)
PWM_MIN_EXC = 10                                    # PWM fallback below this many exceedances (design open definition)
CV_COMMON_Z = True                                  # common random numbers across the CV candidates (variance reduction)
SCORE_MAX_PIECES = 6                                # score test: at most 6 pieces above a candidate (chi-square size)
SCORE_MIN_PER_PIECE = 5                             # score test: pieces with fewer peaks merge downward (design open definition)
SCORE_GL_N = 200                                    # score test: Gauss-Legendre nodes per piece of the expected information
SCORE_LAG_N = 80                                    # score test: Gauss-Laguerre nodes on the top piece of the expected information
SCORE_STEP = 1e-5                                   # score test: central-difference step of the per-observation scores
SCORE_GL_X, SCORE_GL_W = np.polynomial.legendre.leggauss(SCORE_GL_N)
SCORE_LAG_X, SCORE_LAG_W = special.roots_laguerre(SCORE_LAG_N)
XI_FLOOR = -0.95                                    # xi kept above the floor in the MLE (script 75)
Q_TAIL = 0.80                                       # T quantile of the Ledford and Tawn fit (4.5)
MIN_EXC_TAIL = 20                                   # exceedances needed for a determined eta (4.5)
MIN_N_COPULA = 30                                   # samples fitted where n >= 30 (4.5)
GEV_BOOT = 500                                      # parametric bootstrap draws of the GEV band (companion reconstruction script 30)
AIC_MARGIN = 2.0                                    # structural range and independence rule (4.5)
GL_X, GL_W = np.polynomial.legendre.leggauss(96)    # inner quadrature of the script 75 elliptical CDFs (reference copy)
KC_X, KC_W = np.polynomial.legendre.leggauss(64)    # outer nodes of the numerical K_C (script 75 v2 kernel)
BIG = 1e300                                         # finite stand-in for inf inside scalar minimisers
CV_DEGENERATE_NEWTON = 1                            # v1.3 guard: CV candidate excluded, Newton reached sigma = exp(log sigma) = 0
CV_DEGENERATE_DRAW = 2                              # v1.3 guard: CV candidate excluded, a posterior draw had s = exp(dls) = 0


def _de_nodes(h=1.0 / 12.0, N=48):
    """tanh-sinh (double-exponential) nodes on (-1, 1): x_k = tanh(pi/2 sinh(k h)), weights, and 1 - x_k, 1 + x_k evaluated without
    cancellation for the endpoints. Deterministic; exponential convergence with endpoint singularities (Takahasi and Mori 1974)."""
    t = h * np.arange(-N, N + 1)
    s = 0.5 * np.pi * np.sinh(t)
    x = np.tanh(s)
    w = h * 0.5 * np.pi * np.cosh(t) / np.cosh(s) ** 2
    return x, w, 2.0 / (1.0 + np.exp(2.0 * s)), 2.0 / (1.0 + np.exp(-2.0 * s))


DE_X, DE_W, DE_1MX, DE_1PX = _de_nodes()            # 97 nodes: the quadrature of the Gaussian and t CDFs below
FAMILY_NAMES = ("independence", "gumbel", "survival_clayton", "frank", "gaussian", "student_t")
TAIL_DEPENDENT = ("gumbel", "survival_clayton", "student_t")
TAIL_INDEPENDENT = ("independence", "frank", "gaussian")
RESTRICTED_CANDIDATES = ("independence", "frank", "gaussian")

OPEN_DEFAULTS = {
    "cv_score": "Northrop et al. (2017) with a common validation threshold v = the highest candidate (p = 0.995): the population is the "
                "declustered peaks above the lowest candidate (n_0), thresholds are the candidate quantiles of all valid days; under "
                "candidate c (binomial p_c = n_c / n_0, GPD above u_c) a peak above v contributes its leave-one-out predictive log "
                "density log[p_c^(-i) g_c(y_i)] and a peak at or below v its leave-one-out censored log probability "
                "log[1 - p_c^(-i) S_c(v)] (importance sampling from the normal approximation of the MLE truncated to the GPD support); "
                "largest admissible score, ties to the lower candidate. DEVIATION from the design's open definition (validation set "
                "above the lowest candidate with log p_c above and log(1 - p_c) below): that form mixes densities and probabilities "
                "in numbers that change with the candidate and selects the highest candidate on every synthetic series tried, while "
                "the cited method fixes one validation threshold for all candidates",
    "elliptical_cdf": "Gaussian and t CDFs by the deterministic tanh-sinh rule (97 nodes) on the conditional distribution instead of "
                      "the design's 96-node Gauss-Legendre rule (kept as _t_joint_survival_gl), because the Gauss-Legendre error "
                      "fails the 1e-5 density-against-mixed-derivative unit test of spec 4.5",
    "pwm_fallback": "MLE not converged, xi < -0.95, or fewer than 10 exceedances",
    "interval_level": "profile-likelihood intervals at 95 % (D12); GEV check at T = 10 and 50 with the Langbein conversion",
    "event_levels": "x_T at T = 1 and 2 years (lambda T = lambda and 2 lambda); the literal reading lambda T = 1 gives x_T = u and is "
                    "not the 1-year level of H3 (4.6); recorded as a deviation from the wording of 4.4",
    "semi_parametric": "empirical below u_m, GPD above with the sample's exceedance share; truncated GPD from the dependence threshold "
                       "for the conditioning variable",
    "tail_class": "T above its 0.80 quantile with at least 20 exceedances (else eta undetermined and the admission rests on the chi(0.90) "
                  "bound alone); eta interval by profile likelihood at 90 %; chi bounds by the delta method",
    "aic_rules": "lowest AIC among the candidates (spec 4.5); independence stays unless another family lowers AIC by more than 2 "
                 "only where the N1 tau test is not significant (restricted set; select_family(independence_rule=True), fit_pair "
                 "passes independence_rule = not significant); structural range when the best tail-dependent and best "
                 "tail-independent families lie within 2 AIC units. v1 applied the independence rule in every candidate set",
    "admissibility_tau": "the tau tested against the N1 null is Kendall tau-b of the raw (Q, H) sample with tie correction "
                         "(scipy.stats.kendalltau; the statistic of the N1 replicates tau_SH and tau_SQ, events.tau_peaks, spec 4.2 "
                         "item 3), stored as PairFit.tau; the copula fit keeps the tie-broken pseudo-observations. v1 tested the tau "
                         "of the tie-broken pseudo-observations",
    "gof_filter": "multiplier test with 1,000 multipliers, Benjamini-Hochberg at 0.05 across mouths; parametric bootstrap with B = 500 at "
                  "headline rivers only",
    "cvm_multiplier": "multiplier replicates of the centred empirical copula process (Kojadinovic, Yan and Holmes 2011): the "
                      "indicator terms minus their row means (C_n, F_n1, F_n2), the parameter term through the score influence "
                      "I^-1 s with I the mean outer product of the scores (design); the rank terms W1, W2 of Genest, Ghoudi and "
                      "Rivest (1995) are not added (scratch sizes at n = 150, 200 samples, without and with them: Gumbel 0.025 and "
                      "0.050, t 0.095 and 0.100, Frank 0.100 and 0.105, Gaussian 0.045 and 0.075). v1 omitted the centring",
    "score_test": "at most 6 pieces above a candidate (the higher candidates thinned evenly, the highest kept), pieces with fewer than "
                  "5 peaks merged downward; score statistic U' (n I)^+ U at the null MLE with the expected information "
                  "I = E[s s'] under the fitted null GPD (Northrop and Coleman 2014): per-observation scores of the piecewise model "
                  "by central differences (step 1e-5), expectation by Gauss-Legendre quadrature (200 nodes) in probability on each "
                  "piece and Gauss-Laguerre quadrature (80 nodes) on the top piece, non-finite nodes next to the endpoint dropped; "
                  "chi-square with pieces - 1 degrees of freedom; a check only, never the selector. v1 used the observed "
                  "information (numerical Hessian), anti-conservative under a true GPD (size 0.155 at n = 300, review of "
                  "11 September 2026)",
    "cv_common_z": "the posterior draws of every candidate share the same standard normal pairs (common random numbers); the scores "
                   "stay unbiased and the Monte Carlo noise no longer moves the argmax between candidates of equal merit",
    "ht_model": "Laplace margins, conditioning on the H column above its 0.90 quantile, normal pseudo-likelihood with 4 parameters",
    "cv_degenerate": "v1.3 guard (26 September 2026, P3 incident of replicate b = 448): a CV candidate whose Newton line search reaches a "
                     "trial point with sigma = exp(log sigma) = 0 (log sigma below about -745, float64 underflow), or one of whose "
                     "posterior draws has s = exp(dls) = 0, is excluded like a candidate with too few exceedances (score NaN, "
                     "n_valid 0), logged, and listed in ThresholdChoice.degenerate; with every candidate excluded the existing "
                     "fallback of select_threshold applies (lowest candidate, floor_ok False). gpd_fit_mle returns not converged in "
                     "the same case, so gpd_fit falls back to PWM. v1.2 raised ZeroDivisionError there (numba error model python); "
                     "every fit and score that did not raise is unchanged bit for bit",
}

_LOG = None


def _log(msg):
    """Append a timestamped line to logs/p2lib_marginals_copulas.log (p2_config.logger); counts, flags and durations only."""
    global _LOG
    if _LOG is None:
        _LOG = C.logger(LOGFILE)
    _LOG(msg)


def _theta(theta):
    if theta is None:
        return np.zeros(0)
    return np.atleast_1d(np.asarray(theta, np.float64))


# ================================================================================================ declustering (spec 4.1; script 75)
@njit(cache=False)
def runs_peaks(x, u, r, out):
    """Runs declustering (spec 4.1): exceedances x > u separated by fewer than r non-exceedances share a cluster; NaN is a
    non-exceedance. Peak day indices into out (first day of the cluster maximum on ties); returns the number of clusters.
    Copied from code/75_p2_compute_trial.py v2 (runs_peaks)."""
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
    """Intervals declustering (Ferro and Segers 2003; spec 4.1, D17): theta from the inter-exceedance times, C = floor(theta N) + 1
    clusters separated by the gaps strictly greater than the C-th largest, peak per cluster. Returns (clusters, theta, separating gap).
    Copied from code/75_p2_compute_trial.py v2 (intervals_peaks)."""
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


@dataclass
class Peaks:
    """Cluster peaks above a threshold: days (indices into the series), values, count, extremal index (intervals) and separating gap."""
    days: np.ndarray
    values: np.ndarray
    n: int
    theta: float
    gap: int
    method: str
    u: float


def decluster_for_marginals(x, u, method="runs", r=R_H):
    """Cluster peaks above the marginal threshold u with the declustering of spec 4.1 (design 5): method "runs" with run length r
    (H, r_H = 3 d primary) or "intervals" (Q, Ferro and Segers 2003). NaN is a non-exceedance. Returns Peaks."""
    x = np.ascontiguousarray(np.asarray(x, np.float64))
    n = x.size
    out = np.empty(max(n, 1), np.int64)
    if method == "runs":
        k = runs_peaks(x, float(u), int(r), out)
        theta, gap = np.nan, 0
    elif method == "intervals":
        exc = np.empty(max(n, 1), np.int64)
        gaps = np.empty(max(n, 1), np.int64)
        k, theta, gap = intervals_peaks(x, float(u), out, exc, gaps)
    else:
        raise ValueError("method must be runs or intervals, not %r" % (method,))
    days = out[:k].copy()
    return Peaks(days, x[days], int(k), float(theta), int(gap), method, float(u))


# ================================================================================================ GPD (spec 4.4; script 75 kernels)
def gpd_nll(ls, xi, y):
    """GPD negative log-likelihood of the exceedances y in (log sigma, xi), inf outside the support, series form for |xi| < 1e-6
    (spec 4.4). numpy counterpart of the numba kernel gpd_terms of code/75_p2_compute_trial.py v2."""
    y = np.asarray(y, np.float64)
    n = y.size
    if n == 0:
        return 0.0
    w = y / math.exp(ls)
    z = 1.0 + xi * w
    if np.any(z <= 0.0):
        return np.inf
    if abs(xi) < 1e-6:
        s1 = w.sum()
        return n * ls + s1 + xi * (s1 - 0.5 * (w * w).sum())
    return n * ls + (1.0 + 1.0 / xi) * np.log(z).sum()


@njit(cache=False)
def gpd_terms(ls, xi, y, lo):
    """GPD negative log-likelihood of y[lo:] (exceedances) in (log sigma, xi) with the analytic gradient and Hessian:
    (nll, g_ls, g_xi, h_ls_ls, h_ls_xi, h_xi_xi); nll is inf where 1 + xi y / sigma <= 0; series form for |xi| < 1e-6.
    Copied from code/75_p2_compute_trial.py v2 (gpd_terms)."""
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
    """Damped Newton maximum likelihood of the GPD in (log sigma, xi), xi kept above -0.95, gradient steps where the Hessian is not
    positive definite; returns (ls, xi, h00, h01, h11) at the optimum. Copied from code/75_p2_compute_trial.py v2 (gpd_mle_newton).
    Guard G1 of v1.3 (26 September 2026, P3 incident): a point whose scale sigma = exp(log sigma) underflows to 0.0 (log sigma below
    about -745; replicate b = 448 reached -1022 in the first backtracking trial after a nearly singular Hessian) is never passed to
    gpd_terms, where y / sigma raised ZeroDivisionError under the numba error model "python"; the function returns
    (NaN, NaN, NaN, NaN, NaN) instead, the degenerate flag that _cv_scores_v4 and gpd_fit_mle test with isnan. The guard needs at
    least one exceedance (n > 0), the only case in which v1.2 divided; every other point follows the v1.2 code unchanged, and v1.2
    never returned a NaN log sigma."""
    n_exc = y.size - lo
    if n_exc > 0 and np.exp(ls) == 0.0:
        return np.nan, np.nan, np.nan, np.nan, np.nan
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
                if n_exc > 0 and np.exp(nls) == 0.0:          # guard G1 (v1.3): sigma underflows to 0, v1.2 raised here
                    return np.nan, np.nan, np.nan, np.nan, np.nan
                nf, a0, a1, b00, b01, b11 = gpd_terms(nls, nxi, y, lo)
                if nf < f:
                    ls, xi, f, g0, g1, h00, h01, h11 = nls, nxi, nf, a0, a1, b00, b01, b11
                    moved = True
                    break
            step *= 0.5
        if (not moved) or (abs(step * d0) < 1e-12 and abs(step * d1) < 1e-12):
            break
    return ls, xi, h00, h01, h11


@dataclass
class GPDFit:
    """GPD fit above the threshold u: sigma, xi, exceedance count n, log-likelihood, observed information in (log sigma, xi),
    convergence flag, method ("mle" or "pwm") and the reason of a fallback."""
    u: float
    sigma: float
    xi: float
    n: int
    loglik: float
    info: np.ndarray
    converged: bool
    method: str
    fallback_reason: str = ""

    @property
    def ok(self):
        return np.isfinite(self.sigma) and self.sigma > 0 and np.isfinite(self.xi)

    @property
    def aic(self):
        return 4.0 - 2.0 * self.loglik


def _moment_start(y):
    m, v = y.mean(), y.var()
    xi0 = 0.5 * (1.0 - m * m / v) if v > 0 else 0.1
    s0 = max(m * (1.0 - xi0), 1e-3)
    return math.log(s0), xi0


def gpd_fit_mle(y, u=0.0):
    """Maximum likelihood GPD fit of the exceedances y (values above u minus u) by damped Newton (script 75 gpd_mle_newton), xi kept
    above -0.95; returns GPDFit with sigma, xi, the observed information and a convergence flag (spec 4.4). Converged means a finite
    optimum with a small gradient, a positive definite Hessian and xi above the floor. Guard G3 of v1.3 (26 September 2026): when the
    Newton search reaches sigma = exp(log sigma) = 0 (gpd_mle_newton returns the NaN flag, where v1.2 raised ZeroDivisionError) the fit
    is returned not converged with the reason, so gpd_fit falls back to PWM; the event is logged."""
    y = np.ascontiguousarray(np.asarray(y, np.float64))
    n = y.size
    if n < 2 or np.any(y < 0) or not np.all(np.isfinite(y)):
        return GPDFit(float(u), np.nan, np.nan, n, np.nan, np.full((2, 2), np.nan), False, "mle", "fewer than 2 exceedances or invalid")
    ls0, xi0 = _moment_start(y)
    ls, xi, h00, h01, h11 = gpd_mle_newton(y, 0, ls0, xi0)
    if np.isnan(ls):                                    # guard G3 (v1.3): only where v1.2 raised
        _log("gpd_fit_mle: the Newton line search reached sigma = exp(log sigma) = 0 on %d exceedances (degenerate); returned not "
             "converged, so gpd_fit falls back to PWM (v1.3 guard; v1.2 raised ZeroDivisionError)" % n)
        return GPDFit(float(u), np.nan, np.nan, n, np.nan, np.full((2, 2), np.nan), False, "mle",
                      "newton line search reached sigma = 0 (degenerate)")
    f, g0, g1, h00, h01, h11 = gpd_terms(ls, xi, y, 0)
    det = h00 * h11 - h01 * h01
    tol = 1e-4 * math.sqrt(n)
    conv = bool(np.isfinite(f) and max(abs(g0), abs(g1)) < tol and h00 > 0 and det > 0 and xi > XI_FLOOR + 1e-9)
    info = np.array([[h00, h01], [h01, h11]], np.float64)
    return GPDFit(float(u), math.exp(ls), float(xi), n, -float(f) if np.isfinite(f) else np.nan, info, conv, "mle",
                  "" if conv else "newton did not converge or xi at the floor")


def gpd_fit_pwm(y, u=0.0):
    """Probability-weighted moments GPD fit (Hosking and Wallis 1987): xi = 2 - b0/(b0 - 2 a1), sigma = 2 b0 a1/(b0 - 2 a1) with the
    unbiased PWMs b0 = mean and a1 = E[X (1 - F(X))] (the design writes b1 for a1); the fallback of spec 4.4 when the MLE does not
    converge, xi < -0.95 or fewer than 10 exceedances (design open definition)."""
    y = np.asarray(y, np.float64)
    n = y.size
    if n < 2 or not np.all(np.isfinite(y)):
        return GPDFit(float(u), np.nan, np.nan, n, np.nan, np.full((2, 2), np.nan), False, "pwm", "fewer than 2 exceedances")
    xs = np.sort(y)
    j = np.arange(n, dtype=np.float64)
    b0 = xs.mean()
    a1 = (xs * ((n - 1 - j) / (n - 1))).sum() / n      # unbiased alpha_1 = E[X (1 - F(X))] of Hosking and Wallis (= b0 - beta_1)
    d = b0 - 2.0 * a1
    if d <= 0 or b0 <= 0:
        return GPDFit(float(u), np.nan, np.nan, n, np.nan, np.full((2, 2), np.nan), False, "pwm", "degenerate moments")
    xi = 2.0 - b0 / d
    sigma = 2.0 * b0 * a1 / d
    f, g0, g1, h00, h01, h11 = gpd_terms(math.log(sigma), xi, np.ascontiguousarray(y), 0)
    info = np.array([[h00, h01], [h01, h11]], np.float64)
    return GPDFit(float(u), float(sigma), float(xi), n, -float(f) if np.isfinite(f) else np.nan, info, True, "pwm", "")


def gpd_fit(y, u=0.0, min_exc=PWM_MIN_EXC):
    """GPD fit of spec 4.4: maximum likelihood, with the PWM fallback when the MLE does not converge, xi < -0.95 or the exceedances
    number fewer than min_exc (10, design open definition). The fallback reason is recorded."""
    y = np.asarray(y, np.float64)
    if y.size < min_exc:
        fit = gpd_fit_pwm(y, u)
        fit.fallback_reason = "fewer than %d exceedances" % min_exc
        return fit
    fit = gpd_fit_mle(y, u)
    if fit.converged and fit.ok and fit.xi >= XI_FLOOR:
        return fit
    reason = fit.fallback_reason or "xi below the floor"
    fb = gpd_fit_pwm(y, u)
    fb.fallback_reason = "mle: " + reason
    return fb


def gpd_cdf(x, u, sigma, xi):
    """GPD distribution function above u: 1 - (1 + xi (x - u)/sigma)^(-1/xi), 0 below u, 1 beyond the upper endpoint (xi < 0)."""
    x = np.asarray(x, np.float64)
    z = np.maximum(x - u, 0.0) / sigma
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        if abs(xi) < 1e-9:
            F = 1.0 - np.exp(-z)
        else:
            t = 1.0 + xi * z
            F = np.where(t > 0, 1.0 - np.power(np.where(t > 0, t, 1.0), -1.0 / xi), 1.0)
    return np.where(x < u, 0.0, F)


def gpd_survival(x, u, sigma, xi):
    """1 - gpd_cdf, with survival 1 below u."""
    return 1.0 - gpd_cdf(x, u, sigma, xi)


def gpd_quantile(p, u, sigma, xi):
    """GPD quantile above u: u + (sigma/xi)[(1 - p)^(-xi) - 1]; xi = 0 limit u - sigma log(1 - p)."""
    p = np.asarray(p, np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        if abs(xi) < 1e-9:
            return u - sigma * np.log1p(-p)
        return u + sigma / xi * (np.power(1.0 - p, -xi) - 1.0)


def gpd_return_level(u, sigma, xi, lam, T):
    """Return level x_T = u + (sigma/xi)[(lambda T)^xi - 1], lambda = clusters per water year, T in years; xi = 0 limit
    u + sigma log(lambda T) (spec 4.4)."""
    lamT = np.asarray(lam * np.asarray(T, np.float64), np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        if abs(xi) < 1e-9:
            return u + sigma * np.log(lamT)
        return u + sigma / xi * (np.power(lamT, xi) - 1.0)


def _g_lamT(xi, loglamT):
    """((lambda T)^xi - 1)/xi with the xi = 0 limit log(lambda T)."""
    if abs(xi) < 1e-8:
        return loglamT
    return math.expm1(xi * loglamT) / xi


def _profile_nll_xT(xT, y, u, loglamT, xi_bounds):
    """Profile negative log-likelihood of the return level x_T: sigma = (x_T - u)/g(xi) and the minimum over xi (grid then Brent)."""
    d = xT - u
    if d <= 0:
        return np.inf

    def f(xi):
        g = _g_lamT(xi, loglamT)
        if g <= 0:
            return BIG
        val = gpd_nll(math.log(d / g), xi, y)
        return val if np.isfinite(val) else BIG
    grid = np.linspace(xi_bounds[0], xi_bounds[1], 25)
    vals = np.array([f(v) for v in grid])
    if vals.min() >= BIG:
        return np.inf
    k = int(np.argmin(vals))
    a, b = grid[max(k - 1, 0)], grid[min(k + 1, grid.size - 1)]
    r = optimize.minimize_scalar(f, bounds=(a, b), method="bounded", options=dict(xatol=1e-6))
    best = min(float(r.fun), float(vals[k]))
    return best if best < BIG else np.inf


def profile_interval_return_level(y, u, lam, T, level=PROFILE_LEVEL, fit=None, xi_bounds=(XI_FLOOR, 1.5)):
    """Profile-likelihood interval of x_T (spec 4.4, D12): the GPD likelihood reparametrised in (x_T, xi), profiled over xi and cut at
    chi-square(1) at the level (95 %). y = exceedances above u, lam = clusters per water year, T in years. Returns (lo, hi); NaN when
    lambda T <= 1 (the return level is not above the threshold) or the fit fails; hi = inf when the upper cut is not reached within
    2^24 times the point excess."""
    y = np.asarray(y, np.float64)
    lamT = lam * T
    if y.size < 2 or lamT <= 1.0:
        return np.nan, np.nan
    if fit is None:
        fit = gpd_fit(y, u)
    if not fit.ok:
        return np.nan, np.nan
    loglamT = math.log(lamT)
    xT = float(gpd_return_level(u, fit.sigma, fit.xi, lam, T))
    nll_fit = gpd_nll(math.log(fit.sigma), fit.xi, y)
    nll_min = min(nll_fit, _profile_nll_xT(xT, y, u, loglamT, xi_bounds))
    crit = stats.chi2.ppf(level, 1) / 2.0

    def D(x):
        return _profile_nll_xT(x, y, u, loglamT, xi_bounds) - nll_min - crit
    ex = xT - u
    if not (ex > 0) or not (D(xT) < 0):
        return np.nan, np.nan
    lo = np.nan
    fac = 0.5
    for _ in range(60):
        xl = u + ex * fac
        if D(xl) > 0:
            lo = optimize.brentq(D, xl, xT, xtol=1e-6 * max(ex, 1e-12), maxiter=200)
            break
        fac *= 0.5
    hi = np.inf
    fac = 2.0
    for _ in range(24):
        xh = u + ex * fac
        if D(xh) > 0:
            hi = optimize.brentq(D, xT, xh, xtol=1e-6 * max(ex, 1e-12), maxiter=200)
            break
        fac *= 2.0
    return float(lo), float(hi)


def event_levels(fit, lam, T=EVENT_T):
    """The 1-year and 2-year event levels (spec 4.4): x_T at T = 1 and 2 years, lambda T = lambda and 2 lambda with lambda the
    cluster rate per water year. Deviation recorded (OPEN_DEFAULTS["event_levels"]): the wording "x_T at lambda T = 1 and 2" of 4.4
    would give x_T = u at lambda T = 1, the threshold, not the level of return period 1 year that H3 and 4.6 evaluate; the literal
    values are returned beside as lamT_1 and lamT_2 for the record."""
    out = {"T_years": tuple(float(t) for t in T), "reading": "T in years (lambda T = lambda T)", "lam": float(lam)}
    for t in T:
        out["%dyr" % int(t)] = float(gpd_return_level(fit.u, fit.sigma, fit.xi, lam, t)) if fit.ok else np.nan
    for k in (1, 2):
        out["lamT_%d" % k] = float(gpd_return_level(fit.u, fit.sigma, fit.xi, 1.0, k)) if fit.ok else np.nan
    return out


# ================================================================================================ CV threshold selection (4.1, 4.4)
@njit(cache=False, fastmath=True)
def _loo_inner_v4(y, lo, dls, dxi, Sv, acc_inv, acc_S):
    """One posterior draw: accumulate 1 / g(y_i | draw) and S_v(draw) / g(y_i | draw) over the exceedances y[lo:] for the
    importance-sampling leave-one-out estimates (Northrop et al. 2017). Adapted from _loo_inner of code/75_p2_compute_trial.py v2
    (exponential limit for |xi| < 1e-8; the timing proxy's shared likelihood pass dropped)."""
    s = np.exp(dls)
    if abs(dxi) < 1e-8:
        for i in range(lo, y.size):
            inv = np.exp(min(max(dls + y[i] / s, -700.0), 700.0))
            acc_inv[i - lo] += inv
            acc_S[i - lo] += Sv * inv
        return
    e = 1.0 + 1.0 / dxi
    for i in range(lo, y.size):
        z = 1.0 + dxi * y[i] / s
        lz = np.log(max(z, 1e-300))
        inv = np.exp(min(max(dls + e * lz, -700.0), 700.0))
        acc_inv[i - lo] += inv
        acc_S[i - lo] += Sv * inv


@njit(cache=False)
def _cv_scores_v4(xs, starts, us, Z, out, n_valid, min_exc):
    """numba core of the cross-validation score (Northrop et al. 2017; OPEN_DEFAULTS["cv_score"]): xs sorted cluster peaks above the
    lowest candidate (n_0 of them, the common population), starts[c] the first index above candidate threshold us[c], the validation
    threshold v = us[-1] (the highest candidate), Z candidates x nsim x 2 standard normal draws. Per candidate: GPD MLE (Newton),
    Cholesky of the inverse observed information, nsim draws of the normal approximation truncated to the GPD support (a draw whose
    endpoint falls below the largest exceedance is dropped), then over the peaks: above v the leave-one-out predictive log density
    log[p_c^(-i) g_c(y_i)], with g_c^(-i)(y_i) = [mean_d 1/g_d(y_i)]^(-1); at or below v the leave-one-out censored log probability
    log[1 - p_c^(-i) S_c^(-i)(v)], with S_c^(-i)(v) the importance-weighted posterior mean of the GPD survival at v (the plain
    posterior mean for a peak below u_c, which enters no GPD likelihood); p_c^(-i) = (n_c - 1{y_i > u_c}) / (n_0 - 1). Kernel
    structure from _cv_scores of code/75_p2_compute_trial.py v2.
    Guard G2 of v1.3 (26 September 2026, P3 incident): a candidate whose GPD fit returns the degenerate flag of gpd_mle_newton (the
    Newton search reached sigma = exp(log sigma) = 0), or one of whose posterior draws has s = exp(dls) = 0 (where the divisions by s
    of the draw loop and of _loo_inner_v4 raised ZeroDivisionError in v1.2), is excluded exactly as a candidate with too few
    exceedances: out[c] = NaN, n_valid[c] = 0. Returns an int64 array with one code per candidate: CV_DEGENERATE_NEWTON (1),
    CV_DEGENERATE_DRAW (2), 0 otherwise (v1.2 returned nothing). Every candidate that v1.2 computed without raising is computed by
    the same operations in the same order."""
    n_all = xs.size
    nsim = Z.shape[1]
    v = us[starts.size - 1]
    iv = starts[starts.size - 1]
    flag = np.zeros(starts.size, np.int64)
    for c in range(starts.size):
        lo = starts[c]
        ny = n_all - lo
        if ny < min_exc:
            out[c] = np.nan
            n_valid[c] = 0
            continue
        y = xs - us[c]
        dv = v - us[c]
        m = 0.0
        vv = 0.0
        for i in range(lo, n_all):
            m += y[i]
        m /= ny
        for i in range(lo, n_all):
            vv += (y[i] - m) ** 2
        vv /= ny
        xi0 = 0.5 * (1.0 - m * m / vv) if vv > 0.0 else 0.1
        s0 = max(m * (1.0 - xi0), 1e-3)
        ls, xi, h00, h01, h11 = gpd_mle_newton(y, lo, np.log(s0), xi0)
        if np.isnan(ls):                                # guard G2 (v1.3): degenerate fit, v1.2 raised inside the Newton search
            out[c] = np.nan
            n_valid[c] = 0
            flag[c] = 1                                 # CV_DEGENERATE_NEWTON
            continue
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
        ymax = y[n_all - 1]
        acc_inv = np.zeros(ny)
        acc_S = np.zeros(ny)
        sumS = 0.0
        nv = 0
        degenerate = False
        for d in range(nsim):
            dls = ls + L00 * Z[c, d, 0]
            dxi = xi + L10 * Z[c, d, 0] + L11 * Z[c, d, 1]
            s = np.exp(dls)
            if s == 0.0:                                # guard G2 (v1.3): v1.2 divided by s = 0 below or in _loo_inner_v4
                degenerate = True
                break
            if dxi < 0.0 and 1.0 + dxi * ymax / s <= 0.0:
                continue
            nv += 1
            if dv <= 0.0:
                Sv = 1.0
            elif abs(dxi) < 1e-8:
                Sv = np.exp(-dv / s)
            else:
                zv = 1.0 + dxi * dv / s
                Sv = zv ** (-1.0 / dxi) if zv > 0.0 else 0.0
            sumS += Sv
            _loo_inner_v4(y, lo, dls, dxi, Sv, acc_inv, acc_S)
        if degenerate:
            out[c] = np.nan
            n_valid[c] = 0
            flag[c] = 2                                 # CV_DEGENERATE_DRAW
            continue
        if nv == 0:
            out[c] = np.nan
            n_valid[c] = 0
            continue
        n0m1 = n_all - 1.0
        sc = 0.0
        # peaks at or below u_c (not exceedances of the candidate): censored at v with the plain posterior mean of S(v)
        if lo > 0:
            P = 1.0 - (ny / n0m1) * (sumS / nv)
            sc += lo * np.log(max(P, 1e-300))
        pm = (ny - 1.0) / n0m1
        for i in range(lo, n_all):
            k = i - lo
            if i < iv:
                P = 1.0 - pm * (acc_S[k] / acc_inv[k])
                sc += np.log(max(P, 1e-300))
            else:
                sc += np.log(max(pm, 1e-300)) + np.log(nv / acc_inv[k])
        out[c] = sc
        n_valid[c] = nv
    return flag


def candidate_thresholds(peaks, probs, thresholds=None):
    """Candidate thresholds u_c of the CV selection: the candidate quantiles of all valid days when given (marginal_model passes them,
    design open definition); otherwise the script 75 proxy, the quantiles of the peaks at 1 - (1 - p)/(1 - p_0)."""
    probs = np.asarray(probs, np.float64)
    if thresholds is not None:
        us = np.asarray(thresholds, np.float64)
        assert us.size == probs.size, "one threshold per candidate"
        return us
    xs = np.sort(np.asarray(peaks, np.float64))
    p0 = probs[0]
    q = np.where(probs > p0, 1 - (1 - probs) / (1 - p0), 0.0)
    return np.where(probs > p0, np.quantile(xs, q), xs[0] - 1e-9)


def cv_threshold_scores(peaks, probs, nsim, rng, thresholds=None, min_exc=PWM_MIN_EXC, Z=None, common_z=CV_COMMON_Z, info=None):
    """Cross-validation threshold scores (spec 4.1, 4.4; Northrop et al. 2017; G1-5): candidates probs (p = 0.90 to 0.995 in steps of
    0.005), the population = the declustered peaks above the lowest candidate (n_0), the validation threshold v = the highest
    candidate; per candidate a GPD fit to the peaks above u_c, nsim posterior draws from the normal approximation of the MLE (Z from
    rng, kind CV) and the leave-one-out log score: the predictive log density log[p_c^(-i) g_c(y_i)] of every peak above v plus the
    censored log probability log[1 - p_c^(-i) S_c(v)] of every peak at or below v, p_c = n_c / n_0 (OPEN_DEFAULTS["cv_score"]).
    Returns the score per candidate (NaN where fewer than min_exc peaks lie above u_c). numba kernel from script 75 (_cv_scores,
    cv_threshold_select_v2) rewritten as _cv_scores_v4. common_z (default True): the same nsim standard normal pairs drive every
    candidate's posterior draws (common random numbers), which leaves every score unbiased and makes the Monte Carlo noise move the
    candidates together instead of the argmax.
    v1.3 (26 September 2026, guard G2): a candidate excluded as degenerate by the kernel (the Newton fit or a posterior draw reached
    sigma = 0) also scores NaN; the event is logged (candidate indices and codes, counts only), and when a dict is passed as info it
    receives n_valid (valid draws per candidate), degenerate (indices of the excluded candidates) and degenerate_code (1 Newton,
    2 draw). The returned scores keep their v1.2 form."""
    probs = np.asarray(probs, np.float64)
    xs = np.sort(np.asarray(peaks, np.float64))
    us = candidate_thresholds(xs, probs, thresholds)
    starts = np.searchsorted(xs, us, side="right").astype(np.int64)
    if Z is None:
        if common_z:
            Z = np.ascontiguousarray(np.broadcast_to(rng.standard_normal((int(nsim), 2)), (probs.size, int(nsim), 2)))
        else:
            Z = rng.standard_normal((probs.size, int(nsim), 2))
    out = np.empty(probs.size)
    nv = np.empty(probs.size, np.int64)
    flag = _cv_scores_v4(xs, starts, np.ascontiguousarray(us, np.float64), np.ascontiguousarray(Z, np.float64), out, nv, int(min_exc))
    deg = np.flatnonzero(np.asarray(flag) != 0)
    if deg.size:
        _log("cv_threshold_scores: %d of %d candidates excluded as degenerate, indices %s, codes %s (1 = the Newton search reached "
             "sigma = exp(log sigma) = 0, 2 = a posterior draw had s = 0; score NaN, n_valid 0; v1.3 guard, v1.2 raised "
             "ZeroDivisionError), %d peaks above the lowest candidate, %d draws"
             % (deg.size, probs.size, deg.tolist(), [int(flag[c]) for c in deg], xs.size, int(Z.shape[1])))
    if info is not None:
        info["n_valid"] = nv.copy()
        info["degenerate"] = tuple(int(c) for c in deg)
        info["degenerate_code"] = tuple(int(flag[c]) for c in deg)
    return out


@dataclass
class ThresholdChoice:
    """The CV threshold choice: candidate p and threshold u, index, scores, exceedance counts, admissibility (floor), flags.
    degenerate (v1.3, 26 September 2026): indices of the candidates the CV kernel excluded because the GPD fit or a posterior draw
    reached sigma = 0 (guard G2; score NaN, so never admissible); () when none, and for objects built without it."""
    p: float
    u: float
    index: int
    probs: np.ndarray
    thresholds: np.ndarray
    scores: np.ndarray
    n_exc: np.ndarray
    admissible: np.ndarray
    n_wy: int
    floor_ok: bool
    n_ties: int
    n_peaks_validation: int
    degenerate: tuple = ()


def select_threshold(peaks, probs, n_wy, nsim, rng, thresholds=None, min_exc=PWM_MIN_EXC):
    """The admissible candidate (at least n_wy peaks above it, one cluster per water year) with the largest CV score, ties to the
    lower candidate (spec 4.1, D17; design 5); repeated inside every bootstrap replicate. When no candidate is admissible the lowest
    candidate is returned with floor_ok False. Returns ThresholdChoice. v1.3 (26 September 2026): candidates excluded as degenerate by
    the CV kernel (guard G2) score NaN and are therefore not admissible; their indices are kept in ThresholdChoice.degenerate, and
    when every candidate is excluded the rule above returns the lowest candidate with floor_ok False."""
    probs = np.asarray(probs, np.float64)
    xs = np.sort(np.asarray(peaks, np.float64))
    us = candidate_thresholds(xs, probs, thresholds)
    starts = np.searchsorted(xs, us, side="right")
    n_exc = xs.size - starts
    cv_info = {}
    scores = cv_threshold_scores(xs, probs, nsim, rng, thresholds=us, min_exc=min_exc, info=cv_info)
    adm = np.isfinite(scores) & (n_exc >= int(n_wy))
    if adm.any():
        sc = np.where(adm, scores, -np.inf)
        idx = int(np.argmax(sc))
        ties = int(np.sum(np.isclose(sc, sc[idx], rtol=0, atol=1e-9))) - 1
        floor_ok = True
    else:
        idx, ties, floor_ok = 0, 0, False
    return ThresholdChoice(float(probs[idx]), float(us[idx]), idx, probs, us, scores, n_exc.astype(np.int64), adm, int(n_wy),
                           floor_ok, ties, int(xs.size), tuple(cv_info.get("degenerate", ())))


# ------------------------------------------------------------------------------------------------ score test (Northrop and Coleman 2014)
def _piecewise_nll(theta, y, b, piece):
    """Negative log-likelihood of the piecewise-constant-shape GPD: theta = (log sigma_0, xi_0 ... xi_m), breakpoints b (m + 1
    values, b[0] the candidate threshold), piece[i] the piece of y[i]; scale continuous across breakpoints."""
    m1 = b.size
    ls0 = theta[0]
    xis = theta[1:]
    sig = np.empty(m1)
    sig[0] = math.exp(ls0)
    logS = np.zeros(m1)
    for j in range(1, m1):
        w = b[j] - b[j - 1]
        z = 1.0 + xis[j - 1] * w / sig[j - 1]
        if z <= 0:
            return np.inf
        sig[j] = sig[j - 1] + xis[j - 1] * w
        if sig[j] <= 0:
            return np.inf
        logS[j] = logS[j - 1] + (-(1.0 / xis[j - 1]) * math.log(z) if abs(xis[j - 1]) > 1e-8 else -w / sig[j - 1])
    xi = xis[piece]
    s = sig[piece]
    z = 1.0 + xi * (y - b[piece]) / s
    if np.any(z <= 0):
        return np.inf
    small = np.abs(xi) < 1e-8
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(small, (y - b[piece]) / s, (1.0 / np.where(small, 1.0, xi) + 1.0) * np.log(z))
    return float(np.sum(np.log(s) + term - logS[piece]))


def _piecewise_logf(theta, y, b):
    """Pointwise log density of the piecewise-constant-shape GPD of _piecewise_nll (same parametrisation, scale continuous across
    breakpoints): log f(y) = log S(b_j) - log sigma_j - (1/xi_j + 1) log(1 + xi_j (y - b_j)/sigma_j) on piece j, the exponential limit
    for |xi_j| < 1e-8; NaN outside the support. Vectorised in y; the per-observation scores of score_test_threshold use it."""
    theta = np.asarray(theta, np.float64)
    y = np.asarray(y, np.float64)
    m1 = b.size
    xis = theta[1:]
    sig = np.empty(m1)
    sig[0] = math.exp(theta[0])
    logS = np.zeros(m1)
    for j in range(1, m1):
        w = b[j] - b[j - 1]
        a = xis[j - 1] * w / sig[j - 1]
        if a <= -1.0:
            return np.full(y.shape, np.nan)
        sig[j] = sig[j - 1] + xis[j - 1] * w
        if sig[j] <= 0:
            return np.full(y.shape, np.nan)
        logS[j] = logS[j - 1] + (-math.log1p(a) / xis[j - 1] if abs(xis[j - 1]) > 1e-8 else -w / sig[j - 1])
    piece = np.clip(np.searchsorted(b, y, side="right") - 1, 0, m1 - 1)
    xi = xis[piece]
    s = sig[piece]
    w = y - b[piece]
    small = np.abs(xi) < 1e-8
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        a = xi * w / s
        lz = np.log1p(np.where(a > -1.0, a, np.nan))
        term = np.where(small, w / s, (1.0 / np.where(small, 1.0, xi) + 1.0) * lz)
    return logS[piece] - np.log(s) - term


def _piecewise_scores(theta, y, b, h=None):
    """Per-observation scores d log f(y_i) / d theta of the piecewise model by central differences with step h (SCORE_STEP):
    array (n, d), d = 1 + pieces."""
    h = SCORE_STEP if h is None else float(h)
    theta = np.asarray(theta, np.float64)
    y = np.atleast_1d(np.asarray(y, np.float64))
    d = theta.size
    S = np.empty((y.size, d))
    with np.errstate(invalid="ignore"):
        for k in range(d):
            e = np.zeros(d)
            e[k] = h
            S[:, k] = (_piecewise_logf(theta + e, y, b) - _piecewise_logf(theta - e, y, b)) / (2.0 * h)
    return S


def _gpd_x_of_t(t, u, sigma, xi):
    """GPD level above u whose log survival is -t: x = u + sigma expm1(xi t)/xi (u + sigma t for |xi| < 1e-12); exact for large t,
    where 1 - F underflows in a probability-scale quantile."""
    t = np.asarray(t, np.float64)
    if abs(xi) < 1e-12:
        return u + sigma * t
    with np.errstate(over="ignore", invalid="ignore"):
        return u + sigma * np.expm1(xi * t) / xi


def _score_expected_information(theta0, b, u, sigma, xi, h=None):
    """Expected information per observation I = E[s s'] of the piecewise model at theta0 under the fitted null GPD (u, sigma, xi),
    the information of the score test of Northrop and Coleman (2014): per-observation scores (_piecewise_scores) at quadrature nodes,
    Gauss-Legendre with SCORE_GL_N nodes in probability on every piece below the top one and Gauss-Laguerre with SCORE_LAG_N nodes in
    t = -log(1 - F) on the top piece; nodes whose score is not finite (next to the upper endpoint when xi < 0, or a level beyond the
    float range) are dropped. Returns (I, nodes used, nodes dropped); (None, 0, 0) when a breakpoint lies outside the null support."""
    b = np.asarray(b, np.float64)
    if abs(xi) < 1e-12:
        tb = (b - u) / sigma
    else:
        ab = xi * (b - u) / sigma
        if np.any(ab <= -1.0):
            return None, 0, 0
        tb = np.log1p(ab) / xi
    Fb = -np.expm1(-tb)
    xs, ws = [], []
    for j in range(b.size - 1):
        a0, a1 = Fb[j], Fb[j + 1]
        p = a0 + (a1 - a0) * (SCORE_GL_X + 1.0) / 2.0
        xs.append(_gpd_x_of_t(-np.log1p(-p), u, sigma, xi))
        ws.append((a1 - a0) / 2.0 * SCORE_GL_W)
    xs.append(_gpd_x_of_t(tb[-1] + SCORE_LAG_X, u, sigma, xi))
    ws.append(math.exp(-tb[-1]) * SCORE_LAG_W)
    xq = np.concatenate(xs)
    wq = np.concatenate(ws)
    Sq = _piecewise_scores(theta0, xq, b, h)
    ok = np.isfinite(xq) & np.all(np.isfinite(Sq), axis=1)
    info = (Sq[ok] * wq[ok, None]).T @ Sq[ok]
    return info, int(ok.sum()), int((~ok).sum())


def score_test_threshold(peaks, probs, thresholds=None, min_per_piece=SCORE_MIN_PER_PIECE, min_exc=PWM_MIN_EXC,
                         max_pieces=SCORE_MAX_PIECES):
    """Northrop and Coleman (2014) score test per candidate (spec 4.1; a check beside the CV choice, never the selector): for
    candidate c the n peaks above u_c follow a GPD with a constant shape (H0) against piecewise-constant shapes on the higher
    candidates with a continuous scale (H1); score statistic S = U' (n I)^+ U at the null MLE, U the total score (sum of the
    per-observation scores of the piecewise model, central differences), I the EXPECTED information per observation under the fitted
    null GPD (_score_expected_information), chi-square with (pieces - 1) degrees of freedom (OPEN_DEFAULTS["score_test"]). The
    breakpoints are at most max_pieces - 1 of the higher candidates, thinned evenly and always including the highest; pieces with
    fewer than min_per_piece peaks are merged downward (design open definition); a candidate with one piece, fewer than min_exc peaks,
    a null fit outside the data support or a non-finite score gets NaN. v1 of this module used the observed information (numerical
    Hessian at the null MLE); the review of 11 September 2026 measured its size under a true GPD H0 at 0.155 (n = 300) against 0.025
    with the expected information and 0.045 for the likelihood-ratio statistic (n = 600), so the v1 note that a likelihood-ratio
    reference agreed with the observed-information size did not hold. Returns the p-value per candidate."""
    probs = np.asarray(probs, np.float64)
    xs = np.sort(np.asarray(peaks, np.float64))
    us = candidate_thresholds(xs, probs, thresholds)
    pv = np.full(probs.size, np.nan)
    for c in range(probs.size):
        y = xs[xs > us[c]]
        if y.size < min_exc:
            continue
        higher = [k for k in range(c + 1, probs.size) if us[k] > us[c] and (k == c + 1 or us[k] > us[k - 1])]
        if len(higher) > max_pieces - 1:
            sel = np.unique(np.round(np.linspace(0, len(higher) - 1, max_pieces - 1)).astype(int))
            higher = [higher[i] for i in sel]
        b = [us[c]]
        for k in higher:
            if us[k] > b[-1]:
                b.append(us[k])
        b = np.array(b, np.float64)
        # merge pieces with too few peaks downward
        keep = [0]
        for j in range(1, b.size):
            top = b[j + 1] if j + 1 < b.size else np.inf
            n_here = int(np.sum((y >= b[j]) & (y < top)))
            if n_here >= min_per_piece:
                keep.append(j)
        b = b[keep]
        # the top piece may still be short after merging: drop breakpoints from the top until it holds min_per_piece
        while b.size > 1 and int(np.sum(y >= b[-1])) < min_per_piece:
            b = b[:-1]
        if b.size < 2:
            continue
        piece = np.searchsorted(b, y, side="right") - 1
        fit = gpd_fit(y - us[c], us[c])
        if not fit.ok:
            continue
        m1 = b.size
        th0 = np.r_[math.log(fit.sigma), np.full(m1, fit.xi)]
        f0 = _piecewise_nll(th0, y, b, piece)
        if not np.isfinite(f0):
            continue
        Sy = _piecewise_scores(th0, y, b)
        if not np.all(np.isfinite(Sy)):
            continue
        U = Sy.sum(axis=0)
        info, n_nodes, _n_dropped = _score_expected_information(th0, b, us[c], fit.sigma, fit.xi)
        if info is None or n_nodes == 0 or not np.all(np.isfinite(info)):
            continue
        try:
            S = float(U @ np.linalg.pinv(y.size * info) @ U)
        except np.linalg.LinAlgError:
            continue
        df = m1 - 1
        pv[c] = float(stats.chi2.sf(max(S, 0.0), df)) if df > 0 else np.nan
    return pv


# ================================================================================================ marginal model (4.4)
@dataclass
class MarginalModel:
    """Marginal peaks-over-threshold model of one variable at one mouth (spec 4.4): threshold choice, cluster peaks, rate per water
    year, GPD fit, return levels with profile intervals, event levels, score-test check."""
    variable: str
    method: str
    r: int
    n_valid: int
    n_wy: int
    threshold: ThresholdChoice
    u: float
    p: float
    peaks: np.ndarray
    peak_days: np.ndarray
    n_clusters: int
    lam: float
    theta: float
    fit: GPDFit
    return_levels: dict
    profile: dict
    event: dict
    score_test: dict
    floor_final_ok: bool
    seconds: float

    @property
    def sigma(self):
        return self.fit.sigma

    @property
    def xi(self):
        return self.fit.xi

    def cdf(self, x):
        """GPD distribution function of a cluster peak above u (0 below u)."""
        return gpd_cdf(x, self.u, self.sigma, self.xi)

    def survival(self, x):
        """P(peak > x | peak > u): 1 below u, the GPD survival above (the marginal return period is 1 / (lam survival))."""
        return gpd_survival(x, self.u, self.sigma, self.xi)

    def quantile(self, p):
        return gpd_quantile(p, self.u, self.sigma, self.xi)

    def return_level(self, T):
        return gpd_return_level(self.u, self.sigma, self.xi, self.lam, T)

    def return_period(self, x):
        """T_X(x) = 1 / [lam (1 - F_X(x))] in years (spec 4.6)."""
        with np.errstate(divide="ignore"):
            return 1.0 / (self.lam * self.survival(x))


def _n_wy_of(cal):
    if cal is None:
        raise ValueError("cal (Calendar with attribute ny) or the number of water years is required")
    if isinstance(cal, (int, np.integer)):
        return int(cal)
    return int(getattr(cal, "ny"))


def marginal_model(x, cal, method, probs=CV_PROBS, nsim=CV_DRAWS, rng=None, variable="", r=R_H, T_levels=T_LEVELS,
                   level=PROFILE_LEVEL, profile=True, score_test=True, min_exc=PWM_MIN_EXC, verbose=False):
    """The marginal model of spec 4.4 for one series x (days, NaN = missing) of a window with the water years of cal (Calendar with
    attribute ny, or an integer): candidate thresholds = quantiles of the valid days at probs (design 2.4), declustering above the lowest
    candidate (method "runs" with run length r for H, "intervals" for Q), CV threshold selection with the floor of one cluster per water
    year (select_threshold, draws from rng), declustering again at the chosen threshold, GPD fit (MLE with the PWM fallback), rate
    lam = clusters / water years, return levels at T_levels with profile-likelihood intervals (profile=True; the replicates skip them),
    the 1-year and 2-year event levels, and the score-test check (score_test=True; observed fit only). Returns MarginalModel."""
    t0 = time.time()
    x = np.asarray(x, np.float64)
    probs = np.asarray(probs, np.float64)
    n_wy = _n_wy_of(cal)
    valid = np.isfinite(x)
    xv = x[valid]
    if xv.size < 2 * n_wy:
        raise ValueError("too few valid days (%d) for %d water years" % (xv.size, n_wy))
    us = np.quantile(xv, probs)
    pk0 = decluster_for_marginals(x, us[0], method, r)
    if rng is None:
        raise ValueError("marginal_model needs a Generator: every draw must come from the recorded seed path "
                         "rng_for(MASTER_SEED, phase, config_int, kind, b, sub) (audit fix, 12 September 2026; the earlier "
                         "fallback default_rng(0) would have seeded every replicate identically without raising)")
    choice = select_threshold(pk0.values, probs, n_wy, nsim, rng, thresholds=us, min_exc=min_exc)
    pk = decluster_for_marginals(x, choice.u, method, r)
    lam = pk.n / n_wy
    fit = gpd_fit(pk.values - choice.u, choice.u, min_exc=min_exc)
    rl, prof = {}, {}
    for T in T_levels:
        rl[T] = float(gpd_return_level(choice.u, fit.sigma, fit.xi, lam, T)) if fit.ok else np.nan
        prof[T] = profile_interval_return_level(pk.values - choice.u, choice.u, lam, T, level, fit=fit) if (profile and fit.ok) \
            else (np.nan, np.nan)
    ev = event_levels(fit, lam)
    st = {"p_values": None, "lowest_not_rejected_p": np.nan, "lowest_not_rejected_index": -1, "alpha": 0.05, "agrees_cv": None}
    if score_test:
        pv = score_test_threshold(pk0.values, probs, thresholds=us, min_exc=min_exc)
        ok = np.flatnonzero(np.isfinite(pv) & (pv > 0.05))
        st["p_values"] = pv
        if ok.size:
            st["lowest_not_rejected_index"] = int(ok[0])
            st["lowest_not_rejected_p"] = float(probs[ok[0]])
            st["agrees_cv"] = bool(ok[0] <= choice.index)
    mm = MarginalModel(variable, method, int(r), int(xv.size), n_wy, choice, choice.u, choice.p, pk.values, pk.days, pk.n, float(lam),
                       pk.theta, fit, rl, prof, ev, st, bool(pk.n >= n_wy), time.time() - t0)
    if verbose:
        _log("marginal_model %s: %s declustering, %d valid days, %d water years, %d validation peaks, candidate index %d, %d clusters, "
             "fit %s%s, floor %s, %.2f s" % (variable or "?", method, xv.size, n_wy, pk0.n, choice.index, pk.n, fit.method,
                                            (" (" + fit.fallback_reason + ")") if fit.fallback_reason else "",
                                            "ok" if mm.floor_final_ok else "VIOLATED", mm.seconds))
    return mm


def marginal_model_at(x, cal, method, u, variable="", r=R_H, T_levels=T_LEVELS, level=PROFILE_LEVEL, profile=True,
                      min_exc=PWM_MIN_EXC):
    """The marginal model of spec 4.4 at a FIXED threshold u (no CV selection): declustering at u, GPD fit with the PWM fallback,
    rate per water year, return levels, profile intervals and event levels. For the synthetic checks with a known tail start, the
    nonstationary comparison and the bench; the observed fit and every replicate use marginal_model (CV selection)."""
    t0 = time.time()
    x = np.asarray(x, np.float64)
    n_wy = _n_wy_of(cal)
    xv = x[np.isfinite(x)]
    pk = decluster_for_marginals(x, u, method, r)
    lam = pk.n / n_wy
    fit = gpd_fit(pk.values - u, u, min_exc=min_exc)
    rl, prof = {}, {}
    for T in T_levels:
        rl[T] = float(gpd_return_level(u, fit.sigma, fit.xi, lam, T)) if fit.ok else np.nan
        prof[T] = profile_interval_return_level(pk.values - u, u, lam, T, level, fit=fit) if (profile and fit.ok) else (np.nan, np.nan)
    p_emp = float(np.mean(xv <= u)) if xv.size else np.nan
    choice = ThresholdChoice(p_emp, float(u), -1, np.array([p_emp]), np.array([float(u)]), np.array([np.nan]), np.array([pk.n]),
                             np.array([pk.n >= n_wy]), n_wy, bool(pk.n >= n_wy), 0, int(pk.n))
    st = {"p_values": None, "lowest_not_rejected_p": np.nan, "lowest_not_rejected_index": -1, "alpha": 0.05, "agrees_cv": None}
    return MarginalModel(variable, method, int(r), int(xv.size), n_wy, choice, float(u), p_emp, pk.values, pk.days, pk.n, float(lam),
                         pk.theta, fit, rl, prof, event_levels(fit, lam), st, bool(pk.n >= n_wy), time.time() - t0)


# ================================================================================================ GEV check (4.4; companion reconstruction script 30)
LN2, LN3, EUL = math.log(2.0), math.log(3.0), 0.5772156649015329


def pwm_lmoments(x):
    """L-moments L1, L2, L3, L4 from probability-weighted moments (unbiased PWM estimators), along the last axis.
    Copied from <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction)."""
    xs = np.sort(x, axis=-1); n = xs.shape[-1]; j = np.arange(n, dtype=np.float64)
    w1 = j / (n - 1); w2 = j * (j - 1) / ((n - 1) * (n - 2)); w3 = j * (j - 1) * (j - 2) / ((n - 1) * (n - 2) * (n - 3))
    b0 = xs.mean(-1); b1 = (xs * w1).sum(-1) / n; b2 = (xs * w2).sum(-1) / n; b3 = (xs * w3).sum(-1) / n
    L1 = b0; L2 = 2 * b1 - b0; L3 = 6 * b2 - 6 * b1 + b0; L4 = 20 * b3 - 30 * b2 + 12 * b1 - b0
    return L1, L2, L3, L4


def gev_from_lmom(L1, L2, L3):
    """GEV (Hosking 1990 approximation): returns kappa, alpha, xi, tau3; nan where L2 <= 0.
    Copied from <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction)."""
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
    """x(F) of the GEV in the Hosking parametrisation (kappa, alpha, xi); arrays broadcast against F.
    Copied from <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        y = -np.log(F)
        small = np.abs(k) < 1e-7
        kk = np.where(small, 1e-7, k)
        return np.where(small, xi - alpha * np.log(y), xi + alpha * (1.0 - y ** kk) / kk)


def gev_cdf(k, alpha, xi, x):
    """GEV distribution function (Hosking parametrisation). Copied from companion reconstruction script 30."""
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        z = (x - xi) / alpha
        small = np.abs(k) < 1e-7
        kk = np.where(small, 1e-7, k)
        t = 1.0 - kk * z
        yy = np.where(small, np.exp(-z), np.where(t > 0, t ** (1.0 / kk), np.where(kk > 0, 0.0, np.inf)))
        return np.exp(-yy)


def gev_draw(k, alpha, xi, U):
    """GEV draws by inversion of uniforms U. Copied from companion reconstruction script 30."""
    return gev_quantile(k, alpha, xi, U)


def gev_lmoments(amax):
    """GEV by L-moments (Hosking 1990) on water-year maxima: (kappa, alpha, xi) in the Hosking parametrisation (spec 4.4), through
    pwm_lmoments and gev_from_lmom of companion reconstruction script 30."""
    amax = np.asarray(amax, np.float64)
    amax = amax[np.isfinite(amax)]
    if amax.size < 4:
        return np.nan, np.nan, np.nan
    L1, L2, L3, _ = pwm_lmoments(amax)
    k, a, x, _ = gev_from_lmom(L1, L2, L3)
    return float(k), float(a), float(x)


def gev_band(k, alpha, xi, n, F, rng, nboot=GEV_BOOT, levels=(5, 95)):
    """Parametric bootstrap band of the GEV quantiles at F (companion reconstruction script 30, section 5): nboot samples of size n drawn from the
    fitted GEV, refitted by L-moments, percentile band of the quantiles. Returns (lo, hi) arrays over F."""
    F = np.atleast_1d(np.asarray(F, np.float64))
    U = rng.random((nboot, n))
    Xb = gev_draw(k, alpha, xi, U)
    l1, l2, l3, _ = pwm_lmoments(Xb)
    kb, ab, xb, _ = gev_from_lmom(l1, l2, l3)
    Qb = gev_quantile(kb[:, None], ab[:, None], xb[:, None], F[None, :])
    with np.errstate(invalid="ignore"):
        pc = np.nanpercentile(Qb, levels, axis=0)
    return pc[0], pc[1]


def langbein(T_pot):
    """Langbein (1949) conversion of a peaks-over-threshold return period to the annual-maximum one: T_AM = 1 / [1 - exp(-1/T_POT)]
    (spec 4.4)."""
    T_pot = np.asarray(T_pot, np.float64)
    return 1.0 / (-np.expm1(-1.0 / T_pot))


def gev_check(amax, marginal, T=(10.0, 50.0), rng=None, nboot=GEV_BOOT):
    """GEV check of spec 4.4: GEV by L-moments on the water-year maxima; the level at the converted return period (Langbein:
    T_AM = langbein(T), F = 1 - 1/T_AM = exp(-1/T)) compared with the GPD profile-likelihood interval of the marginal at the same T;
    flagged when a converted level leaves the interval. The flag rate is reported by the caller and unflagged mouths are not called
    confirmed. With rng the parametric bootstrap band of the GEV levels is added. Returns a dict."""
    k, a, x = gev_lmoments(amax)
    n = int(np.sum(np.isfinite(np.asarray(amax, np.float64))))
    out = {"kappa": k, "alpha": a, "xi_gev": x, "n_amax": n, "levels": {}, "T_AM": {}, "gpd_interval": {}, "gpd_level": {},
           "flag": {}, "band": {}, "valid": bool(np.isfinite(k))}
    for t in T:
        t = float(t)
        F = math.exp(-1.0 / t)
        lev = float(gev_quantile(k, a, x, F)) if np.isfinite(k) else np.nan
        lo, hi = marginal.profile.get(t, (np.nan, np.nan))
        out["levels"][t] = lev
        out["T_AM"][t] = float(langbein(t))
        out["gpd_interval"][t] = (lo, hi)
        out["gpd_level"][t] = marginal.return_levels.get(t, np.nan)
        out["flag"][t] = bool(np.isfinite(lev) and np.isfinite(lo) and (lev < lo or lev > hi))
        if rng is not None and np.isfinite(k):
            blo, bhi = gev_band(k, a, x, n, F, rng, nboot)
            out["band"][t] = (float(blo[0]), float(bhi[0]))
    out["flagged"] = bool(any(out["flag"].values()))
    out["comparable"] = bool(all(np.isfinite(out["gpd_interval"][float(t)][0]) for t in T))
    return out


# ================================================================================================ semi-parametric marginals (4.4)
class SemiParametricCDF:
    """Semi-parametric distribution of a conditional-sample variable (spec 4.4, design open definition): F(x) = F_emp(x) for
    x <= u_m; 1 - zeta (1 + xi (x - u_m)/sigma)^(-1/xi) above, zeta the share of the sample above u_m (mode "mixed"); or the GPD
    truncated at t >= u_m, F(x) = 1 - [(1 + xi (x - u_m)/sigma)/(1 + xi (t - u_m)/sigma)]^(-1/xi), itself a GPD from t with scale
    sigma + xi (t - u_m) (mode "truncated", the conditioning variable). Callable on arrays; quantile inverts it."""

    def __init__(self, values, u_m, sigma, xi, truncate_below=None):
        v = np.sort(np.asarray(values, np.float64))
        v = v[np.isfinite(v)]
        self.values = v
        self.n = v.size
        self.u_m = float(u_m)
        self.sigma = float(sigma)
        self.xi = float(xi)
        if truncate_below is None and self.n and v[0] > self.u_m:
            truncate_below = float(v[0])
        if truncate_below is not None and truncate_below >= self.u_m:
            self.mode = "truncated"
            self.t = float(truncate_below)
            self.sigma_t = self.sigma + self.xi * (self.t - self.u_m)
            self.zeta = 1.0
        else:
            self.mode = "mixed"
            self.t = self.u_m
            self.sigma_t = self.sigma
            self.zeta = float(np.mean(v > self.u_m)) if self.n else np.nan
        self.body = v[v <= self.u_m]

    def __call__(self, x):
        x = np.asarray(x, np.float64)
        if self.mode == "truncated":
            return gpd_cdf(x, self.t, self.sigma_t, self.xi)
        F_emp = np.searchsorted(self.values, x, side="right") / max(self.n, 1)
        tail = 1.0 - self.zeta * gpd_survival(x, self.u_m, self.sigma, self.xi)
        return np.where(x <= self.u_m, F_emp, tail)

    def survival(self, x):
        return 1.0 - self(x)

    def quantile(self, p):
        p = np.asarray(p, np.float64)
        if self.mode == "truncated":
            return gpd_quantile(p, self.t, self.sigma_t, self.xi)
        pb = 1.0 - self.zeta
        with np.errstate(divide="ignore", invalid="ignore"):
            tail = gpd_quantile(np.clip(1.0 - (1.0 - p) / max(self.zeta, 1e-300), 0.0, 1.0), self.u_m, self.sigma, self.xi)
        if self.body.size:
            k = np.clip(np.ceil(p * self.n).astype(np.int64) - 1, 0, self.body.size - 1)
            body = self.values[k]
        else:
            body = np.full(p.shape, self.u_m)
        return np.where(p <= pb, body, tail)


def semi_parametric_cdf(sample_values, marginal, truncate_below=None):
    """The semi-parametric marginal of a conditional sample (spec 4.4): empirical values below the marginal threshold of the
    MarginalModel and its GPD above, with the sample's exceedance share; truncated GPD from truncate_below (the dependence threshold)
    for the conditioning variable, or from the sample minimum when it lies above u_m and no truncation point is given. Returns a
    callable SemiParametricCDF."""
    return SemiParametricCDF(sample_values, marginal.u, marginal.sigma, marginal.xi, truncate_below)


# ================================================================================================ pseudo-observations (4.5)
def pseudo_observations(X, rng):
    """Mid-ranks with random tie-breaking, divided by n + 1 (spec 4.5). Copied from code/75_p2_compute_trial.py v2 (pseudo_obs)."""
    X = np.asarray(X, np.float64)
    n = X.shape[0]
    out = np.empty(X.shape, float)
    for j in range(X.shape[1]):
        o = np.lexsort((rng.random(n), X[:, j]))
        r = np.empty(n)
        r[o] = np.arange(1, n + 1)
        out[:, j] = r / (n + 1)
    return out


def kendall_tau(U):
    """Kendall tau-b of the two columns (scipy.stats.kendalltau)."""
    return float(stats.kendalltau(U[:, 0], U[:, 1]).statistic)


# ================================================================================================ copula families (4.5)
def _t_joint_survival_gl(u, v, r, nu):
    """P(U > u, V > v) under the t copula by deterministic Gauss-Legendre quadrature (96 nodes) of the conditional t.
    Copied from code/75_p2_compute_trial.py v2 (t_joint_survival); kept as the reference of the design text. Not used by the
    families: its error (about 1e-6 in the CDF) shows as a 2e-5 to 7e-5 relative error in the mixed derivative, above the 1e-5 of
    the spec 4.5 unit test, because the quantile function is singular at the upper endpoint."""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    w = u[:, None] + (1 - u[:, None]) * (GL_X[None, :] + 1) / 2
    s = special.stdtrit(nu, w)
    y = special.stdtrit(nu, v)[:, None]
    z = (y - r * s) / np.sqrt((1 - r * r) * (nu + s * s) / (nu + 1))
    return (1 - u) / 2 * (special.stdtr(nu + 1, -z) * GL_W[None, :]).sum(axis=1)


def _t_joint_survival(u, v, r, nu):
    """P(U > u, V > v) under the t copula = integral over w in (u, 1) of P(V > v | U = w) dw, by the deterministic tanh-sinh rule
    (97 nodes; spec 4.5 asks for deterministic numerical integration). The node's distance to 1, q = 1 - w, is formed without
    cancellation and the t quantile of w is -stdtrit(nu, q). Deviation from the design's 96-node Gauss-Legendre rule, recorded in
    OPEN_DEFAULTS["elliptical_cdf"]."""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    q = (1 - u)[:, None] * DE_1MX[None, :] / 2
    s = -special.stdtrit(nu, q)
    y = special.stdtrit(nu, v)[:, None]
    z = (y - r * s) / np.sqrt((1 - r * r) * (nu + s * s) / (nu + 1))
    return (1 - u) / 2 * (special.stdtr(nu + 1, -z) * DE_W[None, :]).sum(axis=1)


def _gauss_joint_survival(u, v, r):
    """P(U > u, V > v) under the Gaussian copula by the same tanh-sinh rule on the conditional normal (spec 4.5)."""
    u = np.atleast_1d(np.asarray(u, float))
    v = np.atleast_1d(np.asarray(v, float))
    q = (1 - u)[:, None] * DE_1MX[None, :] / 2
    zw = -special.ndtri(q)
    zv = special.ndtri(v)[:, None]
    cond = special.ndtr(-(zv - r * zw) / math.sqrt(1 - r * r))
    return (1 - u) / 2 * (cond * DE_W[None, :]).sum(axis=1)


def _debye1(x):
    """Debye function D1(x) = (1/x) integral_0^x t/(e^t - 1) dt, x > 0."""
    if x == 0:
        return 1.0
    val, _ = integrate.quad(lambda t: t / math.expm1(t) if t > 1e-12 else 1.0, 0.0, x, limit=200)
    return val / x


class CopulaFamily:
    """Base of the six families of spec 4.5. theta is a 1-D array of the parameters. Methods: logpdf, cdf, survival (by
    1 - u - v + C), h (partial derivative dC/du, the conditional distribution of V given U = u), fit (maximum pseudo-likelihood,
    returns (theta, loglik, aic)), sample, tau, kendall_K (K_C(t) = P(C(U, V) <= t)), dC_dtheta and score (central differences)."""
    name = "base"
    n_params = 0
    tail_dependent = False
    bounds = ()

    def logpdf(self, theta, u, v):
        raise NotImplementedError

    def cdf(self, theta, u, v):
        raise NotImplementedError

    def survival(self, theta, u, v):
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        return 1.0 - u - v + self.cdf(theta, u, v)

    def h(self, theta, u, v, step=1e-6):
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        up = np.minimum(u + step, 1.0 - 1e-12); um = np.maximum(u - step, 1e-12)
        return (self.cdf(theta, up, v) - self.cdf(theta, um, v)) / (up - um)

    def fit(self, U):
        raise NotImplementedError

    def sample(self, theta, n, rng):
        raise NotImplementedError

    def tau(self, theta):
        raise NotImplementedError

    def kendall_K(self, theta, t):
        return kendall_K_numeric(self, theta, t)

    def _steps(self, theta):
        th = _theta(theta)
        return 1e-5 * np.maximum(1.0, np.abs(th))

    def dC_dtheta(self, theta, u, v):
        """Partial derivatives of C(u, v) with respect to each parameter by central differences: array (n, n_params)."""
        th = _theta(theta)
        u = np.atleast_1d(np.asarray(u, np.float64)); v = np.atleast_1d(np.asarray(v, np.float64))
        out = np.empty((u.size, th.size))
        hs = self._steps(th)
        for k in range(th.size):
            e = np.zeros(th.size); e[k] = hs[k]
            out[:, k] = (self.cdf(th + e, u, v) - self.cdf(th - e, u, v)) / (2 * hs[k])
        return out

    def score(self, theta, u, v):
        """Pointwise score of the log density with respect to each parameter by central differences: array (n, n_params)."""
        th = _theta(theta)
        u = np.atleast_1d(np.asarray(u, np.float64)); v = np.atleast_1d(np.asarray(v, np.float64))
        out = np.empty((u.size, th.size))
        hs = self._steps(th)
        for k in range(th.size):
            e = np.zeros(th.size); e[k] = hs[k]
            out[:, k] = (self.logpdf(th + e, u, v) - self.logpdf(th - e, u, v)) / (2 * hs[k])
        return out

    def loglik(self, theta, U):
        return float(np.sum(self.logpdf(theta, U[:, 0], U[:, 1])))

    def aic(self, theta, U):
        return 2.0 * self.n_params - 2.0 * self.loglik(theta, U)


def kendall_K_numeric(fam, theta, t0, iters=40):
    """Kendall distribution function K_C(t0) = P(C(U, V) <= t0) = t0 + integral over (t0, 1) of dC/du(u, v_t0(u)) du, v_t0(u) the
    solution of C(u, v) = t0 by bisection (64 Gauss-Legendre nodes, 40 steps); the algorithm of kendall_KC_t_v2 of
    code/75_p2_compute_trial.py v2 applied to any family through its cdf and h (spec 4.5, 4.6)."""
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
        big = fam.cdf(theta, uu, mid) > t0
        hi = np.where(big, mid, hi)
        lo = np.where(big, lo, mid)
    vt = (lo + hi) / 2
    return float(t0 + (1 - t0) / 2 * np.sum(KC_W * fam.h(theta, uu, vt)))


class Independence(CopulaFamily):
    """Independence copula C(u, v) = u v (spec 4.5): no parameter, AIC 0, K_C(t) = t - t log t."""
    name = "independence"
    n_params = 0
    tail_dependent = False

    def logpdf(self, theta, u, v):
        return np.zeros(np.broadcast(np.asarray(u), np.asarray(v)).shape)

    def cdf(self, theta, u, v):
        return np.asarray(u, np.float64) * np.asarray(v, np.float64)

    def h(self, theta, u, v, step=None):
        return np.broadcast_to(np.asarray(v, np.float64), np.broadcast(np.asarray(u), np.asarray(v)).shape).copy()

    def fit(self, U):
        return np.zeros(0), 0.0, 0.0

    def sample(self, theta, n, rng):
        return rng.random((n, 2))

    def tau(self, theta):
        return 0.0

    def kendall_K(self, theta, t):
        t = float(t)
        return 0.0 if t <= 0 else (1.0 if t >= 1 else t - t * math.log(t))


class Gumbel(CopulaFamily):
    """Gumbel with the corrected likelihood: c = C (uv)^-1 (lu lv)^(theta-1) S^(1/theta - 2) (S^(1/theta) + theta - 1),
    S = lu^theta + lv^theta (gumbel_ll of the DAO module analysis_dependence_v2.py; the pointwise ll_gumbel_point of script 75 is the
    same expression). gumbel_ll_buggy is never used."""
    name = "gumbel"
    n_params = 1
    tail_dependent = True
    bounds = ((1.0 + 1e-4, 20.0),)

    def logpdf(self, theta, u, v):
        th = float(_theta(theta)[0])
        x, y = -np.log(u), -np.log(v)
        S = x ** th + y ** th
        A = S ** (1 / th)
        return -A + (th - 1) * (np.log(x) + np.log(y)) + np.log(A + th - 1) - (2 - 1 / th) * np.log(S) + x + y

    def cdf(self, theta, u, v):
        th = float(_theta(theta)[0])
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        return np.exp(-((-np.log(u)) ** th + (-np.log(v)) ** th) ** (1 / th))

    def h(self, theta, u, v, step=None):
        th = float(_theta(theta)[0])
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        x, y = -np.log(u), -np.log(v)
        S = x ** th + y ** th
        return np.exp(-S ** (1 / th)) * S ** (1 / th - 1) * x ** (th - 1) / u

    def fit(self, U):
        u, v = U[:, 0], U[:, 1]
        r = optimize.minimize_scalar(lambda t: -np.sum(self.logpdf([t], u, v)), bounds=self.bounds[0], method="bounded",
                                     options=dict(xatol=1e-6))
        th = np.array([float(r.x)])
        ll = -float(r.fun)
        return th, ll, 2.0 - 2.0 * ll

    def sample(self, theta, n, rng):
        """Marshall-Olkin sample (positive stable frailty). Copied from script 75 (synth_gumbel_copula)."""
        th = float(_theta(theta)[0])
        a = 1.0 / th
        Uu = rng.uniform(0, np.pi, n)
        W = rng.exponential(1.0, n)
        S = (np.sin(a * Uu) / np.sin(Uu) ** (1 / a)) * (np.sin((1 - a) * Uu) / W) ** ((1 - a) / a)
        E = rng.exponential(1.0, (n, 2))
        return np.exp(-(E / S[:, None]) ** a)

    def tau(self, theta):
        return 1.0 - 1.0 / float(_theta(theta)[0])

    def kendall_K(self, theta, t):
        """Closed form t - phi(t)/phi'(t) = t - t log t / theta (Archimedean)."""
        th = float(_theta(theta)[0]); t = float(t)
        return 0.0 if t <= 0 else (1.0 if t >= 1 else t - t * math.log(t) / th)


class SurvivalClayton(CopulaFamily):
    """Survival Clayton by rotation (spec 4.5): C_s(u, v) = u + v - 1 + C(1 - u, 1 - v), c_s(u, v) = c(1 - u, 1 - v), with the Clayton
    density and CDF of the DAO module (clayton_ll, clayton_cdf; script 75 ll_clayton). Upper tail dependent. K_C numerical (the
    rotated copula is not Archimedean)."""
    name = "survival_clayton"
    n_params = 1
    tail_dependent = True
    bounds = ((1e-4, 30.0),)

    def logpdf(self, theta, u, v):
        th = float(_theta(theta)[0])
        a, b = 1.0 - np.asarray(u, np.float64), 1.0 - np.asarray(v, np.float64)
        return np.log1p(th) - (1 + th) * (np.log(a) + np.log(b)) - (2 + 1 / th) * np.log(a ** -th + b ** -th - 1)

    def cdf(self, theta, u, v):
        th = float(_theta(theta)[0])
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        a, b = 1.0 - u, 1.0 - v
        return u + v - 1.0 + np.maximum(a ** -th + b ** -th - 1, 1e-300) ** (-1.0 / th)

    def h(self, theta, u, v, step=None):
        th = float(_theta(theta)[0])
        a, b = 1.0 - np.asarray(u, np.float64), 1.0 - np.asarray(v, np.float64)
        return 1.0 - a ** (-th - 1) * np.maximum(a ** -th + b ** -th - 1, 1e-300) ** (-1.0 / th - 1)

    def fit(self, U):
        u, v = U[:, 0], U[:, 1]
        r = optimize.minimize_scalar(lambda t: -np.sum(self.logpdf([t], u, v)), bounds=self.bounds[0], method="bounded",
                                     options=dict(xatol=1e-6))
        th = np.array([float(r.x)])
        ll = -float(r.fun)
        return th, ll, 2.0 - 2.0 * ll

    def sample(self, theta, n, rng):
        """Gamma frailty: W = (1 + E/V)^(-1/theta), V ~ Gamma(1/theta), E ~ Exp(1); rotated U = 1 - W."""
        th = float(_theta(theta)[0])
        V = rng.gamma(1.0 / th, 1.0, n)
        E = rng.exponential(1.0, (n, 2))
        W = (1.0 + E / V[:, None]) ** (-1.0 / th)
        return 1.0 - W

    def tau(self, theta):
        th = float(_theta(theta)[0])
        return th / (th + 2.0)


class Frank(CopulaFamily):
    """Frank (frank_ll, frank_cdf of the DAO module; script 75 ll_frank), theta in (-40, 40), |theta| < 1e-6 read as independence."""
    name = "frank"
    n_params = 1
    tail_dependent = False
    bounds = ((-40.0, 40.0),)

    def logpdf(self, theta, u, v):
        th = float(_theta(theta)[0])
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        if abs(th) < 1e-6:
            return np.zeros(np.broadcast(u, v).shape)
        e = math.expm1(-th)
        return np.log(np.abs(-th * e * np.exp(-th * (u + v)))) - 2 * np.log(np.abs(e + np.expm1(-th * u) * np.expm1(-th * v)))

    def cdf(self, theta, u, v):
        th = float(_theta(theta)[0])
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        if abs(th) < 1e-6:
            return u * v
        return -1.0 / th * np.log1p(np.expm1(-th * u) * np.expm1(-th * v) / math.expm1(-th))

    def h(self, theta, u, v, step=None):
        th = float(_theta(theta)[0])
        u = np.asarray(u, np.float64); v = np.asarray(v, np.float64)
        if abs(th) < 1e-6:
            return np.broadcast_to(v, np.broadcast(u, v).shape).copy()
        return np.exp(-th * u) * np.expm1(-th * v) / (math.expm1(-th) + np.expm1(-th * u) * np.expm1(-th * v))

    def fit(self, U):
        u, v = U[:, 0], U[:, 1]
        best = None
        for bnd in ((-40.0, -1e-3), (1e-3, 40.0)):
            r = optimize.minimize_scalar(lambda t: -np.sum(self.logpdf([t], u, v)), bounds=bnd, method="bounded",
                                         options=dict(xatol=1e-6))
            if best is None or r.fun < best.fun:
                best = r
        th, ll = float(best.x), -float(best.fun)
        if ll < 0.0:
            th, ll = 0.0, 0.0
        return np.array([th]), ll, 2.0 - 2.0 * ll

    def sample(self, theta, n, rng):
        """Conditional inversion: v = -(1/theta) log[1 + w (e^-theta - 1) / (e^-theta u - w (e^-theta u - 1))]."""
        th = float(_theta(theta)[0])
        u = rng.random(n)
        w = rng.random(n)
        if abs(th) < 1e-6:
            return np.column_stack([u, w])
        a = np.exp(-th * u)
        v = -np.log1p(w * math.expm1(-th) / (a - w * (a - 1.0))) / th
        return np.column_stack([u, v])

    def tau(self, theta):
        th = float(_theta(theta)[0])
        if abs(th) < 1e-6:
            return 0.0
        x = abs(th)
        t = 1.0 - 4.0 / x * (1.0 - _debye1(x))
        return t if th > 0 else -t

    def kendall_K(self, theta, t):
        """Closed form t - phi(t)/phi'(t) = t + (1 - e^(theta t))/theta log[(1 - e^(-theta t))/(1 - e^(-theta))]."""
        th = float(_theta(theta)[0]); t = float(t)
        if t <= 0:
            return 0.0
        if t >= 1:
            return 1.0
        if abs(th) < 1e-6:
            return t - t * math.log(t)
        return t + (-math.expm1(th * t)) / th * math.log(math.expm1(-th * t) / math.expm1(-th))


class Gaussian(CopulaFamily):
    """Gaussian copula (gauss_nll of the DAO module; script 75 ll_gauss); CDF by the 96-node quadrature of the conditional normal."""
    name = "gaussian"
    n_params = 1
    tail_dependent = False
    bounds = ((-0.99, 0.99),)

    def logpdf(self, theta, u, v):
        r = float(_theta(theta)[0])
        x, y = special.ndtri(np.asarray(u, np.float64)), special.ndtri(np.asarray(v, np.float64))
        return -0.5 * np.log(1 - r * r) - (r * r * (x * x + y * y) - 2 * r * x * y) / (2 * (1 - r * r))

    def cdf(self, theta, u, v):
        r = float(_theta(theta)[0])
        u = np.atleast_1d(np.asarray(u, np.float64)); v = np.atleast_1d(np.asarray(v, np.float64))
        u, v = np.broadcast_arrays(u, v)
        return u + v - 1.0 + _gauss_joint_survival(u.ravel(), v.ravel(), r).reshape(u.shape)

    def h(self, theta, u, v, step=None):
        r = float(_theta(theta)[0])
        x, y = special.ndtri(np.asarray(u, np.float64)), special.ndtri(np.asarray(v, np.float64))
        return special.ndtr((y - r * x) / math.sqrt(1 - r * r))

    def fit(self, U):
        x, y = special.ndtri(U[:, 0]), special.ndtri(U[:, 1])

        def nll(r):
            return -np.sum(-0.5 * np.log(1 - r * r) - (r * r * (x * x + y * y) - 2 * r * x * y) / (2 * (1 - r * r)))
        res = optimize.minimize_scalar(nll, bounds=self.bounds[0], method="bounded", options=dict(xatol=1e-7))
        ll = -float(res.fun)
        return np.array([float(res.x)]), ll, 2.0 - 2.0 * ll

    def sample(self, theta, n, rng):
        r = float(_theta(theta)[0])
        Z = rng.standard_normal((n, 2))
        X = np.column_stack([Z[:, 0], r * Z[:, 0] + math.sqrt(1 - r * r) * Z[:, 1]])
        return special.ndtr(X)

    def tau(self, theta):
        return 2.0 / math.pi * math.asin(float(_theta(theta)[0]))


class StudentT(CopulaFamily):
    """Student t copula, theta = (rho, nu > 2) (t_copula_nll of the DAO module; script 75 ll_t); CDF and survival by the deterministic
    96-node quadrature (script 75 t_joint_survival, t_cdf); K_C numerical (script 75 kendall_KC_t_v2 algorithm)."""
    name = "student_t"
    n_params = 2
    tail_dependent = True
    bounds = ((-0.99, 0.99), (2.01, np.inf))

    def logpdf(self, theta, u, v):
        r, nu = (float(t) for t in _theta(theta)[:2])
        x = special.stdtrit(nu, np.asarray(u, np.float64))
        y = special.stdtrit(nu, np.asarray(v, np.float64))
        q = (x * x + y * y - 2 * r * x * y) / (1 - r * r)
        lc = special.gammaln((nu + 2) / 2) + special.gammaln(nu / 2) - 2 * special.gammaln((nu + 1) / 2) - 0.5 * np.log(1 - r * r)
        return lc - (nu + 2) / 2 * np.log1p(q / nu) + (nu + 1) / 2 * (np.log1p(x * x / nu) + np.log1p(y * y / nu))

    def cdf(self, theta, u, v):
        r, nu = (float(t) for t in _theta(theta)[:2])
        u = np.atleast_1d(np.asarray(u, np.float64)); v = np.atleast_1d(np.asarray(v, np.float64))
        u, v = np.broadcast_arrays(u, v)
        return u + v - 1.0 + _t_joint_survival(u.ravel(), v.ravel(), r, nu).reshape(u.shape)

    def survival(self, theta, u, v):
        r, nu = (float(t) for t in _theta(theta)[:2])
        u = np.atleast_1d(np.asarray(u, np.float64)); v = np.atleast_1d(np.asarray(v, np.float64))
        u, v = np.broadcast_arrays(u, v)
        return _t_joint_survival(u.ravel(), v.ravel(), r, nu).reshape(u.shape)

    def h(self, theta, u, v, step=None):
        r, nu = (float(t) for t in _theta(theta)[:2])
        x = special.stdtrit(nu, np.asarray(u, np.float64))
        y = special.stdtrit(nu, np.asarray(v, np.float64))
        return special.stdtr(nu + 1, (y - r * x) / np.sqrt((1 - r * r) * (nu + x * x) / (nu + 1)))

    def fit(self, U, nu0=8.0):
        u, v = U[:, 0], U[:, 1]
        tau0 = kendall_tau(U)
        r0 = float(np.clip(math.sin(math.pi * tau0 / 2), -0.9, 0.9))

        def nll(p):
            r = math.tanh(p[0])
            nu = 2.0 + math.exp(p[1])
            if abs(r) > 0.99 or nu > 1e4:
                return 1e10
            return -np.sum(self.logpdf([r, nu], u, v))
        res = optimize.minimize(nll, [math.atanh(r0), math.log(nu0 - 2.0)], method="Nelder-Mead",
                                options=dict(xatol=1e-5, fatol=1e-7, maxiter=600))
        th = np.array([math.tanh(res.x[0]), 2.0 + math.exp(res.x[1])])
        ll = -float(res.fun)
        return th, ll, 4.0 - 2.0 * ll

    def sample(self, theta, n, rng):
        r, nu = (float(t) for t in _theta(theta)[:2])
        Z = rng.standard_normal((n, 2))
        X = np.column_stack([Z[:, 0], r * Z[:, 0] + math.sqrt(1 - r * r) * Z[:, 1]])
        g = rng.chisquare(nu, n) / nu
        return special.stdtr(nu, X / np.sqrt(g)[:, None])

    def tau(self, theta):
        return 2.0 / math.pi * math.asin(float(_theta(theta)[0]))


FAMILIES = {f.name: f for f in (Independence(), Gumbel(), SurvivalClayton(), Frank(), Gaussian(), StudentT())}


def family(name):
    """The CopulaFamily instance of a name (or the instance itself)."""
    if isinstance(name, CopulaFamily):
        return name
    return FAMILIES[name]


# ================================================================================================ tail class (4.5)
def _profile_interval_xi(y, fit, level, xi_lo=XI_FLOOR, xi_hi=5.0):
    """Profile-likelihood interval of the GPD shape (profiled over log sigma), cut at chi-square(1) at the level."""
    y = np.asarray(y, np.float64)
    ls_hat = math.log(fit.sigma)
    crit = stats.chi2.ppf(level, 1) / 2.0

    def prof(xi):
        def f(s):
            val = gpd_nll(s, xi, y)
            return val if np.isfinite(val) else BIG
        r = optimize.minimize_scalar(f, bounds=(ls_hat - 6, ls_hat + 6), method="bounded", options=dict(xatol=1e-7))
        return float(r.fun)
    nll_min = min(gpd_nll(ls_hat, fit.xi, y), prof(fit.xi))

    def D(xi):
        return prof(xi) - nll_min - crit
    lo, hi = np.nan, np.nan
    step = 0.05
    x = fit.xi - step
    while x > xi_lo:
        if D(x) > 0:
            lo = optimize.brentq(D, x, fit.xi, xtol=1e-5)
            break
        step *= 2; x = fit.xi - step
    else:
        lo = xi_lo if D(xi_lo) <= 0 else optimize.brentq(D, xi_lo, fit.xi, xtol=1e-5)
    step = 0.05
    x = fit.xi + step
    while x < xi_hi:
        if D(x) > 0:
            hi = optimize.brentq(D, fit.xi, x, xtol=1e-5)
            break
        step *= 2; x = fit.xi + step
    else:
        hi = np.inf
    return float(lo), float(hi)


def empirical_chi_chibar(U, u):
    """Sample chi(u) = 2 - log C_n(u, u)/log u and chi-bar(u) = 2 log(1 - u)/log(1 - 2u + C_n(u, u)) - 1 (Coles et al. 1999) with the
    delta-method standard errors from the binomial variance of C_n(u, u). Returns (chi, se_chi, chibar, se_chibar, C_n)."""
    n = U.shape[0]
    Cn = float(np.mean((U[:, 0] <= u) & (U[:, 1] <= u)))
    var = Cn * (1 - Cn) / n
    if Cn <= 0 or Cn >= 1:
        return np.nan, np.nan, np.nan, np.nan, Cn
    chi = 2.0 - math.log(Cn) / math.log(u)
    se_chi = math.sqrt(var) / (Cn * abs(math.log(u)))
    q = 1 - 2 * u + Cn
    if q <= 0 or q >= 1:
        return chi, se_chi, np.nan, np.nan, Cn
    chibar = 2.0 * math.log(1 - u) / math.log(q) - 1.0
    dq = -2.0 * math.log(1 - u) / (q * math.log(q) ** 2)
    return chi, se_chi, chibar, abs(dq) * math.sqrt(var), Cn


def tail_class(U, rng=None, q_T=Q_TAIL, min_exc=MIN_EXC_TAIL, level=ETA_LEVEL, us=(0.80, 0.90)):
    """Tail class of a sample (spec 4.5, design open definition): Ledford and Tawn (1996) eta = GPD shape of
    T = min(-1/log U, -1/log V) above its q_T quantile (at least min_exc exceedances, else undetermined) with the profile-likelihood
    interval at the level (90 %); sample chi(u) and chi-bar(u) at u = 0.80 and 0.90 with delta-method intervals; tail-dependent
    families admitted only when the eta interval includes 1 and the lower chi(0.90) bound is above 0 (eta undetermined: the chi bound
    alone). Extends eta_ledford_tawn of script 75. rng is unused (kept for the design signature; the interval is profile likelihood)."""
    U = np.asarray(U, np.float64)
    T = (-1.0 / np.log(U)).min(axis=1)
    uT = float(np.quantile(T, q_T))
    y = T[T > uT] - uT
    out = {"q_T": q_T, "level": level, "n": int(U.shape[0]), "n_exc": int(y.size), "eta_determined": bool(y.size >= min_exc),
           "eta": np.nan, "eta_lo": np.nan, "eta_hi": np.nan, "eta_method": ""}
    if y.size >= min_exc:
        fit = gpd_fit(y)
        if fit.ok:
            out["eta"] = fit.xi
            out["eta_method"] = fit.method
            try:
                out["eta_lo"], out["eta_hi"] = _profile_interval_xi(y, fit, level)
            except Exception:
                out["eta_lo"], out["eta_hi"] = np.nan, np.nan
        else:
            out["eta_determined"] = False
    zq = stats.norm.ppf(0.5 + level / 2)
    for u in us:
        chi, se, cb, se_cb, Cn = empirical_chi_chibar(U, u)
        k = "%03d" % int(round(u * 100))
        out["chi_" + k] = chi
        out["chi_%s_lo" % k] = chi - zq * se if np.isfinite(se) else np.nan
        out["chi_%s_hi" % k] = chi + zq * se if np.isfinite(se) else np.nan
        out["chibar_" + k] = cb
        out["chibar_%s_lo" % k] = cb - zq * se_cb if np.isfinite(se_cb) else np.nan
        out["chibar_%s_hi" % k] = cb + zq * se_cb if np.isfinite(se_cb) else np.nan
    chi_lo = out.get("chi_090_lo", np.nan)
    chi_ok = bool(np.isfinite(chi_lo) and chi_lo > 0)
    if out["eta_determined"] and np.isfinite(out["eta_lo"]):
        eta_ok = bool(out["eta_lo"] <= 1.0 <= out["eta_hi"])
        out["admit_tail_dependent"] = bool(eta_ok and chi_ok)
        out["admission_rule"] = "eta interval includes 1 and chi(0.90) lower bound above 0"
    else:
        out["admit_tail_dependent"] = chi_ok
        out["admission_rule"] = "eta undetermined: chi(0.90) lower bound above 0"
    return out


# ================================================================================================ admissibility and selection (4.5)
def tau_null_p(tau_obs, tau_null):
    """Mid-p of the sample tau against its N1 null replicates, one-sided for positive dependence (spec 4.5):
    p = [1 + #{b: tau_b > tau_obs} + 0.5 #{b: tau_b = tau_obs}] / (B + 1)."""
    tn = np.asarray(tau_null, np.float64)
    tn = tn[np.isfinite(tn)]
    if tn.size == 0 or not np.isfinite(tau_obs):
        return np.nan
    return float((1 + np.sum(tn > tau_obs) + 0.5 * np.sum(tn == tau_obs)) / (tn.size + 1))


def _tau_significance(tau_obs, tau_null, alpha=0.05):
    """(p, significant) of the admissibility test of spec 4.5: p = tau_null_p(tau_obs, tau_null), significant when p <= alpha; with
    tau_null None the test is not run and (NaN, True) is returned, so that the full candidate set applies subject to the tail class."""
    if tau_null is None:
        return np.nan, True
    p = tau_null_p(tau_obs, tau_null)
    return p, bool(np.isfinite(p) and p <= alpha)


def admissibility(U, tau_null_N1, alpha=0.05, tail=None, tau_obs=None):
    """Candidate families of a sample (spec 4.5): the sample tau tested against its N1 null (mid-p of tau_SH or tau_SQ against the N1
    replicates of the same sample, not the iid Kendall test). tau_obs is the tested statistic: fit_pair passes Kendall tau-b of the raw
    (Q, H) sample, the statistic of the N1 replicates (OPEN_DEFAULTS["admissibility_tau"]); with tau_obs None the tau of U is used.
    Not significant at alpha: independence, Frank, Gaussian (select_family then applies the independence rule). Significant:
    independence, Gumbel, survival Clayton, Frank, Gaussian, Student t, the tail-dependent ones only when tail["admit_tail_dependent"]
    (tail_class). tau_null_N1 None: no test (recorded by the caller as untested), the full set subject to the tail class."""
    tau = kendall_tau(np.asarray(U, np.float64)) if tau_obs is None else float(tau_obs)
    _p, significant = _tau_significance(tau, tau_null_N1, alpha)
    if not significant:
        return list(RESTRICTED_CANDIDATES)
    cands = list(FAMILY_NAMES)
    if tail is not None and not tail.get("admit_tail_dependent", True):
        cands = [c for c in cands if c not in TAIL_DEPENDENT]
    return cands


@dataclass
class Selection:
    """Family selection: the selected family and its parameters, AIC and log-likelihood per candidate, the structural alternative
    (best family of the other tail class when within 2 AIC units), the AIC difference, flags (independence_kept; independence_rule:
    whether the independence rule of the not-significant case of spec 4.5 was in force)."""
    family: str
    theta: np.ndarray
    aic: dict
    loglik: dict
    params: dict
    alternative: object
    delta_aic: float
    structural_range: bool
    candidates: list
    independence_kept: bool
    best_tail_dependent: object
    best_tail_independent: object
    independence_rule: bool = True

    @property
    def theta_alt(self):
        return None if self.alternative is None else self.params[self.alternative]


def select_family(U, candidates, margin=AIC_MARGIN, independence_rule=True):
    """Maximum pseudo-likelihood per candidate family and the lowest AIC (spec 4.5). independence_rule True (the not-significant case
    of spec 4.5): independence stays unless another family lowers AIC by more than margin (2), i.e. its AIC lies below -2; fit_pair
    passes independence_rule = not significant, so with a significant N1 tau test the selection is the lowest AIC among the candidates
    (OPEN_DEFAULTS["aic_rules"]). Structural range: when the best tail-dependent and the best tail-independent candidates lie within
    margin AIC units both enter (family and alternative, the alternative being the best family of the other tail class). Reselected in
    every bootstrap replicate. Returns Selection."""
    U = np.asarray(U, np.float64)
    aic, ll, params = {}, {}, {}
    for name in candidates:
        fam = family(name)
        try:
            th, l, a = fam.fit(U)
        except Exception:
            th, l, a = np.full(fam.n_params, np.nan), np.nan, np.nan
        aic[name], ll[name], params[name] = float(a), float(l), np.asarray(th, np.float64)
    finite = {k: v for k, v in aic.items() if np.isfinite(v)}
    if not finite:
        return Selection("independence", np.zeros(0), aic, ll, params, None, np.nan, False, list(candidates), True, None, None,
                         bool(independence_rule))
    best = min(finite, key=finite.get)
    dep = {k: v for k, v in finite.items() if k in TAIL_DEPENDENT}
    ind = {k: v for k, v in finite.items() if k in TAIL_INDEPENDENT}
    best_dep = min(dep, key=dep.get) if dep else None
    best_ind = min(ind, key=ind.get) if ind else None
    kept = False
    if independence_rule and "independence" in finite and best != "independence" and finite[best] > finite["independence"] - margin:
        best = "independence"
        kept = True
    alternative, delta, structural = None, np.nan, False
    if best_dep is not None and best_ind is not None:
        delta = float(abs(finite[best_dep] - finite[best_ind]))
        structural = bool(delta <= margin)
        other = best_ind if best in TAIL_DEPENDENT else best_dep
        if structural and other != best:
            alternative = other
    return Selection(best, params[best], aic, ll, params, alternative, delta, structural, list(candidates), kept, best_dep, best_ind,
                     bool(independence_rule))


# ================================================================================================ goodness of fit (4.5)
def cvm_statistic(U, fam, theta):
    """S_n = sum_i [C_n(U_i) - C_theta(U_i)]^2 on the pseudo-observations (Genest et al. 2009)."""
    u, v = U[:, 0], U[:, 1]
    Cn = np.mean((u[None, :] <= u[:, None]) & (v[None, :] <= v[:, None]), axis=1)
    return float(np.sum((Cn - fam.cdf(theta, u, v)) ** 2))


def cvm_multiplier(U, fam, theta, M=M_MULT, rng=None):
    """Multiplier Cramér-von Mises test (Kojadinovic, Yan and Holmes 2011; spec 4.5) generalised from multiplier_cvm_gumbel of
    script 75 to every family and to two parameters: partial derivatives of C in u and v and in theta and the score by central
    differences, the estimator's influence through the mean outer product of the scores, M standard normal multiplier vectors.
    The multiplier replicates are those of the CENTRED empirical copula process (OPEN_DEFAULTS["cvm_multiplier"]):
    G_m(U_i) = n^-1/2 sum_k Z_mk {[1(U_k <= U_i) - C_n(U_i)] - C_1(U_i) [1(u_k <= u_i) - F_n1(u_i)] - C_2(U_i) [1(v_k <= v_i) - F_n2(v_i)]}
    - grad_theta C(U_i)' n^-1/2 sum_k Z_mk J(U_k), J = I^-1 score, S_n^(m) = n^-1 sum_i G_m(U_i)^2. The centring is the row mean of the
    indicator terms (C_n and F_nj are those row means). v1 of this module and multiplier_cvm_gumbel of script 75 (source not edited)
    omitted it, so every replicate carried the extra variance of the mean terms and the p-values were inflated (review of
    11 September 2026: size 0.000 at n = 150 for Gumbel and t). Returns (S_n, p) with p = [#{S_n^(m) >= S_n} + 0.5] / (M + 1)."""
    fam = family(fam)
    th = _theta(theta)
    U = np.asarray(U, np.float64)
    u, v = U[:, 0], U[:, 1]
    n = u.size
    if rng is None:
        raise ValueError("cvm_multiplier needs a Generator: every draw must come from the recorded seed path "
                         "rng_for(MASTER_SEED, phase, config_int, kind, b, sub) (audit fix, 12 September 2026; the earlier "
                         "fallback default_rng(0) would have seeded every replicate identically without raising)")
    le_u = u[None, :] <= u[:, None]
    le_v = v[None, :] <= v[:, None]
    B1 = (le_u & le_v).astype(np.float64)
    Cn = B1.mean(axis=1)
    Cth = fam.cdf(th, u, v)
    Sn = float(np.sum((Cn - Cth) ** 2))
    h = 1e-5
    up, um = np.minimum(u + h, 1 - 1e-12), np.maximum(u - h, 1e-12)
    vp, vm = np.minimum(v + h, 1 - 1e-12), np.maximum(v - h, 1e-12)
    C1 = (fam.cdf(th, up, v) - fam.cdf(th, um, v)) / (up - um)
    C2 = (fam.cdf(th, u, vp) - fam.cdf(th, u, vm)) / (vp - vm)
    D = B1 - C1[:, None] * le_u - C2[:, None] * le_v
    D = D - D.mean(axis=1, keepdims=True)      # centred process: [1(U_k <= U_i) - C_n(U_i)] - C_1 [1(u_k <= u_i) - F_n1(u_i)] - ...
    Z = rng.standard_normal((M, n))
    G = (Z @ D.T) / math.sqrt(n)
    if th.size:
        Cth_d = fam.dC_dtheta(th, u, v)
        S = fam.score(th, u, v)
        S = np.where(np.isfinite(S), S, 0.0)
        I = S.T @ S / n
        J = S @ np.linalg.pinv(I)
        G = G - ((Z @ J) / math.sqrt(n)) @ Cth_d.T
    Sn_m = (G * G).sum(axis=1) / n
    p = float((np.sum(Sn_m >= Sn) + 0.5) / (M + 1))
    return Sn, p


def cvm_parametric(U, fam, theta, B=B_PCVM, rng=None):
    """Parametric bootstrap Cramér-von Mises test (Genest, Rémillard and Beaudoin 2009; spec 4.5, D12): B replicates of simulate,
    pseudo-observations, refit, S_n; headline rivers only. Generalised from parametric_cvm_replicate_t of script 75. Returns p."""
    fam = family(fam)
    th = _theta(theta)
    U = np.asarray(U, np.float64)
    n = U.shape[0]
    if rng is None:
        raise ValueError("cvm_parametric needs a Generator: every draw must come from the recorded seed path "
                         "rng_for(MASTER_SEED, phase, config_int, kind, b, sub) (audit fix, 12 September 2026; the earlier "
                         "fallback default_rng(0) would have seeded every replicate identically without raising)")
    Sn = cvm_statistic(U, fam, th)
    cnt = 0
    for _ in range(B):
        Ub = pseudo_observations(fam.sample(th, n, rng), rng)
        thb, _, _ = fam.fit(Ub)
        if cvm_statistic(Ub, fam, thb) >= Sn:
            cnt += 1
    return float((cnt + 0.5) / (B + 1))


def bh_fdr(p, mask, q):
    """Benjamini-Hochberg over p[mask]; returns int8 flag: 1 significant, 0 not, -1 not tested; and the p threshold.
    Copied from <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction, bh_fdr)."""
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


def gof_filter(p, alpha=0.05):
    """Goodness-of-fit filter (spec 4.5): Benjamini-Hochberg across mouths at alpha; True where rejected (gof_flag, kept out of
    headline statements); NaN p-values are not tested and not rejected."""
    p = np.asarray(p, np.float64)
    flag, _ = bh_fdr(p, np.isfinite(p), alpha)
    return flag == 1


# ================================================================================================ Heffernan and Tawn (4.5)
@dataclass
class HTFit:
    """Heffernan and Tawn (2004) fit on Laplace margins: X | Y = y > u as alpha y + y^beta (mu + sigma Z); residuals Z."""
    alpha: float
    beta: float
    mu: float
    log_sigma: float
    q: float
    u_lap: float
    Z: np.ndarray
    n_exc: int
    cond: int


def _laplace(U):
    return np.where(U < 0.5, np.log(2 * U), -np.log(2 * (1 - U)))


def heffernan_tawn_fit(U, q=0.90, cond=1):
    """Heffernan and Tawn (2004) conditional extremes model on Laplace margins (script 75 heffernan_tawn_fit): with Y the conditioning
    column (cond, default 1 = H) above its q quantile, X = alpha Y + Y^beta (mu + sigma Z) with a normal pseudo-likelihood in
    (alpha, beta, mu, log sigma), constraints -1 < alpha < 1 and beta < 1; the standardised residuals Z are kept for the simulation.
    Sensitivity at headline rivers (spec 4.5; compare Jane et al. 2020). Returns HTFit."""
    U = np.asarray(U, np.float64)
    L = _laplace(U)
    y, x = L[:, cond], L[:, 1 - cond]
    u = float(np.quantile(y, q))
    ys, xs = y[y > u], x[y > u]

    def nll(p):
        a, b, mu, ls = p
        if not (-1 < a < 1 and b < 1):
            return 1e10
        sd = ys ** b * np.exp(ls)
        return np.sum(np.log(sd) + 0.5 * ((xs - a * ys - ys ** b * mu) / sd) ** 2)
    best = None
    for start in ([0.2, 0.2, 0.0, 0.0], [0.6, 0.1, 0.0, 0.0], [0.0, 0.5, 0.0, 0.0]):
        r = optimize.minimize(nll, start, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8))
        if best is None or r.fun < best.fun:
            best = r
    a, b, mu, ls = best.x
    Z = (xs - a * ys) / ys ** b
    return HTFit(float(a), float(b), float(mu), float(ls), float(q), u, Z, int(ys.size), int(cond))


def ht_joint_survival(fit, U, uq, uh, nsim=20000, rng=None):
    """P(U_Q > uq, U_H > uh) under the Heffernan and Tawn fit conditioned on H (fit.cond = 1; the roles swap for cond = 0): the part
    of the conditioning variable above the model threshold by simulation (Laplace tail draws, residuals resampled from the fit) and
    the part between the level and the threshold, when the level lies below it, from the empirical pairs (spec 4.5). uq, uh are
    uniform-scale levels of the Q and H columns."""
    U = np.asarray(U, np.float64)
    if rng is None:
        raise ValueError("ht_joint_survival needs a Generator: every draw must come from the recorded seed path "
                         "rng_for(MASTER_SEED, phase, config_int, kind, b, sub) (audit fix, 12 September 2026; the earlier "
                         "fallback default_rng(0) would have seeded every replicate identically without raising)")
    c = fit.cond
    u_cond, u_other = (uh, uq) if c == 1 else (uq, uh)
    q_thr = fit.q
    L_cond = float(_laplace(np.array([u_cond]))[0])
    L_other = float(_laplace(np.array([u_other]))[0])
    if fit.u_lap <= 0:
        raise ValueError("the Heffernan and Tawn threshold must lie above the Laplace median (q > 0.5)")
    y0 = max(L_cond, fit.u_lap)
    p_above = 0.5 * math.exp(-y0)                       # Laplace survival above y0 > 0; the excess over y0 is Exp(1)
    ys = y0 + rng.exponential(1.0, nsim)
    Z = rng.choice(fit.Z, size=ys.size, replace=True)
    xs = fit.alpha * ys + ys ** fit.beta * Z
    p_sim = p_above * float(np.mean(xs > L_other))
    p_between = 0.0
    if u_cond < q_thr:
        cond_col, other_col = U[:, c], U[:, 1 - c]
        p_between = float(np.mean((cond_col > u_cond) & (cond_col <= q_thr) & (other_col > u_other)))
    return p_sim + p_between


# ================================================================================================ pair chain (4.5, design 5)
@dataclass
class PairFit:
    """The fit of one conditional sample (spec 4.5): pseudo-observations, tau (Kendall tau-b of the raw (Q, H) sample, the statistic
    of the N1 replicates) and its N1 mid-p, tail class, candidates, selection, multiplier test (observed fit only), semi-parametric
    marginals F_Q and F_H, flags."""
    n: int
    fitted: bool
    reason: str
    U: np.ndarray
    tau: float
    tau_p: float
    tau_tested: bool
    tail: dict
    candidates: list
    selection: object
    cvm: object
    F_Q: object
    F_H: object
    cond: str
    seconds: float

    @property
    def family(self):
        return None if self.selection is None else self.selection.family

    @property
    def theta(self):
        return None if self.selection is None else self.selection.theta

    @property
    def copula(self):
        return None if self.selection is None else family(self.selection.family)

    def joint_survival_uniform(self, uq, uh, alternative=False):
        """P(U > uq, V > uh) under the selected family (or the structural alternative)."""
        if self.selection is None:
            return np.nan
        name = self.selection.alternative if alternative else self.selection.family
        if name is None:
            return np.nan
        return float(np.atleast_1d(family(name).survival(self.selection.params[name], uq, uh))[0])


def fit_pair(sample, marginals, tau_null, cfg=None, rng=None):
    """The per-sample P3 chain of design section 5, used by the observed fit and every bootstrap replicate: pseudo-observations of the
    (Q, H) sample (columns 0 and 1), tail class, admissibility against the N1 tau null, family selection, the multiplier test for the
    selected family and its structural alternative (cfg["multiplier"], observed fit only), and the semi-parametric marginals from the
    MarginalModel pair (Q, H): the conditioning variable (cfg["cond"] "H" for S_H, "Q" for S_Q) truncated at its dependence threshold
    cfg["u_dep_H"] or cfg["u_dep_Q"] (else at the sample minimum), the other in the mixed form. Samples with n < cfg["min_n"] (30) are
    not fitted. cfg keys and defaults: alpha 0.05, q_T 0.80, min_exc_tail 20, min_n 30, multiplier False, M_mult 1,000, cond "H",
    u_dep_Q None, u_dep_H None. The admissibility statistic is Kendall tau-b of the raw sample with tie correction (the statistic of
    the N1 replicates, events.tau_peaks, spec 4.2 item 3; OPEN_DEFAULTS["admissibility_tau"]), stored as PairFit.tau, while the copula
    fit uses the tie-broken pseudo-observations; select_family applies the independence rule only where that test is not significant
    (spec 4.5; independence_rule = not significant). Returns PairFit."""
    t0 = time.time()
    cfg = dict(cfg or {})
    alpha = cfg.get("alpha", 0.05)
    cond = cfg.get("cond", "H")
    min_n = int(cfg.get("min_n", MIN_N_COPULA))
    if rng is None:
        raise ValueError("fit_pair needs a Generator: every draw must come from the recorded seed path "
                         "rng_for(MASTER_SEED, phase, config_int, kind, b, sub) (audit fix, 12 September 2026; the earlier "
                         "fallback default_rng(0) would have seeded every replicate identically without raising)")
    X = np.asarray(sample, np.float64)
    X = X[np.all(np.isfinite(X), axis=1)]
    n = int(X.shape[0])
    F_Q = F_H = None
    if marginals is not None:
        mQ, mH = marginals
        if n:
            F_Q = semi_parametric_cdf(X[:, 0], mQ, cfg.get("u_dep_Q") if cond == "Q" else None) if mQ is not None else None
            F_H = semi_parametric_cdf(X[:, 1], mH, cfg.get("u_dep_H") if cond == "H" else None) if mH is not None else None
    if n < min_n:
        return PairFit(n, False, "n below %d" % min_n, np.zeros((0, 2)), np.nan, np.nan, False, {}, [], None, None, F_Q, F_H, cond,
                       time.time() - t0)
    U = pseudo_observations(X, rng)
    tau = float(stats.kendalltau(X[:, 0], X[:, 1]).statistic)       # tau-b of the raw pairs: the N1 statistic (4.2 item 3)
    tau_p, significant = _tau_significance(tau, tau_null, alpha)
    tail = tail_class(U, rng, cfg.get("q_T", Q_TAIL), cfg.get("min_exc_tail", MIN_EXC_TAIL))
    cands = admissibility(U, tau_null, alpha, tail, tau_obs=tau)
    sel = select_family(U, cands, independence_rule=not significant)
    cvm = None
    if cfg.get("multiplier", False):
        cvm = {}
        for label, name in (("selected", sel.family), ("alternative", sel.alternative)):
            if name is None:
                continue
            Sn, p = cvm_multiplier(U, name, sel.params[name], int(cfg.get("M_mult", M_MULT)), rng)
            cvm[label] = {"family": name, "Sn": Sn, "p": p}
    return PairFit(n, True, "", U, tau, tau_p, tau_null is not None, tail, cands, sel, cvm, F_Q, F_H, cond, time.time() - t0)


_log("import %s (%s); numpy %s, scipy %s" % (__version__, SPEC, np.__version__, __import__("scipy").__version__))
