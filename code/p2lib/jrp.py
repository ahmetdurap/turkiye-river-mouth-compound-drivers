"""jrp.py  Joint return periods of the drivers (module jrp of p2lib; this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  Spec r6 section 4.6 and the model-based part of 4.7, hypothesis H3 and decision D18, under the compute plan K1 levers p3_qs_b199 and
  p3_tk_b199 (G1-5): joint return periods T_AND per conditional sample and combined, T_OR by inclusion and exclusion, the Kendall return
  period T_K with a numerical or closed-form K_C, the annual exceedance probability and the design-life probability, the references
  T_AND,ind, T_AND,season and T_AND,null with the amplification factors A_null (headline), A_season and A_ind, the evaluation levels
  (1-year and 2-year event-level pairs, joint exceedance at u = 0.95 and 0.98, 10-year and 50-year pairs at headline rivers only), the
  extrapolation flag with the joint-support rule, the empirical N_J rate as a check, joint return period isolines for Figure 7, the
  per-replicate chain of the water-year bootstrap with 90 % percentile bands on log T and log A, the headline-river rule, and the
  nonstationary POT check (quantile-regression threshold, log-linear GPD scale, likelihood ratio).

Spec sections implemented (design v1, review/p2_code_design_v1.md, section 6 "jrp"; test line 6.2 item 4 corrected in
review/p2_code_design_v2.md)
  4.6 (joint_survival, t_and, t_and_combined, t_marginal, t_or, t_kendall, aep, design_life_probability, t_and_independent,
  t_and_season, t_and_null, amplification, evaluation_levels, isolines, extrapolation_flag, empirical_joint_rate, jrp_replicate,
  jrp_bands), 4.5 and 4.6 (headline_rivers; fit_cfg_for_sample and context_fit_pair pass the conditioning variable of each sample to
  the pair fit), 4.7 model-based (nonstationary_pot), D12 (levels, B), D18 (targets and references), H3, design 2.5 (inner_rng_path_for).

Inputs
  No file. Objects produced by the sibling modules: marginal POT models (marginals_copulas.marginal_model: u, sigma, xi, lam), pair fits
  (marginals_copulas.fit_pair: a PairFit with selection (family, theta, params, alternative, delta_aic), cvm, tau_p and tau_tested, U,
  and the sample marginals F_Q and F_H with quantile methods; or a common_jrp.PairFitLite with family, theta, lam, F_Q, F_H, values, U)
  and conditional samples (events; the SampleSet contract of common_jrp). The two chain functions (t_and_null, jrp_replicate) receive
  those callables through a common_jrp.JRPToolkit because this module imports nothing from events, inference or marginals_copulas
  (built in parallel; design section 1); driver 80 wires it. The column order of every sample, pseudo-observation and copula argument
  is (Q, H).

Outputs
  No file. Dicts of floats and fixed-width float64 arrays per mouth (NaN where undefined) that the replicate engine concatenates and
  driver 80 writes to tables/p2_jrp_v1.csv, p2_jrp_copula_v1.csv and p2_jrp_nonstationary_v1.csv (design 2.9). A log line with counts
  and timings only (never a statistic value) goes to logs/p2lib_jrp.log through p2_config.logger.

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  from p2lib import jrp
  p = jrp.joint_survival(fit, q, h); T = jrp.t_and(lam_s, p); jrp.t_or(T_H, T_Q, T)
  tk = JRPToolkit(marginal_model=mm, build_samples=bs, fit_pair=jrp.context_fit_pair(marginals_copulas.fit_pair, cfg_mc))
  obs = jrp.jrp_replicate(series, cfg, tau_null, None, rng, toolkit=tk, depth=jrp.depth_for(0, headline=mask), keep_objects=True)
  Tn = jrp.t_and_null(series_i, cfg, marginals, tau_null_i, rng_path, B=199, levels=levels, toolkit=tk, mouth=i)
  rep = jrp.jrp_replicate(series_b, cfg, tau_null, T_null_fixed, rng_b, toolkit=tk, levels_obs=obs["levels_qh"],
                          depth=jrp.depth_for(b, headline=mask, inner=True),
                          inner_rng_path=jrp.inner_rng_path_for(MASTER_SEED, 3, config_int, b))
  bands = jrp.jrp_bands(np.stack([r["T_AND"] for r in reps]))

Copied code (sources never edited; see common_jrp for the copied kernels): the GPD return level and the copula CDF, survival and K_C
  routines come from common_jrp (script 75 v2 t_joint_survival, t_cdf, kendall_KC_t_v2; DAO analysis_dependence_v2.py gumbel_cdf,
  clayton_cdf, frank_cdf; never gumbel_ll_buggy, never t_copula_cdf_mc, never and_rp); the runs declustering rule of script 75 (runs_peaks).

Definitions fixed for the code (design section 9, recorded here as applied)
  Event levels: the T-year level is x_T = u + (sigma/xi)[(lam T)^xi - 1] with T = 1 and 2 years (the level exceeded on average once
  per T years; lam T = lam and 2 lam clusters), the floor of one cluster per water year keeping x_1 >= u. Sample rate lam_s = events of
  sample s / water years of the window. Evaluation pairs are held at the observed physical levels inside the bootstrap replicates
  (bands describe the model at a fixed pair); the u = 0.95 and 0.98 levels are on the copula scale of each sample and are mapped to
  physical levels through the sample marginals for T_H, T_Q and the references. The references T_AND,ind and T_AND,season are defined
  through S_H (spec); the S_Q row carries the mirrored definition (lam_SQ, F_Q|S_Q, H_win) and the combined row divides the S_H
  references by the combined T_AND. T_AND,null is held at its observed median inside the bootstrap bands of A_null (inner N1 null of
  99 per replicate at headline rivers only). Events in the AND region are the one-to-one pairs with both peaks above (q, h). Design
  life L = 30 years in the tables, 10 and 50 in the meta. Nonstationary POT: M0 and M1 estimated as specified, both mapped by GPD
  threshold stability onto the common threshold max(u0, u(y)), likelihood of the runs-declustered (r = 3) cluster-peak process above
  it, LR with chi-square(2) (threshold slope and scale slope; M1 with GPD scale exp(s0 + s1 year) and constant shape); n_perm
  water-year permutation p optional. Ordering at a common pair and sample rate: T_OR <= T_K <= T_AND for every copula (t = C(u, v) <=
  K_C(t) <= 1 - P(U > u, V > v); Salvadori et al. 2011); design v1 synthetic test 4 stated "T_K >= T_AND", the reverse, corrected in
  review/p2_code_design_v2.md. An undefined (NaN) level has an undefined period (NaN), never inf. The admissibility flag of a sample is
  the pair fit's own attribute, else its N1 tau test (tau_p <= 0.05 when tested, NaN when untested); a pair fit that carries no copula
  (fitted False) counts as no fit.

Schedule D9: no function here opens a data file; drivers hold the gate and this module is exercised on synthetic data only.

Version history
  v1 (11 September 2026) is kept unchanged as code/_prev/p2lib_jrp_pre_reviewfix_2026-09-11.py (common_jrp v1 as
  code/_prev/p2lib_common_jrp_pre_reviewfix_2026-09-11.py).
  v2 (this file, review fix round of 11 September 2026; no spec definition changed): genuine marginals_copulas.PairFit objects are read
  (an independence fit with an empty parameter vector, the structural alternative from selection.alternative and selection.params, the
  quantile methods of the sample marginals for the u = 0.95 and 0.98 rows and the isolines, admissible, delta_aic and gof_p through the
  common_jrp accessors, an unfitted PairFit as no fit); an undefined level gives an undefined period; isolines refuse a fit without a
  sample rate unless lam is given; PROVISIONAL['nonstationary_pot'] and this docstring describe the implemented common-threshold
  comparison; inner_rng_path_for applies INNER_SUB_STRIDE with the bootstrap replicate index; and_event_count refuses integer index
  rows without the series, and _pair_stats reads the match_pairs rows through SampleSet.Q_series and H_series; fit_pair receives the
  sample label and the dependence thresholds when the toolkit declares them (fit_cfg_for_sample, context_fit_pair); the empirical joint
  share at the physical levels falls back to the SampleSet rows when the fit stores no values; the reference Gaussian and t joint
  survival functions of common_jrp are more accurate (Owen's T; split quadrature in log(1 - w)).

Created 11 September 2026 (P2 code build, module jrp).
"""
import inspect
import os
import sys
import time

import numpy as np
from scipy import optimize, stats

_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402
from p2lib import common_jrp as cj  # noqa: E402
from p2lib.common_jrp import (JRPToolkit, MarginalLite, PairFitLite, SampleSet, SeriesView, FAMILY_CODE,  # noqa: E402,F401
                              gpd_return_level, gpd_survival, marginal_params, marginal_p, pair_lam, pair_n, pair_family_name,
                              pair_theta, pair_cdf, pair_survival, pair_kendall_K, pair_alt, pair_values, pair_U, pair_F,
                              pair_quantile, pair_admissible, pair_delta_aic, pair_gof_p, pair_fitted, rng_for, make_rng_path)

__version__ = "jrp v2 (code design v1 with the v2 test correction; review fix round, 11 September 2026)"
SPEC = "design_spec_paper2_2026-09-11_r6.md sections 4.6, 4.7 (model-based), H3, D18; compute plan K1 levers p3_qs_b199, p3_tk_b199"
LOG_FILE = C.LOGS + "/p2lib_jrp.log"
log = C.logger(LOG_FILE)

# ------------------------------------------------------------------------------------------------ constants (spec 4.6, D12, D18, K1)
LEVELS = ("1yr", "2yr", "u095", "u098", "10yr", "50yr")            # evaluation levels; 10yr and 50yr at headline rivers only
LEVEL_T = {"1yr": 1.0, "2yr": 2.0, "10yr": 10.0, "50yr": 50.0}     # marginal return period in years of the event-level pairs
LEVEL_U = {"u095": 0.95, "u098": 0.98}                              # copula-scale joint exceedance levels
HEADLINE_ONLY = ("10yr", "50yr")
SAMPLES = ("S_H", "S_Q", "combined")
PAIRS = ("Q_TWLd", "Q_S")                                           # primary pair; (Q, S) at B = 199 (lever p3_qs_b199)
DESIGN_LIFE_TABLE = 30                                              # years in the tables
DESIGN_LIFE_META = (10, 50)                                         # years in the meta
RECORD_YEARS = {"W1": 43, "W2": 26}                                 # extrapolation above twice the record: 86 and 52 years
MIN_AND_EVENTS = 3                                                  # joint-support rule
B_TNULL = cj.B_TNULL                                                # 199 N1 replicates for the T_AND,null median
N_INNER = cj.N_INNER                                                # 99 inner N1 replicates at headline rivers
B_SECONDARY = cj.B_SECONDARY                                        # 199: T_K and the (Q, S) pair in replicates b < 199
MIN_SAMPLE = 30                                                     # copulas fitted where n >= 30 (4.5)
INNER_SUB_STRIDE = 128                                              # sub = inner index x 128 + (0 or 1 + mouth): inner_rng_path_for

STATS_LEVEL = ("T_AND", "T_AND_alt", "T_OR", "T_K", "AEP", "P_L30", "T_H", "T_Q", "T_AND_ind", "T_AND_season", "T_AND_null",
               "A_null", "A_season", "A_ind", "q_level", "h_level", "or_flag", "n_and_events", "NJ_rate_empirical",
               "extrapolation_flag", "p_and_fitted", "p_and_empirical")
STATS_SAMPLE = ("n_sample", "lambda_s", "family", "family_alt", "theta", "theta2", "theta_alt", "tau_sample", "admissible", "delta_aic",
                "gof_p")
STATS_MARGINAL = ("uQ_p", "uQ", "sigma_Q", "xi_Q", "lambda_Q", "uH_p", "uH", "sigma_H", "xi_H", "lambda_H", "dropped")
PROVISIONAL = {"event_levels": "x_T at T = 1 and 2 years (lam T = lam and 2 lam clusters); reading of spec 4.4 'lam T = 1 and 2'",
               "bootstrap_levels": "evaluation pairs held at the observed physical levels inside the bootstrap replicates",
               "references_SQ": "S_Q row carries the mirrored independence and seasonal references; combined row uses the S_H references",
               "nonstationary_pot": ("M0 and M1 estimated as specified, both mapped by GPD threshold stability onto the common threshold "
                                     "max(u0, u(y)), likelihood of the runs-declustered (r = 3) cluster-peak process above it, LR with "
                                     "chi-square(2); n_perm water-year permutation p optional")}


def _finite(x):
    try:
        return np.isfinite(float(x))
    except Exception:
        return False


def _pos(x):
    return _finite(x) and float(x) > 0.0


def _isnan(x):
    """True for NaN or a non-numeric value (an undefined level); +-inf are defined levels."""
    try:
        return bool(np.isnan(float(x)))
    except Exception:
        return True


def _index_rows(P):
    """True when an array of joint-event rows holds integers (day indices, the (t_H, t_Q, lag) rows of events.match_pairs)."""
    dt = np.asarray(P).dtype
    return bool(np.issubdtype(dt, np.integer) or np.issubdtype(dt, np.bool_))


def _num(v):
    """float(v) or NaN (a missing, non-numeric or callable attribute)."""
    try:
        if callable(v):
            return np.nan
        return float(v)
    except Exception:
        return np.nan


def _rate(T):
    """1/T as a rate: 0 for T = +inf, NaN where T is undefined or not positive."""
    try:
        T = float(T)
    except Exception:
        return np.nan
    if np.isinf(T) and T > 0:
        return 0.0
    if not np.isfinite(T) or T <= 0.0:
        return np.nan
    return 1.0 / T


# ------------------------------------------------------------------------------------------------ elementary quantities (spec 4.6)
def joint_survival(fit, q, h):
    """P_s(Q > q, H > h) = 1 - F_Q(q) - F_H(h) + C(F_Q(q), F_H(h)) with the semi-parametric marginals of sample s and its selected
    copula (spec 4.6); the copula survival function is used directly where the family provides one (the same identity, without the
    cancellation of the elliptical CDFs). Returns a float in [0, 1]; NaN at an undefined (NaN) level, so that its period stays undefined."""
    if _isnan(q) or _isnan(h):
        return np.nan
    u = float(np.clip(pair_F(fit, "Q")(q), 0.0, 1.0))
    v = float(np.clip(pair_F(fit, "H")(h), 0.0, 1.0))
    if np.isnan(u) or np.isnan(v):
        return np.nan
    p = float(np.asarray(pair_survival(fit, u, v)).reshape(-1)[0])
    if np.isnan(p):
        return np.nan
    return float(min(max(p, 0.0), 1.0))


def t_and(lam_s, p_and):
    """T_AND,s(q, h) = 1 / [lam_s P_s(Q > q, H > h)], lam_s = events of sample s per water year of the window (spec 4.6; two-sided
    conditional sampling, Jane et al. 2022). inf where the probability is 0, NaN where lam_s is not positive."""
    if not _pos(lam_s) or not _finite(p_and):
        return np.nan
    if float(p_and) <= 0.0:
        return np.inf
    return 1.0 / (float(lam_s) * float(p_and))


def t_and_combined(T_SH, T_SQ):
    """Where one value is needed: 1/T_AND = (1/T_AND,SH + 1/T_AND,SQ) / 2, the harmonic mean of the two periods, computed inside every
    bootstrap replicate (spec 4.6, D18). NaN when either input is undefined."""
    ra, rb = _rate(T_SH), _rate(T_SQ)
    if not np.isfinite(ra) or not np.isfinite(rb):
        return np.nan
    r = 0.5 * (ra + rb)
    return np.inf if r <= 0.0 else 1.0 / r


def t_marginal(marginal, x):
    """T_X(x) = 1 / [lam_X (1 - F_X(x))] from the marginal POT model, lam_X clusters per water year and F_X the GPD of the exceedances
    (spec 4.6); T_X = 1/lam_X at and below the threshold, inf beyond the upper end point of a bounded tail."""
    u, s, xi, lam = marginal_params(marginal)
    S = float(np.asarray(gpd_survival(x, u, s, xi)).reshape(-1)[0])
    if not _pos(lam):
        return np.nan
    return np.inf if S <= 0.0 else 1.0 / (lam * S)


def t_or(T_H, T_Q, T_AND, return_flag=False):
    """Inclusion and exclusion: 1/T_OR = 1/T_H(h) + 1/T_Q(q) - 1/T_AND(q, h) (spec 4.6, D18). NaN with the flag True when the
    right-hand side is not positive (a model inconsistency, T_AND shorter than a marginal period); inf inputs count as rate 0."""
    r = _rate(T_H) + _rate(T_Q) - _rate(T_AND)
    if not np.isfinite(r) or r <= 0.0:
        return (np.nan, True) if return_flag else np.nan
    return (1.0 / r, False) if return_flag else 1.0 / r


def t_kendall(lam_s, fit, q, h, t=None):
    """Kendall return period T_K = 1 / [lam_s (1 - K_C(t))], critical level t = C(u, v) at the evaluated pair, K_C closed form for the
    Archimedean families and numerical otherwise (spec 4.6; Salvadori et al. 2011); evaluated in replicates b < 199 (lever
    p3_tk_b199). t may be given directly (copula-scale levels). NaN at an undefined (NaN) level or critical level."""
    if not _pos(lam_s):
        return np.nan
    if t is None:
        if _isnan(q) or _isnan(h):
            return np.nan
        u = float(np.clip(pair_F(fit, "Q")(q), 0.0, 1.0))
        v = float(np.clip(pair_F(fit, "H")(h), 0.0, 1.0))
        if np.isnan(u) or np.isnan(v):
            return np.nan
        t = float(np.asarray(pair_cdf(fit, u, v)).reshape(-1)[0])
    if _isnan(t):
        return np.nan
    K = float(pair_kendall_K(fit, t))
    if K >= 1.0:
        return np.inf
    return 1.0 / (float(lam_s) * (1.0 - K))


def aep(T):
    """Annual exceedance probability AEP = 1 - exp(-1/T) (spec 4.6; Serinaldi 2015); NaN for T <= 0, 0 for T = inf."""
    T = np.asarray(T, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(T > 0, -np.expm1(-1.0 / T), np.nan)
    return float(out) if out.ndim == 0 else out


def design_life_probability(T, L=DESIGN_LIFE_TABLE):
    """Probability of at least one joint event in a design life of L years, 1 - exp(-L/T) (spec 4.6; Salvadori et al. 2016);
    L = 30 in the tables, 10 and 50 in the meta."""
    T = np.asarray(T, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(T > 0, -np.expm1(-float(L) / T), np.nan)
    return float(out) if out.ndim == 0 else out


def t_and_independent(lam_H, F_H_SH, h, P_all_Q_win_gt_q):
    """T_AND,ind(q, h) = 1 / [lam_H (1 - F_H|S_H(h)) P_all(Q_win > q)], lam_H the S_H rate, F_H|S_H the sample marginal of H in S_H
    (a callable evaluated at h, or the value F_H|S_H(h)), P_all over all days of the window (spec 4.6, D18)."""
    FH = float(F_H_SH(h)) if callable(F_H_SH) else float(F_H_SH)
    p = (1.0 - min(max(FH, 0.0), 1.0)) * float(P_all_Q_win_gt_q)
    return t_and(lam_H, p)


def t_and_season(lam_H, F_H_SH, h, P_mon_Q_win_gt_q, w_m):
    """T_AND,season with the month-matched P(Q_win > q) = sum_m w_m P(Q_win > q | m), w_m the share of S_H events in month m
    (spec 4.6); months without S_H events carry no weight, a month with events but no valid days gives NaN."""
    P = np.asarray(P_mon_Q_win_gt_q, float).reshape(12)
    w = np.asarray(w_m, float).reshape(12)
    if not np.isclose(w.sum(), 1.0, atol=1e-6):
        if w.sum() <= 0:
            return np.nan
        w = w / w.sum()
    use = w > 0
    if np.any(~np.isfinite(P[use])):
        return np.nan
    p_season = float(np.sum(w[use] * P[use]))
    FH = float(F_H_SH(h)) if callable(F_H_SH) else float(F_H_SH)
    return t_and(lam_H, (1.0 - min(max(FH, 0.0), 1.0)) * p_season)


def reference_probabilities(Q_win, month, event_months, q):
    """P_all(Q_win > q) over all valid days, P_mon per calendar month (1 to 12), w_m the share of the sample's events per month and
    the month-matched P_season = sum_m w_m P_mon,m (spec 4.2 item 4 baselines applied to the return-period references of 4.6)."""
    Qw = np.asarray(Q_win, float)
    mo = np.asarray(month, np.int64)
    ok = np.isfinite(Qw)
    P_all = float(np.mean(Qw[ok] > q)) if ok.any() else np.nan
    P_mon = np.full(12, np.nan)
    for m in range(1, 13):
        sel = ok & (mo == m)
        if sel.any():
            P_mon[m - 1] = float(np.mean(Qw[sel] > q))
    em = np.asarray(event_months, np.int64)
    w = np.zeros(12)
    if em.size:
        for m in range(1, 13):
            w[m - 1] = np.mean(em == m)
    use = w > 0
    P_season = float(np.sum(w[use] * P_mon[use])) if use.any() and np.all(np.isfinite(P_mon[use])) else np.nan
    return dict(P_all=P_all, P_mon=P_mon, w_m=w, P_season=P_season)


def amplification(T_ref, T):
    """A = T_ref / T: A_null = T_AND,null / T_AND (headline, H3), A_season = T_AND,season / T_AND, A_ind = T_AND,ind / T_AND;
    A_ind / A_season isolates the seasonal part; bands on log A (spec 4.6, D18). NaN unless both periods are positive and finite
    (inf / finite gives inf)."""
    r, rr = _rate(T), _rate(T_ref)
    if not np.isfinite(r) or r <= 0.0 or not np.isfinite(rr):
        return np.nan
    return np.inf if rr == 0.0 else r / rr


def extrapolation_flag(T_AND, record_years, n_and_events):
    """True when T_AND lies above twice the record (86 years in W1, 52 in W2), when fewer than three observed one-to-one events have both
    peaks above (q, h), or when T_AND is undefined (spec 4.6, D12); flagged values are greyed in maps and kept out of headline
    statements. record_years may be a window label ('W1', 'W2') or the number of water years."""
    ry = RECORD_YEARS.get(record_years, record_years) if isinstance(record_years, str) else record_years
    if not _finite(T_AND):
        return True
    if float(T_AND) > 2.0 * float(ry):
        return True
    return int(n_and_events) < MIN_AND_EVENTS


def and_event_count(pairs, q, h, Q=None, H=None):
    """Number of one-to-one joint events with both peaks above (q, h) (spec 4.6 joint-support rule; design section 9). pairs is either
    the value form, (n, 2) floats with columns (H value, Q value), or the index form, (n, 2+) day indices with columns (t_H, t_Q[, lag])
    such as the int64 rows of events.match_pairs, read through the Q and H series of the same replicate. Integer rows without the series
    and a value form with other than 2 columns raise ValueError (they would otherwise be read as values)."""
    if pairs is None:
        return 0
    P = np.asarray(pairs)
    if P.size == 0:
        return 0
    P = P.reshape(P.shape[0], -1)
    if Q is not None and H is not None:
        hv = np.asarray(H, float)[P[:, 0].astype(np.int64)]
        qv = np.asarray(Q, float)[P[:, 1].astype(np.int64)]
    else:
        if _index_rows(P):
            raise ValueError("and_event_count: integer rows are day indices (t_H, t_Q, lag) of events.match_pairs; pass the Q and H series "
                             "(SampleSet.Q_series and H_series) or the value pairs (H value, Q value)")
        if P.shape[1] != 2:
            raise ValueError("and_event_count: value pairs need 2 columns (H value, Q value), got %d" % P.shape[1])
        hv, qv = P[:, 0].astype(float), P[:, 1].astype(float)
    return int(np.sum((hv > h) & (qv > q)))


def _and_events(samples, q, h):
    """and_event_count on the joint-event rows of a SampleSet: the value form directly; the index form (events.match_pairs) through the
    replicate's SampleSet.Q_series and H_series (ValueError when they are missing)."""
    P = samples.pairs
    if P is not None and np.size(P) and _index_rows(P):
        return and_event_count(P, q, h, Q=getattr(samples, "Q_series", None), H=getattr(samples, "H_series", None))
    return and_event_count(P, q, h)


def _sample_rows(samples, s):
    """The finite (Q, H) rows of conditional sample s ('S_H' or 'S_Q') of a SampleSet, or None."""
    arr = getattr(samples, "SH" if s == "S_H" else "SQ", None)
    if arr is None:
        return None
    X = np.asarray(arr, float).reshape(-1, 2)
    return X[np.all(np.isfinite(X), axis=1)]


def empirical_joint_rate(pairs, q, h, n_wy, Q=None, H=None):
    """The N_J rate above (q, h) per water year, shown as a check beside the model rate 1/T_AND (spec 4.6)."""
    if not _pos(n_wy):
        return np.nan
    return and_event_count(pairs, q, h, Q, H) / float(n_wy)


# ------------------------------------------------------------------------------------------------ evaluation levels (spec 4.6, D18)
def marginal_levels(mQ, mH, headline=False):
    """The event-level pairs (q_T, h_T) from the two marginal POT models at T = 1 and 2 years, and at 10 and 50 years when headline
    (spec 4.4 event levels, 4.6, D18). Returns {level: (q, h)}."""
    uQ, sQ, xQ, lQ = marginal_params(mQ)
    uH, sH, xH, lH = marginal_params(mH)
    out = {}
    for lev, T in LEVEL_T.items():
        if lev in HEADLINE_ONLY and not headline:
            continue
        out[lev] = (float(gpd_return_level(uQ, sQ, xQ, lQ, T)), float(gpd_return_level(uH, sH, xH, lH, T)))
    return out


def copula_scale_level(fit, u):
    """Joint exceedance at the copula level u of a sample: the fitted 1 - 2u + C(u, u) (through the survival function), the empirical
    share of pseudo-observations above u in both margins, and the physical levels (q_u, h_u) through the sample marginals (spec 4.6)."""
    p_fit = float(np.asarray(pair_survival(fit, u, u)).reshape(-1)[0])
    U = pair_U(fit)
    p_emp = float(np.mean((U[:, 0] > u) & (U[:, 1] > u))) if U is not None and U.size else np.nan
    try:
        q_u = pair_quantile(fit, "Q", u)
        h_u = pair_quantile(fit, "H", u)
    except Exception:
        q_u, h_u = np.nan, np.nan
    return dict(u=u, p_fitted=max(p_fit, 0.0), p_empirical=p_emp, q=q_u, h=h_u, t=float(np.asarray(pair_cdf(fit, u, u)).reshape(-1)[0]))


def evaluation_levels(marginals, fits, headline=False, u_levels=LEVEL_U):
    """The 1-year event-level pair (primary, H3) and the 2-year pair from the marginal event levels; joint exceedance probabilities at
    u = 0.95 and 0.98 on the copula scale of each sample (fitted 1 - 2u + C(u, u) and empirical); 10-year and 50-year levels as
    illustrations at headline rivers only (spec 4.6, D18). marginals = {'Q': model, 'H': model}; fits = {'S_H': fit, 'S_Q': fit}."""
    out = {"pairs": marginal_levels(marginals["Q"], marginals["H"], headline=headline), "u_levels": {}}
    for name, u in u_levels.items():
        out["u_levels"][name] = {}
        for s in ("S_H", "S_Q"):
            f = fits.get(s) if isinstance(fits, dict) else None
            out["u_levels"][name][s] = copula_scale_level(f, u) if f is not None else None
    return out


# ------------------------------------------------------------------------------------------------ isolines (Figure 7)
def isolines(fit, marginals, T_list=(10, 50), n=200, record_years=None, lam=None):
    """Joint return period isolines T_AND,s(q, h) = T in the (q, h) plane of one conditional sample for Figure 7, shaded as
    extrapolation where T exceeds twice the record (spec 4.6; the 10-year and 50-year isolines are illustrations). On the copula
    scale the curve runs from (u_max, 0) to (0, v_max) with u_max = v_max = 1 - 1/(lam_s T); each v gives u by bisection of
    lam_s P_s(u, v) = 1/T, then (q, h) through the sample marginals. Returns {T: {'u', 'v', 'q', 'h', 'extrapolation'}}."""
    lam_s = pair_lam(fit) if lam is None else float(lam)
    if not _pos(lam_s):
        if lam is None:
            raise ValueError("isolines: the pair fit carries no sample rate lam_s (a marginals_copulas.PairFit has none); pass lam, the "
                             "events of the sample per water year (SampleSet.lam_SH or lam_SQ)")
        raise ValueError("isolines: lam must be a positive rate per water year, got %r" % (lam,))
    out = {}
    nval = max(pair_n(fit), 2)
    eps = 1.0 / (nval + 1.0)
    for T in T_list:
        T = float(T)
        target = 1.0 / (lam_s * T)
        vmax = 1.0 - target
        if vmax <= eps:
            out[T] = dict(u=np.array([]), v=np.array([]), q=np.array([]), h=np.array([]), extrapolation=True, note="T below 1/lam_s")
            continue
        vs = np.linspace(eps, vmax - 1e-9, n)
        us = np.empty(n)
        for i, v in enumerate(vs):
            lo, hi = eps, vmax
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                p = float(np.asarray(pair_survival(fit, mid, v)).reshape(-1)[0])
                if p > target:
                    lo = mid
                else:
                    hi = mid
            us[i] = 0.5 * (lo + hi)
        qs = np.array([pair_quantile(fit, "Q", u) for u in us])
        hs = np.array([pair_quantile(fit, "H", v) for v in vs])
        ry = RECORD_YEARS.get(record_years, record_years) if isinstance(record_years, str) else record_years
        out[T] = dict(u=us, v=vs, q=qs, h=hs, extrapolation=(True if ry is None else T > 2.0 * float(ry)), illustration=True)
    return out


# ------------------------------------------------------------------------------------------------ headline rivers (spec 4.5, 4.6)
def _rows(table):
    if isinstance(table, dict):
        keys = list(table.keys())
        n = len(np.asarray(table[keys[0]]))
        return [{k: np.asarray(table[k])[i] for k in keys} for i in range(n)]
    if isinstance(table, np.ndarray) and table.dtype.names:
        return [{k: r[k] for k in table.dtype.names} for r in table]
    return list(table)


def _truthy(v, default):
    if v is None:
        return default
    if isinstance(v, str):
        return v.strip().lower() in ("1", "true", "yes", "y", "t")
    try:
        if isinstance(v, float) and np.isnan(v):
            return default
        return bool(int(v))
    except Exception:
        return bool(v)


def headline_rivers(table, n_per_sea=2, seas=("Black Sea", "Aegean", "Mediterranean", "Marmara"), min_n=MIN_SAMPLE):
    """Per sea, the n_per_sea set-A mouths with the largest upland area among those with an admissible copula, no extrapolation flag
    and no goodness-of-fit flag at the 1-year pair and n >= 30 in both conditional samples; about eight with the Marmara included
    descriptively (spec 4.5, 4.6, Figure 7). table rows carry hyriv, sea, upland_km2, admissible, extrapolation_flag, gof_flag, n_SH,
    n_SQ and optionally set_a (default True). Returns the hyriv list in sea order, largest area first."""
    rows = _rows(table)
    out = []
    for sea in seas:
        cand = []
        for r in rows:
            if str(r.get("sea", "")) != sea:
                continue
            if not _truthy(r.get("set_a"), True) or not _truthy(r.get("admissible"), False):
                continue
            if _truthy(r.get("extrapolation_flag"), True) or _truthy(r.get("gof_flag"), False):
                continue
            try:
                if int(r.get("n_SH", 0)) < min_n or int(r.get("n_SQ", 0)) < min_n:
                    continue
                area = float(r.get("upland_km2", np.nan))
            except Exception:
                continue
            if not np.isfinite(area):
                continue
            cand.append((area, r["hyriv"]))
        cand.sort(key=lambda t: -t[0])
        out.extend([int(h) if not isinstance(h, str) else h for _, h in cand[:n_per_sea]])
    return out


# ------------------------------------------------------------------------------------------------ bands (spec 4.6)
def _nan_percentile(X, pct):
    """Percentile along axis 0 with NaN dropped and +inf kept: numpy 'linear' definition on the valid values (the col_quantile rule of
    script 75), inf where a bracketing value is inf and carries weight."""
    Xs = np.sort(X, axis=0)                                   # NaN sorts last
    n = np.sum(~np.isnan(X), axis=0)
    out = np.full(X.shape[1:], np.nan)
    ok = n > 0
    if not np.any(ok):
        return out
    pos = pct / 100.0 * (np.maximum(n, 1) - 1)
    lo = np.floor(pos).astype(np.int64)
    hi = np.minimum(lo + 1, np.maximum(n, 1) - 1)
    fr = pos - lo
    vlo = np.take_along_axis(Xs, lo[None], axis=0)[0]
    vhi = np.take_along_axis(Xs, hi[None], axis=0)[0]
    with np.errstate(all="ignore"):
        val = np.where(np.isinf(vlo), vlo, np.where(np.isinf(vhi) & (fr > 0), vhi, vlo + fr * (vhi - vlo)))
    out = np.where(ok, val, np.nan)
    return out


def jrp_bands(reps, level=0.90, log_scale=True, axis=0):
    """90 % percentile intervals of a replicate array on the log scale for periods and ratios (spec 4.6): lo, hi, median, n_valid per
    trailing cell; NaN replicates are dropped (the (Q, S) pair at B = 199 and T_K in b < 199 arrive as NaN beyond their lever, so the
    bands use exactly the replicates the levers allow); +inf periods are kept as inf. T_AND,null enters the A_null replicates as its
    fixed observed median (design section 9); the inner-null variant (A_null_inner) is a separate replicate array handled the same way."""
    R = np.asarray(reps, float)
    if axis != 0:
        R = np.moveaxis(R, axis, 0)
    scalar = R.ndim == 1
    if scalar:
        R = R[:, None]
    with np.errstate(all="ignore"):
        X = np.log(np.where(R > 0, R, np.nan)) if log_scale else R
    a = 100.0 * (1.0 - level) / 2.0
    valid = np.isfinite(X) | np.isposinf(X)
    n_valid = valid.sum(axis=0)
    Xn = np.where(valid, X, np.nan)
    lo, hi, med = _nan_percentile(Xn, a), _nan_percentile(Xn, 100.0 - a), _nan_percentile(Xn, 50.0)
    if log_scale:
        with np.errstate(all="ignore"):
            lo, hi, med = np.exp(lo), np.exp(hi), np.exp(med)
    if scalar:
        lo, hi, med, n_valid = lo[0], hi[0], med[0], n_valid[0]
    return dict(lo=lo, hi=hi, median=med, n_valid=n_valid, level=level, log_scale=log_scale)


def stack_replicates(reps, keys=None):
    """Stack a list of jrp_replicate dicts into {key: array (B, ...)} for jrp_bands (NaN where a replicate lacks the key)."""
    keys = keys or [k for k in reps[0] if isinstance(reps[0][k], np.ndarray)]
    out = {}
    for k in keys:
        shape = reps[0][k].shape
        A = np.full((len(reps),) + shape, np.nan)
        for b, r in enumerate(reps):
            if k in r and r[k] is not None:
                A[b] = r[k]
        out[k] = A
    return out


def depth_for(b, B_secondary=B_SECONDARY, headline=None, inner=False):
    """Depth flags of bootstrap replicate b under the K1 levers: tk = T_K evaluated (b < 199, lever p3_tk_b199), qs = the (Q, S) pair
    computed (b < 199, lever p3_qs_b199), headline the boolean mouth mask of the headline rivers (10-year and 50-year levels, and
    the inner N1 null of 99 when inner is True)."""
    return dict(tk=int(b) < int(B_secondary), qs=int(b) < int(B_secondary), headline=headline, inner=bool(inner))


def inner_rng_path_for(master, phase, config_int, b):
    """The seed path of the inner N1 null of bootstrap replicate b (design 2.5; D12: 99 inner replicates at headline rivers): a callable
    (k, sub) -> rng_for(master, phase, config_int, KIND['INNER'], b, k x INNER_SUB_STRIDE + sub), k the inner replicate (0 to 98) and sub
    the t_and_null draw (0 the N1 derangement shared by all mouths, 1 + mouth the sample and fit draws; sub < 128). Every bootstrap
    replicate therefore has its own inner derangements, independent of worker scheduling; driver 80 passes
    inner_rng_path_for(MASTER_SEED, 3, config_int, b) to jrp_replicate of replicate b."""
    b = int(b)
    kind = int(cj.KIND["INNER"])

    def path(k, sub=0):
        k, sub = int(k), int(sub)
        if k < 0 or not 0 <= sub < INNER_SUB_STRIDE:
            raise ValueError("inner_rng_path: k >= 0 and 0 <= sub < %d required (k %d, sub %d)" % (INNER_SUB_STRIDE, k, sub))
        return rng_for(master, phase, config_int, kind, b, k * INNER_SUB_STRIDE + sub)
    path.prefix = (int(master), int(phase), int(config_int), kind, b)
    return path


def _none_if_undefined(x):
    try:
        x = float(x)
    except Exception:
        return None
    return x if np.isfinite(x) else None


def fit_cfg_for_sample(base_cfg, sample_label, u_dep=(None, None)):
    """The marginals_copulas.fit_pair configuration of one conditional sample (spec 4.4 and 4.5; design section 5): cond 'H' for S_H and
    'Q' for S_Q (the conditioning variable, truncated at its dependence threshold), u_dep_Q and u_dep_H the dependence thresholds (uQ,
    uH) of the SampleSet, None where undefined so that marginals_copulas truncates at the sample minimum. base_cfg a dict (alpha, q_T,
    min_exc_tail, min_n, multiplier, M_mult) or None; returns a new dict (base_cfg unchanged)."""
    if sample_label not in ("S_H", "S_Q"):
        raise ValueError("fit_cfg_for_sample: sample_label must be 'S_H' or 'S_Q', got %r" % (sample_label,))
    c = dict(base_cfg or {})
    c["cond"] = "H" if sample_label == "S_H" else "Q"
    uQ, uH = (tuple(u_dep) + (None, None))[:2] if u_dep is not None else (None, None)
    c["u_dep_Q"] = _none_if_undefined(uQ)
    c["u_dep_H"] = _none_if_undefined(uH)
    return c


def context_fit_pair(fit_pair_fn, base_cfg=None):
    """Wrap a marginals_copulas.fit_pair-like callable fit_pair_fn(sample, (mQ, mH), tau_null, cfg_dict, rng) as the JRPToolkit.fit_pair of
    this module with the per-sample context: every call gets fit_cfg_for_sample(base_cfg, sample_label, u_dep) and the marginal models as
    the tuple (mQ, mH). The run configuration that jrp passes (a RunConfig) is not forwarded; fit_pair_fn reads its own dict."""
    def fit_pair(sample, marginals, tau_null, cfg, rng, sample_label=None, u_dep=(None, None)):
        m = (marginals["Q"], marginals["H"]) if isinstance(marginals, dict) else marginals
        c = fit_cfg_for_sample(base_cfg, sample_label, u_dep) if sample_label is not None else dict(base_cfg or {})
        return fit_pair_fn(sample, m, tau_null, c, rng)
    fit_pair.context = True
    return fit_pair


def _declares_context(fn):
    """True when a fit_pair callable declares the keyword parameters sample_label and u_dep by name."""
    try:
        params = inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False
    return "sample_label" in params and "u_dep" in params


def _fit_pair_call(toolkit, arr, marginals, tau_null, cfg, rng, sample_label, smp):
    """toolkit.fit_pair on one conditional sample. With toolkit.fit_pair_context True (or None and a fit_pair that declares sample_label
    and u_dep) the call adds sample_label ('S_H' or 'S_Q') and u_dep = (uQ, uH) of the SampleSet, so that the conditioning variable is
    set per sample (spec 4.4, 4.5); otherwise the five-argument call of the toolkit contract. A fit that carries no copula (None, fitted
    False or no family) is returned as None (spec 4.5: no copula below n = 30)."""
    ctx = getattr(toolkit, "fit_pair_context", None)
    if ctx is None:
        ctx = _declares_context(toolkit.fit_pair)
    if ctx:
        f = toolkit.fit_pair(arr, marginals, tau_null, cfg, rng, sample_label=sample_label,
                             u_dep=(_none_if_undefined(getattr(smp, "uQ", None)), _none_if_undefined(getattr(smp, "uH", None))))
    else:
        f = toolkit.fit_pair(arr, marginals, tau_null, cfg, rng)
    return f if pair_fitted(f) else None


# ------------------------------------------------------------------------------------------------ the per-pair evaluation
def _pair_stats(mQ, mH, fits, samples, levels_qh, T_null, depth, record_years, n_wy, headline=False):
    """Every statistic of STATS_LEVEL for one mouth and pair as an array (3 samples, 6 levels), plus the sample and marginal rows.
    fits = {'S_H': fit or None, 'S_Q': fit or None}; samples a SampleSet; levels_qh {level: (q, h)} for the physical levels;
    T_null {level: array(3)} of T_AND,null per sample or None."""
    nl = len(LEVELS)
    A = {k: np.full((3, nl), np.nan) for k in STATS_LEVEL}
    S = {k: np.full(2, np.nan) for k in STATS_SAMPLE}
    M = {k: np.nan for k in STATS_MARGINAL}
    uQ, sQ, xQ, lQ = marginal_params(mQ)
    uH, sH, xH, lH = marginal_params(mH)
    M.update(uQ_p=marginal_p(mQ), uQ=uQ, sigma_Q=sQ, xi_Q=xQ, lambda_Q=lQ, uH_p=marginal_p(mH), uH=uH, sigma_H=sH, xi_H=xH, lambda_H=lH,
             dropped=0.0)
    lam = {"S_H": samples.lam_SH, "S_Q": samples.lam_SQ}
    for j, s in enumerate(("S_H", "S_Q")):
        f = fits.get(s)
        S["n_sample"][j] = pair_n(f) if f is not None else (samples.SH.shape[0] if s == "S_H" else samples.SQ.shape[0])
        S["lambda_s"][j] = lam[s]
        if f is None:
            S["family"][j] = FAMILY_CODE["none"]
            continue
        th = pair_theta(f)
        S["family"][j] = FAMILY_CODE.get(pair_family_name(f), FAMILY_CODE["none"])
        S["theta"][j] = th[0] if isinstance(th, tuple) else th
        S["theta2"][j] = th[1] if isinstance(th, tuple) else np.nan
        S["tau_sample"][j] = _num(cj._attr(f, ("tau", "tau_sample"), np.nan))
        S["admissible"][j] = pair_admissible(f)
        S["delta_aic"][j] = pair_delta_aic(f)
        S["gof_p"][j] = pair_gof_p(f)
        alt = pair_alt(f)
        if alt is not None:
            S["family_alt"][j] = FAMILY_CODE.get(pair_family_name(alt), FAMILY_CODE["none"])
            tha = pair_theta(alt)
            S["theta_alt"][j] = tha[0] if isinstance(tha, tuple) else tha
        else:
            S["family_alt"][j] = FAMILY_CODE["none"]
    # references need Q_win, month and the event months
    for li, lev in enumerate(LEVELS):
        if lev in HEADLINE_ONLY and not headline:
            continue
        per = {}
        for j, s in enumerate(("S_H", "S_Q")):
            f = fits.get(s)
            if f is None:
                continue
            if lev in LEVEL_U:
                u = LEVEL_U[lev]
                csl = copula_scale_level(f, u)
                q, h = csl["q"], csl["h"]
                p_and = csl["p_fitted"]
                A["p_and_fitted"][j, li] = p_and
                A["p_and_empirical"][j, li] = csl["p_empirical"]
                t_crit = csl["t"]
            else:
                if lev not in levels_qh:
                    continue
                q, h = levels_qh[lev]
                p_and = joint_survival(f, q, h)
                A["p_and_fitted"][j, li] = p_and
                vals = pair_values(f)
                if vals is None:                     # a marginals_copulas.PairFit stores no values: the SampleSet rows of the sample
                    vals = _sample_rows(samples, s)
                if vals is not None and vals.size:
                    A["p_and_empirical"][j, li] = float(np.mean((vals[:, 0] > q) & (vals[:, 1] > h)))
                t_crit = None
            T = t_and(lam[s], p_and)
            A["T_AND"][j, li] = T
            A["q_level"][j, li] = q
            A["h_level"][j, li] = h
            alt = pair_alt(f)
            if alt is not None:
                if lev in LEVEL_U:
                    pa = float(np.asarray(pair_survival(alt, LEVEL_U[lev], LEVEL_U[lev])).reshape(-1)[0])
                else:
                    pa = joint_survival(alt, q, h)
                A["T_AND_alt"][j, li] = t_and(lam[s], pa)
            TH, TQ = t_marginal(mH, h), t_marginal(mQ, q)
            A["T_H"][j, li], A["T_Q"][j, li] = TH, TQ
            tor, flag = t_or(TH, TQ, T, return_flag=True)
            A["T_OR"][j, li], A["or_flag"][j, li] = tor, float(flag)
            if depth.get("tk", True):
                try:
                    A["T_K"][j, li] = t_kendall(lam[s], f, q, h, t=t_crit)
                except Exception:
                    A["T_K"][j, li] = np.nan
            A["AEP"][j, li] = aep(T)
            A["P_L30"][j, li] = design_life_probability(T, DESIGN_LIFE_TABLE)
            # references: S_H by the spec definition, S_Q mirrored where H_win exists
            if s == "S_H" and np.isfinite(q) and np.isfinite(h):
                rp = reference_probabilities(samples.Q_win, samples.month, samples.sh_months, q)
                A["T_AND_ind"][j, li] = t_and_independent(lam[s], pair_F(f, "H"), h, rp["P_all"])
                A["T_AND_season"][j, li] = t_and_season(lam[s], pair_F(f, "H"), h, rp["P_mon"], rp["w_m"])
            elif s == "S_Q" and samples.H_win is not None and samples.sq_months is not None and np.isfinite(q) and np.isfinite(h):
                rp = reference_probabilities(samples.H_win, samples.month, samples.sq_months, h)
                A["T_AND_ind"][j, li] = t_and_independent(lam[s], pair_F(f, "Q"), q, rp["P_all"])
                A["T_AND_season"][j, li] = t_and_season(lam[s], pair_F(f, "Q"), q, rp["P_mon"], rp["w_m"])
            A["A_season"][j, li] = amplification(A["T_AND_season"][j, li], T)
            A["A_ind"][j, li] = amplification(A["T_AND_ind"][j, li], T)
            if T_null is not None and lev in T_null:
                A["T_AND_null"][j, li] = float(np.asarray(T_null[lev]).reshape(-1)[j])
                A["A_null"][j, li] = amplification(A["T_AND_null"][j, li], T)
            nev = _and_events(samples, q, h)
            A["n_and_events"][j, li] = nev
            A["NJ_rate_empirical"][j, li] = nev / float(n_wy) if _pos(n_wy) else np.nan
            A["extrapolation_flag"][j, li] = float(extrapolation_flag(T, record_years, nev))
            per[s] = (q, h, T)
        # combined row
        if "S_H" in per and "S_Q" in per:
            Tc = t_and_combined(per["S_H"][2], per["S_Q"][2])
            A["T_AND"][2, li] = Tc
            if np.isfinite(A["T_AND_alt"][0, li]) and np.isfinite(A["T_AND_alt"][1, li]):
                A["T_AND_alt"][2, li] = t_and_combined(A["T_AND_alt"][0, li], A["T_AND_alt"][1, li])
            if lev in LEVEL_U:                       # no single physical pair: marginal periods and T_OR stay undefined
                TH, TQ = np.nan, np.nan
            else:
                q, h = levels_qh[lev]
                A["q_level"][2, li], A["h_level"][2, li] = q, h
                TH, TQ = A["T_H"][0, li], A["T_Q"][0, li]
                A["T_H"][2, li], A["T_Q"][2, li] = TH, TQ
                tor, flag = t_or(TH, TQ, Tc, return_flag=True)
                A["T_OR"][2, li], A["or_flag"][2, li] = tor, float(flag)
            A["AEP"][2, li] = aep(Tc)
            A["P_L30"][2, li] = design_life_probability(Tc, DESIGN_LIFE_TABLE)
            A["T_AND_ind"][2, li] = A["T_AND_ind"][0, li]
            A["T_AND_season"][2, li] = A["T_AND_season"][0, li]
            A["A_season"][2, li] = amplification(A["T_AND_season"][2, li], Tc)
            A["A_ind"][2, li] = amplification(A["T_AND_ind"][2, li], Tc)
            if T_null is not None and lev in T_null:
                A["T_AND_null"][2, li] = float(np.asarray(T_null[lev]).reshape(-1)[2])
                A["A_null"][2, li] = amplification(A["T_AND_null"][2, li], Tc)
            nev = int(min(A["n_and_events"][0, li], A["n_and_events"][1, li])) if lev in LEVEL_U else int(A["n_and_events"][0, li])
            A["n_and_events"][2, li] = nev
            A["NJ_rate_empirical"][2, li] = nev / float(n_wy) if _pos(n_wy) else np.nan
            A["extrapolation_flag"][2, li] = float(extrapolation_flag(Tc, record_years, nev))
            A["p_and_fitted"][2, li] = 0.5 * (A["p_and_fitted"][0, li] + A["p_and_fitted"][1, li])
    return A, S, M


def _null_levels_from(levels_qh, headline):
    """The level specification of t_and_null from the physical pairs: physical levels as (q, h), copula-scale levels as ('u', u)."""
    spec = {}
    for lev in LEVELS:
        if lev in HEADLINE_ONLY and not headline:
            continue
        if lev in LEVEL_U:
            spec[lev] = ("u", LEVEL_U[lev])
        elif lev in levels_qh:
            spec[lev] = tuple(levels_qh[lev])
    return spec


# ------------------------------------------------------------------------------------------------ T_AND,null (spec 4.6)
def t_and_null(series, cfg, marginals, tau_null, rng_path, B=B_TNULL, *, levels, toolkit, pair="Q_TWLd", mouth=0,
               return_replicates=False, quiet=False):
    """Median T_AND over B = 199 N1 replicates (spec 4.6, D12): each replicate permutes the water years of H by the N1 derangement of
    the calendar (the same derangement for every mouth: the derangement draw is rng_path(b, 0), the fit draw rng_path(b, 1 + mouth)),
    rebuilds S_H and S_Q (toolkit.build_samples), keeps the marginal models fixed, reruns admissibility against the N1 tau null and
    reselects the family (toolkit.fit_pair), and evaluates T_AND at the same levels; no p-value is taken from it.

    series: Q and H of one mouth (arrays of days) with cal (n1_index(rng), ny) and month; or a SeriesView with the mouth column taken
    by the mouth index. levels: {level: (q, h)} for physical pairs or {level: ('u', u)} for copula-scale levels (see
    _null_levels_from). Returns {level: {'S_H': median, 'S_Q': median, 'combined': median, 'n_valid': array(3)}} and, when asked, the
    replicate array (B, n_levels, 3)."""
    t0 = time.time()
    Q = np.asarray(series.Q, float)
    H = np.asarray(series.H_of(pair) if hasattr(series, "H_of") else series.H, float)
    if Q.ndim == 2:
        Q, H = Q[:, mouth], H[:, mouth]
    cal = series.cal
    names = list(levels.keys())
    R = np.full((B, len(names), 3), np.nan)
    for b in range(B):
        g_idx = rng_path(b, 0)
        idx = cal.n1_index(g_idx)
        Hb = H[idx]
        g_fit = rng_path(b, 1 + mouth)
        smp = toolkit.build_samples(Q, Hb, cal, cfg, g_fit)
        fits = {}
        for s, arr, lam in (("S_H", smp.SH, smp.lam_SH), ("S_Q", smp.SQ, smp.lam_SQ)):
            if arr.shape[0] < MIN_SAMPLE:
                fits[s] = None
                continue
            tn = tau_null.get(s) if isinstance(tau_null, dict) else tau_null
            fits[s] = _fit_pair_call(toolkit, arr, marginals, tn, cfg, g_fit, s, smp)
        for li, lev in enumerate(names):
            spec = levels[lev]
            Ts = {}
            for j, s in enumerate(("S_H", "S_Q")):
                f = fits.get(s)
                if f is None:
                    continue
                lam_s = smp.lam_SH if s == "S_H" else smp.lam_SQ
                if isinstance(spec, tuple) and len(spec) == 2 and spec[0] == "u":
                    p = float(np.asarray(pair_survival(f, spec[1], spec[1])).reshape(-1)[0])
                else:
                    p = joint_survival(f, spec[0], spec[1])
                Ts[s] = t_and(lam_s, p)
                R[b, li, j] = Ts[s]
            if "S_H" in Ts and "S_Q" in Ts:
                R[b, li, 2] = t_and_combined(Ts["S_H"], Ts["S_Q"])
    out = {}
    with np.errstate(all="ignore"):
        for li, lev in enumerate(names):
            X = R[:, li, :]
            valid = np.isfinite(X) | np.isposinf(X)
            med = np.array([np.nanmedian(np.where(valid[:, j], X[:, j], np.nan)) if valid[:, j].any() else np.nan for j in range(3)])
            out[lev] = {"S_H": float(med[0]), "S_Q": float(med[1]), "combined": float(med[2]), "n_valid": valid.sum(axis=0)}
    if not quiet:
        log("t_and_null: pair %s mouth %d B %d levels %d valid replicates (S_H, S_Q) %s elapsed %.1f s" % (
            pair, mouth, B, len(names), str([int(out[n]["n_valid"][0]) for n in names]), time.time() - t0))
    if return_replicates:
        return out, R
    return out


# ------------------------------------------------------------------------------------------------ replicate chain (spec 4.6, K1)
def _rng_maker(rng):
    """(kind_name, sub) -> Generator from a callable rng, or deterministic children of a Generator (spawned in call order)."""
    if callable(rng):
        return rng
    cache = {}

    def make(kind, sub):
        key = (kind, int(sub))
        if key not in cache:
            cache[key] = rng.spawn(1)[0]
        return cache[key]
    return make


def jrp_replicate(series_b, cfg, tau_null, T_null_fixed, rng, *, toolkit, levels_obs=None, depth=None, mouths=None, keep_objects=False,
                  inner_rng_path=None, quiet=True):
    """One water-year bootstrap replicate of P3 for every mouth (spec 4.6; the observed run is the same chain on the unresampled series):
    marginal thresholds reselected and GPD refitted (toolkit.marginal_model for Q by intervals and H by runs declustering), samples
    rebuilt (toolkit.build_samples), family reselected and refitted against the fixed N1 tau null (toolkit.fit_pair), T_AND for both
    samples and combined, T_OR, AEP, design-life probability, T_K in replicates with depth['tk'] (lever p3_tk_b199), the references
    and A at every evaluation level, the (Q, S) pair with depth['qs'] (lever p3_qs_b199), the 10-year and 50-year levels and the inner
    N1 null of 99 at the headline mouths of depth['headline'].

    series_b: SeriesView (Q days x m, H {pair: days x m}, cal, month). cfg: attributes rp_pair ('Q_TWLd'), window ('W1'), q_decluster
    ('intervals'), r_H (3). tau_null: {pair: {'S_H': array (m, B_N1), 'S_Q': ...}} or None. T_null_fixed: {pair: {level: array (m, 3)}}
    (the observed medians of t_and_null) or None (A_null NaN). rng: a Generator (children spawned per mouth and kind) or a callable
    (kind, sub) -> Generator with kind in {'CV', 'TIEBREAK'} and sub = mouth x 4 + variable code (0 Q, 1 H) for CV draws. levels_obs:
    {pair: {level: array (m, 2) of (q, h)}} held fixed (bootstrap replicates) or None (derive from the replicate's marginals: observed run).
    inner_rng_path: the callable (k, sub) of the inner N1 null of this replicate, inner_rng_path_for(master, phase, config_int, b) with the
    bootstrap replicate index b (driver 80 passes one per replicate; a path without b would reuse the same 99 inner derangements in every
    replicate). toolkit.fit_pair receives sample_label and u_dep (the dependence thresholds of the SampleSet) when the toolkit declares the
    context (JRPToolkit.fit_pair_context, or context_fit_pair), so that the conditioning variable is H in S_H and Q in S_Q.

    Returns {stat: array} with STATS_LEVEL arrays (m, n_pairs, 3, 6), STATS_SAMPLE arrays (m, n_pairs, 2), STATS_MARGINAL arrays
    (m, n_pairs), 'levels_qh' (the pairs used), 'pairs' (the pair names), 'A_null_inner' (m, n_pairs, 3, 6) when an inner null ran, and
    'objects' (marginals, fits, samples per mouth and pair) when keep_objects."""
    t0 = time.time()
    depth = depth or depth_for(0)
    rp_pair = str(getattr(cfg, "rp_pair", "Q_TWLd") or "Q_TWLd")
    window = str(getattr(cfg, "window", "W1") or "W1")
    q_method = str(getattr(cfg, "q_decluster", "intervals") or "intervals")
    pairs = [rp_pair]
    if depth.get("qs", False) and isinstance(series_b.H, dict):
        for p in series_b.H:
            if p != rp_pair:
                pairs.append(p)
    Q = np.asarray(series_b.Q, float)
    m = Q.shape[1]
    if mouths is None:
        idx_m = np.arange(m)
    else:
        mk = np.asarray(mouths)
        idx_m = np.flatnonzero(mk) if mk.dtype == bool else mk.astype(np.int64).reshape(-1)   # boolean mask or index list
    n_wy = int(series_b.cal.ny)
    ry = RECORD_YEARS.get(window, n_wy)
    nl, npair = len(LEVELS), len(pairs)
    out = {k: np.full((m, npair, 3, nl), np.nan) for k in STATS_LEVEL}
    out.update({k: np.full((m, npair, 2), np.nan) for k in STATS_SAMPLE})
    out.update({k: np.full((m, npair), np.nan) for k in STATS_MARGINAL})
    out["levels_qh"] = {p: {lev: np.full((m, 2), np.nan) for lev in LEVEL_T} for p in pairs}
    out["pairs"] = pairs
    head = depth.get("headline")
    head = np.zeros(m, bool) if head is None else np.asarray(head, bool)
    if depth.get("inner", False) and head.any():
        out["A_null_inner"] = np.full((m, npair, 3, nl), np.nan)
    if keep_objects:
        out["objects"] = {}
    make = _rng_maker(rng)
    mQ_cache = {}                                    # the Q marginal of a mouth is shared by the pairs (same series, same CV draws)
    for pi, pair in enumerate(pairs):
        Hall = np.asarray(series_b.H_of(pair), float)
        for i in idx_m:
            Qi, Hi = Q[:, i], Hall[:, i]
            if not np.isfinite(Hi).any():
                out["dropped"][i, pi] = 1.0
                continue
            if i not in mQ_cache:
                mQ_cache[i] = toolkit.marginal_model(Qi, series_b.cal, q_method, make("CV", 4 * i + 0))
            mQ = mQ_cache[i]
            mH = toolkit.marginal_model(Hi, series_b.cal, "runs", make("CV", 4 * i + 1 + (2 if pi > 0 else 0)))
            marg = {"Q": mQ, "H": mH}
            g = make("TIEBREAK", 4 * i + 2)
            smp = toolkit.build_samples(Qi, Hi, series_b.cal, cfg, g)
            fits = {}
            for s, arr in (("S_H", smp.SH), ("S_Q", smp.SQ)):
                if arr.shape[0] < MIN_SAMPLE:
                    fits[s] = None
                    continue
                tn = None
                if tau_null is not None and pair in tau_null and tau_null[pair] is not None and s in tau_null[pair]:
                    tn = np.asarray(tau_null[pair][s])[i] if np.ndim(tau_null[pair][s]) == 2 else tau_null[pair][s]
                fits[s] = _fit_pair_call(toolkit, arr, marg, tn, cfg, g, s, smp)
            hl = bool(head[i])
            if levels_obs is not None and pair in levels_obs:
                lv = {lev: (float(levels_obs[pair][lev][i, 0]), float(levels_obs[pair][lev][i, 1])) for lev in levels_obs[pair]
                      if lev in LEVEL_T and np.all(np.isfinite(levels_obs[pair][lev][i]))}
                if hl:
                    for lev in HEADLINE_ONLY:
                        if lev not in lv:
                            lv[lev] = marginal_levels(mQ, mH, headline=True)[lev]
            else:
                lv = marginal_levels(mQ, mH, headline=hl)
            for lev, qh in lv.items():
                out["levels_qh"][pair][lev][i] = qh
            Tn = None
            if T_null_fixed is not None and pair in T_null_fixed:
                Tn = {lev: np.asarray(T_null_fixed[pair][lev])[i] for lev in T_null_fixed[pair]}
            A, S, M = _pair_stats(mQ, mH, fits, smp, lv, Tn, depth, ry, n_wy, headline=hl)
            for k in STATS_LEVEL:
                out[k][i, pi] = A[k]
            for k in STATS_SAMPLE:
                out[k][i, pi] = S[k]
            for k in STATS_MARGINAL:
                out[k][i, pi] = M[k]
            if depth.get("inner", False) and hl and inner_rng_path is not None:
                sv = SeriesView(Q=Qi, H=Hi, cal=series_b.cal, month=series_b.month)
                spec_lv = _null_levels_from(lv, hl)
                tn_i = {s: (np.asarray(tau_null[pair][s])[i] if tau_null and pair in tau_null and s in tau_null[pair] else None)
                        for s in ("S_H", "S_Q")}
                Ti = t_and_null(sv, cfg, marg, tn_i, inner_rng_path, B=N_INNER, levels=spec_lv, toolkit=toolkit, pair=pair,
                                mouth=int(i), quiet=True)
                for li, lev in enumerate(LEVELS):
                    if lev in Ti:
                        for j, s in enumerate(SAMPLES):
                            out["A_null_inner"][i, pi, j, li] = amplification(Ti[lev][s], out["T_AND"][i, pi, j, li])
            if keep_objects:
                out["objects"][(int(i), pair)] = dict(mQ=mQ, mH=mH, fits=fits, samples=smp)
    if not quiet:
        log("jrp_replicate: mouths %d pairs %s depth tk %s qs %s headline %d elapsed %.1f s" % (
            len(idx_m), pairs, depth.get("tk"), depth.get("qs"), int(head.sum()), time.time() - t0))
    return out


def apply_null_reference(result, T_null_fixed):
    """Fill T_AND_null and A_null of an observed jrp_replicate result from the t_and_null medians {pair: {level: array (m, 3)}}."""
    for pi, pair in enumerate(result["pairs"]):
        if pair not in T_null_fixed:
            continue
        for li, lev in enumerate(LEVELS):
            if lev not in T_null_fixed[pair]:
                continue
            Tn = np.asarray(T_null_fixed[pair][lev], float)
            for j in range(3):
                T = result["T_AND"][:, pi, j, li]
                result["T_AND_null"][:, pi, j, li] = Tn[:, j]
                with np.errstate(all="ignore"):
                    result["A_null"][:, pi, j, li] = np.where(np.isfinite(T) & (T > 0), Tn[:, j] / T, np.nan)
    return result


# ------------------------------------------------------------------------------------------------ nonstationary POT (spec 4.7)
def _fit_ns_scale(y, tc, ls0, xi0):
    """GPD with scale exp(s0 + s1 tc) and constant shape by Nelder-Mead from the stationary solution; returns (s0, s1, xi, nll)."""
    def nll(p):
        s0, s1, xi = p
        if xi < -0.95 or abs(s1) > 5.0:
            return 1e10
        ls = s0 + s1 * tc
        sig = np.exp(ls)
        z = 1.0 + xi * y / sig
        if np.any(z <= 0):
            return 1e10
        if abs(xi) < 1e-8:
            return float(np.sum(ls + y / sig))
        return float(np.sum(ls + (1.0 + 1.0 / xi) * np.log(z)))
    r = optimize.minimize(nll, [ls0, 0.0, xi0], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-9, maxiter=6000))
    r2 = optimize.minimize(nll, r.x, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=6000))
    best = r2 if r2.fun <= r.fun else r
    return float(best.x[0]), float(best.x[1]), float(best.x[2]), float(best.fun)


def nonstationary_pot(x, years, p_sel, rng, r_runs=3, n_perm=0, qr_method="lp"):
    """Nonstationary POT check of spec 4.7, run where the joint-count trend is field-significant and member-consistent: a threshold by
    linear quantile regression of x on the water year at the selected probability p_sel (u(y) = a + b (y - ybar)), runs-declustered
    cluster peaks (r_runs) above it, a GPD with scale log-linear in the year, sigma(y) = exp(s0 + s1 (y - ybar)), and constant shape,
    against the stationary fit (constant threshold at the same p, constant scale) by likelihood ratio with 2 degrees of freedom
    (threshold slope and scale slope). Each model is estimated as stated (M0: peaks above u0, GPD(sigma, xi); M1: peaks above u(y),
    GPD(sigma(y), xi)); the two are then compared on the same data: by GPD threshold stability each model implies, on the
    common threshold u_c(y) = max(u0, u(y)), a per-day cluster-peak probability P_M(y) = zeta_M S_M(u_c(y) - u_M(y)) and an excess density
    GPD(sigma_M(y) + xi_M (u_c(y) - u_M(y)), xi_M), with zeta_M the model's cluster rate per valid day; the log-likelihood of the
    cluster-peak process above u_c(y) (peak days: log P_M + log density of the excess; other days: log(1 - P_M)) is the same
    data for both models, and LR = 2 (ll_M1 - ll_M0) is referred to chi-square(2) (design section 9, the open definition of 4.7
    as applied; a censored comparison across two different thresholds is not valid and is not used). n_perm > 0 adds a water-year
    permutation p-value of the statistic (the regressor permuted at the year level, rng). qr_method 'lp' (exact HiGHS linear
    programme) or 'profile' (common_jrp.quantile_regression_line), the same for the observed and the permuted statistics and
    recorded in the output.

    Returns dict(applied, p_sel, u0, threshold_intercept, threshold_slope_per_decade, sigma0, xi0, sigma_centre, scale_slope_per_decade
    (log units), xi, lr_stat, lr_p, lr_p_perm, n_days, n_clusters_stationary, n_clusters_nonstationary, n_clusters_common, qr_method)."""
    x = np.asarray(x, float)
    yr = np.asarray(years, float)
    ok = np.isfinite(x) & np.isfinite(yr)
    n = int(ok.sum())
    out = dict(applied=False, p_sel=float(p_sel), n_days=n, r_runs=int(r_runs), qr_method=str(qr_method))
    if n < 400:
        out["reason"] = "fewer than 400 valid days"
        return out
    yc = yr - np.nanmean(yr[ok])
    xs = np.where(ok, x, np.nan)

    def _lr(yc_use):
        u0 = float(np.nanquantile(xs, p_sel))
        a, b = cj.quantile_regression_line(xs[ok], yc_use[ok], p_sel, method=qr_method)
        ut = a + b * yc_use
        pk0 = cj.runs_peaks_np(xs, u0, r_runs)
        pk1 = cj.runs_peaks_np(xs, ut, r_runs)
        k0, k1 = pk0.size, pk1.size
        if k0 < 10 or k1 < 10:
            return None
        y0 = xs[pk0] - u0
        y1 = xs[pk1] - ut[pk1]
        s0, xi0, nll0 = cj.gpd_fit_nm(y0)
        sc0, sc1, xi1, nll1 = _fit_ns_scale(y1, yc_use[pk1], np.log(s0), xi0)
        # common data: cluster peaks above u_c(y) = max(u0, u(y)); each model mapped onto u_c by threshold stability
        uc = np.maximum(u0, ut)
        pk = cj.runs_peaks_np(xs, uc, r_runs)
        k = pk.size
        if k < 10:
            return None
        e = xs[pk] - uc[pk]
        is_peak = np.zeros(xs.size, bool)
        is_peak[pk] = True
        other = ok & ~is_peak
        zeta0, zeta1 = k0 / n, k1 / n
        sig1 = np.exp(sc0 + sc1 * yc_use)
        with np.errstate(all="ignore"):
            d0 = uc - u0                                    # >= 0
            d1 = uc - ut                                    # >= 0
            P0 = zeta0 * np.where(d0 > 0, np.power(np.maximum(1.0 + xi0 * d0 / s0, 1e-300), -1.0 / xi0) if abs(xi0) > 1e-9 else np.exp(-d0 / s0), 1.0)
            P1 = zeta1 * np.where(d1 > 0, np.power(np.maximum(1.0 + xi1 * d1 / sig1, 1e-300), -1.0 / xi1) if abs(xi1) > 1e-9 else np.exp(-d1 / sig1), 1.0)
            P0 = np.clip(P0, 1e-300, 1 - 1e-12)
            P1 = np.clip(P1, 1e-300, 1 - 1e-12)
            g0 = cj.gpd_logpdf(e, np.maximum(s0 + xi0 * d0[pk], 1e-12), xi0)
            g1 = cj.gpd_logpdf(e, np.maximum(sig1[pk] + xi1 * d1[pk], 1e-12), xi1)
            ll0 = float(np.sum(np.log(P0[pk]) + g0) + np.sum(np.log1p(-P0[other])))
            ll1 = float(np.sum(np.log(P1[pk]) + g1) + np.sum(np.log1p(-P1[other])))
        if not (np.isfinite(ll0) and np.isfinite(ll1)):
            return None
        return dict(u0=u0, a=a, b=b, k0=k0, k1=k1, k=k, s0=s0, xi0=xi0, sc0=sc0, sc1=sc1, xi1=xi1, lr=2.0 * (ll1 - ll0))
    r = _lr(yc)
    if r is None:
        out["reason"] = "fewer than 10 cluster peaks"
        return out
    lr = float(r["lr"])
    out.update(applied=True, u0=r["u0"], threshold_intercept=r["a"], threshold_slope_per_decade=10.0 * r["b"], sigma0=r["s0"], xi0=r["xi0"],
               sigma_centre=float(np.exp(r["sc0"])), scale_slope_per_decade=10.0 * r["sc1"], xi=r["xi1"], lr_stat=lr,
               lr_p=float(stats.chi2.sf(max(lr, 0.0), 2)), lr_p_perm=np.nan, n_clusters_stationary=int(r["k0"]),
               n_clusters_nonstationary=int(r["k1"]), n_clusters_common=int(r["k"]))
    if n_perm > 0:
        ys = np.unique(yr[ok])
        cnt = 0
        used = 0
        for _ in range(int(n_perm)):
            perm = rng.permutation(ys.size)
            mp = dict(zip(ys, ys[perm]))
            yp = np.array([mp.get(v, np.nan) for v in yr]) - np.nanmean(yr[ok])
            rp = _lr(yp)
            if rp is None:
                continue
            used += 1
            cnt += rp["lr"] >= lr
        out["lr_p_perm"] = (1.0 + cnt) / (used + 1.0) if used else np.nan
        out["n_perm_used"] = used
    log("nonstationary_pot: n_days %d clusters %d and %d p_sel %.3f perm %d" % (n, r["k0"], r["k1"], p_sel, n_perm))
    return out
