"""inference.py  Nulls, local and field tests, pooling, sea contrasts, power study, count-based trends, RQ5 and the validation helpers
of this study (compound flood drivers at the river mouths of Türkiye): library module p2lib.inference.

Purpose
  The inference layer of the P2 code design v1 (review/p2_code_design_v1.md, section 4): the replicate indices of the nulls and the
  water-year bootstrap (Calendar), local p-values and excess ratios, block weights and pooled excess with its null test and bands,
  the Benjamini-Hochberg local rule, the field tests (BH global, replicate-level count test, Walker), the sea contrasts (Wald test on
  the joint water-year bootstrap, pairwise intervals, rotation permutation, n_eff), paired differences and the materiality rule, the
  power study (rank-order injection of dependence and detection shares), the count-based trend tools of 4.7 (quasi-Poisson and
  negative binomial slopes, shared water-year permutation, block bootstrap and Hamed and Rao Mann-Kendall, annual LMF, split test,
  moving windows, sea slope summaries, member agreement, H4b counts), RQ5 (Cohen's kappa, difference in differences), the lag physics
  block permutation of 4.2 and the validation helpers of 5.2 (episodes, hit rule, chance from random dates, Poisson binomial,
  episode-level Monte Carlo p).

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  4.3 (N1, N2, N3, N3b on water years; local p; excess ratios; pooled E with null test and bands; BH; field tests; sea contrasts;
  rotation permutation; n_eff; power study), 4.7 count-based parts (trend regressions with the shared permutation, block bootstrap
  Mann-Kendall, LMF trend, H4b, split test, moving windows, member agreement), RQ4 H4a and RQ5 H5a and H5b of section 1, the lag
  physics test of 4.2, the materiality rule of 4.8, the helpers of 5.2; decisions D12, D16; design sections 2.2, 2.5, 2.8, 4 and 9.
  Every public function names its spec section in its docstring.

Inputs
  Arrays only (days x mouths float64, replicate matrices B x mouths, annual count matrices mouths x years); nothing is read from disk.
  The module never opens the real series. Schedule D9: no function here is run on real data unless the driver was started with
  --paper1-submitted; the drivers hold the gate (runner.gate_real_data). D9 is met from 11 September 2026, the date the author
  reported the companion reconstruction submission (spec r7; record p2_config.D9).

Outputs
  Return values only. Log lines (timestamped, appended) go to logs/p2lib_inference.log through p2_config.logger; only the power study
  and the materiality rule log, and never a value of a real series (the log carries counts and flags only, in synthetic and real
  runs alike).

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  from p2lib import inference as I
  cal = I.Calendar(water_year, month, day); idx = cal.n1_index(rng); H_null = H[idx]
  p = I.local_p(T_obs, T_null); ft = I.field_tests(T_obs, T_null); band = I.pooled_excess_band(N_boot, null_mean, w, mask, N_obs)

Sources of copied code (sources never edited)
  code/75_p2_compute_trial.py v2 (11 September 2026): class Calendar (constructor, n1_index, n3_index, boot_index) and poisson_slopes,
  copied verbatim and extended (n2_index, n3b_index, split_halves, day_mask; the block layout of block_series is mirrored in
  _block_starts for the aligned tau of the power study); n3_index draws one shift per water year since the fix round (item F3),
  its verbatim single shift kept as per_year=False.
  <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction): bh_fdr copied verbatim; tie_term and mann_kendall
  (Hamed and Rao 1998 correction) copied with the pairwise index arrays built inside the function instead of at module level.

Conventions (design section 2)
  Series days x mouths; replicate matrices B x mouths with one draw per replicate shared by all mouths; NaN is a non-exceedance and
  travels through every index; ratios (E, LMF, A) are tested and banded on the natural log; 90 % bands, 95 % intervals for pairwise
  sea contrasts; mid-p for ties; p = [1 + count] / (B + 1); random draws come only from the Generator passed in (replicate-level
  seeding by the runner, design 2.5).

Open definitions applied here (design section 9), recorded in OPEN_DEFAULTS for the meta
  count test and Walker (mid-p in the replicate-level p, K_obs from the observed local p, inclusive ensemble comparisons of K and of the
  Walker minima primary, analytic Walker level at alpha_global as a check);
  bias-safe pooled E band (+0.5 offsets on the weighted sums, log scale, null mean fixed, bias reported and not subtracted);
  Wald contrasts (basis first sea minus each other sea, bootstrap covariance, chi-square with k - 1 degrees of freedom); rotation
  statistic (between-sea sum of squares of block statistics over the pooled within-sea variance); n_eff design-effect form;
  power injection (31-day day-of-year bins, mixed rank score, bisection on the mixing weight, detection by BH global, count test
  and pooled E at 0.05, G2 (a) as their conjunction); trend regression (quasi-Poisson point estimate, negative binomial check where
  the dispersion exceeds 1.5, shared water-year permutation); block bootstrap Mann-Kendall (moving blocks of 5 years since the
  fix round; the design's non-overlapping blocks of 2 to 5 years kept as an option); kappa classes (BH significant or not);
  difference in differences (terciles of log upland area, flag coefficient of Delta ~ flag + DOR, flag permuted within strata);
  E_interannual = median N3 / median N1.

Deviations from the design, stated here and in the task report
  1. Calendar.n3b_index: the design fixes a deterministic swap of the two halves of every calendar month, which yields a single
     index and no replicate ensemble; the deterministic swap is the default (random_groups=False). With random_groups=True each
     (water year, month) group is swapped independently with probability one half from the rng, the variant a B-replicate null needs.
  2. power_study and injection_reorder do not import p2lib.events (built in parallel): the per-replicate event chain is injected as
     the callable `chain(Q, H, cal, cfg, depth)`; when None, p2lib.events.mouth_chain is imported at call time. The achieved tau of
     injection_reorder is Kendall tau-b at l_c on 3-day block maxima of the permuted anomalies (scipy.stats.kendalltau), the same
     block layout as the events lag search; the PIT is not recomputed inside the bisection.
  3. h4b_counts counts exceedance days per water year by default; with r_runs given it counts runs-declustered clusters (numpy).
  4. episode_permutation_p draws, per replicate, one Bernoulli hit per episode at its chance probability (Monte Carlo under the
     per-episode chance), the reading applied to "episode-permutation p of the hit rate against chance".
  5. did_flag_permutation permutes, by default, the residuals of the reduced model Delta ~ 1 + DOR within the strata (Freedman and
     Lane 1983) and refits the full model with the observed design matrix, instead of permuting the flag labels with DOR fixed: DOR is
     0 at every unflagged mouth, so the literal flag permutation breaks the collinearity of the observed design and rejects about 40 %
     of the time under no effect (builder's check); the literal scheme stays available as scheme="flag".
  6. field_tests scores every replicate against the other B members of the (B + 1)-member ensemble that includes the observed field
     (replicate_p with T_obs, denominator B + 1) instead of against the other B - 1 replicates with denominator B: with tied counts
     the design formula leaves the observed field one more comparator than a replicate; the ensemble reading makes observed and
     replicate p exchangeable under the null. replicate_p without T_obs still gives the literal formula. Since the fix round (item F2)
     the two ensemble comparisons (K_b against K_obs, the Walker minima) use the inclusive forms of spec 4.3 (b) and design 4.3 (c)
     as the primary p_field_count and p_walker_ensemble; the mid-p forms of v1 are extra columns only.
  7. Calendar.n3_index draws one shift per water year, shared by all mouths (fix round, item F3); per_year=False gives the single
     shift of script 75. [Verification-fix round, 14 September 2026: since the blocking-item round the single shift (per_year=False)
     is the primary N3 of spec 4.3 and the per-water-year draw is the sensitivity S42; the parameter default is unchanged.]
  8. mann_kendall_block_bootstrap uses a moving-block bootstrap with 5-year blocks by default (fix round, item F6) instead of the
     design's non-overlapping blocks of 2 to 5 years chosen by the lag-1 rule; the older reading stays available.

Fix round after the independent test of v1 (11 September 2026, inference v2; v1 kept as
code/_prev/p2lib_inference_pre_testerfix_2026-09-11.py)
  F1 _get reads result objects that expose fields through __getitem__ (events.ReplicateResult): key, then attribute, then item
     access; power_study(chain=None) and its full-null verification read N_J per mouth. _chain_nj_tau reads the adjusted tau at the
     observed l_c from the tau_adj matrix when the chain returns one (the effect size of 4.3 is defined at l_c), else tau_adj_lc.
  F2 field_tests: primary p_field_count = [1 + #{b: K_b >= K_obs}] / (B + 1) (spec 4.3 b) and p_walker_ensemble =
     [1 + #{b: min_i p_b,i <= min_i p_obs,i}] / (B + 1) (design 4.3 c). The v1 mid-p forms are not valid tests (tester: Walker size
     0.080 and 0.075 at m = 16, B = 199, bound 0.062; 0.105 and 0.125 through the event chain at m = 20, B = 199, bound 0.096) and are
     kept as p_field_count_midp and p_walker_ensemble_midp. The randomised tie-break p = [#{>} + U (1 + #{=})] / (B + 1), U from the
     TIEBREAK stream (kind 11), is exactly valid; it is returned as p_field_count_rand and p_walker_ensemble_rand when a Generator is
     passed and becomes primary only with the author's approval. walker_analytic_applicable is False where the analytic level lies
     below the smallest reachable local p 1/(B + 1) (m >= 52 at B = 999, m >= 11 at B = 199), where the analytic check cannot reject.
  F3 Calendar.n3_index: one s per water year from the 62 integers of [-45, -15] and [15, 45], shared by all mouths (the spec wording
     allows it). The single shift of v1 left the null about 6 effective values (tester: size 0.0925 against a bound of 0.0698 with
     stationary H); the per-year draw is the tester's reference (size 0.073). N3 is still not exactly valid by construction, because
     the observed alignment (s = 0) lies outside the shift set while null members can lie close to one another; the author is to
     confirm the N3 definition, and the seasonal-phase bias (tester: E_storm 1.045 and rejection 0.155 under independence with
     in-phase seasonal cycles) is to be measured in bench 82 before any storm-scale wording.
  F4 materiality, kind share: "more than 10 percentage points" is tested as |share_s - share_p| > 0.10 + 1e-9.
  F5 injection_reorder: source days are ordered by the same tie-broken rank of aQ (and the same secondary key) as the score, so
     mixing 0 is the identity also for tied PIT anomalies (v1 moved about 52 % of the days).
  F6 mann_kendall_block_bootstrap: moving-block bootstrap with 5-year blocks by default; the design's rule (non-overlapping blocks of
     2 to 5 years) chose 2-year blocks in 83 % of series and had size 0.1025 at Gaussian AR(1) 0.4 (tester); the measured sizes of both
     checks are in OPEN_DEFAULTS["mann_kendall_block_bootstrap"] for the meta. Calibrated on 12 September 2026 (item B5 below), which
     confirmed the choice and replaced the validity claim in the test by the measured sizes.
  F7 N3b: the conservative behaviour of the random-group variant and the variant used are recorded (OPEN_DEFAULTS["n3b"],
     null_variants_meta); the author chooses the variant.
  F8 pooled_excess_inner gives the interval for headline pooled E and E_storm; it does not contain the fixed-null band when the
     bootstrap and the inner null share resampled years (tester: containment in 0 of 400 worlds), so the design sentence that it does
     is not relied on.

Blocking-item round (12 September 2026; previous version code/_prev/p2lib_inference_pre_blockingfix_2026-09-12.py)
  B5 mann_kendall_block_bootstrap: the estimator is unchanged (moving blocks of MK_BLOCK_LEN_DEFAULT = 5 years) and the failing
     size check of test_inference.py is closed by a Monte Carlo calibration, not by widening a tolerance in silence. Seed 20260912,
     W = 2000 worlds, B = 199, 18 estimators (moving blocks of 2 to 12 years, the stationary bootstrap of Politis and Romano with
     mean lengths 3 to 12, non-overlapping blocks, the design rule, the Kunsch n^(1/3) length, Hamed and Rao and the raw test),
     5 data-generating cases, 43 and 26 water years: no estimator of the family is nominal at Gaussian AR(1) 0.4, the 5-year moving
     block is at or near the best at both record lengths, and the stationary bootstrap is worse. The bound in the test is therefore
     replaced by the calibrated sizes, which are listed in OPEN_DEFAULTS["mann_kendall_block_bootstrap"] and travel into every meta.
     Report: review/p2_mann_kendall_calibration_v1.md with review/p2_mann_kendall_calibration_v1.csv.
  B2 The N3 reading is no longer a module switch: runner.RunConfig.n3_variant decides per configuration and Calendar.n3_index is
     called with per_year=False for the spec 4.3 primary and per_year=True for the sensitivity S42. The parameter default of
     n3_index is unchanged (True) so the provenance check against script 75 keeps its meaning; no caller relies on it.

Verification-fix round (14 September 2026; previous version code/_prev/p2lib_inference_pre_verifyfix_2026-09-14.py). Text only, no
function changed: the docstring of Calendar.n3_index names the single shift (per_year=False) as the primary N3 of spec 4.3 and the
per-water-year draw as the sensitivity S42; OPEN_DEFAULTS["mann_kendall_block_bootstrap"] marks the fix-round sizes as superseded and
adds calibration v2 (the Wilks (1997) adaptive length and the paired differences).

Records round (14 September 2026; previous version code/_prev/p2lib_inference_pre_r8records_2026-09-14.py). Text only, no function
changed: OPEN_DEFAULTS["n3"], which every meta carries as N3_note, now states the reading applied since B2 (one shift per replicate
primary, one per water year as S42) instead of describing the per-water-year draw as the implementation; the Outputs paragraph no
longer reads as if D9 blocked the run. Items 7 and F3 above keep the wording of their round.

Created 11 September 2026 (P2 code build, module inference v1); revised the same day (fix round, inference v2).
"""
import os
import sys

_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402

import math  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

__version__ = "inference v2 (11 September 2026, fix round after the independent test)"
SPEC = "design_spec_paper2_2026-09-11_r6.md"
DESIGN = "review/p2_code_design_v1.md, section 4"
MASTER_SEED = 20260911
LOGFILE = C.LOGS + "/p2lib_inference.log"

# ------------------------------------------------------------------------------------------------ constants (design section 2)
LAG_LO, LAG_HI = -3, 10                              # 3.6, 4.1
ALPHA_FDR, ALPHA_LOCAL, ALPHA_GLOBAL = 0.10, 0.05, 0.05   # 4.3, D12
BAND_LEVEL, CI_LEVEL = 0.90, 0.95                    # 4.2, 4.3, D12
N2_BLOCK_YEARS = {"W1": 11, "W2": 9}                 # 4.3
N3_SHIFTS = np.r_[np.arange(-45, -14), np.arange(15, 46)]   # 4.3: integers of [-45, -15] and [15, 45]
MATERIALITY = {"ratio": 0.20, "tau": 0.05, "share": 0.10}   # 4.8, D12, design 2.8
POWER_TARGETS = (0.05, 0.10, 0.15)                   # 4.3
KIND = {"OBS": 0, "N1": 1, "N2": 2, "N3": 3, "N3b": 4, "BOOT": 5, "INNER": 6, "INJECT": 7, "CV": 8, "CVM": 9, "PERM": 10,
        "TIEBREAK": 11}                              # design 2.5
SEA_ABBREV = {"Black Sea": "BS", "Aegean": "AE", "Mediterranean": "MED", "Marmara": "MAR"}
CONTRAST_SEAS = ("Black Sea", "Aegean", "Mediterranean")
EARTH_DIAMETER_KM = C.EARTH_DIAMETER_KM              # haversine of scripts 67 and 68
INJECT_BIN_DAYS = 31                                 # 4.3 power study: non-overlapping day-of-year bins
NB_DISPERSION_CHECK = 1.5                            # 4.7: negative binomial check where the dispersion exceeds 1.5
MK_BLOCK_RANGE = (2, 5)                              # 4.7: block lengths tried by the design's rule (option since the fix round)
MK_BLOCK_LEN_DEFAULT = 5                             # 4.7, fix round F6: moving blocks of 5 years
MK_SCHEMES = ("moving", "nonoverlapping")            # 4.7: block bootstrap schemes, moving the default since the fix round
SHARE_TOL = 1e-9                                     # 4.8, fix round F4: more than 10 percentage points without a float boundary error

OPEN_DEFAULTS = {
    "count_test_walker": "mid-p in the replicate-level p with every member of the (B + 1)-member ensemble scored against the other B "
                         "members (denominator B + 1, exchangeable with the observed local p under the null), K_obs from the observed "
                         "local p; primary p_field_count = [1 + #{b: K_b >= K_obs}] / (B + 1) (spec 4.3 b) and primary Walker ensemble "
                         "p = [1 + #{b: min_i p_b,i <= min_i p_obs,i}] / (B + 1) (design 4.3 c), both valid and conservative (tester: "
                         "Walker size 0.000 at m = 16, count test 0.0067 at m = 10 and B = 999; the Walker p stays above about m / (B + "
                         "1), 0.059 nationally, when the observed field holds the top rank at one mouth only); the v1 mid-p comparisons "
                         "kept as extra columns p_field_count_midp and p_walker_ensemble_midp (not valid: Walker size 0.080 and 0.075 "
                         "at m = 16, B = 199, bound 0.062); the randomised tie-break forms p_field_count_rand and "
                         "p_walker_ensemble_rand, [#{>} + U (1 + #{=})] / (B + 1) with (U0, U1) = rng.random(2) from the TIEBREAK "
                         "stream (kind 11), exactly valid (tester sizes 0.045 to 0.056), computed when a Generator is passed and "
                         "primary only after the author's approval; analytic Walker level 1 - (1 - alpha_global)^(1/m) as a check (4.3)",
    "walker_analytic": "the analytic Walker check rejects when min_i p_obs,i <= 1 - (1 - alpha_global)^(1/m); it can reject only where "
                       "that level reaches the smallest reachable local p 1/(B + 1), which fails for m >= 52 at B = 999 (national set "
                       "A, 59 mouths) and for m >= 11 at the screening B = 199; field_tests returns walker_analytic_applicable, False "
                       "there, where walker_analytic_reject is always False (4.3)",
    "pooled_E_band": "+0.5 offsets on the weighted sums, percentile interval on log E, null mean fixed at its observed value, bootstrap "
                     "bias of log E reported and not subtracted; inner null of 99 only for headline national and per-sea pooled E and "
                     "E_storm, and the inner band (pooled_excess_inner) is the interval used for those headline numbers; the inner band "
                     "does not contain the fixed-null band when the bootstrap and the inner null share resampled years (tester: inner "
                     "log-width 0.18 against 0.35, containment in 0 of 400 worlds, coverage 0.868 inner and 0.993 fixed), so the design "
                     "sentence that it does is not relied on (4.3)",
    "wald_contrasts": "basis (first sea minus each other sea), bootstrap covariance, chi-square with k - 1 degrees of freedom; the statistic "
                      "is basis-invariant (4.3)",
    "rotation_statistic": "between-sea sum of squares of block statistics divided by the pooled within-sea variance; blocks in coastline "
                          "order, labels cyclically shifted; exact enumeration when nb - 1 <= B (4.3)",
    "n_eff": "n / (1 + (n - 1) rbar), rbar the mean pairwise correlation of the mouth statistics across bootstrap replicates (4.3)",
    "power_injection": "non-overlapping 31-day day-of-year bins pooled across years, reorder by the rank of m rank(aH at t - l_c) + (1 "
                       "- m) rank(aQ) with random tie-breaks, source days in the descending tie-broken rank of aQ with the same "
                       "secondary key (identity at m = 0, also for tied PIT anomalies; fix round), the same day permutation applied to "
                       "Q, m by bisection; achieved tau = the chain's adjusted tau at the observed l_c (tau_adj matrix; tau_adj_lc only "
                       "when the chain returns no matrix; the injection's own tau where the chain gives NaN); detection by BH global at "
                       "0.10, count test p_field_count < 0.05 and pooled E null p < 0.05 from the observed N1 ensemble, G2 (a) their "
                       "conjunction; full N1 nulls on n_full injections as verification (4.3, 4.9)",
    "trend_regression": "quasi-Poisson (Poisson IRLS) slope per decade on the centred water year as the point estimate, negative binomial "
                        "slope as a check where the Pearson dispersion exceeds 1.5, significance from the shared water-year permutation, "
                        "field significance through field_tests on |slope| (4.7)",
    "mann_kendall_block_bootstrap": "moving-block bootstrap with 5-year blocks (B = 999; ceil(n / 5) block starts drawn uniformly from "
                                    "0 to n - 5 in every replicate), two-sided p on |S|; the design's non-overlapping blocks with the "
                                    "smallest length of 2 to 5 years without significant lag-1 autocorrelation of block means stay "
                                    "available (block_len='design_rule', scheme='nonoverlapping') and the rule's length is reported as "
                                    "block_len_rule; Hamed and Rao 1998 as the further check. Measured sizes at 0.05 (synthetic "
                                    "fix-round calibration, B = 199, 43-year series, 2000 per case, SE 0.005) for iid Gaussian, "
                                    "Gaussian AR(1) 0.2, Gaussian AR(1) 0.4 and Poisson counts with an AR(1) 0.4 log intensity (SUPERSEDED by "
                                    "the calibration below, kept as the record of 11 September 2026): moving "
                                    "5-year blocks 0.0515, 0.0650, 0.0760, 0.0595; design rule (non-overlapping) 0.0485, 0.0795, "
                                    "0.1120, 0.0880; Hamed and Rao 0.0515, 0.0955, 0.1325, 0.1105. Moving blocks of 3 to 8 years at "
                                    "Gaussian AR(1) 0.4 (1200 series, SE 0.006): 0.075 to 0.090 for 43 years (5 years 0.0767), 0.085 to "
                                    "0.109 for 26 years (5 years 0.0875); no length reaches the nominal size under strong "
                                    "autocorrelation and 5 years is near the best at both window lengths, so both checks remain "
                                    "anti-conservative there and are used as checks only, beside the permutation inference (4.7). "
                                    "CALIBRATION of 12 September 2026 (item B5, review/p2_mann_kendall_calibration_v1.md with the "
                                    "180 measurements in the csv beside it; seed 20260912, W = 2000 worlds, SE 0.0049, B = 199, 18 "
                                    "estimators, 5 cases, 43 and 26 water years). Sizes of this default at 43 water years: iid "
                                    "Gaussian 0.0590, Gaussian AR(1) 0.2 0.0640, Gaussian AR(1) 0.4 0.0745, Gaussian AR(1) 0.6 "
                                    "0.1070, Poisson counts with an AR(1) 0.4 log intensity 0.0735; at 26 water years 0.0495, "
                                    "0.0735, 0.0990, 0.1460, 0.0685. At Gaussian AR(1) 0.4 no estimator of the family is nominal: "
                                    "the smallest sizes are 0.0720 (moving blocks of 6 years) at 43 years and 0.0915 "
                                    "(non-overlapping blocks of 5 years) at 26, the stationary bootstrap of Politis and Romano "
                                    "reaches only 0.0790 and 0.1025, the design rule 0.1070 and 0.1135, Hamed and Rao 0.1270 and "
                                    "0.1530 and the raw test 0.1770 and 0.1775. The 5-year moving block is therefore kept as the "
                                    "best available reading, and the property recorded for mk_block_p is that the check is liberal "
                                    "under strong autocorrelation, by about 0.025 at AR(1) 0.4 and about 0.06 at AR(1) 0.6 for 43 "
                                    "water years; the primary trend inference stays the shared water-year permutation of 4.3. "
                                    "CALIBRATION v2 of 14 September 2026 (verification-fix round, "
                                    "review/p2_mann_kendall_calibration_v2.md and its csv; the worlds of v1 regenerated, the 30 "
                                    "repeated v1 sizes reproduced exactly): the Wilks (1997) adaptive moving-block length L = (n - L "
                                    "+ 1)^((2/3)(1 - n'/n)), n' = n (1 - r1) / (1 + r1), nearest integer, has sizes 0.0450, 0.0620, "
                                    "0.0815, 0.1085 and 0.0825 at 43 water years (iid, AR(1) 0.2, 0.4, 0.6, Poisson counts) and "
                                    "0.0325, 0.0715, 0.0940, 0.1425 and 0.0680 at 26; paired against this default on the same worlds "
                                    "at Gaussian AR(1) 0.4 the default is lower by 0.0070 (SE 0.0039) at 43 water years and higher by "
                                    "0.0050 (SE 0.0052) at 26, so the Wilks length is not better and the default stands; the default "
                                    "is lower than the design rule by 0.0325 (SE 0.0046) at 43 water years, the paired difference the "
                                    "test asserts",
    "kappa": "two classes (BH significant or not) per member; interval from the bootstrap replicates with the local p recomputed against "
             "the fixed observed null (RQ5)",
    "did": "strata = terciles of log upland area among the paired mouths; statistic = flag coefficient of the least-squares fit Delta ~ "
           "1 + flag + DOR; Freedman and Lane residual permutation within strata (the reduced model Delta ~ 1 + DOR; the observed design "
           "matrix kept, so the flag and DOR collinearity is preserved under the null); one-sided lower-tail p (H5b direction) with the "
           "two-sided p beside it (RQ5)",
    "E_interannual": "median over N3 replicates divided by median over N1 replicates, per mouth (4.3)",
    "split_test": "first floor(ny / 2) against the remaining water years (21 and 22 in W1), difference of half means, whole water years "
                  "permuted between halves, two-sided p (4.7)",
    "h4b_counts": "exceedance days per water year above each series' own u_H(0.95) (runs-declustered clusters with r_runs) (4.7)",
    "episode_p": "per replicate one Bernoulli hit per episode at its chance probability; p = [1 + #{rate_b >= rate_obs}] / (B + 1) (5.2)",
    "n3": "shift s drawn uniformly from the 62 integers of [-45, -15] and [15, 45], shared by all mouths, H shifted circularly within "
          "each water year. Reading applied in the runs (blocking item B2 of 12 September 2026, spec r8 pre-run decision 1): the "
          "primary N3 draws one s per replicate for all water years, the spec 4.3 sentence (runner.RunConfig.n3_variant "
          "'per_replicate', Calendar.n3_index per_year=False, the single shift of v1 and script 75), so E_storm and H1s rest on it; "
          "one s per water year (per_year=True, the draw of fix round item F3 and the parameter default of n3_index) runs only as the "
          "sensitivity configuration S42. Measured sizes with stationary H (tester): 0.0925 for one shift per replicate against a "
          "bound of 0.0698 (about 6 effective null values) and 0.073 for one shift per water year; neither is exactly valid by "
          "construction, because s = 0 lies outside the shift set while null members can lie close to one another; with in-phase "
          "seasonal cycles E_storm is above 1 under independence (tester: 1.045, rejection 0.155 for the per-water-year draw), and "
          "bench 82 is to measure the seasonal-phase bias before any storm-scale wording (4.3). Text revised 14 September 2026 "
          "(records round; previous version code/_prev/p2lib_inference_pre_r8records_2026-09-14.py), values unchanged",
    "n3b": "deterministic half swap by default (design; a single index, no ensemble); random_groups=True swaps each (water year, month) "
           "group with probability one half, the variant a B-replicate null needs; the random-group variant is conservative under "
           "independence (tester, world with stationary H: mean E 0.978, size 0.0265), because swapping month halves splits storms at "
           "the swap boundaries; the author chooses the variant, and the variant used goes into the meta through null_variants_meta "
           "(4.3)",
    "materiality_share": "the BH-significant share is material when |share_s - share_p| > 0.10 + 1e-9, i.e. more than 10 percentage "
                         "points without a float boundary error (equivalent to 10 |k_s - k_p| > m for shares k / m at every scope size "
                         "of the paper) (4.8)"
}

_LOG = None


def log(msg):
    """Timestamped line appended to logs/p2lib_inference.log (created on first use; design 2.10)."""
    global _LOG
    if _LOG is None:
        _LOG = C.logger(LOGFILE)
    _LOG(msg)


def _finite(a):
    a = np.asarray(a, np.float64)
    return a[np.isfinite(a)]


def _percentiles(x, level):
    """(lo, hi) percentiles of the finite values of x at the central `level`; (nan, nan) when empty."""
    x = _finite(x)
    if x.size == 0:
        return np.nan, np.nan
    q = (1.0 - level) / 2.0
    return float(np.percentile(x, 100 * q)), float(np.percentile(x, 100 * (1 - q)))


# ================================================================================================ Calendar and replicate indices
CUM_LEAP = np.array([0, 31, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335], np.int64)


class Calendar:
    """Window calendar (design 2.2): water years from 1 September, day of the water year, leap-calendar day-of-year index
    (29 February = 59). Copied from code/75_p2_compute_trial.py v2 (constructor, n1_index, n3_index, boot_index) and extended with
    n2_index, n3b_index, split_halves and day_mask. The index methods draw one index per replicate shared by all mouths (4.3, D16):
    H_null = H[idx] applies the same index to every column.

    Attributes: wy, month, day (per day), nd, years, ny, yi (0 to ny - 1 per day), didx (0 to 365), start and length per water year,
    pos (day of the water year), lut (ny x 366, day index or -1)."""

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

    # ---------------------------------------------------------------- helpers
    @staticmethod
    def _derangement(rng, n):
        """Random permutation of range(n) without a fixed point (n >= 2; n = 1 returns [0], which cannot be deranged)."""
        if n < 2:
            return np.arange(n)
        while True:
            perm = rng.permutation(n)
            if not np.any(perm == np.arange(n)):
                return perm

    def _index_from_year_perm(self, perm):
        """Day index of a water-year permutation: day t takes the day with the same day-of-year index in year perm[yi[t]];
        29 February copied from 28 February where the source year lacks it; a source 29 February without a target is unused (dropped)."""
        src = perm[self.yi]
        idx = self.lut[src, self.didx]
        miss = idx < 0
        if miss.any():
            idx[miss] = self.lut[src[miss], 58]
        return idx

    def day_mask(self, year_mask):
        """Boolean day mask of the water years flagged in year_mask (length ny)."""
        return np.asarray(year_mask, bool)[self.yi]

    # ---------------------------------------------------------------- nulls and bootstrap (4.3, D16)
    def n1_index(self, rng):
        """N1 (spec 4.3, primary, seasonal): random derangement of the water years of H; 29 February copied from 28 February where the
        source lacks it, a source 29 February without a target is dropped. Keeps the seasonal cycle, within-year persistence and spatial
        dependence; removes storm-scale and interannual co-variation. B = 999. Copied from script 75."""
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

    def n2_index(self, rng, block_years=11):
        """N2 (spec 4.3, sensitivity): derangements within consecutive blocks of block_years water years (11 in W1, 9 in W2); the last
        block takes the remainder and a one-year remainder merges into the previous block (43 = 11 + 11 + 11 + 10; 26 = 9 + 9 + 8).
        Returns the day index (29 February handled as in N1)."""
        block_years = int(block_years)
        sizes = self.n2_block_sizes(self.ny, block_years)
        perm = np.arange(self.ny)
        a = 0
        for s in sizes:
            perm[a:a + s] = a + self._derangement(rng, s)
            a += s
        return self._index_from_year_perm(perm)

    @staticmethod
    def n2_block_sizes(ny, block_years):
        """Block sizes of N2: full blocks, the remainder as the last block, a one-year remainder merged into the previous block."""
        if ny <= block_years:
            return [ny]
        n_full = ny // block_years
        sizes = [block_years] * n_full
        rem = ny - n_full * block_years
        if rem == 1:
            sizes[-1] += 1
        elif rem > 1:
            sizes.append(rem)
        return sizes

    def n3_index(self, rng, per_year=True):
        """N3 (spec 4.3, storm scale): H shifted circularly within each water year by a shift s drawn uniformly from the 62 integers of
        [-45, -15] and [15, 45], shared by all mouths (day t takes the day at position pos - s of its year). B = 999. Two draws:
          per_year=False: ONE shift s for all water years of the replicate, the spec 4.3 reading and the PRIMARY N3 of every run
            since the blocking-item round (runner.RunConfig.n3_variant 'per_replicate'); copied verbatim from script 75, returns
            (index, s) with s an int. Measured size with stationary H 0.0925 against a bound of 0.0698 (about 6 effective null
            values); E_storm and H1s rest on this draw.
          per_year=True: one shift per water year (rng.choice(N3_SHIFTS, ny)), the draw of fix round item F3 and now only the
            sensitivity configuration S42 (n3_variant 'per_water_year'); returns (index, s) with s the ny shifts (int64). Measured
            size 0.073.
        The parameter default stays True so that the provenance check against script 75 keeps its meaning; every caller of the
        library (runner.null_index, the p2_inner task) passes per_year explicitly from the configuration. Docstring revised 14
        September 2026 (verification-fix round; previous version code/_prev/p2lib_inference_pre_verifyfix_2026-09-14.py): the text of
        the fix round described the per-water-year draw as the reading."""
        if per_year:
            s = np.asarray(rng.choice(N3_SHIFTS, self.ny), np.int64)
            return self.start[self.yi] + np.mod(self.pos - s[self.yi], self.length[self.yi]), s
        s = int(rng.choice(np.r_[np.arange(-45, -14), np.arange(15, 46)]))
        return self.start[self.yi] + np.mod(self.pos - s, self.length[self.yi]), s

    def n3b_index(self, rng=None, random_groups=False):
        """N3b (spec 4.3, sensitivity): within every calendar month of each water year the two halves are swapped, the sequence becoming
        days 16 to month end followed by days 1 to 15 (seasonal alignment kept to about 15 d). Deterministic by design (design section 9);
        with random_groups=True each (water year, month) group is swapped independently with probability one half from rng, the variant a
        B-replicate ensemble needs (deviation 1 of the module docstring). Returns the day index."""
        idx = np.arange(self.nd)
        key = self.yi * 13 + self.month
        starts = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
        ends = np.r_[starts[1:], self.nd]
        if random_groups:
            if rng is None:
                raise ValueError("random_groups=True needs a Generator")
            swap = rng.random(starts.size) < 0.5
        else:
            swap = np.ones(starts.size, bool)
        for g, (s, e) in enumerate(zip(starts, ends)):
            if not swap[g]:
                continue
            d = self.day[s:e]
            days = np.arange(s, e)
            idx[s:e] = np.r_[days[d >= 16], days[d <= 15]]
        return idx

    def boot_index(self, rng):
        """Water-year bootstrap (spec 4.2, 4.3): ny water years drawn with replacement and concatenated; the same year draw applies to
        every mouth (joint bootstrap, H2) and to both series. Returns (day index, drawn years). B = 1,000. Copied from script 75."""
        ys = rng.integers(0, self.ny, self.ny)
        return np.concatenate([np.arange(self.start[y], self.start[y] + self.length[y]) for y in ys]), ys

    def split_halves(self):
        """Spec 4.7 split test: year masks (length ny) of the first floor(ny / 2) and the remaining water years (21 and 22 in W1)."""
        n1 = self.ny // 2
        first = np.zeros(self.ny, bool)
        first[:n1] = True
        return first, ~first


def counts_per_year(day_index, cal, weights=None):
    """Counts (or weighted sums) per water year of the days in day_index (int array of day positions of the window); helper of the
    annual counts of 4.7 and Figure 4 (design 2.2)."""
    day_index = np.asarray(day_index, np.int64)
    return np.bincount(cal.yi[day_index], weights=weights, minlength=cal.ny).astype(np.float64)


def null_variants_meta(n3_per_year=True, n3b_random_groups=False):
    """Record of the null variants used by a run, for the meta (spec 4.3; fix round items F3 and F7): the N3 shift draw (one s per
    water year shared by all mouths, or the single shift of script 75) and the N3b variant (deterministic half swap, or random
    groups), each with the measured behaviour noted in OPEN_DEFAULTS. Returns a dict of strings."""
    return {"N3": ("one shift per water year shared by all mouths (Calendar.n3_index, per_year=True)" if n3_per_year else
                   "one shift per replicate for all water years (script 75; Calendar.n3_index, per_year=False)"),
            "N3b": ("random groups: each (water year, month) group swapped with probability one half (random_groups=True)"
                    if n3b_random_groups else
                    "deterministic half swap of every calendar month (random_groups=False; a single index, no ensemble)"),
            "N3_note": OPEN_DEFAULTS["n3"], "N3b_note": OPEN_DEFAULTS["n3b"]}


# ================================================================================================ local tests and excess (4.3)
def _column_p(T_ref_sorted, values):
    """Right and left insertion points of values in a sorted finite reference column and its size (counts of greater and equal)."""
    B = T_ref_sorted.size
    r = np.searchsorted(T_ref_sorted, values, side="right")
    left = np.searchsorted(T_ref_sorted, values, side="left")
    return r, left, B


def local_p(T_obs, T_null):
    """Local p (spec 4.3): p = [1 + #{b: T_b > T_obs} + 0.5 #{b: T_b = T_obs}] / (B + 1), mid-p for ties, per mouth. T = N_J(0.95)
    primary; adjusted tau, chi(0.95), LMF, tau_SH and tau_SQ secondary. NaN replicates of a mouth are left out of B; a NaN T_obs gives NaN."""
    T_obs = np.atleast_1d(np.asarray(T_obs, np.float64))
    T_null = np.asarray(T_null, np.float64)
    if T_null.ndim == 1:
        T_null = T_null[:, None]
    m = T_obs.size
    assert T_null.shape[1] == m, (T_null.shape, m)
    p = np.full(m, np.nan)
    for i in range(m):
        col = _finite(T_null[:, i])
        if col.size == 0 or not np.isfinite(T_obs[i]):
            continue
        s = np.sort(col)
        r, left, B = _column_p(s, T_obs[i])
        p[i] = (1.0 + (B - r) + 0.5 * (r - left)) / (B + 1.0)
    return p


def replicate_p(T_null, T_obs=None):
    """Replicate-level p of the count test (spec 4.3 b) for every replicate and mouth (B x m). With T_obs given (the ensemble
    reading applied in field_tests, deviation 6 of the module docstring) every replicate is scored against the other B members of the
    (B + 1)-member ensemble {observed, replicates}: p_b,i = [1 + #{members != b: T > T_b,i} + 0.5 #{members != b: T = T_b,i}] / (B + 1),
    the same scale as local_p for the observed field, so observed and replicate p are exchangeable under the null. Without T_obs the
    literal design formula: comparators the other B - 1 replicates, denominator B. NaN where the replicate value is NaN."""
    T_null = np.asarray(T_null, np.float64)
    B, m = T_null.shape
    P = np.full((B, m), np.nan)
    obs = None if T_obs is None else np.atleast_1d(np.asarray(T_obs, np.float64))
    for i in range(m):
        col = T_null[:, i]
        ok = np.isfinite(col)
        s = np.sort(col[ok])
        Bi = s.size
        if Bi == 0:
            continue
        r = np.searchsorted(s, col[ok], side="right")
        left = np.searchsorted(s, col[ok], side="left")
        gt = Bi - r
        eq = r - left - 1
        if obs is not None and np.isfinite(obs[i]):
            gt = gt + (obs[i] > col[ok])
            eq = eq + (obs[i] == col[ok])
            P[ok, i] = (1.0 + gt + 0.5 * eq) / (Bi + 1.0)
        else:
            P[ok, i] = (1.0 + gt + 0.5 * eq) / Bi
    return P


def excess_ratio(N_obs, N_null):
    """Excess ratio (spec 4.3): E_i = (N_obs,i + 0.5) / (mean_b N_null,b,i + 0.5) per mouth. E_storm uses the N3 replicates."""
    N_obs = np.atleast_1d(np.asarray(N_obs, np.float64))
    N_null = np.asarray(N_null, np.float64)
    if N_null.ndim == 1:
        N_null = N_null[:, None]
    with np.errstate(invalid="ignore"):
        null_mean = np.nanmean(N_null, axis=0)
    return (N_obs + 0.5) / (null_mean + 0.5)


def interannual_ratio(N_null_n3, N_null_n1):
    """E_interannual (spec 4.3, design section 9): median over the N3 replicates divided by the median over the N1 replicates, per mouth."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.nanmedian(np.asarray(N_null_n3, np.float64), axis=0) / np.nanmedian(np.asarray(N_null_n1, np.float64), axis=0)


def block_weights(block_id):
    """Block weights (spec 3.7, 4.3): w_i = 1 / (mouths of the run's set in the block of i). block_id: one label per mouth of the set
    (int or str); a NaN or negative int label marks a mouth outside every block (weight 1)."""
    b = np.asarray(block_id)
    if b.dtype.kind == "f":
        lab = np.where(np.isfinite(b), b, -1).astype(np.int64)
    else:
        lab = b
    _, inv, cnt = np.unique(lab, return_inverse=True, return_counts=True)
    w = 1.0 / cnt[inv].astype(np.float64)
    if lab.dtype.kind in "iu":
        w[lab < 0] = 1.0
    return w


def _scope_valid(N_obs, null_mean, w, scope_mask):
    N_obs = np.atleast_1d(np.asarray(N_obs, np.float64))
    null_mean = np.atleast_1d(np.asarray(null_mean, np.float64))
    w = np.atleast_1d(np.asarray(w, np.float64))
    mask = np.ones(N_obs.size, bool) if scope_mask is None else np.asarray(scope_mask, bool)
    return N_obs, null_mean, w, mask & np.isfinite(N_obs) & np.isfinite(null_mean) & np.isfinite(w)


def pooled_excess(N_obs, null_mean, w, scope_mask=None, offset=0.0):
    """Pooled excess (spec 4.3): E_scope = sum_i w_i N_obs,i / sum_i w_i mean_b N_null,b,i over the mouths of a sea or nationally
    (scope_mask), w the block weights; offset (default 0, the spec form) is added to both weighted sums in the bias-safe band."""
    N_obs, null_mean, w, valid = _scope_valid(N_obs, null_mean, w, scope_mask)
    num = float((w[valid] * N_obs[valid]).sum()) + offset
    den = float((w[valid] * null_mean[valid]).sum()) + offset
    return num / den if den > 0 else np.nan


def pooled_excess_null_p(N_obs, N_null, w, scope_mask=None):
    """Pooled E test (spec 4.3): E recomputed in every null replicate (numerator the replicate's counts, denominator the null mean over
    all replicates) and the mid-p of the observed pooled E against them. Returns (p, E_null[B])."""
    N_null = np.asarray(N_null, np.float64)
    with np.errstate(invalid="ignore"):
        null_mean = np.nanmean(N_null, axis=0)
    E_obs = pooled_excess(N_obs, null_mean, w, scope_mask)
    E_null = np.array([pooled_excess(N_null[b], null_mean, w, scope_mask) for b in range(N_null.shape[0])])
    p = local_p(np.array([E_obs]), E_null[:, None])[0]
    return float(p), E_null


def pooled_excess_band(N_boot, null_mean, w, scope_mask=None, N_obs=None, level=BAND_LEVEL, offset=0.5):
    """Bias-safe pooled E band (spec 4.3, design section 9): 90 % percentile interval of log E over the water-year bootstrap replicates
    with the null mean held fixed at its observed value (stated in the meta); +offset (0.5) on both weighted sums so a replicate with no
    joint event keeps a finite log; the point estimate is the observed E with the same offsets (E_spec gives the offset-free spec form);
    the bootstrap bias of log E (mean of the replicate log E minus the observed log E) is reported and not subtracted."""
    N_boot = np.asarray(N_boot, np.float64)
    logE_b = np.log(np.array([pooled_excess(N_boot[b], null_mean, w, scope_mask, offset) for b in range(N_boot.shape[0])]))
    lo, hi = _percentiles(logE_b, level)
    out = {"level": level, "offset": offset, "B": int(N_boot.shape[0]), "null_mean_fixed": True,
           "logE_lo": lo, "logE_hi": hi, "E_lo": math.exp(lo) if np.isfinite(lo) else np.nan,
           "E_hi": math.exp(hi) if np.isfinite(hi) else np.nan, "n_finite": int(np.isfinite(logE_b).sum())}
    if N_obs is not None:
        E_off = pooled_excess(N_obs, null_mean, w, scope_mask, offset)
        out["E"] = E_off
        out["E_spec"] = pooled_excess(N_obs, null_mean, w, scope_mask, 0.0)
        out["logE"] = math.log(E_off) if E_off > 0 else np.nan
        out["bias_logE"] = float(np.nanmean(logE_b) - out["logE"]) if np.isfinite(out["logE"]) else np.nan
    return out


def pooled_excess_inner(N_boot, N_inner_mean, w, scope_mask=None, level=BAND_LEVEL, offset=0.5):
    """Headline band with an inner null (spec 4.3): pooled E per bootstrap replicate with the denominator the mean of that replicate's
    inner N1 null (99 replicates), for national and per-sea pooled E and E_storm. Returns (lo, hi) on the E scale (the percentiles of
    log E exponentiated). The headline pooled E and E_storm intervals use this band (fix round item F8); it does not contain the
    fixed-null band of pooled_excess_band when the bootstrap and the inner null share resampled years (tester: containment in 0 of
    400 worlds)."""
    N_boot = np.asarray(N_boot, np.float64)
    N_inner_mean = np.asarray(N_inner_mean, np.float64)
    logE_b = np.log(np.array([pooled_excess(N_boot[b], N_inner_mean[b], w, scope_mask, offset) for b in range(N_boot.shape[0])]))
    lo, hi = _percentiles(logE_b, level)
    return (math.exp(lo) if np.isfinite(lo) else np.nan, math.exp(hi) if np.isfinite(hi) else np.nan)


# ================================================================================================ Benjamini-Hochberg (4.3)
def bh_fdr(p, mask, q):
    """Benjamini-Hochberg over p[mask]; returns int8 flag: 1 significant, 0 not, -1 not tested; and the p threshold.
    Copied verbatim from <P1_ROOT>/code/30_flood_frequency.py (companion reconstruction); the local rule of spec 4.3."""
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


def bh_local(p, alpha=ALPHA_FDR):
    """Benjamini-Hochberg local rule (spec 4.3) at alpha_FDR = 0.10 per member and window (Benjamini and Hochberg 1995; valid under
    positive dependence, Benjamini and Yekutieli 2001; Wilks 2016). Boolean per mouth, False where p is NaN. Wraps bh_fdr of companion reconstruction."""
    p = np.atleast_1d(np.asarray(p, np.float64))
    flag, _ = bh_fdr(p, np.ones(p.size, bool), alpha)
    return flag == 1


# ================================================================================================ field tests (4.3)
def field_tests(T_obs, T_null, alpha_local=ALPHA_LOCAL, alpha_fdr=ALPHA_FDR, alpha_global=ALPHA_GLOBAL, rng=None):
    """Field significance from one ensemble (spec 4.3; Livezey and Chen 1983; Wilks 2006):
    (a) BH global decision: at least one mouth significant at alpha_fdr (bh_local);
    (b) count test: p_b,i = [1 + #{members != b: T > T_b,i} + 0.5 #{members != b: T = T_b,i}] / (B + 1) with every member of the
        (B + 1)-member ensemble {observed, replicates} scored against the other B members (replicate_p with T_obs; deviation 6),
        K_b = #{i: p_b,i <= alpha_local}, K_obs = #{i: p_obs,i <= alpha_local} from local_p, primary
        p_field_count = [1 + #{b: K_b >= K_obs}] / (B + 1) (the inclusive form of spec 4.3 b; also returned as p_field_count_ge);
    (c) Walker: primary p_walker_ensemble = [1 + #{b: min_i p_b,i <= min_i p_obs,i}] / (B + 1) (design 4.3 c, inclusive; also
        p_walker_ensemble_le), and the analytic level 1 - (1 - alpha_global)^(1/m) applied to min_i p_obs,i as a check.
    Extra columns (fix round item F2 of the module docstring): the v1 mid-p forms p_field_count_midp =
    [1 + #{b: K_b > K_obs} + 0.5 #{b: K_b = K_obs}] / (B + 1) and p_walker_ensemble_midp (the same on the minima), which are not valid
    tests; with rng, a Generator of the TIEBREAK stream (kind 11), the randomised tie-break forms
    p_field_count_rand = [#{b: K_b > K_obs} + U0 (1 + #{b: K_b = K_obs})] / (B + 1) and
    p_walker_ensemble_rand = [#{b: min p_b < min p_obs} + U1 (1 + #{b: min p_b = min p_obs})] / (B + 1), (U0, U1) = rng.random(2),
    exactly valid under exchangeability and primary only after the author's approval (NaN without rng).
    Granularity of the inclusive forms: each mouth's top rank belongs to one member of the ensemble, so member minima tie at the
    smallest reachable local p and p_walker_ensemble can stay above m / (B + 1) (0.059 at m = 59 and B = 999) when the observed field
    holds the top rank at one mouth only; both inclusive forms are valid and conservative. The analytic check can reject only where
    its level reaches the smallest reachable local p 1/(B + 1) (walker_analytic_applicable; False for m >= 52 at B = 999 and m >= 11
    at B = 199, where walker_analytic_reject is always False).
    Mouths with NaN T_obs are excluded from m. Returns a dict with p_local, bh_flag, bh_global, n_bh, bh_share, K_obs, K_null,
    K_null_median, p_field_count (and _ge, _midp, _rand), p_min_obs, p_walker_ensemble (and _le, _midp, _rand), tiebreak_u,
    walker_level_analytic, p_walker_analytic (the level itself, for the table column), walker_analytic_reject,
    walker_analytic_applicable, p_local_floor, primary_form, m, B."""
    T_obs = np.atleast_1d(np.asarray(T_obs, np.float64))
    T_null = np.asarray(T_null, np.float64)
    if T_null.ndim == 1:
        T_null = T_null[:, None]
    B = T_null.shape[0]
    p_obs = local_p(T_obs, T_null)
    okm = np.isfinite(p_obs)
    m = int(okm.sum())
    bh = bh_local(p_obs, alpha_fdr)
    P = replicate_p(T_null[:, okm], T_obs[okm]) if m else np.zeros((B, 0))
    u = rng.random(2) if rng is not None else np.full(2, np.nan)
    with np.errstate(invalid="ignore"):
        K_null = (P <= alpha_local).sum(axis=1).astype(np.float64)
        K_obs = int((p_obs[okm] <= alpha_local).sum())
        k_gt, k_eq = float((K_null > K_obs).sum()), float((K_null == K_obs).sum())
        p_field = (1.0 + k_gt + k_eq) / (B + 1.0)
        p_field_mid = (1.0 + k_gt + 0.5 * k_eq) / (B + 1.0)
        p_field_rand = (k_gt + u[0] * (1.0 + k_eq)) / (B + 1.0)
        if m:
            pmin_obs = float(np.min(p_obs[okm]))
            pmin_null = np.nanmin(P, axis=1)
            tie = np.abs(pmin_null - pmin_obs) <= 1e-12
            w_lt, w_eq = float(((pmin_null < pmin_obs) & ~tie).sum()), float(tie.sum())
            p_walker = (1.0 + w_lt + w_eq) / (B + 1.0)
            p_walker_mid = (1.0 + w_lt + 0.5 * w_eq) / (B + 1.0)
            p_walker_rand = (w_lt + u[1] * (1.0 + w_eq)) / (B + 1.0)
            p_floor = 1.0 / (float(np.isfinite(T_null[:, okm]).sum(axis=0).max()) + 1.0)
        else:
            pmin_obs = p_walker = p_walker_mid = p_walker_rand = p_floor = np.nan
    level = 1.0 - (1.0 - alpha_global) ** (1.0 / m) if m else np.nan
    applicable = bool(m and p_floor <= level)
    return {"p_local": p_obs, "bh_flag": bh, "bh_global": bool(bh.any()), "n_bh": int(bh.sum()),
            "bh_share": float(bh.sum() / m) if m else np.nan, "K_obs": K_obs, "K_null": K_null,
            "K_null_median": float(np.median(K_null)) if m else np.nan, "p_field_count": float(p_field),
            "p_field_count_ge": float(p_field), "p_field_count_midp": float(p_field_mid), "p_field_count_rand": float(p_field_rand),
            "p_min_obs": pmin_obs, "p_walker_ensemble": float(p_walker), "p_walker_ensemble_le": float(p_walker),
            "p_walker_ensemble_midp": float(p_walker_mid), "p_walker_ensemble_rand": float(p_walker_rand),
            "tiebreak_u": [float(u[0]), float(u[1])], "walker_level_analytic": float(level), "p_walker_analytic": float(level),
            "walker_analytic_reject": bool(m and pmin_obs <= level), "walker_analytic_applicable": applicable,
            "p_local_floor": float(p_floor), "primary_form": "inclusive (spec 4.3 b count test, design 4.3 c Walker ensemble)", "m": m,
            "B": int(B), "alpha_local": alpha_local, "alpha_fdr": alpha_fdr, "alpha_global": alpha_global}


# ================================================================================================ sea contrasts (4.3, H2)
def sea_contrasts_wald(stat_boot, stat_obs, seas=CONTRAST_SEAS, alpha=ALPHA_GLOBAL, ci_level=CI_LEVEL):
    """H2 sea contrasts (spec 4.3): contrast basis (first sea minus each other sea, e.g. BS - AE and BS - MED), covariance of the sea
    statistics from the joint water-year bootstrap (replicates x seas), Wald chi-square with k - 1 degrees of freedom at 0.05, then
    pairwise 95 % percentile intervals of every difference (obs difference, lo, hi). Applied to pooled log E and separately to pooled
    adjusted tau at l_c; the Marmara enters as a fourth group only in S41. Replicates with a NaN statistic are dropped (n_boot).
    The statistic is invariant to the contrast basis."""
    X = np.asarray(stat_boot, np.float64)
    obs = np.atleast_1d(np.asarray(stat_obs, np.float64))
    k = obs.size
    assert X.ndim == 2 and X.shape[1] == k == len(seas), (X.shape, k, len(seas))
    ok = np.all(np.isfinite(X), axis=1)
    X = X[ok]
    Bb = X.shape[0]
    ab = [SEA_ABBREV.get(s, str(s)) for s in seas]
    L = np.zeros((k - 1, k))
    L[:, 0] = 1.0
    for j in range(1, k):
        L[j - 1, j] = -1.0
    out = {"seas": list(seas), "n_boot": int(Bb), "wald_df": int(k - 1), "alpha": alpha, "ci_level": ci_level,
           "basis": "%s minus each other sea" % ab[0], "pairs": {}}
    if Bb < 3 or not np.all(np.isfinite(obs)):
        out.update({"wald_chi2": np.nan, "wald_p": np.nan, "reject": False})
    else:
        Sigma = np.cov(X, rowvar=False, ddof=1)
        d = L @ obs
        V = L @ Sigma @ L.T
        try:
            W = float(d @ np.linalg.solve(V, d))
        except np.linalg.LinAlgError:
            W = float(d @ np.linalg.pinv(V) @ d)
        out.update({"wald_chi2": W, "wald_p": float(stats.chi2.sf(W, k - 1)), "reject": bool(stats.chi2.sf(W, k - 1) < alpha)})
    for i in range(k):
        for j in range(i + 1, k):
            db = X[:, i] - X[:, j] if Bb else np.array([])
            lo, hi = _percentiles(db, ci_level)
            out["pairs"]["%s_%s" % (ab[i], ab[j])] = {"diff": float(obs[i] - obs[j]), "lo": lo, "hi": hi,
                                                      "excludes_zero": bool(np.isfinite(lo) and (lo > 0 or hi < 0))}
    return out


def _between_sea_statistic(stat, labels):
    """Between-sea sum of squares of the block statistics divided by the pooled within-sea variance (the Wald statistic of the sea means
    under a common within-sea variance; equals (k - 1) times the one-way F)."""
    labs, inv = np.unique(labels, return_inverse=True)
    k = labs.size
    n = stat.size
    means = np.bincount(inv, weights=stat, minlength=k) / np.bincount(inv, minlength=k)
    between = float(((means[inv] - stat.mean()) ** 2).sum())
    within = float(((stat - means[inv]) ** 2).sum())
    if n - k <= 0:
        return between
    s2 = within / (n - k)
    return between / s2 if s2 > 0 else (np.inf if between > 0 else 0.0)


def rotation_permutation(stat_block, sea_block, coast_order, rng, B=999, seas=None):
    """Secondary sea test (spec 4.3): blocks in coastline order (Black Sea east to west, Aegean north to south, Mediterranean west to
    east; Marmara excluded by the caller or through `seas`), the sea-label sequence cyclically shifted by k in 1 to nb - 1 along that
    order, the between-sea statistic (_between_sea_statistic) recomputed; exact enumeration of every shift when nb - 1 <= B, otherwise
    B random shifts. p = [1 + #{k: stat_k >= stat_obs}] / (n_rotations + 1). coast_order: a sortable position per block (blocks are
    sorted by it). Returns stat_obs, p, n_rotations, exact, stat_null, nb, seas."""
    stat = np.asarray(stat_block, np.float64)
    sea = np.asarray(sea_block)
    pos = np.asarray(coast_order)
    keep = np.isfinite(stat)
    if seas is not None:
        keep &= np.isin(sea, list(seas))
    stat, sea, pos = stat[keep], sea[keep], pos[keep]
    order = np.argsort(pos, kind="stable")
    stat, sea = stat[order], sea[order]
    nb = stat.size
    k = np.unique(sea).size
    if nb < 3 or k < 2:
        return {"stat_obs": np.nan, "p": np.nan, "n_rotations": 0, "exact": True, "stat_null": np.array([]), "nb": int(nb),
                "seas": sorted(set(sea.tolist()))}
    s_obs = _between_sea_statistic(stat, sea)
    if nb - 1 <= B:
        shifts = np.arange(1, nb)
        exact = True
    else:
        shifts = rng.integers(1, nb, B)
        exact = False
    null = np.array([_between_sea_statistic(stat, np.roll(sea, int(s))) for s in shifts])
    p = (1.0 + (null >= s_obs).sum()) / (null.size + 1.0)
    return {"stat_obs": float(s_obs), "p": float(p), "n_rotations": int(null.size), "exact": exact, "stat_null": null, "nb": int(nb),
            "seas": sorted(set(sea.tolist()))}


def n_eff_from_bootstrap(stat_boot, scope_mask=None, return_rbar=False):
    """n_eff (spec 4.3): n / (1 + (n - 1) rbar), rbar the mean pairwise correlation of the mouth statistics across the bootstrap
    replicates (design effect of the sampling correlation); reported, no ranking rule depends on it. Mouths with NaN replicates or zero
    variance are left out of rbar (n counts the mouths with finite statistics)."""
    X = np.asarray(stat_boot, np.float64)
    mask = np.ones(X.shape[1], bool) if scope_mask is None else np.asarray(scope_mask, bool)
    X = X[:, mask]
    X = X[:, np.all(np.isfinite(X), axis=0)]
    n = X.shape[1]
    if n == 0:
        return (np.nan, np.nan) if return_rbar else np.nan
    if n == 1 or X.shape[0] < 3:
        return (float(n), np.nan) if return_rbar else float(n)
    with np.errstate(invalid="ignore", divide="ignore"):
        R = np.corrcoef(X, rowvar=False)
    iu = np.triu_indices(n, 1)
    rbar = float(np.nanmean(R[iu])) if np.isfinite(R[iu]).any() else 0.0
    neff = n / (1.0 + (n - 1) * rbar)
    return (float(neff), rbar) if return_rbar else float(neff)


# ================================================================================================ paired differences and materiality (4.8)
def paired_difference_band(a_boot, b_boot, a_obs, b_obs, level=BAND_LEVEL):
    """Paired water-year bootstrap interval of (a - b) on common year draws (H4a, H4b, materiality of 4.8): replicate differences
    a_boot - b_boot, percentile interval at `level`, point difference a_obs - b_obs, exclusion of 0, bootstrap bias of the difference."""
    a = np.asarray(a_boot, np.float64)
    b = np.asarray(b_boot, np.float64)
    assert a.shape == b.shape, (a.shape, b.shape)
    d = a - b
    lo, hi = _percentiles(d, level)
    diff = float(a_obs - b_obs)
    return {"diff": diff, "lo": lo, "hi": hi, "excludes_zero": bool(np.isfinite(lo) and (lo > 0 or hi < 0)), "level": level,
            "B": int(a.shape[0]), "n_finite": int(np.isfinite(d).sum()), "bias": float(np.nanmean(d) - diff) if np.isfinite(d).any() else np.nan}


def materiality(primary, sens, kind, level=BAND_LEVEL, thresholds=MATERIALITY):
    """Materiality rule (spec 4.8, D12, design 2.8). primary and sens: dicts with "value" (the sea summary: pooled E, pooled adjusted
    tau at l_c, median A_null, or the BH-significant share) and, for kinds ratio and tau, "boot" (paired replicate arrays on common
    year draws). kind "ratio": the paired 90 % interval of (log sens - log primary) excludes 0 and |E_s - E_p| > 0.2 E_p; kind "tau":
    the paired interval of (tau_s - tau_p) excludes 0 and |tau_s - tau_p| > 0.05; kind "share": |share_s - share_p| > 0.10 + 1e-9
    (more than 10 percentage points without a float boundary error, equivalent to 10 |k_s - k_p| > m for shares k / m; no band;
    fix round item F4).
    Returns material (bool), the numbers behind it and the rule text."""
    assert kind in ("ratio", "tau", "share"), kind
    vp, vs = float(primary["value"]), float(sens["value"])
    out = {"kind": kind, "primary": vp, "sensitivity": vs, "level": level}
    if kind == "share":
        out.update({"diff": vs - vp, "lo": np.nan, "hi": np.nan, "threshold": thresholds["share"], "tolerance": SHARE_TOL,
                    "excludes_zero": None, "exceeds_threshold": bool(abs(vs - vp) > thresholds["share"] + SHARE_TOL),
                    "rule": "BH share moves by more than %.0f percentage points (|diff| > %.2f + %.0e)"
                            % (100 * thresholds["share"], thresholds["share"], SHARE_TOL)})
        out["material"] = out["exceeds_threshold"]
        return out
    ab = np.asarray(sens["boot"], np.float64)
    bb = np.asarray(primary["boot"], np.float64)
    if kind == "ratio":
        with np.errstate(divide="ignore", invalid="ignore"):
            band = paired_difference_band(np.log(ab), np.log(bb), math.log(vs) if vs > 0 else np.nan, math.log(vp) if vp > 0 else np.nan,
                                          level)
        out.update({"diff": vs - vp, "diff_log": band["diff"], "lo": band["lo"], "hi": band["hi"], "threshold": thresholds["ratio"] * vp,
                    "excludes_zero": band["excludes_zero"], "exceeds_threshold": bool(abs(vs - vp) > thresholds["ratio"] * abs(vp)),
                    "rule": "paired %.0f %% interval of log(sens / primary) excludes 0 and |diff| > %.0f %% of the primary ratio"
                            % (100 * level, 100 * thresholds["ratio"])})
    else:
        band = paired_difference_band(ab, bb, vs, vp, level)
        out.update({"diff": band["diff"], "lo": band["lo"], "hi": band["hi"], "threshold": thresholds["tau"],
                    "excludes_zero": band["excludes_zero"], "exceeds_threshold": bool(abs(vs - vp) > thresholds["tau"]),
                    "rule": "paired %.0f %% interval of (sens - primary) excludes 0 and |diff| > %.2f in tau" % (100 * level, thresholds["tau"])})
    out["material"] = bool(out["excludes_zero"] and out["exceeds_threshold"])
    return out


# ================================================================================================ power study (4.3)
def _block_starts(nd, lo=LAG_LO, hi=LAG_HI):
    """First block b0 and block count of the 3-day block layout of the events lag search (mirrors block_series of script 75)."""
    nb = (nd - 3 - hi) // 3
    while 3 * nb + hi + 2 > nd - 1:
        nb -= 1
    b0 = 1
    while 3 * b0 + lo < 0:
        b0 += 1
    return b0, nb - b0 + 1


def _block_max(x, s):
    """3-day block maxima of x at block starts s (NaN treated as -inf; a block without a valid day is NaN)."""
    xn = np.where(np.isnan(x), -np.inf, x)
    b = np.maximum(np.maximum(xn[s], xn[s + 1]), xn[s + 2])
    return np.where(np.isfinite(b), b, np.nan)


def tau_at_lag_aligned(x_aligned, y_aligned, lag, lo=LAG_LO, hi=LAG_HI):
    """Kendall tau-b at lag l between two series already aligned in time (x at day t against y at day t, where y holds the H anomaly
    of day t - l): 3-day block maxima on the blocks 3b + l of the events lag search (b = b0 .. b0 + nbk - 1), blocks without a valid day
    excluded pairwise, scipy.stats.kendalltau. Returns (tau, n_pairs). Helper of the power study (spec 4.3; block layout of 4.2)."""
    x = np.asarray(x_aligned, np.float64)
    y = np.asarray(y_aligned, np.float64)
    b0, nbk = _block_starts(x.size, lo, hi)
    s = 3 * np.arange(b0, b0 + nbk) + int(lag)
    xb, yb = _block_max(x, s), _block_max(y, s)
    ok = np.isfinite(xb) & np.isfinite(yb)
    if ok.sum() < 3:
        return np.nan, int(ok.sum())
    return float(stats.kendalltau(xb[ok], yb[ok]).statistic), int(ok.sum())


def shift_series(a, lag):
    """a_shift[t] = a[t - lag] (NaN where t - lag leaves the record): the H anomaly l_c days before day t, for injection_reorder
    (spec 4.3 power study; lag positive when Q follows H, design 2.6)."""
    a = np.asarray(a, np.float64)
    out = np.full_like(a, np.nan)
    lag = int(lag)
    if lag >= 0:
        out[lag:] = a[:a.shape[0] - lag]
    else:
        out[:a.shape[0] + lag] = a[-lag:]
    return out


def _rank01(v, key):
    """Ranks in (0, 1) with ties broken by key (random), NaN mapped to 0.5."""
    n = v.size
    r = np.empty(n)
    ok = np.isfinite(v)
    order = np.lexsort((key[ok], v[ok]))
    rk = np.empty(ok.sum())
    rk[order] = np.arange(1, ok.sum() + 1)
    r[ok] = rk / (ok.sum() + 1.0)
    r[~ok] = 0.5
    return r


def _reorder_one(aQ, aH_s, bins, key_h, key_q, key_s, mix):
    """Within-bin permutation for one mouth and mixing weight: perm[target day] = source day of the anomaly assigned to it. Targets in
    descending mixed score, sources in descending tie-broken rank of aQ with the same secondary key, so that mix = 0 gives the identity
    also for tied anomalies (fix round item F5; spec 4.3 power study)."""
    nd = aQ.size
    perm = np.arange(nd)
    for b in np.unique(bins):
        days = np.flatnonzero(bins == b)
        rq = _rank01(aQ[days], key_q[days])
        rh = _rank01(aH_s[days], key_h[days])
        score = mix * rh + (1.0 - mix) * rq
        target = days[np.lexsort((key_s[days], -score))]            # days in descending score
        source = days[np.lexsort((key_s[days], -rq))]               # days in descending tie-broken rank of aQ (the score at mix 0)
        perm[target] = source
    return perm


def injection_reorder(aQ, Q, aH_shift, didx, target_tau, lc, rng, tol=0.005, lo=LAG_LO, hi=LAG_HI, max_iter=30, return_perm=False):
    """Power study injection (spec 4.3, design section 9): within non-overlapping 31-day day-of-year bins pooled across the window's
    years, the Q anomalies aQ are reordered by the rank of the mixed score m rank(aH_shift) + (1 - m) rank(aQ), ties broken by rng,
    where aH_shift[t] = aH[t - l_c] (shift_series); the same day permutation is applied to Q, so every bin keeps its value set and the
    thresholds u_Q(p) are unchanged; m is found by bisection so that the adjusted tau at l_c (tau_at_lag_aligned on the permuted
    anomalies) reaches target_tau within tol. Arrays days x mouths (or 1-D for one mouth); lc per mouth. Returns (Q_inj, achieved_tau,
    mixing) and the permutation when return_perm. m = 0 where the observed tau already exceeds the target, m = 1 where the target is
    out of reach."""
    aQ = np.asarray(aQ, np.float64)
    Q = np.asarray(Q, np.float64)
    aH_shift = np.asarray(aH_shift, np.float64)
    one = aQ.ndim == 1
    if one:
        aQ, Q, aH_shift = aQ[:, None], Q[:, None], aH_shift[:, None]
    nd, nm = aQ.shape
    lc = np.broadcast_to(np.asarray(lc, np.int64), (nm,))
    bins = np.asarray(didx, np.int64) // INJECT_BIN_DAYS
    Q_inj = np.empty_like(Q)
    perm_all = np.empty((nd, nm), np.int64)
    achieved = np.full(nm, np.nan)
    mixing = np.full(nm, np.nan)
    for m in range(nm):
        key_h, key_q, key_s = rng.random(nd), rng.random(nd), rng.random(nd)
        cache = {}

        def tau_of(mix):
            if mix not in cache:
                perm = _reorder_one(aQ[:, m], aH_shift[:, m], bins, key_h, key_q, key_s, mix)
                cache[mix] = (perm, tau_at_lag_aligned(aQ[perm, m], aH_shift[:, m], lc[m], lo, hi)[0])
            return cache[mix][1]

        t0, t1 = tau_of(0.0), tau_of(1.0)
        if not np.isfinite(t0) or not np.isfinite(t1):
            best = 0.0
        elif t0 >= target_tau:
            best = 0.0
        elif t1 <= target_tau:
            best = 1.0
        else:
            a, b = 0.0, 1.0
            best = 0.5
            for _ in range(max_iter):
                mid = 0.5 * (a + b)
                t = tau_of(mid)
                if abs(t - target_tau) <= tol:
                    best = mid
                    break
                if t < target_tau:
                    a = mid
                else:
                    b = mid
                best = mid
            # keep the evaluated weight closest to the target
            best = min(cache, key=lambda k: abs(cache[k][1] - target_tau) if np.isfinite(cache[k][1]) else np.inf)
        perm, tau = cache[best]
        perm_all[:, m] = perm
        Q_inj[:, m] = Q[perm, m]
        achieved[m] = tau
        mixing[m] = best
    if one:
        Q_inj, perm_all = Q_inj[:, 0], perm_all[:, 0]
    return (Q_inj, achieved, mixing, perm_all) if return_perm else (Q_inj, achieved, mixing)


def _get(obj, name, default=None):
    """Field access for dicts, namespaces and result objects (spec 4.3 power study helper; fix round item F1): the dict key; else the
    attribute when the object has it; else item access obj[name] (events.ReplicateResult exposes its scalars, e.g. NJ, through
    __getitem__), KeyError, ValueError, TypeError and IndexError giving the default."""
    if obj is None:
        return default
    if isinstance(obj, dict):
        return obj.get(name, default)
    if hasattr(obj, name):
        return getattr(obj, name)
    try:
        return obj[name]
    except (KeyError, ValueError, TypeError, IndexError):
        return default


def _default_chain():
    """p2lib.events.mouth_chain imported at call time (events.py is built in parallel; never imported at module load)."""
    try:
        from p2lib import events  # noqa: WPS433
    except Exception as exc:  # pragma: no cover
        raise ImportError("power_study needs a chain callable or p2lib.events.mouth_chain: %s" % exc)
    return events.mouth_chain


def _chain_nj_tau(res, lc, lo=LAG_LO, hi=LAG_HI):
    """(N_J per mouth, adjusted tau at l_c per mouth) from a chain result (spec 4.3 power study; fix round item F1): NJ by key,
    attribute or item access; the adjusted tau at the observed l_c read from the tau_adj matrix (mouths x lags; the lag window from the
    result's lo and hi when it carries them, else lo and hi) when the chain returns one, because the effect size of 4.3 is defined at
    l_c; otherwise tau_adj_lc (for events.ReplicateResult the tau at the replicate's own l_c); NaN when neither exists."""
    nj = np.atleast_1d(np.asarray(_get(res, "NJ"), np.float64))
    m = nj.size
    ta = _get(res, "tau_adj")
    if ta is not None:
        ta = np.asarray(ta, np.float64)
        rlo, rhi = int(_get(res, "lo", lo)), int(_get(res, "hi", hi))
        if ta.ndim == 2 and ta.shape == (m, rhi - rlo + 1):
            li = np.clip(np.broadcast_to(np.asarray(lc, np.int64), (m,)) - rlo, 0, rhi - rlo)
            return nj, ta[np.arange(m), li]
    tl = _get(res, "tau_adj_lc")
    if tl is None:
        return nj, np.full(m, np.nan)
    return nj, np.atleast_1d(np.asarray(tl, np.float64))


def _detect(T, null_T, w, scopes, alpha_fdr, alpha_local, alpha_global):
    """Detection decisions per scope: BH global, count test, pooled E null p and the G2 criterion (a) as their conjunction."""
    out = {}
    for name, mask in scopes.items():
        if mask.sum() == 0:
            out[name] = (np.nan, np.nan, np.nan, np.nan)
            continue
        ft = field_tests(T[mask], null_T[:, mask], alpha_local, alpha_fdr, alpha_global)
        p_pool, _ = pooled_excess_null_p(T, null_T, w, mask)
        d_bh, d_ct, d_pe = ft["bh_global"], ft["p_field_count"] < alpha_global, p_pool < alpha_global
        out[name] = (float(d_bh), float(d_ct), float(d_pe), float(d_bh and d_ct and d_pe))
    return out


def power_study(series, cfg, null_T, targets=POWER_TARGETS, n_inj=100, n_full=10, rng_path=None, chain=None, B_full=199,
                depth="full", alpha_fdr=ALPHA_FDR, alpha_local=ALPHA_LOCAL, alpha_global=ALPHA_GLOBAL, scope_seas=None):
    """Power study (spec 4.3, 4.9, D12). series: dict or namespace with Q, H (days x mouths), cal (Calendar), aQ, aH (PIT anomalies of
    Q and H), lc (centroid lag per mouth), sea (label per mouth), w (block weights) and optionally member, window. cfg: the run
    configuration passed through to the chain. null_T: the observed N1 null of T = N_J (B x mouths). chain(Q, H, cal, cfg, depth)
    returns a result with NJ (and tau_adj or tau_adj_lc; the achieved tau is the chain's adjusted tau at the observed l_c read
    by _chain_nj_tau, the injection's own tau where that is NaN); None imports p2lib.events.mouth_chain at call time. rng_path(kind, b, sub)
    returns the Generator of a draw (the runner's rng_for bound to phase and configuration); None uses a fixed local SeedSequence
    (tests only). For each effect size: n_inj injections (injection_reorder with the replicate rng of kind INJECT, b = injection, sub =
    effect index), each rerunning the chain (thresholds, declustering, matching, lag search) and the local tests, field tests and pooled
    E against the observed N1 ensemble; detection shares nationally and per sea for BH global, the count test, pooled E and the G2
    criterion (a) (their conjunction); the first n_full injections per effect size are verified with full N1 nulls of B_full
    replicates (rng of kind N1, sub = 1000 (e + 1) + injection): `verification` is the share of those injections whose G2 (a)
    decision agrees between the observed-null and the full-null reference. Returns rows (dicts) with the columns of p2_power_v1.csv."""
    Q = np.asarray(_get(series, "Q"), np.float64)
    H = np.asarray(_get(series, "H"), np.float64)
    cal = _get(series, "cal")
    aQ = np.asarray(_get(series, "aQ"), np.float64)
    aH = np.asarray(_get(series, "aH"), np.float64)
    lc = np.asarray(_get(series, "lc"), np.int64)
    sea = np.asarray(_get(series, "sea"))
    w = np.asarray(_get(series, "w"), np.float64)
    member = _get(series, "member", _get(cfg, "member", ""))
    window = _get(series, "window", _get(cfg, "window", ""))
    null_T = np.asarray(null_T, np.float64)
    nd, nm = Q.shape
    if chain is None:
        chain = _default_chain()
    if rng_path is None:
        def rng_path(kind, b, sub=0):
            return np.random.default_rng(np.random.SeedSequence(MASTER_SEED, spawn_key=(9, 0, int(kind), int(b), int(sub))))
    seas = [s for s in (CONTRAST_SEAS + ("Marmara",)) if s in set(sea.tolist())] if scope_seas is None else list(scope_seas)
    scopes = {"national": np.ones(nm, bool)}
    for s in seas:
        scopes[s] = sea == s
    aH_shift = np.stack([shift_series(aH[:, m], lc[m]) for m in range(nm)], axis=1)
    rows = []
    log("power_study: %d mouths, %d days, targets %s, %d injections (%d with full nulls of B = %d), depth %s"
        % (nm, nd, list(targets), n_inj, n_full, B_full, depth))
    for e, target in enumerate(targets):
        det = {k: np.zeros((n_inj, 4)) for k in scopes}
        det_full = {k: [] for k in scopes}
        agree = {k: [] for k in scopes}
        ach = {k: np.full(n_inj, np.nan) for k in scopes}
        for j in range(n_inj):
            rng = rng_path(KIND["INJECT"], j, e)
            Q_inj, tau_target, mixing = injection_reorder(aQ, Q, aH_shift, cal.didx, target, lc, rng, lo=LAG_LO, hi=LAG_HI)
            res = chain(Q_inj, H, cal, cfg, depth)
            T, tau_lc = _chain_nj_tau(res, lc)
            tau_use = np.where(np.isfinite(tau_lc), tau_lc, tau_target)
            for k, mask in scopes.items():
                ach[k][j] = float(np.nanmean(tau_use[mask])) if mask.any() else np.nan
            d = _detect(T, null_T, w, scopes, alpha_fdr, alpha_local, alpha_global)
            for k in scopes:
                det[k][j] = d[k]
            if j < n_full and B_full > 0:
                null_full = np.empty((B_full, nm))
                for b in range(B_full):
                    rb = rng_path(KIND["N1"], b, 1000 * (e + 1) + j)
                    idx = cal.n1_index(rb)
                    rf = chain(Q_inj, np.ascontiguousarray(H[idx]), cal, cfg, "nj")
                    null_full[b] = np.asarray(_get(rf, "NJ"), np.float64)
                df = _detect(T, null_full, w, scopes, alpha_fdr, alpha_local, alpha_global)
                for k in scopes:
                    det_full[k].append(df[k])
                    agree[k].append(float(df[k][3] == d[k][3]) if np.isfinite(df[k][3]) and np.isfinite(d[k][3]) else np.nan)
            if (j + 1) % 10 == 0 or j + 1 == n_inj:
                log("power_study: effect %.2f injection %d of %d done" % (target, j + 1, n_inj))
        for k in scopes:
            dk = det[k]
            fk = np.array(det_full[k]) if det_full[k] else np.zeros((0, 4))
            rows.append({"member": member, "window": window, "effect_tau": float(target), "scope": k, "n_injections": int(n_inj),
                         "achieved_tau_mean": float(np.nanmean(ach[k])) if np.isfinite(ach[k]).any() else np.nan,
                         "achieved_tau_sd": float(np.nanstd(ach[k], ddof=1)) if np.isfinite(ach[k]).sum() > 1 else np.nan,
                         "det_bh_global": float(np.nanmean(dk[:, 0])), "det_count_test": float(np.nanmean(dk[:, 1])),
                         "det_pooled_E": float(np.nanmean(dk[:, 2])), "det_g2_a": float(np.nanmean(dk[:, 3])),
                         "verification": float(np.nanmean(agree[k])) if len(agree[k]) and np.isfinite(agree[k]).any() else np.nan,
                         "verification_n": int(len(agree[k])), "det_g2_a_full": float(np.nanmean(fk[:, 3])) if fk.size else np.nan,
                         "B_null": int(null_T.shape[0]), "B_null_full": int(B_full if n_full > 0 else 0)})
    return rows


# ================================================================================================ count-based trends (4.7)
def poisson_slopes(Y, x, iters=8):
    """Vectorised Poisson IRLS slopes of annual counts Y (series x years) on centred water year x (quasi-Poisson point estimate, 4.7).
    Copied verbatim from code/75_p2_compute_trial.py v2."""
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


def _poisson_fit_row(y, x, iters=25):
    """Poisson IRLS for one series with missing years removed: (intercept, slope, mu)."""
    ok = np.isfinite(y)
    y, x = y[ok], x[ok]
    if y.size < 3:
        return np.nan, np.nan, np.full(ok.size, np.nan)
    X = np.stack([np.ones_like(x), x], axis=1)
    beta = np.array([math.log(max(y.mean(), 0.1)), 0.0])
    for _ in range(iters):
        eta = X @ beta
        mu = np.exp(eta)
        z = eta + (y - mu) / mu
        W = mu
        try:
            new = np.linalg.solve(X.T @ (W[:, None] * X), X.T @ (W * z))
        except np.linalg.LinAlgError:
            break
        if np.max(np.abs(new - beta)) < 1e-12:
            beta = new
            break
        beta = new
    mu_full = np.full(ok.size, np.nan)
    mu_full[ok] = np.exp(X @ beta)
    return beta[0], beta[1], mu_full


def _nb_slope_row(y, x, alpha, iters=25):
    """Negative binomial (NB2, log link) slope for one series at dispersion alpha by IRLS; missing years removed."""
    ok = np.isfinite(y)
    y, x = y[ok], x[ok]
    X = np.stack([np.ones_like(x), x], axis=1)
    beta = np.array([math.log(max(y.mean(), 0.1)), 0.0])
    for _ in range(iters):
        eta = X @ beta
        mu = np.exp(eta)
        W = mu / (1.0 + alpha * mu)
        z = eta + (y - mu) / mu
        try:
            new = np.linalg.solve(X.T @ (W[:, None] * X), X.T @ (W * z))
        except np.linalg.LinAlgError:
            break
        if np.max(np.abs(new - beta)) < 1e-12:
            beta = new
            break
        beta = new
    return beta[1]


def count_trend_slopes(Y, years, details=False):
    """Trend of annual counts (spec 4.7): quasi-Poisson (Poisson IRLS) slope of annual N_J (or annual LMF) on the centred water year,
    per decade, per mouth (Y: mouths x years); the vectorised poisson_slopes of script 75 where every year is present, a per-row fit
    with the missing years removed otherwise. With details=True also the Pearson dispersion (chi-square over ny - 2), the negative
    binomial (NB2) slope per decade as a check where the dispersion exceeds 1.5 (moment estimate of the NB dispersion, IRLS), and the
    flag nb_applied."""
    Y = np.atleast_2d(np.asarray(Y, np.float64))
    years = np.asarray(years, np.float64)
    x = years - years.mean()
    m, ny = Y.shape
    assert ny == x.size, (Y.shape, x.size)
    full = np.all(np.isfinite(Y), axis=1)
    slope = np.full(m, np.nan)
    mu = np.full((m, ny), np.nan)
    if full.any():
        slope[full] = poisson_slopes(Y[full], x)
        # fitted means from a per-row refit (cheap; the slope is the vectorised one)
        for i in np.flatnonzero(full):
            _, _, mu[i] = _poisson_fit_row(Y[i], x)
    for i in np.flatnonzero(~full):
        _, slope[i], mu[i] = _poisson_fit_row(Y[i], x)
    slope_dec = slope * 10.0
    if not details:
        return slope_dec
    with np.errstate(invalid="ignore", divide="ignore"):
        n_ok = np.isfinite(Y).sum(axis=1)
        disp = np.nansum((Y - mu) ** 2 / mu, axis=1) / np.maximum(n_ok - 2, 1)
        alpha = np.nansum(((Y - mu) ** 2 - mu) / mu ** 2, axis=1) / np.maximum(n_ok - 2, 1)
    nb_slope = np.full(m, np.nan)
    nb_applied = disp > NB_DISPERSION_CHECK
    for i in np.flatnonzero(nb_applied):
        nb_slope[i] = 10.0 * _nb_slope_row(Y[i], x, max(float(alpha[i]), 1e-8))
    return {"slope_per_decade": slope_dec, "dispersion": disp, "nb_slope_per_decade": nb_slope, "nb_applied": nb_applied,
            "nb_alpha": np.where(nb_applied, np.maximum(alpha, 1e-8), np.nan), "n_years": n_ok}


def trend_permutation(Y, years, rng, B=999):
    """Trend significance (spec 4.7): the shared water-year permutation (the same year permutation for every mouth) of the annual
    series, slopes recomputed with count_trend_slopes, two-sided p = [1 + #{b: |slope_b| >= |slope_obs|}] / (B + 1) per mouth.
    Returns (p, slopes_null (B x m)); field significance follows from field_tests(|slope_obs|, |slopes_null|)."""
    Y = np.atleast_2d(np.asarray(Y, np.float64))
    years = np.asarray(years, np.float64)
    obs = count_trend_slopes(Y, years)
    ny = Y.shape[1]
    null = np.empty((B, Y.shape[0]))
    for b in range(B):
        perm = rng.permutation(ny)
        null[b] = count_trend_slopes(Y[:, perm], years)
    with np.errstate(invalid="ignore"):
        p = (1.0 + (np.abs(null) >= np.abs(obs)[None, :]).sum(axis=0)) / (B + 1.0)
    p[~np.isfinite(obs)] = np.nan
    return p, null


def _tie_term(Y):
    """sum t (t-1)(2t+5) over tie groups, per row. Copied from companion reconstruction script 30 (tie_term)."""
    out = np.zeros(Y.shape[0])
    ys = np.sort(Y, axis=1)
    for i in range(Y.shape[0]):
        _, cnt = np.unique(ys[i], return_counts=True)
        cnt = cnt[cnt > 1]
        if cnt.size:
            out[i] = (cnt * (cnt - 1) * (2 * cnt + 5)).sum()
    return out


def mann_kendall(Y, hr=True, block=3000):
    """Y (m, n). Returns dict with S, Z, p (HR-corrected when hr and lag-1 significant), p_raw, rho1, hr_applied, sen (units per year),
    var0. Pairwise differences are formed in row blocks to bound memory. Copied from companion reconstruction script 30 (mann_kendall, Hamed and Rao
    1998 lag-1 correction) with the pairwise index arrays IU, LAG, tt built here for the given n instead of at module level; the
    Hamed and Rao check of spec 4.7."""
    Y = np.atleast_2d(np.asarray(Y, np.float64))
    m, n = Y.shape
    IU = np.triu_indices(n, 1); LAG = (IU[1] - IU[0]).astype(np.float64)
    tt = np.arange(n, dtype=np.float64)
    Z95 = stats.norm.ppf(0.975)
    S = np.zeros(m); sen = np.zeros(m)
    for a in range(0, m, block):
        b = min(m, a + block)
        D = Y[a:b, IU[1]] - Y[a:b, IU[0]]
        S[a:b] = np.sign(D).sum(1)
        D /= LAG[None, :]
        sen[a:b] = np.median(D, axis=1)
        del D
    var0 = n * (n - 1) * (2 * n + 5) / 18.0 - _tie_term(Y) / 18.0
    detr = Y - sen[:, None] * tt[None, :]
    rk = stats.rankdata(detr, axis=1)
    rc = rk - rk.mean(1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        rho1 = (rc[:, :-1] * rc[:, 1:]).sum(1) / (rc ** 2).sum(1)
    lo_b = (-1.0 - Z95 * math.sqrt(n - 2)) / (n - 1); hi_b = (-1.0 + Z95 * math.sqrt(n - 2)) / (n - 1)
    sig = np.isfinite(rho1) & ((rho1 < lo_b) | (rho1 > hi_b))
    corr = np.where(sig & hr, 1.0 + 2.0 * (n - 3) * rho1 / n, 1.0)
    corr = np.clip(corr, 0.1, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        def zp(var):
            z = np.where(S > 0, (S - 1) / np.sqrt(var), np.where(S < 0, (S + 1) / np.sqrt(var), 0.0))
            z = np.where(var > 0, z, 0.0)
            return z, 2.0 * stats.norm.sf(np.abs(z))
        Z0, p0_ = zp(var0); Zc, pc_ = zp(var0 * corr)
    return dict(S=S, Z=Zc, p=pc_, Z_raw=Z0, p_raw=p0_, rho1=rho1, hr_applied=(sig & hr).astype(np.int8), sen=sen, var0=var0)


def _mk_S(y):
    n = y.size
    iu = np.triu_indices(n, 1)
    return float(np.sign(y[iu[1]] - y[iu[0]]).sum())


def _block_len_select(y, lo=MK_BLOCK_RANGE[0], hi=MK_BLOCK_RANGE[1]):
    """Smallest block length in lo..hi at which the lag-1 autocorrelation of the non-overlapping block means is not significant at 0.05
    (Anderson bound, as in the Hamed and Rao step of script 30); hi when every length is significant."""
    n = y.size
    for L in range(lo, hi + 1):
        nb = n // L
        if nb < 4:
            return L
        bm = y[:nb * L].reshape(nb, L).mean(axis=1)
        c = bm - bm.mean()
        den = (c ** 2).sum()
        if den <= 0:
            return L
        r1 = (c[:-1] * c[1:]).sum() / den
        z = stats.norm.ppf(0.975)
        lo_b = (-1.0 - z * math.sqrt(nb - 2)) / (nb - 1)
        hi_b = (-1.0 + z * math.sqrt(nb - 2)) / (nb - 1)
        if lo_b <= r1 <= hi_b:
            return L
    return hi


def _mk_S_rows(Y):
    """Mann-Kendall S of every row of Y (replicates x years), the vectorised _mk_S (spec 4.7)."""
    n = Y.shape[1]
    iu = np.triu_indices(n, 1)
    return np.sign(Y[:, iu[1]] - Y[:, iu[0]]).sum(axis=1)


def mann_kendall_block_bootstrap(y, rng, B=999, block_len=None, scheme="moving"):
    """Mann-Kendall checks of spec 4.7. (i) Block bootstrap (Önöz and Bayazit 2012): blocks of L years resampled with replacement and
    concatenated to the record length n, S recomputed, two-sided p_block = [1 + #{b: |S_b| >= |S_obs|}] / (B + 1). scheme "moving"
    (default since the fix round, item F6): overlapping blocks, each replicate drawing ceil(n / L) block starts with
    rng.integers(0, n - L + 1, ceil(n / L)); scheme "nonoverlapping" (v1): the floor(n / L) consecutive blocks drawn with
    rng.integers(0, nb, ceil(n / L)). block_len None = 5 years (MK_BLOCK_LEN_DEFAULT); "design_rule" = the design's smallest length of
    2 to 5 years without significant lag-1 autocorrelation of block means (_block_len_select; tester size 0.1025 at Gaussian AR(1)
    0.4 with non-overlapping blocks, kept for the record); or an integer. The rule's choice is always reported as block_len_rule.
    (ii) The Hamed and Rao (1998) corrected test copied from companion reconstruction script 30 (mann_kendall: S, Z, p_hr, p_raw, rho1, hr_applied,
    Sen slope per year). Measured sizes of both checks: OPEN_DEFAULTS["mann_kendall_block_bootstrap"]."""
    assert scheme in MK_SCHEMES, scheme
    y = np.asarray(y, np.float64)
    ok = np.isfinite(y)
    y = y[ok]
    n = y.size
    if n < 6:
        return {"S": np.nan, "p_block": np.nan, "p_hr": np.nan, "p_raw": np.nan, "block_len": np.nan, "block_len_rule": np.nan,
                "scheme": scheme, "B": B, "n": int(n)}
    L_rule = _block_len_select(y)
    if block_len is None:
        L = MK_BLOCK_LEN_DEFAULT
    elif isinstance(block_len, str):
        assert block_len == "design_rule", block_len
        L = L_rule
    else:
        L = int(block_len)
    L = max(1, min(L, n))
    S_obs = _mk_S(y)
    need = int(math.ceil(n / L))
    Yb = np.empty((B, n))
    if scheme == "moving":
        offs = np.arange(L)
        for b in range(B):
            starts = rng.integers(0, n - L + 1, need)
            Yb[b] = y[(starts[:, None] + offs[None, :]).ravel()[:n]]
    else:
        nb = n // L
        blocks = y[:nb * L].reshape(nb, L)
        for b in range(B):
            pick = rng.integers(0, nb, need)
            Yb[b] = blocks[pick].ravel()[:n]
    S_null = _mk_S_rows(Yb) if B else np.zeros(0)
    p_block = (1.0 + (np.abs(S_null) >= abs(S_obs)).sum()) / (B + 1.0)
    mk = mann_kendall(y[None, :])
    return {"S": S_obs, "p_block": float(p_block), "block_len": int(L), "block_len_rule": int(L_rule), "scheme": scheme, "B": int(B),
            "n": int(n), "S_null": S_null, "Z_hr": float(mk["Z"][0]), "p_hr": float(mk["p"][0]), "p_raw": float(mk["p_raw"][0]),
            "rho1": float(mk["rho1"][0]), "hr_applied": int(mk["hr_applied"][0]), "sen_per_year": float(mk["sen"][0])}


def lmf_annual(pairs, hp, qwin, uQ, month, cal):
    """Annual LMF (spec 4.7 dependence change): joint count per water year (water year of t_H of the one-to-one pairs) over the
    month-matched expected count, sum over the H cluster peaks hp of that year of P(Q_win > u_Q | month of the peak), the monthly
    probabilities from all days of the window (the stationary baseline). One mouth: pairs (n_pairs x 3 with t_H first) or the t_H
    array, hp the H cluster peak days, qwin the Q window maxima per day, uQ the Q threshold, month per day. NaN where the expected
    count is 0. Fed to count_trend_slopes."""
    pairs = np.asarray(pairs)
    tH = pairs[:, 0] if pairs.ndim == 2 else pairs
    hp = np.asarray(hp, np.int64)
    month = np.asarray(month, np.int64)
    qwin = np.asarray(qwin, np.float64)
    exc = np.where(np.isfinite(qwin), qwin > uQ, False).astype(np.float64)
    p_mon = np.zeros(13)
    for mo in range(1, 13):
        d = month == mo
        if d.any():
            p_mon[mo] = exc[d].mean()
    expected = counts_per_year(hp, cal, weights=p_mon[month[hp]]) if hp.size else np.zeros(cal.ny)
    nj = counts_per_year(tH.astype(np.int64), cal) if tH.size else np.zeros(cal.ny)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(expected > 0, nj / expected, np.nan)


def split_test(stat_by_year, halves, rng, B=999):
    """Split test (spec 4.7): difference of the mean annual statistic between the second and the first half of the water years
    (halves from Calendar.split_halves), whole water years permuted between the halves B times, two-sided
    p = [1 + #{b: |d_b| >= |d_obs|}] / (B + 1)."""
    s = np.asarray(stat_by_year, np.float64)
    first, last = (np.asarray(h, bool) for h in halves)
    ok = np.isfinite(s)
    if (ok & first).sum() < 2 or (ok & last).sum() < 2:
        return np.nan
    labels = np.where(last, 1, 0)[ok]
    v = s[ok]

    def d_of(lab):
        return v[lab == 1].mean() - v[lab == 0].mean()

    d_obs = d_of(labels)
    null = np.array([d_of(labels[rng.permutation(v.size)]) for _ in range(B)])
    return float((1.0 + (np.abs(null) >= abs(d_obs)).sum()) / (B + 1.0))


def moving_windows(stat_by_year, width=20):
    """Descriptive moving windows (spec 4.7): nanmean of the annual statistic over every run of `width` consecutive water years
    (1-D input gives ny - width + 1 values; mouths x years gives mouths x windows)."""
    s = np.asarray(stat_by_year, np.float64)
    one = s.ndim == 1
    s = np.atleast_2d(s)
    ny = s.shape[1]
    nw = ny - width + 1
    if nw <= 0:
        out = np.full((s.shape[0], 0), np.nan)
    else:
        with np.errstate(invalid="ignore"):
            out = np.stack([np.nanmean(s[:, k:k + width], axis=1) for k in range(nw)], axis=1)
    return out[0] if one else out


def sea_slope_summary(slopes, w, sea, seas=None):
    """Sea summaries of trends (spec 4.7): block-weighted mean of the mouth slopes per sea and nationally, not summed counts.
    Returns {scope: {slope, n_mouths, sum_w}}."""
    slopes = np.asarray(slopes, np.float64)
    w = np.asarray(w, np.float64)
    sea = np.asarray(sea)
    out = {}
    names = ["national"] + (sorted(set(sea.tolist())) if seas is None else list(seas))
    for name in names:
        mask = np.ones(slopes.size, bool) if name == "national" else (sea == name)
        mask &= np.isfinite(slopes) & np.isfinite(w)
        sw = float(w[mask].sum())
        out[name] = {"slope": float((w[mask] * slopes[mask]).sum() / sw) if sw > 0 else np.nan, "n_mouths": int(mask.sum()), "sum_w": sw}
    return out


def member_agreement(slopes):
    """Reportable trend (spec 4.7, D4): MERRA-2 and ERA5 agree in sign on W2 and MERRA-2 agrees in sign between W1 and W2, with no zero
    or NaN slope. slopes: dict with keys merra2_W1, merra2_W2, era5_W2 (scalars or arrays). Returns sign_agree_members_W2,
    sign_agree_windows_merra2, trend_reportable (bool or bool arrays)."""
    a = np.asarray(slopes["merra2_W1"], np.float64)
    b = np.asarray(slopes["merra2_W2"], np.float64)
    c = np.asarray(slopes["era5_W2"], np.float64)
    fin = np.isfinite(a) & np.isfinite(b) & np.isfinite(c)
    sa, sb, sc = np.sign(a), np.sign(b), np.sign(c)
    members = fin & (sb == sc) & (sb != 0)
    windows = fin & (sa == sb) & (sa != 0)
    both = members & windows
    if a.ndim == 0:
        return {"sign_agree_members_W2": bool(members), "sign_agree_windows_merra2": bool(windows), "trend_reportable": bool(both)}
    return {"sign_agree_members_W2": members, "sign_agree_windows_merra2": windows, "trend_reportable": both}


def _exceedance_counts_per_year(X, u, cal, r_runs=None):
    """Per water year and column: exceedance days above u (NaN a non-exceedance) or, with r_runs, runs-declustered clusters
    (exceedances separated by fewer than r_runs non-exceedance days share a cluster)."""
    X = np.asarray(X, np.float64)
    one = X.ndim == 1
    X = np.atleast_2d(X.T).T if one else X
    u = np.broadcast_to(np.asarray(u, np.float64), (X.shape[1],))
    e = np.where(np.isfinite(X), X > u[None, :], False)
    if r_runs is not None and r_runs > 0:
        r = int(r_runs)
        recent = np.zeros_like(e)
        for k in range(1, r + 1):
            recent[k:] |= e[:-k]
        e = e & ~recent                                   # cluster starts
    out = np.stack([np.bincount(cal.yi, weights=e[:, j].astype(np.float64), minlength=cal.ny) for j in range(X.shape[1])], axis=1)
    return out[:, 0] if one else out


def h4b_counts(H_TWL, H_TWLd, uH=None, cal=None, p=0.95, r_runs=None):
    """H4b (spec 4.7, RQ4): annual counts of H above u_H(0.95) on TWL and on TWLd per water year (ny x mouths, or ny for one mouth);
    uH None uses each series' own empirical p-quantile over the valid days (numpy linear, as col_quantile), a tuple (uH_TWL, uH_TWLd)
    gives both, a single array applies to both. Exceedance days by default; runs-declustered clusters with r_runs. The slope
    difference and its paired water-year bootstrap interval follow from count_trend_slopes and paired_difference_band."""
    A = np.asarray(H_TWL, np.float64)
    Bd = np.asarray(H_TWLd, np.float64)
    if uH is None:
        with np.errstate(invalid="ignore"):
            uA, uB = np.nanquantile(A, p, axis=0), np.nanquantile(Bd, p, axis=0)
    elif isinstance(uH, tuple):
        uA, uB = uH
    else:
        uA = uB = uH
    return _exceedance_counts_per_year(A, uA, cal, r_runs), _exceedance_counts_per_year(Bd, uB, cal, r_runs)


# ================================================================================================ RQ5 (H5a, H5b) and lag physics (4.2)
def cohen_kappa(a, b):
    """Cohen's kappa (RQ5 H5a) between two boolean classifications (BH significant or not for MERRA-2 and GloFAS v4 at the paired
    set-A mouths): (p_o - p_e) / (1 - p_e); NaN when p_e = 1 and the classes disagree, 1 when both are constant and equal."""
    a = np.asarray(a, bool)
    b = np.asarray(b, bool)
    assert a.shape == b.shape
    n = a.size
    if n == 0:
        return np.nan
    po = float((a == b).mean())
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    if pe >= 1.0:
        return 1.0 if po == 1.0 else np.nan
    return float((po - pe) / (1.0 - pe))


def cohen_kappa_bootstrap(T_boot_a, T_boot_b, null_a, null_b, alpha=ALPHA_FDR, level=BAND_LEVEL):
    """Kappa interval (RQ5, design section 9): in every bootstrap replicate the local p of each member is recomputed against the fixed
    observed null (local_p), the BH classes redrawn (bh_local at alpha) and kappa recomputed; percentile interval at `level`.
    T_boot_*: replicates x mouths; null_*: B x mouths. Returns kappa_boot, lo, hi."""
    Ta = np.asarray(T_boot_a, np.float64)
    Tb = np.asarray(T_boot_b, np.float64)
    kb = np.array([cohen_kappa(bh_local(local_p(Ta[r], null_a), alpha), bh_local(local_p(Tb[r], null_b), alpha)) for r in range(Ta.shape[0])])
    lo, hi = _percentiles(kb, level)
    return {"kappa_boot": kb, "lo": lo, "hi": hi, "level": level, "B": int(Ta.shape[0])}


def _ols_coef(X, y, j):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(beta[j])


def did_flag_permutation(delta, dam_flag, upland, dor, rng, B=999, alternative="less", scheme="freedman_lane"):
    """H5b difference in differences (RQ5): Delta = chi_GloFAS(0.95) - chi_member(0.95) per paired mouth; statistic = coefficient of
    the flag in the least-squares fit Delta ~ 1 + flag + DOR; strata = terciles of log upland area among the paired mouths; p from B
    permutations within strata; one-sided lower-tail p (H5b: Delta lower at flagged mouths) and the two-sided p. NaN DOR is read as 0.
    Permutation scheme (deviation 5 of the module docstring): "freedman_lane" (default; Freedman and Lane 1983, Anderson and Legendre
    1999) fits the reduced model Delta ~ 1 + DOR, permutes its residuals within strata, adds them back to the reduced fit and refits the
    full model with the observed design matrix, so the collinearity of flag and DOR (DOR is 0 at every unflagged mouth) is kept under
    the null; "flag" permutes the flag labels within strata with DOR fixed, the literal design reading, which is anti-conservative
    whenever DOR is a function of the flag (builder's check: size about 0.4 at 0.05 under no effect). Returns did_coef, did_p_perm
    (the `alternative` p), did_p_perm_two_sided, did_p_perm_lower, delta_flagged_mean, delta_unflagged_mean, n_flagged, n_unflagged,
    strata (tercile id per mouth), n_strata, scheme, B, coef_null."""
    assert scheme in ("freedman_lane", "flag"), scheme
    d = np.asarray(delta, np.float64)
    f = np.asarray(dam_flag, np.float64)
    up = np.asarray(upland, np.float64)
    dr = np.asarray(dor, np.float64)
    dr = np.where(np.isfinite(dr), dr, 0.0)
    ok = np.isfinite(d) & np.isfinite(f) & np.isfinite(up)
    d, f, up, dr = d[ok], f[ok], up[ok], dr[ok]
    n = d.size
    lu = np.log(np.maximum(up, 1e-9))
    q = np.quantile(lu, [1 / 3, 2 / 3]) if n >= 3 else np.array([np.inf, np.inf])
    strata = (lu > q[0]).astype(np.int64) + (lu > q[1]).astype(np.int64)
    groups = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    X = np.stack([np.ones(n), f, dr], axis=1)
    c_obs = _ols_coef(X, d, 1) if n >= 4 else np.nan
    if scheme == "freedman_lane":
        Xr = np.stack([np.ones(n), dr], axis=1)
        br, *_ = np.linalg.lstsq(Xr, d, rcond=None)
        fit_r = Xr @ br
        resid = d - fit_r
    null = np.empty(B)
    for b in range(B):
        if scheme == "freedman_lane":
            e = resid.copy()
            for idx in groups:
                e[idx] = resid[idx][rng.permutation(idx.size)]
            null[b] = _ols_coef(X, fit_r + e, 1)
        else:
            fp = f.copy()
            for idx in groups:
                fp[idx] = f[idx][rng.permutation(idx.size)]
            Xb = X.copy()
            Xb[:, 1] = fp
            null[b] = _ols_coef(Xb, d, 1)
    if not np.isfinite(c_obs):
        p_low = p_two = np.nan
    else:
        p_low = (1.0 + (null <= c_obs).sum()) / (B + 1.0)
        p_two = (1.0 + (np.abs(null) >= abs(c_obs)).sum()) / (B + 1.0)
    flagged = f > 0.5
    return {"did_coef": float(c_obs), "did_p_perm": float(p_low if alternative == "less" else p_two), "did_p_perm_lower": float(p_low),
            "did_p_perm_two_sided": float(p_two), "delta_flagged_mean": float(d[flagged].mean()) if flagged.any() else np.nan,
            "delta_unflagged_mean": float(d[~flagged].mean()) if (~flagged).any() else np.nan, "n_flagged": int(flagged.sum()),
            "n_unflagged": int((~flagged).sum()), "strata": strata, "n_strata": int(len(groups)), "B": int(B),
            "alternative": alternative, "scheme": scheme, "coef_null": null}


def spearman_block_permutation(x_block, y_block, rng, B=999):
    """Lag physics (spec 4.2): Spearman correlation of the block-mean l_c with log upland area and with travel time, computed on blocks
    and tested by permuting the blocks of y; two-sided p = [1 + #{b: |rho_b| >= |rho_obs|}] / (B + 1)."""
    x = np.asarray(x_block, np.float64)
    y = np.asarray(y_block, np.float64)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = x.size
    if n < 4:
        return {"rho": np.nan, "p_perm": np.nan, "n_blocks": int(n), "B": int(B)}
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rho = float(np.corrcoef(rx, ry)[0, 1])
    null = np.array([np.corrcoef(rx, ry[rng.permutation(n)])[0, 1] for _ in range(B)])
    p = (1.0 + (np.abs(null) >= abs(rho)).sum()) / (B + 1.0)
    return {"rho": rho, "p_perm": float(p), "n_blocks": int(n), "B": int(B)}


# ================================================================================================ validation helpers (5.2)
def haversine_km(lat1, lon1, lat2, lon2):
    """Great-circle distance in km (the haversine of scripts 67 and 68 with EARTH_DIAMETER_KM); helper of episodes (spec 5.2)."""
    la1, lo1, la2, lo2 = (np.radians(np.asarray(v, np.float64)) for v in (lat1, lon1, lat2, lon2))
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return EARTH_DIAMETER_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def episodes(events, days=2, km=50):
    """Episodes (spec 5.2): events within +-days and km of each other merged by single linkage (union-find over every qualifying pair);
    events: dict with day (int day index or ordinal), lat, lon, or an array n x 3 in that order. Returns the episode id per event
    (0, 1, ... in order of first appearance)."""
    if isinstance(events, dict):
        day = np.asarray(events["day"], np.float64)
        lat = np.asarray(events["lat"], np.float64)
        lon = np.asarray(events["lon"], np.float64)
    else:
        arr = np.asarray(events, np.float64)
        day, lat, lon = arr[:, 0], arr[:, 1], arr[:, 2]
    n = day.size
    parent = np.arange(n)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n):
        close = np.flatnonzero((np.abs(day - day[i]) <= days))
        close = close[close > i]
        if close.size == 0:
            continue
        dist = haversine_km(lat[i], lon[i], lat[close], lon[close])
        for j in close[dist <= km]:
            ri, rj = find(i), find(int(j))
            if ri != rj:
                parent[max(ri, rj)] = min(ri, rj)
    roots = np.array([find(i) for i in range(n)])
    _, ids = np.unique(roots, return_inverse=True)
    # renumber in order of first appearance
    seen, remap, out = {}, {}, np.empty(n, np.int64)
    for i in range(n):
        r = int(ids[i])
        if r not in remap:
            remap[r] = len(remap)
        out[i] = remap[r]
    return out


def month_pools(x, month):
    """Sorted pools of the valid values of x per calendar month (list index 0 to 11 for months 1 to 12), for month_percentile
    (month-conditional percentiles of spec 5.2)."""
    x = np.asarray(x, np.float64)
    month = np.asarray(month, np.int64)
    return [np.sort(x[(month == mo) & np.isfinite(x)]) for mo in range(1, 13)]


def month_percentile(pools, mo, value):
    """Month-conditional empirical percentile (share of the month's valid values <= value); NaN for a NaN value or an empty pool
    (spec 5.2 hit rule)."""
    pool = pools[int(mo) - 1]
    if pool.size == 0 or not np.isfinite(value):
        return np.nan
    return float(np.searchsorted(pool, value, side="right") / pool.size)


def _window_max(x, t, window):
    a, b = max(0, t - window), min(x.size, t + window + 1)
    seg = x[a:b]
    seg = seg[np.isfinite(seg)]
    return float(seg.max()) if seg.size else np.nan


def hit_rule(Q, H, day, month_pct, window=1, p=0.95):
    """Hit rule (spec 5.2): month-conditional percentiles of Q and of H (S and TWLd, given as a dict name -> series or one series
    named H), each the maximum over the event day +-window d, in the calendar month of the event day; a hit when the percentile
    reaches p; a joint hit when Q and the water-level series both reach p. month_pct: dict with "month" (calendar month per day) and
    optionally "pools" {name: month_pools(...)} ("Q" and each H name; built here when absent, pass them for many episodes).
    Returns pct_Q, hit_Q and pct_<name>, hit_<name>, joint_hit_<name> per water-level series, plus month and day."""
    Q = np.asarray(Q, np.float64)
    Hd = H if isinstance(H, dict) else {"H": H}
    month = np.asarray(month_pct["month"], np.int64)
    pools = month_pct.get("pools") or {}
    if "Q" not in pools:
        pools["Q"] = month_pools(Q, month)
    t = int(day)
    mo = int(month[t])
    out = {"day": t, "month": mo, "window": window, "p": p}
    out["pct_Q"] = month_percentile(pools["Q"], mo, _window_max(Q, t, window))
    out["hit_Q"] = bool(np.isfinite(out["pct_Q"]) and out["pct_Q"] >= p)
    for name, h in Hd.items():
        h = np.asarray(h, np.float64)
        if name not in pools:
            pools[name] = month_pools(h, month)
        pct = month_percentile(pools[name], mo, _window_max(h, t, window))
        out["pct_%s" % name] = pct
        out["hit_%s" % name] = bool(np.isfinite(pct) and pct >= p)
        out["joint_hit_%s" % name] = bool(out["hit_Q"] and out["hit_%s" % name])
    month_pct["pools"] = pools
    return out


def chance_random_dates(episode, rng, n=1000, **ctx):
    """Chance of a joint hit (spec 5.2): n random dates in the same calendar month within +-2 years of the episode year (drawn with
    replacement from the window's days meeting both conditions), the hit rule applied to each, the share of joint hits returned.
    episode: dict with "day" (day index of the episode date) and, there or in ctx, Q, H (one water-level series), month and year
    (calendar month and year per day), optionally pools (as in hit_rule), window (1) and p (0.95), years (2)."""
    def g(k, default=None):
        return episode[k] if k in episode else ctx.get(k, default)

    t = int(g("day"))
    Q = np.asarray(g("Q"), np.float64)
    H = np.asarray(g("H"), np.float64)
    month = np.asarray(g("month"), np.int64)
    year = np.asarray(g("year"), np.int64)
    window, p, span = int(g("window", 1)), float(g("p", 0.95)), int(g("years", 2))
    mp = {"month": month, "pools": g("pools") or {}}
    cand = np.flatnonzero((month == month[t]) & (np.abs(year - year[t]) <= span))
    if cand.size == 0:
        return np.nan
    draws = cand[rng.integers(0, cand.size, n)]
    uniq, inv = np.unique(draws, return_inverse=True)
    hit_u = np.array([hit_rule(Q, H, int(d), mp, window, p)["joint_hit_H"] for d in uniq], np.float64)
    return float(hit_u[inv].mean())


def poisson_binomial_expectation(p_list):
    """Exact Poisson binomial expectation and distribution (check of 5.2, the method of companion reconstruction script 63 with the +-1 d window):
    expectation = sum p_i; pmf of the number of hits by convolution of the Bernoulli pmfs (length n + 1)."""
    p = np.asarray(p_list, np.float64)
    p = p[np.isfinite(p)]
    pmf = np.array([1.0])
    for pi in p:
        pmf = np.convolve(pmf, np.array([1.0 - pi, pi]))
    return float(p.sum()), pmf


def episode_permutation_p(hits, chance, rng, B=999):
    """Episode-level p of the hit rate against chance (spec 5.2, reading of design section 9): in every replicate each episode draws one
    hit at its chance probability; p = [1 + #{b: rate_b >= rate_obs}] / (B + 1)."""
    h = np.asarray(hits, np.float64)
    c = np.asarray(chance, np.float64)
    ok = np.isfinite(h) & np.isfinite(c)
    h, c = h[ok], c[ok]
    if h.size == 0:
        return np.nan
    rate_obs = h.mean()
    rates = (rng.random((B, h.size)) < c[None, :]).mean(axis=1)
    return float((1.0 + (rates >= rate_obs).sum()) / (B + 1.0))


__all__ = [
    "Calendar", "counts_per_year", "local_p", "replicate_p", "excess_ratio", "interannual_ratio", "block_weights", "pooled_excess",
    "pooled_excess_null_p", "pooled_excess_band", "pooled_excess_inner", "bh_fdr", "bh_local", "field_tests", "sea_contrasts_wald",
    "rotation_permutation", "n_eff_from_bootstrap", "paired_difference_band", "materiality", "tau_at_lag_aligned", "shift_series",
    "injection_reorder", "power_study", "poisson_slopes", "count_trend_slopes", "trend_permutation", "mann_kendall",
    "mann_kendall_block_bootstrap", "lmf_annual", "split_test", "moving_windows", "sea_slope_summary", "member_agreement",
    "h4b_counts", "cohen_kappa", "cohen_kappa_bootstrap", "did_flag_permutation", "spearman_block_permutation", "haversine_km",
    "episodes", "month_pools", "month_percentile", "hit_rule", "chance_random_dates", "poisson_binomial_expectation",
    "episode_permutation_p", "null_variants_meta", "OPEN_DEFAULTS", "MASTER_SEED", "KIND", "log",
]
