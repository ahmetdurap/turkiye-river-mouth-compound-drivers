"""runner.py  Run configuration, gates, series loading, the replicate engine and the table writers of p2lib (this study, compound flood
drivers at the river mouths of Türkiye).

Purpose
  The runner layer of the code design (review/p2_code_design_v2.md, section 7) shared by the drivers 79 (P2), 80 (P3), 81 (P4) and
  82 (synthetic bench): the one-factor-at-a-time sensitivity grid of spec 4.8 (RunConfig, PRIMARY, sensitivity_grid), the replicate
  counts and levers of compute plan K1 read from code/p2_compute_plan_g1_v5_2026-09-25.json (load_plan; the v1 file is the record of
  G1-5 as accepted, v2 to v4 are kept), the schedule D9 gate and the G2 gate
  (gate_real_data, gate_g2, require_unlocked), the structure-only inspection of a series file (inspect_structure, compare_structure),
  the series loader (load_series, Series), the replicate seeds of design 2.5 (rng_for), the chunked, resumable replicate engine on a
  fixed pool of spawn worker processes (EnginePool, run_replicates) with the P2 and P3 worker tasks, the P3 toolkit wiring of the
  jrp module (make_p3_toolkit, pack_p3, unpack_p3), the materiality rule and the rerun trigger of 4.8 and 4.9 (sensitivity_verdict,
  screen_and_rerun), and the csv and _meta.json writers with the table schemas of spec sections 0 and 6 (write_table, base_meta).

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  4.8 (sensitivity grid S00 to S41, materiality), 4.9 and D19 (compute plan K1 levers p2_secondary_b199, p3_qs_b199, p3_tk_b199;
  fixed pool of 2 workers; replicate-level seeding; checkpoints below 1 GB, resumable), section 0 and 6 (table names), section 8
  (D9 and G2 gates), 2.1 to 2.5 and 3.1 to 3.7 as read by the loader (windows W1 and W2, water years, sets A, B, C, the lagoon
  variant and the dam strata of D1, D5 and G1-1, sea labels of D2, blocks of 3.7, the whole-date screen and its station-only
  sensitivity of D11, the İzmit availability of G1-3), D4 (member runs), D12 (replicate counts).

Schedule D9 and the gate
  D9 is met from 11 September 2026, the date the author reported the companion reconstruction submission (spec r7, recorded again in r8; record
  p2_config.D9), so a real run is started with --paper1-submitted 2026-09-11. The gate stays as a flag check: no dependence
  statistic, copula, joint return period or validation statistic is computed on the real series in a run started without the flag.
  gate_real_data refuses a real input without --paper1-submitted YYYY-MM-DD (GateError, exit code 2
  in the drivers); load_series raises D9GateError for any real input that the gate has not unlocked in this process, so no statistic
  can be computed on real Q or water-level values by mistake. inspect_structure is the only function that opens the real series
  in a process the gate has not unlocked; it returns keys, dtypes, shapes, mask sums, NaN counts and calendar bounds, never a value array. A
  synthetic input is any file under the session scratch folder (p2_config.SCRATCH), the durable bench root p2_config.BENCH or
  code/p2lib/tests/fixtures whose bytes are not those of a registered real series; its outputs may go only to SCRATCH/p2bench,
  p2_config.BENCH or code/p2lib/tests/fixtures, never to tables/. Since the audit fix of 12 September 2026 the gate also compares the
  size and the SHA-256 of the input with the registered real series (REAL_SERIES), so a byte copy of the real series inside a
  synthetic folder is refused without --paper1-submitted whatever its path.

Inputs
  code/p2_compute_plan_g1.json (plan K1); a series file with the keys of cache/p2_mouth_series_v2.npz; the master table
  (tables/p2_outlets_master_v4.csv, or the file of the same name beside a synthetic series), the tide p99 table, the GESLA gauge
  list, the catalogue files and the HydroRIVERS attributes, all through p2_config (real) or beside the synthetic series (bench).

Outputs
  Replicate chunks (p2_<phase>_<config_id>_<kind>_chunk<k>_b<b0>to<b1>_v1.npz with a _timing.json beside) in the cache folder of the
  run; csv tables with _meta.json through write_table; log lines in logs/p2lib_runner.log (counts, timings and file names only,
  never a value of a series).

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  from p2lib import runner as R
  gate = R.gate_real_data(series_path, paper1_submitted=None, out_root=SCRATCH + "/p2bench/run1")
  cfg = R.PRIMARY; S = R.load_series(series_path, cfg, phase="P2")
  with R.EnginePool(2) as pool:
      A, info = R.run_replicates(pool, spec, B=999, chunk=100, cache_dir=cache, resume=True)
  R.write_table(rows, "p2_dependence_mouth_v1.csv", meta, out_root, gate)

Copied code: none. The library modules events, inference, marginals_copulas, jrp, common_events and common_jrp are imported and
never modified. Thin adapters added here where an interface was missing (reported in the task report and in ADAPTERS below):
  1. boot_calendar: an inference.Calendar on the drawn water-year positions with years_drawn, so that one object serves
     events.mouth_chain (S17 covariate) and the inner N1 and N3 nulls of a bootstrap replicate (common_events.resampled_calendar has
     no null index methods).
  2. power_rng_path and the p2_power task: inference.power_study called with one injection per call and a seed path that maps the
     call's local injection and effect indices to the global ones, so the 300 injections run on the worker pool with the seeds of a
     single call.
  3. p3_build_samples: the SampleSet of common_jrp built from the events kernels (dependence thresholds, declustering, conditional
     samples, one-to-one pairs), the build_samples callable the jrp toolkit needs.
  4. fit_pair_with_mode: marginals_copulas.fit_pair followed, for the copula sensitivities S29 and S30, by select_family on the
     restricted family class (tail-dependent only, tail-independent only).
  5. sample_taus: the N1 tau of the conditional samples on the return-period variable (TWLd), the admissibility null of P3, without
     the lag search of the full chain (the same definitions as events.mouth_chain, checked equal in the tests).

Audit fix round (12 September 2026; previous version code/_prev/p2lib_runner_pre_auditfix_2026-09-12.py)
  A1 gate_real_data compares the size and the SHA-256 of the input with the registered real series (registered_real_series,
     matches_registered_series) and refuses a match arriving without --paper1-submitted whatever the path (audit: the D9 gate
     classified real against synthetic by resolved path alone, with no content check).
  A2 A durable synthetic bench root (p2_config.BENCH, a bench/ folder inside the workspace) beside the session root
     SCRATCH/p2bench: SYNTHETIC_ROOTS holds the three writable synthetic roots and is_synthetic_path, gate_real_data and write_table
     read that tuple (audit: the only writable synthetic roots were session bound). tables/ stays refused for a synthetic input.
  A3 No bytecode and no numba cache inside the workspace: sys.dont_write_bytecode and PYTHONDONTWRITEBYTECODE are set at import and
     NUMBA_CACHE_DIR points at p2_config.NUMBA_CACHE; both travel to every worker process through THREAD_ENV.
  A4 Table schemas: the score-test columns of spec 4.1 and 4.4 in p2_jrp_v1.csv (the check was computed inside marginal_model and
     discarded), the moving-window columns of spec 4.7 in p2_dependence_trend_v1.csv, and qr_method in p2_jrp_nonstationary_v1.csv.
  A5 The N3 and N3b variants are named once (N3_PER_YEAR, N3B_RANDOM_GROUPS), used by null_index and carried into every meta by
     inference.null_variants_meta; both remain author decisions (PROVISIONAL n3_definition and n3b_variant).
  A6 screen_and_rerun takes the bounded mouth-level trigger of the audit as an option (mouth_p, mouth_share), off by default and
     always reported as a diagnostic; the sea-level reading of spec 4.9 stays the default with its reason in OPEN_DEFAULTS.

Blocking-item round (12 September 2026; previous version code/_prev/p2lib_runner_pre_blockingfix_2026-09-12.py). The six items of
review/p2_code_readiness_v1.md section 8 are closed here and in the drivers:
  B1 driver 80 resolves the P2 tables and the P2 cache separately (--p2-tables, --p2-cache, --p2-root as the shorthand) and refuses
     a run without the P2 tau null (that file is not edited here; see 80_p2_run_jrp.py).
  B2 N3 primary reading: N3_PER_YEAR is False, so the analysis default is the spec 4.3 reading, one shift per replicate shared by
     all water years. The per-water-year draw of the fix round stays as the named sensitivity configuration S42 through the new
     analysis field RunConfig.n3_variant, so it carries its own row of p2_sensitivity_v1.csv. E_storm and H1s rest on the spec
     reading. The measured sizes of both readings are in inference.OPEN_DEFAULTS['n3'] and in every meta.
  B3 The inner N1 null of the P3 bootstrap is an explicit lever of plan K1: B_inner_boot comes from the plan file
     (code/p2_compute_plan_g1_v2_2026-09-12.json, lever p3_inner_null_b50, inner null in the first 50 of 1,000 bootstrap replicates
     at the headline rivers, reduction factor 20) instead of defaulting to the full bootstrap, which breached the 48 h limit of D19.
  B4 Event levels: no code change; PROVISIONAL['event_levels'] now carries the exact sentence spec 4.4 is to take in r8.
  B5 Mann-Kendall block bootstrap: inference.py and its tests carry the calibration; no runner change.
  B6 Schedule D9 is met from 11 September 2026 (spec r7). p2_config.D9 records it, base_meta writes that record into every output
     meta beside the G0, G1 and G1R records, whose D9 lines are the state at those gates and are not rewritten.
  B7 (house keeping) The bench root falls back to the durable workspace root when the session scratch folder is gone, and
     PYTHONPYCACHEPREFIX joins the no-bytecode rule of A3.

Records round (14 September 2026; previous version code/_prev/p2lib_runner_pre_r8records_2026-09-14.py). No analysis change, no
change of a seed, a count, a schema or a gate:
  R1 The docstring paragraph on D9 and the inspect_structure docstring no longer read as if D9 blocked the run (spec r8, pre-run
     decision 5).
  R4 PLAN_PATH names code/p2_compute_plan_g1_v3_2026-09-14.json: the inner-null lever p3_inner_null_b50 is unchanged (50 of
     1,000), but its cost is measured again. The P3 bootstrap runs jrp.N_INNER = 99 inner replicates also in the bench (the bench
     option --N-inner 19 reaches driver 79 only), and the inner null runs only at the headline rivers, so the v2 record (about
     54.2 h at 2 workers for the full schedule) was overstated; on the corrected cost the full schedule fits the 48 h limit (about
     40.7 h at 2 workers on the accepted K1 projection), the lever stays applied and the count is for the author (spec r8, pre-run
     decision 2). OPEN_DEFAULTS inner_null_schedule and the load_plan fallback note say so.
  R2 Bench roots: driver 82 now defaults to the durable root p2_config.BENCH inside the workspace and takes --scratch for the session
     root SCRATCH/p2bench; BENCH_ROOT_DEFAULT stays the root of the unit tests (the session root when that folder exists). A later
     session names its own scratch folder through P2_SCRATCH (p2_config). OPEN_DEFAULTS bench_roots and caches say so.
  R3 The cache rules (no bytecode, NUMBA_CACHE_DIR, PYTHONPYCACHEPREFIX) are also set in p2lib/__init__.py, because the test modules
     import p2lib.events before this module; the lines below stay for a process that imports runner first.

Verification-fix round (14 September 2026; previous version code/_prev/p2lib_runner_pre_verifyfix_2026-09-14.py). No estimator,
seed, count or schema column of an existing statistic changed:
  V1 The statistic list of the materiality rule of spec 4.8 is recorded as OPEN_DEFAULTS["sensitivity_statistics"]: pooled log E
     and the BH-significant share are read for the N1-kind null and for the N3-kind null, so the storm-scale sensitivities (S28, S42)
     move rows of p2_sensitivity_v1.csv (driver 79 v4 writes them; the verifier found every S42 row at diff 0). COLUMN_DOC names
     the statistics and the new columns null_kind and n3_variant. SPEC names revision r9, which records the reading.
  V3 Inner-null count gate. The premise of the lever p3_inner_null_b50 (the full schedule breaches 48 h) is false on the corrected
     cost of plan v3, so the count is for the author and no real P3 run may start before the author decides. load_plan now reads
     inner_null_schedule.author_decision (absent in plan v3, so None), and gate_inner_null_count refuses a real P3 run
     (InnerNullCountAwaitingAuthor, exit 2 in driver 80) until a plan version records the author's count and the run applies that
     count. Synthetic runs are unaffected and record the state in their meta. OPEN_DEFAULTS["inner_null_schedule"] carries the
     corrected cost range and the gate.

Readiness record v2 (14 September 2026; previous version code/_prev/p2lib_runner_pre_codereadyv2_2026-09-14.py). No estimator, seed,
count, schema column or gate changed:
  C1 PLAN_PATH names code/p2_compute_plan_g1_v4_2026-09-14.json, which is plan v3 with the author's count of the inner N1 null
     recorded in inner_null_schedule.author_decision (date 2026-09-12, B_inner_boot 50): the task of the code-readiness round named
     the reduced schedule of the bench as a decision already settled by the author, to be applied and not asked again, and the task of
     the readiness record v2 restated it. gate_inner_null_count is unchanged: it now lets a real P3 run start with 50 and refuses any
     other count. The reason given with the decision (a full-schedule cost of about 54.2 h) stays superseded; plan v4 records the cost
     over the seven bench runs that timed the inner null and the rerun share at which each count reaches the 48 h limit (about 31 to
     34 % for the full schedule, about 39 % for 50 of 1,000). OPEN_DEFAULTS["inner_null_schedule"] says so. To change the count: a
     plan v5 with the new author_decision and PLAN_PATH pointed at it.

Gate G2 round (25 September 2026; previous version code/_prev/p2lib_runner_prev_g2planv5.py). No estimator, seed, schema column or
gate logic changed:
  G2 At gate G2 (chat of 25 September 2026) the author decided GO with the storm-scale wording and set the count of the inner N1
     null of the P3 bootstrap to 1,000 of 1,000, the full count. The count 50 that plan v4 records as an author decision of 12
     September 2026 was not the author's (review/erratum_plan_v4_inner_null_label_2026-09-24.md; resolved in
     review/erratum_plan_v4_inner_null_resolved_2026-09-25.md). PLAN_PATH now names code/p2_compute_plan_g1_v5_2026-09-25.json
     (p2_config OUTPUTS COMPUTE_PLAN_G1_V5; writer code/108_p2_plan_v5_inner_null_author.py), which is plan v4 with
     inner_null_schedule set to lever p3_inner_null_full, B_inner_boot 1000, reduction factor 1.0, share 1.0 and author_decision
     {date 2026-09-25, B_inner_boot 1000}; the v4 schedule, its mislabelled decision and every cost record are kept inside it, and
     plans v1 to v4 stay on disk unchanged. load_plan reads v5 as it read v4, so driver 80 applies B_inner_boot 1000 by default, and
     gate_inner_null_count, unchanged in logic, now lets a real P3 run start with 1000 and refuses 50 or any other count. The
     refusal message for a plan without a decision names the lever of that plan instead of the fixed name p3_inner_null_b50. SPEC
     names spec r11, which records the Gate G2 decision. OPEN_DEFAULTS["inner_null_schedule"] gains the G2 sentence. Script 93
     (Figure S1) still reads plan v4 for its replicate counts, which are the same in v5 (open item).

Created 12 September 2026 (P2 code build, runner and drivers).
"""
import csv
import datetime
import hashlib
import io
import json
import math
import multiprocessing as mp
import os
import platform
import re
import sys
import time
from dataclasses import dataclass, field, fields, replace

sys.dont_write_bytecode = True                                     # audit fix A3: no .pyc inside the workspace
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")              # inherited by the spawn workers and by driver subprocesses

_CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402

os.environ.setdefault("NUMBA_CACHE_DIR", C.NUMBA_CACHE)            # audit fix A3: numba .nbc and .nbi into the scratch folder
os.makedirs(C.NUMBA_CACHE, exist_ok=True)                          # set before p2lib.events imports numba below
os.environ.setdefault("PYTHONPYCACHEPREFIX", C.PYCACHE_PREFIX)     # B7: any bytecode a child interpreter still writes goes there
os.makedirs(C.PYCACHE_PREFIX, exist_ok=True)

import numpy as np  # noqa: E402

import p2lib  # noqa: E402
from p2lib import events as E  # noqa: E402
from p2lib import inference as I  # noqa: E402
from p2lib import common_jrp as CJ  # noqa: E402

__version__ = "runner v7 (25 September 2026, gate G2: plan v5 with the author's inner-null count 1,000)"
SPEC = ("design_spec_paper2_2026-09-11_r11.md sections 0, 4.8, 4.9, 6, 8 and the Gate G2 decision (25 September 2026); D9 (met 11 "
        "September 2026), D12, D19; G1-5")
DESIGN = "review/p2_code_design_v2.md sections 2 and 7"
LOGFILE = C.LOGS + "/p2lib_runner.log"
MASTER_SEED = int(p2lib.MASTER_SEED)
PHASE = dict(p2lib.PHASE)
KIND = dict(p2lib.KIND)
BENCH_ROOT = C.SCRATCH + "/p2bench"                            # session bench root (disposable with the session)
BENCH_ROOT_DURABLE = C.BENCH                                  # audit fix A2: durable bench root inside the workspace (bench/)
FIXTURES_ROOT = C.CODE + "/p2lib/tests/fixtures"
SYNTHETIC_ROOTS = (BENCH_ROOT, BENCH_ROOT_DURABLE, FIXTURES_ROOT)   # the only roots a synthetic run may write to
BENCH_ROOT_DEFAULT = BENCH_ROOT if os.path.isdir(C.SCRATCH) else BENCH_ROOT_DURABLE   # B7: durable root when the session root is gone
# R2 (14 September 2026): BENCH_ROOT_DEFAULT is the root of the unit tests; driver 82 defaults to BENCH_ROOT_DURABLE (--scratch for
# BENCH_ROOT), so a bench run and its synthetic input survive the session whatever the state of the scratch folder.
N3_PER_YEAR = False            # B2: the spec 4.3 reading, one N3 shift per replicate, is the analysis default (RunConfig.n3_variant
                               # 'per_replicate'); the per-water-year draw of audit fix A5 is the sensitivity configuration S42
N3B_RANDOM_GROUPS = True       # audit fix A5: N3b swaps each (water year, month) group with probability one half (open)
N3_VARIANTS = {"per_replicate": False, "per_water_year": True}      # RunConfig.n3_variant -> Calendar.n3_index(per_year=...)
PLAN_PATH = C.OUTPUTS["COMPUTE_PLAN_G1_V5"]                   # G2 (25 September 2026): plan K1 v5, the author's count 1,000 (v1 to v4 kept)
REAL_SERIES = (C.OUTPUTS["MOUTH_SERIES_V2"], C.OUTPUTS["MOUTH_SERIES"])
CHUNK_LIMIT_BYTES = 1 << 30                                   # checkpoints below 1 GB (D19)
THREAD_ENV = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
                               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")}
THREAD_ENV["PYTHONDONTWRITEBYTECODE"] = "1"                   # audit fix A3: workers write no .pyc inside the workspace
THREAD_ENV["NUMBA_CACHE_DIR"] = C.NUMBA_CACHE                 # audit fix A3: worker numba caches into the scratch folder
THREAD_ENV["PYTHONPYCACHEPREFIX"] = C.PYCACHE_PREFIX          # B7: and any bytecode a worker still writes
DASHES = ("\u2013", "\u2014")

ADAPTERS = {
    "boot_calendar": "inference.Calendar on the drawn water-year positions with years_drawn (serves events.mouth_chain and the inner "
                     "null indices of a bootstrap replicate)",
    "power_rng_path": "inference.power_study with one injection per call; the seed path maps (INJECT, 0, 0) to (INJECT, j, e) and "
                      "(N1, b, 1000) to (N1, b, 1000 (e + 1) + j), the seeds of a single call with all injections",
    "p3_build_samples": "common_jrp.SampleSet from the events kernels (col_quantile, runs_peaks, intervals_peaks, conditional_samples, "
                        "window_max, match_pairs)",
    "fit_pair_with_mode": "marginals_copulas.fit_pair, then select_family on the tail-dependent or tail-independent families for S29 "
                          "and S30",
    "sample_taus": "Kendall tau-b of S_H and S_Q on the return-period variable (N1 admissibility null of P3) without the lag search",
}

PROVISIONAL = {
    "one_cm_criterion": "spec 3.2 (a): the 1 cm criterion is read per station (clim_median_range_below_1cm of "
                        "tables/p2_mean_level_check_v1.csv, rows of type mouth, one flag per distinct P1 station) and reported as counts "
                        "per sea; provisional (open at G1)",
    "msl_monthly_sensitivity": "S13 (TWLd plus monthly mean sea level) is a switch on the p2_config key MSL_MONTHLY; no data set is "
                               "registered, so the configuration is skipped with the logged reason (open item, G1)",
    "skew_surge_sensitivity": "S12 (skew surge) is a switch on the p2_config key SKEW_SURGE; no series is registered, so the "
                              "configuration is skipped with the logged reason",
    "level_term": "L_ref over water years 2020 to 2023 and the partial water years 1979 and 2024 taking the L_y of 1980 and 2023, as "
                  "stored in series v2 (awaiting the author's confirmation, spec r6 item 6); TWLd is read as stored and the level term "
                  "is never recomputed",
    "s17_bootstrap_covariate": "events.OPEN_DEFAULTS['time_varying_threshold'] (drawn source water years); the design owner is to "
                               "confirm",
    "n3_definition": "B2 (12 September 2026): the primary N3 is the spec 4.3 reading, one shift per replicate shared by all water "
                     "years and all mouths (RunConfig.n3_variant 'per_replicate', N3_PER_YEAR False, "
                     "inference.Calendar.n3_index per_year=False), so E_storm and hypothesis H1s rest on the spec sentence. The "
                     "per-water-year draw of audit fix A5 is the named sensitivity configuration S42 (factor 'null', level 'N3 "
                     "shift per water year'), which carries its own row of p2_sensitivity_v1.csv. Measured sizes of the two "
                     "readings on stationary H (inference OPEN_DEFAULTS 'n3'): 0.0925 for the spec reading against a bound of "
                     "0.0698 (about 6 effective null values) and 0.073 for the per-water-year draw, so the primary N3 is liberal "
                     "and the sensitivity row states by how much",
    "n3b_variant": "N3b with random groups (each water-year month swapped with probability one half), the variant a replicate ensemble "
                   "needs; conservative under independence (inference OPEN_DEFAULTS 'n3b'); the author chooses the variant",
    "field_test_primary_form": "inclusive forms of spec 4.3 (b) and design 4.3 (c) primary; randomised tie-break forms reported beside "
                               "and primary only after the author's approval",
    "event_levels": "x_T at T = 1 and 2 years (lam T = lam and 2 lam), the reading of spec 4.4 applied by marginals_copulas and jrp. "
                    "B4 (12 September 2026): no code change is needed, and the sentence of spec 4.4 is to read in revision r8 "
                    "\"Event levels: x_T at T = 1 and 2 years (lambda T = lambda and 2 lambda), the 1-year and 2-year levels.\" That "
                    "is what H3 and section 4.6 require (the 1-year event-level pair is the primary evaluation level) and what the "
                    "code applies; the literal wording \"x_T at lambda T = 1 and 2\" would make the first level x_T = u. The literal "
                    "values stay in the output as lamT_1 and lamT_2 and are not used",
}

OPEN_DEFAULTS = {
    "synthetic_input": "a series file under p2_config.SCRATCH, the durable bench root p2_config.BENCH or code/p2lib/tests/fixtures "
                       "is synthetic; every other path is real and needs --paper1-submitted (D9). Audit fix A1: the gate also "
                       "compares the size and the SHA-256 of the input with the registered real series (REAL_SERIES) and treats a "
                       "match as real whatever the path, so a byte copy of the real series in a synthetic folder is refused",
    "bench_roots": "writable synthetic roots: SCRATCH/p2bench (session, disposable), p2_config.BENCH (bench/ inside the workspace, "
                   "durable) and code/p2lib/tests/fixtures; tables/ is refused for a synthetic input and every other root for a real "
                   "one (audit fix A2). R2 (14 September 2026): driver 82 writes its run folder under p2_config.BENCH by default and "
                   "under SCRATCH/p2bench only with --scratch; the unit tests write under BENCH_ROOT_DEFAULT (the session root when it "
                   "exists, else p2_config.BENCH); a later session names its own scratch folder with the environment variable "
                   "P2_SCRATCH, which p2_config refuses inside the workspace",
    "caches": "sys.dont_write_bytecode, PYTHONDONTWRITEBYTECODE, NUMBA_CACHE_DIR = p2_config.NUMBA_CACHE and PYTHONPYCACHEPREFIX = "
              "p2_config.PYCACHE_PREFIX are set at import of p2lib (package __init__, R3 of 14 September 2026, because the test "
              "modules import p2lib.events before runner) and of runner, and passed to every worker through THREAD_ENV, so no .pyc, "
              ".nbc or .nbi file of the library is written inside the workspace (audit fix A3; the caches written before the fixes "
              "were moved to code/_prev/pycache_pre_auditfix_2026-09-12, pycache_pre_blockingfix_2026-09-12 and "
              "pycache_pre_r8records_2026-09-14). The one exception Python itself imposes: the bytecode of the first project module "
              "an interpreter imports is written before any project line runs, unless the interpreter was started with -B or "
              "PYTHONDONTWRITEBYTECODE=1, which the documented commands carry",
    "seeds": "rng_for(MASTER_SEED, phase, seed_config_int, kind, b, sub) = default_rng(SeedSequence(MASTER_SEED, spawn_key=(phase, "
             "seed_config_int, kind, b, sub))); config_int = int(SHA-1(canonical JSON of the analysis fields)[:8], 16); a sensitivity "
             "run of a driver invocation draws every kind with the primary's config_int (paired_with), so replicate b of the "
             "primary and of the sensitivity use the same year draw where their calendars agree",
    "seed_subs": "sub 0 for the replicate index of a null or bootstrap; inner nulls of bootstrap replicate b: sub 2 k (N1) and 2 k + 1 "
                 "(N3), k the inner replicate; observed P3 draws: kind OBS, b 0, sub = 1024 x kind code of the jrp draw + its sub; P3 "
                 "bootstrap draws: kind of the jrp draw, b, sub of the jrp draw",
    "chunks": "100 replicates per chunk file named by its replicate range; a chunk is refused on resume when its config_int, "
              "seed_config_int, kind, range, MASTER_SEED or spec hash differ; without --resume an existing chunk is refused; a longer "
              "run (rerun at full B) reuses every complete chunk of the screening run and writes the partial one under its new range",
    "depth_schedule": "P2 nulls and bootstrap: depth full for b < B_secondary (199), nj for b >= B_secondary (lever "
                      "p2_secondary_b199); P3 bootstrap: T_K and the second pair for b < B_secondary (levers p3_tk_b199, p3_qs_b199)",
    "member_B": "B per member run from compute plan K1 (tables/p2_compute_trial_v2.csv): MERRA-2 W2 at 199 for N1, N3 and bootstrap; "
                "ERA5 W2, GloFAS W1 and W2 at 999 (N1) and 1,000 (bootstrap) with N3 at 199; sensitivities screened at 199 and "
                "rerun at 999 and 1,000",
    "materiality_pairing": "paired replicate differences where the sensitivity shares the primary's window and resampling unit; "
                           "otherwise the replicate arrays are independent and the difference band is taken index-wise over "
                           "independent draws (rule text 'unpaired')",
    "rerun_trigger": "material (4.8), or a sea-level p (pooled E N1 p per sea and national, the Wald p of pooled log E) in [0.02, "
                     "0.10] (design section 9 item 39). The sea-level reading is used because with 59 mouths a mouth-level trigger "
                     "fires for every configuration and breaks the 20 % rerun share of plan K1; the bounded mouth-level trigger of "
                     "the audit (a rerun when at least a share mouth_share of mouths has a local p in [0.02, 0.10]) is implemented "
                     "in screen_and_rerun, is off by default and is reported as a diagnostic reason, and the author is to state the "
                     "chosen reading in spec 4.9 (audit fix A6). V1 (14 September 2026): the material verdicts now include the "
                     "storm-scale statistics pooled_E_storm and bh_share_N3 (OPEN_DEFAULTS sensitivity_statistics)",
    "dropped_mouths": "a mouth whose configured water-level variable is missing in the whole window (İzmit TWLd, ST, STcorr, S_p3, "
                      "TWLd_p3; G1-3) is dropped from that configuration with a dropped_reason row",
    "calendar_unit": "S05: complete calendar years inside the window (1982 to 2023 in W1, 1998 to 2022 in W2) become the resampling "
                     "unit; the calendar is built on calendar_year",
    "record_years_jrp": "the extrapolation flag of jrp uses 43 water years in W1 and 26 in W2 (jrp.RECORD_YEARS), also under S05",
    "travel_time": "travel time = DIST_UP_KM / 86.4 d (1 m s-1 along the longest upstream path, HydroRIVERS attributes read through "
                   "p2_config.P1_HYRIV_ATTRS)",
    "power_coverage": "the power study of spec 4.3 runs for the primary and for every member run of the same driver invocation that "
                      "carries a null ensemble (S01 MERRA-2 W2, S02 ERA5 W2, S03 and S04 where requested); each row carries the "
                      "member and window of its own configuration and the meta lists the configurations that ran (audit fix, driver "
                      "79 ran the primary alone)",
    "moving_windows": "descriptive 20-water-year moving windows of spec 4.7 are written as row_type moving_window rows of "
                      "p2_dependence_trend_v1.csv (window_start_wy, window_end_wy, window_width_wy, nj_mean_20wy, lmf_mean_20wy), "
                      "per scope from the block-weighted annual mean over the mouths of that scope (audit fix; "
                      "inference.moving_windows was implemented and never called)",
    "trend_mouth_rows": "mouth-level trend rows are written for the primary and for the member runs S01 and S02, each keyed by its "
                        "own config_id, so the member agreement rule of 4.7 and D4 reads three sets of mouth slopes (audit fix)",
    "score_test_columns": "the Northrop and Coleman (2014) score test that marginal_model computes on the observed fit is written to "
                          "p2_jrp_v1.csv as score_test_p_selected_<var>, score_test_lowest_not_rejected_p_<var> and "
                          "score_test_agrees_cv_<var> for the discharge and the water-level variable of the pair (audit fix; the "
                          "check was computed and discarded)",
    "sensitivity_table_completeness": "p2_sensitivity_v1.csv is written twice in a run folder: driver 79 writes the P2 rows with "
                                      "sensitivity_rows_complete false and driver 80 writes the P2 rows plus the P3 rows with "
                                      "sensitivity_rows_complete true; both metas carry configs_included (audit fix)",
    "field_test_primary_form": "the primary p_field_count of p2_dependence_field_v1.csv is the ensemble form with denominator "
                               "(B + 1) in which every member of the (B + 1)-member ensemble is scored against the other B members "
                               "(inference.field_tests); the literal form of spec 4.3 (b), [1 + #{b' != b: T >= T_b,i}] / B, is the "
                               "replicate-level p that builds K_b (inference.replicate_p). The author is to name the primary form in "
                               "spec 4.3 (b) (audit item)",
    "test_entry_points": "the suite of code/p2lib/tests runs either as the design's command (PYTHONDONTWRITEBYTECODE=1 python -m pytest code/p2lib/tests -q -p no:cacheprovider, the two flags keeping pytest caches out of the workspace; "
                         "pytest 9.1.1 was installed into the project interpreter on 12 September 2026, so that command now runs) or "
                         "through the standalone runners that every test module carries, collected by "
                         "python -B code/p2lib/tests/run_all_tests.py (the same test functions, one summary, "
                         "logs/p2lib_tests_all.log), which stays the fallback for an interpreter without pytest. R3 (14 "
                         "September 2026): code/p2lib/tests/pytest.ini sets -p no:cacheprovider, so the plain form python -m "
                         "pytest code/p2lib/tests -q writes no .pytest_cache, and p2lib/__init__.py keeps the library bytecode and "
                         "numba caches out of the workspace; the plain form still writes the bytecode of p2lib/__init__.py itself, "
                         "which PYTHONDONTWRITEBYTECODE=1 prevents",
    "inner_null_schedule": "B3 (12 September 2026): the inner N1 null of the P3 bootstrap (99 replicates at the headline rivers, "
                           "spec 4.3 and D12) runs in the first B_inner_boot of the B_boot bootstrap replicates, not in all of them. "
                           "B_inner_boot comes from the plan file as the lever p3_inner_null_b50 (50 of 1,000, reduction factor 20), "
                           "the schedule the bench measured (5 of 99). Reason recorded on 12 September 2026: the full schedule was "
                           "costed at about 54.2 h at 2 workers against the 48 h limit of spec 4.9 and D19. R4 (14 September 2026): "
                           "that cost was overstated (driver 80 runs 99 inner replicates in the bench too, and the inner null runs "
                           "only at the headline rivers); measured again from the bench timings, the full schedule adds about 6.7 h "
                           "single process (3.4 h at 2 workers, 40.7 h in total on the accepted K1 projection) and the lever about "
                           "0.6 h, so both fit the limit; the lever stays applied and the count is for the author (spec r8, pre-run "
                           "decision 2). Record: code/p2_compute_plan_g1_v3_2026-09-14.json (v1 and v2 kept) and every output meta "
                           "(levers_applied.inner_null, inner_null_schedule). The bands that use it are A_null_inner. V3 (14 "
                           "September 2026, verification-fix round): the lever has no D19 justification on the corrected cost, and it "
                           "cuts the A_null_inner bands from 1,000 to 50 bootstrap replicates against the reading of design 2.7 and "
                           "D12. Measured again from the five bench runs that timed it (29.5 to 42.9 s per bootstrap replicate at the "
                           "6 headline rivers of the bench), the full schedule adds 3.3 to 4.8 h at 2 workers with the plan v3 method "
                           "(40.6 to 42.2 h in total on the accepted K1 projection of 37.31 h), and at most 8.1 h (46.6 h in total on "
                           "the slowest bench rebuild) when the second pair is charged in every replicate; every reading stays inside "
                           "48 h. The count therefore awaits the author: gate_inner_null_count refuses a real P3 run until a plan version "
                           "records the author's decision (inner_null_schedule.author_decision with the date and B_inner_boot) and the "
                           "run applies that count; plan v3 carries no decision. If the author does not reaffirm 50 of 1,000, plan v4 "
                           "sets B_inner_boot 1000 (v1 to v3 kept) and spec r10 records the choice. C1 (14 September 2026, readiness "
                           "record v2): the task of the code-readiness round of 12 September 2026 had named the reduced schedule as a "
                           "decision already settled by the author, to be applied and not asked again, and the task of the readiness "
                           "record v2 restated it unchanged; code/p2_compute_plan_g1_v4_2026-09-14.json records that decision "
                           "(inner_null_schedule.author_decision, date 2026-09-12, B_inner_boot 50) with the reason as given and its "
                           "superseded status, so the gate lets a real P3 run start with 50 and refuses any other count. Plan v4 also "
                           "measures the cost over the seven bench runs that timed the inner null (28.2 to 42.9 s per bootstrap "
                           "replicate at 6 headline rivers): 50 of 1,000 gives 37.6 to 37.7 h and the full schedule 40.5 to 42.2 h "
                           "at 2 workers on the accepted K1 projection at the 20 % rerun share; because screen_and_rerun has no cap "
                           "and the storm-scale verdicts of spec r9 item 1 may raise the share (5.1 h at 2 workers per 10 percentage "
                           "points), the 48 h limit is reached at a rerun share of about 31 to 34 % with the full schedule and about "
                           "39 % with 50 of 1,000 (inner_null_schedule.rerun_share_headroom). A different count needs a plan v5. "
                           "G2 (25 September 2026, gate G2): the count 50 of plan v4 was not an author decision (review/erratum_plan_"
                           "v4_inner_null_label_2026-09-24.md); at gate G2 the author chose the full count, 1,000 of 1,000. "
                           "code/p2_compute_plan_g1_v5_2026-09-25.json records it (lever p3_inner_null_full, B_inner_boot 1000, "
                           "reduction factor 1.0, author_decision date 2026-09-25) with the v4 schedule and every cost record kept, "
                           "PLAN_PATH names it, and the gate lets a real P3 run start only with 1000; about 40.7 to 42.2 h in total "
                           "at 2 workers on the accepted K1 projection (projected_wall_hours_with_inner_null_v5), inside 48 h",
    "sensitivity_statistics": "V1 (14 September 2026, verification-fix round; spec r9): the sea summaries of the materiality rule of "
                              "spec 4.8 are read as pooled log E for each null family the configuration carries, pooled adjusted tau, and "
                              "the share of BH-significant mouths for each null family: pooled_E (against the mean of the N1-kind null: N1, "
                              "or N2 under S27), pooled_tau_adj, bh_share_N1 (N1-kind null), pooled_E_storm (against the mean of the "
                              "N3-kind null: N3 with the configuration's n3_variant, or N3b under S28) and bh_share_N3 (N3-kind null); "
                              "the ratio statistics use the paired water-year bootstrap interval of the log difference and the 20 % "
                              "threshold, the shares the 10 percentage point rule; each row carries null_kind and n3_variant. Written "
                              "for every configuration that carries the null, so the null-factor sensitivities S27, S28 and S42 can move "
                              "a row (before this round the storm-scale statistics were not compared and every S42 and S28 row was "
                              "diff 0 by construction). Every verdict enters the rerun trigger of 4.9, so the storm-scale verdicts may "
                              "raise the rerun share above the 20 % of plan K1; that share is known only after the real P2 run. The P3 "
                              "statistic median log A_null of driver 80 is unchanged",
    "d9_schedule": "D9 is met from 11 September 2026, the date the author reported the companion reconstruction submission to the Journal of "
                   "Hydrology (design_spec_paper2_2026-09-11_r7.md, section 'companion reconstruction submission and D9'; record p2_config.D9). A "
                   "real run therefore passes --paper1-submitted 2026-09-11, which the gate validates and every meta records. The "
                   "schedule_D9 lines of the G0, G1 and G1R records are the state at those gates and are kept unchanged (B6)",
}

# ------------------------------------------------------------------------------------------------ errors


class GateError(RuntimeError):
    """A gate of spec section 8 refused the run (D9, G2 or the output root rule)."""


class D9GateError(GateError):
    """Schedule D9: a real series without --paper1-submitted, or an attempt to read real values before the gate."""


class OutputRootError(GateError):
    """Outputs of a synthetic input outside SCRATCH/p2bench or tests/fixtures, or of a real input outside tables/."""


class InnerNullCountAwaitingAuthor(GateError):
    """V3: a real P3 run before the author's decision on the inner-null count is recorded in the plan (or with another count)."""


class ChunkMismatchError(RuntimeError):
    """A checkpoint chunk on disk does not match the replicate specification."""


class ChunkExistsError(RuntimeError):
    """A checkpoint chunk exists and --resume was not given (never overwrite)."""


class EngineInterrupted(RuntimeError):
    """The test hook stop_after_chunks stopped the engine after writing the allowed number of new chunks."""


class SwitchSkipped(RuntimeError):
    """A sensitivity switch (S12 skew surge, S13 monthly mean sea level) has no registered data set."""


_LOG = None


def log(msg):
    """Timestamped line appended to logs/p2lib_runner.log (design 2.10)."""
    global _LOG
    if _LOG is None:
        _LOG = C.logger(LOGFILE)
    _LOG(msg)


# ------------------------------------------------------------------------------------------------ plan K1 (G1-5)
def load_plan(path=PLAN_PATH):
    """Replicate counts, levers, CV grid, rerun share, worker pool and projections of compute plan K1
    (code/p2_compute_plan_g1_v5_2026-09-25.json since gate G2, 25 September 2026; any plan version through path; spec 4.9, D12, D19,
    G1-5). Returns a dict (the drivers record it in every meta).
    B3: the file also carries the inner-null lever of the P3 bootstrap, read here as B_inner_boot with its definition, cost and
    reduction factor; a plan file without that block (the v1 file of 11 September 2026) falls back to the full bootstrap, and the
    fallback is flagged in inner_null['from_plan']."""
    with open(path, encoding="utf-8") as f:
        plan = json.load(f)
    rc = plan["replicate_counts_at_spec_values"]
    sec = plan["secondary_statistics_at_reduced_B"]
    inner = plan.get("inner_null_schedule")
    b_inner = int(inner["B_inner_boot"]) if inner else int(rc["bootstrap"])
    inner_rec = dict(inner) if inner else {"B_inner_boot": b_inner, "from_plan": False,
                                           "note": "no inner_null_schedule block in this plan file: the inner null would run in "
                                                   "every bootstrap replicate (about 40.7 h in total at 2 workers on the accepted "
                                                   "K1 projection, measured again on 14 September 2026; plan v3)"}
    inner_rec.setdefault("from_plan", True)
    inner_rec["author_decision"] = (inner or {}).get("author_decision")      # V3: None until a plan version records it
    return {
        "B_inner_boot": b_inner, "inner_null": inner_rec,
        "plan_key": plan["plan_key"], "decision": plan["decision"]["id"], "decision_date": plan["decision"]["date"],
        "B_null": int(rc["N1"]), "B_N2": int(rc["N2"]), "B_N3": int(rc["N3"]), "B_boot": int(rc["bootstrap"]),
        "B_tnull": int(rc["T_AND_null_median"]), "B_screen": int(rc["sensitivity_screening"]),
        "B_rerun_null": int(rc["sensitivity_rerun_nulls"]), "B_rerun_boot": int(rc["sensitivity_rerun_bootstraps"]),
        "B_pcvm": int(rc["parametric_cramer_von_mises_headline_rivers"]), "n_inj": int(rc["power_injections_per_effect_size"]),
        "B_secondary": int(sec["B"]),
        "levers": sorted(list(sec["levers"].keys()) + ([inner_rec["lever"]] if inner_rec.get("lever") else [])),
        "lever_definitions": dict({k: v["definition"] for k, v in sec["levers"].items()},
                                  **({inner_rec["lever"]: inner_rec["definition"]} if inner_rec.get("lever") else {})),
        "cv_candidates": int(plan["cv_threshold_grid"]["candidates"]), "cv_draws": int(plan["cv_threshold_grid"]["posterior_draws"]),
        "rerun_share": float(plan["sensitivity_reruns"]["rerun_share_of_screened_sensitivities"]),
        "workers": int(plan["workers"]["processes"]), "speedup_min": dict(plan["workers"]["speedup_min"]),
        "projected_wall_hours": plan["projected_wall_hours"], "N_inner": int(p2lib.N_INNER), "M_mult": int(p2lib.M_MULT),
        "n_inj_full": int(p2lib.N_INJ_FULL), "path": os.path.abspath(path),
    }


def gate_inner_null_count(gate, k1, applied_B_inner_boot, logf=None):
    """V3 (14 September 2026): the inner-null count gate of a P3 run. The count of the inner N1 null of the P3 bootstrap (lever
    p3_inner_null_b50 of plan v3, 50 of 1,000) awaited the author, because the corrected cost removed its D19 reason (C1: plan v4
    records the author's count of 12 September 2026, 50, so a real run that applies 50 passes and any other count is refused). A real run
    (gate.real) is refused with InnerNullCountAwaitingAuthor unless the plan in use records the author's decision in
    inner_null_schedule.author_decision (a dict with a valid "date" YYYY-MM-DD and "B_inner_boot") and the run applies exactly that
    count. A synthetic run passes. Returns the record written into the meta. G2 (25 September 2026): with plan v5 (PLAN_PATH) the
    author's count is 1000 (gate G2), so a real run with 1000 passes and 50 is refused; the logic is unchanged, and the refusal
    message for a plan without a decision names the lever of that plan."""
    logf = logf or log
    inner = k1.get("inner_null") or {}
    dec = inner.get("author_decision")
    rec = {"real": bool(gate.real), "applied_B_inner_boot": int(applied_B_inner_boot), "plan_B_inner_boot": int(k1.get("B_inner_boot", -1)),
           "plan_file": os.path.basename(str(k1.get("path", ""))), "author_decision": dec}
    if not gate.real:
        rec["state"] = ("synthetic run: the gate does not apply; the count of the plan (%d) awaits the author's decision"
                        % rec["plan_B_inner_boot"] if not dec else "synthetic run: the gate does not apply; author decision recorded")
        return rec
    if not isinstance(dec, dict) or not dec.get("date") or dec.get("B_inner_boot") is None:
        msg = ("inner-null count gate (V3): a real P3 run is refused until the author decides the count of the inner N1 null of the P3 "
               "bootstrap. Plan file %s applies %d of %d replicates (lever %s) but records no author_decision; on the "
               "corrected cost every count from 50 to 1,000 fits the 48 h limit (spec r9). Record the author's count in a new plan "
               "version (inner_null_schedule.author_decision with date and B_inner_boot, as plan v5 of 25 September 2026 records "
               "for 1000), point runner.PLAN_PATH at it and run again" % (rec["plan_file"], rec["plan_B_inner_boot"],
                                                                                         int(k1.get("B_boot", 1000)),
                                                                                         inner.get("lever") or "not named in the plan"))
        logf(msg)
        raise InnerNullCountAwaitingAuthor(msg)
    try:
        datetime.date.fromisoformat(str(dec["date"]))
    except ValueError:
        raise InnerNullCountAwaitingAuthor("inner-null count gate (V3): author_decision.date %r is not YYYY-MM-DD" % (dec["date"],))
    if int(dec["B_inner_boot"]) != int(applied_B_inner_boot) or int(dec["B_inner_boot"]) != rec["plan_B_inner_boot"]:
        msg = ("inner-null count gate (V3): the author decided B_inner_boot %d on %s, but this run applies %d (plan %d); a real P3 run "
               "applies the decided count" % (int(dec["B_inner_boot"]), dec["date"], int(applied_B_inner_boot), rec["plan_B_inner_boot"]))
        logf(msg)
        raise InnerNullCountAwaitingAuthor(msg)
    rec["state"] = "real run: the author's count %d (decided %s) is applied" % (int(dec["B_inner_boot"]), dec["date"])
    return rec


# ------------------------------------------------------------------------------------------------ paths and gates (D9, G2)
def _norm(p):
    return os.path.normcase(os.path.realpath(os.path.abspath(str(p))))


def _inside(p, root):
    p, root = _norm(p), _norm(root)
    return p == root or p.startswith(root.rstrip("\\/") + os.sep)


def is_synthetic_path(path):
    """True for a file under the session scratch folder, the durable bench root p2_config.BENCH or code/p2lib/tests/fixtures
    (OPEN_DEFAULTS 'synthetic_input'). Audit fix A2 added the durable root; the content check of matches_registered_series decides
    the gate beside this path rule, so a byte copy of a registered real series in one of these folders is still refused."""
    return any(_inside(path, r) for r in (C.SCRATCH, BENCH_ROOT_DURABLE, FIXTURES_ROOT))


def is_real_path(path):
    return not is_synthetic_path(path)


def registered_real_series():
    """[(path, bytes, sha256)] of every registered real series that exists on disk (REAL_SERIES). The SHA-256 comes from the cache of
    file_record, so it is computed at most once per process."""
    out = []
    for q in REAL_SERIES:
        if os.path.exists(q):
            rec = file_record(q)
            out.append((rec["path"], rec["bytes"], rec["sha256"]))
    return out


def matches_registered_series(path):
    """Audit fix A1 (schedule D9): the registered real series whose bytes the input carries, or None. Sizes are compared first, so the
    SHA-256 of the input is computed only when a registered series has exactly its size; a byte copy of the real series inside a
    synthetic folder is therefore recognised and refused without --paper1-submitted."""
    path = os.path.abspath(path)
    if not os.path.exists(path):
        return None
    size = int(os.stat(path).st_size)
    cand = [(q, h) for q, s, h in registered_real_series() if s == size and _norm(q) != _norm(path)]
    if not cand:
        return None
    sha = file_record(path)["sha256"]
    for q, h in cand:
        if h == sha:
            return q
    return None


_UNLOCKED = set()


def validate_paper1_date(value, today=None):
    """The --paper1-submitted value: YYYY-MM-DD, a real calendar date, not after today. Returns the ISO string; GateError otherwise."""
    if not isinstance(value, str) or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", value):
        raise GateError("--paper1-submitted must be YYYY-MM-DD, got %r" % (value,))
    try:
        d = datetime.date.fromisoformat(value)
    except ValueError as exc:
        raise GateError("--paper1-submitted is not a calendar date: %s" % exc)
    today = today or datetime.date.today()
    if d > today:
        raise GateError("--paper1-submitted %s lies after today (%s)" % (d.isoformat(), today.isoformat()))
    return d.isoformat()


@dataclass
class GateRecord:
    """The outcome of gate_real_data, recorded in every meta."""
    real: bool
    series_path: str
    paper1_submitted: object
    out_root: str
    checked: str
    g2_decision: object = None
    content_match: object = None                 # audit fix A1: the registered real series whose bytes the input carries, or None

    def to_dict(self):
        return {"real": bool(self.real), "series_path": self.series_path, "paper1_submitted": self.paper1_submitted,
                "out_root": self.out_root, "checked": self.checked, "g2_decision": self.g2_decision,
                "content_match": self.content_match,
                "classification": "path and SHA-256 content check against the registered real series (audit fix A1)"}


def gate_real_data(series_path, paper1_submitted=None, out_root=None, script="", logf=None):
    """Schedule D9 gate (spec section 8, design 2.12). A real series (any path that is not synthetic) without paper1_submitted is
    refused (D9GateError, logged); with it the date is validated (a real date, not after today) and outputs must go to tables/. A
    synthetic series passes without the flag, but its out_root must lie under SCRATCH/p2bench or code/p2lib/tests/fixtures
    (OutputRootError otherwise). Returns GateRecord; unlocks the real path in this process only after a valid flag."""
    logf = logf or log
    series_path = os.path.abspath(series_path)
    real = is_real_path(series_path)
    same_as = None if real else matches_registered_series(series_path)      # audit fix A1: content check beside the path rule
    if same_as is not None:
        real = True
        logf("D9 gate (%s): %s carries the bytes of the registered real series %s (SHA-256 match), so it is treated as a real input"
             % (script or "runner", series_path, same_as))
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    if real:
        if paper1_submitted in (None, ""):
            msg = ("D9 gate (%s): refused a run on the real series %s without --paper1-submitted YYYY-MM-DD; no dependence statistic, "
                   "copula, joint return period or validation statistic without that flag. D9 is met from 11 September 2026 "
                   "(p2_config.D9), so pass --paper1-submitted 2026-09-11" % (script or "runner", series_path))
            logf(msg)
            raise D9GateError(msg)
        try:
            ds = validate_paper1_date(paper1_submitted)
        except GateError as exc:
            logf("D9 gate (%s): refused: %s" % (script or "runner", exc))
            raise D9GateError(str(exc))
        root = C.TABLES if out_root in (None, "") else os.path.abspath(out_root)
        if _norm(root) != _norm(C.TABLES):
            msg = "output root rule (%s): real runs write to tables/ only, not %s" % (script or "runner", root)
            logf(msg)
            raise OutputRootError(msg)
        _UNLOCKED.add(_norm(series_path))
    else:
        ds = validate_paper1_date(paper1_submitted) if paper1_submitted not in (None, "") else None
        roots = ", ".join(SYNTHETIC_ROOTS)
        if out_root in (None, ""):
            msg = "output root rule (%s): a synthetic input needs --out-root under one of %s" % (script or "runner", roots)
            logf(msg)
            raise OutputRootError(msg)
        root = os.path.abspath(out_root)
        if _inside(root, C.TABLES) or not any(_inside(root, r) for r in SYNTHETIC_ROOTS):
            msg = "output root rule (%s): synthetic outputs go to %s only, not %s" % (script or "runner", roots, root)
            logf(msg)
            raise OutputRootError(msg)
    rec = GateRecord(real, series_path, ds, root, stamp, content_match=same_as)
    logf("D9 gate (%s): %s input accepted, paper1_submitted %s, outputs to %s" % (script or "runner", "real" if real else "synthetic",
                                                                                  ds, root))
    return rec


def unlock_from_record(record):
    """Worker processes: repeat the unlock of a real path from the parent's GateRecord (dict); nothing for synthetic inputs."""
    if record and record.get("real"):
        validate_paper1_date(record.get("paper1_submitted"))
        _UNLOCKED.add(_norm(record["series_path"]))


def require_unlocked(path):
    """Raise D9GateError when path is a real series that gate_real_data has not unlocked in this process (D9)."""
    if is_real_path(path) and _norm(path) not in _UNLOCKED:
        raise D9GateError("schedule D9: reading the real Q or water-level values of %s for a statistic is refused unless the run "
                          "was started with --paper1-submitted (D9 met 11 September 2026, p2_config.D9)" % os.path.abspath(path))


def gate_g2(real, g2_decision):
    """G2 gate (spec section 8): a real P3 run needs --g2-decision GO or REFRAME (recorded); synthetic runs accept None."""
    if g2_decision not in (None, "", "GO", "REFRAME"):
        raise GateError("--g2-decision must be GO or REFRAME, got %r" % (g2_decision,))
    if real and g2_decision not in ("GO", "REFRAME"):
        raise GateError("G2 gate: a real P3 run needs --g2-decision GO|REFRAME (no copula work before G2)")
    return g2_decision or None


# ------------------------------------------------------------------------------------------------ structure only (D9)
CALENDAR_KEYS = ("calendar_year", "month", "day", "doy", "water_year", "wy_day", "level_years", "level_row_of_day")


def inspect_structure(path):
    """Keys, dtypes, shapes, boolean mask sums, NaN counts per column and on the detected dates, and calendar bounds of a series file;
    never a value array or a statistic of values (the only access to the real series in a process the D9 flag gate has not unlocked;
    design 7)."""
    out = {"path": os.path.abspath(path), "bytes": int(os.path.getsize(path)), "keys": {}}
    with np.load(path, allow_pickle=False) as z:
        files = list(z.files)
        nd = int(z["dates"].shape[0]) if "dates" in files else None
        det = np.asarray(z["detected_day_index"], np.int64) if "detected_day_index" in files else None
        for k in files:
            a = z[k]
            d = {"dtype": str(a.dtype), "shape": [int(s) for s in a.shape], "ndim": int(a.ndim)}
            if a.dtype == np.bool_:
                d["true_count"] = int(a.sum())
                if a.ndim == 2:
                    d["true_count_per_column"] = [int(v) for v in a.sum(axis=0)]
            elif a.dtype.kind == "f":
                nan = np.isnan(a)
                d["nan_count"] = int(nan.sum())
                if a.ndim == 2:
                    d["nan_count_per_column"] = [int(v) for v in nan.sum(axis=0)]
                    if det is not None and nd is not None and a.shape[0] == nd:
                        d["nan_count_on_detected_dates"] = [int(v) for v in nan[det].sum(axis=1)]
            elif k == "dates":
                d["first"], d["last"] = str(a[0]), str(a[-1])
            elif k in CALENDAR_KEYS:
                d["min"], d["max"] = int(a.min()), int(a.max())
            elif k == "meta":
                s = str(a)
                d["length"] = len(s)
                try:
                    d["meta_keys"] = sorted(json.loads(s).keys())
                except Exception:
                    d["meta_keys"] = None
            out["keys"][k] = d
    out["n_keys"] = len(out["keys"])
    log("inspect_structure: %s, %d keys (structure only)" % (out["path"], out["n_keys"]))
    return out


VARIABLE_LENGTH_KEYS = ("p3_station_list", "p3_station_ptr", "det_variable", "det_station", "det_date", "det_value_m", "det_p99_m",
                        "det_prev_m", "det_next_m", "level_station_index", "level_term_plain_m", "level_term_corr_m", "level_ref_plain_m",
                        "level_ref_corr_m")


def compare_structure(ref, other, n_mouths_ref, n_mouths_other):
    """Structure equality of two inspect_structure results up to the number of mouths: the same key set, dtypes and ndim; shapes equal
    after the mouth axis (n_mouths_ref against n_mouths_other) and the station and detection lengths are set aside. Returns a dict with
    ok and the mismatches."""
    mism = []
    ka, kb = set(ref["keys"]), set(other["keys"])
    if ka != kb:
        mism.append({"what": "key set", "only_in_reference": sorted(ka - kb), "only_in_other": sorted(kb - ka)})
    for k in sorted(ka & kb):
        a, b = ref["keys"][k], other["keys"][k]
        if a["dtype"].startswith("<U") and b["dtype"].startswith("<U"):
            pass
        elif a["dtype"] != b["dtype"]:
            mism.append({"what": "dtype", "key": k, "reference": a["dtype"], "other": b["dtype"]})
        if a["ndim"] != b["ndim"]:
            mism.append({"what": "ndim", "key": k, "reference": a["ndim"], "other": b["ndim"]})
            continue
        if k in VARIABLE_LENGTH_KEYS:
            continue
        sa = ["M" if s == n_mouths_ref else s for s in a["shape"]]
        sb = ["M" if s == n_mouths_other else s for s in b["shape"]]
        if k in ("p3_station_ptr",):
            continue
        if sa != sb:
            mism.append({"what": "shape", "key": k, "reference": a["shape"], "other": b["shape"]})
    return {"ok": not mism, "n_keys_reference": len(ka), "n_keys_other": len(kb), "mismatches": mism}


# ------------------------------------------------------------------------------------------------ configuration grid (4.8)
ANALYSIS_FIELDS = ("member", "window", "resampling_unit", "station", "level_dep", "level_rp", "p", "q_threshold", "lag_lo", "lag_hi",
                   "r_H", "q_decluster", "joint_count", "adjustment", "screen", "nulls", "n3_variant", "copula_mode", "rp_pair",
                   "amplification_level", "mouth_set", "sea_labels", "marmara_in_contrasts")
# B2 (12 September 2026): n3_variant joined the analysis fields, so every config_int changed; no replicate chunk of a real run
# existed when it was added (cache/ held no chunk file) and no recorded result depends on the earlier integers.


@dataclass(frozen=True)
class RunConfig:
    """One configuration of the sensitivity grid (spec 4.8; design 7). Defaults = the primary configuration S00: MERRA-2, W1, water
    years, P1, S for dependence, TWLd for return periods, fixed p95, lags -3 to +10 d, r_H 3 d, Q intervals declustering, N_J, PIT,
    whole-date screen, nulls N1 and N3 with the spec 4.3 N3 draw (n3_variant 'per_replicate'), AIC selection with the structural
    range, the (Q, TWLd) pair, the 1-year amplification pair, set A, r2 sea labels, Marmara descriptive. Labels (config_id, factor,
    level, phase, switch, derived) do not enter config_int."""
    member: str = "merra2"
    window: str = "W1"
    resampling_unit: str = "water"
    station: str = "p1"
    level_dep: str = "S"
    level_rp: str = "TWLd"
    p: float = 0.95
    q_threshold: str = "fixed"
    lag_lo: int = -3
    lag_hi: int = 10
    r_H: int = 3
    q_decluster: str = "intervals"
    joint_count: str = "NJ"
    adjustment: str = "pit"
    screen: str = "whole_date"
    nulls: tuple = ("N1", "N3")
    n3_variant: str = "per_replicate"      # B2: spec 4.3, one shift per replicate; 'per_water_year' is the S42 sensitivity
    copula_mode: str = "aic_structural"
    rp_pair: str = "Q_TWLd"
    amplification_level: str = "1yr"
    mouth_set: str = "set_a"
    sea_labels: str = "r2"
    marmara_in_contrasts: bool = False
    config_id: str = "S00"
    factor: str = "primary"
    level: str = "primary"
    phase: str = "P2P3"
    switch: str = ""
    derived: str = ""

    def analysis_dict(self):
        d = {}
        for k in ANALYSIS_FIELDS:
            v = getattr(self, k)
            d[k] = list(v) if isinstance(v, tuple) else v
        return d

    @property
    def canonical_json(self):
        return json.dumps(self.analysis_dict(), sort_keys=True, separators=(",", ":"))

    @property
    def config_int(self):
        return int(hashlib.sha1(self.canonical_json.encode("utf-8")).hexdigest()[:8], 16)

    @property
    def level_var(self):
        return self.level_dep

    @property
    def rp_var(self):
        return self.rp_pair.split("_", 1)[1]

    def to_dict(self):
        d = {f.name: getattr(self, f.name) for f in fields(self)}
        d["nulls"] = list(d["nulls"])
        return d

    @classmethod
    def from_dict(cls, d):
        d = dict(d)
        if "nulls" in d:
            d["nulls"] = tuple(d["nulls"])
        return cls(**{k: v for k, v in d.items() if k in {f.name for f in fields(cls)}})


PRIMARY = RunConfig()


def _s(cid, factor, level, phase="P2P3", **kw):
    return replace(PRIMARY, config_id=cid, factor=factor, level=level, phase=phase, **kw)


def sensitivity_grid():
    """The one-factor-at-a-time grid of spec 4.8 as S01 to S41 (design 7). phase: P2, P3, P2P3, H4b (a variable of the trend table,
    not a run) or derived (from the primary's replicates: the (Q, S) pair at B = 199 and the 2-year and 10-year amplification pairs)."""
    g = [
        _s("S01", "member and window", "MERRA-2 W2", window="W2"),
        _s("S02", "member and window", "ERA5 W2", member="era5", window="W2"),
        _s("S03", "member and window", "GloFAS v4 W1 (paired set-A mouths)", member="glofas", mouth_set="glofas_paired"),
        _s("S04", "member and window", "GloFAS v4 W2 (paired set-A mouths)", "P2", member="glofas", window="W2", mouth_set="glofas_paired"),
        _s("S05", "resampling unit", "calendar years", resampling_unit="calendar"),
        _s("S06", "station", "P2", station="p2"),
        _s("S07", "station", "P3", station="p3"),
        _s("S08", "water level", "TWLd for dependence", "P2", level_dep="TWLd"),
        _s("S09", "water level", "S for return periods", "P3", level_rp="S", rp_pair="Q_S"),
        _s("S10", "water level", "ST with the plain tide", level_dep="ST", level_rp="ST", rp_pair="Q_ST"),
        _s("S11", "water level", "ST with the corrected tide", level_dep="STcorr", level_rp="STcorr", rp_pair="Q_STcorr"),
        _s("S12", "water level", "skew surge (tide p99 >= 0.15 m)", level_dep="SKEW", switch="SKEW_SURGE"),
        _s("S13", "water level", "TWLd plus monthly mean sea level", "P3", level_rp="TWLd_MSL", rp_pair="Q_TWLd_MSL", switch="MSL_MONTHLY"),
        _s("S14", "water level", "TWL for H4b only", "H4b"),
        _s("S15", "threshold", "p90", p=0.90),
        _s("S16", "threshold", "p99", p=0.99),
        _s("S17", "threshold", "time-varying u_Q", q_threshold="time_varying"),
        _s("S18", "lag window", "0 d", lag_lo=0, lag_hi=0),
        _s("S19", "lag window", "-1 to +1 d", lag_lo=-1, lag_hi=1),
        _s("S20", "lag window", "-3 to +3 d", lag_lo=-3, lag_hi=3),
        _s("S21", "declustering", "r_H 1 d", r_H=1),
        _s("S22", "declustering", "r_H 5 d", r_H=5),
        _s("S23", "declustering", "Q e-folding bounded 3 to 10 d", q_decluster="efolding"),
        _s("S24", "joint count", "N_SH", "P2", joint_count="NSH"),
        _s("S25", "seasonal adjustment", "z-score", "P2", adjustment="zscore"),
        _s("S26", "screen", "station-only rule", screen="station_only"),
        _s("S27", "null", "N2 in place of N1", "P2", nulls=("N2", "N3")),
        _s("S28", "null", "N3b in place of N3", "P2", nulls=("N1", "N3b")),
        _s("S29", "copula", "tail-dependent only", "P3", copula_mode="tail_dependent_only"),
        _s("S30", "copula", "tail-independent only", "P3", copula_mode="tail_independent_only"),
        _s("S31", "copula", "Heffernan and Tawn at headline rivers", "derived", copula_mode="heffernan_tawn", derived="headline_ht"),
        # S32 has the analysis fields of S09 by construction: the same (Q, S) pair, read from the primary replicates of the lever
        # p3_qs_b199 instead of run as a configuration, so the two share their config_int (checked in the tests).
        _s("S32", "copula", "(Q, S) pair", "derived", rp_pair="Q_S", level_rp="S", derived="primary_qs_pair"),
        _s("S33", "amplification pair", "2-year", "derived", amplification_level="2yr", derived="primary_2yr"),
        _s("S34", "amplification pair", "10-year (illustrative)", "derived", amplification_level="10yr", derived="primary_10yr"),
        _s("S35", "mouths", "set B", mouth_set="set_b"),
        _s("S36", "mouths", "set C (one row)", mouth_set="set_c"),
        _s("S37", "mouths", "regulated only", mouth_set="regulated"),
        _s("S38", "mouths", "unregulated only", mouth_set="unregulated"),
        _s("S39", "mouths", "lagoon variant (set A without Seyhan and Gediz)", mouth_set="set_a_lagoon_sens"),
        _s("S40", "sea labels", "DAO labels", "P2", sea_labels="dao"),
        _s("S41", "Marmara", "inside the contrasts", "P2", marmara_in_contrasts=True),
        # B2 (12 September 2026): the per-water-year N3 draw of audit fix A5 is a named sensitivity beside the spec reading, so
        # E_storm and H1s rest on spec 4.3 while the variant keeps its own row of p2_sensitivity_v1.csv.
        _s("S42", "null", "N3 shift per water year", "P2", n3_variant="per_water_year"),
    ]
    return g


def config_by_id(cid):
    if cid == "S00":
        return PRIMARY
    for c in sensitivity_grid():
        if c.config_id == cid:
            return c
    raise KeyError("unknown configuration %r (S00 to S41)" % (cid,))


def planned_B(cfg, kind, k1):
    """Replicates of a P2 kind for a configuration under plan K1 (OPEN_DEFAULTS 'member_B'): ('full' or 'screen', B)."""
    cid = cfg.config_id
    full_null, full_boot, screen = k1["B_null"], k1["B_boot"], k1["B_screen"]
    if cid == "S00":
        return ("full", full_boot) if kind == "BOOT" else ("full", full_null)
    if cid == "S01":
        return ("screen", screen)
    if cid in ("S02", "S03", "S04"):
        if kind == "BOOT":
            return ("full", full_boot)
        if kind == "N1":
            return ("full", full_null)
        return ("screen", screen)
    return ("screen", screen)


def switch_available(cfg):
    """(available, reason) of the S12 and S13 switches (PROVISIONAL): a data set must be registered in p2_config under the key."""
    if not cfg.switch:
        return True, ""
    registered = getattr(C, cfg.switch, None) or C.PATHS.get(cfg.switch) or C.OUTPUTS.get(cfg.switch)
    if registered:
        return True, "registered"
    return False, ("skipped: no %s data set registered in p2_config under the key %s (open item, G1)"
                   % ("skew surge" if cfg.switch == "SKEW_SURGE" else "monthly mean sea level", cfg.switch))


# ------------------------------------------------------------------------------------------------ seeds (design 2.5)
def rng_for(master, phase, config_int, kind, b, sub=0):
    """numpy Generator of one replicate draw: default_rng(SeedSequence(master, spawn_key=(phase, config_int, kind, b, sub)))
    (design 2.5; identical to common_jrp.rng_for, checked in the tests)."""
    return np.random.default_rng(np.random.SeedSequence(int(master), spawn_key=(int(phase), int(config_int), int(kind), int(b), int(sub))))


def depth_schedule(B, B_secondary=199):
    """Lever p2_secondary_b199: 'full' for b < B_secondary, 'nj' otherwise (design 2.7)."""
    return ["full" if b < int(B_secondary) else "nj" for b in range(int(B))]


# ------------------------------------------------------------------------------------------------ inputs and file records
def input_paths(series_path):
    """Companion inputs of a series file: p2_config paths for the real series, files of the same names beside a synthetic series."""
    if is_real_path(series_path):
        return {"series": os.path.abspath(series_path), "master": C.OUTPUTS["OUTLETS_MASTER_V4"], "tide_p99": C.OUTPUTS["TIDE_P99"],
                "gesla_gauges": C.OUTPUTS["GESLA_GAUGES"], "gesla_npz": C.DAO_GESLA_NPZ, "events_reaches": C.P1_EVENTS_REACHES,
                "mean_level_check": C.OUTPUTS["MEAN_LEVEL_CHECK"],
                "hyriv_attrs": C.P1_HYRIV_ATTRS}
    d = os.path.dirname(os.path.abspath(series_path))
    return {"series": os.path.abspath(series_path), "master": d + "/p2_outlets_master_v4.csv", "tide_p99": d + "/p2_tide_p99_v1.csv",
            "gesla_gauges": d + "/p2_gesla_gauges_v1.csv", "gesla_npz": d + "/surge_gesla_v2.npz", "events_reaches": d + "/events_reaches.csv",
            "mean_level_check": d + "/p2_mean_level_check_v1.csv",
            "hyriv_attrs": d + "/hydrorivers_tr_bbox_attrs.csv"}


_SHA_CACHE = {}


def file_record(path):
    """Size, mtime and SHA-256 of an input file (design 2.10)."""
    path = os.path.abspath(path)
    st = os.stat(path)
    key = (path, st.st_size, st.st_mtime)
    if key not in _SHA_CACHE:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for blk in iter(lambda: f.read(1 << 20), b""):
                h.update(blk)
        _SHA_CACHE[key] = h.hexdigest()
    return {"path": path, "bytes": int(st.st_size), "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime)),
            "sha256": _SHA_CACHE[key]}


def read_csv_rows(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _float(v, default=np.nan):
    try:
        if v is None or v == "":
            return default
        return float(v)
    except (TypeError, ValueError):
        return default


# ------------------------------------------------------------------------------------------------ series loading
MEMBER_KEY = {"merra2": "Q_merra2", "era5": "Q_era5", "glofas": "Q_glofas"}
LEVEL_KEY = {"p1": {"S": "S_p1", "TWL": "TWL_p1", "TWLd": "TWLd_p1", "ST": "ST_p1", "STcorr": "STcorr_p1"},
             "p2": {"S": "S_p2", "TWLd": "TWLd_p2"},
             "p3": {"S": "S_p3", "TWLd": "TWLd_p3"}}
SWITCH_VARS = {"SKEW": "SKEW_SURGE", "TWLd_MSL": "MSL_MONTHLY"}


@dataclass
class Series:
    """The arrays of one configuration (design 2.1 to 2.3): Q (days x mouths, float64), H {variable: days x mouths}, the window
    Calendar (inference.Calendar), per-day calendar fields, the mouth table of the run's mouths (after dropped mouths are removed),
    the dropped mouths with their reasons and the input file records."""
    path: str
    real: bool
    cfg: RunConfig
    Q: np.ndarray
    H: dict
    cal: object
    dates: np.ndarray
    month: np.ndarray
    day: np.ndarray
    cal_year: np.ndarray
    years: np.ndarray
    mouths: dict
    cols: np.ndarray
    dropped: list
    inputs: dict
    uQ_t: object = None

    @property
    def m(self):
        return int(self.Q.shape[1])

    @property
    def nd(self):
        return int(self.Q.shape[0])

    @property
    def ny(self):
        return int(self.cal.ny)


def _vars_for(cfg, phase):
    if phase == "P2":
        return [cfg.level_dep], sorted({cfg.level_dep, "S", "TWLd", "TWL"})
    if phase == "P3":
        return [cfg.rp_var, "S"], sorted({cfg.rp_var, "S", "TWLd"})
    return ["S"], ["S", "TWLd"]


def load_series(path, cfg, phase="P2", structure_only=False):
    """Read the arrays a configuration needs (design 7): Q by member, H by station and level variable (plus S, TWLd and TWL for H4a,
    H4b and the (Q, S) pair where the station carries them), the window of the configuration (W1 or W2 water years, or the complete
    calendar years of S05), the mouth set (sets A, B, C, the lagoon variant from master v4, the dam strata, the GloFAS pairing), the
    sea labels (sea_r2 or sea_dao), the blocks of the set, and the station-only screen where configured; asserts that the member has no
    NaN inside the window at the run's mouths; drops a mouth whose required variable is missing in the whole window (G1-3). Refuses a
    real series that the D9 gate has not unlocked (D9GateError). structure_only returns inspect_structure(path)."""
    if structure_only:
        return inspect_structure(path)
    path = os.path.abspath(path)
    real = is_real_path(path)
    if real:
        require_unlocked(path)
    ok, reason = switch_available(cfg)
    if not ok:
        raise SwitchSkipped(reason)
    ins = input_paths(path)
    required, wanted = _vars_for(cfg, phase)
    master = read_csv_rows(ins["master"])
    with np.load(path, allow_pickle=False) as z:
        hyriv_all = np.asarray(z["hyriv"], np.int64)
        if len(master) != hyriv_all.size or any(int(r["hyriv"]) != int(h) for r, h in zip(master, hyriv_all)):
            raise ValueError("master table rows do not follow the mouth order of the series file")
        if cfg.resampling_unit == "water":
            wmask = np.asarray(z["w1" if cfg.window == "W1" else "w2"], bool)
            years_all = np.asarray(z["water_year"], np.int64)
        else:
            lo, hi = p2lib.CAL_YEARS[cfg.window]
            cy = np.asarray(z["calendar_year"], np.int64)
            wmask = (cy >= lo) & (cy <= hi)
            years_all = cy
        rows = np.flatnonzero(wmask)
        if rows.size == 0 or np.any(np.diff(rows) != 1):
            raise ValueError("the window must be one run of contiguous days")
        dam = np.asarray(z["dam_flag"], bool)
        set_a = np.asarray(z["set_a_pre_g1"], bool)
        lag_ex = np.array([str(r.get("lagoon_sens_excluded_from_set_a", "0")).strip() in ("1", "True", "true") for r in master])
        gp = np.asarray(z["glofas_paired"], bool)
        masks = {"set_a": set_a, "set_a_lagoon_sens": set_a & ~lag_ex, "set_b": np.asarray(z["set_b"], bool),
                 "set_c": np.asarray(z["set_c"], bool), "regulated": set_a & dam, "unregulated": set_a & ~dam,
                 "glofas_paired": set_a & gp}
        if cfg.mouth_set not in masks:
            raise ValueError("unknown mouth set %r" % cfg.mouth_set)
        mask = masks[cfg.mouth_set].copy()
        if cfg.member == "glofas":
            mask &= gp
        cols = np.flatnonzero(mask)
        Q = np.asarray(z[MEMBER_KEY[cfg.member]], np.float64)[rows][:, cols]
        keymap = LEVEL_KEY[cfg.station]
        H = {}
        det = np.asarray(z["detected_day_index"], np.int64)
        for var in wanted:
            key = keymap.get(var)
            if key is None:
                if var in required:
                    raise ValueError("variable %s is not available at station %s" % (var, cfg.station))
                continue
            arr = np.asarray(z[key], np.float64).copy()
            if cfg.screen == "station_only":
                vals = np.asarray(z[key + "_stationonly_on_detected"], np.float64)
                flag = np.asarray(z[key + "_stationonly_flag"], bool)
                for j, t in enumerate(det):
                    keep = ~flag[j]
                    arr[t, keep] = vals[j, keep]
            H[var] = arr[rows][:, cols]
        bad = np.isnan(Q).any(axis=0)
        if bad.any():
            raise ValueError("member %s has missing discharge inside window %s at %d of %d mouths" % (cfg.member, cfg.window, int(bad.sum()),
                                                                                                   bad.size))
        keep = np.ones(cols.size, bool)
        dropped = []
        sea_key = "sea_r2" if cfg.sea_labels == "r2" else "sea_dao"
        for var in required:
            allnan = np.all(np.isnan(H[var]), axis=0)
            for i in np.flatnonzero(allnan & keep):
                c = int(cols[i])
                dropped.append({"col": c, "hyriv": int(hyriv_all[c]), "variable": var,
                                "reason": "%s missing in the whole window at this mouth (G1-3 availability)" % var})
            keep &= ~allnan
        block_key = "block_set_c" if cfg.mouth_set == "set_c" else ("block_set_b" if cfg.mouth_set == "set_b" else "block_set_a_pre_g1")
        cols_k = cols[keep]
        Q = np.ascontiguousarray(Q[:, keep])
        H = {k: np.ascontiguousarray(v[:, keep]) for k, v in H.items()}
        tide = {}
        if os.path.exists(ins["tide_p99"]):
            for r in read_csv_rows(ins["tide_p99"]):
                if r.get("row_type") == "mouth" and r.get("hyriv"):
                    tide[int(r["hyriv"])] = (_float(r.get("tide_p99_m")), _float(r.get("tide_p99_ge_0p15m")))
        mouths = {
            "hyriv": hyriv_all[cols_k], "river_basin_name": np.asarray(z["river_basin_name"])[cols_k].astype(str),
            "sea": np.asarray(z[sea_key])[cols_k].astype(str), "block": np.asarray(z[block_key], np.int64)[cols_k],
            "dam_flag": dam[cols_k].astype(np.int64), "dor": np.array([_float(master[c].get("dor")) for c in cols_k]),
            "upland_km2": np.asarray(z["upland_km2"], np.float64)[cols_k], "glofas_paired": gp[cols_k].astype(np.int64),
            "in_turkiye": np.asarray(z["in_turkiye"], bool)[cols_k].astype(np.int64),
            "lon": np.array([_float(master[c].get("lon_mouth")) for c in cols_k]),
            "lat": np.array([_float(master[c].get("lat_mouth")) for c in cols_k]),
            "p1_station": np.asarray(z["p1_station"], np.int64)[cols_k],
            "set_a": set_a[cols_k].astype(np.int64),
            "tide_p99_m": np.array([tide.get(int(h), (np.nan, np.nan))[0] for h in hyriv_all[cols_k]]),
            "tide_p99_ge_0p15m": np.array([tide.get(int(h), (np.nan, np.nan))[1] for h in hyriv_all[cols_k]]),
        }
        dropped_meta = []
        for d in dropped:
            c = d["col"]
            dropped_meta.append(dict(d, river_basin_name=str(np.asarray(z["river_basin_name"])[c]), sea=str(np.asarray(z[sea_key])[c]),
                                     block=int(np.asarray(z[block_key])[c]), dam_flag=int(dam[c]), dor=_float(master[c].get("dor")),
                                     upland_km2=float(np.asarray(z["upland_km2"])[c]), glofas_paired=int(gp[c])))
        dates = np.asarray(z["dates"])[rows]
        month = np.asarray(z["month"], np.int64)[rows]
        day = np.asarray(z["day"], np.int64)[rows]
        cal_year = np.asarray(z["calendar_year"], np.int64)[rows]
        years = years_all[rows]
    cal = I.Calendar(years, month, day)
    inputs = {"series": file_record(path), "master": file_record(ins["master"])}
    if os.path.exists(ins["tide_p99"]):
        inputs["tide_p99"] = file_record(ins["tide_p99"])
    S = Series(path, real, cfg, Q, H, cal, dates, month, day, cal_year, years, mouths, cols_k, dropped_meta, inputs)
    if cfg.q_threshold == "time_varying":
        S.uQ_t = E.time_varying_threshold_q(S.Q, S.cal.yi, cfg.p)
    log("load_series: %s config %s phase %s: %d days, %d water years, %d mouths, %d dropped" % (
        "real" if real else "synthetic", cfg.config_id, phase, S.nd, S.ny, S.m, len(dropped_meta)))
    return S


def block_weights(S):
    return I.block_weights(S.mouths["block"])


def boot_calendar(cal, idx, ys):
    """Adapter 1: the calendar of a water-year bootstrap replicate as an inference.Calendar on the drawn year positions (0 to ny - 1)
    with the month and day of the drawn days and years_drawn = ys, so that events.mouth_chain (the S17 covariate years_drawn[yi]) and
    the inner N1 and N3 null indices of the replicate use one object; attributes nd, ny, yi, start, length, didx and month equal those of
    common_events.resampled_calendar (checked in the tests)."""
    ys = np.asarray(ys, np.int64)
    idx = np.asarray(idx, np.int64)
    length = np.asarray(cal.length)[ys]
    pos = np.repeat(np.arange(ys.size), length)
    bc = I.Calendar(pos, np.asarray(cal.month)[idx], np.asarray(cal.day)[idx])
    bc.years_drawn = ys
    bc.source_index = idx
    return bc


def n3_per_year_of(cfg=None):
    """The N3 draw of a configuration (B2): False for the spec 4.3 reading (one shift per replicate, RunConfig.n3_variant
    'per_replicate', the analysis default N3_PER_YEAR) and True for the sensitivity configuration S42 ('per_water_year')."""
    if cfg is None:
        return N3_PER_YEAR
    variant = getattr(cfg, "n3_variant", "per_replicate")
    if variant not in N3_VARIANTS:
        raise ValueError("unknown n3_variant %r (per_replicate or per_water_year)" % (variant,))
    return N3_VARIANTS[variant]


def null_index(cal, kind, rng, window="W1", cfg=None):
    """The day index of one null replicate shared by all mouths (spec 4.3; D16): N1, N2 (11 or 9 water years per block), N3 (the
    variant of the configuration, one shift per replicate by default since B2) and N3b (the variant of N3B_RANDOM_GROUPS, random
    groups by default). The N3 reading is an analysis field (RunConfig.n3_variant) rather than a module switch since B2, so the
    primary run follows spec 4.3 and the per-water-year draw of audit fix A5 runs as the sensitivity S42; N3_PER_YEAR is the
    default used when no configuration is passed. Both variants travel into every meta through inference.null_variants_meta, and
    the N3b variant remains an author decision (PROVISIONAL n3b_variant)."""
    if kind == "N1":
        return cal.n1_index(rng)
    if kind == "N2":
        return cal.n2_index(rng, I.N2_BLOCK_YEARS.get(window, 11))
    if kind == "N3":
        return cal.n3_index(rng, per_year=n3_per_year_of(cfg))[0]
    if kind == "N3b":
        return cal.n3b_index(rng, random_groups=N3B_RANDOM_GROUPS)
    raise ValueError("unknown null kind %r" % kind)


def sample_taus(Q, H, cfg, didx=None, uQ_t=None):
    """Adapter 5: Kendall tau-b of the conditional samples S_H and S_Q per mouth (spec 4.1, 4.2 item 3) with the declustering and
    thresholds of events.mouth_chain (dependence thresholds at p, runs for H, the configured rule for Q, the time-varying threshold
    through uQ_t), without the lag search. Returns (mouths x 2)."""
    opt = E.chain_options(cfg)
    Q = np.ascontiguousarray(np.asarray(Q, np.float64))
    H = np.ascontiguousarray(np.asarray(H, np.float64))
    nd, nm = Q.shape
    uH = E.col_quantile(H, opt.p)
    if opt.q_threshold == "fixed":
        Qexc, uq = Q, E.col_quantile(Q, opt.p)
    else:
        Qexc, uq = np.ascontiguousarray(Q - np.asarray(uQ_t, np.float64)), np.zeros(nm)
    aQ = None
    if opt.q_decluster == "efolding":
        aQ = E.pit_adjust(E.q_transform(Q), didx, opt.half_window) if opt.adjustment == "pit" else E.zscore_adjust(E.q_transform(Q), didx,
                                                                                                                  opt.half_window)
    out = np.full((nm, 2), np.nan)
    hbuf, qbuf = np.empty(nd, np.int64), np.empty(nd, np.int64)
    exc, gaps = np.empty(nd, np.int64), np.empty(nd, np.int64)
    for m in range(nm):
        xh = np.ascontiguousarray(H[:, m])
        xq = np.ascontiguousarray(Qexc[:, m])
        kh = E.runs_peaks(xh, float(uH[m]), int(opt.r_H), hbuf)
        if opt.q_decluster == "intervals":
            kq = E.intervals_peaks(xq, float(uq[m]), qbuf, exc, gaps)[0]
        else:
            rq = opt.r_Q_runs if opt.q_decluster == "runs" else E.efolding_run_length(aQ[:, m], None, E.EFOLD_LO, E.EFOLD_HI)
            kq = E.runs_peaks(xq, float(uq[m]), int(rq), qbuf)
        SH, SQ = E.conditional_samples(Q[:, m], xh, hbuf[:kh].copy(), qbuf[:kq].copy(), opt.lag_lo, opt.lag_hi)
        out[m] = E.tau_peaks(SH, SQ)
    return out


# ------------------------------------------------------------------------------------------------ P3 toolkit (jrp wiring)
_P3 = {}


def _p3_modules():
    if not _P3:
        from p2lib import marginals_copulas as MC
        from p2lib import jrp as J
        _P3["MC"], _P3["J"] = MC, J
    return _P3["MC"], _P3["J"]


def p3_build_samples(Q, H, cal, cfg, rng=None):
    """Adapter 3: the common_jrp.SampleSet of one mouth (spec 4.1, 4.5, 4.6) from the events kernels: dependence thresholds u_Q(p) and
    u_H(p) over the replicate's valid days, runs declustering of H (r_H), the configured declustering of Q (intervals, runs, e-folding;
    the time-varying threshold of S17 through events.time_varying_threshold_q), S_H = (Q_win at the H peaks, H peaks) and S_Q =
    (Q peaks, H_win at the Q peaks) in the column order (Q, H) with non-finite rows dropped, lam_s = events / water years, Q_win and
    H_win on every day, the months of the events, the one-to-one pairs (t_H, t_Q, lag) with the replicate's Q and H series."""
    opt = E.chain_options(cfg)
    lo, hi = opt.lag_lo, opt.lag_hi
    Q = np.ascontiguousarray(np.asarray(Q, np.float64))
    H = np.ascontiguousarray(np.asarray(H, np.float64))
    n = Q.size
    uQ = float(E.col_quantile(Q[:, None], opt.p)[0])
    uH = float(E.col_quantile(H[:, None], opt.p)[0])
    hbuf, qbuf = np.empty(n, np.int64), np.empty(n, np.int64)
    kh = E.runs_peaks(H, uH, int(opt.r_H), hbuf)
    hp = hbuf[:kh].copy()
    if opt.q_threshold == "time_varying":
        years_drawn = getattr(cal, "years_drawn", None)
        cov = np.asarray(years_drawn)[np.asarray(cal.yi)] if years_drawn is not None else np.asarray(cal.yi)
        xq = np.ascontiguousarray(Q - E.time_varying_threshold_q(Q[:, None], cov, opt.p)[:, 0])
        uq_dec = 0.0
    else:
        xq, uq_dec = Q, uQ
    if opt.q_decluster == "intervals":
        kq = E.intervals_peaks(xq, uq_dec, qbuf, np.empty(n, np.int64), np.empty(n, np.int64))[0]
    else:
        if opt.q_decluster == "runs":
            rq = opt.r_Q_runs
        else:
            aQ = E.pit_adjust(E.q_transform(Q[:, None]), np.asarray(cal.didx), opt.half_window)[:, 0]
            rq = E.efolding_run_length(aQ, None, E.EFOLD_LO, E.EFOLD_HI)
        kq = E.runs_peaks(xq, uq_dec, int(rq), qbuf)
    qp = qbuf[:kq].copy()
    SH3, SQ3 = E.conditional_samples(Q, H, hp, qp, lo, hi)
    SH = np.column_stack([SH3[:, 2], SH3[:, 1]]) if SH3.shape[0] else np.empty((0, 2))
    SQ = np.column_stack([SQ3[:, 1], SQ3[:, 2]]) if SQ3.shape[0] else np.empty((0, 2))
    okH = np.all(np.isfinite(SH), axis=1)
    okQ = np.all(np.isfinite(SQ), axis=1)
    Qw = E.window_max(Q, lo, hi)
    Hw = E.window_max(H, -hi, -lo)
    Hw = np.where(np.isneginf(Hw), np.nan, Hw)
    month = np.asarray(cal.month, np.int64)
    pairs = E.match_pairs(hp, H[hp], qp, Q[qp], lo, hi)
    ny = float(cal.ny)
    return CJ.SampleSet(SH=SH[okH], SQ=SQ[okQ], lam_SH=float(okH.sum()) / ny, lam_SQ=float(okQ.sum()) / ny, Q_win=Qw, month=month,
                        sh_months=month[hp[okH]], sq_months=month[qp[okQ]], H_win=Hw, pairs=pairs, uQ=uQ, uH=uH, Q_series=Q,
                        H_series=H)


def fit_pair_with_mode(copula_mode):
    """Adapter 4: marginals_copulas.fit_pair; for copula_mode tail_dependent_only or tail_independent_only (S29, S30) the family is
    then reselected by select_family on that class alone (no independence rule; the structural range within the class)."""
    MC, _ = _p3_modules()

    def fit(sample, marginals, tau_null, cfg_d, rng):
        pf = MC.fit_pair(sample, marginals, tau_null, cfg_d, rng)
        if copula_mode in ("aic_structural", "heffernan_tawn") or not pf.fitted:
            return pf
        fams = list(MC.TAIL_DEPENDENT) if copula_mode == "tail_dependent_only" else list(MC.TAIL_INDEPENDENT)
        pf.selection = MC.select_family(pf.U, fams, independence_rule=False)
        pf.candidates = fams
        return pf
    return fit


def make_p3_toolkit(cfg, observed=False, multiplier=False, M_mult=1000):
    """The jrp.JRPToolkit of P3 (design 6): marginal_model = marginals_copulas.marginal_model with the CV grid of G1-5 (20 candidates,
    1,000 draws; profile intervals and the score-test check on the observed fit only), build_samples = p3_build_samples, fit_pair =
    jrp.context_fit_pair(fit_pair_with_mode(cfg.copula_mode), {alpha 0.05, multiplier (observed fit only), M_mult}) so that S_H is
    conditioned on H and S_Q on Q with the dependence thresholds of the sample."""
    MC, J = _p3_modules()
    r_h = int(cfg.r_H)

    def marginal_model(x, cal, method, rng):
        meth = "intervals" if method == "intervals" else "runs"
        return MC.marginal_model(x, cal, meth, MC.CV_PROBS, MC.CV_DRAWS, rng, r=r_h, profile=observed, score_test=observed)

    base = {"alpha": 0.05, "multiplier": bool(multiplier), "M_mult": int(M_mult)}
    return CJ.JRPToolkit(marginal_model=marginal_model, build_samples=p3_build_samples,
                         fit_pair=J.context_fit_pair(fit_pair_with_mode(cfg.copula_mode), base), fit_pair_context=True,
                         description="runner P3 toolkit (%s, observed %s)" % (cfg.config_id, observed))


def p3_pairs(cfg):
    """The primary pair of a P3 configuration and the second pair of the lever p3_qs_b199 ((Q, S) beside (Q, TWLd); (Q, TWLd) beside
    another primary pair)."""
    rp = cfg.rp_pair
    return [rp, "Q_S"] if rp != "Q_S" else [rp, "Q_TWLd"]


def p3_layout():
    MC, J = _p3_modules()
    nl, ns = len(J.LEVELS), len(J.SAMPLES)
    blocks = [(k, (3, nl)) for k in J.STATS_LEVEL] + [(k, (2,)) for k in J.STATS_SAMPLE] + [(k, ()) for k in J.STATS_MARGINAL] + \
             [("A_null_inner", (3, nl))]
    width = sum(int(np.prod(s)) if s else 1 for _, s in blocks)
    return blocks, width


def pack_p3(res, pair_names):
    """Fixed-width float64 array (mouths x pairs x width) of one jrp_replicate result; NaN for a pair the replicate did not compute."""
    blocks, width = p3_layout()
    m = res["T_AND"].shape[0]
    out = np.full((m, len(pair_names), width), np.nan)
    for po, pair in enumerate(pair_names):
        if pair not in res["pairs"]:
            continue
        pi = res["pairs"].index(pair)
        k = 0
        for name, shp in blocks:
            w = int(np.prod(shp)) if shp else 1
            if name in res:
                out[:, po, k:k + w] = np.asarray(res[name][:, pi], np.float64).reshape(m, w)
            k += w
    return out.reshape(m, len(pair_names) * width)


def unpack_p3(arr, pair_names):
    """Inverse of pack_p3 for an array (..., mouths, pairs x width): {pair: {stat: array (..., mouths, *shape)}}."""
    blocks, width = p3_layout()
    A = np.asarray(arr, np.float64)
    lead = A.shape[:-1]
    A = A.reshape(lead + (len(pair_names), width))
    out = {}
    for po, pair in enumerate(pair_names):
        k = 0
        d = {}
        for name, shp in blocks:
            w = int(np.prod(shp)) if shp else 1
            d[name] = A[..., po, k:k + w].reshape(lead + tuple(shp))
            k += w
        out[pair] = d
    return out


def obs_rng_callable(seed_config_int):
    """The rng callable of the observed P3 run (OPEN_DEFAULTS 'seed_subs')."""
    def f(kind, sub):
        return rng_for(MASTER_SEED, PHASE["P3"], seed_config_int, KIND["OBS"], 0, KIND[kind] * 1024 + int(sub))
    return f


def boot_rng_callable(seed_config_int, b):
    def f(kind, sub):
        return rng_for(MASTER_SEED, PHASE["P3"], seed_config_int, KIND[kind], b, int(sub))
    return f


# ------------------------------------------------------------------------------------------------ replicate engine (4.9, K1)
_W = {"series": {}, "aux": {}, "toolkit": {}}


def _worker_init(env):
    for k, v in env.items():
        os.environ[k] = v


class EnginePool:
    """A fixed pool of spawn worker processes (spec 4.9, G1-5: 2 workers; 1 for the identity test), created on first use and reused by
    every run_replicates call of a driver invocation; each worker loads a series once per configuration."""

    def __init__(self, workers):
        self.workers = int(workers)
        self._pool = None

    def pool(self):
        if self._pool is None:
            ctx = mp.get_context("spawn")
            self._pool = ctx.Pool(processes=self.workers, initializer=_worker_init, initargs=(THREAD_ENV,))
        return self._pool

    def close(self):
        if self._pool is not None:
            self._pool.close()
            self._pool.join()
            self._pool = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


def _series_for(spec):
    key = (spec["series_path"], json.dumps(spec["config"], sort_keys=True), spec["phase_label"])
    if key not in _W["series"]:
        if len(_W["series"]) >= 3:
            _W["series"].pop(next(iter(_W["series"])))
        unlock_from_record(spec["gate"])
        _W["series"][key] = load_series(spec["series_path"], RunConfig.from_dict(spec["config"]), phase=spec["phase_label"])
    return _W["series"][key]


def _aux_for(path):
    if path not in _W["aux"]:
        with np.load(path, allow_pickle=False) as z:
            _W["aux"][path] = {k: z[k] for k in z.files}
    return _W["aux"][path]


def spec_hash(spec):
    keys = ("task", "kind", "level_var", "config_canonical", "seed_config_int", "B_secondary", "N_inner", "targets", "n_inj", "n_full",
            "B_power_full", "B_tnull", "B_inner_boot", "pairs", "series_sha256", "chunk", "phase", "aux_sha256")
    d = {k: spec.get(k) for k in keys}
    return hashlib.sha1(json.dumps(d, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def make_spec(task, kind, S, cfg, gate, phase_label, seed_config_int, chunk=100, **extra):
    """The picklable description of a replicate job (every field that determines its content enters spec_hash)."""
    spec = {"task": task, "kind": kind, "config": cfg.to_dict(), "config_canonical": cfg.canonical_json, "config_id": cfg.config_id,
            "config_int": int(cfg.config_int), "seed_config_int": int(seed_config_int), "series_path": S.path,
            "series_sha256": S.inputs["series"]["sha256"], "gate": gate.to_dict(), "phase_label": phase_label,
            "phase": PHASE["P3"] if phase_label == "P3" else PHASE["P2"], "chunk": int(chunk)}
    spec.update(extra)
    spec["spec_hash"] = spec_hash(spec)
    return spec


def chunk_path(cache_dir, spec, k, b0, b1):
    lab = spec.get("label") or spec["kind"]
    return os.path.join(cache_dir, "p2_%s_%s_%s_chunk%03d_b%dto%d_v1.npz" % (spec["phase_label"].lower(), spec["config_id"], lab, k, b0, b1))


def verify_chunk(path, spec, b0, b1):
    """Refuse (ChunkMismatchError) a chunk whose config_int, seed_config_int, kind, range, MASTER_SEED or spec hash differ (design 2.10)."""
    try:
        with np.load(path, allow_pickle=False) as z:
            got = {"b0": int(z["b0"]), "b1": int(z["b1"]), "config_int": int(z["config_int"]), "seed_config_int": int(z["seed_config_int"]),
                   "kind_code": int(z["kind_code"]), "master_seed": int(z["master_seed"]), "spec_hash": str(z["spec_hash"])}
    except Exception as exc:
        raise ChunkMismatchError("chunk %s cannot be read: %s" % (path, exc))
    want = {"b0": b0, "b1": b1, "config_int": spec["config_int"], "seed_config_int": spec["seed_config_int"],
            "kind_code": KIND.get(spec.get("kind_seed", spec["kind"]), -1), "master_seed": MASTER_SEED, "spec_hash": spec["spec_hash"]}
    diff = {k: (got[k], want[k]) for k in want if got[k] != want[k]}
    if diff:
        raise ChunkMismatchError("chunk %s refused: %s" % (path, diff))


def _chunk_worker(args):
    spec, k, b0, b1, path = args
    t0 = time.time()
    data, depth, secs = TASKS[spec["task"]](spec, b0, b1)
    data = np.ascontiguousarray(data, np.float64)
    if data.nbytes >= CHUNK_LIMIT_BYTES:
        raise RuntimeError("chunk of %d bytes exceeds the 1 GB checkpoint limit" % data.nbytes)
    if os.path.exists(path):
        raise ChunkExistsError("chunk %s appeared while computing (never overwrite)" % path)
    tmp = path[:-4] + ".tmp%d.npz" % os.getpid()
    np.savez_compressed(tmp, data=data, b0=np.int64(b0), b1=np.int64(b1), config_int=np.int64(spec["config_int"]),
                        seed_config_int=np.int64(spec["seed_config_int"]), kind_code=np.int64(KIND.get(spec.get("kind_seed", spec["kind"]), -1)),
                        master_seed=np.int64(MASTER_SEED), spec_hash=np.array(spec["spec_hash"]), depth=np.asarray(depth, np.int8))
    os.replace(tmp, path)
    with open(path[:-4] + "_timing.json", "w", encoding="utf-8") as f:
        json.dump({"b0": b0, "b1": b1, "seconds": [float(s) for s in secs], "depth": [int(d) for d in depth], "pid": os.getpid(),
                   "wall_s": time.time() - t0}, f)
    return k, b0, b1, time.time() - t0


def run_replicates(pool, spec, B, cache_dir, resume=False, budget=None, logf=None):
    """Run replicates 0 to B - 1 of a job in chunks of spec['chunk'] consecutive replicates on the pool (spec 4.9, D19, K1): existing
    chunks are verified and reused when resume is True (refused otherwise), missing chunks are computed by the workers and written
    atomically, and the result is assembled in index order, so it does not depend on the worker count, the chunking order or the
    resume point. budget: a dict {'remaining': n} (test hook) that stops the engine after n new chunks (EngineInterrupted).
    Returns (array (B, ...), info)."""
    logf = logf or log
    os.makedirs(cache_dir, exist_ok=True)
    B = int(B)
    ch = int(spec["chunk"])
    ranges = [(k, b0, min(B, b0 + ch)) for k, b0 in enumerate(range(0, B, ch))]
    todo, reused = [], 0
    for k, b0, b1 in ranges:
        path = chunk_path(cache_dir, spec, k, b0, b1)
        if os.path.exists(path):
            if not resume:
                raise ChunkExistsError("chunk %s exists; rerun with --resume to reuse it (never overwrite)" % path)
            verify_chunk(path, spec, b0, b1)
            reused += 1
        else:
            todo.append((spec, k, b0, b1, path))
    interrupted = False
    if budget is not None and budget.get("remaining") is not None and len(todo) > budget["remaining"]:
        todo = todo[:max(0, int(budget["remaining"]))]
        interrupted = True
    t0 = time.time()
    if todo:
        for k, b0, b1, secs in pool.pool().imap_unordered(_chunk_worker, todo):
            logf("engine %s %s %s: chunk %d (replicates %d to %d) written in %.1f s" % (spec["phase_label"], spec["config_id"],
                                                                                     spec.get("label") or spec["kind"], k, b0, b1 - 1, secs))
    if budget is not None and budget.get("remaining") is not None:
        budget["remaining"] -= len(todo)
    if interrupted:
        raise EngineInterrupted("stopped after writing the allowed number of new chunks (test hook)")
    arrays, depth, seconds = [], [], []
    for k, b0, b1 in ranges:
        path = chunk_path(cache_dir, spec, k, b0, b1)
        with np.load(path, allow_pickle=False) as z:
            arrays.append(z["data"])
            depth.append(z["depth"])
        tp = path[:-4] + "_timing.json"
        if os.path.exists(tp):
            with open(tp, encoding="utf-8") as f:
                seconds.extend(json.load(f)["seconds"])
    A = np.concatenate(arrays, axis=0) if arrays else np.zeros((0,))
    info = {"B": B, "chunks": len(ranges), "reused": reused, "computed": len(todo), "wall_s": time.time() - t0,
            "depth": np.concatenate(depth).astype(int).tolist() if depth else [], "seconds_per_replicate": seconds,
            "files": [os.path.basename(chunk_path(cache_dir, spec, k, b0, b1)) for k, b0, b1 in ranges], "spec_hash": spec["spec_hash"]}
    return A, info


# ------------------------------------------------------------------------------------------------ worker tasks
def _task_p2_chain(spec, b0, b1):
    """P2 null or bootstrap replicates of events.mouth_chain (spec 4.3; depth schedule of lever p2_secondary_b199)."""
    S = _series_for(spec)
    cfg = RunConfig.from_dict(spec["config"])
    kind = spec["kind"]
    H = S.H[spec["level_var"]]
    Q = S.Q
    width = E.ReplicateResult.width(cfg.lag_lo, cfg.lag_hi, S.ny)
    data = np.full((b1 - b0, S.m, width), np.nan)
    depth, secs = [], []
    tv = cfg.q_threshold == "time_varying"
    for b in range(b0, b1):
        t = time.perf_counter()
        d = "full" if b < spec["B_secondary"] else "nj"
        rng = rng_for(MASTER_SEED, spec["phase"], spec["seed_config_int"], KIND[kind], b, 0)
        if kind == "BOOT":
            idx, ys = S.cal.boot_index(rng)
            res = E.mouth_chain(Q[idx], H[idx], boot_calendar(S.cal, idx, ys), cfg, d, uQ_t=None)
        else:
            idx = null_index(S.cal, kind, rng, cfg.window, cfg)
            res = E.mouth_chain(Q, np.ascontiguousarray(H[idx]), S.cal, cfg, d, uQ_t=S.uQ_t if tv else None)
        data[b - b0] = res.pack()
        depth.append(1 if d == "full" else 0)
        secs.append(time.perf_counter() - t)
    return data, depth, secs


def _task_p2_tau(spec, b0, b1):
    """N1 replicates of tau_SH and tau_SQ on the return-period variable (the admissibility null of P3; design section 9 item 26)."""
    S = _series_for(spec)
    cfg = RunConfig.from_dict(spec["config"])
    H = S.H[spec["level_var"]]
    data = np.full((b1 - b0, S.m, 2), np.nan)
    depth, secs = [], []
    for b in range(b0, b1):
        t = time.perf_counter()
        rng = rng_for(MASTER_SEED, spec["phase"], spec["seed_config_int"], KIND["N1"], b, 0)
        idx = S.cal.n1_index(rng)
        data[b - b0] = sample_taus(S.Q, H[idx], cfg, S.cal.didx, S.uQ_t)
        depth.append(1)
        secs.append(time.perf_counter() - t)
    return data, depth, secs


def _task_p2_inner(spec, b0, b1):
    """Inner N1 and N3 nulls of bootstrap replicate b (spec 4.3 headline bands): N_inner replicates each on the resampled series; the
    replicate mean of the configured joint count per mouth, shape (mouths, 2) with column 0 N1 and column 1 N3."""
    S = _series_for(spec)
    cfg = RunConfig.from_dict(spec["config"])
    H = S.H[spec["level_var"]]
    K = int(spec["N_inner"])
    data = np.full((b1 - b0, S.m, 2), np.nan)
    depth, secs = [], []
    for b in range(b0, b1):
        t = time.perf_counter()
        rng = rng_for(MASTER_SEED, spec["phase"], spec["seed_config_int"], KIND["BOOT"], b, 0)
        idx, ys = S.cal.boot_index(rng)
        cb = boot_calendar(S.cal, idx, ys)
        Qb, Hb = np.ascontiguousarray(S.Q[idx]), np.ascontiguousarray(H[idx])
        acc = np.zeros((S.m, 2))
        for k in range(K):
            r1 = rng_for(MASTER_SEED, spec["phase"], spec["seed_config_int"], KIND["INNER"], b, 2 * k)
            acc[:, 0] += E.mouth_chain(Qb, np.ascontiguousarray(Hb[cb.n1_index(r1)]), cb, cfg, "nj")["T"]
            r3 = rng_for(MASTER_SEED, spec["phase"], spec["seed_config_int"], KIND["INNER"], b, 2 * k + 1)
            n3i = cb.n3_index(r3, per_year=n3_per_year_of(cfg))[0]          # B2: the N3 reading of this configuration
            acc[:, 1] += E.mouth_chain(Qb, np.ascontiguousarray(Hb[n3i]), cb, cfg, "nj")["T"]
        data[b - b0] = acc / max(K, 1)
        depth.append(0)
        secs.append(time.perf_counter() - t)
    return data, depth, secs


def power_rng_path(seed_config_int, phase, j, e):
    """Adapter 2: the seed path of one inference.power_study call with a single injection that reproduces the draws of injection j and
    effect e of a call with every injection: (INJECT, 0, 0) -> (INJECT, j, e); (N1, b, 1000) -> (N1, b, 1000 (e + 1) + j)."""
    def path(kind, b, sub=0):
        if kind == KIND["INJECT"]:
            return rng_for(MASTER_SEED, phase, seed_config_int, kind, j, e)
        if kind == KIND["N1"]:
            return rng_for(MASTER_SEED, phase, seed_config_int, kind, b, 1000 * (e + 1) + j)
        return rng_for(MASTER_SEED, phase, seed_config_int, kind, b, sub)
    return path


POWER_FIELDS = ("det_bh_global", "det_count_test", "det_pooled_E", "det_g2_a", "achieved_tau_mean", "verification", "det_g2_a_full")


def _task_p2_power(spec, r0, r1):
    """Power study injections (spec 4.3) on the pool: replicate r = e x n_inj + j is injection j of effect e; the output per replicate
    is (scopes x 7) of POWER_FIELDS from inference.power_study with one injection (adapter 2)."""
    S = _series_for(spec)
    cfg = RunConfig.from_dict(spec["config"])
    aux = _aux_for(spec["aux_path"])
    H = S.H[spec["level_var"]]
    key = ("power_series", spec["aux_path"])
    if key not in _W["aux"]:
        opt = E.chain_options(cfg)
        adj = E.pit_adjust if opt.adjustment == "pit" else E.zscore_adjust
        _W["aux"][key] = {"Q": S.Q, "H": H, "cal": S.cal, "aQ": adj(E.q_transform(S.Q), S.cal.didx, opt.half_window),
                          "aH": adj(H, S.cal.didx, opt.half_window), "lc": np.asarray(aux["lc"], np.int64),
                          "sea": S.mouths["sea"], "w": block_weights(S), "member": cfg.member, "window": cfg.window}
    series = _W["aux"][key]
    targets = list(spec["targets"])
    n_inj = int(spec["n_inj"])
    scopes = list(spec["scopes"])
    data = np.full((r1 - r0, len(scopes), len(POWER_FIELDS)), np.nan)
    depth, secs = [], []
    for r in range(r0, r1):
        t = time.perf_counter()
        e, j = divmod(r, n_inj)
        rows = I.power_study(series, cfg, aux["null_T"], targets=(targets[e],), n_inj=1, n_full=1 if j < int(spec["n_full"]) else 0,
                             rng_path=power_rng_path(spec["seed_config_int"], spec["phase"], j, e), chain=None,
                             B_full=int(spec["B_power_full"]), depth="full", scope_seas=spec.get("scope_seas"))
        for row in rows:
            if row["scope"] in scopes:
                si = scopes.index(row["scope"])
                data[r - r0, si] = [row["det_bh_global"], row["det_count_test"], row["det_pooled_E"], row["det_g2_a"],
                                    row["achieved_tau_mean"], row["verification"], row["det_g2_a_full"]]
        depth.append(1 if j < int(spec["n_full"]) else 0)
        secs.append(time.perf_counter() - t)
    return data, depth, secs


def _toolkit_for(spec):
    key = (json.dumps(spec["config"], sort_keys=True), "rep")
    if key not in _W["toolkit"]:
        _W["toolkit"][key] = make_p3_toolkit(RunConfig.from_dict(spec["config"]), observed=False)
    return _W["toolkit"][key]


def p3_aux_views(aux, pair_names, levels):
    """tau_null {pair: {S_H, S_Q: (m, B)}}, T_null_fixed {pair: {level: (m, 3)}} (when present), levels_obs {pair: {level: (m, 2)}},
    headline mask and marginal parameters from a P3 aux file."""
    tau_null = {p: {"S_H": aux["tau_SH_%s" % p], "S_Q": aux["tau_SQ_%s" % p]} for p in pair_names if "tau_SH_%s" % p in aux}
    T_null = {}
    for p in pair_names:
        d = {lev: aux["Tnull_%s_%s" % (p, lev)] for lev in levels if "Tnull_%s_%s" % (p, lev) in aux}
        if d:
            T_null[p] = d
    lv = {p: {lev: aux["levels_%s_%s" % (p, lev)] for lev in ("1yr", "2yr", "10yr", "50yr") if "levels_%s_%s" % (p, lev) in aux}
          for p in pair_names}
    return tau_null, (T_null or None), lv, np.asarray(aux["headline"], bool)


def _task_p3_boot(spec, b0, b1):
    """P3 water-year bootstrap replicates of jrp.jrp_replicate (spec 4.6; levers p3_tk_b199 and p3_qs_b199; the inner N1 null of 99 at
    headline rivers in replicates b < B_inner_boot with inner_rng_path_for of replicate b)."""
    MC, J = _p3_modules()
    S = _series_for(spec)
    cfg = RunConfig.from_dict(spec["config"])
    aux = _aux_for(spec["aux_path"])
    pairs = list(spec["pairs"])
    tau_null, T_null, levels_obs, head = p3_aux_views(aux, pairs, J.LEVELS)
    tk = _toolkit_for(spec)
    _, width = p3_layout()
    data = np.full((b1 - b0, S.m, len(pairs) * width), np.nan)
    depth, secs = [], []
    for b in range(b0, b1):
        t = time.perf_counter()
        rng = rng_for(MASTER_SEED, PHASE["P3"], spec["seed_config_int"], KIND["BOOT"], b, 0)
        idx, ys = S.cal.boot_index(rng)
        cb = boot_calendar(S.cal, idx, ys)
        Hd = {p: np.ascontiguousarray(S.H[p.split("_", 1)[1]][idx]) for p in pairs}
        sv = CJ.SeriesView(Q=np.ascontiguousarray(S.Q[idx]), H=Hd, cal=cb, month=cb.month)
        dep = J.depth_for(b, int(spec["B_secondary"]), headline=head, inner=b < int(spec["B_inner_boot"]))
        res = J.jrp_replicate(sv, cfg, tau_null, T_null, boot_rng_callable(spec["seed_config_int"], b), toolkit=tk, levels_obs=levels_obs,
                              depth=dep, inner_rng_path=J.inner_rng_path_for(MASTER_SEED, PHASE["P3"], spec["seed_config_int"], b))
        data[b - b0] = pack_p3(res, pairs)
        depth.append(1 if dep["tk"] else 0)
        secs.append(time.perf_counter() - t)
    return data, depth, secs


def _task_p3_tnull(spec, i0, i1):
    """T_AND,null medians (spec 4.6) mouth by mouth: jrp.t_and_null with B_tnull N1 replicates per mouth and pair, marginals held at
    the observed parameters, the N1 tau null of the pair; replicate index = mouth; output (1, pairs x 6 levels x 3 samples)."""
    MC, J = _p3_modules()
    S = _series_for(spec)
    cfg = RunConfig.from_dict(spec["config"])
    aux = _aux_for(spec["aux_path"])
    pairs = list(spec["pairs"])
    tau_null, _, levels_obs, head = p3_aux_views(aux, pairs, J.LEVELS)
    tk = _toolkit_for(spec)
    nl = len(J.LEVELS)
    data = np.full((i1 - i0, 1, len(pairs) * nl * 3), np.nan)
    depth, secs = [], []
    path = CJ.make_rng_path(MASTER_SEED, PHASE["P3"], spec["seed_config_int"], KIND["N1"])
    for i in range(i0, i1):
        t = time.perf_counter()
        for po, pair in enumerate(pairs):
            if not np.all(np.isfinite(aux["marg_%s" % pair][i])):
                continue
            uQ, sQ, xQ, lQ, uH, sH, xH, lH = [float(v) for v in aux["marg_%s" % pair][i]]
            marg = {"Q": CJ.MarginalLite(u=uQ, sigma=sQ, xi=xQ, lam=lQ), "H": CJ.MarginalLite(u=uH, sigma=sH, xi=xH, lam=lH)}
            H = S.H[pair.split("_", 1)[1]]
            sv = CJ.SeriesView(Q=np.ascontiguousarray(S.Q[:, i]), H=np.ascontiguousarray(H[:, i]), cal=S.cal, month=S.cal.month)
            spec_lv = {}
            for lev in J.LEVELS:
                if lev in J.HEADLINE_ONLY and not head[i]:
                    continue
                if lev in J.LEVEL_U:
                    spec_lv[lev] = ("u", J.LEVEL_U[lev])
                elif lev in levels_obs[pair] and np.all(np.isfinite(levels_obs[pair][lev][i])):
                    spec_lv[lev] = (float(levels_obs[pair][lev][i, 0]), float(levels_obs[pair][lev][i, 1]))
            tn = {s: (tau_null[pair][s][i] if pair in tau_null else None) for s in ("S_H", "S_Q")}
            out = J.t_and_null(sv, cfg, marg, tn, path, B=int(spec["B_tnull"]), levels=spec_lv, toolkit=tk, pair=pair, mouth=int(i), quiet=True)
            for li, lev in enumerate(J.LEVELS):
                if lev in out:
                    for j, s in enumerate(J.SAMPLES):
                        data[i - i0, 0, po * nl * 3 + li * 3 + j] = out[lev][s]
        depth.append(1)
        secs.append(time.perf_counter() - t)
    return data, depth, secs


TASKS = {"p2_chain": _task_p2_chain, "p2_tau": _task_p2_tau, "p2_inner": _task_p2_inner, "p2_power": _task_p2_power,
         "p3_boot": _task_p3_boot, "p3_tnull": _task_p3_tnull}


# ------------------------------------------------------------------------------------------------ materiality and reruns (4.8, 4.9)
def sensitivity_verdict(kind, primary_value, sens_value, primary_boot=None, sens_boot=None, paired=True):
    """The materiality rule of spec 4.8 (inference.materiality) on common replicate indices; unpaired inputs (another window or
    resampling unit) use the index-wise difference of independent replicate arrays and say so in the rule text."""
    if kind == "share":
        out = I.materiality({"value": primary_value}, {"value": sens_value}, "share")
    else:
        pb = np.asarray(primary_boot, np.float64)
        sb = np.asarray(sens_boot, np.float64)
        n = min(pb.shape[0], sb.shape[0])
        out = I.materiality({"value": primary_value, "boot": pb[:n]}, {"value": sens_value, "boot": sb[:n]}, kind)
        out["B_common"] = int(n)
    out["paired"] = bool(paired)
    if not paired:
        out["rule"] = "unpaired (different window or resampling unit): " + out["rule"]
    return out


def screen_and_rerun(verdicts, sea_p_values, lo=0.02, hi=0.10, mouth_p=None, mouth_share=None):
    """Rerun trigger of spec 4.9 (design section 9 item 39): True when any verdict is material or any sea-level p (pooled E N1 p per
    sea and national, the Wald p of pooled log E) lies in [lo, hi]. The sea-level reading is the default because with 59 mouths a
    mouth-level trigger fires for every configuration and breaks the 20 % rerun share of plan K1 (OPEN_DEFAULTS['rerun_trigger']).
    Audit fix A6: the bounded mouth-level trigger of the audit is available and off by default. When mouth_p (the local p per mouth)
    is given, the share of mouths with a local p in [lo, hi] is always computed and reported as a diagnostic reason; it fires a rerun
    only when mouth_share is a number and the share reaches it (for example mouth_share = 0.10). The author is to state the chosen
    reading in spec 4.9. Returns (rerun, reasons)."""
    fire = [v.get("statistic", "") + " " + v.get("scope", "") + " material" for v in verdicts if v.get("material")]
    for name, p in sea_p_values.items():
        if p is not None and np.isfinite(p) and lo <= p <= hi:
            fire.append("%s p %.4f in [%.2f, %.2f]" % (name, p, lo, hi))
    reasons = list(fire)
    if mouth_p is not None:
        mp = np.asarray(mouth_p, np.float64)
        fin = np.isfinite(mp)
        share = float(np.mean((mp[fin] >= lo) & (mp[fin] <= hi))) if fin.any() else np.nan
        note = "share of mouths with a local p in [%.2f, %.2f] %.3f (%d mouths)" % (lo, hi, share, int(fin.sum()))
        if mouth_share is not None and np.isfinite(share) and share >= float(mouth_share):
            fire.append(note + ", at or above the bounded mouth-level trigger %.2f" % float(mouth_share))
            reasons.append(fire[-1])
        else:
            reasons.append(note + "; diagnostic only, the bounded mouth-level trigger is off (spec 4.9 reads at sea level)")
    return bool(fire), reasons


# ------------------------------------------------------------------------------------------------ table schemas (spec 0 and 6; design 2.9)
PREFIX = ["config_id", "member", "window", "mouth_set", "resampling_unit", "station", "level_var"]
MOUTH_ID = ["hyriv", "river_basin_name", "sea", "block", "dam_flag", "dor", "upland_km2", "glofas_paired"]


def _chi_cols():
    cols = []
    for stat in ("chi", "chibar"):
        for kind in ("raw", "adj"):
            for u in ("090", "095", "098"):
                name = "%s_%s_%s" % (stat, u, kind)
                cols += [name, name + "_lo", name + "_hi"]
                if name == "chi_095_adj":
                    cols.append("chi_095_adj_N1_p")
    return cols


TABLE_SCHEMAS = {
    "p2_dependence_mouth_v1.csv": PREFIX + MOUTH_ID + [
        "n_days", "n_wy", "p", "u_Q", "u_H", "n_H_clusters", "n_Q_clusters", "theta_Q", "theta_Q_lo", "theta_Q_hi", "NJ", "NSH", "N1_mean",
        "N1_p", "N1_bh", "N3_mean", "N3_p", "N3_bh", "E", "E_lo", "E_hi", "E_storm", "E_storm_lo", "E_storm_hi", "E_interannual", "lc",
        "lc_unrounded", "lc_lo", "lc_hi", "lstar", "tau_raw_lc", "tau_adj_lc", "tau_adj_lc_lo", "tau_adj_lc_hi", "tau_adj_N1_p", "tau_wy_H",
        "tau_wy_Q", "tau_SH", "tau_SQ", "tau_SH_N1_p", "tau_SQ_N1_p", "CEP_QH", "Pbase_all_Q", "Pbase_mon_Q", "LMF_QH", "LMF_QH_N1_p",
        "LMF_QH_N3_p", "CEP_HQ", "Pbase_all_H", "Pbase_mon_H", "LMF_HQ", "LMF_HQ_N1_p", "LMF_HQ_N3_p"] + _chi_cols() + [
        "n_block_pairs", "B_null_primary", "B_null_secondary", "B_boot", "screened", "rerun", "dropped_reason"],
    "p2_dependence_sea_v1.csv": PREFIX + [
        "scope", "n_mouths", "n_blocks", "n_eff", "E_pooled", "E_pooled_lo", "E_pooled_hi", "E_pooled_N1_p", "E_pooled_inner_lo",
        "E_pooled_inner_hi", "E_storm_pooled", "E_storm_pooled_lo", "E_storm_pooled_hi", "E_storm_pooled_N3_p", "tau_raw_pooled",
        "tau_adj_pooled", "tau_adj_pooled_lo", "tau_adj_pooled_hi", "CEP_QH_pooled", "Pbase_mon_Q_pooled", "LMF_QH_pooled",
        "chi_095_raw_median", "chi_095_adj_median", "chibar_095_adj_median", "bh_share_N1", "bh_share_N3"],
    "p2_dependence_month_v1.csv": PREFIX + ["scope", "month", "NJ_obs", "NJ_N1_lo", "NJ_N1_hi", "NJ_N1_median"],
    "p2_dependence_field_v1.csv": PREFIX + [
        "scope", "null", "statistic", "bh_global", "K_obs", "K_null_median", "p_field_count", "p_min_obs", "p_walker_ensemble",
        "p_walker_analytic", "wald_chi2", "wald_df", "wald_p", "c_BS_AE", "c_BS_AE_lo", "c_BS_AE_hi", "c_BS_MED", "c_BS_MED_lo",
        "c_BS_MED_hi", "c_AE_MED", "c_AE_MED_lo", "c_AE_MED_hi", "rotation_p", "n_rotations"],
    "p2_dependence_lag_v1.csv": PREFIX + [
        "row_type", "block", "sea", "lc_block", "log_area_block", "travel_time_d_block", "spearman_area", "p_perm_area", "spearman_travel",
        "p_perm_travel", "n_blocks", "B_perm", "hyriv", "lc_merra2", "lc_merra2_lo", "lc_merra2_hi", "lc_era5", "lc_era5_lo", "lc_era5_hi",
        "lc_glofas", "lc_glofas_lo", "lc_glofas_hi", "lc_diff_merra2_glofas", "lc_diff_merra2_glofas_lo", "lc_diff_merra2_glofas_hi"],
    "p2_dependence_trend_v1.csv": PREFIX + [
        "row_type", "hyriv", "sea", "slope_NJ_per_decade", "slope_NJ_p_perm", "slope_NJ_bh", "slope_LMF_per_decade", "slope_LMF_p_perm",
        "mk_block_p", "mk_hamed_rao_p", "split_p", "h4b_slope_TWL", "h4b_slope_TWLd", "h4b_diff", "h4b_diff_lo", "h4b_diff_hi",
        "h4a_diff_NJ", "h4a_diff_NJ_lo", "h4a_diff_NJ_hi", "h4a_diff_chi", "h4a_diff_chi_lo", "h4a_diff_chi_hi", "tide_p99_m",
        "tide_p99_ge_0p15m", "window_start_wy", "window_end_wy", "window_width_wy", "nj_mean_20wy", "lmf_mean_20wy", "p_field_count",
        "sign_agree_members_W2", "sign_agree_windows_merra2", "trend_reportable"],
    "p2_dependence_rq5_v1.csv": PREFIX + [
        "row_type", "comparison", "kappa", "kappa_lo", "kappa_hi", "spearman_logE", "spearman_chi095", "n_paired", "delta_flagged_mean",
        "delta_unflagged_mean", "did_coef", "did_p_perm", "n_flagged", "n_unflagged", "strata"],
    "p2_power_v1.csv": PREFIX + [
        "effect_tau", "scope", "n_injections", "achieved_tau_mean", "achieved_tau_sd", "det_bh_global", "det_count_test", "det_pooled_E",
        "det_g2_a", "verification", "B_null"],
    "p2_jrp_v1.csv": PREFIX + MOUTH_ID + [
        "pair", "sample", "level", "n_sample", "lambda_s", "uQ_p", "uQ", "sigma_Q", "xi_Q", "lambda_Q", "uH_p", "uH", "sigma_H", "xi_H",
        "lambda_H", "gev_flag_Q", "gev_flag_H", "score_test_p_selected_Q", "score_test_lowest_not_rejected_p_Q",
        "score_test_agrees_cv_Q", "score_test_p_selected_H", "score_test_lowest_not_rejected_p_H", "score_test_agrees_cv_H",
        "q_level", "h_level", "family", "family_alt", "theta", "theta2", "tau_sample", "T_AND",
        "T_AND_lo", "T_AND_hi", "T_AND_alt", "T_OR", "T_OR_lo", "T_OR_hi", "T_K", "T_K_lo", "T_K_hi", "AEP", "P_L30", "T_H", "T_Q",
        "T_AND_ind", "T_AND_season", "T_AND_null", "A_null", "A_null_lo", "A_null_hi", "A_null_inner_lo", "A_null_inner_hi", "A_season",
        "A_season_lo", "A_season_hi", "A_ind", "A_ind_lo", "A_ind_hi", "n_and_events", "NJ_rate_empirical", "extrapolation_flag",
        "gof_flag", "headline", "B_boot", "B_tk", "B_null_median"],
    "p2_jrp_copula_v1.csv": PREFIX + MOUTH_ID + [
        "pair", "sample", "n", "tau", "tau_N1_p", "eta", "eta_lo", "eta_hi", "eta_n_exc", "chi_080", "chi_090", "chi_090_lo", "chibar_080",
        "chibar_090", "tail_class", "admissible", "aic_independence", "aic_gumbel", "aic_survival_clayton", "aic_frank", "aic_gaussian",
        "aic_student_t", "selected", "alternative", "delta_aic", "cvm_Sn", "cvm_p_mult", "cvm_bh_reject", "cvm_p_param", "ht_alpha",
        "ht_beta", "ht_T_AND_1yr"],
    "p2_jrp_nonstationary_v1.csv": PREFIX + MOUTH_ID + [
        "variable", "applied", "threshold_slope_per_decade", "scale_slope_per_decade", "xi", "lr_stat", "lr_p", "qr_method"],
    "p2_sensitivity_v1.csv": PREFIX + [
        "factor", "level", "statistic", "scope", "primary", "sensitivity", "diff", "diff_lo", "diff_hi", "rule", "material", "B_used",
        "rerun"],
    "p2_val_consistency_v1.csv": PREFIX + [
        "row_type", "radius_km", "period", "variable", "episode_id", "n_events", "date", "mouth_hyriv", "sea", "pct_Q",
        "pct_S", "pct_TWLd", "hit_Q", "hit_S", "hit_TWLd", "joint_hit_S", "joint_hit_TWLd", "chance_S", "chance_TWLd", "n_episodes",
        "hit_rate", "chance_rate", "poisson_binomial_expectation", "p_perm"],
    "p2_val_surge_skill_v1.csv": PREFIX + ["gauge", "station", "km", "n_days", "r_daily", "peak_timing_median_d", "p95_hit_rate"],
    "p2_val_glofas_v1.csv": PREFIX + ["hyriv", "r_daily", "xcorr_lag_d", "wy_max_day_diff_median", "dam_flag"],
}
TABLE_NAMES = tuple(TABLE_SCHEMAS.keys())

COLUMN_DOC = {
    "window_start_wy": "first water year of a descriptive 20-water-year moving window (spec 4.7; row_type moving_window)",
    "window_end_wy": "last water year of that window", "window_width_wy": "width of the moving window in water years",
    "nj_mean_20wy": "block-weighted mean of the annual joint count N_J over the window, per scope (descriptive, spec 4.7)",
    "lmf_mean_20wy": "block-weighted mean of the annual likelihood multiplication factor over the window (descriptive, spec 4.7)",
    "score_test_p_selected_Q": "Northrop and Coleman (2014) score-test p at the cross-validation candidate for Q (check beside the CV "
    "choice, spec 4.1 and 4.4; never the selector)",
    "score_test_lowest_not_rejected_p_Q": "candidate probability p of the lowest threshold candidate not rejected at 0.05 for Q",
    "score_test_agrees_cv_Q": "1 when that lowest candidate lies at or below the cross-validation candidate for Q",
    "score_test_p_selected_H": "the same score-test p at the cross-validation candidate for the water-level variable",
    "score_test_lowest_not_rejected_p_H": "candidate probability of the lowest candidate not rejected at 0.05 for that variable",
    "score_test_agrees_cv_H": "1 when that lowest candidate lies at or below the cross-validation candidate for that variable",
    "qr_method": "solver of the quantile-regression threshold of the nonstationary POT check (profile, or lp for the exact linear "
    "programme of jrp.nonstationary_pot)",
    "config_id": "configuration of the sensitivity grid (S00 primary; spec 4.8)", "member": "discharge member (merra2, era5, glofas)",
    "window": "W1 (water years 1981 to 2023) or W2 (1997 to 2022)", "mouth_set": "set_a, set_b, set_c, set_a_lagoon_sens, regulated, "
    "unregulated, glofas_paired", "resampling_unit": "water (water years) or calendar (S05)", "station": "p1, p2 or p3 pairing",
    "level_var": "water-level variable of the dependence analysis (S primary)", "hyriv": "HydroRIVERS id of the mouth",
    "NJ": "one-to-one joint events N_J(p) (spec 4.1)", "N1_p": "local mid-p of T against N1 (spec 4.3)", "N1_bh": "Benjamini-Hochberg "
    "significant at alpha_FDR 0.10 (1) or not (0)", "E": "excess ratio (N_obs + 0.5) / (mean N1 + 0.5)", "E_storm": "excess ratio "
    "against N3", "lc": "centroid lag rounded (days, positive when Q follows H)", "pair": "Q_TWLd or Q_S (spec 4.5, D3)",
    "sample": "S_H, S_Q or combined (spec 4.6)", "level": "evaluation level 1yr, 2yr, u095, u098, 10yr, 50yr (spec 4.6)",
    "A_null": "T_AND,null / T_AND (H3 headline)", "material": "materiality verdict of spec 4.8 (1 material)",
    "B_used": "replicates used for the verdict", "rule": "materiality rule applied",
    "statistic": "statistic of the row: in p2_sensitivity_v1.csv a sea summary of the materiality rule of spec 4.8 (pooled_E, "
    "pooled_tau_adj, bh_share_N1, pooled_E_storm, bh_share_N3 in P2; median_A_null in P3; OPEN_DEFAULTS sensitivity_statistics); in "
    "p2_dependence_field_v1.csv the field-tested statistic",
    "null_kind": "null whose replicates the sensitivity statistic of the row uses (N1, N2, N3 or N3b; empty for pooled_tau_adj)",
    "n3_variant": "N3 reading of the configuration: per_replicate (spec 4.3, one shift per replicate) or per_water_year (S42)",
}


def column_doc(col):
    if col in COLUMN_DOC:
        return COLUMN_DOC[col]
    for suf, text in (("_lo", "lower bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts)"),
                      ("_hi", "upper bound of the 90 % water-year bootstrap band (95 % for pairwise sea contrasts)"),
                      ("_N1_p", "local mid-p against the N1 null (spec 4.3)"), ("_N3_p", "local mid-p against the N3 null (spec 4.3)")):
        if col.endswith(suf):
            return "%s of %s" % (text, col[: -len(suf)])
    return "see review/p2_code_design_v2.md section 2.9 and the driver docstring"


# ------------------------------------------------------------------------------------------------ writers (design 2.9, 2.10)
def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "1" if v else "0"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        f = float(v)
        if math.isnan(f):
            return "NaN"
        if math.isinf(f):
            return "inf" if f > 0 else "-inf"
        return format(f, ".12g")
    return str(v)


def _json_safe(o):
    if isinstance(o, dict):
        return {str(k): _json_safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_json_safe(v) for v in o]
    if isinstance(o, np.ndarray):
        return [_json_safe(v) for v in o.tolist()]
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        f = float(o)
        return None if (math.isnan(f) or math.isinf(f)) else f
    return o


def check_no_dashes(text, what):
    for ch in DASHES:
        if ch in text:
            raise ValueError("house rule: U+%04X found in %s" % (ord(ch), what))


def write_table(rows, name, meta, out_root, gate, logf=None):
    """Write rows (dicts) to <out_root>/<name> in the schema order of TABLE_SCHEMAS (extra keys appended in order of first appearance)
    and <stem>_meta.json beside it, both through p2_config.fresh (never overwrite); no thousands separators; refuses tables/ for a
    synthetic input and any root other than tables/ for a real input; asserts that neither file contains U+2013 or U+2014. Returns
    the csv path."""
    logf = logf or log
    if name not in TABLE_SCHEMAS:
        raise ValueError("unknown table %s" % name)
    root = os.path.abspath(out_root)
    if not gate.real and (_inside(root, C.TABLES) or not any(_inside(root, r) for r in SYNTHETIC_ROOTS)):
        raise OutputRootError("synthetic outputs may not be written to %s" % root)
    if gate.real and _norm(root) != _norm(C.TABLES):
        raise OutputRootError("real outputs go to tables/ only")
    os.makedirs(root, exist_ok=True)
    cols = list(TABLE_SCHEMAS[name])
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(cols)
    for r in rows:
        w.writerow([_fmt(r.get(c)) for c in cols])
    text = buf.getvalue()
    check_no_dashes(text, name)
    path = C.fresh(os.path.join(root, name))
    stem = path[:-4]
    meta_path = C.fresh(stem + "_meta.json")
    meta = dict(meta)
    meta["table"] = os.path.basename(path)
    meta["n_rows"] = len(rows)
    meta["columns"] = {c: column_doc(c) for c in cols}
    mtext = json.dumps(_json_safe(meta), indent=1, ensure_ascii=False, allow_nan=False)
    check_no_dashes(mtext, os.path.basename(meta_path))
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(text)
    with open(meta_path, "w", encoding="utf-8") as f:
        f.write(mtext)
    logf("write_table: %s (%d rows, %d columns) and %s" % (path, len(rows), len(cols), os.path.basename(meta_path)))
    return path


def library_versions():
    import scipy
    import numba
    MC, J = _p3_modules()
    return {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "numba": numba.__version__,
            "p2lib": p2lib.__version__, "events": E.__version__, "inference": I.__version__, "marginals_copulas": MC.__version__,
            "jrp": J.__version__, "common_jrp": CJ.__version__, "runner": __version__}


def base_meta(script, version, task, gate, k1, configs, B_used, args_dict, inputs, t_start, workers, extra=None):
    """The common _meta.json content of design 2.10."""
    MC, J = _p3_modules()
    meta = {
        "script": script, "version": version, "created": time.strftime("%Y-%m-%d %H:%M:%S"), "task": task,
        "paper1_submitted": gate.paper1_submitted, "g2_decision": gate.g2_decision, "gate": gate.to_dict(),
        "synthetic_input": not gate.real, "g0": C.G0, "g1": C.G1, "g1r": C.G1R, "d9": C.D9, "spec": SPEC, "design": DESIGN,
        "accepted_decisions": "D1 to D21 (G0, 11 September 2026); G1-1 to G1-6 (G1, 11 September 2026); compute plan K1 (G1-5)",
        "configurations": [c.to_dict() | {"config_int": c.config_int, "canonical_json": c.canonical_json} for c in configs],
        "master_seed": MASTER_SEED, "seed_scheme": OPEN_DEFAULTS["seeds"], "seed_subs": OPEN_DEFAULTS["seed_subs"],
        "phase_codes": PHASE, "kind_codes": KIND, "B_used": B_used, "plan_K1": k1, "provisional": PROVISIONAL,
        "open_defaults": {"runner": OPEN_DEFAULTS, "events": E.OPEN_DEFAULTS, "inference": I.OPEN_DEFAULTS,
                          "marginals_copulas": MC.OPEN_DEFAULTS, "jrp_provisional": J.PROVISIONAL},
        "null_variants": I.null_variants_meta(N3_PER_YEAR, N3B_RANDOM_GROUPS),
        "n3_variant_per_configuration": {c.config_id: getattr(c, "n3_variant", "per_replicate") for c in configs},
        "inner_null_schedule": k1.get("inner_null"), "adapters": ADAPTERS, "arguments": args_dict, "inputs": inputs,
        "library_versions": library_versions(), "workers": int(workers), "runtime_s": time.time() - t_start,
    }
    if extra:
        meta.update(extra)
    return meta


def one_cm_counts(path, gate):
    """PROVISIONAL one_cm_criterion: counts per sea of distinct P1 stations whose clim_median_range_below_1cm flag is 1, from the mean
    level check table (read only after the D9 gate for a real input)."""
    if gate.real:
        require_unlocked(gate.series_path)
    if not os.path.exists(path):
        return {"available": False}
    per = {}
    seen = set()
    for r in read_csv_rows(path):
        if r.get("row_type") != "mouth":
            continue
        st = r.get("p1_station")
        if st in seen or not st:
            continue
        seen.add(st)
        sea = r.get("sea_r2", "")
        d = per.setdefault(sea, {"stations": 0, "below_1cm": 0})
        d["stations"] += 1
        d["below_1cm"] += int(str(r.get("clim_median_range_below_1cm", "0")).strip() in ("1", "True", "true"))
    return {"available": True, "reading": PROVISIONAL["one_cm_criterion"], "per_sea": per}


def travel_time_days(hyriv, path):
    """Travel time per mouth (spec 4.2 lag physics; OPEN_DEFAULTS 'travel_time'): DIST_UP_KM / 86.4 d from the HydroRIVERS attributes."""
    want = {int(h) for h in np.asarray(hyriv).tolist()}
    got = {}
    with open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            try:
                h = int(float(r["HYRIV_ID"]))
            except (KeyError, ValueError):
                continue
            if h in want:
                got[h] = _float(r.get("DIST_UP_KM")) / 86.4
    return np.array([got.get(int(h), np.nan) for h in np.asarray(hyriv).tolist()])


log("import %s (%s)" % (__version__, SPEC))
