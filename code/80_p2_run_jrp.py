"""80_p2_run_jrp.py  P3 driver: marginals, copulas and joint return periods of the drivers at the river mouths of Türkiye (this study).

Purpose
  Runs phase P3 of the design spec for one configuration (and the P3 sensitivities asked for) and writes the P3 tables of spec sections
  0 and 6: cross-validation marginal thresholds with the score-test check, GPD fits with profile-likelihood intervals and event levels,
  the GEV check with the Langbein conversion, the conditional samples S_H and S_Q, the tail class, admissibility against the N1 tau null
  of the P2 run, family selection with the structural range, the multiplier goodness-of-fit test with the Benjamini-Hochberg filter, the
  parametric Cramer-von Mises test and the Heffernan and Tawn model at the headline rivers, T_AND per sample and combined, T_OR, T_K,
  the annual exceedance probability and the design-life probability, the references T_AND,ind, T_AND,season and T_AND,null and the
  amplification factors A_null (headline), A_season and A_ind at the evaluation levels, the extrapolation and goodness-of-fit flags, the
  water-year bootstrap bands under the K1 levers (T_K and the (Q, S) pair in replicates b < 199, the inner N1 null of 99 at the headline
  rivers), the isolines of Figure 7, the nonstationary POT check where 4.7 asks for it, and the P3 rows of the sensitivity table.

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  4.1 marginal thresholds, 4.4 marginals, 4.5 copulas, 4.6 joint return periods, 4.7 model-based part, 4.8 P3 sensitivities and
  materiality, 4.9 and G1-5 (plan K1 levers p3_qs_b199 and p3_tk_b199, 2 workers, chunked checkpoints), D3, D12, D18, H3; section 8
  gates (D9 and G2); design review/p2_code_design_v2.md sections 2.9, 6, 7 and 8.2.

Schedule D9 and gate G2
  A real series is refused (exit code 2) without --paper1-submitted YYYY-MM-DD, and a real P3 run additionally needs
  --g2-decision GO|REFRAME (no copula work before G2); under REFRAME the copula work is restricted to the Benjamini-Hochberg
  significant mouths of the P2 run and the headline rivers. Both are recorded in every meta. D9 is met from 11 September 2026, the
  date the author reported the companion reconstruction submission (spec r7; record p2_config.D9), so a real run passes --paper1-submitted
  2026-09-11 and gate G2 then decides the copula work. A run without the flags stays synthetic and writes to the bench roots or to
  code/p2lib/tests/fixtures; every test and bench of 11 and 12 September 2026 was such a run.

Inputs
  --series (a file with the keys of cache/p2_mouth_series_v2.npz); the outputs of driver 79, whose cache holds
  p2_p3_tau_null_<config>_v1.npz (the N1 null of tau_SH and tau_SQ) and whose tables carry the BH classes (REFRAME) and the trend
  field significance (the nonstationary rule); code/p2_compute_plan_g1_v5_2026-09-25.json (plan K1 through runner.PLAN_PATH since
  gate G2, 25 September 2026; v1 to v4 kept).
  Item B1 (12 September 2026): the two P2 folders are resolved separately, because a real P2 run writes its tables to tables/ and
  its tau null to cache/ while a synthetic run writes both into one folder. --p2-tables and --p2-cache name them; --p2-root stays
  as the shorthand and resolves to tables/ and cache/ on a real run and to <root> and <root>/cache on a synthetic one
  (resolve_p2_roots). A missing tau null is now a refusal (exit 2), not a silent skip: without it the copula admissibility test of
  spec 4.5 would be dropped without a trace in the tables.

Outputs (in --out-root; tables/ for a real run)
  p2_jrp_v1.csv, p2_jrp_copula_v1.csv, p2_jrp_nonstationary_v1.csv and p2_sensitivity_v1.csv (the P2 rows of driver 79 completed with
  the P3 rows), each with _meta.json; in the cache folder: the replicate chunks, p2_jrp_aux_<config>_v1.npz, the isolines
  p2_jrp_isolines_<config>_v1.npz and p2_jrp_run_summary_v1.json (timings). Log: logs/80_p2_run_jrp.log.

Usage
  python code/80_p2_run_jrp.py --series <npz> (--p2-root <dir> | --p2-tables <dir> --p2-cache <dir>) [--config S00] [--B-boot 1000]
      [--B-tnull 199] [--B-secondary 199] [--B-screen 199] [--B-inner-boot 1000] [--B-pcvm 500] [--sens S01,S02,...] [--no-rerun]
      [--workers 2] [--chunk 100] [--resume] [--stop-after-chunks N] [--trial] [--paper1-submitted YYYY-MM-DD]
      [--g2-decision GO|REFRAME] [--out-root <dir>]
  --sens lists the P3 sensitivity configurations to screen (phase P3 or P2P3 of runner.sensitivity_grid; S12 and S13 are written
  as skipped rows while no data set is registered); the derived rows S32 to S34 come from the primary run without --sens.
  Exit codes: 0 done, 2 refused by a gate (D9, G2, the inner-null count gate V3), the output root rule, a missing P2 tau null (B1),
  a missing P2 table (V4) or a chunk check, 3 stopped by --stop-after-chunks (test hook).

Blocking-item round (12 September 2026; previous version code/_prev/80_p2_run_jrp_pre_blockingfix_2026-09-12.py)
  B1 separate P2 tables and P2 cache options with the --p2-root shorthand, and a hard error on a missing tau null (above).
  B3 --B-inner-boot defaults to the plan K1 lever p3_inner_null_b50 (the inner N1 null of 99 at the headline rivers in the first 50
     of the 1,000 bootstrap replicates, reduction factor 20) instead of the full bootstrap; the lever, its cost and its reduction
     factor are in code/p2_compute_plan_g1_v2_2026-09-12.json and in every meta of this driver (levers_applied.inner_null and
     inner_null_schedule).
  B6 schedule D9 is met from 11 September 2026 (spec r7): a real run passes --paper1-submitted 2026-09-11 and the gate records it.

Records round (14 September 2026; previous version code/_prev/80_p2_run_jrp_pre_r8records_2026-09-14.py)
  R4 The plan file is code/p2_compute_plan_g1_v3_2026-09-14.json (through runner.PLAN_PATH). The lever p3_inner_null_b50 and the
     default --B-inner-boot 50 are unchanged; the meta text of levers_applied.inner_null no longer repeats the 54.2 h of the
     blocking-item round, which was overstated, and quotes the corrected full-schedule total of the plan file instead (spec r8,
     pre-run decision 2).

No manuscript prose and no interpretation (earlier layout AI policy, D14).

Audit fix round (12 September 2026; previous version code/_prev/80_p2_run_jrp_pre_auditfix_2026-09-12.py)
  A12 The Northrop and Coleman (2014) score-test check that marginals_copulas.marginal_model computes on the observed fit is written
      to p2_jrp_v1.csv (score_test_p_selected_<var>, score_test_lowest_not_rejected_p_<var>, score_test_agrees_cv_<var> for the
      discharge and the water-level variable); v1 computed it and discarded it, so the check spec 4.1 asks for beside the
      cross-validation choice could not be read from any output.
  A13 The GEV flag rate of spec 4.4 is aggregated after the GEV loop (share of flagged mouths per variable with the number of
      comparable mouths) and written to the run summary and to the meta of p2_jrp_v1.csv.
  A14 The nonstationary POT solver is recorded: qr_method is a column of p2_jrp_nonstationary_v1.csv and the meta states that the
      profile quantile regression is used, not the exact linear programme of the same function (spec 4.7; author to record).
  A15 Per-table meta: the sensitivity table of this driver records sensitivity_rows_complete true and configs_included, so a run
      folder that holds both copies says which one is complete.

Verification-fix round (14 September 2026; previous version code/_prev/80_p2_run_jrp_pre_verifyfix_2026-09-14.py)
  V3 Inner-null count gate. The verifier showed that the reason recorded for the lever p3_inner_null_b50 does not hold: on the
     corrected cost the full schedule fits the 48 h limit, and the lever cuts the A_null_inner bands from 1,000 to 50 bootstrap
     replicates against the reading of D12. The count is for the author, and a real P3 run must not start before the author decides:
     runner.gate_inner_null_count refuses a real run (exit 2) until a plan version records the author's decision
     (inner_null_schedule.author_decision) and the run applies that count. Synthetic runs keep the plan count and record the gate
     state in every meta (inner_null_count_gate).
  V4 P2 tables. latest_table returned None and read_rows [] when the P2 tables were missing (for example --p2-root on a synthetic
     folder that holds tables/ and cache/ side by side, or a mistyped --p2-tables), so the BH classes, the nonstationary sea list
     and the P2 sensitivity rows came out empty while the meta still said sensitivity_rows_complete true. The run is now refused
     (exit 2, P2TablesMissing) when p2_dependence_mouth_v1.csv, p2_dependence_trend_v1.csv or p2_sensitivity_v1.csv is missing from
     the resolved tables folder (check_p2_tables); a synthetic --p2-root resolves to <root>/tables when that subfolder holds the P2
     tables (the side-by-side layout), as it already resolved <root>/cache; and sensitivity_rows_complete is set from the rows
     actually read (P2 rows read and P3 rows written), with the row counts and the source file in the meta. Found while fixing it:
     latest_table sorted the file names as text, so p2_x_v1_r10.csv came before p2_x_v1_r2.csv; it now orders by the revision
     number of p2_config.fresh. And because driver 80 writes p2_sensitivity_v1.csv into the same tables folder (tables/ on a real
     run), a second P3 run would have read that complete table as the P2 rows and repeated the P3 rows; check_p2_tables now takes
     the latest sensitivity table whose meta names driver 79 as its script (the latest file when no meta names a script).

Readiness record v2 (14 September 2026; previous version code/_prev/80_p2_run_jrp_pre_codereadyv2_2026-09-14.py)
  C1 runner.PLAN_PATH names code/p2_compute_plan_g1_v4_2026-09-14.json, which records the author's count of the inner N1 null
     (inner_null_schedule.author_decision, 12 September 2026, B_inner_boot 50). The V3 gate therefore lets a real P3 run start with
     the default --B-inner-boot (50, from the plan) and refuses any other count; the meta records the decision through
     inner_null_schedule and inner_null_count_gate. A different count needs a plan v5 (see the plan v4 writer).
  C2 P3 sensitivity path (--sens). No test, bench or logged run had ever passed --sens, and reading the path found three defects
     against spec 4.5, 4.9 and plan K1: (a) every sensitivity used the tau null of the --config run (S00) aligned to the primary
     mouths, so a configuration with another mouth set (S03, S35 to S39) received the nulls of other mouths by position and a
     configuration with its own P2 tau null (the P2P3 sensitivities of driver 79) did not use it; run_p3 now loads the tau null of
     the configuration itself (load_tau_null: its own file, else the S00 file), aligned by hyriv to the mouths of that
     configuration, and the meta records the file per sensitivity. (b) A material sensitivity was only logged: spec 4.9 reruns it at
     full B; it is now rerun with the bootstrap at B_boot (1,000), sharing the observed fits, the T_AND,null medians and the first
     bootstrap chunk of the screening, which is the rerun item of plan K1 (801 further bootstrap replicates per rerun), with rows
     marked rerun 1; --no-rerun switches the rerun off as in driver 79. (c) The screening bootstrap ran both pairs and T_K in every
     replicate (B_screen 199 is not below B_secondary 199) and the inner N1 null of 99 in its first 50 replicates, while the
     sensitivity rows read only median log A_null of the primary pair and plan K1 charges a screened P3 sensitivity as (Q, TWLd)
     without T_K and without an inner null (compute trial v2, central scenario); on the bench timings that schedule costs about 3 to
     4 times the planned one per sensitivity. p3_boot_schedule now gives the primary run its K1 levers unchanged (B_secondary and
     B_inner_boot) and a screening or rerun bootstrap B_secondary 0 and B_inner_boot 0. The primary run, its tables and its chunk
     hashes are unchanged. VERSION v6.

Gate G2 round (25 September 2026; previous version code/_prev/80_p2_run_jrp_prev_g2planv5.py). No computation changed:
  G2 At gate G2 (chat of 25 September 2026) the author decided GO with the storm-scale wording and the inner-null count 1,000 of
     1,000. runner v7 points runner.PLAN_PATH at code/p2_compute_plan_g1_v5_2026-09-25.json, which records that decision
     (inner_null_schedule: lever p3_inner_null_full, B_inner_boot 1000, author_decision of 2026-09-25); the count 50 of plan v4 was
     not the author's (review/erratum_plan_v4_inner_null_label_2026-09-24.md). This driver reads the count through runner.load_plan
     as before, so --B-inner-boot now defaults to 1000 (min(B_inner_boot, B_boot) replicates carry the inner null, at the headline
     rivers, for the pairs computed in each replicate), and the V3 gate passes a real run with 1000 and refuses 50. Changed here:
     the docstring (inputs, usage, this note), the comment at the inner-null count in Ctx, and the fallback lever name of the meta
     text, which now reads "not named in the plan" instead of the old name p3_inner_null_b50 (never used when the plan names its
     lever, as every plan from v2 does). The real P3 command is code/run_real_p3_2026-09-25.cmd. VERSION v7.

Created 12 September 2026 (P2 code build, drivers).
"""
import os
import sys

sys.dont_write_bytecode = True                                # audit fix: no .pyc inside the workspace
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")         # inherited by the worker processes

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse  # noqa: E402
import glob  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

_CODE = os.path.dirname(os.path.abspath(__file__))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)

import numpy as np  # noqa: E402

import p2_config as C  # noqa: E402
from p2lib import runner as R  # noqa: E402
from p2lib import events as E  # noqa: E402
from p2lib import marginals_copulas as MC  # noqa: E402
from p2lib import jrp as J  # noqa: E402
from p2lib import common_jrp as CJ  # noqa: E402

SCRIPT = "code/80_p2_run_jrp.py"
VERSION = "80_p2_run_jrp v7 (25 September 2026, gate G2: plan v5 through runner v7, inner-null count 1,000 of the author)"
LOGFILE = C.LOGS + "/80_p2_run_jrp.log"
FAMILY_NAME = {v: k for k, v in CJ.FAMILY_CODE.items()}
SEA_ORDER = ("Black Sea", "Aegean", "Mediterranean", "Marmara")


def prefix(cfg):
    return {"config_id": cfg.config_id, "member": cfg.member, "window": cfg.window, "mouth_set": cfg.mouth_set,
            "resampling_unit": cfg.resampling_unit, "station": cfg.station, "level_var": cfg.level_rp}


def mouth_id(S, i):
    mo = S.mouths
    return {"hyriv": int(mo["hyriv"][i]), "river_basin_name": str(mo["river_basin_name"][i]), "sea": str(mo["sea"][i]),
            "block": int(mo["block"][i]), "dam_flag": int(mo["dam_flag"][i]), "dor": float(mo["dor"][i]),
            "upland_km2": float(mo["upland_km2"][i]), "glofas_paired": int(mo["glofas_paired"][i])}


def nanmedian(v):
    v = np.asarray(v, np.float64)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if v.size else np.nan


class P3Res:
    """Observed run, T_AND,null medians, bootstrap replicates and bands of one configuration."""

    def __init__(self, cfg, S, pairs):
        self.cfg, self.S, self.pairs = cfg, S, pairs
        self.obs = None
        self.T_null = None
        self.boot = None
        self.rep = None
        self.head = np.zeros(S.m, bool)
        self.aux_path = None
        self.B = {}
        self.tau_null_path = None


# ------------------------------------------------------------------------------------------------ P2 inputs
class TauNullMissing(RuntimeError):
    """B1: the P2 tau null of the copula admissibility test (spec 4.5) was not found where the P2 run wrote it."""


class P2TablesMissing(RuntimeError):
    """V4: a P2 table that driver 80 reads (BH classes, trend field significance, P2 sensitivity rows) is missing."""


P2_TABLES_REQUIRED = ("p2_dependence_mouth_v1.csv", "p2_dependence_trend_v1.csv", "p2_sensitivity_v1.csv")


def resolve_p2_roots(args, gate, logf):
    """(tables folder, cache folder) of the P2 run that driver 80 reads (B1, 12 September 2026).

    Driver 79 writes its tables and its tau null to two different folders on a real run (tables/ and cache/, both from p2_config)
    and to one run folder on a synthetic run. Until this round both were resolved from a single --p2-root, which on the real
    layout found the tables but not the tau null (tables/cache is not a directory), so the copula admissibility test of spec 4.5
    was silently switched off. The options are now separate:
      --p2-tables  the folder holding p2_dependence_*.csv and p2_sensitivity_v1.csv of the P2 run;
      --p2-cache   the folder holding p2_p3_tau_null_<config>_v1.npz of the same run;
      --p2-root    shorthand: on a real run it means the workspace layout (tables/ for the tables, cache/ for the tau null),
                   whatever it points at; on a synthetic run it means <root>/tables for the tables when that subfolder holds
                   p2_dependence_mouth_v1*.csv (V4, the side-by-side layout), else <root>, and <root>/cache for the tau null when
                   that subfolder exists, else <root> itself.
    An explicit --p2-tables or --p2-cache always wins. The tables folder is checked afterwards by check_p2_tables (V4)."""
    root = (args.p2_root or "").strip()
    tab = os.path.abspath(args.p2_tables) if args.p2_tables else None
    cac = os.path.abspath(args.p2_cache) if args.p2_cache else None
    if gate.real:
        tab = tab or C.TABLES
        cac = cac or C.CACHE
        if root and not args.p2_tables and os.path.abspath(root) != os.path.abspath(C.TABLES):
            logf("--p2-root %s on a real run is read as the workspace layout: P2 tables from %s and the P2 tau null from %s (B1)"
                 % (os.path.abspath(root), C.TABLES, C.CACHE))
    else:
        if tab is None:
            if not root:
                raise TauNullMissing("a synthetic P3 run needs --p2-root (or --p2-tables and --p2-cache) pointing at the P2 run folder")
            sub_t = os.path.join(os.path.abspath(root), "tables")
            has_sub = os.path.isdir(sub_t) and bool(glob.glob(os.path.join(sub_t, "p2_dependence_mouth_v1*.csv")))
            tab = sub_t if has_sub else os.path.abspath(root)
        if cac is None:
            base = os.path.abspath(root or tab)
            sub = os.path.join(base, "cache")
            cac = sub if os.path.isdir(sub) else base
    logf("P2 inputs: tables from %s, tau null from %s" % (tab, cac))
    return tab, cac


def load_tau_null(p2_cache, cfg, S, logf):
    """The N1 null of tau_SH and tau_SQ per pair from the cache of driver 79, aligned to the mouths of this run (design section 9
    item 26); the primary file is used when the configuration has none of its own. B1 (12 September 2026): a missing file is a hard
    error (TauNullMissing, exit 2), because the admissibility test of spec 4.5 decides the candidate family set and its absence used
    to pass unnoticed as tau_tested false."""
    cache = p2_cache
    out = {}
    for cid in (cfg.config_id, "S00"):
        files = sorted(glob.glob(os.path.join(cache, "p2_p3_tau_null_%s_v1*.npz" % cid)))
        if not files:
            continue
        path = files[-1]
        with np.load(path, allow_pickle=False) as z:
            pos = {int(h): k for k, h in enumerate(z["hyriv"])}
            idx = np.array([pos.get(int(h), -1) for h in S.mouths["hyriv"]])
            sample_of = {"SH": "S_H", "SQ": "S_Q"}
            for key in z.files:
                if not key.startswith("tau_S"):
                    continue
                pair = key.split("_", 2)[2]
                arr = np.asarray(z[key], np.float64)
                take = np.full((S.m, arr.shape[1]), np.nan)
                ok = idx >= 0
                take[ok] = arr[idx[ok]]
                out.setdefault(pair, {})[sample_of[key.split("_")[1]]] = take
        logf("tau null for the copula admissibility read from %s (%d pairs)" % (path, len(out)))
        return out, path
    msg = ("no P2 tau null p2_p3_tau_null_%s_v1*.npz or p2_p3_tau_null_S00_v1*.npz in %s: the copula admissibility test of spec 4.5 "
           "cannot run, so the P3 run is refused (B1). Run driver 79 first, or point --p2-cache at the folder where it wrote the "
           "file (a real P2 run writes it to %s)" % (cfg.config_id, cache, C.CACHE))
    logf("refused: %s" % msg)
    raise TauNullMissing(msg)


def check_p2_tables(p2_tables, logf):
    """V4 (14 September 2026): the latest file of each P2 table that driver 80 reads (P2_TABLES_REQUIRED) in the resolved tables
    folder; raises P2TablesMissing naming the missing tables and the folder, because without them the BH classes of REFRAME, the
    nonstationary sea list of 4.7 and the P2 rows of the sensitivity table would come out empty without a trace. Returns
    {table name: path}."""
    found, missing = {}, []
    for name in P2_TABLES_REQUIRED:
        path = latest_table(p2_tables, name) if p2_tables and os.path.isdir(p2_tables) else None
        if path and name == "p2_sensitivity_v1.csv":
            versions = table_versions(p2_tables, name)
            by79 = [f for f in versions if written_by_driver_79(f) is True]
            named = [f for f in versions if written_by_driver_79(f) is not None]
            path = by79[-1] if by79 else (None if named else path)
        if path is None:
            missing.append(name)
        else:
            found[name] = path
    if missing:
        msg = ("P2 tables missing in %s: %s. Driver 80 reads the BH classes, the trend field significance and the P2 sensitivity rows "
               "from them, so the P3 run is refused (V4). Point --p2-tables at the folder where driver 79 wrote its tables (a real P2 "
               "run writes them to %s; a synthetic run to its --out-root)" % (p2_tables, ", ".join(missing), C.TABLES))
        logf("refused: %s" % msg)
        raise P2TablesMissing(msg)
    logf("P2 tables read: %s" % "; ".join("%s" % os.path.basename(v) for v in found.values()))
    return found


def read_rows(path):
    if not path or not os.path.exists(path):
        return []
    import csv
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _revision(path, name):
    """Revision number of a p2_config.fresh name: 1 for <stem>_v1.csv, N for <stem>_v1_rN.csv, None for any other file."""
    base = os.path.basename(path)
    stem = name[:-len("_v1.csv")]
    if base == name:
        return 1
    m = re.fullmatch(re.escape(stem) + r"_v1_r(\d+)\.csv", base)
    return int(m.group(1)) if m else None


def table_versions(p2_root, name):
    """The files of a table in revision order (V4: numeric, so _r10 follows _r9)."""
    files = [f for f in glob.glob(os.path.join(p2_root, name.replace("_v1.csv", "_v1*.csv"))) if _revision(f, name) is not None]
    return sorted(files, key=lambda f: _revision(f, name))


def latest_table(p2_root, name):
    files = table_versions(p2_root, name)
    return files[-1] if files else None


def written_by_driver_79(csv_path):
    """True when the _meta.json beside a table names driver 79 as its script, False when it names another script, None without a
    readable meta."""
    meta = csv_path[:-4] + "_meta.json"
    try:
        with open(meta, encoding="utf-8") as f:
            script = str(json.load(f).get("script", ""))
    except (OSError, ValueError):
        return None
    return script.replace("\\", "/").endswith("79_p2_run_dependence.py") if script else None


# ------------------------------------------------------------------------------------------------ observed run and bootstrap
def observed_run(ctx, cfg, S, pairs, tau_null, mouths=None):
    tk = R.make_p3_toolkit(cfg, observed=True, multiplier=True, M_mult=ctx.M_mult)
    sv = CJ.SeriesView(Q=S.Q, H={p: S.H[p.split("_", 1)[1]] for p in pairs}, cal=S.cal, month=S.cal.month)
    depth = J.depth_for(0, ctx.B_sec, headline=None, inner=False)
    return J.jrp_replicate(sv, cfg, tau_null or None, None, R.obs_rng_callable(ctx.seed_cint), toolkit=tk, levels_obs=None, depth=depth,
                           mouths=mouths, keep_objects=True, quiet=True), tk


def headline_mask(res, S, cfg):
    """The headline rivers of design section 9 item 32 from the observed run (S_H of the primary pair at the 1-year pair)."""
    obs = res.obs
    gof_p = np.array([CJ._float_or_nan(obs["gof_p"][i, 0, 0]) for i in range(S.m)])
    rej = MC.gof_filter(gof_p, 0.05)
    rows = []
    for i in range(S.m):
        rows.append({"hyriv": int(S.mouths["hyriv"][i]), "sea": str(S.mouths["sea"][i]), "upland_km2": float(S.mouths["upland_km2"][i]),
                     "admissible": obs["admissible"][i, 0, 0], "extrapolation_flag": obs["extrapolation_flag"][i, 0, 2, 0],
                     "gof_flag": bool(rej[i]), "n_SH": 0 if not np.isfinite(obs["n_sample"][i, 0, 0]) else int(obs["n_sample"][i, 0, 0]),
                     "n_SQ": 0 if not np.isfinite(obs["n_sample"][i, 0, 1]) else int(obs["n_sample"][i, 0, 1]),
                     "set_a": int(S.mouths["set_a"][i])})
    hy = J.headline_rivers(rows, n_per_sea=2)
    mask = np.isin(S.mouths["hyriv"], np.array(hy, np.int64))
    return mask, hy, rej


def write_aux(ctx, res, S, pairs, tau_null, with_tnull):
    d = {"headline": res.head}
    for p in pairs:
        if p in tau_null:
            d["tau_SH_%s" % p] = tau_null[p].get("S_H", np.full((S.m, 1), np.nan))
            d["tau_SQ_%s" % p] = tau_null[p].get("S_Q", np.full((S.m, 1), np.nan))
        pi = res.obs["pairs"].index(p) if p in res.obs["pairs"] else None
        if pi is None:
            continue
        d["marg_%s" % p] = np.column_stack([res.obs[k][:, pi] for k in ("uQ", "sigma_Q", "xi_Q", "lambda_Q", "uH", "sigma_H", "xi_H",
                                                                        "lambda_H")])
        for lev, arr in res.obs["levels_qh"][p].items():
            d["levels_%s_%s" % (p, lev)] = arr
        if with_tnull and res.T_null is not None and p in res.T_null:
            for lev, arr in res.T_null[p].items():
                d["Tnull_%s_%s" % (p, lev)] = arr
    path = C.fresh(os.path.join(ctx.cache, "p2_jrp_aux_%s_v1.npz" % res.cfg.config_id))
    np.savez_compressed(path, **d)
    return path


def p3_boot_schedule(ctx, role):
    """C2 (14 September 2026): replicate counts of one P3 engine run by role. primary: B_boot, B_tnull, the levers p3_tk_b199 and
    p3_qs_b199 (B_secondary) and the inner N1 null of plan K1 (B_inner_boot, the author's count). sens (screening of a sensitivity,
    spec 4.8): B_screen bootstrap replicates with the primary pair only, no T_K and no inner null, and half the T_AND,null count, the
    schedule plan K1 charges (compute trial v2, central scenario), because the sensitivity rows read only median log A_null of the
    primary pair. rerun (spec 4.9): the same schedule with B_boot bootstrap replicates, so the observed fits, the T_AND,null chunks and
    the first bootstrap chunk of the screening are shared (the same spec hashes) and 801 further replicates are computed."""
    if role == "primary":
        return {"B_boot": ctx.B_boot, "B_tnull": ctx.B_tnull, "B_secondary": ctx.B_sec, "B_inner_boot": min(ctx.B_inner_boot, ctx.B_boot)}
    if role not in ("sens", "rerun"):
        raise ValueError("unknown P3 role %r" % (role,))
    return {"B_boot": ctx.B_boot if role == "rerun" else ctx.B_screen, "B_tnull": max(1, ctx.B_tnull // 2), "B_secondary": 0,
            "B_inner_boot": 0}


def run_p3(ctx, cfg, role, tau_null_all, p2_bh):
    """Observed fit, the T_AND,null medians and the water-year bootstrap of one P3 configuration. C2: tau_null_all None loads the
    tau null of this configuration (its own file of driver 79, else the S00 file) aligned by hyriv to its own mouths, and the
    bootstrap follows p3_boot_schedule(ctx, role)."""
    S = R.load_series(ctx.args.series, cfg, "P3")
    pairs = R.p3_pairs(cfg)
    pairs = [p for p in pairs if p.split("_", 1)[1] in S.H]
    tau_path = None
    if tau_null_all is None:
        tau_null_all, tau_path = load_tau_null(ctx.p2_cache, cfg, S, ctx.log)
    tau_null = {p: tau_null_all.get(p, {}) for p in pairs if p in tau_null_all}
    sched = p3_boot_schedule(ctx, role)
    res = P3Res(cfg, S, pairs)
    res.tau_null_path = tau_path
    mouths = None
    if ctx.g2 == "REFRAME":
        keep = np.isin(S.mouths["hyriv"], np.array(sorted(p2_bh), np.int64))
        mouths = np.flatnonzero(keep)
        ctx.log("G2 REFRAME: the copula work is restricted to %d Benjamini-Hochberg significant mouths and the headline rivers" % keep.sum())
    t0 = time.time()
    res.obs, tk_obs = observed_run(ctx, cfg, S, pairs, tau_null, mouths)
    ctx.timing["observed_%s_s" % cfg.config_id] = time.time() - t0
    res.head, res.head_hyriv, res.gof_reject = headline_mask(res, S, cfg)
    if res.head.any():
        obs_h, _ = observed_run(ctx, cfg, S, pairs, tau_null, np.flatnonzero(res.head))
        hd = J.depth_for(0, ctx.B_sec, headline=res.head)
        obs_h2 = J.jrp_replicate(CJ.SeriesView(Q=S.Q, H={p: S.H[p.split("_", 1)[1]] for p in pairs}, cal=S.cal, month=S.cal.month), cfg,
                                 tau_null or None, None, R.obs_rng_callable(ctx.seed_cint), toolkit=tk_obs, levels_obs=None, depth=hd,
                                 mouths=np.flatnonzero(res.head), keep_objects=True, quiet=True)
        for k, v in obs_h2.items():
            if isinstance(v, np.ndarray) and v.shape[0] == S.m:
                res.obs[k][res.head] = v[res.head]
            elif k == "objects":
                res.obs["objects"].update(v)
            elif k == "levels_qh":
                for p in v:
                    for lev, arr in v[p].items():
                        res.obs["levels_qh"].setdefault(p, {}).setdefault(lev, np.full((S.m, 2), np.nan))[res.head] = arr[res.head]
    res.aux_path = write_aux(ctx, res, S, pairs, tau_null, with_tnull=False)
    # T_AND,null medians (spec 4.6): one engine task per mouth
    B_tnull = sched["B_tnull"]
    A = ctx.engine("p3_tnull", "N1", S, cfg, S.m, "TNULL%d" % B_tnull, pairs=pairs, B_secondary=ctx.B_sec, B_tnull=B_tnull,
                   aux_path=res.aux_path, aux_sha256=R.file_record(res.aux_path)["sha256"], chunk=max(1, min(ctx.args.chunk, 5)))
    nl = len(J.LEVELS)
    res.T_null = {}
    for po, p in enumerate(pairs):
        res.T_null[p] = {}
        for li, lev in enumerate(J.LEVELS):
            res.T_null[p][lev] = A[:, 0, po * nl * 3 + li * 3: po * nl * 3 + li * 3 + 3]
    J.apply_null_reference(res.obs, res.T_null)
    res.aux_path = write_aux(ctx, res, S, pairs, tau_null, with_tnull=True)
    B_boot = sched["B_boot"]
    res.boot = ctx.engine("p3_boot", "BOOT", S, cfg, B_boot, "BOOT", pairs=pairs, B_secondary=sched["B_secondary"],
                          B_inner_boot=sched["B_inner_boot"], aux_path=res.aux_path,
                          aux_sha256=R.file_record(res.aux_path)["sha256"], chunk=ctx.args.chunk)
    res.rep = R.unpack_p3(res.boot, pairs)
    res.B = {"BOOT": B_boot, "TNULL": B_tnull, "B_secondary": sched["B_secondary"], "B_inner_boot": sched["B_inner_boot"], "role": role}
    return res


# ------------------------------------------------------------------------------------------------ tables
def score_test_columns(obj):
    """The score-test check of spec 4.1 and 4.4 beside the cross-validation threshold choice (Northrop and Coleman 2014), read from
    the observed marginal models of one mouth and pair (audit fix A12; marginals_copulas.marginal_model returns it in
    MarginalModel.score_test and driver v1 discarded it). Per variable: the score-test p at the selected candidate, the candidate
    probability of the lowest candidate not rejected at 0.05, and whether that candidate agrees with the cross-validation choice.
    The score test is never the selector."""
    out = {}
    for lab, key in (("Q", "mQ"), ("H", "mH")):
        mm = (obj or {}).get(key)
        st = getattr(mm, "score_test", None) or {}
        pv = st.get("p_values")
        k = getattr(getattr(mm, "threshold", None), "index", None)
        psel = np.nan
        if pv is not None and k is not None and 0 <= int(k) < len(pv):
            psel = float(pv[int(k)])
        ag = st.get("agrees_cv")
        out["score_test_p_selected_%s" % lab] = psel
        out["score_test_lowest_not_rejected_p_%s" % lab] = float(st.get("lowest_not_rejected_p", np.nan))
        out["score_test_agrees_cv_%s" % lab] = "" if ag is None else int(bool(ag))
    return out


def jrp_rows(res, bands):
    cfg, S, obs = res.cfg, res.S, res.obs
    rows = []
    for i in range(S.m):
        for po, pair in enumerate(res.pairs):
            for j, sample in enumerate(J.SAMPLES):
                for li, lev in enumerate(J.LEVELS):
                    if lev in J.HEADLINE_ONLY and not res.head[i]:
                        continue
                    r = prefix(cfg) | mouth_id(S, i) | {"pair": pair, "sample": sample, "level": lev}
                    for k in ("uQ_p", "uQ", "sigma_Q", "xi_Q", "lambda_Q", "uH_p", "uH", "sigma_H", "xi_H", "lambda_H"):
                        r[k] = float(obs[k][i, po])
                    if j < 2:
                        for k, key in (("n_sample", "n_sample"), ("lambda_s", "lambda_s"), ("theta", "theta"), ("theta2", "theta2"),
                                       ("tau_sample", "tau_sample")):
                            r[k] = float(obs[key][i, po, j])
                        fam = obs["family"][i, po, j]
                        r["family"] = FAMILY_NAME.get(int(fam), "none") if np.isfinite(fam) else "none"
                        fa = obs["family_alt"][i, po, j]
                        r["family_alt"] = FAMILY_NAME.get(int(fa), "none") if np.isfinite(fa) else "none"
                    for k in ("T_AND", "T_AND_alt", "T_OR", "T_K", "AEP", "P_L30", "T_H", "T_Q", "T_AND_ind", "T_AND_season", "T_AND_null",
                              "A_null", "A_season", "A_ind", "q_level", "h_level", "n_and_events", "NJ_rate_empirical",
                              "extrapolation_flag"):
                        r[k] = float(obs[k][i, po, j, li])
                    for k in ("T_AND", "T_OR", "T_K", "A_null", "A_season", "A_ind"):
                        b = bands[pair][k]
                        r[k + "_lo"], r[k + "_hi"] = float(b["lo"][i, j, li]), float(b["hi"][i, j, li])
                    if "A_null_inner" in bands[pair]:
                        bi = bands[pair]["A_null_inner"]
                        r["A_null_inner_lo"], r["A_null_inner_hi"] = float(bi["lo"][i, j, li]), float(bi["hi"][i, j, li])
                    r["gev_flag_Q"] = res.gev.get((i, pair, "Q"), np.nan)
                    r["gev_flag_H"] = res.gev.get((i, pair, "H"), np.nan)
                    r.update(score_test_columns(res.obs.get("objects", {}).get((i, pair))))
                    r["gof_flag"] = int(bool(res.gof_reject[i]))
                    r["headline"] = int(bool(res.head[i]))
                    r["B_boot"], r["B_tk"], r["B_null_median"] = res.B["BOOT"], min(res.B["B_secondary"], res.B["BOOT"]), res.B["TNULL"]
                    r["theta_lo"] = bands[pair].get("theta", {}).get("lo", np.full((S.m, 2), np.nan))[i, j] if j < 2 else np.nan
                    r["theta_hi"] = bands[pair].get("theta", {}).get("hi", np.full((S.m, 2), np.nan))[i, j] if j < 2 else np.nan
                    r["family_boot_share"] = res.family_share[pair][i, j] if j < 2 else np.nan
                    rows.append(r)
    return rows


def copula_rows(res, ctx):
    cfg, S, obs = res.cfg, res.S, res.obs
    rows = []
    pmult = {}
    for po, pair in enumerate(res.pairs):
        for j, s in enumerate(("S_H", "S_Q")):
            pmult[(pair, s)] = np.array([CJ._float_or_nan(obs["gof_p"][i, po, j]) for i in range(S.m)])
    for po, pair in enumerate(res.pairs):
        for j, s in enumerate(("S_H", "S_Q")):
            rej = MC.gof_filter(pmult[(pair, s)], 0.05)
            for i in range(S.m):
                obj = obs.get("objects", {}).get((i, pair))
                pf = obj["fits"].get(s) if obj else None
                r = prefix(cfg) | mouth_id(S, i) | {"pair": pair, "sample": s, "n": float(obs["n_sample"][i, po, j]),
                                                    "tau": float(obs["tau_sample"][i, po, j]),
                                                    "admissible": float(obs["admissible"][i, po, j]),
                                                    "delta_aic": float(obs["delta_aic"][i, po, j]),
                                                    "cvm_p_mult": float(obs["gof_p"][i, po, j]), "cvm_bh_reject": int(bool(rej[i]))}
                fam = obs["family"][i, po, j]
                r["selected"] = FAMILY_NAME.get(int(fam), "none") if np.isfinite(fam) else "none"
                fa = obs["family_alt"][i, po, j]
                r["alternative"] = FAMILY_NAME.get(int(fa), "none") if np.isfinite(fa) else "none"
                if pf is not None and getattr(pf, "fitted", False):
                    r["tau_N1_p"] = pf.tau_p
                    t = pf.tail or {}
                    r.update({"eta": t.get("eta"), "eta_lo": t.get("eta_lo"), "eta_hi": t.get("eta_hi"), "eta_n_exc": t.get("n_exc"),
                              "chi_080": t.get("chi_080"), "chi_090": t.get("chi_090"), "chi_090_lo": t.get("chi_090_lo"),
                              "chibar_080": t.get("chibar_080"), "chibar_090": t.get("chibar_090"),
                              "tail_class": "tail dependent admitted" if t.get("admit_tail_dependent") else "tail independent",
                              "tail_rule": t.get("admission_rule")})
                    if pf.selection is not None:
                        for f, a in pf.selection.aic.items():
                            r["aic_%s" % f] = a
                    if pf.cvm and "selected" in pf.cvm:
                        r["cvm_Sn"] = pf.cvm["selected"]["Sn"]
                    if res.head[i] and pf.selection is not None and pf.selection.family != "independence":
                        g = R.rng_for(R.MASTER_SEED, R.PHASE["P3"], ctx.seed_cint, R.KIND["CVM"], i, 10 * po + j)
                        r["cvm_p_param"] = MC.cvm_parametric(pf.U, pf.selection.family, pf.selection.theta, ctx.B_pcvm, g)
                    if res.head[i] and s == "S_H" and pf.U is not None and pf.U.shape[0] >= J.MIN_SAMPLE:
                        try:
                            ht = MC.heffernan_tawn_fit(pf.U, q=0.90)
                            r["ht_alpha"], r["ht_beta"] = ht.alpha, ht.beta
                            q1, h1 = res.obs["levels_qh"][pair]["1yr"][i]
                            uq, uh = float(pf.F_Q(q1)), float(pf.F_H(h1))
                            g = R.rng_for(R.MASTER_SEED, R.PHASE["P3"], ctx.seed_cint, R.KIND["CVM"], i, 100 + 10 * po + j)
                            p_ht = MC.ht_joint_survival(ht, pf.U, uq, uh, 20000, g)
                            lam = float(obs["lambda_s"][i, po, j])
                            r["ht_T_AND_1yr"] = J.t_and(lam, p_ht)
                        except Exception as exc:  # a fit that does not converge is reported, not fatal
                            r["ht_note"] = "Heffernan and Tawn fit not available: %s" % type(exc).__name__
                rows.append(r)
    return rows


def nonstationary_rows(res, ctx, applicable_seas):
    cfg, S = res.cfg, res.S
    rows = []
    for i in range(S.m):
        sea = str(S.mouths["sea"][i])
        applied = sea in applicable_seas
        for var, x in (("Q", S.Q[:, i]), (cfg.rp_var, S.H[cfg.rp_var][:, i])):
            r = prefix(cfg) | mouth_id(S, i) | {"variable": var, "applied": int(applied)}
            if applied:
                g = R.rng_for(R.MASTER_SEED, R.PHASE["P3"], ctx.seed_cint, R.KIND["PERM"], i, 0 if var == "Q" else 1)
                out = J.nonstationary_pot(x, S.cal.years[S.cal.yi].astype(float), cfg.p, g, r_runs=int(cfg.r_H), qr_method="profile")
                r.update({"threshold_slope_per_decade": out.get("threshold_slope_per_decade"), "xi": out.get("xi"),
                          "scale_slope_per_decade": out.get("scale_slope_per_decade"), "lr_stat": out.get("lr_stat"),
                          "lr_p": out.get("lr_p"), "reason": out.get("reason", ""),
                          "qr_method": out.get("qr_method", "profile")})       # audit fix A14: the solver is recorded per row
            else:
                r["reason"] = "the joint-count trend is not field-significant and member-consistent in this sea (spec 4.7)"
                r["qr_method"] = ""
            rows.append(r)
    return rows


def median_logA(res, pair, sample_i, level_i, mask):
    """Median log A_null over the unflagged mouths of a scope, and the same per bootstrap replicate (the sea summary of 4.8)."""
    obs = res.obs
    po = res.pairs.index(pair)
    flag = obs["extrapolation_flag"][:, po, sample_i, level_i]
    use = mask & (flag == 0) & np.isfinite(obs["A_null"][:, po, sample_i, level_i]) & (obs["A_null"][:, po, sample_i, level_i] > 0)
    if not use.any():
        return np.nan, np.array([])
    val = float(np.exp(np.median(np.log(obs["A_null"][use, po, sample_i, level_i]))))
    rep = res.rep[pair]["A_null"][:, :, sample_i, level_i]
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        bs = np.array([np.exp(np.nanmedian(np.log(np.where(rep[b, use] > 0, rep[b, use], np.nan)))) for b in range(rep.shape[0])])
    return val, bs


def sens_rows_from(res_p, res_s, factor, level, cfg_label, B_used, rerun=False, pair_p=None, pair_s=None, lev_p=0, lev_s=0, sample=2):
    rows, verdicts = [], []
    pair_p = pair_p or res_p.pairs[0]
    pair_s = pair_s or res_s.pairs[0]
    for scope in ("national",) + SEA_ORDER:
        mask_p = np.ones(res_p.S.m, bool) if scope == "national" else (res_p.S.mouths["sea"] == scope)
        mask_s = np.ones(res_s.S.m, bool) if scope == "national" else (res_s.S.mouths["sea"] == scope)
        if mask_p.sum() == 0 or mask_s.sum() == 0:
            continue
        vp, bp = median_logA(res_p, pair_p, sample, lev_p, mask_p)
        vs, bs = median_logA(res_s, pair_s, sample, lev_s, mask_s)
        if not (np.isfinite(vp) and np.isfinite(vs)) or bp.size == 0 or bs.size == 0:
            continue
        paired = res_s.cfg.window == res_p.cfg.window and res_s.cfg.resampling_unit == res_p.cfg.resampling_unit
        v = R.sensitivity_verdict("ratio", vp, vs, bp, bs, paired)
        v.update({"statistic": "median_A_null", "scope": scope})
        verdicts.append(v)
        rows.append(prefix(res_s.cfg) | {"config_id": cfg_label, "factor": factor, "level": level, "statistic": "median_A_null",
                                         "scope": scope, "primary": vp, "sensitivity": vs, "diff": v.get("diff"), "diff_lo": v.get("lo"),
                                         "diff_hi": v.get("hi"), "diff_scale": "log ratio", "rule": v["rule"],
                                         "material": int(bool(v["material"])), "B_used": B_used, "rerun": int(rerun),
                                         "paired": int(paired), "B_common": v.get("B_common", "")})
    return rows, verdicts


# ------------------------------------------------------------------------------------------------ context
class Ctx:
    def __init__(self, args, gate, k1, logf):
        self.args, self.gate, self.k1, self.log = args, gate, k1, logf
        self.cache = C.CACHE if gate.real else os.path.join(gate.out_root, "cache")
        os.makedirs(self.cache, exist_ok=True)
        self.B_boot = int(args.B_boot or k1["B_boot"])
        self.B_tnull = int(args.B_tnull or k1["B_tnull"])
        self.B_sec = int(args.B_secondary or k1["B_secondary"])
        self.B_screen = int(args.B_screen or k1["B_screen"])
        self.B_pcvm = int(args.B_pcvm or k1["B_pcvm"])
        # B3: the inner N1 null runs in the first B_inner_boot bootstrap replicates, the plan K1 lever p3_inner_null_b50, not in
        # every replicate; R4 (14 September 2026): the corrected cost of the full schedule fits the 48 h limit (plan v3), the count
        # is for the author; C1: plan v4 records the author's count (50, 12 September 2026); G2 (25 September 2026): that count was
        # not the author's; plan v5 records the author's count of gate G2, 1000 of 1000 (lever p3_inner_null_full), the default here
        self.B_inner_boot = int(k1["B_inner_boot"] if args.B_inner_boot is None else args.B_inner_boot)
        self.M_mult = int(k1["M_mult"])
        self.workers = int(args.workers or k1["workers"])
        self.budget = {"remaining": int(args.stop_after_chunks)} if args.stop_after_chunks is not None else None
        self.seed_cint = R.PRIMARY.config_int
        self.pool = None
        self.engine_info = {}
        self.timing = {}
        self.run_hashes = set()
        self.g2 = gate.g2_decision
        self.p2_cache = None                 # C2: set in main after resolve_p2_roots (the tau null of each sensitivity)
        self.sens_records = {}               # C2: schedule, tau null file, trigger and rerun per P3 sensitivity
        self.k1_as_plan = (self.B_boot == k1["B_boot"] and self.B_tnull == k1["B_tnull"] and self.B_sec == k1["B_secondary"] and
                           self.B_pcvm == k1["B_pcvm"] and self.workers == k1["workers"] and
                           self.B_inner_boot == int(k1["B_inner_boot"]))

    def engine(self, task, kind, S, cfg, B, label, chunk=None, **extra):
        spec = R.make_spec(task, kind, S, cfg, self.gate, "P3", self.seed_cint, chunk=chunk or self.args.chunk, label=label, **extra)
        resume = bool(self.args.resume) or spec["spec_hash"] in self.run_hashes
        A, info = R.run_replicates(self.pool, spec, B, self.cache, resume=resume, budget=self.budget, logf=self.log)
        self.run_hashes.add(spec["spec_hash"])
        secs = np.asarray(info["seconds_per_replicate"], np.float64)
        dep = np.asarray(info["depth"], np.int64)
        self.engine_info["%s_%s_B%d" % (cfg.config_id, label, B)] = {
            "task": task, "kind": kind, "B": B, "chunks": info["chunks"], "reused": info["reused"], "computed": info["computed"],
            "wall_s": info["wall_s"], "spec_hash": info["spec_hash"], "n_mouths": S.m, "n_days": S.nd,
            "mean_s_depth1": float(secs[dep == 1].mean()) if secs.size and (dep == 1).any() else None,
            "mean_s_depth0": float(secs[dep == 0].mean()) if secs.size and (dep == 0).any() else None, "n_timed": int(secs.size)}
        return A


def parse(argv):
    ap = argparse.ArgumentParser(description="P3 joint return period driver (spec 4.4 to 4.6; D9 and G2 gates)")
    ap.add_argument("--series", required=True)
    ap.add_argument("--p2-root", default=None, help="shorthand for the P2 run folder (B1): the workspace layout on a real run")
    ap.add_argument("--p2-tables", default=None, help="folder with the P2 tables (default tables/ on a real run)")
    ap.add_argument("--p2-cache", default=None, help="folder with p2_p3_tau_null_<config>_v1.npz (default cache/ on a real run)")
    ap.add_argument("--config", default="S00")
    for name in ("--B-boot", "--B-tnull", "--B-secondary", "--B-screen", "--B-pcvm", "--B-inner-boot", "--workers"):
        ap.add_argument(name, type=int, default=None)
    ap.add_argument("--chunk", type=int, default=100)
    ap.add_argument("--sens", default="")
    ap.add_argument("--no-rerun", action="store_true", help="C2: screen the --sens configurations without the spec 4.9 rerun at full B")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--stop-after-chunks", type=int, default=None)
    ap.add_argument("--trial", action="store_true")
    ap.add_argument("--paper1-submitted", default=None)
    ap.add_argument("--g2-decision", default=None)
    ap.add_argument("--out-root", default=None)
    ap.add_argument("--task", default="P3 joint return period run (spec 4.4 to 4.6, 4.7 model-based, 4.8)")
    return ap.parse_args(argv)


def main(argv=None):
    t_start = time.time()
    args = parse(sys.argv[1:] if argv is None else argv)
    logf = C.logger(LOGFILE)
    logf("=== %s start: series %s, configuration %s, P2 root %s, P2 tables %s, P2 cache %s"
         % (VERSION, os.path.abspath(args.series), args.config, args.p2_root, args.p2_tables, args.p2_cache))
    try:
        gate = R.gate_real_data(args.series, args.paper1_submitted, args.out_root, SCRIPT, logf)
        gate.g2_decision = R.gate_g2(gate.real, args.g2_decision)
    except R.GateError as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    k1 = R.load_plan()
    ctx = Ctx(args, gate, k1, logf)
    try:
        inner_gate = R.gate_inner_null_count(gate, k1, ctx.B_inner_boot, logf)       # V3: no real P3 run before the author decides
    except R.InnerNullCountAwaitingAuthor as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    cfg = R.config_by_id(args.config)
    if cfg.phase not in ("P3", "P2P3"):
        logf("configuration %s (phase %s) is not a P3 run" % (cfg.config_id, cfg.phase))
        return 2
    S0 = R.load_series(args.series, cfg, "P3")
    try:
        p2_tables, p2_cache = resolve_p2_roots(args, gate, logf)
        p2_files = check_p2_tables(p2_tables, logf)
        tau_null_all, tau_path = load_tau_null(p2_cache, cfg, S0, logf)
        ctx.p2_cache = p2_cache
    except (TauNullMissing, P2TablesMissing) as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    mouth_tab = read_rows(p2_files["p2_dependence_mouth_v1.csv"])
    p2_bh = {int(r["hyriv"]) for r in mouth_tab if r.get("config_id") == "S00" and str(r.get("N1_bh")) == "1"}
    trend_tab = read_rows(p2_files["p2_dependence_trend_v1.csv"])
    applicable = set()
    for r in trend_tab:
        if r.get("row_type") == "sea" and r.get("sea") not in (None, "", "national"):
            try:
                if float(r.get("p_field_count", "nan")) < 0.05 and str(r.get("trend_reportable")) == "1":
                    applicable.add(r["sea"])
            except (TypeError, ValueError):
                pass
    tables = {n: [] for n in ("p2_jrp_v1.csv", "p2_jrp_copula_v1.csv", "p2_jrp_nonstationary_v1.csv", "p2_sensitivity_v1.csv")}
    sens_ids = [s.strip() for s in args.sens.split(",") if s.strip()]
    cfgs_run = [cfg]
    gev_rate = {}
    try:
        with R.EnginePool(ctx.workers) as pool:
            ctx.pool = pool
            res = run_p3(ctx, cfg, "primary", tau_null_all, p2_bh)
            # bands, family shares and the GEV check
            bands, fam_share = {}, {}
            for pair in res.pairs:
                b = {}
                for k in ("T_AND", "T_OR", "T_K", "A_null", "A_season", "A_ind"):
                    b[k] = J.jrp_bands(res.rep[pair][k])
                if "A_null_inner" in res.rep[pair]:
                    b["A_null_inner"] = J.jrp_bands(res.rep[pair]["A_null_inner"])
                th = res.rep[pair]["theta"]
                fam_b = res.rep[pair]["family"]
                obs_fam = res.obs["family"][:, res.pairs.index(pair)]
                same = np.isfinite(fam_b) & (fam_b == obs_fam[None, :, :])
                b["theta"] = J.jrp_bands(np.where(same, th, np.nan), log_scale=False)
                fam_share[pair] = np.nanmean(same.astype(float), axis=0)
                bands[pair] = b
            res.family_share = fam_share
            res.gev = {}
            for i in range(res.S.m):
                for pair in res.pairs:
                    obj = res.obs.get("objects", {}).get((i, pair))
                    if not obj:
                        continue
                    for lab, x, mm in (("Q", res.S.Q[:, i], obj["mQ"]), ("H", res.S.H[pair.split("_", 1)[1]][:, i], obj["mH"])):
                        amax = np.array([np.nanmax(x[res.S.cal.start[y]:res.S.cal.start[y] + res.S.cal.length[y]]) for y in range(res.S.ny)])
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore")
                            chk = MC.gev_check(amax[np.isfinite(amax)], mm)
                        res.gev[(i, pair, lab)] = int(bool(chk["flagged"]))
            # GEV flag rate of spec 4.4 (audit fix A13): the share of flagged mouths per variable, with the number of comparable
            # mouths; the primary pair carries the headline rate and every pair is reported beside it
            for lab in ("Q", "H"):
                for pr in res.pairs:
                    vals = [v for (mi, pp, ll), v in res.gev.items() if ll == lab and pp == pr]
                    key = "%s_%s" % (lab, pr)
                    gev_rate[key] = {"flag_rate": float(np.mean(vals)) if vals else np.nan, "n_comparable": len(vals),
                                     "variable": lab, "pair": pr, "primary_pair": pr == res.pairs[0]}
            ctx.log("GEV check (spec 4.4): " + "; ".join("%s flag rate %.3f of %d mouths" % (k, v["flag_rate"], v["n_comparable"])
                                                         for k, v in gev_rate.items()))
            tables["p2_jrp_v1.csv"] += jrp_rows(res, bands)
            tables["p2_jrp_copula_v1.csv"] += copula_rows(res, ctx)
            tables["p2_jrp_nonstationary_v1.csv"] += nonstationary_rows(res, ctx, applicable)
            # isolines at the headline rivers (Figure 7; not a table)
            iso = {}
            for i in np.flatnonzero(res.head):
                obj = res.obs.get("objects", {}).get((int(i), res.pairs[0]))
                pf = obj["fits"].get("S_H") if obj else None
                if pf is None or not getattr(pf, "fitted", False) or pf.selection is None:
                    continue
                lam = float(res.obs["lambda_s"][i, 0, 0])
                try:
                    cur = J.isolines(pf, None, T_list=(10, 50), n=100, record_years=cfg.window, lam=lam)
                except Exception as exc:
                    ctx.log("isolines at mouth %d not available: %s" % (int(res.S.mouths["hyriv"][i]), type(exc).__name__))
                    continue
                for T, d in cur.items():
                    iso["h%d_T%d_q" % (int(res.S.mouths["hyriv"][i]), int(T))] = d["q"]
                    iso["h%d_T%d_h" % (int(res.S.mouths["hyriv"][i]), int(T))] = d["h"]
            if iso:
                ipath = C.fresh(os.path.join(ctx.cache, "p2_jrp_isolines_%s_v1.npz" % cfg.config_id))
                np.savez_compressed(ipath, **iso)
                ctx.log("isolines written: %s" % ipath)
            # derived P3 sensitivities (the (Q, S) pair at B = 199, the 2-year and 10-year amplification pairs)
            for cid, factor, level, kw in (("S32", "copula", "(Q, S) pair", dict(pair_s=res.pairs[1] if len(res.pairs) > 1 else None)),
                                           ("S33", "amplification pair", "2-year", dict(lev_s=1)),
                                           ("S34", "amplification pair", "10-year (illustrative)", dict(lev_s=4))):
                if cid == "S32" and len(res.pairs) < 2:
                    continue
                rows, _ = sens_rows_from(res, res, factor, level, cid, min(ctx.B_sec, res.B["BOOT"]), **kw)
                tables["p2_sensitivity_v1.csv"] += rows
            for cid in sens_ids:
                scfg = R.config_by_id(cid)
                if scfg.phase not in ("P3", "P2P3"):
                    ctx.log("sensitivity %s is not a P3 configuration; skipped by driver 80" % cid)
                    continue
                ok, reason = R.switch_available(scfg)
                if not ok:
                    ctx.log("sensitivity %s skipped: %s" % (cid, reason))
                    tables["p2_sensitivity_v1.csv"].append(prefix(scfg) | {"factor": scfg.factor, "level": scfg.level,
                                                                           "statistic": "median_A_null", "scope": "all", "rule": reason})
                    continue
                sres = run_p3(ctx, scfg, "sens", None, p2_bh)              # C2: its own tau null, aligned to its own mouths
                sres.family_share = {p: np.full((sres.S.m, 2), np.nan) for p in sres.pairs}
                cfgs_run.append(scfg)
                rows, verdicts = sens_rows_from(res, sres, scfg.factor, scfg.level, cid, sres.B["BOOT"])
                tables["p2_sensitivity_v1.csv"] += rows
                rerun, reasons = R.screen_and_rerun(verdicts, {})
                ctx.log("P3 sensitivity %s: material %s (%s)" % (cid, rerun, "; ".join(reasons) if reasons else "no trigger"))
                rec = {"screen": dict(sres.B), "tau_null_file": sres.tau_null_path, "n_mouths": int(sres.S.m), "rows": len(rows),
                       "rerun_trigger": bool(rerun), "reasons": reasons}
                if rerun and not args.no_rerun:
                    rres = run_p3(ctx, scfg, "rerun", None, p2_bh)        # C2: spec 4.9 rerun at full B (plan K1 rerun item)
                    rres.family_share = {p: np.full((rres.S.m, 2), np.nan) for p in rres.pairs}
                    rows2, _ = sens_rows_from(res, rres, scfg.factor, scfg.level, cid, rres.B["BOOT"], rerun=True)
                    tables["p2_sensitivity_v1.csv"] += rows2
                    rec["rerun"] = dict(rres.B)
                    rec["rerun_rows"] = len(rows2)
                    ctx.log("P3 sensitivity %s rerun at B = %d: %d rows" % (cid, rres.B["BOOT"], len(rows2)))
                elif rerun:
                    rec["rerun"] = "not run (--no-rerun)"
                ctx.sens_records[cid] = rec
    except R.EngineInterrupted as exc:
        logf("stopped (exit 3): %s" % exc)
        return 3
    except (R.ChunkMismatchError, R.ChunkExistsError, R.GateError) as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    # the P2 rows of the sensitivity table completed with the P3 rows (design 8.2)
    p2_sens = read_rows(p2_files["p2_sensitivity_v1.csv"])
    n_p3_sens = len(tables["p2_sensitivity_v1.csv"])
    if p2_sens:
        tables["p2_sensitivity_v1.csv"] = p2_sens + tables["p2_sensitivity_v1.csv"]
    sens_complete = bool(p2_sens) and n_p3_sens > 0          # V4: from the rows actually read and written
    inputs = dict(res.S.inputs)
    if tau_path:
        inputs["p2_tau_null"] = R.file_record(tau_path)
    summary = {"script": SCRIPT, "engine": ctx.engine_info, "timing": ctx.timing, "B": res.B, "gev_flag_rate": gev_rate,
               "headline_rivers": [int(h) for h in res.head_hyriv],
               "runtime_s": time.time() - t_start, "n_mouths": res.S.m, "pairs": res.pairs, "k1_as_plan": ctx.k1_as_plan}
    spath = C.fresh(os.path.join(ctx.cache, "p2_jrp_run_summary_v1.json"))
    with open(spath, "w", encoding="utf-8") as f:
        json.dump(R._json_safe(summary), f, indent=1)
    inner_lever = dict(k1.get("inner_null") or {})
    inner_lever["applied_B_inner_boot"] = ctx.B_inner_boot
    inner_lever["applied_share_of_bootstrap_replicates"] = ctx.B_inner_boot / float(max(ctx.B_boot, 1))
    extra = {"phase": "P3", "k1_as_plan": ctx.k1_as_plan, "engine": ctx.engine_info, "timing_s": ctx.timing,
             "levers_applied": {"p3_tk_b199": "T_K in replicates b < %d" % ctx.B_sec, "p3_qs_b199": "the second pair in b < %d" % ctx.B_sec,
                                "inner_null": "inner N1 null of %d at the headline rivers in replicates b < %d of %d (plan K1 lever "
                                              "%s, reduction factor %s; full schedule in all 1,000 replicates: %s h in total at 2 "
                                              "workers on the accepted K1 projection, limit 48 h of spec 4.9; plan file %s)"
                                              % (k1["N_inner"], ctx.B_inner_boot, ctx.B_boot,
                                                 inner_lever.get("lever", "not named in the plan"),
                                                 inner_lever.get("reduction_factor", ""),
                                                 ((inner_lever.get("cost_correction_2026_09_14") or {}).get("central") or {})
                                                 .get("full_schedule_1000", {}).get("total_2_workers_accepted_K1_projection_h", "n/a"),
                                                 os.path.basename(k1["path"]))},
             "inner_null_schedule": inner_lever, "inner_null_count_gate": inner_gate,
             "p2_tables_read": {k: R.file_record(v) for k, v in p2_files.items()},
             "headline_rivers": [int(h) for h in res.head_hyriv], "pairs": res.pairs, "run_summary": spath,
             "nonstationary_applicable_seas": sorted(applicable),
             "p2_tables": p2_tables, "p2_cache": p2_cache, "p2_root_argument": os.path.abspath(args.p2_root) if args.p2_root else None,
             "gev_flag_rate": gev_rate, "score_test_columns": R.OPEN_DEFAULTS["score_test_columns"],
             "nonstationary_qr_method": "profile: jrp.nonstationary_pot is called with qr_method='profile' (the quantile-regression "
                                        "threshold by profiling), not the exact linear programme of the same function, which costs "
                                        "seconds per mouth and variable; the value is carried in the qr_method column of every row "
                                        "and the author is to record the approximation in spec 4.7 (audit fix A14)",
             "B_counts_applied": {"B_boot": ctx.B_boot, "B_tnull": ctx.B_tnull, "B_secondary": ctx.B_sec, "B_pcvm": ctx.B_pcvm,
                                  "B_inner_boot": ctx.B_inner_boot, "N_inner": k1["N_inner"], "B_screen": ctx.B_screen},
             "p3_sensitivities": {"requested": sens_ids, "no_rerun": bool(args.no_rerun), "records": ctx.sens_records,
                                  "schedule": {"sens": p3_boot_schedule(ctx, "sens"), "rerun": p3_boot_schedule(ctx, "rerun")},
                                  "reading": "C2 (readiness record v2): each P3 sensitivity uses the tau null of its own configuration "
                                             "(the S00 file where driver 79 wrote none), aligned by hyriv; screening at B_screen with "
                                             "the primary pair only, no T_K and no inner null (plan K1 central); a material "
                                             "sensitivity (runner.screen_and_rerun) is rerun at B_boot sharing the observed fits, the "
                                             "T_AND,null medians and the first bootstrap chunk of the screening (spec 4.9, plan K1 "
                                             "rerun item)"}}
    table_extra = {
        "p2_sensitivity_v1.csv": {
            "sensitivity_rows_complete": sens_complete,
            "configs_included": sorted({str(r.get("config_id", "")) for r in tables["p2_sensitivity_v1.csv"]}),
            "n_rows_p2_read": len(p2_sens), "n_rows_p3_written": n_p3_sens,
            "p2_sensitivity_source": p2_files["p2_sensitivity_v1.csv"],
            "completeness_note": "the P2 rows of driver 79 (read from %s) followed by the P3 rows of this run; complete is true only "
                                 "when P2 rows were read and P3 rows written (V4); the copy written by driver 79 in its own output "
                                 "folder carries sensitivity_rows_complete false (audit fix A15)" % p2_files["p2_sensitivity_v1.csv"]},
        "p2_jrp_v1.csv": {"gev_flag_rate": gev_rate, "score_test_columns": R.OPEN_DEFAULTS["score_test_columns"]},
        "p2_jrp_nonstationary_v1.csv": {"qr_method": "profile", "qr_method_note": extra["nonstationary_qr_method"]},
    }
    written = []
    for name, rows in tables.items():
        if not rows:
            continue
        meta = R.base_meta(SCRIPT, VERSION, args.task, gate, k1, cfgs_run, res.B, {k: v for k, v in vars(args).items()}, inputs, t_start,
                           ctx.workers, extra)
        meta.update(table_extra.get(name, {}))
        written.append(R.write_table(rows, name, meta, gate.out_root, gate, logf))
    logf("=== %s done in %.1f s: %d tables written (%s)" % (VERSION, time.time() - t_start, len(written),
                                                            ", ".join(os.path.basename(p) for p in written)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
