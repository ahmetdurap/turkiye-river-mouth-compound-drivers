"""79_p2_run_dependence.py  P2 driver: dependence between river discharge and coastal water level at the river mouths of Türkiye
beyond the seasonal cycle, with nulls, field tests, pooling, sea contrasts, lags, trends, RQ5 and the power study (this study).

Purpose
  Runs phase P2 of the design spec for one or more configurations of the sensitivity grid and writes the P2 tables of spec sections 0
  and 6: the observed event chain at depth full, the nulls N1 and N3 (N2 and N3b where configured) and the water-year bootstrap on the
  replicate engine of p2lib.runner (fixed pool of 2 spawn workers, replicate-level seeds, chunks of 100 replicates, resumable), the
  inner N1 and N3 nulls of the headline pooled E and E_storm, local p-values, Benjamini-Hochberg, excess ratios, field tests, pooled E
  per sea and nationally with bands, the Wald and rotation sea contrasts with n_eff, the monthly counts of Figure 4, the lag physics of
  Figure 5 with the member lags, the count-based trends of 4.7 with H4a and H4b, RQ5 (kappa and the difference in differences), the
  power study, the P2 rows of the sensitivity table with the materiality rule and the reruns at full B, and the N1 tau null of the
  conditional samples that driver 80 needs for the copula admissibility test.

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  4.1 to 4.3 (events, dependence measures, nulls, field significance, pooling, contrasts, power), 4.7 count-based parts, RQ4 H4a and
  H4b, RQ5 H5a and H5b, 4.2 lag physics, 4.8 (P2 sensitivities and materiality), 4.9 and G1-5 (plan K1: B = 999 nulls and 1,000
  bootstraps with the lever p2_secondary_b199, screening at 199 with reruns at full B, 2 workers), D4 (member runs), D9 and section 8
  (gate), D12, D16, D17; design review/p2_code_design_v2.md sections 2.9, 7 and 8.1.

Schedule D9
  A run on the real series is refused (exit code 2) unless --paper1-submitted YYYY-MM-DD is given; the date is recorded in every meta.
  Without the flag only a synthetic series (under p2_config.SCRATCH, the durable bench root p2_config.BENCH or
  code/p2lib/tests/fixtures) is accepted, and its outputs go only to those roots. D9 is met from 11 September 2026, the date the
  author reported the companion reconstruction submission (spec r7; record p2_config.D9), so a real run passes --paper1-submitted 2026-09-11; the
  tests and benches of 11 and 12 September 2026 were synthetic runs that never gave the flag (B6, 12 September 2026).

Blocking-item round (12 September 2026; previous version code/_prev/79_p2_run_dependence_pre_blockingfix_2026-09-12.py)
  B2 The N3 storm-scale null of the primary run is the spec 4.3 reading, one shift per replicate (runner.N3_PER_YEAR False,
     RunConfig.n3_variant 'per_replicate'); the per-water-year draw runs as the sensitivity configuration S42 and reaches the
     sensitivity table through the ordinary screening path of --config all, so E_storm and H1s rest on the spec sentence.
  B6 the D9 record above.

Inputs
  --series: a series file with the keys of cache/p2_mouth_series_v2.npz; companion inputs through p2lib.runner.input_paths (master
  table v4, tide p99 table, HydroRIVERS attributes, mean-level check), code/p2_compute_plan_g1.json.

Outputs (in --out-root; tables/ for a real run)
  p2_dependence_mouth_v1.csv, p2_dependence_sea_v1.csv, p2_dependence_month_v1.csv, p2_dependence_field_v1.csv,
  p2_dependence_lag_v1.csv, p2_dependence_trend_v1.csv, p2_dependence_rq5_v1.csv, p2_power_v1.csv (with --power),
  p2_sensitivity_v1.csv (P2 rows), each with _meta.json; in the cache folder (cache/ for a real run, <out-root>/cache otherwise): the
  replicate chunks, p2_p3_tau_null_<config>_v1.npz (for driver 80), p2_power_aux_<config>_v1.npz and p2_run_summary_v1.json (timings).
  Log: logs/79_p2_run_dependence.log.

Usage
  python code/79_p2_run_dependence.py --series <npz> [--config S00|S01,S02|all] [--B-null 999] [--B-boot 1000] [--B-secondary 199]
      [--B-screen 199] [--N-inner 99] [--B-perm 999] [--workers 2] [--chunk 100] [--resume] [--stop-after-chunks N] [--power]
      [--n-inj 100] [--n-full 10] [--B-power-full 199] [--no-h4a] [--no-inner] [--no-rerun] [--trial]
      [--paper1-submitted YYYY-MM-DD] [--out-root <dir>]
  Replicate counts default to plan K1; smaller values are for synthetic benches and are recorded in the meta (k1_as_plan false).
  Exit codes: 0 done, 2 refused by a gate or the output root rule or a chunk check, 3 stopped by --stop-after-chunks (test hook).

No manuscript prose and no interpretation (earlier layout AI policy, D14): tables of numbers with their definitions only.

Audit fix round (12 September 2026; previous version code/_prev/79_p2_run_dependence_pre_auditfix_2026-09-12.py)
  A8 The power study of spec 4.3 runs for the primary and for every member run of the invocation that carries a null ensemble
     (S01 MERRA-2 W2, S02 ERA5 W2, S03 and S04 where requested), each with its own null_T, l_c and series; the member and window
     columns come from the run's own configuration and the meta lists the configurations that ran (v1 ran the primary alone, so
     p2_power_v1.csv could carry MERRA-2 W1 rows only).
  A9 Mouth-level trend rows are written for the member runs S01 and S02 beside the primary, each keyed by its own config_id, so the
     member agreement rule of 4.7 and D4 reads three sets of mouth slopes (v1 wrote member trends only into the sea summaries).
  A10 The descriptive 20-water-year moving windows of spec 4.7 are written as row_type moving_window rows of
      p2_dependence_trend_v1.csv (inference.moving_windows was implemented and never called by a driver).
  A11 Per-table meta: the sensitivity table records sensitivity_rows_complete false and configs_included (driver 80 writes the
      complete copy), and the field table names the primary form of the count test of 4.3 (b).

Verification-fix round (14 September 2026; previous version code/_prev/79_p2_run_dependence_pre_verifyfix_2026-09-14.py)
  V1 Storm-scale sensitivity rows. summaries() and sensitivity_rows() compared only pooled E against the N1-kind null, pooled
     adjusted tau and the BH share under the N1-kind null, so a sensitivity of the N3 reading (S42, one shift per water year) or of
     the storm-scale null (S28, N3b) could never move a row: the verifier's run of S00 and S42 wrote 30 S42 rows, all with diff 0,
     while E_storm_pooled moved from 1.692 to 1.813 nationally. Every configuration that carries an N3-kind null now also gets the
     statistics pooled_E_storm (pooled log E_storm against the mean of its N3-kind null, with the same water-year bootstrap
     replicates and the same materiality rule as pooled_E) and bh_share_N3 (the share rule), and each row names the null its
     statistic uses (null_kind) and the N3 reading of the configuration (n3_variant). The reading of the statistic list of spec 4.8
     is recorded in runner.OPEN_DEFAULTS["sensitivity_statistics"], in the sensitivity table meta and in spec r9. The storm-scale
     verdicts also enter the rerun trigger of 4.9, as every material verdict does.
  V2 Tau null reuse. A rerun of a screened P2P3 sensitivity wrote a second, byte-identical p2_p3_tau_null_<config>_v1_r2.npz. The
     tau null file now carries the pairs, the series SHA-256 and B_tau per pair; before computing, run_config looks for a file of the
     same configuration in the cache folder with the same config_int, master seed, series SHA-256, mouths, pairs and B_tau per
     pair (find_tau_null), reuses it (path recorded in the log, in the run summary and in every meta as tau_null_reused) and
     computes nothing.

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
import sys  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

_CODE = os.path.dirname(os.path.abspath(__file__))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)

import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

import p2_config as C  # noqa: E402
from p2lib import runner as R  # noqa: E402
from p2lib import events as E  # noqa: E402
from p2lib import inference as I  # noqa: E402

SCRIPT = "code/79_p2_run_dependence.py"
VERSION = "79_p2_run_dependence v4 (14 September 2026, verification-fix round: storm-scale sensitivity rows, tau null reuse)"
LOGFILE = C.LOGS + "/79_p2_run_dependence.log"
SEA_ORDER = ("Black Sea", "Aegean", "Mediterranean", "Marmara")
CONTRAST = ("Black Sea", "Aegean", "Mediterranean")
U_LABELS = ("090", "095", "098")
MEMBER_IDS = ("S01", "S02", "S03", "S04")
TREND_MEMBER_IDS = ("S01", "S02")      # mouth-level trend rows beside the primary (spec 4.7, D4)
MW_WIDTH = 20                          # descriptive moving windows of spec 4.7 (water years)


# ------------------------------------------------------------------------------------------------ small helpers
def band(X, level=0.90, axis=0):
    X = np.asarray(X, np.float64)
    q = 100.0 * (1.0 - level) / 2.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanpercentile(X, q, axis=axis), np.nanpercentile(X, 100.0 - q, axis=axis)


def wmean(v, w, mask):
    v = np.asarray(v, np.float64)
    ok = np.asarray(mask, bool) & np.isfinite(v) & np.isfinite(w)
    sw = float(np.sum(w[ok]))
    return float(np.sum(w[ok] * v[ok]) / sw) if sw > 0 else np.nan


def nanmedian(v):
    v = np.asarray(v, np.float64)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if v.size else np.nan


def prefix(cfg):
    return {"config_id": cfg.config_id, "member": cfg.member, "window": cfg.window, "mouth_set": cfg.mouth_set,
            "resampling_unit": cfg.resampling_unit, "station": cfg.station, "level_var": cfg.level_dep}


def mouth_id(S, i):
    mo = S.mouths
    return {"hyriv": int(mo["hyriv"][i]), "river_basin_name": str(mo["river_basin_name"][i]), "sea": str(mo["sea"][i]),
            "block": int(mo["block"][i]), "dam_flag": int(mo["dam_flag"][i]), "dor": float(mo["dor"][i]),
            "upland_km2": float(mo["upland_km2"][i]), "glofas_paired": int(mo["glofas_paired"][i])}


def coast_position(sea, lon, lat):
    """Coastline order of design section 9 item 13: Black Sea east to west, Aegean north to south, Mediterranean west to east."""
    rank = {"Black Sea": 0, "Aegean": 1, "Mediterranean": 2, "Marmara": 3}.get(sea, 4)
    within = -lon if sea == "Black Sea" else (-lat if sea == "Aegean" else lon)
    return rank * 1000.0 + within


class P2Run:
    """Arrays of one configuration: the series, the observed chain, the null and bootstrap replicate arrays and their B."""

    def __init__(self, cfg, S, obs, role):
        self.cfg, self.S, self.obs, self.role = cfg, S, obs, role
        self.cols = E.ReplicateResult.columns(cfg.lag_lo, cfg.lag_hi, S.ny)
        self.ix = {c: k for k, c in enumerate(self.cols)}
        self.o = obs.pack()
        self.null, self.B, self.boot, self.inner, self.taus = {}, {}, None, None, {}
        self.w = R.block_weights(S)
        self.skipped = ""

    def c(self, A, name):
        return A[..., self.ix[name]]

    @property
    def n1k(self):
        return "N1" if "N1" in self.null else ("N2" if "N2" in self.null else None)

    @property
    def n3k(self):
        return "N3" if "N3" in self.null else ("N3b" if "N3b" in self.null else None)

    def scope_mask(self, scope):
        sea = self.S.mouths["sea"]
        return np.ones(self.S.m, bool) if scope == "national" else (sea == scope)

    def hyriv_index(self, hyriv):
        pos = {int(h): k for k, h in enumerate(self.S.mouths["hyriv"])}
        return np.array([pos.get(int(h), -1) for h in hyriv])


# ------------------------------------------------------------------------------------------------ context and engine calls
class Ctx:
    def __init__(self, args, gate, k1, logf):
        self.args, self.gate, self.k1, self.log = args, gate, k1, logf
        self.cache = C.CACHE if gate.real else os.path.join(gate.out_root, "cache")
        self.B_null = int(args.B_null or k1["B_null"])
        self.B_boot = int(args.B_boot or k1["B_boot"])
        self.B_sec = int(args.B_secondary or k1["B_secondary"])
        self.B_screen = int(args.B_screen or k1["B_screen"])
        self.N_inner = int(k1["N_inner"] if args.N_inner is None else args.N_inner)
        self.B_perm = int(args.B_perm)
        self.workers = int(args.workers or k1["workers"])
        self.n_inj = int(args.n_inj or k1["n_inj"])
        self.n_full = int(k1["n_inj_full"] if args.n_full is None else args.n_full)
        self.B_power_full = int(args.B_power_full or k1["B_screen"])
        self.budget = {"remaining": int(args.stop_after_chunks)} if args.stop_after_chunks is not None else None
        self.primary_cint = R.PRIMARY.config_int
        self.pool = None
        self.engine_info = {}
        self.run_hashes = set()
        self.skipped = []
        self.tau_reused = []                   # V2: tau null files reused instead of written again
        self.k1_as_plan = (self.B_null == k1["B_null"] and self.B_boot == k1["B_boot"] and self.B_sec == k1["B_secondary"] and
                           self.B_screen == k1["B_screen"] and self.N_inner == k1["N_inner"] and self.workers == k1["workers"])

    def B_for(self, cfg, kind, role):
        if role in ("rerun",):
            return self.B_boot if kind == "BOOT" else self.B_null
        cls, _ = R.planned_B(cfg, kind, self.k1)
        if cls == "full":
            return self.B_boot if kind == "BOOT" else self.B_null
        return self.B_screen

    def engine(self, task, kind, S, cfg, B, label, **extra):
        spec = R.make_spec(task, kind, S, cfg, self.gate, "P2", self.primary_cint, chunk=self.args.chunk, label=label, **extra)
        resume = bool(self.args.resume) or spec["spec_hash"] in self.run_hashes
        A, info = R.run_replicates(self.pool, spec, B, self.cache, resume=resume, budget=self.budget, logf=self.log)
        self.run_hashes.add(spec["spec_hash"])
        secs = np.asarray(info["seconds_per_replicate"], np.float64)
        dep = np.asarray(info["depth"], np.int64)
        key = "%s_%s_B%d" % (cfg.config_id, label, B)
        self.engine_info[key] = {"task": task, "kind": kind, "B": B, "chunks": info["chunks"], "reused": info["reused"],
                                 "computed": info["computed"], "wall_s": info["wall_s"], "files": info["files"],
                                 "spec_hash": info["spec_hash"], "n_mouths": S.m, "n_days": S.nd,
                                 "mean_s_depth1": float(secs[dep == 1].mean()) if secs.size and (dep == 1).any() else None,
                                 "mean_s_depth0": float(secs[dep == 0].mean()) if secs.size and (dep == 0).any() else None,
                                 "n_timed": int(secs.size)}
        return A


def find_tau_null(cache, cfg, B_by_pair, series_sha256, hyriv, master_seed=None):
    """V2 (14 September 2026): the path of an existing N1 tau null file of this configuration that holds exactly what run_config would
    write (same config_int, master seed, series SHA-256, mouths, pairs and B_tau per pair), or None. Files written before this round
    carry no pairs and no series SHA-256 and never match, so they are never reused."""
    master_seed = R.MASTER_SEED if master_seed is None else int(master_seed)
    for path in sorted(glob.glob(os.path.join(cache, "p2_p3_tau_null_%s_v1*.npz" % cfg.config_id))):
        ok = False
        try:
            with np.load(path, allow_pickle=False) as z:
                need = ("config_int", "master_seed", "series_sha256", "pairs", "B_tau", "hyriv")
                if not all(k in z.files for k in need):
                    continue
                pairs = [str(x) for x in np.atleast_1d(z["pairs"]).tolist()]
                btau = [int(x) for x in np.atleast_1d(z["B_tau"]).tolist()]
                ok = (int(z["config_int"]) == int(cfg.config_int) and int(z["master_seed"]) == master_seed and
                      str(z["series_sha256"]) == str(series_sha256) and np.array_equal(np.asarray(z["hyriv"]), np.asarray(hyriv)) and
                      sorted(pairs) == sorted(B_by_pair) and len(btau) == len(pairs) and
                      all(int(B_by_pair[p]) == b for p, b in zip(pairs, btau)) and
                      all(("tau_SH_%s" % p) in z.files and z["tau_SH_%s" % p].shape[1] == int(B_by_pair[p]) for p in pairs))
        except (OSError, ValueError, KeyError):
            continue
        if ok:
            return path
    return None


def run_config(ctx, cfg, role):
    """Observed chain and, by role, the nulls, the bootstrap, the inner nulls and the N1 tau null of one configuration (V2: an
    identical tau null file already in the cache folder is reused, not written again)."""
    ok, reason = R.switch_available(cfg)
    if not ok:
        ctx.log("configuration %s skipped: %s" % (cfg.config_id, reason))
        ctx.skipped.append({"config_id": cfg.config_id, "reason": reason})
        return None
    S = R.load_series(ctx.args.series, cfg, "P2")
    var = cfg.level_dep
    obs = E.mouth_chain(S.Q, S.H[var], S.cal, cfg, "full", uQ_t=S.uQ_t)
    run = P2Run(cfg, S, obs, role)
    if role == "observed_only":
        return run
    if role != "h4a":
        for kind in cfg.nulls:
            B = ctx.B_for(cfg, kind, role)
            run.null[kind] = ctx.engine("p2_chain", kind, S, cfg, B, kind, level_var=var, B_secondary=ctx.B_sec)
            run.B[kind] = B
    Bb = ctx.B_boot if role == "h4a" else ctx.B_for(cfg, "BOOT", role)
    run.boot = ctx.engine("p2_chain", "BOOT", S, cfg, Bb, "BOOT", level_var=var, B_secondary=ctx.B_sec)
    run.B["BOOT"] = Bb
    if role == "primary" and ctx.N_inner > 0 and not ctx.args.no_inner:
        run.inner = ctx.engine("p2_inner", "INNER", S, cfg, Bb, "INNER%d" % ctx.N_inner, level_var=var, B_secondary=ctx.B_sec,
                               N_inner=ctx.N_inner)
    if role in ("primary", "screen", "rerun") and cfg.phase in ("P2P3",):
        plan = {}
        for pair in R.p3_pairs(cfg):
            pvar = pair.split("_", 1)[1]
            if pvar == var and "N1" in run.null:
                plan[pair] = ("slice", pvar, min(ctx.B_sec, run.B["N1"]))
            elif pvar in S.H:
                plan[pair] = ("engine", pvar, min(ctx.B_sec, ctx.B_for(cfg, "N1", role)))
        series_sha = R.file_record(S.path)["sha256"]
        B_by_pair = {p: int(v[2]) for p, v in plan.items()}
        found = find_tau_null(ctx.cache, cfg, B_by_pair, series_sha, S.mouths["hyriv"]) if plan else None
        if found:
            run.tau_path = found
            ctx.tau_reused.append({"config_id": cfg.config_id, "role": role, "path": found, "B_tau": B_by_pair})
            ctx.log("N1 tau null of the conditional samples for P3 reused (V2): %s holds the same config_int, master seed, series "
                    "SHA-256, mouths, pairs and B_tau %s; nothing computed, no file written" % (found, B_by_pair))
            return run
        for pair, (how, pvar, Bt) in plan.items():
            if how == "slice":
                A = run.null["N1"][:Bt]
                run.taus[pair] = np.stack([run.c(A, "tau_SH").T, run.c(A, "tau_SQ").T])
            else:
                A = ctx.engine("p2_tau", "N1", S, cfg, Bt, "N1tau_%s" % pvar, level_var=pvar, B_secondary=ctx.B_sec)
                run.taus[pair] = np.stack([A[:, :, 0].T, A[:, :, 1].T])
        if run.taus:
            path = C.fresh(os.path.join(ctx.cache, "p2_p3_tau_null_%s_v1.npz" % cfg.config_id))
            np.savez_compressed(path, hyriv=S.mouths["hyriv"], **{"tau_SH_%s" % p: t[0] for p, t in run.taus.items()},
                                **{"tau_SQ_%s" % p: t[1] for p, t in run.taus.items()},
                                B_tau=np.array([t.shape[2] for t in run.taus.values()]), config_int=np.int64(cfg.config_int),
                                master_seed=np.int64(R.MASTER_SEED), pairs=np.array(list(run.taus.keys())),
                                series_sha256=np.array(series_sha))
            run.tau_path = path
            ctx.log("N1 tau null of the conditional samples for P3 written: %s" % path)
    return run


# ------------------------------------------------------------------------------------------------ mouth statistics
def mouth_stats(run):
    """Per-mouth statistics of spec 4.1 to 4.3 as arrays (the columns of p2_dependence_mouth_v1.csv)."""
    S, o, ix = run.S, run.o, run.ix
    col = lambda name: o[:, ix[name]]  # noqa: E731
    out = {}
    T = col("T")
    Bsec = None
    n1, n3 = run.n1k, run.n3k
    N1T = run.c(run.null[n1], "T") if n1 else None
    N3T = run.c(run.null[n3], "T") if n3 else None
    out["N1_mean"] = np.nanmean(N1T, axis=0) if n1 else np.full(S.m, np.nan)
    out["N3_mean"] = np.nanmean(N3T, axis=0) if n3 else np.full(S.m, np.nan)
    out["N1_p"] = I.local_p(T, N1T) if n1 else np.full(S.m, np.nan)
    out["N3_p"] = I.local_p(T, N3T) if n3 else np.full(S.m, np.nan)
    out["N1_bh"] = I.bh_local(out["N1_p"]) if n1 else np.zeros(S.m, bool)
    out["N3_bh"] = I.bh_local(out["N3_p"]) if n3 else np.zeros(S.m, bool)
    out["E"] = I.excess_ratio(T, N1T) if n1 else np.full(S.m, np.nan)
    out["E_storm"] = I.excess_ratio(T, N3T) if n3 else np.full(S.m, np.nan)
    out["E_interannual"] = I.interannual_ratio(N3T, N1T) if (n1 and n3) else np.full(S.m, np.nan)
    TB = run.c(run.boot, "T")
    with np.errstate(divide="ignore", invalid="ignore"):
        lo, hi = band(np.log((TB + 0.5) / (out["N1_mean"] + 0.5)))
        out["E_lo"], out["E_hi"] = np.exp(lo), np.exp(hi)
        lo, hi = band(np.log((TB + 0.5) / (out["N3_mean"] + 0.5)))
        out["E_storm_lo"], out["E_storm_hi"] = np.exp(lo), np.exp(hi)
    out["theta_Q_lo"], out["theta_Q_hi"] = band(run.c(run.boot, "theta_Q"))
    out["lc_lo"], out["lc_hi"] = band(run.c(run.boot, "lc_unrounded"))
    out["tau_adj_lc_lo"], out["tau_adj_lc_hi"] = band(run.c(run.boot, "tau_adj_lc"))
    for name, key in (("tau_adj_N1_p", "tau_adj_lc"), ("tau_SH_N1_p", "tau_SH"), ("tau_SQ_N1_p", "tau_SQ"), ("LMF_QH_N1_p", "LMF_QH"),
                      ("LMF_HQ_N1_p", "LMF_HQ"), ("chi_095_adj_N1_p", "chi_adj_095")):
        out[name] = I.local_p(col(key), run.c(run.null[n1], key)) if n1 else np.full(S.m, np.nan)
    for name, key in (("LMF_QH_N3_p", "LMF_QH"), ("LMF_HQ_N3_p", "LMF_HQ")):
        out[name] = I.local_p(col(key), run.c(run.null[n3], key)) if n3 else np.full(S.m, np.nan)
    for stat in ("chi", "chibar"):
        for kind in ("raw", "adj"):
            for u in U_LABELS:
                src = "%s_%s_%s" % (stat, kind, u)
                dst = "%s_%s_%s" % (stat, u, kind)
                out[dst] = col(src)
                out[dst + "_lo"], out[dst + "_hi"] = band(run.c(run.boot, src))
    out["logE_boot"] = np.log((TB + 0.5) / (out["N1_mean"] + 0.5))
    return out


def mouth_rows(run, ms, screened, rerun):
    S, o, ix, cfg = run.S, run.o, run.ix, run.cfg
    col = lambda name: o[:, ix[name]]  # noqa: E731
    rows = []
    direct = {"u_Q": "u_Q", "u_H": "u_H", "n_H_clusters": "n_H", "n_Q_clusters": "n_Q", "theta_Q": "theta_Q", "NJ": "NJ", "NSH": "NSH",
              "lc": "lc", "lc_unrounded": "lc_unrounded", "lstar": "lstar", "tau_raw_lc": "tau_raw_lc", "tau_adj_lc": "tau_adj_lc",
              "tau_wy_H": "tau_wy_H", "tau_wy_Q": "tau_wy_Q", "tau_SH": "tau_SH", "tau_SQ": "tau_SQ", "CEP_QH": "CEP_QH",
              "Pbase_all_Q": "Pbase_all_Q", "Pbase_mon_Q": "Pbase_mon_Q", "LMF_QH": "LMF_QH", "CEP_HQ": "CEP_HQ",
              "Pbase_all_H": "Pbase_all_H", "Pbase_mon_H": "Pbase_mon_H", "LMF_HQ": "LMF_HQ", "n_block_pairs": "n_block_pairs_lc"}
    n1, n3 = run.n1k, run.n3k
    for i in range(S.m):
        r = prefix(cfg) | mouth_id(S, i) | {"n_days": S.nd, "n_wy": S.ny, "p": cfg.p}
        for k, src in direct.items():
            r[k] = float(col(src)[i])
        for k, v in ms.items():
            if k != "logE_boot":
                r[k] = v[i]
        r["N1_bh"] = int(bool(ms["N1_bh"][i]))
        r["N3_bh"] = int(bool(ms["N3_bh"][i]))
        r["B_null_primary"] = run.B.get(n1, 0) if n1 else 0
        r["B_null_secondary"] = min(run.B.get(n1, 0), R_Bsec(run)) if n1 else 0
        r["B_boot"] = run.B.get("BOOT", 0)
        r["screened"], r["rerun"], r["dropped_reason"] = int(screened), int(rerun), ""
        r["null_primary_kind"], r["null_storm_kind"] = n1 or "", n3 or ""
        rows.append(r)
    for d in S.dropped:
        r = prefix(cfg) | {k: d[k] for k in ("hyriv", "river_basin_name", "sea", "block", "dam_flag", "dor", "upland_km2", "glofas_paired")}
        r.update({"n_days": S.nd, "n_wy": S.ny, "p": cfg.p, "screened": int(screened), "rerun": int(rerun), "dropped_reason": d["reason"]})
        rows.append(r)
    return rows


def R_Bsec(run):
    return getattr(run, "B_sec", 199)


# ------------------------------------------------------------------------------------------------ sea summaries (Table 3)
def pooled_boot(run, T_boot, null_mean, mask, offset=0.5):
    return np.array([I.pooled_excess(T_boot[b], null_mean, run.w, mask, offset) for b in range(T_boot.shape[0])])


def sea_rows(run, ms, B_sec):
    S, cfg = run.S, run.cfg
    o, ix = run.o, run.ix
    T = o[:, ix["T"]]
    TB = run.c(run.boot, "T")
    tauB = run.c(run.boot[:B_sec], "tau_adj_lc")
    rows, pvals = [], {}
    n1, n3 = run.n1k, run.n3k
    for scope in SEA_ORDER + ("national",):
        mask = run.scope_mask(scope)
        if mask.sum() == 0:
            continue
        r = prefix(cfg) | {"scope": scope, "n_mouths": int(mask.sum()), "n_blocks": int(np.unique(S.mouths["block"][mask]).size)}
        r["n_eff"] = I.n_eff_from_bootstrap(ms["logE_boot"], mask)
        if n1:
            r["E_pooled"] = I.pooled_excess(T, ms["N1_mean"], run.w, mask)
            bd = I.pooled_excess_band(TB, ms["N1_mean"], run.w, mask, T)
            r["E_pooled_lo"], r["E_pooled_hi"], r["E_pooled_bias_logE"] = bd["E_lo"], bd["E_hi"], bd.get("bias_logE")
            p, _ = I.pooled_excess_null_p(T, run.c(run.null[n1], "T"), run.w, mask)
            r["E_pooled_N1_p"] = p
            pvals["pooled E N1 p %s" % scope] = p
            if run.inner is not None:
                r["E_pooled_inner_lo"], r["E_pooled_inner_hi"] = I.pooled_excess_inner(TB, run.inner[:, :, 0], run.w, mask)
        if n3:
            r["E_storm_pooled"] = I.pooled_excess(T, ms["N3_mean"], run.w, mask)
            bd = I.pooled_excess_band(TB, ms["N3_mean"], run.w, mask, T)
            r["E_storm_pooled_lo"], r["E_storm_pooled_hi"] = bd["E_lo"], bd["E_hi"]
            r["E_storm_pooled_N3_p"] = I.pooled_excess_null_p(T, run.c(run.null[n3], "T"), run.w, mask)[0]
            if run.inner is not None:
                r["E_storm_pooled_inner_lo"], r["E_storm_pooled_inner_hi"] = I.pooled_excess_inner(TB, run.inner[:, :, 1], run.w, mask)
        r["tau_raw_pooled"] = wmean(o[:, ix["tau_raw_lc"]], run.w, mask)
        r["tau_adj_pooled"] = wmean(o[:, ix["tau_adj_lc"]], run.w, mask)
        tb = np.array([wmean(tauB[b], run.w, mask) for b in range(tauB.shape[0])])
        r["tau_adj_pooled_lo"], r["tau_adj_pooled_hi"] = band(tb)
        r["CEP_QH_pooled"] = wmean(o[:, ix["CEP_QH"]], run.w, mask)
        r["Pbase_mon_Q_pooled"] = wmean(o[:, ix["Pbase_mon_Q"]], run.w, mask)
        r["LMF_QH_pooled"] = wmean(o[:, ix["LMF_QH"]], run.w, mask)
        r["chi_095_raw_median"] = nanmedian(o[mask, ix["chi_raw_095"]])
        r["chi_095_adj_median"] = nanmedian(o[mask, ix["chi_adj_095"]])
        r["chibar_095_adj_median"] = nanmedian(o[mask, ix["chibar_adj_095"]])
        r["bh_share_N1"] = float(np.mean(ms["N1_bh"][mask])) if n1 else np.nan
        r["bh_share_N3"] = float(np.mean(ms["N3_bh"][mask])) if n3 else np.nan
        rows.append(r)
    return rows, pvals


def month_rows(run, B_sec):
    S, cfg = run.S, run.cfg
    rows = []
    obs_m = run.o[:, [run.ix["nj_month_%02d" % k] for k in range(1, 13)]]
    n1 = run.n1k
    null_m = run.null[n1][:B_sec][:, :, [run.ix["nj_month_%02d" % k] for k in range(1, 13)]] if n1 else None
    for scope in SEA_ORDER + ("national",):
        mask = run.scope_mask(scope)
        if mask.sum() == 0:
            continue
        ob = np.nansum(obs_m[mask], axis=0)
        nb = np.nansum(null_m[:, mask, :], axis=1) if n1 else None
        ok = np.all(np.isfinite(null_m[:, mask, :]), axis=(1, 2)) if n1 else None
        for k in range(12):
            r = prefix(cfg) | {"scope": scope, "month": k + 1, "NJ_obs": float(ob[k])}
            if n1 and ok.any():
                lo, hi = band(nb[ok, k])
                r.update({"NJ_N1_lo": float(lo), "NJ_N1_hi": float(hi), "NJ_N1_median": float(np.median(nb[ok, k]))})
            rows.append(r)
    return rows


# ------------------------------------------------------------------------------------------------ field tests and contrasts
def field_rows(ctx, run, ms, B_sec, sea_p):
    S, cfg = run.S, run.cfg
    rows = []
    seas_c = CONTRAST + (("Marmara",) if cfg.marmara_in_contrasts else ())
    stats_list = (("NJ", "T", None), ("tau_adj_lc", "tau_adj_lc", B_sec), ("chi_095_adj", "chi_adj_095", B_sec), ("LMF_QH", "LMF_QH", B_sec))
    scopes = [s for s in ("national",) + SEA_ORDER if run.scope_mask(s).sum() > 0]
    for ni, nk in enumerate([k for k in (run.n1k, run.n3k) if k]):
        for si, (label, key, cap) in enumerate(stats_list):
            obs = run.o[:, run.ix[key]]
            nul = run.c(run.null[nk], key)
            if cap is not None:
                nul = nul[:cap]
            for ci, scope in enumerate(scopes):
                mask = run.scope_mask(scope)
                g = R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["TIEBREAK"], 0, 1000 * ni + 100 * si + ci)
                ft = I.field_tests(obs[mask], nul[:, mask], rng=g)
                rows.append(prefix(cfg) | {"scope": scope, "null": nk, "statistic": label, "bh_global": int(ft["bh_global"]),
                                           "K_obs": ft["K_obs"], "K_null_median": ft["K_null_median"], "p_field_count": ft["p_field_count"],
                                           "p_min_obs": ft["p_min_obs"], "p_walker_ensemble": ft["p_walker_ensemble"],
                                           "p_walker_analytic": ft["p_walker_analytic"], "p_field_count_midp": ft["p_field_count_midp"],
                                           "p_field_count_rand": ft["p_field_count_rand"], "p_walker_ensemble_midp": ft["p_walker_ensemble_midp"],
                                           "p_walker_ensemble_rand": ft["p_walker_ensemble_rand"],
                                           "walker_analytic_applicable": int(ft["walker_analytic_applicable"]), "m": ft["m"], "B": ft["B"]})
    # sea contrasts: Wald on the joint water-year bootstrap and the rotation permutation (4.3, H2)
    if run.n1k and all(run.scope_mask(s).sum() > 0 for s in seas_c):
        T = run.o[:, run.ix["T"]]
        TB = run.c(run.boot, "T")
        nm = ms["N1_mean"]
        tau_o = run.o[:, run.ix["tau_adj_lc"]]
        tauB = run.c(run.boot[:B_sec], "tau_adj_lc")
        blocks = np.unique(S.mouths["block"])
        logE_i = np.log((T + 0.5) / (nm + 0.5))
        for label, obs_fn, boot_rows, mouth_stat in (
                ("logE_pooled", lambda mask, b=None: math.log(I.pooled_excess(T if b is None else TB[b], nm, run.w, mask, 0.5)),
                 TB.shape[0], logE_i),
                ("tau_adj_pooled", lambda mask, b=None: wmean(tau_o if b is None else tauB[b], run.w, mask), tauB.shape[0], tau_o)):
            masks = [run.scope_mask(s) for s in seas_c]
            sb = np.array([[obs_fn(mk, b) for mk in masks] for b in range(boot_rows)])
            so = np.array([obs_fn(mk) for mk in masks])
            wd = I.sea_contrasts_wald(sb, so, seas_c)
            if label == "logE_pooled":
                sea_p["Wald p pooled log E"] = wd["wald_p"]
            bstat, bsea, bpos = [], [], []
            for bl in blocks:
                mk = S.mouths["block"] == bl
                sea = str(S.mouths["sea"][mk][0])
                if sea not in seas_c:
                    continue
                bstat.append(float(np.nanmean(mouth_stat[mk])))
                bsea.append(sea)
                bpos.append(coast_position(sea, float(np.nanmean(S.mouths["lon"][mk])), float(np.nanmean(S.mouths["lat"][mk]))))
            g = R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["PERM"], 0, 11 if label == "logE_pooled" else 12)
            rot = I.rotation_permutation(np.array(bstat), np.array(bsea), np.array(bpos), g, ctx.B_perm, seas=seas_c)
            r = prefix(cfg) | {"scope": "contrast", "null": "BOOT", "statistic": label, "wald_chi2": wd["wald_chi2"], "wald_df": wd["wald_df"],
                               "wald_p": wd["wald_p"], "rotation_p": rot["p"], "n_rotations": rot["n_rotations"], "n_boot": wd["n_boot"],
                               "rotation_exact": int(rot["exact"]), "n_blocks_rotation": rot["nb"]}
            for pk, pv in wd["pairs"].items():
                r["c_%s" % pk], r["c_%s_lo" % pk], r["c_%s_hi" % pk] = pv["diff"], pv["lo"], pv["hi"]
            rows.append(r)
    return rows


# ------------------------------------------------------------------------------------------------ lag physics and member lags (4.2)
def lag_rows(ctx, prim, members):
    S, cfg = prim.S, prim.cfg
    rows = []
    lc = prim.o[:, prim.ix["lc_unrounded"]]
    tt = R.travel_time_days(S.mouths["hyriv"], R.input_paths(S.path)["hyriv_attrs"])
    blocks = np.unique(S.mouths["block"])
    bl_lc, bl_area, bl_tt = [], [], []
    for bl in blocks:
        mk = S.mouths["block"] == bl
        r = prefix(cfg) | {"row_type": "block", "block": int(bl), "sea": str(S.mouths["sea"][mk][0]),
                           "lc_block": float(np.nanmean(lc[mk])) if np.isfinite(lc[mk]).any() else np.nan,
                           "log_area_block": float(np.mean(np.log(S.mouths["upland_km2"][mk]))),
                           "travel_time_d_block": float(np.nanmean(tt[mk])) if np.isfinite(tt[mk]).any() else np.nan}
        bl_lc.append(r["lc_block"])
        bl_area.append(r["log_area_block"])
        bl_tt.append(r["travel_time_d_block"])
        rows.append(r)
    g1 = R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["PERM"], 0, 21)
    g2 = R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["PERM"], 0, 22)
    sa = I.spearman_block_permutation(bl_lc, bl_area, g1, ctx.B_perm)
    st = I.spearman_block_permutation(bl_lc, bl_tt, g2, ctx.B_perm)
    rows.append(prefix(cfg) | {"row_type": "summary", "spearman_area": sa["rho"], "p_perm_area": sa["p_perm"], "spearman_travel": st["rho"],
                               "p_perm_travel": st["p_perm"], "n_blocks": sa["n_blocks"], "B_perm": ctx.B_perm,
                               "travel_time_source": R.input_paths(S.path)["hyriv_attrs"]})
    B_sec = ctx.B_sec

    def lc_of(run):
        if run is None:
            return None
        pos = run.hyriv_index(S.mouths["hyriv"])
        v = np.full(S.m, np.nan)
        ok = pos >= 0
        v[ok] = run.o[pos[ok], run.ix["lc_unrounded"]]
        lo = np.full(S.m, np.nan)
        hi = np.full(S.m, np.nan)
        rep = np.full((0, S.m), np.nan)
        if run.boot is not None:
            rb = run.c(run.boot[:B_sec], "lc_unrounded")
            rep = np.full((rb.shape[0], S.m), np.nan)
            rep[:, ok] = rb[:, pos[ok]]
            lo, hi = band(rep)
        return v, lo, hi, rep, run.cfg.window

    m2 = lc_of(prim)
    e5 = lc_of(members.get("S02"))
    gf = lc_of(members.get("S03"))
    for i in range(S.m):
        r = prefix(cfg) | {"row_type": "member", "hyriv": int(S.mouths["hyriv"][i]), "sea": str(S.mouths["sea"][i])}
        r["lc_merra2"], r["lc_merra2_lo"], r["lc_merra2_hi"] = m2[0][i], m2[1][i], m2[2][i]
        if e5:
            r["lc_era5"], r["lc_era5_lo"], r["lc_era5_hi"] = e5[0][i], e5[1][i], e5[2][i]
        if gf:
            r["lc_glofas"], r["lc_glofas_lo"], r["lc_glofas_hi"] = gf[0][i], gf[1][i], gf[2][i]
            r["lc_diff_merra2_glofas"] = m2[0][i] - gf[0][i]
            n = min(m2[3].shape[0], gf[3].shape[0])
            if n and np.isfinite(gf[0][i]):
                lo, hi = band(m2[3][:n, i] - gf[3][:n, i])
                r["lc_diff_merra2_glofas_lo"], r["lc_diff_merra2_glofas_hi"] = float(lo), float(hi)
        rows.append(r)
    return rows


# ------------------------------------------------------------------------------------------------ trends, H4a, H4b (4.7)
def annual_nj(run):
    return run.o[:, [run.ix["nj_year_%03d" % k] for k in range(run.S.ny)]]


def annual_lmf(run):
    """Annual likelihood multiplication factor per mouth (spec 4.7): the joint count of the water year over its month-matched
    expected count, from the run's own observed chain (inference.lmf_annual)."""
    S, cfg = run.S, run.cfg
    Y = np.full((S.m, S.ny), np.nan)
    for i in range(S.m):
        SH = run.obs.SH[i]
        hp = SH[:, 0].astype(np.int64) if SH is not None and SH.shape[0] else np.zeros(0, np.int64)
        qwin = E.window_max(S.Q[:, i], cfg.lag_lo, cfg.lag_hi)
        pairs = run.obs.pairs[i] if run.obs.pairs[i] is not None else np.zeros((0, 3), np.int64)
        Y[i] = I.lmf_annual(pairs, hp, qwin, float(run.o[i, run.ix["u_Q"]]), S.cal.month, S.cal)
    return Y


def mw_rows(run, Y, Ylmf, width=MW_WIDTH):
    """Descriptive moving windows of spec 4.7 (audit fix A10): per scope (nationally and per sea) the block-weighted annual mean of
    N_J and of the annual LMF averaged over every run of `width` consecutive water years (inference.moving_windows); one row per
    window start, row_type moving_window. Descriptive only: no test and no band."""
    out = []
    if run.S.ny < width:
        return out
    w = R.block_weights(run.S)
    yrs = run.S.cal.years
    for scope in ("national",) + SEA_ORDER:
        mask = run.scope_mask(scope)
        if mask.sum() == 0:
            continue
        nj_y = np.array([wmean(Y[:, k], w, mask) for k in range(Y.shape[1])])
        lmf_y = np.array([wmean(Ylmf[:, k], w, mask) for k in range(Ylmf.shape[1])])
        mn, ml = I.moving_windows(nj_y, width), I.moving_windows(lmf_y, width)
        for k in range(int(mn.size)):
            out.append(prefix(run.cfg) | {"row_type": "moving_window", "sea": scope, "window_start_wy": int(yrs[k]),
                                          "window_end_wy": int(yrs[k + width - 1]), "window_width_wy": int(width),
                                          "nj_mean_20wy": float(mn[k]), "lmf_mean_20wy": float(ml[k])})
    return out


def trend_rows(ctx, prim, members, h4a):
    S, cfg = prim.S, prim.cfg
    years = S.cal.years.astype(np.float64)
    B = ctx.B_perm
    rows = []
    Y = annual_nj(prim)
    g = lambda sub: R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["PERM"], 0, sub)  # noqa: E731
    slope = I.count_trend_slopes(Y, years)
    p_nj, null_nj = I.trend_permutation(Y, years, g(31), B)
    bh = I.bh_local(p_nj)
    Ylmf = annual_lmf(prim)
    slope_lmf = I.count_trend_slopes(Ylmf, years)
    p_lmf, _ = I.trend_permutation(Ylmf, years, g(32), B)
    # H4b: annual exceedance counts on TWL and TWLd with a paired water-year bootstrap interval of the slope difference
    have_h4b = "TWL" in S.H and "TWLd" in S.H
    if have_h4b:
        cA, cB = I.h4b_counts(S.H["TWL"], S.H["TWLd"], cal=S.cal)
        sA = I.count_trend_slopes(cA.T, years)
        sB = I.count_trend_slopes(cB.T, years)
        Bh = prim.B.get("BOOT", 0)
        dA = np.full((Bh, S.m), np.nan)
        dB = np.full((Bh, S.m), np.nan)
        for b in range(Bh):
            rng = R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["BOOT"], b, 0)
            idx, ys = S.cal.boot_index(rng)
            cb = R.boot_calendar(S.cal, idx, ys)
            a_b, b_b = I.h4b_counts(S.H["TWL"][idx], S.H["TWLd"][idx], cal=cb)
            src_years = S.cal.years[ys].astype(np.float64)
            with np.errstate(all="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                dA[b] = I.count_trend_slopes(a_b.T, src_years)
                dB[b] = I.count_trend_slopes(b_b.T, src_years)
    for i in range(S.m):
        r = prefix(cfg) | {"row_type": "mouth", "hyriv": int(S.mouths["hyriv"][i]), "sea": str(S.mouths["sea"][i]),
                           "slope_NJ_per_decade": slope[i], "slope_NJ_p_perm": p_nj[i], "slope_NJ_bh": int(bool(bh[i])),
                           "slope_LMF_per_decade": slope_lmf[i], "slope_LMF_p_perm": p_lmf[i]}
        mk = I.mann_kendall_block_bootstrap(Y[i], g(100 + i), B)
        r["mk_block_p"], r["mk_hamed_rao_p"] = mk["p_block"], mk["p_hr"]
        r["split_p"] = I.split_test(Y[i], S.cal.split_halves(), g(300 + i), B)
        if have_h4b:
            pdb = I.paired_difference_band(dA[:, i], dB[:, i], sA[i], sB[i])
            r.update({"h4b_slope_TWL": sA[i], "h4b_slope_TWLd": sB[i], "h4b_diff": pdb["diff"], "h4b_diff_lo": pdb["lo"], "h4b_diff_hi": pdb["hi"]})
        if h4a is not None:
            pos = h4a.hyriv_index([S.mouths["hyriv"][i]])[0]
            if pos >= 0:
                nj_s, nj_t = prim.o[i, prim.ix["T"]], h4a.o[pos, h4a.ix["T"]]
                n = min(prim.boot.shape[0], h4a.boot.shape[0])
                pdb = I.paired_difference_band(h4a.c(h4a.boot[:n, pos], "T"), prim.c(prim.boot[:n, i], "T"), nj_t, nj_s)
                r.update({"h4a_diff_NJ": pdb["diff"], "h4a_diff_NJ_lo": pdb["lo"], "h4a_diff_NJ_hi": pdb["hi"]})
                n2 = min(n, ctx.B_sec)
                pdc = I.paired_difference_band(h4a.c(h4a.boot[:n2, pos], "chi_adj_095"), prim.c(prim.boot[:n2, i], "chi_adj_095"),
                                               h4a.o[pos, h4a.ix["chi_adj_095"]], prim.o[i, prim.ix["chi_adj_095"]])
                r.update({"h4a_diff_chi": pdc["diff"], "h4a_diff_chi_lo": pdc["lo"], "h4a_diff_chi_hi": pdc["hi"]})
        r["tide_p99_m"], r["tide_p99_ge_0p15m"] = S.mouths["tide_p99_m"][i], S.mouths["tide_p99_ge_0p15m"][i]
        rows.append(r)
    # member mouth rows and the descriptive moving windows (spec 4.7; audit fix A9 and A10)
    extra_rows = mw_rows(prim, Y, Ylmf)
    for k, cid in enumerate(TREND_MEMBER_IDS):
        run = members.get(cid)
        if run is None:
            continue
        yrs_m = run.S.cal.years.astype(np.float64)
        Ym, Lm = annual_nj(run), annual_lmf(run)
        sl_m = I.count_trend_slopes(Ym, yrs_m)
        p_m, _ = I.trend_permutation(Ym, yrs_m, g(1000 + 10 * k), B)
        bh_m = I.bh_local(p_m)
        sl_lm = I.count_trend_slopes(Lm, yrs_m)
        p_lm, _ = I.trend_permutation(Lm, yrs_m, g(1001 + 10 * k), B)
        halves_m = run.S.cal.split_halves()
        for i in range(run.S.m):
            mk_m = I.mann_kendall_block_bootstrap(Ym[i], g(2000 + 1000 * k + i), B)
            extra_rows.append(prefix(run.cfg) | {
                "row_type": "mouth", "hyriv": int(run.S.mouths["hyriv"][i]), "sea": str(run.S.mouths["sea"][i]),
                "slope_NJ_per_decade": sl_m[i], "slope_NJ_p_perm": p_m[i], "slope_NJ_bh": int(bool(bh_m[i])),
                "slope_LMF_per_decade": sl_lm[i], "slope_LMF_p_perm": p_lm[i], "mk_block_p": mk_m["p_block"],
                "mk_hamed_rao_p": mk_m["p_hr"], "split_p": I.split_test(Ym[i], halves_m, g(5000 + 1000 * k + i), B),
                "tide_p99_m": run.S.mouths["tide_p99_m"][i], "tide_p99_ge_0p15m": run.S.mouths["tide_p99_ge_0p15m"][i]})
        extra_rows += mw_rows(run, Ym, Lm)
    rows += extra_rows
    # sea rows: block-weighted slopes, field significance and member agreement (D4)
    sea_slopes = I.sea_slope_summary(slope, prim.w, S.mouths["sea"], SEA_ORDER)
    sea_lmf = I.sea_slope_summary(slope_lmf, prim.w, S.mouths["sea"], SEA_ORDER)
    other = {}
    for key, cid in (("merra2_W2", "S01"), ("era5_W2", "S02")):
        run = members.get(cid)
        if run is not None:
            pos = run.hyriv_index(S.mouths["hyriv"])
            sl = np.full(S.m, np.nan)
            ok = pos >= 0
            sl[ok] = I.count_trend_slopes(annual_nj(run), run.S.cal.years.astype(np.float64))[pos[ok]]
            other[key] = I.sea_slope_summary(sl, prim.w, S.mouths["sea"], SEA_ORDER)
    for scope in ("national",) + SEA_ORDER:
        mask = prim.scope_mask(scope)
        if mask.sum() == 0:
            continue
        ft = I.field_tests(np.abs(slope[mask]), np.abs(null_nj[:, mask]))
        r = prefix(cfg) | {"row_type": "sea", "sea": scope, "slope_NJ_per_decade": sea_slopes[scope]["slope"],
                           "slope_LMF_per_decade": sea_lmf[scope]["slope"], "p_field_count": ft["p_field_count"],
                           "n_mouths": sea_slopes[scope]["n_mouths"]}
        if "merra2_W2" in other and "era5_W2" in other:
            ag = I.member_agreement({"merra2_W1": sea_slopes[scope]["slope"], "merra2_W2": other["merra2_W2"][scope]["slope"],
                                     "era5_W2": other["era5_W2"][scope]["slope"]})
            r.update({k: int(v) for k, v in ag.items()})
            r["slope_NJ_merra2_W2"], r["slope_NJ_era5_W2"] = other["merra2_W2"][scope]["slope"], other["era5_W2"][scope]["slope"]
        rows.append(r)
    return rows


# ------------------------------------------------------------------------------------------------ RQ5 (H5a, H5b)
def rq5_rows(ctx, prim, members):
    rows = []
    cfg = prim.cfg
    g3 = members.get("S03")
    if g3 is not None and g3.n1k and prim.n1k and g3.boot is not None:
        hy = g3.S.mouths["hyriv"]
        pa = prim.hyriv_index(hy)
        ok = pa >= 0
        ib, ia = np.flatnonzero(ok), pa[ok]
        Ta, Tb = prim.o[ia, prim.ix["T"]], g3.o[ib, g3.ix["T"]]
        na, nb = prim.c(prim.null[prim.n1k][:, ia], "T"), g3.c(g3.null[g3.n1k][:, ib], "T")
        ca, cb = I.bh_local(I.local_p(Ta, na)), I.bh_local(I.local_p(Tb, nb))
        kap = I.cohen_kappa(ca, cb)
        n = min(prim.boot.shape[0], g3.boot.shape[0])
        kb = I.cohen_kappa_bootstrap(prim.c(prim.boot[:n][:, ia], "T"), g3.c(g3.boot[:n][:, ib], "T"), na, nb)
        with np.errstate(divide="ignore", invalid="ignore"):
            logEa = np.log((Ta + 0.5) / (np.nanmean(na, axis=0) + 0.5))
            logEb = np.log((Tb + 0.5) / (np.nanmean(nb, axis=0) + 0.5))
        rows.append(prefix(cfg) | {"row_type": "H5a", "comparison": "MERRA-2 W1 against GloFAS v4 W1 (paired set-A mouths)", "kappa": kap,
                                   "kappa_lo": kb["lo"], "kappa_hi": kb["hi"], "spearman_logE": float(stats.spearmanr(logEa, logEb).statistic),
                                   "spearman_chi095": float(stats.spearmanr(prim.o[ia, prim.ix["chi_adj_095"]], g3.o[ib, g3.ix["chi_adj_095"]],
                                                                            nan_policy="omit").statistic),
                                   "n_paired": int(ib.size), "B_kappa": int(n)})
    for label, mem, gl in (("MERRA-2 W1 against GloFAS v4 W1", prim, members.get("S03")), ("ERA5 W2 against GloFAS v4 W2",
                                                                                         members.get("S02"), members.get("S04"))):
        if mem is None or gl is None:
            continue
        pm = mem.hyriv_index(gl.S.mouths["hyriv"])
        ok = pm >= 0
        ig, im = np.flatnonzero(ok), pm[ok]
        delta = gl.o[ig, gl.ix["chi_adj_095"]] - mem.o[im, mem.ix["chi_adj_095"]]
        g = R.rng_for(R.MASTER_SEED, R.PHASE["P2"], ctx.primary_cint, R.KIND["PERM"], 0, 41 if gl.cfg.window == "W1" else 42)
        did = I.did_flag_permutation(delta, gl.S.mouths["dam_flag"][ig], gl.S.mouths["upland_km2"][ig], gl.S.mouths["dor"][ig], g, ctx.B_perm)
        strata = ";".join("stratum %d: %d mouths" % (s, int(np.sum(did["strata"] == s))) for s in np.unique(did["strata"]))
        rows.append(prefix(gl.cfg) | {"row_type": "H5b", "comparison": label + " (Delta = chi_GloFAS(0.95) - chi_member(0.95), adjusted)",
                                      "delta_flagged_mean": did["delta_flagged_mean"], "delta_unflagged_mean": did["delta_unflagged_mean"],
                                      "did_coef": did["did_coef"], "did_p_perm": did["did_p_perm"], "did_p_perm_two_sided": did["did_p_perm_two_sided"],
                                      "n_flagged": did["n_flagged"], "n_unflagged": did["n_unflagged"], "strata": strata,
                                      "n_paired": int(ig.size), "did_scheme": did["scheme"], "B_perm": did["B"]})
    return rows


# ------------------------------------------------------------------------------------------------ power study (4.3)
def power_rows(ctx, run):
    """Power study rows of spec 4.3 for ONE configuration (audit fix A8): 100 injections per effect size run against this run's own
    N1 null distribution, its own centroid lags and its own series, so the member and window columns of p2_power_v1.csv are those of
    the configuration. Returns [] when the run carries no null ensemble."""
    S, cfg = run.S, run.cfg
    n1 = run.n1k
    if not n1 or run.null.get(n1) is None:
        ctx.log("power study skipped for %s: the run carries no null ensemble" % cfg.config_id)
        return []
    null_T = run.c(run.null[n1], "T")
    lc = run.o[:, run.ix["lc"]].astype(np.int64)
    aux = C.fresh(os.path.join(ctx.cache, "p2_power_aux_%s_v1.npz" % cfg.config_id))
    np.savez_compressed(aux, null_T=null_T, lc=lc, hyriv=S.mouths["hyriv"])
    seas = [s for s in (I.CONTRAST_SEAS + ("Marmara",)) if s in set(S.mouths["sea"].tolist())]
    scopes = ["national"] + seas
    targets = list(I.POWER_TARGETS)
    Bp = len(targets) * ctx.n_inj
    A = ctx.engine("p2_power", "INJECT", S, cfg, Bp, "POWER", level_var=cfg.level_dep, B_secondary=ctx.B_sec, targets=targets,
                   n_inj=ctx.n_inj, n_full=ctx.n_full, B_power_full=ctx.B_power_full, scopes=scopes, aux_path=aux,
                   aux_sha256=R.file_record(aux)["sha256"], kind_seed="INJECT")
    rows = []
    for e, t in enumerate(targets):
        blk = A[e * ctx.n_inj:(e + 1) * ctx.n_inj]
        for si, scope in enumerate(scopes):
            x = blk[:, si, :]
            ach = x[:, 4]
            ver = x[:ctx.n_full, 5]
            full = x[:ctx.n_full, 6]
            rows.append(prefix(cfg) | {"effect_tau": t, "scope": scope, "n_injections": ctx.n_inj,
                                       "achieved_tau_mean": float(np.nanmean(ach)) if np.isfinite(ach).any() else np.nan,
                                       "achieved_tau_sd": float(np.nanstd(ach, ddof=1)) if np.isfinite(ach).sum() > 1 else np.nan,
                                       "det_bh_global": float(np.nanmean(x[:, 0])), "det_count_test": float(np.nanmean(x[:, 1])),
                                       "det_pooled_E": float(np.nanmean(x[:, 2])), "det_g2_a": float(np.nanmean(x[:, 3])),
                                       "verification": float(np.nanmean(ver)) if np.isfinite(ver).any() else np.nan,
                                       "verification_n": int(ctx.n_full), "det_g2_a_full": float(np.nanmean(full)) if np.isfinite(full).any() else np.nan,
                                       "B_null": int(null_T.shape[0]), "B_null_full": int(ctx.B_power_full if ctx.n_full else 0)})
    return rows


# ------------------------------------------------------------------------------------------------ sensitivity rows (4.8)
# The statistics of the materiality rule of spec 4.8 in row order, with their kind and the null family they use (V1, 14 September
# 2026): the pooled log excess ratio and the BH-significant share are read for the N1-kind null (N1, or N2 under S27) and for the
# N3-kind null (N3 with the configuration's n3_variant, or N3b under S28), so a sensitivity of the null factor can move a row.
SENSITIVITY_STATISTICS = (("pooled_E", "ratio", "n1"), ("pooled_tau_adj", "tau", ""), ("bh_share_N1", "share", "n1"),
                          ("pooled_E_storm", "ratio", "n3"), ("bh_share_N3", "share", "n3"))


def summaries(run, ms, B_sec):
    """Sea summaries of the materiality rule of spec 4.8 with their replicate arrays: pooled E against the N1-kind null (spec form,
    bootstrap with the null mean fixed and +0.5 offsets), pooled adjusted tau at l_c (b < B_secondary) and the BH-significant share
    under the N1-kind null; V1 (14 September 2026): pooled E_storm against the N3-kind null mean with the same bootstrap replicates
    and the BH-significant share under the N3-kind null, for every run that carries an N3-kind null (N3 with its n3_variant, or N3b).
    Returns {scope: {statistic: (value, replicate array or None)}}."""
    out = {}
    T = run.o[:, run.ix["T"]]
    TB = run.c(run.boot, "T")
    tauB = run.c(run.boot[:B_sec], "tau_adj_lc")
    for scope in ("national",) + SEA_ORDER:
        mask = run.scope_mask(scope)
        if mask.sum() == 0 or not (run.n1k or run.n3k):
            continue
        st = {}
        if run.n1k:
            st["pooled_E"] = (I.pooled_excess(T, ms["N1_mean"], run.w, mask), pooled_boot(run, TB, ms["N1_mean"], mask))
            st["pooled_tau_adj"] = (wmean(run.o[:, run.ix["tau_adj_lc"]], run.w, mask),
                                    np.array([wmean(tauB[b], run.w, mask) for b in range(tauB.shape[0])]))
            st["bh_share_N1"] = (float(np.mean(ms["N1_bh"][mask])), None)
        if run.n3k:
            st["pooled_E_storm"] = (I.pooled_excess(T, ms["N3_mean"], run.w, mask), pooled_boot(run, TB, ms["N3_mean"], mask))
            st["bh_share_N3"] = (float(np.mean(ms["N3_bh"][mask])), None)
        out[scope] = st
    return out


def sensitivity_rows(prim_sum, run, run_sum, rerun, B_used):
    """Rows of p2_sensitivity_v1.csv and the verdicts of the materiality rule (spec 4.8) for one sensitivity run against the primary:
    one row per scope and per statistic of SENSITIVITY_STATISTICS present in both summaries (V1: the storm-scale statistics too)."""
    rows, verdicts = [], []
    paired = run.cfg.window == R.PRIMARY.window and run.cfg.resampling_unit == R.PRIMARY.resampling_unit
    for scope, st in run_sum.items():
        if scope not in prim_sum:
            continue
        for stat, kind, null_family in SENSITIVITY_STATISTICS:
            if stat not in st or stat not in prim_sum[scope]:
                continue
            pv, pb = prim_sum[scope][stat]
            sv, sb = st[stat]
            v = R.sensitivity_verdict(kind, pv, sv, pb, sb, paired)
            v.update({"statistic": stat, "scope": scope})
            verdicts.append(v)
            null_kind = run.n1k if null_family == "n1" else (run.n3k if null_family == "n3" else "")
            rows.append(prefix(run.cfg) | {"factor": run.cfg.factor, "level": run.cfg.level, "statistic": stat, "scope": scope, "primary": pv,
                                           "sensitivity": sv, "diff": v.get("diff"), "diff_lo": v.get("lo"), "diff_hi": v.get("hi"),
                                           "diff_scale": "log ratio" if kind == "ratio" else ("tau" if kind == "tau" else "share"),
                                           "rule": v["rule"], "material": int(bool(v["material"])), "B_used": B_used, "rerun": int(rerun),
                                           "paired": int(paired), "B_common": v.get("B_common", ""), "null_kind": null_kind or "",
                                           "n3_variant": getattr(run.cfg, "n3_variant", "per_replicate")})
    return rows, verdicts


# ------------------------------------------------------------------------------------------------ main
def parse(argv):
    ap = argparse.ArgumentParser(description="P2 dependence driver (spec 4.1 to 4.3, 4.7, 4.8; D9 gate)")
    ap.add_argument("--series", required=True)
    ap.add_argument("--config", default="S00")
    for name in ("--B-null", "--B-boot", "--B-secondary", "--B-screen", "--N-inner", "--workers", "--n-inj", "--n-full", "--B-power-full"):
        ap.add_argument(name, type=int, default=None)
    ap.add_argument("--B-perm", type=int, default=999)
    ap.add_argument("--chunk", type=int, default=100)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--stop-after-chunks", type=int, default=None)
    ap.add_argument("--power", action="store_true")
    ap.add_argument("--no-h4a", action="store_true")
    ap.add_argument("--no-inner", action="store_true")
    ap.add_argument("--no-rerun", action="store_true")
    ap.add_argument("--trial", action="store_true")
    ap.add_argument("--paper1-submitted", default=None)
    ap.add_argument("--out-root", default=None)
    ap.add_argument("--task", default="P2 dependence run (spec 4.1 to 4.3, 4.7, 4.8)")
    return ap.parse_args(argv)


def resolve_configs(text):
    if text.strip() == "all":
        cfgs = [c for c in R.sensitivity_grid() if c.phase in ("P2", "P2P3")]
    else:
        cfgs = [R.config_by_id(c.strip()) for c in text.split(",") if c.strip()]
    ids = [c.config_id for c in cfgs]
    return [c for c in cfgs if c.config_id != "S00"], ids


def main(argv=None):
    t_start = time.time()
    args = parse(sys.argv[1:] if argv is None else argv)
    logf = C.logger(LOGFILE)
    logf("=== %s start: series %s, configurations %s" % (VERSION, os.path.abspath(args.series), args.config))
    try:
        gate = R.gate_real_data(args.series, args.paper1_submitted, args.out_root, SCRIPT, logf)
    except R.GateError as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    k1 = R.load_plan()
    ctx = Ctx(args, gate, k1, logf)
    others, requested = resolve_configs(args.config)
    for c in others:
        if c.phase not in ("P2", "P2P3"):
            logf("configuration %s (phase %s) is not a P2 run; ignored by driver 79" % (c.config_id, c.phase))
    others = [c for c in others if c.phase in ("P2", "P2P3")]
    tables = {n: [] for n in ("p2_dependence_mouth_v1.csv", "p2_dependence_sea_v1.csv", "p2_dependence_month_v1.csv",
                              "p2_dependence_field_v1.csv", "p2_dependence_lag_v1.csv", "p2_dependence_trend_v1.csv",
                              "p2_dependence_rq5_v1.csv", "p2_power_v1.csv", "p2_sensitivity_v1.csv")}
    cfgs_run, B_used, power_ran = [R.PRIMARY], {}, []
    try:
        with R.EnginePool(ctx.workers) as pool:
            ctx.pool = pool
            prim = run_config(ctx, R.PRIMARY, "primary")
            prim.B_sec = ctx.B_sec
            ms = mouth_stats(prim)
            B_used["S00"] = dict(prim.B)
            tables["p2_dependence_mouth_v1.csv"] += mouth_rows(prim, ms, False, False)
            srows, sp = sea_rows(prim, ms, ctx.B_sec)
            tables["p2_dependence_sea_v1.csv"] += srows
            tables["p2_dependence_month_v1.csv"] += month_rows(prim, ctx.B_sec)
            tables["p2_dependence_field_v1.csv"] += field_rows(ctx, prim, ms, ctx.B_sec, sp)
            prim_sum = summaries(prim, ms, ctx.B_sec)
            members = {}
            for cid in MEMBER_IDS:
                cfg = R.config_by_id(cid)
                role = "member" if cid in requested else "observed_only"
                run = run_config(ctx, cfg, role)
                if run is None:
                    continue
                run.B_sec = ctx.B_sec
                members[cid] = run
                if role == "member":
                    cfgs_run.append(cfg)
                    B_used[cid] = dict(run.B)
                    msm = mouth_stats(run)
                    tables["p2_dependence_mouth_v1.csv"] += mouth_rows(run, msm, False, False)
                    rows_s, sp_m = sea_rows(run, msm, ctx.B_sec)
                    tables["p2_dependence_sea_v1.csv"] += rows_s
                    tables["p2_dependence_month_v1.csv"] += month_rows(run, ctx.B_sec)
                    tables["p2_dependence_field_v1.csv"] += field_rows(ctx, run, msm, ctx.B_sec, sp_m)
                    rows, _ = sensitivity_rows(prim_sum, run, summaries(run, msm, ctx.B_sec), False, run.B.get("BOOT"))
                    tables["p2_sensitivity_v1.csv"] += rows
            h4a = None
            if not args.no_h4a:
                h4a = run_config(ctx, R.config_by_id("S08"), "h4a")
                if h4a is not None:
                    h4a.B_sec = ctx.B_sec
            tables["p2_dependence_lag_v1.csv"] += lag_rows(ctx, prim, members)
            tables["p2_dependence_trend_v1.csv"] += trend_rows(ctx, prim, members, h4a)
            tables["p2_dependence_rq5_v1.csv"] += rq5_rows(ctx, prim, members)
            for cfg in others:
                if cfg.config_id in MEMBER_IDS:
                    continue
                run = run_config(ctx, cfg, "screen")
                if run is None:
                    tables["p2_sensitivity_v1.csv"].append(prefix(cfg) | {"factor": cfg.factor, "level": cfg.level, "statistic": "all",
                                                                          "scope": "all", "rule": ctx.skipped[-1]["reason"], "rerun": 0})
                    continue
                run.B_sec = ctx.B_sec
                cfgs_run.append(cfg)
                msr = mouth_stats(run)
                tables["p2_dependence_mouth_v1.csv"] += mouth_rows(run, msr, True, False)
                rows_s, sp_s = sea_rows(run, msr, ctx.B_sec)
                tables["p2_dependence_sea_v1.csv"] += rows_s
                tables["p2_dependence_field_v1.csv"] += field_rows(ctx, run, msr, ctx.B_sec, sp_s)
                rows, verdicts = sensitivity_rows(prim_sum, run, summaries(run, msr, ctx.B_sec), False, run.B.get("BOOT"))
                tables["p2_sensitivity_v1.csv"] += rows
                B_used[cfg.config_id] = {"screen": dict(run.B)}
                do_rerun, reasons = R.screen_and_rerun(verdicts, sp_s)
                logf("screening %s: rerun %s (%s)" % (cfg.config_id, do_rerun, "; ".join(reasons) if reasons else "no trigger"))
                if do_rerun and not args.no_rerun:
                    rr = run_config(ctx, cfg, "rerun")
                    rr.B_sec = ctx.B_sec
                    msr2 = mouth_stats(rr)
                    tables["p2_dependence_mouth_v1.csv"] += mouth_rows(rr, msr2, True, True)
                    rows_s2, sp_s2 = sea_rows(rr, msr2, ctx.B_sec)
                    tables["p2_dependence_sea_v1.csv"] += rows_s2
                    tables["p2_dependence_field_v1.csv"] += field_rows(ctx, rr, msr2, ctx.B_sec, sp_s2)
                    rows2, _ = sensitivity_rows(prim_sum, rr, summaries(rr, msr2, ctx.B_sec), True, rr.B.get("BOOT"))
                    tables["p2_sensitivity_v1.csv"] += rows2
                    B_used[cfg.config_id]["rerun"] = dict(rr.B)
                    B_used[cfg.config_id]["rerun_reasons"] = reasons
            if args.power:
                for prun in [prim] + [members[cid] for cid in MEMBER_IDS if cid in members]:
                    if not prun.n1k or prun.cfg.config_id in {q["config_id"] for q in power_ran}:
                        continue
                    rows_p = power_rows(ctx, prun)
                    if not rows_p:
                        continue
                    tables["p2_power_v1.csv"] += rows_p
                    power_ran.append({"config_id": prun.cfg.config_id, "member": prun.cfg.member, "window": prun.cfg.window,
                                      "null": prun.n1k, "B_null": int(prun.B.get(prun.n1k, 0)), "n_injections": ctx.n_inj,
                                      "n_full": ctx.n_full})
                logf("power study: %d configurations (%s)" % (len(power_ran), ", ".join("%s %s %s" % (q["config_id"], q["member"],
                                                                                                      q["window"]) for q in power_ran)))
    except R.EngineInterrupted as exc:
        logf("stopped (exit 3): %s" % exc)
        return 3
    except (R.ChunkMismatchError, R.ChunkExistsError, R.GateError) as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    inputs = dict(prim.S.inputs)
    ins = R.input_paths(prim.S.path)
    for key in ("hyriv_attrs", "mean_level_check"):
        if os.path.exists(ins[key]):
            inputs[key] = R.file_record(ins[key])
    summary = {"script": SCRIPT, "engine": ctx.engine_info, "B_used": B_used, "skipped": ctx.skipped, "workers": ctx.workers,
               "k1_as_plan": ctx.k1_as_plan, "runtime_s": time.time() - t_start, "n_mouths_primary": prim.S.m, "n_days_primary": prim.S.nd,
               "tau_null_file": getattr(prim, "tau_path", None), "tau_null_reused": ctx.tau_reused}
    spath = C.fresh(os.path.join(ctx.cache, "p2_run_summary_v1.json"))
    with open(spath, "w", encoding="utf-8") as f:
        json.dump(R._json_safe(summary), f, indent=1)
    args_d = {k: v for k, v in vars(args).items()}
    extra = {"k1_as_plan": ctx.k1_as_plan, "B_counts_applied": {"B_null": ctx.B_null, "B_boot": ctx.B_boot, "B_secondary": ctx.B_sec,
                                                                "B_screen": ctx.B_screen, "N_inner": ctx.N_inner, "B_perm": ctx.B_perm,
                                                                "n_inj": ctx.n_inj, "n_full": ctx.n_full, "B_power_full": ctx.B_power_full},
             "levers_applied": {"p2_secondary_b199": "depth full for b < %d, nj beyond" % ctx.B_sec},
             "engine": ctx.engine_info, "skipped_configurations": ctx.skipped, "run_summary": spath,
             "tau_null_file_for_P3": getattr(prim, "tau_path", None), "tau_null_reused": ctx.tau_reused, "one_cm_counts": R.one_cm_counts(ins["mean_level_check"], gate),
             "power_configurations": power_ran, "moving_windows": R.OPEN_DEFAULTS["moving_windows"],
             "trend_mouth_rows": R.OPEN_DEFAULTS["trend_mouth_rows"], "power_coverage": R.OPEN_DEFAULTS["power_coverage"],
             "phase": "P2"}
    table_extra = {
        "p2_sensitivity_v1.csv": {
            "sensitivity_rows_complete": False,
            "configs_included": sorted({str(r.get("config_id", "")) for r in tables["p2_sensitivity_v1.csv"]}),
            "completeness_note": "the P2 rows of this run only; driver 80 writes the same table again with the P2 rows plus the P3 "
                                 "rows and sensitivity_rows_complete true (audit fix A11)",
            "sensitivity_statistics": R.OPEN_DEFAULTS["sensitivity_statistics"],
            "statistics_written": sorted({str(r.get("statistic", "")) for r in tables["p2_sensitivity_v1.csv"]})},
        "p2_dependence_field_v1.csv": {"field_test_primary_form": R.OPEN_DEFAULTS["field_test_primary_form"]},
        "p2_dependence_trend_v1.csv": {"moving_windows": R.OPEN_DEFAULTS["moving_windows"],
                                       "mouth_row_configurations": ["S00"] + [c for c in TREND_MEMBER_IDS if c in members]},
        "p2_power_v1.csv": {"power_configurations": power_ran, "power_coverage": R.OPEN_DEFAULTS["power_coverage"]},
    }
    written = []
    for name, rows in tables.items():
        if not rows:
            continue
        meta = R.base_meta(SCRIPT, VERSION, args.task, gate, k1, cfgs_run, B_used, args_d, inputs, t_start, ctx.workers, extra)
        meta.update(table_extra.get(name, {}))
        written.append(R.write_table(rows, name, meta, gate.out_root, gate, logf))
    logf("=== %s done in %.1f s: %d tables written (%s)" % (VERSION, time.time() - t_start, len(written),
                                                            ", ".join(os.path.basename(p) for p in written)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
