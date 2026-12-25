"""test_runner.py  Independent tests of p2lib/runner.py and of the driver gates (this study, compound flood drivers at the river mouths
of Türkiye).

Purpose
  The runner tests of the code design (review/p2_code_design_v2.md section 10 item 1): refusal of a real series without
  --paper1-submitted and of a valid flag that is malformed or in the future, the output root rule, structure equality of the synthetic
  series with the real file (the real file opened for structure only), the depth schedule and the K1 levers, refusal of a chunk whose
  seed or configuration differs, 1-worker against 2-worker identity, resume identity, the seed scheme, and the thin adapters of the
  runner (boot_calendar, sample_taus, power_rng_path, p3_build_samples).

Spec sections covered
  4.8 (grid), 4.9 and G1-5 (levers, seeds, chunks, workers), section 8 (D9 and G2 gates), design 2.5, 2.9, 2.10, 2.12 and 7.

Inputs
  A synthetic series written by the generator of code/82_p2_synthetic_bench.py under runner.BENCH_ROOT_DEFAULT (the session scratch
  folder while it exists, else the durable root bench/ inside the workspace), reused from ROOT/input when complete and otherwise
  generated into ROOT/runs/run_<RUNTAG>/input (verification-fix round); the real series is opened only through
  runner.inspect_structure (keys, dtypes, shapes, masks; never a value). No statistic of the real series is computed here, because a
  test needs a known truth (D9 itself is met from 11 September 2026, p2_config.D9).

Outputs
  Log: logs/p2lib_tests_runner.log (one line per check with its truth and result).

Usage
  cd <P2_ROOT>
  python -m pytest code/p2lib/tests/test_runner.py -q
  python code/p2lib/tests/test_runner.py                (standalone runner when pytest is absent)

Audit fix round (12 September 2026; previous version code/_prev/p2lib_tests_test_runner_pre_auditfix_2026-09-12.py)
  The real-input branch of the output root rule is now exercised (a real gate refused outside tables/ and accepted against a
  monkeypatched TABLES, so nothing is written into the project), the content check of the D9 gate is tested on a byte copy of a
  registered series (the registry is monkeypatched to this test's own synthetic series, so no real byte is copied), the durable
  bench root is tested, and the library rule that a missing Generator raises is checked.

Blocking-item round (12 September 2026; previous version code/_prev/p2lib_tests_test_runner_pre_blockingfix_2026-09-12.py)
  Four tests are added for the items closed in that round: the N3 reading of a configuration (B2, spec 4.3 primary and the S42
  sensitivity), the inner-null lever of plan K1 (B3), the P2 tables and P2 cache resolution of driver 80 with the refusal on a
  missing tau null (B1), and the D9 record in every meta (B6). The grid test now expects S01 to S42.

Records round (14 September 2026; previous version code/_prev/p2lib_tests_test_runner_pre_r8records_2026-09-14.py)
  test_output_root_rule checked the accepted root against the session root alone and failed in a later session, where ROOT follows
  the durable root; it now checks BENCH_ROOT_DEFAULT and the synthetic roots. test_bench_root_choice_and_scratch_override is added
  for R2 (driver 82 durable by default, --scratch, P2_SCRATCH and its refusal inside the workspace). test_inner_null_lever_of_plan_k1
  reads plan v3 (R4): the lever is unchanged, the v2 cost record is kept as superseded, and the corrected totals are checked for
  order and against the 48 h limit instead of asserting that the full schedule breaches it.

Verification-fix round (14 September 2026; previous version code/_prev/p2lib_tests_test_runner_pre_verifyfix_2026-09-14.py)
  Inputs and byte copy: series_path() regenerated ROOT/input/synthetic_series_20260912.npz and truth_20260912.json in place on every
  run, and the content check added a new 12.7 MB byte copy each run. The input is now reused when ROOT/input holds the complete set
  of generator files, and is otherwise generated into the run folder ROOT/runs/run_<RUNTAG>/input, never over an existing file; the
  byte copy is reused when an earlier copy carries the same SHA-256 as the series, and is otherwise written into the run folder.
  test_p2_roots_and_missing_tau_null writes its folder into the run folder and deletes nothing (v4 removed it with rmtree).
  New checks: test_sensitivity_rows_move_under_s42 (driver 79 with S00 and S42 on the synthetic series: the storm-scale rows of S42
  move while pooled E stays at diff 0, and a second invocation reuses the tau null file instead of writing an identical copy);
  test_p2_tables_side_by_side_layout (driver 80 resolves <root>/tables and <root>/cache, refuses missing P2 tables with exit 2);
  test_bench_acceptance_rules (the finite l_c correlation and the binomial false-discovery rule of driver 82 v5); the inner-null
  count gate in test_inner_null_lever_of_plan_k1. test_paper1_date_validation builds the future date with np.timedelta64 (NumPy
  deprecated adding a plain integer to a datetime64 of today).

Readiness record v2 (14 September 2026; previous version code/_prev/p2lib_tests_test_runner_pre_codereadyv2_2026-09-14.py)
  test_inner_null_lever_of_plan_k1 reads plan v4 (runner C1): the author's count of 12 September 2026 (50) is recorded in
  inner_null_schedule.author_decision with the reason as given, the headroom of the 48 h limit against the rerun share is recorded
  with the full schedule reaching the limit at a lower share than 50 of 1,000, a real P3 run with 50 passes the gate and one with
  1000 is refused, and plan v3 (no decision) is still refused. test_p3_sensitivity_schedule_and_tau_null_alignment is added for
  driver 80 v6 (C2): the primary P3 schedule keeps the K1 levers, a screened or rerun sensitivity runs the primary pair only without
  T_K and without the inner null, the rerun differs from the screening only in B_boot, and the tau null of a sensitivity is aligned
  by hyriv to its own mouths. The end-to-end run of the path (with a forced rerun and a P3 resume) is
  code/codeready_v2_2026-09-14/p3_sensitivity_smoke.py. No other test changed.

Gate G2 round (25 September 2026; previous version code/_prev/p2lib_tests_test_runner_prev_g2planv5.py)
  runner v7 reads plan v5 (code/p2_compute_plan_g1_v5_2026-09-25.json), which records the author's inner-null count of gate G2,
  1,000 of 1,000 (lever p3_inner_null_full). Three tests pinned plan v4, the count 50 or the lever name p3_inner_null_b50 through
  the default plan and are updated: test_inner_null_lever_of_plan_k1 checks plan v5 and 1,000 as the default plan (author_decision
  of 2026-09-25, the v4 schedule and the v4 cost records kept inside v5, the v5 full-schedule totals inside 48 h), keeps every v4
  assertion by loading plan v4 explicitly (lever p3_inner_null_b50, 50 of 1,000, its recorded decision of 2026-09-12, the headroom
  of the 48 h limit, the gate passing 50 and refusing 1000 on v4) and plan v3 (no decision, refused), and checks the gate on v5 (a
  real run with 1000 passes, 50 is refused); test_d9_record_reaches_every_meta expects the v5 lever in a meta built from the default
  plan and the v4 lever in a meta built from plan v4; test_p3_sensitivity_schedule_and_tau_null_alignment takes B_inner_boot from
  the default plan (1000) for the primary P3 schedule and keeps the v4 case (50) beside it. No other test changed.

Created 12 September 2026 (P2 code build, drivers).
"""
import csv
import glob
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True                                     # audit fix: no .pyc inside the workspace
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import numpy as np

_CODE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402
import p2lib  # noqa: E402
from p2lib import runner as R  # noqa: E402
from p2lib import events as E  # noqa: E402
from p2lib import inference as I  # noqa: E402
from p2lib import common_events as CE  # noqa: E402
from p2lib import common_jrp as CJ  # noqa: E402

LOG = C.logger(C.LOGS + "/p2lib_tests_runner.log")
ROOT = R.BENCH_ROOT_DEFAULT + "/tests_runner"      # B7b: the durable bench root when the session scratch folder is gone
RUNTAG = time.strftime("%Y%m%d_%H%M%S")           # a fresh cache folder per run: chunks are never overwritten or deleted
RUN_DIR = os.path.join(ROOT, "runs", "run_%s" % RUNTAG)     # verification-fix round: the files one run writes, never over another run
SEED = 20260912
GENERATOR_FILES = ("synthetic_series_%d.npz" % SEED, "truth_%d.json" % SEED, "p2_outlets_master_v4.csv", "p2_tide_p99_v1.csv",
                   "p2_mean_level_check_v1.csv", "hydrorivers_tr_bbox_attrs.csv", "p2_gesla_gauges_v1.csv", "surge_gesla_v2.npz",
                   "events_reaches.csv")
_STATE = {}


def _cache(name):
    return os.path.join(ROOT, "out", "cache_%s_%s" % (name, RUNTAG))


def _bench_module():
    if "bench" not in _STATE:
        path = C.CODE + "/82_p2_synthetic_bench.py"
        spec = importlib.util.spec_from_file_location("p2_bench_82", path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["p2_bench_82"] = mod
        spec.loader.exec_module(mod)
        _STATE["bench"] = mod
    return _STATE["bench"]


def series_path():
    """The synthetic series of the generator. Verification-fix round: reused from ROOT/input when every generator file is there (the
    generator is never run over an existing input, whose bytes would change through the creation time in its meta); otherwise
    generated into RUN_DIR/input, a folder of this run only."""
    if "series" not in _STATE:
        inp = os.path.join(ROOT, "input")
        if all(os.path.isfile(os.path.join(inp, f)) for f in GENERATOR_FILES):
            sp, tp = os.path.join(inp, GENERATOR_FILES[0]), os.path.join(inp, GENERATOR_FILES[1])
            state = "reused"
        else:
            inp = os.path.join(RUN_DIR, "input")
            sp, tp = _bench_module().generate(SEED, inp)
            state = "generated"
        _STATE["series"], _STATE["truth"], _STATE["input_state"] = sp, tp, state
        LOG("synthetic input %s: %s" % (state, sp))
    return _STATE["series"]


def check(name, truth, result, ok):
    LOG("%-46s truth: %-60s result: %-60s %s" % (name, truth, result, "ok" if ok else "FAIL"))
    assert ok, "%s: truth %s, result %s" % (name, truth, result)


# ------------------------------------------------------------------------------------------------ gates (D9, G2)
def test_gate_refuses_real_series_without_flag():
    for path in R.REAL_SERIES:
        try:
            R.gate_real_data(path, None, None, "test_runner")
            raise AssertionError("the gate accepted a real series without the flag")
        except R.D9GateError:
            pass
    try:
        R.load_series(R.REAL_SERIES[0], R.PRIMARY, "P2")
        raise AssertionError("load_series read a real series without the gate")
    except R.D9GateError:
        pass
    check("gate refuses the real series", "D9GateError from gate_real_data and load_series", "raised for %d registered paths" % len(R.REAL_SERIES), True)


def test_paper1_date_validation():
    bad = ["20260911", "2026-13-01", "2026-09-31", (np.datetime64("today", "D") + np.timedelta64(1, "D")).astype(str), "", None,
           "2026-9-1"]
    for v in bad:
        try:
            R.validate_paper1_date(v)
            raise AssertionError("accepted %r" % (v,))
        except R.GateError:
            pass
    good = R.validate_paper1_date("2026-09-11")
    check("--paper1-submitted validation", "7 malformed or future values refused, 2026-09-11 accepted", good, good == "2026-09-11")


def test_output_root_rule():
    sp = series_path()
    for bad in (None, C.TABLES, C.P2 + "/cache", os.path.join(C.TABLES, "sub")):
        try:
            R.gate_real_data(sp, None, bad, "test_runner")
            raise AssertionError("accepted out-root %r for a synthetic input" % (bad,))
        except R.OutputRootError:
            pass
    g = R.gate_real_data(sp, None, ROOT + "/out", "test_runner")
    # R2 (14 September 2026): ROOT follows BENCH_ROOT_DEFAULT, which is the durable root in a later session, so the accepted root is
    # checked against that default and against the synthetic roots, not against the session root alone
    ok = (not g.real) and R._inside(g.out_root, R.BENCH_ROOT_DEFAULT) and any(R._inside(g.out_root, r) for r in R.SYNTHETIC_ROOTS)
    check("output root rule", "synthetic outputs only under the synthetic roots (here %s)" % R.BENCH_ROOT_DEFAULT, g.out_root, ok)


def test_g2_gate():
    for v in ("nonsense", "go"):
        try:
            R.gate_g2(False, v)
            raise AssertionError("accepted %r" % v)
        except R.GateError:
            pass
    ok = R.gate_g2(False, None) is None and R.gate_g2(True, "GO") == "GO" and R.gate_g2(True, "REFRAME") == "REFRAME"
    try:
        R.gate_g2(True, None)
        raise AssertionError("a real P3 run passed without --g2-decision")
    except R.GateError:
        pass
    check("G2 gate", "real P3 needs GO or REFRAME, synthetic accepts None", "as defined", ok)


def test_driver_refuses_real_series_exit_2():
    """The drivers exit with code 2 on the real series without the flag (subprocess, no statistic computed)."""
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    outs = {}
    for script in ("79_p2_run_dependence.py", "80_p2_run_jrp.py", "81_p2_run_validation.py"):
        cmd = [sys.executable, C.CODE + "/" + script, "--series", R.REAL_SERIES[0], "--out-root", ROOT + "/out"]
        if script.startswith("80"):
            cmd += ["--p2-root", ROOT + "/out"]
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=C.P2)
        outs[script] = p.returncode
    check("drivers refuse the real series", "exit code 2 from 79, 80 and 81", outs, all(v == 2 for v in outs.values()))


# ------------------------------------------------------------------------------------------------ structure, configurations, seeds
def test_structure_equality_with_the_real_file():
    real = R.inspect_structure(R.REAL_SERIES[0])
    syn = R.inspect_structure(series_path())
    cmp = R.compare_structure(real, syn, 77, 20)
    check("structure of the synthetic series", "the keys, dtypes and ndim of series v2 (90 keys), shapes equal up to the mouth axis",
          "%d keys, %d mismatches" % (cmp["n_keys_other"], len(cmp["mismatches"])), cmp["ok"] and cmp["n_keys_other"] == cmp["n_keys_reference"])
    vals = [k for k, d in syn["keys"].items() if "values" in d]
    check("inspect_structure returns no values", "no value array in the result", "%d value entries" % len(vals), not vals)


def test_configuration_grid():
    g = R.sensitivity_grid()
    ids = [c.config_id for c in g]
    check("grid ids", "S01 to S42", "%s ... %s (%d)" % (ids[0], ids[-1], len(ids)), ids == ["S%02d" % k for k in range(1, 43)])
    ints = {c.config_id: c.config_int for c in g if c.phase not in ("H4b", "derived")}
    check("config_int distinct", "one integer per configuration that is run (the H4b marker S14 and the derived entries S31 to S34 are "
          "not runs)", "%d of %d distinct" % (len(set(ints.values())), len(ints)), len(set(ints.values())) == len(ints))
    twin = R.config_by_id("S09").config_int == R.config_by_id("S32").config_int
    check("S32 is the derived twin of S09", "the (Q, S) pair read from the primary replicates has the analysis fields of S09",
          "config_int equal %s" % twin, twin)
    p = R.PRIMARY
    same = R.RunConfig.from_dict(p.to_dict())
    check("config_int stable", "the same canonical JSON gives the same integer", same.config_int, same.config_int == p.config_int)
    k1 = R.load_plan()
    got = {cid: (R.planned_B(R.config_by_id(cid), "N1", k1), R.planned_B(R.config_by_id(cid), "BOOT", k1)) for cid in ("S00", "S01", "S02", "S15")}
    want = {"S00": (("full", 999), ("full", 1000)), "S01": (("screen", 199), ("screen", 199)), "S02": (("full", 999), ("full", 1000)),
            "S15": (("screen", 199), ("screen", 199))}
    check("plan K1 replicate counts", want, got, got == want)


def test_seed_scheme_and_depth_schedule():
    a = R.rng_for(R.MASTER_SEED, 2, 12345, 1, 7, 3).random(4)
    b = CJ.rng_for(R.MASTER_SEED, 2, 12345, 1, 7, 3).random(4)
    check("rng_for equals common_jrp.rng_for", "identical draws", "max |diff| %.1e" % np.max(np.abs(a - b)), np.array_equal(a, b))
    diff = R.rng_for(R.MASTER_SEED, 2, 12345, 1, 7, 4).random(4)
    check("seed path separates sub", "another sub gives other draws", "differs", not np.array_equal(a, diff))
    d = R.depth_schedule(999, 199)
    check("depth schedule", "full for b < 199, nj beyond", "%s ... %s (%d full)" % (d[0], d[-1], d.count("full")),
          d.count("full") == 199 and d[198] == "full" and d[199] == "nj")


# ------------------------------------------------------------------------------------------------ adapters
def test_boot_calendar_matches_resampled_calendar():
    S = _series()
    rng = np.random.default_rng(5)
    idx, ys = S.cal.boot_index(rng)
    bc, rc = R.boot_calendar(S.cal, idx, ys), CE.resampled_calendar(S.cal, idx, ys)
    same = all(np.array_equal(np.asarray(getattr(bc, a)), np.asarray(getattr(rc, a))) for a in ("yi", "start", "length", "didx", "month",
                                                                                                "years_drawn"))
    check("boot_calendar", "the attributes of common_events.resampled_calendar plus n1_index", "%s, ny %d" % (same, bc.ny),
          same and bc.nd == rc.nd and bc.ny == rc.ny and hasattr(bc, "n1_index"))


def test_sample_taus_equals_the_chain():
    S = _series()
    obs = E.mouth_chain(S.Q, S.H["S"], S.cal, R.PRIMARY, "full")
    tau = R.sample_taus(S.Q, S.H["S"], R.PRIMARY, S.cal.didx)
    d1 = np.nanmax(np.abs(tau[:, 0] - obs["tau_SH"]))
    d2 = np.nanmax(np.abs(tau[:, 1] - obs["tau_SQ"]))
    check("sample_taus", "tau_SH and tau_SQ of events.mouth_chain", "max |diff| %.1e, %.1e" % (d1, d2), d1 == 0 and d2 == 0)


def test_p3_build_samples_contract():
    S = _series()
    smp = R.p3_build_samples(S.Q[:, 0], S.H["TWLd"][:, 0], S.cal, R.PRIMARY, None)
    uH = float(E.col_quantile(S.H["TWLd"][:, :1], 0.95)[0])
    n_h = int(np.sum(np.isfinite(smp.SH).all(axis=1)))
    ok = (smp.SH.shape[1] == 2 and smp.SQ.shape[1] == 2 and abs(smp.uH - uH) < 1e-12 and smp.pairs.shape[1] == 3 and
          abs(smp.lam_SH - smp.SH.shape[0] / S.ny) < 1e-12 and smp.Q_series is not None and smp.H_win is not None and n_h == smp.SH.shape[0])
    check("p3_build_samples", "SampleSet (Q, H) columns, lam per water year, index pairs with the series", "n_SH %d, lam %.2f" %
          (smp.SH.shape[0], smp.lam_SH), ok)


def test_power_rng_path_reproduces_one_call():
    """Adapter 2: two single-injection calls with the mapped seed path give the rows of one call with n_inj = 2."""
    S = _series(mouths=6)
    cfg = R.PRIMARY
    obs = E.mouth_chain(S.Q, S.H["S"], S.cal, cfg, "full")
    null = np.stack([E.mouth_chain(S.Q, np.ascontiguousarray(S.H["S"][S.cal.n1_index(R.rng_for(R.MASTER_SEED, 2, 1, 1, b, 0))]), S.cal,
                                   cfg, "nj")["T"] for b in range(5)])
    opt = E.chain_options(cfg)
    series = {"Q": S.Q, "H": S.H["S"], "cal": S.cal, "aQ": E.pit_adjust(E.q_transform(S.Q), S.cal.didx, opt.half_window),
              "aH": E.pit_adjust(S.H["S"], S.cal.didx, opt.half_window), "lc": obs["lc"].astype(np.int64), "sea": S.mouths["sea"],
              "w": R.block_weights(S), "member": "merra2", "window": "W1"}
    cint = 4242
    full = I.power_study(series, cfg, null, targets=(0.10,), n_inj=2, n_full=0,
                         rng_path=lambda kind, b, sub=0: R.rng_for(R.MASTER_SEED, 2, cint, kind, b, sub), chain=None, B_full=0)
    parts = [I.power_study(series, cfg, null, targets=(0.10,), n_inj=1, n_full=0, rng_path=R.power_rng_path(cint, 2, j, 0), chain=None,
                           B_full=0) for j in (0, 1)]
    key = "det_g2_a"
    got = float(np.mean([p[0][key] for p in parts]))
    want = float(full[0][key])
    ach = float(np.mean([p[0]["achieved_tau_mean"] for p in parts]))
    check("power_rng_path", "the detection and achieved tau of one call with n_inj = 2", "%.4f against %.4f (tau %.4f against %.4f)" %
          (got, want, ach, full[0]["achieved_tau_mean"]), got == want and abs(ach - full[0]["achieved_tau_mean"]) < 1e-12)


# ------------------------------------------------------------------------------------------------ engine
def _series(mouths=None):
    key = "series_obj_%s" % mouths
    if key not in _STATE:
        S = R.load_series(series_path(), R.PRIMARY, "P2")
        if mouths:
            S.Q = np.ascontiguousarray(S.Q[:, :mouths])
            S.H = {k: np.ascontiguousarray(v[:, :mouths]) for k, v in S.H.items()}
            S.mouths = {k: v[:mouths] for k, v in S.mouths.items()}
            S.cols = S.cols[:mouths]
        _STATE[key] = S
    return _STATE[key]


def _spec(S, gate, chunk=8, B_secondary=6):
    return R.make_spec("p2_chain", "N1", S, R.PRIMARY, gate, "P2", R.PRIMARY.config_int, chunk=chunk, level_var="S",
                       B_secondary=B_secondary, label="N1test")


def test_engine_worker_identity_resume_and_refusals():
    S = _series()
    gate = R.gate_real_data(series_path(), None, ROOT + "/out", "test_runner")
    spec = _spec(S, gate)
    B = 16
    out = {}
    t0 = time.time()
    for w in (2, 1):
        with R.EnginePool(w) as pool:
            A, info = R.run_replicates(pool, spec, B, _cache("w%d" % w), resume=False)
        out[w] = A
    check("1-worker against 2-worker identity", "byte-identical replicate arrays", "shape %s, %.1f s" % (out[2].shape, time.time() - t0),
          out[1].tobytes() == out[2].tobytes())
    cd = _cache("resume")
    with R.EnginePool(2) as pool:
        try:
            R.run_replicates(pool, spec, B, cd, resume=False, budget={"remaining": 1})
            raise AssertionError("the budget did not stop the engine")
        except R.EngineInterrupted:
            pass
        A2, info2 = R.run_replicates(pool, spec, B, cd, resume=True)
    check("checkpoint resume", "the interrupted run resumed gives the uninterrupted arrays", "reused %d of %d chunks" %
          (info2["reused"], info2["chunks"]), A2.tobytes() == out[2].tobytes() and info2["reused"] >= 1)
    bad = dict(spec)
    bad["seed_config_int"] = spec["seed_config_int"] + 1
    bad["spec_hash"] = R.spec_hash(bad)
    try:
        R.verify_chunk(R.chunk_path(cd, spec, 0, 0, 8), bad, 0, 8)
        raise AssertionError("a chunk of another seed was accepted")
    except R.ChunkMismatchError:
        pass
    try:
        with R.EnginePool(1) as pool:
            R.run_replicates(pool, spec, B, cd, resume=False)
        raise AssertionError("an existing chunk was overwritten")
    except R.ChunkExistsError:
        pass
    check("chunk refusals", "a chunk of another seed and an existing chunk without --resume are refused", "both refused", True)


def test_depth_and_lever_in_the_engine():
    S = _series()
    gate = R.gate_real_data(series_path(), None, ROOT + "/out", "test_runner")
    spec = _spec(S, gate, chunk=8, B_secondary=6)
    with R.EnginePool(1) as pool:
        A, info = R.run_replicates(pool, spec, 16, _cache("depth"), resume=True)
    cols = E.ReplicateResult.columns(-3, 10, S.ny)
    tau = A[:, :, cols.index("tau_adj_lc")]
    nj = A[:, :, cols.index("NJ")]
    ok = np.isfinite(tau[:6]).any() and not np.isfinite(tau[6:]).any() and np.isfinite(nj).all()
    check("lever p2_secondary_b199 in the engine", "secondary statistics for b < 199 only, N_J in every replicate",
          "full %d of %d replicates" % (int(np.sum(info['depth'])), len(info["depth"])), ok and sum(info["depth"]) == 6)


# ------------------------------------------------------------------------------------------------ writers
def test_write_table_rules():
    gate = R.gate_real_data(series_path(), None, ROOT + "/out", "test_runner")
    rows = [{"config_id": "S00", "member": "merra2", "window": "W1", "mouth_set": "set_a", "resampling_unit": "water", "station": "p1",
             "level_var": "S", "scope": "national", "n_mouths": 3, "E_pooled": 1.25}]
    meta = {"script": "test_runner", "note": "synthetic check"}
    p = R.write_table(rows, "p2_dependence_sea_v1.csv", meta, ROOT + "/out", gate)
    with open(p, encoding="utf-8") as f:
        head = f.readline().strip().split(",")
    ok_cols = head[:8] == R.PREFIX + ["scope"]
    real_gate = R.GateRecord(True, R.REAL_SERIES[0], "2026-09-11", C.TABLES, "now")
    try:
        R.write_table(rows, "p2_dependence_sea_v1.csv", meta, C.TABLES, gate)
        raise AssertionError("a synthetic run wrote into tables/")
    except R.OutputRootError:
        pass
    # audit fix: the real-input branch (real outputs go to tables/ only). The refusals need no monkeypatch; the accepted case runs
    # against a monkeypatched C.TABLES, so the test still writes nothing into the project.
    for bad in (ROOT + "/out", R.BENCH_ROOT_DURABLE, C.P2 + "/cache"):
        try:
            R.write_table(rows, "p2_dependence_sea_v1.csv", meta, bad, real_gate)
            raise AssertionError("a real run wrote outside tables/: %s" % bad)
        except R.OutputRootError:
            pass
    tmp_tables = os.path.join(ROOT, "out", "tables_monkeypatched_%s" % RUNTAG)
    os.makedirs(tmp_tables, exist_ok=True)
    keep_tables = C.TABLES
    try:
        C.TABLES = tmp_tables
        pr = R.write_table(rows, "p2_dependence_sea_v1.csv", meta, tmp_tables, real_gate)
    finally:
        C.TABLES = keep_tables
    ok_real = os.path.exists(pr) and R._inside(pr, tmp_tables) and not R._inside(pr, keep_tables)
    ok_cols = ok_cols and ok_real
    try:
        R.check_no_dashes("an en dash \u2013 here", "check")
        raise AssertionError("the dash check passed")
    except ValueError:
        pass
    check("write_table", "schema order, tables/ refused for a synthetic input, a real input refused outside tables/ and accepted "
          "inside it, no U+2013 or U+2014", "%s, %d columns, real branch %s" % (os.path.basename(p), len(head), ok_real), ok_cols)


def test_gate_content_check_on_a_byte_copy():
    """Audit fix A1: the D9 gate classifies by content as well as by path. The registry is monkeypatched to this test's own synthetic
    series, so no byte of the real series is copied anywhere."""
    sp = series_path()
    want = R.file_record(sp)
    copy = None
    for cand in sorted(glob.glob(os.path.join(ROOT, "input", "copy_of_a_registered_series_*.npz")) +
                       glob.glob(os.path.join(ROOT, "runs", "run_*", "copy_of_a_registered_series_v1.npz"))):
        if os.path.getsize(cand) == want["bytes"] and R.file_record(cand)["sha256"] == want["sha256"]:
            copy = cand                # verification-fix round: an earlier copy with the same bytes is reused, not copied again
            break
    if copy is None:
        copy = os.path.join(RUN_DIR, "copy_of_a_registered_series_v1.npz")
        os.makedirs(RUN_DIR, exist_ok=True)
        shutil.copyfile(sp, copy)      # written only into this run's folder, never over an existing file
    keep = R.REAL_SERIES
    try:
        R.REAL_SERIES = (sp,)
        assert R.matches_registered_series(copy) == os.path.abspath(sp), "the content check missed a byte copy"
        assert R.matches_registered_series(sp) is None, "a registered series matched itself"
        try:
            R.gate_real_data(copy, None, ROOT + "/out", "test_runner")
            raise AssertionError("the gate accepted a byte copy of a registered series without --paper1-submitted")
        except R.D9GateError:
            pass
        rec = R.gate_real_data(copy, "2026-09-11", C.TABLES, "test_runner")
        ok = bool(rec.real) and rec.content_match == os.path.abspath(sp)
    finally:
        R.REAL_SERIES = keep
        R._UNLOCKED.clear()
    check("D9 gate content check", "a byte copy of a registered series is refused without the flag and recorded with it",
          "refused, content_match recorded %s" % ok, ok)


def test_durable_bench_root():
    """Audit fix A2: p2_config.BENCH is a writable synthetic root beside SCRATCH/p2bench and tests/fixtures; tables/ stays refused."""
    sp = series_path()
    root = os.path.join(R.BENCH_ROOT_DURABLE, "tests_runner_%s" % RUNTAG)
    g = R.gate_real_data(sp, None, root, "test_runner")
    ok = (not g.real) and R._inside(g.out_root, R.BENCH_ROOT_DURABLE) and R.is_synthetic_path(os.path.join(root, "series.npz"))
    ok = ok and len(R.SYNTHETIC_ROOTS) == 3 and not os.path.exists(root)
    check("durable bench root", "p2_config.BENCH accepted as a synthetic out-root, nothing written", g.out_root, ok)


def test_bench_root_choice_and_scratch_override():
    """R2 (14 September 2026): driver 82 writes under the durable root p2_config.BENCH by default and under SCRATCH/p2bench only with
    --scratch, which is refused when the scratch folder is missing; p2_config takes a later session's scratch folder from P2_SCRATCH
    and refuses one inside the workspace. Nothing is written: bench_run_root only names a folder, and the p2_config checks run in
    child interpreters with -B."""
    import argparse
    mod = _bench_module()
    ns = lambda **kw: argparse.Namespace(**dict(dict(seed=20260912, out=None, scratch=False, durable=False), **kw))  # noqa: E731
    default = mod.bench_run_root(ns())
    legacy = mod.bench_run_root(ns(durable=True))
    ok_default = R._inside(default, R.BENCH_ROOT_DURABLE) and R._inside(legacy, R.BENCH_ROOT_DURABLE) and not os.path.exists(default)
    check("82 default run root", "under p2_config.BENCH with and without --durable", default, ok_default)
    if os.path.isdir(C.SCRATCH):
        scr = mod.bench_run_root(ns(scratch=True))
        ok_scr = R._inside(scr, R.BENCH_ROOT)
        check("82 --scratch run root", "under SCRATCH/p2bench while the scratch folder exists", scr, ok_scr)
    keep = C.SCRATCH
    try:
        C.SCRATCH = keep + "_missing_for_test_runner_%s" % RUNTAG
        try:
            mod.bench_run_root(ns(scratch=True))
            refused = False
        except mod.BenchRootError:
            refused = True
    finally:
        C.SCRATCH = keep
    check("82 --scratch without a scratch folder", "BenchRootError", "raised" if refused else "not raised", refused)
    both = False
    try:
        mod.bench_run_root(ns(scratch=True, durable=True))
    except mod.BenchRootError:
        both = True
    check("82 --scratch with --durable", "BenchRootError", "raised" if both else "not raised", both)
    probe = "import sys; sys.dont_write_bytecode = True; sys.path.insert(0, %r); import p2_config as C; print(C.SCRATCH); " \
            "print(C.SCRATCH_SOURCE)" % C.CODE
    outside = os.path.dirname(C.TOOL_CACHE_ROOT).replace("\\", "/") + "/p2_later_session_probe_%s" % RUNTAG
    env = dict(os.environ, P2_SCRATCH=outside, PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    r1 = subprocess.run([sys.executable, "-B", "-c", probe], capture_output=True, text=True, env=env, timeout=120)
    lines = r1.stdout.strip().splitlines()
    ok1 = r1.returncode == 0 and len(lines) >= 2 and lines[-2] == outside and "P2_SCRATCH" in lines[-1] and not os.path.exists(outside)
    check("P2_SCRATCH names a later session's scratch folder", outside, lines[-2:] if lines else r1.stderr[-200:], ok1)
    env["P2_SCRATCH"] = C.P2 + "/bench/not_a_scratch_folder"
    r2 = subprocess.run([sys.executable, "-B", "-c", probe], capture_output=True, text=True, env=env, timeout=120)
    ok2 = r2.returncode != 0 and "P2_SCRATCH must lie outside" in r2.stderr
    check("P2_SCRATCH inside the workspace refused", "ValueError at import", "exit %d" % r2.returncode, ok2)


def test_library_refuses_a_missing_generator():
    """Audit fix A7: the library raises instead of falling back to default_rng(0) when a caller passes rng=None, so a wiring mistake
    cannot seed every replicate identically without raising (spec 4.9, replicate-level seeding)."""
    MC, _ = R._p3_modules()
    U = np.random.default_rng(0).random((40, 2))
    raised = []
    for name, call in (("cvm_multiplier", lambda: MC.cvm_multiplier(U, "gumbel", 2.0, 10, None)),
                       ("cvm_parametric", lambda: MC.cvm_parametric(U, "gumbel", 2.0, 5, None)),
                       ("fit_pair", lambda: MC.fit_pair(np.zeros((40, 2)), None, None, {}, None))):
        try:
            call()
        except ValueError:
            raised.append(name)
    check("library seed discipline", "cvm_multiplier, cvm_parametric and fit_pair raise without a Generator", raised, len(raised) == 3)


def test_n3_variant_primary_and_sensitivity():
    """B2 (spec 4.3): the primary N3 draws one shift per replicate, shared by all water years, and the per-water-year draw is the
    named sensitivity S42. The truth is inference.Calendar.n3_index on the same seed, computed here for both readings."""
    dates = np.arange(np.datetime64("1997-09-01"), np.datetime64("2023-09-01"))
    Y = dates.astype("datetime64[Y]").astype(np.int64) + 1970
    M = dates.astype("datetime64[M]").astype(np.int64) % 12 + 1
    D = (dates - dates.astype("datetime64[M]")).astype(np.int64) + 1
    cal = I.Calendar(np.where(M >= 9, Y, Y - 1), M, D)
    prim, sens = R.PRIMARY, R.config_by_id("S42")
    check("primary N3 reading", "per_replicate (N3_PER_YEAR False)", (prim.n3_variant, R.N3_PER_YEAR),
          prim.n3_variant == "per_replicate" and R.N3_PER_YEAR is False)
    check("S42 is the per-water-year sensitivity", ("null", "N3 shift per water year", "per_water_year"),
          (sens.factor, sens.level, sens.n3_variant),
          (sens.factor, sens.level, sens.n3_variant) == ("null", "N3 shift per water year", "per_water_year"))
    a = R.null_index(cal, "N3", np.random.default_rng(11), "W2", prim)
    a_truth, s_a = cal.n3_index(np.random.default_rng(11), per_year=False)
    b = R.null_index(cal, "N3", np.random.default_rng(11), "W2", sens)
    b_truth, s_b = cal.n3_index(np.random.default_rng(11), per_year=True)
    check("null_index N3 of the primary = one shift per replicate", "index of n3_index(per_year=False), s an integer",
          "equal %s, s %s" % (np.array_equal(a, a_truth), s_a), np.array_equal(a, a_truth) and isinstance(s_a, int))
    check("null_index N3 of S42 = one shift per water year", "index of n3_index(per_year=True), %d shifts" % cal.ny,
          "equal %s, shifts %d, differ %s" % (np.array_equal(b, b_truth), np.asarray(s_b).size, np.unique(s_b).size > 1),
          np.array_equal(b, b_truth) and np.asarray(s_b).size == cal.ny)
    check("the two readings give different null indices on the same seed", "not equal", "equal %s" % np.array_equal(a, b),
          not np.array_equal(a, b))
    check("the N3 reading is an analysis field, so the two configurations have different config_int",
          "S00 != S42", (prim.config_int, sens.config_int), prim.config_int != sens.config_int)
    meta = I.null_variants_meta(R.N3_PER_YEAR, R.N3B_RANDOM_GROUPS)
    check("null_variants_meta names the spec reading", "one shift per replicate", meta["N3"], "per replicate" in meta["N3"])


def test_inner_null_lever_of_plan_k1():
    """B3 and R4: the inner N1 null of the P3 bootstrap is a lever of plan K1 with its own count (50 of 1,000), not the full
    bootstrap. R4 (14 September 2026): plan v3 keeps the lever and records its cost measured again; the v2 record, which put the
    full schedule above the 48 h limit of spec 4.9 and D19, is kept inside v3 as superseded, and on the corrected cost both the lever
    and the full schedule fit the limit (the count is for the author, spec r8 pre-run decision 2). C1 (14 September 2026, readiness
    record v2): plan v4 records the author's count of 12 September 2026 (50) in inner_null_schedule.author_decision, so the gate
    passes a real run with 50 and refuses any other count; plan v3 on disk still records no decision and is still refused.
    G2 (25 September 2026): the default plan is v5, which records the author's count of gate G2, 1,000 of 1,000 (lever
    p3_inner_null_full); the gate passes a real run with 1000 on v5 and refuses 50. The v4 assertions are kept on plan v4, loaded
    explicitly (it still records 50), and plan v3 still records no decision."""
    class G:
        def __init__(self, real):
            self.real = real
    # ---------------------------------------------------------------- G2: plan v5 is the default plan, count 1,000
    k5 = R.load_plan()
    inner5 = k5["inner_null"]
    check("G2: default plan file read", "code/p2_compute_plan_g1_v5_2026-09-25.json", os.path.basename(k5["path"]),
          os.path.basename(k5["path"]) == "p2_compute_plan_g1_v5_2026-09-25.json"
          and os.path.normcase(os.path.abspath(R.PLAN_PATH)) == os.path.normcase(k5["path"]))
    check("G2: full inner-null count in plan v5", "p3_inner_null_full, B_inner_boot 1000 of 1,000, reduction factor 1.0, share 1.0",
          (inner5.get("lever"), k5["B_inner_boot"], inner5.get("reduction_factor"), inner5.get("share_of_bootstrap_replicates"),
           inner5.get("from_plan")),
          inner5.get("lever") == "p3_inner_null_full" and k5["B_inner_boot"] == 1000 and k5["B_inner_boot"] == k5["B_boot"]
          and inner5.get("reduction_factor") == 1.0 and inner5.get("share_of_bootstrap_replicates") == 1.0
          and inner5.get("from_plan") is True and "p3_inner_null_full" in k5["levers"])
    dec5 = inner5.get("author_decision") or {}
    check("G2: plan v5 records the author's count of gate G2", ("2026-09-25", 1000, "gate G2", "erratum"),
          (dec5.get("date"), dec5.get("B_inner_boot"), dec5.get("source"), str(dec5.get("corrects"))[:40]),
          dec5.get("date") == "2026-09-25" and dec5.get("B_inner_boot") == 1000 and "gate G2" in str(dec5.get("source"))
          and "erratum_plan_v4_inner_null_label_2026-09-24.md" in str(dec5.get("corrects")))
    with open(k5["path"], encoding="utf-8") as f:
        raw5 = json.load(f)
    with open(C.OUTPUTS["COMPUTE_PLAN_G1_V4"], encoding="utf-8") as f:
        raw4 = json.load(f)
    kept = {k: raw5["inner_null_schedule"].get(k) == raw4["inner_null_schedule"].get(k)
            for k in ("cost_correction_2026_09_14", "cost_update_2026_09_14", "rerun_share_headroom", "sources", "reason_v3", "status_v3")}
    kept_top = {k: raw5.get(k) == raw4.get(k) for k in ("replicate_counts_at_spec_values", "secondary_statistics_at_reduced_B",
                                                          "projected_wall_hours", "projected_wall_hours_with_inner_null",
                                                          "projected_wall_hours_with_inner_null_v4", "workers", "cv_threshold_grid",
                                                          "sensitivity_reruns", "decision", "plan_key")}
    check("G2: plan v5 keeps the v4 cost records, counts and projections unchanged", "all equal to plan v4", (kept, kept_top),
          all(kept.values()) and all(kept_top.values()))
    sv4 = raw5["inner_null_schedule"].get("schedule_v4") or {}
    check("G2: plan v5 keeps the v4 schedule and its mislabelled decision under labelled keys", ("p3_inner_null_b50", 50, "2026-09-12"),
          (sv4.get("lever"), sv4.get("B_inner_boot"), (raw5["inner_null_schedule"].get("author_decision_v4_as_recorded") or {}).get("date")),
          sv4.get("lever") == "p3_inner_null_b50" and sv4.get("B_inner_boot") == 50
          and (raw5["inner_null_schedule"].get("author_decision_v4_as_recorded") or {}).get("B_inner_boot") == 50
          and "not an author decision" in str(raw5["inner_null_schedule"].get("author_decision_v4_status")))
    ph5 = raw5.get("projected_wall_hours_with_inner_null_v5") or {}
    check("G2: v5 full-schedule totals from the v4 cost records, inside 48 h", "40.7 central, 42.15 upper, 41.04 and 42.43 with S42",
          (ph5.get("two_workers_full_schedule_on_accepted_K1_h"), ph5.get("two_workers_full_schedule_upper_on_accepted_K1_h"),
           ph5.get("two_workers_full_schedule_with_S42_at_20_percent_rerun_share_h")),
          ph5.get("two_workers_full_schedule_on_accepted_K1_h") == 40.7
          and ph5.get("two_workers_full_schedule_upper_on_accepted_K1_h") == 42.15
          and ph5.get("two_workers_full_schedule_with_S42_at_20_percent_rerun_share_h") == {"median_bench": 41.04, "highest_bench": 42.43}
          and ph5.get("limit_h") == 48.0 and ph5.get("within_limit_at_20_percent_rerun_share") is True
          and raw5.get("plan_version") == 5 and str(raw5.get("written", "")).startswith("2026-09-25"))
    real5 = R.gate_inner_null_count(G(True), k5, 1000, lambda m: None)
    refused50 = ""
    try:
        R.gate_inner_null_count(G(True), k5, 50, lambda m: None)
    except R.InnerNullCountAwaitingAuthor as exc:
        refused50 = str(exc)
    check("G2: on plan v5 a real P3 run with 1000 passes and 50 is refused", "1000 passes, 50 refused",
          (real5["state"][:44], refused50[:60] or "not raised"),
          "1000" in real5["state"] and "2026-09-25" in real5["state"] and bool(refused50) and "1000" in refused50)
    syn5 = R.gate_inner_null_count(G(False), k5, 1000, lambda m: None)
    check("G2: a synthetic run on plan v5 passes and records the author decision", "synthetic, author decision recorded",
          syn5["state"], syn5["real"] is False and "author decision recorded" in syn5["state"])
    # ---------------------------------------------------------------- plan v4, loaded explicitly: the v4 assertions kept
    k1 = R.load_plan(C.OUTPUTS["COMPUTE_PLAN_G1_V4"])
    inner = k1["inner_null"]
    check("plan file read (v4, explicit)", "code/p2_compute_plan_g1_v4_2026-09-14.json", os.path.basename(k1["path"]),
          os.path.basename(k1["path"]) == "p2_compute_plan_g1_v4_2026-09-14.json")
    check("inner-null lever present (v4)", "p3_inner_null_b50, B_inner_boot 50 of 1,000, reduction factor 20",
          (inner.get("lever"), k1["B_inner_boot"], inner.get("reduction_factor"), inner.get("from_plan")),
          inner.get("lever") == "p3_inner_null_b50" and k1["B_inner_boot"] == 50 and inner.get("reduction_factor") == 20.0
          and inner.get("from_plan") is True)
    check("the lever reduces the bootstrap share (v4)", "B_inner_boot < B_boot", (k1["B_inner_boot"], k1["B_boot"]),
          k1["B_inner_boot"] < k1["B_boot"])
    corr = inner["cost_correction_2026_09_14"]
    old = corr["superseded_v2_record"]["totals_h"]
    cen = corr["central"]
    check("v2 cost kept as superseded", "full schedule 53.79 h at 2 workers in the v2 record",
          old["full_schedule_1000"]["total_2_workers"], abs(old["full_schedule_1000"]["total_2_workers"] - 53.79) < 1e-9)
    lever_h = cen["lever_b50"]["total_2_workers_accepted_K1_projection_h"]
    full_h = cen["full_schedule_1000"]["total_2_workers_accepted_K1_projection_h"]
    base = k1["projected_wall_hours"]["two_workers_min_speedup_central"]
    check("corrected totals are ordered and inside the limit", "K1 <= lever <= full <= 48 h", (base, lever_h, full_h),
          base <= lever_h <= full_h <= 48.0)
    per = corr["inner_null_s_per_bootstrap_replicate_bench"]["quiet_runs"]
    check("the corrected cost rests on at least two quiet bench runs of 99 inner replicates", ">= 2 runs, each 10 to 60 s", per,
          len(per) >= 2 and all(10.0 <= v <= 60.0 for v in per))
    check("the inner null of 99 replicates is unchanged (D12)", 99, k1["N_inner"], k1["N_inner"] == 99)
    # V3 (verification-fix round): no real P3 run before the author decides the count
    class G:
        def __init__(self, real):
            self.real = real
    k1_v3 = R.load_plan(C.OUTPUTS["COMPUTE_PLAN_G1_V3"])
    check("plan v3 records no author decision on the count", None, k1_v3["inner_null"].get("author_decision"),
          k1_v3["inner_null"].get("author_decision") is None)
    dec = inner.get("author_decision") or {}
    check("C1: plan v4 records 50 as a decision of 12 September 2026 (not the author's: erratum of 24 September 2026)",
          ("2026-09-12", 50),
          (dec.get("date"), dec.get("B_inner_boot")), dec.get("date") == "2026-09-12" and dec.get("B_inner_boot") == 50
          and dec.get("B_inner_boot") == k1["B_inner_boot"] and "54.2 h" in str(dec.get("reason_as_given")))
    head = inner.get("rerun_share_headroom") or {}
    at_limit = {(r["count"], r["inner_null_cost"]): r["rerun_share_at_48h_limit"] for r in head.get("totals", [])}
    check("C1: headroom of the 48 h limit against the rerun share recorded, the full schedule reaching it first",
          "lever and full schedule inside 48 h at 20 %, full schedule reaches 48 h at a lower share",
          at_limit, bool(at_limit) and all(0.2 < v for v in at_limit.values())
          and at_limit[("full_schedule_1000", "highest_bench")] < at_limit[("lever_b50", "highest_bench")])
    syn = R.gate_inner_null_count(G(False), k1, 50, lambda m: None)
    check("inner-null count gate: a synthetic run passes and records the state", "state names the synthetic run", syn["state"][:40],
          syn["real"] is False and "synthetic" in syn["state"])
    refused = ""
    try:
        R.gate_inner_null_count(G(True), k1_v3, 50, lambda m: None)
    except R.InnerNullCountAwaitingAuthor as exc:
        refused = str(exc)
    check("inner-null count gate: a real P3 run is refused on a plan that records no decision (plan v3)", "InnerNullCountAwaitingAuthor",
          refused[:60] or "not raised", bool(refused) and "author" in refused)
    real_ok = R.gate_inner_null_count(G(True), k1, 50, lambda m: None)
    other = False
    try:
        R.gate_inner_null_count(G(True), k1, 1000, lambda m: None)
    except R.InnerNullCountAwaitingAuthor:
        other = True
    check("C1: on plan v4 a real P3 run with the author's count passes and any other count is refused", "50 passes, 1000 refused",
          (real_ok["state"][:40], other), "50" in real_ok["state"] and other)
    decided = dict(k1, B_inner_boot=1000, inner_null=dict(inner, B_inner_boot=1000, author_decision={"date": "2026-09-20",
                                                                                                    "B_inner_boot": 1000}))
    ok_dec = R.gate_inner_null_count(G(True), decided, 1000, lambda m: None)
    wrong = False
    try:
        R.gate_inner_null_count(G(True), decided, 50, lambda m: None)
    except R.InnerNullCountAwaitingAuthor:
        wrong = True
    check("inner-null count gate: a recorded decision passes only with the decided count", "1000 passes, 50 refused",
          (ok_dec["state"][:30], wrong), "1000" in ok_dec["state"] and wrong)


def test_p2_roots_and_missing_tau_null():
    """B1: driver 80 resolves the P2 tables and the P2 cache separately, and refuses a run whose P2 tau null is missing instead of
    dropping the copula admissibility test of spec 4.5. The real branch is checked without touching a real file: only the resolved
    folder names are compared with p2_config.TABLES and p2_config.CACHE."""
    path = C.CODE + "/80_p2_run_jrp.py"
    spec = importlib.util.spec_from_file_location("p2_driver_80", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["p2_driver_80"] = mod
    spec.loader.exec_module(mod)

    class A:
        def __init__(self, root=None, tab=None, cac=None):
            self.p2_root, self.p2_tables, self.p2_cache = root, tab, cac

    class G:
        def __init__(self, real):
            self.real = real
    lines = []
    tab, cac = mod.resolve_p2_roots(A(root="tables"), G(True), lines.append)
    check("real run: --p2-root tables resolves to tables/ and cache/", (C.TABLES, C.CACHE), (tab, cac),
          os.path.normcase(tab) == os.path.normcase(C.TABLES) and os.path.normcase(cac) == os.path.normcase(C.CACHE))
    syn = os.path.join(RUN_DIR, "p2roots")               # verification-fix round: inside this run's folder, nothing deleted
    os.makedirs(os.path.join(syn, "cache"), exist_ok=True)
    tab2, cac2 = mod.resolve_p2_roots(A(root=syn), G(False), lines.append)
    check("synthetic run: --p2-root <dir> resolves to <dir> and <dir>/cache", (syn, os.path.join(syn, "cache")), (tab2, cac2),
          os.path.normcase(tab2) == os.path.normcase(os.path.abspath(syn))
          and os.path.normcase(cac2) == os.path.normcase(os.path.abspath(os.path.join(syn, "cache"))))
    tab3, cac3 = mod.resolve_p2_roots(A(tab=syn, cac=os.path.join(syn, "cache")), G(True), lines.append)
    check("explicit --p2-tables and --p2-cache win on a real run", (syn, os.path.join(syn, "cache")), (tab3, cac3),
          os.path.normcase(tab3) == os.path.normcase(os.path.abspath(syn)))
    raised = ""
    try:
        mod.load_tau_null(os.path.join(syn, "cache"), R.PRIMARY, None, lines.append)
    except mod.TauNullMissing as exc:
        raised = str(exc)
    check("a missing P2 tau null is a hard error", "TauNullMissing naming the folder and the fix",
          raised[:60] or "no exception", bool(raised) and "admissibility" in raised)


def test_d9_record_reaches_every_meta():
    """B6: schedule D9 is met from 11 September 2026 (spec r7), p2_config.D9 records it and base_meta writes that record into every
    output meta beside the G0, G1 and G1R records, which keep the wording of their own gates."""
    check("p2_config.D9 records the met schedule", ("met", "2026-09-11"), (C.D9["status"], C.D9["reported"]),
          C.D9["status"] == "met" and C.D9["reported"] == "2026-09-11")
    sp = series_path()
    root = os.path.join(ROOT, "meta_%s" % RUNTAG)
    gate = R.gate_real_data(sp, None, root, "test_runner")
    k1 = R.load_plan()
    meta = R.base_meta("code/p2lib/tests/test_runner.py", "test", "D9 record check", gate, k1, [R.PRIMARY, R.config_by_id("S42")],
                       {}, {}, {}, time.time(), 1)
    check("meta carries the D9 record", "d9.status met", meta["d9"]["status"], meta["d9"]["status"] == "met")
    check("meta carries the N3 reading per configuration", {"S00": "per_replicate", "S42": "per_water_year"},
          meta["n3_variant_per_configuration"], meta["n3_variant_per_configuration"] == {"S00": "per_replicate",
                                                                                         "S42": "per_water_year"})
    check("meta carries the inner-null lever of the default plan (v5, G2)", ("p3_inner_null_full", 1000, "2026-09-25"),
          (meta["inner_null_schedule"]["lever"], meta["inner_null_schedule"]["B_inner_boot"],
           (meta["inner_null_schedule"].get("author_decision") or {}).get("date")),
          meta["inner_null_schedule"]["lever"] == "p3_inner_null_full" and meta["inner_null_schedule"]["B_inner_boot"] == 1000
          and (meta["inner_null_schedule"].get("author_decision") or {}).get("date") == "2026-09-25")
    meta4 = R.base_meta("code/p2lib/tests/test_runner.py", "test", "D9 record check (plan v4)", gate,
                        R.load_plan(C.OUTPUTS["COMPUTE_PLAN_G1_V4"]), [R.PRIMARY], {}, {}, {}, time.time(), 1)
    check("meta built from plan v4 carries the v4 lever", "p3_inner_null_b50", meta4["inner_null_schedule"]["lever"],
          meta4["inner_null_schedule"]["lever"] == "p3_inner_null_b50")
    check("meta carries the event-level sentence for spec 4.4", "x_T at T = 1 and 2 years",
          "in provisional %s" % ("x_T at T = 1 and 2 years" in meta["provisional"]["event_levels"]),
          "x_T at T = 1 and 2 years" in meta["provisional"]["event_levels"])
    check("the historical gate records are unchanged", "G0 and G1 keep their own schedule_D9 wording",
          C.G0["schedule_D9"][:40], "P2 onward only after" in C.G0["schedule_D9"])
    check("nothing written by this check", "the output root does not exist", os.path.exists(root), not os.path.exists(root))


def _driver_module(num):
    """Import driver 79 or 80 as a module (no main run)."""
    key = "driver_%d" % num
    if key not in _STATE:
        name = {79: "79_p2_run_dependence.py", 80: "80_p2_run_jrp.py"}[num]
        spec = importlib.util.spec_from_file_location("p2_driver_%d_t" % num, C.CODE + "/" + name)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["p2_driver_%d_t" % num] = mod
        spec.loader.exec_module(mod)
        _STATE[key] = mod
    return _STATE[key]


def _latest(folder, name):
    files = sorted(glob.glob(os.path.join(folder, name.replace("_v1.csv", "_v1*.csv"))))
    return files[-1] if files else None


def _p2_small_run():
    """One small run of driver 79 on the synthetic series with the configurations S00 and S42 (B 29, B_secondary 9, no inner null, no
    H4a, no rerun, 2 workers), shared by the V1, V2 and V4 checks. Returns (out root, exit code, stdout tail)."""
    if "p2small" not in _STATE:
        out = os.path.join(RUN_DIR, "p2_s00_s42")
        env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1")
        cmd = [sys.executable, "-B", C.CODE + "/79_p2_run_dependence.py", "--series", series_path(), "--out-root", out,
               "--config", "S00,S42", "--B-null", "29", "--B-boot", "29", "--B-secondary", "9", "--B-screen", "29", "--B-perm", "99",
               "--no-inner", "--no-h4a", "--no-rerun", "--workers", "2", "--chunk", "50"]
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=C.P2, timeout=3600)
        _STATE["p2small"] = (out, p.returncode, (p.stdout or "")[-3000:] + (p.stderr or "")[-2000:], time.time() - t0)
    return _STATE["p2small"]


def test_sensitivity_rows_move_under_s42():
    """V1 and V2 (verification-fix round). Truths: S42 changes only the N3 draw (one shift per water year) and draws every null with the
    primary's seed integer, so on the same synthetic series its N1 null, observed chain and bootstrap equal those of S00: the pooled_E
    rows of S42 have diff 0, while its N3 null index differs (test_n3_variant_primary_and_sensitivity), so pooled_E_storm moves. The
    sensitivity value of pooled_E_storm equals E_storm_pooled of the S42 sea row and its primary value E_storm_pooled of S00 (the same
    formula, inference.pooled_excess against the N3 mean). V2: a second invocation of driver 79 on the same folder with --resume finds
    the tau null file of S00 and reuses it (tau_null_reused in the run summary), so the cache holds one file for S00."""
    out, rc, tail, secs = _p2_small_run()
    check("driver 79 with S00 and S42 on the synthetic series", "exit 0", "exit %d in %.0f s" % (rc, secs), rc == 0)
    if rc != 0:
        LOG("driver 79 output tail: %s" % tail)
        return
    rows = list(csv.DictReader(open(_latest(out, "p2_sensitivity_v1.csv"), encoding="utf-8")))
    s42 = [r for r in rows if r["config_id"] == "S42"]
    stats_ = sorted({r["statistic"] for r in s42})
    want = sorted(["pooled_E", "pooled_tau_adj", "bh_share_N1", "pooled_E_storm", "bh_share_N3"])
    check("S42 rows carry the five statistics of the 4.8 reading", want, stats_, stats_ == want)
    diff = lambda r: float(r["diff"]) if r["diff"] not in ("", "NaN") else float("nan")  # noqa: E731
    e_rows = [r for r in s42 if r["statistic"] == "pooled_E"]
    s_rows = [r for r in s42 if r["statistic"] == "pooled_E_storm"]
    check("S42 pooled_E rows at diff 0 (N1 unchanged)", "all |diff| < 1e-12", [round(diff(r), 12) for r in e_rows],
          bool(e_rows) and all(abs(diff(r)) < 1e-12 for r in e_rows))
    nat = [r for r in s_rows if r["scope"] == "national"]
    check("S42 pooled_E_storm moves (national diff not 0)", "|diff| > 0", nat[0]["diff"] if nat else "no row",
          bool(nat) and np.isfinite(diff(nat[0])) and abs(diff(nat[0])) > 0)
    check("S42 storm rows name their null and N3 reading", ("N3", "per_water_year"),
          sorted({(r["null_kind"], r["n3_variant"]) for r in s_rows}), {(r["null_kind"], r["n3_variant"]) for r in s_rows} ==
          {("N3", "per_water_year")})
    sea = list(csv.DictReader(open(_latest(out, "p2_dependence_sea_v1.csv"), encoding="utf-8")))
    e00 = [float(r["E_storm_pooled"]) for r in sea if r["config_id"] == "S00" and r["scope"] == "national"]
    e42 = [float(r["E_storm_pooled"]) for r in sea if r["config_id"] == "S42" and r["scope"] == "national"]
    ok_x = bool(nat and e00 and e42) and abs(float(nat[0]["primary"]) - e00[0]) < 1e-9 and abs(float(nat[0]["sensitivity"]) - e42[0]) < 1e-9
    check("pooled_E_storm row equals the E_storm_pooled of the sea table (S00 primary, S42 sensitivity)", (e00, e42),
          (nat[0]["primary"], nat[0]["sensitivity"]) if nat else "no row", ok_x)
    meta = json.load(open(_latest(out, "p2_sensitivity_v1.csv")[:-4] + "_meta.json", encoding="utf-8"))
    check("sensitivity meta records the statistic reading", "sensitivity_statistics and statistics_written",
          meta.get("statistics_written"), "sensitivity_statistics" in meta and "pooled_E_storm" in meta.get("statistics_written", []))
    # V2: tau null reuse on a second invocation over the same folder
    mod = _driver_module(79)
    cache = os.path.join(out, "cache")
    files = sorted(glob.glob(os.path.join(cache, "p2_p3_tau_null_S00_v1*.npz")))
    with np.load(files[0], allow_pickle=False) as z:
        B_by_pair = {str(pp): int(b) for pp, b in zip(np.atleast_1d(z["pairs"]).tolist(), np.atleast_1d(z["B_tau"]).tolist())}
        hy = np.asarray(z["hyriv"])
    sha = R.file_record(series_path())["sha256"]
    hit = mod.find_tau_null(cache, R.PRIMARY, B_by_pair, sha, hy)
    miss_b = mod.find_tau_null(cache, R.PRIMARY, {k: v + 1 for k, v in B_by_pair.items()}, sha, hy)
    miss_s = mod.find_tau_null(cache, R.PRIMARY, B_by_pair, "0" * 64, hy)
    check("find_tau_null matches only the same B_tau and series", (files[0], None, None), (hit, miss_b, miss_s),
          hit is not None and os.path.normcase(hit) == os.path.normcase(files[0]) and miss_b is None and miss_s is None)
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1")
    cmd = [sys.executable, "-B", C.CODE + "/79_p2_run_dependence.py", "--series", series_path(), "--out-root", out, "--config", "S00",
           "--B-null", "29", "--B-boot", "29", "--B-secondary", "9", "--B-screen", "29", "--B-perm", "99", "--no-inner", "--no-h4a",
           "--no-rerun", "--workers", "2", "--chunk", "50", "--resume"]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=C.P2, timeout=3600)
    after = sorted(glob.glob(os.path.join(cache, "p2_p3_tau_null_S00_v1*.npz")))
    summ = sorted(glob.glob(os.path.join(cache, "p2_run_summary_v1*.json")))
    reused = json.load(open(summ[-1], encoding="utf-8")).get("tau_null_reused", []) if summ else []
    check("second invocation reuses the S00 tau null (no duplicate file)", "exit 0, one file, tau_null_reused names it",
          "exit %d, %d files, reused %s" % (p.returncode, len(after), [os.path.basename(x["path"]) for x in reused]),
          p.returncode == 0 and len(after) == 1 and len(reused) == 1 and os.path.normcase(reused[0]["path"]) == os.path.normcase(files[0]))


def test_p2_tables_side_by_side_layout():
    """V4 (verification-fix round): driver 80 reads three P2 tables and refuses a run when one of them is missing, instead of running on
    with empty BH classes, an empty nonstationary sea list and no P2 sensitivity rows. Layout: a synthetic P2 run folder that holds
    tables/ and cache/ side by side (copies of the small driver 79 run). Truths: --p2-root <root> resolves to <root>/tables and
    <root>/cache; check_p2_tables finds the three tables there and raises P2TablesMissing for <root> itself; driver 80 exits with code
    2 and names the missing tables when --p2-tables points at a folder without them (the tau null present); a later sensitivity table
    whose meta names driver 80 is not taken as the P2 rows, and table revisions are ordered by number."""
    out, rc, tail, _ = _p2_small_run()
    check("small P2 run available", "exit 0", rc, rc == 0)
    if rc != 0:
        return
    mod = _driver_module(80)
    sbs = os.path.join(RUN_DIR, "p2_side_by_side")
    os.makedirs(os.path.join(sbs, "tables"), exist_ok=True)
    os.makedirs(os.path.join(sbs, "cache"), exist_ok=True)
    for f in glob.glob(os.path.join(out, "p2_*")):
        dst = os.path.join(sbs, "tables", os.path.basename(f))
        if not os.path.exists(dst):
            shutil.copyfile(f, dst)
    for f in glob.glob(os.path.join(out, "cache", "p2_p3_tau_null_*.npz")):
        dst = os.path.join(sbs, "cache", os.path.basename(f))
        if not os.path.exists(dst):
            shutil.copyfile(f, dst)

    class A:
        def __init__(self, root=None, tab=None, cac=None):
            self.p2_root, self.p2_tables, self.p2_cache = root, tab, cac

    class G:
        real = False
    lines = []
    tab, cac = mod.resolve_p2_roots(A(root=sbs), G(), lines.append)
    check("side-by-side layout: --p2-root resolves to <root>/tables and <root>/cache", (os.path.join(sbs, "tables"), os.path.join(sbs, "cache")),
          (tab, cac), os.path.normcase(tab) == os.path.normcase(os.path.join(sbs, "tables")) and
          os.path.normcase(cac) == os.path.normcase(os.path.join(sbs, "cache")))
    found = mod.check_p2_tables(tab, lines.append)
    check("check_p2_tables finds the three P2 tables", list(mod.P2_TABLES_REQUIRED), sorted(found), sorted(found) == sorted(mod.P2_TABLES_REQUIRED))
    raised = ""
    try:
        mod.check_p2_tables(sbs, lines.append)
    except mod.P2TablesMissing as exc:
        raised = str(exc)
    check("check_p2_tables refuses a folder without the tables", "P2TablesMissing naming the three tables", raised[:70] or "not raised",
          bool(raised) and all(n in raised for n in mod.P2_TABLES_REQUIRED))
    # a sensitivity table written by driver 80 into the same folder (a later revision) is not read as the P2 rows, and revisions
    # are ordered by number (_r10 after _r9), not as text
    s79 = found["p2_sensitivity_v1.csv"]
    s80 = os.path.join(sbs, "tables", "p2_sensitivity_v1_r2.csv")
    if not os.path.exists(s80):
        shutil.copyfile(s79, s80)
        meta80 = json.load(open(s79[:-4] + "_meta.json", encoding="utf-8"))
        meta80["script"] = "code/80_p2_run_jrp.py"
        with open(s80[:-4] + "_meta.json", "w", encoding="utf-8") as f:
            json.dump(meta80, f)
    again = mod.check_p2_tables(tab, lines.append)
    order = [mod._revision(x, "p2_sensitivity_v1.csv") for x in ("a/p2_sensitivity_v1.csv", "a/p2_sensitivity_v1_r9.csv",
                                                                  "a/p2_sensitivity_v1_r10.csv", "a/p2_sensitivity_v1_meta.json")]
    check("the P2 sensitivity rows come from the table of driver 79; revisions ordered by number",
          (os.path.basename(s79), [1, 9, 10, None]), (os.path.basename(again["p2_sensitivity_v1.csv"]), order),
          os.path.normcase(again["p2_sensitivity_v1.csv"]) == os.path.normcase(s79) and order == [1, 9, 10, None])
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1")
    cmd = [sys.executable, "-B", C.CODE + "/80_p2_run_jrp.py", "--series", series_path(), "--p2-tables", os.path.join(sbs, "tables_mistyped"),
           "--p2-cache", os.path.join(sbs, "cache"), "--out-root", os.path.join(RUN_DIR, "p3_refused"), "--config", "S00"]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=C.P2, timeout=1800)
    check("driver 80 refuses a mistyped --p2-tables", "exit 2 and 'P2 tables missing' in the log", "exit %d, named %s" %
          (p.returncode, "P2 tables missing" in (p.stdout or "")), p.returncode == 2 and "P2 tables missing" in (p.stdout or ""))


def test_bench_acceptance_rules():
    """V5 (verification-fix round): the acceptance rules of driver 82 v5. Truths computed here: the l_c rule fails when the Spearman
    correlation is not finite (a single injected lag) and passes on the bench of 14 September 2026 (lags 0, 1, 2, 5 with offsets of
    about 2.5 d); the false-discovery rule allows at most k_max = 2 flagged non-injected mouths of 5 at q = 0.10, because
    P(Binomial(5, 0.1) > 2) = 0.00856 <= 0.01 < P(Binomial(5, 0.1) > 1) = 0.08146."""
    mod = _bench_module()
    good = mod.lc_recovery_verdict([0, 1, 2, 5, 0, 1, 2, 5, 1, 2], [2.6, 3.5, 4.4, 7.7, 2.1, 3.9, 4.8, 8.4, 3.0, 4.1])
    const = mod.lc_recovery_verdict([2, 2, 2, 2, 2], [4.0, 4.5, 5.0, 4.2, 4.8])
    few = mod.lc_recovery_verdict([0, 1, 5], [2.0, 3.0, 7.0])
    check("l_c rule: finite correlation required", "good ok, constant lag_true fails (NaN), three mouths fail",
          (good["ok"], const["ok"], const["reason"], few["ok"]), good["ok"] and not const["ok"] and not np.isfinite(const["rho"]) and not few["ok"])
    v1 = mod.fdr_count_verdict(5, 1, 11)
    v2 = mod.fdr_count_verdict(5, 2, 12)
    v3 = mod.fdr_count_verdict(5, 3, 13)
    check("false-discovery rule: k_max 2 of 5 at q 0.10, failure probability 0.00856", (2, True, True, False, 0.00856),
          (v1["k_max"], v1["ok"], v2["ok"], v3["ok"], round(v1["fail_prob_independent"], 5)),
          v1["k_max"] == 2 and v1["ok"] and v2["ok"] and not v3["ok"] and abs(v1["fail_prob_independent"] - 0.00856) < 1e-5)


def test_p3_sensitivity_schedule_and_tau_null_alignment():
    """C2 (readiness record v2): driver 80 v6 gives the primary P3 run its K1 levers unchanged and a screened or rerun sensitivity the
    schedule plan K1 charges (primary pair only, no T_K, no inner null, half the T_AND,null count); the rerun differs from the screening
    only in B_boot, so the two share their T_AND,null chunks and the first bootstrap chunk (equal spec hashes); and the tau null of a
    sensitivity is read for its own configuration and aligned by hyriv to its own mouths (a mouth outside the file gets NaN)."""
    path = C.CODE + "/80_p2_run_jrp.py"
    spec = importlib.util.spec_from_file_location("p2_driver_80_c2", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["p2_driver_80_c2"] = mod
    spec.loader.exec_module(mod)

    k5 = R.load_plan()                                     # G2: the default plan (v5), B_inner_boot 1000 of the author

    class X:
        B_boot, B_screen, B_tnull, B_sec, B_inner_boot = 1000, 199, 199, 199, int(k5["B_inner_boot"])
    prim, sens, rer = (mod.p3_boot_schedule(X, r) for r in ("primary", "sens", "rerun"))
    check("C2 and G2: primary P3 schedule keeps the K1 levers with the plan v5 count",
          {"B_boot": 1000, "B_tnull": 199, "B_secondary": 199, "B_inner_boot": 1000}, prim,
          prim == {"B_boot": 1000, "B_tnull": 199, "B_secondary": 199, "B_inner_boot": 1000}
          and os.path.basename(k5["path"]) == "p2_compute_plan_g1_v5_2026-09-25.json")

    class X4:
        B_boot, B_screen, B_tnull, B_sec = 1000, 199, 199, 199
        B_inner_boot = int(R.load_plan(C.OUTPUTS["COMPUTE_PLAN_G1_V4"])["B_inner_boot"])
    prim4 = mod.p3_boot_schedule(X4, "primary")
    check("C2: primary P3 schedule with the plan v4 count (kept)", {"B_boot": 1000, "B_tnull": 199, "B_secondary": 199, "B_inner_boot": 50},
          prim4, prim4 == {"B_boot": 1000, "B_tnull": 199, "B_secondary": 199, "B_inner_boot": 50})
    check("C2: screened sensitivity: B_screen, primary pair only, no T_K, no inner null, half T_AND,null",
          {"B_boot": 199, "B_tnull": 99, "B_secondary": 0, "B_inner_boot": 0}, sens,
          sens == {"B_boot": 199, "B_tnull": 99, "B_secondary": 0, "B_inner_boot": 0})
    same = {k: sens[k] == rer[k] for k in ("B_tnull", "B_secondary", "B_inner_boot")}
    check("C2: the rerun differs from the screening only in B_boot (shared T_AND,null and first bootstrap chunk)",
          "B_boot 1000, other counts equal", (rer["B_boot"], same), rer["B_boot"] == 1000 and all(same.values()))
    refused = False
    try:
        mod.p3_boot_schedule(X, "screen")
    except ValueError:
        refused = True
    check("C2: an unknown role is refused", "ValueError", refused, refused)
    folder = os.path.join(RUN_DIR, "p3_tau_alignment")
    os.makedirs(folder, exist_ok=True)
    arr = np.arange(3 * 4, dtype=np.float64).reshape(3, 4)
    np.savez_compressed(os.path.join(folder, "p2_p3_tau_null_S00_v1.npz"), hyriv=np.array([30, 10, 20], np.int64),
                        tau_SH_Q_TWLd=arr, tau_SQ_Q_TWLd=arr + 100.0)

    class S:
        m = 3
        mouths = {"hyriv": np.array([20, 50, 30], np.int64)}
    got, used = mod.load_tau_null(folder, R.config_by_id("S35"), S, lambda m: None)
    sh = got["Q_TWLd"]["S_H"]
    ok = (np.array_equal(sh[0], arr[2]) and np.all(np.isnan(sh[1])) and np.array_equal(sh[2], arr[0])
          and np.array_equal(got["Q_TWLd"]["S_Q"][2], arr[0] + 100.0))
    check("C2: tau null of a sensitivity without its own file: the S00 file aligned by hyriv, NaN for a mouth outside it",
          "rows (20 -> 2, 50 -> NaN, 30 -> 0)", (os.path.basename(used), sh[:, 0].tolist()), ok and used.endswith("S00_v1.npz"))


def test_no_dashes_in_the_new_files():
    bad = []
    for name in ("p2lib/runner.py", "79_p2_run_dependence.py", "80_p2_run_jrp.py", "81_p2_run_validation.py", "82_p2_synthetic_bench.py",
                 "p2lib/tests/test_runner.py"):
        path = os.path.join(C.CODE, name)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as f:
            t = f.read()
        for ch in ("\u2013", "\u2014"):
            if ch in t:
                bad.append((name, "U+%04X" % ord(ch)))
    check("house rule: no dashes", "no U+2013 or U+2014 in the new code", bad or "none", not bad)


TESTS = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]


def _main():
    LOG("=== standalone run of test_runner.py (%d tests)" % len(TESTS))
    failed = 0
    for fn in TESTS:
        t0 = time.time()
        try:
            fn()
            print("ok    %-52s %.1f s" % (fn.__name__, time.time() - t0))
        except Exception as exc:
            failed += 1
            print("FAIL  %-52s %s" % (fn.__name__, exc))
            LOG("FAIL %s: %s" % (fn.__name__, exc))
    LOG("=== standalone run done: %d tests, %d failed" % (len(TESTS), failed))
    print("%d tests, %d failed" % (len(TESTS), failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(_main())
